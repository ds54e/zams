//! Non-periodic restart tests. All reference runs stop at the same absolute
//! clocks and retain the same accepted states as the windowed solver.
use std::{sync::Arc, time::Instant};
use zams_solve::{
    window::{
        run_coarse_parareal_windows, run_parareal_windows, ClockWindow, PararealConfig,
        PararealRun, Rejection, Seam, WindowConfig,
    },
    CircuitBuilder, Config, Mos1, MosType, Node, PulseWaveform, ReducedPreset, Result, Simulator,
    Source, Switch, GROUND,
};

const PERIOD: f64 = 64e-9;
const N: usize = 8;

fn plan(workers: usize) -> PararealConfig {
    PararealConfig {
        period: PERIOD,
        periods: N,
        workers,
        max_sweeps: 2,
        coarse_step_factor: 32.,
        coarse_rtol: 1e-3,
        voltage_abstol: 50e-6,
        charge_abstol: 5e-17,
        reltol: 1e-4,
    }
}

fn pulse(start: f64, width: f64) -> Source {
    Source::Pulse(PulseWaveform {
        lo: 0.,
        hi: 1.,
        delay: start * PERIOD,
        rise: PERIOD / 256.,
        width: width * PERIOD,
        fall: PERIOD / 256.,
        period: PERIOD,
    })
}

fn gate(b: &mut CircuitBuilder, p: Node, n: Node, clk: Node) {
    b.switch(Switch {
        p,
        n,
        control: Some((clk, GROUND)),
        ron: 64.,
        roff: 1e12,
        threshold: 0.5,
        hysteresis: 0.,
        on: false,
    });
}

// A single uninterrupted ramp feeds a track-and-hold. Each trial DAC sums
// the higher bits actually latched on the preceding phases plus one trial
// weight. No comparator decision or expected code is part of the stimulus.
fn sar() -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [vdd, vin, hold, sample, reset] =
        ["vdd", "vin", "hold", "sample", "reset"].map(|s| b.node(s));
    b.voltage(vdd, GROUND, Source::Dc(1.));
    b.voltage(
        vin,
        GROUND,
        Source::Pwl(vec![(0., 0.025), (N as f64 * PERIOD, 1.025)]),
    );
    b.voltage(sample, GROUND, pulse(0.125, 0.1875));
    b.voltage(reset, GROUND, pulse(0.03125, 0.0625));
    b.capacitor(hold, GROUND, 1e-12);
    gate(&mut b, hold, vin, sample);
    gate(&mut b, hold, GROUND, reset);
    let bits = ["d2", "d1", "d0"].map(|s| b.node(s));
    for (i, &bit) in bits.iter().enumerate() {
        let trial = b.node(&format!("dac{i}"));
        let sense = b.node(&format!("sense{i}"));
        let out = b.node(&format!("out{i}"));
        let clk = b.node(&format!("latch{i}"));
        b.voltage(clk, GROUND, pulse(0.375 + 0.1875 * i as f64, 0.125));
        b.resistor(trial, GROUND, 1000.);
        for (j, &higher) in bits[..=i].iter().enumerate() {
            let input = if i == j { vdd } else { higher };
            b.vccs(GROUND, trial, input, GROUND, 0.001 / (2 << j) as f64);
        }
        // Differential comparison, then a MOS inverter driving a storage
        // capacitor only during this bit's latch phase.
        b.resistor(vdd, sense, 2048.);
        b.switch(Switch {
            p: sense,
            n: GROUND,
            control: Some((hold, trial)),
            threshold: 0.,
            hysteresis: 1e-4,
            ron: 16.,
            roff: 1e12,
            on: false,
        });
        let mut mos = Mos1::level1(MosType::Nmos, [out, sense, GROUND, GROUND]);
        mos.vth = 0.35;
        mos.kp = 0.08;
        b.mos1(mos);
        b.resistor(vdd, out, 2048.);
        b.capacitor(out, GROUND, 2e-14);
        b.capacitor(bit, GROUND, 1e-13);
        gate(&mut b, bit, out, clk);
        gate(&mut b, bit, GROUND, reset);
    }
    let h = PERIOD / 4096.;
    let mut circuit = b.build()?;
    circuit.set_reduced_preset(Some(ReducedPreset::Ax));
    Simulator::new(
        circuit,
        Config {
            initial_step: h,
            max_step: h,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            chord_depth: 3,
            ..Config::default()
        },
        vec![],
        true,
    )
}

fn serial(sim: &mut Simulator, period: f64, n: usize) -> Result<Vec<ClockWindow>> {
    let start = sim.time;
    let mut windows = vec![];
    for i in 1..=n {
        let end = (i as f64).mul_add(period, start);
        let mut window = ClockWindow {
            start: sim.time,
            end,
            seam: Seam::Initial,
            samples: vec![],
            crossings: vec![],
        };
        while sim.time < end {
            let (step, events) = sim.step(end)?;
            sim.recycle_step(step);
            window.samples.push((sim.time, sim.x.clone()));
            window.crossings.extend(events);
        }
        windows.push(window);
    }
    Ok(windows)
}

fn same(a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (&x, &y) in a.iter().zip(b) {
        assert!(x.is_finite());
        assert_eq!(x.to_bits(), y.to_bits());
    }
}

fn same_run(a: &[ClockWindow], b: &[ClockWindow]) {
    assert_eq!(a.len(), b.len());
    for (left, right) in a.iter().zip(b) {
        assert_eq!(left.samples.len(), right.samples.len());
        assert!(left.crossings.is_empty() && right.crossings.is_empty());
        for ((t, x), (s, y)) in left.samples.iter().zip(&right.samples) {
            assert_eq!(t.to_bits(), s.to_bits());
            same(x, y);
        }
    }
}

fn codes(windows: &[ClockWindow], bits: [usize; 3]) -> Vec<u8> {
    windows
        .iter()
        .map(|w| {
            let x = &w.samples.last().unwrap().1;
            bits.iter()
                .fold(0, |code, &i| (code << 1) | u8::from(x[i] > 0.5))
        })
        .collect()
}

// Compare the held input and all three outputs on a common print grid,
// even if the fine controller used different accepted meshes.
fn sample(samples: &[(f64, Arc<[f64]>)], t: f64, i: usize) -> f64 {
    let k = samples.partition_point(|(s, _)| *s < t);
    let (b, y) = &samples[k];
    if *b == t {
        return y[i];
    }
    let (a, x) = &samples[k - 1];
    x[i] + (y[i] - x[i]) * ((t - a) / (b - a))
}

fn rmse(a: &[ClockWindow], b: &[ClockWindow], nodes: &[usize]) -> f64 {
    let mut sum = 0.;
    let mut n = 0;
    for (left, right) in a.iter().zip(b) {
        for j in 1..=1024 {
            let t = if j == 1024 {
                left.end
            } else {
                left.start + (left.end - left.start) * (j as f64 / 1024.)
            };
            for &i in nodes {
                sum += (sample(&left.samples, t, i) - sample(&right.samples, t, i)).powi(2);
                n += 1;
            }
        }
    }
    (sum / n as f64).sqrt()
}

#[test]
fn ramping_sar_is_deterministic_at_all_worker_counts() -> Result<()> {
    let mut reference = sar()?;
    let bits = ["d2", "d1", "d0"].map(|s| reference.circuit.node(s).unwrap().0);
    let hold = reference.circuit.node("hold").unwrap().0;
    let start = Instant::now();
    let exact = serial(&mut reference, PERIOD, N)?;
    let serial_s = start.elapsed().as_secs_f64();
    let expected = codes(&exact, bits);
    eprintln!("AX serial {serial_s:.6}s codes {expected:?}");
    assert_eq!(expected, [0, 1, 2, 3, 4, 5, 6, 7]);
    let mut baseline: Option<(PararealRun, Simulator)> = None;
    for workers in [1, 4, 8, 20] {
        let mut sim = sar()?;
        let start = Instant::now();
        let report = run_coarse_parareal_windows(&mut sim, plan(workers))?;
        let seconds = start.elapsed().as_secs_f64();
        let run = report.run;
        let error = rmse(&exact, &run.windows, &[hold, bits[0], bits[1], bits[2]]);
        eprintln!(
            "{workers}T {seconds:.6}s ({:.2}x serial), coarse {:?} fine {:?}, sweeps {:?}, \
             peak V {:e} Q {:e}, RMSE {error:e} V, hash {:016x}",
            serial_s / seconds,
            report.coarse_time,
            report.fine_time,
            run.fine_sweeps,
            report.max_voltage_error,
            report.max_charge_error,
            sim.trajectory_hash
        );
        assert_eq!(run.windows.len(), N);
        assert_eq!(run.windows[0].seam, Seam::Initial);
        for w in &run.windows[1..] {
            assert_eq!(w.seam, Seam::Certified);
        }
        assert!((1..=2).contains(&run.fine_sweeps.len()));
        assert_eq!(run.fine_sweeps[0], (0..N).collect::<Vec<_>>());
        assert_eq!(codes(&run.windows, bits), expected);
        assert!(error < 5e-4);
        assert_eq!(
            sim.stats.accepted,
            run.windows
                .iter()
                .map(|w| w.samples.len() as u64)
                .sum::<u64>()
        );
        let hash = run
            .windows
            .iter()
            .flat_map(|w| &w.samples)
            .fold(zams_solve::FNV_OFFSET, |h, (t, x)| {
                zams_solve::hash_state(h, *t, x)
            });
        assert_eq!(sim.trajectory_digest(), Some(hash));
        same(
            &sim.x,
            &run.windows.last().unwrap().samples.last().unwrap().1,
        );
        if let Some((base, other)) = &baseline {
            same_run(&base.windows, &run.windows);
            assert_eq!(base.fine_sweeps, run.fine_sweeps);
            assert_eq!(other.trajectory_hash, sim.trajectory_hash);
            assert_eq!(other.stats.rejected, sim.stats.rejected);
            same(other.accepted_charge(), sim.accepted_charge());
            same(other.accepted_qdot(), sim.accepted_qdot());
        } else {
            baseline = Some((run, sim));
        }
    }
    Ok(())
}

#[test]
fn strict_first_sweep_uses_measured_breakpoint_count() -> Result<()> {
    let h = PERIOD / 61.375;
    let make = || {
        let mut b = CircuitBuilder::new();
        let [drive, x] = ["drive", "x"].map(|s| b.node(s));
        let mut points = vec![(0., 0.5)];
        for i in 0..N {
            let origin = i as f64 * PERIOD;
            for (at, value) in [(0.081, 0.5), (0.113, 0.8), (0.359, 0.8), (0.423, 0.5)] {
                points.push((origin + at * PERIOD, value));
            }
        }
        b.voltage(drive, GROUND, Source::Pwl(points));
        b.resistor(drive, x, 1024.);
        b.capacitor(x, GROUND, PERIOD / (256. * 1024.));
        Simulator::new(
            b.build()?,
            Config {
                adaptive: false,
                initial_step: h,
                max_step: h,
                ..Config::default()
            },
            vec![],
            true,
        )
    };
    let mut reference = make()?;
    let exact = serial(&mut reference, PERIOD, N)?;
    assert!(exact[0].samples.len() > (PERIOD / h).ceil() as usize);
    for workers in [1, 20] {
        let mut sim = make()?;
        let run = run_parareal_windows(
            &mut sim,
            WindowConfig {
                period: PERIOD,
                periods: N,
                workers,
                dither_v: 0.002,
            },
        )?;
        assert_eq!(run.fine_sweeps, [(0..N).collect::<Vec<_>>()]);
        assert!(run.windows[1..].iter().all(|w| w.seam == Seam::Certified));
        same_run(&exact, &run.windows);
        assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
    }
    Ok(())
}

fn oscillator() -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [x, y] = ["x", "y"].map(|s| b.node(s));
    let c = 1e-12;
    let gm = std::f64::consts::TAU * 1.125 * c / PERIOD;
    b.capacitor(x, GROUND, c);
    b.capacitor(y, GROUND, c);
    b.vccs(x, GROUND, y, GROUND, gm);
    b.vccs(GROUND, y, x, GROUND, gm);
    b.ic(x, 1.);
    let h = PERIOD / 128.;
    Simulator::new(
        b.build()?,
        Config {
            uic: true,
            initial_step: h,
            max_step: h,
            rtol: 1e-5,
            ..Config::default()
        },
        vec![],
        false,
    )
}

#[test]
fn phase_drift_discards_even_the_corrected_prefix() -> Result<()> {
    let mut reference = oscillator()?;
    let exact = serial(&mut reference, PERIOD, N)?;
    for workers in [1, 20] {
        let mut sim = oscillator()?;
        let report = run_coarse_parareal_windows(
            &mut sim,
            PararealConfig {
                voltage_abstol: 1e-6,
                charge_abstol: 1e-18,
                reltol: 0.,
                ..plan(workers)
            },
        )?;
        assert_eq!(
            report.run.fine_sweeps,
            [(0..N).collect::<Vec<_>>(), (1..N).collect()]
        );
        for w in &report.run.windows[1..] {
            assert!(
                matches!(w.seam, Seam::Sequential(Rejection::Mismatch(_))),
                "{:?}",
                w.seam
            );
        }
        same_run(&exact, &report.run.windows);
        assert_eq!(sim.stats.accepted, reference.stats.accepted);
        assert_eq!(sim.stats.rejected, reference.stats.rejected);
        assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
        same(sim.accepted_charge(), reference.accepted_charge());
        same(sim.accepted_qdot(), reference.accepted_qdot());
        let next = serial(&mut sim, PERIOD, 1)?;
        let mut other = oscillator()?;
        serial(&mut other, PERIOD, N)?;
        same_run(&next, &serial(&mut other, PERIOD, 1)?);
    }
    Ok(())
}

#[test]
fn invalid_allowances_do_not_advance_the_caller() -> Result<()> {
    let mut sim = oscillator()?;
    let cfg = plan(4);
    for bad in [
        PararealConfig { reltol: -1., ..cfg },
        PararealConfig {
            voltage_abstol: f64::INFINITY,
            ..cfg
        },
        PararealConfig {
            charge_abstol: f64::NAN,
            ..cfg
        },
        PararealConfig {
            max_sweeps: 0,
            ..cfg
        },
        PararealConfig {
            coarse_step_factor: 0.5,
            ..cfg
        },
        PararealConfig {
            coarse_rtol: 0.,
            ..cfg
        },
    ] {
        assert!(run_coarse_parareal_windows(&mut sim, bad).is_err());
        assert_eq!(sim.time, 0.);
    }
    Ok(())
}

#[test]
fn either_boundary_budget_can_force_a_repair() -> Result<()> {
    for (voltage_abstol, charge_abstol) in [(1e-8, 1e-10), (1., 1e-20)] {
        let cfg = PararealConfig {
            periods: 2,
            voltage_abstol,
            charge_abstol,
            reltol: 0.,
            ..plan(4)
        };
        let mut sim = oscillator()?;
        let trial = run_coarse_parareal_windows(
            &mut sim,
            PararealConfig {
                max_sweeps: 1,
                ..cfg
            },
        )?;
        assert!(matches!(
            trial.run.windows[1].seam,
            Seam::Sequential(Rejection::Mismatch(_))
        ));
        assert_ne!(
            trial.max_voltage_error > voltage_abstol,
            trial.max_charge_error > charge_abstol
        );
        let mut repaired = oscillator()?;
        let result = run_coarse_parareal_windows(&mut repaired, cfg)?;
        assert_eq!(result.run.fine_sweeps, [vec![0, 1], vec![1]]);
        assert_eq!(result.run.windows[1].seam, Seam::Certified);
        assert_eq!(result.max_voltage_error, 0.);
        assert_eq!(result.max_charge_error, 0.);
        same_run(&trial.run.windows, &result.run.windows);
        assert_eq!(repaired.trajectory_digest(), sim.trajectory_digest());
    }
    Ok(())
}

#[test]
fn relative_allowance_preserves_an_existing_prefix() -> Result<()> {
    let cfg = PararealConfig {
        periods: 2,
        max_sweeps: 1,
        voltage_abstol: 1e-8,
        charge_abstol: 1e-12,
        reltol: 0.1,
        ..plan(4)
    };
    let mut sim = oscillator()?;
    sim.advance(PERIOD / 32.)?;
    let (start, accepted, hash) = (sim.time, sim.stats.accepted, sim.trajectory_hash);
    let report = run_coarse_parareal_windows(&mut sim, cfg)?;
    let windows = &report.run.windows;
    assert_eq!(windows[0].start, start);
    assert_eq!(windows[1].seam, Seam::Certified);
    assert!(report.max_voltage_error > cfg.voltage_abstol);
    let samples = windows.iter().flat_map(|w| &w.samples);
    assert_eq!(
        sim.stats.accepted,
        accepted + samples.clone().count() as u64
    );
    assert_eq!(
        sim.trajectory_digest(),
        Some(samples.fold(hash, |h, (t, x)| zams_solve::hash_state(h, *t, x)))
    );
    let mut tight = oscillator()?;
    tight.advance(start)?;
    let rejected = run_coarse_parareal_windows(&mut tight, PararealConfig { reltol: 0., ..cfg })?;
    assert!(matches!(
        rejected.run.windows[1].seam,
        Seam::Sequential(Rejection::Mismatch(_))
    ));
    assert_eq!(rejected.max_voltage_error, report.max_voltage_error);
    Ok(())
}

// Keep the machine-dependent performance threshold out of shared CI. Run
// on an idle 20T host with --release --test v0430_engines_suite --
// v0430_m6_coarse_parareal:: --ignored --nocapture.
#[test]
#[ignore = "paired wall time on an idle 20-thread machine"]
fn twenty_thread_sar_speedup() -> Result<()> {
    let mut ratios = Vec::new();
    for _ in 0..3 {
        let mut reference = sar()?;
        let mut sim = sar()?;
        let start = Instant::now();
        let exact = serial(&mut reference, PERIOD, N)?;
        let serial_s = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let report = run_coarse_parareal_windows(&mut sim, plan(20))?;
        let total_s = start.elapsed().as_secs_f64();
        let bits = ["d2", "d1", "d0"].map(|s| sim.circuit.node(s).unwrap().0);
        assert_eq!(codes(&report.run.windows, bits), codes(&exact, bits));
        assert!(report.run.windows[1..]
            .iter()
            .all(|w| w.seam == Seam::Certified));
        let ratio = serial_s / total_s;
        eprintln!("AX serial {serial_s:.6}s, 20T {total_s:.6}s, {ratio:.2}x");
        ratios.push(ratio);
    }
    ratios.sort_by(f64::total_cmp);
    assert!(ratios[1] >= 2.5, "paired speedups {ratios:?}");
    Ok(())
}
