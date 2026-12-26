//! Build this target with --release --no-run on 405dff43 and save the executable.
//! Then run the candidate against that executable on the same host.
//! ```sh
//! BRIDGE_WINDOW_BASELINE=/path/to/saved/test flock -x /tmp/zams-bench.lock \
//!   cargo test --offline --locked --release -p zams-solve \
//!   --test v0490_circuits_suite -- v0490_bridge_window_turbo:: --ignored --nocapture
//! ```
use std::{
    path::Path,
    process::Command,
    time::{Duration, Instant},
};
use zams_solve::{
    api::{
        AmsBridge, AmsDriverHandle, AmsSignalId, BoundaryChange, Certification, Coupling, PhysTime,
        SvTick,
    },
    window::{
        run_coarse_parareal_windows, run_parareal_windows, PararealConfig, Rejection, Seam,
        WindowConfig,
    },
    AnalogSolverBridge, CircuitBuilder, Config, Logic, Method, Node, PulseWaveform, Result,
    Simulator, Source, SsE2l, SsL2e, Threshold, GROUND,
};

const PERIOD: f64 = 1. / (1 << 24) as f64;
const TICK: f64 = PERIOD / 256.;
const GROUPS: u32 = 8;
const INPUT: u32 = 10_000;

fn receiver(clock: Node, slot: u32) -> SsE2l {
    let mut guard = SsE2l::new(
        clock,
        Threshold::Absolute {
            low: 0.3125,
            high: 0.6875,
        },
        slot / 2,
        slot,
        AmsDriverHandle {
            net: AmsSignalId(slot as usize),
            ordinal: 1,
        },
    );
    guard.epsilon_g = 1. / 32.;
    guard.epsilon_arm = 1. / 16.;
    guard.tx = TICK / 2.;
    guard
}

// A linear clock drives an RC divider. The optional digital driver loads the
// divider without changing the ideal clock seen by the Schmitt receivers.
fn circuit(group: Option<u32>, channels: u32, tau: f64) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [clock, rail, out] = ["clock", "rail", "out"].map(|s| b.node(s));
    b.voltage(
        clock,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: PERIOD / 8.,
            rise: PERIOD / 4.,
            width: PERIOD / 4.,
            fall: PERIOD / 4.,
            period: PERIOD,
        }),
    );
    b.voltage(rail, GROUND, Source::Dc(1.));
    b.resistor(clock, out, 128.);
    b.resistor(rail, out, 128.);
    b.capacitor(out, GROUND, tau / 64.);
    if group == Some(0) {
        b.l2e(SsL2e::new(rail, out, GROUND, 128., Coupling::Pin4));
    }
    let guards = (0..channels)
        .rev()
        .map(|i| receiver(clock, group.map_or(i, |g| i * GROUPS + g)))
        .collect();
    Simulator::new(
        b.build()?,
        Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: PERIOD / 8.,
            max_step: PERIOD / 8.,
            ..Config::default()
        },
        guards,
        true,
    )
}

// A quarter-period ramp covers the distance 23/32 in 46 ticks. Add
// half a tick of dwell after the rising or falling threshold.
fn edge(index: usize) -> f64 {
    (78.5 + 128. * index as f64) * TICK
}

fn bridge(
    workers: usize,
    channels: u32,
    periods: usize,
    resume: bool,
) -> Result<(Duration, Vec<u64>)> {
    let stop = SvTick(256 * periods as u64);
    let island = |i| circuit(Some(i), channels, PERIOD / 4.);
    let build = || -> Result<_> {
        let mut b = AnalogSolverBridge::new(island(0)?, TICK, 12)?;
        for i in 1..GROUPS {
            b.add_group(island(i)?)?;
        }
        b.bind_input(INPUT, 0)?;
        b.set_speculation_depth(64);
        b.set_island_workers(workers)?;
        b.stop_at(PhysTime::at(stop))?;
        Ok(b)
    };
    let mut b = build()?;
    let parts = b.producers().to_vec();
    let mut bits = Vec::new();
    let mut elapsed = Duration::ZERO;
    let mut generation = 0;
    let mut phi = PhysTime(0);
    assert!(b.open(SvTick(0))?.is_empty());
    for i in 0..2 * periods {
        let timer = Instant::now();
        let Certification::Earliest(preview) = b.negotiate(Some(stop), generation)? else {
            panic!("missing preview at edge {i}")
        };
        let Certification::Earliest(batch) =
            b.certify(phi, PhysTime::at(stop), generation, &parts)?
        else {
            panic!("missing batch at edge {i}")
        };
        let issued = generation;
        phi = batch[0].at;
        if i == 0 {
            generation += 1;
            let change = BoundaryChange {
                slot: INPUT,
                value: Logic::High.value(),
                strength: vec![(6, 6)],
                forced_bits: vec![],
            };
            assert!(b.settle(phi, generation, &[change])?.is_empty());
        }
        b.seal(phi.tick_rn()?, phi)?;
        if i == 2 {
            generation += 1;
            b.invalidate(generation, &[INPUT])?;
        }
        elapsed += timer.elapsed();
        assert_eq!(batch.len(), (channels * GROUPS) as usize);
        assert_eq!(preview, batch);
        assert!((phi.diff_sec(PhysTime(0), TICK) - edge(i)).abs() < 1e-10 * TICK);
        let value = if i % 2 == 0 { Logic::High } else { Logic::Low }.value();
        for (j, e) in batch.iter().enumerate() {
            assert_eq!(e.at, phi);
            assert_eq!((e.part, e.slot), (j as u32 / 2, j as u32));
            assert_eq!(e.driver.net.0, j);
            assert_eq!(e.driver.ordinal, 1);
            assert_eq!(e.generation, issued);
            assert_eq!(e.drive.value, value);
            assert_eq!((e.drive.s0, e.drive.s1), (6, 6));
            assert_eq!(e.driver, preview[j].driver);
            assert_eq!(e.drive, preview[j].drive);
            assert_eq!(e.generation, preview[j].generation);
            let start = if i == 0 {
                0
            } else if i <= 2 {
                1
            } else {
                3
            };
            assert_eq!(e.seq, (2 * (i - start) + j % 2 + 1) as u64);
        }
        bits.extend([
            phi.0 as u64,
            (phi.0 >> 64) as u64,
            b.event_hash(),
            b.committed_trajectory_hash(),
        ]);
        b.append_sealed_bits(&mut bits);
        if i == 1 {
            let image = b.checkpoint()?;
            bits.extend(image.as_bytes().iter().copied().map(u64::from));
            if resume {
                // Restore counts the re-executed speculative steps in its
                // own image. Compare the horizon and electrical state here.
                let frontier = b.lookahead_frontier().collect::<Vec<_>>();
                let mut before = Vec::new();
                b.append_sealed_bits(&mut before);
                b = build()?;
                b.restore_checkpoint(&image)?;
                assert!(b.lookahead_frontier().eq(frontier));
                let mut after = Vec::new();
                b.append_sealed_bits(&mut after);
                assert_eq!(before, after);
            }
        }
    }
    assert!(b.open(stop)?.is_empty());
    b.seal(stop, PhysTime::at(stop))?;
    assert!(b.metrics().rollback_count > 0);
    bits.extend([b.committed_trajectory_hash(), b.event_hash()]);
    b.append_sealed_bits(&mut bits);
    Ok((elapsed, bits))
}

fn config(workers: usize, periods: usize) -> WindowConfig {
    WindowConfig {
        period: PERIOD,
        periods,
        workers,
        dither_v: 0.002,
    }
}

#[derive(Clone, Copy)]
enum Pathway {
    Fast,
    Slow,
    Repair,
}

fn windows(workers: usize, periods: usize, path: Pathway) -> Result<(Duration, Vec<u64>)> {
    let tau = match path {
        Pathway::Fast => PERIOD / 1024.,
        Pathway::Slow | Pathway::Repair => 5. * PERIOD,
    };
    let make = || circuit(None, 2, tau);
    let mut sim = make()?;
    let timer = Instant::now();
    let run = if matches!(path, Pathway::Repair) {
        // Force several suffix repairs, each with a shorter work list.
        let report = run_coarse_parareal_windows(
            &mut sim,
            PararealConfig {
                period: PERIOD,
                periods,
                workers,
                max_sweeps: periods,
                coarse_step_factor: 2.,
                coarse_rtol: 1e-3,
                reltol: 0.,
                voltage_abstol: 1e-20,
                charge_abstol: 1e-30,
            },
        )?;
        assert!(report.run.fine_sweeps.len() > 2);
        assert_eq!(
            (report.max_voltage_error, report.max_charge_error),
            (0., 0.)
        );
        report.run
    } else {
        run_parareal_windows(&mut sim, config(workers, periods))?
    };
    let elapsed = timer.elapsed();
    assert_eq!(run.windows.len(), periods);
    let mut serial = make()?;
    let out = sim.circuit.node("out").unwrap().0;
    let clock = sim.circuit.node("clock").unwrap().0;
    let mut bits = Vec::new();
    let mut v = 0.5;
    for (i, w) in run.windows.iter().enumerate() {
        if i == 0 {
            assert_eq!(w.seam, Seam::Initial);
        } else if matches!(path, Pathway::Slow) {
            assert_eq!(w.seam, Seam::Sequential(Rejection::Mismatch(out)));
        } else {
            assert_eq!(w.seam, Seam::Certified);
        }
        assert_eq!(w.start.to_bits(), serial.time.to_bits());
        assert_eq!(w.end.to_bits(), ((i + 1) as f64 * PERIOD).to_bits());
        assert_eq!(w.crossings.len(), 4);
        let mut events = w.crossings.iter();
        for (time, x) in &w.samples {
            let (step, expected) = serial.step(w.end)?;
            let h = step.end - step.start;
            serial.recycle_step(step);
            assert_eq!(time.to_bits(), serial.time.to_bits());
            assert!(x
                .iter()
                .map(|v| v.to_bits())
                .eq(serial.x.iter().map(|v| v.to_bits())));
            v = (tau * v + h * (1. + x[clock]) / 2.) / (tau + h);
            assert!((x[out] - v).abs() < 1e-11);
            bits.push(time.to_bits());
            bits.extend(x.iter().map(|v| v.to_bits()));
            for e in expected {
                let actual = events.next().unwrap();
                assert_eq!(actual.time.to_bits(), e.time.to_bits());
                assert_eq!(
                    (actual.slot, actual.part, actual.driver, actual.value),
                    (e.slot, e.part, e.driver, e.value)
                );
                let at = edge(2 * i + usize::from(e.value == Logic::Low));
                assert!((actual.time - at).abs() < 1e-9 * TICK);
                bits.extend([
                    actual.time.to_bits(),
                    actual.slot.into(),
                    actual.value as u64,
                ]);
            }
        }
        assert!(events.next().is_none());
        assert_eq!(serial.time.to_bits(), w.end.to_bits());
    }
    assert_eq!(sim.trajectory_digest(), serial.trajectory_digest());
    assert_eq!(sim.stats.accepted, serial.stats.accepted);
    for (a, b) in [
        (&*sim.x, &*serial.x),
        (sim.accepted_charge(), serial.accepted_charge()),
        (sim.accepted_qdot(), serial.accepted_qdot()),
    ] {
        assert!(a
            .iter()
            .map(|v| v.to_bits())
            .eq(b.iter().map(|v| v.to_bits())));
        bits.extend(a.iter().map(|v| v.to_bits()));
    }
    bits.push(sim.trajectory_hash);
    Ok((elapsed, bits))
}

#[test]
fn invalid_receivers_and_unrepresentable_grids_do_not_advance() -> Result<()> {
    let make = || circuit(None, 1, PERIOD / 4.);
    let mut b = AnalogSolverBridge::new(make()?, TICK, 2)?;
    let initial = b.checkpoint()?;
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for threshold in [
            Threshold::Absolute { low: bad, high: 1. },
            Threshold::Differential {
                reference: GROUND,
                low: 0.,
                high: bad,
            },
            Threshold::Ratio {
                vdd: Node(1),
                vss: GROUND,
                low: bad,
                high: 1.,
            },
            Threshold::Nonlinear {
                measure: |_| 0.,
                low: 0.,
                high: bad,
                brackets: 16,
            },
            Threshold::Periodic {
                period: bad,
                offset: 0.,
            },
            Threshold::Periodic {
                period: 1.,
                offset: bad,
            },
        ] {
            let mut sim = make()?;
            sim.guards[0].threshold = threshold;
            assert!(b.add_group(sim).is_err());
        }
        let mut sim = make()?;
        sim.guards[0].epsilon_arm = bad;
        assert!(AnalogSolverBridge::new(sim, TICK, 2).is_err());
    }
    assert!(b.checkpoint()?.as_bytes() == initial.as_bytes());

    let mut sim = make()?;
    for origin in [0., PERIOD] {
        sim.advance(origin)?;
        let before = (sim.time.to_bits(), sim.trajectory_hash, sim.stats.accepted);
        for period in [
            0.,
            -PERIOD,
            f64::NAN,
            f64::INFINITY,
            f64::MAX,
            f64::from_bits(1),
            (origin.next_up() - origin) / 4.,
        ] {
            let cfg = WindowConfig {
                period,
                ..config(8, 2)
            };
            assert!(run_parareal_windows(&mut sim, cfg).is_err());
            assert_eq!(
                before,
                (sim.time.to_bits(), sim.trajectory_hash, sim.stats.accepted)
            );
        }
    }
    assert!(run_parareal_windows(&mut sim, config(8, usize::MAX)).is_err());
    Ok(())
}

#[test]
fn crossings_rollback_and_window_handoff_are_bit_exact() -> Result<()> {
    // Leave the middle two channels in the queue when consuming the others.
    let mut b = AnalogSolverBridge::new(circuit(None, 6, PERIOD / 4.)?, TICK, 4)?;
    let mut phi = PhysTime(0);
    for (parts, slots) in [(&[2, 0][..], &[0, 1, 4, 5][..]), (&[1], &[2, 3])] {
        let Certification::Earliest(batch) = b.certify(phi, PhysTime::at(SvTick(256)), 0, parts)?
        else {
            panic!("missing selected events")
        };
        phi = batch[0].at;
        assert!(batch.iter().map(|e| e.slot).eq(slots.iter().copied()));
        assert!(batch
            .iter()
            .all(|e| e.at == phi && e.drive.value == Logic::High.value()));
    }
    assert_eq!(b.metrics().a2d_events, 6);

    let expected = bridge(1, 4, 6, false)?.1;
    let fast = windows(1, 12, Pathway::Fast)?.1;
    let slow = windows(1, 12, Pathway::Slow)?.1;
    for workers in [1, 4, 8] {
        assert_eq!(bridge(workers, 4, 6, true)?.1, expected);
        if workers > 1 {
            assert_eq!(bridge(workers, 4, 6, false)?.1, expected);
            assert_eq!(windows(workers, 12, Pathway::Fast)?.1, fast);
            assert_eq!(windows(workers, 12, Pathway::Slow)?.1, slow);
        }
        assert_eq!(windows(workers, 12, Pathway::Repair)?.1, slow);
    }
    Ok(())
}

// Timers exclude circuit construction, the serial oracle, serialization and
// process startup. Send the actual vectors to the parent for local A/B parity.
fn sample(binary: &Path, workers: usize) -> ([u128; 2], String) {
    let output = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_bridge_window_turbo::paired_release_benchmark",
            "--nocapture",
        ])
        .env("BRIDGE_WINDOW_SAMPLE", workers.to_string())
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut fields = text
        .split_once("TIMINGS ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .splitn(3, ' ');
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (times, fields.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release timings under flock -x /tmp/zams-bench.lock"]
fn paired_release_benchmark() -> Result<()> {
    if let Ok(workers) = std::env::var("BRIDGE_WINDOW_SAMPLE") {
        let n = workers.parse().unwrap();
        let (a, mut bridge_bits) = bridge(n, 64, 64, false)?;
        let (b, mut window_bits) = windows(n, 1024, Pathway::Fast)?;
        // Check the restart, fallback and corrected paths outside the timers.
        bridge_bits.extend(bridge(n, 4, 6, true)?.1);
        window_bits.extend(windows(n, 12, Pathway::Slow)?.1);
        window_bits.extend(windows(n, 12, Pathway::Repair)?.1);
        println!(
            "TIMINGS {} {} {bridge_bits:x?} {window_bits:x?}",
            a.as_nanos(),
            b.as_nanos()
        );
        return Ok(());
    }
    let exe = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("BRIDGE_WINDOW_BASELINE");
    let mut reference = None;
    for workers in [1, 4, 8] {
        let (warm, data) = sample(&exe, workers);
        assert!(
            reference.get_or_insert_with(|| data.clone()) == &data,
            "{workers}T differs"
        );
        let Some(base) = &baseline else {
            println!(
                "{workers}T bridge {} ns, windows {} ns (supply BRIDGE_WINDOW_BASELINE to pair)",
                warm[0], warm[1]
            );
            continue;
        };
        let mut pairs = Vec::new();
        for i in 0..7 {
            let mut paths = [Path::new(base), &exe];
            if i % 2 == 1 {
                paths.reverse();
            }
            let mut times = paths.map(|path| {
                let (ns, result) = sample(path, workers);
                assert!(data == result, "{} {workers}T differs", path.display());
                ns
            });
            if i % 2 == 1 {
                times.reverse();
            }
            pairs.push(times);
        }
        for (i, label) in ["bridge", "windows"].iter().enumerate() {
            let speedup = |[a, b]: &[[u128; 2]; 2]| a[i] as f64 / b[i] as f64;
            pairs.sort_by(|x, y| speedup(x).total_cmp(&speedup(y)));
            let median = pairs[pairs.len() / 2];
            println!(
                "{label} {workers}T median pair of 7, baseline {} ns, optimized {} ns, {:.3}×",
                median[0][i],
                median[1][i],
                speedup(&median)
            );
        }
    }
    Ok(())
}
