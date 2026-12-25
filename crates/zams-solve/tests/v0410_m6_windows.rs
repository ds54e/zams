//! All baselines land at the same clock stops as the parallel run. Wall
//! times include all accepted samples, prediction, verification and repair.
use std::{sync::Arc, time::Instant};
use zams_solve::{
    window::{run_parareal_windows, PararealRun, Rejection, Seam, WindowConfig},
    CircuitBuilder, Config, Mos1, MosType, PulseWaveform, Result, Simulator, Source, Switch,
    GROUND,
};

const PERIOD: f64 = 1. / (1 << 24) as f64;
const WINDOWS: usize = 8;

fn grid(steps: usize) -> Config {
    let h = PERIOD / steps as f64;
    Config {
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Config::default()
    }
}

fn plan(workers: usize) -> WindowConfig {
    WindowConfig {
        period: PERIOD,
        periods: WINDOWS,
        workers,
        dither_v: 0.002,
    }
}

fn exact(a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (row, (&x, &y)) in a.iter().zip(b).enumerate() {
        assert!(x.is_finite() && y.is_finite());
        assert_eq!(x.to_bits(), y.to_bits(), "row {row}: {x:e} vs {y:e}");
    }
}

struct Reference {
    samples: Vec<(f64, Arc<[f64]>)>,
    charge: Vec<Vec<f64>>,
    sim: Simulator,
    seconds: f64,
}

impl Reference {
    fn serial(mut sim: Simulator) -> Result<Self> {
        let start = Instant::now();
        let mut samples = Vec::new();
        let mut charge = Vec::new();
        for i in 1..=WINDOWS {
            let end = i as f64 * PERIOD;
            while sim.time < end {
                let (step, events) = sim.step(end)?;
                assert!(events.is_empty());
                sim.recycle_step(step);
                samples.push((sim.time, sim.x.clone()));
            }
            charge.push(sim.accepted_charge().to_vec());
        }
        let seconds = start.elapsed().as_secs_f64();
        Ok(Self {
            samples,
            charge,
            sim,
            seconds,
        })
    }

    fn check(&self, sim: &Simulator, run: &PararealRun) -> Result<()> {
        assert_eq!(run.windows.len(), WINDOWS);
        assert_eq!(run.windows[0].seam, Seam::Initial);
        let mut expected = self.samples.iter();
        let mut peak = 0_f64;
        for (i, w) in run.windows.iter().enumerate() {
            assert_eq!(w.start.to_bits(), (i as f64 * PERIOD).to_bits());
            assert_eq!(w.end.to_bits(), ((i + 1) as f64 * PERIOD).to_bits());
            assert!(w.crossings.is_empty());
            for (time, state) in &w.samples {
                let (t, x) = expected.next().expect("extra accepted endpoint");
                assert_eq!(time.to_bits(), t.to_bits());
                for (a, b) in state.iter().zip(x.iter()) {
                    peak = peak.max((a - b).abs());
                }
                exact(state, x);
            }
            let (time, state) = w.samples.last().unwrap();
            assert_eq!(time.to_bits(), w.end.to_bits());
            exact(&sim.circuit.charges_at(*time, state)?, &self.charge[i]);
        }
        assert!(expected.next().is_none());
        assert!(peak < 1e-6, "peak waveform error {peak:e}");
        assert_eq!(sim.time.to_bits(), self.sim.time.to_bits());
        exact(&sim.x, &self.sim.x);
        assert_eq!(sim.stats.accepted, self.sim.stats.accepted);
        assert_eq!(sim.stats.rejected, self.sim.stats.rejected);
        assert_eq!(sim.stats.lte_rejected, self.sim.stats.lte_rejected);
        assert_eq!(sim.stats.damping_steps, self.sim.stats.damping_steps);
        assert_eq!(sim.stats.min_accepted, self.sim.stats.min_accepted);
        assert!(sim.trajectory_digest().is_some());
        assert_eq!(sim.trajectory_digest(), self.sim.trajectory_digest());
        exact(sim.accepted_charge(), self.sim.accepted_charge());
        exact(sim.accepted_qdot(), self.sim.accepted_qdot());
        Ok(())
    }
}

fn pulse(delay: f64, width: f64) -> Source {
    Source::Pulse(PulseWaveform {
        lo: 0.,
        hi: 1.,
        delay: delay * PERIOD,
        rise: PERIOD / 64.,
        width: width * PERIOD,
        fall: PERIOD / 64.,
        period: PERIOD,
    })
}

fn sample_reset() -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [vdd, vin, sample, reset, hold, out] =
        ["vdd", "vin", "sample", "reset", "hold", "out"].map(|name| b.node(name));
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    b.voltage(sample, GROUND, pulse(1. / 16., 1. / 8.));
    b.voltage(reset, GROUND, pulse(5. / 8., 5. / 16.));
    let mut input = vec![(0., 0.25)];
    for i in 0..WINDOWS {
        let t = i as f64 * PERIOD;
        let v = 0.25 + 0.1 * ((i * 5) % WINDOWS) as f64;
        input.extend([
            (t + PERIOD / 32., v),
            (t + PERIOD / 4., v),
            (t + PERIOD / 2., 0.25),
        ]);
    }
    b.voltage(vin, GROUND, Source::Pwl(input));
    // Discharge the sampler and precharge the comparator together.
    for (p, n, control) in [
        (hold, vin, sample),
        (hold, GROUND, reset),
        (out, vdd, reset),
    ] {
        b.switch(Switch {
            p,
            n,
            control: Some((control, GROUND)),
            ron: 128.,
            roff: 1e12,
            threshold: 0.5,
            hysteresis: 0.,
            on: false,
        });
    }
    // Binary-weighted bottom-plate trials and a nonlinear sense stage.
    let unit = PERIOD / (1024. * 1024.);
    b.capacitor(hold, GROUND, 16. * unit);
    for bit in 0..4 {
        let plate = b.node(&format!("bit{bit}"));
        b.voltage(plate, GROUND, pulse((4. + bit as f64) / 16., 1. / 16.));
        b.capacitor(plate, hold, (8 >> bit) as f64 * unit);
    }
    b.resistor(vdd, out, 1024.);
    b.capacitor(out, GROUND, 4. * unit);
    let mut sense = Mos1::level1(MosType::Nmos, [out, hold, GROUND, GROUND]);
    sense.kp = 0.02;
    sense.vth = 0.45;
    b.mos1(sense);
    Simulator::new(b.build()?, grid(1024), vec![], true)
}

#[test]
fn eight_sample_reset_conversions_match_every_serial_bit() -> Result<()> {
    let reference = Reference::serial(sample_reset()?)?;
    let out = reference.sim.circuit.node("out").unwrap().0;
    let hold = reference.sim.circuit.node("hold").unwrap().0;
    assert!(reference.samples.iter().any(|(_, x)| x[out] < 0.3));
    assert!(reference.samples.iter().any(|(_, x)| x[out] > 1.1));
    eprintln!("SAR serial {:.3} ms", reference.seconds * 1e3);
    for workers in [1, 4, 8, 20] {
        let mut sim = sample_reset()?;
        let timer = Instant::now();
        let run = run_parareal_windows(&mut sim, plan(workers))?;
        let seconds = timer.elapsed().as_secs_f64();
        eprintln!(
            "SAR {workers}T {:.3} ms, {:.2}x serial, sweeps {:?}, hash {:016x}",
            seconds * 1e3,
            reference.seconds / seconds,
            run.fine_sweeps,
            sim.trajectory_hash
        );
        reference.check(&sim, &run)?;
        assert_eq!(run.fine_sweeps, [(0..WINDOWS).collect::<Vec<_>>()]);
        for (i, w) in run.windows.iter().enumerate() {
            if i != 0 {
                assert_eq!(w.seam, Seam::Certified, "conversion {i}");
            }
            let sample = w
                .samples
                .iter()
                .find(|(t, _)| *t >= w.start + PERIOD / 8.)
                .unwrap();
            let input = 0.25 + 0.1 * ((i * 5) % WINDOWS) as f64;
            assert!((sample.1[hold] - input).abs() < 1e-4);
            assert!(w.samples.last().unwrap().1[hold].abs() < 1e-6);
        }
    }
    Ok(())
}

fn converter(adaptive: bool) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [sw, out] = ["sw", "out"].map(|name| b.node(name));
    // The first two cycles settle before the clock. A later duty change
    // moves the falling edge into the coarse predictor's last steps.
    let mut pwm = vec![(0., 0.25)];
    for i in 0..WINDOWS {
        let t = i as f64 * PERIOD;
        let off = t + if i < 2 {
            PERIOD / 4.
        } else {
            23. * PERIOD / 32.
        };
        pwm.extend([
            (t + PERIOD / 16., 0.25),
            (t + PERIOD / 8., 1.25),
            (off, 1.25),
            (off + PERIOD / 32., 0.25),
        ]);
    }
    b.voltage(sw, GROUND, Source::Pwl(pwm));
    b.resistor(sw, out, 1024.);
    b.capacitor(out, GROUND, PERIOD / (80. * 1024.));
    b.diode(out, GROUND, 1e-15, 0.026);
    let config = Config {
        adaptive,
        ..grid(256)
    };
    Simulator::new(b.build()?, config, vec![], true)
}

#[test]
fn nonlinear_pwm_corrects_only_the_uncommitted_suffix() -> Result<()> {
    let reference = Reference::serial(converter(false)?)?;
    let out = reference.sim.circuit.node("out").unwrap().0;
    assert!(reference.samples.iter().any(|(_, x)| x[out] < 0.26));
    assert!(reference.samples.iter().any(|(_, x)| x[out] > 0.65));
    let mut baseline = None;
    for workers in [1, 4, 8, 20] {
        let mut sim = converter(false)?;
        let run = run_parareal_windows(&mut sim, plan(workers))?;
        eprintln!("PWM {workers}T fine sweeps {:?}", run.fine_sweeps);
        reference.check(&sim, &run)?;
        for w in &run.windows[1..] {
            assert_eq!(w.seam, Seam::Certified, "clock {}", w.start);
        }
        assert!((2..=3).contains(&run.fine_sweeps.len()));
        assert_eq!(run.fine_sweeps[1][0], 3);
        for sweeps in run.fine_sweeps.windows(2) {
            assert!(sweeps[0][0] < sweeps[1][0]);
        }
        assert_eq!(
            &run.fine_sweeps,
            baseline.get_or_insert_with(|| run.fine_sweeps.clone())
        );
    }
    Ok(())
}

#[test]
fn adaptive_prediction_preserves_the_accepted_mesh_and_controller() -> Result<()> {
    for workers in [1, 20] {
        let mut reference = Reference::serial(converter(true)?)?;
        let mut sim = converter(true)?;
        let run = run_parareal_windows(&mut sim, plan(workers))?;
        assert!(!run.fine_sweeps.is_empty());
        reference.check(&sim, &run)?;
        assert_eq!(sim.config.max_step, reference.sim.config.max_step);
        sim.advance(9. * PERIOD)?;
        reference.sim.advance(9. * PERIOD)?;
        assert_eq!(sim.trajectory_digest(), reference.sim.trajectory_digest());
    }
    Ok(())
}

fn quadrature_oscillator() -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [x, y] = ["x", "y"].map(|name| b.node(name));
    let cap = 1e-12;
    let gm = cap * std::f64::consts::TAU * 1.125 / PERIOD;
    b.capacitor(x, GROUND, cap);
    b.capacitor(y, GROUND, cap);
    b.vccs(x, GROUND, y, GROUND, gm);
    b.vccs(GROUND, y, x, GROUND, gm);
    b.ic(x, 1.);
    Simulator::new(
        b.build()?,
        Config {
            uic: true,
            ..grid(256)
        },
        vec![],
        false,
    )
}

#[test]
fn free_running_phase_drift_falls_back_to_live_continuation() -> Result<()> {
    let mut reference = Reference::serial(quadrature_oscillator()?)?;
    let mut sim = quadrature_oscillator()?;
    let run = run_parareal_windows(&mut sim, plan(20))?;
    reference.check(&sim, &run)?;
    assert_eq!(run.fine_sweeps.len(), 1);
    for w in &run.windows[1..] {
        assert!(matches!(w.seam, Seam::Sequential(Rejection::Mismatch(_))));
    }
    // One eighth of a turn of phase slip per clock, with no reset.
    let x = sim.circuit.node("x").unwrap().0;
    assert!(run.windows[3].samples.last().unwrap().1[x] < -0.99);
    assert!(sim.x[x] > 0.99);
    sim.advance(9. * PERIOD)?;
    reference.sim.advance(9. * PERIOD)?;
    assert_eq!(sim.trajectory_digest(), reference.sim.trajectory_digest());
    Ok(())
}

// The perturbation decays within its local tolerance but the fine map
// retains several bits of the previous bias. Nominal equality still wins.
#[test]
fn a_slow_bias_exhausts_corrections_without_publishing_a_near_miss() -> Result<()> {
    let make = || {
        let mut b = CircuitBuilder::new();
        let [drive, bias] = ["drive", "bias"].map(|s| b.node(s));
        let resistance = 1_073_741_824.;
        b.voltage(
            drive,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.5,
                hi: 0.6,
                delay: PERIOD / 16.,
                rise: PERIOD / 32.,
                width: PERIOD / 8.,
                fall: PERIOD / 32.,
                period: PERIOD,
            }),
        );
        b.resistor(drive, bias, resistance);
        b.capacitor(bias, GROUND, PERIOD / (7. * resistance));
        Simulator::new(b.build()?, grid(128), vec![], true)
    };
    let reference = Reference::serial(make()?)?;
    for workers in [1, 8] {
        let mut sim = make()?;
        let run = run_parareal_windows(&mut sim, plan(workers))?;
        reference.check(&sim, &run)?;
        assert_eq!(run.fine_sweeps.len(), 3, "{:?}", run.fine_sweeps);
        assert_eq!(run.windows[1].seam, Seam::Certified);
        assert_eq!(run.windows[2].seam, Seam::Certified);
        assert!(run.windows[3..]
            .iter()
            .all(|w| w.seam == Seam::Sequential(Rejection::Nominal)));
    }
    Ok(())
}
