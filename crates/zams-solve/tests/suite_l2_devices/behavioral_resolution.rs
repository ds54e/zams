use zams_solve::*;

enum Law {
    Product,
    Comparator(f64),
    Window,
    Pulse,
}

// Same output pair and read-only controls as a behavioral current source.
struct Behavior(Vec<Node>, Law);
impl DeviceEval for Behavior {
    fn behavioral_source(&self) -> Option<&str> {
        Some("b1")
    }
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn noise_capability(&self) -> NoiseCapability {
        NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(vec![])
    }
    fn is_time_invariant(&self) -> bool {
        !matches!(self.1, Law::Pulse)
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let m = p.x.len();
        s.f[0] = match self.1 {
            Law::Comparator(high) => high * f64::from(p.x[2] > 0.5),
            Law::Product => {
                s.jf[2] = p.x[3];
                s.jf[3] = p.x[2];
                p.x[2] * p.x[3]
            }
            Law::Window => {
                if (p.x[0] - 0.5).abs() < 0.0005 {
                    0.01
                } else {
                    0.
                }
            }
            Law::Pulse => ((p.time - 34e-9) / 2e-9)
                .min((42e-9 - p.time) / 2e-9)
                .clamp(0., 1.),
        };
        s.f[1] = -s.f[0];
        for i in 0..m {
            s.jf[m + i] = -s.jf[i];
        }
        EvalFlags::default()
    }
}

fn sine(hz: f64, phase: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[0., 1., hz, 0., 0., phase],
        1e-12,
        1.,
    )?))
}

#[test]
fn balanced_mixer_noise_reference() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [lo, input, mix, out] = ["lo", "input", "mix", "out"].map(|n| b.node(n));
    b.voltage(lo, GROUND, sine(1e3, 0.)?);
    b.named_voltage("vin", input, GROUND, Source::Dc(0.), Complex64::default())?;
    // This gain is smaller than the mixer's numerical cancellation floor,
    // but is well resolved relative to its own source.
    let weak = b.node("weak");
    b.named_voltage("vweak", weak, GROUND, Source::Dc(0.), Complex64::default())?;
    b.vccs(GROUND, out, weak, GROUND, 1e-21);
    let row = b.dependent_voltage("bmix", mix, GROUND)?;
    b.device(Box::new(Behavior(
        vec![GROUND, row, input, lo],
        Law::Product,
    )));
    b.resistor(mix, out, 1000.);
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let mut bits = vec![];
        for k in [5, 9, 17] {
            let hb = c.harmonic_balance(1e3, k)?;
            let xf = c.hb_noise_transfers(&hb, 123., (out, GROUND))?;
            assert_eq!(xf.points[k].gains[0], Complex64::default());
            let weak_gain = xf.points[k].gains[1];
            assert!(
                (weak_gain.abs() / 1e-18 - 1.).abs() < 1e-12,
                "{weak_gain:?}"
            );
            let gain = xf.points[k + 1].gains[0];
            assert!((gain.abs() - 0.5).abs() < 1e-12);
            let noise = c.hb_pnoise_devices(&hb, 123., [(out, GROUND); 2])?;
            let output = noise.output_psd[0][0].re;
            let thermal = 4. * 1.380649e-23 * 300.15 * 1000.;
            assert!((output / thermal - 1.).abs() < 1e-12);
            let referred = output / gain.abs().powi(2);
            assert!((referred / thermal - 4.).abs() < 1e-12);
            bits.extend(
                [
                    gain.re,
                    gain.im,
                    weak_gain.re,
                    weak_gain.im,
                    output,
                    referred,
                ]
                .map(f64::to_bits),
            );
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn narrow_conduction_rejected_at_both_phases() -> Result<()> {
    for phase in [0., 30.] {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        b.voltage(input, GROUND, sine(1e6, phase)?);
        b.resistor(input, GROUND, 1e4);
        b.device(Box::new(Behavior(vec![input, GROUND], Law::Window)));
        let c = b.build()?;
        let run = |workers| {
            c.set_osdi_workers(workers);
            let err = c.harmonic_balance(1e6, 31).err().unwrap().to_string();
            assert!(err.contains("harmonic truncation"), "{err}");
            err
        };
        assert_eq!(run(1), run(20));
    }
    Ok(())
}

fn transient(b: CircuitBuilder, osdi_workers: usize) -> Result<Simulator> {
    Simulator::new(
        b.build()?,
        Config {
            osdi_workers,
            method: Method::SpiceTrap,
            initial_step: 0.2e-9,
            max_step: 10e-9,
            rtol: 1e-7,
            atol: 1e-10,
            ..Default::default()
        },
        vec![],
        true,
    )
}

#[test]
fn comparator_steps_with_and_without_load_charge() -> Result<()> {
    for method in [Method::BackwardEuler, Method::TrBdf2] {
        for (current, load, min_step) in [
            (false, false, 1e-21),
            (false, false, 1e-12),
            (false, true, 1e-21),
            (true, true, 1e-21),
        ] {
            let run = |osdi_workers| -> Result<_> {
                let mut b = CircuitBuilder::new();
                let [gate, a] = ["gate", "a"].map(|n| b.node(n));
                b.voltage(
                    gate,
                    GROUND,
                    Source::Pwl(vec![(0., 0.), (1e-6, 0.), (1.01e-6, 1.)]),
                );
                let (n, level) = if current {
                    b.resistor(a, GROUND, 1e3);
                    (a, 2e-3)
                } else {
                    let row = b.dependent_voltage("b1", a, GROUND)?;
                    b.stepped_voltage(row)?;
                    (row, 2.)
                };
                let (probe, expected) = if load {
                    let out = b.node("out");
                    b.resistor(a, out, 1e3);
                    b.capacitor(out, GROUND, 100e-12);
                    // The current source adds 1 kohm to the Thevenin resistance.
                    let tau_ns = if current { 200. } else { 100. };
                    (out, 2. * (1. - (-495_f64 / tau_ns).exp()))
                } else {
                    b.resistor(a, GROUND, 1e3);
                    (a, 2.)
                };
                b.device(Box::new(Behavior(
                    vec![GROUND, n, gate],
                    Law::Comparator(level),
                )));
                let cfg = Config {
                    method,
                    osdi_workers,
                    min_step,
                    max_step: 20e-9,
                    initial_step: 0.2e-9,
                    atol: 1e-6,
                    ..Default::default()
                };
                let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
                while sim.voltage(a) < 0.5 {
                    sim.step(1.5e-6)?;
                }
                assert!((sim.time - 1.005e-6).abs() <= 2e-14_f64.max(2. * min_step));
                sim.advance(1.5e-6)?;
                assert!((sim.voltage(probe) - expected).abs() < 5e-3);
                Ok(sim.trajectory_hash)
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }
    Ok(())
}

#[test]
fn time_law_delivers_pulse_charge() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-7, 1e-14, 1e-10)?;
        let gate = b.node("gate");
        let row = b.dependent_voltage("b1", gate, GROUND)?;
        b.device(Box::new(Behavior(vec![GROUND, row], Law::Pulse)));
        let out = b.node("out");
        b.vccs(GROUND, out, gate, GROUND, 1e-3);
        b.capacitor(out, GROUND, 1e-11);
        b.resistor(out, GROUND, 1e6);
        let mut sim = transient(b, workers)?;
        let mut bits = vec![];
        let mut longest_flat_step = 0_f64;
        while sim.time < 100e-9 {
            let (step, _) = sim.step(100e-9)?;
            if step.end < 34e-9 {
                longest_flat_step = longest_flat_step.max(step.end - step.start);
            }
            if step.start < 40e-9 && step.end >= 40e-9 {
                let v = step.node_at(out, (40e-9 - step.start) / (step.end - step.start));
                assert!((v - 0.4999).abs() < 1e-4, "{v}");
                bits.push(v.to_bits());
            }
        }
        assert!(longest_flat_step > 5e-9);
        assert_eq!(bits.len(), 1);
        let v = sim.voltage(out);
        assert!((v - 0.59629).abs() < 1e-4, "{v}");
        bits.push(v.to_bits());
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn falling_diode_dense_current_and_energy() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-7, 1e-15, 1e-9)?;
        let a = b.node("a");
        let i = b.voltage(a, GROUND, Source::Pwl(vec![(0., 0.7), (100e-9, 0.)]));
        b.diode(a, GROUND, 1e-14, 0.0258649);
        let mut sim = transient(b, workers)?;
        let mut energy = 0.;
        let mut bits = vec![];
        while sim.time < 40e-9 {
            let (s, _) = sim.step(1e-6)?;
            let left = s.start.max(20e-9);
            let right = s.end.min(40e-9);
            if left >= right {
                continue;
            }
            let power = |t| {
                let u = (t - s.start) / (s.end - s.start);
                let current = s.node_at(i, u);
                assert!(current < 0., "{t} {current}");
                -current * s.node_at(a, u)
            };
            if left == 20e-9 {
                let current = -power(left) / 0.56;
                assert!((current + 25.29e-6).abs() < 0.02e-6, "{current}");
                bits.push(current.to_bits());
            }
            energy += (right - left)
                * (power(left) + 4. * power((left + right) * 0.5) + power(right))
                / 6.;
        }
        assert!((energy / 4.974e-14 - 1.).abs() < 0.001, "{energy}");
        bits.push(energy.to_bits());
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
