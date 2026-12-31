use super::{fixture, Config, Result, Simulator, OTA, RLC};
use crate::Method;

fn suffix(sim: &mut Simulator, stop: f64) -> Result<Vec<Vec<u64>>> {
    let mut trace = Vec::new();
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        let mut bits = vec![sim.time.to_bits(), sim.trajectory_hash];
        for values in [
            &step.stage[..],
            &sim.x,
            sim.accepted_charge(),
            sim.accepted_qdot(),
        ] {
            bits.extend(values.iter().map(|x| x.to_bits()));
        }
        trace.push(bits);
    }
    Ok(trace)
}

#[test]
fn mid_slew_checkpoint_restores_every_step_at_zero_ulp() -> Result<()> {
    let config = Config {
        initial_step: 10e-12,
        max_step: 25e-12,
        ..Default::default()
    };
    let mut sim = Simulator::new(fixture(OTA)?, config, vec![], true)?;
    sim.advance(1.5e-9)?;
    let saved = sim.checkpoint(b"f0")?;
    let expected = suffix(&mut sim, 2.5e-9)?;
    assert!(expected.len() > 2);
    sim.resume(&saved)?;
    assert_eq!(sim.time.to_bits(), saved.time().to_bits());
    let actual = suffix(&mut sim, 2.5e-9)?;
    assert_eq!(expected.len(), actual.len());
    for (i, (a, b)) in expected.iter().zip(actual).enumerate() {
        assert_eq!(*a, b, "accepted step {i}");
    }
    Ok(())
}

#[test]
fn rlc_kcl_and_discrete_poynting_balance() -> Result<()> {
    // Unit L and C, 2 ohms. Trap integrates the linear constitutive laws
    // exactly with endpoint averages. Multiply those laws by midpoint I,V
    // to obtain the exact discrete work balance on each accepted interval.
    let c = fixture(RLC)?;
    let [input, r, out] = ["in", "r", "out"].map(|name| c.node(name).unwrap().0);
    let [source, coil] = ["vdrive", "l1"].map(|name| c.branch(name).unwrap().0);
    let config = Config {
        method: Method::Trapezoidal,
        adaptive: false,
        initial_step: 1. / 128.,
        max_step: 1. / 128.,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true)?;
    let mut work = 0.;
    let mut heat = 0.;
    let stored = |x: &[f64]| 0.5 * (x[coil].powi(2) + x[out].powi(2));
    while sim.time < 4. {
        let (step, _) = sim.step(4.)?;
        assert_eq!(step.method, Method::Trapezoidal);
        let (a, b) = (&step.first, &step.last);
        let dt = step.end - step.start;
        let avg = |n: usize| 0.5 * (a[n] + b[n]);
        let i = avg(coil);
        let resistor = (b[input] - b[r]) / 2.;
        assert!((b[source] + resistor).abs() < 1e-12);
        assert!((b[coil] - resistor).abs() < 1e-12);
        assert!((b[out] - a[out] - dt * i).abs() < 1e-12);
        let supplied = -dt * avg(input) * avg(source);
        let loss = dt * 2. * i * i;
        assert!((supplied - loss - (stored(b) - stored(a))).abs() < 1e-12);
        work += supplied;
        heat += loss;
    }
    assert!(work > 0.1 && heat > 0.01 && stored(&sim.x) > 0.01);
    assert!((work - heat - stored(&sim.x)).abs() < 1e-12);
    Ok(())
}
