use zams_solve::{CircuitBuilder, Config, Node, Result, Simulator, GROUND};

fn driven(
    law: impl Fn(f64) -> (f64, f64) + Send + Sync + 'static,
) -> Result<(Simulator, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let p = b.node("gate");
    let n = b.node("source");
    // Both nodes move. Only their difference has the specified stress.
    b.resistor(n, GROUND, 1.);
    b.smooth_current(GROUND, n, |t| (4. * t, 4.));
    b.resistor(p, n, 1.);
    b.smooth_current(n, p, law);
    let config = Config {
        adaptive: false,
        max_step: 1.,
        initial_step: 1.,
        ..Config::default()
    };
    Ok((Simulator::new(b.build()?, config, vec![], true)?, p, n))
}

#[test]
fn off_grid_negative_peak_is_solved_and_the_nominal_trajectory_is_preserved() -> Result<()> {
    let law = |t: f64| ((t - 0.38).powi(2) - 1., 2. * (t - 0.38));
    let (mut sim, p, n) = driven(law)?;
    let mark = sim.snapshot()?;
    let peak = sim.peak_soa(p, n, 1.)?;
    assert!(
        (peak.time - 0.38).abs() < 1e-12 && (peak.value + 1.).abs() < 1e-12,
        "{peak:?}"
    );
    let hash = sim.trajectory_hash;
    let accepted = sim.stats.accepted;
    sim.step(2.)?;
    let after = sim.trajectory_hash;
    sim.restore(&mark)?;
    let (nominal, _) = sim.step(1.)?;
    assert_eq!(nominal.start, 0.);
    assert_eq!(nominal.end, 1.);
    assert_eq!(sim.trajectory_hash, hash);
    assert_eq!(sim.stats.accepted, accepted);
    sim.step(2.)?;
    assert_eq!(sim.trajectory_hash, after);
    Ok(())
}

#[test]
fn interpolation_overshoot_alone_cannot_trip_a_limit() -> Result<()> {
    let (mut sim, p, n) = driven(|t| (1. - (-8. * t).exp(), 8. * (-8. * t).exp()))?;
    let mark = sim.snapshot()?;
    let (step, _) = sim.step(1.)?;
    assert!(step.node_at(p, 0.8) - step.node_at(n, 0.8) > 1.05);
    sim.restore(&mark)?;
    let peak = sim.peak_soa(p, n, 1.)?;
    assert_eq!(peak.time, 1.);
    assert!((peak.value - (1. - (-8_f64).exp())).abs() < 1e-12);
    Ok(())
}
