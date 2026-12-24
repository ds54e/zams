use crate::{CircuitBuilder, Config, Method, Result, Simulator, GROUND};

#[test]
fn conservation_detects_a_missing_floating_return_injection() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("pad");
    let n = b.node("return");
    b.voltage(p, n, crate::Source::Dc(2.));
    let ground_current = b.voltage(n, GROUND, crate::Source::Dc(3.));
    let port = b.norton_port_between_with_ramp(p, n, None, 1., 0., 1.)?;
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::Trapezoidal,
            initial_step: 1.,
            max_step: 1.,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    sim.set_norton_drive(port, 0., 1.)?;
    // Leave the pad row correct. Only the return-side ledger can see the fault.
    sim.circuit.workspace.lock().unwrap().norton_stamps[port.0].return_row = GROUND;
    sim.step(1.)?;
    assert_eq!(sim.voltage(ground_current), 1.);
    let stats = sim.conservation_stats;
    assert_eq!(stats.r_v, 0.);
    assert!((stats.r_i - (0.75 + 0.25 * (3_f64 / 5.).sqrt())).abs() < 1e-15);
    assert!((stats.r_q - 0.375).abs() < 1e-15);
    assert!((stats.r_e - 0.75).abs() < 1e-15);
    Ok(())
}

#[test]
fn misdirected_norton_rhs_is_visible_in_charge_and_energy_residuals() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    let other = b.node("other");
    b.resistor(pad, GROUND, 1.);
    b.resistor(other, GROUND, 1.);
    let bias = b.norton_port(pad, None, 1., 0.)?;
    let ramp = b.norton_port_with_ramp(pad, None, 1., 0., 1.)?;
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::Trapezoidal,
            initial_step: 1.,
            max_step: 1.,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    sim.set_norton_drive(bias, 0., 2.)?;
    sim.set_norton_drive(ramp, 0., 1.)?;
    sim.circuit.workspace.lock().unwrap().norton_stamps[ramp.0].rhs_row = other;
    sim.step(1.)?;
    assert_eq!((sim.voltage(pad), sim.voltage(other)), (2., 1.));

    // The missing injection at the pad is t A. Its integral on the
    // second half-step is 3/8 C, delivered at a constant 2 V.
    let stats = sim.conservation_stats;
    assert_eq!(stats.intervals, 2);
    assert_eq!(stats.r_v, 0.);
    assert!((stats.r_i - (0.75 + 0.25 * (3_f64 / 5.).sqrt())).abs() < 1e-15);
    assert!((stats.r_q - 0.375).abs() < 1e-15);
    assert!((stats.r_e - 0.75).abs() < 1e-15);
    Ok(())
}
