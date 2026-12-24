use super::*;
use crate::{api::Coupling, Logic, Source, SsL2e, GROUND};
#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn native_charge_history_keeps_lumped_port_error() -> Result<()> {
    let path = crate::osdi_dir::osdi_dir().join("oracle/decks/diode_lim_dc.sp");
    let deck = crate::parse_spice_str(&crate::archived_deck::read_deck(&path), path.parent())?;
    let mut b = unsafe { deck.circuit_builder() }?;
    let dd = b.node("dd");
    let p = b.node("pad");
    b.voltage(dd, GROUND, Source::Dc(1.));
    b.smooth_current(p, GROUND, |t| (t * t, 2. * t));
    let mut driver = SsL2e::new(dd, p, GROUND, 1., Coupling::Lumped);
    driver.drive(0., Logic::High, 6, 6);
    b.l2e(driver);
    let mut s = Simulator::new(
        b.build()?,
        Config {
            initial_step: 0.1,
            max_step: 0.1,
            adaptive: true,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    while s.controller.charge_history.len() < 2 {
        s.step(1.)?;
    }
    let trial = s
        .trial(s.time + 0.1, Method::TrBdf2, false, true, &[])
        .map_err(|e| e.diagnose(&s.circuit))?;
    let d = &trial;
    let w = 1. / (2. * (2. - GAMMA));
    let wm = 1. / (6. * GAMMA * (1. - GAMMA));
    let we = (2. - 3. * GAMMA) / (6. * (1. - GAMMA));
    let expected = s.circuit.port_quadrature_errors(
        s.time + 0.1,
        [&d.first, &d.stage, &d.last],
        [1. - wm - we - w, we - (1. - 2. * w)],
        s.config.atol,
        s.config.rtol,
    );
    let expected = expected.map(|(_, e)| e).fold(0., f64::max);
    assert!(expected > 1.);
    assert_eq!(trial.error, expected);
    println!("mixed OSDI + Lumped charge-history LTE {expected:.12e}");
    Ok(())
}
