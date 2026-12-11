//! 50 independently built, zero-initialized cases per circuit family. No
//! previous corner supplies a guess. Re-evaluate every returned operating point.
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
use zams_solve::{linear::Backend, *};

fn rail(b: &mut CircuitBuilder, name: &str, value: f64) -> Node {
    let n = b.node(name);
    b.voltage(n, GROUND, Source::Dc(value));
    n
}

fn bandgap(corner: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let a = b.node("unit");
    let btop = b.node("ptat");
    let c = b.node("area8");
    let out = b.node("ref");
    // Equal resistors feed a diode pair of area ratio eight. The amplifier
    // servos unit and ptat together; the resistor below ptat converts delta-Vbe
    // to current. The startup current breaks the zero-current equilibrium.
    let vt = 0.020 + corner as f64 * 0.00025;
    b.diode(a, GROUND, 1e-15, vt);
    b.diode(c, GROUND, 8e-15, vt);
    b.resistor(out, a, 10e3);
    b.resistor(out, btop, 10e3);
    b.resistor(btop, c, 1e3);
    b.current(GROUND, a, Source::Dc(1e-6));
    b.vcvs(out, GROUND, a, btop, 1e4 + corner as f64 * 100.);
    b.build()
}

fn transistor_cell(family: usize, corner: usize, psp: Option<&SpiceDeck>) -> Result<Circuit> {
    use MosType::{Nmos, Pmos};
    let mut b = CircuitBuilder::new();
    if let Some(deck) = psp {
        // The optional suite uses the repository's pinned IHP PSP103 binary.
        unsafe {
            b.load_osdi_library(&deck.libraries[0])?;
        }
    }
    let mos = |b: &mut CircuitBuilder, kind, d, g, s, bulk, width| -> Result<()> {
        if let Some(deck) = psp {
            let model = if kind == Pmos {
                "sg13g2_lv_pmos_psp"
            } else {
                "sg13g2_lv_nmos_psp"
            };
            let card = &deck.models[model];
            let geometry = [("w".into(), width * 1e-6), ("l".into(), 0.13e-6)];
            b.add_osdi_instance(
                &card.model_type,
                &card.numeric,
                &card.strings,
                &geometry,
                &[d, g, s, bulk],
                -40. + 165. * corner as f64 / 49.,
            )
        } else {
            let mut m = Mos1::new(kind, d, g, s, bulk);
            m.w *= width;
            m.lambda = 0.002;
            b.mos1(m);
            Ok(())
        }
    };
    let u = corner as f64 / 49.;
    let supply = 1.05 + 0.3 * u;
    let dd = rail(&mut b, "dd", supply);
    let q = b.node("q");
    let qb = b.node("qb");
    let mismatch = 0.98 + 0.04 * u;
    if family == 1 {
        // Six-transistor SRAM, from hold through asserted write access.
        let wl = rail(&mut b, "wl", supply * u);
        mos(&mut b, Pmos, q, qb, dd, dd, 1.)?;
        mos(&mut b, Pmos, qb, q, dd, dd, mismatch)?;
        mos(&mut b, Nmos, q, qb, GROUND, GROUND, 1.)?;
        mos(&mut b, Nmos, qb, q, GROUND, GROUND, 1.)?;
        mos(&mut b, Nmos, q, wl, dd, GROUND, 1.5)?;
        mos(&mut b, Nmos, qb, wl, GROUND, GROUND, 1.5)?;
    } else {
        let tail = b.node("tail");
        let delta = (u - 0.5) * 2e-3;
        let inp = rail(&mut b, "inp", 0.75 * supply + delta);
        let inn = rail(&mut b, "inn", 0.75 * supply - delta);
        mos(&mut b, Nmos, q, inp, tail, GROUND, 1.)?;
        mos(&mut b, Nmos, qb, inn, tail, GROUND, mismatch)?;
        b.current(tail, GROUND, Source::Dc(15e-6 + u * 15e-6));
        if family == 2 {
            // Regenerative differential latch with cross-coupled loads.
            mos(&mut b, Pmos, q, qb, dd, dd, 1.)?;
            mos(&mut b, Pmos, qb, q, dd, dd, 1.)?;
        } else {
            // High output impedance current-mirror OTA, swept through its differential null.
            mos(&mut b, Pmos, q, q, dd, dd, 1.)?;
            mos(&mut b, Pmos, qb, q, dd, dd, 1.)?;
        }
    }
    b.build()
}

fn cold_start_gate(psp: Option<&SpiceDeck>) -> Result<()> {
    let mut passed = [0; 4];
    for (family, count) in passed.iter_mut().enumerate() {
        for corner in 0..50 {
            let c = if family == 0 {
                bandgap(corner)?
            } else {
                transistor_cell(family, corner, psp)?
            };
            match c.dc(0., &Backend::Auto) {
                Ok(x) => {
                    let residual = c.dc_residual(0., &x)?;
                    assert!(
                        residual.iter().all(|v| v.is_finite() && v.abs() < 1e-9),
                        "false OP, family {family} corner {corner}: {residual:?}"
                    );
                    if family == 0 {
                        let v = |name| x[c.node(name).unwrap().0];
                        let i = (v("ptat") - v("area8")) / 1e3;
                        let vt = 0.020 + corner as f64 * 0.00025;
                        assert!(
                            (i - 8e-15 * (v("area8") / vt).exp_m1()).abs() < 1e-12 && i > 1e-5,
                            "bandgap did not reach its biased branch at corner {corner}"
                        );
                    }
                    *count += 1;
                }
                Err(e) => eprintln!("DC family {family}, corner {corner}: {e}"),
            }
        }
    }
    eprintln!("Cold-start passes [bandgap, SRAM, latch, OTA] = {passed:?} of 50 each");
    assert!(passed.iter().sum::<usize>() >= 199);
    Ok(())
}

#[test]
fn four_family_cold_start_gate() -> Result<()> {
    cold_start_gate(None)
}

#[test]
#[ignore = "requires the pinned IHP PSP103 library and model cards"]
fn ihp_four_family_cold_start_gate() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    let deck = parse_spice_str(
        "IHP cold start suite\n.include oracle/models/ihp_sg13g2_lv_flat_tt.mod\npre_osdi osdi/psp103.osdi\n.end",
        Some(&root),
    )?;
    cold_start_gate(Some(&deck))
}
