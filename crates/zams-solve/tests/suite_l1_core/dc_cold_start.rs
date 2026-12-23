//! 50 independently built, zero-initialized cases per circuit family. No
//! previous corner supplies a guess. Re-evaluate every returned operating point.
#[allow(unused_imports)]
use crate::osdi_dir;
use zams_solve::{linear::Backend, *};

#[path = "../support/dc_cells.rs"]
mod dc_cells;
use dc_cells::{bandgap, transistor_cell};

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
