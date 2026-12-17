//! Four-phase PSP103 shunts on a ring with either resistive or regenerative seams.
use super::BlochCell;
use crate::{ng_readouts, ngspice47, osdi_dir, Result, Scratch};
use std::{fmt::Write, fs, path::Path};
use zams_solve::Complex64;

const T: f64 = 1. / (1u64 << 36) as f64;

fn circuit(bundle: &Path, tiles: usize, regenerative: bool) -> String {
    let models = bundle.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod");
    let mut deck = format!("Four-phase PSP103 ring\n.include \"{}\"\n.option temp=27 reltol=1e-7 abstol=1e-15 vntol=1e-9\nVdd rail 0 0.3\n", crate::ngspice_path(&models));
    for phase in 0..4 {
        writeln!(
            deck,
            "Vclk{phase} clk{phase} 0 PULSE(0.38 1.1 {:.17e} {:.17e} {:.17e} {:.17e} {T:.17e})",
            (8 * phase + 1) as f64 * T / 32.,
            T / 16.,
            T / 16.,
            T * 0.375
        )
        .unwrap();
    }
    for i in 0..tiles {
        let phase = i % 4;
        let next = (i + 1) % tiles;
        writeln!(deck, "Nm{i} x{i} clk{phase} 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2\nC{i} x{i} 0 70f\nRb{i} rail x{i} 5k").unwrap();
        if regenerative && phase == 3 {
            writeln!(deck, "Gfb{i} x{i} x{next} x{next} x{i} 0.5m").unwrap();
        } else {
            writeln!(deck, "Rc{i} x{i} x{next} 800").unwrap();
        }
    }
    deck
}

// A localized kick excites all four sectors. Sample each tile at the same
// clock phase twice, after the faster modes have decayed.
fn transient(
    binary: &Path,
    dir: &Path,
    bundle: &Path,
    regenerative: bool,
    kick: f64,
) -> Result<[f64; 32]> {
    let mut deck = circuit(bundle, 16, regenerative);
    let start = 100. * T;
    let begin = if regenerative { 150. * T } else { 110. * T };
    let end = begin + 10. * T;
    writeln!(deck, "Ik 0 x0 PWL(0 0 {start:.17e} 0 {:.17e} {kick:e} {:.17e} 0)\n.control\npre_osdi osdi/psp103.osdi\nset numdgt=17\nset measdgt=17\ntran {:.17e} {:.17e} 0 {:.17e}", start+T/16., start+T/8., T/32., end+T, T/32.)?;
    let names: [String; 32] = std::array::from_fn(|i| format!("v_sample_{i}"));
    for (i, name) in names.iter().enumerate() {
        let at = if i < 16 { begin } else { end };
        writeln!(
            deck,
            "meas tran {name} FIND v(x{}) AT={at:.17e}\nprint {name}",
            i % 16
        )?;
    }
    deck.push_str("quit\n.endc\n.end\n");
    let path = dir.join("full.sp");
    fs::write(&path, deck)?;
    ng_readouts(binary, bundle, &path, names.each_ref().map(String::as_str))
}

fn amplitude(k: f64, plus: &[f64], minus: &[f64]) -> f64 {
    (0..4)
        .map(|phase| {
            let mut mode = Complex64::default();
            for cell in 0..4 {
                let i = 4 * cell + phase;
                let (s, c) = (-k * cell as f64).sin_cos();
                mode += Complex64::new(c, s) * (plus[i] - minus[i]);
            }
            mode.abs().powi(2)
        })
        .sum::<f64>()
        .sqrt()
}

pub(super) fn verify(dir: Option<&Path>) -> Result<()> {
    let bundle = osdi_dir(dir)?.canonicalize()?;
    let binary = ngspice47(Some(&bundle))?;
    let scratch = Scratch::new()?;
    let path = scratch.0.join("cell.sp");
    println!("coupling,cell_tiles,ring_tiles,sector,k_rad_per_cell,floquet_per_s,transient_per_s,relative_error");
    for regenerative in [false, true] {
        let mut deck = circuit(&bundle, 4, regenerative);
        writeln!(
            deck,
            ".control\npre_osdi \"{}\"\ntran {:.17e} {T:.17e}\n.endc\n.end",
            crate::ngspice_path(&bundle.join("osdi/psp103.osdi")),
            T / 32.
        )?;
        fs::write(&path, deck)?;
        let deck = super::load_deck(&path, &Default::default())?;
        let cell = BlochCell::load(&deck, T, "x3", "x0", 1)?;
        let kick = if regenerative { 1e-5 } else { 1e-4 };
        let plus = transient(&binary, &scratch.0, &bundle, regenerative, kick)?;
        let minus = transient(&binary, &scratch.0, &bundle, regenerative, -kick)?;
        let coupling = if regenerative {
            "regenerative"
        } else {
            "resistive"
        };
        for j in 0..4 {
            let sector = cell.sector(j, 4)?;
            let rate = sector.multipliers[0].abs().ln() / T;
            let before = amplitude(sector.k, &plus[..16], &minus[..16]);
            let after = amplitude(sector.k, &plus[16..], &minus[16..]);
            let measured = (after / before).ln() / (10. * T);
            let error = ((rate - measured) / measured).abs();
            println!(
                "{coupling},4,16,{j},{:.12e},{rate:.12e},{measured:.12e},{error:.6e}",
                sector.k
            );
            if !error.is_finite() || error > 0.05 {
                return Err(format!(
                    "{coupling} ring sector {j} exceeds the 5% growth-rate tolerance"
                )
                .into());
            }
        }
    }
    Ok(())
}
