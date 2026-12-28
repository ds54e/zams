//! Local mismatch audit for the 1.8 V SKY130 and low-voltage SG13G2 wrappers.
//!
//! SKY130 cells/{n,p}fet_01v8, level 54. The 7 N and 14 P parameters in
//! __mismatch.corner.spice include zero slopes and alternate bin values.
//! In .pm3.spice the local term is z * slope / sqrt(l*w*mult) with drawn
//! dimensions in micrometres. TOXE also multiplies by nominal oxide thickness.
//! The *_slope_spectre inputs default to zero. A bin selects one slope per
//! field. Of 108 P bins in __tt.pm3.spice, 72 select vth0_slope and 36
//! select vth0_slope1. Neither this file nor .pm3.spice selects slope2.
//! The SF *_diff_N offsets shift the nominal bin and supply no local draw.
//!
//! SG13G2 mos_tt_mismatch, PSP103. sg13g2_moslv_mismatch.lib declares
//! eight coefficients. In sg13g2_moslv_mod_mismatch.lib, mm_ok=1 enables
//! four instance draws. For W and L in metres, DELVTO and FACTUO spreads
//! divide by sqrt(m*l*w*1e12). W and L get fixed 4 nm and 2 nm spreads.
//! The source hashes are in scripts/osdi-inputs.sha256.
//!
//! These reduced cards exercise elaboration without loading native models.
//! With the model trees configured, also compare the declared coefficients
//! against both kits, including the zero and unselected alternatives.
use super::*;

const NFET: &str = "toxe_slope=3.443e-3 vth0_slope=3.356e-3 vth0_slope1=7.356e-3 \
    voff_slope=.007 nfactor_slope=0 lint_slope=0 wint_slope=0";
const PFET: &str = "toxe_slope=4.443e-3 toxe_slope1=6.443e-3 toxe_slope2=3.443e-3 \
    vth0_slope=5.856e-3 vth0_slope1=7.356e-3 vth0_slope2=4.356e-3 \
    voff_slope=0 voff_slope1=0 voff_slope2=.007 \
    nfactor_slope=.1 nfactor_slope1=.1 nfactor_slope2=0 lint_slope=0 wint_slope=0";
const NMOS: &str = "delvto_mm=.0039 factuo_mm=.005 dw_mm=4e-9 dl_mm=2e-9";
const PMOS: &str = "delvto_mm=.0022 factuo_mm=.0033 dw_mm=4e-9 dl_mm=2e-9";

// Increase each independent area factor by four, then all three together.
const SIZES: [(u32, u32, u32, f64); 5] = [
    (1, 1, 1, 1.),
    (4, 1, 1, 0.5),
    (1, 4, 1, 0.5),
    (1, 1, 4, 0.5),
    (4, 4, 4, 0.125),
];

fn close(field: &str, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 8. * f64::EPSILON * expected.abs(),
        "{field}: {actual:e} vs {expected:e}"
    );
}

#[test]
fn sky130_bsim4_model_slopes_follow_drawn_area() -> Result<()> {
    // The N alternate changes only VTH0. Probe the P slope2 coefficients
    // explicitly to check their units without claiming a bin selects them.
    for (mos, slopes, vt, other, expected) in [
        ("nmos", NFET, "", "", [0.003356, 0.003443, 0.007, 0.]),
        ("nmos", NFET, "1", "", [0.007356, 0.003443, 0.007, 0.]),
        ("pmos", PFET, "", "", [0.005856, 0.004443, 0., 0.1]),
        ("pmos", PFET, "1", "1", [0.007356, 0.006443, 0., 0.1]),
        ("pmos", PFET, "2", "2", [0.004356, 0.003443, 0.007, 0.]),
    ] {
        let polarity = if mos == "nmos" { 1. } else { -1. };
        let oxide = if mos == "nmos" { 4.148e-9 } else { 4.23e-9 };
        let [vth0, toxe, voff, nfactor] = expected;
        for (w, l, mult, scale) in SIZES {
            for z in [-1., 0., 1.] {
                let deck = elaborate(&format!(
                    ".param {slopes}\n\
                     .param w={w} l={l} mult={mult} z={z} oxide={oxide} pol={polarity}\n\
                     .param k={{z/sqrt(l*w*mult)}}\n\
                     .model dut {mos} level=54 vth0={{pol*0.5+k*vth0_slope{vt}}} \
                      toxe={{oxide+oxide*k*toxe_slope{other}}} voff={{-0.1+k*voff_slope{other}}} \
                      nfactor={{1.5+k*nfactor_slope{other}}} lint={{k*lint_slope}} wint={{k*wint_slope}} u0=0.05\n\
                     M1 d g 0 0 dut w={w}u l={l}u"
                ))?;
                let model = &deck.models["dut"];
                assert_eq!(model.model_type, "bsim4_ecl");
                let params: Env = model.numeric.iter().cloned().collect();
                for (field, base, spread) in [
                    ("vth0", polarity * 0.5, vth0),
                    ("toxe", oxide, oxide * toxe),
                    ("voff", -0.1, voff),
                    ("nfactor", 1.5, nfactor),
                    ("lint", 0., 0.),
                    ("wint", 0., 0.),
                    ("u0", 0.05, 0.),
                    ("type", polarity, 0.),
                ] {
                    close(field, params[field], base + z * scale * spread);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn sky130_sf_bin_offsets_are_independent_of_local_mismatch() -> Result<()> {
    // NFET bin 0, .pm3.spice and __sf.corner.spice. Supply a controlled
    // standard normal in place of the normally inactive Spectre input.
    let input = cards(
        ".param vth0_diff_0=-.10867 u0_diff_0=-.006001 vth0_slope=.003356\n\
         .param vth0_slope_spectre={agauss(0,1,1)}\n\
         .model dut nmos level=54 u0={.030197+u0_diff_0} \
         vth0={.49439+vth0_diff_0+vth0_slope_spectre*vth0_slope}\n\
         M1 d g 0 0 dut w=1u l=1u",
    );
    let template = Template::new(&input, 0)?;
    let sample = |ledger: &DrawLedger| -> Result<Env> {
        let key = template.draw_key(0).frozen(ledger);
        let ((deck, ..), _) =
            template.elaborate_sample(0, key, &mut BTreeSet::new(), None, None)?;
        Ok(deck.models["dut"].numeric.iter().cloned().collect())
    };
    let ledger = DrawLedger::default();
    let nominal = sample(&ledger)?;
    let sites = ledger.sites();
    assert_eq!(sites.labels.len(), 1);
    let id = *sites.labels.keys().next().unwrap();
    let shifted = sample(&DrawLedger::shifted(id, 1.))?;
    close("vth0", nominal["vth0"], 0.38572);
    close("vth0", shifted["vth0"], 0.389076);
    close("u0", nominal["u0"], 0.024196);
    assert_eq!(nominal["u0"], shifted["u0"]);
    Ok(())
}

#[test]
fn sg13g2_psp103_local_draws_separate_geometry_from_area_scaling() -> Result<()> {
    for (params, polarity, avt, af) in [(NMOS, 1, 0.0039, 0.005), (PMOS, -1, 0.0022, 0.0033)] {
        for (w, l, m, scale) in SIZES {
            for enabled in [0, 1] {
                let input = cards(&format!(
                    ".param {params}\n\
                     .param w={w}u l={l}u m={m} mm_ok={enabled}\n\
                     .param on={{mm_ok != 1 ? 0 : 1}} area={{sqrt(m*l*w*1e12)}}\n\
                     .model dut psp103va type={polarity}\n\
                     N1 d g 0 0 dut w={{agauss(w,dw_mm,on)}} l={{agauss(l,dl_mm,on)}} \
                     delvto={{agauss(0,delvto_mm/area,on)}} factuo={{agauss(1,factuo_mm/area,on)}}"
                ));
                let template = Template::new(&input, 0)?;
                let sample = |ledger: &DrawLedger| -> Result<Env> {
                    let key = template.draw_key(0).frozen(ledger);
                    let ((deck, ..), _) =
                        template.elaborate_sample(0, key, &mut BTreeSet::new(), None, None)?;
                    let model = &deck.models["dut"];
                    assert_eq!(model.model_type, "psp103va");
                    assert!(model
                        .numeric
                        .contains(&("type".into(), f64::from(polarity))));
                    let args = &deck.elements()[0].args[1..];
                    args.as_chunks::<2>()
                        .0
                        .iter()
                        .map(|[name, v]| Ok((name.clone(), crate::expr::scalar(v)?)))
                        .collect()
                };
                let discovery = DrawLedger::default();
                let nominal = sample(&discovery)?;
                let sites = discovery.sites();
                let axes = [
                    ("w", f64::from(w) * 1e-6, 4e-9),
                    ("l", f64::from(l) * 1e-6, 2e-9),
                    ("delvto", 0., avt * scale),
                    ("factuo", 1., af * scale),
                ];
                assert_eq!(sites.labels.len(), axes.len());
                for (axis, _, _) in axes {
                    let label = format!("n1.{axis}.[0]");
                    let (&id, _) = sites
                        .labels
                        .iter()
                        .find(|(_, name)| **name == label)
                        .unwrap_or_else(|| panic!("missing {label} in {:?}", sites.labels));
                    let ledger = DrawLedger::shifted(id, 1.);
                    let shifted = sample(&ledger)?;
                    assert!(ledger.matches(&sites));
                    for (field, base, sigma) in axes {
                        close(field, nominal[field], base);
                        let active = enabled == 1 && field == axis;
                        close(
                            field,
                            shifted[field],
                            if active { base + sigma } else { base },
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn declared_coefficients_match_configured_model_trees() -> Result<()> {
    use crate::env_compat::{OSDI_DIR, SKY130_MODELS};

    fn coefficients(fields: &str, prefix: &str) -> Result<Env> {
        param_defs(fields)?
            .into_iter()
            .map(|(key, raw)| Ok((format!("{prefix}{key}"), crate::expr::scalar(&raw)?)))
            .collect()
    }

    fn compare(path: &Path, expected: &Env) -> Result<()> {
        let mut found = Env::new();
        for line in std::fs::read_to_string(path)?.lines() {
            let (cmd, fields) = split(line);
            if cmd.eq_ignore_ascii_case(".param") {
                found.extend(coefficients(fields, "")?);
            }
        }
        assert_eq!(&found, expected, "{}", path.display());
        Ok(())
    }

    for (cell, slopes, count) in [("nfet_01v8", NFET, 7), ("pfet_01v8", PFET, 14)] {
        let prefix = format!("sky130_fd_pr__{cell}__");
        let expected = coefficients(slopes, &prefix)?;
        assert_eq!(expected.len(), count);
        if let Some(root) = SKY130_MODELS.get() {
            let path = Path::new(&root)
                .join("cells")
                .join(cell)
                .join(format!("{prefix}mismatch.corner.spice"));
            compare(&path, &expected)?;
        }
    }
    let mut expected = coefficients(NMOS, "sg13g2_lv_nmos_")?;
    expected.extend(coefficients(PMOS, "sg13g2_lv_pmos_")?);
    assert_eq!(expected.len(), 8);
    if let Some(root) = OSDI_DIR.get() {
        let path = Path::new(&root).join("ihp_sg13g2/models/sg13g2_moslv_mismatch.lib");
        if path.is_file() {
            compare(&path, &expected)?;
        }
    }
    Ok(())
}
