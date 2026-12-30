//! D2-W2. See silicon_corpus/README.md for the model bundle and parity gate.
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::{fs, path::PathBuf, process::Command};

const DEVICES: &str = include_str!("../silicon_corpus/devices.inc");
const PRINT_STEP: f64 = 5e-12;
const SAMPLES: usize = 200;

struct Family {
    name: &'static str,
    circuits: &'static [&'static str],
    cards: &'static str,
}

macro_rules! corpus {
    ($($family:ident { $($case:ident),+ }),+ $(,)?) => {
        const FAMILIES: &[Family] = &[$($family::FAMILY),+];
        $(mod $family {
            use super::*;
            pub(super) const FAMILY: Family = Family {
                name: stringify!($family),
                circuits: &[$(stringify!($case)),+],
                cards: include_str!(concat!("../silicon_corpus/", stringify!($family), ".inc")),
            };
            $(#[test]
            #[ignore = "requires third_party/osdi"]
            fn $case() {
                compare(&FAMILY, stringify!($case));
            })+
        })+
    };
}

corpus! {
    buffer { inverter, two_stage, tapered, current_starved, tristate },
    logic { nand2, nor2, and2, or2, xor2 },
    switch { n_pass, p_pass, transmission_gate, sample_hold, mux2 },
    amplifier { resistive_load, degenerated, diode_load, active_load, cascode },
    differential { resistive_tail, current_tail, mirror_load, source_degenerated, p_input },
    mirror { n_sink, p_source, scaled_sink, widlar, cascoded_sink },
}

fn deck(family: &Family, case: &str, models: &str) -> String {
    format!(
        "* SG13G2 {}/{case}\n\
         .option temp=27 tnom=27 reltol=1e-4 abstol=1e-12 vntol=1e-6 method=trap\n\
         {models}\n{DEVICES}\n{}\n\
         Vdd vp 0 1.2\n\
         Vin in 0 PWL(0 0 100p 0 250p 1.2 500p 1.2 650p 0)\n\
         Xdut in out vp {case}\n\
         Cload out 0 10f\n\
         .tran 5p 1n 0 0.5p\n.end\n",
        family.name, family.cards,
    )
}

#[test]
fn offline_inventory_flattens_thirty_distinct_circuits() {
    use std::collections::BTreeSet;
    use zams_solve::parse_spice_str;
    let mut circuits = BTreeSet::new();
    assert_eq!(FAMILIES.len(), 6);
    for family in FAMILIES {
        assert_eq!(family.circuits.len(), 5);
        for &case in family.circuits {
            // Flattening needs model names but never loads a native library.
            let models = ".model sg13g2_lv_nmos_psp psp103va\n.model sg13g2_lv_pmos_psp psp103va";
            let parsed = parse_spice_str(&deck(family, case, models), None).unwrap();
            let elements = parsed.elements();
            assert_eq!(parsed.tran, Some((PRINT_STEP, 1e-9)));
            assert!(
                elements.iter().any(|e| {
                    e.kind == 'n'
                        && e.nodes.len() == 4
                        && matches!(
                            e.args[0].as_str(),
                            "sg13g2_lv_nmos_psp" | "sg13g2_lv_pmos_psp"
                        )
                        && e.nodes.iter().any(|n| n == "out")
                }),
                "{case} lacks a PSP103 output device"
            );
            // Compare the expanded primitive cards, ignoring instance names.
            let cards: Vec<_> = elements
                .iter()
                .map(|e| (e.kind, e.nodes.clone(), e.args.clone()))
                .collect();
            assert!(circuits.insert(cards), "duplicate circuit {case}");
        }
    }
    assert_eq!(circuits.len(), 30);
}

// Check the printed grid independently of the CLI verifier. A disconnected
// output or empty/truncated CSV must not pass just because both engines agree.
fn check_trace(csv: &str) -> Result<(), String> {
    let mut lines = csv.lines();
    if lines.next() != Some("time_s,v(out)") {
        return Err("missing v(out) trace".into());
    }
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for i in 1..=SAMPLES {
        let (t, v) = lines
            .next()
            .and_then(|line| line.split_once(','))
            .ok_or_else(|| format!("missing sample {i}"))?;
        let t: f64 = t
            .parse()
            .map_err(|_| format!("invalid time at sample {i}"))?;
        let v: f64 = v
            .parse()
            .map_err(|_| format!("invalid voltage at sample {i}"))?;
        let expected = PRINT_STEP * i as f64;
        if !t.is_finite() || !v.is_finite() || (t - expected).abs() > 8. * f64::EPSILON * expected {
            return Err(format!("invalid sample {i}: {t:e} s, {v:e} V"));
        }
        min = min.min(v);
        max = max.max(v);
    }
    if lines.next().is_some() {
        return Err("unexpected rows after tstop".into());
    }
    if max - min < 0.05 {
        return Err(format!("insufficient output swing ({min:e}..{max:e} V)"));
    }
    Ok(())
}

#[test]
fn offline_trace_checks_grid_coverage_and_output_activity() {
    use std::fmt::Write;
    let mut csv = String::from("time_s,v(out)\n");
    for i in 1..=SAMPLES {
        writeln!(csv, "{:e},{}", PRINT_STEP * i as f64, u8::from(i == 20)).unwrap();
    }
    check_trace(&csv).unwrap();
    for invalid in [
        csv.lines().take(SAMPLES).collect::<Vec<_>>().join("\n"),
        csv.replace(",1\n", ",0\n"),
        csv.replace(",1\n", ",NaN\n"),
        csv.replacen("5e-12,", "0,", 1),
        format!("{csv}1e-9,0\n"),
    ] {
        assert!(check_trace(&invalid).is_err());
    }
}

struct TestDir(PathBuf);
impl Drop for TestDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn compare(family: &Family, case: &str) {
    let bundle = zams_api::clean_canonicalize(&osdi_dir::osdi_dir())
        .expect("missing third_party/osdi or ZAMS_OSDI_DIR");
    let version = Command::new(zams_cli::env_compat::bundled_ngspice(&bundle))
        .arg("--version")
        .output()
        .unwrap();
    assert!(
        version.status.success()
            && String::from_utf8_lossy(&version.stdout)
                .split_whitespace()
                .any(|word| word == "ngspice-47"),
        "expected bundled ngspice-47"
    );
    let models = fs::read_to_string(bundle.join("decks/ihp_sg13g2_lv_flat.mod"))
        .expect("missing flattened SG13G2 mos_tt model cards");
    let dir = std::env::temp_dir().join(format!(
        "xezim-silicon-{}-{}-{case}",
        std::process::id(),
        family.name
    ));
    fs::create_dir(&dir).unwrap();
    let dir = TestDir(dir);
    fs::write(dir.0.join("dut.sp"), deck(family, case, &models)).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir.0)
        .args(["sim", "--netlist", "dut.sp", "--probe", "v(out)", "--osdi"])
        .arg(bundle.join("osdi/psp103.osdi"))
        .arg("--osdi-dir")
        .arg(bundle)
        .args(["--verify-ngspice", "--atol", "2e-3", "--rtol", "0"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    check_trace(std::str::from_utf8(&output.stdout).unwrap()).unwrap();
}
