//! Q-card routing, thermal defaults and the SG13G2 external-temperature wrapper.
#![forbid(unsafe_code)]
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

fn model(name: &str) -> Option<PathBuf> {
    let path = osdi_dir::osdi_dir()
        .join("osdi")
        .join(format!("{name}.osdi"));
    if !path.is_file() {
        eprintln!("skipping optional model {}", path.display());
        return None;
    }
    Some(path)
}

fn dc(lib: &Path, cards: &str, probe: &str) -> (f64, String) {
    let dir = test_dir::create("bipolar");
    let path = dir.join("dut.sp");
    fs::write(
        &path,
        format!("bipolar\nVc c 0 1.2\nVb b 0 0.8\n{cards}\n.end\n"),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .env_remove("ZAMS_NGSPICE_COMPAT")
        .args(["dc", "--netlist"])
        .arg(path)
        .arg("--osdi")
        .arg(lib)
        .args(["--probe", probe])
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    let err = String::from_utf8(out.stderr).unwrap();
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(out.status.success(), "{cards}\n{err}\n{stdout}");
    let value = stdout.lines().last().unwrap().parse::<f64>().unwrap();
    assert!(value.is_finite());
    (value, err)
}

#[test]
fn vbic_defaults_off_only_without_thermal_pin_and_respects_overrides() {
    let Some(lib) = model("vbic_1p3") else { return };
    let run = |pins: &str, card: &str, args: &str| {
        dc(&lib, &format!(".param rt=200\n.model dut npn level=9 rth={{rt}} {card}\nQ1 c b 0 {pins} dut {args}"), "i(vc)")
    };
    let (cold, warning) = run("0", "", "");
    assert!(
        warning.contains("rth > 0") && warning.contains("sw_et=0"),
        "{warning}"
    );
    let (hot, warning) = run("0", "", "sw_et=1");
    assert!(!warning.contains("sw_et=0"));
    assert!(hot < cold && cold < 0.);
    for (pins, card, args, expected) in [
        ("0", "", "sw_et=0", cold),
        ("0", "", "selft=1", hot),
        ("0", "selft=1", "", hot),
        ("0", "sw_et=1", "selft=0", cold),
        ("0 t", "", "", hot),
        ("0 t", "", "sw_et=0", cold),
    ] {
        let (actual, warning) = run(pins, card, args);
        assert_eq!(actual.to_bits(), expected.to_bits(), "{pins} {card} {args}");
        assert!(!warning.contains("defaulting"), "{warning}");
    }
    let (_, warning) = dc(
        &lib,
        "Q1 c b 0 0 dut\n.model dut npn level=9 rth=0",
        "i(vc)",
    );
    assert!(!warning.contains("defaulting"));
}

#[test]
fn bipolar_pin_counts_preserve_substrate_area_and_external_temperature() {
    for (name, level, heating) in [("vbic_1p3", 9, ""), ("hicumL2", 8, "flsh=1")] {
        let Some(lib) = model(name) else { continue };
        let run = |q: &str, card: &str, probe: &str| {
            dc(
                &lib,
                &format!("Q1 {q}\n.model dut npn level={level} {card}"),
                probe,
            )
            .0
        };
        let four = run("c b 0 0 dut", "", "i(vc)");
        assert!(four < 0.);
        assert_eq!(run("c b 0 dut", "", "i(vc)").to_bits(), four.to_bits());
        let doubled = run("(c b 0) dut 2", "", "i(vc)");
        assert!((doubled / four - 2.).abs() < 1e-8);
        let rise = run(
            "c b 0 0 theta dut",
            &format!("rth=200 {heating}"),
            "v(theta)",
        );
        assert!(rise > 0., "{name} {rise}");
        let fixed = run("c b 0 0 theta dut\nVt theta 0 3", "", "v(theta)");
        assert_eq!(fixed, 3.);
    }
}

#[test]
fn sg13g2_five_pin_wrapper_exposes_temperature() {
    let Some(lib) = model("vbic_1p3") else { return };
    let path = osdi_dir::osdi_dir().join("pdk_models/ihp-sg13g2-models/models/cornerHBT.lib");
    if !path.is_file() {
        return;
    }
    let cards = format!(
        ".lib \"{}\" hbt_typ\nX1 c b 0 0 theta npn13G2_5t",
        path.display()
    );
    let (rise, err) = dc(&lib, &cards, "v(theta)");
    assert!(rise > 0. && !err.contains("defaulting"), "{rise} {err}");
}
