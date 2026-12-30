#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{fs, process::Command};

fn op(deck: &str, args: &[&str]) -> String {
    let dir = test_dir::create("op");
    fs::write(dir.join("divider.sp"), deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .arg("op")
        .args(args)
        .arg("divider.sp")
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert!(output.status.success(), "{output:?}");
    let mut expected = String::new();
    for pair in args.windows(2).filter(|pair| pair[0] == "--osdi") {
        let path = zams_api::clean_canonicalize(std::path::Path::new(pair[1])).unwrap();
        let digest = zams_cli::pdk_install::sha256_file(&path).unwrap();
        expected.push_str(&format!(
            "OSDI realpath={} SHA-256={digest}\n",
            path.display()
        ));
    }
    assert_eq!(String::from_utf8(output.stderr).unwrap(), expected);
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn ordinary_divider_has_named_voltages_and_signed_source_current_at_every_budget() {
    let deck = "divider\nV1 in 0 1.8\nR1 in out 1k\nR2 out 0 2k\n.end";
    let csv = op(deck, &[]);
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("v(in),v(out),i(v1)"));
    let values: Vec<f64> = lines
        .next()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(values.len(), 3);
    assert!(lines.next().is_none());
    for (actual, expected) in values.iter().zip([1.8, 1.2, -6e-4]) {
        assert!((actual - expected).abs() < 1e-14, "{csv}");
    }
    for workers in ["1", "auto", "4", "8", "20", "32", "256"] {
        assert_eq!(csv, op(deck, &["--threads", workers]));
    }
}

#[test]
fn inductor_branch_uses_positive_terminal_orientation() {
    let deck = "rlc\nV1 in 0 2\nL1 in out 1u\nR1 out 0 1k\nC1 out 0 10p\n.end";
    assert_eq!(
        op(deck, &[]),
        "v(in),v(out),i(l1),i(v1)\n2,2,0.002,-0.002\n"
    );
}

#[test]
fn builtin_mos_and_diode_need_no_native_library() {
    let mos = "biased MOS
.model nch NMOS LEVEL=1 VTO=0.5 KP=200u LAMBDA=0.02
Vdd d 0 1.8
Vgs g 0 1.2
M1 d g 0 0 nch W=10u L=1u
.end";
    let csv = op(mos, &[]);
    assert!(
        csv.starts_with("v(d),v(g),i(vdd),i(vgs)\n1.8,1.2,-"),
        "{csv}"
    );
    assert_eq!(csv, op(mos, &["--threads", "32"]));

    let diode = op(include_str!("../analysis/diode.sp"), &[]);
    let (header, value) = diode.trim().split_once('\n').unwrap();
    assert_eq!(header, "v(out)");
    let expected = 0.025 * (1.0_f64 + 1e-3 / 1e-12).ln();
    assert!((value.parse::<f64>().unwrap() - expected).abs() < 1e-8);
}

#[cfg(unix)]
#[test]
fn devices_selects_native_table_and_instance_overrides_savecurrents() {
    let dir = test_dir::create("op-native");
    let library = dir.join("mos.osdi");
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC"])
        .arg(fixture)
        .args(["-lm", "-o"])
        .arg(&library)
        .status()
        .unwrap()
        .success());
    let deck = "device selection
.option savecurrents
.model bin mos4
V1 in 0 1
M1 in 0 0 0 bin rd=0
M2 in 0 0 0 bin rd=0
.end";
    let path = library.to_str().unwrap();
    let saved = op(deck, &["--osdi", path]);
    let header = saved.lines().next().unwrap();
    for label in ["v(in)", "i(v1)"] {
        assert!(header.split(',').any(|name| name == label), "{saved}");
    }
    let all = op(deck, &["--devices", "--osdi", path]);
    assert!(all.starts_with("instance,gm_S,gds_S,"));
    assert_eq!(all.lines().count(), 3);
    let selected = op(deck, &["--osdi", path, "--devices", "--instance", "M2"]);
    assert_eq!(selected.lines().count(), 2);
    assert_eq!(selected.lines().nth(1), all.lines().nth(2));
    fs::remove_dir_all(dir).unwrap();
}
