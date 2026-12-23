// SPDX-License-Identifier: Apache-2.0
//! Exercise native calls through the actual CLI, including the private ABI probe.
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};
const BIN: &str = env!("CARGO_BIN_EXE_zams");
const NAMES: [&str; 5] = ["bsimcmg_va", "asmhemt", "mvsg_cmc", "hisimhv_va", "bsimimg"];

fn build(dir: &Path, family: usize, name: &str, options: &[&str]) -> PathBuf {
    let path = dir.join(format!("{name}.osdi"));
    let flag = format!("-DFAMILY={family}");
    let mut flags = options.to_vec();
    flags.push(&flag);
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_family.c"),
        &path,
        &flags,
    );
    path
}

fn run(lib: &Path, text: &str, mode: &[&str]) -> Output {
    let path = lib.with_extension(if text.starts_with("simulator") {
        "scs"
    } else {
        "sp"
    });
    fs::write(&path, text).unwrap();
    let out = Command::new(BIN)
        .args(mode)
        .arg("--netlist")
        .arg(path)
        .arg("--osdi")
        .arg(lib)
        .output()
        .unwrap();
    assert!(out.status.code().is_some(), "signal: {out:?}");
    out
}
fn success(out: Output) -> String {
    assert!(out.status.success(), "{out:?}");
    String::from_utf8(out.stdout).unwrap()
}
fn id(out: Output) -> f64 {
    success(out)
        .lines()
        .last()
        .unwrap()
        .split(',')
        .nth(7)
        .unwrap()
        .parse()
        .unwrap()
}
fn spice(card: &str, element: &str, sign: i32, params: &str) -> String {
    format!("* predictive, not silicon-correlated\n.model asap7 {card}\nVd d 0 {}\nVg g 0 {}\n{element}1 d g 0 0 asap7 {params}\n.end\n",sign as f64*0.6,sign as f64*0.7)
}

#[test]
fn cmg_level72_binds_real_dso_np() {
    let dir = native::build_dir();
    for dev in [false, true] {
        let lib = build(
            &dir,
            0,
            if dev { "dev" } else { "type" },
            if dev { &["-DDEVTYPE"] } else { &[] },
        );
        for (kind, sign) in [("nmos", 1), ("pmos", -1)] {
            let key = if dev { "devtype" } else { "type" };
            let direct = format!(
                "bsimcmg_va {key}={}",
                if dev && sign < 0 { 0 } else { sign }
            );
            let a = id(run(
                &lib,
                &spice(&format!("{kind} level=72"), "M", sign, "nfin=3"),
                &["op"],
            ));
            let b = id(run(&lib, &spice(&direct, "N", sign, "nfin=3"), &["op"]));
            assert_eq!(a.to_bits(), b.to_bits());
            assert!(a * sign as f64 > 0.);
        }
    }
}

#[test]
fn asap7_nfin_geometry() {
    let dir = native::build_dir();
    let lib = build(&dir, 0, "cmg", &[]);
    let op = |p: &str| run(&lib, &spice("nmos level=72", "M", 1, p), &["op"]);
    for n in [1, 2, 3, 20] {
        let a = id(op(&format!("nfin={n} w={}n", 27 * n)));
        assert_eq!(a, id(op(&format!("nfin={n}"))));
    }
    assert_ne!(id(op("nfin=4")), id(op("nfin=2 nf=2")));
    for p in ["nfin=0", "nfin=-1", "nfin=NaN", "nfin=2.5", "nfin=3 w=54n"] {
        let out = op(p);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("cmg.sp:5"),
            "{out:?}"
        );
    }
}

#[test]
fn asap7_clean_card_always_reports_predictive() {
    let dir = native::build_dir();
    let lib = build(&dir, 0, "cmg", &[]);
    for version in [" version=107", "", " version=111"] {
        let deck = format!("* clean card\n.model nmos_rvt nmos level=72{version}\nVd d 0 0.6\nVg g 0 0.7\nM1 d g 0 0 nmos_rvt nfin=3\n.end\n");
        let out = run(&lib, &deck, &["op"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success()
                && err.contains("predictive, not silicon-correlated")
                && !err.contains("omitted"),
            "{out:?}"
        );
    }
}

#[cfg(unix)]
#[test]
fn osdi_probe_rejects_early_success_exit() {
    let dir = native::build_dir();
    let src = dir.join("early.c");
    let lib = dir.join("early.osdi");
    fs::write(
        &src,
        "#include <unistd.h>\n__attribute__((constructor)) static void early(void) { _exit(0); }\n",
    )
    .unwrap();
    native::compile(&src, &lib, &[]);
    let out = run(&lib, &spice("nmos level=72", "M", 1, "nfin=3"), &["op"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && err.contains("osdi_probe_failed")
            && err.contains("missing OSDI probe completion"),
        "{out:?}"
    );
}

#[test]
fn asap7_card_dialects() {
    let dir = native::build_dir();
    let lib = build(&dir, 0, "cmg", &["-DDEVTYPE"]);
    let h = run(
        &lib,
        &spice(
            "pmos level=72\n+ version=107\n* continuation\n+ shmod=1",
            "M",
            -1,
            "nfin=3",
        ),
        &["op"],
    );
    assert!(
        String::from_utf8_lossy(&h.stderr).contains("version=107"),
        "{h:?}"
    );
    let expected = id(h);
    for model in ["bsimcmg type=p", "pmos level=72"] {
        let s=format!("simulator lang=spectre\nmodel asap7 {model} version=107 shmod=1\nVd (d 0) vsource dc=-0.6\nVg (g 0) vsource dc=-0.7\nM1 (d g 0 0) asap7 nfin=3\n");
        let out = run(&lib, &s, &["op"]);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("version=107"),
            "{out:?}"
        );
        assert_eq!(expected.to_bits(), id(out).to_bits());
    }
}

#[test]
fn cmg_hemt_hv_flag_matrix() {
    let dir = native::build_dir();
    for (family, name) in NAMES.iter().enumerate() {
        let lib = build(&dir, family, name, &[]);
        for flags in 0..8 {
            let (sh, nqs, noise) = (flags & 1, (flags >> 1) & 1, flags >> 2);
            let card = if family == 3 { "nmos level=73" } else { name };
            for t in ["", "0", "th"] {
                let extra = if t == "th" {
                    "Rth th 0 1k\nCth th 0 1n"
                } else {
                    ""
                };
                let deck=format!("* flags\n.model dut {card} shmod={sh} nqsmod={nqs} tnoimod={noise}\nVd dd 0 0.6\nRd dd d 100\nVg g 0 0.7 ac 1\nN1 d g 0 0 {t} dut\n{extra}\n.dc Vg 0.7 0.7 0.1\n.noise v(d) Vg lin 2 1e6 2e6\n.end\n");
                let probe = if t == "th" {
                    "v(d),i(Vd),v(th)"
                } else {
                    "v(d),i(Vd)"
                };
                let result = success(run(&lib, &deck, &["dc", "--probe", probe]));
                let row: Vec<f64> = result
                    .lines()
                    .last()
                    .unwrap()
                    .split(',')
                    .map(|x| x.parse().unwrap())
                    .collect();
                if t == "th" {
                    let rise = -row[1] * row[2] * 500. * f64::from(sh);
                    assert!((row[3] - rise).abs() < 1e-8, "{row:?}");
                }
                let psd = success(run(&lib, &deck, &["noise"]));
                let measured: f64 = psd
                    .lines()
                    .last()
                    .unwrap()
                    .split(',')
                    .nth(1)
                    .unwrap()
                    .parse()
                    .unwrap();
                let expected = (1e-20 * (1. + f64::from(noise))
                    + 4. * 1.380649e-23 * 300.15 / 100.)
                    / (0.01_f64 + 0.000101).powi(2);
                assert!((measured / expected - 1.).abs() < 1e-4, "{psd}");
            }
        }
    }
}

#[test]
fn osdi_family_abi_no_crash() {
    let dir = native::build_dir();
    for (family, name) in NAMES.iter().enumerate() {
        for (minor, stride) in [
            (3, 0),
            (4, 352),
            (4, 360),
            (5, 360),
            (5, 368),
            (5, 376),
            (5, 400),
        ] {
            let version = format!("-DMINOR={minor}");
            let layout = format!("-DSTRIDE={stride}");
            let mut opts = vec![version.as_str()];
            if stride > 0 {
                opts.push(&layout);
            }
            let deck =
                format!("* ABI\n.model dut {name}\nVd d 0 0.6\nVg g 0 0.7\nN1 d g 0 0 dut\n.end\n");
            let lib = build(&dir, family, "valid", &opts);
            success(run(&lib, &deck, &["op"]));
            for bias in ["NaN", "1e30"] {
                let out = run(&lib, &deck.replace("0.6", bias), &["op"]);
                assert!(
                    !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("zams:"),
                    "{out:?}"
                );
            }
            let bad = dir.join("wrong.osdi");
            fs::copy(&lib, &bad).unwrap();
            fs::write(bad.with_added_extension("sha256"), "0".repeat(64)).unwrap();
            let out = run(&bad, &deck, &["op"]);
            assert!(
                !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("SHA-256"),
                "{out:?}"
            );
            let short = dir.join("short.osdi");
            fs::write(&short, &fs::read(lib).unwrap()[..16]).unwrap();
            for path in [
                short,
                build(
                    &dir,
                    family,
                    "offset",
                    &[&opts[..], &["-DBAD_OFFSET"]].concat(),
                ),
                build(
                    &dir,
                    family,
                    "null",
                    &[&opts[..], &["-DNULL_EVAL"]].concat(),
                ),
            ] {
                let out = run(&path, &deck, &["op"]);
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(
                    !out.status.success()
                        && err.contains("osdi_probe_failed")
                        && !err.contains("signal:"),
                    "{out:?}"
                );
            }
        }
    }
}

#[test]
fn cmc_150_cases() {
    let dir = native::build_dir();
    for (index, name) in ["bsimcmg", "asmhemt", "mvsg", "hisimhv", "bsimimg"]
        .iter()
        .enumerate()
    {
        build(&dir, index, name, &[]);
    }
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/cmc_qa.py"))
        .args(["--mock", "--zams", BIN, "--models"])
        .arg(dir)
        .output()
        .unwrap();
    let rows = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        rows.lines().count(),
        150,
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    for row in rows.lines() {
        assert!(row.contains("mock_checked"), "{row}");
    }
    assert!(out.status.success());
}
