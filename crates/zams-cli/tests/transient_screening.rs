//! Exercise the real CLI and independently read each deck's .measure result.
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;
#[path = "support/variation.rs"]
mod support;

use std::{fs, path::Path, process::Command};
use support::{
    json::{parse, Json},
    Fixture,
};

const RC: &str = "* two-pole ramp response
.param drive=700
Vin in 0 PWL(0 0 2n 1)
R1 in mid {drive}
C1 mid 0 0.4p
R2 mid out 1.2k
C2 out 0 0.6p
.tran 2p 2n
.options method=trap reltol=1e-8 vntol=1e-12
.sens V(out)
.end
";

const MOS: &str = "* PMOS gain stage with a shared model
Vbias vdd 0 PWL(0 1.2 2n 1.2)
Vsig gate 0 PWL(0 .64 2n .44)
Rload 0 out 2k
M1 out gate vdd vdd p1 w=10u l=1u
Cload out 0 .4p
M2 sibling gate vdd vdd p1 w=5u l=1u
R2 0 sibling 2k
.model p1 pmos(level=1 vto=-.42 kp=120u lambda=.02)
.tran 2p 2n
.options method=trap reltol=1e-8 vntol=1e-12
.end
";

const FILES: [&str; 4] = [
    "01_nominal.sp",
    "02_top1_plus.sp",
    "03_top1_minus.sp",
    "04_top2_plus.sp",
];

fn measure(dir: &Path, file: &str, engine: &Path, mode: &str) -> f64 {
    let output = Command::new(engine)
        .current_dir(dir)
        .args([mode, file])
        .output()
        .unwrap();
    assert!(output.status.success(), "{file} {output:?}");
    // sim writes .measure reports to stderr. Batch ngspice uses stdout.
    let log = String::from_utf8([output.stdout, output.stderr].concat()).unwrap();
    let value = log.lines().find_map(|line| {
        let (key, value) = line.split_once('=')?;
        (key.trim() == "target").then(|| value.trim().parse::<f64>().unwrap())
    });
    value.unwrap_or_else(|| panic!("no measurement for {file}: {log}"))
}

fn verify(src: &str, stop: f64, expected: [&str; 2]) -> Fixture {
    let f = Fixture::new(src);
    let run = |threads| {
        fs::create_dir(f.0.join(threads)).unwrap();
        f.run(
            &[
                "sens",
                "test.sp",
                "--probe",
                "tran(v(out))",
                "--format",
                "json",
                "--threads",
                threads,
                "--top-k",
                "2",
                "--emit-ngspice",
                threads,
            ],
            0,
        )
    };
    let report = run("1");
    assert_eq!(report, run("4"));
    let manifest = cross_check(&f, stop, expected);
    let params = manifest["parameters"].array();
    let table = parse(&report);
    let rows = table["rows"].array();
    assert_eq!((params.len(), rows.len()), (2, 2));
    for (i, name) in expected.iter().enumerate() {
        let p = &params[i];
        assert_eq!(rows[i].array()[0].string(), *name);
        assert_eq!(rows[i].at(1), p["nominal"].number());
        assert_eq!(rows[i].at(2), p["derivative"].number());
        assert_eq!(
            p["contribution"].number(),
            (rows[i].at(1) * rows[i].at(2)).abs()
        );
        assert_eq!(p["delta"].number(), 0.01 * rows[i].at(1).abs());
        assert_eq!(
            p["delta_m_pred"].number(),
            rows[i].at(2) * p["delta"].number()
        );
    }
    f
}

fn cross_check(f: &Fixture, stop: f64, expected: [&str; 2]) -> Json {
    for file in FILES.into_iter().chain(["manifest.json"]) {
        assert_eq!(
            f.bytes(&format!("1/{file}")),
            f.bytes(&format!("4/{file}")),
            "{file}"
        );
    }
    let dir = f.0.join("1");
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 5);
    let manifest = parse(&fs::read_to_string(dir.join("manifest.json")).unwrap());
    assert_eq!(manifest["probe"].string(), "v(out)");
    assert_eq!(manifest["time_s"].number(), stop);
    assert_eq!(manifest["reverse_passes"].number(), 1.);
    let params = manifest["parameters"].array();
    for (i, name) in expected.iter().enumerate() {
        assert_eq!(params[i]["name"].string(), *name);
    }
    assert_eq!(
        manifest["top1_minus_delta_m_pred"].number(),
        -params[0]["delta_m_pred"].number()
    );
    assert_eq!(manifest["commands"].array().len(), 4);
    for (cmd, file) in manifest["commands"].array().iter().zip(FILES) {
        assert_eq!(cmd.string(), format!("ngspice -b {file}"));
    }
    let check = |engine: &Path, mode: &str| {
        let values = FILES.map(|file| measure(&dir, file, engine, mode));
        let [base, plus, minus, second] = values;
        let fd = (plus - minus) / (2. * params[0]["delta"].number());
        let adjoint = params[0]["derivative"].number();
        let error = ((fd - adjoint) / adjoint).abs();
        eprintln!("{engine:?} {expected:?} {values:?} adjoint={adjoint:e} fd={fd:e} relative_error={error:e}");
        assert!(error < 1e-3);
        assert!((plus - base).abs() > (second - base).abs());
        for (shift, param) in [plus - base, second - base].into_iter().zip(params) {
            assert!((shift / param["delta_m_pred"].number() - 1.).abs() < 0.02);
        }
        base
    };
    let zams = check(Path::new(env!("CARGO_BIN_EXE_zams")), "sim");
    if let Some(ngspice) = oracle::ngspice() {
        let independent = check(&ngspice, "-b");
        assert!((zams - independent).abs() < 1e-5);
    }
    manifest
}

#[test]
fn normalized_rc_ranking_and_independent_fd() {
    let f = verify(RC, 2e-9, ["c2", "r2"]);
    // The raw derivative for c1 exceeds that for r2 by many orders of magnitude.
    let ranked = f.run(
        &["sens", "test.sp", "--analysis", "tran", "--top-k", "4"],
        0,
    );
    let names: Vec<_> = ranked
        .lines()
        .skip(1)
        .map(|s| s.split(',').next().unwrap())
        .collect();
    assert_eq!(names, [r#""c2""#, r#""r2""#, r#""r1""#, r#""c1""#]);
}

#[test]
fn dual_ldo_measures_the_exact_terminal_time_after_many_small_steps() {
    // At 320 ps ngspice can finish a few ulps early and exit successfully
    // without printing a result for a FIND exactly at the analysis endpoint.
    verify(
        include_str!("../examples/dual_ldo/linear.sp"),
        320e-12,
        ["iss.dc", "rss"],
    );
}

#[test]
fn signed_mos_threshold_changes_only_the_ranked_instance() {
    let f = verify(MOS, 2e-9, ["m1.vto", "m1.m"]);
    let models = |file: &str| {
        fs::read_to_string(f.0.join("1").join(file))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with(".model"))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let before = models(FILES[0]);
    let after = models(FILES[1]);
    assert_eq!(before.len(), 2);
    assert_ne!(before[0], after[0]);
    assert_eq!(before[1], after[1]);
}

#[test]
fn name_breaks_exact_ties_even_when_display_truncates() {
    let f = Fixture::new(
        "* divider\nVd in 0 1\nRz in out 1k\nRa out 0 1k\n.tran 20p 2n\n.sens v(out)\n.end",
    );
    let csv = f.run(
        &[
            "sens",
            "test.sp",
            "--analysis",
            "tran",
            "--checkpoints",
            "4",
            "--top-k",
            "1",
            "--emit-ngspice",
            ".",
        ],
        0,
    );
    assert_eq!(csv.lines().count(), 2);
    assert!(csv.contains("\"vd.dc\""));
    let manifest = parse(&fs::read_to_string(f.0.join("manifest.json")).unwrap());
    assert_eq!(manifest["parameters"].array()[1]["name"].string(), "ra");
}

fn rejected(f: &Fixture, dir: &str, extra: &[&str], code: i32, reason: &str) {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args(["sens", "test.sp", "--emit-ngspice", dir])
        .args(extra)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(code), "{output:?}");
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(reason),
        "{output:?}"
    );
    assert!(output.stdout.is_empty(), "{output:?}");
}

#[test]
fn rejects_missing_unwritable_and_occupied_destinations() {
    let f = Fixture::new(RC);
    let args = ["--analysis", "tran"];
    rejected(&f, "missing", &args, 6, "--emit-ngspice");
    assert!(!f.0.join("missing").exists());
    rejected(&f, "test.sp", &args, 6, "directory");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let locked = f.0.join("locked");
        fs::create_dir(&locked).unwrap();
        fs::set_permissions(&locked, fs::Permissions::from_mode(0o555)).unwrap();
        rejected(&f, "locked", &args, 6, "--emit-ngspice");
        fs::set_permissions(&locked, fs::Permissions::from_mode(0o755)).unwrap();
        assert_eq!(fs::read_dir(locked).unwrap().count(), 0);
    }
    fs::write(f.0.join("manifest.json"), "preserve").unwrap();
    rejected(&f, ".", &args, 6, "already exists");
    assert_eq!(f.bytes("manifest.json"), b"preserve");
    assert_eq!(f.bytes("test.sp"), RC.as_bytes());
    assert!(FILES.iter().all(|file| !f.0.join(file).exists()));
}

#[test]
fn no_export_for_unsupported_or_incomplete_screens() {
    rejected(&Fixture::new(RC), ".", &[], 2, "transient sensitivity");
    for (circuit, reason) in [
        ("V1 out 0 PWL(0 0 2n 1)", "no supported"),
        ("V1 out 0 1", "at least two"),
        ("V1 out 0 1\nI1 out 0 0", "nonzero"),
        (
            "V1 a 0 1\nB1 in 0 V=V(a)*2\nR1 in out 1k\nR2 out 0 2k",
            "unsupported",
        ),
        (
            "V1 in 0 1\nR1 in out 1k\nR2 out 0 2k\n.step temp list 20 30",
            "single",
        ),
        (
            "V1 in 0 1\nR1 in out 1k\nR2 out 0 2k\n.control\nrun\n.endc",
            ".control",
        ),
    ] {
        let f = Fixture::new(&format!(
            "* rejected\n{circuit}\n.tran 20p 2n\n.sens v(out)\n.end"
        ));
        rejected(&f, ".", &["--analysis", "tran"], 3, reason);
        assert_eq!(fs::read_dir(&f.0).unwrap().count(), 1);
    }
}

#[test]
fn shared_design_parameter_moves_every_bound_card_with_one_reverse_pass() {
    let src = RC
        .replace("drive=700", "drive=700 load=0.6p")
        .replace("1.2k", "{drive*1.5}")
        .replace("out 0 0.6p", "out 0 {load}");
    let f = Fixture::new(&src);
    for dir in ["1", "4"] {
        fs::create_dir(f.0.join(dir)).unwrap();
        let report = parse(&f.run(
            &[
                "sens",
                "test.sp",
                "--design",
                "load,drive",
                "--analysis",
                "tran",
                "--probe",
                "v(out)",
                "--threads",
                dir,
                "--top-k",
                "1",
                "--emit-ngspice",
                dir,
            ],
            0,
        ));
        let work = &report["payload"]["work"];
        assert_eq!(work["taped"].number(), 1.);
        assert_eq!(work["adjoints"].number(), 1.);
        assert_eq!(work["plain"].number(), 0.);
        assert_eq!(work["fd"].number(), 0.);
        let displayed = report["payload"]["parameters"].array();
        assert_eq!(displayed.len(), 1);
        assert_eq!(displayed[0]["name"].string(), "drive");
    }
    let manifest = cross_check(&f, 2e-9, ["drive", "load"]);
    assert_eq!(manifest["axes"].string(), "design");
}

#[test]
fn no_design_fallback_and_no_nonstandard_mos_model_export() {
    let bad_model = Fixture::new(&MOS.replace("lambda=.02", "lambda=.02 cox=3m"));
    rejected(
        &bad_model,
        ".",
        &["--analysis", "tran", "--probe", "v(out)"],
        3,
        "cox",
    );
    assert_eq!(fs::read_dir(&bad_model.0).unwrap().count(), 1);
    let inactive = Fixture::new(&RC.replace("drive=700", "drive=700 unused=4"));
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&inactive.0)
        .args([
            "sens",
            "test.sp",
            "--design",
            "drive,unused",
            "--analysis",
            "tran",
            "--probe",
            "v(out)",
            "--emit-ngspice",
            ".",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("adjoint axis for unused"),
        "{out:?}"
    );
    assert_eq!(fs::read_dir(&inactive.0).unwrap().count(), 1);
}

#[test]
fn standalone_nominal_resolves_include_and_cli_override() {
    let f = Fixture::new(&RC.replace("R1 in mid {drive}", ".include arm.inc"));
    fs::write(f.0.join("arm.inc"), "R1 in mid {drive}\n").unwrap();
    fs::create_dir(f.0.join("independent")).unwrap();
    let csv = f.run(
        &[
            "sens",
            "test.sp",
            "--analysis",
            "tran",
            "--set",
            "drive=800",
            "--emit-ngspice",
            "independent",
        ],
        0,
    );
    assert_eq!(csv.lines().count(), 5);
    let dir = f.0.join("independent");
    let nominal = fs::read_to_string(dir.join(FILES[0])).unwrap();
    assert!(nominal.contains("r1 in mid 8e2"));
    assert!(!nominal.contains(".include") && !nominal.contains(".param"));
    let adjoint = f.run(
        &[
            "sens",
            "test.sp",
            "--analysis",
            "tran",
            "--set",
            "drive=800",
            "--top-k",
            "4",
        ],
        0,
    );
    assert_eq!(csv, adjoint);
    measure(&dir, FILES[0], Path::new(env!("CARGO_BIN_EXE_zams")), "sim");
}
