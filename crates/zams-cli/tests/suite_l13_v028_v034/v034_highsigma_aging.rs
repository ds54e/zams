//! End-to-end M34 ship gates. All cards and coefficients are synthetic.
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};
struct Fixture(PathBuf);
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
impl Fixture {
    fn new() -> Self {
        Self(test_dir::create("m34"))
    }
    fn write(&self, file: &str, s: &str) {
        fs::write(self.0.join(file), s).unwrap();
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap()
    }
    fn campaign(
        &self,
        name: &str,
        threads: &str,
        runs: &str,
        spec: &str,
        extra: &[&str],
    ) -> Output {
        let mut args = vec![
            "study",
            "mc",
            "--campaign",
            name,
            "--netlist",
            "test.sp",
            "--runs",
            runs,
            "--seed",
            "34",
            "--threads",
            threads,
            "--analysis",
            "dc",
            "--probe",
            "v(out)",
            "--spec",
            spec,
        ];
        args.extend_from_slice(extra);
        self.run(&args)
    }
    // A v1 ledger has a 40-byte header followed by length-prefixed frames.
    // Append order is scheduled, all raw metric and status bits are fixed.
    fn frames(&self, name: &str) -> Vec<Vec<u8>> {
        let bytes = fs::read(self.0.join(name).join("trials.zlg")).unwrap();
        let mut data = &bytes[40..];
        let mut frames = Vec::new();
        while !data.is_empty() {
            let n = u32::from_le_bytes(data[..4].try_into().unwrap()) as usize;
            assert!(n > 0);
            frames.push(data[..n].to_vec());
            data = &data[n..];
        }
        frames.sort();
        frames
    }

    fn report(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name).join("report.json")).unwrap()
    }
    fn soa(&self, deck: &str, params: Option<&str>, thermal: &str) -> Output {
        self.write("test.sp", deck);
        let mut args = vec!["sim", "--soa", "--netlist", "test.sp"];
        if let Some(params) = params {
            self.write("aging.txt", params);
            self.write("thermal.csv", thermal);
            args.extend(["--aging", "aging.txt", "--thermal-history", "thermal.csv"]);
        }
        self.run(&args)
    }
}
fn check(out: Output, success: bool) -> String {
    assert_eq!(out.status.success(), success, "{out:?}");
    assert!(
        !String::from_utf8_lossy(&out.stderr).contains("panicked"),
        "{out:?}"
    );
    String::from_utf8(out.stdout).unwrap()
}

const HIGH: &[&str] = &["--high-sigma"];
const NORMAL: &str = "normal\nV1 out 0 {agauss(0,1,1)}\nR1 out 0 1k\n.end";
#[test]
fn fixed_budget_thread_and_resume_identity() {
    let f = Fixture::new();
    f.write("test.sp", NORMAL);
    let s = "v(out) < 6";
    check(f.campaign("one", "1", "4096", s, HIGH), true);
    let report = f.report("one");
    let j = json::parse(&report);
    let p = &j["points"].array()[0];
    assert_eq!(p["status"].string(), "verified");
    assert!(
        (p["p_hat"].number() / 9.86587645e-10 - 1.).abs() < 0.15,
        "{report}"
    );
    assert!(p["ess"].number() >= 50. && p["beta_width"].number() <= 0.25);
    check(f.campaign("many", "20", "4096", s, HIGH), true);
    assert_eq!(report, f.report("many"));
    assert!(f.frames("one") == f.frames("many"));
    check(
        f.campaign("many", "1", "4096", s, &["--high-sigma", "--resume"]),
        true,
    );
    assert_eq!(report, f.report("many"));
    assert!(f.frames("one") == f.frames("many"));
    for (n, s, flags) in [
        ("4096", s, &["--resume"][..]),
        ("4097", s, &["--resume", "--high-sigma"]),
        ("4096", "v(out) < 5", &["--resume", "--high-sigma"]),
    ] {
        check(f.campaign("many", "1", n, s, flags), false);
    }
    check(
        f.campaign("scaled", "4", "4096", s, &["--scaled-sigma"]),
        false,
    );
    let report = f.report("scaled");
    let j = json::parse(&report);
    assert_eq!(j["method"].string(), "scaled_sigma_extrapolation");
    assert!(matches!(j["extrapolated"], Json::True));
    assert_eq!(j["points"].array()[0]["fit_abc"].array().len(), 3);
}

#[test]
fn nominal_laws_and_singular_correlations() {
    let f = Fixture::new();
    let deck = |law: &str, v: &str| {
        format!("simulator lang=spectre\nparameters a=0 b=0\nstatistics {{ process {{ {law} }} }}\nSource (out 0) vsource dc={v}\n")
    };
    f.write(
        "test.sp",
        &deck("vary a dist=gauss std=1 truncate tr=4", "a"),
    );
    check(f.campaign("cut", "4", "128", "v(out) < 6", HIGH), false);
    assert_eq!(
        json::parse(&f.report("cut"))["points"].array()[0]["p_hat"].number(),
        0.
    );
    f.write("test.sp", &deck("vary a dist=unif N=1", "a"));
    check(
        f.campaign("uniform", "4", "4096", "v(out) < 0.9", HIGH),
        true,
    );
    let p = json::parse(&f.report("uniform"))["points"].array()[0]["p_hat"].number();
    assert!((p - 0.05).abs() < 0.006, "{p}");
    for (name, rho, expr) in [("plus", 1, "(a+b)"), ("minus", -1, "(a-b)")] {
        let law = format!(
            "vary a dist=gauss std=1 vary b dist=gauss std=1 correlate param=[a b] cc={rho}"
        );
        f.write("test.sp", &deck(&format!("{law} truncate tr=-1"), expr));
        check(f.campaign(name, "4", "2048", "v(out) < 12", HIGH), true);
        let report = f.report(name);
        let j = json::parse(&report);
        let p = &j["points"].array()[0];
        assert!(
            (p["p_hat"].number() / 9.8659e-10 - 1.).abs() < 0.2,
            "{report}"
        );
        assert_eq!(p["centers"].array()[0].at(1), 0.);
        f.write("test.sp", &deck(&format!("{law} truncate tr=4"), expr));
        let bad = format!("bad{name}");
        check(f.campaign(&bad, "1", "16", "v(out) < 12", HIGH), false);
        assert!(f.report(&bad).contains("unsupported_distribution"));
    }
}

#[test]
fn unused_crossing_preserves_corner_and_rare_event_estimates() {
    let f = Fixture::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1055/ramp.sp");
    let estimate = |name: &str, deck: &str| {
        f.write("test.sp", deck);
        let run = |command: &str, options: &[&str]| {
            let mut args = vec![
                "study",
                command,
                "--netlist",
                "test.sp",
                "--analysis",
                "tran",
                "--spec",
                "pk < 0.6",
                "--threads",
                "4",
            ];
            args.extend_from_slice(options);
            check(f.run(&args), true)
        };
        let corner = json::parse(&run("corner", &["--extract", "wcd"]));
        let row = &corner["results"].array()[0];
        assert_eq!(row["status"].string(), "PASS");
        assert!((row["beta"].number() - 2.).abs() < 1e-8);
        let wcc = json::parse(&run("corner", &["--extract", "wcc"]));
        let worst = &wcc["results"].array()[0];
        assert_eq!(worst["status"].string(), "PASS");
        assert!((worst["value"].number() - 0.65).abs() < 1e-8);
        run(
            "mc",
            &[
                "--high-sigma",
                "--seed",
                "1",
                "--runs",
                "2000",
                "--campaign",
                name,
            ],
        );
        let report = json::parse(&f.report(name));
        let point = &report["points"].array()[0];
        assert_eq!(point["status"].string(), "verified");
        assert_eq!(point["solver_failures"].number(), 0.);
        assert_eq!(point["p_hat"].number(), point["p_all_fail"].number());
        (row["p_hat"].number(), point["p_hat"].number())
    };
    let peak_only = deck
        .lines()
        .filter(|s| !s.contains("late"))
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(estimate("peak", &peak_only), estimate("both", deck));
}

#[test]
fn nonfinite_ac_measurement_affects_only_the_corner_that_needs_it() {
    let f = Fixture::new();
    f.write(
        "test.sp",
        include_str!("../../../../tests/fixtures/issues/1055/zero.sp"),
    );
    let mut args = vec![
        "study",
        "corner",
        "--extract",
        "wcc",
        "--netlist",
        "test.sp",
        "--analysis",
        "ac",
    ];
    args.extend(["--spec", "pk < 0.6", "--spec", "null_db > -10"]);
    let out = f.run(&args);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let rows = doc["results"].array();
    assert_eq!(rows[0]["status"].string(), "PASS");
    assert!((rows[0]["value"].number() - 0.65).abs() < 1e-8);
    assert_eq!(rows[1]["reason"].string(), "solver_failures");
}

#[test]
fn invalid_crossing_options_are_rejected_before_sampling() {
    let f = Fixture::new();
    f.write(
        "test.sp",
        include_str!("../../../../tests/fixtures/issues/1061/rc.sp"),
    );
    for (command, mode) in [
        ("corner", &["--extract", "wcd"][..]),
        (
            "mc",
            &[
                "--high-sigma",
                "--campaign",
                "camp",
                "--runs",
                "16",
                "--seed",
                "1",
            ][..],
        ),
    ] {
        for (analysis, options, expected) in [
            ("dc", &["--direction", "rise"][..], "--direction"),
            (
                "tran",
                &["--threshold", "abc"],
                "--threshold requires a finite number",
            ),
            (
                "tran",
                &["--threshold", "0.5", "--direction", "rise"],
                "--direction requires rising",
            ),
            (
                "tran",
                &["--threshold", "0.5", "--occurrence", "0"],
                "--occurrence requires a positive",
            ),
            (
                "tran",
                &["--threshold", "0.5", "--trigger", "v(nosuch)"],
                "unknown probe v(nosuch)",
            ),
            (
                "tran",
                &[
                    "--threshold",
                    "0.5",
                    "--trigger",
                    "v(in)",
                    "--trigger-direction",
                    "bad",
                ],
                "--trigger-direction requires rising",
            ),
            (
                "tran",
                &["--threshold", "0.5", "--trigger-occurrence", "2"],
                "trigger options require --trigger",
            ),
        ] {
            let mut args = vec![
                "study",
                command,
                "--netlist",
                "test.sp",
                "--analysis",
                analysis,
                "--probe",
                "v(out)",
                "--spec",
                "v(out) < 0.75n",
            ];
            args.extend_from_slice(mode);
            args.extend_from_slice(options);
            let out = f.run(&args);
            assert_eq!(out.status.code(), Some(3), "{args:?} {out:?}");
            assert!(
                String::from_utf8_lossy(&out.stderr).contains(expected),
                "{out:?}"
            );
            assert!(!f.0.join("camp").exists() && !f.0.join("corner.json").exists());
        }
    }
}

#[test]
fn no_false_pass_when_failure_region_cannot_solve() {
    let f = Fixture::new();
    for (name, extra) in [
        ("singular", ".if (x > 6)\nVbad out 0 -1\n.endif"),
        (
            "nan",
            "Vaxis a 0 0\n.dc Vaxis 0 1 1\n.meas dc read find v(out) when v(a)={if(x>6,2,0.5)}",
        ),
        (
            "geometry",
            ".model nm nmos level=1\nM1 out 0 0 0 nm w={if(x>6,-1u,1u)} l=1u",
        ),
    ] {
        f.write("test.sp",&format!("failure region\n.param x=agauss(0,1,1)\nV1 out 0 {{x}}\nR1 out 0 1k\n{extra}\n.end"));
        // The missing crossing must be part of the specified event.
        let spec = if name == "nan" {
            "read < 6"
        } else {
            "v(out) < 6"
        };
        let out = f.campaign(name, "4", "256", spec, HIGH);
        if name == "singular" {
            assert_eq!(out.status.code(), Some(4), "{out:?}");
        }
        check(out, false);
        let report = f.report(name);
        let j = json::parse(&report);
        let row = &j["points"].array()[0];
        assert_eq!(row["reason"].string(), "solver_failures", "{report}");
        assert!(
            row["solver_failures"].number() > 0.
                && row["p_all_fail"].number() > row["p_all_pass"].number(),
            "{report}"
        );
    }
    f.write("test.sp", &NORMAL.replace("1,1)}", "1,1)^2}"));
    check(f.campaign("zero", "4", "64", "v(out) < 36", HIGH), false);
    assert!(f.report("zero").contains("no_gradient"));
}

const PARAMS: &str = "device=M1
mechanism=BTI
polarity=nmos
A=0.2 V/s^n
Ea=0.025851999786435 eV
gamma=1 1/V
n=0.5 1
Vmin=0 V
Vmax=2 V
Tmin=250 K
Tmax=400 K
lifetime=1 s";
const HISTORY: &str = "device,time_s,temperature_K\nM1,0,300\nM1,1e-8,300";
const MOS: &str = "stress
Vdd dd 0 1
Vg g 0 1
Rload dd d 10k
M1 d g 0 0 nm w=1u l=1u
.model nm nmos level=1 kp=100u vto=0.4 lambda=0
.tran 1n 10n
.assert v(d) 0.99
.end";

#[test]
fn aging_keeps_advisory_excesses_visible_and_nonbinding() {
    let f = Fixture::new();
    for (limit, code) in [("2", 0), ("0.8", 1)] {
        let deck = MOS.replace(
            ".assert v(d) 0.99",
            &format!(".soa v(g) 0.5\n.assert v(g) {limit}"),
        );
        let result = f.soa(&deck, Some(PARAMS), HISTORY);
        assert_eq!(result.status.code(), Some(code), "{result:?}");
        let report = json::parse(std::str::from_utf8(&result.stdout).unwrap());
        for phase in ["fresh", "aged"] {
            assert!(matches!(report[phase].array()[0]["violated"], Json::True));
        }
        let out = f.run(&[
            "sim",
            "--soa",
            "--netlist",
            "test.sp",
            "--aging",
            "aging.txt",
            "--thermal-history",
            "thermal.csv",
            "--json",
        ]);
        assert_eq!(out.status.code(), Some(code), "{out:?}");
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let checks = doc["checks"].array();
        assert_eq!(checks.len(), 4);
        for check in checks {
            assert_eq!(
                matches!(check["binding"], Json::True),
                check["kind"].string() == "assert"
            );
        }
    }
}

#[test]
fn twenty_seeded_faults_and_clean_twins() {
    let f = Fixture::new();
    let mut caught = 0;
    for seed in 0..4 {
        let spike = |amp| {
            format!(
                "oxide\nVg g 0 pulse(0 {amp} {}p 1p 1p 2p 5n)\n.tran 1n 2n\n.assert v(g) 1.2\n.end",
                137 + seed * 179
            )
        };
        check(f.soa(&spike(1.), None, ""), true);
        assert!(check(f.soa(&spike(1.5), None, ""), false).contains("\"violated\":true"));
        caught += 1;
        let paired = |pins: &str| {
            format!(
                "polarity\nVg g 0 {}\nVs s 0 0.1\n.tran 1n 2n\n.assert v({pins}) min=0.5\n.end",
                0.9 + seed as f64 * 0.1
            )
        };
        check(f.soa(&paired("g,s"), None, ""), true);
        assert!(check(f.soa(&paired("s,g"), None, ""), false).contains("\"violated\":true"));
        caught += 1;
        let threshold = 0.85 + seed as f64 * 0.01;
        let deck = MOS.replace("0.99", &threshold.to_string());
        check(
            f.soa(&deck, Some(&PARAMS.replace("0.2 V", "0.01 V")), HISTORY),
            true,
        );
        let report = check(f.soa(&deck, Some(PARAMS), HISTORY), false);
        let j = json::parse(&report);
        assert!(
            matches!(j["fresh"]["violated"], Json::False)
                && matches!(j["aged"]["violated"], Json::True),
            "{report}"
        );
        caught += 1;
    }
    for bad in [
        String::new(),
        HISTORY.replace("_K", "_C"),
        HISTORY.replace("1e-8", "1e-9"),
        HISTORY.replace("M1", "M2"),
    ] {
        check(f.soa(MOS, Some(PARAMS), HISTORY), true);
        let out = f.soa(MOS, Some(PARAMS), &bad);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("thermal"),
            "{out:?}"
        );
        check(out, false);
        caught += 1;
    }
    for (from, to, key) in [
        ("A=0.2 V/s^n", "", "A"),
        ("eV", "J", "Ea"),
        ("gamma=1", "gamma=-1", "gamma"),
        ("n=0.5", "n=2", "n"),
    ] {
        check(f.soa(MOS, Some(PARAMS), HISTORY), true);
        let out = f.soa(MOS, Some(&PARAMS.replace(from, to)), HISTORY);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(key),
            "{out:?}"
        );
        check(out, false);
        caught += 1;
    }
    assert_eq!(caught, 20);
}

#[test]
fn closed_form_live_die_step_halving_opaque_replay_and_hci() {
    let f = Fixture::new();
    let die = "device,ambient_K,rth_K/W,cth_J/K,power_W\nM1,299,100,1e-8,0.01";
    let stress = |deck: &str, thermal: &str, pass| {
        json::parse(&check(f.soa(deck, Some(PARAMS), thermal), pass))
    };
    let live = stress(MOS, die, true);
    let half = stress(&MOS.replace(".tran 1n", ".tran 0.5n"), HISTORY, true);
    let d = live["damage"].number();
    assert!((d / 0.04 - 1.).abs() < 1e-9, "{live:?}");
    assert!((d / half["damage"].number() - 1.).abs() < 0.001);
    let opaque = MOS.replace(".end", "Bopaque x 0 v=sin(time*1e9)\n.end");
    let report = stress(&opaque, HISTORY, false);
    assert!(matches!(report["fresh"]["violated"], Json::Null));
    assert!((report["damage"].number() / d - 1.).abs() < 1e-9);
    let hci = PARAMS
        .replace("BTI", "HCI\ncurrent=i(Vdd)\nImin=0 A\nImax=1 A")
        .replace("V/s^n", "V/A/s^n");
    let j = json::parse(&check(f.soa(MOS, Some(&hci), HISTORY), true));
    assert!(j["delvto"].number() > 0. && j["delvto"].number() < 1e-5);
}

const ZONES: &str = "zone,ambient_K,rth_K/W,cth_J/K,power_W,couple_to,rth_couple_K/W";

#[test]
fn spatial_thermal_coupling_ages_a_cool_victim() {
    let f = Fixture::new();
    let deck = MOS.replace("M1", "M_vic");
    let law = PARAMS.replace("M1", "M_vic");
    let run = |couple: &str| {
        let net = format!("{ZONES}\nM_hot,300,100,1e-8,0.5,{couple}\nM_vic,300,100,1e-8,0,,\n");
        let j = json::parse(&check(f.soa(&deck, Some(&law), &net), true));
        j["damage"].number()
    };
    // Constant bias: D = (A exp(gamma V - Ea/(kB T)))^2 over one second.
    let exact = |k: f64| (0.2 * (1. - 0.025851999786435 / (8.617333262145e-5 * k)).exp()).powi(2);
    let mut previous = 0.;
    for (couple, rise) in [
        (",", 0.),
        ("M_vic,1e12", 0.),
        ("M_vic,500", 0.5 * 1e4 / 700.),
        ("M_vic,50", 20.),
        ("M_vic,5", 0.5 * 1e4 / 205.),
    ] {
        let d = run(couple);
        assert!((d / exact(300. + rise) - 1.).abs() < 1e-6, "{couple} {d}");
        // The first two cases are both uncoupled to within roundoff.
        if rise > 0. {
            assert!(d > previous, "{couple} {d} {previous}");
        }
        previous = d;
    }
}

#[test]
fn spatial_thermal_networks_reject_invalid_topology() {
    let f = Fixture::new();
    for (rows, expected) in [
        ("M1,300,100,0,0,,\nm1,300,100,0,0,,", "duplicate zone"),
        ("M1,300,100,0,0,m1,50", "coupled to itself"),
        ("M1,300,100,0,0,M2,50", "unknown thermal zone m2"),
        ("M2,300,100,0,0,,", "unknown thermal zone m1"),
        ("M1,300,100,0,0,,\nM2,,,,,M1,50", "unknown thermal zone m2"),
        ("M1,300,100,0,0,M2,0\nM2,300,100,0,0,,", "must be positive"),
        ("M1,300,100,0,0,M2,-5\nM2,300,100,0,0,,", "must be positive"),
        ("M1,300,100,0,0,M2,inf\nM2,300,100,0,0,,", "rth_couple_K/W"),
        ("M1,300,100,0,0,M2,\nM2,300,100,0,0,,", "rth_couple_K/W"),
        (
            "M1,300,100,0,0,M2,50\nM2,300,100,0,0,M1,50",
            "duplicate thermal coupling",
        ),
        ("M1,0,100,0,0,,", "ambient_K"),
        ("M1,300,0,0,0,,", "rth_K/W"),
        ("M1,300,100,-1,0,,", "cth_J/K"),
        ("M1,300,100,0,-1,,", "power_W"),
        ("M1,300,100,,0,,", "cth_J/K"),
        ("M1,,,,,,", "missing zone parameters"),
        ("M1,300,100,0,0", "expected 7 fields"),
        ("M1,300,100,0,0,,,", "expected 7 fields"),
        ("M1,300,100,0,0,,,,,", "expected 7 fields"),
        (",300,100,0,0,,", "invalid zone name"),
        ("", "unknown thermal zone m1"),
    ] {
        let out = f.soa(MOS, Some(PARAMS), &format!("{ZONES}\n{rows}"));
        assert_eq!(out.status.code(), Some(3), "{rows} {out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(expected),
            "{rows} {out:?}"
        );
        assert!(check(out, false).is_empty());
    }
}

#[cfg(unix)]
#[test]
fn thermal_history_rejects_special_and_oversized_files() {
    let f = Fixture::new();
    f.write("test.sp", MOS);
    f.write("aging.txt", PARAMS);
    fs::create_dir(f.0.join("directory")).unwrap();
    assert!(Command::new("mkfifo")
        .arg(f.0.join("pipe"))
        .status()
        .unwrap()
        .success());
    let large = fs::File::create(f.0.join("large")).unwrap();
    large.set_len((256 << 20) + 1).unwrap();
    for (file, expected) in [
        ("pipe", "expected a regular file"),
        ("directory", "expected a regular file"),
        ("large", "file exceeds 268435456 bytes"),
    ] {
        let out = f.run(&[
            "sim",
            "--soa",
            "--netlist",
            "test.sp",
            "--aging",
            "aging.txt",
            "--thermal-history",
            file,
        ]);
        assert_eq!(out.status.code(), Some(3), "{file} {out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(expected),
            "{file} {out:?}"
        );
    }
}

#[test]
fn calibrated_bti_recovery_and_lucky_hci() {
    let f = Fixture::new();
    let bti = format!(
        "{PARAMS}\nrecovery_fraction=0.4 1\nrecovery_beta=2 1\nvth_stress_threshold_v=0.5 V"
    );
    let deck = MOS
        .replace("Vg g 0 1", "Vg g 0 PWL(0 0 10n 1)")
        .replace("0.99", "1.1");
    let report = json::parse(&check(f.soa(&deck, Some(&bti), HISTORY), true));
    assert!((report["alpha"].number() - 0.5).abs() < 1e-10);
    assert!((report["recovery_factor"].number() - 0.9).abs() < 1e-10);
    assert!((report["delvto"].number() - report["damage"].number().sqrt() * 0.9).abs() < 1e-10);
    check(
        f.soa(MOS, Some(&bti.replace("0.4 1", "1 1")), HISTORY),
        false,
    );

    let lucky = PARAMS
        .replace("BTI", "hci_lucky\ncurrent=i(Vdd)\nImin=0 A\nImax=1 A")
        .replace("V/s^n", "V^(1/n)/A^m/s")
        .replace(
            "gamma=1 1/V",
            "b_field_v=0.42 V\nvdsat_v=0.4 V\nm_current=1 1",
        )
        .replace("Ea=0.", "Ea=-0.");
    let report = json::parse(&check(f.soa(MOS, Some(&lucky), HISTORY), true));
    // Saturation current 18 uA gives Vds = 0.82 V. Field and thermal exponents cancel.
    assert!(
        (report["damage"].number() / 3.6e-6 - 1.).abs() < 1e-5,
        "{report:?}"
    );
    assert!((report["delvto"].number() - report["damage"].number().sqrt()).abs() < 1e-12);
    check(
        f.soa(MOS, Some(&lucky.replace("Imax=1", "Imax=1e-6")), HISTORY),
        false,
    );
    // Capacitive feedthrough reverses the drain current while Vds is above
    // saturation. Quadrature must converge at the fractional power of zero
    // and leave the verdict to the unresolved nonlinear drive.
    let feedthrough = MOS
        .replace("Vg g 0 1", "Vg g 0 SIN(0 1 200meg)\nCgd g d 5f")
        .replace("0.99", "3");
    let fractional = lucky.replace("m_current=1", "m_current=0.5");
    let out = f.soa(&feedthrough, Some(&fractional), HISTORY);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    let report = json::parse(&check(out, false));
    assert!(report["damage"].number() > 0., "{report:?}");
}

#[test]
fn delay_and_crossing_centers_match_and_paired_measurement_reaches_boundary() {
    let f = Fixture::new();
    f.write(
        "test.sp",
        "timing
Vt trig 0 PWL(0 0 1n 1)
Vg in 0 PWL(0 0 1n 1)
R1 in out {agauss(1000,10,1)}
C1 out 0 1p
.tran 100p 5n
.end",
    );
    let center = |dir: &str, analysis: &str, limit: &str, extra: &[&str]| {
        let mut args = vec![
            "study",
            "mc",
            "--high-sigma",
            "--netlist",
            "test.sp",
            "--campaign",
            dir,
            "--analysis",
            analysis,
            "--spec",
            limit,
            "--runs",
            "32",
            "--seed",
            "34",
            "--threads",
            "4",
        ];
        args.extend_from_slice(extra);
        check(f.run(&args), false);
        let report = json::parse(&f.report(dir));
        let p = &report["points"].array()[0];
        assert_eq!(p["reason"].string(), "low_ess", "{p:?}");
        p["centers"].array()[0].at(0)
    };
    let t = center(
        "cross",
        "tran",
        "v(out) < 1275p",
        &["--probe", "v(out)", "--threshold", "0.5"],
    );
    let delay = center(
        "delay",
        "tran",
        "v(out) < 775p",
        &[
            "--probe",
            "v(out)",
            "--threshold",
            "0.5",
            "--trigger",
            "v(trig)",
        ],
    );
    assert!(
        (t - delay).abs() < 1e-4 && (6. ..6.5).contains(&t),
        "{t} {delay}"
    );
    f.write(
        "test.sp",
        &NORMAL.replace(
            ".end",
            "V2 a 0 0\n.dc V2 0 1 1\n.meas dc read find v(out) at=0.5\n.end",
        ),
    );
    assert!((center("measure", "dc", "read < 6", &[]) - 6.).abs() < 1e-6);
}

#[test]
fn assertions_are_mandatory_even_with_explicit_advisory_probes() {
    let f = Fixture::new();
    f.write(
        "test.sp",
        "failure\nV1 out 0 2\n.tran 1n 2n\n.assert v(out) 1\n.end",
    );
    check(
        f.run(&["sim", "--netlist", "test.sp", "--probe", "v(out)"]),
        false,
    );
    check(f.run(&["test.sp", "--json"]), false);
    let s = check(
        f.run(&[
            "sim",
            "--soa",
            "--netlist",
            "test.sp",
            "--probe",
            "v(out)",
            "--limit",
            "3",
        ]),
        false,
    );
    assert!(s.contains("\"violated\":true") && s.contains("\"violated\":false"));
}

#[test]
fn absolute_projection_never_certifies_only_one_lobe() {
    let f = Fixture::new();
    let mut deck = String::from("two lobes\n");
    // A series chain sums 128 independent source voltages.
    for i in 0..128 {
        let prev = if i == 0 {
            "0".to_string()
        } else {
            format!("n{i}")
        };
        deck.push_str(&format!("V{i} n{} {prev} {{agauss(0,1,1)}}\n", i + 1));
    }
    deck.push_str("Babs out 0 v=abs(v(n128))/sqrt(128)\nR1 out 0 1k\n.end");
    f.write("test.sp", &deck);
    check(f.campaign("two", "4", "32", "v(out) < 6", HIGH), false);
    let report = f.report("two");
    assert!(report.contains("unmodeled_region"), "{report}");
}

#[test]
fn off_axis_campaigns_never_verify_a_single_lobe() {
    let f = Fixture::new();
    for (case, response, extra, reason) in [
        ("max", "max(x,y)", "", "unmodeled_region"),
        ("cliff4", "x+10*(y>4)", "", "unmodeled_region"),
        ("cliff5", "x+10*(y>5)", "", "unmodeled_region"),
        (
            "nan",
            "x",
            "Vaxis a 0 0\n.dc Vaxis 0 1 1\n.meas dc read find v(out) when v(a)={if(y>5,2,0.5)}",
            "solver_failures",
        ),
        (
            "singular",
            "x",
            ".if (y>5)\nVbad out 0 -1\n.endif",
            "solver_failures",
        ),
    ] {
        // The behavioral max picks a single branch at the tie. Its first
        // center alone gives an apparently precise six-sigma estimate.
        let sources = if case == "max" {
            "Vx a 0 {agauss(0,1,1)}\nVy b 0 {agauss(0,1,1)}\nB1 out 0 v=max(v(a),v(b))".to_string()
        } else {
            format!(".param x=agauss(0,1,1) y=agauss(0,1,1)\nV1 out 0 {{{response}}}")
        };
        f.write(
            "test.sp",
            &format!("off axis\n{sources}\nR1 out 0 1k\n{extra}\n.end"),
        );
        for seed in ["0", "3", "29"] {
            let name = format!("{case}-{seed}");
            check(
                f.run(&[
                    "study",
                    "mc",
                    "--campaign",
                    &name,
                    "--netlist",
                    "test.sp",
                    "--high-sigma",
                    "--runs",
                    "1024",
                    "--seed",
                    seed,
                    "--threads",
                    "4",
                    "--analysis",
                    "dc",
                    "--probe",
                    "v(out)",
                    "--spec",
                    if case == "nan" {
                        "read < 6"
                    } else {
                        "v(out) < 6"
                    },
                ]),
                false,
            );
            let report = json::parse(&f.report(&name));
            let row = &report["points"].array()[0];
            assert_eq!(row["status"].string(), "inconclusive", "{name} {row:?}");
            assert_eq!(row["reason"].string(), reason, "{name} {row:?}");
        }
    }
}

// Vd is the only branch connected to the drain. Hold both biases fixed so
// the fresh and aged currents are measured at the same operating point.
fn assert_weaker_drain(model: &str, shift_sign: f64, library: &str) {
    let f = Fixture::new();
    let (polarity, bias) = if model.starts_with("pmos") {
        ("pmos", -1.2)
    } else {
        ("nmos", 1.2)
    };
    let deck = format!(
        "stress
{library}
Vd d 0 {bias}
Vg g 0 {bias}
M1 d g 0 0 dut w=10u l=1u
.model dut {model}
.tran 1n 10n
.assert i(Vd) 1
.end"
    );
    let params = PARAMS.replace("nmos", polarity);
    let j = json::parse(&check(f.soa(&deck, Some(&params), HISTORY), true));
    let fresh = j["fresh"]["value"].number().abs();
    let aged = j["aged"]["value"].number().abs();
    assert!(aged < fresh, "{model} {j:?}");
    assert!(shift_sign * j["delvto"].number() > 0., "{model} {j:?}");
}

#[test]
fn aging_weakens_mos1_nmos_and_pmos() {
    assert_weaker_drain("nmos level=1 kp=100u vto=0.4", 1., "");
    assert_weaker_drain("pmos level=1 kp=100u vto=-0.4", -1., "");
}

fn native_library(name: &str) -> Option<String> {
    let path = osdi_dir::osdi_dir().join("osdi").join(name);
    if !path.is_file() {
        assert!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
            "missing {}",
            path.display()
        );
        return None;
    }
    Some(format!("pre_osdi \"{}\"", path.display()))
}

#[test]
fn aging_weakens_real_psp103_nmos_and_pmos() {
    if let Some(lib) = native_library("psp103.osdi") {
        assert_weaker_drain("nmos level=103.6", 1., &lib);
        assert_weaker_drain("pmos level=103.6", 1., &lib);
    }
}

#[test]
fn aging_weakens_real_bsim4_nmos_and_pmos() {
    if let Some(lib) = native_library("bsim4_ecl.osdi") {
        assert_weaker_drain("nmos level=54 vth0=0.45", 1., &lib);
        assert_weaker_drain("pmos level=54 vth0=-0.45", -1., &lib);
    }
}

#[test]
fn aging_rejects_unverified_delvto_conventions() {
    let f = Fixture::new();
    for kind in [
        "psp103va_custom type=1",
        "bsimcmg_va type=1",
        "mos4",
        "nmos level=49",
    ] {
        let deck = MOS.replace("nmos level=1 kp=100u vto=0.4 lambda=0", kind);
        let out = f.soa(&deck, Some(PARAMS), HISTORY);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("unverified delvto sign"),
            "{kind} {out:?}"
        );
        assert!(check(out, false).is_empty());
    }
}

#[test]
fn aging_keeps_existing_model_and_instance_threshold_shifts() {
    let f = Fixture::new();
    for (model, instance) in [
        ("delvto=0.3", ""),
        ("", "delvt0=0.3"),
        ("delvt0=0.1", "delvto=0.2"),
        ("delvto=0.1", "delvt0=0.2"),
    ] {
        let deck = MOS
            .replace("lambda=0", &format!("lambda=0 {model}"))
            .replace("l=1u", &format!("l=1u {instance}"))
            .replace("0.99", "1.1");
        let j = json::parse(&check(f.soa(&deck, Some(PARAMS), HISTORY), true));
        // Saturation current = kp/2 * (1 - 0.4 - offset)^2 into 10 kOhm.
        assert!((j["fresh"]["value"].number() - 0.955).abs() < 1e-6, "{j:?}");
        assert!((j["aged"]["value"].number() - 0.995).abs() < 1e-6, "{j:?}");
    }
}

#[cfg(unix)]
#[test]
fn native_aging_preserves_card_defaults_and_instance_aliases() {
    let f = Fixture::new();
    let mocks = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    // Exercise the native BSIM alias table with the synthetic square-law MOS.
    let source = fs::read_to_string(mocks.join("mock_mos4.c"))
        .unwrap()
        .replace("\"mos4\"", "\"bsim4_ecl\"");
    // This square-law fixture has no explicit time dependence. Build it both
    // with and without the stamp declaration that lets SOA rely on that fact.
    let marked = format!("{source}\nMOCK_EXPORT uint32_t ZAMS_OSDI_TIME_INDEPENDENT_STAMP = 1;\n");
    for (library, code) in [("native.osdi", &marked), ("opaque.osdi", &source)] {
        f.write("native.c", code);
        assert!(Command::new("cc")
            .current_dir(&f.0)
            .args(["-shared", "-fPIC", "-I"])
            .arg(&mocks)
            .args(["native.c", "-lm", "-o", library])
            .status()
            .unwrap()
            .success());
    }
    for (model, instance) in [
        ("delvto=0.3", ""),
        ("", "delvt0=0.3"),
        ("", "delvto=0.3"),
        ("delvto=0.1", "delvt0=0.3"),
        ("delvto=-0.1", "delvto=0.3"),
    ] {
        let deck = MOS
            .replace("stress", "stress\npre_osdi \"native.osdi\"")
            .replace(
                "nmos level=1 kp=100u vto=0.4 lambda=0",
                &format!("bsim4_ecl {model}"),
            )
            .replace("l=1u", &format!("l=1u {instance}"))
            .replace("10k", "2k");
        let j = json::parse(&check(f.soa(&deck, Some(PARAMS), HISTORY), true));
        let opaque = deck.replace("native.osdi", "opaque.osdi");
        let out = f.soa(&opaque, Some(PARAMS), HISTORY);
        assert_eq!(out.status.code(), Some(5), "{out:?}");
        let unknown = json::parse(&check(out, false));
        for (stage, expected) in [("fresh", 0.2), ("aged", 0.9)] {
            assert!(matches!(j[stage]["violated"], Json::False), "{j:?}");
            assert!(
                matches!(unknown[stage]["violated"], Json::Null),
                "{unknown:?}"
            );
            for report in [&j, &unknown] {
                assert!(
                    (report[stage]["value"].number() - expected).abs() < 1e-6,
                    "{report:?}"
                );
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn aging_rejects_reversed_foundry_polarity() {
    let f = Fixture::new();
    let mocks = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    assert!(Command::new("cc")
        .current_dir(&f.0)
        .args(["-shared", "-fPIC", "-DMODEL_NAME=\"bsim4_ecl\""])
        .arg(mocks.join("mock_bsim.c"))
        .args(["-lm", "-o", "bsim4.osdi"])
        .status()
        .unwrap()
        .success());
    f.write("aging.txt", PARAMS);
    f.write("thermal.csv", HISTORY);
    for kind in [
        "pmos level=54",
        "bsim4 type=-1",
        "psp103va type=-1",
        "bsimcmg_va type=-1",
    ] {
        f.write(
            "test.sp",
            &MOS.replace("nmos level=1 kp=100u vto=0.4 lambda=0", kind),
        );
        let out = f.run(&[
            "sim",
            "--soa",
            "--netlist",
            "test.sp",
            "--osdi",
            "bsim4.osdi",
            "--aging",
            "aging.txt",
            "--thermal-history",
            "thermal.csv",
        ]);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("polarity disagrees"),
            "{kind} {out:?}"
        );
        check(out, false);
    }
}

#[test]
fn exponential_ramp_damage_and_opaque_pulse_without_monitors() {
    let f = Fixture::new();
    let law = PARAMS
        .replace("gamma=1", "gamma=10")
        .replace("n=0.5", "n=0.2");
    let deck = MOS
        .replace("Vg g 0 1", "Vg g 0 PWL(0 0 10n 1)\nC1 d 0 1p")
        .replace(".assert v(d) 0.99", ".assert v(g) 1.1");
    // Uniform ramp, Ea/(kB T) = 1, lifetime = 1 second.
    let exact = (0.2 / std::f64::consts::E).powi(5) * 50_f64.exp_m1() / 50.;
    let [full, half, _] = ["1n", "0.5n", "10n"].map(|step| {
        let deck = deck.replace(".tran 1n", &format!(".tran {step}"));
        let j = json::parse(&check(f.soa(&deck, Some(&law), HISTORY), true));
        let d = j["damage"].number();
        assert!((d / exact - 1.).abs() < 1e-5, "{step} {d} vs {exact}");
        d
    });
    assert!((full / half - 1.).abs() < 0.001);
    let pulse = deck
        .replace(
            "Vg g 0 PWL(0 0 10n 1)",
            "Bg g 0 v=if(time>4.123n,if(time<4.1235n,1,0),0)",
        )
        .replace(".assert v(g) 1.1", "");
    let out = f.soa(&pulse, Some(&law), HISTORY);
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("UNKNOWN"),
        "{out:?}"
    );
    let j = json::parse(&check(out, false));
    assert!(matches!(j["time_resolved"], Json::False));
    assert_eq!(j["status"].string(), "UNKNOWN");
}

#[test]
fn transient_mc_checks_the_sampled_source_on_each_trial() {
    let f = Fixture::new();
    f.write(
        "test.sp",
        "trials\nV1 out 0 0\nR1 out 0 1k\n.tran 1n 2n\n.assert v(out) max=1\n.end",
    );
    let csv = check(
        f.run(&[
            "mc",
            "--analysis",
            "tran",
            "--netlist",
            "test.sp",
            "--source",
            "V1",
            "--mean",
            "1",
            "--sigma",
            "0.1",
            "--probe",
            "v(out)",
            "--runs",
            "4",
            "--seed",
            "3",
        ]),
        false,
    );
    let mut failed = 0;
    for row in csv.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        let exceeds = fields[1].parse::<f64>().unwrap() > 1.;
        assert_eq!(fields[2], if exceeds { "failed" } else { "ok" }, "{row}");
        failed += usize::from(exceeds);
    }
    assert_eq!(failed, 2, "{csv}");
}

#[test]
fn mandatory_assertions_reject_transient_noise_from_flags_and_cards() {
    let f = Fixture::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1087/noise.sp");
    for mode in [
        &["sim"][..],
        &[
            "mc",
            "--analysis",
            "tran",
            "--runs",
            "3",
            "--spec",
            "vmax < 1",
            "--min-yield",
            "100",
        ],
    ] {
        let mut args = mode.to_vec();
        args.extend(["--netlist", "test.sp"]);
        f.write("test.sp", deck);
        check(f.run(&args), true);
        let flagged = f.run(&[&args[..], &["--noise-fmax", "1g"]].concat());
        f.write(
            "test.sp",
            &deck.replace(".assert", ".trannoise fmax=1g\n.assert"),
        );
        let card = f.run(&args);
        for out in [flagged, card] {
            assert!(
                String::from_utf8_lossy(&out.stderr)
                    .contains(".assert does not support transient noise"),
                "{mode:?} {out:?}"
            );
            check(out, false);
        }
    }
}

#[test]
fn mandatory_assertions_measure_the_cmin_circuit_in_both_directions() {
    let f = Fixture::new();
    let current = include_str!("../../../../tests/fixtures/issues/1195/current.sp");
    let divider = include_str!("../../../../tests/fixtures/issues/1195/divider.sp");
    for (deck, metric, exit, expected) in
        [(current, "ipk", 1, -0.011), (divider, "vpk", 0, 0.4999875)]
    {
        f.write("test.sp", deck);
        let out = f.run(&["sim", "--netlist", "test.sp", "--cmin", "1p", "--json"]);
        assert_eq!(out.status.code(), Some(exit), "{out:?}");
        let report = json::parse(&check(out, exit == 0));
        let assertion = &report["checks"].array()[0];
        assert_eq!(
            assertion["status"].string(),
            if exit == 0 { "PASS" } else { "FAIL" }
        );
        let peak = assertion["value"].number();
        assert!((peak - expected).abs() < 1e-8, "{peak}");
        assert!((peak - report["runs"].array()[0]["measurements"][metric].number()).abs() < 1e-12);
    }
}

#[test]
fn transient_analyses_enforce_assertions_and_unknowns() {
    let f = Fixture::new();
    let deck = "limits
V1 in 0 PWL(0 0 1n 1)
R1 in out {agauss(1000,10,1)}
C1 out 0 1p
.tran 100p 10n
.assert v(out) 1.1
.end";
    for mode in [
        &["mc", "--analysis", "tran", "--runs", "3"][..],
        &["wave", "four", "--fundamental", "100meg"],
        &["wave", "fft", "--fundamental", "100meg"],
        &["mismatch", "tran", "--threshold", "0.5"],
        &["sens", "--analysis", "tran"],
    ] {
        let mut args = mode.to_vec();
        args.extend(["--netlist", "test.sp", "--probe", "v(out)"]);
        f.write("test.sp", deck);
        check(f.run(&args), true);
        for (bad, expected) in [
            (deck.replace("1.1", "0.5"), "\"violated\":true"),
            (
                deck.replace(".end", "Bopaque x 0 v=exp(-1e24*(time-2.345n)^2)\n.end"),
                "\"violated\":null",
            ),
        ] {
            f.write("test.sp", &bad);
            let out = f.run(&args);
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(
                stderr.contains(".assert") && stderr.contains(expected),
                "{mode:?} {out:?}"
            );
            check(out, false);
        }
    }
}
