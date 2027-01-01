#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        Self(test_dir::create("r6-pvt-sens-check"))
    }
    fn write(&self, file: &str, data: &str) {
        fs::write(self.0.join(file), data).unwrap();
    }
    fn run(&self, args: &[&str], code: i32) -> (String, String) {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        (
            String::from_utf8(out.stdout).unwrap(),
            String::from_utf8(out.stderr).unwrap(),
        )
    }
    fn check(&self, manifest: &str, expected: &[&str]) -> String {
        self.write("cases.json", manifest);
        let (out, err) = self.run(&["check", "--manifest", "cases.json", "--json"], 1);
        let report = json::parse(&out.replace(":null", r#":"null""#));
        let statuses = report["summary"]["cases"]
            .array()
            .iter()
            .map(|case| case["status"].string())
            .collect::<Vec<_>>();
        assert_eq!(statuses, expected, "{out}");
        err
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
fn field(row: &str, index: usize) -> f64 {
    row.split(',').nth(index).unwrap().parse().unwrap()
}
fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "{actual:e} vs {expected:e}"
    );
}

#[test]
fn pvt_nport_overwrite() {
    let f = Fixture::new();
    f.write(
        "a.sp",
        r#"A
V1 in 0 1
R1 in 0 1k
.tran 1n 2n
.end
"#,
    );
    f.write(
        "b.scs",
        r#"simulator lang=spectre
V1 (in 0) vsource dc=1
R1 (in a) resistor r=50
N1 (a 0) nport file="A.s1p"
tr tran step=1n stop=2n
"#,
    );
    let original = r#"# Hz S RI R 50
0 0 0
1e9 0 0
"#;
    f.write("A.s1p", original);
    f.write(
        "b.sp",
        r#"SPICE nport
V1 in 0 1
R1 in a 50
Y1 a 0 nport file="A.s1p"
.tran 1n 2n
.end
"#,
    );
    for (jobs, corner) in [("1", "B=b.scs"), ("2", "B=b.scs"), ("1", "B=b.sp")] {
        let run = |path, code| {
            f.run(
                &[
                    "study",
                    "sim",
                    "--corner",
                    "A=a.sp",
                    "--corner",
                    corner,
                    "--jobs",
                    jobs,
                    "--probe",
                    "v(in)",
                    "--raw-out",
                    path,
                ],
                code,
            )
        };
        run("{corner}.raw", 0);
        let (out, err) = run("{corner}.s1p", 2);
        assert!(out.is_empty() && err.contains("overwrite input"), "{err}");
        assert_eq!(fs::read(f.0.join("A.s1p")).unwrap(), original.as_bytes());
        assert!(!f.0.join("B.s1p").exists());
    }
}

#[test]
fn sens_tran_ramp_sign() {
    let f = Fixture::new();
    let deck = r#"cap
V1 a 0 PWL(0 1 2u 1.002)
C1 a 0 1n
H1 out 0 V1 1meg
R1 out 0 1k
.tran 200p 1u
.sens v(out)
.options method=trbdf2
.end
"#;
    for (step, flag, n) in [
        ("200p", "--analysis", "tran"),
        ("200p", "--checkpoints", "64"),
        ("100p", "--checkpoints", "256"),
    ] {
        f.write("signal.sp", &deck.replace("200p", step));
        let (out, _) = f.run(&["sens", "--netlist", "signal.sp", flag, n], 0);
        let row = out.lines().find(|r| r.starts_with("\"c1\",")).unwrap();
        // I(V1) = -C * 1000 V/s, with 1 megohm transimpedance.
        close(field(row, 2), -1e9, 1e3);
    }
}

#[test]
fn pvt_pss_kvco_sign() {
    let f = Fixture::new();
    let deck = r#"quadrature
Vctrl c 0 1
Cx x 0 1n
Cy y 0 1n
Bx 0 x I=1u*(1-v(x)*v(x)-v(y)*v(y))*v(x)-.006283185307179586*v(y)*(1+50u*v(c)+.3*v(c)*(v(x)*v(x)+v(y)*v(y)-1))
By 0 y I=1u*(1-v(x)*v(x)-v(y)*v(y))*v(y)+.006283185307179586*v(x)*(1+50u*v(c)+.3*v(c)*(v(x)*v(x)+v(y)*v(y)-1))
.ic v(x)=1 v(y)=0
.tran 5n 20u
.end
"#;
    for grid in ["5n 20u", "0.5n 20u 0 0.5n"] {
        f.write("fexact.sp", &deck.replace("5n 20u", grid));
        let (out, _) = f.run(
            &[
                "study",
                "pss",
                "--corner",
                "A=fexact.sp",
                "--vctrl",
                "0,1",
                "--period",
                "1u",
                "--probe",
                "v(x)",
            ],
            0,
        );
        assert_eq!(out.lines().count(), 3);
        for (row, v) in out.lines().skip(1).zip([0., 1.]) {
            close(field(row, 2), 1e6 + 50. * v, 0.5);
            close(field(row, 5), 50., 0.1);
        }
    }
}

#[test]
fn pvt_temper_override() {
    let f = Fixture::new();
    f.write(
        "ttall.sp",
        r#"T
V1 a 0 1
R1 a 0 1000 tc1=.01
.tran 1n 2n
.meas tran i find i(v1) at=1n
.step param temper list 20 30
.end
"#,
    );
    for temp in ["50", "50,60"] {
        let (out, _) = f.run(
            &[
                "study",
                "sim",
                "--corner",
                "A=ttall.sp",
                "--temp",
                temp,
                "--json",
            ],
            0,
        );
        let report = json::parse(&out);
        let runs = report["runs"].array();
        assert!(runs.iter().all(|run| run["corner"].string() == "A"));
        assert_eq!(runs.len(), temp.split(',').count());
        for (run, r) in runs.iter().zip([1230., 1330.]) {
            close(run["measurements"]["i"].number(), -1. / r, 1e-14);
        }
    }
}

#[test]
fn check_meas_param_shadow() {
    let f = Fixture::new();
    f.write(
        "chk.sp",
        r#"meas
.param r=1000
V1 a 0 1
R1 a 0 {r}
.tran 1n 2n
.meas tran r find v(a) at=1n
.meas tran twice param='r*2'
.end
"#,
    );
    let err = f.check(
        r#"{"schema_version":2,"cases":[
 {"name":"sample","netlist":"chk.sp","meas":[{"name":"r","target":1,"abs_tol":0}]},
 {"name":"derived","netlist":"chk.sp","meas":[{"name":"twice","min":100}]}
]}
"#,
        &["PASS", "FAIL"],
    );
    assert!(err.contains("twice = 2e0"), "{err}");
}

#[test]
fn sens_ac_bias_curvature() {
    let f = Fixture::new();
    let deck = r#"weak nonlinear correction
V1 a 0 1 AC 1
B1 b 0 V=v(a)+1e-7*v(a)*v(a)
E1 out 0 b a 1e7
R1 out 0 1k
.sens v(out) ac lin 1 1 1
.ac lin 1 1 1
.end
"#;
    for (power, tol) in [
        ("7", 1e-5),
        ("9", 2e-4),
        ("11", 1e-8),
        ("13", 1e-8),
        ("14", 1e-8),
    ] {
        f.write("curvature.sp", &deck.replace('7', power));
        let (out, _) = f.run(&["sens", "--netlist", "curvature.sp"], 0);
        let row = out.lines().find(|r| r.contains("\"v1.dc\"")).unwrap();
        close(field(row, 3), 2., tol);
        close(field(row, 4), 0., 1e-12);
    }
}

#[test]
fn nport_capacitor_dc() {
    let f = Fixture::new();
    f.write(
        "cap.s1p",
        r#"# MHz S RI R 50
0 1 0
1 0 -1
2 -0.6 -0.8
3 -0.8 -0.6
"#,
    );
    f.write(
        "cap.scs",
        r#"simulator lang=spectre
V1 (in 0) vsource mag=1 dc=1
R1 (in a) resistor r=10M
N1 (a 0) nport file="cap.s1p"
ac1 ac start=1 stop=2 lin=2
"#,
    );
    let (op, _) = f.run(&["op", "--netlist", "cap.scs"], 0);
    let row = op.lines().nth(1).unwrap();
    close(field(row, 0), 1., 1e-9);
    close(field(row, 2), 0., 1e-16);
    let (ac, _) = f.run(&["ac", "--netlist", "cap.scs", "--probe", "v(a)"], 0);
    close(
        field(ac.lines().nth(1).unwrap(), 3),
        1. / 1.04_f64.sqrt(),
        1e-8,
    );
}

#[test]
fn check_pwl_current_zero() {
    let f = Fixture::new();
    f.write(
        "ii.sp",
        r#"current
I1 0 out PWL(0 -2.995m 2n 1.005m)
V1 out 0 0
.tran 1n 2n
.end
"#,
    );
    f.write(
        "sparse.csv",
        r#"time_s,i(v1)
1e-9,-.001
2e-9,.001
"#,
    );
    f.write(
        "split.csv",
        r#"time_s,i(v1)
1e-9,-.001
1.5e-9,0
2e-9,.001
"#,
    );
    let err = f.check(
        r#"{"schema_version":2,"grid_mode":"pwl","cases":[
 {"name":"sparse","netlist":"ii.sp","probe":"i(v1)","golden_csv":"sparse.csv"},
 {"name":"split","netlist":"ii.sp","probe":"i(v1)","golden_csv":"split.csv"}
]}
"#,
        &["FAIL", "FAIL"],
    );
    assert!(err.contains("i(v1) at 1.5e-9"), "{err}");

    // Both endpoints pass. At 100 nA the error is 1.25 nA and
    // the relative tolerance is just taking over from the 1 nA floor.
    f.write(
        "ii.sp",
        "current\nI1 0 out PWL(0 -200.25n 2n 201.75n)\nV1 out 0 0\n.tran 1n 2n\n.end\n",
    );
    f.write("knee.csv", "time_s,i(v1)\n1e-9,0\n2e-9,2e-7\n");
    f.check(
        r#"{"schema_version":2,"grid_mode":"pwl","cases":[
 {"name":"knee","netlist":"ii.sp","probe":"i(v1)","golden_csv":"knee.csv"}
]}"#,
        &["FAIL"],
    );
}

#[test]
fn why_jump_inductor_dc() {
    let f = Fixture::new();
    for deck in [
        r#"jump
I1 0 a 1m
L1 a 0 1m
.tran 1n 2n
.end
"#,
        r#"jump
I1 0 a 1m
L1 a 0 1m ic=1m
.tran 1n 2n
.end
"#,
    ] {
        f.write("wc.sp", deck);
        let (out, _) = f.run(
            &["why", "--netlist", "wc.sp", "--analysis", "jump", "--live"],
            0,
        );
        assert!(out.contains("Live Jump solve completed."), "{out}");
    }
}

#[test]
fn check_target_rounding() {
    let f = Fixture::new();
    f.write(
        "hf.sp",
        r#"test
V1 a 0 1
R1 a 0 1k
.tran 1n 2n
.meas tran m param='9007199254740996'
.end
"#,
    );
    f.check(
        r#"{"schema_version":2,"cases":[
 {"name":"one","netlist":"hf.sp","meas":[{"name":"m","target":9007199254740994,"abs_tol":1}]},
 {"name":"two","netlist":"hf.sp","meas":[{"name":"m","target":9007199254740994,"abs_tol":2}]}
]}
"#,
        &["FAIL", "PASS"],
    );
}

#[test]
fn nport_rounded_and_series_rl_capacitors_are_open_at_dc() {
    let f = Fixture::new();
    f.write(
        "cap.scs",
        r#"simulator lang=spectre
V1 (in 0) vsource dc=1
R1 (in a) resistor r=10M
N1 (a 0) nport file="cap.s1p"
"#,
    );
    for (digits, esr, esl) in [(4, 0., 0.), (6, 0., 0.), (6, 0.02, 0.5e-9)] {
        let mut table = String::from("# Hz S RI R 50\n0 1 0\n");
        for i in 0..=50 {
            let hz = 1e6 * 5000_f64.powf(i as f64 / 50.);
            let w = std::f64::consts::TAU * hz;
            let x = w * esl - 1. / (w * 100e-12);
            // S11 = (Z - 50)/(Z + 50), Z = ESR + jX.
            let den = (esr + 50.) * (esr + 50.) + x * x;
            let re = 1. - 100. * (esr + 50.) / den;
            let im = 100. * x / den;
            let p = digits - 1;
            table.push_str(&format!("{hz} {re:.p$e} {im:.p$e}\n"));
        }
        f.write("cap.s1p", &table);
        let (op, _) = f.run(&["op", "--netlist", "cap.scs"], 0);
        close(field(op.lines().nth(1).unwrap(), 0), 1., 1e-9);
    }
}

#[test]
fn nport_shunt_capacitor_transmits_at_dc() {
    let f = Fixture::new();
    f.write(
        "shunt.scs",
        r#"simulator lang=spectre
V1 (in 0) vsource dc=1
R1 (in a) resistor r=1k
N1 (a 0 b 0) nport file="shunt.s2p"
R2 (b 0) resistor r=1M
"#,
    );
    let mut table = String::from("# Hz S RI R 50\n0 0 0 1 0 1 0 0 0\n");
    for i in 0..40 {
        let hz = 1e6 * 5000_f64.powf(i as f64 / 39.);
        let x = std::f64::consts::TAU * hz * 10e-12 * 50. / 2.;
        let t = 1. / (1. + x * x);
        let r = t - 1.;
        let im = -x * t;
        table.push_str(&format!("{hz} {r} {im} {t} {im} {t} {im} {r} {im}\n"));
    }
    f.write("shunt.s2p", &table);
    let (op, _) = f.run(&["op", "--netlist", "shunt.scs"], 0);
    for column in 0..2 {
        close(
            field(op.lines().nth(1).unwrap(), column),
            1000. / 1001.,
            1e-9,
        );
    }
}

#[test]
fn check_decimal_limits_and_real_excess() {
    let f = Fixture::new();
    f.write(
        "limits.sp",
        r#"limits
V1 a 0 1
R1 a 0 1k
.tran 1n 2n
.meas tran a1 param='1.1'
.meas tran a2 param='0.3'
.meas tran a3 param='1+2e-6'
.end
"#,
    );
    f.check(
        r#"{"schema_version":2,"cases":[
 {"name":"tenths","netlist":"limits.sp","meas":[{"name":"a1","target":1,"abs_tol":0.1}]},
 {"name":"hundredths","netlist":"limits.sp","meas":[{"name":"a2","target":0.29,"abs_tol":0.01}]},
 {"name":"outside","netlist":"limits.sp","meas":[{"name":"a3","target":1,"abs_tol":1e-6}]}
]}"#,
        &["PASS", "PASS", "FAIL"],
    );
}

#[test]
fn pvt_missing_nport_is_local_to_its_corner() {
    let f = Fixture::new();
    f.write("a.sp", "good\nV1 a 0 1\nR1 a 0 1k\n.tran 1n 2n\n.end\n");
    f.write(
        "b.sp",
        "missing\nV1 in 0 1\nR1 in a 50\nY1 a 0 nport file=\"missing.s1p\"\n.tran 1n 2n\n.end\n",
    );
    let (_, err) = f.run(
        &[
            "study",
            "sim",
            "--corner",
            "B=b.sp",
            "--corner",
            "A=a.sp",
            "--jobs",
            "1",
            "--probe",
            "v(a)",
            "-o",
            "study.json",
            "--raw-out",
            "{corner}.raw",
        ],
        3,
    );
    assert!(err.contains("[B]") && err.contains("missing.s1p"), "{err}");
    assert!(f.0.join("A.raw").is_file());
    assert!(!f.0.join("B.raw").exists());
    let doc = json::parse(&fs::read_to_string(f.0.join("study.json")).unwrap());
    assert_eq!(doc["exit_code"].number(), 3.);
    assert_eq!(doc["runs"].array().len(), 1);
    let point = &doc["runs"].array()[0];
    assert_eq!(point["corner"].string(), "A");
    assert_eq!(point["t_last"].number(), 2e-9);
    assert_eq!(doc["diagnostics"].array()[0]["corner"].string(), "B");
}

#[test]
fn why_jump_uses_inductor_current_after_ramp() {
    let f = Fixture::new();
    f.write(
        "ramp.sp",
        "jump\nI1 0 a PWL(0 1m 1u 1m 2u 3m)\nL1 a 0 1m\n.tran 1n 4u\n.end\n",
    );
    let (out, _) = f.run(
        &[
            "why",
            "--netlist",
            "ramp.sp",
            "--analysis",
            "jump",
            "--live",
            "--time",
            "3u",
        ],
        0,
    );
    assert!(out.contains("Live Jump solve completed."), "{out}");
}

#[test]
fn pvt_pss_preserves_extrema_and_flat_curves() {
    let f = Fixture::new();
    let deck = r#"quadrature
Vctrl c 0 1
Cx x 0 1n
Cy y 0 1n
Bx 0 x I=1u*(1-v(x)*v(x)-v(y)*v(y))*v(x)-.006283185307179586*v(y)*(1+.1*v(c)*v(c)+.3*v(c)*(v(x)*v(x)+v(y)*v(y)-1))
By 0 y I=1u*(1-v(x)*v(x)-v(y)*v(y))*v(y)+.006283185307179586*v(x)*(1+.1*v(c)*v(c)+.3*v(c)*(v(x)*v(x)+v(y)*v(y)-1))
.ic v(x)=1 v(y)=0
.tran 5n 20u
.end
"#;
    let flat = deck
        .replace("+.1*v(c)*v(c)", "")
        .replace("0 1n", "0 0.2p")
        .replace("1u*", "10u*")
        .replace("5n 20u", "1p 4n");
    for (netlist, period, gain, tol) in [(deck, "1u", 2e5, 0.02), (&flat, "200p", 0., 0.2)] {
        f.write("curve.sp", netlist);
        let (out, _) = f.run(
            &[
                "study",
                "pss",
                "--corner",
                "A=curve.sp",
                "--vctrl=-1,0,1",
                "--period",
                period,
                "--probe",
                "v(x)",
            ],
            0,
        );
        assert_eq!(out.lines().count(), 4);
        for (row, v) in out.lines().skip(1).zip([-1., 0., 1.]) {
            close(field(row, 5), gain * v, tol);
        }
    }
}
