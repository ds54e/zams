//! Exercise the public commands, including full JSON byte comparisons.
//! Each FD side re-elaborates a SPICE deck in a new process. Only the
//! unperturbed report supplies derivatives.
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fs, path::PathBuf, process::Command};

const BUCK: &str = include_str!("../examples/pmic_buck.sp");
const MOS: &str = include_str!("../examples/aging_mos1.sp");

struct Case(PathBuf);
impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

impl Case {
    fn new(deck: &str) -> Self {
        let dir = test_dir::create("power-adjoint");
        fs::write(dir.join("test.sp"), deck).unwrap();
        Self(dir)
    }

    fn run(&self, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        assert!(!String::from_utf8_lossy(&out.stderr).contains("panicked"));
        String::from_utf8(out.stdout).unwrap()
    }

    fn nominal(&self, args: &[&str]) -> Json {
        let run = |n| self.run(&[args, &["--json", "--threads", n]].concat(), 0);
        let doc = run("1");
        assert_eq!(doc, run("4"));
        let doc = json::parse(&doc);
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["command"].string(), args[0]);
        assert_eq!(doc["status"].string(), "COMPLETED");
        let s = &doc["summary"];
        let metric = s["metric"].string();
        let value = s[metric].number();
        assert_eq!(value, s["nominal"].number());
        let human = self.run(args, 0);
        assert!(human.contains("parameter  nominal  sensitivity  normalized"));
        assert!(human.contains(metric));
        let mut last = f64::INFINITY;
        for g in s["sensitivities"].array() {
            let d = g["sensitivity"].number();
            assert_eq!(d, g[&format!("d_{metric}")].number());
            let norm = g["normalized"].number();
            assert_eq!(norm, g["nominal"].number() * d / value);
            assert!(last >= norm.abs());
            last = norm.abs();
            assert!(human.contains(g["parameter"].string()));
        }
        doc
    }

    fn certify(&self, args: &[&str], axes: &[(&str, &str, f64)], metrics: &[&str]) -> Json {
        let report = self.nominal(args);
        let rows = report["summary"]["sensitivities"].array();
        assert_eq!(rows.len(), axes.len());
        let mut worst = 0_f64;
        for &(name, input, p) in axes {
            let row = rows
                .iter()
                .find(|row| row["parameter"].string() == name)
                .unwrap();
            assert!((row["nominal"].number() / p - 1.).abs() < 1e-12, "{row:?}");
            let h = p.abs() * 1e-5;
            let side = |x: f64| {
                let (key, value) = match input {
                    "--lifetime" => (input, x.to_string()),
                    "--temp" => (input, (x - 273.15).to_string()),
                    _ => ("--set", format!("{input}={x:e}")),
                };
                json::parse(&self.run(&[args, &[key, &value, "--json"]].concat(), 0))
            };
            let (plus, minus) = (side(p + h), side(p - h));
            for metric in metrics {
                let a = plus["summary"][metric].number();
                let b = minus["summary"][metric].number();
                let d = row[&format!("d_{metric}")].number();
                if name == "lifetime_s" && *metric == "fresh" {
                    assert_eq!((a, d), (b, 0.));
                    continue;
                }
                let fd = (a - b) / (2. * h);
                let error = ((d - fd) / fd).abs();
                assert!(
                    error <= 1e-3,
                    "{name} {metric}: adjoint={d:e}, FD={fd:e}, error={error:e}"
                );
                worst = worst.max(error);
            }
        }
        let thread = std::thread::current();
        let case = thread.name().unwrap_or(args[0]);
        println!("{case} worst central FD relative error {worst:e}");
        report
    }

    fn reject(&self, cmd: &str, options: &[&str], code: i32) {
        let doc = json::parse(&self.run(
            &[&[cmd, "--sens", "test.sp", "--json"][..], options].concat(),
            code,
        ));
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["exit_code"].number(), f64::from(code));
        assert!(!doc["diagnostics"].array().is_empty());
        assert!(matches!(&doc["summary"], Json::Object(map) if map.is_empty()));
    }
}

#[test]
fn pmic_and_aging_without_sens_keep_the_study_and_soa_reports() {
    let case = Case::new(
        "DC stress
Vdd dd 0 1
Vg g 0 1
Rload dd d 10k
M1 d g 0 0 nm w=1u l=1u
.model nm nmos level=1 kp=100u vto=0.4 lambda=0
.tran 1n 10n
.assert v(d) 0.99
.end",
    );
    fs::write(
        case.0.join("study.json"),
        r#"{"schema":"zams.pmic/1","tests":[{"name":"rail","netlist":"test.sp",
            "kind":"soa","devices":[{"name":"drain","voltage":"v(d)","max_v":2}]}]}"#,
    )
    .unwrap();
    fs::write(
        case.0.join("law"),
        "device=M1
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
lifetime=1 s",
    )
    .unwrap();
    fs::write(
        case.0.join("thermal.csv"),
        "device,time_s,temperature_K\nM1,0,300\nM1,1e-8,300",
    )
    .unwrap();
    let compare = |legacy: &[&str], command: &str, options: &[&str]| {
        let run = |prefix: &[&str], flags: &[&str]| case.run(&[prefix, options, flags].concat(), 0);
        assert_eq!(run(legacy, &[]), run(&[command], &[]));
        // Only the envelope's command echoes the new top-level name.
        let expected = run(legacy, &["--json"]).replacen(
            &format!(r#""command":"{}""#, legacy[0]),
            &format!(r#""command":"{command}""#),
            1,
        );
        assert_eq!(expected, run(&[command], &["--json"]));
    };
    compare(&["study", "pmic"], "pmic", &["study.json"]);
    compare(
        &["sim", "--soa"],
        "aging",
        &[
            "--netlist",
            "test.sp",
            "--aging",
            "law",
            "--thermal-history",
            "thermal.csv",
        ],
    );
}

fn switching_converter(case: &Case, load: f64) -> f64 {
    // Both edges clip accepted steps. The high- and low-side switches
    // have independent models, so only Shi's effective Ron changes.
    let doc = case.certify(
        &[
            "pmic",
            "--sens",
            "--netlist",
            "test.sp",
            "--start",
            "16.127u",
            "--stop",
            "20.127u",
            "--param",
            "L1,Cout,Resr",
            "--param",
            "Shi.ron,Rload",
        ],
        &[
            ("l1", "inductance", 2.2e-6),
            ("cout", "capacitance", 1.2e-6),
            ("resr", "esr", 0.1),
            ("shi.ron", "ron_high", 0.11),
            ("rload", "load", load),
        ],
        &["efficiency", "v_out", "v_ripple_pp"],
    );
    let s = &doc["summary"];
    assert_eq!(s["metric"].string(), "efficiency");
    assert_eq!(
        s["efficiency"].number(),
        s["output_power_w"].number() / s["input_power_w"].number()
    );
    assert!((0. ..1.).contains(&s["efficiency"].number()));
    assert!(s["v_ripple_pp"].number() > 0.);
    s["v_out"].number()
}

#[test]
fn pmic_buck_efficiency_voltage_and_ripple_fd() {
    let case = Case::new(BUCK);
    assert!((1. ..3.).contains(&switching_converter(&case, 2.5)));
    let all = case.nominal(&["pmic", "test.sp", "--sens", "--metric", "v_ripple_pp"]);
    assert_eq!(all["summary"]["sensitivities"].array().len(), 7);
}

#[test]
fn pmic_boost_efficiency_voltage_and_ripple_fd() {
    let case = Case::new(include_str!("../examples/pmic_boost.sp"));
    assert!(switching_converter(&case, 12.) > 3.);
}

#[test]
fn pmic_ldo_pass_device_and_output_network_fd() {
    let case = Case::new(include_str!("../examples/pmic_ldo.sp"));
    let doc = case.certify(
        &[
            "pmic",
            "--sens",
            "test.sp",
            "--metric",
            "v_out",
            "--param",
            "Mpass.w,Mpass.kp,Resr,Cout,Rload",
        ],
        &[
            ("mpass.w", "width", 1e-3),
            ("mpass.kp", "gain", 150e-6),
            ("resr", "esr", 0.05),
            ("cout", "capacitance", 0.47e-6),
            ("rload", "load", 60.),
        ],
        &["efficiency", "v_out", "v_ripple_pp"],
    );
    assert!((1.4..1.8).contains(&doc["summary"]["v_out"].number()));
}

#[test]
fn pmic_mean_voltage_uses_both_load_terminals_in_pin_order() {
    let case = Case::new("Floating divider\nVref ref 0 1\nVbat in ref 4\nRfeed in out 2\nRt ref out 8\n.tran 1n 4n\n.end");
    let doc = case.nominal(&[
        "pmic", "--sens", "test.sp", "--source", "Vbat", "--load", "Rt", "--param", "Rt",
        "--metric", "v_out",
    ]);
    let s = &doc["summary"];
    // V(ref) - V(out) = -4 Rt / (2 + Rt).
    assert!((s["v_out"].number() + 3.2).abs() < 1e-12);
    assert!((s["sensitivities"].array()[0]["sensitivity"].number() + 0.08).abs() < 1e-12);
    assert!(matches!(s["ripple_tied"], Json::True));
}

#[test]
fn aging_coupled_bti_hci_bias_geometry_and_lifetime_fd() {
    let case = Case::new(MOS);
    let doc = case.certify(
        &[
            "aging",
            "test.sp",
            "--sens",
            "--device",
            "Mtop",
            "--n-hci",
            "0.24",
            "--param",
            "Mtop.w,Mtop.l,Mtop.m,Mtop.vto,Mtop.kp,Vgate.dc,temperature_k,lifetime_s",
        ],
        &[
            ("mtop.w", "width", 4e-6),
            ("mtop.l", "length", 0.5e-6),
            ("mtop.m", "copies", 1.2),
            ("mtop.vto", "threshold", -0.38),
            ("mtop.kp", "gain", 150e-6),
            ("vgate.dc", "bias", 0.42),
            ("temperature_k", "--temp", 300.15),
            ("lifetime_s", "--lifetime", 315_576_000.),
        ],
        &[
            "fresh",
            "aged",
            "delta_metric",
            "delta_vth",
            "delta_kp_over_kp",
        ],
    );
    let s = &doc["summary"];
    assert_eq!(s["metric"].string(), "delta_metric");
    assert_eq!(
        s["delta_metric"].number(),
        s["aged"].number() - s["fresh"].number()
    );
    assert!(s["delta_metric"].number() < 0.);
    assert!(s["delta_vth"].number() > 0. && s["delta_kp_over_kp"].number() < 0.);
    let devices = s["degradation"].array();
    assert_eq!(devices.len(), 2);
    assert_eq!(
        devices[0]["vto_aged"].number(),
        -0.38 - s["delta_vth"].number()
    );
    assert!(devices[1]["vto_aged"].number() > 0.36);
    // At TNOM the reported EOL values can be stamped directly into
    // ordinary model cards for an independent operating-point solve.
    let card = |i: usize| {
        format!(
            "vto={} kp={}",
            devices[i]["vto_aged"].number(),
            devices[i]["kp_aged"].number()
        )
    };
    let aged = MOS
        .replace("vto={threshold} kp={gain}", &card(0))
        .replace("vto=0.36 kp=125u", &card(1));
    fs::write(case.0.join("aged.sp"), aged).unwrap();
    let op = |deck, temp| {
        let doc = json::parse(&case.run(&["op", deck, "--temp", temp, "--json"], 0));
        let table = &doc["runs"].array()[0]["table"];
        let col = table["columns"]
            .array()
            .iter()
            .position(|c| c["name"].string() == "v(out)")
            .unwrap();
        table["rows"].array()[0].at(col)
    };
    assert!((op("test.sp", "27") - s["fresh"].number()).abs() < 1e-10);
    assert!((op("aged.sp", "27") - s["aged"].number()).abs() < 1e-10);
    let all = case.nominal(&[
        "aging",
        "--sens",
        "test.sp",
        "--device",
        "Mbot",
        "--temp",
        "73",
        "--metric",
        "delta_vth",
    ]);
    assert_eq!(all["summary"]["sensitivities"].array().len(), 17);
    assert!((op("test.sp", "73") - all["summary"]["fresh"].number()).abs() < 1e-10);
    assert_eq!(
        all["summary"]["nominal"].number(),
        all["summary"]["degradation"].array()[1]["delta_vth"].number()
    );
}

#[test]
fn aging_zero_shift_has_no_relative_scale() {
    let case = Case::new(MOS);
    for (flag, metric) in [("--a-bti", "delta_vth"), ("--a-hci", "delta_kp_over_kp")] {
        let doc = json::parse(&case.run(
            &[
                "aging", "--sens", "test.sp", "--metric", metric, flag, "0", "--json",
            ],
            0,
        ));
        assert_eq!(doc["summary"]["nominal"].number(), 0.);
        for row in doc["summary"]["sensitivities"].array() {
            assert_eq!(row["sensitivity"].number(), 0.);
            assert!(matches!(row["normalized"], Json::Null));
        }
    }
}

#[test]
fn pmic_invalid_window_device_and_arguments_fail_closed() {
    let case = Case::new(BUCK);
    for args in [
        ["--start", "21u"],
        ["--stop", "22u"],
        ["--param", "Shi.bad"],
        ["--source", "Rload"],
        ["--load", "Vin"],
        ["--set", "esr=-0.1"],
        ["--set", "inductance=0"],
    ] {
        case.reject("pmic", &args, 3);
    }
    case.reject("pmic", &["--threads", "0"], 2);
    case.reject("pmic", &["--param", "L1,l1"], 2);
    case.reject("pmic", &["--metric", "delay"], 2);
    Case::new(&BUCK.replace("vh=-0.16", "vh=0")).reject("pmic", &[], 3);
    Case::new(&BUCK.replace(".tran 2n 21u", "")).reject("pmic", &[], 3);
    Case::new(&BUCK.replace("21u", "21u uic")).reject("pmic", &[], 3);
    Case::new(&BUCK.replace(".end", ".assert v(out) max=0.1\n.end")).reject("pmic", &[], 3);
}

#[test]
fn aging_invalid_law_probe_and_devices_fail_closed() {
    let case = Case::new(MOS);
    for args in [
        ["--lifetime", "0"],
        ["--n", "1.1"],
        ["--a-bti", "-1"],
        ["--a-hci", "1e10"],
        ["--device", "Rload"],
        ["--probe", "v(absent)"],
        ["--probe", "i(Vdd)"],
        ["--param", "mtop.vds"],
        ["--beta", "NaN"],
    ] {
        case.reject("aging", &args, 3);
    }
    case.reject("aging", &["--sens"], 2);
    case.reject("aging", &["--threads", "257"], 2);
    case.reject("aging", &["--param", "Mtop.w,"], 2);
    for deck in [
        MOS.replace("level=1", "level=3"),
        MOS.replace("DC {bias}", "PULSE(0 1 1n 1n 1n 4n 8n)"),
        MOS.replace("kp={gain}", "kp={gain} rs=5"),
        MOS.replace(".op", "D1 out 0 1e-14 0.026\n.op"),
        MOS.replace(".op", ".dc vgate 0 1 0.1"),
        MOS.replace(".op", ".tran 1n 10n\n.assert v(out) max=0.1"),
        "no transistor\nV1 out 0 1\nRload out 0 1k\n.end".into(),
    ] {
        Case::new(&deck).reject("aging", &[], 3);
    }
}
