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
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        if let Some(pair) = args.windows(2).find(|p| p[0] == "--threads") {
            command.env("RAYON_NUM_THREADS", pair[1]);
        }
        let out = command.current_dir(&self.0).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        assert!(!String::from_utf8_lossy(&out.stderr).contains("panicked"));
        String::from_utf8(out.stdout).unwrap()
    }

    fn nominal(&self, args: &[&str]) -> Json {
        let run = |n| self.run(&[args, &["--json", "--threads", n]].concat(), 0);
        let doc = run("1");
        assert_eq!(doc, run("4"));
        let doc = json::parse(&doc);
        assert_eq!(doc["schema"].string(), "zams.result/3");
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
fn pmic_psrr_distinguishes_zero_gain_from_small_gain_and_invalid_inputs() {
    let deck = "Independent reference
Vin in 0 DC 3.3 AC 1
Vg g 0 2
M1 in g o 0 n w=100u l=1u
.model n nmos level=1 vto=0.5 kp=100u
RL o 0 1k
.end";
    let case = Case::new(deck);
    let plan = r#"{"schema":"zams.pmic/1","tests":[{"name":"bias","kind":"psrr",
        "netlist":"test.sp","source":"Vin","probe":"v(o)","frequencies":[1000],
        "limits":{"min_db":200}}]}"#;
    fs::write(case.0.join("plan.json"), plan).unwrap();
    let run = |code| {
        let report = |n| {
            case.run(
                &["study", "pmic", "plan.json", "--json", "--threads", n],
                code,
            )
        };
        let one = report("1");
        assert_eq!(
            one,
            report("4").replacen(r#""threads":4"#, r#""threads":1"#, 1)
        );
        json::parse(&one)
    };
    for source in [
        deck.to_owned(),
        deck.replace("M1 in g o 0 n w=100u l=1u", "E1 o 0 g 0 1"),
    ] {
        fs::write(case.0.join("test.sp"), source).unwrap();
        let doc = run(0);
        let check = &doc["checks"].array()[0];
        assert_eq!(doc["status"].string(), "PASS");
        assert_eq!(check["status"].string(), "PASS");
        assert_eq!(check["min"].number(), 200.);
        assert!(matches!(check["value"], Json::Null));
        assert!(matches!(check["margin"], Json::Null));
        assert!(check["reason"].string().contains("zero gain"));
        let text = case.run(&["study", "pmic", "plan.json"], 0);
        assert!(
            text.contains("infinite PSRR") && !text.contains("null"),
            "{text}"
        );
    }
    fs::write(
        case.0.join("test.sp"),
        deck.replace("kp=100u", "kp=100u lambda=1e-9"),
    )
    .unwrap();
    let doc = run(1);
    let check = &doc["checks"].array()[0];
    assert_eq!(check["status"].string(), "FAIL");
    assert!((check["value"].number() - 194.546).abs() < 0.001);
    for invalid in [
        plan.replace("Vin", "Vbad"),
        plan.replace("v(o)", "v(missing)"),
    ] {
        fs::write(case.0.join("plan.json"), invalid).unwrap();
        assert_eq!(run(3)["status"].string(), "ERROR");
    }
}

#[test]
fn pmic_spectre_relay_ranking_matches_closed_resistance_fd() {
    let buck = |hi: f64, lo: f64| {
        format!(
            "// synchronous buck
simulator lang=spectre
Vin (in 0) vsource dc=5
Vg (g 0) vsource type=pulse val0=0 val1=5 rise=20n fall=20n width=380n period=1u
Vb (b 0) vsource type=pulse val0=5 val1=0 rise=20n fall=20n width=380n period=1u
Shi (in sw g 0) relay vt1=2 vt2=3 ropen=1M rclosed={hi}
Slo (sw 0 b 0) relay vt1=2 vt2=3 ropen=1M rclosed={lo}
L1 (sw o) inductor l=2u
C1 (o 0) capacitor c=1u
Rload (o 0) resistor r=2
tr tran outputstart=16u stop=20u step=2n maxstep=2n"
        )
    };
    let case = Case::new(&buck(0.2, 0.2));
    let doc = case.nominal(&["pmic", "--sens", "test.sp"]);
    let rows = doc["summary"]["sensitivities"].array();
    assert_eq!(rows.len(), 5);
    assert_eq!(rows[2]["parameter"].string(), "slo.rclosed");
    let selected = case.nominal(&["pmic", "--sens", "test.sp", "--param", "Slo.rclosed"]);
    let single = selected["summary"]["sensitivities"].array();
    assert_eq!(single.len(), 1);
    assert_eq!(
        single[0]["sensitivity"].number(),
        rows[2]["sensitivity"].number()
    );
    for (name, reference) in [("shi.rclosed", -0.038), ("slo.rclosed", -0.120)] {
        let row = rows
            .iter()
            .find(|r| r["parameter"].string() == name)
            .unwrap();
        assert_eq!(row["nominal"].number(), 0.2);
        let derivative = row["sensitivity"].number();
        assert!((derivative - reference).abs() < 0.002, "{row:?}");
        let efficiency = |r| {
            let deck = if name == "shi.rclosed" {
                buck(r, 0.2)
            } else {
                buck(0.2, r)
            };
            fs::write(case.0.join("test.sp"), deck).unwrap();
            let report = case.run(&["pmic", "--sens", "test.sp", "--param", "L1", "--json"], 0);
            json::parse(&report)["summary"]["efficiency"].number()
        };
        let fd = (efficiency(0.2002) - efficiency(0.1998)) / 0.0004;
        assert!(
            (derivative / fd - 1.).abs() < 1e-3,
            "{name}: {derivative} vs {fd}"
        );
    }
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
fn aging_hci_matches_parallel_copies_and_retains_width_dependence() {
    let run = |devices: &str| {
        let case = Case::new(&format!(
            "Parallel MOS1 stress
.model nch nmos level=1 vto=0.45 kp=150u lambda=0.05
Vdd dd 0 1.8
Vg g 0 0.9
{devices}
R1 dd out 5k
.op
.end"
        ));
        case.nominal(&["aging", "--sens", "test.sp", "--a-bti", "0"])
    };
    let copies = run("M1 out g 0 0 nch w=2u l=1u m=2");
    let pair = run("M1 out g 0 0 nch w=2u l=1u\nM2 out g 0 0 nch w=2u l=1u");
    let wide = run("M1 out g 0 0 nch w=4u l=1u");
    // Each separate card adds its own small GMIN shunt.
    for key in ["fresh", "aged", "delta_metric", "delta_kp_over_kp"] {
        let a = copies["summary"][key].number();
        let b = pair["summary"][key].number();
        assert!((a / b - 1.).abs() < 1e-7, "{key}: {a} vs {b}");
    }
    let loss = copies["summary"]["delta_kp_over_kp"].number();
    assert!((loss + 0.00443862).abs() < 1e-8);
    assert!((wide["summary"]["delta_kp_over_kp"].number() / loss - 2.).abs() < 1e-7);
}

const BTI: &str = "device=M1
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
lifetime=1 s
";

fn bti_history(case: &Case, law: &str) -> Json {
    fs::write(case.0.join("law.txt"), law).unwrap();
    fs::write(
        case.0.join("die.csv"),
        "device,time_s,temperature_K\nM1,0,300\nM1,1e-6,300\n",
    )
    .unwrap();
    json::parse(&case.run(
        &[
            "sim",
            "--soa",
            "--netlist",
            "test.sp",
            "--aging",
            "law.txt",
            "--thermal-history",
            "die.csv",
        ],
        0,
    ))
}

#[test]
fn issue_1426_bti_and_its_gradient_follow_the_active_source() {
    for (kind, sign) in [("nmos", 1.), ("pmos", -1.)] {
        let run = |pins| {
            let case = Case::new(&format!(
                "diode
Vdd vdd 0 {}
R1 vdd out 20k
C1 out 0 1p
M1 {pins} 0 m w=20u l=1u
.model m {kind} level=1 vto={} kp=100u lambda=0.05
.tran 10n 1u
.end
",
                sign * 3.,
                sign * 0.6
            ));
            let doc = json::parse(&case.run(
                &[
                    "aging", "test.sp", "--sens", "--a-hci", "0", "--param", "Vdd.dc", "--json",
                ],
                0,
            ));
            let s = &doc["summary"];
            [
                s["delta_vth"].number(),
                s["aged"].number(),
                s["sensitivities"].array()[0]["d_delta_vth"].number(),
                bti_history(&case, &BTI.replace("nmos", kind))["delvto"].number(),
            ]
        };
        let reference = run("out out 0");
        assert!((reference[0] - 0.012838).abs() < 1e-6);
        assert!((reference[3] - sign * 0.18383).abs() < 1e-5);
        for (x, y) in run("0 out out").into_iter().zip(reference) {
            assert!((x / y - 1.).abs() < 1e-9, "{kind} {x} vs {y}");
        }
    }
}

#[test]
fn issue_1426_bti_recovery_tracks_reversal_during_a_ramp() {
    let case = Case::new(
        "reversal
Vg g 0 1
Vd d 0 PWL(0 -0.5 1u 0.5)
Vb b 0 -0.5
M1 d g 0 b m w=20u l=1u
.model m nmos level=1 vto=0.6 kp=100u
.tran 10n 1u
.end
",
    );
    let law =
        format!("{BTI}recovery_fraction=0.4 1\nrecovery_beta=2 1\nvth_stress_threshold_v=1.25 V\n");
    // The lower terminal is below -0.25 V for the first quarter only.
    let alpha = bti_history(&case, &law)["alpha"].number();
    assert!((alpha - 0.25).abs() < 1e-10, "{alpha}");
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
fn aging_sens_rejects_global_shunts_outside_the_device_list() {
    for option in ["rshunt=20k", "cshunt=20f"] {
        Case::new(&MOS.replace(".op", &format!(".options {option}\n.op"))).reject(
            "aging",
            &["--param", "rload"],
            3,
        );
    }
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
