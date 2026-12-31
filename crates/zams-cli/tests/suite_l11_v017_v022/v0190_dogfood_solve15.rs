//! Regression decks from the v0.18.0 solver and analysis dogfood run.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("zams-solve15"))
    }
    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }
    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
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
    fn json(&self, args: &[&str]) -> json::Json {
        if args.first() == Some(&"stb") && args.contains(&"--json") {
            self.run(&[args, &["-o", "stb.json"]].concat(), 0);
            let full = json::parse(&fs::read_to_string(self.0.join("stb.json")).unwrap());
            assert!(matches!(
                full["runs"].array()[0]["table"]["truncated"],
                json::Json::False
            ));
            full
        } else {
            json::parse(&self.run(args, 0).0)
        }
    }
    fn record(deck: &str) -> Self {
        let b = Self::new();
        b.write("eye.sp", deck);
        b.run(
            &["sim", "eye.sp", "--probe", "v(x)", "--wave-out", "eye.zwf"],
            0,
        );
        b
    }
    fn eye(&self, extra: &[&str], code: i32) -> String {
        let mut args = vec![
            "wave",
            "eye",
            "eye.zwf",
            "--probe",
            "v(x)",
            "--ui",
            "1n",
            "--mode",
            "statistical",
        ];
        args.extend(extra);
        let (out, err) = self.run(&args, code);
        if code == 0 {
            out
        } else {
            err
        }
    }
    fn liberty(&self, spec: &str) -> String {
        self.write("cell.toml", spec);
        let r = self.json(&[
            "char",
            "--liberty",
            "cell.toml",
            "--out",
            "cell.lib",
            "--json",
        ]);
        assert_eq!(r["status"].string(), "COMPLETED");
        self.read("cell.lib")
    }
}
#[test]
fn issue_802_gaussian_tails_beyond_six_sigma() {
    let b = Bench::record(
        r#"* alternating NRZ
V1 x 0 PULSE(0 1 0 20p 20p 980p 2n)
.tran 5p 200n
.end
"#,
    );
    // UI - 2 sigma Q^-1(BER), within one of the 128 phase bins.
    for (ber, ps) in [
        ("1e-3", 567.3675),
        ("1e-9", 160.307),
        ("1e-12", 15.1723),
        ("1e-15", 0.),
    ] {
        let r = json::parse(&b.eye(&["--rj", "70p", "--target-ber", ber], 0));
        let width = r["eyes"].array()[0]["eye_width"].number();
        assert!((width - ps * 1e-12).abs() <= 1e-9 / 128., "{r:?}");
        if ps == 0. {
            assert_eq!(width, 0.);
        }
    }
    assert!(b
        .eye(&["--rj", "70p", "--target-ber", "1e-20"], 3)
        .contains("precision"));
}

#[test]
fn issue_803_design_source_bias_survives_overrides() {
    let b = Bench::new();
    let deck = r#"* DC plus waveform
.param vv=2
V1 in 0 DC {vv} PULSE(0 1 1n 1p 1p 1n 2n)
R1 in out 1k
R2 out 0 1k
.sens V(out)
.end
"#;
    for (source, slope) in [
        (deck.to_owned(), 0.5),
        (
            deck.replace("V1 in 0", "I1 0 in")
                .replace("PULSE(0 1 1n 1p 1p 1n 2n)", "SIN(0 1 1k)"),
            1000.,
        ),
    ] {
        b.write("after.sp", &source);
        for value in [2., 4.] {
            let mut args = vec!["sens", "after.sp", "--design", "vv", "--probe", "v(out)"];
            if value == 4. {
                args.extend(["--set", "vv=4"]);
            }
            let r = b.json(&args);
            let p = &r["payload"];
            assert!((p["values"].at(0) - value * slope).abs() < 1e-8, "{r:?}");
            assert!(
                (p["parameters"].array()[0]["derivatives"].at(0) / slope - 1.).abs() < 1e-7,
                "{r:?}"
            );
        }
    }
    // A shared VCVS gain forces the paired-solve path. V(result) = vv²/2.
    b.write(
        "fd.sp",
        &deck.replace(".sens", "E1 result 0 out 0 {vv}\n.sens"),
    );
    let r = b.json(&[
        "sens",
        "fd.sp",
        "--design",
        "vv",
        "--probe",
        "v(result)",
        "--set",
        "vv=4",
    ]);
    let parameter = &r["payload"]["parameters"].array()[0];
    assert_eq!(parameter["method"].string(), "central_fd");
    assert!((parameter["derivatives"].at(0) - 4.).abs() < 1e-7);
}

#[test]
fn issue_804_receiver_charge_excludes_conductance() {
    let b = Bench::new();
    for (capacitor, resistor) in [(true, true), (true, false), (false, true)] {
        let deck = r#"* inverter
Mn y a 0 0 n W=2u L=1u
Mp y a vdd vdd p W=4u L=1u
.model n nmos level=1 kp=1m vto=0.3
.model p pmos level=1 kp=0.5m vto=-0.3
Cin a 0 5f
Rin a 0 1k
.end
"#;
        b.write(
            "min.sp",
            &deck
                .replace("Rin a 0 1k", if resistor { "Rin a 0 1k" } else { "" })
                .replace("Cin a 0 5f", if capacitor { "Cin a 0 5f" } else { "" }),
        );
        let lib = b.liberty(
            r#"cell="INV"
netlist="min.sp"
slews_ps=[20]
loads_ff=[5]
"#,
        );
        let mut tables = lib
            .lines()
            .filter(|line| line.contains("receiver_capacitance"));
        for _ in 0..4 {
            let pf: f64 = tables
                .next()
                .unwrap()
                .split('"')
                .nth(1)
                .unwrap()
                .parse()
                .unwrap();
            if capacitor {
                assert!((pf - 0.005).abs() < 1e-8, "{pf} pF");
            } else {
                assert_eq!(pf, 0.);
            }
        }
    }
}

#[test]
fn issue_805_ibis_rejects_permanent_drive() {
    let b = Bench::new();
    b.write(
        "buf.sp",
        r#"* always enabled
M1 n1 a 0 0 n w=100u l=1u
M2 n1 a vdd vdd p w=200u l=1u
M3 y n1 0 0 n w=60u l=1u
M4 y n1 vdd vdd p w=120u l=1u
Ren en 0 100k
.model n nmos level=1 kp=1m vto=0.3
.model p pmos level=1 kp=0.5m vto=-0.3
.end
"#,
    );
    b.write(
        "buf.toml",
        r#"netlist="buf.sp"
"#,
    );
    let (_, err) = b.run(
        &["char", "--ibis", "buf.toml", "--out", "buf.ibs", "--json"],
        3,
    );
    assert!(
        err.contains("enable") && err.contains("high-impedance"),
        "{err}"
    );
    assert!(!b.0.join("buf.ibs").exists());
}

#[test]
fn issue_806_off_center_threshold_preserves_clock() {
    let b = Bench::record(
        r#"* runs of two
V1 x 0 PULSE(0 1 0 800p 800p 1200p 4n)
.tran 5p 200n
.end
"#,
    );
    for (threshold, ps) in [("0.1", 360.), ("0.2", 520.), ("0.5", 1000.)] {
        let r = json::parse(&b.eye(&["--threshold", threshold], 0));
        assert!((r["phase"].number() - 400e-12).abs() < 1e-15, "{r:?}");
        let eye = &r["eyes"].array()[0];
        assert!((eye["eye_height"].number() - 1.).abs() < 1e-6);
        assert!(
            (eye["eye_width"].number() - ps * 1e-12).abs() < 7.813e-12,
            "{r:?}"
        );
    }
}

#[test]
fn issue_807_target_ber_requires_transitions() {
    let b = Bench::record(
        r#"* two transitions in 200 ns
V1 x 0 PULSE(0 1 10n 20p 20p 99980p 200n)
.tran 5p 200n
.end
"#,
    );
    let err = b.eye(&["--target-ber", "1e-6"], 3);
    assert!(err.contains("64") && err.contains("found 2"), "{err}");
}

#[test]
fn issue_808_emir_constant_current_at_limit() {
    let b = Bench::new();
    b.write(
        "eq.dspf",
        r#"*|DSPF 1.0
.SUBCKT x pad out
*|NET pad 0
Rw pad out 50 L=2e-6 W=1e-6 $LAYER=M1
.ENDS
"#,
    );
    for dt in ["1n", "2n", "0.5n"] {
        b.write(
            "test.sp",
            &r#"* wire
V1 pad 0 1
I1 out 0 10m
.tran 1n 10n
.end
"#
            .replace("1n 10n", &format!("{dt} 10n")),
        );
        let boundary = r#"[M1]
avg = "10 mA/um"
rms = "11 mA/um"
peak = "11 mA/um"
"#;
        for limits in [
            boundary.to_owned(),
            boundary.replace("rms = \"11", "rms = \"10"),
        ] {
            b.write("boundary.toml", &limits);
            let r = b.json(&[
                "emir",
                "--netlist",
                "test.sp",
                "--dspf",
                "eq.dspf",
                "--pad",
                "pad",
                "--limits",
                "boundary.toml",
            ]);
            assert_eq!(r["status"].string(), "PASS");
            let wire = &r["payload"]["segments"].array()[0];
            for metric in ["i_avg_a", "i_rms_a"] {
                assert!(wire[metric].number() <= wire["i_peak_a"].number());
                assert!((wire[metric].number() - 0.01).abs() < 1e-16);
            }
        }
    }
}

#[test]
fn issue_809_emir_rejects_impossible_temperature() {
    let b = Bench::new();
    b.write(
        "dc.sp",
        r#"* unit wire
V1 pad 0 1
R1 out 0 99
.tran 1n 10n
.end
"#,
    );
    b.write(
        "b.dspf",
        r#"*|DSPF 1.0
.SUBCKT x pad out
*|NET pad 0
Rw pad out 1 L=2e-6 W=1e-6 $LAYER=M1
.ENDS
"#,
    );
    b.write(
        "lim.toml",
        r#"[M1]
avg = "11 mA/um"
rms = "11 mA/um"
peak = "11 mA/um"
"#,
    );
    let (out, err) = b.run(
        &[
            "emir",
            "--netlist",
            "dc.sp",
            "--dspf",
            "b.dspf",
            "--pad",
            "pad",
            "--limits",
            "lim.toml",
            "--rth-wire",
            "10000",
            "--tile-k",
            "-500",
        ],
        3,
    );
    assert!(format!("{out}{err}").contains("--tile-k"));
}

#[test]
fn issue_810_latch_propagates_data_while_open() {
    let b = Bench::new();
    let lib = b.liberty(
        r#"cell="LATCH"
slews_ps=[20]
loads_ff=[5]
"#,
    );
    for kind in ["setup_falling", "hold_falling", "rising_edge"] {
        assert!(lib.contains(kind));
    }
    let q = lib.split_once("pin (q)").unwrap().1;
    let data = q
        .split("timing ()")
        .find(|a| a.contains("related_pin : \"d\""))
        .unwrap();
    for token in [
        "when : \"clk\"",
        "positive_unate",
        "timing_type : combinational",
        "cell_rise",
        "cell_fall",
        "rise_transition",
        "fall_transition",
    ] {
        assert!(data.contains(token), "{token}");
    }
}

#[test]
fn issue_811_bounded_switching_voltages_pass() {
    let b = Bench::new();
    let inverter = r#"Switching CMOS inverter
.model n nmos level=1 vto=0.4 kp=200u
.model p pmos level=1 vto=-0.4 kp=100u
VDD vdd 0 1.2
VIN in 0 PULSE(0 1.2 1n 100p 100p 2n 5n)
MN out in 0 0 n w=1u l=0.18u
MP out in vdd vdd p w=2u l=0.18u
CL out 0 10f
.tran 10p 10n
.assert v(out) max=5
.end
"#;
    let rectifier = r#"Diode rectifier
Vin in 0 SIN(0 5 1k)
D1 in out rect
.model rect D(Is=1e-14)
R1 out 0 1k
C1 out 0 1u
.tran 10u 3m
.assert v(out) max=100
.end
"#;
    for (deck, expected) in [(inverter, 1.2), (rectifier, 4.3)] {
        b.write("safe.sp", deck);
        let report = b.json(&["sim", "--soa", "--netlist", "safe.sp"]);
        assert!(matches!(report["violated"], json::Json::False));
        assert!(
            (report["value"].number() - expected).abs() < 0.01,
            "{report:?}"
        );
        let (direct, _) = b.run(&["safe.sp"], 0);
        assert!(direct.contains(r#""violated":false"#), "{direct}");
        b.run(&["check", "--json", "--netlist", "safe.sp"], 0);
    }
    // A bound on one voltage must not certify a current in the same batch,
    // even when the numeric limit is larger than every source amplitude.
    b.write(
        "mixed.sp",
        &inverter.replace(".end", ".assert i(VDD) 5\n.end"),
    );
    let (out, _) = b.run(&["sim", "--soa", "--netlist", "mixed.sp"], 5);
    let reports = json::parse(&out);
    assert!(matches!(reports.array()[0]["violated"], json::Json::False));
    assert!(matches!(reports.array()[1]["violated"], json::Json::Null));

    // The rail bound requires passive grounded capacitance, no inductors
    // and no controlled sources.
    for extra in [
        "C2 in out 1p",
        "C2 out 0 -0.1u",
        "L2 in x 1m\nR2 x 0 1k",
        "G1 0 out in 0 1u",
    ] {
        b.write(
            "unbounded.sp",
            &rectifier.replace(".tran", &format!("{extra}\n.tran")),
        );
        let (out, _) = b.run(&["sim", "--soa", "--netlist", "unbounded.sp"], 5);
        assert!(
            matches!(json::parse(&out)["violated"], json::Json::Null),
            "{out}"
        );
    }

    // A limit within the supply envelope still needs independent evidence.
    for (limit, verdict) in [("4.5", "null"), ("4", "true")] {
        b.write(
            "tight.sp",
            &rectifier.replace("max=100", &format!("max={limit}")),
        );
        let (out, _) = b.run(
            &["sim", "--soa", "--netlist", "tight.sp"],
            if verdict == "true" { 1 } else { 5 },
        );
        assert!(out.contains(&format!(r#""violated":{verdict}"#)), "{out}");
    }
}

#[test]
fn issue_811_isolated_rc_cannot_certify_a_hidden_peak() {
    let b = Bench::new();
    let deck = r#"CMOS crossover current with storage
.model n nmos level=1 vto=0.5 kp=200u
.model p pmos level=1 vto=-0.5 kp=100u
VDD vdd 0 1.02
VIN in 0 PWL(0 -5 1u 6 2u 6)
MN out in 0 0 n w=100u l=1u
MP out in vdd vdd p w=200u l=1u
{load}
.tran 1u 2u
.assert i(VDD) 500n
.end
"#;
    for (load, verdict) in [
        ("VX x 0 1\nRX x y 1k\nCX y 0 1p", "true"),
        ("CX in 0 1p", "true"),
        ("RX in x 1k\nCX x 0 1p", "true"),
        ("EX x 0 in 0 1\nRX x y 1k\nCX y 0 1p", "true"),
        ("LX in x 1m\nRX x 0 1k", "true"),
        // Output charge changes the supply current. Without an observed
        // excess the replay still cannot certify a safe upper bound.
        ("CX out 0 1p", "null"),
        ("RX out x 1k\nCX x 0 1p", "null"),
    ] {
        b.write("soa_false_safe.sp", &deck.replace("{load}", load));
        let code = if verdict == "true" { 1 } else { 5 };
        let (out, _) = b.run(&["sim", "--soa", "--netlist", "soa_false_safe.sp"], code);
        let expected = format!(r#""violated":{verdict}"#);
        assert!(out.contains(&expected), "{load}: {out}");
        // A solved transient retains the evidence and reports a diagnostic (#820).
        let (direct, err) = b.run(&["soa_false_safe.sp"], code);
        assert!(direct.contains(&expected), "{load}: {direct}");
        assert!(err.contains(".assert"), "{err}");
        let (check, _) = b.run(&["check", "--json", "--netlist", "soa_false_safe.sp"], code);
        assert!(check.contains(&expected), "{load}: {check}");
    }
    // The negative resistor amplifies the crossover pulse past the 6 V
    // drive. The coarse mesh sees about 6.06 V, the fine mesh sees 7.56 V.
    let active = deck
        .replace("MN out in 0 0", "MN out in s 0")
        .replace(
            "{load}",
            "CX in 0 1p\nRS s 0 620.7\nRA s x 1meg\nRB x 0 -1000666.7",
        )
        .replace("i(VDD) 500n", "v(x) max=7");
    for step in ["1u", "0.1n"] {
        b.write(
            "active.sp",
            &active.replace(".tran 1u", &format!(".tran {step}")),
        );
        if step == "1u" {
            let raw = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&b.0)
                .args(["sim", "--soa", "--netlist", "active.sp"])
                .output()
                .unwrap();
            let code = raw.status.code().unwrap();
            let out = String::from_utf8(raw.stdout).unwrap();
            let report = json::parse(&out);
            assert!(
                (code == 5 && matches!(report["violated"], json::Json::Null))
                    || (code == 1 && matches!(report["violated"], json::Json::True)),
                "code={code} {out}"
            );
            let (direct, _) = b.run(&["active.sp"], code);
            assert!(
                (code == 5 && direct.contains(r#""violated":null"#))
                    || (code == 1 && direct.contains(r#""violated":true"#)),
                "code={code} {direct}"
            );
        } else {
            let (out, _) = b.run(&["sim", "--soa", "--netlist", "active.sp"], 1);
            let report = json::parse(&out);
            assert!(matches!(report["violated"], json::Json::True));
            assert!((report["value"].number() - 7.56).abs() < 0.01, "{out}");
        }
    }

    // An ideal source fixes its terminal voltage even if its load current
    // needs refinement. A load voltage has no such guarantee.
    let pulsed = deck
        .replace("{load}", "CX out 0 1p")
        .replace("PWL(0 -5 1u 6 2u 6)", "PULSE(-5 6 0 1u 1u 1u 4u)");
    for (probe, code, verdict) in [
        ("v(vdd) 1.1", 0, "false"),
        ("v(in) 7", 0, "false"),
        ("v(out) 1.5", 5, "null"),
    ] {
        b.write("stress.sp", &pulsed.replace("i(VDD) 500n", probe));
        let (out, _) = b.run(&["sim", "--soa", "--netlist", "stress.sp"], code);
        assert!(
            out.contains(&format!(r#""violated":{verdict}"#)),
            "{probe}: {out}"
        );
    }
    // With no varying source, discharging the initial 1 V still drives
    // a 2.5 nA crossover peak (1 mV overlap at VDD = 1.001 V).
    for (init, tran) in [("\n.ic v(in)=1", "5u"), (" ic=1", "5u uic")] {
        let discharge = deck
            .replace("{load}", "")
            .replace(
                "VIN in 0 PWL(0 -5 1u 6 2u 6)",
                &format!("R1 in 0 1k\nC1 in 0 1n{init}"),
            )
            .replace("1.02", "1.001")
            .replace("500n", "1n")
            .replace("2u\n.assert", &format!("{tran}\n.assert"));
        b.write("discharge.sp", &discharge);
        let (out, _) = b.run(&["sim", "--soa", "--netlist", "discharge.sp"], 1);
        assert!(out.contains(r#""violated":true"#), "{init}: {out}");
    }
}

#[test]
fn issue_817_importance_weights_near_27_sigma() {
    let b = Bench::new();
    b.write(
        "normal.sp",
        r#"normal
V1 out 0 {agauss(0,1,1)}
R1 out 0 1k
.end
"#,
    );
    for (k, exact) in [
        // Reference probabilities are erfc(k / sqrt(2)) / 2.
        ("27.25", 8.309263799347652e-164),
        ("27.3", 2.1207986243201e-164),
        ("27.35", 5.399481133409957e-165),
        ("37.99", 4.2202155e-316),
    ] {
        let dir = format!("t{k}");
        b.run(
            &[
                "study",
                "mc",
                "--high-sigma",
                "--netlist",
                "normal.sp",
                "--analysis",
                "dc",
                "--probe",
                "v(out)",
                "--spec",
                &format!("v(out) < {k}"),
                "--runs",
                "4096",
                "--seed",
                "34",
                "--campaign",
                &dir,
            ],
            0,
        );
        let report = json::parse(&b.read(&format!("{dir}/report.json")));
        let p = &report["points"].array()[0];
        assert_eq!(p["status"].string(), "verified");
        let range = if k == "37.99" { 60.0..80. } else { 80.0..120. };
        assert!(range.contains(&p["ess"].number()), "{p:?}");
        let ci = &p["ci95"];
        assert!(ci.at(0) <= exact && exact <= ci.at(1), "{p:?}");
    }
}

#[test]
fn issue_819_bad_values_are_deck_errors() {
    let b = Bench::new();
    for v in ["1k*", "1k)", "zz", "1@", "1 2 3", "1Ω", "1k 5%"] {
        b.write("v.sp", &format!("t\nV1 a 0 1\nR1 a 0 {v}\n.op\n.end\n"));
        b.run(&["v.sp"], 3);
    }
    for v in ["1µ", "1μ"] {
        b.write("v.sp", &format!("t\nV1 a 0 1\nR1 a 0 {v}\n.op\n.end\n"));
        b.run(&["v.sp"], 0);
    }
    fs::write(
        b.0.join("latin.sp"),
        b"t\nV1 a 0 1\nR1 a 0 1\xb5\n.op\n.end\n",
    )
    .unwrap();
    b.run(&["latin.sp"], 3);
}

#[test]
fn issue_822_phase_margin_at_rising_unity_gain() {
    let b = Bench::new();
    b.write(
        "hp_loop.sp",
        r#"AC-coupled 3-pole high-pass negative feedback loop: T(s) = gain * (s / (s + w1))^3
.param gain=4
Vin in 0 DC 0 PULSE(0 1m 0 1u 1u 2u 1)
E0 n0 0 in fb {gain}
C1 n0 n1 15.915494309189533n
R1 n1 0 1k
E1 b1 0 n1 0 1
C2 b1 n2 15.915494309189533n
R2 n2 0 1k
E2 b2 0 n2 0 1
C3 b2 ret 15.915494309189533n
R3 ret 0 1k
Vprobe ret fb 0
.stb Vprobe dec 50 100 1e6
.tran 10u 5m
.end
"#,
    );
    for (gain, expected) in [("4", 27.16), ("10", -7.03)] {
        let r = b.json(&[
            "stb",
            "--netlist",
            "hp_loop.sp",
            "--set",
            &format!("gain={gain}"),
            "--json",
        ]);
        let margin = r["runs"].array()[0]["table"]["rows"]
            .array()
            .iter()
            .find_map(|row| match row.array()[6] {
                json::Json::Number(n) => Some(n),
                _ => None,
            })
            .unwrap();
        assert!((margin - expected).abs() < 0.02, "{margin}");
        let design = b.json(&[
            "sens",
            "hp_loop.sp",
            "--design",
            "gain",
            "--probe",
            "pm",
            "--analysis",
            "stb",
            "--set",
            &format!("gain={gain}"),
        ]);
        let p = &design["payload"];
        assert!((p["values"].at(0) - expected).abs() < 0.03);
        assert!(p["parameters"].array()[0]["derivatives"].at(0) < 0.);
    }
    // A margin greater than 90 degrees exposes a full-turn error if
    // the mismatch report aligns its phase to the opposite direction.
    b.write(
        "band.sp",
        r#"Bandpass T(s) = 4s/(1+s)^2
Vloop p n 0
G1 0 x n 0 1
R1 x 0 1
C1 x 0 1
G2 0 y x 0 1
R2 y 0 1
C2 y 0 1
Ga p 0 x 0 {agauss(4,.01,1)}
Gb 0 p y 0 4
Rp p 0 1
.stb Vloop lin 21 0 2
.end
"#,
    );
    let (report, _) = b.run(
        &[
            "mismatch",
            "stb",
            "--netlist",
            "band.sp",
            "--probe",
            "Vloop",
        ],
        0,
    );
    let pm = report
        .lines()
        .find(|row| row.contains("phase_margin_deg"))
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!((pm - 120.).abs() < 1e-9, "{report}");
}

#[test]
fn issue_823_stb_transmission_zeros_in_both_modes() {
    let b = Bench::new();
    b.write(
        "stb_zero.sp",
        r#"Single-ended feedback loop with LC series shunt trap (transmission zero at 159.155 kHz)
Vin in 0 DC 0
E1 n1 0 in fb 10
R1 n1 n2 1k
Ltrap n2 ntrap 1m
Ctrap ntrap 0 1n
Cpole n2 0 10n
E2 ret 0 n2 0 1
Vprobe ret fb 0
.stb Vprobe dec 20 1e3 1e7
.end
"#,
    );
    b.write(
        "diff_zero.sp",
        r#"Differential opamp loop with slight R/C feedback asymmetry
E_dm_p dmp 0 inp inn 25
E_dm_n dmn 0 inn inp 25
Rp1 dmp outp 1k
Cp1 outp 0 10p
Rn1 dmn outn 1k
Cn1 outn 0 12p
Rfb_p outp retp 10k
Rsh_p retp 0 10k
Rfb_n outn retn 10.5k
Rsh_n retn 0 10k
Vp1 retp inn 0
Vp2 retn inp 0
.stb Vp1 dec 10 1e3 1e9
.end
"#,
    );
    let single = b.json(&["stb", "--netlist", "stb_zero.sp", "--json"]);
    let diff = b.json(&[
        "stb",
        "--netlist",
        "diff_zero.sp",
        "--diff-probes",
        "Vp1,Vp2",
        "--json",
    ]);
    for (r, count) in [(&single, 81), (&diff, 61)] {
        let rows = r["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows.len(), count);
        assert!(rows
            .iter()
            .any(|row| matches!(row.array()[6], json::Json::Number(_))));
    }
}

#[test]
fn issue_824_signed_osdi_flicker_in_all_noise_analyses() {
    let Some(compiler) = std::env::var_os("PATH").and_then(|path| {
        std::env::split_paths(&path)
            .map(|p| p.join(format!("openvaf-r{}", std::env::consts::EXE_SUFFIX)))
            .find(|p| p.is_file())
    }) else {
        eprintln!("external OpenVAF-R compiler unavailable");
        return;
    };
    let b = Bench::new();
    b.write(
        "signed_fl.va",
        r#"`include "disciplines.vams"
module signed_fl_res(p, n);
  inout p, n;
  electrical p, n;
  parameter real r = 1000.0;
  parameter real kf = 1e-16;
  real i_pn;
  analog begin
    i_pn = V(p, n) / r;
    I(p, n) <+ i_pn;
    I(p, n) <+ white_noise(4.0 * 1.380649e-23 * $temperature / r, "thermal");
    I(p, n) <+ flicker_noise(kf * i_pn, 1.0, "flicker");
  end
endmodule
"#,
    );
    b.write(
        "deck.sp",
        r#"Signed OSDI flicker_noise test
.param vbias=1.0
V1 in 0 DC {vbias} AC 1.0 SIN(0.0 0.2 10e6)
NR1 in out rmod
R2 out 0 1k
.model rmod signed_fl_res_analog
.noise v(out) V1 lin 2 1e3 1e5
.tran 2n 100n
.end
"#,
    );
    let (path, _) = b.run(
        &[
            "pdk",
            "compile",
            "signed_fl.va",
            "--cache-dir",
            "./osdi_cache",
            "--openvaf-bin",
            compiler.to_str().unwrap(),
        ],
        0,
    );
    let model = path.trim();
    for bias in ["vbias=-1.0", "vbias=1.0"] {
        let r = b.json(&[
            "noise",
            "--netlist",
            "deck.sp",
            "--osdi",
            model,
            "--set",
            bias,
            "--json",
        ]);
        assert!(
            (r["runs"].array()[0]["table"]["rows"].array()[0].at(1) / 2.0788035947e-17 - 1.).abs()
                < 1e-8,
            "{r:?}"
        );
    }
    let r = b.json(&[
        "pss",
        "--pnoise",
        "--netlist",
        "deck.sp",
        "--osdi",
        model,
        "--period",
        "100e-9",
        "--probe",
        "v(out)",
        "--frequency",
        "1e4,1e5",
        "--flicker",
        "--json",
    ]);
    let rows = r["runs"].array()[0]["table"]["rows"].array();
    assert!(rows[0].at(1) > rows[1].at(1) && rows[1].at(1) > 0.);
    let (out, _) = b.run(
        &[
            "sim",
            "--netlist",
            "deck.sp",
            "--osdi",
            model,
            "--probe",
            "v(out)",
            "--noise-fmax",
            "1e9",
            "--noise-flicker",
        ],
        0,
    );
    assert!(out.lines().skip(1).any(|line| line
        .split_once(',')
        .unwrap()
        .1
        .parse::<f64>()
        .unwrap()
        < 0.));
}

#[test]
fn issue_1520_deep_stopband_phase_does_not_exhaust_stb_refinement() {
    let b = Bench::new();
    b.write(
        "trap.sp",
        "LC transmission zero
E1 n1 0 0 fb 100
R1 n1 n2 1k
Ltrap n2 ntrap 1m
Ctrap ntrap 0 1n
Cpole n2 0 10n
E2 ret 0 n2 0 1
Vprobe ret fb 0
.stb Vprobe dec 20 1e3 1e7
.end",
    );
    let trap = b.json(&["stb", "--netlist", "trap.sp", "--json"]);
    // Two crossings surround the notch, then the pole rolls off.
    let margins = trap["runs"].array()[0]["table"]["rows"]
        .array()
        .iter()
        .filter(|row| matches!(row.array()[6], json::Json::Number(_)))
        .count();
    assert_eq!(margins, 3);
    b.write(
        "line.sp",
        "matched 1 ns cable
E1 n1 0 0 fb 100
R1 n1 n2 1k
C1 n2 0 1n
E2 n3 0 n2 0 1
Rs n3 l1 50
T1 l1 0 l2 0 z0=50 td=1n
Rt l2 0 50
Vprobe l2 fb 0
.end",
    );
    let report = b.run(&["stb", "--netlist", "line.sp", "--loops"], 0).0;
    let cable = json::parse(report.lines().nth(1).unwrap());
    // T = 50 exp(-s ns) / (1 + s us), interpolated on the default grid.
    assert!((cable["unity_gain_hz"].number() / 7.956e6 - 1.).abs() < 1e-3);
    assert!((cable["phase_margin_deg"].number() - 88.28).abs() < 0.05);
}
