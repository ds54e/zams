//! CLI regressions for the third DC, transient and AC dogfood run.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Case(PathBuf);

impl Case {
    fn new(deck: &str) -> Self {
        let case = Self(test_dir::create("zams-dogfood"));
        case.write("dut.sp", deck);
        case
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn success(&self, args: &[&str]) -> String {
        let out = self.run(args);
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn batch_dc_resets_measurements_at_outer_bias_changes() {
    let deck = "* nested
V1 a 0 1
V2 b 0 2
R1 a x 1k
R2 b x 1k
.dc V1 0 1 1 V2 0 10 10
.meas dc crossing when v(x)=3
.end
";
    let c = Case::new(deck);
    let out = c.run(&["dut.sp", "--json"]);
    assert!(!out.status.success());
    let json = String::from_utf8(out.stdout).unwrap();
    assert!(json.contains("\"points\":4"), "{json}");
    for bias in [0, 10] {
        assert!(
            json.contains(&format!("\"crossing@v2={bias}\":null")),
            "{json}"
        );
        assert!(
            json.contains(&format!("v2={bias}: measurement crossing did not resolve")),
            "{json}"
        );
    }
    c.write("valid.sp", &deck.replace("when v(x)=3", "find v(x) at=0.5"));
    let json = c.success(&["valid.sp", "--json"]);
    assert!(
        json.contains("\"crossing@v2=0\":2.5e-1") && json.contains("\"crossing@v2=10\":5.25e0"),
        "{json}"
    );
}

#[test]
fn gmin_is_one_shunt_per_intrinsic_junction() {
    let deck = "* Reverse biased junctions
V1 a 0 1
R1 a x 1meg
D1 0 x dd m=10
R2 a y 1meg
M1 y 0 0 0 mm m=10 w=10u l=1u
.model dd d(is=1e-14)
.model mm nmos(level=1 vto=0.5 kp=100u)
.options gmin=1e-6
.op
.end
";
    let c = Case::new(deck);
    for copies in [1, 10] {
        c.write("bias.sp", &deck.replace("m=10", &format!("m={copies}")));
        let csv = c.success(&["op", "--netlist", "bias.sp"]);
        assert_eq!(csv.lines().next(), Some("v(a),v(x),v(y),i(v1)"));
        for v in csv.lines().nth(1).unwrap().split(',').skip(1).take(2) {
            assert!((v.parse::<f64>().unwrap() - 0.5).abs() < 1e-7, "{csv}");
        }
    }
}

fn measurement(json: &str, name: &str) -> f64 {
    json.split_once(&format!("\"{name}\":"))
        .unwrap_or_else(|| panic!("{json}"))
        .1
        .split([',', '}'])
        .next()
        .unwrap()
        .parse()
        .unwrap_or_else(|_| panic!("{json}"))
}

#[test]
fn buffered_capacitor_uses_outgoing_ramp_current() {
    let deck = "* buffer
V1 a 0 PWL(0 0 1u 1)
E1 x 0 a 0 1
C1 x 0 1n
.tran 100n 1u
.meas tran sample find i(E1) at=500n
.end
";
    let c = Case::new(deck);
    for method in ["be", "trbdf2", "trap"] {
        let json = c.success(&[
            "sim",
            "--netlist",
            "dut.sp",
            "--method",
            method,
            "--probe",
            "i(E1)",
            "--json-out",
            "-",
        ]);
        assert!(
            (measurement(&json, "sample") + 1e-3).abs() < 1e-12,
            "{method} {json}"
        );
    }
}

fn has_ngspice() -> bool {
    Command::new("ngspice")
        .arg("-v")
        .output()
        .is_ok_and(|o| o.status.success())
}

#[test]
fn ngspice_verification_resolves_exp_edges_on_the_print_grid() {
    if !has_ngspice() {
        return;
    }
    let deck = include_str!("../../../../tests/fixtures/issues/0903/exp.cir");
    for (source, sample, expected) in [
        (deck.to_owned(), 4, 1.),
        (deck.replace("250n", "1n"), 980, 0.),
        (
            deck.replace("980n 1n 1020n 1n", "300n 100n 900n 100n"),
            1,
            0.,
        ),
        (
            deck.replace("V1 a 0 EXP(0 1 ", "I1 0 a DC 0 EXP(0 1m "),
            4,
            1.,
        ),
        (
            deck.replace(".tran 250n", "V2 b 0 AM(1 1 1 10 20 1.1u 0 90)\n.tran 1n"),
            981,
            1. - (-1_f64).exp(),
        ),
    ] {
        let c = Case::new(&source);
        let csv = c.success(&[
            "sim",
            "--netlist",
            "dut.sp",
            "--probe",
            "v(a)",
            "--verify-ngspice",
        ]);
        let value: f64 = csv
            .lines()
            .nth(sample)
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert!(
            (value - expected).abs() < 1e-6,
            "{source} at sample {sample}: {value}"
        );
    }
}

#[test]
fn ngspice_verification_checks_resistor_power_in_watts() {
    if !has_ngspice() {
        return;
    }
    // The two parsers disagree on the braced denominator. The difference
    // in R2 power is about 0.35 mW, below the voltage tolerance.
    let deck = "* divider
V1 a 0 0.8
.param k=1
R1 a e r='1k*(1+v(e))/{k+9}'
R2 e 0 1k
.tran 1n 3n
.end
";
    let args = ["sim", "dut.sp", "--probe", "@r2[p]", "--verify-ngspice"];
    let c = Case::new(deck);
    for extra in [&[][..], &["--rtol", "0"]] {
        let out = c.run(&[&args[..], extra].concat());
        let log = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(4), "{log}");
        assert!(
            log.contains("ngspice mismatch") && log.contains("@r2[p]"),
            "{log}"
        );
    }
    c.success(&[&args[..], &["--atol", "2e-3"]].concat());
    Case::new(&deck.replace("{k+9}", "(k+9)")).success(&args);
}

#[test]
fn ngspice_verification_preserves_braced_denominators() {
    if !has_ngspice() {
        return;
    }
    let args = ["sim", "dut.sp", "--probe", "v(e)", "--verify-ngspice"];
    for source in [
        "B1 e 0 V=v(a)/{k+1}",
        "E1 e 0 value='v(a)/{k+1}'",
        "G1 0 e cur='1m*v(a)/{k+1}'",
    ] {
        let deck =
            format!("* law\nV1 a 0 0.8\n.param k=2\n{source}\nR1 e 0 1k\n.tran 1n 3n\n.end\n");
        let out = Case::new(&deck).run(&args);
        let log = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(4), "{source}: {log}");
        assert!(log.contains("ngspice mismatch"), "{source}: {log}");
        Case::new(&deck.replace("{k+1}", "(k+1)")).success(&args);
    }
}

#[test]
fn ngspice_verification_translates_dialect_functions_with_embedded_braces() {
    if !has_ngspice() {
        return;
    }
    let deck = "* IF requires translation to a conditional in ngspice
V1 a 0 0.8
.param k=2
B1 e 0 V=if(v(a)>0,{k+1}*v(a),0)
R1 e 0 1k
.tran 1n 3n
.end
";
    Case::new(deck).success(&["sim", "dut.sp", "--probe", "v(e)", "--verify-ngspice"]);
}

#[test]
fn ngspice_verification_exposes_mixed_comparison_precedence() {
    if !has_ngspice() {
        return;
    }
    let deck = include_str!("../../../../tests/fixtures/issues/0943/comparison.sp");
    for (law, mismatch) in [
        ("v(cmd)==v(sense)>0.5", true),
        ("v(cmd)!=v(sense)<0.5", true),
        ("(v(cmd)==v(sense))>0.5", false),
        ("v(cmd)==(v(sense)>0.5)", false),
    ] {
        let c = Case::new(&deck.replace("v(cmd)==v(sense)>0.5", law));
        let out = c.run(&[
            "sim",
            "--netlist",
            "dut.sp",
            "--probe",
            "v(out)",
            "--verify-ngspice",
            "--atol",
            "0",
            "--rtol",
            "0",
        ]);
        let log = String::from_utf8_lossy(&out.stderr);
        assert_eq!(
            out.status.code(),
            Some(if mismatch { 4 } else { 0 }),
            "{law}: {log}"
        );
        if mismatch {
            assert!(
                log.contains("ngspice mismatch") && log.contains("solver=0e0 ngspice=1e0"),
                "{log}"
            );
        }
    }
}

#[test]
fn spice_powers_group_left_and_verify_against_ngspice() {
    let deck = "* powers
V1 in 0 2
B1 x 0 V=2**3**v(in)
R1 x 0 1k
.tran 1n 2n
.print tran v(x)
.end
";
    let c = Case::new(deck);
    for (expr, expected) in [
        ("2**3**v(in)", 64.),
        ("2^3^v(in)", 64.),
        ("2**(3**v(in))", 512.),
    ] {
        c.write("law.sp", &deck.replace("2**3**v(in)", expr));
        let mut args = vec!["sim", "--netlist", "law.sp", "--probe", "v(x)"];
        if has_ngspice() {
            args.extend(["--verify-ngspice", "--atol", "0", "--rtol", "0"]);
        }
        let csv = c.success(&args);
        assert_eq!(csv.lines().count(), 3);
        for row in csv.lines().skip(1) {
            assert_eq!(
                row.split_once(',').unwrap().1.parse::<f64>().unwrap(),
                expected
            );
        }
    }
}

#[test]
fn ac_dec_includes_the_requested_upper_band_edge() {
    let deck = "* test
V1 a 0 0 ac 1
R1 a x 1k
C1 x 0 1n
.ac dec 1 10k 900k
.meas ac low min vm(x)
.meas ac area integ vm(x)
.print ac vm(x)
.end
";
    let c = Case::new(deck);
    // ngspice-47 distributes the whole intervals across the band only
    // when it spans at least one decade.
    for (spec, start, intervals, decades_per_step) in [
        ("1 10k 900k", 1e4, 1, 90_f64.log10()),
        // Cross the 32-point MC batch boundary.
        ("20 10k 900k", 1e4, 39, 90_f64.log10() / 39.),
        ("10 100k 900k", 1e5, 9, 0.1),
        ("1 100k 200k", 1e5, 0, 1.),
    ] {
        c.write("rc.sp", &deck.replace("1 10k 900k", spec));
        let csv = c.success(&["ac", "--netlist", "rc.sp", "--probe", "v(x)"]);
        assert_eq!(csv.lines().count(), intervals + 2, "{csv}");
        for (i, row) in csv.lines().skip(1).enumerate() {
            let hz: f64 = row.split_once(',').unwrap().0.parse().unwrap();
            let expected = start * 10_f64.powf(i as f64 * decades_per_step);
            assert!((hz / expected - 1.).abs() < 1e-14, "{spec}: {row}");
        }
        let last = csv.lines().last().unwrap().split(',').collect::<Vec<_>>();
        let hz: f64 = last[0].parse().unwrap();
        if start == 1e4 {
            assert_eq!(hz, 900_000.);
        }
        let expected = 1. / (1. + (std::f64::consts::TAU * hz * 1e-6).powi(2)).sqrt();
        let low = last[3].parse::<f64>().unwrap();
        assert!((low - expected).abs() < 1e-12);
        let json = c.success(&["rc.sp", "--json"]);
        assert_eq!(measurement(&json, "low"), low, "{json}");
        let mc = c.success(&[
            "mc",
            "--netlist",
            "rc.sp",
            "--analysis",
            "ac",
            "--runs",
            "1",
        ]);
        assert_eq!(mc.lines().next(), Some("run,status,low,area"));
        let trial = mc.lines().nth(1).unwrap().strip_prefix("0,ok,").unwrap();
        let (minimum, area) = trial.split_once(',').unwrap();
        assert_eq!(minimum.parse::<f64>().unwrap(), low, "{spec}: {mc}");
        assert_eq!(
            area.parse::<f64>().unwrap(),
            measurement(&json, "area"),
            "{spec}: {mc}"
        );
    }
}

#[test]
fn noise_and_sp_keep_fixed_decade_density() {
    let c = Case::new(
        "noise
V1 a 0 0 ac 1
R1 a x 1k
C1 x 0 1n
.noise v(x) V1 dec 2 10k 900k
.end
",
    );
    c.write(
        "ports.sp",
        "ports
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=50
R1 in out 50
.sp dec 1 10meg 900meg
.end
",
    );
    for (command, file, expected) in [
        (
            "noise",
            "dut.sp",
            &[1e4, 1e4 * 10_f64.sqrt(), 1e5, 1e5 * 10_f64.sqrt()][..],
        ),
        ("sp", "ports.sp", &[1e7, 1e8][..]),
    ] {
        let csv = c.success(&[command, "--netlist", file]);
        assert_eq!(csv.lines().count(), expected.len() + 1, "{csv}");
        for (row, hz) in csv.lines().skip(1).zip(expected) {
            let actual: f64 = row.split_once(',').unwrap().0.parse().unwrap();
            assert!((actual / hz - 1.).abs() < 1e-14, "{csv}");
        }
    }
}

#[test]
fn explicit_measurements_respect_retained_transient_interval() {
    let deck = "* start
V1 a 0 PWL(0 0 1u 1 2u 0)
R1 a 0 1k
.tran 10n 2u 1.5u 1n
.meas tran pk max v(a)
.meas tran earlier find v(a) at=1u
.meas tran p0 max v(a) from=0 to=2u
.end
";
    let c = Case::new(deck);
    let out = c.run(&["sim", "--netlist", "dut.sp", "--json-out", "-"]);
    assert!(!out.status.success());
    let json = String::from_utf8(out.stdout).unwrap();
    for name in ["pk", "p0"] {
        assert!((measurement(&json, name) - 0.5).abs() < 1e-12, "{json}");
    }
    assert!(
        json.contains("\"earlier\":null") && json.contains("outside the sampled range"),
        "{json}"
    );
}

#[test]
fn unrelated_modulation_jump_preserves_smooth_derivatives() {
    let deck = "* stats
V1 a 0 SFFM(0 1 1 0 1 1u 0 90)
V2 b 0 PWL(0 0 2u 2)
R1 a 0 1k
R2 b 0 1k
.tran 100n 2u
.meas tran da deriv v(b) at=1u
.meas tran dw deriv v(b) when v(b)=1
.end
";
    let c = Case::new(deck);
    let json = c.success(&["sim", "--netlist", "dut.sp", "--json-out", "-"]);
    for name in ["da", "dw"] {
        assert!((measurement(&json, name) - 1e6).abs() < 1e-6, "{json}");
    }
    for (pwl, level, slope) in [
        ("0 -1 2u 1", "0", 1e6),
        ("0 -100 2u 100", "0", 1e8),
        // A smooth 5 V/ns edge crossing 2.5 V at the unrelated SFFM jump.
        ("0 0 999.5n 0 1u 2.5 1000.5n 5", "2.5", 5e9),
    ] {
        let when = format!("when v(b)={level}");
        let crossing = deck.replace("0 0 2u 2", pwl).replace("when v(b)=1", &when);
        c.write("crossing.sp", &crossing);
        let json = c.success(&[
            "sim",
            "--netlist",
            "crossing.sp",
            "--probe",
            "v(b)",
            "--wave-out",
            "crossing.zwf",
            "--wave-grid",
            "accepted",
            "--json-out",
            "-",
        ]);
        for (name, condition) in [("da", "at=1u"), ("dw", when.as_str())] {
            let value = measurement(&json, name);
            assert!((value / slope - 1.).abs() < 1e-12, "{json}");
            let card = format!("tran {name} deriv v(b) {condition}");
            let replay = c.success(&["wave", "meas", "crossing.zwf", "--meas", &card]);
            assert_eq!(measurement(&replay, name), value, "{replay}");
        }
    }
    c.write("jump.sp", &deck.replace("deriv v(b) at", "deriv v(a) at"));
    let out = c.run(&["sim", "--netlist", "jump.sp", "--json-out", "-"]);
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stdout).contains("undefined at a jump"),
        "{out:?}"
    );
}

#[test]
fn explicit_voltage_probe_keeps_saved_currents_in_all_writers() {
    let deck = "* save
V1 in 0 2
R1 in x 1k
R2 x 0 1k
.option savecurrents
.tran 1n 2n
.end
";
    let c = Case::new(deck);
    for probe in ["v(x)", "v(x),i(V1)"] {
        let csv = c.success(&["sim", "--netlist", "dut.sp", "--probe", probe]);
        assert_eq!(csv.lines().next(), Some("time_s,v(x),i(v1)"));
        let row = csv.lines().nth(1).unwrap().split(',').collect::<Vec<_>>();
        assert_eq!(row[1].parse::<f64>().unwrap(), 1.);
        assert_eq!(row[2].parse::<f64>().unwrap(), -1e-3);
    }
    c.success(&[
        "sim",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(x)",
        "--wave-out",
        "saved.zwf",
    ]);
    let query = c.success(&["wave", "query", "saved.zwf", "--probe", "i(v1)"]);
    assert!(query.trim().ends_with(",-0.001"), "{query}");
    c.success(&[
        "sim",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(x)",
        "--raw-out",
        "saved.raw",
        "--raw-ascii",
    ]);
    let raw = fs::read_to_string(c.0.join("saved.raw")).unwrap();
    assert!(raw.contains("i(v1)") && raw.contains("v(x)"), "{raw}");
}

#[test]
fn algebraic_measurements_include_the_projected_print_peak() {
    let deck = "* window
V1 a 0 PWL(0 0 1u 1)
B1 y 0 V=10*exp(-((v(a)-0.251)/0.001)^2)
R1 y 0 1k
.tran 1n 1u 0 100n
.meas tran pk max v(y)
.meas tran sample find v(y) at=251n
.end
";
    let c = Case::new(deck);
    let csv = c.success(&[
        "sim",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(y)",
        "--json-out",
        "stats.json",
    ]);
    let row = csv.lines().nth(251).unwrap().split_once(',').unwrap();
    assert!((row.0.parse::<f64>().unwrap() - 251e-9).abs() < 1e-20);
    assert_eq!(row.1.parse::<f64>().unwrap(), 10.);
    for json in [
        fs::read_to_string(c.0.join("stats.json")).unwrap(),
        c.success(&["dut.sp", "--json"]),
        c.success(&["sim", "--netlist", "dut.sp", "--json-out", "-"]),
    ] {
        for name in ["sample", "pk"] {
            assert!((measurement(&json, name) - 10.).abs() < 1e-12, "{json}");
        }
    }
    // On the accepted grid only the chord endpoints are available offline.
    let online = c.success(&[
        "sim",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(y)",
        "--wave-grid",
        "accepted",
        "--wave-out",
        "accepted.zwf",
        "--json-out",
        "-",
    ]);
    for (name, op) in [("sample", "find v(y) at=251n"), ("pk", "max v(y)")] {
        let card = format!("tran {name} {op}");
        let replay = c.success(&["wave", "meas", "accepted.zwf", "--meas", &card]);
        assert_eq!(measurement(&online, name), measurement(&replay, name));
    }
}
