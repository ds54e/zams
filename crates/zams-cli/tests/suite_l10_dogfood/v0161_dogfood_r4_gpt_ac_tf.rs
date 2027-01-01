//! Round 4 regressions for small-signal analyses and jump diagnostics.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/milliohm_mesh.rs"]
mod milliohm_mesh;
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

fn numeric_rows(csv: &str) -> Vec<Vec<f64>> {
    csv.lines()
        .skip(1)
        .map(|row| row.split(',').map(|s| s.parse().unwrap()).collect())
        .collect()
}

fn close(got: f64, expected: f64, tolerance: f64) {
    assert!(
        (got - expected).abs() <= tolerance,
        "{got:e} vs {expected:e}"
    );
}

#[test]
fn mismatch_sin_offset_only_rebiases_the_circuit() {
    let deck = "* sine
.param x=agauss(1,.1,1)
V1 a 0 SIN({x} 1 1meg) ac 1
R1 a b 1k
R2 b 0 1k
.end
";
    let c = Case::new(deck);
    let args = [
        "mismatch",
        "ac",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(b)",
        "--start",
        "1",
    ];
    let sine = c.success(&args);
    c.write("dut.sp", &deck.replace("SIN({x} 1 1meg)", "DC {x}"));
    assert_eq!(sine, c.success(&args));
    let mut lines = sine.lines();
    let columns = lines.next().unwrap();
    let fields = lines.next().unwrap();
    assert!(lines.next().is_none());
    for (name, value) in columns.split(',').zip(fields.split(',')).skip(2) {
        let expected = if name == "nominal_real" { 0.5 } else { 0. };
        assert_eq!(value.parse::<f64>().unwrap(), expected, "{name}: {sine}");
    }

    // A nonlinear load still sees the offset through its DC bias.
    let loaded = deck
        .replace("1,.1,1", ".6,.001,1")
        .replace(".end", "D1 b 0 1e-5 .025\n.end");
    c.write("dut.sp", &loaded);
    let response = c.success(&args);
    c.write("dut.sp", &loaded.replace("SIN({x} 1 1meg)", "DC {x}"));
    assert_eq!(response, c.success(&args));
    let slope: f64 = response
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(4)
        .unwrap()
        .parse()
        .unwrap();
    assert!(slope < 0., "{response}");
}

#[test]
fn check_null_phase_is_inconclusive_but_zero_magnitude_passes() {
    let c = Case::new(
        "* null
V1 in 0 ac 1
R1 in x 1k
R2 x 0 1k
R3 in y 1k
R4 y 0 1k
E1 out 0 x y 1
.ac lin 3 1 3
.end
",
    );
    let args = [
        "check",
        "--netlist",
        "dut.sp",
        "--analysis",
        "ac",
        "--probe",
        "v(out)",
        "--golden-csv",
        "ref.csv",
        "--json",
    ];
    c.write("ref.csv", "frequency_hz,phase_deg\n1,0\n2,0\n3,0\n");
    let out = c.run(&args);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    let report = String::from_utf8(out.stdout).unwrap();
    assert!(report.contains("INCONCLUSIVE"), "{report}");
    let reason = String::from_utf8(out.stderr).unwrap();
    assert!(
        reason.contains("undefined phase") && reason.contains("1 Hz"),
        "{reason}"
    );
    c.write("ref.csv", "frequency_hz,magnitude\n1,0\n2,0\n3,0\n");
    assert!(c.success(&args).contains("PASS"));
    c.write(
        "ref.csv",
        "frequency_hz,real(v(out)),imag(v(out))\n1,0,0\n2,-0,0\n3,0,-0\n",
    );
    assert!(c.success(&args).contains("PASS"));
    c.write(
        "ref.csv",
        "frequency_hz,real(v(out)),imag(v(out))\n1,0,0\n2,0,1\n3,0,0\n",
    );
    let mismatch = c.run(&args);
    assert!(String::from_utf8(mismatch.stdout).unwrap().contains("FAIL"));
}

#[test]
fn tf_series_scale_preserves_both_ports_ac_and_thermal_noise() {
    let c = Case::new(
        "* series
I1 0 a dc 0 ac 1p
Rs a b 0.0001
R1 b 0 1t
.tf v(b) I1
.ac lin 3 1 3
.noise v(b) I1 lin 3 1 3
.end
",
    );
    let tf = numeric_rows(&c.success(&["dc", "--tf", "--netlist", "dut.sp"]));
    assert_eq!(tf, [[1e12, 1e12 + 0.0001, 1e12]]);
    let ac = numeric_rows(&c.success(&["ac", "--netlist", "dut.sp", "--probe", "v(b)"]));
    let noise = numeric_rows(&c.success(&["noise", "--netlist", "dut.sp"]));
    assert_eq!((ac.len(), noise.len()), (3, 3));
    for (row, psd) in ac.iter().zip(noise) {
        assert_eq!(&row[1..3], &[1., 0.]);
        close(psd[1], 4. * 1.380649e-23 * 300.15 * 1e12, 1e-20);
    }
}

#[test]
fn milliohm_mesh_ac_and_noise_preserve_corner_response() {
    // The corresponding deck unit test checks the matrix size directly.
    let c = Case::new(&milliohm_mesh::deck(30, "1m"));
    let start = std::time::Instant::now();
    let ac = numeric_rows(&c.success(&[
        "ac",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(n899),v(n0),v(n1),v(n898)",
    ]));
    let noise = numeric_rows(&c.success(&["noise", "--netlist", "dut.sp"]));
    let elapsed = start.elapsed();
    assert!(
        elapsed.as_secs_f64() < 2.,
        "mesh AC and noise took {elapsed:?}"
    );
    assert_eq!((ac.len(), noise.len()), (3, 3));
    for (row, psd) in ac.iter().zip(noise) {
        // Only the parallel RC load returns current to ground. Symmetry
        // splits the unit drive equally between the two links at each corner.
        let wrc = std::f64::consts::TAU * row[0] * 1e-3;
        let re = 1e-3 / (1. + wrc * wrc);
        close(row[1], re, 1e-14);
        close(row[2], -wrc * re, 1e-14);
        for (from, to) in [(5, 9), (13, 1)] {
            close(row[from] - row[to], 5e-4, 1e-14);
            close(row[from + 1] - row[to + 1], 0., 1e-14);
        }
        assert_eq!(psd[0], row[0]);
        let thermal = 4. * 1.380649e-23 * 300.15;
        close(psd[1] / thermal, re, 1e-14);
        close(psd[2] / thermal, 1e3, 1e-8);
    }
    let tf = numeric_rows(&c.success(&["dc", "--tf", "--netlist", "dut.sp"]));
    close(tf[0][0], 1e-3, 1e-14);
    close(tf[0][2], 1e-3, 1e-14);
}

#[test]
fn issue_1555_parallel_wires_preserve_ac_gain_and_noise() {
    for (load, wire, expected) in [
        ("R1 in a 1meg\nR2 b 0 1meg", "0.1u", 0.5),
        (
            "R1 in a 1k\nR2 b 0 3k\nD1 b 0 dm\n.model dm d is=1e-14",
            "0.5u",
            0.117978,
        ),
    ] {
        // Exercise both sides of the small-signal stiff-link cutoff.
        for peer in ["1m", "2m"] {
            let c = Case::new(&format!(
                "* parallel wires
V1 in 0 DC 1 AC 1
{load}
Rw1 a b {wire}
Rw2 b a {peer}
.ac lin 1 1 1
.noise v(b) V1 lin 1 1 1
.end"
            ));
            let ac = numeric_rows(&c.success(&["ac", "dut.sp", "--probe", "v(b)"]));
            close(ac[0][3], expected, 1e-6);
            let noise = numeric_rows(&c.success(&["noise", "dut.sp"]));
            assert!(noise[0][1] > 0.);
            // The input-referred PSD uses the squared transfer gain.
            close((noise[0][1] / noise[0][2]).sqrt(), expected, 1e-6);
        }
    }
}

#[test]
fn weak_return_agrees_across_small_signal_analyses() {
    // A standalone 1 GΩ shunt solves to 1 / 1 nS, one ULP below 1e9.
    for (load, ohms) in [("1t", 1e12), ("1g", 1e-9_f64.recip()), ("10meg", 1e7)] {
        let deck = format!(
            "* weak return
I1 0 a dc 0 ac 1
Rs a b 100u
R1 b 0 {load}
.tf v(b) I1
.ac lin 1 1 1
.noise v(b) I1 lin 1 1 1
.xf v(b) lin 1 1 1
.pz v(b) I1
.sens v(b) ac lin 1 1 1
.end
"
        );
        let c = Case::new(&deck);
        let run = |args: &[&str]| c.success(&[args, &["--netlist", "dut.sp"]].concat());
        let ac = numeric_rows(&run(&["ac", "--probe", "v(b)"]));
        assert_eq!(&ac[0][1..3], &[ohms, 0.]);
        let noise = numeric_rows(&run(&["noise"]));
        let thermal = 4. * 1.380649e-23 * 300.15;
        close(noise[0][1] / (thermal * ohms), 1., 1e-14);
        close(noise[0][2] * ohms / thermal, 1., 1e-14);
        let tf = numeric_rows(&run(&["dc", "--tf"]));
        assert_eq!(tf[0][0], ohms);
        assert_eq!(tf[0][2], ohms);
        let xf = json::parse(&run(&["ac", "--xf", "--json"]));
        assert_eq!(
            xf["runs"].array()[0]["table"]["rows"].array()[0].at(3),
            ohms
        );
        let pz = run(&["ac", "--pz"]);
        let summary = pz.lines().nth(1).unwrap();
        assert_eq!(
            summary.split(',').nth(4).unwrap().parse::<f64>().unwrap(),
            ohms
        );
        let check_sens = |args: &[&str]| {
            let sens = json::parse(&run(args));
            let derivative = |name| {
                sens["runs"].array()[0]["table"]["rows"]
                    .array()
                    .iter()
                    .find(|row| row.array()[1].string() == name)
                    .unwrap()
                    .at(3)
            };
            assert_eq!(derivative("i1.acmag"), ohms);
            close(derivative("r1"), 1., 1e-14);
            assert_eq!(derivative("rs"), 0.);
        };
        check_sens(&["sens", "--json"]);
        c.write("dut.sp", &deck.replace("v(b) ac lin 1 1 1", "v(b) dc"));
        check_sens(&["sens", "--start", "1", "--json"]);
    }
}

#[test]
fn tf_tiny_series_leads_preserve_remote_weak_returns() {
    // No AC clause is required for a unit .tf drive. Include both ends
    // of the chain in the KCL balance when the input also has a return.
    for leads in [
        "Rs a b 100u",
        "R1 a c 100u\nR2 c d 130u\nR3 d e 90u\nR4 e b 170u",
        "R1 a c 100u\nR2 c d 130u\nR3 d e 90u\nR4 e f 170u\nR5 f b 110u",
    ] {
        for load in ["RL b 0 1t", "G1 b 0 b 0 1p", "B1 b 0 I=V(b)*1p"] {
            for input in ["", "Rx a 0 3t"] {
                let c = Case::new(&format!(
                    "* weak return\nI1 0 a 0\n{leads}\n{load}\n{input}\n.tf v(b) I1\n.end\n"
                ));
                let tf = numeric_rows(&c.success(&["dc", "--tf", "--netlist", "dut.sp"]));
                if input.is_empty() {
                    assert_eq!(tf[0][0], 1e12);
                    assert_eq!(tf[0][2], 1e12);
                } else {
                    // The finite leads change the ideal parallel result by
                    // about one unit in the last place.
                    close(tf[0][0], 750e9, 2. * (750e9_f64.next_up() - 750e9));
                }
            }
        }
    }
}

#[test]
fn coupled_inductor_m_scales_only_self_inductance() {
    let deck = include_str!("../../../../tests/fixtures/issues/0870/m4.sp");
    let c = Case::new(deck);
    let args = ["ac", "--netlist", "dut.sp", "--probe", "v(b)"];
    let winding = numeric_rows(&c.success(&args));
    let parallel = include_str!("../../../../tests/fixtures/issues/0870/four.sp");
    c.write("dut.sp", parallel);
    let control = numeric_rows(&c.success(&args));
    assert_eq!((winding.len(), control.len()), (3, 3));
    for (row, reference) in winding.iter().zip(control) {
        close(row[1], reference[1], 1e-14);
        close(row[2], reference[2], 1e-14);
    }
    close(winding[0][1], 0.17559822152780746, 1e-14);
    close(winding[0][2], 0.11538380380644235, 1e-14);

    // The order of the K card and its winding references is immaterial.
    let reversed = deck
        .replace("K1 L1 L2 0.4\n", "")
        .replace("L1 c", "K1 L2 L1 0.4\nL1 c");
    c.write("dut.sp", &reversed);
    assert_eq!(numeric_rows(&c.success(&args)), winding);

    // Two copies of a pair with two parallel primary windings per pair.
    c.write("dut.sp", &deck.replace("b 0 2m", "b 0 2m m=2"));
    let pairs = numeric_rows(&c.success(&args));
    c.write(
        "dut.sp",
        &deck
            .replace("1m m=4", "500u m=2")
            .replace("b 0 2m", "b 0 1m"),
    );
    let reduced = c.run(&args);
    assert!(reduced.status.success());
    assert!(String::from_utf8_lossy(&reduced.stderr).contains("mutual inductance unchanged"));
    let reduced = numeric_rows(&String::from_utf8(reduced.stdout).unwrap());
    assert_eq!(pairs.len(), reduced.len());
    for (row, reference) in pairs.iter().zip(reduced) {
        close(row[1], reference[1], 1e-14);
        close(row[2], reference[2], 1e-14);
    }
    c.write("dut.sp", &deck.replace("0.4", "0.6"));
    let invalid = c.run(&args);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("indefinite"));

    let transient = |source: &str| {
        let text = source
            .replace("0 ac 1", "PULSE(0 1 0 1u 1u 50u 100u)")
            .replace(".ac lin 3 10k 30k\n.print ac v(b)", ".tran 0.1u 20u");
        c.write("dut.sp", &text);
        numeric_rows(&c.success(&["sim", "--netlist", "dut.sp", "--probe", "v(b)"]))
            .iter()
            .map(|row| row[1])
            .fold(0., f64::max)
    };
    let peak = transient(deck);
    close(peak, 0.22873, 2e-4);
    close(peak, transient(parallel), 2e-4);
}

#[test]
fn issue_1494_mixed_coupled_inductor_matches_parallel_windings() {
    let mixed = "simulator lang=spectre
V1 (a 0) vsource dc=0 mag=1
simulator lang=spice
R1 a c 100
L1 c 0 1m m=4
L2 b 0 2m
K1 L1 L2 0.4
R2 b 0 100
";
    let parallel = include_str!("../../../../tests/fixtures/issues/0870/four.sp");
    let c = Case::new(parallel);
    let stable = |args: &[&str]| {
        let run = |threads| c.success(&[args, &["--threads", threads]].concat());
        let serial = run("1");
        assert_eq!(serial, run("4"));
        numeric_rows(&serial)
    };
    let ac = |file| ["ac", "--netlist", file, "--probe", "v(b)", "--start", "10k"];
    c.write("dut.scs", mixed);
    let actual = stable(&ac("dut.scs"));
    let reference = stable(&ac("dut.sp"));
    for i in [1, 2] {
        close(actual[0][i], reference[0][i], 1e-14);
    }

    // Rebind the multiplier at each sweep point, including a return to unity.
    let sweep = mixed
        .replace("V1 (", "parameters copies=1\nV1 (")
        .replace("m=4", "m={copies}");
    c.write(
        "dut.scs",
        &format!("{sweep}.step param copies list 1 4 2 1\n"),
    );
    let rows = stable(&ac("dut.scs"));
    assert_eq!(rows[0], rows[3]);
    assert_eq!(rows[1][1..], actual[0]);

    c.write("dut.scs", &mixed.replace("0.4", "0.6"));
    let invalid = c.run(&ac("dut.scs"));
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("indefinite"));

    let pulse = mixed.replace(
        "dc=0 mag=1",
        "type=pulse val0=0 val1=1 delay=0 rise=1u fall=1u width=50u period=100u",
    );
    c.write("dut.scs", &format!("{pulse}.tran 0.1u 20u\n"));
    let tran = stable(&["sim", "--netlist", "dut.scs", "--probe", "v(b)"]);
    let pulse_copies = parallel
        .replace("0 ac 1", "PULSE(0 1 0 1u 1u 50u 100u)")
        .replace(".ac lin 3 10k 30k\n.print ac v(b)", ".tran 0.1u 20u");
    c.write("dut.sp", &pulse_copies);
    let copies = stable(&["sim", "--netlist", "dut.sp", "--probe", "v(b)"]);
    assert_eq!(tran.len(), 200);
    assert_eq!(copies.len(), tran.len());
    for (row, reference) in tran.iter().zip(copies) {
        close(row[1], reference[1], 2e-4);
    }
}

#[test]
fn coupled_inductor_local_and_inherited_copies_share_only_whole_pairs() {
    // Two independent pairs, each with two primaries coupled to its secondary.
    let explicit = "L1a c 0 1m
L1b c 0 1m
L1c c 0 1m
L1d c 0 1m
L2a b 0 2m
L2b b 0 2m
K1a L1a L2a 0.4
K1b L1b L2a 0.4
K1c L1c L2b 0.4
K1d L1d L2b 0.4";
    let spice = "* pairs\nV1 a 0 0 ac 1";
    let mixed = "simulator lang=spectre\nV1 (a 0) vsource dc=0 mag=1\nsimulator lang=spice";
    let c = Case::new("");
    let response = |source: &str, coils: &str| {
        let file = if source == spice { "dut.sp" } else { "dut.scs" };
        c.write(
            file,
            &format!("{source}\nR1 a c 100\n{coils}\nR2 b 0 100\n"),
        );
        numeric_rows(&c.success(&["ac", "--netlist", file, "--probe", "v(b)", "--start", "10k"]))
    };
    // A fractional primary multiplier still applies within each copy.
    let fractional = response(spice, "L1 c 0 500u m=0.5\nL2 b 0 1m\nK1 L1 L2 0.4");
    let reference = response(spice, explicit);
    for source in [spice, mixed] {
        let pair = ".subckt pair p s copies=2\nK1 L2 L1 0.4\nL1 p 0 1m m={copies}\nL2 s 0 2m\n.ends\nX1 c b pair m=2";
        let half = response(source, &pair.replace("copies=2", "copies=0.5"));
        for i in [1, 2] {
            close(half[0][i], fractional[0][i], 1e-14);
        }
        for coils in [
            "L1 c 0 1m m=4\nL2 b 0 2m m=2\nK1 L1 L2 0.4",
            pair,
            ".subckt coil p\nL1 p 0 1m\n.ends\nX1 c coil m=4\nL2 b 0 2m m=2\nK1 X1.L1 L2 0.4",
        ] {
            let actual = response(source, coils);
            for i in [1, 2] {
                close(actual[0][i], reference[0][i], 1e-14);
            }
        }
    }
}

#[test]
fn ac_phase_span_uses_the_same_branch_as_average() {
    for rotation in [179., -1.] {
        let c = Case::new(&format!(
            "* case
V1 a 0 ac 1 {rotation}
R1 a b 1k
L1 b 0 1m
.ac lin 3 9meg 11meg
.meas ac lo MIN vp(b)
.meas ac hi MAX vp(b)
.meas ac avg AVG vp(b)
.meas ac pp PP vp(b)
.end
"
        ));
        let report = json::parse(&c.success(&["dut.sp", "--json"]));
        let m = &report["runs"].array()[0]["measurements"];
        let phase = |mhz: f64| {
            let base = if rotation == 179. { -181. } else { -1. };
            base + (1. / (std::f64::consts::TAU * mhz)).atan().to_degrees()
        };
        close(m["lo"].number(), phase(11.), 1e-10);
        close(m["hi"].number(), phase(9.), 1e-10);
        close(
            m["avg"].number(),
            (phase(9.) + 2. * phase(10.) + phase(11.)) / 4.,
            1e-10,
        );
        close(m["pp"].number(), phase(9.) - phase(11.), 1e-10);
    }
}

#[test]
fn mismatch_antiphase_keeps_cartesian_spread_and_null_polar_sigmas() {
    for excitation in ["1 180", "-1", "1 -180", "1 540"] {
        let c = Case::new(&format!(
            "* mm
.param r=agauss(1k,10,1)
V1 a 0 ac 1
V2 b 0 ac {excitation}
R1 a out {{r}}
R2 b out 1k
.end
"
        ));
        let text = c.success(&[
            "mismatch",
            "ac",
            "--netlist",
            "dut.sp",
            "--probe",
            "v(out)",
            "--start",
            "1",
            "--json",
        ]);
        // The shared JSON test reader lacks a null variant.
        let report = json::parse(&text.replace("null", r#""null""#));
        let row = &report["runs"].array()[0]["table"]["rows"].array()[0];
        let field = |key| {
            &row.array()[report["runs"].array()[0]["table"]["columns"]
                .array()
                .iter()
                .position(|k| k["name"].string() == key)
                .unwrap()]
        };
        for name in [
            "nominal_real",
            "nominal_imag",
            "sensitivity_imag",
            "cov_ri",
            "cov_ir",
            "cov_ii",
        ] {
            assert_eq!(field(name).number(), 0., "{name}: {text}");
        }
        close(field("sensitivity_real").number(), -0.005, 1e-12);
        close(field("cov_rr").number(), 0.005_f64.powi(2), 1e-14);
        close(field("rms").number(), 0.005, 1e-12);
        for name in ["sigma_mag", "sigma_db", "sigma_phase_deg"] {
            assert_eq!(field(name).string(), "null", "{name}: {text}");
        }
    }
}

#[test]
fn mismatch_roundoff_nulls_keep_only_cartesian_statistics() {
    for drives in [
        "V1 a 0 ac 1\nV2 b 0 ac 1 120\nV3 c 0 ac 1 240\nR2 b out 1k\nR3 c out 1k",
        "V1 a 0 ac .1\nV2 b 0 ac .3 180\nR2 b out 3k\nR3 out 0 7k",
    ] {
        let c = Case::new(&format!(
            "* null\n.param r=agauss(1k,10,1)\n{drives}\nR1 a out {{r}}\n.end\n"
        ));
        let csv = c.success(&[
            "mismatch",
            "ac",
            "--netlist",
            "dut.sp",
            "--probe",
            "v(out)",
            "--start",
            "1",
        ]);
        let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
        assert!(row[10].parse::<f64>().unwrap() > 0., "{csv}");
        assert_eq!(&row[11..], &["", "", ""], "{csv}");
    }
}

#[test]
fn noise_raw_current_reports_amperes_per_root_hz() {
    let c = Case::new(
        "* test
I1 0 out 0 ac 1
R1 out 0 1k
.noise v(out) I1 lin 3 1 3
.end
",
    );
    let psd = numeric_rows(&c.success(&[
        "noise",
        "--netlist",
        "dut.sp",
        "--raw-out",
        "z.raw",
        "--raw-ascii",
    ]));
    let raw = fs::read_to_string(c.0.join("z.raw")).unwrap();
    let (header, data) = raw.split_once("Values:\n").unwrap();
    assert!(
        header.contains("\tonoise_spectrum\tvoltage-density\n"),
        "{header}"
    );
    assert!(
        header.contains("\tinoise_spectrum\tcurrent-density\n"),
        "{header}"
    );
    let samples: Vec<f64> = data
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!((psd.len(), samples.len()), (3, 12));
    for (row, point) in psd.iter().zip(samples.as_chunks::<4>().0) {
        close(row[1] / row[2], 1e6, 1e-8);
        close(point[2], row[1].sqrt(), 1e-22);
        close(point[3], row[2].sqrt(), 1e-25);
    }
}

#[test]
fn ac_reverse_diode_rs_converges_with_a_weak_return() {
    for load in ["R1 out 0 1g", "G1 out 0 out 0 1n"] {
        let c = Case::new(&format!(
            "* diode
I1 0 out dc -1n ac 1
{load}
D1 out 0 dd
.model dd d(rs=0.1)
.ac lin 3 1 3
.print ac v(out)
.end
",
        ));
        let bias = numeric_rows(&c.success(&["dc", "--netlist", "dut.sp", "--probe", "v(out)"]));
        close(bias[0][0], -0.998991, 1e-6);
        let rows = numeric_rows(&c.success(&["ac", "--netlist", "dut.sp", "--probe", "v(out)"]));
        assert_eq!(rows.len(), 3);
        for row in rows {
            close(row[1], 1. / (1e-9 + 1e-12), 1.);
            assert_eq!(row[2], 0.);
        }
    }
}

#[test]
fn hb_rectifier_with_weak_bleeds_converges_at_each_order() {
    for (rs, expected_dc) in [
        (0.05, 0.1629341439),
        (0.1, 0.1629322108),
        (0.5, 0.1629167467),
    ] {
        let c = Case::new(&format!(
            "* rectifier
V1 in 0 dc 0.5 sin(0.5 0.3 1meg) ac 1
R1 in a 10
D1 a k dd
R2 k out 5
R3 out 0 10k
C3 out 0 100p
R4 out 0 1g
R5 a 0 2g
.model dd d(is=1e-14 cjo=1p rs={rs})
.end
",
        ));
        for k in [22, 25, 28] {
            let csv = c.success(&[
                "hb",
                "--netlist",
                "dut.sp",
                "--probe",
                "v(out)",
                "--fund",
                "1meg",
                "--harmonics",
                &k.to_string(),
            ]);
            assert_eq!(csv.lines().count(), k + 2);
            let dc = csv.lines().nth(1).unwrap().split(',').nth(4).unwrap();
            close(dc.parse().unwrap(), expected_dc, 1e-9);
        }
    }
}

#[test]
fn why_jump_constant_driver_reports_both_laws_and_origins() {
    let c = Case::new(
        "* test
V1 a 0 dc 1
B1 a 0 V=2
.tran 1n 2n
.end
",
    );
    let args = ["why", "--analysis", "jump", "--netlist", "dut.sp"];
    let live = c.run(&[&args[..], &["--live"]].concat());
    assert!(!live.status.success());
    for text in [c.success(&args), String::from_utf8(live.stderr).unwrap()] {
        for label in [
            "ideal constraint conflict (0 = 1)",
            "v1 [",
            "dut.sp:2",
            "b1 [",
            "dut.sp:3",
        ] {
            assert!(text.contains(label), "{text}");
        }
    }
}

#[test]
fn k_with_m2_does_not_produce_indefinite_inductance() {
    let deck = "* k m=2 regression
V1 in 0 0 ac 1
R1 in n1 100
L1 n1 0 10u m=2
L2 n2 0 10u m=2
K1 L1 L2 0.8
R2 n2 0 100
.ac lin 1 1meg 1meg
.print ac v(n2)
.end
";
    let c = Case::new(deck);
    let rows = numeric_rows(&c.success(&["ac", "--netlist", "dut.sp", "--probe", "v(n2)"]));
    assert_eq!(rows.len(), 1);
    let vmag = rows[0][1];
    assert!(
        vmag > 0. && vmag < 1.,
        "secondary voltage {vmag} out of range"
    );
    c.write("dut.sp", &deck.replace("10u m=2", "5u"));
    let flat = numeric_rows(&c.success(&["ac", "--netlist", "dut.sp", "--probe", "v(n2)"]));
    close(rows[0][1], flat[0][1], 1e-14);
    close(rows[0][2], flat[0][2], 1e-14);
}

#[test]
fn subcircuit_x_m_parameter_scales_current() {
    let deck = "* m= on X
.subckt buf in out
R1 in out 1k
.ends
X1 a b buf m=2
V1 a 0 1
R2 b 0 1
.dc V1 1 1 1
.print dc v(b) i(V1)
.end
";
    let c = Case::new(deck);
    let out = c.success(&["dc", "--netlist", "dut.sp", "--probe", "v(b)"]);
    let rows = numeric_rows(&out);
    assert_eq!(rows.len(), 1);
    // Two parallel 1k branches drive the 1 ohm load: 1 / (500 + 1).
    close(rows[0][1], 1. / 501., 1e-14);
}

#[test]
fn issue_1487_weak_return_survives_a_low_resistance_lead() {
    for lead in ["Rs a b 1m", "Rs a b 100u", "Rs a c 1m\nRt c b 100u"] {
        let c = Case::new(&format!(
            "* weak return\nI1 0 a dc 1p ac 1p\n{lead}\nR1 b 0 1t\n.op\n.tran 1u 10u\n.sens v(b)\n.end\n"
        ));
        let run = |args: &[&str]| {
            let solve = |threads| c.success(&[args, &["--threads", threads]].concat());
            let serial = solve("1");
            for workers in ["4", "8"] {
                assert_eq!(serial, solve(workers));
            }
            serial
        };
        // All the applied current flows through R1, so dV(b)/dR1 = I1.
        let op = run(&["op", "dut.sp"]);
        let b = op
            .lines()
            .next()
            .unwrap()
            .split(',')
            .position(|v| v == "v(b)")
            .unwrap();
        close(numeric_rows(&op)[0][b], 1., 1e-13);
        let wave = numeric_rows(&run(&["sim", "dut.sp", "--probe", "v(b)"]));
        close(wave.last().unwrap()[1], 1., 1e-13);
        let sens = run(&["sens", "dut.sp"]);
        let row = sens
            .lines()
            .find(|line| line.starts_with("\"r1\","))
            .unwrap();
        close(
            row.rsplit(',').next().unwrap().parse().unwrap(),
            1e-12,
            1e-25,
        );
    }
}

#[test]
fn issue_1487_floating_ammeter_preserves_the_weak_dc_return() {
    // With a 100 µΩ lead these returns span conductance ratios 1e9..1e16.
    // Vm fixes only V(a) - V(m), so all of I1 reaches R2 and V(b) = 1 V.
    for shunt in [1e5, 1e6, 4.8e6, 1e7, 1e8, 1e9, 1e10, 4.8e10, 1e11, 1e12] {
        let current = 1. / shunt;
        let c = Case::new(&format!(
            "* floating current probe\nI1 0 a {current:e}\nVm a m 0\nR1 m b 100u\nR2 b 0 {shunt:e}\n.op\n.end\n"
        ));
        let op = c.success(&["op", "dut.sp"]);
        let rows = numeric_rows(&op);
        let value = |name| {
            let column = op
                .lines()
                .next()
                .unwrap()
                .split(',')
                .position(|s| s == name);
            rows[0][column.unwrap()]
        };
        close(value("v(b)"), 1., 1e-13);
        close(value("i(vm)"), current, current * 1e-13);
    }
}
