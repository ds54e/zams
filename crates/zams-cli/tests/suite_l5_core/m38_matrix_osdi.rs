//! Exercise the real CLI with fully elaborated decks and offline signatures.
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Bench {
    fn new() -> Self {
        let b = Self(test_dir::create("m38"));
        b.write("match.s1p", "# Hz S RI R 50\n1e3 0 0\n1e11 0 0\n");
        b
    }
    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }
    fn run(&self, args: &str) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args.split_whitespace())
            .output()
            .unwrap()
    }
    fn ok(&self, cmd: &str) -> String {
        let out = self.run(&format!("{cmd} --netlist deck.sp"));
        assert!(out.status.success(), "{cmd}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }
}
const PORT: &str = r#"Yload out 0 nport file="match.s1p""#;
fn deck(body: &str) -> String {
    format!(
        "matrix\nVin in 0 DC 1 SIN(1 0.1 1meg) AC 1
Vprobe in x 0
R1 x out 10
{body}
.tran 10n 1u
.hb 1meg 9
.ac lin 2 1meg 2meg
.noise V(out) Vin lin 2 1meg 2meg
.sens V(out) AC lin 2 1meg 2meg
.tf I(Vin) Vin
.stb Vprobe lin 2 1meg 2meg
.end\n"
    )
}
#[test]
fn pss_nport_pulse_reports_truncation() {
    let b = Bench::new();
    b.write(
        "deck.sp",
        &deck(PORT).replace("SIN(1 0.1 1meg)", "PULSE(0 1 0 0.1n 0.1n 10n 1u)"),
    );
    let cmd = "pss --netlist deck.sp --period 1u --probe v(out)";
    for k in [9, 31] {
        let compat = b.run(&format!(
            "compat deck.sp --json --analysis pss --period 1u --harmonics {k}"
        ));
        assert!(
            !compat.status.success()
                && String::from_utf8_lossy(&compat.stdout).contains("NPORT_HB_TRUNCATED")
        );
        let out = b.run(&format!("{cmd} --harmonics {k}"));
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && err.contains("NPORT_HB_TRUNCATED")
                && err.contains(&format!("engine=hb harmonics={k} harmonic_tail="))
                && !err.contains("closure"),
            "{err}"
        );
    }
    let out = b.run(&format!("{cmd} --method be"));
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("NPORT_METHOD_UNSUPPORTED")
    );
    b.write("deck.sp", &deck(PORT).replace(".hb 1meg 9", ".hb 1meg 5"));
    for (flag, k) in [("", 5), ("--harmonics 31", 31)] {
        let out = b.run(&format!("{cmd} {flag}"));
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            out.status.success()
                && err.contains(&format!("engine=hb harmonics={k} harmonic_tail="))
                && !err.contains("closure"),
            "{err}"
        );
    }
    let pac = b.ok("pss --pac --period 1u --probe v(out) --frequency 123k --harmonics 7");
    let row = numbers(&pac);
    assert!((row[3] - 5. / 6.).abs() < 1e-12 && (row[5] - row[3]).abs() < 1e-12);
}
fn numbers(csv: &str) -> Vec<f64> {
    csv.lines()
        .skip(1)
        .flat_map(|line| line.split(',').filter_map(|s| s.parse::<f64>().ok()))
        .collect()
}

#[test]
fn ideal_transformer_with_two_winding_capacitors_at_a_nanosecond_edge() {
    let b = Bench::new();
    b.write(
        "deck.sp",
        "ideal 1:2 transformer with winding capacitance, 1 ns edge
V1 in 0 PULSE(0 1 1u 1n 1n 5u 10u)
R1 in p 50
L1 p 0 1
L2 s 0 4
K1 L1 L2 1
C1 p 0 100p
C2 s 0 25p
R2 s 0 1k
.tran 100n 30u
.meas tran vs find v(s) at=2.2u
.end
",
    );
    for method in ["trap", "gear", "be", "trbdf2"] {
        let run = |threads| {
            let out = b.run(&format!(
                "sim deck.sp --method {method} --threads {threads} --probe v(s) --profile"
            ));
            let log = String::from_utf8(out.stderr).unwrap();
            assert!(out.status.success(), "{method} {threads}T: {log}");
            let vs: f64 = log
                .lines()
                .find_map(|s| s.strip_prefix("vs = "))
                .unwrap()
                .parse()
                .unwrap();
            // Reflect the secondary to 250 ohms and 100 pF. Integrating the
            // 1 ns ramp against the two poles of 200 pF*s² + 0.024 S*s + 1/H
            // gives twice the primary voltage at 2.2 us.
            assert!((vs - 1.666584527459).abs() < 1e-7, "{method}: {vs}");
            let hash = log
                .split_whitespace()
                .find_map(|s| s.strip_prefix("trajectory_hash="))
                .unwrap();
            (vs.to_bits(), hash.to_owned(), out.stdout)
        };
        assert_eq!(run(1), run(4), "{method}");
    }
}

#[test]
fn parallel_inductors_preserve_uic_trapped_flux() {
    let b = Bench::new();
    let src = "flux\nL1 a 0 1u IC=1m\nL2 a 0 2u IC=0\nR1 a 0 1k\n.tran 0.1n 1n 0 1p UIC\n.end\n";
    b.write("deck.sp", src);
    let samples = |probe| numbers(&b.ok(&format!("sim --probe {probe}")));
    let v = samples("v(a)");
    let i1 = samples("i(l1)");
    let i2 = samples("i(l2)");
    // The total current decays with L_eq/R = 2/3 ns. Equal winding
    // voltages preserve L1*i1 - L2*i2 throughout the transient.
    assert!((v[0] - 1e-10).abs() < 1e-22);
    for j in (1..v.len()).step_by(2) {
        let exact = -(-1.5e9 * v[j - 1]).exp();
        assert!((v[j] - exact).abs() < 2e-6, "{} vs {exact}", v[j]);
        assert!((i1[j] - 2. * i2[j] - 1e-3).abs() < 1e-13);
    }
    // The same ICs must not offset the DC split or AC phasors.
    let biased = src
        .replace(" UIC", "")
        .replace(".end", "Iin 0 a DC 3m AC 3m\n.ac lin 2 1meg 2meg\n.end");
    b.write("deck.sp", &biased);
    for (probe, dc) in [("i(l1)", 2e-3), ("i(l2)", 1e-3)] {
        assert!((numbers(&b.ok(&format!("dc --probe {probe}")))[0] - dc).abs() < 1e-14);
        assert!((samples(probe)[1] - dc).abs() < 1e-14);
        let ac = numbers(&b.ok(&format!("ac --probe {probe}")));
        assert_eq!(ac.len(), 10);
        for row in ac.as_chunks::<5>().0 {
            let wt = std::f64::consts::TAU * row[0] * (2e-9 / 3.);
            let real = dc / (1. + wt * wt);
            assert!((row[1] - real).abs() < 1e-14);
            assert!((row[2] + wt * real).abs() < 1e-14);
        }
    }
}

#[test]
fn shooting_accepts_constant_pwl_supply() {
    let b = Bench::new();
    let src = deck("VDD vdd 0 PWL(0 1.8)\nR2 out vdd 50")
        .replace("SIN(1 0.1 1meg)", "PULSE(0 1 0 1n 1n 0.49u 1u)");
    b.write("deck.sp", &src);
    for (analysis, cmd) in [
        ("pss", "pss --probe v(out)"),
        ("pac", "pss --pac --probe v(out) --frequency 123k"),
        ("pnoise", "pss --pnoise --probe v(out) --frequency 123k"),
        ("pstb", "stb --periodic"),
    ] {
        let compat = b.run(&format!(
            "compat deck.sp --json --analysis {analysis} --period 1u"
        ));
        assert!(compat.status.success(), "{compat:?}");
        b.ok(&format!("{cmd} --period 1u"));
    }
    b.write("deck.sp", &src.replace("PWL(0 1.8)", "PWL(0 0 1u 1.8)"));
    b.ok("pss --period 1u --start 1u --probe v(out)");
    let compat = b.run("compat deck.sp --json --analysis pss --period 1u --start 1u");
    assert!(compat.status.success(), "{compat:?}");
    b.write("deck.sp", &src.replace("R2 out vdd 50", PORT));
    for cmd in [
        "hb",
        "pss --period 1u",
        "pss --pnoise --period 1u --frequency 123k",
    ] {
        let out = b.run(&format!("{cmd} --netlist deck.sp --probe v(out)"));
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr).contains("PWL_NONPERIODIC element=vdd"),
            "{out:?}"
        );
    }
}

#[test]
fn freq_control_node_and_behavioral_tables() {
    let b = Bench::new();
    b.write(
        "deck.sp",
        "node\nVin freq 0 1\nE1 out 0 freq 0 2\nG1 0 z freq 0 1m\nR1 z 0 1k\n.end\n",
    );
    assert_eq!(numbers(&b.ok("dc --probe v(out)"))[0], 2.);
    assert_eq!(numbers(&b.ok("dc --probe v(z)"))[0], 1.);
    for law in [
        "E1 out 0 FREQ {V(in)}=(0 1 0)",
        "G1 out 0 FREQ(V(in))=(0 1 0)",
        "B1 out 0 V=FREQ(V(in))=(0 1 0)",
    ] {
        b.write("deck.sp", &format!("table\nVin in 0 1\n{law}\n.end\n"));
        let out = b.run("dc --netlist deck.sp --probe v(out)");
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr).contains("FREQ_TABLE_UNSUPPORTED"),
            "{law} {out:?}"
        );
    }
}

#[test]
fn spectre_subckt_refusal_uses_original_source() {
    let b = Bench::new();
    b.write(
        "deck.scs",
        "simulator lang=spectre
// a comment

subckt cell (out)
  // supply
  Vdrive (out 0) vsource type=pwl wave=[0 0 1n 1]
ends cell
X1 (out) cell
Rload (out 0) resistor r=1k
tone hb fund=1M harms=3
",
    );
    let compat = b.run("compat deck.scs --json --analysis hb");
    let exec = b.run("hb --netlist deck.scs --probe v(out)");
    let report = String::from_utf8(compat.stdout).unwrap();
    let err = String::from_utf8(exec.stderr).unwrap();
    assert!(!compat.status.success() && !exec.status.success());
    assert!(
        report.contains(r#"deck.scs","line":6,"card":"Vdrive"#),
        "{report}"
    );
    for message in [&report, &err] {
        assert!(
            message.contains("deck.scs:6: PWL_NONPERIODIC element=x1.vdrive")
                && !message.contains("<translated-spectre>"),
            "{message}"
        );
    }
}

#[test]
fn mismatch_nport_refusal_identifies_element() {
    let b = Bench::new();
    b.write(
        "deck.sp",
        &deck(PORT).replace("R1 x out 10", "R1 x out {agauss(10,0.1,1)}"),
    );
    for mode in ["dc", "ac", "tran"] {
        let threshold = if mode == "tran" {
            "--threshold 0.5"
        } else {
            ""
        };
        let exec = b.run(&format!(
            "mismatch {mode} --netlist deck.sp --probe v(out) {threshold}"
        ));
        let err = String::from_utf8(exec.stderr).unwrap();
        assert!(
            !exec.status.success() && err.contains("deck.sp:5: NPORT_UNSUPPORTED element=yload"),
            "{mode} {err}"
        );
        let compat = b.run(&format!("compat deck.sp --analysis {mode}match --json"));
        let report = String::from_utf8(compat.stdout).unwrap();
        assert!(
            !compat.status.success()
                && report.contains("deck.sp:5: NPORT_UNSUPPORTED element=yload"),
            "{report}"
        );
    }
}

#[test]
fn parallel_inductors_all_analyses() {
    let b = Bench::new();
    let base=deck("WINDINGS").replace("Vprobe in x 0\nR1 x out 10","R1 in out 10\nRp p 0 1k\nRn n 0 1k\nVprobe p n 0\nGforward p 0 out 0 1m\nGfeedback out 0 n 0 1m");
    for k in [0., 0.5] {
        let mutual = if k == 0. { "" } else { "\nK1 L1 L2 0.5" };
        let parallel = base.replace("WINDINGS", &format!("L1 out 0 1u\nL2 out 0 2u{mutual}"));
        let m = k * 2_f64.sqrt();
        let leq = (2. - m * m) / (3. - 2. * m);
        let reference = base.replace("WINDINGS", &format!("Leq out 0 {leq}u"));
        b.write("deck.sp", &parallel);
        let i1 = numbers(&b.ok("dc --probe i(l1)"))[0];
        let i2 = numbers(&b.ok("dc --probe i(l2)"))[0];
        assert!((i1 + i2 - 0.1).abs() < 1e-13 && (i1 / i2 - (2. - m) / (1. - m)).abs() < 1e-12);
        for cmd in [
            "sim --probe v(out)",
            "ac --probe v(out)",
            "hb --probe v(out)",
            "pss --period 1u --probe v(out)",
            "noise",
            "dc --tf",
            "sens",
            "stb",
        ] {
            let samples = |src: &str| {
                b.write("deck.sp", src);
                let csv = b.ok(cmd);
                if cmd == "sens" {
                    // Same physical resistor derivative, both quadratures.
                    return numbers(&format!(
                        "header\n{}",
                        csv.lines()
                            .filter(|l| l.contains("\"r1\""))
                            .collect::<Vec<_>>()
                            .join("\n")
                    ));
                }
                numbers(&csv)
            };
            let (got, want) = (samples(&parallel), samples(&reference));
            assert!(
                !got.is_empty() && got.len() == want.len(),
                "{cmd}: {got:?} {want:?}"
            );
            let floor = match cmd {
                "noise" => 1e-32,
                _ if cmd.starts_with("sim") => 2e-6,
                _ => 1e-10,
            };
            for (a, e) in got.iter().zip(want) {
                assert!(
                    (a - e).abs() <= floor + 1e-8 * e.abs(),
                    "{cmd} k={k}: {a} vs {e}"
                );
            }
        }
    }
    for (body, code) in [
        (
            "L1 out 0 1u\nL2 out 0 2u\nK1 L1 L2 1",
            "SINGULAR_INDUCTANCE",
        ),
        (
            "L1 out 0 1u\nL2 out 0 2u\nK1 L1 L2 -1",
            "SINGULAR_INDUCTANCE",
        ),
        ("L1 out 0 1u\nVshort out 0 0", "VOLTAGE_INDUCTOR_LOOP"),
    ] {
        b.write("deck.sp", &deck(body));
        let out = b.run("dc --netlist deck.sp --probe i(l1)");
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(code),
            "{out:?}"
        );
    }
}
#[test]
fn repeating_pwl_exact_fourier() {
    let b = Bench::new();
    // Two triangles per period. Odd multiples of the source frequency have
    // peak 4/(pi*h)^2. A separate unit cosine supplies the reference bin.
    b.write("deck.sp","triangle\nI1 0 out PWL(0 0 250n 1 500n 0) R=0\nI2 0 out SIN(0 1 1meg 0 0 90)\nR1 out 0 1\n.hb 1meg 7\n.end\n");
    let csv = b.ok("hb --probe v(out)");
    b.write(
        "deck.sp",
        "triangle\nI1 0 out PWL(0 0 250n 1 500n 0) R=0\nR1 out 0 1\n.hb 1meg 7\n.end\n",
    );
    let pure = b.ok("hb --probe v(out) --format json");
    assert!(pure.contains("null") && !pure.contains("NaN"), "{pure}");
    let a = 4. / std::f64::consts::PI.powi(2);
    for (h, expected) in [0.5, 1., a, 0., 0., 0., a / 9., 0.].into_iter().enumerate() {
        let line = csv.lines().nth(h + 1).unwrap();
        let amp = line.split(',').nth(4).unwrap().parse::<f64>().unwrap();
        assert!((amp - expected).abs() < 1e-13, "{line}");
    }
}

#[test]
fn compat_matrix_equals_execution() {
    let b = Bench::new();
    let modes = [
        ("op", "op"),
        ("dc", "dc --probe v(out)"),
        ("ac", "ac --probe v(out)"),
        ("sp", "sp"),
        ("hbmatch", "mismatch hb --probe v(out)"),
        ("tf", "dc --tf"),
        ("xf", "ac --xf --probe v(out)"),
        ("noise", "noise"),
        ("sens", "sens"),
        ("tran", "sim --probe v(out)"),
        ("stb", "stb"),
        ("pz", "ac --pz"),
        ("trannoise", "sim --noise-fmax 1meg --probe v(out)"),
        ("pstb", "stb --periodic --period 1u"),
        ("noise-sens", "sens --analysis noise"),
        ("stbmatch", "mismatch stb"),
        ("hb", "hb --probe v(out)"),
        ("pss", "pss --period 1u --probe v(out)"),
        (
            "pac",
            "pss --pac --period 1u --frequency 123k --probe v(out)",
        ),
        (
            "pnoise",
            "pss --pnoise --period 1u --frequency 123k --probe v(out)",
        ),
    ];
    let mut misses = Vec::new();
    for (element, name, code) in [
        ("Gfilter out 0 out 0 LAPLACE 1m / 1 1n", "gfilter", ""),
        (
            "Gfilter out 0 out 0 LAPLACE 1m / 1 1n TD=1n",
            "gfilter",
            "LAPLACE_TD_UNSUPPORTED",
        ),
        ("Ebad z 0 out 0 LAPLACE 1 1 / 1", "ebad", "LAPLACE_IMPROPER"),
        (
            "Ebad z 0 out 0 LAPLACE 1 / 1 -1",
            "ebad",
            "LAPLACE_UNSTABLE",
        ),
        (
            "Ebad z 0 LAPLACE {V(out)}={1/(s+1)}",
            "ebad",
            "LAPLACE_PSPICE_UNSUPPORTED",
        ),
        (
            "Gbad out 0 FREQ {v(out)} (0 1 0)",
            "gbad",
            "FREQ_TABLE_UNSUPPORTED",
        ),
        (
            "Ebad z 0 FREQ {v(out)} (0 1 0)",
            "ebad",
            "FREQ_TABLE_UNSUPPORTED",
        ),
        (PORT, "yload", ""),
        ("Iodd out 0 PWL(0 0 300n 1m 600n 0) R=0", "iodd", ""),
        (
            "Lshort out 0 1u\nVshort out 0 0",
            "lshort",
            "VOLTAGE_INDUCTOR_LOOP",
        ),
        (
            "L1 out 0 1u\nL2 out 0 2u\nKbad L1 L2 1",
            "kbad",
            "SINGULAR_INDUCTANCE",
        ),
        (
            "Ebad z 0 out 0 LAPLACE 1 / 0 0 1",
            "ebad",
            "LAPLACE_UNSTABLE",
        ),
        ("Iwave out 0 PWL(0 0 500n 1m 1u 0) R=0", "iwave", ""),
        ("Isingle out 0 PWL(0 0 1u 1m)", "isingle", ""),
        ("Iprefix out 0 PWL(0 0 500n 1m 1u 0) R=500n", "iprefix", ""),
        ("L1 out 0 1u\nL2 out 0 2u", "l1", ""),
    ] {
        b.write("cell.inc", &format!(".subckt load out\n{element}\n.ends\n"));
        let src = deck(".include \"cell.inc\"\nX1 out load");
        for (analysis, cmd) in modes {
            let expected = match (name, analysis) {
                ("yload", "pstb" | "trannoise" | "pz" | "noise-sens" | "stbmatch") => {
                    "NPORT_UNSUPPORTED"
                }
                (
                    "isingle" | "iprefix" | "iodd",
                    "hbmatch" | "hb" | "pac" | "pss" | "pnoise" | "pstb",
                ) => "PWL_NONPERIODIC",
                _ => code,
            };
            let src = if matches!(analysis, "stbmatch" | "hbmatch") {
                src.replace("R1 x out 10", "R1 x out {agauss(10,0.1,1)}")
            } else if analysis == "sp" {
                src.replace(
                    ".end\n",
                    "P1 out 0 port=1 z0=50\n.sp lin 2 1meg 2meg\n.end\n",
                )
            } else {
                src.clone()
            };
            b.write("deck.sp", &src);
            let period = if matches!(analysis, "pss" | "pac" | "pnoise" | "pstb") {
                "--period 1u"
            } else {
                ""
            };
            let compat = b.run(&format!(
                "compat deck.sp --json --analysis {analysis} {period}"
            ));
            let exec = b.run(&format!("{cmd} --netlist deck.sp"));
            let report = String::from_utf8(compat.stdout).unwrap();
            let err = String::from_utf8(exec.stderr).unwrap();
            let pass = expected.is_empty();
            let line = if name == "kbad" { 4 } else { 2 };
            if compat.status.success() != pass
                || exec.status.success() != pass
                || (!pass
                    && (!report.contains(&format!(r#""code":"{expected}","element":"x1.{name}""#))
                        || !report.contains(&format!(r#"cell.inc","line":{line}"#))
                        || !err.contains(&format!("cell.inc:{line}:"))
                        || !err.contains(&format!("{expected} element=x1.{name} "))))
            {
                misses.push(format!(
                    "{element} {analysis}: compat={} exec={} {err} {}",
                    compat.status,
                    exec.status,
                    report
                        .split("\"diagnostic\":")
                        .find(|s| s.contains("element="))
                        .unwrap_or_default()
                ));
            }
        }
        if name == "yload" || name == "isingle" {
            let src = if name == "yload" {
                src.replace(".end\n", ".pz V(out) Vin\n.end\n")
            } else {
                src
            };
            b.write("deck.sp", &src);
            assert!(!b.run("compat deck.sp --json").status.success());
        }
    }
    b.write("deck.sp", &deck("Gtab out 0 TABLE {v(out)} = (0,0) (2,2m)"));
    assert!(b
        .run("compat deck.sp --json --analysis dc")
        .status
        .success());
    assert!((numbers(&b.ok("dc --probe v(out)"))[0] - 1. / 1.01).abs() < 1e-10);
    for (stmt, code) in [
        (
            "I(out) <+ table_model(V(in), \"x\");",
            "TABLE_MODEL_UNSUPPORTED",
        ),
        (
            "I(out) <+ $table_model(V(in), \"x\");",
            "TABLE_MODEL_UNSUPPORTED",
        ),
        (
            "x = white_noise(1); I(out) <+ x; I(in) <+ x;",
            "CORRELATED_NOISE",
        ),
    ] {
        b.write("deck.sp", &deck("Rload out 0 50"));
        b.write("test.va",&format!("module test(in,out);\ninout in,out; electrical in,out; real x;\nanalog begin\n{stmt}\nend\nendmodule\n"));
        for (analysis, cmd) in modes {
            let compat = b.run(&format!(
                "compat deck.sp --json --analysis {analysis} --typed-vams test.va"
            ));
            let report = String::from_utf8_lossy(&compat.stdout);
            assert!(
                !compat.status.success() && report.contains(code) && report.contains("test.va:4:"),
                "{cmd}: {report}"
            );
            let out = b.run(&format!("{cmd} --netlist deck.sp --typed-vams test.va"));
            let msg = format!(
                "{}{}",
                String::from_utf8_lossy(&out.stdout),
                String::from_utf8_lossy(&out.stderr)
            );
            assert!(
                !out.status.success() && msg.contains("test.va:4:") && msg.contains(code),
                "{cmd}: {msg}"
            );
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

#[test]
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
fn signed_install_rejects_substitution() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/m38");
    for file in fs::read_dir(fixtures).unwrap() {
        let f = file.unwrap();
        fs::copy(f.path(), b.0.join(f.file_name())).unwrap();
    }
    let archive = concat!(
        "zams-osdi-bundle-v",
        include_str!("../../../../VERSION"),
        "-linux-x86_64.tar.gz"
    );
    b.write(archive, "fixture");
    b.write(
        "edited",
        &fs::read_to_string(b.0.join("sums"))
            .unwrap()
            .replace("f16d", "a16d"),
    );
    fs::create_dir(b.0.join("dest")).unwrap();
    b.write("dest/current", "untouched");
    b.write("tar", "#!/bin/sh\necho called > \"$MARKER\"\nexit 1\n");
    fs::set_permissions(b.0.join("tar"), fs::Permissions::from_mode(0o755)).unwrap();
    let marker = b.0.join("called");
    let run = |sums: &str, sig: &str, missing: bool| {
        let mut path = b.0.as_os_str().to_owned();
        if !missing {
            path.push(":");
            path.push(std::env::var_os("PATH").unwrap());
        }
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .env("PATH", path)
            .env("MARKER", &marker)
            .args([
                "pdk",
                "install",
                "--from-archive",
                archive,
                "--dest",
                "dest",
                "--sums",
                sums,
                "--sig",
                sig,
            ])
            .output()
            .unwrap();
        assert!(!out.status.success());
        assert_eq!(
            fs::read_to_string(b.0.join("dest/current")).unwrap(),
            "untouched"
        );
        String::from_utf8(out.stderr).unwrap()
    };
    assert!(run("sums", "sums.asc", true).contains("GPGV_MISSING"));
    if Command::new("gpgv").arg("--version").output().is_err() {
        return;
    }
    for (list, sig, expected) in [
        ("sums", "wrong.asc", "gpgv failed"),
        ("edited", "sums.asc", "gpgv failed"),
        ("duplicate", "duplicate.asc", "duplicate"),
        ("old", "old.asc", "missing signed row"),
        ("swapped", "swapped.asc", "missing signed row"),
    ] {
        let err = run(list, sig, false);
        assert!(err.contains(expected) && !marker.exists(), "{list}: {err}");
    }
    // A correctly signed historical release cannot authorize this version.
    let err = run("sums", "sums.asc", false);
    assert!(
        err.contains("missing signed row") && !marker.exists(),
        "{err}"
    );
}

#[test]
fn issue_1530_compat_reports_unsupported_mismatch_and_noise_devices() {
    let b = Bench::new();
    let bsim4 = "M1 x in 0 0 mn w=10u l=1u\n.model mn nmos level=54 vth0=.4 k1=.53 k2=-.0186";
    let line = "T1 x 0 out 0 z0=50 td=1n";
    let delay = "G1 x out in 0 1m td=1n";
    let random_load = |device| deck(device).replace("R1 x out 10", "R1 x out {agauss(10,0.1,1)}");
    for (device, analyses, reason) in [
        (
            "J1 x in 0 jn\n.model jn njf vto=-2 beta=1m",
            "acmatch noise-sens",
            "JFET_UNSUPPORTED element=j1",
        ),
        (
            "Q1 x in 0 qn\n.model qn npn bf=100 tf=10p ptf=20",
            "acmatch noise-sens",
            "BJT_PTF_UNSUPPORTED element=q1",
        ),
        (bsim4, "noise-sens", "BSIM4_UNSUPPORTED element=m1"),
        (
            delay,
            "dcmatch acmatch tranmatch noise-sens",
            "TD_UNSUPPORTED element=g1",
        ),
        (line, "tranmatch", "TLINE_UNSUPPORTED element=t1"),
    ] {
        b.write("deck.sp", &random_load(device));
        for mode in analyses.split_whitespace() {
            let out = b.run(&format!("compat deck.sp --analysis {mode}"));
            let report = String::from_utf8_lossy(&out.stdout);
            assert_eq!(out.status.code(), Some(3), "{out:?}");
            assert!(
                report.contains(&format!("{reason} analysis={mode}")),
                "{report}"
            );
        }
    }
    // Complete paired solves do not use the unsupported adjoint stamps.
    for (input, mode) in [
        (random_load(bsim4), "acmatch"),
        (
            random_load("M1 x in 0 0 mn w=10u l=1u\n.model mn nmos level=1 vto=-2 kp=200u"),
            "acmatch",
        ),
        (
            deck(&format!(
                "{line}\nS1 out 0 in 0 sw\n.model sw sw ron={{agauss(10,0.1,1)}} roff=1meg vt=0.5"
            )),
            "tranmatch",
        ),
    ] {
        b.write("deck.sp", &input);
        let out = b.run(&format!("compat deck.sp --analysis {mode}"));
        assert!(out.status.success(), "{out:?}");
    }
}

#[test]
fn issue_1530_acmatch_checks_jfet_and_excess_phase_only_for_adjoints() {
    let b = Bench::new();
    for (device, refusal, diagnostic) in [
        (
            "J1 vdd out src jn\n.model jn njf vto=-2 beta=1m",
            "JFET_UNSUPPORTED element=j1",
            "JFET small-signal sensitivity",
        ),
        (
            "Q1 vdd out src qn\n.model qn npn bf=100 tf=10p ptf=20",
            "BJT_PTF_UNSUPPORTED element=q1",
            "BJT PTF",
        ),
    ] {
        let input = |driver| {
            format!(
                "follower
VDD vdd 0 3
VG g 0 DC 0.7 AC 1
R1 vdd out {{agauss(10k,100,1)}}
{driver}
{device}
R2 src 0 10k
.ac dec 5 1k 1meg
.end"
            )
        };
        let compat = "compat deck.sp --analysis acmatch";
        let mismatch = "mismatch ac --probe v(src)";
        b.write(
            "deck.sp",
            &input("M1 out g 0 0 mn w=10u l=1u\n.model mn nmos level=54 vth0=.4 k1=.53 k2=-.0186"),
        );
        let check = b.run(compat);
        assert!(check.status.success(), "{check:?}");
        let csv = b.ok(mismatch);
        let rows: Vec<_> = csv.lines().skip(1).collect();
        assert_eq!(rows.len(), 16, "{csv}");
        for row in rows {
            let rms = row.split(',').nth(10).unwrap().parse::<f64>().unwrap();
            assert!(rms.is_finite() && rms > 0., "{row}");
        }
        let noise = b.run("compat deck.sp --analysis noise-sens");
        assert_eq!(noise.status.code(), Some(3), "{noise:?}");
        assert!(
            String::from_utf8_lossy(&noise.stdout).contains(refusal),
            "{noise:?}"
        );

        let alone = input("R3 out g 10k");
        // Even a zero first derivative still takes the nominal device check.
        for deck in [
            alone.clone(),
            alone.replace("agauss(10k,100,1)", "10k+agauss(0,1,1)^2"),
        ] {
            b.write("deck.sp", &deck);
            let check = b.run(compat);
            assert_eq!(check.status.code(), Some(3), "{check:?}");
            assert!(
                String::from_utf8_lossy(&check.stdout).contains(refusal),
                "{check:?}"
            );
            let run = b.run(&format!("{mismatch} --netlist deck.sp"));
            assert!(
                !run.status.success() && String::from_utf8_lossy(&run.stderr).contains(diagnostic),
                "{run:?}"
            );
        }
    }
}

#[test]
fn issue_1530_tranmatch_distinguishes_rf_and_native_lines_with_coupling() {
    let b = Bench::new();
    let load = "V1 a 0 pulse(0 1 1n 0.1n 0.1n 5n 20n)
R1 a b 50
R2 c 0 {agauss(50,0.5,1)}
L1 d 0 1n
L2 e 0 1n
K1 L1 L2 0.4
R3 d 0 1k
R4 e 0 1k
.tran 0.05n 10n
.end";
    let compat = "compat deck.sp --analysis tranmatch";
    let mismatch = "mismatch tran --probe v(c)";
    for line in [
        "T1 b 0 c 0 z0=50 td=1n",
        "O1 b 0 c 0 tx\n.model tx LTRA(R=0 L=250n G=0 C=100p LEN=.2)",
    ] {
        b.write("deck.sp", &format!("coupled\n{line}\n{load}"));
        let check = b.run(compat);
        assert!(check.status.success(), "{check:?}");
        b.ok(mismatch);
    }
    b.write("deck.sp", &format!("simulator lang=spectre\nwire (b c 0 0) mtline len=0.1 l=[250n] c=[100p]\nsimulator lang=spice\n{load}"));
    let check = b.run(compat);
    assert_eq!(check.status.code(), Some(3), "{check:?}");
    assert!(
        String::from_utf8_lossy(&check.stdout).contains("TLINE_UNSUPPORTED element=wire"),
        "{check:?}"
    );
    let run = b.run(&format!("{mismatch} --netlist deck.sp"));
    assert!(
        !run.status.success()
            && String::from_utf8_lossy(&run.stderr)
                .contains("mismatch analysis does not support RF ports or transmission lines"),
        "{run:?}"
    );
}
