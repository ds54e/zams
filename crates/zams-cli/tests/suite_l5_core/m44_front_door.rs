//! Commercial front door contracts at the executable boundary.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../../src/cards/vocabulary.rs"]
mod vocabulary;
use std::{fs, path::PathBuf, process::Command};

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("m44"))
    }
    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap()
    }
    fn run(&self, args: &[&str]) -> (i32, String, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        (
            output.status.code().unwrap(),
            String::from_utf8(output.stdout).unwrap(),
            String::from_utf8(output.stderr).unwrap(),
        )
    }
    fn ok(&self, args: &[&str]) -> String {
        let (status, out, err) = self.run(args);
        assert_eq!(status, 0, "{args:?} {err} {out}");
        out
    }
    fn deck(&self, text: &str) -> String {
        let path = if text.starts_with("simulator") {
            "test.scs"
        } else {
            "test.sp"
        };
        self.write(path, text);
        self.ok(&[path, "--json"])
    }
}

#[test]
fn dotted_spice_titles_do_not_execute_as_cards() {
    let b = Bench::new();
    let circuit = "V1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n.op\n.end";
    for title in [
        ".options rshunt=1k",
        ".options plotwinsize=0",
        ".param gain='2'",
        "  .probe test of a divider",
        ".tran test of a divider",
        ".param test of a divider",
        ".end",
        "R1 b 0 1k",
    ] {
        let deck = format!("{title}\n{circuit}");
        let parsed = zams_solve::parse_spice_str(&deck, None).unwrap();
        assert_eq!(parsed.elements().len(), 3, "{title}");
        assert!(!parsed.parameters.contains_key("gain"), "{title}");
        assert!(!parsed.options.contains_key("rshunt"), "{title}");
        assert_eq!(numbers(rows(&b.deck(&deck))), [1., 0.5, -0.0005], "{title}");
        assert_eq!(b.ok(&["op", "test.sp"]), "v(a),v(b),i(v1)\n1,0.5,-0.0005\n");
        let compat = b.ok(&["compat", "test.sp"]);
        assert!(compat.starts_with("Dialect spice ("), "{title}: {compat}");
    }
    b.write("shunt.inc", ".options rshunt=1k");
    for header in ["title\n.options rshunt=1k", ".INCLUDE shunt.inc"] {
        let deck = format!("{header}\n{circuit}");
        assert!((numbers(rows(&b.deck(&deck)))[1] - 1. / 3.).abs() < 1e-12);
    }
}

#[test]
fn issue_1559_reports_and_cert_protect_deck_inputs() {
    let b = Bench::new();
    b.write(
        "test.sp",
        "external inputs
.include models.json
V1 a 0 dc 1 ac 1 pwl file=stim.csv
R1 a b {rx}
C1 b 0 1n
.tran 100n 10u
.ac dec 1 1k 1meg
.noise v(b) V1 dec 1 1k 1k
.end",
    );
    b.write("models.json", ".param rx=1k\n");
    b.write("stim.csv", "0,0\n1u,1\n10u,1\n");
    let reject = |args: &[&str], file: &str| {
        let path = b.0.join(file);
        let before = fs::read(&path).unwrap();
        let (code, _, err) = b.run(args);
        assert!(
            code != 0 && err.contains("output would overwrite input"),
            "{args:?} {code} {err}"
        );
        assert_eq!(fs::read(path).unwrap(), before, "{args:?}");
    };
    for cmd in ["ac", "op", "dc", "noise", "mc"] {
        let mut args = vec![cmd, "--netlist", "test.sp", "-o", "stim.csv"];
        if cmd != "op" {
            args.extend(["--probe", "v(b)"]);
        }
        if cmd == "mc" {
            args.extend(["--runs", "2"]);
        }
        reject(&args, "stim.csv");
    }
    for cmd in ["op", "sim"] {
        reject(
            &[cmd, "--netlist", "test.sp", "-o", "models.json"],
            "models.json",
        );
    }
    b.write(
        "port.sp",
        "two-port
V1 a 0 pulse(0 1 0 100p 100p 5n 10n)
R1 a b 50
Y1 b 0 c 0 nport file=p.s2p
R2 c 0 50
.tran 100p 10n
.end",
    );
    b.write(
        "p.s2p",
        "# GHz S RI R 50\n0.001 0.3 0 0.7 0 0.7 0 0.3 0\n100 0.3 0 0.7 0 0.7 0 0.3 0\n",
    );
    reject(
        &["cert", "port.sp", "--probe", "c", "--out", "p.s2p"],
        "p.s2p",
    );
    // A JSON diagnostics destination must be protected even on load failure.
    for (deck, file) in [("test.sp", "stim.csv"), ("port.sp", "p.s2p")] {
        let path = format!("{file}.json");
        let text = fs::read_to_string(b.0.join(deck)).unwrap();
        b.write(deck, &text.replace(file, &path));
        b.write(&path, "bad data");
        reject(&["op", deck, "-o", &path], &path);
    }
    for args in [
        ["op", "test.sp", "--bogus", "-o", "models.json"],
        ["op", "--bogus", "test.sp", "-o", "models.json"],
    ] {
        assert_eq!(b.run(&args).0, 2);
        assert_eq!(
            fs::read_to_string(b.0.join("models.json")).unwrap(),
            ".param rx=1k\n"
        );
    }
    b.write(
        "broken.sp",
        "partial load\n.include missing.inc\n.include models.json\n.end",
    );
    reject(&["op", "broken.sp", "-o", "models.json"], "models.json");
}

#[test]
fn spice_titles_and_macros_match_the_equivalent_subcircuit() {
    let b = Bench::new();
    let divider = "divider
V1 a 0 2
R1 a b 1k
X1 b 0 load
.subckt load p n
R1 p n 1k
.ends
.op
.end";
    let expected = numbers(rows(&b.deck(divider)));
    assert_eq!(expected, [2., 1., -0.001]);
    let cells = ".MaCrO load p n\n+ params: val=1k\nR1 p n {val}\n.EoM load $comment";
    b.write("cells.inc", cells);
    for deck in [
        divider.replace("divider", ".title resistive divider"),
        divider
            .replace(".subckt", ".macro")
            .replace(".ends", ".eom"),
        format!("divider\nV1 a 0 2\n.title more text\nR1 a b 1k\nX1 b 0 load\n{cells}\n.op"),
        "simulator lang=spice\nV1 a 0 2\nR1 a b 1k\nX1 b 0 load\n.include cells.inc\n.op".into(),
    ] {
        assert_eq!(numbers(rows(&b.deck(&deck))), expected);
        let path = if deck.starts_with("simulator") {
            "test.scs"
        } else {
            "test.sp"
        };
        assert_eq!(b.ok(&["op", path]), "v(a),v(b),i(v1)\n2,1,-0.001\n");
        b.ok(&["compat", path]);
    }
    b.write(
        "bad.sp",
        "broken\nX1 a 0 load\n.macro load p n\nR1 p n 1k\n.end",
    );
    let (exit, _, err) = b.run(&["op", "bad.sp"]);
    assert_eq!(exit, 3);
    assert!(err.contains("bad.sp:3: unterminated .subckt"), "{err}");
}

#[test]
fn m44_compat_run_verdict_parity_all_vocabulary() {
    use vocabulary::{Dialect, Scope, ROWS};
    let b = Bench::new();
    assert!(vocabulary::table_header("corners paramset {"));
    let mut count = 0;
    let mut errors = vec![];
    for row in ROWS {
        let n = row.name;
        for native in [true, false] {
            let mut card = match row.scope {
                Scope::Statement => n.to_owned(),
                Scope::Named => format!("test {n}"),
                Scope::Option if row.disposition == vocabulary::Disposition::BareFlag => {
                    format!(".option {n}")
                }
                Scope::Option if row.dialect == Dialect::Spectre => format!("cfg options {n}=1"),
                Scope::Option => format!(".option {n}=1"),
                Scope::Master => format!("dut (x 0) {n}"),
                Scope::Card if row.dialect == Dialect::Both && native => format!("test {n}"),
                Scope::Card => match n {
                    "plot" => ".plot dc v(x)".into(),
                    "width" => ".width out=80".into(),
                    "param" | "params" => format!(".{n} y=1"),
                    "save" | "print" | "probe" => format!(".{n} v(x)"),
                    "assert" | "biaschk" => format!(".{n} v(x) 2"),
                    "stb" | "lstb" => format!(".{n} v1 lin 2 1 2"),
                    "ac" => ".ac lin 2 1 2".into(),
                    "dc" => ".dc v1 0 1 1".into(),
                    "tran" => ".tran 1n 2n".into(),
                    "hb" => ".hb 1k 3".into(),
                    "xf" => ".xf v(x) lin 2 1 2".into(),
                    _ => format!(".{n}"),
                },
            };
            if row.dialect == Dialect::Spice {
                assert!(vocabulary::spice(n, row.scope) == Some(row.disposition));
            }
            if !native && row.dialect == Dialect::Spectre {
                card = format!("simulator lang=spectre\n{card}\nsimulator lang=spice");
            }
            if native && row.dialect == Dialect::Spice {
                card = format!("simulator lang=spice\n{card}\nsimulator lang=spectre");
            }
            let (path, header, scopes) = if native {
                (
                    "test.scs",
                    "simulator lang=spectre\nV1 (x 0) vsource dc=1\nbias dc",
                    [
                        ("", ""),
                        ("if (0) {", "}"),
                        ("subckt dummy (x)", "ends dummy"),
                    ],
                )
            } else {
                (
                    "test.sp",
                    "* vocabulary\nV1 x 0 1\n.op",
                    [("", ""), (".if 0", ".endif"), (".subckt dummy x", ".ends")],
                )
            };
            for (open, close) in scopes {
                let deck = format!("{header}\n{open}\n{card}\n{close}\n");
                b.write(path, &deck);
                let (status, out, err) = b.run(&["compat", path, "--json"]);
                let (run, _, why) = b.run(&[path, "--json"]);
                if (status == 0) != (run != 3)
                    || !out.contains("\"silent_ignores\":0")
                    || !matches!(run, 0 | 1 | 3 | 4)
                {
                    errors.push(format!(
                        "{n} {native} {open} compat={status} run={run} {err} {why} {out}"
                    ));
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, ROWS.len() * 6);
    assert!(
        errors.is_empty(),
        "{} mismatches\n{}",
        errors.len(),
        errors.join("\n")
    );
}

// These fixtures contain only flat rows of numbers, nulls and simple labels.
fn rows(out: &str) -> &str {
    let rows = out.split_once("\"rows\":[").unwrap().1;
    rows[..=rows.find("]]").or_else(|| rows.find("]\n]")).unwrap()].trim()
}
fn numbers(out: &str) -> Vec<f64> {
    out.split([',', '[', ']', '\n'])
        .filter_map(|s| s.trim().parse().ok())
        .collect()
}
fn bits(out: &str) -> Vec<u64> {
    numbers(out).into_iter().map(f64::to_bits).collect()
}
#[test]
fn m44_scs_embedded_equals_standalone_zero_ulp_1t_20t() {
    let b = Bench::new();
    b.write(
        "tb.scs",
        r#"
simulator lang=spectre
drive (in 0) vsource type=sine dc=1 ampl=0.1 freq=1M mag=1
sense (in p) iprobe
R1 (p out) resistor r=1k
R2 (out 0) resistor r=2k
C1 (out 0) capacitor c=1n
save out
bias dc dev=drive param=dc start=0 stop=1 step=0.5
small ac start=1k stop=2k lin=2
loop stb probe=sense start=1k stop=2k lin=2
deviceNoise (out 0) noise start=1k stop=2k lin=2 iprobe=drive
carrier hb fund=1M harms=3
pn (out 0) pnoise start=1k stop=2k lin=2
px (out 0) hbxf start=1k stop=2k lin=2
transfer (out 0) xf start=1k stop=2k lin=2
"#
        .trim(),
    );
    let commands: [(&str, &[&str]); 8] = [
        ("dc", &["dc"]),
        ("ac", &["ac"]),
        ("stb", &["stb"]),
        ("noise", &["noise"]),
        ("hb", &["hb", "--spectrum", "--probe", "v(out)"]),
        ("pnoise", &["hb", "--pnoise"]),
        ("hbxf", &["hb", "--pxf"]),
        ("xf", &["ac", "--xf"]),
    ];
    let mut reference = vec![];
    for n in ["1", "2", "4", "8", "16", "20"] {
        b.ok(&["tb.scs", "-o", "all.json", "--threads", n]);
        let out = fs::read_to_string(b.0.join("all.json")).unwrap();
        assert!(out.contains("\"orbit_solves\":2"), "{out}");
        let runs = out.split("\"analysis\":\"").skip(1).collect::<Vec<_>>();
        assert_eq!(runs.len(), commands.len());
        for (index, (name, args)) in commands.iter().enumerate() {
            let run = runs[index];
            assert_eq!(run.split('"').next().unwrap(), *name);
            b.ok(&[
                *args,
                &[
                    "--netlist",
                    "tb.scs",
                    "-o",
                    "standalone.json",
                    "--threads",
                    n,
                ],
            ]
            .concat());
            let standalone = fs::read_to_string(b.0.join("standalone.json")).unwrap();
            let actual = bits(rows(run));
            assert!(!actual.is_empty());
            assert_eq!(actual, bits(rows(&standalone)), "{name} threads={n}");
            assert_eq!(
                rows(run).replace('\n', ""),
                rows(&standalone).replace('\n', "")
            );
            if n == "1" {
                reference.push(actual)
            } else {
                assert_eq!(actual, reference[index])
            }
        }
    }
}

#[test]
fn issue_1595_data_continues_headers_and_incomplete_rows() {
    let b = Bench::new();
    let run = |table: &str| {
        b.write(
            "test.sp",
            &format!("table\nV1 x 0 {{bias}}\nR1 x 0 {{load}}\n.data d {table}\n.enddata\n.dc data=d\n.end"),
        );
        b.ok(&["dc", "test.sp", "--probe", "i(v1)"])
    };
    let expected = run("bias load\n1 2k\n3 4k");
    for table in [
        "bias\n+ load\n1 2k\n3 4k",
        "bias load\n1\n+ 2k\n3\n+ 4k",
        "bias load\n+ 1 2k\n+ 3 4k",
        "\n+ bias\n+ load\n+ 1\n+ 2k\n+ 3 4k",
    ] {
        assert_eq!(run(table), expected, "{table}");
    }
}

#[test]
fn compat_validates_single_analysis_hspice_sweeps_without_solving() {
    let b = Bench::new();
    let data = include_str!("../../../../tests/fixtures/issues/0875/data.sp");
    let monte = include_str!("../../../../tests/fixtures/issues/0875/monte.sp");
    let opt = include_str!("../../../../tests/fixtures/issues/0875/opt.sp");
    let scripted = data.replace(".end\n", ".control\nrun\nlet y=v(b)*2\n.endc\n.end\n");
    for deck in [
        data,
        &data.replace(".dc data=tab", ".op"),
        &data.replace("data=tab", "data=tab sweep monte=2"),
        &scripted,
        monte,
        &monte.replace("monte=3", "MONTE = 3"),
        opt,
    ] {
        b.write("test.sp", deck);
        let report = b.ok(&["compat", "test.sp", "--json"]);
        assert!(report.contains(r#""unsupported_count":0"#), "{report}");
        assert!(report.contains(r#""runs":[]"#), "{report}");
    }
    for bad in [
        data.replace("3k\n", "bad\n"),
        data.replace("data=tab", "data=missing"),
        scripted.replace("v(b)", "v(missing)"),
        monte.replace("monte=3", "monte=0"),
        opt.replace("opt1(1,0,2)", "opt1(1,2,0)"),
    ] {
        b.write("test.sp", &bad);
        let (code, out, err) = b.run(&["compat", "test.sp"]);
        assert_eq!(code, 3, "{bad} {out} {err}");
        assert!(out.contains("unsupported"), "{out}");
    }
}

#[test]
fn issue_1592_monte_sweep_accepts_tabs_between_fields() {
    let b = Bench::new();
    for analysis in [".dc V1 0 1 1", ".ac lin 2 1k 2k", ".tran 1n 3n", ".dc"] {
        let deck = format!(
            "monte\n.param r=agauss(1k,100,3)\nV1 x 0 1 ac 1\nR1 x 0 {{r}}\n{analysis} sweep monte=3\n.end"
        );
        let expected = b.deck(&deck);
        assert_eq!(expected.matches("\"analysis\":").count(), 3);
        assert_eq!(b.deck(&deck.replace(" sweep", "\tSwEeP")), expected);
    }
}

#[test]
fn m44_shared_state_never_crosses_alter_data_monte() {
    let b = Bench::new();
    let base="* sweep\n.param x=1 y=0 random=agauss(1,0.1,1)\nV1 out 0 {x+random}\nR1 out 0 1k\n.save v(out)";
    let out = b.deck(&format!(
        "{base}\n.data tab x\n1\n2\n.enddata\n.dc data=tab sweep monte=3\n.alter\n.param y=2\n.end"
    ));
    let runs = out.split("\"analysis\":").skip(1).collect::<Vec<_>>();
    assert_eq!(runs.len(), 12);
    for alter in 0..2 {
        for x in 1..=2 {
            let single = base
                .replace("x=1", &format!("x={x}"))
                .replace("y=0", &format!("y={}", alter * 2));
            let isolated = b.deck(&format!("{single}\n.dc sweep monte=3"));
            let points = isolated.split("\"analysis\":").skip(1).collect::<Vec<_>>();
            b.write("mc.sp", &format!("{single}\n.op"));
            let mc = b.ok(&[
                "mc",
                "--netlist",
                "mc.sp",
                "--runs",
                "3",
                "--probe",
                "v(out)",
                "--json",
            ]);
            let expected = bits(rows(&mc));
            for i in 0..3 {
                let run = runs[(alter * 2 + x - 1) * 3 + i];
                for (key, value) in [("monte", i), ("alter", alter), ("x", x)] {
                    assert!(run.contains(&format!("\"{key}\":{value}")), "{run}");
                }
                assert_eq!(bits(rows(run)), bits(rows(points[i])));
                assert_eq!(bits(rows(run)), [expected[2 * i + 1]]);
            }
        }
    }
}
#[test]
fn m44_scale_parhier_relay_have_no_silent_semantics() {
    let b = Bench::new();
    let scaled = "simulator lang=spectre
sim options scale=0.5
model n mos1 type=n vth=0.4 kp=100u tox=2n
Vd (d 0) vsource dc=1 mag=1
Vg (g 0) vsource dc=1 mag=1
M (d g 0 0) n w=10u l=1u
save Vg:p
small ac start=1M stop=2M lin=2";
    let manual = scaled
        .replace("scale=0.5", "scale=1")
        .replace("10u l=1u", "5u l=0.5u");
    let a = bits(rows(&b.deck(scaled)));
    assert_eq!(a, bits(rows(&b.deck(&manual))));
    assert_ne!(
        a,
        bits(rows(&b.deck(&scaled.replace("scale=0.5", "scale=1"))))
    );
    for (mode, expected) in [("local", 2.), ("global", 1.), ("", 2.)] {
        let option = if mode.is_empty() {
            String::new()
        } else {
            format!(".option parhier={mode}")
        };
        let out = b.deck(&format!(
            "* hierarchy
{option}
.param x=1
.subckt foo x1 params: x=2
Vx x1 0 {{x}}
.ends
X1 out foo
.op"
        ));
        assert_eq!(numbers(rows(&out))[0], expected);
        assert_eq!(out.contains("collides"), mode.is_empty());
    }
    let out = b.deck(
        "simulator lang=spectre
V1 (in 0) vsource dc=1
V2 (ctl 0) vsource dc=0.5
S1 (in out ctl 0) relay vt1=0 vt2=1 ropen=1k rclosed=100
R1 (out 0) resistor r=100
B1 (b 0) bsource v=2*v(out)
save out b
bias dc",
    );
    let v = numbers(rows(&out));
    assert!((v[0] - 0.0055 / 0.0155).abs() < 1e-14);
    assert_eq!(v[1], 2. * v[0]);
}
#[test]
fn m44_bisection_and_assert_fail_closed() {
    let b = Bench::new();
    let search = "* bisection
.param x=opt1(1,0,2)
.model search opt method=bisection relin=1e-4 relout=1e-4 itropt=30
V1 x 0 {x}
R1 x 0 1k
.tran 1n 3n sweep optimize=opt1 results=y model=search
.meas tran y find v(x) at=2n goal=0.8";
    let success = b.deck(search);
    assert!(success.contains("\"results\":{\"x\":0.7999"), "{success}");
    b.write(
        "checks.sp",
        "* checks\nV1 x 0 1\n.tran 1n 3n\n.assert v(x) max=2\n.biaschk v(x) max=0.5",
    );
    b.ok(&["compat", "checks.sp"]);
    let (status, _, err) = b.run(&["checks.sp"]);
    assert_eq!(status, 1);
    assert!(err.contains("checks.sp:5:"), "{err}");
    b.deck("* inactive\nV1 x 0 1\n.if 0\n.assert v(x) max=0.5\n.endif\n.op");
    b.write(
        "compare.vec",
        "radix 1 1\nio i o\nvname x y\ntunit ns\n0 0 0",
    );
    for bad in [
        search.replace("goal=0.8", "goal=3"),
        search.replace("find v(x) at=2n", "param='0/0'"),
        search.replace("itropt=30", "itropt=1"),
        "* check\nV1 x 0 1\n.assert v(x) max=2\n.op".into(),
        "* check\nV1 x 0 1\n.biaschk v(x) max=0.5\n.tran 1n 3n".into(),
        "* check\n.vec 'compare.vec'\n.tran 1n 3n".into(),
        "* check\nV1 x 0 1\n.print dc lx999(m1)\n.op".into(),
    ] {
        b.write("test.sp", &bad);
        let (code, out, err) = b.run(&["test.sp", "--json"]);
        assert!(
            code != 0 && !out.contains("\"results\"") && err.contains("test.sp:"),
            "{bad} {code} {err} {out}"
        );
        if bad.starts_with("* bisection") {
            assert!(err.contains("[0, 2]"), "{err}")
        }
    }
}

#[test]
fn issue_1531_bisection_publishes_only_the_selected_assertions() {
    let b = Bench::new();
    for (goal, limit, code) in [(0.8, 1.2, 0), (0., 1.2, 0), (0.8, 0.7, 1)] {
        b.write(
            "test.sp",
            &format!(
                "trim
.param x=opt1(1,0,2)
.model search opt method=bisection
V1 x 0 {{x}}
R1 x 0 1k
.tran 1n 3n sweep optimize=opt1 results=y model=search
.meas tran y find v(x) at=2n goal={goal}
.assert v(x) max={limit}
.biaschk v(x) max=1.2"
            ),
        );
        let (exit, json, err) = b.run(&["test.sp", "--json"]);
        assert_eq!(exit, code, "{err} {json}");
        assert_eq!(json.matches(r#""kind":"assert""#).count(), 2, "{json}");
        assert_eq!(err.contains(".assert violated"), code == 1, "{err}");
    }
}

#[test]
fn zero_skew_bisection_scales_relout_to_the_initial_bracket() {
    let b = Bench::new();
    let skew = "* trim the second RC delay to match the first
.param x=opt1(1,0.2,3)
.model search opt method=bisection
V1 a 0 PWL(0 0 1n 1)
R1 a b 1k
C1 b 0 1p
R2 a c 1k
C2 c 0 {x*1p}
.tran 10p 8n sweep optimize=opt1 results=sk model=search
.meas tran sk TRIG v(b) VAL=0.5 RISE=1 TARG v(c) VAL=0.5 RISE=1 goal=0
.end";
    let solve = |options: &str| {
        let out = b.deck(&skew.replace("bisection", &format!("bisection {options}")));
        let metric = |name| -> f64 {
            out.split_once(&format!(r#""name":"{name}","value":"#))
                .unwrap()
                .1
                .split(',')
                .next()
                .unwrap()
                .parse()
                .unwrap()
        };
        (metric("x"), metric("sk"))
    };
    let (x, residual) = solve("");
    assert!((x - 1.).abs() < 0.003 && residual.abs() < 2e-12);
    let (_, tighter) = solve("relout=1e-6");
    assert!(tighter.abs() < 2e-15 && tighter.abs() < residual.abs());
    b.write("exact.sp", &skew.replace("bisection", "bisection relout=0"));
    let (code, _, err) = b.run(&["exact.sp"]);
    assert_eq!(code, 4);
    assert!(err.contains("itropt exhausted"), "{err}");
}

#[test]
fn m44_periodic_readouts_and_limits() {
    let b = Bench::new();
    let driven = "simulator lang=spectre
drive (in 0) vsource type=sine dc=1 ampl=0.1 freq=1M mag=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=2k
save out
carrier pss fund=1M harms=3
pn (out 0) pnoise start=1k stop=2k lin=2
pn2 (out 0) pnoise start=1k stop=2k lin=2
px (out 0) hbxf start=1k stop=2k lin=2";
    let out = b.deck(driven);
    assert!(out.contains("\"method\":\"hb\""));
    assert!(out.contains("\"orbit_solves\":2"));
    let readings = out
        .split("\"analysis\":\"pnoise\"")
        .skip(1)
        .map(rows)
        .collect::<Vec<_>>();
    assert_eq!(readings.len(), 2);
    assert_eq!(readings[0], readings[1]);
    for n in ["0", "257"] {
        assert_ne!(b.run(&["test.scs", "--threads", n]).0, 0);
    }
    b.ok(&["test.scs", "-o", "out.json"]);
    let full = fs::read_to_string(b.0.join("out.json")).unwrap();
    assert!(out.contains("\"truncated\":true"));
    assert!(!full.contains("\"truncated\":true"));
    for (preview, complete) in out.split("\"rows\":").zip(full.split("\"rows\":")) {
        if let Some((head, _)) = preview.split_once("]],") {
            assert!(complete.starts_with(head));
        } else {
            assert_eq!(preview, complete)
        }
    }
    let separate = b.deck(&driven.replace("pn2 (out", "pn2 (in"));
    assert!(separate.contains("\"orbit_solves\":3"), "{separate}");
    for bad in ["", "harms=0", "harms=32"] {
        b.write("test.scs", &driven.replace("harms=3", bad));
        assert_eq!(b.run(&["test.scs"]).0, 3);
        assert_ne!(b.run(&["compat", "test.scs"]).0, 0);
    }
}

#[test]
fn m44_input_patterns_options_and_device_outputs() {
    let b = Bench::new();
    b.write(
        "input.vec",
        "radix 1\nio i\nvname x\ntunit ns\n0 0\n1 1\n2 0",
    );
    for source in [".vec 'input.vec'", "V1 x 0 PAT (1 0 0 1p 1p 1n b010)"] {
        let out = b.deck(&format!(
            "* inputs\n{source}\n.tran 10p 3n\n.meas tran v find v(x) at=1.5n"
        ));
        assert!(out.contains("\"v\":1e0"), "{out}");
    }
    let prbs="simulator lang=spectre\nV (out 0) vsource type=prbs period=1n nbits=10\ntran1 tran stop=10n";
    b.deck(prbs);
    b.write("test.scs", &prbs.replace("nbits=10", "order=31"));
    assert_eq!(b.run(&["test.scs"]).0, 3);
    let opts = "simulator lang=spectre
sim options save=all currents=all rforce=1 pivrel=0.01
V (out 0) vsource dc=1
R (out 0) resistor r=1k
save * V:1
bias dc";
    let out = b.deck(opts);
    assert!(out.contains("rforce") && out.contains("pivrel"), "{out}");
    b.write("test.scs", &opts.replace("pivrel=0.01", "pivrel=0"));
    assert_eq!(b.run(&["test.scs"]).0, 3);
    let out = b.deck(
        "* mos
.model nm nmos level=1 kp=100u vto=0.4
Vd d 0 1
Vg g 0 1
M1 d g 0 0 nm w=10u l=1u
.op
.print dc lx7(m1) lv9(m1)",
    );
    assert_eq!(numbers(rows(&out)), [0.0006, 0.4]);
    let out = b.deck(
        "* diff
V1 in out 0
R1 in 0 1k
R2 out 0 1k
V2 a b 0
R3 a 0 1k
R4 b 0 1k
.lstb v1 v2 mode=differential lin 1 1 1",
    );
    assert!(out.contains("dm_to_cm_v_per_v"));
}

#[test]
fn issue_1593_compat_follows_guarded_model_includes_at_top_level() {
    let b = Bench::new();
    b.write("models.inc", ".model qq npn(is=1e-15)");
    b.write("models.lib", ".lib tt\n.include models.inc\n.endl tt");
    for include in [".include models.inc", ".lib models.lib tt"] {
        let deck = format!(
            "corner\n.param f=1\nV1 a 0 1\nR1 a b 1k\n.if (f==1)\n{include}\n.endif\nQ1 b a 0 qq\n.op\n.end"
        );
        b.write("test.sp", &deck);
        b.ok(&["compat", "test.sp"]);
        b.write("test.sp", &deck.replace("f=1", "f=0"));
        let (code, out, _) = b.run(&["compat", "test.sp"]);
        assert_eq!(code, 3, "{out}");
        assert!(out.contains("unknown model qq"), "{out}");
    }
}

#[test]
fn m44_parhier_follows_selected_options_and_includes_in_both_readers() {
    let b = Bench::new();
    b.write("active.inc", ".options parhier = GLOBAL\n");
    b.write("invalid.inc", ".option parhier=bogus\n");
    let cell = ".param x=1
.subckt foo p params: x=2
Vx p 0 {x}
.ends
X1 out foo";
    for (path, header) in [
        ("test.sp", "* hierarchy"),
        (
            "test.scs",
            "simulator lang=spectre\nR (out 0) resistor r=1k\nsimulator lang=spice",
        ),
    ] {
        for (setting, expected, warning) in [
            ("", 2., true),
            (".option parhier=local", 2., false),
            (".option reltol=1e-4 parhier=global", 1., false),
            (".if 0\n.option parhier=global\n.endif", 2., true),
            (
                ".if 1\n.option parhier=global\n.else\n.option parhier=local\n.endif",
                1.,
                false,
            ),
            (
                ".if 0\n.option parhier=bogus\n.else\n.option parhier=local\n.endif",
                2.,
                false,
            ),
            (
                ".if 1\n.include active.inc\n.else\n.include invalid.inc\n.endif",
                1.,
                false,
            ),
        ] {
            let text = format!("{header}\n{cell}\n{setting}\n.op");
            let out = b.deck(&text);
            assert_eq!(numbers(rows(&out))[0], expected, "{text}\n{out}");
            assert_eq!(out.contains("collides"), warning, "{text}\n{out}");
        }
        for setting in [
            ".option parhier=bogus",
            ".if 1\n.include invalid.inc\n.endif",
        ] {
            b.write(path, &format!("{header}\n{cell}\n{setting}\n.op"));
            let (code, _, err) = b.run(&[path]);
            assert_eq!(code, 3, "{err}");
            assert!(err.contains("parhier"), "{err}");
            assert_eq!(b.run(&["compat", path]).0, 3);
        }
    }
}

#[test]
fn m44_parhier_is_local_to_each_alter_and_inherits_intermediate_values() {
    let b = Bench::new();
    let deck = "* nested
.subckt leaf p x=2
V1 p 0 {x}
.ends
.subckt mid p x=5
Xleaf p leaf
.ends
Xmid out mid
.op";
    let out = b.deck(&format!(
        "{deck}\n.alter global\n.option parhier=global\n.alter local\n.option parhier=local"
    ));
    let first = |s: &str| numbers(rows(s))[0];
    assert_eq!(
        out.split("\"analysis\":")
            .skip(1)
            .map(first)
            .collect::<Vec<_>>(),
        [2., 5., 2.]
    );
    let root = format!("{deck}\n.param x=7\n.option parhier=global");
    assert_eq!(first(&b.deck(&root)), 7.);
}

#[test]
fn issue_1491_statistics_can_close_multiple_scopes_on_one_line() {
    let b = Bench::new();
    for process in [
        "process {\n  vary r dist=gauss std=10\n} }",
        "process { vary r dist=gauss std=10 } }",
    ] {
        let body = format!(
            "statistics {{\n{process}
V1 (a 0) vsource dc=1 mag=1
R1 (a b) resistor r=r
C1 (b 0) capacitor c=1n
R2 (b 0) resistor r=1k"
        );
        let head = "simulator lang=spectre\nparameters r=1k";
        let ac = "ac1 ac start=1 stop=1M dec=2";
        let tran = "t1 tran stop=1u step=0.1u";
        let dc = "d1 dc dev=V1 start=0 stop=2 step=1";
        for (cards, expected) in [
            (
                format!("{ac}\n{body}\n{tran}"),
                "ac  13 points\ntran  11 points",
            ),
            (
                format!("{body}\n{tran}\n{ac}"),
                "tran  11 points\nac  13 points",
            ),
            (format!("{body}\n{dc}"), "dc  3 points"),
        ] {
            b.write("test.scs", &format!("{head}\n{cards}"));
            assert_eq!(b.ok(&["test.scs"]).trim(), expected, "{cards}");
        }
    }
}

#[test]
fn mixed_analyses_apply_assertions_to_the_transient_in_either_order() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/0900/assert.sp");
    for (other, card) in [
        ("op", ".op"),
        ("ac", ".ac lin 2 10 100"),
        ("dc", ".dc V1 0 1 1"),
        ("noise", ".noise v(b) V1 lin 2 10 100"),
    ] {
        for (limit, expected, other_first) in [
            (".assert v(b) max=2", 0, true),
            (".assert v(b) max=0.5", 1, true),
            (".biaschk v(b) max=2", 0, false),
            (".biaschk v(b) max=0.5", 1, false),
        ] {
            let (analyses, order) = if other_first {
                (format!("{card}\n.tran 0.1n 40n"), [other, "tran"])
            } else {
                (format!(".tran 0.1n 40n\n{card}"), ["tran", other])
            };
            let input = deck
                .replace(".op\n.tran 0.1n 40n", &analyses)
                .replace(".assert v(b) max=2", limit);
            b.write("mixed.sp", &input);
            b.ok(&["compat", "mixed.sp"]);
            let (code, out, err) = b.run(&["mixed.sp"]);
            assert_eq!(code, expected, "{input} {out} {err}");
            let runs: Vec<_> = out
                .lines()
                .filter_map(|line| line.split_once("  "))
                .filter_map(|(name, _)| (!name.is_empty()).then_some(name))
                .collect();
            assert_eq!(runs, order, "{out}");
            assert_eq!(out.matches("SOA ").count(), 1, "{out}");
            assert!(
                out.contains(&format!("\"violated\":{}", expected == 1)),
                "{out}"
            );
        }
    }
    b.write(
        "mixed.scs",
        include_str!("../../../../tests/fixtures/issues/0900/mixed.scs"),
    );
    b.ok(&["compat", "mixed.scs"]);
    assert!(b.ok(&["mixed.scs"]).contains("\"violated\":false"));

    b.write(
        "missing.sp",
        &deck.replace(".tran 0.1n 40n", ".ac lin 2 10 100"),
    );
    for args in [&["missing.sp"][..], &["compat", "missing.sp"]] {
        let (code, out, err) = b.run(args);
        assert_eq!(code, 3, "{out} {err}");
        assert!(format!("{out}{err}").contains("requires .tran"));
    }
}

#[test]
fn m44_assertions_require_tran_in_standalone_op_and_dc() {
    let b = Bench::new();
    for check in [".biaschk", ".assert"] {
        for command in ["op", "dc"] {
            let card = if command == "op" {
                ".op"
            } else {
                ".dc V1 0 1 1"
            };
            let base = format!("* check\nV1 x 0 1\n{card}");
            b.write("check.sp", &format!("{base}\n{check} v(x) max=0.5"));
            let mut args = vec![command, "--netlist", "check.sp"];
            if command == "dc" {
                args.extend(["--probe", "v(x)"]);
            }
            let (code, _, err) = b.run(&args);
            assert_ne!(code, 0);
            assert!(
                err.contains("check.sp:4:") && err.contains("requires .tran"),
                "{err}"
            );
            b.write(
                "check.sp",
                &format!("{base}\n.if 0\n{check} v(x) max=0.5\n.endif"),
            );
            b.ok(&args);
            b.write("active.inc", &format!("{check} v(x) max=0.5\n"));
            b.write(
                "check.sp",
                &format!("{base}\n.if 1\n.include active.inc\n.endif"),
            );
            let (code, _, err) = b.run(&args);
            assert_ne!(code, 0);
            assert!(
                err.contains("active.inc:1:") && err.contains("requires .tran"),
                "{err}"
            );
            b.write(
                "check.sp",
                &format!("{base}\n{check} v(x) max=0.5\n.tran 1n 3n"),
            );
            let (code, _, err) = b.run(&args);
            assert_ne!(code, 0);
            assert!(err.contains("violated"), "{err}");
        }
    }
}

#[test]
fn issue_1635_compat_checks_results_against_the_analysis_and_circuit() {
    let b = Bench::new();
    let divider = "V1 in 0 1\nR1 in out 1k\nR2 out 0 1k";
    let ports = "V1 in 0 portnum 1\nV2 out 0 portnum 2\nR1 in out 50";
    for (circuit, analysis, result, missing) in [
        (ports, "sp dec 1 1meg 10meg", "db(s_2_1)", "s_3_1"),
        (divider, "tf v(out) v1", "gain+rin+rout", "gain2"),
        (divider, "sens v(out)", "r1+r2", "r3"),
        (divider, "dc r2 1k 3k 1k", "res-sweep", "gain"),
        (divider, "dc v1 0 1 1", "v-sweep", "res-sweep"),
        (ports, "op", "v(out)", "s_1_1"),
        (divider, "op", "v(out)", "r1"),
    ] {
        let write = |expr: &str| {
            b.write(
                "test.sp",
                &format!(
                    "results\n{circuit}\n.control\n{analysis}\nlet g={expr}\nprint g\n.endc\n.end"
                ),
            );
        };
        write(result);
        b.ok(&["compat", "test.sp"]);
        b.ok(&["test.sp"]);
        write(missing);
        let (code, report, _) = b.run(&["compat", "test.sp"]);
        assert_eq!(code, 3, "{analysis}: {report}");
        assert!(
            report.contains(&format!("unknown vector {missing}")),
            "{report}"
        );
    }
}

#[test]
fn compat_checks_control_functions_alter_values_and_measurements() {
    let b = Bench::new();
    let write = |program: &str| {
        b.write(
            "test.sp",
            &format!("control\nVg g 0 0.5\nRg g 0 1k\n.control\n{program}\n.endc\n.end"),
        );
    };
    for (line, reason) in [
        ("let x=integ(v(g))", "unknown function integ"),
        ("let y=vecmax(v(g))", "unknown function vecmax"),
        ("let y=max(0,unknown(v(g),1))", "unknown function unknown"),
        ("alter vg dc 0.9", "unknown vector dc"),
        (
            "alter @vg[pulse] = [ 0 2 1n 0.1n 0.1n 5n 10n ]",
            "expected expression",
        ),
        ("meas tran q max v(otu)", "unknown vector v(otu)"),
        (
            "meas tran q find v(g) when v(otu)=0",
            "unknown vector v(otu)",
        ),
        ("measure tran q maximum v(g)", "unsupported .meas"),
    ] {
        write(&format!("tran 10p 5n\n{line}"));
        let (code, report, err) = b.run(&["compat", "test.sp"]);
        assert_eq!(code, 3, "{line}: {report} {err}");
        assert!(
            report.contains("test.sp:6:") && report.contains(reason),
            "{report}"
        );
    }
    write(
        "alter vg dc=0.9\ntran 10p 5n\nlet y=maximum(v(g))\nmeas tran q max v(g)\n\
           let z=q+y\nmeas tran r max abs(v(g)) from=1n to=2n\nprint z",
    );
    b.ok(&["compat", "test.sp"]);
    let run = |threads: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .env("RAYON_NUM_THREADS", threads)
            .args(["test.sp", "--threads", threads])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        out.stdout
    };
    assert_eq!(run("1"), run("4"));
}

#[test]
fn compat_accepts_control_trigger_and_target_counts_with_delays() {
    let b = Bench::new();
    b.write(
        "test.sp",
        "crossing counts
Vg g 0 PULSE(0 1 1n 0.1n 0.1n 1.9n 4n)
Rg g 0 1k
.control
tran 10p 12n
let half=(min(v(g))+max(v(g)))/2
meas tran width trig v(g) val=half rise=2 td=4n targ v(g) val=half fall=2 td=4n
measure tran span trig v(g) val=half cross=2 td=4n targ v(g) val=half cross=3 td=6n
.endc
.end",
    );
    b.ok(&["compat", "test.sp"]);
    let out = b.ok(&["test.sp"]);
    // The width spans 9.05 to 11.05 ns. The earlier CROSS starts at 7.05 ns.
    assert!(out.contains(".meas width = 2.00000000e-9"), "{out}");
    assert!(out.contains(".meas span = 4.00000000e-9"), "{out}");
}

#[test]
fn issue_1634_compat_validates_repeated_control_analyses_individually() {
    let b = Bench::new();
    for (analysis, reason) in [
        ("noise v(out) v1 dec 1 1k 10k", "multiple .noise"),
        ("tf v(out) v1", "duplicate .tf"),
        ("sens v(out)", "duplicate .sens"),
        ("sp dec 1 1meg 10meg", "multiple SP"),
    ] {
        let circuit = if analysis.starts_with("sp ") {
            "V1 in 0 portnum 1\nV2 out 0 portnum 2\nR1 in out 50"
        } else {
            "V1 in 0 dc 0 ac 1\nR1 in out 1k\nC1 out 0 1n"
        };
        let write = |body: &str| b.write("test.sp", &format!("repeat\n{circuit}\n{body}\n.end"));
        write(&format!(
            ".control\n{analysis}\nalter r1=2k\n{analysis}\n.endc"
        ));
        b.ok(&["compat", "test.sp"]);
        b.ok(&["test.sp"]);
        write(&format!(".{analysis}\n.control\nrun\n{analysis}\n.endc"));
        b.ok(&["compat", "test.sp"]);
        for suffix in ["", "\n.control\nrun\n.endc"] {
            write(&format!(".{analysis}\n.{analysis}{suffix}"));
            let (code, report, _) = b.run(&["compat", "test.sp"]);
            assert_eq!(code, 3, "{analysis}: {report}");
            assert!(report.contains(reason), "{report}");
        }
    }
}

#[test]
fn m44_compat_dry_checks_control_flow_and_required_analyses() {
    let b = Bench::new();
    for bad in [
        ".control\nrun\n.endc",
        ".op\n.pz\n.control\nrun\n.endc",
        ".four 1k v(x)",
        ".meas dc sample find v(x) at=0",
        ".meas tran sample find v(x) at=1n",
        ".biaschk v(x) max=0.5\n.control\nop\n.endc",
        ".control\nif 1\nop\n.endc",
        ".control\nop\nwrdata values.txt v(x) v(missing)\n.endc",
        ".model n nmos(level=1)\nM1 x x 0 0 n w=10u l=1u\n.tran 1n 2n\n.trannoise fmax=1meg\n.control\nrun\n.endc",
        ".control\nop\nlet a = v(missing)\nprint a\n.endc",
        ".control\nmeas tran m find v(x) at=1n\ntran 1n 2n\n.endc",
        ".control\nop\nmeas tran m find v(x) at=1n\n.endc",
        ".control\nforeach r\nop\nend\n.endc",
        ".control\naltermod missing vth=1\nop\n.endc",
        ".control\nalterparam missing=2\nreset\nop\n.endc",
        ".control\nalter v1 = $missing\nop\n.endc",
    ] {
        b.write("bad.sp", &format!("* bad\nV1 x 0 1\n{bad}\n.end"));
        let (code, report, err) = b.run(&["compat", "bad.sp", "--json"]);
        assert_eq!(code, 3, "{bad}\n{report} {err}");
        assert!(report.contains("\"silent_ignores\":0"));
        let (code, _, err) = b.run(&["bad.sp"]);
        assert_eq!(code, 3, "{bad}\n{err}");
    }
    for program in [
        "op\nif 0\ntran 0 0\nend",
        "if 1\nop\nelse\ntran 0 0\nend",
        "foreach bias 1 2\nalter v1=$bias\nop\nend",
        "tran 1n 2n\nmeas tran m find v(x) at=1n",
    ] {
        b.write(
            "ok.sp",
            &format!("* valid\nV1 x 0 1\n.control\n{program}\n.endc"),
        );
        b.ok(&["compat", "ok.sp"]);
        b.ok(&["ok.sp"]);
    }
    b.write(
        "ok.sp",
        "* valid control\nV1 x 0 1\n.op\n.control\nrun\nwrdata values.txt v(x) 2*v(x)\nwrite probe.raw v(x)\n.endc",
    );
    b.ok(&["compat", "ok.sp"]);
    assert!(!b.0.join("probe.raw").exists());
    assert!(!b.0.join("values.txt").exists());
    b.ok(&["ok.sp"]);
    assert!(b.0.join("probe.raw").is_file());
    assert!(b.0.join("values.txt").is_file());
}

#[test]
fn m44_compat_accepts_native_blocks_and_singular_display_flag() {
    let b = Bench::new();
    for deck in [
        "* singular\nV1 x 0 1\n.option savecurrent reltol=1e-4\n.op",
        "simulator lang=spectre\namsd { ie vsup=1.2 }\nV (x 0) vsource dc=1\nbias dc",
        "simulator lang=spectre\nparameters x=1 y=2\nV (out 0) vsource dc=x\ncorners paramset {\nx y\n1 2\n2 3\n}\nsw sweep paramset=corners {\nop1 dc\n}",
    ] {
        let path = if deck.starts_with("simulator") {"test.scs"} else {"test.sp"};
        b.deck(deck);
        let report = b.ok(&["compat",path,"--json"]);
        assert!(report.contains("\"unsupported_count\":0") && report.contains("\"silent_ignores\":0"), "{report}");
    }
}

#[test]
fn m44_declared_cells_shadow_behavioral_primitives_even_before_definition() {
    let b = Bench::new();
    for (master, pins, extra) in [("relay", "a b c d", " 0 0"), ("bsource", "a b", "")] {
        for sub in [
            format!("subckt {master} ({pins})\nR (a b) resistor r=1k\nends {master}"),
            format!("simulator lang=spice\n.subckt {master} {pins}\nR a b 1k\n.ends\nsimulator lang=spectre"),
        ] {
            let out = b.deck(&format!("simulator lang=spectre
V1 (in 0) vsource dc=1
X (in out{extra}) {master}
R1 (out 0) resistor r=1k
{sub}
save out
bias dc"));
            assert_eq!(numbers(rows(&out)), [0.5], "{out}");
            b.ok(&["compat","test.scs"]);
        }
    }
}

#[test]
fn m44_prbs_repeats_through_stop_and_bounds_allocation() {
    let b = Bench::new();
    for (option, period) in [("", 127), ("nbits=10", 10)] {
        b.write(
            "bits.scs",
            &format!(
                "simulator lang=spectre
V (out 0) vsource type=prbs period=1n order=7 {option} rise=100p fall=100p delay=1n
tr tran stop=256n step=0.5n"
            ),
        );
        let csv = b.ok(&["sim", "--netlist", "bits.scs", "--probe", "v(out)"]);
        let samples = csv
            .lines()
            .skip(1)
            .skip(2)
            .step_by(2)
            .map(|s| s.split_once(',').unwrap().1.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(&samples[..8], &[1., 1., 1., 1., 1., 1., 1., 0.]);
        assert_eq!(&samples[period..], &samples[..samples.len() - period]);
    }
    for count in ["0", "18446744073709551615"] {
        b.write("bits.scs",&format!("simulator lang=spectre\nV (out 0) vsource type=prbs period=1n nbits={count}\ntr tran stop=2n"));
        assert_eq!(b.run(&["bits.scs"]).0, 3);
    }
}

#[test]
fn m44_assertions_apply_across_standalone_analyses_and_mc_trials() {
    let b = Bench::new();
    b.write("check.dspf", "*|NET y 0\nRwire y 0 2k\n");
    for (command, card, flags) in [
        ("ac", ".ac lin 2 10 20", &["--probe", "v(x)"][..]),
        ("noise", ".noise v(x) V1 lin 2 10 20", &[]),
        ("sens", ".sens v(x)", &[]),
        (
            "sens",
            ".sens v(x)",
            &["--design", "rr", "--probe", "i(V1)"],
        ),
        ("sens", ".sens v(y)", &["--spef"]),
        ("stb", ".stb Vp lin 2 10 20", &[]),
        ("mc", ".op", &["--runs", "2", "--probe", "v(x)"]),
        (
            "mc",
            ".dc V1 0 1 1",
            &["--analysis", "dc", "--runs", "2", "--probe", "v(x)"],
        ),
        (
            "mc",
            ".ac lin 2 10 20",
            &["--analysis", "ac", "--runs", "2", "--probe", "v(x)"],
        ),
    ] {
        let args = [&[command, "--netlist", "check.sp"][..], flags].concat();
        for check in [".assert", ".biaschk"] {
            let base = format!(
                "* checks
.param rr=1k
V1 x 0 1 ac 1
Vp x y 0
R1 y 0 {{rr}}
V2 peak 0 pulse(0 1 1n 0.1n 0.1n 1n 5n)
{card}
{check}"
            );
            // The pulse is safe at both endpoints and exceeds the limit in between.
            for (limit, reason) in [
                ("v(x) max=2", "requires .tran"),
                ("v(x) max=0.5\n.tran 0.1n 3n", "violated"),
                ("v(peak) max=0.5\n.tran 0.1n 3n", "violated"),
            ] {
                b.write("check.sp", &format!("{base} {limit}"));
                let (code, _, err) = b.run(&args);
                assert_ne!(code, 0, "{args:?} {check} {limit} {err}");
                assert!(
                    err.contains("check.sp:8:") && err.contains(reason),
                    "{args:?} {check} {limit} {err}"
                );
            }
            b.write("check.sp", &format!("{base} v(x) max=2\n.tran 0.1n 3n"));
            b.ok(&args);
        }
    }
}

#[test]
fn m44_nonlinear_dc_saved_and_explicit_probes_match_batch() {
    let b = Bench::new();
    b.write(
        "diodes.scs",
        "simulator lang=spectre
drive (in 0) vsource dc=0.8
sense (in p) iprobe
R1 (p out) resistor r=1k
D1 (out mid) dm
D2 (mid 0) dm
model dm diode is=1e-14 n=1.1 cjo=1p
R2 (out 0) resistor r=2k
C1 (out 0) capacitor c=20p
save out
bias dc dev=drive param=dc start=0 stop=2 step=0.1",
    );
    b.ok(&["diodes.scs", "-o", "full.json"]);
    let batch = fs::read_to_string(b.0.join("full.json")).unwrap();
    let expected = bits(rows(&batch));
    assert_eq!(expected.len(), 42);
    for workers in ["1", "20"] {
        let mut args = vec![
            "dc",
            "--netlist",
            "diodes.scs",
            "--json",
            "--threads",
            workers,
        ];
        args.extend(["-o", "dc.json"]);
        for extra in [&[][..], &["--probe", "v(out)"]] {
            let preview = b.ok(&[&args[..], extra].concat());
            assert_eq!(bits(rows(&preview)), expected[..40]);
            let full = fs::read_to_string(b.0.join("dc.json")).unwrap();
            assert_eq!(bits(rows(&full)), expected);
        }
    }
}

#[test]
fn m44_mc_op_and_ac_check_sampled_bias_instead_of_nominal_bias() {
    let b = Bench::new();
    for (nominal, mean, violated) in [(0, "1", true), (1, "0", false)] {
        b.write(
            "sample.sp",
            &format!(
                "* sampled bias
V1 x 0 {nominal} ac 1
R1 x 0 1k
.ac lin 2 10 20
.tran 1n 3n
.biaschk v(x) max=0.5"
            ),
        );
        let args = [
            "mc",
            "--netlist",
            "sample.sp",
            "--runs",
            "2",
            "--source",
            "V1",
            "--mean",
            mean,
            "--sigma",
            "0",
            "--probe",
            "v(x)",
        ];
        for mode in [&[][..], &["--analysis", "ac"]] {
            let args = [&args[..], mode].concat();
            let (code, out, err) = b.run(&args);
            assert_eq!(code != 0, violated, "{args:?} {out} {err}");
            if violated {
                assert_eq!(err.matches("sample.sp:6:").count(), 2, "{err}");
            }
        }
    }
}

#[test]
fn m44_mc_dc_checks_each_transient_before_setting_the_sweep_start() {
    let b = Bench::new();
    let args = [
        "mc",
        "--netlist",
        "limit.sp",
        "--analysis",
        "dc",
        "--runs",
        "3",
        "--threads",
        "1",
        "--probe",
        "v(x)",
    ];
    for (bias, start, violated) in [(0, 1, false), (1, 0, true)] {
        b.write("limit.sp", &format!("* limit\nV1 x 0 {bias}\nR1 x 0 1k\n.dc V1 {start} 2 1\n.tran 1n 3n\n.biaschk v(x) max=0.5\n"));
        let (code, out, err) = b.run(&args);
        assert_eq!(code != 0, violated, "{out} {err}");
        if violated {
            assert_eq!(err.matches("limit.sp:6:").count(), 3, "{err}");
        }
    }
}

#[test]
fn m44_campaign_checks_transient_limits_before_dc_and_ac() {
    let b = Bench::new();
    for analysis in ["dc", "ac"] {
        for check in [".biaschk", ".assert"] {
            for (case, window, limit, reason) in [
                ("missing", "", 2., "requires .tran"),
                ("bad", ".tran 1n 3n", 0.5, "violated"),
                ("good", ".tran 1n 3n", 2., ""),
            ] {
                b.write("limit.sp", &format!("* limits\nV1 x 0 1 ac 1\nR1 x 0 1k\n.dc V1 0 1 1\n.ac lin 2 10 20\n{check} v(x) max={limit}\n{window}\n"));
                let dir = format!("{analysis}{check}-{case}");
                let (code, _, err) = b.run(&[
                    "study",
                    "mc",
                    "--campaign",
                    &dir,
                    "--netlist",
                    "limit.sp",
                    "--runs",
                    "1",
                    "--seed",
                    "7",
                    "--analysis",
                    analysis,
                    "--probe",
                    "v(x)",
                ]);
                assert_eq!(code == 0, reason.is_empty(), "{dir} {err}");
                if !reason.is_empty() {
                    assert!(
                        err.contains("limit.sp:6:") && err.contains(reason),
                        "{dir} {err}"
                    );
                }
            }
        }
    }
}

#[test]
fn m44_cosim_rejects_unsupported_limits_before_starting_the_backend() {
    let b = Bench::new();
    b.write(
        "dut.sv",
        "module dut(output wire p); assign p = 1; endmodule\n",
    );
    b.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"p","node":"p"}]}},"observe":{"probes":["vdd"]}}"#,
    );
    for check in [".biaschk", ".assert"] {
        b.write(
            "co.sp",
            &format!("* limits\nV1 vdd 0 1\nR1 p 0 1k\n{check} v(vdd) max=0.5\n.tran 1n 3n\n"),
        );
        let (code, _, err) = b.run(&[
            "cosim",
            "co.sp",
            "dut.sv",
            "--connect",
            "pins.json",
            "--top",
            "dut",
            "--no-wave",
            "--probe",
            "v(vdd)",
        ]);
        assert_ne!(code, 0);
        assert!(
            err.contains("co.sp:4:") && err.contains("cosim") && err.contains(check),
            "{err}"
        );
    }
}

#[test]
fn compat_expands_control_analysis_variables_before_checking_measurements() {
    let b = Bench::new();
    for program in [
        "foreach x 5n 10n\ntran 0.1n $x\nmeas tran m max v(b)\nend",
        "let t=5n\ntran 0.1n $&t\nmeas tran m max v(b)",
        "foreach x 5n 10n\nlet t=$x*2\ntran 0.1n $&t\nmeas tran m max v(b)\nend",
    ] {
        b.write(
            "test.sp",
            &format!("control\nV1 b 0 1\n.control\n{program}\nwrite unseen.raw v(b)\n.endc\n.end"),
        );
        let report = b.ok(&["compat", "test.sp"]);
        assert!(report.contains("0 unsupported"), "{report}");
        b.ok(&["compat", "test.sp", "--analysis", "tran"]);
        assert!(!b.0.join("unseen.raw").exists());
    }
    for bad in ["tran 0.1n $missing", "let t=5n\ntran bad $&t"] {
        b.write(
            "test.sp",
            &format!("bad\nV1 b 0 1\n.control\n{bad}\n.endc\n.end"),
        );
        assert_eq!(b.run(&["compat", "test.sp"]).0, 3);
    }
}
