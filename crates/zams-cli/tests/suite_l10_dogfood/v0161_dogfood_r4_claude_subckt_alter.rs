//! Round 4 regressions exercise the published command lines through the binary.
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

struct Deck(PathBuf);
impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Deck {
    fn new(text: &str) -> Self {
        let dir = test_dir::create("dogfood-r4");
        let name = if text.starts_with("simulator") {
            "test.scs"
        } else {
            "test.sp"
        };
        fs::write(dir.join(name), text).unwrap();
        Self(dir)
    }
    fn output(&self, args: &[&str]) -> Output {
        let file = if self.0.join("test.scs").exists() {
            "test.scs"
        } else {
            "test.sp"
        };
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .arg(file)
            .output()
            .unwrap()
    }
    fn run(&self, args: &[&str]) -> (String, String) {
        let out = self.output(args);
        let log = String::from_utf8(out.stderr).unwrap();
        let data = String::from_utf8(out.stdout).unwrap();
        assert!(out.status.success(), "{args:?}\n{log}\n{data}");
        if args.contains(&"-r") {
            assert!(fs::metadata(self.0.join("out.raw")).unwrap().len() > 100);
        }
        (data, log)
    }
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-5, "{a} != {b}");
}
fn column(csv: &str, name: &str, expected: &[f64]) {
    let mut lines = csv.lines();
    let index = lines
        .next()
        .unwrap()
        .split(',')
        .position(|s| s == name)
        .unwrap_or_else(|| panic!("{name} in {csv}"));
    let values: Vec<f64> = lines
        .map(|row| row.split(',').nth(index).unwrap().parse().unwrap())
        .collect();
    assert_eq!(values.len(), expected.len(), "{csv}");
    for (a, b) in values.iter().zip(expected) {
        close(*a, *b);
    }
}
fn op(text: &str, label: &str, value: f64) {
    column(&Deck::new(text).run(&["op"]).0, label, &[value]);
}
fn results(text: &str, name: &str, expected: &[f64]) {
    let values: Vec<f64> = text
        .lines()
        .filter_map(|s| {
            s.trim()
                .strip_prefix(name)?
                .strip_prefix(" = ")?
                .parse()
                .ok()
        })
        .collect();
    assert_eq!(values.len(), expected.len(), "{text}");
    for (a, b) in values.iter().zip(expected) {
        close(*a, *b);
    }
}
const BATCH: &[&str] = &["-b", "-r", "out.raw"];

#[test]
fn hier_node_disconnected() {
    let base = "load on an internal node
.subckt div a
R1 a b 1k
R2 b 0 1k
.ends
V1 a 0 2
X1 a div
R3 x1.b 0 1k
.op
.end";
    for (card, expected) in [
        ("R3 x1.b 0 1k", 2. / 3.),
        ("V2 X1.b 0 0.3", 0.3),
        ("E1 p 0 x1.b 0 3", 1.),
    ] {
        let data = Deck::new(&base.replace("R3 x1.b 0 1k", card))
            .run(&["op"])
            .0;
        assert!(!data.contains("%2eb"), "{data}");
        column(&data, "v(x1.b)", &[expected]);
        if card.starts_with('E') {
            column(&data, "v(p)", &[3.]);
        }
    }
    op(
        "simulator lang=spectre
subckt div (a)
r1 (a b) resistor r=1k
r2 (b 0) resistor r=1k
ends div
v1 (a 0) vsource dc=2
r3 (x1.b 0) resistor r=1k
x1 (a) div
o1 dc",
        "v(x1.b)",
        2. / 3.,
    );
}
#[test]
fn two_level_terminals_reach_the_internal_divider() {
    for (card, probe, expected) in [
        ("R3 x1.x2.b 0 1k", "v(x1.x2.b)", 2. / 3.),
        ("V3 x1.x2.b 0 0.3", "i(v1)", -1.7e-3),
        ("E3 p 0 x1.x2.b 0 3", "v(p)", 3.),
    ] {
        op(
            &format!(
                "two-level divider
.subckt div a
R1 a b 1k
R2 b 0 1k
.ends
.subckt wrapper a
X2 a div
.ends
V1 a 0 2
X1 a wrapper
{card}
.op
.end"
            ),
            probe,
            expected,
        );
    }
}
#[test]
fn dotted_dspf_taps_keep_their_literal_binding() {
    let deck = Deck::new(
        "pin tap on a leaf resistor
Vdrive metal 0 1
Xfirst metal cell
.subckt cell b
Rinside b 0 1k
.ends
.op
.end",
    );
    for tap in ["Xfirst.Rinside:p", "Xfirst.tap"] {
        fs::write(
            deck.0.join("wire.dspf"),
            format!("*|NET metal 0\n*|I ({tap} Xfirst.Rinside p I 0 0 0)\nRwire metal {tap} 1k"),
        )
        .unwrap();
        let data = deck
            .run(&["dc", "--probe", "i(vdrive)", "--parasitics", "wire.dspf"])
            .0;
        column(&data, "i(vdrive)", &[-0.0005]);
    }
}
#[test]
fn explicit_dspf_port_overrides_a_matching_internal_path() {
    let deck = Deck::new(
        "literal port and internal divider
V1 in 0 1
Rload X1.mid 0 1k
X1 in load
.subckt load a
R1 a mid 1k
R2 mid 0 2k
.ends
.op
.end",
    );
    for divider in ["", "*|DIVIDER /\n"] {
        fs::write(
            deck.0.join("wire.dspf"),
            format!("{divider}*|NET X1.mid 0\n*|P (X1.mid O)\nRflat in X1.mid 1k"),
        )
        .unwrap();
        let data = deck.run(&["op", "--parasitics", "wire.dspf"]).0;
        column(&data, "v(x1%2emid)", &[0.5]);
        column(&data, "v(x1.mid)", &[2. / 3.]);
    }
}
#[test]
fn nested_param_inheritance() {
    let base = "nested parameter inheritance
.param r=9k
.subckt leaf a b
R1 a b {r}
.ends
.subckt top a b r=2k
X1 a b leaf
.ends
I1 0 a 1m
X1 a 0 top
.op
.print op v(a)
.end";
    for deck in [
        base.to_owned(),
        base.replace("b r=2k", "b\n.param r=2k"),
        base.replace("leaf a b", "leaf a b q={r}")
            .replace("b {r}", "b {q}"),
    ] {
        op(&deck, "v(a)", 2.);
        op(
            &deck
                .replace(".print op v(a)", ".print op v(a) v(c)")
                .replace("X1 a 0 top", "X1 a 0 top\nI2 0 c 1m\nX2 c 0 top r=4k"),
            "v(c)",
            4.,
        );
    }
}
#[test]
fn alter_replaces_analysis() {
    let deck = Deck::new(
        "alter the stop time
V1 a 0 PWL(0 0 2u 2)
R1 a 0 1k
.tran 10n 1u
.meas tran pk MAX v(a)
.alter
.tran 10n 2u
.end",
    );
    for args in [&[][..], BATCH] {
        results(&deck.run(args).0, ".meas pk", &[1., 2.]);
    }
    for (first, second) in [
        (".dc V1 0 1 1", ".dc V1 0 2 1"),
        (".ac lin 2 1 10", ".ac lin 3 1 10"),
    ] {
        let deck = Deck::new(&format!(
            "alter\nV1 a 0 1 AC 1\nR1 a 0 1k\n{first}\n.alter\n{second}\n.end"
        ));
        for args in [&[][..], BATCH] {
            let data = deck.run(args).0;
            assert_eq!(data.lines().count(), 2, "{data}");
            assert!(
                data.contains("2 points") && data.contains("3 points"),
                "{data}"
            );
        }
    }
}
#[test]
fn alter_adds_op_to_tran() {
    let deck = Deck::new(
        "operating point only in the first alternate
V1 a 0 1
R1 a b 1k
C1 b 0 1n
.tran 10n 1u
.alter
.op
.alter
R1 a b 2k
.end",
    );
    for args in [&[][..], BATCH] {
        let data = deck.run(args).0;
        assert_eq!(data.matches("tran  101 points").count(), 3, "{data}");
        assert_eq!(data.matches("op  1 point").count(), 1, "{data}");
    }
    let data = deck.run(&["--json"]).0;
    let report = json::parse(&data);
    let ops: Vec<_> = report["runs"]
        .array()
        .iter()
        .filter(|r| r["analysis"].string() == "op")
        .collect();
    assert_eq!(ops.len(), 1);
    let op = ops[0];
    assert_eq!(op["coordinates"]["alter"].number(), 1.);
    assert_eq!(op["points"].number(), 1.);
    assert!(matches!(&op["measurements"], json::Json::Object(m) if m.is_empty()));
}

#[test]
fn alter_adds_tran_to_ac() {
    let deck = Deck::new(
        "independent transient windows in alternate cases
V1 a 0 PWL(0 0 2u 2) AC 1
R1 a 0 1k
.ac lin 2 1k 10k
.alter
.tran 10n 1u
.meas tran pk MAX v(a)
.alter
.ac lin 3 1k 10k
.alter
.tran 10n 2u
.meas tran pk MAX v(a)
.end",
    );
    for args in [&[][..], BATCH] {
        let data = deck.run(args).0;
        assert_eq!(data.matches("ac  2 points").count(), 3, "{data}");
        assert_eq!(data.matches("ac  3 points").count(), 1, "{data}");
        assert_eq!(data.matches("tran  ").count(), 2, "{data}");
        results(&data, ".meas pk", &[1., 2.]);
    }
}
#[test]
fn alter_ic_conflict() {
    let base = "alter an initial condition
V1 a 0 1
R1 a b 1k
C1 b 0 1n
.ic v(b)=0.2
.tran 10n 1u
.meas tran start FIND v(b) AT=10n
.alter
.ic v(b)=0.5
.end";
    let data = Deck::new(base).run(&[]).0;
    results(&data, ".meas start", &[0.207956, 0.50497]);
    let many = base.replace(
        ".ic v(b)=0.2",
        "R2 c 0 1k\nC2 c 0 1n\n.ic v(b)=0.2 v(c)=1\n.meas tran other FIND v(c) AT=10n",
    );
    results(
        &Deck::new(&many).run(&[]).0,
        ".meas other",
        &[0.99005, 0.99005],
    );
    assert!(!Deck::new(&base.replace(".alter\n", ""))
        .output(&[])
        .status
        .success());
}
#[test]
fn common_options_fatal() {
    let deck = Deck::new(
        "options
.options post probe acct noacct list node opts nopage klu sparse itl4=50 numdgt=7
+ pivtol=1e-13 gminsteps=10 rshunt=1k interp defw=1u trtol=7 maxord=2 itl1=200
I1 0 a 1m
R1 a 0 1k
.op
.end",
    );
    let (data, log) = deck.run(&["op"]);
    column(&data, "v(a)", &[0.5]);
    for key in ["post", "probe", "acct", "klu"] {
        assert!(log.contains(key), "{log}");
    }
    assert!(!log.contains("rshunt") && !log.contains("itl1"), "{log}");
    let rc = Deck::new(
        "shunt
.options cshunt=1n
I1 0 a 1m
R1 a 0 1k
.ic v(a)=0
.tran 1n 1u
.meas tran final FIND v(a) AT=1u
.end",
    );
    results(&rc.run(&[]).0, ".meas final", &[1. - (-1_f64).exp()]);
    op(
        "width
.options defw=2u
.model n nmos level=1 kp=100u vto=0
V1 d 0 1
M1 d d 0 0 n l=1u
.op
.end",
        "i(v1)",
        -1e-4,
    );
    for bad in ["itl1=0", "itl1=2.5", "rshunt=-1", "cshunt=-1", "defw=-1"] {
        assert!(!Deck::new(
            &"options
.options OPT
V1 a 0 1
R1 a 0 1k
.op
.print op v(a)
.end"
                .replace("OPT", bad)
        )
        .output(&["op"])
        .status
        .success());
    }
}
#[test]
fn rshunt_attenuates_without_thermal_noise() {
    let deck = Deck::new(
        "noiseless shunt
.options rshunt=1k
V1 a 0 0 AC 1
R1 a b 1k
.noise v(b) V1 dec 1 1k 1k
.end",
    );
    let data = deck.run(&["noise"]).0;
    let mut lines = data.lines();
    assert_eq!(lines.next(), Some("frequency_hz,output_psd,input_psd"));
    let psd: f64 = lines
        .next()
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    // Only R1 generates 4kTR. The equal shunt halves the signal voltage.
    let expected = 1.380649e-23 * 300.15 * 1000.;
    close(psd / expected, 1.);
}
#[test]
fn four_zero_fundamental_abort() {
    let deck = Deck::new(
        "squarer: only DC and 2nd harmonic
V1 a 0 SIN(0 1 100k)
R1 a 0 1k
B1 o 0 V=v(a)*v(a)
R2 o 0 1k
.tran 10n 50u
.four 100k v(a) v(o)
.meas tran pk MAX v(o)
.end",
    );
    for args in [&[][..], BATCH] {
        let data = deck.run(args).0;
        results(&data, ".meas pk", &[1.]);
        results(&data, "h1(v(a))", &[1.]);
        results(&data, "h0(v(o))", &[0.5]);
        results(&data, "h2(v(o))", &[0.5]);
        assert!(data.contains("thd_percent(v(o)) = NaN"), "{data}");
    }
    assert!(deck
        .run(&["--json"])
        .0
        .contains("\"thd_percent(v(o))\":null"));
}
#[test]
fn control_print_echo_dropped() {
    for args in [&[][..], BATCH] {
        let (data, log) = Deck::new(
            "control print
V1 a 0 1
R1 a b 1k
R2 b 0 1k
.control
op
echo result follows
print v(b)
print v(nosuch)
print v(missing) v(a)
.endc
.end",
        )
        .run(args);
        results(&data, "v(b)", &[0.5]);
        results(&data, "v(a)", &[1.]);
        assert!(data.contains("result follows"), "{data}");
        assert!(log.contains("nosuch"), "{log}");
    }
}
#[test]
fn subckt_default_self_cycle() {
    let base = "default from a global of the same name
.param r=2k
.subckt s a b r={r*2}
R1 a b {r}
.ends
I1 0 a 1m
X1 a 0 s
.op
.print op v(a)
.end";
    op(base, "v(a)", 4.);
    op(&base.replace("r*2", "r"), "v(a)", 2.);
    op(&base.replace("X1 a 0 s", "X1 a 0 s r=5k"), "v(a)", 5.);
    assert!(!Deck::new(&base.replace(".param r=2k", ""))
        .output(&["op"])
        .status
        .success());
}
#[test]
fn pwl_repeated_time() {
    let base = "ideal step
V1 a 0 PWL(0 0 1u 0 1u 2 2u 2)
R1 a 0 1k
.tran 10n 2u
.meas tran before FIND v(a) AT=0.9u
.meas tran after  FIND v(a) AT=1.5u
.end";
    let data = Deck::new(base).run(&[]).0;
    results(&data, ".meas before", &[0.]);
    results(&data, ".meas after", &[2.]);
    assert!(!Deck::new(&base.replace("1u 2", "0.9u 2"))
        .output(&[])
        .status
        .success());
}
#[test]
fn pwl_vertical_step_preserves_both_limits() {
    let deck = Deck::new(
        "vertical step with coarse output
V1 a 0 PWL(0 0 1u 0 1u 2 2u 2)
R1 a 0 1k
.tran 100n 2u
.meas tran left FIND v(a) AT=0.95u
.meas tran right FIND v(a) AT=1.05u
.meas tran mean AVG v(a) FROM=0 TO=2u
.end",
    );
    let data = deck.run(&[]).0;
    results(&data, ".meas left", &[0.]);
    results(&data, ".meas right", &[2.]);
    results(&data, ".meas mean", &[1.]);
}

#[test]
fn pwl_zero_time_step_charges_from_the_first_knot() {
    let text = "zero-time step
V1 a 0 PWL(0 0 0 1)
R1 a b 1k
C1 b 0 0.1n
.op
.tran 10n 1u
.meas tran input FIND v(a) AT=0.1u
.meas tran output FIND v(b) AT=0.1u
.end";
    let deck = Deck::new(text);
    let dc = deck.run(&["op"]).0;
    column(&dc, "v(a)", &[0.]);
    column(&dc, "v(b)", &[0.]);
    let data = deck.run(&[]).0;
    results(&data, ".meas input", &[1.]);
    // Resolve one RC time constant to 0.2 mV on the coarse mesh, then
    // check convergence against the analytical response with a finer step.
    let expected = 1. - (-1_f64).exp();
    let output: f64 = data
        .split_once(".meas output = ")
        .unwrap()
        .1
        .trim()
        .parse()
        .unwrap();
    assert!((output - expected).abs() < 2e-4, "{data}");
    let fine = Deck::new(&text.replace(".tran 10n", ".tran 1n"));
    results(&fine.run(&[]).0, ".meas output", &[expected]);
}
#[test]
fn pulse_td_pw_limits() {
    let base = "pulse limits
V1 a 0 PULSE(ARGS)
R1 a 0 1k
.tran 10n 1.9u
.meas tran x FIND v(a) AT=0.4u
.meas tran y FIND v(a) AT=1.7u
.end";
    for args in [
        "0 1 0 1n 1n 2u 2u",
        "0 1 0 1n 1n 5u 2u",
        "0 1 -0.5u 1n 1n 1u 2u",
    ] {
        let text = base
            .replace("ARGS", args)
            .replace(".end", ".meas tran mid FIND v(a) AT=1u\n.end");
        let data = Deck::new(&text).run(&[]).0;
        results(&data, ".meas x", &[1.]);
        results(&data, ".meas y", &[1.]);
        results(
            &data,
            ".meas mid",
            &[if args.contains('-') { 0. } else { 1. }],
        );
    }
}
#[test]
fn controlled_source_m() {
    for card in [
        "G1 0 o a 0 1m m=3",
        "G1 0 o TABLE {v(a)} = (0,0) (2,2m) m=3",
        "G1 0 o VALUE={v(a)*1m} m=3",
        "B1 0 o I=v(a)*1m m=3",
        "F1 o 0 V1 1 m=3",
    ] {
        op(
            &"multiplier on controlled sources
V1 a 0 1
R1 a 0 1k
CARD
R2 o 0 1k
.op
.print op v(o)
.end"
                .replace("CARD", card),
            "v(o)",
            3.,
        );
    }
}
#[test]
fn spectre_builtin_temp() {
    let base = "simulator lang=spectre
i1 (0 a) isource dc=1m
r1 (a 0) resistor r=1k*(1+0.01*(temp-27))
o options temp=77 tnom=27
o1 dc";
    op(base, "v(a)", 1.5);
    op(&base.replace("temp-27", "77-tnom"), "v(a)", 1.5);
    let base = base.replace("temp-27", "temp-tnom");
    for (body, expected) in [
        ("sw sweep param=temp values=[27 77] {\n o1 dc\n}", [1., 1.5]),
        ("o1 dc\ncold alter param=temp value=27", [1.5, 1.]),
    ] {
        column(
            &Deck::new(&base.replace("o1 dc", body)).run(&["op"]).0,
            "v(a)",
            &expected,
        );
    }
}
#[test]
fn eg_parenthesized_control() {
    for card in [
        "E1 o 0 a 0 2",
        "E1 o 0 (a,0) 2",
        "E1 o 0 (a 0) 2",
        "G1 0 o (a,0) 2m",
        "E1 o 0 POLY(1) (a,0) 0 2",
    ] {
        op(
            &"parenthesized control pair
V1 a 0 1
R1 (a 0) 1k
CARD
R2 o 0 1k
.op
.print op v(o)
.end"
                .replace("CARD", card),
            "v(o)",
            2.,
        );
    }
}
#[test]
fn param_not_modulo_operators() {
    for (expr, value) in [
        ("7%4", 3.),
        ("!(1>2)", 1.),
        ("(1>2)==0", 1.),
        ("2+7%4*2", 8.),
    ] {
        op(
            &"operators
.param c=1 x={EXPR}
V1 a 0 {x}
R1 a 0 1k
.op
.print op v(a)
.end"
                .replace("EXPR", expr),
            "v(a)",
            value,
        );
    }
    op(
        "if
.param c=1
.if (!(c==2) && 7%4==3)
R1 a 0 1k
.else
R1 a 0 2k
.endif
I1 0 a 1m
.op
.print op v(a)
.end",
        "v(a)",
        1.,
    );
}
