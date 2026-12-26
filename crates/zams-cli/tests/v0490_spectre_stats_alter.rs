//! Exercise the public CLI, including validation before analysis selection.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::fs;
use std::process::{Command, Output};

const BASE: &str = "simulator lang=spectre
parameters gain=1 spare=3
drive (out 0) vsource dc=gain
r (out 0) resistor r=1k
model clamp diode is=1p
op dc";

fn process(correlations: &str) -> String {
    format!(
        "simulator lang=spectre
parameters a=0 b=0 c=0 rho=.25
statistics {{
process {{ vary a dist=gauss std=1 vary b dist=gauss std=1 vary c dist=gauss std=1 }}
{correlations}
}}
A1 (out 0) vsource dc=a
B1 (x 0) vsource dc=b
C1 (y 0) vsource dc=c"
    )
}

fn run(deck: &str, command: &str, probe: &str) -> Output {
    let dir = test_dir::create("spectre-stats-alter");
    fs::write(dir.join("plan.scs"), deck).unwrap();
    let [serial, parallel] = ["1", "4"].map(|threads| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&dir)
            .args([command, "--netlist", "plan.scs", "--probe", probe])
            .args(["--threads", threads]);
        if command == "mc" {
            cmd.args(["--seed", "49", "--runs", "32"]);
        }
        cmd.output().unwrap()
    });
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(serial, parallel, "{deck}");
    serial
}

fn reject(deck: &str, command: &str, line: usize, detail: &str) {
    let out = run(deck, command, "v(out)");
    let err = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.code(), Some(3), "{deck}\n{err}");
    assert!(out.stdout.is_empty(), "{deck}\n{:?}", out.stdout);
    assert!(
        err.contains(&format!("plan.scs:{line}:"))
            && err.contains(detail)
            && !err.contains("panicked"),
        "{deck}\n{err}"
    );
}

fn parity(deck: &str, command: &str, probe: &str) -> String {
    let serial = run(deck, command, probe);
    assert!(serial.status.success(), "{deck}\n{serial:?}");
    String::from_utf8(serial.stdout).unwrap()
}

#[test]
fn malformed_overrides_cannot_hide_in_an_unselected_analysis() {
    let check = |change: &str, line, detail: &str| {
        let deck = format!("{BASE}\n{change}\nother ac freq=1k");
        reject(&deck, "dc", line, detail);
    };
    check("alter", 7, "missing parameter");
    for (args, detail) in [
        ("param=gain value=", "missing parameter value"),
        ("param=gain value=2 value=3", "duplicate parameter"),
        ("dev=drive dev=r param=dc value=1", "duplicate parameter"),
        ("dev=r mod=clamp param=r value=2", "both dev and mod"),
        ("param=absent value=2", "unknown top-level alter parameter"),
        (
            "dev=absent param=dc value=2",
            "unknown top-level alter target",
        ),
        (
            "mod=absent param=is value=1p",
            "unknown top-level alter target",
        ),
        ("param=gain value=2 garbage", "invalid alter value"),
        ("param=gain value=,2", "invalid parameter assignment"),
        ("param=temp value=()", "invalid alter value"),
        ("mod=clamp param=n value=1 extra", "invalid alter value"),
        ("dev=drive param=dc value=2+", "invalid alter value"),
    ] {
        check(&format!("a alter {args}"), 7, detail);
    }
    for (card, detail) in [
        ("r (out 0) resistor r=()", "invalid alter value"),
        ("opts options temp=3+", "invalid alter value"),
        ("parameters gain=3+", "invalid alter value"),
        (
            "drive (out 0) vsource (dc=,3)",
            "invalid parameter assignment",
        ),
        ("model clamp diode (is=1p,)", "invalid parameter assignment"),
        (
            "opts options (temp=2,,tnom=10)",
            "invalid parameter assignment",
        ),
        (
            "parameters (gain=3,,spare=1)",
            "invalid parameter assignment",
        ),
        ("parameters gain=3 gain=4", "duplicate parameter"),
        ("parameters()", "empty parameters"),
    ] {
        check(&format!("g altergroup {{\n{card}\n}}"), 8, detail);
    }
}

#[test]
fn empty_nested_and_ambiguous_altergroups_are_located() {
    for group in [
        "altergroup{}",
        "bad altergroup { }",
        "g altergroup {\n// comment\n}",
    ] {
        reject(
            &format!("{BASE}\n{group}"),
            "dc",
            7,
            "empty Spectre altergroup",
        );
    }
    for (body, detail) in [
        ("options", "empty options"),
        ("opts options ()", "empty options"),
        ("drive (out 0) vsource", "empty device"),
        ("child altergroup {\n}", "nested Spectre altergroup"),
        ("alter param=gain value=5", "nested Spectre alter"),
        (
            "ghost (out 0) resistor r=1",
            "unknown top-level alter target",
        ),
    ] {
        let deck = format!("{BASE}\ng altergroup{{\n{body}\n}}");
        reject(&deck, "dc", 8, detail);
    }
    for body in [
        "drive (out 0) vsource dc=2\ndrive out 0 vsource DC=4",
        "model clamp diode is=2p\nmodel clamp diode n=2",
    ] {
        let deck = format!("{BASE}\ng altergroup {{\n{body}\n}}");
        reject(&deck, "dc", 9, "duplicate altergroup target");
    }
    let unclosed = format!("{BASE}\ng altergroup {{\nparameters gain=3");
    reject(&unclosed, "dc", 7, "unclosed Spectre altergroup");

    // Neither AC epoch reaches device lowering when DC was requested.
    for (duplicate, target) in [
        ("drive (aux 0) vsource dc=1", "dev=drive param=dc"),
        ("model clamp diode is=2p", "mod=clamp param=is"),
    ] {
        let deck = BASE.replace("op dc", &format!("{duplicate}\nfirst ac freq=1k"));
        let deck = format!("{deck}\na alter {target} value=2\nsecond ac freq=2k");
        reject(&deck, "dc", 8, "ambiguous top-level alter target");
    }
}

#[test]
fn ordered_alters_preserve_inheritance_and_epoch_numbers() {
    let deck = format!(
        "{BASE}
raise alter param=gain, value=2
pair altergroup{{
parameters (offset=4, gain=max(spare, 2))
drive (out 0) vsource dc=gain+offset
drive out,0 vsource mag=1
model clamp diode
}}
again alter param=gain value=5
last alter dev=drive param=dc value=2*gain"
    );
    assert_eq!(
        parity(&deck, "dc", "v(out)"),
        "alter,v(out)\n0,1\n1,2\n2,7\n3,9\n4,10\n"
    );
    let grouped = deck.replace(
        "dc=gain+offset\ndrive out,0 vsource mag=1",
        "(dc=gain+offset, mag=1)",
    );
    assert_eq!(
        parity(&grouped, "dc", "v(out)"),
        parity(&deck, "dc", "v(out)")
    );
    let scheduled = deck.replace("pair altergroup", "skip ac freq=1k\npair altergroup");
    assert_eq!(
        parity(&format!("{scheduled}\nfinal dc"), "dc", "v(out)"),
        "alter,v(out)\n0,1\n4,10\n"
    );
    let flat = "1+".repeat(139) + "1";
    assert_eq!(
        parity(
            &format!("{BASE}\na alter param=gain value={flat}"),
            "dc",
            "v(out)"
        ),
        "alter,v(out)\n0,1\n1,140\n"
    );
}

#[test]
fn invalid_coefficients_are_rejected_before_sampling() {
    for cc in [
        "1.0000000000000002",
        "-1.01",
        "NaN",
        "inf",
        "-Infinity",
        "(1+1)",
    ] {
        let bad = format!("correlate param=[a b] cc={cc}");
        reject(&process(&bad), "mc", 5, "outside [-1, 1]");
        // A symbolic coefficient elsewhere must not defer validation of literals.
        let mixed = process(&format!("{bad}\ncorrelate param=[c b] cc=rho"));
        reject(&mixed, "dc", 5, "outside [-1, 1]");
    }
    reject(
        &process("correlate param=[a b] cc=(0/0)"),
        "mc",
        5,
        "non-finite",
    );
    reject(
        &process("correlate param=[a b] cc=5*rho"),
        "mc",
        5,
        "outside [-1, 1]",
    );
}

#[test]
fn self_pairs_and_conflicts_are_distinct_from_consistent_overlap() {
    for (selector, detail) in [
        ("param=[a A]", "duplicate correlate param"),
        ("dev=[u,U]", "duplicate correlate dev"),
        ("param=[a missing]", "missing process vary"),
    ] {
        reject(
            &process(&format!("correlate {selector} cc=.5")),
            "mc",
            5,
            detail,
        );
    }
    let pairs = "correlate param=[a b] cc=.25
correlate param=[b A] cc=.25
correlate param=[B a] cc=-.25";
    reject(&process(pairs), "mc", 7, "conflicting correlate cc");
    reject(
        &process(&format!("{pairs}\ncorrelate param=[b c] cc=rho")),
        "dc",
        7,
        "conflicting correlate cc",
    );
}

#[test]
fn indefinite_and_inconsistent_singular_components_fail_deterministically() {
    for (ab, ac, bc, row) in [
        (".9", "-.9", ".9", "c"),
        ("1", ".25", ".25000000000000006", "b"),
        ("-1", ".25", "-.25000000000000006", "b"),
        ("1", "1", ".9999999999999999", "b"),
        ("rho", "1", "-.25", "c"),
    ] {
        let deck = process(&format!(
            "correlate param=[b a] cc={ab}\ncorrelate param=[c a] cc={ac}\ncorrelate param=[c b] cc={bc}"
        ));
        reject(
            &deck,
            "mc",
            5,
            &format!(
                "non-PSD correlation matrix for [a, b, c] (not positive semidefinite at {row})"
            ),
        );
    }
    let list = process("correlate param=[c b a] cc=-.5000000000000001");
    reject(&list, "mc", 5, "non-PSD correlation matrix");
    let boundary = list.replace("-.5000000000000001", "-.5");
    let csv = parity(&boundary, "mc", "v(out),v(x),v(y)");
    for row in csv.lines().skip(1) {
        let sum: f64 = row
            .split(',')
            .skip(1)
            .map(|v| v.parse::<f64>().unwrap())
            .sum();
        assert!(sum.abs() < 1e-14, "{row}");
    }
}

#[test]
fn seeded_joint_draws_replay_across_workers_and_selector_order() {
    let deck = process(
        "correlate param=[a b] cc=rho
correlate param=[a c] cc=-.25
correlate param=[b c] cc=-1",
    );
    let reordered = process(
        "correlate param=[C b] cc=-1
correlate param=[c,a] cc=-.25
correlate param=[b a] cc=.25
correlate param=[a b] cc=(1/4)",
    );
    let draws = |deck| parity(deck, "mc", "v(out),v(x),v(y)");
    let csv = draws(&deck);
    assert_eq!(csv, draws(&deck));
    assert_eq!(csv, draws(&reordered));
    assert_eq!(csv.lines().count(), 33);
    let mut lines = csv.lines();
    assert_eq!(lines.next().unwrap(), "run,v(out),v(x),v(y)");
    let row0: Vec<&str> = lines.next().unwrap().split(',').collect();
    assert_eq!(row0.len(), 4);
    assert_eq!(row0[0], "0");
    let out0: f64 = row0[1].parse().unwrap();
    let x0: f64 = row0[2].parse().unwrap();
    let y0: f64 = row0[3].parse().unwrap();
    assert!((out0 - (-0.9711014391735422)).abs() < 1e-12, "out0={out0}");
    assert!((x0 - 0.12128740278012984).abs() < 1e-12, "x0={x0}");
    assert_eq!(y0, -x0);
    for row in csv.lines().skip(1) {
        let mut fields = row.rsplit(',');
        let (c, b) = (fields.next().unwrap(), fields.next().unwrap());
        assert_eq!(b.parse::<f64>().unwrap(), -c.parse::<f64>().unwrap());
    }
}

#[test]
fn mismatch_pairs_bind_per_device_and_keep_the_first_declaration() {
    let deck = "simulator lang=spectre
statistics {
mismatch { vary dv dist=gauss std=1 }
correlate dev=[left right] param=[dv] cc=-1
}
subckt sample (p) dv=0
v1 (p 0) vsource dc=dv
ends
left (out) sample
right (x) sample";
    let repeated = deck.replace("cc=-1", "cc=-1\ncorrelate dev=[RIGHT,left] cc=-1");
    let csv = parity(deck, "mc", "v(out),v(x)");
    assert_eq!(csv, parity(&repeated, "mc", "v(out),v(x)"));
    for row in csv.lines().skip(1) {
        let (_, pair) = row.split_once(',').unwrap();
        let (a, b) = pair.split_once(',').unwrap();
        assert_eq!(a.parse::<f64>().unwrap(), -b.parse::<f64>().unwrap());
    }
    let bad = repeated.replace("left] cc=-1", "left] cc=0");
    reject(
        &bad,
        "mc",
        5,
        "conflicting correlate cc for [left.dv, right.dv]",
    );
}
