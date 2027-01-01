//! Deterministic metamorphic checks on mixed BSIM4, diode, BJT and RC decks.
//!
//! Each test compares two descriptions of one physical circuit, or checks a
//! conservation law. No case draws random numbers or needs a PDK: the cards
//! below select the built-in BSIM4, level-1 BJT and junction diode.
//!
//! A relation between two runs passes trivially when the parameter under test
//! is ignored. `Verdict::Vacuous` names that outcome. Multiplicity, temperature
//! and corner checks must show that their parameter moves the circuit before
//! they can pass, and the conservation checks must detect a deliberate leak or
//! wrong energy term. Reordering and renaming have no parameter to witness.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;
use std::{collections::BTreeSet, fmt::Write, fs};

const MODELS: &str = ".model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186
.model mp pmos level=54 vth0=-.5 k1=.53 k2=-.0186
.model dm d(is=1f n=1.05 rs=5 cjo=4f vj=.7 m=.4 tt=2p)
.model qn npn(is=.1f bf=80 rb=50 re=2 cje=4f cjc=2f tf=2p)";

// A two-stage buffer drives an RC wire, a level shifter and its load. The
// diode shares the emitter load with the base junction, so both carry current.
const CELL: &str = "Vdd dd 0 1.8
Vin in 0 PWL(0 0 20p 0 60p 1.8 220p 1.8 260p 0)
Mp1 a in dd dd mp l=160n w=2.2u
Mn1 a in 0 0 mn l=160n w=1.1u
Mp2 b a dd dd mp l=160n w=2.2u
Mn2 b a 0 0 mn l=160n w=1.1u
Rw b c 500
Cw c 0 5f
Cm a c .5f
Dc c e dm
Q1 dd c e qn
Re e 0 20k
Ce e 0 3f";
const CELL_PROBE: &str = "v(a),v(b),v(c),v(e),i(Vdd)";

const DC: &str = ".dc Vin 0 1.8 .1";
const TRAN: &str = ".tran 2p 400p";

/// "Within solver tolerance" means ten times the local Newton and LTE budget.
const MARGIN: f64 = 10.;

/// One run: waveform columns with the tolerances and policy the solver reports.
struct Run {
    names: Vec<String>,
    rows: Vec<Vec<f64>>,
    hash: Option<String>,
    saved_at: Option<f64>,
}

// Default `cx` tolerances. Transient reports must confirm them.
const RELTOL: f64 = 1e-4;
const VNTOL: f64 = 1e-6;
const ABSTOL: f64 = 1e-12;

impl Run {
    fn bits(&self) -> Vec<Vec<u64>> {
        self.rows
            .iter()
            .map(|r| r.iter().map(|v| v.to_bits()).collect())
            .collect()
    }

    fn column(&self, i: usize) -> impl Iterator<Item = f64> + '_ {
        self.rows.iter().map(move |r| r[i])
    }

    fn is_current(&self, i: usize) -> bool {
        self.names[i].starts_with("i(")
    }

    fn is_transient(&self) -> bool {
        self.names[0] == "time_s"
    }

    /// Largest difference of each column in units of its solver tolerance.
    ///
    /// A DC sample uses its own magnitude. Transient voltages use the column
    /// peak because an edge may shift within the LTE budget. The solver
    /// controls charge, not its derivative, so a transient supply current
    /// compares by the charge it has delivered at each sample.
    fn distance(&self, other: &Run) -> Vec<f64> {
        assert_eq!(self.rows.len(), other.rows.len(), "sample counts");
        for (a, b) in self.column(0).zip(other.column(0)) {
            assert_eq!(a.to_bits(), b.to_bits(), "sample coordinates");
        }
        (1..self.names.len())
            .map(|i| {
                if !self.is_transient() {
                    let floor = if self.is_current(i) { ABSTOL } else { VNTOL };
                    return self
                        .column(i)
                        .zip(other.column(i))
                        .map(|(a, b)| (a - b).abs() / (RELTOL * a.abs().max(b.abs()) + floor))
                        .fold(0., f64::max);
                }
                if !self.is_current(i) {
                    let peak = self.column(i).fold(0., |m: f64, v| m.max(v.abs()));
                    return self
                        .column(i)
                        .zip(other.column(i))
                        .map(|(a, b)| (a - b).abs() / (RELTOL * peak + VNTOL))
                        .fold(0., f64::max);
                }
                let (mut delta, mut moved, mut worst) = (0., 0., 0f64);
                for (r, s) in self.rows.windows(2).zip(other.rows.windows(2)) {
                    let dt = r[1][0] - r[0][0];
                    delta += dt / 2. * ((r[0][i] - s[0][i]) + (r[1][i] - s[1][i]));
                    moved += dt / 2. * (r[0][i].abs() + r[1][i].abs());
                    worst = worst.max(f64::abs(delta));
                }
                worst / (RELTOL * moved)
            })
            .collect()
    }

    fn assert_close(&self, other: &Run, label: &str) {
        let distance = self.distance(other);
        assert!(
            distance.iter().all(|d| *d <= MARGIN),
            "{label}: {distance:?} solver tolerances in {:?}",
            &self.names[1..]
        );
    }

    fn assert_exact(&self, other: &Run, label: &str) {
        assert!(!self.rows.is_empty(), "{label}: empty waveform");
        assert!(self.bits() == other.bits(), "{label}: not 0 ULP");
    }
}

fn run(b: &Bench, body: &str, probe: &str, extra: &[&str]) -> Run {
    let tran = body.contains("\n.tran ");
    b.deck(body);
    let mut args = vec![
        if tran { "sim" } else { "dc" },
        "--netlist",
        "case.sp",
        "--probe",
        probe,
        "--json",
        "-o",
        "wave.csv",
    ];
    args.extend(extra);
    let output = b.run(&args, true);
    let report = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    let saved_at = String::from_utf8_lossy(&output.stderr)
        .lines()
        .find_map(|line| {
            let time = line
                .strip_prefix("saved analog checkpoint at ")?
                .strip_suffix(" s")?;
            Some(time.parse().unwrap())
        });
    let csv = b.text("wave.csv");
    fs::remove_file(b.0.join("wave.csv")).unwrap();
    let mut lines = csv.lines();
    let names: Vec<_> = lines
        .next()
        .unwrap()
        .split(',')
        .map(str::to_owned)
        .collect();
    let rows: Vec<Vec<f64>> = lines
        .map(|l| l.split(',').map(|v| v.parse().unwrap()).collect())
        .collect();
    assert!(rows.iter().flatten().all(|v| v.is_finite()));
    let mut hash = None;
    if tran {
        assert_eq!(shunt(&report), 0., "permanent shunt");
        let solver = &report["runs"].array()[0];
        for (key, value) in [("reltol", RELTOL), ("vntol", VNTOL), ("abstol", ABSTOL)] {
            assert_eq!(solver[key].number(), value, "{key}");
        }
        hash = Some(report["determinism"]["trajectory_hash"].string().to_owned());
    }
    Run {
        names,
        rows,
        hash,
        saved_at,
    }
}

fn shunt(report: &json::Json) -> f64 {
    report["resolved_policy"]["permanent_shunt_siemens"].number()
}

/// Samples at every accepted step rather than on the print grid.
fn accepted(b: &Bench, body: &str, probe: &str) -> Vec<Vec<f64>> {
    b.deck(body);
    b.ok(&[
        "sim",
        "--netlist",
        "case.sp",
        "--probe",
        probe,
        "--wave-grid",
        "accepted",
        "--raw-out",
        "wave.raw",
        "--raw-ascii",
    ]);
    let raw = b.text("wave.raw");
    fs::remove_file(b.0.join("wave.raw")).unwrap();
    let values = raw.split_once("Values:\n").unwrap().1;
    // Each record is its index, the time and one value per probe.
    let width = probe.split(',').count() + 2;
    let values: Vec<f64> = values
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    assert_eq!(values.len() % width, 0);
    values.chunks(width).map(|r| r[1..].to_vec()).collect()
}

fn peak(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0., |m, v| m.max(v.abs()))
}

#[derive(Debug, PartialEq)]
enum Verdict {
    Pass,
    /// The parameter under test does not move the circuit.
    Vacuous,
    Fail,
}

/// Whether the change from `base` to `moved` shows in every probe. The
/// threshold exceeds the bound that equivalent decks have to meet.
fn activated(base: &Run, moved: &Run) -> bool {
    base.distance(moved).iter().all(|d| *d > 2. * MARGIN)
}

/// Judge the rule "`winner` overrides `loser`" from four runs.
fn precedence(neither: &Run, winner: &Run, loser: &Run, both: &Run) -> Verdict {
    if !activated(neither, winner) || !activated(neither, loser) || !activated(winner, loser) {
        Verdict::Vacuous
    } else if both.bits() == winner.bits() {
        Verdict::Pass
    } else {
        Verdict::Fail
    }
}

/// Multiply the devices whose names start with `family`, either by `m=k`
/// or by writing `k` cards.
fn multiply(family: &str, k: usize, explicit: bool) -> String {
    let mut out = MODELS.to_owned();
    for card in CELL.lines() {
        let (name, rest) = card.split_once(' ').unwrap();
        if name.starts_with('V') || !family.contains(&name[..1]) {
            write!(out, "\n{card}").unwrap();
        } else if explicit {
            for i in 0..k {
                write!(out, "\n{name}_{i} {rest}").unwrap();
            }
        } else {
            write!(out, "\n{card} m={k}").unwrap();
        }
    }
    out
}

fn check_multiplicity(analysis: &str) {
    let b = Bench::new();
    let single = run(
        &b,
        &format!("{MODELS}\n{CELL}\n{analysis}"),
        CELL_PROBE,
        &[],
    );
    for family in ["M", "D", "Q", "R", "C", "MDQRC"] {
        for k in [2, 3, 7] {
            let solve = |explicit| {
                let deck = multiply(family, k, explicit);
                run(&b, &format!("{deck}\n{analysis}"), CELL_PROBE, &[])
            };
            let (folded, copies) = (solve(false), solve(true));
            let label = format!("{analysis} {family} m={k}");
            folded.assert_close(&copies, &label);
            // Capacitors carry no DC current. Everywhere else, an ignored
            // multiplier would leave the single-copy result.
            let moved = single.distance(&folded).iter().any(|d| *d > 2. * MARGIN);
            assert_eq!(
                moved,
                family != "C" || analysis == TRAN,
                "{label}: VACUOUS or unexpected activation"
            );
        }
    }
}

#[test]
fn multiplicity_matches_explicit_parallel_devices_at_dc() {
    check_multiplicity(DC);
}

#[test]
fn multiplicity_matches_explicit_parallel_devices_in_transient() {
    check_multiplicity(TRAN);
}

/// NF splits one width into fingers, each losing 2 * WINT of effective
/// width. M repeats the whole device. Disable the K3 threshold shift to
/// isolate the width loss.
#[test]
fn fingers_are_not_parallel_bsim4_devices() {
    let b = Bench::new();
    let (width_nm, wint_nm) = (3300., 30.);
    let drain = |args: &str| {
        let deck = format!(
            ".model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186 k3=0 wint={wint_nm}n
Vd d 0 1.2
Vg g 0 1.2
M1 d g 0 0 mn l=160n w={width_nm}n {args}
.dc Vd 1.2 1.2 1"
        );
        run(&b, &deck, "i(Vd)", &[]).rows[0][1]
    };
    let effective_width = |nf: f64| width_nm - 2. * nf * wint_nm;
    let single = drain("nf=1");
    for k in [2., 3., 7.] {
        let copies = drain(&format!("m={k}")) / single;
        let fingers = drain(&format!("nf={k}")) / single;
        assert!((copies / k - 1.).abs() < MARGIN * RELTOL, "m={k}: {copies}");
        assert!(
            1. - fingers > 2. * MARGIN * RELTOL,
            "VACUOUS nf={k}: {fingers} relative to nf=1"
        );
        let expected = effective_width(k) / effective_width(1.);
        assert!(
            (fingers / expected - 1.).abs() < MARGIN * RELTOL,
            "nf={k}: {fingers}, expected {expected}, m={k}: {copies}"
        );
    }
}

/// A bias deck with one supply per device and a switching deck. `local` goes
/// on each device, `model` on each card and `cards` at the deck level.
fn thermal(tran: bool, model: &str, local: &str, cards: &str) -> (String, &'static str) {
    let models = MODELS
        .replace("level=54", &format!("level=54 {model}"))
        .replace("d(", &format!("d({model} "))
        .replace("npn(", &format!("npn({model} "));
    if tran {
        let cell: Vec<_> = CELL
            .lines()
            .map(|l| match &l[..1] {
                "M" | "D" | "Q" => format!("{l} {local}"),
                _ => l.to_owned(),
            })
            .collect();
        let deck = format!("{models}\n{}\n{cards}\n{TRAN}", cell.join("\n"));
        // Node a settles to the rails, but its edges move with the devices.
        return (deck, "v(a),v(b),v(c),v(e)");
    }
    let deck = format!(
        "{models}
.model rm r(tc1=2m {model})
Vm d 0 1.2
Vg g 0 .9
M1 d g 0 0 mn l=160n w=1.1u {local}
Vn n 0 -1.2
Vh h 0 -.9
M2 n h 0 0 mp l=160n w=2.2u {local}
Vd p 0 .65
D1 p 0 dm {local}
Vc c 0 1
Vb q 0 .65
Q1 c q 0 qn {local}
Vr r 0 1
R1 r 0 rm r=1k {local}
{cards}
.dc Vg .9 .9 1"
    );
    (deck, "i(Vm),i(Vn),i(Vd),i(Vc),i(Vr)")
}

struct Rule {
    name: &'static str,
    // Model, instance and deck fields with the command line arguments.
    winner: [&'static str; 4],
    loser: [&'static str; 4],
    // Write the losing deck card after the winning one.
    loser_last: bool,
}

const fn rule(name: &'static str, winner: [&'static str; 4], loser: [&'static str; 4]) -> Rule {
    Rule {
        name,
        winner,
        loser,
        loser_last: false,
    }
}

const RULES: &[Rule] = &[
    rule(
        ".temp over .option temp",
        ["", "", ".temp 100", ""],
        ["", "", ".option temp=-30", ""],
    ),
    Rule {
        loser_last: true,
        ..rule(
            ".temp over a later .option temp",
            ["", "", ".temp 100", ""],
            ["", "", ".option temp=-30", ""],
        )
    },
    rule(
        "--temp over .temp",
        ["", "", "", "100"],
        ["", "", ".temp -30", ""],
    ),
    rule(
        "instance temp over .temp",
        ["", "temp=100", "", ""],
        ["", "", ".temp -30", ""],
    ),
    rule(
        "model tnom over .option tnom",
        ["tnom=70", "", "", ""],
        ["", "", ".option tnom=-20", ""],
    ),
];

fn solve_thermal(b: &Bench, tran: bool, [model, local, cards, cli]: [&str; 4]) -> Run {
    let (deck, probe) = thermal(tran, model, local, cards);
    let extra = ["--temp", cli];
    run(b, &deck, probe, if cli.is_empty() { &[] } else { &extra })
}

#[test]
fn temperature_precedence_selects_an_active_temperature() {
    let b = Bench::new();
    for tran in [false, true] {
        let neither = solve_thermal(&b, tran, [""; 4]);
        for rule in RULES {
            // Resistors and capacitors in the switching cell have no TNOM.
            let winner = solve_thermal(&b, tran, rule.winner);
            let loser = solve_thermal(&b, tran, rule.loser);
            let cards = if rule.loser_last {
                [rule.winner[2], rule.loser[2]]
            } else {
                [rule.loser[2], rule.winner[2]]
            }
            .join("\n");
            let both = [
                rule.winner[0],
                rule.winner[1],
                cards.as_str(),
                rule.winner[3],
            ];
            let both = solve_thermal(&b, tran, both);
            assert_eq!(
                precedence(&neither, &winner, &loser, &both),
                Verdict::Pass,
                "{} (tran={tran})",
                rule.name
            );
        }
    }
}

#[test]
fn dtemp_offsets_the_ambient_and_yields_to_instance_temp() {
    let b = Bench::new();
    for tran in [false, true] {
        let solve = |local, cards| solve_thermal(&b, tran, ["", local, cards, ""]);
        let ambient = solve("", ".temp 40");
        let offset = solve("dtemp=60", ".temp 40");
        assert!(activated(&ambient, &offset), "VACUOUS dtemp, tran={tran}");
        solve("temp=100", ".temp 40").assert_exact(&offset, "40 C + 60 K");
    }
    // With both fields present TEMP wins, except on a resistor, which
    // rejects the ambiguity instead of choosing silently.
    let solve = |local| solve_thermal(&b, true, ["", local, "", ""]);
    assert_eq!(
        precedence(
            &solve(""),
            &solve("temp=100"),
            &solve("dtemp=-50"),
            &solve("temp=100 dtemp=-50")
        ),
        Verdict::Pass
    );
    b.deck("V1 a 0 1\nR1 a 0 1k tc1=1m temp=100 dtemp=-50\n.op");
    let error = b.error(&["dc", "--netlist", "case.sp", "--probe", "i(V1)"]);
    assert!(error.contains("only one of temp and dtemp"), "{error}");
}

/// An absolute reference for the sign and magnitude of both temperatures.
#[test]
fn resistor_temperature_law_uses_temp_minus_tnom() {
    let b = Bench::new();
    for (temp, tnom) in [(27., 27.), (100., 27.), (27., -20.), (-30., 70.)] {
        let cards = format!(".temp {temp}\n.option tnom={tnom}");
        let measured = solve_thermal(&b, false, ["", "", &cards, ""]).rows[0][5];
        let expected = -1e-3 / (1. + 2e-3 * (temp - tnom));
        assert!(
            (measured / expected - 1.).abs() < 1e-12,
            "{temp} {tnom}: {measured}"
        );
    }
}

/// The witness has to reject parameters that the circuit cannot feel.
#[test]
fn inert_temperatures_and_corners_are_vacuous() {
    let b = Bench::new();
    let solve = |tc: &str, cards: &str| {
        let deck = format!("V1 a 0 1\nR1 a 0 1k {tc}\n{cards}\n.dc V1 1 1 1");
        run(&b, &deck, "i(V1)", &[])
    };
    let judge = |tc| {
        let (hot, cold) = (".temp 100", ".option temp=-30");
        precedence(
            &solve(tc, ""),
            &solve(tc, hot),
            &solve(tc, cold),
            &solve(tc, &format!("{cold}\n{hot}")),
        )
    };
    assert_eq!(judge("tc1=0"), Verdict::Vacuous);
    assert_eq!(judge("tc1=1m"), Verdict::Pass);
    // Swapping the roles must fail rather than pass or read as vacuous.
    let [none, hot, cold] = ["", ".temp 100", ".temp -30"].map(|c| solve("tc1=1m", c));
    assert_eq!(precedence(&none, &hot, &cold, &cold), Verdict::Fail);

    // A model TNOM masks the global one, so the latter has no witness.
    let masked = solve_thermal(&b, false, ["tnom=70", "", ".option tnom=-20", ""]);
    let model = solve_thermal(&b, false, ["tnom=70", "", "", ""]);
    assert!(!activated(&model, &masked));

    // A section that repeats the typical cards is not a corner.
    fs::write(b.0.join("models.lib"), library()).unwrap();
    let corner = |section| corner_cell(&b, section, "", DC);
    assert!(!activated(&corner("tt"), &corner("copy")));
}

/// Threshold magnitude shift and low-field mobility of each process corner.
const CORNERS: [(&str, f64, f64); 4] = [
    ("tt", 0., 0.045),
    ("ss", 0.06, 0.039),
    ("ff", -0.06, 0.051),
    ("copy", 0., 0.045),
];

fn corner_cards(shift: f64, u0: f64) -> String {
    MODELS
        .replace("vth0=.5", &format!("vth0={} u0={u0}", 0.5 + shift))
        .replace("vth0=-.5", &format!("vth0={} u0={}", -0.5 - shift, u0 / 3.))
}

fn library() -> String {
    CORNERS
        .iter()
        .map(|(name, shift, u0)| {
            format!(".lib {name}\n{}\n.endl {name}\n", corner_cards(*shift, *u0))
        })
        .collect()
}

fn corner_cell(b: &Bench, section: &str, cards: &str, analysis: &str) -> Run {
    let deck = format!(".lib \"models.lib\" {section}\n{CELL}\n{cards}\n{analysis}");
    run(b, &deck, CELL_PROBE, &[])
}

#[test]
fn library_corner_selection_changes_drive_and_delay() {
    let b = Bench::new();
    let library = library();
    let install = |text: &str| fs::write(b.0.join("models.lib"), text).unwrap();
    for analysis in [DC, TRAN] {
        install(&library);
        let solve = |section, cards| corner_cell(&b, section, cards, analysis);
        let [tt, ss, ff] = ["tt", "ss", "ff"].map(|s| solve(s, ""));
        for (a, z) in [(&tt, &ss), (&tt, &ff), (&ss, &ff)] {
            let moved = a.distance(z);
            assert!(
                moved.iter().any(|d| *d > 2. * MARGIN),
                "VACUOUS corner in {analysis}: {moved:?}"
            );
        }
        // Each section equals its inline cards, alone and at temperature.
        for (section, shift, u0) in &CORNERS[..3] {
            for cards in ["", ".temp 125"] {
                let inline = corner_cards(*shift, *u0);
                let inline = format!("{inline}\n{CELL}\n{cards}\n{analysis}");
                let inline = run(&b, &inline, CELL_PROBE, &[]);
                solve(section, cards).assert_exact(&inline, &format!("{section} {cards}"));
            }
        }
        // Edits outside the selected section cannot reach the circuit.
        let (selected, others) = library.split_once(".lib ss").unwrap();
        let edited = others.replace("is=.1f bf=80", "is=.3f bf=20");
        assert_ne!(edited, others);
        install(&format!("{selected}.lib ss{edited}"));
        solve("tt", "").assert_exact(&tt, "unselected sections");
        assert_ne!(solve("ss", "").bits(), ss.bits());
        if analysis == TRAN {
            // First falling edge at the first inverter, in time order.
            let fall = |r: &Run| {
                let w = r.rows.windows(2).find(|w| w[1][1] < 0.9).unwrap();
                w[0][0] + (w[1][0] - w[0][0]) * (w[0][1] - 0.9) / (w[0][1] - w[1][1])
            };
            let delays = [&ff, &tt, &ss].map(fall);
            assert!(delays[0] < delays[1] && delays[1] < delays[2], "{delays:?}");
        }
    }
    b.deck(&format!(".lib \"models.lib\" sf\n{CELL}\n{DC}"));
    let error = b.error(&["dc", "--netlist", "case.sp", "--probe", CELL_PROBE]);
    assert!(error.contains("sf"), "{error}");
}

const HIERARCHY: &str = ".subckt inv i o p
Mp o i p p mp l=160n w=2.2u
Mn o i 0 0 mn l=160n w=1.1u
.ends
.subckt buf i o p
Xa i m p inv
Xb m o p inv
.ends
.subckt load b c p
Rw b c 500
Cw c 0 5f
Dc c e dm
Q1 p c e qn
Re e 0 20k
Ce e 0 3f
.ends";
const INSTANCES: &str = "Vdd dd 0 1.8
Vin in 0 PWL(0 0 20p 0 60p 1.8 220p 1.8 260p 0)
X1 in b dd buf
X2 b c dd load
Cm x1.m c .5f";
const HIERARCHY_PROBE: &str = "v(x1.m),v(b),v(c),v(x2.e),i(Vdd)";

// Unlike values at shared nodes expose any order dependence in their sums.
const FAN_IN: &str = "Rf1 c 0 91k
Rf2 c dd 137k
Cf1 c 0 .7f
Cf2 c dd .3f
Cf3 b 0 1.1f
Df2 0 c dm area=.3
Mf c a 0 0 mn l=160n w=.7u";

/// Fixed permutations: reversal, rotation and strides through the cards.
fn permutations(cards: &[&str]) -> Vec<String> {
    let n = cards.len();
    let mut orders = vec![
        (0..n).rev().collect::<Vec<_>>(),
        (0..n).map(|i| (i + n / 2) % n).collect(),
    ];
    for start in [0, 1] {
        let skip = |from: usize| (from..n).step_by(3);
        orders.push(skip(2).chain(skip(start)).chain(skip(1 - start)).collect());
    }
    orders
        .into_iter()
        .map(|order| {
            assert_eq!(order.iter().collect::<BTreeSet<_>>().len(), n);
            assert!(!order.is_sorted());
            order
                .iter()
                .map(|&i| cards[i])
                .collect::<Vec<_>>()
                .join("\n")
        })
        .collect()
}

#[test]
fn card_order_changes_no_bits() {
    let b = Bench::new();
    let flat = format!("{CELL}\n{FAN_IN}");
    for (fixed, cards, probe) in [
        ("", flat.as_str(), CELL_PROBE),
        (HIERARCHY, INSTANCES, HIERARCHY_PROBE),
    ] {
        let cards: Vec<_> = cards.lines().collect();
        for analysis in [DC, TRAN] {
            let solve = |deck: String| run(&b, &format!("{deck}\n{analysis}"), probe, &[]);
            let reference = solve(format!("{MODELS}\n{fixed}\n{}", cards.join("\n")));
            for (i, order) in permutations(&cards).into_iter().enumerate() {
                // Alternate between models ahead of and behind the devices.
                let deck = if i % 2 == 0 {
                    format!("{order}\n{fixed}\n{MODELS}")
                } else {
                    format!("{MODELS}\n{fixed}\n{order}")
                };
                solve(deck).assert_exact(&reference, &format!("{analysis} order {i}"));
            }
        }
    }
}

#[test]
fn node_names_and_hierarchy_preserve_the_solution() {
    let b = Bench::new();
    // Reverse the lexical order and mix in punctuation and digits.
    let names = [
        ("a", "zz9"),
        ("b", "n_2"),
        ("c", "aa"),
        ("e", "7"),
        ("dd", "vpwr"),
        ("in", "stim"),
    ];
    let renamed: Vec<_> = CELL
        .lines()
        .map(|card| {
            let mut fields: Vec<_> = card.split(' ').collect();
            let pins = match &card[..1] {
                "M" => 4,
                "Q" => 3,
                _ => 2,
            };
            for field in &mut fields[1..=pins] {
                *field = names
                    .iter()
                    .find(|(old, _)| old == field)
                    .map_or(*field, |(_, new)| new);
            }
            fields.join(" ")
        })
        .collect();
    let renamed = renamed.join("\n");
    for analysis in [DC, TRAN] {
        let solve =
            |cards: &str, probe| run(&b, &format!("{MODELS}\n{cards}\n{analysis}"), probe, &[]);
        let flat = solve(CELL, CELL_PROBE);
        solve(&renamed, "v(zz9),v(n_2),v(aa),v(7),i(Vdd)").assert_close(&flat, "rename");
        solve(&format!("{HIERARCHY}\n{INSTANCES}"), HIERARCHY_PROBE)
            .assert_close(&flat, "hierarchy");
    }
}

#[test]
fn split_resistors_and_capacitors_preserve_the_solution() {
    let b = Bench::new();
    let series = CELL.replace("Rw b c 500", "Rw1 b w 180\nRw2 w c 320");
    let parallel = CELL.replace("Cw c 0 5f", "Cw1 c 0 1.3f\nCw2 c 0 3.7f");
    let both = series.replace("Cw c 0 5f", "Cw1 c 0 1.3f\nCw2 c 0 3.7f");
    for analysis in [DC, TRAN] {
        // `run` checks for a permanent shunt of exactly zero siemens.
        let solve = |cards: &str| {
            run(
                &b,
                &format!("{MODELS}\n{cards}\n{analysis}"),
                CELL_PROBE,
                &[],
            )
        };
        let whole = solve(CELL);
        for (label, split) in [("R", &series), ("C", &parallel), ("RC", &both)] {
            assert_ne!(split, CELL);
            solve(split).assert_close(&whole, &format!("{analysis} split {label}"));
        }
        // Losing one of the series halves would exceed the bound.
        if analysis == TRAN {
            let half = solve(&CELL.replace("Rw b c 500", "Rw b c 180"));
            assert!(
                whole.distance(&half).iter().any(|d| *d > 2. * MARGIN),
                "VACUOUS wire"
            );
        }
    }
}

/// Eighty loaded inverters in chains of ten. Model evaluation starts worker
/// threads at 128 devices, so four threads share the 160 transistors.
fn bank() -> String {
    let mut deck =
        format!("{MODELS}\nVdd dd 0 1.8\nVin n0 0 PWL(0 0 20p 0 60p 1.8 220p 1.8 260p 0)");
    for i in 0..80 {
        let (input, out) = (if i % 10 == 0 { 0 } else { i }, i + 1);
        write!(
            deck,
            "
Mp{i} n{out} n{input} dd dd mp l=160n w=2.2u
Mn{i} n{out} n{input} 0 0 mn l=160n w=1.1u
Rw{i} n{out} w{i} 1k
Cw{i} w{i} 0 {}f",
            2 + i % 7
        )
        .unwrap();
    }
    deck
}

/// Compare a resumed run with the samples of `full` after its cut.
fn assert_tail(full: &Run, tail: &Run, cut: f64, label: &str) {
    let bits = full.bits();
    let skipped = bits.len() - tail.rows.len();
    assert!(skipped > 0 && !tail.rows.is_empty(), "{label}: no cut");
    assert!(bits[skipped..] == tail.bits(), "{label}: tail not 0 ULP");
    assert!(tail.rows[0][0] > cut, "{label}: replayed the prefix");
    assert!(
        full.rows[skipped - 1][0] <= cut,
        "{label}: skipped a sample after the checkpoint"
    );
    // The hash folds every accepted step, including those before the cut.
    assert_eq!(full.hash, tail.hash, "{label}: trajectory");
}

fn check_restart(deck: &str, probe: &str, method: &str, cuts: &[&str]) {
    let b = Bench::new();
    let body = format!("{deck}\n{TRAN}");
    let solve = |body: &str, threads, extra: &[&str]| {
        let mut args = vec!["--method", method, "--threads", threads];
        args.extend(extra);
        run(&b, body, probe, &args)
    };
    let full = solve(&body, "1", &[]);
    let parallel = solve(&body, "4", &[]);
    parallel.assert_exact(&full, "1T == 4T");
    assert_eq!(full.hash, parallel.hash);
    // The print grid can hide several accepted steps between two samples.
    let endpoints = accepted(&b, &format!(".option method={method}\n{body}"), probe);
    for (i, cut) in cuts.iter().enumerate() {
        // Save and resume at different worker counts, in both directions.
        let (save, resume) = if i % 2 == 0 { ("1", "4") } else { ("4", "1") };
        let image = format!("cut{i}.ckp");
        let saved = solve(&body, save, &["--save-state", &image, "--save-at", cut]);
        saved.assert_exact(&full, "saving changed the trajectory");
        let tail = solve(&body, resume, &["--restart", &image]);
        let time = cut.trim_end_matches('p').parse::<f64>().unwrap() * 1e-12;
        let expected = endpoints.iter().find(|row| row[0] >= time).unwrap()[0];
        assert_eq!(saved.saved_at, Some(expected), "{method} {cut}: checkpoint");
        assert_tail(&full, &tail, expected, &format!("{method} {cut}"));
    }
}

#[test]
fn restart_of_parallel_bsim4_bank_changes_no_bits() {
    check_restart(
        &bank(),
        "v(n5),v(n9),v(w79),i(Vdd)",
        "trap",
        &["200p", "231p"],
    );
}

#[test]
fn restart_of_mixed_devices_changes_no_bits_with_each_method() {
    for method in ["trap", "gear", "trbdf2", "be"] {
        // On an edge, in the plateau and between print samples on an edge.
        check_restart(
            &format!("{MODELS}\n{CELL}"),
            CELL_PROBE,
            method,
            &["41p", "200p", "231p"],
        );
    }
}

/// Here the first process really ends at the cut. Stopping adds a time point,
/// so the cut has to be one that the full run also lands on: a source corner.
#[test]
fn stopped_run_resumes_to_the_uninterrupted_trajectory() {
    let b = Bench::new();
    let deck = format!("{MODELS}\n{CELL}");
    let full = run(&b, &format!("{deck}\n{TRAN}"), CELL_PROBE, &[]);
    let stopped = run(
        &b,
        &format!("{deck}\n.tran 2p 220p"),
        CELL_PROBE,
        &["--save-state", "stop.ckp"],
    );
    assert_eq!(stopped.saved_at, Some(220e-12), "stopped checkpoint");
    let prefix = stopped.rows.len();
    assert!(full.bits()[..prefix] == stopped.bits(), "prefix not 0 ULP");
    assert_ne!(stopped.hash, full.hash);
    for threads in ["1", "4"] {
        let tail = run(
            &b,
            &format!("{deck}\n{TRAN}"),
            CELL_PROBE,
            &["--restart", "stop.ckp", "--threads", threads],
        );
        assert_eq!(prefix + tail.rows.len(), full.rows.len());
        assert_tail(&full, &tail, 220e-12, "stopped");
    }
    // The image belongs to this circuit only.
    b.deck(&format!(
        "{}\n{TRAN}",
        deck.replace("Cw c 0 5f", "Cw c 0 6f")
    ));
    b.error(&[
        "sim",
        "--netlist",
        "case.sp",
        "--probe",
        CELL_PROBE,
        "--restart",
        "stop.ckp",
    ]);
}

/// Conductance from each named node to ground that the solver reports.
fn reported_shunt(b: &Bench, body: &str, probe: &str) -> f64 {
    b.deck(body);
    let out = b.ok(&["sim", "--netlist", "case.sp", "--probe", probe, "--json"]);
    shunt(&json::parse(&out))
}

const LEAK: &str = ".option rshunt=1e9";

#[test]
fn capacitive_island_conserves_charge_without_a_shunt() {
    let b = Bench::new();
    let island = "Vc c 0 PWL(0 0 100p 0 300p 1 600p 1 800p 0 1n 0)
C1 c f 2f
C2 f g 1f
C3 g 0 3f
C4 f 0 1f
.ic V(f)=.3 V(g)=.1
.tran 5p 1n";
    let probe = "v(c),v(f),v(g)";
    // Free charge on each of the two floating nodes.
    let charges = |deck: &str| -> Vec<[f64; 2]> {
        accepted(&b, deck, probe)
            .iter()
            .map(|r| {
                let (c, f, g) = (r[1], r[2], r[3]);
                [
                    2e-15 * (f - c) + 1e-15 * (f - g) + 1e-15 * f,
                    1e-15 * (g - f) + 3e-15 * g,
                ]
            })
            .collect()
    };
    let drifts = |deck: &str| {
        let q = charges(deck);
        assert!(q.len() > 100);
        [0, 1].map(|i| peak(q.iter().map(|s| s[i] - q[0][i])))
    };
    assert_eq!(reported_shunt(&b, island, probe), 0.);
    let q = charges(island);
    assert!((q[0][0] - 1.1e-15).abs() < 1e-27 && (q[0][1] - 1e-16).abs() < 1e-27);
    // The initial charge is 1.1 fC. Allow only accumulated roundoff.
    let closed = drifts(island);
    assert!(closed.iter().all(|d| *d < 1e-27), "{closed:?}");
    // Even 1 nS of shunt must be both reported and visible.
    let leaky = format!("{LEAK}\n{island}");
    assert_eq!(reported_shunt(&b, &leaky, probe), 1e-9);
    let leaked = drifts(&leaky);
    assert!(leaked.iter().all(|d| *d > 1e-20), "VACUOUS: {leaked:?}");
}

#[test]
fn floating_gate_bsim4_closes_kcl_and_returns_its_charge() {
    let b = Bench::new();
    // Every return path crosses Vss, so the three sources carry all of the
    // current that enters the circuit. The gate has no conductive path.
    let deck = format!(
        "{MODELS}
Vdd dd 0 1.8
Vcg cg 0 PWL(0 0 100p 0 300p 1.8 600p 1.8 800p 0 20n 0)
Vss vss 0 0
Cc cg fg 4f
Cs fg vss .5f
M1 d fg vss vss mn l=160n w=1.1u
M2 o d dd dd mp l=160n w=2.2u
M3 o d vss vss mn l=160n w=1.1u
Rl dd d 20k
Cd d vss 2f
Co o vss 2f
.ic V(fg)=.3
.tran 20p 20n"
    );
    let probe = "v(fg),v(d),v(o),i(Vdd),i(Vcg),i(Vss)";
    let measure = |deck: &str| {
        let rows = accepted(&b, deck, probe);
        let kcl = peak(rows.iter().map(|r| r[4] + r[5] + r[6]));
        // The gate returns once the drains settle again.
        let (first, last) = (&rows[0], &rows[rows.len() - 1]);
        let bias = f64::max((last[2] - first[2]).abs(), (last[3] - first[3]).abs());
        (kcl, (last[1] - first[1]).abs(), bias, rows)
    };
    assert_eq!(reported_shunt(&b, &deck, probe), 0.);
    let (kcl, offset, bias, rows) = measure(&deck);
    // The cycle has to switch the transistor and couple into the gate.
    let swing = |i: usize| peak(rows.iter().map(|r| r[i] - rows[0][i]));
    assert!(swing(1) > 0.5 && swing(2) > 1. && swing(3) > 1.);
    assert!(peak(rows.iter().map(|r| r[6])) > 1e-5);
    assert!(kcl < ABSTOL, "KCL residual {kcl:e} A");
    let bound = MARGIN * (RELTOL * 0.3 + VNTOL);
    assert!(bias < bound, "drains did not settle: {bias:e} V");
    assert!(
        offset < bound,
        "gate charge: {offset:e} V, limit {bound:e} V"
    );

    let leaky = format!("{LEAK}\n{deck}");
    assert_eq!(reported_shunt(&b, &leaky, probe), 1e-9);
    let (kcl, offset, ..) = measure(&leaky);
    assert!(kcl > 1e3 * ABSTOL, "VACUOUS KCL check: {kcl:e} A");
    assert!(offset > 2. * bound, "VACUOUS gate check: {offset:e} V");
}

/// Energy delivered through the port equals the energy stored in C, L and M.
///
/// The trapezoidal rule satisfies this exactly on its own steps. With
/// di/dt and dv/dt replaced by differences, each step stores the product of
/// the mean port voltage, mean port current and step length. Only roundoff
/// remains, so the bound is far below the local truncation tolerance.
#[test]
fn lossless_coupled_tank_balances_port_energy() {
    let b = Bench::new();
    const CS: f64 = 1e-12;
    const C2: f64 = 2e-12;
    const L1: f64 = 4e-9;
    const L2: f64 = 9e-9;
    for k in [0.5, -0.5] {
        // M = k sqrt(L1 L2), where the square root is 6 nH.
        let m = k * 6e-9;
        let deck = format!(
            "Vp p 0 SIN(0 1 1g)
Cs p a 1p
L1 a 0 4n
L2 b 0 9n
C2 b 0 2p
K1 L1 L2 {k}
.tran 2p 5n 0 2p"
        );
        let probe = "v(p),v(a),v(b),i(L1),i(L2),i(Vp)";
        assert_eq!(reported_shunt(&b, &deck, probe), 0.);
        let balance = |method: &str, m: f64| {
            let rows = accepted(&b, &format!(".option method={method}\n{deck}"), probe);
            assert!(rows.len() > 2000);
            let energy = |r: &[f64]| {
                let [p, a, b, i1, i2] = [r[1], r[2], r[3], r[4], r[5]];
                0.5 * (CS * (p - a).powi(2) + C2 * b * b + L1 * i1 * i1 + L2 * i2 * i2)
                    + m * i1 * i2
            };
            let start = energy(&rows[0]);
            let (mut work, mut worst, mut stored) = (0., 0f64, 0f64);
            for w in rows.windows(2) {
                let (r, s) = (&w[0], &w[1]);
                // Positive source current enters at p, so the source delivers -v i.
                work -= (s[0] - r[0]) * (r[1] + s[1]) / 2. * (r[6] + s[6]) / 2.;
                worst = worst.max((energy(s) - start - work).abs());
                stored = stored.max(energy(s));
            }
            assert!(stored > 1e-12, "VACUOUS tank: {stored:e} J");
            worst / stored
        };
        let error = balance("trap", m);
        assert!(error < 1e-11, "k={k}: relative energy error {error:e}");
        // A lost or reversed mutual term and a dissipative method both show.
        for (method, m) in [("trap", 0.), ("trap", -m), ("be", m)] {
            let error = balance(method, m);
            assert!(
                error > MARGIN * RELTOL,
                "VACUOUS: {method} M={m:e}: {error:e}"
            );
        }
    }
}
