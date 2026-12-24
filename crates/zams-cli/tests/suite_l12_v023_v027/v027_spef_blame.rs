//! Rebuild a separate forward circuit for every physical perturbation.
//! No simulator derivative or reported objective enters the reference.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fmt::Write, fs, path::PathBuf, process::Command};
use zams_solve::{
    linear::Backend,
    ticer::{self, Branch},
    CircuitBuilder, Complex64 as Z, Source, GROUND,
};

const NAMES: [&str; 6] = ["0", "in", "tap", "out", "drive", "agg"];
// The two parallel pairs exercise conductance addition. Both tapped shunt
// and mutual capacitances are large enough to affect the top ten.
const WIRES: &[(char, usize, usize, f64)] = &[
    ('R', 1, 2, 70.),
    ('R', 1, 2, 110.),
    ('R', 2, 3, 95.),
    ('R', 1, 3, 370.),
    ('C', 2, 0, 1.3e-12),
    ('C', 3, 0, 0.8e-12),
    ('C', 3, 0, 0.32e-12),
    ('C', 3, 5, 1.6e-12),
    ('C', 3, 5, 0.44e-12),
    ('R', 4, 5, 170.),
    ('R', 4, 5, 270.),
    ('C', 5, 0, 0.9e-12),
    ('C', 5, 0, 0.56e-12),
];
const DECK: &str = "Wire test
V1 in 0 DC 1 AC 1
V2 drive 0 DC 0.3 AC 0.7 90
Rload out 0 220
Rterm agg 0 310
.sens v(out) DC
.end
";

fn summary(text: &str) -> Json {
    let Json::Object(mut doc) = json::parse(text) else {
        panic!("expected report")
    };
    assert_eq!(doc["schema"].string(), "zams.result/2");
    doc.remove("summary").unwrap()
}

struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        let f = Self(test_dir::create("wire-blame"));
        f.write("route.sp", DECK);
        f
    }
    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }
    fn run(&self, args: &[&str]) -> String {
        self.expect(args, 0)
    }
    fn expect(&self, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?}: {out:?}");
        let report = String::from_utf8(out.stdout).unwrap();
        if let Some(pair) = args.windows(2).find(|p| p[0] == "--threads") {
            report.replacen(&format!(r#""threads":{}}}"#, pair[1]), r#""threads":1}"#, 1)
        } else {
            report
        }
    }
    fn fails(&self, args: &[&str]) {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(
            doc["exit_code"].number(),
            f64::from(out.status.code().unwrap())
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("non-differentiable"),
            "{out:?}"
        );
    }
    fn extraction(&self, spef: bool) {
        let mut s = if spef {
            "*R_UNIT 1 OHM\n*C_UNIT 1 F\n*NAME_MAP\n*1 victim\n*2 aggressor\n".to_owned()
        } else {
            String::new()
        };
        for (index, &(kind, i, j, value)) in WIRES.iter().enumerate() {
            if index == 0 || index == 9 {
                let (name, id) = if index == 0 {
                    ("victim", 1)
                } else {
                    ("aggressor", 2)
                };
                if spef {
                    if index != 0 {
                        s.push_str("*END\n");
                    }
                    writeln!(s, "*D_NET *{id} 0\n*RES").unwrap();
                } else {
                    writeln!(s, "*|NET {name} 0").unwrap();
                }
            }
            if spef && (index == 4 || index == 11) {
                s.push_str("*CAP\n");
            }
            let second = if spef && j == 0 { "" } else { NAMES[j] };
            let tag = if spef {
                index.to_string()
            } else {
                format!("{kind}{index}")
            };
            let comment = if index == 7 { " // layer=M5" } else { "" };
            writeln!(s, "{tag} {} {second} {value:e}{comment}", NAMES[i]).unwrap();
        }
        if spef {
            s.push_str("99 agg out 1.6e-12\n*END\n");
        }
        self.write(if spef { "route.spef" } else { "route.dspf" }, &s);
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn forward(ticer: bool, change: usize, fraction: f64) -> [f64; 4] {
    let mut b = CircuitBuilder::new();
    let nodes = NAMES.map(|n| b.node(n));
    b.named_voltage("v1", nodes[1], GROUND, Source::Dc(1.), Z::new(1., 0.))
        .unwrap();
    b.named_voltage("v2", nodes[4], GROUND, Source::Dc(0.3), Z::new(0., 0.7))
        .unwrap();
    b.resistor(nodes[3], GROUND, 220.);
    b.resistor(nodes[5], GROUND, 310.);
    let mut edges = Vec::new();
    for (index, &(kind, i, j, value)) in WIRES.iter().enumerate() {
        let v = if index == change {
            value * (1. + fraction)
        } else {
            value
        };
        let branch = if kind == 'R' {
            Branch { g: 1. / v, c: 0. }
        } else {
            Branch { g: 0., c: v }
        };
        edges.push((i as u32, j as u32, branch));
    }
    if ticer {
        let result = ticer::reduce(6, &edges, &[1, 3, 4, 5], Some(0), 1e5, 1e-4, 1).unwrap();
        assert_eq!(result.eliminated, 1);
        edges = result.edges;
        // The builder eagerly allocated this now unused node.
        b.resistor(nodes[2], GROUND, 1.);
    }
    for (i, j, branch) in edges {
        let (p, n) = (nodes[i as usize], nodes[j as usize]);
        if branch.g > 0. {
            b.resistor(p, n, 1. / branch.g);
        }
        if branch.c > 0. {
            b.capacitor(p, n, branch.c);
        }
    }
    let c = b.build().unwrap();
    let out = nodes[3].0;
    let dc = c.dc(0., &Backend::Auto).unwrap()[out];
    let ac = c
        .map_ac_frequencies(&[5e8], None, 1, &Backend::Auto, |p| p.x[out])
        .unwrap()[0];
    [
        dc,
        ac.abs(),
        ac.im.atan2(ac.re).to_degrees(),
        20. * ac.abs().log10(),
    ]
}

#[test]
fn central_differences_and_exhaustive_top_ten() {
    for mode in ["none", "schur", "ticer"] {
        let h = 2e-5;
        let reference = forward(mode == "ticer", usize::MAX, 0.);
        let fd: Vec<[f64; 4]> = (0..WIRES.len())
            .map(|i| {
                let lo = forward(mode == "ticer", i, -h);
                let hi = forward(mode == "ticer", i, h);
                std::array::from_fn(|j| (hi[j] - lo[j]) / (2. * h))
            })
            .collect();
        for spef in [true, false] {
            let f = Fixture::new();
            f.extraction(spef);
            for (j, probe) in ["v(out)", "|v(out)|", "phase(v(out))", "vdb(out)"]
                .iter()
                .enumerate()
            {
                let mut args = vec![
                    "sens",
                    "route.sp",
                    "--spef",
                    "--json",
                    "--reduction",
                    mode,
                    "--probe",
                    probe,
                ];
                if j != 0 {
                    args.extend(["--start", "500meg"]);
                }
                if mode == "ticer" {
                    args.extend(["--rc-fmax", "100k"]);
                }
                let text = f.run(&args);
                let result = summary(&text);
                assert_eq!(result["eliminated"].number(), f64::from(mode != "none"));
                assert!(
                    (result["value"].number() - reference[j]).abs() < 1e-11,
                    "{text}"
                );
                let rows = result["culprits"].array();
                assert_eq!(rows.len(), WIRES.len());
                let mut order = Vec::new();
                for row in rows {
                    let i: usize = row["segment"]
                        .string()
                        .trim_start_matches(['R', 'C'])
                        .parse()
                        .unwrap();
                    assert!(!order.contains(&i));
                    order.push(i);
                    let (_, _, _, nominal) = WIRES[i];
                    assert_eq!(row["nominal"].number(), nominal);
                    let impact = row["fractional_impact"].number();
                    assert_eq!(impact, row["sensitivity"].number() * nominal);
                    let target = fd[i][j];
                    if target == 0. {
                        assert!(impact.abs() < 1e-14);
                    } else {
                        assert!(
                            (impact / target - 1.).abs() <= 1e-6,
                            "{args:?} {i}: {impact} vs {target}"
                        );
                    }
                    if i == 7 {
                        assert_eq!(row["kind"].string(), "C_cc");
                        assert_eq!(row["net"].string(), "victim");
                        assert_eq!(row["aggressor_net"].string(), "aggressor");
                        assert_eq!(row["layer"].string(), "M5");
                        assert_eq!(row["line"].number(), if spef { 16. } else { 9. });
                        assert!(row["source_file"].string().ends_with(if spef {
                            "route.spef"
                        } else {
                            "route.dspf"
                        }));
                    }
                }
                if j != 0 {
                    let mut truth: Vec<_> = (0..WIRES.len()).collect();
                    truth.sort_by(|&a, &b| fd[b][j].abs().total_cmp(&fd[a][j].abs()));
                    let hits = order[..10]
                        .iter()
                        .filter(|i| truth[..10].contains(i))
                        .count();
                    assert!(hits as f64 / 10. >= 0.95);
                    assert!(order[..10].contains(&7));
                }
            }
        }
    }
}

#[test]
fn layers_come_from_annotations_or_segments_and_never_from_terminals() {
    let f = Fixture::new();
    f.write(
        "route.dspf",
        "*|NET m9 0
R1 in sig:1 10
R2 sig:1 M12:G 20
R3 M12:G m7/q 30
R4 m7/q out 40
C1 sig:1 m7/q 1p
R5 in x$M13 10 layer=M6
R_M2_6 x$M13 out 10
R7 in out 100 // layer=M3
* layer=M4
R8 in out 50
R9 in out 60 /* layer=M8 */
R10 in out 70 // connects M12:G to m7/q
R11 in out 80 // M11
",
    );
    let result = summary(&f.run(&["sens", "route.sp", "--spef", "--json"]));
    let rows = result["culprits"].array();
    assert_eq!(rows.len(), 12);
    for row in rows {
        let expected = match row["segment"].string() {
            "R5" => "M6",
            "R_M2_6" => "M2",
            "R7" => "M3",
            "R8" => "M4",
            "R9" => "M8",
            "R11" => "M11",
            _ => "unknown",
        };
        assert_eq!(row["layer"].string(), expected, "{row:?}");
        assert_eq!(row["net"].string(), "m9");
        assert!(matches!(row["aggressor_net"], Json::Null), "{row:?}");
    }
}

#[test]
fn why_phase_uses_ac_measure_units_for_value_verdict_and_derivatives() {
    let f = Fixture::new();
    f.write("route.dspf", "*|NET wire 0\nR1 in out 1k\nC1 out 0 100p\n");
    for radians in [false, true] {
        let control = if radians {
            ".control\nset units=radians\n.endc"
        } else {
            ""
        };
        f.write(
            "route.sp",
            &format!(
                "RC phase
V1 in 0 DC 1 AC 1
Rterm out 0 1k
.ac lin 1 1meg 1meg
.meas ac ph find vp(out) at=1meg
{control}
.end
"
            ),
        );
        let ac = json::parse(&f.run(&[
            "ac",
            "--netlist",
            "route.sp",
            "--parasitics",
            "route.dspf",
            "--probe",
            "v(out)",
            "--format",
            "json",
        ]));
        let code = i32::from(!radians);
        let result = summary(&f.expect(&["why", "route.sp", "--spec", "ph > -1", "--json"], code));
        assert_eq!(result["value"].number(), ac["measurements"]["ph"].number());
        assert!(matches!(
            (&result["pass"], radians),
            (Json::True, true) | (Json::False, false)
        ));
        let human = f.expect(&["why", "route.sp", "--spec", "ph > -1"], code);
        let verdict = if radians { "PASS" } else { "FAIL" };
        assert!(human.contains(&format!(",{verdict},")), "{human}");

        // phase = -atan(omega * C * (R1 || Rterm)).
        let x = std::f64::consts::TAU * 1e6 * 1e-10 * 500.;
        for row in result["culprits"].array() {
            let weight = if row["segment"].string() == "C1" {
                1.
            } else {
                0.5
            };
            let impact = -weight * x / (1. + x * x);
            let expected = if radians { impact } else { impact.to_degrees() };
            assert!((row["fractional_impact"].number() / expected - 1.).abs() < 1e-12);
        }
    }
}

#[test]
fn why_spec_measurement_and_non_differentiable_readouts() {
    let f = Fixture::new();
    f.extraction(true);
    f.write("route.sp",&DECK.replace(".sens v(out) DC",".ac lin 1 500meg 500meg\n.meas ac gain find vm(out) at=500meg\n.meas ac peak max vm(out)"));
    let text = f.expect(
        &[
            "why",
            "route.sp",
            "--spec",
            "gain >= 0.9",
            "--top",
            "3",
            "--json",
        ],
        1,
    );
    let j = summary(&text);
    assert!(matches!(j["pass"], Json::False));
    assert_eq!(j["culprits"].array().len(), 3);
    assert!((j["value"].number() - forward(false, 0, 0.)[1]).abs() < 1e-12);
    f.fails(&["why", "route.sp", "--spec", "peak", "--json"]);
    f.fails(&[
        "sens",
        "route.sp",
        "--spef",
        "--probe",
        "vm(out,out)",
        "--json",
    ]);
}

#[test]
fn zero_ulp_across_worker_budgets() {
    let f = Fixture::new();
    f.extraction(false);
    for mode in ["none", "schur", "ticer"] {
        for ac in [false, true] {
            let mut first = None;
            for n in 1..=20 {
                let workers = n.to_string();
                let mut args = vec![
                    "sens",
                    "route.sp",
                    "--spef",
                    "--reduction",
                    mode,
                    "--threads",
                    &workers,
                    "--json",
                ];
                if ac {
                    args.extend(["--start", "1meg"]);
                }
                if mode == "ticer" {
                    args.extend(["--rc-fmax", "100k"]);
                }
                let result = f.run(&args);
                assert_eq!(
                    summary(&result)["eliminated"].number(),
                    f64::from(mode != "none")
                );
                assert_eq!(first.get_or_insert_with(|| result.clone()), &result);
            }
        }
    }
}

#[test]
fn portable_formal_return_keeps_segments_and_cites_reloaded_cards() {
    let f = Fixture::new();
    f.write(
        "source.dspf",
        "*|GROUND_NET vss\n.subckt extracted in out vss\nCtap out vss 1p\nRwire in out 100\n.ends\n",
    );
    for (src, dest) in [("source.dspf", "first.dspf"), ("first.dspf", "second.dspf")] {
        f.run(&["pdk", "rc", "--netlist", src, "--reduce", dest]);
        fs::remove_file(f.0.join(src)).unwrap();
        let exported = fs::read_to_string(f.0.join(dest)).unwrap();
        let report = summary(&f.run(&[
            "why",
            "route.sp",
            "--spec",
            "vm(out)",
            "--parasitics",
            dest,
            "--start",
            "500meg",
            "--json",
        ]));
        let rows = report["culprits"].array();
        assert_eq!(rows.len(), 2);
        for (segment, kind) in [("Ctap", 'C'), ("Rwire", 'R')] {
            let row = rows
                .iter()
                .find(|r| r["segment"].string() == segment)
                .unwrap();
            assert!(row["source_file"].string().ends_with(dest));
            let card = exported
                .lines()
                .nth(row["line"].number() as usize - 1)
                .unwrap();
            assert!(card.starts_with(kind), "{card}");
            assert_ne!(row["sensitivity"].number(), 0.);
        }
    }
}

#[test]
fn repeated_dspf_export_replays_original_segments_without_the_source() {
    for spef in [true, false] {
        let f = Fixture::new();
        f.extraction(spef);
        let source = if spef { "route.spef" } else { "route.dspf" };
        let direct = summary(&f.run(&[
            "sens",
            "route.sp",
            "--spef",
            "--start",
            "500meg",
            "--rc-fmax",
            "100k",
            "--json",
        ]));
        for (src, dest) in [(source, "first.dspf"), ("first.dspf", "second.dspf")] {
            f.run(&[
                "pdk",
                "rc",
                "--netlist",
                src,
                "--reduce",
                dest,
                "--ports",
                "in,out,drive,agg",
                "--fmax",
                "100k",
                "--rtol",
                "1e-4",
            ]);
            fs::remove_file(f.0.join(src)).unwrap();
            let reloaded = summary(&f.run(&[
                "why",
                "route.sp",
                "--spec",
                "vm(out)",
                "--parasitics",
                dest,
                "--start",
                "500meg",
                "--json",
            ]));
            assert_eq!(reloaded["eliminated"].number(), 1.);
            assert_eq!(reloaded["culprits"].array().len(), WIRES.len());
            for (p, q) in direct["culprits"]
                .array()
                .iter()
                .zip(reloaded["culprits"].array())
            {
                for key in ["kind", "segment", "net", "layer"] {
                    assert_eq!(p[key].string(), q[key].string());
                }
                assert!(q["source_file"].string().ends_with(source));
                assert_eq!(p["line"].number(), q["line"].number());
                assert!(
                    (p["sensitivity"].number() / q["sensitivity"].number() - 1.).abs() < 1e-10,
                    "{p:?} vs {q:?}"
                );
            }
        }
    }
}

#[test]
fn hundred_thousand_parameters_and_stable_ties() {
    let f = Fixture::new();
    let mut s = String::from("*|NET signal 0\n");
    for i in 0..50_001 {
        writeln!(s, "R_M4_{i} in out 5meg\nC{i} out 0 1f").unwrap();
    }
    f.write("route.dspf", &s);
    let result = summary(&f.run(&["sens", "route.sp", "--spef", "--top", "10", "--json"]));
    let g = 50_001. / 5e6;
    let v = g / (g + 1. / 220.);
    assert!((result["value"].number() - v).abs() < 1e-11);
    assert_eq!(result["culprits"].array().len(), 10);
    for (i, row) in result["culprits"].array().iter().enumerate() {
        assert_eq!(row["segment"].string(), format!("R_M4_{i}"));
        assert_eq!(row["layer"].string(), "M4");
        assert!((row["fractional_impact"].number() * 50_001. + v * (1. - v)).abs() < 1e-10);
    }
}

#[test]
fn schur_refinement_transposes_the_controlled_boundary() {
    let f = Fixture::new();
    f.write(
        "route.sp",
        "Buffered divider
Vsrc in 0 DC 1
Rterm out 0 1k
Ebuf sense 0 out 0 2
.sens v(sense) DC
.end
",
    );
    f.write("route.dspf", "*|NET wire 0\nR1 in x 1k\nR2 x out 1k\n");
    let result = summary(&f.run(&[
        "sens",
        "route.sp",
        "--spef",
        "--reduction",
        "schur",
        "--json",
    ]));
    assert!((result["value"].number() - 2. / 3.).abs() < 1e-14);
    for row in result["culprits"].array() {
        assert!((row["fractional_impact"].number() + 2. / 9.).abs() < 1e-14);
    }
}

fn ladder(stages: usize) -> Fixture {
    let f = Fixture::new();
    f.write(
        "route.sp",
        "RC ladder\nVsrc in 0 DC 1 AC 1\nRterm out 0 100k\n.ac lin 1 1k 1k\n.sens v(out) DC\n.end",
    );
    let mut s = String::from("*|NET wire 0\n");
    let mut left = "in".to_owned();
    for i in 0..stages {
        let right = if i + 1 == stages {
            "out".into()
        } else {
            format!("n{i}")
        };
        writeln!(s, "R{i} {left} {right} 2\nC{i} {right} 0 10f").unwrap();
        left = right;
    }
    f.write("route.dspf", &s);
    f
}

// Drive the load end at unit voltage and propagate voltage and current
// back to the source by KCL and Ohm's law. Differentiate this recurrence
// for one physical element. The actual transfer magnitude is 1/|Vin|.
fn ladder_reference(stages: usize, hz: f64, segment: &str) -> (f64, f64) {
    let index = segment[1..].parse::<usize>().unwrap();
    let jw = Z::new(0., std::f64::consts::TAU * hz);
    let mut voltage = Z::new(1., 0.);
    let mut current = Z::new(1e-5, 0.);
    let (mut dv, mut di) = (Z::default(), Z::default());
    for i in (0..stages).rev() {
        current += jw * voltage * 1e-14;
        di += jw * dv * 1e-14;
        if i == index && segment.starts_with('C') {
            di += jw * voltage;
        }
        voltage += current * 2.;
        dv += di * 2.;
        if i == index && segment.starts_with('R') {
            dv += current;
        }
    }
    let magnitude = voltage.abs().recip();
    (magnitude, -magnitude * (dv / voltage).re)
}

#[test]
fn schur_ladder_dc_and_ac_sensitivities_at_scale() {
    for stages in [30_000, 50_000, 100_000] {
        let f = ladder(stages);
        for hz in [0., 1e3] {
            let mut args = vec![
                "sens",
                "route.sp",
                "--spef",
                "--reduction",
                "schur",
                "--top",
                "10",
                "--json",
                "--threads",
                "1",
            ];
            if hz != 0. {
                args.extend(["--start", "1k"]);
            }
            let result = summary(&f.run(&args));
            assert_eq!(result["eliminated"].number(), (stages - 1) as f64);
            let rows = result["culprits"].array();
            assert_eq!(rows.len(), 10);
            for row in rows {
                let (v, d) = ladder_reference(stages, hz, row["segment"].string());
                assert!((result["value"].number() / v - 1.).abs() <= 1e-6);
                let error = (row["sensitivity"].number() / d - 1.).abs();
                assert!(
                    error <= 1e-6,
                    "{stages} stages at {hz} Hz, relative error {error}, {row:?}"
                );
            }
        }
    }
}

// The smallest AC magnitude derivatives are absent from the top ten.
// Probe the shunts directly to include the cancellation at the drive end.
#[test]
fn schur_ladder_small_capacitor_derivatives() {
    let stages = 100_000;
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    b.named_voltage("vsrc", input, GROUND, Source::Dc(1.), Z::new(1., 0.))
        .unwrap();
    b.resistor(out, GROUND, 1e5);
    let mut interior = Vec::new();
    let mut left = input;
    for i in 0..stages {
        let right = if i + 1 == stages {
            out
        } else {
            let node = b.node(&format!("n{i}"));
            interior.push(node);
            node
        };
        b.resistor(left, right, 2.);
        b.capacitor(right, GROUND, 1e-14);
        left = right;
    }
    let edges = [
        (interior[0], GROUND),
        (interior[stages / 2], GROUND),
        (out, GROUND),
    ];
    let c = b.build().unwrap();
    let points = c
        .wire_sensitivity((out, GROUND), &[1e3], &edges, &interior, 1)
        .unwrap();
    let point = &points[0];
    for (i, segment) in ["C0", "C50000", "C99999"].iter().enumerate() {
        let (_, expected) = ladder_reference(stages, 1e3, segment);
        let d = point.derivatives[2 * i + 1];
        let v = point.output;
        let actual = (v.re * d.re + v.im * d.im) / v.abs();
        assert!(
            (actual / expected - 1.).abs() <= 1e-6,
            "{segment}: {actual} vs {expected}"
        );
    }
}

// Wall-clock gate for an otherwise idle machine. Include parsing, building,
// solving, ranking and JSON output. Compare the same one-thread CLI binary.
#[test]
#[ignore = "run separately for the 100002-element wall-clock comparison"]
fn wire_ranking_cost_against_forward() {
    compare_forward_cost(50_001, "none");
}

#[test]
#[ignore = "run separately on an idle machine for the Schur wall-clock comparison"]
fn schur_ladder_cost_against_forward() {
    for stages in [30_000, 50_000, 100_000] {
        compare_forward_cost(stages, "schur");
    }
}

fn compare_forward_cost(stages: usize, mode: &str) {
    use std::time::Instant;
    let f = ladder(stages);
    for cmd in ["dc", "ac"] {
        let measure = |rank: bool| {
            let mut args = vec![
                if rank { "sens" } else { cmd },
                "--netlist",
                "route.sp",
                "--threads",
                "1",
                "--parasitics",
                "route.dspf",
                "--probe",
                "v(out)",
            ];
            if rank {
                args.extend(["--spef", "--top", "10", "--json", "--reduction", mode]);
                if cmd == "ac" {
                    args.extend(["--start", "1k"]);
                }
            }
            let start = Instant::now();
            let text = f.run(&args);
            let seconds = start.elapsed().as_secs_f64();
            if rank {
                assert_eq!(summary(&text)["culprits"].array().len(), 10);
            }
            seconds
        };
        measure(false);
        measure(true);
        let mut forward = Vec::new();
        let mut ranked = Vec::new();
        for _ in 0..5 {
            forward.push(measure(false));
            ranked.push(measure(true));
        }
        forward.sort_by(f64::total_cmp);
        ranked.sort_by(f64::total_cmp);
        eprintln!(
            "{stages} stages {mode} {cmd} medians over five runs, forward {:.4}s, ranked {:.4}s, ratio {:.2}",
            forward[2],
            ranked[2],
            ranked[2] / forward[2]
        );
        assert!(ranked[2] <= 4. * forward[2]);
    }
}

#[test]
fn ticer_block_and_global_pivots_share_parallel_fill() {
    // More than two 1024-node blocks. The crossing edges protect taps
    // during the block pass, leaving real work in the final global pass.
    let f = Fixture::new();
    let mut s = String::from("*|NET bus 0\n");
    let mut left = "in".to_owned();
    for i in 0..2500 {
        let right = if i == 2499 {
            "out".into()
        } else {
            format!("t{i}")
        };
        writeln!(s, "Rx{i} {left} {right} 1").unwrap();
        left = right;
    }
    s.push_str("Ry in out 2500\n");
    f.write("route.dspf", &s);
    let sample = |n| {
        f.run(&[
            "sens",
            "route.sp",
            "--spef",
            "--reduction",
            "ticer",
            "--threads",
            n,
            "--json",
        ])
    };
    let serial = sample("1");
    assert_eq!(serial, sample("20"));
    let result = summary(&serial);
    assert_eq!(result["eliminated"].number(), 2499.);
    let rows = result["culprits"].array();
    assert_eq!(rows.len(), 2501);
    assert_eq!(rows[0]["segment"].string(), "Ry");
    let v = 220. / (220. + 1250.);
    let d = -v * (1. - v) / 2.;
    assert!((rows[0]["fractional_impact"].number() / d - 1.).abs() < 1e-10);
    for row in &rows[1..] {
        assert!((row["fractional_impact"].number() * 2500. / d - 1.).abs() < 1e-9);
    }
}
