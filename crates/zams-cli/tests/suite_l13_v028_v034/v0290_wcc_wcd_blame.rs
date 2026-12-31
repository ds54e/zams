#[path = "../support/variation.rs"]
mod support;
use support::{json::parse, Fixture};

fn corner(f: &Fixture, probe: &str, args: &[&str], code: i32) -> String {
    let mut cmd = corner_args(probe);
    cmd.push("--json");
    cmd.extend(args);
    f.run(&cmd, code)
}

fn corner_args(probe: &str) -> Vec<&str> {
    vec![
        "study",
        "corner",
        "--analysis",
        "dc",
        "--netlist",
        "test.sp",
        "--probe",
        probe,
    ]
}

fn check_replay(f: &Fixture, probe: &str, code: i32, status: &str, reason: Option<&str>) {
    let mut args = corner_args(probe);
    args.extend(["--replay", "corner.json"]);
    let text = parse(&f.run(&args, code));
    args.push("--json");
    let report = parse(&f.run(&args, code));
    assert_eq!(report["exit_code"].number(), f64::from(code));
    assert_eq!(report["status"].string(), status);
    for rows in [
        &text["results"],
        &report["summary"]["results"],
        &report["checks"],
    ] {
        let row = rows.array().last().unwrap();
        assert_eq!(row["status"].string(), status);
        if let Some(reason) = reason {
            assert_eq!(row["reason"].string(), reason);
        }
    }
}

const NORMAL: &str = "Gaussian\nV1 out 0 {agauss(0,1,1)}\nR1 out 0 1k\n.end";

// For x <= -3 the response is exactly 5. Only the strict limit fails
// there, well outside the proposal centered on the positive tail at +5.
const CLIPPED: &str =
    "clipped\n.param x=agauss(0,1,1)\nV1 out 0 {max(x,min(-10*x-25,5))}\nR1 out 0 1k\n.end";

#[test]
fn issue_1341_mandatory_assertions_grade_corner_extraction_and_replay() {
    let deck = include_str!("../../../../tests/fixtures/issues/1341/corner.sp");
    for mode in ["wcd", "wcc"] {
        let f = Fixture::new(deck);
        let args = ["--extract", mode, "--spec", "v(out) < 1.2"];
        let doc = parse(&corner(&f, "v(out)", &args, 1));
        let row = &doc["summary"]["results"].array()[0];
        assert_eq!(row["status"].string(), "FAIL");
        assert!(row["reason"].string().contains(".assert"));
        check_replay(&f, "v(out)", 1, "FAIL", Some(row["reason"].string()));
        // An older result could have recorded PASS with these exact draws.
        let saved = String::from_utf8(f.bytes("corner.json")).unwrap();
        std::fs::write(f.0.join("corner.json"), saved.replace("FAIL", "PASS")).unwrap();
        check_replay(&f, "v(out)", 1, "FAIL", Some(row["reason"].string()));
    }
    let f = Fixture::new(&deck.replace("v(b) max=0.5", "v(out) max=1.05"));
    let args = ["--extract", "wcc", "--spec", "v(out) < 1.2"];
    let mut tran = corner_args("v(out)");
    tran[3] = "tran";
    tran.extend(args);
    let doc = parse(&f.run(&tran, 1));
    let row = &doc["results"].array()[0];
    assert!(row["reason"].string().contains(".assert"));
    assert!((row["value"].number() - 1.15).abs() < 1e-10);

    // Both nominal and the reported boundary satisfy this assertion. Only
    // the search and confirmation see violations, which replay must retain.
    let f = Fixture::new(&deck.replace("v(b) max=0.5", "v(out) max=1.16"));
    let audit = [
        "--extract",
        "wcd",
        "--spec",
        "v(out) < 1.15",
        "--threads",
        "4",
    ];
    let doc = parse(&corner(&f, "v(out)", &audit, 1));
    let row = &doc["summary"]["results"].array()[0];
    assert_eq!(row["confirmation_runs"].number(), 4096.);
    assert!(row["value"].number() < 1.16);
    assert!(row["reason"].string().contains(".assert"));
    check_replay(&f, "v(out)", 1, "FAIL", Some(row["reason"].string()));

    let unknown = deck
        .replace("v(b) max=0.5", "v(x) max=2")
        .replace(".end", "Bopaque x 0 v=exp(-1e24*(time-0.345n)^2)\n.end");
    let f = Fixture::new(&unknown);
    let doc = parse(&corner(&f, "v(out)", &args, 5));
    let reason = doc["summary"]["results"].array()[0]["reason"].string();
    assert!(reason.contains(".assert"));
    check_replay(&f, "v(out)", 5, "INCONCLUSIVE", Some(reason));
}

#[test]
fn wcd_strict_axis_ties_at_nonzero_bias_match_the_gaussian_plane() {
    for (bias, spec, distance) in [
        (1, "v(o) > 0.7", 0.3),
        (1, "v(o) < 1.45", 0.45),
        (10, "v(o) > 9.7", 0.3),
    ] {
        let f = Fixture::new(&format!(
            "average two independent supplies
.param a=agauss(0,1,1) b=agauss(0,1,1)
V1 x 0 {{{bias}+0.1*a}}
V2 y 0 {{{bias}+0.2*b}}
R1 x o 1k
R2 y o 1k
.op
.end"
        ));
        let doc = parse(&corner(
            &f,
            "v(o)",
            &["--extract", "wcd", "--spec", spec],
            0,
        ));
        let row = &doc["summary"]["results"].array()[0];
        assert_eq!(row["status"].string(), "PASS");
        assert!((row["beta"].number() - distance / 0.05_f64.hypot(0.1)).abs() < 1e-10);
    }
}

#[test]
fn wcd_detects_a_clipped_failure_region_only_for_a_strict_limit() {
    let f = Fixture::new(CLIPPED);
    for (spec, code) in [("v(out) < 5", 5), ("v(out) <= 5", 0)] {
        let doc = parse(&corner(
            &f,
            "v(out)",
            &["--extract", "wcd", "--spec", spec],
            code,
        ));
        let row = &doc["summary"]["results"].array()[0];
        if code == 5 {
            assert_eq!(row["reason"].string(), "unmodeled_region");
        } else {
            assert!((row["beta_is"].number() - 5.).abs() < 0.1);
        }
    }
}

fn check_unmodeled_tail(deck: &str) {
    let f = Fixture::new(deck);
    let doc = parse(&f.run(
        &[
            "study",
            "mc",
            "--analysis",
            "dc",
            "--netlist",
            "test.sp",
            "--probe",
            "v(out)",
            "--high-sigma",
            "--spec",
            "v(out) < 5",
            "--runs",
            "4096",
            "--seed",
            "1",
            "--threads",
            "4",
            "--campaign",
            "rare",
            "--json",
        ],
        5,
    ));
    assert_eq!(
        doc["summary"]["points"].array()[0]["reason"].string(),
        "unmodeled_region"
    );
}

#[test]
fn high_sigma_vetoes_a_clipped_failure_region() {
    check_unmodeled_tail(CLIPPED);
}

#[test]
fn high_sigma_audits_assertion_failures_outside_the_spec_tail() {
    // The assertion fails for x < -3. Sampling about +5 alone missed
    // the dominant contribution to the joint failure probability.
    check_unmodeled_tail(
        "assertion tail
.param x=agauss(0,1,1)
V1 out 0 {x}
V2 chk 0 {-x}
R1 out 0 1k
R2 chk 0 1k
.tran 1n 2n
.assert v(chk) max=3
.end",
    );
}

#[test]
fn wcd_counts_the_plateau_in_confirmation_trials() {
    let f = Fixture::new(&CLIPPED.replace("max(x,min(-10*x-25,5))", "min(x,5)"));
    let doc = parse(&corner(
        &f,
        "v(out)",
        &["--extract", "wcd", "--spec", "v(out) < 5"],
        0,
    ));
    let row = &doc["summary"]["results"].array()[0];
    assert!((row["beta_is"].number() - 5.).abs() < 0.1);
    assert_eq!(row["g"].number(), 0.);
}

#[test]
fn independent_confirmation_replay_and_nominal_failure() {
    let f = Fixture::new(NORMAL);
    let mut reports = vec![];
    for t in ["1", "4", "8", "12", "20"] {
        let s = corner(
            &f,
            "v(out)",
            &["--extract", "wcd", "--spec", "v(out) < 6", "--threads", t],
            0,
        );
        let doc = parse(&s);
        let row = &doc["summary"]["results"].array()[0];
        assert_eq!(row["draws"]["v1.[0]"].number(), 6.);
        assert!((row["beta_is"].number() - 6.).abs() + row["beta_width"].number() / 2. <= 0.2);
        reports.push(f.bytes("corner.json"));
    }
    assert!(reports.windows(2).all(|p| p[0] == p[1]));
    let replay = corner(&f, "v(out)", &["--replay", "corner.json"], 0);
    assert_eq!(
        parse(&replay)["summary"]["results"].array()[0]["value"].number(),
        6.
    );
    corner(
        &f,
        "v(out)",
        &["--extract", "wcd", "--spec", "v(out) > 0"],
        1,
    );
    check_replay(&f, "v(out)", 1, "FAIL", None);
    std::fs::write(f.0.join("test.sp"), NORMAL.replace("1k", "2k")).unwrap();
    corner(&f, "v(out)", &["--replay", "corner.json"], 3);
}

#[test]
fn second_spec_cannot_borrow_the_first_center() {
    let f = Fixture::new(
        "two lobes\n.param a=agauss(0,1,1) b=agauss(0,1,1)\nVa a 0 {a}\nVb b 0 {min(a,b)}\n.end",
    );
    let s = corner(
        &f,
        "v(a),v(b)",
        &[
            "--extract",
            "wcd",
            "--spec",
            "v(a) > -5",
            "--spec",
            "v(b) > -5",
        ],
        5,
    );
    let doc = parse(&s);
    let rows = doc["summary"]["results"].array();
    assert_eq!(rows[0]["status"].string(), "PASS");
    assert_eq!(rows[1]["reason"].string(), "unmodeled_region");
    check_replay(&f, "v(a),v(b)", 5, "INCONCLUSIVE", Some("unmodeled_region"));
}

#[test]
fn sphere_and_nonmonotone_ray() {
    let f = Fixture::new("linear\n.param a=agauss(0,1,1) b=agauss(0,1,1)\nVa a 0 {3*a+4*b}\n.end");
    let doc = parse(&corner(
        &f,
        "v(a)",
        &["--extract", "wcc", "--beta", "2", "--spec", "v(a) > -20"],
        0,
    ));
    let r = &doc["summary"]["results"].array()[0];
    assert!((r["value"].number() + 10.).abs() < 1e-10);
    let f = Fixture::new("nonmonotone\n.param x=agauss(0,1,1)\nVa a 0 {x*(5-x)}\n.end");
    let s = corner(&f, "v(a)", &["--extract", "wcd", "--spec", "v(a) < 6"], 5);
    assert!(s.contains("non_monotone"), "{s}");
}

#[test]
fn grouped_columns_equal_single_draw_loadings() {
    let mut text = "blame\nR0 out 0 1k\n".to_string();
    let mut single = text.clone();
    for i in 1..=201 {
        text.push_str(&format!("I{i} 0 out {{agauss(0,{i}u,1)}}\n"));
        // Global draws have no unique device owner, forcing per-draw elaboration.
        single.push_str(&format!(
            ".param g{i}=agauss(0,{i}u,1)\nI{i} 0 out {{g{i}}}\n"
        ));
    }
    let f = Fixture::new(&(text + ".end"));
    let run = |f: &Fixture, t| {
        f.run(
            &[
                "mismatch",
                "dc",
                "--netlist",
                "test.sp",
                "--probe",
                "v(out)",
                "--threads",
                t,
            ],
            0,
        )
    };
    let reference = run(&Fixture::new(&(single + ".end")), "1").replace("\"g", "\"i");
    assert_eq!(reference.lines().count(), 202);
    for line in reference.lines().skip(1) {
        let cells: Vec<_> = line.split(',').collect();
        let i: f64 = cells[0][2..].split('.').next().unwrap().parse().unwrap();
        assert!((cells[4].parse::<f64>().unwrap() - i * 1e-3).abs() < 1e-15)
    }
    for t in ["1", "4", "8", "12", "20"] {
        assert_eq!(run(&f, t), reference)
    }
}

#[test]
fn top_five_follow_ten_thousand_observed_draws() {
    let mut text = String::from("blame\n");
    let mut probes = "v(out)".to_string();
    for i in 0..25 {
        let r = if i < 5 { 1000 * (i + 1) } else { 20000 };
        text.push_str(&format!(
            "V{i} n{i} 0 {{agauss(0,1,1)}}\nR{i} n{i} out {r}\n"
        ));
        probes.push_str(&format!(",v(n{i})"));
    }
    let f = Fixture::new(&(text + ".end"));
    let mc = f.run(
        &[
            "mc",
            "--netlist",
            "test.sp",
            "--probe",
            &probes,
            "--runs",
            "10000",
            "--threads",
            "4",
            "--seed",
            "29",
        ],
        0,
    );
    let mut sums = [[0.; 3]; 26];
    assert_eq!(mc.lines().count(), 10001);
    for row in mc.lines().skip(1) {
        let v: Vec<_> = row
            .split(',')
            .skip(1)
            .map(|s| s.parse::<f64>().unwrap())
            .collect();
        for (acc, x) in sums.iter_mut().zip(&v) {
            acc[0] += x;
            acc[1] += x * x;
            acc[2] += x * v[0]
        }
    }
    let sd = |a: [f64; 3]| (a[1] / 1e4 - (a[0] / 1e4).powi(2)).sqrt();
    let sigma = sd(sums[0]);
    let mut order: Vec<_> = sums[1..]
        .iter()
        .enumerate()
        .map(|(i, &a)| {
            (
                i,
                ((a[2] / 1e4 - a[0] * sums[0][0] / 1e8) / sd(a) / sigma).abs(),
            )
        })
        .collect();
    order.sort_by(|a, b| b.1.total_cmp(&a.1));
    let ranking = f.run(
        &[
            "mismatch",
            "dc",
            "--netlist",
            "test.sp",
            "--probe",
            &format!("rank(output,tt,{sigma},10000,v(out))"),
            "--top-k",
            "5",
        ],
        0,
    );
    let rows: Vec<_> = ranking
        .lines()
        .skip(1)
        .map(|s| s.split(',').nth(2).unwrap().trim_matches('"').to_owned())
        .collect();
    assert_eq!(rows.len(), 5);
    for (i, (device, r)) in order.iter().take(5).enumerate() {
        let pos = rows
            .iter()
            .position(|v| v == &format!("v{device}"))
            .unwrap();
        assert!(pos == i || (order[pos].1 - r).abs() <= 0.042)
    }
}

#[test]
fn exact_radius_and_curvature_vetoes() {
    let f = Fixture::new(NORMAL);
    let s = corner(
        &f,
        "v(out)",
        &["--extract", "wcc", "--seed", "29", "--spec", "v(out) < 3"],
        0,
    );
    assert_eq!(
        parse(&s)["summary"]["results"].array()[0]["value"].number(),
        3.
    );
    for (mode, expr) in [("wcd", "x-y*y"), ("wcc", "x+y*y")] {
        let deck =
            format!("curved\n.param x=agauss(0,1,1) y=agauss(0,1,1)\nV1 out 0 {{{expr}}}\n.end");
        let s = corner(
            &Fixture::new(&deck),
            "v(out)",
            &["--extract", mode, "--seed", "29", "--spec", "v(out) < 3"],
            5,
        );
        assert!(s.contains("curved_boundary"), "{s}");
    }
}

#[test]
fn ac_magnitude_center_matches_last_frequency() {
    let f = Fixture::new(
        "AC linear\nV1 in 0 0 ac {agauss(10,1,1)}\nR1 in out 1k\nR2 out 0 1k\n.ac lin 2 1 1k\n.end",
    );
    let doc = parse(&f.run(
        &[
            "study",
            "corner",
            "--extract",
            "wcd",
            "--analysis",
            "ac",
            "--netlist",
            "test.sp",
            "--probe",
            "v(out)",
            "--spec",
            "v(out) > 3",
            "--threads",
            "4",
        ],
        0,
    ));
    let r = &doc["results"].array()[0];
    assert!((r["beta_search"].number() - 4.).abs() < 1e-8);
    assert!((r["beta_is"].number() - 4.).abs() < 0.2);
}
