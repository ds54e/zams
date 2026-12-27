//! Exercise the real study dispatcher and compare every certificate with
//! independent, cold, exhaustive SPICE results, including the untruncated file.
#[path = "support/variation.rs"]
mod support;
use support::{
    json::{parse, Json},
    Fixture,
};

const DIVIDER: &str = "PVT divider
.param proc=1 supply=1.2
Vdd rail 0 {supply}
Rtop rail out {1000*proc*(1+0.001*(temper-27))}
Rload out 0 1k
Cout out 0 1p
.op
.end
";

const PEAK: &str = "nonmonotone divider
.param supply=1
Vdd rail 0 {supply}
Rtop rail out {100+9000*(supply-1.25)*(supply-1.25)}
Rload out 0 1k
Vref ref 0 0.6
.op
.end";

const GRID: &[&str] = &[
    "study",
    "sim",
    "--corner",
    "lot=test.sp",
    "--probe",
    "v(out)",
    "--set",
    "proc=0.98,1,1.02",
    "--set",
    "supply=1,1.2,1.4",
    "--temp",
    "0,27,54",
];

fn compare(f: &Fixture, args: &[&str]) -> Json {
    let run = |extra: &[&str]| {
        let args = [args, extra, &["--json", "-o", "full.json"]].concat();
        let stdout = f.run(&args, 0);
        (stdout, f.bytes("full.json"))
    };
    let (_, reference) = run(&["--analysis", "op"]);
    let one = run(&["--prune", "--threads", "1"]);
    assert_eq!(one, run(&["--prune", "--threads", "4"]));
    let full = parse(std::str::from_utf8(&reference).unwrap());
    let screened = parse(std::str::from_utf8(&one.1).unwrap());
    let summary = &screened["summary"];
    let truth = &full["summary"];
    let count = full["runs"].array().len();
    assert_eq!(screened["runs"].array().len(), count);
    assert_eq!(truth["evaluated_corners"].number(), count as f64);
    assert_eq!(summary["total_corners"].number(), count as f64);
    assert_eq!(summary["certificate_status"].string(), "certified_complete");
    assert_eq!(
        summary["worst_corner"]["id"].number(),
        truth["worst_corner"]["id"].number()
    );
    let worst = truth["worst_value"].number();
    assert_eq!(summary["worst_value"].number().to_bits(), worst.to_bits());
    let mut skipped = 0;
    for (a, b) in full["runs"].array().iter().zip(screened["runs"].array()) {
        let v = a["value"].number();
        assert_eq!(a["corner"].string(), b["corner"].string());
        assert_eq!(a["step"].number(), b["step"].number());
        if let Json::Array(interval) = &b["interval"] {
            assert!(interval[0].number() <= v && v <= interval[1].number());
        }
        if matches!(b["pruned"], Json::True) {
            assert!(matches!(b["value"], Json::Null));
            if summary["direction"].string() == "max" {
                assert!(b["interval"].at(1) < worst);
            } else {
                assert!(b["interval"].at(0) > worst);
            }
            skipped += 1;
        } else {
            assert_eq!(b["value"].number().to_bits(), v.to_bits());
        }
    }
    assert_eq!(summary["pruned_corners"].number(), skipped as f64);
    assert_eq!(
        summary["evaluated_corners"].number(),
        (count - skipped) as f64
    );
    assert_eq!(
        summary["pruning_ratio"].number(),
        skipped as f64 / count as f64
    );
    screened
}

fn compare_op(f: &Fixture, sweep: &[&str], mode: &str) -> Json {
    // Check the established op command independently of both study paths.
    let args = [&["op", "test.sp", "--json", "-o", "op.json"][..], sweep].concat();
    f.run(&args, 0);
    let op = parse(std::str::from_utf8(&f.bytes("op.json")).unwrap());
    let table = &op["runs"].array()[0]["table"];
    let col = table["columns"]
        .array()
        .iter()
        .position(|c| c["name"].string() == "v(out)")
        .unwrap();
    let reference = table["rows"].array();
    let doc = compare(f, &[&GRID[..6], sweep, &["--worst", mode]].concat());
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), reference.len());
    let mut best = 0;
    for (id, (run, row)) in runs.iter().zip(reference).enumerate() {
        let value = row.at(col);
        let incumbent = reference[best].at(col);
        if (mode == "max" && value > incumbent) || (mode == "min" && value < incumbent) {
            best = id;
        }
        if matches!(run["pruned"], Json::True) {
            assert!(run["interval"].at(0) <= value && value <= run["interval"].at(1));
        } else {
            assert_eq!(run["value"].number().to_bits(), value.to_bits());
        }
    }
    let s = &doc["summary"];
    assert_eq!(s["worst_corner"]["id"].number(), best as f64);
    assert_eq!(
        s["worst_value"].number().to_bits(),
        reference[best].at(col).to_bits()
    );
    doc
}

#[test]
fn prune_27_process_voltage_temperature_points_matches_every_bit_and_worker_count() {
    let f = Fixture::new(DIVIDER);
    for mode in ["max", "min"] {
        let doc = compare_op(&f, &GRID[6..], mode);
        let s = &doc["summary"];
        assert_eq!(s["total_corners"].number(), 27.);
        assert_eq!(s["evaluated_corners"].number(), 26.);
        assert_eq!(s["pruned_corners"].number(), 1.);
        assert_eq!(s["adjoint_solves"].number(), 1.);
        let winner = &s["worst_corner"]["coordinates"];
        let (proc, vdd, temp) = if mode == "max" {
            assert!(s["certified_bound"].number() < s["worst_value"].number());
            (0.98, 1.4, 0.)
        } else {
            assert!(s["certified_bound"].number() > s["worst_value"].number());
            (1.02, 1., 54.)
        };
        assert_eq!(winner["proc"].number(), proc);
        assert_eq!(winner["supply"].number(), vdd);
        assert_eq!(winner["temp"].number(), temp);
        let runs = doc["runs"].array();
        let gain = 1. / (1. + 0.98 * 0.973);
        assert!((runs[0]["source_derivative"].number() - gain).abs() < 1e-14);
        for run in runs {
            let p = &run["coordinates"];
            let interior = p["proc"].number() == 1.
                && p["supply"].number() == 1.2
                && p["temp"].number() == 27.;
            assert_eq!(matches!(run["pruned"], Json::True), interior);
        }
    }
    let text = f.run(&[GRID, &["--prune"]].concat(), 0);
    for field in [
        "worst_corner=",
        "worst_value=",
        "total_corners=27",
        "evaluated_corners=26",
        "pruned_corners=1",
        "pruning_ratio=",
        "certified_bound=",
        "certificate_status=certified_complete",
    ] {
        assert!(text.contains(field), "{text}");
    }
}

#[test]
fn loose_tolerances_and_initial_hints_force_exact_points() {
    for card in [
        ".options reltol=1e-2",
        ".options abstol=1e-6",
        ".options vntol=1e-3",
        ".ic v(out)=0.3",
        ".nodeset v(out)=0.7",
    ] {
        let f = Fixture::new(&DIVIDER.replace(".op", &format!("{card}\n.op")));
        let doc = compare_op(&f, &["--set", "supply=1,1.1,1.2,1.3,1.4"], "max");
        assert_eq!(doc["summary"]["evaluated_corners"].number(), 5., "{card}");
        assert!(doc["runs"]
            .array()
            .iter()
            .all(|run| matches!(run["interval"], Json::Null)));
    }
}

#[test]
fn passive_shunts_match_the_dc_stamps() {
    let f = Fixture::new(&DIVIDER.replace(".op", ".options rshunt=1k gmin=1m\n.op"));
    let doc = compare_op(&f, &["--set", "supply=1,1.1,1.2,1.3,1.4"], "max");
    // RSHUNT doubles the load conductance. GMIN has no junction to stamp.
    assert!((doc["summary"]["worst_value"].number() - 1.4 / 3.).abs() < 1e-14);
    assert_eq!(doc["summary"]["pruned_corners"].number(), 3.);
}

#[test]
fn negative_resistance_cannot_hide_behind_a_positive_diagonal() {
    // The parallel load sums to a positive conductance. The tiny negative
    // resistor instead stamps a branch equation with positive diagonal -R.
    // A self-connected resistor leaves no conductance stamp at all.
    for resistor in ["Rneg out 0 -2k", "Rneg 0 rail -0.5u", "Rneg out out -2k"] {
        let f = Fixture::new(&PEAK.replace(".op", &format!("{resistor}\n.op")));
        let doc = compare_op(&f, &["--set", "supply=0.5,0.75,1,1.25,1.5"], "max");
        let s = &doc["summary"];
        assert_eq!(s["worst_corner"]["coordinates"]["supply"].number(), 1.25);
        assert_eq!(s["evaluated_corners"].number(), 5., "{resistor}");
        assert!(doc["runs"]
            .array()
            .iter()
            .all(|run| matches!(run["interval"], Json::Null)));
    }
}

#[test]
fn fixed_supply_resistance_and_temperature_grids_match_op_including_mos() {
    let sweep = ["--set", "proc=1.2,1,0.8", "--temp", "54,27,0"];
    let divider = Fixture::new(&DIVIDER.replace("{supply}", "1.2"));
    let mos = Fixture::new(
        "fixed supply MOS
.param proc=1
Vdd rail 0 1.2
Vg gate 0 0.65
Rtop rail out {1000*proc}
.model nch nmos(level=1 kp=100u vto=0.36 is=0)
M1 out gate 0 0 nch w=10u l=1u
.op
.end",
    );
    for mode in ["max", "min"] {
        let passive = compare_op(&divider, &sweep, mode);
        if mode == "max" {
            assert_eq!(passive["summary"]["pruned_corners"].number(), 1.);
        }
        let nonlinear = compare_op(&mos, &sweep, mode);
        assert_eq!(nonlinear["summary"]["evaluated_corners"].number(), 9.);
        assert!(matches!(
            nonlinear["summary"]["certified_bound"],
            Json::Null
        ));
    }
}

#[test]
fn screen_enclosed_rejects_safety_that_would_skip_the_winner() {
    use zams_solve::corner_pruning::{AdjointCornerPruner, CornerSpec, Direction};
    use zams_solve::{parse_netlist, SensOutput};

    // At the second point the supply tangent predicts 0.4 V. The changed
    // divider produces 0.533... V. Halving the radius would lose to 0.5 V.
    let points = [[1.], [0.8]];
    let spec = CornerSpec {
        output: SensOutput::Voltage("out".into(), "0".into()),
        direction: Direction::Maximize,
        threshold: None,
        bound: None,
    };
    let run = |safety| {
        AdjointCornerPruner {
            nominal: 0,
            extra_anchors: 0,
            top_k: 1,
            batch_size: 1,
            max_evals: 2,
            safety,
            workers: 1,
        }
        .screen_enclosed(&points, "vdd", &spec, &[None, Some([0.53, 0.54])], |id| {
            parse_netlist(&format!(
                "Vdd rail 0 {}\nRtop rail out {}\nRload out 0 1k",
                points[id][0],
                [1000, 500][id]
            ))
        })
    };
    assert_eq!(run(1.).unwrap().specs[0].worst_corner_id, 1);
    assert!(run(0.5).is_err());
}

#[test]
fn op_modes_require_corners_and_protect_input_paths() {
    let f = Fixture::new(DIVIDER);
    for mode in [&["--analysis", "op"][..], &["--prune"]] {
        let missing = f.run(&[&["study", "sim", "--json"][..], mode].concat(), 2);
        assert!(missing.contains("at least one --corner"), "{missing}");
        let collision = f.run(
            &[GRID, mode, &["--json", "--raw-out", "./test.sp"]].concat(),
            2,
        );
        assert!(
            collision.contains("PVT output would overwrite input"),
            "{collision}"
        );
        assert_eq!(f.bytes("test.sp"), DIVIDER.as_bytes());
    }
}

#[test]
fn prune_multiple_named_decks_and_padded_overlaps() {
    let f = Fixture::new(DIVIDER);
    std::fs::write(
        f.0.join("fast.sp"),
        DIVIDER.replace("1000*proc", "800*proc"),
    )
    .unwrap();
    let args = [
        "study",
        "sim",
        "--corner",
        "tt=test.sp",
        "--corner",
        "fast={corner}.sp",
        "--probe",
        "v(out)",
        "--set",
        "supply=1,1.1,1.2,1.3,1.4",
    ];
    let doc = compare(&f, &args);
    let s = &doc["summary"];
    assert_eq!(s["worst_corner"]["name"].string(), "fast");
    assert_eq!(s["worst_corner"]["id"].number(), 9.);
    assert_eq!(s["evaluated_corners"].number(), 4.);
    assert_eq!(s["adjoint_solves"].number(), 2.);
    let padded = parse(
        &f.run(
            &[
                &args[..],
                &[
                    "--analysis",
                    "op",
                    "--prune",
                    "--prune-safety",
                    "100000",
                    "--source",
                    "Vdd",
                    "--json",
                ],
            ]
            .concat(),
            0,
        ),
    );
    assert_eq!(padded["summary"]["evaluated_corners"].number(), 10.);
    assert_eq!(
        padded["summary"]["worst_value"].number().to_bits(),
        s["worst_value"].number().to_bits()
    );
}

#[test]
fn prune_keeps_a_nonmonotone_interior_peak_and_exact_ties() {
    let f = Fixture::new(PEAK);
    // Deliberately put the true peak first in the grid, off both faces.
    let sweep = [
        "study",
        "sim",
        "--corner",
        "tt=test.sp",
        "--set",
        "supply=1.25,0.5,0.75,1,1.5",
    ];
    let doc = compare(&f, &[&sweep[..], &["--probe", "v(out)"]].concat());
    let s = &doc["summary"];
    assert_eq!(s["worst_corner"]["id"].number(), 0.);
    assert!(s["worst_value"].number() > 1.1);
    assert!(s["pruned_corners"].number() > 0.);
    let runs = doc["runs"].array();
    assert!(matches!(runs[0]["pruned"], Json::False));
    assert!(runs[0]["interval"].at(1) >= s["worst_value"].number());
    assert!(runs[1]["source_derivative"].number() > 0.);
    let tied = compare(&f, &[&sweep[..], &["--probe", "v(ref)"]].concat());
    assert_eq!(tied["summary"]["pruned_corners"].number(), 0.);
    assert_eq!(tied["summary"]["worst_corner"]["id"].number(), 0.);
}

#[test]
fn prune_solves_nonlinear_diode_peak_without_a_passive_enclosure() {
    let f = Fixture::new(
        "diode limiter
.param supply=0.4
.options gmin=0 reltol=1e-10 abstol=1e-17 vntol=1e-13
Vin in 0 {supply}
R1 in x 1k
D1 x 0 dclip
.model dclip D(is=1e-12 n=1)
R2 in mid 10k
R3 mid 0 10k
.op
.end",
    );
    let doc = compare(
        &f,
        &[
            "study",
            "sim",
            "--corner",
            "diode=test.sp",
            "--probe",
            "v(x,mid)",
            "--set",
            "supply=0.1,0.3,0.4,0.47,0.55,0.7",
        ],
    );
    let s = &doc["summary"];
    assert_eq!(s["evaluated_corners"].number(), 6.);
    assert_eq!(s["worst_corner"]["coordinates"]["supply"].number(), 0.47);
    assert!(matches!(s["certified_bound"], Json::Null));
}

#[test]
fn prune_rejects_bad_options_and_inputs_without_publishing_a_certificate() {
    let f = Fixture::new(DIVIDER);
    for bad in [
        &["--prune-safety", "NaN"][..],
        &["--prune-safety", "inf"],
        &["--prune-safety", "0.999"],
        &["--worst", "avg"],
        &["--threads", "0"],
        &["--prune"],
        &["--analysis", "tran"],
    ] {
        let text = f.run(&[GRID, &["--json", "--prune"], bad].concat(), 2);
        assert_eq!(parse(&text)["status"].string(), "ERROR");
        assert!(!text.contains("worst_value"));
    }
    let args = [
        "study",
        "sim",
        "--corner",
        "tt=test.sp",
        "--probe",
        "v(out)",
        "--prune",
        "--json",
    ];
    for (extra, code) in [
        (&["--set", "supply=1,NaN,2"][..], 3),
        (&["--temp", "27,inf"], 3),
        (&[][..], 2),
        (&["--set", "supply=1,2", "--source", "absent"], 3),
    ] {
        let text = f.run(&[&args[..], extra].concat(), code);
        assert_eq!(parse(&text)["status"].string(), "ERROR");
        assert!(!text.contains("certified_complete"));
    }
    let f = Fixture::new(
        "unsupported
.param supply=1
Vdd rail 0 {supply}
R1 rail out 1k
C1 out 0 1p
.tran 1n 10n
.end",
    );
    let text = f.run(&[&args[..], &["--set", "supply=1,2,3"]].concat(), 3);
    assert_eq!(parse(&text)["status"].string(), "ERROR");
}
