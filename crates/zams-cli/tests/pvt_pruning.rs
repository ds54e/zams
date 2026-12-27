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

#[test]
fn prune_27_process_voltage_temperature_points_matches_every_bit_and_worker_count() {
    let f = Fixture::new(DIVIDER);
    // Check the established op command independently of both study paths.
    let args = [
        &["op", "test.sp", "--json", "-o", "op.json"][..],
        &GRID[6..],
    ]
    .concat();
    f.run(&args, 0);
    let op = parse(std::str::from_utf8(&f.bytes("op.json")).unwrap());
    let table = &op["runs"].array()[0]["table"];
    let col = table["columns"]
        .array()
        .iter()
        .position(|c| c["name"].string() == "v(out)")
        .unwrap();
    let reference = table["rows"].array();
    assert_eq!(reference.len(), 27);
    for mode in ["max", "min"] {
        let doc = compare(&f, &[GRID, &["--worst", mode]].concat());
        let s = &doc["summary"];
        let id = (0..27)
            .reduce(|best, next| {
                let (a, b) = (reference[best].at(col), reference[next].at(col));
                if (mode == "max" && b > a) || (mode == "min" && b < a) {
                    next
                } else {
                    best
                }
            })
            .unwrap();
        assert_eq!(s["worst_corner"]["id"].number(), id as f64);
        assert_eq!(
            s["worst_value"].number().to_bits(),
            reference[id].at(col).to_bits()
        );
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
        for (run, row) in runs.iter().zip(reference) {
            let p = &run["coordinates"];
            let interior = p["proc"].number() == 1.
                && p["supply"].number() == 1.2
                && p["temp"].number() == 27.;
            assert_eq!(matches!(run["pruned"], Json::True), interior);
            if interior {
                assert!(
                    run["interval"].at(0) <= row.at(col) && row.at(col) <= run["interval"].at(1)
                );
            } else {
                assert_eq!(run["value"].number().to_bits(), row.at(col).to_bits());
            }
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
    let f = Fixture::new(
        "nonmonotone divider
.param supply=1
Vdd rail 0 {supply}
Rtop rail out {100+9000*(supply-1.25)*(supply-1.25)}
Rload out 0 1k
Vref ref 0 0.6
.op
.end",
    );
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
