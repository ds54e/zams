//! Exercise the opt-ins through the public binary and the result/2 envelope.
use crate::{
    json::{parse, Json},
    wave_a::Fixture,
};
use std::fs;

const RECTIFIER: &str = "Driven rectifier
V1 pump 0 sin(0.8 0.5 1048576)
D1 pump out diode
.model diode D(Is=1e-12 N=1)
R1 out 0 1k
C1 out 0 10p
.hb 1048576 31
.end
";

fn reject(f: &Fixture, args: &[&str], code: i32, message: &str) {
    let text = f.run(&[args, &["--json"]].concat(), code);
    let doc = parse(&text);
    assert_eq!(doc["schema"].string(), "zams.result/2");
    assert_eq!(doc["status"].string(), "ERROR");
    assert_eq!(doc["exit_code"].number(), f64::from(code));
    assert!(doc["runs"].array().is_empty(), "{text}");
    assert!(doc["artifacts"].array().is_empty(), "{text}");
    assert!(
        doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(message),
        "{text}"
    );
}

#[test]
fn coupled_newton_recycles_and_preserves_the_full_driven_spectrum() {
    let f = Fixture::new(RECTIFIER);
    let hb = ["hb", "test.sp", "--probe", "v(out)"];
    let standard = [&hb[..], &["--hb-precond", "standard"]].concat();
    let coupled = [&hb[..], &["--hb-precond", "coupled-gcrodr"]].concat();
    let baseline = f.run(&hb, 0);
    assert_eq!(baseline, f.run(&standard, 0));
    assert!(!f
        .run(&[&hb[..], &["--json"]].concat(), 0)
        .contains("hb_krylov"));

    let plain = parse(&f.run(&[&standard[..], &["--json"]].concat(), 0));
    let doc = f.deterministic(&coupled, 0);
    assert_eq!(doc["status"].string(), "PASS");
    assert_eq!(doc["summary"]["stability"].string(), "STABLE");
    let old = &plain["summary"]["hb_krylov"].array()[0];
    let new = &doc["summary"]["hb_krylov"].array()[0];
    assert_eq!(old["preconditioner"].string(), "standard");
    assert_eq!(old["recycled_vectors"].number(), 0.);
    assert_eq!(new["preconditioner"].string(), "coupled-gcrodr");
    assert!(new["recycled_vectors"].number() > 0.);
    assert!(new["iterations"].number() > 0.);
    assert!(new["matvecs"].number() < old["matvecs"].number());

    // The full table avoids the 20-row JSON preview. Compare complex peak
    // phasors so the phase of a nearly zero harmonic cannot dominate the error.
    let full = |args: &[&str]| parse(&f.run(&[args, &["--format", "json"]].concat(), 0));
    let a = full(&hb);
    let b = full(&coupled);
    let phasor = |r: &Json| {
        let (s, c) = r.at(5).to_radians().sin_cos();
        (r.at(4) * c, r.at(4) * s)
    };
    assert_eq!(a["rows"].array().len(), 32);
    assert_eq!(b["rows"].array().len(), 32);
    for (x, y) in a["rows"].array().iter().zip(b["rows"].array()) {
        assert_eq!(x.at(3), y.at(3));
        let ((xr, xi), (yr, yi)) = (phasor(x), phasor(y));
        assert!((xr - yr).hypot(xi - yi) < 1e-10);
        assert!((x.at(6) - y.at(6)).abs() < 1e-8);
    }
}

#[test]
fn linear_hb_keeps_direct_solves_and_orders_sweep_work_by_point() {
    let f = Fixture::new(
        "Stepped lowpass
.param rload=1k
.step param rload list 1k 2k 3k
V1 in 0 sin(0 1 1meg) ac 1
R1 in out {rload}
C1 out 0 10p
.hb 1meg 3
.end
",
    );
    let hb = [
        "hb",
        "test.sp",
        "--probe",
        "v(out)",
        "--hb-precond",
        "coupled-gcrodr",
    ];
    let doc = f.deterministic(&hb, 0);
    let work = doc["summary"]["hb_krylov"].array();
    assert_eq!(work.len(), 3);
    for (i, row) in work.iter().enumerate() {
        assert_eq!(row["point"].number(), i as f64);
        assert_eq!(row["corrections"].number(), 0.);
        assert_eq!(row["matvecs"].number(), 0.);
    }
    for mode in [
        ["--pac", "1.25meg"],
        ["--pxf", "1.25meg"],
        ["--pnoise", "37123"],
    ] {
        let doc = parse(&f.run(&[&hb[..], &mode, &["--json"]].concat(), 0));
        assert_eq!(doc["summary"]["hb_krylov"].array().len(), 3);
    }
}

#[test]
fn driven_hb_sp_uses_the_selected_orbit_solver() {
    let f = Fixture::new(
        "Driven network
P1 in 0 50
R1 in out 50
P2 out 0 50
I1 0 in sin(0 1m 1meg)
.hb 1meg 3
.end
",
    );
    let hb = ["hb", "test.sp", "--sp"];
    let coupled = [&hb[..], &["--hb-precond", "coupled-gcrodr"]].concat();
    assert_eq!(f.run(&hb, 0), f.run(&coupled, 0));
    let doc = parse(&f.run(&[&coupled[..], &["--json"]].concat(), 0));
    assert_eq!(doc["summary"]["hb_krylov"].array().len(), 1);
}

#[test]
fn preconditioner_rejects_bad_values_and_incompatible_hb_modes() {
    let f = Fixture::new(RECTIFIER);
    let hb = ["hb", "test.sp", "--hb-precond"];
    for extra in [
        &[][..],
        &["typo"],
        &["standard", "--hb-precond", "standard"],
        &["coupled-gcrodr", "--tones", "1meg,1.1meg"],
        &["standard", "--fund2", "2meg"],
        &["coupled-gcrodr", "--autonomous"],
        &["coupled-gcrodr", "--envelope"],
    ] {
        reject(&f, &[&hb[..], extra].concat(), 2, "--hb-precond");
    }
    let auto = Fixture::new(&RECTIFIER.replace(".hb 1048576 31", ".hb auto 1048576 31 V(out)"));
    reject(
        &auto,
        &[&hb[..], &["coupled-gcrodr"]].concat(),
        2,
        "driven single-tone",
    );
}

const NETWORK: &str = "[Version] 2.0
# GHz S RI R 50
[Number of Ports] 2
[Two-Port Data Order] 21_12
[Number of Frequencies] 2
[Reference] 25 100
[Network Data]
0 0 0 0.25 0 0.75 0 0 0
1 0 0 0 1.25 -0.5 0 0 0
[End]
";

#[test]
fn audit_grades_samples_and_projection_round_trips_order_phase_and_references() {
    let f = Fixture::new("");
    let path = f.0.join("in.s2p");
    fs::write(&path, NETWORK).unwrap();
    let audit = ["sp", "in.s2p", "--passivity", "audit"];
    let doc = f.deterministic(&audit, 1);
    assert_eq!(doc["status"].string(), "FAIL");
    assert_eq!(doc["summary"]["violation_count"].number(), 1.);
    assert_eq!(doc["summary"]["worst_freq_hz"].number(), 1e9);
    let check = &doc["checks"].array()[0];
    assert_eq!(check["kind"].string(), "passivity");
    assert_eq!(check["point"].number(), 1.);
    assert_eq!(check["value"].number(), 1.25);
    assert_eq!(check["max"].number(), 1.);
    assert!(doc["artifacts"].array().is_empty());
    let doc = f.deterministic(
        &[
            "sp",
            "in.s2p",
            "--passivity",
            "project",
            "--touchstone",
            "out.ts",
            "--margin",
            "0.125",
            "--max-delta",
            "0.375",
        ],
        0,
    );
    assert_eq!(doc["status"].string(), "PASS");
    assert_eq!(doc["summary"]["input_max_sigma"].number(), 1.25);
    assert_eq!(doc["summary"]["max_sigma"].number(), 0.875);
    assert_eq!(doc["summary"]["frobenius_delta"].number(), 0.375);
    assert_eq!(doc["checks"].array()[0]["max"].number(), 0.875);
    assert_eq!(doc["artifacts"].array()[0]["format"].string(), "ts");
    let rows = doc["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows[1].at(1), 0.875);
    assert_eq!(rows[1].at(3), 1.25);
    assert_eq!(fs::read_to_string(path).unwrap(), NETWORK);
    let text = fs::read_to_string(f.0.join("out.ts")).unwrap();
    let net = zams_solve::wide_touchstone::parse_touchstone(&text, Some(2)).unwrap();
    assert_eq!(net.references(), [25., 100.]);
    assert_eq!(net.samples()[0].s[1].re, 0.75);
    assert_eq!(net.samples()[1].s[1].re, -0.5);
    assert_eq!(net.samples()[1].s[2].im, 0.875);
    let csv = f.run(&["sp", "--passivity", "audit", "out.ts"], 0);
    assert!(csv.starts_with("frequency_hz,sigma_max,reciprocity_defect\n"));
    assert!(csv.contains("\n1000000000,0.875,"));
}

#[test]
fn wide_audit_accepts_256_ports_and_finds_gain_across_subunity_entries() {
    let f = Fixture::new("");
    // The leading 2x2 reciprocal block has one singular value of 1.5.
    let text = format!(
        "[Version] 2.0
# Hz S RI R 50
[Number of Ports] 256
[Number of Frequencies] 1
[Matrix Format] Lower
[Network Data]
0 .75 0 .75 0 .75 0{}
[End]
",
        " 0 0".repeat(256 * 257 / 2 - 3)
    );
    fs::write(f.0.join("wide.S256P"), text).unwrap();
    let doc = parse(&f.run(&["sp", "wide.S256P", "--passivity", "audit", "--json"], 1));
    assert_eq!(doc["summary"]["ports"].number(), 256.);
    assert!((doc["summary"]["max_sigma"].number() - 1.5).abs() < 1e-12);
    assert_eq!(doc["summary"]["max_reciprocity_defect"].number(), 0.);
    reject(
        &f,
        &["sp", "step", "wide.S256P", "--stop", "1n"],
        2,
        ".s64p",
    );
}

#[test]
fn matched_y_and_z_convert_to_s_without_spending_projection_budget() {
    let f = Fixture::new("");
    for (kind, value) in [("Y", 0.02), ("Z", 50.)] {
        let input = format!(
            "[Version] 2.0
# MHz {kind} RI R 50
[Number of Ports] 1
[Number of Frequencies] 1
[Network Data]
3 {value} 0
[End]
"
        );
        fs::write(f.0.join("matched.ts"), input).unwrap();
        let doc = parse(&f.run(
            &[
                "sp",
                "matched.ts",
                "--passivity",
                "project",
                "--touchstone",
                "out.s1p",
                "--max-delta",
                "0",
                "--json",
            ],
            0,
        ));
        assert_eq!(doc["summary"]["frobenius_delta"].number(), 0.);
        let rows = parse(&f.run(
            &["sp", "out.s1p", "--passivity", "audit", "--format", "json"],
            0,
        ));
        assert_eq!(rows["rows"].array()[0].at(0), 3e6);
        assert!(rows["rows"].array()[0].at(1) < 1e-14);
    }
}

#[test]
fn invalid_or_over_budget_projection_never_replaces_files() {
    let f = Fixture::new("");
    let input = f.0.join("input.ts");
    let output = f.0.join("saved.ts");
    fs::write(&input, NETWORK).unwrap();
    fs::write(&output, "previous").unwrap();
    let sp = ["sp", "input.ts", "--passivity"];
    for (extra, message) in [
        (&[][..], "--passivity"),
        (&["other"], "--passivity"),
        (&["audit", "--margin", "0"], "--margin"),
        (&["audit", "--touchstone", "saved.ts"], "--touchstone"),
        (&["project"], "--touchstone"),
        (&["audit", "--threads", "0"], "--threads"),
        (&["audit", "--start", "1"], "--start"),
        (&["audit", "--passivity", "project"], "--passivity"),
        (&["project", "--touchstone", "wrong.s3p"], ".s2p"),
    ] {
        reject(&f, &[&sp[..], extra].concat(), 2, message);
    }
    let project = [&sp[..], &["project", "--touchstone"]].concat();
    for (key, value) in [
        ("--margin", "-1"),
        ("--margin", "1"),
        ("--margin", "NaN"),
        ("--max-delta", "-1"),
        ("--max-delta", "inf"),
    ] {
        reject(
            &f,
            &[&project[..], &["saved.ts", key, value]].concat(),
            2,
            key,
        );
    }
    reject(
        &f,
        &[&project[..], &["saved.ts", "--max-delta", "0.01"]].concat(),
        4,
        "Frobenius",
    );
    reject(&f, &[&project[..], &["input.ts"]].concat(), 3, "overwrite");
    for dest in ["missing.ts/", "missing.ts/."] {
        reject(&f, &[&project[..], &[dest]].concat(), 6, "output filename");
        assert!(!f.0.join("missing.ts").exists());
    }
    #[cfg(unix)]
    {
        fs::hard_link(&input, f.0.join("alias.ts")).unwrap();
        reject(&f, &[&project[..], &["alias.ts"]].concat(), 3, "overwrite");
        std::os::unix::fs::symlink(&output, f.0.join("link.ts")).unwrap();
        reject(&f, &[&project[..], &["link.ts"]].concat(), 6, "symlink");
    }
    assert_eq!(fs::read_to_string(input).unwrap(), NETWORK);
    assert_eq!(fs::read_to_string(output).unwrap(), "previous");
    fs::write(f.0.join("bad.s1p"), NETWORK).unwrap();
    reject(
        &f,
        &["sp", "bad.s1p", "--passivity", "audit"],
        3,
        "port count",
    );
}

const BUCK: &str = "Buck envelope
Vdd vin 0 3.3
Vg gate 0 PULSE(3.3 0 125n 31.25n 31.25n 437.5n 1u)
Mp sw gate vin vin pmos w=20m l=1u
Mn sw gate 0 0 nmos w=20m l=1u
.model pmos pmos(level=1 vto=-0.65 kp=200u)
.model nmos nmos(level=1 vto=0.65 kp=200u)
L1 sw l 1u
R1 l out .065
C1 out 0 4.7u
Rload out 0 1
.tran 15.625n 100u
.end
";

#[test]
fn fixed_clock_buck_reports_only_resolved_cycles_and_matches_unskipped_voltages() {
    let f = Fixture::new(BUCK);
    let args = ["sim", "test.sp", "--probe", "v(out)", "--fixed-clock", "1u"];
    let doc = f.deterministic(&args, 0);
    let summary = &doc["summary"];
    assert_eq!(summary["probe"].string(), "v(out)");
    assert_eq!(summary["period_s"].number(), 1e-6);
    assert_eq!(summary["cycles"].number(), 100.);
    assert!(summary["strobes"].number() < 100.);
    assert!(summary["cycle_maps"].number() >= summary["strobes"].number());
    let cycles = |extra: &[&str]| {
        let csv = f.run(&[&args[..], extra].concat(), 0);
        assert!(csv.starts_with("cycle,time_s,start_v,end_v,min_v,max_v,scaled_lte\n"));
        csv.lines()
            .skip(1)
            .map(|row| {
                row.split(',')
                    .map(|x| x.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let full = cycles(&["--max-skip-cycles", "1", "--method", "trbdf2"]);
    assert_eq!(full.len(), 100);
    let sampled = cycles(&["--json-out", "env.json"]);
    let file = parse(&fs::read_to_string(f.0.join("env.json")).unwrap());
    assert_eq!(
        file["runs"].array()[0]["table"]["rows"].array().len(),
        sampled.len()
    );
    assert_eq!(sampled.len() as f64, summary["strobes"].number());
    assert_eq!(sampled[0][0], 0.);
    assert_eq!(sampled.last().unwrap()[0], 99.);
    assert!(sampled.windows(2).all(|pair| pair[0][0] < pair[1][0]));
    for row in sampled {
        let reference = &full[row[0] as usize];
        assert_eq!(row[1], reference[1]);
        assert!((0.0..=1.0).contains(&row[6]));
        assert!(row[4] <= row[2].min(row[3]) && row[5] >= row[2].max(row[3]));
        for i in 2..=5 {
            assert!(
                (row[i] - reference[i]).abs() < 1e-3,
                "{row:?} vs {reference:?}"
            );
        }
    }
}

#[test]
fn fixed_clock_rejects_incompatible_outputs_and_partial_periods() {
    let f = Fixture::new(BUCK);
    let sim = ["sim", "test.sp", "--probe", "v(out)", "--fixed-clock"];
    for (extra, code, message) in [
        (&["0"][..], 2, "--fixed-clock"),
        (&["NaN"], 2, "--fixed-clock"),
        (&["3u"], 3, "whole number"),
        (&["1u", "--method", "gear"], 2, "--method"),
        (&["1u", "--clock-period", "1u"], 2, "--clock-period"),
        (&["1u", "--max-skip-cycles", "0"], 2, "--max-skip-cycles"),
        (&["1u", "--max-skip-cycles", "1.5"], 2, "--max-skip-cycles"),
        (&["1u", "--wave-out", "bad.zwf"], 2, "--wave-out"),
        (&["1u", "--noise-seed", "42"], 2, "--noise-seed"),
    ] {
        reject(&f, &[&sim[..], extra].concat(), code, message);
    }
    assert!(!f.0.join("bad.zwf").exists());
    let args = ["sim", "test.sp", "--fixed-clock", "1u"];
    reject(&f, &args, 2, "--probe");
    for (label, code, message) in [
        ("i(Vdd)", 2, "voltage probe"),
        ("v(0)", 3, "non-ground"),
        ("v(bad)", 3, "unknown probe"),
    ] {
        reject(
            &f,
            &[&args[..], &["--probe", label]].concat(),
            code,
            message,
        );
    }
    let measured =
        Fixture::new(&BUCK.replace(".end", ".meas tran sample FIND v(out) AT=15u\n.end"));
    reject(&measured, &[&sim[..], &["1u"]].concat(), 3, ".meas");
    let load = "Rload out 0 1";
    let with_include = Fixture::new(&BUCK.replace(load, ".include load.csv"));
    let input = with_include.0.join("load.csv");
    fs::write(&input, load).unwrap();
    reject(
        &with_include,
        &[&sim[..], &["1u", "-o", "load.csv"]].concat(),
        6,
        "overwrite",
    );
    assert_eq!(fs::read_to_string(input).unwrap(), load);
}
