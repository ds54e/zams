//! Exercise the public commands, including fresh forward-only solves on both
//! sides of every card perturbation. No solver internals are used as oracles.
#[path = "support/wave_a.rs"]
mod support;
use std::collections::BTreeMap;
use support::{json, Fixture};

const AMP: &str = include_str!("../examples/stb_feedback.sp");
const LINK: &str = include_str!("../examples/eye_link.sp");
const CMOS: &str = include_str!("../examples/eye_cmos.sp");
const EYE_METRICS: &[&str] = &[
    "eye_height_v",
    "eye_width_s",
    "peak_to_peak_jitter_s",
    "dcd_s",
];
const EYE: &[&str] = &[
    "eye",
    "test.sp",
    "--probe",
    "v(rx)",
    "--ui",
    "500p",
    "--bits",
    "011010",
    "--threshold",
    "0.39",
];

fn forward(fixture: &Fixture, args: &[&str], key: &str, value: f64) -> BTreeMap<String, f64> {
    let set = format!("{key}={value:e}");
    let csv = fixture.run(&[args, &["--set", &set, "--threads", "1"]].concat(), 0);
    let mut lines = csv.lines();
    let columns = lines.next().unwrap();
    let mut readings = BTreeMap::new();
    for row in lines {
        for (name, field) in columns.split(',').zip(row.split(',')) {
            if !field.is_empty() {
                readings.insert(name.to_owned(), field.parse().unwrap());
            }
        }
    }
    readings
}

fn verify(
    fixture: &Fixture,
    args: &[&str],
    grid: &[&str],
    metrics: &[&str],
    params: [(&str, &str, f64); 2],
) {
    let list = params.map(|(name, _, _)| name).join(",");
    let request = [args, &["--sens", &list]].concat();
    let run = |n| {
        fixture.run(
            &[&request[..], &["--format", "json", "--threads", n]].concat(),
            0,
        )
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    let data = json::parse(&one);
    let rows = data["rows"].array();
    assert_eq!(rows.len(), metrics.len() * params.len());
    let csv = fixture.run(&request, 0);
    assert!(csv.starts_with("metric,value,rank,parameter,nominal,sensitivity,normalized"));
    assert_eq!(csv.lines().count(), rows.len() + 1);
    let unified = fixture.deterministic(&request, 0);
    assert_eq!(
        unified["runs"].array()[0]["table"]["rows"].array().len(),
        rows.len()
    );

    let plain = [args, grid].concat();
    for (name, key, nominal) in params {
        let h = nominal * 1e-4;
        let plus = forward(fixture, &plain, key, nominal + h);
        let minus = forward(fixture, &plain, key, nominal - h);
        for &metric in metrics {
            let pair: Vec<_> = rows
                .iter()
                .map(|row| row.array())
                .filter(|row| row[0].string() == metric)
                .collect();
            assert_eq!(pair.len(), 2);
            assert_eq!([pair[0][2].number(), pair[1][2].number()], [1., 2.]);
            assert!(pair[0][6].number().abs() >= pair[1][6].number().abs());
            let row = pair.iter().find(|row| row[3].string() == name).unwrap();
            let value = row[1].number();
            let p = row[4].number();
            let sensitivity = row[5].number();
            assert!((p / nominal - 1.).abs() < 1e-12);
            assert_eq!(row[6].number(), p * sensitivity);
            let midpoint = (plus[metric] + minus[metric]) * 0.5;
            assert!(
                (value / midpoint - 1.).abs() < 1e-6,
                "{metric} {value} vs {midpoint}"
            );
            let fd = (plus[metric] - minus[metric]) / (2. * h);
            let relative = ((sensitivity - fd) / fd).abs();
            assert!(
                relative <= 1e-3,
                "{metric}/{name}: adjoint {sensitivity:e}, FD {fd:e}, relative error {relative:e}"
            );
        }
    }
}

#[test]
fn stb_moving_margins_match_ordinary_directed_and_tian_sweeps() {
    // The ordinary STB trace interpolates its grid crossings. Resolve both
    // with an independent dense band, separate from the .stb search grid.
    let f = Fixture::new(AMP);
    for args in [&["stb", "test.sp"][..], &["stb", "test.sp", "--tian"]] {
        verify(
            &f,
            args,
            &["--start", "100k", "--stop", "900k", "--points", "8193"],
            &[
                "phase_margin_deg",
                "gain_margin_db",
                "unity_gain_hz",
                "phase_crossing_hz",
            ],
            [("C3", "load", 100e-12), ("C1", "dominant", 10e-9)],
        );
    }
}

#[test]
fn stb_explicit_probe_and_log_band_work_without_a_card() {
    let args = &["stb", "test.sp", "--sens", "C1,C3", "--format", "json"][..];
    let expected = Fixture::new(AMP).run(args, 0);
    let manual = Fixture::new(&AMP.replace(".stb Vloop dec 40 100 10meg", ""));
    let band = &[
        "--probe", "Vloop", "--start", "100", "--stop", "10meg", "--points", "201",
    ];
    assert_eq!(manual.run(&[args, band].concat(), 0), expected);
}

#[test]
fn eye_aperture_and_jitter_match_perturbed_driver_and_load() {
    let f = Fixture::new(LINK);
    verify(
        &f,
        EYE,
        &[],
        EYE_METRICS,
        [("Rdrv", "driver", 65.), ("Cload", "load", 1.4e-12)],
    );
}

#[test]
fn eye_cmos_width_and_threshold_keep_dc_bias_on_an_inductive_link() {
    let args = &[
        "eye",
        "test.sp",
        "--probe",
        "rx",
        "--ui",
        "128p",
        "--bits",
        "011010",
        "--threshold",
        "0.39",
        "--sample-phase",
        "106p",
    ][..];
    verify(
        &Fixture::new(CMOS),
        args,
        &[],
        EYE_METRICS,
        [("Mn.w", "width", 32e-6), ("Mn.vto", "vtn", 0.32)],
    );
    let forced = Fixture::new(&CMOS.replace("1.2n", "1.2n ic=0"));
    rejected(
        &forced,
        &[args, &["--sens", "Mn.w"]].concat(),
        3,
        "DC initialization",
    );
}

#[test]
fn eye_preserves_tied_limiting_samples_and_input_order() {
    let f = Fixture::new(
        "Tied rails
Vdata data 0 PWL(0 0 .125 0 .375 1 1.125 1 1.375 0 2.125 0 2.375 1 3.125 1 3.375 0)
Vaux aux 0 PWL(0 0 1.75 0 2 1 2.75 1 3 -2)
G1 0 out aux 0 1
G2 out 0 aux 0 1
Rcopy data out 1
.tran .0625 4
.end
",
    );
    let report = f.run(
        &[
            "eye",
            "test.sp",
            "--probe",
            "out",
            "--ui",
            "1",
            "--bits",
            "1010",
            "--threshold",
            ".375",
            "--sample-phase",
            ".625",
            "--sens",
            "G2,G1",
            "--format",
            "json",
        ],
        0,
    );
    let data = json::parse(&report);
    let heights: Vec<_> = data["rows"]
        .array()
        .iter()
        .map(|row| row.array())
        .filter(|row| row[0].string() == "eye_height_v")
        .collect();
    assert_eq!(heights.len(), 8);
    for row in heights {
        let sign = if row[3].string() == "G2" { -1. } else { 1. };
        assert_eq!(row[2].number(), if sign < 0. { 1. } else { 2. });
        let aux = [0., 0., 1., -2.];
        let slope = aux[row[7].number() as usize] - aux[row[8].number() as usize];
        assert!((row[5].number() - sign * slope).abs() < 1e-12);
    }
}

fn rejected(fixture: &Fixture, args: &[&str], code: i32, reason: &str) {
    let text = fixture.run(&[args, &["--json"]].concat(), code);
    let doc = json::parse(&text);
    assert_eq!(doc["status"].string(), "ERROR");
    assert!(doc["runs"].array().is_empty(), "{text}");
    assert!(
        doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(reason),
        "{text}"
    );
}

#[test]
fn stb_sens_rejects_incompatible_modes_and_unresolved_loops() {
    let f = Fixture::new(AMP);
    let request = &["stb", "test.sp", "--sens", "C1"][..];
    for incompatible in [
        &["--fra"][..],
        &["--loops"],
        &["--periodic"],
        &["--diff-probes", "Vloop,Vn"],
        &["--raw-out", "forbidden.raw"],
    ] {
        rejected(&f, &[request, incompatible].concat(), 2, "one manual");
    }
    assert!(!f.0.join("forbidden.raw").exists());
    for (arg, message) in [
        ("C1,c1", "duplicate"),
        ("Vloop,Vloop.dc", "duplicate"),
        ("C1,", "nonempty"),
        ("C1,Rmissing", "rmissing"),
    ] {
        rejected(&f, &["stb", "test.sp", "--sens", arg], 3, message);
    }
    for (change, message) in [
        (AMP.replace("dec 40", "lin 40"), "logarithmic"),
        (AMP.replace("10meg", "500k"), "missing Phase crossing"),
        (AMP.replace("out ret 0", "out ret 1"), "zero"),
        // The probe still sees positive margins, but the full circuit is unstable.
        (
            AMP.replace(".end", "Chidden grow 0 1n\nGhidden 0 grow grow 0 1m\n.end"),
            "unstable or marginal",
        ),
    ] {
        rejected(&Fixture::new(&change), request, 3, message);
    }
}

#[test]
fn eye_sens_rejects_unsupported_and_invalid_inputs_without_rows() {
    let f = Fixture::new(LINK);
    let request = [EYE, &["--sens", "Rdrv"]].concat();
    for (from, to, reason) in [
        ("v(rx)", "v(rx,mid)", "single"),
        ("v(rx)", "v(unknown)", "unknown"),
        ("500p", "0", "positive"),
        ("500p", "1n", "full --bits"),
        ("011010", "0101x0", "binary"),
        ("011010", "000000", "both bit labels"),
        ("0.39", "2", "missing rising"),
        ("Rdrv", "Rdrv,,Cload", "nonempty"),
        ("Rdrv", "Rdrv,rdrv", "duplicate"),
        ("Rdrv", "Rmissing", "rmissing"),
    ] {
        let mut bad = request.clone();
        let k = bad.iter().position(|&s| s == from).unwrap();
        bad[k] = to;
        rejected(&f, &bad, 3, reason);
    }
    rejected(
        &f,
        &[&request[..], &["--sample-phase", "500p"]].concat(),
        3,
        "sample-phase",
    );
    rejected(
        &f,
        &[&request[..], &["--cdr", "pll"]].concat(),
        2,
        "unknown option",
    );
    let uic = Fixture::new(&LINK.replace("2p 3n", "2p 3n uic"));
    rejected(&uic, &request, 3, "DC initialization");
    let trap = Fixture::new(&LINK.replace(".option", ".option method=trap"));
    rejected(&trap, &request, 3, "TR-BDF2");
    // The second corner closes the eye. Do not publish even the good corner.
    rejected(
        &f,
        &[
            &request[..],
            &["--set", "driver=65,10000", "--threads", "4"],
        ]
        .concat(),
        3,
        "closed eye",
    );
}
