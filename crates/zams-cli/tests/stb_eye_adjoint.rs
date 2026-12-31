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
const RC: &str = "Unit ramp driving a 100 ps RC
.option reltol=1e-6 vntol=1e-9
Vtx in 0 PWL(0 0 1n 0 1.1n 1 2n 1 2.1n 0 3n 0 3.1n 1)
R1 in rx 1k
C1 rx 0 100f
.tran 400p 4n
.end";
const RC_EYE: &[&str] = &[
    "eye",
    "test.sp",
    "--probe",
    "rx",
    "--ui",
    "1n",
    "--bits",
    "0101",
    "--threshold",
    ".45",
];

fn across_threads(deck: &str, args: &[&str]) -> String {
    let f = Fixture::new(deck);
    let run = |n| f.run(&[args, &["--format", "json", "--threads", n]].concat(), 0);
    let one = run("1");
    for n in ["4", "8"] {
        assert_eq!(one, run(n));
    }
    one
}

#[test]
fn eye_uses_lte_independently_of_the_print_grid() {
    // At k time constants after the start of a one-tau unit ramp.
    let ramp = |k: f64| 1. - (1. - (-1_f64).exp()) * (1. - k).exp();
    let height = 2. * ramp(5.) - ramp(15.);
    for tmax in ["", " 0 1p"] {
        let coarse = RC.replace("4n\n", &format!("4n{tmax}\n"));
        let fine = coarse.replace("400p", "1p");
        let values = across_threads(&coarse, RC_EYE);
        assert_eq!(values, across_threads(&fine, RC_EYE));
        let actual = json::parse(&values)["rows"].array()[0].at(0);
        assert!((actual - height).abs() < 1e-6, "{actual} vs {height}");
        let args = [RC_EYE, &["--sens", "R1,C1"]].concat();
        assert_eq!(across_threads(&coarse, &args), across_threads(&fine, &args));
    }
    let tiny = Fixture::new(&RC.replace("4n\n", "4n 0 1f\n"));
    rejected(&tiny, RC_EYE, 3, "transient step budget");
    rejected(
        &tiny,
        &[RC_EYE, &["--sens", "C1"]].concat(),
        3,
        "tape limit",
    );
}

// x^7 + x^6 + 1, starting with 0000001. The first 26 UIs alone
// need more accepted steps than fit on the five-section adjoint tape.
const PRBS7: &str = concat!(
    "0000001000001100001010001111001000101100111010100111110100001110",
    "001001001101101011011110110001101001011101110011001010101111111",
);

fn ladder(bits: &str, sections: usize, lossy: bool) -> String {
    use std::fmt::Write;

    let mut deck = String::from("Terminated ladder\nVtx in 0 PWL(0 0");
    for (i, pair) in bits.as_bytes().windows(2).enumerate() {
        if pair[0] != pair[1] {
            let t = i + 1;
            write!(
                deck,
                " {t}n {} {t}.05n {}",
                pair[0] as char, pair[1] as char
            )
            .unwrap();
        }
    }
    deck.push_str(")\nRs in n0 50\n");
    for i in 1..=sections {
        let next = if lossy { 'm' } else { 'n' };
        writeln!(deck, "L{i} n{} {next}{i} 1n", i - 1).unwrap();
        if lossy {
            writeln!(deck, "R{i} m{i} n{i} 1").unwrap();
        }
        writeln!(deck, "C{i} n{i} 0 0.4p").unwrap();
    }
    writeln!(deck, "Rt n{sections} 0 50\n.tran 20p {}n\n.end", bits.len()).unwrap();
    deck
}

#[test]
fn eye_streams_ringing_ladders_beyond_the_adjoint_tape() {
    // Independent RK4 integration of the inductor currents and capacitor
    // voltages at 0.125 ps. Halving from 0.25 ps changed heights by <1 nV.
    for (bits, sections, lossy, height, tol) in [
        (&PRBS7[..26], 5, true, 0.47574609, 3e-5),
        (PRBS7, 3, false, 0.49933739, 3e-4),
        (PRBS7, 10, true, 0.45447643, 1e-4),
    ] {
        let node = format!("n{sections}");
        let args = [
            "eye",
            "test.sp",
            "--probe",
            &node,
            "--ui",
            "1n",
            "--bits",
            bits,
            "--threshold",
            ".25",
            "--format",
            "json",
        ];
        let deck = ladder(bits, sections, lossy);
        let fixture = Fixture::new(&deck);
        let run = |threads| fixture.run(&[&args[..], &["--threads", threads]].concat(), 0);
        let one = run("1");
        assert_eq!(one, run("4"));
        let data = json::parse(&one);
        let row = &data["rows"].array()[0];
        assert!((row.at(0) - height).abs() < tol, "{one}");
        assert!((row.at(1) + row.at(2) - 1e-9).abs() < 1e-24, "{one}");
        if bits.len() == 26 {
            // No implicit loosening of the default LTE budget.
            let explicit = Fixture::new(&deck.replace("Rs in", ".option trtol=1\nRs in"));
            assert_eq!(one, explicit.run(&args, 0));
            assert!((row.at(2) - 2.751e-12).abs() < 2e-14, "{one}");
            assert!((row.at(3) - 2.717e-12).abs() < 2e-14, "{one}");
        }
    }
}

#[test]
fn eye_stream_and_tape_agree_on_all_four_metrics() {
    let bits = &PRBS7[..8];
    let deck = ladder(bits, 5, true);
    let args = [
        "eye",
        "test.sp",
        "--probe",
        "n5",
        "--ui",
        "1n",
        "--bits",
        bits,
        "--threshold",
        ".25",
    ];
    let values = json::parse(&across_threads(&deck, &args));
    let adjoint = json::parse(&across_threads(
        &deck,
        &[&args[..], &["--sens", "R1"]].concat(),
    ));
    for (i, name) in EYE_METRICS.iter().enumerate() {
        let row = &adjoint["rows"].array()[i];
        assert_eq!(row.array()[0].string(), *name);
        assert_eq!(
            row.at(1).to_bits(),
            values["rows"].array()[0].at(i).to_bits()
        );
    }
}

fn check_copies(args: &[&str], deck: &str, card: &str) {
    let (name, value) = card.split_once(' ').unwrap();
    let parallel = (1..=4)
        .map(|i| format!("{name}{i} {value}"))
        .collect::<Vec<_>>()
        .join("\n");
    let list = (1..=4)
        .map(|i| format!("{name}{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let run = |cards: &str, names: &str| {
        let src = deck.replace(card, cards);
        json::parse(&across_threads(&src, &[args, &["--sens", names]].concat()))
    };
    let single = run(&format!("{card} m=4"), name);
    let copies = run(&parallel, &list);
    assert_eq!(single["rows"].array().len(), 4);
    for row in single["rows"].array() {
        let group = copies["rows"]
            .array()
            .iter()
            .filter(|r| r.array()[0].string() == row.array()[0].string())
            .collect::<Vec<_>>();
        assert_eq!(group.len(), 4);
        assert_eq!(row.at(1), group[0].at(1));
        assert_eq!(row.at(4), group[0].at(4));
        for i in [5, 6] {
            assert_eq!(row.at(i), group.iter().map(|r| r.at(i)).sum::<f64>());
        }
    }
}

#[test]
fn eye_and_stb_sens_refer_to_one_card_for_parallel_devices() {
    check_copies(RC_EYE, &RC.replace("100f", "25f"), "C1 rx 0 25f");
    check_copies(
        RC_EYE,
        &RC.replace(".tran", "I1 0 rx 1u\n.tran"),
        "I1 0 rx 1u",
    );
    let amp = AMP.replace("{load}", "25p");
    for args in [&["stb", "test.sp"][..], &["stb", "test.sp", "--tian"]] {
        check_copies(args, &amp, "C3 out 0 25p");
    }
}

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
fn issue_1515_tian_uses_the_resolved_unity_bracket() {
    let csv = across_threads(
        "linear LDO loop
Gea 0 d2 0 fb 100u
Rd d2 0 124k
Cd d2 0 1.29p
Gp 0 out d2 0 0.0645
RL out 0 49.6
Resr out co 0.00211
Co co 0 0.128u
Vprobe out fbt 0
R1 fbt fb 50k
R2 fb 0 50k
Cfb fb 0 1p
.stb Vprobe dec 40 100 300meg
.end",
        &["stb", "test.sp", "--tian", "--sens", "Cd"],
    );
    let data = json::parse(&csv);
    let rows = data["rows"].array();
    let metric = |name| rows.iter().find(|r| r.array()[0].string() == name).unwrap();
    let unity = metric("unity_gain_hz");
    assert!((unity.at(1) - 451030.).abs() < 5.);
    assert!((unity.at(5) / -5.0836e16 - 1.).abs() < 2e-5);
    assert!((metric("phase_margin_deg").at(1) - 64.789).abs() < 0.001);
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
fn stb_sens_uses_spectre_dec_and_oct_density_without_extra_points() {
    let args = ["stb", "test.sp", "--sens", "R1"];
    let spectre = |grid: &str| {
        let circuit = AMP
            .lines()
            .skip(1)
            .take_while(|l| !l.starts_with(".stb"))
            .collect::<Vec<_>>()
            .join("\n");
        Fixture::new(&format!(
            "simulator lang=spice\n{circuit}\nsimulator lang=spectre\nss stb probe=Vloop start=100 stop=10M {grid}\n"
        ))
    };
    for (grid, card) in [("dec=40", "dec 40"), ("oct=12", "oct 12")] {
        let spice = Fixture::new(&AMP.replace("dec 40", card));
        assert_eq!(spectre(grid).run(&args, 0), spice.run(&args, 0));
    }
    for grid in ["dec=40 values=[123]", "log=100", "lin=100"] {
        rejected(&spectre(grid), &args, 3, "regular DEC or OCT");
    }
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
