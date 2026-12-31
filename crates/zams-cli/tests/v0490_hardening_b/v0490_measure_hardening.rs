//! Measurement oracles on explicit binary64 samples and through the deck runner.
#![forbid(unsafe_code)]

use crate::{
    cold_cli::Bench,
    json::{self, Json},
};
use std::fs::File;
use zams_cli::xwf2::Writer;

fn check_parity(serial: &str, parallel: &str) -> Json {
    // Both result/2 envelopes record the actual worker count. Compare
    // every other byte, including the complete measurement payload.
    let report = json::parse(serial);
    assert_eq!(report["provenance"]["threads"].number(), 1.);
    assert_eq!(json::parse(parallel)["provenance"]["threads"].number(), 4.);
    assert_eq!(
        serial.replacen(r#""threads":1}"#, r#""threads":4}"#, 1),
        parallel
    );
    report
}

fn run_at_both_thread_counts(b: &Bench, args: &[&str]) -> Json {
    let run = |n: &str| {
        let out = b
            .command(args)
            .args(["--threads", n, "--json"])
            .env("RAYON_NUM_THREADS", n)
            .output()
            .unwrap();
        assert!(out.status.success(), "{args:?}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    check_parity(&run("1"), &run("4"))
}

fn waveform(rows: &[[f64; 3]]) -> Bench {
    waveform_with("v(b)", rows)
}

fn waveform_with(second: &str, rows: &[[f64; 3]]) -> Bench {
    let b = Bench::new();
    let mut w = Writer::new(
        File::create(b.0.join("grid.zwf")).unwrap(),
        &["time_s".into(), "v(a)".into(), second.into()],
    )
    .unwrap();
    for row in rows {
        w.row(row).unwrap();
    }
    w.finish().unwrap();
    b
}

fn check_wave(b: &Bench, op: &str, expected: Option<f64>) {
    let card = format!("tran m {op}");
    let args = ["wave", "meas", "grid.zwf", "--meas", &card, "--json"];
    let out = b.run(&args, expected.is_some());
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let value = &doc["summary"]["measurements"]["m"];
    if let Some(want) = expected {
        assert_eq!(
            value.number().to_bits(),
            want.to_bits(),
            "{card}: {value:?}"
        );
    } else {
        assert_eq!(out.status.code(), Some(5), "{card}: {doc:?}");
        assert!(matches!(value, Json::Null), "{card}: {doc:?}");
        assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    }
}

#[test]
fn vertical_when_uses_the_later_of_from_and_td() {
    let b = waveform(&[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [2., 1., 0.]]);
    let adjacent = 1_f64.next_up();
    for (limit, expected) in [(adjacent, Some(adjacent)), (adjacent.next_up(), None)] {
        check_wave(&b, &format!("when v(a)=.5 from={limit} td=0"), expected);
        check_wave(&b, &format!("when v(a)=.5 td={limit} from=0"), expected);
    }
}

#[test]
fn vertical_pwl_steps_at_inclusive_measurement_limits() {
    let b = Bench::new();
    for (time, unit) in [(5, "u"), (6, "u"), (3, "n")] {
        let edge = format!("{time}{unit}");
        b.deck(&format!(
            "V1 x 0 PWL(0 0 {edge} 0 {edge} 1 10{unit} 1 10{unit} 0 15{unit} 0 15{unit} 1)
R1 x 0 1k
.tran 0.1{unit} 20{unit}
.meas tran rise WHEN v(x)=0.5 RISE=1 TD={edge}
.meas tran delay TRIG AT={edge} TARG v(x) VAL=0.5 RISE=1 TD={edge}
.meas tran low MIN v(x) FROM={edge} TO=8{unit}
.meas tran high MAX v(x) TO={edge}
.meas tran last WHEN v(x)=0.5 RISE=1 TO={edge}"
        ));
        let report = run_at_both_thread_counts(&b, &["case.sp"]);
        let m = &report["runs"].array()[0]["measurements"];
        let expected = f64::from(time) * if unit == "u" { 1e-6 } else { 1e-9 };
        for name in ["rise", "last"] {
            assert!(
                (m[name].number() - expected).abs() <= f64::EPSILON * expected,
                "{m:?}"
            );
        }
        assert_eq!(m["delay"].number(), 0.);
        assert_eq!(m["low"].number(), 0.);
        assert_eq!(m["high"].number(), 1.);
    }
    let b = waveform(&[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [2., 1., 0.]]);
    let after = 1_f64.next_up().next_up();
    let before = 1_f64.next_down().next_down();
    check_wave(&b, &format!("when v(a)=.5 td={after}"), None);
    check_wave(&b, &format!("when v(a)=.5 to={before}"), None);
    check_wave(&b, &format!("min v(a) from={after}"), Some(1.));
    check_wave(&b, &format!("max v(a) to={before}"), Some(0.));
}

#[test]
fn issue_2130_pulse_bias_uses_the_deck_print_step() {
    let b = Bench::new();
    for (source, bias) in [
        ("PULSE(0 1 -5n)", 0.125),
        ("PULSE(0 1 -5n 0 0 50n 100n)", 0.125),
        ("PULSE(0 1 -5n 20n 20n 50n 100n)", 0.125),
        ("DC 0.8 PULSE(0 1 -5n)", 0.4),
    ] {
        b.deck(&format!(
            "V1 a 0 {source}
R1 a b 1k
R2 b 0 1k
V2 c 0 0
R3 c 0 1k
.op
.dc V2 0 1 0.5
.param dt=20n
.tran {{dt}} 200n
.meas dc bias find v(b) at=0.5
.meas tran start find v(b) at=0"
        ));
        let batch = run_at_both_thread_counts(&b, &["case.sp"]);
        let runs = batch["runs"].array();
        assert_eq!(runs.len(), 3);
        assert_eq!(runs[1]["measurements"]["bias"].number(), bias, "{source}");
        assert_eq!(runs[2]["measurements"]["start"].number(), 0.125);
        for (i, args) in [
            (0, &["op", "case.sp"][..]),
            (1, &["dc", "case.sp", "--probe", "v(b)"][..]),
        ] {
            let single = run_at_both_thread_counts(&b, args);
            for run in [&runs[i], &single["runs"].array()[0]] {
                let table = &run["table"];
                let col = table["columns"]
                    .array()
                    .iter()
                    .position(|c| c["name"].string() == "v(b)")
                    .unwrap();
                for row in table["rows"].array() {
                    assert_eq!(row.at(col), bias, "{source}");
                }
            }
        }
    }
}

#[test]
fn issue_2130_small_signal_analyses_share_the_diode_bias() {
    let b = Bench::new();
    let solve = |dc: &str| {
        b.deck(&format!(
            "V1 a 0 {dc} PULSE(0 1 -5n) AC 1
R1 a b 1k
D1 b 0 dm
.model dm d(is=1e-8)
P1 b 0 z0=1meg
.sp lin 2 1k 2k 0
.op
.ac lin 2 1k 2k
.tf v(b) V1
.noise V(b) V1 lin 2 1k 2k
.tran 20n 200n
.save v(b)"
        ));
        let batch = run_at_both_thread_counts(&b, &["case.sp", "-o", "bias.csv"]);
        let runs = batch["runs"].array();
        let gain = runs[2]["table"]["rows"].array()[0].at(1);
        assert_eq!(gain, runs[3]["results"]["gain"].number());
        let ac = run_at_both_thread_counts(&b, &["ac", "case.sp", "--probe", "v(b)"]);
        assert_eq!(
            gain,
            ac["runs"].array()[0]["table"]["rows"].array()[0].at(1)
        );
        // The batch JSON omits the SP matrix. Compare every CSV column.
        let csv = b.text("bias.csv");
        assert!(csv.contains("real(s_1_1)") && csv.contains("output_psd"));
        csv
    };
    assert_eq!(solve(""), solve("DC 0.25"));
}

#[test]
fn issue_2130_periodic_analyses_use_the_same_pulse_edges_as_standalone() {
    let b = Bench::new();
    let deck = |card: &str| {
        b.deck(&format!(
            "V1 a 0 PULSE(0 1 -5n 0 0 50n 100n)
R1 a b 1k
R2 b 0 1k
{card}
.tran 20n 200n
.save v(b)"
        ));
    };
    // Standalone PSS uses shooting. Integrate its piecewise linear waveform
    // over a full period to compare with the zero harmonic of batch PSS.
    deck("");
    run_at_both_thread_counts(
        &b,
        &[
            "pss",
            "case.sp",
            "--period",
            "100n",
            "--probe",
            "v(b)",
            "-o",
            "cycle.json",
        ],
    );
    let cycle = json::parse(&b.text("cycle.json"));
    let samples = cycle["runs"].array()[0]["table"]["rows"].array();
    let mean: f64 = samples
        .windows(2)
        .map(|w| (w[1].at(0) - w[0].at(0)) * (w[0].at(1) + w[1].at(1)) * 0.5 / 100e-9)
        .sum();
    // The 20 ns default rise and fall add 20 ns to the 50 ns plateau.
    assert!((mean - 0.35).abs() < 1e-14);

    deck(".hb 10meg 5");
    let hb = run_at_both_thread_counts(&b, &["hb", "case.sp", "--probe", "v(b)"]);
    let reference = hb["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(reference.len(), 6);
    // Solve separately so the second analysis cannot reuse the first orbit.
    for (analysis, card) in [("pss", ".pss fund=10meg harms=5"), ("hb", ".hb 10meg 5")] {
        deck(card);
        let batch = run_at_both_thread_counts(&b, &["case.sp"]);
        let run = &batch["runs"].array()[0];
        assert_eq!(run["analysis"].string(), analysis);
        let rows = run["table"]["rows"].array();
        assert_eq!(rows.len(), reference.len());
        assert!((rows[0].at(4) - mean).abs() < 1e-14, "{analysis}: {rows:?}");
        for (row, want) in rows.iter().zip(reference) {
            for col in 1..=6 {
                assert_eq!(
                    row.at(col).to_bits(),
                    want.at(col).to_bits(),
                    "{analysis}: {row:?}"
                );
            }
        }
    }
}

#[test]
fn issue_2130_borrowing_timing_keeps_uic_and_trials_local() {
    let b = Bench::new();
    for (option, trials) in [("", 1), (" monte=2", 2)] {
        b.deck(&format!(
            "V1 a 0 PULSE(0 1 -5n)
R1 a b 1k
R2 b 0 1k
V2 c 0 0
R3 c 0 1k
.op
.dc V2 0 1 0.5{option}
.tran 20n 200n uic monte=3
.meas dc bias find v(b) at=0.5
.save v(b)"
        ));
        let batch = run_at_both_thread_counts(&b, &["case.sp"]);
        let runs = batch["runs"].array();
        assert_eq!(runs.len(), 1 + trials + 3);
        assert_eq!(runs[0]["analysis"].string(), "op");
        assert_eq!(runs[0]["table"]["rows"].array()[0].at(0), 0.125);
        for (i, run) in runs[1..=trials].iter().enumerate() {
            assert_eq!(run["analysis"].string(), "dc");
            assert_eq!(run["measurements"]["bias"].number(), 0.125);
            if trials > 1 {
                assert_eq!(run["coordinates"]["monte"].number(), i as f64);
            }
        }
        for (i, run) in runs[1 + trials..].iter().enumerate() {
            assert_eq!(run["analysis"].string(), "tran");
            assert_eq!(run["coordinates"]["monte"].number(), i as f64);
        }
    }
}

#[test]
fn issue_2138_ac_when_requires_a_scalar_threshold() {
    let b = Bench::new();
    let deck = |probe, target| {
        b.deck(&format!(
            "V1 b 0 DC 0 AC 1
R1 b a 1k
C1 a 0 1u
.ac lin 2 1 1k
.meas ac f when {probe}='{target}'"
        ))
    };
    // Only DC and transient WHEN expressions can depend on another probe.
    for (probe, target, diagnostic) in [
        (
            "vdb(a)",
            "vdb(b)-3",
            "invalid function vdb or argument count",
        ),
        ("v(a)", "v(b)*0.5", "expected constant expression"),
    ] {
        deck(probe, target);
        let out = b.run(&["case.sp"], false);
        assert_eq!(out.status.code(), Some(3));
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains(diagnostic), "{err}");
    }
    let crossing = |target| {
        deck("vdb(a)", target);
        let report = run_at_both_thread_counts(&b, &["case.sp"]);
        report["runs"].array()[0]["measurements"]["f"].number()
    };
    assert_eq!(crossing("0-3"), crossing("-3"));
}

#[test]
fn issue_2138_dc_counts_arrivals_after_terminal_cancellation() {
    let b = Bench::new();
    // The sense voltage starts on the level, rises back to it at k=2 and
    // falls back at k=4. The common mode must not add an initial crossing.
    b.deck(
        "V1 k 0 0
Vbus bus 0 12
Vx x 0 51m
Vy y 0 50e-18
B1 s bus v='50m-10m*v(k)*(v(k)-2)*(v(k)-4)'
R1 s bus 1k
.dc V1 0 4 1
.meas dc fixed when v(s,bus)=50m fall=1
.meas dc moving when v(x)='v(s,bus)+1m' rise=1
.meas dc offset when v(x)='v(s)-12+1m' rise=1
.meas dc scaled when v(y)='1e-15*v(s,bus)' rise=1
.meas dc found find v(k) when v(x)='v(s,bus)+1m' rise=1
.meas dc span trig v(s,bus) val=50m rise=1 targ v(s,bus) val=50m fall=1",
    );
    for args in [&["case.sp"][..], &["dc", "case.sp", "--probe", "v(k)"][..]] {
        let doc = run_at_both_thread_counts(&b, args);
        let values = &doc["runs"].array()[0]["measurements"];
        for name in ["fixed", "moving", "offset", "scaled", "found"] {
            assert_eq!(values[name].number(), 4., "{values:?}");
        }
        assert_eq!(values["span"].number(), 2.);
    }
}

#[test]
fn issue_2138_control_keeps_terminal_scales_for_late_limits_and_dc_vectors() {
    let b = Bench::new();
    b.deck(
        "V1 k 0 SIN(0 1 1meg)
Vbus bus 0 12
Vx x 0 51m
B1 s bus v='50m-10m*v(k)*(v(k)-2)*(v(k)-4)'
R1 s bus 1k
.dc V1 0 4 1
.tran 10n 3u
.control
run
let lev = 0.05
meas tran late when v(s,bus)=lev fall=1
meas tran direct when v(s,bus)=50m fall=1
setplot dc1
meas dc fixed when v(s,bus)=50m fall=1
meas dc moving when v(x)='v(s,bus)+1m' rise=1
.endc",
    );
    let doc = run_at_both_thread_counts(&b, &["case.sp"]);
    let runs = doc["runs"].array();
    let dc = &runs[0]["measurements"];
    assert_eq!(dc["fixed"].number(), 4.);
    assert_eq!(dc["moving"].number(), 4.);
    let tran = &runs[1]["measurements"];
    let direct = tran["direct"].number();
    assert!((direct - 1e-6).abs() < 1e-10);
    assert_eq!(tran["late"].number().to_bits(), direct.to_bits());
}

#[test]
fn issue_2138_sense_crossings_are_independent_of_common_mode() {
    let b = Bench::new();
    for supply in [0, 12] {
        b.deck(&format!(
            "Vbus bus 0 {supply}
Vi s bus SIN(50m -25m 1meg)
Vx x 0 51m
R1 s bus 1k
.tran 10n 3u
.meas tran f1 when v(s,bus)=50m fall=1
.meas tran moving when v(x)='v(s,bus)+1m' rise=1
.meas tran offset when v(x)='v(s)-{supply}+1m' rise=1
.meas tran td trig v(s,bus) val=50m rise=1 targ v(s,bus) val=50m fall=1"
        ));
        let doc = run_at_both_thread_counts(
            &b,
            &[
                "sim",
                "case.sp",
                "--probe",
                "v(s),v(bus),v(x)",
                "--wave-grid",
                "accepted",
                "--wave-out",
                "grid.zwf",
            ],
        );
        let values = &doc["runs"].array()[0]["measurements"];
        assert!((values["f1"].number() - 1e-6).abs() < 1e-12, "{values:?}");
        assert!((values["td"].number() - 5e-7).abs() < 1e-12, "{values:?}");
        check_wave(&b, "when v(s,bus)=50m fall=1", Some(values["f1"].number()));
        let moving = values["moving"].number();
        assert!((moving - 1e-6).abs() < 1e-12, "{values:?}");
        check_wave(&b, "when v(x)='v(s,bus)+1m' rise=1", Some(moving));
        let offset = values["offset"].number();
        assert_eq!(offset.to_bits(), moving.to_bits(), "{values:?}");
        check_wave(
            &b,
            &format!("when v(x)='v(s)-{supply}+1m' rise=1"),
            Some(offset),
        );
    }
}

#[test]
fn issue_2138_moving_threshold_retains_resolvable_early_crossings() {
    let level = 0.4_f64;
    let offset = |steps: u64| f64::from_bits(level.to_bits() + steps);
    let below = f64::from_bits(level.to_bits() - 17);
    let dt = 2_f64.powi(-72);
    let b = waveform(&[
        [0., level, level],
        [0., level, offset(16)],
        [dt, offset(17), level],
        [2. * dt, below, level],
        [3. * dt, offset(17), level],
    ]);
    for op in ["when v(a)=v(b) rise=1", "when v(a,b)=0 rise=1"] {
        check_wave(&b, op, Some(2.5 * dt));
    }
    check_wave(&b, "find v(a) when v(a)=v(b) rise=1", Some(level));
    check_wave(&b, "when v(a)=v(b) rise=2", None);
}

#[test]
fn issue_1485_comparator_counts_the_first_full_period_at_one_and_four_threads() {
    let b = Bench::new();
    let deck = "* CMOS comparator, sine input around the 1.5 V reference, .ic on the output
.model n nmos level=1 vto=0.5 kp=170u lambda=0.08 gamma=0.45 phi=0.8 tox=7.6n cgso=0.24n cgdo=0.24n
.model p pmos level=1 vto=-0.6 kp=58u lambda=0.1 gamma=0.4 phi=0.8 tox=7.6n cgso=0.24n cgdo=0.24n
Vdd vdd 0 3
Vb nb 0 0.8
Vr r 0 1.5
Vi i 0 SIN(1.5 0.5 1meg)
M5 t nb 0 0 n w=20u l=1u
M1 x r t 0 n w=20u l=0.5u
M2 y i t 0 n w=20u l=0.5u
M3 x x vdd vdd p w=10u l=0.5u
M4 y x vdd vdd p w=10u l=0.5u
M6 z y vdd vdd p w=20u l=0.5u
M7 z y 0 0 n w=5u l=0.5u
M8 o z vdd vdd p w=20u l=0.5u
M9 o z 0 0 n w=10u l=0.5u
CL o 0 100f
.ic v(o)=0.4
.tran 20n 5u
.meas tran r1 when v(i)=1.5 rise=1
.meas tran r2 when v(i)=1.5 rise=2
.meas tran td trig v(i) val=1.5 rise=1 targ v(o) val=1.5 rise=2
.end
";
    std::fs::write(b.0.join("case.sp"), deck).unwrap();
    let run = |threads| {
        b.ok(&[
            "sim",
            "case.sp",
            "--threads",
            threads,
            "--probe",
            "v(i),v(o)",
            "--wave-grid",
            "accepted",
            "--wave-out",
            "grid.zwf",
            "--json",
        ])
    };
    let doc = check_parity(&run("1"), &run("4"));
    let values = &doc["runs"].array()[0]["measurements"];
    assert!((values["r1"].number() - 1e-6).abs() < 1e-12, "{values:?}");
    assert!((values["r2"].number() - 2e-6).abs() < 1e-12, "{values:?}");
    assert!((values["td"].number() + 497e-9).abs() < 1e-9, "{values:?}");
    for card in deck.lines().filter_map(|s| s.strip_prefix(".meas tran ")) {
        let (name, op) = card.split_once(' ').unwrap();
        check_wave(&b, op, Some(values[name].number()));
    }
}

#[test]
fn issue_1485_roundoff_at_start_and_on_a_plateau_is_not_an_edge() {
    let below = f64::from_bits(1.5_f64.to_bits() - 10);
    let above = f64::from_bits(1.5_f64.to_bits() + 10);
    let b = waveform(&[
        [0., 1.5, 1.5],
        [0., below, above],
        [1., 2., 1.],
        [3., 1., 2.],
        [5., below, above],
        [6., above, below],
        [7., below, above],
        [8., 2., 1.],
    ]);
    for (op, expected) in [
        ("when v(a)=1.5 rise=1", 5.),
        ("when v(b)=1.5 fall=1", 5.),
        ("when v(a)=1.5 cross=1", 2.),
        ("when v(b)=1.5 cross=1", 2.),
        ("trig v(a) val=1.5 rise=1 targ v(b) val=1.5 cross=1", -3.),
        ("trig v(a) val=1.5 cross=1 targ v(b) val=1.5 fall=1", 3.),
    ] {
        check_wave(&b, op, Some(expected));
    }
    check_wave(&b, "when v(a)=1.5 cross=3", None);
    assert_eq!(
        b.ok(&["wave", "find", "grid.zwf", "--probe", "v(a)", "--cross", "1.5"]),
        "row,time_s,direction\n3,2,fall\n4,5,rise\n"
    );

    // Neither block bound reaches the exact threshold. Both indexed scans
    // must still visit the arrival at the first plateau sample.
    let b = waveform(&[[0., 1., 2.], [1., below, above], [2., below, above]]);
    check_wave(&b, "when v(b)=1.5 fall=1", Some(1.));
    assert_eq!(
        b.ok(&["wave", "find", "grid.zwf", "--probe", "v(a)", "--cross", "1.5"]),
        "row,time_s,direction\n1,1,rise\n"
    );
}

#[test]
fn linear_edges_count_arrivals_in_each_inclusive_window() {
    // a crosses zero at 0.5, 3.5, 8 and 12. b = 2t + 1.
    let b = waveform(&[
        [0., -1., 1.],
        [2., 3., 5.],
        [5., -3., 11.],
        [9., 1., 19.],
        [11., 1., 23.],
        [15., -3., 31.],
    ]);
    for (op, want) in [
        ("trig v(a) val=0 rise=1 targ v(a) val=0 fall=1", 3.),
        ("trig v(a) val=0 cross=2 targ v(a) val=0 cross=last", 8.5),
        ("trig v(a) val=0 fall=last targ v(a) val=0 rise=last", -4.),
        ("trig v(a) val=0 td=8 targ v(b) val=22 rise=1", 2.5),
        ("when v(a)=0 from=3.5 td=4 to=8 cross=last", 8.),
        ("when v(a)=1 cross=last", 9.),
        ("find v(b) at=4.25", 9.5),
        ("find v(b) when v(a)=0 fall=1 from=3.5 to=3.5", 8.),
        ("deriv v(a) at=4.25", -2.),
        ("deriv v(b) when v(a)=0 cross=last", 2.),
    ] {
        check_wave(&b, op, Some(want));
    }
    for op in [
        "when v(a)=0 td=8.5 to=11",
        "find v(b) when v(a)=0 rise=3",
        "deriv v(b) when v(a)=0 from=13",
        "trig at=0 targ v(a) val=0 fall=3",
        "find v(a) at=16",
    ] {
        check_wave(&b, op, None);
    }
}

#[test]
fn clipped_nonuniform_grid_integrates_linear_segments_and_their_squares() {
    // The clipped endpoints are (1,3), (2,6), (5,-3), (8,6). Trapezoids
    // give 4.5 each. The exact squared areas h*(u²+uv+v²)/3 are 21, 27, 27.
    let b = waveform(&[[0., 0., 0.], [2., 6., 0.], [5., -3., 0.], [9., 9., 0.]]);
    for (op, expected) in [
        ("integ", 13.5),
        ("avg", 13.5 / 7.),
        ("rms", (75_f64 / 7.).sqrt()),
        ("min", -3.),
        ("max", 6.),
        ("pp", 9.),
        ("min_at", 5.),
        ("max_at", 8.),
    ] {
        check_wave(&b, &format!("{op} v(a) from=1 to=8"), Some(expected));
    }
    check_wave(&b, "integ v(a) from=4 to=4", Some(0.));
    check_wave(&b, "pp v(a) from=4 to=4", Some(0.));
    for op in ["avg", "rms"] {
        check_wave(&b, &format!("{op} v(a) from=4 to=4"), None);
    }
    for op in ["avg", "integ", "max_at"] {
        check_wave(&b, &format!("{op} v(a) from=10"), None);
    }
}

#[test]
fn duplicate_limits_have_no_duration_or_jump_derivative() {
    let b = waveform(&[
        [0., 0., 0.],
        [1., 2., 0.],
        [1., 2., 0.],
        [1., 6., 1.],
        [3., 8., 1.],
    ]);
    check_wave(&b, "integ v(a)", Some(15.));
    check_wave(&b, "find v(a) when v(b)=0.25", Some(3.));
    check_wave(&b, "when v(b)=0.25 td=1", Some(1.));
    check_wave(&b, "deriv v(a) at=1", None);
    check_wave(&b, "deriv v(a) when v(b)=0.25", None);
}

#[test]
fn nearby_crossings_retain_offsets_below_one_timestamp_ulp() {
    let t = 2_f64.powi(52);
    let b = waveform(&[[t, 0., 0.], [t + 1., 1., 8.]]);
    check_wave(&b, "trig v(a) val=.25 targ v(b) val=6", Some(0.5));
    check_wave(&b, "find v(b) when v(a)=.75", Some(6.));
    check_wave(&b, &format!("when v(a)=.75 td={}", t + 1.), None);
    check_wave(&b, &format!("when v(a)=.25 to={t}"), None);
}

#[test]
fn finite_moving_thresholds_can_cross_even_if_the_difference_overflows() {
    let big = 2_f64.powi(1023);
    let b = waveform(&[[0., -big, big], [3., big, 0.]]);
    check_wave(&b, "when v(a)=v(b) rise=1", Some(2.));
}

#[test]
fn nonfinite_samples_cannot_disappear_into_extrema_or_crossing_counts() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let b = waveform(&[[0., 0., 0.], [1., bad, 1.], [2., 0., 2.], [3., 2., 3.]]);
        for op in [
            "max v(a)",
            "min_at v(a)",
            "max_at v(a)",
            "when v(a)=1 rise=1",
            "trig v(a) val=1 targ at=3",
            "find v(b) when v(a)=1",
            "deriv v(b) when v(a)=1",
        ] {
            check_wave(&b, op, None);
        }
        check_wave(&b, "max v(a) from=2.5", Some(2.));
        check_wave(&b, "max v(a) from=2", Some(2.));
        check_wave(&b, "find v(a) at=3", Some(2.));
        check_wave(&b, "when v(a)=1 from=2.5", Some(2.5));
    }
    // Both probes are finite. The threshold itself is undefined at t=0.
    let b = waveform(&[[0., 0., 0.], [1., 0., 1.], [2., 2., 1.]]);
    check_wave(&b, "when v(a)='1/v(b)' rise=1", None);
}

#[test]
fn pruning_cannot_discard_infinite_bounds_in_a_later_recording_block() {
    // The global minimum and first rise occur in block one. Without a
    // finiteness check the later high block looks irrelevant to both scans.
    let rows: Vec<_> = (0..4 * 8192)
        .map(|i| {
            let a = match i {
                0 => -1.,
                25000 => f64::INFINITY,
                _ => 1.,
            };
            [f64::from(i), a, 0.]
        })
        .collect();
    let b = waveform(&rows);
    check_wave(&b, "min v(a)", None);
    check_wave(&b, "when v(a)=0 rise=last", None);
    check_wave(&b, "when v(a,b)=0 rise=last", None);
    check_wave(&b, "min v(a) to=24999", Some(-1.));
}

#[test]
fn dotted_names_bind_in_reports_limits_and_local_param_expressions() {
    let b = Bench::new();
    b.deck(
        "V1 a 0 PWL(0 0 1u 1 2u 0)
X1 a b half
.subckt half p n
R1 p n 1k
R2 n 0 1k
.meas tran v.pk MAX v(n)
.meas tran scaled.pk param='2*v.pk'
.ends
.tran 0.05u 2u
.meas tran v.pk MAX v(a)
.meas tran scaled.pk param='2*v.pk'",
    );
    let text = b.ok(&["case.sp"]);
    assert!(text.contains(".meas v.pk = ") && text.contains(".meas x1.v.pk = "));
    let doc = json::parse(&b.ok(&["case.sp", "--json"]));
    let values = &doc["runs"].array()[0]["measurements"];
    for (name, value) in [
        ("v.pk", 1.),
        ("scaled.pk", 2.),
        ("x1.v.pk", 0.5),
        ("x1.scaled.pk", 1.),
    ] {
        assert_eq!(values[name].number(), value);
    }

    std::fs::write(b.0.join("check.json"),
        r#"{"schema_version":2,"cases":[{"name":"divider","netlist":"case.sp","meas":[{"name":"x1.v.pk","min":0.4,"max":0.6}]}]}"#).unwrap();
    b.ok(&["check", "--manifest", "check.json"]);
    let mc = ["mc", "case.sp", "--analysis", "tran", "--runs", "2"];
    assert!(b
        .ok(&mc)
        .starts_with("run,status,x1.v.pk,x1.scaled.pk,v.pk,scaled.pk\n"));
    b.ok(&[&mc[..], &["--spec", "x1.v.pk > 0.4"]].concat());
    b.ok(&["sim", "case.sp", "--error-bars", "v.pk <= 1.1"]);
}

#[test]
fn dotted_ac_and_dc_measurements_keep_their_deck_names() {
    let b = Bench::new();
    b.deck("V1 a 0 DC 0 AC 2\nR1 a 0 1k\n.dc V1 0 1 1\n.meas dc v.pk MAX v(a)\n.ac lin 2 1 2\n.meas ac v.pk MAX vm(a)");
    let doc = json::parse(&b.ok(&["case.sp", "--json"]));
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 2);
    assert_eq!(runs[0]["measurements"]["v.pk"].number(), 1.);
    assert_eq!(runs[1]["measurements"]["v.pk"].number(), 2.);
}

#[test]
fn chained_params_and_reports_match_at_one_and_four_threads() {
    let b = Bench::new();
    b.deck(
        ".param gain=3
V1 a 0 PWL(0 0 2 4 5 -2 9 2)
R1 a 0 1k
.tran .25 9
.meas tran first when v(a)=1 rise=1
.meas tran last when v(a)=1 cross=last
.meas tran gap param='last-first'
.meas tran scaled param='gain*(gap+first)'
.meas tran checkval param='scaled-gap-gap'",
    );
    let run = |n| {
        let args = [
            "sim",
            "--netlist",
            "case.sp",
            "--threads",
            n,
            "--json-out",
            "-",
        ];
        b.run(&args, true)
    };
    let serial = run("1");
    let parallel = run("4");
    assert_eq!(serial.stderr, parallel.stderr);
    let doc = check_parity(
        std::str::from_utf8(&serial.stdout).unwrap(),
        std::str::from_utf8(&parallel.stdout).unwrap(),
    );
    let results = &doc["runs"].array()[0]["measurements"];
    let text = std::str::from_utf8(&serial.stderr).unwrap();
    for (name, want) in [
        ("first", 0.5),
        ("last", 8.),
        ("gap", 7.5),
        ("scaled", 24.),
        ("checkval", 9.),
    ] {
        assert_eq!(results[name].number(), want);
        assert!(
            text.lines().any(|s| s == format!("{name} = {want:.17e}")),
            "{text}"
        );
    }
}

#[test]
fn param_cycles_fail_at_binding_and_unresolved_inputs_propagate() {
    let b = Bench::new();
    let deck = |cards| b.deck(&format!("V1 a 0 1\nR1 a 0 1k\n.tran .25 1\n{cards}"));
    for cards in [
        ".meas tran loopa param='loopa+1'",
        ".meas tran loopa param='loopb+1'\n.meas tran loopb param='loopa-1'",
    ] {
        deck(cards);
        let out = b.run(&["case.sp", "--json"], false);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let text = String::from_utf8(out.stdout).unwrap();
        assert!(
            text.contains("requires an earlier tran measurement"),
            "{text}"
        );
    }
    deck(
        ".meas tran good find v(a) at=.5
.meas tran miss when v(a)=2
.meas tran dependent param='miss+good'
.meas tran pole param='1/(good-good)'
.meas tran after param='pole+good'",
    );
    let run = |n| {
        let out = b.run(&["case.sp", "--threads", n, "--json"], false);
        assert_eq!(out.status.code(), Some(5), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let doc = check_parity(&run("1"), &run("4"));
    let results = &doc["runs"].array()[0]["measurements"];
    assert_eq!(results["good"].number(), 1.);
    for name in ["miss", "dependent", "pole", "after"] {
        assert!(matches!(results[name], Json::Null), "{name}: {doc:?}");
    }
}

#[test]
fn reversing_dc_and_ac_preserve_measurement_bytes_across_workers() {
    let b = Bench::new();
    b.deck(
        "V1 a 0 DC 0 AC 2
R1 a 0 2
.dc V1 list 0 4 4 0
.meas dc down find i(v1) when v(a)=3 fall=1
.meas dc rate deriv i(v1) at=2
.meas dc area integ v(a) from=1 to=3
.meas dc mean avg v(a) from=1 to=3
.ac dec 1 1 100
.meas ac mag find vm(a) at=5
.meas ac phase find vp(a) at=5
.meas ac total integ vm(a) from=5 to=15
.meas ac ratio param='total/mag'",
    );
    let run = |n| b.ok(&["case.sp", "--threads", n, "--json"]);
    let doc = check_parity(&run("1"), &run("4"));
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 2);
    for r in runs {
        let expected = match r["analysis"].string() {
            "dc" => [("down", -1.5), ("rate", -0.5), ("area", 8.), ("mean", 2.)],
            "ac" => [("mag", 2.), ("phase", 0.), ("total", 20.), ("ratio", 10.)],
            other => panic!("unexpected analysis {other}"),
        };
        for (name, want) in expected {
            assert_eq!(r["measurements"][name].number(), want, "{name}");
        }
    }
}

#[test]
fn control_ac_db_measurements_preserve_zero_magnitude_at_dc() {
    let b = Bench::new();
    b.deck(
        "V1 in 0 DC 0 AC 1
C1 in out 1u
R1 out 0 1k
.control
ac lin 101 0 1000
meas ac pk max vdb(out)
meas ac f3 when vdb(out)=-3 rise=1
meas ac f60 when db(v(out))=-60 rise=1
.endc",
    );
    let doc = json::parse(&b.ok(&["-b", "case.sp", "--json"]));
    let results = &doc["runs"].array()[0]["measurements"];
    let magnitude = |hz: f64| {
        let x = std::f64::consts::TAU * hz * 1e-3;
        x / x.hypot(1.)
    };
    let db = |hz| 20. * magnitude(hz).log10();
    // Interpolate in dB between finite samples, in magnitude next to the zero.
    let f3 = 150. + 10. * (-3. - db(150.)) / (db(160.) - db(150.));
    let f60 = 10. * 1e-3 / magnitude(10.);
    for (name, want) in [("pk", db(1000.)), ("f3", f3), ("f60", f60)] {
        let got = results[name].number();
        assert!((got - want).abs() < 1e-9, "{name}: {got} vs {want}");
    }
}

#[test]
fn control_ac_rejects_nonfinite_samples_other_than_db_of_zero() {
    let b = Bench::new();
    // At DC these produce +inf, NaN and a -inf from log10 outside the dB call.
    b.deck(
        "V1 in 0 DC 0 AC 1
R1 in 0 1k
.control
ac lin 3 0 2
meas ac pole min db(1/frequency)
meas ac undefined max db(frequency/frequency)
meas ac mixed max vdb(in)+log10(frequency)
.endc",
    );
    let out = b.run(&["-b", "case.sp", "--json"], false);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let results = &doc["runs"].array()[0]["measurements"];
    for name in ["pole", "undefined", "mixed"] {
        assert!(matches!(results[name], Json::Null), "{name}: {doc:?}");
    }
}

#[test]
fn control_ac_cannot_hide_a_pole_inside_a_finite_measurement() {
    let b = Bench::new();
    b.deck(
        "V1 in 0 DC 0 AC 1
R1 in 0 1k
.control
ac lin 3 0 2
meas ac hidden max min(1/frequency,3)
meas ac valid max vdb(in)
.endc",
    );
    let out = b.run(&["-b", "case.sp", "--json"], false);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let results = &doc["runs"].array()[0]["measurements"];
    assert!(matches!(results["hidden"], Json::Null), "{doc:?}");
    assert_eq!(results["valid"].number(), 0.);
}

#[test]
fn noise_plot_uses_frequency_for_clipped_vector_measurements() {
    let b = Bench::new();
    b.deck(
        "V1 a 0 DC 0 AC 1
R1 a b 1k
.control
noise v(b) V1 lin 3 1 101
setplot noise1
meas noise density find onoise_spectrum at=26
meas noise mean avg onoise_spectrum from=26 to=76
meas noise area integ onoise_spectrum from=26 to=76
.endc",
    );
    let run = |n| b.ok(&["-b", "case.sp", "--threads", n, "--json"]);
    let doc = check_parity(&run("1"), &run("4"));
    let results = &doc["runs"].array()[0]["measurements"];
    let density = results["density"].number();
    assert!(density > 0.);
    assert_eq!(results["mean"].number(), density);
    assert_eq!(results["area"].number(), 50. * density);
}

#[test]
fn supply_quadrature_does_not_overflow_before_weight_normalization() {
    let rows = [0., 0.5].map(|t| [t, 2_f64.powi(512), -2_f64.powi(511)]);
    let b = waveform_with("i(v1)", &rows);
    check_wave(&b, "integ p(a,v1)", Some(2_f64.powi(1022)));
    check_wave(&b, "avg p(a,v1)", Some(2_f64.powi(1023)));
}

#[test]
fn device_current_measurements_bind_on_each_mc_draw_and_cached_check() {
    let b = Bench::new();
    let circuit = "V1 in 0 1
.param rv=agauss(1k,20,1)
R1 in 0 {rv}
.model n nmos(level=1 vto=.4 kp=100u)
M1 in in 0 0 n w=2u l=1u
.tran 1n 20n";
    for (signal, expected) in [("i(R1)", 1e-3), ("@r1[i]", 1e-3), ("@m1[id]", 36e-6)] {
        b.deck(&format!("{circuit}\n.meas tran ir find {signal} at=0"));
        let csv = b.ok(&[
            "mc",
            "case.sp",
            "--analysis",
            "tran",
            "--runs",
            "16",
            "--method",
            "qmc",
            "--replicates",
            "2",
        ]);
        let mean: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(5)
            .unwrap()
            .parse()
            .unwrap();
        assert!((mean - expected).abs() < 0.05 * expected, "{csv}");
    }
    std::fs::write(b.0.join("m.json"), r#"{"schema_version":2,"cases":[{"name":"a","netlist":"case.sp","analysis":"tran","probe":"v(in)","meas":[{"name":"ir","min":0.000035,"max":0.000037}]}]}"#).unwrap();
    for _ in 0..2 {
        b.ok(&[
            "check",
            "--manifest",
            "m.json",
            "--incremental",
            "--cache-dir",
            "cache",
        ]);
    }
}
