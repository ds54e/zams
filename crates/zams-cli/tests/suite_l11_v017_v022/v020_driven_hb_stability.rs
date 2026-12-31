//! Exercise the real publication paths, including the two stationary solves
//! (envelope initialization and load-pull) outside ordinary driven HB.
use std::{
    fs,
    process::{Command, Output},
};

#[path = "../support/test_dir.rs"]
mod test_dir;

const OSCILLATOR: &str = "Weakly injected negative-conductance oscillator
Iin 0 out SIN(0 168u 5032921.210448704)
L1 out 0 1u
C1 out 0 1n
Bn out 0 I=-0.002*v(out)+0.001286*v(out)*v(out)*v(out)
.end";

fn run(deck: &str, args: &[&str]) -> Output {
    let dir = test_dir::create("driven-hb-stability");
    fs::write(dir.join("deck.sp"), deck).unwrap();
    let invoke = |threads| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(args)
            .args(["--netlist", "deck.sp", "--threads", threads])
            .output()
            .unwrap()
    };
    let serial = invoke("1");
    // Round-trip numeric fields, signed zeros and diagnostics must all agree.
    for threads in ["4", "8"] {
        assert_eq!(serial, invoke(threads), "{threads} threads, {args:?}");
    }
    fs::remove_dir_all(dir).unwrap();
    serial
}

fn rejected(out: Output) {
    assert!(
        out.status.code() == Some(4) && out.stdout.is_empty(),
        "{out:?}"
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("unstable orbit") && err.contains("Floquet"),
        "{err}"
    );
}

fn success(out: Output) -> String {
    assert!(out.status.success() && !out.stdout.is_empty(), "{out:?}");
    assert!(
        !String::from_utf8_lossy(&out.stderr).contains("UNKNOWN"),
        "{out:?}"
    );
    String::from_utf8(out.stdout).unwrap()
}

fn value(csv: &str, row: usize, column: &str) -> f64 {
    let mut lines = csv.lines();
    let index = lines
        .next()
        .unwrap()
        .split(',')
        .position(|s| s == column)
        .unwrap();
    lines
        .nth(row)
        .unwrap()
        .split(',')
        .nth(index)
        .unwrap()
        .parse()
        .unwrap()
}

fn oscillator(k: &str, extra: &[&str]) -> Output {
    let mut args = vec![
        "hb",
        "--fund",
        "5032921.210448704",
        "--harmonics",
        k,
        "--probe",
        "v(out)",
    ];
    args.extend(extra);
    run(OSCILLATOR, &args)
}

#[test]
fn rejects_small_orbit_even_at_low_harmonic_order() {
    // At 84.29 mV peak the mean incremental conductance is negative.
    // Liouville gives det(M) > 1.47. Settled ngspice-47 gives ~1.48 V.
    for k in ["9", "17"] {
        rejected(oscillator(k, &[]));
    }
}

#[test]
fn rejects_unstable_pump_before_conversion_or_envelope_steps() {
    for extra in [
        &["--pac", "100k", "--source", "Iin"][..],
        &["--pxf", "100k"],
        &["--envelope", "--dtau", "1u", "--iq", "1,0;1,0"],
    ] {
        rejected(oscillator("9", extra));
    }
}

#[test]
fn envelope_rejects_an_unstable_interior_point_before_reporting_metrics() {
    // At 10 dBm the pumped 50 MHz tank crosses its 2/Q threshold
    // around 16% drive. Both ends of the pulse are stable.
    let deck = "parametric driver
P1 in 0 z0=50 portnum=1
P2 out 0 z0=50 portnum=2
E1 p 0 in 0 1
G1 0 out in 0 40m
L1 t 0 100n
C1 t 0 Q='101.32p*x*(1+0.2*v(p))'
R1 t 0 1k
B1 t 0 I='0.5m*v(t)*v(t)*v(t)'
B2 0 out I='4m*v(t)*v(t)'
.end";
    let envelope = |mode: &[&str], modulation: &[&str]| {
        let mut args = mode.to_vec();
        args.extend([
            "--pin-dbm",
            "10",
            "--fund",
            "100meg",
            "--harmonics",
            "5",
            "--dtau",
            "20n",
        ]);
        args.extend(modulation);
        run(deck, &args)
    };
    let rf = ["rf", "--engine", "envlp"];
    let hb = ["hb", "--envelope", "--probe", "v(out)"];
    let pulse = "0,0.05;40n,0.25;80n,0.05";
    success(envelope(
        &rf,
        &["--points", "5", "--pwl", "0,0.05;40n,0.15;80n,0.05"],
    ));
    rejected(envelope(
        &rf,
        &[
            "--points",
            "5",
            "--pwl",
            pulse,
            "--report",
            "summary",
            "--max-evm",
            "1",
        ],
    ));
    rejected(envelope(
        &rf,
        &["--adaptive", "--stop", "80n", "--pwl", pulse],
    ));
    rejected(envelope(&hb, &["--points", "5", "--pwl", pulse]));
    rejected(envelope(&hb, &["--iq", "0.05,0;0,0.25;0.05,0"]));
}

#[test]
fn qphb_rejects_the_weakly_injected_branch_before_spectrum_pac_and_pxf() {
    // Declaring a second frequency must not bypass the one active source.
    for extra in [
        &["--fund2", "5.1meg"][..],
        &["--fund2", "5.1meg", "--pac", "100k", "--source", "Iin"],
        &["--fund2", "5.1meg", "--pxf", "100k"],
    ] {
        rejected(oscillator("5", extra));
    }
}

fn rf(deck: &str, extra: &[&str]) -> Output {
    rf_engine(deck, "hb", extra)
}

fn rf_engine(deck: &str, engine: &str, extra: &[&str]) -> Output {
    let mut args = vec![
        "rf", "--engine", engine, "--f1", "1meg", "--rs", "40", "--rl", "80",
    ];
    args.extend(extra);
    run(deck, &args)
}

#[test]
fn rf_rejects_growth_even_outside_the_signal_path() {
    // An independent internal pole at +5e5 /s leaves port gains unchanged.
    let deck = include_str!("../sp/cubic.sp")
        .replace(".end", "C1 x 0 1n\nR1 x 0 1k\nG1 0 x x 0 0.0015\n.end");
    for extra in [&["--p1db"][..], &["--ip3", "1.1meg"], &["--load-pull", "0"]] {
        rejected(rf(&deck, extra));
    }
}

#[test]
fn qphb_rejects_growth_in_certified_ip3_and_blocker_sweeps() {
    let deck = include_str!("../sp/cubic.sp")
        .replace(".end", "C1 x 0 1n\nR1 x 0 1k\nG1 0 x x 0 0.002\n.end");
    for mode in ["--ip3", "--blocker"] {
        rejected(rf_engine(&deck, "qphb", &[mode, "1.1meg"]));
    }
}

#[test]
fn load_pull_includes_the_incremental_termination() {
    let deck = "Negative output conductance
P1 in 0 port=1 z0=40
P2 out 0 port=2 z0=80
R1 out 0 100
C1 out 0 10n
G1 0 out out 0 0.015
G2 0 out in 0 0.01
.end";
    let point = |gamma| rf(deck, &["--harmonics", "1", "--load-pull", gamma]);
    // The device presents -5 mS. A matched 80 ohm load adds 12.5 mS,
    // whereas Gamma = 0.8 adds only 1.39 mS.
    assert!(value(&success(point("0")), 0, "p_out_w") > 0.);
    rejected(point("0.8"));
    let complex = point("0.3j");
    assert!(
        complex.status.code() == Some(5) && complex.stdout.is_empty(),
        "{complex:?}"
    );
    assert!(String::from_utf8_lossy(&complex.stderr).contains("stability: UNKNOWN"));
}

#[test]
fn stable_compressed_amplifier_matches_cubic_gain_and_intercepts() {
    let table = success(rf(
        include_str!("../sp/cubic.sp"),
        &["--p1db", "--ip3", "1.1meg"],
    ));
    // With matched ports the peak transfer is (4x - 9x^3)/2.
    let intercept = 10. * (1000_f64 * (4. / 9.) / 80.).log10();
    let compression = intercept + 10. * (1. - 10_f64.powf(-0.05)).log10();
    let gain = 10. * 2_f64.log10();
    for (column, expected) in [
        ("gain_db", gain),
        ("input_p1db_dbm", compression),
        ("output_p1db_dbm", compression + gain - 1.),
        ("iip3_dbm", intercept),
        ("oip3_dbm", intercept + gain),
    ] {
        assert!(
            (value(&table, 0, column) - expected).abs() < 0.01,
            "{column}: {table}"
        );
    }
}

#[test]
fn stable_rectifier_matches_transient_fourier() {
    let deck = "Diode detector
Vin in 0 SIN(0.35 0.22 1meg)
R1 in out 1k
C1 out 0 100p
D1 out 0 det
.model det D(IS=1e-12)
.hb 1meg 31
.end";
    let table = success(run(deck, &["hb", "--probe", "v(out)"]));
    // ngspice-47, .tran 0.1n 20u 18u 0.1n, .four 1meg v(out).
    for (h, peak) in [0.330364, 0.159403, 0.0142981, 0.00537023]
        .into_iter()
        .enumerate()
    {
        assert!(
            (value(&table, h, "amplitude") - peak).abs() < 1e-6,
            "h={h}: {table}"
        );
    }
}

#[test]
fn oversized_pencil_publishes_with_explicit_unknown_warning() {
    let mut deck = String::from("RC bank\nVin in 0 SIN(0 1 1meg)\n.hb 1meg 1\n");
    // Keep an analytical amplitude control within the certificate budget.
    let small = format!("{deck}R0 in x0 1k\nC0 x0 0 100p\n.end");
    let table = success(run(&small, &["hb", "--probe", "v(x0)"]));
    let amplitude = value(&table, 1, "amplitude");
    let expected = 1. / 1_f64.hypot(std::f64::consts::TAU * 0.1);
    assert!((amplitude - expected).abs() < 1e-12);
    for i in 0..257 {
        deck.push_str(&format!("R{i} in x{i} 1k\nC{i} x{i} 0 100p\n"));
    }
    deck.push_str(".end");
    // Independent RC blocks now have a sparse decay certificate.
    let table = success(run(&deck, &["hb", "--probe", "v(x0)"]));
    assert!((value(&table, 1, "amplitude") - expected).abs() < 1e-12);
    // An extra lossless block must still prevent publication.
    let deck = deck.replace(".end", "Clc tank 0 1n\nLlc tank 0 1u\n.end");
    let out = run(&deck, &["hb", "--probe", "v(x0)"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.code() == Some(5) && out.stdout.is_empty() && err.contains("stability: UNKNOWN"),
        "{err}"
    );
}

#[test]
fn cubic_amplifier_preserves_filtered_fundamental_and_third_harmonic() {
    let deck = "Cubic amplifier with RC output
Vin in 0 SIN(0 0.2 1meg)
Bamp drive 0 V=4*v(in)-12*v(in)*v(in)*v(in)
R1 drive out 1k
C1 out 0 100p
.hb 1meg 5
.end";
    let table = success(run(deck, &["hb", "--probe", "v(out)"]));
    let x = 0.2_f64;
    for (h, peak) in [(1, 4. * x - 9. * x.powi(3)), (3, 3. * x.powi(3))] {
        let expected = peak / 1_f64.hypot(std::f64::consts::TAU * 0.1 * h as f64);
        assert!((value(&table, h, "amplitude") - expected).abs() < 1e-12);
    }
}

#[test]
fn lossless_pencil_is_unknown_and_cannot_supply_stationary_noise() {
    let deck = "Lossless LC
I1 0 out SIN(0 1m 1meg)
C1 out 0 1n
L1 out 0 1u
.hb 1meg 3
.end";
    let out = run(deck, &["hb", "--probe", "v(out)"]);
    assert!(
        out.status.code() == Some(5) && out.stdout.is_empty(),
        "{out:?}"
    );
    assert!(String::from_utf8_lossy(&out.stderr).contains("stability: UNKNOWN"));
    let noise = run(deck, &["hb", "--probe", "v(out)", "--pnoise", "100k"]);
    assert!(
        !noise.status.success() && noise.stdout.is_empty(),
        "{noise:?}"
    );
    assert!(String::from_utf8_lossy(&noise.stderr).contains("Floquet"));
}

fn rc_ladder(n: usize, resistance: f64, capacitance: f64) -> String {
    let mut deck = String::new();
    for i in 1..=n {
        deck.push_str(&format!(
            "R{i} x{} x{i} {resistance}\nC{i} x{i} 0 {capacitance}\n",
            i - 1
        ));
    }
    deck
}

#[test]
fn constant_and_feedforward_ladders_span_both_order_boundaries() {
    // Work back from unit output and zero load current, adding jwCV
    // to the current and then RI to the voltage at each section.
    for (n, peak) in [
        (64, 0.068080203538073),
        (65, 0.066931009000024),
        (256, 0.002121154552997),
        (257, 0.002083883095985),
    ] {
        let line = rc_ladder(n, 10., 10e-12);
        let deck = format!("RC ladder\nV1 x0 0 SIN(0.5 0.1 1meg) AC 1\n{line}.hb 1meg 9\n.end");
        let table = success(run(&deck, &["hb", "--probe", &format!("v(x{n})")]));
        assert!((value(&table, 1, "amplitude") - peak).abs() < 1e-12);
    }
    // The upper sideband sees half the ladder transfer at 1.1 MHz.
    let line = rc_ladder(65, 10., 10e-12);
    let mixer = format!("Mixer\nV1 lo 0 SIN(0 1 1meg)\nV2 rf 0 0.1 AC 1\nB1 x0 0 V=v(lo)*v(rf)\n{line}.hb 1meg 9\n.end");
    let table = success(run(
        &mixer,
        &[
            "hb",
            "--probe",
            "v(x65)",
            "--pac",
            "100k",
            "--source",
            "V2",
            "--sideband",
            "1",
        ],
    ));
    assert!((value(&table, 0, "magnitude") - 0.316455730493341).abs() < 1e-12);
}

#[test]
fn long_loaded_line_requires_decay_in_every_block() {
    let line = rc_ladder(513, 1000. / 513., 1e-9 / 513.);
    let deck = format!("Loaded line\nV1 x0 0 SIN(0 1 1meg) AC 1\n{line}Rl x513 0 500\n.tran 1n 1u\n.hb 1meg 3\n.end");
    let hb = ["hb", "--probe", "v(x513)"];
    let table = success(run(&deck, &hb));
    // Same recurrence with a 500 ohm termination, allowing for the
    // finite shooting step in the sine-referenced endpoint.
    assert!((value(&table, 1, "amplitude") - 0.205897899730583).abs() < 1e-11);
    let wave = success(run(&deck, &["pss", "--probe", "v(x513)", "--period", "1u"]));
    let (_, last) = wave.lines().last().unwrap().split_once(',').unwrap();
    assert!((last.parse::<f64>().unwrap() + 0.203506372723511).abs() < 1e-6);

    // Spectrum-only HB uses explicit branch currents for sub-ohm links.
    let series = deck.replace(&line, &rc_ladder(513, 0.5, 1e-9 / 513.));
    let table = success(run(&series, &hb));
    assert!((value(&table, 1, "amplitude") - 0.595153495954548).abs() < 1e-11);

    // A negative load overwhelms both ground returns but leaves all
    // diagonal entries positive. An independent growing pole also vetoes HB.
    let active = run(&deck.replace(".end", "G1 0 x513 x513 0 5m\n.end"), &hb);
    assert!(matches!(active.status.code(), Some(4 | 5)) && active.stdout.is_empty());
    assert!(String::from_utf8_lossy(&active.stderr).contains("Floquet"));
    rejected(run(
        &deck.replace(".end", "Cb b 0 1n\nG1 0 b b 0 2m\n.end"),
        &hb,
    ));
}

#[test]
fn nonlinear_ladders_skip_dense_refinement_with_a_warning() {
    for rows in [64, 200] {
        let mut deck = String::from("RC ladder\nVin x0 0 SIN(0.35 0.01 1meg)\n");
        for i in 1..=rows {
            deck.push_str(&format!("R{i} x{} x{i} 100\nC{i} x{i} 0 1p\n", i - 1));
        }
        deck.push_str(&format!("D1 x{rows} 0 det\n.model det D(IS=1e-12)\n.end"));
        let probe = format!("v(x{rows})");
        for extra in [&[][..], &["--fund2", "1.1meg"]] {
            let mut args = vec![
                "hb",
                "--probe",
                &probe,
                "--fund",
                "1meg",
                "--harmonics",
                "5",
            ];
            args.extend(extra);
            let out = run(&deck, &args);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                out.status.code() == Some(5) && out.stdout.is_empty(),
                "{out:?}"
            );
            assert!(
                err.contains("stability: UNKNOWN") && err.contains("dense work limit"),
                "{err}"
            );
        }
    }
}

#[test]
fn qphb_distinguishes_a_stable_beat_from_an_unresolved_period() {
    let deck = "Two current sources
I1 0 out SIN(0 1u 1meg)
I2 0 out SIN(0 1u 1.1meg)
R1 out 0 100
C1 out 0 100p
D1 out 0 det
.model det D(IS=1e-12)
.end";
    let spectrum = |f2| {
        run(
            &deck.replace("1.1meg", f2),
            &["hb", "--probe", "v(out)", "--fund", "1meg", "--fund2", f2],
        )
    };
    success(spectrum("1.1meg"));
    let out = spectrum("1.000001meg");
    assert!(
        out.status.code() == Some(5) && out.stdout.is_empty(),
        "{out:?}"
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("stability: UNKNOWN") && err.contains("common-period"),
        "{err}"
    );
}

#[test]
fn issue_1517_dc_load_controls_remain_live_for_pxf_and_pac() {
    let deck = |load: &str| {
        format!(
            "supply controlled load
VDD vdd 0 DC 2
VIN in 0 DC 0.5 SIN(0.5 0.1 1meg)
{load}
R1 in out 1k
C1 out 0 100p
.end"
        )
    };
    let read = |load, extra: &[&str]| {
        let mut args = vec![
            "hb",
            "--fund",
            "1meg",
            "--harmonics",
            "5",
            "--probe",
            "v(out)",
        ];
        args.extend(extra);
        run(&deck(load), &args)
    };
    for load in ["B1 out 0 I=1m*v(out)*v(vdd)", "R2 out 0 R={1k/v(vdd)}"] {
        // At DC Vout = 1/6 and Gout = 3 mS. The 1 kHz pole correction
        // changes the real gains by less than 2e-8.
        let pxf = success(read(load, &["--pxf", "1k"]));
        let pac = success(read(load, &["--pac", "1k", "--source", "VDD"]));
        assert!((value(&pxf, 10, "real") + 1. / 18.).abs() < 2e-8);
        assert!((value(&pxf, 11, "real") - 1. / 3.).abs() < 2e-8);
        assert!((value(&pac, 5, "real") + 1. / 18.).abs() < 2e-8);
    }
    rejected(read("B1 out 0 I=-1m*v(out)*v(vdd)", &["--pxf", "1k"]));
}

#[test]
fn issue_1518_unloaded_two_tone_input_retains_resistor_noise() {
    let deck = "square-law amplifier
V1 s1 0 SIN(0 20m 10meg)
V2 s2 s1 SIN(0 20m 13meg)
R1 s2 a 10
B1 0 b I=1m*(v(a)+0.1*v(a)^2)
R2 b 0 1k
.tran 0.25n 3u
.end";
    let csv = success(run(
        deck,
        &[
            "hb",
            "--tones",
            "10meg,13meg",
            "--harmonics",
            "3",
            "--probe",
            "v(b)",
            "--pnoise",
            "130k",
        ],
    ));
    // 4 kT (Rout + Rin <(1 + 0.2 Vin)^2>) at 27 C.
    let expected = 4. * 1.380649e-23 * 300.15 * (1000. + 10. * (1. + 0.004_f64.powi(2)));
    assert!(
        (value(&csv, 0, "output_psd") / expected - 1.).abs() < 1e-8,
        "{csv}"
    );
}

#[test]
fn issue_1519_two_tone_varactor_matches_charge_and_rate_forms() {
    let spectrum = |law| {
        let deck = format!(
            "two-tone varactor
V1 s1 0 SIN(0 5m 10meg)
V2 s2 s1 SIN(0 5m 13meg)
R1 s2 a 1k
{law}
R2 b 0 500
.tran .25n 3u
.end"
        );
        let csv = success(run(
            &deck,
            &[
                "hb",
                "--tones",
                "10meg,13meg",
                "--harmonics",
                "5",
                "--probe",
                "v(b)",
            ],
        ));
        ["\"v(b)\",1,0,", "\"v(b)\",1,-1,"].map(|bin| {
            let row = csv
                .lines()
                .skip(1)
                .position(|line| line.starts_with(bin))
                .unwrap();
            value(&csv, row, "amplitude")
        })
    };
    let charge = spectrum("C5 a b q='5p*(v(a,b)+0.1*v(a,b)^2)'");
    for law in [
        "C5 a b c='5p*(1+0.2*v(a,b))'",
        "B5 a b I=ddt(5p*(v(a,b)+0.1*v(a,b)^2))",
    ] {
        for (got, want) in spectrum(law).into_iter().zip(charge) {
            assert!((got / want - 1.).abs() < 1e-8, "{law}: {got} vs {want}");
        }
    }
}
