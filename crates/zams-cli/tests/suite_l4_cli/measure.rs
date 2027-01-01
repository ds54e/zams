//! End-to-end measurement checks on small, deterministic decks.
use std::{fs, process::Command};

#[allow(unused_imports)]
use super::scratch;

fn run(analysis: &str, deck: &str) -> std::process::Output {
    let dir = scratch("zams-measure");
    fs::write(dir.join("input.sp"), deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args([analysis, "--netlist", "input.sp", "--probe", "v(out)"])
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    output
}

#[test]
fn issue_408_stepped_modulation_records_both_limits_at_td() {
    let dir = scratch("zams-stepped-modulation");
    let cli = |args: &[&str]| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(args)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    };
    for source in [
        "V1 x b AM(0 {amp} 0.5 10k 100k 505n 0 90)\nR1 x 0 1k",
        "I1 b x SFFM(0 {amp*1m} 100k 0.5 10k 505n 0 90)\nR1 x b 1k",
    ] {
        for (sweep, runs) in [("", 1), (".step param amp list 1 2", 2)] {
            let deck = format!(
                "simulator lang=spice
* delayed carrier measurement
.param amp=1
Vbias b 0 1
{source}
.tran 10n 1u 0 100n
{sweep}
.end"
            );
            fs::write(dir.join("lifted.scs"), &deck).unwrap();
            cli(&[
                "sim",
                "--netlist",
                "lifted.scs",
                "--probe",
                "v(x)",
                "--wave-out",
                "out.xwf",
            ]);
            for run in 0..runs {
                let csv = cli(&[
                    "wave",
                    "query",
                    "out.xwf",
                    "--probe",
                    "v(x)",
                    "--run",
                    &run.to_string(),
                    "--start",
                    "4.99e-7",
                    "--end",
                    "5.06e-7",
                ]);
                assert_eq!(
                    csv,
                    format!(
                        "time_s,v(x)\n0.0000005,1\n0.000000505,1\n0.000000505,{}\n",
                        2 + run
                    ),
                    "{deck} run {run}"
                );
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn descending_dc_sweep_interpolates_and_clips_between_samples() {
    let output = run(
        "dc",
        "Half-voltage divider
Vdrive in 0 0
R1 in out 1k
R2 out 0 1k
.dc Vdrive 2 0 -1
.meas dc hit find v(out) when v(in)=1.25 fall=1
.meas dc slope deriv v(out) at=0.75
.meas dc mean avg v(out) from=0.25 to=1.25
.end
",
    );
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{log}");
    // The sweep runs backwards, but dV(out)/dVdrive stays positive.
    for (name, expected) in [("hit", 0.625), ("slope", 0.5), ("mean", 0.375)] {
        let prefix = format!("{name} = ");
        let values: Vec<f64> = log
            .lines()
            .filter_map(|line| line.strip_prefix(&prefix))
            .map(|value| value.parse().unwrap())
            .collect();
        assert_eq!(values.len(), 1, "{log}");
        assert!((values[0] - expected).abs() < 1e-10, "{log}");
    }
}

#[test]
fn delay_reports_only_the_missing_target_crossing() {
    let output = run(
        "sim",
        "Single ramp
V1 out 0 PWL(0 0 10n 1)
R1 out 0 1k
.tran 1n 10n
.meas tran lag trig v(out) val=0.25 rise=1 targ v(out) val=0.75 rise=2
.end
",
    );
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(!output.status.success(), "{log}");
    let error = log
        .lines()
        .find(|line| line.contains("measurement lag did not resolve"))
        .unwrap_or_else(|| panic!("{log}"));
    assert!(error.contains("TARG") && !error.contains("TRIG"), "{log}");
    assert!(
        error.contains("RISE=2") && error.contains("only 1 matching crossing"),
        "{log}"
    );
    assert!(!log.contains("lag = "), "{log}");
}

fn assert_measurements(output: std::process::Output, expected: &[(&str, f64)]) {
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{log}");
    for &(name, value) in expected {
        let prefix = format!("{name} = ");
        let actual = log
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap_or_else(|| panic!("missing {name} in {log}"))
            .parse::<f64>()
            .unwrap();
        assert!(
            (actual - value).abs() <= 1e-11 * value.abs().max(1.),
            "{name} expected {value}, got {log}"
        );
    }
}

#[test]
fn transient_plateau_roundoff_does_not_add_crossings() {
    let clock = run(
        "sim",
        "Clock with a capacitive load
V1 out 0 PULSE(0 1.8 1n .1n .1n 5n 12n)
R1 b out 100
C1 out 0 2p
C2 b 0 1p
.tran 10p 40n
.meas tran per trig v(out) val=1.8 rise=1 targ v(out) val=1.8 rise=2
.meas tran mid trig v(out) val=0.9 rise=1 targ v(out) val=0.9 rise=2
.end",
    );
    assert_measurements(clock, &[("per", 12e-9), ("mid", 12e-9)]);

    for load in ["C1 out 0 2n", "R2 out 0 1k"] {
        let output = run(
            "sim",
            &format!(
                "Ideal pulse
V1 out 0 PULSE(0 1 1u .1u .2u 2u 5u)
R1 b out 100
{load}
.tran 50n 10u 0 2n
.meas tran c1 when v(out)=1 cross=1
.meas tran c2 when v(out)=1 cross=2
.end"
            ),
        );
        assert_measurements(output, &[("c1", 1.1e-6), ("c2", 6.1e-6)]);
    }
}

#[test]
fn descending_dc_extrema_follow_sweep_order_and_clipped_bounds() {
    let output = run(
        "dc",
        "Descending ramp
Vdrive out 0 0
R1 out 0 1k
.dc Vdrive 4 0 -1
.meas dc low MIN_AT v(out) from=0.25 to=2.75
.meas dc high MAX_AT v(out) from=0.25 to=2.75
.meas dc span PP v(out) from=0.25 to=2.75
.meas dc tie max_at v(out,out) from=1 to=3
.meas dc point pp v(out) from=2.5 to=2.5
.meas dc width param='high-low'
.end",
    );
    assert_measurements(
        output,
        &[
            ("low", 0.25),
            ("high", 2.75),
            ("span", 2.5),
            ("tie", 1.),
            ("point", 0.),
            ("width", 2.5),
        ],
    );
}

#[test]
fn pwl_matches_equivalent_times_across_literal_and_parameter_spellings() {
    for (time, wave, tran, at, expected) in [
        ("5u", "PWL(0 0 5u 1 7u 0) R={t0}", "10n 12u", "10u", 0.5),
        ("5u", "PWL(0 0 5u 1 7u 0) R=5e-6", "10n 12u", "10u", 0.5),
        ("5u", "PWL(0 0 {t0} 1 7u 0) R=5u", "10n 12u", "10u", 0.5),
        ("1u", "PWL(0 0 {5*t0} 1 7u 0) R=5u", "10n 12u", "10u", 0.5),
        (
            "100n",
            "PWL(0 0 100n 1 {t0} 1.5 200n 0)",
            "1n 200n",
            "150n",
            0.75,
        ),
    ] {
        let deck = format!(
            "Mixed PWL times\n.param t0={time}\nV1 out 0 {wave}\nR1 out 0 1k\n.tran {tran}\n.meas tran x find v(out) at={at}\n.end"
        );
        assert_measurements(run("sim", &deck), &[("x", expected)]);
    }
}

#[test]
fn crossing_counts_bind_parameters_and_expressions_in_each_clause() {
    let deck = "Clock
.param n=4
V1 out 0 PULSE(0 1 10n 1n 1n 20n 50n)
R1 out 0 1k
.tran 1n 400n
.meas tran tn trig v(out) val=0.5 rise=1 targ v(out) val=0.5 rise='n+1'
.meas tran per param='tn/n'
.meas tran delay trig v(out) val=0.5 fall={n-3} targ v(out) val=0.5 fall=n
.meas tran hit when v(out)=0.5 cross={n+1}
.end";
    assert_measurements(
        run("sim", deck),
        &[
            ("tn", 200e-9),
            ("per", 50e-9),
            ("delay", 150e-9),
            ("hit", 110.5e-9),
        ],
    );
    for count in ["'n-4'", "{n-5}", "'n/3'", "{2^64}", "18446744073709551616"] {
        let bad = run(
            "sim",
            &deck.replace("cross={n+1}", &format!("cross={count}")),
        );
        assert_eq!(bad.status.code(), Some(3), "{count}: {bad:?}");
        let message = String::from_utf8_lossy(&bad.stderr);
        assert!(
            message.contains("expected a positive crossing count or LAST"),
            "{count}: {message}"
        );
    }
}

#[test]
fn chained_params_use_final_crossings_and_deck_parameters() {
    let output = run(
        "sim",
        "Piecewise linear ramp
.param threshold=0.5 gain=2
V1 out 0 PWL(0 0 1 1 3 0 7 1)
R1 out 0 1k
.tran 0.1 7
.meas tran first when v(out)={threshold} rise=1
.meas tran last when v(out)={threshold} rise=last
.meas tran delta trig v(out) val={threshold} rise=last targ v(out) val={threshold} fall=last
.meas tran gap param='last - first'
.meas tran scaled param='gain * (gap + delta)'
.end",
    );
    assert_measurements(
        output,
        &[
            ("first", 0.5),
            ("last", 5.),
            ("delta", -3.),
            ("gap", 4.5),
            ("scaled", 3.),
        ],
    );
}

#[test]
fn ac_complex_components_and_phase_margin_on_a_decade_grid() {
    // A single RC pole at 1 Hz with DC gain 2. Interpolate dB and
    // degrees against frequency between the 1 Hz and 10 Hz samples.
    let output = run(
        "ac",
        "Low pass
V1 in 0 dc 0 ac 2
R1 in out 1
C1 out 0 0.15915494309189535
.ac dec 1 1 100
.meas ac realpart find vr(out) at=1
.meas ac imagpart find vi(out) at=1
.meas ac mag find vm(out) at=1
.meas ac unity when vdb(out)=0 fall=1
.meas ac angle find vp(out) when vdb(out)=0 fall=1
.meas ac margin param='180+angle'
.end",
    );
    let u = 2_f64.log10() / (101_f64 / 2.).log10();
    let phase = -45. + u * (45. - 10_f64.atan().to_degrees());
    assert_measurements(
        output,
        &[
            ("realpart", 1.),
            ("imagpart", -1.),
            ("mag", 2_f64.sqrt()),
            ("unity", 1. + 9. * u),
            ("angle", phase),
            ("margin", 180. + phase),
        ],
    );
}

#[test]
fn param_rejects_forward_references_and_does_not_set_a_runtime_threshold() {
    for (cards, reason) in [
        (
            ".meas tran bad param='later+1'\n.meas tran later max v(out)",
            "earlier tran measurement later",
        ),
        (
            ".meas tran half param='0.5'\n.meas tran bad trig v(out) val=half targ at=1",
            "undefined parameter half",
        ),
    ] {
        let output = run(
            "sim",
            &format!("Ramp\nV1 out 0 PWL(0 0 1 1)\nR1 out 0 1k\n.tran .1 1\n{cards}\n.end"),
        );
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(!output.status.success() && log.contains(reason), "{log}");
    }
}

fn transient_measures<const N: usize>(deck: &str, preset: &str, names: [&str; N]) -> [f64; N] {
    let dir = scratch("transient-measure");
    fs::write(dir.join("input.sp"), deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args([
            "sim",
            "input.sp",
            "--preset",
            preset,
            "--threads",
            "1",
            "--json",
        ])
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert!(
        output.status.success(),
        "{deck} {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report = super::json::parse(std::str::from_utf8(&output.stdout).unwrap());
    assert_eq!(
        report["resolved_policy"]["permanent_shunt_siemens"].number(),
        0.
    );
    let readings = &report["runs"].array()[0]["measurements"];
    names.map(|name| readings[name].number())
}

#[test]
fn moving_supply_keeps_dense_current_quadrature() {
    // The integral of 1 mW * (t / 1 us)^3 is 250 pJ.
    let [energy] = transient_measures(
        "Quadratic load
V1 in 0 PWL(0 0 1u 1)
Bload in 0 I=1m*v(in)^2
.tran 500n 1u 0 500n
.meas tran energy integ p(in,v1)
.end",
        "cx",
        ["energy"],
    );
    assert!((energy / 250e-12 - 1.).abs() < 1e-12, "{energy}");
}

#[test]
fn switched_supply_work_tracks_charge_across_trap_restarts() {
    for (supply, preset, options) in [
        (3., "cx", ""),
        (3., "mx", ".options reltol=1e-3"),
        (1.8, "vx", ""),
    ] {
        let deck = format!(
            "Clocked capacitor
V2 d 0 {supply}
S1 d e c 0 sw1
S2 e 0 cb 0 sw1
Ce e 0 1p
Vc c 0 PULSE(0 1 1n 10p 10p 4n 10n)
Vcb cb 0 PULSE(0 1 6n 10p 10p 3n 10n)
.model sw1 sw vt=0.5 vh=0 ron=100 roff=1e12
{options}
.tran 0.1n 200n
.meas tran q integ i(v2) from=0.9n to=1.77n
.meas tran energy integ p(d,v2) from=0.9n to=1.77n
.meas tran iavg avg i(v2)
.meas tran pavg avg p(d,0,v2)
.end"
        );
        let [q, energy, iavg, pavg] =
            transient_measures(&deck, preset, ["q", "energy", "iavg", "pavg"]);
        for (i, p) in [(q, energy), (iavg, pavg)] {
            assert!(
                i < 0. && (p / (-supply * i) - 1.).abs() < 1e-10,
                "{preset} {i} {p}"
            );
        }
    }
}

#[test]
fn modal_ladder_preserves_driver_current_and_charge() {
    for preset in ["mx", "vx"] {
        for (sections, extra_ff, load) in [
            (15, 0, None),
            (16, 0, None),
            (20, 0, None),
            (20, 5, None),
            (32, 3, None),
            (20, 0, Some(10000.)),
        ] {
            let mut deck = String::from("RC ladder\nV1 in 0 pulse(0 1 1n 1n 1n 4n 20n)\n");
            let mut prev = String::from("in");
            for i in 1..=sections {
                deck.push_str(&format!("R{i} {prev} a{i} 20\nC{i} a{i} 0 1f\n"));
                prev = format!("a{i}");
            }
            if extra_ff != 0 {
                deck.push_str(&format!("Cin in 0 {extra_ff}f\n"));
            }
            let g = load.map_or(0., |r| {
                deck.push_str(&format!("Rload {prev} 0 {r}\n"));
                1. / (r + 20. * f64::from(sections))
            });
            deck.push_str(
                ".tran 10p 3n\n.meas tran imid find i(v1) at=1.5n\n.meas tran q integ i(v1)\n.end",
            );
            let [i, q] = transient_measures(&deck, preset, ["imid", "q"]);
            // At steady ramp each plate sees its DC divider gain and
            // that same fraction of its charging current comes from V1.
            // Remove the DC path at 0.5 V and over the 1.5 V ns area.
            let cap = 1e-15
                * (f64::from(extra_ff)
                    + (1..=sections)
                        .map(|j| (1. - 20. * f64::from(j) * g).powi(2))
                        .sum::<f64>());
            assert!(
                ((-i - 0.5 * g) / (cap * 1e9) - 1.).abs() < 1e-3,
                "{preset} {sections} {i}"
            );
            assert!(
                ((-q - 1.5e-9 * g) / cap - 1.).abs() < 0.005,
                "{preset} {sections} {q}"
            );
        }
    }
}

#[test]
fn solved_ddt_knees_settle_to_outgoing_ramp_slope() {
    for (argument, options) in [
        ("abs(v(x))", ""),
        ("abs(v(x))", ".options reltol=1e-6 vntol=1e-9"),
        ("max(v(x),0)", ""),
        ("limit(v(x),-0.2,2)", ""),
    ] {
        for source in [
            format!("B1 o 0 V=ddt({argument})*1u"),
            format!("B1 0 o I=ddt({argument})*1n\nR1 o 0 1k"),
        ] {
            let deck = format!(
                "Rectified ramp
V2 s 0 PULSE(-1 1 0 2u 2u 1u 10u)
E2 x 0 s 0 1
{source}
{options}
.tran 50n 2u
.meas tran v1 find v(o) at=1.7u
.meas tran vmin min v(o) from=1.2u to=1.9u
.meas tran vmax max v(o) from=1.2u to=1.9u
.meas tran vrms rms v(o) from=1.2u to=1.9u
.end"
            );
            for value in transient_measures(&deck, "cx", ["v1", "vmin", "vmax", "vrms"]) {
                assert!((value - 1.).abs() < 1e-5, "{deck} {value}");
            }
        }
    }
}

#[test]
fn rectification_preserves_filtered_sine_derivative_rms() {
    let rms = |argument| {
        let deck = format!(
            "Filtered sine
V2 s 0 SIN(0.5 1 0.5meg)
R8 s x 1k
C9 x 0 0.3n
B1 o 0 V=ddt({argument})*1u
.tran 50n 5u
.meas tran rms rms v(o) from=1.55u to=2.05u
.end"
        );
        transient_measures(&deck, "cx", ["rms"])[0]
    };
    let reference = rms("v(x)");
    let rectified = rms("abs(v(x))");
    assert!(
        (reference - 1.032).abs() < 0.005 && (rectified - reference).abs() < 0.005,
        "{reference} {rectified}"
    );
}

#[test]
fn tank_envelope_is_independent_of_nonloading_devices() {
    for preset in ["mx", "vx"] {
        for (step, devices) in [
            ("2n", ""),
            ("2n", "E1 o 0 b 0 1\nRo o 0 1k"),
            ("2n", "Vx q 0 1\nRx q o 1k\nDx o 0 dd\n.model dd d"),
            ("10n", "Vx q 0 1\nRx q o 1k\nDx o 0 dd\n.model dd d"),
            ("10n", "E1 o 0 b 0 -2\nRo o 0 1k"),
        ] {
            let deck = format!(
                "Free parallel RLC decay
L1 b 0 1u ic=0
C1 b 0 1n ic=1
R1 b 0 1meg
{devices}
.tran {step} 100u uic
.meas tran pk max v(b) from=99.5u to=100u
.end"
            );
            let [pk] = transient_measures(&deck, preset, ["pk"]);
            // The late window contains two full cycles. Allow interpolation
            // and the small envelope change across the measurement window.
            let envelope = (-100e-6_f64 / (2. * 1e6 * 1e-9)).exp();
            assert!((pk - envelope).abs() < 0.003, "{preset} {deck} {pk}");
        }
    }
}
