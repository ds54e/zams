#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    fmt::Write,
    fs,
    process::{Command, Output},
};
use zams_solve::{
    passive::{check_sample_causality, touchstone64::parse_touchstone, PassiveModel},
    Complex64 as C,
};

// Compare the accepted times and voltages bit for bit, including the step
// count. A measurement alone can hide a pathological step limit.
fn nport_transient(dir: &std::path::Path, deck: &str, expected: f64) -> Vec<u8> {
    fs::write(dir.join("test.sp"), deck).unwrap();
    let run = |threads: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(dir)
            .env("RAYON_NUM_THREADS", threads)
            .args(["sim", "test.sp", "--probe", "v(b)", "--threads", threads])
            .args(["--wave-grid", "accepted", "--wave-out", "out.zwf"])
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{deck}\n{log}");
        let level: f64 = log
            .trim()
            .strip_prefix("level = ")
            .unwrap()
            .parse()
            .unwrap();
        assert!((level - expected).abs() < 1e-6, "{deck}\n{log}");
        let wave = fs::read(dir.join("out.zwf")).unwrap();
        let reader = zams_cli::xwf2::Reader::open(std::io::Cursor::new(&wave)).unwrap();
        assert!(
            reader.rows() < 10_000,
            "{} samples for {deck}",
            reader.rows()
        );
        wave
    };
    let one = run("1");
    assert!(one == run("4"), "thread-dependent waveform for {deck}");
    one
}

#[test]
fn rounded_shunt_capacitor_has_no_spurious_flight_time() {
    let dir = test_dir::create("nport-shunt");
    let circuit = r#"200 fF shunt
V1 s 0 PULSE(0 1 200p 200p 200p 2n 10n)
Rs s a 50
Y1 a 0 b 0 nport file="c.s2p"
Rl b 0 50"#;
    for (digits, points) in [(9, 201), (10, 201), (8, 201), (12, 201), (9, 101)] {
        let mut file = String::from("# Hz S RI R 50\n");
        for k in 0..points {
            let f = 2e10 * k as f64 / (points - 1) as f64;
            let x = C::new(0., std::f64::consts::TAU * f * 200e-15 * 25.);
            let one = C::new(1., 0.);
            let r = (x * -1.) / (one + x);
            let t = one / (one + x);
            write!(file, "{f}").unwrap();
            for v in [r, t, t, r] {
                write!(file, " {:.*e} {:.*e}", digits - 1, v.re, digits - 1, v.im).unwrap();
            }
            file.push('\n');
        }
        fs::write(dir.join("c.s2p"), file).unwrap();
        // Check a short prefix first so a regression fails before the long run.
        for (tran, at, expected) in [("10f 10f", "10f", 0.), ("10p 5n", "2n", 0.5)] {
            let deck = format!("{circuit}\n.tran {tran}\n.meas tran level find v(b) at={at}\n.end");
            nport_transient(&dir, &deck, expected);
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn nport_bandwidth_and_step_limits_use_only_edges_in_the_transient() {
    let dir = test_dir::create("nport-window");
    let mut file = String::from("# Hz S RI R 50\n");
    for k in 0..=100 {
        let f = 1e8 * k as f64;
        let y = C::new(1. / 50., std::f64::consts::TAU * f * 1e-12);
        let one = C::new(1., 0.);
        let g = (one - y * 50.) / (one + y * 50.);
        writeln!(file, "{f} {:.11e} {:.11e}", g.re, g.im).unwrap();
    }
    fs::write(dir.join("rc.s1p"), file).unwrap();
    let deck = |source: &str| {
        format!(
            r#"50 ohms in parallel with 1 pF
V1 s 0 {source}
Rs s b 50
Y1 b 0 nport file="rc.s1p"
.tran 10n 1u
.meas tran level find v(b) at=500n
.end"#
        )
    };
    let run = |source| nport_transient(&dir, &deck(source), 0.5);
    let cut = run("PWL(0 0 1n 0 101n 1)");
    assert!(cut == run("PWL(0 0 1n 0 101n 1 2u 1 2.00001u 0)"));
    assert!(cut == run("PWL(0 0 1n 0 101n 1 1u 1 1.00001u 0)"));
    let pulse = run("PULSE(0 1 1n 100n 100n 5u 6u)");
    assert!(pulse == run("PULSE(0 1 1n 100n 100n 5u 5u)"));
    assert!(pulse == run("PULSE(0 1 1n 100n 1p 5u 6u)"));
    nport_transient(&dir, &deck("PULSE(0 1 2u 1p 1p 5p 10p)"), 0.);
    run("EXP(0 1 1n 10n 2u 1p)");
    // Keep the run short even if the measurement mesh resolves the late tone.
    let delayed = deck("SIN(0 1 100g 2u)")
        .replace("10n 1u", "10p 1n")
        .replace("500n", "500p");
    nport_transient(&dir, &delayed, 0.);
    // A fast ramp beginning before tstop still counts even if it ends later.
    for source in [
        "PWL(0 0 999.995n 0 1000.005n 1)",
        "PULSE(0 1 1n 100n 1p 100n 2u)",
        "EXP(0 1 1n 10n 200n 1p)",
        "SIN(0 1 100g 1n)",
    ] {
        fs::write(dir.join("test.sp"), deck(source)).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["sim", "test.sp"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(4), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr)
            .contains("source bandwidth exceeds Touchstone fmax"));
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn parallel_tank_round_trip_is_causal_on_linear_grids() {
    let dir = test_dir::create("parallel-tank");
    fs::write(
        dir.join("tank.sp"),
        "parallel RLC\nP1 a 0 port=1 z0=50\nR1 a 0 300\nL1 a 0 0.436n\nC1 a 0 11p\n.end\n",
    )
    .unwrap();
    for points in ["51", "101", "111", "151", "201", "401"] {
        let sweep = |deck, out| {
            let result = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args([
                    "sp",
                    "--netlist",
                    deck,
                    "--start",
                    "100k",
                    "--stop",
                    "20g",
                    "--scale",
                    "lin",
                    "--points",
                    points,
                    "--touchstone",
                    out,
                ])
                .output()
                .unwrap();
            assert!(result.status.success(), "{points}: {result:?}");
            parse_touchstone(&fs::read_to_string(dir.join(out)).unwrap(), Some(1)).unwrap()
        };
        let expected = sweep("tank.sp", "tank.s1p");
        if matches!(points, "101" | "201") {
            // Conjugating S11 keeps its magnitude and the same narrow
            // resonance but reverses phase. It must still be rejected.
            let (hz, reversed): (Vec<_>, Vec<_>) = expected
                .samples()
                .iter()
                .map(|row| (row.freq_hz, row.s[0].conj()))
                .unzip();
            let err = check_sample_causality(&hz, &reversed, 1).unwrap_err();
            assert!(err.to_string().contains("nport_noncausal"), "{err}");
        }
        for policy in ["strict", "clip"] {
            fs::write(dir.join("rb.sp"), format!("read back\nP1 a 0 port=1 z0=50\nY1 a 0 nport file=\"tank.s1p\" passivity={policy}\n.end\n")).unwrap();
            let got = sweep("rb.sp", "rb.s1p");
            assert_eq!(got.samples().len(), expected.samples().len());
            for (a, b) in got.samples().iter().zip(expected.samples()) {
                assert!((a.s[0] - b.s[0]).abs() < 1e-10, "{points}: {a:?} {b:?}");
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn mismatched_lossless_lines_fit_across_grids_and_decimal_precision() {
    let dir = test_dir::create("lossless-line");
    fs::write(dir.join("rb.sp"), "line\nP1 a 0 port=1 z0=50\nP2 b 0 port=2 z0=50\nY1 a 0 b 0 nport file=\"line.s2p\"\n.end\n").unwrap();
    for (z, td, points, digits) in [
        (75., 0.3e-9, 401, 9),
        (75., 0.3e-9, 402, 17),
        (25., 0.3e-9, 401, 12),
        (100., 0.3e-9, 1000, 17),
        (75., 1e-9, 401, 17),
    ] {
        // Independent ABCD conversion of the lossless two-port.
        let samples = |f: f64| {
            let (s, c) = (std::f64::consts::TAU * f * td).sin_cos();
            let denom = C::new(2. * c, s * (z / 50. + 50. / z));
            let r = C::new(0., s * (z / 50. - 50. / z)) / denom;
            let t = C::new(2., 0.) / denom;
            [r, t, t, r]
        };
        let mut text = String::from("# Hz S RI R 50\n");
        for i in 0..points {
            let f = 5e6 + (5e9 - 5e6) * i as f64 / (points - 1) as f64;
            write!(text, "{f}").unwrap();
            for v in samples(f) {
                write!(text, " {:.*e} {:.*e}", digits - 1, v.re, digits - 1, v.im).unwrap();
            }
            text.push('\n');
        }
        fs::write(dir.join("line.s2p"), text).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "sp",
                "--netlist",
                "rb.sp",
                "--start",
                "5meg",
                "--stop",
                "5g",
                "--scale",
                "lin",
                "--points",
                "113",
                "--touchstone",
                "rb.s2p",
            ])
            .output()
            .unwrap();
        assert!(result.status.success(), "{z} {points} {digits}: {result:?}");
        let got =
            parse_touchstone(&fs::read_to_string(dir.join("rb.s2p")).unwrap(), Some(2)).unwrap();
        for row in got.samples() {
            for (&actual, expected) in row.s.iter().zip(samples(row.freq_hz)) {
                assert!((actual - expected).abs() < 1e-8, "{z} {points}: {row:?}");
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn lossless_line_step_and_ramp_include_repeated_reflections() {
    let rho = 0.2;
    let td = 0.3e-9;
    let hz: Vec<_> = (0..=200).map(|i| i as f64 * 25e6).collect();
    let data: Vec<_> = hz
        .iter()
        .flat_map(|&f| {
            let (s, c) = (-std::f64::consts::TAU * f * td).sin_cos();
            let x = C::new(c, s);
            let one = C::new(1., 0.);
            let denom = one - x * x * (rho * rho);
            let r = (one - x * x) * rho / denom;
            let t = x * (1. - rho * rho) / denom;
            [r, t, t, r]
        })
        .collect();
    let model = PassiveModel::fit(2, &hz, &data, 0, None).unwrap();
    let reflected = model.step_kernel(0, 0).unwrap();
    let sent = model.step_kernel(1, 0).unwrap();
    assert_eq!(reflected.dc_gain(), 0.);
    assert_eq!(sent.dc_gain(), 1.);
    assert_eq!(sent.step(0.5 * td).unwrap(), 0.);
    assert!((sent.step(1.5 * td).unwrap() - 0.96).abs() < 1e-12);
    assert!((sent.step(3.5 * td).unwrap() - 0.9984).abs() < 1e-12);
    assert!((sent.pulse(3.5 * td, td).unwrap() - 0.0384).abs() < 1e-12);
    assert!((reflected.step(2.5 * td).unwrap() - 0.008).abs() < 1e-12);
    assert!((sent.ramp(4. * td, 2. * td).unwrap() - 0.9792).abs() < 1e-12);
    let ramp = reflected.ramp(5. * td, 5. * td).unwrap();
    assert!((ramp - (2. * 0.2 + 2. * 0.008 + 0.00032) / 5.).abs() < 1e-12);
}

fn import(samples: &[C], policy: &str) -> Output {
    let dir = test_dir::create("m29-import");
    let mut file = "# MHz S RI R 50\n".to_string();
    for (i, z) in samples.iter().enumerate() {
        writeln!(file, "{i} {} {}", z.re, z.im).unwrap();
    }
    fs::write(dir.join("dut.s1p"), file).unwrap();
    fs::write(dir.join("test.sp"),format!("measured load\nP1 a 0 port=1\nYdut a 0 nport file=\"dut.s1p\" {policy}\n.sp lin 5 1meg 3meg\n.end")).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["sp", "--netlist", "test.sp"])
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    result
}

#[test]
fn raw_phase_is_order_independent() {
    let hz: Vec<_> = (0..=48).map(|i| i as f64 * 1e6).collect();
    let delay: Vec<_> = hz
        .iter()
        .map(|&f| {
            let (s, c) = (-f * 2e-7).sin_cos();
            C::new(c, s) * 0.8
        })
        .collect();
    check_sample_causality(&hz, &delay, 1).unwrap();
    let good = import(&delay, "");
    assert!(
        good.status.success(),
        "{}",
        String::from_utf8_lossy(&good.stderr)
    );
    let advance = delay.iter().map(|z| z.conj()).collect::<Vec<_>>();
    let conjugated = hz
        .iter()
        .map(|&f| C::new(0.9, 0.) / C::new(1., -f / 4e6))
        .collect();
    for raw in [advance, conjugated] {
        // This check takes no fitted samples or order. The CLI must
        // preserve the phase diagnostic even when a causal fit fails.
        assert!(check_sample_causality(&hz, &raw, 1)
            .unwrap_err()
            .to_string()
            .contains("nport_noncausal"));
        let out = import(&raw, "");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains(r#""code":"nport_noncausal""#),
            "{err}"
        );
    }
}

#[test]
fn strict_and_clipped() {
    for gain in [1.0008, 1.05] {
        let raw = [C::new(gain, 0.); 16];
        let strict = import(&raw, "");
        assert!(
            !strict.status.success()
                && String::from_utf8_lossy(&strict.stderr).contains("nport_passivity")
        );
        let clip = import(&raw, "passivity=clip");
        assert!(
            clip.status.success(),
            "{}",
            String::from_utf8_lossy(&clip.stderr)
        );
    }
}

#[test]
fn clipping_cannot_hide_a_bad_holdout() {
    // All training points project to unity. A deep notch only at the
    // reserved frequencies must still fail, even with exact training RMS.
    let mut raw = [C::new(1.05, 0.); 16];
    for i in [3, 8, 13] {
        raw[i].re = 0.5;
    }
    let out = import(&raw, "passivity=clip");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        err.contains("nport_fit_residual") && err.contains("clip_distance"),
        "{err}"
    );
    assert!(err.contains("\"limit_db\":-50"), "{err}");
}

#[test]
fn delayed_one_pole_pulse_area() {
    // S21=S12=0.8 exp(-20 ns s)/(1+s/(2 pi 200 MHz)).
    let dir = test_dir::create("delayed-one-pole");
    let mut file = "# MHz S RI R 50\n".to_string();
    for k in 0..=2000 {
        let f = 5. * k as f64;
        let (s, c) = (-std::f64::consts::TAU * f * 0.02).sin_cos();
        let h = C::new(c, s) * 0.8 / C::new(1., f / 200.);
        writeln!(file, "{f} 0 0 {0} {1} {0} {1} 0 0", h.re, h.im).unwrap();
    }
    fs::write(dir.join("dut.s2p"), file).unwrap();
    fs::write(
        dir.join("test.sp"),
        r#"Delayed one-pole channel
V1 s 0 PULSE(0 1 1n 50p 50p 1n 100n)
Rs s a 50
Ydut a 0 y 0 nport file="dut.s2p"
Rl y 0 50
.tran 5n 60n
.meas tran area integ v(y)
.end"#,
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["sim", "--netlist", "test.sp"])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{log}");
    let area: f64 = log
        .lines()
        .find_map(|line| line.strip_prefix("area = "))
        .unwrap_or_else(|| panic!("{log}"))
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!((area / 4.2e-10 - 1.).abs() <= 0.01, "{area:e}");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1472_switch_edges_resolve_fitted_poles_on_slow_ramps() {
    let dir = test_dir::create("switched-poles");
    // Two series 5 ohm + 5 nH arms with a 2 pF shunt at their junction.
    let mut file = String::from("# Hz S RI R 50\n");
    let one = C::new(1., 0.);
    let r = one * 50.;
    for i in 0..=400 {
        let f = i as f64 * 5e7;
        let s = C::new(0., std::f64::consts::TAU * f);
        let z = one * 5. + s * 5e-9;
        let zin = z + one / (s * 2e-12 + one / (z + r));
        let v = zin * 2. / (zin + r);
        let a = v - one;
        let b = (v - one * 2. / (zin + r) * z) * 50. / (z + r);
        write!(file, "{f}").unwrap();
        for p in [a, b, b, a] {
            write!(file, " {} {}", p.re, p.im).unwrap();
        }
        file.push('\n');
    }
    fs::write(dir.join("x.s2p"), file).unwrap();
    let error = |deck: &str, method, reltol, expected: &[f64]| {
        fs::write(dir.join("test.sp"), deck).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["sim", "test.sp", "--method", method, "--reltol", reltol])
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{log}");
        let mut peak = 0_f64;
        for (i, &reference) in expected.iter().enumerate() {
            let key = format!("b{} = ", i + 1);
            let value: f64 = log
                .lines()
                .find_map(|s| s.strip_prefix(&key))
                .unwrap()
                .parse()
                .unwrap();
            peak = peak.max((value - reference).abs());
        }
        peak
    };
    let pad = r#"switched two-port
V1 s 0 1
Vc c 0 PWL(0 0 100n 1)
S1 s in c 0 sm
.model sm sw(vt=0.5 vh=0 ron=0.1 roff=1e9)
Rs in a 30
Rp a 0 1k
Rl b 0 120
Y1 a 0 b 0 nport file="x.s2p"
.tran 0.5n 60n
.meas tran b1 find v(b) at=51n
.meas tran b2 find v(b) at=52n"#;
    let line = "switched line
V1 s 0 1
Vc c 0 pwl(0 0 100n 1)
S1 s d c 0 sm
.model sm sw(vt=0.5 vh=0 ron=1 roff=1e9)
Rs d a 49
Rl b 0 50
W1 a 0 b 0 RLGCMODEL=ln N=1 L=0.2
.model ln W MODELTYPE=RLGC N=1 Lo=350n Co=140p Ro=5 Go=0 Rs=1.5m Gd=0
.tran 10n 60n
.meas tran b1 find v(b) at=52n";
    // A 0.25 ps TMAX resolves the first two nanoseconds after closure.
    for (deck, expected) in [
        (pad, &[0.73582735, 0.73166445][..]),
        (line, &[0.47619506][..]),
    ] {
        for method in ["trap", "gear"] {
            let loose = error(deck, method, "1e-3", expected);
            let tight = error(deck, method, "1e-6", expected);
            assert!(
                loose < 5e-4 && tight < 1e-5 && tight < loose,
                "{deck} {method}: {loose} -> {tight}"
            );
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
