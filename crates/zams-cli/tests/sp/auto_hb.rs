use super::{cell, success, Bench};
use std::{f64::consts::TAU, path::PathBuf, process::Command};

fn diagnostic(text: &str, name: &str) -> f64 {
    text.split_whitespace()
        .filter_map(|s| s.split_once('='))
        .find(|&(key, _)| key == name)
        .unwrap_or_else(|| panic!("missing {name} in {text}"))
        .1
        .parse()
        .unwrap()
}

#[test]
fn issue_1999_autonomous_shooting_rejects_harmonic_order() {
    let bench = Bench::new();
    let deck = lc_tank(100.);
    for (command, options) in [
        ("pss", &["--autonomous"][..]),
        ("pnoise", &["--autonomous", "--frequency", "10k"]),
        ("osc", &[]),
    ] {
        for order in ["banana", "-3", "0", "9"] {
            let args = [options, &["--probe", "v(tank)", "--harmonics", order]].concat();
            let out = bench.analysis(command, "tank.sp", &deck, &args);
            assert_eq!(out.status.code(), Some(2), "{command} {args:?} {out:?}");
            assert!(out.stdout.is_empty());
            assert!(String::from_utf8_lossy(&out.stderr)
                .contains("harmonic balance options require --engine hb"));
        }
    }
}

#[test]
fn issue_2000_zero_bias_control_retains_the_lc_orbit_and_pxf() {
    let bench = Bench::new();
    let run = |control: &str, extra: &[&str]| {
        let deck = format!(
            "LC with supply disturbance
Vdd vdd 0 1.2
{control}
Es vddi vdd nf 0 1
L1 op vddi 100n
C1 op 0 25p
R1 op vddi 1k
B1 op vddi i='-2m*v(op,vddi)+1m*pow(v(op,vddi),3)'
.hb auto 100meg 9 v(op)"
        );
        success(bench.analysis("hb", "lc.sp", &deck, extra))
    };
    let filter = "Vtest nt 0 0\nRf nt nf 100k\nCf nf 0 1p";
    let reference = run("Vtest nf 0 0", &[]);
    let hz = cell(&reference, 1, "fundamental_hz");
    let peak = cell(&reference, 1, "amplitude");
    for control in [filter, "Rx nf 0 1k"] {
        let orbit = run(control, &["--threads", "1"]);
        assert_eq!(orbit, run(control, &["--threads", "4"]));
        assert!((cell(&orbit, 1, "fundamental_hz") / hz - 1.).abs() < 1e-10);
        assert!((cell(&orbit, 1, "amplitude") / peak - 1.).abs() < 1e-10);
    }
    let pxf = run(filter, &["--pxf", "100k,10meg", "--source", "Vtest"]);
    for row in 0..2 {
        assert!((cell(&pxf, row, "f0_hz") / hz - 1.).abs() < 1e-10);
    }
}

#[test]
fn wien_bridge_accepts_the_ideal_gain_output_as_phase_reference() {
    let bench = Bench::new();
    let run = |gain: &str, probe, threads| {
        let deck =
            format!("Wien bridge\nR1 o x 10k\nC1 x p 1n\nR2 p 0 10k\nC2 p 0 1n\n{gain}\n.end");
        bench.analysis(
            "hb",
            "wien.sp",
            &deck,
            &[
                "--autonomous",
                "--probe",
                probe,
                "--fund",
                "15.9k",
                "--band",
                "10k,22k",
                "--harmonics",
                "25",
                "--threads",
                threads,
            ],
        )
    };
    for gain in [
        "B1 o 0 V=3.3*v(p)-0.5*v(p)^3",
        "B1 0 e I=3.3*v(p)-0.5*v(p)^3\nRe e 0 1\nE1 0 o e 0 -1",
    ] {
        let serial = run(gain, "v(o)", "1");
        assert_eq!(serial, run(gain, "v(o)", "4"));
        let out = success(serial);
        let input = success(run(gain, "v(p)", "1"));
        let hz = cell(&out, 1, "fundamental_hz");
        assert!((hz - 15826.68337).abs() < 1e-4);
        assert!((hz - cell(&input, 1, "fundamental_hz")).abs() < 1e-7);
        assert_eq!(cell(&out, 1, "phase_deg"), 0.);
        // The linear bridge gives Vo/Vp = 3 + j(wRC - 1/(wRC)).
        let wrc = TAU * hz * 1e-5;
        let peak = cell(&input, 1, "amplitude") * 3f64.hypot(wrc - wrc.recip());
        assert!((cell(&out, 1, "amplitude") - peak).abs() < 1e-9);
    }
    let fixed = run("V1 o 0 1", "v(o)", "1");
    let error = String::from_utf8_lossy(&fixed.stderr);
    assert!(!fixed.status.success() && fixed.stdout.is_empty());
    assert!(
        error.contains("v(o)") && error.contains("feedback node"),
        "{error}"
    );
}

#[test]
fn coefficient_and_charge_varactors_agree_on_stability_and_phase_noise() {
    let bench = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1041/varactor.sp");
    let measure = |deck: &str| {
        let out = bench.analysis(
            "hb",
            "varactor.sp",
            deck,
            &[
                "--autonomous",
                "--probe",
                "v(tank)",
                "--fund",
                "50meg",
                "--harmonics",
                "25",
                "--cross-check",
            ],
        );
        let diagnostics = String::from_utf8_lossy(&out.stderr).into_owned();
        success(out);
        assert!((diagnostic(&diagnostics, "floquet_phase_re") - 1.).abs() < 1e-6);
        let radius = diagnostic(&diagnostics, "floquet_transverse_radius");
        let noise = success(bench.analysis(
            "pnoise",
            "varactor.sp",
            deck,
            &[
                "--autonomous",
                "--probe",
                "v(tank)",
                "--period",
                "20n",
                "--frequency",
                "10k",
                "--top-k",
                "0",
            ],
        ));
        (radius, cell(&noise, 0, "l_dbc_per_hz"))
    };
    let (radius, level) = measure(deck);
    let (reference, db) = measure(&deck.replace(
        "C='10p*(1+0.05*v(tank))'",
        "Q='10p*(v(tank)+0.025*v(tank)*v(tank))'",
    ));
    assert!((radius - 0.02456).abs() < 1e-4);
    assert!((radius - reference).abs() < 1e-5);
    assert!((level - db).abs() < 0.01, "{level} vs {db}");
}

#[test]
fn plain_autonomous_readouts_reject_unstable_cycles() {
    let bench = Bench::new();
    let pair = include_str!("../../../../tests/fixtures/issues/1185/unstable.sp");
    let hb = bench.analysis(
        "hb",
        "unstable.sp",
        pair,
        &[
            "--autonomous",
            "--probe",
            "v(a)",
            "--fund",
            "4.25meg",
            "--harmonics",
            "9",
            "--report",
            "summary",
        ],
    );
    // The undriven z mode stays exactly at zero during startup but a
    // perturbation grows by exp(1e5 T) on every return to the section.
    let hidden = include_str!("../../../../tests/fixtures/issues/1215/vdp.sp")
        .replace(".end", "Cz z 0 1n\nGz z 0 z 0 -100u\n.end");
    let pss = bench.analysis(
        "pss",
        "hidden.sp",
        &hidden,
        &["--autonomous", "--probe", "v(a)"],
    );
    for out in [hb, pss] {
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{error}");
        assert!(error.contains("transverse Floquet"), "{error}");
    }
}

fn lc_readout(bench: &Bench, analysis: &str, deck: &str, args: &[&str]) -> (String, String) {
    let run = |threads| {
        let args = [args, &["--probe", "v(op)", "--threads", threads]].concat();
        bench.analysis(analysis, "lc.sp", deck, &args)
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    let log = String::from_utf8_lossy(&serial.stderr).into_owned();
    (success(serial), log)
}

#[test]
fn issue_2052_shooting_scales_derivatives_beyond_the_full_projection() {
    let bench = Bench::new();
    let deck = |cap: &str, sections| {
        let mut src = format!(
            "LC oscillator
Vdd vdd 0 1.2
L1 vdd op 2n
{cap}
R1 op vdd 250
B1 op vdd I='-5m*tanh(2*v(op,vdd))'
Ik op 0 PWL(0 0 20p 1m 100p 1m 120p 0)
"
        );
        // Loading an ideal supply changes the dimension but leaves the tank alone.
        let mut prev = "vdd".to_string();
        for i in 1..=sections {
            src.push_str(&format!("Rz{i} {prev} z{i} 1\nCz{i} z{i} 0 .2p\n"));
            prev = format!("z{i}");
        }
        format!("{src}Rg {prev} 0 5k\n.tran 4p 40n\n.end")
    };
    let hz = |src: &str| diagnostic(&lc_readout(&bench, "osc", src, &[]).1, "f0_hz");
    let cap = "C1 op 0 C='1p*(1+0.2*tanh(v(op)-1.2))'";
    let charge = deck("C1 op 0 Q='1p*(v(op)+0.2*log(cosh(v(op)-1.2)))'", 25);
    let reference = hz(&charge);
    assert!((reference - 3.5667e9).abs() < 2e4);
    for n in [20, 25] {
        assert!((hz(&deck(cap, n)) / reference - 1.).abs() < 1e-6);
    }
    let ddt = hz(&deck("B2 op 0 I='1p*ddt(v(op))'", 25));
    assert!((ddt / hz(&deck("C1 op 0 1p", 25)) - 1.).abs() < 1e-10);
    let noise = |src: &str| {
        let args = ["--autonomous", "--frequency", "1meg", "--top-k", "0"];
        let (csv, _) = lc_readout(&bench, "pnoise", src, &args);
        cell(&csv, 0, "l_dbc_per_hz")
    };
    let large = deck(cap, 25);
    assert!((noise(&large) - noise(&charge)).abs() < 0.01);

    // A hidden growing mode must still be detected after scaling.
    let unstable = large.replace(".end", "Cu u 0 1p\nGu u 0 u 0 -100u\n.end");
    let out = bench.analysis("osc", "unstable.sp", &unstable, &["--probe", "v(op)"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("transverse Floquet"));
}

#[test]
fn issue_2053_hb_separates_the_tuning_pole_from_tank_damping() {
    let bench = Bench::new();
    let args = ["--autonomous", "--fund", "3.5g", "--harmonics", "25"];
    for (cap, tau) in [("16n", 0.016), ("22n", 0.022), ("1u", 1.)] {
        let deck = format!(
            "VCO with a slow tuning line
Vdd vdd 0 1.2
L1 vdd op 2n
R1 op vdd 250
B1 op vdd I='-5m*tanh(2*v(op,vdd))'
C1 op vdd Q='1p*v(op,vdd)*(1+0.2*(v(bg)-0.6))'
Vb bias 0 0.6
Rw bias bg 1meg
Cw bg 0 {cap}
Ik op 0 PWL(0 0 20p 1m 100p 1m 120p 0)
.tran 4p 40n
.end"
        );
        let noise = [&args[..], &["--pnoise", "1meg"]].concat();
        let (csv, log) = lc_readout(&bench, "hb", &deck, &noise);
        assert!((cell(&csv, 0, "l_dbc_per_hz") + 127.34).abs() < 0.01);
        // The offset warning reports the slowest decay rate in Hz.
        let rate: f64 = log
            .split_once("decay rate (")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!((TAU * rate * tau - 1.).abs() < 1e-5, "{log}");
        if cap == "22n" {
            let (plain, _) = lc_readout(&bench, "hb", &deck, &args);
            assert_eq!(cell(&plain, 1, "fundamental_hz"), cell(&csv, 0, "f0_hz"));
        }
    }
}

fn shooting(bench: &Bench, deck: &str, probe: &str) -> (f64, f64, usize) {
    let result = bench.analysis("pss", "osc.sp", deck, &["--autonomous", "--probe", probe]);
    let diagnostics = String::from_utf8_lossy(&result.stderr).into_owned();
    let intervals = success(result).lines().count() - 2;
    (
        diagnostic(&diagnostics, "f0_hz"),
        diagnostic(&diagnostics, "swing_pp"),
        intervals,
    )
}

#[test]
fn shooting_waits_for_growth_and_mode_selection() {
    let bench = Bench::new();
    let supply = include_str!("../../../../tests/fixtures/issues/1186/supply.sp");
    let (_, swing, _) = shooting(&bench, supply, "v(a)");
    assert!((swing - 2. * (4_f64 / 3.).sqrt()).abs() < 1e-3);
    let coupled = include_str!("../../../../tests/fixtures/issues/1186/coupled.sp");
    let quad = include_str!("../../../../tests/fixtures/issues/1185/quad.sp");
    for probe in ["v(a)", "v(b)"] {
        let (hz, swing, _) = shooting(&bench, coupled, probe);
        assert!((hz - 5.0319e6).abs() < 500. && (swing - 3.0984).abs() < 1e-3);
        let (hz, swing, _) = shooting(&bench, quad, probe);
        assert!((hz - 5.0525e6).abs() < 500. && (swing - 5.017).abs() < 1e-3);
    }
}

#[test]
fn shooting_refines_the_return_map_with_the_transient_step() {
    let bench = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1215/vdp.sp");
    let (coarse, _, n) = shooting(&bench, deck, "v(a)");
    let (fine, _, m) = shooting(&bench, &deck.replace("1n 10u", "0.1n 10u"), "v(a)");
    // Compare against the independently converged HB frequency. The
    // fixed 256-interval waveform was about 122 Hz low at every step.
    let reference = 5_031_663.426;
    assert!(m > n && 1. / (fine * m as f64) <= 1e-10);
    assert!((fine - reference).abs() < (coarse - reference).abs() / 20.);
    assert!((fine - reference).abs() < 3.);
    let stiff = deck
        .replace("-2m*", "-120m*")
        .replace("+1m*", "+60m*")
        .replace("1n 10u", "1n 10u 0 0.1n");
    let (hz, _, _) = shooting(&bench, &stiff, "v(a)");
    assert!((hz - 3_187_382.4).abs() < 10., "{hz}");
}

#[test]
fn crystal_q_100000_cards_spectrum_and_pss() {
    // Butterworth–Van Dyke quartz resonator, 10 MHz series resonance.
    let ws = TAU * 10e6;
    let cm = 20e-15;
    let c0 = 2e-12;
    let lm = 1. / (ws * ws * cm);
    let rm = ws * lm / 1e5;
    let wp = ws * (1_f64 + cm / c0).sqrt();
    let x = wp * lm - 1. / (wp * cm);
    let loss = rm / (rm * rm + x * x);
    // At gain 2 the mean incremental conductance at unit amplitude is
    // zero. Damp the common charge mode while keeping the 1 V fundamental.
    let gain = 3.;
    // Ground Rm so shooting resolves its small drop directly, without
    // subtracting the large internal voltages of the series arm.
    let circuit = format!("Quartz\nCm x i {cm:e}\nC0 x 0 {c0:e}\nRm j 0 {rm:e}\nLm i j {lm:e}\nBnl x 0 I=-{:e}*v(x)+{:e}*v(x)*v(x)*v(x)\n",
        gain * loss, 4. * (gain - 1.) * loss / 3.);
    let bench = Bench::new();
    let deck = format!("{circuit}.param freq=10meg\n.hb auto fund={{freq}} harmonics=7 probe=v(x)");
    let serial = success(bench.analysis("hb", "xtal.sp", &deck, &["--threads", "1"]));
    let cli = [
        "--autonomous",
        "--probe",
        "v(x)",
        "--fund",
        "10meg",
        "--harmonics",
        "7",
        "--threads",
        "20",
    ];
    assert_eq!(
        serial,
        success(bench.analysis("hb", "xtal.sp", &circuit, &cli))
    );
    assert_eq!(
        serial,
        success(bench.analysis("hb", "xtal.sp", &format!("{circuit}.hb auto"), &cli[1..]))
    );
    let rows: Vec<_> = serial
        .lines()
        .skip(1)
        .map(|line| {
            line.split(',')
                .skip(1)
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect();
    assert_eq!(rows.len(), 8);
    let hz = rows[1][0];
    assert!((TAU * hz / wp - 1.).abs() < 2e-8);
    assert!((rows[1][3] - 1.).abs() < 1e-5);
    assert_eq!(rows[1][4], 0.);
    let wave = success(bench.analysis(
        "pss",
        "xtal.sp",
        &deck,
        &["--autonomous", "--engine", "hb", "--cross-check"],
    ));
    let mut lines = wave.lines();
    assert_eq!(lines.next(), Some("time_s,v(x)"));
    let wave: Vec<_> = lines
        .map(|line| {
            let (t, x) = line.split_once(',').unwrap();
            (t.parse::<f64>().unwrap(), x.parse::<f64>().unwrap())
        })
        .collect();
    assert_eq!(wave[0].0, 0.);
    assert_eq!(wave[0].1, wave.last().unwrap().1);
    assert!((wave.last().unwrap().0 * hz - 1.).abs() < 2e-15);
    for (t, x) in wave {
        let want = rows[1..].iter().fold(rows[0][3], |sum, r| {
            sum + r[3] * (TAU * r[2] * t + r[4].to_radians()).cos()
        });
        assert!((x - want).abs() < 1e-13);
    }
}

#[test]
fn rejects_forced_source_and_conflicting_modes() {
    let bench = Bench::new();
    let card = "tank\nL1 x 0 1u\nC1 x 0 1p\nI1 0 x SIN(0 1m 159meg)\n.hb auto 159meg 7 v(x)";
    for (args, message) in [
        (&[][..], "DC sources"),
        (
            &["--pac", "1k"],
            "incompatible with autonomous single-tone HB",
        ),
        (
            &["--tones", "1k,2k"],
            "incompatible with autonomous single-tone HB",
        ),
        (&["--probe", "i(l1)"], "expected V("),
    ] {
        let out = bench.analysis("hb", "bad.sp", card, args);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(message),
            "{:?}",
            out.stderr
        );
    }
}

#[test]
fn psp103_ngspice47_shooting_and_floquet() {
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !bundle.exists() {
        eprintln!("Skipping PSP103 LC oscillator: OSDI bundle unavailable");
        return;
    }
    let bench = Bench::new();
    let script = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/sp/auto_hb.py");
    let output = Command::new(super::PYTHON)
        .current_dir(&bench.0)
        .arg(script)
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(zams_api::clean_canonicalize(&bundle).unwrap())
        .output()
        .unwrap();
    eprint!("{}", success(output));
}

#[test]
fn van_der_pol_cross_check_ignores_unresolved_harmonics() {
    // v'' + 0.1 (v² - 1) v' + v = 0. Harmonic 15 is below shooting resolution.
    let bench = Bench::new();
    for k in [15, 17, 21] {
        let deck = format!(
            "Van der Pol
C1 x 0 1
L1 x 0 1
B1 x 0 I=-0.1*v(x)+0.03333333333333333*v(x)*v(x)*v(x)
.hb auto 0.16 {k} v(x)"
        );
        let out = bench.analysis("hb", "vdp.sp", &deck, &["--cross-check"]);
        let diagnostics = String::from_utf8_lossy(&out.stderr);
        assert!(
            diagnostics.contains("max_harmonic_error_db="),
            "K={k}: {diagnostics}"
        );
        assert_eq!(success(out).lines().skip(1).count(), k + 1);
    }
}

#[test]
fn varactor_cross_check_keeps_harmonics_below_shooting_resolution() {
    // #480: H12 was resolved by HB but failed a 0.5 dB comparison against
    // a shooting estimate that differed by only a few picovolts.
    let deck = "Varactor LC oscillator
L1 tank 0 10n
C1 tank 0 10p
R1 tank 0 1k
B1 tank 0 I={-0.0032*v(tank) + 0.002*v(tank)*v(tank)*v(tank)}
Cc tank var 100p
Vtune tune 0 3
Rbias tune var 10k
Dvar 0 var dvar
.model dvar D(IS=1e-16 CJO=4p VJ=0.8 M=0.5)
.hb auto 463meg 7 v(tank)";
    let out = Bench::new().analysis(
        "hb",
        "vco.sp",
        deck,
        &["--autonomous", "--cross-check", "--harmonics", "15"],
    );
    let diagnostics = String::from_utf8_lossy(&out.stderr);
    assert!(
        diagnostics.contains("max_harmonic_error_db="),
        "{diagnostics}"
    );
    let spectrum = success(out);
    assert_eq!(cell(&spectrum, 15, "harmonic"), 15.);
    assert!((cell(&spectrum, 1, "amplitude") - 1.18).abs() < 0.01);
    assert!((1e-12..1e-9).contains(&cell(&spectrum, 12, "amplitude")));
}

#[test]
fn cross_check_rejects_an_unstable_transverse_mode() {
    // Unit-radius Stuart–Landau orbit in x,y. The decoupled z equation has
    // multiplier exp(0.1*T), invisible in the probe's Fourier spectrum.
    let deck = "oscillator
Cx x 0 1
Cy y 0 1
Bx x 0 I=0.2*v(x)*(v(x)*v(x)+v(y)*v(y)-1)+v(y)
By y 0 I=0.2*v(y)*(v(x)*v(x)+v(y)*v(y)-1)-v(x)
Cz z 0 1
Gz z 0 z 0 -0.1
.hb auto 0.16 3 v(x)";
    let bench = Bench::new();
    let output = bench.analysis("hb", "unstable.sp", deck, &["--cross-check"]);
    assert!(!output.status.success() && output.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("Floquet check failed"),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn lc_tank(q: f64) -> String {
    let c = 200e-12;
    let loss = f64::sqrt(c / 50e-9) / q;
    // A parallel LC with cubic sustaining current and unit peak voltage.
    format!(
        "parallel LC
L1 tank 0 50n
C1 tank 0 200p
Rloss tank 0 {:e}
Blimit tank 0 I=-{:e}*v(tank)+{:e}*v(tank)*v(tank)*v(tank)
.hb auto 50meg 15 v(tank)
.tran 100p 1u",
        loss.recip(),
        2. * loss,
        4. * loss / 3.
    )
}

#[test]
fn hb_leeson_and_jitter_match_analytic_lc_at_both_worker_counts() {
    let bench = Bench::new();
    let q = 1e5;
    let deck = lc_tank(q);
    let args = [
        "--pnoise",
        "10k,100k,1meg",
        "--autonomous",
        "--threads",
        "1",
    ];
    let out = success(bench.analysis("hb", "lc.sp", &deck, &args));
    let mut parallel = args;
    parallel[4] = "20";
    assert_eq!(
        out,
        success(bench.analysis("hb", "lc.sp", &deck, &parallel))
    );
    let alias = [
        "--autonomous",
        "--engine",
        "hb",
        "--frequency",
        "10k,100k,1meg",
    ];
    assert_eq!(
        out,
        success(bench.analysis("pnoise", "lc.sp", &deck, &alias))
    );
    let rows = super::csv(&out);
    assert_eq!(rows.len(), 3);
    let c = 200e-12;
    let ktg = 1.380649e-23 * 300.15 * f64::sqrt(c / 50e-9) / q;
    let mut previous: Option<f64> = None;
    for (row, df) in rows.iter().zip([1e4, 1e5, 1e6]) {
        let [offset, db, f0, diffusion, period, lo, hi, integrated] = row[..] else {
            panic!("wrong HB PNoise columns")
        };
        assert_eq!([offset, lo, hi], [df, 1e4, 1e6]);
        let want = ktg / (TAU * df * c).powi(2);
        assert!((db - 10. * want.log10()).abs() <= 0.2);
        if let Some(last) = previous {
            assert!((last - db - 20.).abs() < 1e-7);
        }
        previous = Some(db);
        assert!((period.powi(2) * f0 / diffusion - 1.).abs() < 1e-13);
        // Integrate the independent Leeson far-offset asymptote in linear units.
        let expected = (2. * ktg * (1. / lo - 1. / hi)).sqrt() / (TAU * c * TAU * f0);
        assert!((integrated / expected - 1.).abs() < 1e-5);
    }
}

#[test]
fn mid_q_hb_phase_noise_matches_shooting() {
    let bench = Bench::new();
    let deck = lc_tank(5.);
    let args = [
        "--autonomous",
        "--probe",
        "v(tank)",
        "--frequency",
        "0,10k,100k,1meg",
        "--top-k",
        "0",
    ];
    let hb = success(bench.analysis(
        "pnoise",
        "lc.sp",
        &deck,
        &[&args[..], &["--engine", "hb"]].concat(),
    ));
    let kicked = format!("{deck}\nIkick 0 tank PWL(0 0 1n 100m 2n 0)");
    let reference = success(bench.analysis("pnoise", "lc.sp", &kicked, &args));
    let levels = |s: &str| {
        s.lines()
            .skip(1)
            .map(|r| {
                let mut fields = r.split(',').map(|v| v.parse::<f64>().unwrap());
                (fields.next().unwrap(), fields.next().unwrap())
            })
            .collect::<Vec<_>>()
    };
    let hb = levels(&hb);
    let reference = levels(&reference);
    assert_eq!((hb.len(), reference.len()), (4, 4));
    for ((df, value), (ref_df, expected)) in hb.into_iter().zip(reference) {
        assert_eq!(df, ref_df);
        assert!(
            (value - expected).abs() <= 0.2,
            "{df} Hz: HB {value} vs shooting {expected}"
        );
    }
}

#[test]
fn hb_tuning_and_pushing_match_central_differences() {
    let bench = Bench::new();
    let tuned = |tune: f64, supply: f64| {
        let spring = format!(
            "Vtune tune 0 {tune}
Vdd supply 0 {supply}
L1 tank fb 50n
Bspring fb 0 V=-(v(tune)-0.2*v(supply))*v(tank)"
        );
        lc_tank(50.).replace("L1 tank 0 50n", &spring)
    };
    let deck = tuned(0.04, -0.2);
    let args = ["--sens", "Vtune,Vdd", "--threads", "1"];
    let out = success(bench.analysis("hb", "lc.sp", &deck, &args));
    let mut parallel = args;
    parallel[3] = "20";
    assert_eq!(
        out,
        success(bench.analysis("hb", "lc.sp", &deck, &parallel))
    );
    let mut lines = out.lines();
    assert_eq!(lines.next(), Some("f0_hz,source,df0_dp,units"));
    let step = 1e-4;
    for (source, dx, dy) in [("vtune", step, 0.), ("vdd", 0., step)] {
        let row: Vec<_> = lines.next().unwrap().split(',').collect();
        assert_eq!(row[1].trim_matches('"'), source);
        assert_eq!(row[3], "\"Hz/V\"");
        let gain = row[2].parse::<f64>().unwrap();
        let f = |s: f64| {
            let perturbed = tuned(0.04 + s * dx, -0.2 + s * dy);
            let csv = success(bench.analysis("hb", "lc.sp", &perturbed, &["--spectrum"]));
            csv.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        let central = (f(1.) - f(-1.)) / (2. * step);
        assert!(
            (gain / central - 1.).abs() < 1e-6,
            "{source}: {gain} vs {central}"
        );
    }
    assert!(lines.next().is_none());
}

#[test]
fn colpitts_pxf_resolves_close_in_phase_and_keeps_other_offsets() {
    let bench = Bench::new();
    let deck = "Colpitts
.model qn npn is=1e-16 bf=100 vaf=50 rb=30 re=1 rc=5 cje=5f cjc=3f tf=.5p br=2
Vcc vcc 0 5
Vb b0 0 1.35
Rb b0 b 100
Cb b 0 10p
L1 vcc c 1n
Rp vcc c 700
C1 c e .6p
C2 e 0 2.4p
Re e 0 1k
Q1 c b e qn
.end";
    let run = |input: &str, threads, extra: &[&str]| {
        let mut args = vec![
            "--autonomous",
            "--probe",
            "v(c)",
            "--fund",
            "7.25g",
            "--harmonics",
            "31",
            "--threads",
            threads,
        ];
        args.extend(extra);
        bench.analysis("hb", "vco.sp", input, &args)
    };
    // At low offset, FM tends to the tuning slope and AM to d(log amplitude)/dV.
    let spectrum = |bias| success(run(&deck.replace("1.35", bias), "1", &["--spectrum"]));
    let lo = spectrum("1.349");
    let hi = spectrum("1.351");
    let df = (cell(&hi, 1, "fundamental_hz") - cell(&lo, 1, "fundamental_hz")) / 0.002;
    let (a, b) = (cell(&lo, 1, "amplitude"), cell(&hi, 1, "amplitude"));
    let am = (b - a) / (0.001 * (b + a));
    let slope = cell(&success(run(deck, "1", &["--sens", "Vb"])), 0, "df0_dp");
    assert!((slope / df - 1.).abs() < 1e-6);
    let pxf = |threads, grid| run(deck, threads, &["--pxf", grid, "--source", "Vb"]);
    let grid = "100k,20k,10k,1k,100,10,1";
    let csv = success(pxf("1", grid));
    assert_eq!(csv, success(pxf("4", grid)));
    let offsets = [1e5, 2e4, 1e4, 1e3, 100., 10., 1.];
    assert_eq!(csv.lines().count(), offsets.len() + 1);
    for (i, offset) in offsets.into_iter().enumerate() {
        assert_eq!(cell(&csv, i, "offset_hz"), offset);
        let fm = cell(&csv, i, "fm_pm_hz");
        let gain = cell(&csv, i, "am_real");
        assert!(
            (fm / slope.abs() - 1.).abs() < 2e-6,
            "{offset} Hz: {fm} vs {slope}"
        );
        assert!((-offset * cell(&csv, i, "pm_imag") / slope - 1.).abs() < 2e-6);
        assert!((gain / am - 1.).abs() < 1e-4, "{offset} Hz: {gain} vs {am}");
    }
    // A sub-ulp offset rounds to the carrier. Keep both neighboring solves.
    let partial = pxf("1", "100k,1n,1k");
    assert_eq!(partial.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&partial.stderr).contains("aliasing"));
    let rows = String::from_utf8(partial.stdout).unwrap();
    let expected: Vec<_> = csv.lines().collect();
    assert_eq!(
        rows.lines().collect::<Vec<_>>(),
        [expected[0], expected[1], expected[4]]
    );

    // At 100 microhertz the grid is distinct but the solved residual fails.
    // The first failure determines the exit code in either order.
    for (grid, code) in [("100u,1n,1k", 4), ("1n,100u,1k", 3)] {
        let out = pxf("1", grid);
        assert_eq!(out.status.code(), Some(code), "{out:?}");
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            error.contains("conversion residual") && error.contains("aliasing"),
            "{error}"
        );
        let rows = String::from_utf8(out.stdout).unwrap();
        assert_eq!(rows.lines().collect::<Vec<_>>(), [expected[0], expected[4]]);
    }

    let typo = run(deck, "1", &["--pxf", "1n,1k", "--source", "Rb"]);
    assert_eq!(typo.status.code(), Some(3));
    assert!(typo.stdout.is_empty());
    let error = String::from_utf8_lossy(&typo.stderr);
    assert_eq!(error.matches("unknown autonomous PXF source").count(), 1);
    assert!(!error.contains("offset"), "{error}");

    // This offset lies below f0/2 only at the first bias.
    let stepped = run(
        &deck.replace("Vb b0 0 1.35", ".param bias=1.35\nVb b0 0 {bias}"),
        "4",
        &[
            "--set",
            "bias=1.349,1.351",
            "--pxf",
            "3.62505g",
            "--source",
            "Vb",
        ],
    );
    assert_eq!(stepped.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&stepped.stderr).contains("offset < f0/2"));
    let rows = String::from_utf8(stepped.stdout).unwrap();
    assert_eq!(rows.lines().count(), 2);
    assert_eq!(cell(&rows, 0, "bias"), 1.349);
    assert_eq!(cell(&rows, 0, "offset_hz"), 3.62505e9);
}

#[test]
fn hb_pnoise_checks_configured_bsim4_flicker() {
    let root = zams_cli::env_compat::osdi_dir(None).unwrap();
    let lib = root.join("osdi/bsim4_ecl.osdi");
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !lib.try_exists().unwrap() {
        return;
    }
    let lib = zams_api::clean_canonicalize(&lib).unwrap();
    let bench = Bench::new();
    let run = |kf, flicker| {
        let deck = format!("BSIM4 LC
.model nx nmos level=54 tnom=27 vth0=.45 k1=.53 k2=-.0186 toxe=3n u0=0.04 vsat=1.2e5 rdsw=150 cgso=3e-10 cgdo=3e-10 cjs=1e-3 tnoimod=0 fnoimod=0 kf={kf}
Vdd vdd 0 1.2
L1 vdd a 5n
L2 vdd b 5n
R1 vdd a 200
R2 vdd b 200
C1 a 0 3p
C2 b 0 3p
M1 a b t 0 nx w=20u l=0.18u
M2 b a t 0 nx w=20u l=0.18u
It t 0 2m
Ct t 0 0.2p
.end");
        let mut args = vec![
            "--autonomous",
            "--osdi",
            lib.to_str().unwrap(),
            "--probe",
            "v(a,b)",
            "--fund",
            "1.2g",
            "--harmonics",
            "31",
            "--pnoise",
            "100k",
            "--threads",
            "1",
        ];
        if flicker {
            args.push("--flicker");
        }
        bench.analysis("hb", "vco.sp", &deck, &args)
    };
    let white = success(run("0", false));
    assert!(cell(&white, 0, "diffusion_s") > 0. && cell(&white, 0, "sigma_dT_s") > 0.);
    assert!((cell(&white, 0, "l_dbc_per_hz") + 100.6183).abs() < 0.001);
    let rejected = run("1e-24", false);
    assert_eq!(rejected.status.code(), Some(3));
    assert!(rejected.stdout.is_empty());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("--flicker"));
    let colored = success(run("1e-24", true));
    assert!(cell(&colored, 0, "flicker_phase_psd") > 0.);
}

#[test]
fn hb_pnoise_rejects_psp103_flicker_declaration_before_startup() {
    let root = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !root.try_exists().unwrap() {
        return;
    }
    let root = zams_api::clean_canonicalize(&root).unwrap();
    let lib = root.join("osdi/psp103.osdi");
    let deck = include_str!("../analysis/lc_vco.sp.in")
        .replace(
            "@MODEL@",
            root.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod")
                .to_str()
                .unwrap(),
        )
        .replace("@OSDI@", lib.to_str().unwrap())
        .replace("@VCTRL@", "1.8")
        .replace("@CONTROL@", "");
    let bench = Bench::new();
    for (cmd, mode) in [
        ("pnoise", &["--engine", "hb"][..]),
        ("hb", &["--pnoise"][..]),
    ] {
        for workers in ["1", "20"] {
            let args = [
                &[
                    "--autonomous",
                    "--fund",
                    "7g",
                    "--probe",
                    "v(x)",
                    "--frequency",
                    "1meg",
                    "--threads",
                    workers,
                ][..],
                mode,
            ]
            .concat();
            let out = bench.analysis(cmd, "lc.sp", &deck, &args);
            assert!(!out.status.success() && out.stdout.is_empty());
            assert!(
                String::from_utf8_lossy(&out.stderr).contains("declared 1/f"),
                "{out:?}"
            );
        }
    }
}

#[test]
fn hb_single_offset_explicit_band_includes_the_lorentzian_core() {
    let bench = Bench::new();
    let deck = format!("{}\nIctrl 0 sense 1m\nVsense sense 0 0", lc_tank(5.));
    let out = bench.analysis(
        "pnoise",
        "lc.sp",
        &deck,
        &[
            "--autonomous",
            "--engine",
            "hb",
            "--period",
            "20n",
            "--frequency",
            "10k",
            "--jitter-band",
            "0,1e-4",
            "--sens",
            "Ictrl,Vsense",
            "--json",
        ],
    );
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("below the oscillator linewidth"),
        "{out:?}"
    );
    let json = super::json::parse(&success(out));
    let rows = json["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 2);
    for (row, (source, unit)) in rows.iter().zip([("ictrl", "Hz/A"), ("vsense", "Hz/V")]) {
        let (f0, c) = (row.at(2), row.at(3));
        assert_eq!((row.at(5), row.at(6)), (0., 1e-4));
        // Independent midpoint quadrature of the linear SSB spectrum.
        let rate = c * f0.powi(2);
        let step = 1e-4 / 1024.;
        let area: f64 = (0..1024)
            .map(|i| {
                let df = (f64::from(i) + 0.5) * step;
                step * rate / ((std::f64::consts::PI * rate).powi(2) + df.powi(2))
            })
            .sum();
        assert!((row.at(7) * TAU * f0 / (2. * area).sqrt() - 1.).abs() < 1e-7);
        assert_eq!(row.array()[8].string(), source);
        assert_eq!(row.at(9), 0.);
        assert_eq!(row.array()[10].string(), unit);
    }
    for (args, reason) in [
        (
            &["--pnoise", "1k", "--jitter-band", "2k,1k"][..],
            "--jitter-band",
        ),
        (&["--pnoise", "-1"], "nonnegative"),
        (&["--pnoise", "1k", "--start", "10k"], "only one"),
        (
            &["--pnoise", "1k", "--sens", "Vunknown"],
            "unknown independent DC source",
        ),
    ] {
        let out = bench.analysis("hb", "lc.sp", &deck, args);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{out:?}"
        );
    }
}

#[test]
fn hb_integrates_a_narrow_tuning_resonance_inside_the_jitter_band() {
    let bench = Bench::new();
    let deck = "LC VCO with a Q=50 tuning filter
L1 a 0 100n
C1 a 0 8p
B1 a 0 I='-2m*v(a)+4m*v(a)*v(a)*v(a)'
R1 a 0 2k
Dv a t dv
.model dv d(is=1e-18 cjo=40p vj=0.8 m=0.5)
Vt vt 0 3
Rn vt n 10k
E1 y 0 n 0 1
Rf y x 2
Lf x t 10u
Cf t 0 1n
I0 a 0 PWL(0 0 1n 1m 5n 1m 6n 0)
.tran 50p 4u
.end";
    // Independent log-grid integration of the offset spectrum (801 points
    // in the jitter band, 2001 points from 100 Hz to f0/2 for sigma_dT).
    let mut previous = 0.;
    for band in ["100k,10meg", "100k,11meg", "100k,20meg"] {
        let args = [
            "--autonomous",
            "--probe",
            "v(a)",
            "--fund",
            "100meg",
            "--harmonics",
            "9",
            "--pnoise",
            "1meg",
            "--jitter-band",
            band,
        ];
        let csv = success(bench.analysis("hb", "vco.sp", deck, &args));
        let jitter = cell(&csv, 0, "integrated_rms_jitter_s") * 1e15;
        let period = cell(&csv, 0, "sigma_dT_s") * 1e15;
        assert!((period - 66.5).abs() < 0.2, "{period} fs");
        assert!((jitter - 717.1).abs() < 0.5, "{band}: {jitter} fs");
        assert!(jitter >= previous, "{band}: {jitter} < {previous}");
        previous = jitter;
    }
}
