use std::f64::consts::TAU;

#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../v0300/mod.rs"]
mod v0300;
use v0300::Bench;

// For the smooth ideal switch in pnoise_sampler.sp, G(t)/C = sin^4(pi t).
// The capacitor is at thermal equilibrium at every phase. Its covariance at
// positive lag u is (kT/C) exp(A(t)-A(t+u)), where A is the integral of G/C.
// Average over t, then Fourier transform in u using a geometric series for
// all complete periods. This is the continuous one-sided spectrum.
fn switch_rc_psd(hz: f64) -> f64 {
    let a = |t: f64| 0.375 * t - (TAU * t).sin() / (2. * TAU) + (2. * TAU * t).sin() / (16. * TAU);
    let decay = (-0.375_f64).exp();
    let w = TAU * hz;
    let n = 128;
    let mut integral = 0.;
    for j in 0..n {
        let u = (j as f64 + 0.5) / n as f64;
        let weight = (w * u).cos() - decay * (w * (1. - u)).cos();
        for i in 0..n {
            let t = i as f64 / n as f64;
            integral += (a(t) - a(t + u)).exp() * weight;
        }
    }
    let kt_c = 1.380649e-23 * 300.15 / 1e-3;
    4. * kt_c * integral / ((n * n) as f64 * (1. - 2. * decay * w.cos() + decay * decay))
}

#[test]
fn ideal_switch_rc_average_pnoise_matches_covariance_shooting_and_hb() {
    let b = Bench::new();
    b.write("rc.sp", include_str!("../analysis/pnoise_sampler.sp"));
    let spectrum = |extra: &[&str]| {
        let args = [
            "pss",
            "--pnoise",
            "--netlist",
            "rc.sp",
            "--probe",
            "v(out)",
            "--period",
            "1",
            "--frequency",
            "0.01,0.2",
            "--readout",
            "average",
            "--threads",
            "1",
        ];
        let csv = b.run(&[&args[..], extra].concat(), 0);
        let mut rows = csv.lines().skip(1);
        let bins = [0.01, 0.2].map(|hz| {
            let mut cells = rows.next().unwrap().split(',');
            assert_eq!(cells.next().unwrap().parse::<f64>().unwrap(), hz);
            cells.next().unwrap().parse::<f64>().unwrap()
        });
        assert!(rows.next().is_none());
        bins
    };
    let shooting = spectrum(&[]);
    let hb = spectrum(&["--engine", "hb", "--harmonics", "9"]);
    for (i, hz) in [0.01, 0.2].into_iter().enumerate() {
        let psd = [switch_rc_psd(hz), shooting[i], hb[i]];
        assert!(psd.iter().all(|&p| p.is_finite() && p > 0.));
        let [lo, _, hi] = {
            let mut sorted = psd;
            sorted.sort_by(f64::total_cmp);
            sorted
        };
        let spread = 10. * (hi / lo).log10();
        println!("{hz} Hz covariance, shooting, HB {psd:?}, spread {spread} dB");
        assert!(spread <= 0.2);
    }
}

#[test]
fn negative_raw_psd_at_one_phase_fails_pnoise_without_publishing_bins() {
    let b = Bench::new();
    // Keep load-time qualification valid. Trigger the mock's negative
    // density on the reverse half-cycle under a positive white floor.
    let mock = include_str!("../../../zams-osdi/tests/osdi_mock/mock_resistor.c")
        .replace("if (freq > 100.) dst", "if (i->op < -1e-3) dst");
    b.write("reverse.c", &mock);
    b.write("reverse.sp", "* reverse bias\n.model dut resistor\nN1 out 0 dut\nI1 0 out sin(0 2m 1meg)\n.tran 10n 1u\n.end\n");
    let args = [
        "pss",
        "--pnoise",
        "--netlist",
        "reverse.sp",
        "--osdi",
        "reverse.osdi",
        "--period",
        "1u",
        "--frequency",
        "1k,10k",
        "--probe",
        "v(out)",
        "--readout",
        "average",
        "--threads",
        "1",
        "--json",
    ];
    // Exercise a negative white source with flicker enabled, then a raw
    // colored source without a typed law, even on a white-only request.
    for (source, flags, mode) in [
        (
            0,
            ["-DNEGATIVE_WHITE_PSD", "-DZERO_COLORED_PSD"],
            &["--flicker"][..],
        ),
        (1, ["-DBAD_COLORED_PSD", "-DBAND_COLORED_PSD"], &[]),
    ] {
        native::compile(
            &b.0.join("reverse.c"),
            &b.0.join("reverse.osdi"),
            &["-DVERSION_04", flags[0], flags[1]],
        );
        for engine in [&[][..], &["--engine", "hb", "--harmonics", "9"]] {
            let report = b.run(&[&args[..], mode, engine].concat(), 5);
            assert!(
                report.contains(&format!("noise source {source} at 1 Hz has PSD -")),
                "{report}"
            );
            assert!(
                report.contains("INCONCLUSIVE") && report.contains("\"runs\":[]"),
                "{report}"
            );
        }
    }
}

#[test]
fn driven_pnoise_checks_noise_bandwidth_even_on_a_quiet_orbit() {
    let b = Bench::new();
    let run = |resistance: &str, step: &str, readout: &str, threads: &str| {
        b.write(
            "sample.sp",
            &format!(
                "track and hold
Vin in 0 dc 0
Vck ck 0 PULSE(0 1 100n 20n 20n 400n 1u)
Rsw in out {resistance}
C1 out 0 1p
.tran {step} 5u
.end"
            ),
        );
        std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args([
                "pss",
                "--pnoise",
                "--netlist",
                "sample.sp",
                "--period",
                "1u",
                "--probe",
                "v(out)",
                "--frequency",
                "10k,20k,30k",
                "--readout",
                readout,
                "--threads",
                threads,
            ])
            .output()
            .unwrap()
    };
    let switch = "r='1/(1e-9+1e-2*v(ck))'";
    for (r, h, readout) in [
        (switch, "5n", "sampled"),
        (switch, "5n", "average"),
        ("r='1/(1e-9+v(ck))'", "2n", "sampled"),
        ("1k", "5n", "sampled"),
    ] {
        let failed = run(r, h, readout, "1");
        assert_eq!(failed.status.code(), Some(5), "{failed:?}");
        assert!(failed.stdout.is_empty());
        let message = String::from_utf8(failed.stderr).unwrap();
        assert!(
            message.contains("mesh") && message.contains(".tran"),
            "{message}"
        );
    }
    // Full thermal settling between samples gives one-sided 2 kT/(C fs).
    let expected = 2. * 1.380649e-23 * 300.15 / (1e-12 * 1e6);
    for (r, step) in [(switch, "1n"), (switch, "0.2n"), ("1k", "0.2n")] {
        let fine = run(r, step, "sampled", "1");
        assert!(fine.status.success(), "{fine:?}");
        assert_eq!(fine.stdout, run(r, step, "sampled", "4").stdout);
        let csv = String::from_utf8(fine.stdout).unwrap();
        assert_eq!(csv.lines().count(), 4);
        for row in csv.lines().skip(1) {
            let psd: f64 = row.split_once(',').unwrap().1.parse().unwrap();
            assert!((psd / expected - 1.).abs() < 0.02, "{row}");
        }
    }
}

#[test]
fn pnoise_refines_a_breakpoint_limited_shooting_mesh() {
    let b = Bench::new();
    // 100 intervals, all shorter than the nominal period/64 fine cap.
    b.write(
        "mesh.sp",
        "breakpoint mesh
Vck ck 0 PULSE(0 1 0 10n 10n 0 20n)
R1 out 0 1k
C1 out 0 1n
.tran 100n 1u
.end",
    );
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args([
            "pss",
            "--pnoise",
            "--netlist",
            "mesh.sp",
            "--period",
            "1u",
            "--probe",
            "v(out)",
            "--frequency",
            "10k",
        ])
        .output()
        .unwrap();
    assert!(run.status.success(), "{run:?}");
    let log = String::from_utf8(run.stderr).unwrap();
    let h: f64 = log
        .split_once("pnoise_mesh_step_s=")
        .unwrap()
        .1
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!(h < 10e-9, "{log}");
}

#[test]
fn sampled_pnoise_resolves_fast_rc_on_a_smooth_drive() {
    let b = Bench::new();
    b.write(
        "smooth.sp",
        "sampled RC
Vin in 0 sin(0 1 1meg)
R1 in out 1k
C1 out in 1p
.tran 10n 2u
.end",
    );
    let csv = b.run(
        &[
            "pss",
            "--pnoise",
            "--netlist",
            "smooth.sp",
            "--period",
            "1u",
            "--frequency",
            "100k",
            "--probe",
            "v(out)",
            "--readout",
            "sampled",
        ],
        0,
    );
    // The sample interval spans 1000 time constants. Uncorrelated
    // samples of variance kT/C give a flat one-sided PSD of 2 kT/(C fs).
    let expected = 2. * 1.380649e-23 * 300.15 / (1e-12 * 1e6);
    let row = csv.lines().nth(1).unwrap();
    let psd: f64 = row.split_once(',').unwrap().1.parse().unwrap();
    assert!((psd / expected - 1.).abs() < 0.02, "{row}");
}
