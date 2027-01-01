use super::{osdi_dir, success, Bench};
use std::f64::consts::PI;

const PROBE: &[&str] = &["--probe", "v(out)"];
const RC: &str = "thermal RC\nR1 out 0 1k\nC1 out 0 1p\n.tran 0.1n 8n 0 0.1n";
const SEED: &str = "18446744073709551615";

#[test]
fn mixed_spice_noise_seeds_accept_integral_scales_and_exponents() {
    let bench = Bench::new("trannoise-scaled-seed");
    let run = |body: &str| success(bench.output(body, "sim", PROBE));
    let mixed = RC.replace(
        "thermal RC\nR1 out 0 1k",
        "simulator lang=spectre\nR1 (out 0) resistor r=1k\nsimulator lang=spice",
    );
    for (literal, seed) in [
        ("1k", "1000"),
        ("1e3", "1000"),
        ("18446744073709551.615k", SEED),
    ] {
        let reference = run(&format!("{RC}\n.trannoise fmax=500meg seed={seed}"));
        for card in [
            format!(".trannoise fmax=500meg seed={literal}"),
            format!(".options trannoise_fmax=500meg trannoise_seed={literal}"),
        ] {
            for body in [RC, &mixed] {
                assert_eq!(run(&format!("{body}\n{card}")), reference);
            }
        }
    }
    for body in [RC, &mixed] {
        let deck = format!("{body}\n.trannoise fmax=500meg seed=1.000000000000000001k");
        let out = bench.output(&deck, "sim", PROBE);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("unsigned integer"));
    }
}

#[test]
fn settings_and_mid_cell_resume_are_bit_exact() {
    let bench = Bench::new("trannoise-replay");
    let run = |deck: &str, args: &[&str]| bench.output(deck, "sim", &[PROBE, args].concat());
    let cli = success(run(RC, &["--noise-fmax", "500meg", "--noise-seed", SEED]));
    let spice =
        format!("{RC}\n.param bandwidth=500meg\n.trannoise fmax={{bandwidth}} seed={SEED} scale=1");
    let spectre = format!("simulator lang=spectre\nparameters bw=500M\nR1 (out 0) resistor r=1k\nC1 (out 0) capacitor c=1p\nt tran step=0.1n stop=8n maxstep=0.1n noisefmax=bw noiseseed={SEED}");
    assert_eq!(cli, success(run(&spectre, &[])));
    assert_ne!(cli, success(run(RC, &[])));
    assert_ne!(
        cli,
        success(run(RC, &["--noise-fmax", "500meg", "--noise-seed", "0"]))
    );
    assert_eq!(cli, success(run(&spice, &[])));
    replay(&bench, &spice, PROBE);
    // Bias varies inside the cell. Re-evaluating the PSD at restore would
    // produce a different held current, even with the right seed and index.
    std::fs::write(bench.0.join("bias.va"), "module load(inout electrical out,ctrl); analog I(out) <+ white_noise(1e-16*(1+V(ctrl)*V(ctrl))); endmodule").unwrap();
    let biased = format!("{spice}\nVctrl ctrl 0 PWL(0 0 8n 8)");
    for gain in ["1", "2.5"] {
        replay(
            &bench,
            &biased.replace("scale=1", &format!("scale={gain}")),
            &[PROBE, &["--typed-vams", "bias.va"]].concat(),
        );
    }
}

// Return the fewest LTE rejections witnessed after restart across worker counts.
fn replay(bench: &Bench, deck: &str, flags: &[&str]) -> usize {
    let mut min_rejections = usize::MAX;
    let run = |args: &[&str]| bench.output(deck, "sim", &[flags, args].concat());
    let mut reference = None;
    for workers in ["1", "4", "20"] {
        let cold = run(&[
            "--threads",
            workers,
            "--profile",
            "--save-at",
            "2.3e-9s",
            "--save-state",
            "state",
        ]);
        let log = String::from_utf8_lossy(&cold.stderr);
        let saved: f64 = log
            .split_once("saved analog checkpoint at ")
            .unwrap_or_else(|| panic!("{log}"))
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!((2.3e-9..2.5e-9).contains(&saved));
        let hash = log
            .split_once("trajectory_hash=")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .to_owned();
        let trace = success(cold);
        if let Some(prior) = &reference {
            let (prior_trace, prior_hash): &(String, String) = prior;
            assert_eq!((&trace, &hash), (prior_trace, prior_hash));
        }
        let warm = run(&["--threads", workers, "--profile", "--restart", "state"]);
        let log = String::from_utf8_lossy(&warm.stderr);
        assert_ne!(hash, "unavailable");
        assert!(log.contains(&format!("trajectory_hash={hash}")), "{log}");
        let rejected = log
            .split_whitespace()
            .find_map(|s| s.strip_prefix("lte_rejected="))
            .unwrap()
            .parse::<usize>()
            .unwrap();
        min_rejections = min_rejections.min(rejected);
        let suffix = success(warm);
        let expected = trace
            .lines()
            .skip(1)
            .filter(|row| row.split_once(',').unwrap().0.parse::<f64>().unwrap() > saved);
        assert!(suffix.lines().skip(1).eq(expected));
        reference = Some((trace, hash));
    }
    min_rejections
}

#[test]
fn invalid_clock_and_flicker_fail_closed() {
    let bench = Bench::new("trannoise-errors");
    for (card, flags, expected) in [
        ("", vec!["--noise-fmax", "1e15"], "1e7"),
        ("", vec!["--noise-seed", "1"], "require"),
        ("", vec!["--noise-fmax", "0"], "positive"),
        (
            "",
            vec!["--noise-fmax", "1", "--noise-scale", "-1"],
            "nonnegative",
        ),
        (".trannoise fmax=1 seed=1.5", vec![], "unsigned integer"),
        (".trannoise fmax=1 fmax=2", vec![], "duplicate"),
        (".trannoise fmax=1 fmin=1", vec![], "unsupported"),
        (
            ".option trannoise_fmx=1",
            vec![],
            "unsupported transient noise option",
        ),
        (".trannoise fmax=1", vec!["--noise-fmax", "2"], "conflicts"),
        (
            ".model jd D(is=1e-15 kf=1e-24)\nD1 out 0 jd\n.trannoise fmax=1",
            vec![],
            "1/f",
        ),
    ] {
        let result = bench.output(&format!("{RC}\n{card}"), "sim", &[PROBE, &flags].concat());
        assert!(!result.status.success());
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(stderr.contains(expected), "{stderr}");
    }
}

#[test]
fn gain_scales_current_without_scaling_the_dc_solution() {
    let bench = Bench::new("trannoise-scale");
    let deck = "biased resistor\nVdd rail 0 0.5\nR1 rail out 2k\n.tran 0.1n 30n 0 0.1n";
    let run = |gain: &str, flags: &[&str]| {
        bench.output(
            deck,
            "sim",
            &[
                PROBE,
                &[
                    "--noise-fmax",
                    "500meg",
                    "--noise-seed",
                    "32",
                    "--noise-scale",
                    gain,
                ],
                flags,
            ]
            .concat(),
        )
    };
    let quiet = success(run("0", &[]));
    let normal = success(run("1", &[]));
    let scaled = success(run("3", &["--save-at", "2.3e-9s", "--save-state", "state"]));
    let parse = |s: &str| s.split_once(',').unwrap().1.parse::<f64>().unwrap();
    for ((zero, unit), gain) in quiet
        .lines()
        .zip(normal.lines())
        .zip(scaled.lines())
        .skip(1)
    {
        assert!((parse(zero) - 0.5).abs() < 1e-10);
        assert!((parse(gain) - 0.5 - 3. * (parse(unit) - 0.5)).abs() < 1e-10);
    }
    let tail = success(run("3", &["--restart", "state"]));
    assert!(tail.lines().count() > 5);
    assert!(scaled.ends_with(tail.split_once('\n').unwrap().1));
    let mismatch = run("2", &["--restart", "state"]);
    assert!(!mismatch.status.success());
    assert!(String::from_utf8_lossy(&mismatch.stderr).contains("mismatch"));
}

// One-sided transfer of a parallel RC driven by held white current.
// Integrate in units of the pole, averaging over all phases of the hold.
fn variance_integral(delta: f64, r: f64, c: f64) -> f64 {
    let pole = 1. / (2. * PI * r * c);
    let df = pole / 1024.;
    let mut power = 0.;
    for i in 0..(256 * 1024) {
        let f = (i as f64 + 0.5) * df;
        let u = PI * f * delta;
        power += (u.sin() / u).powi(2) / (1. + (f / pole).powi(2));
    }
    power * df * 4. * 1.380649e-23 * 300.15 * r
}

fn variance(samples: &[Vec<f64>]) -> f64 {
    let n = samples.len() as f64;
    let mean = samples.iter().map(|row| row[1]).sum::<f64>() / n;
    samples
        .iter()
        .map(|row| (row[1] - mean).powi(2))
        .sum::<f64>()
        / n
}

const WINDOW_LEN: usize = 1024;
const WINDOW_COUNT: usize = 64;
const BURN_IN: usize = 128;
const BINS: std::ops::Range<usize> = 3..13;

// Compare every printed time and voltage, including startup, before using
// the stationary part of the serial waveform for statistical checks.
fn deterministic_trace(bench: &Bench, deck: &str, args: &[&str], dt: f64) -> Vec<Vec<f64>> {
    let samples = BURN_IN + WINDOW_COUNT * WINDOW_LEN;
    let deck = format!("{deck}\n.tran {dt:e} {:e}", dt * samples as f64);
    let run = |threads| {
        bench.cli(
            &deck,
            "sim",
            &[PROBE, args, &["--threads", threads]].concat(),
        )
    };
    let mut serial = run("1");
    let parallel = run("4");
    assert_eq!(serial.len(), samples);
    assert_eq!(parallel.len(), serial.len());
    for (i, (a, b)) in serial.iter().zip(parallel).enumerate() {
        assert_eq!((a.len(), b.len()), (2, 2));
        assert!((a[0] / dt - (i + 1) as f64).abs() < 1e-8, "off grid at {i}");
        for j in 0..2 {
            assert!(a[j].is_finite());
            assert_eq!(a[j].to_bits(), b[j].to_bits(), "row {i}, column {j}");
        }
    }
    serial.split_off(BURN_IN)
}

// One-sided periodogram in V²/Hz. A periodic Hann has sum of squares 3N/8.
// Evaluate only the requested DFT bins, all strictly between DC and Nyquist.
fn bin_psd(rows: &[Vec<f64>], dt: f64, k: usize) -> f64 {
    let kernel: Vec<_> = (0..WINDOW_LEN)
        .map(|i| {
            let angle = 2. * PI * i as f64 / WINDOW_LEN as f64;
            let (sin, cos) = (k as f64 * angle).sin_cos();
            super::Z::new(cos, -sin) * (0.5 - 0.5 * angle.cos())
        })
        .collect();
    let mut power = 0.;
    let (windows, remainder) = rows.as_chunks::<WINDOW_LEN>();
    assert!(remainder.is_empty());
    for window in windows {
        let mut sum = super::Z::default();
        for (row, &weight) in window.iter().zip(&kernel) {
            sum += weight * row[1];
        }
        power += sum.abs().powi(2);
    }
    2. * dt * power / (0.375 * rows.len() as f64)
}

// An exponential periodogram ordinate has unit relative standard deviation.
// Allow two bins per independent estimate for Hann correlation (variance
// inflation 1 + 2*(2/3)² + 2*(1/6)²), even for widely spaced bins.
fn psd_relative_sigma() -> f64 {
    (2. / (WINDOW_COUNT * BINS.len()) as f64).sqrt()
}

#[test]
fn rc_white_kt_over_c_psd_plateau_and_waveform_determinism() {
    let bench = Bench::new("trannoise-white-spectrum");
    let deck = "thermal RC
R1 out 0 1k
C1 out 0 1p
.options method=trbdf2
.trannoise fmax=2g seed=5461";
    let (r, c, dt) = (1000., 1e-12, 0.25e-9);
    let kt = 1.380649e-23 * 300.15;
    let rows = deterministic_trace(&bench, deck, &[], dt);
    // At the hold edges the RC is an AR(1) with rho = exp(-dt/RC).
    // Squared samples correlate as rho^(2k), giving N_eff = N tanh(dt/RC).
    // The exact held variance differs from kT/C by tanh(h/2)/(h/2) - 1.
    let h = dt / (r * c);
    let variance_sigma = (2. / (rows.len() as f64 * h.tanh())).sqrt();
    let hold_loss = 1. - (h / 2.).tanh() / (h / 2.);
    let measured = variance(&rows);
    assert!(
        (measured / (kt / c) - 1.).abs() < hold_loss + 5. * variance_sigma,
        "variance={measured:e}, kT/C={:e}, relative sigma={variance_sigma}",
        kt / c
    );

    // Below 0.30 of the pole, remove the small RC roll-off to estimate S(0).
    let plateau = BINS
        .map(|k| {
            let f = k as f64 / (WINDOW_LEN as f64 * dt);
            bin_psd(&rows, dt, k) * (1. + (2. * PI * f * r * c).powi(2))
        })
        .sum::<f64>()
        / BINS.len() as f64;
    let expected = 4. * kt * r;
    assert!(
        (plateau / expected - 1.).abs() < 5. * psd_relative_sigma(),
        "one-sided RC plateau={plateau:e}, 4kTR={expected:e}"
    );
}

#[test]
fn flicker_psd_slope_and_waveform_determinism() {
    let bench = Bench::new("trannoise-flicker-spectrum");
    std::fs::write(
        bench.0.join("pink.va"),
        "module pink(inout electrical out); analog I(out) <+ flicker_noise(1e-14,1); endmodule",
    )
    .unwrap();
    let deck = "flicker into 1k
R1 out 0 1k
.trannoise fmax=500k seed=31 flicker=yes";
    let dt = 1e-6;
    let rows = deterministic_trace(&bench, deck, &["--typed-vams", "pink.va"], dt);
    // Compare identical bin patterns a decade apart. Weight both by the
    // lower frequency to give every pair equal expected weight for 1/f.
    // R² * 1e-14 = 1e-8 V², well above thermal noise throughout both bands.
    let band = |factor: usize| {
        let weighted = BINS.map(|k| {
            let f = k as f64 / (WINDOW_LEN as f64 * dt);
            f * bin_psd(&rows, dt, factor * k)
        });
        weighted.sum::<f64>() / BINS.len() as f64
    };
    let low = band(1);
    let high = band(10);
    let slope = (high / low).log10();
    // Propagate the two independent band errors through log10(high/low).
    let slope_sigma = 2_f64.sqrt() * psd_relative_sigma() / std::f64::consts::LN_10;
    assert!(
        (low / 1e-8 - 1.).abs() < 5. * psd_relative_sigma(),
        "f S(f)={low:e}"
    );
    assert!(
        (slope + 1.).abs() < 5. * slope_sigma,
        "slope={slope}, low={low:e}, high={high:e}"
    );
}

#[test]
fn rc_kt_over_c_and_two_held_spectra() {
    let bench = Bench::new("trannoise-rc");
    let (r, c) = (1000., 1e-12);
    let kt_c = 1.380649e-23 * 300.15 / c;
    // The clocks resolve and straddle the RC pole. Use >=4000 time constants
    // including burn-in and uniformly spaced intra-cell phases for both estimates.
    for delta in [0.1e-9, 4e-9] {
        let dt = (delta / 8_f64).min(0.1e-9);
        let stop = (8000. * delta).max(4e-6_f64);
        let deck = format!("thermal RC\nR1 out 0 {r}\nC1 out 0 {c}\n.options method=trbdf2\n.tran {dt:e} {stop:e} 20n\n.trannoise fmax={:e} seed=5461", 0.5 / delta);
        let rows = bench.cli(&deck, "sim", PROBE);
        let estimated = variance(&rows);
        let integral = variance_integral(delta, r, c);
        eprintln!("delta={delta:e}, measured={estimated:e}, Parseval={integral:e}, kT/C={kt_c:e}");
        assert!((estimated / integral - 1.).abs() < 0.075);
        if delta < r * c {
            assert!((estimated / kt_c - 1.).abs() < 0.09);
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi with ngspice-47 and PSP103"]
fn white_psp103_drain_current_matches_ngspice47_noise() {
    let bench = Bench::new("trannoise-psp");
    let lib = zams_api::clean_canonicalize(&osdi_dir::osdi_dir().join("osdi/psp103.osdi")).unwrap();
    let base = "PSP103 clamped drain\nVg g 0 dc 1 ac 1\nVd d 0 dc 1\nNmn d g 0 0 nch w=1u l=0.13u\n.model nch PSP103VA swign=1";
    // Eight native devices exercise the parallel OSDI scatter threshold.
    let base = base.replace(
        "Nmn d g 0 0 nch w=1u l=0.13u",
        &(0..8)
            .map(|i| format!("Nm{i} d g 0 0 nch w=1u l=0.13u"))
            .collect::<Vec<_>>()
            .join("\n"),
    );
    let white = format!("{base} nfalw=0 nfblw=0 nfclw=0 nfaedgelw=0 nfbedgelw=0 nfcedgelw=0");
    let oracle = bench.oracle(
        &format!("{white}\nHout out 0 Vd 1"),
        &format!("pre_osdi {}", lib.display()),
        "noise v(out) Vg lin 2 1k 2k\nsetplot noise1",
        "onoise_spectrum",
    );
    let fmax = 5e5;
    let expected = oracle[0][1].powi(2);
    let args = [
        "--probe",
        "i(vd)",
        "--osdi",
        lib.to_str().unwrap(),
        "--noise-fmax",
        "500k",
        "--noise-seed",
        "83",
    ];
    let tran = ".tran 1u 8.192m";
    let mut reference = None;
    for workers in ["1", "20"] {
        let args = [&args[..], &["--threads", workers]].concat();
        let mut traces = Vec::new();
        for (gain, scale) in [("1", 1.), ("2", 2.)] {
            let flags = [&args[..], &["--noise-scale", gain]].concat();
            let rows = bench.cli(&format!("{white}\n{tran}"), "sim", &flags);
            let density = variance(&rows) / (fmax * scale * scale);
            eprintln!(
                "{workers} workers, scale {gain}, PSP103 PSD={density:e}, ngspice={expected:e}"
            );
            assert!((density / expected - 1.).abs() < 0.06);
            traces.push(rows);
        }
        if let Some(prior) = reference.as_ref() {
            assert_eq!(&traces, prior);
        } else {
            reference = Some(traces);
        }
        for gain in ["0", "1"] {
            let active = bench.output(
                &format!("{base}\n{tran}"),
                "sim",
                &[&args[..], &["--noise-scale", gain]].concat(),
            );
            assert!(!active.status.success());
            assert!(
                String::from_utf8_lossy(&active.stderr).contains("1/f"),
                "{}",
                String::from_utf8_lossy(&active.stderr)
            );
        }
    }
}

#[test]
fn gain_doubles_each_mixed_source_sample_exactly() {
    let bench = Bench::new("mixed-scale");
    let deck = "mixed sources\nVs v 0 0\nD1 v 0 jd\n.model jd D(is=1e-12)\nR1 v 0 1k\nE1 buf 0 v 0 2\nG1 v 0 buf 0 1m\n.tran 0.25n 8n\n.trannoise fmax=500meg seed=17";
    let trace = |gain| bench.cli(deck, "sim", &["--probe", "i(vs)", "--noise-scale", gain]);
    let unit = trace("1");
    let double = trace("2");
    assert_eq!(unit.len(), double.len());
    assert!(unit.iter().any(|row| row[1] != 0.));
    for (a, b) in unit.iter().zip(double) {
        assert_eq!([a[0], 2. * a[1]], b[..]);
    }
}

#[test]
fn unsupported_transients_reject_even_partial_noise_options() {
    let bench = Bench::new("unsupported-noise");
    let fixtures = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/cosim/");
    let sv = format!("{fixtures}sar.sv");
    let map = format!("{fixtures}map.json");
    for (cmd, args) in [
        ("soa", &["--probe", "v(out)", "--limit", "1"][..]),
        ("why", &["--live"][..]),
        (
            "cosim",
            &["--sv", &sv, "--top", "sar", "--connect", &map][..],
        ),
    ] {
        let out = bench.output(&format!("{RC}\n.options trannoise_seed=42"), cmd, args);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(if cmd == "cosim" {
                "require a noise fmax"
            } else {
                "trannoise_seed"
            }),
            "{out:?}"
        );
    }
}

#[test]
fn scaled_restore_rejects_a_cell_inconsistent_with_checkpoint_time() {
    let bench = Bench::new("scaled-checkpoint-index");
    let deck = format!("{RC}\n.trannoise fmax=500meg scale=2");
    let run = |args: &[&str]| bench.output(&deck, "sim", &[PROBE, args].concat());
    success(run(&["--save-at", "2.3e-9s", "--save-state", "state"]));
    let path = bench.0.join("state");
    let mut image = std::fs::read(&path).unwrap();
    let (body, checksum) = image.split_last_chunk_mut::<8>().unwrap();
    // ZAMSCKP time follows the magic and four header words. Move it to cell
    // zero while retaining the original held cell and a valid outer checksum.
    assert_eq!(&body[..8], b"ZAMSCKP\0");
    body[40..48].copy_from_slice(&0.25e-9_f64.to_le_bytes());
    *checksum = zams_solve::fnv1a(zams_solve::FNV_OFFSET, body).to_le_bytes();
    std::fs::write(path, image).unwrap();
    let out = run(&["--restart", "state"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("invalid analog disk checkpoint"));
}

#[test]
fn flicker_analytical_oracles_and_cards() {
    flicker_suite("analytical");
}

#[test]
fn flicker_sg13g2_mixer() {
    let root = osdi_dir::osdi_dir();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !root.try_exists().unwrap() {
        return;
    }
    flicker_suite("sg13g2");
}

fn flicker_suite(case: &str) {
    let bench = Bench::new(case);
    success(
        std::process::Command::new(if cfg!(windows) { "python" } else { "python3" })
            .current_dir(&bench.0)
            .args([
                "-I",
                "-B",
                concat!(env!("CARGO_MANIFEST_DIR"), "/tests/k1_lti/flicker.py"),
                env!("CARGO_BIN_EXE_zams"),
                case,
            ])
            .arg(osdi_dir::osdi_dir())
            .output()
            .unwrap(),
    );
}

#[test]
fn white_transient_omits_transistor_flicker_and_replays_every_sample() {
    let bench = Bench::new("transistor-kf");
    for (stage, kf) in [
        ("R1 vcc out 5k\nJ1 out g 0 jm\nRg g 0 1k\n.model jm njf(vto=-2 beta=1e-4 kf=1e-11)", "1e-11"),
        ("Rc vcc out 1k\nVb bb 0 0.7\nRb bb b 1k\nQ1 out b 0 qm\n.model qm npn(is=1e-15 bf=100 kf=1e-10)", "1e-10"),
    ] {
        let deck = format!("transistor stage\nVc vcc 0 5\n{stage}\nC1 out 0 1p\n.tran 1n 32n 0 1n");
        let run = |body: &str, flags: &[&str]| {
            let trace = |threads| {
                success(bench.output(body, "sim", &[PROBE, flags, &["--threads", threads]].concat()))
            };
            let serial = trace("1");
            assert_eq!(serial, trace("4"));
            serial
        };
        let white = run(&deck.replace(kf, "0"), &["--noise-fmax", "500meg"]);
        let colored = run(&deck, &["--noise-fmax", "500meg", "--noise-flicker"]);
        assert_ne!(white, colored);
        assert_eq!(run(&deck, &["--noise-fmax", "500meg"]), white);
        let card = format!("{deck}\n.trannoise fmax=500meg");
        assert_eq!(run(&card, &[]), white);
        assert_eq!(run(&format!("{card} flicker=no"), &[]), white);
        assert_eq!(run(&format!("{card} flicker=yes"), &[]), colored);
    }
}

#[test]
fn flicker_requires_a_noise_clock_before_simulation() {
    let bench = Bench::new("flicker-no-clock");
    for (card, args) in [
        ("", &["--noise-flicker"][..]),
        (".trannoise flicker=yes", &[]),
    ] {
        let out = bench.output(&format!("{RC}\n{card}"), "sim", &[PROBE, args].concat());
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("require a noise fmax"));
    }
}

#[test]
fn resistor_model_flicker_requires_explicit_selection() {
    let bench = Bench::new("film-kf");
    let deck = "biased film
Ibias 0 out 1m
R1 out 0 film
.model film r(res=1k kf=1e-14 af=1)
.tran 1n 32n
.trannoise fmax=500meg";
    let run = |body: &str| bench.output(body, "sim", PROBE);
    for mode in ["", " flicker=no", " flicker=no scale=0"] {
        let out = run(&format!("{deck}{mode}"));
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("resistor model kf="));
    }
    let white = deck.replace("kf=1e-14", "kf=0");
    assert_eq!(
        success(run(&white)),
        success(run(&format!("{white} flicker=yes")))
    );
    assert_ne!(
        success(run(&white)),
        success(run(&format!("{deck} flicker=yes")))
    );
}

#[test]
fn bjt_flicker_spectrum_matches_small_signal_noise() {
    let bench = Bench::new("bjt-kf-spectrum");
    let stage = "common emitter
Vc vcc 0 5
Rc vcc out 1k
Vb bb 0 0.7 AC 1
Rb bb b 1k
Q1 out b 0 qm
.model qm npn(is=1e-15 bf=100 kf=1e-12)";
    // Sample at the hold edges. Compare one-sided Hann periodograms to
    // .noise at the same DFT bins, well below the clock cutoff.
    let dt = 1e-6;
    let rows = deterministic_trace(
        &bench,
        &format!("{stage}\n.trannoise fmax=500k seed=31 flicker=yes"),
        &[],
        dt,
    );
    let hz = |k: usize| k as f64 / (WINDOW_LEN as f64 * dt);
    let grid = format!(
        ".noise v(out) Vb lin {} {} {}",
        BINS.len(),
        hz(BINS.start),
        hz(BINS.end - 1)
    );
    let expected = bench.cli(&format!("{stage}\n{grid}"), "noise", &[]);
    assert_eq!(expected.len(), BINS.len());
    let ratio = BINS
        .zip(&expected)
        .map(|(k, point)| {
            assert_eq!(point[0], hz(k));
            bin_psd(&rows, dt, k) / point[1]
        })
        .sum::<f64>()
        / BINS.len() as f64;
    assert!(
        (ratio - 1.).abs() < 5. * psd_relative_sigma(),
        "BJT PSD ratio {ratio}"
    );
}

#[test]
fn white_transient_rejects_compact_and_foundry_diode_kf_before_output() {
    let b = Bench::new("diode-kf");
    for instance in ["D1 out 0 jd", "D1 out 0 jd area=2"] {
        let body = format!("{RC}\n.param k=1e-24\n.model jd D(is=1e-15 KF={{k}})\n{instance}\n.trannoise fmax=500meg seed=3");
        let mut baseline = None;
        for workers in ["1", "20"] {
            let run =
                |deck: &str| b.output(deck, "sim", &["--probe", "v(out)", "--threads", workers]);
            for switch in ["flicker=no", "flicker=no scale=0", ""] {
                let out = run(&format!("{body} {switch}"));
                assert_eq!(out.status.code(), Some(3), "{out:?}");
                assert!(out.stdout.is_empty());
                let err = String::from_utf8(out.stderr).unwrap();
                assert!(err.contains("1/f") && err.contains("KF"), "{err}");
            }
            let enabled = success(run(&format!("{body} flicker=yes")));
            let white = success(run(&format!("{body} flicker=no").replace("k=1e-24", "k=0")));
            assert_eq!(
                baseline.get_or_insert_with(|| (enabled.clone(), white.clone())),
                &(enabled, white)
            );
        }
    }
}

#[test]
fn one_resistor_draw_per_print_interval_at_the_noise_clock() {
    let bench = Bench::new("noise-print-clock");
    let run = |dt: &str, workers: &str, extra: &[&str]| {
        let deck = format!("resistor\nR1 out 0 1k\n.tran {dt} 100u\n.trannoise fmax=10meg seed=17");
        success(bench.output(
            &deck,
            "sim",
            &[PROBE, &["--threads", workers], extra].concat(),
        ))
    };
    let reference = run("50n", "1", &[]);
    let samples: Vec<_> = reference
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap())
        .collect();
    assert_eq!(samples.len(), 2000);
    assert!(samples.windows(2).all(|pair| pair[0] != pair[1]));
    // Midpoints are unambiguous, even in the final cell where the requested
    // stop time rounds just beyond the edge.
    let twice = run("25n", "1", &[]);
    let midpoints = twice.lines().skip(1).step_by(2).map(|row| {
        row.split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
            .to_bits()
    });
    assert!(samples.iter().map(|v| v.to_bits()).eq(midpoints));
    // The product rounds one ulp above the literal. Both must select the
    // ending cell, including when the saved endpoint is on both grids.
    for workers in ["1", "20"] {
        let trace = run(
            "{50*1n}",
            workers,
            &["--save-at", "5.12e-5s", "--save-state", "state"],
        );
        assert_eq!(trace, reference);
        let suffix = run("{50*1n}", workers, &["--restart", "state"]);
        assert!(suffix.lines().skip(1).eq(reference.lines().skip(1025)));
    }
}

#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use zams_solve::{CircuitBuilder, Config, Method, Simulator, GROUND};

// Binary cell edges keep the comparison independent of decimal print rounding.
const CELL: f64 = 1. / (1_u64 << 32) as f64;
const RES: f64 = 1024.;
const CAP: f64 = 4. * CELL / RES;
const KT: f64 = 1.380649e-23 * 300.15;

fn clock_trace(
    alpha: Option<f64>,
    cells: usize,
    cuts: usize,
    workers: usize,
) -> zams_solve::Result<Vec<f64>> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    if let Some(alpha) = alpha {
        let path = native::build_dir().join("law.osdi");
        native::compile(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../zams-solve/tests/support/clock_noise.c"),
            &path,
            &["-DVERSION_04", &format!("-DPOWER_ALPHA={alpha}")],
        );
        // SAFETY: the test just compiled the checked-in analytic resistor.
        unsafe {
            b.load_osdi_library(&path)?;
        }
        b.add_osdi_instance("clock_resistor", &[], &[], &[], &[out, GROUND], 27.)?;
    } else {
        b.resistor(out, GROUND, RES);
        b.capacitor(out, GROUND, CAP);
    }
    let h = CELL / cuts as f64;
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: h,
            max_step: h,
            adaptive: false,
            method: Method::TrBdf2,
            white_noise_seed: Some(5461),
            noise_fmax: Some(0.5 / CELL),
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    sim.advance(CELL / 2.)?;
    let snapshot = sim.snapshot()?;
    sim.advance(2. * CELL)?;
    let expected = sim.voltage(out).to_bits();
    sim.restore(&snapshot)?;
    sim.advance(2. * CELL)?;
    assert_eq!(expected, sim.voltage(out).to_bits());
    let mut rows = Vec::with_capacity(cells);
    for i in 0..cells + 128 {
        sim.advance((i + 3) as f64 * CELL)?;
        if i >= 128 {
            rows.push(sim.voltage(out));
        }
    }
    Ok(rows)
}

fn replay_workers(alpha: Option<f64>, cuts: usize, serial: &[f64]) {
    for threads in [4, 20] {
        let other = clock_trace(alpha, serial.len(), cuts, threads).unwrap();
        assert!(serial
            .iter()
            .zip(other)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
}

fn white_samples() -> &'static [f64] {
    static DATA: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    DATA.get_or_init(|| clock_trace(None, 512 * 1024, 1, 1).unwrap())
}

#[test]
fn ktc_2pct() {
    let v = white_samples();
    replay_workers(None, 1, v);
    let variance = v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64;
    let ratio = variance * CAP / KT;
    assert!((ratio - 1.).abs() <= 0.02, "kT/C ratio {ratio}");
}

// Mean of individually normalized Hann periodograms, sampled across a band.
fn spectral_ratio(
    v: &[f64],
    n: usize,
    bins: impl Iterator<Item = usize>,
    reference: impl Fn(f64) -> f64,
) -> f64 {
    let mut sum = 0.;
    let mut count = 0;
    for k in bins {
        let kernel: Vec<_> = (0..n)
            .map(|i| {
                let angle = 2. * PI * i as f64 / n as f64;
                let (s, c) = (angle * k as f64).sin_cos();
                super::Z::new(c, -s) * (0.5 - 0.5 * angle.cos())
            })
            .collect();
        let hz = k as f64 / (n as f64 * CELL);
        for window in v.chunks_exact(n) {
            let mut z = super::Z::default();
            for (&x, &w) in window.iter().zip(&kernel) {
                z += w * x;
            }
            sum += z.abs().powi(2) * 2. * CELL / (0.375 * n as f64 * reference(hz));
            count += 1;
        }
    }
    assert!(count >= 1600);
    sum / count as f64
}

fn white_ratio(v: &[f64]) -> f64 {
    spectral_ratio(v, 1024, 3..35, |hz| {
        4. * KT * RES / (1. + (2. * PI * hz * RES * CAP).powi(2))
    })
}
#[test]
fn psd_half_db() {
    let db = 10. * white_ratio(white_samples()).log10();
    assert!(db.abs() <= 0.5, "{db} dB");
}
#[test]
fn forced_10x_cuts_below_0p1_db() {
    let paired = &white_samples()[..64 * 1024];
    let fine = clock_trace(None, paired.len(), 10, 1).unwrap();
    replay_workers(None, 10, &fine);
    let db = 10. * (white_ratio(&fine) / white_ratio(paired)).log10();
    assert!(db.abs() < 0.1, "{db} dB");
}
fn power_law(alpha: f64) {
    let n = 16384;
    let v = clock_trace(Some(alpha), n * 96, 1, 1).unwrap();
    replay_workers(Some(alpha), 1, &v);
    // The resistor is algebraic. Subdivision cannot change even the
    // last bit of the held flicker voltage at a common endpoint.
    let cut = clock_trace(Some(alpha), 4096, 10, 1).unwrap();
    assert!(v.iter().zip(cut).all(|(a, b)| a.to_bits() == b.to_bits()));
    for decade in [1, 10, 100] {
        let bins = (2..=20).map(|i| i * decade);
        let db = 10. * spectral_ratio(&v, n, bins, |f| 1e-18 * RES * RES / f.powf(alpha)).log10();
        assert!(db.abs() <= 0.5, "alpha={alpha}, decade={decade}, {db} dB");
    }
}
#[test]
fn osdi_power_law_alpha_0p8() {
    power_law(0.8);
}
#[test]
fn osdi_power_law_alpha_1p0() {
    power_law(1.0);
}
#[test]
fn osdi_power_law_alpha_1p3() {
    power_law(1.3);
}
#[test]
fn osdi_power_law_rejects_bad_exponent() {
    for alpha in [-0.1, 2., 2.1] {
        let e = clock_trace(Some(alpha), 1, 1, 1).unwrap_err();
        assert!(e.to_string().contains("exponent"), "{e}");
    }
}

#[test]
fn osdi_power_law_cli_parallel_restore_and_mixed_rejection() {
    let bench = Bench::new("trannoise-native-law");
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-solve/tests/support/clock_noise.c");
    let mut deck = String::from("Native power laws\n.model flick clock_resistor\nC1 out 0 1p\n");
    for i in 0..512 {
        deck.push_str(&format!("N{i} out 0 flick\n"));
    }
    deck.push_str(".trannoise fmax=500meg seed=5461 flicker=yes\n.tran 0.1n 8n 0 0.1n\n");
    native::compile(
        &source,
        &bench.0.join("power.osdi"),
        &["-DVERSION_04", "-DPOWER_ALPHA=1.3"],
    );
    replay(&bench, &deck, &[PROBE, &["--osdi", "power.osdi"]].concat());
    native::compile(
        &source,
        &bench.0.join("mixed.osdi"),
        &["-DVERSION_04", "-DBIAS_FLICKER"],
    );
    replay(&bench, &deck, &[PROBE, &["--osdi", "mixed.osdi"]].concat());
    let deck = deck.replace("flicker=yes", "flicker=no");
    let bad = bench.output(&deck, "sim", &[PROBE, &["--osdi", "mixed.osdi"]].concat());
    assert!(
        !bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("1/f"),
        "{bad:?}"
    );
}

#[test]
fn psp103_clocked_switch_has_no_off_state_gate_pulse() {
    let root = osdi_dir::osdi_dir();
    let library = root.join("osdi/psp103.osdi");
    let models = root.join("ihp_sg13g2/models/cornerMOSlv.lib");
    if !library.is_file() || !models.is_file() {
        return;
    }
    let bench = Bench::new("psp103-clocked-switch");
    let run = |seed, scale, threads| {
        let deck = format!(
            "SG13G2 NMOS track and hold
.lib \"{}\" mos_tt
Vin in 0 0.3
Vck ck 0 pulse(0 1.2 0.3n 20p 20p 2.37n 5n)
X1 in ck out 0 sg13_lv_nmos w=10u l=0.13u ng=2 rfmode=0
C1 out 0 200f
.tran 1p 12n
.trannoise fmax=20g seed={seed} flicker=yes
.print tran i(vck)
.end",
            models.display()
        );
        let csv = success(bench.output(
            &deck,
            "sim",
            &[
                "--osdi",
                library.to_str().unwrap(),
                "--noise-scale",
                scale,
                "--threads",
                threads,
            ],
        ));
        let peak = csv
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap().abs())
            .fold(0., f64::max);
        (csv, peak)
    };
    let (quiet, reference) = run(1, "0", "1");
    assert!((0.0009..0.0011).contains(&reference));
    for seed in [1, 2, 3, 4, 5, 6] {
        let (wave, peak) = run(seed, "1", "1");
        assert_ne!(wave, quiet);
        assert!(
            (peak - reference).abs() < 1e-4,
            "seed {seed}: {peak} vs {reference}"
        );
        if seed == 1 {
            assert_eq!(wave, run(seed, "1", "4").0);
        }
    }
}

#[test]
fn psp103_clocked_noise_replays_across_multiple_tiles() {
    let library = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !library.is_file() {
        return;
    }
    let bench = Bench::new("psp103-noise-tiles");
    let mut deck =
        String::from("Parallel PSP103\n.model mn PSP103VA swign=1\nVd d 0 0.3\nVg g 0 1.2\n");
    // Two full eight-device noise tiles. Distinct widths make a permutation
    // of the draws observable in the summed drain and gate currents.
    for i in 1..=16 {
        deck.push_str(&format!("N{i} d g 0 0 mn w={i}u l=0.13u\n"));
    }
    deck.push_str(".tran 0.1n 8n 0 0.1n\n.trannoise fmax=500meg seed=5461 flicker=yes\n.print tran i(vd) i(vg)");
    let flags = ["--osdi", library.to_str().unwrap()];
    replay(&bench, &deck, &flags);
    let wave = |body| success(bench.output(body, "sim", &flags));
    assert_ne!(wave(&deck), wave(&deck.replace("5461", "5462")));
}

#[test]
fn psp103_switch_replays_rejected_steps_with_held_noise() {
    let root = osdi_dir::osdi_dir();
    let library = root.join("osdi/psp103.osdi");
    let models = root.join("ihp_sg13g2/models/cornerMOSlv.lib");
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && (!library.is_file() || !models.is_file()) {
        return;
    }
    let bench = Bench::new("psp103-noise-retry");
    // The checkpoint falls inside a 1 ns cell, just before a 20 ps falling
    // edge. Let the solver attempt 100 ps steps and require actual retries.
    let deck = format!(
        "SG13G2 switch
.lib \"{}\" mos_tt
Vin in 0 0.3
Vck ck 0 pulse(0 1.2 0.3n 20p 20p 2.37n 5n)
X1 in ck out 0 sg13_lv_nmos w=10u l=0.13u ng=2 rfmode=0
C1 out 0 200f
.tran 10p 8n 0 0.1n
.trannoise fmax=500meg seed=5461 flicker=yes
.print tran i(vck) v(out)",
        models.display()
    );
    let retries = replay(&bench, &deck, &["--osdi", library.to_str().unwrap()]);
    assert!(retries > 0, "expected LTE rejection after restart");
}

#[test]
fn rejected_newton_step_reuses_the_held_draw() -> zams_solve::Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, RES);
    // On the second full step Gear's 1.5 C/h cancels the VCCS exactly.
    // The initial Euler step and a shorter Gear retry both have pivots.
    let x = b.node("x");
    b.vccs(x, GROUND, x, GROUND, -1.5);
    b.capacitor(x, GROUND, CELL);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: CELL,
            max_step: CELL,
            method: Method::Gear2,
            white_noise_seed: Some(5461),
            noise_fmax: Some(0.25 / CELL),
            ..Config::default()
        },
        vec![],
        true,
    )?;
    sim.step(CELL)?;
    assert_eq!(sim.time, CELL);
    let held = sim.voltage(out).to_bits();
    let before = sim.snapshot()?;
    sim.step(2. * CELL)?;
    assert_eq!(sim.stats.rejection_reasons.newton, 1);
    let retry = sim.time;
    assert!(retry > CELL && retry < 2. * CELL);
    assert_eq!(sim.voltage(out).to_bits(), held);
    sim.advance(2.5 * CELL)?;
    let next = sim.voltage(out).to_bits();
    assert_ne!(next, held);
    // Land directly at the retry endpoint, bypassing the failed trial.
    sim.restore(&before)?;
    sim.step(retry)?;
    assert_eq!(sim.stats.rejection_reasons.newton, 0);
    assert_eq!(sim.voltage(out).to_bits(), held);
    sim.advance(2.5 * CELL)?;
    assert_eq!(sim.voltage(out).to_bits(), next);
    Ok(())
}
