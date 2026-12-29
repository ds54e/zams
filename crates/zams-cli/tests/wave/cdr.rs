use super::{json, Fixture};

const RECOVER: &[&str] = &["eye", "eye", "--probe", "rail", "--ui", "1", "--cdr", "pll"];

fn ramps(f: &Fixture, edges: impl IntoIterator<Item = f64>) {
    let mut w = f.writer("eye", &["time_s", "rail"]);
    let mut level = -1.;
    for edge in edges {
        w.row(&[edge - 0.03125, level]).unwrap();
        level = -level;
        w.row(&[edge + 0.03125, level]).unwrap();
    }
    w.finish().unwrap();
}

#[test]
fn pll_width_is_invariant_to_sampling_the_threshold_on_a_ramp() {
    let f = Fixture::new();
    let measure = |samples: i32| {
        let mut w = f.writer("eye", &["time_s", "rail"]);
        for bit in 0..256 {
            // An offset on the last acquisition edge leaves a large phase
            // correction. Only the finer grid samples the ramp midpoint.
            let start = if bit == 128 { 0.25 } else { 0. };
            let sign = if bit % 2 == 0 { 1. } else { -1. };
            for i in 0..samples {
                let t = f64::from(i) / f64::from(samples);
                let ramp = (8. * (t - start) - 1.).clamp(-1., 1.);
                w.row(&[f64::from(bit) + t, sign * ramp]).unwrap();
            }
        }
        w.finish().unwrap();
        f.post(RECOVER)
    };
    let coarse = measure(4);
    let fine = measure(8);
    for key in ["crossings", "ui_hat", "jitter_pp", "eye_width"] {
        assert_eq!(coarse[key].number(), fine[key].number(), "{key}");
    }
    assert!(
        (fine["eye_width"].number() + fine["jitter_pp"].number() - fine["ui_hat"].number()).abs()
            < 1e-12
    );
}

#[test]
fn pll_counts_a_positive_duration_threshold_dwell() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "rail"]);
    for bit in 0..256 {
        let t = f64::from(bit);
        let sign = if bit % 2 == 0 { 1. } else { -1. };
        w.row(&[t - 0.125, -sign]).unwrap();
        w.row(&[t, 0.]).unwrap();
        w.row(&[t + 0.125, 0.]).unwrap();
        w.row(&[t + 0.25, sign]).unwrap();
    }
    w.finish().unwrap();
    let report = f.post(RECOVER);
    assert_eq!(report["jitter_pp"].number(), 0.);
    assert_eq!(report["eye_width"].number(), 0.875);
}

#[test]
fn recovered_eye_tracks_ppm_and_coasts_through_64_ui() {
    let f = Fixture::new();
    for period in [1.0001, 0.9999] {
        let mut k = 0;
        ramps(
            &f,
            (0..2048).map(|i| {
                k += if i % 3 == 0 { 64 } else { 1 };
                0.321 + f64::from(k) * period
            }),
        );
        let r = f.post(RECOVER);
        for (key, expected) in [
            ("ui_hat", period),
            ("jitter_pp", 0.),
            ("jitter_rms", 0.),
            ("eye_width", period),
            ("eye_height", 2.),
            ("lock_segments", 1.),
            ("lock_losses", 0.),
        ] {
            assert!(
                (r[key].number() - expected).abs() < 1e-6,
                "{key} = {}",
                r[key].number()
            );
        }
        assert!(r["locked_transitions"].number() > 2000.);
    }
}

#[test]
fn pll_acquires_off_nominal_clocks_without_inserting_or_dropping_bits() {
    let f = Fixture::new();
    for period in [0.98, 1.02, 5.1 / 5.02, 5.1 / 4.95] {
        ramps(&f, (0..1000).map(|i| 0.21 + f64::from(i) * period));
        let r = f.post(RECOVER);
        assert_eq!(r["locked_transitions"].number(), 999. - 128.);
        assert_eq!(r["rho_t"].number(), 1.);
        assert_eq!(r["lock_losses"].number(), 0.);
        assert!((r["ui_hat"].number() - period).abs() < 1e-10);
        assert!((r["eye_width"].number() - period).abs() < 1e-10);
        assert!(r["jitter_pp"].number() < 1e-10);
    }
}

#[test]
fn pll_acquires_off_nominal_prbs7_with_sparse_early_edges() {
    let f = Fixture::new();
    for period in [0.98, 1.02] {
        // PRBS7 starts with edges at bits 1, 7, 8 and 13.
        let mut state = 127_u8;
        let edges = (1..=16 * 127).filter_map(|bit| {
            let prev = state;
            state = ((state << 1) & 127) | (((state >> 6) ^ (state >> 5)) & 1);
            ((state ^ prev) & 1 != 0).then_some(0.21 + f64::from(bit) * period)
        });
        ramps(&f, edges);
        let r = f.post(RECOVER);
        // Each period has 64 transitions. The 128 UI acquisition ends
        // on the second transition of the second PRBS period.
        assert_eq!(r["locked_transitions"].number(), 16. * 64. - 66.);
        assert_eq!(r["lock_losses"].number(), 0.);
        assert!((r["ui_hat"].number() - period).abs() < 1e-10);
        assert!(r["jitter_pp"].number() < 1e-10);
    }
}

#[test]
fn pll_does_not_miscount_a_five_ui_gap_after_two_jittered_edges() {
    let f = Fixture::new();
    // Repeated runs of 1, 1, 5 UI with edge offsets of 0, 0.1, 0.2 UI.
    ramps(
        &f,
        (0..900).map(|i| 0.3 + f64::from(i / 3) * 7. + [0., 1.1, 2.2][i as usize % 3]),
    );
    let ui = f.post(RECOVER)["ui_hat"].number();
    assert!((ui - 1.).abs() < 1e-2, "ui_hat = {ui}");
}

#[test]
fn pll_spread_spectrum_jitter_is_independent_of_acquisition_phase() {
    let f = Fixture::new();
    // Time in nominal 5 ns UIs. Two full cycles of 31.5 kHz triangular down-spread.
    for phase in [0., 0.25, 0.5] {
        let mut t = 0.4;
        ramps(
            &f,
            (0..12800).map(|_| {
                let edge = t;
                let x = (t * 5e-9 * 31.5e3 + phase) % 1.;
                t += 1. / (1. - 0.04 * f64::min(x, 1. - x));
                edge
            }),
        );
        let short = f.post(&[RECOVER, &["--cdr-lock-ui", "16"]].concat());
        let r = f.post(RECOVER);
        let jitter = r["jitter_pp"].number() * 5000.;
        assert!((jitter - 77.1).abs() < 1., "{phase}: {jitter} ps");
        assert!((jitter - short["jitter_pp"].number() * 5000.).abs() < 1.);
        assert_eq!(r["locked_transitions"].number(), 12799. - 128.);
        assert_eq!(r["rho_t"].number(), 1.);
        assert_eq!(r["lock_losses"].number(), 0.);
    }
}

#[test]
fn pre_update_residual_includes_the_last_phase_step() {
    let f = Fixture::new();
    ramps(
        &f,
        (1..=80).map(|k| f64::from(k) + if k == 80 { 0.1875 } else { 0. }),
    );
    let args = [
        RECOVER,
        &[
            "--cdr-lock-ui",
            "8",
            "--cdr-bw",
            "0.2",
            "--cdr-damping",
            "1",
        ],
    ]
    .concat();
    let r = f.post(&args);
    assert_eq!(r["locked_transitions"].number(), 71.);
    assert_eq!(r["jitter_pp"].number(), 0.1875);
    assert!((r["jitter_rms"].number() - 0.1875 / 71_f64.sqrt()).abs() < 1e-15);
}

#[test]
fn loss_and_reacquisition_exclude_unlocked_intervals() {
    let f = Fixture::new();
    let args = [RECOVER, &["--cdr-lock-ui", "4", "--cdr-bw", "0.000001"]].concat();
    // 600-UI CID, then two individually unambiguous intervals whose
    // cumulative phase step slips past half a UI.
    let edges = (0..100)
        .map(f64::from)
        .chain((699..799).map(f64::from))
        .chain([799.3])
        .chain((800..900).map(|k| f64::from(k) + 0.6));
    ramps(&f, edges);
    let r = f.post(&args);
    assert_eq!(r["lock_losses"].number(), 2.);
    assert_eq!(r["lock_segments"].number(), 3.);
    assert_eq!(r["locked_transitions"].number(), 3. * 95. + 1.);
    assert_eq!(r["rho_t"].number(), 1.);
    assert!((r["jitter_pp"].number() - 0.3).abs() < 1e-12);
}

#[test]
fn gate_counts_locked_edges_and_rejects_invalid_options() {
    let f = Fixture::new();
    let args = [RECOVER, &["--cdr-lock-ui", "1", "--target-ber", "1e-12"]].concat();
    ramps(&f, (0..65).map(f64::from));
    let o = f.run(&args);
    assert!(!o.status.success() && o.stdout.is_empty());
    assert!(String::from_utf8_lossy(&o.stderr).contains("64 locked"));
    ramps(&f, (0..66).map(f64::from));
    let r = f.post(&args);
    assert_eq!(r["locked_transitions"].number(), 64.);
    assert_eq!(r["eye_width_at_ber"].number(), 1.);
    for flags in [
        &["--cdr", "mm"][..],
        &["--cdr-bw", "0.1"],
        &["--cdr", "pll", "--cdr-lock-ui", "1.5"],
        &["--cdr", "pll", "--cdr-bw", "0"],
        &["--cdr", "pll", "--cdr-damping", "-1"],
        &["--target-ber", "0"],
        &["--target-ber", "NaN"],
    ] {
        assert!(
            !f.run(&[&RECOVER[..6], flags].concat()).status.success(),
            "{flags:?}"
        );
    }
}

#[test]
fn overlapping_dual_dirac_matches_known_jitter_and_tail_opening() {
    let f = Fixture::new();
    let mut state = 11235813_u64;
    let mut uniform = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 12) as f64 + 0.5) / (1u64 << 52) as f64
    };
    ramps(
        &f,
        (0..65_536).map(|i| {
            let g = (-2. * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos();
            2. * f64::from(i) + if i % 2 == 0 { 0.03 } else { -0.03 } + 0.022 * g
        }),
    );
    for flags in [
        &[][..],
        &[
            "--cdr",
            "pll",
            "--cdr-lock-ui",
            "4096",
            "--cdr-bw",
            "0.00005",
        ],
    ] {
        let r = f.post(&[&RECOVER[..6], flags, &["--target-ber", "1e-12"]].concat());
        for (key, expected, tol) in [
            ("dj_pp", 0.06, 0.0012),
            ("rj_rms", 0.022, 0.00044),
            ("tj_at_ber", 0.3608961009642274, 0.005),
            ("eye_width_at_ber", 0.6391038990357726, 0.005),
            ("rho_t", 0.5, 1e-15),
        ] {
            assert!(
                (r[key].number() - expected).abs() < tol,
                "{key} = {}",
                r[key].number()
            );
        }
    }
}

#[cfg(unix)]
#[test]
#[ignore = "Tier 2: requires third_party/osdi with SG13G2 PSP103 and ngspice-47"]
fn sg13g2_prbs_matches_ngspice47_and_thread_budgets() {
    use std::{fmt::Write, fs, process::Command};
    let f = Fixture::new();
    let bundle = zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .canonicalize()
        .unwrap();
    std::os::unix::fs::symlink(bundle, f.0.join("bundle")).unwrap();
    let ng = f.0.join("bundle/local/bin/ngspice");
    let version = Command::new(&ng).arg("--version").output().unwrap();
    assert!(String::from_utf8_lossy(&version.stdout)
        .split_whitespace()
        .any(|s| s == "ngspice-47"));

    let mut body = format!("SG13G2 PRBS7 inverter\n.include bundle/decks/ihp_sg13g2_lv_flat.mod\n{}\nXdut in out vp inv\nVdd vp 0 1.2\nCload out 0 10f\nVin in 0 PWL(0 1.2",
        include_str!("../silicon_corpus/devices.inc"));
    let mut state = 127_u8;
    let mut prev = 1.2;
    for k in 1..254 {
        state = ((state << 1) & 127) | (((state >> 6) ^ (state >> 5)) & 1);
        let v = 1.2 * f64::from(state & 1);
        if v != prev {
            write!(body, " {}p {prev} {}p {v}", 200 * k - 10, 200 * k + 10).unwrap();
            prev = v;
        }
    }
    body.push_str(")\n.option temp=27 tnom=27 method=trap reltol=1e-5\n.tran 2p 50.8n 0 1p\n");
    fs::write(f.0.join("dut.sp"), format!("{body}.end\n")).unwrap();
    fs::write(f.0.join("ng.sp"), format!("{body}.control\npre_osdi ./bundle/osdi/psp103.osdi\nset numdgt=17\nrun\nwrdata ng.dat v(out)\nquit\n.endc\n.end")).unwrap();
    let ng_run = Command::new(ng)
        .current_dir(&f.0)
        .args(["-b", "ng.sp"])
        .output()
        .unwrap();
    assert!(ng_run.status.success(), "{ng_run:?}");
    let mut w = f.writer("ng", &["time_s", "v(out)"]);
    let mut previous: Option<(f64, f64)> = None;
    let mut ng_edges = Vec::new();
    let dat = fs::read_to_string(f.0.join("ng.dat")).unwrap();
    for line in dat.lines() {
        let row: Vec<_> = line
            .split_whitespace()
            .map(|s| s.parse::<f64>().unwrap())
            .collect();
        let (t, v) = (row[0], row[1]);
        if let Some((t0, v0)) = previous {
            if (v0 < 0.6) != (v < 0.6) {
                ng_edges.push(t0 + (t - t0) * ((0.6 - v0) / (v - v0)));
            }
        }
        previous = Some((t, v));
        w.row(&row).unwrap();
    }
    w.finish().unwrap();
    let flags = [
        "--probe",
        "v(out)",
        "--ui",
        "200p",
        "--threshold",
        "0.6",
        "--cdr",
        "pll",
        "--cdr-lock-ui",
        "24",
        "--target-ber",
        "1e-12",
    ];
    let ng_eye = f.post(&[&["eye", "ng"], &flags[..]].concat());
    let args = [&["eye", "dut"], &flags[..]].concat();
    let mut first = None;
    for workers in ["1", "20"] {
        let sim = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "sim",
                "--netlist",
                "dut.sp",
                "--osdi",
                "bundle/osdi/psp103.osdi",
                "--probe",
                "v(out)",
                "--wave-out",
                "dut",
                "--wave-grid",
                "accepted",
                "--threads",
                workers,
            ])
            .output()
            .unwrap();
        assert!(
            sim.status.success(),
            "{}",
            String::from_utf8_lossy(&sim.stderr)
        );
        let output = f.success(&args);
        assert_eq!(first.get_or_insert_with(|| output.clone()), &output);
    }
    let found = f.success(&["find", "dut", "--probe", "v(out)", "--cross", "0.6"]);
    let edges: Vec<f64> = std::str::from_utf8(&found)
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| line.split(',').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(edges.len(), ng_edges.len());
    let worst = edges
        .iter()
        .zip(ng_edges)
        .map(|(a, b)| (a - b).abs() / 200e-12)
        .fold(0., f64::max);
    eprintln!("PSP103 PRBS7 maximum crossing difference {worst:.3e} UI");
    assert!(worst < 0.002);
    let output = first.unwrap();
    let r = json::parse(std::str::from_utf8(&output).unwrap());
    assert!(r["locked_transitions"].number() >= 100.);
    for key in [
        "locked_transitions",
        "lock_segments",
        "lock_losses",
        "rho_t",
    ] {
        assert_eq!(r[key].number(), ng_eye[key].number(), "{key}");
    }
    for (key, unit) in [
        ("ui_hat", 200e-12),
        ("eye_width", 200e-12),
        ("eye_height", 1.2),
        ("jitter_pp", 200e-12),
        ("jitter_rms", 200e-12),
        ("dj_pp", 200e-12),
        ("rj_rms", 200e-12),
        ("tj_at_ber", 200e-12),
        ("eye_width_at_ber", 200e-12),
    ] {
        let delta = (r[key].number() - ng_eye[key].number()).abs() / unit;
        assert!(delta < 0.002, "{key} normalized difference {delta:e}");
    }
}

#[test]
fn recovered_residuals_match_a_clock_advanced_by_known_transmitted_bit_counts() {
    let f = Fixture::new();
    for period in [0.9999, 1.0001] {
        let mut bit = 0;
        let mut edges = vec![0.23];
        let (mut phase, mut estimate) = (edges[0], 1.);
        let (mut low, mut high, mut squares) = (f64::INFINITY, f64::NEG_INFINITY, 0.);
        // Independent absolute-time reference, zeta=1 and -3 dB BW=0.003/UI.
        let omega = std::f64::consts::TAU * 0.003 / (3. + 10_f64.sqrt()).sqrt();
        for i in 1..=1024 {
            let m = [1, 64, 2, 3, 1][i % 5];
            bit += m;
            let observed = 0.23 + f64::from(bit) * period + 0.012 * (i as f64).sin();
            edges.push(observed);
            let predicted = phase + f64::from(m) * estimate;
            let residual = observed - predicted;
            low = low.min(residual);
            high = high.max(residual);
            squares += residual * residual;
            let h = omega * f64::from(m) * estimate;
            let denom = (1. + h).powi(2);
            phase = predicted + (1. - 1. / denom) * residual;
            estimate += h * h / denom * residual / f64::from(m);
        }
        ramps(&f, edges);
        let r = f.post(
            &[
                RECOVER,
                &[
                    "--cdr-bw",
                    "0.003",
                    "--cdr-damping",
                    "1",
                    "--cdr-lock-ui",
                    "0",
                ],
            ]
            .concat(),
        );
        assert_eq!(r["locked_transitions"].number(), 1024.);
        assert!((r["jitter_pp"].number() - (high - low)).abs() < 1e-6);
        assert!((r["jitter_rms"].number() - (squares / 1024.).sqrt()).abs() < 1e-6);
    }
}

#[test]
fn run_and_nan_boundaries_restart_acquisition() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "rail"]);
    for part in 0..3 {
        if part == 1 {
            w.row(&[101., f64::NAN]).unwrap();
        }
        if part == 2 {
            w.start_run();
        }
        let start = if part == 1 { 102.4 } else { 0. };
        for i in 0..100 {
            let sign = if i % 2 == 0 { 1. } else { -1. };
            let edge = start + f64::from(i);
            w.row(&[edge - 0.03125, sign]).unwrap();
            w.row(&[edge + 0.03125, -sign]).unwrap();
        }
    }
    w.finish().unwrap();
    let r = f.post(&[RECOVER, &["--cdr-lock-ui", "8"]].concat());
    assert_eq!(r["lock_segments"].number(), 3.);
    assert_eq!(r["locked_transitions"].number(), 3. * 91.);
    assert!(r["jitter_pp"].number() < 1e-12);
}

#[test]
fn asymmetric_deterministic_jitter_and_full_bathtub_opening() {
    let f = Fixture::new();
    ramps(
        &f,
        (0..100).map(|i| 2. * f64::from(i) + if i % 10 == 0 { 0.125 } else { -0.125 }),
    );
    for (target, tj, width) in [("1e-12", 0.25, 0.75), ("0.3", 0.25, 0.75)] {
        let r = f.post(&[&RECOVER[..6], &["--target-ber", target]].concat());
        assert_eq!(r["dj_pp"].number(), 0.25);
        assert_eq!(r["rj_rms"].number(), 0.);
        assert_eq!(r["rho_t"].number(), 0.5);
        assert_eq!(r["tj_at_ber"].number(), tj);
        assert_eq!(r["eye_width_at_ber"].number(), width);
    }
}

#[test]
fn fixed_ber_uses_one_transition_per_bit_despite_recrossings() {
    let f = Fixture::new();
    let mut edges: Vec<_> = (0..80).map(|i| 2. * f64::from(i)).collect();
    edges.splice(20..20, [38.125, 38.25]);
    ramps(&f, edges);
    let r = f.post(&[&RECOVER[..6], &["--target-ber", "1e-12"]].concat());
    assert_eq!(r["crossings"].number(), 82.);
    assert_eq!(r["jitter_pp"].number(), 0.25);
    assert_eq!(r["locked_transitions"].number(), 80.);
    assert_eq!(r["repeat_crossings"].number(), 2.);
    assert_eq!(r["rho_t"].number(), 0.5);
    assert_eq!(r["tj_at_ber"].number(), 0.25);
    assert_eq!(r["eye_width_at_ber"].number(), 0.75);
}

#[test]
fn pll_tracks_alternating_point_six_ui_peak_to_peak_jitter() {
    let f = Fixture::new();
    for sign in [-1., 1.] {
        ramps(
            &f,
            (0..2048).map(|i| f64::from(i) + if i % 2 == 0 { sign * 0.3 } else { -sign * 0.3 }),
        );
        for lock_ui in [0, 128] {
            let r = f.post(
                &[
                    RECOVER,
                    &[
                        "--cdr-lock-ui",
                        &lock_ui.to_string(),
                        "--target-ber",
                        "1e-12",
                    ],
                ]
                .concat(),
            );
            assert_eq!(r["lock_losses"].number(), 0.);
            assert_eq!(r["locked_transitions"].number(), f64::from(2047 - lock_ui));
            assert_eq!(r["rho_t"].number(), 1.);
            assert!((r["dj_pp"].number() - 0.6).abs() < 0.025);
            assert!((r["eye_width_at_ber"].number() - 0.4).abs() < 0.025);
        }
    }
}

#[test]
fn fixed_ber_resolves_unequal_modes_with_near_zero_kurtosis() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "rail"]);
    for i in 0..100 {
        let level = if i % 2 == 0 { 1. } else { -1. };
        let offset_ps = if i % 5 == 0 { 100. } else { -100. };
        let edge = f64::from(i + 1) * 1e-9 + (offset_ps + 5. * level) * 1e-12;
        w.row(&[edge - 10e-12, -level]).unwrap();
        w.row(&[edge + 10e-12, level]).unwrap();
    }
    w.finish().unwrap();
    let r = f.post(&[
        "eye",
        "eye",
        "--probe",
        "rail",
        "--ui",
        "1e-9",
        "--target-ber",
        "1e-12",
    ]);
    assert_eq!(r["locked_transitions"].number(), 100.);
    assert_eq!(r["rho_t"].number(), 1.);
    for (key, ps) in [
        ("dj_pp", 200.),
        ("rj_rms", 5.),
        ("eye_width_at_ber", 730.63),
    ] {
        let actual = r[key].number() * 1e12;
        assert!((actual - ps).abs() < 0.01, "{key} = {actual} ps");
    }
}

#[test]
fn pll_terminal_dwell_and_threshold_samples_are_grid_invariant() {
    let f = Fixture::new();
    let measure = |samples: usize, dwell: f64| {
        let mut w = f.writer("eye", &["time_s", "rail"]);
        for bit in 0..=256 {
            let sign = if bit % 2 == 0 { 1. } else { -1. };
            for i in 0..samples {
                let phase = i as f64 / samples as f64;
                let flat = if bit == 256 { dwell } else { 0. };
                let ramp = 8. * (phase - 0.125);
                let rail = ramp.min(0.) + (ramp - 8. * flat).max(0.);
                let t = f64::from(bit) + phase;
                w.row(&[t, sign * rail.clamp(-1., 1.)]).unwrap();
                if phase == 0.125 {
                    w.row(&[t, 0.]).unwrap();
                }
            }
        }
        w.finish().unwrap();
        f.post(&[RECOVER, &["--cdr-lock-ui", ".128k"]].concat())
    };
    for dwell in [0., 0.25] {
        for samples in [4, 8, 16, 64] {
            // A four-point grid represents the ramp but misses the dwell corners.
            if dwell > 0. && samples == 4 {
                continue;
            }
            let report = measure(samples, dwell);
            assert_eq!(report["eye_width"].number(), 1. - dwell);
            assert_eq!(report["eye_height"].number(), 2.);
            assert_eq!(report["jitter_pp"].number(), 0.);
            assert_eq!(report["locked_transitions"].number(), 128.);
        }
    }
}

#[test]
fn pll_simulated_threshold_boundary_is_bit_identical_across_threads_and_grids() {
    use std::{fs, process::Command};
    let f = Fixture::new();
    let mut baseline = None;
    for step in ["0.25", "0.125", "0.0625"] {
        fs::write(
            f.0.join("clock.sp"),
            format!(
                "clock
V1 rail 0 pulse(-1 1 1 0.25 0.25 0.75 2)
Rload rail 0 1k
.tran {step} 256"
            ),
        )
        .unwrap();
        let mut run = |threads| {
            let sim = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&f.0)
                .args([
                    "sim",
                    "--netlist",
                    "clock.sp",
                    "--probe",
                    "v(rail)",
                    "--threads",
                    threads,
                    "--wave-out",
                    threads,
                ])
                .output()
                .unwrap();
            assert!(sim.status.success(), "{sim:?}");
            let report = f.success(&[
                "eye",
                threads,
                "--probe",
                "v(rail)",
                "--ui",
                "1000m",
                "--cdr",
                "pll",
                "--threshold",
                "0",
            ]);
            assert_eq!(
                json::parse(std::str::from_utf8(&report).unwrap())["eye_width"].number(),
                1.
            );
            assert_eq!(baseline.get_or_insert_with(|| report.clone()), &report);
            fs::read(f.0.join(threads)).unwrap()
        };
        assert_eq!(run("1"), run("20"));
        f.success(&["diff", "1", "20"]);
    }
}
