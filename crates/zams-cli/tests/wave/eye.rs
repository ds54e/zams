use super::{json, Fixture};
use std::fs::File;
use zams_cli::xwf2::Writer;

const UI: f64 = 97e-12;
const PHASE: f64 = 25e-12;
const OPTIONS: &[&str] = &[
    "eye", "eye", "--probe", "P,N", "--ui", "97p", "--phase", "25p",
];

// PRBS7 polynomial x^7 + x^6 + 1. Store just the corners of the trapezoids.
// Neither the threshold crossings nor the decision samples are stored rows.
fn prbs(f: &Fixture, bits: u32, columns: usize) -> (u32, f64) {
    let mut labels: Vec<_> = (0..columns).map(|i| format!("unused{i}")).collect();
    labels[..3].clone_from_slice(&["P".into(), "time_s".into(), "N".into()]);
    let mut w = Writer::new(File::create(f.0.join("eye")).unwrap(), &labels).unwrap();
    let mut row = vec![0.; columns];
    let mut sample = |t, level, common| {
        row[..3].copy_from_slice(&[common + 0.5 * level, t, common - 0.5 * level]);
        w.row(&row).unwrap();
    };
    let mut state = 0x7fu8;
    let mut level = 1.;
    let mut edges = 0;
    let mut squares = 0.;
    sample(PHASE, level, 3.);
    for k in 1..bits {
        state = ((state << 1) & 127) | (((state >> 6) ^ (state >> 5)) & 1);
        let next = if state & 1 == 1 { 1. } else { -1. };
        if level != next {
            let jitter = [-0.09375, 0.0625, 0., 0.03125][edges as usize % 4];
            let crossing = (f64::from(k) + jitter).mul_add(UI, PHASE);
            sample(crossing - 0.125 * UI, level, 2.);
            sample(crossing + 0.125 * UI, next, -5.);
            edges += 1;
            squares += jitter * jitter;
            level = next;
        }
    }
    sample(f64::from(bits).mul_add(UI, PHASE), level, 0.);
    w.finish().unwrap();
    (edges, (squares / f64::from(edges)).sqrt())
}

fn check(report: &[u8], edges: u32, rms_ui: f64) {
    let report = json::parse(std::str::from_utf8(report).unwrap());
    assert_eq!(report["crossings"].number(), f64::from(edges));
    assert!((report["eye_height"].number() - 2.).abs() <= 1e-9);
    for (key, expected) in [
        ("eye_width", 1. - 0.15625),
        ("jitter_pp", 0.15625),
        ("jitter_rms", rms_ui),
    ] {
        assert!(
            (report[key].number() / UI - expected).abs() <= 1e-9,
            "{key}"
        );
    }
}

#[test]
fn trapezoidal_prbs7_is_analytic_and_bit_identical_across_storage_layouts() {
    let f = Fixture::new();
    let mut reference = None;
    for columns in [3, 131] {
        let (edges, rms) = prbs(&f, 16384, columns);
        let report = f.success(OPTIONS);
        check(&report, edges, rms);
        assert_eq!(f.success(&[OPTIONS, &["--no-prune"]].concat()), report);
        assert_eq!(reference.get_or_insert(report.clone()), &report);
    }
}

#[test]
fn interpolates_rails_on_sparse_ramps_and_accounts_for_threshold_dwells() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "rail"]);
    // Center voltages closest to threshold are -0.25 and +0.25 on
    // the long falling ramp. The dwell consumes an extra 1/8 UI of width.
    for (t, v) in [
        (-1., -1.),
        (0., 0.),
        (0.125, 0.),
        (0.25, 1.),
        (2., 1.),
        (6., -1.),
    ] {
        w.row(&[t, v]).unwrap();
    }
    w.finish().unwrap();
    let r = f.post(&["eye", "eye", "--probe", "rail", "--ui", "1"]);
    for (key, v) in [
        ("crossings", 2.),
        ("eye_width", 0.875),
        ("eye_height", 0.5),
        ("jitter_pp", 0.),
        ("jitter_rms", 0.),
    ] {
        assert_eq!(r[key].number(), v, "{key}");
    }
}

#[test]
fn isolates_nan_and_run_boundaries_and_reports_closed_eyes() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "P", "N"]);
    for (t, v) in [(0.5, -1.), (1.5, 1.), (2., f64::NAN), (2.5, -1.)] {
        w.row(&[t, 3., 3. - v]).unwrap();
    }
    w.start_run();
    w.row(&[3.5, 0., -1.]).unwrap();
    w.row(&[4.5, 0., -1.]).unwrap();
    w.finish().unwrap();
    let args = ["eye", "eye", "--probe", "P,N", "--ui", "1"];
    let r = f.post(&args);
    assert_eq!(r["crossings"].number(), 1.);
    assert_eq!(r["eye_height"].number(), 2.);
    assert_eq!(r["eye_width"].number(), 1.);
    let shifted = f.post(&[&args[..], &["--phase", "0.5"]].concat());
    assert_eq!(shifted["eye_width"].number(), 1.);
    for flags in [&["--run", "1"][..], &["--threshold", "4"]] {
        let o = f.run(&[&args[..], flags].concat());
        assert!(!o.status.success() && o.stdout.is_empty());
        assert!(String::from_utf8_lossy(&o.stderr).contains("closed eye"));
    }
    for (probe, ui) in [("P", "0"), ("P", "NaN"), ("P,", "1"), ("P,absent", "1")] {
        let o = f.run(&["eye", "eye", "--probe", probe, "--ui", ui]);
        assert!(!o.status.success());
    }
}

#[test]
fn preserves_sub_timestamp_jitter_and_phase_at_a_large_ui_index() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "rail"]);
    let epoch = (1u64 << 40) as f64;
    for (offset, v) in [
        (-1., -4097.),
        (-0.25, -4097.),
        (0.25, 4095.),
        (0.75, 4095.),
        (1.25, -4097.),
        (2., -4097.),
    ] {
        w.row(&[epoch + offset, v]).unwrap();
    }
    w.finish().unwrap();
    let r = f.post(&[
        "eye",
        "eye",
        "--probe",
        "rail",
        "--ui",
        "1",
        "--threshold",
        "0",
        "--phase",
        "0.0001220703125",
    ]);
    assert_eq!(r["eye_width"].number(), 1. - 1. / 8192.);
    assert_eq!(r["jitter_pp"].number(), 1. / 8192.);
    assert_eq!(r["jitter_rms"].number(), 1. / 16384.);
    assert_eq!(r["eye_height"].number(), 8192.);
}

#[test]
fn interpolates_across_a_duration_larger_than_binary64() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "rail"]);
    w.row(&[-1e308, -1.]).unwrap();
    w.row(&[1e308, 1.]).unwrap();
    w.finish().unwrap();
    let r = f.post(&["eye", "eye", "--probe", "rail", "--ui", "1e308"]);
    assert_eq!(r["eye_width"].number(), 1e308);
    assert_eq!(r["eye_height"].number(), 1.);
    assert_eq!(r["jitter_rms"].number(), 0.);
}

#[cfg(target_os = "linux")]
#[test]
fn million_ui_projected_reader_stays_under_128_mib() {
    use std::{
        fs,
        process::{Command, Stdio},
        thread,
        time::Duration,
    };
    let f = Fixture::new();
    let (edges, rms) = prbs(&f, 1_000_000, 3);
    let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("wave")
        .args(OPTIONS)
        .current_dir(&f.0)
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let status = format!("/proc/{}/status", child.id());
    let mut peak = 0;
    while child.try_wait().unwrap().is_none() {
        if let Ok(s) = fs::read_to_string(&status) {
            // The first /proc snapshot can still describe the test runner
            // before exec. Only charge the eye reader for its own VmHWM.
            if !s
                .lines()
                .any(|line| line.split_whitespace().eq(["Name:", "zams"]))
            {
                continue;
            }
            if let Some(kib) = s.lines().find_map(|line| line.strip_prefix("VmHWM:")) {
                peak = peak.max(
                    kib.split_whitespace()
                        .next()
                        .unwrap()
                        .parse::<u64>()
                        .unwrap(),
                );
            }
        }
        thread::sleep(Duration::from_millis(5));
    }
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    check(&output.stdout, edges, rms);
    eprintln!("million-UI eye reader peak RSS: {peak} KiB");
    assert!((1..=128 * 1024).contains(&peak));
}

#[test]
fn differential_access_and_ground_references_resolve_and_preserve_tiny_jitter() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "v(outp,outn)", "v(p)"]);
    for offset in [-1e-180, 1e-180] {
        if offset > 0. {
            w.start_run();
        }
        for (t, x) in [(-0.5, -1.), (offset, 0.), (0.5, 1.)] {
            w.row(&[t, x, x]).unwrap();
        }
    }
    w.finish().unwrap();
    for label in ["V(outp, OUTN)", "v(p),v(0)", "v(p),v(gnd)", "v(p,0)"] {
        let r = f.post(&["eye", "eye", "--ui", "1", "--probe", label]);
        assert_eq!(r["crossings"].number(), 2.);
        assert_eq!(r["eye_height"].number(), 2.);
        assert_eq!(r["jitter_rms"].number(), 1e-180);
    }
}

#[test]
fn finite_differential_overflow_is_an_error_under_either_scan_mode() {
    let f = Fixture::new();
    for sign in [-1., 1.] {
        let mut w = f.writer("eye", &["time_s", "P", "N"]);
        for (t, x) in [(-0.5, -1.), (0.5, 1.)] {
            w.row(&[t, x, 0.]).unwrap();
        }
        // Later constant blocks would otherwise be pruned beyond the established rails.
        for t in 1..20_000 {
            w.row(&[
                f64::from(t),
                sign * f64::MAX,
                if t == 19_999 { -sign * f64::MAX } else { 0. },
            ])
            .unwrap();
        }
        w.finish().unwrap();
        for flags in [&[][..], &["--no-prune"]] {
            let out = f.run(&[&["eye", "eye", "--ui", "1", "--probe", "P,N"][..], flags].concat());
            assert!(!out.status.success());
            assert!(
                String::from_utf8_lossy(&out.stderr).contains("overflow"),
                "{out:?}"
            );
        }
    }
}

#[test]
fn default_threshold_counts_non_ground_terminals_in_each_spelling() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "v(p)", "v(n)", "P", "N", "v(p,n)"]);
    for (t, p, difference) in [(0.5, 0., -0.2), (1.5, 1.8, 0.4), (2.5, 0., -0.2)] {
        w.row(&[t, p, p - difference, p, p - difference, difference])
            .unwrap();
    }
    w.finish().unwrap();
    for (probe, threshold) in [
        ("v(p)", 0.9),
        ("v(p,0)", 0.9),
        ("v(p),v(0)", 0.9),
        ("v(p),v(gnd)", 0.9),
        ("P,0", 0.9),
        ("P,N", 0.),
        ("v(p),v(n)", 0.),
        ("v(p,n)", 0.1),
    ] {
        let r = f.post(&["eye", "eye", "--probe", probe, "--ui", "1"]);
        assert_eq!(r["threshold"].number(), threshold, "{probe}");
    }
    let mut w = f.writer("terminals", &["time_s", "v(p)", "v(n)"]);
    for (t, p) in [(0.5, 0.), (1.5, 0.6), (2.5, 0.)] {
        w.row(&[t, p, 0.2]).unwrap();
    }
    w.finish().unwrap();
    let r = f.post(&["eye", "terminals", "--probe", "v(p,n)", "--ui", "1"]);
    assert_eq!(r["threshold"].number(), 0.);
}
