#[path = "../../src/campaign/study/equiv.rs"]
mod equiv;
use equiv::{compare, Limits, Mode, Report, Trace};
use std::{fs::File, process::Command};
use zams_cli::xwf2::Writer;

const L: Limits = Limits {
    epsilon: 0.,
    delta: 1.,
    width: 1.,
    amplitude: 1.,
};
const FLAT: Trace = Trace {
    t: &[0., 20.],
    v: &[0., 0.],
};
const PULSE: Trace = Trace {
    t: &[0., 8., 9., 10., 20.],
    v: &[0., 0., 1., 0., 0.],
};
fn check(r: Report, reason: &str, exit: u8) {
    assert_eq!((r.reason, r.exit()), (reason, exit), "{r:?}");
}

#[test]
fn translated_linear_ramp_with_extra_knots() {
    let a = Trace {
        t: &[0., 20.],
        v: &[0., 20.],
    };
    let b = Trace {
        t: &[1., 4., 8., 21.],
        v: &[0., 3., 7., 20.],
    };
    let r = compare(a, b, L, Mode::Linear, true);
    assert_eq!(r.covered, [true, true]);
    assert!(!r.time_axes_identical);
    check(r, "PASS", 0);
}

#[test]
fn missing_pulse_only_reverse_tube_fails_at_inclusive_thresholds() {
    for sign in [-1., 1.] {
        let v = [0., 0., sign, 0., 0.];
        let b = Trace { v: &v, ..PULSE };
        let r = compare(FLAT, b, L, Mode::Linear, true);
        assert_eq!(r.covered, [true, false]);
        check(r, "UNMATCHED_GLITCH", 1);
        assert_eq!(
            compare(b, FLAT, L, Mode::Linear, true).covered,
            [false, true]
        );
        for limits in [
            Limits { width: 1.01, ..L },
            Limits {
                amplitude: 1.01,
                ..L
            },
        ] {
            check(
                compare(b, FLAT, limits, Mode::Linear, true),
                "EVENT_COUNT_MISMATCH",
                1,
            );
        }
    }
}

#[test]
fn event_mismatch_even_inside_voltage_tolerance() {
    let a = Trace {
        t: &[0., 10., 20.],
        v: &[0., 0.01, 0.01],
    };
    check(
        compare(a, FLAT, Limits { epsilon: 0.01, ..L }, Mode::Linear, true),
        "EVENT_COUNT_MISMATCH",
        1,
    );
}

#[test]
fn delayed_interior_ramp_requires_decreasing_shift() {
    let a = Trace {
        t: &[0., 5., 10., 20.],
        v: &[0., 0., 1., 1.],
    };
    let b = Trace {
        t: &[0., 6., 11., 20.],
        ..a
    };
    let r = compare(a, b, L, Mode::Linear, true);
    assert_eq!(r.covered, [true; 2]);
    check(r, "ORDER_VIOLATED", 1);
}

#[test]
fn zoh_declared_on_paired_step_avoids_boundary_ramp() {
    let a = Trace {
        t: &[0., 10., 20.],
        v: &[0., 1., 1.],
    };
    let b = Trace {
        t: &[0., 9., 10., 20.],
        v: &[0., 0., 1., 1.],
    };
    check(compare(a, b, L, Mode::RnmA, true), "PASS", 0);
    check(compare(a, b, L, Mode::Linear, true), "TUBE_EXCEEDED", 1);
    let late = Trace {
        t: &[0., 11., 20.],
        ..a
    };
    check(compare(a, late, L, Mode::RnmA, true), "ORDER_VIOLATED", 1);
    let end = Trace {
        t: &[0., 20.],
        v: &[0., 1.],
    };
    check(
        compare(end, FLAT, L, Mode::RnmA, true),
        "EVENT_COUNT_MISMATCH",
        1,
    );
}

#[test]
fn identical_axis_uses_sample_diff_even_when_shift_would_hide_error() {
    let a = Trace {
        t: &[0., 9., 10., 20.],
        v: &[0., 1., 1., 1.],
    };
    let b = Trace {
        v: &[0., 0., 1., 1.],
        ..a
    };
    let r = compare(a, b, L, Mode::RnmA, true);
    assert!(r.time_axes_identical);
    check(r, "TUBE_EXCEEDED", 1);
    check(
        compare(a, b, Limits { epsilon: 1., ..L }, Mode::RnmA, true),
        "PASS",
        0,
    );
}

#[test]
fn malformed_inputs_are_usage_errors_on_either_side() {
    for x in [
        Trace { t: &[], v: &[] },
        Trace { t: &[0.], v: &[1.] },
        Trace { v: &[0.], ..FLAT },
        Trace {
            t: &[0., 0.],
            ..FLAT
        },
        Trace {
            t: &[1., 0.],
            ..FLAT
        },
        Trace {
            t: &[0., f64::INFINITY],
            ..FLAT
        },
        Trace {
            v: &[f64::NAN, 0.],
            ..FLAT
        },
        Trace {
            v: &[0., f64::NEG_INFINITY],
            ..FLAT
        },
    ] {
        for (a, b) in [(x, FLAT), (FLAT, x)] {
            check(
                compare(a, b, L, Mode::Linear, true),
                "TUBE_USAGE_INVALID",
                3,
            );
        }
    }
    check(
        compare(FLAT, FLAT, L, Mode::Linear, false),
        "TUBE_USAGE_INVALID",
        3,
    );
    for value in [-1., f64::NAN, f64::INFINITY] {
        for l in [
            Limits { delta: value, ..L },
            Limits {
                epsilon: value,
                ..L
            },
            Limits {
                amplitude: value,
                ..L
            },
            Limits { width: value, ..L },
        ] {
            check(
                compare(FLAT, FLAT, l, Mode::Linear, true),
                "TUBE_USAGE_INVALID",
                3,
            );
        }
    }
    for delta in [0., 2., 3.] {
        check(
            compare(FLAT, FLAT, Limits { delta, ..L }, Mode::Linear, true),
            "TUBE_USAGE_INVALID",
            3,
        );
    }
}

#[test]
fn autonomous_ignores_initial_phase_but_detects_power_change() {
    let t: Vec<_> = (0..41).map(f64::from).collect();
    let wave = |phase: usize, amp: f64| {
        (0..41)
            .map(|i| amp * [0., 1., 0., -1.][(i + phase) % 4])
            .collect::<Vec<_>>()
    };
    let (a, b, c) = (wave(0, 1.), wave(1, 1.), wave(1, 2.));
    let trace = |v| Trace { t: &t, v };
    check(
        compare(trace(&a), trace(&b), L, Mode::MetricsOnly, true),
        "PASS",
        0,
    );
    check(
        compare(trace(&a), trace(&c), L, Mode::MetricsOnly, true),
        "TUBE_EXCEEDED",
        1,
    );
    check(
        compare(FLAT, FLAT, L, Mode::MetricsOnly, true),
        "TUBE_USAGE_INVALID",
        3,
    );
}

#[test]
fn exhaustive_binary_traces_are_symmetric_and_reflexive() {
    let bits = |n: usize| std::array::from_fn::<_, 5, _>(|i| ((n >> i) & 1) as f64);
    for mode in [Mode::Linear, Mode::RnmA] {
        for i in 0..32 {
            let v = bits(i);
            let a = Trace {
                t: &[0., 3., 8., 10., 20.],
                v: &v,
            };
            check(compare(a, a, L, mode, true), "PASS", 0);
            for j in 0..32 {
                let w = bits(j);
                let b = Trace {
                    t: &[1., 4., 9., 11., 21.],
                    v: &w,
                };
                let x = compare(a, b, L, mode, true);
                let reverse = if mode == Mode::RnmA { Mode::RnmB } else { mode };
                let y = compare(b, a, L, reverse, true);
                assert_eq!(x.reason, y.reason);
                assert_eq!(x.covered, [y.covered[1], y.covered[0]]);
                assert_eq!(x.exit() == 0, i == j);
            }
        }
    }
}

#[test]
fn independent_workers_repeat_exactly() {
    let run = || {
        let signal = Trace {
            t: &[0., 1., 2., 3., 4., 5., 6., 7., 8.1],
            v: &[0., 1., 0., 1., 0., 1., 0., 1., 0.],
        };
        let (period, jitter, rms) = equiv::metrics(signal).unwrap();
        (
            compare(FLAT, PULSE, L, Mode::Linear, true),
            period.to_bits(),
            jitter.to_bits(),
            rms.map(f64::to_bits),
        )
    };
    let expected = run();
    for count in 1..=20 {
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..count).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), expected);
            }
        });
    }
}

#[test]
fn resolved_analog_ramp_has_no_extra_step_events() {
    let a = Trace {
        t: &[0., 10., 20.],
        v: &[0., 1., 1.],
    };
    let b = Trace {
        t: &[0., 9., 10., 11., 20.],
        v: &[0., 0., 0.5, 1., 1.],
    };
    for (x, y, mode) in [(a, b, Mode::RnmA), (b, a, Mode::RnmB)] {
        let r = compare(x, y, L, mode, true);
        assert_eq!(r.events, [1, 1]);
        check(r, "TUBE_EXCEEDED", 1);
    }
}

#[test]
fn same_count_does_not_hide_unmatched_glitch() {
    let small = Trace {
        v: &[0., 0., 0.5, 0., 0.],
        ..PULSE
    };
    check(
        compare(
            PULSE,
            small,
            Limits { epsilon: 1., ..L },
            Mode::Linear,
            true,
        ),
        "UNMATCHED_GLITCH",
        1,
    );
}

#[test]
fn cli_reports_scoped_json_and_process_status() {
    let dir = std::env::temp_dir().join(format!("equiv-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let write = |name: &str, x: Trace<'_>| {
        let mut w = Writer::new(
            File::create(dir.join(name)).unwrap(),
            &["time_s".into(), "out".into()],
        )
        .unwrap();
        for (&t, &v) in x.t.iter().zip(x.v) {
            w.row(&[t * 1e-9, v]).unwrap();
        }
        w.finish().unwrap();
    };
    write("a.zwf", FLAT);
    write("b.zwf", PULSE);
    let invoke = |other: &str, extra: &[&str], exit: i32, reason: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "study",
                "equiv",
                "--a",
                "a.zwf",
                "--b",
                other,
                "--epsilon-v",
                "1mV",
                "--delta-t",
                "1ns",
                "--glitch-min-width",
                "10ps",
                "--glitch-min-amp",
                "5mV",
            ])
            .args(extra)
            .output()
            .unwrap();
        let json = String::from_utf8(output.stdout).unwrap();
        assert_eq!(
            output.status.code(),
            Some(exit),
            "{json} {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            json.contains(&format!(r#""reason_code":"{reason}""#)),
            "{json}"
        );
        json
    };
    let pass = invoke("a.zwf", &[], 0, "PASS");
    assert!(pass.contains(r#""time_axes_identical":true"#));
    assert!(pass.contains("within declared stimulus only"));
    invoke("b.zwf", &[], 1, "UNMATCHED_GLITCH");
    invoke("b.zwf", &["--unidirectional"], 3, "TUBE_USAGE_INVALID");
    invoke("b.zwf", &["--rnm-side", "other"], 3, "TUBE_USAGE_INVALID");
    let t: Vec<_> = (0..41).map(f64::from).collect();
    let v: Vec<_> = (0..41).map(|i| [0., 1., 0., -1.][i % 4]).collect();
    write("a.zwf", Trace { t: &t, v: &v });
    let metrics = invoke("a.zwf", &["--autonomous", "metrics-only"], 0, "PASS");
    assert!(metrics.contains(r#""mode":"metrics-only""#));
    assert!(metrics.contains("within declared stimulus only"));
    assert!(!metrics.contains("a_to_b"));
    std::fs::remove_dir_all(dir).unwrap();
}
