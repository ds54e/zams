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
fn help_describes_start_time_alignment_and_all_tube_verdicts() {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["study", "equiv", "--help"])
        .output()
        .unwrap();
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    for phrase in [
        "difference in start times",
        "zero shift",
        "identical time axes",
        "PASS",
        "ORDER_VIOLATED",
        "TUBE_EXCEEDED",
        "UNMATCHED_GLITCH",
        "EVENT_COUNT_MISMATCH",
        "TUBE_USAGE_INVALID",
    ] {
        assert!(text.contains(phrase), "missing {phrase} in {text}");
    }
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
fn subthreshold_ripple_preserves_the_pulse_and_its_event_count() {
    let limits = Limits { epsilon: 0.01, ..L };
    let t = [0., 8., 8.5, 9., 9.5, 10., 12., 15., 20.];
    let quiet = Trace {
        t: &t,
        v: &[0., 0., 0.5, 1., 0.5, 0., 0., 0., 0.],
    };
    let ripple = Trace {
        t: &t,
        v: &[0., 0., 0.5, 1., 0.5, 0., 1e-9, 0., 1e-9],
    };
    let report = compare(quiet, ripple, limits, Mode::Linear, true);
    assert_eq!(report.events, [2, 2]);
    check(report, "PASS", 0);
    check(
        compare(ripple, FLAT, limits, Mode::Linear, true),
        "UNMATCHED_GLITCH",
        1,
    );
}

#[test]
fn small_steps_accumulate_and_qualifying_glitches_still_bind() {
    let ramp = Trace {
        t: &[0., 5., 10., 15., 20.],
        v: &[0., 0.004, 0.003, 0.009, 0.012],
    };
    let limits = Limits { epsilon: 0.01, ..L };
    let report = compare(ramp, FLAT, limits, Mode::Linear, true);
    assert_eq!(report.events, [1, 0]);
    check(report, "EVENT_COUNT_MISMATCH", 1);
    check(
        compare(PULSE, FLAT, Limits { epsilon: 2., ..L }, Mode::Linear, true),
        "UNMATCHED_GLITCH",
        1,
    );
}

#[test]
fn aligned_ringing_keeps_matching_across_voltage_thresholds() {
    // Corresponding swings straddle 20 mV and 3 mV. No samples differ
    // by more than 1.75 mV, including at the first overshoot.
    let a = Trace {
        t: &[0., 5., 10., 15., 20., 25., 30., 40.],
        v: &[0., 1.3, 0.9, 1.0105, 0.9902, 1.0015, 0.9984, 0.9984],
    };
    let b = Trace {
        v: &[0., 1.29825, 0.901, 1.0100, 0.9905, 1.0014, 0.9986, 0.9986],
        ..a
    };
    let limits = Limits {
        epsilon: 0.0015,
        amplitude: 0.1,
        ..L
    };
    let shifted = Trace {
        t: &[0.5, 5.5, 10.5, 15.5, 20.5, 25.5, 30.5, 40.5],
        ..b
    };
    for (x, y) in [(a, b), (b, a), (a, shifted), (shifted, a)] {
        check(
            compare(x, y, limits, Mode::Linear, true),
            "TUBE_EXCEEDED",
            1,
        );
        for mv in [2., 3., 5., 7., 10., 15., 20., 30., 50.] {
            let r = compare(
                x,
                y,
                Limits {
                    epsilon: mv * 1e-3,
                    ..limits
                },
                Mode::Linear,
                true,
            );
            assert_eq!(r.events[0], r.events[1], "{mv} mV");
            check(r, "PASS", 0);
        }
    }
}

const CLOCK_LIMITS: Limits = Limits {
    epsilon: 0.1,
    amplitude: 0.05,
    width: 0.02,
    delta: 0.02,
};

#[test]
fn glitches_on_both_clock_levels_bind_in_either_direction() {
    let limits = CLOCK_LIMITS;
    let clock = Trace {
        t: &[
            0., 1., 1.1, 3., 3.05, 3.15, 3.2, 5., 5.1, 7., 7.05, 7.15, 7.2, 9., 9.1, 13., 13.1, 16.,
        ],
        v: &[
            0., 0., 1., 1., 1., 1., 1., 1., 0., 0., 0., 0., 0., 0., 1., 1., 0., 0.,
        ],
    };
    for (i, outward) in [(4, 0.08), (10, -0.08)] {
        for dv in [outward, -outward] {
            let mut v = clock.v.to_vec();
            v[i] += dv;
            v[i + 1] += dv;
            let pulse = Trace { v: &v, ..clock };
            for (a, b) in [(clock, pulse), (pulse, clock)] {
                check(
                    compare(a, b, limits, Mode::Linear, true),
                    "UNMATCHED_GLITCH",
                    1,
                );
            }
            check(compare(pulse, pulse, limits, Mode::Linear, true), "PASS", 0);
            if dv == outward {
                // The excursion is 0.15 ns wide at half its 80 mV prominence.
                for loose in [
                    Limits {
                        width: 0.16,
                        ..limits
                    },
                    Limits {
                        amplitude: 0.09,
                        ..limits
                    },
                ] {
                    check(compare(clock, pulse, loose, Mode::Linear, true), "PASS", 0);
                }
            }
        }
    }
}

fn check_clock_pair(t: &[f64], a: &[f64], b: &[f64], reason: &str, exit: u8) {
    check_clock_traces(Trace { t, v: a }, Trace { t, v: b }, reason, exit);
}

fn check_clock_traces(a: Trace<'_>, b: Trace<'_>, reason: &str, exit: u8) {
    for sign in [1., -1.] {
        let signed = |v: &[f64]| v.iter().map(|x| sign * x).collect::<Vec<_>>();
        let x = Trace {
            t: a.t,
            v: &signed(a.v),
        };
        let y = Trace {
            t: b.t,
            v: &signed(b.v),
        };
        for (v, w) in [(x, y), (y, x)] {
            for width in [CLOCK_LIMITS.width, 0.] {
                let limits = Limits {
                    width,
                    ..CLOCK_LIMITS
                };
                let r = compare(v, w, limits, Mode::Linear, true);
                assert_eq!(r.covered, [true; 2]);
                check(r, reason, exit);
            }
        }
    }
}

const CLOCK_TIMES: &[f64] = &[0., 1., 1.1, 3., 3.05, 3.15, 3.2, 5., 5.1, 7.];

fn clock_with_glitch(ripple: f64) -> [f64; 10] {
    [0., 0., 1., 1. - ripple, 1.08, 1.08, 1. + ripple, 1., 0., 0.]
}

#[test]
fn residual_settling_does_not_hide_a_clock_glitch() {
    let clock = [0., 0., 1., 1., 1., 1., 1., 1., 0., 0.];
    for ripple in [1e-12, 1e-9, 1e-6] {
        check_clock_pair(
            CLOCK_TIMES,
            &clock,
            &clock_with_glitch(ripple),
            "UNMATCHED_GLITCH",
            1,
        );
    }

    // The first sample on the rising edge takes the range just over
    // 0.5 mV. The preceding 1.9 ns still form a settled section.
    let t = [0., 1., 1.1, 3., 3.001, 3.05, 3.15, 3.2, 5., 5.1, 7.];
    let clock = [0., 0., 1., 1., 1., 1., 1., 1., 1., 0., 0.];
    let pulse = [0., 0., 1. - 1e-6, 1., 1.0004995, 1.08, 1.08, 1., 1., 0., 0.];
    check_clock_pair(&t, &clock, &pulse, "UNMATCHED_GLITCH", 1);
}

#[test]
fn exact_and_rippled_clock_glitches_match() {
    for ripple in [1e-12, 1e-9, 1e-6] {
        check_clock_pair(
            CLOCK_TIMES,
            &clock_with_glitch(0.),
            &clock_with_glitch(ripple),
            "PASS",
            0,
        );
    }
}

#[test]
fn repeated_samples_on_a_ramp_do_not_create_a_glitch() {
    // Both sides of the peak have a repeated level for just 5 ps.
    let t = [0., 1., 1.4, 1.405, 2., 2.595, 2.6, 3., 4.];
    let clean = [0., 0., 0.4, 0.405, 1., 0.405, 0.4, 0., 0.];
    let rounded = [0., 0., 0.4, 0.4, 1., 0.4, 0.4, 0., 0.];
    check_clock_pair(&t, &clean, &rounded, "PASS", 0);
}

#[test]
fn slow_triangle_samples_straddling_the_level_band_still_match() {
    // Both 60 ps sections exceed the dwell, but only the 0.4 mV spans fit the band.
    let t = [0., 90., 90.06, 100., 109.94, 110., 200.];
    let a = [0., 0.9, 0.9006, 1., 0.9006, 0.9, 0.];
    let b = [0., 0.9, 0.9004, 1., 0.9004, 0.9, 0.];
    check_clock_pair(&t, &a, &b, "PASS", 0);

    // Steepening just the approach from the base or just the climb to
    // the peak still leaves a ramp at the other end of the section.
    let steep_base = [0., 1., 1.06, 11., 20.94, 21., 22.];
    let steep_peak = [0., 90., 90.06, 91., 91.94, 92., 182.];
    check_clock_pair(&steep_base, &a, &b, "PASS", 0);
    check_clock_pair(&steep_peak, &a, &b, "PASS", 0);
}

#[test]
fn slow_triangle_matches_across_sampling_grids() {
    let triangle = Trace {
        t: &[0., 100., 200.],
        v: &[0., 1., 0.],
    };
    // Extra knots on the same 10 mV/ns ramps span 0.4 mV in 40 ps.
    let adaptive = Trace {
        t: &[0., 90., 90.04, 100., 109.96, 110., 200.],
        v: &[0., 0.9, 0.9004, 1., 0.9004, 0.9, 0.],
    };
    check_clock_traces(triangle, adaptive, "PASS", 0);
}

#[test]
fn slow_clock_level_drift_preserves_a_real_glitch() {
    // The high level drifts by 0.2 mV/ns on both sides of an 80 mV pulse.
    let clock = [
        0., 0., 1., 1.00038, 1.00039, 1.00041, 1.00042, 1.00078, 0., 0.,
    ];
    let mut pulse = clock;
    pulse[4] += 0.08;
    pulse[5] += 0.08;
    check_clock_pair(CLOCK_TIMES, &clock, &pulse, "UNMATCHED_GLITCH", 1);
}

#[test]
fn densely_sampled_levels_require_a_bounded_range_over_the_whole_dwell() {
    // Three 8 ps intervals can establish a level. Each 0.4 mV ramp
    // increment fits the 0.5 mV band, but together they exceed it.
    let t = [
        0.9, 1., 1.008, 1.016, 1.024, 1.1, 1.2, 1.3, 1.308, 1.316, 1.324, 1.424,
    ];
    let clock = [0., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 0.];
    let pulse = |d: f64| {
        let (a, b, c) = (1. - 3. * d, 1. - 2. * d, 1. - d);
        [0., a, b, c, 1., 1.08, 1.08, 1., c, b, a, 0.]
    };
    check_clock_pair(&t, &clock, &pulse(1e-6), "UNMATCHED_GLITCH", 1);
    check_clock_pair(&t, &clock, &pulse(4e-4), "PASS", 0);
}

#[test]
fn in_tube_pulse_must_also_meet_the_glitch_width_limit() {
    let limits = Limits {
        epsilon: 0.1,
        amplitude: 0.05,
        width: 1.,
        delta: 0.01,
    };
    let narrow = Trace {
        t: &[0., 8., 8.01, 8.02, 20.],
        v: &[0., 0., 0.06, 0., 0.],
    };
    let wide = Trace {
        t: PULSE.t,
        ..narrow
    };
    for (x, y) in [(FLAT, narrow), (narrow, FLAT)] {
        let r = compare(x, y, limits, Mode::Linear, true);
        assert_eq!(r.events, [0, 0]);
        check(r, "PASS", 0);
    }
    check(
        compare(FLAT, wide, limits, Mode::Linear, true),
        "UNMATCHED_GLITCH",
        1,
    );
}

#[test]
fn an_opposite_swing_cannot_confirm_a_missing_turn() {
    let a = Trace {
        t: &[0., 5., 10., 15., 20.],
        v: &[0., 1., 0.98, 1.2, 1.2],
    };
    let b = Trace {
        v: &[0., 0.989, 0.991, 1.2, 1.2],
        ..a
    };
    let limits = Limits {
        epsilon: 0.015,
        ..L
    };
    check(
        compare(a, b, limits, Mode::Linear, true),
        "EVENT_COUNT_MISMATCH",
        1,
    );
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
        t: &[0., 10., 11., 20.],
        ..b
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
fn long_analog_ramp_stays_linear_with_or_without_interior_knots() {
    let limits = Limits {
        epsilon: 1e-3,
        delta: 10e-12,
        width: 100e-12,
        amplitude: 0.05,
    };
    let held = Trace {
        t: &[0., 10e-9, 40e-9],
        v: &[0., 1., 1.],
    };
    let ramp = Trace {
        t: &[0., 1e-9, 10e-9, 40e-9],
        v: &[0., 0., 1., 1.],
    };
    let dense = Trace {
        t: &[0., 1e-9, 5.5e-9, 10e-9, 40e-9],
        v: &[0., 0., 0.5, 1., 1.],
    };
    check(compare(ramp, dense, limits, Mode::Linear, true), "PASS", 0);
    for (a, b) in [(held, ramp), (held, dense), (ramp, ramp)] {
        for (x, y, mode) in [(a, b, Mode::RnmA), (b, a, Mode::RnmB)] {
            check(compare(x, y, limits, mode, true), "TUBE_EXCEEDED", 1);
        }
    }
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
fn autonomous_harmonics_include_narrow_excursions_between_uniform_samples() {
    // A unit triangle has no second harmonic. A triangular notch of
    // half-width 1 and depth d adds sqrt(2) d sinc(2*pi/T)^2 / T RMS.
    let t: Vec<_> = (0..4)
        .flat_map(|i| [0., 64., 65., 66., 67., 128., 192.].map(move |x| 256. * f64::from(i) + x))
        .collect();
    let wave = |d| {
        (0..4)
            .flat_map(|_| [0., 1., 63. / 64., 62. / 64. - d, 61. / 64., 0., -1.])
            .collect::<Vec<_>>()
    };
    let (a, b) = (wave(0.), wave(0.875));
    let trace = |v| Trace { t: &t, v };
    let l = Limits {
        epsilon: 0.001,
        ..L
    };
    check(
        compare(trace(&a), trace(&b), l, Mode::MetricsOnly, true),
        "TUBE_EXCEEDED",
        1,
    );
    let u = std::f64::consts::TAU / 256.;
    let expected = 2_f64.sqrt() * 0.875 * (u.sin() / u).powi(2) / 256.;
    assert!((equiv::metrics(trace(&b)).unwrap().2[1] - expected).abs() < 1e-14);
}

#[test]
fn exhaustive_binary_traces_are_symmetric_and_reflexive() {
    // Bracket each binary transition with a sample one delta before it.
    let bits = |n: usize| std::array::from_fn::<_, 9, _>(|i| ((n >> (i / 2)) & 1) as f64);
    for mode in [Mode::Linear, Mode::RnmA] {
        for i in 0..32 {
            let v = bits(i);
            let a = Trace {
                t: &[0., 2., 3., 7., 8., 9., 10., 19., 20.],
                v: &v,
            };
            check(compare(a, a, L, mode, true), "PASS", 0);
            for j in 0..32 {
                let w = bits(j);
                let b = Trace {
                    t: &[1., 3., 4., 8., 9., 10., 11., 20., 21.],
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
fn rnm_staircases_count_each_matched_edge_on_both_sides() {
    for sign in [1., -1.] {
        let v = [0., sign * 0.25, sign * 0.5, sign * 0.75, sign * 0.75];
        let held = Trace {
            t: &[0., 10., 20., 30., 40.],
            v: &v,
        };
        let analog = Trace {
            t: &[0., 9.99, 10., 19.99, 20., 29.99, 30., 40.],
            v: &[0., 0., v[1], v[1], v[2], v[2], v[3], v[4]],
        };
        // Consecutive changes on a common grid, each within delta.
        let fast = Trace {
            t: &[0., 0.1, 0.2, 0.3, 40.],
            ..held
        };
        for (epsilon, amplitude) in [(0.01, 0.05), (0.24, 10.)] {
            let limits = Limits {
                epsilon,
                amplitude,
                delta: 0.1,
                width: 0.1,
            };
            // On identical axes too, the analog side needs a sample just
            // before each edge. Only the RNM side may omit those samples.
            for (rnm, other) in [(fast, fast), (held, analog), (analog, analog)] {
                for (a, b, mode) in [(rnm, other, Mode::RnmA), (other, rnm, Mode::RnmB)] {
                    let r = compare(a, b, limits, mode, true);
                    assert_eq!(r.events, [3, 3]);
                    check(r, "PASS", 0);
                }
            }
            // Treating the sparse knots as analog instead gives one
            // long ramp, even with identical sample values.
            for (mode, counts) in [(Mode::RnmA, [3, 1]), (Mode::RnmB, [1, 3])] {
                let ramp = compare(held, held, limits, mode, true);
                assert_eq!(ramp.events, counts);
                check(ramp, "EVENT_COUNT_MISMATCH", 1);
            }
        }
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

#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fs, path::Path};

fn pvt_fixture() -> std::path::PathBuf {
    let dir = test_dir::create("equiv-pvt");
    fs::create_dir(dir.join("data")).unwrap();
    let write = |name: &str, x: Trace<'_>| {
        let mut w = Writer::new(
            File::create(dir.join("data").join(name)).unwrap(),
            &["time_s".into(), "out".into()],
        )
        .unwrap();
        for (&t, &v) in x.t.iter().zip(x.v) {
            w.row(&[t * 1e-9, v]).unwrap();
        }
        w.finish().unwrap();
    };
    write("flat", FLAT);
    write("pulse", PULSE);
    let t: Vec<_> = (0..41).map(f64::from).collect();
    let v: Vec<_> = (0..41).map(|i| [0., 1., 0., -1.][i % 4]).collect();
    write("clock", Trace { t: &t, v: &v });
    dir
}

fn equiv_command(dir: &Path) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(dir).args([
        "study",
        "equiv",
        "--epsilon-v",
        "1mV",
        "--delta-t",
        "1ns",
        "--glitch-min-width",
        "10ps",
        "--glitch-min-amp",
        "5mV",
    ]);
    cmd
}

fn pvt(dir: &Path, input: &str, extra: &[&str], exit: i32) -> Json {
    fs::write(dir.join("data/pvt.json"), input).unwrap();
    let output = equiv_command(dir)
        .args(["--pvt", "data/pvt.json"])
        .args(extra)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(exit), "{output:?}");
    json::parse(std::str::from_utf8(&output.stdout).unwrap())
}

#[test]
fn voltage_limits_reject_current_recordings_on_either_side() {
    let dir = pvt_fixture();
    for (name, label) in [("i", "i(v1)"), ("branch", "I(V1)"), ("v", "v(h,ref)")] {
        let mut w = Writer::new(
            File::create(dir.join("data").join(name)).unwrap(),
            &[label.into(), "time_s".into()],
        )
        .unwrap();
        w.row(&[0., 0.]).unwrap();
        w.row(&[1e-5, 20e-9]).unwrap();
        w.finish().unwrap();
    }
    for (a, b, exit) in [
        ("i", "i", 3),
        ("branch", "v", 3),
        ("v", "i", 3),
        ("v", "v", 0),
    ] {
        let out = equiv_command(&dir)
            .args(["--a", &format!("data/{a}"), "--b", &format!("data/{b}")])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(exit), "{out:?}");
    }
    let report = pvt(
        &dir,
        r#"{"corners":[{"name":"current","a":"i","b":"i"}]}"#,
        &[],
        3,
    );
    assert_eq!(
        report["study_equiv"]["reason_code"].string(),
        "TUBE_USAGE_INVALID"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn pvt_preserves_manifest_order_metadata_and_metrics_mode() {
    let dir = pvt_fixture();
    let input = r#"{"corners":[
        {"name":"TT","process":"tt","voltage_v":1.8,"temp_c":27,"a":"flat","b":"flat"},
        {"name":"SS","process":"ss","voltage_v":1.6,"temp_c":125,"a":"pulse","b":"pulse"},
        {"name":"FF","process":"ff","voltage_v":2,"temp_c":-40,"a":"clock","b":"clock"}
    ]}"#;
    let report = pvt(&dir, input, &[], 0);
    let r = &report["study_equiv"];
    assert_eq!(r["mode"].string(), "tube");
    assert_eq!(
        r["claim"].string(),
        "correlation within declared stimulus only"
    );
    assert_eq!(r["reason_code"].string(), "PASS");
    let s = &r["pvt_summary"];
    assert_eq!(s["total"].number(), 3.);
    assert_eq!(s["passed"].number(), 3.);
    assert_eq!(s["failed"].number(), 0.);
    assert_eq!(s["inconclusive"].number(), 0.);
    assert!(matches!(s["worst_corner"], Json::Null));
    let corners = r["corners"].array();
    assert_eq!(corners.len(), 3);
    for (c, (name, v, t)) in
        corners
            .iter()
            .zip([("TT", 1.8, 27.), ("SS", 1.6, 125.), ("FF", 2., -40.)])
    {
        assert_eq!(c["name"].string(), name);
        assert_eq!(c["process"].string(), name.to_lowercase());
        assert_eq!(c["voltage_v"].number(), v);
        assert_eq!(c["temp_c"].number(), t);
        assert_eq!(c["reason_code"].string(), "PASS");
        assert!(matches!(c["time_axes_identical"], Json::True));
        assert!(matches!(c["a_to_b"], Json::True));
    }
    let metrics = pvt(
        &dir,
        r#"{"corners":[{"name":"osc","a":"clock","b":"clock"}]}"#,
        &["--autonomous", "metrics-only"],
        0,
    );
    assert_eq!(metrics["study_equiv"]["mode"].string(), "metrics-only");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn pvt_rolls_up_the_first_most_severe_result_and_finishes_the_sweep() {
    let dir = pvt_fixture();
    let input = r#"{"corners":[
        {"name":"TT","a":"flat","b":"flat"},
        {"name":"SS","a":"flat","b":"pulse"},
        {"name":"FF","a":"pulse","b":"pulse"}
    ]}"#;
    let report = pvt(&dir, input, &[], 1);
    let r = &report["study_equiv"];
    assert_eq!(r["reason_code"].string(), "UNMATCHED_GLITCH");
    assert_eq!(r["pvt_summary"]["worst_corner"].string(), "SS");
    assert_eq!(r["pvt_summary"]["failed"].number(), 1.);
    assert_eq!(r["pvt_summary"]["passed"].number(), 2.);
    assert!(matches!(
        r["corners"].array()[1]["time_axes_identical"],
        Json::False
    ));
    let mixed = input.replace(
        r#""FF""#,
        r#""missing","a":"absent","b":"flat"},{"name":"FF""#,
    );
    let report = pvt(&dir, &mixed, &["--rnm-side", "b"], 3);
    let r = &report["study_equiv"];
    assert_eq!(r["reason_code"].string(), "TUBE_USAGE_INVALID");
    assert_eq!(r["pvt_summary"]["worst_corner"].string(), "missing");
    assert_eq!(r["pvt_summary"]["inconclusive"].number(), 1.);
    assert_eq!(r["corners"].array()[3]["reason_code"].string(), "PASS");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn pvt_rejects_conflicts_bad_schema_and_nonregular_inputs() {
    let dir = pvt_fixture();
    let valid = r#"{"corners":[{"name":"x","a":"flat","b":"flat"}]}"#;
    let invalid = |input, extra: &[&str]| {
        let r = pvt(&dir, input, extra, 3);
        assert_eq!(
            r["study_equiv"]["reason_code"].string(),
            "TUBE_USAGE_INVALID"
        );
    };
    for flag in ["--a", "--b"] {
        invalid(valid, &[flag, "data/flat"]);
    }
    for input in [
        r#"{"corners":[]}"#,
        r#"{"corners":[{"name":"x","a":"flat","b":"flat"},{"name":"x","a":"flat","b":"flat"}]}"#,
        r#"{"corners":[{"name":"","a":"flat","b":"flat"}]}"#,
        r#"{"corners":[{"name":"x","a":"flat","b":"flat","extra":0}]}"#,
        r#"{"corners":[{"name":"x","a":"flat","b":"flat","\u0061":"flat"}]}"#,
        r#"{"corners":[{"name":"x","a":"flat","b":"flat"}],"extra":0}"#,
        r#"{"corners":[{"name":"x","a":"flat","b":"."}]}"#,
    ] {
        invalid(input, &[]);
    }
    let long = valid.replace('x', &"x".repeat(257));
    invalid(&long, &[]);
    fs::remove_dir_all(dir).unwrap();
}

#[cfg(unix)]
#[test]
fn pvt_and_single_pair_reject_fifos_without_a_writer() {
    use std::{
        process::Stdio,
        time::{Duration, Instant},
    };
    let dir = pvt_fixture();
    assert!(Command::new("mkfifo")
        .arg(dir.join("pipe"))
        .status()
        .unwrap()
        .success());
    for args in [&["--pvt", "pipe"][..], &["--a", "data/flat", "--b", "pipe"]] {
        let mut child = equiv_command(&dir)
            .args(args)
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let start = Instant::now();
        while child.try_wait().unwrap().is_none() {
            if start.elapsed() > Duration::from_secs(5) {
                child.kill().unwrap();
                child.wait().unwrap();
                panic!("blocked opening FIFO");
            }
            std::thread::sleep(Duration::from_millis(10));
        }
        let out = child.wait_with_output().unwrap();
        assert_eq!(out.status.code(), Some(3));
        assert_eq!(
            json::parse(std::str::from_utf8(&out.stdout).unwrap())["study_equiv"]["reason_code"]
                .string(),
            "TUBE_USAGE_INVALID"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1523_translated_windows_allow_subtraction_roundoff_only() {
    let limits = Limits {
        epsilon: 1e-12,
        delta: 20e-12,
        ..L
    };
    let a = Trace {
        t: &[5e-9, 20e-9],
        v: &[0., 1.],
    };
    let b = Trace {
        t: &[5.002e-9, 20.002e-9],
        ..a
    };
    for (x, y) in [(a, b), (b, a)] {
        check(compare(x, y, limits, Mode::Linear, true), "PASS", 0);
    }
    // Flat traces isolate the duration test from the voltage checks.
    let flat = Trace { v: &[0., 0.], ..a };
    for t in [[5.002e-9, 20.003e-9], [5e-9, 20e-9_f64.next_up()]] {
        let longer = Trace { t: &t, ..flat };
        check(
            compare(flat, longer, limits, Mode::Linear, true),
            "ORDER_VIOLATED",
            1,
        );
    }
}

#[test]
fn issue_1523_late_windows_use_endpoint_precision_in_both_directions() {
    let limits = Limits {
        epsilon: 1e-12,
        delta: 20e-12,
        ..L
    };
    for (original, shifted) in [
        ([100e-9, 110e-9], [100.002e-9, 110.002e-9_f64]),
        ([1e-3, 1e-3 + 10e-9], [1e-3 + 2e-12, 1e-3 + 10.002e-9]),
    ] {
        let a = Trace {
            t: &original,
            v: &[0., 1.],
        };
        // A single endpoint ULP at 1 ms moves the interpolated ramp
        // by more than epsilon. Compare the endpoint voltages directly.
        for end in [shifted[1], shifted[1].next_up()] {
            let b = Trace {
                t: &[shifted[0], end],
                ..a
            };
            for (x, y) in [(a, b), (b, a)] {
                check(compare(x, y, limits, Mode::Linear, true), "PASS", 0);
            }
        }
        let flat = Trace { v: &[0., 0.], ..a };
        let longer = Trace {
            t: &[shifted[0], shifted[1] + 1e-12],
            ..flat
        };
        check(
            compare(flat, longer, limits, Mode::Linear, true),
            "ORDER_VIOLATED",
            1,
        );
    }
}
