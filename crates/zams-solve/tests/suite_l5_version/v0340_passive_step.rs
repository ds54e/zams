//! Unit, property and closed-form oracle checks for the v0.34.0 step
//! response kernel. The kernel lives in `zams_solve::passive::step`.

use zams_solve::passive::step::{peak_distortion, Mode, StepKernel};
use zams_solve::Complex64 as C;

/// A first-order RC: `H(s) = 1/(1 + sτ)`. DC gain is `1`, step response is
/// the textbook `1 − exp(−t/τ)`.
fn rc_kernel(tau: f64, delay: f64) -> StepKernel {
    let p = -1.0 / tau;
    let r = 1.0 / tau;
    StepKernel::new(
        vec![Mode::Real {
            pole: p,
            residue: r,
        }],
        0.0,
        delay,
    )
    .unwrap()
}

/// Underdamped second-order system: `H(s) = ω² / (s² + 2ζωs + ω²)`.
fn so_kernel(omega: f64, zeta: f64) -> StepKernel {
    assert!(zeta > 0.0 && zeta < 1.0);
    let alpha = zeta * omega;
    let beta = omega * (1.0 - zeta * zeta).sqrt();
    let pole = C::new(-alpha, beta);
    // Residue A = -j·ω² / (2β).
    let residue = C::new(0.0, -omega * omega / (2.0 * beta));
    StepKernel::new(vec![Mode::ConjugatePair { pole, residue }], 0.0, 0.0).unwrap()
}

fn rel_close(a: f64, b: f64, tol: f64) -> bool {
    let denom = a.abs().max(b.abs()).max(1.0);
    (a - b).abs() / denom <= tol
}

#[test]
fn rc_step_matches_closed_form_at_1t_4t_12t_20t() {
    let tau = 1e-9;
    let k = rc_kernel(tau, 0.0);
    for &m in &[1.0_f64, 4.0, 12.0, 20.0] {
        let t = m * tau;
        let y = k.step(t).unwrap();
        let expect = 1.0 - (-m).exp();
        assert!(rel_close(y, expect, 1e-13), "m={m} y={y} expect={expect}");
    }
}

#[test]
fn rc_dc_gain_is_unity() {
    let k = rc_kernel(2.5e-9, 0.0);
    assert!(rel_close(k.dc_gain(), 1.0, 1e-15));
}

#[test]
fn rc_step_reaches_dc_at_many_tau() {
    let tau = 1e-9;
    let k = rc_kernel(tau, 0.0);
    let y = k.step(100.0 * tau).unwrap();
    assert!(rel_close(y, 1.0, 1e-12));
}

#[test]
fn second_order_matches_textbook() {
    let omega = 2.0_f64 * std::f64::consts::PI * 1e9;
    let zeta = 0.1;
    let alpha = zeta * omega;
    let beta = omega * (1.0 - zeta * zeta).sqrt();
    let k = so_kernel(omega, zeta);
    for &m in &[0.5_f64, 1.0, 2.0, 5.0, 10.0] {
        let t = m / omega;
        let y = k.step(t).unwrap();
        let expect =
            1.0 - (-alpha * t).exp() * ((beta * t).cos() + (alpha / beta) * (beta * t).sin());
        assert!(rel_close(y, expect, 1e-11), "t={t} y={y} expect={expect}");
    }
}

#[test]
fn second_order_dc_is_unity() {
    let k = so_kernel(1e10, 0.3);
    assert!(rel_close(k.dc_gain(), 1.0, 1e-14));
}

#[test]
fn step_is_zero_before_delay() {
    let tau = 1e-9;
    let delay = 3e-9;
    let k = rc_kernel(tau, delay);
    assert_eq!(k.step(0.0).unwrap(), 0.0);
    assert_eq!(k.step(delay - 1e-15).unwrap(), 0.0);
    // Exactly at the delay the response is zero (τ = 0).
    assert_eq!(k.step(delay).unwrap(), 0.0);
    // Just after the delay a strictly positive value appears.
    let y = k.step(delay + tau).unwrap();
    assert!(y > 0.0 && y < 1.0);
}

#[test]
fn delay_shifts_the_response() {
    let tau = 2e-9;
    let delay = 5e-9;
    let d = rc_kernel(tau, delay);
    let z = rc_kernel(tau, 0.0);
    for &m in &[1.0_f64, 4.0, 12.0, 20.0] {
        let y_d = d.step(delay + m * tau).unwrap();
        let y_z = z.step(m * tau).unwrap();
        assert!(rel_close(y_d, y_z, 1e-14));
    }
}

#[test]
fn small_pt_series_matches_direct_at_threshold() {
    // On either side of the series switch the two formulae must agree to
    // within the series truncation bound (far below 1e-13 near |x| = 0.5).
    let tau = 1.0;
    let k = rc_kernel(tau, 0.0);
    // t = 0.49·τ → |pt| = 0.49 (series branch)
    let y_series = k.step(0.49).unwrap();
    // The closed-form reference uses expm1 for the full-precision branch.
    let expect = -(-0.49_f64).exp_m1();
    assert!(rel_close(y_series, expect, 1e-13));
    // Across the threshold the direct branch agrees too.
    let y_direct = k.step(0.51).unwrap();
    let expect = -(-0.51_f64).exp_m1();
    assert!(rel_close(y_direct, expect, 1e-13));
}

#[test]
fn step_evaluate_zero_ulp_determinism() {
    let k = rc_kernel(1e-9, 0.0);
    let grid = vec![1e-9, 4e-9, 12e-9, 20e-9];
    let a = k.evaluate(&grid).unwrap();
    let b = k.evaluate(&grid).unwrap();
    for (x, y) in a.iter().zip(b.iter()) {
        assert_eq!(x.to_bits(), y.to_bits(), "0-ULP mismatch: {x} vs {y}");
    }
}

#[test]
fn step_evaluate_rejects_non_monotone_grid() {
    let k = rc_kernel(1e-9, 0.0);
    assert!(k.evaluate(&[1e-9, 1e-9]).is_err());
    assert!(k.evaluate(&[2e-9, 1e-9]).is_err());
    assert!(k.evaluate(&[1e-9, f64::NAN]).is_err());
}

#[test]
fn constructor_rejects_unstable_real_pole() {
    assert!(StepKernel::new(
        vec![Mode::Real {
            pole: 0.0,
            residue: 1.0
        }],
        0.0,
        0.0
    )
    .is_err());
    assert!(StepKernel::new(
        vec![Mode::Real {
            pole: 1.0,
            residue: 1.0
        }],
        0.0,
        0.0
    )
    .is_err());
}

#[test]
fn constructor_rejects_unstable_pair() {
    let pole = C::new(0.1, 1.0);
    let residue = C::new(1.0, 0.0);
    assert!(StepKernel::new(vec![Mode::ConjugatePair { pole, residue }], 0.0, 0.0).is_err());
    // Negative imaginary part is rejected (pair must be provided once with im > 0).
    let pole = C::new(-0.1, -1.0);
    assert!(StepKernel::new(vec![Mode::ConjugatePair { pole, residue }], 0.0, 0.0).is_err());
}

#[test]
fn constructor_rejects_non_finite_inputs() {
    assert!(StepKernel::new(vec![], f64::NAN, 0.0).is_err());
    assert!(StepKernel::new(vec![], 0.0, f64::INFINITY).is_err());
    assert!(StepKernel::new(vec![], 0.0, -1e-9).is_err());
    let bad = Mode::Real {
        pole: f64::NEG_INFINITY,
        residue: 1.0,
    };
    assert!(StepKernel::new(vec![bad], 0.0, 0.0).is_err());
}

#[test]
fn step_rejects_non_finite_time() {
    let k = rc_kernel(1e-9, 0.0);
    assert!(k.step(f64::NAN).is_err());
    assert!(k.step(f64::INFINITY).is_err());
}

#[test]
fn ramp_preserves_feedthrough_and_modes_for_sub_ulp_rise() {
    let gain = StepKernel::new(vec![], 0.5, 0.0).unwrap();
    assert_eq!(gain.ramp(1.0, 1e-18).unwrap(), 0.5);
    for kernel in [rc_kernel(1.0, 0.25), so_kernel(2.0, 0.4)] {
        let step = kernel.step(1.0).unwrap();
        assert!((kernel.ramp(1.0, 1e-18).unwrap() - step).abs() < 1e-15);
    }
    // A slow pole also needs a stable average when both p*t and p*tr are small.
    let slow = rc_kernel(1e12, 0.0);
    let expected = 0.75e-12 - (7.0 / 24.0) * 1e-24;
    assert!((slow.ramp(1.0, 0.5).unwrap() - expected).abs() < 1e-27);
}

#[test]
fn ramp_matches_step_for_zero_rise() {
    let k = rc_kernel(1e-9, 0.0);
    for &t in &[0.5e-9, 1e-9, 5e-9, 20e-9] {
        let a = k.step(t).unwrap();
        let b = k.ramp(t, 0.0).unwrap();
        assert_eq!(a.to_bits(), b.to_bits());
    }
}

#[test]
fn ramp_of_feedthrough_is_linear_then_flat() {
    // Pure direct feedthrough D = 1, no poles.
    let k = StepKernel::new(vec![], 1.0, 0.0).unwrap();
    let tr = 1e-9;
    // Inside the rise the ramp is exactly (t/tr).
    for &frac in &[0.1_f64, 0.5, 0.9] {
        let t = frac * tr;
        let y = k.ramp(t, tr).unwrap();
        assert!(rel_close(y, frac, 1e-14));
    }
    // Past the rise the ramp is one.
    for &m in &[1.0_f64, 2.0, 10.0] {
        let y = k.ramp(m * tr, tr).unwrap();
        assert!(rel_close(y, 1.0, 1e-14));
    }
}

#[test]
fn ramp_rejects_invalid_parameters() {
    let k = rc_kernel(1e-9, 0.0);
    assert!(k.ramp(1e-9, -1e-9).is_err());
    assert!(k.ramp(1e-9, f64::NAN).is_err());
    assert!(k.ramp(f64::NAN, 1e-9).is_err());
}

#[test]
fn pulse_equals_step_minus_shifted_step() {
    let k = rc_kernel(2e-9, 1e-9);
    let width = 5e-9;
    for &t in &[2e-9, 4e-9, 8e-9, 25e-9] {
        let a = k.pulse(t, width).unwrap();
        let b = k.step(t).unwrap() - k.step(t - width).unwrap();
        assert_eq!(a.to_bits(), b.to_bits());
    }
}

#[test]
fn pulse_rejects_non_positive_width() {
    let k = rc_kernel(1e-9, 0.0);
    assert!(k.pulse(1e-9, 0.0).is_err());
    assert!(k.pulse(1e-9, -1e-9).is_err());
    assert!(k.pulse(1e-9, f64::NAN).is_err());
}

#[test]
fn sbr_samples_equal_pulse_samples() {
    let k = rc_kernel(1e-9, 0.0);
    let ui = 2e-9;
    let sbr = k.sbr(ui, 10).unwrap();
    for (i, s) in sbr.iter().enumerate() {
        let expect = k.pulse(i as f64 * ui, ui).unwrap();
        assert_eq!(s.to_bits(), expect.to_bits());
    }
}

#[test]
fn sbr_rejects_invalid_ui() {
    let k = rc_kernel(1e-9, 0.0);
    assert!(k.sbr(0.0, 4).is_err());
    assert!(k.sbr(-1e-9, 4).is_err());
    assert!(k.sbr(f64::INFINITY, 4).is_err());
}

#[test]
fn peak_distortion_sums_off_cursor_magnitudes() {
    let h = [0.05, -0.02, 1.0, 0.03, -0.01];
    assert!(rel_close(peak_distortion(&h, 2), 0.11, 1e-15));
}

#[test]
fn peak_distortion_returns_zero_without_other_taps() {
    assert_eq!(peak_distortion(&[1.0], 0), 0.0);
    assert_eq!(peak_distortion(&[], 0), 0.0);
}

#[test]
fn step_superposes_linearly_across_modes() {
    // Two independent real poles; step response of the sum equals the sum
    // of individual step responses.
    let a = StepKernel::new(
        vec![Mode::Real {
            pole: -1.0 / 1e-9,
            residue: 1.0 / 1e-9,
        }],
        0.0,
        0.0,
    )
    .unwrap();
    let b = StepKernel::new(
        vec![Mode::Real {
            pole: -1.0 / 3e-9,
            residue: 2.0 / 3e-9,
        }],
        0.5,
        0.0,
    )
    .unwrap();
    let both = StepKernel::new(
        vec![
            Mode::Real {
                pole: -1.0 / 1e-9,
                residue: 1.0 / 1e-9,
            },
            Mode::Real {
                pole: -1.0 / 3e-9,
                residue: 2.0 / 3e-9,
            },
        ],
        0.5,
        0.0,
    )
    .unwrap();
    for &t in &[1e-9, 4e-9, 12e-9, 20e-9] {
        let sum = a.step(t).unwrap() + b.step(t).unwrap();
        let joint = both.step(t).unwrap();
        assert!(rel_close(sum, joint, 1e-14));
    }
}

#[test]
fn passive_model_step_kernel_matches_scattering_dc_and_delay() {
    use zams_solve::passive::{Mode as PoleMode, PassiveModel};
    let p = C::new(-1e9, 0.0);
    let model = PassiveModel::from_modes(
        vec![1e-9, 2e-9],
        vec![0.0, 0.1, 0.1, 0.0],
        vec![PoleMode {
            pole: p,
            residue: vec![
                C::new(0.2, 0.0),
                C::new(0.3, 0.0),
                C::new(0.3, 0.0),
                C::new(0.2, 0.0),
            ],
        }],
    )
    .unwrap();
    let k = model.step_kernel(1, 0).unwrap();
    let delay = 1e-9 + 2e-9;
    assert_eq!(k.delay(), delay);
    let dc = model.scattering(0.0)[2].re;
    assert!(rel_close(k.dc_gain(), dc, 1e-14), "{} vs {dc}", k.dc_gain());
    // Causal before the combined reference-plane delay, feedthrough at it.
    assert_eq!(k.step(delay * 0.5).unwrap(), 0.0);
    assert_eq!(k.step(delay).unwrap(), 0.1);
    assert!(rel_close(k.step(delay + 60e-9).unwrap(), dc, 1e-12));
    assert!(model.step_kernel(2, 0).is_err());
}

#[test]
fn bit_peak_and_tail_bound_ringing_and_delayed_kernels() {
    let ui = 1.0;
    for (kernel, rise) in [
        (rc_kernel(0.7, 0.0), 0.0),
        (rc_kernel(3.0, 5.0), 0.4),
        (so_kernel(4.0, 0.1), 0.0),
        (so_kernel(1.5, 0.3), 0.25),
    ] {
        let (at, peak) = kernel.bit_peak(ui, rise).unwrap();
        assert_eq!(kernel.bit(at, ui, rise).unwrap(), peak);
        for i in 0..100_000 {
            let y = kernel.bit(i as f64 * 1e-3, ui, rise).unwrap();
            assert!(y <= peak + 1e-9, "{y} above {peak}");
        }
        assert!(kernel.bit_tail(at - 1.0, ui, rise).is_infinite() || at > 2.0);
        for start in [8.0, 11.3, 20.0] {
            let sum: f64 = (0..2000)
                .map(|k| kernel.bit(start + k as f64, ui, rise).unwrap().abs())
                .sum();
            let bound = kernel.bit_tail(start, ui, rise);
            assert!(sum <= bound + 1e-12, "{sum} above {bound}");
            assert!(bound < 40.0 * sum + 1e-9, "{bound} is loose for {sum}");
        }
    }
    // The bit response of a one-pole kernel peaks when its falling edge starts.
    let (at, peak) = rc_kernel(0.7, 0.0).bit_peak(ui, 0.0).unwrap();
    assert!((at - 1.0).abs() < 1e-6 && rel_close(peak, 1.0 - (-1.0_f64 / 0.7).exp(), 1e-9));
}

#[test]
fn bit_peak_resolves_fast_ringing_and_ramp_corners() {
    // At 64 samples per UI this oscillation aliases to DC.
    let zeta = 0.02_f64;
    let omega = 64. * std::f64::consts::TAU / (1. - zeta * zeta).sqrt();
    let (_, peak) = so_kernel(omega, zeta).bit_peak(1., 0.).unwrap();
    assert!(rel_close(peak, 1. + (-zeta * omega / 128.).exp(), 1e-10));
    let hp = StepKernel::new(
        vec![Mode::Real {
            pole: -1000.,
            residue: -1000.,
        }],
        1.,
        0.,
    )
    .unwrap();
    let (at, peak) = hp.bit_peak(1., 1e-6).unwrap();
    assert_eq!(at, 1e-6);
    assert!(rel_close(peak, -(-0.001_f64).exp_m1() / 0.001, 1e-12));
}

#[test]
fn bit_peak_samples_fast_real_modes_without_relaxing_the_ringing_budget() {
    // The leading edge is exp(-a*t) - exp(-2*a*t). Both exponentials
    // have decayed before the first positive point on a 64-point grid.
    let a = 1e7;
    let k = StepKernel::new(
        vec![
            Mode::Real {
                pole: -a,
                residue: -a,
            },
            Mode::Real {
                pole: -2. * a,
                residue: 2. * a,
            },
        ],
        0.,
        0.,
    )
    .unwrap();
    let (at, peak) = k.bit_peak(1., 0.).unwrap();
    assert!((at * a - 2_f64.ln()).abs() < 1e-7, "{at}");
    assert!((peak - 0.25).abs() < 1e-12, "{peak}");

    let ringing = so_kernel(2e6, 1e-6);
    let err = ringing.bit_peak(1., 0.).unwrap_err();
    assert!(err.to_string().contains("sample budget"), "{err}");
}

#[test]
fn bit_peak_centers_an_ideal_flat_top() {
    let k = StepKernel::new(vec![], 0.75, 2.).unwrap();
    for rise in [0., 0.125, 0.7, 1.5] {
        let (t, y) = k.bit_peak(1., rise).unwrap();
        assert_eq!(t, 2.5 + 0.5 * rise);
        assert!(rel_close(y, 0.75 / rise.max(1.), 1e-14));
    }
}
