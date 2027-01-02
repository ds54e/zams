//! Diagnostics on accepted samples. No solver tolerances or pass/fail policy.

#[derive(Debug, Default, PartialEq)]
pub(super) struct CurrentError {
    pub l1_c: f64,
    pub peak_c: f64,
    pub net_c: f64,
}

// Keep the low part when a small residual sits between opposite charge pulses.
#[derive(Default)]
struct Sum {
    high: f64,
    low: f64,
}

impl Sum {
    fn add(&mut self, x: f64) -> f64 {
        let y = self.high + x;
        self.low += if self.high.abs() >= x.abs() {
            (self.high - y) + x
        } else {
            (x - y) + self.high
        };
        self.high = y;
        y + self.low
    }
}

/// Integrate PWL current traces (seconds, amperes) spanning the same [0, T].
/// Merge the knots in order without resampling either trace onto a fixed grid.
pub(super) fn current_error(mut a: &[(f64, f64)], mut b: &[(f64, f64)]) -> CurrentError {
    for trace in [a, b] {
        assert!(trace.len() >= 2 && trace[0].0 == 0.);
        assert!(trace.iter().all(|(t, i)| t.is_finite() && i.is_finite()));
        assert!(trace.windows(2).all(|w| w[0].0 < w[1].0));
    }
    assert_eq!(a.last().unwrap().0, b.last().unwrap().0);

    fn sample(trace: &mut &[(f64, f64)], t: f64) -> f64 {
        let (t0, i0) = trace[0];
        let (t1, i1) = trace[1];
        if t == t1 {
            *trace = &trace[1..];
            i1
        } else {
            i0 + (i1 - i0) * ((t - t0) / (t1 - t0))
        }
    }

    let mut error = CurrentError::default();
    let mut signed = Sum::default();
    let mut absolute = Sum::default();
    let mut accumulate = |q: f64| {
        error.l1_c = absolute.add(q.abs());
        error.net_c = signed.add(q).abs();
        error.peak_c = error.peak_c.max(error.net_c);
    };
    let mut t = 0.;
    let mut left = a[0].1 - b[0].1;
    while a.len() > 1 {
        let next = a[1].0.min(b[1].0);
        let right = sample(&mut a, next) - sample(&mut b, next);
        let dt = next - t;
        // An interior zero of ΔI is both a kink of |ΔI| and a stationary
        // point of cumulative charge. Visit it before adding the second lobe.
        if (left < 0. && right > 0.) || (right < 0. && left > 0.) {
            let span = left.abs() + right.abs();
            assert!(span.is_finite());
            accumulate(0.5 * dt * left * (left.abs() / span));
            accumulate(0.5 * dt * right * (right.abs() / span));
        } else {
            accumulate(dt * left.midpoint(right));
        }
        t = next;
        left = right;
    }
    assert!(error.l1_c.is_finite() && error.net_c.is_finite());
    error
}

/// Peak-to-peak spread as a percentage of the mean period. Supply at least
/// three consecutive edges of the same polarity, excluding startup.
pub(super) fn period_spread_pct(edges: &[f64]) -> f64 {
    assert!(edges.len() >= 3);
    let mut shortest = f64::INFINITY;
    let mut longest: f64 = 0.;
    for pair in edges.windows(2) {
        let period = pair[1] - pair[0];
        assert!(period.is_finite() && period > 0.);
        shortest = shortest.min(period);
        longest = longest.max(period);
    }
    let mean = (edges[edges.len() - 1] - edges[0]) / (edges.len() - 1) as f64;
    100. * (longest - shortest) / mean
}

#[test]
fn biphasic_error_peaks_between_samples_despite_zero_net_charge() {
    let a = [(0., 2.), (2., -2.)];
    let b = [(0., 0.), (2., 0.)];
    let error = current_error(&a, &b);
    assert_eq!(error.net_c, 0.);
    assert_eq!(error.l1_c, 2.);
    assert_eq!(error.peak_c, 1.);
    assert_eq!(current_error(&b, &a), error);
}

#[test]
fn interleaved_knots_preserve_both_pulses_and_the_signed_residual() {
    let a = [(0., 0.), (1., 2.), (2., 0.), (4., 0.)];
    let b = [(0., 0.), (2., 0.), (3., 3.), (4., 0.)];
    let error = current_error(&a, &b);
    assert_eq!(error.l1_c, 5.);
    assert_eq!(error.peak_c, 2.);
    assert_eq!(error.net_c, 1.);
    assert_eq!(current_error(&a, &a), CurrentError::default());
}

#[test]
fn unequal_meshes_interpolate_slopes_and_split_off_center_zeros() {
    // ΔI = 2 - t. The extra knot at t=1 belongs only to the second trace.
    let a = [(0., 2.), (3., 5.)];
    let b = [(0., 0.), (1., 2.), (3., 6.)];
    let error = current_error(&a, &b);
    assert_eq!(error.l1_c, 2.5);
    assert_eq!(error.peak_c, 2.);
    assert_eq!(error.net_c, 1.5);
    assert_eq!(current_error(&b, &a), error);
}

#[test]
fn net_charge_retains_a_small_pulse_between_cancelling_lobes() {
    let large = 2_f64.powi(55);
    let a = [
        (0., 0.),
        (1., large),
        (2., 0.),
        (3., 1.),
        (4., 0.),
        (5., -large),
        (6., 0.),
    ];
    let b = [(0., 0.), (6., 0.)];
    assert_eq!(current_error(&a, &b).net_c, 1.);
}

#[test]
fn spread_uses_all_consecutive_periods() {
    assert_eq!(period_spread_pct(&[1., 5., 10., 13.]), 50.);
    assert_eq!(period_spread_pct(&[1., 5., 9.]), 0.);
}
