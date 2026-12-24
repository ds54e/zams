//! Allan deviation for one-sided fractional frequency densities.
use super::{integrated_jitter, PhaseDiffusion, Result, Write, PI, TAU};
use zams_solve::HbFrequencyNoise;

// 16-point Gauss-Legendre on one panel.
fn panel(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let mid = (lo + hi) / 2.;
    let h = (hi - lo) / 2.;
    h * [
        (0.09501250983763744, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.4580167776572274, 0.16915651939500254),
        (0.6178762444026438, 0.14959598881657673),
        (0.755404408355003, 0.12462897125553387),
        (0.8656312023878318, 0.09515851168249278),
        (0.9445750230732326, 0.062253523938647894),
        (0.9894009349916499, 0.027152459411754096),
    ]
    .iter()
    .map(|(x, w)| w * (f(mid - h * x) + f(mid + h * x)))
    .sum::<f64>()
}

// Integral of sin^4(x)/x^(a+2). The substitution x=t^8 removes
// the weak endpoint singularity. At R an integer multiple of pi,
// integrate the two cosine tails by parts in pairs.
fn integral(a: f64) -> f64 {
    let p = a + 2.;
    let mut sum = 0.;
    for i in 0..8 {
        sum += panel(i as f64 / 8., (i + 1) as f64 / 8., |t| {
            let x = t.powi(8);
            8. * t.powf(8. * (3. - a) - 1.) * (x.sin() / x).powi(4)
        });
    }
    let end = 128. * PI;
    for i in 0..256 {
        let lo = (i as f64 * PI / 2.).max(1.);
        sum += panel(lo, (i + 1) as f64 * PI / 2., |x| {
            x.sin().powi(4) / x.powf(p)
        });
    }
    let tail = |b: f64| {
        let t = (b * end).powi(-2);
        p * t * (1. - (p + 1.) * (p + 2.) * t * (1. - (p + 3.) * (p + 4.) * t))
    };
    sum + end.powf(1. - p) * (3. / (p - 1.) - 4. * tail(2.) + tail(4.)) / 8.
}

pub(super) fn deviation(model: &HbFrequencyNoise, f0: f64, tau: f64) -> Result<f64> {
    if !(tau.is_finite() && tau * f0 >= 10.) {
        return Err("--allan requires tau*f0 >= 10".into());
    }
    let mut variance = (model.h0 * 0.5) / tau;
    for &(a, h) in &model.laws {
        let factor = if a == 1. {
            std::f64::consts::LN_2
        } else {
            (PI * tau).powf(a - 1.) * integral(a)
        };
        variance += 2. * h * factor;
    }
    let sigma = variance.sqrt();
    if !sigma.is_finite() {
        return Err("non-finite Allan deviation".into());
    }
    Ok(sigma)
}

pub(super) fn jitter(
    model: &HbFrequencyNoise,
    f0: f64,
    lo: f64,
    hi: f64,
    diagnostics: &mut impl Write,
) -> Result<f64> {
    if lo <= 0. {
        return Err("flicker --jitter-band requires LO > 0".into());
    }
    let white = integrated_jitter(
        &PhaseDiffusion {
            c: model.h0 / 2.,
            f0_hz: f0,
        },
        lo,
        hi,
        diagnostics,
    )?;
    let mut colored = 0.;
    for &(a, h) in &model.laws {
        let p = 1. + a;
        let span = -(-p * ((hi - lo) / lo).ln_1p()).exp_m1();
        colored += f0 * f0 * h * lo.powf(-p) * span / p;
    }
    if !colored.is_finite() || colored > 0.1 {
        return Err("flicker jitter exceeds 0.1 rad^2".into());
    }
    Ok(white.hypot(colored.sqrt() / (TAU * f0)))
}

#[test]
fn allan_quadrature_matches_white_and_flicker_limits() {
    // At noninteger a the integral is
    // pi*(2^(a-1)-4^(a-1))/(Gamma(a+2)*cos(pi*a/2)).
    for (a, reference) in [
        (0., PI / 4.),
        (0.5, 0.6921862847866876),
        (1., std::f64::consts::LN_2),
        (1.5, 0.7831193853071835),
    ] {
        assert!((integral(a) / reference - 1.).abs() < 1e-10);
    }
}
