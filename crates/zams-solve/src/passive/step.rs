//! Closed-form step, ramp and pulse response of a pole-residue macromodel.
//!
//! The transfer function
//!   `H(s) = d + Σ_k r_k / (s − p_k)`
//! with `Re p_k < 0` gives the causal step response
//!   `y(t) = d + Σ_k r_k · (exp(p_k t) − 1) / p_k   (t ≥ 0)`.
//! The integral of the step is the Heaviside-weighted ramp kernel
//!   `S(t) = d·t + Σ_k r_k · ((exp(p_k t) − 1)/p_k² − t/p_k)`
//! and the unit-amplitude ramp of rise time `tr` is
//!   `r_tr(t) = (S(t) − S(t − tr))/tr`   (with `S(τ) = 0` for `τ < 0`).
//! Conjugate pairs are stored once and the sum is taken twice-real, so the
//! kernel is exactly real on real time grids. Small `|p·t|` evaluates a
//! power series instead of `(exp(p·t)−1)/p` so the formula keeps bit-level
//! determinism in `1..20T` at zero ULP across repeated runs.

use crate::detmath;
use crate::{error, Complex64 as C, Result};

/// One pole-residue mode of a passive macromodel.
#[derive(Clone, Copy, Debug)]
pub enum Mode {
    /// Real pole with real residue. Requires `pole < 0`.
    Real { pole: f64, residue: f64 },
    /// Complex pole with complex residue. The conjugate pair is implicit,
    /// so provide each pair once. Requires `pole.re < 0` and `pole.im > 0`.
    ConjugatePair { pole: C, residue: C },
}

/// Switch-over point below which the direct formula `(exp(x)−1)/x` loses
/// precision. For `|x| < 0.5` the series below has relative error under
/// `2^-60`, well inside the binary64 round-off of the leading term.
const SERIES_THRESHOLD: f64 = 0.5;

// Most points are far from the switch. Keep the original rounded hypot
// comparison in the region where either formula could be selected.
fn use_series(x: C) -> bool {
    let (a, b) = (x.re.abs(), x.im.abs());
    a <= SERIES_THRESHOLD
        && b <= SERIES_THRESHOLD
        && ((a < 0.25 && b < 0.25) || detmath::hypot(a, b) < SERIES_THRESHOLD)
}

// Specialize the two kernels for a negative real pole. Keep the same
// multiply-then-scale series and the two successive divisions for the mean.
fn real_kernel(pole: f64, t: f64, mean: bool, exponential: Option<f64>) -> f64 {
    let x = pole * t;
    if x.abs() < SERIES_THRESHOLD {
        let (mut term, start) = if mean { (0.5, 3) } else { (1.0, 2) };
        let mut sum = term;
        for k in start..=18 {
            term = term * x * (1.0 / k as f64);
            sum += term;
        }
        sum * t
    } else {
        // exp(-40) is below half the gap from 1 to its predecessor.
        let num = if x < -40. {
            -1.
        } else {
            exponential.unwrap_or_else(|| detmath::exp(x)) - 1.0
        };
        if mean {
            (num / x - 1.0) / pole
        } else {
            num / pole
        }
    }
}

/// Power series for `(exp(x) − 1) / x`.
fn expm1_div_x(x: C) -> C {
    // 1 + x/2 + x^2/6 + x^3/24 + ... + x^{n-1}/n!
    let mut term = C::new(1.0, 0.0);
    let mut sum = term;
    for k in 2..=18 {
        term = cmul(term, x) * (1.0 / k as f64);
        sum += term;
    }
    sum
}

/// Power series for `(exp(x) − 1 − x) / x^2`.
fn expm1mx_div_x2(x: C) -> C {
    // 1/2 + x/6 + x^2/24 + ...  = Σ x^{k-2}/k! for k ≥ 2
    let mut term = C::new(0.5, 0.0);
    let mut sum = term;
    for k in 3..=18 {
        term = cmul(term, x) * (1.0 / k as f64);
        sum += term;
    }
    sum
}

fn cmul(a: C, b: C) -> C {
    C::new(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
}
fn cdiv(a: C, b: C) -> C {
    if b.re.abs() >= b.im.abs() {
        let r = b.im / b.re;
        let d = b.re + b.im * r;
        C::new((a.re + a.im * r) / d, (a.im - a.re * r) / d)
    } else {
        let r = b.re / b.im;
        let d = b.im + b.re * r;
        C::new((a.re * r + a.im) / d, (a.im * r - a.re) / d)
    }
}
fn cexp(x: C) -> C {
    let r = detmath::exp(x.re);
    let (s, c) = detmath::sin_cos(x.im);
    C::new(r * c, r * s)
}

/// `(exp(p·t) − 1)/p` evaluated stably. Returns the complex kernel.
#[inline]
fn step_kernel(pole: C, t: f64, exponential: Option<C>) -> C {
    let x = C::new(pole.re * t, pole.im * t);
    if use_series(x) {
        // (e^x − 1)/p = t · (e^x − 1)/x
        expm1_div_x(x) * t
    } else {
        // (e^x − 1)/p
        // Below exp(-64) < 2^-92, the real numerator rounds to -1.
        // In cdiv the imaginary perturbations then add to ±1 and ±r.
        // For |r| >= 2^-32 even the smaller half-gap is >= 2^-86.
        let num = if exponential.is_none()
            && x.re < -64.
            && x.im.is_finite()
            && pole.re.abs().min(pole.im) >= pole.re.abs().max(pole.im) * detmath::powi(2f64, -32)
        {
            C::new(-1., 0.)
        } else {
            exponential.unwrap_or_else(|| cexp(x)) - C::new(1.0, 0.0)
        };
        cdiv(num, pole)
    }
}

/// Mean step kernel over [0, t]. Normalize before forming t² or dividing by t.
fn mean_step(pole: C, t: f64) -> C {
    let x = pole * t;
    if use_series(x) {
        expm1mx_div_x2(x) * t
    } else {
        let one = C::new(1.0, 0.0);
        cdiv(cdiv(cexp(x) - one, x) - one, pole)
    }
}

/// Closed-form step response of a stable macromodel.
#[derive(Clone, Debug)]
pub struct StepKernel {
    modes: Vec<Mode>,
    feedthrough: f64,
    delay: f64,
    echoes: Option<Echoes>,
}

// Each round trip multiplies the remaining step error by rho². For a
// through path the first step is 1-rho² and the final value is one. For
// a reflection the first step is rho and the final value is zero.
#[derive(Clone, Copy, Debug)]
struct Echoes {
    period: f64,
    ratio: f64,
    dc: f64,
}

impl Echoes {
    fn decay(self, t: f64) -> f64 {
        detmath::pow(self.ratio, (t / self.period).floor())
    }

    // Average the geometric staircase over the ramp window. Sum whole
    // round trips analytically between its two partial end intervals.
    fn mean_decay(self, end: f64, duration: f64) -> f64 {
        let cycles = end / self.period;
        if !cycles.is_finite() {
            return 0.;
        }
        let last = cycles.floor();
        let right = (cycles.fract() * self.period).min(duration);
        let rest = (duration - right) / self.period;
        let whole = rest.floor().min(last);
        let left = (duration - right - whole * self.period).max(0.);
        let sum = (1. - detmath::pow(self.ratio, whole)) / (1. - self.ratio);
        detmath::pow(self.ratio, (last - whole - 1.).max(0.)) * (left / duration)
            + detmath::pow(self.ratio, last - whole) * (sum * self.period / duration)
            + detmath::pow(self.ratio, last) * (right / duration)
    }
}

/// Minimum allowed decay rate `−Re(pole)`. Poles closer to the imaginary axis
/// inflate the condition number of the direct evaluation past binary64.
const MIN_DECAY: f64 = 1e-18;

fn checked_sample(y: f64) -> Result<f64> {
    if y.is_finite() {
        Ok(y)
    } else {
        Err(error("step kernel: non-finite response"))
    }
}

impl StepKernel {
    /// Build the kernel. `delay` is the causal reference-plane delay added
    /// before evaluation. All poles must be finite with `Re p < 0`.
    pub fn new(modes: Vec<Mode>, feedthrough: f64, delay: f64) -> Result<Self> {
        if !feedthrough.is_finite() {
            return Err(error("step kernel: non-finite feedthrough"));
        }
        if !delay.is_finite() || delay < 0.0 {
            return Err(error("step kernel: delay must be non-negative and finite"));
        }
        for mode in &modes {
            match mode {
                Mode::Real { pole, residue } => {
                    if !pole.is_finite() || !residue.is_finite() {
                        return Err(error("step kernel: non-finite real mode"));
                    }
                    if *pole > -MIN_DECAY {
                        return Err(error("step kernel: real pole is not strictly stable"));
                    }
                }
                Mode::ConjugatePair { pole, residue } => {
                    if !pole.is_finite() || !residue.is_finite() {
                        return Err(error("step kernel: non-finite conjugate pair"));
                    }
                    if pole.re > -MIN_DECAY {
                        return Err(error("step kernel: pair pole is not strictly stable"));
                    }
                    if pole.im <= 0.0 {
                        return Err(error("step kernel: pair pole must have positive im"));
                    }
                }
            }
        }
        Ok(Self {
            modes,
            feedthrough,
            delay,
            echoes: None,
        })
    }

    /// DC gain `H(0) = d − Σ r/p`, counting conjugate pairs twice.
    pub fn dc_gain(&self) -> f64 {
        if let Some(echoes) = self.echoes {
            return echoes.dc;
        }
        let mut dc = self.feedthrough;
        for mode in &self.modes {
            match *mode {
                Mode::Real { pole, residue } => dc -= residue / pole,
                Mode::ConjugatePair { pole, residue } => {
                    // 2 · Re(r / p)
                    let q = cdiv(residue, pole);
                    dc -= 2.0 * q.re;
                }
            }
        }
        dc
    }

    /// Causal reference-plane delay in seconds.
    pub fn delay(&self) -> f64 {
        self.delay
    }

    /// Step response at absolute time `t`. Zero for `t < delay`.
    pub fn step(&self, t: f64) -> Result<f64> {
        if !t.is_finite() {
            return Err(error("step kernel: non-finite evaluation time"));
        }
        let tau = t - self.delay;
        if tau < 0.0 {
            return Ok(0.0);
        }
        if let Some(echoes) = self.echoes {
            return Ok(echoes.dc + (self.feedthrough - echoes.dc) * echoes.decay(tau));
        }
        let mut y = self.feedthrough;
        for mode in &self.modes {
            match *mode {
                Mode::Real { pole, residue } => {
                    y += residue * real_kernel(pole, tau, false, None);
                }
                Mode::ConjugatePair { pole, residue } => {
                    let k = step_kernel(pole, tau, None);
                    let term = cmul(residue, k);
                    y += 2.0 * term.re;
                }
            }
        }
        checked_sample(y)
    }

    /// Finite-rise ramp response. `tr >= 0` is the linear-ramp duration.
    pub fn ramp(&self, t: f64, tr: f64) -> Result<f64> {
        if !t.is_finite() || !tr.is_finite() || tr < 0.0 {
            return Err(error("step kernel: invalid ramp parameters"));
        }
        if tr == 0.0 {
            return self.step(t);
        }
        let tau = t - self.delay;
        if tau <= 0.0 {
            return Ok(0.0);
        }
        let duration = tau.min(tr);
        let fraction = duration / tr;
        let age = tau - duration;
        if let Some(echoes) = self.echoes {
            let mean = echoes.mean_decay(tau, duration);
            return checked_sample(fraction * (echoes.dc + (self.feedthrough - echoes.dc) * mean));
        }
        // Average the step over [age, tau] using K(age + u) =
        // K(age) + exp(p·age) K(u). This keeps the rise interval even
        // when subtracting tr from tau rounds back to tau.
        let average = |pole: C| {
            let mean = mean_step(pole, duration);
            if age == 0.0 {
                mean
            } else {
                let exp = cexp(pole * age);
                step_kernel(pole, age, Some(exp)) + cmul(exp, mean)
            }
        };
        let mut y = self.feedthrough;
        for mode in &self.modes {
            match *mode {
                Mode::Real { pole, residue } => {
                    let mean = real_kernel(pole, duration, true, None);
                    let value = if age == 0.0 {
                        mean
                    } else {
                        let exp = detmath::exp(pole * age);
                        real_kernel(pole, age, false, Some(exp)) + exp * mean
                    };
                    y += residue * value;
                }
                Mode::ConjugatePair { pole, residue } => {
                    y += 2.0 * cmul(residue, average(pole)).re;
                }
            }
        }
        checked_sample(y * fraction)
    }

    /// Pulse response: unit step at `delay` minus unit step at `delay + width`.
    pub fn pulse(&self, t: f64, width: f64) -> Result<f64> {
        if !width.is_finite() || width <= 0.0 {
            return Err(error(
                "step kernel: pulse width must be positive and finite",
            ));
        }
        let a = self.step(t)?;
        let b = self.step(t - width)?;
        checked_sample(a - b)
    }

    /// Response to one isolated bit: [`Self::ramp`] of `rise`, minus the same
    /// edge one `ui` later. A zero `rise` gives [`Self::pulse`].
    pub fn bit(&self, t: f64, ui: f64, rise: f64) -> Result<f64> {
        if !ui.is_finite() || ui <= 0.0 {
            return Err(error("step kernel: ui must be positive and finite"));
        }
        let y = self.ramp(t, rise)? - self.ramp(t - ui, rise)?;
        if !y.is_finite() {
            return Err(error("step kernel: non-finite bit response"));
        }
        Ok(y)
    }

    /// Bound on `|bit|` at every time from `t`, or with `sum` on the total
    /// `Σ_{k≥0} |bit(t + k·ui)|`. Infinite until both edges have settled.
    fn bit_envelope(&self, t: f64, ui: f64, rise: f64, sum: bool) -> f64 {
        let age = t - self.delay - ui - rise;
        if age.is_nan() || age < 0.0 {
            return f64::INFINITY;
        }
        if let Some(echoes) = self.echoes {
            let bound = (self.feedthrough - echoes.dc).abs() * echoes.decay(age);
            // Each round-trip interval contains at most ceil(period/ui) samples.
            return if sum {
                bound * (echoes.period / ui).ceil() / (1. - echoes.ratio)
            } else {
                bound
            };
        }
        // Past both edges a mode contributes r·K(ui)·exp(p·τ), averaged over
        // a rise interval that starts no earlier than `age`.
        let bound = |pole: C, residue: C, copies: f64| {
            let k = step_kernel(pole, ui, None);
            let first = copies
                * detmath::hypot(residue.re, residue.im)
                * detmath::hypot(k.re, k.im)
                * detmath::exp(pole.re * age);
            if sum && first > 0.0 {
                first / -detmath::expm1(pole.re * ui)
            } else {
                first
            }
        };
        self.modes
            .iter()
            .map(|mode| match *mode {
                Mode::Real { pole, residue } => bound(C::new(pole, 0.0), C::new(residue, 0.0), 1.0),
                Mode::ConjugatePair { pole, residue } => bound(pole, residue, 2.0),
            })
            .sum()
    }

    /// Upper bound on `Σ_{k≥0} |bit(t + k·ui)|` from the pole envelopes.
    pub fn bit_tail(&self, t: f64, ui: f64, rise: f64) -> f64 {
        if !ui.is_finite() || ui <= 0.0 || !rise.is_finite() || rise < 0.0 {
            return f64::INFINITY;
        }
        self.bit_envelope(t, ui, rise, true)
    }

    /// Time and value of the largest [`Self::bit`] response. A flat top is
    /// sampled at its center. A response that is never positive returns zero.
    pub fn bit_peak(&self, ui: f64, rise: f64) -> Result<(f64, f64)> {
        const MAX_STEPS: usize = 64 << 14;
        if !ui.is_finite() || ui <= 0.0 || !rise.is_finite() || rise < 0.0 {
            return Err(error("step kernel: invalid bit parameters"));
        }
        // An ideal through path has a flat top between the two corners.
        if self.modes.is_empty() && self.echoes.is_none() {
            if self.feedthrough <= 0. {
                // Match the first grid point (delay + 0), including signed zero.
                return Ok((self.delay + 0., 0.));
            }
            let t = self.delay + 0.5 * ui + 0.5 * rise;
            return Ok((t, self.bit(t, ui, rise)?));
        }
        // A port capacitance can give the passivity correction a very fast
        // real pole. Its exponential is local to each ramp corner. Sample
        // those transients separately when that costs less than even one
        // UI on the uniform grid. Use the same eight points per time constant
        // through the cutoff in real_kernel. Keep oscillatory poles on the
        // full grid so fast ringing cannot alias away.
        const LOCAL_STEPS: usize = 8 * 40;
        const CORNER_SAMPLES: usize = 4 * (LOCAL_STEPS + 1);
        let mut local = Vec::new();
        let fastest = self
            .modes
            .iter()
            .map(|mode| match mode {
                Mode::Real { pole, .. } if 8. * (-pole * ui) > CORNER_SAMPLES as f64 => {
                    local.push(-0.125 / pole);
                    0.
                }
                Mode::Real { pole, .. } => -pole,
                Mode::ConjugatePair { pole, .. } => pole.abs(),
            })
            .fold(0., f64::max);
        let steps = (8. * (fastest * ui)).ceil().max(64.) as usize;
        let budget = MAX_STEPS.saturating_sub(local.len().saturating_mul(CORNER_SAMPLES));
        if steps >= budget || self.delay + ui <= self.delay {
            return Err(error(
                "step kernel: cannot resolve bit response within sample budget",
            ));
        }
        let at = |i: f64| self.delay + i / steps as f64 * ui;
        let (mut first, mut last, mut best) = (0, 0, 0.0_f64);
        let mut settled = false;
        for i in 0..budget {
            let t = at(i as f64);
            if i % steps == 0 && self.bit_envelope(t, ui, rise, false) <= best.max(1e-12) {
                settled = true;
                break;
            }
            let y = self.bit(t, ui, rise)?;
            if y > best * (1.0 + 1e-12) {
                (first, last, best) = (i, i, y);
            } else if last + 1 == i && y >= best * (1.0 - 1e-12) {
                last = i;
            }
        }
        if !settled {
            return Err(error(
                "step kernel: no bit response peak within sample budget",
            ));
        }
        // The falling discontinuity and ramp corners can be sharper than
        // the grid. In particular a fast high-pass peaks right at rise.
        let mut center = at(first as f64);
        for t in [
            self.delay + rise,
            (self.delay + ui).next_down(),
            self.delay + ui + rise,
        ] {
            let y = self.bit(t, ui, rise)?;
            if y > best * (1. + 1e-12) {
                center = t;
                best = y;
                last = first;
            }
        }
        let mut stride = ui / steps as f64;
        for dt in local {
            for corner in [0., rise, ui, ui + rise] {
                for i in 0..=LOCAL_STEPS {
                    let t = self.delay + corner + i as f64 * dt;
                    let y = self.bit(t, ui, rise)?;
                    if y > best * (1. + 1e-12) {
                        (center, best, stride) = (t, y, dt);
                        last = first;
                    }
                }
            }
        }
        if first != last && best > 0. {
            let t = at((first + last) as f64 / 2.0);
            let y = self.bit(t, ui, rise)?;
            if y >= best * (1. - 1e-12) {
                return Ok((t, y));
            }
        }
        // Golden-section refinement between the neighboring grid points.
        let golden = (detmath::sqrt(5.0_f64) - 1.0) / 2.0;
        let (mut lo, mut hi) = (center - stride, center + stride);
        let mut peak = (center, best);
        for _ in 0..40 {
            let (a, b) = (hi - golden * (hi - lo), lo + golden * (hi - lo));
            let (ya, yb) = (self.bit(a, ui, rise)?, self.bit(b, ui, rise)?);
            for (t, y) in [(a, ya), (b, yb)] {
                if y > peak.1 {
                    peak = (t, y);
                }
            }
            if ya > yb {
                hi = b;
            } else {
                lo = a;
            }
        }
        Ok(peak)
    }

    /// Evaluate the step response on a strictly increasing finite time grid.
    pub fn evaluate(&self, times: &[f64]) -> Result<Vec<f64>> {
        let mut out = Vec::with_capacity(times.len());
        let mut last = f64::NEG_INFINITY;
        for &t in times {
            if !t.is_finite() || t <= last {
                return Err(error("step kernel: times must be strictly increasing"));
            }
            last = t;
            out.push(self.step(t)?);
        }
        Ok(out)
    }

    /// Single-bit response on a uniform `ui`-spaced grid starting at `0`.
    /// Samples count `n` entries, each the pulse response at `k·ui`.
    pub fn sbr(&self, ui: f64, n: usize) -> Result<Vec<f64>> {
        if !ui.is_finite() || ui <= 0.0 {
            return Err(error("step kernel: ui must be positive and finite"));
        }
        if !(n.saturating_sub(1) as f64 * ui).is_finite() {
            return Err(error("step kernel: non-finite evaluation time"));
        }
        let mut out = Vec::new();
        out.try_reserve_exact(n)
            .map_err(|_| error("step kernel: sample count too large"))?;
        let mut previous = (-ui, 0.);
        for k in 0..n {
            let t = k as f64 * ui;
            let y = self.step(t)?;
            // Subtracting ui need not recover the preceding grid point.
            let shifted = if t - ui == previous.0 {
                previous.1
            } else {
                self.step(t - ui)?
            };
            out.push(checked_sample(y - shifted)?);
            previous = (t, y);
        }
        Ok(out)
    }
}

/// Peak distortion for a PAM-k / NRZ pulse response (two-sided tap sum).
/// `cursor` is the main-cursor index. Returns the worst-case eye height
/// closure amplitude `Σ_{k ≠ cursor} |h_k|`. The eye height is
/// `h_cursor − 2·peak_distortion(..)` for NRZ at reference amplitude ±1.
pub fn peak_distortion(h: &[f64], cursor: usize) -> f64 {
    let mut sum = 0.0;
    for (k, v) in h.iter().enumerate() {
        if k != cursor {
            sum += v.abs();
        }
    }
    sum
}

impl super::PassiveModel {
    /// Step kernel of scattering entry `S[output, input]` (zero-based) of a
    /// rational realization or a fitted lossless line. For rational models
    /// the reference-plane delays of both ports become the kernel delay.
    pub fn step_kernel(&self, output: usize, input: usize) -> Result<StepKernel> {
        let n = self.ports();
        if output >= n || input >= n {
            return Err(error(
                "step kernel: scattering entry outside the port range",
            ));
        }
        if let Some(line) = self.through {
            if self.rlgc.is_none() && self.modes.is_empty() && self.direct == [0., 1., 1., 0.] {
                let ratio = line.mismatch * line.mismatch;
                let through = output != input;
                return Ok(StepKernel {
                    modes: vec![],
                    feedthrough: if through { 1. - ratio } else { line.mismatch },
                    delay: if through { line.td } else { 0. },
                    echoes: Some(Echoes {
                        period: 2. * line.td,
                        ratio,
                        dc: f64::from(through),
                    }),
                });
            }
        }
        if self.through.is_some() || self.rlgc.is_some() {
            return Err(error(
                "step kernel: model has no finite pole-residue realization",
            ));
        }
        let k = output * n + input;
        // PassiveModel stores residues divided by -Re(p).
        let modes = self
            .modes
            .iter()
            .map(|m| {
                let r = m.residue[k] * (-m.pole.re);
                if m.pole.im == 0. {
                    Mode::Real {
                        pole: m.pole.re,
                        residue: r.re,
                    }
                } else {
                    Mode::ConjugatePair {
                        pole: m.pole,
                        residue: r,
                    }
                }
            })
            .collect();
        StepKernel::new(
            modes,
            self.direct[k],
            self.delays[output] + self.delays[input],
        )
    }
}
