//! Random-access Joe–Kuo Sobol nets and randomized Gaussian yield analysis.
//!
//! Coordinate indices start at zero. Point zero is the origin of the raw
//! sequence. Every randomized replicate scrambles the entire net, including
//! that point. Only independent randomizations supply error information.
//! A solve failure aborts the experiment, since dropping or replacing a
//! parameter draw can change both the target distribution and net balance.

use crate::{detmath, error, noise::mix, BranchPool, Result};

/// Number of available Sobol coordinates.
pub const MAX_DIM: usize = 64;
const BITS: usize = 53;
const SCALE: u64 = 1 << BITS;

// S. Joe and F. Y. Kuo, SIAM J. Sci. Comput. 30 (2008), 2635–2654.
// https://web.maths.unsw.edu.au/~fkuo/sobol/new-joe-kuo-6.21201
// Rows d = 2..64, each (a, m). The degree s is the length of m.
// The following notice applies to the direction data.
//
// Copyright (c) 2008, Frances Y. Kuo and Stephen Joe
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//
//     * Redistributions in binary form must reproduce the above copyright
//       notice, this list of conditions and the following disclaimer in the
//       documentation and/or other materials provided with the distribution.
//
//     * Neither the names of the copyright holders nor the names of the
//       University of New South Wales and the University of Waikato
//       and its contributors may be used to endorse or promote products derived
//       from this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS ``AS IS'' AND ANY
// EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
// WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
// DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE FOR ANY
// DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
// (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
// LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
// ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
// SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
const JOE_KUO: [(u16, &[u16]); MAX_DIM - 1] = [
    (0, &[1]),
    (1, &[1, 3]),
    (1, &[1, 3, 1]),
    (2, &[1, 1, 1]),
    (1, &[1, 1, 3, 3]),
    (4, &[1, 3, 5, 13]),
    (2, &[1, 1, 5, 5, 17]),
    (4, &[1, 1, 5, 5, 5]),
    (7, &[1, 1, 7, 11, 19]),
    (11, &[1, 1, 5, 1, 1]),
    (13, &[1, 1, 1, 3, 11]),
    (14, &[1, 3, 5, 5, 31]),
    (1, &[1, 3, 3, 9, 7, 49]),
    (13, &[1, 1, 1, 15, 21, 21]),
    (16, &[1, 3, 1, 13, 27, 49]),
    (19, &[1, 1, 1, 15, 7, 5]),
    (22, &[1, 3, 1, 15, 13, 25]),
    (25, &[1, 1, 5, 5, 19, 61]),
    (1, &[1, 3, 7, 11, 23, 15, 103]),
    (4, &[1, 3, 7, 13, 13, 15, 69]),
    (7, &[1, 1, 3, 13, 7, 35, 63]),
    (8, &[1, 3, 5, 9, 1, 25, 53]),
    (14, &[1, 3, 1, 13, 9, 35, 107]),
    (19, &[1, 3, 1, 5, 27, 61, 31]),
    (21, &[1, 1, 5, 11, 19, 41, 61]),
    (28, &[1, 3, 5, 3, 3, 13, 69]),
    (31, &[1, 1, 7, 13, 1, 19, 1]),
    (32, &[1, 3, 7, 5, 13, 19, 59]),
    (37, &[1, 1, 3, 9, 25, 29, 41]),
    (41, &[1, 3, 5, 13, 23, 1, 55]),
    (42, &[1, 3, 7, 3, 13, 59, 17]),
    (50, &[1, 3, 1, 3, 5, 53, 69]),
    (55, &[1, 1, 5, 5, 23, 33, 13]),
    (56, &[1, 1, 7, 7, 1, 61, 123]),
    (59, &[1, 1, 7, 9, 13, 61, 49]),
    (62, &[1, 3, 3, 5, 3, 55, 33]),
    (14, &[1, 3, 1, 15, 31, 13, 49, 245]),
    (21, &[1, 3, 5, 15, 31, 59, 63, 97]),
    (22, &[1, 3, 1, 11, 11, 11, 77, 249]),
    (38, &[1, 3, 1, 11, 27, 43, 71, 9]),
    (47, &[1, 1, 7, 15, 21, 11, 81, 45]),
    (49, &[1, 3, 7, 3, 25, 31, 65, 79]),
    (50, &[1, 3, 1, 1, 19, 11, 3, 205]),
    (52, &[1, 1, 5, 9, 19, 21, 29, 157]),
    (56, &[1, 3, 7, 11, 1, 33, 89, 185]),
    (67, &[1, 3, 3, 3, 15, 9, 79, 71]),
    (70, &[1, 3, 7, 11, 15, 39, 119, 27]),
    (84, &[1, 1, 3, 1, 11, 31, 97, 225]),
    (97, &[1, 1, 1, 3, 23, 43, 57, 177]),
    (103, &[1, 3, 7, 7, 17, 17, 37, 71]),
    (115, &[1, 3, 1, 5, 27, 63, 123, 213]),
    (122, &[1, 1, 3, 5, 11, 43, 53, 133]),
    (8, &[1, 3, 5, 5, 29, 17, 47, 173, 479]),
    (13, &[1, 3, 3, 11, 3, 1, 109, 9, 69]),
    (16, &[1, 1, 1, 5, 17, 39, 23, 5, 343]),
    (22, &[1, 3, 1, 5, 25, 15, 31, 103, 499]),
    (25, &[1, 1, 1, 11, 11, 17, 63, 105, 183]),
    (44, &[1, 1, 5, 11, 9, 29, 97, 231, 363]),
    (47, &[1, 1, 5, 15, 19, 45, 41, 7, 383]),
    (52, &[1, 3, 7, 7, 31, 19, 83, 137, 221]),
    (55, &[1, 1, 1, 3, 23, 15, 111, 223, 83]),
    (59, &[1, 1, 5, 13, 31, 15, 55, 25, 161]),
    (62, &[1, 1, 3, 13, 25, 47, 39, 87, 257]),
];

// Binary fractions with a common denominator of 2^53. The recurrence
// uses the interior coefficients of x^s + a_1 x^(s-1) + ... + 1, MSB first.
static DIRECTIONS: [[u64; BITS]; MAX_DIM] = {
    let mut table = [[0; BITS]; MAX_DIM];
    let mut j = 0;
    while j < BITS {
        table[0][j] = SCALE >> (j + 1);
        j += 1;
    }
    let mut d = 1;
    while d < MAX_DIM {
        let (a, m) = JOE_KUO[d - 1];
        let s = m.len();
        let v = &mut table[d];
        j = 0;
        while j < s {
            v[j] = (m[j] as u64) << (BITS - 1 - j);
            j += 1;
        }
        while j < BITS {
            let mut next = v[j - s] ^ (v[j - s] >> s);
            let mut k = 1;
            while k < s {
                if a & (1 << (s - 1 - k)) != 0 {
                    next ^= v[j - k];
                }
                k += 1;
            }
            v[j] = next;
            j += 1;
        }
        d += 1;
    }
    table
};

/// Numerator over 2^53 of a raw Gray-code Sobol coordinate.
/// The index must be below 2^53 and the coordinate below [MAX_DIM].
pub fn sobol_bits(index: u64, dim: usize) -> Result<u64> {
    if index >= SCALE || dim >= MAX_DIM {
        return Err(error("Sobol index or coordinate out of range"));
    }
    let mut gray = index ^ (index >> 1);
    let mut bits = 0;
    while gray != 0 {
        bits ^= DIRECTIONS[dim][gray.trailing_zeros() as usize];
        gray &= gray - 1;
    }
    Ok(bits)
}

/// Exact 32-bit projection for the first 2^32 points.
pub fn sobol_bits32(index: u32, dim: usize) -> Result<u32> {
    Ok((sobol_bits(index.into(), dim)? >> (BITS - 32)) as u32)
}

/// Owen nested uniform scrambling of a 53-bit numerator, with binary
/// permutations supplied by a counter hash. Each tree node has a leading
/// one followed by the *original* prefix. Siblings therefore consult the
/// same swap bit, independent of all later digits and of point order.
/// The work is fixed at 53 hashes regardless of the sample index.
pub fn nested_uniform_scramble(x_bits: u64, seed: u64, dim: usize) -> Result<u64> {
    if x_bits >= SCALE || dim >= MAX_DIM {
        return Err(error("invalid Owen scramble coordinate"));
    }
    let key = mix(seed ^ mix(0x9e37_79b9_7f4a_7c15 + dim as u64));
    let mut node = 1;
    let mut y = 0;
    for shift in (0..BITS).rev() {
        let digit = (x_bits >> shift) & 1;
        let swap = mix(key ^ node) >> 63;
        y = (y << 1) | (digit ^ swap);
        node = (node << 1) | digit;
    }
    Ok(y)
}

/// Random access to an independently keyed replicate, as a numerator over 2^53.
pub fn scrambled_bits(seed: u64, replicate: u64, index: u64, dim: usize) -> Result<u64> {
    let key = mix(seed ^ mix(replicate ^ 0xd1b5_4a32_d192_ed03));
    nested_uniform_scramble(sobol_bits(index, dim)?, key, dim)
}

const PHI_ZERO: f64 = 0.3989422804014327;

// Return (Q(x)-p, density(x)) for x >= 0, where Q = erfc(x/sqrt(2))/2.
// Scale both by exp(512) for the inverse at subnormal probabilities.
fn tail_residual(x: f64, p: f64) -> (f64, f64) {
    let square = -0.5 * x * x;
    let scale = if p != 0. && x > 36. { 512. } else { 0. };
    let pdf = PHI_ZERO * detmath::exp(square + scale);
    if x < 1.25 {
        // Integrate the Taylor series of exp(-t²/2) from zero. Subtract
        // p before evaluating the linear term for inputs close to 1/2.
        const COEFF: [f64; 18] = {
            let mut c = [0.; 18];
            let mut factorial = 1.;
            let mut i = 0;
            while i < c.len() {
                c[i] = PHI_ZERO / (factorial * (2 * i + 1) as f64);
                i += 1;
                factorial *= i as f64;
            }
            c
        };
        let integral = COEFF.iter().rev().fold(0., |s, &c| square.mul_add(s, c));
        return ((-x).mul_add(integral, 0.5 - p), pdf);
    }
    // Laplace's continued fraction for the Mills ratio Q(x)/density(x).
    // Convergence accelerates rapidly with x. Retain the low part of -x²/2
    // because losing a few ulps in that exponent is visible in the tails.
    let mut fraction = 0.;
    let terms = 16 + (512. / (x * x)) as usize;
    for k in (1..=terms).rev() {
        fraction = k as f64 / (x + fraction);
    }
    let low = (-0.5 * x).mul_add(x, -square);
    let density = pdf.mul_add(low, pdf);
    let target = if scale == 0. {
        p
    } else {
        p * detmath::exp(scale)
    };
    (density / (x + fraction) - target, density)
}

fn normal_survival(x: f64) -> f64 {
    let tail = if x.abs() >= 39. {
        0.
    } else {
        tail_residual(x.abs(), 0.).0
    };
    if x < 0. {
        1. - tail
    } else {
        tail
    }
}

// Peter J. Acklam's rational starting approximation, folded to the lower
// tail. A Halley update solves Q(x) = p without subtracting nearly equal
// numbers in the opposite tail.
fn positive_quantile(p: f64) -> (f64, f64) {
    let horner = |x: f64, c: &[f64]| c.iter().fold(0., |v, &a| v * x + a);
    let x = if p < 0.02425 {
        let q = (-2. * detmath::log(p)).sqrt();
        let c = [
            -0.007784894002430293,
            -0.3223964580411365,
            -2.400758277161838,
            -2.549732539343734,
            4.374664141464968,
            2.938163982698783,
        ];
        let d = [
            0.007784695709041462,
            0.3224671290700398,
            2.445134137142996,
            3.754408661907416,
            1.,
        ];
        -horner(q, &c) / horner(q, &d)
    } else {
        let q = 0.5 - p;
        let a = [
            -39.69683028665376,
            220.9460984245205,
            -275.9285104469687,
            138.357751867269,
            -30.66479806614716,
            2.506628277459239,
        ];
        let b = [
            -54.47609879822406,
            161.5858368580409,
            -155.6989798598866,
            66.80131188771972,
            -13.28068155288572,
            1.,
        ];
        q * horner(q * q, &a) / horner(q * q, &b)
    };
    let (err, density) = tail_residual(x, p);
    let delta = err / (density - 0.5 * x * err);
    let hi = x + delta;
    (hi, (x - hi) + delta)
}

/// Standard normal inverse for 0 < u < 1, with the low part of the final
/// addition retained. Use both parts for relative tail-probability checks.
/// Near seven sigma the spacing of f64 quantiles alone can give more than
/// 3e-15 relative error in the probability.
pub fn norm_inv_precise(u: f64) -> Result<(f64, f64)> {
    if !(u > 0. && u < 1.) {
        return Err(error("normal quantile requires 0 < u < 1"));
    }
    if u < 0.5 {
        let (hi, lo) = positive_quantile(u);
        Ok((-hi, -lo))
    } else {
        Ok(positive_quantile(1. - u))
    }
}

/// Standard normal quantile rounded to a single f64. Endpoints are errors.
pub fn norm_inv(u: f64) -> Result<f64> {
    Ok(norm_inv_precise(u)?.0)
}

fn gaussian(bits: u64) -> f64 {
    // Fold before converting the midpoint to f64. All 2^53 cells then
    // have finite, symmetric quantiles, even the one adjacent to 1.
    let lower = bits.min(SCALE - 1 - bits);
    let p = (lower as f64 + 0.5) / SCALE as f64;
    let x = positive_quantile(p).0;
    if lower == bits {
        -x
    } else {
        x
    }
}

fn validate_sigma(sigma: &[f64]) -> Result<()> {
    if !(1..=MAX_DIM).contains(&sigma.len()) || sigma.iter().any(|&s| !s.is_finite() || s < 0.) {
        return Err(error("invalid Sobol dimension or standard deviation"));
    }
    Ok(())
}

fn fill_point(seed: u64, replicate: u64, index: u64, sigma: &[f64], x: &mut [f64]) -> Result<()> {
    for (d, (v, s)) in x.iter_mut().zip(sigma).enumerate() {
        *v = s * gaussian(scrambled_bits(seed, replicate, index, d)?);
        if !v.is_finite() {
            return Err(error("non-finite Gaussian perturbation"));
        }
    }
    Ok(())
}

/// Replay a single vector of zero-mean Gaussian perturbations. The length
/// of the nonnegative standard-deviation vector specifies the dimension.
pub fn gaussian_point(seed: u64, replicate: u64, index: u64, sigma: &[f64]) -> Result<Vec<f64>> {
    validate_sigma(sigma)?;
    let mut x = vec![0.; sigma.len()];
    fill_point(seed, replicate, index, sigma, &mut x)?;
    Ok(x)
}

/// A value exactly on the limit passes.
#[derive(Clone, Copy, Debug)]
pub enum Limit {
    Upper(f64),
    Lower(f64),
}

impl Limit {
    fn failed(self, y: f64) -> f64 {
        f64::from(match self {
            Self::Upper(max) => y > max,
            Self::Lower(min) => y < min,
        })
    }

    fn distance(self, y: f64) -> f64 {
        match self {
            Self::Upper(max) => max - y,
            Self::Lower(min) => y - min,
        }
    }
}

/// A fixed predictor `intercept + gradient · x`. Supply derivatives in
/// physical parameter units, in the same order as the standard deviations.
/// A gradient from an adjoint solve can be used directly.
#[derive(Clone, Copy, Debug)]
pub struct LinearControl<'a> {
    /// For a linearization at a nonzero corner a, use y(a) − gradient · a.
    pub intercept: f64,
    pub gradient: &'a [f64],
}

#[derive(Clone, Copy, Debug)]
pub struct YieldSpec<'a> {
    pub limit: Limit,
    /// Probability in (0, 1] for the pooled empirical quantile.
    pub quantile: f64,
    pub control: Option<LinearControl<'a>>,
}

impl YieldSpec<'_> {
    fn controls(self, x: &[f64], paired: bool) -> Result<(f64, f64)> {
        let Some(c) = self.control else {
            return Ok((0., 0.));
        };
        let delta: f64 = c.gradient.iter().zip(x).map(|(g, v)| g * v).sum();
        if !delta.is_finite() {
            return Err(error("non-finite linear prediction"));
        }
        // Compare deviations directly so a small perturbation at the
        // limit is not rounded away by adding a large intercept.
        let cutoff = self.limit.distance(c.intercept);
        let signed = match self.limit {
            Limit::Upper(_) => delta,
            Limit::Lower(_) => -delta,
        };
        let event = f64::from(signed > cutoff);
        Ok(if paired {
            // The linear control cancels exactly, the indicators need not.
            (0., 0.5 * (event + f64::from(-signed > cutoff)))
        } else {
            (delta, event)
        })
    }

    // The control for the mean is g·x with expectation zero. For failure
    // use the indicator of the linearized limit, with known Gaussian mass.
    fn control_failure(self, sigma: &[f64]) -> Result<f64> {
        if !(self.limit.distance(0.).is_finite() && self.quantile > 0. && self.quantile <= 1.) {
            return Err(error("invalid yield limit or quantile"));
        }
        let Some(c) = self.control else { return Ok(0.) };
        if c.gradient.len() != sigma.len() || !c.intercept.is_finite() {
            return Err(error("invalid linear control"));
        }
        let mut sd = 0_f64;
        for (g, s) in c.gradient.iter().zip(sigma) {
            sd = sd.hypot(g * s);
        }
        let distance = self.limit.distance(c.intercept);
        if !sd.is_finite() || !distance.is_finite() {
            return Err(error("non-finite linear control"));
        }
        Ok(if sd == 0. {
            self.limit.failed(c.intercept)
        } else {
            normal_survival(distance / sd)
        })
    }
}

/// Standard error uses the variation between randomized replicate estimates.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Estimate {
    pub value: f64,
    pub standard_error: f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct YieldEstimate {
    pub mean: Estimate,
    /// Left unclipped to avoid bias. A zero empirical error on an unobserved
    /// event does not rule out a rare failure.
    pub failure_probability: Estimate,
    /// Order statistic at ceil(q * number of evaluations), one-based.
    /// This descriptive quantile is generally biased at finite sample size.
    pub quantile: f64,
    /// Same draws before adjusting for the linear controls.
    pub raw_mean: Estimate,
    pub raw_failure_probability: Estimate,
}

#[derive(Clone, Copy, Debug)]
pub struct RqmcConfig {
    pub seed: u64,
    /// Number of base Sobol points in each independently scrambled net.
    pub n_per_rep: usize,
    pub replicates: usize,
    pub workers: usize,
    /// Require a power of two. Disabling this permits arbitrary prefixes.
    pub strict_net: bool,
    /// Evaluate x and -x for every base point, doubling the solve count.
    pub antithetic: bool,
}

// Online centered moments for fitting one slope within a training net.
#[derive(Clone, Copy, Default)]
struct Fit {
    y: f64,
    control: f64,
    covariance: f64,
    variance: f64,
}

impl Fit {
    fn push(&mut self, n: f64, y: f64, control: f64) {
        let dc = control - self.control;
        self.control += dc / n;
        self.y += (y - self.y) / n;
        self.covariance += dc * (y - self.y);
        self.variance += dc * (control - self.control);
    }

    fn slope(self) -> Result<f64> {
        if !(self.y.is_finite()
            && self.control.is_finite()
            && self.covariance.is_finite()
            && self.variance.is_finite()
            && self.variance >= 0.)
        {
            return Err(error("non-finite RQMC regression"));
        }
        let beta = if self.variance == 0. {
            0.
        } else {
            self.covariance / self.variance
        };
        if !beta.is_finite() {
            return Err(error("non-finite control coefficient"));
        }
        Ok(beta)
    }
}

struct Replicate<const M: usize> {
    values: Vec<[f64; M]>,
    means: [Fit; M],
    failures: [Fit; M],
}

impl<const M: usize> Replicate<M> {
    fn record(
        &mut self,
        n: usize,
        x: &[f64],
        specs: &[YieldSpec<'_>; M],
        copies: usize,
    ) -> Result<()> {
        let rows = &self.values[(n - 1) * copies..];
        for (j, spec) in specs.iter().enumerate() {
            let (delta, event) = spec.controls(x, copies == 2)?;
            let y = rows[0][j];
            let failed = spec.limit.failed(y);
            let (value, indicator) = if copies == 2 {
                let other = rows[1][j];
                (y.midpoint(other), 0.5 * (failed + spec.limit.failed(other)))
            } else {
                (y, failed)
            };
            self.means[j].push(n as f64, value, delta);
            self.failures[j].push(n as f64, indicator, event);
        }
        Ok(())
    }
}

// Adjust replicate r only with the slope from (r-1) mod R. The two
// randomizations are independent, so the correction has expectation zero.
// For R >= 3 any two adjusted estimates are uncorrelated: at least one
// held-out net is absent from the other's estimate. Integrate over that
// net first, conditional on all the others. Its conditional mean is the
// target. For R = 2 break the two-cycle by using the raw first estimate.
// Thus sample variance / R estimates the variance of the average even
// though neighboring estimates share training data.
fn cross_fit<const M: usize>(
    reps: &[Replicate<M>],
    select: impl Fn(&Replicate<M>) -> Fit,
    expected: f64,
) -> Result<(Estimate, Estimate)> {
    let count = reps.len();
    let mut beta = if count == 2 {
        0.
    } else {
        select(&reps[count - 1]).slope()?
    };
    let mut raw = Fit::default();
    let mut adjusted = Fit::default();
    for (i, rep) in reps.iter().enumerate() {
        let fit = select(rep);
        let y = fit.y - beta * (fit.control - expected);
        let n = (i + 1) as f64;
        raw.push(n, fit.y, fit.y);
        adjusted.push(n, y, y);
        beta = fit.slope()?;
    }
    let estimate = |stats: Fit| -> Result<Estimate> {
        let standard_error = (stats.variance / (count - 1) as f64 / count as f64).sqrt();
        if !stats.y.is_finite() || !standard_error.is_finite() {
            return Err(error("non-finite RQMC estimate"));
        }
        Ok(Estimate {
            value: stats.y,
            standard_error,
        })
    };
    Ok((estimate(adjusted)?, estimate(raw)?))
}

impl RqmcConfig {
    pub fn new(seed: u64, n_per_rep: usize, replicates: usize) -> Self {
        Self {
            seed,
            n_per_rep,
            replicates,
            workers: 1,
            strict_net: true,
            antithetic: false,
        }
    }

    /// Estimate several scalar measurements from each solve. The callback
    /// receives an absolute evaluation ID and the Gaussian perturbations
    /// in parameter order. Use the ID for tracing only. The response must
    /// be a deterministic function of the perturbations. In antithetic
    /// mode adjacent IDs correspond to x and -x. Every solve participates
    /// in the quantile, while regression uses pair averages.
    ///
    /// The mean and failure controls are fitted on other randomizations
    /// (cyclic predecessor, with the first left raw for two replicates).
    /// Under independent randomizations they preserve the expectation up
    /// to the finite 53-bit approximation to the continuous distribution.
    pub fn estimate<const M: usize>(
        &self,
        sigma: &[f64],
        specs: &[YieldSpec<'_>; M],
        evaluate: impl Fn(usize, &[f64]) -> Result<[f64; M]> + Sync,
    ) -> Result<[YieldEstimate; M]> {
        validate_sigma(sigma)?;
        if M == 0
            || self.workers == 0
            || self.replicates < 2
            || self.n_per_rep == 0
            || self.n_per_rep as u64 > SCALE
            || (self.strict_net && !self.n_per_rep.is_power_of_two())
        {
            return Err(error("invalid RQMC sample count, workers or output count"));
        }
        let copies = 1 + usize::from(self.antithetic);
        let count = self
            .n_per_rep
            .checked_mul(copies)
            .and_then(|n| n.checked_mul(self.replicates))
            .ok_or_else(|| error("RQMC evaluation count overflow"))?;
        let mut probabilities = [0.; M];
        for (p, spec) in probabilities.iter_mut().zip(specs) {
            *p = spec.control_failure(sigma)?;
        }
        let storage = || error("RQMC sample storage exceeds capacity");
        let mut pooled = Vec::new();
        pooled.try_reserve_exact(count).map_err(|_| storage())?;
        let reps = BranchPool::map_sweep(
            self.replicates,
            self.workers,
            || Ok(vec![0.; sigma.len()]),
            |x, r| {
                let mut rep = Replicate {
                    values: Vec::new(),
                    means: [Fit::default(); M],
                    failures: [Fit::default(); M],
                };
                rep.values
                    .try_reserve_exact(count / self.replicates)
                    .map_err(|_| storage())?;
                for i in 0..self.n_per_rep {
                    fill_point(self.seed, r as u64, i as u64, sigma, x)?;
                    let first = (r * self.n_per_rep + i) * copies;
                    for mirror in 0..copies {
                        if mirror != 0 {
                            for v in x.iter_mut() {
                                *v = -*v;
                            }
                        }
                        let id = first + mirror;
                        let row = evaluate(id, x)
                            .map_err(|e| error(format!("RQMC evaluation {id}: {e}")))?;
                        if row.iter().any(|v| !v.is_finite()) {
                            return Err(error(format!("non-finite RQMC evaluation {id}")));
                        }
                        rep.values.push(row);
                    }
                    rep.record(i + 1, x, specs, copies)?;
                }
                Ok(rep)
            },
        )?;
        let mut reports = [YieldEstimate::default(); M];
        for (j, spec) in specs.iter().enumerate() {
            let (mean, raw_mean) = cross_fit(&reps, |r| r.means[j], 0.)?;
            let (failure_probability, raw_failure_probability) =
                cross_fit(&reps, |r| r.failures[j], probabilities[j])?;
            pooled.clear();
            pooled.extend(reps.iter().flat_map(|r| r.values.iter().map(|row| row[j])));
            let rank = (spec.quantile * count as f64).ceil() as usize;
            let quantile = *pooled.select_nth_unstable_by(rank - 1, f64::total_cmp).1;
            reports[j] = YieldEstimate {
                mean,
                failure_probability,
                quantile,
                raw_mean,
                raw_failure_probability,
            };
        }
        Ok(reports)
    }
}

#[cfg(test)]
#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod sha;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::batched_mc::perturbations;
    use crate::{linear::Backend, parse_netlist, Config, Method, SensOutput, Simulator};

    fn digest(bytes: &[u8]) -> String {
        sha::hex(&sha::sha256_bytes(bytes))
    }

    #[test]
    fn joe_kuo_polynomials_directions_and_first_points() -> Result<()> {
        for &(a, m) in &JOE_KUO {
            let leading = 1 << m.len();
            let polynomial = leading | (a << 1) | 1;
            // Repeated multiplication by x must cycle through every
            // nonzero element of GF(2^s) exactly once.
            let mut x = 1;
            for k in 1..leading {
                x <<= 1;
                if x & leading != 0 {
                    x ^= polynomial;
                }
                assert_eq!(x == 1, k == leading - 1);
            }
            for (i, &v) in m.iter().enumerate() {
                assert!(v % 2 == 1 && v < (2 << i));
            }
        }
        // Independent expansion of new-joe-kuo-6.21201 using the unscaled
        // m recurrence. Hash all 64 x 53 numerators, dimension-major.
        let bytes: Vec<_> = DIRECTIONS
            .iter()
            .flatten()
            .flat_map(|x| x.to_le_bytes())
            .collect();
        assert_eq!(
            digest(&bytes),
            "c5cf700e78609d337c61905b603479a640330ee655b5f573bd8fe71311324561"
        );
        // Joe & Kuo's published ten-point, three-coordinate example in sixteenths.
        let points = [
            [0, 0, 0],
            [8, 8, 8],
            [12, 4, 4],
            [4, 12, 12],
            [6, 6, 10],
            [14, 14, 2],
            [10, 2, 14],
            [2, 10, 6],
            [3, 5, 15],
            [11, 13, 7],
        ];
        for (i, row) in points.into_iter().enumerate() {
            for (d, v) in row.into_iter().enumerate() {
                assert_eq!(sobol_bits(i as u64, d)?, (v as u64) << 49);
                assert_eq!(sobol_bits32(i as u32, d)?, (v as u32) << 28);
            }
        }
        assert_eq!(sobol_bits32(u32::MAX, 0)?, 1);
        assert_eq!(sobol_bits(SCALE - 1, 0)?, 1);
        Ok(())
    }

    #[test]
    fn raw_and_owen_dyadic_nets() -> Result<()> {
        for scrambled in [false, true] {
            let coord = |i, d| {
                if scrambled {
                    scrambled_bits(17, 91, i, d)
                } else {
                    sobol_bits(i, d)
                }
            };
            for m in 1..=10 {
                let n = 1 << m;
                // (0,m,1) for every coordinate.
                for d in 0..MAX_DIM {
                    let mut seen = vec![false; n];
                    for i in 0..n {
                        let bin = (coord(i as u64, d)? >> (BITS - m)) as usize;
                        assert!(!seen[bin]);
                        seen[bin] = true;
                    }
                }
                let mut points = Vec::new();
                for i in 0..n as u64 {
                    points.push([coord(i, 0)?, coord(i, 1)?, coord(i, 2)?]);
                }
                // All elementary dyadic boxes of volume 2^(t-m),
                // including the very thin ones. Leading two dimensions
                // have t = 0, leading three have t = 1.
                for t in 0..=1 {
                    for a in 0..=m - t {
                        for c in 0..=if t == 0 { 0 } else { m - t - a } {
                            let b = m - t - a - c;
                            let mut bins = vec![0; n >> t];
                            for &[x, y, z] in &points {
                                let key = ((x >> (BITS - a)) << (b + c))
                                    | ((y >> (BITS - b)) << c)
                                    | (z >> (BITS - c));
                                bins[key as usize] += 1;
                            }
                            assert!(
                                bins.iter().all(|&count| count == 1 << t),
                                "m={m}, t={t}, {a}/{b}/{c}"
                            );
                        }
                    }
                }
            }
        }
        // Common prefixes are preserved all the way to the last digit.
        let x = 0x14_3210_7654_3210;
        let y = nested_uniform_scramble(x, 100, 63)?;
        for k in 0..BITS {
            let other = nested_uniform_scramble(x ^ ((2 << k) - 1), 100, 63)?;
            assert_eq!((other ^ y) >> k, 1);
        }
        Ok(())
    }

    // Independent check of erfc(x/sqrt(2))/2. Integrate the Gaussian
    // density back from the next half-integer. Anchor pairs (Q, density)
    // rounded once from 256-bit MPFR erfc and exp. The coefficients of
    // exp(t*h - h²/2) satisfy n a_n = t a_{n-1} - a_{n-2}.
    fn erfc_reference(x: f64, low: f64) -> f64 {
        const ANCHORS: [(f64, f64); 16] = [
            (0.5, 0.3989422804014327),
            (0.3085375387259869, 0.35206532676429947),
            (0.15865525393145705, 0.24197072451914334),
            (0.06680720126885807, 0.12951759566589172),
            (0.02275013194817921, 0.05399096651318805),
            (0.006209665325776135, 0.017528300493568537),
            (0.0013498980316300946, 0.0044318484119380075),
            (0.00023262907903552504, 0.00087268269504576),
            (3.1671241833119924e-05, 0.00013383022576488534),
            (3.3976731247300603e-06, 1.5983741106905475e-05),
            (2.866515718791939e-07, 1.4867195147342977e-06),
            (1.8989562465887718e-08, 1.0769760042543276e-07),
            (9.86587645037698e-10, 6.075882849823285e-09),
            (4.016000583859118e-11, 2.669556614762852e-10),
            (1.279812543885835e-12, 9.134720408364594e-12),
            (3.1908916729108963e-14, 2.4343205330290096e-13),
        ];
        let i = (2. * x).ceil() as usize;
        let (q, density) = ANCHORS[i];
        let t = i as f64 * 0.5;
        let mut a = [0.; 32];
        a[0] = density;
        a[1] = density * t;
        for n in 2..a.len() {
            a[n] = t.mul_add(a[n - 1], -a[n - 2]) / n as f64;
        }
        let h = t - x;
        let integral = a
            .iter()
            .enumerate()
            .rev()
            .fold(0., |sum, (n, &c)| h.mul_add(sum, c / (n + 1) as f64));
        h.mul_add(integral, q) - low * PHI_ZERO * (-0.5 * x * x).exp()
    }

    #[test]
    fn normal_inverse_tail_accuracy() -> Result<()> {
        let mut worst = [0_f64; 2];
        for i in 0..=4096 {
            let f = i as f64 / 4096.;
            for p in [0.5 * f, 0.5 * (2e-12_f64).powf(f), 0.02425] {
                for u in [p, 1. - p] {
                    if !(1e-12..=1. - 1e-12).contains(&u) {
                        continue;
                    }
                    let (x, lo) = norm_inv_precise(u)?;
                    assert_eq!(norm_inv(u)?.to_bits(), x.to_bits());
                    assert_eq!(x.total_cmp(&0.), u.total_cmp(&0.5));
                    let tail = u.min(1. - u);
                    for (j, e) in [0., lo * x.signum()].into_iter().enumerate() {
                        let relative = (erfc_reference(x.abs(), e) - tail).abs() / tail;
                        worst[j] = worst[j].max(relative);
                        assert!(
                            relative <= [1e-14, 1e-15][j],
                            "u={u}, x={x}, low={e}, relative={relative:e}"
                        );
                    }
                }
            }
        }
        eprintln!("maximum relative erfc error, f64 and compensated {worst:?}");
        assert_eq!(norm_inv(0.5)?, 0.);
        assert!((norm_inv(f64::from_bits(1))? + 38.467405617144344).abs() < 1e-13);
        assert!(gaussian(0).is_finite());
        assert_eq!(gaussian(0), -gaussian(SCALE - 1));
        Ok(())
    }

    const SPEC: YieldSpec<'static> = YieldSpec {
        limit: Limit::Upper(1.),
        quantile: 0.9,
        control: None,
    };

    #[test]
    fn smooth_integrals_rmse_and_rate() -> Result<()> {
        // With S the sum of eight independent centered normals, the
        // moment and characteristic functions give both integrals.
        let sigma = [0.20_f64, 0.15, 0.10, 0.08, 0.07, 0.05, 0.04, 0.03];
        let half_variance = 0.5 * sigma.iter().map(|s| s * s).sum::<f64>();
        let exact = [half_variance.exp(), (-half_variance).exp()];
        let smooth = |x: &[f64]| {
            let s = x.iter().sum::<f64>();
            [s.exp(), s.cos()]
        };
        let mut coarse = [0.; 2];
        for n in [32, 1024] {
            let mut rqmc = [0.; 2];
            let mut mc = [0.; 2];
            let mut bias = [0.; 2];
            let mut se2 = [0.; 2];
            let runs = 32;
            for k in 0..runs {
                let cfg = RqmcConfig::new(0x2277_0000 + k, n, 4);
                let out = cfg.estimate(&sigma, &[SPEC; 2], |_, x| Ok(smooth(x)))?;
                let count = n * cfg.replicates;
                let mut plain = [0.; 2];
                for id in 0..count {
                    let v = smooth(&perturbations(0x4433_0000 + k, id as u64, &sigma)?);
                    for j in 0..2 {
                        plain[j] += v[j] / count as f64;
                    }
                }
                for j in 0..2 {
                    let err = out[j].mean.value - exact[j];
                    rqmc[j] += err.powi(2);
                    mc[j] += (plain[j] - exact[j]).powi(2);
                    bias[j] += err;
                    se2[j] += out[j].mean.standard_error.powi(2);
                }
            }
            for j in 0..2 {
                let rmse = (rqmc[j] / runs as f64).sqrt();
                let gain = (mc[j] / rqmc[j]).sqrt();
                eprintln!("smooth {j}, R=4, N={n}, {runs} runs, RMSE {rmse:e}, MC/RQMC {gain:.2}x");
                assert!(bias[j].abs() < 4. * se2[j].sqrt());
                assert!((0.3..3.).contains(&(rqmc[j] / se2[j])));
                if n == 32 {
                    coarse[j] = rmse;
                } else {
                    // A 32x increase gives sqrt(32) at the MC rate.
                    assert!(coarse[j] > 12. * rmse);
                    assert!(gain >= 8.);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cross_fit_expectation_and_standard_error_by_enumeration() -> Result<()> {
        // A training slope perfectly correlated with its own mean control
        // makes in-sample correction biased. Enumerate independent, equally
        // probable signs and check both moments, including the R=2 case.
        for r in 2..=5 {
            let mut bias = 0.;
            let mut mse = 0.;
            let mut variance = 0.;
            for signs in 0..1 << r {
                let reps: Vec<_> = (0..r)
                    .map(|i| {
                        let c = if signs & (1 << i) != 0 { 1. } else { -1. };
                        let mut fit = Fit::default();
                        for (n, x) in [(1., c - 1.), (2., c + 1.)] {
                            fit.push(n, 5. + 3. * c + (2. + c) * (x - c), x);
                        }
                        Replicate {
                            values: vec![],
                            means: [fit],
                            failures: [Fit::default()],
                        }
                    })
                    .collect();
                let (out, _) = cross_fit(&reps, |net| net.means[0], 0.)?;
                bias += out.value - 5.;
                mse += (out.value - 5.).powi(2);
                variance += out.standard_error.powi(2);
            }
            assert!(bias.abs() < 1e-12);
            assert!(mse > 0. && (variance - mse).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn replay_antithetic_and_exact_linear_controls() -> Result<()> {
        let sigma = [0.6, 0.8];
        let spec = YieldSpec {
            control: Some(LinearControl {
                intercept: 0.,
                gradient: &[1., 1.],
            }),
            ..SPEC
        };
        let mut cfg = RqmcConfig::new(42, 64, 5);
        for paired in [false, true] {
            cfg.antithetic = paired;
            let block = cfg.n_per_rep * (1 + usize::from(paired));
            let [report] = cfg.estimate(&sigma, &[spec], |id, x| {
                let index = (id % block) / (1 + usize::from(paired));
                let base = gaussian_point(cfg.seed, (id / block) as u64, index as u64, &sigma)?;
                for (&v, u) in x.iter().zip(base) {
                    let expected = if paired && id % 2 == 1 { -u } else { u };
                    assert_eq!(v.to_bits(), expected.to_bits());
                }
                Ok([x[0] + x[1]])
            })?;
            assert!(report.mean.value.abs() < 1e-15 && report.mean.standard_error < 1e-15);
            assert!((report.failure_probability.value - 0.15865525393145705).abs() < 1e-15);
            assert!(report.failure_probability.standard_error < 1e-15);
            assert!(report.raw_failure_probability.standard_error > 0.);
            if paired {
                assert_eq!(report.raw_mean, Estimate::default());
            } else {
                assert!(report.raw_mean.standard_error > 0.);
            }
        }
        Ok(())
    }

    #[test]
    fn bad_parameters_and_failed_draws_abort() -> Result<()> {
        let cfg = RqmcConfig::new(0, 8, 2);
        let run =
            |cfg: RqmcConfig, sigma: &[f64], spec| cfg.estimate(sigma, &[spec], |_, _| Ok([0.]));
        for bad in [
            RqmcConfig {
                n_per_rep: 0,
                ..cfg
            },
            RqmcConfig {
                n_per_rep: 7,
                ..cfg
            },
            RqmcConfig {
                replicates: 1,
                ..cfg
            },
            RqmcConfig { workers: 0, ..cfg },
            RqmcConfig {
                replicates: usize::MAX,
                ..cfg
            },
        ] {
            assert!(run(bad, &[1.], SPEC).is_err());
        }
        run(
            RqmcConfig {
                n_per_rep: 7,
                strict_net: false,
                ..cfg
            },
            &[0.],
            SPEC,
        )?;
        for sigma in [
            &[][..],
            &[0.; MAX_DIM + 1],
            &[-1.],
            &[f64::INFINITY],
            &[f64::NAN],
        ] {
            assert!(run(cfg, sigma, SPEC).is_err());
            assert!(gaussian_point(0, 0, 0, sigma).is_err());
        }
        assert!(sobol_bits(SCALE, 0).is_err());
        assert!(sobol_bits(0, MAX_DIM).is_err());
        assert!(nested_uniform_scramble(SCALE, 0, 0).is_err());
        assert!(nested_uniform_scramble(0, 0, MAX_DIM).is_err());
        for u in [-1., 0., 1., 1.1, f64::INFINITY, f64::NAN] {
            assert!(norm_inv(u).is_err());
        }
        for q in [0., 1.1, f64::NAN] {
            assert!(run(
                cfg,
                &[1.],
                YieldSpec {
                    quantile: q,
                    ..SPEC
                }
            )
            .is_err());
        }
        assert!(run(
            cfg,
            &[1.],
            YieldSpec {
                limit: Limit::Lower(f64::INFINITY),
                ..SPEC
            }
        )
        .is_err());
        for control in [
            LinearControl {
                intercept: 0.,
                gradient: &[0., 0.],
            },
            LinearControl {
                intercept: f64::INFINITY,
                gradient: &[0.],
            },
            LinearControl {
                intercept: 0.,
                gradient: &[f64::NAN],
            },
            LinearControl {
                intercept: 0.,
                gradient: &[f64::MAX],
            },
        ] {
            assert!(run(
                cfg,
                &[2.],
                YieldSpec {
                    control: Some(control),
                    ..SPEC
                }
            )
            .is_err());
        }
        for v in [f64::NAN, f64::INFINITY] {
            assert!(cfg.estimate(&[1.], &[SPEC], |_, _| Ok([v])).is_err());
        }
        let failure = cfg.estimate(&[1.], &[SPEC], |id, _| {
            if id == 4 {
                Err(error("unresolved crossing"))
            } else {
                Ok([0.])
            }
        });
        assert!(failure.unwrap_err().to_string().contains("evaluation 4"));
        Ok(())
    }

    // Global mobility and capacitance, four independent threshold offsets
    // (V), two local load variations, and channel-length modulation.
    const SIGMA: [f64; 9] = [0.05, 0.03, 0.005, 0.005, 0.005, 0.005, 0.02, 0.02, 0.04];

    fn inverter(x: &[f64]) -> Result<[f64; 2]> {
        let deck = format!(
            "* Matched inverter pair with capacitive fanout
Vdd vdd 0 1.1
Vin in 0 DC 0.55 PWL(0 0 40p 1.1)
.model n nmos level=1 vto=0.32 kp={}u lambda={}
.model p pmos level=1 vto=-0.32 kp={}u lambda={}
Mn1 mid in 0 0 n w=2u l=1u delvto={}
Mp1 mid in vdd vdd p w=4u l=1u delvto={}
Mn2 out mid 0 0 n w=2u l=1u delvto={}
Mp2 out mid vdd vdd p w=4u l=1u delvto={}
C1 mid 0 {}f
C2 out 0 {}f
.tran 5p 500p
.end",
            250. * (1. + x[0]),
            0.60 * (1. + x[8]),
            125. * (1. + x[0]),
            0.60 * (1. + x[8]),
            x[2],
            x[3],
            x[4],
            x[5],
            6. * (1. + x[1] + x[6]),
            11. * (1. + x[1] + x[7])
        );
        let c = parse_netlist(&deck)?;
        // Magnitude of first-stage incremental gain at Vin = VDD/2.
        let probe = SensOutput::Voltage("mid".into(), "0".into());
        let gain = -c
            .dc_transfer_function(&probe, "vin", &Backend::Sparse)?
            .gain;
        let out = c.node("out").unwrap();
        let config = Config {
            backend: Backend::Sparse,
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: 5e-12,
            max_step: 5e-12,
            rtol: 1e-7,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let stop = 500e-12;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            if sim.voltage(out) >= 0.55 {
                let mut poly = step.polynomial(out);
                poly.c -= 0.55;
                let root = poly
                    .roots()
                    .into_iter()
                    .next()
                    .ok_or_else(|| error("missing 50% crossing"))?;
                // Propagation delay in ps relative to the 20 ps input crossing.
                return Ok([step.time_at(root) * 1e12 - 20., gain]);
            }
            sim.recycle_step(step);
        }
        Err(error("inverter failed to switch"))
    }

    const CMOS_SPECS: [YieldSpec<'static>; 2] = [
        YieldSpec {
            limit: Limit::Upper(75.),
            quantile: 0.95,
            control: None,
        },
        YieldSpec {
            limit: Limit::Lower(18.5),
            quantile: 0.05,
            control: None,
        },
    ];

    // Linearize both measurements in a deterministic 19-solve stencil.
    fn stencil(center: [f64; 9]) -> Result<([f64; 2], [[f64; 9]; 2])> {
        let y = inverter(&center)?;
        let mut slopes = [[0.; 9]; 2];
        for (i, s) in SIGMA.iter().enumerate() {
            let h = 0.05 * s;
            let mut x = center;
            x[i] += h;
            let plus = inverter(&x)?;
            x[i] = center[i] - h;
            let minus = inverter(&x)?;
            for j in 0..2 {
                slopes[j][i] = (plus[j] - minus[j]) / (2. * h);
            }
        }
        Ok((y, slopes))
    }

    // For the indicator control, move the tangent plane close to the
    // failure surface. In standardized coordinates the nearest point of
    // the nominal plane g·x = limit - y0 is along diag(sigma) g.
    // These three stencils never depend on any random sample.
    fn cmos_controls() -> Result<([f64; 2], [[f64; 9]; 2])> {
        let (y0, nominal) = stencil([0.; 9])?;
        let mut intercept = [0.; 2];
        let mut slopes = [[0.; 9]; 2];
        for j in 0..2 {
            let (Limit::Upper(bound) | Limit::Lower(bound)) = CMOS_SPECS[j].limit;
            let g = nominal[j];
            let var = g
                .iter()
                .zip(SIGMA)
                .map(|(v, s)| (v * s).powi(2))
                .sum::<f64>();
            let center = std::array::from_fn(|i| g[i] * SIGMA[i].powi(2) * (bound - y0[j]) / var);
            let (y, grad) = stencil(center)?;
            slopes[j] = grad[j];
            intercept[j] = y[j]
                - slopes[j]
                    .iter()
                    .zip(center)
                    .map(|(v, x)| v * x)
                    .sum::<f64>();
        }
        Ok((intercept, slopes))
    }

    fn controlled_specs(intercept: [f64; 2], slopes: &[[f64; 9]; 2]) -> [YieldSpec<'_>; 2] {
        [0, 1].map(|j| YieldSpec {
            control: Some(LinearControl {
                intercept: intercept[j],
                gradient: &slopes[j],
            }),
            ..CMOS_SPECS[j]
        })
    }

    const SEED: u64 = 0x5eed_0400;
    fn experiment(seed: u64, workers: usize) -> RqmcConfig {
        RqmcConfig {
            workers,
            ..RqmcConfig::new(seed, 128, 8)
        }
    }

    fn report_bits(r: YieldEstimate) -> [u64; 9] {
        [
            r.mean.value,
            r.mean.standard_error,
            r.failure_probability.value,
            r.failure_probability.standard_error,
            r.quantile,
            r.raw_mean.value,
            r.raw_mean.standard_error,
            r.raw_failure_probability.value,
            r.raw_failure_probability.standard_error,
        ]
        .map(f64::to_bits)
    }

    #[test]
    fn inverter_chain_d1_sample_and_result_hashes() -> Result<()> {
        use std::sync::OnceLock;
        let (intercept, slopes) = cmos_controls()?;
        let specs = controlled_specs(intercept, &slopes);
        let run = |workers| -> Result<_> {
            let cfg = experiment(SEED, workers);
            let log: Vec<_> = (0..cfg.n_per_rep * cfg.replicates)
                .map(|_| OnceLock::new())
                .collect();
            let report = cfg.estimate(&SIGMA, &specs, |id, x| {
                let y = inverter(x)?;
                let draw: [f64; 9] = x.try_into().unwrap();
                log[id].set((draw, y)).unwrap();
                Ok(y)
            })?;
            // Hash the actual solver inputs and outputs, serialized in
            // evaluation-ID order. Include all estimates and errors as well.
            let mut samples = Vec::new();
            let mut results = Vec::new();
            for entry in log {
                let (x, y) = entry.into_inner().unwrap();
                samples.extend(x.into_iter().flat_map(f64::to_le_bytes));
                results.extend(y.into_iter().flat_map(f64::to_le_bytes));
            }
            let bits = report.map(report_bits);
            results.extend(bits.into_iter().flatten().flat_map(u64::to_le_bytes));
            let hashes = [digest(&samples), digest(&results)];
            eprintln!("CMOS seed {SEED:#x}, {workers}T sample/result SHA-256 {hashes:?}");
            Ok((bits, hashes))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    // Per-run, equal-budget comparisons with an independent, higher
    // resolution reference. Its uncertainty is shared by all runs.
    fn compare(
        label: &str,
        reference: Estimate,
        trials: impl Iterator<Item = (f64, Estimate)>,
    ) -> f64 {
        let (mut n, mut bias, mut mse, mut se2) = (0., 0., 0., 0.);
        let (mut mc_bias, mut mc_mse) = (0., 0.);
        for (mc, est) in trials {
            n += 1.;
            let err = est.value - reference.value;
            bias += err;
            mse += err * err;
            se2 += est.standard_error.powi(2);
            mc_bias += mc - reference.value;
            mc_mse += (mc - reference.value).powi(2);
        }
        let gain = (mc_mse / mse).sqrt();
        let combined_se = (se2 / (n * n) + reference.standard_error.powi(2)).sqrt();
        eprintln!("{label}, reference {:.8} ± {:.2e} SE, bias {:.2e}, RMSE {:.3e}, MC reduction {gain:.2}x",
            reference.value, reference.standard_error, bias/n,(mse/n).sqrt());
        assert!((bias / n).abs() < 4. * combined_se, "{label}");
        assert!(
            mse - bias * bias / n < mc_mse - mc_bias * mc_bias / n,
            "{label}"
        );
        assert!(gain >= 4., "{label}");
        mse
    }

    #[test]
    fn nonlinear_cmos_delay_gain_and_tail_yield() -> Result<()> {
        let (intercept, slopes) = cmos_controls()?;
        let specs = controlled_specs(intercept, &slopes);
        let reference = RqmcConfig {
            workers: 4,
            ..RqmcConfig::new(0xadc04, 1024, 32)
        }
        .estimate(&SIGMA, &CMOS_SPECS, |_, x| inverter(x))?;
        assert!((65. ..75.).contains(&reference[0].mean.value));
        assert!((18. ..21.).contains(&reference[1].mean.value));

        let mut runs = Vec::new();
        // Compare raw estimates at 1024 solves. Charge the three
        // linearizations to CV every run, even though they are reusable.
        let setup = 3 * (1 + 2 * SIGMA.len());
        let base = experiment(SEED, 4);
        let n = base.n_per_rep * base.replicates;
        for k in 0..16 {
            let cfg = RqmcConfig {
                seed: SEED + k,
                ..base
            };
            let q = cfg.estimate(&SIGMA, &specs, |_, x| inverter(x))?;
            let mc = BranchPool::map_sweep(
                n + setup,
                4,
                || Ok(()),
                |_, id| inverter(&perturbations(0x91ce + k, id as u64, &SIGMA)?),
            )?;
            runs.push((q, mc));
        }
        eprintln!(
            "CMOS 16 seeds from {SEED:#x}, 4T, R=8 N=128, MC budgets {n} and {}",
            n + setup
        );
        for (j, name) in ["delay (ps)", "gain (V/V)"].into_iter().enumerate() {
            let target = reference[j];
            let spec = specs[j];
            assert!((0.05..0.15).contains(&target.failure_probability.value));
            let mean =
                |rows: &[[f64; 2]]| rows.iter().map(|y| y[j]).sum::<f64>() / rows.len() as f64;
            let failure = |rows: &[[f64; 2]]| {
                rows.iter().map(|y| spec.limit.failed(y[j])).sum::<f64>() / rows.len() as f64
            };
            let raw = compare(
                &format!("{name} RQMC"),
                target.mean,
                runs.iter().map(|(q, mc)| (mean(&mc[..n]), q[j].raw_mean)),
            );
            let cv = compare(
                &format!("{name} CV-RQMC"),
                target.mean,
                runs.iter().map(|(q, mc)| (mean(mc), q[j].mean)),
            );
            assert!(cv < raw);
            let tail = compare(
                &format!("{name} CV failure"),
                target.failure_probability,
                runs.iter()
                    .map(|(q, mc)| (failure(mc), q[j].failure_probability)),
            );
            let raw_tail = runs
                .iter()
                .map(|(q, _)| {
                    (q[j].raw_failure_probability.value - target.failure_probability.value).powi(2)
                })
                .sum::<f64>();
            assert!(tail < raw_tail);
            let mut q_sse = 0.;
            let mut mc_sse = 0.;
            for (q, mc) in &runs {
                let mut values: Vec<_> = mc[..n].iter().map(|y| y[j]).collect();
                values.sort_by(f64::total_cmp);
                let quantile = values[(spec.quantile * n as f64).ceil() as usize - 1];
                mc_sse += (quantile - target.quantile).powi(2);
                q_sse += (q[j].quantile - target.quantile).powi(2);
            }
            let rmse = (q_sse / runs.len() as f64).sqrt();
            eprintln!(
                "{name} q={} reference {:.6}, RQMC RMSE {rmse:.5}",
                spec.quantile, target.quantile
            );
            assert!(q_sse < mc_sse && rmse < [0.35, 0.06][j]);
        }
        Ok(())
    }
}
