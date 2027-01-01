//! Rectangular phasors for small-signal MNA.
use std::ops::{AddAssign, Div, Mul, SubAssign};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex64 {
    pub re: f64,
    pub im: f64,
}

impl Complex64 {
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    /// Unit AC excitation. Reduce in degrees so opposite quadrants cancel
    /// exactly, including the zero components of cardinal directions.
    pub fn unit_degrees(phase: f64) -> Self {
        let angle = phase % 360.;
        let quadrant = (angle / 90.).round();
        let (sin, cos) = (angle - quadrant * 90.).to_radians().sin_cos();
        match (quadrant as i32).rem_euclid(4) {
            0 => Self::new(cos, sin),
            1 => Self::new(-sin, cos),
            2 => Self::new(-cos, -sin),
            _ => Self::new(sin, -cos),
        }
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    /// True when the exact squared magnitude of these binary64 coordinates is at most one.
    pub fn on_closed_unit_disk(self) -> bool {
        if !self.is_finite() {
            return false;
        }
        let x = self.re.abs().max(self.im.abs());
        let y = self.re.abs().min(self.im.abs());
        if x >= 1. {
            return x == 1. && y == 0.;
        }
        // Below one the gap 1 - x² exceeds 2^-53 even for its nearest neighbor.
        if x < 0.5 || y <= 2_f64.powi(-27) {
            return true;
        }
        // x = X / 2^53, y = Y / 2^(53+d). Each integer square fits in 106 bits.
        // Compare ceil(Y² / 2^(2d)) with the integer gap 2^106 - X².
        let significand = |v: f64| u128::from((v.to_bits() & ((1 << 52) - 1)) | (1 << 52));
        let d = (x.to_bits() >> 52) - (y.to_bits() >> 52);
        let gap = (1_u128 << 106) - significand(x).pow(2);
        significand(y).pow(2).div_ceil(1_u128 << (2 * d)) <= gap
    }

    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }
}

impl std::ops::Add for Complex64 {
    type Output = Self;
    fn add(mut self, rhs: Self) -> Self {
        self += rhs;
        self
    }
}
impl std::ops::Sub for Complex64 {
    type Output = Self;
    fn sub(mut self, rhs: Self) -> Self {
        self -= rhs;
        self
    }
}
impl Mul<Complex64> for f64 {
    type Output = Complex64;
    fn mul(self, rhs: Complex64) -> Complex64 {
        rhs * self
    }
}
impl Div<f64> for Complex64 {
    type Output = Self;
    fn div(self, rhs: f64) -> Self {
        Self::new(self.re / rhs, self.im / rhs)
    }
}
impl Mul<f64> for Complex64 {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.re * rhs, self.im * rhs)
    }
}
impl Complex64 {
    /// Complex conjugate of this phasor.
    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }
    pub fn norm2(self) -> f64 {
        self.power().value()
    }

    /// Keep the binary exponent separate until all PSD factors are applied.
    /// Division by a power of two preserves the ordinary rounding order.
    pub fn power(self) -> ScaledPower {
        let square = |z: Self| z.re * z.re + z.im * z.im;
        let direct = square(self);
        if direct.is_normal() || self == Self::default() || !self.is_finite() {
            return ScaledPower::from(direct);
        }
        let peak = self.re.abs().max(self.im.abs());
        let scale = ScaledPower::from(peak);
        let unit = peak / scale.fraction;
        let z = Self::new(self.re / unit, self.im / unit);
        ScaledPower {
            fraction: square(z),
            exponent: 2 * scale.exponent,
        }
    }
}

/// A power can require twice the exponent range of a phasor. Only the final
/// weighted power or input-referred PSD must fit in a binary64.
#[derive(Clone, Copy)]
pub struct ScaledPower {
    fraction: f64,
    exponent: i32,
}

impl From<f64> for ScaledPower {
    fn from(x: f64) -> Self {
        if x == 0. || !x.is_finite() {
            return Self {
                fraction: x,
                exponent: 0,
            };
        }
        let (x, shift) = if x.is_subnormal() {
            (x * (1_u64 << 52) as f64, 52)
        } else {
            (x, 0)
        };
        const EXP: u64 = 0x7ff << 52;
        let bits = x.to_bits();
        Self {
            fraction: f64::from_bits((bits & !EXP) | 1_f64.to_bits()),
            exponent: ((bits & EXP) >> 52) as i32 - 1023 - shift,
        }
    }
}

impl ScaledPower {
    pub fn weighted(self, weight: f64) -> Self {
        let w = Self::from(weight);
        Self {
            fraction: self.fraction * w.fraction,
            exponent: self.exponent + w.exponent,
        }
    }

    pub fn ratio(self, denominator: Self) -> f64 {
        Self {
            fraction: self.fraction / denominator.fraction,
            exponent: self.exponent - denominator.exponent,
        }
        .value()
    }

    pub fn is_zero(self) -> bool {
        self.fraction == 0.
    }

    pub fn is_positive_finite(self) -> bool {
        self.fraction > 0. && self.fraction.is_finite()
    }

    pub fn ln(self) -> f64 {
        self.fraction.ln() + f64::from(self.exponent) * std::f64::consts::LN_2
    }

    pub fn value(self) -> f64 {
        if self.exponent == 0 || self.fraction == 0. || !self.fraction.is_finite() {
            return self.fraction;
        }
        let normalized = Self::from(self.fraction);
        let exponent = self.exponent + normalized.exponent;
        let pow2 = |e: i32| f64::from_bits(((e + 1023) as u64) << 52);
        match exponent {
            ..=-1076 => 0_f64.copysign(self.fraction),
            -1075..=-1023 => normalized.fraction * pow2(exponent + 1022) * f64::MIN_POSITIVE,
            -1022..=1023 => normalized.fraction * pow2(exponent),
            _ => f64::INFINITY.copysign(self.fraction),
        }
    }
}

impl AddAssign for Complex64 {
    fn add_assign(&mut self, rhs: Self) {
        self.re += rhs.re;
        self.im += rhs.im;
    }
}

impl SubAssign for Complex64 {
    fn sub_assign(&mut self, rhs: Self) {
        self.re -= rhs.re;
        self.im -= rhs.im;
    }
}

impl Mul for Complex64 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for Complex64 {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        // Scale the denominator before forming its squared magnitude.
        let scale = rhs.re.abs().max(rhs.im.abs());
        let (c, d) = (rhs.re / scale, rhs.im / scale);
        let norm = c * c + d * d;
        let (mut a, mut b) = (self.re / scale, self.im / scale);
        // A numerator can overflow on scaling even when the quotient fits
        // (e.g. MAX / (0.75 + 0.75j)). Halve it before the division in that case.
        let mut restore = 1.;
        if !a.is_finite() || !b.is_finite() {
            a = (self.re * 0.5) / scale;
            b = (self.im * 0.5) / scale;
            restore = 2.;
        }
        Self::new(
            restore * (a * (c / norm) + b * (d / norm)),
            restore * (b * (c / norm) - a * (d / norm)),
        )
    }
}

// Low word of (a*b)*c. Use the same operand order as the frequency stamp.
pub fn product_tail(a: f64, b: f64, c: f64) -> f64 {
    let ab = a * b;
    ab.mul_add(c, -(ab * c)) + a.mul_add(b, -ab) * c
}

// Keep the two quadratures separate through coherent projections and
// residuals. A small branch response can be entirely in the low words.
#[derive(Clone, Copy, Default)]
pub struct ComplexSum {
    hi: Complex64,
    lo: Complex64,
}

impl From<Complex64> for ComplexSum {
    fn from(hi: Complex64) -> Self {
        Self {
            hi,
            lo: Complex64::default(),
        }
    }
}

impl ComplexSum {
    pub fn add(&mut self, z: Complex64) {
        let (re, dr) = crate::linear::two_sum(self.hi.re, z.re);
        let (im, di) = crate::linear::two_sum(self.hi.im, z.im);
        self.hi = Complex64::new(re, im);
        self.lo += Complex64::new(dr, di);
    }

    pub fn add_product(&mut self, a: Complex64, b: Complex64) {
        // Recover product roundoff before the real and imaginary terms cancel.
        for (x, y) in [(a, b.re), (Complex64::new(-a.im, a.re), b.im)] {
            let p = x * y;
            self.add(p);
            self.lo.re += x.re.mul_add(y, -p.re);
            self.lo.im += x.im.mul_add(y, -p.im);
        }
    }

    pub fn add_scaled(&mut self, a: Self, scale: Complex64) {
        self.add_product(a.hi, scale);
        self.add(a.lo * scale);
    }

    /// Re(self * conj(other)), retaining both words through cancellation
    /// between the in-phase and quadrature products.
    pub fn real_inner(self, other: Self) -> f64 {
        let mut sum = Self::default();
        sum.add_scaled(self, other.hi.conj());
        sum.add_scaled(self, other.lo.conj());
        sum.value().re
    }

    pub fn conj(self) -> Self {
        Self {
            hi: self.hi.conj(),
            lo: self.lo.conj(),
        }
    }

    pub fn value(self) -> Complex64 {
        self.hi + self.lo
    }

    // A scalar native noise stream squares differences before weighting.
    // If every word is an integer multiple of 2^-511, every nonzero
    // difference squares to at least MIN_POSITIVE. Four such words below
    // 2^509 leave room for both quadratures in the sum of squares.
    pub fn direct_power_range(&self) -> bool {
        [self.hi.re, self.hi.im, self.lo.re, self.lo.im]
            .into_iter()
            .all(|x| x == 0. || (2_f64.powi(-511 + 52)..2_f64.powi(509)).contains(&x.abs()))
    }

    pub fn difference(self, other: Self) -> Complex64 {
        (self.hi - other.hi) + (self.lo - other.lo)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weighted_quadratures_preserve_subnormal_and_extreme_exponents() {
        for e in [-700, 700] {
            let x = 2_f64.powi(e);
            let z = Complex64::new(x, -x);
            let power = z.power();
            assert_eq!(power.weighted(1. / x).value(), 2. * x);
            assert_eq!(power.weighted(1. / x).weighted(1. / x).value(), 2.);
            assert_eq!(ScaledPower::from(x).ratio(power), 0.5 / x);
        }
        let tiny = f64::from_bits(1);
        let z = Complex64::new(tiny, 0.);
        assert_eq!(
            z.power()
                .weighted(2_f64.powi(1023))
                .weighted(2_f64.powi(51))
                .value(),
            tiny
        );
        assert_eq!(
            Complex64::new(f64::MAX, 0.).power().weighted(0.).value(),
            0.
        );
    }

    #[test]
    fn complex_projection_recovers_product_roundoff_in_both_quadratures() {
        // (1+d)(1-d) rounds to one, so subtracting the unit phasor
        // after ordinary complex multiplication leaves two false zeros.
        let d = 2_f64.powi(-30);
        let mut sum = ComplexSum::from(Complex64::new(-1., 1.));
        sum.add_product(Complex64::new(1. + d, -1. - d), Complex64::new(1. - d, 0.));
        assert_eq!(sum.value(), Complex64::new(-d * d, d * d));
    }

    #[test]
    fn unit_disk_resolves_the_low_bit_of_the_squared_norm() {
        // (1 - 2^-53)^2 + (2^-26)^2 = 1 + 2^-106.
        let x = 1_f64.next_down();
        let y = 2_f64.powi(-26);
        for sign in [-1., 1.] {
            assert!(!Complex64::new(sign * x, y).on_closed_unit_disk());
            assert!(Complex64::new(y.next_down(), sign * x).on_closed_unit_disk());
        }
    }

    #[test]
    fn division_handles_extreme_scales() {
        for scale in [1e-300, 1e300] {
            let z = Complex64::new(0., 2. * scale) / Complex64::new(scale, scale);
            assert_eq!(z, Complex64::new(1., 1.));
        }
        let z = Complex64::new(f64::MAX, 0.) / Complex64::new(0.75, 0.75);
        assert!((z.re / f64::MAX - 2. / 3.).abs() < f64::EPSILON);
        assert_eq!(z.re, -z.im);
    }
}
