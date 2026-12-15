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
    pub(crate) fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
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
pub(crate) fn product_tail(a: f64, b: f64, c: f64) -> f64 {
    let ab = a * b;
    ab.mul_add(c, -(ab * c)) + a.mul_add(b, -ab) * c
}

// Keep the two quadratures separate through coherent projections and
// residuals. A small branch response can be entirely in the low words.
#[derive(Clone, Copy, Default)]
pub(crate) struct ComplexSum {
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

    pub fn conj(self) -> Self {
        Self {
            hi: self.hi.conj(),
            lo: self.lo.conj(),
        }
    }

    pub fn value(self) -> Complex64 {
        self.hi + self.lo
    }

    pub fn difference(self, other: Self) -> Complex64 {
        (self.hi - other.hi) + (self.lo - other.lo)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
