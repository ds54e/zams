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

#[cfg(test)]
mod tests {
    use super::*;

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
