//! Binary scaling for intermediate products and ratios outside the f64 range.

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Scaled {
    pub mantissa: f64,
    pub exponent: i32,
}

impl Scaled {
    pub fn new(x: f64) -> Self {
        if x == 0. || !x.is_finite() {
            return Self {
                mantissa: x,
                exponent: 0,
            };
        }
        let bits = x.abs().to_bits();
        let biased = (bits >> 52) as i32;
        let exponent = if biased == 0 {
            -1011 - bits.leading_zeros() as i32
        } else {
            biased - 1023
        };
        Self {
            mantissa: scale(x, -exponent),
            exponent,
        }
    }

    pub fn from_parts(mantissa: f64, exponent: i32) -> Self {
        let mut value = Self::new(mantissa);
        value.exponent += exponent;
        value
    }

    pub fn common_exponent(values: &[Self]) -> i32 {
        values
            .iter()
            .filter(|v| v.mantissa != 0.)
            .map(|v| v.exponent)
            .max()
            .unwrap_or(0)
    }

    pub fn add(self, rhs: Self) -> Self {
        let exponent = Self::common_exponent(&[self, rhs]);
        Self::from_parts(
            self.relative_to(exponent) + rhs.relative_to(exponent),
            exponent,
        )
    }

    pub fn mul(self, rhs: Self) -> Self {
        Self::from_parts(self.mantissa * rhs.mantissa, self.exponent + rhs.exponent)
    }

    pub fn div(self, rhs: Self) -> Self {
        Self::from_parts(self.mantissa / rhs.mantissa, self.exponent - rhs.exponent)
    }

    pub fn relative_to(self, exponent: i32) -> f64 {
        scale(self.mantissa, self.exponent - exponent)
    }

    pub fn value(self) -> f64 {
        self.relative_to(0)
    }
}

// Keep each power of two normal. If the result is subnormal, leave its
// rounding to the last multiplication (the final downshift is at least 54).
pub(crate) fn scale(mut x: f64, mut exponent: i32) -> f64 {
    while exponent > 1023 {
        x *= f64::from_bits(2046 << 52);
        exponent -= 1023;
    }
    while exponent < -1022 {
        x *= f64::from_bits(54 << 52);
        exponent += 969;
    }
    x * f64::from_bits(((1023 + exponent) as u64) << 52)
}
