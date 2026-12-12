//! The wire clock. Map durations and CLI options suffixed with ps stay in ps.
use crate::Result;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Tick {
    Ps,
    Fs100,
    Fs10,
    Fs1,
}

impl Tick {
    pub(super) fn parse(value: &str) -> Result<Self> {
        match value {
            "1ps" => Ok(Self::Ps),
            "100fs" => Ok(Self::Fs100),
            "10fs" => Ok(Self::Fs10),
            "1fs" => Ok(Self::Fs1),
            _ => Err("--tick requires 1ps, 100fs, 10fs or 1fs".into()),
        }
    }

    pub(crate) fn fs(self) -> u64 {
        match self {
            Self::Ps => 1000,
            Self::Fs100 => 100,
            Self::Fs10 => 10,
            Self::Fs1 => 1,
        }
    }

    pub(crate) fn seconds(self) -> f64 {
        match self {
            Self::Ps => crate::PS,
            Self::Fs100 => 1e-13,
            Self::Fs10 => 1e-14,
            Self::Fs1 => 1e-15,
        }
    }

    fn hz(self) -> u64 {
        1_000_000_000_000_000 / self.fs()
    }

    /// Scale the exact binary64 value by the integral tick frequency, then
    /// round once, ties to even. A floating product can create a false tie.
    pub(crate) fn nearest_tick(self, seconds: f64) -> Option<u64> {
        if !seconds.is_finite() || seconds < 0. {
            return None;
        }
        let bits = seconds.abs().to_bits();
        let exponent = (bits >> 52) as u32;
        let shift = (1023_u32 + 52).checked_sub(exponent)?;
        if shift >= 128 {
            return Some(0); // Includes subnormals. The product fits in 103 bits.
        }
        if shift == 0 {
            return None; // Even 2^52 seconds exceeds u64 ticks at 1 ps.
        }
        let mantissa = (bits & ((1 << 52) - 1)) | (1 << 52);
        let product = u128::from(mantissa) * u128::from(self.hz());
        let whole = product >> shift;
        let remainder = product & ((1_u128 << shift) - 1);
        let half = 1_u128 << (shift - 1);
        let up = remainder > half || remainder == half && whole % 2 == 1;
        (whole + u128::from(up)).try_into().ok()
    }

    /// Round to seconds once, as for a decimal .meas time literal.
    pub(crate) fn measure_seconds(self, at: zams_api::PhysTime) -> f64 {
        let ticks = at.0 as f64 / zams_api::ONE_TICK as f64;
        ticks / self.hz() as f64
    }

    pub(crate) fn per_ps(self) -> u64 {
        1000 / self.fs()
    }

    pub(super) fn display(self, ticks: u64) -> String {
        if ticks.is_multiple_of(self.per_ps()) {
            format!("{} ps", ticks / self.per_ps())
        } else {
            format!("{} fs", u128::from(ticks) * u128::from(self.fs()))
        }
    }
}
