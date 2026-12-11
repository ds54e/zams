use crate::AmsError;

#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct SvTick(pub u64);

/// Unsigned 64.64 fixed-point time in kernel ticks.
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct PhysTime(pub u128);

pub const HALF_TICK: u128 = 1u128 << 63;
pub const ONE_TICK: u128 = 1u128 << 64;

impl PhysTime {
    pub const fn at(k: SvTick) -> Self {
        Self::from_tick_and_frac(k.0, 0)
    }

    pub const fn from_tick_and_frac(tick: u64, frac: u64) -> Self {
        Self(((tick as u128) << 64) | frac as u128)
    }

    /// Convenience conversion for small offsets. Use integer parts for exact
    /// times beyond the precision of a floating-point timestamp.
    pub fn from_sec(sec: f64, tick_sec: f64) -> Result<Self, AmsError> {
        if !sec.is_finite() || sec < 0.0 || !tick_sec.is_finite() || tick_sec <= 0.0 {
            return Err(AmsError::InvalidTime(
                "expected finite seconds >= 0 and tick_sec > 0",
            ));
        }
        // Use an integral frequency when it exactly describes the supplied
        // tick period. E.g. 5.5e-9 * 1 GHz lands exactly on the half tick.
        let hz = tick_sec.recip().round();
        let ticks = if hz.is_finite() && hz.recip() == tick_sec {
            sec * hz
        } else {
            sec / tick_sec
        };
        if ticks >= ONE_TICK as f64 {
            return Err(AmsError::InvalidTime("time exceeds the 64-bit tick range"));
        }
        Ok(Self((ticks * ONE_TICK as f64) as u128))
    }

    /// Verilog-AMS 2023 §7.3.6 rounds a half tick toward the later slot.
    pub fn tick_rn(self) -> Result<SvTick, AmsError> {
        let whole = (self.0 >> 64) as u64;
        whole
            .checked_add(u64::from(self.0 as u64 >= HALF_TICK as u64))
            .map(SvTick)
            .ok_or(AmsError::InvalidTime("rounded tick exceeds u64::MAX"))
    }

    pub fn diff_sec(self, earlier: Self, tick_sec: f64) -> f64 {
        // Subtract magnitudes before conversion. This also handles intervals
        // crossing the i128 sign bit and spans greater than i128::MAX.
        let seconds = self.0.abs_diff(earlier.0) as f64 * (tick_sec * 5.421010862427522e-20);
        if self < earlier {
            -seconds
        } else {
            seconds
        }
    }

    pub fn slot_upper_bound(k: SvTick) -> Result<Self, AmsError> {
        // Even the upper edge of the last slot fits in unsigned 64.64.
        Ok(Self(Self::at(k).0 + HALF_TICK))
    }

    pub fn slot_lower_bound(k: SvTick) -> Self {
        Self(Self::at(k).0.saturating_sub(HALF_TICK))
    }
}
