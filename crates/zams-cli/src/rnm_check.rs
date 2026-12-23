//! Accuracy gates for paired, equally spaced transistor and RNM recordings.
//! Each time window begins at the load step and ends before the next stimulus.

pub const MAX_RELATIVE_ERROR: f64 = 0.015;

#[derive(Debug, Clone, Copy)]
pub struct Step {
    pub droop: f64,
    pub settling: f64,
}

impl Step {
    /// Settling is the first sample after the last excursion beyond 2% of
    /// the measured droop from the final value. Require a quiet tail.
    pub fn measure(volts: &[f64], period: f64) -> Result<Self, &'static str> {
        if volts.len() < 20
            || !period.is_finite()
            || period <= 0.
            || !volts.iter().all(|v| v.is_finite())
        {
            return Err("invalid step recording");
        }
        let droop = volts[0] - volts.iter().copied().fold(f64::INFINITY, f64::min);
        if !droop.is_finite() || droop <= 0. {
            return Err("missing droop");
        }
        let tail = &volts[volts.len() - volts.len() / 10..];
        let final_v = tail.iter().sum::<f64>() / tail.len() as f64;
        let last = volts
            .iter()
            .rposition(|v| (v - final_v).abs() > 0.02 * droop)
            .ok_or("unresolved step")?;
        if last + 1 > volts.len() - tail.len() {
            return Err("unsettled final value");
        }
        Ok(Self {
            droop,
            settling: (last + 1) as f64 * period,
        })
    }
    pub fn compare(self, model: Self, deadband: f64) -> Result<Self, &'static str> {
        if !deadband.is_finite()
            || deadband < 0.
            || deadband > 0.1 * MAX_RELATIVE_ERROR * self.droop
        {
            return Err("deadband exceeds 10% of droop error budget");
        }
        Ok(Self {
            droop: relative(self.droop, model.droop)?,
            settling: relative(self.settling, model.settling)?,
        })
    }
}

pub fn relative(reference: f64, model: f64) -> Result<f64, &'static str> {
    if !reference.is_finite() || reference <= 0. || !model.is_finite() || model <= 0. {
        return Err("invalid reference or model metric");
    }
    let error = (model - reference).abs() / reference;
    if error > MAX_RELATIVE_ERROR {
        return Err("relative error exceeds 1.5%");
    }
    Ok(error)
}

pub fn frequency(signal: &[f64], period: f64) -> Result<f64, &'static str> {
    if !period.is_finite() || period <= 0. || signal.iter().any(|&x| x != 0. && x != 1.) {
        return Err("invalid clock samples");
    }
    let edges: Vec<_> = signal
        .windows(2)
        .enumerate()
        .filter(|(_, w)| w[0] < w[1])
        .map(|(k, _)| k)
        .collect();
    if edges.len() < 5 {
        return Err("insufficient complete cycles");
    }
    Ok((edges.len() - 1) as f64 / ((edges[edges.len() - 1] - edges[0]) as f64 * period))
}

pub fn sar(reference: &[u8], model: &[u8]) -> Result<(), &'static str> {
    if !reference.windows(2).any(|p| p[0] != p[1]) {
        return Err("missing SAR activity");
    }
    if reference != model {
        return Err("SAR disagreement exceeds 0 LSB");
    }
    Ok(())
}
