use super::super::Failure;

pub struct GridSnap;
impl GridSnap {
    pub const SKY130: [f64; 2] = [0.01, 0.005];
    pub const SG13G2: [f64; 2] = [0.05, 0.03];
    pub const FREE: f64 = 0.0;

    pub fn validate(axes: &[String], steps: &[f64], bounds: &[(f64, f64)]) -> Result<(), Failure> {
        if axes.is_empty() || axes.len() != steps.len() || axes.len() != bounds.len() {
            return Err(Failure::InvalidAxis);
        }
        for (i, name) in axes.iter().enumerate() {
            let axis = name.rsplit(['.', ':', '/']).next().unwrap();
            let (lo, hi) = bounds[i];
            let h = steps[i];
            if axis.is_empty()
                || axis.eq_ignore_ascii_case("nf")
                || axes[..i].contains(name)
                || !h.is_finite()
                || h < 0.
            {
                return Err(Failure::InvalidAxis);
            }
            if !lo.is_finite()
                || !hi.is_finite()
                || lo > hi
                || (h > 0. && Self::range(lo, hi, h).is_none())
            {
                return Err(Failure::Bounds);
            }
        }
        Ok(())
    }

    fn range(lo: f64, hi: f64, h: f64) -> Option<(f64, f64)> {
        // Compare reconstructed grid coordinates to avoid losing an endpoint to division rounding.
        let mut a = (lo / h).round_ties_even();
        let mut b = (hi / h).round_ties_even();
        if a * h < lo {
            a += 1.;
        }
        if b * h > hi {
            b -= 1.;
        }
        (a <= b && a * h >= lo && b * h <= hi && a.abs().max(b.abs()) < (1u64 << 52) as f64)
            .then_some((a, b))
    }

    /// Requires validated dimensions and bounds. The flag indicates any change.
    pub fn snap(trial: &[f64], steps: &[f64], bounds: &[(f64, f64)]) -> (Vec<f64>, bool) {
        let snapped: Vec<_> = trial
            .iter()
            .zip(steps)
            .zip(bounds)
            .map(|((&x, &h), &(lo, hi))| {
                if h == 0. {
                    return x.clamp(lo, hi);
                }
                let (a, b) = Self::range(lo, hi, h).expect("validated grid");
                let mut k = (x / h).round_ties_even().clamp(a, b);
                loop {
                    let value = k * h;
                    let next = (value / h).round_ties_even().clamp(a, b);
                    if next == k {
                        return value;
                    }
                    k = next;
                }
            })
            .collect();
        let changed = snapped != trial;
        (snapped, changed)
    }
}
pub fn snap(trial: &[f64], steps: &[f64], bounds: &[(f64, f64)]) -> (Vec<f64>, bool) {
    GridSnap::snap(trial, steps, bounds)
}
