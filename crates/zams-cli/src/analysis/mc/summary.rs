//! Exact empirical quantiles require the samples. Keep them only for summary
//! reports, in column vectors private to a worker until the ordered join.
use super::{Result, Table};

pub(super) struct Samples {
    source: Option<Vec<f64>>,
    columns: Vec<Vec<f64>>,
}

impl Samples {
    pub fn new(width: usize) -> Self {
        Self {
            source: None,
            columns: vec![Vec::new(); width],
        }
    }

    pub fn record(&mut self, draw: Option<f64>, values: &[Option<f64>]) {
        if let Some(draw) = draw {
            let column = self.source.get_or_insert_default();
            if draw.is_finite() {
                column.push(draw);
            }
        }
        for (column, value) in self.columns.iter_mut().zip(values) {
            if let Some(value) = value {
                column.push(*value);
            }
        }
    }

    pub fn append(&mut self, other: Self) {
        if let Some(draws) = other.source {
            self.source.get_or_insert_default().extend(draws);
        }
        for (column, values) in self.columns.iter_mut().zip(other.columns) {
            column.extend(values);
        }
    }

    pub fn write(self, table: &mut Table, metrics: &[String], runs: u64) -> Result<()> {
        let source = self.source.map(|values| ("source_value", values));
        let metrics = metrics.iter().map(String::as_str).zip(self.columns);
        let mut fields = Vec::new();
        let mut columns = Vec::new();
        for (name, mut values) in source.into_iter().chain(metrics) {
            for suffix in ["count", "mean", "std", "p05", "p50", "p95", "yield"] {
                let label = format!("{name}_{suffix}");
                columns.push(if !table.json && label.contains([',', '"', '\n', '\r']) {
                    crate::analysis::hb::quoted(&label, false)
                } else {
                    label
                });
            }
            let count = values.len() as f64;
            fields.push(Some(count));
            fields.extend(statistics(&mut values));
            fields.push(Some(count / runs as f64));
        }
        if columns.is_empty() {
            return Err("MC summary requires a scalar output".into());
        }
        table.columns = columns;
        table.numeric_row(fields);
        Ok(())
    }
}

// Sum in trial order with Neumaier compensation. Scaling prevents overflow
// even for opposite signs near MAX. Never add a +0 identity to constant -0.
fn statistics(values: &mut [f64]) -> [Option<f64>; 5] {
    let Some(&first) = values.first() else {
        return [None; 5];
    };
    if values.iter().all(|v| v.to_bits() == first.to_bits()) {
        return [first, 0., first, first, first].map(Some);
    }
    let scale = values.iter().map(|v| v.abs()).fold(0., f64::max);
    let average = |term: &dyn Fn(f64) -> f64| {
        let (mut sum, mut correction) = (0_f64, 0.);
        for &v in values.iter() {
            let x = term(v / scale);
            let next = sum + x;
            correction += if sum.abs() >= x.abs() {
                (sum - next) + x
            } else {
                (x - next) + sum
            };
            sum = next;
        }
        (sum + correction) / values.len() as f64
    };
    let (mean, std) = if scale == 0. {
        (0., 0.)
    } else {
        let mean = average(&|x| x);
        let variance = average(&|x| (x - mean) * (x - mean));
        (mean * scale, variance.sqrt().min(1.) * scale)
    };

    values.sort_unstable_by(f64::total_cmp);
    // Type 7 interpolation. Compute the rank exactly, including for samples
    // whose 5th or 95th percentile is exactly one of the observations.
    let quantile = |percent: u128| {
        let rank = (values.len() - 1) as u128 * percent;
        let i = (rank / 100) as usize;
        let a = values[i];
        if rank.is_multiple_of(100) {
            return a;
        }
        let b = values[i + 1];
        let t = (rank % 100) as f64 / 100.;
        if a == b {
            a
        } else if a.is_sign_negative() != b.is_sign_negative() {
            a * (1. - t) + b * t
        } else {
            a + (b - a) * t
        }
    };
    [mean, std, quantile(5), quantile(50), quantile(95)].map(Some)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_ranks_interpolation_and_empty_columns() {
        let bits = |v: &mut [f64]| statistics(v).map(|x| x.unwrap().to_bits());
        assert_eq!(statistics(&mut []), [None; 5]);
        assert_eq!(
            bits(&mut [20., 0.]),
            [10., 10., 1., 10., 19.].map(f64::to_bits)
        );
        let mut values: Vec<_> = (-10..=10).rev().map(f64::from).collect();
        values[10] = -0.;
        let result = bits(&mut values);
        assert_eq!(&result[2..], &[-9., -0., 9.].map(f64::to_bits));
        let extremes = bits(&mut [f64::MAX, -f64::MAX]);
        assert_eq!(extremes[0], 0_f64.to_bits());
        assert_eq!(extremes[1], f64::MAX.to_bits());
        assert_eq!(extremes[3], 0_f64.to_bits());
    }
}
