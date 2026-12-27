//! Exact empirical quantiles require the samples. Keep them only for summary
//! reports, in column vectors private to a worker until the ordered join.
use super::{Result, Table};

pub(in crate::analysis) struct Spec {
    pub(super) name: String,
    compare: fn(f64, f64) -> bool,
    pub(super) threshold: f64,
}

impl Spec {
    // Both reliability solvers use a positive margin on the passing side.
    pub(super) fn sign(&self) -> f64 {
        if (self.compare)(0., 1.) {
            -1.
        } else {
            1.
        }
    }

    pub(super) fn sample_margin(&self, value: f64) -> f64 {
        // A draw exactly at an inclusive limit still passes the user's spec.
        if value == self.threshold && (self.compare)(value, self.threshold) {
            f64::MIN_POSITIVE
        } else {
            self.sign() * (value - self.threshold)
        }
    }

    pub fn parse(text: &str) -> Result<Self> {
        let invalid = || format!("invalid --spec {text:?}, expected 'measurement <|<=|>|>= value'");
        let mut parts = text.split_whitespace();
        let name = parts.next().ok_or_else(invalid)?.to_owned();
        let compare: fn(f64, f64) -> bool = match parts.next() {
            Some("<") => |x, limit| x < limit,
            Some("<=") => |x, limit| x <= limit,
            Some(">") => |x, limit| x > limit,
            Some(">=") => |x, limit| x >= limit,
            _ => return Err(invalid().into()),
        };
        let threshold = crate::expr::measurement_scalar(parts.next().ok_or_else(invalid)?)
            .map_err(|e| format!("--spec {text:?}: {e}"))?;
        if parts.next().is_some() {
            return Err(invalid().into());
        }
        Ok(Self {
            name,
            compare,
            threshold,
        })
    }

    pub fn bind(&self, metrics: &mut Vec<String>, nominal: usize, resample: bool) -> Result<Limit> {
        let column = match metrics
            .iter()
            .position(|s| self.name.eq_ignore_ascii_case(s))
        {
            Some(index) => index,
            None if resample => {
                metrics.push(self.name.clone());
                metrics.len() - 1
            }
            None => return Err(format!("unknown --spec measurement {:?}", self.name).into()),
        };
        Ok(Limit {
            column,
            known: column < nominal,
            compare: self.compare,
            threshold: self.threshold,
            passed: 0,
        })
    }
}

#[derive(Clone)]
pub(in crate::analysis) struct Limit {
    column: usize,
    known: bool,
    compare: fn(f64, f64) -> bool,
    threshold: f64,
    passed: u64,
}

impl Limit {
    pub(in crate::analysis) fn axis(&self) -> (usize, f64, f64) {
        (
            self.column,
            self.threshold,
            if (self.compare)(0., 1.) { 1. } else { -1. },
        )
    }
    pub fn passes(&self, values: &[u64]) -> bool {
        self.accepts(f64::from_bits(values[self.column]))
    }
    pub fn accepts(&self, v: f64) -> bool {
        v.is_finite() && (self.compare)(v, self.threshold)
    }
}

pub(super) struct Samples {
    limits: Vec<Limit>,
    joint: u64,
    states: Option<[u64; 5]>,
    unresolved: u64,
    source: Option<Vec<f64>>,
    columns: Vec<Vec<f64>>,
}

impl Samples {
    pub fn new(width: usize, limits: &[Limit], autonomous: bool) -> Self {
        Self {
            limits: limits.to_vec(),
            joint: 0,
            states: autonomous.then_some([0; 5]),
            unresolved: 0,
            source: None,
            columns: vec![Vec::new(); width],
        }
    }

    pub fn observe_columns(&mut self, positions: Option<&[usize]>) {
        for limit in &mut self.limits {
            if !limit.known {
                limit.known = positions.is_none_or(|p| p.contains(&limit.column));
            }
        }
    }

    pub fn record(&mut self, draw: Option<f64>, values: &[Option<f64>]) {
        if let Some(draw) = draw {
            let column = self.source.get_or_insert_default();
            if draw.is_finite() {
                column.push(draw);
            }
        }
        // Score the original trial before dropping missing cells for quantiles.
        // An empty row is a failed solve. No limit can pass on that row.
        let eligible = if let Some(counts) = &mut self.states {
            if let Some(state) = values.get(4).copied().flatten().filter(|v| v.is_finite()) {
                counts[state as usize] += 1;
                state == 0.
            } else {
                false
            }
        } else {
            self.unresolved += u64::from(values.iter().any(|v| v.is_none_or(|x| !x.is_finite())));
            true
        };
        let mut all = eligible;
        for limit in &mut self.limits {
            let pass = eligible
                && values
                    .get(limit.column)
                    .copied()
                    .flatten()
                    .is_some_and(|v| limit.accepts(v));
            limit.passed += u64::from(pass);
            all &= pass;
        }
        self.joint += u64::from(all);
        for (column, value) in self.columns.iter_mut().zip(values) {
            if let Some(value) = value.filter(|v| v.is_finite()) {
                column.push(value);
            }
        }
    }

    pub fn append(&mut self, other: Self) {
        self.unresolved += other.unresolved;
        self.joint += other.joint;
        if let (Some(counts), Some(batch)) = (&mut self.states, other.states) {
            for (count, n) in counts.iter_mut().zip(batch) {
                *count += n;
            }
        }
        for (limit, batch) in self.limits.iter_mut().zip(other.limits) {
            limit.known |= batch.known;
            limit.passed += batch.passed;
        }
        if let Some(draws) = other.source {
            self.source.get_or_insert_default().extend(draws);
        }
        for (column, values) in self.columns.iter_mut().zip(other.columns) {
            column.extend(values);
        }
    }

    pub fn write(
        self,
        table: &mut Table,
        metrics: &[String],
        runs: u64,
        failed: u64,
        min_yield_pct: Option<f64>,
    ) -> Result<u64> {
        if let Some(limit) = self.limits.iter().find(|limit| !limit.known) {
            return Err(format!("unknown --spec measurement {:?}", metrics[limit.column]).into());
        }
        let source = self.source.map(|values| ("source_value", values));
        let metrics = metrics.iter().map(String::as_str).zip(self.columns);
        let mut fields = Vec::new();
        let mut columns = Vec::new();
        for (name, mut values) in source.into_iter().chain(metrics) {
            for suffix in [
                "count",
                "mean",
                "std",
                "p05",
                "p50",
                "p95",
                "finite_fraction",
            ] {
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
        let converged = runs - failed;
        let total = runs as f64;
        for (label, value) in [
            ("trials", total),
            ("converged", converged as f64),
            ("unresolved", self.unresolved as f64),
            ("solver_failures", failed as f64),
            (
                "finite_fraction",
                (converged - self.unresolved) as f64 / total,
            ),
        ] {
            columns.push(label.into());
            fields.push(Some(value));
        }
        if let Some(counts) = self.states {
            for (state, n) in ["ok", "no_start", "wrong_mode", "overdrive", "squegging"]
                .into_iter()
                .zip(counts)
            {
                columns.push(format!("osc_{state}_count"));
                fields.push(Some(n as f64));
            }
        }
        if !self.limits.is_empty() || self.states.is_some() {
            for (i, limit) in self.limits.iter().enumerate() {
                let prefix = format!("spec_{}", i + 1);
                columns.extend([format!("{prefix}_passed"), format!("{prefix}_yield")]);
                fields.extend([Some(limit.passed as f64), Some(limit.passed as f64 / total)]);
            }
            columns.extend(["passed".into(), "yield".into()]);
            fields.extend([Some(self.joint as f64), Some(self.joint as f64 / total)]);
        }
        if let Some(target) = min_yield_pct {
            columns.push("min_yield_pct".into());
            fields.push(Some(target));
        }
        table.columns = columns;
        table.numeric_row(fields);
        Ok(self.joint)
    }
}

// Sum in trial order with Neumaier compensation. Scaling prevents overflow
// even for opposite signs near MAX. Never add a +0 identity to constant -0.
pub(in crate::analysis) fn statistics(values: &mut [f64]) -> [Option<f64>; 5] {
    // Compact in trial order before computing compensated moments.
    let mut count = 0;
    for i in 0..values.len() {
        if values[i].is_finite() {
            values[count] = values[i];
            count += 1;
        }
    }
    let values = &mut values[..count];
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
    fn nonfinite_samples_do_not_poison_statistics() {
        assert_eq!(
            statistics(&mut [20., f64::NAN, f64::INFINITY, 0., f64::NEG_INFINITY]),
            [10., 10., 1., 10., 19.].map(Some)
        );
        assert_eq!(statistics(&mut [f64::NAN, f64::INFINITY]), [None; 5]);
    }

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
