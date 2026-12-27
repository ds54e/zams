use super::{array, baseline::Sample, object, optional, quote, Report, Row};
use crate::Result;

pub(super) struct Timing {
    pub baseline_ms: f64,
    pub current_ms: f64,
    pub speedup_pct: f64,
    pub regression_pct: f64,
}

pub(crate) struct Delta<'a> {
    pub workload: &'static str,
    pub name: &'a str,
    pub(super) timing: Option<Timing>,
    pub peak_mv: f64,
    pub rms_mv: f64,
    pub crossing_ps: Option<f64>,
}

// Medians of integer ns samples are multiples of half a nanosecond. Undo
// roundoff in their ms representation, preserving any finer supplied values.
fn half_ns(ms: f64) -> f64 {
    let units = ms * 2e6;
    let nearest = units.round();
    if (units - nearest).abs() <= 2. * f64::EPSILON * units {
        nearest
    } else {
        units
    }
}

impl<'a> Delta<'a> {
    pub(super) fn between(
        workload: &'static str,
        name: &'a str,
        previous: &Sample,
        row: &Row,
        limit: Option<f64>,
    ) -> Result<Self> {
        let timing = match (previous.median_ms, row.wall()) {
            (None, None) => None,
            (Some(a), Some(b)) => {
                let b = b.median;
                let old = half_ns(a);
                let new = half_ns(b);
                let speedup_pct = (old - new) * 100. / new;
                let regression_pct = (new - old) * 100. / old;
                if !speedup_pct.is_finite() || !regression_pct.is_finite() {
                    return Err("non-finite timing delta".into());
                }
                if let Some(max) = limit {
                    if regression_pct > max {
                        return Err(format!("wall time regression {regression_pct}% exceeds --max-regression-pct {max} (median {a} -> {b} ms)").into());
                    }
                }
                Some(Timing {
                    baseline_ms: a,
                    current_ms: b,
                    speedup_pct,
                    regression_pct,
                })
            }
            _ => return Err("missing timing for comparison".into()),
        };
        let accuracy = row.accuracy;
        let crossing_ps = match (previous.crossing_ps, accuracy.crossing_ps) {
            (Some(a), Some(b)) => Some(b - a),
            (None, None) => None,
            _ => return Err("crossing availability changed".into()),
        };
        Ok(Self {
            workload,
            name,
            timing,
            peak_mv: accuracy.peak_mv - previous.peak_mv,
            rms_mv: accuracy.rms_mv - previous.rms_mv,
            crossing_ps,
        })
    }

    fn json(&self, rf: bool) -> String {
        let timed = |metric: fn(&Timing) -> f64| {
            optional(self.timing.as_ref().map(|t| metric(t).to_string()))
        };
        object(&[
            ("workload", quote(self.workload)),
            ("name", quote(self.name)),
            ("baseline_median_ms", timed(|t| t.baseline_ms)),
            ("current_median_ms", timed(|t| t.current_ms)),
            ("speedup_pct", timed(|t| t.speedup_pct)),
            ("regression_pct", timed(|t| t.regression_pct)),
            (
                "max_abs_mv_delta",
                optional((!rf).then(|| self.peak_mv.to_string())),
            ),
            (
                "rms_mv_delta",
                optional((!rf).then(|| self.rms_mv.to_string())),
            ),
            (
                "max_crossing_ps_delta",
                optional(self.crossing_ps.map(|v| v.to_string())),
            ),
        ])
    }
}

impl Report<'_> {
    pub(super) fn max_accuracy_delta_mv(&self) -> f64 {
        self.deltas
            .iter()
            .map(|d| d.peak_mv.abs())
            .fold(0., f64::max)
    }

    pub(super) fn delta_json(&self, path: &str) -> String {
        object(&[
            ("baseline_json", quote(path)),
            (
                "max_regression_pct",
                optional(self.plan.max_regression_pct.map(|v| v.to_string())),
            ),
            (
                "max_accuracy_delta_mv",
                optional((!self.plan.rf()).then(|| self.max_accuracy_delta_mv().to_string())),
            ),
            (
                "rows",
                array(self.deltas.iter().map(|d| d.json(self.plan.rf()))),
            ),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{metrics::Accuracy, Plan};

    fn previous() -> Sample {
        Sample {
            median_ms: Some(8.),
            peak_mv: 3.,
            rms_mv: 2.,
            crossing_ps: Some(1.),
        }
    }

    fn current(ns: &[u64]) -> Row {
        Row {
            wall_ns: ns.to_vec(),
            accuracy: Accuracy {
                peak_mv: 4.,
                rms_mv: 1.5,
                crossing_ps: Some(1.25),
                ..Accuracy::default()
            },
            ..Row::default()
        }
    }

    #[test]
    fn gate_uses_median_wall_time_and_an_inclusive_unrounded_limit() {
        let row = current(&[11_000_000, 9_000_000]);
        let compare = |limit| Delta::between("core", "A", &previous(), &row, limit);
        let d = compare(Some(25.)).unwrap();
        let timing = d.timing.unwrap();
        assert_eq!((timing.baseline_ms, timing.current_ms), (8., 10.));
        assert_eq!((timing.speedup_pct, timing.regression_pct), (-20., 25.));
        assert_eq!((d.peak_mv, d.rms_mv, d.crossing_ps), (1., -0.5, Some(0.25)));
        assert!(compare(Some(24.9999)).is_err());
        assert!(compare(None).is_ok());
        let unchanged = current(&[8_000_000]);
        assert!(Delta::between("core", "A", &previous(), &unchanged, Some(0.)).is_ok());
    }

    #[test]
    fn decimal_boundary_passes_but_one_more_nanosecond_fails() {
        let mut a = previous();
        a.median_ms = Some(1.);
        let compare = |ns| Delta::between("core", "A", &a, &current(&[ns]), Some(5.));
        assert_eq!(
            compare(1_050_000).unwrap().timing.unwrap().regression_pct,
            5.
        );
        assert!(compare(1_050_001).is_err());
        let half_ns = current(&[1_050_000, 1_050_001]);
        assert!(Delta::between("core", "A", &a, &half_ns, Some(5.)).is_err());
        a.median_ms = Some(0.9999998);
        assert!(Delta::between("core", "A", &a, &current(&[1_000_000]), Some(0.)).is_err());
    }

    #[test]
    fn missing_or_nonfinite_comparisons_fail_closed() {
        let mut a = previous();
        let mut b = current(&[]);
        assert!(Delta::between("core", "A", &a, &b, None).is_err());
        b.wall_ns.push(10_000_000);
        a.median_ms = Some(1e-310);
        assert!(Delta::between("core", "A", &a, &b, None).is_err());
        a = previous();
        b.accuracy.crossing_ps = None;
        assert!(Delta::between("core", "A", &a, &b, None).is_err());
    }

    #[test]
    fn fixed_observations_render_the_same_timed_table_and_json() {
        let args = [
            "--zams",
            "sim",
            "--netlist",
            "deck",
            "--presets",
            "cx",
            "--threads",
            "1,4",
            "--baseline-json",
            "previous.json",
            "--max-regression-pct",
            "25",
        ];
        let plan = Plan::parse(args.map(String::from)).unwrap();
        let rows = vec![current(&[4_000_000]), current(&[10_000_000])];
        let deltas = plan
            .cases
            .iter()
            .zip(&rows)
            .map(|(case, row)| {
                Delta::between(
                    "core",
                    &case.name,
                    &previous(),
                    row,
                    plan.max_regression_pct,
                )
                .unwrap()
            })
            .collect();
        let report = Report {
            plan: &plan,
            boards: vec![(plan.signals.clone(), rows)],
            binaries: Default::default(),
            host: vec![],
            deltas,
        };
        let md = report.markdown();
        assert_eq!(report.markdown(), md);
        assert!(md.ends_with("| core | cx-1t | 8.000 | 4.000 | +100.00 | -50.00 | 1.0000 | -0.5000 | 0.2500 |\n\
                              | core | cx-4t | 8.000 | 10.000 | -20.00 | +25.00 | 1.0000 | -0.5000 | 0.2500 |\n"));
        let json = report.json();
        assert_eq!(report.json(), json);
        assert!(json.contains(r#""speedup_pct":100,"regression_pct":-50"#));
        assert!(json.contains(r#""speedup_pct":-20,"regression_pct":25"#));
        assert!(json.contains(r#""max_regression_pct":25,"max_accuracy_delta_mv":1"#));
    }
}
