use super::{
    delta::Delta, json::Json, Adapter, Case, MeasurementOrigin, Plan, Provenance, Row, Signals,
    SCHEMA,
};
use crate::Result;
use std::{collections::BTreeMap, fs};

pub(super) struct Sample {
    pub median_ms: Option<f64>,
    pub peak_mv: f64,
    pub rms_mv: f64,
    pub crossing_ps: Option<f64>,
}

// Validate the full key set before launching any children. Store each deck's
// samples in the current case order, independent of the baseline's row order.
pub(crate) struct Baseline(BTreeMap<&'static str, Vec<Sample>>);

impl Baseline {
    pub fn load(plan: &Plan, jobs: &[Signals]) -> Result<Option<Self>> {
        let Some(path) = &plan.baseline_json else {
            return Ok(None);
        };
        let text = fs::read_to_string(path).map_err(|e| format!("reading baseline {path}: {e}"))?;
        Self::parse(&text, plan, jobs)
            .map(Some)
            .map_err(|e| format!("baseline {path}: {e}").into())
    }

    fn parse(text: &str, plan: &Plan, jobs: &[Signals]) -> Result<Self> {
        let doc = Json::parse(text)?;
        if doc.string("schema")? != SCHEMA {
            return Err(format!("expected schema {SCHEMA}").into());
        }
        if doc.string("reference")? != plan.cases[plan.reference].name {
            return Err("reference case mismatch".into());
        }
        if doc.get("profile")? != &Json::Bool(plan.profile) {
            return Err("profiling mismatch".into());
        }
        let bits = plan
            .signals
            .bits
            .iter()
            .cloned()
            .map(Json::String)
            .collect();
        if doc.get("bits")? != &Json::Array(bits)
            || doc.get("code")? != &nullable(plan.signals.code.as_deref())
        {
            return Err("digital signals mismatch".into());
        }
        let Json::Array(results) = doc.get("results")? else {
            return Err("expected results array".into());
        };
        let mut rows = BTreeMap::new();
        for row in results {
            let key = (row.string("workload")?, row.string("name")?);
            if rows.insert(key, row).is_some() {
                return Err(format!("duplicate workload {} case {}", key.0, key.1).into());
            }
        }
        let mut decks = BTreeMap::new();
        for signals in jobs {
            let workload = signals.workload.spec().0;
            let mut samples = Vec::new();
            for case in &plan.cases {
                let name = &case.name;
                let row = rows
                    .remove(&(workload, name.as_str()))
                    .ok_or_else(|| format!("missing workload {workload} case {name}"))?;
                let sample = Sample::read(row, signals, case)
                    .map_err(|e| format!("{workload} {name}: {e}"))?;
                samples.push(sample);
            }
            decks.insert(workload, samples);
        }
        if let Some(((workload, name), _)) = rows.first_key_value() {
            return Err(format!("unexpected workload {workload} case {name}").into());
        }
        if doc.string("suite")? != plan.suite {
            return Err("suite mismatch".into());
        }
        Ok(Self(decks))
    }

    pub fn compare<'a>(
        &self,
        plan: &'a Plan,
        workload: &'static str,
        rows: &[Row],
    ) -> Result<Vec<Delta<'a>>> {
        let previous = self.0.get(workload).ok_or("missing baseline workload")?;
        plan.cases
            .iter()
            .zip(previous)
            .zip(rows)
            .map(|((case, a), b)| {
                let name = case.name.as_str();
                Delta::between(workload, name, a, b, plan.max_regression_pct)
                    .map_err(|e| format!("{workload} FAIL: {name}: {e}").into())
            })
            .collect()
    }
}

fn nullable(s: Option<&str>) -> Json {
    s.map_or(Json::Null, |v| Json::String(v.to_owned()))
}

impl Sample {
    fn read(row: &Json, signals: &Signals, case: &Case) -> Result<Self> {
        // Legacy reports have no provenance. A labelled quote is never a
        // measured baseline, even if copied into results with a PASS field.
        let provenance = match row.get("provenance") {
            Ok(Json::Null) | Err(_) => None,
            Ok(value) => Some(Provenance::read(value)?),
        };
        if provenance
            .as_ref()
            .is_some_and(|p| p.origin != MeasurementOrigin::MeasuredLocal)
        {
            return Err("published quotes cannot be baseline results".into());
        }
        if matches!(
            case.adapter,
            Adapter::Ngspice(crate::plan::Ngspice::Pre48, _)
        ) && provenance
            .as_ref()
            .and_then(|p| p.engine_commit.as_ref())
            .is_none()
        {
            return Err("missing pre48 baseline commit".into());
        }
        let (adapter, mode) = case.adapter.description();
        if row.string("adapter")? != adapter
            || row.get("mode")? != &nullable(mode)
            || row.number("threads")? != case.threads as f64
        {
            return Err("adapter, mode or thread count mismatch".into());
        }
        let rf = signals.workload.rf();
        let threshold = if rf {
            Json::Null
        } else {
            Json::Number(signals.threshold)
        };
        if row.string("probe")? != signals.probe || row.get("threshold_v")? != &threshold {
            return Err("probe or threshold mismatch".into());
        }
        if let Some(hash) = &signals.deck_sha256 {
            if row.string("deck_sha256")? != hash {
                return Err("deck SHA-256 mismatch".into());
            }
        }
        if let Some(hash) = &signals.reference_sha256 {
            if row.get("accuracy_reference")?.string("deck_sha256")? != hash {
                return Err("tight cx deck SHA-256 mismatch".into());
            }
        }
        if row.string("accuracy_gate")? != "PASS" {
            return Err("expected passing accuracy gate".into());
        }
        let median_ms = match (&case.adapter, row.get("wall_ms")?) {
            (Adapter::Import, Json::Null) => None,
            (Adapter::Import, _) => return Err("unexpected timing for import".into()),
            (_, Json::Null) => return Err("missing wall_ms for timed case".into()),
            (_, wall) => {
                let median = wall.number("median")?;
                if median <= 0. {
                    return Err("expected positive wall_ms median".into());
                }
                Some(median)
            }
        };
        let accuracy = row.get("accuracy")?;
        if rf {
            if accuracy.number("frequencies")? != crate::k7::POINTS as f64
                || accuracy.number("start_hz")? != crate::k7::START_HZ
                || accuracy.number("stop_hz")? != crate::k7::STOP_HZ
                || accuracy.string("scale")? != "log"
                || accuracy.number("columns")?
                    != crate::k7::rf_columns(signals.workload).len() as f64
            {
                return Err("SP grid or columns changed".into());
            }
            return Ok(Self {
                median_ms,
                peak_mv: 0.,
                rms_mv: 0.,
                crossing_ps: None,
            });
        }
        if let crate::Workload::K7c(_, mode) = signals.workload {
            let args = mode
                .args()
                .iter()
                .map(|arg| Json::String(arg.to_string()))
                .collect();
            if row.get("noise_args")? != &Json::Array(args) {
                return Err("transient noise settings changed".into());
            }
        }
        let error = |key| -> Result<f64> {
            let value = accuracy.number(key)?;
            if value < 0. {
                return Err(format!("negative {key}").into());
            }
            Ok(value)
        };
        Ok(Self {
            median_ms,
            peak_mv: error("max_abs_mv")?,
            rms_mv: error("rms_mv")?,
            crossing_ps: match accuracy.get("max_crossing_ps")? {
                Json::Null => None,
                _ => Some(error("max_crossing_ps")?),
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Report;

    #[test]
    fn sparse_lu_changes_only_report_metadata_and_keeps_regression_gates() {
        let args = "--netlist deck --zams sim --presets cx --threads 1 \
                    --ngspice ng --ngspice-modes klu --reference ngspice-klu-1t";
        let mut plan = Plan::parse(args.split_whitespace().map(String::from)).unwrap();
        let rows = |ns| {
            [ns, 8_000_000].map(|n| Row {
                wall_ns: vec![n],
                ..Row::default()
            })
        };
        let render = |plan: &Plan| {
            let report = Report {
                plan,
                boards: vec![(plan.signals.clone(), rows(4_000_000).into())],
                binaries: Default::default(),
                host: vec![],
                deltas: vec![],
            };
            (report.json(), report.markdown())
        };
        let (legacy, header) = render(&plan);
        assert!(!legacy.contains("zams_sparse_lu_mode") && !header.contains("zams_sparse_lu_mode"));
        plan.zams_sparse_lu_mode = Some("cross-stage".into());
        let (cross, md) = render(&plan);
        let field = r#""zams_sparse_lu_mode":"cross-stage","#;
        let line = "- zams_sparse_lu_mode `cross-stage`\n";
        assert!(cross.contains(field) && md.contains(line));
        assert_eq!(cross.replacen(field, "", 1), legacy);
        assert_eq!(md.replacen(line, "", 1), header);

        plan.zams_sparse_lu_mode = Some("stale-lu-gmres".into());
        plan.max_regression_pct = Some(0.);
        for json in [legacy, cross] {
            let baseline = Baseline::parse(&json, &plan, &plan.workloads()).unwrap();
            let deltas = baseline.compare(&plan, "core", &rows(2_000_000)).unwrap();
            assert_eq!(deltas[0].timing.as_ref().unwrap().speedup_pct, 100.);
            assert_eq!(deltas[1].timing.as_ref().unwrap().regression_pct, 0.);
            let Err(err) = baseline.compare(&plan, "core", &rows(4_000_001)) else {
                panic!("missed a one-nanosecond regression");
            };
            assert!(err.to_string().contains("cx-1t: wall time regression"));
        }
    }
}
