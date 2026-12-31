//! Publish failure artifacts only after the solver returns an error.
use super::{checkpoint::Accepted, LoadedDeck, Result};
use crate::{cli_support::json_number, outcome, publish, quoted};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use zams_solve::{Circuit, FailureCapture, FailureReport, Method, Simulator};

pub(crate) fn destination(value: &str) -> Result<PathBuf> {
    if value == "-" {
        return Err(crate::Exit::Usage.error("failure output requires a file path"));
    }
    crate::cli_support::regular_output_path(Path::new(value)).map_err(outcome::output)
}

pub(crate) struct Outputs {
    report: Option<PathBuf>,
    checkpoint: Option<PathBuf>,
    threads: usize,
    evidence: Option<FailureCapture>,
    accepted: u64,
    t_accepted: f64,
    last: Option<std::result::Result<Accepted, String>>,
}

impl Outputs {
    pub(crate) fn new(
        report: Option<PathBuf>,
        checkpoint: Option<PathBuf>,
        threads: usize,
    ) -> Option<Box<Self>> {
        (report.is_some() || checkpoint.is_some()).then(|| {
            Box::new(Self {
                evidence: report.as_ref().map(|_| FailureCapture::default()),
                report,
                checkpoint,
                threads,
                accepted: 0,
                t_accepted: 0.,
                last: None,
            })
        })
    }

    pub(crate) fn observe(&self, circuit: &mut Circuit) {
        if let Some(capture) = &self.evidence {
            circuit.set_failure_capture(capture);
        }
    }

    pub(super) fn accept(
        &mut self,
        sim: &Simulator,
        deck: &LoadedDeck,
        readings: &[crate::measure::Reading],
    ) {
        self.accepted = sim.stats.accepted;
        self.t_accepted = sim.time;
        if self.checkpoint.is_some() && self.accepted > 0 {
            self.last = Some(Accepted::capture(sim, deck, readings).map_err(|e| e.to_string()));
        }
    }

    pub(crate) fn failure(
        &self,
        error: Box<dyn std::error::Error>,
        sim: Option<&Simulator>,
        method: Option<Method>,
    ) -> Box<dyn std::error::Error> {
        if matches!(
            outcome::classify(error.as_ref()),
            crate::Exit::Exec | crate::Exit::Inconclusive
        ) {
            if let Err(e) = self.publish(&error.to_string(), sim, method) {
                return outcome::output(format!("{error}\nfailure output: {e}"));
            }
        }
        error
    }

    fn publish(&self, reason: &str, sim: Option<&Simulator>, method: Option<Method>) -> Result<()> {
        // Checkpoint replay may reuse the circuit. Freeze the failed attempt first.
        let report = self.evidence.as_ref().map(|capture| {
            let mut r = capture.report();
            r.method = r.method.or(method);
            if let Some(sim) = sim {
                r.dc_stage = Some(sim.circuit.dc_stats().stage);
            }
            r
        });
        let rejected = sim.map_or(0, |s| s.stats.rejected);
        let saved = match (&self.checkpoint, &self.last, sim) {
            (Some(path), Some(Ok(mark)), Some(sim)) => {
                Some(mark.save(sim, path).map_err(|e| e.to_string()))
            }
            (Some(_), Some(Err(e)), _) => Some(Err(e.clone())),
            _ => None,
        };
        let why = match &saved {
            Some(Ok(())) => None,
            Some(Err(e)) => Some(e.as_str()),
            None if self.checkpoint.is_some() => Some("no accepted transient step"),
            None => Some("not requested"),
        };
        if let Some(message) = why.filter(|_| self.checkpoint.is_some()) {
            let _ = writeln!(std::io::stderr(), "checkpoint not written: {message}");
        }
        if let (Some(path), Some(r)) = (&self.report, report) {
            let _ = writeln!(
                std::io::stderr(),
                "forensics solver_threads={}",
                self.threads
            );
            let json = self.json(&r, reason, rejected, why);
            publish::write_atomic_synced(path, json.as_bytes()).map_err(outcome::output)?;
            outcome::artifact(path, path, true).map_err(outcome::output)?;
        }
        saved.transpose().map(drop).map_err(outcome::output)
    }

    fn json(&self, r: &FailureReport, reason: &str, rejected: u64, why: Option<&str>) -> String {
        let phase = if r.method.is_some() {
            "transient"
        } else {
            "dc"
        };
        let method = match r.method {
            None => "null",
            Some(Method::BackwardEuler) => "\"be\"",
            Some(Method::TrBdf2) => "\"trbdf2\"",
            Some(Method::Gear2) => "\"gear\"",
            Some(Method::SpiceTrap | Method::Trapezoidal) => "\"trap\"",
        };
        let number = |x| json_number(Some(x));
        let mut out = format!(
            concat!(
                "{{\"schema\":\"zams.forensics/1\",\"phase\":\"{}\",\"exit_reason\":{},",
                "\"t\":{},\"t_accepted\":{},\"dt\":{},\"accepted_steps\":{},\"rejected_steps\":{},",
                "\"newton_iterations\":{},\"method\":{},\"dc_stage\":{},",
                "\"threads\":{{\"source\":\"stderr\",\"key\":\"solver_threads\"}},",
                "\"limiting\":{},\"clamps\":[{}],\"breakpoint\":{},",
                "\"checkpoint_written\":{},\"checkpoint_reason\":{},\"residuals\":["
            ),
            phase,
            quoted(reason),
            number(r.t),
            number(self.t_accepted),
            number(r.dt),
            self.accepted,
            rejected,
            r.newton_iterations,
            method,
            r.dc_stage
                .map_or_else(|| "null".into(), |stage| stage.to_string()),
            r.limiting,
            crate::cli_support::quoted_list(&r.clamps),
            json_number(r.breakpoint),
            why.is_none(),
            why.map_or_else(|| "null".into(), quoted)
        );
        for (i, row) in r.rows.iter().enumerate() {
            if i != 0 {
                out.push(',');
            }
            write!(
                out,
                r#"{{"equation_index":{},"name":{},"residual":{},"dx":{},"ratio":{}}}"#,
                row.equation_index,
                quoted(&row.name),
                number(row.residual),
                json_number(row.dx),
                number(row.ratio)
            )
            .unwrap();
        }
        out.push_str("]}\n");
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cosim_config::reader::Json;

    #[test]
    fn escaped_failure_strings_and_nonfinite_evidence_are_valid_json() {
        let output = Outputs::new(Some("report".into()), None, 4).unwrap();
        let name = "i(rail\"a\\b\tΩ)";
        let reason = "line one\nline two\u{1}";
        let report = FailureReport {
            t: f64::INFINITY,
            rows: vec![zams_solve::FailureRow {
                equation_index: 17,
                name: name.into(),
                residual: f64::NAN,
                dx: Some(f64::NEG_INFINITY),
                ratio: f64::INFINITY,
            }],
            ..Default::default()
        };
        let text = output.json(&report, reason, 0, Some(reason));
        let mut reader = Json::new(&text, "forensics");
        reader.skip_value(8).unwrap();
        assert!(reader.rest().is_empty());
        assert!(text.contains(&quoted(name)));
        assert!(text.contains(&quoted(reason)));
        assert!(text.contains(r#""dc_stage":null"#));
        assert!(text.contains(r#""residual":null,"dx":null,"ratio":null"#));
    }
}
