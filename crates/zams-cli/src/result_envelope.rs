//! Shared summary for the deck and demo entry points. Legacy command reports
//! have their own stable schemas and exit statuses.
use crate::quoted;
use std::fmt::Write;
use std::process::ExitCode;

#[derive(Default)]
pub(crate) struct Run {
    pub analysis: &'static str,
    pub points: usize,
    pub measurements: crate::measure::Measurements,
    pub coordinates: std::collections::BTreeMap<String, f64>,
    pub results: Vec<(String, f64)>,
}

pub(crate) struct Report {
    pub command: &'static str,
    pub input: Option<String>,
    pub batch: bool,
    pub runs: Vec<Run>,
    pub diagnostics: Vec<String>,
}

impl Report {
    pub fn new(command: &'static str) -> Self {
        Self {
            command,
            input: None,
            batch: false,
            runs: vec![],
            diagnostics: vec![],
        }
    }

    pub fn json(&self) -> String {
        let mut out = format!(
            r#"{{"schema":"zams.result/1","zams_version":"{}","command":{},"inputs":[{}],"effective":{{"batch":{}}},"runs":["#,
            env!("CARGO_PKG_VERSION"),
            quoted(self.command),
            self.input.as_deref().map(quoted).unwrap_or_default(),
            self.batch
        );
        for (index, run) in self.runs.iter().enumerate() {
            if index > 0 {
                out.push(',');
            }
            write!(
                out,
                r#"{{"analysis":{},"points":{},"measurements":{{"#,
                quoted(run.analysis),
                run.points
            )
            .unwrap();
            out.push_str(&run.measurements.json());
            out.push_str(r#"},"coordinates":{"#);
            for (i, (key, value)) in run.coordinates.iter().enumerate() {
                if i != 0 {
                    out.push(',');
                }
                write!(out, "{}:{value}", quoted(key)).unwrap();
            }
            out.push('}');
            if !run.results.is_empty() {
                out.push_str(r#","results":{"#);
                for (i, (key, value)) in run.results.iter().enumerate() {
                    if i != 0 {
                        out.push(',');
                    }
                    let number = if value.is_finite() {
                        value.to_string()
                    } else {
                        "null".into()
                    };
                    write!(out, "{}:{number}", quoted(key)).unwrap();
                }
                out.push('}');
            }
            out.push('}');
        }
        let diagnostics = self
            .diagnostics
            .iter()
            .map(|s| quoted(s))
            .collect::<Vec<_>>()
            .join(",");
        write!(out, r#"],"diagnostics":[{diagnostics}]}}"#).unwrap();
        out
    }

    pub fn summary(&self) -> String {
        let mut text = String::new();
        for run in &self.runs {
            let suffix = if run.points == 1 { "" } else { "s" };
            writeln!(text, "{}  {} point{suffix}", run.analysis, run.points).unwrap();
            for (name, value) in &run.results {
                writeln!(text, "  {name} = {value:.8e}").unwrap();
            }
            for (name, value) in run.measurements.resolved() {
                writeln!(text, "  .meas {name} = {value:.8e}").unwrap();
            }
        }
        text
    }

    pub fn failure(
        &mut self,
        status: Failure,
        err: &dyn std::fmt::Display,
        json: bool,
        out: &mut impl std::io::Write,
    ) -> crate::Result<ExitCode> {
        eprintln!("zams: {err}");
        if json {
            self.diagnostics.push(err.to_string());
            writeln!(out, "{}", self.json())?;
        }
        Ok(ExitCode::from(status as u8))
    }
}

// Success is 0. Existing commands use 1 for general failures and failed checks.
pub(crate) enum Failure {
    Usage = 2,
    Deck = 3,
    Solve = 4,
    Output = 5,
}
