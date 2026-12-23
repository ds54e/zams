//! Shared summary for the deck and demo entry points. Legacy command reports
//! have their own stable schemas and exit statuses.
use crate::quoted;
use std::fmt::Write;
use std::io::Write as _;
use std::process::ExitCode;

#[derive(Default)]
pub(crate) struct Run {
    pub analysis: &'static str,
    pub points: usize,
    pub soa: String,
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

fn write_numbers<'a>(out: &mut String, fields: impl IntoIterator<Item = (&'a String, &'a f64)>) {
    out.push('{');
    for (i, (key, value)) in fields.into_iter().enumerate() {
        if i != 0 {
            out.push(',');
        }
        zams_cli::append_json_string(out, key);
        out.push(':');
        if value.is_finite() {
            write!(out, "{value}").unwrap();
        } else {
            out.push_str("null");
        }
    }
    out.push('}');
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
            zams_cli::json_envelope::PACKAGE_VERSION,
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
            out.push_str(r#"},"coordinates":"#);
            write_numbers(&mut out, &run.coordinates);
            if !run.soa.is_empty() {
                write!(out, r#","soa":{}"#, run.soa).unwrap();
            }
            if !run.results.is_empty() {
                out.push_str(r#","results":"#);
                write_numbers(&mut out, run.results.iter().map(|(k, v)| (k, v)));
            }
            out.push('}');
        }
        let diagnostics = crate::quoted_list(&self.diagnostics);
        write!(out, r#"],"diagnostics":[{diagnostics}]}}"#).unwrap();
        out
    }

    pub fn summary(&self) -> String {
        let mut text = String::new();
        for run in &self.runs {
            let suffix = if run.points == 1 { "" } else { "s" };
            writeln!(text, "{}  {} point{suffix}", run.analysis, run.points).unwrap();
            if !run.soa.is_empty() {
                writeln!(text, "  SOA {}", run.soa).unwrap();
            }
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
        let _ = writeln!(std::io::stderr(), "zams: {err}");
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
