//! Deck and demo run data for the shared result writer.
use crate::quoted;
use std::fmt::Write;

#[derive(Default)]
pub(crate) struct Run {
    pub analysis: &'static str,
    pub points: usize,
    pub soa: String,
    pub table: crate::analysis::Table,
    pub measurements: crate::measure::Measurements,
    pub coordinates: std::collections::BTreeMap<String, f64>,
    pub results: Vec<(String, f64)>,
}

pub(crate) struct Report {
    pub command: &'static str,
    pub input: Option<String>,
    pub batch: bool,
    pub orbit_solves: usize,
    pub warnings: Vec<String>,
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

pub(crate) fn measurement_diagnostic(
    index: usize,
    coordinates: &std::collections::BTreeMap<String, f64>,
    reason: &str,
) -> String {
    let mut message = format!("run {index}");
    if !coordinates.is_empty() {
        message.push(' ');
        write_numbers(&mut message, coordinates);
    }
    write!(message, ": {reason}").unwrap();
    message
}

impl Report {
    pub fn new(command: &'static str) -> Self {
        Self {
            command,
            input: None,
            batch: false,
            orbit_solves: 0,
            warnings: vec![],
            runs: vec![],
            diagnostics: vec![],
        }
    }

    pub fn json(&self) -> String {
        let mut out = format!(
            r#"{{"zams_version":"{}","command":{},"inputs":[{}],"effective":{{"batch":{}}},"runs":["#,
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
                r#"{{"analysis":{},"points":{},"measurements":["#,
                quoted(run.analysis),
                run.points
            )
            .unwrap();
            // A control loop can record the same name more than once.
            for (i, (name, value)) in run.measurements.json_values().enumerate() {
                if i != 0 {
                    out.push(',');
                }
                write!(out, "[{},{value}]", quoted(name)).unwrap();
            }
            out.push_str(r#"],"coordinates":"#);
            write_numbers(&mut out, &run.coordinates);
            if !run.results.is_empty() {
                out.push_str(r#","results":"#);
                write_numbers(&mut out, run.results.iter().map(|(k, v)| (k, v)));
            }
            if !run.soa.is_empty() {
                write!(out, r#","soa":{}"#, run.soa).unwrap();
            }
            let (columns, rows) = run.table.result();
            if run.table.json && !columns.is_empty() {
                write!(
                    out,
                    r#","columns":[{}],"rows":[{rows}]"#,
                    crate::quoted_list(columns)
                )
                .unwrap();
                if run.analysis == "tran" {
                    // A stdout-only transient retains just the preview samples.
                    write!(out, r#","stream_count":{}"#, run.points).unwrap();
                }
            }
            if run.analysis == "pss" {
                out.push_str(r#","method":"hb""#);
            }
            out.push('}');
        }
        out.push(']');
        if self.orbit_solves > 0 {
            write!(out, r#","orbit_solves":{}"#, self.orbit_solves).unwrap();
        }
        if !self.warnings.is_empty() {
            write!(
                out,
                r#","warnings":[{}]"#,
                crate::quoted_list(&self.warnings)
            )
            .unwrap();
        }
        out.push('}');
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
}
