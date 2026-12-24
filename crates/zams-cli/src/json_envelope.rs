//! Shared JSON contract. Existing flat reports retain their v1 wire layouts.
use crate::{cosim_config::reader::Json, pdk_install, quote_json};
use std::num::NonZeroUsize;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// First field of a version-one JSON report or standalone telemetry object.
pub const JSON_V1_PREFIX: &str = r#""schema_version":1,"#;
pub const SCHEMA_VERSION: &str = "zams.envelope/1";
pub const PACKAGE_VERSION: &str = include_str!("../../../VERSION");
const UNITS: &str = r#"{"time":"s","frequency":"Hz","voltage":"V","current":"A","resistance":"ohm","capacitance":"F","inductance":"H","power":"W","temperature":"degC"}"#;

/// Shared fields for flat v1 reports. Preserve command-specific status
/// labels (including why's refusal) and compat's numeric-only schema.
pub fn v1_header(schema: Option<&str>, status: &str) -> String {
    let schema = schema
        .map(|id| format!(r#""schema":{},"#, quote_json(id)))
        .unwrap_or_default();
    format!(r#"{JSON_V1_PREFIX}{schema}"status":{}"#, quote_json(status))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Pass,
    Fail,
    Unknown,
    Inconclusive,
    Error,
}

impl Status {
    pub fn label(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::Fail => "FAIL",
            Self::Unknown => "UNKNOWN",
            Self::Inconclusive => "INCONCLUSIVE",
            Self::Error => "ERROR",
        }
    }
}

pub struct Provenance<'a> {
    pub command: &'a str,
    /// Name and original bytes, so hashing never reopens a possibly changed file.
    pub input: Option<(&'a str, &'a [u8])>,
    pub threads: NonZeroUsize,
    pub deterministic: bool,
}

pub struct Envelope<'a> {
    /// Command-specific schema ID, independent of the envelope version.
    pub schema: &'a str,
    pub status: Status,
    pub provenance: Provenance<'a>,
    /// One object produced by the command's deterministic JSON writer.
    pub payload: &'a str,
}

impl Envelope<'_> {
    pub fn json(&self) -> Result<String> {
        // Preserve the writer's order and number precision, but never splice
        // unchecked text into a report.
        let mut json = Json::new(self.payload, "envelope payload");
        let payload = json.rest();
        json.object(|_, j| j.skip_value(64))?;
        if !json.rest().is_empty() {
            return Err("trailing data after envelope payload".into());
        }
        let p = &self.provenance;
        let input = match p.input {
            Some((name, bytes)) => format!(
                r#"{{"name":{},"sha256":"{}"}}"#,
                quote_json(name),
                pdk_install::hex(&pdk_install::sha256_bytes(bytes))
            ),
            None => "null".into(),
        };
        Ok(format!(
            concat!(
                r#"{{"schema_version":"{}","schema":{},"zams_version":"{}","status":"{}","units":{},"#,
                r#""provenance":{{"command":{},"input":{},"threads":{},"deterministic":{}}},"payload":{}}}"#
            ),
            SCHEMA_VERSION,
            quote_json(self.schema),
            PACKAGE_VERSION,
            self.status.label(),
            UNITS,
            quote_json(p.command),
            input,
            p.threads,
            p.deterministic,
            payload.trim_end()
        ))
    }
}

/// Check both independent version identifiers before decoding a command's
/// payload. The CLI envelope itself has no runner protocol field.
pub fn validate_versions(text: &str, expected_schema: &str) -> Result<()> {
    let mut json = Json::new(text, "JSON envelope");
    let (mut version, mut schema) = (false, false);
    json.object(|key, j| {
        let (seen, expected) = match key {
            "schema_version" => (&mut version, SCHEMA_VERSION),
            "schema" => (&mut schema, expected_schema),
            "protocol_version" => return Err("unexpected protocol_version in JSON envelope".into()),
            _ => return j.skip_value(65),
        };
        if !j.string().is_ok_and(|value| value == expected) {
            return Err(format!("unsupported envelope {key} (expected {expected:?})").into());
        }
        *seen = true;
        Ok(())
    })?;
    if !version || !schema {
        return Err("missing envelope schema_version or command schema".into());
    }
    if !json.rest().is_empty() {
        return Err("trailing data after JSON envelope".into());
    }
    Ok(())
}
