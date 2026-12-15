//! In-process bindings between elaborated Verilog-AMS connectmodules and the solver.
pub mod connect;
pub mod env_compat;
pub mod fst;
pub mod numeric;
pub mod phase_counters;
pub mod replay;
pub mod vams;
pub mod xwf2;

/// First field of a version-one JSON report or standalone telemetry object.
pub const JSON_V1_PREFIX: &str = r#""schema_version":1,"#;

/// Quote a UTF-8 string for the JSON reports emitted by both CLI binaries.
pub fn quote_json(s: &str) -> String {
    use std::fmt::Write as _;
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c < ' ' => write!(out, "\\u{:04x}", c as u32).unwrap(),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}
