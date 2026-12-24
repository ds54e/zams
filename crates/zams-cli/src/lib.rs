//! In-process bindings between elaborated Verilog-AMS connectmodules and the solver.
pub mod campaign;
pub mod connect;
pub mod cosim_config;
pub mod env_compat;
pub mod error_bars;
pub mod fst;
pub mod json_envelope;
#[path = "cosim/map_v4.rs"]
pub mod map_v4;
pub mod numeric;
mod paths;
pub mod pdk_cards;
pub mod pdk_install;
pub mod phase_counters;
pub mod publish;
pub mod rnm_check;
pub mod source_text;
pub mod vams;
pub mod xwf2;

#[cfg(test)]
#[path = "../tests/support/test_dir.rs"]
mod test_dir;

pub use json_envelope::JSON_V1_PREFIX;

/// Quote a UTF-8 string for the JSON reports emitted by both CLI binaries.
pub fn quote_json(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    append_json_string(&mut out, s);
    out
}

/// Append one quoted JSON string without allocating a separate field.
pub fn append_json_string(out: &mut String, s: &str) {
    use std::fmt::Write as _;
    out.push('"');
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
}
