//! In-process bindings between elaborated Verilog-AMS connectmodules and the solver.
pub mod campaign;
pub mod connect;
// The embedded build includes main.rs, which defines its own cosim and Result.
#[cfg(not(feature = "embedded"))]
pub mod cosim {
    pub mod inproc;
}
pub mod cosim_config;
#[doc(hidden)]
pub mod crossing_contract;
pub mod env_compat;
pub mod error_bars;
pub mod fst;
pub mod json_envelope;
#[path = "cosim/map_v4.rs"]
pub mod map_v4;
pub mod mfmc_driver;
pub mod numeric;
#[doc(hidden)]
#[path = "cosim/oscillation.rs"]
pub mod oscillation;
mod paths;
pub mod pdk_cards;
pub mod pdk_install;
pub mod pex_budget;
pub mod phase_counters;
pub mod publish;
pub mod rnm_check;
pub mod rpc_core;
// The embedded command graph already declares the shared scaling helpers.
#[cfg(not(feature = "embedded"))]
mod scaled;
pub mod source_text;
pub mod vams;
pub mod xwf2;

#[cfg(test)]
#[path = "../tests/support/test_dir.rs"]
mod test_dir;

// Crate-relative imports used by the shared V4 runner sources.
#[cfg(not(feature = "embedded"))]
use cosim::inproc::{
    layout, wire, wire_v4,
    wire_v4::{CheckpointV4, ProtocolCapabilities, PROTOCOL_V4},
    wire_v4_batch, FrameV4, LogicVector, NortonNet, PortValue, Result,
};
// pdk_install re-exports the same portable_sha.rs used by runner-core.
#[cfg(not(feature = "embedded"))]
use pdk_install as portable_sha;

pub use json_envelope::JSON_V1_PREFIX;

#[doc(hidden)]
pub mod command_prelude {
    pub use crate::{
        env_compat::{self, osdi_dir},
        numeric::integer,
        quote_json as quoted, source_text, JSON_V1_PREFIX,
    };
}

// The batch reader, analysis planner and samplers share the command crate's
// root namespace. Compile that same graph only for in-process consumers.
#[cfg(feature = "embedded")]
extern crate self as zams_cli;
#[cfg(feature = "embedded")]
include!("main.rs");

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

#[test]
fn cli_help_lists_all_public_modes() {
    // The docs gate compares the transcript byte for byte with the executable.
    // Check discoverability separately, even for modes with their own --help.
    let transcript = include_str!("../../../docs/cli-help.txt");
    for (command, modes) in [
        ("check", "scope si"),
        ("mismatch", "dc ac tran stb hb"),
        ("pdk", "install build rollback compile check-bin rc doctor inspect"),
        ("sp", "step"),
        ("study", "run sim pss mc corner branches pmic rfic center power-fsm trim sram faults equiv report replay"),
        ("wave", "summary query diff zoom find eye meas four fft linearity soa import export"),
        ("why", "pex convergence"),
    ] {
        let marker = format!("=== zams {command} --help (exit=0) ===\n");
        let (_, tail) = transcript.split_once(&marker).expect("missing command help");
        let section = tail.split("\n=== ").next().unwrap();
        let prefix = format!("zams {command} ");
        let listed: std::collections::BTreeSet<_> = section
            .lines()
            .filter_map(|line| {
                if command == "wave" {
                    line.strip_prefix("  ")
                } else {
                    line.trim_start_matches("Usage: ").trim_start().strip_prefix(&prefix)
                }
            })
            .filter_map(|usage| usage.split_ascii_whitespace().next())
            .flat_map(|word| word.split('|'))
            .collect();
        for mode in modes.split_ascii_whitespace() {
            assert!(listed.contains(mode), "zams {command} --help omits {mode}");
        }
    }
}
