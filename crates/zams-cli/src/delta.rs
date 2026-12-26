use crate::{Exit, Result};
use std::io::Write;

const HELP: &str = "Usage: zams delta <base_deck> <edited_deck> [--threads N] [--json]
Reserved Phase 2 stub for certified incremental ECO re-simulation using Merkle hashes.
The incremental engine is unavailable. Only -h and --help succeed.
Other invocations exit 2 (usage). --json reports ERROR with exit_code 2.";

pub fn run(args: &[String], mut out: impl Write) -> Result<()> {
    if matches!(args, [flag] if crate::help::is_help(flag)) {
        writeln!(out, "{HELP}")?;
        return Ok(());
    }
    Err(Exit::Usage.error("zams delta engine wiring is in progress on this build"))
}

#[test]
fn help_lists_both_decks_and_worker_options() {
    let mut out = Vec::new();
    run(&["--help".into()], &mut out).unwrap();
    let help = String::from_utf8(out).unwrap();
    assert!(help.starts_with("Usage: zams delta <base_deck> <edited_deck> [--threads N] [--json]"));
}

#[test]
fn unavailable_engine_fails_closed() {
    let operands = ["base.sp", "edited.sp", "--threads", "2"].map(String::from);
    for args in [&[][..], &operands] {
        let mut out = Vec::new();
        let error = run(args, &mut out).unwrap_err();
        assert!(out.is_empty());
        assert_eq!(crate::outcome::classify(error.as_ref()), Exit::Usage);
        assert_eq!(
            error.to_string(),
            "zams delta engine wiring is in progress on this build"
        );
    }
}
