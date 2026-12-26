use crate::{Exit, Result};
use std::io::Write;

const HELP: &str =
    "Usage: zams opt --objective EXPR --param NAME [--sigma N] [--method NAME] [--json]
Reserved Phase 2 stub for gradient-based optimization and 6-sigma targets.
The optimization engine is unavailable. Only -h and --help succeed.
Other invocations exit 2 (usage). --json reports ERROR with exit_code 2.";

pub fn run(args: &[String], mut out: impl Write) -> Result<()> {
    if matches!(args, [flag] if crate::help::is_help(flag)) {
        writeln!(out, "{HELP}")?;
        return Ok(());
    }
    Err(Exit::Usage.error("zams opt engine wiring is in progress on this build"))
}

#[test]
fn help_lists_optimization_flags() {
    let mut out = Vec::new();
    run(&["--help".into()], &mut out).unwrap();
    let help = String::from_utf8(out).unwrap();
    assert!(help.starts_with("Usage: zams opt "));
    for flag in ["--objective", "--param", "--sigma", "--method", "--json"] {
        assert!(help.contains(flag), "missing {flag}");
    }
}

#[test]
fn unavailable_engine_fails_closed() {
    let flags = ["--objective", "gain", "--param", "width", "--sigma", "6"].map(String::from);
    for args in [&[][..], &flags] {
        let mut out = Vec::new();
        let error = run(args, &mut out).unwrap_err();
        assert!(out.is_empty());
        assert_eq!(crate::outcome::classify(error.as_ref()), Exit::Usage);
        assert_eq!(
            error.to_string(),
            "zams opt engine wiring is in progress on this build"
        );
    }
}
