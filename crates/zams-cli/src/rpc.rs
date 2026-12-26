use crate::{Exit, Result};
use std::io::Write;

const HELP: &str = "Usage: zams rpc --stdio [--threads N] [--json]
Reserved Phase 2 stub for stateful JSON-RPC 2.0 over stdin and stdout.
The RPC engine is unavailable. Only -h and --help succeed.
Other invocations exit 2 (usage). --json reports ERROR with exit_code 2.";

pub fn run(args: &[String], mut out: impl Write) -> Result<()> {
    if matches!(args, [flag] if crate::help::is_help(flag)) {
        writeln!(out, "{HELP}")?;
        return Ok(());
    }
    Err(Exit::Usage.error("zams rpc engine wiring is in progress on this build"))
}

#[test]
fn help_lists_stdio_and_worker_options() {
    let mut out = Vec::new();
    run(&["--help".into()], &mut out).unwrap();
    let help = String::from_utf8(out).unwrap();
    assert!(help.starts_with("Usage: zams rpc --stdio [--threads N] [--json]"));
    assert!(help.contains("JSON-RPC 2.0"));
}

#[test]
fn unavailable_engine_fails_closed() {
    let flags = ["--stdio", "--threads", "2"].map(String::from);
    for args in [&[][..], &flags] {
        let mut out = Vec::new();
        let error = run(args, &mut out).unwrap_err();
        assert!(out.is_empty());
        assert_eq!(crate::outcome::classify(error.as_ref()), Exit::Usage);
        assert_eq!(
            error.to_string(),
            "zams rpc engine wiring is in progress on this build"
        );
    }
}
