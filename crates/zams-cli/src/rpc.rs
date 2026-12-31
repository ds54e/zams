use crate::{analysis, outcome, Exit, Result};
use std::io::{self, Write};
use zams_cli::rpc_core::RpcServer;

const HELP: &str = "Usage: zams rpc --stdio [--threads auto|N] [--json]
Serve stateful JSON-RPC 2.0 over stdin and stdout until EOF.
Send one request or batch per line. Start with session.open, then
session.load_deck and sim.run. Replies are flushed after each line.
  --threads auto|N  Session workers (1 through 256, default 1, auto up to 8).
  --json            Report CLI errors as zams.result/3 before startup.
                    An active stream contains only JSON-RPC replies.";

// Validate everything before taking the result stream from main.
pub fn prepare(args: &[String], mut out: impl Write) -> Result<Option<usize>> {
    if matches!(args, [flag] if crate::help::is_help(flag)) {
        writeln!(out, "{HELP}")?;
        return Ok(None);
    }
    let mut stdio = false;
    let mut workers = None;
    let mut args = args.iter();
    while let Some(flag) = args.next() {
        match flag.as_str() {
            "--stdio" if !stdio => stdio = true,
            "--threads" if workers.is_none() => {
                let value = args
                    .next()
                    .ok_or_else(|| Exit::Usage.error("missing --threads value"))?;
                workers = Some(analysis::worker_count(flag, value)?);
            }
            "--stdio" | "--threads" => return Err(Exit::Usage.error(format!("duplicate {flag}"))),
            _ => return Err(Exit::Usage.error(format!("unknown option {flag}"))),
        }
    }
    if !stdio {
        return Err(Exit::Usage.error("zams rpc requires --stdio"));
    }
    if outcome::json() && !outcome::report().json_files.is_empty() {
        return Err(Exit::Usage.error("rpc --stdio does not accept output files"));
    }
    Ok(Some(workers.unwrap_or(1)))
}

pub fn serve(stream: impl Write, workers: usize) -> Result<Exit> {
    outcome::phase(Exit::Output);
    let mut server = RpcServer::with_default_workers(workers);
    server.serve(io::stdin().lock(), stream)?;
    Ok(if server.has_invalid_deck() {
        Exit::Input
    } else {
        Exit::Ok
    })
}

#[test]
fn help_lists_stdio_and_worker_options() {
    let mut out = Vec::new();
    assert_eq!(prepare(&["--help".into()], &mut out).unwrap(), None);
    let help = String::from_utf8(out).unwrap();
    assert!(help.starts_with("Usage: zams rpc --stdio [--threads auto|N] [--json]"));
    assert!(help.contains("JSON-RPC 2.0"));
}

#[test]
fn unavailable_engine_fails_closed() {
    for flags in [
        &[][..],
        &["--threads", "2"],
        &["--stdio", "--threads"],
        &["--stdio", "--threads", "0"],
        &["--stdio", "--threads", "257"],
        &["--stdio", "--threads", "1.5"],
        &["--stdio", "--threads", "1", "--threads", "4"],
        &["--stdio", "--stdio"],
        &["--stdio", "--no-such-option"],
    ] {
        let args: Vec<_> = flags.iter().map(|s| s.to_string()).collect();
        let mut out = Vec::new();
        let error = prepare(&args, &mut out).unwrap_err();
        assert_eq!(crate::outcome::classify(error.as_ref()), Exit::Usage);
        assert!(out.is_empty());
    }
}

#[test]
fn cli_workers_default_only_session_opens_without_a_count() {
    assert_eq!(prepare(&["--stdio".into()], io::sink()).unwrap(), Some(1));
    for count in ["auto", "1", "21", "256"] {
        let args = ["--stdio", "--threads", count].map(String::from);
        let workers = prepare(&args, io::sink()).unwrap().unwrap();
        assert_eq!(workers, analysis::worker_count("--threads", count).unwrap());
    }
}
