mod analysis;
mod batch_plan;
mod cards;
mod characterize;
mod check;
mod check_bin;
mod cli_support;
mod compat;
mod compile;
mod cosim;
mod deck;
mod demo;
mod devices;
#[expect(dead_code, reason = "cosim uses only the harness-driven SV protocol")]
mod digital;
mod emir;
mod expr;
mod four;
#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "the direct SPICE parser is used by frontend comparison tests"
    )
)]
mod front;
mod help;
mod limits;
mod measure;
mod mtline;
mod native;
#[cfg(test)]
#[path = "../tests/support/parser_cases.rs"]
mod parser_cases;
mod pdk;
mod periodic;
mod probe_core;
mod pvt;
mod rc;
mod result_envelope;
mod rf;
mod rows;
mod scaled;
mod sim;
mod soa;
mod source_text;
mod spectre;
mod touchstone;
#[path = "bin/bench/vacask/deck.rs"]
mod vacask_deck;
mod wave;
mod why;

use cli_support::*;
use std::io::{self, Write as _};
use std::process::ExitCode;
// The OP/DC RAW integration test includes main.rs and imports its parent scope.
#[cfg(test)]
pub use std::{collections::BTreeSet, process::Command};
use zams_cli::env_compat::{self, osdi_dir};
use zams_cli::numeric::integer;
use zams_cli::{quote_json as quoted, JSON_V1_PREFIX};
use zams_solve::SpiceDeck;

fn run() -> Result<ExitCode> {
    let mut args = env_compat::arguments().map_err(|message| {
        // Empty operands are rejected before the command parser sees them.
        let mut args = env::args_os().skip(1);
        match args.next().as_deref().and_then(|cmd| cmd.to_str()) {
            Some("mc") if args.any(|arg| arg == "--min-yield") => {
                usage_error(format!("mc --min-yield: {message}").into())
            }
            Some("pdk") if args.next().is_some_and(|sub| sub == "doctor") => {
                // Path validation can fail before doctor gets to parse its flags.
                if args.any(|arg| arg == "--format") && args.next().is_some_and(|v| v == "json") {
                    if let Err(e) = pdk::doctor_error_json(
                        &message,
                        "Check arguments and absolute path overrides, then rerun zams pdk doctor.",
                    ) {
                        return e.into();
                    }
                }
                message.into()
            }
            _ => message.into(),
        }
    })?;
    if let [cmd, path, digest, options @ ..] = args.as_slice() {
        if cmd == "__osdi-probe" && (options.is_empty() || options == ["--text"]) {
            let result = front::ModelRouter::load_libraries_with_diagnostics(
                &[deck::LibraryRequest {
                    path: path.into(),
                    expected: Some(digest.clone()),
                }],
                &Default::default(),
                |_, _| {},
                options.is_empty(),
            );
            if let Err(error) = result {
                writeln!(io::stderr(), "{error}")?;
                return Ok(ExitCode::FAILURE);
            }
            writeln!(
                io::stdout(),
                "\n{}",
                zams_cli::pdk_install::probe_receipt(digest)
            )?;
            return Ok(ExitCode::SUCCESS);
        }
        if cmd == "__pdk-probe" && options.is_empty() {
            pdk::probe(std::path::Path::new(path), digest)?;
            return Ok(ExitCode::SUCCESS);
        }
    }
    if matches!(args.as_slice(), [cmd, flag, topic]
        if cmd == "cosim" && help::is_help(flag) && topic == "map")
    {
        writeln!(io::stdout(), "{}", cosim::help::MAP)?;
        return Ok(ExitCode::SUCCESS);
    }
    if batch_plan::handles(&args) {
        return batch_plan::run(&args);
    }
    help::normalize(&mut args)?;
    if let [cmd, rest @ ..] = args.as_slice() {
        if cmd == "compat" {
            return compat::run(rest);
        }
    }
    if let [cmd, sub, rest @ ..] = args.as_slice() {
        if cmd == "pdk" && sub == "install" {
            if rest.iter().any(|arg| help::is_help(arg)) {
                writeln!(io::stdout(), "{}", help::INSTALL)?;
                return Ok(ExitCode::SUCCESS);
            }
            if rest.first().is_some_and(|s| s.starts_with('-')) {
                let flags = rest.iter().map(String::as_str).collect::<Vec<_>>();
                return Ok(zams_cli::pdk_install::run_install(&flags));
            }
        }
    }
    if let [cmd, mode, flag] = args.as_slice() {
        if cmd == "wave" && matches!(mode.as_str(), "fft" | "four") && help::is_help(flag) {
            writeln!(io::stdout(), "Usage: zams wave {mode} --netlist FILE [OPTIONS]\n       zams wave {mode} FILE.zwf --probe LABEL [OPTIONS]")?;
            analysis::run(mode, vec![flag.clone()])?;
            return Ok(ExitCode::SUCCESS);
        }
    }
    let mut args = grouped(args);
    if args.first().is_some_and(|s| s == "emir") {
        return emir::run(args.split_off(1));
    }
    // Sweep writers reserve stdout before native callbacks are enabled.
    // Keep an independent handle for refusal reports, without re-reading argv.
    let json = args.windows(2).any(|p| p == ["--format", "json"]);
    #[cfg(unix)]
    let report = {
        use std::os::fd::AsFd;
        json.then(|| {
            io::stdout()
                .as_fd()
                .try_clone_to_owned()
                .map(std::fs::File::from)
        })
        .transpose()?
    };
    #[cfg(not(unix))]
    let report = json.then(io::stdout);
    if let Err(e) = dispatch(args) {
        if let (Some(mut out), Some((stability, reason))) =
            (report, orbit_diagnostic(&e.to_string()))
        {
            writeln!(
                out,
                r#"{{{JSON_V1_PREFIX}"columns":[],"rows":[],"stability":"{stability}","reason_code":"{reason}"}}"#
            )?;
        }
        return Err(e);
    }
    Ok(ExitCode::SUCCESS)
}

// Keep the established analysis parsers and command-specific report formats.
// Only normalize the new spellings at the entry point.
fn grouped(mut args: Vec<String>) -> Vec<String> {
    let Some((cmd, rest)) = args.split_first() else {
        return args;
    };
    let sub = rest.first().map(String::as_str).unwrap_or("");
    let target = match (cmd.as_str(), sub) {
        ("mismatch", "dc") => "dcmatch",
        ("mismatch", "ac") => "acmatch",
        ("mismatch", "tran") => "tranmatch",
        ("mismatch", "stb") => "stbmatch",
        ("mismatch", "hb") => "hbmatch",
        ("pdk", "compile" | "check-bin" | "rc") | ("wave", "zoom") => sub,
        // Recorded waveforms still go through the XWF2 query reader.
        ("wave", "four" | "fft") if rest.iter().any(|a| a == "--netlist" || deck_name(a)) => sub,
        _ => "",
    };
    if !target.is_empty() {
        args[0] = target.to_owned();
        args.remove(1);
    } else if let Some((i, mode)) = rest
        .iter()
        .enumerate()
        .find_map(|(i, flag)| help::mode(cmd, flag).map(|mode| (i, mode)))
    {
        args[0] = mode.into();
        args.remove(i + 1);
    }
    if let Some(flag) = args
        .get(1)
        .and_then(|arg| DECK_GRAMMAR.positional(&args[0], arg))
    {
        args.insert(1, flag.into());
    }
    args
}

fn dispatch(args: Vec<String>) -> Result<()> {
    let mut args = args.into_iter();
    match args.next().as_deref() {
        Some("demo") => demo::run(args.as_slice()),
        Some("char") => characterize::run(args.as_slice()),
        Some("mismatch") => {
            if args.as_slice() != ["--help"] {
                return Err("expected mismatch dc|ac|tran|stb|hb (see mismatch --help)".into());
            }
            writeln!(
                io::stdout(),
                "Usage: zams mismatch dc|ac|tran|stb|hb --netlist FILE [OPTIONS]"
            )?;
            Ok(())
        }
        Some("pdk") if matches!(args.as_slice(), [flag] if flag == "--help" || flag == "-h") => {
            writeln!(
                io::stdout(),
                "Usage: zams pdk install|rollback|compile|check-bin|rc|doctor|inspect [OPTIONS]
       zams pdk compile FILE.vams [--cache-dir DIR] [--top MODULE]
       zams pdk check-bin --netlist FILE --instance NAME [OPTIONS]
       zams pdk rc --netlist FILE.dspf|FILE.spef [OPTIONS]
       zams pdk inspect --osdi FILE [--format csv|json | --json]
{}",
                help::INSTALL
            )?;
            Ok(())
        }
        // Private subprocess interface for the sibling zams-bench binary.
        Some("__bench-vacask") => {
            if args.as_slice().iter().any(|arg| arg.starts_with('-')) {
                return Err("expected benchmark deck and optional model paths".into());
            }
            if args.len() > 2 {
                return Err("unexpected argument after benchmark model".into());
            }
            vacask_deck::emit(&args.next().ok_or("missing deck")?, args.next())
        }
        Some("check") => check::run(args.collect()),
        Some("check-bin") => check_bin::run(args.collect()),
        Some("pdk") => pdk::run(args.collect()),
        Some("compile") => compile::run(args.collect()),
        Some("soa") => soa::run(args.collect()),
        Some(
            cmd @ ("hb" | "four" | "fft" | "dc" | "tf" | "xf" | "pz" | "ac" | "acmatch" | "dcmatch"
            | "hbmatch" | "tranmatch" | "stbmatch" | "sens" | "noise" | "stb" | "sp" | "rf"
            | "mc" | "op" | "gm-id"),
        ) => analysis::run(cmd, args.collect()),
        Some("cosim") => cosim::run(args.collect()),
        Some(cmd @ ("pss" | "pac" | "pnoise")) => periodic::run(cmd, args.collect()),
        Some("rc") => rc::run(args.collect()),
        Some("why") => why::run(args.collect()),
        Some("sim" | "tran") => sim::run(args.collect()),
        Some("wave") => wave::run(args.collect()),
        Some("zoom") => wave::zoom(args.collect()),
        Some("pvt") => pvt::run(args.collect()),
        None => Err("missing subcommand (see --help)".into()),
        Some("--version" | "-V") => {
            writeln!(io::stdout(), "zams {}", env!("CARGO_PKG_VERSION"))?;
            Ok(())
        }
        Some("--help" | "-h") => {
            writeln!(io::stdout(), "{}", help::usage())?;
            Ok(())
        }
        Some(cmd) => Err(help::unknown(cmd).into()),
    }
}

// A CLI process runs one command. Reserve stdout for the result writer
// before any worker can load a native model.
// OSDI display callbacks (and native stdio at process exit) then go to stderr.
#[cfg(unix)]
fn result_output() -> io::Result<std::fs::File> {
    use std::io::Write as _;
    use std::os::fd::{AsFd, AsRawFd};
    unsafe extern "C" {
        fn dup2(oldfd: i32, newfd: i32) -> i32;
    }
    let stdout = io::stdout();
    stdout.lock().flush()?;
    let result = stdout.as_fd().try_clone_to_owned()?;
    // SAFETY: both descriptors are live standard streams. dup2 atomically
    // replaces fd 1 while the owned duplicate keeps the result stream open.
    if unsafe { dup2(io::stderr().as_raw_fd(), stdout.as_raw_fd()) } == -1 {
        return Err(io::Error::last_os_error());
    }
    Ok(result.into())
}

#[cfg(not(unix))]
fn result_output() -> io::Result<io::Stdout> {
    Ok(io::stdout())
}

#[derive(Debug)]
struct UsageError(Box<dyn std::error::Error>);

impl std::fmt::Display for UsageError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}

impl std::error::Error for UsageError {}

fn usage_error(error: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    Box::new(UsageError(error))
}

// Input failures happen before a command can build its normal report.
fn input_error<T>(
    command: &'static str,
    error: Box<dyn std::error::Error>,
    json: bool,
) -> Result<T> {
    if json {
        let mut report = result_envelope::Report::new(command);
        report.diagnostics.push(error.to_string());
        writeln!(io::stdout(), "{}", report.json())?;
    }
    Err(usage_error(error))
}

// Sweep and MC workers cross a string error boundary. Preserve the solver's
// diagnostic code there and keep the ordinary table envelope for JSON.
fn orbit_diagnostic(message: &str) -> Option<(&'static str, &'static str)> {
    if message.contains("[hb_input reason=StabilityUndecidable]")
        || message.contains("UNDECIDABLE growth resolution budget exhausted")
        || message.contains("UNDECIDABLE lambda=")
        || message.contains("PNoise stability is numerically undecidable")
    {
        Some(("UNKNOWN", "StabilityUndecidable"))
    } else if message.contains("unstable orbit in ")
        || message.contains("UNSTABLE lambda=")
        || message.contains("PNoise requires a stable orbit")
    {
        Some(("UNSTABLE", "DRIVEN_ORBIT_UNSTABLE"))
    } else if message.contains("[hb_input reason=NoiseTruncation]")
        || message.contains("HB noise sideband truncation")
    {
        Some(("STABLE", "NoiseTruncation"))
    } else {
        None
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(code) => code,
        Err(e) => {
            if e.downcast_ref::<io::Error>()
                .is_some_and(|err| err.kind() == io::ErrorKind::BrokenPipe)
            {
                return ExitCode::FAILURE;
            }
            // stderr may share the same closed pipe as stdout.
            let _ = writeln!(io::stderr(), "zams: {e}");
            if let Some((stability, _)) = orbit_diagnostic(&e.to_string()) {
                return if stability == "UNSTABLE" {
                    ExitCode::from(4)
                } else {
                    ExitCode::from(5)
                };
            }
            if e.is::<UsageError>() {
                ExitCode::from(2)
            } else {
                ExitCode::FAILURE
            }
        }
    }
}
