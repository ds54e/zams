//! Zams commands, embedded analyses and in-process co-simulation bindings.
extern crate self as zams_cli;

pub mod campaign;
pub mod connect;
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
pub mod source_text;
use zams_api::{clean_canonicalize, spectre_line};
pub mod vams;
pub mod xwf2;

#[cfg(test)]
#[path = "../tests/support/test_dir.rs"]
mod test_dir;

// Crate-relative imports used by the shared V4 runner sources.
use cosim::inproc::{
    layout, wire, wire_v4,
    wire_v4::{CheckpointV4, ProtocolCapabilities, PROTOCOL_V4},
    wire_v4_batch, FrameV4, LogicVector, NortonNet, PortValue,
};
// pdk_install re-exports the same portable_sha.rs used by runner-core.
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

mod analog_fom;
mod analysis;
mod batch_plan;
mod cards;
mod characterize;
mod check;
mod check_bin;
mod cli_support;
#[cfg(test)]
mod command_tests;
mod compat;
mod compile;
pub mod cosim;
mod deck;
mod delta;
mod demo;
mod det_cert;
mod devices;
#[expect(dead_code, reason = "cosim uses only the harness-driven SV protocol")]
mod digital;
mod emir;
mod expr;
mod fork_study;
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
mod inventory;
mod limits;
mod machine;
mod measure;
mod mtline;
mod native;
mod opt;
mod osc;
mod outcome;
mod spectrum;
use outcome::Exit;
#[cfg(test)]
#[path = "../tests/support/parser_cases.rs"]
mod parser_cases;
mod pdk;
mod periodic;
mod personality;
mod power;
mod probe_core;
mod pvt;
mod rc;
mod result_envelope;
mod rf;
mod rom;
mod rows;
mod rpc;
mod scaled;
mod sim;
mod soa;
mod solver_options;
mod spectre;
mod swcap;
mod touchstone;
#[path = "bin/bench/vacask/deck.rs"]
mod vacask_deck;
mod wave;
mod why;
mod yield_signoff;

use cli_support::*;
use command_prelude::{integer, osdi_dir, quoted};
#[cfg(test)]
use std::collections::BTreeSet;
use std::io::{self, Write as _};
use std::process::ExitCode;
use zams_solve::SpiceDeck;

#[cfg(feature = "embedded")]
pub use batch_plan::embedded;

// A positional deck with a transient solver option uses the same
// parser, output validation and publication rules as sim --netlist.
fn transient_preset_alias(args: &mut Vec<String>) {
    let Some(i) = args.iter().position(|a| a != "--json") else {
        return;
    };
    if batch_plan::deck_name(&args[i])
        && args[i + 1..]
            .iter()
            .any(|a| solver_options::positional_sim_option(solver_options::MODE, a))
    {
        args.splice(i..i, ["sim".into(), "--netlist".into()]);
    }
}

fn run(writer: &mut Option<ReservedStdout>) -> Result<ExitCode> {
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
    cards::configure_startup(&mut args).map_err(usage_error)?;
    if personality::detected()
        && !matches!(
            args.first().map(String::as_str),
            Some("pdk" | "__pdk-probe" | "__osdi-probe")
        )
    {
        return personality::dispatch(&args);
    }
    // Accept the dialect switch before a command or positional deck too.
    if args.len() > 1 && args[0] == "--ngspice-compat" {
        args.rotate_left(1);
    }
    // Touchstone step responses own their CSV and collision checks.
    if analysis::passive_step::handles(&args) {
        analysis::passive_step::run(&args)?;
        return Ok(ExitCode::SUCCESS);
    }
    // cert owns --out, including when the certificate has a .json suffix.
    if det_cert::handles(&args) {
        det_cert::run(args)?;
        return Ok(ExitCode::SUCCESS);
    }
    transient_preset_alias(&mut args);
    machine::prepare(&mut args)?;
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
    // Recognize the shorthand before help normalization drops the deck.
    // Bare zoom --help still redirects to wave zoom.
    if matches!(args.as_slice(), [cmd, arg, ..] if cmd == "zoom" && deck_name(arg)) {
        args.insert(0, "fork".into());
    }
    help::normalize(&mut args)?;
    help::reject_retired(&args)?;
    if let [cmd, rest @ ..] = args.as_slice() {
        if matches!(cmd.as_str(), "pmic" | "aging") {
            return power::run(cmd, rest);
        }
        if cmd == "rpc" {
            if let Some(workers) = rpc::prepare(rest, outcome::stdout())? {
                // Only a valid session takes ownership. Plain stdio needs
                // the same isolation as a stream opened with --json.
                let stream = writer
                    .take()
                    .map_or_else(reserve_stdout, Ok)
                    .map_err(outcome::output)?;
                return Ok(rpc::serve(stream, workers)?.code());
            }
            return Ok(ExitCode::SUCCESS);
        }
        if cmd == "study" {
            if rest
                .first()
                .is_some_and(|s| matches!(s.as_str(), "sim" | "mc" | "pss" | "corner"))
            {
                pvt::run(rest.to_vec())?;
                return Ok(ExitCode::SUCCESS);
            }
            return analysis::campaign::study::run(rest);
        }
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
                let install =
                    zams_cli::pdk_install::prepare_install(&flags).map_err(usage_error)?;
                let path = install().map_err(outcome::input)?;
                if outcome::json() {
                    outcome::field("installed", quoted(&path.to_string_lossy()));
                } else {
                    writeln!(io::stdout(), "{}", path.display()).map_err(outcome::output)?;
                }
                return Ok(ExitCode::SUCCESS);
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
    dispatch(args)?;
    Ok(ExitCode::SUCCESS)
}

// Keep the established analysis parsers and command-specific report formats.
// Only normalize the new spellings at the entry point.
fn grouped(mut args: Vec<String>) -> Vec<String> {
    let Some((cmd, rest)) = args.split_first() else {
        return args;
    };
    let sub = rest.first().map(String::as_str).unwrap_or("");
    if (cmd == "why" && sub == "pex") || (cmd == "check" && check::scope_mode(rest)) {
        return args;
    }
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
    let index = if args[0] == "pss" && args.get(1).is_some_and(|s| s == "--poincare") {
        2
    } else {
        1
    };
    let si = args[0] == "check" && check_si(&args[1..]);
    if let Some(flag) = args
        .get(index)
        .filter(|_| !si)
        .and_then(|arg| DECK_GRAMMAR.positional(&args[0], arg))
    {
        args.insert(index, flag.into());
    }
    args
}

fn dispatch(args: Vec<String>) -> Result<()> {
    let mut args = args.into_iter();
    match args.next().as_deref() {
        Some("demo") => demo::run(args.as_slice()),
        Some("campaign") => analysis::campaign::run(false, args),
        Some("yield" | "six-sigma") => yield_signoff::run(args),
        Some("fork") => fork_study::run(args.as_slice()),
        Some("fom") => analog_fom::run(args.as_slice()),
        Some("swcap") => swcap::run(args),
        Some("char") => characterize::run(args.as_slice()),
        Some("opt") => opt::run(args.as_slice(), outcome::stdout()),
        Some("osc") => osc::run(args.collect()),
        Some("delta") => delta::run(args.as_slice(), outcome::stdout()),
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
                "Usage: zams pdk install|build|rollback|compile|check-bin|rc|doctor|inspect [OPTIONS]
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
            | "eye" | "mc" | "op" | "gm-id"),
        ) => analysis::run(cmd, args.collect()),
        Some("cosim") => cosim::run(args.collect()),
        Some(cmd @ ("pss" | "pac" | "pnoise")) => periodic::run(cmd, args.collect()),
        Some("rc" | "rom" | "reduce") => rom::run(args.collect()),
        Some("why") => why::run(args.collect()),
        Some("sim" | "tran") => sim::run(args.collect()),
        Some("wave") => wave::run(args.collect()),
        Some("zoom") => wave::zoom(args.collect()),
        None => Err("missing subcommand (see --help)".into()),
        Some("--version" | "-V") => {
            writeln!(
                io::stdout(),
                "zams {}",
                zams_cli::json_envelope::PACKAGE_VERSION
            )?;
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
#[cfg(any(unix, windows))]
type ReservedStdout = std::fs::File;

#[cfg(any(unix, windows))]
fn reserve_stdout() -> io::Result<ReservedStdout> {
    #[cfg(unix)]
    use std::os::fd::AsFd;
    #[cfg(windows)]
    use std::os::windows::io::AsHandle;
    let stdout = io::stdout();
    stdout.lock().flush()?;
    #[cfg(unix)]
    let result = stdout.as_fd().try_clone_to_owned()?;
    #[cfg(windows)]
    let result = stdout.as_handle().try_clone_to_owned()?;
    if let Some(redirect) = CLI_PROCESS.get() {
        redirect()?;
    }
    Ok(result.into())
}

#[cfg(not(any(unix, windows)))]
type ReservedStdout = io::Stdout;

#[cfg(not(any(unix, windows)))]
fn reserve_stdout() -> io::Result<ReservedStdout> {
    Ok(io::stdout())
}

fn result_output() -> io::Result<Box<dyn io::Write>> {
    if outcome::json() {
        Ok(Box::new(outcome::stdout()))
    } else {
        Ok(Box::new(reserve_stdout()?))
    }
}

fn usage_error(error: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    if error.is::<outcome::CliError>() || error.is::<outcome::CodedError>() {
        error
    } else {
        Exit::Usage.error(error)
    }
}

fn input_error<T>(_: &'static str, error: Box<dyn std::error::Error>, _: bool) -> Result<T> {
    Err(outcome::input_source(error))
}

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

// Only the executable can redirect process descriptors and re-enter
// itself for a native model probe. Library hosts own their own process.
static CLI_PROCESS: std::sync::OnceLock<fn() -> io::Result<()>> = std::sync::OnceLock::new();

#[doc(hidden)]
pub fn cli_main(redirect_stdout: fn() -> io::Result<()>) -> ExitCode {
    CLI_PROCESS
        .set(redirect_stdout)
        .expect("one CLI invocation per process");
    let mut args: Vec<_> = env::args_os()
        .skip(1)
        .map(|a| a.to_string_lossy().into_owned())
        .collect();
    transient_preset_alias(&mut args);
    let launch = if solver_options::MODE == solver_options::ResolutionMode::CanonicalRev31 {
        env_compat::validate_startup(env::vars_os().map(|(key, _)| key)).map(|()| None)
    } else {
        solver_options::relaunch(&args).map_err(outcome::execution)
    };
    if let Ok(Some(code)) = launch {
        return code;
    }
    let (json, sim_csv) = machine::presentation_mode(&args);
    let (files, reports) = if personality::detected()
        || analysis::passive_step::handles(&args)
        || det_cert::handles(&args)
    {
        (false, Vec::new())
    } else {
        machine::capture_files(&args)
    };
    let threads = args
        .windows(2)
        .find(|p| p[0] == "--threads")
        .and_then(|p| p[1].parse().ok());
    outcome::start(json || files, threads);
    outcome::report().sim_csv = sim_csv;
    outcome::report().json_files = reports;
    let mut writer = if outcome::json() && !sim_csv {
        match reserve_stdout() {
            Ok(w) => Some(w),
            Err(_) => return outcome::Exit::Output.code(),
        }
    } else {
        None
    };
    let command = if batch_plan::handles(&args) {
        "batch"
    } else {
        args.iter()
            .find(|a| *a != "--json")
            .map_or("zams", String::as_str)
    };
    // Error reports can be published even when command parsing fails.
    outcome::report().no_clobber = command == "cosim" && args.iter().any(|a| a == "--no-clobber");
    // Taking the writer transfers the stream permanently, even if RPC
    // unwinds. Until that point it remains available for usage errors.
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        launch?;
        run(&mut writer)
    })) {
        Ok(Ok(code)) => {
            let mut r = outcome::report();
            if code != ExitCode::SUCCESS {
                let exit = (1..=6).find(|&n| ExitCode::from(n) == code).map(i32::from);
                r.exit = r.exit.merge(Exit::from_code(exit));
            }
        }
        Ok(Err(e)) => {
            if !e
                .downcast_ref::<io::Error>()
                .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe)
            {
                let _ = writeln!(io::stderr(), "zams: {e}");
            }
            let mut report = outcome::report();
            if report.record_orbit_error(e.as_ref()) {
                if report.body.is_empty() && matches!(command, "hb" | "pss") {
                    report
                        .body
                        .extend_from_slice(br#"{"runs":[{"columns":[],"rows":[]}]}"#);
                }
            } else {
                report.record_error(e.as_ref());
            }
        }
        Err(_) => {
            outcome::report().internal_failure();
        }
    }
    if outcome::json() && (sim_csv || writer.is_some()) {
        let doc = machine::finish(command, &args);
        if let Some(out) = writer.as_mut().filter(|_| json) {
            if let Err(e) = writeln!(out, "{doc}").and_then(|_| out.flush()) {
                if e.kind() != io::ErrorKind::BrokenPipe {
                    let _ = writeln!(io::stderr(), "zams: {e}");
                }
                return outcome::Exit::Output.code();
            }
        }
    }
    outcome::report().exit.code()
}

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

// Narrow bindings for the integration harnesses and the live OSDI host.
#[doc(hidden)]
pub mod test_support {
    pub use crate::cli_support::Result;

    // Keep ownership of the cleanup path private even when a test edits
    // its copy. Only the guard can remove the directory it created.
    pub struct Scratch(
        pub std::path::PathBuf,
        #[expect(dead_code, reason = "directory guard held until drop")] crate::Scratch,
    );
    impl Scratch {
        pub fn new() -> Result<Self> {
            let dir = crate::Scratch::new()?;
            Ok(Self(dir.0.clone(), dir))
        }
    }

    pub use crate::outcome::Exit;
    pub mod analysis {
        pub use crate::analysis::Table;

        // The standalone OSDI host collects biases with an infallible
        // two-argument observer. The solver also supplies the live circuit.
        pub fn single_dc(
            deck: &crate::deck::LoadedDeck,
            circuit: &mut zams_solve::Circuit,
            resistances: &crate::devices::resistance::Resistances,
            source: &str,
            values: &[f64],
            counters: &mut Option<crate::phase_counters::PhaseCounters>,
            mut observe: impl FnMut(f64, &[f64]),
        ) -> super::Result<()> {
            crate::analysis::single_dc(
                deck,
                circuit,
                resistances,
                source,
                values,
                counters,
                |value, state, _| {
                    observe(value, state);
                    Ok(())
                },
            )
        }

        pub mod op {
            pub use crate::analysis::op::write_raw;
        }
    }
    pub mod deck {
        pub use crate::deck::{load_deck, load_inputs, osdi_instance, DeckPlan, LoadedDeck, Probe};
    }
    pub mod front {
        pub use crate::front::TransientOptions;
    }
    pub mod outcome {
        pub use crate::outcome::{classify, report, start, Outcome};
    }
    pub mod sim {
        pub use crate::sim::{advance, prepare_transient, run, start_transient, Landing};
        pub fn configure_measurements(
            deck: &crate::deck::LoadedDeck,
            circuit: &zams_solve::Circuit,
            stop: f64,
            config: &mut zams_solve::Config,
        ) -> super::Result<()> {
            crate::sim::configure_measurements(deck, circuit, stop, config)?;
            Ok(())
        }

        pub fn has_requests(
            cards: &crate::cards::Cards,
            flags: &std::collections::BTreeMap<String, String>,
        ) -> super::Result<bool> {
            Ok(!crate::sim::control::requests(cards, flags)?
                .requests
                .is_empty())
        }
    }
    pub mod measure {
        pub use crate::measure::start;
    }
    pub mod wave {
        pub mod raw {
            pub use crate::wave::raw::{
                append_raw_plot_atomic, hb_plot, mc_multi_plot, noise_plot, pnoise_plot, pss_plot,
                sp_plot, stb_plot, write_raw_plots_atomic, Encoding, Observable, RawAnalysis,
                RawPlot, Sample, Sweep,
            };
        }
    }
}
