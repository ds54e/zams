//! Private subprocess fixture for the interpreter and wire regressions.
#[path = "../../src/ast.rs"]
pub mod ast;
pub mod reference;
#[path = "../../src/veryl.rs"]
pub mod veryl;
use ast::PortDir;
use std::{
    env,
    io::{self, BufRead, Write},
    path::PathBuf,
    process::ExitCode,
};
use veryl::{VerylPort, VerylProject};
mod bridge;
use bridge::{harness, Bridge};
use reference::VerylRunner;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn stdio(runner: &mut VerylRunner) -> Result<()> {
    let mut out = io::stdout().lock();
    for line in io::stdin().lock().lines() {
        let line = line?;
        let words: Vec<_> = line.split_whitespace().collect();
        match words.as_slice() {
            ["quit"] => break,
            ["outputs"] => (),
            ["step", pairs @ ..] => {
                let mut changes = Vec::new();
                for pair in pairs {
                    let (key, value) = pair.split_once('=').ok_or("expected INPUT=UINT")?;
                    changes.push((key, value.parse()?));
                }
                runner.step(&changes)?;
            }
            ["save_state"] => {
                write!(out, "state ")?;
                for byte in runner.save_state() {
                    write!(out, "{byte:02x}")?;
                }
                writeln!(out)?;
                out.flush()?;
                continue;
            }
            ["restore_state", hex] => {
                if !hex.is_ascii() || hex.len() % 2 != 0 {
                    return Err("invalid checkpoint hex".into());
                }
                let bytes = (0..hex.len())
                    .step_by(2)
                    .map(|i| u8::from_str_radix(&hex[i..i + 2], 16))
                    .collect::<std::result::Result<Vec<_>, _>>()?;
                runner.restore_state(&bytes)?;
            }
            _ => return Err("invalid command".into()),
        }
        write!(out, "outputs")?;
        for (name, value) in runner.outputs() {
            write!(out, " {name}={value}")?;
        }
        writeln!(out)?;
        out.flush()?;
    }
    Ok(())
}

fn run() -> Result<()> {
    let mut args = env::args_os().skip(1);
    let mut sources = Vec::new();
    let mut emit_ports = false;
    let mut top = None;
    let mut bridge = Bridge::default();
    let mut event = false;
    while let Some(arg) = args.next() {
        let mut next = || {
            args.next()
                .and_then(|s| s.into_string().ok())
                .ok_or("missing or invalid option value")
        };
        match arg.to_str() {
            Some("-s" | "--top") => top = Some(next()?),
            Some("--event") => event = true,
            Some("--stdio") => (),
            Some("--emit-ports") => emit_ports = true,
            Some("--stop") => bridge.stop = Some(next()?.parse()?),
            Some("--period") => bridge.period = Some(next()?.parse()?),
            Some("--a2d") => bridge.inputs.push(next()?),
            Some("--d2a") => bridge.outputs.push(next()?),
            Some("--split") => bridge.split = true,
            Some("--adc") => bridge.adc = Some((next()?, next()?)),
            Some(flag) if flag.starts_with('-') => {
                return Err(format!("unknown option {flag}").into())
            }
            _ => sources.push(PathBuf::from(arg)),
        }
    }
    let top = top.ok_or("missing --top")?;
    if let [ports, wrapper] = sources.as_slice() {
        if top == "zams_cosim_harness" && !event && !emit_ports {
            return harness::run(ports, wrapper);
        }
    }
    let [source] = sources.as_slice() else {
        return Err("expected a single Veryl source or project".into());
    };
    let mut runner = VerylRunner::load(source, &top)?;
    if emit_ports {
        print!("{}", harness::interface(&top, &runner));
        Ok(())
    } else if event {
        bridge.run(&mut runner)
    } else {
        stdio(&mut runner)
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("reference peer: {e}");
            ExitCode::FAILURE
        }
    }
}
