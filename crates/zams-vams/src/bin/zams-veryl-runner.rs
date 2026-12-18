//! Standalone native controller and Zams OPEN/DRIVE peer.
use std::{
    env,
    io::{self, BufRead, Write},
    path::PathBuf,
    process::ExitCode,
};
mod bridge;
use bridge::{harness, Bridge};
use zams_vams::VerylRunner;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

const HELP: &str = "Usage: zams-veryl-runner --top MODULE [--stdio] FILE.veryl|Veryl.toml|DIR
  step [INPUT=UINT ...]    Deliver simultaneous inputs and print outputs
  outputs                  Print settled outputs as name=value pairs
  save_state               Print a hex-encoded binary checkpoint
  restore_state HEX        Restore a checkpoint and print outputs
  quit                     Exit
  --emit-ports             Print the port declaration for zams cosim --sv FILE.ports
Zams bridge: -s MODULE --event --stop TICK [--period TICKS]
  [--a2d INPUT:WIDTH ...] [--d2a OUTPUT:WIDTH ...] [--split] [--adc STROBE CODE] FILE.veryl";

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
            _ => return Err("invalid command (see --help)".into()),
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
            Some("-h" | "--help") => {
                println!("{HELP}");
                return Ok(());
            }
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
            eprintln!("zams-veryl-runner: {e}");
            ExitCode::FAILURE
        }
    }
}
