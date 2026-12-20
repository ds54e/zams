use crate::{
    bridge::Bridge, identifier, standalone, wire, DigitalBackend, Direction, Layout, Machine,
    Result,
};
use std::collections::BTreeSet;
use std::ffi::OsString;
use std::io::{self, BufRead, Write};
use std::path::PathBuf;

pub const PROTOCOL: &str = "ZAMS_COSIM_RUNNER_V1";

const HELP: &str = "Usage: runner --protocol
       runner [--lang sv|veryl] --top TOP [MODE] [SOURCE ...]
  -s TOP              Alias for --top
  --emit-ports        Emit an ANSI module declaration
  --stdio             Read step, outputs, save_state, restore_state HEX, quit (default)
  --event --stop T    Exchange OPEN and DRIVE through tick T
    [--period P] [--a2d INPUT:WIDTH ...] [--d2a OUTPUT:WIDTH ...]
    [--split] [--adc STROBE CODE] [--renew]";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Language {
    Sv,
    Veryl,
}

/// Backend load request. The loader validates source count and supported
/// languages. Without --lang, a Veryl file, manifest or directory selects Veryl.
#[derive(Debug, PartialEq, Eq)]
pub struct Design {
    pub lang: Language,
    pub top: String,
    pub sources: Vec<PathBuf>,
}

fn interface(layout: &Layout, top: &str, out: &mut impl Write) -> Result<()> {
    write!(out, "module {top}(")?;
    for (i, port) in layout.ports.iter().enumerate() {
        if i > 0 {
            write!(out, ", ")?;
        }
        let dir = match port.direction {
            Direction::Input => "input",
            Direction::Output => "output",
        };
        write!(out, "{dir} [{}:0] {}", port.width - 1, port.name)?;
    }
    writeln!(out, "); endmodule")?;
    Ok(())
}

/// Run a backend-specific executable with process arguments and locked stdio.
pub fn run_stdio<B: DigitalBackend>(load: impl Fn(&Design) -> Result<B>) -> Result<()> {
    run(
        std::env::args_os().skip(1),
        io::stdin().lock(),
        io::stdout().lock(),
        load,
    )
}

/// Run with injectable streams. Arguments exclude `argv[0]`. Each factory call
/// must create a pristine instance, including calls made during restore.
pub fn run<B: DigitalBackend>(
    args: impl IntoIterator<Item = impl Into<OsString>>,
    mut input: impl BufRead,
    mut out: impl Write,
    load: impl Fn(&Design) -> Result<B>,
) -> Result<()> {
    let args: Vec<OsString> = args.into_iter().map(Into::into).collect();
    if let [arg] = &args[..] {
        match arg.to_str() {
            Some("--protocol") => return Ok(writeln!(out, "{PROTOCOL}")?),
            Some("--help" | "-h") => return Ok(writeln!(out, "{HELP}")?),
            _ => {}
        }
    }
    let mut sources = Vec::new();
    let mut lang = None;
    let mut top = None;
    let mut mode = None;
    let mut bridge = Bridge::default();
    let mut seen = BTreeSet::new();
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        let Some(flag) = arg.to_str().filter(|s| s.starts_with('-')) else {
            sources.push(PathBuf::from(arg));
            continue;
        };
        let flag = if flag == "-s" { "--top" } else { flag };
        if !matches!(flag, "--a2d" | "--d2a") && !seen.insert(flag) {
            return Err(format!("duplicate option {flag}").into());
        }
        let mut next = || {
            args.next()
                .and_then(|arg| arg.to_str())
                .filter(|s| !s.starts_with('-') && !s.is_empty())
                .ok_or_else(|| format!("missing or invalid value for {flag}"))
        };
        match flag {
            "--top" => top = Some(next()?.to_owned()),
            "--lang" => {
                lang = Some(match next()? {
                    "sv" => Language::Sv,
                    "veryl" => Language::Veryl,
                    _ => return Err("expected --lang sv|veryl".into()),
                })
            }
            "--stdio" | "--event" | "--emit-ports" => {
                if mode.replace(flag).is_some() {
                    return Err("conflicting runner modes".into());
                }
            }
            "--stop" => bridge.stop = Some(wire::decimal(next()?)?),
            "--period" => bridge.period = Some(wire::decimal(next()?)?),
            "--a2d" => bridge.inputs.push(next()?.to_owned()),
            "--d2a" => bridge.outputs.push(next()?.to_owned()),
            "--split" => bridge.split = true,
            "--renew" => bridge.renew = true,
            "--adc" => bridge.adc = Some((next()?.to_owned(), next()?.to_owned())),
            _ => return Err(format!("unknown option {flag}").into()),
        }
    }
    let top = top.ok_or("missing --top")?;
    identifier(&top)?;
    let lang = lang.unwrap_or_else(|| match sources.as_slice() {
        [p] if p.extension().is_some_and(|e| e == "veryl")
            || p.ends_with("Veryl.toml")
            || p.is_dir() =>
        {
            Language::Veryl
        }
        _ => Language::Sv,
    });
    let design = Design { lang, top, sources };
    let mode = mode.unwrap_or("--stdio");
    if mode != "--event" && bridge != Bridge::default() {
        return Err("bridge options require --event".into());
    }
    let backend = load(&design)?;
    match mode {
        "--emit-ports" => interface(&Layout::new(backend.ports())?, &design.top, &mut out),
        "--event" => bridge.run(Machine::new(backend)?, &mut input, &mut out),
        _ => standalone::run(
            Machine::new(backend)?,
            &design,
            || load(&design),
            &mut input,
            &mut out,
        ),
    }
}
