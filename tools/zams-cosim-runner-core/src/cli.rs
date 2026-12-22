use crate::{
    bridge::Bridge, identifier, standalone, wire, DigitalBackend, Direction, Layout, Machine,
    Result,
};
use std::collections::BTreeSet;
use std::ffi::OsString;
use std::io::{self, BufRead, Write};
use std::path::PathBuf;

// Share the std-only parser so standalone and Zams resolve nested -f lists
// and command-line definitions identically without a workspace dependency.
#[path = "../../../crates/zams-cli/src/cosim/filelist/parse.rs"]
mod filelist;

pub const PROTOCOL: &str = "ZAMS_COSIM_RUNNER_V1";

const HELP: &str = "Usage: runner --protocol
       runner [--lang sv|veryl|mixed] --top TOP [MODE] [SOURCE ...]
  --engine interp|jit|auto  Execution engine (default auto)
  --sv-source PATH    Repeat for mixed designs with positional Veryl sources
  -f, -F FILE         Ordered SV filelist before explicit SV sources
  -I, --include-dir DIR   Repeat for SV include search paths
  -D, --define NAME[=VALUE]   Repeat for SV macros (default value 1)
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
    Mixed,
}

/// Execution policy. This is deliberately absent from the design identity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Engine {
    Interp,
    Jit,
    Auto,
}

impl Engine {
    pub fn use_jit(self, supported: bool) -> Result<bool> {
        match self {
            Self::Interp => Ok(false),
            Self::Jit if !supported => Err("engine jit is unavailable on this target".into()),
            Self::Jit | Self::Auto => Ok(supported),
        }
    }
}

/// Backend load request. The loader validates source count and supported
/// languages. Without --lang, --sv-source selects mixed, otherwise a single
/// Veryl file, manifest or directory selects Veryl.
#[derive(Debug, PartialEq, Eq)]
pub struct Design {
    pub lang: Language,
    pub engine: Engine,
    pub top: String,
    pub sources: Vec<PathBuf>,
    pub sv_sources: Vec<PathBuf>,
    pub include_dirs: Vec<PathBuf>,
    pub defines: Vec<String>,
}

fn interface(
    ports: &[crate::Port],
    is_real: impl Fn(usize) -> bool,
    top: &str,
    out: &mut impl Write,
) -> Result<()> {
    write!(out, "module {top}(")?;
    for (i, port) in ports.iter().enumerate() {
        if i > 0 {
            write!(out, ", ")?;
        }
        let dir = match port.direction {
            Direction::Input => "input",
            Direction::Output => "output",
        };
        if is_real(i) {
            write!(out, "{dir} real {}", port.name)?;
        } else {
            write!(out, "{dir} [{}:0] {}", port.width - 1, port.name)?;
        }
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
    let (design, mode, bridge) = parse(&args)?;
    if mode != "--event" && bridge != Bridge::default() {
        return Err("bridge options require --event".into());
    }
    let backend = load(&design)?;
    match mode {
        "--emit-ports" => interface(
            &Layout::new(backend.ports())?.ports,
            |_| false,
            &design.top,
            &mut out,
        ),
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

fn parse(args: &[OsString]) -> Result<(Design, &str, Bridge)> {
    let mut sources = Vec::new();
    let mut sv_sources = Vec::new();
    let mut list = None;
    let mut include_dirs = Vec::new();
    let mut defines = Vec::new();
    let mut lang = None;
    let mut engine = Engine::Auto;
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
        let (flag, attached) = match flag {
            "-s" => ("--top", None),
            "-F" => ("-f", None),
            "-I" | "-D" => (flag, None),
            _ if flag.starts_with("-I") || flag.starts_with("-D") => (&flag[..2], Some(&flag[2..])),
            _ => (flag, None),
        };
        if !matches!(
            flag,
            "--a2d" | "--d2a" | "--sv-source" | "-I" | "--include-dir" | "-D" | "--define"
        ) && !seen.insert(flag)
        {
            return Err(format!("duplicate option {flag}").into());
        }
        let mut next = || {
            attached
                .or_else(|| args.next().and_then(|arg| arg.to_str()))
                .filter(|s| !s.starts_with('-') && !s.is_empty())
                .ok_or_else(|| format!("missing or invalid value for {flag}"))
        };
        match flag {
            "-f" => list = Some(filelist::FileList::read(next()?.as_ref())?),
            "-I" | "--include-dir" => include_dirs.push(PathBuf::from(next()?)),
            "-D" | "--define" => {
                let value = next()?;
                filelist::validate_define(value)?;
                defines.push(value.to_owned());
            }
            "--top" => top = Some(next()?.to_owned()),
            "--sv-source" => sv_sources.push(PathBuf::from(next()?)),
            "--engine" => {
                engine = match next()? {
                    "interp" => Engine::Interp,
                    "jit" => Engine::Jit,
                    "auto" => Engine::Auto,
                    _ => return Err("expected --engine interp|jit|auto".into()),
                };
            }
            "--lang" => {
                lang = Some(match next()? {
                    "sv" => Language::Sv,
                    "veryl" => Language::Veryl,
                    "mixed" => Language::Mixed,
                    _ => return Err("expected --lang sv|veryl|mixed".into()),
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
            "--no-a2d" => bridge.no_inputs = true,
            "--no-d2a" => bridge.no_outputs = true,
            "--split" => bridge.split = true,
            "--renew" => bridge.renew = true,
            "--adc" => bridge.adc = Some((next()?.to_owned(), next()?.to_owned())),
            _ => return Err(format!("unknown option {flag}").into()),
        }
    }
    let top = top.ok_or("missing --top")?;
    identifier(&top)?;
    let lang = lang.unwrap_or_else(|| match sources.as_slice() {
        _ if !sv_sources.is_empty() => Language::Mixed,
        [p] if p.extension().is_some_and(|e| e == "veryl")
            || p.ends_with("Veryl.toml")
            || p.is_dir() =>
        {
            if list.is_some() {
                Language::Mixed
            } else {
                Language::Veryl
            }
        }
        _ => Language::Sv,
    });
    if lang != Language::Mixed && !sv_sources.is_empty() {
        return Err("--sv-source requires --lang mixed".into());
    }
    if let Some(list) = list {
        let paths = match lang {
            Language::Veryl => return Err("-f requires SV sources".into()),
            Language::Sv => &mut sources,
            Language::Mixed => &mut sv_sources,
        };
        paths.splice(..0, list.sources);
        include_dirs.splice(..0, list.includes);
        defines.splice(..0, list.defines);
    }
    if lang == Language::Mixed && (sources.is_empty() || sv_sources.is_empty()) {
        return Err("--lang mixed requires a Veryl source and at least one --sv-source".into());
    }
    if lang == Language::Veryl && (!include_dirs.is_empty() || !defines.is_empty()) {
        return Err("SV preprocessing options require SV sources".into());
    }
    let design = Design {
        lang,
        engine,
        top,
        sources,
        sv_sources,
        include_dirs,
        defines,
    };
    let mode = mode.unwrap_or("--stdio");
    Ok((design, mode, bridge))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Protocol {
    V1,
    V2,
}

/// Run a dual-protocol controller. Keep the standalone V1 API and its
/// journal format independent of the default used by the HDL runners.
pub fn run_dual_stdio<B: crate::TypedBackend>(
    load: impl Fn(&Design, Protocol) -> Result<B>,
) -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let mut version = None;
    let mut rest = Vec::new();
    while let Some(arg) = args.next() {
        let selected = match arg.to_str() {
            Some("--protocol-v2") => {
                rest.push(OsString::from("--protocol"));
                Protocol::V2
            }
            Some("--v2") => Protocol::V2,
            Some("--protocol-version") => match args.next().as_deref().and_then(|v| v.to_str()) {
                Some("1") => Protocol::V1,
                Some("2") => Protocol::V2,
                _ => return Err("expected --protocol-version 1|2".into()),
            },
            _ => {
                rest.push(arg);
                continue;
            }
        };
        if version.replace(selected).is_some() {
            return Err("duplicate protocol version".into());
        }
    }

    if version == Some(Protocol::V1) || rest.iter().any(|arg| arg == "--emit-ports") {
        if version.is_none() && std::env::var_os("ZAMS_COSIM_PORTS_PROTOCOL").is_some() {
            println!("// {}", crate::PROTOCOL_V2);
        }
        if version == Some(Protocol::V1) {
            return run(rest, io::stdin().lock(), io::stdout().lock(), |design| {
                load(design, Protocol::V1)
            });
        }
        let (design, _, bridge) = parse(&rest)?;
        if bridge != Bridge::default() {
            return Err("bridge options require --event".into());
        }
        // Discover the same typed interface that will execute the design.
        let backend = load(&design, Protocol::V2)?;
        let mut names = BTreeSet::new();
        for port in backend.ports() {
            identifier(&port.name)?;
            if port.width == 0 || !names.insert(&port.name) {
                return Err(format!("invalid or duplicate port {}", port.name).into());
            }
        }
        return interface(
            backend.ports(),
            |pin| backend.is_real(pin),
            &design.top,
            &mut io::stdout().lock(),
        );
    }
    if let [arg] = rest.as_slice() {
        if arg == "--protocol" {
            println!("{}", crate::PROTOCOL_V2);
            return Ok(());
        }
        if arg == "--help" || arg == "-h" {
            println!(
                "Usage: runner [--protocol | --protocol-v2]
       runner [--protocol-version 1|2] --top TOP [--stdio | --event | --emit-ports] [SOURCE ...]
  --v2                Use host-scheduled V2 frames (default)
  --a2d SPEC          Bind an input in Sense order (repeatable)
  --no-a2d            Bind zero inputs in Sense order
  --d2a SPEC          Bind an output in Drive order (repeatable)
  --no-d2a            Bind zero outputs in Drive order
                      SPEC is PORT:WIDTH, PORT:real or G,I:norton_net
  --split             Append logic captures before and after input delivery
  --protocol-version 1 --help   Show V1 event and standalone options"
            );
            return Ok(());
        }
    }
    let (design, _, mut bridge) = parse(&rest)?;
    let inputs = std::mem::take(&mut bridge.inputs);
    let outputs = std::mem::take(&mut bridge.outputs);
    let split = std::mem::take(&mut bridge.split);
    let no_inputs = std::mem::take(&mut bridge.no_inputs);
    let no_outputs = std::mem::take(&mut bridge.no_outputs);
    if no_inputs && !inputs.is_empty() {
        return Err("conflicting --no-a2d and --a2d options".into());
    }
    if no_outputs && !outputs.is_empty() {
        return Err("conflicting --no-d2a and --d2a options".into());
    }
    if bridge != Bridge::default() {
        return Err("V1 event options require --protocol-version 1".into());
    }
    let input_specs = if no_inputs {
        Some(&[][..])
    } else if inputs.is_empty() {
        None
    } else {
        Some(inputs.as_slice())
    };
    let output_specs = if no_outputs {
        Some(&[][..])
    } else if outputs.is_empty() {
        None
    } else {
        Some(outputs.as_slice())
    };
    crate::typed::run(
        load(&design, Protocol::V2)?,
        input_specs,
        output_specs,
        split,
    )
}
