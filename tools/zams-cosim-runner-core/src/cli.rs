use crate::Direction;
use crate::{identifier, standalone, Machine, Result};
#[derive(Default, PartialEq)]
pub(super) struct Bridge {
    pub(super) inputs: Vec<String>,
    pub(super) outputs: Vec<String>,
    pub(super) split: bool,
    pub(super) multi_island: bool,
    pub(super) no_inputs: bool,
    pub(super) no_outputs: bool,
}
use std::collections::BTreeSet;
use std::ffi::OsString;
use std::io::{self, Write};
use std::path::PathBuf;

// Share the std-only parser so standalone and Zams resolve nested -f lists
// and command-line definitions identically without a workspace dependency.
#[path = "../../../crates/zams-cli/src/cosim/filelist/parse.rs"]
mod filelist;

pub const PROTOCOL: &str = crate::layout::VERSION;
pub(super) const HELP: &str =
    "Usage: runner --protocol | --top TOP [--stdio | --standalone | --emit-ports] [SOURCE ...]
  -h, --help        Show usage
  -V, --version     Show runner version
  -s, --top TOP     Select the top module
  -I, --include-dir DIR   Add an SV include path
  -D, --define NAME[=VALUE]   Define an SV macro
  -f, -F FILE       Read an SV file list
  --lang sv|veryl|mixed   Select source language (backend dependent)
  --sv-source FILE  Add an SV source in mixed mode
  --engine interp|jit|auto   Select execution engine
  --no-a2d          Disable inputs
  --no-d2a          Disable outputs
  --quantum-fs N    Tick size (default 1000)
  --a2d SPEC        Bind input in Sense order (repeatable)
  --d2a SPEC        Bind output in Drive order (repeatable)
  --multi-island    Request V4 multi-island delivery (bit 4)
  --observe PATH    Observe a relative RTL path (repeatable)
  --snapshot        Enable sealed state transfers
  --split           Capture logic before and after input delivery";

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
    pub observe: Vec<String>,
    pub snapshot: bool,
    pub engine: Engine,
    pub top: String,
    pub sources: Vec<PathBuf>,
    pub sv_sources: Vec<PathBuf>,
    pub include_dirs: Vec<PathBuf>,
    pub defines: Vec<String>,
}

pub(super) fn interface(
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

pub(super) fn parse(args: &[OsString]) -> Result<(Design, &str, Bridge)> {
    let mut sources = Vec::new();
    let mut sv_sources = Vec::new();
    let mut list = None;
    let mut include_dirs = Vec::new();
    let mut defines = Vec::new();
    let mut lang = None;
    let mut observe = Vec::new();
    let mut snapshot = false;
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
            "--observe"
                | "--a2d"
                | "--d2a"
                | "--sv-source"
                | "-I"
                | "--include-dir"
                | "-D"
                | "--define"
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
            "--observe" => {
                let path = next()?;
                path.split('.').try_for_each(identifier)?;
                observe.push(path.to_owned());
            }
            "--snapshot" => snapshot = true,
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
            "--stdio" | "--standalone" | "--emit-ports" => {
                if mode.replace(flag).is_some() {
                    return Err("conflicting runner modes".into());
                }
            }
            "--a2d" => bridge.inputs.push(next()?.to_owned()),
            "--d2a" => bridge.outputs.push(next()?.to_owned()),
            "--no-a2d" => bridge.no_inputs = true,
            "--no-d2a" => bridge.no_outputs = true,
            "--split" => bridge.split = true,
            "--multi-island" => bridge.multi_island = true,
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
        observe,
        snapshot,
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

pub fn run_stdio<B: crate::TypedBackend>(load: impl Fn(&Design) -> Result<B>) -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let mut rest = Vec::new();
    let mut quantum = None;
    while let Some(arg) = args.next() {
        if arg == "--quantum-fs" {
            if quantum.is_some() {
                return Err("duplicate quantum".into());
            }
            quantum = Some(
                args.next()
                    .ok_or("missing quantum")?
                    .to_str()
                    .ok_or("invalid quantum")?
                    .parse::<u64>()?,
            );
        } else {
            rest.push(arg)
        }
    }
    let quantum = quantum.unwrap_or(1000);
    if quantum == 0 {
        return Err("zero quantum".into());
    }
    if let [arg] = rest.as_slice() {
        if arg == "--version" || arg == "-V" {
            println!("{}", include_str!("../../../VERSION"));
            return Ok(());
        }
        if arg == "--protocol" {
            println!("{PROTOCOL}");
            return Ok(());
        }
        if arg == "--help" || arg == "-h" {
            println!("{HELP}");
            return Ok(());
        }
    }
    let (design, mode, mut bridge) = parse(&rest)?;
    if mode != "--stdio" && bridge != Bridge::default() {
        return Err("bindings require --stdio".into());
    }
    let backend = load(&design)?;
    if mode == "--standalone" {
        return standalone::run(
            Machine::new(backend)?,
            &design,
            || load(&design),
            &mut io::stdin().lock(),
            &mut io::stdout().lock(),
        );
    }
    if mode == "--emit-ports" {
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
        backend,
        quantum,
        input_specs,
        output_specs,
        split,
        bridge.multi_island,
        (&design.observe, design.snapshot, || load(&design)),
    )
}
