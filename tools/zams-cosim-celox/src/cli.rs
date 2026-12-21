//! Keep the V1 CLI on runner-core. Its parser is private and tied to the
//! V1 machine, which accepts only 1..64-bit digital ports.
use super::{sources, Protocol};
use clap::Parser;
use std::ffi::OsString;
use std::io;
use std::path::PathBuf;
use zams_cosim_runner_core::{run as run_v1, Design, Engine, Language, Result, PROTOCOL_V2};

#[path = "../../../crates/zams-cli/src/cosim/filelist/parse.rs"]
mod filelist;

fn identifier(name: &str) -> Result<()> {
    let mut bytes = name.bytes();
    if !bytes
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
        || !bytes.all(|b| b.is_ascii_alphanumeric() || b"_$".contains(&b))
    {
        return Err(format!("invalid identifier {name:?}").into());
    }
    Ok(())
}

pub fn run() -> Result<()> {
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

    let version = version.unwrap_or(Protocol::V1);
    if version == Protocol::V1 {
        let help = matches!(rest.as_slice(), [arg] if arg == "--help" || arg == "-h");
        run_v1(rest, io::stdin().lock(), io::stdout().lock(), |design| {
            sources::compile(design, version)
        })?;
        if help {
            println!("  --protocol-v2      Print the V2 identifier\n  --protocol-version 2, --v2    Use typed frames (see --v2 --help)");
        }
        return Ok(());
    }
    if matches!(rest.as_slice(), [arg] if arg == "--protocol") {
        println!("{PROTOCOL_V2}");
        return Ok(());
    }
    let opts = match Options::try_parse_from(rest) {
        Ok(opts) => opts,
        Err(e) if e.kind() == clap::error::ErrorKind::DisplayHelp => return Ok(e.print()?),
        Err(e) => return Err(e.into()),
    };
    let design = opts.design()?;
    sources::compile(&design, version)?.run_v2(&opts.a2d, &opts.d2a)
}

/// Exchange negotiated V2 Sense and Drive frames on stdin/stdout.
#[derive(Parser)]
#[command(no_binary_name = true, bin_name = "celox-cosim --v2")]
struct Options {
    #[arg(short = 's', long)]
    top: String,
    #[arg(long, value_parser = ["sv", "veryl", "mixed"])]
    lang: Option<String>,
    #[arg(long, default_value = "auto", value_parser = ["interp", "jit", "auto"])]
    engine: String,
    #[arg(long = "sv-source")]
    sv_sources: Vec<PathBuf>,
    #[arg(short = 'f', short_alias = 'F')]
    filelist: Option<PathBuf>,
    #[arg(short = 'I', long = "include-dir")]
    includes: Vec<PathBuf>,
    #[arg(short = 'D', long = "define")]
    defines: Vec<String>,
    /// Input bindings in Sense order (default all inputs in declaration order)
    #[arg(long, value_name = "PORT:WIDTH|PORT:real|G,I:norton_net")]
    a2d: Vec<String>,
    /// Output bindings in Drive order (default all outputs in declaration order)
    #[arg(long, value_name = "PORT:WIDTH|PORT:real|G,I:norton_net")]
    d2a: Vec<String>,
    /// Use the host-scheduled stream (default)
    #[arg(long, conflicts_with = "event")]
    stdio: bool,
    /// Accept host ticks on the same stream as --stdio
    #[arg(long)]
    event: bool,
    sources: Vec<PathBuf>,
}

impl Options {
    fn design(&self) -> Result<Design> {
        identifier(&self.top)?;
        for def in &self.defines {
            filelist::validate_define(def)?;
        }
        let veryl = match self.sources.as_slice() {
            [path] => {
                path.is_dir()
                    || path.ends_with("Veryl.toml")
                    || path.extension().is_some_and(|e| e == "veryl")
            }
            _ => false,
        };
        let lang = match self.lang.as_deref() {
            Some("mixed") => Language::Mixed,
            Some("veryl") => Language::Veryl,
            None if !self.sv_sources.is_empty() || (veryl && self.filelist.is_some()) => {
                Language::Mixed
            }
            None if veryl => Language::Veryl,
            _ => Language::Sv,
        };
        let mut list = self
            .filelist
            .as_deref()
            .map(filelist::FileList::read)
            .transpose()?
            .unwrap_or_default();
        list.includes.extend_from_slice(&self.includes);
        list.defines.extend_from_slice(&self.defines);
        if lang != Language::Mixed && !self.sv_sources.is_empty() {
            return Err("--sv-source requires --lang mixed".into());
        }
        if lang == Language::Veryl
            && (self.filelist.is_some() || !list.includes.is_empty() || !list.defines.is_empty())
        {
            return Err("SV preprocessing options require SV sources".into());
        }
        let (sources, sv_sources) = if lang == Language::Mixed {
            list.sources.extend_from_slice(&self.sv_sources);
            if list.sources.is_empty() || self.sources.is_empty() {
                return Err("--lang mixed requires Veryl and SV sources".into());
            }
            (self.sources.clone(), list.sources)
        } else {
            list.sources.extend_from_slice(&self.sources);
            (list.sources, vec![])
        };
        Ok(Design {
            lang,
            engine: match self.engine.as_str() {
                "interp" => Engine::Interp,
                "jit" => Engine::Jit,
                _ => Engine::Auto,
            },
            top: self.top.clone(),
            sources,
            sv_sources,
            include_dirs: list.includes,
            defines: list.defines,
        })
    }
}
