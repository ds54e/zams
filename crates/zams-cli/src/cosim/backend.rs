//! Additional live peers use the same process and stdio handling as command wrappers.
use super::{BoundaryRun, DigitalBackend, Flags, PreparedSv, Result, Scratch};
use crate::{digital, env_compat};
use std::{ffi::OsString, fs, path::PathBuf};
use zams_cli::cosim_config::reader::Json;

pub(super) enum Backend {
    Sv(DigitalBackend),
    Verilator(PathBuf),
}

// The clock needs a backend before map elaboration. Inspect only the map
// fields that could require native nettypes, leaving inference to ports.
fn needs_portable(flags: &Flags) -> Result<bool> {
    if !cfg!(unix) || !flags.get("--tick").is_some_and(|tick| tick == "1fs") {
        return Ok(false);
    }
    let Some(path) = flags.get("--connect") else {
        return Ok(false);
    };
    let text = fs::read_to_string(path)?;
    let (mut udn, mut acmi, mut portable) = (false, false, false);
    Json::new(&text, "connect map").object(|key, j| {
        match key {
            "portable_udn" => portable = j.boolean()?,
            "io_udn" => udn = !j.array(|j| skip_value(j, 8))?.is_empty(),
            "acmi" => acmi = !j.array(|j| skip_value(j, 8))?.is_empty(),
            _ => skip_value(j, 8)?,
        }
        Ok(())
    })?;
    if portable {
        return Ok(false);
    }
    if udn || !acmi {
        return Ok(udn);
    }
    // An ACMI port can be an inferred norton_net or interconnect.
    // Includes or macros can hide the declaration until preprocessing.
    for path in super::sv_files(flags, &[])?.sources {
        let source = fs::read_to_string(path)?;
        if source.contains("norton_net")
            || source.contains("interconnect")
            || source
                .split('`')
                .skip(1)
                .any(|directive| !directive.starts_with("timescale"))
        {
            return Ok(true);
        }
    }
    Ok(false)
}

// Bound nesting just as the schema-directed map reader does.
fn skip_value(j: &mut Json<'_>, depth: usize) -> Result<()> {
    let next = depth.checked_sub(1).ok_or("connect map nesting too deep")?;
    match j.rest().as_bytes().first() {
        Some(b'{') => j.object(|_, j| skip_value(j, next)),
        Some(b'[') => j.array(|j| skip_value(j, next)).map(drop),
        Some(b'"') => j.string().map(drop),
        Some(b't' | b'f') => j.boolean().map(drop),
        _ => j.number().map(drop),
    }
}

impl Backend {
    pub(super) fn select(flags: &Flags) -> Result<Self> {
        let unified = digital::unified(flags)?;
        // XEZIM_BIN alone is a legacy rerun/forall override, not a cosim selection.
        let legacy = env_compat::SV_BIN
            .selected()
            .filter(|(key, _)| !unified && *key != "XEZIM_BIN")
            .map(|(_, path)| path);
        let env_backend = env_compat::SV_BACKEND.get().filter(|_| !unified);
        let request = flags
            .get("--digital-backend")
            .or_else(|| flags.get("--sv-backend"))
            .map(String::as_str)
            .or_else(|| flags.contains_key("--xezim-bin").then_some("xezim"))
            .or_else(|| env_backend.as_ref().map(|s| s.to_str().unwrap_or_default()));
        match request {
            None | Some("auto") if !flags.contains_key("--sv-backend") => {
                return digital::auto_sv(flags, legacy, || needs_portable(flags)).map(Self::Sv);
            }
            Some("verilator") => (),
            _ => return DigitalBackend::from_flags(flags, None).map(Self::Sv),
        }
        if flags.contains_key("--xezim-bin") {
            return Err("--xezim-bin conflicts with --sv-backend verilator".into());
        }
        let bin = digital::program(flags, legacy, Some("verilator"))?;
        Ok(Self::Verilator(bin))
    }

    pub(super) fn include_args(
        &self,
        sources: &[PathBuf],
        dirs: &[PathBuf],
    ) -> Result<Vec<OsString>> {
        if let Self::Sv(backend) = self {
            return backend.include_args(sources, dirs);
        }
        let mut seen = std::collections::BTreeSet::new();
        Ok(sources
            .iter()
            .filter_map(|source| source.parent())
            .filter(|dir| seen.insert(*dir))
            .chain(dirs.iter().map(PathBuf::as_path))
            .map(|dir| {
                let mut arg = OsString::from("-I");
                arg.push(crate::compile::tool_path(dir).as_os_str());
                arg
            })
            .collect())
    }
}

// A dedicated probe can select V2 on a V1-default runner. A runner that
// only advertises V2 through --protocol need not understand the --v2 flag.
pub(super) enum Stream {
    V2 { alias: bool },
    V1 { explicit: bool },
}

pub(super) fn stream(
    program: &std::path::Path,
    protocol: Option<&str>,
    default: Option<digital::RunnerProtocol>,
    legacy_features: bool,
) -> Result<Stream> {
    use digital::RunnerProtocol::{V1, V2};
    let require_v2 = protocol == Some("v2");
    let force_v1 = protocol == Some("v1") || (!require_v2 && legacy_features);
    if !force_v1 && protocol.is_some() {
        let out = std::process::Command::new(program)
            .arg("--protocol-v2")
            .output()
            .map_err(|e| digital::start_error(program, e))?;
        if out.status.success() && !out.stdout.trim_ascii().is_empty() {
            match digital::RunnerProtocol::parse(&out.stdout) {
                Some(V2) => return Ok(Stream::V2 { alias: true }),
                Some(V1) if !require_v2 => return Ok(Stream::V1 { explicit: false }),
                _ => {
                    return Err(format!(
                        "runner protocol mismatch: expected {} from {}, got {:?}",
                        super::io::PROTOCOL_V2,
                        program.display(),
                        String::from_utf8_lossy(&out.stdout).trim()
                    )
                    .into())
                }
            }
        }
    }
    let version = match default {
        Some(version) => Some(version),
        None => digital::runner_default(program)?,
    };
    match version {
        Some(V2) if !force_v1 => Ok(Stream::V2 { alias: false }),
        _ if require_v2 || (version.is_none() && protocol == Some("auto")) => Err(format!(
            "runner protocol mismatch: expected {}{} from {}",
            super::io::PROTOCOL_V2,
            if require_v2 {
                ""
            } else {
                " or ZAMS_COSIM_RUNNER_V1"
            },
            program.display()
        )
        .into()),
        _ => Ok(Stream::V1 {
            explicit: version == Some(V2),
        }),
    }
}

// Cmd supplies "-s TOP" before the harness options. Both the external controller
// and the compiled DPI executable accept this command-line convention.
pub(super) fn peer(
    dir: Scratch,
    bin: PathBuf,
    top: &str,
    args: Vec<OsString>,
    stop_fs: u64,
) -> Result<PreparedSv> {
    DigitalBackend::Cmd(bin).prepare(
        dir,
        top,
        &[],
        Some(BoundaryRun::Harness {
            stop_fs,
            check_timescales: Vec::new(),
            include_args: args,
            vpi: None,
        }),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn verilator_alias_selects_the_same_dpi_compiler() -> Result<()> {
        for (backend, bin) in [
            ("--digital-backend", "--digital-bin"),
            ("--sv-backend", "--sv-bin"),
        ] {
            let flags = Flags::from([
                (backend.into(), "verilator".into()),
                (bin.into(), "custom-verilator".into()),
            ]);
            let Backend::Verilator(compiler) = Backend::select(&flags)? else {
                panic!("{backend} did not select Verilator DPI");
            };
            assert_eq!(compiler, PathBuf::from("custom-verilator"));
        }
        Ok(())
    }
}
