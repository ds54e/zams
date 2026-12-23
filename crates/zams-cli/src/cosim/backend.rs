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
            "schema_version" => {
                j.schema_version(&[1, 2])?;
            }
            "portable_udn" => portable = j.boolean()?,
            "io_udn" => udn = !j.array(|j| j.skip_value(8))?.is_empty(),
            "acmi" => acmi = !j.array(|j| j.skip_value(8))?.is_empty(),
            _ => j.skip_value(8)?,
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
        match digital::runner_probe(program, "--protocol-v2")? {
            Some(V2) => return Ok(Stream::V2 { alias: true }),
            Some(V1) => return Err(format!(
                "runner protocol mismatch: {} --protocol-v2 advertised protocol_version 1, expected 2",
                program.display()
            ).into()),
            None => (),
        }
    }
    let version = match default {
        Some(version) => Some(version),
        None => digital::runner_probe(program, "--protocol")?,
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
