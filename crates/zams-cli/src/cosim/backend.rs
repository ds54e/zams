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

// Existing invocations never probe a second time. An explicit auto request
// may fall back only on evidence of V1, never on a bad V2 handshake.
pub(super) fn use_v2(program: &std::path::Path, protocol: &str) -> Result<bool> {
    if protocol == "v1" {
        return Ok(false);
    }
    let probe = |arg| {
        std::process::Command::new(program)
            .arg(arg)
            .output()
            .map_err(|e| digital::start_error(program, e))
    };
    let mut output = probe("--protocol-v2")?;
    if !output.status.success() || output.stdout.trim_ascii().is_empty() {
        output = probe("--protocol")?;
    }
    if output.status.success() {
        let version = output.stdout.trim_ascii();
        if version == super::io::PROTOCOL_V2.as_bytes() {
            return Ok(true);
        }
        if protocol == "auto" && version == b"ZAMS_COSIM_RUNNER_V1" {
            return Ok(false);
        }
    }
    Err(format!(
        "runner protocol mismatch: expected {}{} from {}, got {:?} ({})",
        super::io::PROTOCOL_V2,
        if protocol == "auto" {
            " or ZAMS_COSIM_RUNNER_V1"
        } else {
            ""
        },
        program.display(),
        String::from_utf8_lossy(&output.stdout).trim(),
        output.status
    )
    .into())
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
