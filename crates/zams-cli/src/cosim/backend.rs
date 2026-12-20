//! Additional live peers use the same process and stdio handling as command wrappers.
use super::{BoundaryRun, DigitalBackend, Flags, PreparedSv, Result, Scratch};
use crate::{digital, env_compat};
use std::{ffi::OsString, path::PathBuf};

pub(super) enum Backend {
    Sv(DigitalBackend),
    Verilator(PathBuf),
}

impl Backend {
    pub(super) fn select(flags: &Flags) -> Result<Self> {
        if digital::unified(flags)? {
            return DigitalBackend::from_flags(flags, None).map(Self::Sv);
        }
        // An installed Xezim (XEZIM_BIN) must not change the default for --sv.
        let legacy = env_compat::SV_BIN
            .selected()
            .filter(|(key, _)| *key != "XEZIM_BIN")
            .map(|(_, path)| path);
        if !flags.contains_key("--sv-backend")
            && !flags.contains_key("--sv-bin")
            && !flags.contains_key("--xezim-bin")
            && env_compat::SV_BACKEND.get().is_none()
        {
            return Ok(Self::Sv(DigitalBackend::Icarus(digital::program(
                flags,
                legacy,
                Some("iverilog"),
            )?)));
        }
        let verilator = match flags.get("--sv-backend") {
            Some(name) => name == "verilator",
            None => {
                !flags.contains_key("--xezim-bin")
                    && env_compat::SV_BACKEND
                        .get()
                        .is_some_and(|v| v == "verilator")
            }
        };
        if !verilator {
            return DigitalBackend::from_flags(flags, None).map(Self::Sv);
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
