//! Additional live peers use the same process and stdio handling as command wrappers.
use super::{BoundaryRun, DigitalBackend, Flags, PreparedSv, Result, Scratch};
use crate::env_compat;
use std::{ffi::OsString, path::PathBuf};

pub(super) enum Backend {
    Sv(DigitalBackend),
    Verilator(PathBuf),
}

impl Backend {
    pub(super) fn select(flags: &Flags) -> Result<Self> {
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
        let bin = flags
            .get("--sv-bin")
            .map(PathBuf::from)
            .or_else(|| {
                env_compat::SV_BIN
                    .selected()
                    .filter(|(key, _)| *key != "XEZIM_BIN")
                    .map(|(_, path)| path.into())
            })
            .unwrap_or_else(|| "verilator".into());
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

// Cmd supplies "-s TOP" before the harness options. Both the native runner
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
