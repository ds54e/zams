//! Additional live peers use the same process and stdio handling as command wrappers.
use super::{BoundaryRun, DigitalBackend, Flags, HdlProject, PreparedSv, Result, Scratch};
use crate::digital;
use std::{ffi::OsString, path::PathBuf};
use zams_cli::cosim_config::reader::Json;

/// Never fall back to another simulator for the retired DPI backend. Point to
/// the companion runners published for this host, where there are any.
pub(super) fn verilator_removed() -> Box<dyn std::error::Error> {
    crate::outcome::input(verilator_migration(std::env::consts::OS))
}

fn verilator_migration(os: &str) -> String {
    let advice = match os {
        "linux" => "On Linux, use --digital-backend celox or --digital-backend xezim",
        "macos" => "On macOS, use --digital-backend icarus, or --digital-backend celox with a qualified celox-cosim build",
        "windows" => "On Windows, use --digital-backend icarus, or --digital-backend celox with the qualified companion runner",
        _ => "Use --digital-backend icarus, or --digital-backend celox with a qualified celox-cosim build",
    };
    format!("--digital-backend verilator was removed in v0.83.0. {advice}.")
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
    let text = crate::source_text::read_input_text(
        std::path::Path::new(path),
        crate::source_text::MAX_CONFIG_BYTES,
    )?;
    let (mut udn, mut acmi, mut portable) = (false, false, false);
    for (key, value) in super::map::schema::parse(&text)
        .map_err(|e| crate::outcome::input(format!("{path}: {e}")))?
        .fields
    {
        let j = &mut Json::new(value, "connect map");
        match key.as_str() {
            "portable_udn" => portable = j.boolean()?,
            "io_udn" => udn = !j.array(|j| j.skip_value(16))?.is_empty(),
            "acmi" => acmi = !j.array(|j| j.skip_value(16))?.is_empty(),
            _ => (),
        }
    }
    if portable {
        return Ok(false);
    }
    if udn || !acmi {
        return Ok(udn);
    }
    // An ACMI port can be an inferred norton_net or interconnect.
    // Includes or macros can hide the declaration until preprocessing.
    for path in HdlProject::read(flags, &[])?.paths(crate::cosim::Language::Sv) {
        let source = super::read_sv(&path)?;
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

impl super::Map {
    // All phases of one design must use the same validated executable.
    // Other maps (including later invocations) discover their own backend.
    pub(super) fn sv_backend(&self, flags: &Flags) -> Result<DigitalBackend> {
        if let Some(selected) = self.backend.get() {
            return Ok(selected.clone());
        }
        let selected = DigitalBackend::select(flags)?;
        HdlProject::read(flags, &[])?.validate(selected.id())?;
        Ok(self.backend.get_or_init(|| selected).clone())
    }
}

impl DigitalBackend {
    pub(super) fn select(flags: &Flags) -> Result<Self> {
        Ok(match flags.get("--digital-backend").map(String::as_str) {
            None | Some("auto") if HdlProject::read(flags, &[])?.has(super::Language::Vhdl) => {
                Self::xezim(digital::program(flags, Some("xezim"))?)?
            }
            None | Some("auto") => digital::auto_sv(flags, || needs_portable(flags))?,
            Some("verilator") => return Err(verilator_removed()),
            Some("icarus") => Self::Icarus(digital::program(flags, Some("iverilog"))?),
            Some("xezim") => Self::xezim(digital::program(flags, Some("xezim"))?)?,
            Some("sv-cmd") => Self::Cmd(digital::program(flags, None)?),
            Some(name) => return Err(format!("unsupported SV backend {name:?}").into()),
        })
    }
}

// Cmd supplies "-s TOP" before the harness options. External controllers
// accept this command-line convention.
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
        Some(BoundaryRun {
            stop_fs,
            check_timescales: Vec::new(),
            vhdl: false,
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
        // The old name selects nothing, even with an explicit executable.
        for bin in ["custom-verilator", "iverilog"] {
            let flags = Flags::from([
                ("--digital-backend".into(), "verilator".into()),
                ("--digital-bin".into(), bin.into()),
            ]);
            let err = DigitalBackend::select(&flags).err().unwrap();
            assert_eq!(crate::outcome::classify(err.as_ref()) as u8, 3);
            assert!(err.to_string().contains("was removed"), "{err}");
        }
        for (os, backends, absent) in [
            ("linux", ["celox", "xezim"], "icarus"),
            ("macos", ["icarus", "celox"], "xezim"),
            ("windows", ["icarus", "celox"], "xezim"),
            ("freebsd", ["icarus", "celox"], "xezim"),
        ] {
            let text = verilator_migration(os);
            for name in backends {
                assert!(
                    text.contains(&format!("--digital-backend {name}")),
                    "{text}"
                );
            }
            assert!(!text.contains(absent), "{text}");
        }

        // An unsuccessful discovery must not poison a later invocation.
        let auto = Flags::new();
        if digital::program_override(&auto).is_none() {
            for reason in ["first design", "second design"] {
                let err = digital::auto_sv(&auto, || Err(reason.into()))
                    .err()
                    .unwrap();
                assert_eq!(err.to_string(), reason);
            }
        }
        Ok(())
    }
}
