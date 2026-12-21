//! External zero-delay controllers exchange public deadlines over stdio.
use super::{Flags, Mode, PreparedSv, Result, Scratch, Session};
use crate::{digital, env_compat};
use std::{collections::BTreeSet, ffi::OsString, path::PathBuf, process::Command};
use zams_vams::VerylProject;

pub(super) struct Controller {
    program: PathBuf,
    source_args: Vec<OsString>,
    top: String,
}

fn binary(bits: &str) -> bool {
    bits.bytes().all(|b| matches!(b, b'0' | b'1'))
}

fn two_state(bits: &str, width: usize) -> bool {
    if width == 0 {
        return bits == "0";
    }
    bits.len() == width && binary(bits)
}

pub(super) fn validate_senses(bits: &str, width: usize) -> Result<()> {
    if !two_state(bits, width) {
        return Err("invalid two-state controller sense vector".into());
    }
    Ok(())
}

// Validate all samples before replay, ADC edge selection or latch updates.
pub(super) fn validate_frame(frame: &str, width: usize, split: bool, adc: bool) -> Result<()> {
    let (tick, fields) = frame
        .split_once(' ')
        .map_or((frame, None), |(t, f)| (t, Some(f)));
    if !tick.bytes().all(|b| b.is_ascii_digit()) || tick.parse::<u64>().is_err() {
        return Err("invalid controller tick".into());
    }
    let Some(fields) = fields else {
        return Ok(());
    };
    let mut words = fields.split(' ');
    let samples = if split { 3 } else { 1 };
    for _ in 0..samples {
        if !words.next().is_some_and(|bits| two_state(bits, width)) {
            return Err("invalid two-state controller drive or split capture".into());
        }
    }
    if adc {
        let strobe = words.next().unwrap_or_default();
        let code = words.next().unwrap_or_default();
        if !two_state(strobe, 1) || !(1..=53).contains(&code.len()) || !binary(code) {
            return Err("invalid two-state controller ADC sample".into());
        }
    }
    if words.next().is_some() {
        return Err("extra controller drive fields".into());
    }
    Ok(())
}

fn sv(flags: &Flags) -> bool {
    flags.contains_key("--sv") || flags.contains_key("-f")
}

fn mixed(flags: &Flags) -> bool {
    flags.contains_key("--veryl") && sv(flags)
}

pub(super) fn validate(flags: &Flags) -> Result<()> {
    digital::unified(flags)?;
    if flags.contains_key("--digital-engine") {
        let backend = flags.get("--digital-backend").map(String::as_str);
        let default_icarus = backend.is_none() && sv(flags) && !mixed(flags);
        if default_icarus || matches!(backend, Some("icarus" | "xezim" | "verilator")) {
            return Err(digital::ENGINE_BACKENDS.into());
        }
    }
    if mixed(flags) {
        if let Some(old) = ["--veryl-runner", "--sv-backend", "--sv-bin", "--xezim-bin"]
            .into_iter()
            .find(|key| flags.contains_key(*key))
        {
            return Err(format!(
                "mixed Veryl/SV conflicts with legacy {old}, use --digital-backend celox or cmd"
            )
            .into());
        }
    }
    if let Some(name) = flags.get("--digital-backend") {
        match name.as_str() {
            "veryl" if sv(flags) => {
                return Err("--digital-backend veryl conflicts with --sv/-f".into())
            }
            "icarus" | "xezim" | "verilator" if flags.contains_key("--veryl") => {
                return Err(format!("--digital-backend {name} conflicts with --veryl").into())
            }
            "icarus" | "xezim" | "verilator" | "veryl" | "celox" | "cmd" => (),
            _ => {
                let choices = "icarus, xezim, verilator, veryl, celox or cmd";
                return Err(
                    format!("unsupported digital backend {name:?} (expected {choices})").into(),
                );
            }
        }
    }
    Ok(())
}

pub(super) fn requested(flags: &Flags) -> bool {
    flags.contains_key("--veryl")
        || flags.contains_key("--veryl-runner")
        || flags
            .get("--digital-backend")
            .is_some_and(|b| matches!(b.as_str(), "veryl" | "celox"))
}

pub(super) fn resolve<'a>(
    flags: &Flags,
    includes: &[PathBuf],
    projects: impl Iterator<Item = &'a PathBuf>,
) -> Result<Option<Controller>> {
    let projects: BTreeSet<_> = projects.collect();
    // SV cmd wrappers take the original "-s TOP SOURCES... cosim.sv" argv.
    if !requested(flags) && (projects.is_empty() || sv(flags)) {
        return Ok(None);
    }
    let top = flags.get("--top").ok_or("controller requires --top")?;
    super::map::identifier(top)?;
    if flags.contains_key("--xezim-bin")
        || flags.get("--sv-backend").is_some_and(|v| v != "cmd")
        || flags.contains_key("--sv-bin")
            && (flags.contains_key("--veryl-runner") || !flags.contains_key("--sv-backend"))
    {
        return Err("Veryl conflicts with SV simulator options".into());
    }
    let backend = flags
        .get("--digital-backend")
        .or_else(|| flags.get("--sv-backend"))
        .map_or(if mixed(flags) { "celox" } else { "veryl" }, String::as_str);
    let (default, legacy_env) = match backend {
        "veryl" => (Some("veryl-cosim"), env_compat::VERYL_RUNNER.get()),
        "celox" => (Some("celox-cosim"), None),
        "cmd" => (None, None),
        _ => {
            return Err(
                format!("--digital-backend {backend} conflicts with the Veryl project").into(),
            )
        }
    };
    let program = digital::program(flags, legacy_env, default)?;
    Ok(Some(Controller {
        program,
        source_args: source_args(flags, backend, includes, &projects)?,
        top: top.clone(),
    }))
}

// Resolve once so interface discovery and event execution see the same files
// in the same order, even when the runner starts in an isolated directory.
fn source_args(
    flags: &Flags,
    backend: &str,
    includes: &[PathBuf],
    projects: &BTreeSet<&PathBuf>,
) -> Result<Vec<OsString>> {
    let canonical = |path: PathBuf| -> Result<OsString> {
        Ok(path
            .canonicalize()
            .map_err(|e| format!("{}: {e}", path.display()))?
            .into_os_string())
    };
    let mut args = Vec::new();
    digital::engine_args(flags, &mut args);
    let mixed = mixed(flags);
    if mixed || (backend == "celox" && sv(flags)) {
        args.extend(["--lang".into(), if mixed { "mixed" } else { "sv" }.into()]);
        let project = super::sv_files(flags, includes)?;
        if backend != "celox" && (!project.defines.is_empty() || !project.includes.is_empty()) {
            return Err("mixed cmd filelists support source paths only".into());
        }
        for dir in project.includes {
            args.extend(["--include-dir".into(), canonical(dir)?]);
        }
        for value in project.defines {
            args.extend(["--define".into(), value.into()]);
        }
        if project.sources.is_empty() {
            return Err("empty SV filelist".into());
        }
        for path in project.sources {
            if mixed {
                args.push("--sv-source".into());
            }
            args.push(canonical(path)?);
        }
        if !mixed {
            return Ok(args);
        }
    } else if !includes.is_empty() || flags.contains_key("--define") {
        return Err("SV preprocessing options require SV sources".into());
    } else if flags.contains_key("-f") {
        return Err("Veryl conflicts with -f".into());
    } else if backend != "veryl" {
        args.extend(["--lang".into(), "veryl".into()]);
    }

    let path = if let Some(path) = flags.get("--veryl").or_else(|| flags.get("--sv")) {
        PathBuf::from(path)
    } else if projects.len() > 1 {
        return Err("multiple Veryl projects selected, specify --veryl".into());
    } else if let Some(path) = projects.first() {
        (*path).clone()
    } else {
        VerylProject::discover(flags.get("--netlist").map_or(".", String::as_str))?
            .ok_or("no Veryl.toml found, specify --veryl")?
            .manifest_path
    };
    args.push(canonical(path)?);
    Ok(args)
}

impl Controller {
    // The runner emits an ANSI declaration for ACMI inference. Only the
    // declaration is tokenized here, the runner executes the original sources.
    pub(super) fn interface(&self) -> Result<String> {
        let output = Command::new(&self.program)
            .args(["--emit-ports", "--top", &self.top])
            .args(&self.source_args)
            .output()
            .map_err(|e| digital::start_error(&self.program, e))?;
        if !output.status.success() {
            return Err(format!(
                "controller interface: {}",
                String::from_utf8_lossy(&output.stderr)
            )
            .into());
        }
        Ok(String::from_utf8(output.stdout)?)
    }

    pub(super) fn prepare(&self, session: &Session) -> Result<PreparedSv> {
        let map = &session.map;
        if session.vpi {
            return Err("external controller conflicts with SV simulator options".into());
        }
        if map.udn != 0
            || !map.a2d_real.is_empty()
            || !map.d2a_real.is_empty()
            || map.io.iter().any(|model| model.raw)
        {
            return Err("external controller requires two-state logic or split IO bindings".into());
        }

        let mut args: Vec<OsString> = vec![
            "--event".into(),
            "--stop".into(),
            session.stop.0.to_string().into(),
        ];
        if session.mode == Mode::Sampled {
            args.extend(["--period".into(), session.period.to_string().into()]);
        }
        for (option, ports) in [("--a2d", &map.a2d), ("--d2a", &map.d2a)] {
            for pin in ports {
                args.extend([
                    option.into(),
                    format!("{}:{}", pin.name, pin.nodes.len()).into(),
                ]);
            }
        }
        if !map.io.is_empty() {
            args.push("--split".into());
        }
        if let Some(adc) = &map.adc {
            args.extend([
                "--adc".into(),
                adc.strobe.clone().into(),
                adc.code.clone().into(),
            ]);
        }
        args.extend_from_slice(&self.source_args);
        super::backend::peer(
            Scratch::new()?,
            self.program.clone(),
            &self.top,
            args,
            session.stop_fs(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_selects_celox_and_orders_sv_sources_before_veryl() -> Result<()> {
        let dir = Scratch::new()?;
        let base = dir.0.canonicalize()?;
        for file in ["a.sv", "b.sv", "last.sv", "core.veryl"] {
            std::fs::write(base.join(file), "")?;
        }
        std::fs::write(base.join("nested.f"), "b.sv")?;
        let list = base.join("project.f");
        std::fs::write(&list, "a.sv -f nested.f")?;
        let mut flags = Flags::from([
            ("--top".into(), "Top".into()),
            (
                "--veryl".into(),
                base.join("core.veryl").display().to_string(),
            ),
            ("--sv".into(), base.join("last.sv").display().to_string()),
            ("-f".into(), list.display().to_string()),
        ]);
        let controller = |flags: &Flags| -> Result<Controller> {
            validate(flags)?;
            Ok(resolve(flags, &[], std::iter::empty())?.unwrap())
        };
        let automatic = controller(&flags)?;
        if env_compat::DIGITAL_BIN.get().is_none() {
            assert_eq!(
                automatic.program.file_name(),
                env_compat::executable_path("celox-cosim").file_name()
            );
        }
        let expected: Vec<OsString> = vec![
            "--lang".into(),
            "mixed".into(),
            "--sv-source".into(),
            base.join("a.sv").into(),
            "--sv-source".into(),
            base.join("b.sv").into(),
            "--sv-source".into(),
            base.join("last.sv").into(),
            base.join("core.veryl").into(),
        ];
        assert_eq!(automatic.source_args, expected);
        for old in ["--veryl-runner", "--sv-backend", "--sv-bin", "--xezim-bin"] {
            flags.insert(old.into(), "cmd".into());
            assert!(validate(&flags).unwrap_err().to_string().contains(old));
            flags.remove(old);
        }
        for backend in ["veryl", "icarus", "xezim", "verilator"] {
            flags.insert("--digital-backend".into(), backend.into());
            assert!(validate(&flags).unwrap_err().to_string().contains(backend));
        }
        flags.insert("--digital-bin".into(), "custom".into());
        for backend in ["cmd", "celox"] {
            flags.insert("--digital-backend".into(), backend.into());
            assert_eq!(controller(&flags)?.source_args, expected);
        }
        std::fs::write(&list, "+incdir+. +define+FLAG+N=4 a.sv -f nested.f")?;
        let mut expanded = expected;
        expanded.splice(
            2..2,
            [
                "--include-dir".into(),
                base.into_os_string(),
                "--define".into(),
                "FLAG".into(),
                "--define".into(),
                "N=4".into(),
            ],
        );
        assert_eq!(controller(&flags)?.source_args, expanded);
        flags.insert("--digital-backend".into(), "cmd".into());
        assert!(controller(&flags).is_err());
        Ok(())
    }

    #[test]
    fn every_controller_sample_must_be_two_state() {
        assert!(validate_senses("0", 0).is_ok());
        assert!(validate_senses("1", 0).is_err());
        assert!(validate_senses("xz", 2).is_err());
        assert!(validate_frame("0 01 00 11 0 101", 2, true, true).is_ok());
        for bad in [
            "0 0x 00 11 0 101",
            "0 01 z0 11 0 101",
            "0 01 00 1x 0 101",
            "0 01 00 11 z 101",
            "0 01 00 11 0 10x",
            "0 01 00 1 0 101",
            "0 01 00 11 0 101 ",
        ] {
            assert!(validate_frame(bad, 2, true, true).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn controller_ticks_must_fit_unsigned_wire_time() {
        for bad in ["", "+0", "-1", "18446744073709551616", "0 RENEW"] {
            assert!(validate_frame(bad, 0, false, false).is_err(), "{bad:?}");
        }
        assert!(validate_frame("18446744073709551615 0", 0, false, false).is_ok());
    }
}
