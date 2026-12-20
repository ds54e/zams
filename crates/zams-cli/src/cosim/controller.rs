//! External zero-delay controllers exchange public deadlines over stdio.
use super::{Flags, Mode, PreparedSv, Result, Scratch, Session};
use crate::{digital, env_compat};
use std::{
    collections::BTreeSet,
    ffi::OsString,
    path::{Path, PathBuf},
    process::Command,
};
use zams_vams::VerylProject;

pub(super) struct Controller {
    program: PathBuf,
    sources: Vec<PathBuf>,
    top: String,
    language: Option<&'static str>,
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
    if tick.is_empty() || !tick.bytes().all(|b| b.is_ascii_digit()) {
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

pub(super) fn validate(flags: &Flags) -> Result<()> {
    digital::unified(flags)?;
    if flags.contains_key("--veryl") && sv(flags) {
        return Err("choose either --veryl or --sv/-f".into());
    }
    if let Some(name) = flags.get("--digital-backend") {
        match name.as_str() {
            "veryl" if sv(flags) => {
                return Err("--digital-backend veryl conflicts with --sv/-f".into())
            }
            "icarus" | "xezim" if flags.contains_key("--veryl") => {
                return Err(format!("--digital-backend {name} conflicts with --veryl").into())
            }
            "icarus" | "xezim" | "veryl" | "celox" | "cmd" => (),
            _ => {
                let choices = "icarus, xezim, veryl, celox or cmd";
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
        .map_or("veryl", String::as_str);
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
    let is_sv = backend == "celox" && sv(flags);
    let sources = if is_sv {
        let mut project = super::filelist::FileList::default();
        if let Some(path) = flags.get("-f") {
            project = super::filelist::FileList::read(Path::new(path))?;
        }
        if !project.defines.is_empty() || !project.includes.is_empty() {
            return Err("celox filelists support source paths only".into());
        }
        project.sources.extend(flags.get("--sv").map(PathBuf::from));
        if project.sources.is_empty() {
            return Err("empty SV filelist".into());
        }
        project.sources
    } else if flags.contains_key("-f") {
        return Err("Veryl conflicts with -f".into());
    } else if let Some(path) = flags.get("--veryl").or_else(|| flags.get("--sv")) {
        vec![PathBuf::from(path)]
    } else if projects.len() > 1 {
        return Err("multiple Veryl projects selected, specify --veryl".into());
    } else if let Some(path) = projects.first() {
        vec![(*path).clone()]
    } else {
        vec![
            VerylProject::discover(flags.get("--netlist").map_or(".", String::as_str))?
                .ok_or("no Veryl.toml found, specify --veryl")?
                .manifest_path,
        ]
    };
    Ok(Some(Controller {
        program,
        sources: sources
            .into_iter()
            .map(|p| p.canonicalize())
            .collect::<std::io::Result<_>>()?,
        top: top.clone(),
        language: (backend != "veryl").then_some(if is_sv { "sv" } else { "veryl" }),
    }))
}

impl Controller {
    fn language_args(&self) -> impl Iterator<Item = &str> {
        self.language.into_iter().flat_map(|lang| ["--lang", lang])
    }

    // The runner emits an ANSI declaration for ACMI inference. Only the
    // declaration is tokenized here, the runner executes the original sources.
    pub(super) fn interface(&self) -> Result<String> {
        let output = Command::new(&self.program)
            .args(["--emit-ports", "--top", &self.top])
            .args(self.language_args())
            .args(&self.sources)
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

    pub(super) fn prepare(&self, session: &Session, includes: &[PathBuf]) -> Result<PreparedSv> {
        let map = &session.map;
        if session.vpi || !includes.is_empty() {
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
        args.extend(self.language_args().map(OsString::from));
        args.extend(self.sources.iter().map(OsString::from));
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
}
