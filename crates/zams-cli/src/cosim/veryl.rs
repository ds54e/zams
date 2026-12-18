//! Native zero-delay controller peer. No SV preprocessor, harness or compiler.
use super::{Flags, Mode, PreparedSv, Result, Scratch, Session};
use std::{
    collections::BTreeSet,
    ffi::OsString,
    path::{Path, PathBuf},
    process::Command,
};
use zams_vams::VerylProject;

pub(super) struct Controller {
    program: PathBuf,
    source: PathBuf,
    top: String,
}

pub(super) fn requested(flags: &Flags) -> bool {
    flags.contains_key("--veryl")
        || flags.contains_key("--veryl-runner")
        || flags
            .get("--sv")
            .is_some_and(|p| p.ends_with(".veryl") || Path::new(p).ends_with("Veryl.toml"))
}

pub(super) fn resolve<'a>(
    flags: &Flags,
    projects: impl Iterator<Item = &'a PathBuf>,
) -> Result<Option<Controller>> {
    let projects: BTreeSet<_> = projects.collect();
    if !requested(flags)
        && (projects.is_empty() || flags.contains_key("--sv") || flags.contains_key("-f"))
    {
        return Ok(None);
    }
    if flags.contains_key("-f") || (flags.contains_key("--veryl") && flags.contains_key("--sv")) {
        return Err("choose one native Veryl source or project".into());
    }
    let top = flags.get("--top").ok_or("native Veryl requires --top")?;
    super::map::identifier(top)?;
    let source = if let Some(path) = flags.get("--veryl").or_else(|| flags.get("--sv")) {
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
    if flags.contains_key("--xezim-bin")
        || flags.get("--sv-backend").is_some_and(|v| v != "cmd")
        || flags.contains_key("--sv-bin")
            && (flags.contains_key("--veryl-runner") || !flags.contains_key("--sv-backend"))
    {
        return Err("native Veryl conflicts with SV simulator options".into());
    }
    let program = flags
        .get("--veryl-runner")
        .or_else(|| flags.get("--sv-bin"))
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("ZAMS_VERYL_RUNNER").map(PathBuf::from))
        .unwrap_or_else(|| {
            let name = crate::env_compat::executable_path("zams-veryl-runner");
            std::env::current_exe()
                .ok()
                .map(|p| p.with_file_name(&name))
                .filter(|p| p.is_file())
                .unwrap_or(name)
        });
    Ok(Some(Controller {
        program,
        source: source.canonicalize()?,
        top: top.clone(),
    }))
}

impl Controller {
    // The runner emits an ANSI declaration for ACMI inference. Only the
    // declaration is tokenized here, the runner executes the Veryl source.
    pub(super) fn interface(&self) -> Result<String> {
        let output = Command::new(&self.program)
            .args(["--emit-ports", "--top", &self.top])
            .arg(&self.source)
            .output()
            .map_err(|e| format!("starting {}: {e}", self.program.display()))?;
        if !output.status.success() {
            return Err(format!(
                "Veryl interface: {}",
                String::from_utf8_lossy(&output.stderr)
            )
            .into());
        }
        Ok(String::from_utf8(output.stdout)?)
    }

    pub(super) fn prepare(&self, session: &Session, includes: &[PathBuf]) -> Result<PreparedSv> {
        let map = &session.map;
        if session.vpi || !includes.is_empty() {
            return Err("native Veryl conflicts with SV simulator options".into());
        }
        if map.udn != 0
            || !map.a2d_real.is_empty()
            || !map.d2a_real.is_empty()
            || map.io.iter().any(|model| model.raw)
        {
            return Err("native Veryl requires two-state logic or split IO bindings".into());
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
        args.push(self.source.as_os_str().to_owned());
        super::backend::peer(
            Scratch::new()?,
            self.program.clone(),
            &self.top,
            args,
            session.stop_fs(),
        )
    }
}
