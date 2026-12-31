//! Solver options shared by the transient and small-signal command parsers.
mod transient;
use crate::{outcome, regular_output_path, sim, Result};
use std::collections::BTreeMap;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};
use std::time::Instant;
use std::{env, fs};
pub(crate) use transient::*;

pub const FLAGS: &[&str] = &["--batch-mode", "--profile-phase0"];

pub const HELP: &str =
    "  --batch-mode auto|solo  Use automatic OSDI batching (default) or scalar evaluation.
  --profile-phase0 [PATH] Write Phase-0 wall times in nanoseconds as JSON to a new file.
                          Omit PATH for a profile_phase0= record on stderr.";

#[derive(Clone, Copy, Default, PartialEq, Eq)]
enum BatchMode {
    #[default]
    Auto,
    Solo,
}

impl BatchMode {
    fn parse(value: &str) -> Result<Self> {
        match value {
            "auto" => Ok(Self::Auto),
            "solo" => Ok(Self::Solo),
            _ => Err(format!("--batch-mode requires auto or solo, got {value:?}").into()),
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Solo => "solo",
        }
    }
}

// The arena and checkpoint keys share a process-latched policy. Set it only
// in a fresh invocation, before reserving stdout or loading native libraries.
// With no explicit option the original environment passes through unchanged.
pub fn relaunch(args: &[String]) -> io::Result<Option<ExitCode>> {
    let Some(pair) = args.windows(2).find(|p| p[0] == "--batch-mode") else {
        return Ok(None);
    };
    let Some(command) = args.iter().find(|a| *a != "--json") else {
        return Ok(None);
    };
    if !matches!(command.as_str(), "sim" | "tran" | "op" | "dc" | "ac")
        || crate::personality::detected()
        || args
            .iter()
            .any(|a| crate::help::is_help(a) || crate::help::mode(command, a).is_some())
    {
        return Ok(None);
    }
    // Leave usage errors to the command parser and its normal JSON handling.
    let Ok(mode) = BatchMode::parse(&pair[1]) else {
        return Ok(None);
    };
    let current = env::var_os(sim::OSDI_BATCH);
    let setting = (mode == BatchMode::Solo).then_some("0");
    if current.as_deref() == setting.map(std::ffi::OsStr::new) {
        return Ok(None);
    }
    let mut child = Command::new(env::current_exe()?);
    child.args(env::args_os().skip(1));
    if let Some(value) = setting {
        child.env(sim::OSDI_BATCH, value);
    } else {
        child.env_remove(sim::OSDI_BATCH);
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        Err(child.exec())
    }
    #[cfg(not(unix))]
    Ok(Some(crate::Exit::from_code(child.status()?.code()).code()))
}

enum Destination {
    Stderr,
    File(PathBuf),
}

impl Destination {
    fn parse(value: &str) -> Result<Self> {
        if value.is_empty() {
            return Ok(Self::Stderr);
        }
        let path = regular_output_path(Path::new(value)).map_err(outcome::output)?;
        if path.try_exists().map_err(outcome::output)? {
            return Err(outcome::output(format!(
                "--profile-phase0 requires a new file: {value}"
            )));
        }
        Ok(Self::File(path))
    }

    fn write(self, record: &str) -> Result<()> {
        match self {
            Self::Stderr => writeln!(io::stderr(), "profile_phase0={record}")?,
            Self::File(path) => {
                let stage =
                    crate::Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
                let file = stage.0.join("profile.json");
                fs::write(&file, format!("{record}\n"))?;
                zams_cli::publish::create_no_clobber(&file, &path)?;
            }
        }
        Ok(())
    }
}

pub struct RunOptions {
    batch: Option<BatchMode>,
    profile: Option<Phase0>,
}

struct Phase0 {
    dest: Destination,
    start: Instant,
    loaded: Option<Instant>,
    planned: Option<(Instant, usize)>,
}

impl RunOptions {
    pub fn take(flags: &mut BTreeMap<String, String>) -> Result<Self> {
        let batch = flags
            .remove("--batch-mode")
            .as_deref()
            .map(BatchMode::parse)
            .transpose()?;
        let profile = flags
            .remove("--profile-phase0")
            .as_deref()
            .map(Destination::parse)
            .transpose()?
            .map(|dest| Phase0 {
                dest,
                start: Instant::now(),
                loaded: None,
                planned: None,
            });
        Ok(Self { batch, profile })
    }

    pub fn explicit_batch(&self) -> bool {
        self.batch.is_some()
    }

    pub fn profile_path(&self) -> Option<&Path> {
        match &self.profile.as_ref()?.dest {
            Destination::Stderr => None,
            Destination::File(path) => Some(path),
        }
    }

    pub fn loaded(&mut self) {
        if let Some(p) = &mut self.profile {
            p.loaded = Some(Instant::now());
        }
    }

    pub fn planned(&mut self, points: usize) {
        if let Some(p) = &mut self.profile {
            p.planned = Some((Instant::now(), points));
        }
    }

    pub fn finish(self, command: &str) -> Result<()> {
        let Some(p) = self.profile else {
            return Ok(());
        };
        let end = Instant::now();
        let wall = (end - p.start).as_nanos();
        let mode = self.batch.unwrap_or_default().name();
        let effective = match zams_osdi::OsdiArena::batch_override() {
            Some(false) => "false",
            Some(true) => "true",
            None => "null",
        };
        // Specialized transient modes own their entire input and planning
        // pipeline. Only report intervals actually observed by this parser.
        let phases = match (p.loaded, p.planned) {
            (Some(load), Some((plan, points))) => format!(
                r#","deck_points":{points},"load_inputs_ns":{},"plan_ns":{},"run_ns":{}"#,
                (load - p.start).as_nanos(),
                (plan - load).as_nanos(),
                (end - plan).as_nanos(),
            ),
            _ => String::new(),
        };
        let record = format!(
            r#"{{"schema_version":1,"schema":"zams.phase0/1","command":"{command}","batch_mode":"{mode}","osdi_batch":{effective},"wall_ns":{wall}{phases}}}"#
        );
        p.dest.write(&record).map_err(outcome::output)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(args: &[&str]) -> Result<RunOptions> {
        let mut flags = crate::parse_flags(args.iter().map(|s| s.to_string()), FLAGS)?.unwrap();
        let options = RunOptions::take(&mut flags)?;
        assert!(flags.is_empty());
        Ok(options)
    }

    #[test]
    fn batch_and_phase0_are_opt_in() -> Result<()> {
        let defaults = parse(&[])?;
        assert!(!defaults.explicit_batch() && defaults.profile.is_none());
        let bare = parse(&["--profile-phase0", "--batch-mode", "solo"])?;
        assert!(bare.batch == Some(BatchMode::Solo));
        assert!(matches!(bare.profile.unwrap().dest, Destination::Stderr));
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("timing.json");
        let file = parse(&[
            "--batch-mode",
            "auto",
            "--profile-phase0",
            path.to_str().unwrap(),
        ])?;
        assert!(file.batch == Some(BatchMode::Auto));
        assert!(matches!(file.profile.unwrap().dest, Destination::File(_)));
        assert!(!path.exists());
        Ok(())
    }

    #[test]
    fn reject_invalid_or_repeated_solver_options() {
        for args in [
            &["--batch-mode"][..],
            &["--batch-mode", "--profile-phase0"],
            &["--batch-mode", "SOLO"],
            &["--batch-mode", "auto", "--batch-mode", "solo"],
            &["--profile-phase0", "--profile-phase0"],
        ] {
            assert!(parse(args).is_err(), "{args:?}");
        }
    }
}
