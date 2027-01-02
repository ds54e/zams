//! Solver options shared by the transient and small-signal command parsers.
mod transient;
use crate::{outcome, regular_output_path, Result};
use std::collections::BTreeMap;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;
pub(crate) use transient::*;

pub const FLAGS: &[&str] = &["--profile"];
pub const HELP: &str =
    "  --profile[=FILE]       Report phase timings on stderr or write JSON to a new file.";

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
                "--profile requires a new file: {value}"
            )));
        }
        // Presentation options have already been removed from the solver flags.
        if outcome::json() {
            let report = outcome::report();
            let reserved = report
                .json_files
                .iter()
                .chain(&report.csv_files)
                .map(|p| crate::sim::output_collision_key(p))
                .collect();
            crate::sim::check_destination(&path, &reserved)?;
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
                outcome::artifact(&path, &path, true)?;
            }
        }
        Ok(())
    }
}

pub struct RunOptions {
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
        let profile = flags
            .get("--profile")
            .map(String::as_str)
            .map(Destination::parse)
            .transpose()?
            .map(|dest| Phase0 {
                dest,
                start: Instant::now(),
                loaded: None,
                planned: None,
            });
        Ok(Self { profile })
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
            r#"{{"schema_version":1,"schema":"zams.phase0/1","command":"{command}","wall_ns":{wall}{phases}}}"#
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
        assert!(flags.keys().all(|k| k == "--profile"));
        Ok(options)
    }

    #[test]
    fn batch_and_phase0_are_opt_in() -> Result<()> {
        let defaults = parse(&[])?;
        assert!(defaults.profile.is_none());
        let bare = parse(&["--profile"])?;
        assert!(matches!(bare.profile.unwrap().dest, Destination::Stderr));
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("timing.json");
        let file = parse(&[&format!("--profile={}", path.display())])?;
        assert!(matches!(file.profile.unwrap().dest, Destination::File(_)));
        assert!(!path.exists());
        Ok(())
    }

    #[test]
    fn reject_invalid_or_repeated_solver_options() {
        for args in [
            &["--batch-mode"][..],
            &["--batch-mode", "--profile"],
            &["--batch-mode", "SOLO"],
            &["--batch-mode", "auto", "--batch-mode", "solo"],
            &["--profile", "--profile"],
        ] {
            assert!(parse(args).is_err(), "{args:?}");
        }
    }
}
