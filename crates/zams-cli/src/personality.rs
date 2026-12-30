//! Translate only the ngspice batch interface. Internal children explicitly
//! select native dispatch even when current_exe() points to a renamed copy.
use crate::{outcome, Result, Scratch};
use std::{
    env, fs,
    io::{self, Write},
    path::{Path, PathBuf},
    process::{Command, ExitCode, Stdio},
};
use zams_cli::publish;

// Reserve the log in the child too. A .control program can choose its
// own output paths at run time, after the parent has checked -r.
pub fn batch_log() -> Option<PathBuf> {
    let value = env::var("ZAMS_NGSPICE_COMPAT").ok()?;
    value.strip_prefix("batch=").map(PathBuf::from)
}

pub fn detected() -> bool {
    env::var_os("ZAMS_NGSPICE_COMPAT").is_none_or(|v| v != "native")
        && batch_log().is_none()
        && env::args_os().next().is_some_and(|s| {
            Path::new(&s)
                .file_name()
                .is_some_and(|n| n.to_string_lossy().to_ascii_lowercase().contains("ngspice"))
        })
}

// A log preflight and its child may each read the deck. Keep one snapshot
// beside relative includes, and remove only the file we created.
struct StdinDeck(PathBuf);

impl StdinDeck {
    fn read() -> io::Result<Self> {
        let path = env::current_dir()?.join(format!(".zams-stdin-{}.sp", std::process::id()));
        let mut options = fs::File::options();
        options.write(true).create_new(true);
        #[cfg(unix)]
        std::os::unix::fs::OpenOptionsExt::mode(&mut options, 0o600);
        let mut file = options.open(&path)?;
        let deck = Self(path);
        let result = io::copy(&mut io::stdin().lock(), &mut file);
        drop(file);
        result?;
        Ok(deck)
    }
}

impl Drop for StdinDeck {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

pub fn dispatch(args: &[String]) -> Result<ExitCode> {
    let mut batch = vec!["-b".to_string()];
    let (mut log, mut raw, mut deck) = (None, None, None);
    let mut iter = args.iter().map(String::as_str);
    while let Some(arg) = iter.next() {
        match arg {
            "-v" | "--version" => {
                writeln!(
                    std::io::stdout(),
                    "Zams {} (ngspice-47 batch compatibility)",
                    zams_cli::json_envelope::PACKAGE_VERSION
                )?;
                return Ok(ExitCode::SUCCESS);
            }
            "-h" | "--help" => {
                writeln!(
                    std::io::stdout(),
                    "Usage: ngspice -b [-n] [-r RAW] [-o LOG] [DECK|-] (Zams batch mode)"
                )?;
                return Ok(ExitCode::SUCCESS);
            }
            "--output=" | "--rawfile=" => return Err("missing ngspice filename".into()),
            "--batch" | "--no-spiceinit" | "--autorun" | "--interactive" => continue,
            _ if arg == "-" || !arg.starts_with('-') => {
                if deck.replace(arg).is_some() {
                    return Err("expected one input deck".into());
                }
                continue;
            }
            _ => {}
        }
        let mut flags = arg
            .strip_prefix("--output")
            .filter(|s| s.is_empty() || s.starts_with('='))
            .map(|s| format!("o{}", s.strip_prefix('=').unwrap_or(s)))
            .or_else(|| {
                arg.strip_prefix("--rawfile")
                    .filter(|s| s.is_empty() || s.starts_with('='))
                    .map(|s| format!("r{}", s.strip_prefix('=').unwrap_or(s)))
            })
            .unwrap_or_else(|| arg[1..].into());
        if flags.is_empty() {
            return Err("missing ngspice option".into());
        }
        while !flags.is_empty() {
            let flag = flags.remove(0);
            match flag {
                'a' | 'b' | 'i' | 'n' => continue,
                'r' | 'o' => {
                    let val = if flags.is_empty() {
                        iter.next()
                            .filter(|s| !s.is_empty() && !s.starts_with('-'))
                            .ok_or("missing ngspice filename")?
                    } else {
                        &flags
                    };
                    let slot = if flag == 'r' { &mut raw } else { &mut log };
                    if slot.replace(PathBuf::from(val)).is_some() {
                        return Err(format!("duplicate -{flag}").into());
                    }
                    break;
                }
                _ => return Err(format!("unsupported ngspice batch option {arg}").into()),
            }
        }
    }
    if let Some(path) = &raw {
        batch.extend(["-r".into(), path.display().to_string()]);
    }
    let stdin;
    let input = match deck {
        None | Some("-") => {
            stdin = StdinDeck::read().map_err(outcome::input)?;
            stdin.0.as_path()
        }
        Some(name) => Path::new(name),
    };
    batch.push(input.to_str().ok_or("invalid deck path")?.into());
    let Some(log) = log else {
        return crate::batch_plan::run(&batch);
    };
    let mut child = Command::new(env::current_exe()?);
    child.args(batch).args(crate::cards::startup_args());
    if log == Path::new("/dev/null")
        || (cfg!(windows) && log.as_os_str().eq_ignore_ascii_case("NUL"))
    {
        child.stdout(Stdio::null()).stderr(Stdio::null());
        return run_logged(child, &log);
    }
    let log = publish::regular_output_path(&log).map_err(outcome::output)?;
    #[cfg(unix)]
    if fs::metadata(&log).is_ok_and(|m| std::os::unix::fs::MetadataExt::nlink(&m) > 1) {
        return Err("refusing hard-linked log path".into());
    }
    if raw
        .as_ref()
        .is_some_and(|p| crate::output_path(p).ok().as_ref() == Some(&log))
        || crate::batch_plan::log_conflict(input, &log)
    {
        return Err("ngspice log conflicts with input or RAW output".into());
    }
    let stage =
        Scratch::in_dir(log.parent().ok_or("missing log directory")?).map_err(outcome::output)?;
    let temp = stage.0.join("log");
    let file = fs::File::create_new(&temp).map_err(outcome::output)?;
    child.stdout(file.try_clone()?).stderr(file);
    let status = run_logged(child, &log)?;
    publish::replace_regular(&temp, &log).map_err(outcome::output)?;
    Ok(status)
}

fn run_logged(mut child: Command, log: &Path) -> Result<ExitCode> {
    let status = child
        .env(
            "ZAMS_NGSPICE_COMPAT",
            format!("batch={}", log.to_str().ok_or("invalid log path")?),
        )
        .status()?;
    Ok(ExitCode::from(status.code().unwrap_or(4) as u8))
}
