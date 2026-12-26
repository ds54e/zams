use crate::{
    plan::{Adapter, Case, Plan},
    wave::Wave,
    Result,
};
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::Command,
    time::{Instant, SystemTime},
};

pub(crate) const STAGES: [&str; 5] = [
    "parse_ns",
    "osdi_load_ns",
    "qualify_ns",
    "build_ns",
    "solve_ns",
];
pub(crate) type Profile = [u64; STAGES.len()];

fn profile(stderr: &str) -> Result<Profile> {
    let mut records = stderr
        .lines()
        .filter_map(|line| line.strip_prefix("startup_timings="));
    let record = records.next().ok_or("missing startup_timings")?;
    if records.next().is_some() {
        return Err("multiple startup_timings records".into());
    }
    // Zams sim emits a flat object of integer nanoseconds. Retain u64 precision.
    let fields = record
        .trim()
        .strip_prefix('{')
        .and_then(|s| s.strip_suffix('}'))
        .ok_or("invalid startup_timings")?;
    let mut values = [None; STAGES.len()];
    for field in fields.split(',') {
        let (key, value) = field.split_once(':').ok_or("invalid timing field")?;
        let key = key
            .trim()
            .strip_prefix('"')
            .and_then(|s| s.strip_suffix('"'))
            .ok_or("invalid timing key")?;
        let i = STAGES
            .iter()
            .position(|&s| s == key)
            .ok_or("unknown timing key")?;
        if values[i].replace(value.trim().parse()?).is_some() {
            return Err("duplicate timing key".into());
        }
    }
    if values.contains(&None) {
        return Err("incomplete startup_timings".into());
    }
    Ok(values.map(Option::unwrap))
}

pub(crate) struct Scratch(pub PathBuf);

impl Scratch {
    pub fn new() -> Result<Self> {
        let stamp = SystemTime::now()
            .duration_since(SystemTime::UNIX_EPOCH)?
            .as_nanos();
        let path = env::temp_dir()
            .canonicalize()?
            .join(format!("fair-bench-{}-{stamp}", std::process::id()));
        fs::create_dir(&path)?;
        Ok(Self(path))
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub(crate) struct Measurement {
    pub wave: Wave,
    pub wall_ns: u64,
    pub profile: Option<Profile>,
}

fn ngspice(
    cmd: &mut Command,
    deck: &Path,
    work: &Path,
    output: &Path,
    probes: &[String],
    mode: &str,
    threads: usize,
) -> Result<()> {
    let source = fs::read_to_string(deck)?;
    let (title, body) = source
        .split_once('\n')
        .ok_or("expected SPICE title and deck")?;
    for line in body.lines() {
        let mut words = line.split_whitespace();
        let directive = words.next().unwrap_or("").to_ascii_lowercase();
        if directive == ".control"
            || (matches!(directive.as_str(), ".option" | ".options" | "+")
                && words.any(|w| {
                    matches!(
                        w.split('=')
                            .next()
                            .unwrap_or("")
                            .to_ascii_lowercase()
                            .as_str(),
                        "klu" | "noklu" | "sparse" | "num_threads"
                    )
                }))
        {
            return Err(
                "use a plain transient deck without .control or solver/thread overrides".into(),
            );
        }
    }
    let solver = if mode == "klu" { ".option klu\n" } else { "" };
    let save = probes.join(" ");
    let input = work.join("ngspice.sp");
    fs::write(
        &input,
        format!(
            "{title}\n{solver}.save {save}\n.control\nset num_threads={threads}\n.endc\n{body}"
        ),
    )?;
    // Keep relative .include and .lib paths anchored at the original deck.
    cmd.current_dir(deck.parent().ok_or("missing deck directory")?)
        .args(["-n", "-b", "-r"])
        .arg(output)
        .arg(input);
    Ok(())
}

// Resolve once, so the hash and all invocations (including ngspice after chdir)
// refer to the same executable.
pub(crate) fn executable(name: &str) -> Result<PathBuf> {
    #[cfg(unix)]
    use std::os::unix::fs::PermissionsExt;
    let mut path = PathBuf::from(name);
    if cfg!(windows) && path.extension().is_none() {
        path.set_extension("exe");
    }
    let cwd = env::current_dir()?;
    let dirs = if path.components().count() > 1 {
        vec![PathBuf::new()]
    } else {
        env::split_paths(&env::var_os("PATH").unwrap_or_default()).collect()
    };
    for dir in dirs {
        let file = cwd.join(dir).join(&path);
        if !file.is_file() {
            continue;
        }
        #[cfg(unix)]
        if file.metadata()?.permissions().mode() & 0o111 == 0 {
            continue;
        }
        return Ok(file);
    }
    Err(format!("starting {name}: executable not found").into())
}

pub(crate) fn measure(plan: &Plan, case: &Case) -> Result<Measurement> {
    let scratch = Scratch::new()?;
    let deck = env::current_dir()?.join(plan.netlist.as_ref().ok_or("missing deck")?);
    let mut cmd = Command::new(&case.path);
    let threads = case.threads.to_string();
    cmd.env("LC_ALL", "C").env("OMP_NUM_THREADS", &threads);
    let probes: Vec<_> = plan.signals.names().cloned().collect();
    let output = scratch.0.join(if matches!(case.adapter, Adapter::Command) {
        "wave.csv"
    } else {
        "wave.raw"
    });

    // No persistent simulator, priming pass, solver-only timer or setup subtraction.
    // Include ngspice's deck adaptation and the entire child through output and exit.
    let start = Instant::now();
    match &case.adapter {
        Adapter::Zams(preset) => {
            cmd.args(["sim", "--netlist"])
                .arg(&deck)
                .args([
                    "--preset",
                    preset,
                    "--threads",
                    &threads,
                    "--probe",
                    &probes.join(","),
                    "--wave-grid",
                    "accepted",
                    "--raw-out",
                ])
                .arg(&output);
            if let Some(path) = &plan.osdi {
                cmd.args(["--osdi", path]);
            }
            if plan.profile {
                cmd.arg("--profile");
            }
        }
        Adapter::Ngspice(mode) => ngspice(
            &mut cmd,
            &deck,
            &scratch.0,
            &output,
            &probes,
            mode,
            case.threads,
        )?,
        Adapter::Command => {
            cmd.arg(&deck).arg(&output).arg(&threads);
        }
        Adapter::Import => return Err("imports have no wall time".into()),
    }
    let child = cmd
        .output()
        .map_err(|e| format!("starting {}: {e}", case.path))?;
    let wall_ns = u64::try_from(start.elapsed().as_nanos())?;
    if wall_ns == 0 {
        return Err("zero wall time".into());
    }
    let stderr = String::from_utf8_lossy(&child.stderr);
    let stdout = String::from_utf8_lossy(&child.stdout);
    if !child.status.success() {
        return Err(format!(
            "{} exited with {}: {}",
            case.path,
            child.status,
            stderr.trim()
        )
        .into());
    }
    let mut log = stderr.lines().chain(stdout.lines());
    if let Some(failure) = log.clone().find(|line| {
        let s = line.trim_start().to_ascii_lowercase();
        s.starts_with("error:")
            || s.starts_with("fatal")
            || s.contains("osdi: fatal:")
            || s.contains("simulation(s) aborted")
            || s.contains("run simulation(s) interrupted")
    }) {
        return Err(failure.to_owned().into());
    }
    if let Adapter::Ngspice(mode) = &case.adapter {
        if mode == "klu" && !log.any(|line| line.contains("Using KLU as Direct Linear Solver")) {
            return Err("ngspice did not confirm KLU".into());
        }
    }
    let profile = if plan.profile && matches!(case.adapter, Adapter::Zams(_)) {
        for line in stderr
            .lines()
            .filter_map(|s| s.strip_prefix("sim threads="))
        {
            if line.split_whitespace().next() != Some(&threads) {
                return Err(format!("Zams reported a different thread count: {line}").into());
            }
        }
        Some(profile(&stderr)?)
    } else {
        None
    };
    let data = fs::read(output).map_err(|e| format!("reading fresh waveform: {e}"))?;
    let wave = Wave::parse(&data, &plan.signals)?;
    if case.adapter.native() && wave.input_columns != probes.len() + 1 {
        return Err(format!(
            "expected {} output columns, got {}. Check extra .save or .probe directives",
            probes.len() + 1,
            wave.input_columns,
        )
        .into());
    }
    Ok(Measurement {
        wave,
        wall_ns,
        profile,
    })
}
