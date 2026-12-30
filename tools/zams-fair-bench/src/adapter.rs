use crate::{
    k7::{Noise, POINTS, START_HZ, STOP_HZ},
    plan::{Adapter, Case, Plan},
    wave::Wave,
    Result, Workload,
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
        let path = crate::canonical::clean_canonicalize(&env::temp_dir())?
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
    pub solve_only_s: Option<f64>,
    pub resistor_draw_s: Option<f64>,
    pub profile: Option<Profile>,
}

// Only an explicit phase is usable. In particular ngspice's "Total analysis
// time" includes circuit setup, and "Transient solve time" is just linear solves.
fn phase_seconds<'a>(lines: impl Iterator<Item = &'a str>, key: &str) -> Result<Option<f64>> {
    let mut values = lines.filter_map(|line| line.trim().strip_prefix(key));
    let Some(value) = values.next() else {
        return Ok(None);
    };
    let seconds: f64 = value.trim().parse()?;
    if !seconds.is_finite() || seconds < 0. || values.next().is_some() {
        return Err(format!("invalid or ambiguous {key} timing").into());
    }
    Ok(Some(seconds))
}

fn ngspice(
    cmd: &mut Command,
    deck: &Path,
    work: &Path,
    output: &Path,
    probes: &[&str],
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
            "{title}\n{solver}.save {save}\n.control\nset num_threads={threads}\nrun\nrusage trantime\nwrite $rawfile\nquit\n.endc\n{body}"
        ),
    )?;
    // Keep relative .include and .lib paths anchored at the original deck.
    cmd.current_dir(deck.parent().ok_or("missing deck directory")?)
        .args(["-n", "-b", "-r"])
        .arg(output)
        .arg(input);
    Ok(())
}

mod executable;
pub(crate) use executable::{executable, Binary};

pub(crate) fn measure(plan: &Plan, case: &Case) -> Result<Measurement> {
    let scratch = Scratch::new()?;
    let deck = env::current_dir()?.join(plan.netlist.as_ref().ok_or("missing deck")?);
    let mut cmd = Command::new(&case.path);
    let threads = case.threads.to_string();
    cmd.env("LC_ALL", "C").env("OMP_NUM_THREADS", &threads);
    let probes: Vec<_> = plan.signals.names().collect();
    let output = scratch.0.join(if matches!(case.adapter, Adapter::Command) {
        "wave.csv"
    } else {
        "wave.raw"
    });

    // No persistent simulator, priming pass or setup subtraction.
    // Include ngspice's deck adaptation and the entire child through output and exit.
    let start = Instant::now();
    match &case.adapter {
        Adapter::Zams(_) if plan.signals.workload.rf() => {
            cmd.args(["sp", "--netlist"]).arg(&deck).args([
                "--threads",
                &threads,
                "--format",
                "csv",
                "--start",
                &START_HZ.to_string(),
                "--stop",
                &STOP_HZ.to_string(),
                "--points",
                &POINTS.to_string(),
                "--scale",
                "log",
            ]);
            if matches!(plan.signals.workload, Workload::K7a(_)) {
                cmd.arg("--mixed-mode");
            }
        }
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
            if let Workload::PexMesh(mesh) = plan.signals.workload {
                // Prevent mx's preset floor from overriding the shared deck.
                cmd.arg("--reltol").arg(format!("{:e}", mesh.reltol));
            }
            if let Some(mode) = &plan.zams_sparse_lu_mode {
                cmd.args(["--sparse-lu-mode", mode]);
            }
            if let Some(path) = &plan.osdi {
                cmd.args(["--osdi", path]);
            }
            if plan.profile {
                cmd.arg("--profile");
            }
        }
        Adapter::Ngspice(_, mode) => ngspice(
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
    if let Workload::K7c(_, noise) = plan.signals.workload {
        cmd.args(noise.args());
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
    let log = stderr.lines().chain(stdout.lines());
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
    if let Adapter::Ngspice(_, mode) = &case.adapter {
        if mode == "klu"
            && !log
                .clone()
                .any(|line| line.contains("Using KLU as Direct Linear Solver"))
        {
            return Err("ngspice did not confirm KLU".into());
        }
    }
    let profile = if matches!(case.adapter, Adapter::Zams(_))
        && (plan.profile || stderr.lines().any(|s| s.starts_with("startup_timings=")))
    {
        for line in stderr
            .lines()
            .filter_map(|s| s.strip_prefix("sim threads="))
        {
            if line.split_whitespace().next() != Some(&threads) {
                return Err(format!("Zams reported a different thread count: {line}").into());
            }
        }
        if let Workload::PexMesh(mesh) = plan.signals.workload {
            for value in stderr
                .lines()
                .filter(|s| s.starts_with("profile dt_min="))
                .flat_map(str::split_whitespace)
                .filter_map(|s| s.strip_prefix("reltol="))
            {
                if value.parse::<f64>()? != mesh.reltol {
                    return Err(format!("Zams reported a different reltol: {value}").into());
                }
            }
        }
        Some(profile(&stderr)?)
    } else {
        None
    };
    let solve_only_s = match case.adapter {
        Adapter::Zams(_) => profile.map(|[_, _, _, _, solve_ns]| solve_ns as f64 / 1e9),
        Adapter::Ngspice(..) => phase_seconds(log, "Transient analysis time =")?,
        Adapter::Command => phase_seconds(stderr.lines(), "solve_only_s=")?,
        Adapter::Import => unreachable!(),
    }
    .filter(|s| *s > 0.);
    let resistor_draw_s = if matches!(
        plan.signals.workload,
        Workload::K7c(_, noise) if noise != Noise::Noiseless
    ) {
        let draw = phase_seconds(stderr.lines(), "serial_resistor_draw_s=")?;
        if draw.is_some_and(|s| solve_only_s.is_none_or(|total| total < s)) {
            return Err("serial resistor draw requires a covering solve time".into());
        }
        draw
    } else {
        None
    };
    let data = if plan.signals.workload.rf() {
        child.stdout
    } else {
        fs::read(output).map_err(|e| format!("reading fresh waveform: {e}"))?
    };
    let mut wave = Wave::parse(&data, &plan.signals)?;
    if matches!(plan.signals.workload, Workload::K7c(..)) {
        for value in stderr
            .split_whitespace()
            .filter_map(|s| s.strip_prefix("trajectory_hash="))
        {
            if wave.trajectory_hash.is_some()
                || value.len() != 16
                || !value.bytes().all(|b| b.is_ascii_hexdigit())
            {
                return Err("invalid or duplicate trajectory_hash".into());
            }
            wave.trajectory_hash = Some(u64::from_str_radix(value, 16)?);
        }
        if plan.profile && wave.trajectory_hash.is_none() {
            return Err("missing profiled K7c trajectory_hash".into());
        }
    }
    if !plan.signals.workload.rf()
        && case.adapter.native()
        && wave.input_columns != probes.len() + 1
    {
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
        solve_only_s,
        resistor_draw_s,
        profile,
    })
}
