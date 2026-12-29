//! Prepare a digital design once and start a fresh simulation for each execution.
use std::io::Write as _;
#[cfg(unix)]
pub(crate) mod vpi;
#[cfg(any(unix, test))]
pub(crate) mod vpi_protocol;
#[cfg(unix)]
use vpi_protocol::Schema as VpiSchema;
#[cfg(not(unix))]
type VpiSchema = ();
use crate::{env_compat, Result, Scratch};
use std::{
    collections::BTreeMap,
    ffi::OsString,
    io::{BufRead, BufReader, LineWriter, Read},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};
use zams_api::{AmsBoundaryEvent, AmsBridge, BoundaryChange, Certification, PhysTime, SvTick};
use zams_solve::Logic;

// Certification covers [from, at). OPEN owns the sample itself.
fn crossing_time(
    interval: std::ops::Range<PhysTime>,
    mut times: impl Iterator<Item = PhysTime>,
) -> Result<PhysTime> {
    let first = times.next().ok_or("empty crossing batch")?;
    if !interval.contains(&first) || times.any(|t| t != first) {
        return Err("invalid crossing batch timestamp".into());
    }
    Ok(first)
}

/// Deliver analog publications through a pipe sample, including crossings
/// strictly between samples and any remaining publications at the sample.
pub(super) fn open_sample(
    bridge: &mut impl AmsBridge,
    mut from: PhysTime,
    tick: SvTick,
    generation: u64,
    producers: &[u32],
) -> Result<Vec<AmsBoundaryEvent>> {
    let at = PhysTime::at(tick);
    if at < from {
        return Err("SV time moved backwards".into());
    }
    let mut events = Vec::new();
    while from < at {
        match bridge.certify(from, at, generation, producers)? {
            Certification::Pending => continue,
            Certification::Clear(_) => break,
            Certification::Earliest(batch) => {
                from = crossing_time(from..at, batch.iter().map(|e| e.at))?;
                events.extend(batch);
            }
        }
    }
    events.extend(bridge.open(tick)?);
    Ok(events)
}

/// Decode an MSB-first %b word into one simultaneous batch of scalar edits.
pub(super) fn drive_changes(
    previous: &mut [Option<Logic>],
    bits: &str,
) -> Result<Vec<BoundaryChange>> {
    if bits.len() != previous.len() {
        return Err("incorrect SV pin width".into());
    }
    let mut changes = Vec::new();
    for (i, (saved, c)) in previous.iter().zip(bits.bytes().rev()).enumerate() {
        let bit = match c {
            b'0' => Logic::Low,
            b'1' => Logic::High,
            b'x' => Logic::X,
            b'z' => Logic::Z,
            _ => return Err("invalid SV pin value".into()),
        };
        if *saved != Some(bit) {
            changes.push(BoundaryChange {
                slot: i.try_into()?,
                value: bit.value(),
                strength: vec![(-6, 6)],
                forced_bits: vec![],
            });
        }
    }
    // A bad MSB must not consume valid changes to lower pins on retry.
    for change in &changes {
        previous[change.slot as usize] = Some(Logic::from_value(&change.value)?);
    }
    Ok(changes)
}

// AMS_STDIN_FOPEN opens /dev/stdin. Elsewhere use the standard SV stdin handle.
pub(super) const XEZIM_HARNESS_DEFINES: &[&str] = &[
    "-D",
    "AMS_XEZIM=1",
    #[cfg(unix)]
    "-D",
    #[cfg(unix)]
    "AMS_STDIN_FOPEN=1",
];

#[derive(Clone)]
pub(super) enum DigitalBackend {
    Icarus(PathBuf),
    Xezim(PathBuf),
    Cmd(PathBuf),
}

#[derive(Clone, Copy)]
pub(super) enum PinProtocol {
    Rerun,
    Forall,
}

pub(super) enum BoundaryRun {
    /// The DUT initiates exchanges.
    DutDriven {
        width: usize,
        stop: SvTick,
        protocol: PinProtocol,
    },
    /// The generated cosim harness owns exchanges and calls $finish after its last reply.
    Harness {
        stop_fs: u64,
        /// Xezim preprocessing can strip effective time units. Check these modules
        /// against the diagnostics from compiling the shared harness image.
        check_timescales: Vec<String>,
        include_args: Vec<OsString>,
        vpi: Option<(PathBuf, VpiSchema)>,
    },
}

pub(super) const SV_FLAGS: &[&str] = &[
    "--digital-backend",
    "--digital-engine",
    "--digital-bin",
    "--runner-a2d",
    "--runner-d2a",
    "--sv-backend",
    "--sv-bin",
    "--xezim-bin",
];

pub(super) fn unified(flags: &BTreeMap<String, String>) -> Result<bool> {
    let Some(new) = ["--digital-backend", "--digital-bin", "--digital-engine"]
        .into_iter()
        .find(|k| flags.contains_key(*k))
    else {
        return Ok(false);
    };
    if let Some(old) = ["--sv-backend", "--sv-bin", "--xezim-bin", "--veryl-runner"]
        .into_iter()
        .find(|k| flags.contains_key(*k))
    {
        return Err(format!("{new} conflicts with legacy {old}").into());
    }
    if let Some(engine) = flags.get("--digital-engine") {
        if !matches!(engine.as_str(), "interp" | "jit" | "auto") {
            return Err("--digital-engine requires interp, jit or auto".into());
        }
    }
    Ok(true)
}

pub(super) const ENGINE_BACKENDS: &str =
    "--digital-engine requires the veryl, celox or cmd backend";

pub(super) fn engine_args(flags: &BTreeMap<String, String>, args: &mut Vec<OsString>) {
    if let Some(engine) = flags.get("--digital-engine") {
        args.extend(["--engine".into(), engine.into()]);
    }
}

// An explicit executable always wins, even when it cannot be started.
pub(super) fn program_override(
    flags: &BTreeMap<String, String>,
    legacy_env: Option<OsString>,
) -> Option<PathBuf> {
    ["--digital-bin", "--veryl-runner", "--sv-bin", "--xezim-bin"]
        .iter()
        .find_map(|key| flags.get(*key).map(PathBuf::from))
        .or_else(|| {
            env_compat::DIGITAL_BIN
                .get()
                .or(legacy_env)
                .map(PathBuf::from)
        })
}

pub(super) fn program(
    flags: &BTreeMap<String, String>,
    legacy_env: Option<OsString>,
    default: Option<&str>,
) -> Result<PathBuf> {
    if let Some(path) = program_override(flags, legacy_env) {
        return Ok(path);
    }
    let name = default.ok_or_else(|| {
        if flags.contains_key("--sv-backend") {
            "COSIM-RUNNER-MISSING: cmd backend requires --sv-bin or ZAMS_DIGITAL_BIN"
        } else {
            "COSIM-RUNNER-MISSING: cmd backend requires --digital-bin PATH or ZAMS_DIGITAL_BIN"
        }
    })?;
    Ok(sibling(name)
        .or_else(|| companion(name).and_then(on_path))
        .unwrap_or_else(|| env_compat::executable_path(name)))
}

fn executable(path: &Path) -> bool {
    let Ok(metadata) = path.metadata() else {
        return false;
    };
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        if metadata.permissions().mode() & 0o111 == 0 {
            return false;
        }
    }
    metadata.is_file()
}

fn companion(name: &str) -> Option<&'static str> {
    match name {
        "veryl-cosim" => Some("zams-veryl-cosim"),
        "celox-cosim" => Some("zams-celox-cosim"),
        "xezim" => Some("zams-xezim"),
        _ => None,
    }
}

fn sibling(name: &str) -> Option<PathBuf> {
    let exe = std::env::current_exe().ok()?;
    companion(name)
        .into_iter()
        .chain((name != "xezim").then_some(name))
        .map(|candidate| exe.with_file_name(env_compat::executable_path(candidate)))
        .find(|path| executable(path))
}

pub(crate) fn on_path(name: &str) -> Option<PathBuf> {
    let name = env_compat::executable_path(name);
    std::env::split_paths(&std::env::var_os("PATH")?)
        .map(|dir| dir.join(&name))
        .find(|path| executable(path))
        .and_then(|path| std::path::absolute(path).ok())
}

pub(crate) fn vvp_sibling(compiler: &Path) -> Option<PathBuf> {
    compiler
        .parent()
        .filter(|dir| !dir.as_os_str().is_empty())
        .map(|dir| env_compat::executable_path(dir.join("vvp")))
        .filter(|path| executable(path))
}

/// Both older and current Xezim releases support `-V`.
fn xezim_version(bin: &Path) -> Option<(u32, u32, u32)> {
    let output = Command::new(bin).arg("-V").output().ok()?;
    if !output.status.success() {
        return None;
    }
    parse_xezim_version(std::str::from_utf8(&output.stdout).ok()?)
}

fn parse_xezim_version(banner: &str) -> Option<(u32, u32, u32)> {
    let version = banner.lines().next()?.strip_prefix("xezim version ")?;
    if !version.bytes().all(|b| b.is_ascii_digit() || b == b'.') {
        return None;
    }
    let mut parts = version.split('.');
    let mut number = || parts.next()?.parse().ok();
    let version = (number()?, number()?, number()?);
    parts.next().is_none().then_some(version)
}

fn report_selection(flags: &BTreeMap<String, String>, selection: &str) -> std::io::Result<()> {
    // Keep checkpoint diagnostics identical across peers. A profiled run
    // records the selection with the other key=value fields on stdout.
    if flags.contains_key("--profile") {
        writeln!(crate::outcome::stdout(), "auto_backend={selection}")?;
    } else {
        let _ = writeln!(std::io::stderr(), "zams: auto-selected {selection}");
    }
    Ok(())
}

pub(super) fn upgrade(path: &str) -> Box<dyn std::error::Error> {
    let runner = if path.contains("veryl") {
        "veryl"
    } else {
        "celox"
    };
    crate::outcome::input(format!("COSIM-RUNNER-UPGRADE: {path} speaks ZAMS_COSIM_RUNNER_V3 (Zams < 0.24), this host requires V4. Rebuild with cargo install --locked --path tools/zams-cosim-{runner}"))
}
pub(super) fn runner_probe(program: &Path) -> Result<()> {
    let out = Command::new(program)
        .arg("--protocol")
        .output()
        .map_err(|e| start_error(program, e))?;
    if out.stdout.starts_with(b"ZAMS_COSIM_RUNNER_V3") {
        return Err(upgrade(&program.display().to_string()));
    }
    if !out.status.success() || out.stdout != b"ZAMS_COSIM_RUNNER_V4\n" {
        return Err(format!(
            "runner protocol mismatch: {} --protocol expected ZAMS_COSIM_RUNNER_V4, got {:?} ({})",
            program.display(),
            String::from_utf8_lossy(&out.stdout),
            out.status
        )
        .into());
    }
    Ok(())
}
pub(super) fn auto_controller(
    flags: &BTreeMap<String, String>,
    backend: &str,
    name: &str,
) -> Result<PathBuf> {
    let program = sibling(name)
        .or_else(|| companion(name).and_then(on_path))
        .or_else(|| on_path(name))
        .ok_or_else(|| format!(
            "COSIM-BACKEND-MISSING: install zams-{name} beside zams from the {} companion archive or put zams-{name} or {name} on PATH",
            std::env::consts::OS
        ))?;
    report_selection(flags, &format!("{backend} (protocol v4)"))?;
    Ok(program)
}

fn discover_xezim() -> Option<(DigitalBackend, String)> {
    for bin in sibling("xezim")
        .into_iter()
        .chain(on_path("zams-xezim"))
        .chain(on_path("xezim"))
    {
        if let Some((major, minor, patch)) = xezim_version(&bin).filter(|v| *v >= (0, 11, 8)) {
            return Some((
                DigitalBackend::Xezim(bin),
                format!("xezim {major}.{minor}.{patch}"),
            ));
        }
    }
    None
}

fn discover_icarus() -> Option<(DigitalBackend, String)> {
    let compiler = sibling("iverilog").or_else(|| on_path("iverilog"))?;
    vvp_sibling(&compiler).or_else(|| on_path("vvp"))?;
    let banner = Command::new(&compiler)
        .arg("-V")
        .output()
        .ok()
        .filter(|out| out.status.success())
        .map(|out| out.stdout)
        .unwrap_or_default();
    let text = String::from_utf8_lossy(&banner);
    let version = text
        .lines()
        .next()
        .and_then(|line| line.strip_prefix("Icarus Verilog version "))
        .and_then(|v| v.split_whitespace().next())
        .unwrap_or("(unknown version)");
    Some((
        DigitalBackend::Icarus(compiler),
        format!("icarus {version}"),
    ))
}

// A CLI invocation has one design. Clock, port inference, sweeps and compilation
// must all use the same choice, including after a tool has failed.
pub(super) fn auto_sv(
    flags: &BTreeMap<String, String>,
    legacy_env: Option<OsString>,
    needs_portable: impl FnOnce() -> Result<bool>,
) -> Result<DigitalBackend> {
    // A bare compiler override historically means Icarus.
    if let Some(bin) = program_override(flags, legacy_env) {
        return Ok(DigitalBackend::Icarus(bin));
    }
    static SELECTED: std::sync::OnceLock<std::result::Result<DigitalBackend, String>> =
        std::sync::OnceLock::new();
    let selected = SELECTED.get_or_init(|| {
        let portable = needs_portable().map_err(|e| e.to_string())?;
        let xezim = if portable { None } else { discover_xezim() };
        if let Some((bin, selection)) = xezim.or_else(discover_icarus) {
            report_selection(flags, &selection).map_err(|e| e.to_string())?;
            return Ok(bin);
        }
        let install = match std::env::consts::OS {
            "linux" if portable => "run sudo apt install iverilog on Debian/Ubuntu",
            "linux" => "install zams-xezim beside zams from the Linux companion archive or run sudo apt install iverilog on Debian/Ubuntu",
            "macos" => "run brew install icarus-verilog",
            "windows" => "install Icarus Verilog for Windows and add its bin directory to PATH",
            _ => "install the Icarus Verilog package for your platform",
        };
        let requirement = if portable {
            "at --tick 1fs, set portable_udn to true for Xezim or install Icarus (iverilog + vvp) for norton_net"
        } else {
            "need xezim >= 0.11.8 on PATH or Icarus (iverilog + vvp)"
        };
        Err(format!("COSIM-BACKEND-MISSING: {requirement}. {install}"))
    });
    selected.clone().map_err(Into::into)
}

pub(super) fn start_error(program: &Path, error: std::io::Error) -> String {
    let starting = format!("starting {}: {error}", program.display());
    if matches!(
        error.kind(),
        std::io::ErrorKind::NotFound | std::io::ErrorKind::PermissionDenied
    ) {
        format!("COSIM-RUNNER-MISSING: {starting}. Install the executable beside zams or on PATH, or set --digital-bin PATH or ZAMS_DIGITAL_BIN")
    } else {
        starting
    }
}

impl DigitalBackend {
    pub(super) fn from_flags(
        flags: &BTreeMap<String, String>,
        icarus_only: Option<&str>,
    ) -> Result<Self> {
        let unified = unified(flags)?;
        let legacy = flags.get("--xezim-bin");
        let explicit = flags
            .get("--digital-backend")
            .or_else(|| flags.get("--sv-backend"))
            .map(String::as_str);
        if legacy.is_some()
            && (flags.contains_key("--sv-bin") || explicit.is_some_and(|s| s != "xezim"))
        {
            return Err(
                "--xezim-bin selects xezim and conflicts with the supplied SV options".into(),
            );
        }
        let env_backend = env_compat::SV_BACKEND.get().filter(|_| !unified);
        let env_bin = env_compat::SV_BIN
            .selected()
            .filter(|_| !unified)
            .filter(|(name, _)| {
                icarus_only.is_none()
                    || (*name != "XEZIM_BIN"
                        && env_backend.as_deref().is_none_or(|v| v == "icarus"))
            });
        let backend = match (explicit, legacy, env_backend.as_deref()) {
            (Some(name), _, _) => name,
            (_, Some(_), _) => "xezim",
            _ if icarus_only.is_some() => "icarus",
            (_, _, Some(name)) => name
                .to_str()
                .ok_or("SV backend must be icarus, xezim or cmd")?,
            _ if matches!(env_bin, Some(("XEZIM_BIN", _)))
                && !flags.contains_key("--sv-bin")
                && env_compat::DIGITAL_BIN.get().is_none() =>
            {
                "xezim"
            }
            _ => "auto",
        };
        if flags.contains_key("--digital-engine") && backend != "cmd" {
            return Err(ENGINE_BACKENDS.into());
        }
        if backend == "auto" && icarus_only.is_none() && !flags.contains_key("--sv-backend") {
            return auto_sv(flags, env_bin.map(|(_, bin)| bin), || Ok(false));
        }
        if !matches!(backend, "icarus" | "xezim" | "cmd") {
            return Err(format!(
                "unsupported SV backend {backend:?} (expected icarus, xezim or cmd)"
            )
            .into());
        }
        if let Some(command) = icarus_only {
            if backend != "icarus" {
                return Err(format!(
                    "{command} supports only the icarus SV backend (requested {backend})"
                )
                .into());
            }
        }
        let legacy_env = env_bin
            .filter(|(name, _)| *name != "XEZIM_BIN" || backend == "xezim")
            .map(|(_, value)| value);
        Ok(match backend {
            "icarus" => Self::Icarus(program(flags, legacy_env, Some("iverilog"))?),
            "xezim" => Self::Xezim(program(flags, legacy_env, Some("xezim"))?),
            _ => Self::Cmd(program(flags, legacy_env, None)?),
        })
    }

    /// Share the original source directory and search order across port
    /// validation and compilation, even for a DUT rewritten into scratch.
    pub(super) fn include_args(
        &self,
        sources: &[PathBuf],
        dirs: &[PathBuf],
    ) -> Result<Vec<OsString>> {
        let mut args = Vec::new();
        match self {
            // Without relative includes, a header in the caller's working
            // directory can shadow a sibling of the including file.
            Self::Icarus(_) => args.push("-grelative-include".into()),
            Self::Xezim(_) => (),
            Self::Cmd(_) if dirs.is_empty() => return Ok(args),
            Self::Cmd(_) => return Err("--sv-include requires the icarus or xezim backend".into()),
        }
        let mut seen = std::collections::BTreeSet::new();
        let is_icarus = matches!(self, Self::Icarus(_));
        for dir in sources
            .iter()
            .filter_map(|source| source.parent())
            .filter(|dir| seen.insert(*dir))
            .chain(dirs.iter().map(PathBuf::as_path))
        {
            let clean = crate::compile::tool_path(dir);
            let arg = if cfg!(windows) && is_icarus {
                OsString::from(clean.to_string_lossy().replace('\\', "/"))
            } else {
                clean.as_os_str().to_owned()
            };
            args.extend(["-I".into(), arg]);
        }
        Ok(args)
    }

    pub(super) fn prepare(
        &self,
        dir: Scratch,
        top: &str,
        sources: &[&Path],
        boundary: Option<BoundaryRun>,
    ) -> Result<PreparedSv> {
        let mut args: Vec<OsString> = vec!["-s".into(), top.into()];
        let vpi = match &boundary {
            Some(BoundaryRun::Harness {
                vpi, include_args, ..
            }) => {
                if matches!(self, Self::Icarus(_)) {
                    // Icarus otherwise parses specify paths but drops their delays.
                    args.push("-gspecify".into());
                }
                args.extend_from_slice(include_args);
                vpi.as_ref()
            }
            _ => None,
        };
        let mut harness_modules = None;
        let harness_stop_fs = match (self, &boundary) {
            (Self::Icarus(_) | Self::Xezim(_), Some(BoundaryRun::Harness { stop_fs, .. })) => {
                Some(*stop_fs)
            }
            _ => None,
        };
        match (self, boundary.as_ref()) {
            (Self::Xezim(_), Some(run)) => {
                let max_ns = match run {
                    BoundaryRun::DutDriven { stop, protocol, .. } => match protocol {
                        PinProtocol::Rerun => stop.0.div_ceil(1000),
                        // Xezim exits successfully at --max-time even with pending checks.
                        // Cover the entire 64-bit femtosecond clock for forall.
                        PinProtocol::Forall => u64::MAX.div_ceil(1_000_000),
                    },
                    // Include the final NBA updates and the harness's 1 fs exit delay.
                    BoundaryRun::Harness {
                        stop_fs,
                        check_timescales,
                        ..
                    } => {
                        harness_modules = Some(check_timescales);
                        stop_fs / 1_000_000 + 1
                    }
                };
                let runtime = [
                    "--error-exit".into(),
                    "--max-time".into(),
                    format!("{max_ns}ns").into(),
                ];
                args.splice(0..0, runtime);
                args.extend(XEZIM_HARNESS_DEFINES.iter().map(OsString::from));
                if let BoundaryRun::DutDriven { width, .. } = run {
                    args.extend(["-D".into(), format!("AMS_WIDTH={width}").into()]);
                }
            }
            (_, Some(BoundaryRun::DutDriven { width, stop, .. })) => {
                args.extend([
                    "-s".into(),
                    "ams_deadline".into(),
                    format!("-DAMS_WIDTH={width}").into(),
                    format!("-DAMS_STOP_PS={}", stop.0).into(),
                ]);
            }
            _ => {}
        }
        let is_icarus = matches!(self, Self::Icarus(_));
        args.extend(sources.iter().map(|path| {
            let clean = crate::compile::tool_path(path);
            if cfg!(windows) && is_icarus {
                OsString::from(clean.to_string_lossy().replace('\\', "/"))
            } else {
                clean.into_owned().into_os_string()
            }
        }));
        let program = match (self, harness_modules) {
            (Self::Icarus(compiler), _) => {
                let image = crate::compile::tool_path(&dir.0.join("sim.vvp")).into_owned();
                let build = Command::new(compiler)
                    .args(["-g2012", "-o"])
                    .arg(&image)
                    .args(&args)
                    .output()
                    .map_err(|e| start_error(compiler, e))?;
                if !build.status.success() {
                    return Err(format!(
                        "Icarus compilation failed: {}",
                        String::from_utf8_lossy(&build.stderr)
                    )
                    .into());
                }
                args = vec!["-n".into(), image.into_os_string()];
                if let Some((lib, _)) = vpi {
                    args.splice(1..1, ["-m".into(), lib.as_os_str().to_owned()]);
                }
                vvp_sibling(compiler).unwrap_or_else(|| "vvp".into())
            }
            (Self::Xezim(bin), Some(modules)) => {
                let image = dir.0.join("cosim.xezbc");
                let mut libraries = Vec::new();
                if let Some((lib, _)) = vpi {
                    libraries.extend([OsString::from("--vpi-lib"), lib.as_os_str().to_owned()]);
                }
                let build = Command::new(bin)
                    .args(["--compile", "-o"])
                    .arg(&image)
                    .args(&libraries)
                    .args(&args)
                    .env("XEZIM_COV_DB", dir.0.join("compile-coverage.json"))
                    .output()
                    .map_err(|e| start_error(bin, e))?;
                if !build.status.success() {
                    return Err(format!(
                        "Xezim compilation failed: {}",
                        String::from_utf8_lossy(&build.stderr)
                    )
                    .into());
                }
                let diagnostics = String::from_utf8_lossy(&build.stderr);
                for module in modules {
                    if diagnostics
                        .contains(&format!("module '{module}' has no timescale directive"))
                    {
                        return Err(untimed_delay(module).into());
                    }
                }
                args = libraries;
                args.push(image.into_os_string());
                bin.clone()
            }
            (Self::Xezim(bin) | Self::Cmd(bin), _) => bin.clone(),
        };
        Ok(PreparedSv {
            _dir: dir.into(),
            program: program.into(),
            args,
            xezim: matches!(self, Self::Xezim(_)),
            vpi: vpi.map(|(_, schema)| *schema),
            harness_stop_fs,
        })
    }
}

// A host-scheduled peer drives the same scheduler callback as a line peer,
// but owns the request/reply sequence on the child pipes.
pub(super) type Dispatch<'a> = dyn FnMut(PeerOutput, &mut Reply) -> Result<()> + 'a;
pub(super) trait HostProtocol: Send + Sync {
    fn exchange(
        &self,
        input: BufReader<std::process::ChildStdout>,
        output: std::process::ChildStdin,
        handle: &mut Dispatch<'_>,
    ) -> Result<()>;
}

#[derive(Clone)]
struct Program {
    path: PathBuf,
    runner: Option<std::sync::Arc<dyn HostProtocol>>,
}

impl<P: Into<PathBuf>> From<P> for Program {
    fn from(path: P) -> Self {
        Self {
            path: path.into(),
            runner: None,
        }
    }
}

#[derive(Clone)]
pub(super) struct PreparedSv {
    _dir: std::sync::Arc<Scratch>,
    program: Program,
    args: Vec<OsString>,
    pub(super) xezim: bool,
    vpi: Option<VpiSchema>,
    harness_stop_fs: Option<u64>,
}

#[derive(Debug)]
pub(crate) struct PeerStartError(String);

impl std::fmt::Display for PeerStartError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}
impl std::error::Error for PeerStartError {}

pub(super) enum PeerOutput<'a> {
    Line(&'a str),
    // IEEE 1800 §21.2.1: %c can emit arbitrary bytes.
    Text(&'a [u8]),
    // Never reinterpret a continuation as a frame or blank separator.
    Chunk(&'a [u8]),
}

const FRAME_PREFIX: &str = "ZAMS_COSIM ";

impl PeerOutput<'_> {
    // Rust's unsigned parser also accepts a leading '+'. Keep live SV
    // frames consistent with the checkpoint, VPI and controller readers.
    fn check_sv_tick(&self) -> Result<()> {
        let Self::Line(raw) = self else {
            return Ok(());
        };
        if let Some(frame) = line_body(raw).strip_prefix(FRAME_PREFIX) {
            let tick = frame.split(' ').next().unwrap();
            if tick.is_empty() || !tick.bytes().all(|b| b.is_ascii_digit()) {
                return Err("expected unsigned decimal SV tick".into());
            }
        }
        Ok(())
    }

    // Controller stdout carries only protocol frames. Check the original
    // bytes before the SV path normalizes CRLF or forwards DUT messages.
    pub(super) fn controller_frame(&self) -> Result<&str> {
        let raw = match self {
            Self::Line(raw) => *raw,
            Self::Chunk(_) => return Err("controller frame exceeds size limit".into()),
            Self::Text(_) => return Err("invalid controller frame header".into()),
        };
        let line = raw
            .strip_suffix('\n')
            .filter(|s| s.bytes().all(|b| matches!(b, b' '..=b'~')))
            .ok_or("expected a printable ASCII controller frame ending in LF")?;
        if line == "ZAMS_COSIM_UDN_V4" {
            // Only the negotiated typed adapter can signal Norton readiness.
            return Ok(line);
        }
        Ok(line
            .strip_prefix(FRAME_PREFIX)
            .ok_or("invalid controller frame header: protocol mismatch (expected V4 adapter)")?)
    }
}

#[derive(Default)]
struct PeerLines {
    line: Vec<u8>,
    streaming: bool,
}

impl PeerLines {
    // EOF is a transport observation. Only the protocol owner knows whether
    // it has committed its final exchange.
    fn next(&mut self, reader: &mut impl BufRead, limit: usize) -> Result<Option<PeerOutput<'_>>> {
        self.line.clear();
        let n = reader
            .take(limit as u64 + 1)
            .read_until(b'\n', &mut self.line)?;
        let line = self.line.as_slice();
        if n == 0 {
            return Ok(None);
        }
        let output = if !self.streaming && line.starts_with(b"ZAMS_COSIM") {
            if n > limit {
                return Err("SV protocol line exceeds frame size limit".into());
            }
            if !line.ends_with(b"\n") {
                return Err(PeerEof::awaiting("a protocol frame ending in LF").into());
            }
            if !line.is_ascii() {
                return Err("expected an ASCII SV protocol frame".into());
            }
            PeerOutput::Line(std::str::from_utf8(line)?)
        } else if self.streaming || n > limit {
            self.streaming = !line.ends_with(b"\n");
            PeerOutput::Chunk(line)
        } else {
            PeerOutput::Text(line)
        };
        Ok(Some(output))
    }
}

// VPI uses a separate socket with its own completion checks.
#[cfg(any(unix, test))]
fn read_peer_output(
    mut reader: impl BufRead,
    limit: usize,
    mut handle: impl FnMut(PeerOutput<'_>) -> Result<()>,
) -> Result<()> {
    let mut lines = PeerLines::default();
    while let Some(output) = lines.next(&mut reader, limit)? {
        handle(output)?;
    }
    Ok(())
}

pub(super) type Reply = Option<Box<dyn std::io::Write>>;

#[derive(Debug)]
pub(super) struct PeerEof {
    expected: &'static str,
    pub(super) at: Option<String>,
    pub(super) exit_error: Option<Box<dyn std::error::Error>>,
}

impl PeerEof {
    pub(super) fn awaiting(expected: &'static str) -> Self {
        Self {
            expected,
            at: None,
            exit_error: None,
        }
    }
}

impl std::fmt::Display for PeerEof {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(at) = &self.at {
            write!(f, "SV stopped before exchange at {at}: ")?;
        }
        write!(
            f,
            "digital peer closed stdout (unexpected EOF awaiting {})",
            self.expected
        )?;
        if let Some(error) = &self.exit_error {
            write!(f, ": {error}")?;
        }
        Ok(())
    }
}
impl std::error::Error for PeerEof {}

pub(super) const EXIT_GRACE: Duration = Duration::from_secs(2);

pub(super) fn check_peer_exit(status: std::process::ExitStatus) -> Result<()> {
    if status.success() {
        Ok(())
    } else {
        Err(format!("SV simulation exited with {status}").into())
    }
}

fn wait_with_deadline(child: &mut Child) -> Result<()> {
    let deadline = Instant::now() + EXIT_GRACE;
    loop {
        if let Some(status) = child.try_wait()? {
            return check_peer_exit(status);
        }
        if Instant::now() >= deadline {
            return Err("timed out waiting for digital peer to exit".into());
        }
        std::thread::sleep(Duration::from_millis(2));
    }
}

fn finish(mut child: Child, result: Result<()>) -> Result<()> {
    let result = match result {
        Ok(()) => wait_with_deadline(&mut child),
        Err(mut error) => {
            // Pipe EOF can precede process exit. Keep the typed EOF so the
            // scheduler can still attach the outstanding exchange time.
            if let Some(eof) = error.downcast_mut::<PeerEof>() {
                eof.exit_error = wait_with_deadline(&mut child).err();
            }
            Err(error)
        }
    };
    if result.is_err() && !matches!(child.try_wait(), Ok(Some(_))) {
        // A command wrapper can leave descendants holding inherited stderr.
        // Pipe peers own a private process group. Signal it while the leader
        // is unreaped, then always kill and reap the direct child ourselves.
        #[cfg(unix)]
        let _ = Command::new("/bin/kill")
            .args(["-KILL", "--", &format!("-{}", child.id())])
            .stderr(Stdio::null())
            .status();
        let _ = child.kill();
        let _ = child.wait();
    }
    result
}

impl PreparedSv {
    pub(super) fn checkpoint_command(&self) -> Result<String> {
        let path = &self.program.path;
        let resolved = if path.components().count() == 1 {
            on_path(&path.to_string_lossy()).unwrap_or_else(|| path.clone())
        } else {
            path.clone()
        };
        let engine = if resolved.is_file() {
            crate::compile::digest(std::io::BufReader::new(std::fs::File::open(resolved)?))?
        } else {
            path.display().to_string()
        };
        // Icarus receives a tool path without the Windows verbatim prefix.
        // Other runners can use the original canonical scratch path.
        let private = self._dir.0.to_string_lossy();
        let tool_dir = crate::compile::tool_path(&self._dir.0);
        let args = self
            .args
            .iter()
            .map(|arg| {
                let arg = arg.to_string_lossy().replace(private.as_ref(), "<scratch>");
                if tool_dir.as_ref() != self._dir.0 {
                    arg.replace(tool_dir.to_string_lossy().as_ref(), "<scratch>")
                } else {
                    arg
                }
            })
            .collect::<Vec<_>>();
        Ok(format!("{engine} {args:?}"))
    }
}

impl PreparedSv {
    pub(super) fn is_icarus_harness(&self) -> bool {
        // Only the two compiled SV harnesses take the stop-time plusarg.
        self.harness_stop_fs.is_some() && !self.xezim
    }

    pub(super) fn with_protocol(mut self, runner: impl HostProtocol + 'static) -> Self {
        self.program.runner = Some(std::sync::Arc::new(runner));
        self
    }

    /// Command wrappers own their compilation and receive a regenerated harness.
    pub(super) fn retime_harness(&mut self, stop_fs: u64) -> bool {
        if let Some(stop) = &mut self.harness_stop_fs {
            *stop = stop_fs;
            true
        } else {
            false
        }
    }

    pub(super) fn command(&self, dir: &Scratch, isolated: bool) -> Result<Command> {
        let program = if isolated && self.program.path.components().count() > 1 {
            std::path::absolute(&self.program.path)?
        } else {
            self.program.path.clone()
        };
        let mut command = Command::new(program);
        env_compat::set_child_temp_dir(&mut command, &dir.0);
        if let Some(fs) = self.harness_stop_fs {
            if self.xezim {
                command.args([
                    "--error-exit",
                    "--max-time",
                    &format!("{}ns", fs / 1_000_000 + 1),
                ]);
            }
            command.args(&self.args).arg(format!("+ZAMS_STOP_FS={fs}"));
        } else {
            command.args(&self.args);
        }
        if self.xezim || isolated {
            command.env("XEZIM_COV_DB", dir.0.join("coverage.json"));
            command.env("XEZIM_CACHE_DIR", dir.0.join("cache"));
        }
        Ok(command)
    }

    /// Process stdout in order, with a live reply pipe for boundary requests.
    /// Reap the simulator even when the peer sends an invalid frame.
    pub(super) fn exchange_lines(
        &self,
        mut handle: impl FnMut(&str, &mut Reply) -> Result<()>,
    ) -> Result<()> {
        self.exchange_wire_lines(false, false, 1024 * 1024, |output, reply| match output {
            PeerOutput::Line(raw) => handle(line_body(raw), reply),
            PeerOutput::Text(_) | PeerOutput::Chunk(_) => Err("expected SV protocol frame".into()),
        })
    }

    /// Preserve the peer's exact line terminator for checkpoint verification.
    pub(super) fn exchange_wire_lines(
        &self,
        isolated: bool,
        _mute: bool,
        max_line: usize,
        mut handle: impl FnMut(PeerOutput, &mut Reply) -> Result<()>,
    ) -> Result<()> {
        if let Some(_schema) = self.vpi {
            #[cfg(unix)]
            return vpi::exchange(self, _schema, isolated, _mute, max_line, handle);
            #[cfg(not(unix))]
            return Err("--sync vpi requires Unix".into());
        }
        let (_dir, mut child) = self
            .spawn(isolated)
            .map_err(|e| PeerStartError(e.to_string()))?;
        let mut stdout = BufReader::new(child.stdout.take().unwrap());
        let stdin = child.stdin.take().unwrap();
        let result = if let Some(runner) = &self.program.runner {
            runner.exchange(stdout, stdin, &mut handle)
        } else {
            let mut lines = PeerLines::default();
            let mut reply: Reply = Some(Box::new(LineWriter::new(stdin)));
            (|| loop {
                match lines.next(&mut stdout, max_line)? {
                    Some(output) => {
                        output.check_sv_tick()?;
                        handle(output, &mut reply)?;
                    }
                    // Only the scheduler can close the reply pipe after its final ACK.
                    None if reply.is_none() => return Ok(()),
                    None => return Err(PeerEof::awaiting("SV protocol termination").into()),
                }
            })()
        };
        finish(child, result)
    }

    pub(super) fn spawn(&self, isolated: bool) -> Result<(Scratch, Child)> {
        let dir = Scratch::new()?;
        let mut command = self.command(&dir, isolated)?;
        #[cfg(unix)]
        std::os::unix::process::CommandExt::process_group(&mut command, 0);
        let child = command
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .map_err(|e| start_error(&self.program.path, e))?;
        Ok((dir, child))
    }
}

pub(super) fn untimed_delay(module: &str) -> String {
    format!(
        "COSIM-UNTIMED-DELAY: {module} uses a delay without an effective `timescale or timeunit"
    )
}

pub(super) fn line_body(raw: &str) -> &str {
    raw.strip_suffix('\n')
        .map_or(raw, |line| line.strip_suffix('\r').unwrap_or(line))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_batch_must_share_one_time_inside_the_certified_interval() -> Result<()> {
        let check = |times: &[u128]| {
            crossing_time(
                PhysTime(1)..PhysTime(4),
                times.iter().copied().map(PhysTime),
            )
        };
        for bad in [&[][..], &[0], &[4], &[2, 3], &[3, 2]] {
            assert!(check(bad).is_err());
        }
        assert_eq!(check(&[1, 1])?, PhysTime(1));
        assert_eq!(check(&[3])?, PhysTime(3));
        Ok(())
    }

    #[test]
    fn invalid_word_does_not_consume_lower_pin_changes() -> Result<()> {
        let mut pins = [Some(Logic::Low); 4];
        for bad in ["?1xz", "01xz0", "1xz", "0é1"] {
            assert!(drive_changes(&mut pins, bad).is_err());
            assert_eq!(pins, [Some(Logic::Low); 4]);
        }
        let changes = drive_changes(&mut pins, "01xz")?;
        assert_eq!(changes.len(), 3);
        for (i, bit) in [Logic::Z, Logic::X, Logic::High].into_iter().enumerate() {
            assert_eq!(changes[i].slot as usize, i);
            assert_eq!(changes[i].value, bit.value());
            assert_eq!(pins[i], Some(bit));
        }
        assert!(drive_changes(&mut pins, "01xz")?.is_empty());
        Ok(())
    }

    #[test]
    fn oversized_dut_output_streams_without_treating_its_tail_as_a_frame() -> Result<()> {
        let text = [b'a'; 65];
        let input = [&text[..], b"ZAMS_COSIM 0\n", b"ZAMS_COSIM 1\r\n"].concat();
        let mut chunks = Vec::new();
        let mut lines = Vec::new();
        read_peer_output(&input[..], 64, |output| {
            match output {
                PeerOutput::Text(chunk) | PeerOutput::Chunk(chunk) => {
                    assert!(chunk.len() <= 65);
                    chunks.extend_from_slice(chunk);
                }
                PeerOutput::Line(line) => lines.push(line.to_owned()),
            }
            Ok(())
        })?;
        assert_eq!(lines, ["ZAMS_COSIM 1\r\n"]);
        assert_eq!(chunks, input[..input.len() - lines[0].len()]);
        let oversized = [b"ZAMS_COSIM 0 ".as_slice(), &text].concat();
        let mut unread = oversized.as_slice();
        let err =
            read_peer_output(&mut unread, 64, |_| panic!("accepted oversized frame")).unwrap_err();
        assert!(err.to_string().contains("frame size limit"));
        assert_eq!(unread.len(), oversized.len() - 65);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn simultaneous_spawns_have_private_coverage_files() -> Result<()> {
        let peer = PreparedSv {
            _dir: Scratch::new()?.into(),
            program: "sh".into(),
            args: vec!["-c".into(), r#"pwd > "$XEZIM_COV_DB""#.into()],
            xezim: true,
            harness_stop_fs: None,
            vpi: None,
        };
        let (first, mut a) = peer.spawn(true)?;
        let (second, mut b) = peer.spawn(true)?;
        assert!(a.wait()?.success() && b.wait()?.success());
        assert_ne!(first.0, second.0);
        for dir in [first, second] {
            let path = std::fs::read_to_string(dir.0.join("coverage.json"))?;
            assert_eq!(Path::new(path.trim_end()), std::env::current_dir()?);
        }
        Ok(())
    }

    #[test]
    fn icarus_image_can_spawn_again_after_the_source_is_removed() -> Result<()> {
        let dir = Scratch::new()?;
        let source = dir.0.join("bench.sv");
        std::fs::write(
            &source,
            "module bench; initial $display(\"fresh\"); endmodule",
        )?;
        let prepared =
            DigitalBackend::Icarus("iverilog".into()).prepare(dir, "bench", &[&source], None)?;
        std::fs::remove_file(source)?;
        for _ in 0..2 {
            let (_dir, child) = prepared.spawn(true)?;
            let run = child.wait_with_output()?;
            assert!(run.status.success());
            assert_eq!(line_body(std::str::from_utf8(&run.stdout)?), "fresh");
        }
        Ok(())
    }
}
