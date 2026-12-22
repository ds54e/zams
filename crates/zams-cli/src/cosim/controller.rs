//! External zero-delay controllers exchange public deadlines over stdio.
//!
//! `--digital-protocol auto` probes V2 and accepts a V1-only controller.
//! By default use the advertised stream. Legacy cmd wrappers keep V1.
//! V2 defaults to the map's logic, then real bindings in each direction.
//! `--runner-a2d "data:129 sample:real g,i:norton_net"` and `--runner-d2a`
//! override the grouping in wire order. Logic consumes mapped bits low
//! first, so three consecutive 64, 64 and 1 bit entries can bind data.
use super::{
    io::{Binding, RunnerV2},
    Flags, Mode, PreparedSv, Result, Scratch, Session,
};
use crate::{
    digital::{self, PeerOutput, Reply},
    env_compat,
};
use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, BTreeSet},
    ffi::OsString,
    fs,
    io::{BufRead, Write},
    path::PathBuf,
    process::{ChildStdin, ChildStdout, Command},
    rc::Rc,
};
use zams_vams::VerylProject;

pub(super) struct Controller {
    pub(super) companion: bool,
    pub(super) wide_ports: bool,
    single_celox_sv: bool,
    check_processes: bool,
    program: PathBuf,
    source_args: Vec<OsString>,
    top: String,
    protocol: Option<String>,
    default: std::sync::OnceLock<digital::RunnerProtocol>,
    inputs: Option<String>,
    outputs: Option<String>,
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

// The codec checks typed field counts and values against the bindings.
// Independently check the packed vector against the scheduler's slot count.
fn validate_vector(fields: &str, width: usize) -> Result<()> {
    let bits = fields.split(' ').next().unwrap();
    if bits.len() != width.max(1)
        || (width == 0 && bits != "0")
        || !bits.bytes().all(|b| b"01xz".contains(&b))
    {
        return Err("invalid V2 controller vector".into());
    }
    Ok(())
}

pub(super) fn validate_senses(bits: &str, width: usize) -> Result<()> {
    if TYPED.get() {
        return validate_vector(bits, width);
    }
    if !two_state(bits, width) {
        return Err("invalid two-state controller sense vector".into());
    }
    Ok(())
}

// Validate all samples before replay, ADC edge selection or latch updates.
pub(super) fn validate_frame(frame: &str, width: usize, split: bool, adc: bool) -> Result<()> {
    if TYPED.get() && frame == "ZAMS_COSIM_UDN_V1" {
        return Ok(());
    }
    let (tick, fields) = frame
        .split_once(' ')
        .map_or((frame, None), |(t, f)| (t, Some(f)));
    if !tick.bytes().all(|b| b.is_ascii_digit()) || tick.parse::<u64>().is_err() {
        return Err("invalid controller tick".into());
    }
    let Some(fields) = fields else {
        return Ok(());
    };
    if TYPED.get() {
        return validate_vector(fields, width);
    }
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
    if let Some(version) = flags.get("--digital-protocol") {
        if !matches!(version.as_str(), "v1" | "v2" | "auto") {
            return Err("--digital-protocol requires v1, v2 or auto".into());
        }
        if !requested(flags) {
            return Err("--digital-protocol requires a controller backend".into());
        }
    }
    if (flags.contains_key("--runner-a2d") || flags.contains_key("--runner-d2a"))
        && (!requested(flags) || flags.get("--digital-protocol").is_some_and(|v| v == "v1"))
    {
        return Err("typed bindings require --digital-protocol auto or v2".into());
    }
    if flags.contains_key("--digital-engine") {
        let backend = flags.get("--digital-backend").map(String::as_str);
        let automatic_sv = matches!(backend, None | Some("auto")) && sv(flags) && !mixed(flags);
        if automatic_sv || matches!(backend, Some("icarus" | "xezim" | "verilator")) {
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
            "auto" | "icarus" | "xezim" | "verilator" | "veryl" | "celox" | "cmd" => (),
            _ => {
                let choices = "auto, icarus, xezim, verilator, veryl, celox or cmd";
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
        || (flags.contains_key("--digital-protocol") && flags.get("--digital-backend").is_some_and(|b| b == "cmd"))
        // Clock selection precedes discovery of the deck's Veryl project.
        || (!sv(flags) && flags.get("--digital-backend").is_some_and(|b| b == "auto"))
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
        .map_or("auto", String::as_str);
    let automatic = backend == "auto";
    let backend = match backend {
        "auto" if mixed(flags) => "celox",
        "auto" => "veryl",
        name => name,
    };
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
    let (source_args, check_processes) = source_args(flags, backend, includes, &projects)?;
    let protocol = flags.get("--digital-protocol").cloned();
    let (program, advertised) = match (automatic, default) {
        (true, Some(name)) => digital::program_override(flags, legacy_env).map_or_else(
            || digital::auto_controller(flags, backend, name),
            |bin| Ok((bin, None)),
        )?,
        _ => {
            let legacy = backend == "cmd" && protocol.is_none();
            (
                digital::program(flags, legacy_env, default)?,
                legacy.then_some(digital::RunnerProtocol::V1),
            )
        }
    };
    Ok(Some(Controller {
        companion: matches!(backend, "celox" | "veryl"),
        wide_ports: backend == "celox" && protocol.as_deref() != Some("v1"),
        check_processes,
        single_celox_sv: backend == "celox"
            && flags.contains_key("--sv")
            && !mixed(flags)
            && !flags.contains_key("-f"),
        program,
        source_args,
        top: top.clone(),
        protocol,
        default: advertised
            .map(std::sync::OnceLock::from)
            .unwrap_or_default(),
        inputs: flags.get("--runner-a2d").cloned(),
        outputs: flags.get("--runner-d2a").cloned(),
    }))
}

// Resolve once so interface discovery and event execution see the same files
// in the same order, even when the runner starts in an isolated directory.
fn source_args(
    flags: &Flags,
    backend: &str,
    includes: &[PathBuf],
    projects: &BTreeSet<&PathBuf>,
) -> Result<(Vec<OsString>, bool)> {
    let canonical = |path: PathBuf| -> Result<OsString> {
        Ok(path
            .canonicalize()
            .map_err(|e| format!("{}: {e}", path.display()))?
            .into_os_string())
    };
    let mut args = Vec::new();
    digital::engine_args(flags, &mut args);
    let (mut rising, mut falling) = (false, false);
    let mixed = mixed(flags);
    if mixed || ((backend == "celox" || flags.contains_key("--digital-protocol")) && sv(flags)) {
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
            // Scan the same resolved sources for positional and -f projects.
            // Only the runner can tell whether the edges share a driver.
            if backend == "celox" && !(rising && falling) {
                let source = fs::read(&path)?;
                let text = String::from_utf8_lossy(&source);
                rising |= text.contains("posedge");
                falling |= text.contains("negedge");
            }
            if mixed {
                args.push("--sv-source".into());
            }
            args.push(canonical(path)?);
        }
        if !mixed {
            return Ok((args, rising && falling));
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
    Ok((args, rising && falling))
}

impl Controller {
    pub(super) fn celox_source(&self) -> Option<&std::path::Path> {
        self.single_celox_sv
            .then(|| std::path::Path::new(self.source_args.last().unwrap()))
    }

    // Veryl inputs follow all SV arguments, including for mixed designs.
    // Use the resolved path so implicit project discovery is covered too.
    pub(super) fn veryl_manifest(&self) -> Option<PathBuf> {
        let path = PathBuf::from(self.source_args.last()?);
        if path.is_dir() {
            Some(path.join("Veryl.toml"))
        } else {
            path.ends_with("Veryl.toml").then_some(path)
        }
    }

    // The runner emits an ANSI declaration for ACMI inference. Only the
    // declaration is tokenized here, the runner executes the original sources.
    pub(super) fn interface(&self) -> Result<String> {
        // Before lowering, the runner cannot elaborate the SV nettype.
        // Inspect the same literal header used by the scratch adapter.
        if let Some(path) = self.celox_source() {
            let source = fs::read_to_string(path)?;
            if super::ports::tokens(&source).contains(&"norton_net") {
                return Ok(source);
            }
        }
        // Request the default with the declaration to avoid a separate probe
        // on older ACMI wrappers that only accept --emit-ports and --event.
        let mut command = Command::new(&self.program);
        let discover = self.protocol.is_none() && self.default.get().is_none();
        if discover {
            command.env("ZAMS_COSIM_PORTS_PROTOCOL", "1");
        }
        let output = command
            .args(["--emit-ports", "--top", &self.top])
            .args(&self.source_args)
            .output()
            .map_err(|e| digital::start_error(&self.program, e))?;
        if !output.status.success() {
            let diagnostic = String::from_utf8_lossy(&output.stderr);
            if diagnostic.contains("is a process, which Simulator does not run") {
                return Err("Celox cannot run this SystemVerilog process. For dual-edge logic with posedge and negedge blocks driving the same variable, use --digital-backend icarus, xezim or verilator.".into());
            }
            return Err(format!("controller interface: {diagnostic}").into());
        }
        let declaration = String::from_utf8(output.stdout)?;
        if discover {
            // Legacy runners omit the banner. An explicit unknown version
            // must fail just as it would on the standalone protocol probe.
            let prefix = super::io::PROTOCOL_V2.trim_end_matches(char::is_numeric);
            let banner = declaration
                .lines()
                .next()
                .and_then(|line| line.trim_start().strip_prefix("//"))
                .map(str::trim)
                .filter(|line| line.starts_with(prefix));
            let version = match banner {
                Some(v) => digital::RunnerProtocol::parse(v.as_bytes()).ok_or_else(|| {
                    format!(
                        "runner protocol mismatch from {}: {v:?}",
                        self.program.display()
                    )
                })?,
                None => digital::RunnerProtocol::V1,
            };
            self.default.get_or_init(|| version);
        }
        Ok(declaration)
    }

    pub(super) fn prepare(&self, session: &Session) -> Result<PreparedSv> {
        let map = &session.map;
        if session.vpi {
            return Err("external controller conflicts with SV simulator options".into());
        }
        // Let Celox elaborate potentially dual-edge designs before opening
        // the event stream. Independent registers on opposite edges are valid.
        if self.check_processes {
            self.interface()?;
        }
        let explicit = match super::backend::stream(
            &self.program,
            self.protocol.as_deref(),
            self.default.get().copied(),
            map.adc.is_some() || (!map.io.is_empty() && !self.companion),
        )? {
            super::backend::Stream::V2 { alias } => return self.prepare_v2(session, alias),
            super::backend::Stream::V1 { explicit } => explicit,
        };
        if self.inputs.is_some() || self.outputs.is_some() {
            return Err("V1 runner does not support typed V2 bindings".into());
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
        if explicit {
            args.extend(["--protocol-version".into(), "1".into()]);
        }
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

// The scheduler's existing callbacks validate V1 on both live and replayed
// exchanges. Scope the typed validation to this synchronous callback, including
// scalar workers running other sessions concurrently.
thread_local! {
    static TYPED: Cell<bool> = const { Cell::new(false) };
}

#[derive(Clone, Default)]
struct Capture(Rc<RefCell<Vec<u8>>>);

impl Write for Capture {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0.borrow_mut().extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl digital::HostProtocol for RunnerV2 {
    // OPEN and grant stay local. The scheduler also services private renewals
    // before returning the next public grant. Only Sense/Drive cross the pipe.
    fn exchange(
        &self,
        mut input: std::io::BufReader<ChildStdout>,
        mut output: ChildStdin,
        handle: &mut digital::Dispatch<'_>,
    ) -> Result<()> {
        // Peek without consuming. Only EOF after the final Drive is normal.
        fn expect(input: &mut impl BufRead, phase: &'static str) -> Result<()> {
            if input.fill_buf()?.is_empty() {
                return Err(digital::PeerEof::awaiting(phase).into());
            }
            Ok(())
        }
        expect(&mut input, "capabilities")?;
        self.negotiate(&mut input, &mut output)?;
        let capture = Capture::default();
        let mut reply: Reply = Some(Box::new(capture.clone()));
        let mut deliver = |line: &str| -> Result<()> {
            struct Restore(bool);
            impl Drop for Restore {
                fn drop(&mut self) {
                    TYPED.set(self.0);
                }
            }
            let _guard = Restore(TYPED.replace(true));
            handle(PeerOutput::Line(line), &mut reply)
        };
        if self.udn {
            // No SV nettype resolver is involved. The successful typed
            // handshake supplies the scheduler's Norton readiness signal.
            deliver("ZAMS_COSIM_UDN_V1\n")?;
        }
        let mut dispatch = |line: &str| -> Result<String> {
            deliver(line)?;
            let mut bytes = capture.0.take();
            if bytes.pop() != Some(b'\n') {
                return Err("missing V2 scheduler reply".into());
            }
            Ok(String::from_utf8(bytes)?)
        };
        let mut tick = 0;
        loop {
            let senses = dispatch(&format!("ZAMS_COSIM {tick}\n"))?;
            self.sense(&mut output, tick, &senses)?;
            expect(&mut input, "Drive")?;
            let frame = self.drive_frame(&mut input, tick)?;
            let grant = dispatch(&frame)?;
            if tick == self.stop {
                break;
            }
            let next = match self.period {
                Some(period) => tick.saturating_add(period).min(self.stop),
                None => grant.parse()?,
            };
            if next <= tick || next > self.stop {
                return Err(format!("invalid V2 deadline {next} at tick {tick}").into());
            }
            tick = next;
        }
        drop(output);
        if !input.fill_buf()?.is_empty() {
            return Err("unexpected V2 runner output after final Drive".into());
        }
        Ok(())
    }
}

// Optional ordered Celox specs let consecutive map entries share one wide
// port (e.g. 64 + 64 + 1 -> data:129), or two RNM words form G,I:norton_net.
// Map logic slots start at bit zero. RNM slots retain their own map order.
fn bindings(
    args: &mut Vec<OsString>,
    option: &str,
    specs: Option<&str>,
    ports: &[super::Port],
    aliases: &BTreeMap<String, String>,
    real: Vec<String>,
    real_words: usize,
) -> Result<Vec<Binding>> {
    let names: Vec<_> = match specs {
        Some(text) => text.split_ascii_whitespace().map(String::from).collect(),
        None => ports
            .iter()
            .map(|p| {
                format!(
                    "{}:{}",
                    aliases.get(&p.name).unwrap_or(&p.name),
                    p.nodes.len()
                )
            })
            .chain(real)
            .collect(),
    };
    let mut logic = super::width(ports);
    let mut words = real_words;
    let mut result = Vec::new();
    for spec in names {
        let spec = match spec.strip_suffix(":wreal") {
            Some(name) => format!("{name}:real"),
            None => spec,
        };
        let (name, kind) = spec
            .split_once(':')
            .ok_or("expected PORT:WIDTH, PORT:real or G,I:norton_net")?;
        let binding = match kind {
            "real" => {
                words = words.checked_sub(1).ok_or("extra V2 real binding")?;
                Binding::Real
            }
            "norton_net" => {
                let (g, i) = name.split_once(',').ok_or("expected G,I:norton_net")?;
                super::map::identifier(g)?;
                super::map::identifier(i)?;
                words = words.checked_sub(2).ok_or("extra V2 Norton binding")?;
                Binding::Norton
            }
            _ => {
                let width: u32 = kind.parse()?;
                if width == 0 {
                    return Err("zero V2 logic width".into());
                }
                logic = logic
                    .checked_sub(width as usize)
                    .ok_or("V2 binding exceeds mapped logic width")?;
                Binding::Logic(width)
            }
        };
        if binding != Binding::Norton {
            super::map::identifier(name)?;
        }
        args.extend([option.into(), spec.into()]);
        result.push(binding);
    }
    if logic != 0 || words != 0 {
        return Err(format!(
            "incomplete V2 {option} bindings: {logic} bits and {words} real words left"
        )
        .into());
    }
    Ok(result)
}

impl Controller {
    fn prepare_v2(&self, session: &Session, alias: bool) -> Result<PreparedSv> {
        let map = &session.map;
        if map.adc.is_some() {
            return Err("V2 does not provide ADC samples".into());
        }
        if map.io.iter().any(|model| model.raw) {
            return Err("external controller requires split IO bindings".into());
        }
        let mut args = Vec::new();
        if alias {
            args.push("--v2".into());
        }
        args.push("--stdio".into());
        let dir = Scratch::new()?;
        let mut aliases = BTreeMap::new();
        let mut sources = self.source_args.clone();
        if let Some(path) = self.celox_source().filter(|_| {
            map.udn != 0 || map.a2d.iter().chain(&map.d2a).any(|p| p.name.contains('.'))
        }) {
            if let Some(text) = super::ports::celox::lower_source(
                &fs::read_to_string(path)?,
                &self.top,
                map,
                &mut aliases,
            )? {
                let adapted = dir.0.join("boundary.sv");
                fs::write(&adapted, text)?;
                *sources.last_mut().unwrap() = adapted.into_os_string();
            }
        }
        let inputs = bindings(
            &mut args,
            "--a2d",
            self.inputs.as_deref(),
            &map.a2d,
            &aliases,
            map.a2d_real
                .iter()
                .map(|p| format!("{}:real", p.port))
                .collect(),
            map.a2d_real.len(),
        )?;
        let mut real = Vec::new();
        for drive in &map.d2a_real {
            match &drive.source {
                super::map::Source::Norton { g_port, j_port } => {
                    real.push(format!("{g_port},{j_port}:norton_net"))
                }
                source => real.extend(source.ports().map(|name| format!("{name}:real"))),
            }
        }
        let mut outputs = bindings(
            &mut args,
            "--d2a",
            self.outputs.as_deref(),
            &map.d2a,
            &aliases,
            real,
            map.d2a_real.iter().flat_map(|p| p.source.ports()).count(),
        )?;
        if !map.io.is_empty() {
            args.push("--split".into());
            // The two extra snapshots contain logic only, in binding order.
            let logic = outputs
                .iter()
                .copied()
                .filter(|b| matches!(b, Binding::Logic(_)))
                .collect::<Vec<_>>();
            outputs.extend_from_slice(&logic);
            outputs.extend(logic);
        }
        if inputs.is_empty() {
            args.push("--no-a2d".into());
        }
        if outputs.is_empty() {
            args.push("--no-d2a".into());
        }
        args.extend(sources);
        let peer = super::backend::peer(
            dir,
            self.program.clone(),
            &self.top,
            args,
            session.stop_fs(),
        )?;
        Ok(peer.with_protocol(RunnerV2 {
            inputs,
            outputs,
            period: (session.mode == Mode::Sampled).then_some(session.period),
            stop: session.stop.0,
            udn: map.udn != 0,
            logic_width: super::width(&map.d2a).max(1),
        }))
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
        let automatic = match controller(&flags) {
            Ok(runner) => {
                if env_compat::DIGITAL_BIN.get().is_none() {
                    assert!(["zams-celox-cosim", "celox-cosim"].iter().any(|name| {
                        runner.program.file_name() == env_compat::executable_path(*name).file_name()
                    }));
                }
                runner
            }
            Err(error) => {
                let error = error.to_string();
                assert!(
                    error.contains("COSIM-BACKEND-MISSING") && error.contains("celox-cosim"),
                    "{error}"
                );
                flags.insert("--digital-bin".into(), "custom".into());
                let runner = controller(&flags)?;
                flags.remove("--digital-bin");
                runner
            }
        };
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
