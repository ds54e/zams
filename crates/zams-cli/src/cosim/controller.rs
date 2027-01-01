//! External zero-delay controllers exchange public deadlines over stdio.
//!
//! `--runner-a2d "data:129 sample:real g,i:norton_net"` and `--runner-d2a`
//! override the grouping in wire order. Logic consumes mapped bits low
//! first, so three consecutive 64, 64 and 1 bit entries can bind data.
use super::{
    io::{Binding, RunnerV4, PROTOCOL_V4},
    pipe, BackendId, Flags, HdlProject, Language, Mode, PreparedSv, Result, Scratch, Session,
};
use crate::digital::{self, PeerOutput, Reply};
use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet},
    ffi::OsString,
    fs,
    io::{BufRead, BufReader, Write},
    path::PathBuf,
    rc::Rc,
    sync::OnceLock,
};
use zams_vams::VerylProject;

// Reject incompatible runner generations before sending the first Sense.
pub(super) fn check_protocol(line: &[u8]) -> Result<()> {
    let version = line
        .split(u8::is_ascii_whitespace)
        .next()
        .unwrap_or_default();
    if version.starts_with(super::RUNNER_PREFIX.as_bytes()) && version != PROTOCOL_V4.as_bytes() {
        return Err(crate::outcome::input(format!(
            "COSIM-RUNNER-UPGRADE: runner protocol mismatch, expected {PROTOCOL_V4}, got {}",
            String::from_utf8_lossy(version)
        )));
    }
    Ok(())
}

pub(super) struct Controller {
    pub(super) backend: BackendId,
    pub(super) companion: bool,
    pub(super) binary_batch: bool,
    single_celox_sv: bool,
    check_processes: bool,
    pub(super) program: PathBuf,
    pub(super) project: HdlProject,
    source_args: Vec<OsString>,
    top: String,
    inputs: Option<String>,
    outputs: Option<String>,
    layout: OnceLock<RunnerV4>,
}

// The codec checks typed field counts and values against the bindings.
// Independently check the packed vector against the scheduler's slot count.
fn validate_vector(fields: &str, width: usize) -> Result<()> {
    let bits = fields.split(' ').next().unwrap();
    if bits.len() != width.max(1)
        || (width == 0 && bits != "0")
        || !bits.bytes().all(|b| b"01xz".contains(&b))
    {
        return Err("invalid V4 controller vector".into());
    }
    Ok(())
}

pub(super) fn validate_senses(bits: &str, width: usize) -> Result<()> {
    validate_vector(bits, width)
}
pub(super) fn validate_frame(frame: &str, width: usize, split: bool, adc: bool) -> Result<()> {
    if frame == "ZAMS_COSIM_UDN_V4" {
        return Ok(());
    }
    let (tick, fields) = frame
        .split_once(' ')
        .map_or((frame, None), |(t, f)| (t, Some(f)));
    if !tick.bytes().all(|b| b.is_ascii_digit()) || tick.parse::<u64>().is_err() {
        return Err("invalid controller tick".into());
    }
    if let Some(fields) = fields {
        let mut parts = fields.split(' ');
        for _ in 0..if split { 3 } else { 1 } {
            validate_vector(parts.next().unwrap_or_default(), width)?;
        }
        let mut remaining = parts.collect::<Vec<_>>();
        if adc {
            let code = remaining.pop().unwrap_or_default();
            if !(1..=53).contains(&code.len()) || !code.bytes().all(|b| b"01xz".contains(&b)) {
                return Err("invalid ADC code".into());
            }
            validate_vector(remaining.pop().unwrap_or_default(), 1)?;
        }
        for field in remaining {
            if !f64::from_bits(super::rnm::hex64(field)?).is_finite() {
                return Err("nonfinite controller drive word".into());
            }
        }
    }
    Ok(())
}

fn sv(flags: &Flags) -> bool {
    flags.contains_key("--sv") || flags.contains_key("-f") || flags.contains_key("vhdl")
}

fn mixed(flags: &Flags) -> bool {
    flags.contains_key("--veryl") && sv(flags)
}

const BINARY_REQUIRES: &str =
    "--wire-format binary-batch requires a V4 stdio controller (celox or cmd)";

fn binary_batch(flags: &Flags) -> Result<bool> {
    match flags.get("--wire-format").map(String::as_str) {
        None | Some("hex") => Ok(false),
        Some("binary-batch") => Ok(true),
        _ => Err("expected --wire-format hex|binary-batch".into()),
    }
}

pub(super) fn validate(flags: &Flags) -> Result<()> {
    if flags
        .get("--digital-backend")
        .is_some_and(|b| b == "verilator")
    {
        // A sweep or study can validate the same backend many times per invocation.
        static WARN: std::sync::Once = std::sync::Once::new();
        WARN.call_once(|| {
            let _ = writeln!(
                std::io::stderr(),
                "zams: deprecated: `--digital-backend verilator` is planned for removal in v0.83.0, subject to qualification; use `celox`, `xezim`, or `icarus`"
            );
        });
    }
    if flags.get("--digital-backend").is_some_and(|b| b == "veryl") {
        return Err(crate::outcome::input(
            "--digital-backend veryl was removed. Use --digital-backend celox (the default for --veryl).",
        ));
    }
    if let Some(engine) = flags.get("--digital-engine") {
        if !matches!(engine.as_str(), "interp" | "jit" | "auto") {
            return Err("--digital-engine requires interp, jit or auto".into());
        }
    }
    if binary_batch(flags)?
        && (flags.get("--sync").is_some_and(|s| s == "vpi")
            || (!requested(flags) && (sv(flags) || flags.contains_key("--digital-backend"))))
    {
        return Err(BINARY_REQUIRES.into());
    }
    if (flags.contains_key("--runner-a2d") || flags.contains_key("--runner-d2a"))
        && !requested(flags)
    {
        return Err("typed bindings require a controller backend".into());
    }
    if flags.contains_key("--digital-engine") {
        let backend = flags.get("--digital-backend").map(String::as_str);
        let automatic_sv = matches!(backend, None | Some("auto")) && sv(flags) && !mixed(flags);
        if automatic_sv || matches!(backend, Some("icarus" | "xezim" | "verilator" | "sv-cmd")) {
            return Err(digital::ENGINE_BACKENDS.into());
        }
    }
    if let Some(name) = flags.get("--digital-backend") {
        match name.as_str() {
            "icarus" | "xezim" | "verilator" | "sv-cmd" if flags.contains_key("--veryl") => {
                return Err(format!("--digital-backend {name} conflicts with --veryl").into())
            }
            "auto" | "icarus" | "xezim" | "verilator" | "sv-cmd" | "celox" | "cmd" => (),
            _ => {
                let choices = "auto, icarus, xezim, verilator, sv-cmd, celox or cmd";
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
        // Clock selection precedes discovery of the deck's Veryl project.
        || (!sv(flags) && flags.get("--digital-backend").is_some_and(|b| b == "auto"))
        || flags
            .get("--digital-backend")
            .is_some_and(|b| matches!(b.as_str(), "celox" | "cmd"))
}

pub(super) fn resolve<'a>(
    flags: &Flags,
    includes: &[PathBuf],
    projects: impl Iterator<Item = &'a PathBuf>,
) -> Result<Option<Controller>> {
    let projects: BTreeSet<_> = projects.collect();
    let binary_batch = binary_batch(flags)?;
    // SV harness wrappers use the compiler argument list, without V4 stdio.
    if !requested(flags) && (projects.is_empty() || sv(flags)) {
        if binary_batch {
            return Err(BINARY_REQUIRES.into());
        }
        return Ok(None);
    }
    let top = flags.get("--top").ok_or("controller requires --top")?;
    super::map::identifier(top)?;
    let backend = flags
        .get("--digital-backend")
        .map_or("auto", String::as_str);
    let automatic = backend == "auto";
    let backend = if automatic { "celox" } else { backend };
    let default = match backend {
        "celox" => Some("celox-cosim"),
        "cmd" => None,
        _ => {
            return Err(
                format!("--digital-backend {backend} conflicts with the Veryl project").into(),
            )
        }
    };
    let mut project = HdlProject::read(flags, includes)?;
    project.validate(BackendId::controller(backend))?;
    let (source_args, check_processes) = source_args(flags, backend, &project, &projects)?;
    if !sv(flags) && !project.has(Language::Veryl) {
        project.units.push(super::project::DigitalUnit {
            language: Language::Veryl,
            path: PathBuf::from(source_args.last().unwrap()),
        });
    }
    if project.has(Language::Veryl)
        && (!project.has(Language::Sv) || super::stim::veryl_top(flags, top)?)
    {
        project.top.language = Language::Veryl;
    }
    let program = match (automatic, default) {
        (true, Some(name)) => digital::program_override(flags)
            .map_or_else(|| digital::auto_controller(flags, backend, name), Ok)?,
        _ => digital::program(flags, default)?,
    };
    Ok(Some(Controller {
        backend: BackendId::controller(backend),
        companion: backend == "celox",
        binary_batch,
        check_processes,
        single_celox_sv: backend == "celox"
            && flags.contains_key("--sv")
            && !mixed(flags)
            && !flags.contains_key("-f"),
        program,
        project,
        source_args,
        top: top.clone(),
        inputs: flags.get("--runner-a2d").cloned(),
        outputs: flags.get("--runner-d2a").cloned(),
        layout: OnceLock::new(),
    }))
}

// Resolve once so interface discovery and event execution see the same files
// in the same order, even when the runner starts in an isolated directory.
fn source_args(
    flags: &Flags,
    backend: &str,
    project: &HdlProject,
    projects: &BTreeSet<&PathBuf>,
) -> Result<(Vec<OsString>, bool)> {
    let canonical = |path: PathBuf| -> Result<OsString> {
        Ok(zams_api::clean_canonicalize(&path)
            .map_err(|e| format!("{}: {e}", path.display()))?
            .into_os_string())
    };
    let mut args = Vec::new();
    digital::engine_args(flags, &mut args);
    let (mut rising, mut falling) = (false, false);
    let veryl = project.paths(Language::Veryl);
    if veryl.len() > 1 {
        return Err("multiple Veryl sources require a single Veryl.toml project".into());
    }
    if project.has(Language::Sv) || project.has(Language::Vhdl) {
        let mixed = !veryl.is_empty();
        args.extend(["--lang".into(), if mixed { "mixed" } else { "sv" }.into()]);

        if backend != "celox" && (!project.defines.is_empty() || !project.includes.is_empty()) {
            return Err("mixed cmd filelists support source paths only".into());
        }
        for dir in project.includes.iter().cloned() {
            args.extend(["--include-dir".into(), canonical(dir)?]);
        }
        for value in &project.defines {
            args.extend(["--define".into(), value.into()]);
        }
        for unit in project
            .units
            .iter()
            .filter(|u| u.language != Language::Veryl)
        {
            let path = unit.path.clone();
            // Scan the same resolved sources for positional and -f projects.
            // Only the runner can tell whether the edges share a driver.
            if backend == "celox" && !(rising && falling) {
                let source = super::read_sv_bytes(&path)?;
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
    } else if flags.contains_key("-f") && veryl.is_empty() {
        return Err("empty SV filelist".into());
    } else if !project.includes.is_empty() || !project.defines.is_empty() {
        return Err("SV preprocessing options require SV sources".into());
    } else {
        args.extend(["--lang".into(), "veryl".into()]);
    }

    let path = if let Some(path) = veryl.into_iter().next() {
        path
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
            let source = super::read_sv(path)?;
            if super::ports::tokens(&source)
                .iter()
                .any(|w| matches!(*w, "norton_net" | "EEnet"))
            {
                return Ok(source);
            }
        }
        let mut command = crate::env_compat::child_command(&self.program);
        command
            .args(["--emit-ports", "--top", &self.top])
            .args(&self.source_args);
        let output = pipe::capture(&mut command, crate::source_text::MAX_DATA_BYTES, pipe::WORK)?;
        if !output.status.success() {
            let diagnostic = String::from_utf8_lossy(&output.stderr);
            if diagnostic.contains("is a process, which Simulator does not run") {
                return Err("Celox cannot run this SystemVerilog process. For dual-edge logic with posedge and negedge blocks driving the same variable, use --digital-backend icarus, xezim or verilator.".into());
            }
            return Err(format!("controller interface: {diagnostic}").into());
        }
        let declaration = String::from_utf8(output.stdout)?;
        for line in declaration
            .lines()
            .filter_map(|line| line.strip_prefix("// "))
        {
            check_protocol(line.as_bytes())?;
        }
        Ok(declaration)
    }

    pub(super) fn prepare(&self, session: &Session) -> Result<PreparedSv> {
        if session.vpi {
            return Err("external controller conflicts with SV simulator options".into());
        }
        // Let Celox elaborate potentially dual-edge designs before opening
        // the event stream. Independent registers on opposite edges are valid.
        if self.check_processes {
            self.interface()?;
        }
        let out = pipe::capture(
            crate::env_compat::child_command(&self.program).arg("--protocol"),
            256,
            pipe::CONTROL,
        )?;
        check_protocol(&out.stdout)?;
        if !out.status.success() || out.stdout != format!("{PROTOCOL_V4}\n").as_bytes() {
            return Err(format!(
                "runner protocol mismatch: {} --protocol expected {PROTOCOL_V4}, got {:?} ({})",
                self.program.display(),
                String::from_utf8_lossy(&out.stdout),
                out.status
            )
            .into());
        }
        self.prepare_v4(session)
    }

    pub(super) fn layout(&self, stop: u64) -> Result<RunnerV4> {
        let layout = self.layout.get().ok_or("missing controller layout")?;
        Ok(RunnerV4 {
            stop,
            ..layout.clone()
        })
    }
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

impl RunnerV4 {
    // OPEN and grant stay local. The scheduler also services private renewals
    // before returning the next public grant. Only Sense/Drive cross the pipe.
    pub(super) fn exchange(
        &self,
        input: &mut BufReader<pipe::Input>,
        mut output: impl Write,
        binary_batch: bool,
        handle: &mut digital::Dispatch<'_>,
    ) -> Result<()> {
        // Peek without consuming. Only EOF after the final Drive is normal.
        fn expect(input: &mut impl BufRead, phase: &'static str) -> Result<()> {
            if input.fill_buf()?.is_empty() {
                return Err(digital::PeerEof::awaiting(phase).into());
            }
            Ok(())
        }
        // A pre-v0.24 runner can reject --multi-island before writing
        // anything. Let negotiation diagnose that as a capability mismatch.
        if !self.multi_island() {
            expect(input, "V4 layout")?;
        }
        self.negotiate(input, &mut output)
            .map_err(crate::outcome::input)?;
        let mut wire = super::wire_batch::Wire::new(self, binary_batch);
        input.get_mut().arm("V4 Resolve");
        let resolved = wire.resolve(input).map_err(crate::outcome::input)?;
        let capture = Capture::default();
        let mut reply: Reply = Some(Box::new(capture.clone()));
        let mut deliver = |line: &str| -> Result<()> { handle(PeerOutput::Line(line), &mut reply) };
        if self.udn {
            // No SV nettype resolver is involved. The successful typed
            // handshake supplies the scheduler's Norton readiness signal.
            deliver("ZAMS_COSIM_UDN_V4\n")?;
        }
        let mut dispatch = |line: &str| -> Result<String> {
            for part in line.split_inclusive('\n') {
                deliver(part)?;
            }
            let mut bytes = capture.0.take();
            if bytes.pop() != Some(b'\n') {
                return Err("missing V4 scheduler reply".into());
            }
            Ok(String::from_utf8(bytes)?)
        };
        let mut tick = 0;
        loop {
            let senses = dispatch(&format!("ZAMS_COSIM {tick}\n"))?;
            wire.sense(&mut output, tick, &senses)
                .map_err(|e| format!("V4 Sense at tick {tick}: {e}"))?;
            input.get_mut().arm("V4 Drive");
            expect(input, "Drive")?;
            let frame = wire.drive_frame(input, tick, &resolved)?;
            let grant = dispatch(&frame)?;
            if tick == self.stop {
                break;
            }
            let next = match self.period {
                Some(period) => tick.saturating_add(period).min(self.stop),
                None => grant.parse()?,
            };
            if next <= tick || next > self.stop {
                return Err(format!("invalid V4 deadline {next} at tick {tick}").into());
            }
            tick = next;
        }
        drop(output);
        input.get_mut().finish("EOF after final Drive");
        if !input.fill_buf()?.is_empty() {
            return Err("unexpected V4 runner output after final Drive".into());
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
    (ports, host): (&[super::Port], &[super::dtl::HostPort]),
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
            .chain(host.iter().map(|p| p.spec()))
            .chain(real)
            .collect(),
    };
    let mut logic = super::width(ports) + host.iter().map(|p| p.init.len()).sum::<usize>();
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
                words = words.checked_sub(1).ok_or("extra V4 real binding")?;
                Binding::Real
            }
            k if k.starts_with("ee=") => {
                if name.split(',').count() != 5 || k.len() != 19 {
                    return Err("expected five EEnet output names and C".into());
                }
                for p in name.split(',') {
                    super::map::identifier(p)?;
                }
                words = words.checked_sub(5).ok_or("extra EEnet binding")?;
                Binding::Ee(u64::from_str_radix(&k[3..], 16)?)
            }
            "norton_net" => {
                let (g, i) = name.split_once(',').ok_or("expected G,I:norton_net")?;
                super::map::identifier(g)?;
                super::map::identifier(i)?;
                words = words.checked_sub(2).ok_or("extra V4 Norton binding")?;
                Binding::Norton
            }
            _ => {
                let width: u32 = kind.parse()?;
                if width == 0 {
                    return Err("zero V4 logic width".into());
                }
                logic = logic
                    .checked_sub(width as usize)
                    .ok_or("V4 binding exceeds mapped logic width")?;
                Binding::Logic(width)
            }
        };
        if !matches!(binding, Binding::Norton | Binding::Ee(_)) {
            super::map::identifier(name)?;
        }
        args.extend([option.into(), spec.into()]);
        result.push(binding);
    }
    if logic != 0 || words != 0 {
        return Err(format!(
            "incomplete V4 {option} bindings: {logic} bits and {words} real words left"
        )
        .into());
    }
    Ok(result)
}

impl Controller {
    fn prepare_v4(&self, session: &Session) -> Result<PreparedSv> {
        let map = &session.map;
        if map.io.iter().any(|model| model.raw) {
            return Err("external controller requires split IO bindings".into());
        }
        let mut args = Vec::new();
        args.extend([
            OsString::from("--stdio"),
            "--quantum-fs".into(),
            session.quantum.fs().to_string().into(),
        ]);
        let dir = Scratch::new()?;
        let mut aliases = BTreeMap::new();
        let mut sources = self.source_args.clone();
        if let Some(path) = self.celox_source().filter(|_| {
            map.udn != 0 || map.a2d.iter().chain(&map.d2a).any(|p| p.name.contains('.'))
        }) {
            if let Some(text) = super::ports::celox::lower_source(
                &super::read_sv(path)?,
                &self.top,
                map,
                &mut aliases,
            )? {
                let adapted = dir.0.join("boundary.sv");
                fs::write(&adapted, text)?;
                *sources.last_mut().unwrap() = adapted.into_os_string();
            }
        }
        let mut inputs = bindings(
            &mut args,
            "--a2d",
            self.inputs.as_deref(),
            (&map.a2d, &map.host),
            &aliases,
            map.a2d_real
                .iter()
                .map(|p| format!("{}:real", p.port))
                .collect(),
            map.a2d_real.len(),
        )?;
        // Constants are immutable V4 input fields. They never acquire host
        // stimulus slots or analog receivers, even on a checkpoint branch.
        let mut ties = Vec::new();
        for (name, binding) in &self.project.bindings.0 {
            if let super::InputBinding::Tie(value) = binding {
                super::map::identifier(name)?;
                let bits = super::project::tie_bits(value)?;
                let width = u32::try_from(bits.len())?;
                args.extend(["--a2d".into(), format!("{name}:{width}").into()]);
                inputs.push(Binding::Logic(width));
                ties.extend(bits);
            }
        }
        let mut real = Vec::new();
        for drive in &map.d2a_real {
            match &drive.source {
                super::map::Source::Ee { names, cap, .. } => {
                    real.push(format!("{}:ee={:016x}", names.join(","), cap.to_bits()))
                }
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
            (&map.d2a, &[]),
            &aliases,
            real,
            map.d2a_real.iter().flat_map(|p| p.source.ports()).count(),
        )?;
        let mut adc_indices = None;
        if let Some(adc) = &map.capture {
            let interface = self.interface()?;
            let words = super::ports::tokens(&interface);
            let mut indices = [0; 2];
            for (slot, name) in [&adc.strobe, &adc.code].into_iter().enumerate() {
                let i = words
                    .iter()
                    .position(|w| *w == name)
                    .ok_or_else(|| format!("missing ADC output {name}"))?;
                let width = match &words[..i] {
                    [.., "[", msb, ":", lsb, "]"] => msb
                        .parse::<u32>()?
                        .abs_diff(lsb.parse()?)
                        .checked_add(1)
                        .ok_or("ADC width overflow")?,
                    _ => 1,
                };
                if width > 53 || (slot == 0 && width != 1) {
                    return Err("invalid ADC output width".into());
                }
                let spec = format!("{name}:{width}");
                let idx = args
                    .windows(2)
                    .filter(|p| p[0] == "--d2a")
                    .position(|p| p[1] == std::ffi::OsStr::new(&spec))
                    .unwrap_or_else(|| {
                        args.extend(["--d2a".into(), spec.into()]);
                        outputs.push(Binding::Logic(width));
                        outputs.len() - 1
                    });
                indices[slot] = idx;
            }
            adc_indices = Some(indices);
        }
        let capture_bits = outputs
            .iter()
            .map(|b| {
                if let Binding::Logic(n) = b {
                    *n as usize
                } else {
                    0
                }
            })
            .sum();
        let names = |option: &str| {
            args.windows(2)
                .filter(|p| p[0] == option)
                .map(|p| p[1].to_string_lossy().into_owned())
                .collect::<Vec<_>>()
        };
        let offer = super::layout::offer_with_islands(
            session.quantum.fs(),
            !map.io.is_empty(),
            &names("--a2d"),
            &names("--d2a"),
            map.multi_island,
        );
        let paths = map.observe_paths();
        for path in &paths {
            args.extend(["--observe".into(), path.into()]);
        }
        let offer = super::layout::extensions(offer, &paths, false);
        if map.multi_island {
            args.push("--multi-island".into());
        }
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
        let layout = RunnerV4 {
            ties,
            inputs,
            outputs,
            offer,
            adc_indices,
            capture_bits,
            mapped_bits: super::width(&map.d2a),
            period: (session.mode == Mode::Sampled).then_some(session.period),
            // The same layout serves retimed sweep and Monte Carlo trials.
            stop: 0,
            udn: map.udn != 0,
            logic_width: super::width(&map.d2a).max(1),
        };
        if let Err(layout) = self.layout.set(layout) {
            if self.layout.get() != Some(&layout) {
                return Err("controller layout changed between trials".into());
            }
        }
        Ok(peer)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_selects_celox_and_orders_sv_sources_before_veryl() -> Result<()> {
        let dir = Scratch::new()?;
        let base = zams_api::clean_canonicalize(&dir.0)?;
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
                if crate::env_compat::DIGITAL_BIN.get().is_none() {
                    assert!(["zams-celox-cosim", "celox-cosim"].iter().any(|name| {
                        runner.program.file_name()
                            == crate::env_compat::executable_path(*name).file_name()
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
        assert_eq!(automatic.backend, BackendId::Celox);
        assert_eq!(automatic.source_args, expected);

        let mut pure = flags.clone();
        pure.remove("--sv");
        pure.remove("-f");
        pure.insert("--digital-bin".into(), "custom".into());
        let runner = controller(&pure)?;
        assert_eq!(runner.backend, BackendId::Celox);
        assert!(runner.companion);
        assert_eq!(
            runner.source_args,
            [
                OsString::from("--lang"),
                "veryl".into(),
                base.join("core.veryl").into()
            ]
        );
        for backend in ["veryl", "icarus", "xezim", "verilator", "sv-cmd"] {
            flags.insert("--digital-backend".into(), backend.into());
            assert!(validate(&flags).unwrap_err().to_string().contains(backend));
        }
        flags.insert("--digital-bin".into(), "custom".into());
        for backend in ["cmd", "celox"] {
            flags.insert("--digital-backend".into(), backend.into());
            assert_eq!(controller(&flags)?.source_args, expected);
        }
        let mut listed = flags.clone();
        listed.remove("--veryl");
        std::fs::write(&list, "a.sv -f nested.f core.veryl")?;
        assert_eq!(controller(&listed)?.source_args, expected);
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
        assert!(validate_senses("xz", 2).is_ok());
        assert!(validate_frame("0 01 00 11 0 101", 2, true, true).is_ok());
        for bad in [
            "0 0? 00 11 0 101",
            "0 01 ?0 11 0 101",
            "0 01 00 1? 0 101",
            "0 01 00 11 ? 101",
            "0 01 00 11 0 10?",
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
