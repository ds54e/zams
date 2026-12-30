//! Host latches are digital only. No guard slots or analog pads are allocated.
use super::{
    dtl::{HostPort, HostStim},
    ports::host::host_bounds,
    *,
};
use std::sync::{Arc, OnceLock};

// One CLI invocation selects one design, including all sweep points and
// replays. Resolve its host labels lazily, after checkpoint validation and
// before scalar probes bind. The host bus itself always stays LSB first.
type Bounds = BTreeMap<String, (i128, i128)>;
static SV_INPUTS: OnceLock<Flags> = OnceLock::new();
static HOST_BOUNDS: OnceLock<std::result::Result<Bounds, String>> = OnceLock::new();

fn declares_top(words: &[&str], top: &str) -> bool {
    words.iter().enumerate().any(|(i, word)| {
        if !matches!(*word, "module" | "macromodule") {
            return false;
        }
        match &words[i + 1..] {
            ["static" | "automatic", name, ..] | [name, ..] => {
                name.strip_prefix('\\').unwrap_or(name) == top
            }
            [] => false,
        }
    })
}

// A mixed project's SV top can be hidden behind a macro or include.
// Only assume Veryl indexing when the Veryl source declares the top.
pub(super) fn veryl_top(flags: &Flags, top: &str) -> Result<bool> {
    let Some(path) = flags.get("--veryl").map(Path::new) else {
        return Ok(false);
    };
    let sources = if path.is_dir() {
        zams_vams::VerylProject::source_files(&path.join("Veryl.toml"))?
    } else if path.ends_with("Veryl.toml") {
        zams_vams::VerylProject::source_files(path)?
    } else {
        vec![path.to_owned()]
    };
    for path in sources {
        if declares_top(&ports::tokens(&read_sv(&path)?), top) {
            return Ok(true);
        }
    }
    Ok(false)
}

fn load_host_bounds(host: &[HostPort]) -> Result<Bounds> {
    // Include directories are consumed separately by the command parser.
    // MC bypasses standalone stimulus validation and takes named SV inputs.
    let args = crate::env_compat::arguments()?;
    let flags = SV_INPUTS.get_or_init(|| {
        args.windows(2)
            .filter(|pair| {
                let key = pair[0].as_str();
                SV_FLAGS.contains(&key)
                    || matches!(
                        key,
                        "--sv" | "-f" | "--top" | "--veryl" | "--tick" | "--connect"
                    )
            })
            .map(|pair| (pair[0].clone(), pair[1].clone()))
            .collect()
    });
    if !flags.contains_key("--sv") && !flags.contains_key("-f") {
        return Ok(Bounds::new());
    }
    let includes = args
        .iter()
        .enumerate()
        .filter_map(|(i, arg)| match arg.as_str() {
            "-I" | "--include-dir" | "--sv-include" => args.get(i + 1).map(PathBuf::from),
            other => other.strip_prefix("-I").map(PathBuf::from),
        })
        .collect::<Vec<_>>();
    let top = flags.get("--top").map(String::as_str);
    if controller::requested(flags) {
        // The controller interface carries widths only.
        let inputs = sv_files(flags, &includes)?
            .sources
            .iter()
            .map(|p| read_sv(p))
            .collect::<std::io::Result<Vec<_>>>()?;
        let words = inputs
            .iter()
            .flat_map(|src| ports::tokens(src))
            .collect::<Vec<_>>();
        if let Some(top) = top {
            if !declares_top(&words, top) && veryl_top(flags, top)? {
                return Ok(Bounds::new());
            }
        }
        host_bounds(host, &words, top)
    } else {
        let backend = Backend::select(flags)?;
        let (project, args) = sv_project(flags, &includes, &backend)?;
        ports::inspect_sources(&project, &backend, args, |_, words, _| {
            host_bounds(host, words, top)
        })
    }
}

impl Map {
    pub(super) fn input_width(&self) -> usize {
        width(&self.a2d) + self.host.iter().map(|p| p.init.len()).sum::<usize>()
    }
    pub(super) fn connect_host(&self, connections: &mut Connections, checks: &mut String) {
        let mut offset = width(&self.a2d);
        for p in &self.host {
            let n = p.init.len();
            connections.connect(
                &p.name,
                &format!("senses[{}:{offset}]", offset + n - 1),
                false,
            );
            writeln!(
                checks,
                "if ($bits(dut.{0}) != {n}) $fatal(1, \"width mismatch on port {0}\");",
                p.name
            )
            .unwrap();
            offset += n;
        }
    }
}

pub(super) struct Host {
    pub bits: Vec<Logic>,
    names: Vec<String>,
    timeline: Option<Arc<HostStim>>,
}

impl Host {
    pub fn new(ports: &[HostPort], labels: &mut Vec<String>) -> Self {
        let ranges = if ports.iter().any(|p| p.init.len() > 1) {
            HOST_BOUNDS
                .get_or_init(|| load_host_bounds(ports).map_err(|e| e.to_string()))
                .as_ref()
                .ok()
        } else {
            None
        };
        let mut names = vec![];
        let mut bits = vec![];
        for p in ports {
            bits.extend_from_slice(&p.init);
            let bounds = ranges.and_then(|m| m.get(&p.name));
            for i in 0..p.init.len() {
                names.push(if p.init.len() == 1 {
                    p.name.clone()
                } else {
                    let offset = i as i128;
                    let index = match bounds {
                        Some(&(left, right)) if left < right => right - offset,
                        Some(&(_, right)) => right + offset,
                        None => offset,
                    };
                    format!("{}[{index}]", p.name)
                });
            }
        }
        labels.extend_from_slice(&names);
        Self {
            bits,
            names,
            timeline: None,
        }
    }

    pub fn clamp(&self, tick: u64, natural: Grant) -> Grant {
        match self.timeline.as_ref().and_then(|s| s.next_after(tick)) {
            Some(t) if t <= natural.tick => Grant::new(SvTick(t), Cause::Stim),
            _ => natural,
        }
    }

    pub fn open(&mut self, tick: u64, log: &mut EventLog) -> Result<()> {
        if tick == 0 {
            for (name, &bit) in self.names.iter().zip(&self.bits) {
                log.event(PhysTime(0), "host", name, bit)?;
            }
        }
        if let Some(s) = &self.timeline {
            let start = s.edges.partition_point(|e| e.0 < tick);
            for &(_, i, b) in s.edges[start..].iter().take_while(|e| e.0 == tick) {
                if self.bits[i] != b {
                    self.bits[i] = b;
                    log.event(PhysTime::at(SvTick(tick)), "host", &self.names[i], b)?;
                }
            }
        }
        Ok(())
    }

    pub fn report(&self, causes: &BTreeMap<Cause, u64>, out: &mut dyn Write) -> Result<()> {
        if let Some(s) = &self.timeline {
            let n = causes.get(&Cause::Stim).copied().unwrap_or_default();
            if crate::outcome::json() {
                crate::outcome::field("effective_edges", s.effective.to_string());
                crate::outcome::field("exchanges_stim", n.to_string());
            } else {
                writeln!(out, "effective_edges={}\nexchanges_stim={n}", s.effective)?;
            }
        }
        Ok(())
    }
}

impl Circuit<'_> {
    pub(super) fn inputs(&self) -> impl DoubleEndedIterator<Item = Logic> + '_ {
        self.senses.iter().chain(&self.host.bits).copied()
    }
}

pub(super) fn validate(flags: &Flags, save: bool) -> Result<()> {
    if flags.contains_key("--branch-stim")
        && (save
            || ["--sweep", "--incremental", "--held-drive"]
                .iter()
                .any(|k| flags.contains_key(*k)))
    {
        return Err(crate::Exit::Usage.error(
            "--branch-stim conflicts with --save-at, --sweep, --incremental and --held-drive",
        ));
    }
    if flags.contains_key("--sv") || flags.contains_key("-f") {
        let _ = SV_INPUTS.set(flags.clone());
    }
    Ok(())
}

pub(super) fn bind(
    session: &Session,
    flags: &Flags,
    replay: Option<&checkpoint::Replay>,
    c: &mut Circuit,
    floor: Option<&mut Circuit>,
) -> Result<()> {
    let path = flags.get("--branch-stim");
    if path.is_none() && c.host.bits.is_empty() {
        return Ok(());
    }
    // Host::new builds names before scalar binding and has no error channel.
    // Never launch the peer with a failed declaration lookup.
    if let Some(Err(e)) = HOST_BOUNDS.get() {
        return Err(crate::outcome::input(e));
    }
    let binary = session.map.controller.is_none()
        && matches!(Backend::select(flags)?, Backend::Verilator(_));
    if binary && !dtl::two_state(&c.host.bits) {
        return Err("X/Z host init on two-state backend".into());
    }
    if let Some(path) = path {
        let s = Arc::new(HostStim::parse(
            &crate::source_text::read_input_text(
                Path::new(path),
                crate::source_text::MAX_DATA_BYTES,
            )?,
            &session.map.host,
            session.quantum.fs(),
            replay.map_or(0, |r| r.cut.actual),
            session.stop.0,
            (session.mode == Mode::Sampled).then_some(session.period),
            binary,
        )?);
        if let Some(f) = floor {
            f.host.timeline = Some(s.clone());
        }
        c.host.timeline = Some(s);
    }
    Ok(())
}

pub(super) fn run(
    session: &Session,
    flags: &Flags,
    includes: &[PathBuf],
    trial: Trial,
    recording: &mut CliRecording,
) -> Result<TrialResult> {
    let strict = flags.contains_key("--branch-stim");
    let expected = trial.replay.as_ref().map(|r| r.cut.peer.clone());
    let peer = strict
        .then(|| branch::Peer::new(session, flags, includes))
        .transpose()?;
    let runner = session.prepare_sv(flags, includes)?;
    if let Some(peer) = peer {
        let key = peer.digest(&runner)?;
        if expected.is_some_and(|e| e != key) {
            return Err(crate::outcome::input("checkpoint peer_sha256 mismatch"));
        }
        let result = session.run(&runner, trial, Some(recording))?;
        let current = branch::Peer::new(session, flags, includes)
            .and_then(|p| p.digest(&runner))
            .map_err(crate::outcome::input)?;
        if key != current {
            return Err(crate::outcome::input("peer_sha256 changed during branch"));
        }
        Ok(result)
    } else {
        session.run(&runner, trial, Some(recording))
    }
}

// Only the natural reservation is a witness. Even a private grant becomes
// public when a host change is due at its endpoint.
pub(super) fn ack(deadline: Option<Grant>, mode: Mode, stop: SvTick, answer: &mut String) -> &str {
    match mode {
        Mode::Sampled => "0",
        Mode::Event => deadline
            .unwrap_or(Grant::new(stop, Cause::Stop))
            .ack(answer),
    }
}
pub(super) fn verify(
    deadline: Option<Grant>,
    mode: Mode,
    stop: SvTick,
    expected: &str,
    tick: u64,
    quantum: Tick,
) -> Result<()> {
    let mut frame = String::new();
    let actual = ack(deadline, mode, stop, &mut frame);
    if expected != actual {
        return Err(format!(
            "at {} expected ACK {expected:?}, computed {actual:?}",
            quantum.display(tick)
        )
        .into());
    }
    Ok(())
}

// Hold the verified snapshot alive while workers independently reopen it.
pub(crate) struct Image(checkpoint::Replay);
impl Image {
    pub fn load(path: &str) -> Result<Self> {
        Ok(Self(checkpoint::Replay::load(
            Path::new(path),
            checkpoint::uses_vpi(path)?,
        )?))
    }
    pub fn path(&self) -> PathBuf {
        self.0.snapshot()
    }
    pub fn workers(&self) -> Result<usize> {
        Ok(usize::try_from(self.0.cut.workers)?.max(1))
    }
}

// Source inventories already include source-relative ROMs. A worker
// stages a private copy in its cwd. Count it once only when the bytes match.
pub(super) fn include_rom(inputs: &mut BTreeSet<PathBuf>, call: &[&str]) -> Result<()> {
    let path = match call {
        [_, "(", literal, ",", ..] => ports::inventory::literal_path(literal),
        _ => None,
    }
    .ok_or("checkpoint requires literal $readmem paths")?;
    let runtime = zams_api::clean_canonicalize(&path)?;
    if let Some(src) = inputs.iter().find(|p| p.ends_with(&path)) {
        if src == &runtime
            || crate::compile::file_digest(src)? == crate::compile::file_digest(&runtime)?
        {
            return Ok(());
        }
    }
    inputs.insert(runtime);
    Ok(())
}

// Relative HDL output names are private to the worker. Reject paths that
// escape its cwd and dynamic names that cannot be checked in advance.
pub(crate) fn study_files(flags: &Flags) -> Result<(BTreeSet<PathBuf>, BTreeSet<PathBuf>)> {
    let includes: Vec<_> = ["-I", "--include-dir", "--sv-include"]
        .iter()
        .filter_map(|k| flags.get(*k).map(PathBuf::from))
        .collect();
    let mut files = output::source_inputs(flags, &includes, None, false)?;
    files.retain(|p| p.is_file());
    let mut runtime = BTreeSet::new();
    if !flags.contains_key("--sv") && !flags.contains_key("-f") {
        return Ok((runtime, files));
    }
    let mut inspect = |words: &[&str]| -> Result<()> {
        for (i, w) in words.iter().enumerate() {
            let memory = matches!(*w, "$readmemb" | "$readmemh");
            if !memory && !matches!(*w, "$dumpfile" | "$fopen" | "$writememb" | "$writememh") {
                continue;
            }
            let path = match words.get(i + 1..i + 4) {
                Some(["(", literal, "," | ")"]) => ports::inventory::literal_path(literal),
                _ => None,
            }
            .ok_or_else(|| format!("study requires literal {w} path"))?;
            if !(memory && path.is_absolute())
                && !path.components().all(|c| {
                    matches!(
                        c,
                        std::path::Component::Normal(_) | std::path::Component::CurDir
                    )
                })
            {
                return Err(format!("non-private {w} path").into());
            }
            if memory || (*w == "$fopen" && ports::readmem::fopen_reads(&words[i + 1..])?) {
                runtime.insert(path);
            }
        }
        Ok(())
    };
    if controller::requested(flags) {
        for path in sv_files(flags, &includes)?.sources {
            inspect(&ports::tokens(&read_sv(&path)?))?;
        }
    } else {
        let backend = Backend::select(flags)?;
        let (project, args) = sv_project(flags, &includes, &backend)?;
        ports::inspect_sources(&project, &backend, args, |_, words, _| inspect(words))?;
    }
    Ok((runtime, files))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn host_bounds_distinguish_typedefs_from_unknown_ranges() -> Result<()> {
        let host = [HostPort {
            name: "sel".into(),
            init: vec![Logic::Low, Logic::High],
        }];
        let inspect = |decl: &str| {
            let src = format!(
                "package p; parameter W=2; typedef logic [1:0] sel_t;
                 typedef logic [W-1:0] word_t; typedef logic [2:0] wide_t; endpackage
                 package q; parameter W=3; endpackage
                 typedef logic [0:1] sel_t;
                 module dut {decl}; endmodule"
            );
            host_bounds(&host, &ports::tokens(&src), Some("dut"))
        };
        assert_eq!(inspect("(input p::sel_t sel)")?["sel"], (1, 0));
        assert_eq!(inspect("(sel); input p::sel_t sel")?["sel"], (1, 0));
        assert_eq!(inspect("(input p::word_t sel)")?["sel"], (1, 0));
        assert_eq!(inspect("import p::*; (input sel_t sel)")?["sel"], (1, 0));
        assert_eq!(inspect("(input wire [4:5] sel)")?["sel"], (4, 5));
        assert_eq!(
            inspect("#(parameter N=4, M=(N+1)*2) (input [M/2-1:p::W+1] sel)")?["sel"],
            (4, 3)
        );
        for decl in [
            "import p::*; (input [W-1:0] sel)",
            "import p::W; #(parameter N=W) (input [N-1:0] sel)",
            "import p::*, q::*; #(parameter W=2) (input [W-1:0] sel)",
            "#(parameter N=1) (input [2**N-1:0] sel)",
            "(input [(1<<1+1)-3:0] sel)",
            "(input [2*2**2-7:0] sel)",
        ] {
            assert_eq!(inspect(decl)?["sel"], (1, 0), "{decl}");
        }
        for decl in [
            "import p::*, q::*; (input [W-1:0] sel)",
            "import p::*; #(parameter W=missing) (input [W-1:0] sel)",
            "import p::*; #(parameter logic [2:0] W=5) (input [W-1:0] sel)",
            "(input p::word_t [1:0] sel)",
            "(input [1<<128:0] sel)",
            "(input [2**128:0] sel)",
            "(input [1<<-1:0] sel)",
            "(input sel_t sel)",
            "(input p::wide_t sel)",
            "(input wire [W-1:0] sel)",
            "(input wire [p::UNKNOWN-1:0] sel)",
            "(input wire [4/0:0] sel)",
            "(input wire [1:0][1:0] sel)",
            "(input wire [2*p::W-1:0] sel)",
            "(input wire [2:0] sel)",
            "(input wire sel)",
            "(input p::sel_t other)",
        ] {
            let err = inspect(decl).unwrap_err();
            assert!(err.to_string().contains("COSIM-WIDTH"), "{decl}: {err}");
        }
        let unit = ports::tokens(
            "package p; parameter W=2; endpackage
             package q; parameter W=3; endpackage
             import p::*;
             module sibling import q::*; (); endmodule
             module dut(input [W-1:0] sel); endmodule",
        );
        assert_eq!(host_bounds(&host, &unit, Some("dut"))?["sel"], (1, 0));
        Ok(())
    }

    #[test]
    fn private_grants_are_verified_before_publication() {
        let host = Host {
            bits: vec![Logic::Low],
            names: vec!["a".into()],
            timeline: Some(Arc::new(HostStim {
                edges: vec![(7, 0, Logic::High)],
                effective: 1,
            })),
        };
        let natural = Grant::new(SvTick(10), Cause::Private);
        verify(Some(natural), Mode::Event, SvTick(20), "-10", 4, Tick::Ps).unwrap();
        assert!(verify(Some(natural), Mode::Event, SvTick(20), "7", 4, Tick::Ps).is_err());
        let mut frame = String::new();
        for end in [7, 10] {
            let g = host.clamp(4, Grant::new(SvTick(end), Cause::Private));
            assert_eq!(g.ack(&mut frame), "7");
            assert_eq!(g.cause, Cause::Stim);
        }
        assert_eq!(host.clamp(7, natural).ack(&mut frame), "-10");
        assert_eq!(
            host.clamp(4, Grant::new(SvTick(6), Cause::Crossing)).tick,
            6
        );
    }
}
