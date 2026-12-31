//! Checkpointed SPICE studies. Worker budgets apply across independent paths.
//! Cold verification is opt-in so normal runs integrate each shared prefix once.
use crate::{
    cards::Cards, deck::Probe, help, number, outcome, probe_core::voltage_difference, quoted, Exit,
    Result,
};
use std::collections::{btree_map::Entry, BTreeMap};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use std::sync::Arc;
use zams_cli::pdk_install::hex;
use zams_solve::{
    api::AmsError,
    campaign_fork::{ForkWatchCampaign, Scenario, Watch},
    sar_zoom::{SarZoomBoundary, SarZoomConfig, SarZoomController},
    snap_fork::{CanonicalSnapshot, ForkCampaign},
    tree_fork::{run_fork_tree, ForkNode, ForkTreePlan, Scenario as Drive},
    BranchPool, Circuit, CircuitBuilder, Config, Node, NortonPortId, Simulator, SpiceTemplate,
    FNV_OFFSET, GROUND,
};

const HELP: &str =
    "Use a titled SPICE deck with one .tran and built-in devices. SPICE suffixes apply.
  --threads N       Parallel branches or SAR samples (1..256 or auto, default 1).
                    JSON records the single thread per trajectory.
  --probe 'v(P[,N])'   Report the final voltage. Required for zoom.
  --verify-cold     Compare every time and solution row with fresh runs at the same stops.
                    Reported step counts exclude these extra checks.
  --json            Emit zams.result/2. Use -o FILE.json for all rows.

Campaign (also zams fork FILE.sp)
  --at T            Checkpoint at 0 <= T < TSTOP. Edits take effect at T.
  --branch P=X[,Q=Y]   Repeat for each set of absolute top-level .param values.
                    Fixed-layout V/I/R/C/M/D circuits only.
  zams fork campaign rc.sp --at 2n --branch r=1k --branch r=2k --verify-cold

Tree
  Repeat --at T followed by one or more --branch NODE=G,I[,RELEASE] for
  at least two levels (up to 65536 nodes including the root). Times
  increase strictly inside (0,TSTOP). Each parent gets
  every branch at the next level. Inject I-G*V into NODE until replaced
  or restored at RELEASE (absolute time no later than the next stop).
  zams fork tree rc.sp --at 1n --branch out=1m,0 --branch out=2m,0 \
    --at 3n --branch out=0,0 --branch out=1m,1m,4n

Zoom (also zoom FILE.sp)
  --from T --to END --step DT   Resume at T and cap accepted steps through END.
                    Use 0 <= T < END <= TSTOP. Rows give the zero-based SPICE
                    trial, accepted time in seconds and probe voltage.
  --inputs POS,NEG --vin V      Drive a clocked SAR comparator. Repeat --vin
                    for parallel conversions. Start in reset at T. Each SPICE
                    trial resumes the same checkpoint and reads the signed
                    output probe at END. Omit both flags to observe the deck.
  --bits N --vref V --zoom-window V --lsb-bits N
                    Defaults are 10 bits, 1.2 V, 8 mV and the lowest 3 bits.
  zams fork zoom adc.sp --from 2n --to 4n --step 2p --probe 'v(qp,qn)' \
    --inputs vip,vin --vin 0.41 --vin 0.81 --threads 4 --json";

struct Level<'a> {
    at: f64,
    branches: Vec<&'a str>,
}

struct Options<'a> {
    levels: Vec<Level<'a>>,
    flags: BTreeMap<&'a str, &'a str>,
    vin: Vec<f64>,
    workers: usize,
    verify: bool,
}

impl<'a> Options<'a> {
    fn parse(mode: &str, args: &'a [String]) -> Result<Self> {
        let mut levels: Vec<Level<'_>> = Vec::new();
        let mut flags = BTreeMap::new();
        let mut vin = Vec::new();
        let mut verify = false;
        let mut args = args.iter().map(String::as_str);
        while let Some(flag) = args.next() {
            if flag == "--verify-cold" {
                if std::mem::replace(&mut verify, true) {
                    return Err("duplicate --verify-cold".into());
                }
                continue;
            }
            let value = args
                .next()
                .filter(|s| !s.starts_with("--"))
                .ok_or_else(|| format!("missing value for {flag}"))?;
            match (mode, flag) {
                (_, "--at") | ("zoom", "--from") => {
                    let at = number(flag, value)?;
                    if at < 0. {
                        return Err("fork time must be nonnegative".into());
                    }
                    if mode == "tree" && at <= levels.last().map_or(0., |l| l.at) {
                        return Err(
                            "tree fork times must be positive and strictly increasing".into()
                        );
                    }
                    if mode != "tree" && !levels.is_empty() {
                        return Err("duplicate fork time".into());
                    }
                    levels.push(Level {
                        at,
                        branches: Vec::new(),
                    });
                }
                ("campaign" | "tree", "--branch") => levels
                    .last_mut()
                    .ok_or("expected --at before --branch")?
                    .branches
                    .push(value),
                ("zoom", "--vin") => vin.push(number(flag, value)?),
                (_, "--threads" | "--probe")
                | (
                    "zoom",
                    "--to" | "--step" | "--inputs" | "--bits" | "--vref" | "--zoom-window"
                    | "--lsb-bits",
                ) => {
                    if flags.insert(flag, value).is_some() {
                        return Err(format!("duplicate {flag}").into());
                    }
                }
                _ => return Err(format!("unknown option for fork {mode}: {flag}").into()),
            }
        }
        if levels.is_empty() {
            return Err("missing fork time (--at or --from)".into());
        }
        if mode != "zoom" && levels.iter().any(|l| l.branches.is_empty()) {
            return Err("each --at needs at least one --branch".into());
        }
        if mode == "tree" && levels.len() < 2 {
            return Err("fork tree requires at least two --at levels".into());
        }
        let workers = flags
            .get("--threads")
            .map_or(Ok(1), |s| crate::analysis::worker_count("--threads", s))?;
        Ok(Self {
            levels,
            flags,
            vin,
            workers,
            verify,
        })
    }

    fn probe(&self, lookup: impl Fn(&str) -> Option<Node>) -> Result<Option<(Node, Node)>> {
        let Some(label) = self.flags.get("--probe") else {
            return Ok(None);
        };
        let (Probe::Voltage(p), n) = Probe::parse_pair(label)? else {
            return Err("fork requires a voltage probe".into());
        };
        let node = |name: &str| {
            lookup(name).ok_or_else(|| outcome::input(format!("unknown probe node {name}")))
        };
        Ok(Some((node(&p)?, n.as_deref().map_or(Ok(GROUND), node)?)))
    }
}

struct Deck {
    text: String,
    template: SpiceTemplate,
    config: Config,
    stop: f64,
}

impl Deck {
    fn load(path: &Path) -> Result<Self> {
        let mut cards = Cards::load(path)?;
        cards.prepare_spice_study("fork")?;
        // Use the same expanded, continuation-folded cards for the campaign
        // text API and the safe parameterized builder, including local includes.
        let mut text = String::from("Fork study\n");
        let lines = cards.lines.iter().filter(|l| {
            let cmd = l.text.split_whitespace().next().unwrap_or_default();
            !matches!(
                cmd.to_ascii_lowercase().as_str(),
                ".output_card" | ".meas" | ".measure"
            )
        });
        let template = SpiceTemplate::from_stream(lines.map(|l| {
            writeln!(text, "{}", l.text).unwrap();
            (&l.text, l.source.clone())
        }))?
        .with_meyer_mos1();
        if cards.rows.is_some() || template.grid().point_count() != 1 {
            return Err("fork requires a single transient deck point".into());
        }
        let nominal = template.point(0)?;
        if !nominal.libraries.is_empty() {
            return Err("fork requires built-in SPICE devices".into());
        }
        let (_, stop) = nominal.tran.ok_or("fork requires a .tran analysis")?;
        Ok(Self {
            text,
            template,
            config: nominal.transient_config()?,
            stop,
        })
    }

    fn circuit(&self, names: &[&str]) -> Result<(Circuit, BTreeMap<String, NortonPortId>)> {
        let mut circuit = CircuitBuilder::new().build()?;
        let mut ports = BTreeMap::new();
        circuit.apply_parameters_with(&self.template, 0, &[], &Default::default(), |_, b| {
            for name in names {
                if let Entry::Vacant(slot) = ports.entry(name.to_ascii_lowercase()) {
                    let node = b.existing_node(slot.key()).ok_or_else(|| {
                        AmsError::ProtocolViolation(format!("unknown Norton terminal {name}"))
                    })?;
                    slot.insert(b.norton_port(node, None, 0.01, 0.)?);
                }
            }
            Ok(())
        })?;
        Ok((circuit, ports))
    }
}

struct Run {
    label: String,
    steps: u64,
    final_v: Option<f64>,
    fields: String,
}

struct Report {
    runs: Vec<Run>,
    prefix: u64,
    steps: u128,
    flat: u128,
}

pub(super) fn run(args: &[String]) -> Result<()> {
    // The result envelope describes the inner solve. Scheduling whole
    // trajectories on more workers must leave the entire document unchanged.
    if outcome::json() {
        let mut report = outcome::report();
        report.threads = Some(1);
        report
            .provenance
            .insert("thread_scope".into(), quoted("trajectory"));
    }
    let (mode, rest) = match args.split_first() {
        Some((m, rest)) if matches!(m.as_str(), "campaign" | "tree" | "zoom") => (m.as_str(), rest),
        Some((path, _)) if crate::deck_name(path) || help::is_help(path) => ("campaign", args),
        _ => return Err("expected fork campaign|tree|zoom FILE.sp (see zams fork --help)".into()),
    };
    if rest.iter().any(|s| help::is_help(s)) {
        writeln!(outcome::stdout(), "{}\n{HELP}", help::FORK_USAGE)?;
        return Ok(());
    }
    let (path, args) = rest
        .split_first()
        .filter(|(p, _)| !p.starts_with('-'))
        .ok_or("missing SPICE deck for fork")?;
    let opts = Options::parse(mode, args)?;
    let deck = Deck::load(Path::new(path)).map_err(outcome::input_source)?;
    if opts.levels.iter().any(|level| level.at >= deck.stop) {
        return Err("fork time must be less than .tran TSTOP".into());
    }
    let report = match mode {
        "campaign" => campaign(&deck, &opts)?,
        "tree" => tree(&deck, &opts)?,
        _ => zoom(&deck, &opts)?,
    };
    render(mode, &opts, deck.stop, report)
}

fn render(mode: &str, opts: &Options<'_>, stop: f64, report: Report) -> Result<()> {
    if opts.verify {
        outcome::limit("cold_max_ulp", "parity", Some(0.), 0., false);
    }
    let mut out = outcome::stdout();
    if outcome::json() {
        outcome::field("mode", quoted(mode));
        outcome::field("tstop_s", stop.to_string());
        outcome::field("prefix_steps", report.prefix.to_string());
        outcome::field("total_steps", report.steps.to_string());
        outcome::field("naive_flat_steps", report.flat.to_string());
        outcome::field("steps_saved", (report.flat - report.steps).to_string());
        outcome::field("cold_verified", opts.verify.to_string());
        if let Some(label) = opts.flags.get("--probe") {
            outcome::field("probe", quoted(label));
        }
        write!(out, r#"{{"runs":["#)?;
        for (i, run) in report.runs.iter().enumerate() {
            let sep = if i == 0 { "" } else { "," };
            write!(
                out,
                r#"{sep}{{"analysis":"tran","label":{},"accepted_steps":{},"final_v":{},{}}}"#,
                quoted(&run.label),
                run.steps,
                crate::json_number(run.final_v),
                run.fields
            )?;
        }
        writeln!(out, "]}}")?;
    } else {
        writeln!(
            out,
            "fork {mode}  {} runs  {} prefix steps  {} accepted steps  {} saved",
            report.runs.len(),
            report.prefix,
            report.steps,
            report.flat - report.steps
        )?;
        for run in report.runs {
            write!(out, "  {}  {} steps", run.label, run.steps)?;
            if let Some(v) = run.final_v {
                write!(out, "  {v} V")?;
            }
            writeln!(out)?;
        }
        if opts.verify {
            writeln!(out, "Cold parity PASS  0 ULP")?;
        }
    }
    Ok(())
}

// Compare both the adaptive mesh and the full binary64 solution, including
// signed zero. Checking just the requested probe could hide a divergent path.
fn same_sample(actual: Option<(f64, &[f64])>, t: f64, expected: &[f64]) -> bool {
    actual.is_some_and(|(time, x)| {
        time.to_bits() == t.to_bits()
            && x.len() == expected.len()
            && x.iter()
                .zip(expected)
                .all(|(a, b)| a.to_bits() == b.to_bits())
    })
}

fn check_sample(actual: Option<(f64, &[f64])>, t: f64, expected: &[f64]) -> Result<()> {
    if !same_sample(actual, t, expected) {
        return Err(Exit::Fail.error(format!("cold waveform mismatch at {t:e} s")));
    }
    Ok(())
}

fn assignment(s: &str) -> Result<(&str, &str)> {
    s.split_once('=')
        .filter(|(k, v)| !k.trim().is_empty() && !v.trim().is_empty())
        .ok_or_else(|| format!("invalid --branch {s:?}, expected name=value").into())
}

fn parameters(branch: &str) -> Result<Vec<(&str, f64)>> {
    let mut edits = Vec::new();
    for pair in branch.split(',') {
        let (key, value) = assignment(pair)?;
        if edits
            .iter()
            .any(|&(name, _)| key.eq_ignore_ascii_case(name))
        {
            return Err(format!("duplicate parameter {key} in --branch").into());
        }
        edits.push((key, number("--branch", value)?));
    }
    Ok(edits)
}

fn campaign(deck: &Deck, opts: &Options<'_>) -> Result<Report> {
    let level = &opts.levels[0];
    let edits = level
        .branches
        .iter()
        .map(|s| parameters(s))
        .collect::<Result<Vec<_>>>()?;
    let cases: Vec<_> = edits
        .iter()
        .map(|parameters| Scenario {
            parameters,
            ..Default::default()
        })
        .collect();
    let campaign = ForkWatchCampaign::from_spice(&deck.text, level.at, &[])
        .map_err(outcome::transient_error)?;
    let probe = opts.probe(|name| campaign.node(name).ok())?;
    let result = campaign
        .run(&cases, Watch::Disabled, opts.workers)
        .map_err(outcome::transient_error)?;
    outcome::phase(Exit::Exec);
    let mut runs = Vec::new();
    for (i, wave) in result.full_trajectories()?.iter().enumerate() {
        let case = &result.scenarios()[i];
        if opts.verify {
            verify_campaign(deck, level.at, &edits[i], wave)?;
        }
        let coords = edits[i]
            .iter()
            .map(|(k, v)| format!("{}:{v}", quoted(k)))
            .collect::<Vec<_>>()
            .join(",");
        let (_, endpoint) = wave
            .samples()
            .next_back()
            .ok_or("missing campaign endpoint")?;
        let final_v = probe.map(|nodes| voltage_difference(endpoint, nodes));
        runs.push(Run {
            label: level.branches[i].into(),
            steps: wave.accepted_steps,
            final_v,
            fields: format!(
                r#""coordinates":{{{coords}}},"suffix_steps":{},"waveform_sha256":"{}""#,
                case.suffix_steps, case.waveform_sha256
            ),
        });
    }
    outcome::field("fork_s", level.at.to_string());
    outcome::field(
        "canonical_state_hash",
        quoted(&format!("{:016x}", result.canonical_state_hash)),
    );
    Ok(Report {
        prefix: result.prefix_steps,
        steps: result.total_steps(),
        flat: runs.iter().map(|run| u128::from(run.steps)).sum(),
        runs,
    })
}

fn verify_campaign(
    deck: &Deck,
    at: f64,
    edits: &[(&str, f64)],
    wave: &zams_solve::campaign_fork::FullTrajectoryOutcome,
) -> Result<()> {
    let mut actual = wave.samples();
    let mut cold = Simulator::new(deck.circuit(&[])?.0, deck.config.clone(), vec![], true)?;
    check_sample(actual.next(), cold.time, &cold.x)?;
    for end in [at, deck.stop] {
        while cold.time < end {
            let before = cold.x.clone();
            let step = cold.step(end)?.0;
            // Campaign waveforms retain both limits of source jumps.
            if !Arc::ptr_eq(&before, &step.first) {
                check_sample(actual.next(), step.start, &step.first)?;
            }
            if !Arc::ptr_eq(&step.last, &cold.x) {
                check_sample(actual.next(), step.end, &step.last)?;
            }
            check_sample(actual.next(), cold.time, &cold.x)?;
            cold.recycle_step(step);
        }
        if end == at {
            let seed = cold.jump_seed()?;
            cold.circuit
                .apply_parameters(&deck.template, 0, edits, &Default::default())?;
            // A frequency edit can change the source-imposed cap in either
            // direction. Only take that cap from the edited initialization.
            cold.config.max_step =
                Simulator::new(cold.circuit.clone(), deck.config.clone(), vec![], true)?
                    .config
                    .max_step;
            cold.jump_from(&seed)?;
            check_sample(actual.next(), at, &cold.x)?;
        }
    }
    let before = cold.x.clone();
    cold.finish_transient()?;
    if !Arc::ptr_eq(&before, &cold.x) {
        check_sample(actual.next(), cold.time, &cold.x)?;
    }
    if actual.next().is_some() || wave.accepted_steps != cold.stats.accepted {
        return Err(Exit::Fail.error("cold campaign step count mismatch"));
    }
    Ok(())
}

fn drive(
    branch: &str,
    ports: &BTreeMap<String, NortonPortId>,
    start: f64,
    end: f64,
) -> Result<Drive> {
    let (node, values) = assignment(branch)?;
    let mut values = values.split(',').map(|s| number("--branch", s));
    let conductance = values.next().ok_or("missing conductance")??;
    let current = values.next().ok_or("missing current")??;
    let release = values.next().transpose()?;
    if values.next().is_some()
        || conductance < 0.
        || release.is_some_and(|t| !(start < t && t <= end))
    {
        return Err(
            "expected NODE=G,I[,RELEASE] with G >= 0 and release within the interval".into(),
        );
    }
    Ok(Drive::Norton {
        port: ports[&node.to_ascii_lowercase()],
        conductance,
        current,
        release,
    })
}

fn tree(deck: &Deck, opts: &Options<'_>) -> Result<Report> {
    let names = opts
        .levels
        .iter()
        .flat_map(|l| &l.branches)
        .map(|s| assignment(s).map(|p| p.0))
        .collect::<Result<Vec<_>>>()?;
    let (circuit, ports) = deck.circuit(&names).map_err(outcome::input)?;
    let probe = opts.probe(|name| circuit.probe_node(name))?;
    let mut nodes = vec![ForkNode {
        id: 0,
        parent: None,
        t_end: opts.levels[0].at,
        scenario: Drive::Continue,
        watch: None,
    }];
    let mut labels = vec![""];
    let mut parents = 0..1;
    for (i, level) in opts.levels.iter().enumerate() {
        let end = opts.levels.get(i + 1).map_or(deck.stop, |next| next.at);
        let first = nodes.len();
        if parents.len().saturating_mul(level.branches.len()) > 65_536 - first {
            return Err("fork tree exceeds 65536 nodes".into());
        }
        let drives = level
            .branches
            .iter()
            .map(|s| drive(s, &ports, level.at, end))
            .collect::<Result<Vec<_>>>()?;
        for parent in parents {
            for (&scenario, &label) in drives.iter().zip(&level.branches) {
                labels.push(label);
                nodes.push(ForkNode {
                    id: nodes.len() as u64,
                    parent: Some(parent as u64),
                    t_end: end,
                    scenario,
                    watch: None,
                });
            }
        }
        parents = first..nodes.len();
    }
    let plan = ForkTreePlan {
        t_stop: deck.stop,
        nodes,
    };
    outcome::phase(Exit::Exec);
    let result = run_fork_tree(
        circuit.clone(),
        deck.config.clone(),
        vec![],
        &plan,
        opts.workers,
    )?;
    let mut runs = Vec::new();
    for leaf in result.leaves() {
        let mut path: Vec<_> =
            std::iter::successors(Some(leaf.id), |id| plan.nodes[*id as usize].parent)
                .map(|id| &plan.nodes[id as usize])
                .collect();
        path.reverse();
        if opts.verify {
            let cold = Simulator::new(circuit.clone(), deck.config.clone(), vec![], true)?;
            verify_path(cold, &path, result.samples(leaf.id)?, leaf.accepted_steps)?;
        }
        let branches = path
            .iter()
            .skip(1)
            .map(|n| labels[n.id as usize])
            .collect::<Vec<_>>();
        let (_, endpoint) = result
            .samples(leaf.id)?
            .last()
            .ok_or("missing tree endpoint")?;
        let final_v = probe.map(|nodes| voltage_difference(endpoint, nodes));
        runs.push(Run {
            label: branches.join(" -> "), steps: leaf.accepted_steps, final_v,
            fields: format!(r#""coordinates":{{"path":[{}]}},"leaf_id":{},"suffix_steps":{},"waveform_sha256":"{}""#,
                crate::quoted_list(branches), leaf.id, leaf.steps_executed, hex(&leaf.waveform_sha256())),
        });
    }
    outcome::field(
        "fork_times_s",
        format!("{:?}", opts.levels.iter().map(|l| l.at).collect::<Vec<_>>()),
    );
    outcome::field("nodes", plan.nodes.len().to_string());
    outcome::field("campaign_sha256", quoted(&result.campaign_sha256));
    Ok(Report {
        runs,
        prefix: result.nodes()[&0].steps_executed,
        steps: result.total_steps_executed,
        flat: result.naive_flat_steps,
    })
}

// Tree paths retain one right limit per timestamp. In particular a pulse
// restores the most recent *inherited* target, which need not be open.
fn verify_path<'a>(
    mut cold: Simulator,
    path: &[&ForkNode],
    mut actual: impl Iterator<Item = (f64, &'a [f64])>,
    steps: u64,
) -> Result<()> {
    let mut held = Vec::new();
    for node in path {
        let mut restore = None;
        if let Drive::Norton {
            port,
            conductance,
            current,
            release,
        } = node.scenario
        {
            cold.set_norton_drive(port, conductance, current)?;
            if let Some(t) = release {
                let (_, g, j) = held
                    .iter()
                    .rev()
                    .find(|&&(id, _, _)| id == port)
                    .copied()
                    .unwrap_or((port, 0., 0.));
                restore = Some((t, port, g, j));
            } else {
                held.push((port, conductance, current));
            }
        }
        while cold.time < node.t_end {
            check_sample(actual.next(), cold.time, &cold.x)?;
            let end = restore.map_or(node.t_end, |(t, ..)| t);
            let step = cold.step(end)?.0;
            cold.recycle_step(step);
            if let Some((t, port, g, j)) = restore {
                if cold.time == t {
                    cold.set_norton_drive(port, g, j)?;
                    restore = None;
                }
            }
        }
    }
    cold.finish_transient()?;
    check_sample(actual.next(), cold.time, &cold.x)?;
    if actual.next().is_some() || cold.stats.accepted != steps {
        return Err(Exit::Fail.error("cold tree step count mismatch"));
    }
    Ok(())
}

struct Window<'a> {
    mark: &'a CanonicalSnapshot,
    reference: Option<(&'a Circuit, &'a Config)>,
    probe: (Node, Node),
    end: f64,
    step: f64,
    row_limit: u64,
}

struct Trace {
    trials: u64,
    samples: u64,
    hash: u64,
    rows: String,
}

impl Window<'_> {
    fn measure(
        &self,
        trace: &mut Trace,
        drive: Option<([NortonPortId; 2], SarZoomBoundary)>,
    ) -> zams_solve::Result<f64> {
        let mut sim = self.mark.fork()?;
        let mut cold = if let Some((circuit, config)) = self.reference {
            let mut reference = Simulator::new(circuit.clone(), config.clone(), vec![], true)?;
            reference.advance(self.mark.time())?;
            Some(reference)
        } else {
            None
        };
        // Fine resolution is local to the aperture. Keep the deck's source
        // limits and all history from before the clock edge.
        for s in std::iter::once(&mut sim).chain(&mut cold) {
            s.config.max_step = s.config.max_step.min(self.step);
            if let Some(([p, n], b)) = drive {
                s.set_norton_drive(p, b.g_s, b.j_pos_a)?;
                s.set_norton_drive(n, b.g_s, b.j_neg_a)?;
            }
        }
        let trial = trace.trials;
        trace.trials += 1;
        loop {
            let time = sim.time;
            if time == self.end {
                sim.finish_transient()?;
                if let Some(reference) = &mut cold {
                    reference.finish_transient()?;
                }
            }
            if let Some(reference) = &cold {
                if !same_sample(Some((time, &sim.x)), reference.time, &reference.x) {
                    return Err(AmsError::ProtocolViolation(format!(
                        "cold zoom mismatch at {time:e} s"
                    )));
                }
            }
            let v = voltage_difference(&sim.x, self.probe);
            if !v.is_finite() {
                return Err(AmsError::ProtocolViolation(
                    "non-finite zoom voltage".into(),
                ));
            }
            trace.hash = zams_solve::hash_state(trace.hash, time, &sim.x);
            if trace.samples < self.row_limit {
                let sep = if trace.rows.is_empty() { "" } else { "," };
                write!(trace.rows, "{sep}[{trial},{time},{v}]").unwrap();
            }
            trace.samples += 1;
            if time == self.end {
                return Ok(v);
            }
            for s in std::iter::once(&mut sim).chain(&mut cold) {
                let step = s.step(self.end)?.0;
                s.recycle_step(step);
            }
        }
    }

    fn sample(
        &self,
        sar: Option<([NortonPortId; 2], SarZoomConfig, f64)>,
    ) -> zams_solve::Result<(Run, u64)> {
        let mut trace = Trace {
            trials: 0,
            samples: 0,
            hash: FNV_OFFSET,
            rows: String::new(),
        };
        let mut v = 0.;
        let mut fields = String::new();
        let label = if let Some((ports, config, vin)) = sar {
            let mut controller = SarZoomController::new(config, vin)?;
            // Each difficult trial starts from the same clock-low state. The
            // signed, settled SPICE output actually decides the retained bit.
            let (code, stats, hash) = controller.convert(|boundary| {
                v = self.measure(&mut trace, Some((ports, boundary)))?;
                Ok(v >= 0.)
            })?;
            write!(fields, r#""coordinates":{{"vin_v":{vin}}},"code":{code},"fast_rnm_decisions":{},"spice_zoom_decisions":{},"mode_switches":{},"trace_hash":"{hash:016x}","#,
                stats.fast_rnm_decisions, stats.spice_zoom_decisions, stats.mode_switches).unwrap();
            format!(
                "vin={vin} V  code={code}  {} SPICE decisions",
                stats.spice_zoom_decisions
            )
        } else {
            v = self.measure(&mut trace, None)?;
            "window".to_owned()
        };
        // Each trial includes one initial right limit before its first step.
        let steps = trace.samples - trace.trials;
        write!(fields, r#""window_hash":"{:016x}","window_steps":{steps},"stream_count":{},"columns":["trial","time_s","voltage_v"],"rows":[{}]"#, trace.hash, trace.samples, trace.rows).unwrap();
        Ok((
            Run {
                label,
                steps: self.mark.prefix_steps() + steps,
                final_v: Some(v),
                fields,
            },
            trace.trials,
        ))
    }
}

fn zoom(deck: &Deck, opts: &Options<'_>) -> Result<Report> {
    let at = opts.levels[0].at;
    let flags = &opts.flags;
    let end = number("--to", flags.get("--to").ok_or("missing --to")?)?;
    let step = number("--step", flags.get("--step").ok_or("missing --step")?)?;
    if !(at < end && end <= deck.stop && step >= deck.config.min_step && at + step > at) {
        return Err(
            "zoom requires 0 <= FROM < TO <= TSTOP and a positive representable step".into(),
        );
    }
    let mut config = SarZoomConfig::default();
    let inputs = if let Some(inputs) = flags.get("--inputs") {
        let (p, n) = inputs.split_once(',').ok_or("expected --inputs POS,NEG")?;
        if p.eq_ignore_ascii_case(n) || opts.vin.is_empty() {
            return Err("SAR zoom needs two distinct inputs and at least one --vin".into());
        }
        if let Some(bits) = flags.get("--bits") {
            config.n_bits = bits.parse()?;
        }
        config.always_zoom_lsb_bits = flags
            .get("--lsb-bits")
            .map_or(Ok(config.n_bits.min(3)), |s| s.parse())?;
        if !(1..=config.n_bits).contains(&config.always_zoom_lsb_bits) {
            return Err("expected --lsb-bits from 1 through --bits".into());
        }
        if let Some(vref) = flags.get("--vref") {
            config.vref_v = number("--vref", vref)?;
        }
        if let Some(v) = flags.get("--zoom-window") {
            config.zoom_window_v = number("--zoom-window", v)?;
        }
        // The deck supplies the clock. The requested window includes reset.
        config.pre_roll_s = 0.;
        config.validate()?;
        Some([p, n])
    } else if !opts.vin.is_empty()
        || ["--bits", "--lsb-bits", "--vref", "--zoom-window"]
            .iter()
            .any(|k| flags.contains_key(k))
    {
        return Err("SAR options require --inputs POS,NEG".into());
    } else {
        None
    };
    let (circuit, ports) = deck
        .circuit(inputs.as_slice().as_flattened())
        .map_err(outcome::input)?;
    let ids = inputs.map(|names| names.map(|s| ports[&s.to_ascii_lowercase()]));
    let probe = opts
        .probe(|name| circuit.probe_node(name))?
        .ok_or("zoom requires --probe 'v(P[,N])'")?;
    let startup = ForkCampaign::startup(circuit.clone(), deck.config.clone(), vec![], at, end)
        .map_err(outcome::execution)?;
    let window = Window {
        mark: startup.snapshot(),
        reference: opts.verify.then_some((&circuit, &deck.config)),
        probe,
        step,
        end,
        // Match the result writer's stdout preview. Avoid buffering millions
        // of points per sample unless a full JSON file was requested.
        row_limit: if !outcome::json() {
            0
        } else if outcome::report().json_files.is_empty() {
            20
        } else {
            u64::MAX
        },
    };
    let samples = BranchPool::map_sweep(
        opts.vin.len().max(1),
        opts.workers,
        || Ok(()),
        |_, i| window.sample(ids.map(|ports| (ports, config, opts.vin[i]))),
    )
    .map_err(outcome::execution)?;
    let prefix = window.mark.prefix_steps();
    let trials: u128 = samples.iter().map(|(_, n)| u128::from(*n)).sum();
    let runs: Vec<_> = samples.into_iter().map(|(run, _)| run).collect();
    let suffix: u128 = runs.iter().map(|r| u128::from(r.steps - prefix)).sum();
    outcome::field("from_s", at.to_string());
    outcome::field("to_s", end.to_string());
    outcome::field("max_step_s", step.to_string());
    if let Some(names) = inputs {
        outcome::field("inputs", format!("[{}]", crate::quoted_list(names)));
        outcome::field("bits", config.n_bits.to_string());
        outcome::field("vref_v", config.vref_v.to_string());
        outcome::field("zoom_window_v", config.zoom_window_v.to_string());
        outcome::field("lsb_bits", config.always_zoom_lsb_bits.to_string());
    }
    outcome::field(
        "canonical_state_hash",
        quoted(&format!("{:016x}", window.mark.canonical_state_hash())),
    );
    Ok(Report {
        runs,
        prefix,
        steps: u128::from(prefix) + suffix,
        flat: trials * u128::from(prefix) + suffix,
    })
}
