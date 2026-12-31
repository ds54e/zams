//! Shared startup and monotone transient checks on a titled SPICE deck.
//!
//! The snapshot time is a solver stop. All scenarios have the *same* circuit
//! through its incoming limit. Parameter edits (including source parameters)
//! take effect there, followed by the optional external drive. A cold reference
//! must make the same stops and edits. Parameters that apply from power-on
//! require separate startups.
//!
//! A waveform contains the initial bias, accepted endpoints and both limits
//! of jumps. No watch deadline changes the adaptive mesh.

use crate::{
    error, parse_spice_str,
    snap_fork::CanonicalSnapshot,
    watch_abort::{CompiledWatch, WatchSpec},
    BranchPool, Circuit, CircuitBuilder, DenseStep, Node, NortonPortId, Result, Simulator,
    SpiceDeck, SpiceLine, SpiceTemplate,
};
use std::sync::Arc;

pub use crate::snap_fork::Scenario as Stimulus;
pub use crate::watch_abort::{
    IndicatorOutcome, WatchVerdict,
    WatchVerdict::{IrreversiblyFailed, Pending as StillPossible, Satisfied as IrreversiblyPassed},
};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared digest implementation private"
)]
#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "only the cold oracle hashes a contiguous byte slice"
    )
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// Absolute top-level parameter values at the fork, in SPICE units. Edits
/// support fixed-layout V/I/R/C/M/D decks. For example, a parameter in a
/// PWL source can change the stimulus and one in a MOS card can change VTO.
/// Use [ForkWatchCampaign::port] to address a registered Norton terminal.
#[derive(Clone, Copy, Debug)]
pub struct Scenario<'a> {
    pub parameters: &'a [(&'a str, f64)],
    pub stimulus: Stimulus,
}

impl Default for Scenario<'_> {
    fn default() -> Self {
        Self {
            parameters: &[],
            stimulus: Stimulus::Continue,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Watch<'a> {
    Disabled,
    /// Stop only on failure. Waveforms are available if every scenario completes.
    OnFailure(&'a WatchSpec),
    /// Stop on either irreversible verdict.
    OnDecision(&'a WatchSpec),
}

impl Watch<'_> {
    fn indicator(self, watch: &CompiledWatch, time: f64, steps: u64) -> Option<IndicatorOutcome> {
        let passed = match watch.verdict() {
            IrreversiblyFailed => false,
            IrreversiblyPassed if matches!(self, Self::OnDecision(_)) => true,
            _ => return None,
        };
        Some(IndicatorOutcome {
            passed,
            abort_time: time,
            accepted_steps: steps,
            violated_clause: watch.violated_clause(),
        })
    }
}

type Sample = (f64, Arc<[f64]>);

/// Available through [CampaignReport::full_trajectories] only when every
/// scenario reached the requested horizon.
///
/// ```compile_fail,E0308
/// use zams_solve::campaign_fork::{FullTrajectoryOutcome, IndicatorOutcome};
/// fn estimate(_: &FullTrajectoryOutcome) {}
/// fn misuse(early: &IndicatorOutcome) { estimate(early); }
/// ```
///
/// ```compile_fail,E0599
/// use zams_solve::campaign_fork::IndicatorOutcome;
/// fn misuse(early: &IndicatorOutcome) { early.continuous_qoi(|_| 0.); }
/// ```
#[derive(Debug)]
pub struct FullTrajectoryOutcome {
    /// Absent when observation was disabled.
    pub verdict: Option<WatchVerdict>,
    pub violated_clause: Option<usize>,
    pub accepted_steps: u64,
    prefix: Arc<[Sample]>,
    suffix: Vec<Sample>,
}

impl FullTrajectoryOutcome {
    pub fn samples(&self) -> impl DoubleEndedIterator<Item = (f64, &[f64])> {
        self.prefix
            .iter()
            .chain(&self.suffix)
            .map(|(t, x)| (*t, x.as_ref()))
    }

    pub fn continuous_qoi(&self, measure: impl FnOnce(&Self) -> f64) -> Result<f64> {
        let value = measure(self);
        if !value.is_finite() {
            return Err(error("non-finite continuous quantity"));
        }
        Ok(value)
    }
}

#[derive(Debug)]
enum Outcome {
    Aborted(IndicatorOutcome),
    Full(FullTrajectoryOutcome),
}

#[derive(Debug)]
pub struct ScenarioRun {
    outcome: Outcome,
    /// Accepted steps after the shared snapshot.
    pub suffix_steps: u64,
    /// Rejected trials after the shared snapshot.
    pub suffix_rejected: u64,
    /// SHA-256 through the last observed record, even on abort. Each record
    /// is time followed by all solution rows, as little-endian binary64.
    pub waveform_sha256: String,
}

impl ScenarioRun {
    /// A disabled watch has no verdict, including on a complete trajectory.
    pub fn verdict(&self) -> Option<WatchVerdict> {
        match &self.outcome {
            Outcome::Aborted(early) if early.passed => Some(IrreversiblyPassed),
            Outcome::Aborted(_) => Some(IrreversiblyFailed),
            Outcome::Full(full) => full.verdict,
        }
    }

    pub fn violated_clause(&self) -> Option<usize> {
        match &self.outcome {
            Outcome::Aborted(early) => early.violated_clause,
            Outcome::Full(full) => full.violated_clause,
        }
    }

    /// Accepted steps through the early decision or the requested horizon.
    pub fn accepted_steps(&self) -> u64 {
        match &self.outcome {
            Outcome::Aborted(early) => early.accepted_steps,
            Outcome::Full(full) => full.accepted_steps,
        }
    }

    /// Present only on early exit, including a decision during shared startup.
    pub fn indicator(&self) -> Option<IndicatorOutcome> {
        match self.outcome {
            Outcome::Aborted(early) => Some(early),
            Outcome::Full(_) => None,
        }
    }
}

#[derive(Debug)]
pub struct CampaignReport {
    pub canonical_state_hash: u64,
    pub prefix_steps: u64,
    pub prefix_rejected: u64,
    scenarios: Vec<ScenarioRun>,
}

impl CampaignReport {
    /// Read-only results in declaration order. The population cannot be
    /// shortened to remove aborted corners before requesting trajectories.
    ///
    /// ```compile_fail,E0616
    /// use zams_solve::campaign_fork::CampaignReport;
    /// fn filter(report: &mut CampaignReport) {
    ///     report.scenarios.retain(|run| run.indicator().is_none());
    /// }
    /// ```
    pub fn scenarios(&self) -> &[ScenarioRun] {
        &self.scenarios
    }

    /// Actual accepted work. No extrapolation of an aborted adaptive mesh.
    pub fn total_steps(&self) -> u128 {
        u128::from(self.prefix_steps)
            + self
                .scenarios
                .iter()
                .map(|s| u128::from(s.suffix_steps))
                .sum::<u128>()
    }

    /// Require the entire population before computing a continuous estimator.
    /// Dropping just the aborted corners would bias the sample.
    ///
    /// ```compile_fail,E0616
    /// use zams_solve::campaign_fork::CampaignReport;
    /// fn select_one(report: &CampaignReport) {
    ///     let outcome = &report.scenarios()[0].outcome;
    /// }
    /// ```
    pub fn full_trajectories(&self) -> Result<Vec<&FullTrajectoryOutcome>> {
        self.scenarios
            .iter()
            .map(|run| match &run.outcome {
                Outcome::Full(full) => Ok(full),
                Outcome::Aborted(_) => Err(error("continuous estimator requires all trajectories")),
            })
            .collect()
    }
}

// The scalar parser resolves the analysis and the nominal layout. Keep the
// parameterized cards too: apply_parameters_with binds them through the safe
// registered-model path and lets us add ports before assembly.
struct Netlist {
    deck: SpiceDeck,
    template: SpiceTemplate,
    ports: Vec<String>,
}

impl Netlist {
    fn parse(text: &str, ports: &[&str]) -> Result<Self> {
        let mut deck = parse_spice_str(text, None)?;
        deck.meyer_mos1 = true;
        if !deck.libraries.is_empty() {
            return Err(error("fork campaign requires built-in SPICE devices"));
        }
        let mut cards: Vec<SpiceLine> = Vec::new();
        for line in text.lines().skip(1) {
            let line = line.split(';').next().unwrap().trim();
            if line.is_empty() || line.starts_with('*') {
                continue;
            }
            if let Some(rest) = line.strip_prefix('+') {
                let card = cards
                    .last_mut()
                    .ok_or_else(|| error("unexpected continuation"))?;
                card.text.push(' ');
                card.text.push_str(rest);
            } else {
                cards.push(SpiceLine {
                    text: line.into(),
                    source: None,
                });
            }
        }
        let template = SpiceTemplate::from_lines(cards)?.with_meyer_mos1();
        let mut terminals = Vec::new();
        for port in ports {
            let name = port.to_ascii_lowercase();
            if terminals.contains(&name) {
                return Err(error(format!("duplicate Norton terminal {port}")));
            }
            terminals.push(name);
        }
        Ok(Self {
            deck,
            template,
            ports: terminals,
        })
    }

    fn assemble(
        &self,
        circuit: &mut Circuit,
        parameters: &[(&str, f64)],
    ) -> Result<Vec<NortonPortId>> {
        let mut ports = Vec::new();
        circuit.apply_parameters_with(
            &self.template,
            0,
            parameters,
            &Default::default(),
            |deck, b| {
                if !self.deck.same_sweep_topology(deck)
                    || self.deck.tran != deck.tran
                    || self.deck.tran_start != deck.tran_start
                    // Compare the resolved .tran cap before source limits apply.
                    || self.deck.transient_config()?.max_step != deck.transient_config()?.max_step
                    || self.deck.tran_uic != deck.tran_uic
                    || self.deck.options != deck.options
                    || self.deck.ic != deck.ic
                    || self.deck.capacitor_ic != deck.capacitor_ic
                    || self.deck.nodeset != deck.nodeset
                {
                    return Err(error(
                        "fork edit changed topology, analysis or startup conditions",
                    ));
                }
                for name in &self.ports {
                    let node = b
                        .existing_node(name)
                        .ok_or_else(|| error(format!("unknown Norton terminal {name}")))?;
                    ports.push(b.norton_port(node, None, 0.01, 0.)?);
                }
                Ok(())
            },
        )?;
        Ok(ports)
    }

    fn edit(&self, sim: &mut Simulator, parameters: &[(&str, f64)]) -> Result<()> {
        if parameters.is_empty() {
            return Ok(());
        }
        // Reassembly cannot transplant delay lines or other private device
        // histories. For these stamps all dynamic storage is in the jump seed.
        if self
            .deck
            .elements()
            .iter()
            .any(|e| !matches!(e.kind, 'v' | 'i' | 'r' | 'c' | 'm' | 'd'))
        {
            return Err(error("parameter edits require a V/I/R/C/M/D deck"));
        }
        let seed = sim.jump_seed()?;
        let (layout, _) = sim.circuit.checkpoint_key(true)?;
        self.assemble(&mut sim.circuit, parameters)?;
        // A small resistor, for example, can add a branch without changing
        // the names or connectivity on the source cards.
        let (edited, _) = sim.circuit.checkpoint_key(true)?;
        if edited.0 != layout.0 {
            return Err(error("fork edit changed the assembled row layout"));
        }
        sim.config.max_step = self
            .deck
            .transient_config()?
            .max_step
            .min(sim.circuit.max_source_step());
        if sim.config.max_step < sim.config.min_step {
            return Err(error(
                "edited source requires a step below the configured minimum",
            ));
        }
        sim.jump_from(&seed)?;
        Ok(())
    }
}

/// A reusable copy-on-write branch point and its shared accepted waveform.
pub struct ForkWatchCampaign {
    netlist: Netlist,
    circuit: Circuit,
    ports: Vec<NortonPortId>,
    snapshot: Arc<CanonicalSnapshot>,
    prefix: Arc<[Sample]>,
    prefix_rejected: u64,
    stop: f64,
}

impl ForkWatchCampaign {
    /// Parse one titled SPICE deck, bind ground-referenced Norton terminals
    /// (initially open), then integrate once to `t_snap` in seconds.
    pub fn from_spice(text: &str, t_snap: f64, ports: &[&str]) -> Result<Self> {
        let netlist = Netlist::parse(text, ports)?;
        let config = netlist.deck.transient_config()?;
        let (_, stop) = netlist.deck.tran.unwrap();
        if !(0. ..=stop).contains(&t_snap) {
            return Err(error("snapshot time outside transient horizon"));
        }
        let mut circuit = CircuitBuilder::new().build()?;
        let ports = netlist.assemble(&mut circuit, &[])?;
        let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
        let mut prefix = vec![(sim.time, sim.x.clone())];
        let mut last = None;
        while sim.time < t_snap {
            if let Some(step) = last.take() {
                sim.recycle_step(step);
            }
            last = Some(advance(&mut sim, t_snap, &mut prefix)?);
        }
        sim.finish_flight_record();
        let snapshot = CanonicalSnapshot::capture(&sim, last.as_ref())?;
        Ok(Self {
            netlist,
            circuit,
            ports,
            snapshot,
            prefix: prefix.into(),
            prefix_rejected: sim.stats.rejected,
            stop,
        })
    }

    pub fn snapshot(&self) -> &Arc<CanonicalSnapshot> {
        &self.snapshot
    }

    pub fn node(&self, name: &str) -> Result<Node> {
        self.circuit
            .probe_node(name)
            .ok_or_else(|| error(format!("unknown campaign node {name}")))
    }

    pub fn port(&self, name: &str) -> Result<NortonPortId> {
        self.netlist
            .ports
            .iter()
            .position(|p| p.eq_ignore_ascii_case(name))
            .map(|i| self.ports[i])
            .ok_or_else(|| error(format!("unregistered Norton port {name}")))
    }

    /// Compile and observe startup once. Every lane clones the resulting
    /// latches, including crossings and hold intervals spanning the fork.
    pub fn run(
        &self,
        scenarios: &[Scenario<'_>],
        watch: Watch<'_>,
        workers: usize,
    ) -> Result<CampaignReport> {
        if scenarios.is_empty() {
            return Err(error("fork campaign requires at least one scenario"));
        }
        let mut observer = match watch {
            Watch::Disabled => None,
            Watch::OnFailure(spec) | Watch::OnDecision(spec) => Some(spec.compile(self.stop)?),
        };
        // A fork at the horizon can still add limits. Leave those records
        // for the lane that knows which one closes the watch.
        let (shared, horizon) = self
            .prefix
            .split_at(self.prefix.partition_point(|(t, _)| *t < self.stop));
        let mut prefix_abort = None;
        if let Some(w) = &mut observer {
            let mut steps = 0;
            let mut previous = 0.;
            for (i, (time, state)) in shared.iter().enumerate() {
                // A step advances time once, even when it records both limits.
                steps += u64::from(*time > previous);
                previous = *time;
                w.record(*time, state, false)?;
                // Like run_one, include both limits of a jump before aborting.
                if shared.get(i + 1).is_some_and(|(t, _)| t == time) {
                    continue;
                }
                if let Some(early) = watch.indicator(w, *time, steps) {
                    prefix_abort = Some((early, waveform_hash(shared[..=i].iter())?));
                    break;
                }
            }
        }
        let scenarios = BranchPool::map_sweep(
            scenarios.len(),
            workers,
            || Ok(()),
            |_, i| {
                self.run_one(
                    scenarios[i],
                    watch,
                    observer.as_ref(),
                    horizon,
                    prefix_abort.as_ref(),
                )
            },
        )?;
        Ok(CampaignReport {
            canonical_state_hash: self.snapshot.canonical_state_hash(),
            prefix_steps: self.snapshot.prefix_steps(),
            prefix_rejected: self.prefix_rejected,
            scenarios,
        })
    }

    fn run_one(
        &self,
        scenario: Scenario<'_>,
        watch: Watch<'_>,
        observer: Option<&CompiledWatch>,
        horizon: &[Sample],
        prefix_abort: Option<&(IndicatorOutcome, String)>,
    ) -> Result<ScenarioRun> {
        let mut sim = self.snapshot.fork()?;
        let mut suffix = Vec::new();
        self.netlist.edit(&mut sim, scenario.parameters)?;
        if !scenario.parameters.is_empty() {
            suffix.push((sim.time, sim.x.clone()));
        }
        let mut release = None;
        if let Stimulus::Norton {
            port,
            conductance,
            current,
            release: end,
        } = scenario.stimulus
        {
            if let Some(end) = end {
                if !(sim.time < end && end <= self.stop) {
                    return Err(error(
                        "Norton release must be after the fork and within the horizon",
                    ));
                }
                release = Some((end, port));
            }
            drive(&mut sim, port, conductance, current, &mut suffix)?;
        }
        // Even a startup failure must not mask an invalid edit or drive.
        if let Some((early, hash)) = prefix_abort {
            return Ok(ScenarioRun {
                outcome: Outcome::Aborted(*early),
                suffix_steps: 0,
                suffix_rejected: 0,
                waveform_sha256: hash.clone(),
            });
        }
        let mut observer = observer.cloned();
        let mut cursor = 0;
        let abort = loop {
            if let Some((end, port)) = release {
                if sim.time == end {
                    drive(&mut sim, port, 0., 0., &mut suffix)?;
                    release = None;
                }
            }
            if sim.time == self.stop {
                let before = sim.x.clone();
                sim.finish_transient()?;
                if !Arc::ptr_eq(&before, &sim.x) {
                    suffix.push((sim.time, sim.x.clone()));
                }
            }
            if let Some(w) = &mut observer {
                let mut records = horizon.iter().chain(&suffix[cursor..]).peekable();
                while let Some((time, state)) = records.next() {
                    w.record(*time, state, *time == self.stop && records.peek().is_none())?;
                }
                cursor = suffix.len();
                if sim.time < self.stop {
                    if let Some(early) = watch.indicator(w, sim.time, sim.stats.accepted) {
                        break Some(early);
                    }
                }
            }
            if sim.time == self.stop {
                break None;
            }
            let limit = release.map_or(self.stop, |(t, _)| t);
            let step = advance(&mut sim, limit, &mut suffix)?;
            sim.recycle_step(step);
        };
        let waveform_sha256 = waveform_hash(self.prefix.iter().chain(&suffix))?;
        let accepted_steps = sim.stats.accepted;
        let outcome = if let Some(early) = abort {
            Outcome::Aborted(early)
        } else {
            Outcome::Full(FullTrajectoryOutcome {
                verdict: observer.as_ref().map(CompiledWatch::verdict),
                violated_clause: observer.as_ref().and_then(CompiledWatch::violated_clause),
                accepted_steps,
                prefix: self.prefix.clone(),
                suffix,
            })
        };
        Ok(ScenarioRun {
            outcome,
            suffix_steps: accepted_steps - self.snapshot.prefix_steps(),
            suffix_rejected: sim.stats.rejected - self.prefix_rejected,
            waveform_sha256,
        })
    }
}

fn advance(sim: &mut Simulator, limit: f64, samples: &mut Vec<Sample>) -> Result<DenseStep> {
    let (time, before) = (sim.time, sim.x.clone());
    let (step, _) = sim.step(limit)?;
    if step.start != time || step.end != sim.time || sim.time <= time || sim.time > limit {
        return Err(error("invalid campaign step"));
    }
    if !Arc::ptr_eq(&before, &step.first) {
        samples.push((step.start, step.first.clone()));
    }
    if !Arc::ptr_eq(&step.last, &sim.x) {
        samples.push((step.end, step.last.clone()));
    }
    samples.push((sim.time, sim.x.clone()));
    Ok(step)
}

fn drive(
    sim: &mut Simulator,
    port: NortonPortId,
    g: f64,
    j: f64,
    samples: &mut Vec<Sample>,
) -> Result<()> {
    let before = sim.x.clone();
    sim.set_norton_drive(port, g, j)?;
    if !Arc::ptr_eq(&before, &sim.x) {
        samples.push((sim.time, sim.x.clone()));
    }
    Ok(())
}

// Stream the shared prefix in place. A byte vector per worker would copy
// the whole trajectory precisely when all of the branches finish together.
fn waveform_hash<'a>(samples: impl Iterator<Item = &'a Sample>) -> Result<String> {
    struct Bytes<I>(I);
    impl<I: Iterator<Item = u8>> std::io::Read for Bytes<I> {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            let mut n = 0;
            for (dst, src) in buf.iter_mut().zip(&mut self.0) {
                *dst = src;
                n += 1;
            }
            Ok(n)
        }
    }
    let bytes = samples
        .flat_map(|(t, x)| std::iter::once(t).chain(x.iter()))
        .flat_map(|x| x.to_le_bytes());
    let digest = portable_sha::sha256_reader(Bytes(bytes)).map_err(|e| error(e.to_string()))?;
    Ok(portable_sha::hex(&digest))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::watch_abort::{run_transient_with_watch, WatchRunOutcome};
    use std::collections::BTreeSet;

    const SNAP: f64 = 60e-9;
    const END: f64 = 78e-9;
    const FLOOR: f64 = 0.8;

    // Two CMOS gain stages, a junction clamp and a distributed RC load.
    // Charge the rail, exercise both directions and finish startup high.
    const DECK: &str = "CMOS buffer startup and load step
.param rail=1.2 vt=0.36
Vdd vdd 0 PWL(0 0 8n {rail})
Vin in 0 PWL(0 0 10n 0 13n 1.2 23n 1.2 26n 0 34n 0 37n 1.2)
.model nch NMOS (level=1 vto=0.35 kp=160u lambda=0.03)
.model pch PMOS (level=1 vto={-vt} kp=80u lambda=0.03)
.model clamp D(is=1p n=1.1)
Mp1 mid in vdd vdd pch w=4u l=1u
Mn1 mid in 0 0 nch w=2u l=1u
Cmid mid 0 0.3p
Mp2 drv mid vdd vdd pch w=8u l=1u
Mn2 drv mid 0 0 nch w=4u l=1u
Cdrv drv 0 0.4p
Rwire drv out 150
Cout out 0 2p
Rbleed out 0 200k
Dclamp out vdd clamp
.option method=trbdf2
.tran 250p 105n
.end";

    #[derive(Debug, Clone, Copy)]
    struct Corner {
        rail: f64,
        vt: f64,
        load: f64,
    }

    fn corners() -> Vec<Corner> {
        let mut points = Vec::new();
        for rail in [0.9, 1.08, 1.2] {
            for vt in [0.27, 0.4, 0.55] {
                for load in [30e-6, 100e-6, 200e-6, 360e-6] {
                    points.push(Corner { rail, vt, load });
                }
            }
        }
        points
    }

    fn sweep(workers: usize) -> Result<[CampaignReport; 3]> {
        let campaign = ForkWatchCampaign::from_spice(DECK, SNAP, &["out"])?;
        let port = campaign.port("OUT")?;
        let probe = campaign.node("out")?;
        let spec = WatchSpec::MustCrossBy {
            probe,
            threshold: 0.7,
            rising: true,
            deadline: SNAP,
        }
        .and(WatchSpec::MustStayWithin {
            probe,
            lo: FLOOR,
            hi: 1.5,
            window: [SNAP, END],
        });
        let points = corners();
        let edits: Vec<_> = points
            .iter()
            .map(|p| [("rail", p.rail), ("vt", p.vt)])
            .collect();
        let cases: Vec<_> = points
            .iter()
            .zip(&edits)
            .map(|(p, parameters)| Scenario {
                parameters,
                stimulus: Stimulus::Norton {
                    port,
                    conductance: p.load,
                    current: 0.,
                    release: None,
                },
            })
            .collect();
        Ok([
            campaign.run(&cases, Watch::Disabled, workers)?,
            campaign.run(&cases, Watch::OnFailure(&spec), workers)?,
            campaign.run(&cases, Watch::OnDecision(&spec), workers)?,
        ])
    }

    // Assemble the reference independently with literal corner values.
    // No snapshot, campaign stepping, observer or early termination.
    struct Cold {
        samples: Vec<Sample>,
        steps: u64,
        rejected: u64,
        pass: bool,
        decision: usize,
        decision_steps: u64,
    }

    fn cold(p: Corner) -> Result<Cold> {
        let nominal = parse_spice_str(DECK, None)?;
        let (_, stop) = nominal.tran.unwrap();
        let assemble = |text: &str| -> Result<_> {
            let cards = SpiceTemplate::from_stream(text.lines().skip(1).map(|s| (s, None)))?;
            let mut c = CircuitBuilder::new().build()?;
            let mut output = None;
            c.apply_parameters_with(&cards, 0, &[], &Default::default(), |_, b| {
                let out = b.existing_node("out").unwrap();
                output = Some(b.norton_port(out, None, 0.01, 0.)?);
                Ok(())
            })?;
            Ok((c, output.unwrap()))
        };
        let (c, _) = assemble(DECK)?;
        let out = c.node("out").unwrap();
        let rail = c.node("vdd").unwrap();
        let mut sim = Simulator::new(c, nominal.transient_config()?, vec![], true)?;
        let mut samples = vec![(sim.time, sim.x.clone())];
        let mut steps = vec![0];
        for limit in [SNAP, stop] {
            while sim.time < limit {
                let (s, _) = sim.step(limit)?;
                // There are no source jumps or switching events in this deck.
                assert!(Arc::ptr_eq(&s.first, &samples.last().unwrap().1));
                assert!(Arc::ptr_eq(&s.last, &sim.x));
                samples.push((sim.time, sim.x.clone()));
                steps.push(sim.stats.accepted);
                sim.recycle_step(s);
            }
            if limit == SNAP {
                assert!(sim.voltage(out) > 1.);
                let seed = sim.jump_seed()?;
                let (new, port) = assemble(
                    &DECK.replace("rail=1.2 vt=0.36", &format!("rail={} vt={}", p.rail, p.vt)),
                )?;
                sim.circuit = new;
                sim.jump_from(&seed)?;
                assert!((sim.voltage(rail) - p.rail).abs() < 1e-10);
                assert!((sim.circuit.mos1_instance("Mp2").unwrap().vth - p.vt).abs() < 1e-10);
                samples.push((sim.time, sim.x.clone()));
                steps.push(sim.stats.accepted);
                sim.set_norton_drive(port, p.load, 0.)?;
                samples.push((sim.time, sim.x.clone()));
                steps.push(sim.stats.accepted);
            }
        }
        sim.finish_transient()?;
        assert_eq!(sim.time, stop);
        assert!(Arc::ptr_eq(&sim.x, &samples.last().unwrap().1));

        // Independent, offline PWL oracle. The start of the window is an
        // accepted stop. Clip its final chord to the inclusive upper bound.
        let y = |i: usize| samples[i].1[out.0];
        assert!(y(0) < 0.7 && samples.iter().any(|(t, x)| *t <= SNAP && x[out.0] >= 0.7));
        let end = samples.partition_point(|(t, _)| *t <= END);
        let failure = (samples.partition_point(|(t, _)| *t < SNAP)..=end).find(|&i| {
            let v = if i == end {
                let u = (END - samples[i - 1].0) / (samples[i].0 - samples[i - 1].0);
                y(i - 1) + u * (y(i) - y(i - 1))
            } else {
                y(i)
            };
            !(FLOOR..=1.5).contains(&v)
        });
        let decision = failure.unwrap_or(end);
        Ok(Cold {
            samples,
            steps: sim.stats.accepted,
            rejected: sim.stats.rejected,
            pass: failure.is_none(),
            decision,
            decision_steps: steps[decision],
        })
    }

    fn cold_hash(samples: &[Sample]) -> String {
        let mut bytes = Vec::new();
        for (t, x) in samples {
            bytes.extend(t.to_le_bytes());
            for v in x.iter() {
                bytes.extend(v.to_le_bytes());
            }
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }

    fn same_waveform(full: &FullTrajectoryOutcome, cold: &Cold) {
        assert_eq!(full.accepted_steps, cold.steps);
        assert_eq!(full.samples().count(), cold.samples.len());
        for ((t, x), (expected, state)) in full.samples().zip(&cold.samples) {
            assert_eq!(t.to_bits(), expected.to_bits());
            assert_eq!(x.len(), state.len());
            for (row, (a, b)) in x.iter().zip(state.iter()).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "t={t:e} row={row}");
            }
        }
    }

    fn check_indicator(run: &ScenarioRun, cold: &Cold) {
        let early = run.indicator().expect("expected early decision");
        assert_eq!(early.passed, cold.pass);
        assert_eq!(early.violated_clause, (!cold.pass).then_some(1));
        assert_eq!(
            early.abort_time.to_bits(),
            cold.samples[cold.decision].0.to_bits()
        );
        assert_eq!(early.accepted_steps, cold.decision_steps);
        assert!(early.steps_saved(cold.steps).unwrap() > 0);
        assert_eq!(
            run.waveform_sha256,
            cold_hash(&cold.samples[..=cold.decision])
        );
    }

    #[test]
    fn nonlinear_load_sweep_matches_all_cold_runs_and_saves_steps() -> Result<()> {
        let [off, watched, decisions] = sweep(1)?;
        let cases = corners();
        let mut failed = 0;
        let mut cold_steps = 0u128;
        let mut hashes = BTreeSet::new();
        assert_eq!(off.scenarios.len(), cases.len());
        let complete = off.full_trajectories()?;
        for (i, p) in cases.iter().enumerate() {
            let reference = cold(*p)?;
            cold_steps += u128::from(reference.steps);
            let run = &off.scenarios[i];
            assert_eq!(off.prefix_steps + run.suffix_steps, reference.steps);
            assert_eq!(
                off.prefix_rejected + run.suffix_rejected,
                reference.rejected
            );
            assert!(complete[i].verdict.is_none());
            same_waveform(complete[i], &reference);
            assert_eq!(run.waveform_sha256, cold_hash(&reference.samples));
            assert!(hashes.insert(&run.waveform_sha256));
            let on = &watched.scenarios[i];
            if reference.pass {
                let Outcome::Full(full) = &on.outcome else {
                    panic!("false failure {p:?}")
                };
                assert_eq!(full.verdict, Some(IrreversiblyPassed));
                assert_eq!(full.violated_clause, None);
                same_waveform(full, &reference);
                assert_eq!(on.waveform_sha256, run.waveform_sha256);
            } else {
                failed += 1;
                check_indicator(on, &reference);
            }
            check_indicator(&decisions.scenarios[i], &reference);
        }
        assert!(failed * 10 >= 3 * cases.len() && failed < cases.len());
        assert!(watched.full_trajectories().is_err());
        assert!(decisions.full_trajectories().is_err());
        let work = watched.total_steps();
        assert_eq!(
            cold_steps - off.total_steps(),
            u128::from(off.prefix_steps) * (cases.len() - 1) as u128
        );
        assert!(work < off.total_steps());
        println!("{} corners, {failed} failed, 0 false failures, 0 false passes, 0 ULP. Accepted steps cold={cold_steps}, prefix={}, fork only={}, fork + failure abort={work}, reduction={:.3}x",
            cases.len(), off.prefix_steps, off.total_steps(), cold_steps as f64 / work as f64);
        assert!(cold_steps * 2 >= 5 * work);
        Ok(())
    }

    #[test]
    fn d1_independent_startups_match_at_1_4_8_workers() -> Result<()> {
        let serial = sweep(1)?;
        for workers in [4, 8] {
            for (a, b) in serial.iter().zip(sweep(workers)?) {
                assert_eq!(a.canonical_state_hash, b.canonical_state_hash);
                assert_eq!(a.prefix_steps, b.prefix_steps);
                assert_eq!(a.prefix_rejected, b.prefix_rejected);
                assert_eq!(a.scenarios.len(), b.scenarios.len());
                for (x, y) in a.scenarios.iter().zip(b.scenarios) {
                    assert_eq!(x.suffix_steps, y.suffix_steps);
                    assert_eq!(x.suffix_rejected, y.suffix_rejected);
                    assert_eq!(x.waveform_sha256, y.waveform_sha256);
                    match (&x.outcome, &y.outcome) {
                        (Outcome::Aborted(i), Outcome::Aborted(j)) => {
                            assert_eq!(i, j);
                            assert_eq!(i.abort_time.to_bits(), j.abort_time.to_bits());
                        }
                        (Outcome::Full(i), Outcome::Full(j)) => {
                            assert_eq!(i.verdict, j.verdict);
                            assert_eq!(i.violated_clause, j.violated_clause);
                            assert_eq!(i.accepted_steps, j.accepted_steps);
                        }
                        _ => panic!("changed outcome at {workers} workers"),
                    }
                }
            }
        }
        println!("D1 matched all ordered outcomes, abort times, steps and waveform SHA-256 at 1/4/8 workers");
        Ok(())
    }

    #[test]
    fn uninterrupted_gear_matches_cold_and_portable_resume() -> Result<()> {
        let deck = "RC with stored history
V1 in 0 SIN(0 1 10meg)
R1 in out 1k
C1 out 0 2p
.option method=gear
.tran 1n 80n";
        let at = 21.3e-9;
        let campaign = ForkWatchCampaign::from_spice(deck, at, &[])?;
        let out = campaign.node("out")?;
        let watch = WatchSpec::SettleWithinBy {
            probe: out,
            target: 0.,
            band: 1.1,
            hold_duration: 30e-9,
            deadline: 32e-9,
        };
        let report = campaign.run(&[Scenario::default()], Watch::OnFailure(&watch), 1)?;
        let full = report.full_trajectories()?[0];
        assert_eq!(full.verdict, Some(IrreversiblyPassed));
        let fresh = || {
            Simulator::new(
                campaign.circuit.clone(),
                campaign.netlist.deck.transient_config()?,
                vec![],
                true,
            )
        };
        let mut cold = fresh()?;
        let mut samples = full.samples();
        let same = |sim: &Simulator, (time, state): (f64, &[f64])| {
            assert_eq!(sim.time.to_bits(), time.to_bits());
            assert_eq!(sim.x.len(), state.len());
            assert!(sim
                .x
                .iter()
                .zip(state)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
        };
        same(&cold, samples.next().unwrap());
        while cold.time < at {
            let step = cold.step(at)?.0;
            same(&cold, samples.next().unwrap());
            cold.recycle_step(step);
        }
        let cp = cold.checkpoint(b"startup")?;
        let mut resumed = fresh()?;
        resumed.resume(&cp)?;
        while cold.time < campaign.stop {
            let a = cold.step(campaign.stop)?.0;
            let b = resumed.step(campaign.stop)?.0;
            let expected = samples.next().unwrap();
            same(&cold, expected);
            same(&resumed, expected);
            cold.recycle_step(a);
            resumed.recycle_step(b);
        }
        assert!(samples.next().is_none());
        assert_eq!(cold.stats.accepted, full.accepted_steps);
        assert_eq!(cold.trajectory_digest(), resumed.trajectory_digest());
        let final_v = full.continuous_qoi(|run| run.samples().next_back().unwrap().1[out.0])?;
        assert_eq!(final_v.to_bits(), cold.voltage(out).to_bits());
        assert!(full.continuous_qoi(|_| f64::NAN).is_err());
        Ok(())
    }

    #[test]
    fn jump_is_instantaneous_and_the_last_limit_closes_the_watch() -> Result<()> {
        let at = 1e-9;
        let campaign =
            ForkWatchCampaign::from_spice("Load pulse\nR1 out 0 1k\n.tran 1n 4n", at, &["out"])?;
        let probe = campaign.node("out")?;
        let pulse = Scenario {
            parameters: &[],
            stimulus: Stimulus::Norton {
                port: campaign.port("out")?,
                conductance: 0.,
                current: 1e-3,
                release: Some(campaign.stop),
            },
        };
        let crossing = |deadline, rising| WatchSpec::MustCrossBy {
            probe,
            threshold: 0.5,
            rising,
            deadline,
        };
        for (deadline, pass) in [(at.next_down(), false), (at, true)] {
            let spec = crossing(deadline, true);
            let report = campaign.run(&[pulse], Watch::OnDecision(&spec), 1)?;
            let Outcome::Aborted(early) = report.scenarios[0].outcome else {
                panic!("missed jump")
            };
            assert_eq!(early.passed, pass);
            assert_eq!(early.abort_time.to_bits(), at.to_bits());
            assert_eq!(report.total_steps(), u128::from(report.prefix_steps));
        }
        let fall = crossing(campaign.stop, false);
        let high = WatchSpec::NoRailCollapse {
            probe,
            min_voltage: 0.5,
            after_t: 2e-9,
        };
        for (spec, verdict) in [
            (fall.clone(), IrreversiblyPassed),
            (high.clone(), IrreversiblyFailed),
            (high.or(fall), IrreversiblyPassed),
        ] {
            let report = campaign.run(&[pulse], Watch::OnDecision(&spec), 1)?;
            let full = report.full_trajectories()?[0];
            assert_eq!(full.verdict, Some(verdict));
            let limits: Vec<_> = full
                .samples()
                .filter(|(t, _)| *t == campaign.stop)
                .map(|(_, x)| x[probe.0])
                .collect();
            assert_eq!(limits.len(), 2);
            assert!(limits[0] > 0.9 && limits[1] < 0.1);
        }
        Ok(())
    }

    #[test]
    fn fork_changes_resistance_with_fixed_temperature_coefficients() -> Result<()> {
        let run = |temp: f64, card: &str, factor: f64| -> Result<f64> {
            let deck = format!(
                "RC fork
.param r={} tc=0.01
.temp {temp}
V1 in 0 pwl(0 0 1n 1)
R1 in out {card}
C1 out 0 1n
.tran 10n 1u
.end",
                1000. * factor
            );
            let campaign = ForkWatchCampaign::from_spice(&deck, 500e-9, &[])?;
            let out = campaign.node("out")?;
            let scenario = Scenario {
                parameters: &[("r", 2000. * factor)],
                ..Scenario::default()
            };
            let report = campaign.run(&[scenario], Watch::Disabled, 1)?;
            let full = report.full_trajectories()?[0];
            let value = full.samples().next_back().unwrap().1[out.0];
            if card.contains("tc1") {
                let changed = Scenario {
                    parameters: &[("tc", 0.02)],
                    ..Scenario::default()
                };
                assert!(campaign.run(&[changed], Watch::Disabled, 1).is_err());
            }
            Ok(value)
        };
        for (temp, factor) in [(27., 1.), (77., 1.5)] {
            let plain = run(temp, "{r}", factor)?;
            for card in ["{r} tc1={tc}", "tc1={tc} r={r}"] {
                assert_eq!(run(temp, card, 1.)?, plain);
            }
        }
        Ok(())
    }

    #[test]
    fn fork_rejects_changes_to_tran_max_step_and_start() -> Result<()> {
        for (parameter, window, edit) in [
            ("tmax=1n", "0 {tmax}", ("tmax", 2e-9)),
            ("start=0", "{start} 1n", ("start", 1e-9)),
        ] {
            let deck = format!(
                "Transient limits\n.param {parameter}\nR1 out 0 1k\n.tran 250p 105n {window}"
            );
            let campaign = ForkWatchCampaign::from_spice(&deck, 1e-9, &[])?;
            let changed = Scenario {
                parameters: &[edit],
                ..Scenario::default()
            };
            let err = campaign.run(&[changed], Watch::Disabled, 1).unwrap_err();
            assert!(err.to_string().contains("fork edit changed"), "{err}");
        }
        Ok(())
    }

    fn standalone(campaign: &ForkWatchCampaign, spec: &WatchSpec) -> Result<WatchRunOutcome> {
        run_transient_with_watch(
            campaign.circuit.clone(),
            campaign.netlist.deck.transient_config()?,
            spec.compile(campaign.stop)?,
            true,
        )
    }

    #[test]
    fn horizon_jump_ties_the_rail_and_crossing_on_the_outgoing_limit() -> Result<()> {
        let deck = "Rail drop\nV1 out 0 PWL(0 1 4n 1 4n 0)\nR1 out 0 1k\n.tran 250p 4n";
        for at in [1e-9, 4e-9] {
            let campaign = ForkWatchCampaign::from_spice(deck, at, &[])?;
            let probe = campaign.node("out")?;
            let spec = WatchSpec::NoRailCollapse {
                probe,
                min_voltage: 0.5,
                after_t: 0.,
            }
            .and(WatchSpec::MustCrossBy {
                probe,
                threshold: 1.5,
                rising: true,
                deadline: campaign.stop,
            });
            let WatchRunOutcome::Complete(reference) = standalone(&campaign, &spec)? else {
                panic!("unexpected early decision")
            };
            assert_eq!(reference.violated_clause, Some(0));
            let report = campaign.run(&[Scenario::default()], Watch::OnFailure(&spec), 1)?;
            let run = &report.scenarios()[0];
            assert_eq!(run.indicator(), None);
            assert_eq!(run.verdict(), Some(reference.verdict));
            assert_eq!(run.violated_clause(), reference.violated_clause);
            assert_eq!(run.accepted_steps(), report.prefix_steps + run.suffix_steps);
        }
        Ok(())
    }

    #[test]
    fn settle_hold_survives_an_in_band_jump_at_the_fork() -> Result<()> {
        let deck = "Step\n.param v=0\nV1 out 0 {v}\nR1 out 0 1k\n.tran 250p 4n";
        let campaign = ForkWatchCampaign::from_spice(deck, 1e-9, &[])?;
        let probe = campaign.node("out")?;
        let spec = WatchSpec::SettleWithinBy {
            probe,
            target: 0.5,
            band: 0.6,
            hold_duration: 2e-9,
            deadline: 2.5e-9,
        };
        let step = Scenario {
            parameters: &[("v", 1.)],
            ..Scenario::default()
        };
        let report = campaign.run(&[step], Watch::OnFailure(&spec), 1)?;
        let full = report.full_trajectories()?[0];
        assert_eq!(full.verdict, Some(IrreversiblyPassed));
        let limits: Vec<_> = full
            .samples()
            .filter(|(t, _)| *t == campaign.snapshot().time())
            .map(|(_, x)| x[probe.0])
            .collect();
        assert_eq!(limits, [0., 1.]);
        Ok(())
    }

    #[test]
    fn prefix_decisions_keep_their_time_step_and_waveform() -> Result<()> {
        let deck = "Startup\nV1 out 0 PWL(0 0 1n 0 1n 1)\nR1 out 0 1k\n.tran 250p 5n";
        let campaign = ForkWatchCampaign::from_spice(deck, 3e-9, &[])?;
        let probe = campaign.node("out")?;
        let rise = WatchSpec::MustCrossBy {
            probe,
            threshold: 0.5,
            rising: true,
            deadline: 1e-9,
        };
        let rail = WatchSpec::NoRailCollapse {
            probe,
            min_voltage: 0.5,
            after_t: 0.,
        };
        for (spec, mode) in [
            (&rise, Watch::OnDecision(&rise)),
            (&rail, Watch::OnFailure(&rail)),
        ] {
            let WatchRunOutcome::AbortedIndicator(reference) = standalone(&campaign, spec)? else {
                panic!("expected startup decision")
            };
            assert!(reference.abort_time < campaign.snapshot().time());
            let end = campaign
                .prefix
                .partition_point(|(t, _)| *t <= reference.abort_time);
            let report = campaign.run(&[Scenario::default(); 2], mode, 2)?;
            for run in report.scenarios() {
                assert_eq!(run.indicator(), Some(reference));
                assert_eq!(run.accepted_steps(), reference.accepted_steps);
                assert_eq!(run.suffix_steps, 0);
                assert_eq!(run.waveform_sha256, cold_hash(&campaign.prefix[..end]));
            }
            assert_eq!(report.total_steps(), u128::from(report.prefix_steps));
        }
        let invalid = Scenario {
            parameters: &[("unknown", 1.)],
            ..Scenario::default()
        };
        assert!(campaign
            .run(&[invalid], Watch::OnFailure(&rail), 1)
            .is_err());
        let report = campaign.run(&[Scenario::default()], Watch::OnFailure(&rise), 1)?;
        assert_eq!(
            report.full_trajectories()?[0].verdict,
            Some(IrreversiblyPassed)
        );

        let deck = "Dip\nV1 out 0 PWL(0 1 1n 0.45 1n 1)\nR1 out 0 1k\n.tran 100p 5n 0 100p";
        let campaign = ForkWatchCampaign::from_spice(deck, 3e-9, &[])?;
        let probe = campaign.node("out")?;
        let rail = |after_t| WatchSpec::NoRailCollapse {
            probe,
            min_voltage: 0.5,
            after_t,
        };
        // Aborted runs expose only the indicator. Defer the check to the
        // horizon for an independent copy of the complete standalone waveform.
        let WatchRunOutcome::Complete(full) = standalone(&campaign, &rail(campaign.stop))? else {
            panic!("unexpected early decision")
        };
        let samples: Vec<Sample> = full
            .waveform()
            .samples()
            .map(|(t, x)| (t, Arc::from(x)))
            .collect();
        assert_eq!(samples.iter().filter(|(t, _)| *t == 1e-9).count(), 2);
        // The ramp can fail before the jump. Starting at 1 ns forces failure
        // on the incoming limit while the hash must include the recovery.
        for after_t in [0., 1e-9] {
            let spec = rail(after_t);
            let WatchRunOutcome::AbortedIndicator(reference) = standalone(&campaign, &spec)? else {
                panic!("expected startup rail failure")
            };
            assert!((after_t..=1e-9).contains(&reference.abort_time));
            assert_eq!(reference.violated_clause, Some(0));
            let end = samples.partition_point(|(t, _)| *t <= reference.abort_time);
            let report = campaign.run(&[Scenario::default()], Watch::OnFailure(&spec), 1)?;
            let run = &report.scenarios()[0];
            assert_eq!(run.indicator(), Some(reference));
            assert_eq!(run.waveform_sha256, cold_hash(&samples[..end]));
        }
        Ok(())
    }

    #[test]
    fn bad_inputs_cannot_publish_partial_results_or_change_the_snapshot() -> Result<()> {
        let text = "RC\n.param r=1k\nV1 in 0 1\nR1 in out {r}\nC1 out 0 1p\n.tran 1n 4n";
        for time in [-1., f64::NAN, f64::INFINITY, 5e-9] {
            assert!(ForkWatchCampaign::from_spice(text, time, &[]).is_err());
        }
        assert!(ForkWatchCampaign::from_spice("No tran\nR1 p 0 1k", 0., &[]).is_err());
        assert!(ForkWatchCampaign::from_spice(text, 0., &["unknown"]).is_err());
        let campaign = ForkWatchCampaign::from_spice(text, 0., &["out"])?;
        let valid = Scenario::default();
        let run = |cases: &[Scenario<'_>]| campaign.run(cases, Watch::Disabled, 4);
        let before = run(&[valid])?;
        assert_eq!(before.prefix_steps, 0);
        assert!(campaign.run(&[valid], Watch::Disabled, 0).is_err());
        assert!(run(&[]).is_err());
        for parameters in [[("typo", 1.)], [("r", f64::NAN)], [("r", 0.)]] {
            assert!(run(&[
                valid,
                Scenario {
                    parameters: &parameters,
                    ..valid
                }
            ])
            .is_err());
        }
        for (conductance, release) in [
            (-1., None),
            (0., Some(0.)),
            (0., Some(f64::NAN)),
            (0., Some(1.)),
        ] {
            let stimulus = Stimulus::Norton {
                port: campaign.port("out")?,
                conductance,
                current: 0.,
                release,
            };
            assert!(run(&[Scenario { stimulus, ..valid }]).is_err());
        }
        let bad = WatchSpec::NoRailCollapse {
            probe: Node(999),
            min_voltage: 0.,
            after_t: 0.,
        };
        assert!(campaign.run(&[valid], Watch::OnFailure(&bad), 1).is_err());
        let after = run(&[valid])?;
        assert_eq!(before.canonical_state_hash, after.canonical_state_hash);
        assert_eq!(
            before.scenarios[0].waveform_sha256,
            after.scenarios[0].waveform_sha256
        );
        Ok(())
    }
}
