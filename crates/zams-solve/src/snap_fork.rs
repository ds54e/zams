//! Share an accepted transient prefix across independent continuations.
//!
//! The fork time is a solver stop. A cold comparison must land on the same
//! stop and apply the same external drive there, before the next proposal.
//! Only the suffix is recorded, so retaining a snapshot costs no prefix trace.

use crate::{
    api::AmsError,
    disk_io::{Decoder, Encoder},
    error,
    fingerprint::Digest,
    hash_state, BranchPool, Circuit, Config, Crossing, DenseStep, Method, NortonPortId, Result,
    SimSnapshot, Simulator, SsE2l, FNV_OFFSET,
};
use std::sync::Arc;

fn check_times(t_fork: f64, t_stop: f64) -> Result<()> {
    if !t_fork.is_finite() || t_fork < 0. {
        return Err(AmsError::InvalidTime(
            "fork time must be finite and nonnegative",
        ));
    }
    if !t_stop.is_finite() || t_stop < t_fork {
        return Err(AmsError::InvalidTime(
            "stop must be finite and at or after the fork",
        ));
    }
    Ok(())
}

/// The live mark owns the controller, device histories and CoW arrays.
/// A separate template keeps mutable solver storage out of the caller's run.
pub struct CanonicalSnapshot {
    template: Simulator,
    mark: Arc<SimSnapshot>,
    last_step: Option<(f64, Method)>,
    canonical_state_hash: u64,
    // Rebind native bypass and limiter state in each worker's private arena.
    adapter_image: Option<Vec<u8>>,
}

impl CanonicalSnapshot {
    /// Capture the current accepted endpoint. Pass the step that landed there,
    /// or None at initialization. A corner can discard the previous charge
    /// sample, so take the actual interval from the step. The caller can keep
    /// advancing the original simulator after capture.
    ///
    /// Requires checkpointable device laws. Private native instance memory
    /// that cannot be replayed exactly in an independent arena is rejected.
    pub fn capture(sim: &Simulator, last: Option<&DenseStep>) -> Result<Arc<Self>> {
        check_times(sim.time, sim.time)?;
        let last_step = match last {
            None if sim.time == 0. && sim.stats.accepted == 0 => None,
            Some(s)
                if s.end == sim.time
                    && s.start >= 0.
                    && s.start < s.end
                    && sim.stats.accepted != 0
                    && !sim
                        .previous_charge_sample()
                        .is_some_and(|p| p.time != s.start) =>
            {
                Some((s.end - s.start, s.method))
            }
            _ => {
                return Err(AmsError::InvalidTime(
                    "missing or mismatched accepted fork step",
                ))
            }
        };
        let q = sim.accepted_charge();
        let qdot = sim.accepted_qdot();
        if q.len() != sim.x.len()
            || qdot.len() != q.len()
            || !sim.x.iter().chain(q).chain(qdot).all(|x| x.is_finite())
        {
            return Err(error("fork requires a finite accepted transient state"));
        }
        // This is the same little-endian value stream as a bridge checkpoint.
        // It covers the static fingerprints, x/Q/Qdot, LTE stencil, controller,
        // held noise draws and banks, native limiters, delays and boundary memory.
        // Its compatibility checks reject models with non-exportable history.
        let image = sim.save_bridge_group()?;
        let mark = sim.snapshot()?;
        let template = replay(sim, &mark)?;
        // snapshot() can resample manually edited time, x or devices. Only
        // the actual accepted sample shares both of the solver's arrays.
        if !std::ptr::eq(q, template.accepted_charge())
            || !std::ptr::eq(qdot, template.accepted_qdot())
        {
            return Err(error("fork requires an accepted endpoint after edits"));
        }
        // Inline bypass requires rebinding, but the bridge image omits live state.
        let inline = sim.circuit.stateful() && sim.circuit.checkpoint_osdi_bypass();
        if inline && (sim.charge_ledger().is_some() || sim.adjoint_dc_bias().is_some()) {
            return Err(error(
                "cannot rebind inline OSDI bypass with a charge ledger or adjoint DC bias",
            ));
        }
        let bypass = inline || sim.circuit.has_adapter_bypass();
        let template = Self::rebind(template, &mark, bypass.then_some(image.as_slice()))?;
        verify_template_parity(sim, &template, &image)?;
        let canonical_state_hash = state_key(sim, &mark, &image);
        let adapter_image = bypass.then_some(image);
        Ok(Arc::new(Self {
            template,
            mark,
            last_step,
            canonical_state_hash,
            adapter_image,
        }))
    }

    pub fn time(&self) -> f64 {
        self.mark.time
    }

    pub fn x(&self) -> &[f64] {
        &self.mark.x
    }

    pub fn prefix_steps(&self) -> u64 {
        self.mark.stats.accepted
    }

    /// Realized duration in seconds and method (including startup or damping).
    pub fn last_step(&self) -> Option<(f64, Method)> {
        self.last_step
    }

    pub fn canonical_state_hash(&self) -> u64 {
        self.canonical_state_hash
    }

    /// Share the immutable history and allocate private Newton, LU and native
    /// storage. No DC solve, prefix integration or portable checkpoint size cap.
    pub fn fork(&self) -> Result<Simulator> {
        let sim = replay(&self.template, &self.mark)?;
        Self::rebind(sim, &self.mark, self.adapter_image.as_deref())
    }

    fn rebind(mut sim: Simulator, mark: &SimSnapshot, image: Option<&[u8]>) -> Result<Simulator> {
        if let Some(image) = image {
            let mut ramps = Encoder(Vec::new());
            for (drive, port) in mark.norton_drives.iter().zip(sim.circuit.norton_ports()) {
                if port.transition > 0. {
                    ramps.float(drive.start);
                    ramps.float(drive.from.0);
                    ramps.float(drive.from.1);
                }
            }
            let warnings = std::mem::take(&mut sim.uic_warnings);
            sim.restore_bridge_group(image, &mut Decoder(&ramps.0))?;
            sim.stats.clone_from(&mark.stats);
            sim.uic_warnings = warnings;
        }
        Ok(sim)
    }
}

fn verify_template_parity(sim: &Simulator, template: &Simulator, image: &[u8]) -> Result<()> {
    if template.save_bridge_group()? != image
        || template.charge_ledger() != sim.charge_ledger()
        || template.adjoint_dc_bias() != sim.adjoint_dc_bias()
    {
        return Err(error("fork template differs from accepted state"));
    }
    Ok(())
}

fn replay(template: &Simulator, mark: &SimSnapshot) -> Result<Simulator> {
    let mut sim = template.disk_replay(mark)?;
    sim.circuit
        .restore_tral_stats(template.circuit.disk_tral_stats());
    sim.uic_warnings.clone_from(&template.uic_warnings);
    Ok(sim)
}

// Add the in-process fields that are implicit in a disk restart or carried
// separately by the bridge. Use raw words, never addresses or elapsed timings.
fn state_key(sim: &Simulator, mark: &SimSnapshot, image: &[u8]) -> u64 {
    let mut key = Digest::new();
    key.bytes(b"zams.snap/1");
    key.bytes(image);
    let cfg = &sim.config;
    key.words(&[
        cfg.ordering_policy as u64,
        cfg.uic as u64,
        cfg.reduced_step_control as u64,
        cfg.step_ladder_policy as u64,
        cfg.observe_trajectory_hash as u64,
        cfg.keep_noise_clock as u64,
        cfg.noise_scale.to_bits(),
        cfg.noise_stop.map_or(u64::MAX, f64::to_bits),
        mark.ends_noise_cell() as u64,
        mark.stats.last_lte.to_bits(),
        mark.stats.rejection_reasons.lte,
        mark.stats.rejection_reasons.other,
    ]);
    if let Some(dc) = sim.adjoint_dc_bias() {
        key.bytes(b"startup DC");
        key.numbers(dc);
    }
    key.word(mark.norton_drives.len() as u64);
    for d in mark.norton_drives.iter() {
        key.numbers(&[d.start, d.end, d.from.0, d.from.1]);
    }
    if let Some(ledger) = sim.charge_ledger() {
        key.bytes(b"charge ledger");
        key.word(ledger.steps);
        key.word(ledger.rows.len() as u64);
        for row in &ledger.rows {
            key.nodes(&[row.node]);
            key.numbers(&[row.sum, row.comp, row.increment]);
        }
    }
    key.0
}

/// A change at the fork's right limit. A load R drawing I uses conductance
/// 1/R and current -I. A supply V through R uses 1/R and V/R.
#[derive(Clone, Copy, Debug)]
pub enum Scenario {
    Continue,
    Norton {
        port: NortonPortId,
        conductance: f64,
        current: f64,
        /// Absolute time to return to the pre-fork target, or None for a step.
        release: Option<f64>,
    },
}

#[derive(Debug)]
pub struct ScenarioRun {
    /// Right limit at the fork followed by one sample per accepted step.
    pub samples: Vec<(f64, Arc<[f64]>)>,
    pub crossings: Vec<Crossing>,
    pub suffix_steps: u64,
    /// Rejected proposals including the shared prefix.
    pub rejected: u64,
    /// FNV-1a over the times and all solution rows in samples.
    pub waveform_hash: u64,
    /// Solver digest including prefix and jumps, when observation was enabled.
    pub trajectory_hash: Option<u64>,
}

#[derive(Debug)]
pub struct CampaignReport {
    pub canonical_state_hash: u64,
    pub prefix_steps: u64,
    pub prefix_steps_saved: u128,
    pub total_suffix_steps: u128,
    /// Ratio of independent cold steps to actual steps. No work gives 1.
    pub step_speedup: f64,
    /// In input order, independent of how workers finished.
    pub scenarios: Vec<ScenarioRun>,
}

/// A reusable shared startup with a common end time in seconds.
#[derive(Clone)]
pub struct ForkCampaign {
    snapshot: Arc<CanonicalSnapshot>,
    t_stop: f64,
}

impl ForkCampaign {
    /// Solve the initial bias (or UIC projection) and accept the prefix once.
    pub fn startup(
        circuit: Circuit,
        config: Config,
        guards: Vec<SsE2l>,
        t_fork: f64,
        t_stop: f64,
    ) -> Result<Self> {
        check_times(t_fork, t_stop)?;
        let mut sim = Simulator::new(circuit, config, guards, true)?;
        let mut last = None;
        while sim.time < t_fork {
            if let Some(step) = last.take() {
                sim.recycle_step(step);
            }
            last = Some(sim.step(t_fork)?.0);
        }
        if sim.time != t_fork {
            return Err(AmsError::InvalidTime("startup missed the fork time"));
        }
        sim.finish_flight_record();
        Self::new(CanonicalSnapshot::capture(&sim, last.as_ref())?, t_stop)
    }

    pub fn new(snapshot: Arc<CanonicalSnapshot>, t_stop: f64) -> Result<Self> {
        check_times(snapshot.time(), t_stop)?;
        Ok(Self { snapshot, t_stop })
    }

    pub fn snapshot(&self) -> &Arc<CanonicalSnapshot> {
        &self.snapshot
    }

    /// Run one private simulator per scenario with at most `workers` concurrent
    /// solves. The simulator's inner numerical policy is identical on every lane.
    pub fn fork_and_run(&self, scenarios: &[Scenario], workers: usize) -> Result<CampaignReport> {
        if scenarios.is_empty() {
            return Err(error("fork campaign requires at least one scenario"));
        }
        let runs = BranchPool::map_sweep(
            scenarios.len(),
            workers,
            || Ok(()),
            |_, i| self.run(scenarios[i]),
        )?;
        let prefix_steps = self.snapshot.prefix_steps();
        let total_suffix_steps = runs
            .iter()
            .map(|r| u128::from(r.suffix_steps))
            .sum::<u128>();
        let prefix_steps_saved = u128::from(prefix_steps) * (runs.len() - 1) as u128;
        let actual = u128::from(prefix_steps) + total_suffix_steps;
        let step_speedup = if actual == 0 {
            1.
        } else {
            (actual + prefix_steps_saved) as f64 / actual as f64
        };
        Ok(CampaignReport {
            canonical_state_hash: self.snapshot.canonical_state_hash(),
            prefix_steps,
            prefix_steps_saved,
            total_suffix_steps,
            step_speedup,
            scenarios: runs,
        })
    }

    fn run(&self, scenario: Scenario) -> Result<ScenarioRun> {
        let mut sim = self.snapshot.fork()?;
        let mut crossings = Vec::new();
        let mut release = None;
        if let Scenario::Norton {
            port,
            conductance,
            current,
            release: end,
        } = scenario
        {
            let (g, i) = crate::circuit::canonical_norton_drive(conductance, current)?;
            if let Some(end) = end {
                if !end.is_finite() || end <= sim.time || end > self.t_stop {
                    return Err(AmsError::InvalidTime(
                        "pulse release must lie in (fork, stop]",
                    ));
                }
                let old = sim
                    .circuit
                    .norton_drives
                    .get(port.0)
                    .ok_or_else(|| error("unknown Norton port"))?
                    .target;
                release = Some((end, port, old));
            }
            crossings = sim.set_norton_drive(port, g, i)?;
        }

        let mut samples = Vec::new();
        let mut waveform_hash = FNV_OFFSET;
        loop {
            if let Some((end, port, (g, j))) = release {
                if sim.time == end {
                    crossings.extend(sim.set_norton_drive(port, g, j)?);
                    release = None;
                }
            }
            if sim.time == self.t_stop {
                sim.finish_transient()?;
            }
            waveform_hash = hash_state(waveform_hash, sim.time, &sim.x);
            samples.push((sim.time, sim.x.clone()));
            if sim.time == self.t_stop {
                break;
            }
            let limit = release.map_or(self.t_stop, |(t, ..)| t);
            let (step, events) = sim.step(limit)?;
            sim.recycle_step(step);
            crossings.extend(events);
        }
        Ok(ScenarioRun {
            samples,
            crossings,
            suffix_steps: sim.stats.accepted - self.snapshot.prefix_steps(),
            rejected: sim.stats.rejected,
            waveform_hash,
            trajectory_hash: sim.trajectory_digest(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, PulseWaveform, Source, GROUND};

    mod dc_cells {
        use crate as zams_solve;
        include!("../tests/support/dc_cells.rs");
    }

    const PERIOD: f64 = 1. / 67_108_864.;
    const FORK: f64 = 8. * PERIOD;
    const STOP: f64 = 10. * PERIOD;

    // A switching supply drives a diode peak detector with reservoir capacitance.
    // The branch interrupts the discharge, away from a source breakpoint.
    fn rectifier() -> Result<(Circuit, Config, NortonPortId)> {
        let mut b = CircuitBuilder::new();
        let supply = b.node("supply");
        let anode = b.node("anode");
        let out = b.node("out");
        b.voltage(
            supply,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 1.8,
                delay: PERIOD / 8.,
                rise: PERIOD / 16.,
                fall: PERIOD / 16.,
                width: PERIOD / 4.,
                period: PERIOD,
            }),
        );
        b.resistor(supply, anode, 100.);
        b.diode(anode, out, 1e-14, 0.026);
        b.capacitor(out, GROUND, 10e-12);
        b.resistor(out, GROUND, 2e3);
        let port = b.norton_port(out, None, 0.01, 0.)?;
        let config = Config {
            observe_trajectory_hash: true,
            initial_step: PERIOD / 2048.,
            max_step: PERIOD / 32.,
            ..Config::default()
        };
        Ok((b.build()?, config, port))
    }

    fn loads(port: NortonPortId) -> [Scenario; 8] {
        std::array::from_fn(|i| Scenario::Norton {
            port,
            conductance: (i + 1) as f64 * 5e-5,
            current: -(i as f64) * 1e-5,
            release: (i % 2 == 1).then_some(FORK + 0.75 * PERIOD),
        })
    }

    fn same_sample(sample: &(f64, Arc<[f64]>), time: f64, x: &[f64]) {
        assert_eq!(sample.0.to_bits(), time.to_bits());
        assert_eq!(sample.1.len(), x.len());
        for (row, (&a, &b)) in sample.1.iter().zip(x).enumerate() {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "t={time:e} row={row} {a:e} vs {b:e}"
            );
        }
    }

    fn same_trajectory(digest: Option<u64>, expected: Option<u64>) {
        assert!(digest.is_some());
        assert_eq!(digest, expected);
    }

    fn same_campaign(a: &CampaignReport, b: &CampaignReport) {
        assert_eq!(a.canonical_state_hash, b.canonical_state_hash);
        assert_eq!(a.prefix_steps, b.prefix_steps);
        assert_eq!(a.total_suffix_steps, b.total_suffix_steps);
        assert_eq!(a.prefix_steps_saved, b.prefix_steps_saved);
        assert_eq!(a.step_speedup.to_bits(), b.step_speedup.to_bits());
        assert_eq!(a.scenarios.len(), b.scenarios.len());
        for (a, b) in a.scenarios.iter().zip(&b.scenarios) {
            assert_eq!(a.waveform_hash, b.waveform_hash);
            same_trajectory(a.trajectory_hash, b.trajectory_hash);
            assert_eq!(a.rejected, b.rejected);
            assert_eq!(a.suffix_steps, b.suffix_steps);
            assert_eq!(a.samples.len(), b.samples.len());
            for (s, (t, x)) in a.samples.iter().zip(&b.samples) {
                same_sample(s, *t, x);
            }
        }
    }

    #[test]
    fn eight_loads_match_every_cold_endpoint_and_save_threefold_work() -> Result<()> {
        let (c, config, port) = rectifier()?;
        let mut root = Simulator::new(c, config, vec![], true)?;
        let mut prefix = vec![(root.time, root.x.clone())];
        let last = loop {
            let (step, _) = root.step(FORK)?;
            prefix.push((root.time, root.x.clone()));
            if root.time == FORK {
                break step;
            }
            root.recycle_step(step);
        };
        let snapshot = CanonicalSnapshot::capture(&root, Some(&last))?;
        assert_eq!(snapshot.last_step(), Some((FORK - last.start, last.method)));
        let campaign = ForkCampaign::new(snapshot, STOP)?;
        let report = campaign.fork_and_run(&loads(port), 4)?;
        assert_eq!(report.scenarios.len(), 8);
        assert!(report.scenarios.iter().any(|run| run.rejected > 0));
        assert_eq!(report.prefix_steps as usize, prefix.len() - 1);
        assert!(report.prefix_steps > 200);

        let mut cold_steps = 0u128;
        let mut distinct = std::collections::BTreeSet::new();
        for (i, run) in report.scenarios.iter().enumerate() {
            // Completely new assembly, DC solve and controller for each reference.
            // Neither the snapshot nor the campaign stepping loop is used here.
            let (c, config, port) = rectifier()?;
            let mut cold = Simulator::new(c, config, vec![], true)?;
            same_sample(&prefix[0], cold.time, &cold.x);
            for s in &prefix[1..] {
                let (step, _) = cold.step(FORK)?;
                same_sample(s, cold.time, &cold.x);
                cold.recycle_step(step);
            }
            assert_eq!(cold.time, FORK);
            assert_eq!(cold.stats.accepted, report.prefix_steps);
            cold.set_norton_drive(port, (i + 1) as f64 * 5e-5, -(i as f64) * 1e-5)?;
            same_sample(&run.samples[0], cold.time, &cold.x);
            let mut k = 1;
            let pulse = FORK + 0.75 * PERIOD;
            let stops: &[f64] = if i % 2 == 1 { &[pulse, STOP] } else { &[STOP] };
            for &stop in stops {
                while cold.time < stop {
                    let (step, _) = cold.step(stop)?;
                    if cold.time == pulse && stop == pulse {
                        cold.set_norton_drive(port, 0., 0.)?;
                    }
                    same_sample(&run.samples[k], cold.time, &cold.x);
                    k += 1;
                    cold.recycle_step(step);
                }
            }
            assert_eq!(k, run.samples.len());
            assert_eq!(cold.stats.accepted, report.prefix_steps + run.suffix_steps);
            assert_eq!(cold.stats.rejected, run.rejected);
            same_trajectory(cold.trajectory_digest(), run.trajectory_hash);
            assert!(distinct.insert(run.waveform_hash));
            cold_steps += u128::from(cold.stats.accepted);
        }
        let actual = u128::from(report.prefix_steps) + report.total_suffix_steps;
        assert_eq!(
            report.prefix_steps_saved,
            u128::from(report.prefix_steps) * 7
        );
        assert_eq!(cold_steps - actual, report.prefix_steps_saved);
        assert_eq!(report.step_speedup, cold_steps as f64 / actual as f64);
        println!("8 rectifier loads: prefix={}, suffix={}, cold={cold_steps}, forked={actual}, saved={}, speedup={:.4}x",
            report.prefix_steps, report.total_suffix_steps, report.prefix_steps_saved, report.step_speedup);
        assert!(cold_steps >= 3 * actual);
        Ok(())
    }

    #[test]
    fn shared_state_survives_private_writes_and_repeated_campaigns() -> Result<()> {
        let (c, config, port) = rectifier()?;
        let campaign = ForkCampaign::startup(c, config, vec![], FORK, STOP)?;
        let snapshot = campaign.snapshot();
        let before = snapshot.canonical_state_hash();
        let mut a = snapshot.fork()?;
        let b = snapshot.fork()?;
        assert!(Arc::ptr_eq(&a.x, &b.x));
        assert!(std::ptr::eq(a.accepted_charge(), b.accepted_charge()));
        assert!(std::ptr::eq(a.accepted_qdot(), b.accepted_qdot()));
        assert!(!Arc::ptr_eq(&a.circuit.topology, &b.circuit.topology));
        a.set_norton_drive(port, 0.005, -1e-4)?;
        a.advance(STOP)?;
        assert_eq!(b.time, FORK);
        assert!(Arc::ptr_eq(&b.x, &snapshot.mark.x));
        assert!(!Arc::ptr_eq(&a.x, &b.x));

        let first = campaign.fork_and_run(&loads(port), 4)?;
        let second = campaign.fork_and_run(&loads(port), 4)?;
        same_campaign(&first, &second);
        assert_eq!(snapshot.canonical_state_hash(), before);
        // Re-encode an independent restoration to check the actual shared
        // arrays and controller, even if the cached digest never changed.
        let restored = snapshot.fork()?;
        assert_eq!(
            state_key(
                &restored,
                restored.snapshot()?.as_ref(),
                &restored.save_bridge_group()?
            ),
            before
        );
        Ok(())
    }

    #[test]
    fn template_parity_rejects_a_missing_ledger() -> Result<()> {
        let mut sim = Simulator::new(dc_cells::bandgap(0)?, Config::default(), vec![], true)?;
        let snapshot = CanonicalSnapshot::capture(&sim, None)?;
        sim.enable_charge_ledger();
        let image = sim.save_bridge_group()?;
        assert_eq!(snapshot.template.save_bridge_group()?, image);
        let err = verify_template_parity(&sim, &snapshot.template, &image).unwrap_err();
        assert_eq!(err, error("fork template differs from accepted state"));
        Ok(())
    }

    #[test]
    fn capture_keeps_a_live_prefix_and_rejects_unaccepted_edits() -> Result<()> {
        let (c, config, _) = rectifier()?;
        let mut live = Simulator::new(c, config, vec![], true)?;
        live.enable_charge_ledger();
        let step = live.step(STOP)?.0;
        let snapshot = CanonicalSnapshot::capture(&live, Some(&step))?;
        let mut metadata = step.clone();
        metadata.method = Method::Gear2;
        let other = CanonicalSnapshot::capture(&live, Some(&metadata))?;
        assert_ne!(snapshot.last_step(), other.last_step());
        assert_eq!(snapshot.canonical_state_hash, other.canonical_state_hash);
        assert!(std::ptr::eq(snapshot.x(), live.x.as_ref()));
        live.advance(PERIOD)?;
        let mut branch = snapshot.fork()?;
        assert_eq!(branch.time, step.end);
        assert_eq!(branch.charge_ledger().unwrap().steps, 1);
        branch.advance(PERIOD)?;
        same_trajectory(branch.trajectory_digest(), live.trajectory_digest());
        assert_eq!(branch.charge_ledger(), live.charge_ledger());
        assert!(CanonicalSnapshot::capture(&live, Some(&step)).is_err());
        let next = live.step(STOP)?.0;
        Arc::make_mut(&mut live.x)[0] += 0.1;
        assert!(CanonicalSnapshot::capture(&live, Some(&next)).is_err());
        Ok(())
    }

    #[test]
    fn d1_independent_startups_and_index_order_match_at_1_4_8_workers() -> Result<()> {
        let run = |workers| {
            let (c, config, port) = rectifier()?;
            ForkCampaign::startup(c, config, vec![], FORK, STOP)?
                .fork_and_run(&loads(port), workers)
        };
        let serial = run(1)?;
        for workers in [4, 8] {
            same_campaign(&serial, &run(workers)?);
        }
        Ok(())
    }

    // A drive discontinuity cuts history. Also exercise uninterrupted steps
    // where losing Qdot, the Gear stencil or the outgoing draw changes the mesh.
    fn uninterrupted(c: Circuit, mut config: Config, at: f64) -> Result<ForkCampaign> {
        config.observe_trajectory_hash = true;
        let mut cold = Simulator::new(c.clone(), config.clone(), vec![], true)?;
        cold.advance(at)?;
        let campaign = ForkCampaign::startup(c, config, vec![], at, STOP)?;
        let mut worker = campaign.snapshot().fork()?;
        assert_eq!(cold.save_bridge_group()?, worker.save_bridge_group()?);
        while cold.time < STOP {
            let a = cold.step(STOP)?.0;
            let b = worker.step(STOP)?.0;
            assert_eq!(a.method, b.method);
            assert_eq!(a.end.to_bits(), b.end.to_bits());
            assert!(crate::sparse_lu::same_stamp(&a.stage, &b.stage));
            assert!(crate::sparse_lu::same_stamp(&cold.x, &worker.x));
            assert_eq!(
                cold.stats.last_lte.to_bits(),
                worker.stats.last_lte.to_bits()
            );
            same_trajectory(cold.trajectory_digest(), worker.trajectory_digest());
            cold.recycle_step(a);
            worker.recycle_step(b);
        }
        assert_eq!(cold.stats.accepted, worker.stats.accepted);
        assert_eq!(cold.stats.rejected, worker.stats.rejected);
        Ok(campaign)
    }

    #[test]
    fn adaptive_charge_history_and_clocked_noise_survive_without_a_jump() -> Result<()> {
        let c = parse_netlist("V1 in 0 SIN(0 1 1meg)\nR1 in p 1k\nC1 p 0 10p")?;
        for method in [Method::Gear2, Method::SpiceTrap, Method::TrBdf2] {
            let config = Config {
                method,
                initial_step: 1e-10,
                max_step: 2e-8,
                rtol: 1e-5,
                ..Config::default()
            };
            let campaign = uninterrupted(c.clone(), config, FORK)?;
            if method != Method::TrBdf2 {
                assert!(campaign
                    .snapshot()
                    .template
                    .previous_charge_sample()
                    .is_some());
            }
        }
        let config = Config {
            white_noise_seed: Some(173),
            noise_fmax: Some(0.5 / PERIOD),
            ..Config::default()
        };
        for at in [FORK - PERIOD / 2., FORK] {
            let campaign = uninterrupted(c.clone(), config.clone(), at)?;
            assert_eq!(campaign.snapshot().mark.ends_noise_cell(), at == FORK);
        }
        Ok(())
    }

    #[test]
    fn opaque_native_bank_rejects_capture() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pins = [b.node("p"), GROUND];
        b.add_osdi_instance("limiter", &[], &[], &[], &pins, 27.)?;
        // The second library does not declare its instance storage stateless.
        let library = CircuitBuilder::with_mock_resistor()?;
        let mut opaque = library.prepare_osdi_model("resistor", &[], &[], None, &pins)?;
        b.add_osdi_instance_at(&mut opaque, vec![], vec![], &pins, 27., None)?;
        let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        assert!(sim.circuit.stateful());
        assert!(matches!(CanonicalSnapshot::capture(&sim, None),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("arena-local state snapshot")));
        Ok(())
    }

    #[test]
    fn norton_mid_ramp_replays_every_cold_step() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(true);
        let pin = b.node("pin");
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        let port = b.norton_port_with_ramp(pin, None, 0.01, 0., 2. * PERIOD)?;
        let mut c = b.build()?;
        let ramp = crate::NortonRamp::new(FORK - PERIOD, 2. * PERIOD, (0.1, 1e-4), (0.2, 5e-4))?;
        Arc::make_mut(&mut c.norton_drives)[port.0] = ramp;
        let campaign = uninterrupted(c, Config::default(), FORK)?;
        let snapshot = campaign.snapshot();
        assert!(snapshot.adapter_image.is_some());
        assert!(ramp.start < snapshot.time() && snapshot.time() < ramp.end);
        assert_eq!(snapshot.fork()?.circuit.norton_drives[port.0], ramp);
        Ok(())
    }

    #[test]
    fn osdi_limiter_is_rebound_to_private_workers() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(true);
        let pin = b.node("pin");
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.), (STOP, 0.001)]));
        let initial = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        assert!(initial.adjoint_dc_bias().is_some());
        assert!(matches!(CanonicalSnapshot::capture(&initial, None),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("inline OSDI bypass")));
        let campaign = uninterrupted(initial.circuit, Config::default(), FORK)?;
        let snapshot = campaign.snapshot();
        assert!(snapshot.adapter_image.is_some());
        let mut a = campaign.snapshot().fork()?;
        let b = campaign.snapshot().fork()?;
        let state = |sim: &Simulator| sim.accepted_osdi_states(0).unwrap()[0].to_bits();
        let accepted = state(&b);
        assert_eq!(accepted, b.voltage(pin).to_bits());
        assert_eq!(state(&a), accepted);
        a.enable_charge_ledger();
        let step = a.step(STOP)?.0;
        assert!(a.adjoint_dc_bias().is_none());
        assert!(matches!(CanonicalSnapshot::capture(&a, Some(&step)),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("inline OSDI bypass")));
        a.advance(STOP)?;
        assert_ne!(state(&a), accepted);
        assert_eq!(state(&b), accepted);
        assert_eq!(state(&campaign.snapshot().fork()?), accepted);

        // The one-state mock exercises inline bypass. Only Berkeley has adapter lanes.
        let path = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
        if path.is_file() {
            let mut deck = crate::parse_spice_str(
                "adapter cell\n.model sg13g2_lv_nmos_psp bsim4_ecl type=1\n.model sg13g2_lv_pmos_psp bsim4_ecl type=-1",
                None,
            )?;
            deck.libraries.push(path);
            let mut circuit = dc_cells::transistor_cell(1, 24, Some(&deck))?;
            circuit.set_adapter_mode(crate::api::AdapterMode::Mx)?;
            let campaign = uninterrupted(circuit, Config::default(), FORK)?;
            let snapshot = campaign.snapshot();
            let sim = &snapshot.fork()?.circuit;
            assert!(sim.has_adapter_bypass());
            assert!(snapshot.adapter_image.is_some());
        }
        Ok(())
    }

    #[test]
    fn hash_distinguishes_pending_drives_with_identical_initial_solution() -> Result<()> {
        use crate::{api::Coupling, Logic, SsL2e};
        let build = |target| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let vdd = b.node("vdd");
            let out = b.node("out");
            b.voltage(vdd, GROUND, Source::Dc(1.));
            b.resistor(out, GROUND, 1e3);
            b.capacitor(out, GROUND, 10e-12);
            let mut d = SsL2e::new(vdd, out, GROUND, 100., Coupling::Pin4);
            d.transition = FORK + PERIOD / 2.;
            d.drive(0., target, 6, 6);
            b.l2e(d);
            b.build()
        };
        let initial =
            |target| ForkCampaign::startup(build(target)?, Config::default(), vec![], 0., STOP);
        let high = initial(Logic::High)?;
        let low = initial(Logic::Low)?;
        let a = high.snapshot();
        let b = low.snapshot();
        assert!(crate::sparse_lu::same_stamp(a.x(), b.x()));
        assert!(a.template.trajectory_digest().is_some());
        assert_eq!(a.mark.trajectory_hash, b.mark.trajectory_hash);
        assert_ne!(a.canonical_state_hash(), b.canonical_state_hash());
        let ramp = uninterrupted(build(Logic::High)?, Config::default(), FORK)?;
        let report = ramp.fork_and_run(&[Scenario::Continue], 1)?;
        assert!(report.scenarios[0]
            .samples
            .iter()
            .any(|(t, _)| *t == FORK + PERIOD / 2.));
        Ok(())
    }

    #[test]
    fn invalid_time_or_unsettled_startup_never_yields_a_snapshot() -> Result<()> {
        let startup = |at, end| {
            let (c, config, _) = rectifier()?;
            ForkCampaign::startup(c, config, vec![], at, end)
        };
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.] {
            assert!(matches!(startup(bad, STOP), Err(AmsError::InvalidTime(_))));
            assert!(matches!(startup(FORK, bad), Err(AmsError::InvalidTime(_))));
        }
        assert!(matches!(startup(STOP, FORK), Err(AmsError::InvalidTime(_))));
        let invalid = parse_netlist("V1 p 0 1\nV2 p 0 2")?;
        assert!(ForkCampaign::startup(invalid, Config::default(), vec![], 0., STOP).is_err());
        let at_zero = startup(0., 0.)?;
        assert!(at_zero.fork_and_run(&[Scenario::Continue], 0).is_err());
        assert!(at_zero.fork_and_run(&[], 1).is_err());
        let no_steps = at_zero.fork_and_run(&[Scenario::Continue; 2], 2)?;
        assert_eq!(
            (no_steps.prefix_steps_saved, no_steps.total_suffix_steps),
            (0, 0)
        );
        assert_eq!(no_steps.step_speedup, 1.);
        let (c, config, port) = rectifier()?;
        let campaign = ForkCampaign::startup(c, config, vec![], 0., STOP)?;
        let invalid = |conductance, current| {
            let drive = Scenario::Norton {
                port,
                conductance,
                current,
                release: None,
            };
            assert!(matches!(campaign.fork_and_run(&[drive], 1),
                Err(AmsError::ProtocolViolation(msg)) if msg == "Norton drive requires finite g >= 0 and finite j"));
        };
        invalid(-1., 0.);
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            invalid(bad, 0.);
            invalid(0., bad);
        }
        for end in [0., f64::NAN, f64::from_bits(STOP.to_bits() + 1)] {
            let pulse = Scenario::Norton {
                port,
                conductance: 0.,
                current: 1e-4,
                release: Some(end),
            };
            assert!(matches!(
                campaign.fork_and_run(&[pulse], 1),
                Err(AmsError::InvalidTime(_))
            ));
        }
        Ok(())
    }
}
