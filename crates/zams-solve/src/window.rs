//! Speculative clock periods with ordered, fail-closed restart verification.
//!
//! The first period starts on the live simulator. Every later period has a
//! one-period overlap, run twice from a common guess at the true absolute
//! source times. One copy carries a signed perturbation, the other supplies
//! the candidate active solution. When a restart drops the numerical
//! tangent or reduced factors, the entire active interval must also agree
//! bit for bit with a cold restart. Only active samples are published.
//!
//! A finite directional probe cannot prove contraction of an arbitrary
//! nonlinear map (a slow mode can be orthogonal to the probe). Therefore the
//! probe has both local and cumulative error budgets, and the nominal active
//! restart must equal the accepted predecessor bit for bit. Even a small
//! nominal mismatch could otherwise be amplified by a subsequent latch.
//! The certificate applies only to this particular continuation.

use crate::{
    error, hash_state, linear::parallel_indexed_jobs, sparse_lu::same_stamp, Crossing, JumpSeed,
    Node, PortableCheckpoint, Result, SimSnapshot, Simulator, Stats, GROUND,
};
use std::sync::Arc;

/// One active period per window, starting at the simulator's accepted time.
#[derive(Clone, Copy, Debug)]
pub struct WindowConfig {
    /// Clock period in seconds.
    pub period: f64,
    pub periods: usize,
    /// Maximum concurrent windows. Each inner solver is single-threaded.
    pub workers: usize,
    /// Peak perturbation in volts. A perturbation lost to rounding or
    /// algebraic projection cannot certify a window.
    pub dither_v: f64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Seam {
    /// The initial period has no speculative predecessor.
    Initial,
    Certified,
    Sequential(Rejection),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Rejection {
    /// The worker cannot represent all continuation state.
    Unsupported,
    /// A speculative solve, checkpoint or restore failed.
    Speculation,
    /// A storage perturbation was absent or unresolved after projection.
    Excitation,
    /// Discrete memory, history or controller differs.
    History,
    /// The probe failed to contract or exceeded a local tolerance on this row.
    Mismatch(usize),
    /// The sum of absolute probe discrepancies would exceed a row budget.
    Drift(usize),
    /// The nominal continuation differs, even though the probe was small.
    Nominal,
}

/// Right limits on the active accepted mesh. An edge belongs to the period
/// ending there. A repeated warm-up never contributes samples or crossings.
#[derive(Debug)]
pub struct ClockWindow {
    pub seam: Seam,
    pub start: f64,
    pub end: f64,
    pub samples: Vec<(f64, Arc<[f64]>)>,
    pub crossings: Vec<Crossing>,
}

fn same_crossing(a: &Crossing, b: &Crossing) -> bool {
    a.time.to_bits() == b.time.to_bits()
        && a.part == b.part
        && a.slot == b.slot
        && a.driver == b.driver
        && a.value == b.value
}

fn active(sim: &mut Simulator, end: f64, seam: Seam) -> Result<ClockWindow> {
    let mut window = ClockWindow {
        seam,
        start: sim.time,
        end,
        samples: Vec::new(),
        crossings: Vec::new(),
    };
    while sim.time < end {
        let (step, events) = sim.step(end)?;
        sim.recycle_step(step);
        window.samples.push((sim.time, sim.x.clone()));
        window.crossings.extend(events);
    }
    if sim.time != end || window.samples.is_empty() {
        return Err(error("clock window missed its endpoint"));
    }
    Ok(window)
}

struct Tolerances {
    relative: f64,
    // Voltage/current, charge/flux and rate have different physical units.
    absolute: Vec<[f64; 3]>,
    storage: Vec<usize>,
}

impl Tolerances {
    fn new(sim: &Simulator) -> Option<Self> {
        let c = &sim.circuit;
        let [reltol, abstol, vntol] = c.newton_tolerances();
        let prescribed = c.prescribed_stresses();
        let mut storage = Vec::new();
        let mut absolute = Vec::with_capacity(sim.x.len());
        for i in 0..sim.x.len() {
            let current = c.source_branch(i) || c.is_osdi_flow_unknown(i);
            let floor = if current {
                abstol
            } else {
                vntol.min(sim.config.atol)
            };
            absolute.push([floor, c.absolute_charge_tolerance(i), c.flow_atol(i)]);
            if !c.differential(i) {
                continue;
            }
            // A voltage kick cannot certify a stored branch current or temperature.
            if current || c.thermal_charge_atol(i) != 0. {
                return None;
            }
            if !prescribed(Node(i), GROUND) && !c.is_prescribed_voltage(Node(i), GROUND) {
                storage.push(i);
            }
        }
        Some(Self {
            relative: reltol.min(sim.config.rtol),
            absolute,
            storage,
        })
    }

    fn scale(&self, row: usize, field: usize, reference: f64) -> f64 {
        self.relative * reference.abs() + self.absolute[row][field]
    }
}

// One independent budget per row and physical quantity. Never cancel signs,
// average across rows or grow the budget when the reference gets larger.
#[derive(Clone, Copy, Debug)]
struct Budget {
    spent: f64,
    limit: f64,
}

impl Budget {
    const EMPTY: Self = Self {
        spent: 0.,
        limit: f64::INFINITY,
    };

    fn charge(
        &mut self,
        row: usize,
        difference: f64,
        scale: f64,
    ) -> std::result::Result<(), Rejection> {
        let delta = difference.abs();
        if !delta.is_finite() || !scale.is_finite() || scale < 0. || delta > 0.1 * scale {
            return Err(Rejection::Mismatch(row));
        }
        self.limit = self.limit.min(scale);
        if delta != 0. {
            // Round outward so repeated sub-ulp additions cannot disappear.
            self.spent = (self.spent + delta).next_up();
        }
        if self.spent > self.limit {
            return Err(Rejection::Drift(row));
        }
        Ok(())
    }
}

type Ledger = Vec<[Budget; 3]>;

fn verify(
    accepted: &PortableCheckpoint,
    nominal: &PortableCheckpoint,
    probe: &PortableCheckpoint,
    tolerances: &Tolerances,
    spent: &[[Budget; 3]],
) -> std::result::Result<Ledger, Rejection> {
    if !accepted.same_window_history(nominal) || !accepted.same_window_history(probe) {
        return Err(Rejection::History);
    }
    // Stage the whole debit. Neither a later row failure nor a failed
    // limiter replay may spend any of the successor's budget.
    let mut next = spent.to_vec();
    let reference = accepted.window_state();
    let trial = probe.window_state();
    let candidate = nominal.window_state();
    for field in 0..3 {
        if reference[field].len() != next.len() || trial[field].len() != next.len() {
            return Err(Rejection::History);
        }
        for (i, row) in next.iter_mut().enumerate() {
            let x = reference[field][i];
            row[field].charge(i, trial[field][i] - x, tolerances.scale(i, field, x))?;
        }
        if !same_stamp(reference[field], candidate[field]) {
            return Err(Rejection::Nominal);
        }
    }
    Ok(next)
}

struct Candidate {
    nominal: PortableCheckpoint,
    probe: PortableCheckpoint,
    end: PortableCheckpoint,
    window: ClockWindow,
    predicted_steps: u64,
}

// Reversibility comes from immutable, independent replays of the root.
// Subtracting a floating-point dither would not restore all the original bits.
fn perturb(sim: &mut Simulator, rows: &[usize], index: usize, dither_v: f64) -> Result<()> {
    let mut x = sim.x.to_vec();
    let pair = crate::noise::mix(((index - 1) / 2) as u64);
    for &i in rows {
        // Alternating polarities in pairs. Vary the direction between pairs
        // to excite differential modes on like-signed nodes as well.
        let key = pair ^ i as u64;
        let fraction = (crate::noise::mix(key) >> 11) as f64 / (1_u64 << 53) as f64;
        let delta = (0.75 + 0.25 * fraction) * dither_v;
        x[i] += if (index ^ i) & 1 == 0 { delta } else { -delta };
    }
    let seed = JumpSeed {
        q_minus: sim.circuit.charges_at(sim.time, &x)?.into(),
        x_minus: x.into(),
    };
    sim.jump_from(&seed)?;
    Ok(())
}

struct Plan<'a> {
    config: WindowConfig,
    root: &'a SimSnapshot,
    edges: &'a [f64],
    first_steps: u64,
    tolerances: &'a Tolerances,
}

impl Plan<'_> {
    fn speculate(
        &self,
        template: &Simulator,
        i: usize,
    ) -> std::result::Result<Candidate, Rejection> {
        let failed = |_| Rejection::Speculation;
        let warm = self.edges[i - 1];
        let start = self.edges[i];
        let mut nominal = template.disk_replay(self.root).map_err(failed)?;
        let mut probe = template.disk_replay(self.root).map_err(failed)?;
        if warm != nominal.time {
            nominal.time = warm;
            // Recompute Q at this absolute time and solve algebraic constraints.
            nominal.jump().map_err(failed)?;
        }
        probe.time = warm;
        perturb(
            &mut probe,
            &self.tolerances.storage,
            i,
            self.config.dither_v,
        )
        .map_err(failed)?;
        let mut perturbations = Vec::with_capacity(self.tolerances.storage.len());
        for &row in &self.tolerances.storage {
            let dx = (nominal.x[row] - probe.x[row]).abs();
            let scale = self.tolerances.scale(row, 0, nominal.x[row]);
            if !dx.is_finite()
                || dx < 0.5 * self.config.dither_v
                || dx <= 0.2 * scale
                || nominal.accepted_charge()[row] == probe.accepted_charge()[row]
            {
                return Err(Rejection::Excitation);
            }
            perturbations.push(dx);
        }
        probe.advance(start).map_err(failed)?;
        nominal.advance(start).map_err(failed)?;
        // Test the actual contraction too. A large change of common-mode
        // voltage can otherwise inflate the relative tolerance at the seam.
        for (&row, dx) in self.tolerances.storage.iter().zip(perturbations) {
            if (probe.x[row] - nominal.x[row]).abs() > 0.1 * dx {
                return Err(Rejection::Mismatch(row));
            }
        }
        let probe = probe.window_checkpoint().map_err(failed)?;
        // Fixed-grid endpoint snapping uses the global accepted count. Guess
        // from the first period, then check against the actual prefix at commit.
        let predicted_steps = self
            .first_steps
            .checked_mul(i as u64)
            .and_then(|n| n.checked_add(self.root.stats.accepted))
            .ok_or(Rejection::Speculation)?;
        nominal.stats = Stats {
            accepted: predicted_steps,
            min_accepted: f64::INFINITY,
            ..Stats::default()
        };
        // Rebuild the digest in accepted order at commit, excluding both warm-ups.
        nominal.trajectory_hash = 0;
        let seam = nominal.window_checkpoint().map_err(failed)?;
        let window = active(&mut nominal, self.edges[i + 1], Seam::Certified).map_err(failed)?;
        let end = nominal.window_checkpoint().map_err(failed)?;
        let candidate = Candidate {
            nominal: seam,
            probe,
            end,
            window,
            predicted_steps,
        };
        if nominal.needs_window_replay() {
            candidate.verify_restart(&mut nominal)?;
        }
        Ok(candidate)
    }
}

impl Candidate {
    // Even identical seam values can hide a different LU or chord depth.
    // Rewind only the private worker and stream the cold solve against its
    // uninterrupted trajectory. A difference may first appear many steps in.
    fn verify_restart(&self, worker: &mut Simulator) -> std::result::Result<(), Rejection> {
        let failed = |_| Rejection::Speculation;
        worker.install_window(&self.nominal).map_err(failed)?;
        let mut crossings = self.window.crossings.iter();
        for (time, x) in &self.window.samples {
            let (step, events) = worker.step(self.window.end).map_err(failed)?;
            worker.recycle_step(step);
            if worker.time.to_bits() != time.to_bits()
                || !same_stamp(&worker.x, x)
                || events
                    .iter()
                    .any(|e| !crossings.next().is_some_and(|c| same_crossing(c, e)))
            {
                return Err(Rejection::Nominal);
            }
        }
        let end = worker.window_checkpoint().map_err(failed)?;
        if crossings.next().is_some()
            || !self.end.same_window_history(&end)
            || !same_stamp(worker.accepted_charge(), self.end.window_state()[1])
            || !same_stamp(worker.accepted_qdot(), self.end.window_state()[2])
        {
            return Err(Rejection::Nominal);
        }
        Ok(())
    }

    fn commit(
        self,
        sim: &mut Simulator,
        tolerances: &Tolerances,
        spent: &mut Ledger,
        restart: &mut Option<PortableCheckpoint>,
    ) -> std::result::Result<ClockWindow, Rejection> {
        if !sim.config.adaptive && sim.stats.accepted != self.predicted_steps {
            return Err(Rejection::History);
        }
        let prefix = sim
            .window_checkpoint()
            .map_err(|_| Rejection::Unsupported)?;
        let debit = verify(&prefix, &self.nominal, &self.probe, tolerances, spent)?;
        let prior = sim.stats.clone();
        let mut hash = sim.trajectory_hash;
        sim.install_window(&self.end)
            .map_err(|_| Rejection::Speculation)?;
        *restart = sim.needs_window_replay().then_some(prefix);
        *spent = debit;
        let stats = &mut sim.stats;
        stats.accepted = prior.accepted + self.window.samples.len() as u64;
        stats.rejected += prior.rejected;
        stats.lte_rejected += prior.lte_rejected;
        stats.damping_steps += prior.damping_steps;
        stats.min_accepted = stats.min_accepted.min(prior.min_accepted);
        stats.max_c_igid_squared = stats.max_c_igid_squared.max(prior.max_c_igid_squared);
        let counts = &mut stats.rejection_reasons;
        counts.newton += prior.rejection_reasons.newton;
        counts.lte += prior.rejection_reasons.lte;
        counts.bound_step += prior.rejection_reasons.bound_step;
        counts.ringing += prior.rejection_reasons.ringing;
        counts.other += prior.rejection_reasons.other;
        if sim.config.observe_trajectory_hash {
            for (time, x) in &self.window.samples {
                if hash == 0 {
                    break;
                }
                hash = hash_state(hash, *time, x);
            }
            sim.trajectory_hash = hash;
        }
        Ok(self.window)
    }
}

// While installing consecutive certificates, only the accepted values are
// needed. Before a live step (including after returning to the caller), the
// last installed endpoint also needs its own numerical factors. Rebuild them
// from the already verified cold start of that one interval. Restoring its
// prefix first keeps the counts and trajectory digest single-counted.
fn resume_live(sim: &mut Simulator, restart: &mut Option<PortableCheckpoint>) -> Result<()> {
    if let Some(start) = restart.take() {
        let end = sim.time;
        sim.install_window(&start)?;
        sim.advance(end)?;
    }
    Ok(())
}

// The pool is non-reentrant. Fork a single-threaded template before dispatch
// so even native setup on the calling lane never enters the same pool twice.
// The Schur thread count is part of the arithmetic fingerprint.
fn prepare(sim: &Simulator) -> Option<(Simulator, Arc<SimSnapshot>, Tolerances)> {
    if sim.config.backend != sim.config.backend.limited_workers(1) {
        return None;
    }
    let root = sim.window_root().ok()?;
    let tolerances = Tolerances::new(sim)?;
    let mut template = sim.disk_replay(&root).ok()?;
    template.config.osdi_workers = 1;
    template.circuit.set_osdi_workers(1);
    Some((template, root, tolerances))
}

/// Advance an accepted simulator through consecutive clock stops. The reference
/// is sequential stepping to the same absolute stops. Built-in source schedules
/// and events run on each worker. Each active step retains its accepted MNA vector.
///
/// A certified restart begins with cold numerical tangents and reduced
/// factors. Rejected trials leave the live solver warm. History that cannot
/// be replayed and compared in full (including delay, noise, TRAL and
/// accumulated probes) stays on the live simulator.
/// Invalid input or a failure on the live trajectory returns an error.
pub fn run_clock_windows(sim: &mut Simulator, config: WindowConfig) -> Result<Vec<ClockWindow>> {
    if config.periods == 0
        || config.workers == 0
        || ![
            config.period,
            config.dither_v,
            sim.config.rtol,
            sim.config.atol,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.)
        || !sim.time.is_finite()
        || sim.time < 0.
        || sim.x.len() != sim.accepted_charge().len()
        || !sim.x.iter().all(|v| v.is_finite())
    {
        return Err(error("invalid clock window configuration"));
    }
    let mut edges = vec![sim.time];
    let mut windows = Vec::new();
    windows
        .try_reserve_exact(config.periods)
        .map_err(|_| error("too many clock windows"))?;
    for i in 1..=config.periods {
        let end = (i as f64).mul_add(config.period, sim.time);
        if !end.is_finite() || end <= edges[i - 1] {
            return Err(error("unrepresentable clock window endpoint"));
        }
        edges.push(end);
    }

    let setup = if config.periods > 1 {
        prepare(sim)
    } else {
        None
    };
    windows.push(active(sim, edges[1], Seam::Initial)?);
    let Some((template, root, tolerances)) = setup else {
        for &end in &edges[2..] {
            windows.push(active(sim, end, Seam::Sequential(Rejection::Unsupported))?);
        }
        return Ok(windows);
    };

    let plan = Plan {
        config,
        root: &root,
        edges: &edges,
        first_steps: windows[0].samples.len() as u64,
        tolerances: &tolerances,
    };
    let mut slots: Vec<_> = (1..config.periods)
        .map(|_| Err(Rejection::Excitation))
        .collect();
    if !tolerances.storage.is_empty() {
        parallel_indexed_jobs(slots.iter_mut(), config.workers, |index, slot| {
            *slot = plan.speculate(&template, index + 1);
            Ok(())
        })?;
    }

    let mut spent = vec![[Budget::EMPTY; 3]; sim.x.len()];
    let mut restart = None;
    for (slot, &end) in slots.into_iter().zip(&edges[2..]) {
        // Never compare two speculative neighbors. A replay replaces the
        // predecessor for every subsequent decision, including after a run
        // of consecutive failures.
        let window = match slot
            .and_then(|candidate| candidate.commit(sim, &tolerances, &mut spent, &mut restart))
        {
            Ok(window) => window,
            Err(reason) => {
                resume_live(sim, &mut restart)?;
                active(sim, end, Seam::Sequential(reason))?
            }
        };
        windows.push(window);
    }
    resume_live(sim, &mut restart)?;
    Ok(windows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        api::{AmsDriverHandle, AmsSignalId},
        linear::Backend,
        Circuit, CircuitBuilder, Config, ErrPreset, Method, Mos1, MosType, PulseWaveform,
        ReducedPreset, Source, SsE2l, Switch, Threshold,
    };
    use std::time::Instant;

    // Binary clock and step sizes let a single unconstrained reference run
    // land on every clock without a strobe or interpolation tolerance.
    const PERIOD: f64 = 1. / (1 << 24) as f64;

    fn plan(periods: usize, workers: usize) -> WindowConfig {
        WindowConfig {
            period: PERIOD,
            periods,
            workers,
            dither_v: 0.002,
        }
    }

    fn fixed(steps: usize) -> Config {
        let h = PERIOD / steps as f64;
        Config {
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Config::default()
        }
    }

    fn inverter_circuit(split_gate: bool) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let [vdd, clk, gate, out] = ["dd", "clk", "gate", "out"].map(|s| b.node(s));
        let wire = split_gate.then(|| b.node("wire"));
        b.voltage(vdd, GROUND, Source::Dc(1.2));
        b.voltage(
            clk,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.1,
                hi: 1.1,
                delay: PERIOD / 16.,
                rise: PERIOD / 16.,
                width: 3. * PERIOD / 8.,
                fall: PERIOD / 16.,
                period: PERIOD,
            }),
        );
        if let Some(wire) = wire {
            // Give reduced Newton an actual passive interior to eliminate.
            b.resistor(clk, wire, 512.);
            b.resistor(wire, gate, 512.);
        } else {
            b.resistor(clk, gate, 1024.);
        }
        b.capacitor(gate, GROUND, PERIOD / (128. * 1024.));
        b.resistor(vdd, out, 1024.);
        b.capacitor(out, GROUND, PERIOD / (128. * 1024.));
        let mut mos = Mos1::level1(MosType::Nmos, [out, gate, GROUND, GROUND]);
        mos.vth = 0.4;
        mos.kp = 0.008;
        b.mos1(mos);
        b.build()
    }

    fn inverter(steps: usize) -> Result<Simulator> {
        Simulator::new(inverter_circuit(false)?, fixed(steps), vec![], true)
    }

    fn clocked_inverter(mut config: Config) -> Result<Simulator> {
        let mut c = inverter_circuit(true)?;
        config.step_ladder = true;
        if config.reduced_newton {
            config.reduced_step_control = true;
            c.set_reduced_preset(Some(if config.method == Method::SpiceTrap {
                if config.adaptive {
                    config.errpreset = ErrPreset::Liberal;
                    config.rtol = 2.5e-4;
                }
                ReducedPreset::Mx {
                    reference_max_step: 4. * config.max_step,
                }
            } else {
                ReducedPreset::Ax
            }));
        }
        let guard = SsE2l::new(
            c.node("out").unwrap(),
            Threshold::Absolute {
                low: 0.4,
                high: 0.8,
            },
            3,
            5,
            AmsDriverHandle {
                net: AmsSignalId(1),
                ordinal: 2,
            },
        );
        Simulator::new(c, config, vec![guard], true)
    }

    fn rc_bias(resistance: f64, tau: f64) -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        let [bias, reference] = ["bias", "ref"].map(|s| b.node(s));
        b.voltage(reference, GROUND, Source::Dc(0.5));
        b.resistor(reference, bias, resistance);
        b.capacitor(bias, GROUND, tau / resistance);
        b
    }

    fn bias() -> Result<Simulator> {
        Simulator::new(
            rc_bias(1024., 5. * PERIOD).build()?,
            fixed(32),
            vec![],
            true,
        )
    }

    fn integrator() -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        let v = b.node("floating");
        b.capacitor(v, GROUND, 8. * PERIOD / 1024.);
        b.current(GROUND, v, Source::Dc(1. / 1024.));
        Simulator::new(b.build()?, fixed(32), vec![], false)
    }

    fn check_reference(
        windows: &[ClockWindow],
        sim: &Simulator,
        mut reference: Simulator,
    ) -> Result<()> {
        let stop = windows.last().unwrap().end;
        let mut peak = 0_f64;
        for w in windows {
            assert_eq!(w.start.to_bits(), reference.time.to_bits());
            let mut crossings = w.crossings.iter();
            let limit = if reference.config.adaptive {
                w.end
            } else {
                stop
            };
            for (time, x) in &w.samples {
                let (step, events) = reference.step(limit)?;
                for event in events {
                    let crossing = crossings.next().expect("missing crossing");
                    assert!(same_crossing(&event, crossing), "{event:?} vs {crossing:?}");
                }
                assert_eq!(time.to_bits(), step.end.to_bits());
                for (a, b) in x.iter().zip(reference.x.iter()) {
                    peak = peak.max((a - b).abs());
                }
                assert!(
                    same_stamp(x, &reference.x),
                    "at t={time}, peak error {peak}"
                );
                reference.recycle_step(step);
            }
            assert!(crossings.next().is_none());
            assert_eq!(w.end.to_bits(), reference.time.to_bits());
        }
        assert!(peak < 1e-5);
        assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
        assert_eq!(sim.stats.accepted, reference.stats.accepted);
        assert_eq!(sim.stats.rejected, reference.stats.rejected);
        assert!(same_stamp(
            sim.accepted_charge(),
            reference.accepted_charge()
        ));
        assert!(same_stamp(sim.accepted_qdot(), reference.accepted_qdot()));
        Ok(())
    }

    #[test]
    fn fast_rc_inverter_certifies_every_seam_and_matches_monolithic() -> Result<()> {
        let mut sim = inverter(256)?;
        let out = sim.circuit.node("out").unwrap().0;
        let windows = run_clock_windows(&mut sim, plan(16, 8))?;
        assert_eq!(windows.len(), 16);
        assert_eq!(windows[0].seam, Seam::Initial);
        for w in &windows {
            if w.start > 0. {
                assert_eq!(w.seam, Seam::Certified, "start = {}", w.start);
            }
            assert!(w.samples.iter().any(|(_, x)| x[out] < 0.3));
            assert!(w.samples.iter().any(|(_, x)| x[out] > 1.1));
        }
        check_reference(&windows, &sim, inverter(256)?)?;
        let mut reference = inverter(256)?;
        reference.advance(17. * PERIOD)?;
        sim.advance(17. * PERIOD)?;
        assert_eq!(sim.trajectory_hash, reference.trajectory_hash);
        Ok(())
    }

    #[test]
    fn clocked_newton_samples_and_crossings_match_at_every_worker_count() -> Result<()> {
        let schur = Backend::Schur {
            border: vec![inverter_circuit(true)?.node("gate").unwrap().0],
            num_workers: 1,
        };
        for method in [Method::SpiceTrap, Method::Gear2, Method::TrBdf2] {
            for (backend, reduced_newton, chord_depth, adaptive) in [
                (Backend::Sparse, true, 3, true),
                (Backend::Sparse, false, 3, false),
                (schur.clone(), true, 3, false),
                (Backend::Auto, true, 1, false),
            ] {
                let make = || {
                    clocked_inverter(Config {
                        method,
                        backend: backend.clone(),
                        chord_depth,
                        reduced_newton,
                        adaptive,
                        ..fixed(256)
                    })
                };
                for workers in [1, 2, 4, 8] {
                    let mut sim = make()?;
                    let windows = run_clock_windows(&mut sim, plan(9, workers))?;
                    assert_eq!(windows.len(), 9);
                    for (i, w) in windows.iter().enumerate() {
                        assert_eq!(
                            w.seam,
                            if i == 0 { Seam::Initial } else { Seam::Certified },
                            "{method:?} {backend:?} depth={chord_depth} workers={workers} period={i}"
                        );
                        assert_eq!(w.crossings.len(), 2);
                    }
                    if reduced_newton && !matches!(backend, Backend::Schur { .. }) {
                        let timing = sim.circuit.newton_timing();
                        assert_eq!(timing.condensed_rows, 1);
                        assert!(timing.chord_solves > 0);
                    }
                    check_reference(&windows, &sim, make()?)?;
                }
            }
        }
        Ok(())
    }

    #[test]
    fn moving_clock_seams_reject_cold_chords_without_cooling_the_prefix() -> Result<()> {
        // Cut the clock during recovery from the rising edge. At these
        // offsets the cold and warm starts have identical accepted state
        // but the active solutions separate, sometimes several steps later.
        for (method, reduced_newton, offset) in [
            (Method::SpiceTrap, true, 44),
            (Method::Gear2, true, 43),
            (Method::TrBdf2, true, 42),
            (Method::SpiceTrap, false, 35),
            (Method::Gear2, false, 37),
            (Method::TrBdf2, false, 34),
        ] {
            let make = || -> Result<_> {
                let mut sim = clocked_inverter(Config {
                    method,
                    backend: Backend::Sparse,
                    chord_depth: 3,
                    reduced_newton,
                    ..fixed(256)
                })?;
                sim.advance(f64::from(offset) * PERIOD / 256.)?;
                Ok(sim)
            };
            for (dither_v, reason) in [
                (0.002, Rejection::Nominal),
                (f64::MIN_POSITIVE, Rejection::Excitation),
            ] {
                let mut sim = make()?;
                // Exercise both the commit-time read and preparation of
                // the root with a nonempty cross-step tangent.
                sim.window_checkpoint()?;
                let windows = run_clock_windows(
                    &mut sim,
                    WindowConfig {
                        dither_v,
                        ..plan(4, 4)
                    },
                )?;
                for w in &windows[1..] {
                    assert_eq!(w.seam, Seam::Sequential(reason), "{method:?} at {offset}");
                }
                check_reference(&windows, &sim, make()?)?;
            }
        }
        Ok(())
    }

    #[test]
    fn certified_end_keeps_its_chord_for_a_rejected_successor_or_live_step() -> Result<()> {
        // The second stop is 44 ticks into a source period. The start of
        // this window is restartable, but its end is chord-sensitive.
        let period = 278. * PERIOD / 256.;
        let make = || {
            clocked_inverter(Config {
                method: Method::SpiceTrap,
                backend: Backend::Sparse,
                chord_depth: 3,
                reduced_newton: true,
                ..fixed(256)
            })
        };
        for periods in [2, 3] {
            let mut sim = make()?;
            let windows = run_clock_windows(
                &mut sim,
                WindowConfig {
                    period,
                    ..plan(periods, 2)
                },
            )?;
            assert_eq!(windows[1].seam, Seam::Certified);
            if periods == 3 {
                assert_eq!(windows[2].seam, Seam::Sequential(Rejection::Nominal));
            }
            check_reference(&windows, &sim, make()?)?;
            let mut reference = make()?;
            reference.advance(4. * period)?;
            sim.advance(4. * period)?;
            assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
        }
        Ok(())
    }

    #[test]
    fn equal_nominal_bias_hides_a_five_period_decap() -> Result<()> {
        let mut sim = bias()?;
        let row = sim.circuit.node("bias").unwrap().0;
        let mut nominal = bias()?;
        let initial = nominal.voltage(Node(row));
        nominal.advance(PERIOD)?;
        assert!((nominal.x[row] - initial).abs() < 1e-12);
        let mut probe = bias()?;
        perturb(&mut probe, &[row], 1, 0.002)?;
        let d = probe.x[row] - initial;
        probe.advance(PERIOD)?;
        let gain = (probe.x[row] - nominal.x[row]) / d;
        assert!((gain - (-0.2_f64).exp()).abs() < 1e-5, "gain = {gain}");
        let windows = run_clock_windows(&mut sim, plan(12, 4))?;
        for w in &windows[1..] {
            assert_eq!(w.seam, Seam::Sequential(Rejection::Mismatch(row)));
        }
        check_reference(&windows, &sim, bias()?)
    }

    #[test]
    fn floating_integrator_replays_from_the_last_real_endpoint() -> Result<()> {
        let mut sim = integrator()?;
        let windows = run_clock_windows(&mut sim, plan(12, 8))?;
        for (i, w) in windows.iter().enumerate().skip(1) {
            assert_eq!(w.seam, Seam::Sequential(Rejection::Mismatch(0)));
            let v = w.samples.last().unwrap().1[0];
            assert!((v - (i + 1) as f64 / 8.).abs() < 1e-10);
        }
        check_reference(&windows, &sim, integrator()?)
    }

    #[test]
    fn indexed_workers_preserve_every_sample_bit_and_replay_decision() -> Result<()> {
        for make in [|| inverter(128), integrator] {
            let mut reference = make()?;
            let one = run_clock_windows(&mut reference, plan(21, 1))?;
            for count in [4, 8, 20] {
                let mut sim = make()?;
                sim.config.osdi_workers = count;
                sim.circuit.set_osdi_workers(count);
                let many = run_clock_windows(&mut sim, plan(21, count))?;
                assert_eq!(sim.config.osdi_workers, count);
                assert_eq!(reference.trajectory_hash, sim.trajectory_hash);
                assert_eq!(one.len(), many.len());
                for (a, b) in one.iter().zip(&many) {
                    assert_eq!(a.seam, b.seam);
                    assert_eq!(a.samples.len(), b.samples.len());
                    for ((ta, xa), (tb, xb)) in a.samples.iter().zip(&b.samples) {
                        assert_eq!(ta.to_bits(), tb.to_bits());
                        assert!(same_stamp(xa, xb));
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn restart_checks_hidden_switch_and_controller_state() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let x = b.node("store");
        b.resistor(x, GROUND, 1024.);
        b.capacitor(x, GROUND, PERIOD / 1024.);
        b.switch(Switch {
            p: x,
            n: GROUND,
            control: None,
            ron: 1.,
            roff: 1e9,
            threshold: 0.5,
            hysteresis: 0.1,
            on: false,
        });
        let circuit = b.build()?;
        let mut a = Simulator::new(circuit.worker_clone()?, fixed(64), vec![], true)?;
        a.advance(PERIOD)?;
        let saved = a.window_checkpoint()?;
        a.circuit.switch_mut(0).on = true;
        let flipped = a.checkpoint(&[])?;
        assert!(same_stamp(saved.x(), flipped.x()));
        assert!(!saved.same_window_history(&flipped));
        let gear = |short_tail| -> Result<_> {
            let mut sim = Simulator::new(
                circuit.worker_clone()?,
                Config {
                    method: Method::Gear2,
                    ..fixed(32)
                },
                vec![],
                true,
            )?;
            if short_tail {
                sim.advance(PERIOD - PERIOD / 64.)?;
            }
            sim.advance(PERIOD)?;
            sim.window_checkpoint()
        };
        let (a, b) = (gear(false)?, gear(true)?);
        assert_eq!(a.static_params_hash(), b.static_params_hash());
        assert!(same_stamp(a.x(), b.x()));
        assert!(!a.same_window_history(&b));
        Ok(())
    }

    #[test]
    fn pinned_storage_guard_memory_and_one_ulp_nominal_difference() -> Result<()> {
        let mut b = rc_bias(1024., PERIOD / 128.);
        let [x, pin] = ["bias", "ref"].map(|s| b.node(s));
        b.capacitor(pin, GROUND, 1e-12);
        let guard = SsE2l::new(
            x,
            Threshold::Absolute {
                low: 0.4,
                high: 0.6,
            },
            0,
            0,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
        );
        let mut sim = Simulator::new(b.build()?, fixed(64), vec![guard], true)?;
        let tol = Tolerances::new(&sim).unwrap();
        assert_eq!(tol.storage, [x.0]);
        sim.advance(PERIOD)?;
        let saved = sim.window_checkpoint()?;
        let spent = vec![[Budget::EMPTY; 3]; sim.x.len()];
        let mut perturbed = sim.disk_replay(sim.snapshot()?.as_ref())?;
        Arc::make_mut(&mut perturbed.x)[x.0] = sim.x[x.0].next_up();
        let adjacent = perturbed.checkpoint(&[])?;
        assert_eq!(
            verify(&saved, &adjacent, &saved, &tol, &spent).unwrap_err(),
            Rejection::Nominal
        );
        sim.guards[0].initialize(&vec![1.; sim.x.len()]);
        let changed = sim.window_checkpoint()?;
        assert!(same_stamp(saved.x(), changed.x()));
        assert_eq!(
            verify(&saved, &saved, &changed, &tol, &spent).unwrap_err(),
            Rejection::History
        );
        Ok(())
    }

    #[test]
    fn dither_can_flip_a_latch_even_when_all_voltages_recover() -> Result<()> {
        let make = || {
            let mut b = rc_bias(1024., PERIOD / 128.);
            let control = b.node("bias");
            let contact = b.node("contact");
            b.resistor(contact, GROUND, 1024.);
            b.switch(Switch {
                p: contact,
                n: GROUND,
                control: Some((control, GROUND)),
                ron: 1.,
                roff: 1e9,
                threshold: 0.5,
                hysteresis: 0.0005,
                on: false,
            });
            Simulator::new(b.build()?, fixed(64), vec![], true)
        };
        let mut sim = make()?;
        let windows = run_clock_windows(&mut sim, plan(9, 4))?;
        for (i, w) in windows.iter().enumerate().skip(1) {
            let expected = if i % 2 == 0 {
                Seam::Sequential(Rejection::History)
            } else {
                Seam::Certified
            };
            assert_eq!(w.seam, expected, "window {i}");
        }
        assert!(!sim.circuit.switches[0].on);
        check_reference(&windows, &sim, make()?)
    }

    #[test]
    fn native_limiter_replays_on_the_destination_arena() -> Result<()> {
        let make = |config| {
            let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
            let [bias, pin] = ["bias", "pin"].map(|s| b.node(s));
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
            b.voltage(pin, GROUND, Source::Dc(0.001));
            b.resistor(pin, bias, 1024.);
            b.capacitor(bias, GROUND, PERIOD / (128. * 1024.));
            Simulator::new(b.build()?, config, vec![], true)
        };
        let reduced = Config {
            reduced_newton: true,
            chord_depth: 3,
            method: Method::Gear2,
            backend: Backend::Sparse,
            ..fixed(64)
        };
        let schur = Config {
            backend: Backend::Schur {
                border: vec![1],
                num_workers: 1,
            },
            ..reduced.clone()
        };
        for config in [fixed(64), reduced, schur] {
            let mut sim = make(config.clone())?;
            assert!(sim.checkpoint(&[]).is_err());
            let windows = run_clock_windows(&mut sim, plan(5, 4))?;
            for window in &windows[1..] {
                assert_eq!(window.seam, Seam::Certified);
            }
            assert_eq!(sim.accepted_osdi_states(0), Some([0.001].as_slice()));
            check_reference(&windows, &sim, make(config)?)?;
        }
        Ok(())
    }

    #[test]
    fn subthreshold_limiter_difference_still_rejects() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("pin");
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        // The mock has unit conductance at this bias and saves V(pin).
        b.current(GROUND, pin, Source::Dc(0.001));
        b.capacitor(pin, GROUND, PERIOD / 26.);
        let mut sim = Simulator::new(b.build()?, fixed(64), vec![], true)?;
        let mut probe = sim.disk_replay(sim.snapshot()?.as_ref())?;
        perturb(&mut probe, &[pin.0], 1, 0.002)?;
        probe.advance(PERIOD)?;
        let windows = run_clock_windows(&mut sim, plan(2, 1))?;
        let delta = (windows[0].samples.last().unwrap().1[pin.0] - probe.voltage(pin)).abs();
        assert!(delta > 0. && delta < 1e-10, "delta = {delta}");
        assert_eq!(windows[1].seam, Seam::Sequential(Rejection::History));
        Ok(())
    }

    #[test]
    fn accumulated_probes_stay_live_across_nonzero_clock_origins() -> Result<()> {
        let make = || -> Result<_> {
            let mut sim = inverter(128)?;
            let out = sim.circuit.node("out").unwrap();
            sim.current_probes
                .push(crate::CurrentProbe::new(out, GROUND, 0.001));
            sim.advance(2. * PERIOD)?;
            Ok(sim)
        };
        let mut sim = make()?;
        let mut reference = make()?;
        let windows = run_clock_windows(&mut sim, plan(4, 4))?;
        assert!(windows[1..]
            .iter()
            .all(|w| w.seam == Seam::Sequential(Rejection::Unsupported)));
        reference.advance(6. * PERIOD)?;
        assert_eq!(
            sim.current_probes[0].charge.to_bits(),
            reference.current_probes[0].charge.to_bits()
        );
        assert_eq!(sim.trajectory_hash, reference.trajectory_hash);
        Ok(())
    }

    #[test]
    fn long_run_rejects_small_residuals_once_the_sum_is_spent() -> Result<()> {
        // A 6.5-time-constant warm-up leaves about 0.05 tolerance per
        // seam. High R keeps the associated current below its own floor.
        let make = || {
            Simulator::new(
                rc_bias(1_073_741_824., PERIOD / 6.5).build()?,
                fixed(32),
                vec![],
                true,
            )
        };
        let mut sim = make()?;
        let windows = run_clock_windows(&mut sim, plan(257, 8))?;
        assert_eq!(windows[1].seam, Seam::Certified);
        let first = windows
            .iter()
            .position(|w| matches!(w.seam, Seam::Sequential(Rejection::Drift(0))));
        assert!(
            first.is_some_and(|i| (10..40).contains(&i)),
            "first exhausted seam {first:?}"
        );
        assert!(matches!(
            windows[256].seam,
            Seam::Sequential(Rejection::Drift(0))
        ));
        check_reference(&windows, &sim, make()?)
    }

    #[test]
    fn coherent_and_alternating_subthreshold_drift_exhaust_the_same_budget() {
        for flip in [false, true] {
            let mut budget = Budget::EMPTY;
            for i in 0..200 {
                let change = if flip && i % 2 == 0 {
                    -0.00499
                } else {
                    0.00499
                };
                budget.charge(0, change, 1.).unwrap();
            }
            assert_eq!(budget.charge(0, 0.00499, 1.), Err(Rejection::Drift(0)));
        }
        for (delta, scale) in [(0.101, 1.), (f64::NAN, 1.), (0., f64::INFINITY)] {
            let mut budget = Budget::EMPTY;
            assert_eq!(budget.charge(2, delta, scale), Err(Rejection::Mismatch(2)));
        }
    }

    #[test]
    fn invalid_grid_and_unresolved_dither_never_publish_speculation() -> Result<()> {
        let mut sim = bias()?;
        for cfg in [
            plan(0, 1),
            plan(1, 0),
            WindowConfig {
                period: f64::MAX,
                ..plan(2, 1)
            },
            WindowConfig {
                dither_v: f64::NAN,
                ..plan(2, 1)
            },
        ] {
            assert!(run_clock_windows(&mut sim, cfg).is_err());
            assert_eq!(sim.time, 0.);
        }
        let windows = run_clock_windows(
            &mut sim,
            WindowConfig {
                dither_v: f64::MIN_POSITIVE,
                ..plan(3, 2)
            },
        )?;
        assert_eq!(windows[1].seam, Seam::Sequential(Rejection::Excitation));
        check_reference(&windows, &sim, bias()?)
    }

    #[test]
    #[ignore = "release timing on an idle host"]
    fn reduced_inverter_window_timings() -> Result<()> {
        // Include setup, both overlaps, cold verification and ordered commit.
        // Correctness is required regardless of machine load.
        for workers in [0, 1, 4, 8] {
            let mut sim = clocked_inverter(Config {
                method: Method::TrBdf2,
                backend: Backend::Sparse,
                reduced_newton: true,
                chord_depth: 3,
                ..fixed(512)
            })?;
            let timer = Instant::now();
            let windows = if workers == 0 {
                (1..=16)
                    .map(|i| active(&mut sim, f64::from(i) * PERIOD, Seam::Initial))
                    .collect::<Result<Vec<_>>>()?
            } else {
                run_clock_windows(&mut sim, plan(16, workers))?
            };
            let elapsed = timer.elapsed();
            let certified = windows.iter().filter(|w| w.seam == Seam::Certified).count();
            assert_eq!(certified, if workers == 0 { 0 } else { 15 });
            assert_eq!(sim.stats.accepted, 8192);
            assert!(windows.iter().all(|w| w.crossings.len() == 2));
            eprintln!("workers={workers} certified={certified} elapsed={elapsed:?}");
        }
        Ok(())
    }

    #[test]
    fn inverter_window_timings() -> Result<()> {
        // Report elapsed time without making correctness depend on host load.
        for workers in [0, 1, 4, 8, 20] {
            let mut sim = inverter(512)?;
            let timer = Instant::now();
            let samples = if workers == 0 {
                active(&mut sim, 16. * PERIOD, Seam::Initial)?.samples.len()
            } else {
                let windows = run_clock_windows(&mut sim, plan(16, workers))?;
                assert!(windows[1..].iter().all(|w| w.seam == Seam::Certified));
                windows.iter().map(|w| w.samples.len()).sum()
            };
            eprintln!(
                "workers={workers} ({samples} active steps) elapsed={:?}",
                timer.elapsed()
            );
        }
        Ok(())
    }
}
