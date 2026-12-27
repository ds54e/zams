//! Lions–Maday–Turinici Parareal on a prescribed TR-BDF2 mesh.
//!
//! A slab starts from an accepted snapshot, including charge and its rate.
//! Only the continuous MNA unknowns participate in the correction. A jump
//! solve at fixed corrected charge/flux restores the algebraic constraints.
//! This requires memoryless devices and a self-starting integration stencil.
//!
//! The certificate bounds the local discontinuity against the fine propagator
//! from the published left boundary. Global error in an unstable circuit
//! and truncation error of the fine mesh require separate estimates.

use crate::{error, BranchPool, Circuit, Config, Method, Result, SimSnapshot, Simulator, GAMMA};
use std::sync::Arc;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[derive(Clone, Copy, Debug)]
pub struct PararealConfig {
    /// Stop time in seconds. Start at the transient operating point at zero.
    pub t_end: f64,
    pub n_slabs: usize,
    /// Uniform intervals per slab. The solver also lands on source breaks.
    pub coarse_steps: usize,
    pub fine_steps: usize,
    /// Absolute infinity norm over all MNA unknowns, including branch currents.
    pub tol: f64,
    /// Maximum corrections after the serial prediction.
    pub max_iters: usize,
    /// Outer worker budget. Each transient solve uses one worker.
    pub workers: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PararealMode {
    Converged,
    SequentialFallback { reason: String },
}

/// One comparison against F evaluated at the current boundaries.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sweep {
    /// Actual fine slab solves, excluding the reused prefix.
    pub fine_slabs: usize,
    /// Contiguous certified prefix after this comparison.
    pub frozen_slabs: usize,
    pub max_defect: f64,
}

type Sample = (f64, Arc<[f64]>);

#[derive(Debug)]
pub struct PararealRun {
    pub mode: PararealMode,
    /// Time zero and all fine accepted endpoints, with each interface once.
    pub samples: Vec<(f64, Arc<[f64]>)>,
    /// Entry zero checks the predictor. Each further entry checks one
    /// correction. Retained on fallback for diagnosis.
    pub history: Vec<Sweep>,
    /// One absolute jump per returned slab. A serial continuation has no jumps.
    pub slab_defects: Vec<f64>,
    /// Maximum absolute algebraic KCL/KVL residual at the slab boundaries.
    /// On fallback this is diagnostic only and may exceed the row tolerance.
    /// An unavailable measurement on fallback is reported as infinity.
    pub max_algebraic_residual: f64,
    /// Ideal fine-only efficiency relative to one serial fine solve,
    /// N / (workers * sum(ceil(sweep_jobs / workers))). Assumes equal slab
    /// costs, excludes coarse work and scheduling, and is zero on fallback.
    pub fine_slab_efficiency: f64,
}

impl PararealRun {
    pub fn iterations(&self) -> usize {
        self.history.len().saturating_sub(1)
    }

    /// SHA-256 of each time followed by all its MNA rows, as little-endian
    /// IEEE-754 words in chronological order.
    pub fn waveform_sha256(&self) -> String {
        let bytes: Vec<_> = self
            .samples
            .iter()
            .flat_map(|(t, x)| std::iter::once(t).chain(x.iter()))
            .flat_map(|v| v.to_le_bytes())
            .collect();
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

impl PararealConfig {
    fn validate(self) -> Result<()> {
        if self.n_slabs == 0 || self.workers == 0 || self.max_iters == 0 {
            return Err(error(
                "Parareal needs positive slab, worker and iteration counts",
            ));
        }
        if self.coarse_steps == 0 || self.coarse_steps >= self.fine_steps {
            return Err(error("Parareal requires 0 < coarse_steps < fine_steps"));
        }
        if !(self.t_end.is_finite() && self.t_end > 0. && self.tol.is_finite() && self.tol > 0.) {
            return Err(error(
                "Parareal needs a positive finite stop time and tolerance",
            ));
        }
        let count = self
            .n_slabs
            .checked_mul(self.fine_steps)
            .ok_or_else(|| error("Parareal mesh size overflow"))?;
        if count as u64 > 1_u64 << 53 {
            return Err(error("Parareal mesh indices exceed exact f64 range"));
        }
        let h = self.t_end / count as f64;
        let last = self.time(count - 1, self.fine_steps);
        let stage = last + GAMMA * (self.t_end - last);
        if !(last < stage && stage < self.t_end && (2. / (GAMMA * h)).is_finite()) {
            return Err(error("unresolved Parareal time mesh"));
        }
        Ok(())
    }

    // Use absolute integer indices so both grids and the serial reference
    // have identical slab stops, including the caller's exact final time.
    fn time(self, index: usize, steps: usize) -> f64 {
        self.t_end * (index as f64 / (self.n_slabs * steps) as f64)
    }

    fn march(
        self,
        sim: &mut Simulator,
        slab: usize,
        steps: usize,
        mut record: impl FnMut(&Simulator),
    ) -> Result<()> {
        let first = slab * steps;
        if sim.time != self.time(first, steps) {
            return Err(error("mismatched Parareal slab origin"));
        }
        for index in first + 1..=first + steps {
            let stop = self.time(index, steps);
            loop {
                let (step, _) = sim.step(stop)?;
                let stage = step.start + GAMMA * (step.end - step.start);
                if step.method != Method::TrBdf2
                    || !(step.start < stage && stage < sim.time && sim.time <= stop)
                    || !crate::linear::all_finite(&step.stage)
                    || !crate::linear::all_finite(&sim.x)
                {
                    return Err(error("invalid Parareal TR-BDF2 step"));
                }
                sim.recycle_step(step);
                record(sim);
                if sim.time == stop {
                    break;
                }
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ResidualMode {
    Certify,
    Measure,
}

fn algebraic_residual(circuit: &Circuit, t: f64, x: &[f64], mode: ResidualMode) -> Result<f64> {
    let flow = circuit.flow(t, x)?;
    let [_, _, vntol] = circuit.newton_tolerances();
    let mut peak = 0_f64;
    let mut check = |row: usize, r: f64| {
        let tol = if circuit.source_branch(row) {
            vntol
        } else {
            // For KCL rows flow_atol delegates to Newton's residual_atol,
            // including the power tolerance on thermal nodes.
            circuit.flow_atol(row)
        };
        if !r.is_finite() || (mode == ResidualMode::Certify && r.abs() > tol) {
            return Err(error(format!(
                "Parareal algebraic residual {r:e} at {t:e} s exceeds {tol:e}"
            )));
        }
        peak = peak.max(r.abs());
        Ok(())
    };
    for (i, &r) in flow.iter().enumerate() {
        if !circuit.differential(i) {
            check(i, r)?;
        }
    }
    // A floating capacitor component has one algebraic common-mode KCL
    // even though each of its individual plate rows carries charge.
    for group in circuit.floating_charge_groups() {
        check(group[0], group.iter().map(|&i| flow[i]).sum())?;
    }
    Ok(peak)
}

struct FineSlab {
    end: Arc<SimSnapshot>,
    samples: Vec<Sample>,
}

impl FineSlab {
    // On entry sim holds G(new). Keep its uncorrected x for the next sweep.
    fn correct(&self, sim: &mut Simulator, coarse: &mut Arc<[f64]>) -> Result<Arc<SimSnapshot>> {
        let old = std::mem::replace(coarse, sim.x.clone());
        sim.x = self
            .end
            .x
            .iter()
            .zip(coarse.iter().zip(old.iter()))
            .map(|(f, (new, old))| f + (new - old))
            .collect();
        if !crate::linear::all_finite(&sim.x) {
            return Err(error("non-finite Parareal correction"));
        }
        // jump() samples Q at the edited x, solves the constrained Newton
        // system there and rebuilds the accepted charge and charge rate.
        sim.jump()?;
        sim.snapshot()
    }
}

struct Solver {
    template: Simulator,
    cfg: PararealConfig,
}

impl Solver {
    fn fine_sweep(&self, nodes: &[Arc<SimSnapshot>], first: usize) -> Result<Vec<FineSlab>> {
        let cfg = self.cfg;
        BranchPool::map_sweep(
            cfg.n_slabs - first,
            cfg.workers,
            || Ok(None),
            |workspace, index| {
                let n = first + index;
                // Private Newton/LU buffers per lane. Replay resets numerical
                // caches before each job, independent of lane assignment.
                self.template
                    .with_isolated_replay(&nodes[n], workspace, |sim| {
                        let mut samples = Vec::new();
                        cfg.march(sim, n, cfg.fine_steps, |s| {
                            samples.push((s.time, s.x.clone()))
                        })?;
                        Ok(FineSlab {
                            end: sim.snapshot()?,
                            samples,
                        })
                    })
            },
        )
    }

    fn solve(
        &self,
        root: Arc<SimSnapshot>,
        history: &mut Vec<Sweep>,
    ) -> Result<(Vec<Sample>, Vec<f64>)> {
        let cfg = self.cfg;
        let mut workspace = None;
        let mut nodes = vec![root];
        let mut coarse = Vec::new();
        // U^0 is a serial coarse trajectory. Cache G(U^k) separately from
        // U^(k+1), which will include the projected fine correction.
        for n in 0..cfg.n_slabs {
            let end = self
                .template
                .with_isolated_replay(&nodes[n], &mut workspace, |sim| {
                    cfg.march(sim, n, cfg.coarse_steps, |_| {})?;
                    sim.snapshot()
                })?;
            coarse.push(end.x.clone());
            nodes.push(end);
        }

        let mut fine = Vec::new();
        let mut defects = vec![0.; cfg.n_slabs];
        loop {
            // The verification sweep doubles as F(old) for the next update.
            // Every reused result has exactly the same input snapshot.
            let first = fine.len();
            fine.extend(self.fine_sweep(&nodes, first)?);
            for n in first..cfg.n_slabs {
                defects[n] = distance(&nodes[n + 1].x, &fine[n].end.x)?;
            }
            let frozen = defects.iter().take_while(|&&d| d <= cfg.tol).count();
            let max_defect = defects.iter().copied().fold(0., f64::max);
            history.push(Sweep {
                fine_slabs: cfg.n_slabs - first,
                frozen_slabs: frozen,
                max_defect,
            });
            if frozen == cfg.n_slabs {
                let mut samples = vec![(0., nodes[0].x.clone())];
                for (mut slab, boundary) in fine.into_iter().zip(&nodes[1..]) {
                    // Publish U at the seam. This is the exact left state
                    // used for all interior samples of the following slab.
                    slab.samples.pop();
                    samples.extend(slab.samples);
                    samples.push((boundary.time, boundary.x.clone()));
                }
                return Ok((samples, defects));
            }
            if history.len() > cfg.max_iters {
                return Err(error(format!(
                    "Parareal max_iters={} reached with slab defect {max_defect:e} > {:e}",
                    cfg.max_iters, cfg.tol
                )));
            }

            // At the frontier G(new) == G(old). Forward F bit-for-bit,
            // including its charge/rate, without a second Newton solve.
            nodes[frozen + 1] = fine[frozen].end.clone();
            defects[frozen] = 0.;
            for n in frozen + 1..cfg.n_slabs {
                let next =
                    self.template
                        .with_isolated_replay(&nodes[n], &mut workspace, |sim| {
                            cfg.march(sim, n, cfg.coarse_steps, |_| {})?;
                            fine[n].correct(sim, &mut coarse[n])
                        })?;
                nodes[n + 1] = next;
            }
            fine.truncate(frozen + 1);
        }
    }

    fn serial(&mut self) -> Result<Vec<Sample>> {
        // The template never participated in a speculative step. Continue
        // its original DC solution without any intermediate restart.
        let mut samples = vec![(0., self.template.x.clone())];
        for n in 0..self.cfg.n_slabs {
            self.cfg
                .march(&mut self.template, n, self.cfg.fine_steps, |s| {
                    samples.push((s.time, s.x.clone()))
                })?;
        }
        Ok(samples)
    }

    fn boundary_residual(&self, samples: &[Sample], mode: ResidualMode) -> Result<f64> {
        let mut peak = 0_f64;
        let mut it = samples.iter();
        for n in 0..=self.cfg.n_slabs {
            let time = self.cfg.time(n, 1);
            let (_, x) = it
                .find(|(t, _)| *t == time)
                .ok_or_else(|| error("missing Parareal boundary"))?;
            peak = peak.max(algebraic_residual(&self.template.circuit, time, x, mode)?);
        }
        Ok(peak)
    }
}

fn distance(left: &[f64], right: &[f64]) -> Result<f64> {
    if left.len() != right.len() {
        return Err(error("mismatched Parareal state dimensions"));
    }
    let mut peak = 0_f64;
    for (a, b) in left.iter().zip(right) {
        let d = (a - b).abs();
        if !d.is_finite() {
            return Err(error("non-finite Parareal defect"));
        }
        peak = peak.max(d);
    }
    Ok(peak)
}

/// Integrate a deterministic continuous circuit on [0, t_end]. Both
/// propagators use fixed TR-BDF2 with different numbers of intervals.
/// Switches, native models, delay lines, event memory, Meyer gate histories
/// and device laws without a replay fingerprint are unsupported. Invalid
/// inputs are errors. If speculation or certification fails, discard its
/// samples and solve the entire fine trajectory sequentially.
pub fn run_parareal(circuit: &Circuit, cfg: PararealConfig) -> Result<PararealRun> {
    cfg.validate()?;
    if circuit.traits().osdi
        || circuit.has_delay_history()
        || circuit.has_meyer_gates()
        || !circuit.switches.is_empty()
        || !circuit.drivers.is_empty()
        || !circuit.norton_ports().is_empty()
        || !circuit.transitions.is_empty()
        || !circuit.event_bindings.is_empty()
    {
        return Err(error("unsupported device or event history for Parareal"));
    }
    let config = Config {
        method: Method::TrBdf2,
        adaptive: false,
        // march supplies absolute stops. Leave the solver free to shorten
        // any interval for source frequency limits and breakpoints.
        initial_step: cfg.t_end,
        max_step: cfg.t_end,
        observe_trajectory_hash: false,
        ..Config::default()
    };
    let template = Simulator::new(circuit.clone(), config, vec![], true)?;
    if !template.guards.is_empty() {
        return Err(error("unsupported Parareal guard memory"));
    }
    // Check device replay contracts before entering the fallback region.
    let root = template.window_root()?;
    let mut solver = Solver { template, cfg };
    let mut history = Vec::new();
    let trial = solver
        .solve(root, &mut history)
        .and_then(|(samples, defects)| {
            let residual = solver.boundary_residual(&samples, ResidualMode::Certify)?;
            Ok((samples, defects, residual))
        });
    match trial {
        Ok((samples, slab_defects, max_algebraic_residual)) => {
            let rounds: usize = history
                .iter()
                .map(|s| s.fine_slabs.div_ceil(cfg.workers))
                .sum();
            Ok(PararealRun {
                mode: PararealMode::Converged,
                samples,
                history,
                slab_defects,
                max_algebraic_residual,
                fine_slab_efficiency: cfg.n_slabs as f64 / (cfg.workers as f64 * rounds as f64),
            })
        }
        Err(e) => {
            let samples = solver.serial()?;
            // Newton already accepted the serial steps. Only the parallel
            // trajectory needs the additional absolute residual gate.
            let max_algebraic_residual = solver
                .boundary_residual(&samples, ResidualMode::Measure)
                .unwrap_or(f64::INFINITY);
            Ok(PararealRun {
                mode: PararealMode::SequentialFallback {
                    reason: e.to_string(),
                },
                max_algebraic_residual,
                samples,
                history,
                slab_defects: vec![0.; cfg.n_slabs],
                fine_slab_efficiency: 0.,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, Mos1, MosType, Node, Source, GROUND};

    fn plan() -> PararealConfig {
        PararealConfig {
            t_end: 16e-9,
            n_slabs: 16,
            coarse_steps: 4,
            fine_steps: 32,
            tol: 1e-12,
            max_iters: 5,
            workers: 4,
        }
    }

    fn inverter() -> Result<(Circuit, [Node; 5])> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-10, 1e-14, 1e-12)?;
        let [dd, drive, gate, out, load, junction] =
            ["dd", "drive", "gate", "out", "load", "junction"].map(|s| b.node(s));
        let supply = b.voltage(dd, GROUND, Source::Dc(1.2));
        let input = b.voltage(
            drive,
            GROUND,
            Source::Pwl(vec![(0., 0.48), (8e-9, 0.69), (16e-9, 0.53)]),
        );
        b.resistor(drive, gate, 2000.);
        b.capacitor(gate, GROUND, 0.5e-12);
        for (kind, source) in [(MosType::Nmos, GROUND), (MosType::Pmos, dd)] {
            let mut device = Mos1::level1(kind, [out, gate, source, source]);
            device.vth = 0.36;
            device.kp = 0.002;
            device.lambda = 0.08;
            b.mos1(device);
        }
        b.capacitor(out, GROUND, 0.3e-12);
        b.resistor(out, load, 1500.);
        b.capacitor(load, GROUND, 0.4e-12);
        b.resistor(load, junction, 800.);
        // The diode is on an algebraic node. A linear combination of
        // consistent solutions generally violates its nonlinear KCL.
        b.diode(junction, GROUND, 1e-13, 0.026);
        Ok((b.build()?, [dd, drive, junction, supply, input]))
    }

    fn fine_solver(c: &Circuit, cfg: PararealConfig) -> Result<Simulator> {
        let config = Config {
            adaptive: false,
            method: Method::TrBdf2,
            initial_step: cfg.t_end,
            max_step: cfg.t_end,
            ..Config::default()
        };
        Simulator::new(c.clone(), config, vec![], true)
    }

    // Independent continuous transient, no replay, Parareal or jump calls.
    fn reference(c: &Circuit, cfg: PararealConfig) -> Result<Vec<Sample>> {
        let mut sim = fine_solver(c, cfg)?;
        let mut samples = vec![(0., sim.x.clone())];
        let count = cfg.n_slabs * cfg.fine_steps;
        for i in 1..=count {
            let stop = cfg.t_end * (i as f64 / count as f64);
            while sim.time < stop {
                sim.step(stop)?;
                samples.push((sim.time, sim.x.clone()));
            }
        }
        Ok(samples)
    }

    fn assert_same(a: &[Sample], b: &[Sample]) {
        assert_eq!(a.len(), b.len());
        for ((t, x), (s, y)) in a.iter().zip(b) {
            assert_eq!(t.to_bits(), s.to_bits());
            assert!(
                x.iter()
                    .map(|v| v.to_bits())
                    .eq(y.iter().map(|v| v.to_bits())),
                "at {t:e} s"
            );
        }
    }

    #[test]
    fn nonlinear_cmos_diode_rc_16_slabs() -> Result<()> {
        let (c, algebraic) = inverter()?;
        let cfg = plan();
        let run = run_parareal(&c, cfg)?;
        println!("CMOS {:?}, history={:?}", run.mode, run.history);
        assert_eq!(run.mode, PararealMode::Converged);
        assert!((1..=5).contains(&run.iterations()));
        assert_eq!(run.slab_defects.len(), 16);
        assert!(run.slab_defects.iter().all(|&d| d <= cfg.tol));
        assert_eq!(run.history[0].fine_slabs, 16);
        for pair in run.history.windows(2) {
            assert_eq!(pair[1].fine_slabs, 16 - pair[0].frozen_slabs - 1);
            assert!(pair[1].frozen_slabs > pair[0].frozen_slabs);
            assert!(pair[1].max_defect < pair[0].max_defect);
        }
        let last = run.history.last().unwrap();
        assert_eq!(last.frozen_slabs, 16);
        assert_eq!(
            last.max_defect,
            run.slab_defects.iter().copied().fold(0., f64::max)
        );
        assert_eq!(run.fine_slab_efficiency, 0.25);

        let serial = reference(&c, cfg)?;
        assert_eq!(run.samples.len(), 1 + cfg.n_slabs * cfg.fine_steps);
        assert_eq!(run.samples.len(), serial.len());
        let mut error = 0_f64;
        let mut residual = 0_f64;
        let out = c.node("out").unwrap().0;
        let mut swing = 0_f64;
        let mut check = fine_solver(&c, cfg)?;
        for (i, ((t, x), (s, y))) in run.samples.iter().zip(&serial).enumerate() {
            assert_eq!(t.to_bits(), s.to_bits());
            assert_eq!(x.len(), y.len());
            for (a, b) in x.iter().zip(y.iter()) {
                error = error.max((a - b).abs());
            }
            swing = swing.max((x[out] - serial[0].1[out]).abs());
            // Recompute F from the published left states. This tests that
            // neither the samples nor the certificate came from stale seeds.
            if i > 0 {
                check.advance(*t)?;
            }
            if i % cfg.fine_steps == 0 {
                if i > 0 {
                    let jump = distance(x, &check.x)?;
                    assert_eq!(jump, run.slab_defects[i / cfg.fine_steps - 1]);
                    check.x = x.clone();
                }
                let flow = c.flow(*t, x)?;
                for row in algebraic {
                    residual = residual.max(flow[row.0].abs());
                }
            } else {
                assert_eq!(x, &check.x);
            }
        }
        println!("K={}, all-point error={error:e}, algebraic residual={residual:e}, fine efficiency={:.6}, sha256={}",
            run.iterations(), run.fine_slab_efficiency, run.waveform_sha256());
        assert!(swing > 0.1);
        assert!(error <= 1e-9);
        assert!(residual <= 1e-12);
        assert_eq!(run.max_algebraic_residual, residual);
        Ok(())
    }

    #[test]
    fn one_and_four_workers_are_bit_exact() -> Result<()> {
        let (c, _) = inverter()?;
        let four = run_parareal(&c, plan())?;
        let one = run_parareal(
            &c,
            PararealConfig {
                workers: 1,
                ..plan()
            },
        )?;
        assert_eq!(one.mode, PararealMode::Converged);
        assert_eq!(one.mode, four.mode);
        assert_eq!(one.iterations(), four.iterations());
        assert_eq!(one.history, four.history);
        assert!(one
            .slab_defects
            .iter()
            .map(|x| x.to_bits())
            .eq(four.slab_defects.iter().map(|x| x.to_bits())));
        assert_same(&one.samples, &four.samples);
        assert_eq!(one.waveform_sha256(), four.waveform_sha256());
        Ok(())
    }

    #[test]
    fn boundary_residual_falls_back_to_exact_serial_waveform() -> Result<()> {
        let cfg = PararealConfig {
            n_slabs: 4,
            coarse_steps: 1,
            fine_steps: 8,
            tol: 1e-2,
            ..plan()
        };
        // No f64 voltage makes 3 * V round to 0.9 A. Newton accepts the
        // roundoff, but it exceeds the absolute boundary tolerance.
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-3, 1e-18, 1e-6)?;
        let [input, out] = ["in", "out"].map(|s| b.node(s));
        b.current(GROUND, input, Source::Pwl(vec![(0., 0.), (cfg.t_end, 0.9)]));
        b.resistor(input, GROUND, 1. / 3.);
        b.vccs(GROUND, out, input, GROUND, 1e-3);
        b.resistor(out, GROUND, 1e3);
        b.capacitor(out, GROUND, 1e-12);
        let c = b.build()?;
        let run = run_parareal(&c, cfg)?;
        assert!(
            matches!(&run.mode, PararealMode::SequentialFallback { reason }
            if reason.contains("algebraic residual"))
        );
        assert_eq!(run.history.last().unwrap().frozen_slabs, cfg.n_slabs);
        assert_eq!(run.slab_defects, vec![0.; cfg.n_slabs]);
        let serial = reference(&c, cfg)?;
        assert_same(&run.samples, &serial);
        let mut peak = 0_f64;
        for (t, x) in serial.iter().step_by(cfg.fine_steps) {
            peak = peak.max(c.flow(*t, x)?[input.0].abs());
        }
        assert!(peak > c.current_tolerance());
        assert_eq!(run.max_algebraic_residual, peak);
        Ok(())
    }

    #[test]
    fn thermal_boundary_uses_newton_power_tolerance() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let die = b.thermal_node("die");
        b.rth(die, GROUND, 1.)?;
        let c = b.build()?;
        let certify = |rise| algebraic_residual(&c, 0., &[rise], ResidualMode::Certify);
        assert_eq!(certify(1e-10)?, 1e-10);
        assert!(certify(1e-8).is_err());
        Ok(())
    }

    #[test]
    fn stiff_rlc_noncontraction_fallback_and_exact_prefix() -> Result<()> {
        // Lightly damped LC mode plus a fast shunt RC. A single coarse
        // step spans most of a cycle, losing the phase of the fine solve.
        let c = parse_netlist(
            "Vin in 0 PWL(0 0 1n 1)\nR1 in a 3\nL1 a b 1u\nC1 b 0 1p\nR2 b x 10\nC2 x 0 100f",
        )?;
        let cfg = PararealConfig {
            t_end: 80e-9,
            coarse_steps: 1,
            max_iters: 1,
            ..plan()
        };
        let run = run_parareal(&c, cfg)?;
        println!("RLC {:?}, history={:?}", run.mode, run.history);
        assert!(
            matches!(&run.mode, PararealMode::SequentialFallback { reason } if reason.contains("max_iters"))
        );
        assert_eq!(run.iterations(), 1);
        assert!(run.history[1].max_defect > run.history[0].max_defect);
        assert!(run.history[1].max_defect > cfg.tol);
        assert_eq!(run.slab_defects, vec![0.; cfg.n_slabs]);
        assert!(run.max_algebraic_residual <= 1e-12);
        let serial = reference(&c, cfg)?;
        assert_same(&run.samples, &serial);

        // Even when the corrections amplify the oscillation, advancing
        // only the exact frontier suffices in at most N iterations.
        let full = run_parareal(
            &c,
            PararealConfig {
                max_iters: cfg.n_slabs,
                ..cfg
            },
        )?;
        assert_eq!(full.mode, PararealMode::Converged);
        assert_eq!(full.iterations(), cfg.n_slabs);
        for (k, sweep) in full.history.iter().enumerate() {
            assert_eq!(sweep.frozen_slabs, k);
            assert_eq!(sweep.fine_slabs, cfg.n_slabs - k);
        }
        assert_eq!(full.slab_defects, vec![0.; cfg.n_slabs]);
        assert_same(&full.samples, &serial);
        Ok(())
    }

    #[test]
    fn quiet_prefix_skips_all_passing_slabs() -> Result<()> {
        let c = parse_netlist("Vin in 0 PWL(0 0 8n 0 16n 1)\nR in out 1k\nC out 0 1p")?;
        let cfg = PararealConfig {
            max_iters: 16,
            ..plan()
        };
        let run = run_parareal(&c, cfg)?;
        assert_eq!(run.mode, PararealMode::Converged);
        assert_eq!(run.history[0].frozen_slabs, 8);
        assert_eq!(run.history[1].fine_slabs, 7);
        assert!(run.iterations() <= 8);
        let prefix = 8 * cfg.fine_steps;
        assert_same(&run.samples[..=prefix], &reference(&c, cfg)?[..=prefix]);
        Ok(())
    }

    #[test]
    fn invalid_mesh_and_hidden_history_fail_closed() -> Result<()> {
        let (c, _) = inverter()?;
        let p = plan();
        // The last stage is representable, but earlier indices alias.
        let aliased = PararealConfig {
            t_end: 1.,
            n_slabs: (1 << 27) - 1,
            fine_steps: (1 << 26) + 1,
            ..p
        };
        assert!(aliased.validate().is_err());
        for cfg in [
            PararealConfig { n_slabs: 0, ..p },
            PararealConfig {
                n_slabs: usize::MAX,
                ..p
            },
            PararealConfig { t_end: 0., ..p },
            PararealConfig { t_end: -1., ..p },
            PararealConfig {
                t_end: f64::NAN,
                ..p
            },
            PararealConfig { workers: 0, ..p },
            PararealConfig { tol: 0., ..p },
            PararealConfig {
                tol: f64::INFINITY,
                ..p
            },
            PararealConfig {
                coarse_steps: 0,
                ..p
            },
            PararealConfig {
                coarse_steps: 33,
                ..p
            },
            PararealConfig { fine_steps: 0, ..p },
            PararealConfig { max_iters: 0, ..p },
        ] {
            assert!(run_parareal(&c, cfg).is_err(), "{cfg:?}");
        }
        let switched =
            parse_netlist("Vin in 0 0.5\nVdd dd 0 1\nS1 dd out in 0 10 1e9 0.5 0.2\nR1 out 0 1k")?;
        let err = run_parareal(&switched, plan()).unwrap_err();
        assert!(err.to_string().contains("unsupported device"));
        Ok(())
    }
}
