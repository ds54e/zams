//! Goal-oriented refinement of a prescribed transient time grid.
//!
//! Each round starts at the same DC bias. [DwrTransientEstimator] records the
//! accepted TR-BDF2 stages, solves the discrete transpose for the requested
//! objective and pairs it with the time residual on each step. Only a certified
//! path with a sufficiently small sum of absolute indicators can succeed.
//! This is an estimate of time discretization error under converged Newton
//! solves. It does not bound modeling error or guarantee the true QoI error.
//!
//! [DwrTransientConfig::run] takes a parsed [Circuit], an initial grid in
//! seconds and a [TransientObjective]. The controller marks intervals whose
//! proposed cap is shorter than their accepted duration. Bisect each marked
//! interval once and repeat the adjoint on the new trajectory. No reference
//! solve enters mesh selection or the count of accepted steps.

use crate::adjoint::{
    dwr_estimator::{DwrCertification, DwrStepIndicator, DwrTransientEstimator},
    Measurement, TransientObjective, Uncertified,
};
use crate::dwr_controller::{DwrIntervalWeight, DwrStepController, DwrTimeBudget};
use crate::vams::{EventEvaluator, Trigger};
use crate::{
    api::AmsError, error, Circuit, CircuitBuilder, Config, Method, Node, Simulator, GAMMA, GROUND,
};
use std::{fmt, sync::Arc};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[derive(Clone, Copy, Debug)]
pub struct DwrTransientConfig {
    /// Absolute tolerance in the units of the objective.
    pub qoi_tol: f64,
    /// Includes the initial solve.
    pub max_rounds: usize,
    /// Worker budget for both the simulator and parallel residual evaluations.
    pub workers: usize,
    /// Optional independent measurement for effectivity diagnostics only.
    pub reference_qoi: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DwrRound {
    pub steps: usize,
    pub qoi_value: f64,
    /// Signed correction to add to the computed QoI.
    pub estimated_qoi_error: f64,
    /// Sum of absolute indicators used for refinement and stopping.
    pub estimated_error: f64,
}

#[derive(Debug)]
pub struct DwrTransientReport {
    pub rounds: Vec<DwrRound>,
    pub final_steps: usize,
    /// All accepted primal steps, including the initial and final meshes.
    pub total_steps_all_rounds: usize,
    /// Complete reverse adjoint sweeps across all rounds.
    pub adjoint_solves: usize,
    /// Accepted endpoints including zero and all intervening breakpoints.
    pub time_grid: Vec<f64>,
    pub indicators: Vec<DwrStepIndicator>,
    pub qoi_value: f64,
    /// Estimated correction `J_ref - J_h`, the negative sum of signed indicators.
    pub estimated_qoi_error: f64,
    /// Sum of absolute per-step pairings on the final mesh.
    pub estimated_error: f64,
    /// Signed correction divided by `J_ref - J_h`.
    /// Absent without a reference or when the ratio is undefined.
    pub signed_effectivity_index: Option<f64>,
    /// Sum of absolute indicators divided by `|J_ref - J_h|`.
    /// Absent without a reference or when the ratio is undefined.
    pub bound_ratio: Option<f64>,
    /// Lowercase SHA-256 chained across rounds, independent of workers and
    /// reference. Starting with 32 zero bytes, each round hashes the ASCII
    /// tag `zams.dwr-transient/1`, previous digest bytes, step count (u64),
    /// QoI, absolute sum and chronological (start, end, signed) triples.
    /// All numeric fields are little-endian, with f64 values encoded by bits.
    pub digest: String,
}

#[derive(Debug)]
pub enum DwrTransientError {
    /// The round limit or the simulator's time resolution prevented a further split.
    BudgetExhausted {
        rounds: usize,
        final_steps: usize,
        total_steps_all_rounds: usize,
        adjoint_solves: usize,
        estimated_error: f64,
    },
    Uncertified(Uncertified),
    Solver(AmsError),
}

impl From<AmsError> for DwrTransientError {
    fn from(e: AmsError) -> Self {
        Self::Solver(e)
    }
}

impl fmt::Display for DwrTransientError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BudgetExhausted { rounds, estimated_error, .. } => write!(
                f, "DWR budget exhausted after {rounds} rounds with estimated error {estimated_error:e}"
            ),
            Self::Uncertified(reason) => write!(f, "uncertified DWR path {reason:?}"),
            Self::Solver(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for DwrTransientError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Solver(e) => Some(e),
            _ => None,
        }
    }
}

// The adjoint recorder runs through a single stop. One-shot timer events with
// no slots or outputs request exact landings without stamping the circuit,
// changing the device state or restarting the integrator at artificial corners.
#[derive(Debug)]
struct MeshClock;

impl EventEvaluator for MeshClock {
    fn fire(&self, _: usize, _: f64, _: &[f64], _: &mut [f64]) -> crate::Result<Vec<f64>> {
        Ok(vec![])
    }
}

fn simulator(circuit: &Circuit, mesh: &[f64], config: Config) -> crate::Result<Simulator> {
    let mut c = circuit.clone();
    let mut clocks = CircuitBuilder::new();
    let timers = mesh[1..mesh.len() - 1]
        .iter()
        .map(|&start| Trigger::Timer {
            start,
            period: None,
        })
        .collect();
    clocks.bind_events(timers, vec![], vec![], Arc::new(MeshClock))?;
    c.event_bindings = clocks.event_bindings.into();
    Simulator::new(c, config, vec![], true)
}

fn resolvable(start: f64, end: f64, floor: f64) -> bool {
    let stage = start + GAMMA * (end - start);
    end - start >= floor && start < stage && stage < end
}

// A decimal user grid and a computed PULSE corner can round differently.
// Prefer the source time to a microscopic extra step at that corner.
fn initial_grid(c: &Circuit, times: &[f64], floor: f64) -> crate::Result<Vec<f64>> {
    if times.len() < 2
        || times[0] != 0.
        || times.windows(2).any(|s| !s[1].is_finite() || s[1] <= s[0])
    {
        return Err(error(
            "DWR mesh must increase from zero to a finite positive stop",
        ));
    }
    let mut mesh = times.to_vec();
    let last = mesh.len() - 1;
    for t in &mut mesh[1..last] {
        let slack = 8. * f64::EPSILON * *t;
        if let Some(knot) = c
            .next_break(*t - slack)
            .filter(|k| (*k - *t).abs() <= slack)
        {
            *t = knot;
        }
    }
    if mesh.windows(2).any(|s| !resolvable(s[0], s[1], floor)) {
        return Err(error("DWR mesh is below the simulator time resolution"));
    }
    Ok(mesh)
}

fn check_probe(c: &Circuit, goal: TransientObjective, stop: f64) -> crate::Result<()> {
    use TransientObjective::*;
    Measurement::new(goal, 0., stop, c.physical_unknowns())?;
    let voltage = |n: Node| !c.source_branch(n.0) && !c.is_osdi_flow_unknown(n.0);
    let valid = match goal {
        Terminal(node)
        | Sample { node, .. }
        | Integral { node, .. }
        | Average { node, .. }
        | Crossing { node, .. } => voltage(node),
        Differential { p, n } => voltage(p) && (n == GROUND || voltage(n)),
    };
    if !valid {
        return Err(error("DWR requires a voltage probe"));
    }
    Ok(())
}

fn refine(
    steps: &[DwrStepIndicator],
    budget: DwrTimeBudget,
    target: f64,
    floor: f64,
) -> crate::Result<Vec<f64>> {
    let longest = steps.iter().map(|s| s.end - s.start).fold(floor, f64::max);
    let controller = DwrStepController::new(budget, target, floor, longest, 1.)?;
    let mut mesh = Vec::with_capacity(steps.len() + 1);
    mesh.push(0.);
    for step in steps {
        let cap = controller
            .step_cap(step.start)
            .ok_or_else(|| error("missing DWR step cap"))?;
        if cap < step.end - step.start {
            let mid = step.start.midpoint(step.end);
            if resolvable(step.start, mid, floor) && resolvable(mid, step.end, floor) {
                mesh.push(mid);
            }
        }
        mesh.push(step.end);
    }
    Ok(mesh)
}

fn audit(
    sim: &mut Simulator,
    mesh: &[f64],
    objective: TransientObjective,
) -> Result<(DwrRound, Vec<DwrStepIndicator>, DwrTimeBudget), DwrTransientError> {
    let stop = mesh[mesh.len() - 1];
    let estimator = DwrTransientEstimator {
        workers: sim.config.osdi_workers,
    };
    let report = estimator.estimate(sim, stop, objective)?;
    let indicators = match report.certification {
        DwrCertification::Certified => report.step_contributions,
        DwrCertification::Uncertified(reason) => {
            return Err(DwrTransientError::Uncertified(reason))
        }
    };
    // Extra simulator landings are allowed. Each requested endpoint must
    // still occur exactly once, in order, on the recorded adjoint tape.
    let mut accepted = indicators.iter();
    if indicators.len() as u64 != sim.stats.accepted
        || sim.time != stop
        || mesh[1..].iter().any(|&t| !accepted.any(|s| s.end == t))
    {
        return Err(error("DWR recording missed a requested endpoint").into());
    }
    if indicators
        .iter()
        .any(|s| !resolvable(s.start, s.end, sim.config.min_step))
    {
        return Err(error("DWR step is below the simulator time resolution").into());
    }
    let budget = DwrTimeBudget::Estimated(
        indicators
            .iter()
            .map(|s| DwrIntervalWeight {
                start: s.start,
                end: s.end,
                eta: s.signed,
            })
            .collect(),
    );
    let round = DwrRound {
        steps: indicators.len(),
        qoi_value: report
            .qoi_value
            .ok_or_else(|| error("missing DWR objective"))?,
        // The estimator reports J(recorded) - J(converged).
        estimated_qoi_error: -report.estimated_qoi_error,
        estimated_error: budget.bound()?.ok_or_else(|| error("missing DWR bound"))?,
    };
    Ok((round, indicators, budget))
}

fn round_digest(prior: &[u8; 32], round: DwrRound, steps: &[DwrStepIndicator]) -> [u8; 32] {
    let mut bytes = b"zams.dwr-transient/1".to_vec();
    bytes.extend(prior);
    bytes.extend((round.steps as u64).to_le_bytes());
    bytes.extend(round.qoi_value.to_le_bytes());
    bytes.extend(round.estimated_error.to_le_bytes());
    for step in steps {
        bytes.extend(step.start.to_le_bytes());
        bytes.extend(step.end.to_le_bytes());
        bytes.extend(step.signed.to_le_bytes());
    }
    portable_sha::sha256_bytes(&bytes)
}

impl DwrTransientConfig {
    /// Solve from zero to the last mesh point in seconds. The circuit must
    /// admit a deterministic, smooth discrete adjoint without event callbacks.
    /// Interior points within roundoff of a source corner use the source time.
    /// Source corners and device limits may add endpoints. Every refinement
    /// preserves them. An uncertified path or exhausted budget returns an error.
    pub fn run(
        &self,
        circuit: &Circuit,
        initial_mesh: &[f64],
        objective: TransientObjective,
    ) -> Result<DwrTransientReport, DwrTransientError> {
        if !self.qoi_tol.is_finite()
            || self.qoi_tol <= 0.
            || self.max_rounds == 0
            || self.workers == 0
            || self.reference_qoi.is_some_and(|r| !r.is_finite())
        {
            return Err(error("invalid DWR tolerance, round budget, workers or reference").into());
        }
        if !circuit.event_bindings.is_empty()
            || !circuit.supports_adjoint()
            || !circuit.periodic_memoryless()
        {
            return Err(error("DWR requires memoryless devices without event callbacks").into());
        }
        let defaults = Config::default();
        let mut mesh = initial_grid(circuit, initial_mesh, defaults.min_step)?;
        let stop = mesh[mesh.len() - 1];
        check_probe(circuit, objective, stop)?;
        let config = Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: stop,
            max_step: stop,
            osdi_workers: self.workers,
            ..defaults
        };
        let mut rounds = vec![];
        let mut total_steps_all_rounds = 0usize;
        let mut digest = [0; 32];
        loop {
            let mut sim = simulator(circuit, &mesh, config.clone())?;
            let (round, indicators, budget) = audit(&mut sim, &mesh, objective)?;
            let DwrRound {
                steps: final_steps,
                qoi_value,
                estimated_qoi_error,
                estimated_error,
            } = round;
            total_steps_all_rounds = total_steps_all_rounds
                .checked_add(final_steps)
                .ok_or_else(|| error("DWR work count overflow"))?;
            rounds.push(round);
            // Each certified audit performs one reverse sweep over its tape.
            let adjoint_solves = rounds.len();
            digest = round_digest(&digest, round, &indicators);
            if estimated_error <= self.qoi_tol {
                let reference_error = self
                    .reference_qoi
                    .map(|r| r - qoi_value)
                    .filter(|e| e.is_finite() && *e != 0.);
                let signed_effectivity_index = reference_error
                    .map(|e| estimated_qoi_error / e)
                    .filter(|ratio| ratio.is_finite());
                let bound_ratio = reference_error
                    .map(|e| estimated_error / e.abs())
                    .filter(|ratio| ratio.is_finite());
                let time_grid = std::iter::once(0.)
                    .chain(indicators.iter().map(|s| s.end))
                    .collect();
                return Ok(DwrTransientReport {
                    rounds,
                    final_steps,
                    total_steps_all_rounds,
                    adjoint_solves,
                    time_grid,
                    indicators,
                    qoi_value,
                    estimated_qoi_error,
                    estimated_error,
                    signed_effectivity_index,
                    bound_ratio,
                    digest: portable_sha::hex(&digest),
                });
            }

            // A single bisection reduces a second-order step's total error
            // by a factor of four in the controller model. Limit the requested
            // reduction accordingly, then audit the actual refined trajectory.
            if rounds.len() < self.max_rounds {
                let target = self.qoi_tol.max(estimated_error * 0.25);
                mesh = refine(&indicators, budget, target, config.min_step)?;
                if mesh.len() > final_steps + 1 {
                    continue;
                }
            }
            return Err(DwrTransientError::BudgetExhausted {
                rounds: rounds.len(),
                final_steps,
                total_steps_all_rounds,
                adjoint_solves,
                estimated_error,
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{adjoint::TransientObjective::*, parse_netlist};

    // Binary time units align every uniform mesh exactly with the source.
    const TICK: f64 = 1. / 1_073_741_824.;
    const STOP: f64 = 64. * TICK;
    const TOL: f64 = 2e-5;

    fn detector() -> crate::Result<Circuit> {
        parse_netlist(&format!(
            "* Pulsed diode peak detector with a leaky hold capacitor
Vin in 0 PULSE(0 1.8 {delay:e} {TICK:e} {TICK:e} {TICK:e} {period:e})
Rin in a 150
D1 a out rect
Chold out 0 6p
Rleak out 0 2meg
.model rect D(is=1e-14)
.options reltol=1e-9 abstol=1e-16 vntol=1e-12",
            delay = 8. * TICK,
            period = 128. * TICK,
        ))
    }

    fn coarse() -> Vec<f64> {
        std::iter::once(0.)
            .chain((0..64).map(|k| (k as f64 + 0.5) * TICK))
            .chain([STOP])
            .collect()
    }

    fn config(workers: usize) -> DwrTransientConfig {
        DwrTransientConfig {
            qoi_tol: TOL,
            max_rounds: 16,
            workers,
            reference_qoi: None,
        }
    }

    // Direct Simulator steps with no mesh timers or adjoint. Absolute limits
    // avoid accumulated rounding for non-dyadic subdivisions of a pulse edge.
    fn uniform(c: &Circuit, per_tick: usize) -> crate::Result<(usize, f64)> {
        let n = 64 * per_tick;
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                adaptive: false,
                initial_step: STOP,
                max_step: STOP,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        for i in 1..=n {
            let end = (i as f64 / per_tick as f64) * TICK;
            let (step, _) = sim.step(end)?;
            assert_eq!(step.end, end);
            sim.recycle_step(step);
        }
        assert_eq!(sim.stats.accepted, n as u64);
        Ok((n, sim.voltage(c.node("out").unwrap())))
    }

    #[test]
    fn pulsed_diode_effectivity_and_uniform_work() -> Result<(), DwrTransientError> {
        let c = detector()?;
        let goal = Terminal(c.node("out").unwrap());
        let (reference_steps, reference) = uniform(&c, 4096)?;
        let (_, check) = uniform(&c, 2048)?;
        let mesh = coarse();
        let cfg = DwrTransientConfig {
            reference_qoi: Some(reference),
            ..config(1)
        };
        assert!((reference - check).abs() < 0.01 * cfg.qoi_tol);
        let report = cfg.run(&c, &mesh, goal)?;
        let reference_error = reference - report.qoi_value;
        let truth = reference_error.abs();
        let signed_effectivity_index = report.signed_effectivity_index.unwrap();
        let bound_ratio = report.bound_ratio.unwrap();
        assert_eq!(
            report.estimated_qoi_error,
            -report.indicators.iter().map(|s| s.signed).sum::<f64>()
        );
        assert_eq!(
            signed_effectivity_index,
            report.estimated_qoi_error / reference_error
        );
        assert_eq!(bound_ratio, report.estimated_error / truth);
        assert!(truth <= cfg.qoi_tol && report.estimated_error <= cfg.qoi_tol);
        assert_eq!(report.final_steps, report.time_grid.len() - 1);
        assert_eq!(report.final_steps, report.indicators.len());
        assert_eq!(report.adjoint_solves, report.rounds.len());
        assert_eq!(
            report.total_steps_all_rounds,
            report.rounds.iter().map(|r| r.steps).sum::<usize>()
        );
        assert_eq!(
            report.estimated_error,
            report
                .indicators
                .iter()
                .map(|s| s.signed.abs())
                .sum::<f64>()
        );
        assert!(report.rounds[0].estimated_error > cfg.qoi_tol);
        assert!(report
            .rounds
            .windows(2)
            .all(|p| p[0].steps < p[1].steps && p[0].estimated_error > cfg.qoi_tol));
        for &t in &mesh {
            assert!(report.time_grid.contains(&t));
        }
        for k in 8..=11 {
            assert!(report.time_grid.contains(&(k as f64 * TICK)));
        }
        // The slow hold after the pulse remains on the pilot grid.
        let tail = |t: &&f64| **t > 12. * TICK;
        assert!(report
            .time_grid
            .iter()
            .filter(tail)
            .eq(mesh.iter().filter(tail)));

        // Search every uniform grid aligned to all four pulse corners, from
        // one step per tick up to the first meeting the measured DWR error.
        let mut at_tol = None;
        let mut matched = None;
        for per_tick in 1..=256 {
            let (n, v) = uniform(&c, per_tick)?;
            let err = (v - reference).abs();
            if err <= cfg.qoi_tol {
                at_tol.get_or_insert((n, err));
            }
            if err <= truth {
                matched = Some((n, err));
                break;
            }
        }
        let (uniform_at_tol, tol_error) = at_tol.expect("uniform mesh meeting the tolerance");
        let (matched, matched_error) = matched.expect("uniform mesh matching DWR accuracy");
        let final_reduction = uniform_at_tol as f64 / report.final_steps as f64;
        let total_reduction = uniform_at_tol as f64 / report.total_steps_all_rounds as f64;
        eprintln!(
            "detector J_ref={reference:.12} V ({reference_steps} steps), qoi_tol={:e} V, \
             J_ref - J_h={reference_error:e} V, correction={:e} V, bound={:e} V, \
             signed_effectivity_index={signed_effectivity_index:.4}, bound_ratio={bound_ratio:.4}, \
             {} rounds, adjoint_solves={}, uniform_at_tol={uniform_at_tol} steps ({tol_error:e} V), \
             final_steps={} ({final_reduction:.2}x), total_steps_all_rounds={} ({total_reduction:.2}x), \
             uniform at matched error {matched_error:e} V uses {matched} steps",
            cfg.qoi_tol, report.estimated_qoi_error, report.estimated_error, report.rounds.len(),
            report.adjoint_solves, report.final_steps, report.total_steps_all_rounds,
        );
        assert!((0.2..=5.).contains(&signed_effectivity_index));
        assert!((0.2..=5.).contains(&bound_ratio));
        assert!(truth <= tol_error && tol_error <= cfg.qoi_tol);
        assert!(matched_error <= truth && matched_error >= 0.95 * truth);
        assert!(final_reduction >= 2.5);
        assert!(total_reduction >= 2.5);
        assert!(2 * matched >= 5 * report.final_steps);
        Ok(())
    }

    #[test]
    fn pilot_matches_the_adjoint_and_stops_at_equality() -> Result<(), DwrTransientError> {
        let c = detector()?;
        let goal = Terminal(c.node("out").unwrap());
        let h = TICK / 2.;
        let grid: Vec<_> = (0..=128).map(|i| i as f64 * h).collect();
        let cfg = Config {
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Config::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let direct = DwrTransientEstimator::default().estimate(&mut sim, STOP, goal)?;
        let bound = direct
            .step_contributions
            .iter()
            .map(|s| s.absolute)
            .sum::<f64>();
        let mut driver = DwrTransientConfig {
            qoi_tol: bound,
            max_rounds: 1,
            reference_qoi: direct.qoi_value,
            ..config(1)
        };
        let pilot = driver.run(&c, &grid, goal)?;
        assert_eq!(pilot.indicators, direct.step_contributions);
        assert_eq!(pilot.time_grid, grid);
        assert_eq!(pilot.estimated_qoi_error, -direct.estimated_qoi_error);
        assert_eq!(pilot.estimated_error, bound);
        assert_eq!(pilot.total_steps_all_rounds, 128);
        assert_eq!(pilot.adjoint_solves, 1);
        assert_eq!(pilot.signed_effectivity_index, None);
        assert_eq!(pilot.bound_ratio, None);

        // A reference opposite the predicted correction must expose a sign error.
        driver.reference_qoi = Some(pilot.qoi_value - pilot.estimated_qoi_error);
        let opposite = driver.run(&c, &grid, goal)?;
        assert!(opposite.signed_effectivity_index.unwrap() < 0.);
        assert!(opposite.bound_ratio.unwrap() > 0.);
        assert_eq!(pilot.digest, opposite.digest);

        driver.reference_qoi = None;
        let without_reference = driver.run(&c, &grid, goal)?;
        assert_eq!(without_reference.signed_effectivity_index, None);
        assert_eq!(without_reference.bound_ratio, None);
        assert_eq!(pilot.digest, without_reference.digest);

        // A signed sum would pass even though the absolute sum exceeds the goal.
        driver.qoi_tol = bound.next_down();
        assert!(direct.estimated_qoi_error.abs() <= driver.qoi_tol);
        assert!(matches!(
            driver.run(&c, &grid, goal),
            Err(DwrTransientError::BudgetExhausted { rounds: 1, .. })
        ));
        Ok(())
    }

    #[test]
    fn mos1_rlc_mesh_matches_direct_stepping_at_decimal_corners() -> Result<(), DwrTransientError> {
        let c = parse_netlist(
            "* CMOS inverter driving an RLC load
Vdd vdd 0 1.2
Vin in 0 PULSE(0 1.2 0.25n 0.5n 0.5n 0.5n 10n)
M1 x in 0 0 nf w=10u l=1u
M2 x in vdd vdd pf w=20u l=1u
Cx x 0 0.1p
R1 x lead 40
L1 lead out 1n
C1 out 0 0.32p
.model nf nmos level=1 vto=0.36 kp=200u lambda=0.03
.model pf pmos level=1 vto=-0.36 kp=100u lambda=0.03
.options reltol=1e-9 abstol=1e-16 vntol=1e-12",
        )?;
        let stop = 2e-9;
        let out = c.node("out").unwrap();
        let edge = c.next_break(0.).unwrap();
        let mut mesh: Vec<_> = (0..=64).map(|i| stop * i as f64 / 64.).collect();
        mesh[8] = edge.next_up();
        let report = config(1).run(&c, &mesh, Terminal(out))?;
        assert!(report.time_grid.contains(&edge));
        assert!(!report.time_grid.contains(&edge.next_up()));
        assert!(report.rounds.len() > 1);
        let cfg = Config {
            adaptive: false,
            initial_step: stop,
            max_step: stop,
            ..Config::default()
        };
        let mut replay = simulator(&c, &report.time_grid, cfg.clone())?;
        let mut direct = Simulator::new(c, cfg, vec![], true)?;
        for &t in &report.time_grid[1..] {
            let (recorded, _) = replay.step(stop)?;
            let (explicit, _) = direct.step(t)?;
            assert_eq!(recorded.end, t);
            assert_eq!(explicit.end, t);
            assert_eq!(recorded.stage, explicit.stage);
        }
        assert_eq!(
            replay.trajectory_digest().unwrap(),
            direct.trajectory_digest().unwrap()
        );
        assert_eq!(report.qoi_value.to_bits(), direct.voltage(out).to_bits());
        Ok(())
    }

    #[test]
    fn window_and_crossing_use_the_requested_goal() -> Result<(), DwrTransientError> {
        use crate::adjoint::CrossingDirection;
        // v(t) = t - (1 - exp(-2t))/2 on the unit ramp.
        let c = parse_netlist("Vin in 0 PWL(0 0 1 1)\nR1 in out 1\nC1 out 0 0.5")?;
        let node = c.node("out").unwrap();
        let (t1, t2) = (0.25, 0.75);
        let area = |t: f64| 0.5 * t * t - 0.5 * t - 0.25 * (-2. * t).exp();
        let crossing_time = 0.693_f64;
        let threshold = crossing_time - 0.5 * (1. - (-2. * crossing_time).exp());
        let grid: Vec<_> = (0..=16).map(|k| k as f64 / 16.).collect();
        for (objective, expected) in [
            (Average { node, t1, t2 }, (area(t2) - area(t1)) / (t2 - t1)),
            (
                Crossing {
                    node,
                    threshold,
                    direction: CrossingDirection::Rising,
                },
                crossing_time,
            ),
        ] {
            let report = config(1).run(&c, &grid, objective)?;
            eprintln!(
                "{objective:?} n={} error={:e} estimate={:e}",
                report.final_steps,
                (report.qoi_value - expected).abs(),
                report.estimated_error
            );
            assert!((report.qoi_value - expected).abs() <= TOL);
            assert!(report.estimated_error <= TOL);
            assert!(report.rounds.len() > 1);
            assert!(report
                .time_grid
                .iter()
                .copied()
                .filter(|&t| t > 0.75)
                .eq(grid.iter().copied().filter(|&t| t > 0.75)));
        }
        Ok(())
    }

    #[test]
    fn one_and_four_workers_match_bitwise() -> Result<(), DwrTransientError> {
        let c = detector()?;
        let goal = Terminal(c.node("out").unwrap());
        let run = |workers| config(workers).run(&c, &coarse(), goal);
        let one = run(1)?;
        let four = run(4)?;
        assert!(one.rounds.len() > 1);
        assert_eq!(one.digest.len(), 64);
        assert_eq!(one.digest, four.digest);
        assert_eq!(one.final_steps, four.final_steps);
        assert_eq!(one.total_steps_all_rounds, four.total_steps_all_rounds);
        assert_eq!(one.adjoint_solves, four.adjoint_solves);
        assert_eq!(one.qoi_value.to_bits(), four.qoi_value.to_bits());
        assert_eq!(
            one.estimated_qoi_error.to_bits(),
            four.estimated_qoi_error.to_bits()
        );
        assert_eq!(
            one.estimated_error.to_bits(),
            four.estimated_error.to_bits()
        );
        let bits = |r: &DwrRound| {
            (
                r.steps,
                r.qoi_value.to_bits(),
                r.estimated_qoi_error.to_bits(),
                r.estimated_error.to_bits(),
            )
        };
        assert!(one.rounds.iter().map(bits).eq(four.rounds.iter().map(bits)));
        let grid = |r: &DwrTransientReport| {
            r.time_grid
                .iter()
                .copied()
                .map(f64::to_bits)
                .collect::<Vec<_>>()
        };
        assert_eq!(grid(&one), grid(&four));
        let indicator = |s: &DwrStepIndicator| {
            (
                s.step,
                s.method,
                [s.start, s.end, s.signed, s.absolute, s.absolute_share].map(f64::to_bits),
            )
        };
        assert!(one
            .indicators
            .iter()
            .map(indicator)
            .eq(four.indicators.iter().map(indicator)));
        Ok(())
    }

    #[test]
    fn invalid_inputs_and_exhaustion_withhold_the_result() -> Result<(), DwrTransientError> {
        let c = detector()?;
        let out = c.node("out").unwrap();
        let goal = Terminal(out);
        let mesh = coarse();
        let cfg = config(1);
        let run = |options: DwrTransientConfig| options.run(&c, &mesh, goal);
        for qoi_tol in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(run(DwrTransientConfig { qoi_tol, ..cfg }).is_err());
        }
        assert!(run(DwrTransientConfig {
            max_rounds: 0,
            ..cfg
        })
        .is_err());
        assert!(run(DwrTransientConfig { workers: 0, ..cfg }).is_err());
        assert!(run(DwrTransientConfig {
            reference_qoi: Some(f64::NAN),
            ..cfg
        })
        .is_err());
        for times in [
            &[][..],
            &[0.],
            &[1., 2.],
            &[0., 0.],
            &[0., 2., 1.],
            &[0., 1., 1.0_f64.next_up()],
            &[0., f64::NAN],
            &[0., f64::INFINITY],
        ] {
            assert!(cfg.run(&c, times, goal).is_err());
        }
        for probe in [
            Terminal(Node(usize::MAX - 1)),
            Terminal(GROUND),
            Terminal(c.branch("vin").unwrap()),
            Sample {
                node: out,
                time: STOP.next_up(),
            },
            Average {
                node: out,
                t1: STOP,
                t2: STOP,
            },
        ] {
            assert!(cfg.run(&c, &mesh, probe).is_err());
        }
        let qoi_tol = 1e-20;
        let err = run(DwrTransientConfig {
            max_rounds: 2,
            qoi_tol,
            ..cfg
        })
        .unwrap_err();
        let DwrTransientError::BudgetExhausted {
            rounds,
            final_steps,
            total_steps_all_rounds,
            adjoint_solves,
            estimated_error,
        } = err
        else {
            panic!("expected exhaustion, got {err:?}")
        };
        assert_eq!(rounds, 2);
        assert_eq!(adjoint_solves, 2);
        assert!(estimated_error > qoi_tol);
        // All four pulse corners fall between requested pilot points.
        assert_eq!(total_steps_all_rounds - final_steps, mesh.len() - 1 + 4);
        Ok(())
    }

    #[test]
    fn unsupported_and_uncertified_paths_fail_closed() -> Result<(), DwrTransientError> {
        use crate::adjoint::CrossingDirection;
        let cfg = DwrTransientConfig {
            qoi_tol: 1.,
            ..config(1)
        };
        let line = parse_netlist("Vin in 0 1\nT1 in 0 out 0 Z0=50 TD=1n\nRl out 0 50")?;
        let goal = Terminal(line.node("out").unwrap());
        assert!(cfg.run(&line, &[0., STOP], goal).is_err());
        let jump =
            parse_netlist("Vin in 0 PWL(0 0 0.5n 0 0.5n 1 1n 1)\nR1 in out 1k\nC1 out 0 1p")?;
        let goal = Terminal(jump.node("out").unwrap());
        assert!(matches!(
            cfg.run(&jump, &[0., 1e-9], goal),
            Err(DwrTransientError::Uncertified(_))
        ));
        let c = detector()?;
        let goal = Crossing {
            node: c.node("out").unwrap(),
            threshold: 3.,
            direction: CrossingDirection::Rising,
        };
        assert!(matches!(
            cfg.run(&c, &coarse(), goal),
            Err(DwrTransientError::Uncertified(_))
        ));
        Ok(())
    }
}
