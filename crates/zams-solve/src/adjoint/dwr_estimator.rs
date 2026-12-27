//! Goal-oriented time discretization error on a smooth accepted trajectory.
//!
//! The sign is J(recorded) - J(converged), with the initial state fixed.
//! There is no refined primal solve. Each implicit stage tests dQ/dt + F
//! with a discrete measure (endpoint for Euler/BDF, both ends for trap).
//! Lift the transpose multipliers to a piecewise linear charge adjoint and
//! integrate the residual against the difference of the two test functions.
//! On each stage interval of duration d, the Becker–Rannacher pairing is
//!
//! ```text
//! rho_i = Q'_h(t_i) + F(t_i, x_h(t_i))                 i = left, middle, right
//! eta   = sum_i rho_i . (d b_i z(t_i) - c_i lambda)     b = (1,4,1)/6
//! ```
//!
//! Here c = (1,0,1) for trap and (0,0,1) for Euler and BDF. The mean
//! of z is the coefficient of the local charge increment in the discrete
//! adjoint. A prescribed Euler ramp and chord-based measurements also
//! require their respective source and readout corrections.
//!
//! This estimates truncation error, assuming converged nonlinear solves.
//! Certification checks for path anomalies. It provides no rigorous bound.

use super::{
    step_linearize, AdjointTape, History, Measurement, Midpoint, TransientObjective, Uncertified,
};
use crate::{error, linear, Circuit, Method, Quadratic, Result, Simulator, GAMMA};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DwrCertification {
    Certified,
    Uncertified(Uncertified),
}

#[derive(Clone, Debug, PartialEq)]
pub struct DwrStepIndicator {
    /// Zero-based index among accepted steps, including method restarts.
    pub step: usize,
    pub start: f64,
    pub end: f64,
    pub method: Method,
    /// Sum over all residual rows and implicit stages of this step.
    pub signed: f64,
    pub absolute: f64,
    /// Fraction of the sum of absolute step indicators, or zero for a zero sum.
    pub absolute_share: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct DwrReport {
    /// The measured objective. Absent when a path or crossing guard stops estimation.
    pub qoi_value: Option<f64>,
    /// Sum of signed indicators in chronological order. Zero when withheld.
    pub estimated_qoi_error: f64,
    pub step_contributions: Vec<DwrStepIndicator>,
    /// Sum of absolute row contributions over steps, largest first, then node
    /// index. Includes private potential nodes. Branch rows still enter the QoI.
    pub node_contributions: Vec<(usize, f64)>,
    pub certification: DwrCertification,
}

impl DwrReport {
    fn withheld(reason: Uncertified) -> Self {
        Self {
            qoi_value: None,
            estimated_qoi_error: 0.,
            step_contributions: vec![],
            node_contributions: vec![],
            certification: DwrCertification::Uncertified(reason),
        }
    }

    /// Largest absolute indicators, breaking ties in chronological order.
    pub fn top_steps(&self, limit: usize) -> Vec<&DwrStepIndicator> {
        let mut steps: Vec<_> = self.step_contributions.iter().collect();
        let rank = |a: &&DwrStepIndicator, b: &&DwrStepIndicator| {
            b.absolute.total_cmp(&a.absolute).then(a.step.cmp(&b.step))
        };
        if limit < steps.len() {
            steps.select_nth_unstable_by(limit, rank);
            steps.truncate(limit);
        }
        steps.sort_unstable_by(rank);
        steps
    }
}

/// Each worker samples an independent circuit workspace. The transpose
/// sweep and both report reductions have a fixed order for every budget.
#[derive(Clone, Copy, Debug)]
pub struct DwrTransientEstimator {
    pub workers: usize,
}

impl Default for DwrTransientEstimator {
    fn default() -> Self {
        Self { workers: 1 }
    }
}

impl DwrTransientEstimator {
    /// Advance to an exact strobe using the simulator's own controller. Normal
    /// LTE and device step-bound retries are excluded from the accepted grid.
    /// Nonlinear failures, ringing and unclassified retries invalidate the
    /// certificate, but leave the indicators available for diagnosis.
    pub fn estimate(
        &self,
        sim: &mut Simulator,
        stop: f64,
        objective: TransientObjective,
    ) -> Result<DwrReport> {
        let measurement = self.measurement(objective, sim.time, stop, sim.x.len())?;
        let before = sim.stats.rejection_reasons;
        let circuit = sim.circuit.clone();
        let tape = match AdjointTape::record(sim, stop) {
            Ok(tape) => tape,
            Err(crate::api::AmsError::FloatingChargeGroupAdjoint) => {
                return Ok(DwrReport::withheld(Uncertified::SingularProjection));
            }
            Err(_) if !circuit.same_devices(&sim.circuit) => {
                return Ok(DwrReport::withheld(Uncertified::PathChanged(0)));
            }
            Err(e) => return Err(e),
        };
        let mut report = self.evaluate(&tape, measurement)?;
        let after = sim.stats.rejection_reasons;
        if (before.newton, before.ringing, before.other)
            != (after.newton, after.ringing, after.other)
            && report.certification == DwrCertification::Certified
        {
            report.certification = DwrCertification::Uncertified(Uncertified::UnresolvedDecision);
        }
        Ok(report)
    }

    /// Reuse an existing full tape for another goal. The tape only records
    /// accepted stages. Use [Self::estimate] to check retry diagnostics too.
    pub fn estimate_tape(
        &self,
        tape: &AdjointTape,
        objective: TransientObjective,
    ) -> Result<DwrReport> {
        let measurement = self.measurement(
            objective,
            tape.biases[0].t,
            tape.biases.last().unwrap().t,
            tape.injectable.len(),
        )?;
        self.evaluate(tape, measurement)
    }

    fn measurement(
        &self,
        objective: TransientObjective,
        start: f64,
        stop: f64,
        n: usize,
    ) -> Result<Measurement> {
        if self.workers == 0 {
            return Err(error("DWR requires a positive worker count"));
        }
        Measurement::new(objective, start, stop, n)
    }

    fn evaluate(&self, tape: &AdjointTape, mut goal: Measurement) -> Result<DwrReport> {
        let c = &tape.circuit;
        for i in 0..tape.steps.len() {
            let step = Interval::new(tape, i);
            let (a, b) = (step.start, step.end);
            if (a == 0. && c.initial_source_jump())
                || c.before_source_jump(a, b).is_some()
                || c.after_pwl_jump(a).is_some()
            {
                return Ok(DwrReport::withheld(Uncertified::PathChanged(i)));
            }
            for sw in c.switches.iter() {
                if let Some((p, n)) = sw.discrete_control() {
                    let level = sw.threshold + if sw.on { -sw.hysteresis } else { sw.hysteresis };
                    let [l, m, r] = step
                        .x
                        .map(|x| crate::voltage(x, p) - crate::voltage(x, n) - level);
                    if Quadratic::through(l, m, r, step.middle).grazing(tape.atol) {
                        return Ok(DwrReport::withheld(Uncertified::Grazing(i)));
                    }
                }
            }
            if let TransientObjective::Crossing {
                node, threshold, ..
            } = goal.objective
            {
                if goal.crossing.is_none() {
                    let mut p = step.polynomial(node.0);
                    p.c -= threshold;
                    if p.grazing(tape.atol) {
                        return Ok(DwrReport::withheld(Uncertified::Grazing(i)));
                    }
                }
            }
            let [l, m, r] = step.x;
            if goal
                .observe(a, l, b, r, (m, tape.dense[i].0), tape.atol)
                .is_err()
            {
                // Only the crossing observer can reject an individual bracket.
                return Ok(DwrReport::withheld(Uncertified::Grazing(i)));
            }
        }
        if goal.knot_slope.is_some() {
            return Ok(DwrReport::withheld(Uncertified::Grazing(
                tape.steps.len() - 1,
            )));
        }
        if matches!(goal.objective, TransientObjective::Crossing { .. }) && goal.crossing.is_none()
        {
            return Ok(DwrReport::withheld(Uncertified::UnresolvedDecision));
        }
        let value = goal.value()?;
        let dual = Dual::solve(tape, &goal)?;
        let n = tape.injectable.len();
        let mut rows = vec![vec![0.; n]; tape.steps.len()];
        let width = rows.len().div_ceil(self.workers);
        linear::parallel_indexed_jobs(rows.chunks_mut(width), self.workers, |chunk, block| {
            dual.contract(tape, goal.objective, chunk * width, block)
        })?;
        reduce(tape, value, rows)
    }
}

fn left_index(tape: &AdjointTape, i: usize) -> usize {
    if i == 0 {
        0
    } else {
        tape.steps[i - 1].endpoint
    }
}

type Sample = (Vec<f64>, Vec<f64>);

/// Borrow the same three values as DenseStep, including the actual auxiliary
/// midpoint or limited history interpolant used by the forward controller.
struct Interval<'a> {
    start: f64,
    end: f64,
    middle: f64,
    x: [&'a [f64]; 3],
}

impl<'a> Interval<'a> {
    fn new(tape: &'a AdjointTape, i: usize) -> Self {
        let step = tape.steps[i];
        let l = &tape.biases[left_index(tape, i)];
        let r = &tape.biases[step.endpoint];
        let (middle, x) = if step.method == Method::TrBdf2 {
            (GAMMA, tape.biases[step.endpoint - 1].x.as_ref())
        } else {
            (0.5, tape.dense[i].1.as_slice())
        };
        Self {
            start: l.t,
            end: r.t,
            middle,
            x: [&l.x, x, &r.x],
        }
    }

    fn polynomial(&self, j: usize) -> Quadratic {
        let [l, m, r] = self.x;
        Quadratic::through(l[j], m[j], r[j], self.middle)
    }

    fn sample(&self, c: &Circuit, support: &[bool], u: f64) -> Result<Sample> {
        let t = self.start + u * (self.end - self.start);
        if u == self.middle {
            return c.defect_sample(t, self.x[1], support);
        }
        let x: Vec<_> = (0..support.len())
            .map(|j| self.polynomial(j).at(u))
            .collect();
        c.defect_sample(t, &x, support)
    }

    // Sample and window objectives use chords. The direct output error
    // (chord minus dense curve) is a*u*(1-u), in addition to the state error.
    fn output_defect(&self, goal: TransientObjective, row: &mut [f64]) {
        let h = self.end - self.start;
        let u = |t: f64| (t - self.start) / h;
        let bubble = |x: f64| x * (1. - x);
        match goal {
            TransientObjective::Sample { node, time } if self.start < time && time < self.end => {
                row[node.0] += self.polynomial(node.0).a * bubble(u(time));
            }
            TransientObjective::Integral { node, t1, t2 }
            | TransientObjective::Average { node, t1, t2 } => {
                let (a, b) = (self.start.max(t1), self.end.min(t2));
                if a < b {
                    let scale = if matches!(goal, TransientObjective::Average { .. }) {
                        t2 - t1
                    } else {
                        1.
                    };
                    let (l, r) = (u(a), u(b));
                    row[node.0] += self.polynomial(node.0).a
                        * ((b - a) / scale)
                        * (bubble(l) + 4. * bubble(0.5 * (l + r)) + bubble(r))
                        / 6.;
                }
            }
            _ => {}
        }
    }
}

struct Auxiliary {
    endpoint: usize,
    history: History,
    lambda: Vec<f64>,
}

struct Dual {
    lambda: Vec<Vec<f64>>,
    mean: Vec<Vec<f64>>,
    dt: Vec<f64>,
    half: Option<Auxiliary>,
}

impl Dual {
    fn solve(tape: &AdjointTape, goal: &Measurement) -> Result<Self> {
        let n = tape.injectable.len();
        let mut lambda = vec![vec![0.; n]; tape.biases.len()];
        let mut dt = vec![0.; tape.biases.len()];
        let mut half = None;
        let mut prev = None;
        for i in 0..=tape.steps.len() {
            let k = left_index(tape, i);
            let t = tape.biases[k].t;
            let next = tape.steps.get(i).map(|s| tape.biases[s.endpoint].t);
            goal.seed(prev, t, next, &mut lambda[k]);
            prev = Some(t);
            if let Some(step) = tape.steps.get(i) {
                if step.method == Method::TrBdf2 {
                    dt[k + 1] = GAMMA * step.h;
                    dt[k + 2] = (1. - GAMMA) * step.h;
                } else {
                    dt[k + 1] = step.h;
                }
            }
            // Only a crossing can seed an implicit interior state. For an
            // auxiliary half solve, pull its seed back to the left endpoint
            // and keep its own local defect out of the endpoint stencil.
            if let Some((node, weight, kind)) = goal.stage_seed(t) {
                match kind {
                    Midpoint::TrBdf2 => lambda[k + 1][node.0] = weight,
                    Midpoint::Half { alpha, flow } => {
                        let time = t + 0.5 * tape.steps[i].h;
                        let (f, q) = tape.circuit.transient_jacobians(time, &tape.dense[i].1)?;
                        let mut l = vec![0.; n];
                        l[node.0] = weight;
                        step_linearize(&f, &q, alpha, &[])?
                            .solve_transpose(&mut l, &mut vec![0.; n]);
                        if !linear::all_finite(&l) {
                            return Err(error("non-finite dense DWR adjoint"));
                        }
                        let history = History {
                            parent: k,
                            charge: alpha,
                            flow,
                        };
                        history.pullback(&tape.biases[k], &l, &mut lambda[k]);
                        half = Some(Auxiliary {
                            endpoint: k + 1,
                            history,
                            lambda: l,
                        });
                    }
                    Midpoint::Chord | Midpoint::History(_) => unreachable!(),
                }
            }
        }
        // Regroup the transpose charge stencil by increments Q_j-Q_(j-1).
        // A two-back term contributes its signed coefficient to BOTH cells,
        // once inside alpha at k and once explicitly at k-1. Thus the mean
        // is alpha_k*lambda_k - back_(k+1)*lambda_(k+1) for variable Gear2.
        // The same identity folds the BDF stage back over the TR stage.
        let mut mean = vec![vec![0.; n]; lambda.len()];
        tape.reverse(lambda.iter_mut().collect(), |k, stage, l| {
            for (dst, &v) in mean[k].iter_mut().zip(l) {
                *dst += stage.alpha * v;
            }
            for term in &stage.history {
                for cell in &mut mean[term.parent + 1..k] {
                    for (dst, &v) in cell.iter_mut().zip(l) {
                        *dst += term.charge * v;
                    }
                }
            }
        })?;
        Ok(Self {
            lambda,
            mean,
            dt,
            half,
        })
    }

    // A worker carries the preceding accepted charge across steps. This
    // must skip any intervening TR stage, even at a block boundary.
    fn contract(
        &self,
        tape: &AdjointTape,
        goal: TransientObjective,
        first: usize,
        block: &mut [Vec<f64>],
    ) -> Result<()> {
        let c = tape.circuit.worker_clone()?;
        let support = vec![true; tape.injectable.len()];
        let sample = |k: usize| {
            let b = &tape.biases[k];
            c.defect_sample(b.t, &b.x, &support)
        };
        let mut older = if first > 0 && tape.steps[first].method == Method::Gear2 {
            Some(sample(left_index(tape, first - 1))?.1)
        } else {
            None
        };
        let mut left = sample(left_index(tape, first))?;
        let mut ramp = vec![0.; support.len()];
        for (offset, row) in block.iter_mut().enumerate() {
            let i = first + offset;
            let step = Interval::new(tape, i);
            let k = tape.steps[i].endpoint;
            let right = sample(k)?;
            let mid = |u| step.sample(&c, &support, u);
            if tape.steps[i].method == Method::TrBdf2 {
                let tr = sample(k - 1)?;
                self.stage(
                    tape,
                    k - 1,
                    [&left, &mid(GAMMA * 0.5)?, &tr],
                    None,
                    &ramp,
                    row,
                );
                self.stage(
                    tape,
                    k,
                    [&tr, &mid((1. + GAMMA) * 0.5)?, &right],
                    Some(&left.1),
                    &ramp,
                    row,
                );
            } else {
                let middle = mid(0.5)?;
                let corrected = matches!(tape.dense[i].0, Midpoint::Half { flow: 0., .. })
                    && c.drivers.is_empty();
                if corrected {
                    c.euler_ramp_history(step.start, step.end, &mut ramp);
                }
                self.stage(
                    tape,
                    k,
                    [&left, &middle, &right],
                    older.as_deref(),
                    &ramp,
                    row,
                );
                if let Some(half) = self.half.as_ref().filter(|half| half.endpoint == k) {
                    let dt = 0.5 * self.dt[k];
                    if corrected {
                        ramp.fill(0.);
                        c.euler_ramp_history(step.start, step.start + dt, &mut ramp);
                    }
                    let quarter = mid(0.25)?;
                    let history = std::slice::from_ref(&half.history);
                    for (j, dst) in row.iter_mut().enumerate() {
                        let l = half.lambda[j];
                        let mean = half.history.charge * l;
                        *dst += Defect::new(
                            [&left, &quarter, &middle],
                            j,
                            dt,
                            half.history.charge,
                            history,
                            None,
                        )
                        .pair([mean; 3], l, ramp[j]);
                    }
                }
                if corrected {
                    ramp.fill(0.);
                }
            }
            step.output_defect(goal, row);
            older = Some(left.1);
            left = right;
        }
        Ok(())
    }

    fn stage(
        &self,
        tape: &AdjointTape,
        k: usize,
        samples: [&Sample; 3],
        older: Option<&[f64]>,
        ramp: &[f64],
        row: &mut [f64],
    ) {
        let stage = &tape.stages[k - 1];
        let dt = self.dt[k];
        for (j, dst) in row.iter_mut().enumerate() {
            let old = older.map(|q| q[j]);
            let defect = Defect::new(samples, j, dt, stage.alpha, &stage.history, old);
            *dst += defect.pair(self.weights(k, j, dt), self.lambda[k][j], ramp[j]);
        }
    }

    // Linear reconstruction from adjacent cell centers on the nonuniform
    // mesh. Limit the slope at a change of sign to avoid smearing a goal
    // impulse onto zero-weight intervals. Preserve each cell's mean.
    fn weights(&self, k: usize, j: usize, h: f64) -> [f64; 3] {
        let z = self.mean[k][j];
        let mut delta = 0.;
        if k > 1 && k + 1 < self.mean.len() {
            let a = (z - self.mean[k - 1][j]) * (h / (h + self.dt[k - 1]));
            let b = (self.mean[k + 1][j] - z) * (h / (h + self.dt[k + 1]));
            if a.signum() == b.signum() {
                delta = a.abs().min(b.abs()).copysign(a);
            }
        }
        [z - delta, z, z + delta]
    }
}

struct Defect {
    dt: f64,
    flow: f64,
    rho: [f64; 3],
}

impl Defect {
    // Reconstruct Q in charge space. Trap has its true dense midpoint.
    // For BDF, the right derivative is the recorded divided difference
    // through the older, left and right charges. Euler uses a chord.
    // In all cases the mean derivative is exactly the charge increment / dt.
    fn new(
        [l, m, r]: [&Sample; 3],
        j: usize,
        dt: f64,
        alpha: f64,
        history: &[History],
        old: Option<f64>,
    ) -> Self {
        let dq = r.1[j] - l.1[j];
        let rate = dq / dt;
        let flow = history[0].flow;
        let bend = if flow != 0. {
            2. * ((r.1[j] - m.1[j]) - (m.1[j] - l.1[j])) / dt
        } else if history.len() == 2 {
            (alpha - 1. / dt) * dq + history[0].charge * (l.1[j] - old.unwrap())
        } else if history[0].charge != alpha {
            // A Gear tape started inside a transient omits the fixed older
            // parent. Recover its endpoint derivative by the stage equation.
            -r.0[j] - rate
        } else {
            0.
        };
        Self {
            dt,
            flow,
            rho: [rate - bend + l.0[j], rate + m.0[j], rate + bend + r.0[j]],
        }
    }

    // Simpson moments of the enriched linear dual minus the accepted
    // stage's nodal test masses. Their coarse action is exactly lambda
    // times the discrete stage residual. Adaptive Euler can integrate
    // a prescribed current ramp exactly, shifting that residual's RHS.
    fn pair(&self, [l, m, r]: [f64; 3], lambda: f64, ramp: f64) -> f64 {
        let [a, b, c] = self.rho;
        (self.dt * l / 6. - self.flow * lambda) * a
            + (self.dt * m * (2. / 3.)) * b
            + (self.dt * r / 6. - lambda) * c
            + lambda * ramp
    }
}

fn reduce(tape: &AdjointTape, value: f64, rows: Vec<Vec<f64>>) -> Result<DwrReport> {
    let c = &tape.circuit;
    let mut scores = vec![0.; tape.injectable.len()];
    let mut steps = Vec::with_capacity(rows.len());
    let mut total = 0.;
    let mut mass = 0.;
    for (i, row) in rows.into_iter().enumerate() {
        let mut signed = 0.;
        for (sum, v) in scores.iter_mut().zip(row) {
            signed += v;
            *sum += v.abs();
        }
        let step = tape.steps[i];
        total += signed;
        mass += signed.abs();
        steps.push(DwrStepIndicator {
            step: i,
            start: tape.biases[left_index(tape, i)].t,
            end: tape.biases[step.endpoint].t,
            method: step.method,
            signed,
            absolute: signed.abs(),
            absolute_share: 0.,
        });
    }
    if !total.is_finite() || !mass.is_finite() || !linear::all_finite(&scores) {
        return Err(error("non-finite DWR contribution"));
    }
    if mass > 0. {
        for step in &mut steps {
            step.absolute_share = step.absolute / mass;
        }
    }
    let mut nodes: Vec<_> = scores
        .into_iter()
        .enumerate()
        .take(c.physical_unknowns())
        .filter(|&(i, _)| !c.source_branch(i) && !c.is_osdi_flow_unknown(i))
        .collect();
    nodes.sort_unstable_by(|(i, a), (j, b)| b.total_cmp(a).then(i.cmp(j)));
    Ok(DwrReport {
        qoi_value: Some(value),
        estimated_qoi_error: total,
        step_contributions: steps,
        node_contributions: nodes,
        certification: DwrCertification::Certified,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        adjoint::CrossingDirection, parse_netlist, CircuitBuilder, Config, Source, GROUND,
    };
    use Method::*;
    use TransientObjective::*;

    const STOP: f64 = 1e-9;
    const METHODS: [Method; 5] = [BackwardEuler, Trapezoidal, TrBdf2, Gear2, SpiceTrap];

    const RC: &str = "* RC chain
Vin in 0 PWL(0 0 1n 1)
R1 in x 1k
C1 x 0 0.4p
R2 x out 1k
C2 out 0 0.5p";

    const DIODE: &str = "* Diode clamp
Vin in 0 PWL(0 0 1n 0.9)
R1 in out 1k
C1 out 0 0.32p
D1 out 0 clamp
.model clamp D(is=1e-14)
.options reltol=1e-9 abstol=1e-16 vntol=1e-12";

    const MOS: &str = "* Two loaded CMOS inverters
Vdd vdd 0 1.2
Vin in 0 PWL(0 0 1n 1.2)
M1 x in 0 0 nf w=10u l=1u
M2 x in vdd vdd pf w=20u l=1u
C1 x 0 55f
M3 out x 0 0 nf w=10u l=1u
M4 out x vdd vdd pf w=20u l=1u
C2 out 0 65f
.model nf nmos level=1 vto=0.36 kp=200u lambda=0.03
.model pf pmos level=1 vto=-0.36 kp=100u lambda=0.03
.options reltol=1e-9 abstol=1e-16 vntol=1e-12";

    fn simulator(c: &Circuit, method: Method, h: f64, workers: usize) -> Result<Simulator> {
        Simulator::new(
            c.worker_clone()?,
            Config {
                method,
                adaptive: true,
                initial_step: h / 8.,
                max_step: h,
                rtol: 1e-2,
                atol: 1e-4,
                osdi_workers: workers,
                ..Default::default()
            },
            vec![],
            true,
        )
    }

    fn terminal(c: &Circuit, method: Method, h: f64, workers: usize) -> Result<DwrReport> {
        let mut sim = simulator(c, method, h, workers)?;
        let out = c.node("out").unwrap();
        let report = DwrTransientEstimator { workers }.estimate(&mut sim, STOP, Terminal(out))?;
        assert_eq!(report.qoi_value, Some(sim.voltage(out)));
        assert_eq!(report.step_contributions.len() as u64, sim.stats.accepted);
        assert!(report.step_contributions.iter().any(|s| s.method == method));
        assert!(report
            .step_contributions
            .iter()
            .any(|s| s.end - s.start > 1.5 * report.step_contributions[0].end));
        assert_eq!(
            report.certification,
            DwrCertification::Certified,
            "{method:?} {:?}",
            sim.stats.rejection_reasons
        );
        Ok(report)
    }

    // Subdivide actual accepted intervals, keeping their endpoints. A
    // separate TR-BDF2 simulator receives no state from the estimator.
    fn refine(
        c: &Circuit,
        report: &DwrReport,
        pieces: impl Fn(usize) -> usize,
    ) -> Result<(f64, u64)> {
        let mut sim = simulator(c, TrBdf2, STOP, 1)?;
        sim.config.adaptive = false;
        for step in &report.step_contributions {
            let count = pieces(step.step);
            for j in 1..=count {
                let t = if j == count {
                    step.end
                } else {
                    step.start + (step.end - step.start) * (j as f64 / count as f64)
                };
                sim.set_replay_step(STOP);
                let (sub, _) = sim.step(t)?;
                assert_eq!(sub.end, t);
            }
        }
        Ok((sim.voltage(c.node("out").unwrap()), sim.stats.accepted))
    }

    fn convergence(c: &Circuit, name: &str, method: Method, h: f64) -> Result<()> {
        let run = |dt| -> Result<_> {
            let report = terminal(c, method, dt, 1)?;
            let (reference, count) = refine(c, &report, |_| 16)?;
            assert_eq!(count as usize, 16 * report.step_contributions.len());
            let e = report.qoi_value.unwrap() - reference;
            let eta = report.estimated_qoi_error;
            eprintln!(
                "{name} {method:?} n={} e={e:.6e} eta={eta:.6e} I={:.5}",
                count / 16,
                eta / e
            );
            Ok((e, eta))
        };
        let (e, eta) = run(h)?;
        let (fine, estimate) = run(0.5 * h)?;
        for (truth, indicator) in [(e, eta), (fine, estimate)] {
            assert_eq!(indicator.signum(), truth.signum());
            assert!((0.5..=2.).contains(&(indicator / truth).abs()));
        }
        let order = if method == BackwardEuler { 1. } else { 2. };
        for ratio in [e / fine, eta / estimate] {
            assert!(
                (ratio.log2() - order).abs() < 0.45,
                "{name} {method:?} ratio={ratio}"
            );
        }
        Ok(())
    }

    #[test]
    fn rc_chain_effectivity_and_order() -> Result<()> {
        let c = parse_netlist(RC)?;
        for method in METHODS {
            convergence(&c, "RC", method, STOP / 48.)?;
        }
        Ok(())
    }

    #[test]
    fn lte_cutbacks_and_mixed_gear_history() -> Result<()> {
        let c = parse_netlist("Vin in 0 PWL(0 0 0.4n 0.2 1n 1)\nR1 in out 1k\nC1 out 0 0.5p")?;
        let out = c.node("out").unwrap();
        for method in [TrBdf2, Gear2] {
            // The ordinary TR controller must reject the oversized first
            // proposal. Reduced Gear pre-limits ramps and uses a TR-BDF2
            // restart on the outgoing side of the slope change.
            let config = Config {
                method,
                reduced_newton: method == Gear2,
                reduced_step_control: method == Gear2,
                initial_step: STOP / 4.,
                max_step: STOP / 4.,
                rtol: 1e-5,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let report =
                DwrTransientEstimator::default().estimate(&mut sim, STOP, Terminal(out))?;
            assert_eq!(report.certification, DwrCertification::Certified);
            assert_eq!(report.step_contributions.len() as u64, sim.stats.accepted);
            if method == Gear2 {
                assert!(report
                    .step_contributions
                    .windows(2)
                    .any(|s| s[0].method == TrBdf2 && s[1].method == Gear2));
            } else {
                assert!(sim.stats.lte_rejected > 0);
            }
            let (reference, _) = refine(&c, &report, |_| 16)?;
            let ratio = report.estimated_qoi_error / (sim.voltage(out) - reference);
            assert!((0.5..=2.).contains(&ratio), "{method:?} ratio={ratio}");
        }
        Ok(())
    }

    #[test]
    fn nonlinear_diode_effectivity_and_order() -> Result<()> {
        let c = parse_netlist(DIODE)?;
        for method in METHODS {
            convergence(&c, "diode", method, STOP / 96.)?;
        }
        Ok(())
    }

    #[test]
    fn mos1_inverter_chain_effectivity_and_order() -> Result<()> {
        let c = parse_netlist(MOS)?;
        // Resolve the second inverter's edge with both caps. On coarser
        // grids the LTE controller cuts Euler steps inside the transition.
        for method in METHODS {
            convergence(&c, "MOS1", method, STOP / 512.)?;
        }
        Ok(())
    }

    #[test]
    fn euler_corrected_current_ramp() -> Result<()> {
        let c = parse_netlist("I1 0 out PWL(0 0 1n 1m)\nR1 out 0 1k\nC1 out 0 1p")?;
        let report = terminal(&c, BackwardEuler, STOP / 64., 1)?;
        let truth = report.qoi_value.unwrap() - (-1_f64).exp();
        let ratio = report.estimated_qoi_error / truth;
        assert!((0.5..=2.).contains(&ratio), "ratio={ratio}");
        Ok(())
    }

    fn native_charge() -> Result<Circuit> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-9, 1e-16, 1e-12)?;
        let input = b.node("in");
        let out = b.node("out");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.001), (STOP, 0.005)]));
        b.resistor(input, out, 0.2);
        b.capacitor(out, GROUND, 1e-9);
        b.add_osdi_instance("quadratic", &[], &[], &[], &[out, GROUND], 27.)?;
        b.build()
    }

    #[test]
    fn osdi_nonlinear_charge_effectivity_and_order() -> Result<()> {
        convergence(&native_charge()?, "OSDI", TrBdf2, STOP / 48.)
    }

    #[test]
    fn refine_only_dwr_culprits() -> Result<()> {
        let c = parse_netlist(
            "* Separated fast and slow edges
Vin in 0 PWL(0 0 0.25n 0.2 0.85n 0.2 1n 1)
R1 in out 1k
C1 out 0 40f
V2 other 0 PWL(0 0 1n 10)
R2 other decoy 1k
C2 decoy 0 1p",
        )?;
        let report = terminal(&c, TrBdf2, STOP / 80., 1)?;
        let steps = &report.step_contributions;
        let n = steps.len();
        assert_eq!(report.node_contributions[0].0, c.node("out").unwrap().0);
        assert!(report
            .node_contributions
            .contains(&(c.node("decoy").unwrap().0, 0.)));
        assert!((steps.iter().map(|s| s.absolute_share).sum::<f64>() - 1.).abs() < 1e-13);
        assert_eq!(
            report.estimated_qoi_error,
            steps.iter().map(|s| s.signed).sum::<f64>()
        );
        let top = report.top_steps(n / 4);
        let mut marked = vec![false; n];
        for s in top {
            marked[s.step] = true;
        }
        let (reference, _) = refine(&c, &report, |_| 16)?;
        let (uniform, uniform_steps) = refine(&c, &report, |_| 2)?;
        let (local, local_steps) = refine(&c, &report, |i| if marked[i] { 4 } else { 1 })?;
        let a = (local - reference).abs();
        let b = (uniform - reference).abs();
        eprintln!("targeted {local_steps} steps error={a:.5e}, uniform {uniform_steps} steps error={b:.5e}");
        assert!(local_steps < uniform_steps && a < 0.5 * b);
        Ok(())
    }

    fn bits(r: &DwrReport) -> Vec<u64> {
        let mut words = vec![
            r.estimated_qoi_error.to_bits(),
            r.qoi_value.unwrap().to_bits(),
        ];
        for s in &r.step_contributions {
            words.extend([
                s.step as u64,
                s.method as u64,
                s.start.to_bits(),
                s.end.to_bits(),
                s.signed.to_bits(),
                s.absolute.to_bits(),
                s.absolute_share.to_bits(),
            ]);
        }
        for &(i, v) in &r.node_contributions {
            words.extend([i as u64, v.to_bits()]);
        }
        words
    }

    #[test]
    fn adaptive_one_and_four_workers_zero_ulp() -> Result<()> {
        for c in [parse_netlist(MOS)?, native_charge()?] {
            for method in METHODS {
                let run = |workers| terminal(&c, method, STOP / 128., workers);
                assert_eq!(bits(&run(1)?), bits(&run(4)?), "{method:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn window_and_crossing_on_one_tape() -> Result<()> {
        let c = parse_netlist("Vin in 0 PWL(0 0 1n 1)\nR1 in out 1k\nC1 out 0 0.5p")?;
        let node = c.node("out").unwrap();
        let exact = |u: f64| u - 0.5 * (1. - (-2. * u).exp());
        let area = |u: f64| 0.5 * u * u - 0.5 * u - 0.25 * (-2. * u).exp();
        let (a, b) = (0.117, 0.862);
        let goals = [
            (
                Average {
                    node,
                    t1: a * STOP,
                    t2: b * STOP,
                },
                (area(b) - area(a)) / (b - a),
            ),
            (
                Crossing {
                    node,
                    threshold: exact(b),
                    direction: CrossingDirection::Rising,
                },
                b * STOP,
            ),
        ];
        for method in METHODS {
            let mut sim = simulator(&c, method, STOP / 64., 1)?;
            let tape = AdjointTape::record(&mut sim, STOP)?;
            for (goal, reference) in goals {
                let report = DwrTransientEstimator::default().estimate_tape(&tape, goal)?;
                let value = tape.objective_gradient(goal, &[], 1)?.0;
                assert_eq!(report.qoi_value, Some(value));
                let effectivity = report.estimated_qoi_error / (value - reference);
                eprintln!("{method:?} {goal:?} I={effectivity}");
                assert!((0.5..=2.).contains(&effectivity));
            }
        }
        Ok(())
    }

    #[test]
    fn withhold_grazing_and_path_changes() -> Result<()> {
        let c = parse_netlist("R1 out 0 1k\nC1 out 0 1p")?;
        let mut sim = simulator(&c, TrBdf2, STOP / 8., 1)?;
        let goal = Crossing {
            node: c.node("out").unwrap(),
            threshold: 0.,
            direction: CrossingDirection::Either,
        };
        let r = DwrTransientEstimator::default().estimate(&mut sim, STOP, goal)?;
        assert_eq!(
            r.certification,
            DwrCertification::Uncertified(Uncertified::Grazing(0))
        );
        assert!(r.step_contributions.is_empty());
        let c = parse_netlist("Vin in 0 PWL(0 0 0.5n 0 0.5n 1 1n 1)\nR1 in out 1k\nC1 out 0 1p")?;
        let mut sim = simulator(&c, TrBdf2, STOP / 8., 1)?;
        let r = DwrTransientEstimator::default().estimate(
            &mut sim,
            STOP,
            Terminal(c.node("out").unwrap()),
        )?;
        assert!(matches!(
            r.certification,
            DwrCertification::Uncertified(Uncertified::PathChanged(_))
        ));
        assert!(r.node_contributions.is_empty());
        Ok(())
    }

    #[test]
    fn rejected_singular_gear_trial_is_not_an_indicator() -> Result<()> {
        // At h = h_prev = 1 the BDF coefficient cancels the conductance.
        // Euler startup and the shorter, retried Gear step are nonsingular.
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        b.vccs(x, GROUND, x, GROUND, -1.5);
        b.capacitor(x, GROUND, 1.);
        let config = Config {
            method: Gear2,
            backend: linear::Backend::Sparse,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let report = DwrTransientEstimator::default().estimate(&mut sim, 2., Terminal(x))?;
        assert_eq!(sim.stats.rejection_reasons.newton, 1);
        assert_eq!(
            report.certification,
            DwrCertification::Uncertified(Uncertified::UnresolvedDecision)
        );
        assert_eq!(report.step_contributions.len() as u64, sim.stats.accepted);
        assert!(report
            .step_contributions
            .iter()
            .all(|s| s.absolute_share == 0.));
        Ok(())
    }
}
