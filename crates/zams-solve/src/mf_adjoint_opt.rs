//! Adjoint-corrected multi-fidelity trust regions for circuit sizing.
//!
//! At each accepted center, match the HF value and gradient of every scalar
//! by adding the affine Taylor polynomial of HF minus LF to the cheap model.
//! An optional quadratic fits accepted objective discrepancy secants. This
//! is a first-order consistent model in the sense of Alexandrov, Dennis,
//! Lewis and Torczon. On a smooth branch with Lipschitz gradients and
//! bounded model curvature the remaining value error is O(radius²).
//!
//! Use scaled design variables and responses. The dense SQP solves are
//! intended for modest numbers of sizing variables. Only true HF merit
//! reductions can advance the center. A KKT certificate is local to the
//! measured branch of a nonlinear circuit. Neither feasibility nor a
//! unique global minimum can be assumed for arbitrary callbacks.

use crate::{error, linear::all_finite, BranchPool, Result};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// One scalar observable and its adjoint in the supplied design coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct Response {
    pub value: f64,
    pub gradient: Vec<f64>,
}

/// One circuit solve. Each inequality is feasible at a value of zero or less.
#[derive(Clone, Debug, PartialEq)]
pub struct Evaluation {
    pub objective: Response,
    pub constraints: Vec<Response>,
}

/// Budgets are per start. One HF evaluation includes all adjoints at that design.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Infinity-norm radius in design coordinates.
    pub initial_radius: f64,
    /// Upper bound on the true KKT residual. Inequalities must also be
    /// nonpositive, including when their violation is below this tolerance.
    pub tolerance: f64,
    /// Includes the initial solve and rejected trials.
    pub max_hf_evals: usize,
    /// Maximum SQP iterations per corrected subproblem.
    pub max_inner_iterations: usize,
    /// Fit objective discrepancy curvature on accepted steps. When disabled
    /// all corrections are affine.
    pub discrepancy_bfgs: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            initial_radius: 1.,
            tolerance: 1e-7,
            max_hf_evals: 100,
            max_inner_iterations: 60,
            discrepancy_bfgs: true,
        }
    }
}

/// One verification, including unsuccessful trials. Reductions use the same
/// exact L1 penalty on both levels.
#[derive(Clone, Debug, PartialEq)]
pub struct Verification {
    pub radius: f64,
    pub step_norm: f64,
    pub penalty: f64,
    pub predicted: f64,
    pub actual: f64,
    pub ratio: f64,
    pub accepted: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Optimum {
    pub x: Vec<f64>,
    pub high: Evaluation,
    pub multipliers: Vec<f64>,
    /// Maximum of box-projected Lagrangian stationarity and complementarity.
    pub kkt_residual: f64,
    pub hf_evals: usize,
    pub lf_evals: usize,
    pub trials: Vec<Verification>,
}

/// The lowest feasible HF objective wins with ties broken by start index.
#[derive(Clone, Debug, PartialEq)]
pub struct Portfolio {
    pub runs: Vec<Optimum>,
    pub winner: usize,
    pub hf_evals: usize,
    pub lf_evals: usize,
    /// SHA-256 over the indexed starts, results and verification traces in
    /// little-endian binary order. Includes all floating-point bits.
    pub sha256: String,
}

type Bounds = [(f64, f64)];
type Dense = Vec<Vec<f64>>;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

fn norm(v: &[f64]) -> f64 {
    v.iter().fold(0., |r, x| r.max(x.abs()))
}

impl Evaluation {
    fn rows(&self) -> impl Iterator<Item = &Response> {
        std::iter::once(&self.objective).chain(&self.constraints)
    }

    fn check(&self, n: usize, m: usize) -> Result<()> {
        if self.constraints.len() != m
            || self
                .rows()
                .any(|r| r.gradient.len() != n || !r.value.is_finite() || !all_finite(&r.gradient))
        {
            return Err(error(
                "invalid circuit response dimensions or non-finite value",
            ));
        }
        Ok(())
    }

    fn violation(&self) -> f64 {
        self.constraints.iter().map(|r| r.value.max(0.)).sum()
    }

    fn reduction(&self, trial: &Self, penalty: f64) -> Result<f64> {
        let reduction = self.objective.value - trial.objective.value
            + penalty * (self.violation() - trial.violation());
        if !reduction.is_finite() {
            return Err(error("non-finite merit reduction"));
        }
        Ok(reduction)
    }

    fn lagrangian(&self, multipliers: &[f64]) -> Vec<f64> {
        let mut g = self.objective.gradient.clone();
        for (c, l) in self.constraints.iter().zip(multipliers) {
            for (v, a) in g.iter_mut().zip(&c.gradient) {
                *v += l * a;
            }
        }
        g
    }
}

fn diagonal(n: usize, scale: f64) -> Dense {
    let mut h = vec![vec![0.; n]; n];
    for (i, row) in h.iter_mut().enumerate() {
        row[i] = scale;
    }
    h
}

fn product(h: &Dense, s: &[f64]) -> Vec<f64> {
    h.iter().map(|row| dot(row, s)).collect()
}

// Direct Hessian form. Powell damping keeps sᵀy >= 0.2 sᵀHs, with
// H_new s = y exactly (up to rounding) on undamped updates.
fn bfgs(h: &mut Dense, s: &[f64], mut y: Vec<f64>) -> Result<()> {
    let hs = product(h, s);
    let shs = dot(s, &hs);
    let sy = dot(s, &y);
    if !shs.is_finite() || !sy.is_finite() {
        return Err(error("non-finite BFGS curvature"));
    }
    if shs <= 0. {
        return Ok(());
    }
    if sy < 0.2 * shs {
        let theta = 0.8 * shs / (shs - sy);
        for (v, b) in y.iter_mut().zip(&hs) {
            *v = theta * *v + (1. - theta) * b;
        }
    }
    let sy = dot(s, &y);
    for (i, row) in h.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v += y[i] * y[j] / sy - hs[i] * hs[j] / shs;
        }
        if !all_finite(row) {
            return Err(error("non-finite BFGS update"));
        }
    }
    Ok(())
}

#[derive(Clone)]
struct Point {
    x: Vec<f64>,
    eval: Evaluation,
}

// Unlike the SQP metric, discrepancy curvature can be negative. Fit a
// positive metric to the signed discrepancy picked by the first secant.
struct Curvature {
    sign: f64,
    h: Dense,
}

impl Curvature {
    fn update(model: &mut Option<Self>, s: &[f64], mut y: Vec<f64>) -> Result<()> {
        let sy = dot(s, &y);
        if sy == 0. || dot(s, s) == 0. {
            return Ok(());
        }
        // Leave weak isotropic curvature orthogonal to the first step.
        // Most design axes may already be well modeled by the LF circuit.
        let b = model.get_or_insert_with(|| Self {
            sign: sy.signum(),
            h: diagonal(s.len(), 0.1 * sy.abs() / dot(s, s)),
        });
        y.iter_mut().for_each(|v| *v *= b.sign);
        bfgs(&mut b.h, s, y)
    }
}

fn discrepancy(hi: &Evaluation, lo: &Evaluation) -> Vec<f64> {
    difference(&hi.objective.gradient, &lo.objective.gradient)
}

fn corrected(
    center: &Point,
    low: &Evaluation,
    b: Option<&Curvature>,
    x: &[f64],
    raw: &Evaluation,
) -> Result<Evaluation> {
    let step = difference(x, &center.x);
    // Difference the LF responses first to avoid cancellation of a small
    // HF anchor against a large absolute LF offset.
    let mut eval = raw.clone();
    for ((r, a), h) in std::iter::once(&mut eval.objective)
        .chain(&mut eval.constraints)
        .zip(low.rows())
        .zip(center.eval.rows())
    {
        let slope = difference(&h.gradient, &a.gradient);
        r.value = h.value + ((r.value - a.value) + dot(&slope, &step));
        for ((g, l), high) in r.gradient.iter_mut().zip(&a.gradient).zip(&h.gradient) {
            *g = high + (*g - l);
        }
    }
    if let Some(b) = b {
        let bs = product(&b.h, &step);
        eval.objective.value += 0.5 * b.sign * dot(&step, &bs);
        for (v, h) in eval.objective.gradient.iter_mut().zip(bs) {
            *v += b.sign * h;
        }
    }
    eval.check(x.len(), low.constraints.len())?;
    Ok(eval)
}

fn inverse(h: &Dense) -> Result<Dense> {
    use crate::linear::{Backend, LinearLu, Matrix};
    let mut matrix = Matrix::new(h.len());
    for (i, row) in h.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            matrix.add(i, j, v);
        }
    }
    let mut lu = LinearLu::factor(&matrix, &Backend::Auto, 1)?;
    let mut inv = diagonal(h.len(), 1.);
    for row in &mut inv {
        *row = lu.solve(row)?;
    }
    Ok(inv)
}

struct Direction {
    step: Vec<f64>,
    lambda: Vec<f64>,
}

// Hildreth dual coordinate ascent on the elastic SQP subproblem
//   min gᵀs + sᵀHs/2 + penalty * sum [c + As]₊
// with hard box constraints. The L1 slacks give a finite upper limit
// on each inequality multiplier, even for inconsistent linearizations.
fn direction(
    p: &Point,
    bounds: &Bounds,
    inv: &Dense,
    penalty: f64,
    margin: f64,
) -> Result<Direction> {
    let n = p.x.len();
    let mut step = product(inv, &p.eval.objective.gradient);
    step.iter_mut().for_each(|v| *v = -*v);
    let mut lambda = vec![0.; p.eval.constraints.len()];
    let mut bound_dual = vec![0.; n];
    let normals: Vec<_> = p
        .eval
        .constraints
        .iter()
        .map(|r| {
            let v = product(inv, &r.gradient);
            let d = dot(&v, &r.gradient);
            (v, d)
        })
        .collect();
    if !all_finite(&step)
        || normals
            .iter()
            .any(|(v, d)| !all_finite(v) || !d.is_finite() || *d < 0.)
        || inv.iter().enumerate().any(|(i, row)| row[i] <= 0.)
    {
        return Err(error("invalid SQP metric or gradient"));
    }
    for _ in 0..512 {
        let mut change = 0_f64;
        for ((r, l), (v, d)) in p.eval.constraints.iter().zip(&mut lambda).zip(&normals) {
            if *d == 0. {
                continue;
            }
            let slack = r.value + margin + dot(&r.gradient, &step);
            // Project the increment directly. Subtracting two large duals
            // can erase the last correction needed for primal feasibility.
            let delta = (slack / d).clamp(-*l, penalty - *l);
            *l += delta;
            if !l.is_finite() {
                return Err(error("non-finite SQP multiplier"));
            }
            for (s, a) in step.iter_mut().zip(v) {
                *s -= delta * a;
            }
            change = change.max(delta.abs() * norm(v));
        }
        // A single signed dual represents the two faces of a box coordinate.
        for (i, &(lo, hi)) in bounds.iter().enumerate() {
            let v = step[i] + bound_dual[i] * inv[i][i];
            let clipped = v.clamp(lo - p.x[i], hi - p.x[i]);
            let delta = (step[i] - clipped) / inv[i][i];
            bound_dual[i] += delta;
            for (s, a) in step.iter_mut().zip(&inv[i]) {
                *s -= delta * a;
            }
            change = change.max(delta.abs() * norm(&inv[i]));
        }
        if change <= 8. * f64::EPSILON * (1. + norm(&step)) {
            break;
        }
    }
    if !all_finite(&step) || !all_finite(&lambda) {
        return Err(error("non-finite SQP direction"));
    }
    for ((s, x), (lo, hi)) in step.iter_mut().zip(&p.x).zip(bounds) {
        *s = s.clamp(lo - x, hi - x);
    }
    Ok(Direction { step, lambda })
}

impl Point {
    fn trust_box(&self, bounds: &Bounds, radius: f64) -> Vec<(f64, f64)> {
        self.x
            .iter()
            .zip(bounds)
            .map(|(&x, &(lo, hi))| {
                let mut l = lo.max(x - radius);
                let mut u = hi.min(x + radius);
                // Round outward sums back inside the stated step limit.
                if x - l > radius {
                    l = l.next_up();
                }
                if u - x > radius {
                    u = u.next_down();
                }
                (l, u)
            })
            .collect()
    }

    // Use the unit-metric projection only to estimate nonnegative duals.
    // Recompute the certificate from the supplied responses, independently
    // of QP accuracy, the current trust box, BFGS and the penalty weight.
    fn certificate(&self, bounds: &Bounds, tol: f64) -> Result<Option<(f64, Vec<f64>)>> {
        if self.eval.violation() > 0. {
            return Ok(None);
        }
        let unit = diagonal(self.x.len(), 1.);
        let lambda = direction(self, bounds, &unit, f64::INFINITY, 0.)?.lambda;
        let g = self.eval.lagrangian(&lambda);
        if !all_finite(&g) {
            return Err(error("non-finite Lagrangian gradient"));
        }
        let mut residual = 0_f64;
        for ((v, x), (lo, hi)) in g.iter().zip(&self.x).zip(bounds) {
            // x - project(x - g), avoiding the subtractive round trip.
            residual = residual.max(v.clamp(x - hi, x - lo).abs());
        }
        for (c, l) in self.eval.constraints.iter().zip(&lambda) {
            residual = residual.max((l * c.value).abs());
        }
        Ok((residual <= tol).then_some((residual, lambda)))
    }

    fn linear_violation(&self, step: &[f64]) -> f64 {
        self.eval
            .constraints
            .iter()
            .map(|r| (r.value + dot(&r.gradient, step)).max(0.))
            .sum()
    }
}

// One SQP driver for the corrected subproblem and the single-fidelity
// reference. Carry the accepted raw response alongside its correction so
// recentering never repeats a circuit solve.
fn sqp<T>(
    center: &Point,
    bounds: &Bounds,
    penalty: &mut f64,
    tol: f64,
    iterations: usize,
    mut evaluate: impl FnMut(&[f64]) -> Result<(Evaluation, T)>,
) -> Result<Option<(Point, T)>> {
    let n = center.x.len();
    // The first step is the unit-metric projected gradient with elastic
    // linearized inequalities. Later BFGS steps must also pass Armijo.
    let mut h = diagonal(n, 1.);
    let mut last = None;
    for k in 0..iterations {
        let p = last.as_ref().map_or(center, |(p, _)| p);
        if k != 0 && p.certificate(bounds, tol)?.is_some() {
            break;
        }
        let inv = if k == 0 { h.clone() } else { inverse(&h)? };
        // A few ulps of inward slack avoid repeated tiny positive violations
        // at a floating-point boundary. The HF check itself has no slack.
        let margin = (8. * f64::EPSILON).min(0.01 * tol / *penalty);
        let mut d = direction(p, bounds, &inv, *penalty, margin)?;
        let mut violation = p.linear_violation(&d.step);
        // Require at least a fraction of the feasibility improvement of
        // a pure restoration step. A large objective gradient can pin both
        // the first and several subsequent QPs to the wrong box face.
        let current = p.eval.violation();
        let mut target = current;
        if norm(&d.lambda) >= *penalty && violation > margin && current > 0. {
            let mut restoration = p.clone();
            restoration.eval.objective.gradient.fill(0.);
            let normal = direction(&restoration, bounds, &inv, *penalty, 0.)?;
            target -= 0.1 * (current - p.linear_violation(&normal.step)).max(0.);
        }
        while norm(&d.lambda) >= *penalty && violation > target + margin {
            let larger = *penalty * 4.;
            if !larger.is_finite() {
                return Err(error("SQP penalty overflow"));
            }
            *penalty = larger;
            d = direction(p, bounds, &inv, larger, margin)?;
            violation = p.linear_violation(&d.step);
        }
        let predicted =
            *penalty * (p.eval.violation() - violation) - dot(&p.eval.objective.gradient, &d.step);
        if !predicted.is_finite() {
            return Err(error("non-finite SQP prediction"));
        }
        if predicted <= 0. {
            break;
        }
        let mut accepted = None;
        let mut alpha = 1.;
        for _ in 0..40 {
            let x: Vec<_> =
                p.x.iter()
                    .zip(&d.step)
                    .zip(bounds)
                    .map(|((&x, s), &(lo, hi))| (x + alpha * s).clamp(lo, hi))
                    .collect();
            if x == p.x {
                break;
            }
            let (eval, payload) = evaluate(&x)?;
            eval.check(n, center.eval.constraints.len())?;
            if p.eval.reduction(&eval, *penalty)? >= 1e-4 * alpha * predicted {
                accepted = Some((Point { x, eval }, payload));
                break;
            }
            alpha *= 0.5;
        }
        let Some((trial, payload)) = accepted else {
            break;
        };
        let s = difference(&trial.x, &p.x);
        let y = difference(
            &trial.eval.lagrangian(&d.lambda),
            &p.eval.lagrangian(&d.lambda),
        );
        if k == 0 && dot(&s, &y) > 0. {
            h = diagonal(n, (dot(&y, &y) / dot(&s, &y)).clamp(1e-10, 1e10));
        }
        bfgs(&mut h, &s, y)?;
        last = Some((trial, payload));
    }
    Ok(last)
}

impl Options {
    fn validate(&self, bounds: &Bounds, x: &[f64]) -> Result<()> {
        if self.max_hf_evals == 0
            || self.max_inner_iterations == 0
            || !self.initial_radius.is_finite()
            || self.initial_radius <= 0.
            || !self.tolerance.is_finite()
            || self.tolerance <= 0.
        {
            return Err(error("invalid trust-region radius, tolerance or budget"));
        }
        if x.is_empty()
            || x.len() != bounds.len()
            || x.iter()
                .zip(bounds)
                .any(|(&v, &(l, u))| l >= u || !(u - l).is_finite() || !(l..=u).contains(&v))
        {
            return Err(error("invalid sizing bounds or starting point"));
        }
        Ok(())
    }

    /// Minimize a smooth objective subject to box bounds and inequalities.
    /// Supply finite (lower, upper) pairs, one per coordinate, and an
    /// in-box start. Use the same coordinates and constraint order in both
    /// callbacks. Each returns a complete value and gradient evaluation.
    /// A successful return always carries a feasible HF KKT certificate.
    /// Exhaustion, stagnation and simulation failures are errors.
    pub fn minimize(
        &self,
        bounds: &[(f64, f64)],
        start: &[f64],
        mut high: impl FnMut(&[f64]) -> Result<Evaluation>,
        mut low: impl FnMut(&[f64]) -> Result<Evaluation>,
    ) -> Result<Optimum> {
        self.validate(bounds, start)?;
        let mut center = Point {
            x: start.to_vec(),
            eval: high(start)?,
        };
        let m = center.eval.constraints.len();
        center.eval.check(start.len(), m)?;
        let mut lf_evals = 0;
        let mut cheap = |x: &[f64]| -> Result<Evaluation> {
            lf_evals += 1;
            let response = low(x)?;
            response.check(start.len(), m)?;
            Ok(response)
        };
        let mut anchor = cheap(start)?;
        let mut trials = Vec::new();
        let mut curvature = None;
        let mut penalty = 1.;
        let diameter = bounds.iter().map(|(l, u)| u - l).fold(0., f64::max);
        let mut radius = self.initial_radius.min(diameter);
        loop {
            let hf_evals = trials.len() + 1;
            if let Some((kkt_residual, multipliers)) = center.certificate(bounds, self.tolerance)? {
                return Ok(Optimum {
                    x: center.x,
                    high: center.eval,
                    kkt_residual,
                    multipliers,
                    hf_evals,
                    lf_evals,
                    trials,
                });
            }
            if hf_evals >= self.max_hf_evals {
                return Err(error("HF budget exhausted before feasible KKT convergence"));
            }
            let trust = center.trust_box(bounds, radius);
            if trust.iter().all(|(l, u)| l == u) {
                return Err(error(
                    "trust region stalled before feasible KKT convergence",
                ));
            }
            let candidate = sqp(
                &center,
                &trust,
                &mut penalty,
                0.1 * self.tolerance,
                self.max_inner_iterations,
                |x| {
                    let raw = cheap(x)?;
                    let eval = corrected(&center, &anchor, curvature.as_ref(), x, &raw)?;
                    Ok((eval, raw))
                },
            )?;
            let Some((trial, raw)) = candidate else {
                radius *= 0.25;
                continue;
            };
            let predicted = center.eval.reduction(&trial.eval, penalty)?;
            if predicted <= 0. {
                radius *= 0.25;
                continue;
            }
            // Only this verification crosses the fidelity boundary.
            let verified = high(&trial.x)?;
            verified.check(start.len(), m)?;
            let actual = center.eval.reduction(&verified, penalty)?;
            let ratio = actual / predicted;
            if !ratio.is_finite() {
                return Err(error("non-finite trust-region ratio"));
            }
            let s = difference(&trial.x, &center.x);
            let step_norm = norm(&s);
            let accepted = ratio >= 0.1;
            trials.push(Verification {
                radius,
                step_norm,
                penalty,
                predicted,
                actual,
                ratio,
                accepted,
            });
            if ratio < 0.25 {
                radius = 0.25 * step_norm;
            } else if ratio >= 0.75 && step_norm >= 0.8 * radius {
                radius = (2. * radius).min(diameter);
            }
            if accepted {
                if self.discrepancy_bfgs {
                    let y = difference(
                        &discrepancy(&verified, &raw),
                        &discrepancy(&center.eval, &anchor),
                    );
                    Curvature::update(&mut curvature, &s, y)?;
                }
                center = Point {
                    x: trial.x,
                    eval: verified,
                };
                anchor = raw;
            }
        }
    }

    /// Independent deterministic starts. Callbacks must depend only on x.
    /// A failure at any start aborts the portfolio.
    pub fn portfolio(
        &self,
        bounds: &[(f64, f64)],
        starts: &[Vec<f64>],
        workers: usize,
        high: impl Fn(&[f64]) -> Result<Evaluation> + Sync,
        low: impl Fn(&[f64]) -> Result<Evaluation> + Sync,
    ) -> Result<Portfolio> {
        if starts.is_empty() {
            return Err(error("empty sizing portfolio"));
        }
        for start in starts {
            self.validate(bounds, start)?;
        }
        let runs = BranchPool::map_sweep(
            starts.len(),
            workers,
            || Ok(()),
            |_, i| self.minimize(bounds, &starts[i], &high, &low),
        )?;
        let mut winner = 0;
        let mut bytes = b"zams.mf_adjoint_opt/1".to_vec();
        let mut hf_evals = 0;
        let mut lf_evals = 0;
        for (i, run) in runs.iter().enumerate() {
            if run.high.constraints.len() != runs[0].high.constraints.len() {
                return Err(error("inconsistent constraint count across starts"));
            }
            if run.high.objective.value < runs[winner].high.objective.value {
                winner = i;
            }
            hf_evals += run.hf_evals;
            lf_evals += run.lf_evals;
            for k in [
                i,
                run.x.len(),
                run.high.constraints.len(),
                run.hf_evals,
                run.lf_evals,
            ] {
                bytes.extend((k as u64).to_le_bytes());
            }
            for v in starts[i]
                .iter()
                .chain(&run.x)
                .chain(&run.multipliers)
                .chain([&run.kkt_residual])
            {
                bytes.extend(v.to_le_bytes());
            }
            for row in run.high.rows() {
                bytes.extend(row.value.to_le_bytes());
                for g in &row.gradient {
                    bytes.extend(g.to_le_bytes());
                }
            }
            for t in &run.trials {
                for v in [
                    t.radius,
                    t.step_norm,
                    t.penalty,
                    t.predicted,
                    t.actual,
                    t.ratio,
                ] {
                    bytes.extend(v.to_le_bytes());
                }
                bytes.push(u8::from(t.accepted));
            }
        }
        bytes.extend((winner as u64).to_le_bytes());
        let sha256 = portable_sha::hex(&portable_sha::sha256_bytes(&bytes));
        Ok(Portfolio {
            runs,
            winner,
            hf_evals,
            lf_evals,
            sha256,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        adjoint::{AdjointTape, TransientObjective, TransientParameter},
        CircuitBuilder, Config, Mos1, MosType, Simulator, Source, GROUND,
    };

    fn target(x: &[f64]) -> Result<Evaluation> {
        let u = x[0] - 3.;
        let v = x[1] - 2.;
        Ok(Evaluation {
            objective: Response {
                value: 0.5 * (u * u + v * v),
                gradient: vec![u, v],
            },
            constraints: vec![Response {
                value: x[0] + x[1] - 1.,
                gradient: vec![1., 1.],
            }],
        })
    }

    fn misleading(x: &[f64]) -> Result<Evaluation> {
        let (u, v) = (x[0], x[1]);
        Ok(Evaluation {
            objective: Response {
                value: 10. - 2. * u * u - 5. * v * v + 5. * u,
                gradient: vec![5. - 4. * u, -10. * v],
            },
            constraints: vec![Response {
                value: 7. - 2. * u - 3. * v,
                gradient: vec![-2., -3.],
            }],
        })
    }

    fn check_determinism(one: &Portfolio, four: &Portfolio) {
        assert_eq!(one, four);
        assert_eq!(one.sha256.len(), 64);
        assert_eq!(one.sha256, four.sha256);
        assert_eq!(one.hf_evals, one.runs.iter().map(|r| r.hf_evals).sum());
        assert_eq!(one.lf_evals, one.runs.iter().map(|r| r.lf_evals).sum());
        assert_eq!(
            one.winner,
            one.runs
                .iter()
                .position(|run| one
                    .runs
                    .iter()
                    .all(|other| other.high.objective.value >= run.high.objective.value))
                .unwrap()
        );
        for (a, b) in one.runs.iter().zip(&four.runs) {
            assert_eq!(a.kkt_residual.to_bits(), b.kkt_residual.to_bits());
            assert_eq!(
                a.high.objective.value.to_bits(),
                b.high.objective.value.to_bits()
            );
            assert!(a
                .x
                .iter()
                .zip(&b.x)
                .all(|(x, y)| x.to_bits() == y.to_bits()));
        }
    }

    #[test]
    fn distorted_portfolio() -> Result<()> {
        // HF is convex with unique solution (1,0) and multiplier 2.
        // LF is concave and reverses the inequality normal.
        let bounds = [(-3., 3.); 2];
        let starts = vec![
            vec![0.5, 0.5],
            vec![0., 0.],
            vec![-1., 2.],
            vec![2., 1.],
            vec![1.2, -0.5],
        ];
        let opts = Options {
            initial_radius: 3.,
            ..Default::default()
        };
        let one = opts.portfolio(&bounds, &starts, 1, target, misleading)?;
        let four = opts.portfolio(&bounds, &starts, 4, target, misleading)?;
        check_determinism(&one, &four);
        assert_eq!(one.runs.len(), starts.len());
        for a in &one.runs {
            assert!(norm(&difference(&a.x, &[1., 0.])) <= opts.tolerance);
            assert!((a.multipliers[0] - 2.).abs() <= opts.tolerance);
            assert!(a.high.constraints[0].value <= 0.);
            assert!(a.kkt_residual <= opts.tolerance);
            assert!(a
                .trials
                .windows(2)
                .any(|w| !w[0].accepted && w[1].radius < w[0].radius));
        }
        let mut reversed = starts.clone();
        reversed.reverse();
        assert_ne!(
            one.sha256,
            opts.portfolio(&bounds, &reversed, 4, target, misleading)?
                .sha256
        );
        eprintln!(
            "distorted LF, 1T = 4T, winner={} HF={} LF={} SHA-256={}",
            one.winner, one.hf_evals, one.lf_evals, one.sha256
        );
        Ok(())
    }

    #[test]
    fn nonlinear_constraint() -> Result<()> {
        let disk = |x: &[f64], scale: f64| {
            let (u, v) = (x[0], x[1]);
            Ok(Evaluation {
                objective: Response {
                    value: 0.5 * scale * ((u - 2.) * (u - 2.) + v * v),
                    gradient: vec![scale * (u - 2.), scale * v],
                },
                constraints: vec![Response {
                    value: scale * (u * u + v * v) - 1.,
                    gradient: vec![scale * 2. * u, scale * 2. * v],
                }],
            })
        };
        let opts = Options::default();
        for start in [[0.6, 0.8], [1.5, 0.4], [0., 0.]] {
            let a = opts.minimize(&[(-2., 2.); 2], &start, |x| disk(x, 1.), |x| disk(x, 0.7))?;
            assert!(a.high.constraints[0].value <= 0.);
            assert!(norm(&difference(&a.x, &[1., 0.])) <= opts.tolerance);
            assert!((a.multipliers[0] - 0.5).abs() <= opts.tolerance);
            assert!(a.kkt_residual <= opts.tolerance);
        }
        Ok(())
    }

    #[test]
    fn exact_anchor_and_discrepancy_secant() -> Result<()> {
        let x = vec![0.25, -0.5];
        let low = misleading(&x)?;
        let center = Point {
            eval: target(&x)?,
            x,
        };
        let trial = [0.75, -0.75];
        let raw = misleading(&trial)?;
        let verified = target(&trial)?;
        let s = difference(&trial, &center.x);
        let y = difference(
            &discrepancy(&verified, &raw),
            &discrepancy(&center.eval, &low),
        );
        let mut b = None;
        Curvature::update(&mut b, &s, y.clone())?;
        let bs = product(&b.as_ref().unwrap().h, &s);
        assert!(norm(&difference(&bs, &y)) <= 1e-14);
        for curvature in [None, b.as_ref()] {
            let at_center = corrected(&center, &low, curvature, &center.x, &low)?;
            assert_eq!(at_center, center.eval);
        }
        let model = corrected(&center, &low, b.as_ref(), &trial, &raw)?;
        // A single undamped secant is exact along this quadratic slice.
        for (r, h) in model.rows().zip(verified.rows()) {
            assert!((r.value - h.value).abs() <= 1e-14);
            assert!(norm(&difference(&r.gradient, &h.gradient)) <= 1e-14);
        }
        let mut h = diagonal(2, 1.);
        bfgs(&mut h, &[1., 0.], vec![-1., 0.])?;
        assert!((h[0][0] - 0.2).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn affine_correction_agreement_and_active_bound() -> Result<()> {
        let parabola = |v: f64, scale: f64| {
            Ok(Evaluation {
                objective: Response {
                    value: 0.5 * scale * v * v,
                    gradient: vec![scale * v],
                },
                constraints: Vec::new(),
            })
        };
        let opts = Options {
            initial_radius: 0.5,
            discrepancy_bfgs: false,
            ..Default::default()
        };
        let run = opts.minimize(
            &[(-1., 1.75)],
            &[0.],
            |x| parabola(x[0] - 2., 1.),
            |x| parabola(x[0] + 2., 0.5),
        )?;
        let first = &run.trials[0];
        assert_eq!((first.predicted, first.actual), (0.9375, 0.875));
        assert_eq!(run.trials[1].radius, 1.);
        assert_eq!(run.x, [1.75]);
        assert_eq!(run.kkt_residual, 0.);
        assert!(run.high.objective.gradient[0] < 0.);
        Ok(())
    }

    #[test]
    fn restore_infeasible_start_against_large_objective_gradient() -> Result<()> {
        let f = |x: &[f64]| {
            Ok(Evaluation {
                objective: Response {
                    value: -100. * x[0],
                    gradient: vec![-100.],
                },
                constraints: vec![Response {
                    value: x[0] - 1.,
                    gradient: vec![1.],
                }],
            })
        };
        let run = Options::default().minimize(&[(0., 2.)], &[1.8], f, f)?;
        assert!(run.x[0] <= 1. && run.x[0] > 1. - 1e-12);
        assert!((run.multipliers[0] - 100.).abs() <= 1e-10);
        Ok(())
    }

    #[test]
    fn invalid_inputs_and_uncertified_stops_are_errors() {
        let bounds = [(-3., 3.); 2];
        let start = [0., 0.];
        let opts = Options::default();
        for bad in [
            Options {
                max_hf_evals: 0,
                ..opts
            },
            Options {
                max_inner_iterations: 0,
                ..opts
            },
            Options {
                initial_radius: 0.,
                ..opts
            },
            Options {
                initial_radius: f64::INFINITY,
                ..opts
            },
            Options {
                tolerance: -1.,
                ..opts
            },
            Options {
                tolerance: f64::NAN,
                ..opts
            },
        ] {
            assert!(bad.minimize(&bounds, &start, target, misleading).is_err());
        }
        for bad in [(0., 0.), (1., -1.), (f64::NEG_INFINITY, 1.), (0., f64::NAN)] {
            assert!(opts
                .minimize(&[bad; 2], &start, target, misleading)
                .is_err());
        }
        for x in [&[][..], &[1.], &[4., 0.], &[0., f64::NAN]] {
            assert!(opts.minimize(&bounds, x, target, misleading).is_err());
        }
        assert!(opts.portfolio(&bounds, &[], 1, target, misleading).is_err());
        assert!(opts
            .portfolio(&bounds, &[start.to_vec()], 0, target, misleading)
            .is_err());
        let mut calls = 0;
        let limited = Options {
            max_hf_evals: 1,
            ..opts
        };
        assert!(limited
            .minimize(
                &bounds,
                &start,
                |x| {
                    calls += 1;
                    target(x)
                },
                misleading
            )
            .is_err());
        assert_eq!(calls, 1);
        // Even a stationary point with violation smaller than tolerance
        // cannot be reported as a feasible solution.
        let infeasible = |_: &[f64]| {
            Ok(Evaluation {
                objective: Response {
                    value: 0.,
                    gradient: vec![0., 0.],
                },
                constraints: vec![Response {
                    value: 1e-12,
                    gradient: vec![0., 0.],
                }],
            })
        };
        assert!(opts
            .minimize(&bounds, &[1., 1.], infeasible, infeasible)
            .is_err());
    }

    #[test]
    fn malformed_callbacks_fail_at_either_fidelity() {
        let opts = Options::default();
        let bounds = [(-3., 3.); 2];
        for i in 0..7 {
            let bad = |x: &[f64]| {
                let mut e = target(x)?;
                match i {
                    0 => e.objective.gradient.clear(),
                    1 => e.constraints[0].gradient.push(0.),
                    2 => e.constraints.clear(),
                    3 => e.objective.value = f64::NAN,
                    4 => e.objective.gradient[1] = f64::INFINITY,
                    5 => e.constraints[0].value = f64::NEG_INFINITY,
                    _ => e.constraints[0].gradient[0] = f64::NAN,
                }
                Ok(e)
            };
            for at_anchor in [true, false] {
                let model = |x: &[f64]| {
                    if at_anchor || x != [0., 0.] {
                        bad(x)
                    } else {
                        target(x)
                    }
                };
                assert!(opts.minimize(&bounds, &[0., 0.], model, target).is_err());
                assert!(opts.minimize(&bounds, &[0., 0.], target, model).is_err());
            }
        }
        let failed = |_: &[f64]| Err(error("Newton failure"));
        assert!(opts
            .minimize(&bounds, &[0., 0.], target, failed)
            .unwrap_err()
            .to_string()
            .contains("Newton failure"));
    }

    // Six inverter widths in micrometres. Each PMOS is twice as wide as
    // its paired NMOS. The LF input load omits 100 fF of pad capacitance.
    const START: [f64; 6] = [1., 1.5, 1., 2., 1.5, 3.];

    fn driver(x: &[f64], fine: bool) -> Result<Evaluation> {
        const DT: f64 = 1. / (1_u64 << 40) as f64;
        const STOP: f64 = 1200. * DT;
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-10, 1e-16, 1e-12)?;
        let [vdd, pad, mut gate] = ["vdd", "pad", "in"].map(|s| b.node(s));
        let supply = b.voltage(vdd, GROUND, Source::Dc(1.));
        b.voltage(pad, GROUND, Source::Pwl(vec![(0., 0.), (40. * DT, 1.)]));
        b.resistor(pad, gate, 1000.);
        b.capacitor(gate, GROUND, if fine { 120e-15 } else { 20e-15 });
        let mut axes = Vec::new();
        for (i, &width) in x.iter().enumerate() {
            let drain = b.node(&format!("out{i}"));
            for (kind, source, scale) in [(MosType::Nmos, GROUND, 1.), (MosType::Pmos, vdd, 2.)] {
                let name = format!("m{}", axes.len());
                b.named_mos1(
                    &name,
                    Mos1 {
                        w: width * scale * 1e-6,
                        l: 0.18e-6,
                        vth: 0.32,
                        kp: 120e-6 / scale,
                        lambda: 0.06,
                        cox: 5e-3,
                        cgso: 2e-10,
                        cgdo: 2e-10,
                        cj: 0.5e-15,
                        ..Mos1::new(kind, drain, gate, source, source)
                    },
                );
                axes.push(TransientParameter::Primitive(format!("{name}.w")));
            }
            b.capacitor(drain, GROUND, if i == x.len() - 1 { 25e-15 } else { 2e-15 });
            gate = drain;
        }
        let step = if fine { DT } else { 10. * DT };
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                adaptive: false,
                initial_step: step,
                max_step: step,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        let tape = AdjointTape::record(&mut sim, STOP)?;
        // Two implicit TR-BDF2 stages per fixed step, plus the DC bias.
        assert_eq!(tape.samples().len(), if fine { 2401 } else { 241 });
        // Each observable takes one reverse sweep for all twelve MOS axes.
        let integral = |node, scale: f64| -> Result<Response> {
            let (value, g) = tape.objective_gradient(
                TransientObjective::Integral {
                    node,
                    t1: 0.,
                    t2: STOP,
                },
                &axes,
                1,
            )?;
            Ok(Response {
                value: value * scale,
                gradient: g
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .map(|pair| scale * 1e-6 * (pair[0].derivative + 2. * pair[1].derivative))
                    .collect(),
            })
        };
        // Normalized area delay of a rising 1 V output. Limit drawn
        // supply energy to 100 fJ and the sum of NMOS widths to 15 µm.
        let mut delay = integral(gate, -1. / STOP)?;
        delay.value += 1.;
        let mut energy = integral(supply, -1e13)?;
        energy.value -= 1.;
        let area = Response {
            value: x.iter().sum::<f64>() / 15. - 1.,
            gradient: vec![1. / 15.; x.len()],
        };
        Ok(Evaluation {
            objective: delay,
            constraints: vec![energy, area],
        })
    }

    #[test]
    fn six_stage_sizing_matches_hf_sqp() -> Result<()> {
        let bounds = [(0.5, 7.); 6];
        let opts = Options {
            initial_radius: 3.,
            ..Default::default()
        };
        // Same start, physical bounds, KKT test, line search and BFGS
        // scaling as in the inner solver. Count every HF line-search probe.
        let mut baseline_count = 1;
        let initial = Point {
            x: START.to_vec(),
            eval: driver(&START, true)?,
        };
        let mut penalty = 1.;
        let (baseline, ()) = sqp(
            &initial,
            &bounds,
            &mut penalty,
            opts.tolerance,
            opts.max_inner_iterations,
            |x| {
                baseline_count += 1;
                Ok((driver(x, true)?, ()))
            },
        )?
        .unwrap();
        let (baseline_residual, _) = baseline.certificate(&bounds, opts.tolerance)?.unwrap();

        // Observe actual invocations independently of the optimizer. At
        // every verified point the raw LF response should already be cached.
        let mut hi = Vec::new();
        let mut lo = Vec::new();
        let ans = opts.minimize(
            &bounds,
            &START,
            |x| {
                let eval = driver(x, true)?;
                hi.push((x.to_vec(), eval.clone()));
                Ok(eval)
            },
            |x| {
                let eval = driver(x, false)?;
                lo.push((x.to_vec(), eval.objective.value));
                Ok(eval)
            },
        )?;
        assert_eq!((ans.hf_evals, ans.lf_evals), (hi.len(), lo.len()));
        assert_eq!(hi.len(), ans.trials.len() + 1);
        assert!(2 * baseline_count >= 5 * hi.len());
        let mut min_bias = f64::INFINITY;
        for (x, eval) in &hi {
            let (_, cheap) = lo.iter().find(|(y, _)| x == y).unwrap();
            let bias = 1. - cheap / eval.objective.value;
            assert!(bias >= 0.2, "raw LF bias {bias}");
            min_bias = min_bias.min(bias);
        }
        let mut accepted = &hi[0];
        for (t, trial) in ans.trials.iter().zip(&hi[1..]) {
            assert_eq!(t.actual, accepted.1.reduction(&trial.1, t.penalty)?);
            assert!(t.predicted > 0.);
            assert_eq!(t.ratio, t.actual / t.predicted);
            assert!(t.step_norm <= t.radius);
            if t.accepted {
                accepted = trial;
            }
        }
        assert_eq!((&ans.x, &ans.high), (&accepted.0, &accepted.1));
        assert!(baseline_residual <= 1e-7 && ans.kkt_residual <= 1e-7);
        assert!(norm(&difference(&ans.x, &baseline.x)) < 1e-4);
        assert!((ans.high.objective.value - baseline.eval.objective.value).abs() <= 1e-6);
        for eval in [&ans.high, &baseline.eval] {
            assert!(eval.objective.value < initial.eval.objective.value);
            assert!(eval.constraints.iter().all(|c| c.value <= 0.));
            // Independent KKT check. The width budget binds, energy is
            // slack, and the six marginal delays must coincide.
            assert!(eval.constraints[0].value < -1e-4);
            assert!(eval.constraints[1].value.abs() <= 1e-9);
            let slope = eval.objective.gradient.iter().sum::<f64>() / 6.;
            assert!(slope < 0.);
            assert!(eval
                .objective
                .gradient
                .iter()
                .all(|g| (g - slope).abs() <= 1e-7));
        }
        eprintln!(
            "MOS1 SQP HF={baseline_count} f={:.12} KKT={baseline_residual:.3e}, \
             TR-MF HF={} LF={} f={:.12} KKT={:.3e}, HF reduction {:.2}x, minimum LF bias {:.2}%",
            baseline.eval.objective.value,
            ans.hf_evals,
            ans.lf_evals,
            ans.high.objective.value,
            ans.kkt_residual,
            baseline_count as f64 / ans.hf_evals as f64,
            100. * min_bias
        );

        // Separate stress run, outside the cost comparison. Integrating the
        // opposite output polarity reverses every cheap delay derivative.
        let inverted = opts.minimize(
            &bounds,
            &START,
            |x| driver(x, true),
            |x| {
                let mut raw = driver(x, false)?;
                raw.objective.value = 1. - raw.objective.value;
                for g in &mut raw.objective.gradient {
                    *g = -*g;
                }
                Ok(raw)
            },
        )?;
        assert!(inverted
            .trials
            .windows(2)
            .any(|w| !w[0].accepted && w[1].radius < w[0].radius));
        assert!(inverted.high.constraints.iter().all(|c| c.value <= 0.));
        assert!(inverted.kkt_residual <= 1e-7);
        assert!((inverted.high.objective.value - baseline.eval.objective.value).abs() <= 1e-6);
        assert!(norm(&difference(&inverted.x, &baseline.x)) < 1e-4);
        eprintln!(
            "MOS1 reversed LF polarity, HF={} rejected={} f={:.12} KKT={:.3e}",
            inverted.hf_evals,
            inverted.trials.iter().filter(|t| !t.accepted).count(),
            inverted.high.objective.value,
            inverted.kkt_residual
        );
        Ok(())
    }

    #[test]
    fn mos1_portfolio_is_bit_exact() -> Result<()> {
        let starts = [
            START.to_vec(),
            vec![1.5; 6],
            vec![1., 1., 1.5, 2., 3., 4.],
            vec![1., 1.2, 1.3, 1.4, 1.5, 1.6],
        ];
        let opts = Options {
            initial_radius: 3.,
            ..Default::default()
        };
        let run = |workers| {
            opts.portfolio(
                &[(0.5, 7.); 6],
                &starts,
                workers,
                |x| driver(x, true),
                |x| driver(x, false),
            )
        };
        let one = run(1)?;
        check_determinism(&one, &run(4)?);
        assert_eq!(one.runs.len(), starts.len());
        let best = one.runs[one.winner].high.objective.value;
        for r in &one.runs {
            assert!(r.high.constraints.iter().all(|c| c.value <= 0.));
            assert!(r.kkt_residual <= 1e-7);
            assert!((r.high.objective.value - best).abs() <= 1e-6);
        }
        eprintln!(
            "MOS1 1T = 4T, winner={} HF={} LF={} SHA-256={}",
            one.winner, one.hf_evals, one.lf_evals, one.sha256
        );
        Ok(())
    }

    #[test]
    fn circuit_adjoint_two_central_steps() -> Result<()> {
        // Independent certification solves are outside both search budgets.
        for fine in [true, false] {
            let reference = driver(&START, fine)?;
            for h in [2e-5, 1e-5] {
                let mut worst = 0_f64;
                for i in 0..START.len() {
                    let mut x = START;
                    x[i] += h;
                    let p = driver(&x, fine)?;
                    x[i] = START[i] - h;
                    let m = driver(&x, fine)?;
                    for ((a, b), c) in p.rows().zip(m.rows()).zip(reference.rows()) {
                        let fd = (a.value - b.value) / (2. * h);
                        let err = (fd - c.gradient[i]).abs();
                        assert!(err <= 1e-6, "fine={fine}, h={h}, axis={i}, error={err:e}");
                        worst = worst.max(err);
                    }
                }
                eprintln!("MOS1 fine={fine}, step={h:e}, maximum adjoint error={worst:.3e}");
            }
        }
        Ok(())
    }
}
