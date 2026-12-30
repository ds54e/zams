//! Box-constrained, finite-corner minimax sizing with an epigraph SQP.
//!
//! The corner order is the order of the input slice. Only values are needed
//! during backtracking. At an accepted design, a corner needs one batch of
//! adjoints if its objective or any of its limits is within the active band.
//! The SQP uses an exact maximum, an elastic infinity-norm penalty on the
//! limits and damped BFGS curvature in box-width coordinates. A separate
//! tangent QP certifies first-order stationarity at the returned design.
//! For nonconvex circuits this is a local condition.

use crate::linear::{self, all_finite, Backend, Matrix};
use crate::{error, BranchPool, Result};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// One scalar objective and a fixed ordered list of limits (feasible at <= 0).
/// The adjoint callback returns a design gradient for each of the same rows.
#[derive(Clone, Debug, PartialEq)]
pub struct CornerResponse<T = f64> {
    pub objective: T,
    pub constraints: Vec<T>,
}

#[derive(Clone, Copy, Debug)]
pub struct MinimaxConfig {
    pub workers: usize,
    pub max_iterations: usize,
    /// Maximum full value sweeps, including the initial design and backtracks.
    pub max_evaluations: usize,
    /// Absolute screening distance in the units of the supplied responses.
    pub active_band: f64,
    /// Absolute feasibility, activity and complementary slackness tolerance.
    pub tol: f64,
    /// Projected gradient tolerance in physical and normalized box coordinates.
    pub kkt_tol: f64,
}

impl Default for MinimaxConfig {
    fn default() -> Self {
        Self {
            workers: 1,
            max_iterations: 100,
            max_evaluations: usize::MAX,
            active_band: 1e-3,
            tol: 1e-9,
            kkt_tol: 1e-7,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct MinimaxReport {
    pub x: Vec<f64>,
    /// Maximum objective on the initial sweep.
    pub initial_t: f64,
    /// Maximum of the final, unmodified corner objectives.
    pub t: f64,
    pub responses: Vec<CornerResponse>,
    /// Objective weights in corner order, nonnegative and summing to one.
    pub lambda: Vec<f64>,
    /// Limit multipliers indexed by corner and then limit. Inactive rows
    /// have zero multipliers.
    pub mu: Vec<Vec<f64>>,
    pub iterations: usize,
    pub corners_total: usize,
    /// Value callback invocations, including all line search trials.
    pub corner_evals: usize,
    /// Adjoint callback invocations, one per selected corner per linearization.
    pub adjoint_evals: usize,
    /// Zero-based indices tied for the maximum within the activity tolerance.
    pub active_objective_corners: Vec<usize>,
    pub kkt_stationarity_residual: f64,
    pub max_constraint_violation: f64,
    pub complementarity_residual: f64,
    pub sha256: String,
}

struct Sweep {
    rows: Vec<CornerResponse>,
    worst: f64,
    violation: f64,
}

impl Sweep {
    // On a change of worst corner the merit function has a kink. Estimate
    // where the newly limiting row's secant crosses the model decrease,
    // using only the two full sweeps. Safeguard and re-evaluate the step.
    fn backtrack(&self, trial: &Self, penalty: f64, predicted: f64, actual: f64) -> f64 {
        let mut gap = 0.;
        let mut limit = 0.;
        for (old, new) in self.rows.iter().zip(&trial.rows) {
            if new.objective == trial.worst {
                gap = self.worst - old.objective;
            }
            if trial.violation > 0. {
                if let Some(j) = new.constraints.iter().position(|&g| g == trial.violation) {
                    limit = old.constraints[j];
                }
            }
        }
        gap += penalty * (self.violation - limit);
        if gap > 0. && gap.is_finite() && actual.is_finite() {
            (gap / (gap + predicted - actual)).clamp(0.02, 0.5)
        } else {
            0.5
        }
    }
}

struct Cut {
    corner: usize,
    /// None denotes an objective.
    limit: Option<usize>,
    /// f - max(f) or g, at the center of the model.
    residual: f64,
    gradient: Vec<f64>,
}

impl MinimaxConfig {
    /// Minimize the maximum objective subject to every corner limit and box.
    /// Use deterministic callbacks with the same model, corner and axis order.
    /// Each selected corner can share a factorization across outputs, e.g.
    /// with [crate::Circuit::dc_design]. The number of adjoint solves per
    /// output is independent of the number of design variables.
    ///
    /// Scale the responses to comparable units. Every trial is evaluated on
    /// the complete corner slice. Any failed solve, malformed response or
    /// exhaustion of the budget without a certificate returns an error.
    pub fn solve<C: Sync>(
        &self,
        corners: &[C],
        initial: &[f64],
        bounds: &[(f64, f64)],
        values: impl Fn(&C, &[f64]) -> Result<CornerResponse> + Sync,
        adjoints: impl Fn(&C, &[f64]) -> Result<CornerResponse<Vec<f64>>> + Sync,
    ) -> Result<MinimaxReport> {
        if corners.is_empty()
            || self.workers == 0
            || self.max_iterations == 0
            || self.max_evaluations == 0
            || [self.active_band, self.tol, self.kkt_tol]
                .iter()
                .any(|v| !v.is_finite() || *v <= 0.)
        {
            return Err(error("invalid minimax corner set, budget or tolerance"));
        }
        let n = initial.len();
        if n == 0
            || bounds.len() != n
            || !all_finite(initial)
            || bounds
                .iter()
                .zip(initial)
                .any(|(&(l, u), &x)| !(u - l).is_finite() || l >= u || x < l || x > u)
        {
            return Err(error("invalid minimax bounds or initial design"));
        }

        let sweep = |x: &[f64], previous: Option<&Sweep>| {
            self.sweep(corners.len(), previous, |i| values(&corners[i], x))
        };
        let linearize =
            |x: &[f64], point: &Sweep| self.linearize(n, point, |i| adjoints(&corners[i], x));
        let mut corner_evals = corners.len();
        let mut x = initial.to_vec();
        let mut point = sweep(&x, None)?;
        let initial_t = point.worst;
        let (mut cuts, mut adjoint_evals) = linearize(&x, &point)?;
        let scale: Vec<_> = bounds.iter().map(|(l, u)| u - l).collect();
        // A unit Hessian can leave SI-scale widths taking tiny fractions
        // of a box per iteration, even on a strictly linear objective.
        let slope = cuts
            .iter()
            .filter(|c| c.limit.is_none() || c.residual >= 0.)
            .flat_map(|c| c.gradient.iter().zip(&scale))
            .map(|(v, s)| (v * s).abs())
            .fold(0., f64::max);
        // A small derivative per ohm can still yield a large relative
        // improvement across a megohm box. Freeze the objective scale so
        // the certificate remains meaningful as the objective tends to zero.
        let objective_scale = if initial_t == 0. { 1. } else { initial_t.abs() };
        let mut h = diagonal(n, if slope > 0. { slope.min(1.) } else { 1. });
        let mut penalty = 1.;
        for iterations in 0..=self.max_iterations {
            if point.violation <= self.tol {
                if let Some(cert) = self.certify(&x, bounds, &point, &cuts, objective_scale)? {
                    let mut report = MinimaxReport {
                        x,
                        initial_t,
                        t: point.worst,
                        responses: point.rows,
                        lambda: cert.lambda,
                        mu: cert.mu,
                        iterations,
                        corners_total: corners.len(),
                        corner_evals,
                        adjoint_evals,
                        active_objective_corners: cert.active,
                        kkt_stationarity_residual: cert.stationarity,
                        max_constraint_violation: point.violation,
                        complementarity_residual: cert.complementarity,
                        sha256: String::new(),
                    };
                    report.sha256 = report.digest();
                    return Ok(report);
                }
            }
            if iterations == self.max_iterations {
                break;
            }

            let model = Model::step(&cuts, &x, bounds, &scale, point.violation)?;
            let mut qp = model.solve(&h, Some(penalty))?;
            // Increase the exact penalty if the model spends its step on
            // objective improvement at the expense of feasibility. Allow
            // incompatible linearizations to make partial progress.
            for _ in 0..8 {
                if qp.primal[n + 1] <= (0.5 * point.violation).max(0.1 * self.tol) {
                    break;
                }
                penalty *= 10.;
                qp = model.solve(&h, Some(penalty))?;
            }
            let decrease = -qp.primal[n] + penalty * (point.violation - qp.primal[n + 1]);
            if !decrease.is_finite() || decrease <= 0. {
                break;
            }
            let mut fraction = 1.;
            let mut accepted = None;
            for _ in 0..50 {
                let trial: Vec<_> = bounds
                    .iter()
                    .enumerate()
                    .map(|(j, &(l, u))| {
                        let step = fraction * qp.primal[j] * scale[j];
                        (x[j] + step).clamp(l, u)
                    })
                    .collect();
                if trial == x {
                    break;
                }
                if corner_evals / corners.len() >= self.max_evaluations {
                    return Err(error(
                        "minimax evaluation budget exhausted without a KKT certificate",
                    ));
                }
                let candidate = sweep(&trial, Some(&point))?;
                corner_evals += corners.len();
                let improvement = point.worst - candidate.worst
                    + penalty * (point.violation - candidate.violation);
                if improvement.is_finite() && improvement >= 1e-4 * fraction * decrease {
                    accepted = Some((trial, candidate));
                    break;
                }
                fraction *= point.backtrack(&candidate, penalty, fraction * decrease, improvement);
            }
            let Some((trial, candidate)) = accepted else {
                break;
            };
            let (next, count) = linearize(&trial, &candidate)?;
            adjoint_evals += count;
            let step: Vec<_> = trial
                .iter()
                .zip(&x)
                .zip(&scale)
                .map(|((a, b), s)| (a - b) / s)
                .collect();
            update_hessian(&mut h, &step, &scale, &cuts, &next, &qp.dual);
            x = trial;
            point = candidate;
            cuts = next;
        }
        Err(error(if point.violation > self.tol {
            "minimax SQP could not reach feasibility within budget"
        } else {
            "minimax SQP stopped without a KKT certificate"
        }))
    }

    fn sweep(
        &self,
        count: usize,
        previous: Option<&Sweep>,
        values: impl Fn(usize) -> Result<CornerResponse> + Sync,
    ) -> Result<Sweep> {
        let rows = BranchPool::map_sweep(
            count,
            self.workers,
            || Ok(()),
            |_, i| {
                let row = values(i)?;
                if !row.objective.is_finite()
                    || !all_finite(&row.constraints)
                    || previous
                        .is_some_and(|p| p.rows[i].constraints.len() != row.constraints.len())
                {
                    return Err(error(format!("invalid minimax response at corner {i}")));
                }
                Ok(row)
            },
        )?;
        let worst = rows
            .iter()
            .map(|r| r.objective)
            .fold(f64::NEG_INFINITY, f64::max);
        let violation = rows
            .iter()
            .flat_map(|r| r.constraints.iter().copied())
            .fold(0., f64::max);
        Ok(Sweep {
            rows,
            worst,
            violation,
        })
    }

    fn linearize(
        &self,
        n: usize,
        point: &Sweep,
        adjoints: impl Fn(usize) -> Result<CornerResponse<Vec<f64>>> + Sync,
    ) -> Result<(Vec<Cut>, usize)> {
        let selected: Vec<_> = point
            .rows
            .iter()
            .enumerate()
            .filter(|(_, row)| {
                point.worst - row.objective <= self.active_band
                    || row.constraints.iter().any(|&g| g >= -self.active_band)
            })
            .collect();
        let count = selected.len();
        let batches = BranchPool::map_sweep(
            count,
            self.workers,
            || Ok(()),
            |_, k| {
                let (i, row) = selected[k];
                let d = adjoints(i)?;
                if d.constraints.len() != row.constraints.len()
                    || std::iter::once(&d.objective)
                        .chain(&d.constraints)
                        .any(|v| v.len() != n || !all_finite(v))
                {
                    return Err(error(format!("invalid minimax adjoint at corner {i}")));
                }
                Ok(d)
            },
        )?;
        let mut cuts = Vec::new();
        for ((corner, row), d) in selected.into_iter().zip(batches) {
            let residual = row.objective - point.worst;
            if residual >= -self.active_band {
                cuts.push(Cut {
                    corner,
                    limit: None,
                    residual,
                    gradient: d.objective,
                });
            }
            for (j, (&residual, gradient)) in row.constraints.iter().zip(d.constraints).enumerate()
            {
                if residual >= -self.active_band {
                    cuts.push(Cut {
                        corner,
                        limit: Some(j),
                        residual,
                        gradient,
                    });
                }
            }
        }
        Ok((cuts, count))
    }

    fn certify(
        &self,
        x: &[f64],
        bounds: &[(f64, f64)],
        point: &Sweep,
        cuts: &[Cut],
        objective_scale: f64,
    ) -> Result<Option<Certificate>> {
        // The dual of min 1/2 ||d||² + z on the true active tangent
        // planes minimizes the norm of the convex objective combination
        // plus the cone of limit and box normals. There is no penalty cap
        // on the limit multipliers here, and no BFGS scaling.
        let objective_tol = self.tol * objective_scale.min(1.);
        let tight: Vec<_> = cuts
            .iter()
            .filter(|c| {
                let tol = if c.limit.is_none() {
                    objective_tol
                } else {
                    self.tol
                };
                c.residual >= -tol
            })
            .collect();
        let n = x.len();
        let mut model = Model::new(n, None);
        for cut in &tight {
            model.add_cut(cut, None)?;
        }
        for (i, &(l, u)) in bounds.iter().enumerate() {
            if x[i] == l {
                model.add_bound(i, -1., 0.);
            }
            if x[i] == u {
                model.add_bound(i, 1., 0.);
            }
        }
        let qp = model.solve(&diagonal(n, 1.), None)?;
        let mut cert = Certificate {
            lambda: vec![0.; point.rows.len()],
            mu: point
                .rows
                .iter()
                .map(|r| vec![0.; r.constraints.len()])
                .collect(),
            active: point
                .rows
                .iter()
                .enumerate()
                .filter_map(|(i, row)| (point.worst - row.objective <= objective_tol).then_some(i))
                .collect(),
            stationarity: 0.,
            complementarity: 0.,
        };
        let mut gradient = vec![0.; n];
        for (cut, &weight) in tight.into_iter().zip(&qp.dual) {
            if let Some(j) = cut.limit {
                cert.mu[cut.corner][j] = weight;
            } else {
                cert.lambda[cut.corner] = weight;
            }
            cert.complementarity = cert.complementarity.max((weight * cut.residual).abs());
            for (g, a) in gradient.iter_mut().zip(&cut.gradient) {
                *g += weight * a;
            }
        }
        let simplex_error = (cert.lambda.iter().sum::<f64>() - 1.).abs();
        if !all_finite(&gradient) || simplex_error > 64. * f64::EPSILON * (n + 1) as f64 {
            return Err(error("invalid minimax KKT dual"));
        }
        // Recompute the projected gradient from the original rows. At a
        // lower bound only a negative derivative permits feasible descent.
        for ((g, &xi), &(l, u)) in gradient.into_iter().zip(x).zip(bounds) {
            let projected = if xi == l {
                g.min(0.)
            } else if xi == u {
                g.max(0.)
            } else {
                g
            };
            // Keep the published residual in the original design units.
            if projected.abs() * (u - l) > self.kkt_tol * objective_scale {
                return Ok(None);
            }
            cert.stationarity = cert.stationarity.max(projected.abs());
        }
        Ok((cert.stationarity <= self.kkt_tol && cert.complementarity <= self.tol).then_some(cert))
    }
}

struct Certificate {
    lambda: Vec<f64>,
    mu: Vec<Vec<f64>>,
    active: Vec<usize>,
    stationarity: f64,
    complementarity: f64,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn diagonal(n: usize, value: f64) -> Vec<Vec<f64>> {
    let mut h = vec![vec![0.; n]; n];
    for (i, row) in h.iter_mut().enumerate() {
        row[i] = value;
    }
    h
}

// Powell-damped BFGS on the Lagrangian in box-width coordinates. Hold the
// multipliers fixed across the secant. Skip an update if a supporting row
// left the band, so it never forces a new adjoint at an inactive corner.
fn update_hessian(
    h: &mut [Vec<f64>],
    step: &[f64],
    scale: &[f64],
    old: &[Cut],
    new: &[Cut],
    dual: &[f64],
) {
    let mut y = vec![0.; step.len()];
    for (cut, &weight) in old.iter().zip(dual) {
        if weight == 0. {
            continue;
        }
        let Some(next) = new
            .iter()
            .find(|c| c.corner == cut.corner && c.limit == cut.limit)
        else {
            return;
        };
        for (j, v) in y.iter_mut().enumerate() {
            *v += weight * (next.gradient[j] - cut.gradient[j]) * scale[j];
        }
    }
    let hs: Vec<_> = h.iter().map(|row| dot(row, step)).collect();
    let curvature = dot(step, &hs);
    let sy = dot(step, &y);
    // Repeatedly damping negative curvature along a switching face can
    // drive the condition number up even as the steps get smaller. Keep
    // the previous positive model there and damp only positive secants.
    if sy <= 0. || !sy.is_finite() || !curvature.is_finite() || curvature <= f64::MIN_POSITIVE {
        return;
    }
    if sy < 0.2 * curvature {
        let theta = 0.8 * curvature / (curvature - sy);
        for (v, &b) in y.iter_mut().zip(&hs) {
            *v = theta * *v + (1. - theta) * b;
        }
    }
    let sy = dot(step, &y);
    if sy > 0. && sy.is_finite() {
        for (i, row) in h.iter_mut().enumerate() {
            for (j, hij) in row.iter_mut().enumerate() {
                *hij += y[i] * y[j] / sy - hs[i] * hs[j] / curvature;
            }
        }
    }
}

struct Plane {
    a: Vec<f64>,
    b: f64,
}

struct Model {
    planes: Vec<Plane>,
    initial: Vec<f64>,
    basis: Vec<usize>,
}

struct Solution {
    primal: Vec<f64>,
    dual: Vec<f64>,
}

impl Model {
    // At the center d = z = 0. An SQP step uses an additional elastic
    // epigraph r for max(0, max_j g_j) and starts at its current value.
    fn new(n: usize, violation: Option<f64>) -> Self {
        let mut initial = vec![0.; n + 1];
        initial.extend(violation);
        Self {
            planes: Vec::new(),
            initial,
            basis: Vec::new(),
        }
    }

    fn add_bound(&mut self, axis: usize, sign: f64, distance: f64) {
        let mut a = vec![0.; self.initial.len()];
        a[axis] = sign;
        self.planes.push(Plane { a, b: distance });
    }

    fn add_cut(&mut self, cut: &Cut, scale: Option<&[f64]>) -> Result<()> {
        let mut a = cut.gradient.clone();
        let objective = cut.limit.is_none();
        let mut b = 0.;
        if let Some(scale) = scale {
            for (v, s) in a.iter_mut().zip(scale) {
                *v *= s;
            }
            b = -cut.residual;
        }
        if !all_finite(&a) {
            return Err(error("non-finite scaled minimax gradient"));
        }
        a.push(if objective { -1. } else { 0. });
        if scale.is_some() {
            a.push(if objective { 0. } else { -1. });
        }
        if objective && b == 0. && self.basis.is_empty() {
            self.basis.push(self.planes.len());
        }
        self.planes.push(Plane { a, b });
        Ok(())
    }

    // min z + penalty*r + d'Hd/2
    // f_i - F + grad(f_i)' S d <= z,  g_j + grad(g_j)' S d <= r
    // l <= x + S d <= u, r >= 0. S is the diagonal of box widths.
    fn step(
        cuts: &[Cut],
        x: &[f64],
        bounds: &[(f64, f64)],
        scale: &[f64],
        violation: f64,
    ) -> Result<Self> {
        let n = x.len();
        let mut model = Self::new(n, Some(violation));
        for cut in cuts {
            model.add_cut(cut, Some(scale))?;
        }
        let slack = cuts
            .iter()
            .position(|c| c.limit.is_some() && c.residual == violation);
        model.basis.push(slack.unwrap_or(cuts.len()));
        model.add_bound(n + 1, -1., 0.);
        for (i, &(l, u)) in bounds.iter().enumerate() {
            model.add_bound(i, -1., (x[i] - l) / scale[i]);
            model.add_bound(i, 1., (u - x[i]) / scale[i]);
        }
        Ok(model)
    }

    // Feasible primal active set. Each equality solve uses the full
    // saddle-point matrix, avoiding normal equations and an artificial
    // curvature on either epigraph variable. Scan ties in declaration order.
    fn solve(&self, h: &[Vec<f64>], penalty: Option<f64>) -> Result<Solution> {
        let m = self.initial.len();
        let mut current = self.initial.clone();
        let mut basis = self.basis.clone();
        for _ in 0..(16 * (m + self.planes.len())) {
            let mut kkt = Matrix::new(m + basis.len());
            let mut rhs = vec![0.; kkt.dim()];
            for (i, row) in h.iter().enumerate() {
                for (j, &v) in row.iter().enumerate() {
                    kkt.add(i, j, v);
                }
            }
            rhs[h.len()] = -1.;
            if let Some(rho) = penalty {
                rhs[h.len() + 1] = -rho;
            }
            for (k, &index) in basis.iter().enumerate() {
                let plane = &self.planes[index];
                rhs[m + k] = plane.b;
                for (i, &v) in plane.a.iter().enumerate() {
                    kkt.add(m + k, i, v);
                    kkt.add(i, m + k, v);
                }
            }
            let (answer, _) = linear::solve(&kkt, &rhs, &Backend::Auto)?;
            if !all_finite(&answer) {
                return Err(error("non-finite minimax QP solution"));
            }
            let (candidate, weights) = answer.split_at(m);
            let mut fraction = 1.;
            let mut blocking = None;
            for (i, plane) in self.planes.iter().enumerate() {
                if basis.contains(&i) {
                    continue;
                }
                let excess = dot(&plane.a, candidate) - plane.b;
                // Allow roundoff on dependent rows without imposing a
                // unit absolute floor on tiny competing objective slopes.
                let slope = plane.a[..h.len()].iter().fold(0_f64, |s, v| s.max(v.abs()));
                let magnitude = plane
                    .a
                    .iter()
                    .zip(candidate)
                    .fold(slope.min(1.) + plane.b.abs(), |s, (a, v)| s + (a * v).abs());
                if !magnitude.is_finite() || !excess.is_finite() {
                    return Err(error("non-finite minimax QP residual"));
                }
                if excess > 64. * f64::EPSILON * magnitude {
                    let room = (plane.b - dot(&plane.a, &current)).max(0.);
                    let alpha = room / (room + excess);
                    if alpha < fraction {
                        fraction = alpha;
                        blocking = Some(i);
                    }
                }
            }
            if let Some(i) = blocking {
                for (v, target) in current.iter_mut().zip(candidate) {
                    *v += fraction * (target - *v);
                }
                basis.push(i);
                continue;
            }
            current.copy_from_slice(candidate);
            if let Some(k) = weights.iter().position(|&w| w < -64. * f64::EPSILON) {
                basis.remove(k);
                continue;
            }
            let mut dual = vec![0.; self.planes.len()];
            for (i, &w) in basis.into_iter().zip(weights) {
                dual[i] = w.max(0.);
            }
            return Ok(Solution {
                primal: current,
                dual,
            });
        }
        Err(error("minimax QP active set did not converge"))
    }
}

impl MinimaxReport {
    // Versioned little-endian u64 lengths, indices, counts and binary64
    // bits. Worker count and wall times are absent from this transcript.
    fn digest(&self) -> String {
        let mut bytes = b"minimax-pvt-adjoint/v1\0".to_vec();
        let mut word = |v: u64| bytes.extend_from_slice(&v.to_le_bytes());
        for v in [
            self.iterations,
            self.corners_total,
            self.corner_evals,
            self.adjoint_evals,
            self.active_objective_corners.len(),
        ] {
            word(v as u64);
        }
        for &i in &self.active_objective_corners {
            word(i as u64);
        }
        for v in [
            self.t,
            self.kkt_stationarity_residual,
            self.max_constraint_violation,
            self.complementarity_residual,
        ] {
            word(v.to_bits());
        }
        let mut vector = |values: &[f64]| {
            word(values.len() as u64);
            for v in values {
                word(v.to_bits());
            }
        };
        vector(&self.x);
        vector(&self.lambda);
        for (row, mu) in self.responses.iter().zip(&self.mu) {
            vector(&[row.objective]);
            vector(&row.constraints);
            vector(mu);
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Circuit, CircuitBuilder, Mos1, MosType, Node, Source, GROUND};

    #[derive(Debug)]
    struct Pvt {
        vth: f64,
        kn: f64,
        kp: f64,
        vdd: f64,
        temp: f64,
    }

    fn corners() -> Vec<Pvt> {
        let mut grid = Vec::new();
        // SS, TT, FF. Mobility and threshold are specified at 27 C.
        for (vth, kn, kp) in [(0.45, 0.65, 0.85), (0.40, 1., 1.), (0.35, 1.35, 1.15)] {
            for supply in [0.9, 1., 1.1] {
                for temp in [-40., 27., 125.] {
                    grid.push(Pvt {
                        vth,
                        kn,
                        kp,
                        vdd: 1.2 * supply,
                        temp,
                    });
                }
            }
        }
        grid
    }

    const WIDTHS: [f64; 2] = [5e-6, 10e-6];
    const BOUNDS: [(f64, f64); 2] = [(0.1, 10.); 2];
    const OFFSET: f64 = 0.1;

    // A CMOS inverter at its self-bias point and a matched replica with
    // Vgate - Vout = OFFSET. Separate supplies isolate the bias current.
    // The two DC operating points give the large-signal inverting gain
    // -delta_out / (delta_out + OFFSET). Both widths are shared.
    fn driver(c: &Pvt, x: &[f64]) -> Result<(Circuit, [Node; 3])> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-17, 1e-14)?;
        b.temp_c = Some(c.temp);
        let mut inverter = |name: &str, offset: f64| {
            let vdd = b.node(&format!("vdd{name}"));
            let out = b.node(&format!("out{name}"));
            let gate = b.node(&format!("gate{name}"));
            let supply = b.voltage(vdd, GROUND, Source::Dc(c.vdd));
            b.voltage(gate, out, Source::Dc(offset));
            for (i, kind, rail, kp, prefix) in [
                (0, MosType::Nmos, GROUND, 2e-4 * c.kn, "mn"),
                (1, MosType::Pmos, vdd, 1e-4 * c.kp, "mp"),
            ] {
                let mut m = Mos1::new(kind, out, gate, rail, rail);
                m.vth = c.vth;
                m.kp = kp;
                m.lambda = 0.15;
                m.w = WIDTHS[i] * x[i];
                b.named_mos1(&format!("{prefix}{name}"), m);
            }
            (supply, out)
        };
        let (supply, out) = inverter("a", 0.);
        let (_, shifted) = inverter("b", OFFSET);
        Ok((b.build()?, [supply, out, shifted]))
    }

    // CV/I delay estimate at 10 fF normalized to 1.2 ns, plus quiescent
    // power normalized to 12 uW. Require a bias between 47% and 58% of
    // supply and an inverting gain of at least 24 (24/25 = 0.96).
    fn values(c: &Pvt, x: &[f64]) -> Result<CornerResponse> {
        let (mut driver, [supply, out, shifted]) = driver(c, x)?;
        let dc = driver.operating_point(None, None, &Backend::Auto)?;
        let current = -dc[supply.0];
        let bias = dc[out.0];
        Ok(CornerResponse {
            objective: 10e-15 * c.vdd / (1.2e-9 * current) + c.vdd * current / 12e-6,
            constraints: vec![
                0.47 - bias / c.vdd,
                bias / c.vdd - 0.58,
                0.96 + (dc[shifted.0] - bias) / OFFSET,
            ],
        })
    }

    fn adjoints(c: &Pvt, x: &[f64]) -> Result<CornerResponse<Vec<f64>>> {
        let (driver, [supply, out, shifted]) = driver(c, x)?;
        let table = driver.dc_design(
            &[(GROUND, supply), (out, GROUND), (shifted, out)],
            &Backend::Auto,
        )?;
        let current = table.points[0].output.re;
        let mut result = CornerResponse {
            objective: Vec::new(),
            constraints: vec![Vec::new(); 3],
        };
        for (prefix, width) in [("mn", WIDTHS[0]), ("mp", WIDTHS[1])] {
            let derivative = |probe: usize| {
                let mut sum = 0.;
                for suffix in ["a.w", "b.w"] {
                    let name = format!("{prefix}{suffix}");
                    let j = table.parameters.iter().position(|p| p.0 == name).unwrap();
                    sum += width * table.points[probe].derivatives[j].re;
                }
                sum
            };
            result
                .objective
                .push(c.vdd * (1. / 12e-6 - 10e-15 / (1.2e-9 * current * current)) * derivative(0));
            let bias = derivative(1) / c.vdd;
            result.constraints[0].push(-bias);
            result.constraints[1].push(bias);
            result.constraints[2].push(derivative(2) / OFFSET);
        }
        Ok(result)
    }

    fn check_certificate_and_gradients(grid: &[Pvt], r: &MinimaxReport) -> Result<f64> {
        let x = &r.x;
        let mut stationarity = [0.; 2];
        let mut worst = 0_f64;
        assert!(x.iter().zip(BOUNDS).all(|(&v, (l, u))| v > l && v < u));
        assert_eq!(
            r.t,
            r.responses
                .iter()
                .map(|row| row.objective)
                .fold(f64::NEG_INFINITY, f64::max)
        );
        assert!((r.lambda.iter().sum::<f64>() - 1.).abs() <= 1e-14);
        assert!(r
            .lambda
            .iter()
            .chain(r.mu.iter().flatten())
            .all(|&a| a >= 0.));
        for (i, corner) in grid.iter().enumerate() {
            let row = values(corner, x)?;
            assert_eq!(row, r.responses[i]);
            assert!(row.objective <= r.t);
            assert!(r.lambda[i] * (r.t - row.objective) <= 1e-9);
            for (&mu, &g) in r.mu[i].iter().zip(&row.constraints) {
                assert!(g <= 1e-9 && (mu * g).abs() <= 1e-9);
            }
            let adj = adjoints(corner, x)?;
            for (axis, residual) in stationarity.iter_mut().enumerate() {
                *residual += r.lambda[i] * adj.objective[axis];
                for (&mu, gradient) in r.mu[i].iter().zip(&adj.constraints) {
                    *residual += mu * gradient[axis];
                }
                for relative_step in [2e-4, 1e-4] {
                    let mut lo = x.to_vec();
                    let mut hi = x.to_vec();
                    lo[axis] -= relative_step * x[axis];
                    hi[axis] += relative_step * x[axis];
                    let left = values(corner, &lo)?;
                    let right = values(corner, &hi)?;
                    let rows =
                        |r: CornerResponse| std::iter::once(r.objective).chain(r.constraints);
                    let gradients = std::iter::once(&adj.objective).chain(&adj.constraints);
                    for (j, ((a, b), grad)) in
                        rows(left).zip(rows(right)).zip(gradients).enumerate()
                    {
                        let fd = (b - a) / (hi[axis] - lo[axis]);
                        let relative = (grad[axis] - fd).abs() / fd.abs();
                        assert!(relative <= 1e-6, "corner {i}, row {j}, axis {axis}, step {relative_step}: adj {} FD {fd}, relative {relative:e}", grad[axis]);
                        worst = worst.max(relative);
                    }
                }
            }
        }
        assert!(stationarity.iter().all(|v| v.abs() <= 1e-7));
        Ok(worst)
    }

    fn size(grid: &[Pvt], workers: usize) -> Result<MinimaxReport> {
        MinimaxConfig {
            workers,
            ..Default::default()
        }
        .solve(grid, &[1., 1.], &BOUNDS, values, adjoints)
    }

    #[test]
    fn cmos_27_corner_minimax() -> Result<()> {
        let grid = corners();
        let nominal = size(&grid[13..14], 1)?;
        let baseline = grid
            .iter()
            .map(|c| values(c, &nominal.x).map(|r| r.objective))
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max);
        let r = size(&grid, 4)?;
        let fd = check_certificate_and_gradients(&grid, &r)?;
        let unfiltered = grid.len() * (r.iterations + 1);
        println!("27 PVT corners, nominal worst {baseline:.8}, minimax {:.8} at {:?}, active {:?}, KKT {:.3e}, violation {:.3e}, complementarity {:.3e}, FD {fd:.3e}, {} values, {}/{unfiltered} corner adjoints",
            r.t, r.x, r.active_objective_corners, r.kkt_stationarity_residual,
            r.max_constraint_violation, r.complementarity_residual, r.corner_evals, r.adjoint_evals);
        assert_eq!(r.corners_total, 27);
        assert!(r.t <= 0.7 * baseline);
        assert_eq!(r.active_objective_corners, [0, 26]);
        assert!(r.lambda[0] > 0. && r.lambda[26] > 0.);
        assert!(r.mu.iter().any(|m| m[0] > 0.));
        assert!(r.max_constraint_violation <= 1e-9);
        assert!(r.kkt_stationarity_residual <= 1e-7);
        assert!(r.complementarity_residual <= 1e-9);
        assert!(5 * r.adjoint_evals <= 2 * unfiltered);
        Ok(())
    }

    #[test]
    fn deterministic_corner_order() -> Result<()> {
        let grid = corners();
        let a = size(&grid, 1)?;
        let b = size(&grid, 4)?;
        assert_eq!(a, b);
        let bits = |r: &MinimaxReport| {
            r.x.iter()
                .chain(&r.lambda)
                .chain(r.mu.iter().flatten())
                .chain([
                    &r.t,
                    &r.max_constraint_violation,
                    &r.kkt_stationarity_residual,
                    &r.complementarity_residual,
                ])
                .map(|v| v.to_bits())
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(a.sha256.len(), 64);
        println!("1T = 4T digest {}", a.sha256);
        Ok(())
    }

    #[test]
    fn constraint_only_corners_and_both_box_faces() -> Result<()> {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let calls = AtomicUsize::new(0);
        let batches = AtomicUsize::new(0);
        // Two duplicate limits are violated initially. Neither corner is
        // competitive in the objective, and the other 41 need values only.
        let grid: Vec<_> = (0..45).collect();
        let cfg = MinimaxConfig {
            workers: 4,
            ..Default::default()
        };
        let r = cfg.solve(
            &grid,
            &[0., 0.75, 0.7, 0.2],
            &[(-1., 1.), (0., 1.), (0., 1.), (0., 1.)],
            |&i, x| {
                calls.fetch_add(1, Ordering::Relaxed);
                let base = -2. * x[1] + 3. * x[2] - 4. * x[3];
                Ok(CornerResponse {
                    objective: match i {
                        0 => base + 2. * x[0],
                        44 => base - x[0],
                        _ => -20.,
                    },
                    constraints: vec![if matches!(i, 17 | 18) {
                        x[1] - 0.25
                    } else {
                        -2.
                    }],
                })
            },
            |&i, _| {
                batches.fetch_add(1, Ordering::Relaxed);
                assert!(matches!(i, 0 | 17 | 18 | 44));
                Ok(CornerResponse {
                    objective: match i {
                        0 => vec![2., -2., 3., -4.],
                        44 => vec![-1., -2., 3., -4.],
                        _ => vec![0.; 4],
                    },
                    constraints: vec![if matches!(i, 17 | 18) {
                        vec![0., 1., 0., 0.]
                    } else {
                        vec![0.; 4]
                    }],
                })
            },
        )?;
        assert_eq!(r.corner_evals, calls.into_inner());
        assert_eq!(r.adjoint_evals, batches.into_inner());
        assert_eq!(r.adjoint_evals, 4 * (r.iterations + 1));
        assert_eq!(r.active_objective_corners, [0, 44]);
        assert!(r.x[0].abs() < 1e-12 && (r.x[1] - 0.25).abs() < 1e-12);
        assert_eq!(r.x[2..], [0., 1.]);
        assert!((r.lambda[0] - 1. / 3.).abs() < 1e-12 && (r.lambda[44] - 2. / 3.).abs() < 1e-12);
        assert!((r.mu[17][0] + r.mu[18][0] - 2.).abs() < 1e-12);
        assert!(r.kkt_stationarity_residual < 1e-12);
        Ok(())
    }

    #[test]
    fn near_activity_cannot_certify_a_false_tie() -> Result<()> {
        let result = MinimaxConfig::default().solve(
            &[1., -1.],
            &[0.],
            &[(-1., 1.)],
            |&s, x| {
                Ok(CornerResponse {
                    objective: s * x[0] + if s < 0. { -5e-4 } else { 0. },
                    constraints: vec![-x[0] - 4e-4],
                })
            },
            |&s, _| {
                Ok(CornerResponse {
                    objective: vec![s],
                    constraints: vec![vec![-1.]],
                })
            },
        )?;
        assert!((result.x[0] + 2.5e-4).abs() < 1e-12);
        assert_eq!(result.lambda, [0.5, 0.5]);
        assert!(result.mu.iter().flatten().all(|&v| v == 0.));
        Ok(())
    }

    #[test]
    fn physical_widths_and_small_competing_slopes() -> Result<()> {
        let cfg = MinimaxConfig {
            kkt_tol: 1e-10,
            ..Default::default()
        };
        let line = |&s: &f64, x: &[f64]| {
            Ok(CornerResponse {
                objective: s * (x[0] - 5e-6),
                constraints: vec![],
            })
        };
        let grad = |&s: &f64, _: &[f64]| {
            Ok(CornerResponse {
                objective: vec![s],
                constraints: vec![],
            })
        };
        let solve = |slopes: &[f64]| cfg.solve(slopes, &[5e-6], &[(1e-8, 1e-5)], line, grad);
        assert_eq!(solve(&[1.])?.x, [1e-8]);
        assert_eq!(solve(&[-1.])?.x, [1e-5]);
        let tie = solve(&[1e-8, -1e-8])?;
        assert_eq!(tie.iterations, 0);
        assert!(tie.lambda.iter().all(|w| (w - 0.5).abs() < 1e-12));
        Ok(())
    }

    #[test]
    fn fail_closed() {
        let cfg = MinimaxConfig::default();
        let value = |_: &(), _: &[f64]| {
            Ok(CornerResponse {
                objective: 0.,
                constraints: vec![-1.],
            })
        };
        let grad = |_: &(), _: &[f64]| {
            Ok(CornerResponse {
                objective: vec![0.],
                constraints: vec![vec![0.]],
            })
        };
        let bounds = [(-1., 1.)];
        let run = |conf: MinimaxConfig| conf.solve(&[()], &[0.], &bounds, value, grad);
        assert!(cfg.solve(&[], &[0.], &bounds, value, grad).is_err());
        assert!(cfg.solve(&[()], &[2.], &bounds, value, grad).is_err());
        assert!(cfg.solve(&[()], &[0.], &[], value, grad).is_err());
        for b in [(1., 1.), (1., -1.), (f64::NAN, 1.), (0., f64::INFINITY)] {
            assert!(cfg.solve(&[()], &[0.], &[b], value, grad).is_err());
        }
        assert!(run(MinimaxConfig { workers: 0, ..cfg }).is_err());
        assert!(run(MinimaxConfig {
            max_iterations: 0,
            ..cfg
        })
        .is_err());
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(run(MinimaxConfig { tol: bad, ..cfg }).is_err());
            assert!(run(MinimaxConfig {
                kkt_tol: bad,
                ..cfg
            })
            .is_err());
            assert!(run(MinimaxConfig {
                active_band: bad,
                ..cfg
            })
            .is_err());
        }
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(cfg.solve(&[()], &[bad], &bounds, value, grad).is_err());
            for row in [
                CornerResponse {
                    objective: bad,
                    constraints: vec![-1.],
                },
                CornerResponse {
                    objective: 0.,
                    constraints: vec![bad],
                },
            ] {
                assert!(cfg
                    .solve(&[()], &[0.], &bounds, |_, _| Ok(row.clone()), grad)
                    .is_err());
            }
            for row in [
                CornerResponse {
                    objective: vec![bad],
                    constraints: vec![vec![0.]],
                },
                CornerResponse {
                    objective: vec![0.],
                    constraints: vec![vec![bad]],
                },
                CornerResponse {
                    objective: vec![],
                    constraints: vec![],
                },
            ] {
                assert!(cfg
                    .solve(&[()], &[0.], &bounds, value, |_, _| Ok(row.clone()))
                    .is_err());
            }
        }
        // Two different corners demand x >= 0.25 and x <= -0.25.
        let impossible = cfg.solve(
            &[1., -1.],
            &[0.],
            &bounds,
            |&s, x| {
                Ok(CornerResponse {
                    objective: x[0] * x[0],
                    constraints: vec![0.25 + s * x[0]],
                })
            },
            |&s, x| {
                Ok(CornerResponse {
                    objective: vec![2. * x[0]],
                    constraints: vec![vec![s]],
                })
            },
        );
        assert!(impossible.is_err());
    }
}
