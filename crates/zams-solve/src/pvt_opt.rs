//! Box-constrained, worst-corner transient sizing on a parameterized SPICE deck.
//!
//! Each trial starts from the same template. A forward tape gives the scalar
//! readout at every corner. Only corners in the bundle need a reverse sweep,
//! shared by all design variables and both sides of a window. Derivatives
//! hold the accepted grid and event path fixed, as in [AdjointTape].
//!
//! Coordinates are scaled by their box widths for the QP and line search.
//! Reported designs and margin derivatives retain the caller's units.
//! The projected residual certifies local first-order stationarity for
//! the selected bundle. Set the two tolerances in readout units, especially
//! for crossing times in seconds.

use crate::adjoint::{AdjointTape, TransientObjective, TransientParameter};
use crate::linear::{all_finite, parallel_indexed_jobs};
use crate::{error, Circuit, CircuitBuilder, Config, Result, Simulator, SpiceTemplate};
use std::collections::BTreeSet;

/// Supply through `.param vdd`. Bind process overrides to model-card fields,
/// e.g. `.param kn=180u` and `.model n nmos (level=1 kp={kn})`. Temperature
/// overrides both the ambient and `temp` in deck expressions.
#[derive(Clone, Debug)]
pub struct PvtCorner {
    pub name: String,
    pub temp_c: f64,
    pub vdd: f64,
    pub model_parameters: Vec<(String, f64)>,
}

/// One root parameter. List every affected primitive and its scale, e.g.
/// `("mn.w", 1e-6)` for a width in micrometers. The deck must implement
/// exactly `primitive = scale * parameter`, with no other design dependence.
/// Shared widths may drive several devices.
#[derive(Clone, Debug)]
pub struct PvtVariable {
    pub parameter: String,
    pub bounds: [f64; 2],
    pub primitives: Vec<(String, f64)>,
    /// Optional linear penalty per design unit, in margin units. Use zero
    /// for pure minimax sizing.
    pub cost: f64,
}

impl PvtVariable {
    fn width(&self) -> f64 {
        self.bounds[1] - self.bounds[0]
    }

    // Step length to the next face in range-scaled coordinates.
    fn face(&self, x: f64, d: f64) -> (f64, f64) {
        if d == 0. {
            return (x, f64::INFINITY);
        }
        let bound = if d < 0. {
            self.bounds[0]
        } else {
            self.bounds[1]
        };
        (bound, (bound - x) / self.width() / d)
    }
}

/// Positive margin means the scalar readout is inside the specification.
#[derive(Clone, Copy, Debug)]
pub enum PvtSpec {
    AtLeast(f64),
    AtMost(f64),
    Window { lower: f64, upper: f64 },
}

impl PvtSpec {
    fn valid(self) -> bool {
        match self {
            Self::AtLeast(t) | Self::AtMost(t) => t.is_finite(),
            Self::Window { lower, upper } => {
                lower.is_finite() && upper.is_finite() && lower < upper
            }
        }
    }

    // Keep both branches. A single corner can itself be at a kink.
    fn sides(self, y: f64) -> [Option<f64>; 2] {
        match self {
            Self::AtLeast(t) => [Some(y - t), None],
            Self::AtMost(t) => [None, Some(t - y)],
            Self::Window { lower, upper } => [Some(y - lower), Some(upper - y)],
        }
    }
}

/// A transient sizing problem using built-in devices and primitive axes.
pub struct PvtProblem<'a> {
    /// Grid point zero, with all sizing and PVT parameters rebound per trial.
    pub template: &'a SpiceTemplate,
    pub variables: &'a [PvtVariable],
    pub corners: &'a [PvtCorner],
    pub spec: PvtSpec,
    /// Outer workers own independent corners. Each simulator uses one
    /// device worker. Stochastic drives and shared flight logs are disabled.
    pub config: Config,
    /// Final time in seconds.
    pub stop: f64,
    /// Resolve node handles afresh after assembly. Must be deterministic.
    pub objective: &'a (dyn Fn(&Circuit) -> Result<TransientObjective> + Sync),
}

#[derive(Clone, Copy, Debug)]
pub struct PvtOptions {
    /// Absolute margin distance from the global minimum.
    pub bundle_tol: f64,
    /// Tolerance on the norm of the projected, range-scaled direction.
    pub optimality_tol: f64,
    pub max_iterations: usize,
    pub max_backtracks: usize,
    pub workers: usize,
}

impl Default for PvtOptions {
    fn default() -> Self {
        Self {
            bundle_tol: 1e-9,
            optimality_tol: 1e-9,
            max_iterations: 100,
            max_backtracks: 40,
            workers: 1,
        }
    }
}

/// Each attempted forward trajectory or reverse sweep counts as one
/// forward-equivalent solve, including unsuccessful and rejected trials.
#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub struct PvtSolves {
    pub forward: usize,
    pub adjoint: usize,
}

impl PvtSolves {
    pub fn total(self) -> usize {
        self.forward + self.adjoint
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct PvtDesign {
    pub x: Vec<f64>,
    /// Raw margins in input corner order.
    pub margins: Vec<f64>,
    pub worst_margin: f64,
    /// Worst margin less the linear cost.
    pub objective: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PvtActive {
    /// Index in `PvtProblem::corners`. At a window center both sides appear.
    pub corner: usize,
    pub upper: bool,
    /// Raw signed margin derivative, before cost and coordinate scaling.
    pub gradient: Vec<f64>,
    /// Convex weight in the minimum-norm certificate.
    pub weight: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PvtIteration {
    pub design: PvtDesign,
    pub active: Vec<PvtActive>,
    pub projected_residual: f64,
    pub solves: PvtSolves,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PvtStop {
    /// Clarke stationarity to the requested bundle and residual tolerances.
    Stationary,
    IterationLimit,
    EvaluationLimit,
    LineSearchFailed,
    /// A later numerical failure after a complete forward evaluation.
    Unresolved(String),
}

#[derive(Debug, PartialEq)]
pub struct PvtReport {
    /// Index order for both margin vectors and active planes.
    pub corner_names: Vec<String>,
    /// Highest exact objective observed, including any improving trials
    /// that missed sufficient increase. On a failure this can differ from
    /// the last fully differentiated iterate.
    pub best: PvtDesign,
    pub trace: Vec<PvtIteration>,
    pub solves: PvtSolves,
    pub stop: PvtStop,
}

struct Sample {
    tape: AdjointTape,
    objective: TransientObjective,
}

struct Point {
    design: PvtDesign,
    // Lower and upper margin distances from the global minimum.
    gaps: Vec<[Option<f64>; 2]>,
    samples: Vec<Sample>,
}

impl Point {
    fn gaps(&self) -> impl Iterator<Item = f64> + '_ {
        self.gaps.iter().flatten().flatten().copied()
    }

    // On approach to a handoff, extrapolate shrinking gaps over the last
    // accepted step. Discard the estimate once the bundle changes.
    fn next_step(&self, trial: &Self, step: f64, tol: f64) -> f64 {
        let mut next = 1_f64;
        for (gap, remaining) in self.gaps().zip(trial.gaps()) {
            if (gap <= tol) != (remaining <= tol) {
                return 1.;
            }
            if remaining > tol && remaining < 0.5 * gap && gap.is_finite() {
                next = next.min(step * (remaining / (gap - remaining)));
            }
        }
        next
    }

    // When the limiting side changes, interpolate the zero of the gap
    // between the old and new sides. The interpolation is only a trial.
    // Require a definite contraction even for a poor secant estimate.
    fn contraction(&self, trial: &Self, tol: f64) -> f64 {
        let mut before = 0.;
        let mut after = 0.;
        for (a, b) in self.gaps().zip(trial.gaps()) {
            if a == 0. {
                after = b;
            }
            if b == 0. {
                before = a;
            }
        }
        if before > tol && after > 0. && (before + after).is_finite() {
            (before / (before + after)).min(0.75)
        } else {
            0.5
        }
    }
}

struct Direction {
    planes: Vec<Vec<f64>>,
    vector: Vec<f64>,
}

// Finish the entire wave even on a failed circuit. Count every attempt and
// select errors in input order independently of worker completion order.
fn ordered<T: Send>(
    n: usize,
    workers: usize,
    run: impl Fn(usize) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    let mut slots: Vec<_> = (0..n).map(|_| None).collect();
    parallel_indexed_jobs(slots.iter_mut(), workers, |i, slot| {
        *slot = Some(run(i));
        Ok(())
    })?;
    slots.into_iter().map(Option::unwrap).collect()
}

impl PvtProblem<'_> {
    fn validate(&self, x: &[f64], options: &PvtOptions) -> Result<()> {
        if self.corners.is_empty()
            || x.is_empty()
            || self.variables.len() != x.len()
            || !self.spec.valid()
            || !(self.stop.is_finite() && self.stop > 0.)
            || self.config.flight_record_path.is_some()
            || self.config.white_noise_seed.is_some()
            || options.workers == 0
            || !(options.bundle_tol.is_finite() && options.bundle_tol >= 0.)
            || !(options.optimality_tol.is_finite() && options.optimality_tol >= 0.)
        {
            return Err(error("invalid PVT problem, target or search options"));
        }
        let mut names = BTreeSet::from(["temp".to_string(), "vdd".to_string()]);
        let mut axes = BTreeSet::new();
        for (v, &value) in self.variables.iter().zip(x) {
            let [lo, hi] = v.bounds;
            if !(lo < hi && (hi - lo).is_finite() && (lo..=hi).contains(&value))
                || !v.cost.is_finite()
                || v.parameter.trim().is_empty()
                || !names.insert(v.parameter.to_ascii_lowercase())
                || v.primitives.is_empty()
                || v.primitives.iter().any(|(axis, scale)| {
                    axis.trim().is_empty()
                        || !axes.insert(axis.to_ascii_lowercase())
                        || !scale.is_finite()
                        || *scale == 0.
                })
            {
                return Err(error(format!("invalid PVT variable {}", v.parameter)));
            }
        }
        let mut labels = BTreeSet::new();
        for c in self.corners {
            let mut fields = BTreeSet::new();
            if c.name.trim().is_empty()
                || !labels.insert(c.name.trim().to_ascii_lowercase())
                || !c.temp_c.is_finite()
                || c.temp_c <= -273.15
                || !c.vdd.is_finite()
                || c.vdd <= 0.
                || c.model_parameters.iter().any(|(key, value)| {
                    let key = key.to_ascii_lowercase();
                    !value.is_finite()
                        || key.trim().is_empty()
                        || names.contains(&key)
                        || !fields.insert(key)
                })
            {
                return Err(error(format!("invalid or duplicate PVT corner {}", c.name)));
            }
        }
        Ok(())
    }

    fn simulator(&self, x: &[f64], c: &PvtCorner) -> Result<(Simulator, TransientObjective)> {
        let mut edits = vec![("temp", c.temp_c), ("vdd", c.vdd)];
        edits.extend(c.model_parameters.iter().map(|(k, v)| (k.as_str(), *v)));
        edits.extend(
            self.variables
                .iter()
                .zip(x)
                .map(|(v, x)| (v.parameter.as_str(), *x)),
        );
        let mut circuit = CircuitBuilder::new().build()?;
        circuit.apply_parameters(self.template, 0, &edits, &Default::default())?;
        let objective = (self.objective)(&circuit)?;
        let mut config = self.config.clone();
        config.osdi_workers = 1;
        Ok((Simulator::new(circuit, config, vec![], true)?, objective))
    }

    fn forward(&self, x: &[f64], c: &PvtCorner) -> Result<(Sample, [Option<f64>; 2])> {
        let (mut sim, objective) = self.simulator(x, c)?;
        let tape = AdjointTape::record(&mut sim, self.stop)?;
        let (y, _) = tape.objective_gradient(objective, &[], 1)?;
        let sides = self.spec.sides(y);
        if !sides.iter().flatten().all(|m| m.is_finite()) {
            return Err(error("non-finite PVT margin"));
        }
        Ok((Sample { tape, objective }, sides))
    }

    fn evaluate(&self, x: Vec<f64>, workers: usize, solves: &mut PvtSolves) -> Result<Point> {
        solves.forward += self.corners.len();
        let (samples, mut gaps): (Vec<_>, Vec<_>) = ordered(self.corners.len(), workers, |i| {
            let c = &self.corners[i];
            self.forward(&x, c)
                .map_err(|e| error(format!("{e} (PVT corner {})", c.name)))
        })?
        .into_iter()
        .unzip();
        let margins: Vec<_> = gaps
            .iter()
            .map(|s| s.iter().flatten().copied().fold(f64::INFINITY, f64::min))
            .collect();
        let worst_margin = margins.iter().copied().fold(f64::INFINITY, f64::min);
        for margin in gaps.iter_mut().flatten().flatten() {
            *margin -= worst_margin;
        }
        let cost: f64 = self.variables.iter().zip(&x).map(|(v, x)| v.cost * x).sum();
        let objective = worst_margin - cost;
        if !objective.is_finite() {
            return Err(error("non-finite PVT objective"));
        }
        Ok(Point {
            design: PvtDesign {
                x,
                margins,
                worst_margin,
                objective,
            },
            samples,
            gaps,
        })
    }

    fn adjoints(
        &self,
        point: &Point,
        active: &[usize],
        workers: usize,
        solves: &mut PvtSolves,
    ) -> Result<Vec<Vec<f64>>> {
        let params: Vec<_> = self
            .variables
            .iter()
            .flat_map(|v| {
                v.primitives
                    .iter()
                    .map(|(key, _)| TransientParameter::Primitive(key.clone()))
            })
            .collect();
        solves.adjoint += active.len();
        ordered(active.len(), workers, |i| {
            let s = &point.samples[active[i]];
            let (_, partials) = s.tape.objective_gradient(s.objective, &params, 1)?;
            let mut partials = partials.iter();
            self.variables
                .iter()
                .zip(&point.design.x)
                .map(|(v, x)| {
                    let mut derivative = 0.;
                    for (key, scale) in &v.primitives {
                        let p = partials.next().unwrap();
                        let expected = scale * x;
                        if !expected.is_finite()
                            || (expected - p.nominal).abs() > 64. * f64::EPSILON * expected.abs()
                        {
                            return Err(error(format!("PVT binding mismatch for {key}")));
                        }
                        derivative += scale * p.derivative;
                    }
                    Ok(derivative)
                })
                .collect()
        })
    }

    fn direction(&self, x: &[f64], active: &mut [PvtActive]) -> Result<Direction> {
        let planes: Vec<Vec<_>> = active
            .iter()
            .map(|a| {
                self.variables
                    .iter()
                    .zip(&a.gradient)
                    .map(|(v, g)| (g - v.cost) * v.width())
                    .collect()
            })
            .collect();
        let inward: Vec<_> = self
            .variables
            .iter()
            .zip(x)
            .map(|(v, &x)| {
                if x == v.bounds[0] {
                    1.
                } else if x == v.bounds[1] {
                    -1.
                } else {
                    0.
                }
            })
            .collect();
        let (vector, weights) = minimum_norm(&planes, &inward)?;
        for (a, weight) in active.iter_mut().zip(weights) {
            a.weight = weight;
        }
        Ok(Direction { planes, vector })
    }

    fn armijo(
        &self,
        point: &Point,
        direction: &Direction,
        mut step: f64,
        options: &PvtOptions,
        report: &mut PvtReport,
        budget: usize,
    ) -> std::result::Result<(Point, f64), PvtStop> {
        let design = &point.design;
        let ray = || design.x.iter().zip(&direction.vector).zip(self.variables);
        for ((&x, &d), v) in ray() {
            step = step.min(v.face(x, d).1);
        }
        let mut failure = PvtStop::LineSearchFailed;
        for _ in 0..=options.max_backtracks {
            let x: Vec<_> = ray()
                .map(|((&x, &d), v)| {
                    let (bound, distance) = v.face(x, d);
                    if step >= distance {
                        bound
                    } else {
                        (x + step * d * v.width()).clamp(v.bounds[0], v.bounds[1])
                    }
                })
                .collect();
            if x == design.x {
                break;
            }
            // Test the actual projected displacement against every active
            // plane. Clipping and roundoff can destroy common ascent.
            let delta: Vec<_> = x
                .iter()
                .zip(&design.x)
                .zip(self.variables)
                .map(|((new, old), v)| (new - old) / v.width())
                .collect();
            let predicted = direction
                .planes
                .iter()
                .map(|g| dot(g, &delta))
                .fold(f64::INFINITY, f64::min);
            if predicted <= 0. {
                step *= 0.5;
                continue;
            }
            // Every attempt runs the complete corner set, including rejected
            // backtracks. Stop before launching any part of the next set.
            if report.solves.forward / self.corners.len() >= budget {
                return Err(PvtStop::EvaluationLimit);
            }
            let trial = match self.evaluate(x, options.workers, &mut report.solves) {
                Ok(trial) => trial,
                Err(e) => {
                    failure = PvtStop::Unresolved(e.to_string());
                    step *= 0.5;
                    continue;
                }
            };
            if trial.design.objective > report.best.objective {
                report.best = trial.design.clone();
            }
            let gain = trial.design.objective - design.objective;
            if gain > 0. && gain >= 1e-4 * predicted {
                let next_step = point.next_step(&trial, step, options.bundle_tol);
                return Ok((trial, next_step));
            }
            step *= point.contraction(&trial, options.bundle_tol);
        }
        Err(failure)
    }

    /// Maximize the worst signed margin less the specified linear cost.
    /// The initial design must lie in the box and solve at every corner.
    /// A failed trial is backtracked as a whole, never by dropping a corner.
    pub fn optimize(&self, initial: &[f64], options: &PvtOptions) -> Result<PvtReport> {
        self.optimize_with_budget(initial, options, usize::MAX)
    }

    /// Limit complete design evaluations, counting the initial corner set.
    pub fn optimize_with_budget(
        &self,
        initial: &[f64],
        options: &PvtOptions,
        budget: usize,
    ) -> Result<PvtReport> {
        self.search(initial, options, budget, |point, active, solves| {
            self.adjoints(point, active, options.workers, solves)
        })
    }

    fn search(
        &self,
        initial: &[f64],
        options: &PvtOptions,
        budget: usize,
        differentiate: impl Fn(&Point, &[usize], &mut PvtSolves) -> Result<Vec<Vec<f64>>>,
    ) -> Result<PvtReport> {
        if budget == 0 {
            return Err(error("PVT requires a positive design budget"));
        }
        self.validate(initial, options)?;
        let mut solves = PvtSolves::default();
        let mut point = self.evaluate(initial.to_vec(), options.workers, &mut solves)?;
        let mut report = PvtReport {
            corner_names: self.corners.iter().map(|c| c.name.clone()).collect(),
            best: point.design.clone(),
            trace: Vec::new(),
            solves,
            stop: PvtStop::IterationLimit,
        };
        let mut step = 1.;
        for iteration in 0..=options.max_iterations {
            let near = |gap| gap <= options.bundle_tol;
            let corners: Vec<_> = (0..self.corners.len())
                .filter(|&i| point.gaps[i].iter().any(|side| side.is_some_and(near)))
                .collect();
            let derivatives = match differentiate(&point, &corners, &mut report.solves) {
                Ok(d) => d,
                Err(e) if iteration == 0 => return Err(e),
                Err(e) => {
                    report.stop = PvtStop::Unresolved(e.to_string());
                    break;
                }
            };
            // Release every old tape before recording line-search trials.
            point.samples.clear();
            let mut active = Vec::new();
            for (corner, dy) in corners.into_iter().zip(derivatives) {
                for (side, gap) in point.gaps[corner].iter().enumerate() {
                    if gap.is_some_and(near) {
                        active.push(PvtActive {
                            corner,
                            upper: side == 1,
                            gradient: dy.iter().map(|g| if side == 1 { -g } else { *g }).collect(),
                            weight: 0.,
                        });
                    }
                }
            }
            let mut direction = match self.direction(&point.design.x, &mut active) {
                Ok(d) => d,
                Err(e) => {
                    report.stop = PvtStop::Unresolved(e.to_string());
                    break;
                }
            };
            let residual = norm(&direction.vector);
            report.trace.push(PvtIteration {
                design: point.design.clone(),
                active,
                projected_residual: residual,
                solves: report.solves,
            });
            if residual <= options.optimality_tol {
                report.stop = PvtStop::Stationary;
                break;
            }
            if iteration == options.max_iterations {
                break;
            }
            // Normalize to make trial lengths independent of readout units.
            for d in &mut direction.vector {
                *d /= residual;
            }
            match self.armijo(&point, &direction, step, options, &mut report, budget) {
                Ok(next) => (point, step) = next,
                Err(stop) => {
                    report.stop = stop;
                    break;
                }
            }
        }
        Ok(report)
    }
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0_f64, |s, &v| s.hypot(v))
}

// Minimum-norm point on an affine face. Eliminate the first weight and
// solve min ||g0 + [g1-g0 ...] a|| by twice-orthogonalized QR. A supported
// bound normal can cancel its coordinate freely in this subproblem.
fn affine_weights(
    g: &[Vec<f64>],
    face: &[usize],
    blocked: &[bool],
    weights: &mut [f64],
) -> Result<()> {
    let base = &g[face[0]];
    let mut q: Vec<Vec<f64>> = Vec::new();
    let mut columns = Vec::new();
    for &i in &face[1..] {
        let mut v: Vec<_> = g[i]
            .iter()
            .zip(base)
            .zip(blocked)
            .map(|((a, b), fixed)| if *fixed { 0. } else { a - b })
            .collect();
        let original = norm(&v);
        let mut r = vec![0.; q.len()];
        for _ in 0..2 {
            for (entry, u) in r.iter_mut().zip(&q) {
                let t = dot(u, &v);
                *entry += t;
                for (v, u) in v.iter_mut().zip(u) {
                    *v -= t * u;
                }
            }
        }
        let length = norm(&v);
        if length <= 64. * f64::EPSILON * original || !length.is_finite() {
            return Err(error("rank deficient PVT bundle face"));
        }
        for a in &mut v {
            *a /= length;
        }
        weights[i] = -dot(&v, base);
        q.push(v);
        r.push(length);
        columns.push(r);
    }
    let mut first = 1.;
    for (&i, r) in face[1..].iter().zip(columns).rev() {
        weights[i] /= r[r.len() - 1];
        first -= weights[i];
        for (&j, a) in face[1..].iter().zip(&r[..r.len() - 1]) {
            weights[j] -= a * weights[i];
        }
    }
    weights[face[0]] = first;
    Ok(())
}

// Wolfe active-set QP. Minimize ||sum_i w_i g_i + sum_j mu_j r_j||²,
// w >= 0, sum w = 1, mu >= 0. The r_j are inward unit normals at the
// current box faces. Eliminating mu projects the *combination* onto the
// feasible tangent cone. The optimal vector d satisfies g_i.d >= d.d for
// every plane and r_j.d >= 0 for every bound. These inequalities certify
// common ascent, or stationarity when d vanishes.
fn minimum_norm(gradients: &[Vec<f64>], inward: &[f64]) -> Result<(Vec<f64>, Vec<f64>)> {
    let k = gradients.len();
    let n = inward.len();
    let scale = gradients.iter().map(|g| norm(g)).fold(0., f64::max);
    if !scale.is_finite() || gradients.iter().any(|g| !all_finite(g)) {
        return Err(error("non-finite PVT gradient"));
    }
    let mut weights = vec![0.; k + n];
    weights[0] = 1.;
    if scale == 0. {
        weights.truncate(k);
        return Ok((vec![0.; n], weights));
    }
    let g: Vec<Vec<_>> = gradients
        .iter()
        .map(|row| row.iter().map(|x| x / scale).collect())
        .collect();
    let mut face = vec![0];
    let mut blocked = vec![false; n];
    for (j, &sign) in inward.iter().enumerate() {
        if sign * g[0][j] < 0. {
            blocked[j] = true;
            weights[k + j] = -sign * g[0][j];
        }
    }

    for _ in 0..64 * (k + n) {
        let mut target = vec![0.; k + n];
        affine_weights(&g, &face, &blocked, &mut target)?;
        let mut d = vec![0.; n];
        for &i in &face {
            for (v, a) in d.iter_mut().zip(&g[i]) {
                *v += target[i] * a;
            }
        }
        for (j, fixed) in blocked.iter().enumerate() {
            if *fixed {
                target[k + j] = -inward[j] * d[j];
                d[j] = 0.;
            }
        }
        if !all_finite(&target) || !all_finite(&d) {
            return Err(error("non-finite PVT face projection"));
        }

        // If the affine minimizer is outside the current face, move to
        // the first zero coefficient, drop it and re-solve the smaller face.
        let hit = target
            .iter()
            .enumerate()
            .filter(|(_, t)| **t < 0.)
            .map(|(i, t)| (i, weights[i] / (weights[i] - t)))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((leaving, alpha)) = hit {
            for (w, t) in weights.iter_mut().zip(target) {
                *w = (*w + alpha * (t - *w)).max(0.);
            }
            weights[leaving] = 0.;
            if leaving < k {
                face.retain(|&i| i != leaving);
            } else {
                blocked[leaving - k] = false;
            }
            continue;
        }
        weights = target;

        // Test the KKT inequalities in input order. Scale the roundoff
        // allowance by the contributing terms. An unrelated large plane
        // must not hide a violation among small slopes.
        let length = norm(&d);
        let tol = 128. * f64::EPSILON * face.iter().map(|&i| weights[i] * norm(&g[i])).sum::<f64>();
        let mut violation = tol;
        let mut enter = None;
        for (i, row) in g.iter().enumerate() {
            let gap = length * length - dot(row, &d);
            if gap > violation {
                violation = gap;
                enter = Some(i);
            }
        }
        for (j, sign) in inward.iter().enumerate() {
            let gap = -sign * d[j];
            if gap > violation {
                violation = gap;
                enter = Some(k + j);
            }
        }
        if enter.is_none() || length <= tol {
            for (a, sign) in d.iter_mut().zip(inward) {
                *a = if *a * sign < 0. { 0. } else { *a * scale };
            }
            weights.truncate(k);
            return Ok((d, weights));
        }
        let i = enter.unwrap();
        if i >= k {
            blocked[i - k] = true;
        } else if face.contains(&i) {
            return Err(error("PVT face failed optimality check"));
        } else {
            face.push(i);
        }
    }
    Err(error("PVT direction QP did not converge"))
}

#[cfg(test)]
mod tests {
    use super::*;

    const START: [f64; 3] = [3., 4., 10.];
    const H: f64 = 1. / 68_719_476_736.;

    fn fixture() -> Result<(SpiceTemplate, [PvtVariable; 3], [PvtCorner; 5])> {
        let deck = format!(
            ".param vdd=1.2 kn=180u kp=80u wn=3 wp=4 rl=10
.options reltol=1e-10 abstol=1e-15 vntol=1e-12
Vdd rail 0 {{vdd}}
Vg in 0 PWL(0 {{vdd}} {} {{vdd}} {} 0)
Mn out in 0 0 nmod W={{wn*1u}} L=0.5u
Mp out in rail rail pmod W={{wp*1u}} L=0.5u
.model nmod NMOS(level=1 kp={{kn}} vto=0.38 lambda=0.03 cox=3m)
.model pmod PMOS(level=1 kp={{kp}} vto=-0.38 lambda=0.03 cox=3m)
Rload rail out {{rl*1k}}
Cload out 0 100f
Dload out 0 junction
.model junction D(is=1e-16 n=1.5 cjo=3f)",
            4. * H,
            12. * H
        );
        let template = SpiceTemplate::from_stream(deck.lines().map(|line| (line, None)))?;
        let variables = [
            ("wn", [2.5, 6.], "mn.w", 1e-6),
            ("wp", [3., 12.], "mp.w", 1e-6),
            ("rl", [4., 20.], "rload", 1e3),
        ]
        .map(|(parameter, bounds, axis, scale)| PvtVariable {
            parameter: parameter.into(),
            bounds,
            primitives: vec![(axis.into(), scale)],
            cost: 0.,
        });
        let corners = [
            ("TT", 27., 1.20, 180e-6, 80e-6),
            ("SS", 100., 1.08, 145e-6, 64e-6),
            ("FF", -20., 1.32, 215e-6, 96e-6),
            ("SF", 27., 1.20, 162e-6, 88e-6),
            ("FS", 27., 1.20, 198e-6, 72e-6),
        ]
        .map(|(name, temp_c, vdd, kn, kp)| PvtCorner {
            name: name.into(),
            temp_c,
            vdd,
            model_parameters: vec![("kn".into(), kn), ("kp".into(), kp)],
        });
        Ok((template, variables, corners))
    }

    fn problem<'a>(
        template: &'a SpiceTemplate,
        variables: &'a [PvtVariable],
        corners: &'a [PvtCorner],
    ) -> PvtProblem<'a> {
        PvtProblem {
            template,
            variables,
            corners,
            spec: PvtSpec::Window {
                lower: 0.3,
                upper: 0.9,
            },
            config: Config {
                adaptive: false,
                initial_step: H,
                max_step: H,
                rtol: 1e-10,
                atol: 1e-12,
                ..Config::default()
            },
            stop: 20. * H,
            objective: &|c| Ok(TransientObjective::Terminal(c.node("out").unwrap())),
        }
    }

    // Independent forward-only readout on the fixed grid. The perturbed
    // deck remains smooth just outside the design box at a binding bound.
    fn voltage(p: &PvtProblem<'_>, x: &[f64], i: usize) -> Result<f64> {
        let (mut sim, objective) = p.simulator(x, &p.corners[i])?;
        let TransientObjective::Terminal(out) = objective else {
            unreachable!()
        };
        sim.advance(p.stop)?;
        Ok(sim.voltage(out))
    }

    fn coordinate_fd(
        p: &PvtProblem<'_>,
        x: &[f64],
        corner: usize,
        relative_step: f64,
    ) -> Result<Vec<f64>> {
        (0..x.len())
            .map(|j| {
                let mut plus = x.to_vec();
                let mut minus = x.to_vec();
                plus[j] += relative_step * x[j];
                minus[j] -= relative_step * x[j];
                Ok((voltage(p, &plus, corner)? - voltage(p, &minus, corner)?)
                    / (plus[j] - minus[j]))
            })
            .collect()
    }

    // Same starting point, QP, stopping rules and Armijo tests. Re-evaluate
    // all corners at each positive and negative coordinate perturbation.
    fn naive_minimax(p: &PvtProblem<'_>, options: &PvtOptions) -> Result<PvtReport> {
        p.search(&START, options, usize::MAX, |point, active, solves| {
            let x = &point.design.x;
            let mut all = Vec::new();
            for i in 0..p.corners.len() {
                all.push(coordinate_fd(p, x, i, 1e-5)?);
                solves.forward += 2 * x.len();
            }
            Ok(active.iter().map(|&i| all[i].clone()).collect())
        })
    }

    #[test]
    fn five_corner_minimax() -> Result<()> {
        let (template, variables, corners) = fixture()?;
        let p = problem(&template, &variables, &corners);
        let options = PvtOptions::default();
        let report = p.optimize(&START, &options)?;
        let first = &report.trace[0];
        assert_eq!(report.corner_names, ["TT", "SS", "FF", "SF", "FS"]);
        // SS starts on the low side and FF on the high side. Moving
        // uphill for FF alone initially sacrifices SS margin.
        assert_eq!(first.active.len(), 1);
        assert_eq!(first.active[0].corner, 2);
        assert!(first.active[0].upper && voltage(&p, &START, 1)? < 0.6);
        let ss = coordinate_fd(&p, &START, 1, 1e-5)?;
        assert!(dot(&ss, &first.active[0].gradient) < 0.);
        let last = report.trace.last().unwrap();
        assert_eq!(report.stop, PvtStop::Stationary, "{last:?}");
        assert_eq!(report.best, last.design);
        for (i, &margin) in report.best.margins.iter().enumerate() {
            let y = voltage(&p, &report.best.x, i)?;
            assert!((margin - (y - 0.3).min(0.9 - y)).abs() < 1e-12);
        }
        assert!(last.design.worst_margin > first.design.worst_margin + 0.01);
        assert!(report
            .trace
            .windows(2)
            .all(|t| t[0].design.worst_margin < t[1].design.worst_margin));
        assert_eq!(
            last.active.iter().map(|a| a.corner).collect::<Vec<_>>(),
            [1, 2]
        );
        assert!(!last.active[0].upper && last.active[1].upper);
        assert!(last.active.iter().all(|a| a.weight > 0.));
        assert!(last.active[0].gradient[2] * last.active[1].gradient[2] < 0.);
        assert!((last.design.margins[1] - last.design.margins[2]).abs() <= options.bundle_tol);
        assert!(last.projected_residual <= options.optimality_tol);
        assert_eq!(report.solves, last.solves);
        assert_eq!(
            report.solves.adjoint,
            report.trace.iter().map(|t| t.active.len()).sum::<usize>()
        );
        assert_eq!(report.solves.forward % corners.len(), 0);

        // Independent box KKT certificate. Every free coordinate cancels.
        // On a binding bound the combined gradient must point outwards.
        let mut worst_error = 0_f64;
        for t in &report.trace {
            assert!(t.active.iter().all(|a| a.weight >= 0.));
            assert!((t.active.iter().map(|a| a.weight).sum::<f64>() - 1.).abs() < 1e-12);
            let mut d = Vec::new();
            for (j, v) in variables.iter().enumerate() {
                let x = t.design.x[j];
                let [lo, hi] = v.bounds;
                assert!((lo..=hi).contains(&x));
                let g: f64 = t.active.iter().map(|a| a.weight * a.gradient[j]).sum();
                let projected = if x == lo {
                    g.max(0.)
                } else if x == hi {
                    g.min(0.)
                } else {
                    g
                };
                d.push(projected * (hi - lo));
            }
            assert!((norm(&d) - t.projected_residual).abs() < 1e-12);
            for a in &t.active {
                let slope: f64 = variables
                    .iter()
                    .zip(&a.gradient)
                    .zip(&d)
                    .map(|((v, g), d)| (v.bounds[1] - v.bounds[0]) * g * d)
                    .sum();
                assert!(slope >= dot(&d, &d) - 1e-12);
                for step in [2e-5, 1e-5] {
                    let fd = coordinate_fd(&p, &t.design.x, a.corner, step)?;
                    for (&adjoint, dy) in a.gradient.iter().zip(fd) {
                        let reference = if a.upper { -dy } else { dy };
                        let relative = ((adjoint - reference) / reference).abs();
                        assert!(
                            relative <= 1e-6 && (adjoint - reference).abs() <= 1e-6,
                            "{a:?} at {:?}, step {step}, fd={reference}, relative={relative}",
                            t.design.x
                        );
                        worst_error = worst_error.max(relative);
                    }
                }
            }
        }
        let baseline = naive_minimax(&p, &options)?;
        assert_eq!(baseline.stop, PvtStop::Stationary);
        assert!((baseline.best.worst_margin - report.best.worst_margin).abs() <= 1e-7);
        assert!(report.solves.total() < baseline.solves.total());
        eprintln!("5-corner margin {:.9} -> {:.9} V, SS/FF residual {:.3e}, max relative FD error {:.3e}, solves {} vs {}",
            first.design.worst_margin, report.best.worst_margin, last.projected_residual, worst_error,
            report.solves.total(), baseline.solves.total());
        Ok(())
    }

    #[test]
    fn wider_box_allows_a_third_corner_to_take_over() -> Result<()> {
        let (template, mut variables, corners) = fixture()?;
        variables[0].bounds[0] = 1.;
        let p = problem(&template, &variables, &corners);
        let report = p.optimize(
            &START,
            &PvtOptions {
                max_iterations: 180,
                ..Default::default()
            },
        )?;
        let final_bundle = &report.trace.last().unwrap().active;
        assert_eq!(
            final_bundle.iter().map(|a| a.corner).collect::<Vec<_>>(),
            [2, 4]
        );
        assert!(report
            .trace
            .iter()
            .any(|t| t.active.iter().any(|a| a.corner == 1)));
        assert!(report
            .trace
            .iter()
            .any(|t| t.active.iter().any(|a| a.corner == 4)));
        assert_eq!(report.stop, PvtStop::Stationary);
        Ok(())
    }

    #[test]
    fn one_and_four_workers_are_bit_exact() -> Result<()> {
        let (template, variables, corners) = fixture()?;
        let p = problem(&template, &variables, &corners);
        let run = |workers| {
            p.optimize(
                &START,
                &PvtOptions {
                    workers,
                    ..Default::default()
                },
            )
        };
        let serial = run(1)?;
        let parallel = run(4)?;
        assert_eq!(serial.stop, PvtStop::Stationary);
        assert_eq!(serial, parallel);
        // Include signed zero in the comparison, also for every trace entry.
        let bits = |report: &PvtReport| {
            let mut values = Vec::new();
            for d in std::iter::once(&report.best).chain(report.trace.iter().map(|t| &t.design)) {
                values.extend_from_slice(&d.x);
                values.extend_from_slice(&d.margins);
                values.extend([d.worst_margin, d.objective]);
            }
            for t in &report.trace {
                values.push(t.projected_residual);
                for a in &t.active {
                    values.extend_from_slice(&a.gradient);
                    values.push(a.weight);
                }
            }
            values.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        assert_eq!(bits(&serial), bits(&parallel));
        Ok(())
    }

    #[test]
    fn invalid_inputs_fail_closed() -> Result<()> {
        let (template, mut variables, mut corners) = fixture()?;
        let options = PvtOptions::default();
        let reject = |p: PvtProblem<'_>| assert!(p.optimize(&START, &options).is_err());
        reject(problem(&template, &variables, &[]));
        for spec in [
            PvtSpec::AtLeast(f64::NAN),
            PvtSpec::AtMost(f64::NAN),
            PvtSpec::Window {
                lower: 0.,
                upper: f64::NAN,
            },
            PvtSpec::Window {
                lower: 1.,
                upper: 0.,
            },
        ] {
            reject(PvtProblem {
                spec,
                ..problem(&template, &variables, &corners)
            });
        }
        let p = problem(&template, &variables, &corners);
        assert!(p.optimize(&[f64::NAN, 4., 10.], &options).is_err());
        assert!(p
            .optimize(
                &START,
                &PvtOptions {
                    workers: 0,
                    ..options
                }
            )
            .is_err());
        corners[4].name = "ss".into();
        reject(problem(&template, &variables, &corners));
        corners[4].name = "FS".into();
        for bounds in [[3., 3.], [4., 3.], [0., f64::INFINITY]] {
            variables[0].bounds = bounds;
            reject(problem(&template, &variables, &corners));
        }
        variables[0].bounds = [1., 6.];
        variables[0].primitives[0].1 = 1.;
        reject(problem(&template, &variables, &corners));
        Ok(())
    }

    #[test]
    fn one_sided_cost_and_two_sides_of_one_corner() -> Result<()> {
        let (template, mut variables, corners) = fixture()?;
        let options = PvtOptions::default();
        let mut p = problem(&template, &variables[1..2], &corners[..1]);
        let center = voltage(&p, &[4.], 0)?;
        p.spec = PvtSpec::Window {
            lower: center - 0.1,
            upper: center + 0.1,
        };
        let tie = p.optimize(&[4.], &options)?;
        assert_eq!(tie.stop, PvtStop::Stationary);
        assert_eq!(tie.trace[0].active.len(), 2);
        assert_eq!(
            tie.solves,
            PvtSolves {
                forward: 1,
                adjoint: 1
            }
        );

        p.spec = PvtSpec::AtLeast(0.);
        let high = p.optimize(&[4.], &options)?;
        assert_eq!(high.stop, PvtStop::Stationary);
        assert_eq!(high.best.x, [12.]);
        p.spec = PvtSpec::AtMost(1.);
        let low = p.optimize(&[4.], &options)?;
        assert_eq!(low.stop, PvtStop::Stationary);
        assert_eq!(low.best.x, [3.]);

        variables[1].cost = 1.;
        let mut p = problem(&template, &variables[1..2], &corners[..1]);
        p.spec = PvtSpec::AtLeast(0.);
        let penalized = p.optimize(&[4.], &options)?;
        assert_eq!(penalized.best.x, [3.]);
        assert_eq!(penalized.best.objective, penalized.best.worst_margin - 3.);
        Ok(())
    }

    #[test]
    fn failed_corner_preserves_the_complete_incumbent() -> Result<()> {
        let (template, variables, corners) = fixture()?;
        let mut p = problem(&template, &variables, &corners);
        p.objective = &|c| {
            let mn = c.mos1_instance("mn").unwrap();
            if mn.kp > 200e-6 && (mn.w - 3e-6).abs() > 1e-11 {
                return Err(error("readout unavailable"));
            }
            Ok(TransientObjective::Terminal(c.node("out").unwrap()))
        };
        let report = p.optimize(
            &START,
            &PvtOptions {
                workers: 4,
                max_backtracks: 2,
                ..Default::default()
            },
        )?;
        assert!(matches!(report.stop, PvtStop::Unresolved(ref cause) if cause.contains("FF")));
        assert_eq!(report.best, report.trace[0].design);
        assert_eq!(report.best.x, START);
        assert_eq!(report.best.margins.len(), corners.len());
        assert_eq!(report.solves.forward, 4 * corners.len());
        assert_eq!(report.solves.adjoint, 1);
        Ok(())
    }

    #[test]
    fn bundle_qp() -> Result<()> {
        let g = [
            vec![-1., 0., 1.],
            vec![0., -1., 1.],
            vec![1., 1., 1.],
            vec![1., 1., 1.],
        ];
        let (d, w) = minimum_norm(&g, &[0.; 3])?;
        assert!(d[0].hypot(d[1]) < 1e-14 && (d[2] - 1.).abs() < 1e-14);
        assert!(w[..3].iter().all(|v| (v - 1. / 3.).abs() < 1e-14));
        assert_eq!(w[3], 0.);
        let (d, w) = minimum_norm(&[vec![-2., 1.], vec![1., -1.]], &[1., 0.])?;
        assert!(norm(&d) < 1e-14 && (w[0] - 0.5).abs() < 1e-14);
        // The initially blocked first coordinate must re-enter the free set.
        let (d, w) = minimum_norm(&[vec![-1., 1.], vec![2., -1.]], &[1., 0.])?;
        assert!((d[0] - 2. / 13.).abs() < 1e-14);
        assert!((d[1] - 3. / 13.).abs() < 1e-14);
        assert!((w[1] - 5. / 13.).abs() < 1e-14);

        // A large plane with zero weight must not mask cancellation
        // between two small slopes.
        let (d, w) = minimum_norm(&[vec![1e-8], vec![-1e-8], vec![1.]], &[0.])?;
        assert!(norm(&d) < 1e-20 && (w[0] - 0.5).abs() < 1e-14);
        Ok(())
    }
}
