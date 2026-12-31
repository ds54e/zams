//! Correlated worst-case distance for smooth specifications `g(x, s) <= 0`.
//!
//! Factor the physical covariance once, then search in independent standard
//! normals. The adjoint callback returns *both* partials at the same bias.
//! The envelope derivative assumes a regular, isolated nearest point.
//! Positive tangent curvature establishes a strict local minimum. Even with
//! off-axis restarts, the search cannot exclude a closer disconnected failure
//! mode. Model distinct modes as separate specs.
//!
//! Keep the Gaussian coordinates fixed across designs. For design-dependent
//! Pelgrom scaling, use a random mismatch coefficient in `s` and differentiate
//! its area scaling in the callback at fixed coefficient.

use crate::circuit::compensated_sum;
use crate::linear::{all_finite, symmetric_jacobi, Backend};
use crate::{error, BranchPool, Circuit, Node, Result};
use std::collections::BTreeMap;

// Reuse the box-constrained epigraph solver with every spec in the model.
use Wcp as Surface;
#[expect(clippy::duplicate_mod, reason = "dbeta's epigraph solver is private")]
#[path = "dbeta/qp.rs"]
mod qp;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps its digest module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

fn dot(x: &[f64], y: &[f64]) -> f64 {
    compensated_sum(x.iter().zip(y).map(|(a, b)| a * b))
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0_f64, |r, &v| r.hypot(v))
}

fn shifted(u: &[f64], direction: &[f64], step: f64) -> Vec<f64> {
    u.iter().zip(direction).map(|(x, d)| x + step * d).collect()
}

/// Physical parameter mean and unpivoted lower Cholesky factor. The order
/// of the parameters fixes the independent axes used for variance ranking.
#[derive(Clone, Debug)]
pub struct Gaussian {
    mean: Vec<f64>,
    lower: Vec<Vec<f64>>,
}

impl Gaussian {
    /// Require a finite, symmetric covariance with strictly positive pivots
    /// resolved at the scale of each diagonal. Never add diagonal jitter.
    pub fn new(mean: &[f64], covariance: &[Vec<f64>]) -> Result<Self> {
        let n = mean.len();
        if n == 0
            || !all_finite(mean)
            || covariance.len() != n
            || covariance.iter().any(|r| r.len() != n || !all_finite(r))
        {
            return Err(error("invalid Gaussian mean or covariance"));
        }
        let mut lower: Vec<Vec<f64>> = Vec::with_capacity(n);
        for (i, row) in covariance.iter().enumerate() {
            let mut l = Vec::with_capacity(i + 1);
            for (j, prev) in lower.iter().enumerate() {
                if row[j] != covariance[j][i] {
                    return Err(error("asymmetric process covariance"));
                }
                l.push((row[j] - dot(&l, &prev[..j])) / prev[j]);
            }
            let pivot = row[i] - dot(&l, &l);
            if !pivot.is_finite() || pivot <= 8. * f64::EPSILON * n as f64 * row[i].abs() {
                return Err(error("process covariance must be positive definite"));
            }
            l.push(pivot.sqrt());
            lower.push(l);
        }
        Ok(Self {
            mean: mean.to_vec(),
            lower,
        })
    }

    fn physical(&self, u: &[f64]) -> Vec<f64> {
        self.mean
            .iter()
            .zip(&self.lower)
            .map(|(m, l)| m + dot(l, u))
            .collect()
    }

    // Chain rule for s = mean + L u. No covariance inverse is needed.
    fn pullback(&self, ds: &[f64]) -> Vec<f64> {
        (0..ds.len())
            .map(|j| compensated_sum(self.lower.iter().zip(ds).skip(j).map(|(l, g)| l[j] * g)))
            .collect()
    }
}

/// One scalar constraint and the two partial derivatives from one adjoint.
/// The pass side includes zero. `grad_s` is in physical parameter order.
#[derive(Clone, Debug)]
pub struct SpecEval {
    pub g: f64,
    pub grad_x: Vec<f64>,
    pub grad_s: Vec<f64>,
}

/// Chain rule for a named element parameter at the current design and corner.
/// Each sparse entry gives an axis and the derivative of the element value
/// with respect to that axis. Several devices may share a global parameter.
#[derive(Clone, Debug)]
pub struct DcParameter {
    pub name: String,
    pub design: Vec<(usize, f64)>,
    pub process: Vec<(usize, f64)>,
}

impl SpecEval {
    /// Evaluate `scale * (readout - limit)` with a single DC adjoint. Use a
    /// negative scale for a lower limit. MOS1 W/L are in metres and VTH0
    /// follows the signed SPICE convention. Include all varying parameters.
    /// Use the exact labels returned by [Circuit::dc_sensitivity] and supply
    /// the dimensions in design, process order.
    pub fn dc(
        circuit: &Circuit,
        output: (Node, Node),
        backend: &Backend,
        limit: f64,
        scale: f64,
        [nx, ns]: [usize; 2],
        parameters: &[DcParameter],
    ) -> Result<Self> {
        let table = circuit.dc_sensitivity(output, backend)?;
        let point = table
            .points
            .first()
            .ok_or_else(|| error("empty DC sensitivity table"))?;
        if point.derivatives.len() != table.parameters.len() {
            return Err(error("DC sensitivity column count mismatch"));
        }
        let mut columns = BTreeMap::new();
        for ((name, _), derivative) in table.parameters.iter().zip(&point.derivatives) {
            if columns.insert(name, scale * derivative.re).is_some() {
                return Err(error(format!("ambiguous DC sensitivity for {name}")));
            }
        }
        let mut grad_x = vec![0.; nx];
        let mut grad_s = vec![0.; ns];
        for p in parameters {
            let partial = columns
                .get(&p.name)
                .ok_or_else(|| error(format!("missing DC sensitivity for {}", p.name)))?;
            for (gradient, map) in [(&mut grad_x, &p.design), (&mut grad_s, &p.process)] {
                for &(axis, weight) in map {
                    *gradient
                        .get_mut(axis)
                        .ok_or_else(|| error("invalid WCD parameter axis"))? += partial * weight;
                }
            }
        }
        let evaluation = Self {
            g: scale * (point.output.re - limit),
            grad_x,
            grad_s,
        };
        evaluation.validate(nx, ns)?;
        Ok(evaluation)
    }

    fn validate(&self, nx: usize, ns: usize) -> Result<()> {
        if self.grad_x.len() != nx
            || self.grad_s.len() != ns
            || !self.g.is_finite()
            || !all_finite(&self.grad_x)
            || !all_finite(&self.grad_s)
        {
            return Err(error("invalid WCD value or adjoint partials"));
        }
        Ok(())
    }
}

/// A checked boundary point for one specification.
#[derive(Clone, Debug)]
pub struct Wcp {
    /// Signed distance in standard deviations, positive for a passing mean.
    pub beta: f64,
    /// Independent standard-normal coordinates.
    pub u: Vec<f64>,
    /// Physical corner, in the same order as the supplied mean.
    pub s: Vec<f64>,
    /// Envelope derivative of signed beta in design order.
    pub gradient: Vec<f64>,
    /// Squared direction cosines in independent-axis order. At zero distance
    /// use the limiting squared unit normal.
    pub alpha_squared: Vec<f64>,
    /// Indices into `alpha_squared`, largest first, ties by original index.
    pub ranking: Vec<usize>,
    /// Signed boundary error in specification units.
    pub g: f64,
    /// Norm of the component of u tangent to the boundary, in sigma.
    pub kkt_residual: f64,
    /// Smallest eigenvalue of the tangent Hessian of the Lagrangian for
    /// half the squared distance. By convention 1 for an empty tangent space.
    pub min_tangent_curvature: f64,
}

const KKT_TOL: f64 = 1e-11;
// Keep numerical zero out of the strict second-order sufficient condition.
const CURVATURE_FLOOR: f64 = 1e-9;

enum Candidate {
    Minimum(Wcp),
    Restart {
        u: Vec<f64>,
        direction: Vec<f64>,
        curvature: f64,
    },
}

struct Iterate {
    u: Vec<f64>,
    s: Vec<f64>,
    spec: SpecEval,
    grad_u: Vec<f64>,
    normal: Vec<f64>,
    scale: f64,
    projection: f64,
    tangent: f64,
    residual: f64,
}

impl Iterate {
    fn new(
        process: &Gaussian,
        design: &[f64],
        u: Vec<f64>,
        evaluate: &impl Fn(&[f64], &[f64]) -> Result<SpecEval>,
    ) -> Result<Self> {
        let s = process.physical(&u);
        if !all_finite(&u) || !all_finite(&s) {
            return Err(error("non-finite WCD corner"));
        }
        let spec = evaluate(design, &s)?;
        spec.validate(design.len(), u.len())?;
        let grad_u = process.pullback(&spec.grad_s);
        let scale = norm(&grad_u);
        if !scale.is_finite() || scale == 0. {
            return Err(error("zero or non-finite WCD process normal"));
        }
        let normal: Vec<_> = grad_u.iter().map(|g| g / scale).collect();
        let projection = dot(&u, &normal);
        let tangent = u
            .iter()
            .zip(&normal)
            .fold(0_f64, |r, (v, n)| r.hypot(v - projection * n));
        let residual = tangent.hypot(spec.g / scale);
        if !residual.is_finite() {
            return Err(error("non-finite WCD optimality residual"));
        }
        Ok(Self {
            u,
            s,
            spec,
            grad_u,
            normal,
            scale,
            projection,
            tangent,
            residual,
        })
    }

    // At u = beta n the multiplier of g is -beta / ||grad_u||, including
    // when the mean fails. Restrict I - beta Hess(g) / ||grad_u|| to n^perp.
    fn tangent_curvature(
        &self,
        beta: f64,
        at: &impl Fn(Vec<f64>) -> Result<Iterate>,
    ) -> Result<(f64, Vec<f64>)> {
        let m = self.u.len() - 1;
        if m == 0 || beta == 0. {
            return Ok((1., Vec::new()));
        }
        // Reflect n to +/- e_m without cancellation. The other columns of
        // the Householder matrix are an orthonormal basis for the tangent.
        let mut v = self.normal.clone();
        v[m] += 1_f64.copysign(v[m]);
        let factor = 2. / dot(&v, &v);
        let basis: Vec<_> = (0..m)
            .map(|j| {
                let mut t: Vec<_> = v.iter().map(|x| -factor * v[j] * x).collect();
                t[j] += 1.;
                t
            })
            .collect();
        let mut matrix = vec![vec![0.; m]; m];
        for (j, t) in basis.iter().enumerate() {
            // Difference the pulled-back adjoints before normalizing by
            // the fixed boundary scale. Steps are in standard deviations.
            let central = |h: f64| -> Result<Vec<f64>> {
                let plus = at(shifted(&self.u, t, h))?;
                let minus = at(shifted(&self.u, t, -h))?;
                if plus.s == self.s || minus.s == self.s {
                    return Err(error("WCD curvature perturbation rounded to zero"));
                }
                Ok(plus
                    .grad_u
                    .iter()
                    .zip(minus.grad_u)
                    .map(|(a, b)| ((a - b) / self.scale) / (2. * h))
                    .collect())
            };
            // Cancel the leading O(h²) bias, important near zero curvature.
            let coarse = central(1e-3)?;
            let mut fine = central(5e-4)?;
            for (f, c) in fine.iter_mut().zip(coarse) {
                *f += (*f - c) / 3.;
            }
            for (i, tangent) in basis.iter().enumerate() {
                matrix[i][j] = -beta * dot(tangent, &fine);
            }
            matrix[j][j] += 1.;
        }
        for i in 0..m {
            if !all_finite(&matrix[i]) {
                return Err(error("non-finite WCD tangent Hessian"));
            }
            for j in 0..i {
                let value = matrix[i][j].midpoint(matrix[j][i]);
                matrix[i][j] = value;
                matrix[j][i] = value;
            }
        }
        let vectors = symmetric_jacobi(&mut matrix)
            .ok_or_else(|| error("WCD tangent curvature eigensolve failed"))?;
        let mut k = 0;
        for (i, row) in matrix.iter().enumerate() {
            if !row[i].is_finite() {
                return Err(error("non-finite WCD tangent curvature"));
            }
            if row[i] < matrix[k][k] {
                k = i;
            }
        }
        // Lift the minimum eigenvector through the orthonormal basis.
        let mut direction = vec![0.; self.u.len()];
        for (&weight, t) in vectors[k].iter().zip(&basis) {
            for (d, x) in direction.iter_mut().zip(t) {
                *d += weight * x;
            }
        }
        Ok((matrix[k][k], direction))
    }

    fn on_surface(&self) -> bool {
        self.spec.g.abs() <= 1e-12 && (self.spec.g / self.scale).abs() <= KKT_TOL
    }

    // A positive-definite SQP model can stall on a flat or descending
    // ridge. Minimize the local quadratic along its weakest tangent mode
    // within one sigma, then restore feasibility along the new normal.
    fn tangent_step(&self, at: &impl Fn(Vec<f64>) -> Result<Iterate>) -> Result<Option<Self>> {
        let (curvature, direction) = self.tangent_curvature(self.projection, at)?;
        let slope = dot(&self.u, &direction);
        if slope == 0. {
            return Ok(None);
        }
        let mut step = if curvature > slope.abs() {
            -slope / curvature
        } else {
            -slope.signum()
        };
        let radius = norm(&self.u);
        for _ in 0..16 {
            let mut next = at(shifted(&self.u, &direction, step))?;
            for _ in 0..3 {
                if next.on_surface() {
                    break;
                }
                next = at(shifted(&next.u, &next.normal, -next.spec.g / next.scale))?;
            }
            // Near a minimum the decrease in distance can round away.
            // On a ridge, allow descent even as the tangent slope grows.
            if next.on_surface()
                && (next.residual < 0.5 * self.residual || norm(&next.u) < radius - 2. * KKT_TOL)
            {
                return Ok(Some(next));
            }
            step *= 0.5;
        }
        Ok(None)
    }

    fn finish(self, nominal: f64, at: &impl Fn(Vec<f64>) -> Result<Iterate>) -> Result<Candidate> {
        let distance = norm(&self.u);
        if !distance.is_finite()
            || (nominal != 0.
                && (self.projection == 0. || self.projection.signum() == nominal.signum()))
        {
            return Err(error("WCD boundary has the wrong orientation"));
        }
        let beta = if nominal == 0. {
            0.
        } else {
            distance.copysign(-nominal)
        };
        let (min_tangent_curvature, direction) = self.tangent_curvature(beta, at)?;
        if min_tangent_curvature <= CURVATURE_FLOOR {
            return Ok(Candidate::Restart {
                u: self.u,
                direction,
                curvature: min_tangent_curvature,
            });
        }
        // At stationarity u = beta n. Differentiate g(x, mean + L u) = 0
        // to eliminate the motion of the corner. Reuse this exact adjoint.
        let gradient: Vec<_> = self.spec.grad_x.iter().map(|g| -g / self.scale).collect();
        if !all_finite(&gradient) {
            return Err(error("non-finite WCD envelope gradient"));
        }
        let alpha_squared: Vec<_> = if distance == 0. {
            self.normal.iter().map(|v| v * v).collect()
        } else {
            self.u.iter().map(|v| (v / distance).powi(2)).collect()
        };
        let mut ranking: Vec<_> = (0..self.u.len()).collect();
        ranking.sort_by(|&a, &b| alpha_squared[b].total_cmp(&alpha_squared[a]));
        Ok(Candidate::Minimum(Wcp {
            beta,
            u: self.u,
            s: self.s,
            gradient,
            alpha_squared,
            ranking,
            g: self.spec.g,
            kkt_residual: self.tangent,
            min_tangent_curvature,
        }))
    }
}

// Limited-memory inverse BFGS for the equality-constrained SQP polish.
// Both gradients in the secant use the *same* multiplier, estimated at
// the new point. Reject nearly singular or negative curvature updates.
struct Secant {
    step: Vec<f64>,
    change: Vec<f64>,
    curvature: f64,
}

impl Secant {
    fn between(old: &Iterate, new: &Iterate) -> Option<Self> {
        let step: Vec<_> = new.u.iter().zip(&old.u).map(|(b, a)| b - a).collect();
        let change: Vec<_> = step
            .iter()
            .zip(&new.normal)
            .zip(&old.normal)
            .map(|((d, b), a)| d - new.projection * (b - a * (old.scale / new.scale)))
            .collect();
        let curvature = dot(&step, &change);
        (curvature.is_finite() && curvature > 1e-8 * norm(&step) * norm(&change)).then_some(Self {
            step,
            change,
            curvature,
        })
    }
}

fn inverse_product(history: &[Secant], x: &[f64]) -> Vec<f64> {
    let mut v = x.to_vec();
    let mut alpha = Vec::with_capacity(history.len());
    for pair in history.iter().rev() {
        let a = dot(&pair.step, &v) / pair.curvature;
        alpha.push(a);
        for (entry, y) in v.iter_mut().zip(&pair.change) {
            *entry -= a * y;
        }
    }
    for (pair, a) in history.iter().zip(alpha.into_iter().rev()) {
        let b = dot(&pair.change, &v) / pair.curvature;
        for (entry, d) in v.iter_mut().zip(&pair.step) {
            *entry += (a - b) * d;
        }
    }
    v
}

// Solve B d + u = lambda n, n.d = -g/scale by eliminating lambda.
// Starting with B = I gives the HL-RF projection. Backtrack against
// 0.5 |u|² + c |g| with c above the estimated multiplier magnitude.
fn line_search(
    p: &Iterate,
    history: &[Secant],
    evaluate: &impl Fn(Vec<f64>) -> Result<Iterate>,
) -> Result<Option<Iterate>> {
    let hu = inverse_product(history, &p.u);
    let hn = inverse_product(history, &p.normal);
    let denominator = dot(&p.normal, &hn);
    if !denominator.is_finite() || denominator <= 0. {
        return Ok(None);
    }
    let lambda = (dot(&p.normal, &hu) - p.spec.g / p.scale) / denominator;
    let direction: Vec<_> = hn.iter().zip(hu).map(|(a, b)| lambda * a - b).collect();
    let square = dot(&direction, &direction);
    let linear = dot(&p.u, &direction);
    let penalty = 2. * lambda.abs().max(1.);
    let slope = linear - penalty * (p.spec.g.abs() / p.scale);
    if !square.is_finite() || square == 0. || !slope.is_finite() {
        return Ok(None);
    }
    let mut t = 1.;
    for _ in 0..32 {
        let next = evaluate(shifted(&p.u, &direction, t))?;
        let change = t * (linear + 0.5 * t * square)
            + penalty * ((next.spec.g.abs() - p.spec.g.abs()) / p.scale);
        // Close to the point, roundoff in the spec can dominate a quadratic
        // merit decrease. Also allow contraction of the full KKT residual.
        if (slope < 0. && change <= 1e-4 * t * slope) || next.residual < 0.5 * p.residual {
            return Ok(Some(next));
        }
        t *= 0.5;
    }
    Ok(None)
}

fn search(
    mut p: Iterate,
    nominal: f64,
    at: &impl Fn(Vec<f64>) -> Result<Iterate>,
) -> Result<Candidate> {
    if nominal == 0. {
        return p.finish(nominal, at);
    }
    let mut history = Vec::new();
    for _ in 0..128 {
        let mut next = line_search(&p, &history, at)?;
        // Pay for curvature only if a feasible iterate cannot make
        // progress on the full KKT residual with the secant model.
        if p.u.len() > 1
            && p.on_surface()
            && next.as_ref().is_none_or(|q| q.residual >= 0.5 * p.residual)
        {
            next = p.tangent_step(at)?.or(next);
        }
        let next = match next {
            Some(next) => next,
            None if !history.is_empty() => {
                history.clear();
                continue;
            }
            None => break,
        };
        // Also bound the normal error in sigma to avoid accepting a tiny
        // but badly scaled spec far from the boundary.
        if next.spec.g.abs() <= 1e-12 && next.residual <= KKT_TOL {
            return next.finish(nominal, at);
        }
        if let Some(pair) = Secant::between(&p, &next) {
            if history.len() == 8 {
                history.remove(0);
            }
            history.push(pair);
        }
        p = next;
    }
    Err(error(format!(
        "WCD search did not converge (g={:e}, tangent={:e})",
        p.spec.g, p.tangent
    )))
}

/// Seek the nearest regular boundary from the nominal design. The callback
/// receives `(design, physical_parameters)`, including off-boundary probes
/// for the tangent Hessian and the opposite process tail. Require feasibility,
/// stationarity and minimum tangent curvature above 1e-9. A failed opposite-tail
/// probe returns an error because the distance remains unchecked.
pub fn find_wcp(
    process: &Gaussian,
    design: &[f64],
    evaluate: impl Fn(&[f64], &[f64]) -> Result<SpecEval>,
) -> Result<Wcp> {
    if design.is_empty() || !all_finite(design) {
        return Err(error("invalid WCD design"));
    }
    let at = |u| Iterate::new(process, design, u, &evaluate);
    let start = at(vec![0.; process.mean.len()])?;
    let nominal = start.spec.g;
    let mut best = local_minimum(start, nominal, &at)?;
    if nominal == 0. {
        return Ok(best);
    }

    // A strict minimum on one branch says nothing about the opposite
    // tail. Reflect in independent normal coordinates, where equal radii
    // have equal distance even for correlated physical parameters.
    const MAX_REFINEMENTS: usize = 16;
    for refinements in 0..=MAX_REFINEMENTS {
        let opposite = at(best.u.iter().map(|u| -u).collect()).map_err(|e| {
            error(format!(
                "WCD opposite-tail probe failed at beta={}: {e}",
                best.beta
            ))
        })?;
        if opposite.spec.g.signum() == nominal.signum()
            || opposite.spec.g.abs() / opposite.scale <= 2. * KKT_TOL
        {
            return Ok(best);
        }
        if refinements == MAX_REFINEMENTS {
            break;
        }
        // The opposite sample already crossed the limit inside this radius.
        // Do not certify the old distance if refinement lost that branch.
        let other = local_minimum(opposite, nominal, &at)?;
        if other.beta.abs() >= best.beta.abs() {
            return Err(error("WCD could not isolate the closer opposite boundary"));
        }
        best = other;
    }
    Err(error("WCD opposite-tail refinement limit reached"))
}

fn local_minimum(
    start: Iterate,
    nominal: f64,
    at: &impl Fn(Vec<f64>) -> Result<Iterate>,
) -> Result<Wcp> {
    let solve = |p| search(p, nominal, at);
    let (u, direction, curvature) = match solve(start)? {
        Candidate::Minimum(p) => return Ok(p),
        Candidate::Restart {
            u,
            direction,
            curvature,
        } => (u, direction, curvature),
    };

    // Try both signs at two radii with fresh SQP histories. A nearly flat
    // ridge can satisfy the residual tolerance a little way off its axis,
    // so require a distance decrease resolved beyond both normal errors.
    let distance = norm(&u);
    let mut limit = distance - 2. * KKT_TOL;
    let mut best = None;
    for factor in [0.25, -0.25, 1., -1.] {
        let seed = shifted(&u, &direction, factor * distance.min(1.));
        if let Ok(Candidate::Minimum(p)) = at(seed).and_then(solve) {
            if p.beta.abs() < limit {
                limit = p.beta.abs();
                best = Some(p);
            }
        }
    }
    best.ok_or_else(|| {
        error(format!(
            "WCD tangent curvature {curvature:e} failed the strict minimum check and no restart found a closer minimum"
        ))
    })
}

/// Solve independent specs in parallel, always returning declaration order.
/// The callback receives `(spec_index, design, physical_parameters)`.
pub fn find_wcps(
    process: &Gaussian,
    design: &[f64],
    specs: usize,
    workers: usize,
    evaluate: impl Fn(usize, &[f64], &[f64]) -> Result<SpecEval> + Sync,
) -> Result<Vec<Wcp>> {
    if specs == 0 {
        return Err(error("no WCD specifications"));
    }
    BranchPool::map_sweep(
        specs,
        workers,
        || Ok(()),
        |_, k| find_wcp(process, design, |x, s| evaluate(k, x, s)),
    )
}

/// Best accepted design and the actual corners evaluated there.
#[derive(Clone, Debug)]
pub struct CenteredDesign {
    pub design: Vec<f64>,
    pub corners: Vec<Wcp>,
    /// Worst signed distance before the first centering step.
    pub initial_min_beta: f64,
    /// The epigraph model predicts no further significant improvement.
    pub stationary: bool,
    /// Nonlinear evaluations after the initial design, including rejections.
    pub trials: usize,
    pub accepted: usize,
}

impl CenteredDesign {
    pub fn min_beta(&self) -> f64 {
        self.corners
            .iter()
            .map(|p| p.beta)
            .fold(f64::INFINITY, f64::min)
    }

    /// Canonical little-endian binary64 result digest, independent of workers.
    /// The original v1 format excludes the added tangent curvature diagnostic.
    pub fn sha256(&self) -> String {
        let mut bytes = b"zams.wcd/1".to_vec();
        let append = |bytes: &mut Vec<u8>, values: &[f64]| {
            bytes.extend((values.len() as u64).to_le_bytes());
            for v in values {
                bytes.extend(v.to_le_bytes());
            }
        };
        append(&mut bytes, &self.design);
        bytes.extend((self.corners.len() as u64).to_le_bytes());
        for p in &self.corners {
            append(&mut bytes, &[p.beta, p.g, p.kkt_residual]);
            for values in [&p.u, &p.s, &p.gradient, &p.alpha_squared] {
                append(&mut bytes, values);
            }
            for &index in &p.ranking {
                bytes.extend((index as u64).to_le_bytes());
            }
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

/// Locally maximize the smallest signed beta within physical design bounds.
/// In box-width coordinates solve the regularized epigraph subproblem
/// `max t - ||d||²/2` subject to every `t <= beta_k + grad_k.d` and the
/// trust box. All specs are re-solved before accepting a step. Returns the
/// best verified design on stationarity, small radius or trial exhaustion.
pub fn center_design(
    process: &Gaussian,
    initial: &[f64],
    bounds: &[[f64; 2]],
    specs: usize,
    workers: usize,
    max_trials: usize,
    evaluate: impl Fn(usize, &[f64], &[f64]) -> Result<SpecEval> + Sync,
) -> Result<CenteredDesign> {
    if initial.is_empty()
        || initial.len() != bounds.len()
        || !initial
            .iter()
            .zip(bounds)
            .all(|(x, &[lo, hi])| lo < hi && (hi - lo).is_finite() && (lo..=hi).contains(x))
    {
        return Err(error("invalid WCD design bounds or starting point"));
    }
    let solve = |x: &[f64]| find_wcps(process, x, specs, workers, &evaluate);
    let corners = solve(initial)?;
    let mut best = CenteredDesign {
        design: initial.to_vec(),
        initial_min_beta: corners.iter().map(|p| p.beta).fold(f64::INFINITY, f64::min),
        corners,
        stationary: false,
        trials: 0,
        accepted: 0,
    };
    let mut radius = 0.125_f64;
    while best.trials < max_trials && radius >= 1e-9 {
        let mut ordered: Vec<_> = best.corners.iter().collect();
        ordered.sort_by(|a, b| a.beta.total_cmp(&b.beta));
        let (trial, predicted) = qp::propose(&ordered, &best.design, bounds, radius)?;
        let old = best.min_beta();
        if predicted <= 1e-11 * (1. + old.abs()) {
            best.stationary = true;
            break;
        }
        let corners = solve(&trial)?;
        best.trials += 1;
        let worst = corners.iter().map(|p| p.beta).fold(f64::INFINITY, f64::min);
        let ratio = (worst - old) / predicted;
        if ratio >= 0.1 {
            best.design = trial;
            best.corners = corners;
            best.accepted += 1;
            if ratio >= 0.75 {
                radius = (2. * radius).min(1.);
            }
        } else {
            radius *= 0.5;
        }
    }
    Ok(best)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};

    const K: usize = 4;
    // Wn, Ln, Wp, Lp in micrometres, then the two degeneration resistances in ohms.
    const START: [f64; 6] = [10., 1., 24., 1., 400., 400.];
    const BOUNDS: [[f64; 2]; 6] = [
        [8., 16.],
        [0.8, 1.3],
        [16., 32.],
        [0.8, 1.3],
        [240., 550.],
        [240., 550.],
    ];

    fn process() -> Result<Gaussian> {
        // Global N/P threshold magnitudes, KP, lambda, resistor multipliers,
        // then four independent pairs of local A_VT and relative A_KP.
        let mut mean = [0.; 16];
        mean[..8].copy_from_slice(&[0.42, 0.42, 180e-6, 90e-6, 0.05, 0.05, 1., 1.]);
        let mut sigma = [0.; 16];
        sigma[..8].copy_from_slice(&[0.004, 0.004, 2.7e-6, 1.35e-6, 0.0025, 0.0025, 0.012, 0.012]);
        for pair in sigma[8..].as_chunks_mut::<2>().0 {
            *pair = [0.006, 0.018];
        }
        // One shared wafer factor plus strictly positive independent variance.
        let mut loading = [0.; 16];
        loading[..8].copy_from_slice(&[0.55, 0.55, -0.4, -0.4, 0.4, 0.4, 0.5, 0.5]);
        let covariance: Vec<Vec<_>> = (0..16)
            .map(|i| {
                (0..16)
                    .map(|j| {
                        let correlation = if i == j { 1. } else { loading[i] * loading[j] };
                        sigma[i] * sigma[j] * correlation
                    })
                    .collect()
            })
            .collect();
        let process = Gaussian::new(&mean, &covariance)?;
        // Independently reconstruct every entry with plain row products.
        let mut max_error = 0_f64;
        for (i, row) in covariance.iter().enumerate() {
            for (j, &expected) in row.iter().enumerate() {
                let entry: f64 = (0..=i.min(j))
                    .map(|k| process.lower[i][k] * process.lower[j][k])
                    .sum();
                let err = (entry - expected).abs();
                assert!(err <= 1e-14, "covariance[{i}][{j}] error={err:e}");
                max_error = max_error.max(err);
            }
        }
        println!("16x16 covariance max error={max_error:e}");
        Ok(process)
    }

    // Complementary common-source stage. Each half has a driven transistor
    // and a smaller class-A bias device sharing the degeneration resistor.
    // The load returns to a stiff common-mode reference.
    fn stage(k: usize, x: &[f64], s: &[f64]) -> Result<SpecEval> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-17, 1e-14)?;
        let dd = b.node("dd");
        let cm = b.node("cm");
        let input = b.node("in");
        let out = b.node("out");
        let supply = b.voltage(dd, GROUND, Source::Dc(1.8));
        b.voltage(cm, GROUND, Source::Dc(0.9));
        b.voltage(input, GROUND, Source::Dc([0.82, 0.98, 0.9, 0.9][k]));
        b.resistor(out, cm, 3300.);
        let mut parameters = Vec::new();
        for j in 0..2 {
            let (kind, rail, sign) = if j == 0 {
                (MosType::Nmos, GROUND, 1.)
            } else {
                (MosType::Pmos, dd, -1.)
            };
            let source = b.node(["sn", "sp"][j]);
            let resistance = x[4 + j] * s[6 + j];
            let resistor = ["rn", "rp"][j];
            b.resistor(source, rail, resistance);
            b.record_sens_resistor(resistor, resistance, 1.);
            parameters.push(DcParameter {
                name: resistor.into(),
                design: vec![(4 + j, s[6 + j])],
                process: vec![(6 + j, x[4 + j])],
            });
            let w = 2 * j;
            let l = w + 1;
            for (i, (gate, fraction)) in [(input, 1.), (cm, 0.4)].into_iter().enumerate() {
                let name = format!("m{j}{i}");
                let vt = 8 + 4 * j + 2 * i;
                let kp = vt + 1;
                let inv_root_area = 1. / (fraction * x[w] * x[l]).sqrt();
                let mut m = Mos1::new(kind, out, gate, source, rail);
                m.w = fraction * x[w] * 1e-6;
                m.l = x[l] * 1e-6;
                m.vth = s[j] + s[vt] * inv_root_area;
                m.kp = s[2 + j] * (1. + s[kp] * inv_root_area);
                m.lambda = s[4 + j];
                b.named_mos1(&name, m);
                // Differentiate the local Pelgrom shifts as well as W/L.
                let area_grad =
                    |shift: f64| vec![(w, -0.5 * shift / x[w]), (l, -0.5 * shift / x[l])];
                let mut add = |axis, design, process| {
                    parameters.push(DcParameter {
                        name: format!("{name}.{axis}"),
                        design,
                        process,
                    })
                };
                add("w", vec![(w, fraction * 1e-6)], vec![]);
                add("l", vec![(l, 1e-6)], vec![]);
                add(
                    "vth0",
                    area_grad(sign * s[vt] * inv_root_area),
                    vec![(j, sign), (vt, sign * inv_root_area)],
                );
                add(
                    "kp",
                    area_grad(s[2 + j] * s[kp] * inv_root_area),
                    vec![
                        (2 + j, 1. + s[kp] * inv_root_area),
                        (kp, s[2 + j] * inv_root_area),
                    ],
                );
                add("lambda", vec![], vec![(4 + j, 1.)]);
            }
        }
        let (output, limit, scale) = match k {
            0 => ((out, GROUND), 1.06, -1.),          // high swing
            1 => ((out, GROUND), 0.74, 1.),           // low swing
            2 => ((supply, GROUND), -290e-6, -1.8e3), // quiescent power in mW
            _ => ((dd, out), 0.76, -1.),              // upper rail headroom at zero signal
        };
        SpecEval::dc(
            &b.build()?,
            output,
            &Backend::Auto,
            limit,
            scale,
            [x.len(), s.len()],
            &parameters,
        )
    }

    fn verify_corner(process: &Gaussian, k: usize, x: &[f64], p: &Wcp) -> Result<()> {
        let fresh = stage(k, x, &p.s)?;
        assert!(fresh.g.abs() <= 1e-12 && p.g == fresh.g);
        // Reconstruct s and the unit normal independently in row order.
        let mut q = [0.; 16];
        for (i, row) in process.lower.iter().enumerate() {
            let mut s = process.mean[i];
            for (j, &l) in row.iter().enumerate() {
                s += l * p.u[j];
                q[j] += l * fresh.grad_s[i];
            }
            assert!((s - p.s[i]).abs() < 1e-14);
        }
        assert!(fresh.grad_s.iter().all(|v| *v != 0.));
        let length = q.iter().map(|g| g * g).sum::<f64>().sqrt();
        let normal = q.map(|g| g / length);
        let projection: f64 = p.u.iter().zip(normal).map(|(u, n)| u * n).sum();
        let tangent =
            p.u.iter()
                .zip(normal)
                .map(|(u, n)| (u - projection * n).powi(2))
                .sum::<f64>()
                .sqrt();
        assert!(tangent <= 1e-10 && p.kkt_residual <= 1e-10);
        assert!((projection - p.beta).abs() < 1e-10);
        assert!(p.min_tangent_curvature > CURVATURE_FLOOR);
        assert!((p.alpha_squared.iter().sum::<f64>() - 1.).abs() < 1e-13);
        assert!(p
            .ranking
            .windows(2)
            .all(|ij| p.alpha_squared[ij[0]] >= p.alpha_squared[ij[1]]));
        for (a, u) in p.alpha_squared.iter().zip(&p.u) {
            assert!((a - (u / p.beta).powi(2)).abs() < 1e-14);
        }
        Ok(())
    }

    fn center(process: &Gaussian, workers: usize) -> Result<CenteredDesign> {
        center_design(process, &START, &BOUNDS, K, workers, 64, stage)
    }

    // Differentiate the unconstrained physical response even when the
    // centering box is active. The circuit still admits both perturbations.
    fn verify_gradient(process: &Gaussian, k: usize, design: &[f64], p: &Wcp) -> Result<f64> {
        let mut worst_error = 0_f64;
        assert_eq!(p.gradient.len(), design.len());
        for (i, &gradient) in p.gradient.iter().enumerate() {
            // Both central differences start each perturbed WCP at the
            // mean. No reuse of the corner, multiplier or search history.
            let shifted = |step: f64| -> Result<f64> {
                let mut x = design.to_vec();
                x[i] += step;
                Ok(find_wcp(process, &x, |x, s| stage(k, x, s))?.beta)
            };
            let h = 1e-4 * design[i];
            let mut fd = [0.; 2];
            for (value, step) in fd.iter_mut().zip([h, h / 2.]) {
                *value = (shifted(step)? - shifted(-step)?) / (2. * step);
            }
            for reference in [fd[0], fd[1], (4. * fd[1] - fd[0]) / 3.] {
                let relative = ((gradient - reference) / reference).abs();
                assert!(
                    relative <= 1e-6,
                    "k={k} x[{i}] adjoint={gradient} fd={reference} relative={relative:e}"
                );
                worst_error = worst_error.max(relative);
            }
        }
        Ok(worst_error)
    }

    #[test]
    fn cmos_wcp_envelope_and_six_sigma_centering() -> Result<()> {
        let process = process()?;
        let initial = find_wcps(&process, &START, K, 1, stage)?;
        let mut worst_error = 0_f64;
        for (k, p) in initial.iter().enumerate() {
            verify_corner(&process, k, &START, p)?;
            println!(
                "initial k={k} beta={:.9} g={:.2e} tangent={:.2e} curvature={:.6}",
                p.beta, p.g, p.kkt_residual, p.min_tangent_curvature
            );
            worst_error = worst_error.max(verify_gradient(&process, k, &START, p)?);
        }
        let low = initial.iter().map(|p| p.beta).fold(f64::INFINITY, f64::min);
        assert!(low > 0. && low < 3.5);
        let best = center(&process, 4)?;
        println!(
            "centered x={:?}, accepted {}/{}",
            best.design, best.accepted, best.trials
        );
        for (k, p) in best.corners.iter().enumerate() {
            verify_corner(&process, k, &best.design, p)?;
            worst_error = worst_error.max(verify_gradient(&process, k, &best.design, p)?);
            println!(
                "centered k={k} beta={:.9} g={:.2e} tangent={:.2e} curvature={:.6}",
                p.beta, p.g, p.kkt_residual, p.min_tangent_curvature
            );
        }
        assert!(best.min_beta() >= 6.);
        // All four constraints compete at the solution.
        assert!(best.corners.iter().all(|p| p.beta - best.min_beta() < 1e-7));
        assert!(best
            .design
            .iter()
            .zip(BOUNDS)
            .all(|(v, [l, u])| (l..=u).contains(v)));

        let failing = [9., 1., 26., 1., 400., 350.];
        assert!(stage(1, &failing, &process.mean)?.g > 0.);
        let negative = find_wcp(&process, &failing, |x, s| stage(1, x, s))?;
        verify_corner(&process, 1, &failing, &negative)?;
        assert!(negative.beta < 0.);
        worst_error = worst_error.max(verify_gradient(&process, 1, &failing, &negative)?);
        println!(
            "failing low swing beta={:.9}, max relative FD error={worst_error:.3e}",
            negative.beta
        );
        Ok(())
    }

    #[test]
    fn one_and_four_workers_match_bit_for_bit() -> Result<()> {
        fn same_bits(a: &[f64], b: &[f64]) {
            assert!(a
                .iter()
                .map(|x| x.to_bits())
                .eq(b.iter().map(|x| x.to_bits())));
        }
        fn same_corners(a: &[Wcp], b: &[Wcp]) {
            assert_eq!(a.len(), K);
            assert_eq!(b.len(), K);
            for (p, q) in a.iter().zip(b) {
                same_bits(
                    &[p.beta, p.g, p.kkt_residual, p.min_tangent_curvature],
                    &[q.beta, q.g, q.kkt_residual, q.min_tangent_curvature],
                );
                same_bits(&p.u, &q.u);
                same_bits(&p.s, &q.s);
                same_bits(&p.gradient, &q.gradient);
                same_bits(&p.alpha_squared, &q.alpha_squared);
                assert_eq!(p.ranking, q.ranking);
            }
        }
        let process = process()?;
        same_corners(
            &find_wcps(&process, &START, K, 1, stage)?,
            &find_wcps(&process, &START, K, 4, stage)?,
        );
        let one = center(&process, 1)?;
        let four = center(&process, 4)?;
        same_bits(&one.design, &four.design);
        same_corners(&one.corners, &four.corners);
        assert_eq!((one.trials, one.accepted), (four.trials, four.accepted));
        assert_eq!(one.sha256(), four.sha256());
        println!("1T = 4T, SHA-256 {}", one.sha256());
        Ok(())
    }

    #[test]
    fn correlated_plane_both_signs_and_zero_and_curved_sqp() -> Result<()> {
        // L = [[2,0],[-0.5,1.5]]. The transformed normal is (1,3).
        let correlated = Gaussian::new(&[1., 2.], &[vec![4., -1.], vec![-1., 2.5]])?;
        for x in [9., 5., 1.] {
            let calls = std::cell::Cell::new(0);
            let p = find_wcp(&correlated, &[x], |x, s| {
                calls.set(calls.get() + 1);
                Ok(SpecEval {
                    g: s[0] + 2. * s[1] - x[0],
                    grad_x: vec![-1.],
                    grad_s: vec![1., 2.],
                })
            })?;
            // Four tangent probes and one opposite-tail check at nonzero
            // distance. The gradient uses the original boundary evaluation.
            assert_eq!(calls.get(), if x == 5. { 1 } else { 7 });
            assert_eq!(p.min_tangent_curvature, 1.);
            assert!((p.beta - (x - 5.) / 10_f64.sqrt()).abs() < 1e-14);
            assert!((p.gradient[0] - 1. / 10_f64.sqrt()).abs() < 1e-14);
            assert!((p.s[0] - (1. + 0.2 * (x - 5.))).abs() < 1e-14);
            assert!((p.s[1] - (2. + 0.4 * (x - 5.))).abs() < 1e-14);
            assert!((p.alpha_squared[1] - 0.9).abs() < 1e-14);
            assert_eq!(p.ranking, [1, 0]);
        }

        // A parabola with an unstable unit HL-RF iteration. At (1,2) its
        // normal is (1/2,1) and the squared distance is strictly convex.
        let unit = Gaussian::new(&[0., 0.], &[vec![1., 0.], vec![0., 1.]])?;
        let p = find_wcp(&unit, &[1.96875], |x, s| {
            let d = s[0] - 1.125;
            Ok(SpecEval {
                g: s[1] - x[0] - 2. * d * d,
                grad_x: vec![-1.],
                grad_s: vec![-4. * d, 1.],
            })
        })?;
        assert!((p.u[0] - 1.).abs() < 1e-10 && (p.u[1] - 2.).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn opposite_tail_probe_reports_nonphysical_corner() -> Result<()> {
        let process = Gaussian::new(&[10.], &[vec![1.]])?;
        let err = find_wcp(&process, &[22.], |x, s| {
            if s[0] <= 0. {
                return Err(error("nonpositive resistance"));
            }
            Ok(SpecEval {
                g: s[0] - x[0],
                grad_x: vec![-1.],
                grad_s: vec![1.],
            })
        })
        .unwrap_err()
        .to_string();
        assert!(
            err.contains("opposite-tail probe failed at beta=12"),
            "{err}"
        );
        assert!(err.contains("nonpositive resistance"), "{err}");
        Ok(())
    }

    #[test]
    fn opposite_tail_rechecks_each_closer_minimum() -> Result<()> {
        let process = Gaussian::new(&[0.], &[vec![1.]])?;
        // The nominal tangent lands at +3. Its mirror leads to -1.5,
        // whose own mirror is inside the failure interval starting at +1.
        let p = find_wcp(&process, &[3.], |x, s| {
            let t = s[0];
            let (extra, slope) = if t < 0. {
                (2. * t * t, 4. * t)
            } else {
                let q = t * (3. - t);
                (0.5 * q * q, q * (3. - 2. * t))
            };
            Ok(SpecEval {
                g: t - x[0] + extra,
                grad_x: vec![-1.],
                grad_s: vec![1. + slope],
            })
        })?;
        assert!((p.u[0] - 1.).abs() < 1e-11, "{p:?}");
        assert!((p.beta - 1.).abs() < 1e-11, "{p:?}");
        Ok(())
    }

    fn even_mismatch(x: &[f64], s: &[f64]) -> Result<SpecEval> {
        Ok(SpecEval {
            g: s[1] - x[0] + s[0] * s[0],
            grad_x: vec![-1.],
            grad_s: vec![2. * s[0], 1.],
        })
    }

    #[test]
    fn even_mismatch_escapes_stationary_maximum() -> Result<()> {
        let unit = Gaussian::new(&[0., 0.], &[vec![1., 0.], vec![0., 1.]])?;
        let p = find_wcp(&unit, &[2.], even_mismatch)?;
        // On the boundary ||u||² = (u[0]² - 1.5)² + 1.75.
        let beta = 1.75_f64.sqrt();
        println!(
            "even mismatch u={:?} beta={} gradient={} curvature={}",
            p.u, p.beta, p.gradient[0], p.min_tangent_curvature
        );
        assert!((p.beta - beta).abs() <= 1e-11, "{p:?}");
        assert!((p.u[0].abs() - 1.5_f64.sqrt()).abs() <= 1e-11);
        assert!((p.u[1] - 0.5).abs() <= 1e-11);
        assert!((p.gradient[0] - 1. / (2. * beta)).abs() <= 1e-10);
        assert!((p.min_tangent_curvature - 6. / 7.).abs() <= 1e-10);
        Ok(())
    }

    #[test]
    fn restarts_choose_the_nearer_branch_for_either_skew() -> Result<()> {
        let unit = Gaussian::new(&[0., 0.], &[vec![1., 0.], vec![0., 1.]])?;
        // A cubic term brings one branch closer than the symmetric minimum.
        // Reversing the skew swaps which restart reaches it.
        for skew in [-0.125, 0.125] {
            let p = find_wcp(&unit, &[2.], |x, s| {
                let t = s[0];
                Ok(SpecEval {
                    g: s[1] - x[0] + t * t * (1. + skew * t),
                    grad_x: vec![-1.],
                    grad_s: vec![t * (2. + 3. * skew * t), 1.],
                })
            })?;
            assert!(skew * p.u[0] > 0. && p.beta < 1.75_f64.sqrt());
        }
        Ok(())
    }

    #[test]
    fn even_mismatch_rejects_zero_tangent_curvature() -> Result<()> {
        let unit = Gaussian::new(&[0., 0.], &[vec![1., 0.], vec![0., 1.]])?;
        // At x = 1/2 the two minima merge. The distance squared is
        // 1/4 + u[0]^4, so the sole stationary point has zero curvature.
        let err = find_wcp(&unit, &[0.5], even_mismatch).unwrap_err();
        assert!(err.to_string().contains("tangent curvature"));
        Ok(())
    }

    #[test]
    fn failing_mean_escapes_mixed_tangent_saddle() -> Result<()> {
        let process = Gaussian::new(
            &[0.; 3],
            &[vec![4., 0., 0.], vec![0., 1., 0.], vec![0., 0., 0.25]],
        )?;
        // In u coordinates the axial Hessian has positive diagonal (1/4)
        // but eigenvalue -1/2 along (1,1,0). Only that mode breaks symmetry.
        let p = find_wcp(&process, &[0.75], |x, s| {
            let sum = 0.5 * s[0] + s[1];
            Ok(SpecEval {
                g: x[0] - 2. * s[2] - 0.5 * sum * sum,
                grad_x: vec![1.],
                grad_s: vec![-0.5 * sum, -sum, -2.],
            })
        })?;
        assert!((p.beta + 0.5_f64.sqrt()).abs() <= 1e-11);
        assert!((p.u[0] - p.u[1]).abs() <= 1e-11);
        // The inverse tangent curvature amplifies the KKT residual by two.
        assert!((p.u[2] - 0.5).abs() <= 1e-10);
        assert!((p.min_tangent_curvature - 0.5).abs() <= 1e-10);
        Ok(())
    }

    #[test]
    fn ninth_spec_limits_ascent_from_a_failing_design() -> Result<()> {
        let process = Gaussian::new(&[0.], &[vec![1.]])?;
        // Eight initially lower planes rise together. The ninth is the
        // opposing slope, active at the interior maximum x = 1.25.
        let best = center_design(&process, &[-1.], &[[-2., 4.]], 9, 4, 16, |k, x, s| {
            let (intercept, slope) = if k == 8 {
                (2.5, -1.)
            } else {
                (k as f64 * 0.1, 1.)
            };
            Ok(SpecEval {
                g: s[0] - (intercept + slope * x[0]),
                grad_x: vec![-slope],
                grad_s: vec![1.],
            })
        })?;
        assert!((best.design[0] - 1.25).abs() < 1e-10);
        assert!((best.min_beta() - 1.25).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn rejects_invalid_process_corners_and_bounds() -> Result<()> {
        for covariance in [
            vec![vec![1., 2.], vec![2., 1.]],
            vec![vec![1., 1.], vec![1., 1.]],
            vec![vec![1., 0.], vec![0.1, 1.]],
            vec![vec![1., 0.], vec![0.]],
            vec![vec![1., 0.], vec![0., f64::INFINITY]],
        ] {
            assert!(Gaussian::new(&[0., 0.], &covariance).is_err());
        }
        assert!(Gaussian::new(&[f64::NAN], &[vec![1.]]).is_err());
        let process = Gaussian::new(&[0.], &[vec![1.]])?;
        let linear = |_: usize, x: &[f64], s: &[f64]| {
            Ok(SpecEval {
                g: s[0] - x[0],
                grad_x: vec![-1.],
                grad_s: vec![1.],
            })
        };
        for bounds in [
            [2., 1.],
            [1., 1.],
            [3., 4.],
            [0., f64::INFINITY],
            [f64::NAN, 2.],
        ] {
            assert!(center_design(&process, &[1.], &[bounds], 1, 1, 8, linear).is_err());
        }
        assert!(find_wcps(&process, &[1.], 0, 1, linear).is_err());
        assert!(find_wcps(&process, &[1.], 1, 0, linear).is_err());
        assert!(find_wcps(&process, &[f64::NAN], 1, 1, linear).is_err());
        for (g, dx, ds) in [
            (0., 1., 0.),
            (1., 1., 0.),
            (f64::NAN, 1., 1.),
            (1., f64::INFINITY, 1.),
            (1., 1., f64::NAN),
        ] {
            assert!(find_wcp(&process, &[1.], |_, _| Ok(SpecEval {
                g,
                grad_x: vec![dx],
                grad_s: vec![ds],
            }))
            .is_err());
        }
        // Regular finite gradients, but the spec never crosses zero.
        let missing = find_wcp(&process, &[2.], |x, s| {
            let denom = 1. + s[0].abs();
            Ok(SpecEval {
                g: x[0] + s[0] / denom,
                grad_x: vec![1.],
                grad_s: vec![1. / denom.powi(2)],
            })
        });
        assert!(missing
            .unwrap_err()
            .to_string()
            .contains("did not converge"));
        Ok(())
    }
}
