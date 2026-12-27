//! Two-objective sizing by parallel, box-constrained minimax descent.
//!
//! Both objectives are minimized. Rebuild the sized circuit at each design,
//! measure it with [SpiceDesign], and pass the resulting [Evaluation] to
//! [optimize]. Reverse solves scale with the number of readouts, independently
//! of the number of sizing variables. Analytic costs (e.g. layout area) can
//! be combined with the circuit measurements in the same evaluation.
//!
//! Dominance and hypervolume are exact for the sampled candidates. The KKT
//! test is first order and local. Neither it nor a finite sweep proves that
//! all globally efficient designs were found.

use crate::adjoint::{AdjointTape, TransientObjective, TransientParameter};
use crate::linear::{all_finite, Backend};
use crate::{error, BranchPool, Circuit, Config, Node, Result, SensitivityTable, Simulator};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// A signed value and its derivatives in the caller's design units.
#[derive(Clone, Debug, PartialEq)]
pub struct Metric {
    pub value: f64,
    pub gradient: Vec<f64>,
}

impl Metric {
    /// For example, multiply I(Vdd) by -Vdd for a fixed DC supply,
    /// or negate a gain to maximize it.
    pub fn affine(mut self, scale: f64, offset: f64) -> Self {
        self.value = scale * self.value + offset;
        for g in &mut self.gradient {
            *g *= scale;
        }
        self
    }
}

#[derive(Clone, Debug)]
pub struct Evaluation {
    /// Exactly two readouts, in minimization order.
    pub objectives: Vec<Metric>,
    /// Inequalities g(p) <= 0. Keep their order and units fixed across calls.
    pub constraints: Vec<Metric>,
    /// Number of forward analyses, zero for purely analytic evaluations.
    pub spice_evals: usize,
}

impl Evaluation {
    fn validate(&self, n: usize, constraints: usize) -> Result<()> {
        if self.objectives.len() != 2
            || self.constraints.len() != constraints
            || !self
                .objectives
                .iter()
                .chain(&self.constraints)
                .all(|m| m.value.is_finite() && m.gradient.len() == n && all_finite(&m.gradient))
        {
            return Err(error(
                "expected two finite Pareto objectives and consistent gradients and constraints",
            ));
        }
        Ok(())
    }

    fn violation(&self) -> f64 {
        self.constraints.iter().map(|m| m.value).fold(0., f64::max)
    }
}

/// One flattened SPICE card parameter equal to `scale * design[axis]`.
/// List every dependent card, including multiple uses of a shared sizing
/// variable. For example, bind both inverter lengths with scale 1e-6 for µm.
#[derive(Clone, Copy, Debug)]
pub struct Binding<'a> {
    /// Case-insensitive sensitivity label, e.g. "mn.w", "rload", "vb.dc".
    pub parameter: &'a str,
    pub axis: usize,
    pub scale: f64,
}

/// Adjoint measurements on one fresh, built-in circuit. All probes in a
/// batch share their forward analysis. No numerical parameter perturbations.
pub struct SpiceDesign<'a> {
    circuit: &'a Circuit,
    design: &'a [f64],
    bindings: &'a [Binding<'a>],
    analyses: usize,
}

impl<'a> SpiceDesign<'a> {
    pub fn new(
        circuit: &'a Circuit,
        design: &'a [f64],
        bindings: &'a [Binding<'a>],
    ) -> Result<Self> {
        if circuit.traits().osdi
            || !circuit.switches.is_empty()
            || !circuit.periodic_memoryless()
            || !circuit.supports_adjoint()
        {
            return Err(error(
                "Pareto adjoints require smooth, memoryless built-in devices",
            ));
        }
        if design.is_empty() || !all_finite(design) || bindings.is_empty() {
            return Err(error("invalid Pareto design or empty SPICE parameter map"));
        }
        let mut names = std::collections::BTreeSet::new();
        for b in bindings {
            if b.axis >= design.len()
                || b.scale == 0.
                || !(b.scale * design[b.axis]).is_finite()
                || b.parameter.is_empty()
                || !names.insert(b.parameter.to_ascii_lowercase())
            {
                return Err(error("invalid or duplicate Pareto parameter binding"));
            }
        }
        Ok(Self {
            circuit,
            design,
            bindings,
            analyses: 0,
        })
    }

    fn pullback(
        &self,
        value: f64,
        partials: impl ExactSizeIterator<Item = (f64, f64)>,
    ) -> Result<Metric> {
        if partials.len() != self.bindings.len() {
            return Err(error("expected one Pareto partial per SPICE binding"));
        }
        let mut gradient = vec![0.; self.design.len()];
        for (binding, (nominal, derivative)) in self.bindings.iter().zip(partials) {
            let expected = binding.scale * self.design[binding.axis];
            if !nominal.is_finite()
                || (expected - nominal).abs() > 64. * f64::EPSILON * expected.abs()
            {
                return Err(error(format!(
                    "sizing value does not match {}",
                    binding.parameter
                )));
            }
            gradient[binding.axis] += binding.scale * derivative;
        }
        if !value.is_finite() || !all_finite(&gradient) {
            return Err(error("non-finite Pareto adjoint"));
        }
        Ok(Metric { value, gradient })
    }

    fn readouts(&mut self, table: SensitivityTable) -> Result<Vec<Metric>> {
        let mut columns = std::collections::BTreeMap::new();
        for (i, (name, _)) in table.parameters.iter().enumerate() {
            if columns.insert(name.to_ascii_lowercase(), i).is_some() {
                return Err(error(format!("ambiguous SPICE parameter {name}")));
            }
        }
        let indices = self
            .bindings
            .iter()
            .map(|b| {
                columns
                    .get(&b.parameter.to_ascii_lowercase())
                    .copied()
                    .ok_or_else(|| error(format!("unknown SPICE parameter {}", b.parameter)))
            })
            .collect::<Result<Vec<_>>>()?;
        self.analyses += 1;
        table
            .points
            .iter()
            .map(|point| {
                let z = point.output;
                let (value, re, im) = if point.frequency_hz.is_some() {
                    let r = z.abs();
                    if r == 0. {
                        return Err(error("AC magnitude has no derivative at zero"));
                    }
                    (r, z.re / r, z.im / r)
                } else {
                    (z.re, 1., 0.)
                };
                self.pullback(
                    value,
                    indices.iter().map(|&i| {
                        let dz = point.derivatives[i];
                        (table.parameters[i].1, re * dz.re + im * dz.im)
                    }),
                )
            })
            .collect()
    }

    /// Differential voltages or (branch, GROUND) currents at one operating point.
    pub fn dc(&mut self, outputs: &[(Node, Node)]) -> Result<Vec<Metric>> {
        self.readouts(self.circuit.dc_design(outputs, &Backend::Sparse)?)
    }

    /// Magnitudes including bias movement. Use a unit AC drive for voltage gain.
    pub fn ac_magnitude(&mut self, hz: f64, outputs: &[(Node, Node)]) -> Result<Vec<Metric>> {
        if !hz.is_finite() || hz <= 0. {
            return Err(error("invalid Pareto AC frequency"));
        }
        self.readouts(self.circuit.ac_design(hz, outputs, &Backend::Sparse)?)
    }

    /// Includes DC initialization and crossing-time derivatives. The reverse
    /// pass holds the integration grid fixed, as in [AdjointTape].
    pub fn transient(
        &mut self,
        config: Config,
        stop: f64,
        outputs: &[TransientObjective],
    ) -> Result<Vec<Metric>> {
        if outputs.is_empty() || config.flight_record_path.is_some() {
            return Err(error(
                "expected transient probes without a shared recording path",
            ));
        }
        let params: Vec<_> = self
            .bindings
            .iter()
            .map(|b| TransientParameter::Primitive(b.parameter.into()))
            .collect();
        let mut sim = Simulator::new(self.circuit.clone(), config, vec![], true)?;
        let tape = AdjointTape::record(&mut sim, stop)?;
        self.analyses += 1;
        outputs
            .iter()
            .map(|&output| {
                let (value, derivatives) = tape.objective_gradient(output, &params, 1)?;
                self.pullback(value, derivatives.iter().map(|d| (d.nominal, d.derivative)))
            })
            .collect()
    }

    pub fn finish(self, objectives: Vec<Metric>, constraints: Vec<Metric>) -> Evaluation {
        Evaluation {
            objectives,
            constraints,
            spice_evals: self.analyses,
        }
    }
}

/// Box-projected stationarity in the original, unnormalized objective and
/// design units. Additional inequalities are tested for feasibility separately.
/// Their multipliers are deliberately absent from this box-only residual.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Certificate {
    pub alpha: [f64; 2],
    pub residual: f64,
    /// -alpha[0] / alpha[1], negative infinity at a vertical tangent.
    /// When multipliers are nonunique we report the smallest minimizing alpha[0].
    pub tradeoff: f64,
}

fn check_box(p: &[f64], bounds: &[[f64; 2]]) -> Result<()> {
    if p.is_empty()
        || p.len() != bounds.len()
        || !p
            .iter()
            .zip(bounds)
            .all(|(&x, &[lo, hi])| lo < hi && (hi - lo).is_finite() && (lo..=hi).contains(&x))
    {
        return Err(error("invalid Pareto box bounds or design outside box"));
    }
    Ok(())
}

/// Globally minimize the projected residual over the entire two-objective
/// simplex. Clipping can introduce multiple local minima. Between consecutive
/// projection breakpoints the squared norm is a quadratic, with only the free
/// coordinates contributing to its derivative.
pub fn projected_kkt(
    design: &[f64],
    bounds: &[[f64; 2]],
    gradients: [&[f64]; 2],
) -> Result<Certificate> {
    check_box(design, bounds)?;
    if gradients
        .iter()
        .any(|g| g.len() != design.len() || !all_finite(g))
    {
        return Err(error("invalid Pareto KKT gradients"));
    }
    let mut breaks = vec![0., 1.];
    let mut rows = Vec::with_capacity(design.len());
    for (j, (&p, &[lo, hi])) in design.iter().zip(bounds).enumerate() {
        // p - project(p - g) = clamp(g, p-hi, p-lo).
        let (a, b) = (gradients[0][j], gradients[1][j]);
        let d = a - b;
        if !d.is_finite() {
            return Err(error("overflow in Pareto gradient difference"));
        }
        let limits = [p - hi, p - lo];
        if d != 0. {
            for bound in limits {
                let t = (bound - b) / d;
                if t > 0. && t < 1. {
                    breaks.push(t);
                }
            }
        }
        rows.push((a, b, d, limits));
    }
    breaks.sort_unstable_by(f64::total_cmp);
    breaks.dedup();

    let mut best = (f64::INFINITY, 0.);
    let mut consider = |t: f64| {
        let residual = rows.iter().fold(0_f64, |norm, &(a, b, _, [lo, hi])| {
            norm.hypot((t * a + (1. - t) * b).clamp(lo, hi))
        });
        if residual < best.0 {
            best = (residual, t);
        }
    };
    for pair in breaks.windows(2) {
        let (left, right) = (pair[0], pair[1]);
        consider(left);
        let mid = left.midpoint(right);
        let free = rows.iter().filter(|&&(a, b, d, [lo, hi])| {
            let g = mid * a + (1. - mid) * b;
            d != 0. && lo < g && g < hi
        });
        // Scale the normal equation before forming products of gradients.
        let scale = free
            .clone()
            .fold(0_f64, |s, &(a, b, ..)| s.max(a.abs()).max(b.abs()));
        let mut numerator = 0.;
        let mut denominator = 0.;
        for &(_, b, d, _) in free {
            let slope = d / scale;
            numerator -= slope * (b / scale);
            denominator += slope * slope;
        }
        if denominator > 0. {
            let t = numerator / denominator;
            if left < t && t < right {
                consider(t);
            }
        }
    }
    consider(1.);
    let (residual, t) = best;
    if !residual.is_finite() {
        return Err(error("non-finite projected Pareto residual"));
    }
    Ok(Certificate {
        alpha: [t, 1. - t],
        residual,
        tradeoff: -t / (1. - t),
    })
}

/// Exact union area of minimization rectangles. Points outside the reference
/// rectangle contribute nothing. Duplicates and dominated inputs are allowed.
pub fn hypervolume_2d(points: &[[f64; 2]], ref_point: [f64; 2]) -> Result<f64> {
    if !all_finite(&ref_point) || !points.iter().all(|p| all_finite(p)) {
        return Err(error("invalid Pareto hypervolume coordinates"));
    }
    let [right, mut top] = ref_point;
    let mut ordered = points.to_vec();
    ordered.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
    let mut area = 0.;
    for [x, y] in ordered {
        if x < right && y < top {
            area += (right - x) * (top - y);
            top = y;
        }
    }
    if !area.is_finite() {
        return Err(error("Pareto hypervolume overflow"));
    }
    Ok(area)
}

#[derive(Clone, Copy, Debug)]
pub enum Scalarization {
    /// The Steuer–Choo formula is `max(w_i z_i) + rho * sum(z_i)` for normalized z.
    AugmentedChebyshev {
        rho: f64,
    },
    WeightedSum,
}

#[derive(Clone, Debug)]
pub struct ParetoConfig {
    pub num_weights: usize,
    pub workers: usize,
    pub scalarization: Scalarization,
    /// Normalize objective i by (f_i - utopia_i) / (nadir_i - utopia_i).
    pub utopia: [f64; 2],
    pub nadir: [f64; 2],
    /// In original objective units. Used solely for hypervolume.
    pub ref_point: [f64; 2],
    pub max_iterations: usize,
    /// Stopping threshold on steps in fractions of the box widths.
    pub tolerance: f64,
}

impl Default for ParetoConfig {
    fn default() -> Self {
        Self {
            num_weights: 17,
            workers: 1,
            scalarization: Scalarization::AugmentedChebyshev { rho: 1e-3 },
            utopia: [0.; 2],
            nadir: [1.; 2],
            ref_point: [1.1; 2],
            max_iterations: 128,
            tolerance: 1e-10,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ParetoPoint {
    pub index: usize,
    pub weights: [f64; 2],
    pub design: Vec<f64>,
    pub objectives: [f64; 2],
    pub gradients: [Vec<f64>; 2],
    pub constraints: Vec<f64>,
    pub kkt: Certificate,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Frontier {
    /// In scalarization index order, breaking objective ties by earliest index.
    pub points: Vec<ParetoPoint>,
    pub pareto_points: usize,
    /// Callback invocations including the shared start and all rejected trials.
    pub evaluations: usize,
    /// Forward DC, single-frequency AC and transient analyses in those calls.
    pub total_spice_evals: usize,
    pub hypervolume: f64,
    pub max_kkt_residual: f64,
    pub sha256: String,
}

// Linearized merit change in unit-box coordinates. At a feasible design the
// largest plane has height zero. Requiring all planes to decrease gives a
// feasible descent direction, including at a tie in the Chebyshev maximum.
// At an infeasible start first minimize the largest constraint violation.
struct Model {
    value: f64,
    planes: Vec<Metric>,
}

impl ParetoConfig {
    fn validate(&self) -> Result<()> {
        if self.num_weights == 0
            || self.workers == 0
            || self.max_iterations == 0
            || !(self.tolerance > 0. && self.tolerance < 1.)
            || !all_finite(&self.ref_point)
            || (0..2).any(|i| {
                let span = self.nadir[i] - self.utopia[i];
                !span.is_finite() || span <= 0.
            })
            || matches!(self.scalarization, Scalarization::AugmentedChebyshev { rho } if !rho.is_finite() || rho <= 0.)
        {
            return Err(error(
                "invalid Pareto sweep controls, reference or normalization",
            ));
        }
        Ok(())
    }

    fn model(&self, eval: &Evaluation, weights: [f64; 2], bounds: &[[f64; 2]]) -> Result<Model> {
        let violation = eval.violation();
        let mut planes = Vec::new();
        let mut value = violation;
        if violation == 0. {
            let [z0, z1] = [0, 1].map(|i| {
                let span = self.nadir[i] - self.utopia[i];
                let f = &eval.objectives[i];
                Metric {
                    value: (f.value - self.utopia[i]) / span,
                    gradient: f.gradient.iter().map(|g| g / span).collect(),
                }
            });
            let [w0, w1] = weights;
            let (a, b) = (w0 * z0.value, w1 * z1.value);
            let mut plane = |gap, u: f64, v: f64| {
                planes.push(Metric {
                    value: gap,
                    gradient: z0
                        .gradient
                        .iter()
                        .zip(&z1.gradient)
                        .map(|(x, y)| u * x + v * y)
                        .collect(),
                });
            };
            match self.scalarization {
                Scalarization::WeightedSum => {
                    value = a + b;
                    plane(0., w0, w1);
                }
                Scalarization::AugmentedChebyshev { rho } => {
                    let peak = a.max(b);
                    value = peak + rho * (z0.value + z1.value);
                    plane(a - peak, w0 + rho, rho);
                    plane(b - peak, rho, w1 + rho);
                }
            }
        }
        for g in &eval.constraints {
            planes.push(Metric {
                value: g.value - violation,
                gradient: g.gradient.clone(),
            });
        }
        for plane in &mut planes {
            for (g, [lo, hi]) in plane.gradient.iter_mut().zip(bounds) {
                *g *= hi - lo;
            }
            if !value.is_finite() || !plane.value.is_finite() || !all_finite(&plane.gradient) {
                return Err(error("non-finite normalized Pareto model"));
            }
        }
        Ok(Model { value, planes })
    }
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

impl Model {
    // Solve min_d max_i(v_i + g_i.d) + ||d||² / (2 eta) in the step box.
    // The epigraph dual is a simplex. For fixed multipliers the primal step
    // is just the projection of -eta times their weighted gradient. Transfer
    // mass between the two most discrepant planes by a monotone line solve.
    // For two planes one such transfer solves the entire dual.
    fn direction(&self, limits: &[[f64; 2]], eta: f64) -> Result<(Vec<f64>, f64)> {
        let planes = &self.planes;
        let mut dual = vec![0.; planes.len()];
        dual[0] = 1.;
        let mut step = vec![0.; limits.len()];
        let mut costs = vec![0.; planes.len()];
        let mut gradient = vec![0.; limits.len()];
        for iteration in 0..=256 {
            gradient.fill(0.);
            for (&lambda, plane) in dual.iter().zip(planes) {
                for (g, a) in gradient.iter_mut().zip(&plane.gradient) {
                    *g += lambda * a;
                }
            }
            for ((d, &g), &[lo, hi]) in step.iter_mut().zip(&gradient).zip(limits) {
                *d = (-eta * g).clamp(lo, hi);
            }
            for (cost, plane) in costs.iter_mut().zip(planes) {
                *cost = plane.value + dot(&plane.gradient, &step);
            }
            if !all_finite(&costs) {
                return Err(error("non-finite Pareto search direction"));
            }
            let high = (0..planes.len())
                .max_by(|&i, &j| costs[i].total_cmp(&costs[j]))
                .unwrap();
            let low = (0..planes.len())
                .filter(|&i| dual[i] > 0.)
                .min_by(|&i, &j| costs[i].total_cmp(&costs[j]))
                .unwrap();
            let peak = costs[high];
            if peak - costs[low] <= 8. * f64::EPSILON * (1. + peak.abs())
                || (iteration == 1 && planes.len() == 2)
                || iteration == 256
            {
                return Ok((step, peak));
            }
            let a = &planes[high];
            let b = &planes[low];
            let delta: Vec<_> = a
                .gradient
                .iter()
                .zip(&b.gradient)
                .map(|(x, y)| x - y)
                .collect();
            let slope = |s: f64| {
                a.value - b.value
                    + gradient
                        .iter()
                        .zip(&delta)
                        .zip(limits)
                        .map(|((&g, &dg), &[lo, hi])| dg * (-eta * (g + s * dg)).clamp(lo, hi))
                        .sum::<f64>()
            };
            let (mut left, mut right) = (0., dual[low]);
            if slope(right) < 0. {
                for _ in 0..56 {
                    let mid = 0.5 * (left + right);
                    if slope(mid) > 0. {
                        left = mid;
                    } else {
                        right = mid;
                    }
                }
            }
            dual[low] -= right;
            dual[high] += right;
        }
        unreachable!()
    }
}

#[derive(Default)]
struct Work {
    calls: usize,
    analyses: usize,
}

impl Work {
    fn add(&mut self, other: Self) -> Result<()> {
        let overflow = || error("Pareto work count overflow");
        self.calls = self.calls.checked_add(other.calls).ok_or_else(overflow)?;
        self.analyses = self
            .analyses
            .checked_add(other.analyses)
            .ok_or_else(overflow)?;
        Ok(())
    }
}

struct Sweep<'a, F> {
    initial: &'a [f64],
    bounds: &'a [[f64; 2]],
    config: &'a ParetoConfig,
    start: Evaluation,
    evaluate: F,
}

impl<F: Fn(&[f64]) -> Result<Evaluation>> Sweep<'_, F> {
    fn solve(&self, index: usize) -> Result<(ParetoPoint, Work)> {
        let cfg = self.config;
        let t = if cfg.num_weights == 1 {
            0.5
        } else {
            index as f64 / (cfg.num_weights - 1) as f64
        };
        let weights = [1. - t, t];
        let mut work = Work::default();
        let mut p = self.initial.to_vec();
        let mut eval = self.start.clone();
        let mut model = cfg.model(&eval, weights, self.bounds)?;
        let mut eta = 1.;
        'search: for _ in 0..cfg.max_iterations {
            let limits: Vec<_> = p
                .iter()
                .zip(self.bounds)
                .map(|(x, [lo, hi])| [(lo - x) / (hi - lo), (hi - x) / (hi - lo)])
                .collect();
            let (step, predicted) = model.direction(&limits, eta)?;
            if predicted >= 0. || step.iter().all(|d| d.abs() <= cfg.tolerance) {
                break;
            }
            // Armijo backtracking, with exact bound hits and no acceptance
            // of infeasible trials after the restoration phase.
            let violation = eval.violation();
            let mut fraction = 1.;
            for _ in 0..48 {
                let trial: Vec<_> = p
                    .iter()
                    .zip(&step)
                    .zip(self.bounds)
                    .zip(&limits)
                    .map(|(((&x, &d), &[lo, hi]), &[left, right])| {
                        let shift = fraction * d;
                        if shift <= left {
                            lo
                        } else if shift >= right {
                            hi
                        } else {
                            (x + shift * (hi - lo)).clamp(lo, hi)
                        }
                    })
                    .collect();
                if trial == p {
                    break 'search;
                }
                let candidate = (self.evaluate)(&trial)?;
                work.add(Work {
                    calls: 1,
                    analyses: candidate.spice_evals,
                })?;
                candidate.validate(p.len(), eval.constraints.len())?;
                let next = cfg.model(&candidate, weights, self.bounds)?;
                let score = if violation > 0. {
                    candidate.violation()
                } else {
                    next.value
                };
                if candidate.violation() <= violation
                    && score <= model.value + 1e-4 * fraction * predicted
                    && score < model.value
                {
                    p = trial;
                    eval = candidate;
                    model = next;
                    eta = (2. * fraction * eta).clamp(1e-12, 1e6);
                    continue 'search;
                }
                fraction *= 0.5;
            }
            break;
        }
        if eval.violation() > 0. {
            return Err(error("Pareto search could not restore feasibility"));
        }
        let [a, b]: [Metric; 2] = eval
            .objectives
            .try_into()
            .map_err(|_| error("expected two Pareto objectives"))?;
        let kkt = projected_kkt(&p, self.bounds, [&a.gradient, &b.gradient])?;
        Ok((
            ParetoPoint {
                index,
                weights,
                design: p,
                objectives: [a.value, b.value],
                gradients: [a.gradient, b.gradient],
                constraints: eval.constraints.iter().map(|g| g.value).collect(),
                kkt,
            },
            work,
        ))
    }
}

/// Sweep a uniform simplex grid from (1, 0) to (0, 1), or (1/2, 1/2) for
/// a single weight. The evaluator must be deterministic and independent of
/// lane history. Every branch starts at the same design and sees the same
/// initial measurement. Inspect the returned residuals for convergence.
pub fn optimize(
    initial: &[f64],
    bounds: &[[f64; 2]],
    config: &ParetoConfig,
    evaluate: impl Fn(&[f64]) -> Result<Evaluation> + Sync,
) -> Result<Frontier> {
    config.validate()?;
    check_box(initial, bounds)?;
    let start = evaluate(initial)?;
    start.validate(initial.len(), start.constraints.len())?;
    let mut work = Work {
        calls: 1,
        analyses: start.spice_evals,
    };
    let sweep = Sweep {
        initial,
        bounds,
        config,
        start,
        evaluate,
    };
    let rows = BranchPool::map_sweep(
        config.num_weights,
        config.workers,
        || Ok(()),
        |_, i| sweep.solve(i),
    )?;
    let mut points = Vec::with_capacity(rows.len());
    for (point, costs) in rows {
        work.add(costs)?;
        points.push(point);
    }
    // A stable lexicographic sort puts a dominator first, even on a
    // vertical or horizontal edge. Keep one representative for exact ties.
    points.sort_by(|a, b| a.objectives.partial_cmp(&b.objectives).unwrap());
    let mut best = f64::INFINITY;
    points.retain(|p| {
        if p.objectives[1] >= best {
            return false;
        }
        best = p.objectives[1];
        true
    });
    points.sort_unstable_by_key(|p| p.index);
    let objectives: Vec<_> = points.iter().map(|p| p.objectives).collect();
    let mut report = Frontier {
        hypervolume: hypervolume_2d(&objectives, config.ref_point)?,
        max_kkt_residual: points.iter().map(|p| p.kkt.residual).fold(0., f64::max),
        total_spice_evals: work.analyses,
        evaluations: work.calls,
        pareto_points: points.len(),
        points,
        sha256: String::new(),
    };
    report.sha256 = report.digest(config.ref_point);
    Ok(report)
}

impl Frontier {
    // Domain-separated, little-endian binary64, u64 lengths and counters.
    // Hash the canonical results, including the derivatives and certificate,
    // with no worker identifiers or elapsed times.
    fn digest(&self, reference: [f64; 2]) -> String {
        let mut data = b"zams.pareto-adjoint/1\0".to_vec();
        for n in [self.evaluations, self.total_spice_evals, self.pareto_points] {
            data.extend((n as u64).to_le_bytes());
        }
        for x in [
            reference[0],
            reference[1],
            self.hypervolume,
            self.max_kkt_residual,
        ] {
            data.extend(x.to_le_bytes());
        }
        for p in &self.points {
            for n in [p.index, p.design.len(), p.constraints.len()] {
                data.extend((n as u64).to_le_bytes());
            }
            for &x in p
                .weights
                .iter()
                .chain(&p.design)
                .chain(&p.objectives)
                .chain(p.gradients.iter().flatten())
                .chain(&p.constraints)
                .chain(&p.kkt.alpha)
                .chain([&p.kkt.residual, &p.kkt.tradeoff])
            {
                data.extend(x.to_le_bytes());
            }
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&data))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, GROUND};
    use std::sync::atomic::{AtomicUsize, Ordering};

    // Resistively loaded CMOS inverter biased as a common-source amplifier.
    // The two DC load resistors share a design coordinate. Units are µm, µm
    // and kΩ, with power in µW and gain in V/V at a 1 MHz unit excitation.
    const BOUNDS: [[f64; 2]; 3] = [[1., 10.], [2., 20.], [10., 100.]];
    const START: [f64; 3] = [4., 8., 50.];
    const HZ: f64 = 1e6;
    const BINDINGS: [Binding<'static>; 4] = [
        Binding {
            parameter: "Mn.w",
            axis: 0,
            scale: 1e-6,
        },
        Binding {
            parameter: "Mp.w",
            axis: 1,
            scale: 1e-6,
        },
        Binding {
            parameter: "Rup",
            axis: 2,
            scale: 1e3,
        },
        Binding {
            parameter: "Rdn",
            axis: 2,
            scale: 1e3,
        },
    ];

    fn amplifier(p: &[f64]) -> Result<Circuit> {
        let (wn, wp, load) = (p[0] * 1e-6, p[1] * 1e-6, p[2] * 1e3);
        parse_netlist(&format!(
            "Vdd dd 0 1.2
Vin in 0 DC 0.6 AC 1
Mn out in 0 0 nmod w={wn:e} l=1u
Mp out in dd dd pmod w={wp:e} l=1u
Rup dd out {load:e}
Rdn out 0 {load:e}
Cl out 0 1p
.model nmod nmos(level=1 vto=0.4 kp=100u lambda=0.05)
.model pmod pmos(level=1 vto=-0.4 kp=50u lambda=0.05)
.options reltol=1e-11 vntol=1e-13 abstol=1e-16"
        ))
    }

    fn measure(p: &[f64]) -> Result<Evaluation> {
        let c = amplifier(p)?;
        let mut spice = SpiceDesign::new(&c, p, &BINDINGS)?;
        let current = spice.dc(&[(c.branch("vdd").unwrap(), GROUND)])?.remove(0);
        let gain = spice
            .ac_magnitude(HZ, &[(c.node("out").unwrap(), GROUND)])?
            .remove(0);
        Ok(spice.finish(
            vec![current.affine(-1.2e6, 0.), gain.affine(-1., 0.)],
            vec![],
        ))
    }

    // Independent forward-only oracle for both the differences and the
    // equal-budget search. Each call costs exactly one DC and one AC analysis.
    fn forward(p: &[f64]) -> Result<[f64; 2]> {
        let c = amplifier(p)?;
        let dc = c.dc(0., &Backend::Sparse)?;
        let output = c.node("out").unwrap();
        let gain =
            c.map_ac_frequencies_ref(&[HZ], None, 1, &Backend::Sparse, |a| a.x[output.0].abs())?;
        Ok([-1.2e6 * dc[c.branch("vdd").unwrap().0], -gain[0]])
    }

    fn halton(mut i: usize, base: usize) -> f64 {
        let mut x = 0.;
        let mut factor = 1.;
        while i > 0 {
            factor /= base as f64;
            x += (i % base) as f64 * factor;
            i /= base;
        }
        x
    }

    fn assert_same(a: &Frontier, b: &Frontier) {
        assert_eq!(a, b);
        assert_eq!(a.hypervolume.to_bits(), b.hypervolume.to_bits());
        assert_eq!(a.max_kkt_residual.to_bits(), b.max_kkt_residual.to_bits());
        for (x, y) in a.points.iter().zip(&b.points) {
            assert_eq!(x.kkt.residual.to_bits(), y.kkt.residual.to_bits());
            assert_eq!(x.kkt.tradeoff.to_bits(), y.kkt.tradeoff.to_bits());
            assert_eq!(
                x.objectives.map(f64::to_bits),
                y.objectives.map(f64::to_bits)
            );
            for (p, q) in x.design.iter().zip(&y.design) {
                assert_eq!(p.to_bits(), q.to_bits());
            }
        }
        assert_eq!(a.sha256.len(), 64);
    }

    #[test]
    fn cmos_power_gain_gradients_and_equal_budget_frontier() -> Result<()> {
        let mut worst = 0_f64;
        for nominal in [START, [5.1, 7.3, 73.]] {
            let eval = measure(&nominal)?;
            assert_eq!(eval.spice_evals, 2);
            for j in 0..3 {
                for relative_step in [1e-4, 5e-5] {
                    let h = relative_step * nominal[j];
                    let (mut high, mut low) = (nominal, nominal);
                    high[j] += h;
                    low[j] -= h;
                    let (plus, minus) = (forward(&high)?, forward(&low)?);
                    for i in 0..2 {
                        let fd = (plus[i] - minus[i]) / (high[j] - low[j]);
                        let adj = eval.objectives[i].gradient[j];
                        let relative = ((fd - adj) / fd).abs();
                        assert!(
                            relative <= 1e-6,
                            "f{i} p{j}: adj={adj:e} fd={fd:e} relative={relative:e}"
                        );
                        worst = worst.max(relative);
                    }
                }
            }
        }
        let mut cfg = ParetoConfig {
            utopia: [9., -19.],
            nadir: [33., -1.],
            ref_point: [35., 0.],
            ..Default::default()
        };
        let count = AtomicUsize::new(0);
        let front = optimize(&START, &BOUNDS, &cfg, |p| {
            count.fetch_add(1, Ordering::Relaxed);
            measure(p)
        })?;
        assert_eq!(count.into_inner(), front.evaluations);
        assert_eq!(front.total_spice_evals, 2 * front.evaluations);
        cfg.workers = 4;
        assert_same(&front, &optimize(&START, &BOUNDS, &cfg, measure)?);
        let mut baseline = Vec::new();
        for i in 1..=front.total_spice_evals / 2 {
            let p = std::array::from_fn::<_, 3, _>(|j| {
                let [lo, hi] = BOUNDS[j];
                lo + (hi - lo) * halton(i, [2, 3, 5][j])
            });
            baseline.push(forward(&p)?);
        }
        assert_eq!(baseline.len() * 2, front.total_spice_evals);
        let hv = hypervolume_2d(&baseline, cfg.ref_point)?;
        eprintln!(
            "CMOS: worst FD={worst:e} designs={} analyses={} points={} HV={} Halton={hv} max KKT={:e} sha256={}",
            front.evaluations, front.total_spice_evals, front.pareto_points,
            front.hypervolume, front.max_kkt_residual, front.sha256
        );
        assert!(front.pareto_points >= 9);
        assert!(front.max_kkt_residual <= 1e-5);
        assert!(front.hypervolume > 1.1 * hv);
        for (i, p) in front.points.iter().enumerate() {
            assert!(p.kkt.residual <= 1e-5);
            for q in &front.points[i + 1..] {
                assert!(p.index < q.index);
                assert!(p.objectives[0] < q.objectives[0] && p.objectives[1] > q.objectives[1]);
            }
        }
        let first = &front.points[0];
        let last = front.points.last().unwrap();
        assert!(last.objectives[0] - first.objectives[0] > 20.);
        assert!(first.objectives[1] - last.objectives[1] > 14.);
        Ok(())
    }

    fn concave(p: &[f64]) -> Result<Evaluation> {
        let x = p[0];
        Ok(Evaluation {
            objectives: vec![
                Metric {
                    value: x,
                    gradient: vec![1.],
                },
                Metric {
                    value: 1. - x * x,
                    gradient: vec![-2. * x],
                },
            ],
            constraints: vec![],
            spice_evals: 0,
        })
    }

    #[test]
    fn augmented_chebyshev_improves_weakly_efficient_endpoints() -> Result<()> {
        let evaluate = |p: &[f64]| -> Result<Evaluation> {
            let (x, y) = (p[0], p[1] - 1.);
            Ok(Evaluation {
                objectives: vec![
                    Metric {
                        value: x * x,
                        gradient: vec![2. * x, 0.],
                    },
                    Metric {
                        value: y * y,
                        gradient: vec![0., 2. * y],
                    },
                ],
                constraints: vec![],
                spice_evals: 0,
            })
        };
        let cfg = ParetoConfig {
            num_weights: 2,
            ..Default::default()
        };
        // Inspect each lane before dominance filtering can hide a stalled endpoint.
        for (index, initial, weights) in [(0, [0., 0.], [1., 0.]), (1, [1., 1.], [0., 1.])] {
            let sweep = Sweep {
                initial: &initial,
                bounds: &[[-1., 2.]; 2],
                config: &cfg,
                start: evaluate(&initial)?,
                evaluate,
            };
            let (point, _) = sweep.solve(index)?;
            assert_eq!(point.weights, weights);
            assert!(point.design[0].abs() < 1e-8);
            assert!((point.design[1] - 1.).abs() < 1e-8, "{point:?}");
            assert!(point.objectives.iter().all(|&f| f < 1e-16), "{point:?}");
        }
        Ok(())
    }

    #[test]
    fn nonconvex_front_and_parallel_order() -> Result<()> {
        let run = |cfg: &ParetoConfig| optimize(&[0.37], &[[0., 1.]], cfg, concave);
        let mut cfg = ParetoConfig::default();
        let serial = run(&cfg)?;
        cfg.workers = 4;
        let front = run(&cfg)?;
        assert_same(&serial, &front);
        eprintln!(
            "Concave: evaluations={} points={} HV={} max KKT={:e} sha256={}",
            front.evaluations,
            front.pareto_points,
            front.hypervolume,
            front.max_kkt_residual,
            front.sha256
        );
        assert_eq!(front.pareto_points, cfg.num_weights);
        for p in &front.points {
            let [x, y] = p.objectives;
            let [a, b] = p.weights;
            assert_eq!(y, 1. - x * x);
            assert!((a * x - b * y).abs() < 1e-8, "{p:?}");
            assert!(p.kkt.residual < 1e-12);
            if x > 0. && x < 1. {
                assert!((p.kkt.tradeoff + 2. * x).abs() < 1e-12);
            }
        }
        // Every interior point lies strictly above the chord. A positive
        // linear combination is concave and has its minimum at an endpoint.
        cfg.scalarization = Scalarization::WeightedSum;
        let linear = run(&cfg)?;
        assert_eq!(linear.pareto_points, 2);
        assert_eq!(linear.points[0].objectives, [0., 1.]);
        assert_eq!(linear.points[1].objectives, [1., 0.]);
        assert!(front.hypervolume > linear.hypervolume);
        Ok(())
    }

    #[test]
    fn exact_clipped_stationarity_and_hypervolume() -> Result<()> {
        // The free-gradient minimizer t=0.5 is on a plateau of the
        // projected residual. Its two local minima are at 0.2 and 0.8.
        let cert = projected_kkt(
            &[0., 0.],
            &[[-0.1, 0.1], [-0.2, 0.2]],
            [&[1.6, 0.4], &[-0.4, -1.6]],
        )?;
        assert_eq!(cert.residual, 0.1);
        assert!((cert.alpha[0] - 0.8).abs() < 1e-14);
        assert!((cert.tradeoff + 4.).abs() < 1e-14);
        let boundary = projected_kkt(&[0.], &[[0., 1.]], [&[0.], &[-1.]])?;
        assert_eq!(boundary.residual, 0.);
        assert_eq!(boundary.alpha, [1., 0.]);
        assert_eq!(boundary.tradeoff, f64::NEG_INFINITY);
        let points = [
            [2., 2.],
            [1., 4.],
            [1., 4.],
            [3., 3.],
            [4., 1.],
            [0., 6.],
            [6., 0.],
        ];
        assert_eq!(hypervolume_2d(&points, [5., 5.])?, 11.);
        assert_eq!(hypervolume_2d(&[], [0., 0.])?, 0.);
        assert!(hypervolume_2d(&[[f64::NAN, 0.]], [1., 1.]).is_err());
        Ok(())
    }

    #[test]
    fn inequality_restoration_and_active_bounds() -> Result<()> {
        let cfg = ParetoConfig {
            num_weights: 9,
            workers: 4,
            ..Default::default()
        };
        let front = optimize(&[0.1], &[[0., 1.]], &cfg, |p| {
            let mut eval = concave(p)?;
            eval.constraints = vec![
                Metric {
                    value: 0.2 - p[0],
                    gradient: vec![-1.],
                },
                Metric {
                    value: p[0] - 0.8,
                    gradient: vec![1.],
                },
            ];
            Ok(eval)
        })?;
        assert!(front.pareto_points >= 5);
        for point in &front.points {
            assert!(point.constraints.iter().all(|&g| g <= 0.));
            assert!((0.2..=0.8).contains(&point.design[0]));
        }
        assert!((front.points.first().unwrap().design[0] - 0.2).abs() < 1e-8);
        assert!((front.points.last().unwrap().design[0] - 0.8).abs() < 1e-8);
        Ok(())
    }

    #[test]
    fn fail_closed_inputs_and_unsupported_circuits() -> Result<()> {
        let cfg = ParetoConfig::default();
        for bad in [
            ParetoConfig {
                num_weights: 0,
                ..cfg.clone()
            },
            ParetoConfig {
                workers: 0,
                ..cfg.clone()
            },
            ParetoConfig {
                ref_point: [0., f64::NAN],
                ..cfg.clone()
            },
            ParetoConfig {
                ref_point: [f64::INFINITY, 0.],
                ..cfg.clone()
            },
            ParetoConfig {
                nadir: [0., 1.],
                ..cfg.clone()
            },
            ParetoConfig {
                scalarization: Scalarization::AugmentedChebyshev { rho: -1. },
                ..cfg.clone()
            },
        ] {
            assert!(optimize(&[0.5], &[[0., 1.]], &bad, |_| panic!(
                "invalid controls reached evaluator"
            ))
            .is_err());
        }
        for bounds in [[1., 0.], [1., 1.], [0., 0.1], [f64::NAN, 0.]] {
            assert!(optimize(&[0.5], &[bounds], &cfg, concave).is_err());
        }
        for case in 0..6 {
            assert!(optimize(&[0.5], &[[0., 1.]], &cfg, |p| {
                let mut eval = concave(p)?;
                match case {
                    0 => eval.objectives.truncate(1),
                    1 => eval.objectives[0].value = f64::INFINITY,
                    2 => eval.objectives[1].gradient[0] = f64::NAN,
                    3 => eval.objectives[0].gradient.clear(),
                    4 => eval.constraints.push(Metric {
                        value: 1.,
                        gradient: vec![0.],
                    }),
                    _ => eval.constraints.push(Metric {
                        value: f64::NAN,
                        gradient: vec![1.],
                    }),
                }
                Ok(eval)
            })
            .is_err());
        }
        let c =
            parse_netlist("Vin in 0 1\nVdd dd 0 1\nS1 dd out in 0 10 1e9 0.5 0.2\nR1 out 0 1k")?;
        let resistor = [Binding {
            parameter: "r1",
            axis: 0,
            scale: 1.,
        }];
        assert!(SpiceDesign::new(&c, &[1000.], &resistor).is_err());
        let c = amplifier(&START)?;
        let out = [(c.node("out").unwrap(), GROUND)];
        assert!(SpiceDesign::new(&c, &START, &resistor)?.dc(&out).is_err());
        assert!(SpiceDesign::new(&c, &[5., 8., 50.], &BINDINGS)?
            .dc(&out)
            .is_err());
        assert!(SpiceDesign::new(&c, &START, &[BINDINGS[0]; 2]).is_err());
        let spice = SpiceDesign::new(&c, &START, &BINDINGS[..1])?;
        let partial = (BINDINGS[0].scale * START[0], 1.);
        assert!(spice.pullback(0., std::iter::empty()).is_err());
        assert!(spice.pullback(0., [partial; 2].into_iter()).is_err());
        Ok(())
    }

    #[test]
    fn inverter_area_vs_transient_delay() -> Result<()> {
        use crate::adjoint::CrossingDirection;
        // A shared width W controls both devices. A fixed rising input
        // crosses 0.6 V at 110 ps. Measure the falling propagation delay
        // on the dense output, with both geometry contributions on one tape.
        let evaluate = |p: &[f64]| -> Result<Evaluation> {
            let (wn, wp) = (p[0] * 1e-6, p[0] * 2e-6);
            let c = parse_netlist(&format!(
                "Vdd dd 0 1.2
Vin in 0 PWL(0 0 100p 0 120p 1.2)
Mn out in 0 0 nmod w={wn:e} l=1u
Mp out in dd dd pmod w={wp:e} l=1u
Cl out 0 10f
.model nmod nmos(level=1 vto=0.4 kp=100u lambda=0.05)
.model pmod pmos(level=1 vto=-0.4 kp=50u lambda=0.05)
.options reltol=1e-11 vntol=1e-13 abstol=1e-16"
            ))?;
            let axes = [
                BINDINGS[0],
                Binding {
                    parameter: "Mp.w",
                    axis: 0,
                    scale: 2e-6,
                },
            ];
            let mut spice = SpiceDesign::new(&c, p, &axes)?;
            let config = Config {
                adaptive: false,
                initial_step: 2e-12,
                max_step: 2e-12,
                ..Default::default()
            };
            let crossing = TransientObjective::Crossing {
                node: c.node("out").unwrap(),
                threshold: 0.6,
                direction: CrossingDirection::Falling,
            };
            let delay = spice
                .transient(config, 350e-12, &[crossing])?
                .remove(0)
                .affine(1e12, -110.);
            let area = Metric {
                value: 3. * p[0],
                gradient: vec![3.],
            };
            Ok(spice.finish(vec![area, delay], vec![]))
        };
        let eval = evaluate(&[2.])?;
        let delay = &eval.objectives[1];
        assert!(delay.value > 0. && delay.gradient[0] < 0.);
        for h in [1e-4, 5e-5] {
            let fd = (evaluate(&[2. + h])?.objectives[1].value
                - evaluate(&[2. - h])?.objectives[1].value)
                / (2. * h);
            assert!(
                (delay.gradient[0] / fd - 1.).abs() <= 1e-6,
                "{delay:?} FD={fd:e}"
            );
        }
        let cfg = ParetoConfig {
            num_weights: 9,
            workers: 4,
            utopia: [3., 40.],
            nadir: [12., 210.],
            ref_point: [13., 220.],
            ..Default::default()
        };
        let front = optimize(&[2.], &[[1., 4.]], &cfg, evaluate)?;
        assert_eq!(front.total_spice_evals, front.evaluations);
        assert!(front.pareto_points >= 9);
        assert!(front.max_kkt_residual <= 1e-5);
        for pair in front.points.windows(2) {
            assert!(pair[0].objectives[0] < pair[1].objectives[0]);
            assert!(pair[0].objectives[1] > pair[1].objectives[1]);
        }
        Ok(())
    }
}
