//! Adjoint-guided mixture importance sampling for a union of limit states.
//!
//! Search in independent standard-normal coordinates u. A circuit sees z = L u,
//! where L is the lower Cholesky factor of its correlation matrix. Only the
//! search uses linearizations. Every estimation draw evaluates the original
//! margins, including on the nominal component. A missed mode can increase
//! variance substantially, even when the likelihood ratio is bounded.
//!
//! [AisConfig::estimate_dc] uses one reverse DC solve for all mismatch axes
//! per trial. [AisConfig::estimate] also accepts other differentiable margins.

use crate::{
    adjoint::{RareEventScreen, YieldLimit},
    compensated_sum, error, high_sigma,
    linear::{all_finite, Backend},
    noise::{mix, normal},
    voltage, BranchPool, Circuit, DcMismatchAxis, DcMismatchParameter, Node, Result,
};
use std::borrow::Cow;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps its digest implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// One search and its Gaussian component. Supply multiple starts for distinct
/// regions of the same specification. Starts and centers are in u coordinates.
#[derive(Clone, Copy, Debug)]
pub struct Mode<'a> {
    /// Zero-based index in the margin vector.
    pub spec: usize,
    pub start: &'a [f64],
    /// Positive relative mass among the shifted components.
    pub weight: f64,
    /// Isotropic standard deviation in units of nominal sigma.
    pub scale: f64,
}

impl<'a> Mode<'a> {
    pub fn new(spec: usize, start: &'a [f64]) -> Self {
        Self {
            spec,
            start,
            weight: 1.,
            scale: 1.,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct AisConfig<'a> {
    pub modes: &'a [Mode<'a>],
    /// Fixed estimation budget, excluding all MPP searches.
    pub samples: usize,
    pub workers: usize,
    pub seed: u64,
    /// Symmetric positive definite, with unit diagonal. None means independent.
    pub correlation: Option<&'a [Vec<f64>]>,
    /// Absolute probability of drawing from the nominal distribution, in (0,1).
    /// None disables the defensive component and its finite-sample bound.
    /// With None, at least one mode must have `scale >= 1.0`.
    pub defensive_weight: Option<f64>,
}

/// Stationary boundary point found from one seed. Finite starts cannot
/// establish global optimality or guarantee coverage of every failure region.
#[derive(Clone, Debug, PartialEq)]
pub struct Mpp {
    pub spec: usize,
    pub u_star: Vec<f64>,
    pub beta: f64,
    /// Includes the nominal check and any rejected line-search trials.
    pub solves: usize,
}

/// Failure-conditional statistics of a standardized physical mismatch z[j].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Culprit {
    pub index: usize,
    pub mean: f64,
    /// Ranking by RMS retains contributors in symmetric, opposite tails.
    pub rms: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct AisReport {
    /// In search order.
    pub mpps: Vec<Mpp>,
    pub samples: usize,
    /// Number of proposal draws failing at least one specification.
    pub failures: usize,
    /// Arithmetic mean of the failure indicator times the full density ratio.
    pub p_fail: f64,
    /// Negative inverse normal CDF of p_fail.
    pub sigma: f64,
    /// Square root of the unbiased estimate of the variance of the mean.
    pub se: f64,
    pub rse: f64,
    /// Approximate two-sided 95% normal interval, clipped to [0,1].
    pub ci95: [f64; 2],
    /// Conservative two-sided 95% bound for fixed-budget independent draws.
    pub defensive_ci95: Option<[f64; 2]>,
    /// Kish effective sample sizes for all ratios and for failure terms.
    pub ess: f64,
    pub failure_ess: f64,
    /// Estimated crude-MC variance divided by IS variance at equal sample counts.
    pub vrf: f64,
    /// Likelihood-weighted estimate of E[u | failure], in innovation order.
    pub mean_failure_u: Vec<f64>,
    /// Decreasing conditional RMS, ties in physical parameter order.
    pub culprits: Vec<Culprit>,
    /// SHA-256 over ordered draw digests, including coordinates, ratios and margins.
    pub sha256: String,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    compensated_sum(x.iter().zip(y).map(|(a, b)| a * b))
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0_f64, |r, &v| r.hypot(v))
}

// Empty rows denote the identity, so independent draws use O(d) work.
struct Cholesky(Vec<Vec<f64>>);

impl Cholesky {
    fn new(matrix: Option<&[Vec<f64>]>, d: usize) -> Result<Self> {
        let Some(r) = matrix else {
            return Ok(Self(Vec::new()));
        };
        if r.len() != d || r.iter().any(|row| row.len() != d) {
            return Err(error("wrong AIS correlation dimensions"));
        }
        let mut lower: Vec<Vec<f64>> = Vec::with_capacity(d);
        for (i, row) in r.iter().enumerate() {
            if row[i] != 1. || (0..i).any(|j| row[j] != r[j][i] || row[j].abs() >= 1.) {
                return Err(error("invalid AIS correlation coefficients"));
            }
            let mut l = Vec::with_capacity(i + 1);
            for (j, prev) in lower.iter().enumerate() {
                l.push((row[j] - dot(&l, prev)) / prev[j]);
            }
            let pivot = 1. - dot(&l, &l);
            // Reject singular matrices even when rounding leaves a tiny positive pivot.
            if !pivot.is_finite() || pivot <= 8. * d as f64 * f64::EPSILON {
                return Err(error(
                    "AIS correlation is not numerically positive definite",
                ));
            }
            l.push(pivot.sqrt());
            lower.push(l);
        }
        Ok(Self(lower))
    }

    fn apply<'a>(&self, u: &'a [f64]) -> Result<Cow<'a, [f64]>> {
        if self.0.is_empty() {
            return Ok(Cow::Borrowed(u));
        }
        let z: Vec<_> = self.0.iter().map(|row| dot(row, u)).collect();
        if !all_finite(&z) {
            return Err(error("non-finite correlated AIS draw"));
        }
        Ok(Cow::Owned(z))
    }

    // grad_u = L^T grad_z. The proposal and likelihood stay in u space.
    fn transpose(&self, mut g: Vec<f64>) -> Vec<f64> {
        for j in 0..self.0.len() {
            g[j] = compensated_sum(self.0[j..].iter().zip(&g[j..]).map(|(l, x)| l[j] * x));
        }
        g
    }
}

const MAX_SOLVES: usize = 25;
const MPP_TOL: f64 = 1e-8;

struct Trial {
    u: Vec<f64>,
    g: f64,
    normal: f64,
    projection: f64,
    step: Vec<f64>,
    length: f64,
}

fn evaluate(
    spec: usize,
    u: &[f64],
    l: &Cholesky,
    solves: &mut usize,
    adjoint: &mut impl FnMut(usize, &[f64]) -> Result<(f64, Vec<f64>)>,
) -> Result<(f64, Vec<f64>)> {
    if *solves == MAX_SOLVES {
        return Err(error(format!(
            "AIS spec {spec} exceeded the MPP solve budget"
        )));
    }
    if !all_finite(u) {
        return Err(error("non-finite AIS search coordinate"));
    }
    *solves += 1;
    let (g, gradient) = adjoint(spec, &l.apply(u)?)?;
    if !g.is_finite() || gradient.len() != u.len() || !all_finite(&gradient) {
        return Err(error("invalid AIS margin or gradient"));
    }
    if u.iter().all(|&x| x == 0.) && g <= 0. {
        return Err(error("AIS requires a passing nominal design"));
    }
    Ok((g, l.transpose(gradient)))
}

fn discover(
    mode: &Mode<'_>,
    l: &Cholesky,
    adjoint: &mut impl FnMut(usize, &[f64]) -> Result<(f64, Vec<f64>)>,
) -> Result<Mpp> {
    let mut solves = 0;
    let mut probe = |u: &[f64]| evaluate(mode.spec, u, l, &mut solves, adjoint);
    // Symmetric limit states can be flat at the origin. A nonzero seed only
    // needs a passing nominal value, never a direction from that flat point.
    if mode.start.iter().any(|&v| v != 0.) {
        probe(&vec![0.; mode.start.len()])?;
    }
    let mut trial = |u: Vec<f64>| -> Result<Trial> {
        let (g, du) = probe(&u)?;
        let screen = RareEventScreen::new(g, du)?;
        let projection = dot(&u, screen.sensitivities());
        // Project zero onto ∇g · v = ∇g · u - g(u). The full HL-RF
        // step checks both the normal residual and tangential stationarity.
        let mut step = screen.boundary(projection)?.shift;
        for (delta, x) in step.iter_mut().zip(&u) {
            *delta -= x;
        }
        let length = norm(&step);
        if !length.is_finite() {
            return Err(error("non-finite AIS tangent projection"));
        }
        Ok(Trial {
            u,
            g,
            normal: screen.sigma(),
            projection,
            step,
            length,
        })
    };

    let mut p = trial(mode.start.to_vec())?;
    let mut relaxation = 1.;
    loop {
        let beta = norm(&p.u);
        if p.length <= MPP_TOL {
            if p.projection >= 0. || !beta.is_finite() || beta == 0. {
                return Err(error("AIS MPP must face the safe origin"));
            }
            return Ok(Mpp {
                spec: mode.spec,
                u_star: p.u,
                beta,
                solves,
            });
        }
        // Armijo backtracking for ||u||²/2 + c |g| / ||grad||, holding the
        // normal fixed during this line search. Work with merit differences.
        let residual = p.g.abs() / p.normal;
        let c = 2. * beta.max(residual).max(1.);
        let linear = dot(&p.u, &p.step);
        let slope = linear - c * residual;
        if !slope.is_finite() || !(p.length * p.length).is_finite() {
            return Err(error("non-finite AIS search merit"));
        }
        let mut t = (8. / p.length).min(relaxation);
        loop {
            let next = trial(p.u.iter().zip(&p.step).map(|(x, d)| x + t * d).collect())?;
            let change = t * (linear + 0.5 * t * p.length * p.length)
                + c * ((next.g.abs() - p.g.abs()) / p.normal);
            if !change.is_finite() {
                return Err(error("non-finite AIS merit change"));
            }
            // Near convergence the change in |g| may be below DC roundoff.
            if change <= 1e-4 * t * slope || next.length <= 0.5 * p.length {
                // A curved tangent can make successive projections alternate.
                // Estimate the zero of the step along the accepted secant,
                // retaining the merit safeguard on the next iteration.
                let ratio = dot(&p.step, &next.step) / (p.length * p.length);
                relaxation = if ratio < -0.1 { t / (1. - ratio) } else { 1. };
                p = next;
                break;
            }
            t *= 0.5;
        }
    }
}

// Use the same 52-bit grid for categorical draws and density masses. A
// component with no representable mass would silently lose its coverage.
const GRID: u64 = 1 << 52;

struct Component {
    cutoff: u64,
    scale: f64,
    log_factor: f64,
}

struct Mixture {
    nominal: u64,
    shifted: Vec<Component>,
}

impl Mixture {
    fn new(cfg: &AisConfig<'_>, specs: usize, d: usize) -> Result<Self> {
        if cfg.samples < 2 || cfg.workers == 0 || d == 0 || specs == 0 || specs > cfg.modes.len() {
            return Err(error(
                "invalid AIS budget, dimension or specification count",
            ));
        }
        let nominal = match cfg.defensive_weight {
            None => 0,
            Some(w) => {
                let cutoff = (w * GRID as f64).round() as u64;
                if cutoff == 0 || cutoff >= GRID {
                    return Err(error("invalid AIS defensive probability"));
                }
                cutoff
            }
        };
        let total: f64 = cfg.modes.iter().map(|m| m.weight).sum();
        let mut covered = vec![false; specs];
        let mut shifted = Vec::with_capacity(cfg.modes.len());
        let mut sum = 0.;
        let mut prev = nominal;
        for m in cfg.modes {
            if m.spec >= specs
                || m.start.len() != d
                || !all_finite(m.start)
                || !total.is_finite()
                || m.weight <= 0.
                || m.scale <= 0.
                || !(m.scale * m.scale).is_normal()
            {
                return Err(error("invalid AIS mode, weight or scale"));
            }
            covered[m.spec] = true;
            sum += m.weight;
            let cutoff = nominal + ((sum / total) * (GRID - nominal) as f64).round() as u64;
            if cutoff <= prev {
                return Err(error("unrepresentable AIS component mass"));
            }
            let mass = (cutoff - prev) as f64 / GRID as f64;
            shifted.push(Component {
                cutoff,
                scale: m.scale,
                log_factor: mass.ln() - d as f64 * m.scale.ln(),
            });
            prev = cutoff;
        }
        if covered.contains(&false) || prev != GRID {
            return Err(error("missing AIS specification or probability mass"));
        }
        // A component at least as wide as the target ensures a finite second moment.
        if nominal == 0 && !shifted.iter().any(|c| c.scale >= 1.) {
            return Err(error(
                "AIS without a defensive component requires at least one mode with scale >= 1.0",
            ));
        }
        Ok(Self { nominal, shifted })
    }

    fn nominal_mass(&self) -> f64 {
        self.nominal as f64 / GRID as f64
    }

    fn draw(&self, seed: u64, index: usize, mpps: &[Mpp]) -> Result<(Vec<f64>, f64)> {
        let key = mix(seed ^ mix((index as u64).wrapping_add(0x9e37_79b9_7f4a_7c15)));
        let choice = mix(key) >> 12;
        let mut u: Vec<_> = (0..mpps[0].u_star.len())
            .map(|j| normal(mix(key.wrapping_add(j as u64 + 1))))
            .collect();
        if choice >= self.nominal {
            let k = self.shifted.partition_point(|c| c.cutoff <= choice);
            for (x, mu) in u.iter_mut().zip(&mpps[k].u_star) {
                *x = mu + self.shifted[k].scale * *x;
            }
        }
        let w = self.likelihood(&u, mpps)?;
        Ok((u, w))
    }

    fn likelihood(&self, u: &[f64], mpps: &[Mpp]) -> Result<f64> {
        // log(q / phi) by log-add-exp. Cancel the common normalizing
        // constant analytically and include *every* component exactly once.
        let mut log_ratio = self.nominal_mass().ln();
        let norm2 = dot(u, u);
        for (c, mpp) in self.shifted.iter().zip(mpps) {
            let distance2 = compensated_sum(
                u.iter()
                    .zip(&mpp.u_star)
                    .map(|(x, mu)| ((x - mu) / c.scale).powi(2)),
            );
            let term = c.log_factor + 0.5 * (norm2 - distance2);
            if !term.is_finite() {
                return Err(error("non-finite AIS log density"));
            }
            log_ratio = log_ratio.max(term) + (-(term - log_ratio).abs()).exp().ln_1p();
        }
        let w = (-log_ratio).exp();
        if !w.is_normal() {
            return Err(error(
                "AIS likelihood ratio underflow or overflow (check for extreme sigma or scale)",
            ));
        }
        Ok(w)
    }
}

struct Draw {
    weight: f64,
    failure_u: Option<Vec<f64>>,
    digest: [u8; 32],
}

impl Draw {
    fn contribution(&self) -> f64 {
        if self.failure_u.is_some() {
            self.weight
        } else {
            0.
        }
    }
}

impl<'a> AisConfig<'a> {
    pub fn new(modes: &'a [Mode<'a>], samples: usize) -> Self {
        Self {
            modes,
            samples,
            workers: 1,
            seed: 0,
            correlation: None,
            defensive_weight: Some(0.1),
        }
    }

    /// Supply a deterministic (g_m, grad_z g_m) at each search point and all
    /// margins in specification order at each estimation point. Any g_m <= 0
    /// counts as one failure. Both callbacks see z, including correlation.
    ///
    /// The fixed-budget probability estimator is unbiased under IID sampling.
    /// The 8.57σ Box-Muller grid cap omits `< d * 1e-17` of one-sided noise mass, negligible below 8σ.
    /// Solver errors, no observed failures or undefined diagnostics withhold the
    /// report. Never discard unresolved points or reseed until a run succeeds.
    pub fn estimate<M: AsRef<[f64]>>(
        &self,
        specs: usize,
        mut adjoint: impl FnMut(usize, &[f64]) -> Result<(f64, Vec<f64>)>,
        margins: impl Fn(&[f64]) -> Result<M> + Sync,
    ) -> Result<AisReport> {
        let d = self.modes.first().map_or(0, |m| m.start.len());
        let mixture = Mixture::new(self, specs, d)?;
        let l = Cholesky::new(self.correlation, d)?;
        let mut mpps = Vec::with_capacity(self.modes.len());
        for mode in self.modes {
            let mpp = discover(mode, &l, &mut adjoint)?;
            if mpp.u_star.iter().any(|&v| v + mode.scale == v) {
                return Err(error("AIS component scale lost to rounding"));
            }
            mpps.push(mpp);
        }

        // All specs share the proposal, but a distant center on the
        // opposite side can still miss a nearer failure.
        if d == 1 {
            let side = |mpp: &Mpp| usize::from(mpp.u_star[0] > 0.);
            let mut nearest = [f64::INFINITY; 2];
            for mpp in &mpps {
                let i = side(mpp);
                nearest[i] = nearest[i].min(mpp.beta);
            }
            for mpp in &mut mpps {
                if nearest[1 - side(mpp)] <= mpp.beta + MPP_TOL {
                    continue;
                }
                let inset = MPP_TOL.min(0.5 * mpp.beta);
                let opposite = -(mpp.beta - inset).copysign(mpp.u_star[0]);
                let spec = mpp.spec;
                let (g, _) = evaluate(spec, &[opposite], &l, &mut mpp.solves, &mut adjoint)
                    .map_err(|e| {
                        error(format!(
                            "AIS spec {spec} opposite-side check failed at {opposite}: {e}"
                        ))
                    })?;
                if g <= 0. {
                    return Err(error(format!(
                        "AIS proposal missed a closer failure on the opposite side for spec {spec}"
                    )));
                }
            }
        }

        // Cold solves are independent. The pool returns absolute sample order,
        // so neither the moments nor the digest depend on worker scheduling.
        let draws = BranchPool::map_sweep(
            self.samples,
            self.workers,
            || Ok(Vec::<u8>::new()),
            |bytes, i| {
                let (u, weight) = mixture.draw(self.seed, i, &mpps)?;
                let values = margins(&l.apply(&u)?)?;
                let g = values.as_ref();
                if g.len() != specs || !all_finite(g) {
                    return Err(error(format!("invalid AIS margins at sample {i}")));
                }
                bytes.clear();
                bytes.extend_from_slice(&(i as u64).to_le_bytes());
                for value in u.iter().chain([&weight]).chain(g) {
                    bytes.extend_from_slice(&value.to_le_bytes());
                }
                Ok(Draw {
                    weight,
                    failure_u: g.iter().any(|&v| v <= 0.).then_some(u),
                    digest: portable_sha::sha256_bytes(bytes),
                })
            },
        )?;
        summarize(mpps, &draws, &l, mixture.nominal_mass(), specs)
    }
}

fn kish(draws: &[Draw], value: impl Fn(&Draw) -> f64) -> f64 {
    let max = draws.iter().map(&value).fold(0., f64::max);
    let scaled = draws.iter().map(|row| value(row) / max);
    compensated_sum(scaled.clone()).powi(2) / compensated_sum(scaled.map(|x| x * x))
}

fn summarize(
    mpps: Vec<Mpp>,
    draws: &[Draw],
    l: &Cholesky,
    nominal: f64,
    specs: usize,
) -> Result<AisReport> {
    let d = mpps[0].u_star.len();
    let n = draws.len() as f64;
    let total = compensated_sum(draws.iter().map(Draw::contribution));
    let p = total / n;
    if !(p > 0. && p < 1.) {
        return Err(error(
            "AIS needs a failure probability strictly between zero and one",
        ));
    }
    // Include all zero contributions. No self-normalization by sum(w).
    let ss = compensated_sum(draws.iter().map(|row| (row.contribution() - p).powi(2)));
    let se = (ss / (n * (n - 1.))).sqrt();
    let rse = se / p;
    let vrf = p * (1. - p) / (n * se.powi(2));
    let ess = kish(draws, |row| row.weight);
    let failure_ess = kish(draws, Draw::contribution);
    if se <= 0. || vrf <= 0. || !all_finite(&[se, rse, vrf, ess, failure_ess]) {
        return Err(error("undefined AIS uncertainty or effective sample size"));
    }
    let radius = 1.959_963_984_540_054 * se;
    let defensive_ci95 = (nominal > 0.).then(|| {
        // For 0 <= Y <= 1/nominal, the Chernoff exponent for observation p
        // and mean m is >= n*nominal*(p-m)^2 / (2 max(m,p)). Invert with
        // 0.025 per tail, using only the pre-sampling bound on Y.
        let a = 40_f64.ln() / (n * nominal);
        [
            (p - (2. * p * a).sqrt()).max(0.),
            (p + a + (a * (a + 2. * p)).sqrt()).min(1.),
        ]
    });

    let mut digest = b"high-sigma-ais/v1".to_vec();
    for size in [d, specs, draws.len()] {
        digest.extend_from_slice(&(size as u64).to_le_bytes());
    }
    let mut failures = 0;
    let mut mean_failure_u = vec![0.; d];
    let mut second = vec![0.; d];
    for row in draws {
        digest.extend_from_slice(&row.digest);
        if let Some(u) = &row.failure_u {
            failures += 1;
            let mass = row.weight / total;
            for (mean, v) in mean_failure_u.iter_mut().zip(u) {
                *mean += mass * v;
            }
            for (square, z) in second.iter_mut().zip(l.apply(u)?.iter()) {
                *square += mass * z * z;
            }
        }
    }
    if !all_finite(&mean_failure_u) || !all_finite(&second) {
        return Err(error("non-finite AIS conditional moments"));
    }
    let mut culprits: Vec<_> = l
        .apply(&mean_failure_u)?
        .iter()
        .zip(second)
        .enumerate()
        .map(|(index, (&mean, sq))| Culprit {
            index,
            mean,
            rms: sq.sqrt(),
        })
        .collect();
    culprits.sort_by(|a, b| b.rms.total_cmp(&a.rms).then_with(|| a.index.cmp(&b.index)));
    Ok(AisReport {
        mpps,
        samples: draws.len(),
        failures,
        p_fail: p,
        sigma: high_sigma::beta(p),
        se,
        rse,
        ci95: [(p - radius).max(0.), (p + radius).min(1.)],
        defensive_ci95,
        ess,
        failure_ess,
        vrf,
        mean_failure_u,
        culprits,
        sha256: portable_sha::hex(&portable_sha::sha256_bytes(&digest)),
    })
}

/// A named primitive supported by [Circuit::dc_mismatch], for example
/// "M1.vth0". Nominal and one-sigma increments use signed card units.
#[derive(Clone, Copy, Debug)]
pub struct DcVariable<'a> {
    pub name: &'a str,
    pub nominal: f64,
    pub sigma: f64,
}

/// A limit on V(positive) - V(negative). Equality counts as failure.
#[derive(Clone, Copy, Debug)]
pub struct DcSpec<'a> {
    pub positive: &'a str,
    pub negative: &'a str,
    pub limit: YieldLimit,
}

impl DcSpec<'_> {
    fn nodes(&self, c: &Circuit) -> Result<(Node, Node)> {
        let node = |name| {
            c.node(name)
                .ok_or_else(|| error(format!("unknown AIS node {name}")))
        };
        Ok((node(self.positive)?, node(self.negative)?))
    }

    fn margin(&self, output: f64) -> (f64, f64) {
        match self.limit {
            YieldLimit::Lower(v) => (output - v, 1.),
            YieldLimit::Upper(v) => (v - output, -1.),
        }
    }
}

impl AisConfig<'_> {
    /// Build a cold circuit with exactly the supplied physical values
    /// (nominal + sigma * z) in variable order, holding all other parameters
    /// fixed. Each trial calls [Circuit::dc_mismatch] once for a scalar output,
    /// regardless of the number of axes. Each estimation draw settles one
    /// operating point shared by all specifications.
    pub fn estimate_dc(
        &self,
        variables: &[DcVariable<'_>],
        specs: &[DcSpec<'_>],
        backend: &Backend,
        build: impl Fn(&[f64]) -> Result<Circuit> + Sync,
    ) -> Result<AisReport> {
        if self
            .modes
            .first()
            .is_none_or(|m| m.start.len() != variables.len())
            || specs.iter().any(|s| {
                !s.margin(0.).0.is_finite()
                    || s.positive.is_empty()
                    || s.negative.is_empty()
                    || s.positive.eq_ignore_ascii_case(s.negative)
            })
        {
            return Err(error("invalid AIS DC specification or dimension"));
        }
        let mut axes = Vec::with_capacity(variables.len());
        for (i, v) in variables.iter().enumerate() {
            if v.name.is_empty()
                || !v.nominal.is_finite()
                || !(v.sigma.is_finite() && v.sigma > 0.)
                || variables[..i]
                    .iter()
                    .any(|other| v.name.eq_ignore_ascii_case(other.name))
            {
                return Err(error("invalid AIS DC mismatch variable"));
            }
            axes.push(DcMismatchAxis {
                parameter: DcMismatchParameter::Primitive(v.name.into()),
                sigma: v.sigma,
            });
        }
        let backend = backend.limited_workers(1);
        let point = |z: &[f64]| {
            let values: Vec<_> = variables
                .iter()
                .zip(z)
                .map(|(v, x)| v.nominal + v.sigma * x)
                .collect();
            if !all_finite(&values) {
                return Err(error("non-finite AIS DC parameter"));
            }
            let c = build(&values)?;
            c.set_osdi_workers(1);
            Ok((c, values))
        };
        self.estimate(
            specs.len(),
            |m, z| {
                let (c, values) = point(z)?;
                let dc = c.dc_mismatch(specs[m].nodes(&c)?, &axes, None, &backend)?;
                let (g, sign) = specs[m].margin(dc.output);
                if dc
                    .axes
                    .iter()
                    .zip(values)
                    .any(|(axis, v)| axis.nominal != v)
                {
                    return Err(error("AIS builder changed a requested DC parameter"));
                }
                Ok((g, dc.axes.iter().map(|a| sign * a.sensitivity).collect()))
            },
            |z| {
                let (mut c, _) = point(z)?;
                let bias = c.operating_point(None, None, &backend)?;
                specs
                    .iter()
                    .map(|s| {
                        let (p, n) = s.nodes(&c)?;
                        Ok(s.margin(voltage(&bias, p) - voltage(&bias, n)).0)
                    })
                    .collect::<Result<Vec<_>>>()
            },
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{adjoint::normal_tail, CircuitBuilder, Mos1, MosType, Source, GROUND};
    use std::sync::atomic::{AtomicUsize, Ordering};

    fn certify(r: &AisReport, reference: f64) {
        println!(
            "N={} MPP solves={:?} p={:.9e} ref={:.9e} sigma={:.5} SE={:.5e} RSE={:.3}% ESS={:.1} failure ESS={:.1} VRF={:.1}",
            r.samples, r.mpps.iter().map(|m| m.solves).collect::<Vec<_>>(),
            r.p_fail, reference, r.sigma, r.se, 100. * r.rse, r.ess, r.failure_ess, r.vrf
        );
        assert!(r.mpps.iter().all(|m| m.solves <= 25));
        assert!((r.p_fail - reference).abs() <= 3. * r.se);
        assert!(r.rse <= 0.08 && r.vrf >= 10_000.);
        assert!(r.ci95[0] < r.p_fail && r.p_fail < r.ci95[1]);
        assert!(r.ess > 1. && r.ess <= r.samples as f64);
        assert!(r.failure_ess > 1. && r.failure_ess <= r.failures as f64);
        let n = r.samples as f64;
        let rse2 = (n / r.failure_ess - 1.) / (n - 1.);
        assert!((r.rse.powi(2) - rse2).abs() < 1e-14);
        assert!((normal_tail(r.sigma) / r.p_fail - 1.).abs() < 1e-12);
    }

    fn phi(t: f64) -> f64 {
        (-0.5 * t * t).exp() / std::f64::consts::TAU.sqrt()
    }

    #[test]
    fn curved_quadratic_and_disjoint_union_match_quadrature() -> Result<()> {
        // At fixed y, the two tails in x are disjoint. Integrate their exact
        // conditional masses over y. The omitted normal mass is below 2e-23.
        let surfaces = [(4.9, 1., 0.03, 0.8), (5.1, -1., 0.04, -0.5)];
        let boundary = |m: usize, y: f64| {
            let (b, _, k, a) = surfaces[m];
            b + k * (y - a).powi(2)
        };
        let margin = |m, z: &[f64]| boundary(m, z[1]) - surfaces[m].1 * z[0];
        let mut modes = [Mode::new(0, &[0., 0.]), Mode::new(1, &[-4., -1.])];
        modes[0].weight = 2.;
        modes[0].scale = 0.85;
        modes[1].scale = 1.1;
        for specs in 1..=2 {
            let integrate = |n: usize| {
                let h = 20. / n as f64;
                h * (0..n)
                    .map(|i| {
                        let y = -10. + (i as f64 + 0.5) * h;
                        phi(y) * (0..specs).map(|m| normal_tail(boundary(m, y))).sum::<f64>()
                    })
                    .sum::<f64>()
            };
            let reference = integrate(2048);
            assert!((integrate(1024) - reference).abs() < 1e-18);
            assert!((1e-7..1e-6).contains(&reference));
            let mut cfg = AisConfig::new(&modes[..specs], 2048);
            cfg.seed = 0x5a17;
            cfg.workers = 4;
            let report = cfg.estimate(
                specs,
                |m, z| {
                    let (_, sign, k, a) = surfaces[m];
                    Ok((margin(m, z), vec![-sign, 2. * k * (z[1] - a)]))
                },
                |z| Ok((0..specs).map(|m| margin(m, z)).collect::<Vec<_>>()),
            )?;
            certify(&report, reference);
            assert_eq!(report.mpps.len(), specs);
            for point in &report.mpps {
                let m = point.spec;
                let (_, sign, k, a) = surfaces[m];
                let (x, y) = (point.u_star[0], point.u_star[1]);
                assert!((4.5..5.5).contains(&point.beta));
                assert!(margin(m, &point.u_star).abs() < 1e-8);
                assert!((y + sign * x * 2. * k * (y - a)).abs() < 2e-8);
            }
            assert_eq!(report.culprits[0].index, 0);
            let [lo, hi] = report.defensive_ci95.unwrap();
            assert!(lo <= reference && reference <= hi);
        }
        Ok(())
    }

    #[test]
    fn two_starts_one_symmetric_spec_without_nominal_component() -> Result<()> {
        let modes = [Mode::new(0, &[-3.]), Mode::new(0, &[3.])];
        let mut cfg = AisConfig::new(&modes, 2048);
        cfg.defensive_weight = None;
        let report = cfg.estimate(
            1,
            |_, z| Ok((25. - z[0].powi(2), vec![-2. * z[0]])),
            |z| Ok([25. - z[0].powi(2)]),
        )?;
        certify(&report, 2. * normal_tail(5.));
        assert!((report.mpps[0].u_star[0] + 5.).abs() < 1e-8);
        assert!((report.mpps[1].u_star[0] - 5.).abs() < 1e-8);
        assert!(report.mean_failure_u[0].abs() < 1.);
        assert!(report.culprits[0].rms > 5.);
        assert!(report.defensive_ci95.is_none());
        Ok(())
    }

    const RHO: f64 = 0.2;
    const S1: f64 = 0.014;
    const S2: f64 = 0.010;
    const LIMIT: f64 = 0.09;

    // NMOS input pair with a shared tail and diode-connected PMOS loads.
    // The two Vth values are the actual MOS card parameters, in volts.
    fn differential_pair(vth: &[f64]) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-10, 1e-15, 1e-12)?;
        let supply = b.node("supply");
        let gate = b.node("gate");
        let tail = b.node("tail");
        b.voltage(supply, GROUND, Source::Dc(1.8));
        b.voltage(gate, GROUND, Source::Dc(0.98));
        b.current(tail, GROUND, Source::Dc(100e-6));
        for (out, name, vt) in [("left", "M1", vth[0]), ("right", "M2", vth[1])] {
            let drain = b.node(out);
            let mut input = Mos1::new(MosType::Nmos, drain, gate, tail, GROUND);
            input.vth = vt;
            input.lambda = 0.04;
            b.named_mos1(name, input);
            let mut load = Mos1::new(MosType::Pmos, drain, drain, supply, supply);
            load.kp = 80e-6;
            load.lambda = 0.06;
            b.mos1(load);
        }
        b.build()
    }

    fn offset(vth: &[f64]) -> Result<f64> {
        let mut c = differential_pair(vth)?;
        let x = c.operating_point(None, None, &Backend::Sparse)?;
        Ok(x[c.node("left").unwrap().0] - x[c.node("right").unwrap().0])
    }

    // Independent randomized stratified IS. Rotate onto the standardized
    // threshold difference t, with an independent Gaussian common mode v.
    // Sample t from Laplace(5, 0.2) with full support. Neither the rotation,
    // the proposal nor the integration weights use the discovered MPPs.
    fn reference_offset() -> Result<(f64, f64)> {
        const STRATA: usize = 1024;
        const REPS: usize = 16;
        let sd = (S1 * S1 + S2 * S2 - 2. * RHO * S1 * S2).sqrt();
        let k = (1. - RHO * RHO).sqrt();
        let mut estimates = Vec::new();
        for rep in 0..REPS {
            let mut sum = 0.;
            for i in 0..STRATA {
                let key = mix(0x3141_5926_5358_9793 ^ (rep * STRATA + i) as u64);
                let jitter = ((key >> 32) as f64 + 0.5) / (1_u64 << 32) as f64;
                let f = (i as f64 + jitter) / STRATA as f64;
                let t = 5. - (f - 0.5).signum() * (2. * f.min(1. - f)).ln() / 5.;
                let v = normal(key);
                let left = S1 * ((S1 - RHO * S2) * t + S2 * k * v) / sd;
                let right = S2 * ((RHO * S1 - S2) * t + S1 * k * v) / sd;
                let output = offset(&[0.45 + left, 0.45 + right])?;
                assert!(output.is_finite());
                if output >= LIMIT {
                    sum += phi(t) / (2.5 * (-5. * (t - 5.).abs()).exp());
                }
            }
            estimates.push(sum / STRATA as f64);
        }
        let p = estimates.iter().sum::<f64>() / REPS as f64;
        let ss = estimates.iter().map(|x| (x - p).powi(2)).sum::<f64>();
        Ok((p, (ss / (REPS * (REPS - 1)) as f64).sqrt()))
    }

    #[test]
    fn correlated_cmos_dc_adjoint_matches_independent_is_bit_exact_across_workers() -> Result<()> {
        let axes = [
            DcVariable {
                name: "M1.vth0",
                nominal: 0.45,
                sigma: S1,
            },
            DcVariable {
                name: "M2.vth0",
                nominal: 0.45,
                sigma: S2,
            },
        ];
        let specs = [DcSpec {
            positive: "left",
            negative: "right",
            limit: YieldLimit::Upper(LIMIT),
        }];
        let correlation = [vec![1., RHO], vec![RHO, 1.]];
        let modes = [Mode {
            scale: 0.85,
            ..Mode::new(0, &[0., 0.])
        }];
        let run = |workers| -> Result<AisReport> {
            let calls = AtomicUsize::new(0);
            let mut cfg = AisConfig::new(&modes, 1536);
            cfg.seed = 0x6d6f_7331;
            cfg.workers = workers;
            cfg.correlation = Some(&correlation);
            cfg.defensive_weight = Some(0.05);
            let report = cfg.estimate_dc(&axes, &specs, &Backend::Sparse, |params| {
                calls.fetch_add(1, Ordering::Relaxed);
                differential_pair(params)
            })?;
            let solves = report.mpps[0].solves;
            assert_eq!(calls.into_inner(), cfg.samples + solves);
            assert!((3..=25).contains(&solves));
            Ok(report)
        };
        let r = run(1)?;
        let parallel = run(4)?;
        println!("CMOS MPP={:?}, SHA-256={}", r.mpps[0], r.sha256);
        let bits = |a: &AisReport| {
            [a.p_fail, a.sigma, a.se, a.rse, a.ess, a.failure_ess, a.vrf].map(f64::to_bits)
        };
        assert_eq!(bits(&r), bits(&parallel));
        assert_eq!(r.sha256, parallel.sha256);
        assert_eq!(r, parallel);
        assert_eq!(r.sha256.len(), 64);
        assert!(r.sigma >= 4.8 && r.p_fail < 2e-6);
        assert_eq!(r.culprits[0].index, 0);
        assert!(r.culprits[0].mean > 0. && r.culprits[1].mean < 0.);
        // Independently rebias the point and check stationarity along a
        // tangent to the sphere. The search itself uses only adjoints.
        let mpp = &r.mpps[0];
        let (x, y) = (mpp.u_star[0], mpp.u_star[1]);
        let along_tangent = |h: f64| {
            let u = x - h * y / mpp.beta;
            let v = y + h * x / mpp.beta;
            offset(&[
                0.45 + S1 * u,
                0.45 + S2 * (RHO * u + (1. - RHO * RHO).sqrt() * v),
            ])
        };
        assert!((along_tangent(0.)? - LIMIT).abs() < 1e-9);
        assert!((along_tangent(1e-3)? - along_tangent(-1e-3)?).abs() < 1e-10);
        let (reference, ref_se) = reference_offset()?;
        println!("Independent Laplace reference p={reference:.9e} SE={ref_se:.4e}");
        assert!(ref_se < 0.005 * reference && reference < 2e-6);
        certify(&r, reference);
        assert!(r.samples as f64 * r.vrf > 1e8);
        Ok(())
    }

    #[test]
    fn exact_balance_including_nominal_and_overlapping_components() -> Result<()> {
        let modes = [
            Mode {
                weight: 2.,
                scale: 0.5,
                ..Mode::new(0, &[0.])
            },
            Mode::new(1, &[0.]),
        ];
        let mut cfg = AisConfig::new(&modes, 32);
        cfg.defensive_weight = Some(0.25);
        let mixture = Mixture::new(&cfg, 2, 1)?;
        let mpps = [0, 1].map(|spec| {
            let beta = 5. + spec as f64;
            Mpp {
                spec,
                u_star: vec![beta],
                beta,
                solves: 2,
            }
        });
        for x in [-3., 0., 4.5, 5., 5.5, 8.] {
            let q = 0.25 * phi(x) + 0.5 * phi((x - 5.) / 0.5) / 0.5 + 0.25 * phi(x - 6.);
            assert!((mixture.likelihood(&[x], &mpps)? * q / phi(x) - 1.).abs() < 1e-14);
        }
        // Both absolute densities underflow here, but the ratio is four.
        assert!((mixture.likelihood(&[-1000.], &mpps)? - 4.).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn correlated_six_sigma_nested_failures_count_once() -> Result<()> {
        let modes = [Mode::new(0, &[0., 0.]), Mode::new(1, &[0., 0.])];
        let correlation = [vec![1., 0.6], vec![0.6, 1.]];
        let mut cfg = AisConfig::new(&modes, 3072);
        cfg.correlation = Some(&correlation);
        let r = cfg.estimate(
            2,
            |m, z| Ok((6. + 0.1 * m as f64 - z[1], vec![0., -1.])),
            |z| Ok([6. - z[1], 6.1 - z[1]]),
        )?;
        let reference = 9.865_876_450_376_98e-10;
        certify(&r, reference);
        for p in &r.mpps {
            assert_eq!(p.solves, 2);
            assert!((p.beta - 6. - 0.1 * p.spec as f64).abs() < 1e-12);
            assert!((p.u_star[0] - 0.6 * p.beta).abs() < 1e-12);
            assert!((p.u_star[1] - 0.8 * p.beta).abs() < 1e-12);
        }
        assert_eq!(r.culprits[0].index, 1);
        assert!((r.culprits[0].mean - phi(6.) / reference).abs() < 0.05);
        Ok(())
    }

    #[test]
    fn invalid_inputs_abort_before_sampling() {
        let modes = [Mode::new(0, &[0., 0.])];
        let base = AisConfig::new(&modes, 20);
        let invalid = |cfg: AisConfig<'_>| {
            assert!(cfg
                .estimate::<[f64; 1]>(
                    1,
                    |_, _| panic!("invalid configuration reached the adjoint"),
                    |_| panic!("invalid configuration reached sampling"),
                )
                .is_err());
        };
        invalid(AisConfig { samples: 0, ..base });
        invalid(AisConfig { samples: 1, ..base });
        invalid(AisConfig { workers: 0, ..base });
        invalid(AisConfig { modes: &[], ..base });
        invalid(AisConfig {
            modes: &[Mode::new(1, &[0.])],
            ..base
        });
        for weight in [0., -1., f64::NAN, f64::INFINITY] {
            invalid(AisConfig {
                modes: &[Mode { weight, ..modes[0] }],
                ..base
            });
            invalid(AisConfig {
                modes: &[Mode {
                    scale: weight,
                    ..modes[0]
                }],
                ..base
            });
            invalid(AisConfig {
                defensive_weight: Some(weight),
                ..base
            });
        }
        invalid(AisConfig {
            defensive_weight: Some(1.),
            ..base
        });
        for scale in [0.5, 0.7, 1_f64.next_down()] {
            let pair = [Mode { scale, ..modes[0] }, modes[0]];
            let mut cfg = AisConfig {
                modes: &pair[..1],
                defensive_weight: Some(0.25),
                ..base
            };
            assert!(Mixture::new(&cfg, 1, 2).is_ok());
            cfg.defensive_weight = None;
            invalid(cfg);
            cfg.modes = &pair;
            assert!(Mixture::new(&cfg, 1, 2).is_ok());
        }
        for matrix in [
            vec![vec![1.]],
            vec![vec![1., 0.3], vec![0.2, 1.]],
            vec![vec![1., 1.], vec![1., 1.]],
            vec![vec![1., f64::NAN], vec![f64::NAN, 1.]],
            vec![vec![1., 0.8, 0.8], vec![0.8, 1., -0.8], vec![0.8, -0.8, 1.]],
        ] {
            invalid(AisConfig {
                modes: &[Mode::new(0, &vec![0.; matrix.len().max(2)])],
                correlation: Some(&matrix),
                ..base
            });
        }
    }

    #[test]
    fn opposite_side_check_names_the_unresolved_spec_before_sampling() {
        let modes = [Mode::new(0, &[0.]), Mode::new(1, &[1.])];
        let err = AisConfig::new(&modes, 32)
            .estimate::<[f64; 2]>(
                2,
                |m, z| {
                    if m == 1 && z[0] < 0. {
                        return Err(error("invalid resistance"));
                    }
                    Ok((4. + m as f64 - z[0], vec![-1.]))
                },
                |_| panic!("unresolved opposite side reached sampling"),
            )
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("spec 1")
                && err.contains("opposite-side check")
                && err.contains("invalid resistance"),
            "{err}"
        );
    }

    #[test]
    fn no_partial_report_for_flat_or_unresolved_surfaces() {
        let modes = [Mode::new(0, &[0.])];
        let cfg = AisConfig::new(&modes, 32);
        let never = |_: &[f64]| -> Result<[f64; 1]> { panic!("failed MPP reached sampling") };
        for (g, grad) in [(1., 0.), (0., -1.), (1., f64::NAN), (f64::INFINITY, 1.)] {
            assert!(cfg.estimate(1, |_, _| Ok((g, vec![grad])), never).is_err());
        }
        // Nonzero initial gradient but an exactly flat boundary at x = 5.
        assert!(cfg
            .estimate(
                1,
                |_, u| {
                    let t = u[0] / 5.;
                    Ok((
                        5. * (1. - t).powi(2) * (1. + t),
                        vec![-1. - 2. * t + 3. * t * t],
                    ))
                },
                never
            )
            .is_err());
        let mut calls = 0;
        assert!(cfg
            .estimate(
                1,
                |_, u| {
                    calls += 1;
                    let g = (-u[0]).exp();
                    Ok((g, vec![-g]))
                },
                never
            )
            .is_err());
        assert_eq!(calls, 25);
        let linear = |_: usize, z: &[f64]| Ok((5. - z[0], vec![-1.]));
        assert!(cfg.estimate(1, linear, |_| Ok([f64::NAN])).is_err());
        assert!(cfg.estimate(1, linear, |_| Ok([1.])).is_err());
        assert!(cfg.estimate(1, linear, |_| Ok([0., 0.])).is_err());
        assert!(cfg
            .estimate::<[f64; 1]>(1, linear, |_| Err(error("DC failed")))
            .is_err());
    }
}
