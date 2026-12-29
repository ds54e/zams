//! Deterministic WCD centering. A surrogate call costs one evaluation.
//! In deck mode every simulated corner costs one evaluation, including
//! finite differences and rejected steps. See [`TrustRegionStepper::run_deck`].
#[path = "../analysis/center/mod.rs"]
mod analysis;
mod deck;
mod minimax;
mod spectre;
pub use analysis::*;
pub use deck::{
    DeckPlan, DeckTrace, MetricGradient, NetlistGradientProvider, NetlistGradients, NetlistPoint,
};
use Failure::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Failure {
    Nominal,
    InvalidAxis,
    Wcc,
    Freeze,
    Bounds,
    SolverFailures,
    DrivenOrbitUnstable,
    NonFinite,
    LowBudget,
    NoGradient,
    DeckInput,
    DeckSolve,
    DeckUnresolved,
    DeckAssertion,
    DeckInfeasible,
    UnmodeledRegion,
    SigmaNExceeded,
    Write,
}
impl Failure {
    pub fn status(self) -> (u8, &'static str) {
        match self {
            Nominal => (1, "NOMINAL_FAIL"),
            InvalidAxis => (2, "INVALID_AXIS"),
            Wcc => (2, "WCC_UNSUPPORTED"),
            Freeze => (3, "FREEZE_PDK_MISMATCH"),
            Bounds => (3, "BOUNDS_VIOLATION"),
            SolverFailures => (4, "SOLVER_FAILURES"),
            DrivenOrbitUnstable => (4, "DRIVEN_ORBIT_UNSTABLE"),
            NonFinite => (4, "NON_FINITE"),
            LowBudget => (5, "LOW_BUDGET"),
            NoGradient => (5, "NO_GRADIENT"),
            DeckInput => (3, "INVALID_DECK_OBJECTIVES"),
            DeckSolve => (5, "DECK_SOLVER_FAILURE"),
            DeckUnresolved => (5, "UNRESOLVED_METRIC"),
            DeckAssertion => (1, "DECK_ASSERTION_FAILED"),
            DeckInfeasible => (1, "SPECS_NOT_MET"),
            UnmodeledRegion => (5, "UNMODELED_REGION"),
            SigmaNExceeded => (5, "SIGMA_N_EXCEEDED"),
            Write => (6, "WRITE_FAILURE"),
        }
    }
}

#[derive(Debug)]
pub struct PlanError {
    pub failure: Failure,
    pub detail: String,
}

impl From<Failure> for PlanError {
    fn from(failure: Failure) -> Self {
        Self {
            failure,
            detail: String::new(),
        }
    }
}

pub struct PelgromCoord {
    pub sigma: f64,
    pub dsigma_dw: f64,
    pub dsigma_dl: f64,
    pub width_axis: usize,
    pub length_axis: usize,
}
impl PelgromCoord {
    /// For SWGEO=0 supply per-finger width and the corresponding sigma.
    pub fn new(sigma: f64, w: f64, l: f64, width_axis: usize, length_axis: usize) -> Self {
        Self {
            sigma,
            dsigma_dw: -0.5 * sigma / w,
            dsigma_dl: -0.5 * sigma / l,
            width_axis,
            length_axis,
        }
    }
}
pub fn assemble_pelgrom_gradients(
    z: &[f64],
    partials: &[f64],
    coords: &[PelgromCoord],
    direct_grad: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(z.len(), coords.len());
    assert_eq!(partials.len(), coords.len());
    let mut dd = direct_grad.to_vec();
    let mut dz = Vec::with_capacity(z.len());
    for (i, c) in coords.iter().enumerate() {
        dz.push(c.sigma * partials[i]);
        dd[c.width_axis] += z[i] * c.dsigma_dw * partials[i];
        dd[c.length_axis] += z[i] * c.dsigma_dl * partials[i];
    }
    (dz, dd)
}

#[derive(Clone, Debug, Default)]
pub struct CenterSurface {
    pub spec_name: String,
    pub surface_id: u64,
    pub beta: f64,
    pub gradient: Vec<f64>,
}

fn finite(x: f64) -> Result<f64, Failure> {
    x.is_finite().then_some(x).ok_or(NonFinite)
}
fn ranked(s: &[CenterSurface], n: usize) -> Result<Vec<&CenterSurface>, Failure> {
    let mut a: Vec<_> = s.iter().collect();
    if a.is_empty() {
        return Err(SolverFailures);
    }
    for v in &a {
        finite(v.beta)?;
        if v.gradient.len() != n {
            return Err(SolverFailures);
        }
        if v.gradient.iter().any(|x| !x.is_finite()) {
            return Err(NonFinite);
        }
    }
    a.sort_by(|x, y| {
        x.beta
            .total_cmp(&y.beta)
            .then(x.spec_name.cmp(&y.spec_name))
            .then(x.surface_id.cmp(&y.surface_id))
            // Oracles may repeat an identifier. Order by the gradient so the
            // cutoff and the weighted sum never depend on arrival order.
            .then_with(|| {
                x.gradient
                    .iter()
                    .zip(&y.gradient)
                    .map(|(a, b)| a.total_cmp(b))
                    .find(|o| o.is_ne())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });
    Ok(a)
}

fn active(s: &[CenterSurface], n: usize) -> Result<Vec<&CenterSurface>, Failure> {
    let mut a = ranked(s, n)?;
    a.truncate(8);
    Ok(a)
}

fn acceptance(gain: f64, predicted: f64) -> (bool, bool) {
    let ratio = if predicted > 0. { gain / predicted } else { 0. };
    (gain > 0. && ratio >= 0.1, ratio >= 0.75)
}

fn next_radius(radius: f64, expand: bool) -> f64 {
    if expand {
        (2. * radius).min(1.)
    } else {
        radius * 0.5
    }
}

// Predict the minimum linearized beta at the actual (possibly snapped) design.
fn prediction(a: &[&CenterSurface], d: &[f64], trial: &[f64]) -> Result<f64, Failure> {
    let mut pred = f64::INFINITY;
    for s in a {
        let delta: f64 = s
            .gradient
            .iter()
            .enumerate()
            .map(|(i, g)| g * (trial[i] - d[i]))
            .sum();
        pred = pred.min(finite((s.beta - a[0].beta) + delta)?);
    }
    Ok(pred)
}

pub fn cauchy_propose(
    surfaces: &[CenterSurface],
    d: &[f64],
    bounds: &[(f64, f64)],
    radius: f64,
) -> Result<(Vec<f64>, f64), Failure> {
    let a = active(surfaces, d.len())?;
    let mut g = vec![0.; d.len()];
    for s in &a {
        // A common factor cancels during normalization and avoids exponential overflow.
        let w = (a[0].beta - s.beta).exp();
        for (v, p) in g.iter_mut().zip(&s.gradient) {
            *v += w * p;
        }
    }
    let norm = g.iter().map(|v| v.abs()).fold(0., f64::max);
    if finite(norm)? == 0. {
        return Err(NoGradient);
    }
    let mut trial = Vec::new();
    for (i, x) in d.iter().enumerate() {
        let &(lo, hi) = bounds.get(i).ok_or(Bounds)?;
        if !(lo <= finite(*x)? && *x <= hi) {
            return Err(Bounds);
        }
        trial.push(finite(x + radius * (g[i] / norm))?.clamp(lo, hi));
    }
    let predicted = prediction(&a, d, &trial)?;
    Ok((trial, predicted))
}

#[derive(Default)]
pub struct Evaluation {
    pub surfaces: Vec<CenterSurface>,
    pub nominal_g: f64,
    pub tangent: f64,
    pub distance: f64,
    pub sigma_n: f64,
    pub lsb: f64,
}
pub trait CenterOracle {
    fn evaluate(&mut self, design: &[f64]) -> Result<Evaluation, Failure>;
    fn checkpoint(&mut self, _: &CenterProgress) -> std::io::Result<()> {
        Ok(())
    }
}

#[derive(Debug)]
pub struct CenterReport {
    pub schema_version: u8,
    pub design_axes: Vec<String>,
    pub initial: Vec<f64>,
    pub r#final: Vec<f64>,
    pub grid_step: Vec<f64>,
    pub initial_beta: f64,
    pub final_beta: f64,
    pub steps_used: u64,
    pub evals_used: u64,
    pub radius_final: f64,
    pub freeze_sha256: String,
    pub exit: u8,
    pub improved: bool,
    pub deck: Option<DeckTrace>,
}
impl CenterReport {
    pub fn json(&self) -> String {
        let axes = self
            .design_axes
            .iter()
            .map(|s| crate::quote_json(s))
            .collect::<Vec<_>>()
            .join(",");
        format!(
            concat!(
                r#"{{"schema":"zams.corner/1","center":{{"schema_version":{},"design_axes":[{}],"#,
                r#""initial":{:?},"final":{:?},"grid_step":{:?},"initial_beta":{:?},"final_beta":{:?},"#,
                r#""steps_used":{},"evals_used":{},"radius_final":{:?},"freeze_sha256":{},"exit":{},"improved":{}{}}}{}}}"#
            ),
            self.schema_version,
            axes,
            self.initial,
            self.r#final,
            self.grid_step,
            self.initial_beta,
            self.final_beta,
            self.steps_used,
            self.evals_used,
            self.radius_final,
            crate::quote_json(&self.freeze_sha256),
            self.exit,
            self.improved,
            self.deck
                .as_ref()
                .map_or_else(String::new, |d| d.fields(self)),
            self.deck
                .as_ref()
                .map_or_else(String::new, |d| d.gradients(self.evals_used))
        )
    }
    pub fn write(&self, mut out: impl std::io::Write) -> Result<(), Failure> {
        out.write_all(self.json().as_bytes())
            .and_then(|_| out.flush())
            .map_err(|_| Write)
    }
}

pub struct TrustRegionStepper {
    pub freeze: CenterFreeze,
    pub wcc: bool,
}
impl TrustRegionStepper {
    fn validate(&self, d: &[f64]) -> Result<(), Failure> {
        if self.wcc {
            return Err(Wcc);
        }
        let f = &self.freeze;
        GridSnap::validate(&f.design_axes, &f.grid_step, &f.bounds)?;
        if finite(f.radius)? <= 0.
            || finite(f.radius_min)? <= 0.
            || f.radius_min > f.radius
            || f.radius > 1.
            || d.len() != f.bounds.len()
        {
            return Err(Bounds);
        }
        for (&x, &(lo, hi)) in d.iter().zip(&f.bounds) {
            if !(lo..=hi).contains(&finite(x)?) {
                return Err(Bounds);
            }
        }
        Ok(())
    }

    fn sample(
        &self,
        o: &mut impl CenterOracle,
        d: &[f64],
        used: &mut u64,
    ) -> Result<(f64, Vec<CenterSurface>), Failure> {
        if *used >= self.freeze.budget.max_evals {
            return Err(LowBudget);
        }
        *used += 1;
        let e = o.evaluate(d)?;
        for x in [e.nominal_g, e.tangent, e.distance, e.sigma_n, e.lsb] {
            finite(x)?;
        }
        if e.nominal_g > 0. {
            return Err(Nominal);
        }
        if e.tangent > 0.002 * e.distance {
            return Err(UnmodeledRegion);
        }
        if e.sigma_n > 0.25 * e.lsb {
            return Err(SigmaNExceeded);
        }
        let beta = active(&e.surfaces, d.len())?[0].beta;
        Ok((beta, e.surfaces))
    }

    pub fn run(&self, o: &mut impl CenterOracle) -> Result<CenterReport, Failure> {
        self.run_plan(o, None)
    }

    /// Resolve a deck reference only when given the plan that contains it.
    pub fn run_plan(
        &self,
        o: &mut impl CenterOracle,
        plan: Option<DeckPlan<'_>>,
    ) -> Result<CenterReport, Failure> {
        self.run_plan_detailed(o, plan).map_err(|e| e.failure)
    }

    /// Preserve the located deck diagnostic alongside the stable failure code.
    pub fn run_plan_detailed(
        &self,
        o: &mut impl CenterOracle,
        plan: Option<DeckPlan<'_>>,
    ) -> Result<CenterReport, PlanError> {
        let f = &self.freeze;
        self.validate(&f.initial)?;
        let mut used = 0;
        let (beta, surfaces) = self.sample(o, &f.initial, &mut used)?;
        if let Some(plan) = plan {
            if let Some(result) = deck::referenced(self, &surfaces, &plan) {
                return result;
            }
            if plan.gradients.is_some() {
                return Err(Failure::DeckInput.into());
            }
        }
        self.advance(
            o,
            CenterProgress {
                step: 0,
                radius: f.radius,
                worst_beta: beta,
                current_design: f.initial.clone(),
                evals_used: used,
                freeze_sha256: f.sha256(),
                initial_beta: beta,
                surfaces,
            },
        )
        .map_err(Into::into)
    }
    pub fn resume(
        &self,
        o: &mut impl CenterOracle,
        p: CenterProgress,
    ) -> Result<CenterReport, Failure> {
        let f = &self.freeze;
        p.verify(f)?;
        self.validate(&f.initial)?;
        self.validate(&p.current_design)?;
        if p.step > f.budget.max_steps
            || p.evals_used > f.budget.max_evals
            || p.evals_used == 0
            || p.evals_used - 1 > p.step
            || !(0.0..=1.0).contains(&p.radius)
            || finite(p.initial_beta)? > p.worst_beta
            || active(&p.surfaces, p.current_design.len())?[0].beta != p.worst_beta
        {
            return Err(Freeze);
        }
        self.advance(o, p)
    }
    fn advance(
        &self,
        o: &mut impl CenterOracle,
        mut p: CenterProgress,
    ) -> Result<CenterReport, Failure> {
        let f = &self.freeze;
        let mut budget = Budget {
            steps_used: p.step,
            evals_used: p.evals_used,
            ..f.budget
        };
        while p.radius >= f.radius_min {
            if budget.steps_used >= budget.max_steps {
                return Err(LowBudget);
            }
            let d = &p.current_design;
            let (trial, mut predicted) = if p.surfaces.len() == 1 {
                cauchy_propose(&p.surfaces, d, &f.bounds, p.radius)?
            } else {
                minimax::surrogate(&p.surfaces, d, &f.bounds, p.radius)?
            };
            let (trial, changed) = snap(&trial, &f.grid_step, &f.bounds);
            budget.steps_used += 1;
            let mut expand = false;
            if trial != *d {
                if changed {
                    predicted = prediction(&ranked(&p.surfaces, d.len())?, d, &trial)?;
                }
                let (beta, surfaces) = self.sample(o, &trial, &mut budget.evals_used)?;
                let gain = finite(beta - p.worst_beta)?;
                let (accept, enlarge) = acceptance(gain, predicted);
                if accept {
                    p.current_design = trial;
                    p.worst_beta = beta;
                    p.surfaces = surfaces;
                    expand = enlarge;
                }
            }
            p.radius = next_radius(p.radius, expand);
            p.step = budget.steps_used;
            p.evals_used = budget.evals_used;
            o.checkpoint(&p).map_err(|_| Write)?;
        }
        Ok(CenterReport {
            schema_version: 1,
            design_axes: f.design_axes.clone(),
            initial: f.initial.clone(),
            r#final: p.current_design,
            grid_step: f.grid_step.clone(),
            initial_beta: p.initial_beta,
            final_beta: p.worst_beta,
            steps_used: p.step,
            evals_used: p.evals_used,
            radius_final: p.radius,
            freeze_sha256: p.freeze_sha256,
            exit: 0,
            improved: p.worst_beta > p.initial_beta,
            deck: None,
        })
    }
}
impl CenterSurface {
    fn json(&self) -> String {
        format!(
            r#"{{"spec_name":{},"surface_id":{},"beta":{:?},"gradient":{:?}}}"#,
            crate::quote_json(&self.spec_name),
            self.surface_id,
            self.beta,
            self.gradient
        )
    }
    fn parse(
        j: &mut crate::cosim_config::reader::Json<'_>,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        let mut s = CenterSurface::default();
        let mut count = 0;
        j.object(|k, j| {
            count += 1;
            match k {
                "spec_name" => s.spec_name = j.string()?,
                "surface_id" => s.surface_id = j.number()?.parse()?,
                "beta" => s.beta = j.finite()?,
                "gradient" => s.gradient = j.array(|j| j.finite())?,
                _ => return Err("unknown surface field".into()),
            }
            Ok(())
        })?;
        if count != 4 {
            return Err("missing surface field".into());
        }
        Ok(s)
    }
}
