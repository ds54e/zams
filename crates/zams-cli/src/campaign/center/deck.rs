//! Deck objectives for deterministic minimax centering.
//!
//! Each metric is a final probe (AC magnitude) or a matching .meas name.
//! Both sides of a two-sided spec are independent surfaces, so the Jacobian
//! remains well defined where the limiting side or corner changes.
use super::{
    acceptance, finite, minimax, next_radius, CenterFreeze, CenterSurface, Failure, PlanError,
};
use crate::{
    campaign::PointFingerprint,
    cosim_config::reader::Json,
    pdk_install::{hex, sha256_bytes},
    quote_json, source_text,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};

type Input<T> = Result<T, Box<dyn std::error::Error>>;

/// One operating condition. Design variables and fixed overrides are disjoint.
/// Metrics are final probes or named measurements in caller order.
pub struct NetlistPoint<'a> {
    pub deck: &'a Path,
    pub analysis: &'a str,
    pub seed: u64,
    pub temp_c: Option<f64>,
    pub params: &'a BTreeMap<String, f64>,
    pub axes: &'a [String],
    pub design: &'a [f64],
    pub metrics: &'a [&'a str],
}

/// Absolute derivatives in physical units, before applying limits, scales
/// or optimizer coordinates. The value identifies the differentiated state.
pub struct MetricGradient {
    pub value: f64,
    pub gradient: Vec<f64>,
}

pub struct NetlistGradients {
    /// One complete row or an explicit reason for unavailability per metric.
    pub rows: Vec<Result<MetricGradient, String>>,
    pub forward_solves: u64,
    pub adjoint_solves: u64,
}

/// Batch readouts at one design and corner. Return None only on exhaustion
/// of the forward budget. Card elaborations consume no circuit solves.
pub trait NetlistGradientProvider: Sync {
    fn gradients(&self, point: NetlistPoint<'_>, max_forwards: u64) -> Option<NetlistGradients>;
}

pub struct DeckPlan<'a> {
    pub path: &'a Path,
    pub output: Option<&'a Path>,
    pub gradients: Option<&'a dyn NetlistGradientProvider>,
}

#[derive(Default)]
struct Corner {
    name: String,
    temp_c: Option<f64>,
    params: BTreeMap<String, f64>,
}

fn parameter(name: &str) -> Input<String> {
    let name = name.to_ascii_lowercase();
    if !name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
        || !name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
        || matches!(name.as_str(), "temp" | "temper")
    {
        return Err(format!("invalid center parameter {name:?}").into());
    }
    Ok(name)
}

fn corner(j: &mut Json) -> Input<Corner> {
    let mut c = Corner::default();
    let mut keys = BTreeSet::new();
    j.object(|key, j| {
        match key {
            "name" => c.name = j.string()?,
            "temp_c" => c.temp_c = Some(j.finite()?),
            "params" => j.object(|key, j| {
                if !keys.insert(parameter(key)?) {
                    return Err(format!("duplicate corner parameter {key}").into());
                }
                c.params.insert(key.to_owned(), j.finite()?);
                Ok(())
            })?,
            _ => return Err(format!("unknown center corner field {key}").into()),
        }
        Ok(())
    })?;
    if c.temp_c.is_some_and(|t| t <= -273.15) {
        return Err("corner temperature must be above absolute zero".into());
    }
    if c.name.trim().is_empty() || c.name.chars().any(char::is_control) {
        return Err("expected a printable corner name".into());
    }
    Ok(c)
}

struct Spec {
    metric: String,
    min: Option<f64>,
    max: Option<f64>,
    scale: f64,
}

fn spec(j: &mut Json) -> Input<Spec> {
    let mut s = Spec {
        metric: String::new(),
        min: None,
        max: None,
        scale: 1.,
    };
    j.object(|key, j| {
        match key {
            "metric" => s.metric = j.string()?.trim().to_ascii_lowercase(),
            "min" => s.min = Some(j.finite()?),
            "max" => s.max = Some(j.finite()?),
            "scale" => s.scale = j.finite()?,
            _ => return Err(format!("unknown center spec field {key}").into()),
        }
        Ok(())
    })?;
    if s.metric.is_empty()
        || s.metric.chars().any(char::is_control)
        || s.scale <= 0.
        || (s.min.is_none() && s.max.is_none())
    {
        return Err("expected a metric, min and/or max, and positive scale".into());
    }
    Ok(s)
}

struct Objectives {
    deck: PathBuf,
    spectre: bool,
    analysis: String,
    threads: usize,
    corners: Vec<Corner>,
    specs: Vec<Spec>,
}

impl Objectives {
    // Include units/scaling and metric order with the values. The physical
    // identity deliberately excludes paths and the worker budget.
    fn description(&self) -> String {
        let number = |x: Option<f64>| x.map_or_else(|| "null".into(), |v| v.to_string());
        let specs = self
            .specs
            .iter()
            .map(|s| {
                format!(
                    r#"{{"metric":{},"min":{},"max":{},"scale":{}}}"#,
                    quote_json(&s.metric),
                    number(s.min),
                    number(s.max),
                    s.scale
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let conditions = self
            .corners
            .iter()
            .map(|c| {
                let params = c
                    .params
                    .iter()
                    .map(|(k, v)| format!("{}:{v}", quote_json(k)))
                    .collect::<Vec<_>>()
                    .join(",");
                format!(
                    r#"{{"name":{},"temp_c":{},"params":{{{}}}}}"#,
                    quote_json(&c.name),
                    number(c.temp_c),
                    params
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        format!(
            r#"{{"analysis":{},"specs":[{specs}],"corners":[{conditions}]}}"#,
            quote_json(&self.analysis)
        )
    }

    fn parse(src: &str, base: &Path, f: &CenterFreeze) -> Input<Self> {
        let mut j = Json::new(src, "center objectives");
        let mut deck = String::new();
        let mut analysis = "op".to_owned();
        let mut threads = 1;
        let mut corners = vec![Corner {
            name: "nominal".into(),
            ..Default::default()
        }];
        let mut specs = vec![];
        j.object(|key, j| {
            match key {
                "deck" => deck = j.string()?,
                "analysis" => analysis = j.string()?,
                "corners" => corners = j.array(corner)?,
                "specs" => specs = j.array(spec)?,
                "threads" => threads = j.number()?.parse()?,
                _ => return Err(format!("unknown center objectives field {key}").into()),
            }
            Ok(())
        })?;
        if !j.rest().is_empty()
            || deck.trim().is_empty()
            || !matches!(analysis.as_str(), "op" | "dc" | "ac" | "tran")
        {
            return Err(
                "expected one center objectives object with deck and op, dc, ac or tran".into(),
            );
        }
        let deck = base.join(deck);
        if !deck.is_file() {
            return Err(format!("expected a regular center deck: {}", deck.display()).into());
        }
        if !(1..=256).contains(&threads)
            || !(1..=512).contains(&corners.len())
            || specs.is_empty()
            || specs.len() * corners.len() > 4096
            || f.design_axes.len() > 64
        {
            return Err("expected 1..256 threads, 1..512 corners, 1..4096 corner/spec pairs and at most 64 parameters".into());
        }
        let mut axes = BTreeSet::new();
        for (axis, &(lo, hi)) in f.design_axes.iter().zip(&f.bounds) {
            if !axes.insert(parameter(axis)?) || lo >= hi || !(hi - lo).is_finite() {
                return Err(
                    format!("duplicate center parameter or invalid span for {axis}").into(),
                );
            }
        }
        let mut names = BTreeSet::new();
        for c in &corners {
            if !names.insert(&c.name)
                || c.params
                    .keys()
                    .any(|key| axes.contains(&key.to_ascii_lowercase()))
            {
                return Err(format!("duplicate corner or design override in {:?}", c.name).into());
            }
        }
        Ok(Self {
            spectre: super::spectre::detect(&deck)?,
            deck,
            analysis,
            threads,
            corners,
            specs,
        })
    }
}

// A missing crossing in an unrelated .meas must not veto a point.
// Resolve each requested metric by name, in spec order, after the solve.
fn scalars(src: &str, specs: &[Spec]) -> Input<Vec<f64>> {
    let mut j = Json::new(src, "center scalar results");
    let mut metrics = BTreeMap::new();
    j.object(|key, j| {
        let value = if j.rest().starts_with("null") {
            j.skip_value(1)?;
            None
        } else {
            Some(j.finite()?)
        };
        if metrics.insert(key.to_ascii_lowercase(), value).is_some() {
            return Err(format!("ambiguous center metric {key}").into());
        }
        Ok(())
    })?;
    if !j.rest().is_empty() {
        return Err("unexpected center scalar results".into());
    }
    specs
        .iter()
        .map(|s| {
            metrics
                .get(&s.metric)
                .copied()
                .flatten()
                .ok_or_else(|| format!("unresolved center metric {:?}", s.metric).into())
        })
        .collect()
}

struct Runner<'a> {
    zams: &'a Path,
    f: &'a CenterFreeze,
    plan: &'a Objectives,
    probes: String,
    used: u64,
    provider: Option<&'a dyn NetlistGradientProvider>,
    provenance: GradientProvenance,
}

impl Runner<'_> {
    fn solve(&self, c: &Corner, x: &[f64]) -> Result<Vec<f64>, PlanError> {
        let error = |failure, message: &str| PlanError {
            failure,
            detail: format!(
                "{} (corner {}): {}",
                self.plan.deck.display(),
                c.name,
                message.trim()
            ),
        };
        let mut cmd = crate::env_compat::child_command(self.zams);
        let params = self.f.design_axes.iter().zip(x).chain(&c.params);
        let overlay = self
            .plan
            .spectre
            .then(|| super::spectre::Overlay::new(&self.plan.deck, params.clone(), c.temp_c))
            .transpose()
            .map_err(|e| error(Failure::DeckInput, &e.to_string()))?;
        let deck = overlay.as_ref().map_or(&self.plan.deck, |file| &file.0);
        cmd.args(["study", "center", "--measure-point", "--netlist"])
            .arg(deck)
            .args([
                "--analysis",
                &self.plan.analysis,
                "--param-seed",
                &self.f.seed.to_string(),
            ]);
        if !self.probes.is_empty() {
            cmd.args(["--probe", &self.probes]);
        }
        if overlay.is_none() {
            if let Some(t) = c.temp_c {
                cmd.arg("--temp").arg(t.to_string());
            }
            for (k, v) in params {
                cmd.arg("--set").arg(format!("{k}={v}"));
            }
        } else if x == self.f.initial
            && (c.name == self.plan.corners[0].name || !c.params.is_empty())
        {
            // Spectre overlays declare new names. Check each corner's
            // overrides against the original deck at the initial point.
            let names: Vec<_> = params.map(|(name, _)| name.as_str()).collect();
            cmd.arg("--original")
                .arg(&self.plan.deck)
                .arg("--axes")
                .arg(names.join(","));
        }
        let output = cmd
            .output()
            .map_err(|e| error(Failure::DeckSolve, &e.to_string()))?;
        if !output.status.success() {
            let failure = match output.status.code() {
                Some(1) => Failure::DeckAssertion,
                Some(2 | 3) => Failure::DeckInput,
                Some(5) => Failure::DeckUnresolved,
                _ => Failure::DeckSolve,
            };
            let message = String::from_utf8_lossy(&output.stderr);
            return Err(error(
                failure,
                message.strip_prefix("zams: ").unwrap_or(&message),
            ));
        }
        scalars(
            std::str::from_utf8(&output.stdout).map_err(|_| Failure::DeckUnresolved)?,
            &self.plan.specs,
        )
        .map_err(|e| error(Failure::DeckUnresolved, &e.to_string()))
    }

    fn sample(&mut self, x: &[f64]) -> Result<Point, PlanError> {
        self.sample_corners(x, &self.plan.corners.iter().collect::<Vec<_>>())
    }

    fn sample_corners(&mut self, x: &[f64], corners: &[&Corner]) -> Result<Point, PlanError> {
        let p = self.plan;
        // Reserve a complete set of corners before starting any solve.
        let cost = corners.len() as u64;
        if cost > self.f.budget.max_evals - self.used {
            return Err(Failure::LowBudget.into());
        }
        self.used += cost;
        let mut values = Vec::with_capacity(corners.len());
        for batch in corners.chunks(p.threads) {
            if let [c] = batch {
                values.push(self.solve(c, x)?);
                continue;
            }
            // Join in manifest order, including selection of the first error.
            std::thread::scope(|scope| {
                let jobs = batch
                    .iter()
                    .map(|c| {
                        std::thread::Builder::new()
                            .spawn_scoped(scope, || self.solve(c, x))
                            .map_err(|_| Failure::DeckSolve)
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                for job in jobs {
                    values.push(job.join().map_err(|_| Failure::DeckSolve)??);
                }
                Ok::<_, PlanError>(())
            })?;
        }
        Point::new(p, x, values).map_err(Into::into)
    }
}

struct Point {
    design: Vec<f64>,
    values: Vec<Vec<f64>>,
    margins: Vec<f64>,
    worst: f64,
}

// Both the Jacobian and the trace require a nonempty, rectangular set of margins.
fn margin_width(rows: usize, corners: usize) -> Result<usize, Failure> {
    if corners == 0 {
        return Err(Failure::SolverFailures);
    }
    let width = rows / corners;
    if width == 0 || width * corners != rows {
        return Err(Failure::SolverFailures);
    }
    Ok(width)
}

impl Point {
    fn new(p: &Objectives, x: &[f64], values: Vec<Vec<f64>>) -> Result<Self, Failure> {
        let mut margins = vec![];
        for corner in &values {
            for (&v, s) in corner.iter().zip(&p.specs) {
                if let Some(lo) = s.min {
                    margins.push(finite((v - lo) / s.scale)?);
                }
                if let Some(hi) = s.max {
                    margins.push(finite((hi - v) / s.scale)?);
                }
            }
        }
        let worst = margins.iter().copied().fold(f64::INFINITY, f64::min);
        Ok(Self {
            design: x.to_vec(),
            values,
            margins,
            worst: finite(worst)?,
        })
    }
}

impl Runner<'_> {
    fn adjoint_rows(
        &mut self,
        provider: &dyn NetlistGradientProvider,
        at: &Point,
        rows: &mut [CenterSurface],
    ) -> Result<Vec<bool>, Failure> {
        let p = self.plan;
        let metrics: Vec<_> = p.specs.iter().map(|s| s.metric.as_str()).collect();
        let mut fallback = Vec::with_capacity(rows.len());
        let mut methods = Vec::with_capacity(rows.len());
        for (corner, values) in p.corners.iter().zip(&at.values) {
            let remaining = self.f.budget.max_evals - self.used;
            let result = if p.spectre {
                NetlistGradients {
                    rows: metrics
                        .iter()
                        .map(|_| Err("Spectre parameter overlay".into()))
                        .collect(),
                    forward_solves: 0,
                    adjoint_solves: 0,
                }
            } else {
                provider
                    .gradients(
                        NetlistPoint {
                            deck: &p.deck,
                            analysis: &p.analysis,
                            seed: self.f.seed,
                            temp_c: corner.temp_c,
                            params: &corner.params,
                            axes: &self.f.design_axes,
                            design: &at.design,
                            metrics: &metrics,
                        },
                        remaining,
                    )
                    .ok_or(Failure::LowBudget)?
            };
            if result.rows.len() != metrics.len() || result.forward_solves > remaining {
                return Err(Failure::SolverFailures);
            }
            self.used += result.forward_solves;
            self.provenance.adjoint_solves += result.adjoint_solves;
            for ((s, &value), metric) in p.specs.iter().zip(values).zip(result.rows) {
                // A sweep can reach a different branch than a cold bias solve.
                // Only differentiate the value the scalar runner verified.
                let normalized = metric.and_then(|m| {
                    if !m.value.is_finite() || (m.value - value).abs() > 1e-10 + 1e-8 * value.abs()
                    {
                        return Err("adjoint and measured values disagree".into());
                    }
                    if m.gradient.len() != self.f.bounds.len() {
                        return Err("incomplete parameter gradient".into());
                    }
                    // x = lo + u * span. Match the FD denominator (r-l)/span.
                    m.gradient
                        .iter()
                        .zip(&self.f.bounds)
                        .map(|(&g, &(lo, hi))| {
                            finite(g * (hi - lo) / s.scale)
                                .map_err(|_| "nonfinite normalized gradient".to_owned())
                        })
                        .collect::<Result<Vec<_>, _>>()
                });
                for (side, sign) in s
                    .min
                    .map(|_| ("min", 1.))
                    .into_iter()
                    .chain(s.max.map(|_| ("max", -1.)))
                {
                    let row = &mut rows[fallback.len()];
                    row.spec_name.clone_from(&s.metric);
                    let method = match &normalized {
                        Ok(g) => {
                            for (v, &d) in row.gradient.iter_mut().zip(g) {
                                *v = sign * d;
                            }
                            r#""method":"adjoint""#.to_owned()
                        }
                        Err(why) => {
                            format!(r#""method":"fd_fallback","reason":{}"#, quote_json(why))
                        }
                    };
                    fallback.push(normalized.is_err());
                    methods.push(format!(
                        r#"{{"surface_id":{},"corner":{},"metric":{},"side":"{side}",{method}}}"#,
                        row.surface_id,
                        quote_json(&corner.name),
                        quote_json(&s.metric)
                    ));
                }
            }
        }
        self.provenance.record(at, methods);
        Ok(fallback)
    }

    fn jacobian(&mut self, at: &Point) -> Result<Vec<CenterSurface>, PlanError> {
        let n = at.design.len();
        let mut rows: Vec<_> = at
            .margins
            .iter()
            .enumerate()
            .map(|(i, &beta)| CenterSurface {
                surface_id: i as u64,
                beta,
                gradient: vec![0.; n],
                ..Default::default()
            })
            .collect();
        let width = margin_width(rows.len(), self.plan.corners.len())?;
        let fallback = match self.provider {
            Some(provider) => self.adjoint_rows(provider, at, &mut rows)?,
            None => vec![true; rows.len()],
        };
        // All FD rows at a corner share each physical perturbation. Skip
        // corners whose rows were fully supplied by the provider.
        let mut corners = vec![];
        let mut missing = vec![];
        for (k, mask) in fallback.chunks_exact(width).enumerate() {
            let offset = corners.len() * width;
            if mask.contains(&true) {
                corners.push(&self.plan.corners[k]);
                for (j, &fd) in mask.iter().enumerate() {
                    if fd {
                        missing.push((k * width + j, offset + j));
                    }
                }
            }
        }
        if !missing.is_empty() {
            let before = self.used;
            self.differences(at, &mut rows, &corners, &missing)?;
            self.provenance.fd_solves += self.used - before;
        }
        if self.provider.is_some() {
            self.provenance.surfaces.clone_from(&rows);
        }
        Ok(rows)
    }

    fn differences(
        &mut self,
        at: &Point,
        rows: &mut [CenterSurface],
        corners: &[&Corner],
        missing: &[(usize, usize)],
    ) -> Result<(), PlanError> {
        for (i, &x) in at.design.iter().enumerate() {
            let (lo, hi) = self.f.bounds[i];
            let span = hi - lo;
            let h = (1e-4 * span).max(8. * f64::EPSILON * x.abs()).min(span);
            // Use a full one-sided step near either rail. In particular,
            // never divide by a vanishing clipped interval at the rail.
            let (l, r) = if x - lo < h && x - lo <= hi - x {
                (x, (x + h).min(hi))
            } else if hi - x < h {
                ((x - h).max(lo), x)
            } else {
                ((x - h).max(lo), (x + h).min(hi))
            };
            let mut probe = |v| {
                let mut trial = at.design.clone();
                trial[i] = v;
                self.sample_corners(&trial, corners)
            };
            let left = (l != x).then(|| probe(l)).transpose()?;
            let right = (r != x).then(|| probe(r)).transpose()?;
            let dx = (r - l) / span;
            if dx <= 0. {
                return Err(Failure::NoGradient.into());
            }
            for &(row, sample) in missing {
                let margin =
                    |p: &Option<Point>| p.as_ref().map_or(at.margins[row], |p| p.margins[sample]);
                rows[row].gradient[i] = finite((margin(&right) - margin(&left)) / dx)?;
            }
        }
        Ok(())
    }

    fn optimize(&mut self) -> Result<super::CenterReport, PlanError> {
        let f = self.f;
        let mut point = self.sample(&f.initial)?;
        let initial_beta = point.worst;
        let mut radius = f.radius;
        let mut steps = 0;
        let mut trace = vec![point.record(self.plan, steps, radius, 0., 0., true)?];
        let mut model = vec![];
        let mut protect_margins = false;
        let reason = loop {
            if radius < f.radius_min {
                break "RADIUS_MIN";
            }
            if steps >= f.budget.max_steps {
                return Err(Failure::LowBudget.into());
            }
            if model.is_empty() {
                model = self.jacobian(&point)?;
                if steps == 0
                    && point.worst > 0.
                    && model.iter().flat_map(|s| &s.gradient).all(|&g| g == 0.)
                {
                    return Err(Failure::NoGradient.into());
                }
            }
            let (trial, predicted) =
                minimax::propose(&model, &point.design, &f.bounds, radius, protect_margins)?;
            // At a kink two active planes can alternate by a few ulps.
            // Shrinking a much larger trust box cannot resolve that tie.
            let stationary = trial
                .iter()
                .zip(&point.design)
                .zip(&f.bounds)
                .all(|((&y, &x), &(lo, hi))| (y - x).abs() <= 16. * f64::EPSILON * (hi - lo));
            if predicted <= 0. || stationary {
                break "STATIONARY";
            }
            let checked = self.sample(&trial)?;
            steps += 1;
            let gain = finite(checked.worst - point.worst)?;
            let (sufficient, expand) = acceptance(gain, predicted);
            // Do not trade one violation for a new or larger violation,
            // even if the global worst margin improves.
            let preserves = point
                .margins
                .iter()
                .zip(&checked.margins)
                .all(|(&old, &new)| new >= old.min(0.));
            let accept = sufficient && preserves;
            trace.push(checked.record(self.plan, steps, radius, predicted, gain, accept)?);
            if accept {
                finite(checked.worst - initial_beta)?;
                point = checked;
                model.clear();
                protect_margins = false;
            } else if !preserves {
                // Shrinking the box alone can keep proposing the same
                // infeasible direction until the radius is exhausted.
                protect_margins = true;
            }
            radius = next_radius(radius, accept && expand);
        };
        if point.worst < 0. {
            return Err(Failure::DeckInfeasible.into());
        }
        Ok(super::CenterReport {
            schema_version: 1,
            design_axes: f.design_axes.clone(),
            initial: f.initial.clone(),
            r#final: point.design,
            grid_step: f.grid_step.clone(),
            initial_beta,
            final_beta: point.worst,
            steps_used: steps,
            evals_used: self.used,
            radius_final: radius,
            freeze_sha256: f.sha256(),
            // Equal lower and upper limits can pin a useful linearization.
            // Retain its measured trace, but zero margin fails certification.
            exit: u8::from(point.worst == 0.),
            improved: point.worst > initial_beta,
            deck: Some(DeckTrace {
                reason,
                objectives: self.plan.description(),
                trace,
                provenance: self.provider.map(|_| std::mem::take(&mut self.provenance)),
            }),
        })
    }
}

impl Point {
    fn record(
        &self,
        p: &Objectives,
        iteration: u64,
        radius: f64,
        predicted: f64,
        gain: f64,
        accepted: bool,
    ) -> Result<String, Failure> {
        let width = margin_width(self.margins.len(), p.corners.len())?;
        let corners = p.corners.iter().zip(&self.values).zip(self.margins.chunks_exact(width))
            .map(|((corner, values), margins)| {
                let worst = margins.iter().copied().fold(f64::INFINITY, f64::min);
                format!(r#"{{"name":{},"values":{values:?},"margins":{margins:?},"worst_margin":{worst:?}}}"#, quote_json(&corner.name))
            }).collect::<Vec<_>>().join(",");
        Ok(format!(
            concat!(
                r#"{{"iteration":{},"radius":{:?},"parameters":{:?},"corners":[{}],"#,
                r#""worst_margin":{:?},"predicted_gain":{:?},"verified_gain":{:?},"accepted":{}}}"#
            ),
            iteration, radius, self.design, corners, self.worst, predicted, gain, accepted
        ))
    }
}

#[derive(Debug, Default)]
struct GradientProvenance {
    adjoint_solves: u64,
    fd_solves: u64,
    parameters: Vec<f64>,
    surfaces: Vec<CenterSurface>,
    margins: Vec<String>,
    previous: Vec<String>,
}

impl GradientProvenance {
    fn record(&mut self, at: &Point, methods: Vec<String>) {
        // Retain transitions, e.g. a magnitude kink on an earlier iteration.
        if !self.margins.is_empty() && self.margins != methods {
            self.previous.push(format!(
                r#"{{"parameters":{:?},"margins":[{}]}}"#,
                self.parameters,
                self.margins.join(",")
            ));
        }
        self.parameters.clone_from(&at.design);
        self.margins = methods;
    }
}

#[derive(Debug)]
pub struct DeckTrace {
    reason: &'static str,
    objectives: String,
    trace: Vec<String>,
    provenance: Option<GradientProvenance>,
}

impl DeckTrace {
    pub(super) fn gradients(&self, forward_solves: u64) -> String {
        let Some(p) = &self.provenance else {
            return String::new();
        };
        let surfaces = p
            .surfaces
            .iter()
            .map(CenterSurface::json)
            .collect::<Vec<_>>()
            .join(",");
        format!(
            concat!(
                r#","surfaces":[{}],"gradient_provenance":{{"forward_solves":{},"#,
                r#""adjoint_solves":{},"fd_solves":{},"parameters":{:?},"margins":[{}],"previous":[{}]}}"#
            ),
            surfaces,
            forward_solves,
            p.adjoint_solves,
            p.fd_solves,
            p.parameters,
            p.margins.join(","),
            p.previous.join(",")
        )
    }

    pub(super) fn fields(&self, report: &super::CenterReport) -> String {
        format!(
            concat!(
                r#","mode":"deck","objectives":{},"initial_worst_margin":{:?},"final_worst_margin":{:?},"#,
                r#""improvement":{:?},"convergence_reason":"{}","trace":[{}]"#
            ),
            self.objectives,
            report.initial_beta,
            report.final_beta,
            report.final_beta - report.initial_beta,
            self.reason,
            self.trace.join(",")
        )
    }
}

impl super::TrustRegionStepper {
    /// Optimize continuous SPICE or Spectre parameters with the Zams executable at
    /// `zams`. In a zams.center/1 CLI plan use one reference surface
    /// `{"spec_name":"deck:targets.json","surface_id":0,"beta":0,"gradient":[0]}`
    /// with one zero per axis. The reference supplies no surrogate data.
    /// Design axes are parameter names, bounds and initial values are in
    /// native units, grid steps are zero and radii are fractions of span.
    ///
    /// The referenced file is relative to the plan and contains e.g.
    /// `{"deck":"amp.sp","analysis":"ac","threads":4,`
    /// `"corners":[{"name":"hot","temp_c":125,"params":{"vdd":0.95}}],`
    /// `"specs":[{"metric":"gain","min":10,"scale":2}]}`.
    /// The deck path is relative to this file. Omit corners for nominal.
    /// Each trace row lists values in spec order and scaled margins in
    /// min-then-max order, omitting absent limits. The legacy beta fields
    /// hold minimum signed margins. These do not estimate statistical yield.
    pub fn run_deck(&self, zams: &Path, objectives: &Path) -> Result<super::CenterReport, Failure> {
        self.run_file(zams, objectives, None, None)
            .map_err(|e| e.failure)
    }

    /// Like [`Self::run_deck`], with physical derivatives supplied by `provider`.
    /// The executable still measures each corner and supplies finite differences
    /// for unavailable or inconsistent gradients.
    pub fn run_deck_with_provider(
        &self,
        zams: &Path,
        objectives: &Path,
        provider: &dyn NetlistGradientProvider,
    ) -> Result<super::CenterReport, Failure> {
        self.run_file(zams, objectives, None, Some(provider))
            .map_err(|e| e.failure)
    }

    fn run_file(
        &self,
        zams: &Path,
        path: &Path,
        output: Option<&Path>,
        provider: Option<&dyn NetlistGradientProvider>,
    ) -> Result<super::CenterReport, PlanError> {
        let f = &self.freeze;
        self.validate(&f.initial)?;
        if f.grid_step.iter().any(|&s| s != 0.) {
            return Err(Failure::InvalidAxis.into());
        }
        let load = || -> Input<(Objectives, PointFingerprint)> {
            let src = source_text::read_input_text(path, source_text::MAX_CONFIG_BYTES)?;
            let plan = Objectives::parse(&src, path.parent().ok_or("invalid objectives path")?, f)?;
            if let Some(out) = output {
                let dest = crate::publish::regular_output_path(out)?;
                for input in [path, &plan.deck] {
                    if dest == source_text::canonicalize_input(input)? {
                        return Err(format!("--out would overwrite {}", input.display()).into());
                    }
                }
            }
            let inputs = PointFingerprint::compute(
                &[plan.deck.clone(), path.to_owned()],
                &[],
                "",
                0.,
                &BTreeMap::new(),
            )?;
            if inputs.input_hashes()[1].1 != hex(&sha256_bytes(src.as_bytes())) {
                return Err("center objectives changed during load".into());
            }
            Ok((plan, inputs))
        };
        let (plan, inputs) = load().map_err(|e| PlanError {
            failure: Failure::DeckInput,
            detail: format!("{}: {e}", path.display()),
        })?;
        // Check optional file pins and recheck both inputs before publishing.
        // Freeze the effective objectives so scheduling alone never changes JSON.
        for (pin, (_, actual)) in [&f.deck_sha256, &f.spec_sha256]
            .into_iter()
            .zip(inputs.input_hashes())
        {
            if !pin.is_empty() && !pin.eq_ignore_ascii_case(actual) {
                return Err(Failure::Freeze.into());
            }
        }
        let mut frozen = f.clone();
        frozen.deck_sha256.clone_from(&inputs.input_hashes()[0].1);
        frozen.spec_sha256 = hex(&sha256_bytes(plan.description().as_bytes()));
        let probes = plan
            .specs
            .iter()
            .map(|s| s.metric.as_str())
            .filter(|s| s.starts_with("v(") || s.starts_with("i("))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>()
            .join(",");
        let mut runner = Runner {
            zams,
            f: &frozen,
            plan: &plan,
            probes,
            used: 0,
            provider,
            provenance: GradientProvenance::default(),
        };
        let report = runner.optimize().map_err(|mut e| {
            e.failure = match e.failure {
                Failure::NonFinite => Failure::DeckUnresolved,
                Failure::SolverFailures => Failure::DeckSolve,
                other => other,
            };
            e
        })?;
        inputs
            .verify_inputs_unchanged()
            .map_err(|_| Failure::Freeze)?;
        Ok(report)
    }
}

pub(super) fn referenced(
    stepper: &super::TrustRegionStepper,
    surfaces: &[CenterSurface],
    plan: &DeckPlan<'_>,
) -> Option<Result<super::CenterReport, PlanError>> {
    // Only the complete, zero-valued reference shape opts in. A legacy
    // linearized surface may have an arbitrary label, even a deck: prefix.
    let [s] = surfaces else { return None };
    let reference = s.spec_name.strip_prefix("deck:")?;
    if s.surface_id != 0 || s.beta != 0. || s.gradient.iter().any(|&x| x != 0.) {
        return None;
    }
    if reference.is_empty() {
        return Some(Err(Failure::DeckInput.into()));
    }
    let path = plan.path.parent()?.join(reference);
    Some(
        std::env::current_exe()
            .map_err(|_| PlanError::from(Failure::DeckSolve))
            .and_then(|exe| stepper.run_file(&exe, &path, plan.output, plan.gradients)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn margin_width_rejects_empty_or_incomplete_corners() {
        for (rows, corners) in [(1, 0), (0, 1), (1, 2), (3, 2)] {
            assert_eq!(margin_width(rows, corners), Err(Failure::SolverFailures));
        }
        assert_eq!(margin_width(6, 2), Ok(3));
    }
}
