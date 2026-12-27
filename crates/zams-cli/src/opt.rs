//! The reserved help and deckless invocation stay pinned until promotion.
//! A deck selects DC or the terminal values of its .tran. Minimize a SPICE
//! expression, e.g. "(v(out)-0.6)^2;i(vdd)>=-1m", or use "v(out)=0.6"
//! for squared error. The remaining clauses are signed response limits.
//! With --sigma N, give limits alone and append :stddev to each independently
//! varying NAME=LO:HI. With --method pvt, give one voltage limit or window
//! and supply the corners with .step/.temp and a vdd parameter.

use crate::expr::{scalar, Expr};
use crate::{cards, outcome, quoted, Exit, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::Path;
use zams_api::AmsError;
use zams_cli::pdk_install::{hex, sha256_bytes};
use zams_solve::adjoint::danskin_mpp::{LimitState, MppConfig};
use zams_solve::adjoint::{AdjointTape, TransientObjective, TransientParameter};
use zams_solve::linear::Backend;
use zams_solve::opt_engine::{DesignOptimizer, Objective, OptimizeTarget};
use zams_solve::pvt_opt::{PvtCorner, PvtOptions, PvtProblem, PvtSpec, PvtStop, PvtVariable};
use zams_solve::{
    Circuit, CircuitBuilder, DcMismatchDerivative, Result as Solve, SensOutput, Simulator,
    SpiceDeck, SpiceTemplate, GROUND,
};

const HELP: &str =
    "Usage: zams opt --objective EXPR --param NAME [--sigma N] [--method NAME] [--json]
Reserved Phase 2 stub for gradient-based optimization and 6-sigma targets.
The optimization engine is unavailable. Only -h and --help succeed.
Other invocations exit 2 (usage). --json reports ERROR with exit_code 2.";

pub fn run(args: &[String], mut out: impl Write) -> Result<()> {
    let mut params = Vec::new();
    let Some(flags) = crate::parse_flags_with_inputs(
        args.iter().cloned(),
        &[
            "--param",
            "--objective",
            "--sigma",
            "--method",
            "--budget",
            "--threads",
            "--json",
        ],
        |flag, value| {
            if flag == "--param" {
                params.push(value.to_owned());
                return true;
            }
            false
        },
        |_| Ok("deck"),
    )
    .map_err(|e| Exit::Usage.error(e))?
    else {
        writeln!(out, "{HELP}")?;
        return Ok(());
    };
    let Some(path) = flags.get("deck") else {
        if params.iter().any(|p| p.contains('=')) {
            return Err(Exit::Usage.error("missing SPICE deck for zams opt"));
        }
        return Err(Exit::Usage.error("zams opt engine wiring is in progress on this build"));
    };
    let method = flags.get("--method").map_or("dbo", String::as_str);
    if !matches!(method, "dbo" | "sqp" | "pvt") {
        return Err(Exit::Usage.error("--method requires dbo, sqp or pvt"));
    }
    let workers = crate::analysis::threads(&flags)?;
    let budget = flags
        .get("--budget")
        .map(|s| {
            crate::integer::<usize>(s)
                .ok()
                .filter(|n| *n > 0)
                .ok_or_else(|| Exit::Usage.error("--budget requires a positive integer"))
        })
        .transpose()?;
    let sigma = flags.get("--sigma").map(|s| scalar(s)).transpose()?;
    if sigma.is_some_and(|s| s <= 0. || method == "pvt") {
        return Err(Exit::Usage.error("--sigma requires a positive target with dbo or sqp"));
    }
    let objective = flags.get("--objective").ok_or("missing --objective EXPR")?;
    let spec = Spec::parse(objective, sigma.is_some() || method == "pvt")?;
    let (mut variables, draws) = variables(&params)?;
    if sigma.is_some() == draws.is_empty() {
        return Err(Exit::Usage.error("use --sigma N with at least one --param NAME=LO:HI:STDDEV"));
    }
    let path = Path::new(path);
    if !path.is_file() {
        return Err(Exit::Usage.error(format!("missing SPICE deck {}", path.display())));
    }
    outcome::phase(Exit::Input);
    let template = load_template(path)?;
    let base = template.point(0)?;
    if template.grid().point_count() > 1 && method != "pvt" {
        return Err(Exit::Usage.error("multiple deck points require --method pvt"));
    }
    if base.dc.is_some() || base.dc_list.is_some() || base.tran_uic {
        return Err("opt requires a single operating point or a .tran without UIC".into());
    }
    let mut initial = Vec::new();
    let mut axes = BTreeSet::new();
    for v in &mut variables {
        let name = &v.parameter;
        if template.grid().axes().iter().any(|(axis, _)| axis == name) {
            return Err(Exit::Usage.error(format!("cannot optimize swept parameter {name}")));
        }
        let x = *base
            .parameters
            .get(name)
            .ok_or_else(|| Exit::Usage.error(format!("unknown .param {name}")))?;
        let [lo, hi] = v.bounds;
        initial.push(x.clamp(lo, hi));
        v.primitives = bindings(&template, 0, &base, v, x)?;
        for (key, _) in &v.primitives {
            if !axes.insert(key.clone()) {
                return Err(Exit::Usage.error(format!("multiple parameters drive {key}")));
            }
        }
    }
    let problem = Problem {
        template,
        base,
        variables,
        spec,
    };
    outcome::phase(Exit::Exec);
    let result = if method == "pvt" {
        problem.pvt(&initial, workers, budget)?
    } else {
        let mut optimizer = DesignOptimizer::default();
        optimizer.global.workers = workers;
        let exploration = if method == "sqp" {
            0
        } else {
            budget.unwrap_or(usize::MAX) / 2
        };
        optimizer.global.initial_points = optimizer.global.initial_points.min(exploration);
        optimizer.global.ei_points = optimizer
            .global
            .ei_points
            .min(exploration - optimizer.global.initial_points);
        // Use fractions of the box so a micrometre and a kilohm have the
        // same stopping tolerance. Report the exact physical trial values.
        let unit: Vec<_> = initial
            .iter()
            .zip(&problem.variables)
            .map(|(x, v)| (x - v.bounds[0]) / (v.bounds[1] - v.bounds[0]))
            .collect();
        if let Some(target) = sigma {
            problem.yield_opt(&unit, optimizer, budget, &draws, target)?
        } else {
            problem.minimize(&unit, optimizer, budget)?
        }
    };
    outcome::phase(Exit::Output);
    result.write(&problem.variables, method, objective, out)
}

// Keep symbolic .param cards for repeated elaboration. The CLI reader
// resolves includes and continuations and consumes .save/.print directives.
fn load_template(path: &Path) -> Result<SpiceTemplate> {
    let (cards, _) = crate::deck::load_inputs(path, &BTreeMap::new(), false, None)?;
    if cards.rows.is_some() {
        return Err("opt does not support data-table sweeps".into());
    }
    let mut lines = cards.spice_lines()?.to_vec();
    for line in &mut lines {
        if cards::is_include(cards::split(&line.text).0) {
            return Err("opt does not support deferred includes".into());
        }
        crate::front::normalize_spice_units(line)?;
    }
    Ok(SpiceTemplate::from_lines(lines)?)
}

type Draws = Vec<(usize, f64)>;

fn variables(params: &[String]) -> Result<(Vec<PvtVariable>, Draws)> {
    let usage = || Exit::Usage.error("expected --param NAME=LO:HI with finite bounds LO < HI");
    if params.is_empty() {
        return Err(usage());
    }
    let mut seen = BTreeSet::new();
    let mut variables = Vec::new();
    let mut draws = Vec::new();
    for param in params {
        let (name, range) = param.split_once('=').ok_or_else(usage)?;
        let name = name.trim().to_ascii_lowercase();
        if name.is_empty() || !seen.insert(name.clone()) {
            return Err(Exit::Usage.error(format!("empty or repeated --param {name}")));
        }
        let mut values = range.split(':').map(|s| scalar(s.trim()));
        let lo = values.next().ok_or_else(usage)??;
        let hi = values.next().ok_or_else(usage)??;
        if lo >= hi || !(hi - lo).is_finite() {
            return Err(usage());
        }
        if let Some(s) = values.next() {
            let s = s?;
            if s <= 0. || values.next().is_some() {
                return Err(Exit::Usage.error("expected a positive standard deviation after LO:HI"));
            }
            draws.push((variables.len(), s));
        }
        variables.push(PvtVariable {
            parameter: name,
            bounds: [lo, hi],
            primitives: Vec::new(),
            cost: 0.,
        });
    }
    Ok((variables, draws))
}

struct Limit {
    label: String,
    probe: usize,
    bound: f64,
    sign: f64,
}

impl Limit {
    fn margin(&self, y: &[f64]) -> f64 {
        self.sign * (y[self.probe] - self.bound)
    }
}

#[derive(Default)]
struct Spec {
    probes: Vec<SensOutput>,
    cost: Option<Expr>,
    limits: Vec<Limit>,
}

impl Spec {
    fn bind(&mut self, text: &str) -> Result<Expr> {
        let mut expr = Expr::parse(text)?;
        if !expr.is_continuous_expr() || expr.uses_time() {
            return Err("expected a continuous objective of v(node[,ref]) or i(branch)".into());
        }
        expr.bind(&mut |e| {
            let probe = match e {
                Expr::Voltage(p, n) => SensOutput::Voltage(p.clone(), n.clone()),
                Expr::Current(b) => SensOutput::Current(b.clone()),
                _ => return Err("expected v(node[,ref]) or i(branch) in --objective".into()),
            };
            let i = self
                .probes
                .iter()
                .position(|p| p == &probe)
                .unwrap_or_else(|| {
                    self.probes.push(probe);
                    self.probes.len() - 1
                });
            Ok(Expr::Input(i))
        })?;
        Ok(expr)
    }

    fn parse(text: &str, limits_only: bool) -> Result<Self> {
        let mut spec = Self::default();
        let mut terms = text.split(';').map(str::trim);
        if !limits_only {
            let first = terms.next().unwrap();
            let cost = if let Some((probe, target)) = first.split_once('=') {
                spec.bind(&format!("(({probe})-({}))^2", scalar(target.trim())?))?
            } else {
                spec.bind(first)?
            };
            if spec.probes.is_empty() {
                return Err("--objective requires a circuit response".into());
            }
            spec.cost = Some(cost);
        }
        for term in terms {
            let (probe, value, sign) = term
                .split_once(">=")
                .map(|(p, v)| (p, v, 1.))
                .or_else(|| term.split_once("<=").map(|(p, v)| (p, v, -1.)))
                .ok_or("expected a limit such as v(out)>=0.5 or i(v1)<=1m")?;
            let Expr::Input(probe) = spec.bind(probe)? else {
                return Err("a limit requires a single probe".into());
            };
            if spec
                .limits
                .iter()
                .any(|l| l.probe == probe && l.sign == sign)
            {
                return Err(format!("repeated response limit {term}").into());
            }
            spec.limits.push(Limit {
                label: term.into(),
                probe,
                bound: scalar(value.trim())?,
                sign,
            });
        }
        Ok(spec)
    }

    fn responses(&self, y: &[f64]) -> BTreeMap<String, f64> {
        self.probes
            .iter()
            .zip(y)
            .map(|(probe, value)| {
                let name = match probe {
                    SensOutput::Voltage(p, n) if n == "0" => format!("v({p})"),
                    SensOutput::Voltage(p, n) => format!("v({p},{n})"),
                    SensOutput::Current(b) => format!("i({b})"),
                };
                (name, *value)
            })
            .collect()
    }
}

fn invalid(message: impl Into<String>) -> AmsError {
    AmsError::ProtocolViolation(message.into())
}

fn matches_scale(actual: f64, expected: f64) -> bool {
    expected.is_finite() && (actual - expected).abs() <= 64. * f64::EPSILON * expected.abs()
}

// Discover the same primitive = scale * parameter map that PvtVariable
// requires. Only elaborate cards here. No circuit perturbations or fitted
// derivatives. One shared parameter can drive several physical stamps.
fn changes(base: &SpiceDeck, edited: &SpiceDeck) -> Solve<BTreeMap<String, (f64, f64)>> {
    let unsupported = || invalid("design changes topology, model, analysis or unsupported stamp");
    if !base.same_non_element_state(edited) || base.elements().len() != edited.elements().len() {
        return Err(unsupported());
    }
    let mut changes = BTreeMap::new();
    for (a, b) in base.elements().iter().zip(edited.elements()) {
        if (a.kind, &a.name, &a.nodes, a.multiplier, a.ac, a.args.len())
            != (b.kind, &b.name, &b.nodes, b.multiplier, b.ac, b.args.len())
        {
            return Err(unsupported());
        }
        for (i, (x, y)) in a.args.iter().zip(&b.args).enumerate() {
            if x == y {
                continue;
            }
            let key = match a.kind {
                'r' | 'c' | 'l' if i == 0 => a.name.clone(),
                'v' | 'i'
                    if a.args.len() == 1 || (i == 1 && a.args[0] == "dc" && a.args.len() == 2) =>
                {
                    format!("{}.dc", a.name)
                }
                'm' if i > 0
                    && i.is_multiple_of(2)
                    && matches!(a.args[i - 1].as_str(), "w" | "l" | "m") =>
                {
                    format!("{}.{}", a.name, a.args[i - 1])
                }
                _ => return Err(unsupported()),
            };
            let x = zams_solve::expr::scalar(x).map_err(invalid)?;
            let y = zams_solve::expr::scalar(y).map_err(invalid)?;
            if x != y && changes.insert(key, (x, y)).is_some() {
                return Err(unsupported());
            }
        }
    }
    Ok(changes)
}

fn bindings(
    template: &SpiceTemplate,
    point: usize,
    base: &SpiceDeck,
    v: &PvtVariable,
    x: f64,
) -> Result<Vec<(String, f64)>> {
    let [lo, hi] = v.bounds;
    let tag = if x < lo.midpoint(hi) { hi } else { lo };
    let marked = template.point_with_parameters(point, &[(&v.parameter, tag)])?;
    let axes = changes(base, &marked)?;
    let bad = || {
        Exit::Usage.error(format!(
            "expected direct or scaled primitive bindings for {}",
            v.parameter
        ))
    };
    if axes.is_empty() {
        return Err(bad());
    }
    axes.into_iter()
        .map(|(key, (a, b))| {
            let scale = if tag.abs() > x.abs() { b / tag } else { a / x };
            if scale == 0. || !matches_scale(a, scale * x) || !matches_scale(b, scale * tag) {
                return Err(bad());
            }
            Ok((key, scale))
        })
        .collect()
}

struct Problem {
    template: SpiceTemplate,
    base: SpiceDeck,
    variables: Vec<PvtVariable>,
    spec: Spec,
}

fn terminal(probe: &SensOutput, circuit: &Circuit) -> Solve<TransientObjective> {
    if matches!(probe, SensOutput::Current(_)) {
        return Err(invalid(
            "terminal transient objectives require voltage probes",
        ));
    }
    let (p, n) = probe.resolve(circuit)?;
    Ok(if n == GROUND {
        TransientObjective::Terminal(p)
    } else {
        TransientObjective::Differential { p, n }
    })
}

impl Problem {
    fn physical(&self, unit: &[f64]) -> Vec<f64> {
        self.variables
            .iter()
            .zip(unit)
            .map(|(v, t)| {
                let [lo, hi] = v.bounds;
                if *t == 1. {
                    hi
                } else {
                    (lo + t * (hi - lo)).clamp(lo, hi)
                }
            })
            .collect()
    }

    fn scaled(&self, gradient: &[f64]) -> Vec<f64> {
        self.variables
            .iter()
            .zip(gradient)
            .map(|(v, g)| g * (v.bounds[1] - v.bounds[0]))
            .collect()
    }

    // Fold each row of primitive adjoints into one column per root parameter.
    fn pullback(
        &self,
        x: &[f64],
        mut derivatives: impl Iterator<Item = DcMismatchDerivative>,
    ) -> Solve<Vec<f64>> {
        self.variables
            .iter()
            .zip(x)
            .map(|(v, x)| {
                let mut g = 0.;
                for (key, scale) in &v.primitives {
                    let d = derivatives
                        .next()
                        .ok_or_else(|| invalid("missing adjoint column"))?;
                    if !matches_scale(d.nominal, scale * x) {
                        return Err(invalid(format!("inconsistent SPICE binding for {key}")));
                    }
                    g += scale * d.derivative;
                }
                if !g.is_finite() {
                    return Err(invalid("non-finite adjoint"));
                }
                Ok(g)
            })
            .collect()
    }

    fn measure(&self, x: &[f64]) -> Solve<(Vec<f64>, Vec<Vec<f64>>)> {
        let edits: Vec<_> = self
            .variables
            .iter()
            .zip(x)
            .map(|(v, x)| (v.parameter.as_str(), *x))
            .collect();
        let mut c = CircuitBuilder::new().build()?;
        c.apply_parameters_with(&self.template, 0, &edits, &Default::default(), |deck, _| {
            // Check joint edits too. A dependency invisible when varying
            // one axis at a time must never silently lose a derivative.
            let mut changed = changes(&self.base, deck)?;
            for v in &self.variables {
                for (key, _) in &v.primitives {
                    changed.remove(key);
                }
            }
            if !changed.is_empty() {
                return Err(invalid("unmapped joint SPICE dependence"));
            }
            Ok(())
        })?;
        c.set_osdi_workers(1);
        let probes = &self.spec.probes;
        let axes = self
            .variables
            .iter()
            .flat_map(|v| v.primitives.iter().map(|(key, _)| key));
        if let Some((_, stop)) = self.base.tran {
            let objectives = probes
                .iter()
                .map(|p| terminal(p, &c))
                .collect::<Solve<Vec<_>>>()?;
            let params: Vec<_> = axes.cloned().map(TransientParameter::Primitive).collect();
            let mut sim = Simulator::new(c, self.base.transient_config()?, vec![], true)?;
            let tape = AdjointTape::record(&mut sim, stop)?;
            return objectives
                .into_iter()
                .map(|obj| {
                    let (y, d) = tape.objective_gradient(obj, &params, 1)?;
                    Ok((y, self.pullback(x, d.into_iter())?))
                })
                .collect();
        }
        let pairs = probes
            .iter()
            .map(|p| p.resolve(&c))
            .collect::<Solve<Vec<_>>>()?;
        let table = c.dc_design(&pairs, &Backend::Auto)?;
        let index: BTreeMap<_, _> = table
            .parameters
            .iter()
            .enumerate()
            .map(|(i, (key, _))| (key, i))
            .collect();
        if index.len() != table.parameters.len() {
            return Err(invalid("ambiguous DC adjoint columns"));
        }
        let columns = axes
            .map(|k| {
                index
                    .get(k)
                    .copied()
                    .ok_or_else(|| invalid(format!("missing DC derivative for {k}")))
            })
            .collect::<Solve<Vec<_>>>()?;
        table
            .points
            .iter()
            .map(|point| {
                let d = columns.iter().map(|&i| DcMismatchDerivative {
                    nominal: table.parameters[i].1,
                    derivative: point.derivatives[i].re,
                });
                Ok((point.output.re, self.pullback(x, d)?))
            })
            .collect()
    }
}

struct Solution {
    x: Vec<f64>,
    initial_objective: f64,
    objective: f64,
    responses: BTreeMap<String, f64>,
    margins: BTreeMap<String, f64>,
    evaluations: usize,
    circuit_evaluations: usize,
    converged: bool,
}

impl Problem {
    // SQP handles the box. Reduce any response violations first. The
    // bounded monotone map puts every feasible objective ahead of every
    // infeasible one without choosing a penalty in volts or amperes.
    fn merit(
        &self,
        y: &[f64],
        dy: &[Vec<f64>],
        scale: &mut Option<f64>,
    ) -> Solve<(f64, Objective)> {
        let expr = self.spec.cost.as_ref().unwrap();
        let f = expr.value(y, 0.);
        if !f.is_finite() {
            return Err(invalid("non-finite objective"));
        }
        let mut violation = 0.;
        let mut gradient = vec![0.; self.variables.len()];
        for limit in &self.spec.limits {
            let margin = limit.margin(y);
            if margin < 0. {
                let unit = if limit.bound == 0. {
                    1.
                } else {
                    limit.bound.abs()
                };
                violation -= margin / unit;
                for (g, d) in gradient.iter_mut().zip(&dy[limit.probe]) {
                    *g -= limit.sign * d / unit;
                }
            }
        }
        if violation > 0. {
            return Ok((
                f,
                Objective {
                    value: std::f64::consts::FRAC_PI_2 + violation,
                    gradient: self.scaled(&gradient),
                },
            ));
        }
        for (i, g) in gradient.iter_mut().enumerate() {
            *g = expr.eval_path(y, 0., 0., &|j| dy[j][i]).1;
        }
        let mut gradient = self.scaled(&gradient);
        // Fix one scale at the first feasible design. Otherwise a squared
        // current error can pass the KKT tolerance before taking a step.
        let unit = *scale.get_or_insert_with(|| {
            let size = gradient.iter().fold(f.abs(), |a, g| a.max(g.abs()));
            if size == 0. {
                1.
            } else {
                size
            }
        });
        let mut value = f / unit;
        for g in &mut gradient {
            *g /= unit;
        }
        if !self.spec.limits.is_empty() {
            for g in &mut gradient {
                *g /= 1. + value * value;
            }
            value = value.atan();
        }
        Ok((f, Objective { value, gradient }))
    }

    fn minimize(
        &self,
        initial: &[f64],
        optimizer: DesignOptimizer,
        budget: Option<usize>,
    ) -> Result<Solution> {
        struct Observation {
            x: Vec<f64>,
            y: Vec<f64>,
            objective: f64,
            merit: f64,
        }
        let mut observations = Vec::new();
        let mut scale = None;
        let exhausted = invalid("opt design budget exhausted");
        let mut evaluate = |unit: &[f64]| {
            // Count actual calls, including Armijo backtracks. The engine's
            // iteration limit alone does not bound the number of DC solves.
            if budget == Some(observations.len()) {
                return Err(exhausted.clone());
            }
            let x = self.physical(unit);
            let (y, dy) = self.measure(&x)?;
            let (objective, score) = self.merit(&y, &dy, &mut scale)?;
            observations.push(Observation {
                x,
                y,
                objective,
                merit: score.value,
            });
            Ok(score)
        };
        let report = optimizer.optimize(
            initial,
            &vec![[0., 1.]; initial.len()],
            OptimizeTarget::Minimize(&mut evaluate),
        );
        // Honor the engine's KKT tie-break and reuse the exact observation.
        // Only a budget stop leaves us without the engine's report.
        let (best, converged) = match report {
            Ok(r) => {
                let x = self.physical(&r.best.design);
                (observations.iter().find(|o| o.x == x), r.converged)
            }
            Err(e) if e == exhausted => (
                observations
                    .iter()
                    .min_by(|a, b| a.merit.total_cmp(&b.merit)),
                false,
            ),
            Err(e) => return Err(e.into()),
        };
        let best = best.ok_or("no evaluated design")?;
        let margins = self
            .spec
            .limits
            .iter()
            .map(|l| (l.label.clone(), l.margin(&best.y)))
            .collect();
        Ok(Solution {
            x: best.x.clone(),
            objective: best.objective,
            initial_objective: observations[0].objective,
            responses: self.spec.responses(&best.y),
            margins,
            evaluations: observations.len(),
            circuit_evaluations: observations.len(),
            converged,
        })
    }

    fn yield_opt(
        &self,
        initial: &[f64],
        mut optimizer: DesignOptimizer,
        budget: Option<usize>,
        draws: &Draws,
        target: f64,
    ) -> Result<Solution> {
        let config = MppConfig {
            workers: optimizer.global.workers,
            ..Default::default()
        };
        let limit_state = |u: &[f64], unit: &[f64]| {
            let mut x = self.physical(unit);
            for (&z, &(i, s)) in u.iter().zip(draws) {
                x[i] += s * z;
            }
            let (y, dy) = self.measure(&x)?;
            let limit = self
                .spec
                .limits
                .iter()
                .min_by(|a, b| a.margin(&y).total_cmp(&b.margin(&y)))
                .unwrap();
            let g: Vec<_> = dy[limit.probe].iter().map(|d| limit.sign * d).collect();
            Ok(LimitState {
                g: limit.margin(&y),
                grad_p: self.scaled(&g),
                grad_u: draws.iter().map(|(i, s)| g[*i] * s).collect(),
            })
        };
        if let Some(n) = budget {
            // The MPP target has no design callback. Reserve the engine's
            // full 32-trial Armijo allowance for each local iteration.
            let remaining = n - 1 - optimizer.global.initial_points - optimizer.global.ei_points;
            optimizer.local.max_iterations = optimizer.local.max_iterations.min(remaining / 32);
        }
        let r = optimizer.optimize(
            initial,
            &vec![[0., 1.]; initial.len()],
            OptimizeTarget::SixSigmaBeta {
                dimension: draws.len(),
                config: &config,
                limit_state: &limit_state,
            },
        )?;
        if r.best.mpp.as_ref().is_some_and(|m| m.recommend_mfis) && outcome::active() {
            outcome::report().diagnostic(
                "MULTI_MPP",
                "warning",
                "Competing failure modes. Check yield with importance sampling.",
            );
        }
        Ok(Solution {
            x: self.physical(&r.best.design),
            initial_objective: r.trace[0].objective,
            objective: r.best.objective,
            responses: BTreeMap::from([("beta".into(), r.best.objective)]),
            margins: BTreeMap::from([(format!("beta>={target}"), r.best.objective - target)]),
            evaluations: r.evaluations,
            circuit_evaluations: r.circuit_evaluations,
            converged: r.converged,
        })
    }

    fn pvt(&self, initial: &[f64], workers: usize, budget: Option<usize>) -> Result<Solution> {
        let limits = self.spec.limits.as_slice();
        if self.spec.probes.len() != 1 || !matches!(self.spec.probes[0], SensOutput::Voltage(..)) {
            return Err(Exit::Usage.error("PVT requires limits on a single terminal voltage"));
        }
        let spec = match limits {
            [l] if l.sign > 0. => PvtSpec::AtLeast(l.bound),
            [l] => PvtSpec::AtMost(l.bound),
            [a, b] => {
                let (lower, upper) = if a.sign > 0. {
                    (a.bound, b.bound)
                } else {
                    (b.bound, a.bound)
                };
                if lower >= upper {
                    return Err(Exit::Usage.error("empty PVT voltage window"));
                }
                PvtSpec::Window { lower, upper }
            }
            _ => return Err(Exit::Usage.error("expected a PVT limit or window")),
        };
        let (_, stop) = self
            .base
            .tran
            .ok_or_else(|| Exit::Usage.error("PVT requires .tran"))?;
        let grid = self.template.grid();
        let mut corners = Vec::new();
        for i in 0..grid.point_count() {
            let mut point = grid.coordinates(i)?;
            let deck = self.template.point(i)?;
            // The bundle has a common time grid and one primitive map.
            // Check every corner, including initially inactive ones.
            if deck.tran != self.base.tran || deck.tran_uic {
                return Err(outcome::input("PVT requires a common .tran window"));
            }
            if i != 0 {
                for v in &self.variables {
                    let x = deck.parameters[&v.parameter];
                    let axes = bindings(&self.template, i, &deck, v, x)?;
                    if axes.len() != v.primitives.len()
                        || axes
                            .iter()
                            .zip(&v.primitives)
                            .any(|((k, a), (key, b))| k != key || !matches_scale(*a, *b))
                    {
                        return Err(outcome::input(format!(
                            "corner {i} changes the binding of {}",
                            v.parameter
                        )));
                    }
                }
            }
            let vdd = *deck
                .parameters
                .get("vdd")
                .ok_or_else(|| Exit::Usage.error("PVT requires .param vdd"))?;
            let temp_c = deck.options.get("temp").map_or(Ok(27.), |s| scalar(s))?;
            point.remove("temp");
            point.remove("vdd");
            corners.push(PvtCorner {
                name: format!("corner[{i}]"),
                temp_c,
                vdd,
                model_parameters: point.into_iter().collect(),
            });
        }
        let problem = PvtProblem {
            template: &self.template,
            variables: &self.variables,
            corners: &corners,
            config: self.base.transient_config()?,
            stop,
            spec,
            objective: &|c| terminal(&self.spec.probes[0], c),
        };
        let mut options = PvtOptions {
            workers,
            ..Default::default()
        };
        if let Some(n) = budget {
            let trials = (n - 1).isqrt().clamp(1, options.max_backtracks + 1);
            options.max_iterations = options.max_iterations.min((n - 1) / trials);
            options.max_backtracks = trials - 1;
        }
        let report = problem.optimize(initial, &options)?;
        if let PvtStop::Unresolved(e) = report.stop {
            return Err(e.into());
        }
        Ok(Solution {
            x: report.best.x,
            initial_objective: report.trace[0].design.objective,
            objective: report.best.objective,
            responses: BTreeMap::new(),
            margins: report
                .corner_names
                .into_iter()
                .zip(report.best.margins)
                .collect(),
            evaluations: report.solves.forward / corners.len(),
            circuit_evaluations: report.solves.forward,
            converged: report.stop == PvtStop::Stationary,
        })
    }
}

fn object<K: AsRef<str>, V: std::fmt::Display>(
    entries: impl IntoIterator<Item = (K, V)>,
) -> String {
    let fields = entries
        .into_iter()
        .map(|(k, v)| format!("{}:{v}", quoted(k.as_ref())))
        .collect::<Vec<_>>()
        .join(",");
    format!("{{{fields}}}")
}

impl Solution {
    fn write(
        mut self,
        variables: &[PvtVariable],
        method: &str,
        expression: &str,
        mut out: impl Write,
    ) -> Result<()> {
        let mut parameters = BTreeMap::new();
        for (v, &x) in variables.iter().zip(&self.x) {
            parameters.insert(v.parameter.clone(), x);
            self.margins
                .insert(v.parameter.clone(), (x - v.bounds[0]).min(v.bounds[1] - x));
        }
        if self
            .margins
            .values()
            .chain(self.responses.values())
            .any(|x| !x.is_finite())
        {
            return Err(Exit::Exec.error("non-finite optimization result"));
        }
        for (name, &margin) in &self.margins {
            let mut check = outcome::Check::new(
                name,
                "opt",
                if margin >= 0. { Exit::Ok } else { Exit::Fail },
            );
            check.margin = Some(margin);
            if let Some(v) = variables.iter().find(|v| v.parameter == *name) {
                check.value = Some(parameters[name]);
                check.min = Some(v.bounds[0]);
                check.max = Some(v.bounds[1]);
            } else {
                check.value = Some(margin);
                check.min = Some(0.);
            }
            outcome::check(check);
        }
        // Canonical compact summary, lexical keys at every level, excluding
        // the digest itself and any environment or worker metadata.
        let fields = BTreeMap::from([
            ("method".to_owned(), quoted(method)),
            ("expression".into(), quoted(expression)),
            ("parameters".into(), object(&parameters)),
            ("responses".into(), object(&self.responses)),
            ("constraint_margins".into(), object(&self.margins)),
            ("objective".into(), self.objective.to_string()),
            (
                "initial_objective".into(),
                self.initial_objective.to_string(),
            ),
            ("evaluations".into(), self.evaluations.to_string()),
            (
                "circuit_evaluations".into(),
                self.circuit_evaluations.to_string(),
            ),
            ("converged".into(), self.converged.to_string()),
        ]);
        let digest = hex(&sha256_bytes(object(&fields).as_bytes()));
        if outcome::json() {
            // Only independent candidate scores, MPP starts and corners
            // share the outer budget. Each circuit has one device worker.
            let mut report = outcome::report();
            report.threads = Some(1);
            report
                .provenance
                .insert("thread_scope".into(), quoted("circuit"));
            report.fields.extend(fields);
            report.fields.insert("sha256".into(), quoted(&digest));
        } else {
            writeln!(
                out,
                "opt {method}  objective={}  initial={}  converged={}",
                self.objective, self.initial_objective, self.converged
            )?;
            for (name, x) in parameters {
                writeln!(out, "param {name}={x}")?;
            }
            for (name, y) in self.responses {
                writeln!(out, "response {name}={y}")?;
            }
            for (name, m) in self.margins {
                writeln!(out, "margin {name} {m}")?;
            }
            writeln!(
                out,
                "evaluations={}  circuit_evaluations={}",
                self.evaluations, self.circuit_evaluations
            )?;
            writeln!(out, "sha256={digest}")?;
        }
        Ok(())
    }
}

#[test]
fn help_lists_optimization_flags() {
    let mut out = Vec::new();
    run(&["--help".into()], &mut out).unwrap();
    let help = String::from_utf8(out).unwrap();
    assert!(help.starts_with("Usage: zams opt "));
    for flag in ["--objective", "--param", "--sigma", "--method", "--json"] {
        assert!(help.contains(flag), "missing {flag}");
    }
}

#[test]
fn unavailable_engine_fails_closed() {
    let flags = ["--objective", "gain", "--param", "width", "--sigma", "6"].map(String::from);
    for args in [&[][..], &flags] {
        let mut out = Vec::new();
        let error = run(args, &mut out).unwrap_err();
        assert!(out.is_empty());
        assert_eq!(crate::outcome::classify(error.as_ref()), Exit::Usage);
        assert_eq!(
            error.to_string(),
            "zams opt engine wiring is in progress on this build"
        );
    }
}
