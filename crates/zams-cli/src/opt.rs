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

const HELP: &str = "Usage: zams opt DECK --objective EXPR --param NAME=LO:HI[:STDDEV] [OPTIONS]
Optimize one or more .param values using DC or terminal transient adjoints.
  --param NAME=LO:HI    Repeat for each bounded parameter. Use SPICE units.
  --objective EXPR      Minimize an expression or squared target error, e.g.
                        'v(out)=0.6;i(vdd)>=-1m'. Transients use voltages only.
  --method dbo|sqp|pvt  Explore then refine (default dbo), run local SQP,
                        or maximize a .tran voltage margin over .step/.temp
                        corners with .param vdd. For pvt use voltage limits only.
  --sigma N             Maximize reliability index beta and check beta >= N.
                        Give limits only and append :STDDEV to varying parameters.
  --budget N            At most N design evaluations, including backtracks.
  --threads auto|N      Workers for independent tasks (1 through 256, default 20).
  --json                Report parameters, responses, margins and convergence.";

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
    let path = flags
        .get("deck")
        .ok_or_else(|| Exit::Usage.error("missing SPICE deck for zams opt"))?;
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
        .transpose()?
        .unwrap_or(usize::MAX);
    let sigma = flags
        .get("--sigma")
        .map(|s| scalar(s))
        .transpose()
        .map_err(crate::usage_error)?;
    if sigma.is_some_and(|s| !s.is_finite() || s <= 0. || method == "pvt") {
        return Err(Exit::Usage.error("--sigma requires a positive target with dbo or sqp"));
    }
    let objective = flags
        .get("--objective")
        .ok_or_else(|| Exit::Usage.error("missing --objective EXPR"))?;
    let spec =
        Spec::parse(objective, sigma.is_some() || method == "pvt").map_err(crate::usage_error)?;
    let (mut variables, draws) = variables(&params).map_err(crate::usage_error)?;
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
        if method == "pvt" && matches!(name.as_str(), "vdd" | "temp") {
            return Err(Exit::Usage.error(format!("cannot optimize PVT corner parameter {name}")));
        }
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
        let exploration = if method == "sqp" { 0 } else { budget / 2 };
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
        if !lo.is_finite() || !hi.is_finite() || lo >= hi || !(hi - lo).is_finite() {
            return Err(usage());
        }
        if let Some(s) = values.next() {
            let s = s?;
            if !s.is_finite() || s <= 0. || values.next().is_some() {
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
            // Limits are signed, including zero and negative branch currents.
            let bound = scalar(value.trim())?;
            for other in spec.limits.iter().filter(|l| l.probe == probe) {
                if other.sign == sign {
                    return Err(format!("repeated response limit {term}").into());
                }
                if sign * (bound - other.bound) > 0. {
                    return Err(format!("inconsistent response limits for {term}").into());
                }
            }
            spec.limits.push(Limit {
                label: term.into(),
                probe,
                bound,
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
        if table.points.len() != probes.len() {
            return Err(invalid("unexpected DC adjoint response count"));
        }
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
                if point.derivatives.len() != table.parameters.len() {
                    return Err(invalid("unexpected DC adjoint column count"));
                }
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
    // Scale the objective once in unit-box coordinates. A continuous
    // penalty lets SQP approach a binding response from either side.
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

        // Project responses onto their limits for scoring only. Otherwise
        // a steep objective can reward movement farther outside a limit.
        // Round the L1 hinge just inside the feasible side, using the same
        // correction and derivative for the projection and the penalty.
        const WIDTH: f64 = 1e-8;
        const WEIGHT: f64 = 4.;
        let mut projected = y.to_vec();
        let mut slopes = vec![1.; y.len()];
        let mut violation = 0.;
        let mut normal = vec![0.; self.variables.len()];
        for limit in &self.spec.limits {
            let unit = if limit.bound == 0. {
                1.
            } else {
                limit.bound.abs()
            };
            let margin = limit.margin(y) / unit;
            if margin >= WIDTH {
                continue;
            }
            let slope = (1. - margin / WIDTH).min(1.);
            let correction = (-margin).max(0.) + 0.5 * WIDTH * slope * slope;
            projected[limit.probe] += limit.sign * unit * correction;
            slopes[limit.probe] -= slope;
            violation += correction;
            for (g, d) in normal.iter_mut().zip(&dy[limit.probe]) {
                *g -= slope * limit.sign * d / unit;
            }
        }

        let cost = if violation > 0. {
            expr.value(&projected, 0.)
        } else {
            f
        };
        // Fix the scale before clipping derivatives. Even an infeasible
        // start needs a representative objective slope in unit-box coordinates.
        let unit = *scale.get_or_insert_with(|| {
            let mut size = cost.abs();
            for (i, v) in self.variables.iter().enumerate() {
                let g = expr.eval_path(&projected, 0., 0., &|j| dy[j][i]).1;
                size = size.max(g.abs() * (v.bounds[1] - v.bounds[0]));
            }
            if size == 0. {
                1.
            } else {
                size
            }
        });
        let value = cost / unit;
        let (value, slope) = if self.spec.limits.is_empty() {
            (value, 1.)
        } else {
            // Bound the scaled cost to a range of pi, below the penalty
            // for a unit violation. Always report the original objective.
            (value.atan() + WEIGHT * violation, 1. / (1. + value * value))
        };
        let mut gradient = self.scaled(&normal);
        for (i, (g, v)) in gradient.iter_mut().zip(&self.variables).enumerate() {
            let d = expr
                .eval_path(&projected, 0., 0., &|j| slopes[j] * dy[j][i])
                .1;
            *g = WEIGHT * *g + slope * (d * (v.bounds[1] - v.bounds[0]) / unit);
        }
        Ok((f, Objective { value, gradient }))
    }

    fn minimize(
        &self,
        initial: &[f64],
        optimizer: DesignOptimizer,
        budget: usize,
    ) -> Result<Solution> {
        struct Observation {
            x: Vec<f64>,
            y: Vec<f64>,
            objective: f64,
            merit: f64,
        }
        let mut observations = Vec::new();
        let mut scale = None;
        let mut evaluate = |unit: &[f64]| {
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
        let report = optimizer.optimize_with_budget(
            initial,
            &vec![[0., 1.]; initial.len()],
            OptimizeTarget::Minimize(&mut evaluate),
            budget,
        )?;
        // Never trade a feasible observation for a lower penalized value
        // outside the limits, including on an interrupted line search.
        let feasible = |o: &Observation| self.spec.limits.iter().all(|l| l.margin(&o.y) >= 0.);
        let x = self.physical(&report.best.design);
        let candidate = observations
            .iter()
            .find(|o| o.x == x)
            .ok_or("no evaluated design")?;
        let converged = report.converged && feasible(candidate);
        let best = if feasible(candidate) {
            candidate
        } else {
            observations
                .iter()
                .filter(|o| feasible(o))
                .min_by(|a, b| a.merit.total_cmp(&b.merit))
                .unwrap_or(candidate)
        };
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
            evaluations: report.evaluations,
            circuit_evaluations: report.circuit_evaluations,
            converged,
        })
    }

    fn yield_opt(
        &self,
        initial: &[f64],
        optimizer: DesignOptimizer,
        budget: usize,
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
        let r = optimizer.optimize_with_budget(
            initial,
            &vec![[0., 1.]; initial.len()],
            OptimizeTarget::SixSigmaBeta {
                dimension: draws.len(),
                config: &config,
                limit_state: &limit_state,
            },
            budget,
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

    fn pvt(&self, initial: &[f64], workers: usize, budget: usize) -> Result<Solution> {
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
        let options = PvtOptions {
            workers,
            ..Default::default()
        };
        let report = problem.optimize_with_budget(initial, &options, budget)?;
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
            .chain(parameters.values())
            .chain([&self.objective, &self.initial_objective])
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
            if !self.converged {
                report.diagnostic(
                    "OPT_NOT_CONVERGED",
                    "warning",
                    "Optimization stopped before convergence. The reported design is the best observed.",
                );
            }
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
fn measure_pullback_matches_central_differences() -> Result<()> {
    fn check(cards: &str, params: &[&str], probes: &str, tolerance: f64) -> Result<()> {
        let template = SpiceTemplate::from_stream(cards.lines().map(|line| (line, None)))?;
        let base = template.point(0)?;
        let params = params.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        let (mut variables, _) = variables(&params)?;
        let mut x = Vec::new();
        for v in &mut variables {
            let value = base.parameters[&v.parameter];
            v.primitives = bindings(&template, 0, &base, v, value)?;
            x.push(value);
        }
        let problem = Problem {
            template,
            base,
            variables,
            spec: Spec::parse(probes, false)?,
        };
        let (y, jacobian) = problem.measure(&x)?;
        assert_eq!(y.len(), problem.spec.probes.len());
        assert_eq!(jacobian.len(), y.len());
        // Re-elaborate both sides of each physical .param perturbation.
        // Differences of the primal responses are independent of the pullback.
        for (i, var) in problem.variables.iter().enumerate() {
            let h = x[i].abs() * 1e-5;
            let mut plus = x.clone();
            let mut minus = x.clone();
            plus[i] += h;
            minus[i] -= h;
            let high = problem.measure(&plus)?.0;
            let low = problem.measure(&minus)?.0;
            for (j, row) in jacobian.iter().enumerate() {
                let fd = (high[j] - low[j]) / (plus[i] - minus[i]);
                let adjoint = row[i];
                assert!(
                    fd != 0. && (adjoint / fd - 1.).abs() < tolerance,
                    "{} response {j}: adjoint {adjoint:e}, central difference {fd:e}",
                    var.parameter
                );
            }
        }
        Ok(())
    }

    check(
        ".param r=2k drive=1.2
V1 rail 0 DC {drive}
R1 rail mid {r*0.25}
R2 mid out {r*0.75}
R3 out 0 1k
.op",
        &["r=1k:3k", "drive=1:1.5"],
        "v(out);i(v1)>=-1m",
        1e-7,
    )?;
    check(
        ".param r=2k c=2p
V1 in 0 PWL(0 0 100p 0 200p 1)
R1 in out {r}
C1 out 0 {c}
.tran 10p 3n",
        &["r=1k:3k", "c=1p:3p"],
        "v(out)",
        1e-4,
    )
}

#[test]
fn non_finite_objectives_fail_before_publication() {
    for (initial_objective, objective) in [(f64::INFINITY, 0.), (0., f64::NAN)] {
        let solution = Solution {
            x: Vec::new(),
            initial_objective,
            objective,
            responses: BTreeMap::new(),
            margins: BTreeMap::new(),
            evaluations: 1,
            circuit_evaluations: 1,
            converged: false,
        };
        let mut out = Vec::new();
        let error = solution.write(&[], "sqp", "v(out)", &mut out).unwrap_err();
        assert_eq!(outcome::classify(error.as_ref()), Exit::Exec);
        assert!(out.is_empty());
    }
}

#[test]
fn help_lists_optimization_flags() {
    let mut out = Vec::new();
    run(&["--help".into()], &mut out).unwrap();
    let help = String::from_utf8(out).unwrap();
    assert!(help.starts_with("Usage: zams opt "));
    for flag in [
        "--objective",
        "--param",
        "--sigma",
        "--method",
        "--budget",
        "--threads",
        "--json",
    ] {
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
        assert_eq!(error.to_string(), "missing SPICE deck for zams opt");
    }
}
