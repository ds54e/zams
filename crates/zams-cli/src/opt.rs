//! A deck selects DC or the terminal values of its .tran. Minimize a SPICE
//! expression, e.g. "(v(out)-0.6)^2;i(vdd)>=-1m", or use "v(out)=0.6"
//! for squared error. The remaining clauses are signed response limits.
//! With --sigma N, give limits alone and append :stddev to each independently
//! varying NAME=LO:HI. With --method pvt, give one voltage limit or window
//! and supply the corners with .step/.temp and a vdd parameter.
//! The DC-only modes center correlated process limits (wcd) or minimize
//! the maximum objective subject to every corner's limits (minimax-pvt).
//! Pareto minimizes two expressions sharing one DC solve per design.
//! Multifidelity corrects a reduced deck against the positional DC deck.

use crate::expr::{scalar, Expr};
use crate::{cards, outcome, quoted, Exit, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use zams_api::AmsError;
use zams_cli::pdk_install::{hex, sha256_bytes};
use zams_solve::adjoint::danskin_mpp::{
    LimitState, MppConfig, MAX_CORNER_DIMENSION, NO_MPP_BOUNDARY,
};
use zams_solve::adjoint::{AdjointTape, TransientObjective, TransientParameter};
use zams_solve::linear::Backend;
use zams_solve::mf_adjoint_opt as mf;
use zams_solve::minimax_pvt_adjoint::{CornerResponse, MinimaxConfig};
use zams_solve::opt_engine::{DesignOptimizer, Objective, OptimizeTarget};
use zams_solve::pareto_adjoint::{self, Metric, ParetoConfig, Scalarization};
use zams_solve::pvt_opt::{PvtCorner, PvtOptions, PvtProblem, PvtSpec, PvtStop, PvtVariable};
use zams_solve::wcd_adjoint::{self, DcParameter, Gaussian, SpecEval};
use zams_solve::{
    voltage, BranchPool, Circuit, CircuitBuilder, DcMismatchDerivative, Result as Solve,
    SensOutput, Simulator, SpiceDeck, SpiceLine, SpiceTemplate, GROUND,
};

const HELP: &str = "Usage: zams opt DECK --objective EXPR --param NAME=LO:HI[:STDDEV] [OPTIONS]
Optimize one or more .param values using DC or terminal transient adjoints.
  --param NAME=LO:HI    Repeat for each bounded parameter. Use SPICE units.
  --objective EXPR      Minimize an expression or squared target error, e.g.
                        'v(out)=0.6;i(vdd)>=-1m'. Transients use voltages only.
  --method dbo|sqp|pvt  Explore then refine (default dbo), run local SQP,
                        or maximize a .tran voltage margin over .step/.temp
                        corners with .param vdd. For pvt use voltage limits only.
  --sigma N             Check beta >= N. With dbo or sqp, maximize beta using
                        limits only and append :STDDEV to varying parameters.
  --mode wcd            Center DC limits such as 'v(out)>=0.4;v(out)<=0.6'.
                        Maximize the minimum signed distance in sigma. Use
                        --sigma 6 for a six-sigma check (default threshold 0).
  --process P,Q,...     WCD process parameters with means from the deck.
                        Keep them distinct from --param. Each root must drive
                        primitive values affinely with the other roots fixed.
  --covariance MATRIX   Positive definite covariance in --process order and
                        physical units, e.g. '4,1;1,9'. Both flags are required.
  --mode minimax-pvt    Minimize the worst DC objective over .step/.temp
                        corners. Enforce all limits and require a KKT certificate.
  --corners GRID        Add minimax axes, e.g. 'p=0.9,1.1;vdd=1,1.2;temp=-40,85'.
                        Use .param names and temp in Celsius.
  --mode pareto         Minimize two DC expressions subject to optional limits.
                        Use '-i(vdd);-v(out);v(out)>=0.3' for supply current
                        versus output voltage. Require distinct endpoint optima.
                        The summary selects the smallest first objective on the
                        sampled front. KKT residuals cover box bounds only.
  --weights N           Pareto simplex samples (at least 3, default 17).
  --mode multifidelity  Size DECK using a corrected low-fidelity DC model.
                        Require feasibility and a scaled KKT test on DECK.
  --low-deck FILE       Required reduced deck for multifidelity. Use the same
                        design parameters and probes in both decks.
  Use --mode without --method or :STDDEV. All modes require DC decks.
  --budget N            At most N design evaluations, including backtracks.
                        Pareto includes endpoint searches. Multifidelity counts
                        high-fidelity solves (default 100) and reports savings
                        versus verifying every low-fidelity evaluation.
  --threads auto|N      Workers for independent tasks (1 through 256, default 1).
  --json                Report parameters, responses, margins and convergence.";

// Workers share independent tasks. Each individual circuit uses one worker.
fn circuit_scope(report: &mut outcome::Outcome) {
    report.threads = Some(1);
    report
        .provenance
        .insert("thread_scope".into(), quoted("circuit"));
}

pub fn run(args: &[String], mut out: impl Write) -> Result<()> {
    let mut params = Vec::new();
    let Some(flags) = crate::parse_flags_with_inputs(
        args.iter().cloned(),
        &[
            "--param",
            "--objective",
            "--sigma",
            "--method",
            "--mode",
            "--process",
            "--covariance",
            "--corners",
            "--weights",
            "--low-deck",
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
    let method = match (flags.get("--mode"), flags.get("--method")) {
        (Some(_), Some(_)) => return Err(Exit::Usage.error("use --mode without --method")),
        (Some(mode), _)
            if matches!(
                mode.as_str(),
                "wcd" | "minimax-pvt" | "pareto" | "multifidelity"
            ) =>
        {
            mode.as_str()
        }
        (Some(_), _) => {
            return Err(
                Exit::Usage.error("--mode requires wcd, minimax-pvt, pareto or multifidelity")
            )
        }
        (_, Some(m)) if matches!(m.as_str(), "dbo" | "sqp" | "pvt") => m.as_str(),
        (_, Some(_)) => return Err(Exit::Usage.error("--method requires dbo, sqp or pvt")),
        _ => "dbo",
    };
    // Keep diagnostics reproducible even if a sweep or verification fails
    // before there is a solution to publish.
    if matches!(method, "pareto" | "multifidelity") && outcome::json() {
        circuit_scope(&mut outcome::report());
    }
    if method != "wcd" && (flags.contains_key("--process") || flags.contains_key("--covariance")) {
        return Err(Exit::Usage.error("--process and --covariance require --mode wcd"));
    }
    if method != "minimax-pvt" && flags.contains_key("--corners") {
        return Err(Exit::Usage.error("--corners requires --mode minimax-pvt"));
    }
    if method != "pareto" && flags.contains_key("--weights") {
        return Err(Exit::Usage.error("--weights requires --mode pareto"));
    }
    if method != "multifidelity" && flags.contains_key("--low-deck") {
        return Err(Exit::Usage.error("--low-deck requires --mode multifidelity"));
    }
    if matches!(method, "pareto" | "multifidelity") && flags.contains_key("--sigma") {
        return Err(Exit::Usage.error(format!("--sigma is incompatible with --mode {method}")));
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
    if sigma.is_some_and(|s| s <= 0. || matches!(method, "pvt" | "minimax-pvt")) {
        return Err(Exit::Usage.error(match method {
            "minimax-pvt" => "--sigma is incompatible with --mode minimax-pvt",
            "wcd" => "--sigma requires a positive target",
            _ => "--sigma requires a positive target with dbo or sqp",
        }));
    }
    let objective = flags
        .get("--objective")
        .ok_or_else(|| Exit::Usage.error("missing --objective EXPR"))?;
    let (spec, pareto) = if method == "pareto" {
        let weights =
            flags
                .get("--weights")
                .map_or(Ok(ParetoConfig::default().num_weights), |s| {
                    crate::integer::<usize>(s)
                        .ok()
                        .filter(|n| *n >= 3)
                        .ok_or_else(|| {
                            Exit::Usage.error("--weights requires an integer of at least 3")
                        })
                })?;
        crate::limits::points("Pareto weights", weights).map_err(crate::usage_error)?;
        let (first, rest) = objective.split_once(';').ok_or_else(|| {
            Exit::Usage.error("pareto requires --objective 'EXPR;EXPR[;LIMIT...]'")
        })?;
        let mut spec = Spec::parse(rest, false).map_err(crate::usage_error)?;
        let first = spec.bind_cost(first.trim()).map_err(crate::usage_error)?;
        if spec.cost.as_ref() == Some(&first) {
            return Err(Exit::Usage.error("pareto requires two distinct objectives"));
        }
        (spec, Some((first, weights)))
    } else {
        let spec = Spec::parse(
            objective,
            sigma.is_some() || matches!(method, "pvt" | "wcd"),
        )
        .map_err(crate::usage_error)?;
        (spec, None)
    };
    let (mut variables, draws) = variables(&params).map_err(crate::usage_error)?;
    if flags.contains_key("--mode") && !draws.is_empty() {
        return Err(Exit::Usage.error("use --param NAME=LO:HI without :STDDEV with --mode"));
    }
    if method != "wcd" && sigma.is_some() == draws.is_empty() {
        return Err(Exit::Usage.error("use --sigma N with at least one --param NAME=LO:HI:STDDEV"));
    }
    let path = Path::new(path);
    if !path.is_file() {
        return Err(Exit::Input.error(format!("missing SPICE deck {}", path.display())));
    }
    outcome::phase(Exit::Input);
    let template = load_template(path, flags.get("--corners").map(String::as_str))?;
    let base = template.point(0)?;
    let pvt = matches!(method, "pvt" | "minimax-pvt");
    if template.grid().point_count() > 1 && !pvt {
        return Err(
            Exit::Usage.error("multiple deck points require --method pvt or --mode minimax-pvt")
        );
    }
    if flags.contains_key("--mode") && base.tran.is_some() {
        return Err(Exit::Usage.error(format!(
            "--mode {method} requires a DC operating point, without .tran"
        )));
    }
    if method == "minimax-pvt" && template.grid().axes().is_empty() {
        return Err(
            Exit::Usage.error("minimax-pvt requires corners from .step, .temp or --corners")
        );
    }
    if base.dc.is_some() || base.dc_list.is_some() || base.tran_uic {
        return Err("opt requires a single operating point or a .tran without UIC".into());
    }
    let mut initial = Vec::new();
    for v in &variables {
        let name = &v.parameter;
        if pvt && (name == "vdd" || template.grid().is_temperature(name)) {
            return Err(Exit::Usage.error(format!("cannot optimize PVT corner parameter {name}")));
        }
        if template.grid().sweeps(name) {
            return Err(Exit::Usage.error(format!("cannot optimize swept parameter {name}")));
        }
        let x = *base
            .parameters
            .get(name)
            .ok_or_else(|| Exit::Usage.error(format!("unknown .param {name}")))?;
        let [lo, hi] = v.bounds;
        initial.push(x.clamp(lo, hi));
    }
    // WCD binds the design and process axes jointly at each physical point.
    if method != "wcd" {
        bind_variables(&template, 0, &base, &mut variables)?;
    }
    let problem = Problem {
        template,
        base,
        variables,
        spec,
    };
    let low = if method == "multifidelity" {
        let file = flags
            .get("--low-deck")
            .ok_or_else(|| Exit::Usage.error("multifidelity requires --low-deck FILE"))?;
        Some(problem.low_deck(path, Path::new(file))?)
    } else {
        None
    };
    // Resolve every objective and limit on each input deck before the
    // optimizer starts evaluating trial designs.
    for deck in std::iter::once(&problem.base).chain(low.as_ref().map(|p| &p.base)) {
        let circuit = deck.builtin_builder()?.build()?;
        for probe in &problem.spec.probes {
            probe.resolve(&circuit)?;
        }
    }
    outcome::phase(Exit::Exec);
    let result = if method == "wcd" {
        let process = Process::parse(&problem, &flags).map_err(crate::usage_error)?;
        problem.wcd(&initial, &process, workers, budget, sigma.unwrap_or(0.))?
    } else if method == "minimax-pvt" {
        problem.minimax_pvt(&initial, workers, budget)?
    } else if let Some((first, weights)) = pareto {
        problem.pareto(&initial, &first, weights, workers, budget)?
    } else if method == "pvt" {
        problem.pvt(&initial, workers, budget)?
    } else if let Some(low) = low {
        problem.multifidelity(&problem.unit(&initial), &low, workers, budget)?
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
        let unit = problem.unit(&initial);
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
fn load_template(path: &Path, corners: Option<&str>) -> Result<SpiceTemplate> {
    let (mut cards, _) = crate::deck::load_inputs(path, &BTreeMap::new(), false, None)?;
    if cards.rows.is_some() {
        return Err("opt does not support data-table sweeps".into());
    }
    if cards
        .lines
        .iter()
        .any(|line| cards::is_include(cards::split(&line.text).0))
    {
        return Err("opt does not support deferred includes".into());
    }
    cards.prepare_spice_study("opt")?;
    let mut lines = cards.lines;
    lines.retain(|line| !cards::study_output(line));
    if let Some(grid) = corners {
        lines.splice(..0, corner_axes(&lines, grid)?);
    }
    Ok(
        SpiceTemplate::from_nominal_stream(lines.into_iter().map(|l| (l.text, l.source)))?
            .with_meyer_mos1(),
    )
}

// The optimizer accepts SPICE decks. Keep the requested spelling for
// diagnostics and reports, but count the two temperature names only once.
fn axis_key(name: &str) -> &str {
    if name == "temper" {
        "temp"
    } else {
        name
    }
}

// Use the deck's Cartesian iterator for both sources of corners. Check
// names before creating .step cards, which could introduce an unused axis
// for a misspelled parameter. Only finite numeric literals reach the cards.
fn corner_axes(lines: &[SpiceLine], grid: &str) -> Result<Vec<SpiceLine>> {
    let template =
        SpiceTemplate::from_nominal_stream(lines.iter().map(|l| (&l.text, l.source.clone())))?;
    let mut seen = BTreeSet::new();
    let mut axes = Vec::new();
    let mut first = Vec::new();
    for axis in grid.split(';') {
        let bad = || Exit::Usage.error("expected --corners 'NAME=VALUE,...;temp=VALUE,...'");
        let (name, values) = axis.split_once('=').ok_or_else(bad)?;
        let name = name.trim().to_ascii_lowercase();
        if !name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
            || !name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
        {
            return Err(bad());
        }
        if template.grid().sweeps(&name) || !seen.insert(axis_key(&name).to_owned()) {
            return Err(Exit::Usage.error(format!("duplicate --corners axis {name}")));
        }
        let values = values
            .split(',')
            .map(|s| scalar(s.trim()).map_err(|_| bad()))
            .collect::<Result<Vec<_>>>()?;
        if template.grid().is_temperature(&name) && values.iter().any(|&v| v <= -273.15) {
            return Err(Exit::Usage.error("invalid --corners temperature"));
        }
        let list = values
            .iter()
            .map(f64::to_string)
            .collect::<Vec<_>>()
            .join(" ");
        axes.push(SpiceLine {
            text: format!(".step param {name} list {list}"),
            source: None,
        });
        first.push((name, values[0]));
    }
    let edits: Vec<_> = first.iter().map(|(k, x)| (k.as_str(), *x)).collect();
    template
        .point_with_parameters(0, &edits)
        .map_err(|e| Exit::Usage.error(format!("invalid --corners: {e}")))?;
    Ok(axes)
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
        if name.is_empty() || !seen.insert(axis_key(&name).to_owned()) {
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

#[derive(Clone)]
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

    fn sigma_state(&self, y: &[f64], dy: &[Vec<f64>], draws: &Draws) -> LimitState {
        let row = &dy[self.probe];
        LimitState {
            g: self.margin(y),
            grad_p: row.iter().map(|d| self.sign * d).collect(),
            grad_u: draws.iter().map(|&(i, s)| self.sign * row[i] * s).collect(),
        }
    }
}

#[derive(Clone, Default)]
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

    fn bind_cost(&mut self, text: &str) -> Result<Expr> {
        let cost = if let Some((probe, target)) = text.split_once('=') {
            self.bind(&format!("(({probe})-({}))^2", scalar(target.trim())?))?
        } else {
            self.bind(text)?
        };
        if cost.independent(false) {
            return Err("--objective requires a circuit response".into());
        }
        Ok(cost)
    }

    fn parse(text: &str, limits_only: bool) -> Result<Self> {
        let mut spec = Self::default();
        let mut terms = text.split(';').map(str::trim);
        if !limits_only {
            spec.cost = Some(spec.bind_cost(terms.next().unwrap())?);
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
            // Hierarchy expansion folds parallel scalar resistors to R/m.
            // Their adjoint is with respect to the original R and already
            // includes 1/m. Restore card units before probing either slope.
            let scale = if a.kind == 'r' && a.args.len() == 1 {
                a.multiplier
            } else {
                1.
            };
            let x = zams_solve::expr::scalar(x).map_err(invalid)? * scale;
            let y = zams_solve::expr::scalar(y).map_err(invalid)? * scale;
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

fn bind_variables(
    template: &SpiceTemplate,
    point: usize,
    base: &SpiceDeck,
    variables: &mut [PvtVariable],
) -> Result<()> {
    let mut axes = BTreeSet::new();
    for v in variables {
        let x = *base
            .parameters
            .get(&v.parameter)
            .ok_or_else(|| Exit::Usage.error(format!("unknown .param {}", v.parameter)))?;
        v.primitives = bindings(template, point, base, v, x)?;
        for (key, _) in &v.primitives {
            if !axes.insert(key.clone()) {
                return Err(Exit::Usage.error(format!("multiple parameters drive {key}")));
            }
        }
    }
    Ok(())
}

struct Problem {
    template: SpiceTemplate,
    base: SpiceDeck,
    variables: Vec<PvtVariable>,
    spec: Spec,
}

struct Process {
    names: Vec<String>,
    mean: Vec<f64>,
    covariance: Vec<Vec<f64>>,
    gaussian: Gaussian,
}

impl Process {
    fn parse(problem: &Problem, flags: &BTreeMap<String, String>) -> Result<Self> {
        let names = flags
            .get("--process")
            .ok_or("wcd requires --process NAME,...")?;
        let matrix = flags
            .get("--covariance")
            .ok_or("wcd requires --covariance MATRIX")?;
        let mut seen = BTreeSet::new();
        let mut mean = Vec::new();
        let mut axes = Vec::new();
        for name in names.split(',').map(|s| s.trim().to_ascii_lowercase()) {
            if name.is_empty() || !seen.insert(axis_key(&name).to_owned()) {
                return Err(format!("empty or repeated --process parameter {name}").into());
            }
            if problem
                .variables
                .iter()
                .any(|v| axis_key(&v.parameter) == axis_key(&name))
                || problem.template.grid().sweeps(&name)
            {
                return Err(format!(
                    "--process parameter {name} must be distinct from design and sweep axes"
                )
                .into());
            }
            mean.push(
                *problem
                    .base
                    .parameters
                    .get(&name)
                    .ok_or_else(|| format!("unknown --process .param {name}"))?,
            );
            axes.push(name);
        }
        let covariance = matrix
            .split(';')
            .map(|row| {
                row.split(',')
                    .map(|s| scalar(s.trim()))
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()
            .map_err(|e| format!("invalid --covariance entry: {e}"))?;
        let gaussian = Gaussian::new(&mean, &covariance)?;
        Ok(Self {
            names: axes,
            mean,
            covariance,
            gaussian,
        })
    }
}

impl Problem {
    // At fixed values of all other roots each primitive must be affine in
    // this axis. Check a third elaboration halfway to the tag. This allows
    // e.g. R = size * (1 + mismatch), with different partials at each WCP.
    // Only the card map is probed. The circuit response uses one DC adjoint.
    fn wcd_eval(&self, process: &Process, limit: &Limit, x: &[f64], s: &[f64]) -> Solve<SpecEval> {
        let edits: Vec<_> = self
            .variables
            .iter()
            .map(|v| v.parameter.as_str())
            .chain(process.names.iter().map(String::as_str))
            .zip(x.iter().chain(s).copied())
            .collect();
        let mut parameters = Vec::new();
        let mut c = CircuitBuilder::new().build()?;
        c.apply_parameters_with(&self.template, 0, &edits, &Default::default(), |deck, _| {
            let mut probe = edits.clone();
            for (i, &(name, value)) in edits.iter().enumerate() {
                let [lo, hi] = if i < x.len() {
                    self.variables[i].bounds
                } else {
                    let j = i - x.len();
                    let sigma = process.covariance[j][j].sqrt();
                    [process.mean[j] - sigma, process.mean[j] + sigma]
                };
                let tag = if value < lo.midpoint(hi) { hi } else { lo };
                let bad = || invalid(format!("expected an affine primitive binding for {name}"));
                probe[i].1 = tag;
                let full = changes(deck, &self.template.point_with_parameters(0, &probe)?)?;
                probe[i].1 = value.midpoint(tag);
                let half = changes(deck, &self.template.point_with_parameters(0, &probe)?)?;
                probe[i].1 = value;
                if full.is_empty() || full.len() != half.len() {
                    return Err(bad());
                }
                for (key, (a, b)) in full {
                    let &(_, mid) = half.get(&key).ok_or_else(bad)?;
                    let weight = (b - a) / (tag - value);
                    if !weight.is_finite()
                        || weight == 0.
                        || (mid - a.midpoint(b)).abs() > 64. * f64::EPSILON * a.abs().max(b.abs())
                    {
                        return Err(bad());
                    }
                    let mut p = DcParameter {
                        name: key,
                        design: Vec::new(),
                        process: Vec::new(),
                    };
                    if i < x.len() {
                        p.design.push((i, weight));
                    } else {
                        p.process.push((i - x.len(), weight));
                    }
                    parameters.push(p);
                }
            }
            Ok(())
        })?;
        c.set_osdi_workers(1);
        SpecEval::dc(
            &c,
            self.spec.probes[limit.probe].resolve(&c)?,
            &Backend::Auto,
            limit.bound,
            -limit.sign,
            [x.len(), s.len()],
            &parameters,
        )
    }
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
    fn unit(&self, x: &[f64]) -> Vec<f64> {
        x.iter()
            .zip(&self.variables)
            .map(|(x, v)| (x - v.bounds[0]) / (v.bounds[1] - v.bounds[0]))
            .collect()
    }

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
        variables: &[PvtVariable],
        x: &[f64],
        mut derivatives: impl Iterator<Item = DcMismatchDerivative>,
    ) -> Solve<Vec<f64>> {
        variables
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

    fn circuit(&self, point: usize, variables: &[PvtVariable], x: &[f64]) -> Solve<Circuit> {
        let edits: Vec<_> = variables
            .iter()
            .zip(x)
            .map(|(v, x)| (v.parameter.as_str(), *x))
            .collect();
        let mut c = CircuitBuilder::new().build()?;
        c.apply_parameters_with(
            &self.template,
            point,
            &edits,
            &Default::default(),
            |deck, _| {
                // Check joint edits too. A dependency invisible when varying
                // one axis at a time must never silently lose a derivative.
                let corner;
                let base = if point == 0 {
                    &self.base
                } else {
                    corner = self.template.point(point)?;
                    &corner
                };
                let mut changed = changes(base, deck)?;
                for v in variables {
                    for (key, _) in &v.primitives {
                        changed.remove(key);
                    }
                }
                if !changed.is_empty() {
                    return Err(invalid("unmapped joint SPICE dependence"));
                }
                Ok(())
            },
        )?;
        c.set_osdi_workers(1);
        Ok(c)
    }

    fn measure(&self, x: &[f64]) -> Solve<(Vec<f64>, Vec<Vec<f64>>)> {
        let c = self.circuit(0, &self.variables, x)?;
        let probes = &self.spec.probes;
        if let Some((_, stop)) = self.base.tran {
            let objectives = probes
                .iter()
                .map(|p| terminal(p, &c))
                .collect::<Solve<Vec<_>>>()?;
            let params: Vec<_> = self
                .variables
                .iter()
                .flat_map(|v| {
                    v.primitives
                        .iter()
                        .map(|(key, _)| TransientParameter::Primitive(key.clone()))
                })
                .collect();
            let mut sim = Simulator::new(c, self.base.transient_config()?, vec![], true)?;
            let tape = AdjointTape::record(&mut sim, stop)?;
            return objectives
                .into_iter()
                .map(|obj| {
                    let (y, d) = tape.objective_gradient(obj, &params, 1)?;
                    Ok((y, Self::pullback(&self.variables, x, d.into_iter())?))
                })
                .collect();
        }
        self.dc_design(&c, &self.variables, x)
    }

    fn dc_design(
        &self,
        c: &Circuit,
        variables: &[PvtVariable],
        x: &[f64],
    ) -> Solve<(Vec<f64>, Vec<Vec<f64>>)> {
        let probes = &self.spec.probes;
        let pairs = probes
            .iter()
            .map(|p| p.resolve(c))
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
        let columns = variables
            .iter()
            .flat_map(|v| v.primitives.iter().map(|(key, _)| key))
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
                Ok((point.output.re, Self::pullback(variables, x, d)?))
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
    details: Details,
}

#[derive(Default)]
struct Details {
    fields: BTreeMap<String, String>,
    lines: Vec<String>,
    margin_tolerances: BTreeMap<String, f64>,
}

impl Details {
    fn dc(mode: &str, engine: &str) -> Self {
        Self {
            fields: BTreeMap::from([
                ("mode".into(), quoted(mode)),
                ("gradient_provenance".into(), quoted("dc_adjoint")),
                ("adjoint_engine".into(), quoted(engine)),
            ]),
            lines: vec![format!(
                "gradient_provenance=dc_adjoint  adjoint_engine={engine}"
            )],
            ..Self::default()
        }
    }
}

// Apply the expression chain rule to a batch of DC readouts. Each row of
// dy already includes every primitive driven by its root .param.
fn cost_gradient(cost: &Expr, y: &[f64], dy: &[Vec<f64>]) -> Vec<f64> {
    (0..dy[0].len())
        .map(|j| cost.eval_path(y, 0., 0., &|i| dy[i][j]).1)
        .collect()
}

fn response_scale(value: f64, unit_gradient: &[f64]) -> f64 {
    let scale = unit_gradient
        .iter()
        .fold(value.abs(), |a, b| a.max(b.abs()));
    if scale == 0. {
        1.
    } else {
        scale
    }
}

fn normalize_pareto_constraint(plane: &mut Metric, scale: f64) -> Solve<()> {
    if !scale.is_finite() || scale <= 0. {
        return Err(invalid("invalid Pareto constraint scale"));
    }
    for x in std::iter::once(&mut plane.value).chain(&mut plane.gradient) {
        let normalized = *x / scale;
        if !normalized.is_finite() || (normalized == 0. && *x != 0.) {
            return Err(invalid("unrepresentable Pareto constraint scale"));
        }
        *x = normalized;
    }
    Ok(())
}

impl Problem {
    fn named(&self, values: &[f64]) -> String {
        let parameters: BTreeMap<_, _> = self
            .variables
            .iter()
            .map(|v| &v.parameter)
            .zip(values)
            .collect();
        object(parameters)
    }

    fn pareto(
        &self,
        initial: &[f64],
        first: &Expr,
        weights: usize,
        workers: usize,
        budget: usize,
    ) -> Result<Solution> {
        let bounds: Vec<_> = self.variables.iter().map(|v| v.bounds).collect();
        let costs = [first, self.spec.cost.as_ref().unwrap()];
        let calls = AtomicUsize::new(0);
        let measure = |x: &[f64]| {
            if calls.fetch_add(1, Ordering::Relaxed) >= budget {
                return Err(invalid("Pareto evaluation budget exhausted"));
            }
            let (y, dy) = self.measure(x)?;
            Ok(pareto_adjoint::Evaluation {
                objectives: costs
                    .iter()
                    .map(|cost| Metric {
                        value: cost.value(&y, 0.),
                        gradient: cost_gradient(cost, &y, &dy),
                    })
                    .collect(),
                constraints: self
                    .spec
                    .limits
                    .iter()
                    .map(|l| Metric {
                        value: -l.margin(&y),
                        gradient: dy[l.probe].iter().map(|d| -l.sign * d).collect(),
                    })
                    .collect(),
                spice_evals: 1,
            })
        };
        // The two single-objective minima set the scales for the Chebyshev
        // sweep. Share their starting solve, including all probe adjoints.
        let start = pareto_adjoint::Evaluation {
            spice_evals: 0, // A cache hit in either sweep. Count the solve once below.
            ..measure(initial)?
        };
        // Constraint planes compete with normalized objectives. Freeze one
        // scale per plane for both sweeps, including limits at zero.
        let scales: Vec<_> = start
            .constraints
            .iter()
            .map(|g| response_scale(g.value, &self.scaled(&g.gradient)))
            .collect();
        let evaluate = |x: &[f64]| {
            let mut eval = if x == initial {
                start.clone()
            } else {
                measure(x)?
            };
            for (g, &scale) in eval.constraints.iter_mut().zip(&scales) {
                normalize_pareto_constraint(g, scale)?;
            }
            Ok(eval)
        };
        let endpoints = ParetoConfig {
            workers,
            num_weights: 2,
            scalarization: Scalarization::WeightedSum,
            nadir: [0, 1].map(|i| {
                let f = &start.objectives[i];
                response_scale(f.value, &self.scaled(&f.gradient))
            }),
            ..Default::default()
        };
        let extremes = pareto_adjoint::optimize(initial, &bounds, &endpoints, evaluate)?;
        let [a, b] = extremes.points.as_slice() else {
            return Err(Exit::Exec.error("Pareto endpoints do not establish a tradeoff"));
        };
        let utopia = [0, 1].map(|i| a.objectives[i].min(b.objectives[i]));
        let nadir = [0, 1].map(|i| a.objectives[i].max(b.objectives[i]));
        let spans = [0, 1].map(|i| nadir[i] - utopia[i]);
        if spans.iter().any(|&s| !s.is_finite() || s <= 0.) {
            return Err(Exit::Exec.error("invalid Pareto objective span"));
        }
        let ref_point = [0, 1].map(|i| nadir[i] + 0.1 * spans[i]);
        let config = ParetoConfig {
            workers,
            num_weights: weights,
            utopia,
            nadir,
            ref_point,
            ..Default::default()
        };
        let front = pareto_adjoint::optimize(initial, &bounds, &config, evaluate)?;
        // Only the residual uses normalized objectives and the unit box.
        // Report objective gradients, alpha and tradeoff from the physical KKT solve.
        let unit_bounds = vec![[0., 1.]; bounds.len()];
        let mut residuals = Vec::with_capacity(front.pareto_points);
        for p in &front.points {
            let [a, b] = [0, 1].map(|i| {
                let mut gradient = self.scaled(&p.gradients[i]);
                for g in &mut gradient {
                    *g /= spans[i];
                }
                gradient
            });
            let kkt = pareto_adjoint::projected_kkt(&self.unit(&p.design), &unit_bounds, [&a, &b])?;
            residuals.push(kkt.residual);
        }
        let max_kkt_residual = residuals.iter().copied().fold(0., f64::max);
        let endpoint_evals = 1 + extremes.total_spice_evals;
        let sweep_evals = front.total_spice_evals;
        let best = front
            .points
            .iter()
            .min_by(|a, b| a.objectives[0].total_cmp(&b.objectives[0]))
            .unwrap();
        let spread = [0, 1].map(|i| {
            let values = front.points.iter().map(|p| p.objectives[i]);
            values.clone().fold(f64::NEG_INFINITY, f64::max) - values.fold(f64::INFINITY, f64::min)
        });
        if !spread.iter().all(|v| v.is_finite()) {
            return Err(Exit::Exec.error("non-finite Pareto spread"));
        }
        let margins = |p: &pareto_adjoint::ParetoPoint| {
            self.spec
                .limits
                .iter()
                .zip(&p.constraints)
                .zip(&scales)
                .map(|((l, g), scale)| (l.label.clone(), -g * scale))
                .collect::<BTreeMap<_, _>>()
        };
        let mut details = Details::dc("pareto", "Circuit::dc_design");
        details.lines.push(format!(
            "num_weights={weights}  endpoint_evals={endpoint_evals}  sweep_evals={sweep_evals}"
        ));
        details.lines.push(format!(
            "pareto_points={}  hypervolume={}  reference={}  spread={}  max_kkt_residual={:e}",
            front.pareto_points,
            front.hypervolume,
            array(ref_point),
            array(spread),
            max_kkt_residual
        ));
        let mut rows = Vec::new();
        for (p, residual) in front.points.iter().zip(residuals) {
            let parameters = self.named(&p.design);
            // A vertical tangent has no finite slope. Keep alpha so the
            // direction remains available without emitting invalid JSON.
            let slope = if p.kkt.tradeoff.is_finite() {
                p.kkt.tradeoff.to_string()
            } else {
                "null".into()
            };
            rows.push(object([
                ("alpha", array(p.kkt.alpha)),
                ("constraint_margins", object(margins(p))),
                (
                    "gradients",
                    array(p.gradients.iter().map(|g| self.named(g))),
                ),
                ("index", p.index.to_string()),
                ("kkt_residual", residual.to_string()),
                ("objectives", array(p.objectives)),
                ("parameters", parameters.clone()),
                ("tradeoff", slope),
                ("weights", array(p.weights)),
            ]));
            details.lines.push(format!(
                "pareto[{}] {}  objectives={}  weights={}  tradeoff={}  kkt_residual={:e}",
                p.index,
                parameters,
                array(p.objectives),
                array(p.weights),
                p.kkt.tradeoff,
                residual
            ));
        }
        let initial_objectives = [0, 1].map(|i| start.objectives[i].value);
        details.fields.extend([
            ("endpoint_evals".into(), endpoint_evals.to_string()),
            ("frontier".into(), array(rows)),
            ("hypervolume".into(), front.hypervolume.to_string()),
            ("initial_objectives".into(), array(initial_objectives)),
            ("max_kkt_residual".into(), max_kkt_residual.to_string()),
            ("nadir".into(), array(nadir)),
            ("num_weights".into(), weights.to_string()),
            ("objectives".into(), array(best.objectives)),
            ("pareto_points".into(), front.pareto_points.to_string()),
            ("reference_point".into(), array(ref_point)),
            ("spread".into(), array(spread)),
            ("sweep_evals".into(), sweep_evals.to_string()),
            ("utopia".into(), array(utopia)),
        ]);
        Ok(Solution {
            x: best.design.clone(),
            initial_objective: initial_objectives[0],
            objective: best.objectives[0],
            responses: BTreeMap::new(),
            margins: margins(best),
            evaluations: calls.into_inner(),
            circuit_evaluations: endpoint_evals + sweep_evals,
            // This is the box-projected first-order residual. Response
            // inequalities are checked for feasibility by the sweep.
            converged: max_kkt_residual <= 1e-7,
            details,
        })
    }
}

impl Problem {
    fn low_deck(&self, high: &Path, low: &Path) -> Result<Self> {
        if !low.is_file() {
            return Err(Exit::Input.error(format!("missing SPICE deck {}", low.display())));
        }
        if zams_api::clean_canonicalize(low)? == zams_api::clean_canonicalize(high)? {
            return Err(Exit::Usage.error("--low-deck requires a separate SPICE deck"));
        }
        let template = load_template(low, None)?;
        let base = template.point(0)?;
        if template.grid().point_count() != 1
            || base.tran.is_some()
            || base.tran_uic
            || base.dc.is_some()
            || base.dc_list.is_some()
        {
            return Err(Exit::Usage.error("--low-deck requires a single DC operating point"));
        }
        // The same root parameters can drive different primitive names,
        // counts and scales in the schematic and the extracted circuit.
        let mut variables = self.variables.clone();
        for v in &variables {
            if template.grid().sweeps(&v.parameter) {
                return Err(
                    Exit::Usage.error(format!("swept --low-deck parameter {}", v.parameter))
                );
            }
        }
        bind_variables(&template, 0, &base, &mut variables)?;
        Ok(Self {
            template,
            base,
            variables,
            spec: self.spec.clone(),
        })
    }

    fn mf_eval(&self, unit: &[f64]) -> Solve<(mf::Evaluation, Vec<f64>)> {
        let (y, dy) = self.measure(&self.physical(unit))?;
        let cost = self.spec.cost.as_ref().unwrap();
        let objective = mf::Response {
            value: cost.value(&y, 0.),
            gradient: self.scaled(&cost_gradient(cost, &y, &dy)),
        };
        let constraints = self
            .spec
            .limits
            .iter()
            .map(|l| mf::Response {
                value: -l.margin(&y),
                gradient: self
                    .scaled(&dy[l.probe])
                    .into_iter()
                    .map(|d| -l.sign * d)
                    .collect(),
            })
            .collect();
        Ok((
            mf::Evaluation {
                objective,
                constraints,
            },
            y,
        ))
    }

    fn multifidelity(
        &self,
        initial: &[f64],
        low: &Problem,
        workers: usize,
        budget: usize,
    ) -> Result<Solution> {
        let mut options = mf::Options::default();
        if budget != usize::MAX {
            options.max_hf_evals = budget;
        }
        // Only the two starting evaluations are independent. Reuse them
        // in the first callbacks so every real solve is charged exactly once.
        let mut starts = BranchPool::map_sweep(
            2,
            workers,
            || Ok(()),
            |_, i| [self, low][i].mf_eval(initial),
        )?;
        let high = &starts[0].0;
        let initial_objective = high.objective.value;
        let initial_lf = starts[1].0.objective.value;
        // Freeze a common unit per response from the exact initial model.
        // In particular a squared error in amperes may be far below 1e-7.
        let scales: Vec<_> = std::iter::once(&high.objective)
            .chain(&high.constraints)
            .map(|r| response_scale(r.value, &r.gradient))
            .collect();
        let normalize = |mut eval: mf::Evaluation| {
            for (row, scale) in std::iter::once(&mut eval.objective)
                .chain(&mut eval.constraints)
                .zip(&scales)
            {
                row.value /= scale;
                for g in &mut row.gradient {
                    *g /= scale;
                }
            }
            eval
        };
        let mut low_start = starts.pop();
        let mut high_start = starts.pop();
        let mut last_high = None;
        let report = options.minimize(
            &vec![(0., 1.); initial.len()],
            initial,
            |unit| {
                let (eval, y) = high_start.take().map_or_else(|| self.mf_eval(unit), Ok)?;
                last_high = Some((unit.to_vec(), eval.objective.value, y));
                Ok(normalize(eval))
            },
            |unit| {
                let (eval, _) = low_start.take().map_or_else(|| low.mf_eval(unit), Ok)?;
                Ok(normalize(eval))
            },
        )?;
        // Only a verified center can pass the solver's feasibility and KKT
        // tests. Publish the exact probes from that HF solve, never LF predictions.
        let (unit, objective, y) = last_high.ok_or("missing high-fidelity verification")?;
        if unit != report.x || objective / scales[0] != report.high.objective.value {
            return Err(Exit::Exec.error("high-fidelity verification does not match final design"));
        }
        let margins: BTreeMap<_, _> = self
            .spec
            .limits
            .iter()
            .map(|l| (l.label.clone(), l.margin(&y)))
            .collect();
        let certified = report.kkt_residual <= options.tolerance
            && margins.values().all(|&margin| margin >= 0.);
        if !certified {
            return Err(Exit::Exec.error("uncertified high-fidelity design"));
        }
        let accepted = report.trials.iter().filter(|t| t.accepted).count();
        let rejected = report.trials.len() - accepted;
        // Each HF trial has a corresponding LF solve. Compare to verifying
        // every inner SQP evaluation, including line-search backtracks.
        let reduction = 1. - report.hf_evals as f64 / report.lf_evals as f64;
        let mut details = Details::dc("multifidelity", "Circuit::dc_design");
        details.lines.push(format!(
            "initial_hf_objective={initial_objective}  initial_lf_objective={initial_lf}  hf_objective={objective}"
        ));
        details.lines.push(format!(
            "hf_evals={}  lf_evals={}  hf_budget_reduction={reduction}  accepted_trials={accepted}  rejected_trials={rejected}",
            report.hf_evals, report.lf_evals
        ));
        details.lines.push(format!(
            "hf_certified={certified}  kkt_residual={:e}",
            report.kkt_residual
        ));
        details.fields.extend([
            ("accepted_trials".into(), accepted.to_string()),
            ("hf_budget_reduction".into(), reduction.to_string()),
            ("hf_certified".into(), certified.to_string()),
            ("hf_evals".into(), report.hf_evals.to_string()),
            ("hf_objective".into(), objective.to_string()),
            ("initial_hf_objective".into(), initial_objective.to_string()),
            ("initial_lf_objective".into(), initial_lf.to_string()),
            ("kkt_residual".into(), report.kkt_residual.to_string()),
            ("lf_evals".into(), report.lf_evals.to_string()),
            ("rejected_trials".into(), rejected.to_string()),
        ]);
        Ok(Solution {
            x: self.physical(&report.x),
            initial_objective,
            objective,
            responses: self.spec.responses(&y),
            margins,
            evaluations: report.hf_evals,
            circuit_evaluations: report.hf_evals + report.lf_evals,
            converged: certified,
            details,
        })
    }
}

impl Problem {
    fn wcd(
        &self,
        initial: &[f64],
        process: &Process,
        workers: usize,
        budget: usize,
        target: f64,
    ) -> Result<Solution> {
        let calls = AtomicUsize::new(0);
        let bounds: Vec<_> = self.variables.iter().map(|v| v.bounds).collect();
        let result = wcd_adjoint::center_design(
            &process.gaussian,
            initial,
            &bounds,
            self.spec.limits.len(),
            workers,
            if budget == usize::MAX {
                100
            } else {
                budget - 1
            },
            |i, x, s| {
                calls.fetch_add(1, Ordering::Relaxed);
                self.wcd_eval(process, &self.spec.limits[i], x, s)
            },
        )?;
        let beta = result.min_beta();
        let curvature = result
            .corners
            .iter()
            .map(|p| p.min_tangent_curvature)
            .fold(f64::INFINITY, f64::min);
        let mut details = Details::dc("wcd", "Circuit::dc_sensitivity");
        details.lines.push(format!(
            "initial_min_beta_sigma={}  min_beta_sigma={beta}  min_tangent_curvature={curvature}",
            result.initial_min_beta
        ));
        let mut wcps = Vec::new();
        for (limit, p) in self.spec.limits.iter().zip(&result.corners) {
            let physical: BTreeMap<_, _> = process.names.iter().zip(&p.s).collect();
            let gradient: BTreeMap<_, _> = self
                .variables
                .iter()
                .map(|v| &v.parameter)
                .zip(&p.gradient)
                .collect();
            wcps.push(object([
                ("beta_sigma", p.beta.to_string()),
                ("g", p.g.to_string()),
                ("gradient", object(gradient)),
                ("kkt_residual", p.kkt_residual.to_string()),
                ("min_tangent_curvature", p.min_tangent_curvature.to_string()),
                ("s", object(&physical)),
                ("spec", quoted(&limit.label)),
                ("u", array(&p.u)),
            ]));
            details.lines.push(format!(
                "wcp {}  beta_sigma={}  s={}  kkt_residual={:e}  min_tangent_curvature={}",
                limit.label,
                p.beta,
                object(physical),
                p.kkt_residual,
                p.min_tangent_curvature
            ));
        }
        details.fields.extend([
            (
                "initial_min_beta_sigma".into(),
                result.initial_min_beta.to_string(),
            ),
            ("min_beta_sigma".into(), beta.to_string()),
            ("min_tangent_curvature".into(), curvature.to_string()),
            (
                "process".into(),
                array(process.names.iter().map(|s| quoted(s))),
            ),
            (
                "covariance".into(),
                array(process.covariance.iter().map(array)),
            ),
            ("wcp".into(), array(wcps)),
        ]);
        Ok(Solution {
            x: result.design,
            initial_objective: result.initial_min_beta,
            objective: beta,
            responses: BTreeMap::from([("beta".into(), beta)]),
            margins: BTreeMap::from([(format!("beta>={target}"), beta - target)]),
            evaluations: 1 + result.trials,
            circuit_evaluations: calls.into_inner(),
            converged: result.stationary,
            details,
        })
    }

    fn minimax_pvt(&self, initial: &[f64], workers: usize, budget: usize) -> Result<Solution> {
        let grid = self.template.grid();
        crate::limits::points("minimax corners", grid.point_count())?;
        let mut corners = Vec::with_capacity(grid.point_count());
        for i in 0..grid.point_count() {
            let mut vars = self.variables.clone();
            if i != 0 {
                // A swept process multiplier can change the scale of a
                // shared design parameter. Check even the inactive corners.
                let deck = self.template.point(i)?;
                bind_variables(&self.template, i, &deck, &mut vars)?;
            }
            corners.push((i, vars));
        }
        let bounds: Vec<_> = self.variables.iter().map(|v| v.bounds.into()).collect();
        let cost = self.spec.cost.as_ref().unwrap();
        let limits = &self.spec.limits;
        // The elastic penalty compares all limits in a single maximum.
        // Scale small bounds and their tangents together so a voltage
        // violation cannot hide a comparable fractional current violation.
        let unit = |limit: &Limit| {
            if limit.bound == 0. {
                1.
            } else {
                limit.bound.abs().min(1.)
            }
        };
        let config = MinimaxConfig {
            workers,
            max_evaluations: budget,
            ..Default::default()
        };
        let report = config.solve(
            &corners,
            initial,
            &bounds,
            |(i, vars), x| {
                // Backtracks and screened corners pay for a primal solve only.
                let mut c = self.circuit(*i, vars, x)?;
                let bias = c.operating_point(None, None, &Backend::Auto)?;
                let y = self
                    .spec
                    .probes
                    .iter()
                    .map(|probe| {
                        let (p, n) = probe.resolve(&c)?;
                        Ok(voltage(&bias, p) - voltage(&bias, n))
                    })
                    .collect::<Solve<Vec<_>>>()?;
                Ok(CornerResponse {
                    objective: cost.value(&y, 0.),
                    constraints: limits.iter().map(|l| -l.margin(&y) / unit(l)).collect(),
                })
            },
            |(i, vars), x| {
                let c = self.circuit(*i, vars, x)?;
                let (y, dy) = self.dc_design(&c, vars, x)?;
                Ok(CornerResponse {
                    objective: (0..x.len())
                        .map(|j| cost.eval_path(&y, 0., 0., &|k| dy[k][j]).1)
                        .collect(),
                    constraints: limits
                        .iter()
                        .map(|l| dy[l.probe].iter().map(|d| -l.sign * d / unit(l)).collect())
                        .collect(),
                })
            },
        )?;
        // Compare with differentiating every corner at every accepted
        // design, including the initial linearization, excluding backtracks.
        let full = report.corners_total * (1 + report.iterations);
        let pruned = 1. - report.adjoint_evals as f64 / full as f64;
        let mut details = Details::dc("minimax-pvt", "Circuit::dc_design");
        details.lines.push(format!(
            "worst_corner_objective={}  initial={}  corners_total={}",
            report.t, report.initial_t, report.corners_total
        ));
        details.lines.push(format!("active_objective_corners={:?}  kkt_stationarity_residual={:e}  adjoint_pruning_ratio={pruned}",
            report.active_objective_corners, report.kkt_stationarity_residual));
        let mut rows = Vec::new();
        for (i, response) in report.responses.iter().enumerate() {
            let coords = object(grid.coordinates(i)?);
            rows.push(object([
                ("coordinates", coords.clone()),
                ("index", i.to_string()),
                ("lambda", report.lambda[i].to_string()),
                ("objective", response.objective.to_string()),
            ]));
            if report.active_objective_corners.binary_search(&i).is_ok() {
                details.lines.push(format!(
                    "active corner[{i}] {coords}  objective={}  lambda={}",
                    response.objective, report.lambda[i]
                ));
            }
        }
        details.fields.extend([
            (
                "active_objective_corners".into(),
                array(&report.active_objective_corners),
            ),
            ("adjoint_evals".into(), report.adjoint_evals.to_string()),
            ("adjoint_pruning_ratio".into(), pruned.to_string()),
            (
                "complementarity_residual".into(),
                report.complementarity_residual.to_string(),
            ),
            ("corner_evals".into(), report.corner_evals.to_string()),
            ("corners".into(), array(rows)),
            ("corners_total".into(), report.corners_total.to_string()),
            ("iterations".into(), report.iterations.to_string()),
            (
                "kkt_stationarity_residual".into(),
                report.kkt_stationarity_residual.to_string(),
            ),
        ]);
        // Convert the signed margins back to the user's units before
        // computing the largest reported violation.
        let mut violation = 0_f64;
        let margins = limits
            .iter()
            .enumerate()
            .map(|(j, l)| {
                let margin = report
                    .responses
                    .iter()
                    .map(|row| -row.constraints[j])
                    .fold(f64::INFINITY, f64::min)
                    * unit(l);
                violation = violation.max(-margin);
                // Grade in the same units as the feasibility certificate.
                // Keep the unrounded margin and violation in the report.
                details
                    .margin_tolerances
                    .insert(l.label.clone(), config.tol * unit(l));
                (l.label.clone(), margin)
            })
            .collect();
        details
            .fields
            .insert("max_constraint_violation".into(), violation.to_string());
        Ok(Solution {
            x: report.x,
            initial_objective: report.initial_t,
            objective: report.t,
            responses: BTreeMap::new(),
            margins,
            evaluations: report.corner_evals / report.corners_total,
            circuit_evaluations: report.corner_evals + report.adjoint_evals,
            converged: true,
            details,
        })
    }

    // Scale the objective once in unit-box coordinates. A continuous
    // penalty lets SQP approach a binding response from either side.
    fn merit(
        &self,
        y: &[f64],
        dy: &[Vec<f64>],
        scale: &mut Option<f64>,
        limit_units: &[f64],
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
        const WEIGHT: f64 = 4.;
        let mut projected = y.to_vec();
        let mut slopes = vec![1.; y.len()];
        let mut violation = 0.;
        let mut normal = vec![0.; self.variables.len()];
        for (limit, &unit) in self.spec.limits.iter().zip(limit_units) {
            // Keep the hinge resolvable when subtracting a large offset,
            // but no wider than one SQP tolerance on the new scale.
            let width = (1e-8 * (limit.bound.abs() / unit)).clamp(1e-8, 1e-6);
            let margin = limit.margin(y) / unit;
            if margin >= width {
                continue;
            }
            let slope = (1. - margin / width).min(1.);
            let correction = (-margin).max(0.) + 0.5 * width * slope * slope;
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
        mut optimizer: DesignOptimizer,
        budget: usize,
    ) -> Result<Solution> {
        struct Observation {
            x: Vec<f64>,
            y: Vec<f64>,
            objective: f64,
        }
        let limits = &self.spec.limits;
        let feasible = |o: &Observation| limits.iter().all(|l| l.margin(&o.y) >= 0.);
        let mut limit_units: Vec<_> = limits
            .iter()
            .map(|l| if l.bound == 0. { 1. } else { l.bound.abs() })
            .collect();
        let mut observations = Vec::new();
        let mut scale = None;
        let bounds = vec![[0., 1.]; initial.len()];
        let mut start = initial.to_vec();
        let mut retries = 0;
        let mut evaluations = 0;
        let mut circuit_evaluations = 0;
        let (candidate, converged, alternatives) = loop {
            let before = observations.len();
            let mut evaluate = |unit: &[f64]| {
                let x = self.physical(unit);
                let (y, dy) = self.measure(&x)?;
                let (objective, score) = self.merit(&y, &dy, &mut scale, &limit_units)?;
                observations.push(Observation { x, y, objective });
                Ok(score)
            };
            let mut report = optimizer.optimize_with_budget(
                &start,
                &bounds,
                OptimizeTarget::Minimize(&mut evaluate),
                budget - evaluations,
            )?;
            evaluations += report.evaluations;
            circuit_evaluations += report.circuit_evaluations;

            // A steep initial slope can shrink the gradient below the absolute
            // tolerance even when the merit is still above it. In local units,
            // allow sqrt(tol) for the residual above that threshold and tol below.
            // Also accept a linearized distance to zero merit within one design
            // tolerance (as for a nearly exact squared target).
            let tol = optimizer.local.tolerance;
            let mut remaining = budget - evaluations;
            let mut merit_unit = 1.;
            while report.converged {
                let best = &report.best;
                let local = response_scale(best.objective, &best.gradient);
                if (local > tol && best.kkt_residual <= tol.sqrt() * local)
                    || best.kkt_residual <= tol * local
                    || best.objective.abs() <= tol * local
                {
                    break;
                }
                if remaining == 0 {
                    report.converged = false;
                    break;
                }
                // Restart only SQP. The incumbent is in the last pass's units,
                // while new evaluations still use the original merit scale.
                optimizer.global.initial_points = 0;
                optimizer.global.ei_points = 0;
                merit_unit *= local;
                let mut cached = Some(Objective {
                    value: best.objective,
                    gradient: best.gradient.clone(),
                });
                let mut refine = |unit: &[f64]| {
                    let (mut score, divisor) = match cached.take() {
                        Some(score) => (score, local),
                        None => (evaluate(unit)?, merit_unit),
                    };
                    score.value /= divisor;
                    for g in &mut score.gradient {
                        *g /= divisor;
                    }
                    Ok(score)
                };
                report = optimizer.optimize_with_budget(
                    &best.design,
                    &bounds,
                    OptimizeTarget::Minimize(&mut refine),
                    remaining + 1,
                )?;
                // The first evaluation reuses the incumbent without a solve.
                if report.evaluations == 1 {
                    break;
                }
                remaining -= report.evaluations - 1;
                evaluations += report.evaluations - 1;
                circuit_evaluations += report.circuit_evaluations - 1;
            }

            let x = self.physical(&report.best.design);
            let candidate = observations[before..]
                .iter()
                .rev()
                .find(|o| o.x == x)
                .ok_or("no evaluated design")?;
            if feasible(candidate) {
                break (candidate, report.converged, &observations[..before]);
            }
            // A large DC offset can make even a binding violation cheap.
            // Increase only the violated penalties, using the observed gap
            // as a response scale. Restart SQP so no model or line search
            // compares different merit functions. Bound retries even when
            // the caller supplies no budget and the limits are impossible.
            if evaluations == budget || retries == 6 {
                break (candidate, false, &observations[..]);
            }
            for (limit, unit) in limits.iter().zip(&mut limit_units) {
                let gap = -limit.margin(&candidate.y);
                if gap > 0. {
                    *unit = (0.1 * unit.min(gap)).max(f64::MIN_POSITIVE);
                }
            }
            start = report.best.design;
            optimizer.global.initial_points = 0;
            optimizer.global.ei_points = 0;
            retries += 1;
        };
        // Merit values from different attempts are incomparable. Only the
        // final candidate can carry the last attempt's convergence result.
        let earlier = alternatives
            .iter()
            .filter(|o| feasible(o))
            .min_by(|a, b| a.objective.total_cmp(&b.objective));
        let (best, converged) = match earlier {
            Some(o) if !feasible(candidate) || o.objective < candidate.objective => (o, false),
            _ => (candidate, converged),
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
            evaluations,
            circuit_evaluations,
            converged,
            details: Details::default(),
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
        if outcome::json() {
            circuit_scope(&mut outcome::report());
        }
        let warn = |code: &str, message: &str| {
            if outcome::json() {
                outcome::report().diagnostic(code, "warning", message);
            } else if outcome::active() {
                eprintln!("warning: {message}");
            }
        };
        if draws.len() > MAX_CORNER_DIMENSION {
            warn(
                "MPP_CORNERS_SKIPPED",
                &format!(
                    "Skipped MPP corner probes for {} random parameters (maximum {MAX_CORNER_DIMENSION}). Axis probes may miss joint failures.",
                    draws.len()
                ),
            );
        }
        let config = MppConfig {
            start_radius: target,
            workers: optimizer.global.workers,
            ..Default::default()
        };
        let limit_states = |u: &[f64], unit: &[f64]| {
            let mut x = self.physical(unit);
            for (&z, &(i, s)) in u.iter().zip(draws) {
                x[i] += s * z;
            }
            let (y, dy) = self.measure(&x)?;
            Ok(self
                .spec
                .limits
                .iter()
                .map(|limit| {
                    let mut state = limit.sigma_state(&y, &dy, draws);
                    state.grad_p = self.scaled(&state.grad_p);
                    state
                })
                .collect())
        };
        let warn_unsearched = |limit: &Limit| {
            warn(
                "UNSEARCHED_MPP_LIMIT",
                &format!(
                    "No failure boundary found for {}. All evaluated points were safe. Check yield with importance sampling.",
                    limit.label
                ),
            );
        };
        let r = match optimizer.optimize_with_budget(
            initial,
            &vec![[0., 1.]; initial.len()],
            OptimizeTarget::SixSigmaLimits {
                dimension: draws.len(),
                config: &config,
                limit_states: &limit_states,
            },
            budget,
        ) {
            Err(AmsError::ProtocolViolation(message)) if message == NO_MPP_BOUNDARY => {
                for limit in &self.spec.limits {
                    warn_unsearched(limit);
                }
                return Err(Exit::Inconclusive.error("No failure boundary found for any limit"));
            }
            result => result?,
        };
        if let Some(mpp) = &r.best.mpp {
            for &i in &mpp.unsearched_limits {
                warn_unsearched(&self.spec.limits[i]);
            }
            if !mpp.subgradient_bundle.is_empty() {
                warn(
                    "MULTI_MPP",
                    "Competing failure modes. Check yield with importance sampling.",
                );
            } else if mpp.skipped_flat_start {
                warn(
                    "FLAT_MPP_START",
                    "A flat slope prevented an MPP start. Check yield with importance sampling.",
                );
            }
            if mpp.stalled_probe {
                warn(
                    "STALLED_MPP_PROBE",
                    "An MPP search from a safe corner or sphere probe stalled. Check yield with importance sampling.",
                );
            }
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
            details: Details::default(),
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
            point.remove("temper");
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
            details: Details::default(),
        })
    }
}

fn array<T: std::fmt::Display>(items: impl IntoIterator<Item = T>) -> String {
    let rows = items.into_iter().map(|v| v.to_string()).collect::<Vec<_>>();
    format!("[{}]", rows.join(","))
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
            let tolerance = self
                .details
                .margin_tolerances
                .get(name)
                .copied()
                .unwrap_or(0.);
            let mut check = outcome::Check::new(
                name,
                "opt",
                if margin >= -tolerance {
                    Exit::Ok
                } else {
                    Exit::Fail
                },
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
        let mut fields = BTreeMap::from([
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
        fields.extend(self.details.fields);
        let digest = hex(&sha256_bytes(object(&fields).as_bytes()));
        if outcome::json() {
            let mut report = outcome::report();
            if !self.converged {
                report.diagnostic(
                    "OPT_NOT_CONVERGED",
                    "warning",
                    "Optimization stopped before convergence. The reported design is the best observed.",
                );
            }
            circuit_scope(&mut report);
            report.fields.extend(fields);
            report.fields.insert("sha256".into(), quoted(&digest));
        } else {
            writeln!(
                out,
                "opt {method}  objective={}  initial={}  converged={}",
                self.objective, self.initial_objective, self.converged
            )?;
            for line in self.details.lines {
                writeln!(out, "{line}")?;
            }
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
fn pareto_constraint_scaling_checks_values_and_derivatives() {
    let scaled = |value, derivative, scale| {
        let mut plane = Metric {
            value,
            gradient: vec![derivative],
        };
        normalize_pareto_constraint(&mut plane, scale).map(|()| plane)
    };
    assert_eq!(response_scale(0., &[0.]), 1.);
    for scale in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(scaled(0., 0., scale).is_err());
    }
    let tiny = f64::from_bits(1);
    for (x, scale) in [(1., tiny), (tiny, 2.)] {
        assert!(scaled(x, 0., scale).is_err());
        assert!(scaled(0., x, scale).is_err());
    }
    let plane = scaled(tiny, -tiny, tiny).unwrap();
    assert_eq!(plane.value, 1.);
    assert_eq!(plane.gradient, [-1.]);
}

#[test]
fn sigma_state_scales_each_limit_and_its_tangent_in_draw_space() -> Result<()> {
    // The middle design parameter is not random. The two independent
    // contributions to the timing spread are 3 ps and 4 ps, giving 5 ps.
    let spec = Spec::parse("v(delay)<=80p;v(gain)>=10", true)?;
    let draws = vec![(0, 0.5), (2, 2.)];
    let dy = [vec![6e-12, 5e-12, 2e-12], vec![0., 100., 1.]];
    let y = [60e-12, 20.];
    let gain = spec.limits[1].sigma_state(&y, &dy, &draws);
    assert_eq!(gain.g, 10.);
    assert_eq!(gain.grad_u, [0., 2.]);
    assert_eq!(gain.grad_p, [0., 100., 1.]);

    let delay = spec.limits[0].sigma_state(&y, &dy, &draws);
    let sigma = delay.grad_u[0].hypot(delay.grad_u[1]);
    assert!((delay.g / sigma - 4.).abs() < 1e-12);
    assert!((delay.grad_u[0] / sigma + 0.6).abs() < 1e-12);
    assert!((delay.grad_u[1] / sigma + 0.8).abs() < 1e-12);
    assert!((delay.grad_p[1] / sigma + 1.).abs() < 1e-12);
    Ok(())
}

#[test]
fn sigma_state_only_skips_strictly_safe_flat_limits() -> Result<()> {
    let spec = Spec::parse("v(out)>=1;i(vm)<=1m", true)?;
    let draws = vec![(0, 0.125)];
    let dy = [vec![1.], vec![0.]];
    let run = |current: f64| {
        DesignOptimizer::default().optimize_with_budget(
            &[1.625],
            &[[1., 2.]],
            OptimizeTarget::SixSigmaLimits {
                dimension: 1,
                config: &MppConfig::default(),
                limit_states: &|u, p| {
                    let y = [p[0] + draws[0].1 * u[0], current];
                    Ok(spec
                        .limits
                        .iter()
                        .map(|l| l.sigma_state(&y, &dy, &draws))
                        .collect())
                },
            },
            1,
        )
    };
    assert_eq!(run(0.)?.best.objective, 5.);
    for current in [0.001, 0.002, f64::NAN] {
        assert!(run(current).is_err());
    }
    Ok(())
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
            details: Details::default(),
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
