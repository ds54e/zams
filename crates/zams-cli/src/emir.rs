//! Original-segment EM limits and Joule heating.
#[path = "emir_pdn.rs"]
mod pdn;

use crate::analysis::campaign::study::nominal_power_point;
use crate::{deck::LoadedDeck, json_number as num, quoted, Result};
use std::io::Write as _;
use std::sync::Arc;
use std::{collections::BTreeMap, fmt::Write, path::Path, process::ExitCode};
use zams_cli::json_envelope::Status;
use zams_solve::emir::amg::Solution;
use zams_solve::{emir::amg, linear::Backend, Circuit, Config, DenseStep, Method, GAMMA, GROUND};

#[path = "emir_sens.rs"]
mod sens;

type Flags = BTreeMap<String, String>;
type Limits = BTreeMap<String, [Option<f64>; 3]>;

fn finite_positive(x: f64) -> bool {
    x.is_finite() && x > 0.
}

pub(super) fn parse_limits(src: &str) -> Result<Limits> {
    let mut limits = Limits::new();
    let mut layer = None;
    for (line_no, line) in crate::config_lines(src) {
        let bad = || format!("invalid or duplicate EM limit at line {line_no}");
        if let Some(name) = line.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
            let name = name.trim().to_ascii_lowercase();
            if name.is_empty()
                || !name
                    .bytes()
                    .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'-' | b'.'))
                || limits.insert(name.clone(), [None; 3]).is_some()
            {
                return Err(bad().into());
            }
            layer = Some(name);
            continue;
        }
        let (key, value) = line.split_once('=').ok_or_else(bad)?;
        let axis = ["avg", "rms", "peak"]
            .iter()
            .position(|&s| s == key.trim())
            .ok_or_else(bad)?;
        let rule = layer
            .as_ref()
            .and_then(|name| limits.get_mut(name))
            .ok_or_else(bad)?;
        let slot = &mut rule[axis];
        let field = value
            .trim()
            .strip_prefix('"')
            .and_then(|s| s.strip_suffix('"'))
            .ok_or_else(bad)?;
        let mut words = field.split_whitespace();
        let number = words
            .next()
            .ok_or_else(bad)?
            .parse::<f64>()
            .map_err(|_| bad())?;
        let scale = match words.next() {
            Some("A/um") => 1e6,
            Some("mA/um") => 1e3,
            Some("A/m") => 1.,
            _ => return Err(bad().into()),
        };
        let limit = number * scale;
        if slot.is_some() || !finite_positive(limit) || words.next().is_some() {
            return Err(bad().into());
        }
        *slot = Some(limit);
    }
    // A partial rule can still prove an excess. An explicitly empty rule
    // supplies no check at all and is usually a configuration error.
    if limits.is_empty() {
        return Err("empty EM limits file".into());
    }
    if let Some((name, _)) = limits
        .iter()
        .find(|(_, rule)| rule.iter().all(Option::is_none))
    {
        return Err(format!("empty EM limits for layer {name}").into());
    }
    Ok(limits)
}

fn combine(a: Status, b: Status) -> Status {
    match (a, b) {
        (Status::Fail, _) | (_, Status::Fail) => Status::Fail,
        (Status::Pass, Status::Pass) => Status::Pass,
        (Status::Inconclusive, _) | (_, Status::Inconclusive) => Status::Inconclusive,
        _ => Status::Unknown,
    }
}
#[cfg(test)]
fn verdict(currents: [Option<f64>; 3], limits: [Option<f64>; 3], resolved: bool) -> Status {
    interval_verdict(currents, limits, resolved, [0.; 3])
}
fn current_verdict(i: f64, limit: f64, delta: f64) -> Status {
    if !i.is_finite() || !finite_positive(limit) {
        Status::Unknown
    } else if i.abs() - delta > limit {
        Status::Fail
    } else if i.abs() + delta <= limit {
        Status::Pass
    } else {
        Status::Inconclusive
    }
}
fn interval_verdict(
    currents: [Option<f64>; 3],
    limits: [Option<f64>; 3],
    resolved: bool,
    uncertainty: [f64; 3],
) -> Status {
    let start = if resolved {
        Status::Pass
    } else {
        Status::Unknown
    };
    currents
        .into_iter()
        .zip(limits)
        .zip(uncertainty)
        .fold(start, |status, (pair, delta)| {
            combine(
                status,
                match pair {
                    (Some(i), Some(l)) => current_verdict(i, l, delta),
                    _ => Status::Unknown,
                },
            )
        })
}
fn audit(c: &zams_solve::Circuit) -> Result<(Status, String)> {
    let mut rows = Vec::new();
    let mut status = Status::Pass;
    for a in c
        .thermal_audit(&Backend::Auto)
        .map_err(crate::outcome::execution)?
    {
        status = combine(
            status,
            match (a.status, a.balanced()) {
                (zams_solve::ThermalStatus::Modeled, Some(true)) => Status::Pass,
                (zams_solve::ThermalStatus::Modeled, Some(false)) => Status::Fail,
                _ => Status::Unknown,
            },
        );
        rows.push(format!(r#"{{"instance":{},"status":"{}","delta_t_k":{},"p_elec_w":{},"p_therm_w":{},"balanced":{}}}"#,quoted(&a.instance),a.status.label(),num(a.delta_t),num(a.electrical_w),num(a.thermal_w),a.balanced().map_or_else(||"null".into(),|b|b.to_string())));
    }
    if rows.is_empty() {
        status = Status::Unknown;
    }
    Ok((status, format!(r#""thermal":[{}]"#, rows.join(","))))
}

fn amg_finite(value: f64, field: &str) -> Result<f64> {
    if !value.is_finite() {
        return Err(crate::Exit::Exec.error(format!("--solver amg: non-finite {field}")));
    }
    Ok(value)
}

fn amg_norm(values: &[f64]) -> Result<f64> {
    let mut norm = 0_f64;
    for &v in values {
        norm = norm.max(amg_finite(v, "norm input")?.abs());
    }
    Ok(norm)
}

fn check_amg_solution(x: &amg::Solution, options: amg::Options) -> Result<()> {
    if x.voltage.iter().any(|v| !v.is_finite()) {
        return Err(crate::Exit::Exec.error("--solver amg: non-finite voltage"));
    }
    let residual = amg_finite(x.relative_residual, "relative residual")?;
    let kcl = amg_finite(x.relative_kcl, "relative KCL error")?;
    if !(0.0..=options.tol_r).contains(&residual) || !(0.0..=options.tol_i).contains(&kcl) {
        return Err(crate::Exit::Exec.error("--solver amg: unconverged grid solution"));
    }
    Ok(())
}

fn amg_step_error(config: &Config, first: &[f64], stage: &[f64], last: &[f64]) -> Result<f64> {
    // All three voltages passed check_amg_solution. The arithmetic can
    // still overflow even with finite operands.
    let mut error = 0_f64;
    for ((&a, &m), &b) in first.iter().zip(stage).zip(last) {
        let tol = amg_finite(
            config.atol + config.rtol * a.abs().max(b.abs()),
            "step tolerance",
        )?;
        let defect = ((m - a) - GAMMA * (b - a)).abs() / tol;
        error = error.max(amg_finite(defect, "step error")?);
    }
    Ok(error)
}

fn waveform_index(args: &[String]) -> Option<usize> {
    args.iter()
        .position(|s| matches!(s.as_str(), "pwl" | "pulse" | "sin" | "exp" | "am" | "sffm"))
}

fn check_amg_source(
    e: &zams_solve::SpiceElement,
    c: &Circuit,
    transient: bool,
    rate: &mut f64,
) -> Result<()> {
    let name = &e.name;
    let invalid = || format!("AMG needs finite positive current levels on {name}");
    let bias = c
        .source_bias(name, 0., false)
        .filter(|&v| finite_positive(v))
        .ok_or_else(invalid)?;
    if !transient {
        return Ok(());
    }
    // A vertical edge needs a separate fixed-charge projection.
    let unsupported = || format!("unsupported AMG waveform on {name}. Use --solver direct");
    match waveform_index(&e.args).map(|i| (e.args[i].as_str(), &e.args[i + 1..])) {
        Some(("pwl", _)) => {
            let Some(zams_solve::Source::Pwl(points)) = e.pwl()? else {
                return Err(unsupported().into());
            };
            if points.windows(2).any(|w| w[0].0 >= w[1].0) {
                return Err(unsupported().into());
            }
            if points.iter().any(|&(_, v)| !finite_positive(v)) {
                return Err(invalid().into());
            }
        }
        Some((kind @ ("pulse" | "sin"), [lo, hi, timing @ ..])) => {
            let lo = crate::expr::scalar(lo)?;
            let hi = crate::expr::scalar(hi)?;
            if !finite_positive(lo) || !finite_positive(hi) {
                return Err(invalid().into());
            }
            if kind == "sin" {
                // Offset minus amplitude must stay positive for the whole trace.
                if lo <= hi {
                    return Err(invalid().into());
                }
                if let Some(damping) = timing.get(2) {
                    let damping = crate::expr::scalar(damping)?;
                    if !(damping.is_finite() && damping >= 0.) {
                        return Err(
                            format!("AMG needs finite nonnegative SIN damping on {name}").into(),
                        );
                    }
                    *rate = rate.max(damping);
                }
            }
        }
        Some(_) => return Err(unsupported().into()),
        None => (),
    }
    // Opposing jumps can cancel in the assembled injection.
    if c.source_bias(name, 0., true) != Some(bias) {
        return Err(
            format!("AMG needs a continuous start from DC on {name}. Use --solver direct").into(),
        );
    }
    Ok(())
}

struct SelfHeating {
    tcr: f64,
    rth: f64,
    limit: f64,
    samples: Vec<(f64, Solution)>,
}

impl SelfHeating {
    const CAPACITY: f64 = 1e-9;

    fn parse(flags: &Flags) -> Result<Option<Self>> {
        let enabled = flags.contains_key("--self-heating");
        let option = ["--self-heating", "--tcr", "--rth-ambient", "--max-delta-t"];
        let Some(key) = option.into_iter().find(|k| flags.contains_key(*k)) else {
            return Ok(None);
        };
        let usage = crate::Exit::Usage;
        let amg = flags.get("--solver").is_some_and(|s| s == "amg");
        if !amg && !flags.contains_key("--sens") || flags.contains_key("--thermal-audit") {
            return Err(usage.error(format!(
                "{key} requires --solver amg without --thermal-audit"
            )));
        }
        if !enabled {
            return Err(usage.error(format!("{key} requires --self-heating")));
        }
        let input = |key: &str, default| {
            flags.get(key).map_or(Ok(default), |s| {
                crate::number(key, s).map_err(|e| usage.error(e))
            })
        };
        let tcr = input("--tcr", 0.0039)?;
        let rth = input("--rth-ambient", 100.)?;
        let limit = input("--max-delta-t", 10.)?;
        if !tcr.is_finite() || tcr < 0. {
            return Err(usage.error("--tcr requires a finite nonnegative coefficient"));
        }
        if !finite_positive(rth) || !finite_positive(rth.recip()) {
            return Err(usage.error("--rth-ambient must give finite positive R and 1/R"));
        }
        if !finite_positive(limit) {
            return Err(usage.error("--max-delta-t requires a finite positive temperature rise"));
        }
        Ok(Some(Self {
            tcr,
            rth,
            limit,
            samples: Vec::new(),
        }))
    }

    // Use the same signed extraction-order currents for the forward check
    // and its adjoint, including the actual TR-BDF2 stage solves.
    fn sample(
        &mut self,
        time: f64,
        x: &[f64],
        traces: &[zams_solve::emir::WireTrace],
        pad: zams_solve::Node,
    ) {
        self.samples.push((
            time,
            Solution {
                voltage: Vec::new(),
                currents: traces.iter().map(|t| t.dc(x, pad).0).collect(),
                iterations: 0,
                relative_residual: 0.,
                relative_kcl: 0.,
            },
        ));
    }

    fn solve(
        &mut self,
        resistances: impl Iterator<Item = f64>,
        tile_k: f64,
        workers: usize,
    ) -> Result<amg::EmirSelfHeatingReport> {
        let wires: Vec<_> = resistances
            .enumerate()
            .map(|(branch_id, r0_ohm)| amg::EmirWire {
                branch_id,
                r0_ohm,
                alpha_r: self.tcr,
                max_delta_t_k: self.limit,
                // Only grade temperature here. The CLI grades width-based EM
                // limits separately with dense moments and uncertainty bounds.
                area_m2: 1.,
                j_avg_limit: f64::MAX,
                j_rms_limit: f64::MAX,
                j_peak_limit: f64::MAX,
            })
            .collect();
        let transient = self.samples.len() > 1;
        if let [(_, dc)] = self.samples.as_slice() {
            // A constant trace over a unit interval has the DC mean square.
            let end = Solution {
                voltage: Vec::new(),
                currents: dc.currents.clone(),
                ..*dc
            };
            self.samples.push((1., end));
        }
        let ambient = u32::try_from(wires.len())?;
        let shunt = zams_solve::ticer::Branch {
            g: self.rth.recip(),
            c: if transient { Self::CAPACITY } else { 0. },
        };
        let thermal: Vec<_> = (0..ambient).map(|i| (i, ambient, shunt)).collect();
        let report = amg::analyze_emir_self_heating_from_dc(
            &wires,
            &self.samples,
            &thermal,
            tile_k,
            workers,
        )
        .map_err(|e| crate::Exit::Exec.error(format!("--self-heating: {e}")))?;
        // Validate finite values even for the no-feedback bounds on runaway wires.
        thermal_maxima(&report.branches, wires.len())?;
        Ok(report)
    }
}

fn confirmed_runaway(b: &amg::EmirBranchReport, rise_error: f64) -> bool {
    // Failed refinement leaves step and RMS feedback unresolved. The
    // initial DC pivot depends only on the operating point.
    b.initial_dc_runaway || (b.thermal_runaway && rise_error.is_finite())
}

fn thermal_rise(b: &amg::EmirBranchReport) -> f64 {
    b.delta_t_k.max(b.transient_peak_k.unwrap_or(0.))
}

fn thermal_maxima(
    branches: &[amg::EmirBranchReport],
    wire_count: usize,
) -> Result<(f64, Option<f64>)> {
    if branches.is_empty() || branches.len() != wire_count {
        return Err(
            crate::Exit::Exec.error("--self-heating: branch count does not match extraction")
        );
    }
    let mut steady = 0_f64;
    let mut peak: Option<f64> = None;
    for b in branches {
        let steady_rise_k = amg_finite(b.delta_t_k, "steady temperature rise")?;
        amg_finite(b.utilization[3], "thermal utilization")?;
        if let Some(t) = b.transient_peak_k {
            let t = amg_finite(t, "transient temperature peak")?;
            peak = Some(peak.map_or(t, |p| p.max(t)));
        }
        steady = steady.max(steady_rise_k);
    }
    Ok((steady, peak))
}

fn thermal_branch(
    report: &amg::EmirSelfHeatingReport,
    idx: usize,
) -> Result<&amg::EmirBranchReport> {
    report
        .branches
        .get(idx)
        .filter(|b| b.branch_id == idx)
        .ok_or_else(|| {
            crate::Exit::Exec.error(format!(
                "--self-heating: no matching branch for segment {idx}"
            ))
        })
}

struct Grid {
    solver: amg::SaAmg<'static>,
    source_rate: f64,
    cycles: usize,
    residual: f64,
}

impl Grid {
    fn new(deck: &LoadedDeck, c: &Circuit, workers: usize) -> Result<Self> {
        // Certify every component at alpha=0, even for transient runs.
        let solver = c.emir_amg(0., workers).map_err(|e| {
            format!("--solver amg requires a grounded linear RC grid with independent current sources. Connect pads through resistors to 0 in rail-relative coordinates or use --solver direct ({e})")
        })?;
        if !deck.extra.is_empty() {
            return Err("--solver amg requires a grounded linear RC grid with independent current sources. Use --solver direct".into());
        }
        if c.fixed_capacitors()
            .iter()
            .any(|&(_, _, v)| !finite_positive(v))
        {
            return Err("AMG needs finite positive capacitances".into());
        }
        let mut source_rate = amg_finite(c.max_source_frequency(), "source frequency")?;
        for e in deck.elements() {
            match (e.kind, e.args.as_slice()) {
                // Zero capacitors can disappear during stamping.
                ('r' | 'c', [v]) if !deck.models.contains_key(v) => {
                    if !finite_positive(crate::expr::scalar(v)?) {
                        return Err(
                            format!("AMG needs a finite positive value for {}", e.name).into()
                        );
                    }
                }
                ('i', _) => check_amg_source(e, c, deck.tran.is_some(), &mut source_rate)?,
                _ => (),
            }
        }
        Ok(Self {
            solver,
            source_rate,
            cycles: 0,
            residual: 0.,
        })
    }

    fn solve(&mut self, alpha: f64, b: &[f64], history: &[f64], target_r: f64) -> Result<Solution> {
        // Keep the tight iteration target. Even when every row is at
        // roundoff, cap the true residual at the current-balance tolerance.
        let options = amg::Options {
            tol_r: amg::Options::default().tol_i,
            ..Default::default()
        };
        let x = self
            .solver
            .update_alpha(alpha)
            .and_then(|_| {
                self.solver
                    .solve_with_roundoff(b, history, options, target_r)
            })
            .map_err(|e| {
                crate::Exit::Exec.error(format!(
                    "--solver amg: {e}. Check grounding and conditioning or use --solver direct"
                ))
            })?;
        check_amg_solution(&x, options)?;
        self.cycles += x.iterations;
        self.residual = self.residual.max(x.relative_residual);
        Ok(x)
    }

    fn dc(&mut self, c: &Circuit, transient: bool) -> Result<Vec<f64>> {
        // The DC bias can differ from the outgoing waveform at t=0.
        let mut zero = c.initial();
        zero.fill(0.);
        let mut b = c.dc_residual(0., &zero)?;
        b.iter_mut().for_each(|i| *i = -*i);
        if transient && b != c.emir_injection(0.)? {
            return Err("AMG needs a continuous start from DC. Use --solver direct".into());
        }
        let x = self.solve(0., &b, &zero, 1e-12)?;
        Ok(x.voltage)
    }

    fn step(
        &mut self,
        c: &Circuit,
        config: &Config,
        start: f64,
        stop: f64,
        first: &Arc<[f64]>,
        dt: &mut f64,
    ) -> Result<DenseStep> {
        let limit = c.emir_amg_step_limit(start, stop, *dt);
        let charge = amg_norm(&c.charges(first)?)?;
        let flow = c.flow(start, first)?;
        loop {
            let mut end = (start + *dt).min(limit);
            if limit - end <= 8. * f64::EPSILON * limit {
                end = limit;
            } else if limit - end < 0.5 * *dt {
                // Split the remainder evenly. A tiny tail at a source
                // corner would lose the capacitor current to cancellation.
                end = start + 0.5 * (limit - start);
            }
            let h = end - start;
            let tm = start + GAMMA * h;
            if !(start < tm && tm < end) {
                return Err("unresolvable AMG time step. Check source breakpoints".into());
            }
            // Both TR-BDF2 stages use G + alpha C. Keep absolute
            // voltages so AMG certifies KCL on the physical branches.
            let alpha = amg_finite(2. / (GAMMA * h), "stage coefficient")?;
            let mut history: Vec<_> = first.iter().map(|v| -alpha * v).collect();
            let mut rhs = c.emir_injection(tm)?;
            for (i, f) in rhs.iter_mut().zip(&flow) {
                *i -= f; // C v'(start) = injection - G v(start)
            }
            // Tighten the residual when capacitor history dominates the RHS.
            let forcing = amg_norm(&rhs)?;
            let scale = amg_finite(alpha * charge, "history norm")?;
            let tol = if forcing < scale {
                (1e-12 * (forcing / scale)).max(1e-14)
            } else {
                1e-12
            };
            let stage = self.solve(alpha, &rhs, &history, tol)?;
            let weight = 1. / (GAMMA * (2. - GAMMA));
            for ((q, &v), &m) in history.iter_mut().zip(first.iter()).zip(&stage.voltage) {
                *q = -alpha * (v + weight * (m - v));
            }
            let last = self.solve(alpha, &c.emir_injection(end)?, &history, tol)?;
            // Resolve curvature before using the dense polynomial for EM.
            let error = amg_step_error(config, first, &stage.voltage, &last.voltage)?;
            if error > 1. {
                *dt = 0.5 * h;
                if *dt < config.min_step {
                    return Err("AMG step below minimum. Check RC and source times".into());
                }
                continue;
            }
            if error < 0.125 {
                *dt = (2. * h).min(config.max_step);
            }
            return Ok(DenseStep {
                start,
                end,
                first: first.clone(),
                middle: GAMMA,
                stage: stage.voltage,
                last: last.voltage.into(),
                method: Method::TrBdf2,
            });
        }
    }
}

fn analyze(
    flags: &Flags,
    budget: usize,
    unresolved: &mut usize,
    mut heating: Option<SelfHeating>,
) -> Result<(Status, String)> {
    let pdn = pdn::Solver::select(flags)?;
    let workers = pdn::solver_workers(flags, budget);
    let path = Path::new(
        flags
            .get("--netlist")
            .ok_or_else(|| crate::Exit::Usage.error("missing --netlist"))?,
    );
    if !flags.contains_key("--parasitics")
        && (!flags.contains_key("--thermal-audit")
            || [
                "--limits",
                "--pad",
                "--ground",
                "--rth-wire",
                "--tile-k",
                "--tc1",
                "--reduction",
                "--peak-basis",
            ]
            .iter()
            .any(|&key| flags.contains_key(key)))
    {
        return Err(
            crate::Exit::Usage.error("wire checks require --parasitics FILE (SPEF or DSPF)")
        );
    }
    if flags.get("--reduction").is_some_and(|s| s != "none") {
        return Err(crate::Exit::Usage.error("EM requires --reduction none"));
    }
    let use_amg = flags.get("--solver").is_some_and(|s| s == "amg");
    if use_amg && flags.contains_key("--thermal-audit") {
        return Err(crate::Exit::Usage.error("--thermal-audit requires auto or direct"));
    }
    // A standalone thermal audit uses the nominal operating point, even
    // when the deck also declares a Spectre DC parameter sweep. Wire
    // checks need both the explicit bias and the transient waveform.
    let mut inputs = if flags.contains_key("--parasitics") {
        crate::deck::load_mixed_inputs(path, flags)?
    } else {
        crate::deck::load_inputs(path, flags, false, Some("op"))?
    };
    if let Some(tables) = &inputs.0.pending_tables {
        let analysis = if tables.tran {
            "tran"
        } else if tables.deferred_tran {
            // A conditional or included transient can be inactive. Resolve
            // it at nominal bias before deciding whether DC owns the row.
            crate::rows::Tables::discover(&mut inputs.0, &[".dc"], |cards| {
                let plan = crate::deck::DeckPlan::new(cards, flags, inputs.1.clone())?;
                let deck = plan.nominal_point(0, &plan.models)?;
                Ok(if deck.tran.is_some() { "tran" } else { "dc" })
            })?
        } else {
            "dc"
        };
        inputs.0.select_table(analysis)?;
    }
    let deck = nominal_power_point(&mut inputs, flags)?;
    let input = |key: &str| flags.get(key).map(|s| crate::number(key, s)).transpose();
    let rth = input("--rth-wire")?;
    let tile = input("--tile-k")?.unwrap_or(0.);
    if !tile.is_finite() || tile < 0. {
        return Err("--tile-k must be a nonnegative temperature rise above ambient".into());
    }
    let tc = input("--tc1")?.unwrap_or(0.);
    if rth.is_some_and(|v| v <= 0.) || !(1. + tc * tile).is_finite() || 1. + tc * tile <= 0. {
        return Err("invalid wire thermal parameters".into());
    }
    let mut builder = deck.builder()?;
    builder.probe_stiff_links();
    builder.wire_tc1(tc)?;
    let mut c = deck.finish_circuit(builder)?;
    let thermal_limit = heating.as_ref().map(|h| h.limit);
    let mut adjoint = if flags.contains_key("--sens") {
        Some(sens::Analysis::new(&deck, &c, budget)?)
    } else {
        None
    };
    // Independent adjoint outputs share each serial factorization.
    let workers = if adjoint.is_some() { 1 } else { workers };
    c.set_osdi_workers(workers);
    let mut grid = use_amg.then(|| Grid::new(&deck, &c, workers)).transpose()?;
    let resistances = deck.resistances(&c)?;
    resistances.check_implicit_dc(&c)?;
    // Publish the binding checks and carry their verdict into the standalone
    // EM/IR envelope as well. A passing wire or thermal audit cannot clear it.
    let mut status = match crate::soa::assess(&deck, crate::soa::Scope::Point(0))? {
        Some((true, _)) => Status::Fail,
        Some((false, _)) => Status::Inconclusive,
        None => Status::Pass,
    };
    let mut out = String::from("{");
    if flags.contains_key("--thermal-audit") {
        let (s, rows) = audit(&c)?;
        status = combine(status, s);
        out.push_str(&rows);
        if deck.parasitics.is_none() {
            out.push('}');
            return Ok((status, out));
        }
        out.push(',');
    }
    let rc = deck.parasitics.as_ref().ok_or("missing --parasitics")?;
    let map = rc.wires.as_ref().ok_or("missing extraction provenance")?;
    if map.archived_eliminations() != 0 {
        return Err("EM requires unreduced extraction".into());
    }
    if use_amg
        && map
            .records
            .iter()
            .any(|r| r.kind != "R" && !finite_positive(r.nominal_value))
    {
        return Err("AMG needs finite positive capacitances. Check --parasitics".into());
    }
    let records: Vec<_> = map
        .records
        .iter()
        .zip(rc.wire_nodes(&c)?)
        .filter(|(p, _)| p.kind == "R")
        .collect();
    if records.is_empty() {
        return Err("no resistor records".into());
    }
    let pad = c
        .probe_node(deck.node_name(flags.get("--pad").ok_or("missing --pad")?)?)
        .ok_or("unknown pad")?;
    let ground = match flags.get("--ground") {
        Some(n) => c
            .probe_node(deck.node_name(n)?)
            .ok_or("unknown ground probe")?,
        None => GROUND,
    };
    let edges: Vec<_> = records
        .iter()
        .map(|(r, (p, n))| (*p, *n, r.nominal_value))
        .collect();
    if (use_amg || pdn.is_some() || adjoint.is_some())
        && edges
            .iter()
            .any(|(p, n, r)| p == n || !(r.is_finite() && *r > 0.))
    {
        if !use_amg {
            let mode = if pdn.is_some() {
                "--pdn-solver"
            } else {
                "--sens"
            };
            return Err(format!("{mode} needs positive resistors with distinct ends").into());
        }
        return Err(
            "AMG needs finite positive resistors with distinct ends. Check --parasitics".into(),
        );
    }
    let mut traces = c.wire_traces(&edges);
    drop(edges);
    let limits = match flags.get("--limits") {
        Some(file) => parse_limits(&crate::source_text::read_input_text(
            Path::new(file),
            crate::source_text::MAX_CONFIG_BYTES,
        )?)?,
        None => Limits::new(),
    };
    let thresholds: Vec<_> = records
        .iter()
        .map(|(seg, _)| {
            let layer = seg.layer.to_ascii_lowercase();
            let width = seg.width_m.filter(|w| w.is_finite() && *w > 0.);
            if !seg.explicit_layer || layer == "unknown" {
                return Ok([None; 3]);
            }
            let amps = limits
                .get(&layer)
                .copied()
                .unwrap_or_default()
                .map(|l| l.zip(width).map(|(l, w)| l * w));
            if amps.iter().flatten().any(|&a| !finite_positive(a)) {
                return Err(format!(
                    "unrepresentable EM limit for layer {layer} at segment {} (line {})",
                    seg.segment_id, seg.line
                )
                .into());
            }
            Ok(amps)
        })
        .collect::<Result<_>>()?;
    let mut uncertainty = vec![[0.; 3]; traces.len()];
    let mut thermal = None;
    let mut thermal_error = vec![0.; if heating.is_some() { traces.len() } else { 0 }];
    let wire_resistances = || records.iter().map(|(r, _)| r.nominal_value);
    let mut gamma = 0;
    let mut bounce = 0_f64;
    let mut resolved = false;
    let mut time_resolved = false;
    let mut dc = None;
    let mut grade_refined = false;
    if let Some(solver) = pdn {
        let x = solver.solve(&deck, &c, budget, &mut out)?;
        bounce = zams_solve::voltage(&x, ground).abs();
        // With constant drives and DC initialization the whole trace is flat.
        resolved = deck.tran.is_some();
        time_resolved = resolved && pdn::resolved(&traces, &thresholds, &x, pad);
        dc = Some(x);
    } else if let Some((_, stop)) = deck.tran {
        crate::sim::noise::reject_unsupported(&deck, "emir")?;
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        config.backend = Backend::Auto;
        enum Engine<'a> {
            Direct(&'a mut zams_solve::Simulator),
            Amg(&'a mut Grid, Arc<[f64]>, f64),
        }
        let mut initial = None;
        if let Some(g) = &mut grid {
            if deck.uic {
                return Err("--solver amg requires DC startup and does not support .tran UIC or Spectre skipdc=yes".into());
            }
            if !deck.ic.is_empty()
                || !c.capacitor_ics().is_empty()
                || deck.options.contains_key("method") && config.method != Method::TrBdf2
            {
                return Err("--solver amg uses TR-BDF2 from DC. Use --solver direct for other methods or initial conditions".into());
            }
            if ![
                config.atol,
                config.rtol,
                config.min_step,
                config.initial_step,
                config.max_step,
                stop,
            ]
            .into_iter()
            .all(finite_positive)
            {
                return Err("AMG needs finite positive step controls and tolerances".into());
            }
            config.max_step = config.max_step.min((64. * g.source_rate).recip());
            if c.next_pulse_reset(0.).is_some_and(|t| t <= stop)
                || config.max_step < config.min_step
            {
                return Err("--solver amg requires continuous, time-resolvable current sources starting at DC. Use --solver direct".into());
            }
            let x = g.dc(&c, true).map_err(crate::outcome::execution)?;
            initial = Some((g, Arc::<[f64]>::from(x)));
        }
        crate::outcome::phase(crate::Exit::Exec);
        let refinement = c.emir_peak_refinement();
        // A global maximum step can shrink repeatedly without changing any
        // samples near an edge. Bisect each original accepted interval, keeping
        // the adaptive controller free to insert further steps if needed.
        // Store the endpoint, subdivision count and whether both ends are scheduled.
        let mut mesh = vec![(0., 1usize, false)];
        let scheduled = |c: &Circuit, t: f64| c.next_break(t.next_down()) == Some(t);
        let step_floor = |t: f64| config.min_step.max(2. * (t.next_up() - t));
        let shortest_source = c.min_source_interval();
        let empty = traces.clone();
        let mut previous = vec![[0.; 3]; traces.len()];
        let mut straddles = vec![false; traces.len()];
        // A constant dense trajectory has exact moments. Carry this
        // condition across all meshes, including discontinuity limits.
        let mut constant = c.max_source_frequency() == 0.;
        for level in 0..=7 {
            if let Some(a) = &mut adjoint {
                a.steps.clear();
            }
            if let Some(h) = &mut heating {
                h.samples.clear();
            }
            let mut sim;
            let mut engine = if let Some((g, x)) = &mut initial {
                Engine::Amg(g, x.clone(), config.initial_step.min(config.max_step))
            } else {
                sim = crate::sim::start_transient(&deck, c.clone(), config.clone(), &resistances)?;
                Engine::Direct(&mut sim)
            };
            traces.clone_from(&empty);
            bounce = 0.;
            let mut replay = None;
            if let (Some(method), Engine::Direct(sim)) = (refinement, &engine) {
                let mut fine = traces.clone();
                let mut previous_jump = false;
                let result = sim.replay_peaks(stop, |step, right| {
                    bounce = bounce.max(c.observe_emir_step(
                        &mut fine,
                        step,
                        right,
                        pad,
                        ground,
                        &mut previous_jump,
                    ));
                    Ok(())
                })?;
                let count = result.steps;
                write!(out, r#""refinement_capped":{},"#, result.capped)?;
                grade_refined = flags.contains_key("--peak-basis") && count > 0 && !result.capped;
                replay = Some((result, fine));
                if grade_refined {
                    write!(out, r#""peak_basis":"refined","#)?;
                    crate::outcome::report()
                        .provenance
                        .insert("peak_basis".into(), crate::quoted("refined"));
                }
                write!(out, r#""refinement":"{method}","refined_steps":{count},"#)?;
            }
            let mut steps = 0;
            resolved = stop > 0.;
            let mut time = 0.;
            let mut previous_jump = false;
            let mut at_break = scheduled(&c, time);
            let mut interval = 0;
            let mut part = 1;
            while time < stop {
                steps += 1;
                let (limit, divisions) = if level == 0 {
                    (stop, 1)
                } else {
                    let start = mesh[interval].0;
                    let (end, divisions, _) = mesh[interval + 1];
                    let limit = if part == divisions {
                        end
                    } else {
                        start + (end - start) * (part as f64 / divisions as f64)
                    };
                    (limit, divisions)
                };
                let (step, right, end_break) = match &mut engine {
                    Engine::Direct(sim) => {
                        resolved &= sim.emir_time_resolved();
                        let (step, _) = sim.step(sim.emir_step_limit(limit))?;
                        resistances.check_endpoint(sim, &step)?;
                        gamma = gamma.max(sim.stats.last_linear.gamma_dim);
                        time = sim.time;
                        // Delayed arrivals live in the simulator's evolving history.
                        let end_break = resolved && scheduled(&sim.circuit, time);
                        if at_break
                            && end_break
                            && time - step.start < 2. * step_floor(time)
                            && shortest_source >= 2. * step_floor(time)
                        {
                            // A rounding gap would otherwise force the following
                            // adaptive step down to min_step as well.
                            sim.restart_step_proposal();
                        }
                        (step, &sim.x, end_break)
                    }
                    Engine::Amg(g, x, dt) => {
                        let step = g.step(&c, &config, time, limit, x, dt)?;
                        // Both stages and the curvature test passed. A forced
                        // corner can still leave less than a resolvable step.
                        let h = step.end - step.start;
                        resolved &= h >= config.min_step
                            && step.end <= time + config.max_step + 8. * f64::EPSILON * step.end;
                        time = step.end;
                        *x = step.last.clone();
                        (step, &*x, level == 0 && scheduled(&c, time))
                    }
                };
                if level == 0 && resolved {
                    mesh.push((time, 1, at_break && end_break));
                } else if time == limit {
                    if part == divisions {
                        interval += 1;
                        part = 1;
                    } else {
                        part += 1;
                    }
                }
                at_break = end_break;
                if let Some(h) = &mut heating {
                    if h.samples.is_empty() {
                        h.sample(0., &step.first, &traces, pad);
                    }
                    if step.method == Method::TrBdf2 {
                        h.sample(step.time_at(step.middle), &step.stage, &traces, pad);
                    }
                    h.sample(step.end, &step.last, &traces, pad);
                }
                if constant {
                    constant = step.first == step.last
                        && step.first == *right
                        && (step.stage.is_empty() || step.first.as_ref() == step.stage.as_slice());
                }
                let peak =
                    c.observe_emir_step(&mut traces, &step, right, pad, ground, &mut previous_jump);
                if use_amg {
                    amg_finite(peak, "ground bounce voltage")?;
                }
                bounce = bounce.max(peak);
                if let Some(a) = &mut adjoint {
                    if step.last != *right {
                        return Err(crate::outcome::input(
                            "--sens cannot differentiate a source jump",
                        ));
                    }
                    a.steps.push(step);
                }
            }
            if let Some((result, fine)) = replay {
                for (coarse, refined) in traces.iter_mut().zip(fine) {
                    coarse.merge_replay(&refined, &result, grade_refined);
                }
                write!(out, r#""accepted_steps":{steps},"#)?;
            }
            for (i, t) in traces.iter().enumerate() {
                // Refinement cannot recover a voltage drop lost to roundoff,
                // even when the trajectory is constant across all meshes.
                if use_amg {
                    amg_finite(t.cancellation_a, "current uncertainty")?;
                    amg_finite(t.peak, "peak current")?;
                    amg_finite(t.drop_v, "voltage drop")?;
                }
                uncertainty[i] = [t.cancellation_a; 3];
                if !resolved {
                    continue;
                }
                let (avg, rms) = t.moments(stop);
                if use_amg {
                    amg_finite(avg, "average current")?;
                    amg_finite(rms, "RMS current")?;
                }
                let now = [avg, rms, t.peak];
                // Bound the signed difference before taking the magnitude.
                // A safety factor covers first-order convergence and motion
                // of a peak between adjacent dense polynomials.
                if level > 0 && !constant {
                    uncertainty[i] = std::array::from_fn(|j| {
                        4. * (now[j] - previous[i][j]).abs()
                            + (64. * f64::EPSILON * t.peak).max(t.cancellation_a)
                    });
                    if use_amg {
                        for delta in uncertainty[i] {
                            amg_finite(delta, "refinement error")?;
                        }
                    }
                }
                straddles[i] = interval_verdict(now.map(Some), thresholds[i], true, uncertainty[i])
                    == Status::Inconclusive;
                previous[i] = now;
            }
            if let Some(h) = &mut heating {
                let report = h.solve(wire_resistances(), tile, workers)?;
                if let Some(prior) = &thermal {
                    for (i, b) in report.branches.iter().enumerate() {
                        let old = thermal_branch(prior, i)?;
                        if b.thermal_runaway || old.thermal_runaway {
                            // A finite difference is meaningless across a change
                            // of classification. Keep this wire unresolved until
                            // two adjacent meshes agree, even at the step floor.
                            let disputed = b.thermal_runaway != old.thermal_runaway;
                            thermal_error[i] = if disputed { f64::INFINITY } else { 0. };
                            straddles[i] |= disputed;
                            continue;
                        }
                        // Thermal feedback convergence is independent of the
                        // first-order time integration error. Track both rises.
                        let change = (b.delta_t_k - old.delta_t_k).abs().max(
                            (b.transient_peak_k.unwrap_or(0.) - old.transient_peak_k.unwrap_or(0.))
                                .abs(),
                        );
                        thermal_error[i] = amg_finite(4. * change, "thermal refinement error")?;
                        straddles[i] |= current_verdict(thermal_rise(b), h.limit, thermal_error[i])
                            == Status::Inconclusive;
                    }
                }
                thermal = Some(report);
            }
            if !resolved || level >= 2 && !straddles.contains(&true) {
                break;
            }
            // A delayed arrival can land a few ulps from a source corner.
            // Only a gap between scheduled events may keep its current
            // subdivisions while the other intervals are bisected.
            let mut start = 0.;
            let mut refined = false;
            for (end, divisions, between_breaks) in mesh.iter_mut().skip(1) {
                let end = *end;
                let next = *divisions * 2;
                let floor = step_floor(end);
                if (end - start) / next as f64 >= floor {
                    *divisions = next;
                    refined = true;
                } else if !*between_breaks || shortest_source < 2. * floor {
                    // An adaptive step or a real pulse can hide a fast transient.
                    refined = false;
                    break;
                }
                start = end;
            }
            if !refined {
                if level == 0 {
                    resolved = false;
                    uncertainty.fill([f64::INFINITY; 3]);
                    thermal_error.fill(f64::INFINITY);
                }
                break;
            }
        }
        // A limit overlap affects the aggregate and the wire whose
        // interval straddles the limit. Other wires keep their own bounds.
        time_resolved = resolved && !straddles.contains(&true);
    } else {
        crate::outcome::phase(crate::Exit::Exec);
        let x = match &mut grid {
            Some(g) => g.dc(&c, false)?,
            None => c.operating_point(None, None, &Backend::Auto)?,
        };
        if grid.is_none() && x.len() >= 100_000 {
            gamma = zams_solve::linear::LinearLu::factor(
                &c.jacobians(0., &x)?.0,
                &Backend::Auto,
                workers,
            )?
            .metrics()
            .gamma_dim;
        }
        bounce = zams_solve::voltage(&x, ground).abs();
        dc = Some(x);
    }
    if let (Some(h), Some(x)) = (&mut heating, &dc) {
        h.sample(0., x, &traces, pad);
        thermal = Some(h.solve(wire_resistances(), tile, workers)?);
    }
    let gamma = if let Some(g) = grid {
        write!(
            out,
            r#""solver":"amg","amg_stats":{{"v_cycles":{},"max_relative_residual":{}}},"#,
            g.cycles, g.residual
        )?;
        // gamma_dim measures a direct LU partition border.
        "null".to_owned()
    } else if pdn.is_some() {
        "null".to_owned()
    } else {
        gamma.to_string()
    };
    let converged = thermal_error.iter().all(|e| e.is_finite())
        && thermal
            .as_ref()
            .is_none_or(|r| !r.branches.iter().any(|b| b.thermal_runaway));
    if let (Some(h), Some(report)) = (&heating, &mut thermal) {
        let (steady, peak) = thermal_maxima(&report.branches, records.len())?;
        report.violators.retain(|&i| {
            let branch = &report.branches[i];
            let error = thermal_error[i];
            confirmed_runaway(branch, error)
                || (error.is_finite()
                    && current_verdict(thermal_rise(branch), h.limit, error) == Status::Fail)
        });
        write!(
            out,
            r#""self_heating":{{"max_delta_t_k":{},"peak_transient_delta_t_k":{},"converged":{converged},"violators":{:?}}},"#,
            num(converged.then_some(steady)),
            num(peak.filter(|_| converged)),
            report.violators
        )?;
    }
    let mut human = String::new();
    if let Some(a) = adjoint {
        let grid = sens::Grid {
            circuit: &c,
            pad,
            wires: records
                .iter()
                .map(|(r, pins)| sens::Wire {
                    pins: *pins,
                    net: &r.net_name,
                    id: &r.segment_id,
                    width: r.width_m,
                    ohms: r.nominal_value,
                })
                .collect(),
            traces: &traces,
            dc: dc.as_deref(),
        };
        // An unbounded maximum has no temperature derivative. Keep
        // electrical sensitivities and the segment-level failure report.
        let bounded = thermal.as_ref().filter(|_| converged);
        human = a.report(grid, heating.as_ref().zip(bounded), &mut out)?;
    }
    write!(
        out,
        r#""file":{},"gamma_dim":{gamma},"time_resolved":{time_resolved},"ground_bounce_v":{},"segments":["#,
        quoted(&map.file),
        num(Some(bounce))
    )?;
    for (idx, ((seg, (p, n)), trace)) in records.into_iter().zip(traces).enumerate() {
        let location = map.segment_location(seg);
        let r = seg.nominal_value;
        let (avg, rms, peak, drop) = if !finite_positive(r) || p == n {
            (None, None, None, None)
        } else if let Some(x) = &dc {
            let (i, v) = trace.dc(x, pad);
            let magnitude = resolved.then_some(i.abs());
            uncertainty[idx] = [trace.current_roundoff(x); 3];
            (Some(i), magnitude, magnitude, Some(v))
        } else {
            let (i, rms) = trace.moments(deck.tran.unwrap().1);
            (Some(i), Some(rms), Some(trace.peak), Some(trace.drop_v))
        };
        let max = thresholds[idx];
        let branch = thermal
            .as_ref()
            .map(|report| thermal_branch(report, idx))
            .transpose()?;
        let one_way = rms
            .zip(rth)
            .map(|(i, k)| tile + i * i * r * (1. + tc * tile) * k);
        let rise_error = thermal_error.get(idx).copied().unwrap_or_default();
        let runaway = branch.is_some_and(|b| confirmed_runaway(b, rise_error));
        let dt = branch
            .map(|b| b.delta_t_k)
            .or(one_way)
            .filter(|_| !runaway && rise_error.is_finite());
        if use_amg {
            for value in [avg, rms, peak, drop, dt, one_way].into_iter().flatten() {
                amg_finite(value, "segment result")?;
            }
        }
        if pdn.is_some()
            && [avg, drop, dt]
                .into_iter()
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(crate::Exit::Exec.error("--pdn-solver: non-finite segment result"));
        }
        let valid = (resolved || grade_refined)
            && drop.is_some_and(f64::is_finite)
            && bounce.is_finite()
            && dt.is_none_or(f64::is_finite);
        let mut s = interval_verdict([avg, rms, peak], max, valid, uncertainty[idx]);
        let rise = branch.map(thermal_rise);
        if let Some((t, limit)) = rise.zip(thermal_limit) {
            s = combine(s, current_verdict(t, limit, rise_error));
        }
        if runaway {
            s = Status::Fail;
        }
        status = combine(status, s);
        if matches!(s, Status::Unknown | Status::Inconclusive) {
            *unresolved += 1;
        }
        if !crate::outcome::json() {
            if let Some(text) = location.text() {
                let _ = writeln!(
                    std::io::stderr(),
                    "EMIR {} {}/{} {text}",
                    s.label(),
                    seg.net_name,
                    seg.segment_id
                );
            }
        } else if s == Status::Fail {
            let site = location.text();
            for (((metric, current), limit), delta) in ["avg", "rms", "peak"]
                .into_iter()
                .zip([avg, rms, peak])
                .zip(max)
                .zip(uncertainty[idx])
                .chain([((("delta_t", rise), thermal_limit), rise_error)])
            {
                let Some((i, l)) = current.zip(limit) else {
                    continue;
                };
                if current_verdict(i, l, delta) != Status::Fail {
                    continue;
                }
                let object = format!("{}/{}", seg.net_name, seg.segment_id);
                let mut check = crate::outcome::Check::new(
                    format!("{object}.{metric}"),
                    "emir",
                    crate::Exit::Fail,
                );
                check.object = Some(object.clone());
                check.value = Some(i.abs());
                let (code, unit, quantity) = if metric == "delta_t" {
                    ("THERMAL_LIMIT", "K", "temperature rise".into())
                } else {
                    ("EM_LIMIT", "A", format!("{metric} current"))
                };
                check.unit = Some(unit);
                check.max = Some(l);
                check.margin = Some(l - i.abs());
                check.t_s = (metric == "peak").then_some(trace.peak_time);
                crate::outcome::report().diagnostic_at(
                    code,
                    "error",
                    crate::outcome::Located {
                        file: Some(std::path::Path::new(&map.file)),
                        line: usize::try_from(seg.line).ok(),
                        object: Some(&object),
                        t_s: check.t_s,
                        hint: site.as_deref(),
                    },
                    &format!("{quantity} exceeds segment limit"),
                );
                crate::outcome::check(check);
            }
        }
        if idx > 0 {
            out.push(',');
        }
        write!(
            out,
            r#"{{"net":{},"segment_id":{},"line":{},"layer":{},"width_m":{},"length_m":{},"r_ohm":{},"i_avg_a":{},"i_rms_a":{},"i_peak_a":{},"v_drop_v":{},"delta_t_k":{},"status":"{}",{},"nodes":{}"#,
            quoted(&seg.net_name),
            quoted(&seg.segment_id),
            seg.line,
            quoted(if seg.explicit_layer {
                &seg.layer
            } else {
                "unknown"
            }),
            num(seg.width_m),
            num(seg.length_m),
            r,
            num(avg),
            num(rms),
            num(peak),
            num(drop),
            num(dt),
            s.label(),
            location.fields(),
            rc.terminal_locations(seg)
        )?;
        if runaway {
            let reason = format!("thermal runaway on {}/{}", seg.net_name, seg.segment_id);
            write!(out, r#","reason":{}"#, quoted(&reason))?;
            if !human.is_empty() {
                writeln!(human, "{reason}")?;
            }
        }
        if let (Some(_), Some(estimate)) = (branch, one_way) {
            write!(out, r#","one_way_delta_t_k":{estimate}"#)?;
        }
        out.push('}');
    }
    out.push_str("]}");
    if !human.is_empty() {
        return Ok((status, human));
    }
    Ok((status, out))
}

pub(super) fn run(args: Vec<String>) -> Result<ExitCode> {
    let args = args.into_iter().map(|arg| match arg.as_str() {
        "--spef" | "--dspf" => "--parasitics".into(),
        "--wire-rth" => "--rth-wire".into(),
        _ => arg,
    });
    let args = args.flat_map(|arg| {
        // The shared parser expects an operand for command-local switches.
        let value = matches!(arg.as_str(), "--self-heating" | "--sens" | "--thermal-sens")
            .then(|| "on".into());
        std::iter::once(arg).chain(value)
    });
    let Some(mut flags) = crate::parse_flags(
        args,
        &[
            "--netlist",
            "--parasitics",
            "--pad",
            "--ground",
            "--limits",
            "--rth-wire",
            "--tile-k",
            "--tc1",
            "--threads",
            "--solver",
            "--pdn-solver",
            "--self-heating",
            "--sens",
            "--thermal-sens",
            "--tcr",
            "--rth-ambient",
            "--max-delta-t",
            "--osdi",
            "--thermal-audit",
            "--json",
            "--reduction",
            "--peak-basis",
        ],
    )?
    else {
        writeln!(
            crate::outcome::stdout(),
            "Usage: zams emir --netlist FILE --parasitics FILE --pad NODE --limits FILE [OPTIONS]
       zams emir --netlist FILE --thermal-audit [--osdi FILE]
Emit zams.emir/1 JSON for original SPEF or DSPF segments. Only PASS exits zero.
Use .tran for RMS and peak currents. DC alone cannot certify wires.
Nonlinear replay can prove a violation. Without one the result is inconclusive.
  --spef, --dspf   Aliases for --parasitics FILE
  --ground NODE    Measure ground bounce at NODE relative to 0
  --rth-wire K/W   Report one-way Joule temperature rise (also --wire-rth)
  --tile-k K       Tile rise above ambient for one-way and self-heating estimates (default 0)
  --tc1 1/K        Correct wire resistance at tile temperature for --rth-wire
  --thermal-audit  Polish DC and check native device power balance
  --osdi FILE      Load a trusted model library
  --threads N      Solver workers (default 1)
  --solver auto|direct|amg  Default auto. AMG uses grounded nodal RC, current sources and TR-BDF2
{}
  --self-heating   Wire resistance feedback with --solver amg (1 nJ/K per transient wire)
                   violators lists zero-based segment indices in order of severity
                   converged covers the steady solve and all transient steps
  --tcr 1/K        Self-heating resistance coefficient (default 0.0039)
  --rth-ambient K/W  Thermal resistance per wire to ambient (default 100)
  --max-delta-t K  Limit on steady and transient rise including --tile-k (default 10)
{}
  --reduction none Preserve original segments (only supported mode)
  --peak-basis refined  Grade observed nonlinear peaks without certifying time resolution
  --json           Emit zams.result/3 with located segment checks",
            crate::help::EMIR_PDN_HELP,
            crate::help::EMIR_SENS
        )?;
        return Ok(ExitCode::SUCCESS);
    };
    if let Some(s) = flags.get("--solver") {
        if !matches!(s.as_str(), "auto" | "direct" | "amg") {
            return Err(crate::Exit::Usage
                .error(format!("--solver requires auto, direct or amg, got {s:?}")));
        }
    }
    if flags.get("--peak-basis").is_some_and(|v| v != "refined") {
        return Err("--peak-basis requires refined".into());
    }
    flags.insert("--spef".into(), String::new());
    sens::options(&mut flags)?;
    let heating = SelfHeating::parse(&flags)?;
    let budget = crate::analysis::threads(&flags)?;
    let workers = pdn::solver_workers(&flags, budget);
    if flags.contains_key("--pdn-solver") {
        crate::outcome::report().threads = Some(workers);
    }
    crate::outcome::phase(crate::Exit::Input);
    let mut unresolved = 0;
    let result = analyze(&flags, budget, &mut unresolved, heating);
    let (status, payload) = if flags.contains_key("--sens") {
        result?
    } else {
        result.unwrap_or_else(|e| {
            crate::outcome::report().record_error(e.as_ref());
            (
                Status::Unknown,
                format!(r#"{{"reason":{}}}"#, quoted(&e.to_string())),
            )
        })
    };
    crate::outcome::phase(crate::Exit::Output);
    let report = if flags.contains_key("--sens") && !crate::outcome::json() {
        format!("EM/IR checks {}\n{payload}", status.label())
    } else {
        crate::deterministic_report("zams.emir/1", "emir", None, workers, status, &payload)?
    };
    writeln!(crate::outcome::stdout(), "{report}")?;
    let mut aggregate = crate::outcome::Check::new(
        "emir",
        "limits",
        match status {
            Status::Pass => crate::Exit::Ok,
            Status::Fail => crate::Exit::Fail,
            _ => crate::Exit::Inconclusive,
        },
    );
    if unresolved > 0 {
        aggregate.reason = Some(format!("{unresolved} inconclusive segments"));
    }
    crate::outcome::check(aggregate);
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn grid(side: usize) -> Result<(crate::Scratch, Flags)> {
        let dir = crate::Scratch::new()?;
        let path = |name| dir.0.join(name).display().to_string();
        let mut wires = String::new();
        for i in 0..side * side {
            if i % side != 0 {
                writeln!(wires, "Rh{i} n{i} n{} 0.1 W=1u layer=M1", i - 1)?;
            }
            if i >= side {
                writeln!(wires, "Rv{i} n{i} n{} 0.2 W=1u layer=M1", i - side)?;
            }
        }
        fs::write(path("grid.dspf"), wires)?;
        let flags = Flags::from([
            ("--netlist".into(), path("grid.sp")),
            ("--parasitics".into(), path("grid.dspf")),
            ("--spef".into(), String::new()),
            ("--limits".into(), path("rules.toml")),
            ("--pad".into(), "n0".into()),
            ("--ground".into(), "ret".into()),
        ]);
        Ok((dir, flags))
    }

    fn loaded_grid(analysis: &str) -> Result<(crate::Scratch, Flags)> {
        // Exceed the 256-row coarse solve so both comparisons exercise V-cycles.
        let (dir, flags) = grid(17)?;
        let mut deck = String::from("Grid\nRpad n0 0 0.4\nRret ret 0 1\nCret ret 0 100p\n");
        for i in 0..289 {
            writeln!(
                deck,
                "I{i} n{i} ret pwl(0 2u 5p 5u 10p 1u)\nC{i} n{i} 0 10p"
            )?;
        }
        fs::write(&flags["--netlist"], format!("{deck}{analysis}\n.end\n"))?;
        Ok((dir, flags))
    }

    fn compare(flags: &Flags, expected: Status) -> Result<(json::Json, json::Json)> {
        let solve = |solver: &str| {
            let mut f = flags.clone();
            f.insert("--solver".into(), solver.into());
            analyze(&f, 1, &mut 0, None)
        };
        let direct = solve("direct")?;
        assert_eq!(direct, analyze(flags, 1, &mut 0, None)?);
        assert_eq!(direct, solve("auto")?);
        assert!(!direct.1.contains(r#""solver":"#));
        let amg = solve("amg")?;
        assert_eq!((direct.0, amg.0), (expected, expected));
        let (a, b) = (json::parse(&direct.1), json::parse(&amg.1));
        assert_eq!(b["solver"].string(), "amg");
        assert!(matches!(b["gamma_dim"], json::Json::Null));
        assert!(b["amg_stats"]["v_cycles"].number() > 1.);
        assert!(b["amg_stats"]["max_relative_residual"].number() <= 1e-12);
        assert_eq!(a["segments"].array().len(), 544);
        assert_eq!(b["segments"].array().len(), 544);
        Ok((a, b))
    }

    fn close(a: f64, b: f64, rtol: f64) {
        assert!(
            a.is_finite() && b.is_finite() && (a == b || (a - b).abs() < rtol * a.abs()),
            "{a} vs {b} at relative tolerance {rtol}"
        );
    }

    #[test]
    fn amg_grid_matches_direct() -> Result<()> {
        let (_dir, flags) = loaded_grid(".tran 0.05p 10p")?;
        for (limit, expected) in [(1., Status::Pass), (0.1, Status::Fail)] {
            let l = format!("\"{limit} mA/um\"");
            let rule = format!("[M1]\navg={l}\nrms={l}\npeak={l}\n");
            fs::write(&flags["--limits"], rule)?;
            let (a, b) = compare(&flags, expected)?;
            assert!(matches!(b["time_resolved"], json::Json::True));
            close(
                a["ground_bounce_v"].number(),
                b["ground_bounce_v"].number(),
                1e-8,
            );
            let (left, right) = (a["segments"].array(), b["segments"].array());
            for (p, q) in left.iter().zip(right) {
                assert_eq!(p["segment_id"].string(), q["segment_id"].string());
                assert_eq!(p["status"].string(), q["status"].string());
                for key in ["i_avg_a", "i_rms_a", "i_peak_a", "v_drop_v"] {
                    close(p[key].number(), q[key].number(), 1e-8);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn amg_dc_matches_direct() -> Result<()> {
        let (_dir, flags) = loaded_grid("")?;
        fs::write(&flags["--limits"], "[M1]\navg=\"0.1 mA/um\"\n")?;
        let (a, b) = compare(&flags, Status::Fail)?;
        assert!(matches!(b["time_resolved"], json::Json::False));
        close(289. * 2e-6, a["ground_bounce_v"].number(), 1e-9);
        close(
            a["ground_bounce_v"].number(),
            b["ground_bounce_v"].number(),
            1e-9,
        );
        for (p, q) in a["segments"].array().iter().zip(b["segments"].array()) {
            assert_eq!(p["segment_id"].string(), q["segment_id"].string());
            assert_eq!(p["status"].string(), q["status"].string());
            close(p["i_avg_a"].number(), q["i_avg_a"].number(), 1e-9);
            close(p["v_drop_v"].number(), q["v_drop_v"].number(), 1e-9);
            assert!(matches!(q["i_rms_a"], json::Json::Null));
            assert!(matches!(q["i_peak_a"], json::Json::Null));
        }
        Ok(())
    }

    fn small_grid() -> Result<(crate::Scratch, Flags)> {
        let (dir, mut flags) = grid(2)?;
        flags.insert("--solver".into(), "amg".into());
        fs::write(
            &flags["--limits"],
            "[M1]\navg=\"5 mA/um\"\nrms=\"5 mA/um\"\npeak=\"5 mA/um\"\n",
        )?;
        Ok((dir, flags))
    }

    fn small_run(flags: &Flags, cards: &str) -> Result<(Status, String)> {
        fs::write(
            &flags["--netlist"],
            format!("Grid\nRpad n0 0 1\nRret ret 0 2\nI1 n2 ret {cards}\n.end\n"),
        )?;
        analyze(flags, 1, &mut 0, SelfHeating::parse(flags)?)
    }

    fn reject(flags: &Flags, cards: &str, reason: &str) {
        let err = small_run(flags, cards).unwrap_err();
        assert!(err.to_string().contains(reason), "{cards}: {err}");
    }

    fn rail(wires: &str) -> Result<(crate::Scratch, Flags)> {
        let (dir, mut flags) = small_grid()?;
        flags.remove("--ground");
        fs::write(&flags["--parasitics"], wires)?;
        Ok((dir, flags))
    }

    fn run_rail(flags: &Flags, deck: &str, status: Status) -> Result<json::Json> {
        fs::write(&flags["--netlist"], format!("Rail\n{deck}\n.end\n"))?;
        let run = |workers| analyze(flags, workers, &mut 0, SelfHeating::parse(flags)?);
        let result = run(1)?;
        assert_eq!(result.0, status);
        assert_eq!(result, run(4)?);
        Ok(json::parse(&result.1))
    }

    #[test]
    fn amg_unloaded_capacitive_stub_settles_without_current() -> Result<()> {
        let (_dir, mut flags) = rail("R1 n0 b 1 W=10u layer=M1\nR2 b c 1 W=10u layer=M1\n")?;
        let deck = "Rp n0 0 1\nIload 0 b 1m\nCstub c 0 100f\n.tran 10p 4n";
        for heat in [false, true] {
            if heat {
                flags.insert("--self-heating".into(), String::new());
            }
            let report = run_rail(&flags, deck, Status::Pass)?;
            assert!(matches!(report["time_resolved"], json::Json::True));
            let wires = report["segments"].array();
            close(-1e-3, wires[0]["i_avg_a"].number(), 1e-10);
            assert!(wires[1]["i_peak_a"].number() < 1e-15);
        }
        Ok(())
    }

    #[test]
    fn issue_2096_sawtooth_wire_moments_at_rounded_stop() -> Result<()> {
        let (_dir, mut flags) = rail("R1 a n0 1 W=1u layer=M1\n")?;
        let deck = "Rret n0 0 1\nI1 0 a pwl(0 1m 1u 1m 11u 3m) r=1u\n.tran 0.5u 51u";
        flags.insert("--solver".into(), "direct".into());
        let report = run_rail(&flags, deck, Status::Pass)?;
        let wire = &report["segments"].array()[0];
        // One microsecond at 1 mA, then five full ramps from 1 to 3 mA.
        close(1e-3 * 101. / 51., wire["i_avg_a"].number(), 1e-10);
        close(
            1e-3 * ((1. + 50. * 13. / 3.) / 51_f64).sqrt(),
            wire["i_rms_a"].number(),
            1e-10,
        );
        close(3e-3, wire["i_peak_a"].number(), 1e-10);
        flags.insert("--solver".into(), "amg".into());
        let err = analyze(&flags, 1, &mut 0, SelfHeating::parse(&flags)?).unwrap_err();
        assert!(
            err.to_string().contains("unsupported AMG waveform"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn amg_ramp_lands_on_stop_and_shared_pulse_corner() -> Result<()> {
        let (_dir, mut flags) = rail("R1 a n0 100 W=20u layer=M1\n")?;
        for load in [
            "pwl(0 1m 10u 20m)\n.tran 10n 10u",
            "pwl(0 1m 5u 2m 9u 2m)\nI2 0 a pulse(1m 5m 5u 1u 1u 1u 100u)\n.tran 10n 9u",
        ] {
            let deck = format!("Rret n0 0 1\nC1 a 0 5f\nI1 0 a {load}");
            flags.remove("--self-heating");
            flags.insert("--solver".into(), "direct".into());
            let reference = run_rail(&flags, &deck, Status::Pass)?;
            flags.insert("--solver".into(), "amg".into());
            flags.insert("--self-heating".into(), String::new());
            let report = run_rail(&flags, &deck, Status::Pass)?;
            assert!(matches!(report["time_resolved"], json::Json::True));
            let a = &reference["segments"].array()[0];
            let b = &report["segments"].array()[0];
            for key in ["i_avg_a", "i_rms_a"] {
                close(a[key].number(), b[key].number(), 1e-8);
            }
            // Near the pulse corner the meshes interpolate the 0.505 ps
            // RC response differently. One time constant at 4 mA/µs is 2.02 nA.
            assert!((a["i_peak_a"].number() - b["i_peak_a"].number()).abs() < 2.1e-9);
        }
        Ok(())
    }

    #[test]
    fn amg_milliohm_mesh_preserves_pad_current() -> Result<()> {
        let (_dir, mut flags) = grid(6)?;
        flags.remove("--ground");
        flags.insert("--solver".into(), "amg".into());
        flags.insert("--self-heating".into(), String::new());
        let path = &flags["--parasitics"];
        let wires = fs::read_to_string(path)?
            .replace(" 0.1 ", " 1m ")
            .replace(" 0.2 ", " 1m ");
        fs::write(path, wires)?;
        fs::write(
            &flags["--limits"],
            "[M1]\navg=\"1 mA/um\"\nrms=\"2 mA/um\"\npeak=\"5 mA/um\"\n",
        )?;
        let mut deck = String::from("Rp n0 0 1\n");
        for i in 0..36 {
            writeln!(deck, "I{i} 0 n{i} 10u")?;
        }
        deck.push_str(".tran 1n 2n");
        let report = run_rail(&flags, &deck, Status::Pass)?;
        // The pad splits the other 35 loads equally between its two neighbors.
        close(
            175e-6,
            report["segments"].array()[0]["i_avg_a"].number(),
            1e-9,
        );
        assert!(report["amg_stats"]["max_relative_residual"].number() < 1e-9);
        Ok(())
    }

    #[test]
    fn wire_op_uses_declared_dc_with_a_waveform() -> Result<()> {
        let (_dir, mut flags) = rail("R1 n0 load 10 W=1u layer=M1\n")?;
        fs::write(&flags["--limits"], "[M1]\navg=\"2 mA/um\"\n")?;
        for solver in ["auto", "direct"] {
            flags.insert("--solver".into(), solver.into());
            for wave in [
                "pulse(1m 5m 1n 0.2n 0.2n 1n 4n)",
                "sin(1m 0.5m 1meg)",
                "pwl(0 1m 1n 5m)",
                "exp(1m 5m 1n 0.2n 2n 0.2n)",
                "sffm(1m 1m 1meg 2 1k)",
            ] {
                let deck = format!("Vpad n0 0 1\nIload load 0 DC 3m {wave}\n.op");
                let report = run_rail(&flags, &deck, Status::Fail)?;
                let wire = &report["segments"].array()[0];
                close(3e-3, wire["i_avg_a"].number(), 1e-12);
                close(0.03, wire["v_drop_v"].number(), 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn thermal_audit_uses_dc_even_alongside_transient_wire_checks() -> Result<()> {
        let (_dir, mut flags) = rail("R1 n0 load 10 W=1u layer=M1\n")?;
        flags.remove("--solver");
        flags.insert("--thermal-audit".into(), String::new());
        let model = crate::native_fixture::build_dir().join("et.osdi");
        crate::native_fixture::compile(
            &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_et.c"),
            &model,
            &[],
        );
        flags.insert("--osdi".into(), model.display().to_string());
        let deck = "Vc n0 0 DC 2 pulse(1 5 1n 0.2n 0.2n 1n 4n)\nN1 n0 0 t dut\n.model dut et rth=1000\nRdie t 0 500\nRload load 0 990";
        for analysis in [".op", ".tran 10p 100p"] {
            let report = run_rail(&flags, &format!("{deck}\n{analysis}"), Status::Unknown)?;
            let heater = &report["thermal"].array()[0];
            // P = V² (1 mS + 20 µS/K * T), with T = P / (3 mW/K).
            close(
                0.004 / (1. - 80e-6 / 0.003),
                heater["p_elec_w"].number(),
                1e-10,
            );
            let current = if analysis == ".op" { 2e-3 } else { 1e-3 };
            close(
                current,
                report["segments"].array()[0]["i_avg_a"].number(),
                1e-9,
            );
        }
        Ok(())
    }

    #[test]
    fn amg_falling_load_grades_initial_dc_heat() -> Result<()> {
        let (_dir, mut flags) = rail("R1 n0 load 10 W=100u layer=M1\n")?;
        flags.insert("--self-heating".into(), String::new());
        flags.insert("--rth-ambient".into(), "1000".into());
        flags.insert("--tcr".into(), "0".into());
        let deck = "Rp n0 0 0.1\nI1 load 0 pwl(0 50m 10n 1m)\nC1 load 0 1p\n.tran 1n 100n";
        let report = run_rail(&flags, deck, Status::Fail)?;
        let h = &report["self_heating"];
        assert!(matches!(report["time_resolved"], json::Json::True));
        assert!(h["max_delta_t_k"].number() < 1.);
        close(25., h["peak_transient_delta_t_k"].number(), 1e-12);
        assert_eq!(h["violators"].at(0), 0.);
        assert_eq!(report["segments"].array()[0]["status"].string(), "FAIL");
        Ok(())
    }

    #[test]
    fn amg_self_heating_matches_joule_feedback() -> Result<()> {
        let (_dir, mut flags) = small_grid()?;
        let cards = "3m\nC1 n2 0 1p\n.tran 1p 10p";
        assert!(!small_run(&flags, cards)?.1.contains("self_heating"));
        flags.insert("--self-heating".into(), String::new());
        // The 0.2 ohm vertical wire carries 2/3 of the load in parallel
        // with the other three edges (0.4 ohm). The pad carries all 3 mA.
        let watts = 0.002_f64.powi(2) * 0.2;
        let (s, out) = small_run(&flags, "3m")?;
        assert_eq!(s, Status::Unknown); // DC still cannot certify EM.
        let dc = &json::parse(&out)["self_heating"];
        let cold = watts * 100.;
        let expected = cold / (1. - 0.0039 * cold);
        close(expected, dc["max_delta_t_k"].number(), 1e-10);
        assert!(matches!(dc["peak_transient_delta_t_k"], json::Json::Null));
        assert!(matches!(dc["converged"], json::Json::True));
        flags.insert("--rth-ambient".into(), "1e7".into());
        flags.insert("--tcr".into(), "0.025".into());
        let cold = watts * 1e7;
        let rise = cold / (1. - 0.025 * cold);
        for (limit, expected) in [("11", Status::Pass), ("9", Status::Fail)] {
            flags.insert("--max-delta-t".into(), limit.into());
            let (s, out) = small_run(&flags, cards)?;
            assert_eq!(s, expected);
            let report = json::parse(&out);
            let h = &report["self_heating"];
            close(rise, h["max_delta_t_k"].number(), 1e-10);
            assert!(matches!(h["converged"], json::Json::True));
            assert_eq!(h["violators"].array().len(), usize::from(s == Status::Fail));
            if s == Status::Fail {
                assert_eq!(h["violators"].at(0), 1.);
                assert_eq!(report["segments"].array()[1]["status"].string(), "FAIL");
            }
        }
        assert_eq!(small_run(&flags, "3m")?.0, Status::Fail);
        // A loop gain of 0.972 converges near the solver's iteration limit.
        flags.insert("--tcr".into(), "0.1215".into());
        flags.insert("--max-delta-t".into(), "300".into());
        let (s, out) = small_run(&flags, cards)?;
        assert_eq!(s, Status::Pass);
        let h = &json::parse(&out)["self_heating"];
        assert!(matches!(h["converged"], json::Json::True));
        close(cold / (1. - 0.972), h["max_delta_t_k"].number(), 1e-10);
        flags.insert("--tcr".into(), "0.25".into()); // Gain of two cannot converge.
        let (s, out) = small_run(&flags, "3m")?;
        assert_eq!(s, Status::Fail);
        let report = json::parse(&out);
        let hot = &report["segments"].array()[1];
        assert_eq!(hot["status"].string(), "FAIL");
        assert!(hot["reason"].string().contains("thermal runaway"));
        assert!(matches!(hot["delta_t_k"], json::Json::Null));
        Ok(())
    }

    #[test]
    fn amg_transient_peak_alone_can_fail() -> Result<()> {
        let (_dir, mut flags) = small_grid()?;
        flags.insert("--self-heating".into(), String::new());
        flags.insert("--tcr".into(), "0".into());
        flags.insert("--max-delta-t".into(), "6e-5".into());
        let (s, out) = small_run(&flags, "pwl(0 1.5m 1e-5 3m)\nC1 ret 0 1p\n.tran 50n 1e-5")?;
        assert_eq!(s, Status::Fail);
        let h = &json::parse(&out)["self_heating"];
        // Linear ramp from 1 to 2 mA. Trapezoidal mean square tends to 7/3 mA².
        close(7e-6 / 3. * 0.2 * 100., h["max_delta_t_k"].number(), 1e-5);
        assert!(h["peak_transient_delta_t_k"].number() > 6e-5);
        assert!(matches!(h["converged"], json::Json::True));
        assert_eq!(h["violators"].at(0), 1.);
        Ok(())
    }

    #[test]
    fn amg_rejects_nonfinite_thermal_results() -> Result<()> {
        let maxima = |steady, peak, utilization| {
            let branches = [
                amg::EmirBranchReport {
                    delta_t_k: 2.,
                    transient_peak_k: Some(1.),
                    ..Default::default()
                },
                amg::EmirBranchReport {
                    branch_id: 1,
                    delta_t_k: steady,
                    transient_peak_k: Some(peak),
                    utilization: [0., 0., 0., utilization],
                    ..Default::default()
                },
            ];
            thermal_maxima(&branches, branches.len())
        };
        assert_eq!(maxima(1., 3., 1.)?, (2., Some(3.)));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for result in [
                maxima(bad, 3., 1.),
                maxima(1., bad, 1.),
                maxima(1., 3., bad),
            ] {
                let err = result.unwrap_err();
                assert_eq!(crate::outcome::classify(err.as_ref()), crate::Exit::Exec);
                assert!(err.to_string().contains("non-finite"));
            }
        }
        Ok(())
    }

    #[test]
    fn amg_rejects_mismatched_thermal_branches() {
        let report = amg::EmirSelfHeatingReport {
            branches: vec![amg::EmirBranchReport {
                branch_id: 1,
                ..Default::default()
            }],
            violators: vec![],
        };
        for err in [
            thermal_maxima(&report.branches, 2).unwrap_err(),
            thermal_branch(&report, 0).unwrap_err(),
            thermal_branch(&report, 1).unwrap_err(),
        ] {
            assert_eq!(crate::outcome::classify(err.as_ref()), crate::Exit::Exec);
            assert!(err.to_string().contains("--self-heating"));
        }
    }

    #[test]
    fn self_heating_usage_errors() {
        let usage = |args: &str, reason: &str| {
            let err = run(args.split_whitespace().map(str::to_owned).collect()).unwrap_err();
            assert_eq!(crate::outcome::classify(err.as_ref()), crate::Exit::Usage);
            assert!(err.to_string().contains(reason), "{args}: {err}");
        };
        for solver in [
            "",
            "--solver auto",
            "--solver direct",
            "--solver amg --thermal-audit",
        ] {
            for arg in [
                "--self-heating",
                "--tcr 0",
                "--rth-ambient 1",
                "--max-delta-t 1",
            ] {
                usage(&format!("{solver} {arg}"), "--solver amg");
            }
        }
        for key in ["--tcr", "--rth-ambient", "--max-delta-t"] {
            usage(&format!("--solver amg {key} 1"), "--self-heating");
            for bad in ["-0.1", "NaN", "inf", "-inf", "0"] {
                if key != "--tcr" || bad != "0" {
                    usage(&format!("--solver amg --self-heating {key} {bad}"), key);
                }
            }
        }
    }

    #[test]
    fn amg_rejects_bad_solver_and_unsupported_grids() -> Result<()> {
        let err = run(vec!["--solver".into(), "bogus".into()]).unwrap_err();
        assert_eq!(crate::outcome::classify(err.as_ref()), crate::Exit::Usage);
        assert!(err.to_string().contains("bogus"));
        let (_dir, mut flags) = small_grid()?;
        for device in [
            "D1 n1 0 dd\n.model dd d",
            "M1 n1 n2 0 0 nm\n.model nm nmos(level=1)",
            "L1 n1 0 1n",
            "R1 f g 1\nC1 f 0 1p",
            "V1 n1 0 1",
            "E1 n1 0 n2 0 1",
            "G1 n1 0 n2 0 1m",
            "Vctrl sense 0 0\nF1 n1 0 Vctrl 1",
            "Vctrl sense 0 0\nH1 n1 0 Vctrl 1",
            "B1 n1 0 I=V(n2)*1m",
        ] {
            for analysis in ["", ".tran 1p 10p"] {
                reject(
                    &flags,
                    &format!("1m\n{device}\n{analysis}"),
                    "grounded linear RC",
                );
            }
        }
        flags.insert("--thermal-audit".into(), String::new());
        let err = small_run(&flags, "1m").unwrap_err();
        assert_eq!(crate::outcome::classify(err.as_ref()), crate::Exit::Usage);
        assert!(err
            .to_string()
            .contains("--thermal-audit requires auto or direct"));
        Ok(())
    }

    #[test]
    fn amg_rejects_invalid_components_and_levels() -> Result<()> {
        let (_dir, flags) = small_grid()?;
        for (cards, reason) in [
            ("1m\nR1 n1 0 0", "grounded linear RC"),
            ("1m\nR1 n1 0 NaN", "non-finite"),
            ("1m\nC1 n1 0 0", "finite positive"),
            ("1m\nC1 n1 0 NaN", "non-finite"),
            ("0", "finite positive"),
            ("-1m", "finite positive"),
            ("NaN", "non-finite"),
            ("pwl(0 1m 1p NaN)\n.tran 1p 10p", "non-finite"),
            ("pulse(1m NaN 0 1p 1p 2p 5p)\n.tran 1p 10p", "non-finite"),
            ("pwl(0 1m 1p 0)\n.tran 1p 10p", "finite positive"),
            ("sin(1m -0.5m 1g)\n.tran 1p 10p", "finite positive"),
            ("sin(1m 1m 1g)\n.tran 1p 10p", "finite positive"),
            ("sin(1m 2m 1g)\n.tran 1p 10p", "finite positive"),
            (
                "sin(1m 0.5m 1g 0 -1)\n.tran 1p 10p",
                "nonnegative SIN damping",
            ),
            ("sin(1m 0.5m 1g 0 NaN)\n.tran 1p 10p", "non-finite"),
            (
                "pulse(1m -1m 0 1p 1p 2p 5p)\n.tran 1p 10p",
                "finite positive",
            ),
        ] {
            reject(&flags, cards, reason);
        }
        let wires = fs::read_to_string(&flags["--parasitics"])?;
        for (card, reason) in [
            ("Rbad n1 n3 0", "invalid parasitic RC"),
            ("Rbad n1 n3 NaN", "non-finite"),
            ("Rbad n1 n1 1", "distinct ends"),
            ("Cbad n1 0 0", "finite positive capacitances"),
            ("Cbad n1 n3 0", "finite positive capacitances"),
            ("Cbad n1 0 NaN", "non-finite"),
        ] {
            fs::write(&flags["--parasitics"], format!("{wires}{card}\n"))?;
            reject(&flags, "1m", reason);
        }
        Ok(())
    }

    #[test]
    fn amg_rejects_unsupported_transient_options() -> Result<()> {
        let (_dir, flags) = small_grid()?;
        reject(&flags, "1m\n.tran 1p 10p uic", ".tran UIC");
        for analysis in [
            ".ic V(n1)=1m\n.tran 1p 10p",
            "C1 n1 0 1p ic=1m\n.tran 1p 10p",
            ".option method=gear\n.tran 1p 10p",
        ] {
            reject(&flags, &format!("1m\n{analysis}"), "TR-BDF2 from DC");
        }
        Ok(())
    }

    #[test]
    fn amg_rejects_nonfinite_and_unconverged_results() -> Result<()> {
        let options = amg::Options::default();
        let solution = |v, relative_residual, relative_kcl| amg::Solution {
            voltage: vec![1., v, 0.],
            currents: vec![],
            iterations: 1,
            relative_residual,
            relative_kcl,
        };
        check_amg_solution(&solution(0., options.tol_r, options.tol_i), options)?;
        assert!(check_amg_solution(&solution(0., options.tol_r.next_up(), 0.), options).is_err());
        assert!(check_amg_solution(&solution(0., 0., options.tol_i.next_up()), options).is_err());
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for x in [
                solution(bad, 0., 0.),
                solution(0., bad, 0.),
                solution(0., 0., bad),
            ] {
                let err = check_amg_solution(&x, options).unwrap_err();
                assert_eq!(crate::outcome::classify(err.as_ref()), crate::Exit::Exec);
            }
            assert!(amg_norm(&[1., bad, 2.]).is_err());
            assert!(amg_step_error(&Config::default(), &[0.], &[bad], &[0.]).is_err());
        }
        // The two subtractions overflow before the defect is normalized.
        let huge = f64::MAX;
        let err = amg_step_error(&Config::default(), &[huge], &[-huge], &[-huge]).unwrap_err();
        assert!(err.to_string().contains("non-finite step error"));
        Ok(())
    }

    #[test]
    fn amg_rejects_discontinuities_and_mismatched_dc() -> Result<()> {
        let (_dir, flags) = small_grid()?;
        for (wave, reason) in [
            ("pulse(1m 2m 0 1p 1p 8p 5p)", "time-resolvable"),
            ("pulse(1m 2m 0 1p 1p 10p 10p)", "time-resolvable"),
            ("sin(1m 0.1m 1e22)", "time-resolvable"),
            ("pwl(0 1m 0 2m 5p 3m)", "unsupported AMG waveform"),
            ("pwl(0 1m 5p 2m 5p 1m)", "unsupported AMG waveform"),
            ("pwl(0 1m 5p 2m) r=0", "unsupported AMG waveform"),
            ("exp(1m 2m 1p 1p 5p 1p)", "unsupported AMG waveform"),
            (
                "dc 2m pulse(1m 2m 0 1p 1p 2p 5p)",
                "continuous start from DC",
            ),
            ("pwl(0 1m 5p 2m) dc 2m", "continuous start from DC"),
            // The aggregate injection is unchanged, but both sources jump.
            (
                "dc 2m pwl(0 1m 5p 2m)\nI2 ret n2 dc 2m pwl(0 1m 5p 2m)",
                "continuous start from DC",
            ),
        ] {
            reject(&flags, &format!("{wave}\n.tran 1p 10p"), reason);
        }
        Ok(())
    }

    #[test]
    fn adaptive_step_near_minimum_cannot_skip_bisection() -> Result<()> {
        let (_dir, mut flags) = rail("R1 n0 load 1 W=1u layer=M1\n")?;
        // The first step is 1% of the print step. Split a 4e-21 s ramp so
        // the 1.5e-21 s interval touches only the left or only the right corner.
        for solver in ["direct", "amg"] {
            flags.insert("--solver".into(), solver.into());
            for step in ["1.5e-19", "2.5e-19"] {
                let deck = format!(
                    "Rpad n0 0 1\nI1 load 0 pwl(0 1m 4e-21 2m)\n.option method=trbdf2\n.tran {step} 1e-18"
                );
                let report = run_rail(&flags, &deck, Status::Inconclusive)?;
                assert!(matches!(report["time_resolved"], json::Json::False));
            }
        }
        Ok(())
    }

    #[test]
    fn amg_resolution_tracks_accepted_steps() -> Result<()> {
        let (_dir, flags) = small_grid()?;
        for source in ["dc 1m pulse(1m 2m 0 1p 1p 2p 5p)", "dc 1m pwl(0 1m 5p 2m)"] {
            let (status, report) = small_run(&flags, &format!("{source}\n.tran 1p 10p"))?;
            assert_eq!(status, Status::Pass);
            let report = json::parse(&report);
            assert!(matches!(report["time_resolved"], json::Json::True));
            close(0.004, report["ground_bounce_v"].number(), 1e-9);
        }
        let (status, report) = small_run(&flags, "pwl(0 1m 1e-22 2m 1p 3m)\n.tran 1p 10p")?;
        assert_eq!(status, Status::Unknown);
        assert!(matches!(
            json::parse(&report)["time_resolved"],
            json::Json::False
        ));

        // Equal opposing loads need no V-cycles and yield exactly zero.
        let (status, report) = small_run(&flags, "1m\nI2 ret n2 1m\n.tran 1p 10p")?;
        assert_eq!(status, Status::Pass);
        let report = json::parse(&report);
        close(0., report["ground_bounce_v"].number(), 1e-9);
        assert_eq!(report["amg_stats"]["v_cycles"].number(), 0.);
        for segment in report["segments"].array() {
            close(0., segment["i_avg_a"].number(), 1e-9);
        }
        Ok(())
    }

    #[test]
    fn strict_em_limits() {
        for value in [
            "0 A/m",
            "-1 A/m",
            "1",
            "NaN A/m",
            "inf A/m",
            "1e308 A/um",
            "1 A",
            "1 A/m extra",
        ] {
            assert!(parse_limits(&format!("[M1]\nrms=\"{value}\"")).is_err());
        }
        for extra in [
            "[m1]",
            "unknown=\"2 A/m\"",
            "peak=\"2 A/m\"",
            "avg=1",
            "[M2] junk",
        ] {
            assert!(parse_limits(&format!("[M1]\npeak=\"1 A/m\"\n{extra}")).is_err());
        }
        assert_eq!(
            verdict([Some(0.), Some(0.), Some(f64::NAN)], [Some(1.); 3], true),
            Status::Unknown
        );
        assert_eq!(
            verdict([None, None, Some(2.)], [Some(1.); 3], false),
            Status::Fail
        );
    }
}
