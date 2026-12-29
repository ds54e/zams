//! Standalone terminal-voltage audit shared by sim and check.
use crate::{
    deck::{self, Probe},
    json_number, outcome,
    probe_core::{voltage_difference, PrintGrid},
    Exit, Result,
};
use std::{io::Write, path::Path};
use zams_solve::{
    adjoint::TransientObjective,
    dwr_controller::{DwrIntervalWeight, DwrStepController},
    dwr_transient::{DwrTransientConfig, DwrTransientError, DwrTransientReport},
    Circuit, Config, Method, Node, Simulator, GROUND,
};

pub(crate) fn run(args: Vec<String>, json_flag: &str) -> Result<()> {
    // The full audit document is independent of the worker budget. Pass the
    // actual budget to both solves without claiming a serial run in provenance.
    if outcome::json() {
        let mut output = outcome::report();
        output.threads = None;
        if !output.csv_files.is_empty() {
            return Err("DWR reports a goal only. Use --json or -o FILE.json".into());
        }
    }
    let Some(flags) = crate::parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--probe",
            "--dwr-tol",
            "--dwr-max-rounds",
            "--threads",
            json_flag,
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        writeln!(std::io::stdout(), "{}", crate::help::DWR_HELP)?;
        return Ok(());
    };
    let path = Path::new(flags.get("--netlist").ok_or("DWR requires a deck")?);
    let label = flags
        .get("--probe")
        .ok_or("DWR requires --probe v(NODE[,REF])")?;
    let (probe, negative) = Probe::parse_pair(label)?;
    if !matches!(probe, Probe::Voltage(_)) {
        return Err("DWR requires a voltage probe v(NODE[,REF])".into());
    }
    let tol = crate::number(
        "--dwr-tol",
        flags.get("--dwr-tol").ok_or("missing --dwr-tol")?,
    )?;
    if !tol.is_finite() || tol <= 0. {
        return Err("--dwr-tol must be finite and positive".into());
    }
    let max_rounds = flags.get("--dwr-max-rounds").map_or(Ok(12), |s| {
        crate::integer::<usize>(s)
            .ok()
            .filter(|n| *n > 0)
            .ok_or("--dwr-max-rounds requires a positive integer")
    })?;
    let workers = flags
        .get("--threads")
        .map_or(Ok(1), |s| crate::analysis::worker_count("--threads", s))?;
    super::check_solver_environment()?;
    outcome::phase(Exit::Input);
    let deck = deck::load_transient_deck(path, &flags)?;
    if outcome::json() {
        let inputs = deck
            .inputs
            .iter()
            .map(|p| super::output_collision_key(p))
            .collect();
        for path in &outcome::report().json_files {
            super::check_destination(path, &inputs)?;
        }
    }
    let (stop, mesh, config) = pilot_mesh(&deck)?;
    let circuit = deck.circuit()?;
    if !deck.resistances(&circuit)?.is_empty() {
        return Err("DWR does not support behavioral resistors".into());
    }
    let p = deck.resolve(&probe, &circuit)?;
    let n = match negative {
        Some(name) => deck.resolve(&Probe::Voltage(name), &circuit)?,
        None => GROUND,
    };
    if p == GROUND || p == n {
        return Err("DWR requires a non-ground node and a distinct reference".into());
    }
    let objective = if n == GROUND {
        TransientObjective::Terminal(p)
    } else {
        TransientObjective::Differential { p, n }
    };
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;

    outcome::phase(Exit::Exec);
    let driver = DwrTransientConfig {
        qoi_tol: tol,
        max_rounds,
        workers,
        reference_qoi: None,
    };
    let report = driver
        .run(&circuit, &mesh, objective)
        .map_err(|e| match e {
            DwrTransientError::BudgetExhausted { .. } | DwrTransientError::Uncertified(_) => {
                Exit::Inconclusive.error(format!("{e} (tolerance {tol:e} V)"))
            }
            DwrTransientError::Solver(e) => outcome::execution(e),
        })?;
    let reference = replay(circuit, (p, n), stop, &driver, &report, config)?;
    publish(label, stop, tol, &report, reference)
}

fn pilot_mesh(deck: &deck::LoadedDeck) -> Result<(f64, Vec<f64>, Config)> {
    let (step, stop) = deck.tran.ok_or("DWR requires a .tran analysis")?;
    let config = deck.transient_config()?;
    if deck.uic || !deck.ic.is_empty() || !deck.capacitor_ic.is_empty() || deck.tran_start != 0. {
        return Err("DWR requires a .tran from zero with DC bias and no initial conditions".into());
    }
    if deck.options.contains_key("method") && config.method != Method::TrBdf2 {
        return Err("DWR requires TR-BDF2".into());
    }
    super::noise::reject_unsupported(deck, "DWR")?;
    if !crate::measure::modulation_jumps(deck)?.is_empty() {
        return Err("DWR does not support modulation jumps".into());
    }

    // Apply the usual rounding rule near tstop. The driver adds source
    // breakpoints and preserves them through all later bisections.
    let dt = step.min(config.max_step);
    let steps = (stop / dt).ceil() as usize;
    crate::limits::points("DWR initial mesh", steps)?;
    let grid = PrintGrid::new(0., dt, stop);
    let mut mesh = Vec::with_capacity(steps + 1);
    mesh.push(0.);
    for i in 1..steps {
        let t = grid.sample(i as u64, &config, &[]).0;
        if t < stop {
            mesh.push(t);
        }
    }
    mesh.push(stop);
    Ok((stop, mesh, config))
}

fn publish(
    label: &str,
    stop: f64,
    tol: f64,
    report: &DwrTransientReport,
    (reference, steps): (f64, u64),
) -> Result<()> {
    let change = reference - report.qoi_value;
    if !change.is_finite() || change.abs() > tol {
        return Err(Exit::Inconclusive.error(format!(
            "DWR replay difference {change:e} V did not meet tolerance {tol:e} V"
        )));
    }
    // At a settled node even the sign of J_ref - J_h can be round-off.
    // Allow a few dozen ulps at the replay voltage scale (1 V near zero).
    // Require the absolute sum to be small too, so cancellation cannot pass.
    let floor = 64. * f64::EPSILON * reference.abs().max(report.qoi_value.abs()).max(1.);
    let estimate = report.estimated_error.max(floor);
    if estimate > tol {
        return Err(Exit::Inconclusive.error(format!(
            "DWR replay round-off floor {floor:e} V exceeds tolerance {tol:e} V"
        )));
    }
    let bound = estimate.max(change.abs());
    let (effectivity, bound_ratio) = if bound <= floor {
        (None, None)
    } else {
        let index = report.estimated_qoi_error / change;
        let ratio = bound / change.abs();
        if !index.is_finite() || index <= 0. {
            return Err(Exit::Inconclusive.error("DWR effectivity is nonpositive or undefined"));
        }
        // With like-signed indicators the absolute sum is just the magnitude
        // of the leading-order correction. Test the discrepancy left after
        // that correction against the independent estimate. A missed ring
        // can exceed it by orders of magnitude even inside a loose tolerance.
        if !ratio.is_finite() || (change - report.estimated_qoi_error).abs() > estimate {
            return Err(Exit::Inconclusive.error(format!(
                "DWR replay difference {change:e} V is inconsistent with the estimated bound {estimate:e} V"
            )));
        }
        (Some(index), Some(ratio))
    };

    outcome::phase(Exit::Output);
    let mut check = outcome::Check::new(label, "dwr", Exit::Ok);
    check.value = Some(bound);
    check.unit = Some("V");
    check.max = Some(tol);
    check.margin = Some(tol - bound);
    check.t_s = Some(stop);
    outcome::check(check);
    let coarse = report.rounds[0];
    let fields = [
        ("probe", crate::quoted(label)),
        ("tstop", stop.to_string()),
        ("tolerance", tol.to_string()),
        ("coarse_goal", coarse.qoi_value.to_string()),
        ("coarse_eta_dwr", coarse.estimated_qoi_error.to_string()),
        ("coarse_bound", coarse.estimated_error.to_string()),
        ("coarse_steps", coarse.steps.to_string()),
        ("refined_goal", report.qoi_value.to_string()),
        ("refined_steps", report.final_steps.to_string()),
        ("eta_dwr", report.estimated_qoi_error.to_string()),
        ("certified_bound", bound.to_string()),
        ("rounds", report.adjoint_solves.to_string()),
        (
            "total_steps_all_rounds",
            report.total_steps_all_rounds.to_string(),
        ),
        ("reference_goal", reference.to_string()),
        ("reference_steps", steps.to_string()),
        ("effectivity_index", json_number(effectivity)),
        ("bound_ratio", json_number(bound_ratio)),
        ("digest", crate::quoted(&report.digest)),
    ];
    if !outcome::json() || outcome::report().sim_csv {
        let mut out = std::io::stdout().lock();
        write!(out, "PASS DWR")?;
        for (key, value) in &fields {
            write!(out, " {key}={value}")?;
        }
        writeln!(out)?;
    }
    for (key, value) in fields {
        outcome::field(key, value);
    }
    Ok(())
}

// Independently replay the primal from DC without mesh clocks or an adjoint.
// For second order, quartering h targets 1/16 of the error. The controller
// can ask for more subdivisions on the steps that most affect this voltage.
// The replay never enters the driver's mesh selection or adjoint work count.
// Keep LTE control active within the caps. Fixed subdivisions alone can
// damp away the very same oscillation missed by the adjoint mesh.
fn replay(
    circuit: Circuit,
    nodes: (Node, Node),
    stop: f64,
    driver: &DwrTransientConfig,
    report: &DwrTransientReport,
    config: Config,
) -> Result<(f64, u64)> {
    // Tighten loose deck settings for an independent reference. Do not
    // inherit charge or truncation factors that relax the LTE test.
    let config = Config {
        method: Method::TrBdf2,
        adaptive: true,
        initial_step: config.initial_step,
        max_step: config.max_step,
        rtol: config.rtol.min(1e-8),
        atol: config
            .atol
            .min(1e-11)
            .min((driver.qoi_tol / 100.).max(f64::MIN_POSITIVE)),
        osdi_workers: driver.workers,
        ..Config::default()
    };
    let weights = report
        .indicators
        .iter()
        .map(|s| DwrIntervalWeight {
            start: s.start,
            end: s.end,
            eta: s.signed,
        })
        .collect::<Vec<_>>();
    let target = (report.estimated_error / 16.).max(f64::MIN_POSITIVE);
    let controller = DwrStepController::new(weights, target, config.min_step, stop, 1.)?;
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    for s in &report.indicators {
        let h = s.end - s.start;
        let cap = controller
            .step_cap(s.start)
            .ok_or("missing DWR replay cap")?;
        let parts = (h / cap).ceil().max(4.) as usize;
        for i in 1..=parts {
            let end = if i == parts {
                s.end
            } else {
                s.start + h * (i as f64 / parts as f64)
            };
            if end - sim.time < sim.config.min_step {
                return Err(Exit::Inconclusive.error("DWR replay below simulator time resolution"));
            }
            sim.advance(end)
                .map_err(|e| Exit::Inconclusive.error(format!("uncertified DWR replay: {e}")))?;
        }
    }
    let rejected = sim.stats.rejection_reasons;
    if sim.time != stop || rejected.newton != 0 || rejected.ringing != 0 || rejected.other != 0 {
        return Err(Exit::Inconclusive.error("uncertified DWR replay"));
    }
    Ok((voltage_difference(&sim.x, nodes), sim.stats.accepted))
}
