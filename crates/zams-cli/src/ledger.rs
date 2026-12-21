//! A strobe error ledger and its device/window breakdown.
mod device;
mod extra;
use crate::deck::{load_transient_deck, Probe};
use crate::{expr::scalar, parse_flags, Result};
use std::{io::Write, path::Path};
use zams_solve::{
    adjoint::{DefectEvaluator, ErrorLedger, LedgerWindow},
    Circuit, Node, GROUND,
};

const HELP: &str = "Usage: zams ledger --netlist FILE (--probe EXPR | --vdiff P,N) [OPTIONS]

Estimate the signed numerical error at a strobe on a replay-checked transient path.
  --probe EXPR        Measure v(node) or i(branch)
  --vdiff P,N         Measure v(P) - v(N)
  --strobe SEC        Measurement time (default .tran stop)
  --threshold VALUE   Check a terminal decision in the measurement's units

Estimated prints the nominal value +- the magnitude of the first-order error estimate.
An ambiguous decision or event path prints Uncertified and its reason.
The window table gives signed corrections to the requested measurement (reference minus nominal).
Device blame is in the selected probe's units. Each window's strobe error is split
by how each device transmits that error to the probe, using its linearized MNA
stamp G + C/h at the strobe (h = last step).
Rows for each window sum to its signed correction. The remainder covers shared
circuit constraints and roundoff. All projections use the same full residual support.
The independent replay tightens integration tolerances and halves the step limits.
Native model paths in the deck must point to trusted libraries.";

#[derive(Clone, Copy)]
struct Terminals(Node, Node);

impl Terminals {
    fn objective(self, dimension: usize) -> Vec<f64> {
        let mut objective = vec![0.; dimension];
        for (node, weight) in [(self.0, 1.), (self.1, -1.)] {
            if node != GROUND {
                objective[node.0] += weight;
            }
        }
        objective
    }
}

fn node(circuit: &Circuit, name: &str) -> Result<Node> {
    circuit
        .probe_node(name.trim())
        .ok_or_else(|| format!("unknown node {name:?}").into())
}

fn write_windows(
    out: &mut impl Write,
    windows: &[LedgerWindow],
    label: &str,
    scale: f64,
) -> Result<()> {
    for w in windows {
        writeln!(
            out,
            "{label}{:.17e} | {:.17e} | {:+.17e}",
            w.start,
            w.end,
            scale * w.correction
        )?;
    }
    Ok(())
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = parse_flags(
        args,
        &["--netlist", "--probe", "--vdiff", "--strobe", "--threshold"],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let deck = load_transient_deck(path, &flags)?;
    crate::sim::noise::reject_unsupported(&deck, "ledger")?;
    let (_, stop) = deck.tran.ok_or("ledger requires a .tran deck")?;
    let strobe = flags.get("--strobe").map_or(Ok(stop), |v| scalar(v))?;
    if !(stop.is_finite() && 0. < strobe && strobe <= stop) {
        return Err("require 0 < strobe <= finite .tran stop".into());
    }
    let threshold = flags.get("--threshold").map(|v| scalar(v)).transpose()?;
    let config = deck.transient_config()?;
    let mut refined = config.clone();
    refined.max_step = 0.5 * config.max_step.min(strobe);
    refined.initial_step = 0.5 * config.initial_step.min(strobe);
    refined.min_step = (0.5 * config.min_step).min(refined.max_step);
    refined.rtol *= 0.25;
    refined.atol *= 0.25;
    refined.trtol = config.trtol.map(|v| 0.25 * v);
    let start = |config| {
        let circuit = deck.circuit()?;
        let resistances = deck.resistances(&circuit)?;
        crate::sim::start_transient(&deck, circuit, config, &resistances)
    };
    let mut nominal = start(config)?;
    device::validate(&nominal.circuit)?;
    let (label, unit, target) = match (flags.get("--probe"), flags.get("--vdiff")) {
        (Some(s), None) => {
            let probe = Probe::parse(s)?;
            let unit = if matches!(probe, Probe::Current(_)) {
                "A"
            } else {
                "V"
            };
            (
                probe.to_string(),
                unit,
                Terminals(deck.resolve(&probe, &nominal.circuit)?, GROUND),
            )
        }
        (None, Some(s)) => {
            let (p, n) = s.split_once(',').ok_or("--vdiff requires P,N")?;
            let pair = Terminals(node(&nominal.circuit, p)?, node(&nominal.circuit, n)?);
            if pair.0 == pair.1 {
                return Err("--vdiff requires distinct nodes".into());
            }
            (format!("v({},{})", p.trim(), n.trim()), "V", pair)
        }
        _ => return Err("supply exactly one of --probe and --vdiff".into()),
    };
    let mut replay = start(refined)?;
    let nominal_start = nominal.snapshot()?;
    let replay_start = replay.snapshot()?;
    let objective = target.objective(nominal.x.len());
    // Common support makes the window estimate linear in the readout. An
    // independently selected top-32 mask for every device would break additivity.
    let mut evaluator = DefectEvaluator {
        active: (0..objective.len()).map(Node).collect(),
        decision_threshold: threshold,
    };
    let measurement = evaluator.evaluate(&mut nominal, &mut replay, strobe, &objective)?;
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let (value, correction, windows) = match measurement {
        ErrorLedger::Uncertified(reason) => {
            writeln!(out, "Uncertified {label} at {strobe:e} s: {reason:?}")?;
            return Ok(out.flush()?);
        }
        ErrorLedger::Estimated {
            value,
            correction,
            windows,
        } => (value, correction, windows),
    };
    let last = windows.last().ok_or("ledger returned no time windows")?;
    let weights = device::weights(&deck, &nominal, &objective, last.end - last.start)?;
    writeln!(
        out,
        "Estimated {label} at {strobe:e} s = {value:.17e} +- {:.17e} {unit} (first-order estimate)",
        correction.abs()
    )?;
    writeln!(
        out,
        "Window start (s) | Window end (s) | Signed correction ({unit})"
    )?;
    write_windows(&mut out, &windows, "", 1.)?;

    writeln!(
        out,
        "Device | Window start (s) | Window end (s) | Strobe stamp contribution ({unit})"
    )?;
    evaluator.decision_threshold = None;
    let mut remainder: Vec<_> = windows.iter().map(|w| w.correction).collect();
    for device in weights {
        let mut projection = vec![0.; objective.len()];
        for (node, weight) in device.terms {
            projection[node.0] += weight;
        }
        let label = format!("{} | ", deck.display_name(&device.name));
        // A multiple of the selected readout needs no additional reverse sweep.
        let scale = objective
            .iter()
            .zip(&projection)
            .find(|(o, _)| **o != 0.)
            .map_or(0., |(o, p)| p / o);
        if projection
            .iter()
            .zip(&objective)
            .all(|(p, o)| *p == scale * o)
        {
            write_windows(&mut out, &windows, &label, scale)?;
            for (r, w) in remainder.iter_mut().zip(&windows) {
                *r -= scale * w.correction;
            }
            continue;
        }
        nominal.restore(&nominal_start)?;
        replay.restore(&replay_start)?;
        match evaluator.evaluate(&mut nominal, &mut replay, strobe, &projection)? {
            ErrorLedger::Estimated {
                windows: device_windows,
                ..
            } => {
                if device_windows.len() != windows.len()
                    || device_windows
                        .iter()
                        .zip(&windows)
                        .any(|(d, w)| d.start != w.start || d.end != w.end)
                {
                    return Err("device replay changed the ledger mesh".into());
                }
                write_windows(&mut out, &device_windows, &label, 1.)?;
                for (r, w) in remainder.iter_mut().zip(device_windows) {
                    *r -= w.correction;
                }
            }
            ErrorLedger::Uncertified(reason) => writeln!(out, "{label}Uncertified {reason:?}")?,
        }
    }
    for (w, residual) in windows.iter().zip(remainder) {
        if residual != 0. {
            writeln!(
                out,
                "[remainder] | {:.17e} | {:.17e} | {residual:+.17e}",
                w.start, w.end
            )?;
        }
    }
    Ok(out.flush()?)
}
