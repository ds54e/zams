//! Bridge the solver's ordered, accepted right limits to the sim writers.
//! A clock stop can change an adaptive trajectory. Keep the original start
//! until we know the windows can supply the requested samples unchanged.

use super::{LoadedDeck, PrintGrid, Probe};
use crate::devices::Extra;
use crate::{measure, number, outcome::input, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, Write};
use zams_solve::{
    window::{run_parareal_windows, Seam, WindowConfig},
    Circuit, Method, Node, Simulator, GROUND,
};

const FLAG: &str = "--clock-period";

// This operand is a simulation input even when missing. The common option
// parser classifies missing operands as usage errors.
pub(super) fn take_period(args: &mut Vec<String>) -> Result<Option<f64>> {
    let Some(i) = args.iter().position(|a| a == FLAG) else {
        return Ok(None);
    };
    let value = args
        .get(i + 1)
        .filter(|s| !s.starts_with("--"))
        .ok_or_else(|| input("missing value for --clock-period"))?;
    let period = number(FLAG, value).map_err(input)?;
    if period <= 0. {
        return Err(input("--clock-period requires a positive finite time"));
    }
    args.drain(i..=i + 1);
    if args.iter().any(|a| a == FLAG) {
        return Err(input("repeated option --clock-period"));
    }
    for flag in [
        "--actimes",
        "--stbtimes",
        "--incremental",
        "--restart",
        "--restore",
        "--save-state",
        "--checkpoint-on-failure",
        "--forensics-out",
        "--checkpoint-in",
        "--checkpoint-out",
        "--flight-record",
    ] {
        if args.iter().any(|a| a == flag) {
            return Err(input(format!("{FLAG} cannot be combined with {flag}")));
        }
    }
    Ok(Some(period))
}

pub(super) fn plan(period: f64, stop: f64, workers: usize) -> Result<WindowConfig> {
    let mut periods = (stop / period) as usize;
    crate::limits::points(FLAG, periods)?;
    // The solver multiplies the period by the absolute window index. Never
    // overshoot a decimal tstop or force a separate one-ulp tail step.
    let end = periods as f64 * period;
    if periods > 0 && end != stop && stop - end <= 8. * f64::EPSILON * stop {
        periods -= 1;
    }
    Ok(WindowConfig {
        period,
        periods,
        workers,
        dither_v: 0.002,
    })
}

pub(super) struct Output<'a> {
    pub grid: &'a PrintGrid,
    pub accepted: bool,
    pub probes: bool,
    pub live: bool,
    pub verbose: bool,
}

// Mirror Circuit::capacitive_drives for the primitives admitted below.
// Either end of a PULSE voltage source can supply a charge row. Constant
// voltage drops and ideal jumpers transmit its slope, but ground ends a path.
fn pulse_driven_nodes(deck: &LoadedDeck, c: &Circuit) -> Option<BTreeSet<Node>> {
    let mut links = BTreeMap::<_, Vec<_>>::new();
    let mut pending = Vec::new();
    for e in deck.elements() {
        if !matches!(e.kind, 'v' | 'r') {
            continue;
        }
        let [p, n] = e.nodes.as_slice() else {
            return None;
        };
        let (p, n) = (c.node(p)?, c.node(n)?);
        if e.kind == 'r' {
            // Avoid searching the series branches for each literal R card.
            // For a model or a temperature correction use the stamped value.
            let jumper = match e.args.as_slice() {
                [r] if !deck.models.contains_key(r) => crate::expr::scalar(r).ok()? == 0.,
                _ => c.spice_resistor_probe(p, n, 0.).1.is_some(),
            };
            if !jumper {
                continue;
            }
        }
        if e.kind == 'v' && e.args.first()? == "pulse" {
            pending.extend([p, n]);
        } else if p != GROUND && n != GROUND {
            links.entry(p).or_default().push(n);
            links.entry(n).or_default().push(p);
        }
    }
    let mut driven = BTreeSet::new();
    while let Some(pin) = pending.pop() {
        if pin != GROUND && driven.insert(pin) {
            pending.extend(links.remove(&pin).unwrap_or_default());
        }
    }
    Some(driven)
}

// A projected outgoing current appears in step.first at the same time as
// the incoming endpoint. Windows retain only the endpoint at that time.
fn continuous(deck: &LoadedDeck, sim: &mut Simulator) -> Result<bool> {
    let c = &sim.circuit;
    if !deck.ic.is_empty()
        || deck.uic
        || !deck.extra.is_empty()
        || deck.parasitics.is_some()
        || c.traits().osdi
        || deck
            .element_kinds()
            .any(|k| !matches!(k, 'v' | 'i' | 'r' | 'c' | 'm' | 'd'))
        || deck.source_cards().any(|(_, args, _)| {
            !matches!(args, [name, ..] if name == "pulse")
                && crate::deck::dc_source_value(args).is_none()
        })
    {
        return Ok(false);
    }

    let cfg = &sim.config;
    if !cfg.adaptive {
        return Ok(true);
    }
    // Trap and Gear also project at changes in dQ/dV inside a capacitor
    // table. These can occur between source corners, even behind a resistor.
    if c.traits().nl_charge
        && matches!(cfg.method, Method::SpiceTrap | Method::Gear2)
        && deck.elements().iter().any(|e| {
            e.kind == 'c' && matches!(e.args.as_slice(), [name, _, _, _] if name == "table")
        })
    {
        return Ok(false);
    }
    // Reduced Gear can restart with TR-BDF2 at a source corner.
    let project_devices = c.traits().nl_charge
        && (matches!(cfg.method, Method::BackwardEuler | Method::TrBdf2)
            || (cfg.method == Method::Gear2 && cfg.reduced_newton && cfg.reduced_step_control));
    if !project_devices && c.fixed_capacitors().is_empty() {
        return Ok(true);
    }
    let Some(driven) = pulse_driven_nodes(deck, c) else {
        return Ok(false);
    };
    if driven.is_empty() {
        return Ok(true);
    }
    if !project_devices {
        return Ok(c
            .fixed_capacitors()
            .iter()
            .all(|&(p, n, cap)| cap == 0. || (!driven.contains(&p) && !driven.contains(&n))));
    }

    // The ledger enumerates structural storage rows, even when a device's
    // charge derivative vanishes at DC. Restore before either solve so the
    // diagnostic does not stay enabled or interfere with window checkpoints.
    let start = sim.snapshot()?;
    sim.enable_charge_ledger();
    let continuous = sim
        .charge_ledger()
        .is_some_and(|ledger| driven.iter().all(|&pin| ledger.get(pin).is_none()));
    sim.restore(&start)?;
    Ok(continuous)
}

impl Output<'_> {
    fn serial(&self, reason: &str) -> Result<()> {
        if self.verbose {
            writeln!(
                io::stderr(),
                "clock windows fallback=serial reason={reason}"
            )?;
        }
        Ok(())
    }

    pub(super) fn advance(
        &self,
        sim: &mut Simulator,
        config: WindowConfig,
        deck: &LoadedDeck,
        readings: &mut [measure::Reading],
        mut emit: impl FnMut(f64, &[f64]) -> Result<()>,
    ) -> Result<()> {
        if config.periods < 2 {
            return self.serial("fewer than two full periods");
        }
        let c = &sim.circuit;
        if self.live
            || sim.config.white_noise_seed.is_some()
            || c.has_delay_history()
            || (c.traits().osdi && sim.config.tral.is_some())
            || !deck.typed.is_empty()
        {
            return self.serial("live step history required");
        }
        // Print queries at a discontinuity can require the incoming value.
        let may_jump = || {
            c.has_discrete_switches()
                || c.next_pulse_reset(sim.time).is_some()
                || deck
                    .source_cards()
                    .any(|(_, args, _)| args.iter().any(|s| s == "pwl"))
                || deck
                    .extra
                    .iter()
                    .any(|(e, _)| matches!(e, Extra::FileSource { .. } | Extra::Behavior { .. }))
        };
        if ((self.probes || !readings.is_empty()) && may_jump())
            || ((self.accepted || !readings.is_empty()) && !continuous(deck, sim)?)
        {
            return self.serial("two-sided samples required");
        }
        // Power integration and restart currents use the original dense step.
        if deck
            .measures
            .iter()
            .filter(|m| m.analysis == "tran")
            .flat_map(|m| m.input_signals())
            .any(|s| !matches!(s.probe, Probe::Voltage(_)))
        {
            return self.serial("current measurement");
        }
        // Each fine solve retains all its accepted vectors. Avoid an already
        // oversized allocation even at the largest legal step.
        let stop = self.grid.end(&sim.config);
        let steps = (stop / sim.config.max_step).max(config.periods as f64);
        if steps * (32. + 8. * sim.x.len() as f64) > super::MAX_PREFIX_BYTES as f64 {
            return self.serial("window sample budget");
        }

        // A tiny off-grid period can schedule nearly a million solves that
        // the seam check below must discard. Keep the speculative diagnostics
        // for --verbose, but skip that work when the first stop rules it out.
        if !self.verbose
            && sim.time == 0.
            && sim.circuit.next_break(config.period.next_down()) != Some(config.period)
        {
            return self.serial("clock off the source grid");
        }

        let start = sim.snapshot()?;
        // An artificial clock stop can itself cause a live step to fail.
        // Retry on the original mesh, including its usual failure reporting.
        let run = match run_parareal_windows(sim, config) {
            Ok(run) => run,
            Err(error) => {
                sim.restore(&start)?;
                return self.serial(&format!("window solve failed ({error})"));
            }
        };
        let windows = &run.windows;
        if self.verbose {
            let certified = windows.iter().filter(|w| w.seam == Seam::Certified).count();
            writeln!(
                io::stderr(),
                "clock windows={} workers={} sweeps={} certified={} sequential={}",
                windows.len(),
                config.workers,
                run.fine_sweeps.len(),
                certified,
                windows.len() - 1 - certified
            )?;
            if let Some(reason) = windows.iter().find_map(|w| match w.seam {
                Seam::Sequential(reason) => Some(reason),
                _ => None,
            }) {
                writeln!(io::stderr(), "clock first_rejection={reason:?}")?;
            }
        }

        // A sequential seam already contains the live continuation to the
        // requested clock stops. Reuse it only if plain sim has the same
        // stops, otherwise restore the original adaptive mesh before output.
        if windows.iter().any(|w| {
            // Plain sim can coalesce pulse edges a few ulps apart.
            w.end < stop
                && (sim.circuit.next_break(w.end.next_down()) != Some(w.end)
                    || sim.circuit.next_break(w.end).is_some_and(|next| {
                        next <= stop && next - w.end <= 8. * f64::EPSILON * w.end
                    }))
        }) {
            sim.restore(&start)?;
            return self.serial("clock off the source grid");
        }

        // Never approximate an interior dense sample from endpoint values.
        // Check the whole grid before updating measurements or publishing.
        let samples = || windows.iter().flat_map(|w| &w.samples);
        let print = |index| self.grid.sample(index, &sim.config, &[]).0;
        if !self.accepted && self.probes {
            let mut index = self.grid.first_index();
            for (time, _) in samples() {
                let next = print(index);
                if next < *time {
                    sim.restore(&start)?;
                    return self.serial("dense print sample");
                }
                index += u64::from(next == *time);
            }
        }

        let mut index = self.grid.first_index();
        for (time, state) in samples() {
            measure::sample_state(readings, *time, state);
            if self.accepted {
                emit(*time, state)?;
            } else {
                // A statistics-only run needs only the time column.
                while print(index) <= *time {
                    let t = print(index);
                    emit(t, state)?;
                    if t == stop {
                        return Ok(());
                    }
                    index += 1;
                }
            }
        }
        Ok(())
    }
}
