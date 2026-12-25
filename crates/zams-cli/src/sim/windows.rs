//! Bridge the solver's ordered, accepted right limits to the sim writers.
//! A clock stop can change an adaptive trajectory. Keep the original start
//! until we know the windows can supply the requested samples unchanged.

use super::{LoadedDeck, PrintGrid, Probe};
use crate::devices::Extra;
use crate::{measure, number, outcome::input, Result};
use std::io::{self, Write};
use zams_solve::{
    window::{run_parareal_windows, Seam, WindowConfig},
    Simulator, GROUND,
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

// Accepted recordings and voltage measurements can use right limits alone
// when no device can add a second state at the same time. In particular a
// capacitor on a driven plate can jump the source current at a slope change.
fn continuous(deck: &LoadedDeck, sim: &Simulator) -> bool {
    let c = &sim.circuit;
    deck.ic.is_empty()
        && !deck.uic
        && deck.extra.is_empty()
        && deck.parasitics.is_none()
        && !c.traits().osdi
        && deck
            .element_kinds()
            .all(|k| matches!(k, 'v' | 'i' | 'r' | 'c' | 'm' | 'd'))
        && deck.source_cards().all(|(_, args, _)| {
            matches!(args, [value] if number("source", value).is_ok())
                || matches!(args, [name, ..] if name == "pulse")
                || matches!(args, [name, _] if name == "dc")
        })
        && c.fixed_capacitors().iter().all(|&(p, n, _)| {
            [p, n]
                .into_iter()
                .all(|pin| pin == GROUND || !c.is_prescribed_voltage(pin, GROUND))
        })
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
            || ((self.accepted || !readings.is_empty()) && !continuous(deck, sim))
        {
            return self.serial("two-sided samples required");
        }
        // Power integration and restart currents use the original dense step.
        if deck
            .measures
            .iter()
            .filter(|m| m.analysis == "tran")
            .flat_map(|m| m.signals())
            .flatten()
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
