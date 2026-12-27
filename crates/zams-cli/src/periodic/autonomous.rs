//! Find a phase section and a non-DC seed using the deck's startup transient.
use crate::{
    deck::{LoadedDeck, Probe},
    expr::scalar,
    Result,
};
use std::collections::{BTreeMap, VecDeque};
use zams_solve::{
    floquet::{AutonomousOrbit, AutonomousShooting, Shooting},
    Circuit, Method, Node, Simulator, GROUND,
};

const SEED_RTOL: f64 = 0.02;
const SETTLED_CYCLES: usize = 16;
const SETTLED_RTOL: f64 = 1e-3;

pub(crate) struct Options {
    pub probe: Probe,
    period: Option<f64>,
    start: f64,
    max_newton: usize,
    workers: usize,
    // Sensitivities and tuning curves can prescribe a common phase mesh.
    pub(crate) intervals: Option<usize>,
}

pub(super) fn start(flags: &BTreeMap<String, String>) -> Result<f64> {
    let start = flags.get("--start").map_or(Ok(0.), |s| scalar(s))?;
    if !start.is_finite() || start < 0. {
        return Err("--start must be nonnegative and finite".into());
    }
    Ok(start)
}

impl Options {
    pub fn parse(flags: &BTreeMap<String, String>) -> Result<Self> {
        Self::with_probe(flags, None)
    }

    pub(super) fn with_probe(
        flags: &BTreeMap<String, String>,
        card: Option<&String>,
    ) -> Result<Self> {
        if flags
            .get("--method")
            .is_some_and(|m| !m.eq_ignore_ascii_case("trbdf2"))
        {
            return Err("autonomous shooting requires --method trbdf2".into());
        }
        let period = flags.get("--period").map(|s| scalar(s)).transpose()?;
        if period.is_some_and(|p| !p.is_finite() || p <= 0.) {
            return Err("period guess must be positive and finite".into());
        }
        let start = start(flags)?;
        Ok(Self {
            probe: Probe::parse(flags.get("--probe").or(card).ok_or("missing --probe")?)?,
            period,
            intervals: None,
            start,
            workers: super::shooting_workers(flags)?,
            max_newton: flags
                .get("--max-newton")
                .map_or(Ok(12), |s| crate::integer(s))?,
        })
    }

    pub fn shoot(&self, deck: &LoadedDeck) -> Result<(AutonomousOrbit, Node)> {
        let (orbit, probe) = self.shoot_circuit(deck, deck.circuit()?)?;
        orbit.require_stable()?;
        Ok((orbit, probe))
    }

    pub(super) fn shoot_circuit(
        &self,
        deck: &LoadedDeck,
        circuit: Circuit,
    ) -> Result<(AutonomousOrbit, Node)> {
        let mut config = deck.transient_config()?;
        let stop = deck.tran.ok_or("missing .tran")?.1;
        if self.start >= stop {
            return Err("--start must precede the .tran stop time".into());
        }
        config.osdi_workers = self.workers;
        config.method = Method::TrBdf2;
        config.adaptive = false;
        if let Some(period) = self.period {
            config.max_step = config.max_step.min(period / 32.);
        }
        config.initial_step = config.max_step;
        let probe = deck.resolve(&self.probe, &circuit)?;
        if probe == GROUND {
            return Err("autonomous shooting requires a non-ground probe".into());
        }
        let resistances = deck.resistances(&circuit)?;
        let mut sim = resistances.start(circuit, config, vec![])?;
        resistances.advance(&mut sim, self.start)?;
        let (cross, estimate, swing) = seed(&mut sim, probe, stop, &resistances)?;
        // A nominal guess can be far outside Newton's basin at another corner.
        // Prefer the local estimate when successive cycles resolve the difference.
        let period = self
            .period
            .filter(|p| (p - estimate).abs() <= SEED_RTOL * estimate)
            .unwrap_or(estimate);
        // The published waveform has 2N intervals. Size it from the local
        // period and the deck's maximum step, retaining the 128/256 floor.
        let intervals = match self.intervals {
            Some(n) => n,
            None => {
                let min = (0.5 * period.max(estimate) / sim.config.max_step).ceil() as usize;
                min.max(128)
                    .checked_next_power_of_two()
                    .ok_or("autonomous shooting mesh size overflow")?
            }
        };
        // A refined tuning mesh also needs tighter closure, especially
        // for oscillators with slow amplitude restoration.
        let precision = (128. / intervals as f64).powi(3).max(0.01);
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period,
                max_newton: self.max_newton,
                atol: 1e-9 * precision,
                rtol: 2e-7 * precision,
            },
            probe,
            v_cross: cross,
            min_swing: swing * 0.25,
            intervals,
            mesh_rtol: 1e-3,
        };
        // A stiff internal link can lose digits when GMRES propagates
        // corrections scaled by very different endpoint voltages. Move
        // toward uniform scaling only on that stall. Each retry tightens
        // closure and repeats both meshes and the independent replay.
        let relative = cfg.shooting.rtol;
        let shoot = |v_cross| {
            let mut cfg = AutonomousShooting { v_cross, ..cfg };
            let mut result = AutonomousOrbit::shoot(&sim, cfg);
            for rtol in [relative / 8., relative / 64., 0.] {
                if !result.as_ref().is_err_and(gmres_stalled) {
                    break;
                }
                cfg.shooting.rtol = rtol;
                result = AutonomousOrbit::shoot(&sim, cfg);
            }
            result
        };
        let orbit = match shoot(cross) {
            // The seed is the endpoint just after the rising crossing.
            // Anchoring the section there eliminates the initial phase
            // residual. Stay inside the measured swing, away from extrema.
            Err(e) if gmres_stalled(&e) && (sim.x[probe.0] - cross).abs() < 0.1 * swing => {
                shoot(sim.x[probe.0])?
            }
            result => result?,
        };
        resistances.check_orbit(orbit.samples())?;
        Ok((orbit, probe))
    }
}

fn gmres_stalled(e: &zams_api::AmsError) -> bool {
    matches!(e, zams_api::AmsError::ProtocolViolation(s) if s == "periodic GMRES failed to converge")
}

struct Cycle {
    period: f64,
    low: f64,
    high: f64,
    section: Vec<f64>,
}

impl Cycle {
    fn agrees(&self, other: &Self, rtol: f64) -> bool {
        (self.period - other.period).abs() < rtol * self.period
            && (self.low - other.low)
                .abs()
                .max((self.high - other.high).abs())
                < rtol * (self.high - self.low)
    }

    fn settled(&self, other: &Self) -> bool {
        // A single tank can plateau while the relative phase or the
        // amplitude of a second tank still drifts. Compare the complete
        // state at the same rising crossing, including branch currents.
        self.agrees(other, SETTLED_RTOL)
            && self
                .section
                .iter()
                .zip(&other.section)
                .all(|(&x, &y)| (x - y).abs() <= 1e-9 + SETTLED_RTOL * x.abs().max(y.abs()))
    }
}

// Keep a fixed section while the DC level permits it. Compare each cycle
// with the entire recent history so small per-cycle growth accumulates.
fn seed(
    sim: &mut Simulator,
    probe: Node,
    stop: f64,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<(f64, f64, f64)> {
    let mut window = 32. * sim.config.max_step;
    let mut cross = sim.x[probe.0];
    let mut cycle_low = cross;
    let mut cycle_high = cross;
    let mut last_cross = None;
    let mut recent = VecDeque::with_capacity(SETTLED_CYCLES);
    while sim.time < stop {
        let end = (sim.time + window).min(stop);
        let mut low = sim.x[probe.0];
        let mut high = low;
        while sim.time < end {
            let (step, _) = sim.step(end)?;
            resistances.check_endpoint(sim, &step)?;
            let left = step.first[probe.0];
            let right = step.last[probe.0];
            low = low.min(right);
            high = high.max(right);
            cycle_low = cycle_low.min(right);
            cycle_high = cycle_high.max(right);
            if left < cross && right >= cross {
                let fraction = (cross - left) / (right - left);
                let hit = step.time_at(fraction);
                if let Some(last) = last_cross {
                    let period: f64 = hit - last;
                    let swing = cycle_high - cycle_low;
                    let cycle = Cycle {
                        period,
                        low: cycle_low,
                        high: cycle_high,
                        section: step
                            .first
                            .iter()
                            .zip(step.last.iter())
                            .map(|(&a, &b)| a + fraction * (b - a))
                            .collect(),
                    };
                    let settled = recent.len() == SETTLED_CYCLES
                        && recent.iter().all(|old| cycle.settled(old));
                    // For short decks use the last consistent pair when
                    // there is no longer time to observe another cycle.
                    let last_pair = stop - hit <= period
                        && recent
                            .back()
                            .is_some_and(|old| cycle.agrees(old, SEED_RTOL));
                    if (settled || last_pair)
                        && (cross - cycle_low).min(cycle_high - cross) > 0.15 * swing
                        && swing > 8. * (1e-9 + 2e-7 * cross.abs())
                    {
                        return Ok((cross, period, swing));
                    }
                    if recent.len() == SETTLED_CYCLES {
                        recent.pop_front();
                    }
                    recent.push_back(cycle);
                }
                last_cross = Some(hit);
                cycle_low = cross;
                cycle_high = right;
            }
        }
        // Keep timing and extrema across windows while the same section
        // remains inside the swing. Reacquire it if the DC level drifts.
        if (cross - low).min(high - cross) <= 0.15 * (high - low) {
            let next = low.midpoint(high);
            if next != cross {
                cross = next;
                last_cross = None;
                recent.clear();
                cycle_low = sim.x[probe.0];
                cycle_high = cycle_low;
            }
        }
        window *= 2.;
    }
    Err("no resolved periodic rising crossings before .tran stop; check oscillator startup, probe, step and stop time".into())
}

pub(crate) fn swing(orbit: &AutonomousOrbit, probe: Node) -> f64 {
    let (lo, hi) = orbit
        .samples()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (_, x)| {
            (lo.min(x[probe.0]), hi.max(x[probe.0]))
        });
    hi - lo
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_solve::{CircuitBuilder, Config, Source};

    #[test]
    fn seed_retains_complete_cycles_across_window_boundaries() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let node = builder.node("out");
        let wave = (0..=16)
            .map(|i| {
                let value = [0., 1., 0., -1.][i % 4];
                (i as f64 / 4., value)
            })
            .collect();
        builder.voltage(node, GROUND, Source::Pwl(wave));
        let config = Config {
            max_step: 1. / 32.,
            initial_step: 1. / 32.,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(builder.build()?, config, vec![], true)?;
        // Windows end at 1, 3 and 3.25 s. No window contains three rises.
        let checks = crate::devices::resistance::Resistances::bind(&[], &sim.circuit)?;
        let (level, period, swing) = seed(&mut sim, node, 3.25, &checks)?;
        assert_eq!((level, period, swing), (0., 1., 2.));
        Ok(())
    }
}
