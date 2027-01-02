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
    // Only automatic oscillator sensitivities opt into mesh retries.
    pub(crate) refine_to: usize,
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
            refine_to: 0,
            start,
            workers: super::shooting_workers(flags)?,
            max_newton: flags
                .get("--max-newton")
                .map_or(Ok(12), |s| crate::integer(s))?,
        })
    }

    pub(crate) fn validated_stop(&self, deck: &LoadedDeck) -> Result<f64> {
        let stop = deck
            .tran
            .ok_or_else(|| crate::outcome::input("missing .tran"))?
            .1;
        if self.start >= stop {
            return Err(crate::Exit::Usage.error("--start must precede the .tran stop time"));
        }
        Ok(stop)
    }

    pub fn shoot(&self, deck: &LoadedDeck) -> Result<(AutonomousOrbit, Node)> {
        let (orbit, probe) = self.shoot_circuit(
            deck,
            deck.circuit().map_err(crate::outcome::input_source)?,
            false,
        )?;
        if self.refine_to == 0 {
            orbit.require_stable()?;
        }
        Ok((orbit, probe))
    }

    pub(crate) fn shoot_circuit(
        &self,
        deck: &LoadedDeck,
        circuit: Circuit,
        white_noise: bool,
    ) -> Result<(AutonomousOrbit, Node)> {
        let stop = self.validated_stop(deck)?;
        let mut config = deck.transient_config().map_err(crate::outcome::input)?;
        config.osdi_workers = self.workers;
        config.method = Method::TrBdf2;
        config.adaptive = false;
        if let Some(period) = self.period {
            config.max_step = config.max_step.min(period / 32.);
        }
        config.initial_step = config.max_step;
        let probe = deck
            .resolve(&self.probe, &circuit)
            .map_err(crate::outcome::input)?;
        if probe == GROUND {
            return Err(crate::outcome::input(
                "autonomous shooting requires a non-ground probe",
            ));
        }
        let resistances = deck.resistances(&circuit)?;
        let mut sim = resistances.start(circuit, config, vec![])?;
        resistances.advance(&mut sim, self.start)?;
        let (cross, estimate, swing, crossings) = seed(&mut sim, probe, stop, &resistances)?;
        sim.circuit.settle_startup_pulses(sim.time, stop);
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
        let shoot = |v_cross, crossings, period| {
            let cfg = self.section(intervals, period, probe, v_cross, swing * 0.25);
            self.shoot_mesh(&sim, cfg, crossings, white_noise)
        };
        let mut count = crossings;
        let orbit = loop {
            let guess = period / (crossings / count) as f64;
            let result = match shoot(cross, count, guess) {
                // The seed is the endpoint just after the rising crossing.
                // Anchoring the section there eliminates the initial phase
                // residual. Stay inside the measured swing, away from extrema.
                Err(e) if gmres_stalled(&e) && (sim.x[probe.0] - cross).abs() < 0.1 * swing => {
                    shoot(sim.x[probe.0], count, guess)
                }
                result => result,
            };
            // Interpolation of small startup currents can suggest a multiple
            // of the period. Retry only a proper divisor identified by the
            // full-state return check, with fresh solves on both meshes.
            if let Err(e) = &result {
                // White-noise refinement can now reach the transverse
                // stability check before shooting_phase_response does.
                // Keep its execution error classification in both paths.
                if matches!(e, zams_api::AmsError::FloquetUnresolved(_)) {
                    return Err(crate::outcome::execution(e));
                }
                if let Some(shorter) = shorter_return(e, count) {
                    count = shorter;
                    continue;
                }
            }
            break result?;
        };
        resistances.check_orbit(orbit.samples())?;
        Ok((orbit, probe))
    }

    pub(crate) fn section(
        &self,
        intervals: usize,
        period: f64,
        probe: Node,
        v_cross: f64,
        min_swing: f64,
    ) -> AutonomousShooting {
        // A finer mesh also needs tighter closure, especially for
        // oscillators with slow amplitude restoration.
        let precision = (128. / intervals as f64).powi(3).max(0.01);
        AutonomousShooting {
            shooting: Shooting {
                period,
                max_newton: self.max_newton,
                atol: 1e-9 * precision,
                rtol: 2e-7 * precision,
            },
            probe,
            v_cross,
            min_swing,
            intervals,
            mesh_rtol: 1e-3,
        }
    }

    pub(crate) fn shoot_mesh(
        &self,
        sim: &Simulator,
        mut cfg: AutonomousShooting,
        crossings: usize,
        white_noise: bool,
    ) -> zams_solve::Result<AutonomousOrbit> {
        loop {
            // A stiff internal link can lose digits when GMRES propagates
            // corrections scaled by very different endpoint voltages. Move
            // toward uniform scaling only on that stall.
            let relative = cfg.shooting.rtol;
            // One percent in diffusion bounds the mesh change in the
            // white phase-noise skirt to about 0.044 dB. Reuse startup while
            // refining the shooting mesh independently of the print grid.
            let solve = |mut cfg: AutonomousShooting| loop {
                let result = AutonomousOrbit::shoot_checked(
                    sim,
                    cfg,
                    crossings,
                    white_noise.then_some(0.01),
                );
                if white_noise
                    && cfg.intervals < 8192
                    && matches!(result, Err(zams_api::AmsError::NoiseUnresolved(_)))
                {
                    cfg.intervals *= 2;
                    continue;
                }
                break result;
            };
            let mut result = solve(cfg);
            for rtol in [relative / 8., relative / 64., 0.] {
                if !result.as_ref().is_err_and(gmres_stalled) {
                    break;
                }
                cfg.shooting.rtol = rtol;
                result = solve(cfg);
            }
            // The first mesh may be too coarse even for the stage Newton
            // solves. Keep retries inside the same startup and phase section.
            // A fixed --intervals pair and a resolved unstable cycle remain
            // terminal. Every new pair must pass the transverse check.
            if self.refine_to == 0 {
                return result;
            }
            let result = result.and_then(|orbit| {
                orbit.require_stable()?;
                Ok(orbit)
            });
            if !result.as_ref().is_err_and(mesh_limited) {
                return result;
            }
            if cfg.intervals >= self.refine_to {
                return result.map_err(|e| {
                    zams_api::AmsError::FloquetUnresolved(format!(
                        "{e}, try a finer mesh with --intervals"
                    ))
                });
            }
            cfg = self.section(
                2 * cfg.intervals,
                cfg.shooting.period,
                cfg.probe,
                cfg.v_cross,
                cfg.min_swing,
            );
        }
    }
}

fn mesh_limited(e: &zams_api::AmsError) -> bool {
    use zams_api::AmsError;
    match e {
        AmsError::FloquetUnresolved(_) => true,
        AmsError::ProtocolViolation(message) => {
            message.starts_with("autonomous N/2N mesh disagreement:")
                || message.starts_with("autonomous shooting did not close")
                || matches!(
                    message.lines().next(),
                    Some("Newton iteration limit" | "autonomous Newton line search failed")
                )
                || gmres_stalled(e)
        }
        _ => false,
    }
}

fn shorter_return(e: &zams_api::AmsError, count: usize) -> Option<usize> {
    let zams_api::AmsError::ProtocolViolation(message) = e else {
        return None;
    };
    let n: usize = message
        .strip_prefix("autonomous state repeats at crossing ")?
        .strip_suffix(&format!(" of {count}, use a shorter period"))?
        .parse()
        .ok()?;
    (n > 0 && n < count && count.is_multiple_of(n)).then_some(n)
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

    fn repeats(&self, other: &Self, rtol: f64) -> bool {
        // A single tank can plateau while the relative phase or the
        // amplitude of a second tank still drifts. Compare the complete
        // state at the same rising crossing, including branch currents.
        self.agrees(other, rtol)
            && self
                .section
                .iter()
                .zip(&other.section)
                .all(|(&x, &y)| (x - y).abs() <= 1e-9 + rtol * x.abs().max(y.abs()))
    }

    fn last_period(&self, recent: &VecDeque<Self>) -> Option<(f64, usize)> {
        // A multiplier can cross the same probe section several times per
        // orbit. Find the shortest return of the circuit, checking the
        // intervening crossings against the preceding orbit as well.
        let cycles = std::iter::once(self).chain(recent.iter().rev());
        let mut period = 0.;
        for (i, cycle) in cycles.clone().take(recent.len().div_ceil(2)).enumerate() {
            period += cycle.period;
            let count = i + 1;
            if cycles
                .clone()
                .take(count)
                .zip(cycles.clone().skip(count))
                .all(|(a, b)| a.repeats(b, SEED_RTOL))
            {
                return Some((period, count));
            }
        }
        // Short or still-settling transients may only resolve the probe.
        recent
            .back()
            .filter(|old| self.agrees(old, SEED_RTOL))
            .map(|_| (self.period, 1))
    }
}

// Keep a fixed section while the DC level permits it. Compare each cycle
// with the entire recent history so small per-cycle growth accumulates.
fn seed(
    sim: &mut Simulator,
    probe: Node,
    stop: f64,
    resistances: &crate::devices::resistance::Resistances,
) -> Result<(f64, f64, f64, usize)> {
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
                        && recent.iter().all(|old| cycle.repeats(old, SETTLED_RTOL));
                    if (cross - cycle_low).min(cycle_high - cross) > 0.15 * swing
                        && swing > 8. * (1e-9 + 2e-7 * cross.abs())
                    {
                        if settled {
                            return Ok((cross, period, swing, 1));
                        }
                        // Unevenly spaced crossings can leave a short interval
                        // just before a long final stretch with no more hits.
                        let longest = recent.iter().map(|old| old.period).fold(period, f64::max);
                        if stop - hit <= longest {
                            if let Some((full, crossings)) = cycle.last_period(&recent) {
                                return Ok((cross, full, swing, crossings));
                            }
                        }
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
    fn seed_handles_a_short_interval_before_the_last_long_gap() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let node = builder.node("out");
        let wave = [0., 1., 3., 4., 6., 7., 9.]
            .into_iter()
            .flat_map(|t| [(t - 0.25, -1.), (t, 0.), (t + 0.25, 1.)])
            .skip(1)
            .collect();
        builder.voltage(node, GROUND, Source::Pwl(wave));
        let config = Config {
            max_step: 1. / 32.,
            initial_step: 1. / 32.,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(builder.build()?, config, vec![], true)?;
        let checks = crate::devices::resistance::Resistances::bind(&[], &sim.circuit)?;
        // The last rise at 7 s is 1 s after the previous rise and 2 s before the next.
        let (_, period, _, crossings) = seed(&mut sim, node, 8.5, &checks)?;
        assert_eq!((period, crossings), (3., 2));
        Ok(())
    }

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
        let (level, period, swing, crossings) = seed(&mut sim, node, 3.25, &checks)?;
        assert_eq!(crossings, 1);
        assert_eq!((level, period, swing), (0., 1., 2.));
        Ok(())
    }
}
