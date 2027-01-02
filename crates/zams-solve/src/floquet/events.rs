//! Fixed-path Newton solves on one isolated strobe snapshot per mesh.
use super::*;
use crate::{
    adjoint::{GuardId, TiePolicy},
    Logic,
};
use std::sync::Arc;

type Section = Option<(GuardId, Logic)>;

/// Only constructed after both closed cycles pass the stability gate.
pub struct EventOrbit {
    /// Larger of the two deflated power-norm estimates. None for a full spectrum.
    pub remainder_estimate: Option<f64>,
    pub(super) forced: bool,
    pub coarse: PeriodicOrbit,
    pub refined: PeriodicOrbit,
    pub multipliers: Vec<Complex64>,
    pub refined_multipliers: Vec<Complex64>,
    /// Total corrections on both meshes, including stalled attempts.
    pub newton_iterations: usize,
}

struct Trial {
    orbit: PeriodicOrbit,
    map: Monodromy,
    closed: bool,
    endpoint: Arc<[f64]>,
}

impl Trial {
    fn small_correction(&self, dx: &[f64], scale: &[f64], cfg: Shooting) -> Result<bool> {
        if !dx.iter().all(|d| d.abs() <= 1.) {
            return Ok(false);
        }
        // A small correction relative to a winding's DC current can
        // account for the entire voltage ripple a quarter period later.
        // Check the physical correction at every sample, including jumps.
        let delta: Vec<_> = dx.iter().zip(scale).map(|(d, s)| d * s).collect();
        let mut samples = self.orbit.tape.samples();
        let mut small = true;
        let c = self.orbit.tape.initial_circuit();
        let (mut previous_time, mut previous) = samples.next().unwrap();
        let mut intervals = 0_f64;
        self.map.propagate_observed(&delta, None, |tangent| {
            let (t, state) = samples.next().unwrap();
            // During reverse recovery the voltage transition can take
            // just a few time ulps. Convert the accumulated time rounding
            // since the jump into sample units using the local secant.
            // As in smooth shooting, retain a 64-epsilon cancellation
            // floor and cap the allowance at 1% of the local excursion.
            // Exact jumps, winding states and the seam keep strict bounds.
            intervals = if t > previous_time {
                intervals + 1.
            } else {
                0.
            };
            let fraction = if t > previous_time && c.has_diffusion() {
                ((8. * intervals.sqrt()).max(64.) * f64::EPSILON * t.abs() / (t - previous_time))
                    .min(0.01)
            } else {
                0.
            };
            small &= tangent.iter().zip(state).enumerate().all(|(i, (d, x))| {
                let timing = if fraction > 0. && c.recovery_row(i) {
                    fraction * (x - previous[i]).abs()
                } else {
                    0.
                };
                d.abs() <= cfg.atol + cfg.rtol * x.abs() + timing
            });
            (previous_time, previous) = (t, state);
        })?;
        Ok(small)
    }
}

fn record(
    sim: &mut Simulator,
    period: f64,
    section: &Section,
    policy: TiePolicy,
) -> Result<CellTape> {
    if let Some((id, level)) = section {
        CellTape::section_with(sim, sim.time + 4. * period, id.clone(), *level, policy)
    } else {
        CellTape::record_with(sim, sim.time + period, &[], |_, _| vec![], policy)
    }
}

impl PeriodicOrbit {
    /// Solve on the configured fixed mesh and again at half the maximum step.
    /// For an autonomous section, period is an estimate for the search horizon.
    pub fn shoot_events(sim: &Simulator, cfg: Shooting, section: Section) -> Result<EventOrbit> {
        Self::event_pair(sim, cfg, section, false).map(|p| p.0)
    }

    pub(super) fn event_pair(
        sim: &Simulator,
        cfg: Shooting,
        section: Section,
        strobe: bool,
    ) -> Result<(EventOrbit, Option<[CellTape; 2]>)> {
        sim.circuit.reject_bjt_ptf("event shooting")?;
        if 0.5 * sim.config.max_step < sim.config.min_step
            || !cfg.period.is_finite()
            || cfg.period <= 0.
            || !cfg.atol.is_finite()
            || cfg.atol <= 0.
            || !cfg.rtol.is_finite()
            || cfg.rtol < 0.
            || !matches!(sim.config.method, Method::BackwardEuler | Method::TrBdf2)
            || sim.guards.iter().any(|g| g.tx != 0. || g.tx_x != 0.)
        {
            return Err(error("invalid event shooting configuration or delayed guard").into());
        }
        let mark = sim.snapshot()?;
        let mut iterations = 0;
        let mut attempt = |factor: f64, cuts: &mut Vec<f64>| {
            sim.with_isolated_replay(&mark, &mut None, |s| {
                s.prepare_event_shooting(factor, !strobe);
                let mut plates = Vec::new();
                if section.is_none() {
                    s.circuit.add_shooting_breaks(cuts);
                    s.stats.failures = Default::default();
                    plates = forced::prepare_replay(s, cfg.period)?;
                    s.align_forced_period(s.time + cfg.period, false);
                }
                let mut result = shoot_grid(s, cfg, &section, &mut iterations, strobe, cuts);
                if let Ok((orbit, ..)) = &mut result {
                    orbit.clock_currents = forced::ClockCurrents::project(
                        s,
                        cfg.period,
                        &plates,
                        orbit.tape.samples(),
                    )?;
                }
                Ok(result)
            })
        };
        // A switch can transfer the full inductor current to a tiny junction
        // capacitance. If a Newton stage fails, bisect locally and replay the
        // entire grid so every correction and tangent sees the same cuts.
        let mut solve = |factor| solve_with_cuts(|cuts| attempt(factor, cuts));
        // Refine both grids together. A local RHP mode only limits h,
        // never the verdict on the full cycle.
        let mut factor = 1.;
        let (coarse, multipliers, refined, refined_multipliers, a, b, ra, rb) = loop {
            let h = sim.config.max_step * factor;
            if factor < 1. / 1024. || h * 0.5 < sim.config.min_step {
                return Err(error("UNDECIDABLE growth resolution budget exhausted").into());
            }
            if sim.circuit.growth_resolved(sim.time, &sim.x, h)? {
                let (a, ma, ta, ra) = solve(factor)?;
                if oscillatory_damping(&a)?.is_some() {
                    let (b, mb, tb, rb) = solve(0.5 * factor)?;
                    if let Some(damping) = oscillatory_damping(&b)? {
                        b.tape.check_path(a.path())?;
                        stability(&ma, &mb, a.tape.step_count(), damping)?;
                        break (a, ma, b, mb, ta, tb, ra, rb);
                    }
                }
            }
            factor *= 0.5;
        };
        if let (Some(a), Some(b)) = (&a, &b) {
            b.check_path(a.path())?;
            if (coarse.period / refined.period - 1.).abs() > 1e-3 {
                return Err(error("hybrid shooting periods disagree on refined mesh").into());
            }
        }
        Ok((
            EventOrbit {
                forced: section.is_none(),
                remainder_estimate: ra.zip(rb).map(|(x, y)| x.max(y)),
                coarse,
                refined,
                multipliers,
                refined_multipliers,
                newton_iterations: iterations,
            },
            a.zip(b).map(|(coarse, fine)| [coarse, fine]),
        ))
    }
}

fn oscillatory_damping(orbit: &PeriodicOrbit) -> crate::Result<Option<f64>> {
    mesh_damping(
        orbit
            .tape
            .dense_steps()
            .map(|(c, s)| (c, s.end, s.end - s.start, s.last, s.method)),
    )
}

pub(super) fn mesh_damping<'a>(
    steps: impl Iterator<Item = (&'a crate::Circuit, f64, f64, Arc<[f64]>, Method)>,
) -> crate::Result<Option<f64>> {
    let mut previous = None;
    let mut damping = 0.;
    for (c, end, h, state, method) in steps {
        // A linear segment has the same pencil until the next jump.
        let omega = match previous {
            Some((last, width, omega))
                if !c.traits().nonlinear() && std::ptr::eq(c, last) && width >= h =>
            {
                omega
            }
            _ => {
                let omega = if let Some(omega) = c.resolved_growth_frequency(end, &state, h)? {
                    omega
                } else {
                    // A redundant charge direction can split into a false
                    // growing pole in a shifted inverse. Recheck the finite
                    // pencil, retaining the same growth and damping tests.
                    let (g, q) = c.transient_jacobians(end, &state)?;
                    let Some(poles) = super::dynamic::finite_poles(&g, &q) else {
                        return Ok(None);
                    };
                    let mut omega = 0_f64;
                    for pole in poles {
                        if !pole.is_finite() || pole.re * h >= 0.5 {
                            return Ok(None);
                        }
                        if pole.re >= -64. * f64::EPSILON * pole.abs() {
                            omega = omega.max(pole.im.abs());
                        }
                    }
                    omega
                };
                previous = Some((c as *const _, h, omega));
                omega
            }
        };
        // Both grids can damp an oscillatory mode nearly to zero. Estimate
        // the loss on the imaginary axis for the frozen non-decaying modes.
        // BE has |R(iq)| = 1/sqrt(1+q²). TR-BDF2 has
        // 1-|R(iq)|² = d⁴/(1+d²)², d = gamma*q/2.
        let q = omega * h;
        damping += if method == Method::BackwardEuler {
            0.5 * q * q
        } else {
            (0.5 * crate::GAMMA * q).powi(4)
        };
    }
    Ok(Some(damping.min(1.)))
}

fn stability(coarse: &[Complex64], fine: &[Complex64], steps: usize, damping: f64) -> Result<()> {
    if coarse.is_empty() || fine.is_empty() {
        return Err(error("incomplete Floquet spectrum").into());
    }
    let mut uncertain = None;
    // Match in the complex plane so conjugate pairs may reverse sort order.
    let mut remaining = fine.to_vec();
    for &a in coarse {
        if remaining.is_empty() {
            if a.abs() >= 0.95 {
                return Err(CellError::Undecidable(a, 1.));
            }
            break;
        }
        let i = (0..remaining.len())
            .min_by(|&i, &j| {
                (remaining[i] - a)
                    .abs()
                    .total_cmp(&(remaining[j] - a).abs())
            })
            .ok_or_else(|| error("incomplete Floquet spectrum"))?;
        let b = remaining.swap_remove(i);
        let delta = (8. * f64::EPSILON * steps as f64).max((a - b).abs());
        for v in [a, b] {
            if v.abs() > 1. + delta {
                return Err(CellError::Unstable(v, delta));
            }
            if v.abs() >= 1. - delta && uncertain.is_none() {
                uncertain = Some(CellError::Undecidable(v, delta))
            }
        }
        if b.abs() >= 1. - damping && uncertain.is_none() {
            uncertain = Some(CellError::Undecidable(b, damping))
        }
    }
    if let Some(&v) = remaining.iter().find(|z| z.abs() >= 0.95) {
        return Err(CellError::Undecidable(v, 1.));
    }
    if let Some(msg) = uncertain {
        return Err(msg);
    }
    Ok(())
}

type GridSolution = (PeriodicOrbit, Vec<Complex64>, Option<CellTape>, Option<f64>);
const MAX_CUTS: usize = 64;

// Only retry a failed grid with new cuts. A rejected Newton trial may
// have requested a split even though a later trial closed on this grid.
fn solve_with_cuts<T>(
    mut attempt: impl FnMut(&mut Vec<f64>) -> crate::Result<Result<T>>,
) -> Result<T> {
    let mut cuts = Vec::new();
    loop {
        let before = cuts.len();
        let result = attempt(&mut cuts)?;
        if before == MAX_CUTS {
            return result.map_err(|e| {
                error(format!(
                    "{e} (event shooting cut limit reached after {MAX_CUTS} bisections)"
                ))
                .into()
            });
        }
        if result.is_ok() || cuts.len() == before {
            return result;
        }
    }
}

fn split_step(s: &Simulator, end: f64, cuts: &mut Vec<f64>, err: &crate::api::AmsError) {
    if s.stats.failures.is_empty()
        || cuts.len() >= MAX_CUTS
        || crate::circuit::is_fatal_osdi_error(err)
        || s.circuit.switched_storage().next().is_none()
        || !s.circuit.traits().nonlinear()
    {
        return;
    }
    let stop = s
        .circuit
        .next_break(s.time)
        .unwrap_or(end)
        .min(end)
        .min(s.time + s.config.max_step);
    let mid = s.time.midpoint(stop);
    if mid - s.time >= s.config.min_step && stop - mid >= s.config.min_step && !cuts.contains(&mid)
    {
        cuts.push(mid);
    }
}

// A speculative state can overflow a junction stamp or make a tangent
// singular. Transient errors may have a postmortem after the first line.
fn retryable_trial(e: &CellError) -> bool {
    match e {
        CellError::PathChanged(_) | CellError::Grazing(_) => true,
        CellError::Solver(crate::api::AmsError::ProtocolViolation(msg)) => {
            crate::circuit::retryable_prediction_error(msg.lines().next().unwrap_or_default())
        }
        _ => false,
    }
}

fn shoot_grid(
    sim: &mut Simulator,
    cfg: Shooting,
    section: &Section,
    iterations: &mut usize,
    strobe: bool,
    cuts: &mut Vec<f64>,
) -> Result<GridSolution> {
    let policy = if strobe {
        TiePolicy::Strict
    } else {
        TiePolicy::Commuting
    };
    let tol = WarmStart {
        period: cfg.period,
        max_periods: 1,
        atol: cfg.atol,
        rtol: cfg.rtol,
    };
    let advance = |s: &mut Simulator, cuts: &mut Vec<f64>| {
        let end = s.time + cfg.period;
        s.advance(end).inspect_err(|e| split_step(s, end, cuts, e))
    };
    let mut periods = 0;
    if section.is_some() {
        record(sim, cfg.period, section, policy)?;
        periods += 1;
    } else {
        if sim.time == 0. && sim.circuit.needs_pulse_startup() {
            advance(sim, cuts)?;
            periods += 1;
        }
        sim.circuit
            .check_periodic_forcing(sim.time, cfg.period, &sim.x)?;
    }
    let mut krylov = GmresWorkspace::default();
    let mut corrections = 0;
    let mut failure = CellError::PathChanged(0);
    // Re-anchor a stalled solve on a physical trajectory, never on a failed trial.
    for fallback in 0..=4 {
        if fallback > 0 {
            if section.is_some() {
                record(sim, cfg.period, section, policy)?;
            } else {
                advance(sim, cuts)?;
            }
            periods += 1;
        }
        let mark = sim.snapshot()?;
        let mut scratch = None;
        let mut replay = |x: Arc<[f64]>, expected: Option<&CellPath>| -> Result<Trial> {
            periods += 1;
            sim.with_isolated_replay(&mark, &mut scratch, |s| {
                s.x = x.clone();
                Ok((|| -> Result<Trial> {
                    let tape = record(s, cfg.period, section, policy).inspect_err(|e| {
                        if let (None, CellError::Solver(e)) = (section, e) {
                            split_step(s, sim.time + cfg.period, cuts, e);
                        }
                    })?;
                    if let Some(path) = expected {
                        tape.check_path(path)?;
                    }
                    let closed = repeats(&sim.circuit, &sim.guards, sim.time, s);
                    let map = tape.monodromy(Boundary::Periodic)?;
                    let orbit = PeriodicOrbit {
                        clock_currents: Default::default(),
                        period: s.time - sim.time,
                        periods,
                        closure_error: tol.closure_error(&x, &s.x)?,
                        tape,
                    };
                    Ok(Trial {
                        orbit,
                        map,
                        closed,
                        endpoint: s.x.clone(),
                    })
                })())
            })?
        };
        let mut x = sim.x.clone();
        let mut trial = match replay(x.clone(), None) {
            Ok(t) if t.closed => t,
            Ok(_) => continue,
            Err(e @ (CellError::PathChanged(_) | CellError::Grazing(_))) => {
                failure = e;
                continue;
            }
            Err(e) => return Err(e),
        };
        loop {
            let mut scale: Vec<_> = x
                .iter()
                .zip(trial.endpoint.iter())
                .map(|(a, b)| cfg.atol + cfg.rtol * a.abs().max(b.abs()))
                .collect();
            // A ddt argument can be a charge many orders of magnitude
            // smaller than the voltage it controls. Tighten its absolute
            // scale before assembling I - Phi in these coordinates.
            if trial.orbit.closure_error <= 1. {
                for (_, j) in sim.circuit.derivative_rows() {
                    let atol = sim.circuit.interpolation_atol(j, cfg.atol);
                    if atol > 0. && atol < cfg.atol {
                        scale[j] = atol + cfg.rtol * x[j].abs().max(trial.endpoint[j].abs());
                    }
                }
            }
            let rhs: Vec<_> = x
                .iter()
                .zip(trial.endpoint.iter())
                .zip(&scale)
                .map(|((a, b), s)| (b - a) / s)
                .collect();
            // Stiff switch ratios can stall a fresh tangent product at roundoff.
            // As in HB, allow an inexact direction only after a four-decade
            // reduction. Replay still checks the path and componentwise closure.
            let roundoff = 8. * f64::EPSILON * trial.orbit.tape.step_count() as f64;
            let direction = krylov.shooting_direction(&rhs, roundoff, 1e-9, 64, 1e-4, |v, out| {
                for ((y, v), s) in out.iter_mut().zip(v).zip(&scale) {
                    *y = v * s
                }
                match trial.map.apply(out) {
                    Ok(m) => {
                        for (((y, v), p), s) in out.iter_mut().zip(v).zip(m).zip(&scale) {
                            *y = v - p / s
                        }
                    }
                    Err(_) => out.fill(f64::NAN),
                }
            });
            // An unexcited neutral mode can leave zero drift without a
            // certified inverse. Report the measured multiplier without
            // accepting the orbit, even if its column cancelled exactly.
            if x == trial.endpoint
                && match &direction {
                    Ok((_, status)) => !status.certified_small(),
                    Err(e) => matches!(e, crate::api::AmsError::FloquetUnresolved(_)),
                }
            {
                let (values, _) = trial.map.event_multipliers()?;
                if let Some(v) = values
                    .into_iter()
                    .find(|v| (v.re - 1.).hypot(v.im) <= roundoff)
                {
                    return Err(CellError::Undecidable(v, roundoff));
                }
            }
            let (dx, status) = direction?;
            if status.certified_small()
                && trial.orbit.closure_error <= 1.
                && trial.small_correction(dx, &scale, cfg)?
            {
                let (values, estimate) = trial.map.event_multipliers()?;
                // T is eliminated by landing on the section in each Newton trial.
                // Move the seam to an existing interior mesh point so that the
                // final time is independent of the last guard in the PPV solve.
                let tape = if strobe {
                    let t = trial.orbit.tape.interior_strobe()?;
                    let fixed = sim.with_isolated_replay(&mark, &mut None, |s| {
                        s.x = x.clone();
                        s.advance(t)?;
                        Ok(CellTape::record(
                            s,
                            t + trial.orbit.period,
                            &[],
                            |_, _| vec![],
                        ))
                    })??;
                    fixed.check_path(trial.orbit.path())?;
                    Some(fixed)
                } else {
                    None
                };
                return Ok((trial.orbit, values, tape, estimate));
            }
            if corrections >= cfg.max_newton {
                return Err(error(format!(
                    "event shooting did not close (scaled residual {:e})",
                    trial.orbit.closure_error
                ))
                .into());
            }
            corrections += 1;
            *iterations += 1;
            let mut accepted = None;
            for k in 0..=8 {
                let alpha = 0.5_f64.powi(k);
                let next: Arc<[f64]> = x
                    .iter()
                    .zip(dx.iter())
                    .zip(&scale)
                    .map(|((a, d), s)| a + alpha * d * s)
                    .collect();
                match replay(next.clone(), Some(trial.orbit.path())) {
                    Ok(t)
                        if t.closed
                            && (status.accurate_step() && t.orbit.closure_error <= 1.
                                || next.iter().zip(t.endpoint.iter()).zip(&scale).all(
                                    |((a, b), s)| (a - b).abs() / s < trial.orbit.closure_error,
                                )) =>
                    {
                        accepted = Some((next, t));
                        break;
                    }
                    Ok(_) => failure = error("event Newton line search stalled").into(),
                    Err(e) if retryable_trial(&e) => failure = e,
                    Err(e) => return Err(e),
                }
            }
            let Some(pair) = accepted else { break };
            (x, trial) = pair;
        }
    }
    Err(failure)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poincare_backtracking_keeps_fatal_errors_visible() {
        let retries = |msg: &str| retryable_trial(&error(msg).into());
        assert!(retries(
            "non-finite sparse factor entry at ordered column 5"
        ));
        assert!(retries(
            "invalid HELIX-LU input values\ntransient failure postmortem"
        ));
        assert!(!retries("OSDI fatal: invalid HELIX-LU input values"));
        assert!(!retries(
            "invalid event shooting configuration or delayed guard"
        ));
        assert!(!retryable_trial(&CellError::SingularProjection));
    }

    #[test]
    fn a_cut_from_a_rejected_trial_does_not_discard_a_closed_grid() {
        let result = solve_with_cuts(|cuts| {
            assert!(cuts.is_empty(), "replayed a converged grid");
            cuts.push(0.5);
            Ok(Ok(()))
        });
        assert_eq!(result, Ok(()));
    }

    #[test]
    fn the_last_cut_is_tried_before_reporting_the_limit() {
        for converges in [false, true] {
            let result = solve_with_cuts(|cuts| {
                if cuts.len() < MAX_CUTS {
                    cuts.push(cuts.len() as f64);
                } else if converges {
                    return Ok(Ok(()));
                }
                Ok(Err(error("stage failed").into()))
            });
            if converges {
                result.unwrap();
            } else {
                let message = result.unwrap_err().to_string();
                assert!(message.contains("stage failed"));
                assert!(message.contains("cut limit reached after 64 bisections"));
            }
        }
    }
}
