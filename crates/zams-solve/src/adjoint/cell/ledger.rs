//! Goal-oriented error estimates for a linear terminal measurement.
use super::{dot, CellError, CellTape, Point, Stage, Step};
use crate::{error, Circuit, Node, Quadratic, Result, Simulator};

/// Reason the fixed-path, first-order correction cannot be reported.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Uncertified {
    PathChanged(usize),
    Grazing(usize),
    SingularProjection,
    LatchFlip,
    UnresolvedDecision,
}

/// Signed contribution to reference minus nominal, in objective units.
#[derive(Clone, Debug)]
pub struct LedgerWindow {
    pub start: f64,
    pub end: f64,
    pub correction: f64,
}

/// A first-order numerical error estimate, or the reason to withhold it.
#[derive(Clone, Debug)]
pub enum ErrorLedger {
    Estimated {
        /// Nominal linear objective at the strobe.
        value: f64,
        /// Signed estimate of the converged objective minus `value`.
        correction: f64,
        windows: Vec<LedgerWindow>,
    },
    Uncertified(Uncertified),
}

/// Each stage uses the union of these MNA residual rows, active TRAL device
/// rows and the 32 largest absolute stage multipliers. For a regenerative
/// decision, supply its threshold in the same units as the terminal objective.
#[derive(Default, Debug)]
pub struct DefectEvaluator {
    pub active: Vec<Node>,
    pub decision_threshold: Option<f64>,
}

impl DefectEvaluator {
    /// Advance nominal and independently refined simulators to the same strobe.
    /// The replay checks the digital path and decision. The numerical estimate
    /// uses only the nominal trajectory. Both runs must describe the same cell
    /// and state ordering. An ambiguous event stops recording at its landing and returns `Uncertified`.
    pub fn evaluate(
        &self,
        nominal: &mut Simulator,
        replay: &mut Simulator,
        until: f64,
        objective: &[f64],
    ) -> Result<ErrorLedger> {
        self.evaluate_clocked([nominal, replay], until, &[], |_, _| vec![], objective)
    }

    /// Clock decisions are evaluated on each run's own left state. The drive
    /// callback must be deterministic for a given tick and simulator state.
    pub fn evaluate_clocked(
        &self,
        [nominal, replay]: [&mut Simulator; 2],
        until: f64,
        clocks: &[f64],
        mut drive: impl Fn(usize, &Simulator) -> Vec<(usize, bool)>,
        objective: &[f64],
    ) -> Result<ErrorLedger> {
        let n = nominal.x.len();
        if replay.x.len() != n
            || nominal.time != replay.time
            || objective.len() != n
            || !objective.iter().all(|v| v.is_finite())
            || self.active.iter().any(|r| r.0 >= n)
            || self.decision_threshold.is_some_and(|v| !v.is_finite())
        {
            return Err(error("invalid ledger objective, support or replay"));
        }
        let result = (|| -> super::Result<ErrorLedger> {
            let tape = CellTape::record_inner(
                nominal,
                until,
                clocks,
                &mut drive,
                true,
                None,
                super::TiePolicy::Strict,
            )?;
            let path = CellTape::record_inner(
                replay,
                until,
                clocks,
                &mut drive,
                true,
                None,
                super::TiePolicy::Strict,
            )?
            .path;
            tape.check_path(&path)?;
            let value = dot(objective, &nominal.x);
            let checked = dot(objective, &replay.x);
            if !value.is_finite() || !checked.is_finite() {
                return Err(error("non-finite ledger objective").into());
            }
            if let Some(threshold) = self.decision_threshold {
                if (value > threshold) != (checked > threshold) {
                    return Ok(ErrorLedger::Uncertified(Uncertified::LatchFlip));
                }
                // A differential can be below the solver's voltage resolution
                // even when both integrations give it the same sign.
                if (value - threshold).abs() <= resolution(nominal, objective)
                    || (checked - threshold).abs() <= resolution(replay, objective)
                {
                    return Ok(ErrorLedger::Uncertified(Uncertified::UnresolvedDecision));
                }
            }
            let mut acc = Accumulator {
                active: &self.active,
                windows: vec![],
            };
            tape.reverse(objective, &path, &mut |_, _, _, _| Ok(()), Some(&mut acc))?;
            acc.windows.reverse();
            let correction: f64 = acc.windows.iter().map(|w| w.correction).sum();
            if !correction.is_finite() {
                return Err(error("non-finite ledger correction").into());
            }
            if self
                .decision_threshold
                .is_some_and(|t| (value - t).abs() <= correction.abs())
            {
                return Ok(ErrorLedger::Uncertified(Uncertified::UnresolvedDecision));
            }
            Ok(ErrorLedger::Estimated {
                value,
                correction,
                windows: acc.windows,
            })
        })();
        match result {
            Ok(report) => Ok(report),
            Err(CellError::Solver(e)) => Err(e),
            Err(CellError::PathChanged(i)) => {
                Ok(ErrorLedger::Uncertified(Uncertified::PathChanged(i)))
            }
            Err(CellError::Grazing(i)) => Ok(ErrorLedger::Uncertified(Uncertified::Grazing(i))),
            Err(CellError::SingularProjection) => {
                Ok(ErrorLedger::Uncertified(Uncertified::SingularProjection))
            }
            Err(e) => Err(crate::error(e.to_string())),
        }
    }
}

fn resolution(sim: &Simulator, objective: &[f64]) -> f64 {
    objective
        .iter()
        .enumerate()
        .filter(|(_, w)| **w != 0.)
        .map(|(i, w)| {
            let atol = if sim.circuit.source_branch(i) || sim.circuit.is_osdi_flow_unknown(i) {
                sim.circuit.current_tolerance()
            } else {
                sim.config.atol
            };
            w.abs() * (atol + sim.config.rtol * sim.x[i].abs())
        })
        .sum()
}

fn support(lambda: &[f64], active: &[Node], tral: &[Node]) -> Result<Vec<bool>> {
    if !lambda.iter().all(|l| l.is_finite()) {
        return Err(error("non-finite ledger multiplier"));
    }
    let mut rank: Vec<_> = (0..lambda.len()).collect();
    if rank.len() > 32 {
        rank.select_nth_unstable_by(32, |&i, &j| {
            lambda[j].abs().total_cmp(&lambda[i].abs()).then(i.cmp(&j))
        });
        rank.truncate(32);
    }
    let mut mask = vec![false; lambda.len()];
    for i in rank
        .into_iter()
        .chain(active.iter().chain(tral).map(|r| r.0))
    {
        mask[i] = true;
    }
    Ok(mask)
}

fn interpolation_fraction(start: f64, sample: f64, end: f64, method: crate::Method) -> f64 {
    // Gear2 and SpiceTrap can interpolate from the previous endpoint, whose
    // normalized time is negative. Interior stages use their recorded time.
    if sample != start && sample != end {
        (sample - start) / (end - start)
    } else if method == crate::Method::TrBdf2 {
        crate::GAMMA
    } else {
        0.5
    }
}

pub(super) struct Accumulator<'a> {
    active: &'a [Node],
    windows: Vec<LedgerWindow>,
}

impl Accumulator<'_> {
    pub(super) fn stage(
        &mut self,
        c: &Circuit,
        start: &Point,
        step: &Step,
        stage: &Stage,
        points: &[&Point],
        lambda: &[f64],
    ) -> Result<()> {
        let k = points.len() - 1; // Current implicit stage is last.
        let mask = support(lambda, self.active, &step.active)?;
        let h = step.end.t - start.t;
        let interp = step
            .interpolation
            .as_ref()
            .expect("ledger records the dense trajectory");
        let u = interpolation_fraction(start.t, interp.t, step.end.t, step.method);
        let dense: Vec<_> = (0..lambda.len())
            .map(|i| Quadratic::through(start.x[i], interp.x[i], step.end.x[i], u))
            .collect();
        let (f0, q0) = c.defect_sample(start.t, &start.x, &mask)?;
        let mut correction = 0.;
        // E_j = q_j - q_left + integral_left^j f dt. Apply exactly the
        // accepted stage's charge stencil to these integrated balance defects.
        for (j, coefficient, flow) in std::iter::once((k, stage.alpha, 1.))
            .chain(stage.history.iter().map(|v| (v.parent, -v.charge, v.flow)))
        {
            let p = points[j];
            if std::ptr::eq(p, start) {
                if flow != 0. {
                    for (i, &l) in lambda
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| mask[*i] && !c.differential(*i))
                    {
                        correction -= l * flow * f0[i];
                    }
                }
                continue;
            }
            let dt = if step.middle().is_some_and(|m| std::ptr::eq(m, p)) {
                crate::GAMMA * h
            } else {
                p.t - start.t
            };
            let (fp, qp) = c.defect_sample(p.t, &p.x, &mask)?;
            let gauss = |fraction: f64| {
                let x: Vec<_> = dense
                    .iter()
                    .map(|poly| poly.at(fraction * dt / h))
                    .collect();
                c.defect_sample(start.t + fraction * dt, &x, &mask)
                    .map(|(f, _)| f)
            };
            let offset = 0.5 / 3_f64.sqrt();
            let lo = gauss(0.5 - offset)?;
            let hi = gauss(0.5 + offset)?;
            for (i, &l) in lambda.iter().enumerate().filter(|(i, _)| mask[*i]) {
                if c.differential(i) {
                    correction -= l * coefficient * ((qp[i] - q0[i]) + 0.5 * dt * (lo[i] + hi[i]));
                } else {
                    correction -= l * flow * fp[i];
                }
            }
        }
        if let Some(last) = self.windows.last_mut().filter(|w| w.start == start.t) {
            last.correction += correction;
        } else {
            self.windows.push(LedgerWindow {
                start: start.t,
                end: step.end.t,
                correction,
            });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn interpolation_uses_recorded_times_and_handles_rounded_endpoints() {
        use crate::Method::*;
        // Three ulps at this start time round the TR-BDF2 stage to two ulps.
        let start = 2_f64.powi(52);
        let end = start + 3.;
        let stage = start + crate::GAMMA * (end - start);
        assert_eq!(interpolation_fraction(start, stage, end, TrBdf2), 2. / 3.);
        for sample in [start, end] {
            assert_eq!(
                interpolation_fraction(start, sample, end, TrBdf2),
                crate::GAMMA
            );
            assert_eq!(
                interpolation_fraction(start, sample, end, BackwardEuler),
                0.5
            );
        }
        for method in [Gear2, SpiceTrap] {
            assert_eq!(interpolation_fraction(start, start - 6., end, method), -2.);
        }
    }

    #[test]
    fn restricted_residual_skips_disjoint_device_callbacks() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        use std::sync::{
            atomic::{AtomicUsize, Ordering},
            Arc,
        };
        let mut builder = CircuitBuilder::new();
        let a = builder.node("a");
        let b = builder.node("b");
        builder.resistor(a, b, 2.);
        builder.capacitor(a, b, 3.);
        let calls = Arc::new(AtomicUsize::new(0));
        let counter = calls.clone();
        builder.smooth_current(b, GROUND, move |_| {
            counter.fetch_add(1, Ordering::Relaxed);
            (1., 0.)
        });
        let c = builder.build()?;
        calls.store(0, Ordering::Relaxed);
        let (f, q) = c.defect_sample(1., &[2., 0.], &[true, false])?;
        assert_eq!(calls.load(Ordering::Relaxed), 0);
        assert_eq!((f, q), (vec![1., 0.], vec![6., 0.]));
        let x = [2., 0.];
        assert_eq!(
            c.defect_sample(1., &x, &[true; 2])?,
            (c.flow(1., &x)?, c.charges_at(1., &x)?)
        );
        Ok(())
    }

    #[test]
    fn active_and_top_magnitudes_are_a_union_with_stable_ties() {
        let mut l = vec![1.; 70];
        l[60] = -2.;
        let mask = support(&l, &[Node(55), Node(60)], &[Node(65)]).unwrap();
        let rows: Vec<_> = (0..70).filter(|&i| mask[i]).collect();
        assert_eq!(rows, (0..31).chain([55, 60, 65]).collect::<Vec<_>>());
    }
}
