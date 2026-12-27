//! Opt-in dual-weighted residual (DWR) control of a transient.
//!
//! Build a profile on a pilot mesh, then [run](DwrStepController::run) from
//! the same initial conditions with an independent audit of the new mesh.
//! Only the absolute stop passed to [Simulator::step] changes. The solver
//! still chooses its method, handles breakpoints and can take shorter steps.
//! The audit is an estimate for the specified objective. Its reliability
//! depends on the estimator and its event checks.
//!
//! Use [DwrTimeBudget::try_from] to import an [ErrorLedger], or supply a
//! vector of [DwrIntervalWeight] directly. For another refinement round,
//! reuse the returned budget with the same initial conditions and QoI.
//!
//! The detector test reports 3.01x vs. uniform refinement, accepted steps only.
//! The DWR count includes the pilot, controlled run and audit. Native adaptive
//! stepping with tighter tolerances uses fewer steps at matched voltage error.

use crate::adjoint::{ErrorLedger, Uncertified};
use crate::{error, Crossing, DenseStep, Result, Simulator};

/// Signed contribution to the error in the quantity of interest (QoI)
/// over one pilot step, in QoI units. Times are absolute seconds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DwrIntervalWeight {
    pub start: f64,
    pub end: f64,
    pub eta: f64,
}

/// A chronological partition of the run or a failed event certificate.
/// The same interface supplies the pilot and each subsequent audit.
#[derive(Clone, Debug, PartialEq)]
pub enum DwrTimeBudget {
    Estimated(Vec<DwrIntervalWeight>),
    Uncertified(Uncertified),
}

impl From<Vec<DwrIntervalWeight>> for DwrTimeBudget {
    fn from(weights: Vec<DwrIntervalWeight>) -> Self {
        Self::Estimated(weights)
    }
}

impl TryFrom<ErrorLedger> for DwrTimeBudget {
    type Error = crate::api::AmsError;

    fn try_from(ledger: ErrorLedger) -> Result<Self> {
        match ledger {
            ErrorLedger::Uncertified(reason) => Ok(Self::Uncertified(reason)),
            ErrorLedger::Estimated {
                value,
                correction,
                windows,
            } => {
                if !value.is_finite() || !correction.is_finite() {
                    return Err(error("non-finite DWR ledger"));
                }
                Ok(Self::Estimated(
                    windows
                        .into_iter()
                        .map(|w| DwrIntervalWeight {
                            start: w.start,
                            end: w.end,
                            eta: w.correction,
                        })
                        .collect(),
                ))
            }
        }
    }
}

impl DwrTimeBudget {
    /// Sum absolute contributions in time order. Cancellation in the signed
    /// correction cannot pass the audit. An uncertified path has no bound.
    pub fn bound(&self) -> Result<Option<f64>> {
        match self {
            Self::Estimated(weights) => Self::sum(weights).map(Some),
            Self::Uncertified(_) => Ok(None),
        }
    }

    fn sum(weights: &[DwrIntervalWeight]) -> Result<f64> {
        let mut t = weights
            .first()
            .ok_or_else(|| error("empty DWR profile"))?
            .start;
        let mut bound = 0.;
        for w in weights {
            if w.start != t || t < 0. || !w.end.is_finite() || w.end <= t {
                return Err(error(
                    "DWR intervals must be finite, positive and contiguous",
                ));
            }
            bound += w.eta.abs();
            t = w.end;
        }
        if !bound.is_finite() {
            return Err(error("non-finite DWR bound"));
        }
        Ok(bound)
    }

    fn audited_bound(&self, start: f64, end: f64) -> Result<f64> {
        match self {
            Self::Uncertified(reason) => Err(error(format!("uncertified DWR event {reason:?}"))),
            Self::Estimated(w) => {
                if w.first().is_none_or(|x| x.start != start)
                    || w.last().is_none_or(|x| x.end != end)
                {
                    return Err(error("DWR audit must cover the entire run"));
                }
                Self::sum(w)
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DwrControlVerdict {
    /// No step policy or certification requested.
    Disabled,
    /// The new estimate met the target, contracting if the pilot exceeded it.
    Controlled,
    /// Only the uniform refinement passed the audit.
    FallbackUniform,
}

#[derive(Debug)]
pub struct DwrControlReport<T> {
    pub verdict: DwrControlVerdict,
    /// One sample for each accepted step of the committed run.
    pub samples: Vec<T>,
    /// Additional accepted steps spent on a rejected schedule.
    pub discarded_steps: usize,
    /// The successful audit, usable as the next pilot. Absent when disabled.
    pub budget: Option<DwrTimeBudget>,
}

#[derive(Debug)]
struct Window {
    start: f64,
    end: f64,
    cap: f64,
}

#[derive(Debug, Default)]
enum Schedule {
    #[default]
    Disabled,
    Uniform,
    Controlled {
        prior_bound: f64,
        windows: Vec<Window>,
    },
}

/// An immutable outer step policy. The default has no cap or audit.
#[derive(Debug, Default)]
pub struct DwrStepController {
    schedule: Schedule,
    target_qoi_tol: f64,
    h_min: f64,
}

// Round down to respect the cap, except for a negligible tail at the final stop.
fn capped_stop(t: f64, h: f64, until: f64) -> f64 {
    let mut next = until.min(t + h);
    if next - t > h {
        next = next.next_down();
    }
    if until - next <= 1e-12 * h {
        until
    } else {
        next
    }
}

impl DwrStepController {
    /// Equidistribute per-step absolute error for a second-order integrator.
    /// For an old step of length H, model a substep's error as |eta| (h/H)^3.
    /// With w = cbrt(|eta|), h = H a/w gives equal error a^3 per new step
    /// and total error a^2 sum(w) before safety and clipping. A fresh audit
    /// checks the actual result even when the model or the clamps miss.
    pub fn new(
        pilot: impl Into<DwrTimeBudget>,
        target_qoi_tol: f64,
        h_min: f64,
        h_max: f64,
        safety: f64,
    ) -> Result<Self> {
        if !(target_qoi_tol.is_finite()
            && target_qoi_tol > 0.
            && h_min > 0.
            && h_min <= h_max
            && h_max.is_finite()
            && safety > 0.
            && safety <= 1.)
        {
            return Err(error("invalid DWR tolerance, step bounds or safety factor"));
        }
        let schedule = match pilot.into() {
            DwrTimeBudget::Estimated(weights) => {
                let prior_bound = DwrTimeBudget::sum(&weights)?;
                let sum: f64 = weights.iter().map(|w| w.eta.abs().cbrt()).sum();
                let scale = if sum > 0. {
                    safety * (target_qoi_tol / sum).sqrt()
                } else {
                    0.
                };
                let mut windows: Vec<Window> = Vec::new();
                for w in weights {
                    let cap = if w.eta == 0. {
                        h_max
                    } else {
                        ((w.end - w.start) * scale / w.eta.abs().cbrt()).clamp(h_min, h_max)
                    };
                    // Long quiet stretches often saturate at h_max. Avoid
                    // repeatedly scanning them when the solver takes short steps.
                    if let Some(last) = windows.last_mut().filter(|last| last.cap == cap) {
                        last.end = w.end;
                    } else {
                        windows.push(Window {
                            start: w.start,
                            end: w.end,
                            cap,
                        });
                    }
                }
                Schedule::Controlled {
                    prior_bound,
                    windows,
                }
            }
            DwrTimeBudget::Uncertified(_) => Schedule::Uniform,
        };
        Ok(Self {
            schedule,
            target_qoi_tol,
            h_min,
        })
    }

    /// Proposed duration in seconds. None outside a pilot or when disabled.
    /// Coarsening can span several quiet pilot steps. Limit the whole step
    /// by every window it enters, or land at the start of a tighter window.
    pub fn step_cap(&self, t: f64) -> Option<f64> {
        let windows = match &self.schedule {
            Schedule::Disabled => return None,
            Schedule::Uniform => return Some(self.h_min),
            Schedule::Controlled { windows, .. } => windows,
        };
        let i = windows.partition_point(|w| w.end <= t);
        let first = windows.get(i).filter(|w| w.start <= t)?;
        let mut cap = first.cap;
        for next in &windows[i + 1..] {
            let distance = next.start - t;
            if distance >= cap {
                break;
            }
            cap = cap.min(next.cap.max(distance));
        }
        Some(cap)
    }

    /// Advance through `until` and return only the committed trajectory.
    /// `sample` selects the data to retain per step, e.g. its end time and
    /// a probe voltage. `audit` must estimate the same QoI on **these** steps
    /// and report ambiguous events as [DwrTimeBudget::Uncertified]. Keep both
    /// callbacks free of publication side effects as they can run twice.
    ///
    /// An uncertified pilot goes directly to uniform h_min. A trial must meet
    /// the target even if the pilot already did. Otherwise discard the trial
    /// and replay from the initial snapshot at h_min. A failed uniform audit
    /// or solver error restores the simulator and returns an error. Disabled
    /// runs skip both snapshot and audit and pass the original stop to every step.
    /// Snapshot rollback does not undo external effects such as file writes.
    pub fn run<T>(
        &self,
        sim: &mut Simulator,
        until: f64,
        mut sample: impl FnMut(&Simulator, &DenseStep, &[Crossing]) -> T,
        mut audit: impl FnMut(&Simulator, &[T]) -> Result<DwrTimeBudget>,
    ) -> Result<DwrControlReport<T>> {
        let start = sim.time;
        if !until.is_finite() || until < start {
            return Err(error("invalid DWR stop"));
        }
        let prior = match &self.schedule {
            Schedule::Disabled => {
                return Ok(DwrControlReport {
                    verdict: DwrControlVerdict::Disabled,
                    samples: self.drive(sim, until, false, &mut sample)?,
                    discarded_steps: 0,
                    budget: None,
                });
            }
            Schedule::Uniform => None,
            Schedule::Controlled {
                prior_bound,
                windows,
            } => {
                if windows[0].start != start || windows[windows.len() - 1].end != until {
                    return Err(error("DWR pilot must cover the requested time span"));
                }
                Some(*prior_bound)
            }
        };
        let mark = sim.snapshot()?;
        let result = (|| {
            let mut discarded_steps = 0;
            if let Some(prior_bound) = prior {
                let samples = self.drive(sim, until, false, &mut sample)?;
                let budget = audit(sim, &samples)?;
                let tol = self.target_qoi_tol;
                if budget
                    .audited_bound(start, until)
                    .is_ok_and(|b| b <= tol && (b < prior_bound || prior_bound <= tol))
                {
                    return Ok(DwrControlReport {
                        verdict: DwrControlVerdict::Controlled,
                        samples,
                        discarded_steps,
                        budget: Some(budget),
                    });
                }
                discarded_steps = samples.len();
                sim.restore(&mark)?;
            }
            let samples = self.drive(sim, until, true, &mut sample)?;
            let budget = audit(sim, &samples)?;
            let bound = budget.audited_bound(start, until)?;
            if bound > self.target_qoi_tol {
                return Err(error(format!(
                    "uniform DWR bound {bound:e} exceeds tolerance {:e}",
                    self.target_qoi_tol
                )));
            }
            Ok(DwrControlReport {
                verdict: DwrControlVerdict::FallbackUniform,
                samples,
                discarded_steps,
                budget: Some(budget),
            })
        })();
        if result.is_err() {
            sim.restore(&mark)?;
        }
        result
    }

    fn drive<T>(
        &self,
        sim: &mut Simulator,
        until: f64,
        uniform: bool,
        sample: &mut impl FnMut(&Simulator, &DenseStep, &[Crossing]) -> T,
    ) -> Result<Vec<T>> {
        let mut samples = Vec::new();
        while sim.time < until {
            let t = sim.time;
            let limit = if uniform {
                capped_stop(t, self.h_min, until)
            } else if matches!(self.schedule, Schedule::Disabled) {
                until
            } else {
                let cap = self
                    .step_cap(t)
                    .ok_or_else(|| error("missing DWR step cap"))?;
                capped_stop(t, cap, until)
            };
            if limit <= t {
                return Err(error("DWR step cap cannot advance time"));
            }
            let (step, events) = sim.step(limit)?;
            samples.push(sample(sim, &step, &events));
            sim.recycle_step(step);
        }
        Ok(samples)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{adjoint::DefectEvaluator, CircuitBuilder, Config, Node, Source, GROUND};

    // A binary time unit keeps the uniform reference aligned to source knots.
    const TICK: f64 = 1. / 1_073_741_824.;
    const STOP: f64 = 64. * TICK;
    const OUT: Node = Node(0);
    const MAX: f64 = TICK;
    const MIN: f64 = TICK / 512.;
    const TOL: f64 = 8e-7;

    // The diode conducts during a single input pulse. The terminal
    // voltage after the long, slightly leaky hold measures charge delivered
    // during the pulse, including the nonlinear turn-on and turn-off.
    fn detector(workers: usize, finer: bool) -> Result<Simulator> {
        loaded_detector(workers, finer, |b| b.resistor(OUT, GROUND, 2e6))
    }

    fn loaded_detector(
        workers: usize,
        finer: bool,
        load: impl FnOnce(&mut CircuitBuilder),
    ) -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        assert_eq!(b.node("out"), OUT);
        let input = b.node("input");
        let anode = b.node("anode");
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![
                (0., 0.),
                (8. * TICK, 0.),
                (9. * TICK, 1.8),
                (10. * TICK, 1.8),
                (11. * TICK, 0.),
            ]),
        );
        b.resistor(input, anode, 150.);
        b.diode(anode, OUT, 1e-14, 0.026);
        b.capacitor(OUT, GROUND, 6e-12);
        load(&mut b);
        let mut cfg = Config {
            osdi_workers: workers,
            max_step: MAX,
            initial_step: MAX,
            ..Config::default()
        };
        if finer {
            cfg.max_step *= 0.5;
            cfg.initial_step *= 0.5;
            cfg.rtol *= 0.125;
            cfg.atol *= 0.125;
        }
        Simulator::new(b.build()?, cfg, vec![], true)
    }

    // Empty mesh for the pilot. For the audit, no-op clocks reproduce
    // each accepted endpoint in the ledger's nominal forward solve.
    fn estimate(
        build: impl Fn(bool) -> Result<Simulator>,
        mesh: &[f64],
    ) -> Result<(DwrTimeBudget, Simulator, u64)> {
        let mut nominal = build(false)?;
        let mut replay = build(true)?;
        let mut objective = vec![0.; nominal.x.len()];
        objective[OUT.0] = 1.;
        let ledger = DefectEvaluator::default().evaluate_clocked(
            [&mut nominal, &mut replay],
            STOP,
            mesh,
            |_, _| vec![],
            &objective,
        )?;
        let work = nominal.stats.accepted + replay.stats.accepted;
        Ok((ledger.try_into()?, nominal, work))
    }

    fn uniform(h: f64) -> Result<Simulator> {
        uniform_with(1, h, |_, _, _| {})
    }

    fn uniform_with(
        workers: usize,
        h: f64,
        mut observe: impl FnMut(&Simulator, &DenseStep, &[Crossing]),
    ) -> Result<Simulator> {
        let mut sim = detector(workers, false)?;
        while sim.time < STOP {
            let (step, events) = sim.step(capped_stop(sim.time, h, STOP))?;
            assert!(step.end - step.start <= h);
            observe(&sim, &step, &events);
            sim.recycle_step(step);
        }
        Ok(sim)
    }

    #[derive(Debug, PartialEq, Eq)]
    struct Sample {
        end: u64,
        values: Vec<u64>,
    }

    fn waveform(sim: &Simulator, step: &DenseStep, _: &[Crossing]) -> Sample {
        let values = [step.start, step.middle]
            .iter()
            .chain(step.first.iter())
            .chain(&step.stage)
            .chain(step.last.iter())
            .chain(sim.x.iter())
            .map(|x| x.to_bits())
            .collect();
        Sample {
            end: step.end.to_bits(),
            values,
        }
    }

    struct Round {
        budget: DwrTimeBudget,
        qoi: f64,
        steps: u64,
        audit_steps: u64,
        samples: Vec<(u64, Sample)>,
    }

    fn refine(
        build: impl Fn(bool) -> Result<Simulator>,
        pilot: DwrTimeBudget,
        tol: f64,
    ) -> Result<Round> {
        let prior = pilot.bound()?.unwrap();
        let ctl = DwrStepController::new(pilot, tol, MIN, MAX, 0.75)?;
        assert!(ctl.step_cap(24. * TICK).unwrap() > 10. * ctl.step_cap(9.5 * TICK).unwrap());
        let mut sim = build(false)?;
        let mut audit_steps = 0;
        let report = ctl.run(
            &mut sim,
            STOP,
            |sim, step, events| {
                let cap = ctl.step_cap(step.start).unwrap();
                assert!(step.end - step.start <= cap.min(sim.config.max_step));
                (cap.to_bits(), waveform(sim, step, events))
            },
            |sim, samples| {
                let mesh: Vec<_> = samples
                    .iter()
                    .map(|(_, sample)| f64::from_bits(sample.end))
                    .collect();
                let (budget, nominal, work) = estimate(&build, &mesh)?;
                audit_steps += work;
                assert_eq!(nominal.stats.accepted, sim.stats.accepted);
                assert_eq!(nominal.trajectory_digest(), sim.trajectory_digest());
                Ok(budget)
            },
        )?;
        assert_eq!(report.verdict, DwrControlVerdict::Controlled);
        assert_eq!(report.discarded_steps, 0);
        let budget = report.budget.unwrap();
        let bound = budget.bound()?.unwrap();
        assert!(bound < prior && bound <= tol);
        Ok(Round {
            budget,
            qoi: sim.voltage(OUT),
            steps: sim.stats.accepted,
            audit_steps,
            samples: report.samples,
        })
    }

    #[test]
    fn detector_compares_dwr_to_uniform_refinement_and_native_adaptation() -> Result<()> {
        let reference = uniform(TICK / 2048.)?.voltage(OUT);
        let check = uniform(TICK / 1024.)?.voltage(OUT);
        assert!((reference - check).abs() < 0.1 * TOL);
        let coarse = uniform(TICK / 128.)?;
        let fine = uniform(TICK / 256.)?;
        let build = |finer| detector(1, finer);
        let (pilot, _, pilot_steps) = estimate(build, &[])?;
        let run = refine(build, pilot, TOL)?;
        let total = pilot_steps + run.steps + run.audit_steps;
        let uniform_error = (fine.voltage(OUT) - reference).abs();
        let controlled_error = (run.qoi - reference).abs();
        println!(
            "detector J_ref={reference:.12} V, tol={TOL:e} V, uniform {} steps error {uniform_error:e} V, \
             DWR {total} steps ({pilot_steps} pilot + {} controlled + {} audit) error {controlled_error:e} V, \
             {:.2}x vs. uniform refinement, accepted steps only",
            fine.stats.accepted, run.steps, run.audit_steps, fine.stats.accepted as f64 / total as f64,
        );
        assert!((coarse.voltage(OUT) - reference).abs() > TOL);
        assert!(uniform_error <= TOL && controlled_error <= uniform_error);
        assert!(2 * fine.stats.accepted >= 3 * total);

        // Tighten both LTE tolerances in proportion to match DWR's measured
        // terminal error within 1%. Keep the original initial and maximum step.
        let mut native = build(false)?;
        assert!(native.config.adaptive);
        native.config.rtol = 7.42e-6;
        native.config.atol = 7.42e-10;
        native.advance(STOP)?;
        let native_error = (native.voltage(OUT) - reference).abs();
        println!(
            "native adaptive (rtol={:e}, atol={:e}) {} steps error {native_error:e} V, \
             DWR {total} steps error {controlled_error:e} V, {:.2}x as many accepted steps as native",
            native.config.rtol, native.config.atol, native.stats.accepted,
            total as f64 / native.stats.accepted as f64,
        );
        assert!(native_error <= TOL);
        assert!((native_error - controlled_error).abs() <= 0.01 * controlled_error);
        // Every source knot is still an accepted endpoint.
        for t in [8., 9., 10., 11.] {
            assert!(run
                .samples
                .iter()
                .any(|(_, sample)| sample.end == (t * TICK).to_bits()));
        }
        Ok(())
    }

    #[test]
    fn fresh_ledgers_contract_true_error_across_rounds() -> Result<()> {
        let reference = uniform(TICK / 2048.)?.voltage(OUT);
        let build = |finer| detector(1, finer);
        let (mut pilot, nominal, _) = estimate(build, &[])?;
        let mut previous = (nominal.voltage(OUT) - reference).abs();
        for tol in [3e-6, 1e-6, 4e-7] {
            let run = refine(build, pilot, tol)?;
            let true_error = (run.qoi - reference).abs();
            let bound = run.budget.bound()?.unwrap();
            println!("tol={tol:e} V, bound={bound:e} V, true error={true_error:e} V");
            assert!(true_error <= bound);
            assert!(true_error < previous && true_error <= tol);
            previous = true_error;
            pilot = run.budget;
        }
        Ok(())
    }

    #[test]
    fn one_and_four_workers_match_caps_steps_and_waveforms_bitwise() -> Result<()> {
        use crate::{DeviceEval, EvalFlags, EvalPoint, LocalStamp};
        use std::{
            collections::HashSet,
            sync::{Arc, Mutex},
            thread,
        };

        // Four batches of 128 unequal loads exercise parallel device evaluation
        // and ordered scatter. Record the threads at a knot during conduction.
        const LOADS: usize = 4 * 128;
        struct Leak {
            g: f64,
            threads: Arc<Mutex<HashSet<thread::ThreadId>>>,
        }
        impl DeviceEval for Leak {
            fn nodes(&self) -> &[Node] {
                &[OUT, GROUND]
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                if p.tran && p.time == 9. * TICK {
                    self.threads.lock().unwrap().insert(thread::current().id());
                }
                let v = p.x[0] - p.x[1];
                let i = self.g * v * (1. + v * v);
                let slope = self.g * (1. + 3. * v * v);
                s.f.copy_from_slice(&[i, -i]);
                s.jf.copy_from_slice(&[slope, -slope, -slope, slope]);
                EvalFlags::default()
            }
        }

        let run = |workers| -> Result<_> {
            let threads = Arc::new(Mutex::new(HashSet::new()));
            let build = |finer| {
                loaded_detector(workers, finer, |b| {
                    for k in 1..=LOADS {
                        b.device(Box::new(Leak {
                            g: 4e-12 * k as f64,
                            threads: threads.clone(),
                        }));
                    }
                })
            };
            let (pilot, _, pilot_steps) = estimate(build, &[])?;
            assert_eq!(threads.lock().unwrap().len(), workers);
            threads.lock().unwrap().clear();
            let round = refine(build, pilot, TOL)?;
            assert_eq!(threads.lock().unwrap().len(), workers);
            let DwrTimeBudget::Estimated(weights) = round.budget else {
                panic!("missing audit weights")
            };
            let budget: Vec<_> = weights
                .into_iter()
                .map(|w| [w.start, w.end, w.eta].map(f64::to_bits))
                .collect();
            Ok((
                pilot_steps,
                round.steps,
                round.audit_steps,
                round.samples,
                budget,
            ))
        };
        let one = run(1)?;
        let four = run(4)?;
        assert_eq!(one, four);
        Ok(())
    }

    #[test]
    fn uncertified_detector_trial_restores_a_bitwise_fresh_uniform_run() -> Result<()> {
        for workers in [1, 4] {
            let build = |finer| detector(workers, finer);
            let (pilot, _, _) = estimate(build, &[])?;
            let ctl = DwrStepController::new(pilot, TOL, MIN, MAX, 0.75)?;
            let mut sim = build(false)?;
            let mut audits = 0;
            let report = ctl.run(&mut sim, STOP, waveform, |_, samples| {
                audits += 1;
                if audits == 1 {
                    return Ok(DwrTimeBudget::Uncertified(Uncertified::UnresolvedDecision));
                }
                let mesh: Vec<_> = samples.iter().map(|s| f64::from_bits(s.end)).collect();
                Ok(estimate(build, &mesh)?.0)
            })?;
            assert_eq!(audits, 2);
            assert_eq!(report.verdict, DwrControlVerdict::FallbackUniform);
            assert!(report.discarded_steps > 0);
            let mut samples = report.samples.iter();
            let fresh = uniform_with(workers, MIN, |sim, step, events| {
                assert_eq!(samples.next(), Some(&waveform(sim, step, events)));
            })?;
            assert_eq!(samples.next(), None);
            assert_eq!(sim.stats.accepted, fresh.stats.accepted);
            assert_eq!(sim.stats.rejected, fresh.stats.rejected);
            assert_eq!(
                sim.trajectory_digest().unwrap(),
                fresh.trajectory_digest().unwrap()
            );
        }
        Ok(())
    }

    #[test]
    fn disabled_matches_unmodified_step_loop_at_zero_ulp() -> Result<()> {
        for workers in [1, 4] {
            let mut plain = detector(workers, false)?;
            let mut sim = detector(workers, false)?;
            let report = DwrStepController::default().run(&mut sim, STOP, waveform, |_, _| {
                panic!("disabled controller audited")
            })?;
            assert_eq!(report.verdict, DwrControlVerdict::Disabled);
            assert!(report.budget.is_none());
            for sample in report.samples {
                let (step, events) = plain.step(STOP)?;
                assert_eq!(sample, waveform(&plain, &step, &events));
                plain.recycle_step(step);
            }
            assert_eq!(plain.time, STOP);
            assert_eq!(sim.stats.accepted, plain.stats.accepted);
            assert_eq!(sim.stats.rejected, plain.stats.rejected);
            assert_eq!(sim.trajectory_digest(), plain.trajectory_digest());
        }
        Ok(())
    }

    fn discharge(h: f64) -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        assert_eq!(b.node("out"), OUT);
        b.ic(OUT, 1.);
        b.capacitor(OUT, GROUND, 1.);
        b.resistor(OUT, GROUND, 1.);
        Simulator::new(
            b.build()?,
            Config {
                method: crate::Method::BackwardEuler,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            false,
        )
    }

    fn discharge_budget(mesh: &[f64], decision_threshold: Option<f64>) -> Result<DwrTimeBudget> {
        let mut nominal = discharge(0.5)?;
        let mut refined = discharge(1. / 64.)?;
        DefectEvaluator {
            active: vec![],
            decision_threshold,
        }
        .evaluate_clocked([&mut nominal, &mut refined], 1., mesh, |_, _| vec![], &[1.])?
        .try_into()
    }

    #[test]
    fn within_tolerance_pilot_can_repeat_but_latch_flip_replays_from_start() -> Result<()> {
        // At t=1 two half steps give (2/3)^2 > 0.4. The refined
        // solution agrees with exp(-1) on the other side of the decision.
        let pilot = discharge_budget(&[], None)?;
        let ctl = DwrStepController::new(pilot.clone(), 0.2, 1. / 32., 0.5, 1.)?;
        let mut fine = discharge(1. / 32.)?;
        fine.advance(1.)?;
        for threshold in [None, Some(0.4)] {
            let mut sim = discharge(0.5)?;
            let report = ctl.run(
                &mut sim,
                1.,
                |_, s, _| s.end,
                |_, mesh| {
                    let budget = discharge_budget(mesh, threshold)?;
                    if mesh.len() == 2 {
                        if threshold.is_some() {
                            assert_eq!(budget, DwrTimeBudget::Uncertified(Uncertified::LatchFlip));
                        } else {
                            assert_eq!(budget, pilot);
                        }
                    }
                    Ok(budget)
                },
            )?;
            if threshold.is_none() {
                assert_eq!(report.verdict, DwrControlVerdict::Controlled);
                assert_eq!(report.discarded_steps, 0);
                assert_eq!(report.samples, [0.5, 1.]);
                assert_eq!(report.budget.as_ref(), Some(&pilot));
                continue;
            }
            assert_eq!(report.verdict, DwrControlVerdict::FallbackUniform);
            assert_eq!(report.discarded_steps, 2);
            assert_eq!(report.samples.len(), 32);
            assert_eq!(sim.stats.accepted, 32);
            assert_eq!(sim.trajectory_digest(), fine.trajectory_digest());
        }
        Ok(())
    }

    #[test]
    fn decimal_grid_lands_on_stop_without_a_roundoff_step() -> Result<()> {
        let pilot = DwrTimeBudget::Uncertified(Uncertified::UnresolvedDecision);
        let ctl = DwrStepController::new(pilot, 0.2, 0.1, 0.5, 1.)?;
        let mut sim = discharge(0.5)?;
        let report = ctl.run(
            &mut sim,
            1.,
            |_, step, _| step.end,
            |_, mesh| discharge_budget(mesh, None),
        )?;
        assert_eq!(report.samples.len(), 10);
        assert_eq!(report.samples.last(), Some(&1.));
        assert_eq!(sim.time, 1.);
        Ok(())
    }

    #[test]
    fn unrepresentable_cap_fails_without_stepping() -> Result<()> {
        let pilot = DwrTimeBudget::Uncertified(Uncertified::UnresolvedDecision);
        let ctl = DwrStepController::new(pilot, 0.2, 1e-18, 0.5, 1.)?;
        let mut sim = discharge(0.5)?;
        sim.advance(0.5)?;
        let err = ctl
            .run(&mut sim, 1., waveform, |_, _| panic!("audited stalled run"))
            .unwrap_err();
        assert!(err.to_string().contains("cannot advance time"));
        assert_eq!(sim.time, 0.5);
        assert_eq!(sim.stats.accepted, 1);
        Ok(())
    }

    #[test]
    fn uncertified_uniform_run_withholds_the_result() -> Result<()> {
        let pilot = discharge_budget(&[], Some(0.4))?;
        assert_eq!(pilot, DwrTimeBudget::Uncertified(Uncertified::LatchFlip));
        let ctl = DwrStepController::new(pilot, 0.2, 1. / 32., 0.5, 1.)?;
        let mut sim = discharge(0.5)?;
        let initial = sim.trajectory_digest();
        let mut audited = 0;
        let result = ctl.run(
            &mut sim,
            1.,
            |_, s, _| s.end,
            |sim, mesh| {
                audited += 1;
                assert_eq!(mesh.len(), 32);
                // Put the decision exactly at the nominal strobe.
                discharge_budget(mesh, Some(sim.voltage(OUT)))
            },
        );
        assert!(result.is_err());
        assert_eq!(audited, 1);
        assert_eq!(sim.time, 0.);
        assert_eq!(sim.stats.accepted, 0);
        assert_eq!(sim.trajectory_digest(), initial);
        Ok(())
    }

    #[test]
    fn invalid_or_excessive_bounds_cannot_publish_a_resumed_run() -> Result<()> {
        let profile = |start, eta| {
            DwrTimeBudget::Estimated(vec![DwrIntervalWeight {
                start,
                end: 1.,
                eta,
            }])
        };
        let ctl = DwrStepController::new(profile(0.25, 0.04), 0.01, 0.125, 0.5, 1.)?;
        let mut sim = discharge(0.5)?;
        sim.advance(0.25)?;
        let initial = sim.trajectory_digest();
        // Even a contracting bound must meet the target. An incomplete
        // profile or a non-finite contribution cannot establish contraction.
        for invalid in [
            profile(0.25, 0.02),
            profile(0.5, 0.),
            profile(0.25, f64::NAN),
        ] {
            let mut attempts = 0;
            let result = ctl.run(
                &mut sim,
                1.,
                |_, step, _| step.start,
                |_, starts| {
                    attempts += 1;
                    assert_eq!(starts[0], 0.25);
                    if attempts == 2 {
                        assert_eq!(starts.len(), 6);
                    }
                    Ok(invalid.clone())
                },
            );
            assert!(result.is_err());
            assert_eq!(attempts, 2);
            assert_eq!(sim.time, 0.25);
            assert_eq!(sim.stats.accepted, 1);
            assert_eq!(sim.trajectory_digest(), initial);
        }
        Ok(())
    }

    #[test]
    fn equidistribution_respects_narrow_windows_and_rejects_bad_inputs() -> Result<()> {
        let interval = |start, end, eta| DwrIntervalWeight { start, end, eta };
        let w = vec![
            interval(0., 1., 0.),
            interval(1., 2., -8.),
            interval(2., 3., 1.),
            interval(3., 4., 0.),
            interval(4., 5., 0.),
        ];
        let pilot = DwrTimeBudget::from(w);
        assert_eq!(pilot.bound()?, Some(9.));
        let ctl = DwrStepController::new(pilot.clone(), 3., 0.125, 2., 0.5)?;
        assert_eq!(ctl.step_cap(0.), Some(1.)); // do not skip the edge
        assert_eq!(ctl.step_cap(1.), Some(0.25));
        assert_eq!(ctl.step_cap(2.), Some(0.5));
        assert_eq!(ctl.step_cap(3.), Some(2.)); // span quiet pilot steps
        let ctl = DwrStepController::new(pilot, 1e-8, 0.125, 2., 1.)?;
        assert_eq!(ctl.step_cap(1.), Some(0.125));
        for w in [
            vec![],
            vec![interval(0., 0., 1.)],
            vec![interval(0., 1., f64::NAN)],
            vec![interval(0., 1., 1.), interval(1.1, 2., 1.)],
            vec![interval(0., 1., 1.), interval(0.9, 2., 1.)],
        ] {
            assert!(DwrStepController::new(w, 1., 0.1, 1., 1.).is_err());
        }
        for (tol, min, max, safety) in [
            (0., 0.1, 1., 1.),
            (1., 0., 1., 1.),
            (1., 2., 1., 1.),
            (1., 0.1, f64::INFINITY, 1.),
            (1., 0.1, 1., 1.1),
        ] {
            assert!(
                DwrStepController::new(vec![interval(0., 1., 0.)], tol, min, max, safety).is_err()
            );
        }
        Ok(())
    }
}
