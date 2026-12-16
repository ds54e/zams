//! Exclusive wall-clock timing on the thread driving the solver.
//!
//! With the `profiling-counters` feature, [StageTimings::measure] also collects
//! exclusive sub-phase times and event counts. The session accumulates across
//! calls. Each DC solve publishes its own portion in `DcStats::counters`.
//! Like stage times these cover the driving thread, including waits for parallel
//! work, without summing concurrent worker times.
use std::cell::RefCell;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Debug)]
pub enum Stage {
    Eval,
    Scatter,
    Assembly,
    Factor,
    Refactor,
    Solve,
    Lte,
    Other,
}

#[derive(Debug, Default)]
pub struct StageTimings {
    elapsed: [Duration; 8],
    #[cfg(any(test, feature = "profiling-counters"))]
    pub counters: Counters,
}

// Keep the public stage breakdown intact when timing a smaller part of a stage.
#[derive(Clone, Copy)]
struct Span {
    stage: Stage,
    #[cfg(any(test, feature = "profiling-counters"))]
    phase: Phase,
}

struct Active {
    timings: StageTimings,
    span: Span,
    since: Instant,
}

thread_local! {
    static ACTIVE: RefCell<Option<Active>> = const { RefCell::new(None) };
}

// Only a fast path for skipping TLS. A measuring thread observes its own
// increment, and no timing data is shared between threads.
static ACTIVE_SESSIONS: AtomicUsize = AtomicUsize::new(0);

impl Active {
    fn switch(&mut self, next: Span) -> Span {
        let now = Instant::now();
        let elapsed = now - self.since;
        self.timings.elapsed[self.span.stage as usize] += elapsed;
        #[cfg(any(test, feature = "profiling-counters"))]
        self.timings.counters.record(self.span.phase, elapsed);
        self.since = now;
        std::mem::replace(&mut self.span, next)
    }
}

impl StageTimings {
    pub fn elapsed(&self, stage: Stage) -> Duration {
        self.elapsed[stage as usize]
    }

    /// Accumulate a measurement, including nested solver stages and retries.
    /// Only one measurement can be active on a thread.
    pub fn measure<T>(&mut self, run: impl FnOnce() -> T) -> T {
        ACTIVE.with_borrow_mut(|slot| {
            assert!(slot.is_none(), "nested timing sessions");
            *slot = Some(Active {
                timings: Self::default(),
                span: Stage::Other.span(),
                since: Instant::now(),
            });
        });
        struct Session<'a>(&'a mut StageTimings);
        impl Drop for Session<'_> {
            fn drop(&mut self) {
                ACTIVE_SESSIONS.fetch_sub(1, Ordering::Relaxed);
                ACTIVE.with_borrow_mut(|slot| {
                    let mut active = slot.take().unwrap();
                    active.switch(Stage::Other.span());
                    #[cfg(any(test, feature = "profiling-counters"))]
                    self.0.counters.merge(active.timings.counters);
                    for (sum, elapsed) in self.0.elapsed.iter_mut().zip(active.timings.elapsed) {
                        *sum += elapsed;
                    }
                });
            }
        }
        ACTIVE_SESSIONS.fetch_add(1, Ordering::Relaxed);
        let _session = Session(self);
        run()
    }
}

pub(crate) struct Scope(Span);

impl Stage {
    fn span(self) -> Span {
        Span {
            stage: self,
            #[cfg(any(test, feature = "profiling-counters"))]
            phase: match self {
                Self::Eval => Phase::Eval,
                Self::Scatter => Phase::Scatter,
                Self::Factor | Self::Refactor => Phase::Factor,
                Self::Solve => Phase::Solve,
                _ => Phase::Other,
            },
        }
    }

    #[inline]
    pub(crate) fn enter(self) -> Option<Scope> {
        Scope::enter(|_| self.span())
    }
}

impl Scope {
    #[inline]
    fn enter(next: impl FnOnce(Stage) -> Span) -> Option<Self> {
        if ACTIVE_SESSIONS.load(Ordering::Relaxed) == 0 {
            return None;
        }
        ACTIVE.with_borrow_mut(|slot| {
            slot.as_mut()
                .map(|active| Scope(active.switch(next(active.span.stage))))
        })
    }
}

impl Drop for Scope {
    fn drop(&mut self) {
        ACTIVE.with_borrow_mut(|slot| slot.as_mut().unwrap().switch(self.0));
    }
}

#[cfg(any(test, feature = "profiling-counters"))]
pub use counters::Counters;
#[cfg(any(test, feature = "profiling-counters"))]
pub(crate) use counters::{count, Phase};

#[cfg(any(test, feature = "profiling-counters"))]
mod counters {
    use super::*;

    /// Solver work observed during a measurement, including retries.
    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
    pub struct Counters {
        /// Frozen-tangent Newton updates and successful chord convergence checks.
        pub chord_hits: u64,
        /// Failed HELIX static pivot probes that dispatched to Gilbert–Peierls.
        pub helix_gp_fallbacks: u64,
        /// Rejected DC watchdog trials that halved the step.
        pub watchdog_backtracks: u64,
        /// Full residual samples during SCC initialization and line searches.
        pub scc_evals: u64,
        pub eval_ns: u64,
        pub scatter_ns: u64,
        /// Includes numeric refactorization.
        pub lu_factor_ns: u64,
        pub lu_solve_ns: u64,
        pub residual_check_ns: u64,
    }

    #[derive(Clone, Copy)]
    pub(crate) enum Phase {
        Eval,
        Scatter,
        Factor,
        Solve,
        Residual,
        Other,
    }

    impl Phase {
        #[inline]
        pub(crate) fn enter(self) -> Option<Scope> {
            Scope::enter(|stage| Span { stage, phase: self })
        }
    }

    impl Counters {
        pub(super) fn record(&mut self, phase: Phase, elapsed: Duration) {
            let total = match phase {
                Phase::Eval => &mut self.eval_ns,
                Phase::Scatter => &mut self.scatter_ns,
                Phase::Factor => &mut self.lu_factor_ns,
                Phase::Solve => &mut self.lu_solve_ns,
                Phase::Residual => &mut self.residual_check_ns,
                Phase::Other => return,
            };
            *total = total.saturating_add(elapsed.as_nanos().try_into().unwrap_or(u64::MAX));
        }

        pub(super) fn merge(&mut self, other: Self) {
            self.chord_hits = self.chord_hits.saturating_add(other.chord_hits);
            self.helix_gp_fallbacks = self
                .helix_gp_fallbacks
                .saturating_add(other.helix_gp_fallbacks);
            self.watchdog_backtracks = self
                .watchdog_backtracks
                .saturating_add(other.watchdog_backtracks);
            self.scc_evals = self.scc_evals.saturating_add(other.scc_evals);
            self.eval_ns = self.eval_ns.saturating_add(other.eval_ns);
            self.scatter_ns = self.scatter_ns.saturating_add(other.scatter_ns);
            self.lu_factor_ns = self.lu_factor_ns.saturating_add(other.lu_factor_ns);
            self.lu_solve_ns = self.lu_solve_ns.saturating_add(other.lu_solve_ns);
            self.residual_check_ns = self
                .residual_check_ns
                .saturating_add(other.residual_check_ns);
        }

        // Split out a DC solve without nesting sessions or losing earlier work.
        pub(crate) fn take() -> Option<Self> {
            ACTIVE.with_borrow_mut(|slot| {
                let active = slot.as_mut()?;
                active.switch(active.span);
                Some(std::mem::take(&mut active.timings.counters))
            })
        }

        pub(crate) fn restore(self) -> Self {
            ACTIVE.with_borrow_mut(|slot| {
                let active = slot.as_mut().unwrap();
                active.switch(active.span);
                let current = active.timings.counters;
                active.timings.counters.merge(self);
                current
            })
        }
    }

    #[inline]
    pub(crate) fn count(field: impl FnOnce(&mut Counters) -> &mut u64) {
        ACTIVE.with_borrow_mut(|slot| {
            if let Some(active) = slot {
                let value = field(&mut active.timings.counters);
                *value = value.saturating_add(1);
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn profiling_nested_residual_is_exclusive_and_preserves_stage_total() {
        let mut timings = StageTimings::default();
        timings.measure(|| {
            let _solve = Stage::Solve.enter();
            let _residual = Phase::Residual.enter();
            std::thread::sleep(Duration::from_millis(1));
            let _eval = Stage::Eval.enter();
            std::thread::sleep(Duration::from_millis(1));
        });
        let work = timings.counters;
        assert!(work.residual_check_ns > 0 && work.eval_ns > 0);
        assert_eq!(
            timings.elapsed(Stage::Eval).as_nanos(),
            u128::from(work.eval_ns)
        );
        assert_eq!(
            timings.elapsed(Stage::Solve).as_nanos(),
            u128::from(work.lu_solve_ns + work.residual_check_ns)
        );
    }

    #[test]
    fn profiling_helix_fallback_and_signed_zero_are_bit_exact() -> crate::Result<()> {
        use crate::linear::{Backend, Factorization, Matrix};
        use crate::sparse_lu::{CscPattern, HelixLu};

        let run = |workers| -> crate::Result<_> {
            let pattern = CscPattern {
                n: 2,
                col_ptr: vec![0, 2, 4],
                row_idx: vec![0, 1, 0, 1],
            };
            let mut lu = HelixLu::analyze(&pattern, &[1., 0., 0., 1.], workers)?;
            let swapped = [0., 2., 3., 0.];
            lu.factor(&swapped)?;
            // Continuing with the GP pivots is not a second fallback.
            lu.update(1, None, |s| swapped[s])?;
            let mut rhs = [6., 2.];
            lu.solve(&mut rhs, &mut [0.; 2]);
            let mut a = Matrix::new(1);
            a.add(0, 0, 3.);
            let (x, _) =
                Factorization::with_workers(&a, &Backend::Auto, workers)?.solve(&a, &[-0.])?;
            Ok([rhs[0], rhs[1], x[0]].map(f64::to_bits))
        };
        let mut timings = StageTimings::default();
        let expected = [1., 2., -0.].map(f64::to_bits);
        for (i, workers) in [1, 20].into_iter().enumerate() {
            assert_eq!(run(workers)?, expected);
            assert_eq!(timings.measure(|| run(workers))?, expected);
            assert_eq!(timings.counters.helix_gp_fallbacks, i as u64 + 1);
        }
        Ok(())
    }

    #[test]
    fn overlapping_sessions_capture_only_local_spans_and_recover_after_unwind() {
        let mut timings = StageTimings::default();
        assert!(Stage::Eval.enter().is_none());
        timings.measure(|| {
            let _eval = Stage::Eval.enter().unwrap();
            std::thread::spawn(|| {
                assert!(Stage::Eval.enter().is_none());
                let mut other = StageTimings::default();
                let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    other.measure(|| {
                        let _solve = Stage::Solve.enter().unwrap();
                        count(|c| &mut c.chord_hits);
                        std::thread::sleep(Duration::from_millis(1));
                        panic!("abort measurement");
                    });
                }));
                assert!(result.is_err());
                assert!(Stage::Solve.enter().is_none());
                assert!(!other.elapsed(Stage::Solve).is_zero());
                assert!(other.elapsed(Stage::Eval).is_zero());
                assert_eq!(other.counters.chord_hits, 1);
            })
            .join()
            .unwrap();
            // The other session ending must leave this one active.
            let _scatter = Stage::Scatter.enter().unwrap();
            std::thread::sleep(Duration::from_millis(1));
        });
        assert!(!timings.elapsed(Stage::Eval).is_zero());
        assert!(!timings.elapsed(Stage::Scatter).is_zero());
        assert!(timings.elapsed(Stage::Solve).is_zero());
        assert_eq!(timings.counters.chord_hits, 0);
        assert!(Stage::Eval.enter().is_none());
    }
}
