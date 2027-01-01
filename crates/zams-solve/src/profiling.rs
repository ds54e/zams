//! Exclusive wall-clock timing on the thread driving the solver.
//!
//! With the `profiling-counters` feature, [StageTimings::measure] also collects
//! exclusive sub-phase times and event counts. The session accumulates across
//! calls. Each DC solve publishes its own portion in `DcStats::counters`.
//! Like stage times these cover the driving thread, including waits for parallel
//! work, without summing concurrent worker times.
use std::cell::RefCell;
use std::io::Write;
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

/// Exclusive breakdown of Stage::Other. Unscoped integration and control
/// work goes to IntegrateMisc so the buckets partition Other exactly.
#[derive(Clone, Copy, Debug)]
pub enum Other {
    InverseNorm1,
    SnapshotRestore,
    PhysicalFlow,
    EndpointCopy,
    EndpointSample,
    TrajectoryHash,
    IntegrateMisc,
}

/// Exclusive sub-timers within [Other::IntegrateMisc]. Solver stages and
/// named [Other] scopes interrupt these timers, including on trial retries.
#[derive(Clone, Copy, Debug)]
pub enum Integrate {
    TrialSetup,
    StageHistory,
    Newton,
    ChargeCrossings,
    Ringing,
    Events,
    Commit,
    Unscoped,
}

/// Exclusive sub-timers within [Integrate::Newton]. The residual bucket
/// includes control flow and any Newton work outside the named scopes.
#[derive(Clone, Copy, Debug)]
pub enum NewtonMisc {
    ConvCheck,
    Balance,
    Rank,
    SampleCopy,
    Other,
}

#[derive(Debug, Default)]
pub struct StageTimings {
    elapsed: [Duration; 8],
    other: [Duration; 7],
    #[cfg(test)]
    other_entries: [u64; 7],
    integrate: [Duration; Integrate::Unscoped as usize + 1],
    newton: [Duration; NewtonMisc::Other as usize + 1],
    /// Condensation sub-phase seconds, already included in the stage totals.
    /// These stay zero on the full Newton fallback path.
    pub reduce_gather_s: f64,
    pub reduce_rhs_s: f64,
    pub reduce_schur_s: f64,
    pub reduce_assemble_s: f64,
    pub reduce_expand_s: f64,
    /// TRAL block counts across reduced Newton passes, including retries.
    pub tral_active_blocks: u64,
    pub tral_latent_blocks: u64,
    #[cfg(any(test, feature = "profiling-counters"))]
    pub counters: Counters,
}

// Keep the public stage breakdown intact when timing a smaller part of a stage.
#[derive(Clone, Copy)]
struct Span {
    stage: Stage,
    other: Other,
    integrate: Integrate,
    newton: NewtonMisc,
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

#[inline]
fn accumulate(sum: &mut Duration, elapsed: Duration) {
    *sum = sum.saturating_add(elapsed);
}

impl Active {
    fn switch(&mut self, next: Span) -> Span {
        let now = Instant::now();
        let elapsed = now.saturating_duration_since(self.since);
        let t = &mut self.timings;
        accumulate(&mut t.elapsed[self.span.stage as usize], elapsed);
        if matches!(self.span.stage, Stage::Other) {
            accumulate(&mut t.other[self.span.other as usize], elapsed);
            if matches!(self.span.other, Other::IntegrateMisc) {
                accumulate(&mut t.integrate[self.span.integrate as usize], elapsed);
                if matches!(self.span.integrate, Integrate::Newton) {
                    accumulate(&mut t.newton[self.span.newton as usize], elapsed);
                }
            }
        }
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

    pub fn other_elapsed(&self, other: Other) -> Duration {
        self.other[other as usize]
    }

    #[cfg(test)]
    pub fn other_entries(&self, other: Other) -> u64 {
        self.other_entries[other as usize]
    }

    pub fn integrate_elapsed(&self, part: Integrate) -> Duration {
        self.integrate[part as usize]
    }

    pub fn newton_elapsed(&self, part: NewtonMisc) -> Duration {
        self.newton[part as usize]
    }

    fn report_newton(&self, mut out: impl Write) {
        let [conv, balance, rank, copy, other] = self.newton.map(|d| d.as_secs_f64());
        let _ = writeln!(out, "profile stage=NewtonMisc conv_check_s={conv:.9} balance_s={balance:.9} rank_s={rank:.9} sample_copy_s={copy:.9} other_s={other:.9}");
    }

    fn merge(&mut self, session: &Self) {
        // Public seconds fields may also contain caller-supplied values.
        // Ignore NaN and negative times, and saturate positive overflow.
        fn seconds(sum: &mut f64, elapsed: f64) {
            *sum = (sum.max(0.) + elapsed.max(0.)).min(f64::MAX);
        }
        #[cfg(any(test, feature = "profiling-counters"))]
        self.counters.merge(session.counters);
        seconds(&mut self.reduce_gather_s, session.reduce_gather_s);
        seconds(&mut self.reduce_rhs_s, session.reduce_rhs_s);
        seconds(&mut self.reduce_schur_s, session.reduce_schur_s);
        seconds(&mut self.reduce_assemble_s, session.reduce_assemble_s);
        seconds(&mut self.reduce_expand_s, session.reduce_expand_s);
        self.tral_active_blocks = self
            .tral_active_blocks
            .saturating_add(session.tral_active_blocks);
        self.tral_latent_blocks = self
            .tral_latent_blocks
            .saturating_add(session.tral_latent_blocks);
        fn durations(sums: &mut [Duration], times: &[Duration]) {
            for (sum, &elapsed) in sums.iter_mut().zip(times) {
                if !elapsed.is_zero() {
                    accumulate(sum, elapsed);
                }
            }
        }
        durations(&mut self.newton, &session.newton);
        durations(&mut self.integrate, &session.integrate);
        durations(&mut self.other, &session.other);
        durations(&mut self.elapsed, &session.elapsed);
        #[cfg(test)]
        for (sum, count) in self.other_entries.iter_mut().zip(session.other_entries) {
            *sum = sum.saturating_add(count);
        }
    }

    /// Accumulate a measurement, including nested solver stages and retries.
    /// Only one measurement can be active on a thread.
    // Keep the clock reads adjacent to the caller's wall timer. A separate
    // call frame can move a large solver result outside both timed spans.
    #[inline(always)]
    pub fn measure<T>(&mut self, run: impl FnOnce() -> T) -> T {
        // The CLI starts its wall clock immediately before this call.
        // Include first-use TLS initialization, even for very short solves.
        let since = Instant::now();
        ACTIVE.with_borrow_mut(|slot| {
            assert!(slot.is_none(), "nested timing sessions");
            *slot = Some(Active {
                timings: Self::default(),
                span: Stage::Other.span(),
                since,
            });
        });
        struct Session<'a>(&'a mut StageTimings);
        impl Drop for Session<'_> {
            #[inline(always)]
            fn drop(&mut self) {
                ACTIVE_SESSIONS.fetch_sub(1, Ordering::Relaxed);
                let stopped = ACTIVE.with_borrow_mut(|slot| {
                    let active = slot.as_mut().unwrap();
                    active.switch(Stage::Other.span());
                    let timings = &active.timings;
                    if !timings.integrate_elapsed(Integrate::Newton).is_zero() {
                        timings.report_newton(std::io::stderr().lock());
                    }
                    self.0.merge(timings);
                    let stopped = active.since;
                    *slot = None;
                    stopped
                });
                // Account for publishing the counters in the same wall
                // interval, without attributing it to the last solver scope.
                let publish = stopped.elapsed();
                accumulate(&mut self.0.elapsed[Stage::Other as usize], publish);
                accumulate(&mut self.0.other[Other::IntegrateMisc as usize], publish);
                accumulate(&mut self.0.integrate[Integrate::Unscoped as usize], publish);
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
            other: Other::IntegrateMisc,
            integrate: Integrate::Unscoped,
            newton: NewtonMisc::Other,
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

impl Other {
    #[inline]
    pub(crate) fn enter(self) -> Option<Scope> {
        // A snapshot within evaluation or assembly already belongs to
        // that stage. Only subdivide time charged to Other.
        let scope = Scope::enter(|span| Span {
            other: self,
            ..span
        });
        #[cfg(test)]
        if scope.is_some() {
            ACTIVE.with_borrow_mut(|slot| {
                if let Some(active) = slot.as_mut() {
                    if matches!(active.span.stage, Stage::Other) {
                        active.timings.other_entries[self as usize] += 1;
                    }
                }
            });
        }
        scope
    }
}

impl Integrate {
    #[inline]
    pub(crate) fn enter(self) -> Option<Scope> {
        Scope::enter(|span| Span {
            integrate: self,
            ..span
        })
    }
}

impl NewtonMisc {
    #[inline]
    pub(crate) fn enter(self) -> Option<Scope> {
        Scope::enter(|span| Span {
            newton: self,
            ..span
        })
    }
}

impl Scope {
    #[inline]
    fn enter(next: impl FnOnce(Span) -> Span) -> Option<Self> {
        if ACTIVE_SESSIONS.load(Ordering::Relaxed) == 0 {
            return None;
        }
        ACTIVE.with_borrow_mut(|slot| {
            slot.as_mut()
                .map(|active| Scope(active.switch(next(active.span))))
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
        /// Reduced Newton correction solves, including declined chords.
        pub reduced_solves: u64,
        /// Failed HELIX static pivot probes that dispatched to Gilbert–Peierls.
        pub helix_gp_fallbacks: u64,
        /// Rejected DC watchdog trials that halved the step.
        pub watchdog_backtracks: u64,
        /// Full residual samples during SCC initialization and line searches.
        pub scc_evals: u64,
        #[cfg(test)]
        pub(crate) partial_collections: u64,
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
            Scope::enter(|span| Span {
                phase: self,
                ..span
            })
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
            self.reduced_solves = self.reduced_solves.saturating_add(other.reduced_solves);
            self.helix_gp_fallbacks = self
                .helix_gp_fallbacks
                .saturating_add(other.helix_gp_fallbacks);
            self.watchdog_backtracks = self
                .watchdog_backtracks
                .saturating_add(other.watchdog_backtracks);
            self.scc_evals = self.scc_evals.saturating_add(other.scc_evals);
            #[cfg(test)]
            {
                self.partial_collections += other.partial_collections;
            }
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
            if ACTIVE_SESSIONS.load(Ordering::Relaxed) == 0 {
                return None;
            }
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
        if ACTIVE_SESSIONS.load(Ordering::Relaxed) == 0 {
            return;
        }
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
    fn profiling_saturation_and_newton_report() {
        let mut totals = StageTimings {
            elapsed: [Duration::MAX; 8],
            reduce_gather_s: f64::MAX,
            reduce_rhs_s: f64::NAN,
            tral_active_blocks: u64::MAX,
            ..Default::default()
        };
        let mut session = StageTimings {
            elapsed: [Duration::from_nanos(1); 8],
            reduce_gather_s: f64::MAX,
            reduce_rhs_s: 0.25,
            reduce_schur_s: f64::INFINITY,
            reduce_expand_s: f64::NEG_INFINITY,
            tral_active_blocks: 1,
            ..Default::default()
        };
        session.counters.record(Phase::Eval, Duration::MAX);
        totals.merge(&session);
        assert_eq!(totals.elapsed, [Duration::MAX; 8]);
        assert_eq!(totals.counters.eval_ns, u64::MAX);
        assert_eq!(totals.tral_active_blocks, u64::MAX);
        assert_eq!(totals.reduce_gather_s, f64::MAX);
        assert_eq!(totals.reduce_rhs_s, 0.25);
        assert_eq!(totals.reduce_schur_s, f64::MAX);
        assert_eq!(totals.reduce_expand_s, 0.);
        session.newton = [1, 23, 456, 7890, 1_000_000_001].map(Duration::from_nanos);
        let mut text = Vec::new();
        session.report_newton(&mut text);
        assert_eq!(text, b"profile stage=NewtonMisc conv_check_s=0.000000001 balance_s=0.000000023 rank_s=0.000000456 sample_copy_s=0.000007890 other_s=1.000000001\n");
    }

    #[test]
    fn reduced_newton_telemetry_starts_at_zero_and_accumulates_per_session() {
        let mut timings = StageTimings::default();
        let check = |t: &StageTimings, n: u64| {
            assert_eq!(t.reduce_gather_s, n as f64);
            assert_eq!(t.reduce_rhs_s, 2. * n as f64);
            assert_eq!(t.reduce_schur_s, 3. * n as f64);
            assert_eq!(t.reduce_assemble_s, 4. * n as f64);
            assert_eq!(t.reduce_expand_s, 5. * n as f64);
            assert_eq!(t.tral_active_blocks, 6 * n);
            assert_eq!(t.tral_latent_blocks, 7 * n);
        };
        check(&timings, 0);
        for n in 1..=2 {
            timings.merge(&StageTimings {
                reduce_gather_s: 1.,
                reduce_rhs_s: 2.,
                reduce_schur_s: 3.,
                reduce_assemble_s: 4.,
                reduce_expand_s: 5.,
                tral_active_blocks: 6,
                tral_latent_blocks: 7,
                ..Default::default()
            });
            check(&timings, n);
        }
    }

    #[test]
    fn transient_digest_requires_an_observer() -> crate::Result<()> {
        let mut config = crate::Config::default();
        assert!(config.observe_trajectory_hash);
        for enabled in [true, false] {
            config.observe_trajectory_hash = enabled;
            let circuit = crate::parse_netlist("V1 in 0 1")?;
            let mut sim = crate::Simulator::new(circuit, config.clone(), vec![], true)?;
            let mut timings = StageTimings::default();
            timings.measure(|| sim.step(1e-9))?;
            assert_eq!(
                timings.other_elapsed(Other::TrajectoryHash).is_zero(),
                !enabled
            );
        }
        Ok(())
    }

    #[test]
    fn other_subtimers_close_exactly_across_nested_stages_and_retries() {
        let mut timings = StageTimings::default();
        for _ in 0..2 {
            timings.measure(|| {
                let _hash = Other::TrajectoryHash.enter();
                let _sample = Other::EndpointSample.enter();
                let _copy = Other::EndpointCopy.enter();
                let _flow = Other::PhysicalFlow.enter();
                let _snapshot = Other::SnapshotRestore.enter();
                let _eval = Stage::Eval.enter();
                let _rank = Other::InverseNorm1.enter();
                std::thread::sleep(Duration::from_millis(1));
            });
        }
        assert_eq!(timings.other_elapsed(Other::InverseNorm1), Duration::ZERO);
        assert!(timings.elapsed(Stage::Eval) >= Duration::from_millis(2));
        assert_eq!(
            timings.other.iter().sum::<Duration>(),
            timings.elapsed(Stage::Other)
        );
    }

    #[test]
    fn integrate_misc_partitions_retries_without_double_counting() {
        let mut timings = StageTimings::default();
        for _ in 0..2 {
            timings.measure(|| {
                let _trial = Integrate::TrialSetup.enter();
                let _ringing = Integrate::Ringing.enter();
                std::thread::sleep(Duration::from_millis(1));
                let _copy = Other::EndpointCopy.enter();
                let _commit = Integrate::Commit.enter();
                std::thread::sleep(Duration::from_millis(1));
                let _solve = Stage::Solve.enter();
                let _newton = Integrate::Newton.enter();
                std::thread::sleep(Duration::from_millis(1));
            });
        }
        assert!(timings.integrate_elapsed(Integrate::Ringing) >= Duration::from_millis(2));
        assert_eq!(timings.integrate_elapsed(Integrate::Commit), Duration::ZERO);
        assert_eq!(timings.integrate_elapsed(Integrate::Newton), Duration::ZERO);
        assert_eq!(
            timings.integrate.iter().sum::<Duration>(),
            timings.other_elapsed(Other::IntegrateMisc)
        );
    }

    #[test]
    fn newton_misc_partitions_only_unscoped_newton_time() {
        let mut timings = StageTimings::default();
        for _ in 0..2 {
            timings.measure(|| {
                let _newton = Integrate::Newton.enter();
                for part in [
                    NewtonMisc::ConvCheck,
                    NewtonMisc::Balance,
                    NewtonMisc::Rank,
                    NewtonMisc::SampleCopy,
                    NewtonMisc::Other,
                ] {
                    let _part = part.enter();
                    std::thread::sleep(Duration::from_millis(1));
                    let _eval = Stage::Eval.enter();
                    let _nested = NewtonMisc::Rank.enter();
                }
            });
        }
        assert!(timings
            .newton
            .iter()
            .all(|t| *t >= Duration::from_millis(2)));
        assert_eq!(
            timings.newton.iter().sum::<Duration>(),
            timings.integrate_elapsed(Integrate::Newton)
        );
    }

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
