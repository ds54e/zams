//! Exclusive wall-clock timing on the thread driving a transient simulation.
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
}

struct Active {
    timings: StageTimings,
    stage: Stage,
    since: Instant,
}

thread_local! {
    static ACTIVE: RefCell<Option<Active>> = const { RefCell::new(None) };
}

// Only a fast path for skipping TLS. A measuring thread observes its own
// increment, and no timing data is shared between threads.
static ACTIVE_SESSIONS: AtomicUsize = AtomicUsize::new(0);

impl Active {
    fn switch(&mut self, next: Stage) -> Stage {
        let now = Instant::now();
        self.timings.elapsed[self.stage as usize] += now - self.since;
        self.since = now;
        std::mem::replace(&mut self.stage, next)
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
                stage: Stage::Other,
                since: Instant::now(),
            });
        });
        struct Session<'a>(&'a mut StageTimings);
        impl Drop for Session<'_> {
            fn drop(&mut self) {
                ACTIVE_SESSIONS.fetch_sub(1, Ordering::Relaxed);
                ACTIVE.with_borrow_mut(|slot| {
                    let mut active = slot.take().unwrap();
                    active.switch(Stage::Other);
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

pub(crate) struct Scope(Stage);

impl Stage {
    #[inline]
    pub(crate) fn enter(self) -> Option<Scope> {
        if ACTIVE_SESSIONS.load(Ordering::Relaxed) == 0 {
            return None;
        }
        ACTIVE.with_borrow_mut(|slot| slot.as_mut().map(|active| Scope(active.switch(self))))
    }
}

impl Drop for Scope {
    fn drop(&mut self) {
        ACTIVE.with_borrow_mut(|slot| slot.as_mut().unwrap().switch(self.0));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
                        std::thread::sleep(Duration::from_millis(1));
                        panic!("abort measurement");
                    });
                }));
                assert!(result.is_err());
                assert!(Stage::Solve.enter().is_none());
                assert!(!other.elapsed(Stage::Solve).is_zero());
                assert!(other.elapsed(Stage::Eval).is_zero());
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
        assert!(Stage::Eval.enter().is_none());
    }
}
