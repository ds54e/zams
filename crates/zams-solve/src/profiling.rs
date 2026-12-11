//! Exclusive wall-clock timing on the thread driving a transient simulation.
use std::cell::RefCell;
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
                ACTIVE.with_borrow_mut(|slot| {
                    let mut active = slot.take().unwrap();
                    active.switch(Stage::Other);
                    for (sum, elapsed) in self.0.elapsed.iter_mut().zip(active.timings.elapsed) {
                        *sum += elapsed;
                    }
                });
            }
        }
        let _session = Session(self);
        run()
    }
}

pub(crate) struct Scope(Stage);

impl Stage {
    pub(crate) fn enter(self) -> Option<Scope> {
        ACTIVE.with_borrow_mut(|slot| slot.as_mut().map(|active| Scope(active.switch(self))))
    }
}

impl Drop for Scope {
    fn drop(&mut self) {
        ACTIVE.with_borrow_mut(|slot| slot.as_mut().unwrap().switch(self.0));
    }
}
