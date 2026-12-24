//! Dedicated threads keep the solver's own partition pool available to each
//! island. Ownership of a timeline moves to exactly one worker per batch.
use super::*;
use std::sync::mpsc;
use std::thread;

const _: () = {
    const fn assert_send<T: Send>() {}
    assert_send::<Timeline>();
};

type Job = (usize, Box<Timeline>);
type Reply = thread::Result<(Job, Result<()>)>;

pub(super) struct IslandLanes {
    senders: Vec<mpsc::Sender<Job>>,
    replies: mpsc::Receiver<Reply>,
    handles: Vec<thread::JoinHandle<()>>,
}

impl Drop for IslandLanes {
    fn drop(&mut self) {
        self.senders.clear();
        for worker in self.handles.drain(..) {
            let _ = worker.join();
        }
    }
}

impl IslandLanes {
    fn new(count: usize) -> Result<Self> {
        let (tx, replies) = mpsc::channel();
        let mut lanes = Self {
            senders: vec![],
            replies,
            handles: vec![],
        };
        for i in 0..count {
            let (send, jobs) = mpsc::channel::<Job>();
            let tx = tx.clone();
            let handle = thread::Builder::new()
                .name(format!("island-{i}"))
                .spawn(move || {
                    for mut job in jobs {
                        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                            let outcome = job.1.run_ahead();
                            (job, outcome)
                        }));
                        if tx.send(result).is_err() {
                            break;
                        }
                    }
                })
                .map_err(|e| error(format!("starting island worker: {e}")))?;
            lanes.senders.push(send);
            lanes.handles.push(handle);
        }
        Ok(lanes)
    }

    pub(super) fn prefetch(
        &self,
        groups: &mut Vec<Timeline>,
        target: PhysTime,
        scope: Option<&[bool]>,
    ) -> Result<()> {
        let active = |i: usize, g: &Timeline| scope.is_none_or(|s| s[i]) && g.can_prefetch(target);
        let mut count = 0;
        let mut empty = false;
        for (i, g) in groups.iter().enumerate() {
            if active(i, g) {
                count += 1;
                empty |= g.ahead.is_empty();
            }
        }
        if !empty || count < 2 {
            return Ok(());
        }

        let mut sent = 0;
        let mut slots: Vec<_> = groups
            .drain(..)
            .enumerate()
            .map(|(i, g)| {
                if !active(i, &g) {
                    return Some((g, Ok(())));
                }
                self.senders[sent % self.senders.len()]
                    .send((i, Box::new(g)))
                    .expect("island worker exited");
                sent += 1;
                None
            })
            .collect();
        for _ in 0..sent {
            let ((i, g), result) = self
                .replies
                .recv()
                .expect("island workers exited")
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            slots[i] = Some((*g, result));
        }
        let mut result = Ok(());
        for slot in slots {
            let (group, outcome) = slot.expect("missing island");
            groups.push(group);
            result = result.and(outcome);
        }
        result
    }
}

impl AnalogSolverBridge {
    /// Split a host budget after initializing each simulator with the inner
    /// share. Disk images still identify the original unsplit configuration.
    pub fn set_island_budget(&mut self, total: usize) -> Result<()> {
        // For tiny linear islands the round trip through the worker queues
        // costs more than the RC solve. Keep the host budget for checkpoints
        // even when we run the already initialized groups on the caller.
        let cheap = self
            .groups
            .iter()
            .all(|g| g.sim.x.len() <= 32 && !g.sim.circuit.traits().nonlinear());
        self.set_island_workers(if cheap { 1 } else { total })?;
        for g in &mut self.groups {
            g.host_workers = Some(total);
        }
        Ok(())
    }

    /// Set the outer concurrency budget after adding groups. One disables
    /// speculation on worker threads. Poll depth and retirement stay serial.
    pub fn set_island_workers(&mut self, workers: usize) -> Result<()> {
        let count = workers.min(self.groups.len());
        self.lanes = if count > 1 {
            Some(IslandLanes::new(count)?)
        } else {
            None
        };
        if self.lanes.is_none() {
            for group in &mut self.groups {
                group.flush_ahead()?;
            }
        }
        Ok(())
    }

    pub(super) fn prefetch(&mut self, at: PhysTime) -> Result<()> {
        if let Some(lanes) = &self.lanes {
            lanes.prefetch(&mut self.groups, at, None)?;
        }
        Ok(())
    }
}
