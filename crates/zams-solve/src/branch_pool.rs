//! Bounded parallel exploration from a portable transient checkpoint.
use crate::{error, PortableCheckpoint, Result, Simulator};
use std::sync::{mpsc, Mutex};

/// A fixed set of reusable simulators with private native arenas and LU workspaces.
pub struct BranchPool {
    workers: Vec<Simulator>,
}
impl BranchPool {
    pub fn new(template: &Simulator, root: &PortableCheckpoint, workers: usize) -> Result<Self> {
        if workers == 0 {
            return Err(error("branch pool needs at least one worker"));
        }
        // Native model setup first-touches several large allocations per worker.
        // Build independent arenas concurrently, as part of pool startup.
        let workers = std::thread::scope(|scope| -> Result<Vec<_>> {
            let mut handles = Vec::new();
            for _ in 1..workers {
                handles.push(
                    std::thread::Builder::new()
                        .spawn_scoped(scope, || template.worker_clone(root))
                        .map_err(|e| error(format!("cannot start branch worker: {e}")))?,
                );
            }
            let mut sims = vec![template.worker_clone(root)?];
            for h in handles {
                sims.push(
                    h.join()
                        .map_err(|_| error("branch worker setup panicked"))??,
                );
            }
            Ok(sims)
        })?;
        Ok(Self { workers })
    }

    /// Pull jobs lazily and emit indexed results in completion order. Only one job
    /// per worker executes at once and at most one result per worker is buffered.
    /// Errors stop the stream and join in-flight work before returning.
    pub fn run<I, O>(
        &mut self,
        root: &PortableCheckpoint,
        jobs: I,
        branch: impl Fn(&mut Simulator, I::Item) -> Result<O> + Sync,
        mut emit: impl FnMut(usize, O) -> Result<()>,
    ) -> Result<()>
    where
        I: IntoIterator,
        I::IntoIter: Send,
        I::Item: Send,
        O: Send,
    {
        // Keep each worker's compatible root intact. Branches may change topology,
        // integrator configuration or guards before producing their result.
        let images = self
            .workers
            .iter()
            .map(|sim| root.validate(&sim.circuit, &sim.config, &sim.guards))
            .collect::<Result<Vec<_>>>()?;
        let jobs = Mutex::new(jobs.into_iter().enumerate());
        let (tx, rx) = mpsc::sync_channel(self.workers.len());
        std::thread::scope(|scope| {
            for (sim, tral) in self.workers.iter().zip(images) {
                let tx = tx.clone();
                let jobs = &jobs;
                let branch = &branch;
                std::thread::Builder::new()
                    .spawn_scoped(scope, move || loop {
                        let job = jobs.lock().unwrap().next();
                        let Some((index, job)) = job else { break };
                        let result = branch(&mut sim.start_branch(root, tral.clone()), job);
                        let failed = result.is_err();
                        if tx.send((index, result)).is_err() || failed {
                            break;
                        }
                    })
                    .map_err(|e| error(format!("cannot start branch worker: {e}")))?;
            }
            drop(tx);
            for (index, result) in rx {
                emit(index, result?)?;
            }
            Ok(())
        })
    }
}
