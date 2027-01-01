//! Bounded parallel exploration from a cold circuit or a transient checkpoint.
use crate::{error, linear::Backend, Circuit, PortableCheckpoint, Result, Simulator};
use std::sync::{mpsc, Mutex};

/// A fixed set of reusable simulators with private native arenas and LU workspaces.
pub struct BranchPool {
    workers: Vec<Simulator>,
}
impl BranchPool {
    /// Run independent points in absolute index order. Unlike checkpoint
    /// branches, cold corners need no nominal bias or accepted trajectory.
    /// Each lane owns its context (e.g. a model cache and a private circuit).
    /// Draws must be keyed by the supplied index, never by the lane.
    pub fn map_sweep<W, T: Send>(
        points: usize,
        workers: usize,
        initialize: impl Fn() -> Result<W> + Sync,
        point: impl Fn(&mut W, usize) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        if workers == 0 {
            return Err(error("branch pool needs at least one worker"));
        }
        if points == 0 {
            return Ok(Vec::new());
        }
        let lanes = workers.min(points);
        let storage = || error("sweep exceeds available storage");
        if lanes == 1 {
            let mut rows = Vec::new();
            rows.try_reserve_exact(points).map_err(|_| storage())?;
            let mut worker = initialize()?;
            for index in 0..points {
                rows.push(point(&mut worker, index)?);
            }
            return Ok(rows);
        }

        // Give every lane one point. After that, pull work as workers finish:
        // threshold crossings and temperature can change Newton costs sharply.
        // Transfer each disjoint output slot with its index. The lock protects
        // only the iterator and is released before launching a solve.
        let mut rows = Vec::new();
        rows.try_reserve_exact(points).map_err(|_| storage())?;
        rows.resize_with(points, || None);
        let (initial, rest) = rows.split_at_mut(lanes);
        let pending = Mutex::new((lanes..).zip(rest));
        let run = |i, slot: &mut Option<T>| {
            crate::determinism_cert::fp_control_word_ok();
            let mut worker = initialize().map_err(|e| (i, e))?;
            let jobs = std::iter::from_fn(|| pending.lock().unwrap().next());
            for (index, out) in std::iter::once((i, slot)).chain(jobs) {
                *out = Some(point(&mut worker, index).map_err(|e| (index, e))?);
            }
            Ok::<_, (usize, crate::api::AmsError)>(())
        };
        std::thread::scope(|scope| {
            let mut handles = Vec::new();
            let (first, others) = initial.split_first_mut().unwrap();
            for (lane, slot) in others.iter_mut().enumerate() {
                let run = &run;
                handles.push(
                    std::thread::Builder::new()
                        .spawn_scoped(scope, move || run(lane + 1, slot))
                        .map_err(|e| error(format!("cannot start sweep worker: {e}")))?,
                );
            }
            // Keep the first error in declaration order, even when a later
            // lane returned earlier. Scoped joins also drain in-flight work.
            let mut failure = run(0, first).err();
            for handle in handles {
                if let Err((index, e)) =
                    handle.join().map_err(|_| error("sweep worker panicked"))?
                {
                    if failure.as_ref().is_none_or(|(i, _)| index < *i) {
                        failure = Some((index, e));
                    }
                }
            }
            failure.map_or(Ok(()), |(_, e)| Err(e))
        })?;
        Ok(rows.into_iter().map(Option::unwrap).collect())
    }

    /// Cold Monte Carlo operating points for a sampled independent DC source.
    /// Values are per copy, as on a source card. Unlike a continuation sweep
    /// even repeated values start at the declared initial conditions.
    pub fn dc_draws(
        template: &Circuit,
        source: &str,
        values: &[f64],
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<Vec<f64>>> {
        let backend = backend.limited_workers(1);
        Self::map_sweep(
            values.len(),
            workers,
            || Ok(None),
            |worker, index| template.cold_source_point(worker, source, values[index], &backend),
        )
    }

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
                        crate::determinism_cert::fp_control_word_ok();
                        let result = sim
                            .start_branch(root, tral.clone())
                            .and_then(|mut worker| branch(&mut worker, job));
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, Source, GROUND};
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[test]
    fn bounded_sweep_preserves_order_and_selects_first_error() -> Result<()> {
        assert!(BranchPool::map_sweep(1, 0, || Ok(()), |_, _| Ok(())).is_err());
        assert!(BranchPool::map_sweep(0, 7, || Ok(()), |_, _| Ok(()))?.is_empty());
        for workers in [1, 4, 8, 20] {
            let count = AtomicUsize::new(0);
            let result = BranchPool::map_sweep(
                17,
                workers,
                || {
                    count.fetch_add(1, Ordering::Relaxed);
                    Ok(Vec::new())
                },
                |seen, index| {
                    assert!(seen.last().is_none_or(|&i| i < index));
                    seen.push(index);
                    Ok(index)
                },
            )?;
            assert_eq!(result, (0..17).collect::<Vec<_>>());
            assert_eq!(count.into_inner(), workers.min(17));
            let result = BranchPool::map_sweep(
                32,
                workers,
                || Ok(()),
                |_, index| {
                    if index == 2 || index == 19 {
                        Err(error(format!("failed draw {index}")))
                    } else {
                        Ok(index)
                    }
                },
            );
            assert!(result.unwrap_err().to_string().contains("failed draw 2"));
        }
        Ok(())
    }

    #[test]
    fn cold_draws_do_not_continue_switches_or_previous_bias() -> Result<()> {
        let deck = |v| {
            parse_netlist(&format!(
                "Vin in 0 {v}\nVdd dd 0 1\nS1 dd out in 0 10 1e9 0.5 0.2\nR1 out 0 1k"
            ))
        };
        let inputs = [0.5, 1., 0.5, 0., 0.5, 1., 0.5, 0.].repeat(4);
        let mut template = deck(1.)?;
        template.operating_point(None, None, &Backend::Auto)?;
        let before = template.switch_state_snapshot();
        let cold = inputs
            .iter()
            .map(|&v| deck(v)?.operating_point(None, None, &Backend::Auto))
            .collect::<Result<Vec<_>>>()?;
        let bits = |rows: &[Vec<f64>]| {
            rows.iter()
                .flatten()
                .map(|x| x.to_bits())
                .collect::<Vec<_>>()
        };
        for workers in [1, 4, 8, 20] {
            let points = BranchPool::dc_draws(&template, "VIN", &inputs, workers, &Backend::Auto)?;
            assert_eq!(bits(&points), bits(&cold));
        }
        assert_eq!(template.switch_state_snapshot(), before);
        assert!(BranchPool::dc_draws(&template, "vin", &[f64::NAN], 1, &Backend::Auto).is_err());
        Ok(())
    }

    #[test]
    fn independent_native_limiter_draws_match_fresh_arenas() -> Result<()> {
        let build = |value| {
            let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
            let pin = b.node("pin");
            b.named_voltage("bias", pin, GROUND, Source::Dc(value), Default::default())?;
            for pair in [[pin, GROUND], [GROUND, pin]] {
                b.add_osdi_instance("limiter", &[], &[], &[], &pair, 27.)?;
            }
            b.build()
        };
        let template = build(0.)?;
        let inputs = [-0.001, 0.002, 0., -0., 0.0045, -0.003, 0.002, 0.].repeat(4);
        let cold = inputs
            .iter()
            .map(|&v| build(v)?.operating_point(None, None, &Backend::Auto))
            .collect::<Result<Vec<_>>>()?;
        for workers in [1, 4, 8, 20] {
            let points = BranchPool::dc_draws(&template, "bias", &inputs, workers, &Backend::Auto)?;
            for (point, reference) in points.iter().zip(&cold) {
                assert!(point
                    .iter()
                    .map(|v| v.to_bits())
                    .eq(reference.iter().map(|v| v.to_bits())));
            }
        }
        assert_eq!(template.sparse_calls(), (0, 0));
        Ok(())
    }
}
