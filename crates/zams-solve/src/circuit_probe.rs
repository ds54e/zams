//! Exact replay for large limiter banks. Residual probes and direct Newton
//! Jacobians have separate caches and never publish endpoint charges.
#![forbid(unsafe_code)]

use super::*;
use crate::linear::{parallel_jobs, workers_for, CHUNK_CSC};
use zams_osdi::{abi, OsdiArena, OsdiStateSnapshot};

pub(super) fn replayable_limiters(arenas: &[OsdiArena]) -> bool {
    !arenas.is_empty()
        && arenas.iter().all(|a| {
            let report = a.purity_report();
            a.num_states() > 0
                && a.stateless_instance()
                && !a.model_uses_abstime()
                && report.periodic_memoryless()
                && report.time_independent
                && report.repeatable
                && report.limiter_replays
        })
}

// Match the large-device batch boundaries in OSDI scatter, including at 1T.
const BATCH: usize = 64;
// A whole batch can be idle while its neighbor misses every lookup.
// Split callback work independently of the fixed summation order.
const JOB: usize = 16;

#[derive(Debug)]
struct Job {
    // Keep the bias and limiter keys contiguous in callback order.
    inputs: Box<[u64]>,
    pin_count: usize,
    descriptors: usize,
    refreshed: u64,
    limited: bool,
    bound: f64,
}

#[derive(Debug)]
pub(super) struct ProbeCache {
    devices: Vec<Device>,
    jacobian: Option<Jacobian>,
    jobs: Vec<Job>,
    rows: Vec<Row>,
    row_pins: Vec<usize>,
    // One bit per device, including for a short final batch.
    dirty_batches: Vec<u64>,
    sums_valid: bool,
    // Compact pin order. The row gather reads a single contiguous buffer.
    values: Vec<[f64; 4]>,
    pub(super) elapsed: std::time::Duration,
    pub(super) passes: u64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Reuse {
    Invalid,
    Stationary,
    Transition(u64),
}

#[derive(Debug)]
struct Device {
    image: OsdiStateSnapshot,
    voltage_rows: Box<[u32]>,
    retry: Option<OsdiStateSnapshot>,
    key_len: usize,
    calls: u64,
    reuse: Reuse,
    limited: bool,
    bound: f64,
}

impl Device {
    fn new(arena: &OsdiArena, jacobian: bool) -> Self {
        Self {
            image: arena.snapshot_states(),
            voltage_rows: if jacobian {
                arena.scatter().local_to_external.clone().into_boxed_slice()
            } else {
                Box::default()
            },
            retry: None,
            key_len: arena.active_nodes() + 1 + arena.num_states(),
            calls: 0,
            reuse: Reuse::Invalid,
            limited: false,
            bound: f64::INFINITY,
        }
    }

    fn evaluate(
        &mut self,
        arena: &mut OsdiArena,
        layout: &osdi::BoundLayout,
        values: &mut [[f64; 4]],
        input: &mut [u64],
        point: ProbePoint<'_>,
        derivatives: &mut [[f64; 1]],
    ) -> Result<bool> {
        let rows = layout.rows();
        // BSIM4 has explicit limiter state. A rollback can restore different
        // state at identical bias, even when the only difference is -0.
        let ProbePoint {
            x,
            t,
            gmin,
            k,
            same_stage,
        } = point;
        let (bias, state) = input.split_at_mut(rows.len() + 1);
        let voltages = rows.iter().map(|&i| x[i].to_bits()).chain([gmin.to_bits()]);
        // A time-independent stamp need not promise time-independent state
        // writes. Only replay a transition at its exact original time.
        let transition = self.reuse == Reuse::Transition(t.to_bits());
        let candidate = same_stage
            && (transition || self.reuse == Reuse::Stationary)
            && bias.iter().copied().eq(voltages.clone());
        // Preserve the output image only while checking a possible retry.
        // Ordinary probes can refresh both snapshots in the same storage.
        let incoming = if candidate && transition {
            if let Some(scratch) = &mut self.retry {
                arena.snapshot_states_into(scratch);
                scratch
            } else {
                self.retry.insert(arena.snapshot_states())
            }
        } else {
            arena.snapshot_states_into(&mut self.image);
            &mut self.image
        };
        let history = incoming.state_values();
        if candidate && matches_bits(state, history) {
            if transition {
                arena.restore(&self.image).map_err(native_error)?;
            }
            return Ok(false);
        }
        self.calls += 1;
        self.reuse = Reuse::Invalid;
        for (dst, bits) in bias.iter_mut().zip(voltages) {
            *dst = bits;
        }
        for (dst, v) in state.iter_mut().zip(history) {
            *dst = v.to_bits();
        }
        let flags = abi::ANALYSIS_TRAN | abi::ENABLE_LIM;
        let out = if let Some(k) = k {
            arena.eval_mapped_stamp(
                x,
                &self.voltage_rows,
                t,
                flags,
                gmin,
                zams_osdi::MappedStamp::Transient(k),
            )
        } else {
            arena.eval_dae_mapped(x, rows, t, flags, gmin, false)
        }
        .map_err(native_error)?;
        if let Some(k) = k {
            // Fold reactive entries before reducing duplicate descriptors,
            // exactly as the combined transient scatter does.
            for (i, (dst, (_, _, reactive))) in
                derivatives.iter_mut().zip(layout.entries()).enumerate()
            {
                let mut v = out.jr[i];
                if reactive && !out.jq.is_empty() {
                    v += k * out.jq[i];
                }
                dst[0] = v;
            }
        }
        self.limited = out.limited;
        self.bound = out.bound_step.unwrap_or(f64::INFINITY);
        for (j, dst) in values.iter_mut().enumerate() {
            *dst = [
                out.f[j],
                out.q[j],
                out.lim_rhs_resist[j],
                out.lim_rhs_react[j],
            ];
        }
        if !self.limited {
            arena.snapshot_states_into(&mut self.image);
            self.reuse = if matches_bits(state, self.image.state_values()) {
                Reuse::Stationary
            } else {
                Reuse::Transition(t.to_bits())
            };
        }
        Ok(true)
    }
}

#[derive(Clone, Copy)]
struct ProbePoint<'a> {
    x: &'a [f64],
    t: f64,
    gmin: f64,
    k: Option<f64>,
    same_stage: bool,
}

fn matches_bits(bits: &[u64], values: &[f64]) -> bool {
    bits.iter().copied().eq(values.iter().map(|v| v.to_bits()))
}

// Private rows have a rounding boundary at each batch. A nonprivate
// row confined to one batch can also cache its entire sum.
#[derive(Debug)]
struct BatchSum<const N: usize> {
    batch: usize,
    contributors: u64,
    end: usize,
    sum: [f64; N],
}

#[derive(Debug)]
struct Row<const N: usize = 4> {
    pins: std::ops::Range<usize>,
    batches: Box<[BatchSum<N>]>,
}

impl<const N: usize> Row<N> {
    fn prepare(
        mut terms: Vec<(usize, usize)>,
        private: bool,
        colors: &[usize],
        pins: &mut Vec<usize>,
    ) -> Self {
        // Terms arrive in device order. Only split a row where scatter
        // already does so, even if a callback job ends partway through it.
        let single = terms.len() >= JOB && terms[0].0 / BATCH == terms.last().unwrap().0 / BATCH;
        let batches = if private || single {
            let mut end = 0;
            terms
                .chunk_by(|a, b| a.0 / BATCH == b.0 / BATCH)
                .map(|group| {
                    end += group.len();
                    BatchSum {
                        batch: group[0].0 / BATCH,
                        contributors: group
                            .iter()
                            .fold(0, |mask, &(i, _)| mask | (1 << (i % BATCH))),
                        end,
                        sum: [0.; N],
                    }
                })
                .collect()
        } else {
            terms.sort_by_key(|&(i, _)| colors[i / BATCH]);
            Box::default()
        };
        // Batch IDs are only needed to establish reduction order. Stream
        // just the pin indices from a single allocation on every probe.
        let start = pins.len();
        pins.extend(terms.into_iter().map(|(_, pin)| pin));
        Self {
            pins: start..pins.len(),
            batches,
        }
    }

    fn sum(&mut self, pins: &[usize], values: &[[f64; N]], dirty: &[u64]) -> [f64; N] {
        let pins = &pins[self.pins.clone()];
        let reduce = |terms: &[usize]| {
            let mut sum = [0.; N];
            for &pin in terms {
                for (a, v) in sum.iter_mut().zip(values[pin]) {
                    *a += v;
                }
            }
            sum
        };
        if self.batches.is_empty() {
            return reduce(pins);
        }
        if let [only] = &mut *self.batches {
            if dirty[only.batch] & only.contributors != 0 {
                only.sum = reduce(pins);
            }
            return only.sum;
        }
        let mut sum = [0.; N];
        let mut start = 0;
        for group in &mut self.batches {
            if dirty[group.batch] & group.contributors != 0 {
                group.sum = reduce(&pins[start..group.end]);
            }
            start = group.end;
            for (a, v) in sum.iter_mut().zip(group.sum) {
                *a += v;
            }
        }
        sum
    }
}

// The direct CSC path has one accumulator per coordinate. Keep the
// descriptor streams separate from the four per-pin residual fields.
#[derive(Debug)]
struct Jacobian {
    stage: Option<(u64, u64)>,
    slots: Vec<Row<1>>,
    indices: Vec<usize>,
    values: Vec<[f64; 1]>,
    csc: Vec<usize>,
    corrections: Vec<[f64; 2]>,
    checkpoint: (usize, OsdiStateSnapshot),
}

impl ProbeCache {
    pub(super) fn new(core: &Core, arenas: &osdi::Arenas) -> Self {
        Self::build(core, arenas, None)
    }

    fn build(core: &Core, arenas: &osdi::Arenas, matrix: Option<&Matrix>) -> Self {
        let devices: Vec<_> = arenas
            .devices
            .iter()
            .map(|a| Device::new(a, matrix.is_some()))
            .collect();
        let mut pins = 0;
        let mut terms = vec![Vec::new(); core.init.len()];
        // The direct path has no charge projection. Reconstruct the greedy
        // coloring once, including derivative conflicts even on a residual
        // visit. A slot shared by >4 batches is reduced in batch order.
        let mut batches = Vec::new();
        let mut owners = BTreeMap::new();
        for (batch, group) in core.layouts.chunks(BATCH).enumerate() {
            let mut slots = Vec::new();
            for (j, layout) in group.iter().enumerate() {
                let id = batch * BATCH + j;
                for &i in layout.rows() {
                    terms[i].push((id, pins));
                    pins += 1;
                    slots.push((i, usize::MAX, false));
                }
                for (r, c, q) in layout.entries() {
                    if r != GROUND && c != GROUND {
                        slots.push((r.0, c.0, false));
                        if q {
                            slots.push((r.0, c.0, true));
                        }
                    }
                }
            }
            slots.sort_unstable();
            slots.dedup();
            for &s in &slots {
                owners.entry(s).or_insert_with(Vec::new).push(batch);
            }
            batches.push(slots);
        }
        let mut colors = vec![usize::MAX; batches.len()];
        let mut used = vec![false; colors.len()];
        for (id, slots) in batches.iter().enumerate() {
            used.fill(false);
            for s in slots {
                let group = &owners[s];
                if group.len() <= 4 {
                    for &prev in group.iter().take_while(|&&b| b < id) {
                        used[colors[prev]] = true;
                    }
                }
            }
            colors[id] = used.iter().position(|&v| !v).unwrap();
        }
        let mut row_pins = Vec::with_capacity(pins);
        let rows = terms
            .into_iter()
            .enumerate()
            .map(|(i, row)| {
                let private = owners
                    .get(&(i, usize::MAX, false))
                    .is_some_and(|v| v.len() > 4);
                Row::prepare(row, private, &colors, &mut row_pins)
            })
            .collect();
        let jacobian = matrix.map(|a| {
            let csc = crate::sparse_lu::CscPattern::from_matrix(a)
                .unwrap()
                .csr_to_csc;
            let mut terms = vec![Vec::new(); a.nnz()];
            let mut count = 0;
            for (id, layout) in core.layouts.iter().enumerate() {
                for (r, c, _) in layout.entries() {
                    if r != GROUND && c != GROUND {
                        terms[csc[a.slot(r.0, c.0)]].push((id, count));
                    }
                    count += 1;
                }
            }
            let mut indices = Vec::with_capacity(count);
            let slots = terms
                .into_iter()
                .map(|terms| {
                    let private = terms
                        .chunk_by(|a, b| a.0 / BATCH == b.0 / BATCH)
                        .take(5)
                        .count()
                        > 4;
                    Row::prepare(terms, private, &colors, &mut indices)
                })
                .collect();
            Jacobian {
                stage: None,
                slots,
                indices,
                csc,
                values: vec![[0.]; count],
                corrections: vec![[0.; 2]; a.dim()],
                checkpoint: (0, arenas.devices[0].snapshot_states()),
            }
        });
        Self {
            jacobian,
            jobs: devices
                .chunks(JOB)
                .zip(core.layouts.chunks(JOB))
                .map(|(group, layouts)| {
                    let size = group.iter().map(|d| d.key_len).sum();
                    Job {
                        inputs: vec![0; size].into_boxed_slice(),
                        pin_count: layouts.iter().map(|layout| layout.rows().len()).sum(),
                        descriptors: if matrix.is_some() {
                            layouts.iter().map(|l| l.entries().len()).sum()
                        } else {
                            0
                        },
                        refreshed: 0,
                        limited: false,
                        bound: f64::INFINITY,
                    }
                })
                .collect(),
            devices,
            rows,
            row_pins,
            dirty_batches: vec![u64::MAX; batches.len()],
            sums_valid: false,
            values: vec![[0.; 4]; pins],
            elapsed: Default::default(),
            passes: 0,
        }
    }

    pub(super) fn record_calls(&self, stats: &mut [TralArenaStats]) {
        for (s, d) in stats.iter_mut().zip(&self.devices) {
            s.active_evals += d.calls;
        }
    }

    pub(super) fn evaluate(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        n: &mut Native,
        workers: usize,
        t: f64,
        x: &[f64],
    ) -> Result<bool> {
        let corrected = self.gather(
            core,
            arenas,
            n,
            workers,
            ProbePoint {
                x,
                t,
                gmin: core.gmin,
                k: None,
                same_stage: true,
            },
        )?;
        Ok(n.limited || corrected)
    }

    fn gather(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        n: &mut Native,
        workers: usize,
        point: ProbePoint<'_>,
    ) -> Result<bool> {
        let _eval = crate::profiling::Stage::Eval.enter();
        let start = Instant::now();
        let workers = workers_for(workers, self.devices.len(), BATCH);
        // A failed callback may leave some pin buffers refreshed. In
        // that case the next successful pass must rebuild every sum.
        let reuse = std::mem::take(&mut self.sums_valid);
        let mut rest = self.values.as_mut_slice();
        let mut derivatives = self
            .jacobian
            .as_mut()
            .map_or(&mut [][..], |j| j.values.as_mut_slice());
        let buffers = self.jobs.iter_mut().map(|job| {
            let (values, tail) = std::mem::take(&mut rest).split_at_mut(job.pin_count);
            rest = tail;
            let (jac, tail) = std::mem::take(&mut derivatives).split_at_mut(job.descriptors);
            derivatives = tail;
            (job, values, jac)
        });
        let jobs = self
            .devices
            .chunks_mut(JOB)
            .zip(arenas.devices.chunks_mut(JOB))
            .zip(core.layouts.chunks(JOB))
            .zip(buffers);
        parallel_jobs(
            jobs,
            workers,
            |(((devices, arenas), layouts), (job, mut values, mut jac))| {
                let mut refreshed = 0;
                let mut limited = false;
                let mut bound = f64::INFINITY;
                let mut inputs = job.inputs.as_mut();
                for (i, ((d, a), layout)) in devices.iter_mut().zip(arenas).zip(layouts).enumerate()
                {
                    let rows = layout.rows();
                    let (pins, tail) = values.split_at_mut(rows.len());
                    let (key, rest) = inputs.split_at_mut(d.key_len);
                    inputs = rest;
                    let count = if point.k.is_some() {
                        layout.entries().len()
                    } else {
                        0
                    };
                    let (entries, next) = jac.split_at_mut(count);
                    jac = next;
                    refreshed |= u64::from(d.evaluate(a, layout, pins, key, point, entries)?) << i;
                    limited |= d.limited;
                    bound = bound.min(d.bound);
                    values = tail;
                }
                job.refreshed = refreshed;
                job.limited = limited;
                job.bound = bound;
                Ok(())
            },
        )?;
        let mut corrected = false;
        n.bound_step = f64::INFINITY;
        n.limited = false;
        let mut calls = 0;
        const { assert!(BATCH == u64::BITS as usize && BATCH.is_multiple_of(JOB)) };
        for (dirty, batch) in self
            .dirty_batches
            .iter_mut()
            .zip(self.jobs.chunks(BATCH / JOB))
        {
            let mut refreshed = 0u64;
            for (i, job) in batch.iter().enumerate() {
                refreshed |= job.refreshed << (i * JOB);
                n.limited |= job.limited;
                n.bound_step = n.bound_step.min(job.bound);
            }
            calls += u64::from(refreshed.count_ones());
            *dirty = if reuse { refreshed } else { u64::MAX };
        }
        n.tral_stats.active_evals += calls;
        n.tral_stats.total_device_evals += calls;
        for (i, ((f, q), row)) in n.f.iter_mut().zip(&mut n.q).zip(&mut self.rows).enumerate() {
            let [current, charge, lr, lq] =
                row.sum(&self.row_pins, &self.values, &self.dirty_batches);
            *f = current;
            *q = charge;
            if let Some(j) = &mut self.jacobian {
                j.corrections[i] = [lr, lq];
            }
            corrected |= lr != 0. || lq != 0.;
        }
        if let Some(j) = &mut self.jacobian {
            // Partition only between complete CSC sums. A high-fanout
            // coordinate always has one writer and the same reduction tree.
            let lanes = workers_for(workers, n.jr.len(), CHUNK_CSC);
            let chunks = j
                .slots
                .chunks_mut(CHUNK_CSC)
                .zip(n.jr.chunks_mut(CHUNK_CSC));
            parallel_jobs(chunks, lanes, |(slots, output)| {
                for (slot, dst) in slots.iter_mut().zip(output) {
                    *dst = slot.sum(&j.indices, &j.values, &self.dirty_batches)[0];
                }
                Ok(())
            })?;
        }
        self.sums_valid = true;
        self.elapsed += start.elapsed();
        self.passes += 1;
        Ok(corrected)
    }
}

impl Workspace {
    pub(super) fn stamp_cached_jacobian(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        t: f64,
        x: &[f64],
        k: f64,
        history: &[f64],
    ) -> Result<bool> {
        let cache = self
            .jacobian_cache
            .get_or_insert_with(|| Box::new(ProbeCache::build(core, arenas, Some(&self.matrix))));
        let native = self.native.as_mut().unwrap();
        let j = cache.jacobian.as_mut().unwrap();
        // A pool may be shared with another workspace. Restoring one current
        // state image advances its generation without moving any limiter.
        arenas.devices[0].snapshot_states_into(&mut j.checkpoint.1);
        arenas.restore(std::slice::from_ref(&j.checkpoint))?;
        native.generation = None;
        let stage = (t.to_bits(), k.to_bits());
        // On failure a partially refreshed cache cannot certify any device.
        let same_stage = j.stage.take() == Some(stage);
        let point = ProbePoint {
            x,
            t,
            gmin: core.gmin,
            k: Some(k),
            same_stage,
        };
        self.jacobian_corrected = cache.gather(core, arenas, native, self.workers, point)?;
        let j = cache.jacobian.as_mut().unwrap();
        j.stage = Some(stage);

        // Keep the separate rounding boundaries of Native::delta_system.
        // Only the device portion of each slot is cached: switch conductances,
        // sources and history can change independently of the device bias.
        for &(i, col, slot) in &self.linear_terms {
            let g = self.frozen_linear[slot].1;
            native.jr[j.csc[slot]] += g;
            self.rhs[i] -= g * x[col];
        }
        for (slot, c) in self.rc.capacitance() {
            native.jr[j.csc[slot]] += k * c;
        }
        for (i, b) in self.rhs.iter_mut().enumerate() {
            let [lr, lq] = j.corrections[i];
            *b += lr - native.f[i];
            core.q.subtract_linear(i, x, k, b);
            *b += k * (lq - native.q[i]);
            if let Some(h) = history.get(i) {
                *b += h;
            }
        }
        Ok(native.limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pure_limiter_bank() -> Result<Circuit> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("out");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.build()
    }

    fn limiter_bank() -> Result<Circuit> {
        let mut c = pure_limiter_bank()?;
        assert!(c.core.replayable_limiters);
        // Model an older library with explicit state but no declaration
        // allowing stamps to be shared across times.
        Arc::make_mut(&mut c.core).pure_osdi_transient = false;
        Ok(c)
    }

    #[test]
    fn declined_followup_retries_with_the_preceding_limiter_image() -> Result<()> {
        let bank = pure_limiter_bank()?;
        let h = 2_f64.powi(-18);
        for depth in 2..=4 {
            for workers in [1, 20] {
                let mut c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                c.chord_depth = depth;
                // A probe at 1024 h advances every limiter. The follow-up at
                // 1020 h declines and fails its full stamp. The fixture raises
                // a fatal error if the retry at 1024 h sees anything but -0.
                let history = [1280. * 1024. * h];
                let (x, _) = c.stage(1., &[-0.], 1., &history, &Backend::Sparse)?;
                assert_eq!(x[0].to_bits(), (1023.5 * h).to_bits());
                let work = c.workspace.lock().unwrap().chords;
                assert_eq!(work.rollbacks, 1);
                assert_eq!(work.solves, 1);
            }
        }
        Ok(())
    }

    #[test]
    fn tral_limiter_wakes_only_on_the_fresh_stamp() -> Result<()> {
        let bank = pure_limiter_bank()?;
        let radius = 2_f64.powi(-23);
        for workers in [1, 20] {
            for guess in [-0., 2. * radius] {
                let mut c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                c.chord_depth = 4;
                c.configure_tral(Some(TralConfig {
                    rho_v: radius,
                    ..Default::default()
                }));
                c.begin_tral(None, 0., false);
                c.charges_at(0., &[-0.])?;
                let anchor = c.finish_tral().unwrap();
                c.begin_tral(Some(&anchor), 1., false);
                c.stage(0.5, &[-0.], 1., &[0.], &Backend::Sparse)?;
                c.arm_stage_tangent();
                let history = [1280. * 2. * radius];
                let (end, _) = c.stage(1., &[guess], 1., &history, &Backend::Sparse)?;
                assert_eq!(end[0].to_bits(), (2. * radius).to_bits());
                let work = c.workspace.lock().unwrap().chords;
                assert_eq!(work.entry_probes, 1);
                assert_eq!(work.entries, usize::from(guess == 0.));
                assert_eq!(work.accepted, 0);
                assert_eq!(c.tral_stats().wake_events, 1280);
                let image = c.native_snapshot().unwrap();
                assert!(image
                    .iter()
                    .all(|(_, state)| state.state_values() == [end[0]]));
                c.finish_tral();
            }
        }
        Ok(())
    }

    #[test]
    fn certified_tral_entry_keeps_negative_zero_in_each_limiter() -> Result<()> {
        let bank = pure_limiter_bank()?;
        for workers in [1, 20] {
            let mut c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            c.chord_depth = 4;
            c.configure_tral(Some(TralConfig {
                certify: true,
                ..Default::default()
            }));
            c.begin_tral(None, 0., false);
            c.charges_at(0., &[-0.])?;
            let anchor = c.finish_tral().unwrap();
            c.begin_tral(Some(&anchor), 1., false);
            c.stage(0.5, &[-0.], 1., &[0.], &Backend::Sparse)?;
            c.arm_stage_tangent();
            let (end, _) = c.stage(1., &[-0.], 1., &[0.], &Backend::Sparse)?;
            assert_eq!(c.workspace.lock().unwrap().chords.accepted, 1);
            assert_eq!(end[0].to_bits(), (-0_f64).to_bits());
            let image = c.native_snapshot().unwrap();
            assert_eq!(image.len(), 1280);
            for (_, state) in image.iter() {
                assert_eq!(state.state_values()[0].to_bits(), (-0_f64).to_bits());
            }
            c.finish_tral();
        }
        Ok(())
    }

    #[test]
    fn probe_sums_refresh_only_contributing_devices_across_job_boundaries() {
        let mut pins = Vec::new();
        let mut terms: Vec<_> = (JOB..BATCH).map(|i| (i, i)).collect();
        let mut local = Row::prepare(terms.clone(), false, &[0], &mut pins);
        terms.extend((1..=4).map(|i| (i * BATCH, i * BATCH)));
        let mut rail = Row::prepare(terms, true, &[0; 5], &mut pins);
        let mut values = vec![[1.; 4]; 4 * BATCH + 1];
        let mut dirty = [u64::MAX; 5];
        assert_eq!(local.sum(&pins, &values, &dirty), [48.; 4]);
        assert_eq!(rail.sum(&pins, &values, &dirty), [52.; 4]);

        // Poison the cached group's source pins. Device zero is in the
        // same batch but drives neither row. Only the tail must be read.
        values[BATCH - 1] = [f64::NAN; 4];
        values[4 * BATCH] = [2.; 4];
        dirty = [1, 0, 0, 0, 1];
        assert_eq!(local.sum(&pins, &values, &dirty), [48.; 4]);
        assert_eq!(rail.sum(&pins, &values, &dirty), [53.; 4]);
        values[BATCH - 1] = [3.; 4];
        dirty = [1 << 63, 0, 0, 0, 0];
        assert_eq!(local.sum(&pins, &values, &dirty), [50.; 4]);
        assert_eq!(rail.sum(&pins, &values, &dirty), [55.; 4]);
    }

    #[test]
    fn retry_replays_changed_limiter_bits_without_another_callback() -> Result<()> {
        let circuit = pure_limiter_bank()?;
        let run = |workers| -> Result<_> {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let mut cache = ProbeCache::new(&c.core, &arenas);
            let mut trace = Vec::new();
            // Seed +0, then replay a transition to -0 from that checkpoint.
            // The same bias with -0 history must miss the +0 input key.
            let inputs = [
                (0., 0.),
                (0., -0.),
                (0., -0.),
                (-0., -0.),
                (-0., -0.),
                (1., -0.),
            ];
            for (step, (t, v)) in inputs.into_iter().enumerate() {
                if step == 1 {
                    n.save_chord_history(&mut arenas)?;
                } else if matches!(step, 2 | 3) {
                    n.restore_chord_history(&mut arenas)?;
                }
                let before = n.tral_stats.active_evals;
                assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, t, &[v])?);
                let hit = matches!(step, 2 | 5);
                assert_eq!(
                    n.tral_stats.active_evals - before,
                    if hit { 0 } else { 1280 }
                );
                assert!(cache
                    .dirty_batches
                    .iter()
                    .all(|&dirty| dirty == if hit { 0 } else { u64::MAX }));
                for (_, state) in arenas.snapshots() {
                    assert_eq!(state.state_values()[0].to_bits(), v.to_bits());
                }
                trace.extend([n.f[0].to_bits(), n.q[0].to_bits(), n.bound_step.to_bits()]);
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn small_limiter_endpoint_reuses_only_the_verified_sample() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("out");
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        let circuit = b.build()?;
        let run = |workers, reuse| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            // The device lacks permission for reuse across different times.
            let core = Arc::make_mut(&mut c.core);
            assert!(core.replayable_limiters && !core.large_limiter_bank());
            core.pure_osdi_transient = false;
            core.replayable_limiters = reuse;
            let mut bits = Vec::new();
            for (time, bias, restore) in [
                (0., 0., false),
                (-0., 0., false),
                (0., -0., false),
                (0., 0., true),
            ] {
                let (x, report) = c
                    .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert_eq!(x[0].to_bits(), 0);
                if restore {
                    c.native_restore(&c.native_snapshot())?;
                }
                let before = c.newton_timing().osdi_residual_evals;
                let sample = c.sample_endpoint(time, &[bias], report, true)?;
                let hit = reuse && time.to_bits() == 0 && bias.to_bits() == 0 && !restore;
                assert_eq!(
                    c.newton_timing().osdi_residual_evals - before,
                    u64::from(!hit)
                );
                let image = sample.native.unwrap();
                bits.extend(
                    sample
                        .flow
                        .iter()
                        .chain(&sample.charge)
                        .chain(image[0].1.state_values())
                        .map(|v| v.to_bits()),
                );
            }
            Ok(bits)
        };
        let reference = run(1, false)?;
        for workers in [1, 20] {
            assert_eq!(reference, run(workers, true)?);
        }
        Ok(())
    }

    #[test]
    fn same_stage_limiter_check_saves_a_jacobian_and_endpoint_replay() -> Result<()> {
        let circuit = limiter_bank()?;
        let run = |workers, check: bool| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            assert!(!c.pure_osdi_transient());
            if !check {
                Arc::make_mut(&mut c.core).replayable_limiters = false;
            }
            let v = 1. / 32768.;
            let (x, report) = c
                .factored_stage(1., &[-0.], 1., &[1280. * v], &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            let sample = c.sample_endpoint(1., &x, report, true)?;
            let timing = c.newton_timing();
            assert_eq!(timing.osdi_newton_evals, if check { 1 } else { 2 });
            assert_eq!(timing.osdi_residual_evals, if check { 1 } else { 2 });
            assert_eq!(timing.chord_solves, u64::from(check));
            let mut bits = vec![x[0].to_bits(), sample.flow[0].to_bits()];
            for (_, image) in sample.native.unwrap().iter() {
                bits.push(image.state_values()[0].to_bits());
            }
            Ok(bits)
        };
        let reference = run(1, false)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn contracting_limiter_chord_checks_the_remaining_correction() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("out");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.set_newton_tolerances(1e-4, 1e-12, 1e-8)?;
        b.resistor(pin, GROUND, 1. / (15. * 1280.));
        let circuit = b.build()?;
        // In units of h the first solve reaches the kink at 1023. The
        // chord's 3/16 update exceeds tolerance, but the remaining 21/256
        // correction passes. The endpoint must keep the verified bias.
        let h = 1. / 262144.;
        let history = [1280. * 16. * 1023. * h];
        for workers in [1, 20] {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let (x, report) = c
                .factored_stage(1., &[0.], 1., &history, &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert_eq!(report.iterations, 2);
            assert_eq!(x[0].to_bits(), (1023.1875 * h).to_bits());
            let sample = c.sample_endpoint(1., &x, report, true)?;
            assert!((sample.flow[0] - history[0]).abs() < 1e-4 * history[0]);
            let timing = c.newton_timing();
            assert_eq!(timing.osdi_newton_evals, 1);
            assert_eq!(timing.chord_solves, 1);
        }
        Ok(())
    }

    #[test]
    fn fresh_limiter_tangent_finishes_without_another_newton_pass() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("out");
        let rail = b.node("rail");
        b.resistor(rail, GROUND, 1.);
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let circuit = b.build()?;
        // The rail jump precludes a chord on the first tangent. At 1024 h
        // the mock requires -0 history and changes slope from one to eight.
        // The half-h update exceeds tolerance but lands exactly on the root.
        let h = 1. / 262144.;
        let history = [1280. * 1024. * h, 0.125];
        let run = |workers, full| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.sparse_lu_mode = crate::SparseLuMode::FullFactorPerStage;
            c.workspace.lock().unwrap().full_newton = full;
            let (x, report) = c
                .factored_stage(1., &[-0., 0.], 1., &history, &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert_eq!(report.iterations, if full { 3 } else { 2 });
            assert_eq!(x[pin.0].to_bits(), (1023.5 * h).to_bits());
            let sample = c.sample_endpoint(1., &x, report, true)?;
            let timing = c.newton_timing();
            assert_eq!(timing.osdi_newton_evals, if full { 3 } else { 2 });
            assert_eq!(timing.osdi_residual_evals, 1);
            assert_eq!(timing.chord_solves, u64::from(!full));
            assert_eq!(c.sparse_calls(), (1, if full { 2 } else { 1 }));
            let mut bits: Vec<_> = x.iter().chain(&sample.flow).map(|v| v.to_bits()).collect();
            for (_, state) in sample.native.unwrap().iter() {
                bits.push(state.state_values()[0].to_bits());
            }
            Ok(bits)
        };
        let reference = run(1, true)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, false)?, reference);
        }
        Ok(())
    }

    #[test]
    fn certified_sparse_chord_uses_the_checked_defect_once() -> Result<()> {
        let c = limiter_bank()?;
        let history = [1280. / 32768.];
        let (x, report) = c
            .factored_stage(1., &[-0.], 1., &history, &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let mut w = c.workspace.lock().unwrap();
        let eq = Equation::Transient(1., &history);
        let balance = report.balance.unwrap();
        let visits = std::cell::Cell::new(0);
        let small = |_: usize, change: f64, _: f64| {
            visits.set(visits.get() + 1);
            change == 0.
        };
        let checked = w.check_defect(eq, &balance, &x, small).unwrap();
        assert!(checked);
        assert!(w.chord_converged(eq, &balance, &x, small, checked));
        assert_eq!(visits.get(), 1);
        // Without certification a different coefficient must miss the LU.
        let solves = w.timing.chord_solves;
        assert!(!w.chord_converged(
            Equation::Transient(1_f64.next_up(), &history),
            &balance,
            &x,
            small,
            false
        ));
        assert_eq!(visits.get(), 1);
        assert_eq!(w.timing.chord_solves, solves);
        Ok(())
    }

    #[test]
    fn same_stage_limiter_sample_requires_exact_time_bias_and_generation() -> Result<()> {
        let c = limiter_bank()?;
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            for (t, v, restore) in [(0., -0., false), (-0., 0., false), (0., 0., true)] {
                let (x, report) = c
                    .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert_eq!(x[0].to_bits(), 0);
                assert!(report.balance.as_ref().unwrap().generation.is_some());
                if restore {
                    c.native_restore(&c.native_snapshot())?;
                }
                let before = c.newton_timing().osdi_residual_evals;
                let sample = c.sample_endpoint(t, &[v], report, true)?;
                assert_eq!(c.newton_timing().osdi_residual_evals, before + 1);
                for (_, image) in sample.native.unwrap().iter() {
                    assert_eq!(image.state_values()[0].to_bits(), v.to_bits());
                }
            }
            // The mock rejects the retry unless the pre-chord -0 is restored.
            let h = 1. / 262144.;
            let (x, _) = c.stage(1., &[-0.], 1., &[1280. * 1024. * h], &Backend::Sparse)?;
            assert_eq!(x[0].to_bits(), (1023.5 * h).to_bits());
            let w = c.workspace.lock().unwrap();
            assert!(w.probe_cache.is_none());
            assert!(w.chords.rollbacks > 0);
        }
        Ok(())
    }

    #[test]
    fn eight_row_transient_matches_fresh_jacobians_and_factors_at_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        for _ in 0..8 {
            let pin = b.private_node();
            for _ in 0..160 {
                b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
            }
        }
        let circuit = b.build()?;
        let run = |workers, cached: bool| -> Result<_> {
            let mut template = circuit.clone();
            if !cached {
                Arc::make_mut(&mut template.core).replayable_limiters = false;
            }
            let mut c = template.worker_clone()?;
            c.set_osdi_workers(workers);
            c.workspace.lock().unwrap().full_newton = true;
            if !cached {
                c.sparse_lu_mode = crate::SparseLuMode::FullFactorPerStage;
            }
            let mut x = vec![0.; 8];
            x[0] = -0.;
            let mut bits = Vec::new();
            // Only row zero crosses the slope change. Repeat a bias, then
            // change k, keeping the seven idle rows available for reuse.
            for (step, (drive, k)) in [(1024., 1.), (1025., 1.), (1025., 1.), (512., 2.)]
                .into_iter()
                .enumerate()
            {
                let mut history = [0.; 8];
                history[0] = 160. * drive / 262144.;
                let t = step as f64 + 1.;
                let (y, report) = c
                    .factored_stage(t, &x, k, &history, &Backend::Auto, &mut None)
                    .map_err(|e| e.cause)?;
                bits.push(report.iterations as u64);
                let sample = c.sample_endpoint(t, &y, report, true)?;
                bits.extend(
                    y.iter()
                        .chain(&sample.flow)
                        .chain(&sample.charge)
                        .map(|v| v.to_bits()),
                );
                for (_, state) in sample.native.unwrap().iter() {
                    bits.extend(state.state_values().iter().map(|v| v.to_bits()));
                }
                x = y;
            }
            assert!(c.sparse_calls().0 > 0);
            Ok((bits, c.tral_stats().active_evals))
        };
        let (reference, calls) = run(1, false)?;
        for workers in [1, 20] {
            let (bits, actual) = run(workers, true)?;
            assert_eq!(bits, reference);
            assert!(actual < calls);
        }
        Ok(())
    }

    #[test]
    fn jacobian_replay_matches_fresh_scatter_and_limiter_bits_at_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let rail = b.node("rail");
        let gate = b.node("gate");
        b.resistor(gate, rail, 137.);
        b.capacitor(gate, rail, 1.3e-4);
        for i in 0..1281 {
            let pin = if i == 0 { gate } else { rail };
            // Tied terminals contribute multiple derivatives to one CSC slot.
            let other = if i % 5 == 1 { rail } else { GROUND };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, other], 27.)?;
        }
        let circuit = b.build()?;
        assert!(circuit.core.replayable_limiters && circuit.core.pure_osdi_transient);
        let run = |workers, cached: bool| -> Result<_> {
            let mut template = circuit.clone();
            if !cached {
                Arc::make_mut(&mut template.core).replayable_limiters = false;
            }
            let mut c = template.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            let mut w = c.workspace.lock().unwrap();
            let Workspace { sparse, matrix, .. } = &mut *w;
            CachedNewtonLu::prepare(
                &mut sparse[0],
                matrix,
                &Backend::Sparse,
                workers,
                &c.core.newton_plan,
            )?;
            if w.use_fused() {
                w.prepare_fused(&c.core);
            }
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            w.mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let mut trace = Vec::new();
            let mut k = 1_f64;
            let mut t = 1_f64;
            for step in 0..15 {
                match step {
                    2 => {
                        w.native.as_mut().unwrap().save_chord_history(&mut arenas)?;
                        x[gate.0] = -0.;
                    }
                    3 => w
                        .native
                        .as_ref()
                        .unwrap()
                        .restore_chord_history(&mut arenas)?,
                    6 => k = k.next_up(),
                    7 => Arc::make_mut(&mut c.core).gmin = -0.,
                    8 => t = t.next_up(),
                    10 => x[gate.0] = 1020. / 262144.,
                    12 => x[gate.0] = 1025. / 262144.,
                    _ => (),
                }
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                w.direct_csc = true;
                w.stamp_newton(
                    &c,
                    t,
                    &x,
                    Equation::Transient(k, &x),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                assert!(w.direct_csc);
                let n = w.native.as_ref().unwrap();
                let calls = n.tral_stats.active_evals - before;
                let expected = match step {
                    1 | 3 | 5 | 9 | 14 => 0,
                    2 | 4 | 10..=13 => 1,
                    _ => 1281,
                };
                assert_eq!(calls, if cached { expected } else { 1281 }, "step {step}");
                assert_eq!(n.limited, matches!(step, 10 | 11));
                trace.extend([n.bound_step.to_bits(), u64::from(n.limited)]);
                for field in [&n.f, &n.q, &n.jr, &w.rhs] {
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
                let image = arenas.devices[0].snapshot_states();
                trace.extend(image.state_values().iter().map(|v| v.to_bits()));
            }
            drop(arenas);
            drop(w);
            let calls: u64 = c.tral_arena_stats().iter().map(|a| a.active_evals).sum();
            assert_eq!(calls, c.tral_stats().active_evals);
            Ok(trace)
        };
        let reference = run(1, false)?;
        assert_eq!(run(20, false)?, reference);
        for workers in [1, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn cached_probes_match_fresh_scatter_and_replay_limiter_history() -> Result<()> {
        let mut builder = CircuitBuilder::with_mock_resistor_model(true)?;
        let rail = builder.node("rail");
        let gate = builder.node("gate");
        let pins: Vec<_> = (0..12).map(|i| builder.node(&format!("p{i}"))).collect();
        // The first pin changes independently. Exercise a shared rail,
        // conflicts across batches and a one-device tail at 20 workers.
        for i in 0..1281 {
            let pair = if i == 0 {
                [gate, GROUND]
            } else {
                let batch = i / BATCH;
                [pins[(batch + i % 3) % pins.len()], rail]
            };
            builder.add_osdi_instance("limiter", &[], &[], &[], &pair, 27.)?;
        }
        let circuit = builder.build()?;
        let run = |workers, cached: bool| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            for (j, pin) in pins.iter().enumerate() {
                x[pin.0] = (j as f64 - 6.) * 1e-6;
            }
            let mut w = c.workspace.lock().unwrap();
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            let mut positive = vec![];
            let mut trace = Vec::new();
            w.mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let mut k = 1_f64;
            for step in 0..12 {
                match step {
                    2 => x[gate.0] = -0.,
                    5 => k = k.next_up(),
                    6 => Arc::make_mut(&mut c.core).gmin = -0.,
                    8 => arenas.restore(&positive)?,
                    10 => x[gate.0] = 1020. / 262144.,
                    _ => (),
                }
                let before = arenas.devices[0].snapshot_states().epoch();
                let t = step as f64;
                w.rhs.fill(-0.);
                let declined = if cached {
                    w.stamp_direct::<false>(
                        &c.core,
                        t,
                        &x,
                        Equation::Transient(k, &x),
                        Some(&mut arenas),
                    )?
                } else {
                    let Workspace {
                        native,
                        rhs,
                        linear_terms,
                        rc,
                        frozen_linear,
                        mode,
                        ..
                    } = &mut *w;
                    let n = native.as_mut().unwrap();
                    n.eval_stamp(
                        t,
                        &x,
                        *mode,
                        c.core.gmin,
                        false,
                        &mut arenas,
                        osdi::StampForm::TransientDelta(k),
                    )?;
                    if !n.limited {
                        let plan = osdi::LinearDeltaPlan::new(n, linear_terms, rc);
                        n.delta_system::<false>(rhs, &plan, frozen_linear, &c.core.q, &x, (k, &x))?;
                    }
                    n.limited
                };
                if cached && step == 2 {
                    let cache = w.probe_cache.as_ref().unwrap();
                    assert!(!cache.rows[rail.0].batches.is_empty());
                    assert_eq!(cache.dirty_batches[0], 1);
                    assert!(cache.dirty_batches[1..].iter().all(|&dirty| dirty == 0));
                }
                let image = arenas.devices[0].snapshot_states();
                if step == 0 {
                    positive.push((0, image.clone()));
                }
                let hit = cached && matches!(step, 1 | 4 | 5 | 7);
                assert_eq!(before == image.epoch(), hit, "step {step}, {workers}T");
                assert_eq!(image.state_values()[0].to_bits(), x[gate.0].to_bits());
                assert_eq!(declined, step >= 10);
                let n = w.native.as_ref().unwrap();
                for field in [&n.f, &n.q, &w.rhs] {
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
            }
            Ok(trace)
        };
        let reference = run(1, false)?;
        for workers in [1, 20] {
            assert_eq!(reference, run(workers, true)?);
        }
        Ok(())
    }
}
