//! Color contiguous device batches by their actual output slots. A rail
//! touched by many batches would serialize all devices; give each batch a
//! private sum for such slots and merge in fixed batch order after the barrier.
use super::*;
use std::collections::HashSet;
use std::marker::PhantomData;

// Batch boundaries fix the floating-point reduction tree, even at one worker.
pub(super) fn batch_size_for_devices(n: usize) -> usize {
    match n {
        0..128 => 16,
        128..512 => 32,
        _ => 64,
    }
}

// Consume stamps in small tiles while their loader targets are still hot.
// The private sums and their reduction boundaries span the entire batch.
const EVAL_DEVICES: usize = 16;
const MIN_PARALLEL_DEVICES: usize = 24;
const PRIVATE: u32 = 1 << 31;
const REACTIVE: u32 = 1 << 31; // source descriptor, independent of destination flags
const FIRST: u32 = 1 << 30;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Field {
    Flow,
    Charge,
    ResistJac,
    ChargeJac,
}
use Field::*;

// Public indices are strictly below FIRST - 1 and private ones have bit 31 set.
const NO_CHARGE: u32 = FIRST - 1;

#[derive(Debug)]
struct RowTargets {
    flow: u32,
    charge: u32,
}

#[derive(Debug)]
enum JacobianSources {
    // Consecutive descriptors, either all reactive or all resistive.
    Contiguous(std::ops::Range<usize>),
    // Grounded pins can leave holes. REACTIVE marks the ordered subset
    // that also consumes a JQ destination in a split stamp.
    Indexed(Arc<[u32]>),
}

impl JacobianSources {
    fn new(keys: &[u32], patterns: &mut HashSet<Arc<[u32]>>) -> Self {
        let first = keys.first().copied().unwrap_or(0);
        let start = (first & !REACTIVE) as usize;
        if keys.iter().enumerate().all(|(i, &k)| {
            k & REACTIVE == first & REACTIVE && (k & !REACTIVE) as usize == start + i
        }) {
            return Self::Contiguous(start..start + keys.len());
        }
        if let Some(indices) = patterns.get(keys) {
            return Self::Indexed(indices.clone());
        }
        let indices = Arc::<[u32]>::from(keys);
        patterns.insert(indices.clone());
        Self::Indexed(indices)
    }
}

#[derive(Debug, Default)]
struct BatchPlan {
    color: usize,
    // Both streams use compact local order. A private flow destination
    // still reads the original global voltage, never the private sum index.
    voltage: Vec<u32>,
    rows: Vec<RowTargets>,
    // One source per JR destination.
    jr: Vec<u32>,
    jq: Vec<u32>,
    sources: Vec<JacobianSources>,
    device_offsets: Vec<[usize; 3]>,
    charge: std::ops::Range<usize>,
    shared: Vec<(Field, u32)>,
}
#[derive(Clone, Debug)]
struct Batch {
    plan: Arc<BatchPlan>,
    sums: Vec<[f64; 3]>,
    hits: u64,
    checked: u64,
    limited: bool,
    bound: f64,
}
#[derive(Clone, Debug, Default)]
struct ColorSize {
    batches: usize,
    devices: usize,
}

impl ColorSize {
    fn parallel(&self, workers: usize) -> bool {
        workers > 1 && self.batches > 1 && self.devices >= MIN_PARALLEL_DEVICES
    }
}

type Stamp<'a> = Option<zams_osdi::InstanceEvalOutput<'a>>;

// Each slot owns its stamp storage between calls. During a pass it also
// holds the disjoint slices for that batch, including its local LTE output.
// Only the lane claiming this index locks it, so no lock is shared by
// competing workers. The same slot survives through deferred scatter.
pub(super) type Stamps = Vec<Mutex<Tile<'static>>>;

pub(super) struct Tile<'a> {
    stamps: Vec<Stamp<'a>>,
    work: Option<Work<'a>>,
}

struct Work<'a> {
    devs: &'a mut [Instance],
    native: &'a mut [OsdiArena],
    batch: &'a mut Batch,
    bypass: Option<BypassSlice<'a>>,
    local: &'a mut [f64],
}

impl Tile<'_> {
    #[cfg(test)]
    pub(super) fn is_idle(&self) -> bool {
        self.work.is_none() && self.stamps.is_empty()
    }

    fn evaluate(
        &mut self,
        first: usize,
        dst: &Targets<'_>,
        request: &DeviceEvaluation<'_>,
    ) -> Result<()> {
        let Work {
            devs,
            native,
            batch,
            local,
            bypass,
        } = self.work.as_mut().unwrap();
        batch.hits = 0;
        batch.checked = 0;
        for (part, (devs, native)) in devs
            .chunks_mut(EVAL_DEVICES)
            .zip(std::mem::take(native).chunks_mut(EVAL_DEVICES))
            .enumerate()
        {
            let offset = part * EVAL_DEVICES;
            if let Some(cache) = bypass {
                let (hits, checked) = batch.plan.evaluate_bypass(
                    offset,
                    devs,
                    native,
                    cache.take(devs.len()),
                    &mut self.stamps,
                    request,
                )?;
                batch.hits += hits;
                batch.checked += checked;
            } else {
                batch.plan.evaluate(
                    first + offset,
                    offset,
                    devs,
                    native,
                    &mut self.stamps,
                    request,
                )?;
            }
            if batch.plan.color == 0 {
                let _scatter = crate::profiling::Stage::Scatter.enter();
                batch.scatter(offset, &self.stamps, local, dst, request);
                self.stamps.clear();
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub(super) struct Colors {
    batch_size: usize,
    batches: Vec<Batch>,
    order: Arc<[usize]>,
    color_sizes: Arc<[ColorSize]>,
    // Stable (batch, subtotal) references grouped by destination. Each
    // parallel merge job owns whole destinations, including the FIRST write.
    merge: Arc<[(usize, usize)]>,
    merge_offsets: Arc<[usize]>,
    clear_jr: Arc<[usize]>,
    clear_charge: Arc<[usize]>,
}

// Keep the lifetime of each exclusive slice in its handle. Only Colors::run
// publishes the handles to workers. The color construction below guarantees
// distinct output indices across simultaneous batches, including merged
// charge representatives and repeated descriptor coordinates.
struct Output<'a> {
    ptr: *mut f64,
    len: usize,
    borrow: PhantomData<&'a mut [f64]>,
}
unsafe impl Sync for Output<'_> {}
impl<'a> From<&'a mut [f64]> for Output<'a> {
    fn from(v: &'a mut [f64]) -> Self {
        Self {
            ptr: v.as_mut_ptr(),
            len: v.len(),
            borrow: PhantomData,
        }
    }
}
impl Output<'_> {
    unsafe fn write(&self, slot: usize, v: f64, first: bool) {
        assert!(slot < self.len);
        // SAFETY: the caller owns this slot for the duration of the batch.
        unsafe {
            let p = self.ptr.add(slot);
            *p = if first { 0. + v } else { *p + v };
        }
    }
}
pub(super) struct Buffers<'a> {
    pub flow: &'a mut [f64],
    pub lim: &'a mut [f64],
    pub scale: &'a mut [f64],
    pub charge: &'a mut [f64],
    pub qlim: &'a mut [f64],
    pub jr: &'a mut [f64],
    pub jq: &'a mut [f64],
}
struct Targets<'a> {
    endpoint: bool,
    limit: bool,
    flow: Output<'a>,
    lim: Output<'a>,
    scale: Output<'a>,
    charge: Output<'a>,
    qlim: Output<'a>,
    jr: Output<'a>,
    jq: Output<'a>,
}
impl Targets<'_> {
    unsafe fn write(&self, field: Field, dst: usize, v: [f64; 3], first: bool) {
        // SAFETY: run dispatches batches of a single certified color. Private
        // sums are merged only after all workers have released their borrows.
        unsafe {
            match field {
                Flow => {
                    self.flow.write(dst, v[0], first);
                    if self.limit {
                        self.lim.write(dst, v[1], first);
                    }
                    if self.endpoint {
                        self.scale.write(dst, v[2], first);
                    }
                }
                Charge => {
                    self.charge.write(dst, v[0], first);
                    if self.limit {
                        self.qlim.write(dst, v[1], first);
                    }
                }
                ResistJac => self.jr.write(dst, v[0], first),
                ChargeJac => self.jq.write(dst, v[0], first),
            }
        }
    }
}

impl BatchPlan {
    fn evaluate_bypass<'a>(
        &self,
        offset: usize,
        devs: &mut [Instance],
        mut native: &'a mut [OsdiArena],
        mut cache: BypassSlice<'a>,
        stamps: &mut Vec<Stamp<'a>>,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(u64, u64)> {
        let mut hits = 0;
        let mut checked = 0;
        let mut start = 0;
        while !native.is_empty() {
            // Keep native vector lanes on contiguous misses.
            let count = if cache.policy.is_some() {
                devs[start..]
                    .iter_mut()
                    .enumerate()
                    .position(|(i, d)| cache.matches(i, d, request))
                    .unwrap_or(native.len())
            } else {
                native.len()
            };
            if count != 0 {
                let (run, tail) = native.split_at_mut(count);
                native = tail;
                let i = offset + start;
                let bindings = self.device_offsets[i..=i + count]
                    .windows(2)
                    .map(|pair| &self.voltage[pair[0][0]..pair[1][0]]);
                OsdiArena::eval_mapped_batch(
                    run,
                    request.x,
                    bindings,
                    request.t,
                    request.flags,
                    request.gmin,
                    if request.need_jacobian {
                        MappedStamp::Newton
                    } else {
                        MappedStamp::Residual
                    },
                    |out| {
                        checked += u64::from(cache.take(1).observe(&devs[start], request, &out));
                        stamps.push(Some(out));
                        start += 1;
                    },
                )
                .map_err(native_error)?;
            }
            if let Some((arena, tail)) = native.split_first_mut() {
                native = tail;
                stamps.push(Some(cache.take(1).affine(&devs[start], arena, request)));
                hits += 1;
                start += 1;
            } else {
                break;
            }
        }
        Ok((hits, checked))
    }

    fn evaluate<'a>(
        &self,
        first: usize,
        offset: usize,
        devs: &mut [Instance],
        native: &'a mut [OsdiArena],
        stamps: &mut Vec<Stamp<'a>>,
        request: &DeviceEvaluation<'_>,
    ) -> Result<()> {
        let bindings = self.device_offsets[offset..=offset + native.len()]
            .windows(2)
            .map(|pair| &self.voltage[pair[0][0]..pair[1][0]]);
        if request.trial.is_none() {
            return OsdiArena::eval_mapped_batch(
                native,
                request.x,
                bindings,
                request.t,
                request.flags,
                request.gmin,
                request.mapped_stamp(),
                |out| stamps.push(Some(out)),
            )
            .map_err(native_error);
        }
        // A trial can substitute anchors or change limiter flags per device.
        for (j, ((dev, arena), rows)) in devs.iter_mut().zip(native).zip(bindings).enumerate() {
            stamps.push(request.evaluate_trial(first + j, arena, dev, Some(rows))?);
        }
        Ok(())
    }

    #[inline]
    fn scatter_device<F: FnMut(Field, u32, [f64; 3])>(
        &self,
        j: usize,
        out: &zams_osdi::InstanceEvalOutput<'_>,
        local: Option<&mut [f64]>,
        jac: bool,
        combined: Option<f64>,
        add: &mut F,
    ) {
        let [start, r, q] = self.device_offsets[j];
        let [end, r_end, q_end] = self.device_offsets[j + 1];
        let rows = &self.rows[start..end];
        // Check the compact shape once, outside the per-pin loop.
        let n = rows.len();
        assert!(
            out.f.len() == n
                && out.q.len() == n
                && out.lim_rhs_resist.len() == n
                && out.lim_rhs_react.len() == n
        );
        // Each field is independent. Keep the compact rows and the CSC
        // streams in their own original order, including duplicate slots.
        if let Some(charges) = local {
            charges.copy_from_slice(out.q);
        }
        for (k, row) in rows.iter().enumerate() {
            let current = out.f[k];
            add(
                Flow,
                row.flow,
                [current, out.lim_rhs_resist[k], current.abs()],
            );
            if row.charge != NO_CHARGE {
                add(Charge, row.charge, [out.q[k], out.lim_rhs_react[k], 0.]);
            }
        }
        if !jac {
            return;
        }

        let jr = &self.jr[r..r_end];
        // Native combined stamps already contain k*JQ. Don't walk the
        // reactive subset or test a reactive flag per descriptor in that case.
        let resist_only = q == q_end || (combined.is_some() && out.jq.is_empty());
        match &self.sources[j] {
            JacobianSources::Contiguous(range) => {
                let resist = jr.iter().zip(&out.jr[range.clone()]);
                if resist_only {
                    for (&dst, &v) in resist {
                        add(ResistJac, dst, [v, 0., 0.]);
                    }
                } else if let Some(c) = combined {
                    for ((&dst, &v), &cap) in resist.zip(&out.jq[range.clone()]) {
                        add(ResistJac, dst, [v + c * cap, 0., 0.]);
                    }
                } else {
                    let charge = self.jq[q..q_end].iter().zip(&out.jq[range.clone()]);
                    for ((&dst, &v), (&slot, &cap)) in resist.zip(charge) {
                        add(ChargeJac, slot, [cap, 0., 0.]);
                        add(ResistJac, dst, [v, 0., 0.]);
                    }
                }
            }
            JacobianSources::Indexed(keys) => {
                let resist = keys.iter().zip(jr);
                if resist_only {
                    for (&key, &dst) in resist {
                        add(ResistJac, dst, [out.jr[(key & !REACTIVE) as usize], 0., 0.]);
                    }
                } else if let Some(c) = combined {
                    for (&key, &dst) in resist {
                        let k = (key & !REACTIVE) as usize;
                        let mut v = out.jr[k];
                        if key & REACTIVE != 0 {
                            v += c * out.jq[k];
                        }
                        add(ResistJac, dst, [v, 0., 0.]);
                    }
                } else {
                    let mut reactive = self.jq[q..q_end].iter();
                    for (&key, &dst) in resist {
                        let k = (key & !REACTIVE) as usize;
                        if key & REACTIVE != 0 {
                            add(ChargeJac, *reactive.next().unwrap(), [out.jq[k], 0., 0.]);
                        }
                        add(ResistJac, dst, [out.jr[k], 0., 0.]);
                    }
                    debug_assert_eq!(reactive.len(), 0);
                }
            }
        }
    }
}

impl Batch {
    fn scatter(
        &mut self,
        offset: usize,
        stamps: &[Stamp<'_>],
        local: &mut [f64],
        dst: &Targets<'_>,
        request: &DeviceEvaluation<'_>,
    ) {
        let endpoint = dst.endpoint;
        let limit = dst.limit;
        let fresh = request.trial.is_none();
        let jac = request.need_jacobian;
        let combined = request.combined;
        if offset == 0 {
            self.bound = f64::INFINITY;
            self.limited = false;
            // A latent device can skip the planned first writer.
            if !fresh {
                self.sums.fill([0.; 3]);
            }
        }

        let plan = &self.plan;
        let mut add = |f, s: u32, v: [f64; 3]| {
            if s & PRIVATE != 0 {
                let sum = &mut self.sums[(s & !(PRIVATE | FIRST)) as usize];
                if fresh && s & FIRST != 0 {
                    // Match accumulation into a zeroed buffer, even for -0.
                    *sum = v.map(|x| 0. + x);
                    return;
                }
                sum[0] += v[0];
                if matches!(f, Flow | Charge) {
                    if limit {
                        sum[1] += v[1];
                    }
                    if endpoint && f == Flow {
                        sum[2] += v[2];
                    }
                }
            } else {
                // SAFETY: s is in this batch's statically colored footprint.
                unsafe {
                    dst.write(f, (s & !FIRST) as usize, v, fresh && s & FIRST != 0);
                }
            }
        };
        for (k, stamp) in stamps.iter().enumerate() {
            let j = offset + k;
            let Some(out) = stamp else {
                continue;
            };
            let [start, ..] = plan.device_offsets[j];
            let [end, ..] = plan.device_offsets[j + 1];
            self.limited |= out.limited;
            if let Some(h) = out.bound_step {
                self.bound = self.bound.min(h);
            }
            plan.scatter_device(
                j,
                out,
                endpoint.then(|| &mut local[start..end]),
                jac,
                combined,
                &mut add,
            );
        }
    }
}

impl Colors {
    #[cfg(test)]
    fn new(devices: &[Arc<InstanceSlots>], n: usize, nr: usize, nq: usize) -> Option<Self> {
        Self::build(devices, n, nr, nq, false)
    }

    pub(super) fn grain(&self) -> usize {
        self.batch_size
    }

    pub(super) fn build(
        devices: &[Arc<InstanceSlots>],
        n: usize,
        nr: usize,
        nq: usize,
        bypass: bool,
    ) -> Option<Self> {
        if [n, nr, nq].iter().any(|&len| len >= FIRST as usize)
            || devices.iter().any(|d| {
                d.static_slots
                    .last()
                    .is_some_and(|&(k, _)| k >= REACTIVE as usize)
            })
        {
            return None;
        }
        let base = [0, n, 2 * n, 2 * n + nr];
        let lengths = [n, n, nr, nq];
        let visits = |dev: &InstanceSlots, op: &mut dyn FnMut(Field, usize, usize)| {
            for (k, (&i, &q)) in dev.rows.iter().zip(&dev.charge_rows).enumerate() {
                op(Flow, k, i);
                if q != GROUND {
                    op(Charge, k, q.0);
                }
            }
            let mut reactive = dev.charge_slots.iter().peekable();
            for &(k, s) in &dev.static_slots {
                let both = reactive.next_if(|&&(j, _)| j == k).is_some();
                // Descriptor indices carry the reactive flag only in JR ops.
                op(ResistJac, k | if both { REACTIVE as usize } else { 0 }, s);
            }
            assert!(reactive.next().is_none(), "JQ must be a subset of JR");
            for &(k, s) in &dev.charge_slots {
                op(ChargeJac, k, s);
            }
        };
        let mut last = vec![usize::MAX; 2 * n + nr + nq];
        let mut count = vec![0usize; last.len()];
        // Keep the original FP reduction tree for default-off simulations.
        let batch_size = batch_size_for_devices(devices.len());
        for (id, group) in devices.chunks(batch_size).enumerate() {
            for dev in group {
                assert_eq!(dev.rows.len(), dev.charge_rows.len());
                visits(dev, &mut |f, _, s| {
                    // Check the field before flattening. A JR past its end
                    // could otherwise alias a valid JQ during coloring.
                    assert!(s < lengths[f as usize], "{f:?} slot {s} out of range");
                    let k = base[f as usize] + s;
                    if last[k] != id {
                        count[k] += 1;
                        last[k] = id;
                    }
                });
            }
        }
        // Used colors per slot. At most four batches share a nonprivate
        // destination, so this list remains bounded on high-fanout rails.
        let mut used = vec![[usize::MAX; 4]; last.len()];
        let mut batches = Vec::new();
        let mut num_colors = 0;
        let mut unavailable = Vec::new();
        let mut private_index = vec![0; last.len()];
        last.fill(usize::MAX);
        // Intern the actual index sequences: even the same descriptor can
        // lose different entries to ground or charge-row projection.
        let mut patterns = HashSet::<Arc<[u32]>>::new();
        let mut sources = Vec::new();
        let mut offset = 0;
        for (id, group) in devices.chunks(batch_size).enumerate() {
            let end = offset + group.iter().map(|d| d.rows.len()).sum::<usize>();
            let mut batch = BatchPlan {
                charge: offset..end,
                voltage: Vec::with_capacity(end - offset),
                rows: Vec::with_capacity(end - offset),
                jr: Vec::with_capacity(group.iter().map(|d| d.static_slots.len()).sum()),
                jq: Vec::with_capacity(group.iter().map(|d| d.charge_slots.len()).sum()),
                sources: Vec::with_capacity(group.len()),
                device_offsets: Vec::with_capacity(group.len() + 1),
                ..Default::default()
            };
            offset = end;
            let mut public = Vec::new();
            unavailable.resize(num_colors, false);
            unavailable.fill(false);
            for dev in group {
                let start = batch.rows.len();
                batch
                    .device_offsets
                    .push([start, batch.jr.len(), batch.jq.len()]);
                visits(dev, &mut |f, source, s| {
                    let k = base[f as usize] + s;
                    let first = last[k] != id;
                    if first {
                        last[k] = id;
                        if count[k] > 4 {
                            private_index[k] = batch.shared.len();
                            batch.shared.push((f, s as u32));
                        } else {
                            for &c in used[k].iter().take_while(|&&c| c != usize::MAX) {
                                unavailable[c] = true;
                            }
                            public.push(k);
                        }
                    }
                    let dst = if count[k] > 4 {
                        PRIVATE | private_index[k] as u32 | if first { FIRST } else { 0 }
                    } else {
                        s as u32
                    };
                    match f {
                        Flow => {
                            batch.voltage.push(s as u32);
                            batch.rows.push(RowTargets {
                                flow: dst,
                                charge: NO_CHARGE,
                            });
                        }
                        Charge => batch.rows[start + source].charge = dst,
                        ResistJac => {
                            sources.push(u32::try_from(source).unwrap());
                            batch.jr.push(dst);
                        }
                        ChargeJac => batch.jq.push(dst),
                    }
                });
                batch
                    .sources
                    .push(JacobianSources::new(&sources, &mut patterns));
                sources.clear();
            }
            batch
                .device_offsets
                .push([batch.rows.len(), batch.jr.len(), batch.jq.len()]);
            batch.color = unavailable.iter().position(|&x| !x).unwrap_or(num_colors);
            num_colors = num_colors.max(batch.color + 1);
            for k in public {
                *used[k].iter_mut().find(|c| **c == usize::MAX).unwrap() = batch.color;
            }
            if batch.shared.len() > FIRST as usize {
                return None;
            }
            batches.push(batch);
        }
        // Identify the first writer in dispatch order. All-active passes
        // can initialize these slots directly and clear only the unowned
        // slots. Shared slots have a separate first writer at merge time.
        let mut seen = vec![false; last.len()];
        let mut ids: Vec<_> = (0..batches.len()).collect();
        ids.sort_by_key(|&b| batches[b].color);
        for &id in &ids {
            let mut mark = |field: Field, dst: &mut u32| {
                if *dst & PRIVATE == 0
                    && !std::mem::replace(&mut seen[base[field as usize] + *dst as usize], true)
                {
                    *dst |= FIRST;
                }
            };
            let batch = &mut batches[id];
            for row in &mut batch.rows {
                mark(Flow, &mut row.flow);
                if row.charge != NO_CHARGE {
                    mark(Charge, &mut row.charge);
                }
            }
            for dst in &mut batch.jr {
                mark(ResistJac, dst);
            }
            for dst in &mut batch.jq {
                mark(ChargeJac, dst);
            }
        }
        // Private sums merge in netlist order, independent of coloring.
        for batch in &mut batches {
            for (field, dst) in &mut batch.shared {
                if !std::mem::replace(&mut seen[base[*field as usize] + *dst as usize], true) {
                    *dst |= FIRST;
                }
            }
        }
        // Native starts zeroed. Unowned rows and JQ slots stay zero.
        // JR also receives linear terms in place, and a direct probe writes
        // Q in flow order, so retain resets for these two exceptions only.
        let clear_jr = (0..nr)
            .filter(|&k| !seen[base[ResistJac as usize] + k])
            .collect();
        let clear_charge = (0..n)
            .filter(|&k| seen[k] && !seen[base[Charge as usize] + k])
            .collect();
        let mut sizes = vec![ColorSize::default(); num_colors];
        for batch in &batches {
            let size = &mut sizes[batch.color];
            size.batches += 1;
            // The final offset is a sentinel. Count a partial tail exactly.
            size.devices += batch.device_offsets.len() - 1;
        }
        let mut merge: Vec<_> = batches
            .iter()
            .enumerate()
            .flat_map(|(b, batch)| (0..batch.shared.len()).map(move |s| (b, s)))
            .collect();
        let key = |&(b, s): &(usize, usize)| {
            let (field, slot) = batches[b].shared[s];
            (field, slot & !FIRST)
        };
        let mut merge_offsets = vec![0];
        if bypass {
            merge.sort_by_key(key);
            for group in merge.chunk_by(|a, b| key(a) == key(b)) {
                merge_offsets.push(merge_offsets.last().unwrap() + group.len());
            }
        } else {
            // A single lane visits all subtotals in original batch order.
            merge_offsets.push(merge.len());
        }
        Some(Self {
            merge: merge.into(),
            merge_offsets: merge_offsets.into(),
            batch_size,
            color_sizes: sizes.into(),
            clear_jr,
            clear_charge,
            batches: batches
                .into_iter()
                .map(|plan| Batch {
                    sums: vec![[0.; 3]; plan.shared.len()],
                    plan: Arc::new(plan),
                    hits: 0,
                    checked: 0,
                    bound: f64::INFINITY,
                    limited: false,
                })
                .collect(),
            order: ids.into(),
        })
    }

    pub(super) fn stamps(&self) -> Stamps {
        self.batches
            .iter()
            .map(|batch| {
                let count = batch.plan.device_offsets.len() - 1;
                // Only later colors must retain every stamp until their barrier.
                let stamps = Vec::with_capacity(if batch.plan.color == 0 {
                    count.min(EVAL_DEVICES)
                } else {
                    count
                });
                Mutex::new(Tile { stamps, work: None })
            })
            .collect()
    }

    // A scalar trial uses ordinary slice additions, but must round at the
    // same boundaries as the parallel reduction. Public slots follow color
    // order. Extract each private subtotal into scratch and reset that slot
    // to +0 before the next batch, then merge in netlist order.
    pub(super) fn scalar_order(
        &self,
        buffers: &mut Buffers<'_>,
        request: &DeviceEvaluation<'_>,
        mut scatter: impl FnMut(std::ops::Range<usize>, std::ops::Range<usize>, &mut Buffers<'_>),
    ) {
        let mut sums = vec![Vec::new(); self.batches.len()];
        let shared = |id: usize, buffers: &mut Buffers<'_>, visit: &mut dyn FnMut(&mut f64)| {
            for &(field, slot) in &self.batches[id].plan.shared {
                let i = (slot & !FIRST) as usize;
                match field {
                    Flow => {
                        visit(&mut buffers.flow[i]);
                        visit(&mut buffers.lim[i]);
                        visit(&mut buffers.scale[i]);
                    }
                    Charge => {
                        visit(&mut buffers.charge[i]);
                        visit(&mut buffers.qlim[i]);
                    }
                    ResistJac if request.need_jacobian => visit(&mut buffers.jr[i]),
                    ChargeJac if request.need_jacobian && request.combined.is_none() => {
                        visit(&mut buffers.jq[i])
                    }
                    _ => {}
                }
            }
        };
        for &id in &*self.order {
            let plan = &self.batches[id].plan;
            let start = id * self.batch_size;
            let end = start + plan.device_offsets.len() - 1;
            scatter(start..end, plan.charge.clone(), buffers);
            shared(id, buffers, &mut |v| sums[id].push(std::mem::take(v)));
        }
        for (id, sum) in sums.into_iter().enumerate() {
            let mut values = sum.into_iter();
            shared(id, buffers, &mut |v| *v += values.next().unwrap());
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn run(
        &mut self,
        devices: &mut [Instance],
        arenas: &mut [OsdiArena],
        slots: &mut Stamps,
        mut bypass: Option<BypassSlice<'_>>,
        charge: &mut [f64],
        buffers: Buffers<'_>,
        workers: usize,
        endpoint: bool,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(bool, f64, u64, u64)> {
        let dst = self.targets(buffers, endpoint, request);
        let size = self.batch_size;
        assert_eq!(devices.len(), arenas.len());
        assert_eq!(devices.len().div_ceil(size), slots.len());
        let mut rest = charge;
        let mut jobs = devices
            .chunks_mut(size)
            .zip(arenas.chunks_mut(size))
            .zip(&mut self.batches);
        // Map in place over identical layouts. Attach each exclusive borrow
        // once, so subsequent colors can index the same tiles directly.
        let mut tiles: Vec<_> = std::mem::take(slots)
            .into_iter()
            .map(|slot| {
                let ((devs, native), batch) = jobs.next().unwrap();
                let (local, tail) = std::mem::take(&mut rest).split_at_mut(batch.plan.charge.len());
                rest = tail;
                Mutex::new(Tile {
                    stamps: slot.into_inner().unwrap().stamps,
                    work: Some(Work {
                        bypass: bypass.as_mut().map(|cache| cache.take(devs.len())),
                        devs,
                        native,
                        batch,
                        local,
                    }),
                })
            })
            .collect();
        let result = (|| {
            // Color zero has disjoint public slots and consumes its stamps
            // immediately on the evaluating worker.
            parallel_tiles(&mut tiles, None, workers, |id, tile| {
                tile.evaluate(id * size, &dst, request)
            })?;
            let _scatter = crate::profiling::Stage::Scatter.enter();
            let mut order = &self.order[..];
            for (color, size) in self.color_sizes.iter().enumerate() {
                let (ids, tail) = order.split_at(size.batches);
                order = tail;
                if color == 0 {
                    continue;
                }
                // FIRST flags and public sums require a barrier per color.
                // Amortize wakeups over two batches for cheaper scatter work.
                let lanes = if size.parallel(workers) {
                    workers.min(size.batches.div_ceil(2).max(2))
                } else {
                    1
                };
                parallel_tiles(&mut tiles, Some(ids), lanes, |_, tile| {
                    let job = tile.work.as_mut().unwrap();
                    job.batch.scatter(0, &tile.stamps, job.local, &dst, request);
                    Ok(())
                })?;
            }
            Ok(())
        })();
        // Drop all borrows even after a failed callback. Clear non-dropping
        // stamps in O(1) and reuse both levels of storage in place.
        *slots = tiles
            .into_iter()
            .map(|tile| {
                let mut stamps = tile
                    .into_inner()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                    .stamps;
                stamps.clear();
                Mutex::new(Tile {
                    stamps: stamps.into_iter().map(|_| None).collect(),
                    work: None,
                })
            })
            .collect();
        result?;
        let _scatter = crate::profiling::Stage::Scatter.enter();
        self.merge_private(&dst, request, workers)
    }

    fn targets<'a>(
        &self,
        buffers: Buffers<'a>,
        endpoint: bool,
        request: &DeviceEvaluation<'_>,
    ) -> Targets<'a> {
        let _scatter = crate::profiling::Stage::Scatter.enter();
        let limit = request.mode.limit;
        if request.trial.is_none() {
            for &s in &*self.clear_charge {
                buffers.charge[s] = 0.;
            }
            if request.need_jacobian {
                for &s in &*self.clear_jr {
                    buffers.jr[s] = 0.;
                }
            }
        }
        Targets {
            endpoint,
            limit,
            flow: buffers.flow.into(),
            lim: buffers.lim.into(),
            scale: buffers.scale.into(),
            charge: buffers.charge.into(),
            qlim: buffers.qlim.into(),
            jr: buffers.jr.into(),
            jq: buffers.jq.into(),
        }
    }

    // All colors have joined. Merge in netlist batch order regardless of
    // color, worker count or completion order.
    fn merge_private(
        &self,
        dst: &Targets<'_>,
        request: &DeviceEvaluation<'_>,
        workers: usize,
    ) -> Result<(bool, f64, u64, u64)> {
        let jac = request.need_jacobian;
        let combined = request.combined.is_some();
        let fresh = request.trial.is_none();
        let groups = self.merge_offsets.len() - 1;
        let lanes = workers_for(workers, self.merge.len(), 256).min(groups);
        crate::linear::parallel(&mut vec![(); lanes], lanes, 1, |lane, ()| {
            let start = self.merge_offsets[lane * groups / lanes];
            let end = self.merge_offsets[(lane + 1) * groups / lanes];
            for &(b, i) in &self.merge[start..end] {
                let batch = &self.batches[b];
                let (f, s) = batch.plan.shared[i];
                let v = batch.sums[i];
                if matches!(f, Flow | Charge) || jac && (f != ChargeJac || !combined) {
                    // SAFETY: colors have joined and no destination spans two lanes.
                    unsafe { dst.write(f, (s & !FIRST) as usize, v, fresh && s & FIRST != 0) }
                }
            }
            Ok(())
        })?;
        let mut limited = false;
        let mut bound = f64::INFINITY;
        let mut hits = 0;
        let mut checked = 0;
        for batch in &self.batches {
            limited |= batch.limited;
            bound = bound.min(batch.bound);
            hits += batch.hits;
            checked += batch.checked;
        }
        Ok((limited, bound, hits, checked))
    }
}

#[test]
fn color_grain_counts_actual_devices_in_partial_batches() {
    let device = |row| {
        Arc::new(InstanceSlots {
            rows: Arc::from([row]),
            charge_rows: vec![GROUND],
            static_slots: vec![],
            charge_slots: vec![],
            columns: vec![],
        })
    };
    // Batches 0 and 1 conflict. The tail joins batch 0 in the first color.
    for tail in [7, 8] {
        let mut devices = vec![device(0); 32];
        devices.resize(32 + tail, device(1));
        let colors = Colors::new(&devices, 2, 0, 0).unwrap();
        assert_eq!(&*colors.order, &[0, 2, 1]);
        let first = &colors.color_sizes[0];
        assert_eq!(first.devices, 16 + tail);
        assert!(!first.parallel(1));
        assert_eq!(first.parallel(20), tail == 8);
        assert!(!colors.color_sizes[1].parallel(20));
    }
}

#[test]
fn projected_charge_rows_do_not_change_voltage_or_flow_bindings() {
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([2, 0, 1]),
        charge_rows: vec![GROUND, Node(1), Node(1)],
        static_slots: vec![],
        charge_slots: vec![],
        columns: vec![],
    });
    let colors = Colors::new(&[device], 3, 0, 0).unwrap();
    let plan = &colors.batches[0].plan;
    assert_eq!(plan.voltage, [2, 0, 1]);
    let rows = &plan.rows;
    assert_eq!(
        [rows[0].flow, rows[1].flow, rows[2].flow],
        [FIRST | 2, FIRST, FIRST | 1]
    );
    assert_eq!(rows[0].charge, NO_CHARGE);
    assert_eq!(rows[1].charge, FIRST | 1);
    assert_eq!(rows[2].charge, 1);
    assert_eq!(&*colors.clear_charge, &[0, 2]);
}

#[test]
fn jacobian_sources_share_only_matching_descriptor_selections() {
    let device = |row, reactive| {
        Arc::new(InstanceSlots {
            rows: Arc::from([row]),
            charge_rows: vec![Node(row)],
            static_slots: vec![(1, row), (7, row), (70_000, row)],
            charge_slots: vec![(reactive, row)],
            columns: vec![row],
        })
    };
    let mut devices = vec![device(0, 7); 16];
    devices.extend([device(1, 7), device(2, 1)]);
    let colors = Colors::new(&devices, 3, 3, 3).unwrap();
    fn indexed(source: &JacobianSources) -> &Arc<[u32]> {
        let JacobianSources::Indexed(keys) = source else {
            panic!("expected noncontiguous descriptors");
        };
        keys
    }
    let first = indexed(&colors.batches[0].plan.sources[0]);
    let tail = &colors.batches[1].plan;
    assert!(Arc::ptr_eq(first, indexed(&tail.sources[0])));
    assert_eq!(**first, [1, REACTIVE | 7, 70_000]);
    assert_eq!(**indexed(&tail.sources[1]), [REACTIVE | 1, 7, 70_000]);
    assert_eq!(tail.jr, [FIRST | 1, 1, 1, FIRST | 2, 2, 2]);
    assert_eq!(tail.jq, [FIRST | 1, FIRST | 2]);
}

#[test]
#[should_panic(expected = "ResistJac slot 1 out of range")]
fn invalid_resist_slot_cannot_spill_into_charge_slots() {
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([0]),
        charge_rows: vec![Node(0)],
        static_slots: vec![(0, 1)],
        charge_slots: vec![(0, 0)],
        columns: vec![0],
    });
    Colors::new(&[device], 1, 1, 1);
}

#[test]
#[should_panic(expected = "JQ must be a subset of JR")]
fn invalid_charge_descriptor_cannot_shorten_a_stamp() {
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([0]),
        charge_rows: vec![Node(0)],
        static_slots: vec![(0, 0)],
        charge_slots: vec![(1, 0)],
        columns: vec![0],
    });
    Colors::new(&[device], 1, 1, 1);
}

#[test]
fn contiguous_jacobians_use_the_selected_slice_in_descriptor_order() {
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([0]),
        charge_rows: vec![Node(0)],
        static_slots: vec![(1, 0), (2, 0), (3, 0)],
        charge_slots: vec![(1, 0), (2, 0), (3, 0)],
        columns: vec![0],
    });
    let colors = Colors::new(&[device], 1, 1, 1).unwrap();
    let plan = &colors.batches[0].plan;
    assert!(matches!(&plan.sources[0], JacobianSources::Contiguous(r) if *r == (1..4)));
    let mut out = zams_osdi::InstanceEvalOutput {
        scatter: &Default::default(),
        f: &[0.],
        q: &[0.],
        jr: &[f64::NAN, 1e20, -1e20, 3.],
        jq: &[f64::NAN, 1., 2., 4.],
        lim_rhs_resist: &[0.],
        lim_rhs_react: &[0.],
        limited: false,
        bound_step: None,
    };
    let run = |out: &zams_osdi::InstanceEvalOutput<'_>, combined| {
        let mut sums = [0.; 4];
        plan.scatter_device(0, out, None, true, combined, &mut |f, _, v| {
            sums[f as usize] += v[0];
        });
        [sums[ResistJac as usize], sums[ChargeJac as usize]]
    };
    assert_eq!(run(&out, None), [3., 7.]);
    // Combining before accumulation loses the first two small charge terms.
    assert_eq!(run(&out, Some(2.)), [11., 0.]);
    out.jq = &[];
    assert_eq!(run(&out, Some(2.)), [3., 0.]);
}

#[test]
fn fused_scatter_preserves_projected_rows_and_duplicate_derivative_order() {
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([0, 1, 2]),
        charge_rows: vec![Node(1), GROUND, Node(1)],
        static_slots: vec![(0, 0), (2, 1), (3, 0), (4, 0), (5, 1)],
        charge_slots: vec![(0, 0), (3, 0), (5, 0)],
        columns: vec![],
    });
    let colors = Colors::new(&[device], 3, 2, 1).unwrap();
    let plan = &colors.batches[0].plan;
    // Cancellation leaves a small last term only in descriptor order.
    // The final reactive entry is beyond the last compact row.
    let out = zams_osdi::InstanceEvalOutput {
        scatter: &Default::default(),
        f: &[1., -2., 3.],
        q: &[4., -0., 6.],
        jr: &[1e20, f64::NAN, 7., -1e20, 8., 9.],
        jq: &[1e20, f64::NAN, f64::NAN, -1e20, f64::NAN, 10.],
        lim_rhs_resist: &[11., 12., 13.],
        lim_rhs_react: &[14., 15., 16.],
        limited: false,
        bound_step: None,
    };
    let mut local = [f64::NAN; 3];
    let mut sums = [[[0.; 3]; 3]; 4];
    plan.scatter_device(0, &out, Some(&mut local), true, None, &mut |f, dst, v| {
        let slot = &mut sums[f as usize][(dst & !FIRST) as usize];
        for (sum, x) in slot.iter_mut().zip(v) {
            *sum += x;
        }
    });
    assert_eq!(local.map(f64::to_bits), [4., -0., 6.].map(f64::to_bits));
    assert_eq!(
        sums[Flow as usize],
        [[1., 11., 1.], [-2., 12., 2.], [3., 13., 3.]]
    );
    assert_eq!(sums[Charge as usize][1], [10., 30., 0.]);
    assert_eq!(sums[ResistJac as usize][0], [8., 0., 0.]);
    assert_eq!(sums[ResistJac as usize][1], [16., 0., 0.]);
    assert_eq!(sums[ChargeJac as usize][0], [10., 0., 0.]);
}

#[test]
fn fused_scatter_handles_short_combined_and_absent_jacobians() {
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([0, 1, 2]),
        charge_rows: vec![GROUND; 3],
        static_slots: vec![(0, 0), (1, 1)],
        charge_slots: vec![(1, 1)],
        columns: vec![],
    });
    let colors = Colors::new(&[device], 3, 2, 2).unwrap();
    let plan = &colors.batches[0].plan;
    let mut out = zams_osdi::InstanceEvalOutput {
        scatter: &Default::default(),
        f: &[1., 2., 3.],
        q: &[0.; 3],
        jr: &[4., 5.],
        jq: &[f64::NAN, 6.],
        lim_rhs_resist: &[0.; 3],
        lim_rhs_react: &[0.; 3],
        limited: false,
        bound_step: None,
    };
    let run = |out: &zams_osdi::InstanceEvalOutput<'_>, jac: bool| {
        let mut flow = Vec::new();
        let mut jr = Vec::new();
        plan.scatter_device(
            0,
            out,
            None,
            jac,
            jac.then_some(2.),
            &mut |f, _, v| match f {
                Flow => flow.push(v[0]),
                ResistJac => jr.push(v[0]),
                _ => panic!("unexpected write to {f:?}"),
            },
        );
        assert_eq!(flow, out.f);
        jr
    };
    assert_eq!(run(&out, true), [4., 17.]);
    out.jr = &[4., 17.];
    out.jq = &[];
    assert_eq!(run(&out, true), [4., 17.]);
    // Anchor capture can return derivatives even for a residual-only request.
    assert!(run(&out, false).is_empty());
    out.jr = &[];
    assert!(run(&out, false).is_empty());
}

#[test]
fn first_writes_start_at_positive_zero_and_local_charge_keeps_its_sign() {
    // Five batches share slot 0 and each owns one public slot.
    // Poison both levels of accumulation before reuse.
    let devices: Vec<_> = (1..=5)
        .flat_map(|row| {
            let device = Arc::new(InstanceSlots {
                rows: Arc::from([0, row]),
                charge_rows: vec![Node(0), Node(row)],
                static_slots: vec![(0, 0), (1, row)],
                charge_slots: vec![(0, 0), (1, row)],
                columns: vec![],
            });
            std::iter::repeat_n(device, 16)
        })
        .collect();
    let mut colors = Colors::new(&devices, 6, 6, 6).unwrap();
    let map = zams_osdi::ScatterMap::default();
    let stamps: Vec<_> = std::iter::repeat_with(|| {
        Some(zams_osdi::InstanceEvalOutput {
            scatter: &map,
            f: &[-0.; 2],
            q: &[-0.; 2],
            jr: &[-0.; 2],
            jq: &[-0.; 2],
            lim_rhs_resist: &[-0.; 2],
            lim_rhs_react: &[-0.; 2],
            limited: false,
            bound_step: None,
        })
    })
    .take(16)
    .collect();
    let request = DeviceEvaluation {
        trial: None,
        x: &[],
        t: 0.,
        flags: abi::ANALYSIS_TRAN | abi::ENABLE_LIM,
        gmin: 0.,
        mode: EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        },
        need_jacobian: true,
        affine_stamp: false,
        combined: None,
    };
    let mut fields = [[f64::NAN; 6]; 7];
    let [flow, lim, scale, charge, qlim, jr, jq] = &mut fields;
    let dst = colors.targets(
        Buffers {
            flow,
            lim,
            scale,
            charge,
            qlim,
            jr,
            jq,
        },
        true,
        &request,
    );
    for batch in &mut colors.batches {
        batch.sums.fill([f64::NAN; 3]);
        let mut local = [f64::NAN; 32];
        batch.scatter(0, &stamps, &mut local, &dst, &request);
        assert!(local.iter().all(|x| x.to_bits() == (-0_f64).to_bits()));
        assert!(batch.sums.iter().all(|sum| sum[0].to_bits() == 0));
    }
    colors.merge_private(&dst, &request, 20).unwrap();
    assert!(fields.iter().flatten().all(|x| x.to_bits() == 0));

    // Mask each batch's planned first writer. A combined trial starts
    // from cleared public destinations, even after a rejected stamp.
    let state = TralTrial {
        config: Default::default(),
        image: None,
        step: 1,
        end: 1.,
        checked_time_bits: None,
    };
    let request = DeviceEvaluation {
        trial: Some(TrialEvaluation {
            state: &state,
            exact: false,
        }),
        combined: Some(2.),
        ..request
    };
    let mut stamps = stamps;
    stamps[0] = None;
    let [flow, lim, scale, charge, qlim, jr, jq] = &mut fields;
    jq.fill(f64::NAN);
    let dst = colors.targets(
        Buffers {
            flow,
            lim,
            scale,
            charge,
            qlim,
            jr,
            jq,
        },
        false,
        &request,
    );
    for batch in &mut colors.batches {
        batch.sums.fill([f64::NAN; 3]);
        let mut local = [-0.; 32];
        batch.scatter(0, &stamps, &mut local, &dst, &request);
        assert!(local.iter().all(|x| x.to_bits() == (-0_f64).to_bits()));
    }
    colors.merge_private(&dst, &request, 20).unwrap();
    assert!(fields[..6].iter().flatten().all(|x| x.to_bits() == 0));
    assert!(fields[6].iter().all(|x| x.is_nan()));
}

#[test]
fn stamp_storage_is_bounded_by_one_tile_except_for_deferred_colors() {
    // Only the first two 64-device batches conflict. All other workers
    // can consume four tiles successively, including a three-device tail.
    let devices: Vec<_> = (0..515)
        .map(|i| {
            let row = (i / 64usize).saturating_sub(1);
            Arc::new(InstanceSlots {
                rows: Arc::from([row]),
                charge_rows: vec![GROUND],
                static_slots: vec![],
                charge_slots: vec![],
                columns: vec![],
            })
        })
        .collect();
    let colors = Colors::new(&devices, 8, 0, 0).unwrap();
    let slots = colors.stamps();
    let capacity = |i: usize| slots[i].lock().unwrap().stamps.capacity();
    assert_eq!(slots.len(), 9);
    assert_eq!(capacity(1), 64);
    assert_eq!(capacity(8), 3);
    for i in [0, 2, 3, 4, 5, 6, 7] {
        assert_eq!(capacity(i), EVAL_DEVICES);
    }
}
