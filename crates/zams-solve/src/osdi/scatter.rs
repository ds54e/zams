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
    shared: Vec<(Field, usize)>,
}
#[derive(Clone, Debug)]
struct Batch {
    plan: Arc<BatchPlan>,
    sums: Vec<[f64; 3]>,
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

pub(super) type Stamp<'a> = Option<zams_osdi::InstanceEvalOutput<'a>>;

#[derive(Clone, Debug)]
pub(super) struct Colors {
    batch_size: usize,
    batches: Vec<Batch>,
    order: Arc<[usize]>,
    color_sizes: Arc<[ColorSize]>,
    clear: Arc<[Vec<usize>; 4]>,
}

// Keep the lifetime of each exclusive slice in its handle. Only Colors::scatter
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
                    self.lim.write(dst, v[1], first);
                    if self.endpoint {
                        self.scale.write(dst, v[2], first);
                    }
                }
                Charge => {
                    self.charge.write(dst, v[0], first);
                    self.qlim.write(dst, v[1], first);
                }
                ResistJac => self.jr.write(dst, v[0], first),
                ChargeJac => self.jq.write(dst, v[0], first),
            }
        }
    }
}

// JR destination and value, plus the optional split JQ write.
type Derivative = (u32, f64, Option<(u32, f64)>);

impl BatchPlan {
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
        let jr = &self.jr[r..r_end];
        let jq = &self.jq[q..q_end];
        if !jac {
            return Self::scatter_streams(rows, out, local, std::iter::empty(), add);
        }
        // An empty JQ in combined mode means the native loader already
        // included the reactive term.
        let precombined = combined.is_some() && out.jq.is_empty();
        let keys = match &self.sources[j] {
            JacobianSources::Contiguous(range) => {
                let resist = jr.iter().zip(&out.jr[range.clone()]);
                if jq.is_empty() || precombined {
                    let entries = resist.map(|(&dst, &v)| (dst, v, None));
                    return Self::scatter_streams(rows, out, local, entries, add);
                }
                let charge = &out.jq[range.clone()];
                if let Some(c) = combined {
                    let entries = resist
                        .zip(charge)
                        .map(|((&dst, &v), &q)| (dst, v + c * q, None));
                    return Self::scatter_streams(rows, out, local, entries, add);
                }
                let entries = resist
                    .zip(jq.iter().zip(charge))
                    .map(|((&dst, &v), (&slot, &q))| (dst, v, Some((slot, q))));
                return Self::scatter_streams(rows, out, local, entries, add);
            }
            JacobianSources::Indexed(keys) => keys,
        };
        let mut reactive = jq.iter();
        let entries = keys.iter().zip(jr).map(|(&key, &dst)| {
            let k = (key & !REACTIVE) as usize;
            let mut v = out.jr[k];
            if key & REACTIVE != 0 && !precombined {
                if let Some(c) = combined {
                    v += c * out.jq[k];
                } else {
                    return (dst, v, Some((*reactive.next().unwrap(), out.jq[k])));
                }
            }
            (dst, v, None)
        });
        Self::scatter_streams(rows, out, local, entries, add);
        debug_assert!(combined.is_some() || reactive.len() == 0);
    }

    #[inline]
    fn scatter_streams<F: FnMut(Field, u32, [f64; 3])>(
        rows: &[RowTargets],
        out: &zams_osdi::InstanceEvalOutput<'_>,
        mut local: Option<&mut [f64]>,
        mut derivatives: impl Iterator<Item = Derivative>,
        add: &mut F,
    ) {
        let scatter_jac = |(dst, v, charge): Derivative, add: &mut F| {
            if let Some((slot, q)) = charge {
                add(ChargeJac, slot, [q, 0., 0.]);
            }
            add(ResistJac, dst, [v, 0., 0.]);
        };

        // Pair independent streams by position only. Rows stay in compact
        // order and derivatives in descriptor order, even for repeated slots.
        for (k, row) in rows.iter().enumerate() {
            let current = out.f[k];
            add(
                Flow,
                row.flow,
                [current, out.lim_rhs_resist[k], current.abs()],
            );
            if let Some(charges) = &mut local {
                charges[k] = out.q[k];
            }
            if row.charge != NO_CHARGE {
                add(Charge, row.charge, [out.q[k], out.lim_rhs_react[k], 0.]);
            }
            if let Some(entry) = derivatives.next() {
                scatter_jac(entry, add);
            }
        }
        for entry in derivatives {
            scatter_jac(entry, add);
        }
    }
}

impl Colors {
    pub(super) fn new(
        devices: &[Arc<InstanceSlots>],
        n: usize,
        nr: usize,
        nq: usize,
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
                    if last[k] != id {
                        last[k] = id;
                        if count[k] > 4 {
                            private_index[k] = batch.shared.len();
                            batch.shared.push((f, s));
                        } else {
                            for &c in used[k].iter().take_while(|&&c| c != usize::MAX) {
                                unavailable[c] = true;
                            }
                            public.push(k);
                        }
                    }
                    let dst = if count[k] > 4 {
                        PRIVATE | u32::try_from(private_index[k]).unwrap()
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
            batches.push(batch);
        }
        // Identify the first writer in dispatch order. All-active passes
        // can initialize these slots directly and clear only the unowned
        // slots and shared reductions.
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
        let clear =
            std::array::from_fn(|f| (0..lengths[f]).filter(|&k| !seen[base[f] + k]).collect());
        let mut sizes = vec![ColorSize::default(); num_colors];
        for batch in &batches {
            let size = &mut sizes[batch.color];
            size.batches += 1;
            // The final offset is a sentinel. Count a partial tail exactly.
            size.devices += batch.device_offsets.len() - 1;
        }
        Some(Self {
            batch_size,
            color_sizes: sizes.into(),
            clear: Arc::new(clear),
            batches: batches
                .into_iter()
                .map(|plan| Batch {
                    sums: vec![[0.; 3]; plan.shared.len()],
                    plan: Arc::new(plan),
                    bound: f64::INFINITY,
                    limited: false,
                })
                .collect(),
            order: ids.into(),
        })
    }

    // Evaluation touches only per-instance storage. Schedule all batches
    // together, regardless of output conflicts. Keep the stamps borrowed
    // until scatter completes, including empty entries for latent devices.
    fn evaluate<'a>(
        &self,
        devices: &mut [Instance],
        arenas: &'a mut [OsdiArena],
        outputs: &mut [Stamp<'a>],
        workers: usize,
        request: &DeviceEvaluation<'_>,
    ) -> Result<()> {
        assert_eq!(devices.len(), arenas.len());
        assert_eq!(devices.len(), outputs.len());
        let size = self.batch_size;
        let jobs = devices
            .chunks_mut(size)
            .zip(arenas.chunks_mut(size))
            .zip(outputs.chunks_mut(size))
            .enumerate();
        crate::linear::parallel_jobs(jobs, workers, |(id, ((devs, native), stamps))| {
            let plan = &self.batches[id].plan;
            for (j, ((dev, arena), stamp)) in devs.iter_mut().zip(native).zip(stamps).enumerate() {
                let [start, ..] = plan.device_offsets[j];
                let [end, ..] = plan.device_offsets[j + 1];
                *stamp =
                    request.evaluate(id * size + j, arena, dev, Some(&plan.voltage[start..end]))?;
            }
            Ok(())
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn run(
        &mut self,
        devices: &mut [Instance],
        arenas: &mut [OsdiArena],
        slots: &mut Vec<Stamp<'static>>,
        charge: &mut [f64],
        buffers: Buffers<'_>,
        workers: usize,
        endpoint: bool,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(bool, f64)> {
        let mut outputs = std::mem::take(slots);
        let result = self
            .evaluate(devices, arenas, &mut outputs, workers, request)
            .and_then(|()| self.scatter(&outputs, charge, buffers, workers, endpoint, request));
        // Collect in place over the same element layout. Discard all borrows
        // even after a callback error, restoring only 'static empty slots.
        *slots = outputs.into_iter().map(|_| None).collect();
        result
    }

    fn scatter(
        &mut self,
        outputs: &[Stamp<'_>],
        charge: &mut [f64],
        buffers: Buffers<'_>,
        workers: usize,
        endpoint: bool,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(bool, f64)> {
        // Time the whole phase on the driver, including the color barriers
        // and private reductions, even when workers claim every scatter job.
        let _scatter = crate::profiling::Stage::Scatter.enter();
        let jac = request.need_jacobian;
        let fresh = request.trial.is_none();
        let combined = request.combined;
        if fresh {
            for &s in &self.clear[0] {
                buffers.flow[s] = 0.;
                buffers.lim[s] = 0.;
                buffers.scale[s] = 0.;
            }
            for &s in &self.clear[1] {
                buffers.charge[s] = 0.;
                buffers.qlim[s] = 0.;
            }
            if jac {
                for &s in &self.clear[2] {
                    buffers.jr[s] = 0.;
                }
                if combined.is_none() {
                    for &s in &self.clear[3] {
                        buffers.jq[s] = 0.;
                    }
                }
            }
        }
        let dst = Targets {
            endpoint,
            flow: buffers.flow.into(),
            lim: buffers.lim.into(),
            scale: buffers.scale.into(),
            charge: buffers.charge.into(),
            qlim: buffers.qlim.into(),
            jr: buffers.jr.into(),
            jq: buffers.jq.into(),
        };
        self.dispatch(charge, workers, |(first_device, batch, local)| {
            batch.bound = f64::INFINITY;
            batch.limited = false;
            batch.sums.fill([0.; 3]);

            let plan = &batch.plan;
            let mut add = |f, s: u32, v: [f64; 3]| {
                if s & PRIVATE != 0 {
                    let sum = &mut batch.sums[(s ^ PRIVATE) as usize];
                    sum[0] += v[0];
                    if matches!(f, Flow | Charge) {
                        sum[1] += v[1];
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
            let count = plan.device_offsets.len() - 1;
            let stamps = &outputs[first_device..first_device + count];
            for (j, stamp) in stamps.iter().enumerate() {
                let Some(out) = stamp else {
                    continue;
                };
                let [start, ..] = plan.device_offsets[j];
                let [end, ..] = plan.device_offsets[j + 1];
                batch.limited |= out.limited;
                if let Some(h) = out.bound_step {
                    batch.bound = batch.bound.min(h);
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
            Ok(())
        })?;
        Ok(self.merge_private(&dst, jac, combined.is_some()))
    }

    // All colors have joined. Merge in netlist batch order regardless of
    // color, worker count or completion order.
    fn merge_private(&self, dst: &Targets<'_>, jac: bool, combined: bool) -> (bool, f64) {
        let mut limited = false;
        let mut bound = f64::INFINITY;
        for batch in &self.batches {
            for (&(f, s), &v) in batch.plan.shared.iter().zip(&batch.sums) {
                if matches!(f, Flow | Charge) || jac && (f != ChargeJac || !combined) {
                    // SAFETY: all color barriers have completed.
                    unsafe { dst.write(f, s, v, false) }
                }
            }
            limited |= batch.limited;
            bound = bound.min(batch.bound);
        }
        (limited, bound)
    }

    fn dispatch(
        &mut self,
        charge: &mut [f64],
        workers: usize,
        run: impl Fn(Job<'_>) -> Result<()> + Sync,
    ) -> Result<()> {
        // Stable color sort makes IDs within each barrier increasing.
        // Skip intervening batches in O(1) without building a job list.
        let mut order = &self.order[..];
        for size in self.color_sizes.iter() {
            let (ids, tail) = order.split_at(size.batches);
            order = tail;
            let mut batches = self.batches.iter_mut();
            let mut rest = &mut *charge;
            let (mut next, mut offset) = (0, 0);
            let mut jobs = ids.iter().map(|&id| {
                let skip = id - next;
                next = id + 1;
                let batch = batches.nth(skip).unwrap();
                let range = &batch.plan.charge;
                let (prefix, tail) = std::mem::take(&mut rest).split_at_mut(range.end - offset);
                let local = &mut prefix[range.start - offset..];
                rest = tail;
                offset = range.end;
                (id * self.batch_size, batch, local)
            });
            // FIRST flags and public sums require the same color barriers at 1T.
            if size.parallel(workers) {
                crate::linear::parallel_jobs(jobs, workers, &run)?;
            } else {
                jobs.try_for_each(&run)?;
            }
        }
        Ok(())
    }
}

type Job<'a> = (usize, &'a mut Batch, &'a mut [f64]);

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
    assert_eq!(colors.clear[Charge as usize], [0, 2]);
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
