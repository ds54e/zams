//! Color contiguous device batches by their actual output slots. A rail
//! touched by many batches would serialize all devices; give each batch a
//! private sum for such slots and merge in fixed batch order after the barrier.
use super::*;
use std::marker::PhantomData;
use zams_osdi::InstanceEvalOutput;

const BATCH: usize = 64;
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

#[derive(Debug, Default)]
struct BatchPlan {
    color: usize,
    ops: [Vec<(u32, u32)>; 4],
    device_offsets: Vec<[usize; 4]>,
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
#[derive(Clone, Debug)]
pub(super) struct Colors {
    batches: Vec<Batch>,
    order: Arc<[usize]>,
    color_sizes: Arc<[usize]>,
    clear: Arc<[Vec<usize>; 4]>,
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
            for &(k, s) in &dev.charge_slots {
                op(ChargeJac, k, s);
            }
        };
        let mut last = vec![usize::MAX; 2 * n + nr + nq];
        let mut count = vec![0usize; last.len()];
        for (id, group) in devices.chunks(BATCH).enumerate() {
            for dev in group {
                visits(dev, &mut |f, _, s| {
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
        let mut offset = 0;
        for (id, group) in devices.chunks(BATCH).enumerate() {
            let end = offset + group.iter().map(|d| d.rows.len()).sum::<usize>();
            let mut batch = BatchPlan {
                charge: offset..end,
                ..Default::default()
            };
            offset = end;
            let mut public = Vec::new();
            unavailable.resize(num_colors, false);
            unavailable.fill(false);
            for dev in group {
                batch
                    .device_offsets
                    .push(batch.ops.each_ref().map(Vec::len));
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
                    batch.ops[f as usize].push((u32::try_from(source).unwrap(), dst));
                });
            }
            batch
                .device_offsets
                .push(batch.ops.each_ref().map(Vec::len));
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
            for (f, ops) in batches[id].ops.iter_mut().enumerate() {
                for (_, dst) in ops {
                    if *dst & PRIVATE == 0
                        && !std::mem::replace(&mut seen[base[f] + *dst as usize], true)
                    {
                        *dst |= FIRST;
                    }
                }
            }
        }
        let clear = std::array::from_fn(|f| {
            (0..[n, n, nr, nq][f])
                .filter(|&k| !seen[base[f] + k])
                .collect()
        });
        let mut sizes = vec![0; num_colors];
        for batch in &batches {
            sizes[batch.color] += 1;
        }
        Some(Self {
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

    #[allow(clippy::too_many_arguments)]
    pub(super) fn run(
        &mut self,
        devices: &mut [Instance],
        arenas: &mut [OsdiArena],
        charge: &mut [f64],
        buffers: Buffers<'_>,
        workers: usize,
        jac: bool,
        fresh: bool,
        endpoint: bool,
        combined: Option<f64>,
        evaluate: impl for<'a> Fn(
                usize,
                &'a mut OsdiArena,
                &mut Instance,
                &mut [f64; 16],
            ) -> Result<Option<InstanceEvalOutput<'a>>>
            + Sync,
    ) -> Result<(bool, f64)> {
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
        self.dispatch(
            devices,
            arenas,
            charge,
            workers,
            |(id, batch, devs, arenas, local)| {
                batch.bound = f64::INFINITY;
                batch.limited = false;
                batch.sums.fill([0.; 3]);

                let mut scratch = [0.; 16];
                let mut offset = 0;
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
                for (j, (dev, arena)) in devs.iter_mut().zip(arenas.iter_mut()).enumerate() {
                    let Some(out) = evaluate(*id * BATCH + j, arena, dev, &mut scratch)? else {
                        offset += dev.slots.rows.len();
                        continue;
                    };
                    let _scatter = crate::profiling::Stage::Scatter.enter();
                    let terms = |f: Field| {
                        let field = f as usize;
                        &batch.plan.ops[field][batch.plan.device_offsets[j][field]
                            ..batch.plan.device_offsets[j + 1][field]]
                    };
                    batch.limited |= out.limited;
                    if let Some(h) = out.bound_step {
                        batch.bound = batch.bound.min(h);
                    }
                    if endpoint {
                        local[offset..offset + out.q.len()].copy_from_slice(out.q);
                    }
                    offset += out.q.len();
                    for &(k, s) in terms(Flow) {
                        let k = k as usize;
                        add(Flow, s, [out.f[k], out.lim_rhs_resist[k], out.f[k].abs()]);
                    }
                    for &(k, s) in terms(Charge) {
                        let k = k as usize;
                        add(Charge, s, [out.q[k], out.lim_rhs_react[k], 0.]);
                    }
                    if jac {
                        if let Some(c) = combined.filter(|_| !out.jq.is_empty()) {
                            for &(key, s) in terms(ResistJac) {
                                let k = (key & !REACTIVE) as usize;
                                let mut v = out.jr[k];
                                if key & REACTIVE != 0 {
                                    v += c * out.jq[k];
                                }
                                add(ResistJac, s, [v, 0., 0.]);
                            }
                        } else {
                            for &(key, s) in terms(ResistJac) {
                                add(ResistJac, s, [out.jr[(key & !REACTIVE) as usize], 0., 0.]);
                            }
                            if combined.is_some() {
                                continue;
                            }
                            for &(k, s) in terms(ChargeJac) {
                                add(ChargeJac, s, [out.jq[k as usize], 0., 0.]);
                            }
                        }
                    }
                }
                Ok(())
            },
        )?;
        let mut limited = false;
        let mut bound = f64::INFINITY;
        for batch in &self.batches {
            for (&(f, s), &v) in batch.plan.shared.iter().zip(&batch.sums) {
                if matches!(f, Flow | Charge) || jac && (f != ChargeJac || combined.is_none()) {
                    // SAFETY: all color barriers have completed.
                    unsafe { dst.write(f, s, v, false) }
                }
            }
            limited |= batch.limited;
            bound = bound.min(batch.bound);
        }
        Ok((limited, bound))
    }

    fn dispatch(
        &mut self,
        devices: &mut [Instance],
        arenas: &mut [OsdiArena],
        charge: &mut [f64],
        workers: usize,
        run: impl Fn(&mut Job<'_>) -> Result<()> + Sync,
    ) -> Result<()> {
        if workers == 1 {
            // FIRST flags and floating-point sums depend on color order.
            // Borrow one batch at a time, with no per-pass job lists.
            for &id in self.order.iter() {
                let batch = &mut self.batches[id];
                let range = id * BATCH..devices.len().min((id + 1) * BATCH);
                let local = &mut charge[batch.plan.charge.clone()];
                run(&mut (
                    id,
                    batch,
                    &mut devices[range.clone()],
                    &mut arenas[range],
                    local,
                ))?;
            }
            return Ok(());
        }
        // Stable color sort makes IDs within each barrier increasing.
        // Skip intervening batches in O(1) without building a job list.
        let mut order = &self.order[..];
        for &count in self.color_sizes.iter() {
            let (ids, tail) = order.split_at(count);
            order = tail;
            let mut batches = self.batches.iter_mut();
            let mut devs = devices.chunks_mut(BATCH);
            let mut native = arenas.chunks_mut(BATCH);
            let mut rest = &mut *charge;
            let (mut next, mut offset) = (0, 0);
            let jobs = ids.iter().map(|&id| {
                let skip = id - next;
                next = id + 1;
                let batch = batches.nth(skip).unwrap();
                let range = &batch.plan.charge;
                let (prefix, tail) = std::mem::take(&mut rest).split_at_mut(range.end - offset);
                let local = &mut prefix[range.start - offset..];
                rest = tail;
                offset = range.end;
                (
                    id,
                    batch,
                    devs.nth(skip).unwrap(),
                    native.nth(skip).unwrap(),
                    local,
                )
            });
            crate::linear::parallel_jobs(jobs, workers, |mut job| run(&mut job))?;
        }
        Ok(())
    }
}

type Job<'a> = (
    usize,
    &'a mut Batch,
    &'a mut [Instance],
    &'a mut [OsdiArena],
    &'a mut [f64],
);
