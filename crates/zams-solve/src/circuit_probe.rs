//! Stationary replay for large limiter banks. Residual probes and direct Newton
//! Jacobians have separate caches and never publish endpoint charges.
#![forbid(unsafe_code)]

use super::condense::{gather_slots, DirtySlots};
use super::*;
use crate::linear::{parallel_jobs, workers_for, CHUNK_CSC, CHUNK_ROWS};
use zams_osdi::{abi, MappedStamp, OsdiArena, OsdiStateSnapshot};

pub(super) fn replayable_limiters(arenas: &[OsdiArena]) -> bool {
    !arenas.is_empty()
        && arenas.iter().all(|a| {
            let report = a.purity_report();
            a.num_states() > 0
                && a.stateless_instance()
                && !a.stamp_may_depend_on_time()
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
const DEFAULT_RADIUS: f64 = 0.0;
const DEFAULT_THETA: f64 = 0.1;

fn probe_theta(value: Option<&str>) -> f64 {
    value
        .and_then(|v| v.parse().ok())
        .filter(|r| (0.0..=1.0).contains(r))
        .unwrap_or(DEFAULT_THETA)
}

fn probe_radius(value: Option<&str>) -> f64 {
    value
        .and_then(|v| v.parse().ok())
        .filter(|r| (0.0..=1e-4).contains(r))
        .unwrap_or(DEFAULT_RADIUS)
}

// Both lazy caches and the checkpoint key must use the same effective values.
pub(super) fn affine_probe_limits(fast_solve: bool) -> Option<(f64, f64)> {
    if !fast_solve {
        return None;
    }
    let radius = probe_radius(std::env::var("ZAMS_PROBE_RADIUS").ok().as_deref());
    (radius > 0.).then(|| {
        let theta = probe_theta(std::env::var("ZAMS_PROBE_THETA").ok().as_deref());
        (radius, theta)
    })
}

impl Circuit {
    pub(crate) fn affine_probe_limits(&self) -> Option<(f64, f64)> {
        self.core.affine_probe_limits
    }
}

#[derive(Debug)]
struct Job {
    // Keep the bias and limiter keys contiguous in callback order.
    inputs: Box<[u64]>,
    // Job-local offsets let the compact native lane list skip cache hits.
    offsets: Vec<[usize; 3]>,
    slopes: Vec<[f64; 2]>,
    anchors: Vec<[f64; 2]>,
    pin_count: usize,
    descriptors: usize,
    refreshed: u64,
    dirty: u64,
    limited: bool,
    bound: f64,
}

#[derive(Debug)]
pub(super) struct ProbeCache {
    devices: Vec<Device>,
    radius: f64,
    theta: f64,
    jacobian: Option<Jacobian>,
    jobs: Vec<Job>,
    rows: Vec<Row>,
    row_chunks: Vec<RowChunk>,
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
    displaced: bool,
    retry: Option<OsdiStateSnapshot>,
    key_len: usize,
    calls: u64,
    reuse: Reuse,
    limited: bool,
    bound: f64,
}

impl Device {
    fn new(arena: &OsdiArena) -> Self {
        Self {
            image: arena.snapshot_states(),
            voltage_rows: arena.scatter().local_to_external.clone().into_boxed_slice(),
            displaced: false,
            retry: None,
            key_len: arena.active_nodes() + 1 + arena.num_states(),
            calls: 0,
            reuse: Reuse::Invalid,
            limited: false,
            bound: f64::INFINITY,
        }
    }

    fn prepare(
        &mut self,
        arena: &mut OsdiArena,
        rows: &[usize],
        input: &mut [u64],
        point: ProbePoint<'_>,
        accept_displacement: impl FnOnce(&OsdiArena, &[u64]) -> bool,
    ) -> Result<bool> {
        let ProbePoint { x, t, gmin, .. } = point;
        let (bias, state) = input.split_at_mut(rows.len() + 1);
        let voltages = rows.iter().map(|&i| x[i].to_bits()).chain([gmin.to_bits()]);
        // Time independence covers stamps, not arbitrary state writes.
        let transition = point.same_stage && self.reuse == Reuse::Transition(t.to_bits());
        let stationary = self.reuse == Reuse::Stationary && (point.same_stage || point.persist);
        let affine = stationary && point.radius > 0.;
        let mut displaced = false;
        let candidate = (stationary || transition)
            && bias[rows.len()] == gmin.to_bits()
            && rows.iter().zip(&*bias).all(|(&i, &bits)| {
                if x[i].to_bits() == bits {
                    return true;
                }
                // A move onto either signed zero requires a native evaluation.
                let dv = x[i] - f64::from_bits(bits);
                displaced = true;
                affine && x[i] != 0. && dv != 0. && dv.abs() <= point.radius
            });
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
        let hit = candidate
            && matches_bits(state, history)
            && (!displaced || accept_displacement(arena, bias));
        if hit {
            if transition {
                arena.restore(&self.image).map_err(native_error)?;
            }
            self.displaced = displaced;
            return Ok(false);
        }
        self.displaced = false;
        self.calls += 1;
        self.reuse = Reuse::Invalid;
        for (dst, bits) in bias.iter_mut().zip(voltages) {
            *dst = bits;
        }
        for (dst, v) in state.iter_mut().zip(history) {
            *dst = v.to_bits();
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
    persist: bool,
    refold: bool,
    radius: f64,
    theta: f64,
}

impl ProbePoint<'_> {
    fn stamp(self) -> MappedStamp {
        if self.k.is_none() && self.radius == 0. {
            MappedStamp::Residual
        } else {
            MappedStamp::Newton
        }
    }

    fn within_slope(self, [f, q]: [f64; 2], df: f64, dq: f64) -> bool {
        let within = |anchor: f64, change: f64| {
            anchor.is_finite() && change.abs() <= self.theta * (1e-12 + 1e-4 * anchor.abs())
        };
        within(f, df)
            && match self.k {
                Some(k) => within(k * q, k * dq),
                // Residual-only callers don't supply k. Drop the absolute
                // allowance so this bound holds for every stage coefficient.
                None => q.is_finite() && dq.abs() <= self.theta * (1e-4 * q.abs()),
            }
    }
}

impl Job {
    fn run(
        &mut self,
        devices: &mut [Device],
        arenas: &mut [OsdiArena],
        layouts: &[osdi::BoundLayout],
        values: &mut [[f64; 4]],
        folded: &mut [[f64; 1]],
        point: ProbePoint<'_>,
    ) -> Result<()> {
        let mut misses = 0u64;
        let mut dirty = 0u64;
        let mut lanes = [const { None }; JOB];
        let mut count = 0;
        for (i, (d, arena)) in devices.iter_mut().zip(&mut *arenas).enumerate() {
            let [key, pin, first] = self.offsets[i];
            let rows = layouts[i].rows();
            let input = &mut self.inputs[key..key + d.key_len];
            let displaced = d.displaced;
            let pins = &mut values[pin..pin + rows.len()];
            let miss = d.prepare(arena, rows, input, point, |a, bias| {
                // Use the pin buffer as scratch. A rejected prediction is
                // overwritten by the callback before any row can read it.
                pins.fill([0.; 4]);
                for (&(r, c), &[jr, jq]) in a.scatter().jacobian.iter().zip(&self.slopes[first..]) {
                    if r == abi::GROUND || c == abi::GROUND {
                        continue;
                    }
                    let dv = point.x[rows[c as usize]] - f64::from_bits(bias[c as usize]);
                    if dv != 0. {
                        let dst = &mut pins[r as usize];
                        dst[0] += jr * dv;
                        dst[1] += jq * dv;
                    }
                }
                pins.iter()
                    .zip(&self.anchors[pin..])
                    .all(|(delta, &anchor)| point.within_slope(anchor, delta[0], delta[1]))
            })?;
            if miss {
                misses |= 1 << i;
                lanes[count] = Some((i, arena));
                count += 1;
            } else if displaced || d.displaced {
                // Always start from the exact anchor, including on a return
                // to the original bias. Preserve either sign of zero.
                dirty |= 1 << i;
                for (dst, anchor) in pins.iter_mut().zip(&self.anchors[pin..]) {
                    for j in 0..2 {
                        dst[j] = if d.displaced && dst[j] != 0. {
                            anchor[j] + dst[j]
                        } else {
                            anchor[j]
                        };
                    }
                }
            }
        }
        if count != 0 {
            let mut status = [(false, f64::INFINITY, false); JOB];
            OsdiArena::eval_mapped_batch_indexed(
                lanes.into_iter().take(count).flatten(),
                point.x,
                |i| &devices[i].voltage_rows,
                point.t,
                abi::ANALYSIS_TRAN | abi::ENABLE_LIM,
                point.gmin,
                point.stamp(),
                |i, out| {
                    let [_, pin, first] = self.offsets[i];
                    let mut corrected = false;
                    for (j, dst) in values[pin..pin + out.f.len()].iter_mut().enumerate() {
                        let lr = out.lim_rhs_resist[j];
                        let lq = out.lim_rhs_react[j];
                        corrected |= lr != 0. || lq != 0.;
                        *dst = [out.f[j], out.q[j], lr, lq];
                        if point.radius > 0. {
                            self.anchors[pin + j] = [out.f[j], out.q[j]];
                        }
                    }
                    for (j, &jr) in out.jr.iter().enumerate() {
                        self.slopes[first + j] = [jr, out.jq[j]];
                    }
                    status[i] = (
                        out.limited,
                        out.bound_step.unwrap_or(f64::INFINITY),
                        corrected,
                    );
                },
            )
            .map_err(native_error)?;
            for (i, (d, a)) in devices.iter_mut().zip(arenas).enumerate() {
                if misses & (1 << i) == 0 {
                    continue;
                }
                let (limited, bound, corrected) = status[i];
                d.limited = limited;
                d.bound = bound;
                if !limited && !corrected {
                    d.reuse = Reuse::Stationary;
                    // A callback that changed history may only be replayed
                    // from the exact input, even with affine reuse enabled.
                    a.snapshot_states_into(&mut d.image);
                    let start = self.offsets[i][0];
                    let state =
                        &self.inputs[start + layouts[i].rows().len() + 1..start + d.key_len];
                    if !matches_bits(state, d.image.state_values()) {
                        d.reuse = Reuse::Transition(point.t.to_bits());
                    }
                }
            }
        }
        if let Some(k) = point.k {
            for (i, layout) in layouts.iter().enumerate() {
                if !point.refold && misses & (1 << i) == 0 {
                    continue;
                }
                let first = self.offsets[i][2];
                // Fold before reducing tied terminals, including on a k-only change.
                for (j, (_, _, reactive)) in layout.entries().enumerate() {
                    let [jr, jq] = self.slopes[first + j];
                    folded[first + j][0] = if reactive { jr + k * jq } else { jr };
                }
            }
        }
        self.refreshed = misses;
        self.dirty = misses | dirty;
        self.limited = devices.iter().any(|d| d.limited);
        self.bound = devices
            .iter()
            .map(|d| d.bound)
            .fold(f64::INFINITY, f64::min);
        Ok(())
    }
}

fn matches_bits(bits: &[u64], values: &[f64]) -> bool {
    bits.iter().copied().eq(values.iter().map(|v| v.to_bits()))
}

#[derive(Debug, Default)]
struct RowChunk {
    corrected: bool,
    corrections: Vec<(usize, [f64; 2])>,
}

// Private rows have a rounding boundary at each batch. For other rows
// cache the running sum at batch boundaries in scatter color order.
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
    private: bool,
}

impl<const N: usize> Row<N> {
    fn prepare(
        mut terms: Vec<(usize, usize)>,
        private: bool,
        colors: &[usize],
        pins: &mut Vec<usize>,
    ) -> Self {
        // Terms arrive in device order. For short derivative rows, the
        // reverse incidence already skips every clean coordinate.
        let single = terms.len() >= JOB && terms[0].0 / BATCH == terms.last().unwrap().0 / BATCH;
        if !private && !single {
            terms.sort_by_key(|&(i, _)| colors[i / BATCH]);
        }
        let batches = if N == 4 || private || single {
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
            Box::default()
        };
        // Keep the pin stream compact and contiguous across rows.
        let start = pins.len();
        pins.extend(terms.into_iter().map(|(_, pin)| pin));
        Self {
            pins: start..pins.len(),
            batches,
            private,
        }
    }

    fn sum(&mut self, pins: &[usize], values: &[[f64; N]], dirty: &[u64]) -> [f64; N] {
        let pins = &pins[self.pins.clone()];
        let reduce = |mut sum: [f64; N], terms: &[usize]| {
            for &pin in terms {
                for (a, v) in sum.iter_mut().zip(values[pin]) {
                    *a += v;
                }
            }
            sum
        };
        if self.batches.is_empty() {
            return reduce([0.; N], pins);
        }
        if let [only] = &mut *self.batches {
            if dirty[only.batch] & only.contributors != 0 {
                only.sum = reduce([0.; N], pins);
            }
            return only.sum;
        }
        let mut sum = [0.; N];
        let mut start = 0;
        let mut refresh_suffix = false;
        for group in &mut self.batches {
            let changed = dirty[group.batch] & group.contributors != 0;
            if self.private {
                if changed {
                    group.sum = reduce([0.; N], &pins[start..group.end]);
                }
                for (a, v) in sum.iter_mut().zip(group.sum) {
                    *a += v;
                }
            } else {
                // No intermediate rounding boundary on a shared color row.
                refresh_suffix |= changed;
                if refresh_suffix {
                    group.sum = reduce(sum, &pins[start..group.end]);
                }
                sum = group.sum;
            }
            start = group.end;
        }
        sum
    }
}

// The direct CSC path has one accumulator per coordinate. Keep the
// descriptor streams separate from the four per-pin residual fields.
#[derive(Debug)]
struct Jacobian {
    last_t: Option<u64>,
    last_k: Option<f64>,
    valid_jr: bool,
    dirty_batches: Vec<u64>,
    slots: Vec<Vec<DeviceSlot>>,
    // Batch -> (device mask, chunk-local slot index plus chunk base).
    targets: Vec<Vec<(u64, usize)>>,
    dirty_slots: DirtySlots,
    passive_caps: Vec<Vec<(usize, usize, f64)>>,
    indices: Vec<usize>,
    values: Vec<[f64; 1]>,
    checkpoint: (usize, OsdiStateSnapshot),
}

#[derive(Debug)]
struct DeviceSlot {
    offset: usize,
    csr: usize,
    capacitance: Option<f64>,
    row: Row<1>,
}

impl ProbeCache {
    pub(super) fn new(core: &Core, arenas: &osdi::Arenas, affine: bool) -> Self {
        Self::build(core, arenas, None, affine)
    }

    fn build(
        core: &Core,
        arenas: &osdi::Arenas,
        matrix: Option<(&Matrix, &RcStamp)>,
        affine: bool,
    ) -> Self {
        let (radius, theta) = core
            .affine_probe_limits
            .filter(|_| affine)
            .unwrap_or((DEFAULT_RADIUS, DEFAULT_THETA));
        Self::with_limits(core, arenas, matrix, radius, theta)
    }

    fn with_limits(
        core: &Core,
        arenas: &osdi::Arenas,
        matrix: Option<(&Matrix, &RcStamp)>,
        radius: f64,
        theta: f64,
    ) -> Self {
        let devices: Vec<_> = arenas.devices.iter().map(Device::new).collect();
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
        let jacobian = matrix.map(|(a, rc)| {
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
            let mut targets = vec![Vec::new(); batches.len()];
            // Only device coordinates require an ordered overlay after the
            // parallel PEX stamp. Bind their G and C once, in CSC order.
            let mut slots: Vec<Vec<DeviceSlot>> = (0..a.nnz().div_ceil(CHUNK_CSC))
                .map(|_| Vec::new())
                .collect();
            let mut csr = vec![0; csc.len()];
            for (i, &dst) in csc.iter().enumerate() {
                csr[dst] = i;
            }
            let mut passive_caps = vec![Vec::new(); slots.len()];
            for (slot, c) in rc.capacitance() {
                let dst = csc[slot];
                if terms[dst].is_empty() {
                    passive_caps[dst / CHUNK_CSC].push((dst % CHUNK_CSC, slot, c));
                }
            }
            for (dst, terms) in terms.into_iter().enumerate() {
                if terms.is_empty() {
                    continue;
                }
                let chunk = dst / CHUNK_CSC;
                // Bit positions address the packed slot list within each
                // CSC chunk. Multiple batches can dirty the same bit.
                let index = chunk * CHUNK_CSC + slots[chunk].len();
                let mut owners = 0;
                for group in terms.chunk_by(|a, b| a.0 / BATCH == b.0 / BATCH) {
                    let mask = group
                        .iter()
                        .fold(0, |mask, &(i, _)| mask | (1 << (i % BATCH)));
                    targets[group[0].0 / BATCH].push((mask, index));
                    owners += 1;
                }
                let private = owners > 4;
                let csr = csr[dst];
                slots[chunk].push(DeviceSlot {
                    offset: dst % CHUNK_CSC,
                    csr,
                    capacitance: rc.slots.binary_search(&csr).ok().map(|i| rc.gc[i].1),
                    row: Row::prepare(terms, private, &colors, &mut indices),
                });
            }
            Jacobian {
                last_t: None,
                last_k: None,
                valid_jr: false,
                dirty_batches: vec![0; batches.len()],
                slots,
                targets,
                dirty_slots: DirtySlots::new(a.nnz()),
                passive_caps,
                indices,
                values: vec![[0.]; count],
                checkpoint: (0, arenas.devices[0].snapshot_states()),
            }
        });
        Self {
            jacobian,
            radius,
            theta,
            jobs: devices
                .chunks(JOB)
                .zip(core.layouts.chunks(JOB))
                .map(|(group, layouts)| {
                    let (mut size, mut pins, mut entries) = (0, 0, 0);
                    let offsets = group
                        .iter()
                        .zip(layouts)
                        .map(|(d, l)| {
                            let offset = [size, pins, entries];
                            size += d.key_len;
                            pins += l.rows().len();
                            entries += l.entries().len();
                            offset
                        })
                        .collect();
                    let descriptors = if matrix.is_some() { entries } else { 0 };
                    Job {
                        inputs: vec![0; size].into_boxed_slice(),
                        offsets,
                        slopes: vec![[0.; 2]; if radius > 0. { entries } else { descriptors }],
                        anchors: vec![[0.; 2]; if radius > 0. { pins } else { 0 }],
                        pin_count: pins,
                        descriptors,
                        refreshed: 0,
                        dirty: 0,
                        limited: false,
                        bound: f64::INFINITY,
                    }
                })
                .collect(),
            devices,
            rows,
            row_chunks: core
                .init
                .chunks(CHUNK_ROWS)
                .map(|_| RowChunk::default())
                .collect(),
            row_pins,
            dirty_batches: vec![u64::MAX; batches.len()],
            sums_valid: false,
            values: vec![[0.; 4]; pins],
            elapsed: Default::default(),
            passes: 0,
        }
    }

    pub(super) fn had_displaced_hits(&self) -> bool {
        self.sums_valid && self.radius > 0. && self.devices.iter().any(|d| d.displaced)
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
                persist: true,
                refold: false,
                theta: self.theta,
                radius: self.radius,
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
        let callback_workers = workers_for(workers, self.devices.len(), BATCH);
        // A failed callback may leave some pin buffers refreshed. In
        // that case the next successful pass must rebuild every sum.
        let reuse = std::mem::take(&mut self.sums_valid);
        if !reuse {
            for device in &mut self.devices {
                device.reuse = Reuse::Invalid;
            }
        }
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
            callback_workers,
            |(((devices, arenas), layouts), (job, values, jac))| {
                job.run(devices, arenas, layouts, values, jac, point)
            },
        )?;
        n.bound_step = f64::INFINITY;
        n.limited = false;
        let mut calls = 0;
        const { assert!(BATCH == u64::BITS as usize && BATCH.is_multiple_of(JOB)) };
        for (index, (dirty, batch)) in self
            .dirty_batches
            .iter_mut()
            .zip(self.jobs.chunks(BATCH / JOB))
            .enumerate()
        {
            let mut rhs = 0u64;
            let mut misses = 0u64;
            for (i, job) in batch.iter().enumerate() {
                rhs |= job.dirty << (i * JOB);
                misses |= job.refreshed << (i * JOB);
                calls += u64::from(job.refreshed.count_ones());
                n.limited |= job.limited;
                n.bound_step = n.bound_step.min(job.bound);
            }
            *dirty = if reuse { rhs } else { u64::MAX };
            if let Some(j) = &mut self.jacobian {
                j.dirty_batches[index] = if point.refold { u64::MAX } else { misses };
            }
        }
        n.tral_stats.active_evals += calls;
        n.tral_stats.total_device_evals += calls;
        let lanes = workers_for(workers.min(8), self.rows.len(), CHUNK_ROWS);
        let chunks = self
            .rows
            .chunks_mut(CHUNK_ROWS)
            .zip(n.f.chunks_mut(CHUNK_ROWS))
            .zip(n.q.chunks_mut(CHUNK_ROWS))
            .zip(&mut self.row_chunks)
            .enumerate();
        parallel_jobs(chunks, lanes, |(chunk, (((rows, f), q), status))| {
            status.corrected = false;
            status.corrections.clear();
            for (i, ((row, f), q)) in rows.iter_mut().zip(f).zip(q).enumerate() {
                let [current, charge, lr, lq] =
                    row.sum(&self.row_pins, &self.values, &self.dirty_batches);
                *f = current;
                *q = charge;
                if lr != 0. || lq != 0. {
                    status.corrected = true;
                    if point.k.is_some() {
                        // Match 0 - (F - LR) and 0 - (Q - LQ), then restore
                        // the raw outputs after assembly.
                        status
                            .corrections
                            .push((chunk * CHUNK_ROWS + i, [current, charge]));
                        *f -= lr;
                        *q -= lq;
                    }
                }
            }
            Ok(())
        })?;
        self.sums_valid = true;
        self.elapsed += start.elapsed();
        self.passes += 1;
        Ok(self.row_chunks.iter().any(|chunk| chunk.corrected))
    }
}

impl Workspace {
    // Another Jacobian writer or a change of frozen G invalidates the CSC
    // overlay, even if the next stage has the same integration coefficient.
    pub(super) fn invalidate_probe_jr(&mut self) {
        if let Some(cache) = &mut self.jacobian_cache {
            cache.jacobian.as_mut().unwrap().valid_jr = false;
        }
    }

    pub(super) fn invalidate_displaced_probes(&mut self) {
        for cache in [&mut self.probe_cache, &mut self.jacobian_cache]
            .into_iter()
            .flatten()
            .filter(|cache| cache.had_displaced_hits())
        {
            for d in &mut cache.devices {
                if d.displaced {
                    d.reuse = Reuse::Invalid;
                }
            }
        }
    }

    pub(super) fn invalidate_residual_probe_only(&mut self) {
        if let Some(cache) = &mut self.probe_cache {
            cache.sums_valid = false;
        }
    }

    pub(super) fn invalidate_probes(&mut self) {
        self.invalidate_residual_probe_only();
        if let Some(cache) = &mut self.jacobian_cache {
            cache.sums_valid = false;
        }
    }

    pub(super) fn stamp_cached_jacobian(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        t: f64,
        x: &[f64],
        k: f64,
        history: &[f64],
    ) -> Result<bool> {
        let cache = self.jacobian_cache.get_or_insert_with(|| {
            Box::new(ProbeCache::build(
                core,
                arenas,
                Some((&self.matrix, &self.rc)),
                self.fast_solve,
            ))
        });
        let native = self.native.as_mut().unwrap();
        let j = cache.jacobian.as_mut().unwrap();
        // A pool may be shared with another workspace. Restoring one current
        // state image advances its generation without moving any limiter.
        arenas.devices[0].snapshot_states_into(&mut j.checkpoint.1);
        arenas.restore(std::slice::from_ref(&j.checkpoint))?;
        native.generation = None;
        // The separate inline bypass has no record of these limiter writes.
        native.reset_bypass();
        // On failure a partially refreshed cache cannot certify any device.
        let refold = j.last_k.take().map(f64::to_bits) != Some(k.to_bits());
        let same_stage = j.last_t == Some(t.to_bits()) && !refold;
        let point = ProbePoint {
            x,
            t,
            gmin: core.gmin,
            k: Some(k),
            same_stage,
            persist: self.persist_probes,
            refold,
            theta: cache.theta,
            radius: if self.mode.limit { cache.radius } else { 0. },
        };
        self.jacobian_corrected = cache.gather(core, arenas, native, self.workers, point)?;
        let j = cache.jacobian.as_mut().unwrap();
        let plan = self.delta_plan.get_or_insert_with(|| {
            osdi::LinearDeltaPlan::new(native, &self.linear_terms, &self.rc)
        });
        let full = !std::mem::take(&mut j.valid_jr);
        let rebuild = refold || full;
        let workers = self.workers.min(8);
        native.set_workers(workers);
        let result = if full {
            native.jr.fill(0.);
            native.delta_system::<true>(
                &mut self.rhs,
                plan,
                &self.frozen_linear,
                &core.q,
                x,
                (k, history),
            )
        } else {
            // The residual-only specialization runs the same CHUNK_ROWS jobs
            // without scheduling any CSC work or changing the folded matrix.
            native.delta_system::<false>(
                &mut self.rhs,
                plan,
                &self.frozen_linear,
                &core.q,
                x,
                (k, history),
            )
        };
        native.set_workers(self.workers);
        for &(i, [f, q]) in cache.row_chunks.iter().flat_map(|chunk| &chunk.corrections) {
            native.f[i] = f;
            native.q[i] = q;
        }
        result?;
        // Native can retain a split JQ from an earlier unlimited stamp.
        // Replace each device coordinate in full, folding each descriptor
        // before the sum, then adding G and k*C separately in that order.
        if rebuild || j.dirty_batches.iter().any(|&mask| mask != 0) {
            let lanes = workers_for(workers, native.jr.len(), CHUNK_CSC);
            let dirty = if rebuild {
                None
            } else {
                j.dirty_slots.clear();
                for (&bits, targets) in j.dirty_batches.iter().zip(&j.targets) {
                    if bits != 0 {
                        for &(mask, index) in targets {
                            if bits & mask != 0 {
                                j.dirty_slots.mark(index);
                            }
                        }
                    }
                }
                Some(&j.dirty_slots)
            };
            let lanes = dirty.map_or(lanes, |set| set.cap_lanes(lanes, CHUNK_CSC));
            let chunks = j
                .slots
                .iter_mut()
                .zip(native.jr.chunks_mut(CHUNK_CSC))
                .enumerate();
            parallel_jobs(chunks, lanes, |(chunk, (slots, output))| {
                if refold && !full {
                    // Frozen G is still valid. Recreate each passive G+kC
                    // from zero, never by subtracting a rounded old k*C.
                    for &(offset, csr, c) in &j.passive_caps[chunk] {
                        output[offset] = (0. + self.frozen_linear[csr].1) + k * c;
                    }
                }
                gather_slots(dirty, chunk * CHUNK_CSC, slots.len(), |i| {
                    let slot = &mut slots[i];
                    let mut v = slot.row.sum(&j.indices, &j.values, &j.dirty_batches)[0];
                    v += self.frozen_linear[slot.csr].1;
                    if let Some(c) = slot.capacitance {
                        v += k * c;
                    }
                    output[slot.offset] = v;
                    Ok(())
                })
            })?;
        }
        j.valid_jr = true;
        j.last_t = Some(t.to_bits());
        j.last_k = Some(k);
        Ok(native.limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Keep the default probe fixtures independent of the host's bypass setting.
    fn probe_builder() -> Result<CircuitBuilder> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(false);
        Ok(b)
    }

    fn pure_limiter_bank() -> Result<Circuit> {
        let mut b = probe_builder()?;
        let pin = b.node("out");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.build()
    }

    impl Circuit {
        // Exercise independent policies without mutating the process environment.
        pub(crate) fn test_probe_bank(limits: Option<(f64, f64)>) -> Result<Self> {
            let mut bank = pure_limiter_bank()?;
            bank.workspace.lock().unwrap().fast_solve = true;
            Arc::make_mut(&mut bank.core).affine_probe_limits = limits;
            Ok(bank)
        }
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
            let mut cache = ProbeCache::new(&c.core, &arenas, false);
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
        let mut b = probe_builder()?;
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
        for workers in [1, 4, 20] {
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
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn contracting_limiter_chord_checks_the_remaining_correction() -> Result<()> {
        let mut b = probe_builder()?;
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
        let mut b = probe_builder()?;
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
        let mut b = probe_builder()?;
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
    fn stationary_probe_crosses_stages_and_invalidates_on_retry() -> Result<()> {
        let mut b = probe_builder()?;
        let rail = b.node("rail");
        let gate = b.node("gate");
        for i in 0..1281 {
            let pin = if i == 2 || i == 13 { gate } else { rail };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        // Cross the row and CSC grains, including shared G/C coordinates.
        for i in 0..8193 {
            let pin = b.private_node();
            b.resistor(pin, rail, 137. + i as f64);
            b.capacitor(pin, rail, 1.3e-4);
        }
        let bank = b.build()?;
        let run = |workers, enabled| -> Result<_> {
            let mut c = bank.worker_clone()?;
            c.condense = enabled;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            x[2..].fill(1. / 1024.);
            let mut trace = Vec::new();
            for (step, expected) in [1281, 0, 0, 2, 2, 0, 1281, 0, 1281].into_iter().enumerate() {
                match step {
                    3 => x[gate.0] = -0.,
                    6 => Arc::make_mut(&mut c.core).gmin = -0.,
                    8 => c.restore_rejected_trial(&c.native_snapshot())?,
                    _ => {}
                }
                let mut w = c.workspace.lock().unwrap();
                w.fast_solve = false;
                w.direct_csc = true;
                w.mode = EvalMode {
                    limit: true,
                    ..EvalMode::SAMPLE
                };
                let pool = w.native.as_ref().unwrap().pool.clone();
                let mut arenas = pool.lock().unwrap();
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                let k = if step < 2 { 2. } else { 3.25 };
                w.stamp_newton(
                    &c,
                    step as f64,
                    &x,
                    Equation::Transient(k, &x),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                let n = w.native.as_ref().unwrap();
                assert_eq!(
                    n.tral_stats.active_evals - before,
                    if enabled { expected } else { 1281 },
                    "step {step}"
                );
                trace.extend(n.jr.iter().chain(&w.rhs).map(|v| v.to_bits()));
                trace.push(arenas.devices[2].snapshot_states().state_values()[0].to_bits());
            }
            Ok(trace)
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 20] {
            assert_eq!(reference, run(workers, true)?);
        }
        Ok(())
    }

    #[test]
    fn inline_bypass_owns_the_tangent_when_condensation_is_enabled() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(true);
        let pin = b.node("pin");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let bank = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = bank.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let mut bits = Vec::new();
            for (t, bias) in [(1., 1. / 1024.), (2., 1. / 2048.), (3., 1. / 1024.)] {
                let (x, report) = c
                    .factored_stage(t, &[0.], 1., &[1280. * bias], &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert_eq!(x[pin.0].to_bits(), bias.to_bits());
                let sample = c.sample_endpoint(t, &x, report, true)?;
                // Only TRAL partitions columns. Inline bypass leaves the
                // pure limiter bank's Jacobian with ProbeCache.
                let w = c.workspace.lock().unwrap();
                assert!(w.native.as_ref().unwrap().changed_columns().is_none());
                assert!(w.jacobian_cache.is_some());
                bits.extend(
                    x.iter()
                        .chain(&sample.flow)
                        .chain(&sample.charge)
                        .map(|v| v.to_bits()),
                );
            }
            Ok(bits)
        };
        let reference = run(1)?;
        for workers in [4, 20] {
            assert_eq!(reference, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn fast_probe_checkpoint_replays_accepted_limiter_bits() -> Result<()> {
        use crate::{Config, Simulator};

        let mut b = probe_builder()?;
        let idle = b.node("idle");
        let active = b.node("active");
        for i in 0..1281 {
            let pin = if i % 64 == 0 { active } else { idle };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let h = 2_f64.powi(-36);
        b.current(
            GROUND,
            active,
            Source::Pwl(vec![(0., 0.), (8. * h, 21. * 4e-6)]),
        );
        let bank = b.build()?;
        bank.workspace.lock().unwrap().fast_solve = true;
        let start = |osdi_workers| {
            Simulator::new(
                bank.worker_clone()?,
                Config {
                    backend: Backend::Sparse,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            for step in 4..=7 {
                sim.advance(step as f64 * h)?;
                bits.extend(sim.x.iter().map(|x| x.to_bits()));
                for i in [0, 1, 1280] {
                    bits.push(sim.accepted_osdi_states(i).unwrap()[0].to_bits());
                }
            }
            Ok((sim.trajectory_hash, bits))
        };
        // Disk images bind the worker count. Compare each same-budget
        // replay to its live solve, then compare the traces across budgets.
        let mut reference = None;
        for workers in [1, 4, 20] {
            let mut live = start(workers)?;
            live.advance(3. * h)?;
            assert!(live
                .circuit
                .workspace
                .lock()
                .unwrap()
                .jacobian_cache
                .is_some());
            let mut disk = Vec::new();
            live.save_analog(&mut disk)?;
            let saved = live.snapshot()?;
            let bits = trace(&mut live)?;
            live.restore(&saved)?;
            assert_eq!(trace(&mut live)?, bits);
            let mut replay = start(workers)?;
            replay.restart_analog(&disk[..])?;
            assert_eq!(trace(&mut replay)?, bits);
            assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
        }
        Ok(())
    }

    #[test]
    fn affine_probe_uses_fixed_anchor_and_exact_sample_bits() -> Result<()> {
        let bank = pure_limiter_bank()?;
        let run = |workers| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            w.fast_solve = true;
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            // Stay inside the current tolerance at a zero anchor. The
            // radius boundary and the next representable value straddle it.
            let r = 2_f64.powi(-44);
            w.jacobian_cache = Some(Box::new(ProbeCache::with_limits(
                &c.core,
                &arenas,
                Some((&w.matrix, &w.rc)),
                r,
                DEFAULT_THETA,
            )));
            let mut trace = Vec::new();
            for (i, (v, calls)) in [
                (0., 1280),
                (r, 0),
                (0.5 * r, 0),
                (0., 0),
                (r.next_up(), 1280),
                (r, 1280), // A transition cannot supply a displaced hit.
                (-0., 1280),
            ]
            .into_iter()
            .enumerate()
            {
                w.mode = EvalMode {
                    limit: true,
                    ..EvalMode::SAMPLE
                };
                w.direct_csc = true;
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                w.stamp_newton(
                    &c,
                    i as f64,
                    &[v],
                    Equation::Transient(1., &[]),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                assert_eq!(
                    w.jacobian_cache.as_ref().unwrap().had_displaced_hits(),
                    matches!(i, 1 | 2)
                );
                let n = w.native.as_ref().unwrap();
                assert_eq!(n.tral_stats.active_evals - before, calls, "step {i}");
                let batch: f64 = (0..64).fold(0., |sum, _| sum + v);
                let expected: f64 = (0..20).fold(0., |sum, _| sum + batch);
                assert_eq!(n.f[0].to_bits(), expected.to_bits());
                trace.push(w.rhs[0].to_bits());
            }
            // A SAMPLE at sub-radius displacement must execute the native
            // law and publish the true limiter state for checkpoint replay.
            let n = w.native.as_mut().unwrap();
            assert_eq!(
                arenas.devices[0].snapshot_states().state_values()[0].to_bits(),
                (-0_f64).to_bits()
            );
            let v = 0.5 * r;
            n.eval_locked(8., &[v], EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
            assert_eq!(
                arenas.devices[0].snapshot_states().state_values()[0].to_bits(),
                v.to_bits()
            );
            Ok(trace)
        };
        let reference = run(1)?;
        for workers in [4, 20] {
            assert_eq!(reference, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn probe_radius_accepts_only_finite_in_range_overrides() {
        assert_eq!(probe_radius(None), 0.);
        assert_eq!(probe_theta(None), 0.1);
        for invalid in ["NaN", "inf", "-1e-6", "1.00001", "invalid"] {
            assert_eq!(probe_theta(Some(invalid)), DEFAULT_THETA);
        }
        for theta in [0., 0.125, 1.] {
            assert_eq!(probe_theta(Some(&theta.to_string())), theta);
        }
        for invalid in ["NaN", "inf", "-1e-6", "1.1e-4", "invalid"] {
            assert_eq!(probe_radius(Some(invalid)), DEFAULT_RADIUS);
        }
        for radius in [0., 1e-9, 5e-6, 1e-4] {
            assert_eq!(probe_radius(Some(&radius.to_string())), radius);
        }
    }

    #[test]
    fn zero_radius_residual_skips_derivatives_and_charge_guard_scales_with_k() {
        let mut point = ProbePoint {
            x: &[],
            t: 0.,
            gmin: 0.,
            k: None,
            same_stage: true,
            persist: true,
            refold: false,
            radius: DEFAULT_RADIUS,
            theta: DEFAULT_THETA,
        };
        assert!(matches!(point.stamp(), MappedStamp::Residual));
        point.k = Some(1.);
        assert!(matches!(point.stamp(), MappedStamp::Newton));
        point.radius = 1e-5;
        assert!(point.within_slope([0., 0.], 0., 1e-14));
        point.k = Some(100.);
        assert!(!point.within_slope([0., 0.], 0., 1e-14));
        assert!(point.within_slope([0., 1e-8], 0., 1e-14));
        point.k = None;
        assert!(matches!(point.stamp(), MappedStamp::Newton));
        assert!(!point.within_slope([0., 0.], 0., 1e-14));
        point.theta = 0.;
        assert!(!point.within_slope([1., 1.], 1e-20, 0.));
    }

    #[test]
    fn slope_guard_rejects_high_gm_and_hits_quiescent_pins_at_zero_ulp() -> Result<()> {
        let mut b = probe_builder()?;
        let quiet = b.node("quiet");
        let switching = b.node("switching");
        for pin in [quiet, switching] {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let bank = b.build()?;
        let run = |workers, radius| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let h = 2_f64.powi(-18);
            let mut x = [512. * h, 1023. * h + 2_f64.powi(-28)];
            n.eval_locked(0., &x, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
            let mut cache = ProbeCache::with_limits(&c.core, &arenas, None, radius, DEFAULT_THETA);
            assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 1., &x)?);
            // Same step, slopes one and eight. Only the switching pin
            // crosses the kink, where its old tangent would be wrong.
            for v in &mut x {
                *v -= 2_f64.powi(-27);
            }
            assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 2., &x)?);
            assert_eq!(cache.had_displaced_hits(), radius > 0.);
            assert_eq!(cache.devices[0].calls, if radius > 0. { 1 } else { 2 });
            assert_eq!(cache.devices[1].calls, 2);
            Ok(n.f
                .iter()
                .chain(&n.q)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        let exact = run(1, 0.)?;
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, 10e-6)?, exact);
        }
        Ok(())
    }

    #[test]
    fn invalidate_residual_probe_only_leaves_the_folded_jacobian_reusable() -> Result<()> {
        let c = pure_limiter_bank()?;
        let mut w = c.workspace.lock().unwrap();
        let pool = w.native.as_ref().unwrap().pool.clone();
        let mut arenas = pool.lock().unwrap();
        w.mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let x = [0.];
        let eq = Equation::Transient(1., &x);
        w.direct_csc = true;
        w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        w.native.as_mut().unwrap().save_chord_history(&mut arenas)?;
        let before = w.native.as_ref().unwrap().tral_stats.active_evals;
        assert!(!w.stamp_direct::<false>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert!(!w.stamp_direct::<false>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert_eq!(
            w.native.as_ref().unwrap().tral_stats.active_evals - before,
            1280
        );
        w.restore_chord(&mut arenas, None)?;
        assert!(!w.probe_cache.as_ref().unwrap().sums_valid);
        let jac = w.jacobian_cache.as_ref().unwrap();
        assert!(jac.sums_valid && jac.jacobian.as_ref().unwrap().valid_jr);
        assert!(!w.stamp_direct::<true>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert_eq!(
            w.native.as_ref().unwrap().tral_stats.active_evals - before,
            1280
        );
        assert!(!w.stamp_direct::<false>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert_eq!(
            w.native.as_ref().unwrap().tral_stats.active_evals - before,
            2560
        );
        Ok(())
    }

    #[test]
    fn short_and_multicolor_rows_skip_clean_pins_without_regrouping() {
        let mut pins = Vec::new();
        let mut row = Row::prepare(vec![(0, 0), (1, 1), (BATCH, 2)], false, &[1, 0], &mut pins);
        let mut short = Row::prepare(vec![(1, 1)], false, &[0], &mut pins);
        // Color order gives (1e16 - 1e16) + 1. Reducing the two pins
        // in batch zero separately would lose the final unit.
        let mut values = [[-1e16; 4], [1.; 4], [1e16; 4]];
        assert_eq!(row.sum(&pins, &values, &[3, 1]), [1.; 4]);
        assert_eq!(short.sum(&pins, &values, &[2]), [1.; 4]);
        values[2].fill(f64::NAN);
        values[1].fill(2.);
        assert_eq!(row.sum(&pins, &values, &[2, 0]), [2.; 4]);
        assert_eq!(short.sum(&pins, &values, &[1]), [1.; 4]);
        // Changing the first color invalidates its entire suffix.
        values[2].fill(1e16 + 2.);
        assert_eq!(row.sum(&pins, &values, &[0, 1]), [4.; 4]);
    }

    #[test]
    fn affine_limiter_bank_tracks_moving_history_and_dirty_slots_at_zero_ulp() -> Result<()> {
        let mut b = probe_builder()?;
        let slow = b.node("slow");
        // Put the two device rows in different RHS and CSC chunks.
        for i in 0..4096 {
            let pin = b.private_node();
            b.resistor(pin, slow, 37. + i as f64);
            b.capacitor(pin, slow, 1.7e-5);
        }
        let fast = b.node("fast");
        for i in 0..1280 {
            let pin = if i % 4 == 0 { fast } else { slow };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.resistor(slow, fast, 137.);
        b.capacitor(slow, fast, 1.3e-4);
        let bank = b.build()?;
        let run = |workers, affine| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            x[1..fast.0].fill(1. / 1024.);
            let mut trace = Vec::new();
            let h = 2_f64.powi(-18);
            let v = 512. * h;
            let dv = 2_f64.powi(-27);
            for (step, (bias, drive, k)) in [
                (v, 512., 1.),
                (v + dv, 1025., 1.),
                (v + 2. * dv, 512., 1.),
                (v + dv, 1025., 3.25),
                (v + dv, 1025., 3.25),
                (v + dv, 1025., 3.25),
                (v + 2. * dv, 1025., 3.25),
            ]
            .into_iter()
            .enumerate()
            {
                let t = step as f64;
                if step == 6 {
                    // A split, unlimited Jacobian replaces the folded CSC.
                    // The next same-k stamp must restore it even on all hits.
                    c.capacitance(t - 1., &x)?;
                }
                let mut w = c.workspace.lock().unwrap();
                w.fast_solve = affine;
                w.mode = EvalMode {
                    limit: true,
                    ..EvalMode::SAMPLE
                };
                let pool = w.native.as_ref().unwrap().pool.clone();
                let mut arenas = pool.lock().unwrap();
                if !affine {
                    w.invalidate_probe_jr();
                }
                x[slow.0] = bias;
                x[fast.0] = drive * h;
                if step == 0 {
                    w.native.as_mut().unwrap().eval_locked(
                        t,
                        &x,
                        EvalMode::SAMPLE,
                        c.core.gmin,
                        false,
                        &mut arenas,
                    )?;
                    if affine {
                        w.jacobian_cache = Some(Box::new(ProbeCache::with_limits(
                            &c.core,
                            &arenas,
                            Some((&w.matrix, &w.rc)),
                            10e-6,
                            DEFAULT_THETA,
                        )));
                    }
                }
                w.direct_csc = true;
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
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
                let n = w.native.as_ref().unwrap();
                let cache = w.jacobian_cache.as_ref().unwrap();
                if affine {
                    let calls = n.tral_stats.active_evals - before;
                    // The first displacement hits, but the next SAMPLE
                    // changes history by less than the radius and must miss.
                    assert_eq!(calls, [1280, 320, 1280, 1280, 1280, 0, 0][step]);
                    assert_eq!(cache.had_displaced_hits(), matches!(step, 1 | 6));
                    assert_eq!(cache.devices[1].calls, [1, 1, 2, 3, 4, 4, 4][step]);
                    let j = cache.jacobian.as_ref().unwrap();
                    let mask = match step {
                        1 => 0x1111_1111_1111_1111,
                        5 | 6 => 0,
                        _ => u64::MAX,
                    };
                    assert!(j.dirty_batches.iter().all(|&bits| bits == mask));
                    let rhs = match step {
                        5 => 0,
                        6 => 0xeeee_eeee_eeee_eeee,
                        _ => u64::MAX,
                    };
                    assert!(cache.dirty_batches.iter().all(|&bits| bits == rhs));
                }
                trace.extend(n.jr.iter().chain(&w.rhs).map(|v| v.to_bits()));
                let n = w.native.as_mut().unwrap();
                n.eval_locked(t, &x, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
                let state = arenas.devices[1].snapshot_states();
                assert_eq!(state.state_values()[0].to_bits(), bias.to_bits());
                trace.push(state.state_values()[0].to_bits());
            }
            Ok(trace)
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn displaced_jacobian_checks_voltage_defect_and_skips_entry_shortcut() -> Result<()> {
        let mut bank = Circuit::test_probe_bank(Some((1e-5, DEFAULT_THETA)))?;
        // Across the kink the missed current is below this KCL floor,
        // while its voltage correction exceeds the Newton tolerance.
        Arc::make_mut(&mut bank.core).tolerances[1] = 0.02;
        let h = 2_f64.powi(-18);
        for workers in [1, 20] {
            for (anchor, guess, target, root) in [
                (
                    1023. - 1. / 256.,
                    1023. + 1. / 256.,
                    1023. + 1. / 256.,
                    1023.375 + 1. / 2048.,
                ),
                // Linear region. A 30 µV update would otherwise finish on
                // the first tangent through the wider entry chord radius.
                (512., 512. + 1. / 512., 520., 520.),
            ] {
                let c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                c.workspace.lock().unwrap().full_newton = true;
                c.charges_at(0., &[anchor * h])?;
                c.stage(
                    1.,
                    &[anchor * h],
                    1.,
                    &[1280. * anchor * h],
                    &Backend::Sparse,
                )?;
                let (x, report) = c
                    .factored_stage(
                        2.,
                        &[guess * h],
                        1.,
                        &[1280. * target * h],
                        &Backend::Sparse,
                        &mut None,
                    )
                    .map_err(|e| e.cause)?;
                assert_eq!(x[0].to_bits(), (root * h).to_bits());
                assert!(report.iterations > 1);
                assert_eq!(c.newton_timing().chord_solves, 0);
                let w = c.workspace.lock().unwrap();
                let cache = w.jacobian_cache.as_ref().unwrap();
                // Only the displaced first iterate skipped its callbacks.
                assert_eq!(cache.devices[0].calls, cache.passes - 1);
            }
        }
        Ok(())
    }

    #[test]
    fn small_chord_checks_displaced_residual_and_retained_jacobian() -> Result<()> {
        let mut b = probe_builder()?;
        let pin = b.node("out");
        let drive = b.node("drive");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        // The drive forces a full first update and a contracting follow-up.
        // At the kink, the KCL floor masks a voltage defect on the other row.
        b.resistor(drive, GROUND, 1. / 128.);
        b.set_newton_tolerances(1e-4, 0.02, 1e-8)?;
        let mut bank = b.build()?;
        bank.workspace.lock().unwrap().fast_solve = true;
        Arc::make_mut(&mut bank.core).affine_probe_limits = Some((1e-5, DEFAULT_THETA));
        let h = 2_f64.powi(-18);
        let anchor = (1023. - 1. / 256.) * h;
        for workers in [1, 20] {
            for residual in [true, false] {
                let c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                let x = [anchor, 0.];
                c.charges_at(0., &x)?;
                c.stage(1., &x, 1., &[1280. * anchor, 0.], &Backend::Sparse)?;
                let (guess, target) = if residual {
                    // A displaced slope-one residual predicts zero correction.
                    let mut w = c.workspace.lock().unwrap();
                    let n = w.native.as_mut().unwrap();
                    let pool = n.pool.clone();
                    let mut arenas = pool.lock().unwrap();
                    let mut cache = ProbeCache::new(&c.core, &arenas, true);
                    assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 1., &x)?);
                    w.probe_cache = Some(Box::new(cache));
                    (anchor, 1023. + 1. / 256.)
                } else {
                    // Only the Jacobian hits off-anchor. The exact residual
                    // gives a small 1/16 h update but leaves a 7/16 h defect.
                    (anchor - h / 256., 1023.4375)
                };
                let (y, _) = c.stage(
                    2.,
                    &[guess, 0.],
                    1.,
                    &[1280. * target * h, 0.5],
                    &Backend::Sparse,
                )?;
                let root = (1023. + (target - 1020.) / 8.) * h;
                assert_eq!(y[pin.0].to_bits(), root.to_bits());
                assert_eq!(c.workspace.lock().unwrap().chords.solves, 1);
            }
        }
        Ok(())
    }

    #[test]
    fn declined_affine_endpoint_refreshes_only_displaced_limiters() -> Result<()> {
        let mut b = probe_builder()?;
        let moving = b.node("moving");
        let idle = b.node("idle");
        for i in 0..1280 {
            let pin = if i % 4 == 0 { moving } else { idle };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let bank = b.build()?;
        let run = |workers| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            {
                let mut w = c.workspace.lock().unwrap();
                w.fast_solve = true;
                w.full_newton = true;
                let pool = w.native.as_ref().unwrap().pool.clone();
                let arenas = pool.lock().unwrap();
                w.jacobian_cache = Some(Box::new(ProbeCache::with_limits(
                    &c.core,
                    &arenas,
                    Some((&w.matrix, &w.rc)),
                    10e-6,
                    DEFAULT_THETA,
                )));
            }
            let h = 2_f64.powi(-18);
            let anchor = (1023. - 1. / 256.) * h;
            c.charges_at(0., &[anchor, 0.])?;
            c.stage(
                1.,
                &[anchor, 0.],
                1.,
                &[320. * anchor, 0.],
                &Backend::Sparse,
            )?;
            // A tiny step across the kink passes the slope-one guard.
            // The unlimited endpoint rejects it, so only the moving
            // devices must restamp at slope eight.
            let trial = (1023. + 1. / 256.) * h;
            let (y, _) = c.stage(2., &[trial, 0.], 1., &[320. * trial, 0.], &Backend::Sparse)?;
            assert_eq!(
                y[moving.0].to_bits(),
                ((1023.375 + 1. / 2048.) * h).to_bits()
            );
            let w = c.workspace.lock().unwrap();
            let cache = w.jacobian_cache.as_ref().unwrap();
            // Anchor, prediction, fresh tangent, and root verification.
            assert_eq!(cache.passes, 4);
            for (i, d) in cache.devices.iter().enumerate() {
                let expected = if i % 4 == 0 {
                    (3, Reuse::Transition(2_f64.to_bits()))
                } else {
                    (1, Reuse::Stationary)
                };
                assert_eq!((d.calls, d.reuse), expected);
            }
            let n = w.native.as_ref().unwrap();
            Ok(y.iter()
                .chain(&n.jr)
                .chain(&w.rhs)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        let reference = run(1)?;
        for workers in [4, 20] {
            assert_eq!(run(workers)?, reference);
        }
        Ok(())
    }

    #[test]
    fn jacobian_replay_matches_fresh_scatter_and_limiter_bits_at_zero_ulp() -> Result<()> {
        let mut b = probe_builder()?;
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
                    6 | 8 if w.persist_probes => 0,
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
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn cached_probes_match_fresh_scatter_and_replay_limiter_history() -> Result<()> {
        let mut builder = probe_builder()?;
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
        for workers in [1, 4, 20] {
            assert_eq!(reference, run(workers, true)?);
        }
        Ok(())
    }
}
