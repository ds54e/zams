//! Color contiguous device batches by their actual output slots. A rail
//! touched by many batches would serialize all devices; give each batch a
//! private sum for such slots and merge in fixed batch order after the barrier.
use super::*;
use std::collections::HashSet;
use std::marker::PhantomData;

// Each private entry is (descriptor, augmented row-major slot). Preserve
// repeated destinations and the descriptor traversal order of the scalar
// stamp. Oversized descriptors stay on the general iterator.
#[derive(Debug, Default, PartialEq, Eq)]
pub(super) struct PrivateScatter {
    ranges: [std::ops::Range<usize>; EVAL_DEVICES],
    entries: Vec<[u16; 2]>,
}

impl PrivateScatter {
    pub(super) fn bind(&mut self, lane: usize, layout: &Layout, rows: &[usize]) {
        if layout.entries.len() > u16::MAX as usize || rows.len() > DENSE_MAX {
            return;
        }
        let start = self.entries.len();
        self.entries
            .extend(layout.active_entries.iter().map(|&entry| {
                let (i, j, _) = layout.entries[entry];
                let slot = (rows.len() + 1) * rows[i as usize] + rows[j as usize];
                [entry as u16, slot as u16]
            }));
        self.ranges[lane] = start..self.entries.len();
    }

    #[inline]
    pub(super) fn lane(&self, lane: usize) -> &[[u16; 2]] {
        &self.entries[self.ranges[lane].clone()]
    }
}

// Partition destinations, never contributions to the same destination.
// Each list replays the scalar additions directly onto the caller's seed.
#[derive(Debug, PartialEq, Eq)]
pub(super) struct ReducedScatter {
    pub(super) rhs: Vec<Part<RhsOp>>,
    pub(super) jac: Vec<Part<JacOp>>,
    groups: Vec<SlotGroups>,
    five: Option<FiveScatter>,
}

// A 16-lane callback holds 256 Schur coefficients and 64 RHS values.
// Address each element with two bytes. No per-packet window or padding
// is needed when the whole tile bank and destination fit in one write.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct TileWrite {
    tile: u8,
    index: u8,
    dst: u16,
}

#[derive(Debug, PartialEq, Eq)]
enum FiveScatter {
    Compact {
        tiles: usize,
        rows: Vec<Stripe>,
        slots: Vec<Stripe>,
        rhs_work: usize,
        jac_work: usize,
    },
    Windowed(tape::Scatter),
}

#[derive(Debug, PartialEq, Eq)]
struct Stripe {
    len: usize,
    writes: Vec<TileWrite>,
}

// A stable counting partition. Give each destination to exactly one
// worker and append writes in device order, including tied terminal pairs.
// Compact tiles isolate busy rails so their sum can stay in a register.
fn partition<W>(
    len: usize,
    ops: Vec<W>,
    grain: usize,
    isolate_rails: bool,
    target: impl Fn(&W) -> usize,
    rebase: impl Fn(&mut W, usize),
) -> Vec<(usize, Vec<W>)> {
    let mut counts = vec![0usize; len];
    for op in &ops {
        counts[target(op)] += 1;
    }
    let mut groups = Vec::new();
    let mut start = 0;
    let mut work = 0;
    for (i, count) in counts.iter_mut().enumerate() {
        if isolate_rails && i > start && *count >= grain {
            groups.push((start, Vec::with_capacity(work)));
            work = 0;
            start = i;
        }
        work += *count;
        *count = groups.len();
        if work >= grain || (i + 1 == len && work > 0) {
            groups.push((start, Vec::with_capacity(work)));
            start = i + 1;
            work = 0;
        }
    }
    for mut op in ops {
        let (base, group) = &mut groups[counts[target(&op)]];
        rebase(&mut op, *base);
        group.push(op);
    }
    // Turn the starting offsets into lengths for split_at_mut.
    let mut end = len;
    for (base, _) in groups.iter_mut().rev() {
        let start = *base;
        *base = end - start;
        end = start;
    }
    groups
}

impl Stripe {
    fn compile(len: usize, writes: Vec<TileWrite>) -> Vec<Self> {
        // At most two stripes per full grain fit the inline job queue.
        let grain = writes.len().div_ceil(32).max(512);
        partition(
            len,
            writes,
            grain,
            true,
            |op| op.dst as usize,
            |op, base| op.dst -= base as u16,
        )
        .into_iter()
        .map(|(len, writes)| Self { len, writes })
        .collect()
    }

    fn split<'a, T>(
        stripes: &'a [Self],
        mut dst: &'a mut [T],
    ) -> impl ExactSizeIterator<Item = (&'a Self, &'a mut [T])> {
        stripes.iter().map(move |stripe| {
            let (part, rest) = std::mem::take(&mut dst).split_at_mut(stripe.len);
            dst = rest;
            (stripe, part)
        })
    }

    #[inline]
    fn apply<T: Copy>(&self, dst: &mut [T], add: impl Fn(&mut T, TileWrite)) {
        if let [rail] = dst {
            let mut sum = *rail;
            for &op in &self.writes {
                add(&mut sum, op);
            }
            *rail = sum;
        } else {
            for &op in &self.writes {
                add(&mut dst[op.dst as usize], op);
            }
        }
    }
}

impl FiveScatter {
    fn compile(plan: &ReducedDevicePlan, nnz: usize, slots: &[u32]) -> Self {
        const _: () = assert!(REDUCED_CHUNK == 16);
        let tiles = plan.five.len().div_ceil(REDUCED_CHUNK);
        if tiles > 256 || plan.n_red > 65_536 || nnz > 65_536 {
            return Self::Windowed(tape::Scatter::compile(plan, nnz, slots));
        }
        let mut rows = Vec::with_capacity(plan.five.len() * 4);
        let mut jac = Vec::with_capacity(slots.len());
        let mut targets = slots.iter();
        for (d, pins) in plan.five.iter().enumerate() {
            let tile = (d / REDUCED_CHUNK) as u8;
            let lane = d % REDUCED_CHUNK;
            for (i, &r) in pins.rows[..pins.len as usize].iter().enumerate() {
                rows.push(TileWrite {
                    tile,
                    index: (4 * lane + i) as u8,
                    dst: r.try_into().unwrap(),
                });
                for j in 0..pins.len as usize {
                    let slot = *targets.next().unwrap();
                    jac.push(TileWrite {
                        tile,
                        index: (16 * lane + 4 * i + j) as u8,
                        dst: slot.try_into().unwrap(),
                    });
                }
            }
        }
        assert!(targets.next().is_none());
        Self::Compact {
            tiles,
            rhs_work: rows.len(),
            jac_work: rows.len() + jac.len(),
            rows: Stripe::compile(plan.n_red, rows),
            slots: Stripe::compile(nnz, jac),
        }
    }

    fn run(
        &self,
        tiles: &[FiveTile],
        rhs: &mut [f64],
        entries: &mut [(usize, f64)],
        workers: usize,
        dispatch: Option<&mut shadow::Dispatch>,
    ) -> Result<()> {
        let (rows, slots, workers) = match self {
            Self::Windowed(tape) => return tape.run(tiles, rhs, entries, workers, dispatch),
            Self::Compact {
                tiles: count,
                rows,
                slots,
                rhs_work,
                jac_work,
            } => {
                assert_eq!(*count, tiles.len());
                // Amortize pool dispatch and stealing over complete stripes.
                if entries.is_empty() {
                    (rows, &[][..], workers_for(workers, *rhs_work, 1024))
                } else {
                    (rows, &slots[..], workers_for(workers, *jac_work, 4096))
                }
            }
        };
        // One small table of borrowed tiles hoists the stride calculation
        // and bounds check out of both inner loops. No tile data is copied.
        let mut table = [&tiles[0]; 256];
        for (dst, tile) in table.iter_mut().zip(tiles) {
            *dst = tile;
        }
        enum Job<'a> {
            Rhs(&'a Stripe, &'a mut [f64]),
            Matrix(&'a Stripe, &'a mut [(usize, f64)]),
        }
        let rows = Stripe::split(rows, rhs).map(|(ops, dst)| Job::Rhs(ops, dst));
        let jac = Stripe::split(slots, entries).map(|(ops, dst)| Job::Matrix(ops, dst));
        let run = |job| {
            match job {
                Job::Rhs(stripe, dst) => stripe.apply(dst, |sum, op| {
                    let tile = table[op.tile as usize];
                    *sum += tile.rhs.as_flattened()[op.index as usize & 63];
                }),
                Job::Matrix(stripe, dst) => stripe.apply(dst, |(_, sum), op| {
                    let tile = table[op.tile as usize];
                    let v = tile.jac.as_flattened()[op.index as usize];
                    // Matrix::add skips both signs of zero, including on -0.
                    let next = *sum + v;
                    *sum = f64::from_bits(if v.to_bits() << 1 == 0 {
                        sum.to_bits()
                    } else {
                        next.to_bits()
                    });
                }),
            }
            Ok(())
        };
        let jobs = rows.chain(jac);
        if let Some(dispatch) = dispatch {
            dispatch.scatter(jobs, workers, run)
        } else {
            sticky_jobs(jobs, workers, run)
        }
    }
}

// Replay captured Schur tiles without loading a model or timing plan
// construction. The windowed implementation is the v0.41.0 reference.
impl NewtonTiming {
    #[doc(hidden)]
    pub fn osdi_scatter_replay(
        n_red: usize,
        nnz: usize,
        rows: &[Vec<u32>],
        slots: &[u32],
        values: &[([f64; 4], [f64; 16])],
        reference: bool,
    ) -> impl Fn(&mut [f64], &mut [(usize, f64)], usize) -> Result<()> {
        assert!(!rows.is_empty());
        assert_eq!(rows.len(), values.len());
        let mut tiles = Vec::new();
        tiles.resize_with(rows.len().div_ceil(REDUCED_CHUNK), FiveTile::default);
        let five = rows
            .iter()
            .enumerate()
            .map(|(d, pins)| {
                let tile = &mut tiles[d / REDUCED_CHUNK];
                let lane = d % REDUCED_CHUNK;
                (tile.rhs[lane], tile.jac[lane]) = values[d];
                assert!((1..=4).contains(&pins.len()));
                let mut rows = [0; 4];
                rows[..pins.len()].copy_from_slice(pins);
                FivePins {
                    rows,
                    len: pins.len() as u8,
                }
            })
            .collect();
        let plan = ReducedDevicePlan {
            five,
            n_red,
            devices: Vec::new(),
            eligible_for_reduced_newton: true,
            boundaries: Vec::new(),
            gathers: Vec::new(),
            pattern: None,
            jac_slots: Default::default(),
        };
        let scatter = if reference {
            FiveScatter::Windowed(tape::Scatter::compile(&plan, nnz, slots))
        } else {
            FiveScatter::compile(&plan, nnz, slots)
        };
        move |rhs, entries, workers| scatter.run(&tiles, rhs, entries, workers, None)
    }
}

#[derive(Debug, PartialEq, Eq, Default)]
struct SlotGroups {
    // Exclusive ends into the ordered write stream and the chunk masks.
    ends: Vec<(usize, usize, usize)>,
    masks: Vec<(usize, u16)>,
}

#[derive(Clone, Copy)]
enum Frozen<'a> {
    None,
    All,
    Mixed(&'a [ReducedSummary]),
}

impl<'a> Frozen<'a> {
    fn new(summaries: &'a [ReducedSummary], devices: usize) -> Self {
        if summaries.len() != devices.div_ceil(REDUCED_CHUNK)
            || summaries.iter().all(|s| s.frozen_mask == 0)
        {
            return Self::None;
        }
        // Ignore padding in the last callback. A fully frozen wave can
        // restore matching seeds without visiting any contributor masks.
        if summaries.iter().enumerate().all(|(i, s)| {
            let lanes = (devices - i * REDUCED_CHUNK).min(REDUCED_CHUNK);
            s.frozen_mask.trailing_ones() as usize >= lanes
        }) {
            Self::All
        } else {
            Self::Mixed(summaries)
        }
    }
}

#[derive(Clone, Copy, Default)]
struct SlotCache {
    seed_bits: u64,
    result_bits: u64,
}

#[derive(Default)]
struct PartCache {
    slots: Vec<SlotCache>,
    #[cfg(test)]
    dirty: Vec<u64>,
}

// The plan can be shared by alternating Newton scratch banks. Keep results
// with the factors that produced them, never in the shared scatter plan.
#[derive(Default)]
pub(super) struct ScatterCache {
    parts: Vec<PartCache>,
    k_bits: Option<u64>,
    pub(super) five: Vec<FiveTile>,
    #[cfg(test)]
    pub(super) dirty: Vec<u64>,
}

// Keep the values consumed by the next wave together, separate from the
// private factors. The worker that assembled a callback owns the whole tile.
#[derive(Default)]
#[repr(align(64))]
pub(super) struct FiveTile {
    pub(super) rhs: [[f64; 4]; REDUCED_CHUNK],
    pub(super) jac: [[f64; 16]; REDUCED_CHUNK],
}

impl FiveTile {
    #[cfg(test)]
    pub(super) fn collect(&mut self, outputs: &[ReducedOutput], pins: &[FivePins], refresh: u16) {
        for (j, (out, pins)) in outputs.iter().zip(pins).enumerate() {
            let update = refresh & (1 << j) != 0;
            match pins.len {
                1 => self.copy_rows::<1, 7>(j, out, update),
                2 => self.copy_rows::<2, 8>(j, out, update),
                3 => self.copy_rows::<3, 9>(j, out, update),
                _ => self.copy_rows::<4, 10>(j, out, update),
            }
        }
    }

    #[cfg(test)]
    #[inline]
    fn copy_rows<const NB: usize, const W: usize>(
        &mut self,
        j: usize,
        out: &ReducedOutput,
        update: bool,
    ) {
        let rows: &[[f64; W]; NB] = out.local[5 * W..].as_chunks::<W>().0.try_into().unwrap();
        for (i, row) in rows.iter().enumerate() {
            self.rhs[j][i] = row[W - 1];
        }
        // A residual or an unchanged tangent rewrites only the last
        // column. A frozen matrix belongs to this same scratch bank.
        if update {
            for (i, row) in rows.iter().enumerate() {
                self.jac[j][4 * i..4 * i + NB].copy_from_slice(&row[5..5 + NB]);
            }
        }
    }

    pub(super) fn add_matrix(&self, pins: &[FivePins], jac: &mut Matrix) {
        for (p, values) in pins.iter().zip(&self.jac) {
            let rows = &p.rows[..p.len as usize];
            for (&r, row) in rows.iter().zip(values.as_chunks::<4>().0) {
                for (&c, &v) in rows.iter().zip(row) {
                    jac.add(r as usize, c as usize, v);
                }
            }
        }
    }

    pub(super) fn add_rhs(&self, pins: &[FivePins], rhs: &mut [f64]) {
        for (p, values) in pins.iter().zip(&self.rhs) {
            for (&row, &v) in p.rows[..p.len as usize].iter().zip(values) {
                rhs[row as usize] += v;
            }
        }
    }
}

impl ScatterCache {
    pub(super) fn invalidate(&mut self) {
        self.k_bits = None;
    }

    fn prepare(&mut self, groups: &[SlotGroups], k_bits: u64, #[cfg(test)] words: usize) -> bool {
        let previous = self.k_bits.take();
        if previous.is_none() || self.parts.len() != groups.len() {
            self.parts.resize_with(groups.len(), PartCache::default);
            for (part, group) in self.parts.iter_mut().zip(groups) {
                part.slots.resize(group.ends.len(), SlotCache::default());
                #[cfg(test)]
                part.dirty.resize(words, 0);
            }
            #[cfg(test)]
            self.dirty.resize(words, 0);
            return false;
        }
        previous == Some(k_bits)
    }
}

impl SlotGroups {
    fn new(ops: &Writes<JacOp>) -> Self {
        let mut groups = Self::default();
        let mut push = |slot: usize, device: usize| {
            let chunk = device / REDUCED_CHUNK;
            let lane = 1 << (device % REDUCED_CHUNK);
            let next = groups.ends.last().map_or(1, |&(_, end, _)| end + 1);
            if groups.ends.last().is_none_or(|g| g.0 != slot) {
                groups.masks.push((chunk, lane));
                groups.ends.push((slot, next, groups.masks.len()));
            } else {
                let last = groups.masks.last_mut().unwrap();
                if last.0 == chunk {
                    last.1 |= lane;
                } else {
                    groups.masks.push((chunk, lane));
                }
                *groups.ends.last_mut().unwrap() = (slot, next, groups.masks.len());
            }
        };
        match ops {
            Writes::Compact(ops) => {
                for op in ops {
                    push(op.slot as usize, (op.device & !COMBINED) as usize);
                }
            }
            Writes::Wide(ops) => {
                for op in ops {
                    push(op.target, op.device);
                }
            }
        }
        groups
    }

    #[cfg(test)]
    fn apply_rows(
        &self,
        rhs: &mut [f64],
        cache: &mut PartCache,
        clean: Option<&[ReducedSummary]>,
        value: impl Fn(usize) -> f64,
    ) {
        let (mut start, mut mask) = (0, 0);
        for (&(row, end, stop), saved) in self.ends.iter().zip(&mut cache.slots) {
            let seed_bits = rhs[row].to_bits();
            if saved.seed_bits == seed_bits
                && clean.is_some_and(|s| {
                    self.masks[mask..stop]
                        .iter()
                        .all(|&(i, bits)| s[i].rhs_mask & bits == bits)
                })
            {
                rhs[row] = f64::from_bits(saved.result_bits);
            } else {
                // Unlike Matrix::add, the scalar RHS adds both signs of zero.
                let mut sum = rhs[row];
                for i in start..end {
                    sum += value(i);
                }
                rhs[row] = sum;
                *saved = SlotCache {
                    seed_bits,
                    result_bits: sum.to_bits(),
                };
            }
            start = end;
            mask = stop;
        }
    }

    fn apply(
        &self,
        entries: &mut [(usize, f64)],
        cache: &mut PartCache,
        frozen: Frozen<'_>,
        value: impl Fn(usize) -> f64,
    ) {
        #[cfg(test)]
        cache.dirty.fill(0);
        let (mut start, mut mask) = (0, 0);
        for (&(slot, end, stop), saved) in self.ends.iter().zip(&mut cache.slots) {
            let (_col, dst) = &mut entries[slot];
            let seed_bits = dst.to_bits();
            if saved.seed_bits == seed_bits
                && match frozen {
                    Frozen::None => false,
                    Frozen::All => true,
                    Frozen::Mixed(summaries) => self.masks[mask..stop]
                        .iter()
                        .all(|&(i, bits)| summaries[i].frozen_mask & bits == bits),
                }
            {
                *dst = f64::from_bits(saved.result_bits);
            } else {
                let mut sum = *dst;
                for i in start..end {
                    let v = value(i);
                    // Matrix::add skips both signs of zero.
                    if v != 0. {
                        sum += v;
                    }
                }
                *dst = sum;
                #[cfg(test)]
                if matches!(frozen, Frozen::None) || saved.result_bits != sum.to_bits() {
                    cache.dirty[*_col / 64] |= 1 << (*_col % 64);
                }
                *saved = SlotCache {
                    seed_bits,
                    result_bits: sum.to_bits(),
                };
            }
            start = end;
            mask = stop;
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct RhsOp {
    device: u32,
    index: u16,
    row: u16,
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct JacOp {
    device: u32,
    index: u16,
    slot: u16,
}

// The high device bit selects Class A combined slopes. Class B values
// come from the eliminated local matrix.
const COMBINED: u32 = 1 << 31;

#[derive(Debug, PartialEq, Eq)]
struct WideOp {
    device: usize,
    index: usize,
    target: usize,
    combined: bool,
}

#[derive(Debug, PartialEq, Eq)]
enum Writes<T> {
    Compact(Vec<T>),
    Wide(Vec<WideOp>),
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct Part<T> {
    len: usize,
    writes: Writes<T>,
}

impl<T> Part<T> {
    fn build(len: usize, ops: Vec<WideOp>, pack: impl Fn(&WideOp) -> Option<T>) -> Vec<Self> {
        if ops.is_empty() {
            return Vec::new();
        }
        // Keep small maps fine-grained. Larger streams amortize dispatch
        // over at least 256 writes except for the final range.
        let grain = if ops.len() >= 1024 {
            ops.len().div_ceil(32).max(256)
        } else {
            ops.len().div_ceil(64)
        };
        partition(
            len,
            ops,
            grain,
            false,
            |op| op.target,
            |op, base| op.target -= base,
        )
        .into_iter()
        .map(|(len, group)| {
            let writes = match group.iter().map(&pack).collect::<Option<Vec<_>>>() {
                Some(ops) => Writes::Compact(ops),
                None => Writes::Wide(group),
            };
            Self { len, writes }
        })
        .collect()
    }

    fn split<'a, U>(
        parts: &'a [Self],
        mut dst: &'a mut [U],
    ) -> impl ExactSizeIterator<Item = (&'a Writes<T>, &'a mut [U])> {
        parts.iter().map(move |part| {
            let (slice, rest) = std::mem::take(&mut dst).split_at_mut(part.len);
            dst = rest;
            (&part.writes, slice)
        })
    }
}

impl ReducedScatter {
    pub(super) fn new(plan: &ReducedDevicePlan, nnz: usize, slots: &[u32]) -> Self {
        if !plan.five.is_empty() {
            return Self {
                rhs: Vec::new(),
                jac: Vec::new(),
                groups: Vec::new(),
                five: Some(FiveScatter::compile(plan, nnz, slots)),
            };
        }
        let mut rhs = Vec::new();
        let mut jac = Vec::with_capacity(slots.len());
        let mut targets = slots.iter();
        for (device, ownership) in plan.devices.iter().enumerate() {
            let mut residual = |row: u32, index| {
                rhs.push(WideOp {
                    device,
                    index,
                    target: row as usize,
                    combined: false,
                });
            };
            let mut derivative = |index, combined| {
                jac.push(WideOp {
                    device,
                    index,
                    target: *targets.next().unwrap() as usize,
                    combined,
                });
            };
            match ownership {
                OsdiBoundaryOwnership::ClassA { red_rows, stamps } => {
                    for (index, &row) in red_rows.iter().enumerate() {
                        residual(row, index);
                    }
                    for stamp in stamps {
                        derivative(stamp.entry, true);
                    }
                }
                OsdiBoundaryOwnership::ClassB {
                    block_id,
                    local_rows,
                } => {
                    let boundary = &plan.boundaries[*block_id];
                    let n = local_rows.len();
                    let ni = n - boundary.len();
                    for (i, &row) in boundary.iter().enumerate() {
                        let start = (ni + i) * (n + 1);
                        residual(row, start + n);
                        for j in ni..n {
                            derivative(start + j, false);
                        }
                    }
                }
                OsdiBoundaryOwnership::ClassC => unreachable!(),
            }
        }
        assert!(targets.next().is_none());
        // Stable grouping preserves the scalar addition order at each slot.
        jac.sort_by_key(|op| op.target);
        let jac = Part::build(nnz, jac, |op| {
            let device = u32::try_from(op.device).ok()?;
            if device >= COMBINED {
                return None;
            }
            Some(JacOp {
                device: device | if op.combined { COMBINED } else { 0 },
                index: op.index.try_into().ok()?,
                slot: op.target.try_into().ok()?,
            })
        });
        Self {
            five: None,
            rhs: Part::build(plan.n_red, rhs, |op| {
                Some(RhsOp {
                    device: op.device.try_into().ok()?,
                    index: op.index.try_into().ok()?,
                    row: op.target.try_into().ok()?,
                })
            }),
            groups: jac
                .iter()
                .map(|part| SlotGroups::new(&part.writes))
                .collect(),
            jac,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn run(
        &self,
        outputs: &[ReducedOutput],
        slopes: &[DeviceSlopes],
        rhs: &mut [f64],
        entries: &mut [(usize, f64)],
        workers: usize,
        summaries: &[ReducedSummary],
        k_bits: u64,
        cache: &mut ScatterCache,
        dispatch: Option<&mut shadow::Dispatch>,
    ) -> Result<()> {
        if let Some(five) = &self.five {
            return five.run(&cache.five, rhs, entries, workers, dispatch);
        }
        enum Job<'a> {
            Rows(&'a Writes<RhsOp>, &'a mut [f64]),
            Slots(
                &'a Writes<JacOp>,
                &'a mut [(usize, f64)],
                &'a SlotGroups,
                &'a mut PartCache,
            ),
        }
        #[cfg(test)]
        let rhs_len = rhs.len();
        let rows = Part::split(&self.rhs, rhs).map(|(ops, part)| Job::Rows(ops, part));
        let jac = if entries.is_empty() {
            &[][..]
        } else {
            &self.jac[..]
        };
        // Each worker tests the masks of its own destinations. No serial
        // expansion of changed devices into per-slot bitsets is required.
        let frozen = if !jac.is_empty()
            && cache.prepare(
                &self.groups,
                k_bits,
                #[cfg(test)]
                rhs_len.div_ceil(64),
            ) {
            Frozen::new(summaries, outputs.len())
        } else {
            Frozen::None
        };
        let slots = Part::split(jac, entries)
            .zip(&self.groups)
            .zip(&mut cache.parts)
            .map(|(((ops, part), group), cache)| Job::Slots(ops, part, group, cache));
        let run = |job| {
            match job {
                Job::Rows(Writes::Compact(ops), part) => {
                    for op in ops {
                        part[op.row as usize] +=
                            outputs[op.device as usize].local[op.index as usize];
                    }
                }
                Job::Rows(Writes::Wide(ops), part) => {
                    for op in ops {
                        part[op.target] += outputs[op.device].local[op.index];
                    }
                }
                Job::Slots(ops, part, group, cache) => {
                    let value = |device: usize, index: usize, combined| {
                        if combined {
                            slopes[device].combined[index]
                        } else {
                            outputs[device].local[index]
                        }
                    };
                    match ops {
                        Writes::Compact(ops) => group.apply(part, cache, frozen, |i| {
                            let op = &ops[i];
                            value(
                                (op.device & !COMBINED) as usize,
                                op.index as usize,
                                op.device & COMBINED != 0,
                            )
                        }),
                        Writes::Wide(ops) => group.apply(part, cache, frozen, |i| {
                            let op = &ops[i];
                            value(op.device, op.index, op.combined)
                        }),
                    }
                }
            }
            Ok(())
        };
        let jobs = rows.chain(slots);
        if let Some(dispatch) = dispatch {
            dispatch.scatter(jobs, workers, run)?;
        } else {
            sticky_jobs(jobs, workers, run)?;
        }
        if !jac.is_empty() {
            cache.k_bits = Some(k_bits);
            #[cfg(test)]
            cache.dirty.fill(0);
            #[cfg(test)]
            for part in &cache.parts {
                for (dst, &src) in cache.dirty.iter_mut().zip(&part.dirty) {
                    *dst |= src;
                }
            }
        }
        Ok(())
    }
}

// The uncolored path has no private sums. Bind each descriptor once,
// including the reactive subset, and stream directly into the caller's
// accumulators. Duplicate destinations stay in descriptor order.
#[derive(Debug, Default)]
pub(super) struct Flat {
    offsets: Vec<(usize, usize)>,
    rows: Vec<(usize, Node)>,
    jac: Vec<(usize, usize, Option<usize>)>,
}

impl Flat {
    pub(super) fn bind(devices: &[Arc<InstanceSlots>]) -> Self {
        let mut flat = Self::default();
        flat.offsets.push((0, 0));
        for d in devices {
            flat.rows
                .extend(d.rows.iter().copied().zip(d.charge_rows.iter().copied()));
            let mut charge = d.charge_slots.iter().copied().peekable();
            for &(src, slot) in &d.static_slots {
                let cap = charge.next_if(|&(k, _)| k == src).map(|(_, q)| q);
                flat.jac.push((src, slot, cap));
            }
            debug_assert!(charge.next().is_none());
            flat.offsets.push((flat.rows.len(), flat.jac.len()));
        }
        flat
    }

    pub(super) fn add(
        &self,
        i: usize,
        out: &zams_osdi::InstanceEvalOutput<'_>,
        local: &mut [f64],
        dst: &mut Buffers<'_>,
        request: &DeviceEvaluation<'_>,
        direct: bool,
    ) {
        let (r, j) = self.offsets[i];
        let (end, stop) = self.offsets[i + 1];
        if !direct {
            local.copy_from_slice(out.q);
        }
        for (k, &(row, q)) in self.rows[r..end].iter().enumerate() {
            dst.flow[row] += out.f[k];
            if !direct {
                dst.scale[row] += out.f[k].abs();
            }
            inject(dst.charge, q, out.q[k]);
            if request.mode.limit {
                dst.corrections
                    .add(&mut dst.lim[row], out.lim_rhs_resist[k]);
                if q != GROUND {
                    dst.corrections
                        .add(&mut dst.qlim[q.0], out.lim_rhs_react[k]);
                }
            }
        }
        if request.static_newton() {
            for &(src, slot, _) in &self.jac[j..stop] {
                dst.jr[slot] += out.jr[src];
            }
        } else if request.need_jacobian {
            for &(src, slot, cap) in &self.jac[j..stop] {
                let mut g = out.jr[src];
                if let Some(q) = cap {
                    if let Some(k) = request.combined {
                        if !out.jq.is_empty() {
                            g += k * out.jq[src];
                        }
                    } else {
                        dst.jq[q] += out.jq[src];
                    }
                }
                dst.jr[slot] += g;
            }
        }
    }
}

// Batch boundaries fix the floating-point reduction tree, even at one worker.
pub(super) fn batch_size_for_devices(n: usize) -> usize {
    match n {
        0..128 => 16,
        128..512 => 32,
        _ => 64,
    }
}

// Each reduction batch contains one or more 16-lane callbacks, including
// a possible partial tail. Private sums span the entire batch.
pub(super) const EVAL_DEVICES: usize = 16;
const MIN_PARALLEL_DEVICES: usize = 128;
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
    // Consecutive descriptors, only some of them reactive. An ungrounded
    // BSIM4 has all of its 62 entries here. The keys carry REACTIVE flags.
    Sequential(std::ops::Range<usize>, Arc<[u32]>),
    // Grounded pins can leave holes. REACTIVE marks the ordered subset
    // that also consumes a JQ destination in a split stamp.
    Indexed(Arc<[u32]>),
}

impl JacobianSources {
    fn new(keys: &[u32], patterns: &mut HashSet<Arc<[u32]>>) -> Self {
        let first = keys.first().copied().unwrap_or(0);
        let start = (first & !REACTIVE) as usize;
        let range = start..start + keys.len();
        let sequential = keys
            .iter()
            .zip(range.clone())
            .all(|(&k, i)| (k & !REACTIVE) as usize == i);
        if sequential && keys.iter().all(|k| k & REACTIVE == first & REACTIVE) {
            return Self::Contiguous(range);
        }
        let keys = patterns.get(keys).cloned().unwrap_or_else(|| {
            let keys = Arc::<[u32]>::from(keys);
            patterns.insert(keys.clone());
            keys
        });
        if sequential {
            Self::Sequential(range, keys)
        } else {
            Self::Indexed(keys)
        }
    }
}

#[derive(Debug, Default)]
struct BatchPlan {
    color: usize,
    predecessors: usize,
    followers: Vec<usize>,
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

// Keep the lock and its reduction state off neighboring workers' cache lines.
#[repr(align(64))]
struct AlignedTile(Mutex<Tile>);

struct Tile {
    corrections: Corrections,
    sums: Vec<[f64; 3]>,
    pending: usize,
    limited: bool,
    bound: f64,
}
#[derive(Clone, Debug, Default)]
struct ColorSize {
    batches: usize,
    devices: usize,
    fused_with_previous: bool,
}

impl ColorSize {
    fn wide(&self) -> bool {
        self.batches > 1 && self.devices >= MIN_PARALLEL_DEVICES
    }

    fn parallel(&self, workers: usize) -> bool {
        workers > 1 && self.wide()
    }
}

// Isolate both ends of each job's backing allocation, as well as the
// Vec header and counters. No padding is needed between 128-byte stamps.
#[repr(align(64))]
struct Stamp<'a>(Option<zams_osdi::InstanceEvalOutput<'a>>);

#[repr(align(64))]
struct EvalStamps<'a> {
    stamps: Vec<Stamp<'a>>,
    counts: (u64, u64),
}

impl EvalStamps<'_> {
    fn empty(mut self) -> EvalStamps<'static> {
        // Stamps have no drop glue. Reset only the length, including on a
        // partial callback failure. The empty in-place collect changes the
        // borrow lifetime without visiting or writing any stamp storage.
        self.stamps.clear();
        EvalStamps {
            stamps: self.stamps.into_iter().map(|_| unreachable!()).collect(),
            counts: self.counts,
        }
    }
}

pub(super) struct Workspace {
    tiles: Vec<AlignedTile>,
    outputs: Vec<EvalStamps<'static>>,
    endpoint_flow: Vec<f64>,
    endpoint_status: Vec<(bool, f64, u64, u16)>,
}

#[cfg(test)]
impl Workspace {
    pub(super) fn is_idle(&self) -> bool {
        self.outputs.iter().all(|c| c.stamps.is_empty())
            && self
                .tiles
                .iter()
                .all(|t| t.0.try_lock().is_ok_and(|tile| !tile.corrections.any()))
    }

    pub(super) fn storage(&self) -> Vec<usize> {
        [self.tiles.as_ptr() as usize, self.outputs.as_ptr() as usize]
            .into_iter()
            .chain(self.outputs.iter().map(|c| c.stamps.as_ptr() as usize))
            .collect()
    }
}

#[derive(Debug)]
pub(super) struct Colors {
    batch_size: usize,
    batches: Vec<BatchPlan>,
    order: Box<[usize]>,
    color_sizes: Box<[ColorSize]>,
    clear_jr: Box<[usize]>,
    clear_charge: Box<[usize]>,
    endpoint: Option<tape::Endpoint>,
}

// Track the change in the number of nonzero correction slots. A later
// writer can cancel an earlier one, even across colors. Each batch owns
// its signed delta until the same join that merges the private sums.
#[derive(Default)]
pub(super) struct Corrections(std::cell::Cell<isize>);

impl Corrections {
    fn record(&self, before: f64, after: f64) {
        let change = (after != 0.) as isize - (before != 0.) as isize;
        self.0.set(self.0.get() + change);
    }

    fn add(&self, dst: &mut f64, value: f64) {
        let before = *dst;
        *dst += value;
        self.record(before, *dst);
    }

    fn merge(&self, batch: Self) {
        self.0.set(self.0.get() + batch.0.into_inner());
    }

    pub(super) fn any(&self) -> bool {
        self.0.get() != 0
    }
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
pub(super) struct Buffers<'a> {
    pub seeded: bool,
    pub corrections: &'a Corrections,
    pub flow: &'a mut [f64],
    pub lim: &'a mut [f64],
    pub scale: &'a mut [f64],
    pub charge: &'a mut [f64],
    pub qlim: &'a mut [f64],
    pub jr: &'a mut [f64],
    pub jq: &'a mut [f64],
}
struct Targets<'a> {
    seeded: bool,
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
struct Writer<'a> {
    targets: &'a Targets<'a>,
    corrections: &'a Corrections,
}

impl Writer<'_> {
    unsafe fn write(&self, field: Field, dst: usize, v: [f64; 3], first: bool) {
        let t = self.targets;
        // Only final JR destinations carry the linear seed. The first
        // writer of a batch-local subtotal still starts from positive zero.
        let first = first && !(t.seeded && field == ResistJac);
        // SAFETY: writers within a color are disjoint. Across colors a join
        // or the follower's mutex orders every pair of conflicting writes.
        // Private sums are merged only after all workers have joined.
        unsafe {
            let write = |out: &Output<'_>, value: f64, correction: bool| {
                assert!(dst < out.len);
                let p = out.ptr.add(dst);
                let before = if first { 0. } else { *p };
                let after = before + value;
                *p = after;
                if correction {
                    self.corrections.record(before, after);
                }
            };
            match field {
                Flow => {
                    write(&t.flow, v[0], false);
                    if t.limit {
                        write(&t.lim, v[1], true);
                    }
                    if t.endpoint {
                        write(&t.scale, v[2], false);
                    }
                }
                Charge => {
                    write(&t.charge, v[0], false);
                    if t.limit {
                        write(&t.qlim, v[1], true);
                    }
                }
                ResistJac => write(&t.jr, v[0], false),
                ChargeJac => write(&t.jq, v[0], false),
            }
        }
    }
}

impl BatchPlan {
    fn binding(&self, i: usize) -> &[u32] {
        &self.voltage[self.device_offsets[i][0]..self.device_offsets[i + 1][0]]
    }

    fn evaluate_bypass<'a>(
        &self,
        offset: usize,
        devs: &mut [Instance],
        native: &'a mut [OsdiArena],
        mut cache: BypassSlice<'a>,
        stamps: &mut Vec<Stamp<'a>>,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(u64, u64)> {
        // A strict Jacobian has no replay hits. Capture the input limiter
        // state on its owning worker before the callback swaps buffers.
        // This avoids a separate pool dispatch and a packed miss list.
        if request.need_jacobian {
            if let BypassSlice::Strict(slots) = &mut cache {
                StrictDevice::begin_chunk(slots, native);
                OsdiArena::eval_mapped_batch_indexed(
                    native.iter_mut().enumerate(),
                    request.x,
                    |j| self.binding(offset + j),
                    request.t,
                    request.flags,
                    request.bias(),
                    MappedStamp::Newton,
                    |j, out| {
                        if let Some(slot) = &mut slots[j] {
                            slot.capture(devs[j].slots.rows.iter().map(|&p| request.x[p]), &out);
                        }
                        stamps.push(Stamp(Some(out)));
                    },
                )
                .map_err(native_error)?;
                return Ok((0, 0));
            }
        }
        let mut misses = [const { None }; EVAL_DEVICES];
        let mut entries = [const { None }; EVAL_DEVICES];
        let mut mask = 0u32;
        // Keep stamps in device order, even when a later color retains
        // several tiles. Only the native lane list is compacted.
        for (k, (d, arena)) in devs.iter_mut().zip(native).enumerate() {
            let mut entry = cache.take(1);
            if entry.matches(d, request) {
                stamps.push(Stamp(Some(entry.affine(d, arena, request))));
            } else {
                stamps.push(Stamp(None));
                entries[k] = Some(entry);
                misses[k] = Some(arena);
                mask |= 1 << k;
            }
        }
        let hits = (devs.len() - mask.count_ones() as usize) as u64;
        let mut checked = 0;
        if mask != 0 {
            OsdiArena::eval_mapped_batch_indexed(
                OsdiArena::packed_lanes(&mut misses, mask),
                request.x,
                |k| self.binding(offset + k),
                request.t,
                request.flags,
                request.bias(),
                if request.need_jacobian {
                    MappedStamp::Newton
                } else {
                    MappedStamp::Residual
                },
                |k, out| {
                    let entry = entries[k].take().unwrap();
                    let (out, check) = entry.observe(&devs[k], request, out);
                    checked += u64::from(check);
                    stamps[k].0 = Some(out);
                },
            )
            .map_err(native_error)?;
        }
        Ok((hits, checked))
    }

    #[allow(clippy::too_many_arguments)]
    fn evaluate<'a>(
        &self,
        first: usize,
        taylor: &'a mut [Option<StrictDevice>],
        offset: usize,
        devs: &mut [Instance],
        native: &'a mut [OsdiArena],
        stamps: &mut Vec<Stamp<'a>>,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(u64, u64)> {
        let bindings = self.device_offsets[offset..=offset + native.len()]
            .windows(2)
            .map(|pair| &self.voltage[pair[0][0]..pair[1][0]]);
        if request.trial.is_none() && taylor.is_empty() {
            return OsdiArena::eval_mapped_batch(
                native,
                request.x,
                bindings,
                request.t,
                request.flags,
                request.bias(),
                request.mapped_stamp(),
                |out| stamps.push(Stamp(Some(out))),
            )
            .map(|()| (0, 0))
            .map_err(native_error);
        }
        let mut active = TrialBatch::default();
        let mut hits = 0;
        let mut moved_hits = 0;
        let mut slots = taylor.iter_mut();
        for (j, (d, arena)) in devs.iter_mut().zip(native).enumerate() {
            let slot = slots.next();
            if request.apply_affine(first + j, d) {
                stamps.push(Stamp(None));
                continue;
            }
            if let Some((anchor, moved)) = slot.and_then(|s| request.taylor_sample(s, arena, d)) {
                hits += 1;
                moved_hits += u64::from(moved);
                stamps.push(Stamp(Some(anchor.output(arena))));
            } else {
                stamps.push(Stamp(None));
                active.push(j, d, arena);
            }
        }
        active.evaluate(
            request,
            first,
            |j| self.binding(offset + j),
            |j, out, _| stamps[j].0 = Some(out),
        )?;
        Ok((hits, moved_hits))
    }

    #[inline]
    fn scatter_device<F: FnMut(Field, u32, [f64; 3])>(
        &self,
        j: usize,
        out: &zams_osdi::InstanceEvalOutput<'_>,
        jac: bool,
        combined: Option<f64>,
        static_newton: bool,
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
        let resist_only = static_newton || q == q_end || (combined.is_some() && out.jq.is_empty());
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
            // The same additions in the same order as Indexed below, with
            // each descriptor slice checked once instead of per entry.
            JacobianSources::Sequential(range, keys) => {
                let resist = jr.iter().zip(&out.jr[range.clone()]);
                if resist_only {
                    for (&dst, &v) in resist {
                        add(ResistJac, dst, [v, 0., 0.]);
                    }
                    return;
                }
                let terms = resist.zip(keys.iter().zip(&out.jq[range.clone()]));
                if let Some(c) = combined {
                    for ((&dst, &v), (&key, &cap)) in terms {
                        // Adding a zero charge could change the sign of zero.
                        let v = if key & REACTIVE != 0 { v + c * cap } else { v };
                        add(ResistJac, dst, [v, 0., 0.]);
                    }
                } else {
                    let mut reactive = self.jq[q..q_end].iter();
                    for ((&dst, &v), (&key, &cap)) in terms {
                        if key & REACTIVE != 0 {
                            add(ChargeJac, *reactive.next().unwrap(), [cap, 0., 0.]);
                        }
                        add(ResistJac, dst, [v, 0., 0.]);
                    }
                    debug_assert_eq!(reactive.len(), 0);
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

impl BatchPlan {
    // Each job owns its compact history slice, independent of scatter color.
    // Leave latent devices untouched and preserve ground pins and signed zero.
    fn copy_charge(&self, offset: usize, stamps: &[Stamp<'_>], local: &mut [f64]) {
        let base = self.device_offsets[offset][0];
        for (Stamp(stamp), offsets) in stamps.iter().zip(self.device_offsets[offset..].windows(2)) {
            if let Some(out) = stamp {
                local[offsets[0][0] - base..offsets[1][0] - base].copy_from_slice(out.q);
            }
        }
    }

    fn scatter(
        &self,
        tile: &mut Tile,
        outputs: &[EvalStamps<'_>],
        dst: &Targets<'_>,
        request: &DeviceEvaluation<'_>,
    ) {
        let mut write = self.writer(tile, dst, request);
        for (j, Stamp(stamp)) in outputs.iter().flat_map(|o| &o.stamps).enumerate() {
            if let Some(out) = stamp {
                write(j, out);
            }
        }
    }

    // One writer per reduction batch. A callback boundary must never reset
    // a private sum or change lane order.
    fn writer<'a>(
        &'a self,
        tile: &'a mut Tile,
        dst: &'a Targets<'_>,
        request: &DeviceEvaluation<'_>,
    ) -> impl FnMut(usize, &zams_osdi::InstanceEvalOutput<'_>) + 'a {
        let limit = dst.limit;
        let fresh = !request.latent;
        let jac = request.need_jacobian;
        let combined = request.combined;
        let static_newton = request.static_newton();
        let Tile {
            corrections,
            sums,
            bound,
            limited,
            ..
        } = tile;
        *bound = f64::INFINITY;
        *limited = false;
        *corrections = Corrections::default();
        let dst = Writer {
            targets: dst,
            corrections,
        };
        // A latent device can skip the planned first writer.
        if !fresh {
            sums.fill([0.; 3]);
        }

        let mut add = move |f, s: u32, v: [f64; 3]| {
            if s & PRIVATE != 0 {
                let sum = &mut sums[(s & !(PRIVATE | FIRST)) as usize];
                // Initialize only the lanes consumed by this pass. As with
                // public slots, the first addition must start at positive zero.
                let first = fresh && s & FIRST != 0;
                let accumulate = |old: &mut f64, value| {
                    *old = if first { 0. + value } else { *old + value };
                };
                accumulate(&mut sum[0], v[0]);
                if matches!(f, Flow | Charge) {
                    if limit {
                        accumulate(&mut sum[1], v[1]);
                    }
                    if dst.targets.endpoint && f == Flow {
                        accumulate(&mut sum[2], v[2]);
                    }
                }
            } else {
                // SAFETY: s is in this batch's statically colored footprint.
                unsafe {
                    dst.write(f, (s & !FIRST) as usize, v, fresh && s & FIRST != 0);
                }
            }
        };
        move |j, out| {
            *limited |= out.limited;
            if let Some(h) = out.bound_step {
                *bound = bound.min(h);
            }
            self.scatter_device(j, out, jac, combined, static_newton, &mut add);
        }
    }
}

impl Colors {
    #[cfg(test)]
    fn new(devices: &[Arc<InstanceSlots>], n: usize, nr: usize, nq: usize) -> Option<Self> {
        Self::build(devices, n, nr, nq)
    }

    pub(super) fn build(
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
        let mut sizes = vec![ColorSize::default(); num_colors];
        for batch in &batches {
            let size = &mut sizes[batch.color];
            size.batches += 1;
            // The final offset is a sentinel. Count a partial tail exactly.
            size.devices += batch.device_offsets.len() - 1;
        }
        // Pair adjacent wide colors. The greedy coloring guarantees that each
        // batch in the second color conflicts with at least one in the first.
        for i in 1..sizes.len() {
            sizes[i].fused_with_previous =
                !sizes[i - 1].fused_with_previous && sizes[i - 1].wide() && sizes[i].wide();
        }
        // Identify the first writer in dispatch order. All-active passes
        // can initialize these slots directly and clear only the unowned
        // slots. Shared slots have a separate first writer at merge time.
        let mut seen = vec![false; last.len()];
        let mut ids: Vec<_> = (0..batches.len()).collect();
        ids.sort_by_key(|&b| batches[b].color);
        last.fill(usize::MAX);
        let mut predecessors = Vec::new();
        for &id in &ids {
            let color = batches[id].color;
            let fused = sizes[color].fused_with_previous;
            let mut mark = |field: Field, dst: &mut u32| {
                if *dst & PRIVATE != 0 {
                    return;
                }
                let k = base[field as usize] + *dst as usize;
                let prev = std::mem::replace(&mut last[k], id);
                if fused && prev != usize::MAX && prev != id {
                    predecessors.push(prev);
                }
                if prev == usize::MAX {
                    seen[k] = true;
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
            if fused {
                // A batch may share several fields and slots with a writer.
                // Earlier colors have already joined before this pair starts.
                predecessors.sort_unstable();
                predecessors.dedup();
                for prev in predecessors.drain(..) {
                    if batches[prev].color == color - 1 {
                        batches[prev].followers.push(id);
                        batches[id].predecessors += 1;
                    }
                }
                assert!(batches[id].predecessors > 0);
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
        // Shorted supernodes can give F and Q distinct writer sets. Keep
        // those on the independent flow and charge streams above.
        let endpoint =
            if devices.len() >= MIN_PARALLEL_DEVICES
                && devices
                    .iter()
                    .all(|d| d.rows.iter().copied().eq(d.charge_rows.iter().map(|q| q.0)))
            {
                tape::Endpoint::compile(
                    n,
                    ids.iter().enumerate().flat_map(|(rank, &id)| {
                        let batch = &batches[id];
                        batch.rows.iter().zip(&batch.voltage).enumerate().map(
                            move |(i, (row, &r))| {
                                let shared = row.flow & PRIVATE != 0;
                                (
                                    r,
                                    if shared { id } else { rank },
                                    batch.charge.start + i,
                                    shared,
                                )
                            },
                        )
                    }),
                )
            } else {
                None
            };
        Some(Self {
            batch_size,
            color_sizes: sizes.into(),
            clear_jr,
            clear_charge,
            endpoint,
            batches,
            order: ids.into(),
        })
    }

    pub(super) fn endpoint_binding(&self, i: usize) -> (usize, &[u32]) {
        let plan = &self.batches[i / self.batch_size];
        let j = i % self.batch_size;
        (
            plan.charge.start + plan.device_offsets[j][0],
            plan.binding(j),
        )
    }

    pub(super) fn workspace(&self) -> Workspace {
        let count = self
            .batches
            .iter()
            .map(|p| p.device_offsets.len() - 1)
            .sum::<usize>();
        Workspace {
            endpoint_flow: vec![0.; self.endpoint.as_ref().map_or(0, |p| p.len)],
            endpoint_status: self.endpoint.as_ref().map_or_else(Vec::new, |_| {
                vec![(false, f64::INFINITY, 0, 0); count.div_ceil(EVAL_DEVICES)]
            }),
            tiles: self
                .batches
                .iter()
                .map(|plan| {
                    AlignedTile(Mutex::new(Tile {
                        corrections: Corrections::default(),
                        sums: vec![[0.; 3]; plan.shared.len()],
                        pending: plan.predecessors,
                        bound: f64::INFINITY,
                        limited: false,
                    }))
                })
                .collect(),
            outputs: (0..count)
                .step_by(EVAL_DEVICES)
                .map(|start| EvalStamps {
                    stamps: Vec::with_capacity((count - start).min(EVAL_DEVICES)),
                    counts: (0, 0),
                })
                .collect(),
        }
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
            let correction = |slot: &mut f64, visit: &mut dyn FnMut(&mut f64)| {
                let before = *slot;
                visit(slot);
                buffers.corrections.record(before, *slot);
            };
            for &(field, slot) in &self.batches[id].shared {
                let i = (slot & !FIRST) as usize;
                match field {
                    Flow => {
                        visit(&mut buffers.flow[i]);
                        correction(&mut buffers.lim[i], visit);
                        visit(&mut buffers.scale[i]);
                    }
                    Charge => {
                        visit(&mut buffers.charge[i]);
                        correction(&mut buffers.qlim[i], visit);
                    }
                    ResistJac if request.need_jacobian => visit(&mut buffers.jr[i]),
                    ChargeJac if request.scatter_jq() => visit(&mut buffers.jq[i]),
                    _ => {}
                }
            }
        };
        // The scalar path borrows JR itself for private subtotals. Keep the
        // seed outside every batch, including the first in color order.
        let mut seeds = Vec::new();
        if buffers.seeded {
            for &(field, slot) in self.batches.iter().flat_map(|b| &b.shared) {
                if field == ResistJac && slot & FIRST != 0 {
                    let i = (slot & !FIRST) as usize;
                    seeds.push((i, std::mem::take(&mut buffers.jr[i])));
                }
            }
        }
        for &id in &*self.order {
            let plan = &self.batches[id];
            let start = id * self.batch_size;
            let end = start + plan.device_offsets.len() - 1;
            scatter(start..end, plan.charge.clone(), buffers);
            shared(id, buffers, &mut |v| sums[id].push(std::mem::take(v)));
        }
        for (i, seed) in seeds {
            buffers.jr[i] = seed;
        }
        for (id, sum) in sums.into_iter().enumerate() {
            let mut values = sum.into_iter();
            shared(id, buffers, &mut |v| *v += values.next().unwrap());
        }
    }

    // The endpoint tape consumes native and dormant outputs immediately.
    // No output reference crosses a worker boundary. The shared row sums
    // wait for all callbacks, including the last partial job, to succeed.
    #[allow(clippy::too_many_arguments)]
    fn sample(
        &self,
        plan: &tape::Endpoint,
        arenas: &mut [OsdiArena],
        vx: Option<&mut [vx::Lane]>,
        counters: Option<(Bsim4Pass, &mut [Bsim4Batch])>,
        workspace: &mut Workspace,
        charge: &mut [f64],
        buffers: Buffers<'_>,
        workers: usize,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(bool, f64, u64, u64)> {
        let mut counters = counters
            .into_iter()
            .flat_map(|(pass, batches)| batches.iter_mut().map(move |batch| (pass, batch)));
        let mut lanes = vx.unwrap_or_default().chunks_mut(EVAL_DEVICES);
        let mut flows = workspace.endpoint_flow.as_mut_slice();
        let mut charges = &mut *charge;
        let jobs = arenas
            .chunks_mut(EVAL_DEVICES)
            .zip(&mut workspace.endpoint_status)
            .enumerate()
            .map(|(job, (native, status))| {
                let first = job * EVAL_DEVICES;
                let batch = &self.batches[first / self.batch_size];
                let j = first % self.batch_size;
                let offsets = &batch.device_offsets[j..=j + native.len()];
                let n = offsets[native.len()][0] - offsets[0][0];
                let (f, rest) = std::mem::take(&mut flows).split_at_mut(n);
                flows = rest;
                let (q, rest) = std::mem::take(&mut charges).split_at_mut(n);
                charges = rest;
                (
                    native,
                    batch,
                    offsets,
                    counters.next(),
                    status,
                    f,
                    q,
                    lanes.next(),
                )
            });
        eval_jobs(
            jobs,
            workers,
            |(native, batch, offsets, counter, status, f, q, lanes)| {
                if let Some((pass, counter)) = counter {
                    counter.begin(pass, native);
                }
                let mut limited = false;
                let mut bound = f64::INFINITY;
                let mut store = |pos: usize, out: zams_osdi::InstanceEvalOutput<'_>| {
                    let end = pos + out.f.len();
                    f[pos..end].copy_from_slice(out.f);
                    q[pos..end].copy_from_slice(out.q);
                    limited |= out.limited;
                    if let Some(h) = out.bound_step {
                        bound = bound.min(h);
                    }
                };
                let (hits, wakes) = if let Some(lanes) = lanes {
                    vx::evaluate(
                        lanes,
                        native,
                        request,
                        |j| &batch.voltage[offsets[j][0]..offsets[j + 1][0]],
                        None,
                        |j, out, _, _| store(offsets[j][0] - offsets[0][0], out),
                    )?
                } else {
                    let bindings = offsets.windows(2).map(|p| &batch.voltage[p[0][0]..p[1][0]]);
                    let mut pos = 0;
                    OsdiArena::eval_mapped_batch(
                        native,
                        request.x,
                        bindings,
                        request.t,
                        request.flags,
                        request.bias(),
                        request.mapped_stamp(),
                        |out| {
                            let n = out.f.len();
                            store(pos, out);
                            pos += n;
                        },
                    )
                    .map_err(native_error)?;
                    (0, 0)
                };
                *status = (limited, bound, hits, wakes);
                Ok(())
            },
        )?;
        plan.run(&workspace.endpoint_flow, charge, buffers, workers)?;
        let mut limited = false;
        let mut bound = f64::INFINITY;
        let (mut hits, mut wakes) = (0, 0);
        for &(l, h, predicted, woke) in &workspace.endpoint_status {
            limited |= l;
            bound = bound.min(h);
            hits += predicted;
            wakes += u64::from(woke);
        }
        Ok((limited, bound, hits, wakes))
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn run(
        &self,
        devices: &mut [Instance],
        arenas: &mut [OsdiArena],
        counters: Option<(Bsim4Pass, &mut [Bsim4Batch])>,
        workspace: &mut Workspace,
        mut bypass: Option<BypassSlice<'_>>,
        taylor: Option<&mut [Option<StrictDevice>]>,
        charge: &mut [f64],
        buffers: Buffers<'_>,
        workers: usize,
        endpoint: bool,
        request: &DeviceEvaluation<'_>,
    ) -> Result<(bool, f64, u64, u64)> {
        // A single color gives each batch exclusive public destinations.
        // When enough batches can run independently, consume each stamp on
        // its evaluating thread, keeping the original callback boundaries.
        let fused = self.color_sizes.len() == 1
            && (workers == 1 || self.batches.len() >= 2 * workers)
            && counters.is_none()
            && bypass.is_none()
            && taylor.is_none()
            && request.trial.is_none();
        if let Some(plan) = self.endpoint.as_ref().filter(|_| {
            !fused
                && endpoint
                && !request.mode.limit
                && !request.need_jacobian
                && !request.latent
                && request.trial.is_none()
                && matches!(bypass, None | Some(BypassSlice::Vx(_)))
                && taylor.is_none()
        }) {
            let vx = match bypass {
                Some(BypassSlice::Vx(lanes)) => Some(lanes),
                _ => None,
            };
            return self.sample(
                plan, arenas, vx, counters, workspace, charge, buffers, workers, request,
            );
        }
        let corrections = buffers.corrections;
        let dst = self.targets(buffers, endpoint, request);
        let size = self.batch_size;
        assert!(size.is_multiple_of(EVAL_DEVICES));
        assert_eq!(devices.len(), arenas.len());
        assert_eq!(devices.len().div_ceil(size), workspace.tiles.len());
        assert_eq!(
            devices.len().div_ceil(EVAL_DEVICES),
            workspace.outputs.len()
        );
        if fused {
            let mut rest = charge;
            let jobs = self
                .batches
                .iter()
                .zip(&mut workspace.tiles)
                .zip(arenas.chunks_mut(size))
                .map(|((plan, tile), native)| {
                    let local = endpoint.then(|| {
                        let (local, tail) =
                            std::mem::take(&mut rest).split_at_mut(plan.charge.len());
                        rest = tail;
                        local
                    });
                    (plan, tile.0.get_mut().unwrap(), native, local)
                });
            let result = eval_jobs(jobs, workers, |(plan, tile, native, mut local)| {
                let mut write = plan.writer(tile, &dst, request);
                for (i, chunk) in native.chunks_mut(EVAL_DEVICES).enumerate() {
                    let offset = i * EVAL_DEVICES;
                    OsdiArena::eval_mapped_batch_indexed(
                        chunk.iter_mut().enumerate(),
                        request.x,
                        |j| plan.binding(offset + j),
                        request.t,
                        request.flags,
                        request.bias(),
                        request.mapped_stamp(),
                        |j, out| {
                            let j = offset + j;
                            if let Some(q) = &mut local {
                                let range =
                                    plan.device_offsets[j][0]..plan.device_offsets[j + 1][0];
                                q[range].copy_from_slice(out.q);
                            }
                            write(j, &out);
                        },
                    )
                    .map_err(native_error)?;
                }
                Ok(())
            });
            result.inspect_err(|_| {
                // A failed pass skips the merge. Discard its partial counts.
                for tile in &mut workspace.tiles {
                    tile.0.get_mut().unwrap().corrections = Corrections::default();
                }
            })?;
            let _scatter = crate::profiling::Stage::Scatter.enter();
            let (limited, bound) =
                self.merge_tiles(&mut workspace.tiles, &dst, request, corrections);
            return Ok((limited, bound, 0, 0));
        }
        let mut outputs = std::mem::take(&mut workspace.outputs);
        let mut taylor = taylor.unwrap_or_default().chunks_mut(EVAL_DEVICES);
        let mut counters = counters
            .into_iter()
            .flat_map(|(pass, batches)| batches.iter_mut().map(move |batch| (pass, batch)));
        let mut rest = charge;
        let jobs = devices
            .chunks_mut(EVAL_DEVICES)
            .zip(arenas.chunks_mut(EVAL_DEVICES))
            .zip(&mut outputs)
            .enumerate()
            .map(|(i, ((devs, native), output))| {
                let first = i * EVAL_DEVICES;
                let cache = bypass.as_mut().map(|cache| cache.take(devs.len()));
                let local = endpoint.then(|| {
                    let offsets = &self.batches[first / size].device_offsets;
                    let start = first % size;
                    let len = offsets[start + devs.len()][0] - offsets[start][0];
                    let (local, tail) = std::mem::take(&mut rest).split_at_mut(len);
                    rest = tail;
                    local
                });
                (
                    first,
                    devs,
                    native,
                    counters.next(),
                    output,
                    cache,
                    taylor.next().unwrap_or_default(),
                    local,
                )
            });
        let result = eval_jobs(
            jobs,
            workers,
            |(first, devs, native, counter, output, cache, slots, local)| {
                if let Some((pass, counter)) = counter {
                    counter.begin(pass, native);
                }
                let plan = &self.batches[first / size];
                let offset = first % size;
                output.counts = if let Some(cache) = cache {
                    plan.evaluate_bypass(offset, devs, native, cache, &mut output.stamps, request)?
                } else {
                    plan.evaluate(
                        first,
                        slots,
                        offset,
                        devs,
                        native,
                        &mut output.stamps,
                        request,
                    )?
                };
                if let Some(local) = local {
                    plan.copy_charge(offset, &output.stamps, local);
                }
                Ok(())
            },
        );
        let result = result.and_then(|()| {
            let _scatter = crate::profiling::Stage::Scatter.enter();
            self.scatter_batches(&mut workspace.tiles, &outputs, &dst, workers, request)
        });
        workspace.outputs = outputs.into_iter().map(EvalStamps::empty).collect();
        result?;
        let _scatter = crate::profiling::Stage::Scatter.enter();
        Ok(self.merge_private(workspace, &dst, request, corrections))
    }

    fn scatter_batches(
        &self,
        tiles: &mut [AlignedTile],
        outputs: &[EvalStamps<'_>],
        dst: &Targets<'_>,
        workers: usize,
        request: &DeviceEvaluation<'_>,
    ) -> Result<()> {
        let scatter = |id: usize, tile: &mut Tile| {
            let per_batch = self.batch_size / EVAL_DEVICES;
            let start = id * per_batch;
            let jobs = &outputs[start..(start + per_batch).min(outputs.len())];
            self.batches[id].scatter(tile, jobs, dst, request);
        };
        let mut order = &self.order[..];
        for size in &*self.color_sizes {
            let (ids, tail) = order.split_at(size.batches);
            order = tail;
            if !size.parallel(workers) {
                for &id in ids {
                    scatter(id, tiles[id].0.get_mut().unwrap());
                }
                continue;
            }
            if size.fused_with_previous {
                continue;
            }
            // The pool can hand out the batch IDs directly. Followers
            // still synchronize only on their own destination tile.
            eval_jobs(ids.iter(), workers, |&id| {
                let mut tile = tiles[id].0.lock().unwrap();
                scatter(id, &mut tile);
                // Only first-color batches take a second lock. The last
                // predecessor sees every earlier writer's release and
                // scatters this follower exactly once, without waiting
                // for unrelated batches or waking the pool again.
                for &id in &self.batches[id].followers {
                    let mut follower = tiles[id].0.lock().unwrap();
                    follower.pending -= 1;
                    if follower.pending == 0 {
                        scatter(id, &mut follower);
                        follower.pending = self.batches[id].predecessors;
                    }
                }
                Ok(())
            })?;
        }
        Ok(())
    }

    pub(super) fn clear_unowned_jr(&self, jr: &mut [f64]) {
        for &s in &*self.clear_jr {
            jr[s] = 0.;
        }
    }

    fn targets<'a>(
        &self,
        buffers: Buffers<'a>,
        endpoint: bool,
        request: &DeviceEvaluation<'_>,
    ) -> Targets<'a> {
        let _scatter = crate::profiling::Stage::Scatter.enter();
        let limit = request.mode.limit;
        if !request.latent {
            for &s in &*self.clear_charge {
                buffers.charge[s] = 0.;
            }
        }
        Targets {
            seeded: buffers.seeded,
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

    fn merge_private(
        &self,
        workspace: &mut Workspace,
        dst: &Targets<'_>,
        request: &DeviceEvaluation<'_>,
        corrections: &Corrections,
    ) -> (bool, f64, u64, u64) {
        let (limited, bound) = self.merge_tiles(&mut workspace.tiles, dst, request, corrections);
        let mut hits = 0;
        let mut checked = 0;
        for output in &workspace.outputs {
            hits += output.counts.0;
            checked += output.counts.1;
        }
        (limited, bound, hits, checked)
    }

    // All colors have joined. Merge in netlist batch order regardless of
    // color, worker count or completion order.
    fn merge_tiles(
        &self,
        tiles: &mut [AlignedTile],
        dst: &Targets<'_>,
        request: &DeviceEvaluation<'_>,
        corrections: &Corrections,
    ) -> (bool, f64) {
        let dst = Writer {
            targets: dst,
            corrections,
        };
        let mut limited = false;
        let mut bound = f64::INFINITY;
        let jac = request.need_jacobian;
        let scatter_jq = request.scatter_jq();
        let fresh = !request.latent;
        for (plan, slot) in self.batches.iter().zip(tiles) {
            let batch = slot.0.get_mut().unwrap();
            // Batches and their private sums already follow netlist order.
            for (&(f, s), &v) in plan.shared.iter().zip(&batch.sums) {
                if matches!(f, Flow | Charge) || jac && (f != ChargeJac || scatter_jq) {
                    // SAFETY: all colors have joined and this is the only writer.
                    unsafe { dst.write(f, (s & !FIRST) as usize, v, fresh && s & FIRST != 0) }
                }
            }
            corrections.merge(std::mem::take(&mut batch.corrections));
            limited |= batch.limited;
            bound = bound.min(batch.bound);
        }
        (limited, bound)
    }
}

#[test]
fn rhs_cache_requires_every_writer_and_bit_identical_seed() {
    let ops = Writes::Compact(vec![
        RhsOp {
            row: 0,
            device: 0,
            index: 0,
        },
        RhsOp {
            row: 0,
            device: 1,
            index: 0,
        },
        RhsOp {
            row: 0,
            device: 16,
            index: 0,
        },
        RhsOp {
            row: 1,
            device: 1,
            index: 1,
        },
    ]);
    let Writes::Compact(ops) = ops else {
        unreachable!()
    };
    let groups = SlotGroups::new(&Writes::Compact(
        ops.into_iter()
            .map(|op| JacOp {
                device: op.device,
                slot: op.row,
                index: op.index,
            })
            .collect(),
    ));
    let mut cache = PartCache {
        slots: vec![SlotCache::default(); 2],
        ..Default::default()
    };
    let mut s = [ReducedSummary::default(); 2];
    let seed = [0.5, -0.];
    let mut rhs = seed;
    let values = [1e20, -1e20, 3., -0.];
    groups.apply_rows(&mut rhs, &mut cache, None, |i| values[i]);
    assert!(same_state(&rhs, &[3., -0.]));
    for chunk in &mut s {
        chunk.rhs_mask = u16::MAX;
    }
    rhs = seed;
    groups.apply_rows(&mut rhs, &mut cache, Some(&s), |_| {
        panic!("clean RHS reread")
    });
    assert!(same_state(&rhs, &[3., -0.]));
    s[1].rhs_mask = 0;
    rhs = seed;
    let visits = std::cell::Cell::new(0);
    groups.apply_rows(&mut rhs, &mut cache, Some(&s), |i| {
        assert_eq!(i, visits.get());
        visits.set(i + 1);
        [1e20, -1e20, 4.][i]
    });
    assert_eq!(visits.get(), 3);
    assert!(same_state(&rhs, &[4., -0.]));
    s[1].rhs_mask = 1;
    rhs = [0.5, 0.];
    groups.apply_rows(&mut rhs, &mut cache, Some(&s), |i| {
        assert_eq!(i, 3);
        -0.
    });
    assert!(same_state(&rhs, &[4., 0.]));
}

#[test]
fn fully_frozen_scatter_requires_every_real_lane() {
    let mut summaries = [ReducedSummary::default(); 2];
    summaries[0].frozen_mask = u16::MAX;
    summaries[1].frozen_mask = 1;
    assert!(matches!(Frozen::new(&summaries, 17), Frozen::All));
    assert!(matches!(Frozen::new(&summaries, 18), Frozen::Mixed(_)));
    assert!(matches!(Frozen::new(&summaries[..1], 17), Frozen::None));
    summaries[0].frozen_mask &= !1;
    assert!(matches!(Frozen::new(&summaries, 17), Frozen::Mixed(_)));
}

#[test]
fn slot_cache_requires_all_chunks_and_exact_seed_and_coefficient() {
    let ops = Writes::Compact(vec![
        JacOp {
            device: 1,
            index: 0,
            slot: 0,
        },
        JacOp {
            device: 1,
            index: 1,
            slot: 0,
        },
        JacOp {
            device: COMBINED | 15,
            index: 2,
            slot: 0,
        },
        JacOp {
            device: 16,
            index: 3,
            slot: 0,
        },
        JacOp {
            device: 16,
            index: 4,
            slot: 1,
        },
    ]);
    let groups = [SlotGroups::new(&ops)];
    let mut cache = ScatterCache::default();
    let apply = |entries: &mut [(usize, f64)],
                 cache: &mut ScatterCache,
                 summaries: &[ReducedSummary],
                 k,
                 value: &dyn Fn(usize) -> f64| {
        let frozen = if cache.prepare(&groups, k, 2) {
            Frozen::new(summaries, 17)
        } else {
            Frozen::None
        };
        groups[0].apply(entries, &mut cache.parts[0], frozen, value);
        cache.k_bits = Some(k);
    };
    let mut summaries = [ReducedSummary::default(); 2];
    summaries[0].frozen_mask = 0x8002;
    summaries[1].frozen_mask = 1;
    let values = [1e20, -1e20, 3., -0.125, 0.];
    let mut seed = [(63, 0.25), (64, -0.)];
    let mut cold = seed;
    apply(&mut cold, &mut cache, &summaries, 0, &|i| values[i]);
    assert!(same_state(&cold.map(|p| p.1), &[2.875, -0.]));
    assert_eq!(cache.parts[0].dirty, [1 << 63, 1]);
    let mut hot = seed;
    apply(&mut hot, &mut cache, &summaries, 0, &|_| {
        panic!("cached contribution read")
    });
    assert_eq!(cache.parts[0].dirty, [0, 0]);
    assert!(same_state(&cold.map(|p| p.1), &hot.map(|p| p.1)));
    summaries[0].frozen_mask &= !2;
    let mut changed = seed;
    apply(&mut changed, &mut cache, &summaries, 0, &|i| {
        [1e20, -1e20, 4., -0.125][i]
    });
    assert_eq!(cache.parts[0].dirty, [1 << 63, 0]);
    assert!(same_state(&changed.map(|p| p.1), &[3.875, -0.]));
    summaries[0].frozen_mask |= 2;
    seed[1].1 = 0.;
    let mut changed = seed;
    apply(&mut changed, &mut cache, &summaries, 0, &|i| {
        assert_eq!(i, 4);
        0.
    });
    assert!(same_state(&changed.map(|p| p.1), &[3.875, 0.]));
    assert_eq!(cache.parts[0].dirty, [0, 1]);
    apply(
        &mut seed,
        &mut cache,
        &summaries,
        (-0_f64).to_bits(),
        &|i| values[i],
    );
    assert!(same_state(&seed.map(|p| p.1), &[2.875, 0.]));
    assert_eq!(cache.parts[0].dirty, [1 << 63, 1]);
}

#[test]
fn compact_and_wide_reduced_writes_preserve_order_and_signed_zero() -> Result<()> {
    assert_eq!(std::mem::size_of::<RhsOp>(), 8);
    assert_eq!(std::mem::size_of::<JacOp>(), 8);
    let wide = u16::MAX as usize + 1;
    let plan = ReducedDevicePlan {
        devices: vec![OsdiBoundaryOwnership::ClassA {
            red_rows: vec![0, 0, 0, 1],
            stamps: [0, 1, 2, wide]
                .into_iter()
                .map(|entry| ReducedStamp {
                    entry,
                    red_row: u32::from(entry == wide),
                    red_col: 0,
                })
                .collect(),
        }],
        n_red: 2,
        eligible_for_reduced_newton: true,
        boundaries: vec![],
        gathers: Vec::new(),
        five: Vec::new(),
        pattern: None,
        jac_slots: Default::default(),
    };
    let scatter = ReducedScatter::new(&plan, 2, &[0, 0, 0, 1]);
    assert!(matches!(scatter.jac[0].writes, Writes::Compact(_)));
    assert!(matches!(scatter.jac[1].writes, Writes::Wide(_)));
    let mut combined = vec![-0.; wide + 1];
    combined[..3].copy_from_slice(&[1e20, -1e20, 3.]);
    let outputs = [ReducedOutput {
        local: vec![1e20, -1e20, 3., 0.],
        ..Default::default()
    }];
    let slopes = [DeviceSlopes {
        combined,
        ..Default::default()
    }];
    let mut expected = [0.5, -0.];
    let mut jac = [0.5, -0.];
    plan.scatter_reduced::<true>(&outputs, &slopes, &mut expected, |r, _, v| {
        if v != 0. {
            jac[r as usize] += v;
        }
    });
    for workers in [1, 12, 20] {
        for matrix in [false, true] {
            let mut rhs = [0.5, -0.];
            let mut entries = [(0, 0.5), (0, -0.)];
            scatter.run(
                &outputs,
                &slopes,
                &mut rhs,
                if matrix { &mut entries } else { &mut [] },
                workers,
                &[ReducedSummary::default()],
                0,
                &mut ScatterCache::default(),
                None,
            )?;
            assert!(same_state(&expected, &rhs));
            assert!(same_state(
                if matrix { &jac } else { &[0.5, -0.] },
                &entries.map(|p| p.1)
            ));
        }
    }
    Ok(())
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
    for tail in [7, 8] {
        let mut devices = vec![device(0); 32];
        devices.resize(32 + tail, device(1));
        let colors = Colors::new(&devices, 2, 0, 0).unwrap();
        assert_eq!(&*colors.order, &[0, 2, 1]);
        assert_eq!(colors.color_sizes[0].devices, 16 + tail);
        assert!(!colors.color_sizes[0].parallel(20));
    }
    // Batches 0 and 1 conflict. The tail joins three full 32-device batches.
    for tail in [31, 32] {
        let mut devices = vec![device(0); 64];
        devices.resize(96, device(1));
        devices.resize(128, device(2));
        devices.resize(128 + tail, device(3));
        let colors = Colors::new(&devices, 4, 0, 0).unwrap();
        assert_eq!(&*colors.order, &[0, 2, 3, 4, 1]);
        let first = &colors.color_sizes[0];
        assert_eq!(first.devices, 96 + tail);
        assert!(!first.parallel(1));
        assert_eq!(first.parallel(20), tail == 32);
        assert!(!colors.color_sizes[1].parallel(20));
    }
}

#[test]
fn fused_colors_wait_for_all_public_writers_within_each_pair() {
    // Each second-color batch shares flow and JR with one predecessor,
    // projected charge and JQ with the other. Repeated slots count once.
    let mut devices = Vec::new();
    for id in 0..8 {
        let row = id % 2;
        let charge = row ^ ((id / 2) % 2);
        let device = Arc::new(InstanceSlots {
            rows: Arc::from([row]),
            charge_rows: vec![Node(charge)],
            static_slots: vec![(0, row)],
            charge_slots: vec![(0, charge)],
            columns: vec![row],
        });
        devices.resize(devices.len() + 64, device);
    }
    let colors = Colors::new(&devices, 2, 2, 2).unwrap();
    assert_eq!(colors.color_sizes.len(), 4);
    for first in [0, 4] {
        assert!(!colors.color_sizes[first / 2].fused_with_previous);
        assert!(colors.color_sizes[first / 2 + 1].fused_with_previous);
        for id in first..first + 2 {
            assert_eq!(colors.batches[id].followers, [first + 2, first + 3]);
            assert_eq!(colors.batches[id + 2].predecessors, 2);
        }
    }
}

#[test]
fn endpoint_tape_preserves_color_order_and_per_batch_charge_rounding() -> Result<()> {
    const COUNT: usize = 9 * 64 + 7;
    const N: usize = COUNT + 300;
    let devices: Vec<_> = (0..COUNT)
        .map(|i| {
            // A shared rail, a chain of public writers (colors alternate),
            // and a single writer. Include a short final job and stripe.
            let batch = i / 64;
            let rows = [0, batch + 1, batch + 2, i + 300];
            Arc::new(InstanceSlots {
                rows: rows.into(),
                charge_rows: rows.map(Node).into(),
                static_slots: vec![],
                charge_slots: vec![],
                columns: vec![],
            })
        })
        .collect();
    let colors = Colors::new(&devices, N, 0, 0).unwrap();
    assert_ne!(colors.order[1], 1);
    let plan = colors.endpoint.as_ref().unwrap();
    let f: Vec<_> = (0..plan.len)
        .map(|i| [1e16, -0., -1e16, 1., -3.][i % 5])
        .collect();
    let q: Vec<_> = f.iter().copied().rev().collect();
    let request = DeviceEvaluation {
        trial: None,
        latent: false,
        x: &[],
        t: 0.,
        flags: abi::ANALYSIS_TRAN,
        gmin: 0.,
        mode: EvalMode::SAMPLE,
        need_jacobian: false,
        tangent_source: TangentSource::Newton,
        affine_stamp: false,
        combined: None,
    };
    let run = |workers: Option<usize>| -> Result<_> {
        let mut fields = [[0.; N]; 5];
        let [flow, lim, scale, charge, qlim] = &mut fields;
        let mut dst = Buffers {
            seeded: false,
            corrections: &Corrections::default(),
            flow,
            lim,
            scale,
            charge,
            qlim,
            jr: &mut [],
            jq: &mut [],
        };
        if let Some(workers) = workers {
            for d in &devices {
                for &r in &*d.rows {
                    dst.flow[r] = f64::NAN;
                    dst.scale[r] = f64::NAN;
                    dst.charge[r] = f64::NAN;
                }
            }
            plan.run(&f, &q, dst, workers)?;
        } else {
            colors.scalar_order(&mut dst, &request, |range, local, dst| {
                for (&r, i) in devices[range].iter().flat_map(|d| d.rows.iter()).zip(local) {
                    dst.flow[r] += f[i];
                    dst.scale[r] += f[i].abs();
                    dst.charge[r] += q[i];
                }
            });
        }
        Ok(fields
            .as_flattened()
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>())
    };
    let reference = run(None)?;
    for workers in [1, 4, 8, 20] {
        assert_eq!(run(Some(workers))?, reference);
    }
    Ok(())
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
    let projected = Colors::new(&vec![device.clone(); MIN_PARALLEL_DEVICES], 3, 0, 0).unwrap();
    assert!(projected.endpoint.is_none());
    let colors = Colors::new(&[device], 3, 0, 0).unwrap();
    let plan = &colors.batches[0];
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
    let first = indexed(&colors.batches[0].sources[0]);
    let tail = &colors.batches[1];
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
fn sequential_jacobians_match_indexed_calls_for_62_entries() {
    // Same shape as BSIM4: every descriptor is present, some are reactive,
    // and several share a destination.
    const N: usize = 62;
    let reactive = |i: usize| i % 3 != 1;
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([0]),
        charge_rows: vec![Node(0)],
        static_slots: (0..N).map(|i| (i, i % 7)).collect(),
        charge_slots: (0..N)
            .filter(|&i| reactive(i))
            .map(|i| (i, i % 5))
            .collect(),
        columns: vec![0],
    });
    let mut colors = Colors::new(&[device], 1, 7, 5).unwrap();
    let plan = &mut colors.batches[0];
    let JacobianSources::Sequential(range, keys) = &plan.sources[0] else {
        panic!("expected consecutive descriptors");
    };
    assert_eq!(*range, 0..N);
    let indexed = JacobianSources::Indexed(keys.clone());
    // Mix magnitudes and signed zeros so reordering would change the sums.
    // A resistive entry has a NaN charge, which must never be read.
    let jr: Vec<_> = (0..N)
        .map(|i| [-0., 1e16, 1., -1e16, 3e-9][i % 5])
        .collect();
    let jq: Vec<_> = (0..N)
        .map(|i| {
            if reactive(i) {
                [-0., 1e-3, 7e15][i % 4 % 3]
            } else {
                f64::NAN
            }
        })
        .collect();
    let mut out = zams_osdi::InstanceEvalOutput {
        scatter: &Default::default(),
        f: &[-0.],
        q: &[1.],
        jr: &jr,
        jq: &jq,
        lim_rhs_resist: &[0.],
        lim_rhs_react: &[0.],
        limited: false,
        bound_step: None,
    };
    let run = |plan: &BatchPlan, out: &zams_osdi::InstanceEvalOutput<'_>, combined| {
        let mut calls = Vec::new();
        plan.scatter_device(0, out, true, combined, false, &mut |f, dst, v| {
            calls.push((f as usize, dst, v.map(f64::to_bits)));
        });
        calls
    };
    let cases = [
        (true, None),
        (true, Some(2.5)),
        (true, Some(-0.)),
        (false, Some(2.5)),
    ];
    let mut results = Vec::new();
    for (split, combined) in cases {
        out.jq = if split { &jq } else { &[] };
        results.push(run(plan, &out, combined));
    }
    plan.sources[0] = indexed;
    for ((split, combined), got) in cases.into_iter().zip(results) {
        out.jq = if split { &jq } else { &[] };
        assert_eq!(got, run(plan, &out, combined), "{split} {combined:?}");
        let charges = if combined.is_none() { plan.jq.len() } else { 0 };
        assert_eq!(got.len(), 2 + N + charges);
    }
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
    let plan = &colors.batches[0];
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
        plan.scatter_device(0, out, true, combined, false, &mut |f, _, v| {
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
    let plan = &colors.batches[0];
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
    plan.scatter_device(0, &out, true, None, false, &mut |f, dst, v| {
        let slot = &mut sums[f as usize][(dst & !FIRST) as usize];
        for (sum, x) in slot.iter_mut().zip(v) {
            *sum += x;
        }
    });
    plan.copy_charge(0, &[Stamp(Some(out))], &mut local);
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
    let plan = &colors.batches[0];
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
            jac,
            jac.then_some(2.),
            false,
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
    let colors = Colors::new(&devices, 6, 6, 6).unwrap();
    let mut workspace = colors.workspace();
    let map = zams_osdi::ScatterMap::default();
    let stamps: Vec<_> = std::iter::repeat_with(|| {
        Stamp(Some(zams_osdi::InstanceEvalOutput {
            scatter: &map,
            f: &[-0.; 2],
            q: &[-0.; 2],
            jr: &[-0.; 2],
            jq: &[-0.; 2],
            lim_rhs_resist: &[-0.; 2],
            lim_rhs_react: &[-0.; 2],
            limited: false,
            bound_step: None,
        }))
    })
    .take(16)
    .collect();
    let mut jobs = [EvalStamps {
        stamps,
        counts: (0, 0),
    }];
    for output in &mut workspace.outputs {
        output.counts = (9, 3);
    }
    let request = DeviceEvaluation {
        trial: None,
        latent: false,
        x: &[],
        t: 0.,
        flags: abi::ANALYSIS_TRAN | abi::ENABLE_LIM,
        gmin: 0.,
        mode: EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        },
        need_jacobian: true,
        tangent_source: TangentSource::Newton,
        affine_stamp: false,
        combined: None,
    };
    let mut fields = [[f64::NAN; 6]; 7];
    let corrections = Corrections::default();
    let [flow, lim, scale, charge, qlim, jr, jq] = &mut fields;
    let dst = colors.targets(
        Buffers {
            seeded: false,
            corrections: &corrections,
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
    for (plan, tile) in colors.batches.iter().zip(&mut workspace.tiles) {
        let batch = tile.0.get_mut().unwrap();
        batch.sums.fill([f64::NAN; 3]);
        let mut local = [f64::NAN; 32];
        plan.copy_charge(0, &jobs[0].stamps, &mut local);
        plan.scatter(batch, &jobs, &dst, &request);
        assert!(local.iter().all(|x| x.to_bits() == (-0_f64).to_bits()));
        assert!(batch.sums.iter().all(|sum| sum[0].to_bits() == 0));
    }
    let (_, _, hits, checked) = colors.merge_private(&mut workspace, &dst, &request, &corrections);
    assert!(!corrections.any());
    assert_eq!((hits, checked), (45, 15));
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
        trial: Some(&state),
        latent: true,
        combined: Some(2.),
        ..request
    };
    jobs[0].stamps[0].0 = None;
    let [flow, lim, scale, charge, qlim, jr, jq] = &mut fields;
    jq.fill(f64::NAN);
    let dst = colors.targets(
        Buffers {
            seeded: false,
            corrections: &corrections,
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
    for (i, (plan, tile)) in colors.batches.iter().zip(&mut workspace.tiles).enumerate() {
        // Cancel the shared charge correction across batches and the
        // public current correction within each batch.
        let out = jobs[0].stamps[1].0.as_mut().unwrap();
        out.lim_rhs_react = match i {
            0 => &[1., 0.],
            1 => &[-1., 0.],
            _ => &[0., 0.],
        };
        out.lim_rhs_resist = &[0., 2.];
        jobs[0].stamps[2].0.as_mut().unwrap().lim_rhs_resist = &[0., -2.];
        let batch = tile.0.get_mut().unwrap();
        batch.sums.fill([f64::NAN; 3]);
        let mut local = [42.; 32];
        plan.copy_charge(0, &jobs[0].stamps, &mut local);
        assert_eq!(local[..2], [42.; 2]);
        assert!(local[2..].iter().all(|x| x.to_bits() == (-0_f64).to_bits()));
        plan.scatter(batch, &jobs, &dst, &request);
    }
    let (_, _, hits, checked) = colors.merge_private(&mut workspace, &dst, &request, &corrections);
    assert!(!corrections.any());
    assert_eq!((hits, checked), (45, 15));
    assert!(fields[..6].iter().flatten().all(|x| x.to_bits() == 0));
    assert!(fields[6].iter().all(|x| x.is_nan()));
}

#[test]
fn evaluation_jobs_are_independent_of_reduction_batches() {
    let device = Arc::new(InstanceSlots {
        rows: Arc::from([0]),
        charge_rows: vec![GROUND],
        static_slots: vec![],
        charge_slots: vec![],
        columns: vec![],
    });
    let colors = Colors::new(&vec![device; 1415], 1, 0, 0).unwrap();
    let workspace = colors.workspace();
    assert_eq!(workspace.tiles.len(), 23);
    assert_eq!(workspace.outputs.len(), 89);
    assert_eq!(workspace.outputs.last().unwrap().stamps.capacity(), 7);
}

#[test]
fn stamp_storage_is_bounded_by_one_tile_except_for_deferred_colors() {
    // Even deferred colors use just one output per device, including
    // the final three-device callback.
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
    let workspace = colors.workspace();
    assert_eq!(workspace.tiles.len(), 9);
    assert_eq!(workspace.outputs.len(), 33);
    assert_eq!(workspace.outputs.last().unwrap().stamps.capacity(), 3);
    assert_eq!(
        workspace
            .outputs
            .iter()
            .map(|c| c.stamps.capacity())
            .sum::<usize>(),
        devices.len()
    );
    assert!(!std::mem::needs_drop::<Stamp<'_>>());
    assert_eq!(std::mem::align_of::<AlignedTile>(), 64);
    assert_eq!(
        std::mem::size_of::<Stamp<'_>>(),
        std::mem::size_of::<zams_osdi::InstanceEvalOutput<'_>>()
    );
    for tile in &workspace.tiles {
        assert_eq!(std::ptr::from_ref(tile).align_offset(64), 0);
    }
    for output in &workspace.outputs {
        assert!(output.stamps.capacity() <= EVAL_DEVICES);
        assert_eq!(output.stamps.as_ptr().align_offset(64), 0);
        assert_eq!(std::ptr::from_ref(output).align_offset(64), 0);
    }
}
