//! Five-row execution tape. The native callback still owns its 16 lanes
//! (including finger replay). Consume each borrowed result into a four-lane
//! tile, separating the forward multipliers from the later recovery stream.
//! The reduced and endpoint tapes publish shared rows only after the entire
//! evaluation succeeds, in the original order for each destination.
use super::*;

const MICRO: usize = 4;
const IDENTITY: [u8; 5] = [0, 1, 2, 3, 4];
pub(super) const BSIM_ENTRIES: usize = 62;

// Each byte addresses one of at most 90 augmented entries. The high bit
// denotes a grounded descriptor. Route those writes into the unused tail
// of the work array, never observed by factorization.
#[derive(Debug, PartialEq, Eq)]
#[repr(C, align(64))]
pub(super) struct Op {
    // A residual needs just the first cache line.
    gather: [u32; 9],
    rows: [u8; 9],
    width: u8,
    private_tail: bool,
    fixed: bool,
    dest: [u8; BSIM_ENTRIES],
    grounded: u64,
}

const _: () = assert!(std::mem::size_of::<Op>() == 128);

impl Op {
    pub(super) fn compile(layout: &Layout, rows: &[usize], gather: &[u32]) -> Self {
        let width = rows.len() + 1;
        debug_assert!((7..=10).contains(&width));
        let mut op = Self {
            dest: std::array::from_fn(|i| 128 | (96 + (i as u8 & 31))),
            grounded: (1 << BSIM_ENTRIES) - 1,
            rows: [0; 9],
            gather: [0; 9],
            width: width as u8,
            private_tail: rows.ends_with(&[0, 1, 2, 3, 4]),
            fixed: layout.entries.len() == BSIM_ENTRIES,
        };
        op.gather[..rows.len()].copy_from_slice(gather);
        for (r, &row) in op.rows.iter_mut().zip(rows) {
            *r = row as u8;
        }
        if op.fixed {
            for &entry in &layout.active_entries {
                let (r, c, _) = layout.entries[entry];
                op.grounded &= !(1 << entry);
                op.dest[entry] = (rows[r as usize] * width + rows[c as usize]) as u8;
            }
        }
        op
    }

    pub(super) fn direct(&self) -> bool {
        self.fixed
    }

    #[inline]
    pub(super) fn binding(&self) -> &[u32] {
        &self.gather[..self.width as usize - 1]
    }

    // Refresh the physical slopes once, before choosing replay or refactor.
    // The old factors are usable only at the same passive revision and k.
    #[inline]
    fn prepare_jacobian(
        &self,
        block: &PrivateMatrix<'_>,
        k: f64,
        out: &ReducedValues<'_>,
        slot: &ReducedOutput,
        slopes: &mut DeviceSlopes,
        bits: u32,
    ) -> bool {
        if block.unchanged_jacobian(bits, k, slot) {
            slopes.prepare(out, false);
            return true;
        }
        let cached = slot
            .cache
            .as_ref()
            .is_some_and(|c| c.reuse == Reuse::Matrix);
        let ReducedValues::Active(a) = out else {
            return cached;
        };
        // A separate tangent cache can request replay even on a mismatch.
        // Leave its physical stamp intact, just as on the general path.
        if !self.fixed || cached {
            let same = block.matches_active(k, out, slot, slopes);
            if same {
                slopes.prepare(out, false);
            }
            return same || cached;
        }
        let compare = block.current(k, slot) && slopes.combined.len() == BSIM_ENTRIES;
        slopes.prepare(out, false);
        self.refresh(k, a, &mut slopes.combined, compare)
    }

    fn refresh(
        &self,
        k: f64,
        a: &zams_osdi::InstanceEvalOutput<'_>,
        dst: &mut [f64],
        compare: bool,
    ) -> bool {
        let jr = &a.jr[..BSIM_ENTRIES];
        let jq = &a.jq[..BSIM_ENTRIES];
        let dst = &mut dst[..BSIM_ENTRIES];
        if compare {
            let mut diff = 0;
            for i in 0..BSIM_ENTRIES {
                let v = (jr[i] + k * jq[i]).to_bits();
                let active = u64::from(self.dest[i] >> 7).wrapping_sub(1);
                diff |= (v ^ dst[i].to_bits()) & active;
                dst[i] = f64::from_bits(v & active);
            }
            return diff == 0;
        }
        // On a new weight the previous vector is dead. Keep the two input
        // streams contiguous and clear only the grounded entries afterwards.
        for i in 0..BSIM_ENTRIES {
            dst[i] = jr[i] + k * jq[i];
        }
        let mut mask = self.grounded;
        while mask != 0 {
            dst[mask.trailing_zeros() as usize] = 0.;
            mask &= mask - 1;
        }
        false
    }

    #[inline]
    fn rhs(
        &self,
        block: &PrivateMatrix<'_>,
        k: f64,
        out: &ReducedValues<'_>,
        correction: &mut bool,
        rhs: &mut [f64; 16],
    ) {
        let sources: &[f64; 5] = block.sources.try_into().unwrap();
        // With finite x and positive-zero RC only a -0 source can change
        // bits when subtracting the five signed zeros.
        if block.zero_rc && sources.iter().all(|v| v.to_bits() != (-0_f64).to_bits()) {
            rhs[..5].copy_from_slice(sources);
        } else {
            let x: &[f64; 5] = block.x.try_into().unwrap();
            for ((dst, &s), row) in rhs.iter_mut().zip(sources).zip(block.rc.as_chunks::<5>().0) {
                let mut v = s;
                for (a, x) in row.iter().zip(x) {
                    v -= a * x;
                }
                *dst = v;
            }
        }
        let n = self.width as usize - 1;
        let rows = &self.rows[..n];
        if let ReducedValues::Active(a) = out {
            // Limiter correction is nonzero if any magnitude bit is set.
            // Both signed zeros compare equal. Keep both subtractions.
            let mut flags = 0;
            let f = &a.f[..n];
            let q = &a.q[..n];
            let lr = &a.lim_rhs_resist[..n];
            let lq = &a.lim_rhs_react[..n];
            let mut delta = |i: usize| {
                flags |= lr[i].to_bits() | lq[i].to_bits();
                (lr[i] - f[i]) + k * (lq[i] - q[i])
            };
            if self.private_tail {
                for (i, &row) in rows[..n - 5].iter().enumerate() {
                    rhs[(row & 15) as usize] += delta(i);
                }
                for (i, dst) in rhs[..5].iter_mut().enumerate() {
                    *dst += delta(n - 5 + i);
                }
            } else {
                for (i, &row) in rows.iter().enumerate() {
                    rhs[(row & 15) as usize] += delta(i);
                }
            }
            *correction = flags << 1 != 0;
        } else {
            *correction = false;
            for (i, &row) in rows.iter().enumerate() {
                rhs[(row & 15) as usize] += out.delta_rhs(i, k);
            }
        }
    }
}

// A residual revisits only the lower columns and the two short RHS vectors.
#[derive(Default)]
#[repr(C, align(64))]
struct Forward {
    // Read the replay guard with the first multipliers.
    width: u8,
    pivots: [u8; 5],
    columns: [f64; 30],
}

// All four widths have the same column starts. The last column holds
// only boundary multipliers. A short device ignores the unused suffix.
const LOWER: [usize; 5] = [0, 8, 15, 21, 26];

#[derive(Default)]
struct Recovery {
    rhs: [f64; 5],
    boundary: [[f64; 5]; 4],
    order: [u8; 5],
}

// Keep one lane's five-coefficient boundary columns together for the
// gather, then take the same triangular coefficient from four devices at
// once. This vectorizes divisions across devices without using reciprocals
// or changing the order of subtractions within any row.
const UPPER: [usize; 5] = [0, 5, 9, 12, 14];

#[derive(Default)]
#[repr(C, align(64))]
struct Micro {
    upper: [[f64; MICRO]; 15],
    back: [Recovery; MICRO],
    forward: [Forward; MICRO],
}

const _: () = assert!(REDUCED_CHUNK.is_multiple_of(MICRO) && std::mem::size_of::<Micro>() <= 3072);

#[derive(Default)]
pub(super) struct Batch {
    tiles: [Micro; REDUCED_CHUNK / MICRO],
}

impl Recovery {
    #[inline(always)]
    fn gather(&self, pins: &FivePins, red: &[f64]) -> [f64; 5] {
        let mut rhs = self.rhs;
        for (&pin, column) in pins.rows[..pins.len as usize].iter().zip(&self.boundary) {
            let x = red[pin as usize];
            for i in 0..5 {
                rhs[i] -= column[i] * x;
            }
        }
        rhs
    }

    #[inline]
    fn store(&self, x: [f64; 5], dst: &mut [f64; 5]) {
        if self.order == IDENTITY {
            *dst = x;
        } else {
            for (&j, v) in self.order.iter().zip(x) {
                dst[j as usize] = v;
            }
        }
    }
}

impl Micro {
    #[inline(always)]
    fn solve<const N: usize>(
        &self,
        first: usize,
        pins: &[FivePins],
        red: &[f64],
        blocks: &mut [[f64; 5]],
    ) -> Result<()> {
        let lanes = &self.back[first..first + N];
        let mut x = [[0.; N]; 5];
        for (j, (back, pins)) in lanes.iter().zip(&pins[..N]).enumerate() {
            for (row, v) in x.iter_mut().zip(back.gather(pins, red)) {
                row[j] = v;
            }
        }
        // Keep the row number constant even when LLVM inlines this into
        // the much larger mixed-bank recovery loop.
        #[inline(always)]
        fn solve_row<const N: usize>(
            upper: &[[f64; MICRO]; 15],
            x: &mut [[f64; N]; 5],
            first: usize,
            i: usize,
        ) {
            let diagonal = UPPER[i];
            for c in i + 1..5 {
                let u = &upper[diagonal + c - i];
                for j in 0..N {
                    x[i][j] -= u[first + j] * x[c][j];
                }
            }
            for j in 0..N {
                x[i][j] /= upper[diagonal][first + j];
            }
        }
        solve_row(&self.upper, &mut x, first, 4);
        solve_row(&self.upper, &mut x, first, 3);
        solve_row(&self.upper, &mut x, first, 2);
        solve_row(&self.upper, &mut x, first, 1);
        solve_row(&self.upper, &mut x, first, 0);
        if !all_finite(x.as_flattened()) {
            return Err(error("nonfinite private OSDI correction"));
        }
        for (j, (back, dst)) in lanes.iter().zip(&mut blocks[..N]).enumerate() {
            back.store(std::array::from_fn(|i| x[i][j]), dst);
        }
        Ok(())
    }
}

pub(super) fn expand(
    batches: &[Batch],
    first: usize,
    pins: &[FivePins],
    red: &[f64],
    blocks: &mut [[f64; 5]],
) -> Result<()> {
    let mut i = 0;
    while i < blocks.len() {
        let d = first + i;
        let tile = &batches[d / REDUCED_CHUNK].tiles[d % REDUCED_CHUNK / MICRO];
        if d.is_multiple_of(MICRO) && blocks.len() - i >= MICRO {
            tile.solve::<MICRO>(0, &pins[i..], red, &mut blocks[i..])?;
            i += MICRO;
        } else {
            tile.solve::<1>(d % MICRO, &pins[i..], red, &mut blocks[i..])?;
            i += 1;
        }
    }
    Ok(())
}

// A diagonal that wins both searches is exactly the scalar rook pivot,
// including ties. Certify the rank checks from those five pivots below
// instead of scanning the entire private block before the first division.
#[inline(always)]
fn diagonal<const W: usize>(a: &mut [f64; 128]) -> bool {
    #[inline(always)]
    fn step<const W: usize>(a: &mut [f64; 128], p: usize) -> bool {
        let d = a[p * W + p];
        let mut ok = d.abs() > 0.;
        for j in p + 1..5 {
            ok &= (a[j * W + p].abs() <= d.abs()) & (a[p * W + j].abs() <= d.abs());
        }
        if !ok {
            return false;
        }
        for i in p + 1..W - 1 {
            let m = a[i * W + p] / d;
            a[i * W + p] = m;
            for j in p + 1..W {
                a[i * W + j] -= m * a[p * W + j];
            }
        }
        true
    }
    if !(step::<W>(a, 0)
        && step::<W>(a, 1)
        && step::<W>(a, 2)
        && step::<W>(a, 3)
        && step::<W>(a, 4))
    {
        return false;
    }

    // Each private multiplier has magnitude <= 1. Undoing one update
    // adds at most the magnitude of its pivot, plus rounding. Thus an
    // original entry is bounded by five pivot magnitudes plus rounding.
    // Allow 8x the largest (with a normal floor), then the same 4x per
    // update for the rook cancellation bounds. Extreme scales and close
    // calls always rebuild the original matrix for checked elimination.
    let mut largest = 1e-200_f64;
    let mut smallest = f64::INFINITY;
    for i in 0..5 {
        let pivot = a[i * W + i].abs();
        largest = largest.max(pivot);
        smallest = smallest.min(pivot);
    }
    largest <= 1e199 && smallest > (8. * 256. * crate::linear::rank_threshold(5)) * largest
}

#[cold]
fn rook(local: &mut [f64], width: usize) -> Result<([u8; 5], [u8; 5])> {
    let mut bounds = [0.; 25];
    for i in 0..5 {
        for j in 0..5 {
            bounds[i * 5 + j] = local[width * i + j].abs();
        }
    }
    let mut order = IDENTITY;
    let mut pivots = IDENTITY;
    for (p, pivot) in pivots.iter_mut().enumerate() {
        *pivot = ReducedOutput::rook_step(local, &mut bounds, &mut order, width, 5, p)?;
    }
    Ok((pivots, order))
}

pub(super) struct Worker<'a> {
    pub(super) ops: &'a [Op],
    pub(super) batch: &'a mut Batch,
    pub(super) values: &'a mut scatter::FiveTile,
}

struct Lane<'a> {
    op: &'a Op,
    back: &'a mut Recovery,
    upper: &'a mut [[f64; MICRO]; 15],
    lane: usize,
    forward: &'a mut Forward,
    terminal: &'a mut [f64; 4],
    matrix: &'a mut [f64; 16],
}

impl Worker<'_> {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn assemble(
        &mut self,
        j: usize,
        block: &PrivateMatrix<'_>,
        rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        slot: &mut ReducedOutput,
        slopes: &mut DeviceSlopes,
        bits: u32,
        jacobian: bool,
    ) -> Result<bool> {
        let op = &self.ops[j];
        let replay = !jacobian || op.prepare_jacobian(block, k, out, slot, slopes, bits);
        if jacobian && bits & abi::RET_DORMANT_EXACT != 0 {
            if block.active_reuse(k, out, slot, replay) == Reuse::MatrixAndRhs {
                return Ok(true);
            }
        } else {
            slot.active_rhs.clear();
        }
        let tile = &mut self.batch.tiles[j / MICRO];
        let lane = Lane {
            op,
            back: &mut tile.back[j % MICRO],
            upper: &mut tile.upper,
            lane: j % MICRO,
            forward: &mut tile.forward[j % MICRO],
            terminal: &mut self.values.rhs[j],
            matrix: &mut self.values.jac[j],
        };
        let mut rhs = [0.; 16];
        lane.op
            .rhs(block, k, out, &mut slot.limit_correction, &mut rhs);
        slot.private_norm = rhs[..5].iter().fold(0_f64, |m, v| m.max(v.abs()));
        if replay {
            lane.replay(&mut rhs)?;
            return Ok(true);
        }
        slot.active_revision = 0;
        match lane.op.width {
            7 => lane.factor::<7>(block, rows, k, out, slopes, &rhs),
            8 => lane.factor::<8>(block, rows, k, out, slopes, &rhs),
            9 => lane.factor::<9>(block, rows, k, out, slopes, &rhs),
            _ => lane.factor::<10>(block, rows, k, out, slopes, &rhs),
        }?;
        if matches!(out, ReducedValues::Active(_)) {
            slot.last_k_bits = k.to_bits();
            slot.active_revision = block.revision;
        }
        Ok(false)
    }
}

impl Lane<'_> {
    #[inline]
    fn replay(self, rhs: &mut [f64; 16]) -> Result<()> {
        if self.forward.width != self.op.width {
            return Err(error("missing frozen private OSDI factors"));
        }
        let n = self.op.width as usize - 1;
        // All real rows use the same five subtractions. Padding rows are
        // never pivots and are neither validated nor published.
        let mut step = |p: usize| {
            let v = rhs[p];
            for i in p + 1..9 {
                rhs[i] -= self.forward.columns[LOWER[p] + i - p - 1] * v;
            }
        };
        if self.forward.pivots == IDENTITY {
            step(0);
            step(1);
            step(2);
            step(3);
            step(4);
        } else {
            for (p, &pivot) in self.forward.pivots.iter().enumerate() {
                rhs.swap(p, pivot as usize);
                let v = rhs[p];
                for i in p + 1..n {
                    rhs[i] -= self.forward.columns[LOWER[p] + i - p - 1] * v;
                }
            }
        }
        if !all_finite(&rhs[..9]) && !all_finite(&rhs[..n]) {
            return Err(error("nonfinite private OSDI Schur update"));
        }
        self.back.rhs.copy_from_slice(&rhs[..5]);
        self.terminal.copy_from_slice(&rhs[5..9]);
        Ok(())
    }

    // Keep the four constant-stride kernels out of the residual loop.
    #[inline(never)]
    fn factor<const W: usize>(
        self,
        block: &PrivateMatrix<'_>,
        rows: &[usize],
        k: f64,
        out: &ReducedValues<'_>,
        slopes: &mut DeviceSlopes,
        rhs: &[f64; 16],
    ) -> Result<()> {
        let n = W - 1;
        let seed = |a: &mut [f64; 128], slopes: &mut DeviceSlopes| {
            if !block.zero_rc {
                for (i, row) in block.rc.as_chunks::<5>().0.iter().enumerate() {
                    a[i * W..i * W + 5].copy_from_slice(row);
                }
            }
            for i in 0..n {
                a[i * W + n] = rhs[i];
            }
            if self.op.fixed && matches!(out, ReducedValues::Active(_)) {
                // Both the diagonal attempt and a rook retry consume the
                // same rounded slopes. Tied entries must add in loader order.
                let combined = &slopes.combined[..BSIM_ENTRIES];
                for (&dst, &v) in self.op.dest.iter().zip(combined) {
                    a[(dst & 127) as usize] += v;
                }
            } else {
                block.add_jacobian(rows, k, out, a, slopes);
            }
        };
        let mut a = [0.; 128];
        seed(&mut a, slopes);
        let (pivots, order) = if diagonal::<W>(&mut a) {
            (IDENTITY, IDENTITY)
        } else {
            // Rebuild from the immutable callback, including duplicate
            // descriptors. Never resume from a partially eliminated row.
            a.fill(0.);
            seed(&mut a, slopes);
            rook(&mut a[..n * W], W)?
        };
        if !all_finite(&a[..n * W]) {
            return Err(error("nonfinite private OSDI Schur update"));
        }
        self.forward.pivots = pivots;
        self.forward.width = W as u8;
        self.back.order = order;
        for i in 0..5 {
            self.back.rhs[i] = a[i * W + n];
            for j in i..5 {
                self.upper[UPPER[i] + j - i][self.lane] = a[i * W + j];
            }
            for j in i + 1..n {
                self.forward.columns[LOWER[i] + j - i - 1] = a[j * W + i];
            }
            for j in 5..n {
                self.back.boundary[j - 5][i] = a[i * W + j];
            }
        }
        for i in 5..n {
            self.terminal[i - 5] = a[i * W + n];
            let j = (i - 5) * 4;
            self.matrix[j..j + n - 5].copy_from_slice(&a[i * W + 5..i * W + n]);
        }
        Ok(())
    }
}

impl Worker<'_> {
    // Consume V1's borrowed outputs and VX predictions at emission.
    // A private pivot failure must still let later callbacks run because
    // a fatal model error takes precedence over a Newton retry.
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    pub(super) fn native(
        &mut self,
        step: &ReducedStep<'_>,
        request: &DeviceEvaluation<'_>,
        batch: &mut [OsdiArena],
        private: &[Option<PrivateStep<'_>>],
        passives: &PassiveChunk,
        same_reference: bool,
        lane_bits: &mut [u32; REDUCED_CHUNK],
        strict: &mut [Option<StrictDevice>],
        history: Option<&mut ProbeBatch>,
        vx: Option<&mut [vx::Lane]>,
        hits: &mut u64,
        dst: &mut [ReducedOutput],
        jac: &mut [DeviceSlopes],
        summary: &mut ReducedSummary,
    ) -> Result<()> {
        let ops = self.ops;
        let binding = |j: usize| ops[j].binding();
        let jacobian = request.need_jacobian;
        let bypass = request.flags & (abi::EVAL_BYPASS_AX | abi::EVAL_BYPASS_MX) != 0;
        let mut assembly = Ok(());
        let mut emit = |j: usize,
                        out: zams_osdi::InstanceEvalOutput<'_>,
                        bits,
                        stamp: vx::Stamp| {
            lane_bits[j] = bits;
            let slot = &mut dst[j];
            let native =
                jacobian && bypass && !out.limited && matches!(stamp, vx::Stamp::Native(_));
            let bits = if jacobian && stamp.record(slot) && slot.last_k_bits == step.k.to_bits() {
                abi::RET_UNCHANGED_JAC
            } else if native
                && slot.native_jac
                && same_reference
                && slot.last_k_bits == step.k.to_bits()
            {
                bits
            } else {
                0
            };
            if jacobian {
                slot.native_jac = native;
                slot.cache = None;
            } else if let Some(cache) = slot.cache.as_mut().filter(|c| c.anchor.is_none()) {
                cache.rhs.clear();
                cache.reuse = Reuse::Matrix;
            } else {
                slot.cache = None;
            }
            slot.limited = out.limited;
            slot.bound_step = out.bound_step;
            let value = ReducedValues::Active(out);
            if assembly.is_ok() {
                // The packed pass already validated every 5x5 block.
                let b = private[j].as_ref().unwrap();
                let zero_rc = passives.zero_rc & (1 << j) != 0;
                let block = PrivateMatrix {
                    x: b.x,
                    sources: b.sources,
                    zero_rc,
                    rc: if zero_rc {
                        &[0.; 25]
                    } else {
                        &passives.combined.as_chunks::<25>().0[j]
                    },
                    stamps: &[],
                    revision: passives.revision,
                };
                assembly = self
                    .assemble(
                        j,
                        &block,
                        &[],
                        step.k,
                        &value,
                        slot,
                        &mut jac[j],
                        bits,
                        jacobian,
                    )
                    .map(|frozen| {
                        if jacobian && frozen {
                            summary.frozen_mask |= 1 << j;
                        }
                    });
            }
            summary.include(slot);
            if let (Some(Some(device)), ReducedValues::Active(out)) = (strict.get_mut(j), &value) {
                if !jacobian {
                    device.invalidate_tangent();
                } else {
                    let pins = binding(j).iter().map(|&r| request.x[r as usize]);
                    if assembly.is_ok() {
                        device.capture_checked(pins, out, slot.limit_correction);
                    } else {
                        device.capture(pins, out);
                    }
                }
            }
        };
        if let Some(lanes) = vx {
            (*hits, summary.wakes) = vx::evaluate(lanes, batch, request, binding, history, emit)?;
        } else {
            if let Some(history) = history {
                for (j, arena) in batch.iter().enumerate() {
                    history.miss(j, arena);
                }
            }
            OsdiArena::eval_batch_with_bits(
                batch.iter_mut().enumerate(),
                request.x,
                binding,
                step.t,
                request.flags,
                step.gmin,
                request.mapped_stamp(),
                |j, out, bits| emit(j, out, bits, vx::Stamp::Native(0)),
            )
            .map_err(native_error)?;
        }
        assembly
    }
}

// The reduced driver freezes packed device rows after the ownership pass
// and owns the final copy to CSC, including any builtin device entries.
// Compile against the symbolic union, then verify every coordinate once
// before associating these offsets with a particular packed allocation.
#[derive(Debug, PartialEq, Eq)]
pub(super) struct Pattern {
    coordinates: Vec<(u32, u32)>,
    pub(super) scatter: Arc<ReducedScatter>,
}

impl Pattern {
    pub(super) fn compile(
        plan: &ReducedDevicePlan,
        core: &Core,
        red: &[Option<u32>],
    ) -> Option<Self> {
        let mut native = Vec::new();
        plan.visit_pairs(|r, c| {
            native.push((r, c));
            Some(())
        })?;
        let mut coordinates = native.clone();
        let mut include = |nodes: &[Node]| {
            for &i in nodes {
                if i != GROUND {
                    for &j in nodes {
                        if j != GROUND {
                            coordinates.push((red[i.0]?, red[j.0]?));
                        }
                    }
                }
            }
            Some(())
        };
        for d in &core.diodes {
            include(&[d.p, d.n])?;
        }
        for d in &core.devices {
            include(d.0.nodes())?;
        }
        coordinates.sort_unstable();
        coordinates.dedup();
        u32::try_from(coordinates.len()).ok()?;
        // Only the pattern was sorted. Repeated contributions still
        // appear at their original positions in the instruction stream.
        let slots: Vec<_> = native
            .iter()
            .map(|pair| coordinates.binary_search(pair).unwrap() as u32)
            .collect();
        let scatter = Arc::new(ReducedScatter::new(plan, coordinates.len(), &slots));
        Some(Self {
            coordinates,
            scatter,
        })
    }

    pub(super) fn matches(&self, matrix: &Matrix) -> bool {
        matrix.nnz() == self.coordinates.len()
            && (0..matrix.dim())
                .flat_map(|i| {
                    matrix
                        .row(i)
                        .iter()
                        .map(move |&(j, _)| (i as u32, j as u32))
                })
                .eq(self.coordinates.iter().copied())
    }
}

// Each stripe has a single writer. Partitioning must never regroup the
// additions to one entry, even for rails shared by the entire bank.
const STRIPE: usize = 128;
const WINDOW: usize = 32;
const _: () = assert!(
    REDUCED_CHUNK * 16 == 256
        && WINDOW <= 256
        && WINDOW.is_power_of_two()
        && STRIPE <= 256
        && STRIPE.is_power_of_two()
);

// Only issue jobs for touched stripes. Large extracted networks can have
// long runs of purely passive rows between two device terminals.
fn take_stripe<'a, T>(rest: &mut &'a mut [T], skip: usize) -> &'a mut [T] {
    let values = &mut std::mem::take(rest)[skip..];
    let (dst, tail) = values.split_at_mut(values.len().min(STRIPE));
    *rest = tail;
    dst
}

// A write is (tile within the window | element, destination in stripe).
// Store the header and up to fourteen writes together in one cache line.
#[derive(Debug, Default, PartialEq, Eq)]
#[repr(C, align(64))]
struct Packet {
    base: u32,
    len: u8,
    writes: [[u16; 2]; 14],
}

const _: () = assert!(std::mem::size_of::<Packet>() == 64);

impl Packet {
    fn push(stream: &mut [Vec<Self>], tiles: usize, device: usize, index: usize, dst: usize) {
        let packets = &mut stream[dst / STRIPE];
        let tile = device / REDUCED_CHUNK;
        // The last full window can overlap its predecessor. Only its new
        // lanes get instructions. One tile suffices below the window size.
        let base = if tiles < WINDOW {
            tile
        } else {
            (tile / WINDOW * WINDOW).min(tiles - WINDOW)
        };
        if packets
            .last()
            .is_none_or(|p| p.base as usize != base || p.len as usize == p.writes.len())
        {
            packets.push(Self {
                base: base.try_into().unwrap(),
                ..Self::default()
            });
        }
        let packet = packets.last_mut().unwrap();
        let src = (tile - base) * 256 + index;
        packet.writes[packet.len as usize] = [src as u16, (dst % STRIPE) as u16];
        packet.len += 1;
    }
}

#[derive(Debug, PartialEq, Eq)]
struct Stream {
    // Untouched destination count, exclusive packet end.
    ends: Vec<(usize, usize)>,
    packets: Vec<Packet>,
}

impl Stream {
    fn flatten(stripes: Vec<Vec<Packet>>) -> Self {
        let mut packets = Vec::with_capacity(stripes.iter().map(Vec::len).sum());
        let mut ends = Vec::new();
        let mut skip = 0;
        for mut stripe in stripes {
            if stripe.is_empty() {
                skip += STRIPE;
                continue;
            }
            packets.append(&mut stripe);
            ends.push((skip, packets.len()));
            skip = 0;
        }
        Self { ends, packets }
    }

    fn stripes<'a, T>(
        &'a self,
        mut dst: &'a mut [T],
    ) -> impl ExactSizeIterator<Item = (&'a [Packet], &'a mut [T])> {
        let mut start = 0;
        let ends = if dst.is_empty() { &[][..] } else { &self.ends };
        ends.iter().map(move |&(skip, end)| {
            let result = &self.packets[start..end];
            start = end;
            (result, take_stripe(&mut dst, skip))
        })
    }

    #[inline]
    fn run<T: Copy + Default>(
        packets: &[Packet],
        tiles: &[scatter::FiveTile],
        dst: &mut [T],
        add: impl Fn(&mut T, &scatter::FiveTile, u8),
    ) {
        if let Some(full) = dst.first_chunk_mut::<STRIPE>() {
            return Self::write(packets, tiles, full, add);
        }
        // Only the last stripe can be short. Pad that seed once so even
        // its shared rails use the same fixed-extent inner loop.
        let mut tail = [T::default(); STRIPE];
        tail[..dst.len()].copy_from_slice(dst);
        Self::write(packets, tiles, &mut tail, add);
        dst.copy_from_slice(&tail[..dst.len()]);
    }

    #[inline]
    fn write<T>(
        packets: &[Packet],
        tiles: &[scatter::FiveTile],
        dst: &mut [T; STRIPE],
        add: impl Fn(&mut T, &scatter::FiveTile, u8),
    ) {
        for packet in packets {
            let ops = &packet.writes[..packet.len as usize];
            let block = &tiles[packet.base as usize..];
            if block.len() >= WINDOW {
                // Both extents are proved once for all writes in the packet.
                for &[src, slot] in ops {
                    let tile = &block[(src as usize >> 8) & (WINDOW - 1)];
                    add(&mut dst[slot as usize & (STRIPE - 1)], tile, src as u8);
                }
            } else {
                // For a bank smaller than a window, push starts a new
                // packet at each tile and never emits a tile displacement.
                let tile = &block[0];
                for &[src, slot] in ops {
                    debug_assert!(src < 256);
                    add(&mut dst[slot as usize & (STRIPE - 1)], tile, src as u8);
                }
            }
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct Scatter {
    rows: Stream,
    slots: Stream,
}

impl Scatter {
    pub(super) fn compile(plan: &ReducedDevicePlan, nnz: usize, destinations: &[u32]) -> Self {
        let mut rows = Vec::new();
        let mut slots = Vec::new();
        rows.resize_with(plan.n_red.div_ceil(STRIPE), Vec::new);
        slots.resize_with(nnz.div_ceil(STRIPE), Vec::new);
        let tiles = plan.five.len().div_ceil(REDUCED_CHUNK);
        let mut targets = destinations.iter();
        for (device, pins) in plan.five.iter().enumerate() {
            let lane = device % REDUCED_CHUNK;
            for (i, &r) in pins.rows[..pins.len as usize].iter().enumerate() {
                Packet::push(&mut rows, tiles, device, 4 * lane + i, r as usize);
                for j in 0..pins.len as usize {
                    let slot = *targets.next().unwrap() as usize;
                    Packet::push(&mut slots, tiles, device, 16 * lane + 4 * i + j, slot);
                }
            }
        }
        assert!(targets.next().is_none());
        Self {
            rows: Stream::flatten(rows),
            slots: Stream::flatten(slots),
        }
    }

    pub(super) fn run(
        &self,
        tiles: &[scatter::FiveTile],
        rhs: &mut [f64],
        entries: &mut [(usize, f64)],
        workers: usize,
        dispatch: Option<&mut shadow::Dispatch>,
    ) -> Result<()> {
        enum Job<'a> {
            Rhs(&'a [Packet], &'a mut [f64]),
            Matrix(&'a [Packet], &'a mut [(usize, f64)]),
        }
        let rows = self
            .rows
            .stripes(rhs)
            .map(|(stripe, part)| Job::Rhs(stripe, part));
        let slots = self
            .slots
            .stripes(entries)
            .map(|(stripe, part)| Job::Matrix(stripe, part));
        let run = |job| {
            match job {
                Job::Rhs(stripe, part) => Stream::run(stripe, tiles, part, |dst, tile, src| {
                    *dst += tile.rhs.as_flattened()[src as usize & 63];
                }),
                Job::Matrix(stripe, part) => Stream::run(stripe, tiles, part, |dst, tile, src| {
                    let v = tile.jac.as_flattened()[src as usize];
                    // Matrix::add skips both signs of zero, even on a -0 seed.
                    let sum = dst.1 + v;
                    dst.1 = f64::from_bits(if v.to_bits() << 1 == 0 {
                        dst.1.to_bits()
                    } else {
                        sum.to_bits()
                    });
                }),
            }
            Ok(())
        };
        if let Some(dispatch) = dispatch {
            dispatch.scatter(rows.chain(slots), workers, run)
        } else if rows.len() + slots.len() > crate::linear::INLINE_JOBS {
            eval_jobs(rows, workers, &run)?;
            eval_jobs(slots, workers, run)
        } else {
            sticky_jobs(rows.chain(slots), workers, run)
        }
    }
}

// An unlimited endpoint needs F, |F| and Q, plus the unmodified local Q
// for LTE. When flow and charge share their representatives, all three
// streams have the same reduction tree. Capture F beside the existing
// flat Q image on the callback worker, then publish disjoint row ranges.
#[derive(Debug)]
pub(super) struct Endpoint {
    pub(super) len: usize,
    stripes: Vec<EndpointStripe>,
}

#[derive(Debug, Default)]
#[repr(align(64))]
struct EndpointStripe {
    skip: usize,
    // A single writer (usually a private node) needs no reduction.
    singles: Vec<[u32; 2]>,
    sources: Vec<u32>,
    sums: Vec<Sum>,
}

#[derive(Debug)]
struct Sum {
    end: u32,
    row: u8,
    first: bool,
    subtotal: bool,
}

impl Endpoint {
    // Public writers follow color order. For a shared rail we round once
    // within each batch and accumulate the subtotals in netlist order.
    pub(super) fn compile(
        n: usize,
        writes: impl Iterator<Item = (u32, usize, usize, bool)>,
    ) -> Option<Self> {
        let mut sorted = Vec::new();
        for (row, order, src, shared) in writes {
            sorted.push((row, order, u32::try_from(src).ok()?, shared));
        }
        u32::try_from(sorted.len()).ok()?;
        sorted.sort_unstable();
        let mut stripes = Vec::new();
        let mut end = 0;
        for group in sorted.chunk_by(|a, b| a.0 == b.0) {
            let (row, _, src, shared) = group[0];
            debug_assert!((row as usize) < n);
            if row as usize >= end {
                let start = row as usize / STRIPE * STRIPE;
                stripes.push(EndpointStripe {
                    skip: start - end,
                    ..Default::default()
                });
                end = start + STRIPE;
            }
            let stripe = stripes.last_mut().unwrap();
            let row = row % STRIPE as u32;
            if group.len() == 1 {
                stripe.singles.push([row, src]);
                continue;
            }
            for (i, part) in group.chunk_by(|a, b| !shared || a.1 == b.1).enumerate() {
                stripe.sources.extend(part.iter().map(|w| w.2));
                stripe.sums.push(Sum {
                    end: stripe.sources.len() as u32,
                    row: row as u8,
                    first: i == 0,
                    subtotal: shared,
                });
            }
        }
        Some(Self {
            len: sorted.len(),
            stripes,
        })
    }

    pub(super) fn run(
        &self,
        current: &[f64],
        charge: &[f64],
        dst: scatter::Buffers<'_>,
        workers: usize,
    ) -> Result<()> {
        let _scatter = crate::profiling::Stage::Scatter.enter();
        assert_eq!(current.len(), charge.len());
        let (mut flow, mut scale, mut q) = (dst.flow, dst.scale, dst.charge);
        let jobs = self.stripes.iter().map(|stripe| {
            (
                stripe,
                take_stripe(&mut flow, stripe.skip),
                take_stripe(&mut scale, stripe.skip),
                take_stripe(&mut q, stripe.skip),
            )
        });
        eval_jobs(jobs, workers, |(stripe, f, scale, q)| {
            assert!(f.len() == q.len() && f.len() == scale.len());
            for &[row, src] in &stripe.singles {
                let i = row as usize;
                let v = current[src as usize];
                f[i] = 0. + v;
                scale[i] = 0. + v.abs();
                q[i] = 0. + charge[src as usize];
            }
            let mut start = 0;
            for sum in &stripe.sums {
                let i = sum.row as usize;
                let mut values = [0.; 3];
                for &src in &stripe.sources[start..sum.end as usize] {
                    let v = current[src as usize];
                    values[0] += v;
                    values[1] += v.abs();
                    values[2] += charge[src as usize];
                }
                start = sum.end as usize;
                if sum.subtotal {
                    let seed = if sum.first {
                        [0.; 3]
                    } else {
                        [f[i], scale[i], q[i]]
                    };
                    values = std::array::from_fn(|j| seed[j] + values[j]);
                }
                [f[i], scale[i], q[i]] = values;
            }
            Ok(())
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_passive_slab_retires_factors_and_respects_signed_zero_and_generation() {
        let mut passive = PassiveChunk::default();
        let input = PrivateStep {
            x: &[1.; 5],
            sources: &[0.; 5],
            g_ii: &[0.; 25],
            c_ii: &[-0.; 25],
        };
        let block = std::iter::once((0, &input));
        assert!(!passive.prepare(block.clone(), 1, 2., true));
        let revision = passive.revision;
        assert!(passive.fixed_zero);
        assert!(passive.prepare(block.clone(), 1, 2., true));
        assert!(!passive.prepare(block, 1, -0., true));
        assert_eq!(passive.revision, revision + 1);
        assert!(passive.bind(0, &input).zero_rc);
        let changed = PrivateStep {
            g_ii: &[-0.; 25],
            ..input
        };
        let block = std::iter::once((0, &changed));
        assert!(!passive.prepare(block.clone(), 2, 2., true));
        assert!(!passive.fixed_zero);
        assert!(!passive.bind(0, &changed).zero_rc);
        assert!(!passive.prepare(block, 2, -1., true));
        assert!(passive.bind(0, &changed).zero_rc);
    }

    #[test]
    fn tape_matches_dense_factors_replay_and_partial_expansion() -> Result<()> {
        for nb in 1..=4 {
            check_tile(nb, false, BSIM_ENTRIES)?;
            check_tile(nb, true, BSIM_ENTRIES)?;
            check_tile(nb, false, BSIM_ENTRIES - 1)?;
        }
        Ok(())
    }

    fn test_layout(map: &zams_osdi::ScatterMap) -> Layout {
        Layout {
            entries: map.jacobian.iter().map(|&(i, j)| (i, j, true)).collect(),
            active_entries: map.active_jacobian_indices().collect(),
            active_columns: vec![],
            node_mapping: vec![],
            internal: vec![],
            flow_slots: vec![],
            voltage_switches: vec![],
            non_electrical_slots: vec![],
            thermal_slots: vec![],
            absolute_storage: vec![],
            names: vec![],
        }
    }

    #[test]
    fn refresh_compares_active_bits_and_keeps_cached_tangent() {
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian = vec![(0, 0); BSIM_ENTRIES];
        map.jacobian[0] = (abi::GROUND, 0);
        map.jacobian[61] = (0, abi::GROUND);
        let op = Op::compile(&test_layout(&map), &[0, 1, 2, 3, 4, 5], &[0; 6]);
        let block = PrivateMatrix {
            x: &[0.; 5],
            sources: &[0.; 5],
            rc: &[0.; 25],
            zero_rc: true,
            stamps: &[],
            revision: 1,
        };
        let mut slot = ReducedOutput {
            active_revision: 1,
            last_k_bits: 2_f64.to_bits(),
            ..Default::default()
        };
        let mut slopes = DeviceSlopes::default();
        let mut jq = [0.; BSIM_ENTRIES];
        jq[1] = -0.;
        jq[60] = 0.5;
        let mut refresh = |slot: &ReducedOutput, jr: &[f64], bits| {
            let out = ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                scatter: &map,
                f: &[0.; 6],
                q: &[0.; 6],
                jr,
                jq: &jq,
                lim_rhs_resist: &[0.; 6],
                lim_rhs_react: &[0.; 6],
                limited: false,
                bound_step: None,
            });
            let replay = op.prepare_jacobian(&block, 2., &out, slot, &mut slopes, bits);
            assert_eq!(slopes.combined[0].to_bits(), 0);
            assert_eq!(slopes.combined[61].to_bits(), 0);
            (
                replay,
                slopes.combined[1].to_bits(),
                slopes.combined[60].to_bits(),
            )
        };
        let mut jr = [0.; BSIM_ENTRIES];
        jr[0] = f64::NAN;
        jr[61] = f64::INFINITY;
        let one = 1_f64.to_bits();
        assert_eq!(refresh(&slot, &jr, 0), (false, 0, one));
        jr[61] = -1.;
        assert_eq!(refresh(&slot, &jr, 0), (true, 0, one));
        jr[1] = -0.;
        let sign = (-0_f64).to_bits();
        assert_eq!(refresh(&slot, &jr, 0), (false, sign, one));
        jr[60] = f64::EPSILON;
        assert_eq!(refresh(&slot, &jr, 0), (false, sign, one + 1));
        assert_eq!(refresh(&slot, &jr, 0), (true, sign, one + 1));

        slot.active_revision = 0;
        assert!(!refresh(&slot, &jr, abi::RET_UNCHANGED_JAC).0);
        block.prepare_tangent(&mut slot.cache, None, 0, &[], 2., std::iter::empty(), false);
        slot.cache.as_mut().unwrap().reuse = Reuse::Matrix;
        jr[60] = 4.;
        assert_eq!(refresh(&slot, &jr, 0), (true, sign, one + 1));
    }

    #[test]
    fn replay_validates_real_rows_only() {
        let op = Op::compile(
            &test_layout(&Default::default()),
            &[0, 1, 2, 3, 4, 5],
            &[0; 6],
        );
        let replay = |i: usize| {
            let mut forward = Forward {
                pivots: IDENTITY,
                width: op.width,
                ..Default::default()
            };
            forward.columns[i] = f64::NAN;
            Lane {
                op: &op,
                forward: &mut forward,
                lane: 0,
                back: &mut Recovery::default(),
                upper: &mut [[0.; MICRO]; 15],
                terminal: &mut [0.; 4],
                matrix: &mut [0.; 16],
            }
            .replay(&mut [1.; 16])
        };
        // The sixth row is the only real terminal of this short lane.
        assert!(replay(4).is_err());
        assert!(replay(5).is_ok());
    }

    fn check_tile(nb: usize, tail: bool, descriptors: usize) -> Result<()> {
        let n = 5 + nb;
        let rows: Vec<_> = if tail {
            (5..n).rev().chain(0..5).collect()
        } else {
            (0..n).rev().collect()
        };
        let gather: Vec<_> = rows.iter().map(|&r| (r + 7) as u32).collect();
        let mut map = zams_osdi::ScatterMap::default();
        // Tied descriptors, a grounded NaN and a nontrivial local permutation.
        map.jacobian = (0..59)
            .map(|i| ((i / n % n) as u32, (i % n) as u32))
            .collect();
        map.jacobian.extend([(1, 0), (abi::GROUND, 1), (1, 0)]);
        map.jacobian.truncate(descriptors);
        if tail {
            for (i, pair) in map.jacobian.iter_mut().take(5).enumerate() {
                let r = (nb + i) as u32;
                *pair = (r, r);
            }
        }
        let layout = test_layout(&map);
        let ops: Vec<_> = (0..REDUCED_CHUNK)
            .map(|_| Op::compile(&layout, &rows, &gather))
            .collect();
        assert_eq!(ops[0].binding(), gather);
        assert_eq!(ops[0].direct(), descriptors == BSIM_ENTRIES);
        let mut stamps = scatter::PrivateScatter::default();
        if !ops[0].direct() {
            for j in 0..REDUCED_CHUNK {
                stamps.bind(j, &layout, &rows);
            }
        }
        let mut batch = Batch::default();
        let mut values = scatter::FiveTile::default();
        let pins: Vec<_> = (0..REDUCED_CHUNK)
            .map(|_| FivePins {
                rows: [3, 0, 2, 1],
                len: nb as u8,
            })
            .collect();
        let red = [0.25, -0.75, 0.125, -0.];
        let mut expected = [[0.; 5]; REDUCED_CHUNK];
        for j in 0..REDUCED_CHUNK {
            let mut g: [f64; 25] = std::array::from_fn(|i| if i % 6 == 0 { 4. } else { -0. });
            if j % 2 == 1 {
                g[20] = -9.;
                g[23] = 12.;
            }
            let mut slot = ReducedOutput::default();
            let mut slopes = DeviceSlopes::default();
            let mut passive = PassiveChunk::default();
            let mut jr: [f64; 62] = std::array::from_fn(|i| (i as f64 - 27.) / 101.);
            jr[60] = f64::NAN;
            if tail {
                g.fill(0.);
                jr[..5].fill(4.);
            }
            for turn in 0..4 {
                let k = if turn == 3 { -0. } else { 1.7 };
                let input = PrivateStep {
                    x: &[0.2, -0., 0.3, -0.4, 0.5],
                    sources: &[
                        j as f64,
                        1.,
                        if j % 3 == 0 { -0. } else { 0. },
                        0.1,
                        turn as f64,
                    ],
                    g_ii: &g,
                    c_ii: if tail { &[0.; 25] } else { &[0.03125; 25] },
                };
                let mut block = passive.single(&input, k);
                block.stamps = stamps.lane(j);
                let f = [turn as f64 / 7.; 9];
                let lq = [if turn == 1 { -0. } else { 0.02 }; 9];
                let out = ReducedValues::Active(zams_osdi::InstanceEvalOutput {
                    scatter: &map,
                    f: &f[..n],
                    q: &[0.1; 9][..n],
                    jr: &jr[..descriptors],
                    jq: &[0.01; 62][..descriptors],
                    lim_rhs_resist: &[-0.; 9][..n],
                    lim_rhs_react: &lq[..n],
                    limited: false,
                    bound_step: None,
                });
                let mut worker = Worker {
                    ops: &ops,
                    batch: &mut batch,
                    values: &mut values,
                };
                let replay = worker.assemble(
                    j,
                    &block,
                    &rows,
                    k,
                    &out,
                    &mut slot,
                    &mut slopes,
                    abi::RET_DORMANT_EXACT,
                    turn != 2,
                )?;
                assert_eq!(replay, matches!(turn, 1 | 2));
                assert_eq!(slot.limit_correction, turn != 1);
                if turn == 1 {
                    assert!(worker.assemble(
                        j,
                        &block,
                        &rows,
                        k,
                        &out,
                        &mut slot,
                        &mut slopes,
                        abi::RET_DORMANT_EXACT,
                        true,
                    )?);
                }
                let mut cold = ReducedOutput::default();
                let mut reference = DeviceSlopes::default();
                block.stamps = &[];
                block.assemble_generic(&rows, k, &out, &mut cold, &mut reference, false)?;
                assert!(same_state(&slopes.combined, &reference.combined));
                assert_eq!(slot.private_norm.to_bits(), cold.private_norm.to_bits());
                for (i, row) in cold.local.chunks_exact(n + 1).skip(5).enumerate() {
                    assert_eq!(values.rhs[j][i].to_bits(), row[n].to_bits());
                    assert!(same_state(&values.jac[j][4 * i..4 * i + nb], &row[5..n]));
                }
                let pin = &pins[j].rows[..nb];
                let dst = &mut expected[j];
                match nb {
                    1 => cold.expand_five::<7>(pin, &red, dst),
                    2 => cold.expand_five::<8>(pin, &red, dst),
                    3 => cold.expand_five::<9>(pin, &red, dst),
                    _ => cold.expand_five::<10>(pin, &red, dst),
                }?;
                let mut actual = [[0.; 5]];
                expand(
                    std::slice::from_ref(&batch),
                    j,
                    &pins[j..=j],
                    &red,
                    &mut actual,
                )?;
                assert!(same_state(&actual[0], dst));
            }
        }
        let mut actual = [[0.; 5]; REDUCED_CHUNK];
        for range in [0..3, 3..REDUCED_CHUNK] {
            expand(
                std::slice::from_ref(&batch),
                range.start,
                &pins[range.clone()],
                &red,
                &mut actual[range],
            )?;
        }
        assert!(same_state(actual.as_flattened(), expected.as_flattened()));
        Ok(())
    }

    #[test]
    fn diagonal_screen_defers_uncertain_pivots_to_rook() {
        let mut a = [0.; 128];
        for i in 0..5 {
            a[11 * i] = 1.;
        }
        a[1] = -1.;
        assert!(diagonal::<10>(&mut a.clone()));
        a[10] = -1.;
        a[11] = 1. + f64::EPSILON;
        assert!(!diagonal::<10>(&mut a.clone()));
        assert!(rook(&mut a[..90], 10).is_err());
    }

    #[test]
    fn late_pivot_screen_rejects_extreme_scales_and_nonfinite_pivots() {
        for v in [0., f64::NAN, f64::INFINITY, 1e-14, 1e201] {
            let mut a = [0.; 128];
            for i in 0..5 {
                a[10 * i] = 1.;
            }
            a[40] = v;
            assert!(!diagonal::<9>(&mut a));
        }
    }

    #[test]
    fn diagonal_elimination_matches_rook_at_every_width() -> Result<()> {
        fn compare<const W: usize>() -> Result<()> {
            let len = (W - 1) * W;
            for scale in [1e-180, 1e-5, 1., 1e16, 1e185] {
                for phase in 0..13 {
                    let mut a: [f64; 128] = std::array::from_fn(|i| {
                        let r = ((i * 31 + phase * 7) % 17) as f64 - 8.;
                        scale * (r + if i % (W + 1) == 0 { 64. } else { 0. })
                    });
                    let mut reference = a;
                    assert!(diagonal::<W>(&mut a));
                    assert_eq!(rook(&mut reference[..len], W)?, (IDENTITY, IDENTITY));
                    assert!(same_state(&a[..len], &reference[..len]));
                }
            }
            Ok(())
        }
        compare::<7>()?;
        compare::<8>()?;
        compare::<9>()?;
        compare::<10>()
    }
}
