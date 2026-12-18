//! Local Schur complements of passive RC meshes and private OSDI rows after the full Newton stamp.
//! A second structural pass eliminates bounded blocks of retained voltages.
//! The topology and gather lists are shared. Only a workspace owns numerical
//! admittances, elimination records and the reduced factorization.
#![forbid(unsafe_code)]

#[path = "condense/second.rs"]
mod second;

use super::*;
use crate::linear::{
    parallel_jobs, rank_threshold, schur_warning_threshold, workers_for, NewtonPlan, ReducedPlan,
};
use crate::sparse_lu::{match_columns, CscPattern};
use std::sync::atomic::Ordering;

const MAX_INTERIOR: usize = 8;
const MAX_BOUNDARY: usize = 10;
const MIN_ELIMINATED: usize = 512;
const BLOCKS_PER_CHUNK: usize = 64;
const PAR_MIN_BLOCK_CHUNKS: usize = 4;
const RHS_BLOCKS: usize = BLOCKS_PER_CHUNK * PAR_MIN_BLOCK_CHUNKS;
const PAR_MIN_VALUES: usize = 2_048;
const VALUE_JOB: usize = 1024;
const _: () = assert!(VALUE_JOB.is_multiple_of(64));
const PAR_MIN_ROWS: usize = 512;
const RESIDUAL_TAU: f64 = 256.0 * f64::EPSILON;
const PIVOT_TAU: f64 = 1024.0 * f64::EPSILON;
const LOCAL: usize = MAX_INTERIOR + MAX_BOUNDARY + 1;
const _: () = {
    assert!(LOCAL * LOCAL == 361);
};

#[derive(Debug)]
struct Branch {
    a: usize,
    b: usize,
    g: f64,
    c: f64,
}

#[derive(Debug, PartialEq, Eq)]
enum Kind {
    Mesh,
    Dense,
}

#[derive(Debug)]
struct Block {
    kind: Kind,
    interior: Vec<usize>,
    boundary: Vec<usize>,
    branches: Vec<Branch>,
    order: Vec<usize>,
    // Local row, local column, full CSC slot. Interior precedes boundary.
    entries: Vec<(usize, usize, usize)>,
}

impl Block {
    fn local(&self, node: Node) -> usize {
        self.interior.binary_search(&node.0).unwrap_or_else(|_| {
            self.interior.len()
                + if node == GROUND {
                    self.boundary.len()
                } else {
                    self.boundary.binary_search(&node.0).unwrap()
                }
        })
    }

    fn branch(&mut self, p: Node, n: Node) -> &mut Branch {
        let (a, b) = (self.local(p), self.local(n));
        let key = (a.min(b), a.max(b));
        let i = self
            .branches
            .binary_search_by_key(&key, |e| (e.a, e.b))
            .unwrap_or_else(|i| {
                self.branches.insert(
                    i,
                    Branch {
                        a: key.0,
                        b: key.1,
                        g: 0.,
                        c: 0.,
                    },
                );
                i
            });
        &mut self.branches[i]
    }

    fn order(&mut self) {
        let mut adj = [0u32; LOCAL];
        for e in &self.branches {
            adj[e.a] |= 1 << e.b;
            adj[e.b] |= 1 << e.a;
        }
        let mut remaining = (1u32 << self.interior.len()) - 1;
        while remaining != 0 {
            let k = (0..self.interior.len())
                .filter(|i| remaining & (1 << i) != 0)
                .min_by_key(|&i| (adj[i].count_ones(), i))
                .unwrap();
            self.order.push(k);
            remaining &= !(1 << k);
            let neighbors = adj[k];
            for (j, edges) in adj.iter_mut().enumerate() {
                if neighbors & (1 << j) != 0 {
                    *edges = (*edges | neighbors) & !(1 << j) & !(1 << k);
                }
            }
        }
    }
}

// Grow a connected interior while bounding the number of retained
// neighbors. At each step prefer the smallest resulting frontier, breaking
// ties by global row. Freeze the entire frontier before choosing another
// seed so no edge can join interiors owned by different blocks.
fn grow_block(
    neighbors: &[Vec<usize>],
    eligible: &mut [bool],
    seed: usize,
    limit: usize,
) -> (Vec<usize>, Vec<usize>) {
    debug_assert!(neighbors[seed].len() <= limit);
    let mut group = vec![seed];
    eligible[seed] = false;
    let mut front = neighbors[seed].clone();
    while group.len() < MAX_INTERIOR {
        let next = front
            .iter()
            .copied()
            .filter(|&j| eligible[j])
            .map(|j| {
                let mut size = front.len() - 1;
                for i in &neighbors[j] {
                    if !front.contains(i) && !group.contains(i) {
                        size += 1;
                    }
                }
                (size, j)
            })
            .min();
        let Some((_, j)) = next.filter(|&(size, _)| size <= limit) else {
            break;
        };
        eligible[j] = false;
        group.push(j);
        front.retain(|&i| i != j);
        for &i in &neighbors[j] {
            if !group.contains(&i) && !front.contains(&i) {
                front.push(i);
            }
        }
    }
    for &i in &front {
        eligible[i] = false;
    }
    (group, front)
}

// Each output has a unique writer and reads its terms in block order.
#[derive(Debug, Default)]
struct Gather {
    singleton: bool,
    original: Option<usize>,
    terms: Vec<(usize, usize)>,
}

impl Gather {
    // Singleton rows keep the conservative diagonal screen even in
    // interior Newton. Other entries need only the rank threshold.
    fn fast_cancel(&self, value: f64, scale: f64, threshold: f64) -> bool {
        scale != 0. && (self.singleton || !scale.is_finite() || value.abs() <= threshold * scale)
    }

    fn right_hand_side(&self, rhs: &[f64], outputs: &[Output]) -> f64 {
        let mut value = rhs[self.original.unwrap()];
        for &(id, slot) in &self.terms {
            if let Some(term) = outputs[id].transfer[slot] {
                value += term;
            }
        }
        value
    }

    fn schur_value(
        &self,
        values: &[f64],
        outputs: &[Output],
        cancel: &mut f64,
        limit: f64,
    ) -> Result<f64> {
        let mut v = self.original.map_or(0., |s| values[s]);
        let mut scale = v.abs();
        for &(id, slot) in &self.terms {
            let out = &outputs[id];
            let term = out.data[slot];
            v -= term;
            scale += if out.scale_offset == 0 {
                term.abs()
            } else {
                out.data[out.scale_offset + slot]
            };
        }
        if !v.is_finite() {
            return Err(error("nonfinite Schur complement entry"));
        }
        // Retain candidates for the widest screen. A checked chord can
        // then tighten the rank policy without regathering clean slots.
        *cancel = if !scale.is_finite() || v.abs() <= limit * scale {
            scale
        } else {
            0.
        };
        Ok(v)
    }
}

#[derive(Debug)]
pub(super) struct Plan {
    full: NewtonPlan,
    blocks: Vec<Block>,
    kept: Vec<usize>,
    index: Vec<usize>,
    // Global solution chunks own their kept rows and intersecting interiors.
    scatter: Vec<Vec<usize>>,
    matrix: Matrix,
    symbolic: ReducedPlan,
    values: Vec<Gather>,
    // At fixed k only kept-kept entries and private device blocks can
    // change. The reverse edges select gathers, never individual terms.
    boundary_slots: Vec<(usize, usize)>,
    dense_blocks: Vec<usize>,
    block_schur_targets: Vec<Vec<usize>>,
    rhs: Vec<Gather>,
    rhs_destinations: Vec<Vec<usize>>,
    second: Option<second::Plan>,
}

impl Plan {
    fn blocks(circuit: &Circuit, a: &Matrix, full: &NewtonPlan) -> Vec<Block> {
        let core = &circuit.core;
        let n = a.dim();
        let mut candidate = vec![false; n];
        for &i in &core.dc_voltage_rows {
            candidate[i] = !core.current_rows[i];
        }
        let mut exclude = |node: Node| {
            if node != GROUND {
                candidate[node.0] = false;
            }
        };
        for layout in core.layouts.iter() {
            for &i in layout.rows() {
                exclude(Node(i));
            }
        }
        for device in &core.devices {
            device.0.nodes().iter().copied().for_each(&mut exclude);
        }
        for d in &core.diodes {
            exclude(d.p);
            exclude(d.n);
        }
        for &i in &core.temperature_rows {
            exclude(Node(i));
        }
        for s in &core.smooth {
            exclude(s.0);
            exclude(s.1);
        }
        for kvl in &core.kvl {
            exclude(kvl.row);
        }
        core.ic_nodes.iter().copied().for_each(&mut exclude);
        for ic in &core.capacitor_ic {
            exclude(ic.p);
            exclude(ic.n);
        }
        for port in &core.norton_ports {
            [port.node, port.return_node, port.ref_node]
                .into_iter()
                .for_each(&mut exclude);
        }
        for line in &core.tlines {
            let s = line.spec;
            [s.p1, s.n1, s.p2, s.n2]
                .into_iter()
                .chain(line.currents)
                .for_each(&mut exclude);
        }
        for tap in &core.delay_taps {
            exclude(tap.a);
            exclude(tap.y);
        }
        for wave in &core.wave_rows {
            wave.iter().copied().for_each(&mut exclude);
        }
        for &(p, q, _) in &core.sources {
            exclude(p);
            exclude(q);
        }
        for &(p, q, i, _) in &core.inductors {
            [p, q, i].into_iter().for_each(&mut exclude);
        }
        for d in circuit.drivers.iter() {
            [d.pad, d.vdd, d.vss].into_iter().for_each(&mut exclude);
        }
        for s in circuit.switches.iter() {
            exclude(s.p);
            exclude(s.n);
            if let Some((p, q)) = s.control {
                exclude(p);
                exclude(q);
            }
        }
        let mut neighbors = vec![Vec::new(); n];
        let mut grounded = vec![false; n];
        let mut connect = |p: Node, q: Node| {
            if p != q {
                for (i, j) in [(p, q), (q, p)] {
                    if i != GROUND {
                        if j == GROUND {
                            grounded[i.0] = true;
                        } else {
                            neighbors[i.0].push(j.0);
                        }
                    }
                }
            }
        };
        for &(p, q, c, d, g) in &core.linear_branches {
            if p == c && q == d && g.is_finite() && g > 0. {
                connect(p, q);
            } else {
                [p, q, c, d].into_iter().for_each(&mut exclude);
            }
        }
        for &(p, q, _) in &core.capacitors {
            connect(p, q);
        }
        let (pattern, _) = full.slots();
        for (i, adj) in neighbors.iter_mut().enumerate() {
            adj.sort_unstable();
            adj.dedup();
            let col = &pattern.row_idx[pattern.col_ptr[i]..pattern.col_ptr[i + 1]];
            let expected = |j: usize| i == j || adj.contains(&j);
            // A row can touch all other interiors plus the boundary.
            candidate[i] &= (grounded[i] || !adj.is_empty())
                && adj.len() < MAX_INTERIOR + MAX_BOUNDARY
                && a.row(i).len() == adj.len() + 1
                && a.row(i).iter().all(|&(j, _)| expected(j))
                && col.len() == adj.len() + 1
                && col.iter().copied().all(expected);
        }

        let mut blocks = Vec::new();
        let mut enroll = |mut interior: Vec<usize>, mut boundary: Vec<usize>| {
            // A grounded island needs only local elimination and expansion.
            if (boundary.is_empty() && !interior.iter().any(|&j| grounded[j]))
                || boundary
                    .iter()
                    .any(|&j| a.row(j).binary_search_by_key(&j, |x| x.0).is_err())
            {
                return;
            }
            interior.sort_unstable();
            boundary.sort_unstable();
            blocks.push(Block {
                kind: Kind::Mesh,
                interior,
                boundary,
                branches: vec![],
                order: vec![],
                entries: vec![],
            });
        };

        // Keep small connected components intact, including junctions and
        // cycles. Leave only oversized components eligible for subdivision.
        let mut seen = vec![false; n];
        for i in 0..n {
            if !candidate[i] || seen[i] {
                continue;
            }
            let mut interior = vec![i];
            seen[i] = true;
            let mut boundary = Vec::new();
            let mut cursor = 0;
            while cursor < interior.len() {
                for &j in &neighbors[interior[cursor]] {
                    if !candidate[j] {
                        if interior.len() <= MAX_INTERIOR
                            && boundary.len() <= MAX_BOUNDARY
                            && !boundary.contains(&j)
                        {
                            boundary.push(j);
                        }
                    } else if !seen[j] {
                        seen[j] = true;
                        interior.push(j);
                    }
                }
                cursor += 1;
            }
            if interior.len() <= MAX_INTERIOR && boundary.len() <= MAX_BOUNDARY {
                for &j in &interior {
                    candidate[j] = false;
                }
                enroll(interior, boundary);
            }
        }

        // Peel pendant chains without filling across their attachment.
        // For the remaining mesh prefer low-degree seeds and bound the
        // dense boundary clique that each local Schur update introduces.
        for degree in 1..=MAX_BOUNDARY {
            for seed in 0..n {
                if candidate[seed] && neighbors[seed].len() == degree {
                    let limit = if degree == 1 { 1 } else { MAX_BOUNDARY };
                    let (interior, boundary) = grow_block(&neighbors, &mut candidate, seed, limit);
                    enroll(interior, boundary);
                }
            }
        }
        let mut owner = vec![None; n];
        for (id, block) in blocks.iter().enumerate() {
            for &j in &block.interior {
                owner[j] = Some(id);
            }
        }

        // Only incidences of eliminated nodes contribute. Boundary-only
        // elements are already present in the original kept submatrix.
        let id = |p: Node, q: Node| {
            let get = |v: Node| owner.get(v.0).copied().flatten();
            get(p).or_else(|| get(q))
        };
        for &(p, q, _, _, g) in &core.linear_branches {
            if p != q {
                if let Some(i) = id(p, q) {
                    blocks[i].branch(p, q).g += g;
                }
            }
        }
        for &(p, q, c) in &core.capacitors {
            if p != q {
                if let Some(i) = id(p, q) {
                    blocks[i].branch(p, q).c += c;
                }
            }
        }
        for block in &mut blocks {
            block.order();
        }
        if circuit.tral.is_none() && !core.layouts.is_empty() {
            Self::device_blocks(circuit, a, full, &mut blocks);
        }
        // Gather in global row order regardless of seed degree or block kind.
        blocks.sort_unstable_by_key(|b| b.interior[0]);
        blocks
    }

    fn device_blocks(circuit: &Circuit, a: &Matrix, full: &NewtonPlan, blocks: &mut Vec<Block>) {
        let core = &circuit.core;
        let mut owners = vec![0usize; a.dim()];
        for layout in core.layouts.iter() {
            // Compact slots are unique even with tied terminals.
            for &row in layout.rows() {
                owners[row] += 1;
            }
        }
        for &row in &core.temperature_rows {
            owners[row] = 0;
        }
        for &node in &core.ic_nodes {
            if node != GROUND {
                owners[node.0] = 0;
            }
        }
        let (pattern, slots) = full.slots();
        for layout in core.layouts.iter() {
            let rows = layout.rows();
            if rows.len() > MAX_INTERIOR + MAX_BOUNDARY {
                continue;
            }
            for row in layout.absolute_storage_rows() {
                owners[row] = 0;
            }
            let mut interior: Vec<_> = layout
                .internal_rows()
                .filter(|&i| {
                    Node(i) != GROUND
                        && owners[i] == 1
                        && a.row(i).iter().all(|&(j, _)| rows.contains(&j))
                        && pattern.row_idx[pattern.col_ptr[i]..pattern.col_ptr[i + 1]]
                            .iter()
                            .all(|j| rows.contains(j))
                })
                .collect();
            let n = interior.len();
            if n == 0 || n > MAX_INTERIOR || rows.len() - n > MAX_BOUNDARY {
                continue;
            }
            interior.sort_unstable();
            let mut boundary: Vec<_> = rows
                .iter()
                .copied()
                .filter(|i| !interior.contains(i))
                .collect();
            boundary.sort_unstable();
            let mut entries = Vec::new();
            for (i, &row) in interior.iter().chain(&boundary).enumerate() {
                let cols = if i < n { rows.len() } else { n };
                for (j, &col) in interior.iter().chain(&boundary).take(cols).enumerate() {
                    if let Ok(k) = a.row(row).binary_search_by_key(&col, |e| e.0) {
                        entries.push((i, j, slots[a.row_slots(row).start + k]));
                    }
                }
            }
            blocks.push(Block {
                kind: Kind::Dense,
                interior,
                boundary,
                entries,
                branches: vec![],
                order: vec![],
            });
        }
    }

    fn build(circuit: &Circuit, a: &Matrix, minimum: usize) -> Option<Arc<Self>> {
        let full = circuit.core.newton_plan.get()?.as_ref().ok()?;
        let blocks = Self::blocks(circuit, a, full);
        let mut plan = Self::from_blocks(a, full, blocks, minimum)?;
        plan.second = second::Plan::build(circuit, &plan);
        Some(Arc::new(plan))
    }

    fn from_blocks(
        a: &Matrix,
        full: &NewtonPlan,
        blocks: Vec<Block>,
        minimum: usize,
    ) -> Option<Self> {
        let eliminated: usize = blocks.iter().map(|b| b.interior.len()).sum();
        if eliminated < minimum {
            return None;
        }
        let mut index = vec![0; a.dim()];
        for b in &blocks {
            for &i in &b.interior {
                index[i] = usize::MAX;
            }
        }
        let mut kept = Vec::with_capacity(a.dim() - eliminated);
        for (i, dst) in index.iter_mut().enumerate() {
            if *dst != usize::MAX {
                *dst = kept.len();
                kept.push(i);
            }
        }
        let mut matrix = Matrix::new(kept.len());
        for (r, &i) in kept.iter().enumerate() {
            for &(j, _) in a.row(i) {
                if index[j] != usize::MAX {
                    matrix.add(r, index[j], 1.);
                }
            }
        }
        for block in &blocks {
            for &i in &block.boundary {
                for &j in &block.boundary {
                    matrix.add(index[i], index[j], 1.);
                }
            }
        }
        matrix.freeze();
        let reduced = ReducedPlan::analyze(&matrix).ok()?;
        let (_, slots) = reduced.slots();
        let (_, original) = full.slots();
        let mut values: Vec<_> = (0..matrix.nnz()).map(|_| Gather::default()).collect();
        let mut rhs = Vec::with_capacity(kept.len());
        for (r, &i) in kept.iter().enumerate() {
            if matrix.row(r).len() == 1 {
                values[slots[matrix.row_slots(r).start]].singleton = true;
            }
            rhs.push(Gather {
                original: Some(i),
                ..Gather::default()
            });
            for s in a.row_slots(i) {
                let c = index[a.column_at(s)];
                if c != usize::MAX {
                    values[slots[matrix.slot(r, c)]].original = Some(original[s]);
                }
            }
        }
        let mut block_schur_targets = vec![Vec::new(); blocks.len()];
        for (id, block) in blocks.iter().enumerate() {
            if block.kind == Kind::Dense {
                block_schur_targets[id].reserve_exact(block.boundary.len().pow(2));
            }
            for (r, &i) in block.boundary.iter().enumerate() {
                rhs[index[i]].terms.push((id, r));
                for (c, &j) in block.boundary.iter().enumerate() {
                    let s = slots[matrix.slot(index[i], index[j])];
                    values[s].terms.push((id, r * block.boundary.len() + c));
                    if block.kind == Kind::Dense {
                        block_schur_targets[id].push(s);
                    }
                }
            }
        }
        // Pack transfers in block order so even a high-degree shared
        // rail can be accumulated without revisiting the block workspaces.
        let rhs_destinations = blocks
            .chunks(RHS_BLOCKS)
            .map(|batch| {
                batch
                    .iter()
                    .flat_map(|block| block.boundary.iter().map(|&i| index[i]))
                    .collect()
            })
            .collect();
        let boundary_slots = values
            .iter()
            .enumerate()
            .filter_map(|(dst, src)| Some((src.original?, dst)))
            .collect();
        let dense_blocks = blocks
            .iter()
            .enumerate()
            .filter_map(|(id, block)| (block.kind == Kind::Dense).then_some(id))
            .collect();
        let mut scatter = vec![Vec::new(); a.dim().div_ceil(PAR_MIN_ROWS)];
        for (id, block) in blocks.iter().enumerate() {
            for &i in &block.interior {
                let chunk = &mut scatter[i / PAR_MIN_ROWS];
                if chunk.last() != Some(&id) {
                    chunk.push(id);
                }
            }
        }
        Some(Self {
            full: full.clone(),
            index,
            scatter,
            boundary_slots,
            dense_blocks,
            block_schur_targets,
            blocks,
            kept,
            matrix,
            symbolic: reduced,
            values,
            rhs,
            rhs_destinations,
            second: None,
        })
    }
}

type Interior = [f64; MAX_INTERIOR];
#[cfg(test)]
type Square = [Interior; MAX_INTERIOR];

#[derive(Debug, Default)]
struct Rook {
    p: [usize; MAX_INTERIOR],
    q: [usize; MAX_INTERIOR],
}

impl Rook {
    fn factor<const N: usize>(&mut self, d: &mut [[f64; N]; N], n: usize) -> Result<[[f64; N]; N]> {
        self.p = std::array::from_fn(|i| i);
        self.q = self.p;
        let mut a = d.map(|row| row.map(f64::abs));
        if a.iter().flatten().any(|v| !v.is_finite()) {
            return Err(error("nonfinite OSDI interior matrix"));
        }
        for s in 0..n {
            // Scan in ascending order, moving only on strict improvement.
            let (mut r, mut c) = (s, s);
            loop {
                for i in s..n {
                    if d[i][c].abs() > d[r][c].abs() {
                        r = i;
                    }
                }
                let prev = c;
                for j in s..n {
                    if d[r][j].abs() > d[r][c].abs() {
                        c = j;
                    }
                }
                if prev == c {
                    break;
                }
            }
            let p = d[r][c];
            if !p.is_finite() || p == 0. || p.abs() <= PIVOT_TAU * a[r][c] {
                return Err(error("invalid OSDI interior pivot"));
            }
            if r != s {
                self.p.swap(s, r);
                d.swap(s, r);
                a.swap(s, r);
            }
            if c != s {
                self.q.swap(s, c);
                for i in 0..n {
                    d[i].swap(s, c);
                    a[i].swap(s, c);
                }
            }
            for i in s + 1..n {
                let l = d[i][s] / p;
                d[i][s] = l;
                a[i][s] /= p.abs();
                for j in s + 1..n {
                    let term = l * d[s][j];
                    d[i][j] -= term;
                    // Propagate cancellation in either factor without
                    // multiplying two potentially inflated bounds.
                    let t1 = if l != 0. { l.abs() * a[s][j] } else { 0. };
                    let t2 = if d[s][j] != 0. {
                        a[i][s] * d[s][j].abs()
                    } else {
                        0.
                    };
                    a[i][j] += t1 + t2;
                }
            }
        }
        Ok(a)
    }

    #[inline]
    fn solve<const N: usize>(&self, lu: &[f64], n: usize, b: &[f64; N]) -> [f64; N] {
        let mut y = [0.; N];
        // Subtract each dot product once. Starting each sum at +0 preserves
        // a -0 RHS even when a missing entry multiplies a negative value.
        for i in 0..n {
            let mut sum = 0.;
            for j in 0..i {
                sum += lu[i * n + j] * y[j];
            }
            y[i] = b[self.p[i]] - sum;
        }
        let mut x = [0.; N];
        for i in (0..n).rev() {
            let mut sum = 0.;
            for j in i + 1..n {
                sum += lu[i * n + j] * y[j];
            }
            y[i] = (y[i] - sum) / lu[i * n + i];
            x[self.q[i]] = y[i];
        }
        x
    }

    // Carry the LU majorant through both substitutions so cancellation in
    // a factor or an intermediate solution cannot hide a Schur pivot's scale.
    #[inline]
    fn solve_scaled<const N: usize>(
        &self,
        lu: &[f64],
        lu_scale: &[[f64; N]; N],
        n: usize,
        b: &[f64; N],
    ) -> ([f64; N], [f64; N]) {
        let x = self.solve(lu, n, b);
        let mut sy = [0.; N];
        for i in 0..n {
            let mut sum = 0.;
            for j in 0..i {
                if lu_scale[i][j] != 0. && sy[j] != 0. {
                    sum += lu_scale[i][j] * sy[j];
                }
            }
            sy[i] = b[self.p[i]].abs() + sum;
        }
        let mut sx = [0.; N];
        for i in (0..n).rev() {
            let mut sum = 0.;
            for j in i + 1..n {
                if lu_scale[i][j] != 0. && sy[j] != 0. {
                    sum += lu_scale[i][j] * sy[j];
                }
            }
            sy[i] = (sy[i] + sum) / lu[i * n + i].abs();
            sx[self.q[i]] = sy[i];
        }
        (x, sx)
    }
}

// One allocation at the actual block dimensions, retained across stamps
// and chords. The m*m Schur terms come first for direct gather indexing.
// Mesh: terms, n*(n+m) weights. Dense: terms, scales, LU, X, F.
#[derive(Debug)]
struct Output {
    data: Box<[f64]>,
    scale_offset: usize,
    // Positive, non-ground mesh weights in local node order. A new
    // coefficient can open a link, so rebuild the mask at each pivot.
    incident: [u32; MAX_INTERIOR],
    rook: Rook,
    total: [f64; MAX_INTERIOR],
    r: [f64; MAX_INTERIOR],
    checked_scales: bool,
    dense_changed: bool,
    transfer: [Option<f64>; MAX_BOUNDARY],
}

impl Output {
    fn new(block: &Block) -> Self {
        let n = block.interior.len();
        let m = block.boundary.len();
        let dense = block.kind == Kind::Dense;
        let len = m * m + n * (n + m) + if dense { m * (m + n) } else { 0 };
        Self {
            data: vec![0.; len].into_boxed_slice(),
            scale_offset: if dense { m * m } else { 0 },
            incident: [0; MAX_INTERIOR],
            rook: Rook::default(),
            total: [0.; MAX_INTERIOR],
            r: [0.; MAX_INTERIOR],
            checked_scales: true,
            dense_changed: true,
            transfer: [None; MAX_BOUNDARY],
        }
    }

    fn neighbors(&self, k: usize) -> impl Iterator<Item = usize> {
        let mut edges = self.incident[k];
        std::iter::from_fn(move || {
            if edges == 0 {
                return None;
            }
            let j = edges.trailing_zeros() as usize;
            edges &= edges - 1;
            Some(j)
        })
    }

    fn weight(&self, k: usize, j: usize, block: &Block) -> f64 {
        let m = block.boundary.len();
        self.data[m * m + k * (block.interior.len() + m) + j]
    }

    fn eliminate(&mut self, block: &Block, coefficient: f64) -> Result<()> {
        let n = block.interior.len();
        let m = block.boundary.len();
        let ground = n + m;
        let (u, weights) = self.data.split_at_mut(m * m);
        let mut y = [0.; 361];
        let slot = |i: usize, j: usize| i.min(j) * LOCAL + i.max(j);
        for e in &block.branches {
            let v = e.g + coefficient * e.c;
            if !v.is_finite() || v < 0. {
                return Err(error("invalid passive branch admittance"));
            }
            y[slot(e.a, e.b)] = v;
        }
        // Off-diagonals are assigned below. Only the diagonal accumulates.
        for b in 0..block.boundary.len() {
            u[b * m + b] = 0.;
        }
        let mut remaining = [true; LOCAL];
        for &k in &block.order {
            remaining[k] = false;
            let mut total = 0.;
            for j in 0..=ground {
                if remaining[j] {
                    total += y[slot(k, j)];
                }
            }
            if !total.is_finite() || total <= 0. {
                return Err(error("invalid passive elimination pivot"));
            }
            self.total[k] = total;
            self.incident[k] = 0;
            let mut incident = [0; LOCAL];
            let mut count = 0;
            let mut w = [0.; LOCAL];
            for j in 0..=ground {
                if remaining[j] {
                    w[j] = y[slot(k, j)] / total;
                    if w[j] > 0. {
                        incident[count] = j;
                        count += 1;
                        if j < ground {
                            self.incident[k] |= 1 << j;
                            weights[k * ground + j] = w[j];
                        }
                        if j >= n && j < ground {
                            let b = j - n;
                            u[b * m + b] += y[slot(k, j)] * w[j];
                        }
                    }
                }
            }
            for (pos, &i) in incident[..count].iter().enumerate() {
                for &j in &incident[pos + 1..count] {
                    y[slot(i, j)] += y[slot(k, i)] * w[j];
                }
            }
        }
        for i in n..ground {
            for j in i + 1..ground {
                let v = y[slot(i, j)];
                u[(i - n) * m + j - n] = v;
                u[(j - n) * m + i - n] = v;
            }
        }
        Ok(())
    }

    // Chords replay exactly the same RHS moves with new pivot right sides.
    // Absent edges must not add a positive zero to a negative zero.
    fn move_rhs(&mut self, block: &Block, rhs: &[f64]) {
        let n = block.interior.len();
        for (r, &i) in self.r.iter_mut().zip(&block.interior) {
            *r = rhs[i];
        }
        self.transfer[..block.boundary.len()].fill(None);
        for &k in &block.order {
            for j in self.neighbors(k) {
                let term = self.weight(k, j, block) * self.r[k];
                if j < n {
                    self.r[j] += term;
                } else {
                    let dest = &mut self.transfer[j - n];
                    *dest = Some(dest.map_or(term, |v| v + term));
                }
            }
        }
    }

    fn replay_rhs(&mut self, block: &Block, rhs: &[f64]) -> Result<&[Option<f64>]> {
        match block.kind {
            Kind::Mesh => self.move_rhs(block, rhs),
            Kind::Dense => self.dense(block, &[], rhs, None)?,
        }
        Ok(&self.transfer[..block.boundary.len()])
    }

    fn dense(
        &mut self,
        block: &Block,
        values: &[f64],
        rhs: &[f64],
        stamp: Option<RankPolicy>,
    ) -> Result<()> {
        // A private drain and/or source needs only one or two pivots. Size
        // the temporary matrices and substitutions to those active rows.
        match block.interior.len() {
            1 => self.dense_sized::<1>(block, values, rhs, stamp),
            2 => self.dense_sized::<2>(block, values, rhs, stamp),
            3 => self.dense_sized::<3>(block, values, rhs, stamp),
            4 => self.dense_sized::<4>(block, values, rhs, stamp),
            5 => self.dense_sized::<5>(block, values, rhs, stamp),
            _ => self.dense_sized::<MAX_INTERIOR>(block, values, rhs, stamp),
        }
    }

    fn dense_sized<const N: usize>(
        &mut self,
        block: &Block,
        values: &[f64],
        rhs: &[f64],
        stamp: Option<RankPolicy>,
    ) -> Result<()> {
        let n = if N == MAX_INTERIOR {
            block.interior.len()
        } else {
            N
        };
        debug_assert_eq!(block.interior.len(), n);
        let m = block.boundary.len();
        let (u, rest) = self.data.split_at_mut(m * m);
        let (scales, rest) = rest.split_at_mut(m * m);
        let (lu, rest) = rest.split_at_mut(n * n);
        let (wb, f) = rest.split_at_mut(n * m);
        let product = |row: &[f64], x: &[f64; N]| {
            let mut sum = 0.;
            for j in 0..n {
                sum += row[j] * x[j];
            }
            sum
        };
        if let Some(policy) = stamp {
            self.checked_scales = policy != RankPolicy::InteriorNewton;
            let mut d = [[0.; N]; N];
            // E is stored by column.
            let mut e = [[0.; N]; MAX_BOUNDARY];
            for &(i, j, slot) in &block.entries {
                let v = values[slot];
                if !v.is_finite() {
                    return Err(error("nonfinite OSDI block"));
                }
                if i >= n {
                    f[(i - n) * n + j] = v;
                } else if j >= n {
                    e[j - n][i] = v;
                } else {
                    d[i][j] = v;
                }
            }
            let lu_scale = self.rook.factor(&mut d, n)?;
            // Bound loss in a rook pivot relative to its pre-cancellation
            // magnitude while copying the active LU rows.
            let mut growth = 1_f64;
            for (i, (dst, src)) in lu.chunks_exact_mut(n).zip(d).enumerate() {
                dst.copy_from_slice(&src[..n]);
                if !self.checked_scales {
                    growth = growth.max(lu_scale[i][i] / src[i].abs());
                }
            }
            for (c, col) in e[..m].iter().enumerate() {
                // Pivot growth alone misses cancellation in L or U
                // substitution. Only a scalar solve has no such sums.
                let scaled = self.checked_scales || n > 1;
                let (x, sx) = if scaled {
                    self.rook.solve_scaled(lu, &lu_scale, n, col)
                } else {
                    (self.rook.solve(lu, n, col), [0.; N])
                };
                for (j, &v) in x[..n].iter().enumerate() {
                    wb[j * m + c] = v;
                }
                for (r, row) in f.chunks_exact(n).enumerate() {
                    // A small F*X can itself be the difference of large
                    // products. Accumulate the bound in the same order as
                    // the dot product, before those terms disappear.
                    let mut sum = 0.;
                    let mut abs_sum = 0.;
                    for j in 0..n {
                        let term = row[j] * x[j];
                        sum += term;
                        if !scaled {
                            abs_sum += term.abs();
                        } else if row[j] != 0. && sx[j] != 0. {
                            abs_sum += row[j].abs() * sx[j];
                        }
                    }
                    u[r * m + c] = sum;
                    scales[r * m + c] = abs_sum * growth;
                }
            }
        }
        let mut b = [0.; N];
        for (v, &row) in b.iter_mut().zip(&block.interior) {
            *v = rhs[row];
        }
        let solved = self.rook.solve(lu, n, &b);
        self.r[..N].copy_from_slice(&solved);
        for (r, row) in f.chunks_exact(n).enumerate() {
            // The shared gather adds transfers, so store -w.
            self.transfer[r] = Some(-product(row, &solved));
        }
        Ok(())
    }

    #[cfg(test)]
    fn expand(&self, block: &Block, x: &[f64]) -> Interior {
        self.expand_with(block, |i| x[i])
    }

    fn expand_with(&self, block: &Block, value_at: impl Fn(usize) -> f64) -> Interior {
        let mut interior = [0.; MAX_INTERIOR];
        let n = block.interior.len();
        if block.kind == Kind::Dense {
            let m = block.boundary.len();
            let wb = &self.data[2 * m * m + n * n..];
            for (i, value) in interior[..n].iter_mut().enumerate() {
                let mut sum = 0.;
                for (c, &col) in block.boundary.iter().enumerate() {
                    sum += wb[i * m + c] * value_at(col);
                }
                *value = self.r[i] - sum;
            }
            return interior;
        }
        for &k in block.order.iter().rev() {
            // The additive identity must also preserve an all-negative-zero
            // sum, including a pivot with no remaining neighbors.
            let mut sum = -0.;
            for j in self.neighbors(k) {
                let value = if j < n {
                    interior[j]
                } else {
                    value_at(block.boundary[j - n])
                };
                sum += self.weight(k, j, block) * value;
            }
            interior[k] = sum + self.r[k] / self.total[k];
        }
        interior
    }
}

fn finite_solution(y: &[f64]) -> Result<()> {
    if y.iter().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(error("nonfinite condensed solution"))
    }
}

fn phase_workers(len: usize, minimum: usize, workers: usize) -> usize {
    if len >= minimum {
        workers
    } else {
        1
    }
}

// Preserve sorted CSC rows for match_columns. A frozen slot with a zero
// derivative cannot supply a pivot, even if it never saw cancellation.
fn has_resolved_matching(
    pattern: &CscPattern,
    values: &[f64],
    cancelled: impl Fn(usize) -> bool,
    matching_slots: &mut Vec<usize>,
) -> bool {
    // A matching remains a witness on this frozen pattern as long as
    // each of its edges still resolves. Other edges may change freely.
    let resolved = |k: usize| values[k] != 0. && !cancelled(k);
    if matching_slots.len() == pattern.n && matching_slots.iter().copied().all(resolved) {
        return true;
    }
    let mut col_ptr = Vec::with_capacity(pattern.n + 1);
    let mut row_idx = Vec::with_capacity(pattern.row_idx.len());
    col_ptr.push(0);
    for column in pattern.col_ptr.windows(2) {
        for (offset, &row) in pattern.row_idx[column[0]..column[1]].iter().enumerate() {
            if resolved(column[0] + offset) {
                row_idx.push(row);
            }
        }
        col_ptr.push(row_idx.len());
    }
    let Ok(rows) = match_columns(&CscPattern {
        n: pattern.n,
        col_ptr,
        row_idx,
    }) else {
        return false;
    };
    matching_slots.clear();
    for (col, row) in pattern.col_ptr.windows(2).zip(rows) {
        let offset = pattern.row_idx[col[0]..col[1]].binary_search(&row).unwrap();
        matching_slots.push(col[0] + offset);
    }
    true
}

// Jobs own word-aligned CSC slices. A shared slot is visited once even
// when its original entry and several contributing blocks all changed.
#[derive(Debug)]
pub(super) struct DirtySlots(Vec<u64>);

impl DirtySlots {
    pub(super) fn new(len: usize) -> Self {
        Self(vec![0; len.div_ceil(64)])
    }

    pub(super) fn clear(&mut self) {
        self.0.fill(0);
    }

    pub(super) fn mark(&mut self, slot: usize) -> bool {
        let word = &mut self.0[slot / 64];
        let mask = 1 << (slot % 64);
        let fresh = *word & mask == 0;
        *word |= mask;
        fresh
    }

    pub(super) fn cap_lanes(&self, lanes: usize, chunk_size: usize) -> usize {
        debug_assert_eq!(chunk_size % 64, 0);
        if lanes <= 1 {
            return lanes;
        }
        self.0
            .chunks(chunk_size / 64)
            .filter(|chunk| chunk.iter().any(|&word| word != 0))
            .take(lanes)
            .count()
            .max(1)
    }

    pub(super) fn indices(&self, start: usize, len: usize) -> impl Iterator<Item = usize> + '_ {
        debug_assert_eq!(start % 64, 0);
        self.0[start / 64..][..len.div_ceil(64)]
            .iter()
            .copied()
            .enumerate()
            .flat_map(|(word, mut bits)| {
                std::iter::from_fn(move || {
                    if bits == 0 {
                        return None;
                    }
                    let bit = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    Some(word * 64 + bit)
                })
            })
    }
}

pub(super) fn gather_slots(
    dirty: Option<&DirtySlots>,
    start: usize,
    len: usize,
    visit: impl FnMut(usize) -> Result<()>,
) -> Result<()> {
    match dirty {
        Some(set) => set.indices(start, len).try_for_each(visit),
        None => (0..len).try_for_each(visit),
    }
}

#[derive(Debug)]
pub(super) struct State {
    plan: Arc<Plan>,
    outputs: Vec<Output>,
    // Distinct full stamps can reduce to identical Schur complements.
    full_values: Vec<f64>,
    dirty: DirtySlots,
    has_fast_cancel: bool,
    has_strict_cancel: bool,
    red: Vec<f64>,
    cancel_scales: Vec<f64>,
    matching_slots: Vec<usize>,
    rhs_red: Vec<f64>,
    transfers: Vec<Vec<f64>>,
    solution: Vec<f64>,
    lu: Option<ReducedLu>,
    second: Option<second::State>,
    // A new stamp clears chord eligibility immediately, but the last
    // successful reduction can still match once assembly has finished.
    reduction: Option<(u64, RankPolicy)>,
    #[cfg(test)]
    rhs_solves: u64,
    pub(super) valid: bool,
    rank_warning: bool,
    failures: usize,
}

impl State {
    fn new(plan: Arc<Plan>, workers: usize) -> Result<Self> {
        // If the separator pattern lacks a matching, retain the first
        // complement just as for a rejected second-level pivot.
        let second = plan
            .second
            .as_ref()
            .and_then(|p| second::State::new(p, workers).ok());
        let lu = if second.is_none() {
            Some(ReducedLu::new(&plan.matrix, &plan.symbolic, workers)?)
        } else {
            None
        };
        Ok(Self {
            outputs: plan.blocks.iter().map(Output::new).collect(),
            full_values: Vec::new(),
            dirty: DirtySlots::new(plan.values.len()),
            has_fast_cancel: false,
            has_strict_cancel: false,
            red: vec![0.; plan.values.len()],
            cancel_scales: vec![0.; plan.values.len()],
            matching_slots: Vec::new(),
            rhs_red: vec![0.; plan.kept.len()],
            transfers: plan
                .rhs_destinations
                .iter()
                .map(|rows| vec![0.; rows.len()])
                .collect(),
            solution: Vec::with_capacity(plan.kept.len()),
            plan,
            lu,
            second,
            reduction: None,
            #[cfg(test)]
            rhs_solves: 0,
            valid: false,
            rank_warning: false,
            failures: 0,
        })
    }

    pub(super) fn active(&self) -> bool {
        self.failures < 8
    }

    pub(super) fn reset(&mut self) {
        self.valid = false;
        self.reduction = None;
        if let Some(lu) = &mut self.lu {
            lu.reset();
        }
        if let Some(second) = &mut self.second {
            second.reset();
        }
    }

    fn matches_chord(&mut self, k: f64) -> bool {
        if let Some(second) = self.second.as_mut().filter(|s| s.active()) {
            second.matches_chord(k)
        } else {
            self.lu
                .as_mut()
                .is_some_and(|lu| lu.matches_chord(k, &self.red))
        }
    }

    // At fixed k the passive interiors are immutable. Update the snapshot
    // while comparing the only slots that can change. A failed trial clears
    // reduction, so a partial refresh can never authorize a chord.
    fn refresh_stamp(&mut self, values: &[f64], same_k: bool, policy: RankPolicy) -> bool {
        self.dirty.clear();
        if self.reduction.is_none() {
            self.full_values.clear();
            self.full_values.extend_from_slice(values);
            return true;
        }
        let mut any_changed = false;
        for &id in &self.plan.dense_blocks {
            let out = &mut self.outputs[id];
            let mut changed = policy != RankPolicy::InteriorNewton && !out.checked_scales;
            for &(_, _, s) in &self.plan.blocks[id].entries {
                if self.full_values[s].to_bits() != values[s].to_bits() {
                    self.full_values[s] = values[s];
                    changed = true;
                }
            }
            out.dense_changed = changed;
            if changed {
                any_changed = true;
                if same_k {
                    for &dst in &self.plan.block_schur_targets[id] {
                        self.dirty.mark(dst);
                    }
                }
            }
        }
        if !same_k {
            // A new coefficient also changes the passive mesh slots.
            self.full_values.copy_from_slice(values);
        } else {
            for &(s, dst) in &self.plan.boundary_slots {
                if self.full_values[s].to_bits() != values[s].to_bits() {
                    self.full_values[s] = values[s];
                    self.dirty.mark(dst);
                    any_changed = true;
                }
            }
        }
        any_changed
    }

    fn reduce(
        &mut self,
        values: &[f64],
        rhs: &[f64],
        coefficient: Option<f64>,
        workers: usize,
        policy: RankPolicy,
    ) -> Result<()> {
        let plan = &self.plan;
        self.rank_warning = false;
        // Passive weights depend only on k. A changed device stamp also
        // leaves unrelated private blocks intact, including their scales.
        let lanes = workers_for(workers, self.outputs.len(), RHS_BLOCKS);
        let Some(k) = coefficient else {
            for (dst, &i) in self.rhs_red.iter_mut().zip(&plan.kept) {
                *dst = rhs[i];
            }
            if lanes == 1 {
                for (out, block) in self.outputs.iter_mut().zip(&plan.blocks) {
                    for (&i, &term) in block.boundary.iter().zip(out.replay_rhs(block, rhs)?) {
                        if let Some(term) = term {
                            self.rhs_red[plan.index[i]] += term;
                        }
                    }
                }
            } else {
                // Gather transfers as each block finishes. Only the ordered
                // additions to potentially shared rows need a single writer.
                let jobs = self
                    .outputs
                    .chunks_mut(RHS_BLOCKS)
                    .zip(plan.blocks.chunks(RHS_BLOCKS))
                    .zip(&mut self.transfers);
                parallel_jobs(jobs, lanes, |((part, blocks), packed)| {
                    let mut dst = packed.iter_mut();
                    for (out, block) in part.iter_mut().zip(blocks) {
                        for (term, v) in out.replay_rhs(block, rhs)?.iter().zip(dst.by_ref()) {
                            // -0 is the additive identity for both signs of zero.
                            *v = term.unwrap_or(-0.);
                        }
                    }
                    Ok(())
                })?;
                for (rows, terms) in plan.rhs_destinations.iter().zip(&self.transfers) {
                    for (&r, &term) in rows.iter().zip(terms) {
                        self.rhs_red[r] += term;
                    }
                }
            }
            if policy == RankPolicy::InteriorNewton {
                finite_solution(&self.rhs_red)?;
            }
            return Ok(());
        };
        let same_k = self.reduction.is_some_and(|(bits, _)| bits == k.to_bits());
        let chunks = self.outputs.chunks_mut(BLOCKS_PER_CHUNK);
        parallel_jobs(
            chunks.zip(plan.blocks.chunks(BLOCKS_PER_CHUNK)),
            lanes,
            |(part, blocks)| {
                for (out, block) in part.iter_mut().zip(blocks) {
                    match block.kind {
                        Kind::Dense => {
                            // Dense blocks read the assembled slots only. A
                            // step change can leave all of them unchanged.
                            let changed = self.reduction.is_none() || out.dense_changed;
                            out.dense(block, values, rhs, changed.then_some(policy))?;
                        }
                        Kind::Mesh => {
                            if !same_k {
                                out.eliminate(block, k)?;
                            }
                            out.move_rhs(block, rhs);
                        }
                    }
                }
                Ok(())
            },
        )?;
        let outputs = &self.outputs;
        let fast = policy == RankPolicy::InteriorNewton;
        let dirty = same_k.then_some(&self.dirty);
        let limit = schur_warning_threshold(rhs.len());
        let threshold = rank_threshold(rhs.len());
        let strict_suspect = AtomicBool::new(false);
        let fast_suspect = AtomicBool::new(false);
        // A few supply columns can own most of the products. Use
        // smaller jobs than the per-worker budget for these skewed rows.
        let lanes = workers_for(workers, self.red.len(), PAR_MIN_VALUES)
            .max(workers_for(workers, self.rhs_red.len(), PAR_MIN_ROWS))
            .max(lanes);
        let lanes = dirty.map_or(lanes, |set| set.cap_lanes(lanes, VALUE_JOB));
        const ROW_JOB: usize = 256;
        let matrix = self
            .red
            .chunks_mut(VALUE_JOB)
            .zip(plan.values.chunks(VALUE_JOB))
            .zip(self.cancel_scales.chunks_mut(VALUE_JOB))
            .enumerate()
            .map(|(i, (job, scales))| (job, Some((i * VALUE_JOB, scales))));
        let right = self
            .rhs_red
            .chunks_mut(ROW_JOB)
            .zip(plan.rhs.chunks(ROW_JOB))
            .map(|job| (job, None));
        parallel_jobs(matrix.chain(right), lanes, |((part, sources), scales)| {
            if let Some((start, scales)) = scales {
                let mut strict_hit = false;
                let mut fast_hit = false;
                gather_slots(dirty, start, part.len(), |i| {
                    part[i] = sources[i].schur_value(values, outputs, &mut scales[i], limit)?;
                    if scales[i] != 0. {
                        strict_hit = true;
                        fast_hit |= sources[i].fast_cancel(part[i], scales[i], threshold);
                    }
                    Ok(())
                })?;
                if strict_hit {
                    strict_suspect.store(true, Ordering::Relaxed);
                }
                if fast_hit {
                    fast_suspect.store(true, Ordering::Relaxed);
                }
            } else {
                for (v, src) in part.iter_mut().zip(sources) {
                    *v = src.right_hand_side(rhs, outputs);
                    if fast && !v.is_finite() {
                        return Err(error("nonfinite Schur right-hand side"));
                    }
                }
            }
            Ok(())
        })?;
        // A clean cancelled entry can become critical when another
        // entry in its row or column changes.
        self.has_strict_cancel = strict_suspect.into_inner()
            || (same_k && self.has_strict_cancel && self.cancel_scales.iter().any(|&s| s != 0.));
        self.has_fast_cancel =
            fast_suspect.into_inner()
                || (same_k
                    && self.has_fast_cancel
                    && self.has_strict_cancel
                    && self.cancel_scales.iter().enumerate().any(|(i, &scale)| {
                        plan.values[i].fast_cancel(self.red[i], scale, threshold)
                    }));
        if self.has_fast_cancel || (!fast && self.has_strict_cancel) {
            self.check_cancellation(rhs.len(), workers, policy)?;
        }
        Ok(())
    }

    fn check_cancellation(&mut self, dim: usize, workers: usize, policy: RankPolicy) -> Result<()> {
        self.rank_warning = self.cancellation_warning(dim, workers, policy)?;
        if self.rank_warning {
            return Err(error("cancelled Schur complement entry"));
        }
        Ok(())
    }

    fn cancellation_warning(
        &mut self,
        dim: usize,
        lanes: usize,
        policy: RankPolicy,
    ) -> Result<bool> {
        let plan = &self.plan;
        let threshold = rank_threshold(dim);
        let conservative = schur_warning_threshold(dim);
        // Equilibration can promote roundoff to a pivot when an entire
        // row or column cancels. Scan complete rows and columns so
        // CSC chunk boundaries never split a norm.
        let (pattern, slots) = plan.symbolic.slots();
        let scale_at = |k: usize| {
            let scale = self.cancel_scales[k];
            if policy == RankPolicy::InteriorNewton
                && !plan.values[k].fast_cancel(self.red[k], scale, threshold)
            {
                0.
            } else {
                scale
            }
        };
        let cancelled = |k: usize| {
            let scale = scale_at(k);
            scale > 0. && self.red[k].abs() <= threshold * scale
        };
        let lost_coupling = AtomicBool::new(false);
        let warning = !all_rows(plan.kept.len(), lanes, |i| {
            let limit = if policy == RankPolicy::Strict || plan.matrix.row(i).len() == 1 {
                conservative
            } else {
                threshold
            };
            let (mut row_max, mut row_cancel) = (0_f64, 0_f64);
            for s in plan.matrix.row_slots(i) {
                let k = slots[s];
                let magnitude = self.red[k].abs();
                let scale = scale_at(k);
                if !scale.is_finite() {
                    return false;
                }
                if plan.matrix.column_at(s) == i {
                    if magnitude != 0. && magnitude <= limit * scale {
                        return false;
                    }
                } else if cancelled(k) {
                    lost_coupling.store(true, Ordering::Relaxed);
                }
                row_max = row_max.max(magnitude);
                row_cancel = row_cancel.max(scale);
            }
            let (mut col_max, mut col_cancel) = (0_f64, 0_f64);
            let start = pattern.col_ptr[i];
            for (offset, v) in self.red[start..pattern.col_ptr[i + 1]].iter().enumerate() {
                col_max = col_max.max(v.abs());
                col_cancel = col_cancel.max(scale_at(start + offset));
            }
            !(row_cancel > 0. && row_max <= threshold * row_cancel
                || col_cancel > 0. && col_max <= threshold * col_cancel)
        })?;
        // An off-block coupling can keep every row and column nonempty
        // while several columns still compete for too few rows.
        Ok(warning
            || (lost_coupling.into_inner()
                && !has_resolved_matching(pattern, &self.red, cancelled, &mut self.matching_slots)))
    }

    fn expand(
        &mut self,
        a: &Matrix,
        values: &[f64],
        rhs: &[f64],
        y: &mut Vec<f64>,
        workers: usize,
        policy: RankPolicy,
    ) -> Result<()> {
        y.resize(rhs.len(), 0.);
        let plan = &self.plan;
        let blocks = &plan.blocks;
        let second = self.second.as_ref().filter(|s| s.active());
        let value = |row| match second {
            Some(s) => s.value(plan.second.as_ref().unwrap(), row),
            None => self.solution[row],
        };
        let jobs = y.chunks_mut(PAR_MIN_ROWS).zip(&plan.scatter).enumerate();
        let lanes = workers_for(workers.min(8), rhs.len(), PAR_MIN_ROWS);
        // Read only the compact solution. Even interleaved interiors can
        // scatter straight into disjoint slices of the full solution.
        parallel_jobs(jobs, lanes, |(chunk, (part, ids))| {
            let start = chunk * PAR_MIN_ROWS;
            let end = start + part.len();
            let first = plan.kept.partition_point(|&i| i < start);
            for (offset, &i) in plan.kept[first..].iter().enumerate() {
                if i >= end {
                    break;
                }
                part[i - start] = value(first + offset);
            }
            for &id in ids {
                let block = &blocks[id];
                let local = self.outputs[id].expand_with(block, |i| value(plan.index[i]));
                for (&i, v) in block.interior.iter().zip(local) {
                    if (start..end).contains(&i) {
                        // Both reduced solves checked the kept values.
                        // Only newly expanded interiors need a finite check.
                        if policy == RankPolicy::InteriorNewton && !v.is_finite() {
                            return Err(error("nonfinite condensed solution"));
                        }
                        part[i - start] = v;
                    }
                }
            }
            Ok(())
        })?;
        // Newton checks the full nonlinear KCL on the updated iterate.
        if policy == RankPolicy::InteriorNewton {
            return Ok(());
        }
        let (pattern, slots) = self.plan.full.slots();
        parallel_jobs(blocks.chunks(BLOCKS_PER_CHUNK), lanes, |part| {
            for block in part {
                for &i in &block.interior {
                    let mut residual = rhs[i];
                    let mut scale = residual.abs();
                    for (offset, s) in a.row_slots(i).enumerate() {
                        let entry = values[slots[s]];
                        // Mesh enrollment guarantees identical sorted indices
                        // in row i and column i. Check the live values too, as
                        // the interior residual never sees a boundary row.
                        if block.kind == Kind::Mesh && entry != values[pattern.col_ptr[i] + offset]
                        {
                            return Err(error("asymmetric passive mesh stamp"));
                        }
                        let term = entry * y[a.column_at(s)];
                        residual -= term;
                        scale += term.abs();
                    }
                    if !y[i].is_finite()
                        || !scale.is_finite()
                        || !residual.is_finite()
                        || residual.abs() > RESIDUAL_TAU * scale
                    {
                        return Err(error("condensed interior residual failed"));
                    }
                }
            }
            Ok(())
        })?;
        Ok(())
    }

    fn same_full_stamp(&self, values: &[f64]) -> bool {
        crate::sparse_lu::same_stamp(&self.full_values, values)
    }

    fn solve(
        &mut self,
        system: System<'_>,
        y: &mut Vec<f64>,
        policy: RankPolicy,
        timing: &mut NewtonTiming,
        stamp: Option<Stamp<'_>>,
    ) -> Result<Metrics> {
        let System {
            matrix,
            values,
            rhs,
            workers,
        } = system;
        let start = Instant::now();
        #[cfg(test)]
        if stamp.is_none() {
            self.rhs_solves += 1;
        }
        let fast = policy == RankPolicy::InteriorNewton;
        let key = stamp.as_ref().map(|s| s.k.to_bits());
        // A strict chord can be the first checked use of an interior stamp.
        // Rebuild the cancellation bounds before trusting either Schur level.
        let previous = self.reduction.map(|(_, p)| p);
        let rebuild_bounds = !fast && previous == Some(RankPolicy::InteriorNewton);
        let recheck = stamp.is_none() && rebuild_bounds;
        let stamp_bits = if recheck {
            self.reduction.map(|(bits, _)| bits)
        } else {
            key
        };
        let same_k = stamp_bits.is_some() && stamp_bits == self.reduction.map(|(bits, _)| bits);
        let changed = stamp_bits.is_some() && self.refresh_stamp(values, same_k, policy);
        let coefficient = if same_k && !changed && (fast || previous == Some(policy)) {
            None
        } else {
            stamp_bits.map(f64::from_bits)
        };
        let same_reduction = coefficient.is_none();
        let reduced = self.reduce(values, rhs, coefficient, workers, policy);
        timing.condense_reduce_time += start.elapsed();
        reduced?;
        let mut trial = Trial {
            stamp,
            same_reduction,
            // Checked elimination must rebuild bounds deferred by a fast pass.
            changed_schur: (same_k && !rebuild_bounds).then_some(&self.dirty),
            policy,
            timing,
        };
        let first = System {
            matrix: &self.plan.matrix,
            values: &self.red,
            rhs: &self.rhs_red,
            workers,
        };
        let mut reduced_dim = self.rhs_red.len();
        let mut result = None;
        if let Some(second) = self
            .second
            .as_mut()
            .filter(|s| s.active() || trial.stamp.is_some())
        {
            match second.solve(&self.plan, &first, &self.cancel_scales, &mut trial) {
                Ok(metrics) => {
                    if (!metrics.reused_factor || recheck)
                        && second.rank_warning(
                            self.plan.second.as_ref().unwrap(),
                            matrix.dim(),
                            policy,
                        )
                    {
                        self.rank_warning = true;
                        return Err(error("unresolved block Schur rank"));
                    }
                    reduced_dim = second.dimension();
                    result = Some(metrics);
                    // Only the second level can serve a chord now. Keep
                    // the one-stage numeric LU for a later refactor.
                    if let Some(lu) = &mut self.lu {
                        lu.valid = false;
                    }
                }
                Err(e) => {
                    trial.timing.condense_fallbacks += 1;
                    // Only a fresh stamp can rebuild the one-stage factor.
                    if trial.stamp.is_none() {
                        return Err(e);
                    }
                    second.reset();
                }
            }
        }
        let metrics = match result {
            Some(metrics) => metrics,
            None => {
                let lu = match &mut self.lu {
                    Some(lu) => lu,
                    None => {
                        self.lu
                            .insert(ReducedLu::new(first.matrix, &self.plan.symbolic, workers)?)
                    }
                };
                let metrics = lu.solve(first, &mut self.solution, &mut trial)?;
                // Local pivots can all be positive even when a floating
                // mesh has no resolved reference across its separators.
                if (!metrics.reused_factor || recheck) && lu.numeric().csc_rank_warning() {
                    self.rank_warning = true;
                    return Err(error("unresolved passive Schur rank"));
                }
                metrics
            }
        };
        let start = Instant::now();
        let expanded = self.expand(matrix, values, rhs, y, workers, policy);
        timing.condense_expand_time += start.elapsed();
        expanded?;
        // RHS-only reuse leaves the prior (possibly stricter) bounds intact.
        if let Some(k) = coefficient {
            self.reduction = Some((k.to_bits(), policy));
        }
        timing.condensed_rows = rhs.len() - reduced_dim;
        self.valid = true;
        self.failures = 0;
        Ok(metrics)
    }
}

struct Trial<'a> {
    stamp: Option<Stamp<'a>>,
    same_reduction: bool,
    changed_schur: Option<&'a DirtySlots>,
    policy: RankPolicy,
    timing: &'a mut NewtonTiming,
}

#[derive(Debug)]
struct ReducedLu {
    lu: CachedNewtonLu,
    valid: bool,
}

impl ReducedLu {
    fn new(matrix: &Matrix, symbolic: &ReducedPlan, workers: usize) -> Result<Self> {
        Ok(Self {
            lu: CachedNewtonLu {
                factorization: symbolic.factorization(matrix, workers)?,
                backend: Backend::Sparse,
                frozen_pattern: true,
            },
            valid: false,
        })
    }

    fn numeric(&mut self) -> &mut crate::linear::SparseFactor {
        self.lu.factorization.sparse_numeric().unwrap()
    }

    fn reset(&mut self) {
        self.valid = false;
        self.numeric().invalidate_numeric();
    }

    fn matches_chord(&mut self, k: f64, values: &[f64]) -> bool {
        self.valid && self.numeric().matches_chord(k, values)
    }

    fn solve(
        &mut self,
        system: System<'_>,
        y: &mut Vec<f64>,
        trial: &mut Trial<'_>,
    ) -> Result<Metrics> {
        let System {
            matrix,
            values,
            rhs,
            workers,
        } = system;
        let timing = &mut trial.timing;
        let mut reused = true;
        if let Some(stamp) = &mut trial.stamp {
            let Stamp { k, iter, mode, .. } = *stamp;
            let cross = mode == crate::SparseLuMode::CrossStageRefactor;
            let factor = self.lu.factorization.sparse_numeric().unwrap();
            factor.set_workers(workers);
            let before = factor.stats();
            let start = Instant::now();
            reused = cross
                && !stamp.limited
                && trial.same_reduction
                && self.valid
                && if iter == 0 || iter == crate::sparse_lu::REPIVOT_ITER {
                    // Stage entry must reconsider a pivoted fallback.
                    // A forced pivot search applies to all factors.
                    factor.reuse_stage(k, values, iter)
                } else {
                    // Within Newton the pivot order is locked. Even a
                    // pivoted LU can serve another RHS at the same stamp.
                    factor.matches_chord(k, values)
                };
            if cross && !reused {
                let _stage = crate::profiling::Stage::Refactor.enter();
                // Compare the final reduced CSC against the factored input.
                // A changed boundary slot can affect several Schur columns.
                factor.update_jacobian(k, values, iter)?;
                timing.lu_refactor_time += start.elapsed();
            } else if !cross && (iter == 0 || !self.valid) {
                let _stage = crate::profiling::Stage::Factor.enter();
                factor.factor_csc(values)?;
                timing.lu_factor_time += start.elapsed();
            } else if !cross {
                let _stage = crate::profiling::Stage::Refactor.enter();
                factor.refactor_csc(values)?;
                timing.lu_refactor_time += start.elapsed();
            }
            if !reused {
                factor.record_stage(k, values);
            }
            self.lu.record_update(before, stamp.calls, matrix.dim());
        }
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let result = self
            .lu
            .solve_csc(matrix, values, rhs, workers, y, trial.policy);
        timing.lu_solve_time += start.elapsed();
        let mut metrics = result?;
        metrics.reused_factor = reused;
        self.valid = true;
        Ok(metrics)
    }
}

pub(super) struct System<'a> {
    pub(super) matrix: &'a Matrix,
    pub(super) values: &'a [f64],
    pub(super) rhs: &'a [f64],
    pub(super) workers: usize,
}

pub(super) struct Stamp<'a> {
    pub(super) k: f64,
    pub(super) iter: usize,
    pub(super) mode: crate::SparseLuMode,
    pub(super) limited: bool,
    pub(super) calls: &'a mut (u64, u64),
}

impl Workspace {
    pub(super) fn prepare_condense(&mut self, circuit: &Circuit, direct: bool) {
        if !circuit.condense || !direct || self.floating.is_some() {
            self.condense = None;
            return;
        }
        // Worker clones share a core even across simulations with different TRAL settings.
        let cache = if circuit.tral.is_some() {
            &circuit.core.tral_condense_plan
        } else {
            &circuit.core.condense_plan
        };
        let plan = cache.get_or_init(|| Plan::build(circuit, &self.matrix, MIN_ELIMINATED));
        if self
            .condense
            .as_ref()
            .is_some_and(|s| plan.as_ref().is_none_or(|p| !Arc::ptr_eq(p, &s.plan)))
        {
            self.condense = None;
        }
        let Some(plan) = plan else { return };
        if self.condense.is_none() {
            self.condense = State::new(plan.clone(), self.workers).ok().map(Box::new);
        }
        if let Some(state) = &mut self.condense {
            state.failures = 0;
        }
    }

    pub(super) fn condense_active(&self) -> bool {
        self.condense.as_ref().is_some_and(|s| s.active())
    }

    pub(super) fn direct_factor_current(&mut self, k: f64) -> bool {
        // A later raw residual evaluation can leave the saved condensed
        // tangent intact. Only direct_solve requires an active CSC RHS.
        if !self.condense_active() && !self.direct_csc {
            return false;
        }
        let values = self.native.as_ref().map_or_else(
            || self.fused.as_ref().unwrap().values.as_slice(),
            |native| native.jr.as_slice(),
        );
        if let Some(state) = self.condense.as_mut().filter(|s| s.active()) {
            return state.valid && state.same_full_stamp(values) && state.matches_chord(k);
        }
        self.sparse[0]
            .as_mut()
            .and_then(|lu| lu.factorization.sparse_numeric())
            .is_some_and(|factor| {
                if self.full_direct_solved {
                    factor.matches_chord(k, values)
                } else {
                    factor.reuse_stage(k, values, 0)
                }
            })
    }

    pub(super) fn direct_solve(
        &mut self,
        k: f64,
        y: &mut Vec<f64>,
        policy: RankPolicy,
    ) -> Option<Result<Metrics>> {
        // A residual-only visit never overwrites the last full stamp.
        // In particular the pivoted backend may solve it even when it
        // cannot certify reuse across stamps.
        if !self.direct_csc || !self.direct_factor_current(k) {
            return None;
        }
        let values = self.native.as_ref().map_or_else(
            || self.fused.as_ref().unwrap().values.as_slice(),
            |native| native.jr.as_slice(),
        );
        if let Some(state) = self.condense.as_mut().filter(|s| s.active()) {
            let system = System {
                matrix: &self.matrix,
                values,
                rhs: &self.rhs,
                workers: self.workers,
            };
            let result = state.solve(system, y, policy, &mut self.timing, None);
            if result.is_err() {
                // A declined chord can leave partial reduction scratch.
                // Force a fresh reduction but keep the LU for refactoring.
                state.valid = false;
                state.reduction = None;
            }
            return Some(result);
        }
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let result = self.sparse[0].as_mut()?.solve_csc(
            &self.matrix,
            values,
            &self.rhs,
            self.workers,
            y,
            policy,
        );
        self.timing.lu_solve_time += start.elapsed();
        Some(result)
    }
}

pub(super) enum Iteration {
    Solved(Metrics),
    Fallback,
    VerifyRank,
}

impl State {
    pub(super) fn slots(&self) -> &[usize] {
        self.plan.full.slots().1
    }

    pub(super) fn try_iteration(
        &mut self,
        system: System<'_>,
        stamp: Stamp<'_>,
        y: &mut Vec<f64>,
        policy: RankPolicy,
        timing: &mut NewtonTiming,
    ) -> Iteration {
        match self.solve(system, y, policy, timing, Some(stamp)) {
            Ok(metrics) => Iteration::Solved(metrics),
            Err(_) => {
                self.reset();
                self.failures += 1;
                timing.condense_fallbacks += 1;
                if self.rank_warning {
                    Iteration::VerifyRank
                } else {
                    Iteration::Fallback
                }
            }
        }
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::{Config, Method, Simulator, SparseLuMode};

    fn chains(b: &mut CircuitBuilder, input: Node, count: usize) -> Node {
        let probe = b.node("probe");
        for pair in 0..count.div_ceil(2) {
            let a = if pair == 0 { probe } else { b.private_node() };
            b.resistor(input, a, 1024.);
            b.capacitor(a, GROUND, 1e-12);
            if 2 * pair + 1 < count {
                let z = b.private_node();
                b.resistor(a, z, 2048.);
                b.capacitor(z, GROUND, 2e-12);
                b.resistor(z, GROUND, 4096.);
            }
        }
        probe
    }

    fn network(mut b: CircuitBuilder, count: usize, osdi: bool, uic: bool) -> Result<Circuit> {
        let input = b.node("in");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.01)]));
        if osdi {
            b.add_osdi_instance("resistor", &[], &[], &[], &[input, GROUND], 25.)?;
        } else {
            b.diode(input, GROUND, 1e-14, 0.026);
        }
        let probe = chains(&mut b, input, count);
        if uic {
            b.spice_ic(probe, 0.01);
        }
        b.build()
    }

    fn bits(x: &[f64]) -> Vec<u64> {
        x.iter().map(|v| v.to_bits()).collect()
    }

    #[test]
    fn schur_matching_rechecks_edges_and_rematches_after_cancellation() {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut slots = Vec::new();
        let mut values = [1.; 4];
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |_| false,
            &mut slots
        ));
        assert_eq!(slots, [0, 3]);
        // A cancellation outside the matching needs only two edge checks.
        let checks = std::cell::Cell::new(0);
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |k| {
                checks.set(checks.get() + 1);
                k == 1
            },
            &mut slots
        ));
        assert_eq!(checks.get(), 2);
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |k| k == 0,
            &mut slots
        ));
        assert_eq!(slots, [1, 2]);
        for zero in [0., -0.] {
            values[1] = zero;
            assert!(!has_resolved_matching(
                &pattern,
                &values,
                |k| k == 0,
                &mut slots
            ));
        }
        assert!(has_resolved_matching(
            &pattern,
            &values,
            |_| false,
            &mut slots
        ));
        assert_eq!(slots, [0, 3]);
    }

    #[test]
    fn mesh_restamp_drops_open_boundary_and_replays_signed_zero() -> Result<()> {
        let mut block = Block {
            kind: Kind::Mesh,
            interior: vec![0],
            boundary: vec![1, 2],
            branches: vec![],
            order: vec![],
            entries: vec![],
        };
        block.branch(Node(0), Node(1)).g = 1.;
        block.branch(Node(0), Node(2)).c = 1.;
        block.order();
        let mut out = Output::new(&block);
        for k in [1., 0., 2.] {
            out.eliminate(&block, k)?;
            out.move_rhs(&block, &[-0.; 3]);
            assert_eq!(out.transfer[1].is_some(), k != 0.);
            let x = out.expand(&block, &[0., -0., 3.]);
            let expected: f64 = if k == 0. { -0. } else { 3. * (k / (1. + k)) };
            assert_eq!(x[0].to_bits(), expected.to_bits());
            assert_eq!(out.data[3], k * (k / (1. + k)));
        }
        Ok(())
    }

    #[test]
    fn fast_mesh_matches_checked_and_uncondensed_bits() -> Result<()> {
        // Dyadic pivots and a power-of-two separator make the result exact
        // in either elimination order, including the full sparse solve.
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        b.resistor(hub, GROUND, 1. / 1024.);
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let leaves: Vec<_> = (0..2048).map(|_| b.private_node()).collect();
        for &leaf in &leaves {
            b.resistor(hub, leaf, 1.);
            b.capacitor(leaf, GROUND, 1.);
        }
        let c = b.build()?;
        let mut history = c.initial();
        for &leaf in &leaves {
            history[leaf.0] = 1.;
        }
        let run = |workers, condense, fast| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = condense;
            c.set_osdi_workers(workers);
            c.workspace.lock().unwrap().fast_solve = fast;
            let (x, _) = c.stage(1., &c.initial(), 1., &history, &Backend::Sparse)?;
            assert_eq!(x[hub.0], 0.5);
            assert!(leaves.iter().all(|leaf| x[leaf.0] == 0.75));
            let timing = c.newton_timing();
            assert_eq!(
                timing.condensed_rows,
                if condense { leaves.len() } else { 0 }
            );
            assert_eq!(timing.condense_fallbacks, 0);
            Ok(bits(&x))
        };
        let reference = run(1, false, false)?;
        for workers in [1, 20] {
            for fast in [false, true] {
                assert_eq!(run(workers, false, fast)?, reference);
                assert_eq!(run(workers, true, fast)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn parallel_schur_chord_disconnects_and_reconnects_the_tail_block() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        b.resistor(hub, GROUND, 2.);
        // A separate nonlinear row keeps this on the Newton path and
        // prevents dispatch to the specialized star solver.
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let count = 20 * BLOCKS_PER_CHUNK + 1;
        let spokes: Vec<_> = (0..count).map(|_| b.private_node()).collect();
        for &node in &spokes {
            b.resistor(node, GROUND, 1.);
            b.capacitor(node, hub, 1.);
        }
        let tail = spokes.last().unwrap().0;
        let drive = (count + 1) as f64;
        let circuit = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            for k in [1., 0., 1.] {
                c.stage(1., &c.initial(), k, &[], &Backend::Sparse)?;
                let mut w = c.workspace.lock().unwrap();
                assert_eq!(w.timing.condensed_rows, count);
                assert_eq!(w.timing.condense_fallbacks, 0);
                assert!(w.condense_active());
                let calls = w.lu_calls;
                w.direct_csc = true;
                w.rhs.fill(-0.);
                w.rhs[tail] = drive;
                let mut y = Vec::new();
                w.direct_solve(k, &mut y, RankPolicy::Strict).unwrap()?;
                assert_eq!(w.lu_calls, calls);
                // With open capacitors the tail cannot contribute even +0
                // to the hub. At k=1 each spoke contributes 1/2 S and
                // the tail transfers half its RHS, giving exactly 1 V.
                let mut expected = vec![-0.; w.rhs.len()];
                expected[tail] = drive;
                if k == 1. {
                    expected.fill(0.5);
                    expected[d.0] = -0.;
                    expected[hub.0] = 1.;
                    expected[tail] = (drive + 1.) / 2.;
                }
                assert_eq!(y.len(), expected.len());
                for (row, (&value, target)) in y.iter().zip(expected).enumerate() {
                    assert_eq!(value.to_bits(), target.to_bits(), "k={k}, row {row}");
                }
                trace.extend(bits(&y));
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn cancelled_coupling_and_grounded_islands_stay_condensed() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let l = b.node("l");
        let r = b.node("r");
        let mid = b.private_node();
        // Elimination subtracts 1/2 from both diagonals and off-diagonals.
        let tiny = 2_f64.powi(-48);
        let shunt = 2_f64.powi(-28);
        b.resistor(l, mid, 1.);
        b.resistor(mid, r, 1.);
        b.vccs(l, GROUND, r, GROUND, 0.5 + tiny);
        b.vccs(r, GROUND, r, GROUND, -0.5 + shunt);
        b.current(GROUND, l, Source::Dc(0.5));
        b.current(r, GROUND, Source::Dc(0.5));
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        // Grounded R-C pairs have no retained terminals. Give their local
        // equations nonzero history so expansion must actually solve them.
        let mut islands = Vec::new();
        for _ in 0..MIN_ELIMINATED / 2 {
            let a = b.private_node();
            let z = b.private_node();
            b.resistor(a, GROUND, 1.);
            b.capacitor(a, z, 1.);
            b.resistor(z, GROUND, 1.);
            islands.push((a, z));
        }
        let cap = b.private_node();
        b.capacitor(cap, GROUND, 2.);
        let c = b.build()?;
        let mut history = c.initial();
        for &(a, z) in &islands {
            history[a.0] = 3.;
            history[z.0] = -3.;
        }
        history[cap.0] = 4.;
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let (x, _) = c.stage(1., &c.initial(), 1., &history, &Backend::Sparse)?;
            let w = c.workspace.lock().unwrap();
            assert_eq!(w.timing.condense_fallbacks, 0);
            assert_eq!(w.timing.condensed_rows, 2 * islands.len() + 2);
            let state = w.condense.as_ref().unwrap();
            let plan = &state.plan;
            assert_eq!(plan.kept, [l.0, r.0, d.0]);
            assert!(plan.blocks[1..].iter().all(|b| b.boundary.is_empty()));
            let slots = plan.symbolic.slots().1;
            assert_eq!(state.red[slots[plan.matrix.slot(0, 1)]], tiny);
            assert_eq!(state.red[slots[plan.matrix.slot(1, 1)]], shunt);
            for &(a, z) in &islands {
                assert_eq!([x[a.0], x[z.0]], [1., -1.]);
            }
            assert_eq!(x[cap.0], 2.);
            Ok(bits(&x))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn cancelled_row_or_column_cannot_gain_an_off_diagonal_pivot() -> Result<()> {
        // Bx l 0 I=if(time>0,0,v(l)) makes only the initial DC system nonsingular.
        struct Bx([Node; 2]);
        impl DeviceEval for Bx {
            fn behavioral_source(&self) -> Option<&str> {
                Some("Bx")
            }
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                s.clear(2);
                if p.time <= 0. {
                    s.f.copy_from_slice(&[p.x[0], -p.x[0]]);
                    s.jf[0] = 1.;
                    s.jf[2] = -1.;
                }
                crate::EvalFlags::default()
            }
        }

        let deck = crate::parse_spice_str("Cancelled row\n.tran 1n 3n", None)?;
        // Eliminating m leaves Sll = 0 and Slr = -2^-50. Transposing
        // G2 puts that same residue in the otherwise zero column instead.
        // Gby gives that row (or column) a resolved entry in another
        // block, but it competes with d for the same pivot.
        for (transpose, bypass) in [(false, false), (true, false), (false, true), (true, true)] {
            let mut b = CircuitBuilder::new();
            let l = b.node("l");
            let m = b.node("m");
            let r = b.node("r");
            let d = b.node("d");
            b.resistor(l, m, 0.04);
            b.resistor(m, r, 0.09090909090909091);
            b.resistor(m, GROUND, 0.25);
            b.vccs(l, GROUND, l, GROUND, -9.375);
            let (out, control) = if transpose { (r, l) } else { (l, r) };
            b.vccs(out, GROUND, control, GROUND, 6.875);
            if bypass {
                let (out, control) = if transpose { (d, l) } else { (l, d) };
                b.vccs(out, GROUND, control, GROUND, 1e-3);
            }
            b.resistor(d, GROUND, 1.);
            b.capacitor(d, GROUND, 1e-12);
            for i in 0..511 {
                let x = b.node(&format!("x{i}"));
                b.resistor(x, d, 1.);
            }
            b.device(Box::new(Bx([l, GROUND])));
            let c = b.build()?;
            let run = |condense, osdi_workers| -> Result<_> {
                let config = Config {
                    condense,
                    osdi_workers,
                    backend: Backend::Sparse,
                    ..deck.transient_config()?
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                let err = sim.advance(3e-9).unwrap_err();
                if condense {
                    assert!(sim.circuit.newton_timing().condense_fallbacks > 0);
                }
                Ok(err)
            };
            let reference = run(false, 1)?;
            assert!(
                reference.to_string().contains("singular sparse pivot"),
                "{reference}"
            );
            for (condense, workers) in [(true, 1), (false, 20), (true, 20)] {
                assert_eq!(run(condense, workers)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn floating_hub_cannot_gain_a_schur_pivot() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        for i in 0..512 {
            let leaf = b.private_node();
            b.resistor(hub, leaf, if i % 2 == 0 { 5. } else { 57. });
        }
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let circuit = b.build()?;
        let mut pivot = circuit.core.g.get(hub.0, hub.0);
        for i in 1..=512 {
            pivot -= circuit.core.g.get(i, i);
        }
        assert_eq!(pivot, 2_f64.powi(-50));
        for workers in [1, 20] {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.condense = true;
            let err = c
                .stage(1., &c.initial(), 1., &[], &Backend::Sparse)
                .unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
            assert_eq!(c.newton_timing().condense_fallbacks, 1);
        }
        Ok(())
    }

    #[test]
    fn cancelled_hub_with_a_resolved_shunt_uses_the_full_system() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        for _ in 0..512 {
            let leaf = b.private_node();
            b.resistor(hub, leaf, 1.);
        }
        let shunt = 2_f64.powi(-20);
        b.resistor(hub, GROUND, shunt.recip());
        b.current(GROUND, hub, Source::Dc(shunt));
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let mut c = b.build()?;
        c.condense = true;
        let (x, _) = c.stage(1., &c.initial(), 1., &[], &Backend::Sparse)?;
        assert_eq!(x[hub.0], 1.);
        assert!(c.newton_timing().condense_fallbacks > 0);
        Ok(())
    }

    #[test]
    fn parallel_expand_is_bit_exact_for_interleaved_interiors() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        b.diode(hub, GROUND, 1e-14, 0.026);
        b.resistor(hub, GROUND, 1.);
        // Twenty full chunks and a short tail. Each block's two interior
        // nodes are separated by the other blocks' nodes in the full system.
        let count = 20 * BLOCKS_PER_CHUNK + 1;
        let first: Vec<_> = (0..count).map(|_| b.private_node()).collect();
        for &node in &first {
            let last = b.private_node();
            b.resistor(hub, node, 1.);
            b.resistor(node, last, 2.);
            b.resistor(last, GROUND, 4.);
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core.newton_plan.get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, MIN_ELIMINATED).unwrap();
        assert_eq!(plan.blocks.len(), count);
        let slots = plan.full.slots().1;
        let mut values = vec![0.; a.nnz()];
        let mut rhs = vec![-0.; a.dim()];
        for i in 0..a.dim() {
            for s in a.row_slots(i) {
                values[slots[s]] = c.core.g.get(i, a.column_at(s));
            }
        }
        for (i, node) in first[..count - 1].iter().enumerate() {
            rhs[node.0] = (i + 1) as f64;
        }
        let mut state = State::new(plan.clone(), 20)?;
        state.reduce(&values, &rhs, Some(1.), 1, RankPolicy::Strict)?;
        state.solution.push(-0.);
        let mut serial = Vec::new();
        state.expand(a, &values, &rhs, &mut serial, 1, RankPolicy::Strict)?;
        assert!(serial[first[0].0] > 0.);
        for &row in &plan.blocks.last().unwrap().interior {
            assert_eq!(serial[row].to_bits(), (-0_f64).to_bits());
        }
        let mut parallel = vec![f64::NAN; a.dim()];
        state.expand(a, &values, &rhs, &mut parallel, 20, RankPolicy::Strict)?;
        assert_eq!(bits(&serial), bits(&parallel));
        Ok(())
    }

    #[test]
    fn mesh_expansion_checks_reciprocity_and_preserves_negative_zero() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        let leaf = b.private_node();
        b.diode(hub, GROUND, 1e-14, 0.026);
        b.resistor(hub, GROUND, 1.);
        b.resistor(hub, leaf, 1.);
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core.newton_plan.get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, 1).unwrap();
        let slots = plan.full.slots().1;
        let mut values = vec![0.; a.nnz()];
        for i in 0..a.dim() {
            for s in a.row_slots(i) {
                values[slots[s]] = c.core.g.get(i, a.column_at(s));
            }
        }
        let mut state = State::new(plan.clone(), 1)?;
        let rhs = [-0.; 2];
        state.reduce(&values, &rhs, Some(1.), 1, RankPolicy::Strict)?;
        state.solution.push(-0.);
        let mut x = vec![];
        state.expand(a, &values, &rhs, &mut x, 1, RankPolicy::Strict)?;
        assert_eq!(bits(&x), bits(&rhs));
        // The interior residual alone is blind to the reverse coupling.
        values[slots[a.slot(hub.0, leaf.0)]] = -2.;
        assert!(state
            .expand(a, &values, &rhs, &mut x, 1, RankPolicy::Strict)
            .is_err());
        state.expand(a, &values, &rhs, &mut x, 1, RankPolicy::InteriorNewton)?;
        assert_eq!(bits(&x), bits(&rhs));
        assert!(state
            .expand(a, &values, &rhs, &mut x, 1, RankPolicy::NonlinearNewton)
            .is_err());
        values[slots[a.slot(hub.0, leaf.0)]] = -1.;
        state.outputs[0].r[0] = f64::INFINITY;
        assert!(state
            .expand(a, &values, &rhs, &mut x, 1, RankPolicy::InteriorNewton)
            .is_err());
        Ok(())
    }

    fn square<const N: usize>(rows: [[f64; N]; N]) -> Square {
        let mut d = [[0.; MAX_INTERIOR]; MAX_INTERIOR];
        for (dst, row) in d.iter_mut().zip(rows) {
            dst[..N].copy_from_slice(&row);
        }
        d
    }

    fn packed_lu(lu: &Square, n: usize) -> Vec<f64> {
        lu[..n].iter().flat_map(|row| &row[..n]).copied().collect()
    }

    fn check_residual(d: &Square, b: &Interior, x: &Interior, n: usize) {
        let mut max_error = 0_f64;
        let mut scale = 0_f64;
        for i in 0..n {
            let mut dx = 0.;
            let mut row_sum = 0.;
            for (&v, &xi) in d[i][..n].iter().zip(x) {
                dx += v * xi;
                row_sum += (v * xi).abs();
            }
            assert!(dx.is_finite() && row_sum.is_finite());
            max_error = max_error.max((dx - b[i]).abs());
            scale = scale.max(row_sum);
        }
        assert!(
            max_error <= 8. * f64::EPSILON * scale,
            "{max_error:e} vs {scale:e}"
        );
    }

    #[test]
    fn rook_distinct_permutations() -> Result<()> {
        let d = square([[1., 4., 0.5], [2., 1., 8.], [3., 0.25, 1.]]);
        let mut b = [0.; MAX_INTERIOR];
        b[..3].copy_from_slice(&[1., -2., 0.5]);
        let mut lu = d;
        let mut rook = Rook::default();
        rook.factor(&mut lu, 3)?;
        assert_eq!(rook.p[..3], [2, 0, 1]);
        assert_eq!(rook.q[..3], [0, 1, 2]);
        let x = rook.solve(&packed_lu(&lu, 3), 3, &b);
        for (&v, exact) in x.iter().zip([90_f64 / 343., 78. / 343., -118. / 343.]) {
            assert!(v.to_bits().abs_diff(exact.to_bits()) <= 4, "{v} vs {exact}");
        }
        check_residual(&d, &b, &x, 3);
        Ok(())
    }

    #[test]
    fn rook_random_unsymmetric() -> Result<()> {
        let mut seed = 0x145a_37c5_4b90_f781_u64;
        let mut draw = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let sign = if seed & 1 == 0 { 1. } else { -1. };
            sign * 10_f64.powf(15. * (seed >> 11) as f64 / (1u64 << 53) as f64 - 12.)
        };
        let mut different = 0;
        for n in 1..=MAX_INTERIOR {
            for _ in 0..1000 {
                let mut d = [[0.; MAX_INTERIOR]; MAX_INTERIOR];
                let mut b = [0.; MAX_INTERIOR];
                for i in 0..n {
                    for v in &mut d[i][..n] {
                        *v = draw();
                    }
                    b[i] = draw();
                }
                let mut lu = d;
                let mut rook = Rook::default();
                rook.factor(&mut lu, n)?;
                different += usize::from(rook.p != rook.q);
                check_residual(&d, &b, &rook.solve(&packed_lu(&lu, n), n, &b), n);
            }
        }
        assert!(different > 0);
        Ok(())
    }

    fn rook_rows(gap: f64) -> [[f64; 3]; 3] {
        // The search walks columns 0 -> 1 -> 2 before taking the 8.
        // After both permutations the last pivot is gap/4, with a
        // cancellation bound of 3/2 + 3*gap/4 for nonnegative gaps.
        [[1., 2., 0.], [0., 1., 2. + gap], [0., 4., 8.]]
    }

    #[test]
    fn rook_multi_step_search_rejects_unresolved_last_pivot() -> Result<()> {
        let mut rook = Rook::default();
        for gap in [0., 4. * PIVOT_TAU] {
            let mut lu = square(rook_rows(gap));
            assert!(rook.factor(&mut lu, 3).is_err());
            assert_eq!(lu[2][2], gap / 4.);
        }
        let gap = 8. * PIVOT_TAU;
        let d = square(rook_rows(gap));
        let mut lu = d;
        let scale = rook.factor(&mut lu, 3)?;
        assert_eq!(rook.p[..3], [2, 0, 1]);
        assert_eq!(rook.q[..3], [2, 1, 0]);
        assert_eq!(lu[2][2], gap / 4.);
        assert_eq!(scale[2][2], 1.5 + 0.75 * gap);
        let mut b = [0.; MAX_INTERIOR];
        b[..3].copy_from_slice(&[5., 8. + 3. * gap, 32.]);
        let (x, bounds) = rook.solve_scaled(&packed_lu(&lu, 3), &scale, 3, &b);
        assert_eq!(bits(&x[..3]), bits(&[1., 2., 3.]));
        check_residual(&d, &b, &x, 3);
        for i in 0..3 {
            assert!(bounds[i].is_finite() && bounds[i] >= x[i].abs());
        }
        let zero = rook.solve(&packed_lu(&lu, 3), 3, &[-0.; MAX_INTERIOR]);
        assert_eq!(bits(&zero[..3]), bits(&[-0.; 3]));
        Ok(())
    }

    #[test]
    fn rook_guards_and_ties() -> Result<()> {
        let mut rook = Rook::default();
        let mut lu = square([[0., 1.], [2., 0.]]);
        rook.factor(&mut lu, 2)?;
        assert_eq!(rook.p[..2], [1, 0]);
        for v in [1., 1. + f64::EPSILON, f64::NAN, f64::INFINITY] {
            assert!(rook.factor(&mut square([[1., 1.], [1., v]]), 2).is_err());
        }
        rook.factor(&mut square([[1e2, 0.], [0., 1e-12]]), 2)?;
        rook.factor(&mut square([[2., -2.], [-2., 1.]]), 2)?;
        assert_eq!(rook.p[..2], [0, 1]);
        assert_eq!(rook.q[..2], [0, 1]);
        rook.factor(&mut square([[1., 4., -4.], [1., 2., 0.], [0., 0., 1.]]), 3)?;
        assert_eq!((rook.p[0], rook.q[0]), (0, 1));
        Ok(())
    }

    // Each n-row interior shares the final m boundary rows.
    fn dense_plan(a: &Matrix, n: usize, m: usize) -> Result<(Arc<Plan>, Vec<f64>)> {
        let full = NewtonPlan::analyze(a)?;
        let (_, slots) = full.slots();
        let mut values = vec![0.; a.nnz()];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                values[slots[a.slot(i, j)]] = v;
            }
        }
        let mut blocks = Vec::new();
        for start in (0..a.dim() - m).step_by(n) {
            let interior: Vec<_> = (start..start + n).collect();
            let boundary: Vec<_> = (a.dim() - m..a.dim()).collect();
            let nodes = interior.iter().chain(&boundary);
            let mut entries = Vec::new();
            for (i, &r) in nodes.clone().enumerate() {
                for (j, &c) in nodes.clone().enumerate() {
                    if (i < n || j < n) && a.get(r, c) != 0. {
                        entries.push((i, j, slots[a.slot(r, c)]));
                    }
                }
            }
            blocks.push(Block {
                kind: Kind::Dense,
                interior,
                boundary,
                branches: vec![],
                order: vec![],
                entries,
            });
        }
        Ok((
            Arc::new(Plan::from_blocks(a, &full, blocks, n).unwrap()),
            values,
        ))
    }

    fn check_dense_warning<const N: usize>(
        rows: [[f64; N]; N],
        n: usize,
        expected: &[f64],
        expected_scale: f64,
    ) -> Result<()> {
        let mut a = Matrix::new(N);
        for (i, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let m = if expected.len() == 1 { 1 } else { 2 };
        let (plan, values) = dense_plan(&a, n, m)?;
        for (workers, policy) in [1, 20].into_iter().flat_map(|workers| {
            [RankPolicy::Strict, RankPolicy::InteriorNewton].map(|policy| (workers, policy))
        }) {
            let mut state = State::new(plan.clone(), workers)?;
            let result = state.try_iteration(
                System {
                    matrix: &a,
                    values: &values,
                    rhs: &[-0.; N],
                    workers,
                },
                Stamp {
                    k: 1.,
                    iter: 0,
                    mode: SparseLuMode::CrossStageRefactor,
                    limited: false,
                    calls: &mut (0, 0),
                },
                &mut Vec::new(),
                policy,
                &mut NewtonTiming::default(),
            );
            assert_eq!(bits(&state.red), bits(expected));
            assert!(state.rank_warning && matches!(result, Iteration::VerifyRank));
            assert_eq!(state.cancel_scales.iter().sum::<f64>(), expected_scale);
            for out in &state.outputs {
                assert_eq!(bits(&out.r[..n]), bits(&[-0.; N][..n]));
            }
        }
        if expected_scale.is_finite() {
            assert!(crate::linear::verify_csc_rank(&a, plan.full.slots().1, &values).is_err());
        }
        Ok(())
    }

    #[test]
    fn dense_schur_cancellation_cannot_supply_a_pivot() -> Result<()> {
        // In CSC order, the first row's only candidate is the rounding
        // error in 1 - 49 * (1 / 49), here from the final dot product.
        let tiny = 2_f64.powi(-53);
        check_dense_warning(
            [
                [49., 0., 0., 1.],
                [0., 1., 0., 1.],
                [49., -1., 0., 0.],
                [0., 0., 1., 0.],
            ],
            2,
            &[0., 1., tiny, 0.],
            2.,
        )?;
        // Forward substitution, with the residual off and on the diagonal.
        check_dense_warning(
            [
                [49., 0., 0., 49.],
                [1., 1., 0., 1.],
                [0., 1., 0., 0.],
                [0., 0., 1., 0.],
            ],
            2,
            &[0., 1., -tiny, 0.],
            2.,
        )?;
        check_dense_warning(
            [
                [49., 0., 49., 0.],
                [1., 1., 1., 0.],
                [0., 1., 0., 0.],
                [0., 0., 0., 1.],
            ],
            2,
            &[-tiny, 0., 0., 1.],
            2.,
        )?;
        // Backward substitution.
        check_dense_warning(
            [
                [64., 49., 0., 1.],
                [0., 49., 0., 1.],
                [64., 0., 0., 0.],
                [0., 0., 1., 0.],
            ],
            2,
            &[0., 1., -tiny, 0.],
            2.,
        )?;
        // The first pivot cancels U[1,2] before either solve.
        check_dense_warning(
            [
                [49., 0., 49., 0., 0.],
                [1., 2., 1., 0., 0.],
                [0., 0., 1., 0., 1.],
                [0., 2., 0., 0., 0.],
                [0., 0., 0., 1., 0.],
            ],
            3,
            &[0., 1., tiny, 0.],
            3.,
        )?;
        // Add a second block where the same cancellation
        // enters L[2,1] and its scale must be divided by the second pivot.
        check_dense_warning(
            [
                [49., 0., 49., 0., 0., 0., 0., 0.],
                [1., 2., 1., 0., 0., 0., 0., 0.],
                [0., 0., 1., 0., 0., 0., 0., 1.],
                [0., 0., 0., 49., 49., 0., 0., 0.],
                [0., 0., 0., 0., 2., 0., 0., 2.],
                [0., 0., 0., 1., 1., 1., 0., 0.],
                [0., 2., 0., 0., 0., 1., 0., 0.],
                [0., 0., 0., 0., 0., 0., 1., 0.],
            ],
            3,
            &[0., 1., 2. * tiny, 0.],
            6.,
        )
    }

    #[test]
    fn rook_trailing_update_carries_cancelled_upper_entry() -> Result<()> {
        // U[1,3] is roundoff, but its scale must reach U[2,3] through L[2,1].
        check_dense_warning(
            [
                [49., 0., 0., 49., 0.],
                [1., 2., 0., 1., 0.],
                [0., 1., 1., 0., 0.],
                [0., 0., 0., 1., 1.],
                [0., 0., 2., 0., 0.],
            ],
            4,
            &[-2_f64.powi(-53)],
            3.,
        )
    }

    #[test]
    fn rook_trailing_update_carries_cancelled_lower_entry() -> Result<()> {
        // Here L[2,1] carries the cancellation into an off-diagonal Schur entry.
        check_dense_warning(
            [
                [49., 49., 0., 0., 0., 0.],
                [0., 2., 0., 1., 0., 0.],
                [1., 1., 1., 0., 0., 0.],
                [0., 0., 0., 1., 0., 1.],
                [0., 0., 1., 0., 0., 0.],
                [0., 0., 0., 0., 1., 0.],
            ],
            4,
            &[0., 1., -2_f64.powi(-54), 0.],
            1.5,
        )
    }

    #[test]
    fn rook_partial_cancellation_keeps_resolved_pivots() -> Result<()> {
        let d = square([
            [1., 1., 1., 1.],
            [1., 1. + 1e-7, 1. + 1e-7, 1.],
            [1., 1. + 1e-7, 1. + 2e-7, 1.],
            [1., 1., 1., 2.],
        ]);
        let mut lu = d;
        let mut rook = Rook::default();
        rook.factor(&mut lu, 4)?;
        let b = [1., 2., 3., 4., 0., 0., 0., 0.];
        check_residual(&d, &b, &rook.solve(&packed_lu(&lu, 4), 4, &b), 4);
        Ok(())
    }

    #[test]
    fn dense_overflowing_majorant_cannot_hide_cancellation() -> Result<()> {
        // The second solution component is zero with infinite scale. Neither
        // the zero U entry nor the zero F entry should spread that infinity.
        let tiny = f64::MIN_POSITIVE;
        check_dense_warning(
            [
                [1., 0., 0., 4.],
                [1., tiny, 0., 4.],
                [0., 0., 49., 1.],
                [-0.25, 0., 49., 0.],
            ],
            3,
            &[2_f64.powi(-53)],
            2.,
        )?;
        // A nonzero F entry does transmit infinity. Even with two resolved
        // diagonal pivots this off-diagonal scale requires verification.
        check_dense_warning(
            [
                [1., 0., 0., 0., 4.],
                [1., tiny, 0., 0., 4.],
                [0., 0., 49., 0., 1.],
                [-0.25, 1., 49., 1., 0.],
                [0., 0., 0., 0., 1.],
            ],
            3,
            &[1., 0., 2_f64.powi(-53), 1.],
            f64::INFINITY,
        )
    }

    #[test]
    fn rook_parallel_permutations_and_chord_preserve_bits() -> Result<()> {
        // One shared hub and enough independent interiors for all 20 workers.
        let count = 20 * BLOCKS_PER_CHUNK + 1;
        let hub = 3 * count;
        let gap = 2_f64.powi(-16);
        let mut a = Matrix::new(hub + 1);
        let mut rhs = vec![1.; a.dim()];
        let mut expected = vec![1.; a.dim()];
        for start in (0..hub).step_by(3) {
            for (i, row) in rook_rows(gap).iter().enumerate() {
                for (j, &v) in row.iter().enumerate() {
                    a.add(start + i, start + j, v);
                }
            }
            a.add(start, hub, 1.);
            a.add(hub, start, -1.);
            let x = (start + 1) as f64;
            expected[start..start + 3].copy_from_slice(&[x, 2., 3.]);
            rhs[start..start + 3].copy_from_slice(&[x + 5., 8. + 3. * gap, 32.]);
            rhs[hub] -= x;
        }
        a.add(hub, hub, 1.);
        a.freeze();
        let (plan, values) = dense_plan(&a, 3, 1)?;
        let zero = vec![-0.; a.dim()];
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            let system = |rhs| System {
                matrix: &a,
                values: &values,
                rhs,
                workers,
            };
            let mut y = Vec::new();
            let mut timing = NewtonTiming::default();
            let stamp = Stamp {
                k: 1.,
                iter: 0,
                mode: SparseLuMode::CrossStageRefactor,
                limited: false,
                calls: &mut (0, 0),
            };
            state.solve(
                system(&rhs),
                &mut y,
                RankPolicy::Strict,
                &mut timing,
                Some(stamp),
            )?;
            assert_eq!(state.red, [1. + count as f64]);
            let solution = bits(&y);
            state.solve(system(&zero), &mut y, RankPolicy::Strict, &mut timing, None)?;
            Ok((solution, bits(&y)))
        };
        let serial = run(1)?;
        assert_eq!(serial, (bits(&expected), bits(&zero)));
        for workers in [2, 7, 20] {
            assert_eq!(serial, run(workers)?, "{workers} workers");
        }
        Ok(())
    }

    #[test]
    fn dense_parallel_reduction_preserves_bits_and_negative_zero() -> Result<()> {
        let count = 20 * BLOCKS_PER_CHUNK + 1;
        let hub = 2 * count;
        let mut a = Matrix::new(hub + 1);
        let mut rhs = vec![-0.; a.dim()];
        for i in (0..hub).step_by(2) {
            a.add(i, i, 49.);
            a.add(i, hub, 49.);
            a.add(i + 1, i, 1.);
            a.add(i + 1, i + 1, 2.);
            a.add(i + 1, hub, 1.);
            a.add(hub, i + 1, 2.);
            if i + 2 < hub {
                rhs[i] = (i + 1) as f64;
            }
        }
        a.add(hub, hub, 1.);
        a.freeze();
        let (plan, values) = dense_plan(&a, 2, 1)?;
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            state.reduce(&values, &rhs, Some(1.), workers, RankPolicy::Strict)?;
            state.solution.push(-0.);
            let mut y = Vec::new();
            state.expand(&a, &values, &rhs, &mut y, workers, RankPolicy::Strict)?;
            assert_eq!(bits(&y[hub - 2..]), bits(&[-0.; 3]));
            Ok((bits(&state.red), bits(&state.rhs_red), bits(&y)))
        };
        let serial = run(1)?;
        for workers in [2, 7, 20] {
            assert_eq!(run(workers)?, serial, "{workers} workers");
        }
        Ok(())
    }

    #[test]
    fn reduced_refactor_updates_only_the_changed_column() -> Result<()> {
        // Independent separator rows have no fill dependencies. Change a
        // single diagonal in the partial last group and leave the rest idle.
        const N: usize = 129;
        let mut matrix = Matrix::new(N);
        for i in 0..N {
            matrix.add(i, i, 1.);
        }
        matrix.freeze();
        let plan = ReducedPlan::analyze(&matrix)?;
        for workers in [1, 20] {
            let mut lu = ReducedLu::new(&matrix, &plan, workers)?;
            let mut values = [1.; N];
            let mut rhs = [-0.; N];
            rhs[N - 1] = 1.;
            let mut y = Vec::new();
            let mut calls = (0, 0);
            for (iter, d) in [1., 2., 4., 1.].into_iter().enumerate() {
                values[N - 1] = d;
                lu.solve(
                    System {
                        matrix: &matrix,
                        values: &values,
                        rhs: &rhs,
                        workers,
                    },
                    &mut y,
                    &mut Trial {
                        stamp: Some(Stamp {
                            k: 1.,
                            iter,
                            mode: SparseLuMode::CrossStageRefactor,
                            limited: false,
                            calls: &mut calls,
                        }),
                        same_reduction: false,
                        changed_schur: None,
                        policy: RankPolicy::Strict,
                        timing: &mut NewtonTiming::default(),
                    },
                )?;
                let mut expected = rhs;
                expected[N - 1] /= d;
                assert_eq!(bits(&y), bits(&expected));
                assert_eq!(lu.numeric().stats().updated_columns, iter as u64);
            }
            assert_eq!(calls, (1, 3));
        }
        Ok(())
    }

    #[test]
    fn pivoted_condensed_lu_reuses_only_locked_unchanged_iterations() -> Result<()> {
        // Eliminating row 0 leaves a nonsingular off-diagonal pair. Its
        // structural diagonal forces the static schedule to fall back to GP.
        let mut a = Matrix::new(3);
        for (i, j, v) in [
            (0, 0, 2.),
            (0, 1, 1.),
            (1, 1, 1.),
            (1, 2, 3.),
            (2, 1, 2.),
            (2, 2, 1.),
        ] {
            a.add(i, j, v);
        }
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 1, 2)?;
        let slots = plan.full.slots().1;
        values[slots[a.slot(2, 2)]] = 0.;
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            let mut values = values.clone();
            let mut calls = (0, 0);
            let mut y = Vec::new();
            let mut trace = Vec::new();
            for (step, (iter, hit)) in [
                (0, false),
                (1, true),
                (2, false),
                (3, true),
                (4, false),
                (0, false),
                (1, true),
            ]
            .into_iter()
            .enumerate()
            {
                values[slots[a.slot(1, 1)]] = if step < 2 { 0. } else { -0. };
                let b = step as f64 + 1.;
                let before = calls;
                let m = state.solve(
                    System {
                        matrix: &a,
                        values: &values,
                        rhs: &[4., 3. * b, 4.],
                        workers,
                    },
                    &mut y,
                    RankPolicy::Strict,
                    &mut NewtonTiming::default(),
                    Some(Stamp {
                        k: 1.,
                        iter,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut calls,
                    }),
                )?;
                assert_eq!(m.reused_factor, hit, "step {step}");
                assert_eq!(before == calls, hit);
                assert_eq!(bits(&y), bits(&[1., 2., b]));
                trace.extend(bits(&y));
            }
            Ok((trace, calls))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn dirty_gathers_count_jobs_including_a_partial_tail() {
        for size in [VALUE_JOB, PAR_MIN_VALUES] {
            let mut dirty = DirtySlots::new(4 * size + 1);
            assert_eq!(dirty.cap_lanes(20, size), 1);
            for slot in [0, 64, size - 1, size, 4 * size] {
                dirty.mark(slot);
            }
            assert_eq!(dirty.cap_lanes(20, size), 3);
            assert_eq!(dirty.cap_lanes(2, size), 2);
            assert_eq!(dirty.cap_lanes(1, size), 1);
        }
    }

    #[test]
    fn fast_gather_retains_strict_only_cancellation_across_dirty_refresh() -> Result<()> {
        // Eliminating row 0 leaves a resolved, coupled diagonal small
        // enough for Strict to require verification.
        let gap = 2_f64.powi(-28);
        let mut a = Matrix::new(3);
        for (i, row) in [[1., 1., 0.], [1., 1. + gap, 1.], [0., 1., 2.]]
            .iter()
            .enumerate()
        {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 1, 2)?;
        let slots = plan.full.slots().1;
        let mut state = State::new(plan.clone(), 1)?;
        let fast = RankPolicy::InteriorNewton;
        for (i, diag) in [2., 3.].into_iter().enumerate() {
            values[slots[a.slot(2, 2)]] = diag;
            assert!(state.refresh_stamp(&values, i != 0, fast));
            state.reduce(&values, &[-0.; 3], Some(1.), 1, fast)?;
            assert!(state.has_strict_cancel && !state.has_fast_cancel);
            assert_eq!(state.cancel_scales[0], 2. + gap);
            state.reduction = Some((1_f64.to_bits(), fast));
        }
        assert!(state.cancellation_warning(3, 1, RankPolicy::Strict)?);
        values[slots[a.slot(1, 1)]] = 2.;
        assert!(state.refresh_stamp(&values, true, fast));
        state.reduce(&values, &[-0.; 3], Some(1.), 1, fast)?;
        assert!(!state.has_strict_cancel && !state.has_fast_cancel);
        Ok(())
    }

    #[test]
    fn checked_chord_rebuilds_deferred_dense_bounds() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(0, 1, 1.);
        a.add(1, 0, -1.);
        a.add(1, 1, 4.);
        a.freeze();
        let (plan, values) = dense_plan(&a, 1, 1)?;
        let mut state = State::new(plan, 1)?;
        let mut calls = (0, 0);
        let mut timing = NewtonTiming::default();
        let mut y = Vec::new();
        for (iter, policy) in [
            RankPolicy::InteriorNewton,
            RankPolicy::InteriorNewton,
            RankPolicy::Strict,
            RankPolicy::InteriorNewton,
        ]
        .into_iter()
        .enumerate()
        {
            let stamp = (iter == 0 || iter == 3).then_some(Stamp {
                k: 1.,
                iter,
                mode: SparseLuMode::CrossStageRefactor,
                limited: false,
                calls: &mut calls,
            });
            state.solve(
                System {
                    matrix: &a,
                    values: &values,
                    rhs: &[-0.; 2],
                    workers: 1,
                },
                &mut y,
                policy,
                &mut timing,
                stamp,
            )?;
            assert_eq!(bits(&y), bits(&[-0.; 2]));
            let output = &state.outputs[0];
            assert_eq!(output.checked_scales, iter >= 2);
            assert_eq!(state.reduction.unwrap().1 == RankPolicy::Strict, iter >= 2);
            assert_eq!(output.data[output.scale_offset], 0.5);
        }
        assert_eq!(calls, (1, 0));
        Ok(())
    }

    #[test]
    fn signed_zero_change_in_eliminated_slot_invalidates_reuse() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(0, 1, 1.);
        a.add(1, 0, -1.);
        a.add(1, 1, 4.);
        a.freeze();
        let (plan, mut values) = dense_plan(&a, 1, 1)?;
        let slot = plan.full.slots().1[a.slot(0, 1)];
        for workers in [1, 20] {
            let mut state = State::new(plan.clone(), workers)?;
            let mut calls = (0, 0);
            let mut y = vec![];
            for (i, zero) in [0., 0., -0., -0.].into_iter().enumerate() {
                // The separator diagonal is 4 for either sign of E.
                values[slot] = zero;
                let before = calls;
                let m = state.solve(
                    System {
                        matrix: &a,
                        values: &values,
                        rhs: &[-0.; 2],
                        workers,
                    },
                    &mut y,
                    RankPolicy::Strict,
                    &mut NewtonTiming::default(),
                    Some(Stamp {
                        k: 1.,
                        iter: 0,
                        mode: SparseLuMode::CrossStageRefactor,
                        limited: false,
                        calls: &mut calls,
                    }),
                )?;
                assert_eq!(state.red, [4.]);
                assert_eq!(m.reused_factor, i % 2 == 1);
                assert_eq!(calls == before, m.reused_factor);
                assert_eq!(bits(&y), bits(&[-0.; 2]));
            }
        }
        Ok(())
    }

    #[test]
    fn five_by_five_condensation_and_chord_are_bit_exact() -> Result<()> {
        let hub = 5 * (4 * BLOCKS_PER_CHUNK + 1);
        let mut a = Matrix::new(hub + 1);
        let mut expected = vec![1.; a.dim()];
        for start in (0..hub).step_by(5) {
            for (i, value) in expected.iter_mut().enumerate().skip(start).take(5) {
                a.add(i, i, 8.);
                if i > start {
                    a.add(i, i - 1, -2.);
                }
                *value = (i % 5 + 1) as f64;
            }
            a.add(start, hub, -1.);
            a.add(hub, start, -1.);
        }
        a.add(hub, hub, 512.);
        a.freeze();
        let rhs = a.product(&expected);
        let (plan, values) = dense_plan(&a, 5, 1)?;
        let run = |workers| -> Result<_> {
            let mut state = State::new(plan.clone(), workers)?;
            let mut y = Vec::new();
            let mut timing = NewtonTiming::default();
            let system = |rhs| System {
                matrix: &a,
                values: &values,
                rhs,
                workers,
            };
            let stamp = Stamp {
                k: 1.,
                iter: 0,
                mode: SparseLuMode::CrossStageRefactor,
                limited: false,
                calls: &mut (0, 0),
            };
            state.solve(
                system(&rhs),
                &mut y,
                RankPolicy::Strict,
                &mut timing,
                Some(stamp),
            )?;
            assert_eq!(timing.condensed_rows, hub);
            let solution = bits(&y);
            let zero = vec![-0.; a.dim()];
            state.solve(system(&zero), &mut y, RankPolicy::Strict, &mut timing, None)?;
            Ok((solution, bits(&y)))
        };
        let serial = run(1)?;
        assert_eq!(serial, (bits(&expected), bits(&vec![-0.; a.dim()])));
        for workers in [4, 20] {
            assert_eq!(run(workers)?, serial);
        }
        Ok(())
    }

    #[test]
    fn small_private_blocks_match_full_width_on_restamp_and_chord() -> Result<()> {
        for n in 1..=5 {
            let mut block = Block {
                kind: Kind::Dense,
                interior: (0..n).collect(),
                boundary: (n..n + 3).collect(),
                branches: vec![],
                order: vec![],
                entries: vec![],
            };
            let mut values = vec![];
            for i in 0..n + 3 {
                for j in 0..n + 3 {
                    if (i < n || j < n) && (i < n && j < n || i != j + 2) {
                        block.entries.push((i, j, values.len()));
                        // The two-row case needs both row and column swaps.
                        values.push(if i < n.min(2) && j < n.min(2) {
                            [[-1., 2.], [3., 9.]][i][j]
                        } else if i == j {
                            5.
                        } else {
                            (i as f64 - j as f64) / 7.
                        });
                    }
                }
            }
            let mut small = Output::new(&block);
            let mut full = Output::new(&block);
            assert!(std::mem::size_of::<Output>() <= 512);
            assert_eq!(small.data.len(), n * n + 2 * n * 3 + 2 * 3 * 3);
            for (stamp, rhs) in [
                (true, [1., -3., 2., 0.5, -0.]),
                (false, [-0.; 5]),
                (true, [0., -0., -0., 0., 1.]),
            ] {
                let input = if stamp { values.as_slice() } else { &[] };
                small.dense(&block, input, &rhs, stamp.then_some(RankPolicy::Strict))?;
                full.dense_sized::<MAX_INTERIOR>(
                    &block,
                    input,
                    &rhs,
                    stamp.then_some(RankPolicy::Strict),
                )?;
                let trace = |out: &Output| {
                    let mut result = bits(&out.data);
                    result.extend(bits(&out.r));
                    for term in &out.transfer[..block.boundary.len()] {
                        result.push(term.unwrap().to_bits());
                    }
                    result.extend(bits(&out.expand(&block, &[-0.; 8])));
                    result
                };
                assert_eq!(trace(&small), trace(&full));
                values[0] = 16.;
            }
            values[0] = f64::NAN;
            assert!(small
                .dense(&block, &values, &[0.; 5], Some(RankPolicy::Strict))
                .is_err());
        }
        Ok(())
    }

    #[test]
    fn dense_missing_entries_chord_and_signed_zero() -> Result<()> {
        let block = Block {
            kind: Kind::Dense,
            interior: vec![0, 1],
            boundary: vec![2, 3],
            branches: vec![],
            order: vec![],
            entries: vec![
                (0, 0, 0),
                (0, 2, 4),
                (1, 1, 2),
                (1, 2, 5),
                (1, 3, 6),
                (2, 1, 3),
                (3, 0, 1),
            ],
        };
        let values = [2., -1., 4., 3., 2., 4., 8.];
        let mut out = Output::new(&block);
        out.dense(&block, &values, &[6., 8., 0., 0.], Some(RankPolicy::Strict))?;
        assert_eq!(out.data[..2], [3., 6.]);
        assert_eq!(out.data[2..4], [-1., 0.]);
        assert_eq!(out.transfer[..2], [Some(-6.), Some(3.)]);
        let x = out.expand(&block, &[0., 0., 1., 2.]);
        assert_eq!(x[..2], [2., -3.]);
        // A chord reads no CSC entries. Refresh only F on the next stamp
        // and confirm its replacement is used on the following RHS.
        out.dense(&block, &[], &[4., 12., 0., 0.], None)?;
        assert_eq!(out.transfer[..2], [Some(-9.), Some(2.)]);
        let mut changed = values;
        changed[3] = -2.;
        out.dense(
            &block,
            &changed,
            &[4., 12., 0., 0.],
            Some(RankPolicy::Strict),
        )?;
        out.dense(&block, &[], &[6., 8., 0., 0.], None)?;
        assert_eq!(out.transfer[..2], [Some(4.), Some(3.)]);
        out.dense(&block, &[], &[-0.; 4], None)?;
        let x = out.expand(&block, &[-0.; 4]);
        assert_eq!(bits(&x[..2]), bits(&[-0.; 2]));
        for term in &out.transfer[..2] {
            assert_eq!((-0. + term.unwrap()).to_bits(), (-0_f64).to_bits());
        }
        Ok(())
    }

    pub(in crate::circuit) fn enrollment(mut b: CircuitBuilder, count: usize) -> Result<()> {
        let input = b.node("in");
        b.voltage(input, GROUND, Source::Dc(1.));
        let add = |b: &mut CircuitBuilder, p| -> Result<Node> {
            let first = Node(b.init.len());
            b.add_osdi_instance("series", &[], &[], &[], &[p, GROUND], 25.)?;
            assert_eq!(b.init.len(), first.0 + count);
            Ok(first)
        };
        let first = add(&mut b, input)?;
        let ic = add(&mut b, input)?;
        b.spice_ic(ic, 0.01);
        let shared = add(&mut b, input)?;
        add(&mut b, shared)?;
        let outside = b.node("outside");
        let row = add(&mut b, input)?;
        let col = add(&mut b, input)?;
        b.vccs(row, GROUND, outside, GROUND, 1.);
        b.vccs(outside, GROUND, col, GROUND, 1.);
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        let full = NewtonPlan::analyze(a)?;
        let blocks = Plan::blocks(&c, a, &full);
        assert_eq!(
            blocks.iter().any(|b| b.interior.contains(&first.0)),
            count == 7
        );
        for node in [ic, shared, row, col] {
            let block = blocks
                .iter()
                .find(|b| b.interior.contains(&(node.0 + 1)))
                .unwrap();
            assert_eq!(block.interior.len(), count - 1);
            assert!(block.boundary.contains(&node.0));
        }
        Ok(())
    }

    pub(in crate::circuit) fn devices(
        mut b: CircuitBuilder,
        count: usize,
        mesh: usize,
    ) -> Result<()> {
        let input = b.node("in");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.01)]));
        for _ in 0..count {
            let pad = b.private_node();
            b.add_osdi_instance("series", &[], &[], &[], &[input, pad], 25.)?;
            b.resistor(pad, GROUND, 1024.);
            b.capacitor(pad, GROUND, 1e-12);
        }
        if mesh > 0 {
            chains(&mut b, input, mesh);
        }
        let c = b.build()?;
        for tral in [None, Some(Default::default())] {
            let run = |condense, osdi_workers| -> Result<_> {
                let config = Config {
                    condense,
                    tral,
                    osdi_workers,
                    backend: Backend::Sparse,
                    method: Method::BackwardEuler,
                    initial_step: 5e-12,
                    max_step: 5e-12,
                    adaptive: false,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                assert_eq!(sim.circuit.tral.is_some(), tral.is_some());
                sim.step(20e-12)?;
                let mut trace = sim.x.to_vec();
                let mark = sim.snapshot()?;
                for _ in 0..2 {
                    sim.step(20e-12)?;
                    trace.extend_from_slice(&sim.x);
                }
                let timing = sim.circuit.newton_timing();
                let dense = if tral.is_some() { 0 } else { count };
                let eliminated = if condense { mesh + 2 * dense } else { 0 };
                assert_eq!(timing.condensed_rows, eliminated);
                assert_eq!(timing.condense_fallbacks, 0);
                {
                    let w = sim.circuit.workspace.lock().unwrap();
                    assert_eq!(w.condense_active(), eliminated > 0);
                    if let Some(state) = &w.condense {
                        let plan = &state.plan;
                        assert_eq!(plan.matrix.dim(), sim.x.len() - eliminated);
                        assert_eq!(
                            plan.blocks.iter().filter(|b| b.kind == Kind::Dense).count(),
                            dense
                        );
                        assert!(plan
                            .blocks
                            .windows(2)
                            .all(|p| p[0].interior[0] < p[1].interior[0]));
                        assert!(timing.chord_solves > 0);
                    }
                }
                if condense && osdi_workers == 1 {
                    let hash = sim.trajectory_hash;
                    sim.restore(&mark)?;
                    for expected in trace[sim.x.len()..].chunks(sim.x.len()) {
                        sim.step(20e-12)?;
                        assert_eq!(bits(&sim.x), bits(expected));
                    }
                    assert_eq!(hash, sim.trajectory_hash);
                }
                Ok(trace)
            };
            let reference = run(false, 1)?;
            let first = run(true, 1)?;
            for (&x, &y) in first.iter().zip(&reference) {
                assert!((x - y).abs() <= 1e-9 * y.abs(), "{x:e} vs {y:e}");
            }
            if tral.is_some() && mesh == 0 {
                assert_eq!(bits(&first), bits(&reference));
            }
            for workers in [2, 7, 20] {
                assert_eq!(bits(&first), bits(&run(true, workers)?));
            }
        }
        Ok(())
    }

    pub(in crate::circuit) fn compare(b: CircuitBuilder, osdi: bool, uic: bool) -> Result<()> {
        let c = network(b, 600, osdi, uic)?;
        let probe = c.node("probe").unwrap();
        let run = |condense, osdi_workers| -> Result<_> {
            let config = Config {
                condense,
                osdi_workers,
                uic,
                backend: Backend::Sparse,
                method: Method::BackwardEuler,
                initial_step: 5e-12,
                max_step: 5e-12,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            if uic {
                assert_eq!(sim.voltage(probe), 0.01);
            }
            let mut trace = Vec::new();
            for _ in 0..3 {
                sim.step(20e-12)?;
                trace.extend_from_slice(&sim.x);
            }
            assert!(sim.voltage(probe) > 0.);
            let timing = sim.circuit.newton_timing();
            if condense {
                let eliminated = if uic { 599 } else { 600 };
                assert_eq!(timing.condensed_rows, eliminated);
                assert_eq!(timing.condense_fallbacks, 0);
                let plan = c.core.condense_plan.get().unwrap().as_ref().unwrap();
                assert_eq!(plan.matrix.dim(), sim.x.len() - eliminated);
                assert_eq!(plan.kept.contains(&probe.0), uic);
                if osdi {
                    assert!(timing.chord_solves > 0);
                }
            }
            Ok(trace)
        };
        let reference = run(false, 1)?;
        let first = run(true, 1)?;
        for (&x, &y) in first.iter().zip(&reference) {
            assert!((x - y).abs() <= 1e-9 * y.abs(), "{x:e} vs {y:e}");
        }
        for workers in [2, 7, 20] {
            assert_eq!(bits(&first), bits(&run(true, workers)?));
        }
        Ok(())
    }

    #[test]
    fn diode_chains_and_interior_probe() -> Result<()> {
        compare(CircuitBuilder::new(), false, false)
    }

    #[test]
    fn uic_excludes_initial_condition() -> Result<()> {
        compare(CircuitBuilder::new(), false, true)
    }

    #[test]
    fn cutoff_and_dc() -> Result<()> {
        for count in [511, 512] {
            let mut c = network(CircuitBuilder::new(), count, false, false)?;
            let backend = Backend::Sparse;
            let dc = c.dc(1e-10, &backend)?;
            let reference = c.stage(2e-10, &dc, 1e10, &[], &backend)?.0;
            assert!(c.core.condense_plan.get().is_none());
            c.condense = true;
            assert_eq!(bits(&dc), bits(&c.dc(1e-10, &backend)?));
            assert!(c.core.condense_plan.get().is_none());
            let x = c.stage(2e-10, &dc, 1e10, &[], &backend)?.0;
            assert_eq!(c.core.condense_plan.get().unwrap().is_some(), count == 512);
            if count == 511 {
                assert_eq!(bits(&reference), bits(&x));
            } else {
                assert_eq!(c.newton_timing().condensed_rows, count);
            }
        }
        Ok(())
    }

    #[test]
    fn condensed_restamp_reuses_only_a_matching_unlimited_factor() -> Result<()> {
        let c = network(CircuitBuilder::new(), 640, false, false)?;
        let run = |workers, mode| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let guess = c.initial();
            c.stage(0., &guess, 1e10, &[], &Backend::Sparse)?;
            c.reset_replay_caches();
            let mut w = c.workspace.lock().unwrap();
            let mut trace = Vec::new();
            for (step, (iter, k, limited, hit)) in [
                (0, 1e10, false, false),
                (0, 1e10, false, true),
                (1, 1e10, true, false),
                (4, 1e10, false, false),
                (0, 2e10, false, false),
                (1, 2e10, false, true),
            ]
            .into_iter()
            .enumerate()
            {
                let eq = Equation::Transient(k, &[]);
                w.direct_csc = true;
                w.stamp_newton(&c, step as f64 * 1e-11, &guess, eq, None, true);
                assert!(!w.direct_factor_current(k));
                w.limited = limited;
                let before = w.lu_calls;
                let (y, m) =
                    w.solve_iteration(eq, &Backend::Sparse, iter, true, mode, &mut None)?;
                let expected = hit && mode == SparseLuMode::CrossStageRefactor;
                assert_eq!(m.reused_factor, expected, "step {step}");
                assert_eq!(w.lu_calls == before, expected);
                assert_eq!(w.timing.condensed_rows, 640);
                assert_eq!(w.timing.condense_fallbacks, 0);
                trace.push(bits(&y));
            }
            assert_ne!(trace[0], trace[1]);
            Ok(trace)
        };
        let reference = run(1, SparseLuMode::FullFactorPerStage)?;
        for workers in [1, 20] {
            assert_eq!(reference, run(workers, SparseLuMode::CrossStageRefactor)?);
        }
        Ok(())
    }

    #[test]
    fn certified_condensed_chord_solves_the_defect_once() -> Result<()> {
        let c = network(CircuitBuilder::with_mock_resistor()?, 640, true, false)?;
        let run = |osdi_workers, sparse_lu_mode| -> Result<_> {
            let h = 2f64.powi(-38);
            let config = Config {
                condense: true,
                tral: Some(crate::TralConfig {
                    certify: true,
                    ..Default::default()
                }),
                osdi_workers,
                sparse_lu_mode,
                backend: Backend::Sparse,
                method: Method::BackwardEuler,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            for _ in 0..6 {
                sim.step(8. * h)?;
                trace.extend(bits(&sim.x));
                trace.extend(bits(sim.accepted_charge()));
                trace.push(sim.trajectory_hash);
            }
            let stats = sim.tral_stats();
            assert!(stats.certify_evals > 0 && stats.latent_hits > 0);
            assert_eq!(stats.defect_wakes, 0);
            let w = sim.circuit.workspace.lock().unwrap();
            assert_eq!(w.timing.condensed_rows, 640);
            assert_eq!(w.timing.condense_fallbacks, 0);
            assert!(w.timing.chord_solves > 0);
            assert_eq!(
                w.condense.as_ref().unwrap().rhs_solves,
                w.timing.chord_solves
            );
            Ok((trace, w.lu_calls))
        };
        let (reference, full) = run(1, SparseLuMode::FullFactorPerStage)?;
        for workers in [1, 20] {
            let (trace, calls) = run(workers, SparseLuMode::CrossStageRefactor)?;
            assert_eq!(reference, trace);
            assert!(calls.0 + calls.1 < full.0 + full.1);
        }
        Ok(())
    }

    #[test]
    fn condensed_chord_requires_same_coefficient_and_full_stamp() -> Result<()> {
        let mut c = network(CircuitBuilder::new(), 512, false, false)?;
        c.condense = true;
        let k = 1e10;
        c.stage(1e-10, &c.initial(), k, &[], &Backend::Sparse)?;
        let mut w = c.workspace.lock().unwrap();
        assert!(w.condense_active());
        assert!(w.direct_factor_current(k));
        assert!(!w.direct_factor_current(k.next_up()));
        let values = &mut w.fused.as_mut().unwrap().values;
        values[0] = values[0].next_up();
        assert!(!w.direct_factor_current(k));
        Ok(())
    }

    #[test]
    fn declined_chord_retains_numeric_lu_for_the_next_stamp() -> Result<()> {
        let mut c = network(CircuitBuilder::new(), 512, false, false)?;
        c.condense = true;
        let k = 1e10;
        c.stage(1e-10, &c.initial(), k, &[], &Backend::Sparse)?;
        let mut w = c.workspace.lock().unwrap();
        assert!(w.direct_factor_current(k));
        w.direct_csc = true;
        w.rhs.fill(f64::NAN);
        let mut delta = Vec::new();
        assert!(w
            .direct_solve(k, &mut delta, RankPolicy::InteriorNewton)
            .unwrap()
            .is_err());
        assert!(!w.direct_factor_current(k));
        let state = w.condense.as_mut().unwrap();
        assert!(state.matches_chord(k));
        assert!(state.reduction.is_none());
        Ok(())
    }

    #[test]
    fn zero_total_falls_back_until_next_newton() -> Result<()> {
        let mut c = network(CircuitBuilder::new(), 512, false, false)?;
        c.condense = true;
        let backend = Backend::Sparse;
        let guess = c.initial();
        c.stage(1e-10, &guess, 1e10, &[], &backend)?;
        let mut w = c.workspace.lock().unwrap();
        let mut bad = Plan::build(&c, &w.matrix, MIN_ELIMINATED).unwrap();
        Arc::get_mut(&mut bad).unwrap().blocks[0].branches.clear();
        w.condense = Some(Box::new(State::new(bad, w.workers)?));
        for i in 0..9 {
            let k = if i < 2 { 1e10 } else { 2e10 };
            let eq = Equation::Transient(k, &[]);
            w.direct_csc = true;
            w.stamp_newton(&c, 1e-10, &guess, eq, None, true);
            assert!(!w.direct_factor_current(k) || i == 8);
            let before = w.lu_calls;
            let (_, m) = w.solve_iteration(
                eq,
                &backend,
                i,
                true,
                SparseLuMode::CrossStageRefactor,
                &mut None,
            )?;
            // First full solve, changed coefficient, forced pivot search.
            assert_eq!(m.reused_factor, !matches!(i, 0 | 2 | 4));
            assert_eq!(w.lu_calls == before, m.reused_factor);
            if i == 2 {
                assert_eq!(w.lu_calls.0, before.0);
            }
            assert_eq!(w.timing.condense_fallbacks, (i + 1).min(8) as u64);
            assert_eq!(w.condense_active(), i < 7);
            assert!(!w.condense.as_ref().unwrap().valid);
        }
        w.prepare_condense(&c, true);
        assert!(w.condense_active());
        Ok(())
    }

    #[test]
    fn gear_retry_restores_reduced_factors() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        b.vccs(x, GROUND, x, GROUND, -1.5);
        b.capacitor(x, GROUND, 1.);
        let input = b.node("in");
        b.diode(input, GROUND, 1e-14, 0.026);
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 0.), (2., 0.), (3., 0.003)]),
        );
        chains(&mut b, input, 600);
        let config = Config {
            condense: true,
            method: Method::Gear2,
            backend: Backend::Sparse,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.step(1.)?;
        assert_eq!(sim.time, 1.);
        let mark = sim.snapshot()?;
        let replay = |sim: &mut Simulator| -> Result<_> {
            let mut hashes = vec![];
            let mut previous_h = 1.;
            let mut last_k = None;
            while sim.time < 2.1 {
                let step = sim.step(2.1)?.0;
                let h = step.end - step.start;
                last_k = Some(if step.method == Method::BackwardEuler {
                    1. / h
                } else {
                    crate::integrate::gear_coefficients(h, previous_h).0
                });
                previous_h = h;
                if step.start == 1. {
                    // The singular Gear stage fails first at the predictor,
                    // then again at the accepted bias before the cutback.
                    assert_eq!(sim.stats.rejection_reasons.newton, 2);
                    assert_eq!(step.end, 1.25);
                }
                hashes.push(sim.trajectory_hash);
            }
            assert_eq!(sim.stats.rejection_reasons.newton, 2);
            assert!(sim
                .circuit
                .workspace
                .lock()
                .unwrap()
                .direct_factor_current(last_k.unwrap()));
            Ok(hashes)
        };
        let first = replay(&mut sim)?;
        sim.restore(&mark)?;
        {
            let w = sim.circuit.workspace.lock().unwrap();
            assert!(!w.condense.as_ref().unwrap().valid);
        }
        assert_eq!(first, replay(&mut sim)?);
        Ok(())
    }

    #[test]
    fn phase_b_cutoffs() {
        for workers in [1, 2, 7, 20] {
            for threshold in [PAR_MIN_BLOCK_CHUNKS, PAR_MIN_VALUES, PAR_MIN_ROWS] {
                assert_eq!(phase_workers(threshold - 1, threshold, workers), 1);
                assert_eq!(phase_workers(threshold, threshold, workers), workers);
            }
        }
    }

    #[test]
    fn pre_step_checkpoint_tracks_config() -> Result<()> {
        let c = network(CircuitBuilder::new(), 2, false, false)?;
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        let default = sim.checkpoint(&[])?;
        sim.config.condense = true;
        let on = sim.checkpoint(&[])?;
        assert_ne!(default.static_params_hash(), on.static_params_hash());
        let tagged = |tag, value| {
            let mut hash = crate::fingerprint::Digest(default.static_params_hash());
            hash.words(&[u64::from_le_bytes(tag), value]);
            hash.0
        };
        assert_eq!(on.static_params_hash(), tagged(*b"CONDENSE", 1));
        for (tag, value) in [(*b"STEPGRID", 8), (*b"CHORDDEP", 2), (*b"TRALCERT", 1)] {
            assert_ne!(on.static_params_hash(), tagged(tag, value));
        }
        assert!(sim.resume(&default).is_err());
        sim.config.condense = false;
        assert!(sim.resume(&on).is_err());
        sim.resume(&default)?;
        Ok(())
    }

    #[test]
    fn eight_node_ladder_exact_rational_and_signed_zero() -> Result<()> {
        let mut block = Block {
            kind: Kind::Mesh,
            interior: (0..8).collect(),
            boundary: vec![8, 9],
            branches: vec![],
            order: vec![],
            entries: vec![],
        };
        let mut prev = Node(8);
        for i in 0..8 {
            block.branch(prev, Node(i)).g = 1.;
            block.branch(Node(i), GROUND).c = 1.;
            prev = Node(i);
        }
        block.branch(prev, Node(9)).g = 1.;
        block.order();
        let mut out = Output::new(&block);
        out.eliminate(&block, 1.)?;
        // D has diagonal 3 and two -1 bands. Integer continuants give
        // the exact endpoint cofactors det(D_7) and 1 over det(D_8).
        let (mut prev, mut det) = (1u64, 3u64);
        for _ in 2..=8 {
            (prev, det) = (det, 3 * det - prev);
        }
        let off = 1. / det as f64;
        let diag = prev as f64 / det as f64;
        assert!(out.data[1].to_bits().abs_diff(off.to_bits()) <= 8);
        assert_eq!(out.data[1].to_bits(), out.data[2].to_bits());
        for i in [0, 3] {
            assert!(out.data[i].to_bits().abs_diff(diag.to_bits()) <= 8);
        }
        for k in 0..8 {
            let weights = (0..10)
                .map(|j| out.weight(k, j, &block))
                .filter(|&w| w != 0.)
                .collect::<Vec<_>>();
            assert_eq!(weights.len(), 2);
            assert!(weights.iter().all(|&w| w > 0. && w <= 1.));
        }
        // Make the first link purely capacitive and use k=0. The
        // nonincident RHS stays negative zero even with a positive RHS
        // on the other side of the open link.
        let e = block.branch(Node(0), Node(1));
        e.g = 0.;
        e.c = 1.;
        out.eliminate(&block, 0.)?;
        let mut rhs = [-0.; 10];
        rhs[0] = 1.;
        out.move_rhs(&block, &rhs);
        assert_eq!(out.r[1].to_bits(), (-0f64).to_bits());
        Ok(())
    }

    #[test]
    fn rc_wheel_schur_matches_exact_modes_and_open_spokes_fail() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let ports = [(); 4].map(|_| b.private_node());
        let rim = [(); 4].map(|_| b.private_node());
        let hub = b.private_node();
        b.diode(ports[0], GROUND, 1e-14, 0.026);
        for i in 0..4 {
            b.current(GROUND, ports[i], Source::Dc(0.));
            b.resistor(ports[i], rim[i], 1.);
            b.resistor(rim[i], GROUND, 1.);
            b.resistor(rim[i], rim[(i + 1) % 4], 1.);
            b.capacitor(rim[i], hub, 1.);
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core.newton_plan.get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, 1).unwrap();
        assert_eq!(plan.kept, ports.map(|p| p.0));
        assert_eq!(plan.blocks.len(), 1);
        let block = &plan.blocks[0];
        assert_eq!(block.interior.len(), 5);
        assert!(block.interior.contains(&hub.0));
        assert_eq!(block.boundary, plan.kept);

        // Eliminating the capacitive hub leaves the rim's constant mode
        // unchanged. The two dipoles and the alternating mode gain k.
        // Each port has unit coupling, so the Schur update is the inverse
        // of this circulant rim matrix.
        let mut out = Output::new(block);
        for k in [1., 2., 1.] {
            out.eliminate(block, k)?;
            let dipole = 1. / (4. + k);
            let alternating = 1. / (6. + k);
            for i in 0..ports.len() {
                for j in 0..ports.len() {
                    let expected = match i.abs_diff(j) {
                        0 => 0.5 + 2. * dipole + alternating,
                        2 => 0.5 - 2. * dipole + alternating,
                        _ => 0.5 - alternating,
                    } / 4.;
                    let value = out.data[i * ports.len() + j];
                    assert!((value - expected).abs() < 4. * f64::EPSILON);
                    assert_eq!(value.to_bits(), out.data[j * ports.len() + i].to_bits());
                }
            }
        }
        assert!(out.eliminate(block, 0.).is_err());
        Ok(())
    }

    #[test]
    fn partitioned_rc_grid_restamps_and_chords_are_zero_ulp() -> Result<()> {
        // No pendant chains. Every interior grid junction has degree four
        // and the whole grid is a single connected passive component.
        const COLS: usize = 49;
        let mut b = CircuitBuilder::new();
        let grid: Vec<_> = (0..48 * COLS).map(|_| b.private_node()).collect();
        for (i, &v) in grid.iter().enumerate() {
            b.capacitor(v, GROUND, 1.);
            if i % COLS != 0 {
                b.resistor(v, grid[i - 1], 1.);
            }
            if i >= COLS {
                b.resistor(v, grid[i - COLS], 2.);
                b.capacitor(v, grid[i - COLS], 0.25);
            }
        }
        let d = b.private_node();
        b.diode(d, GROUND, 1e-14, 0.026);
        b.resistor(d, GROUND, 1.);
        let c = b.build()?;
        let mut history = c.initial();
        for (i, &node) in grid.iter().enumerate() {
            history[node.0] = 1. + (i % 17) as f64 / 16.;
        }
        let run = |condense, workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.condense = condense;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            let mut chords = Vec::new();
            for k in [1., 2., 1.] {
                let (x, _) = c.stage(1., &c.initial(), k, &history, &Backend::Sparse)?;
                let mut w = c.workspace.lock().unwrap();
                if !condense {
                    assert!(w.condense.is_none());
                    assert_eq!(w.timing.condensed_rows, 0);
                } else {
                    let plan = &w.condense.as_ref().unwrap().plan;
                    assert!(plan.blocks.len().div_ceil(BLOCKS_PER_CHUNK) >= PAR_MIN_BLOCK_CHUNKS);
                    assert!(plan.blocks.iter().any(|b| b.boundary.len() > 2));
                    assert!(plan.blocks.iter().all(|b| {
                        b.interior.len() <= MAX_INTERIOR
                            && b.boundary.len() <= MAX_BOUNDARY
                            && b.boundary
                                .iter()
                                .all(|i| plan.kept.binary_search(i).is_ok())
                    }));
                    assert!(w.timing.condensed_rows > grid.len() / 2);
                    assert!(w.direct_factor_current(k));
                    assert!(!w.direct_factor_current(k.next_up()));
                    let calls = w.lu_calls;
                    w.direct_csc = true;
                    w.rhs.fill(-0.);
                    let mut y = Vec::new();
                    w.direct_solve(k, &mut y, RankPolicy::Strict).unwrap()?;
                    assert_eq!(bits(&y), bits(&w.rhs));
                    w.rhs.copy_from_slice(&history);
                    w.direct_solve(k, &mut y, RankPolicy::Strict).unwrap()?;
                    // Newton may have added a residual correction to x.
                    // Compare each path bitwise across worker counts below.
                    for (&v, &target) in y.iter().zip(&x) {
                        assert!((v - target).abs() < 1e-12);
                    }
                    chords.extend(bits(&y));
                    assert_eq!(w.lu_calls, calls);
                    assert_eq!(w.timing.condense_fallbacks, 0);
                }
                trace.extend(x);
            }
            if condense {
                // Opening all shunts leaves an unreferenced grid. A zero
                // RHS must not conceal its singular common mode.
                let err = c
                    .stage(1., &c.initial(), 0., &[], &Backend::Sparse)
                    .unwrap_err();
                assert!(err.to_string().contains("singular"), "{err}");
                let mut w = c.workspace.lock().unwrap();
                assert!(!w.direct_factor_current(1.));
                assert!(!w.direct_factor_current(0.));
            }
            Ok((trace, chords))
        };
        let (reference, _) = run(false, 1)?;
        assert!(c.core.condense_plan.get().is_none());
        let (serial, chords) = run(true, 1)?;
        for (&v, &target) in serial.iter().zip(&reference) {
            assert!((v - target).abs() < 1e-12, "{v} vs {target}");
        }
        let (parallel, parallel_chords) = run(true, 20)?;
        assert_eq!(bits(&serial), bits(&parallel));
        assert_eq!(chords, parallel_chords);
        assert_eq!(bits(&reference), bits(&run(false, 20)?.0));
        Ok(())
    }

    #[test]
    fn parallel_elements_and_dense_schur() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let l = b.node("l");
        let r = b.node("r");
        b.diode(l, GROUND, 1e-14, 0.026);
        b.current(r, GROUND, Source::Dc(0.));
        b.resistor(l, GROUND, 2.);
        b.resistor(r, GROUND, 4.);
        for i in 0..3 {
            let a = b.private_node();
            let z = b.private_node();
            b.resistor(l, a, 1.);
            b.resistor(a, z, 2.);
            b.resistor(z, a, 4.);
            b.capacitor(z, a, 0.25);
            b.capacitor(a, z, 0.125);
            b.capacitor(a, GROUND, 1. + i as f64);
            b.resistor(z, r, 1.);
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let a = &w.matrix;
        c.core.newton_plan.get_or_init(|| NewtonPlan::analyze(a));
        let plan = Plan::build(&c, a, 1).unwrap();
        assert_eq!(plan.kept, [l.0, r.0]);
        for b in &plan.blocks {
            let link = b.branches.iter().find(|e| (e.a, e.b) == (0, 1)).unwrap();
            assert_eq!((link.g, link.c), (0.75, 0.375));
        }
        let n = a.dim();
        assert!(n <= 20);
        let mut dense = vec![vec![0.; n + 1]; n];
        let mut values = vec![0.; a.nnz()];
        let rhs: Vec<_> = (0..n).map(|i| i as f64 - 3.).collect();
        for i in 0..n {
            dense[i][n] = rhs[i];
            for &(j, _) in a.row(i) {
                let v = c.core.g.get(i, j) + 2. * c.core.q.lin.get(i, j);
                values[plan.full.slots().1[a.slot(i, j)]] = v;
                dense[i][j] = v;
            }
        }
        let mut state = State::new(plan.clone(), 1)?;
        state.reduce(&values, &rhs, Some(2.), 1, RankPolicy::Strict)?;
        // Independent nodal elimination of the augmented dense system.
        for k in 2..n {
            let pivot = dense[k].clone();
            for (i, row) in dense.iter_mut().enumerate() {
                if i != k {
                    let ratio = row[k] / pivot[k];
                    for (v, p) in row.iter_mut().zip(&pivot) {
                        *v -= ratio * p;
                    }
                }
            }
        }
        let slots = plan.symbolic.slots().1;
        for (i, row) in dense[..2].iter().enumerate() {
            assert!((row[n] - state.rhs_red[i]).abs() <= 1e-12);
            for (j, &v) in row[..2].iter().enumerate() {
                assert!((v - state.red[slots[plan.matrix.slot(i, j)]]).abs() <= 1e-12);
            }
        }
        let mut y = Vec::new();
        state.solution = vec![1., -2.];
        state.expand(a, &values, &rhs, &mut y, 1, RankPolicy::Strict)?;
        values[plan.full.slots().1[a.slot(2, 2)]] += 1.;
        assert!(state
            .expand(a, &values, &rhs, &mut y, 1, RankPolicy::Strict)
            .is_err());
        Ok(())
    }
}
