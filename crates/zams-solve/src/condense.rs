//! Local Schur complements of passive chains and private OSDI rows after the full Newton stamp.
//! The topology and gather lists are shared. Only a workspace owns numerical
//! admittances, elimination records and the reduced factorization.
#![forbid(unsafe_code)]

use super::*;
use crate::linear::{
    parallel, parallel_chunks, parallel_jobs, rank_threshold, schur_warning_threshold, NewtonPlan,
    CHUNK_CSC, CHUNK_ROWS,
};
use crate::sparse_lu::{match_columns, CscPattern};
use std::sync::{atomic::Ordering, OnceLock};

const MAX_INTERIOR: usize = 8;
const MAX_BOUNDARY: usize = 10;
const MIN_ELIMINATED: usize = 512;
const BLOCKS_PER_CHUNK: usize = 64;
const PAR_MIN_BLOCK_CHUNKS: usize = 4;
const PAR_MIN_VALUES: usize = 16_384;
const PAR_MIN_ROWS: usize = 4_096;
const RESIDUAL_TAU: f64 = 256.0 * f64::EPSILON;
const PIVOT_TAU: f64 = 1024.0 * f64::EPSILON;
const LOCAL: usize = MAX_INTERIOR + MAX_BOUNDARY + 1;
const _: () = {
    assert!(MAX_INTERIOR * MAX_INTERIOR == 64);
    assert!(MAX_INTERIOR * MAX_BOUNDARY == 80);
    assert!(MAX_BOUNDARY * MAX_BOUNDARY == 100);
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

// Each output has a unique writer and reads its terms in block order.
#[derive(Debug, Default)]
struct Gather {
    original: Option<usize>,
    terms: Vec<(usize, usize)>,
}

#[derive(Debug)]
pub(super) struct Plan {
    full: NewtonPlan,
    blocks: Vec<Block>,
    kept: Vec<usize>,
    matrix: Matrix,
    symbolic: OnceLock<Result<NewtonPlan>>,
    values: Vec<Gather>,
    rhs: Vec<Gather>,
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
        let mut resistive = vec![false; n];
        let mut grounded = vec![false; n];
        let mut connect = |p: Node, q: Node, resistor: bool| {
            if p != q {
                for (i, j) in [(p, q), (q, p)] {
                    if i != GROUND {
                        resistive[i.0] |= resistor;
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
            if p == c && q == d && g > 0. {
                connect(p, q, true);
            } else {
                [p, q, c, d].into_iter().for_each(&mut exclude);
            }
        }
        for &(p, q, _) in &core.capacitors {
            connect(p, q, false);
        }
        let (pattern, _) = full.slots();
        for (i, adj) in neighbors.iter_mut().enumerate() {
            adj.sort_unstable();
            adj.dedup();
            let col = &pattern.row_idx[pattern.col_ptr[i]..pattern.col_ptr[i + 1]];
            let expected = |j: usize| i == j || adj.contains(&j);
            candidate[i] &= (resistive[i] || grounded[i])
                && adj.len() <= 2
                && a.row(i).len() == adj.len() + 1
                && a.row(i).iter().all(|&(j, _)| expected(j))
                && col.len() == adj.len() + 1
                && col.iter().copied().all(expected);
        }

        // Walk in smallest-row order. The undirected graph joins any two
        // adjacent candidates, so a boundary can never be another interior.
        let mut seen = vec![false; n];
        let mut owner = vec![None; n];
        let mut blocks = Vec::new();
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
                        boundary.push(j);
                    } else if !seen[j] {
                        seen[j] = true;
                        interior.push(j);
                    }
                }
                cursor += 1;
            }
            boundary.sort_unstable();
            boundary.dedup();
            if interior.len() > MAX_INTERIOR
                // A grounded island needs only local elimination and expansion.
                || (boundary.is_empty() && !interior.iter().any(|&j| grounded[j]))
                || boundary.len() > MAX_BOUNDARY
                || boundary
                    .iter()
                    .any(|&j| a.row(j).binary_search_by_key(&j, |x| x.0).is_err())
            {
                continue;
            }
            interior.sort_unstable();
            for &j in &interior {
                owner[j] = Some(blocks.len());
            }
            blocks.push(Block {
                kind: Kind::Mesh,
                interior,
                boundary,
                branches: vec![],
                order: vec![],
                entries: vec![],
            });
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
            blocks.sort_unstable_by_key(|b| b.interior[0]);
        }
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
        Self::from_blocks(a, full, blocks, minimum)
    }

    fn from_blocks(
        a: &Matrix,
        full: &NewtonPlan,
        blocks: Vec<Block>,
        minimum: usize,
    ) -> Option<Arc<Self>> {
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
        let reduced = NewtonPlan::analyze(&matrix).ok()?;
        let (_, slots) = reduced.slots();
        let (_, original) = full.slots();
        let mut values: Vec<_> = (0..matrix.nnz()).map(|_| Gather::default()).collect();
        let mut rhs = Vec::with_capacity(kept.len());
        for (r, &i) in kept.iter().enumerate() {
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
        for (id, block) in blocks.iter().enumerate() {
            for (r, &i) in block.boundary.iter().enumerate() {
                rhs[index[i]].terms.push((id, r));
                for (c, &j) in block.boundary.iter().enumerate() {
                    let s = slots[matrix.slot(index[i], index[j])];
                    values[s].terms.push((id, r * MAX_BOUNDARY + c));
                }
            }
        }
        Some(Arc::new(Self {
            full: full.clone(),
            blocks,
            kept,
            matrix,
            symbolic: OnceLock::from(Ok(reduced)),
            values,
            rhs,
        }))
    }
}

type Interior = [f64; MAX_INTERIOR];
type Square = [Interior; MAX_INTERIOR];

#[derive(Debug, Default)]
struct Rook {
    p: [usize; MAX_INTERIOR],
    q: [usize; MAX_INTERIOR],
}

impl Rook {
    fn factor(&mut self, d: &mut Square, n: usize) -> Result<Square> {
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
            self.p.swap(s, r);
            self.q.swap(s, c);
            d.swap(s, r);
            a.swap(s, r);
            for i in 0..n {
                d[i].swap(s, c);
                a[i].swap(s, c);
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

    fn solve(&self, lu: &Square, n: usize, b: &Interior) -> Interior {
        let mut y = [0.; MAX_INTERIOR];
        // Subtract each dot product once. Starting each sum at +0 preserves
        // a -0 RHS even when a missing entry multiplies a negative value.
        for i in 0..n {
            let mut sum = 0.;
            for j in 0..i {
                sum += lu[i][j] * y[j];
            }
            y[i] = b[self.p[i]] - sum;
        }
        let mut x = [0.; MAX_INTERIOR];
        for i in (0..n).rev() {
            let mut sum = 0.;
            for j in i + 1..n {
                sum += lu[i][j] * y[j];
            }
            y[i] = (y[i] - sum) / lu[i][i];
            x[self.q[i]] = y[i];
        }
        x
    }

    // Carry the LU majorant through both substitutions so cancellation in
    // a factor or an intermediate solution cannot hide a Schur pivot's scale.
    fn solve_scaled(
        &self,
        lu: &Square,
        lu_scale: &Square,
        n: usize,
        b: &Interior,
    ) -> (Interior, Interior) {
        let x = self.solve(lu, n, b);
        let mut sy = [0.; MAX_INTERIOR];
        for i in 0..n {
            let mut sum = 0.;
            for j in 0..i {
                if lu_scale[i][j] != 0. && sy[j] != 0. {
                    sum += lu_scale[i][j] * sy[j];
                }
            }
            sy[i] = b[self.p[i]].abs() + sum;
        }
        let mut sx = [0.; MAX_INTERIOR];
        for i in (0..n).rev() {
            let mut sum = 0.;
            for j in i + 1..n {
                if lu_scale[i][j] != 0. && sy[j] != 0. {
                    sum += lu_scale[i][j] * sy[j];
                }
            }
            sy[i] = (sy[i] + sum) / lu[i][i].abs();
            sx[self.q[i]] = sy[i];
        }
        (x, sx)
    }
}

// Mesh weights are indexed by the pivot's local node. Dense blocks reuse
// the same space for LU and X, retained across chord right sides.
#[derive(Debug)]
struct Output {
    wi: Square,
    wb: [f64; 80],
    rook: Rook,
    total: [f64; MAX_INTERIOR],
    r: [f64; MAX_INTERIOR],
    u: [f64; 100],
    // Same slots as u, allocated only for dense blocks. Mesh terms
    // are nonnegative, so their magnitudes already give the scale.
    schur_scale: Vec<f64>,
    transfer: [Option<f64>; MAX_BOUNDARY],
}

impl Output {
    fn new() -> Self {
        Self {
            wi: [[0.; MAX_INTERIOR]; MAX_INTERIOR],
            wb: [0.; 80],
            rook: Rook::default(),
            total: [0.; MAX_INTERIOR],
            r: [0.; MAX_INTERIOR],
            u: [0.; 100],
            schur_scale: Vec::new(),
            transfer: [None; MAX_BOUNDARY],
        }
    }

    fn weight(&self, k: usize, j: usize, n: usize) -> f64 {
        if j < n {
            self.wi[k][j]
        } else {
            self.wb[k * MAX_BOUNDARY + j - n]
        }
    }

    fn eliminate(&mut self, block: &Block, coefficient: f64) -> Result<()> {
        let n = block.interior.len();
        let ground = n + block.boundary.len();
        let mut y = [0.; 361];
        let slot = |i: usize, j: usize| i.min(j) * LOCAL + i.max(j);
        for e in &block.branches {
            let v = e.g + coefficient * e.c;
            if !v.is_finite() || v < 0. {
                return Err(error("invalid passive branch admittance"));
            }
            y[slot(e.a, e.b)] = v;
        }
        self.u.fill(0.);
        self.wi.fill([0.; MAX_INTERIOR]);
        self.wb.fill(0.);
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
            let mut incident = [0; LOCAL];
            let mut count = 0;
            let mut w = [0.; LOCAL];
            for j in 0..=ground {
                if remaining[j] {
                    w[j] = y[slot(k, j)] / total;
                    if w[j] > 0. {
                        incident[count] = j;
                        count += 1;
                        if j < n {
                            self.wi[k][j] = w[j];
                        } else if j < ground {
                            let b = j - n;
                            self.wb[k * MAX_BOUNDARY + b] = w[j];
                            self.u[b * MAX_BOUNDARY + b] += y[slot(k, j)] * w[j];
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
                self.u[(i - n) * MAX_BOUNDARY + j - n] = v;
                self.u[(j - n) * MAX_BOUNDARY + i - n] = v;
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
        self.transfer.fill(None);
        for &k in &block.order {
            for j in 0..n + block.boundary.len() {
                let w = self.weight(k, j, n);
                if w > 0. {
                    let term = w * self.r[k];
                    if j < n {
                        self.r[j] += term;
                    } else {
                        let dest = &mut self.transfer[j - n];
                        *dest = Some(dest.map_or(term, |v| v + term));
                    }
                }
            }
        }
    }

    fn dense(&mut self, block: &Block, values: &[f64], rhs: &[f64], stamp: bool) -> Result<()> {
        let n = block.interior.len();
        let m = block.boundary.len();
        // E is stored by column. Missing structural entries stay positive zero.
        let mut d = [[0.; MAX_INTERIOR]; MAX_INTERIOR];
        let mut e = [[0.; MAX_INTERIOR]; MAX_BOUNDARY];
        let mut f = [[0.; MAX_INTERIOR]; MAX_BOUNDARY];
        // A chord needs only F from the unchanged CSC stamp.
        let start = if stamp {
            0
        } else {
            block.entries.partition_point(|&(i, _, _)| i < n)
        };
        for &(i, j, slot) in &block.entries[start..] {
            let v = values[slot];
            if !v.is_finite() {
                return Err(error("nonfinite OSDI block"));
            }
            if i >= n {
                f[i - n][j] = v;
            } else if j >= n {
                e[j - n][i] = v;
            } else {
                d[i][j] = v;
            }
        }
        let product = |row: &Interior, x: &Interior| {
            let mut sum = 0.;
            for j in 0..n {
                sum += row[j] * x[j];
            }
            sum
        };
        if stamp {
            let lu_scale = self.rook.factor(&mut d, n)?;
            self.wi = d;
            self.schur_scale.resize(m * MAX_BOUNDARY, 0.);
            for (c, col) in e[..m].iter().enumerate() {
                let (x, sx) = self.rook.solve_scaled(&self.wi, &lu_scale, n, col);
                for (j, &v) in x[..n].iter().enumerate() {
                    self.wb[j * MAX_BOUNDARY + c] = v;
                }
                for (r, row) in f[..m].iter().enumerate() {
                    let slot = r * MAX_BOUNDARY + c;
                    self.u[slot] = product(row, &x);
                    let mut scale = 0.;
                    for j in 0..n {
                        if row[j] != 0. && sx[j] != 0. {
                            scale += row[j].abs() * sx[j];
                        }
                    }
                    self.schur_scale[slot] = scale;
                }
            }
        }
        let mut b = [0.; MAX_INTERIOR];
        for (v, &row) in b.iter_mut().zip(&block.interior) {
            *v = rhs[row];
        }
        self.r = self.rook.solve(&self.wi, n, &b);
        for (r, row) in f[..m].iter().enumerate() {
            // The shared gather adds transfers, so store -w.
            self.transfer[r] = Some(-product(row, &self.r));
        }
        Ok(())
    }

    fn expand(&self, block: &Block, x: &[f64]) -> Interior {
        let mut interior = [0.; MAX_INTERIOR];
        let n = block.interior.len();
        if block.kind == Kind::Dense {
            for (i, value) in interior[..n].iter_mut().enumerate() {
                let mut sum = 0.;
                for (c, &col) in block.boundary.iter().enumerate() {
                    sum += self.wb[i * MAX_BOUNDARY + c] * x[col];
                }
                *value = self.r[i] - sum;
            }
            return interior;
        }
        for &k in block.order.iter().rev() {
            // The additive identity must also preserve an all-negative-zero
            // sum, including a pivot with no remaining neighbors.
            let mut sum = -0.;
            for j in 0..n + block.boundary.len() {
                let w = self.weight(k, j, n);
                if w > 0. {
                    let value = if j < n {
                        interior[j]
                    } else {
                        x[block.boundary[j - n]]
                    };
                    sum += w * value;
                }
            }
            interior[k] = sum + self.r[k] / self.total[k];
        }
        interior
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
) -> bool {
    let mut col_ptr = Vec::with_capacity(pattern.n + 1);
    let mut row_idx = Vec::with_capacity(pattern.row_idx.len());
    col_ptr.push(0);
    for column in pattern.col_ptr.windows(2) {
        for k in column[0]..column[1] {
            if values[k] != 0. && !cancelled(k) {
                row_idx.push(pattern.row_idx[k]);
            }
        }
        col_ptr.push(row_idx.len());
    }
    match_columns(&CscPattern {
        n: pattern.n,
        col_ptr,
        row_idx,
    })
    .is_ok()
}

#[derive(Debug)]
pub(super) struct State {
    plan: Arc<Plan>,
    outputs: Vec<Output>,
    interiors: Vec<Interior>,
    // Distinct full stamps can reduce to identical Schur complements.
    full_values: Vec<f64>,
    red: Vec<f64>,
    cancel_scales: Vec<f64>,
    rhs_red: Vec<f64>,
    solution: Vec<f64>,
    lu: CachedNewtonLu,
    pub(super) valid: bool,
    rank_warning: bool,
    failures: usize,
}

impl State {
    fn new(plan: Arc<Plan>, workers: usize) -> Result<Self> {
        let lu = CachedNewtonLu {
            factorization: Factorization::symbolic_sparse(&plan.matrix, workers, &plan.symbolic)?,
            backend: Backend::Sparse,
            frozen_pattern: true,
        };
        Ok(Self {
            outputs: plan.blocks.iter().map(|_| Output::new()).collect(),
            interiors: vec![[0.; MAX_INTERIOR]; plan.blocks.len()],
            full_values: Vec::new(),
            red: vec![0.; plan.values.len()],
            cancel_scales: vec![0.; plan.values.len()],
            rhs_red: vec![0.; plan.kept.len()],
            solution: Vec::with_capacity(plan.kept.len()),
            plan,
            lu,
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
        self.lu
            .factorization
            .sparse_numeric()
            .unwrap()
            .invalidate_numeric();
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
        let mut chunks: Vec<_> = self.outputs.chunks_mut(BLOCKS_PER_CHUNK).collect();
        let lanes = phase_workers(chunks.len(), PAR_MIN_BLOCK_CHUNKS, workers);
        parallel(&mut chunks, lanes, 1, |chunk, part| {
            for (out, block) in part
                .iter_mut()
                .zip(&plan.blocks[chunk * BLOCKS_PER_CHUNK..])
            {
                match block.kind {
                    Kind::Dense => out.dense(block, values, rhs, coefficient.is_some())?,
                    Kind::Mesh => {
                        if let Some(k) = coefficient {
                            out.eliminate(block, k)?;
                        }
                        out.move_rhs(block, rhs);
                    }
                }
            }
            Ok(())
        })?;
        let outputs = &self.outputs;
        if coefficient.is_some() {
            let lanes = phase_workers(self.red.len(), PAR_MIN_VALUES, workers);
            let threshold = rank_threshold(rhs.len());
            let conservative = schur_warning_threshold(rhs.len());
            let jobs = self
                .red
                .chunks_mut(CHUNK_CSC)
                .zip(self.cancel_scales.chunks_mut(CHUNK_CSC))
                .zip(plan.values.chunks(CHUNK_CSC));
            parallel_jobs(jobs, lanes, |((part, scales), sources)| {
                for ((v, cancel), src) in part.iter_mut().zip(scales).zip(sources) {
                    *v = src.original.map_or(0., |s| values[s]);
                    let mut scale = v.abs();
                    for &(id, slot) in &src.terms {
                        let out = &outputs[id];
                        let term = out.u[slot];
                        *v -= term;
                        scale += out.schur_scale.get(slot).copied().unwrap_or(term.abs());
                    }
                    // The sum retains any nonfinite Schur scale. Preserve it
                    // for the row check even when a NaN fails the comparison.
                    *cancel = if !scale.is_finite() || v.abs() <= conservative * scale {
                        scale
                    } else {
                        0.
                    };
                }
                Ok(())
            })?;

            // Equilibration can promote roundoff to a pivot when an entire
            // row or column cancels. Scan complete rows and columns so
            // CSC chunk boundaries never split a norm.
            let (pattern, slots) = plan.symbolic.get().unwrap().as_ref().unwrap().slots();
            let cancelled = |k: usize| {
                let scale = self.cancel_scales[k];
                scale > 0. && self.red[k].abs() <= threshold * scale
            };
            let lost_coupling = AtomicBool::new(false);
            self.rank_warning = !all_rows(plan.kept.len(), lanes, |i| {
                let limit = if policy == RankPolicy::Strict || plan.matrix.row(i).len() == 1 {
                    conservative
                } else {
                    threshold
                };
                let (mut row_max, mut row_cancel) = (0_f64, 0_f64);
                for s in plan.matrix.row_slots(i) {
                    let k = slots[s];
                    let magnitude = self.red[k].abs();
                    let scale = self.cancel_scales[k];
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
                for k in pattern.col_ptr[i]..pattern.col_ptr[i + 1] {
                    col_max = col_max.max(self.red[k].abs());
                    col_cancel = col_cancel.max(self.cancel_scales[k]);
                }
                !(row_cancel > 0. && row_max <= threshold * row_cancel
                    || col_cancel > 0. && col_max <= threshold * col_cancel)
            })?;
            // An off-block coupling can keep every row and column nonempty
            // while several columns still compete for too few rows.
            if !self.rank_warning && lost_coupling.into_inner() {
                self.rank_warning = !has_resolved_matching(pattern, &self.red, cancelled);
            }
            if self.rank_warning {
                return Err(error("cancelled Schur complement entry"));
            }
        }
        let lanes = phase_workers(self.rhs_red.len(), PAR_MIN_ROWS, workers);
        parallel_chunks(&mut self.rhs_red, CHUNK_ROWS, lanes, |start, part| {
            for (v, src) in part.iter_mut().zip(&plan.rhs[start..]) {
                *v = rhs[src.original.unwrap()];
                for &(id, slot) in &src.terms {
                    if let Some(term) = outputs[id].transfer[slot] {
                        *v += term;
                    }
                }
            }
        })
    }

    fn expand(
        &mut self,
        a: &Matrix,
        values: &[f64],
        rhs: &[f64],
        y: &mut Vec<f64>,
        workers: usize,
    ) -> Result<()> {
        let (pattern, slots) = self.plan.full.slots();
        y.resize(rhs.len(), 0.);
        for (&i, &v) in self.plan.kept.iter().zip(&self.solution) {
            y[i] = v;
        }
        // Blocks share only kept rows. Compute in local pivot order, then
        // scatter by assignment since global interior rows can interleave.
        let blocks = &self.plan.blocks;
        let chunks = blocks.chunks(BLOCKS_PER_CHUNK);
        let lanes = phase_workers(chunks.len(), PAR_MIN_BLOCK_CHUNKS, workers);
        let jobs = chunks
            .clone()
            .zip(self.outputs.chunks(BLOCKS_PER_CHUNK))
            .zip(self.interiors.chunks_mut(BLOCKS_PER_CHUNK));
        parallel_jobs(jobs, lanes, |((blocks, outputs), interiors)| {
            for ((block, out), dst) in blocks.iter().zip(outputs).zip(interiors) {
                *dst = out.expand(block, y);
            }
            Ok(())
        })?;
        for (block, local) in blocks.iter().zip(&self.interiors) {
            for (&i, &value) in block.interior.iter().zip(local) {
                y[i] = value;
            }
        }
        parallel_jobs(chunks, lanes, |part| {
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
        })
    }

    fn same_full_stamp(&self, values: &[f64]) -> bool {
        self.full_values.len() == values.len()
            && self
                .full_values
                .iter()
                .zip(values)
                .all(|(a, b)| a.to_bits() == b.to_bits())
    }

    fn update(
        &mut self,
        stamp: Stamp<'_>,
        values: &[f64],
        workers: usize,
        timing: &mut NewtonTiming,
    ) -> Result<bool> {
        let Stamp {
            k,
            iter,
            mode,
            limited,
            calls,
        } = stamp;
        let cross = mode == crate::SparseLuMode::CrossStageRefactor;
        let candidate = cross && !limited && self.same_full_stamp(values);
        let factor = self.lu.factorization.sparse_numeric().unwrap();
        factor.set_workers(workers);
        let before = factor.stats();
        let start = Instant::now();
        let reused = candidate && factor.reuse_stage(k, &self.red, iter);
        if cross && !reused {
            let _stage = crate::profiling::Stage::Refactor.enter();
            factor.update_stage(&self.plan.matrix, Some(&self.red), iter, None)?;
            timing.lu_refactor_time += start.elapsed();
        } else if !cross && (iter == 0 || self.failures > 0) {
            let _stage = crate::profiling::Stage::Factor.enter();
            factor.factor_csc(&self.red)?;
            timing.lu_factor_time += start.elapsed();
        } else if !cross {
            let _stage = crate::profiling::Stage::Refactor.enter();
            factor.refactor_csc(&self.red)?;
            timing.lu_refactor_time += start.elapsed();
        }
        if !reused {
            factor.record_stage(k, &self.red);
            values.clone_into(&mut self.full_values);
        }
        self.lu.record_update(before, calls, self.plan.kept.len());
        Ok(reused)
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
        let reduced = self.reduce(values, rhs, stamp.as_ref().map(|s| s.k), workers, policy);
        timing.condense_reduce_time += start.elapsed();
        reduced?;
        let reused = if let Some(stamp) = stamp {
            self.update(stamp, values, workers, timing)?
        } else {
            true
        };
        let start = Instant::now();
        let stage = crate::profiling::Stage::Solve.enter();
        let result = self.lu.solve_csc(
            &self.plan.matrix,
            &self.red,
            &self.rhs_red,
            workers,
            &mut self.solution,
            policy,
        );
        drop(stage);
        timing.lu_solve_time += start.elapsed();
        let mut metrics = result?;
        metrics.reused_factor = reused;
        let start = Instant::now();
        let expanded = self.expand(matrix, values, rhs, y, workers);
        timing.condense_expand_time += start.elapsed();
        expanded?;
        timing.condensed_rows = rhs.len() - self.rhs_red.len();
        self.valid = true;
        self.failures = 0;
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
            return state.valid
                && state.same_full_stamp(values)
                && state
                    .lu
                    .factorization
                    .sparse_numeric()
                    .unwrap()
                    .matches_chord(k, &state.red);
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
                state.reset();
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
            let slots = plan.symbolic.get().unwrap().as_ref().unwrap().slots().1;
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
        state.expand(a, &values, &rhs, &mut serial, 1)?;
        assert!(serial[first[0].0] > 0.);
        for &row in &plan.blocks.last().unwrap().interior {
            assert_eq!(serial[row].to_bits(), (-0_f64).to_bits());
        }
        state.interiors.fill([f64::NAN; MAX_INTERIOR]);
        let mut parallel = vec![f64::NAN; a.dim()];
        state.expand(a, &values, &rhs, &mut parallel, 20)?;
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
        state.expand(a, &values, &rhs, &mut x, 1)?;
        assert_eq!(bits(&x), bits(&rhs));
        // The interior residual alone is blind to the reverse coupling.
        values[slots[a.slot(hub.0, leaf.0)]] = -2.;
        assert!(state.expand(a, &values, &rhs, &mut x, 1).is_err());
        Ok(())
    }

    fn square<const N: usize>(rows: [[f64; N]; N]) -> Square {
        let mut d = [[0.; MAX_INTERIOR]; MAX_INTERIOR];
        for (dst, row) in d.iter_mut().zip(rows) {
            dst[..N].copy_from_slice(&row);
        }
        d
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
        let x = rook.solve(&lu, 3, &b);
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
                check_residual(&d, &b, &rook.solve(&lu, n, &b), n);
            }
        }
        assert!(different > 0);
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
        Ok((Plan::from_blocks(a, &full, blocks, n).unwrap(), values))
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
        for workers in [1, 20] {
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
                RankPolicy::Strict,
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
        check_residual(&d, &b, &rook.solve(&lu, 4, &b), 4);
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
            state.expand(&a, &values, &rhs, &mut y, workers)?;
            assert_eq!(bits(&y[hub - 2..]), bits(&[-0.; 3]));
            Ok((bits(&state.red), bits(&state.rhs_red), bits(&y)))
        };
        assert_eq!(run(1)?, run(20)?);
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
        let mut out = Output::new();
        out.dense(&block, &values, &[6., 8., 0., 0.], true)?;
        assert_eq!(out.u[..2], [3., 6.]);
        assert_eq!(out.u[MAX_BOUNDARY..MAX_BOUNDARY + 2], [-1., 0.]);
        assert_eq!(out.transfer[..2], [Some(-6.), Some(3.)]);
        let x = out.expand(&block, &[0., 0., 1., 2.]);
        assert_eq!(x[..2], [2., -3.]);
        out.dense(&block, &values, &[-0.; 4], false)?;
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
    fn zero_total_falls_back_until_next_newton() -> Result<()> {
        let mut c = network(CircuitBuilder::new(), 512, false, false)?;
        c.condense = true;
        let backend = Backend::Sparse;
        let guess = c.initial();
        c.stage(1e-10, &guess, 1e10, &[], &backend)?;
        let mut w = c.workspace.lock().unwrap();
        let mut bad = Plan::build(&c, &w.matrix, MIN_ELIMINATED).unwrap();
        Arc::get_mut(&mut bad).unwrap().blocks[0].branches.clear();
        w.condense.as_mut().unwrap().plan = bad;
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
        let mut out = Output::new();
        out.eliminate(&block, 1.)?;
        // D has diagonal 3 and two -1 bands. Integer continuants give
        // the exact endpoint cofactors det(D_7) and 1 over det(D_8).
        let (mut prev, mut det) = (1u64, 3u64);
        for _ in 2..=8 {
            (prev, det) = (det, 3 * det - prev);
        }
        let off = 1. / det as f64;
        let diag = prev as f64 / det as f64;
        assert!(out.u[1].to_bits().abs_diff(off.to_bits()) <= 8);
        assert_eq!(out.u[1].to_bits(), out.u[MAX_BOUNDARY].to_bits());
        for i in [0, MAX_BOUNDARY + 1] {
            assert!(out.u[i].to_bits().abs_diff(diag.to_bits()) <= 8);
        }
        for k in 0..8 {
            let weights = (0..10)
                .map(|j| out.weight(k, j, 8))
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
        let slots = plan.symbolic.get().unwrap().as_ref().unwrap().slots().1;
        for (i, row) in dense[..2].iter().enumerate() {
            assert!((row[n] - state.rhs_red[i]).abs() <= 1e-12);
            for (j, &v) in row[..2].iter().enumerate() {
                assert!((v - state.red[slots[plan.matrix.slot(i, j)]]).abs() <= 1e-12);
            }
        }
        let mut y = Vec::new();
        state.solution = vec![1., -2.];
        state.expand(a, &values, &rhs, &mut y, 1)?;
        values[plan.full.slots().1[a.slot(2, 2)]] += 1.;
        assert!(state.expand(a, &values, &rhs, &mut y, 1).is_err());
        Ok(())
    }
}
