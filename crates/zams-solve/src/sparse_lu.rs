//! Scalar Gilbert–Peierls LU for a fixed structural CSC pattern.
//!
//! Stage entry uses fresh-factor pivot semantics. Cached numeric columns may
//! implement that factorization when their inputs and pivot choices agree.
//! Later Newton iterations can refactor in the locked elimination order.

use crate::{error, linear::Matrix, Result};
mod compact;
mod helix;
mod ordering;
mod panel;
mod solve_plan;
pub use helix::HelixLu;
pub(crate) use solve_plan::Reach;
use std::fmt::Write;
use std::ops::Range;

const NONE: usize = usize::MAX;
const PIVOT_TOL: f64 = 0.1;

#[derive(Clone, Debug)]
pub struct CscPattern {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct PatternMap {
    pub pattern: CscPattern,
    pub csr_to_csc: Vec<usize>,
}

fn check_offsets(n: usize, ptr: &[usize], slots: usize) -> Result<()> {
    if n.checked_add(1) != Some(ptr.len())
        || ptr.first() != Some(&0)
        || ptr.last() != Some(&slots)
        || ptr.windows(2).any(|p| p[0] > p[1])
    {
        return Err(error("invalid sparse matrix offsets"));
    }
    Ok(())
}

impl CscPattern {
    /// Strongly connected components under a simultaneous row/column permutation.
    pub(crate) fn diagonal_blocks(&self) -> Vec<Vec<usize>> {
        ordering::btf(self, &(0..self.n).collect::<Vec<_>>())
    }

    fn column(&self, j: usize) -> Range<usize> {
        self.col_ptr[j]..self.col_ptr[j + 1]
    }

    // For a reciprocal island the columns are also its KCL rows.
    // Use the current numeric stamp, including after a refactor.
    pub(crate) fn weak_reference_warning(
        &self,
        values: &[f64],
        diagonal: &mut [f64],
        queue: &mut [f64],
    ) -> bool {
        crate::linear::weak_reference_warning(
            |j| self.column(j).map(|s| (self.row_idx[s], values[s])),
            diagonal,
            queue,
        )
    }

    /// CSR columns may be unsorted. Each coordinate must have one declared slot.
    pub fn from_csr(n: usize, row_ptr: &[usize], col_idx: &[usize]) -> Result<PatternMap> {
        check_offsets(n, row_ptr, col_idx.len())?;
        let mut col_ptr = vec![0; n + 1];
        let mut seen = vec![NONE; n];
        for (i, offsets) in row_ptr.windows(2).enumerate() {
            for &j in &col_idx[offsets[0]..offsets[1]] {
                if j >= n || seen[j] == i {
                    return Err(error("out-of-range or duplicate CSR column"));
                }
                seen[j] = i;
                col_ptr[j + 1] += 1;
            }
        }
        for j in 0..n {
            col_ptr[j + 1] += col_ptr[j];
        }
        let mut next = col_ptr.clone();
        let mut row_idx = vec![0; col_idx.len()];
        let mut csr_to_csc = vec![0; col_idx.len()];
        for (i, offsets) in row_ptr.windows(2).enumerate() {
            for slot in offsets[0]..offsets[1] {
                let dst = &mut next[col_idx[slot]];
                row_idx[*dst] = i;
                csr_to_csc[slot] = *dst;
                *dst += 1;
            }
        }
        Ok(PatternMap {
            pattern: Self {
                n,
                col_ptr,
                row_idx,
            },
            csr_to_csc,
        })
    }

    pub fn from_matrix(matrix: &Matrix) -> Result<PatternMap> {
        let n = matrix.dim();
        let mut ptr = Vec::with_capacity(n + 1);
        let mut cols = Vec::with_capacity(matrix.nnz());
        ptr.push(0);
        for i in 0..n {
            cols.extend(matrix.row(i).iter().map(|&(j, _)| j));
            ptr.push(cols.len());
        }
        Self::from_csr(n, &ptr, &cols)
    }
}

/// Scatter into the slots returned by `CscPattern::from_csr`.
pub fn scatter_csr_values<T: Copy>(csr_values: &[T], csr_to_csc: &[usize], csc_values: &mut [T]) {
    assert_eq!(csr_values.len(), csr_to_csc.len());
    assert_eq!(csr_values.len(), csc_values.len());
    for (&value, &dst) in csr_values.iter().zip(csr_to_csc) {
        csc_values[dst] = value;
    }
}

/// Sparse LU policy for transient stages.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SparseLuMode {
    /// Start each stage with a full pivot search.
    FullFactorPerStage,
    /// Reuse columns with unchanged inputs and certify the first-iteration pivots.
    /// Linear stages can also reuse the entire factor for an identical stamp.
    #[default]
    CrossStageRefactor,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefactorStatus {
    Reused,
    Repivoted,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LuStats {
    /// Structural factor sizes, each including its diagonal.
    pub nnz_l: usize,
    pub nnz_u: usize,
    /// Couplings outside BTF diagonal blocks, stored separately from U.
    pub nnz_off_block: usize,
    pub min_pivot_ratio: f64,
    pub repivots: u64,
    /// Successful full factorizations, including automatic repivots.
    pub factor_calls: u64,
    /// Successful fixed-pivot updates.
    pub refactor_calls: u64,
    /// Columns numerically updated by successful partial refactors.
    pub updated_columns: u64,
}

pub trait SparseLuBackend<T = f64>: Sized + Send {
    fn analyze(pattern: &CscPattern) -> Result<Self>;
    fn factor(&mut self, values: &[T]) -> Result<()>;
    fn refactor(&mut self, values: &[T]) -> Result<RefactorStatus>;
    /// Requires a successful factorization and two vectors of dimension n.
    fn solve(&self, rhs: &mut [T], work: &mut [T]);
    fn stats(&self) -> LuStats;
}

/// Hall witness from an exhausted alternating-path search on the MNA pattern.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct StructuralSingularity {
    /// Column for which matching failed.
    pub unmatched: usize,
    /// Columns competing for the rows below, in original matrix order.
    pub columns: Vec<usize>,
    /// All structural neighbors of those columns. Fewer rows than columns
    /// proves the matrix has no perfect matching, for any numerical values.
    pub rows: Vec<usize>,
}

impl std::fmt::Display for StructuralSingularity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "structurally singular matrix at column {}: columns {:?} share only rows {:?}",
            self.unmatched, self.columns, self.rows
        )
    }
}

fn matching(a: &CscPattern) -> Result<Vec<usize>> {
    match_columns(a).map_err(|witness| error(witness.to_string()))
}

// Start with natural diagonal matches, then greedily match free endpoints.
// An explicit DFS stack avoids recursion for long alternating paths.
pub(crate) fn match_columns(
    a: &CscPattern,
) -> std::result::Result<Vec<usize>, StructuralSingularity> {
    let mut matched = vec![NONE; a.n];
    let mut owner = vec![NONE; a.n];
    for j in 0..a.n {
        if a.row_idx[a.column(j)].binary_search(&j).is_ok() {
            matched[j] = j;
            owner[j] = j;
        }
    }
    for (j, row) in matched.iter_mut().enumerate() {
        if *row == NONE {
            if let Some(&i) = a.row_idx[a.column(j)].iter().find(|&&i| owner[i] == NONE) {
                *row = i;
                owner[i] = j;
            }
        }
    }
    let mut seen = vec![NONE; a.n];
    let mut stack = Vec::with_capacity(a.n);
    for root in 0..a.n {
        if matched[root] != NONE {
            continue;
        }
        stack.push((root, a.column(root)));
        loop {
            let Some((_, edges)) = stack.last_mut() else {
                // The exhausted alternating search is a Hall witness: these
                // columns can reach fewer distinct rows than they require.
                let rows: Vec<_> = (0..a.n).filter(|&i| seen[i] == root).collect();
                let mut columns: Vec<_> = rows.iter().map(|&i| owner[i]).collect();
                columns.push(root);
                columns.sort_unstable();
                return Err(StructuralSingularity {
                    unmatched: root,
                    columns,
                    rows,
                });
            };
            let Some(slot) = edges.next() else {
                stack.pop();
                continue;
            };
            let i = a.row_idx[slot];
            if seen[i] == root {
                continue;
            }
            seen[i] = root;
            if owner[i] == NONE {
                let mut row = i;
                while let Some((j, _)) = stack.pop() {
                    owner[row] = j;
                    row = std::mem::replace(&mut matched[j], row);
                }
                break;
            }
            stack.push((owner[i], a.column(owner[i])));
        }
    }
    Ok(matched)
}

/// Matched (row, column) pairs in dependency-first order for nonlinear block solves.
pub(crate) fn dc_blocks(matrix: &Matrix) -> Result<Vec<Vec<(usize, usize)>>> {
    let a = CscPattern::from_matrix(matrix)?.pattern;
    let rows = matching(&a)?;
    Ok(ordering::btf(&a, &rows)
        .into_iter()
        .rev()
        .map(|block| block.into_iter().map(|col| (rows[col], col)).collect())
        .collect())
}

// Use the live nonzeros, not a union of all possible Newton stamps. In
// particular a zero coupling must not merge two unrelated RHS norms.
#[cold]
pub(crate) fn verify_blocks(
    a: &Matrix,
    b: &[f64],
    x: &[f64],
    residual: &[f64],
    referenced: &[crate::linear::Reference],
) -> Result<()> {
    let mut local = vec![NONE; a.dim()];
    for pairs in dc_blocks(a)? {
        let n = pairs.len();
        if n == 1 {
            // A matched scalar has equilibrated condition number one.
            continue;
        }
        for (k, &(_, j)) in pairs.iter().enumerate() {
            local[j] = k;
        }
        let mut block = Matrix::new(n);
        let mut rhs = Vec::with_capacity(n);
        for (k, &(i, _)) in pairs.iter().enumerate() {
            // Subtract already solved BTF couplings, retaining cancellation
            // bits just as for the full residual.
            let mut sum = b[i];
            let mut tail = 0.;
            for &(j, v) in a.row(i) {
                if local[j] != NONE {
                    block.add(k, local[j], v);
                } else {
                    let t = -v * x[j];
                    let (next, low) = crate::linear::two_sum(sum, t);
                    tail += low + (-v).mul_add(x[j], -t);
                    sum = next;
                }
            }
            rhs.push(sum + tail);
        }
        for &(_, j) in &pairs {
            local[j] = NONE;
        }
        let csc = crate::linear::Csc::from(&block);
        let pattern = CscPattern {
            n,
            col_ptr: csc.offsets,
            row_idx: csc.row_indices,
        };
        let mut v = csc.values;
        let scales =
            ordering::weighted(&pattern, &v).ok_or_else(|| error("singular numeric block"))?;
        let mut rmax = 0_f64;
        let mut bmax = 0_f64;
        for (k, &(i, _)) in pairs.iter().enumerate() {
            let d = scales.row_scale[k];
            rmax = rmax.max(residual[i].abs() * d);
            bmax = bmax.max(rhs[k].abs() * d);
        }
        use crate::linear::Reference;
        let weak_tie = pairs
            .iter()
            .any(|&(i, _)| matches!(referenced[i], Reference::WeakTie(_)));
        // Away from weak cuts an exact solution certifies consistency
        // even at numerical rank loss. Check before scaling can underflow.
        if !weak_tie && rmax == 0. && pairs.iter().all(|&(i, _)| residual[i] == 0.) {
            continue;
        }
        let relative = rmax / bmax;
        // For B=RAC the unknown is C^-1 x. Form R(b-Ax) from the
        // compensated original residual, never from rounded B times C^-1 x.
        let mut norm = 0_f64;
        for j in 0..n {
            let mut sum = 0.;
            for s in pattern.column(j) {
                v[s] *= scales.row_scale[pattern.row_idx[s]];
                v[s] *= scales.col_scale[j];
                sum += v[s].abs();
            }
            norm = norm.max(sum);
        }
        let mut lu = GpLu::analyze(&pattern)?;
        let mut work = vec![0.; n];
        let rcond = if lu.factor(&v).is_err() {
            0.
        } else {
            let inv = inverse_norm_1(&mut vec![0.; n], |z, transpose| {
                if transpose {
                    lu.solve_transpose(z, &mut work)
                } else {
                    lu.solve(z, &mut work)
                }
            });
            (norm * inv).recip()
        };
        // A one-way load outside this block can prevent restoring its
        // common voltage. Only exempt nodes verified on the full stamp.
        let grounded = pairs.iter().all(|&(i, j)| {
            referenced[i] == Reference::Restored && referenced[j] == Reference::Restored
        });
        // A weakly tied island can follow an erroneous active voltage
        // exactly, leaving no residual on the island itself. Propagate the
        // signed residual of the whole block through the equilibrated LU.
        // Projecting the correction onto each island accounts for the actual
        // coupling without amplifying unrelated roundoff by the worst mode.
        let unresolved_cut = if !weak_tie {
            false
        } else if rcond <= 2. * crate::linear::rank_threshold(n) {
            true
        } else {
            #[derive(Default)]
            struct Island {
                residual_norm: f64,
                correction: f64,
                scale: f64,
            }
            for (k, &(i, _)) in pairs.iter().enumerate() {
                rhs[k] = residual[i] * scales.row_scale[k];
            }
            lu.solve(&mut rhs, &mut work);
            let mut block_max_scale = 0_f64;
            let mut islands = std::collections::BTreeMap::<_, Island>::new();
            for (k, &(i, j)) in pairs.iter().enumerate() {
                let scale = x[j].abs() / scales.col_scale[k];
                block_max_scale = block_max_scale.max(scale);
                if let Reference::WeakTie(root) = referenced[i] {
                    islands.entry(root).or_default().residual_norm +=
                        residual[i].abs() * scales.row_scale[k];
                }
                if let Reference::WeakTie(root) = referenced[j] {
                    let island = islands.entry(root).or_default();
                    island.scale += scale;
                    island.correction += rhs[k].abs();
                }
            }
            let floor = crate::linear::BACKWARD_LIMIT * block_max_scale;
            islands.values().any(|island| {
                // Retain the conservative local bound even if signed
                // residuals cancel in the computed correction.
                let drift = island.residual_norm / (norm * rcond);
                let limit = (crate::linear::RELATIVE_LIMIT * island.scale).max(floor);
                !drift.is_finite()
                    || !island.correction.is_finite()
                    || drift > limit
                    || island.correction > limit
            })
        };
        // At numerical rank loss even a small incompatibility can drive a
        // huge null-space component. Away from rank loss a small backward
        // error is sufficient unless both conditioning and RHS residual fail.
        if unresolved_cut
            || (!grounded && rcond <= crate::linear::rank_threshold(n))
            || (rcond <= f64::EPSILON.sqrt() && relative > crate::linear::RELATIVE_LIMIT)
        {
            return Err(error(format!("singular matrix block (size={n}, MC64 rcond={rcond:e}, relative residual={relative:e})")));
        }
    }
    Ok(())
}

fn inverse(order: &[usize]) -> Vec<usize> {
    let mut inv = vec![0; order.len()];
    for (k, &j) in order.iter().enumerate() {
        inv[j] = k;
    }
    inv
}

// Bound fill for *any* numeric row pivot sequence. In the bipartite graph
// of columns 0..=k and their incident rows, a column's entire elimination
// reach lies in its connected component. Each past pivot consumes one row.
// A future column can use pivot k only if it touches this component before
// step k. Counting its remaining input incidences bounds that row of U.
// Reserve capacity only; numeric factorization writes only actual fill.
fn fill_bounds(a: &CscPattern) -> Result<(usize, usize)> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<_> = (0..a.n).collect();
    let mut free = vec![1usize; a.n];
    let mut future = vec![0usize; a.n];
    for &i in &a.row_idx {
        future[i] += 1;
    }
    let (mut l, mut u) = (0usize, 0usize);
    for k in 0..a.n {
        let rows = &a.row_idx[a.column(k)];
        let group = root(&mut parent, rows[0]);
        for &i in &rows[1..] {
            let other = root(&mut parent, i);
            if other != group {
                parent[other] = group;
                free[group] += free[other];
                future[group] += future[other];
            }
        }
        free[group] -= 1;
        future[group] -= rows.len();
        l = l
            .checked_add(free[group])
            .ok_or_else(|| error("L capacity overflow"))?;
        u = u
            .checked_add(future[group].min(a.n - 1 - k))
            .ok_or_else(|| error("U capacity overflow"))?;
    }
    Ok((l, u))
}

// Both numeric kernels use the same reach, ordering and pivot policy.
mod scalar {
    use crate::Complex64;
    use std::ops::{Div, Mul, SubAssign};

    pub trait Scalar:
        Copy + Default + Send + Div<Output = Self> + Mul<Output = Self> + SubAssign
    {
        fn abs(self) -> f64;
        fn is_finite(self) -> bool;
        fn same_bits(self, other: Self) -> bool;
    }

    impl Scalar for f64 {
        fn abs(self) -> f64 {
            self.abs()
        }
        fn is_finite(self) -> bool {
            self.is_finite()
        }
        fn same_bits(self, other: Self) -> bool {
            self.to_bits() == other.to_bits()
        }
    }

    impl Scalar for Complex64 {
        fn abs(self) -> f64 {
            self.abs()
        }
        fn is_finite(self) -> bool {
            self.is_finite()
        }
        fn same_bits(self, other: Self) -> bool {
            self.re.to_bits() == other.re.to_bits() && self.im.to_bits() == other.im.to_bits()
        }
    }
}
use scalar::Scalar;
type Entry<T> = (usize, T);

struct Columns<T = f64> {
    ptr: Vec<usize>,
    entries: Vec<Entry<T>>,
}

impl<T> Columns<T> {
    fn new(n: usize, capacity: usize) -> Result<Self> {
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(capacity)
            .map_err(|_| error("insufficient sparse factor capacity"))?;
        Ok(Self {
            ptr: vec![0; n + 1],
            entries,
        })
    }

    fn column(&self, k: usize) -> &[Entry<T>] {
        &self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn column_mut(&mut self, k: usize) -> &mut [Entry<T>] {
        &mut self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn finish(&mut self, k: usize) {
        self.ptr[k + 1] = self.entries.len();
    }
}

pub type GpLu = GilbertPeierls<f64>;
pub type ComplexGpLu = GilbertPeierls<crate::Complex64>;

pub struct GilbertPeierls<T> {
    ordered: CscPattern,
    scatter: Vec<usize>,
    values: Vec<T>,
    col_perm: Vec<usize>,
    // original_row[matched row coordinate] -> original RHS coordinate
    original_row: Vec<usize>,
    // row_perm[pivot column] -> matched row coordinate
    row_perm: Vec<usize>,
    inv_row_perm: Vec<usize>,
    l: Columns<T>, // unit diagonal implicit; entries in matched row coordinates
    u: Columns<T>, // entries in pivot coordinates, in DFS triangular-solve order
    u_diag: Vec<T>,
    pivot_ratio: Vec<f64>,
    // A locked, off-diagonal pivot may no longer be the fresh-factor choice.
    check_pivot: Vec<bool>,
    lower_changed: Vec<bool>,
    x: Vec<T>,
    mark: Vec<usize>,
    stack: Vec<(usize, Range<usize>)>,
    reach: Vec<usize>,
    // AmsError owns its diagnostic. Reserve space before Newton iterations
    // so even a singular numeric repivot can return it without allocation.
    diagnostic: String,
    valid: bool,
    stats: LuStats,
}

/// Hager–Higham estimate of the inverse 1-norm. The callback applies the
/// inverse or its transpose in place, in the same coordinates as the norm.
pub(crate) fn inverse_norm_1(probe: &mut [f64], mut solve: impl FnMut(&mut [f64], bool)) -> f64 {
    let n = probe.len();
    if n == 0 {
        return 0.;
    }
    probe.fill(1. / n as f64);
    let mut estimate = 0.;
    let mut previous = None;
    for _ in 0..5 {
        solve(probe, false);
        let candidate = probe.iter().map(|v| v.abs()).sum::<f64>();
        if !candidate.is_finite() {
            return f64::INFINITY;
        }
        if candidate <= estimate {
            break;
        }
        estimate = candidate;
        for v in probe.iter_mut() {
            *v = if *v < 0. { -1. } else { 1. };
        }
        solve(probe, true);
        if probe.iter().any(|v| !v.is_finite()) {
            return f64::INFINITY;
        }
        let mut j = 0;
        for k in 1..n {
            if probe[k].abs() > probe[j].abs() {
                j = k;
            }
        }
        // dot(A⁻ᵀ sign(A⁻¹x), x) = ‖A⁻¹x‖₁.
        if previous == Some(j) || probe[j].abs() <= estimate {
            break;
        }
        probe.fill(0.);
        probe[j] = 1.;
        previous = Some(j);
    }
    if n > 1 {
        // Higham's final alternating probe guards against cancellation in
        // the uniform start. Its 1-norm is 3n/2.
        for (k, v) in probe.iter_mut().enumerate() {
            let magnitude = 1. + k as f64 / (n - 1) as f64;
            let normalized = magnitude * ((2. / 3.) / n as f64);
            *v = if k % 2 == 0 { normalized } else { -normalized };
        }
        solve(probe, false);
        let alternate = probe.iter().map(|v| v.abs()).sum::<f64>();
        if !alternate.is_finite() {
            return f64::INFINITY;
        }
        estimate = estimate.max(alternate);
    }
    estimate
}

impl GpLu {
    pub(crate) fn update_stage(&mut self, iter: usize, value: impl Fn(usize) -> f64) -> Result<()> {
        // Four unsuccessful Newton solves warrant a new pivot search.
        if !self.valid || iter == 4 {
            for (slot, dst) in self.values.iter_mut().enumerate() {
                *dst = value(slot);
            }
            return self.factor_loaded();
        }
        let mut ratio = 1_f64;
        let mut updated = 0;
        for k in 0..self.ordered.n {
            // Compare the fully assembled matrix, so integration coefficient
            // changes, wakeups, and speculative branches are all visible.
            let mut dirty = iter == 0 && self.check_pivot[k];
            for slot in self.ordered.column(k) {
                let v = value(slot);
                dirty |= self.values[slot].to_bits() != v.to_bits();
                self.values[slot] = v;
            }
            // U's structural rows name every earlier L column read by k.
            // This is the dependency closure for the actual row permutation.
            dirty |= self.u.column(k).iter().any(|&(p, _)| self.lower_changed[p]);
            self.lower_changed[k] = false;
            if dirty {
                if self.fixed_column::<true>(k, iter == 0).is_none() {
                    // Earlier columns are already loaded; finish the input
                    // before discarding the partially updated factors.
                    for slot in self.ordered.col_ptr[k + 1]..self.values.len() {
                        self.values[slot] = value(slot);
                    }
                    self.factor_loaded()?;
                    self.stats.repivots += 1;
                    return Ok(());
                }
                updated += 1;
            }
            ratio = ratio.min(self.pivot_ratio[k]);
        }
        self.stats.refactor_calls += 1;
        self.stats.updated_columns += updated;
        self.stats.min_pivot_ratio = ratio;
        Ok(())
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    fn factor_loaded(&mut self) -> Result<()> {
        self.factor_with_pivots::<false>()
    }

    fn factor_with_pivots<const REQUIRE_MAX: bool>(&mut self) -> Result<()> {
        let _stage = crate::profiling::Stage::Factor.enter();
        self.valid = false;
        self.check_pivot.fill(false);
        // Re-arm the diagnostic after a caller recovered from a failed factor.
        self.diagnostic.reserve(80);
        self.l.entries.clear();
        self.u.entries.clear();
        self.inv_row_perm.fill(NONE);
        self.mark.fill(NONE);
        self.x.fill(T::default());
        let mut ratio = 1_f64;
        for k in 0..self.ordered.n {
            match self.factor_column::<REQUIRE_MAX>(k) {
                Ok(r) => {
                    self.pivot_ratio[k] = r;
                    ratio = ratio.min(r);
                }
                Err(reason) => {
                    let mut message = std::mem::take(&mut self.diagnostic);
                    write!(message, "{reason} at ordered column {k}").unwrap();
                    return Err(error(message));
                }
            }
        }
        self.valid = true;
        self.stats.factor_calls += 1;
        self.stats.min_pivot_ratio = ratio;
        self.stats.nnz_l = self.l.entries.len() + self.ordered.n;
        self.stats.nnz_u = self.u.entries.len() + self.ordered.n;
        Ok(())
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    /// Solve Aᵀ y = b using the current numeric factors and caller-owned scratch.
    pub fn solve_transpose(&self, rhs: &mut [T], work: &mut [T]) {
        assert!(self.valid, "solve requires a successful factorization");
        let n = self.ordered.n;
        assert_eq!(rhs.len(), n);
        assert_eq!(work.len(), n);

        // Each stored column is a row of the transpose. Gather Qᵀ b as we
        // solve Uᵀ z = Qᵀ b; U stores its diagonal separately.
        for k in 0..n {
            let mut v = rhs[self.col_perm[k]];
            for &(j, u) in self.u.column(k) {
                v -= u * work[j];
            }
            work[k] = v / self.u_diag[k];
        }
        // L has unit diagonal and stores row indices before numeric pivoting.
        // Scatter Pᵀ w through both the pivot permutation and the row matching.
        for k in (0..n).rev() {
            let mut v = work[k];
            for &(i, l) in self.l.column(k) {
                v -= l * work[self.inv_row_perm[i]];
            }
            work[k] = v;
            rhs[self.original_row[self.row_perm[k]]] = v;
        }
    }
}

impl<T: Scalar> GilbertPeierls<T> {
    // DFS on pivot row -> rows of its L column; reverse postorder is the
    // triangular solve schedule. Unpivoted rows are leaves, including zeros.
    fn dfs_reach(&mut self, k: usize) {
        self.reach.clear();
        for slot in self.ordered.column(k).rev() {
            let start = self.ordered.row_idx[slot];
            if self.mark[start] == k {
                continue;
            }
            self.visit(start, k);
            while let Some((row, edges)) = self.stack.last_mut() {
                if let Some(edge) = edges.next() {
                    let next = self.l.entries[edge].0;
                    if self.mark[next] != k {
                        self.visit(next, k);
                    }
                } else {
                    self.reach.push(*row);
                    self.stack.pop();
                }
            }
        }
    }

    fn visit(&mut self, row: usize, k: usize) {
        self.mark[row] = k;
        let p = self.inv_row_perm[row];
        let edges = if p == NONE {
            0..0
        } else {
            self.l.ptr[p]..self.l.ptr[p + 1]
        };
        self.stack.push((row, edges));
    }

    fn load(&mut self, values: &[T]) -> Result<()> {
        if values.len() != self.scatter.len() {
            return Err(error("wrong CSC value count"));
        }
        scatter_csr_values(values, &self.scatter, &mut self.values);
        Ok(())
    }

    fn scatter_column(&mut self, k: usize) {
        for slot in self.ordered.column(k) {
            self.x[self.ordered.row_idx[slot]] = self.values[slot];
        }
    }

    fn factor_column<const REQUIRE_MAX: bool>(
        &mut self,
        k: usize,
    ) -> std::result::Result<f64, &'static str> {
        self.dfs_reach(k);
        self.scatter_column(k);
        let mut best = NONE;
        let mut max = 0.;
        for &i in self.reach.iter().rev() {
            let v = self.x[i];
            if !v.is_finite() {
                return Err("non-finite sparse factor entry");
            }
            let p = self.inv_row_perm[i];
            if p != NONE {
                self.u.entries.push((p, v));
                update(&mut self.x, self.l.column(p), v);
                self.x[i] = T::default();
            } else if best == NONE
                || v.abs() > max
                || (v.abs() == max && self.original_row[i] < self.original_row[best])
            {
                best = i;
                max = v.abs();
            }
        }
        if max == 0. {
            return Err("singular sparse pivot");
        }
        let pivot = if self.inv_row_perm[k] == NONE
            && healthy(self.x[k], max)
            && (!REQUIRE_MAX || self.x[k].abs() == max)
        {
            k
        } else {
            best
        };
        let diag = self.x[pivot];
        self.u_diag[k] = diag;
        self.inv_row_perm[pivot] = k;
        self.row_perm[k] = pivot;
        self.x[pivot] = T::default();
        for &i in self.reach.iter().rev() {
            if self.inv_row_perm[i] == NONE {
                self.l
                    .entries
                    .push((i, std::mem::take(&mut self.x[i]) / diag));
            }
        }
        self.l.finish(k);
        self.u.finish(k);
        Ok(diag.abs() / max)
    }

    fn fixed_column<const PARTIAL: bool>(&mut self, k: usize, stage_entry: bool) -> Option<f64> {
        self.scatter_column(k);
        // The U slots themselves encode the original topological schedule.
        for (p, u) in self.u.column_mut(k) {
            *u = std::mem::take(&mut self.x[self.row_perm[*p]]);
            if !u.is_finite() {
                return None;
            }
            update(&mut self.x, self.l.column(*p), *u);
        }
        let diag = std::mem::take(&mut self.x[self.row_perm[k]]);
        let mut max = diag.abs();
        for &(i, _) in self.l.column(k) {
            if !self.x[i].is_finite() {
                return None;
            }
            max = max.max(self.x[i].abs());
        }
        if !healthy(diag, max) {
            return None;
        }
        let pivot = self.row_perm[k];
        if stage_entry && pivot != k {
            // Fresh factor prefers an available, healthy matched diagonal.
            // Otherwise it takes the largest candidate, ties by original row.
            if (self.inv_row_perm[k] > k && healthy(self.x[k], max))
                || diag.abs() != max
                || self.l.column(k).iter().any(|&(i, _)| {
                    self.x[i].abs() == max && self.original_row[i] < self.original_row[pivot]
                })
            {
                return None;
            }
        }
        self.check_pivot[k] = !stage_entry && pivot != k;
        self.u_diag[k] = diag;
        let mut changed = false;
        for (i, l) in self.l.column_mut(k) {
            let value = std::mem::take(&mut self.x[*i]) / diag;
            if PARTIAL {
                changed |= !l.same_bits(value);
            }
            *l = value;
        }
        if PARTIAL {
            self.lower_changed[k] = changed;
        }
        self.pivot_ratio[k] = diag.abs() / max;
        Some(self.pivot_ratio[k])
    }
}

impl ComplexGpLu {
    // The matched diagonal may be a locally acceptable pivot through an
    // entire gain loop while the last U column grows exponentially. Check
    // growth against each original column (MNA columns have different units)
    // before using the factors for any forward or transpose sweep readout.
    pub(crate) fn factor_frequency(&mut self, values: &[crate::Complex64]) -> Result<()> {
        let result = if self.valid {
            self.refactor(values).map(|_| ())
        } else {
            self.factor(values)
        };
        if result.is_err() {
            // Growth may already have overflowed. Revalidate the input
            // before retrying in case the failure was in load itself.
            self.load(values)?;
        } else if self.stats.min_pivot_ratio == 1. || !self.excessive_growth() {
            return Ok(());
        }
        self.factor_with_pivots::<true>()?;
        self.stats.repivots += 1;
        Ok(())
    }

    fn excessive_growth(&self) -> bool {
        (0..self.ordered.n).any(|k| {
            let scale = self.values[self.ordered.column(k)]
                .iter()
                .fold(0_f64, |m, a| m.max(a.abs()));
            // Repivot before growth can amplify roundoff past the
            // backward-error budget. Leave well-scaled factors unchanged.
            let limit = scale * (crate::linear::BACKWARD_LIMIT / f64::EPSILON);
            self.u_diag[k].abs() > limit || self.u.column(k).iter().any(|&(_, u)| u.abs() > limit)
        })
    }
}

// For a weakly grounded resistor pair with branch g and shunt t, the
// final pivot is about t while rcond is about t/(4g). Let the block
// check decide rank throughout that gap, regardless of the pivot order.
fn pivot_warning_threshold(n: usize) -> f64 {
    4. * crate::linear::rank_threshold(n)
}

impl GpLu {
    // A pivot may be healthy relative to the *remaining* column even
    // when elimination cancelled every significant bit of that column.
    fn rank_warning(&self, n: usize) -> bool {
        self.u_diag.iter().enumerate().any(|(k, p)| {
            self.u
                .column(k)
                .iter()
                .any(|&(_, u)| p.abs() <= pivot_warning_threshold(n) * u.abs())
        })
    }

    /// Solve in original coordinates and return componentwise backward error
    /// max_i |b-Ax|_i / (|b|+|A||x|)_i. Return infinity for an inconsistent
    /// numerically singular block after refinement. All RHS and
    /// work vectors have length n.
    pub fn solve_with_refinement(
        &self,
        orig_pattern: &CscPattern,
        orig_values: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        work: &mut [f64],
        residual: &mut [f64],
    ) -> f64 {
        assert_eq!(orig_pattern.n, self.ordered.n);
        assert_eq!(orig_values.len(), orig_pattern.row_idx.len());
        assert_eq!(residual.len(), self.ordered.n);
        let warning = self.rank_warning(orig_pattern.n)
            || orig_pattern.weak_reference_warning(orig_values, work, residual);
        x.copy_from_slice(rhs);
        self.solve(x, work);
        for step in 0..=2 {
            // Reuse the scratch vector for compensation, row maxima and
            // backward-error scales in turn. Keep repeated solves allocation-free.
            residual.copy_from_slice(rhs);
            work.fill(0.);
            for (j, &value) in x.iter().enumerate() {
                for slot in orig_pattern.column(j) {
                    let i = orig_pattern.row_idx[slot];
                    let a = -orig_values[slot];
                    let term = a * value;
                    let (sum, tail) = crate::linear::two_sum(residual[i], term);
                    work[i] += tail + a.mul_add(value, -term);
                    residual[i] = sum;
                }
            }
            for (r, &tail) in residual.iter_mut().zip(work.iter()) {
                *r += tail;
            }
            work.fill(0.);
            for (&i, &a) in orig_pattern.row_idx.iter().zip(orig_values) {
                work[i] = work[i].max(a.abs());
            }
            let mut scaled_rhs = 0_f64;
            let mut scaled_residual = 0_f64;
            for ((max, &r), &b) in work.iter_mut().zip(residual.iter()).zip(rhs) {
                let d = crate::linear::row_divisor(*max);
                scaled_rhs = scaled_rhs.max(b.abs() / d);
                scaled_residual = scaled_residual.max(r.abs() / d);
                *max = b.abs();
            }
            let excessive =
                scaled_rhs > 0. && scaled_residual > crate::linear::RELATIVE_LIMIT * scaled_rhs;
            for (j, &value) in x.iter().enumerate() {
                for slot in orig_pattern.column(j) {
                    work[orig_pattern.row_idx[slot]] += (orig_values[slot] * value).abs();
                }
            }
            let mut eta = 0_f64;
            for (&r, &scale) in residual.iter().zip(work.iter()) {
                if !r.is_finite() || !scale.is_finite() {
                    return f64::INFINITY;
                }
                if scale > 0. {
                    eta = eta.max(r.abs() / scale);
                }
            }
            let retry = warning && step == 0 && eta > 0.;
            if step == 2 || (!retry && eta <= 1e-13 && !excessive) {
                if excessive || warning {
                    let mut live = Matrix::new(orig_pattern.n);
                    for j in 0..orig_pattern.n {
                        for s in orig_pattern.column(j) {
                            live.add(orig_pattern.row_idx[s], j, orig_values[s]);
                        }
                    }
                    // A weak reference may require a common voltage
                    // correction. Return the error of the corrected solution.
                    return crate::linear::verify_live_into(&live, rhs, x, residual)
                        .unwrap_or(f64::INFINITY);
                }
                return eta;
            }
            self.solve(residual, work);
            for (v, &d) in x.iter_mut().zip(residual.iter()) {
                *v += d;
            }
        }
        unreachable!()
    }
}

fn healthy<T: Scalar>(diag: T, max: f64) -> bool {
    diag.is_finite() && diag.abs() != 0. && diag.abs() >= PIVOT_TOL * max
}

fn update<T: Scalar>(x: &mut [T], lower: &[Entry<T>], u: T) {
    for &(i, l) in lower {
        x[i] -= l * u;
    }
}

impl<T: Scalar> SparseLuBackend<T> for GilbertPeierls<T> {
    fn analyze(pattern: &CscPattern) -> Result<Self> {
        let n = pattern.n;
        check_offsets(n, &pattern.col_ptr, pattern.row_idx.len())?;
        let mut sorted = pattern.clone();
        for j in 0..n {
            let rows = &mut sorted.row_idx[pattern.column(j)];
            rows.sort_unstable();
            if rows.last().is_some_and(|&i| i >= n) || rows.windows(2).any(|r| r[0] == r[1]) {
                return Err(error("out-of-range or duplicate CSC row"));
            }
        }
        let matched = matching(&sorted)?;
        let col_perm = ordering::quotient_amd(ordering::graph(&sorted, &matched));
        let original_row: Vec<_> = col_perm.iter().map(|&j| matched[j]).collect();
        let row_order = inverse(&original_row);
        let slots = pattern.row_idx.len();
        let mut scatter = vec![0; slots];
        let mut ordered = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::with_capacity(slots),
        };
        let mut column = Vec::new();
        for &j in &col_perm {
            column.clear();
            column.extend(
                pattern
                    .column(j)
                    .map(|s| (row_order[pattern.row_idx[s]], s)),
            );
            column.sort_unstable();
            for &(i, src) in &column {
                scatter[src] = ordered.row_idx.len();
                ordered.row_idx.push(i);
            }
            ordered.col_ptr.push(ordered.row_idx.len());
        }
        // Preserve a no-allocation repivot for small matrices. On large
        // connected patterns the arbitrary-pivot bound can be quadratic.
        let (l, u) = if n <= 256 {
            fill_bounds(&ordered)?
        } else {
            (slots, slots)
        };
        Ok(Self {
            ordered,
            scatter,
            values: vec![T::default(); slots],
            col_perm,
            original_row,
            row_perm: vec![NONE; n],
            inv_row_perm: vec![NONE; n],
            l: Columns::new(n, l)?,
            u: Columns::new(n, u)?,
            u_diag: vec![T::default(); n],
            pivot_ratio: vec![0.; n],
            check_pivot: vec![false; n],
            lower_changed: vec![false; n],
            x: vec![T::default(); n],
            mark: vec![NONE; n],
            stack: Vec::with_capacity(n),
            reach: Vec::with_capacity(n),
            diagnostic: String::with_capacity(80),
            valid: false,
            stats: LuStats::default(),
        })
    }

    fn factor(&mut self, values: &[T]) -> Result<()> {
        self.load(values)?;
        self.factor_loaded()
    }

    fn refactor(&mut self, values: &[T]) -> Result<RefactorStatus> {
        if !self.valid {
            return Err(error("refactor requires a successful factorization"));
        }
        self.load(values)?;
        let mut ratio = 1_f64;
        for k in 0..self.ordered.n {
            let Some(r) = self.fixed_column::<false>(k, false) else {
                self.factor(values)?;
                self.stats.repivots += 1;
                return Ok(RefactorStatus::Repivoted);
            };
            ratio = ratio.min(r);
        }
        self.stats.min_pivot_ratio = ratio;
        self.stats.refactor_calls += 1;
        Ok(RefactorStatus::Reused)
    }

    fn solve(&self, rhs: &mut [T], work: &mut [T]) {
        assert!(self.valid, "solve requires a successful factorization");
        let n = self.ordered.n;
        assert_eq!(rhs.len(), n);
        assert_eq!(work.len(), n);
        for (k, &i) in self.row_perm.iter().enumerate() {
            work[k] = rhs[self.original_row[i]];
        }
        for k in 0..n {
            let v = work[k];
            for &(i, l) in self.l.column(k) {
                work[self.inv_row_perm[i]] -= l * v;
            }
        }
        for k in (0..n).rev() {
            let v = work[k] / self.u_diag[k];
            rhs[self.col_perm[k]] = v;
            for &(j, u) in self.u.column(k) {
                work[j] -= u * v;
            }
        }
    }

    fn stats(&self) -> LuStats {
        self.stats
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complex_pivots_refactor_and_report_singular_systems() {
        use crate::Complex64 as Z;
        let p = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut lu = ComplexGpLu::analyze(&p).unwrap();
        // Purely imaginary diagonal pivots must be eligible. Then force a row swap.
        let mut a = [
            Z::new(0., 3.),
            Z::new(1., 0.),
            Z::new(2., -1.),
            Z::new(1., -2.),
        ];
        lu.factor(&a).unwrap();
        let expected = [Z::new(0.5, -1.), Z::new(2., 1.)];
        for repivot in [false, true] {
            if repivot {
                a[0] = Z::default();
                assert_eq!(lu.refactor(&a).unwrap(), RefactorStatus::Repivoted);
            }
            let mut rhs = [Z::default(); 2];
            for i in 0..2 {
                rhs[i] += a[i] * expected[0];
                rhs[i] += a[2 + i] * expected[1];
            }
            lu.solve(&mut rhs, &mut [Z::default(); 2]);
            for (mut z, target) in rhs.into_iter().zip(expected) {
                z -= target;
                assert!(z.abs() < 1e-13);
            }
        }
        assert!(lu.refactor(&[Z::default(); 4]).is_err());
        a[0].im = f64::NAN;
        assert!(lu.factor(&a).is_err());
    }

    #[test]
    fn frequency_refactor_repivots_only_on_excessive_growth() -> Result<()> {
        use crate::Complex64 as Z;
        // A cyclic chain whose gain increases with frequency. Every
        // diagonal remains above the local pivot threshold at both points.
        let n = 51;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|i| 2 * i).collect(),
            row_idx: (0..n).flat_map(|i| [i, (i + 1) % n]).collect(),
        };
        let mut lu = ComplexGpLu::analyze(&pattern)?;
        for (gain, repivots) in [(1.1, 0), (3., 1)] {
            let a = [Z::new(1., 0.), Z::new(0., gain)].repeat(n);
            lu.factor_frequency(&a)?;
            assert_eq!(lu.stats().repivots, repivots);
            let mut x = vec![Z::new(1., gain); n];
            lu.solve(&mut x, &mut vec![Z::default(); n]);
            assert!(x.iter().all(|&z| (z - Z::new(1., 0.)).abs() < 1e-12));
        }
        Ok(())
    }

    fn bits(factor: &Columns) -> Vec<(usize, u64)> {
        factor
            .entries
            .iter()
            .map(|&(i, v)| (i, v.to_bits()))
            .collect()
    }

    fn stage(lu: &mut GpLu, iter: usize, csc: &[f64]) -> Result<()> {
        let source = inverse(&lu.scatter);
        lu.update_stage(iter, |slot| csc[source[slot]])
    }

    fn assert_fresh(lu: &GpLu, pattern: &CscPattern, values: &[f64]) {
        let mut fresh = GpLu::analyze(pattern).unwrap();
        fresh.factor(values).unwrap();
        assert_eq!(lu.row_perm, fresh.row_perm);
        assert_eq!(lu.l.ptr, fresh.l.ptr);
        assert_eq!(lu.u.ptr, fresh.u.ptr);
        assert_eq!(bits(&lu.l), bits(&fresh.l));
        assert_eq!(bits(&lu.u), bits(&fresh.u));
        assert!(lu
            .u_diag
            .iter()
            .zip(fresh.u_diag)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        assert_eq!(lu.stats.min_pivot_ratio, fresh.stats.min_pivot_ratio);
    }

    #[test]
    fn partial_update_follows_changed_lower_columns() {
        // Two disconnected tridiagonal blocks. Updating a multiplier in
        // column 0 reaches columns 1 and 2, leaving the other block intact.
        let pattern = CscPattern {
            n: 6,
            col_ptr: vec![0, 2, 5, 7, 9, 12, 14],
            row_idx: vec![0, 1, 0, 1, 2, 1, 2, 3, 4, 3, 4, 5, 4, 5],
        };
        let mut v = [4., 1., 1., 4., 1., 1., 4., 4., 1., 1., 4., 1., 1., 4.];
        let mut lu = GpLu::analyze(&pattern).unwrap();
        stage(&mut lu, 0, &v).unwrap();
        v[1] = -0.;
        stage(&mut lu, 0, &v).unwrap();
        assert_eq!(lu.stats.updated_columns, 3);
        assert_fresh(&lu, &pattern, &v);
        stage(&mut lu, 0, &v).unwrap();
        assert_eq!(lu.stats.updated_columns, 3);
        v[1] = 0.;
        stage(&mut lu, 1, &v).unwrap();
        assert!(lu.stats.updated_columns > 3);
        assert_fresh(&lu, &pattern, &v);
        assert_eq!(lu.stats.factor_calls, 1);
        stage(&mut lu, 4, &v).unwrap();
        assert_eq!(lu.stats.factor_calls, 2);
    }

    #[test]
    fn proportional_column_change_stops_at_unchanged_multipliers() {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 5, 7],
            row_idx: vec![0, 1, 0, 1, 2, 1, 2],
        };
        let mut values = [4., 2., 1., 4.5, 1., 1., 4.];
        let mut lu = GpLu::analyze(&pattern).unwrap();
        stage(&mut lu, 0, &values).unwrap();
        // Doubling the first column changes its pivot, but its L multiplier
        // is still 1/2. Downstream triangular updates have identical inputs.
        values[..2].copy_from_slice(&[8., 4.]);
        stage(&mut lu, 0, &values).unwrap();
        assert_eq!(lu.stats.updated_columns, 1);
        assert_eq!(lu.stats.factor_calls, 1);
        assert_fresh(&lu, &pattern, &values);
        let mut rhs = [10., 16., 14.];
        lu.solve(&mut rhs, &mut [0.; 3]);
        assert_eq!(rhs, [1., 2., 3.]);
    }

    #[test]
    fn replay_repivots_on_indirect_change_and_reloads_remaining_columns() {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 6, 9],
            row_idx: [0, 1, 2].repeat(3),
        };
        let accepted = [1., 0., 0., 1., 1., 2., 0., 1., 3.];
        let mut lu = GpLu::analyze(&pattern).unwrap();
        stage(&mut lu, 0, &accepted).unwrap();
        // Only the preceding L multiplier changes the candidates in column
        // one. Its diagonal cancels, so the speculative path swaps rows.
        let mut trial = accepted;
        trial[1] = 1.;
        trial[8] = 9.;
        stage(&mut lu, 1, &trial).unwrap();
        assert_eq!(lu.row_perm, [0, 2, 1]);
        assert_fresh(&lu, &pattern, &trial);

        // On replay the cached row-two pivot remains healthy, but the fresh
        // search prefers the restored diagonal. The fallback must load the
        // accepted last column even though the partial pass stopped earlier.
        stage(&mut lu, 0, &accepted).unwrap();
        assert_eq!(lu.stats.repivots, 2);
        assert_eq!(lu.row_perm, [0, 1, 2]);
        assert_fresh(&lu, &pattern, &accepted);
    }

    #[test]
    fn partial_refactor_repivots_below_threshold_within_stage() {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut lu = GpLu::analyze(&pattern).unwrap();
        let mut v = [1., 1., 2., 4.];
        stage(&mut lu, 0, &v).unwrap();
        v[0] = 0.1;
        stage(&mut lu, 1, &v).unwrap();
        assert_eq!(lu.stats.min_pivot_ratio, 0.1);
        assert_eq!(lu.stats.repivots, 0);
        v[0] = 0.09;
        stage(&mut lu, 2, &v).unwrap();
        assert_eq!(lu.stats.repivots, 1);
        assert_fresh(&lu, &pattern, &v);
    }

    #[test]
    fn stage_entry_rechecks_healthy_locked_pivot_after_rollback() {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 6, 9],
            row_idx: [0, 1, 2].repeat(3),
        };
        let mut lu = GpLu::analyze(&pattern).unwrap();
        let mut v = [0., 1., 2., 1., 3., 0., 1., 0., 4.];
        stage(&mut lu, 0, &v).unwrap();
        assert_eq!(lu.row_perm[0], 2);
        // A locked pivot can stay healthy while a fresh pivot chooses the
        // matched diagonal, or the smaller original row on a tie.
        for (diag, row, expected) in [(0.3, 1., 0), (0., 2., 1)] {
            v[0] = 0.;
            v[1] = 1.;
            lu.factor(&v).unwrap();
            v[0] = diag;
            v[1] = row;
            stage(&mut lu, 1, &v).unwrap();
            assert_eq!(lu.row_perm[0], 2);
            stage(&mut lu, 0, &v).unwrap();
            assert_eq!(lu.row_perm[0], expected);
            assert_fresh(&lu, &pattern, &v);
        }
        // Fail partway through a partial update, then retry the original
        // stage from the invalid cache as a rejected Newton trial would.
        let mut bad = v;
        bad[6..].fill(0.);
        assert!(stage(&mut lu, 0, &bad).is_err());
        stage(&mut lu, 0, &v).unwrap();
        assert_fresh(&lu, &pattern, &v);
    }

    #[test]
    fn refactor_preserves_every_factor_slot_and_diagonal_bit() {
        // Unsorted input rows and a numeric zero on the matched diagonal.
        // The largest candidates tie in column zero; original row one wins.
        let a = CscPattern {
            n: 4,
            col_ptr: vec![0, 4, 8, 12, 16],
            row_idx: [3, 2, 1, 0].repeat(4),
        };
        let values = [
            0.1, -2., 2., -0., 1., 0.2, 5., -1.3, 1., -0., 2.4, 4.3, 2.5, -4.1, 0., 1.,
        ];
        let mut f = GpLu::analyze(&a).unwrap();
        f.factor(&values).unwrap();
        assert_eq!(f.col_perm, [0, 1, 2, 3]);
        assert_eq!(f.original_row[f.row_perm[0]], 1);
        let previous = (
            bits(&f.l),
            bits(&f.u),
            f.u_diag.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        );
        assert_eq!(f.refactor(&values).unwrap(), RefactorStatus::Reused);
        assert_eq!(bits(&f.l), previous.0);
        assert_eq!(bits(&f.u), previous.1);
        assert!(f
            .u_diag
            .iter()
            .zip(previous.2)
            .all(|(v, bits)| v.to_bits() == bits));
    }
}
