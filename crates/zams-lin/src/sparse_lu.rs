//! CSC patterns, symbolic ordering and sparse numeric kernels.
use crate::linear::RowMatrix;
use crate::{complex::ComplexSum, Complex64};
use crate::{error, Result};
use std::ops::Range;
use std::{fmt::Write, sync::Arc};
use zams_pattern::inverse;
pub use zams_pattern::{scatter_csr_values, StructuralSingularity};

pub mod compact;
pub mod nested_dissection;
pub mod ordering;
pub use ordering::{NdBlock, NdEliminationSummary};
pub mod panel;
pub mod solve_plan;
pub mod stale_lu_gmres;
pub mod supernodal;
mod triplets;

#[doc(hidden)]
pub use triplets::check as check_triplets;

const NONE: usize = usize::MAX;
use crate::policy::LU_PIVOT_TOL as PIVOT_TOL;
pub use crate::policy::LU_REPIVOT_ITER as REPIVOT_ITER;

// Compare a run of slots per branch on repeated CSC stamps. Integer
// equality preserves the sign of zero and every bit of the final tail.
pub fn same_stamp(a: &[f64], b: &[f64]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let (a, tail_a) = a.as_chunks::<4>();
    let (b, tail_b) = b.as_chunks::<4>();
    a.iter().zip(b).all(|(x, y)| {
        (x[0].to_bits() == y[0].to_bits())
            & (x[1].to_bits() == y[1].to_bits())
            & (x[2].to_bits() == y[2].to_bits())
            & (x[3].to_bits() == y[3].to_bits())
    }) && tail_a
        .iter()
        .zip(tail_b)
        .all(|(x, y)| x.to_bits() == y.to_bits())
}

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

impl From<zams_pattern::PatternMap> for PatternMap {
    fn from(map: zams_pattern::PatternMap) -> Self {
        let zams_pattern::CscPattern {
            n,
            col_ptr,
            row_idx,
        } = map.pattern;
        Self {
            pattern: CscPattern {
                n,
                col_ptr,
                row_idx,
            },
            csr_to_csc: map.csr_to_csc,
        }
    }
}

pub fn check_offsets(n: usize, ptr: &[usize], slots: usize) -> Result<()> {
    zams_pattern::check_offsets(n, ptr, slots).map_err(error)
}

impl CscPattern {
    fn as_view(&self) -> zams_pattern::CscView<'_> {
        zams_pattern::CscView {
            n: self.n,
            col_ptr: &self.col_ptr,
            row_idx: &self.row_idx,
        }
    }

    // Structural matching resolves alternating paths in sorted row order.
    // Keep this canonicalization shared with the numeric GP ordering screen.
    #[doc(hidden)]
    pub fn sorted_matching(&self) -> Result<(Self, Vec<usize>)> {
        let n = self.n;
        check_offsets(n, &self.col_ptr, self.row_idx.len())?;
        let mut sorted = self.clone();
        for j in 0..n {
            let rows = &mut sorted.row_idx[self.column(j)];
            rows.sort_unstable();
            if rows.last().is_some_and(|&i| i >= n) || rows.windows(2).any(|r| r[0] == r[1]) {
                return Err(error("out-of-range or duplicate CSC row"));
            }
        }
        let matched = matching(&sorted)?;
        Ok((sorted, matched))
    }

    /// Strongly connected components under a simultaneous row/column permutation.
    pub fn diagonal_blocks(&self) -> Vec<Vec<usize>> {
        ordering::btf(self, &(0..self.n).collect::<Vec<_>>())
    }

    pub fn column(&self, j: usize) -> Range<usize> {
        self.as_view().column(j)
    }

    // For a reciprocal island the columns are also its KCL rows.
    // Use the current numeric stamp, including after a refactor.
    pub fn weak_reference_warning(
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
        zams_pattern::CscPattern::from_csr(n, row_ptr, col_idx)
            .map(Into::into)
            .map_err(error)
    }

    pub fn from_matrix(matrix: &impl RowMatrix) -> Result<PatternMap> {
        Self::from_rows(matrix.dim(), matrix.nnz(), |i| {
            matrix.row(i).iter().map(|&(j, _)| j)
        })
    }

    pub fn from_rows<I: Iterator<Item = usize>>(
        n: usize,
        nnz: usize,
        columns: impl Fn(usize) -> I,
    ) -> Result<PatternMap> {
        zams_pattern::CscPattern::from_rows(n, nnz, columns)
            .map(Into::into)
            .map_err(error)
    }
}

/// Sparse LU policy for Newton and continuation stages.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SparseLuMode {
    /// Start each stage with a full pivot search.
    FullFactorPerStage,
    /// Reuse columns with unchanged inputs and certify the first-iteration pivots.
    /// Linear stages can also reuse the entire factor for an identical stamp.
    #[default]
    CrossStageRefactor,
    /// Use a frozen sparse LU as a right preconditioner for transient Newton.
    /// Rebuild it on a pattern change or an uncertified live-matrix solve.
    StaleLuGmres,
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
    /// Successful fixed-pivot updates, by number of columns recomputed.
    pub refactor_identity: u64,
    pub refactor_partial: u64,
    pub refactor_full: u64,
    /// Successful updates requiring a fresh pivot search (outside refactor_calls).
    pub refactor_repivot: u64,
    /// Columns numerically updated by successful partial refactors.
    pub updated_columns: u64,
    /// Certified live solves that skipped numeric LU.
    pub gmres_hits: u64,
    /// Arnoldi steps, including those discarded on fallback.
    pub gmres_iters: u64,
    /// Failed trials, including those whose fresh factorization failed.
    pub gmres_fallbacks: u64,
}

impl LuStats {
    pub fn record_refactor(&mut self, updated: u64, n: usize) {
        self.refactor_calls += 1;
        if updated == 0 {
            self.refactor_identity += 1;
        } else if updated < n as u64 {
            self.refactor_partial += 1;
        } else {
            self.refactor_full += 1;
        }
    }
}

pub fn matching(a: &CscPattern) -> Result<Vec<usize>> {
    match_columns(a).map_err(|witness| error(witness.to_string()))
}

pub fn match_columns(a: &CscPattern) -> std::result::Result<Vec<usize>, StructuralSingularity> {
    zams_pattern::match_columns(&a.as_view())
}

// Bound fill for *any* numeric row pivot sequence. In the bipartite graph
// of columns 0..=k and their incident rows, a column's entire elimination
// reach lies in its connected component. Each past pivot consumes one row.
// A future column can use pivot k only if it touches this component before
// step k. Counting its remaining input incidences bounds that row of U.
// Reserve capacity only; numeric factorization writes only actual fill.
pub fn fill_bounds(a: &CscPattern) -> Result<(usize, usize)> {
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

/// Hager–Higham estimate of the inverse 1-norm. The callback applies the
/// inverse or its transpose in place, in the same coordinates as the norm.
pub fn inverse_norm_1(probe: &mut [f64], mut solve: impl FnMut(&mut [f64], bool)) -> f64 {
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

// For a weakly grounded resistor pair with branch g and shunt t, the
// final pivot is about t while rcond is about t/(4g). Let the block
// check decide rank throughout that gap, regardless of the pivot order.
pub fn pivot_warning_threshold(n: usize) -> f64 {
    4. * crate::linear::rank_threshold(n)
}

pub fn passes_threshold(magnitude: f64, max: f64) -> bool {
    // Comparing the rounded ratio against PIVOT_TOL can change a boundary decision.
    magnitude >= PIVOT_TOL * max
}

// Magnitudes sort by unsigned IEEE bits. Infinities and all NaNs sort
// above every finite magnitude, so one final check covers the entire scan.
#[inline]
pub fn max_abs(initial: f64, mut values: impl Iterator<Item = f64>) -> f64 {
    // Reduce pairs before extending the dependency chain. This also avoids
    // a costly emulated packed u64 maximum on baseline x86-64.
    let mut peak = initial.abs().to_bits();
    while let Some(a) = values.next() {
        let a = a.abs().to_bits();
        let Some(b) = values.next() else {
            return f64::from_bits(peak.max(a));
        };
        peak = peak.max(a.max(b.abs().to_bits()));
    }
    f64::from_bits(peak)
}

// HELIX stores off-block couplings separately, so a one-entry factor
// column is a BTF singleton. Its matched pivot is the entire column
// maximum, even for a subnormal. Zero ratio requests a fresh pivot search.
#[inline]
fn factor_singleton(dst: &mut f64, diag: f64) -> f64 {
    *dst = diag;
    if diag.is_finite() && diag != 0. {
        1.
    } else {
        0.
    }
}

// Only normalized L entries feed later columns. Keep the common one-
// and two-rail cases in registers, including the sign of a zero. Longer
// columns conservatively propagate without copying the previous factor.
#[inline]
fn short_lower(lower: &[f64]) -> Option<[u64; 2]> {
    match lower {
        [] => Some([0; 2]),
        [a] => Some([a.to_bits(), 0]),
        [a, b] => Some([a.to_bits(), b.to_bits()]),
        _ => None,
    }
}

// Both HELIX schedules use a zero ratio to request a fresh pivot search.
#[inline]
fn normalize_lower(diag: f64, lower: &mut [f64]) -> f64 {
    #[inline(always)]
    fn normalize(diag: f64, lower: &mut [f64]) -> f64 {
        let Some((_, ratio)) = diag.fixed_pivot(lower.iter().copied()) else {
            return 0.;
        };
        for v in lower {
            *v /= diag;
        }
        ratio
    }
    // A diagonal block of width 1..=4 has at most three multipliers per
    // pivot. Expose the exact lengths to both the pivot check and division.
    match lower {
        [] => f64::from(diag.is_finite() && diag != 0.),
        a @ [_] => normalize(diag, a),
        a @ [_, _] => normalize(diag, a),
        a @ [_, _, _] => normalize(diag, a),
        _ => normalize(diag, lower),
    }
}

/// Structural sizes in the same units as [LuStats]. Both triangles include
/// their diagonal. Off-block couplings are separate and only enter the solve.
/// The cost counts scalar operations, also for a complex pattern.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LuPlanMetadata {
    pub dimension: usize,
    pub lower_nnz: usize,
    pub upper_nnz: usize,
    pub off_block_nnz: usize,
    pub cost: ordering::SymbolicCostModel,
}

pub trait SparseLuBackend<T = f64>: Sized + Send {
    fn analyze(pattern: &CscPattern) -> Result<Self>;
    fn factor(&mut self, values: &[T]) -> Result<()>;
    fn refactor(&mut self, values: &[T]) -> Result<RefactorStatus>;
    /// Requires a successful factorization and two vectors of dimension n.
    fn solve(&self, rhs: &mut [T], work: &mut [T]);
    fn stats(&self) -> LuStats;

    /// Inspect an installed plan without factoring. Backends without an
    /// exact pattern (including GP before pivot selection) return `None`.
    fn plan_metadata(&self) -> Option<LuPlanMetadata> {
        None
    }
}

/// A caller may measure numeric factorization without coupling the kernel
/// to the simulator's stage timers. The default has no timing overhead.
pub trait FactorProfile: Clone + Send + Sync {
    fn enter_factor() -> impl Sized;
}

impl FactorProfile for () {
    fn enter_factor() -> impl Sized {}
}

/// A solver can certify weak references against its original row matrix.
/// Only refinement that needs this final rank check requires this interface.
pub trait RankVerifier: FactorProfile {
    type Policy: Copy;
    const STRICT: Self::Policy;
    fn verify(
        pattern: &CscPattern,
        values: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        residual: &mut [f64],
        policy: Self::Policy,
        solve: impl FnOnce(&[f64]) -> Result<Vec<f64>>,
    ) -> Result<f64>;
}

// Both numeric kernels use the same reach and pivot policy.
mod scalar {
    use crate::Complex64;
    use std::ops::{Div, Mul, SubAssign};

    pub trait Scalar:
        Copy + Default + Send + Div<Output = Self> + Mul<Output = Self> + SubAssign
    {
        const BLOCK_AMD: bool;
        const EQUILIBRATE: bool = false;
        fn refresh_scales<P: super::FactorProfile>(_lu: &mut super::GilbertPeierls<Self, P>) {}
        fn abs(self) -> f64;
        fn is_finite(self) -> bool;
        fn same_bits(self, other: Self) -> bool;
        // A rounded single-precision trial must defer to the FP64 stamp.
        fn shunt_pivot<P: super::FactorProfile>(
            _lu: &mut super::GilbertPeierls<Self, P>,
            _k: usize,
        ) -> Option<Self> {
            None
        }
        /// Return the column maximum and pivot ratio for an acceptable locked pivot.
        fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)>;
    }

    impl Scalar for f64 {
        const EQUILIBRATE: bool = true;
        fn refresh_scales<P: super::FactorProfile>(lu: &mut super::GilbertPeierls<Self, P>) {
            lu.pivot_scale
                .refresh(&lu.symbolic.ordered, |s| lu.values[s]);
        }
        const BLOCK_AMD: bool = true;

        fn abs(self) -> f64 {
            self.abs()
        }
        fn is_finite(self) -> bool {
            self.is_finite()
        }
        fn same_bits(self, other: Self) -> bool {
            self.to_bits() == other.to_bits()
        }
        fn shunt_pivot<P: super::FactorProfile>(
            lu: &mut super::GilbertPeierls<f64, P>,
            k: usize,
        ) -> Option<Self> {
            lu.shunt_pivot(k)
        }
        #[inline]
        fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)> {
            let diag = self.abs();
            let max = super::max_abs(diag, lower);
            if max.to_bits() >= f64::INFINITY.to_bits() || diag.to_bits() == 0 {
                return None;
            }
            // A column maximum passes and its ratio is exactly one.
            if diag.to_bits() == max.to_bits() {
                return Some((max, 1.));
            }
            super::passes_threshold(diag, max).then(|| (max, diag / max))
        }
    }

    impl Scalar for Complex64 {
        // Frequency-domain solves depend on the rounding of global AMD.
        const BLOCK_AMD: bool = false;

        fn abs(self) -> f64 {
            self.abs()
        }
        fn is_finite(self) -> bool {
            self.is_finite()
        }
        fn same_bits(self, other: Self) -> bool {
            self.re.to_bits() == other.re.to_bits() && self.im.to_bits() == other.im.to_bits()
        }
        fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)> {
            // Check components separately as even finite inputs can overflow hypot.
            let diag = self.abs();
            let mut max = diag;
            for v in lower {
                if !v.is_finite() {
                    return None;
                }
                max = max.max(v.abs());
            }
            (self.is_finite() && diag != 0. && super::passes_threshold(diag, max))
                .then(|| (max, diag / max))
        }
    }
}
use scalar::Scalar;
type Entry<T> = (usize, T);

// Reuse the matched BTF/AMD ordering, reach and deterministic tie breaking of
// the real Gilbert-Peierls kernel. Elimination itself stays in binary32.
impl Scalar for f32 {
    const BLOCK_AMD: bool = true;

    fn abs(self) -> f64 {
        f64::from(self.abs())
    }

    fn is_finite(self) -> bool {
        self.is_finite()
    }

    fn same_bits(self, other: Self) -> bool {
        self.to_bits() == other.to_bits()
    }

    fn fixed_pivot(self, lower: impl Iterator<Item = Self>) -> Option<(f64, f64)> {
        f64::from(self).fixed_pivot(lower.map(f64::from))
    }
}

#[derive(Clone)]
#[doc(hidden)]
pub struct Columns<T = f64> {
    // Fixed-pivot updates change only the numeric entries. A new search can
    // change the fill, in which case only the searching worker detaches.
    #[doc(hidden)]
    pub ptr: Arc<[usize]>,
    #[doc(hidden)]
    pub entries: Vec<Entry<T>>,
}

impl<T> Columns<T> {
    fn new(n: usize, capacity: usize) -> Result<Self> {
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(capacity)
            .map_err(|_| error("insufficient sparse factor capacity"))?;
        Ok(Self {
            ptr: std::iter::repeat_n(0, n + 1).collect(),
            entries,
        })
    }

    #[inline]
    pub fn column(&self, k: usize) -> &[Entry<T>] {
        &self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn column_mut(&mut self, k: usize) -> &mut [Entry<T>] {
        &mut self.entries[self.ptr[k]..self.ptr[k + 1]]
    }

    fn finish(&mut self, k: usize) {
        if self.ptr[k + 1] != self.entries.len() {
            Arc::make_mut(&mut self.ptr)[k + 1] = self.entries.len();
        }
    }
}

/// Immutable triangular solves. Retain the shared ordering and numeric
/// factors, releasing all scatter, pivot-search and refactor storage.
pub struct StoredLu<P = ()>(pub GilbertPeierls<f64, P>);

impl<P: FactorProfile> GilbertPeierls<f64, P> {
    pub fn into_stored(mut self) -> StoredLu<P> {
        self.values = Vec::new();
        self.pivot_scale = PivotScaling::default();
        self.pivot_ratio = Vec::new();
        self.check_pivot = Vec::new();
        self.lower_changed = Vec::new();
        self.x = Vec::new();
        self.mark = Vec::new();
        self.stack = Vec::new();
        self.reach = Vec::new();
        self.diagnostic = String::new();
        self.l.entries.shrink_to_fit();
        self.u.entries.shrink_to_fit();
        StoredLu(self)
    }
}

impl<P: FactorProfile> StoredLu<P> {
    pub fn plan_metadata(&self) -> Option<LuPlanMetadata> {
        self.0.plan_metadata()
    }

    pub fn nnz(&self) -> usize {
        self.0.stats.nnz_l + self.0.stats.nnz_u
    }
    pub fn solve(&self, x: &mut [f64], work: &mut [f64]) {
        self.0.solve(x, work);
    }
    pub fn solve_transpose(&self, x: &mut [f64], work: &mut [f64]) {
        self.0.solve_transpose(x, work);
    }
}

pub type GpLu = GilbertPeierls<f64>;
pub type ComplexGpLu = GilbertPeierls<crate::Complex64>;

// Independent numeric workspaces on the same pattern share the matching,
// elimination order, CSC scatter map and initial factor capacities.
#[doc(hidden)]
pub struct GpSymbolic {
    #[doc(hidden)]
    pub ordered: CscPattern,
    #[doc(hidden)]
    pub scatter: Vec<usize>,
    identity_scatter: bool,
    #[doc(hidden)]
    pub col_perm: Vec<usize>,
    // Independent dense BTF blocks. The strict triangles retain these
    // lengths for every row pivot sequence, including structural zeros.
    #[doc(hidden)]
    pub small_blocks: Vec<usize>,
    // original_row[matched row coordinate] -> original RHS coordinate
    #[doc(hidden)]
    pub original_row: Vec<usize>,
    l_capacity: usize,
    u_capacity: usize,
}

// A matched MNA can already have permuted its equations. Recognize
// v(p) - v(q) = b from the two signed incidence entries in the row,
// independent of its position or a reserved zero companion diagonal.
#[derive(Clone, Copy)]
enum Incidence {
    Empty,
    One(bool, f64),
    Pair(f64),
    Other,
}

#[derive(Clone, Default)]
struct PivotScaling {
    rows: Vec<Incidence>,
    scale: Vec<f64>,
    column_peak: Vec<f64>,
    active: bool,
}

impl PivotScaling {
    fn refresh(&mut self, a: &CscPattern, value: impl Fn(usize) -> f64) -> bool {
        self.rows.fill(Incidence::Empty);
        for j in 0..a.n {
            let peak = max_abs(0., a.column(j).map(&value));
            self.column_peak[j] = peak;
            for s in a.column(j) {
                let v = value(s);
                if v == 0. {
                    continue;
                }
                let row = &mut self.rows[a.row_idx[s]];
                *row = match *row {
                    Incidence::Empty if v.abs() == 1. => Incidence::One(v.is_sign_negative(), peak),
                    Incidence::One(negative, g)
                        if v.abs() == 1. && v.is_sign_negative() != negative =>
                    {
                        Incidence::Pair(g.min(peak))
                    }
                    _ => Incidence::Other,
                };
            }
        }
        let mut changed = false;
        self.active = false;
        for (row, old) in self.rows.iter().zip(&mut self.scale) {
            // Compare KVL with KCL at the smaller terminal conductance.
            // A power of two preserves significands. Only pivot magnitudes
            // see this row multiplier. Factors, RHS, rank and residual
            // checks all stay in the original units.
            let scale = match *row {
                Incidence::Pair(g) if g > 1. && g.is_finite() => crate::linear::row_divisor(g),
                _ => 1.,
            };
            self.active |= scale != 1.;
            changed |= *old != scale;
            *old = scale;
        }
        changed
    }

    #[inline]
    fn magnitude<T: Scalar>(&self, i: usize, v: T) -> f64 {
        if T::EQUILIBRATE && self.active {
            v.abs() * self.scale[i]
        } else {
            v.abs()
        }
    }
}

/// A clone can solve immediately. The ordered CSC and factor offsets are
/// shared, while numeric entries, pivot choices and scratch are private.
#[derive(Clone)]
pub struct GilbertPeierls<T, P = ()> {
    profile: std::marker::PhantomData<P>,
    #[doc(hidden)]
    pub fill_limit: usize,
    #[doc(hidden)]
    pub symbolic: Arc<GpSymbolic>,
    #[doc(hidden)]
    pub values: Vec<T>,
    // row_perm[pivot column] -> matched row coordinate
    #[doc(hidden)]
    pub row_perm: Vec<usize>,
    #[doc(hidden)]
    pub inv_row_perm: Vec<usize>,
    // Recomputed only when a pivot order is installed. With a matched
    // diagonal throughout, L's row indices are already solve coordinates.
    identity_pivots: bool,
    #[doc(hidden)]
    pub l: Columns<T>, // unit diagonal implicit; entries in matched row coordinates
    #[doc(hidden)]
    pub u: Columns<T>, // entries in pivot coordinates, in DFS triangular-solve order
    #[doc(hidden)]
    pub u_diag: Vec<T>,
    pivot_scale: PivotScaling,
    pivot_ratio: Vec<f64>,
    // Revisit locked off-diagonals at stage entry and recovered shunt
    // pivots on every update, including within a Newton stage.
    check_pivot: Vec<bool>,
    lower_changed: Vec<bool>,
    x: Vec<T>,
    mark: Vec<usize>,
    stack: Vec<(usize, Range<usize>)>,
    reach: Vec<usize>,
    // AmsError owns its diagnostic. Reserve space before Newton iterations
    // so even a singular numeric repivot can return it without allocation.
    diagnostic: String,
    #[doc(hidden)]
    pub valid: bool,
    #[doc(hidden)]
    pub stats: LuStats,
}

impl<P: FactorProfile> GilbertPeierls<f64, P> {
    // Measure growth within each original column. A voltage column and
    // an MNA current column need not have comparable input magnitudes.
    pub fn ptc_growth(&self) -> bool {
        const LIMIT: f64 = crate::linear::BACKWARD_LIMIT / f64::EPSILON;
        self.u_diag.iter().enumerate().any(|(k, pivot)| {
            let input = self.values[self.symbolic.ordered.column(k)]
                .iter()
                .fold(0_f64, |m, v| m.max(v.abs()));
            let bound = LIMIT * input;
            pivot.abs() > bound || self.u.column(k).iter().any(|&(_, v)| v.abs() > bound)
        })
    }

    pub fn ptc_repivot(&mut self) -> Result<()> {
        self.factor_with_pivots::<true>()
    }

    // Eliminating a series contact can add a resolved shunt to a much
    // larger C/h and round it away. On the last pivot of a reciprocal
    // component, U * 1 has just the diagonal left in this row. Evaluate
    // it as (L^-T e_k)^T (A * 1), keeping shunts separate from branches.
    #[cold]
    fn shunt_pivot(&mut self, k: usize) -> Option<f64> {
        let pivot = self.weighted_shunt(k);
        // Restore the scatter even when a check rejected the candidate.
        self.x.fill(0.);
        pivot
    }

    fn weighted_shunt(&mut self, k: usize) -> Option<f64> {
        // The failed column left the scatter empty. Follow only paths to
        // k, so a ground in an unrelated block cannot supply this pivot.
        let w = &mut self.x;
        w[k] = 1.;
        for j in (0..k).rev() {
            // An earlier off-diagonal pivot may have consumed row k.
            if self.row_perm[j] == k {
                return None;
            }
            let mut weight = 0.;
            for &(i, l) in self.l.column(j) {
                weight -= l * w[i];
            }
            if weight != 0. && (self.row_perm[j] != j || weight < 0.) {
                return None;
            }
            w[j] = weight;
        }

        // Require a closed, symmetrically ordered, diagonally dominant
        // network with exact branch sums and shunt differences in the
        // assembled matrix.
        let a = &self.symbolic.ordered;
        let mut pivot = 0.;
        for (j, &weight) in w[..=k].iter().enumerate() {
            if weight == 0. {
                continue;
            }
            if self.symbolic.original_row[j] != self.symbolic.col_perm[j] {
                return None;
            }
            let mut diagonal = 0.;
            let mut branches = 0.;
            for s in a.column(j) {
                let i = a.row_idx[s];
                let v = self.values[s];
                if i == j {
                    diagonal = v;
                } else if v != 0. {
                    let reverse = a.row_idx[a.column(i)].binary_search(&j).ok()?;
                    if v > 0. || w[i] == 0. || self.values[a.col_ptr[i] + reverse] != v {
                        return None;
                    }
                    let (sum, low) = crate::linear::two_sum(branches, -v);
                    if low != 0. {
                        return None;
                    }
                    branches = sum;
                }
            }
            let (shunt, low) = crate::linear::two_sum(diagonal, -branches);
            if low != 0. || shunt < 0. {
                return None;
            }
            // Parallel stamps can round differently on the diagonal and
            // off-diagonals. Allow for about 1,000 stamps per node. The
            // weakest return in the sweep (1e-9 S on 1000 S) is still
            // about 4500 * EPS relative to the diagonal.
            if shunt > 0. && shunt <= 1024. * f64::EPSILON * diagonal {
                return None;
            }
            pivot += weight * shunt;
        }
        // A subnormal pivot can overflow a solve even for a unit RHS.
        (pivot > 0. && pivot.is_normal()).then_some(pivot)
    }

    pub fn factor_fresh_loaded(&mut self) -> Result<()> {
        if !self.valid {
            return self.factor_loaded();
        }
        f64::refresh_scales(self);
        // Recompute every column, certifying the fresh pivot (including
        // ties). While the prefix agrees, U already holds the exact DFS
        // elimination order and L holds all remaining candidates.
        let _stage = P::enter_factor();
        self.valid = false;
        let mut ratio = 1_f64;
        for k in 0..self.symbolic.ordered.n {
            let Some(r) = self.fixed_column::<false>(k, true) else {
                self.factor_suffix::<false>(k, ratio)?;
                self.stats.refactor_repivot += 1;
                return Ok(());
            };
            ratio = ratio.min(r);
        }
        self.finish_factor(ratio);
        self.stats.refactor_repivot += 1;
        Ok(())
    }

    pub fn update_stage(&mut self, iter: usize, value: impl Fn(usize) -> f64) -> Result<()> {
        if !self.valid || iter == REPIVOT_ITER {
            for (slot, dst) in self.values.iter_mut().enumerate() {
                *dst = value(slot);
            }
            return self.factor_fresh_loaded();
        }
        self.update_fixed(iter, value)
    }

    // Only the permutation survives a static DC recovery. Recreate the
    // exact DFS order (including structural zeros) without choosing pivots.
    // Every column must then pass the fresh stage-entry pivot checks.
    pub fn resume_dc(&mut self, pivots: Vec<usize>, value: impl Fn(usize) -> f64) -> Result<()> {
        debug_assert!(!self.valid && self.l.entries.is_empty() && self.u.entries.is_empty());
        self.row_perm = pivots;
        self.identity_pivots = self.row_perm.iter().copied().eq(0..self.row_perm.len());
        for k in 0..self.row_perm.len() {
            self.dfs_reach(k);
            let pivot = self.row_perm[k];
            for &i in self.reach.iter().rev() {
                let p = self.inv_row_perm[i];
                if p != NONE {
                    self.u.entries.push((p, 0.));
                } else if i != pivot {
                    self.l.entries.push((i, 0.));
                }
            }
            self.inv_row_perm[pivot] = k;
            self.l.finish(k);
            self.u.finish(k);
        }
        self.check_pivot.fill(true);
        self.update_fixed(0, value)?;
        self.valid = true;
        self.stats.nnz_l = self.l.entries.len() + self.row_perm.len();
        self.stats.nnz_u = self.u.entries.len() + self.row_perm.len();
        Ok(())
    }

    fn update_fixed(&mut self, iter: usize, value: impl Fn(usize) -> f64) -> Result<()> {
        let mut ratio = 1_f64;
        let mut updated = 0;
        // A terminal in a later column can change an earlier pivot's
        // comparison even when all of the earlier inputs are unchanged.
        let scales_changed = self.pivot_scale.refresh(&self.symbolic.ordered, &value);
        let mut any_lower_changed = false;
        for k in 0..self.symbolic.ordered.n {
            // Compare the fully assembled matrix, so integration coefficient
            // changes, wakeups, and speculative branches are all visible.
            // A recovered diagonal depends on the original shunts even
            // when an intervening L multiplier rounded to the same value.
            let mut dirty =
                scales_changed || (self.check_pivot[k] && (iter == 0 || self.row_perm[k] == k));
            let range = self.symbolic.ordered.column(k);
            let start = range.start;
            for (offset, old) in self.values[range].iter_mut().enumerate() {
                let v = value(start + offset);
                dirty |= old.to_bits() != v.to_bits();
                *old = v;
            }
            // U's structural rows name every earlier L column read by k.
            // This is the dependency closure for the actual row permutation.
            // Adjacent DC biases often change only the RHS or a few late
            // columns. Skip the walk through fill until an L multiplier
            // actually changes. Stage-entry pivot checks still apply.
            if !dirty && any_lower_changed {
                dirty = self.u.column(k).iter().any(|&(p, _)| self.lower_changed[p]);
            }
            if dirty {
                if self.fixed_column::<true>(k, iter == 0).is_none() {
                    // Earlier columns are already loaded; finish the input
                    // before discarding the partially updated factors.
                    for slot in self.symbolic.ordered.col_ptr[k + 1]..self.values.len() {
                        self.values[slot] = value(slot);
                    }
                    let _stage = P::enter_factor();
                    // Stage entry already certified the prefix. Within Newton
                    // only locked off-diagonals can disagree with a fresh
                    // search. Replay those columns in order until the first
                    // disagreement, keeping all certified L/U and DFS work.
                    let mut start = k;
                    if iter != 0 {
                        self.x.fill(0.); // discard the failed column's scatter
                        for p in 0..k {
                            if self.check_pivot[p] && self.fixed_column::<false>(p, true).is_none()
                            {
                                start = p;
                                ratio = self.pivot_ratio[..p].iter().copied().fold(1., f64::min);
                                break;
                            }
                        }
                    }
                    self.factor_suffix::<false>(start, ratio)?;
                    self.stats.repivots += 1;
                    self.stats.refactor_repivot += 1;
                    return Ok(());
                }
                any_lower_changed |= self.lower_changed[k];
                updated += 1;
            } else {
                self.lower_changed[k] = false;
            }
            ratio = ratio.min(self.pivot_ratio[k]);
        }
        self.stats.record_refactor(updated, self.symbolic.ordered.n);
        self.stats.updated_columns += updated;
        self.stats.min_pivot_ratio = ratio;
        Ok(())
    }
}

impl<T: Scalar, P: FactorProfile> GilbertPeierls<T, P> {
    fn factor_loaded(&mut self) -> Result<()> {
        self.factor_with_pivots::<false>()
    }

    pub fn factor_with_pivots<const REQUIRE_MAX: bool>(&mut self) -> Result<()> {
        let _stage = P::enter_factor();
        // Growth recovery explicitly requests the raw column maximum.
        if REQUIRE_MAX {
            self.pivot_scale.scale.fill(1.);
            self.pivot_scale.active = false;
        } else {
            T::refresh_scales(self);
        }
        self.factor_suffix::<REQUIRE_MAX>(0, 1.)
    }

    fn factor_suffix<const REQUIRE_MAX: bool>(
        &mut self,
        start: usize,
        mut ratio: f64,
    ) -> Result<()> {
        self.valid = false;
        self.check_pivot[start..].fill(false);
        // Re-arm the diagnostic after a caller recovered from a failed factor.
        self.diagnostic.reserve(80);
        self.l.entries.truncate(self.l.ptr[start]);
        self.u.entries.truncate(self.u.ptr[start]);
        if start == 0 {
            self.inv_row_perm.fill(NONE);
        } else {
            for &i in &self.row_perm[start..] {
                self.inv_row_perm[i] = NONE;
            }
        }
        // A failed fixed column can leave scattered values behind.
        self.mark.fill(NONE);
        self.x.fill(T::default());
        for k in start..self.symbolic.ordered.n {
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
            if self.l.entries.len() + self.u.entries.len() + self.symbolic.ordered.n
                > self.fill_limit
            {
                return Err(error("pivoted LU fill exceeds storage budget"));
            }
        }
        self.identity_pivots = self.row_perm.iter().copied().eq(0..self.row_perm.len());
        self.finish_factor(ratio);
        Ok(())
    }

    fn finish_factor(&mut self, ratio: f64) {
        self.valid = true;
        self.stats.factor_calls += 1;
        self.stats.min_pivot_ratio = ratio;
        self.stats.nnz_l = self.l.entries.len() + self.symbolic.ordered.n;
        self.stats.nnz_u = self.u.entries.len() + self.symbolic.ordered.n;
    }
}

impl<T: Scalar, P: FactorProfile> GilbertPeierls<T, P> {
    /// Solve Aᵀ y = b using the current numeric factors and caller-owned scratch.
    pub fn solve_transpose(&self, rhs: &mut [T], work: &mut [T]) {
        self.solve_transpose_rhs(rhs, work)
    }

    /// The RHS may be complex even when both triangular factors are real.
    /// Walk each sparse column once, including on the pivoted path.
    pub fn solve_transpose_rhs<R>(&self, rhs: &mut [R], work: &mut [R])
    where
        T: std::ops::Mul<R, Output = R>,
        R: Copy + std::ops::Div<T, Output = R> + std::ops::SubAssign,
    {
        assert!(self.valid, "solve requires a successful factorization");
        let n = self.symbolic.ordered.n;
        assert_eq!(rhs.len(), n);
        assert_eq!(work.len(), n);

        // Each stored column is a row of the transpose. Gather Qᵀ b as we
        // solve Uᵀ z = Qᵀ b; U stores its diagonal separately.
        let perm = &self.symbolic.col_perm[..n];
        let diag = &self.u_diag[..n];
        if self.l.entries.is_empty() && self.u.entries.is_empty() {
            for k in 0..n {
                work[k] = rhs[perm[k]] / diag[k];
            }
            for (&i, &v) in self.symbolic.original_row.iter().zip(work.iter()) {
                rhs[i] = v;
            }
            return;
        }
        for k in 0..n {
            let mut v = rhs[perm[k]];
            for &(j, u) in self.u.column(k) {
                v -= u * work[j];
            }
            work[k] = v / diag[k];
        }
        // L has unit diagonal and stores row indices before numeric pivoting.
        // Scatter Pᵀ w through both the pivot permutation and the row matching.
        if self.identity_pivots {
            self.transpose_lower(rhs, work, |i| i, |k| k);
        } else {
            self.transpose_lower(rhs, work, |i| self.inv_row_perm[i], |k| self.row_perm[k]);
        }
    }

    #[inline]
    fn transpose_lower<R>(
        &self,
        rhs: &mut [R],
        work: &mut [R],
        position: impl Fn(usize) -> usize,
        row: impl Fn(usize) -> usize,
    ) where
        T: std::ops::Mul<R, Output = R>,
        R: Copy + std::ops::SubAssign,
    {
        for k in (0..work.len()).rev() {
            let mut v = work[k];
            for &(i, l) in self.l.column(k) {
                v -= l * work[position(i)];
            }
            work[k] = v;
            rhs[self.symbolic.original_row[row(k)]] = v;
        }
    }
}

impl<T: Scalar, P: FactorProfile> GilbertPeierls<T, P> {
    // DFS on pivot row -> rows of its L column; reverse postorder is the
    // triangular solve schedule. Unpivoted rows are leaves, including zeros.
    fn dfs_reach(&mut self, k: usize) {
        self.reach.clear();
        for slot in self.symbolic.ordered.column(k).rev() {
            let start = self.symbolic.ordered.row_idx[slot];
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

    pub fn load(&mut self, values: &[T]) -> Result<()> {
        if values.len() != self.symbolic.scatter.len() {
            return Err(error("wrong CSC value count"));
        }
        if self.symbolic.identity_scatter {
            self.values.copy_from_slice(values);
        } else {
            scatter_csr_values(values, &self.symbolic.scatter, &mut self.values);
        }
        Ok(())
    }

    #[inline(always)]
    fn scatter_column(&mut self, k: usize) {
        let range = self.symbolic.ordered.column(k);
        for (&row, &v) in self.symbolic.ordered.row_idx[range.clone()]
            .iter()
            .zip(&self.values[range])
        {
            self.x[row] = v;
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
            } else {
                let magnitude = self.pivot_scale.magnitude(i, v);
                if best == NONE
                    || magnitude > max
                    || (magnitude == max
                        && self.symbolic.original_row[i] < self.symbolic.original_row[best])
                {
                    best = i;
                    max = magnitude;
                }
            }
        }
        if !max.is_finite() {
            return Err("non-finite sparse pivot magnitude");
        }
        if max == 0. && best == k {
            if let Some(diag) = T::shunt_pivot(self, k) {
                self.x[k] = diag;
                self.check_pivot[k] = true;
                max = self.pivot_scale.magnitude(k, diag);
            }
        }
        if max == 0. {
            return Err("singular sparse pivot");
        }
        let pivot = if self.inv_row_perm[k] == NONE
            && healthy(self.pivot_scale.magnitude(k, self.x[k]), max)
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
        Ok(self.pivot_scale.magnitude(pivot, diag) / max)
    }

    fn fixed_column<const PARTIAL: bool>(&mut self, k: usize, stage_entry: bool) -> Option<f64> {
        self.scatter_column(k);
        // The U slots themselves encode the original topological schedule.
        for (p, u) in self.u.column_mut(k) {
            let p = *p;
            let v = std::mem::take(&mut self.x[self.row_perm[p]]);
            *u = v;
            if !v.is_finite() {
                return None;
            }
            update(&mut self.x, self.l.column(p), v);
        }
        let pivot = self.row_perm[k];
        let diag = std::mem::take(&mut self.x[pivot]);
        let lower = self.l.column_mut(k);
        let mag = |i, v| self.pivot_scale.magnitude(i, v);
        let (max, ratio) = if !T::EQUILIBRATE || !self.pivot_scale.active {
            diag.fixed_pivot(lower.iter().map(|&(i, _)| self.x[i]))?
        } else {
            mag(pivot, diag).fixed_pivot(lower.iter().map(|&(i, _)| mag(i, self.x[i])))?
        };
        if stage_entry && pivot != k {
            // Fresh factor prefers an available, healthy matched diagonal.
            // Otherwise it takes the largest candidate, ties by original row.
            if (self.inv_row_perm[k] > k && healthy(mag(k, self.x[k]), max))
                || mag(pivot, diag) != max
                || lower.iter().any(|&(i, _)| {
                    mag(i, self.x[i]) == max
                        && self.symbolic.original_row[i] < self.symbolic.original_row[pivot]
                })
            {
                return None;
            }
        }
        self.check_pivot[k] = !stage_entry && pivot != k;
        self.u_diag[k] = diag;
        let mut changed = false;
        for (i, l) in lower {
            let value = std::mem::take(&mut self.x[*i]) / diag;
            if PARTIAL {
                changed |= !l.same_bits(value);
            }
            *l = value;
        }
        if PARTIAL {
            self.lower_changed[k] = changed;
        }
        self.pivot_ratio[k] = ratio;
        Some(ratio)
    }
}

// A large floating reactance and a small shunt share a diagonal entry.
// Retain the rounding error of the frequency stamp as well as the LU
// residual, even when the two stamped susceptances round to the same value.
pub struct NoiseFactor<'a, P = ()> {
    pub lu: &'a GilbertPeierls<Complex64, P>,
    tail: Vec<Complex64>,
}

impl<P: FactorProfile> NoiseFactor<'_, P> {
    pub fn needs_refinement(&self) -> bool {
        !self.tail.is_empty()
    }

    pub fn refined_adjoint(
        &self,
        rhs: &[Complex64],
        work: &mut [Complex64],
    ) -> Result<Vec<ComplexSum>> {
        let mut scratch = NoiseAdjointScratch::new(rhs.len());
        self.lu.refined_adjoint_into(
            &self.tail,
            rhs,
            work,
            &mut scratch.correction,
            &mut scratch.h,
        )?;
        Ok(scratch.h)
    }
}

pub struct NoiseAdjointScratch {
    correction: Vec<Complex64>,
    h: Vec<ComplexSum>,
    tail: Vec<Complex64>,
}

impl NoiseAdjointScratch {
    pub fn new(n: usize) -> Self {
        Self {
            correction: vec![Complex64::default(); n],
            h: vec![ComplexSum::default(); n],
            tail: Vec::new(),
        }
    }

    pub fn solve(
        &mut self,
        lu: &GilbertPeierls<Complex64, impl FactorProfile>,
        tails: impl ExactSizeIterator<Item = Complex64>,
        rhs: &[Complex64],
        work: &mut [Complex64],
    ) -> Result<&[ComplexSum]> {
        self.solve_with_refinement(lu, tails, rhs, work, false)
    }

    pub fn solve_with_refinement(
        &mut self,
        lu: &GilbertPeierls<Complex64, impl FactorProfile>,
        tails: impl ExactSizeIterator<Item = Complex64>,
        rhs: &[Complex64],
        work: &mut [Complex64],
        force: bool,
    ) -> Result<&[ComplexSum]> {
        lu.fill_noise_tail(tails, &mut self.tail, force);
        lu.refined_adjoint_into(&self.tail, rhs, work, &mut self.correction, &mut self.h)?;
        Ok(&self.h)
    }
}

impl<P: FactorProfile> GilbertPeierls<Complex64, P> {
    // HB retains the unfactored stamp in permuted CSC order already. Check
    // both words after wave and probe assembly, including signed zero. On
    // any change repeat the full pivot search for fresh-factor rounding.
    pub fn factor_if_changed(&mut self, values: &[Complex64]) -> Result<()> {
        if self.valid
            && values.len() == self.symbolic.scatter.len()
            && values.iter().zip(&self.symbolic.scatter).all(|(z, &slot)| {
                let old = self.values[slot];
                z.re.to_bits() == old.re.to_bits() && z.im.to_bits() == old.im.to_bits()
            })
        {
            return Ok(());
        }
        self.factor(values)
    }

    // Refine against the stored, unfactored CSC columns. Noise readouts
    // need the correction even when adding it to a node would round it away.
    fn refined_adjoint_into(
        &self,
        tails: &[Complex64],
        rhs: &[Complex64],
        work: &mut [Complex64],
        correction: &mut [Complex64],
        h: &mut [ComplexSum],
    ) -> Result<()> {
        correction.copy_from_slice(rhs);
        self.solve_transpose(correction, work);
        // Reset both words, even when the previous point needed refinement.
        for (x, &z) in h.iter_mut().zip(correction.iter()) {
            *x = ComplexSum::from(z);
        }
        if tails.is_empty() {
            return Ok(());
        }
        for _ in 0..3 {
            for (k, &j) in self.symbolic.col_perm.iter().enumerate() {
                let mut residual = ComplexSum::from(rhs[j]);
                for slot in self.symbolic.ordered.column(k) {
                    let x = h[self.symbolic.original_row[self.symbolic.ordered.row_idx[slot]]];
                    let a = self.values[slot] * -1.;
                    residual.add_scaled(x, a);
                    let tail = tails[slot];
                    if tail != Complex64::default() {
                        residual.add_scaled(x, tail * -1.);
                    }
                }
                correction[j] = residual.value();
            }
            self.solve_transpose(correction, work);
            let mut converged = true;
            for (x, &d) in h.iter_mut().zip(correction.iter()) {
                converged &= d.abs() <= f64::EPSILON * x.value().abs();
                x.add(d);
                if !x.value().is_finite() {
                    return Err(error("non-finite noise adjoint"));
                }
            }
            if converged {
                break;
            }
        }
        Ok(())
    }

    // A new sweep chunk must start with the same pivot search as a fresh LU.
    // Retain the allocated columns and scratch, even after a growth repivot.
    pub fn start_frequency_chunk(&mut self) {
        self.valid = false;
    }

    // A floating reactance or a near resonance can leave a pivot far
    // smaller than the column it eliminates. Check in column units, since
    // voltage and KCL rows can have very different physical scales. Keep
    // the direct solve's rounding unless at least eight bits are at risk.
    fn needs_noise_refinement(&self) -> bool {
        const GROWTH: f64 = 256.;
        self.u_diag.iter().enumerate().any(|(k, pivot)| {
            let scale = self.values[self.symbolic.ordered.column(k)]
                .iter()
                .fold(0_f64, |m, a| m.max(a.abs()));
            let p = pivot.abs();
            p * GROWTH < scale
                || p > scale * GROWTH
                || self
                    .u
                    .column(k)
                    .iter()
                    .any(|&(_, u)| u.abs() > p.min(scale) * GROWTH)
        })
    }

    pub fn noise_factor(
        &self,
        tails: impl ExactSizeIterator<Item = Complex64>,
    ) -> NoiseFactor<'_, P> {
        let mut tail = Vec::new();
        self.fill_noise_tail(tails, &mut tail, false);
        NoiseFactor { lu: self, tail }
    }

    fn fill_noise_tail(
        &self,
        tails: impl ExactSizeIterator<Item = Complex64>,
        low: &mut Vec<Complex64>,
        force: bool,
    ) {
        assert_eq!(tails.len(), self.symbolic.scatter.len());
        if !force && !self.needs_noise_refinement() {
            low.clear();
            return;
        }
        low.resize(tails.len(), Complex64::default());
        for (&slot, tail) in self.symbolic.scatter.iter().zip(tails) {
            low[slot] = tail;
        }
    }

    // The matched diagonal may be a locally acceptable pivot through an
    // entire gain loop while the last U column grows exponentially. Check
    // growth against each original column (MNA columns have different units)
    // before using the factors for any forward or transpose sweep readout.
    pub fn factor_frequency(&mut self, values: &[crate::Complex64]) -> Result<()> {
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
        self.stats.refactor_repivot += 1;
        Ok(())
    }

    fn excessive_growth(&self) -> bool {
        const GROWTH: f64 = crate::linear::BACKWARD_LIMIT / f64::EPSILON;
        (0..self.symbolic.ordered.n).any(|k| {
            let input = &self.values[self.symbolic.ordered.column(k)];
            let pivot = self.u_diag[k];
            let upper = self.u.column(k);
            // max(|re|, |im|) <= hypot(re, im) <= |re| + |im|.
            // Leave a factor of two for rounding. Zero, overflow, nonfinite
            // data and anything near the boundary take the original test.
            let mut lower = 0_f64;
            for &a in input {
                if !a.is_finite() {
                    lower = f64::NAN;
                    break;
                }
                lower = lower.max(a.re.abs()).max(a.im.abs());
            }
            let bound = lower * GROWTH;
            let small = |z: Complex64| z.re.abs() + z.im.abs() < bound * 0.5;
            if bound.is_finite() && small(pivot) && upper.iter().all(|&(_, u)| small(u)) {
                return false;
            }

            let scale = input.iter().fold(0_f64, |m, a| m.max(a.abs()));
            // Repivot before growth can amplify roundoff past the
            // backward-error budget. Leave well-scaled factors unchanged.
            let limit = scale * GROWTH;
            pivot.abs() > limit || upper.iter().any(|&(_, u)| u.abs() > limit)
        })
    }
}

impl<P: FactorProfile> GilbertPeierls<f64, P> {
    // The pivoted fallback stores the original unscaled matrix. Follow
    // both row permutations just as in substitute, using absolute values
    // to bound all RHS satisfying |b| <= scales in a single pass.
    pub fn schur_pivot_margin(&self, scales: &[f64], limit: f64, work: &mut [f64]) -> bool {
        for (v, &i) in work.iter_mut().zip(&self.row_perm) {
            *v = scales[self.symbolic.original_row[i]].abs();
        }
        for k in 0..work.len() {
            let v = work[k];
            for &(i, l) in self.l.column(k) {
                work[self.inv_row_perm[i]] += l.abs() * v;
            }
        }
        for k in (0..work.len()).rev() {
            let pivot = self.u_diag[k].abs();
            let bound = work[k] / pivot;
            if !pivot.is_normal() || !bound.is_finite() || bound >= limit {
                return false;
            }
            for &(i, u) in self.u.column(k) {
                work[i] += u.abs() * bound;
            }
        }
        true
    }

    // A pivot may be healthy relative to the *remaining* column even
    // when elimination cancelled every significant bit of that column.
    pub fn rank_warning(&self, n: usize) -> bool {
        let limit = pivot_warning_threshold(n);
        self.u_diag.iter().enumerate().any(|(k, p)| {
            // Pivoting on an incidence row can leave only a unit entry
            // in U where a large conductance cancelled. Keep the original
            // column peak as well as the growth visible in U.
            (self.pivot_scale.active && p.abs() <= limit * self.pivot_scale.column_peak[k])
                || self
                    .u
                    .column(k)
                    .iter()
                    .any(|&(_, u)| p.abs() <= limit * u.abs())
        })
    }
}
impl<P: RankVerifier> GilbertPeierls<f64, P> {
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
        self.solve_refined(orig_pattern, orig_values, rhs, x, work, residual, P::STRICT)
    }

    // The same numeric factor can serve Newton and strict solves.
    #[allow(clippy::too_many_arguments)]
    pub fn solve_refined(
        &self,
        orig_pattern: &CscPattern,
        orig_values: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        work: &mut [f64],
        residual: &mut [f64],
        policy: P::Policy,
    ) -> f64 {
        assert_eq!(orig_pattern.n, self.symbolic.ordered.n);
        assert_eq!(orig_values.len(), orig_pattern.row_idx.len());
        assert_eq!(residual.len(), self.symbolic.ordered.n);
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
                scaled_rhs = scaled_rhs.max(crate::linear::scaled_magnitude(b, b.abs() / d));
                scaled_residual =
                    scaled_residual.max(crate::linear::scaled_magnitude(r, r.abs() / d));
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
                if scale > crate::linear::ETA_FLOOR {
                    eta = eta.max(r.abs() / scale);
                }
            }
            let retry = warning && step == 0 && eta > 0.;
            if step == 2 || (!retry && eta <= 1e-13 && !excessive) {
                if excessive || warning {
                    // A weak reference may require a common voltage
                    // correction. Return the error of the corrected solution.
                    return P::verify(orig_pattern, orig_values, rhs, x, residual, policy, |r| {
                        let mut d = r.to_vec();
                        self.solve(&mut d, work);
                        Ok(d)
                    })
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
    let magnitude = diag.abs();
    diag.is_finite() && magnitude != 0. && passes_threshold(magnitude, max)
}

#[inline]
fn update<T: Scalar>(x: &mut [T], column: &[Entry<T>], u: T) {
    for &(i, l) in column {
        x[i] -= l * u;
    }
}

impl<T: Scalar, P: FactorProfile> GilbertPeierls<T, P> {
    pub fn new_workspace(&self) -> Result<Self> {
        Self::from_symbolic(Arc::clone(&self.symbolic))
    }

    pub fn from_symbolic(symbolic: Arc<GpSymbolic>) -> Result<Self> {
        let n = symbolic.ordered.n;
        Ok(Self {
            profile: std::marker::PhantomData,
            fill_limit: usize::MAX,
            values: vec![T::default(); symbolic.scatter.len()],
            l: Columns::new(n, symbolic.l_capacity)?,
            u: Columns::new(n, symbolic.u_capacity)?,
            pivot_scale: if T::EQUILIBRATE {
                PivotScaling {
                    rows: vec![Incidence::Empty; n],
                    scale: vec![1.; n],
                    column_peak: vec![0.; n],
                    active: false,
                }
            } else {
                PivotScaling::default()
            },
            symbolic,
            row_perm: vec![NONE; n],
            inv_row_perm: vec![NONE; n],
            identity_pivots: false,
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

    /// Keep ID ties in blocks with a weak numeric diagonal. The sorted
    /// keys are minimum original column IDs, independent of BTF order.
    #[doc(hidden)]
    pub fn analyze_for_pivots(pattern: &CscPattern, weak_blocks: &[usize]) -> Result<Self> {
        let n = pattern.n;
        let (sorted, matched) = pattern.sorted_matching()?;
        let (col_perm, ends) = if T::BLOCK_AMD {
            ordering::btf_amd_for_pivots(&sorted, &matched, weak_blocks)
        } else {
            (ordering::amd(&sorted, &matched), Vec::new())
        };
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
        let mut first = 0;
        let small_blocks = if ends.iter().all(|&end| {
            let dense = end - first <= 4
                && (first..end).all(|k| {
                    ordered.row_idx[ordered.column(k)]
                        .iter()
                        .copied()
                        .eq(first..end)
                });
            first = end;
            dense
        }) {
            ends
        } else {
            Vec::new()
        };
        // Preserve a no-allocation repivot for small matrices. On large
        // connected patterns the arbitrary-pivot bound can be quadratic.
        let (l, u) = if n <= 256 {
            fill_bounds(&ordered)?
        } else {
            (slots, slots)
        };
        Self::from_symbolic(Arc::new(GpSymbolic {
            ordered,
            identity_scatter: scatter.iter().copied().eq(0..slots),
            scatter,
            col_perm,
            small_blocks,
            original_row,
            l_capacity: l,
            u_capacity: u,
        }))
    }
}

impl<T: Scalar, P: FactorProfile> SparseLuBackend<T> for GilbertPeierls<T, P> {
    fn analyze(pattern: &CscPattern) -> Result<Self> {
        Self::analyze_for_pivots(pattern, &[])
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
        T::refresh_scales(self);
        let mut ratio = 1_f64;
        for k in 0..self.symbolic.ordered.n {
            let Some(r) = self.fixed_column::<false>(k, false) else {
                // The failed update changed only the factors and workspace.
                self.factor_loaded()?;
                self.stats.repivots += 1;
                self.stats.refactor_repivot += 1;
                return Ok(RefactorStatus::Repivoted);
            };
            ratio = ratio.min(r);
        }
        self.stats.min_pivot_ratio = ratio;
        self.stats
            .record_refactor(self.symbolic.ordered.n as u64, self.symbolic.ordered.n);
        Ok(RefactorStatus::Reused)
    }

    fn solve(&self, rhs: &mut [T], work: &mut [T]) {
        self.gather_rhs(rhs, work);
        self.substitute(work, rhs);
    }

    fn stats(&self) -> LuStats {
        self.stats
    }

    fn plan_metadata(&self) -> Option<LuPlanMetadata> {
        if !self.valid {
            return None;
        }
        // A strict U entry at row p visits every strict L slot in column p.
        // Count from the installed offsets, including structural zeros.
        let products = self
            .u
            .entries
            .iter()
            .map(|&(p, _)| (self.l.ptr[p + 1] - self.l.ptr[p]) as u64)
            .sum();
        let n = self.symbolic.ordered.n;
        let lower = self.l.entries.len();
        let upper = self.u.entries.len();
        Some(LuPlanMetadata {
            dimension: n,
            lower_nnz: n + lower,
            upper_nnz: n + upper,
            off_block_nnz: 0,
            cost: ordering::SymbolicCostModel::new(n, lower, upper, products),
        })
    }
}

impl<T: Scalar, P: FactorProfile> GilbertPeierls<T, P> {
    // HELIX can gather a separate Newton RHS directly on a pivoted retry.
    pub fn gather_rhs(&self, rhs: &[T], work: &mut [T]) {
        assert!(self.valid, "solve requires a successful factorization");
        let n = self.symbolic.ordered.n;
        assert_eq!(rhs.len(), n);
        assert_eq!(work.len(), n);
        if self.identity_pivots {
            for (v, &i) in work.iter_mut().zip(&self.symbolic.original_row) {
                *v = rhs[i];
            }
        } else {
            for (v, &i) in work.iter_mut().zip(&self.row_perm) {
                *v = rhs[self.symbolic.original_row[i]];
            }
        }
    }

    pub fn substitute(&self, work: &mut [T], out: &mut [T]) {
        if T::BLOCK_AMD && !self.symbolic.small_blocks.is_empty() {
            let mut first = 0;
            for &end in &self.symbolic.small_blocks {
                match end - first {
                    1 => out[self.symbolic.col_perm[first]] = work[first] / self.u_diag[first],
                    2 => self.solve_block::<2>(first, work, out),
                    3 => self.solve_block::<3>(first, work, out),
                    4 => self.solve_block::<4>(first, work, out),
                    _ => unreachable!(),
                }
                first = end;
            }
            return;
        }
        let n = work.len();
        if self.identity_pivots {
            for k in 0..n {
                let v = work[k];
                for &(i, l) in self.l.column(k) {
                    work[i] -= l * v;
                }
            }
        } else {
            for k in 0..n {
                let v = work[k];
                for &(i, l) in self.l.column(k) {
                    work[self.inv_row_perm[i]] -= l * v;
                }
            }
        }
        let perm = &self.symbolic.col_perm[..n];
        let diag = &self.u_diag[..n];
        for k in (0..n).rev() {
            let v = work[k] / diag[k];
            out[perm[k]] = v;
            // Each destination occurs once in a U column. Visit the tail
            // first to issue updates near the next division early.
            for &(j, u) in self.u.column(k).iter().rev() {
                work[j] -= u * v;
            }
        }
    }

    // No couplings enter or leave these blocks. Each column has exactly
    // N-1-k lower and k upper entries, in the original DFS order. Keep the
    // divisions and every multiply/subtract (even for signed zeros).
    #[inline(always)]
    fn solve_block<const N: usize>(&self, first: usize, work: &mut [T], out: &mut [T]) {
        let x = work[first..].first_chunk_mut::<N>().unwrap();
        let diag = self.u_diag[first..].first_chunk::<N>().unwrap();
        let perm = self.symbolic.col_perm[first..].first_chunk::<N>().unwrap();
        let len = N * (N - 1) / 2;
        let lower = &self.l.entries[self.l.ptr[first]..][..len];
        let upper = &self.u.entries[self.u.ptr[first]..][..len];
        let mut slot = 0;
        for k in 0..N {
            let v = x[k];
            for _ in k + 1..N {
                let (i, l) = lower[slot];
                x[self.inv_row_perm[i] - first] -= l * v;
                slot += 1;
            }
        }
        for k in (0..N).rev() {
            let v = x[k] / diag[k];
            out[perm[k]] = v;
            slot -= k;
            for &(i, u) in &upper[slot..slot + k] {
                x[i - first] -= u * v;
            }
        }
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod shunt_tests {
    use super::*;

    #[test]
    fn stamping_roundoff_cannot_ground_a_floating_island() -> Result<()> {
        // The parallel stamps straddle the 0.75 S stamp on the second
        // diagonal, but accumulate together on the off-diagonal.
        let mut entries = Vec::new();
        for (i, j, g) in [(0, 1, 0.3), (1, 2, 0.75), (0, 1, 0.9), (2, 3, 4.)] {
            entries.extend([(i, i, g), (j, j, g), (i, j, -g), (j, i, -g)]);
        }
        let (p, a) = CscPattern::try_from_triplets::<false>(4, &entries)?;
        assert_eq!(a[3] - 1.95, f64::EPSILON);
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.x, [0.; 4]);
        Ok(())
    }

    #[test]
    fn parallel_stamps_cannot_ground_a_floating_island() -> Result<()> {
        let mut entries = Vec::new();
        let mut stamp = |i, j, g: f64| {
            entries.extend([(i, i, g), (j, j, g), (i, j, -g), (j, i, -g)]);
        };
        stamp(1, 2, 1024.);
        for _ in 0..64 {
            stamp(0, 1, 1. + 5. * 2_f64.powi(-45));
        }
        stamp(2, 3, 65536.);
        let (p, a) = CscPattern::try_from_triplets::<false>(4, &entries)?;
        // Only the diagonal at node 1 accumulates the small stamps on top of 1024 S.
        assert_eq!(a[p.column(1)].iter().sum::<f64>(), 24. * 2_f64.powi(-42));
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.x, [0.; 4]);
        Ok(())
    }

    #[test]
    fn floating_gate_cannot_reuse_the_drain_pivot() -> Result<()> {
        let (gm, gd) = (0.01, 0.001);
        let (p, a) = CscPattern::try_from_triplets::<true>(
            2,
            &[(0, 0, 0.), (0, 1, 0.), (1, 0, gm), (1, 1, gd)],
        )?;
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.row_perm[0], 1);
        // The search already skips used rows. Check recovery independently.
        assert_eq!(lu.shunt_pivot(1), None);
        assert_eq!(lu.x, [0.; 2]);
        Ok(())
    }

    fn chain(g: f64, c: f64, shunt: f64) -> (CscPattern, [f64; 7]) {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 5, 7],
            row_idx: vec![0, 1, 0, 1, 2, 1, 2],
        };
        (pattern, [g + shunt, -g, -g, g + c, -c, -c, c])
    }

    #[test]
    fn subnormal_recovered_pivot_is_rejected() -> Result<()> {
        let g = f64::MIN_POSITIVE;
        // Clear the stamping guard so recovery reaches the is_normal check.
        let (p, a) = chain(g, g * 2_f64.powi(25), 4096. * f64::EPSILON * g);
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        Ok(())
    }

    fn check_against_fresh(lu: &GpLu, p: &CscPattern, a: &[f64]) -> Result<()> {
        let mut fresh = GpLu::analyze(p)?;
        fresh.factor(a)?;
        assert!(same_stamp(&lu.u_diag, &fresh.u_diag));
        let solve = |lu: &GpLu| {
            let mut x = [1., -2., 3.];
            let mut y = x;
            lu.solve(&mut x, &mut [0.; 3]);
            lu.solve_transpose(&mut y, &mut [0.; 3]);
            (x.map(f64::to_bits), y.map(f64::to_bits))
        };
        assert_eq!(solve(lu), solve(&fresh));
        Ok(())
    }

    #[test]
    fn rejected_shunt_leaves_clean_scratch_for_refactor() -> Result<()> {
        // The inexact branch sum 0.1 + 0.7 rejects recovery mid-scan.
        let (p, mut a) = chain(0.1, 0.7, 0.);
        let mut lu = GpLu::analyze(&p)?;
        let err = lu.factor(&a).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert_eq!(lu.x, [0.; 3]);

        // Reinstall a valid factor before using the locked-pivot update.
        a[0] += 1.;
        lu.factor(&a)?;
        check_against_fresh(&lu, &p, &a)?;
        a[0] += 1.;
        assert_eq!(lu.refactor(&a)?, RefactorStatus::Reused);
        check_against_fresh(&lu, &p, &a)
    }

    #[test]
    fn positive_shunt_update_matches_fresh_factor() -> Result<()> {
        let (p, mut a) = chain(10., 2_f64.powi(25), 1e-9);
        let mut lu = GpLu::analyze(&p)?;
        let source = inverse(&lu.symbolic.scatter);
        lu.factor(&a)?;
        let previous = lu.u_diag[2];
        a[0] = 10. + 2e-9;
        lu.update_stage(1, |s| a[source[s]])?;
        assert_ne!(lu.u_diag[2], previous);
        check_against_fresh(&lu, &p, &a)
    }

    #[test]
    fn grounded_chain_sweep_recovers_the_reference_voltage() -> Result<()> {
        // All 100 shunts survive stamping but disappear in the Schur update.
        for g in [1., 4., 10., 100., 1000.] {
            for shunt in [1e-9, 3e-9, 1e-8, 3e-8, 1e-7] {
                for power in 30..=33 {
                    let (p, a) = chain(g, 2_f64.powi(power), shunt);
                    let mut lu = GpLu::analyze(&p)?;
                    lu.factor(&a)?;
                    assert!(lu.check_pivot[2]);
                    // Inject the stamped shunt current for exactly 1 V.
                    let mut x = [a[0] - g, 0., 0.];
                    lu.solve(&mut x, &mut [0.; 3]);
                    assert_eq!(x, [1.; 3], "g={g} shunt={shunt} C/h=2^{power}");
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[test]
fn refactor_rechecks_a_series_return_even_with_unchanged_multipliers() -> Result<()> {
    // An unrelated grounded node precedes the contact and capacitor.
    let pattern = CscPattern {
        n: 4,
        col_ptr: vec![0, 1, 3, 6, 8],
        row_idx: vec![0, 1, 2, 1, 2, 3, 2, 3],
    };
    let c = 2_f64.powi(25);
    let mut values = [1., 10., -10., -10., c + 10., -c, -c, c];
    let mut lu = GpLu::analyze(&pattern)?;
    let source = inverse(&lu.symbolic.scatter);
    for iter in [0, 1] {
        values[1] = 10. + 1e-9;
        lu.factor(&values)?;
        // Inject exactly the current that holds all three nodes at 1 V.
        let mut x = [0., values[1] - 10., 0., 0.];
        lu.solve(&mut x, &mut [0.; 4]);
        assert_eq!(x, [0., 1., 1., 1.]);

        // Opening the return leaves the last multiplier at -1.
        values[1] = 10.;
        let err = lu.update_stage(iter, |s| values[source[s]]).unwrap_err();
        assert!(err.to_string().contains("singular sparse pivot"), "{err}");
        assert!(!lu.valid);
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn small_btf_sweeps_match_general_dfs_after_pivoting() -> Result<()> {
    let mut pattern = CscPattern {
        n: 10,
        col_ptr: vec![0],
        row_idx: Vec::new(),
    };
    let mut values = Vec::new();
    for (start, end) in [(0, 1), (1, 3), (3, 6), (6, 10)] {
        for j in start..end {
            for i in (start..end).rev() {
                pattern.row_idx.push(i);
                // Reverse the dominant diagonal to force nontrivial pivots.
                values.push(if i + j == start + end - 1 {
                    -5.
                } else if i == j {
                    -0.
                } else {
                    (i + j) as f64 * 0.01
                });
            }
            pattern.col_ptr.push(values.len());
        }
    }
    let mut lu = GpLu::analyze(&pattern)?;
    assert_eq!(lu.symbolic.small_blocks, [1, 3, 6, 10]);
    lu.factor(&values)?;
    values[0] = 4.;
    assert_eq!(lu.refactor(&values)?, RefactorStatus::Reused);
    let rhs = [-0., 0.5, 0., -0., 0.1, 1e-20, 1e17, -1., 0.7, -1e17];
    let mut actual = rhs;
    lu.solve(&mut actual, &mut [0.; 10]);
    Arc::get_mut(&mut lu.symbolic).unwrap().small_blocks.clear();
    let mut expected = rhs;
    lu.solve(&mut expected, &mut [0.; 10]);
    assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
    Ok(())
}

#[cfg(test)]
#[test]
fn clones_share_analysis_and_solve_independently() -> Result<()> {
    let pattern = CscPattern {
        n: 4,
        col_ptr: vec![0, 2, 5, 8, 10],
        row_idx: vec![0, 1, 0, 1, 2, 1, 2, 3, 2, 3],
    };
    let values = [5., -0.5, 2., 4., 1., -1., 3., 1., 0.25, 2.];
    let analyzed = GpLu::analyze(&pattern)?;
    let mut parent = analyzed.clone();
    assert!(Arc::ptr_eq(&parent.symbolic, &analyzed.symbolic));
    parent.factor(&values)?;
    assert!(!analyzed.valid);
    let solve = |lu: &GpLu| {
        let mut x = [0.1, -0., 0.3, -1.];
        let mut y = x;
        let mut work = [0.; 4];
        lu.solve(&mut x, &mut work);
        lu.solve_transpose(&mut y, &mut work);
        (x.map(f64::to_bits), y.map(f64::to_bits))
    };
    let expected = solve(&parent);
    std::thread::scope(|scope| {
        for lane in 0..8 {
            let mut worker = parent.clone();
            let original = &parent;
            let pattern = &pattern;
            scope.spawn(move || {
                assert!(Arc::ptr_eq(&worker.symbolic, &original.symbolic));
                assert!(Arc::ptr_eq(&worker.l.ptr, &original.l.ptr));
                assert!(Arc::ptr_eq(&worker.u.ptr, &original.u.ptr));
                assert_ne!(worker.l.entries.as_ptr(), original.l.entries.as_ptr());
                assert_ne!(worker.x.as_ptr(), original.x.as_ptr());
                assert_eq!(solve(&worker), expected);
                let mut stamp = values;
                stamp[0] += (lane + 1) as f64;
                assert_eq!(worker.refactor(&stamp).unwrap(), RefactorStatus::Reused);
                assert!(Arc::ptr_eq(&worker.l.ptr, &original.l.ptr));
                assert_ne!(solve(&worker), expected);
                stamp[0] = 0.;
                assert_eq!(worker.refactor(&stamp).unwrap(), RefactorStatus::Repivoted);
                let mut fresh = GpLu::analyze(pattern).unwrap();
                fresh.factor(&stamp).unwrap();
                assert_eq!(solve(&worker), solve(&fresh));
            });
        }
    });
    assert_eq!(solve(&parent), expected);
    assert_eq!(parent.stats().repivots, 0);
    Ok(())
}
