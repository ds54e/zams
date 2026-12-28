//! Equilibrated sparse FP32 LU with refinement in the original FP64 equations.
//!
//! A factor binds a single assembled CSC stamp. Forward and adjoint solves
//! share only immutable factors. Keep each [`PxReport`] with its RHS for replay.

use super::{
    max_abs, scatter_csr_values, Columns, CscPattern, GilbertPeierls, GpLu, Scalar,
    SparseLuBackend, StoredLu,
};
use crate::linear::{
    all_finite, compensated_row, parallel, parallel_indexed_jobs, row_divisor, verify_refined, Csc,
    Matrix, RankPolicy,
};
use crate::{error, Result};
use std::borrow::Cow;
use std::mem::{size_of, size_of_val};
use std::sync::OnceLock;

const GMRES_MAX: usize = 12;
const SLOW: f64 = 0.1;
const PIVOT_FLOOR: f64 = 1e-6;

#[derive(Clone, Copy, Debug)]
pub struct PxConfig {
    /// Componentwise backward error in the original equations. Only verified
    /// FP64 roundoff on subnormal scales can exceed it (see [`PxReport::eta_floored`]).
    pub tol: f64,
    /// Number of ordinary corrections after the initial triangular solve.
    pub max_ir_iters: usize,
    /// Budget for independent FP64 rows. Krylov reductions stay in index order.
    pub workers: usize,
}

impl Default for PxConfig {
    fn default() -> Self {
        Self {
            tol: 1e-12,
            max_ir_iters: 4,
            workers: 1,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PxFallback {
    /// The scaled matrix cannot be represented safely in the packed factor.
    OverflowGuard,
    /// Elimination failed or a column violated the pivot or growth bound.
    SmallPivot,
    /// The mixed-precision trial could not certify this RHS.
    ResidualGate,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PxDecision {
    Ir,
    GmresIr,
    FallbackFp64(PxFallback),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PxReport {
    pub decision: PxDecision,
    /// Unfloored maximum of |b - A x| / (|b| + |A| |x|) over the returned
    /// solution's rows, using Aᵀ for adjoints and counting 0/0 as zero.
    pub omega: f64,
    /// True only when the live FP64 verifier accepted an above-tolerance
    /// `omega` confined to rows with subnormal denominators.
    pub eta_floored: bool,
    /// Ordinary corrections attempted, including those discarded on fallback.
    pub ir_iters: usize,
    pub gmres_iters: usize,
    /// Contraction of the last ordinary correction in the equilibrated infinity norm.
    pub last_rho: Option<f64>,
}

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

struct Scaling {
    dr: Vec<f64>,
    dc: Vec<f64>,
}

impl Scaling {
    // Transposing Dr A Dc exchanges the equation and unknown scalings.
    fn for_system(&self, transpose: bool) -> (&[f64], &[f64]) {
        if transpose {
            (&self.dc, &self.dr)
        } else {
            (&self.dr, &self.dc)
        }
    }

    // Simultaneous Ruiz sweeps. Recompute from the original stamp each time
    // so the last matrix and the two solve scalings agree before conversion.
    fn ruiz(a: &CscPattern, values: &[f64]) -> Option<Self> {
        let mut dr = vec![1.; a.n];
        let mut dc = vec![1.; a.n];
        let mut rows = vec![0_f64; a.n];
        let mut cols = vec![0_f64; a.n];
        for _ in 0..12 {
            rows.fill(0.);
            cols.fill(0.);
            for (j, col) in cols.iter_mut().enumerate() {
                for s in a.column(j) {
                    let i = a.row_idx[s];
                    let v = dr[i] * values[s].abs() * dc[j];
                    if !v.is_finite() {
                        return None;
                    }
                    rows[i] = rows[i].max(v);
                    *col = col.max(v);
                }
            }
            let mut balanced = true;
            for (scale, &norm) in dr.iter_mut().chain(&mut dc).zip(rows.iter().chain(&cols)) {
                if norm == 0. {
                    return None;
                }
                balanced &= (norm - 1.).abs() <= 1e-3;
                *scale /= norm.sqrt();
            }
            if balanced {
                break;
            }
        }
        Some(Self { dr, dc })
    }
}

// (usize, f32) has the same stride as (usize, f64) on a 64-bit target.
// Pack both indices and values after pivoting, in solve coordinates.
struct Triangle {
    ptr: Box<[u32]>,
    entries: Box<[(u32, f32)]>,
}

impl Triangle {
    fn pack(src: &Columns<f32>, row: impl Fn(usize) -> usize) -> Self {
        Self {
            ptr: src.ptr.iter().map(|&p| p as u32).collect(),
            entries: src
                .entries
                .iter()
                .map(|&(i, v)| (row(i) as u32, v))
                .collect(),
        }
    }

    fn column(&self, k: usize) -> &[(u32, f32)] {
        &self.entries[self.ptr[k] as usize..self.ptr[k + 1] as usize]
    }

    fn bytes(&self) -> usize {
        size_of_val(&*self.ptr) + size_of_val(&*self.entries)
    }
}

struct Pivot {
    row: u32,
    col: u32,
    diag: f32,
}

struct Single {
    scaling: Scaling,
    pivots: Box<[Pivot]>,
    l: Triangle,
    u: Triangle,
}

fn buffer_bytes<T>(v: &Vec<T>) -> usize {
    v.capacity() * size_of::<T>()
}

fn pattern_bytes(a: &CscPattern) -> usize {
    buffer_bytes(&a.col_ptr) + buffer_bytes(&a.row_idx)
}

// GpLu::into_stored releases the elimination workspace. Count the remaining
// capacities, including the symbolic ordering and the two Arc column offsets.
fn stored_buffers(lu: &StoredLu) -> usize {
    let f = &lu.0;
    let order = &*f.symbolic;
    size_of_val(order)
        + 3 * 2 * size_of::<usize>() // three Arc reference-count pairs
        + pattern_bytes(&order.ordered)
        + buffer_bytes(&order.scatter)
        + buffer_bytes(&order.col_perm)
        + buffer_bytes(&order.original_row)
        + buffer_bytes(&order.small_blocks)
        + buffer_bytes(&f.row_perm)
        + buffer_bytes(&f.inv_row_perm)
        + buffer_bytes(&f.u_diag)
        + size_of_val(&*f.l.ptr)
        + size_of_val(&*f.u.ptr)
        + buffer_bytes(&f.l.entries)
        + buffer_bytes(&f.u.entries)
}

impl Single {
    fn factor(
        mut lu: GilbertPeierls<f32>,
        a: &CscPattern,
        values: &[f64],
    ) -> std::result::Result<Self, PxFallback> {
        use PxFallback::{OverflowGuard, SmallPivot};
        let scaling = Scaling::ruiz(a, values).ok_or(OverflowGuard)?;
        for j in 0..a.n {
            for s in a.column(j) {
                let v = scaling.dr[a.row_idx[s]] * values[s] * scaling.dc[j];
                // Preserve structural zeros. A nonzero that rounded to zero
                // already in binary64 must also trip the conversion guard.
                if values[s] != 0. && !(1e-30..=1e30).contains(&v.abs()) {
                    return Err(OverflowGuard);
                }
                lu.values[lu.symbolic.scatter[s]] = v as f32;
            }
        }
        lu.factor_with_pivots::<true>().map_err(|_| SmallPivot)?;
        // Compare with the column *before* elimination. The maximum over
        // remaining pivot candidates alone would always give a ratio of one.
        for (k, &diag) in lu.u_diag.iter().enumerate() {
            let input = &lu.values[lu.symbolic.ordered.column(k)];
            let peak = input.iter().fold(0_f32, |m, v| m.max(v.abs())) as f64;
            let pivot = f64::from(diag.abs());
            let growth_limit = peak / PIVOT_FLOOR;
            if !pivot.is_finite()
                || pivot < PIVOT_FLOOR * peak
                || pivot > growth_limit
                || lu
                    .u
                    .column(k)
                    .iter()
                    .any(|&(_, v)| f64::from(v.abs()) > growth_limit)
            {
                return Err(SmallPivot);
            }
        }
        if a.n.max(lu.l.entries.len()).max(lu.u.entries.len()) > u32::MAX as usize {
            return Err(OverflowGuard);
        }
        let pivots = lu
            .u_diag
            .iter()
            .enumerate()
            .map(|(k, &diag)| Pivot {
                row: lu.symbolic.original_row[lu.row_perm[k]] as u32,
                col: lu.symbolic.col_perm[k] as u32,
                diag,
            })
            .collect();
        Ok(Self {
            scaling,
            pivots,
            l: Triangle::pack(&lu.l, |i| lu.inv_row_perm[i]),
            u: Triangle::pack(&lu.u, |i| i),
        })
    }

    // Apply Dc U^-1 L^-1 Dr or Dr L^-T U^-T Dc, including both permutations.
    fn apply(&self, transpose: bool, rhs: &[f64], out: &mut [f64], w: &mut [f32]) -> bool {
        let (input, output) = self.scaling.for_system(transpose);
        let mut peak = 0_f64;
        for ((v, &b), &scale) in out.iter_mut().zip(rhs).zip(input) {
            *v = b * scale;
            peak = peak.max(v.abs());
        }
        if !peak.is_finite() {
            return false;
        }
        // Shift every nonzero peak into [1, 2) without rounding its mantissa.
        // Divide directly since the reciprocal of a subnormal can overflow.
        let divisor = row_divisor(peak);
        for (v, p) in w.iter_mut().zip(&self.pivots) {
            let i = if transpose { p.col } else { p.row };
            *v = (out[i as usize] / divisor) as f32;
        }
        if transpose {
            for (k, p) in self.pivots.iter().enumerate() {
                let mut v = w[k];
                for &(i, u) in self.u.column(k) {
                    v -= u * w[i as usize];
                }
                w[k] = v / p.diag;
            }
            for k in (0..w.len()).rev() {
                for &(i, l) in self.l.column(k) {
                    w[k] -= l * w[i as usize];
                }
            }
        } else {
            for k in 0..w.len() {
                for &(i, l) in self.l.column(k) {
                    w[i as usize] -= l * w[k];
                }
            }
            for k in (0..w.len()).rev() {
                w[k] /= self.pivots[k].diag;
                for &(i, u) in self.u.column(k) {
                    w[i as usize] -= u * w[k];
                }
            }
        }
        for (&v, p) in w.iter().zip(&self.pivots) {
            let i = (if transpose { p.row } else { p.col }) as usize;
            out[i] = f64::from(v) * output[i] * divisor;
        }
        all_finite(out)
    }
}

/// Immutable factor for one FP64 CSC stamp. A failed trial can populate the
/// FP64 cache but never changes the policy for a subsequent RHS.
pub struct PxFactor<'a> {
    pattern: Cow<'a, CscPattern>,
    values: Cow<'a, [f64]>,
    rows: CscPattern,
    row_values: Vec<f64>,
    config: PxConfig,
    single: std::result::Result<Single, PxFallback>,
    direct: OnceLock<Result<StoredLu>>,
}

impl<'a> PxFactor<'a> {
    /// Factor an assembled, square CSC matrix. Use
    /// [`CscPattern::try_from_triplets`] with compensation for duplicate stamps.
    pub fn factor(pattern: &'a CscPattern, values: &'a [f64], config: PxConfig) -> Result<Self> {
        Self::build(Cow::Borrowed(pattern), Cow::Borrowed(values), config)
    }

    pub(crate) fn from_matrix(matrix: &Matrix, workers: usize) -> Result<Self> {
        let csc = Csc::from(matrix);
        let pattern = CscPattern {
            n: matrix.dim(),
            col_ptr: csc.offsets,
            row_idx: csc.row_indices,
        };
        Self::build(
            Cow::Owned(pattern),
            Cow::Owned(csc.values),
            PxConfig {
                workers,
                ..PxConfig::default()
            },
        )
    }

    fn build(
        pattern: Cow<'a, CscPattern>,
        values: Cow<'a, [f64]>,
        config: PxConfig,
    ) -> Result<Self> {
        if pattern.n == 0 || config.workers == 0 || !(0. < config.tol && config.tol < 1.) {
            return Err(error("invalid Px dimension, worker count or tolerance"));
        }
        if values.len() != pattern.row_idx.len() || !all_finite(&values) {
            return Err(error("invalid Px CSC values"));
        }
        // CSC(A) is CSR(A^T). The second view allows both orientations to
        // assign whole rows to workers without scatter races or reductions.
        let map = CscPattern::from_csr(pattern.n, &pattern.col_ptr, &pattern.row_idx)?;
        let mut row_values = vec![0.; values.len()];
        scatter_csr_values(&values, &map.csr_to_csc, &mut row_values);
        let lu = GilbertPeierls::<f32>::analyze(&pattern)?;
        let factor = Self {
            single: Single::factor(lu, &pattern, &values),
            pattern,
            values,
            rows: map.pattern,
            row_values,
            config,
            direct: OnceLock::new(),
        };
        // Check a rejected factor immediately, even for b = 0.
        if factor.single.is_err() {
            factor.fp64()?;
        }
        Ok(factor)
    }

    /// The precision decision made before any RHS-dependent refinement.
    pub fn factor_decision(&self) -> PxDecision {
        match &self.single {
            Ok(_) => PxDecision::Ir,
            Err(reason) => PxDecision::FallbackFp64(*reason),
        }
    }

    /// Retained triangular storage, including offsets, indices and permutations.
    /// Excludes the original operator, equilibration and solve scratch.
    pub fn fp32_factor_bytes(&self) -> usize {
        self.single
            .as_ref()
            .map_or(0, |f| f.l.bytes() + f.u.bytes() + size_of_val(&*f.pivots))
    }

    /// Retained bytes including the factor object, owned operator views,
    /// scaling, packed triangles and any cached FP64 factor. Excludes borrowed
    /// CSC slots, allocator overhead and temporary factor/solve workspaces.
    pub fn retained_bytes(&self) -> usize {
        let mut bytes =
            size_of_val(self) + pattern_bytes(&self.rows) + buffer_bytes(&self.row_values);
        if let Cow::Owned(a) = &self.pattern {
            bytes += pattern_bytes(a);
        }
        if let Cow::Owned(v) = &self.values {
            bytes += buffer_bytes(v);
        }
        if let Ok(f) = &self.single {
            bytes += self.fp32_factor_bytes()
                + buffer_bytes(&f.scaling.dr)
                + buffer_bytes(&f.scaling.dc);
        }
        if let Some(Ok(lu)) = self.direct.get() {
            bytes += stored_buffers(lu);
        }
        bytes
    }

    /// Inspect a retained FP64 fallback without requesting one.
    pub fn stored_plan_metadata(&self) -> Option<super::LuPlanMetadata> {
        self.direct.get()?.as_ref().ok()?.plan_metadata()
    }

    fn fp64(&self) -> Result<&StoredLu> {
        self.direct
            .get_or_init(|| {
                let mut lu = GpLu::analyze(&self.pattern)?;
                lu.factor(&self.values)?;
                Ok(lu.into_stored())
            })
            .as_ref()
            .map_err(Clone::clone)
    }

    /// Solve A x = b. Only a certified solution is returned.
    pub fn solve(&self, b: &[f64]) -> Result<(Vec<f64>, PxReport)> {
        self.solve_system(b, false)
    }

    /// Solve Aᵀ λ = b with a fresh residual, Krylov basis and decision.
    pub fn solve_transpose(&self, b: &[f64]) -> Result<(Vec<f64>, PxReport)> {
        self.solve_system(b, true)
    }

    fn solve_system(&self, b: &[f64], transpose: bool) -> Result<(Vec<f64>, PxReport)> {
        if b.len() != self.pattern.n || !all_finite(b) {
            return Err(error("invalid Px RHS"));
        }
        let a = (self.pattern.as_ref(), self.values.as_ref());
        let at = (&self.rows, self.row_values.as_slice());
        // The reference screen scans CSC columns. Residuals need the opposite view.
        let (csc, (rows, values)) = if transpose { (at, a) } else { (a, at) };
        let system = System {
            csc,
            rows,
            values,
            b,
            transpose,
            config: self.config,
        };
        let mut report = PxReport {
            decision: self.factor_decision(),
            omega: f64::INFINITY,
            eta_floored: false,
            ir_iters: 0,
            gmres_iters: 0,
            last_rho: None,
        };
        let mut x = vec![0.; b.len()];
        let mut r = vec![0.; b.len()];
        if let Ok(single) = &self.single {
            if system.refine(single, &mut x, &mut r, &mut report)? {
                return Ok((x, report));
            }
            report.decision = PxDecision::FallbackFp64(PxFallback::ResidualGate);
        }

        report.omega = system.direct(self.fp64()?, &mut x, &mut r)?;
        report.eta_floored = report.omega > self.config.tol;
        Ok((x, report))
    }
}

// Each column of rows is one equation of the selected operator.
struct System<'a> {
    csc: (&'a CscPattern, &'a [f64]),
    rows: &'a CscPattern,
    values: &'a [f64],
    b: &'a [f64],
    transpose: bool,
    config: PxConfig,
}

impl System<'_> {
    fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.rows
            .column(i)
            .map(|s| (self.rows.row_idx[s], self.values[s]))
    }

    // A prescribed zero voltage (or zero adjoint branch current) must be
    // exact. Ignore inactive slots in the union of possible Newton stamps.
    fn project_zeros(&self, x: &mut [f64]) {
        for (i, &b) in self.b.iter().enumerate() {
            if b == 0. {
                let mut live = self.row(i).filter(|&(_, a)| a != 0.);
                if let (Some((j, _)), None) = (live.next(), live.next()) {
                    x[j] = 0.;
                }
            }
        }
    }

    // Start again from the original RHS. As for GpLu::solve_with_refinement,
    // a weak ground can require a common voltage shift even at tiny omega.
    fn direct(&self, lu: &StoredLu, x: &mut [f64], r: &mut [f64]) -> Result<f64> {
        let mut work = vec![0.; x.len()];
        let (columns, values) = self.csc;
        let warning = columns.weak_reference_warning(values, &mut work, r);
        let mut solve = |v: &mut [f64]| {
            if self.transpose {
                lu.solve_transpose(v, &mut work);
            } else {
                lu.solve(v, &mut work);
            }
        };
        x.copy_from_slice(self.b);
        solve(x);
        for step in 0..=2 {
            let omega = self.certify(x, r)?;
            if !warning && omega <= self.config.tol {
                return Ok(omega);
            }
            if step == 2 || omega == 0. || (step > 0 && omega <= self.config.tol) {
                break;
            }
            solve(r);
            axpy(x, 1., r);
        }
        // Use the ordinary live FP64 verifier for weak references and for
        // unresolved rows. It applies ETA_FLOOR to the componentwise ratio
        // while still checking the scaled residual of a subnormal system.
        let mut live = Matrix::new(x.len());
        for i in 0..x.len() {
            for (j, a) in self.row(i) {
                live.add(i, j, a);
            }
        }
        verify_refined(
            &live,
            self.b,
            x,
            r,
            None,
            RankPolicy::Strict,
            self.config.workers,
            |rhs| {
                let mut d = rhs.to_vec();
                solve(&mut d);
                Ok(d)
            },
        )?;
        // Verification may shift the solution and its eta skips even some
        // normal denominators. Recheck the returned vector without projection.
        let (omega, normal) = self.residual_errors(x, r)?;
        if normal > self.config.tol {
            return Err(error(
                "Px FP64 solve failed the componentwise backward-error gate",
            ));
        }
        Ok(omega)
    }

    // Keep every original residual for refinement. No normwise floor or
    // Krylov estimate can discard a component of the mixed certificate.
    fn certify(&self, x: &mut [f64], r: &mut [f64]) -> Result<f64> {
        self.project_zeros(x);
        Ok(self.residual_errors(x, r)?.0)
    }

    // Return the strict maximum and the maximum excluding subnormal scales.
    fn residual_errors(&self, x: &[f64], r: &mut [f64]) -> Result<(f64, f64)> {
        const PARTS: usize = 32;
        let size = r.len().div_ceil(PARTS).max(256);
        let mut maxima = [(0_f64, 0_f64); PARTS];
        let jobs = r.chunks_mut(size).zip(&mut maxima);
        parallel_indexed_jobs(jobs, self.config.workers, |part, (chunk, peak)| {
            for (offset, dst) in chunk.iter_mut().enumerate() {
                let i = part * size + offset;
                let (residual, scale, _) = compensated_row(self.row(i), x, self.b[i]);
                *dst = residual;
                if !residual.is_finite() || scale.is_nan() || (scale == 0. && residual != 0.) {
                    peak.0 = f64::INFINITY;
                } else if scale > 0. {
                    // Even b = A x = 2^1023 overflows the positive sum.
                    // Clamping its denominator bounds the ratio from above.
                    let ratio = residual.abs() / scale.min(f64::MAX);
                    if scale.is_subnormal() {
                        peak.1 = peak.1.max(ratio);
                    } else {
                        peak.0 = peak.0.max(ratio);
                    }
                }
            }
            Ok(())
        })?;
        let (normal, tiny) = maxima
            .into_iter()
            .fold((0_f64, 0_f64), |(a, b), (c, d)| (a.max(c), b.max(d)));
        Ok((normal.max(tiny), normal))
    }

    fn refine(
        &self,
        lu: &Single,
        x: &mut [f64],
        r: &mut [f64],
        report: &mut PxReport,
    ) -> Result<bool> {
        let mut work = vec![0_f32; x.len()];
        if !lu.apply(self.transpose, self.b, x, &mut work) {
            return Ok(false);
        }
        let mut delta = vec![0.; x.len()];
        let mut previous = None;
        let (weights, _) = lu.scaling.for_system(self.transpose);
        loop {
            report.omega = self.certify(x, r)?;
            if !report.omega.is_finite() {
                return Ok(false);
            }
            let norm = max_abs(0., r.iter().zip(weights).map(|(v, d)| v * d));
            report.last_rho = previous.map(|old| norm / old);
            if report.omega <= self.config.tol {
                return Ok(true);
            }
            if norm == 0. || !norm.is_finite() {
                return Ok(false);
            }
            if report.ir_iters == self.config.max_ir_iters
                || report.last_rho.is_some_and(|rho| rho > SLOW)
            {
                break;
            }
            if !lu.apply(self.transpose, r, &mut delta, &mut work) {
                return Ok(false);
            }
            axpy(x, 1., &delta);
            report.ir_iters += 1;
            previous = Some(norm);
        }
        // A slow correction or an exhausted ordinary budget gets one
        // bounded Krylov rescue, starting from the actual current defect.
        self.gmres(lu, x, r, &mut work, report)
    }

    // Right-preconditioned Arnoldi with two modified Gram-Schmidt passes and
    // incremental Givens QR. Store P = Z R^-1 where z_j = M^-1 v_j. This
    // updates the candidate at every step without applying the rounded
    // triangular solve to a linear combination of basis vectors.
    fn gmres(
        &self,
        lu: &Single,
        x: &mut [f64],
        r: &mut [f64],
        work: &mut [f32],
        report: &mut PxReport,
    ) -> Result<bool> {
        let mut basis = Vec::new();
        let mut directions: Vec<Vec<f64>> = Vec::new();
        let mut rotations = [(0., 0.); GMRES_MAX];
        let mut next = r.to_vec();
        // Keep v and A z in original units. The inner product is that of
        // the equilibrated residuals, <D v, D w>, in fixed row order.
        let (weights, _) = lu.scaling.for_system(self.transpose);
        let mut beta = norm(weights, &next);
        let mut g = beta;
        for j in 0..GMRES_MAX.min(x.len()) {
            if beta == 0. || !beta.is_finite() {
                break;
            }
            for v in &mut next {
                *v /= beta;
            }
            basis.push(next);
            let mut z = vec![0.; x.len()];
            if !lu.apply(self.transpose, &basis[j], &mut z, work) {
                break;
            }
            report.gmres_iters += 1;
            next = vec![0.; x.len()];
            parallel(&mut next, self.config.workers, 256, |i, dst| {
                *dst = -compensated_row(self.row(i), &z, 0.).0;
                Ok(())
            })?;
            let mut h = [0.; GMRES_MAX];
            for _ in 0..2 {
                for (hi, v) in h.iter_mut().zip(&basis) {
                    let a = dot(weights, &next, v);
                    *hi += a;
                    axpy(&mut next, -a, v);
                }
            }
            beta = norm(weights, &next);
            for (i, &(c, s)) in rotations[..j].iter().enumerate() {
                (h[i], h[i + 1]) = (c * h[i] + s * h[i + 1], c * h[i + 1] - s * h[i]);
            }
            let d = h[j].hypot(beta);
            if d == 0. || !d.is_finite() {
                break;
            }
            let (c, s) = (h[j] / d, beta / d);
            rotations[j] = (c, s);
            for (&a, p) in h.iter().zip(&directions) {
                axpy(&mut z, -a, p);
            }
            for v in &mut z {
                *v /= d;
            }
            axpy(x, c * g, &z);
            directions.push(z);
            g *= -s;
            report.omega = self.certify(x, r)?;
            if report.omega <= self.config.tol {
                report.decision = PxDecision::GmresIr;
                return Ok(true);
            }
            if !report.omega.is_finite() {
                break;
            }
        }
        Ok(false)
    }
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (dst, v) in y.iter_mut().zip(x) {
        *dst += a * v;
    }
}

fn dot(weights: &[f64], x: &[f64], y: &[f64]) -> f64 {
    weights
        .iter()
        .zip(x)
        .zip(y)
        .map(|((&d, &a), &b)| (d * a) * (d * b))
        .sum()
}

fn norm(weights: &[f64], x: &[f64]) -> f64 {
    let squared = dot(weights, x, x);
    if squared.is_normal() {
        squared.sqrt()
    } else {
        x.iter()
            .zip(weights)
            .fold(0_f64, |sum, (v, d)| sum.hypot(v * d))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::{PrecisionPolicy, SparseLinearSolver};
    use crate::sparse_lu::same_stamp;
    use PxDecision::{FallbackFp64, GmresIr, Ir};
    use PxFallback::{OverflowGuard, ResidualGate, SmallPivot};

    #[test]
    fn inspection_of_stored_lu_never_populates_the_fallback() -> Result<()> {
        let (pattern, values, rhs) = ladder(32, 4)?;
        let mut gp = GpLu::analyze(&pattern)?;
        assert!(gp.plan_metadata().is_none());
        gp.factor(&values)?;
        let mut expected = rhs.clone();
        let mut work = vec![0.; pattern.n];
        gp.solve(&mut expected, &mut work);
        let mut transpose = rhs.clone();
        gp.solve_transpose(&mut transpose, &mut work);
        let plan = gp.plan_metadata().unwrap();
        assert_eq!(plan.lower_nnz, gp.stats().nnz_l);
        assert_eq!(plan.upper_nnz, gp.stats().nnz_u);

        for workers in [1, 4] {
            let px = PxFactor::factor(
                &pattern,
                &values,
                PxConfig {
                    workers,
                    ..PxConfig::default()
                },
            )?;
            let cold = px.retained_bytes();
            assert!(px.stored_plan_metadata().is_none());
            assert!(px.direct.get().is_none());
            assert_eq!(px.retained_bytes(), cold);
            let stored = px.fp64()?;
            let bytes = px.retained_bytes();
            assert_eq!(px.stored_plan_metadata(), Some(plan));
            assert_eq!(stored.nnz(), plan.lower_nnz + plan.upper_nnz);
            let mut x = rhs.clone();
            stored.solve(&mut x, &mut work);
            assert!(same_stamp(&x, &expected));
            assert_eq!(px.stored_plan_metadata(), Some(plan));
            x.copy_from_slice(&rhs);
            stored.solve_transpose(&mut x, &mut work);
            assert!(same_stamp(&x, &transpose));
            assert_eq!(px.retained_bytes(), bytes);
        }
        assert!(gp.factor(&vec![0.; values.len()]).is_err());
        assert!(gp.plan_metadata().is_none());
        Ok(())
    }

    // Independent check in the original CSC layout, without row packing,
    // permutation, scaling or the solver's compensated row kernel.
    fn check_omega(a: &CscPattern, values: &[f64], b: &[f64], x: &[f64], transpose: bool) {
        let mut r = b.to_vec();
        let mut scale: Vec<_> = b.iter().map(|v| v.abs()).collect();
        for j in 0..a.n {
            for s in a.column(j) {
                let i = a.row_idx[s];
                let (row, col) = if transpose { (j, i) } else { (i, j) };
                let term = values[s] * x[col];
                r[row] -= term;
                scale[row] += term.abs();
            }
        }
        for (&v, d) in r.iter().zip(scale) {
            assert!(v.abs() / (d + f64::MIN_POSITIVE) <= 1e-12);
        }
    }

    // Grounded ladder, voltage-controlled current sources and an ideal voltage source.
    // The branch-current equation has a structural zero on the diagonal.
    fn ladder(nodes: usize, decades: i32) -> Result<(CscPattern, Vec<f64>, Vec<f64>)> {
        let mut entries = vec![(nodes, 0, 1.), (0, nodes, 1.)];
        let mut b = Vec::new();
        for i in 0..nodes {
            let g = 10_f64.powi(-2 - (decades - 2) * i as i32 / (nodes - 1) as i32);
            entries.push((i, i, 2. * g));
            if i > 0 {
                entries.extend([
                    (i - 1, i - 1, g),
                    (i - 1, i, -g),
                    (i, i - 1, -g),
                    (i, i, g),
                    (i, i - 1, -g),
                ]);
            }
            b.push(g * (0.25 + (i % 7) as f64));
        }
        b.push(1.25);
        let (p, a) = CscPattern::try_from_triplets::<true>(nodes + 1, &entries)?;
        Ok((p, a, b))
    }

    #[test]
    fn mna_forward_and_adjoint_match_fp64_with_half_size_factors() -> Result<()> {
        for decades in 2..=7 {
            let (p, a, b) = ladder(64, decades)?;
            let px = PxFactor::factor(&p, &a, PxConfig::default())?;
            let mut reference = GpLu::analyze(&p)?;
            reference.factor(&a)?;
            // Compare triangular payloads only, excluding symbolic ordering.
            let fp64_factor_bytes = size_of_val(&*reference.l.entries)
                + size_of_val(&*reference.u.entries)
                + size_of_val(&*reference.l.ptr)
                + size_of_val(&*reference.u.ptr)
                + size_of_val(&*reference.u_diag)
                + size_of_val(&*reference.row_perm)
                + size_of_val(&*reference.inv_row_perm);
            let fp32_factor_bytes = px.fp32_factor_bytes();
            eprintln!(
                "MNA 1e{decades} FP32/FP64 triangular bytes = {fp32_factor_bytes}/{fp64_factor_bytes} = {:.9}",
                fp32_factor_bytes as f64 / fp64_factor_bytes as f64
            );
            assert!(fp32_factor_bytes > 0 && 5 * fp32_factor_bytes < 3 * fp64_factor_bytes);
            for transpose in [false, true] {
                let mut exact = b.clone();
                let mut work = vec![0.; p.n];
                let (x, report) = if transpose {
                    reference.solve_transpose(&mut exact, &mut work);
                    px.solve_transpose(&b)?
                } else {
                    reference.solve(&mut exact, &mut work);
                    px.solve(&b)?
                };
                let difference = max_abs(0., x.iter().zip(&exact).map(|(x, y)| x - y));
                let relative = difference / max_abs(0., exact.into_iter());
                eprintln!(
                    "MNA 1e{decades} transpose={transpose} IR={} omega={:e} relative={relative:e} retained_px={}",
                    report.ir_iters, report.omega, px.retained_bytes()
                );
                assert_eq!(report.decision, Ir);
                assert!((1..=4).contains(&report.ir_iters));
                assert_eq!(report.gmres_iters, 0);
                assert!(report.omega <= 1e-12 && relative <= 1e-13);
                check_omega(&p, &a, &b, &x, transpose);
            }
            assert!(px.direct.get().is_none());
        }
        Ok(())
    }

    // After eliminating column zero the weak pivots are -d and d-t/d.
    // Rounding 1-t to one drops a coupling of relative size t/d².
    fn coupled(blocks: usize) -> Result<(CscPattern, Vec<f64>, Vec<f64>)> {
        let (d, t) = (2.8e-4, 2e-8);
        let kappa_inf = (3. - d) * (1. + 2. / (d * d - t));
        assert!((1e8..1.1e8).contains(&kappa_inf));
        let mut entries = Vec::new();
        let mut b = Vec::new();
        let matrix = [[1., 1., 0.], [1., 1. - d, 1.], [1., 1. - t, d]];
        for k in 0..blocks {
            for (i, row) in matrix.iter().enumerate() {
                for (j, &v) in row.iter().enumerate() {
                    entries.push((3 * k + i, 3 * k + j, v));
                }
            }
            b.extend([1., 0.2, -0.4]);
        }
        let (p, a) = CscPattern::try_from_triplets::<true>(3 * blocks, &entries)?;
        Ok((p, a, b))
    }

    #[test]
    fn slow_contraction_escalates_to_right_preconditioned_gmres() -> Result<()> {
        let (p, a, b) = coupled(1)?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        for (transpose, (x, report)) in [(false, px.solve(&b)?), (true, px.solve_transpose(&b)?)] {
            eprintln!("coupled transpose={transpose} {report:?}");
            assert_eq!(report.decision, GmresIr);
            assert_eq!(report.ir_iters, if transpose { 1 } else { 2 });
            assert!(report.last_rho.unwrap() > 0.1);
            assert!((1..=12).contains(&report.gmres_iters));
            assert!(report.omega <= 1e-12);
            check_omega(&p, &a, &b, &x, transpose);
        }
        assert!(px.direct.get().is_none());
        Ok(())
    }

    #[test]
    fn weighted_gmres_rescues_badly_row_scaled_mna() -> Result<()> {
        // Feed the last KCL row of the ladder from the ill-conditioned
        // block through a 100 nS VCCS. Express the latter's equations in
        // femto-units. Unweighted Arnoldi exhausts all twelve steps here.
        let nodes = 24;
        let (p, a, mut b) = ladder(nodes, 7)?;
        let (q, c, rhs) = coupled(1)?;
        let mut entries = vec![(nodes - 1, p.n, -1e-7)];
        for (offset, pattern, values, scale) in [(0, &p, &a, 1.), (p.n, &q, &c, 1e-15)] {
            for j in 0..pattern.n {
                for s in pattern.column(j) {
                    entries.push((offset + pattern.row_idx[s], offset + j, values[s] * scale));
                }
            }
        }
        b.extend(rhs.into_iter().map(|v| v * 1e-15));
        let (p, a) = CscPattern::try_from_triplets::<true>(b.len(), &entries)?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        let (x, report) = px.solve(&b)?;
        eprintln!("weighted ladder + coupled {report:?}");
        assert_eq!(report.decision, GmresIr);
        assert!(report.last_rho.unwrap() > SLOW);
        assert!((1..=GMRES_MAX).contains(&report.gmres_iters));
        assert!(report.omega <= 1e-12);
        check_omega(&p, &a, &b, &x, false);
        assert!(px.direct.get().is_none());
        Ok(())
    }

    #[test]
    fn binary_normalization_preserves_rhs_range_in_both_directions() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<true>(2, &[(0, 0, 1.), (1, 1, 1.)])?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        for b in [
            [2_f64.powi(-99), -2_f64.powi(-169)],
            [f64::from_bits(3), f64::from_bits(1)],
            [2_f64.powi(1023), -2_f64.powi(1019)],
        ] {
            for (x, report) in [px.solve(&b)?, px.solve_transpose(&b)?] {
                assert_eq!(x, b);
                assert_eq!((report.decision, report.ir_iters), (Ir, 0));
            }
        }
        // The unnormalized RHS fits in FP32, but the triangular solution
        // grows by twelve decades before the output scaling.
        let mut entries: Vec<_> = (0..7).map(|i| (i, i, 1.)).collect();
        entries.extend((0..6).map(|i| (i, i + 1, 100.)));
        let (p, a) = CscPattern::try_from_triplets::<true>(7, &entries)?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        for transpose in [false, true] {
            let mut b = [0.; 7];
            b[if transpose { 0 } else { 6 }] = 2_f64.powi(96);
            let (x, report) = px.solve_system(&b, transpose)?;
            assert_eq!(report.decision, Ir);
            assert!(max_abs(0., x.iter().copied()) > f64::from(f32::MAX));
            check_omega(&p, &a, &b, &x, transpose);
        }
        Ok(())
    }

    #[test]
    fn zero_and_underflowing_rhs_have_a_safe_zero_peak() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<true>(1, &[(0, 0, 4.)])?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        let single = px.single.as_ref().unwrap();
        assert_eq!(row_divisor(0.), 1.);
        for transpose in [false, true] {
            let (x, report) = px.solve_system(&[0.], transpose)?;
            assert_eq!(x, [0.]);
            assert_eq!(
                (report.decision, report.ir_iters, report.omega),
                (Ir, 0, 0.)
            );
            assert!(!report.eta_floored);

            // Both Ruiz factors are 1/2. Even a nonzero RHS can scale to
            // zero. The triangular solve stays finite, but its defect is real.
            let b = [f64::from_bits(1)];
            let mut x = [f64::NAN];
            assert!(single.apply(transpose, &b, &mut x, &mut [0.]));
            assert_eq!(x, [0.]);
            assert!(px.solve_system(&b, transpose).is_err());
        }
        Ok(())
    }

    #[test]
    fn fp64_fallback_preserves_a_return_lost_during_elimination() -> Result<()> {
        // A 1 Gohm return at the far end of a 0.1 ohm link. The shunt
        // survives stamping, but disappears when the first Schur update
        // puts it on the same diagonal as the capacitor's C/h.
        let c = 2_f64.powi(25);
        let entries = [
            (0, 0, 10. + 1e-9),
            (0, 1, -10.),
            (1, 0, -10.),
            (1, 1, c + 10.),
            (1, 2, -c),
            (2, 1, -c),
            (2, 2, c),
        ];
        let (p, mut a) = CscPattern::try_from_triplets::<true>(3, &entries)?;
        let b = [-10., 9., 1.];
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        assert_eq!(px.factor_decision(), FallbackFp64(SmallPivot));
        for (x, report) in [px.solve(&b)?, px.solve_transpose(&b)?] {
            assert_eq!(x, [0., 1., 1. + 1. / c]);
            assert_eq!(report.omega, 0.);
        }
        a[0] = 10.;
        assert!(PxFactor::factor(&p, &a, PxConfig::default()).is_err());

        // Give each of eight 1024-row verifier chunks recovered pivots.
        let blocks = (8 * 1024_usize).div_ceil(3);
        let mut batch = Vec::new();
        for k in 0..blocks {
            batch.extend(entries.map(|(i, j, v)| (3 * k + i, 3 * k + j, v)));
        }
        let (p, a) = CscPattern::try_from_triplets::<true>(3 * blocks, &batch)?;
        check_worker_replay(&p, &a, &b.repeat(blocks), FallbackFp64(SmallPivot))?;
        Ok(())
    }

    #[test]
    fn asymmetric_weak_ground_screens_columns_of_the_solved_operator() -> Result<()> {
        // A one-way VCCS couples a weakly grounded pair to a voltage source.
        // Only the columns of A leave the pair isolated. The live rank check
        // cannot restore its reference across an asymmetric coupling.
        let (p, a) = CscPattern::try_from_triplets::<true>(
            4,
            &[
                (0, 0, 3.),
                (0, 1, -3.),
                (1, 0, -3.),
                (1, 1, 3. + 2_f64.powi(-45)),
                (0, 2, -1.),
                (2, 2, 1.),
                (2, 3, 1.),
                (3, 2, 1.),
            ],
        )?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        assert_eq!(px.factor_decision(), FallbackFp64(SmallPivot));
        assert!(p.weak_reference_warning(&a, &mut [0.; 4], &mut [0.; 4]));
        assert!(!px
            .rows
            .weak_reference_warning(&px.row_values, &mut [0.; 4], &mut [0.; 4]));
        let b = [1., -1., 2., 0.];
        let err = px.solve(&b).unwrap_err();
        assert!(err.to_string().contains("singular matrix block"), "{err}");
        let (x, report) = px.solve_transpose(&b)?;
        assert_eq!(report.decision, FallbackFp64(SmallPivot));
        assert!(!report.eta_floored);
        check_omega(&p, &a, &b, &x, true);
        Ok(())
    }

    #[test]
    fn fp64_fallback_rejects_bad_normal_rows_even_below_eta_floor() -> Result<()> {
        // The second solution component rounds to zero. Its entire RHS is
        // lost even though the first equation dominates every global norm.
        let (p, a) =
            CscPattern::try_from_triplets::<true>(2, &[(0, 0, 1.), (1, 1, 2_f64.powi(200))])?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        for small in [2_f64.powi(-900), 2_f64.powi(-1000)] {
            let b = [1., small];
            assert!(small.is_normal());
            assert_eq!(small / a[1], 0.);
            let (r, scale, _) = compensated_row([(1, a[1])].into_iter(), &[1., 0.], small);
            assert_eq!(r.abs() / scale, 1.);
            assert!(px.solve(&b).is_err(), "RHS {small:e}");
            assert!(px.direct.get().is_some());
            assert!(px.solve_transpose(&b).is_err());
        }
        Ok(())
    }

    #[test]
    fn fp64_fallback_restores_weak_ground_and_tolerates_subnormal_roundoff() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<true>(
            5,
            &[
                (0, 0, 3. + 2_f64.powi(-45)),
                (0, 1, -3.),
                (1, 0, -3.),
                (1, 1, 3.),
                (2, 2, 3.),
                (3, 3, 7.),
                (3, 4, 1.),
                (4, 3, 1.),
            ],
        )?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        let b = [1., -1., f64::from_bits(4), 2., 0.];
        for (x, report) in [px.solve(&b)?, px.solve_transpose(&b)?] {
            assert_eq!(report.decision, FallbackFp64(SmallPivot));
            assert_eq!(x[0], 0.);
            assert!((x[1] + 1. / 3.).abs() <= f64::EPSILON);
            assert_eq!(x[2..], [f64::from_bits(1), 0., 2.]);
            // The residual is one subnormal quantum over a scale of seven.
            assert_eq!(report.omega, 1. / 7.);
            assert!(report.eta_floored);
        }
        // The entire solution would round to zero. ETA_FLOOR alone must
        // not turn a unit relative residual into a passing certificate.
        let (p, a) = CscPattern::try_from_triplets::<true>(1, &[(0, 0, 3.)])?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        assert!(px.solve(&[f64::from_bits(1)]).is_err());
        Ok(())
    }

    #[test]
    fn extreme_stiffness_and_range_guard_use_certified_direct_solve() -> Result<()> {
        let p = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let b = [1., -2.];
        // The near-singular pair has kappa_inf > 4 / 1e-13.
        for (a, reason) in [
            ([1., 1., 1., 1. + 1e-13], SmallPivot),
            ([1., 1., 1., 1. - 5e-7], SmallPivot),
            ([1., 1e-40, 0.25, 1.], OverflowGuard),
        ] {
            let px = PxFactor::factor(&p, &a, PxConfig::default())?;
            assert_eq!(px.factor_decision(), FallbackFp64(reason));
            assert_eq!(px.fp32_factor_bytes(), 0);
            for (transpose, (x, report)) in
                [(false, px.solve(&b)?), (true, px.solve_transpose(&b)?)]
            {
                assert_eq!(report.decision, FallbackFp64(reason));
                assert_eq!((report.ir_iters, report.gmres_iters), (0, 0));
                assert!(report.omega <= 1e-12);
                check_omega(&p, &a, &b, &x, transpose);
            }
        }
        Ok(())
    }

    #[test]
    fn pivot_swap_and_distinct_scales_apply_in_both_orientations() -> Result<()> {
        // A declared zero keeps the structural match on the diagonal. The
        // numeric factor must interchange the two rows.
        let (p, a) = CscPattern::try_from_triplets::<true>(
            2,
            &[(0, 0, 0.), (0, 1, 2.), (1, 0, -5.), (1, 1, 0.25)],
        )?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        let single = px.single.as_ref().unwrap();
        assert_eq!(single.pivots[0].row, 1);
        assert_ne!(single.scaling.dr, single.scaling.dc);
        let b = [3., -4.];
        for (transpose, (x, report)) in [(false, px.solve(&b)?), (true, px.solve_transpose(&b)?)] {
            assert_eq!(report.decision, Ir);
            check_omega(&p, &a, &b, &x, transpose);
        }
        Ok(())
    }

    #[test]
    fn growth_guard_catches_wilkinson_column_with_unit_pivots() -> Result<()> {
        // Every tied pivot prefers the diagonal. The last column of U
        // doubles at each elimination even though no pivot is small.
        let n = 22;
        let mut entries = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let v = if i == j || j == n - 1 {
                    1.
                } else if i > j {
                    -1.
                } else {
                    0.
                };
                entries.push((i, j, v));
            }
        }
        let (p, a) = CscPattern::try_from_triplets::<true>(n, &entries)?;
        let px = PxFactor::factor(&p, &a, PxConfig::default())?;
        let (x, report) = px.solve(&vec![1.; n])?;
        assert_eq!(report.decision, FallbackFp64(SmallPivot));
        assert_eq!(x[n - 1], 1.);
        assert_eq!(report.omega, 0.);
        Ok(())
    }

    #[test]
    fn residual_fallback_is_local_to_one_rhs_and_replays() -> Result<()> {
        // Each FP32 solve can see only the largest remaining power of two.
        // A tiny global residual still leaves a row with unit backward error.
        let b: Vec<_> = (0..14).map(|i| 2_f64.powi(980 - 150 * i)).collect();
        let entries: Vec<_> = (0..b.len()).map(|i| (i, i, 1.)).collect();
        let (p, a) = CscPattern::try_from_triplets::<true>(b.len(), &entries)?;
        let config = PxConfig::default();
        let px = PxFactor::factor(&p, &a, config)?;
        assert_eq!(px.factor_decision(), Ir);
        let retained = px.retained_bytes();
        // The diagonal factor has empty triangles. Check its exact payload
        // and allow the retained vectors to have spare capacity.
        assert_eq!(
            px.fp32_factor_bytes(),
            2 * p.col_ptr.len() * size_of::<u32>() + p.n * size_of::<Pivot>()
        );
        let view =
            (p.col_ptr.len() + p.row_idx.len()) * size_of::<usize>() + a.len() * size_of::<f64>();
        let payload = size_of_val(&px) + px.fp32_factor_bytes() + view + 2 * p.n * size_of::<f64>();
        assert!(retained >= payload);
        let mut matrix = Matrix::new(p.n);
        for i in 0..p.n {
            matrix.add(i, i, 1.);
        }
        let owned = PxFactor::from_matrix(&matrix, 1)?;
        assert!(owned.retained_bytes() >= payload + view);
        let (x, report) = px.solve(&b)?;
        eprintln!("residual gate {report:?}");
        assert_eq!(report.decision, FallbackFp64(ResidualGate));
        assert_eq!(report.ir_iters, config.max_ir_iters);
        assert!((1..=12).contains(&report.gmres_iters));
        assert_eq!(report.omega, 0.);
        assert_eq!(x, b);
        let with_cache = px.retained_bytes();
        assert!(with_cache >= retained + p.n * size_of::<f64>());
        assert_eq!(px.solve_transpose(&vec![1.; p.n])?.1.decision, Ir);
        assert_eq!(px.solve(&b)?, (x, report));
        assert_eq!(px.solve_transpose(&b)?.1, report);
        assert_eq!(px.retained_bytes(), with_cache);
        Ok(())
    }

    fn check_worker_replay(
        p: &CscPattern,
        a: &[f64],
        b: &[f64],
        expected_decision: PxDecision,
    ) -> Result<[PxReport; 2]> {
        let run = |workers| -> Result<_> {
            let mut px = SparseLinearSolver::factor_csc(p, a, workers, PrecisionPolicy::MixedPx)?;
            let forward = (px.solve(b)?, px.last_px_report().unwrap());
            let adjoint = (px.solve_transpose(b)?, px.last_px_report().unwrap());
            assert_eq!(px.decision_log(), &[expected_decision; 2]);
            Ok(([forward, adjoint], px.take_decision_log()))
        };
        let (serial, log) = run(1)?;
        for (_, report) in &serial {
            assert_eq!(report.decision, expected_decision);
        }
        for workers in [4, 8] {
            let (replay, decisions) = run(workers)?;
            assert_eq!(decisions, log);
            for ((x, report), (expected, reference)) in replay.iter().zip(&serial) {
                assert!(same_stamp(x, expected));
                assert_eq!(report.omega.to_bits(), reference.omega.to_bits());
                assert_eq!(
                    report.last_rho.map(f64::to_bits),
                    reference.last_rho.map(f64::to_bits)
                );
                assert_eq!(report, reference);
            }
        }
        Ok(serial.map(|(_, report)| report))
    }

    #[test]
    fn d1_forward_and_adjoint_are_bit_exact_across_workers() -> Result<()> {
        // Enough rows for eight active lanes, including Arnoldi products.
        let (p, mut a, b) = coupled(1024)?;
        a[p.col_ptr[2]] = 1e-40;
        for ((p, a, b), expected_decision) in [
            (ladder(4096, 7)?, Ir),
            (coupled(1024)?, GmresIr),
            ((p, a, b), FallbackFp64(OverflowGuard)),
        ] {
            check_worker_replay(&p, &a, &b, expected_decision)?;
        }
        Ok(())
    }

    #[test]
    fn multi_chunk_mixed_and_verified_fp64_are_bit_exact_across_workers() -> Result<()> {
        // Eight full 1024-row grains in the live verifier, plus a short tail.
        let n = 8 * 1024 + 1;
        let entries: Vec<_> = (0..n).map(|i| (i, i, 3.)).collect();
        let (p, a) = CscPattern::try_from_triplets::<true>(n, &entries)?;
        let mut b: Vec<_> = (1..=n).map(|i| i as f64).collect();
        for report in check_worker_replay(&p, &a, &b, Ir)? {
            assert!(report.ir_iters > 0 && !report.eta_floored);
        }
        // No FP64 value can satisfy the last row to tolerance. Acceptance
        // therefore requires verify_refined, even after direct corrections.
        b[n - 1] = f64::from_bits(4);
        for report in check_worker_replay(&p, &a, &b, FallbackFp64(ResidualGate))? {
            assert!(report.eta_floored);
            assert_eq!(report.omega, 1. / 7.);
        }
        Ok(())
    }

    #[test]
    fn singular_invalid_and_uncertifiable_inputs_fail_closed() -> Result<()> {
        let (p, _) = CscPattern::try_from_triplets::<true>(
            2,
            &[(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 1.)],
        )?;
        for a in [
            [1.; 4],
            [1., 0., 1., 0.],
            [0., 0., 1., 1.],
            [1., 0., f64::NAN, 1.],
        ] {
            assert!(PxFactor::factor(&p, &a, PxConfig::default()).is_err());
        }
        let (p, a) = CscPattern::try_from_triplets::<true>(1, &[(0, 0, 3.)])?;
        let config = PxConfig {
            tol: 1e-30,
            ..PxConfig::default()
        };
        let px = PxFactor::factor(&p, &a, config)?;
        // 3 * round(1/3) rounds to 1. The compensated residual exposes the error.
        assert!(px.solve(&[1.]).is_err());
        assert!(px.solve_transpose(&[1.]).is_err());
        assert!(px.solve(&[f64::INFINITY]).is_err());
        assert!(px.solve_transpose(&[]).is_err());
        assert_eq!(px.solve(&[0.])?.1.omega, 0.);
        Ok(())
    }
}
