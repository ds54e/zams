//! Arithmetic shared by the sparse backends and the residual checks.
pub mod complex_ldl;
pub mod factor_trait;
pub mod ldl_railless;

/// Read-only view of the solver's sparse rows, packed or unpacked.
pub trait RowMatrix {
    fn dim(&self) -> usize;
    fn nnz(&self) -> usize;
    fn row(&self, i: usize) -> &[(usize, f64)];
}

pub fn add_entry(r: &mut Vec<(usize, f64)>, j: usize, v: f64) {
    // Ordered stamps and transpose assembly append whole runs. Keep
    // duplicate contributions in insertion order, including cancellation.
    if r.last().is_none_or(|&(col, _)| col < j) {
        r.push((j, v));
        return;
    }
    match r.binary_search_by_key(&j, |p| p.0) {
        Ok(k) => r[k].1 += v,
        Err(k) => r.insert(k, (j, v)),
    }
}

// Independent tests within each group let the compiler check several
// entries per branch without changing any floating-point operations.
#[inline]
pub fn all_finite(values: &[f64]) -> bool {
    let (groups, tail) = values.as_chunks::<4>();
    groups
        .iter()
        .all(|&[a, b, c, d]| a.is_finite() & b.is_finite() & c.is_finite() & d.is_finite())
        && tail.iter().all(|v| v.is_finite())
}

// Cyclic Jacobi for a dense real symmetric matrix. Leave eigenvalues
// on the diagonal of h and return the corresponding eigenvectors by column.
pub fn symmetric_jacobi(h: &mut [Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    // Each lane rotates the same pair of entries in the original order.
    fn rotate(rows: &mut [Vec<f64>], p: usize, r: usize, c: f64, s: f64) {
        let (head, tail) = rows.split_at_mut(r);
        for (u, v) in head[p].iter_mut().zip(&mut tail[0]) {
            (*u, *v) = (c * *u - s * *v, s * *u + c * *v);
        }
    }

    let n = h.len();
    let mut vectors = vec![vec![0.; n]; n];
    for (i, v) in vectors.iter_mut().enumerate() {
        v[i] = 1.;
    }
    for _ in 0..64 {
        let mut changed = false;
        for p in 0..n {
            for r in p + 1..n {
                let x = h[p][r];
                if x.abs() <= f64::EPSILON * h[p][p].abs().sqrt() * h[r][r].abs().sqrt() {
                    continue;
                }
                let half = (h[r][r] - h[p][p]) * 0.5;
                let t = x / (half + half.hypot(x).copysign(half));
                let c = 1. / t.hypot(1.);
                let s = t * c;
                let pp = h[p][p] - t * x;
                let rr = h[r][r] + t * x;
                rotate(&mut vectors, p, r, c, s);
                rotate(h, p, r, c, s);
                h[p][p] = pp;
                h[r][r] = rr;
                h[p][r] = 0.;
                // Only future pivots need column r. Row p is authoritative
                // until this inner sweep ends, including the zero at r.
                for j in p + 1..n {
                    h[j][r] = h[r][j];
                }
                changed = true;
            }
            // Publish the completed pivot row, including the entries below
            // the diagonal for the next sweep. This includes p = n-1.
            for j in 0..n {
                h[j][p] = h[p][j];
            }
        }
        if !changed {
            return Some(vectors);
        }
    }
    None
}

// Error-free sum of two binary64 values (in the absence of overflow).
pub fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let bb = sum - a;
    (sum, (a - (sum - bb)) + (b - bb))
}

const NATIVE_FMA: bool = cfg!(any(target_feature = "fma", target_arch = "aarch64"));

// Given prod = RN(a*x), recover the exact product remainder without a
// per-entry call to the FMA runtime on portable builds.
#[inline]
pub fn two_prod_err(a: f64, x: f64, prod: f64) -> f64 {
    if NATIVE_FMA {
        return a.mul_add(x, -prod);
    }

    #[cold]
    fn fallback(a: f64, x: f64, prod: f64) -> f64 {
        a.mul_add(x, -prod)
    }

    // At exponents -459..=459 the finest product grid is
    // 2^(-459-52) * 2^(-459-52) = 2^-1022. Even the rounded-up high
    // parts are at most 2^460, so neither the split nor a product overflows.
    const MIN: u64 = (1023 - 459) << 52;
    const END: u64 = (1023 + 460) << 52;
    let safe = |v: f64| (MIN..END).contains(&v.abs().to_bits());
    if !(safe(a) & safe(x)) {
        // Only a true zero operand gives an exact zero remainder. The
        // rounded product excludes invalid products such as zero times infinity.
        if (a == 0.0 || x == 0.0) && prod == 0.0 {
            return 0.0;
        }
        return fallback(a, x, prod);
    }
    // Round directly to the nearest multiple of 2^27 significand units
    // (ties away from zero). As in Veltkamp's split, each part has at most
    // 26 significant bits, so all four products are exact.
    let split = |v: f64| {
        let hi = f64::from_bits((v.to_bits() + (1 << 26)) & (!0 << 27));
        (hi, v - hi)
    };
    let (ah, al) = split(a);
    let (xh, xl) = split(x);
    // In product grid units the rounding error E is at most 2^52.
    // ah*xh - prod is exact by Sterbenz. Adding al*xh leaves E - a*xl,
    // a multiple of 2^27 smaller than 2^80 in magnitude. Adding ah*xl
    // leaves E - al*xl, at most 2^53. Both and the final E fit exactly.
    (((ah * xh - prod) + al * xh) + ah * xl) + al * xl
}

#[test]
fn two_prod_err_distinguishes_exact_zero_underflow_and_invalid_products() {
    let remainder = |a: f64, x: f64| two_prod_err(a, x, a * x);
    assert!(remainder(0.0, f64::INFINITY).is_nan());
    assert_eq!(remainder(-0.0, 5.0).to_bits(), 0.0_f64.to_bits());
    assert_eq!(remainder(-1e-200, 1e-200).to_bits(), (-0.0_f64).to_bits());
    assert!(remainder(0.0, f64::NAN).is_nan());
}

#[inline]
pub fn subtract_product(sum: &mut f64, tail: &mut f64, a: f64, x: f64) -> f64 {
    let term = -a * x;
    let (next, low) = two_sum(*sum, term);
    // Multiplication by ±1 is exact even for subnormals. Keep the sum's
    // rounding error but skip the Dekker split for unit coefficients.
    *tail += if !NATIVE_FMA && a.abs() == 1. {
        low
    } else {
        low + two_prod_err(-a, x, term)
    };
    *sum = next;
    term
}

// Return b - A x, its componentwise denominator and the largest coefficient.
#[inline]
pub fn compensated_row(
    entries: impl Iterator<Item = (usize, f64)>,
    x: &[f64],
    rhs: f64,
) -> (f64, f64, f64) {
    let (r, scale, max, _) = residual_row::<false>(entries, x, rhs);
    (r, scale, max)
}

// The ordinary dot starts at zero while the compensated recurrence starts
// at rhs. Share the rounded product, never the running sums.
#[inline]
pub fn residual_row<const PLAIN: bool>(
    entries: impl Iterator<Item = (usize, f64)>,
    x: &[f64],
    rhs: f64,
) -> (f64, f64, f64, f64) {
    let mut sum = rhs;
    let mut tail = 0.;
    let mut scale = rhs.abs();
    let mut max = 0_f64;
    let mut dot = 0.;
    for (j, a) in entries {
        max = max.max(a.abs());
        let term = subtract_product(&mut sum, &mut tail, a, x[j]);
        if PLAIN {
            dot -= term;
        }
        scale += term.abs();
    }
    (sum + tail, scale, max, rhs - dot)
}

// A rank-loss screen independent of the size of any RHS. Allow a
// guard band around the n*eps numerical rank threshold for elimination
// growth. Large residuals always trigger verification independently.
pub fn rank_threshold(n: usize) -> f64 {
    64. * n as f64 * f64::EPSILON
}

// A Schur pivot can lose half its significant bits to cancellation
// even above the numerical rank threshold. Verify throughout that
// range and retain the dimension-dependent guard for large systems.
pub fn schur_warning_threshold(n: usize) -> f64 {
    (2. * rank_threshold(n)).max(f64::EPSILON.sqrt())
}

// Screen every shunt that reference restoration can recover.
pub fn weak_shunt_limit(peak: f64) -> f64 {
    f64::EPSILON.sqrt() * peak
}

pub fn strong_branch(v: f64, di: f64, dj: f64) -> bool {
    -v > f64::EPSILON.sqrt() * di.max(dj)
}

// Screen A * 1 in original units, using the same strong paths as
// restore_reference. An unrelated shunt or MNA constraint cannot ground
// this component. The live verification checks reciprocity exactly.
pub fn weak_reference_warning<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    visit_weak_islands(row, diagonal, queue, |_| true)
}

// The two numeric work arrays are also available on the allocation-free
// sparse refinement path. Keep unvisited positive diagonals in the first
// and the current island's row indices in the second.
pub fn visit_weak_islands<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
    visit: impl FnMut(&[f64]) -> bool,
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    for (i, d) in diagonal.iter_mut().enumerate() {
        *d = row(i).find(|&(j, _)| i == j).map_or(0., |(_, v)| v);
    }
    visit_components(row, diagonal, queue, visit)
}

pub fn visit_components<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
    mut visit: impl FnMut(&[f64]) -> bool,
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    for root in 0..diagonal.len() {
        if diagonal[root] <= 0. {
            continue;
        }
        queue[0] = root as f64;
        diagonal[root] = -diagonal[root];
        let mut len = 1;
        let mut peak = 0_f64;
        let mut shunt = 0_f64;
        let mut next = 0;
        while next < len {
            let i = queue[next] as usize;
            next += 1;
            let d = -diagonal[i];
            let mut branches = 0.;
            for (j, v) in row(i) {
                if i == j {
                    continue;
                }
                if v > 0. {
                    shunt = f64::INFINITY;
                }
                branches -= v;
                if diagonal[j] > 0. && strong_branch(v, d, diagonal[j]) {
                    diagonal[j] = -diagonal[j];
                    queue[len] = j as f64;
                    len += 1;
                }
            }
            peak = peak.max(d);
            shunt = shunt.max((d - branches).abs());
        }
        if len > 1 && shunt <= weak_shunt_limit(peak) && visit(&queue[..len]) {
            return true;
        }
    }
    false
}

/// Compressed sparse column storage; row indices in each column are sorted.
#[derive(Clone, Debug)]
pub struct Csc {
    pub offsets: Vec<usize>,
    pub row_indices: Vec<usize>,
    pub values: Vec<f64>,
}
impl<M: RowMatrix> From<&M> for Csc {
    fn from(a: &M) -> Self {
        let mut offsets = vec![0; a.dim() + 1];
        // Store each column's cursor one slot to the right. Advancing
        // it during scatter leaves exactly the final exclusive end.
        let next = &mut offsets[1..];
        for row in (0..a.dim()).map(|i| a.row(i)) {
            for &(j, _) in row {
                next[j] += 1;
            }
        }
        let mut nnz = 0;
        for count in &mut *next {
            nnz += std::mem::replace(count, nnz);
        }
        let mut row_indices = vec![0; nnz];
        let mut values = vec![0.; nnz];
        for (i, row) in (0..a.dim()).map(|i| a.row(i)).enumerate() {
            for &(j, v) in row {
                let k = next[j];
                next[j] += 1;
                row_indices[k] = i;
                values[k] = v
            }
        }
        Self {
            offsets,
            row_indices,
            values,
        }
    }
}

#[cfg(test)]
mod tests;
#[cfg(test)]
pub(crate) use tests::{parallel_chunks, Matrix};

// Budget lanes from the actual work in this pass. Require two full
// grains before waking even one helper, regardless of the configured cap.
pub fn workers_for(budget: usize, work: usize, grain: usize) -> usize {
    budget.min(work / grain).max(1)
}

pub use crate::policy::{BACKWARD_LIMIT, RELATIVE_LIMIT};
// Below this scale even an epsilon-sized perturbation can be subnormal.
// Ignore only the componentwise ratio, never the row-scaled residual.
pub const ETA_FLOOR: f64 = f64::MIN_POSITIVE / f64::EPSILON;

// A row divisor can round a nonzero residual or RHS to zero. Preserve a
// nonzero signal for refinement. The final check lifts tiny systems below.
#[inline(always)]
pub fn scaled_magnitude(value: f64, scaled: f64) -> f64 {
    if scaled == 0. && value != 0. {
        f64::from_bits(1)
    } else {
        scaled
    }
}

// 2^ilogb(max) shifts only the exponent and is representable even when
// its reciprocal would overflow. Empty rows are checked without scaling.
pub fn row_divisor(max: f64) -> f64 {
    if max == 0. {
        return 1.;
    }
    let bits = max.to_bits();
    f64::from_bits(if max.is_subnormal() {
        1 << bits.ilog2()
    } else {
        bits & (0x7ff << 52)
    })
}
