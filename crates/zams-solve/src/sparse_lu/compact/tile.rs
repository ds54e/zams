//! Four successive pivots. Each destination sees all four rounded products
//! in order. Only different destination rows can be evaluated in parallel.

use super::{Lower, Sweep};

/// Solve the unit triangular part before applying the rectangular part.
/// Substitution skips zero multipliers, including exact cancellation inside
/// the tile. In that case leave the RHS untouched for the ordinary sweep.
/// Elimination always performs every product, even with either sign of zero.
#[inline(always)]
pub(in crate::sparse_lu) fn lower<const SOLVE: bool>(
    x: &mut [f64; 4],
    a: &[f64],
    b: &[f64],
    c: &[f64],
) -> bool {
    let [u, mut v, mut w, mut z] = *x;
    v -= a[0] * u;
    if SOLVE && v == 0. {
        return false;
    }
    w -= a[1] * u;
    w -= b[0] * v;
    if SOLVE && w == 0. {
        return false;
    }
    z -= a[2] * u;
    z -= b[1] * v;
    z -= c[0] * w;
    if SOLVE && z == 0. {
        return false;
    }
    *x = [u, v, w, z];
    true
}

#[inline(always)]
pub(in crate::sparse_lu) fn update(
    dst: &mut [f64],
    [a, b, c, d]: [&[f64]; 4],
    [u, v, w, z]: [f64; 4],
) {
    let n = dst.len();
    let (a, b, c, d) = (&a[..n], &b[..n], &c[..n], &d[..n]);
    let (rows, tail) = dst.as_chunks_mut::<4>();
    let (a, at) = a.as_chunks::<4>();
    let (b, bt) = b.as_chunks::<4>();
    let (c, ct) = c.as_chunks::<4>();
    let (d, dt) = d.as_chunks::<4>();
    // Visit independent groups from the far end. This keeps the four
    // adjacent lanes together when LLVM vectorizes the inner loop.
    for (j, row) in rows.iter_mut().enumerate().rev() {
        for i in 0..4 {
            row[i] -= a[j][i] * u;
            row[i] -= b[j][i] * v;
            row[i] -= c[j][i] * w;
            row[i] -= d[j][i] * z;
        }
    }
    for (i, x) in tail.iter_mut().enumerate() {
        *x -= at[i] * u;
        *x -= bt[i] * v;
        *x -= ct[i] * w;
        *x -= dt[i] * z;
    }
}

/// The first three entries of L(k) are k+1..k+3. After the triangular
/// part all four columns share the same ordered row list, possibly with gaps.
#[inline]
pub(super) fn forward(
    k: usize,
    cols: &[Sweep],
    values: &[f64],
    rows: &[u16],
    work: &mut [f64],
) -> bool {
    let n = cols[0].lower as usize - 3;
    let [a, b, c, d] = std::array::from_fn(|i| {
        let start = cols[i].diag as usize + 1;
        &values[start..start + n + 3 - i]
    });
    let x = work[k..].first_chunk_mut::<4>().unwrap();
    if !lower::<true>(x, a, b, c) {
        return false;
    }
    let v = *x;
    let mult = [&a[3..], &b[2..], &c[1..], d];
    let start = cols[0].diag as usize + 4;
    if cols[0].forward == Lower::DenseTile {
        update(&mut work[k + 4..k + 4 + n], mult, v);
    } else {
        for (i, &row) in rows[start..start + n].iter().enumerate() {
            let dst = &mut work[row as usize];
            for j in 0..4 {
                *dst -= mult[j][i] * v[j];
            }
        }
    }
    true
}

/// U columns arrive in descending pivot order. Finalize each quotient
/// before it contributes to any later subtraction. As in the forward pass,
/// hand cancellations back to the single-column loop without committing.
#[inline]
pub(super) fn backward(k: usize, cols: &[Sweep], values: &[f64], work: &mut [f64]) -> bool {
    let n = cols[3].dense_upper as usize - 3;
    let [a, b, c, d] = std::array::from_fn(|i| {
        let end = cols[3 - i].diag as usize;
        &values[end - (n + 3 - i)..=end]
    });
    let u = work[k]; // Already divided by the caller.
    let v = (work[k - 1] - a[n + 2] * u) / b[n + 2];
    if v == 0. {
        return false;
    }
    let w = ((work[k - 2] - a[n + 1] * u) - b[n + 1] * v) / c[n + 1];
    if w == 0. {
        return false;
    }
    let z = (((work[k - 3] - a[n] * u) - b[n] * v) - c[n] * w) / d[n];
    if z == 0. {
        return false;
    }
    work[k - 3..k].copy_from_slice(&[z, w, v]);
    update(&mut work[k - 3 - n..k - 3], [a, b, c, d], [u, v, w, z]);
    true
}
