//! Four successive pivots. Each destination sees all four rounded products
//! in order. Only independent destinations may run in parallel.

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
    // A single contiguous range lets LLVM vectorize across rows while
    // retaining all four separately rounded subtractions within a row.
    for i in 0..n {
        dst[i] -= a[i] * u;
        dst[i] -= b[i] * v;
        dst[i] -= c[i] * w;
        dst[i] -= d[i] * z;
    }
}

/// Rows of a gathered supernode, with four independent target columns per
/// row. A source load feeds every lane. The leading triangle must finish
/// before its U rows can be broadcast over the rest of the rectangle.
pub(in crate::sparse_lu) fn eliminate_four<'a>(
    rows: &mut [[f64; 4]],
    width: usize,
    lower: impl Fn(usize) -> &'a [f64],
) {
    let mut k = 0;
    while k + 4 <= width {
        let [a, b, c, d] = std::array::from_fn(|i| lower(k + i));
        let ([u, v, w, z], dst) = rows[k..].split_first_chunk_mut::<4>().unwrap();
        for j in 0..4 {
            v[j] -= a[0] * u[j];
            w[j] -= a[1] * u[j];
            w[j] -= b[0] * v[j];
            z[j] -= a[2] * u[j];
            z[j] -= b[1] * v[j];
            z[j] -= c[0] * w[j];
        }
        let n = dst.len();
        let (a, b, c, d) = (&a[3..3 + n], &b[2..2 + n], &c[1..1 + n], &d[..n]);
        for i in 0..n {
            for j in 0..4 {
                let mut x = dst[i][j];
                x -= a[i] * u[j];
                x -= b[i] * v[j];
                x -= c[i] * w[j];
                x -= d[i] * z[j];
                dst[i][j] = x;
            }
        }
        k += 4;
    }
    // Never pad the last tile. Even a zero product can change a zero sign.
    for i in k..width {
        let (u, dst) = rows[i..].split_first_mut().unwrap();
        for (row, &m) in dst.iter_mut().zip(lower(i)) {
            for j in 0..4 {
                row[j] -= m * u[j];
            }
        }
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

#[cfg(test)]
mod tests {
    use super::update;

    #[test]
    fn four_targets_match_each_scalar_product_and_source_tail() {
        for width in [1, 2, 3, 4, 5, 7, 8, 16, 32, 33, 64] {
            for tail in 0..=7 {
                let n = width + tail;
                let lower: Vec<Vec<_>> = (0..width)
                    .map(|k| {
                        (k + 1..n)
                            .map(|i| {
                                if (i + k) % 7 == 0 {
                                    -0.
                                } else {
                                    ((37 * i + k) % 41) as f64 / 163. - 0.1
                                }
                            })
                            .collect()
                    })
                    .collect();
                let mut got: Vec<[f64; 4]> = (0..n)
                    .map(|i| {
                        [
                            i as f64 / 37.,
                            -0.,
                            (i as f64 - 17.) / 13.,
                            f64::from_bits(i as u64),
                        ]
                    })
                    .collect();
                let mut want = got.clone();
                for j in 0..4 {
                    for (k, col) in lower.iter().enumerate() {
                        let u = want[k][j];
                        for (row, &m) in want[k + 1..].iter_mut().zip(col) {
                            row[j] -= m * u;
                        }
                    }
                }
                super::eliminate_four(&mut got, width, |k| &lower[k]);
                for (i, (a, b)) in got.iter().zip(want).enumerate() {
                    assert_eq!(
                        a.map(f64::to_bits),
                        b.map(f64::to_bits),
                        "width {width}, row {i}"
                    );
                }
            }
        }
    }

    #[test]
    fn four_targets_keep_ieee_bits_and_round_before_subtracting() {
        let delta = 2_f64.powi(-27);
        let nan = f64::from_bits(0x7ff8_0000_0000_0456);
        for lane in 0..4 {
            let mut rows = [[0.; 4]; 9];
            rows[lane] = [1. - delta, 0., 0., 0.];
            rows[4..].fill([1., -0., nan, f64::NEG_INFINITY]);
            let mut cols = [[0.; 8]; 4];
            cols[lane][3 - lane..].fill(1. + delta);
            super::eliminate_four(&mut rows, 4, |k| &cols[k]);
            for row in &rows[4..] {
                assert_eq!(
                    row.map(f64::to_bits),
                    [0., -0., nan, f64::NEG_INFINITY].map(f64::to_bits)
                );
            }
        }
    }

    #[test]
    fn tile_update_matches_scalar_order_across_lengths_and_ieee_edges() {
        let edges = [
            0.0,
            -0.0,
            1.0,
            -1.0,
            1e-308,
            -1e-308,
            f64::from_bits(1),
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            0.3333333333333333,
            -1.7,
        ];
        let scalars = [
            [0.125, -0.375, 1.25, -2.5],
            [-0.0, 0.0, -1.0, 1.0],
            [1e-160, -1e-160, 1e160, -1e160],
        ];
        for n in 0..=37usize {
            let a: Vec<f64> = (0..n + 3).map(|i| edges[i % edges.len()]).collect();
            let b: Vec<f64> = (0..n + 2)
                .map(|i| edges[(i * 3 + 1) % edges.len()])
                .collect();
            let c: Vec<f64> = (0..n + 1)
                .map(|i| edges[(i * 5 + 2) % edges.len()])
                .collect();
            let d: Vec<f64> = (0..n).map(|i| edges[(i * 7 + 3) % edges.len()]).collect();
            for &u in &scalars {
                let mut got: Vec<f64> = (0..n).map(|i| edges[(i * 11 + 4) % edges.len()]).collect();
                let mut want = got.clone();
                for i in 0..n {
                    want[i] -= a[i] * u[0];
                    want[i] -= b[i] * u[1];
                    want[i] -= c[i] * u[2];
                    want[i] -= d[i] * u[3];
                }
                update(&mut got, [&a, &b, &c, &d], u);
                for (i, (&x, &y)) in got.iter().zip(&want).enumerate() {
                    if x.is_nan() || y.is_nan() {
                        assert!(x.is_nan() && y.is_nan());
                    } else {
                        assert_eq!(
                            x.to_bits(),
                            y.to_bits(),
                            "n={n} i={i}: got {x:?} want {y:?}"
                        );
                    }
                }
            }
        }
    }
}
