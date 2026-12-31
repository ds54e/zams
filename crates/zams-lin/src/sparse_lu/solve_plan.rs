//! Triangular solve kernels in pivot order.
use super::panel::{Column, SolveRow};
pub const BATCH_ROWS: usize = 512;
// A single batch needs neither parallel scheduling nor segmented sums.
// Keep smaller startup factors on the serial path without building events.
pub const SPARSE_MIN: usize = BATCH_ROWS;
// Solve the remaining pivots after all earlier forward updates. The
// backward sweep can also write into the permuted subtree prefix.
pub fn solve_tail<'a, I: SolveRow + 'a>(
    x: &mut [f64],
    first: usize,
    cut: usize,
    column: &impl Fn(usize) -> Column<'a, I>,
    slot: impl Fn(usize) -> usize,
) {
    let end = first + x.len();
    for k in cut..end {
        let v = x[k - first];
        if v != 0. {
            for (i, l) in column(k).lower() {
                x[i - first] -= l * v;
            }
        }
    }
    for k in (cut..end).rev() {
        let c = column(k);
        let v = x[k - first] / c.values[c.diagonal];
        x[k - first] = v;
        if v != 0. {
            for (i, u) in c.upper() {
                x[slot(i)] -= u * v;
            }
        }
    }
}
