use super::CscPattern;
use crate::linear::two_sum;

impl CscPattern {
    /// Assemble finite COO stamps, rejecting bad coordinates and overflowing sums.
    /// Equal coordinates accumulate in input order, including structural zeros.
    pub fn try_from_triplets<const COMPENSATED: bool>(
        n: usize,
        entries: &[(usize, usize, f64)],
    ) -> crate::Result<(Self, Vec<f64>)> {
        if n >= isize::MAX as usize / size_of::<usize>()
            || entries
                .iter()
                .any(|&(i, j, v)| i >= n || j >= n || !v.is_finite())
        {
            return Err(crate::error("invalid sparse triplet"));
        }
        let assembled = Self::from_triplets::<COMPENSATED>(n, entries);
        if !crate::linear::all_finite(&assembled.1) {
            return Err(crate::error("nonfinite triplet sum"));
        }
        Ok(assembled)
    }

    /// Assemble validated (row, column, value) entries in O(n + entries).
    /// Stable scatters keep duplicate stamps in their input order.
    pub(crate) fn from_triplets<const COMPENSATED: bool>(
        n: usize,
        entries: &[(usize, usize, f64)],
    ) -> (Self, Vec<f64>) {
        // Direct column-major indexing avoids a scatter for dense inputs.
        // Check by division so n*n cannot overflow or exceed the input size.
        if n != 0 && entries.len() / n >= n {
            return Self::dense_triplets::<COMPENSATED>(n, entries);
        }

        let mut col_ptr = vec![0; n + 1];
        for &(_, j, _) in entries {
            col_ptr[j + 1] += 1;
        }
        let short = col_ptr.iter().all(|&count| count <= 32);
        for k in 0..n {
            col_ptr[k + 1] += col_ptr[k];
        }

        // Advancing each start leaves the bucket ends in slots 0..n.
        let nnz = col_ptr[n];
        let mut row_idx = vec![0; nnz];
        let mut values = vec![0.; nnz];
        if short || entries.windows(2).all(|pair| pair[0].0 <= pair[1].0) {
            // Most RC columns have just a handful of stamps. Insert stably
            // into the output itself. Bound shifts per stamp for long rails.
            let starts = col_ptr[..n].to_vec();
            for &(i, j, v) in entries {
                let mut dst = col_ptr[j];
                col_ptr[j] += 1;
                while dst > starts[j] && row_idx[dst - 1] > i {
                    row_idx[dst] = row_idx[dst - 1];
                    values[dst] = values[dst - 1];
                    dst -= 1;
                }
                row_idx[dst] = i;
                values[dst] = v;
            }
        } else {
            let mut row_ptr = vec![0; n + 1];
            for &(i, _, _) in entries {
                row_ptr[i + 1] += 1;
            }
            for k in 0..n {
                row_ptr[k + 1] += row_ptr[k];
            }
            let mut rows = vec![(0, 0.); nnz];
            for &(i, j, v) in entries {
                rows[row_ptr[i]] = (j, v);
                row_ptr[i] += 1;
            }
            let mut start = 0;
            for (i, &end) in row_ptr[..n].iter().enumerate() {
                for &(j, v) in &rows[start..end] {
                    let dst = col_ptr[j];
                    row_idx[dst] = i;
                    values[dst] = v;
                    col_ptr[j] += 1;
                }
                start = end;
            }
        }

        // Rows now increase within each column. Compact equal runs in place,
        // keeping the structural slot even when the sum cancels exactly.
        let mut read = 0;
        let mut write = 0;
        for ptr in &mut col_ptr[..n] {
            let end = *ptr;
            *ptr = write;
            while read < end {
                let i = row_idx[read];
                let mut sum = values[read];
                let mut tail = 0.;
                read += 1;
                while read < end && row_idx[read] == i {
                    if COMPENSATED {
                        let (next, low) = two_sum(sum, values[read]);
                        sum = next;
                        tail += low;
                    } else {
                        sum += values[read];
                    }
                    read += 1;
                }
                row_idx[write] = i;
                values[write] = if COMPENSATED { sum + tail } else { sum };
                write += 1;
            }
        }
        col_ptr[n] = write;
        row_idx.truncate(write);
        values.truncate(write);
        (
            Self {
                n,
                col_ptr,
                row_idx,
            },
            values,
        )
    }

    fn dense_triplets<const COMPENSATED: bool>(
        n: usize,
        entries: &[(usize, usize, f64)],
    ) -> (Self, Vec<f64>) {
        // Presence is independent of the value, including after cancellation.
        let mut present = vec![false; n * n];
        let mut values = vec![0.; n * n];
        let mut tails = if COMPENSATED {
            vec![0.; n * n]
        } else {
            Vec::new()
        };
        for &(i, j, v) in entries {
            let k = j * n + i;
            if !present[k] {
                present[k] = true;
                values[k] = v;
            } else if COMPENSATED {
                let (next, low) = two_sum(values[k], v);
                values[k] = next;
                tails[k] += low;
            } else {
                values[k] += v;
            }
        }
        let mut col_ptr = Vec::with_capacity(n + 1);
        let mut row_idx = Vec::with_capacity(n * n);
        col_ptr.push(0);
        for (j, column) in present.chunks_exact(n).enumerate() {
            for (i, &occupied) in column.iter().enumerate() {
                if occupied {
                    let k = j * n + i;
                    values[row_idx.len()] = if COMPENSATED {
                        values[k] + tails[k]
                    } else {
                        values[k]
                    };
                    row_idx.push(i);
                }
            }
            col_ptr.push(row_idx.len());
        }
        values.truncate(row_idx.len());
        (
            Self {
                n,
                col_ptr,
                row_idx,
            },
            values,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse_lu::HelixLu;

    type Triplet = (usize, usize, f64);

    fn check<const COMPENSATED: bool>(n: usize, entries: &[Triplet]) {
        let (pattern, values) = CscPattern::from_triplets::<COMPENSATED>(n, entries);

        // Stable comparison sort is the reference for both coordinate order
        // and the sequence of floating-point additions at each coordinate.
        let mut sorted = entries.to_vec();
        sorted.sort_by_key(|&(i, j, _)| (j, i));
        let mut col_ptr = vec![0];
        let mut row_idx = Vec::new();
        let mut bits = Vec::new();
        for group in sorted.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
            let (i, j, first) = group[0];
            col_ptr.resize(j + 1, row_idx.len());
            row_idx.push(i);
            let mut sum = first;
            let mut tail = 0.;
            for &(_, _, v) in &group[1..] {
                if COMPENSATED {
                    let (next, low) = two_sum(sum, v);
                    sum = next;
                    tail += low;
                } else {
                    sum += v;
                }
            }
            bits.push(if COMPENSATED { sum + tail } else { sum }.to_bits());
        }
        col_ptr.resize(n + 1, row_idx.len());
        assert_eq!(pattern.col_ptr, col_ptr);
        assert_eq!(pattern.row_idx, row_idx);
        assert_eq!(values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), bits);
    }

    #[test]
    fn sparse_triplets_match_stable_sort() {
        check::<false>(0, &[]);
        check::<true>(7, &[]);
        // Empty leading, interior and trailing columns, interleaved duplicates,
        // an order-sensitive sum and a cancelled structural slot.
        let entries = [
            (8, 2, 1e20),
            (0, 7, -4.),
            (1, 2, 7.),
            (8, 2, 1.),
            (8, 7, 5.),
            (0, 7, 4.),
            (8, 2, -1e20),
            (4, 2, -0.),
        ];
        check::<false>(9, &entries);
        check::<true>(9, &entries);
    }

    #[test]
    fn dense_triplets_match_stable_sort() {
        let n = 67;
        let mut entries = Vec::new();
        for v in [1e20, 1., -1e20, 0.25] {
            for k in 0..n * n {
                let slot = (k * 127) % (n * n);
                entries.push((slot / n, slot % n, v * (slot % 13 + 1) as f64));
            }
        }
        // Exercise both sides of the dense cutoff with the same permutation.
        check::<false>(n, &entries[..n * n - 1]);
        check::<false>(n, &entries[..n * n]);
        check::<false>(n, &entries);
        check::<true>(n, &entries);

        // Repeated coordinates can select the dense path even with gaps.
        entries.retain(|&(i, j, _)| j != 2 && (i + j) % 5 != 0);
        check::<false>(n, &entries);
        check::<true>(n, &entries);
    }

    #[test]
    fn triplet_solve_is_bitwise_equal_across_workers() -> crate::Result<()> {
        let n = 4096;
        let mut entries = Vec::new();
        for j in (0..n).rev() {
            entries.push((j, j, 1e20));
            if j > 0 {
                entries.push((0, j, -0.125));
            }
            entries.push((j, j, 3.));
            entries.push((j, j, -1e20));
        }
        check::<true>(n, &entries);
        let (a, values) = CscPattern::from_triplets::<true>(n, &entries);
        let solve = |workers| -> crate::Result<_> {
            let mut lu = HelixLu::analyze(&a, &values, workers)?;
            lu.factor(&values)?;
            let mut rhs: Vec<_> = (0..n).map(|i| (i + 1) as f64).collect();
            lu.solve(&mut rhs, &mut vec![0.; n]);
            Ok(rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(solve(1)?, solve(20)?);
        Ok(())
    }
}
