#![forbid(unsafe_code)]
//! Unweighted structure and slot maps for square sparse matrices.
//!
//! Use [`CscPattern::from_csr`] to validate untrusted input. Operations on raw
//! CSC data assume valid offsets and in-range rows and may panic otherwise.

use std::collections::VecDeque;
use std::fmt;
use std::mem;
use std::ops::Range;

mod slot_map;
pub use slot_map::{SlotMap, StampKey};

const NONE: usize = usize::MAX;
type Result<T> = std::result::Result<T, &'static str>;

/// Square compressed sparse column structure with strictly increasing rows per column.
#[derive(Clone, Debug)]
pub struct CscPattern {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
}

/// CSC structure and the destination of every input slot in row traversal order.
#[derive(Clone, Debug)]
pub struct PatternMap {
    pub pattern: CscPattern,
    pub csr_to_csc: Vec<usize>,
}

/// Borrowed square CSC structure with the same invariants as [`CscPattern`].
#[derive(Clone, Copy)]
pub struct CscView<'a> {
    pub n: usize,
    pub col_ptr: &'a [usize],
    pub row_idx: &'a [usize],
}

impl CscView<'_> {
    /// Slot range of column `j`, where `j < n`.
    #[inline]
    pub fn column(&self, j: usize) -> Range<usize> {
        self.col_ptr[j]..self.col_ptr[j + 1]
    }
}

/// Validate the n + 1 nondecreasing offsets spanning exactly `0..slots`.
pub fn check_offsets(n: usize, ptr: &[usize], slots: usize) -> Result<()> {
    if n.checked_add(1) != Some(ptr.len())
        || ptr.first() != Some(&0)
        || ptr.last() != Some(&slots)
        || ptr.windows(2).any(|p| p[0] > p[1])
    {
        return Err("invalid sparse matrix offsets");
    }
    Ok(())
}

impl CscPattern {
    pub fn as_view(&self) -> CscView<'_> {
        CscView {
            n: self.n,
            col_ptr: &self.col_ptr,
            row_idx: &self.row_idx,
        }
    }

    /// Strongly connected components under a simultaneous row/column permutation.
    pub fn diagonal_blocks(&self) -> Vec<Vec<usize>> {
        btf(&self.as_view(), &(0..self.n).collect::<Vec<_>>())
    }

    /// CSR columns may be unsorted. Each coordinate must have one declared slot.
    pub fn from_csr(n: usize, row_ptr: &[usize], col_idx: &[usize]) -> Result<PatternMap> {
        check_offsets(n, row_ptr, col_idx.len())?;
        Self::from_rows(n, col_idx.len(), |i| {
            col_idx[row_ptr[i]..row_ptr[i + 1]].iter().copied()
        })
    }

    /// Walk each row twice without materializing CSR buffers. The callback
    /// must return the same sequence on both passes, totaling exactly `nnz`
    /// slots per pass. Inconsistent iterators may cause a panic.
    pub fn from_rows<I: Iterator<Item = usize>>(
        n: usize,
        nnz: usize,
        columns: impl Fn(usize) -> I,
    ) -> Result<PatternMap> {
        let mut col_ptr = vec![0; n + 1];
        let mut seen = vec![NONE; n];
        for i in 0..n {
            for j in columns(i) {
                if j >= n || seen[j] == i {
                    return Err("out-of-range or duplicate CSR column");
                }
                seen[j] = i;
                col_ptr[j + 1] += 1;
            }
        }
        for j in 0..n {
            col_ptr[j + 1] += col_ptr[j];
        }
        if col_ptr[n] != nnz {
            return Err("CSR slot count does not match nnz");
        }
        let mut next = seen;
        next.copy_from_slice(&col_ptr[..n]);
        let mut row_idx = vec![0; nnz];
        let mut csr_to_csc = Vec::with_capacity(nnz);
        for i in 0..n {
            for j in columns(i) {
                let dst = &mut next[j];
                row_idx[*dst] = i;
                csr_to_csc.push(*dst);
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
}

/// Scatter into the slots returned by `CscPattern::from_csr`.
/// All slices must have equal length and the map must be a bijection of their indices.
pub fn scatter_csr_values<T: Copy>(csr_values: &[T], csr_to_csc: &[usize], csc_values: &mut [T]) {
    assert_eq!(csr_values.len(), csr_to_csc.len());
    assert_eq!(csr_values.len(), csc_values.len());
    for (&value, &dst) in csr_values.iter().zip(csr_to_csc) {
        csc_values[dst] = value;
    }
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

impl fmt::Display for StructuralSingularity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "structurally singular matrix at column {}: columns {:?} share only rows {:?}",
            self.unmatched, self.columns, self.rows
        )
    }
}

/// Match each column to a distinct row or return a Hall witness.
/// Rows in each column must be sorted, unique and in range.
///
/// Start with natural diagonal matches, then greedily match free endpoints.
/// Augment along shortest paths so a missing diagonal doesn't displace
/// an entire chain of good matches. Sorted CSC rows break ties.
pub fn match_columns(a: &CscView<'_>) -> std::result::Result<Vec<usize>, StructuralSingularity> {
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
    let mut parent = vec![NONE; a.n];
    let mut queue = VecDeque::new();
    'roots: for root in 0..a.n {
        if matched[root] != NONE {
            continue;
        }
        queue.clear();
        queue.push_back(root);
        while let Some(j) = queue.pop_front() {
            for &i in &a.row_idx[a.column(j)] {
                if seen[i] == root {
                    continue;
                }
                seen[i] = root;
                parent[i] = j;
                if owner[i] != NONE {
                    queue.push_back(owner[i]);
                    continue;
                }
                let mut row = i;
                while row != NONE {
                    let col = parent[row];
                    owner[row] = col;
                    row = mem::replace(&mut matched[col], row);
                }
                continue 'roots;
            }
        }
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
    }
    Ok(matched)
}

/// Return each index's position in a permutation of `0..order.len()`.
pub fn inverse(order: &[usize]) -> Vec<usize> {
    let mut inv = vec![0; order.len()];
    for (k, &j) in order.iter().enumerate() {
        inv[j] = k;
    }
    inv
}

/// Collect strongly connected column blocks in sink-first order.
/// `matched` must be a permutation mapping each column to a row in `0..a.n`.
pub fn btf(a: &CscView<'_>, matched: &[usize]) -> Vec<Vec<usize>> {
    let mut blocks = Vec::new();
    visit_blocks(a, matched, |block| blocks.push(mem::take(block)));
    blocks
}

/// Tarjan's stack emits sinks first. A column-to-matched-row edge therefore
/// points into the same block or an earlier block (upper triangular form).
/// As in [`btf`], `matched` must be a column-to-row permutation. The callback
/// may take the block or leave its storage for reuse by the next component.
pub fn visit_blocks(a: &CscView<'_>, matched: &[usize], mut emit: impl FnMut(&mut Vec<usize>)) {
    let owner = inverse(matched);
    let mut number = vec![NONE; a.n];
    let mut low = vec![0; a.n];
    let mut pending = Vec::new();
    let mut on_stack = vec![false; a.n];
    let mut dfs = Vec::new();
    let mut block = Vec::new();
    let mut time = 0;
    for root in 0..a.n {
        if number[root] != NONE {
            continue;
        }
        dfs.push((root, a.column(root)));
        while let Some((v, edges)) = dfs.last_mut() {
            let v = *v;
            if number[v] == NONE {
                number[v] = time;
                low[v] = time;
                time += 1;
                pending.push(v);
                on_stack[v] = true;
            }
            if let Some(s) = edges.next() {
                let w = owner[a.row_idx[s]];
                if number[w] == NONE {
                    dfs.push((w, a.column(w)));
                } else if on_stack[w] {
                    low[v] = low[v].min(number[w]);
                }
            } else {
                if low[v] == number[v] {
                    block.clear();
                    loop {
                        let w = pending.pop().unwrap();
                        on_stack[w] = false;
                        block.push(w);
                        if w == v {
                            break;
                        }
                    }
                    emit(&mut block);
                }
                dfs.pop();
                if let Some((parent, _)) = dfs.last() {
                    low[*parent] = low[*parent].min(low[v]);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unsorted_rows_preserve_source_slots_and_value_bits() {
        let ptr = [0, 2, 2, 5];
        let cols = [2, 0, 2, 1, 0];
        let csr = CscPattern::from_csr(3, &ptr, &cols).unwrap();
        let rows =
            CscPattern::from_rows(3, cols.len(), |i| cols[ptr[i]..ptr[i + 1]].iter().copied())
                .unwrap();
        for PatternMap {
            pattern,
            csr_to_csc,
        } in [csr, rows]
        {
            assert_eq!(pattern.n, 3);
            assert_eq!(pattern.col_ptr, [0, 2, 3, 5]);
            assert_eq!(pattern.row_idx, [0, 2, 2, 0, 2]);
            assert_eq!(pattern.as_view().column(2), 3..5);
            assert_eq!(csr_to_csc, [3, 0, 4, 2, 1]);

            let nan = f64::from_bits(0x7ff8_0000_0000_1234);
            let mut out = [0.0; 5];
            scatter_csr_values(&[-0.0, nan, 7.0, 0.0, -4.0], &csr_to_csc, &mut out);
            assert_eq!(
                out.map(f64::to_bits),
                [nan, -4.0, 0.0, -0.0, 7.0].map(f64::to_bits)
            );
        }
    }

    #[test]
    fn invalid_offsets_and_columns_are_rejected() {
        for ptr in [&[0, 2][..], &[1, 1, 2], &[0, 3, 2], &[0, 1, 1]] {
            assert_eq!(
                CscPattern::from_csr(2, ptr, &[0, 1]).unwrap_err(),
                "invalid sparse matrix offsets"
            );
        }
        assert!(check_offsets(usize::MAX, &[], 0).is_err());
        for cols in [[1, 1], [1, 2]] {
            assert_eq!(
                CscPattern::from_csr(2, &[0, 2, 2], &cols).unwrap_err(),
                "out-of-range or duplicate CSR column"
            );
        }
    }

    #[test]
    fn row_slot_count_must_match_nnz() {
        for nnz in [0, 2] {
            assert!(CscPattern::from_rows(1, nnz, |_| std::iter::once(0)).is_err());
        }
    }

    #[test]
    fn empty_pattern_has_no_slots_or_blocks() {
        let map = CscPattern::from_csr(0, &[0], &[]).unwrap();
        assert_eq!(map.pattern.col_ptr, [0]);
        assert!(map.csr_to_csc.is_empty());
        assert!(match_columns(&map.pattern.as_view()).unwrap().is_empty());
        assert!(map.pattern.diagonal_blocks().is_empty());
    }

    #[test]
    fn shortest_augmenting_path_breaks_ties_by_row() {
        // Column 2 can displace either diagonal to reach row 2.
        let map = CscPattern::from_csr(3, &[0, 2, 4, 6], &[0, 2, 1, 2, 0, 1]).unwrap();
        assert_eq!(match_columns(&map.pattern.as_view()).unwrap(), [2, 1, 0]);
    }

    #[test]
    fn singularity_reports_the_sorted_hall_witness() {
        let map = CscPattern::from_csr(4, &[0, 2, 2, 4, 5], &[0, 2, 2, 3, 1]).unwrap();
        let witness = match_columns(&map.pattern.as_view()).unwrap_err();
        assert_eq!(
            witness,
            StructuralSingularity {
                unmatched: 3,
                columns: vec![0, 2, 3],
                rows: vec![0, 2],
            }
        );
        assert_eq!(
            witness.to_string(),
            "structurally singular matrix at column 3: columns [0, 2, 3] share only rows [0, 2]"
        );
    }

    #[test]
    fn diagonal_blocks_emit_sinks_before_their_predecessors() {
        let map = CscPattern::from_csr(4, &[0, 1, 2, 4, 6], &[1, 0, 1, 2, 2, 3]).unwrap();
        assert_eq!(
            map.pattern.diagonal_blocks(),
            [vec![3], vec![2], vec![1, 0]]
        );
    }

    #[test]
    fn traversal_follows_matched_rows_and_reuses_scratch() {
        let map = CscPattern::from_csr(3, &[0, 2, 3, 5], &[1, 2, 0, 0, 1]).unwrap();
        let a = map.pattern.as_view();
        let matched = [1, 2, 0];
        assert_eq!(inverse(&matched), [2, 0, 1]);
        let mut blocks = Vec::new();
        visit_blocks(&a, &matched, |block| {
            blocks.push(block.clone());
            block.push(99);
        });
        assert_eq!(blocks, [vec![2], vec![1], vec![0]]);
        assert_eq!(btf(&a, &matched), blocks);
    }
}
