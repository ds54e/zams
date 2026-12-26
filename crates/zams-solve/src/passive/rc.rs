//! Packed nodal G + alpha C stamps for extracted RC networks.
#![forbid(unsafe_code)]

use crate::linear::{self, Matrix};
use crate::sparse_lu::CscPattern;
use crate::ticer::{Branch, Edge, MAX_RECORDS};
use crate::{error, Result};

/// A reusable nodal matrix with the original TICER node numbering.
///
/// For each voltage clamp (including ground), supply its voltage on the
/// corresponding RHS row. Other RHS entries are injected currents. When
/// stamping a reduced network, also clamp unused node IDs to zero.
pub struct RcStamp {
    matrix: Matrix,
    coefficients: Vec<Branch>,
}

impl RcStamp {
    /// Packed union pattern and its aligned conductance/capacitance pairs.
    pub(crate) fn into_parts(self) -> (Matrix, Vec<Branch>) {
        (self.matrix, self.coefficients)
    }

    /// Compile a union pattern for conductance and capacitance. Parallel
    /// branches and diagonal contributions are summed in input order.
    pub fn new(nodes: usize, edges: &[Edge], clamps: &[u32]) -> Result<Self> {
        if nodes.saturating_add(edges.len()) > MAX_RECORDS {
            return Err(error("RC stamp exceeds TICER record limit"));
        }
        let mut fixed = vec![false; nodes];
        for &id in clamps {
            *fixed
                .get_mut(id as usize)
                .ok_or_else(|| error("invalid RC clamp"))? = true;
        }
        let mut offsets = vec![0; nodes + 1];
        let mut diagonal = vec![Branch { g: -0., c: -0. }; nodes];
        for &(i, j, b) in edges {
            b.validate(i, j, nodes)?;
            if i == j || b == Branch::default() {
                continue;
            }
            for k in [i as usize, j as usize] {
                if !fixed[k] {
                    offsets[k + 1] += 1;
                    diagonal[k].g += b.g;
                    diagonal[k].c += b.c;
                }
            }
        }
        for i in 0..nodes {
            offsets[i + 1] += offsets[i];
        }
        // Scatter compact references, then order by neighbor and card index.
        // No per-row vectors, including at shared supply and return nodes.
        let mut entries = vec![(0u32, 0u32); offsets[nodes]];
        for (index, &(i, j, b)) in edges.iter().enumerate() {
            if i != j && b != Branch::default() {
                for (row, col) in [(i as usize, j), (j as usize, i)] {
                    if !fixed[row] {
                        entries[offsets[row]] = (col, index as u32);
                        offsets[row] += 1;
                    }
                }
            }
        }
        let mut columns = Vec::with_capacity(nodes + entries.len());
        let mut coefficients = Vec::with_capacity(columns.capacity());
        let mut start = 0;
        for i in 0..nodes {
            let end = offsets[i];
            offsets[i] = columns.len();
            let row = &mut entries[start..end];
            start = end;
            if fixed[i] {
                columns.push(i);
                coefficients.push(Branch { g: 1., c: 0. });
                continue;
            }
            let d = diagonal[i];
            if !d.g.is_finite() || !d.c.is_finite() {
                return Err(error("RC diagonal overflow"));
            }
            row.sort_unstable();
            let mut pending = true;
            for group in row.chunk_by(|a, b| a.0 == b.0) {
                let j = group[0].0 as usize;
                if pending && i < j {
                    columns.push(i);
                    coefficients.push(d);
                    pending = false;
                }
                let mut b = edges[group[0].1 as usize].2;
                for &(_, index) in &group[1..] {
                    let other = edges[index as usize].2;
                    b.g += other.g;
                    b.c += other.c;
                }
                columns.push(j);
                coefficients.push(Branch { g: -b.g, c: -b.c });
            }
            if pending {
                columns.push(i);
                coefficients.push(d);
            }
        }
        offsets[nodes] = columns.len();
        let pattern = CscPattern {
            n: nodes,
            col_ptr: offsets,
            row_idx: columns,
        };
        let matrix = Matrix::from_transposed_csc(pattern, vec![0.; coefficients.len()], true);
        Ok(Self {
            matrix,
            coefficients,
        })
    }

    /// Stamp DC (alpha = 0) or an implicit integration stage (e.g. alpha =
    /// 1/dt for backward Euler). The caller supplies history on the RHS.
    /// The returned matrix borrows the same packed storage on every call.
    pub fn stamp(&mut self, alpha: f64, threads: usize) -> Result<&Matrix> {
        if !alpha.is_finite() || alpha < 0. || !(1..=20).contains(&threads) {
            return Err(error("invalid RC stamp scale or thread count"));
        }
        let coefficients = &self.coefficients;
        // Fit the dispatcher's inline job array even for dense extractions.
        let block = linear::CHUNK_CSC.max(coefficients.len().div_ceil(128));
        linear::parallel_jobs(
            self.matrix
                .entries_mut()
                .chunks_mut(block)
                .zip(coefficients.chunks(block)),
            threads,
            |(entries, terms)| {
                for ((_, v), b) in entries.iter_mut().zip(terms) {
                    *v = if alpha == 0. || b.c == 0. {
                        b.g
                    } else {
                        b.g + alpha * b.c
                    };
                    if !v.is_finite() {
                        return Err(error("RC stage overflow"));
                    }
                }
                Ok(())
            },
        )?;
        Ok(&self.matrix)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rc_stamps_reuse_slots_keep_zero_signs_and_card_order() {
        let half = f64::EPSILON * 0.5;
        let branches = [
            (2, 1, Branch { g: 1., c: -0. }),
            (1, 2, Branch { g: half, c: -0. }),
            (2, 1, Branch { g: half, c: -0. }),
            (1, 0, Branch { g: -0., c: 0.25 }),
            (2, 2, Branch { g: 10., c: 2. }),
        ];
        let mut rc = RcStamp::new(3, &branches, &[0]).unwrap();
        let dc = rc.stamp(0., 1).unwrap();
        let address = dc.row(1).as_ptr();
        assert_eq!(dc.row(0), &[(0, 1.)]);
        assert_eq!(dc.row(1), &[(0, 0.), (1, 1.), (2, -1.)]);
        assert_eq!(dc.get(1, 0).to_bits(), 0f64.to_bits());
        assert_eq!(dc.row(2), &[(1, -1.), (2, 1.)]);
        for threads in [20, 1] {
            let stage = rc.stamp(8., threads).unwrap();
            assert_eq!(stage.row(1).as_ptr(), address);
            assert_eq!(stage.row(1), &[(0, -2.), (1, 3.), (2, -1.)]);
            assert_eq!(stage.row(0), &[(0, 1.)]);
            assert_eq!(rc.stamp(-0., threads).unwrap().get(1, 1), 1.);
        }
        let cap = [(0, 1, Branch { g: -0., c: 1. })];
        let mut rc = RcStamp::new(2, &cap, &[]).unwrap();
        assert_eq!(
            rc.stamp(0., 1).unwrap().get(0, 0).to_bits(),
            (-0f64).to_bits()
        );
    }

    #[test]
    fn rc_stamp_checks_invalid_and_overflowing_values() {
        let b = Branch { g: 1., c: f64::MAX };
        assert!(RcStamp::new(2, &[(0, 2, b)], &[]).is_err());
        assert!(RcStamp::new(2, &[], &[2]).is_err());
        assert!(RcStamp::new(2, &[(0, 1, b), (1, 0, b)], &[]).is_err());
        let mut rc = RcStamp::new(2, &[(0, 1, b)], &[]).unwrap();
        for (scale, n) in [(2., 1), (-1., 1), (f64::NAN, 1), (0., 0), (0., 21)] {
            assert!(rc.stamp(scale, n).is_err());
        }
        assert_eq!(rc.stamp(0., 1).unwrap().get(0, 1), -1.);
    }
}
