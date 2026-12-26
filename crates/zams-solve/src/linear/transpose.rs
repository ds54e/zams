//! Reusable forward and adjoint actions in the original matrix coordinates.
use super::{
    all_finite, parallel, Backend, Factorization, Factors, Lu, Matrix, Metrics, RowScale, DENSE_MAX,
};
use crate::{error, Result};

impl Matrix {
    /// Transpose sorted sparse rows into packed CSR, preserving explicit zeros.
    pub fn transpose(&self) -> Result<Self> {
        let n = self.dim();
        let mut offsets = vec![0; n + 1];
        for &(j, v) in self.rows().flatten() {
            if j >= n || !v.is_finite() {
                return Err(error("invalid transpose entry"));
            }
            offsets[j + 1] += 1;
        }
        // Start each cursor one slot to the right. After the stable scatter
        // the cursors themselves are the final row ends.
        let mut count = 0;
        for offset in &mut offsets[1..] {
            count += std::mem::replace(offset, count);
        }
        let mut entries = vec![(0, 0.); count];
        for (i, row) in self.rows().enumerate() {
            for &(j, v) in row {
                let dst = &mut offsets[j + 1];
                entries[*dst] = (i, v);
                *dst += 1;
            }
        }
        Ok(Self {
            rows: Vec::new(),
            flat: Some(super::FlatRows {
                rank_stamp: Default::default(),
                offsets: offsets.into(),
                entries,
            }),
        })
    }
}

/// An LU bound to the exact stamp used to factor it. Only the RHS may change.
pub struct LinearLu<'a> {
    matrix: &'a Matrix,
    lu: Factorization,
    rank_checked: bool,
    residual: Vec<f64>,
}

impl<'a> LinearLu<'a> {
    /// Explicit Schur plans use their own worker count.
    pub fn factor(matrix: &'a Matrix, backend: &Backend, workers: usize) -> Result<Self> {
        if workers == 0 {
            return Err(error("empty LU worker set"));
        }
        if matrix
            .rows()
            .flatten()
            .any(|&(j, v)| j >= matrix.dim() || !v.is_finite())
        {
            return Err(error("invalid LU matrix entry"));
        }
        Ok(Self {
            matrix,
            lu: Factorization::with_workers(matrix, backend, workers)?,
            rank_checked: false,
            residual: Vec::new(),
        })
    }

    pub fn metrics(&self) -> Metrics {
        self.lu.metrics
    }

    pub fn solve(&mut self, b: &[f64]) -> Result<Vec<f64>> {
        self.check(b)?;
        // A failed forward check can install sparse pivots even if the
        // retry also fails. Recheck their warning on the next adjoint.
        let sparse = self.lu.sparse_numeric().is_some();
        let result = self.lu.solve(self.matrix, b);
        if !sparse && self.lu.sparse_numeric().is_some() {
            self.rank_checked = false;
        }
        result.map(|(x, _)| x)
    }

    fn check(&self, b: &[f64]) -> Result<()> {
        if b.len() != self.matrix.dim() || !all_finite(b) {
            return Err(error("invalid LU right hand side"));
        }
        Ok(())
    }

    /// Solve Aᵀ x = b with the same pivots as the forward factorization.
    pub fn solve_transpose(&mut self, b: &[f64]) -> Result<Vec<f64>> {
        self.check(b)?;
        // A consistent RHS can have zero residual on a floating island.
        // Confirm suspect pivots and weak references in original units.
        let n = b.len();
        let residual = &mut self.residual;
        if !self.rank_checked {
            residual.resize(n, 0.);
            if self.lu.rank_warning(n)
                || super::weak_reference_warning(
                    |i| self.matrix.row(i).iter().copied(),
                    residual,
                    &mut vec![0.; n],
                )
            {
                super::check_live_rank(&super::live_matrix(self.matrix, |_, v| v))?;
            }
            // Only a forward fallback can change pivots for this stamp.
            self.rank_checked = true;
        }
        let mut x = self.lu.apply_transpose(self.matrix, b)?;
        // Correct cancellation on long supply columns in original units.
        // Finite magnitudes have the same ordering as their unsigned bits.
        let norm =
            |v: &[f64]| f64::from_bits(v.iter().map(|x| x.abs().to_bits()).max().unwrap_or(0));
        let target = 1e-12 * norm(b);
        // Long rail columns can lose more than the tolerance just summing Aᵀx.
        // Keep ordinary solutions unchanged. On failure, recheck and refine
        // with the forward solver's compensated products at the same tolerance.
        for (compensated, corrections) in [(false, 2), (true, 1)] {
            let mut tail = if compensated { vec![0.; n] } else { Vec::new() };
            for attempt in 0..=corrections {
                if compensated {
                    tail.fill(0.);
                    residual.copy_from_slice(b);
                    for (row, &v) in self.matrix.rows().zip(&x) {
                        for &(j, a) in row {
                            super::subtract_product(&mut residual[j], &mut tail[j], a, v);
                        }
                    }
                    for (r, low) in residual.iter_mut().zip(&tail) {
                        *r += low;
                    }
                } else {
                    residual.fill(0.);
                    for (row, &v) in self.matrix.rows().zip(&x) {
                        for &(j, a) in row {
                            residual[j] += a * v;
                        }
                    }
                    for (r, &v) in residual.iter_mut().zip(b) {
                        *r = v - *r;
                    }
                }
                if !all_finite(residual) || !all_finite(&x) {
                    return Err(error("nonfinite transpose solution"));
                }
                if norm(residual) <= target {
                    return Ok(x);
                }
                if attempt < corrections {
                    let correction = self.lu.apply_transpose(self.matrix, residual)?;
                    for (v, d) in x.iter_mut().zip(correction) {
                        *v += d;
                    }
                }
            }
        }
        Err(error("transpose solve failed residual check"))
    }
}

/// One-shot transpose solve. Use LinearLu for repeated right hand sides.
pub fn solve_transpose(a: &Matrix, b: &[f64], backend: &Backend) -> Result<Vec<f64>> {
    LinearLu::factor(a, backend, 1)?.solve_transpose(b)
}

impl Lu {
    fn transpose_in_place(&mut self, x: &mut [f64]) {
        match self {
            Self::Dense(f) => {
                f.solve_scaled(x, true, &mut [0.; DENSE_MAX][..f.n]);
                for (v, &divisor) in x.iter_mut().zip(&f.row_divisors) {
                    *v = RowScale::new(divisor).apply(*v);
                }
            }
            Self::Chain(c) => c.solve(x, true),
            Self::Sparse(f) => f.backend.solve_transpose(x, &mut f.work),
            Self::Star(f) => {
                let mut rhs = x[f.rail];
                for (i, &(diag, _, upper)) in f.leaves.iter().enumerate() {
                    if i != f.rail {
                        x[i] /= diag;
                        rhs -= upper * x[i];
                    }
                }
                x[f.rail] = rhs / f.pivot;
                for (i, &(_, lower, _)) in f.leaves.iter().enumerate() {
                    if i != f.rail {
                        x[i] -= lower * x[f.rail];
                    }
                }
            }
        }
    }
}

impl Factorization {
    fn apply_transpose(&mut self, a: &Matrix, b: &[f64]) -> Result<Vec<f64>> {
        let mut x = b.to_vec();
        match &mut self.factors {
            Factors::Direct(lu) => lu.transpose_in_place(&mut x),
            Factors::Star(f) => {
                let mut rhs = b[f.rail];
                for (i, &(_, response)) in f.local.iter().enumerate() {
                    rhs -= response * b[i];
                }
                x[f.rail] = rhs / f.pivot;
                for &(i, c) in &f.coupling {
                    x[i] -= c * x[f.rail];
                }
                // Port equations follow leaves in the forward triangle.
                for port in &f.aggregates {
                    let i = port.index;
                    let v = x[i] / f.local[i].0;
                    for &(j, c) in a.row(i) {
                        if j != i && j != f.rail {
                            x[j] -= c * v;
                        }
                    }
                }
                for (i, &(d, _)) in f.local.iter().enumerate() {
                    if i != f.rail {
                        x[i] /= d;
                    }
                }
            }
            Factors::Bordered(f) => {
                // A = [D B; C E], W = D^-1 B. Reduce with Wᵀ and recover
                // with Cᵀ. The two couplings need no common sparsity.
                let rail = &mut f.rail;
                rail.clear();
                rail.extend(f.border.iter().map(|&i| b[i]));
                for block in &f.blocks {
                    for (&j, w) in &block.response {
                        rail[j] -= block
                            .ids
                            .iter()
                            .zip(w)
                            .map(|(&i, &v)| b[i] * v)
                            .sum::<f64>();
                    }
                }
                f.interface.transpose_in_place(rail);
                for (&i, &v) in f.border.iter().zip(rail.iter()) {
                    x[i] = v;
                }
                parallel(&mut f.blocks, self.workers, 1, |_, block| {
                    block.solution.clear();
                    block.solution.extend(block.ids.iter().map(|&i| b[i]));
                    for &(k, l, c) in &block.coupling {
                        block.solution[l] -= c * rail[k];
                    }
                    block.lu.transpose_in_place(&mut block.solution);
                    Ok(())
                })?;
                for block in &f.blocks {
                    for (&i, &v) in block.ids.iter().zip(&block.solution) {
                        x[i] = v;
                    }
                }
            }
        }
        Ok(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn asymmetric_rail_with_aggregate_ports_and_direct_star() -> Result<()> {
        for aggregate in [false, true] {
            let mut a = Matrix::new(7);
            a.add(0, 0, 9.);
            for i in 1..7 {
                a.add(i, i, 4.);
                a.add(i, 0, -0.5);
                a.add(0, i, 0.125);
                if aggregate && i > 4 {
                    a.add(i, i - 3, 0.375);
                }
            }
            let expected = [1., 2., 3., 4., 5., 6., 7.];
            let mut b = [0.; 7];
            for (row, v) in a.rows().zip(expected) {
                for &(j, c) in row {
                    b[j] += c * v;
                }
            }
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![0],
                    num_workers: 8,
                },
            ] {
                let mut lu = LinearLu::factor(&a, &backend, 8)?;
                if matches!(backend, Backend::Schur { .. }) {
                    assert!(matches!(lu.lu.factors, Factors::Star(_)));
                }
                let actual = lu.solve_transpose(&b)?;
                assert!(actual
                    .iter()
                    .zip(expected)
                    .all(|(&x, y)| (x - y).abs() < 1e-13));
                assert!(lu.solve_transpose(&b[..6]).is_err());
            }
        }
        Ok(())
    }
}
