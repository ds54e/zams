use crate::{sparse_lu::GilbertPeierls, Complex64};

/// Borrow the forward LU for in-place solves of Aᵀ x = b. The first RHS
/// allocates scratch, which subsequent solves reuse. No transpose is built.
///
/// As for the underlying sparse LU, the factorization must have succeeded
/// and each RHS must have the dimension of that factorization.
pub struct TransposeSolve<'a, T> {
    lu: &'a GilbertPeierls<T>,
    work: Vec<T>,
}

impl<'a, T> TransposeSolve<'a, T> {
    pub fn new(lu: &'a GilbertPeierls<T>) -> Self {
        Self {
            lu,
            work: Vec::new(),
        }
    }
}

impl TransposeSolve<'_, f64> {
    pub fn solve(&mut self, rhs: &mut [f64]) {
        self.work.resize(rhs.len(), 0.);
        self.lu.solve_transpose(rhs, &mut self.work);
    }
}

impl TransposeSolve<'_, Complex64> {
    /// Apply the ordinary complex transpose, without conjugation.
    pub fn solve(&mut self, rhs: &mut [Complex64]) {
        self.work.resize(rhs.len(), Complex64::default());
        self.lu.solve_transpose(rhs, &mut self.work);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        sparse_lu::{ComplexGpLu, CscPattern, GpLu, SparseLuBackend},
        Complex64 as Z, Result,
    };

    // Both nonsymmetric systems require pivoting at the zero diagonal.
    fn pattern() -> CscPattern {
        CscPattern {
            n: 3,
            col_ptr: vec![0, 3, 6, 9],
            row_idx: vec![0, 1, 2, 0, 1, 2, 0, 1, 2],
        }
    }

    #[test]
    fn real_transpose_reuses_forward_lu() -> Result<()> {
        let a = [0., 3., 1., 2., 1., -2., -1., 1., 4.];
        let mut lu = GpLu::analyze(&pattern())?;
        lu.factor(&a)?;
        let mut adjoint = TransposeSolve::new(&lu);
        assert!(adjoint.work.is_empty());
        let mut worst = 0_f64;
        for b in [[1., 2., 0.], [0.5, -1., 3.]] {
            let mut x = b;
            adjoint.solve(&mut x);
            assert_eq!(adjoint.work.len(), 3);
            for (col, rhs) in a.as_chunks::<3>().0.iter().zip(b) {
                let residual = (col.iter().zip(x).map(|(a, x)| a * x).sum::<f64>() - rhs).abs();
                assert!(residual <= 1e-12);
                worst = worst.max(residual);
            }
        }
        println!("real transpose max residual {worst:e}");
        assert_eq!(lu.stats().factor_calls, 1);
        Ok(())
    }

    #[test]
    fn complex_transpose_is_bilinear_and_reuses_forward_lu() -> Result<()> {
        let z = Z::new;
        let a = [
            z(0., 0.),
            z(3., -2.),
            z(1., 1.),
            z(2., 1.),
            z(1., -1.),
            z(-2., 0.),
            z(-1., 1.),
            z(1., 3.),
            z(4., 1.),
        ];
        let mut lu = ComplexGpLu::analyze(&pattern())?;
        lu.factor(&a)?;
        let mut adjoint = TransposeSolve::new(&lu);
        assert!(adjoint.work.is_empty());
        let mut worst = 0_f64;
        for b in [
            [z(1., 2.), z(0., -1.), z(0., 0.)],
            [z(-1., 0.), z(0.5, 0.), z(1., 1.)],
        ] {
            let mut x = b;
            adjoint.solve(&mut x);
            assert_eq!(adjoint.work.len(), 3);
            for (col, rhs) in a.as_chunks::<3>().0.iter().zip(b) {
                let lhs = col.iter().zip(x).fold(Z::default(), |s, (&a, x)| s + a * x);
                let residual = (lhs - rhs).abs();
                assert!(residual <= 1e-12);
                worst = worst.max(residual);
            }
        }
        println!("complex transpose max residual {worst:e}");
        assert_eq!(lu.stats().factor_calls, 1);
        Ok(())
    }
}
