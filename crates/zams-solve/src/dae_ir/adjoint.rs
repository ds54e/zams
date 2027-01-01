//! Single-output sensitivities with an already factored primal matrix.
//!
//! The caller supplies the converged physical linearization and its current
//! numeric LU. Neither driver factors a matrix or solves once per parameter.
//! Objectives and AC excitation phasors are independent of the parameters.

use super::{Assembly, Circuit, DaeEvalContract as At, Entry, EvalMode, GenericAssembler};
use crate::linear::{Matrix, SparseFactor};
use crate::{error, Complex64 as Z, Result};

/// One transpose solution and all shared sensitivities in parameter order.
pub struct Adjoint<T> {
    pub lambda: Vec<T>,
    pub gradient: Vec<T>,
}

impl Adjoint<f64> {
    /// Contract an additional instance-local column (e.g. MOS1 VTO from
    /// assemble_dp) with the same DC adjoint, without a new solve.
    pub fn project(&self, df: &[f64]) -> Result<f64> {
        if df.len() != self.lambda.len() {
            return Err(error("invalid DC partial dimension"));
        }
        let value = -self.lambda.iter().zip(df).map(|(l, d)| l * d).sum::<f64>();
        if !value.is_finite() {
            return Err(error("non-finite DC sensitivity"));
        }
        Ok(value)
    }
}

// Assembly entries are sorted by law, row, then column. Skip the entire
// state Jacobian and preserve row order for every parameter contraction.
fn partials(a: &Assembly) -> &[(Entry, f64)] {
    let entries = a.entries();
    &entries[entries.partition_point(|&(key, _)| key < Entry::Fp(0, 0))..]
}

/// Solve Jᵀ λ = c once. At the unlimited DC operating point the derivative
/// of cᵀx is -λᵀFp. No dense rows-by-parameters workspace is needed.
pub fn dc(lu: &SparseFactor, a: &Assembly, c: &[f64]) -> Result<Adjoint<f64>> {
    if !matches!(a.mode, EvalMode::Dc | EvalMode::CleanAudit) || a.limited {
        return Err(error("DC adjoint requires an unlimited DC assembly"));
    }
    if c.len() != a.dim || lu.dim() != a.dim || c.iter().any(|v| !v.is_finite()) {
        return Err(error("invalid DC adjoint dimensions or objective"));
    }
    let mut lambda = c.to_vec();
    lu.solve_transpose(&mut lambda, &mut vec![0.; a.dim]);
    let mut gradient = vec![0.; a.params];
    for &(key, value) in partials(a) {
        let Entry::Fp(row, p) = key else { break };
        gradient[p] -= lambda[row] * value;
    }
    if lambda.iter().chain(&gradient).any(|v| !v.is_finite()) {
        return Err(error("non-finite DC adjoint"));
    }
    Ok(Adjoint { lambda, gradient })
}

fn omega(hz: f64) -> Result<f64> {
    let w = std::f64::consts::TAU * hz;
    if !w.is_finite() || w <= 0. {
        return Err(error("AC adjoint requires a positive finite frequency"));
    }
    Ok(w)
}

/// Assemble the primal AC matrix in [real, imaginary] block order,
/// [[J, -ωC], [ωC, J]]. Factor it once for both the primal and adjoint.
pub fn ac_matrix(a: &Assembly, hz: f64) -> Result<Matrix> {
    if a.mode != EvalMode::Ac {
        return Err(error("AC matrix requires an AC assembly"));
    }
    let n = a.dim;
    let w = omega(hz)?;
    let mut block = Matrix::new(2 * n);
    for &(key, v) in a.entries() {
        match key {
            Entry::J(i, j) => {
                block.add(i, j, v);
                block.add(i + n, j + n, v);
            }
            Entry::C(i, j) => {
                block.add(i, j + n, -w * v);
                block.add(i + n, j, w * v);
            }
            _ => {}
        }
    }
    Ok(block)
}

/// Solve Aᵀ λ = c for the bilinear objective cᵀx, A = J + jωC.
/// The transpose of the real block represents Aᴴ. Solve with conj(c)
/// and conjugate the result to obtain the ordinary complex transpose.
pub fn ac_transpose(lu: &SparseFactor, c: &[Z]) -> Result<Vec<Z>> {
    let n = c.len();
    if lu.dim() != 2 * n || c.iter().any(|v| !v.is_finite()) {
        return Err(error("invalid AC adjoint dimensions or objective"));
    }
    let mut rhs = vec![0.; 2 * n];
    for (i, v) in c.iter().enumerate() {
        rhs[i] = v.re;
        rhs[i + n] = -v.im;
    }
    lu.solve_transpose(&mut rhs, &mut vec![0.; 2 * n]);
    if rhs.iter().any(|v| !v.is_finite()) {
        return Err(error("non-finite AC adjoint"));
    }
    Ok((0..n).map(|i| Z::new(rhs[i], -rhs[i + n])).collect())
}

/// Fixed-bias linear AC sensitivity of cᵀx at the supplied primal phasor x.
/// The real block LU must match [ac_matrix] at hz. Independent source DC
/// values have zero derivative here since the AC excitation is held fixed.
///
/// For affine laws, Fp(u) - Fp(0) = Jp u, and likewise for Qp and Cp.
/// Three unlimited probes therefore give every (Jp + jωCp)x exactly in
/// real arithmetic, without parameter perturbations or matrix derivatives.
/// Nonlinear models require additional bias derivatives and are rejected.
pub fn ac(
    lu: &SparseFactor,
    ir: &mut Circuit<GenericAssembler>,
    p: &[f64],
    hz: f64,
    x: &[Z],
    c: &[Z],
) -> Result<Adjoint<Z>> {
    if !ir.affine {
        return Err(error(
            "fixed-bias linear AC adjoint requires affine F and Q",
        ));
    }
    let n = ir.dim();
    if x.len() != n
        || c.len() != n
        || p.len() != ir.params
        || x.iter().any(|v| !v.is_finite())
        || p.iter().any(|v| !v.is_finite())
    {
        return Err(error("invalid AC adjoint state or parameters"));
    }
    let w = omega(hz)?;
    let lambda = ac_transpose(lu, c)?;
    let mut u = vec![0.; n];
    let mut probe = |u: &[f64]| {
        partials(ir.assemble(At::new(EvalMode::Ac, u, p)))
            .iter()
            .map(|&(_, v)| v)
            .collect::<Vec<_>>()
    };
    let base = probe(&u);
    for (dst, v) in u.iter_mut().zip(x) {
        *dst = v.re;
    }
    let real = probe(&u);
    for (dst, v) in u.iter_mut().zip(x) {
        *dst = v.im;
    }
    let imag = partials(ir.assemble(At::new(EvalMode::Ac, &u, p)));
    let mut gradient = vec![Z::default(); p.len()];
    for ((&(key, im), re), zero) in imag.iter().zip(real).zip(base) {
        let v = Z::new(re - zero, im - zero);
        let (row, col, residual) = match key {
            Entry::Fp(i, k) => (i, k, v),
            Entry::Qp(i, k) => (i, k, Z::new(-w * v.im, w * v.re)),
            _ => unreachable!("only Fp and Qp in DAE partials"),
        };
        gradient[col] -= lambda[row] * residual;
    }
    if gradient.iter().any(|v| !v.is_finite()) {
        return Err(error("non-finite AC sensitivity"));
    }
    Ok(Adjoint { lambda, gradient })
}
