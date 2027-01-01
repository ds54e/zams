//! Single-output sensitivities with an already factored primal matrix.
//!
//! The caller supplies the converged physical linearization and its current
//! numeric LU. No driver factors a matrix or solves once per parameter.
//! Objectives and AC excitation phasors are independent of the parameters.

use super::{Assembly, Circuit, DaeEvalContract as At, Entry, EvalMode, GenericAssembler};
use crate::linear::{Matrix, SparseFactor};
use crate::{error, Complex64 as Z, Result};
use std::f64::consts::TAU;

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

/// A signed branch contribution to -Fp in card units. Preserve the
/// divisor until contraction, including when 1/R² would underflow.
#[derive(Clone, Copy)]
pub(crate) struct DcRhs {
    numerator: f64,
    pub(crate) divisor: f64,
}

impl DcRhs {
    pub(crate) fn new(numerator: f64, divisor: f64) -> Self {
        Self { numerator, divisor }
    }

    // A nonzero resistance derivative can underflow before contraction.
    pub(crate) fn is_zero(self) -> bool {
        self.numerator == 0.
    }

    pub(crate) fn value(self) -> f64 {
        self.numerator / self.divisor
    }

    pub(crate) fn weighted(self, weight: f64) -> f64 {
        if self.numerator == 0. || weight == 0. {
            return 0.;
        }
        (weight / self.divisor) * self.numerator
    }
}

/// Contract the named device columns in stamp order. Keeping a two-row
/// branch together preserves cancellation at tied or nearly equal nodes.
/// Columns with only charge terms have zero DC derivative.
pub(crate) fn project_branches<T>(
    lambda: &[f64],
    stamps: impl Iterator<Item = (usize, [usize; 2], DcRhs)>,
    gradient: &mut [T],
    real: fn(&mut T) -> &mut f64,
) {
    let get = |i| if i == super::GROUND { 0. } else { lambda[i] };
    for (param, [p, n], rhs) in stamps {
        *real(&mut gradient[param]) += rhs.weighted(get(p) - get(n));
    }
}

// Named card columns can have a source derivative as well as a matrix
// and DC flow derivative. Keep the two terminals together through projection.
pub(crate) struct AcBranch {
    pub(crate) rows: [usize; 2],
    pub(crate) control: [usize; 2],
    pub(crate) dc: DcRhs,
    pub(crate) resistance: Option<f64>,
    pub(crate) g: f64,
    pub(crate) c: f64,
    pub(crate) drive: Z,
}

pub(crate) fn reactive(hz: f64, c: f64) -> f64 {
    let omega = TAU * hz;
    if omega.is_finite() {
        omega * c
    } else {
        (hz * c) * TAU
    }
}

impl AcBranch {
    // Contract -hᵀ(dG + jω dC)x. For a resistance, dG can overflow or
    // underflow even when both the branch current and dV/dR are ordinary.
    pub(crate) fn ac_matrix(&self, h: &[Z], x: &[Z], hz: f64) -> Z {
        let weight = difference(h, self.rows);
        let v = difference(x, self.control);
        if weight == Z::default() || v == Z::default() {
            return Z::default();
        }
        if let Some(r) = self.resistance {
            let divide = |z: Z, d: f64| Z::new(z.re / d, z.im / d);
            return divide(weight, self.dc.divisor) * divide(v, r);
        }
        let susceptance = reactive(hz, self.c);
        if susceptance.is_infinite() {
            // The derivative with respect to C contains ω itself even if
            // ωC and the final response to a small drive both fit.
            let product = weight * v;
            return product * -self.g + Z::new(product.im, -product.re) * self.c * hz * TAU;
        }
        weight * (Z::new(-self.g, -susceptance) * v)
    }

    pub(crate) fn ac_bias(&self, dual: &[Z]) -> Z {
        let weight = difference(dual, self.rows);
        Z::new(self.dc.weighted(weight.re), self.dc.weighted(weight.im))
    }
}

// Interleave direct and bias terms in original stamp order. Combining
// the two subtotals at the end can lose a small residual after cancellation.
pub(crate) fn project_ac_branches(
    hz: f64,
    x: &[Z],
    h: &[Z],
    bias: Option<&[Z]>,
    stamps: impl Iterator<Item = (usize, AcBranch)>,
    gradient: &mut [Z],
) {
    for (param, s) in stamps {
        gradient[param] += if s.drive == Z::default() {
            s.ac_matrix(h, x, hz)
        } else {
            difference(h, s.rows) * s.drive
        };
        if let Some(dual) = bias {
            gradient[param] += s.ac_bias(dual);
        }
    }
}

/// Shared transpose kernel. Equilibrated consumers scale the selector
/// before entry and restore physical row units before contracting Fp.
pub(crate) fn dc_transpose(
    lu: &SparseFactor,
    a: &Assembly,
    selector: &mut [f64],
    work: &mut [f64],
) -> Result<()> {
    if !matches!(a.mode, EvalMode::Dc | EvalMode::CleanAudit) || a.limited {
        return Err(error("DC adjoint requires an unlimited DC assembly"));
    }
    if selector.len() != a.dim
        || work.len() != a.dim
        || lu.dim() != a.dim
        || selector.iter().any(|v| !v.is_finite())
    {
        return Err(error("invalid DC adjoint dimensions or objective"));
    }
    lu.solve_transpose(selector, work);
    if selector.iter().any(|v| !v.is_finite()) {
        return Err(error("non-finite DC adjoint"));
    }
    Ok(())
}

/// Solve Jᵀ λ = c once. At the unlimited DC operating point the derivative
/// of cᵀx is -λᵀFp. No dense rows-by-parameters workspace is needed.
pub fn dc(lu: &SparseFactor, a: &Assembly, c: &[f64]) -> Result<Adjoint<f64>> {
    let mut lambda = c.to_vec();
    dc_transpose(lu, a, &mut lambda, &mut vec![0.; a.dim])?;
    let mut gradient = vec![0.; a.params];
    for &(key, value) in partials(a) {
        let Entry::Fp(row, p) = key else { break };
        gradient[p] -= lambda[row] * value;
    }
    if gradient.iter().any(|v| !v.is_finite()) {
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
    lu.solve_transpose_sparse(&mut rhs, &mut vec![0.; 2 * n]);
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

/// Coordinate of a small-signal matrix derivative. A bias coordinate is
/// a DC unknown, including branch currents. Ground is constant.
#[derive(Clone, Copy)]
pub enum Axis {
    Bias(usize),
    Shared(usize),
    Mos1(super::Mos1Param),
}

#[derive(Clone, Copy)]
struct Partial {
    rows: [usize; 2],
    cols: [usize; 2],
    j: f64,
    c: f64,
}

// Retain the rank-one stamp instead of expanding a two-terminal
// derivative into four products. Coordinates are checked at binding.
fn difference(x: &[Z], [p, n]: [usize; 2]) -> Z {
    let v = |i| {
        if i == super::GROUND {
            Z::default()
        } else {
            x[i]
        }
    };
    v(p) - v(n)
}

impl Partial {
    fn apply(self, w: f64, x: &[Z]) -> Z {
        Z::new(self.j, w * self.c) * difference(x, self.cols)
    }
}

/// Sparse mixed partials of one device, before projecting tied terminals.
/// The DC flow columns for shared parameters come from the normal DAE pass.
#[derive(Default)]
pub struct AcStamp {
    terms: Vec<(Axis, Partial)>,
    local: Vec<(super::Mos1Param, usize, f64)>,
}

impl AcStamp {
    pub fn add(&mut self, axis: Axis, row: usize, col: usize, j: f64, c: f64) {
        self.link(axis, [row, super::GROUND], [col, super::GROUND], j, c);
    }

    pub(crate) fn link(&mut self, axis: Axis, rows: [usize; 2], cols: [usize; 2], j: f64, c: f64) {
        if rows[0] != rows[1] && cols[0] != cols[1] && (j != 0. || c != 0.) {
            self.terms.push((axis, Partial { rows, cols, j, c }));
        }
    }

    pub(crate) fn mos1(&mut self, axis: Axis, pins: [usize; 4], s: &crate::LocalStamp) {
        for (i, row) in pins.into_iter().enumerate() {
            if let Axis::Mos1(param) = axis {
                self.local.push((param, row, s.f[i]));
            }
            for (j, col) in pins.into_iter().enumerate() {
                self.add(axis, row, col, s.jf[4 * i + j], s.jq[4 * i + j]);
            }
        }
    }
}

#[derive(Default)]
struct Column {
    flow: Vec<(usize, f64)>,
    matrix: Vec<Partial>,
}

/// The physical DC linearization's mixed derivatives. Independent of
/// frequency, excitation and readout. Rebuild whenever the bias or p changes.
pub struct AcLinearization {
    dim: usize,
    ids: Vec<super::ParamId>,
    columns: Vec<Column>,
    bias: Vec<(usize, Partial)>,
}

/// Both transpose solutions for the bilinear objective cᵀx. The gradient
/// includes the bias shift. Subtract direct to isolate that contribution.
pub struct BiasAdjoint {
    pub lambda_ac: Vec<Z>,
    pub lambda_dc: Vec<Z>,
    pub direct: Vec<Z>,
    pub gradient: Vec<Z>,
}

impl AcLinearization {
    /// Assemble derivatives at an unlimited, converged physical DC point.
    /// No numerical differencing, continuation or limiter history is used.
    pub fn new(ir: &mut Circuit<GenericAssembler>, x_dc: &[f64], p: &[f64]) -> Result<Self> {
        use super::{ParamId, GROUND};
        let dim = ir.dim();
        if x_dc.len() != dim || p.len() != ir.params || x_dc.iter().chain(p).any(|x| !x.is_finite())
        {
            return Err(error("invalid AC linearization bias or parameters"));
        }
        let at = At::new(EvalMode::CleanAudit, x_dc, p);
        let mut ids: Vec<_> = (0..p.len()).map(ParamId::Shared).collect();
        let mut columns: Vec<_> = (0..p.len()).map(|_| Column::default()).collect();
        let mut bias = Vec::new();
        for &(key, value) in partials(ir.assemble(at)) {
            let Entry::Fp(row, k) = key else { break };
            if !value.is_finite() {
                return Err(error("non-finite DC flow partial"));
            }
            if value != 0. {
                columns[k].flow.push((row, value));
            }
        }
        for (path, stamp) in ir.ac_stamps(at)?.into_iter().enumerate() {
            let start = ids.len();
            for (parameter, row, df) in stamp.local {
                let id = ParamId::Mos1 { path, parameter };
                if ids.last() != Some(&id) {
                    ids.push(id);
                    columns.push(Column::default());
                }
                if !df.is_finite() {
                    return Err(error("non-finite MOS1 flow partial"));
                }
                if row != GROUND && df != 0. {
                    columns.last_mut().unwrap().flow.push((row, df));
                }
            }
            for (axis, d) in stamp.terms {
                if d.rows
                    .into_iter()
                    .chain(d.cols)
                    .any(|i| i >= dim && i != GROUND)
                    || !d.j.is_finite()
                    || !d.c.is_finite()
                {
                    return Err(error("invalid AC matrix partial"));
                }
                match axis {
                    Axis::Bias(GROUND) => (),
                    Axis::Bias(i) if i < dim => bias.push((i, d)),
                    Axis::Shared(k) if k < p.len() => columns[k].matrix.push(d),
                    Axis::Mos1(parameter) => {
                        let id = ParamId::Mos1 { path, parameter };
                        let index = ids[start..]
                            .iter()
                            .position(|v| *v == id)
                            .ok_or_else(|| error("missing MOS1 flow column"))?;
                        columns[start + index].matrix.push(d);
                    }
                    _ => return Err(error("invalid AC derivative coordinate")),
                }
            }
        }
        Ok(Self {
            dim,
            ids,
            columns,
            bias,
        })
    }

    /// Shared parameters, then instance-local parameters in path order.
    pub fn parameters(&self) -> &[super::ParamId] {
        &self.ids
    }

    /// Native complex sweeps already have A, not its real block form.
    /// Their plain transpose needs neither conjugation nor a second LU.
    pub(crate) fn sweep_transpose(
        &self,
        ac: &crate::sparse_lu::ComplexGpLu,
        selector: &mut [Z],
        work: &mut [Z],
    ) -> Result<()> {
        if selector.len() != self.dim || work.len() != self.dim {
            return Err(error("invalid AC sweep adjoint dimensions"));
        }
        ac.solve_transpose(selector, work);
        Ok(())
    }

    // Contract mixed derivatives in device order. Group the two phasors
    // first, just as the physical junction and MOS1 stamps do. A purely
    // real curvature must not introduce a spurious imaginary cross term.
    pub(crate) fn bias_rhs(&self, w: f64, x: &[Z], lambda: &[Z], rhs: &mut [Z]) {
        rhs.fill(Z::default());
        for &(i, d) in &self.bias {
            let weight = difference(lambda, d.rows) * difference(x, d.cols);
            let b = w * d.c;
            rhs[i] -= if b == 0. {
                weight * d.j
            } else {
                weight * Z::new(d.j, b)
            };
        }
    }

    pub(crate) fn bias_transpose(
        &self,
        dc: &SparseFactor,
        out: &mut [Z],
        work: &mut [Z],
    ) -> Result<()> {
        if dc.dim() != self.dim
            || out.len() != self.dim
            || work.len() != self.dim
            || out.iter().any(|z| !z.is_finite())
        {
            return Err(error("invalid bias adjoint right hand side"));
        }
        dc.solve_transpose_complex(out, work);
        if out.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite bias-coupled AC adjoint"));
        }
        Ok(())
    }

    fn validate(&self, dc: &SparseFactor, ac: &SparseFactor, x: &[Z], hz: f64) -> Result<f64> {
        if dc.dim() != self.dim
            || ac.dim() != 2 * self.dim
            || x.len() != self.dim
            || x.iter().any(|v| !v.is_finite())
        {
            return Err(error("invalid bias-coupled AC factors or phasor"));
        }
        omega(hz)
    }

    /// One Aᵀ solve followed by one real-factor Jᵀ sweep with a complex
    /// RHS. The ordinary transpose convention preserves both components
    /// of cᵀx, with no conjugation in either contraction.
    pub fn adjoint(
        &self,
        dc: &SparseFactor,
        ac: &SparseFactor,
        hz: f64,
        x: &[Z],
        c: &[Z],
    ) -> Result<BiasAdjoint> {
        let w = self.validate(dc, ac, x, hz)?;
        let lambda_ac = ac_transpose(ac, c)?;
        let mut lambda_dc = vec![Z::default(); self.dim];
        self.bias_rhs(w, x, &lambda_ac, &mut lambda_dc);
        self.bias_transpose(dc, &mut lambda_dc, &mut vec![Z::default(); self.dim])?;
        let mut direct = Vec::with_capacity(self.ids.len());
        let mut gradient = Vec::with_capacity(self.ids.len());
        for column in &self.columns {
            let mut s = Z::default();
            for &d in &column.matrix {
                s -= difference(&lambda_ac, d.rows) * d.apply(w, x);
            }
            direct.push(s);
            for &(row, df) in &column.flow {
                s -= lambda_dc[row] * df;
            }
            gradient.push(s);
        }
        if gradient.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite bias-coupled AC adjoint"));
        }
        Ok(BiasAdjoint {
            lambda_ac,
            lambda_dc,
            direct,
            gradient,
        })
    }

    /// Forward J·v in parameter space. Solve for the DC displacement first,
    /// then differentiate the AC residual at fixed excitation.
    pub fn forward(
        &self,
        dc: &SparseFactor,
        ac: &SparseFactor,
        hz: f64,
        x: &[Z],
        direction: &[f64],
    ) -> Result<Vec<Z>> {
        let w = self.validate(dc, ac, x, hz)?;
        if direction.len() != self.ids.len() || direction.iter().any(|v| !v.is_finite()) {
            return Err(error("invalid AC parameter direction"));
        }
        let n = self.dim;
        let mut dx = vec![0.; n];
        let mut rhs = vec![0.; 2 * n];
        let mut work = vec![0.; 2 * n];
        let mut apply = |d: Partial, scale: f64| {
            let v = d.apply(w, x) * scale;
            let [p, neg] = d.rows;
            if p != super::GROUND {
                rhs[p] -= v.re;
                rhs[p + n] -= v.im;
            }
            if neg != super::GROUND {
                rhs[neg] += v.re;
                rhs[neg + n] += v.im;
            }
        };
        for (column, &v) in self.columns.iter().zip(direction) {
            if v == 0. {
                continue;
            }
            for &(row, df) in &column.flow {
                dx[row] -= v * df;
            }
            for &d in &column.matrix {
                apply(d, v);
            }
        }
        dc.solve(&mut dx, &mut work[..n]);
        for &(i, d) in &self.bias {
            apply(d, dx[i]);
        }
        ac.solve(&mut rhs, &mut work);
        if dx.iter().chain(&rhs).any(|v| !v.is_finite()) {
            return Err(error("non-finite bias-coupled AC direction"));
        }
        Ok((0..n).map(|i| Z::new(rhs[i], rhs[i + n])).collect())
    }
}
