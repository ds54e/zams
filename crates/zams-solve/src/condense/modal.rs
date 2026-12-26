//! Passive RC macros and the opt-in reduced Newton diagnostic.
//! Boundary rows come first. Tall dense arrays (X, F, V)
//! are stored by column. Only the port and Ritz matrices are dense squares.
//!
//! In coordinates x = [x_b; -X x_b + V u], the projected pencil is
//!
//! ```text
//! [ S0 + d Ce     d Yᵀ    ]
//! [ d Y           I + d Λ ]
//! ```
//!
//! with d = k - k0 >= 0. Both coefficient matrices are congruences of
//! passive stamps. Eliminating the positive diagonal block preserves PSD,
//! including when the boundary itself has a common-mode nullspace.

use super::{apply_ldl, finite_solution, PassiveSchur, CACHE_BYTES, RESIDUAL_TAU};
use crate::circuit::circuit_components::Components;
use crate::linear::ldl_railless::{LdlWorkspace, Plan};
use crate::linear::{all_finite, symmetric_jacobi, two_sum, Matrix};
use crate::{error, Result};
use std::ops::RangeInclusive;
use std::sync::Arc;

const RITZ_TOL: f64 = 1e-11;
const MAX_ORDER: usize = 512;
type Columns = Vec<Vec<f64>>;

fn dot(x: &[f64], y: &[f64]) -> f64 {
    debug_assert_eq!(x.len(), y.len());
    x.iter().zip(y).map(|(&a, &b)| a * b).sum()
}

fn axpy(dst: &mut [f64], a: f64, x: &[f64]) {
    debug_assert_eq!(dst.len(), x.len());
    for (v, &u) in dst.iter_mut().zip(x) {
        *v += a * u;
    }
}

fn norm(x: &[f64]) -> f64 {
    dot(x, x).sqrt()
}

fn frobenius(x: &[Vec<f64>]) -> f64 {
    x.iter().map(|col| dot(col, col)).sum::<f64>().sqrt()
}

// For these bounded dimensions n*eps dominates gamma_n with unit
// roundoff eps/2. For symmetric A, || |A| ||_2 <= ||A||_infinity.
fn roundoff(n: usize) -> f64 {
    n as f64 * f64::EPSILON
}

fn row_bound(a: &Matrix) -> f64 {
    (0..a.dim())
        .map(|i| a.row(i).iter().map(|(_, v)| v.abs()).sum())
        .fold(0., f64::max)
}

fn width(a: &Matrix) -> usize {
    (0..a.dim())
        .map(|i| a.row(i).len())
        .max()
        .unwrap_or_default()
}

// Midpoints of the equal elliptic intervals. Complementary modulus k' =
// lo/hi. Descend the Landen transformations of the AGM at fixed u/K,
// carrying cn directly (recovering it from 1-sn² loses the wide bands).
// Reflection dn(K-u) = k'/dn(u) avoids cancellation at the low end.
fn zolotarev(band: RangeInclusive<f64>, order: usize) -> Result<Vec<f64>> {
    let (lo, hi) = band.into_inner();
    let kp = lo / hi;
    if !(0. < kp && kp <= 1. && hi.is_finite() && lo > 0. && (1..=MAX_ORDER).contains(&order)) {
        return Err(error("invalid modal RC shift interval or order"));
    }
    let (mut a, mut b) = (1., kp);
    let mut ratios = Vec::new();
    while a - b > f64::EPSILON * a {
        ratios.push(((a - b) / (a + b), b / a));
        (a, b) = (0.5 * (a + b), (a * b).sqrt());
    }
    let mut shifts = vec![0.; order];
    if order % 2 == 1 {
        shifts[order / 2] = lo.sqrt() * hi.sqrt();
    }
    for j in 0..order / 2 {
        let t = (2 * j + 1) as f64 / (2 * order) as f64;
        let (mut sn, mut cn) = (std::f64::consts::FRAC_PI_2 * t).sin_cos();
        let mut dn = 1.;
        for &(r, complement) in ratios.iter().rev() {
            let den = 1. + r * sn * sn;
            sn *= (1. + r) / den;
            cn *= dn / den;
            dn = cn.hypot(complement * sn);
        }
        shifts[j] = lo / dn;
        shifts[order - j - 1] = hi * dn;
    }
    Ok(shifts)
}

struct Topology {
    islands: Vec<Vec<usize>>,
    // When each port is alone in an ungrounded component the true port
    // matrix is identically zero. Relative error needs a structural proof.
    open_ports: Option<Vec<Option<usize>>>,
}

// Admit reciprocal RC graph stamps only. Test G and C separately, since a
// positive pivot of G+k0 C alone says nothing about passivity at larger k.
// An island without a shunt or a port has a free common mode even at k0.
// Set one voltage to zero there, never regularize a port-connected node.
fn topology(g: &Matrix, c: &Matrix, b: usize) -> Result<Topology> {
    let n = g.dim();
    let mut sets = Components::new(n + 1);
    for a in [g, c] {
        for i in 0..a.dim() {
            let mut shunt = a.get(i, i);
            let mut row_norm = shunt.abs();
            let mut low = 0.;
            for &(j, v) in a.row(i) {
                if !v.is_finite() || j >= a.dim() || (i != j && (v > 0. || v != a.get(j, i))) {
                    return Err(error("invalid reciprocal RC stamp"));
                }
                if i != j && v != 0. {
                    row_norm += v.abs();
                    let (s, r) = two_sum(shunt, v);
                    shunt = s;
                    low += r;
                    sets.join(i, j);
                }
            }
            shunt += low;
            // Compensation recovers the sum of the stored row, but the
            // diagonal was already rounded when the branches were stamped.
            // Use no absolute floor, even on femtofarad capacitor rows.
            if !row_norm.is_finite() || !shunt.is_finite() || shunt < -roundoff(16) * row_norm {
                return Err(error("negative modal RC shunt"));
            }
            if shunt > 0. {
                sets.join(i, n);
            }
        }
    }
    let ground = sets.root(n);
    let mut ports = vec![None; n + 1];
    let mut open = true;
    for j in 0..b {
        let root = sets.root(j);
        let previous = ports[root].replace(j);
        open &= root != ground && previous.is_none();
    }
    let mut islands = Vec::new();
    let mut index = vec![None; n];
    for i in b..n {
        let root = sets.root(i);
        if root != ground && ports[root].is_none() {
            let id = *index[root].get_or_insert_with(|| {
                islands.push(Vec::new());
                islands.len() - 1
            });
            islands[id].push(i - b);
        }
    }
    let open_ports = open.then(|| (b..n).map(|i| ports[sets.root(i)]).collect());
    Ok(Topology {
        islands,
        open_ports,
    })
}

struct Pencil {
    m: Matrix,
    c: Matrix,
    plan: Arc<Plan>,
    // Aligned with M's pattern, including conductance-only slots.
    capacitance: Vec<f64>,
    topology: Topology,
    // ||M^-1||_2 and roundoff allowances per unit-length operand.
    inverse_bound: f64,
    m_error: f64,
    c_error: f64,
}

impl Pencil {
    fn new(g: &Matrix, c: &Matrix, b: usize, k0: f64) -> Result<(Self, LdlWorkspace)> {
        let topology = topology(g, c, b)?;
        let n = g.dim() - b;
        let mut pin = vec![false; n];
        for island in &topology.islands {
            pin[island[0]] = true;
        }
        let mut m = Matrix::new(n);
        let mut ci = Matrix::new(n);
        let mut ptr = vec![0];
        let mut rows = Vec::new();
        let mut capacitance = Vec::new();
        let gauge = (b..g.dim())
            .map(|i| g.get(i, i) + k0 * c.get(i, i))
            .fold(0., f64::max);
        for i in 0..n {
            if pin[i] {
                m.add(i, i, if gauge > 0. { gauge } else { 1. });
            } else {
                for &(j, v) in g.row(b + i) {
                    if j >= b && !pin[j - b] {
                        m.add(i, j - b, v);
                    }
                }
                for &(j, v) in c.row(b + i) {
                    if j >= b && !pin[j - b] {
                        if v != 0. && !(k0 * v).is_normal() {
                            return Err(error("unrepresentable modal RC capacitance"));
                        }
                        ci.add(i, j - b, v);
                        m.add(i, j - b, k0 * v);
                    }
                }
            }
            // Symmetric CSR is also the full CSC in caller order.
            for &(j, _) in m.row(i) {
                rows.push(j);
                capacitance.push(ci.get(i, j));
            }
            ptr.push(rows.len());
        }
        let plan = Plan::build_interior(n, &ptr, &rows)
            .map_err(|_| error("invalid modal RC interior pattern"))?;
        m.freeze();
        ci.freeze();
        let mut ws = LdlWorkspace::new(&plan);
        let mut a = Self {
            inverse_bound: 0.,
            m_error: roundoff(width(&m) + 6) * row_bound(&m),
            c_error: roundoff(width(&ci) + 4) * row_bound(&ci),
            m,
            c: ci,
            plan,
            capacitance,
            topology,
        };
        a.factor(0., &mut ws)?;
        // M is a grounded symmetric M-matrix, hence M^-1 >= 0 entrywise.
        // If Mw >= 1/2 then M^-1 1 <= 2w, even for an inexact LDL solve.
        let w = a.solve(&ws, &vec![1.; n])?;
        let peak = w.iter().copied().fold(0., f64::max);
        if a.m
            .product_rows(&w)
            .any(|s| !s.is_finite() || s - a.m_error * peak < 0.5)
        {
            return Err(error("unresolved modal RC inverse norm"));
        }
        a.inverse_bound = 2. * peak;
        Ok((a, ws))
    }

    fn factor(&self, d: f64, ws: &mut LdlWorkspace) -> Result<()> {
        self.factor_into(d, ws, &mut vec![0.; self.capacitance.len()])
    }

    fn factor_into(&self, d: f64, ws: &mut LdlWorkspace, values: &mut [f64]) -> Result<()> {
        let entries = (0..self.m.dim()).flat_map(|i| self.m.row(i));
        for ((dst, &(_, m)), &c) in values.iter_mut().zip(entries).zip(&self.capacitance) {
            *dst = m + d * c;
        }
        self.plan
            .factor_into(values, ws)
            .map_err(|_| error("unresolved modal RC interior pivot"))
    }

    fn solve(&self, ws: &LdlWorkspace, rhs: &[f64]) -> Result<Vec<f64>> {
        self.solve_owned(ws, rhs.to_vec())
    }

    fn solve_owned(&self, ws: &LdlWorkspace, mut x: Vec<f64>) -> Result<Vec<f64>> {
        apply_ldl(&self.plan, ws, &mut x)?;
        finite_solution(&x)?;
        Ok(x)
    }

    fn dual_norm(&self, ws: &LdlWorkspace, rhs: &[f64]) -> Result<f64> {
        let x = self.solve(ws, rhs)?;
        let mut defect = self.m.product(&x);
        axpy(&mut defect, -1., rhs);
        // rᵀ M^-1 r = rᵀ x + rᵀ M^-1 (r-Mx).
        let nx = norm(&x);
        let nr = norm(rhs);
        let energy = dot(rhs, &x)
            + nr * (roundoff(rhs.len() + 1) * nx
                + self.inverse_bound * (norm(&defect) + self.m_error * nx + roundoff(1) * nr));
        if !energy.is_finite() || energy < 0. {
            return Err(error("invalid modal RC inverse energy"));
        }
        Ok(energy.sqrt())
    }
}

// Modified Gram-Schmidt twice in the M inner product. Keep Mq alongside
// each q, but form M times the final remainder afresh after cancellation.
#[derive(Default)]
struct Basis {
    q: Columns,
    mq: Columns,
}

impl Basis {
    fn push(&mut self, m: &Matrix, mut x: Vec<f64>) -> Result<()> {
        let scale = dot(&x, &m.product(&x));
        for _ in 0..2 {
            for (q, mq) in self.q.iter().zip(&self.mq) {
                let alpha = dot(mq, &x);
                axpy(&mut x, -alpha, q);
            }
        }
        let mut mx = m.product(&x);
        let energy = dot(&x, &mx);
        if !(scale.is_finite() && energy.is_finite() && energy >= 0.) {
            return Err(error("invalid modal RC basis energy"));
        }
        if energy <= (128. * f64::EPSILON).powi(2) * scale {
            return Ok(());
        }
        // Even a numerically unresolved deflation cannot grow the Ritz
        // problem past the budget or the fixed endpoint scratch space.
        if self.q.len() == MAX_ORDER {
            return Err(error("modal RC basis exceeds budget"));
        }
        let inv = energy.sqrt().recip();
        for v in x.iter_mut().chain(&mut mx) {
            *v *= inv;
        }
        self.q.push(x);
        self.mq.push(mx);
        Ok(())
    }

    fn krylov(a: &Pencil, k0: f64, shifts: &[f64], f: &[Vec<f64>]) -> Result<Self> {
        let mut basis = Self::default();
        let mut ws = LdlWorkspace::new(&a.plan);
        let mut values = vec![0.; a.capacitance.len()];
        let mut start = 0;
        for &sigma in shifts {
            a.factor_into(sigma - k0, &mut ws, &mut values)?;
            let end = basis.q.len();
            // Block rational Arnoldi for the span of A(sigma_j)^-1 F.
            // After the first block use divided differences:
            // A(s)^-1 C A(t)^-1 = (A(t)^-1 - A(s)^-1)/(s-t).
            // Directly subtracting nearly identical port responses would
            // lose the small directions needed to converge individual modes.
            if end == 0 {
                for col in f {
                    basis.push(&a.m, a.solve(&ws, col)?)?;
                }
            } else {
                for j in start..end {
                    let rhs = a.c.product(&basis.q[j]);
                    basis.push(&a.m, a.solve_owned(&ws, rhs)?)?;
                }
            }
            if basis.q.len() == end || basis.q.len() == a.m.dim() {
                break;
            }
            start = end;
        }
        Ok(basis)
    }

    fn ritz(self, a: &Pencil, ws: &LdlWorkspace, f: &[Vec<f64>], k0: f64) -> Result<Vec<Mode>> {
        let q = self.q;
        let mut h = vec![vec![0.; q.len()]; q.len()];
        for (i, qi) in q.iter().enumerate() {
            let ci = a.c.product(qi);
            for j in 0..=i {
                let value = dot(&q[j], &ci);
                h[i][j] = value;
                h[j][i] = value;
            }
        }
        let mut modes = Vec::new();
        // M-orthogonalization has already whitened the reduced mass matrix.
        let vectors = symmetric_jacobi(&mut h)
            .ok_or_else(|| error("modal RC Jacobi iteration did not converge"))?;
        for col in vectors {
            let mut v = vec![0.; a.m.dim()];
            for (&weight, qi) in col.iter().zip(&q) {
                axpy(&mut v, weight, qi);
            }
            let mode = Mode::measure(a, ws, f, v)?;
            // A small port projection error alone cannot qualify a Ritz
            // vector. Test in the original interior, including deflations.
            if mode.tau > 0. && k0 * mode.residual <= RITZ_TOL {
                modes.push(mode);
            }
        }
        Ok(modes)
    }
}

struct Mode {
    v: Vec<f64>,
    tau: f64,
    y: Vec<f64>,
    y_norm: f64,
    y_over_tau: Vec<f64>,
    residual: f64,
}

impl Mode {
    fn measure(a: &Pencil, ws: &LdlWorkspace, f: &[Vec<f64>], mut v: Vec<f64>) -> Result<Self> {
        let scale = dot(&v, &a.m.product(&v)).sqrt();
        if !(scale > 0. && scale.is_finite()) {
            return Err(error("invalid modal RC Ritz scale"));
        }
        for x in &mut v {
            *x /= scale;
        }
        let mv = a.m.product(&v);
        let mut r = a.c.product(&v);
        let tau = dot(&v, &r);
        axpy(&mut r, -tau, &mv);
        let residual = a.dual_norm(ws, &r)?
            + a.inverse_bound.sqrt() * norm(&v) * (a.c_error + tau.abs() * a.m_error);
        let y: Vec<_> = f.iter().map(|col| dot(&v, col)).collect();
        Ok(Self {
            v,
            tau,
            y_norm: norm(&y),
            // A null direction is discarded before any use of y/tau.
            y_over_tau: if tau > 0. {
                y.iter().map(|v| v / tau).collect()
            } else {
                Vec::new()
            },
            y,
            residual,
        })
    }
}

// Four independent dot products share one pass over the source. Preserve
// sum::<f64>()'s -0 identity and the serial order within every column.
fn projections<'a>(modes: &'a [Mode], rhs: &'a [f64]) -> impl Iterator<Item = (&'a Mode, f64)> {
    let (blocks, tail) = modes.as_chunks::<4>();
    let wide = blocks.iter().flat_map(move |block| {
        let [a, b, c, d] = block.each_ref().map(|m| &m.v[..rhs.len()]);
        let mut sums = [-0.; 4];
        for (i, &v) in rhs.iter().enumerate() {
            sums[0] += a[i] * v;
            sums[1] += b[i] * v;
            sums[2] += c[i] * v;
            sums[3] += d[i] * v;
        }
        block.iter().zip(sums)
    });
    wide.chain(tail.iter().map(move |m| (m, dot(&m.v, rhs))))
}

// Stream the output once per four columns. Each entry sees the original
// sequence of rounded multiplies and adds, including in the scalar tail.
fn add_modes(
    dst: &mut [f64],
    modes: &[Mode],
    column: impl Fn(&Mode) -> &[f64],
    weight: impl Fn(usize, &Mode) -> f64,
) {
    let (blocks, tail) = modes.as_chunks::<4>();
    for (j, block) in blocks.iter().enumerate() {
        let [a, b, c, d] = block.each_ref().map(|m| &column(m)[..dst.len()]);
        let [u, v, w, t]: [f64; 4] = std::array::from_fn(|i| weight(4 * j + i, &block[i]));
        for (i, x) in dst.iter_mut().enumerate() {
            *x += u * a[i];
            *x += v * b[i];
            *x += w * c[i];
            *x += t * d[i];
        }
    }
    for (i, m) in tail.iter().enumerate() {
        let w = weight(4 * blocks.len() + i, m);
        axpy(dst, w, &column(m)[..dst.len()]);
    }
}

// Columns of the expansion at positive k0. Keep the (normally roundoff
// sized) interior residual E = (A0 P)_i too, so no exact solve is assumed.
struct Expansion {
    x: Columns,
    f: Columns,
    e: Columns,
    s0: Columns,
    ce: Columns,
    // Absolute Frobenius errors of the sparse products and projections.
    e_error: f64,
    f_error: f64,
    s0_error: f64,
    ce_error: f64,
}

impl Expansion {
    fn new(g: &Matrix, c: &Matrix, k0: f64, a: &Pencil, ws: &LdlWorkspace) -> Result<Self> {
        let b = g.dim() - a.m.dim();
        let mut x = Vec::new();
        let mut f = Vec::new();
        let mut e = Vec::new();
        let mut s0 = vec![vec![0.; b]; b];
        let mut ce = s0.clone();
        if let Some(ports) = &a.topology.open_ports {
            // Each column of P is exactly a component indicator, hence
            // G P = C P = 0. No division by a zero admittance is needed.
            for j in 0..b {
                x.push(
                    ports
                        .iter()
                        .map(|&port| -f64::from(port == Some(j)))
                        .collect::<Vec<_>>(),
                );
            }
            return Ok(Self {
                x,
                f: vec![vec![0.; ports.len()]; b],
                e: vec![vec![0.; ports.len()]; b],
                s0,
                ce,
                e_error: 0.,
                f_error: 0.,
                s0_error: 0.,
                ce_error: 0.,
            });
        }
        for j in 0..b {
            let rhs: Vec<_> = (b..g.dim())
                .map(|i| g.get(i, j) + k0 * c.get(i, j))
                .collect();
            let xj = a.solve_owned(ws, rhs)?;
            let mut p = vec![0.; g.dim()];
            p[j] = 1.;
            axpy(&mut p[b..], -1., &xj);
            let mut ap = g.product(&p);
            let cp = c.product(&p);
            axpy(&mut ap, k0, &cp);
            finite_solution(&ap)?;
            finite_solution(&cp)?;
            x.push(xj);
            for (i, xi) in x.iter().enumerate() {
                let s = ap[i] - dot(xi, &ap[b..]);
                let cap = cp[i] - dot(xi, &cp[b..]);
                s0[i][j] = s;
                s0[j][i] = s;
                ce[i][j] = cap;
                ce[j][i] = cap;
            }
            f.push(cp[b..].to_vec());
            e.push(ap[b..].to_vec());
        }
        let pn = (b as f64 + frobenius(&x).powi(2)).sqrt();
        let cn = row_bound(c);
        let an = row_bound(g) + k0 * cn;
        let work = width(g).max(width(c)) + 6;
        let projection = roundoff(work + g.dim()) * pn * pn;
        Ok(Self {
            x,
            f,
            e,
            s0,
            ce,
            e_error: roundoff(work) * an * pn,
            f_error: roundoff(work) * cn * pn,
            s0_error: projection * an,
            ce_error: projection * cn,
        })
    }

    // Form the high-frequency coefficient as another congruence. Direct
    // subtraction of nearly equal Ce and sum_j y_j y_jᵀ/tau_j can give
    // negative slopes on ports with no direct capacitance. Account for
    // the difference between the two evaluations in the certificate.
    fn limiting_capacitance(&self, c: &Matrix, modes: &[Mode]) -> Result<(Columns, f64)> {
        if modes.is_empty() {
            check_psd(self.ce.clone())?;
            return Ok((self.ce.clone(), 0.));
        }
        let b = self.x.len();
        let mut u = self.x.clone();
        let mut expected = self.ce.clone();
        for m in modes {
            for j in 0..b {
                let t = m.y_over_tau[j];
                axpy(&mut u[j], t, &m.v);
                axpy(&mut expected[j], -t, &m.y);
            }
        }
        let mut cinf = vec![vec![0.; b]; b];
        for (j, uj) in u.iter().enumerate() {
            let mut w = vec![0.; c.dim()];
            w[j] = 1.;
            axpy(&mut w[b..], -1., uj);
            let cw = c.product(&w);
            for (i, ui) in u[..=j].iter().enumerate() {
                let cap = cw[i] - dot(ui, &cw[b..]);
                cinf[i][j] = cap;
                cinf[j][i] = cap;
            }
        }
        check_psd(cinf.clone())?;
        for (row, cap) in expected.iter_mut().zip(&cinf) {
            axpy(row, -1., cap);
        }
        Ok((cinf, frobenius(&expected)))
    }
}

// For every d >= 0, S_J is the sum of S0, d C_inf, and the PSD
// rank-one terms d y_j y_jᵀ / (tau_j (1+d tau_j)). Check both endpoints
// of that decomposition once, even when truncation leaves no modes.
fn check_psd(mut h: Columns) -> Result<()> {
    // Test H + tol I on the scratch copy. A floating port can have a
    // rounded negative zero eigenvalue. Shifting before elimination also
    // checks its couplings, unlike dropping every small pivot and column.
    let scale = (0..h.len()).map(|i| h[i][i]).fold(0., f64::max);
    for (i, row) in h.iter_mut().enumerate() {
        row[i] += roundoff(64) * scale;
    }
    for k in 0..h.len() {
        let pivot = h[k][k];
        if !pivot.is_finite() || pivot < 0. {
            return Err(error("indefinite modal RC port matrix"));
        }
        for i in k + 1..h.len() {
            if pivot == 0. {
                if h[i][k] != 0. {
                    return Err(error("unresolved modal RC nullspace"));
                }
            } else {
                let t = h[i][k] / pivot;
                for j in k + 1..=i {
                    h[i][j] -= t * h[j][k];
                }
            }
        }
    }
    Ok(())
}

struct Certificate {
    mass: f64,
    leakage: Vec<f64>,
    base: f64,
    gram: f64,
    s0_error: f64,
    ce_error: f64,
}

impl Certificate {
    fn new(a: &Pencil, ws: &LdlWorkspace, p: &Expansion, modes: &[Mode]) -> Result<Self> {
        // R_J = Fᵀ M^-1 F - YᵀY. Bound its spectral norm by the maximum
        // absolute row sum. Also measure H = F - MVY directly: in exact
        // arithmetic Hᵀ M^-1 H = R_J, but cancellation or imperfect
        // M-orthogonality must never turn a negative remainder into a pass.
        let mut h = p.f.clone();
        let fnorm = frobenius(&p.f);
        let gamma = roundoff(modes.len() + 2);
        let mut h_error = p.f_error + gamma * fnorm;
        let mut gram = 0_f64;
        for (i, mode) in modes.iter().enumerate() {
            let mv = a.m.product(&mode.v);
            let vn = norm(&mode.v);
            h_error += (a.m_error * vn + gamma * norm(&mv)) * mode.y_norm;
            // Verify whitening independently of the Ritz residual. An
            // upper bound on ||Vᵀ M V||_2 also bounds ||Z||_M.
            let mut defect = 0.;
            for (j, (_, product)) in projections(modes, &mv).enumerate() {
                let expected = f64::from(i == j);
                defect += (product - expected).abs();
            }
            if !(defect.is_finite() && defect <= 1e-8) {
                return Err(error("lost modal RC metric orthogonality"));
            }
            gram = gram.max(1. + defect);
            for (col, &y) in h.iter_mut().zip(&mode.y) {
                axpy(col, -y, &mv);
            }
        }
        let mut mass = 0_f64;
        let mut base = 0_f64;
        let mut direct = 0_f64;
        for (i, fi) in p.f.iter().enumerate() {
            let mi = a.solve(ws, fi)?;
            let mut omitted = 0.;
            for (j, fj) in p.f.iter().enumerate() {
                let yy: f64 = modes.iter().map(|m| m.y[i] * m.y[j]).sum();
                omitted += (dot(fj, &mi) - yy).abs();
            }
            if !omitted.is_finite() {
                return Err(error("nonfinite modal RC omitted mass"));
            }
            mass = mass.max(omitted);
            direct = direct.hypot(a.dual_norm(ws, &h[i])?);
            base = base.hypot(a.dual_norm(ws, &p.e[i])?);
        }
        let amplification = a.inverse_bound.sqrt();
        base += amplification * p.e_error;
        mass = mass.max((direct + amplification * h_error).powi(2));
        // Include the rounding in both Vᵀ H and Y = Vᵀ F.
        let leakage_error = h_error + p.f_error + roundoff(a.m.dim() + 1) * (frobenius(&h) + fnorm);
        let leakage = modes
            .iter()
            .map(|mode| {
                h.iter()
                    .map(|col| dot(&mode.v, col).powi(2))
                    .sum::<f64>()
                    .sqrt()
                    + norm(&mode.v) * leakage_error
            })
            .collect();
        Ok(Self {
            mass,
            leakage,
            base,
            gram,
            s0_error: p.s0_error + roundoff(4) * frobenius(&p.s0),
            ce_error: p.ce_error + roundoff(modes.len() + 12) * frobenius(&p.ce),
        })
    }

    // W = (I + d Λ)^-1 Y, Z = V W, Q = F - Aii Z = H - d (CV-MVΛ) W.
    // For E=0 the exact admittance error is
    //     d² (Zᵀ Q + Qᵀ Aii^-1 Q).
    // Since Aii >= M, bound the two spectral norms by row-wise triangle
    // inequalities in the M and inverse-M norms. Squaring the *sum* keeps
    // the cross term between omitted mass and finite Ritz residuals.
    // For E != 0 use E+dQ instead of dQ and include the extra Eᵀ(dZ).
    fn bound(&self, d: f64, modes: &[Mode], gains: &[f64]) -> f64 {
        let mut z2 = 0.;
        let mut r = 0.;
        let mut cross = 0.;
        let mut arithmetic = self.s0_error + d * self.ce_error;
        for ((mode, &leak), &gain) in modes.iter().zip(&self.leakage).zip(gains) {
            let yn = mode.y_norm;
            let weight = gain * yn;
            z2 += weight * weight;
            r += weight * mode.residual;
            cross += weight * leak;
            arithmetic += roundoff(modes.len() + 12) * (d * yn + weight) * (yn / mode.tau);
        }
        let z = (self.gram * z2).sqrt();
        arithmetic
            + d * cross
            + z * (2. * self.base + d * r)
            + (self.base + d * (self.mass.sqrt() + r)).powi(2)
    }
}

impl Mode {
    // d/(1+d tau) without forming d² or overflowing d tau.
    fn gain(&self, d: f64) -> f64 {
        if d > 1. {
            1. / (d.recip() + self.tau)
        } else {
            d / (1. + d * self.tau)
        }
    }
}

/// A modal approximation of a fixed symmetric RC partition.
pub struct ModalRc {
    k0: f64,
    a: Pencil,
    p: Expansion,
    cinf: Columns,
    modes: Vec<Mode>,
    cert: Certificate,
}

/// Sample grid and absolute limits for a modal port audit. Times in seconds,
/// impedance in ohms, step errors in amperes for independent one-volt steps.
#[derive(Clone, Copy, Debug)]
pub struct ModalRomCertSpec<'a> {
    pub frequencies_hz: &'a [f64],
    pub z0: f64,
    pub passivity_tol: f64,
    pub dt: f64,
    pub steps: usize,
    pub peak_tol: f64,
    pub rmse_tol: f64,
    /// Frequency workers. The full reference always uses a fixed serial order.
    pub workers: usize,
}

impl PassiveSchur {
    /// Configure an opt-in certificate for the model returned by `modal_rc`.
    pub fn modal_rom_cert_spec(hz: &[f64], dt: f64, steps: usize) -> ModalRomCertSpec<'_> {
        ModalRomCertSpec {
            frequencies_hz: hz,
            z0: 50.,
            passivity_tol: 1e-12,
            dt,
            steps,
            peak_tol: 1e-6,
            rmse_tol: 1e-6,
            workers: 1,
        }
    }
}

/// Extrema over all poles and grid points. Step statistics include every
/// ordered input/output pair at samples dt through steps * dt.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ModalRomCertReport {
    pub min_dc_eigenvalue: f64,
    pub rightmost_pole: f64,
    pub min_hermitian_eigenvalue: f64,
    pub max_sigma: f64,
    pub peak_error: f64,
    pub rmse: f64,
}

/// One (driver node, receiver node, Thevenin ohms) per DC-isolated wire.
/// Independent 1 V steps at t=0, all other sources held at zero.
#[derive(Clone, Copy, Debug)]
pub struct CoupledPexPencilSpec<'a> {
    pub ports: &'a [(usize, usize, f64)],
    pub dt: f64,
    pub steps: usize,
    pub blocks: usize,
    pub workers: usize,
}

/// G_r includes the source terminations. Columns of V lift reduced
/// voltages to physical nodes and Vᵀ projects injected currents.
/// Tables are `[drive][receiver]`, with interpolated t50 (seconds) on the
/// diagonal and signed samples of largest magnitude (volts) off the diagonal.
#[derive(Debug)]
pub struct CoupledPexCertReport {
    pub g_r: Matrix,
    pub c_r: Matrix,
    pub basis: Columns,
    pub reference: Columns,
    pub reduced: Columns,
    pub reduction_ratio: f64,
    pub max_delay_error: f64,
    pub max_peak_error: f64,
}

impl PassiveSchur {
    /// Configure a zero-history backward Euler comparison on a common grid.
    pub fn coupled_pex_pencil_spec(
        ports: &[(usize, usize, f64)],
        dt: f64,
        steps: usize,
        blocks: usize,
    ) -> CoupledPexPencilSpec<'_> {
        CoupledPexPencilSpec {
            ports,
            dt,
            steps,
            blocks,
            workers: 1,
        }
    }
}

impl CoupledPexPencilSpec<'_> {
    fn measure(
        &self,
        drive: usize,
        mut step: impl FnMut(&mut [f64]) -> Result<()>,
    ) -> Result<Vec<f64>> {
        let mut v = vec![0.; self.ports.len()];
        let mut metrics = v.clone();
        for t in 0..self.steps {
            let prev = v[drive];
            step(&mut v)?;
            finite_solution(&v)?;
            for (i, &x) in v.iter().enumerate() {
                if i == drive {
                    if metrics[i] == 0. && x >= 0.5 {
                        metrics[i] = self.dt * (t as f64 + (0.5 - prev) / (x - prev));
                    }
                } else if x.abs() >= metrics[i].abs() {
                    if t + 1 == self.steps {
                        return Err(error("unresolved PEX victim peak"));
                    }
                    metrics[i] = x;
                }
            }
        }
        if !metrics[drive].is_normal() {
            return Err(error("missing PEX half-rail crossing"));
        }
        Ok(metrics)
    }

    /// Branches are (i,j,ohms) and (i,j,farads), nodes 0..n, j=n for ground
    /// capacitors. Require SPD terminated G and C and at least 10× reduction.
    /// Relative limits apply per grid measurement (0.5% delay, 1% peak).
    pub fn certify(
        &self,
        n: usize,
        resistors: &[(usize, usize, f64)],
        capacitors: &[(usize, usize, f64)],
    ) -> Result<CoupledPexCertReport> {
        use crate::circuit::{contact, Node, GROUND};
        use crate::linear::{amg_pcg::Cholesky, parallel_indexed_jobs};
        let p = self.ports.len();
        let k = self.dt.recip();
        let rank = p.saturating_mul(self.blocks);
        let dense_bytes = n.checked_mul(n).and_then(|v| v.checked_mul(8));
        if !(2..=crate::passive::MAX_PORTS / 2).contains(&p)
            || n < 256
            || self.workers == 0
            || !(2..=1_000_000).contains(&self.steps)
            || !(k > 0. && k.is_normal() && (self.dt * self.steps as f64).is_finite())
            || !(1..=MAX_ORDER).contains(&rank)
            || dense_bytes.is_none_or(|bytes| bytes > CACHE_BYTES)
            || n.saturating_mul(8 * rank * size_of::<f64>()) > CACHE_BYTES
        {
            return Err(error("invalid coupled PEX dimensions or grid"));
        }
        let mut dc = Components::new(n);
        let (mut g, mut c) = (Matrix::new(n), Matrix::new(n));
        let valid_r = |r: f64| r > 0. && r.is_finite() && r.recip().is_finite();
        for &(i, j, ohms) in resistors {
            if i >= n || j >= n || i == j || !valid_r(ohms) {
                return Err(error("invalid PEX resistor"));
            }
            dc.join(i, j);
            contact(&mut g, Node(i), Node(j), ohms.recip(), true);
        }
        for &(i, j, cap) in capacitors {
            if i >= n || j > n || i == j || !(cap >= 0. && (cap * k).is_finite()) {
                return Err(error("invalid PEX capacitor"));
            }
            let other = if j == n { GROUND } else { Node(j) };
            contact(&mut c, Node(i), other, cap, true);
        }
        let mut sources = vec![vec![0.; n]; p];
        let mut driven = vec![false; n];
        for (&(tx, rx, r), b) in self.ports.iter().zip(&mut sources) {
            let valid = tx < n && rx < n && tx != rx && valid_r(r);
            if !valid || dc.root(tx) != dc.root(rx) || driven[dc.root(tx)] {
                return Err(error("invalid coupled PEX port"));
            }
            driven[dc.root(tx)] = true;
            b[tx] = r.recip();
            g.add(tx, tx, b[tx]);
        }
        if (0..n).any(|i| !driven[dc.root(i)]) {
            return Err(error("floating PEX wire"));
        }
        if (0..n).any(|i| !(g.get(i, i) + k * c.get(i, i)).is_finite()) {
            return Err(error("overflowing PEX diagonal"));
        }
        // Keep every node in the full BE solve. Reuse its union sparsity
        // to require positive LDLᵀ pivots separately for G and C.
        let (a, ws) = Pencil::new(&g, &c, 0, k)?;
        if !a.topology.islands.is_empty() {
            return Err(error("unresolved PEX ground"));
        }
        let mut gv = Vec::with_capacity(a.m.nnz());
        for i in 0..n {
            gv.extend(a.m.row(i).iter().map(|&(j, _)| g.get(i, j)));
        }
        let mut check = LdlWorkspace::new(&a.plan);
        for values in [&gv, &a.capacitance] {
            a.plan
                .factor_into(values, &mut check)
                .map_err(|_| error("non-SPD PEX pencil"))?;
        }
        let mut shifts = zolotarev(k / self.steps as f64..=k, self.blocks)?;
        // Match DC before covering the transient band.
        *shifts
            .first_mut()
            .ok_or_else(|| error("missing PEX shift"))? = 0.;
        let v = Basis::krylov(&a, k, &shifts, &sources)?.q;
        let r = v.len();
        if r == 0 || 10 * r > n {
            return Err(error("insufficient PEX reduction"));
        }
        let chol =
            |h: &Matrix| Cholesky::factor(h).map_err(|_| error("non-SPD reduced PEX pencil"));
        let project = |h: &Matrix| -> Result<Matrix> {
            let mut hr = Matrix::new(r);
            for (i, q) in v.iter().enumerate() {
                let hq = h.product(q);
                for (j, u) in v[..=i].iter().enumerate() {
                    let value = dot(u, &hq);
                    hr.add(i, j, value);
                    if j != i {
                        hr.add(j, i, value);
                    }
                }
            }
            chol(&hr)?;
            Ok(hr)
        };
        let g_r = project(&g)?;
        let c_r = project(&c)?;
        let mut be = g_r.clone();
        be.add_scaled(&c_r, k);
        let factor = chol(&be)?;
        let mut reference = vec![Vec::new(); p];
        let mut reduced = reference.clone();
        let jobs = reference.iter_mut().zip(&mut reduced);
        parallel_indexed_jobs(jobs, self.workers, |d, (full, rom)| {
            let mut x = vec![0.; n];
            *full = self.measure(d, |out| {
                let mut rhs = sources[d].clone();
                axpy(&mut rhs, k, &c.product(&x));
                x = a.solve_owned(&ws, rhs)?;
                for (y, &(_, rx, _)) in out.iter_mut().zip(self.ports) {
                    *y = x[rx];
                }
                Ok(())
            })?;
            let b: Vec<_> = v.iter().map(|q| dot(q, &sources[d])).collect();
            let mut u = vec![0.; r];
            *rom = self.measure(d, |out| {
                let mut rhs = b.clone();
                axpy(&mut rhs, k, &c_r.product(&u));
                factor.solve(&rhs, &mut u);
                finite_solution(&u)?;
                for (y, &(_, rx, _)) in out.iter_mut().zip(self.ports) {
                    *y = v.iter().zip(&u).map(|(q, w)| q[rx] * w).sum();
                }
                Ok(())
            })?;
            Ok(())
        })?;
        let (mut delay, mut peak) = (0_f64, 0_f64);
        for (d, (full, rom)) in reference.iter().zip(&reduced).enumerate() {
            for (i, (x, y)) in full.iter().zip(rom).enumerate() {
                let err = ((y - x) / x).abs();
                finite_solution(&[err])?;
                if d == i {
                    delay = delay.max(err);
                } else {
                    peak = peak.max(err);
                }
            }
        }
        if delay > 0.005 || peak > 0.01 {
            return Err(error(format!(
                "PEX delay error {delay:e}, peak error {peak:e}"
            )));
        }
        Ok(CoupledPexCertReport {
            g_r,
            c_r,
            basis: v,
            reference,
            reduced,
            reduction_ratio: n as f64 / r as f64,
            max_delay_error: delay,
            max_peak_error: peak,
        })
    }
}

pub(super) fn min_eigenvalue(mut a: Columns) -> Result<f64> {
    let mut least = f64::INFINITY;
    if a.iter().any(|row| !all_finite(row)) || symmetric_jacobi(&mut a).is_none() {
        return Err(error("unresolved modal port spectrum"));
    }
    for (i, row) in a.iter().enumerate() {
        finite_solution(row)?;
        least = least.min(row[i]);
    }
    Ok(least)
}

impl ModalRc {
    /// Audit the physical admittance, including s = 0 outside the shift band.
    /// Compare zero-history backward Euler currents against a fresh full RC
    /// solve on the same grid. The bounds apply to these discrete samples.
    pub fn certify_modal_rom_passivity_and_step(
        &self,
        g: &Matrix,
        c: &Matrix,
        spec: &ModalRomCertSpec<'_>,
    ) -> Result<ModalRomCertReport> {
        let p = self.p.x.len();
        let k = spec.dt.recip();
        let samples = spec.steps as f64 * p as f64 * p as f64;
        let limits = [spec.passivity_tol, spec.peak_tol, spec.rmse_tol];
        let symmetric = |a: &Columns| {
            a.len() == p
                && a.iter().all(|r| r.len() == p && all_finite(r))
                && (0..p).all(|i| (0..i).all(|j| a[i][j] == a[j][i]))
        };
        if !(1..=crate::passive::MAX_PORTS).contains(&p)
            || g.dim() != c.dim()
            || g.dim() != p + self.a.m.dim()
            || !(1..=MAX_ORDER).contains(&self.modes.len())
            || !symmetric(&self.p.s0)
            || !symmetric(&self.cinf)
            || !(self.k0 > 0. && self.k0.is_finite() && k > 0. && k.is_finite())
            || !(1. ..=2_f64.powi(53)).contains(&samples)
            || !(spec.dt * spec.steps as f64).is_finite()
            || spec.workers == 0
            || spec.frequencies_hz.is_empty()
            || !(spec.z0.is_finite() && spec.z0 > 0.)
            || limits.iter().any(|&v| !v.is_finite() || v < 0.)
        {
            return Err(error("invalid modal ROM or certificate request"));
        }
        topology(g, c, p)?;
        // Undo the shift d = s - k0. For a = 1 - k0 tau, r = a/tau,
        // u = y/(tau sqrt(a)), Y(s) = Gdc + s Cinf + sum uuᵀ s/(s+r).
        let mut dc = self.p.s0.clone();
        for (row, cap) in dc.iter_mut().zip(&self.cinf) {
            axpy(row, -self.k0, cap);
        }
        let mut modes = Vec::new();
        let mut rightmost_pole = f64::NEG_INFINITY;
        for m in &self.modes {
            let a = (-self.k0).mul_add(m.tau, 1.);
            let rate = a / m.tau;
            if !(rate > 0. && rate.is_finite() && m.tau.recip() > self.k0)
                || !(spec.dt * rate).is_finite()
                || !all_finite(&m.v)
                || !all_finite(&m.y)
                || !all_finite(&[m.y_norm, m.residual])
                || m.y.len() != p
                || m.y_over_tau.len() != p
                || m.y.iter().zip(&m.y_over_tau).any(|(&y, &v)| y / m.tau != v)
            {
                return Err(error("unstable or invalid modal ROM pole or residue"));
            }
            rightmost_pole = rightmost_pole.max(-rate);
            let u: Vec<_> = m.y_over_tau.iter().map(|v| v / a.sqrt()).collect();
            for i in 0..p {
                for j in 0..p {
                    dc[i][j] -= (self.k0 * m.tau) * (u[i] * u[j]);
                }
            }
            modes.push((rate, u));
        }
        let min_dc_eigenvalue = min_eigenvalue(dc.clone())?;
        if min_dc_eigenvalue < 0. || min_eigenvalue(self.cinf.clone())? < 0. {
            return Err(error("indefinite modal DC or capacitance matrix"));
        }
        let (min_hermitian_eigenvalue, max_sigma) =
            super::rom_export::modal_sweep(&dc, &self.cinf, &modes, spec)?;

        let mut full = PassiveSchur::new(g.clone(), c.clone(), p, 1)?;
        let (mut peak_error, mut l2) = (0_f64, 0_f64);
        for drive in 0..p {
            let mut x = vec![0.; g.dim()];
            x[drive] = 1.;
            let mut history = vec![0.; g.dim()];
            let mut state = vec![1.; modes.len()];
            for step in 0..spec.steps {
                let (xb, xi) = x.split_at_mut(p);
                full.expand_passive_internal_into(k, xb, &history[p..], xi)?;
                let mut next = c.product(&x);
                for q in &mut next {
                    *q *= k;
                }
                finite_solution(&next)?;
                // BE maps each exponential to (1 + dt r)^-n. The direct
                // capacitance contributes only on the first voltage edge.
                let mut current = dc[drive].clone();
                if step == 0 {
                    axpy(&mut current, k, &self.cinf[drive]);
                }
                for ((rate, u), weight) in modes.iter().zip(&mut state) {
                    *weight /= 1. + spec.dt * rate;
                    axpy(&mut current, *weight * u[drive], u);
                }
                for i in 0..p {
                    let reference = g.boundary_product(i, &x) + (next[i] - history[i]);
                    let delta = current[i] - reference;
                    finite_solution(&[delta])?;
                    peak_error = peak_error.max(delta.abs());
                    l2 = l2.hypot(delta);
                }
                history = next;
            }
        }
        let rmse = l2 / samples.sqrt();
        if !(peak_error <= spec.peak_tol && rmse <= spec.rmse_tol) {
            return Err(error("modal ROM step response exceeds tolerance"));
        }
        Ok(ModalRomCertReport {
            min_dc_eigenvalue,
            rightmost_pole,
            min_hermitian_eigenvalue,
            max_sigma,
            peak_error,
            rmse,
        })
    }
}

impl PassiveSchur {
    /// Build a macro explicitly. The default transient plans use exact Schur.
    /// The order is the number of Zolotarev shifts, each with a block of
    /// boundary RHSs. A successful build alone does not certify any step.
    pub fn modal_rc(
        g: &Matrix,
        c: &Matrix,
        boundary: usize,
        k0: f64,
        band: RangeInclusive<f64>,
        order: usize,
    ) -> Result<ModalRc> {
        if g.dim() != c.dim()
            || !(1..g.dim()).contains(&boundary)
            || !(k0 > 0. && k0 <= *band.start())
        {
            return Err(error("invalid modal RC partition or expansion coefficient"));
        }
        let shifts = zolotarev(band, order)?;
        let n = g.dim() - boundary;
        let rank = order.saturating_mul(boundary).min(n);
        // Bound both the cubic Jacobi problem and the tall dense work
        // arrays before allocation. The interior itself stays sparse.
        if boundary > MAX_ORDER
            || rank > MAX_ORDER
            || n.saturating_mul(4 * (boundary + rank) * size_of::<f64>()) > CACHE_BYTES
        {
            return Err(error("modal RC basis exceeds budget"));
        }
        let (a, ws) = Pencil::new(g, c, boundary, k0)?;
        let p = Expansion::new(g, c, k0, &a, &ws)?;
        let basis = Basis::krylov(&a, k0, &shifts, &p.f)?;
        let modes = basis.ritz(&a, &ws, &p.f, k0)?;
        check_psd(p.s0.clone())?;
        let (cinf, discrepancy) = p.limiting_capacitance(c, &modes)?;
        let mut cert = Certificate::new(&a, &ws, &p, &modes)?;
        cert.ce_error += discrepancy;
        Ok(ModalRc {
            k0,
            a,
            p,
            cinf,
            modes,
            cert,
        })
    }
}

/// A certified port matrix at one coefficient. The relative bound applies
/// to the admittance, not to an arbitrary interior history or its solution.
pub struct ModalStep<'a> {
    pub admittance: Matrix,
    pub theta: f64,
    model: &'a ModalRc,
    d: f64,
    gains: Vec<f64>,
    exact: Option<LdlWorkspace>,
}

#[derive(Clone, Copy, Debug)]
pub(in crate::circuit) struct ModalOptions {
    pub k0: f64,
    pub high: f64,
    pub order: usize,
    pub tolerance: f64,
}

/// One fixed projection per Newton partition. The exact assembler remains
/// available for every k. Only the admittance decision may depend on k alone.
pub(in crate::circuit) struct ModalPassiveBlock {
    model: ModalRc,
    tolerance: f64,
    active_k: Option<u64>,
    cached: Option<(u64, Matrix)>,
    gains: Vec<f64>,
    projections: Vec<f64>,
    audits: u64,
    worst_eta: f64,
    worst_theta: f64,
    declined: u64,
}

impl ModalPassiveBlock {
    pub(in crate::circuit) fn new(
        g: &Matrix,
        c: &Matrix,
        boundary: usize,
        options: ModalOptions,
    ) -> Result<Self> {
        let ModalOptions {
            k0,
            high,
            order,
            tolerance,
        } = options;
        let model = PassiveSchur::modal_rc(g, c, boundary, k0, k0..=high, order)?;
        Ok(Self {
            projections: Vec::with_capacity(model.mode_count()),
            model,
            tolerance,
            active_k: None,
            cached: None,
            gains: Vec::new(),
            audits: 0,
            worst_eta: 0.,
            worst_theta: 0.,
            declined: 0,
        })
    }

    pub(in crate::circuit) fn active(&self) -> bool {
        self.active_k.is_some()
    }

    // Reproject the actual integrator history even on a stage cache hit.
    // A declined certificate leaves the original sources intact for Schur.
    pub(super) fn reduce(&mut self, k: f64, bb: &mut [f64], bi: &[f64]) -> Result<Option<Matrix>> {
        // Never expose a previous or partial projection after a failed retry.
        let key = k.to_bits();
        let repeat = self.active_k.take() == Some(key);
        let h = if let Some((_, h)) = self.cached.as_ref().filter(|(last, _)| *last == key) {
            h.clone()
        } else {
            self.cached = None;
            let Ok((mut h, theta)) = self.model.stamp(k, self.tolerance, &mut self.gains) else {
                self.declined += 1;
                return Ok(None);
            };
            self.worst_theta = self.worst_theta.max(theta);
            // One group of modes costs less to restamp than to pack and
            // clone. Cache these small blocks only on repeated chords.
            if self.model.mode_count() > 4 || repeat {
                h.freeze();
                self.cached = Some((key, h.clone()));
            }
            h
        };
        self.projections.clear();
        let d = k - self.model.k0;
        self.model.project_rhs(bb, bi, &self.gains, |mode, v| {
            self.projections.push(v / (1. + d * mode.tau));
        })?;
        self.active_k = Some(key);
        Ok(Some(h))
    }

    // Reuse (I+dΛ)^-1 Vᵀ b_i, including on a second endpoint probe.
    pub(super) fn expand(&self, k: f64, xb: &[f64], xi: &mut [f64]) -> Result<()> {
        if self.active_k != Some(k.to_bits()) {
            return Err(error("stale modal RC stage"));
        }
        if xb.len() != self.model.p.x.len() || xi.len() != self.model.a.m.dim() || !all_finite(xb) {
            return Err(error("invalid modal RC vectors"));
        }
        xi.fill(0.);
        let weight = |i: usize, m: &Mode| self.projections[i] - self.gains[i] * dot(&m.y, xb);
        add_modes(xi, &self.model.modes, |m| &m.v, weight);
        for (&v, x) in xb.iter().zip(&self.model.p.x) {
            axpy(xi, -v, x);
        }
        finite_solution(xi)
    }

    // The port bound does not certify arbitrary histories. Test *every*
    // expanded candidate against the original unprojected KCL before
    // sampling devices or publishing an endpoint, including retries.
    pub(in crate::circuit) fn audit(
        &mut self,
        rows: &[usize],
        g: &Matrix,
        c: &Matrix,
        k: f64,
        x: &[f64],
        history: &[f64],
    ) -> Result<()> {
        for &i in rows {
            let row = g
                .row(i)
                .iter()
                .copied()
                .chain(c.row(i).iter().map(|&(j, v)| (j, k * v)));
            let (r, scale, _) = crate::linear::compensated_row(row, x, history[i]);
            if !r.is_finite() || !scale.is_finite() || r.abs() > RESIDUAL_TAU * scale {
                return Err(error("modal RC interior KCL audit failed"));
            }
            if scale > 0. {
                self.worst_eta = self.worst_eta.max(r.abs() / scale);
            }
        }
        self.audits += 1;
        Ok(())
    }
}

impl ModalRc {
    /// Number of retained, converged generalized eigenvectors.
    pub fn mode_count(&self) -> usize {
        self.modes.len()
    }

    fn stamp(&self, k: f64, tolerance: f64, gains: &mut Vec<f64>) -> Result<(Matrix, f64)> {
        if !(k.is_finite() && k >= self.k0 && tolerance.is_finite() && tolerance >= 0.) {
            return Err(error("invalid modal RC coefficient or tolerance"));
        }
        let b = self.p.x.len();
        let d = k - self.k0;
        // S0 + d Ce - d² Yᵀ (I+dΛ)^-1 Y in the positive decomposition
        // checked at build time. Form each lower triangle entry only once.
        // Use the spare end of the gain buffer for a single port row.
        gains.resize(self.mode_count() + b, 0.);
        let (weights, values) = gains.split_at_mut(self.mode_count());
        for (v, m) in weights.iter_mut().zip(&self.modes) {
            *v = m.gain(d);
        }
        let mut h = Matrix::new(b);
        let mut scale = 0_f64;
        for (i, base) in self.p.s0.iter().enumerate() {
            let row = &mut values[..=i];
            row.copy_from_slice(&base[..=i]);
            axpy(row, d, &self.cinf[i][..=i]);
            let weight = |j: usize, m: &Mode| weights[j] * m.y_over_tau[i];
            add_modes(row, &self.modes, |m| &m.y, weight);
            for (j, &value) in row.iter().enumerate() {
                if !value.is_finite() {
                    return Err(error("nonfinite modal RC admittance"));
                }
                h.add(i, j, value);
                if i != j {
                    h.add(j, i, value);
                }
                scale = scale.max(value.abs());
            }
        }
        // max |S_J[i,j]| <= ||S_J||_2 <= ||S||_2 + bound.
        let bound = self.cert.bound(d, &self.modes, weights);
        gains.truncate(self.mode_count());
        let theta = if bound == 0. {
            0.
        } else {
            bound / (scale - bound)
        };
        if !(theta.is_finite() && theta >= 0. && theta <= tolerance) {
            return Err(error("modal RC admittance certificate failed"));
        }
        Ok((h, theta))
    }

    /// Enforce a spectral-norm relative error limit against the *unknown*
    /// full Schur complement. A failed gate requires a full solve.
    pub fn step(&self, k: f64, tolerance: f64) -> Result<ModalStep<'_>> {
        let mut gains = Vec::new();
        let (h, theta) = self.stamp(k, tolerance, &mut gains)?;
        Ok(ModalStep {
            admittance: h,
            theta,
            model: self,
            d: k - self.k0,
            gains,
            exact: None,
        })
    }

    fn check(&self, boundary: &[f64], bi: &[f64]) -> Result<()> {
        if boundary.len() != self.p.x.len()
            || bi.len() != self.a.m.dim()
            || !all_finite(boundary)
            || !all_finite(bi)
        {
            return Err(error("invalid modal RC vectors"));
        }
        for island in &self.a.topology.islands {
            if island.iter().map(|&i| bi[i]).sum::<f64>() != 0. {
                return Err(error("unbalanced floating island source"));
            }
        }
        Ok(())
    }

    fn reduce_ports(&self, br: &mut [f64], bi: &[f64]) -> Result<()> {
        self.check(br, bi)?;
        for (v, x) in br.iter_mut().zip(&self.p.x) {
            *v -= dot(x, bi);
        }
        Ok(())
    }

    fn project_rhs(
        &self,
        br: &mut [f64],
        bi: &[f64],
        gains: &[f64],
        mut save: impl FnMut(&Mode, f64),
    ) -> Result<()> {
        self.reduce_ports(br, bi)?;
        for ((mode, projection), &gain) in projections(&self.modes, bi).zip(gains) {
            save(mode, projection);
            axpy(br, -gain * projection, &mode.y);
        }
        finite_solution(br)
    }
}

impl ModalStep<'_> {
    /// A projected history cannot represent a source in an omitted mode.
    /// Opt in to one full sparse factor at this k for exact reductions and
    /// reconstructions of arbitrary histories (including isolated islands).
    pub fn with_exact_history(mut self) -> Result<Self> {
        let mut ws = LdlWorkspace::new(&self.model.a.plan);
        self.model.a.factor(self.d, &mut ws)?;
        self.exact = Some(ws);
        Ok(self)
    }

    // Apply the projected inverse V(I+dΛ)^-1 Vᵀ or the exact inverse on
    // the same gauge-fixed coordinates used by the expansion.
    fn inverse(&self, mut rhs: Vec<f64>) -> Result<Vec<f64>> {
        if let Some(ws) = &self.exact {
            for island in &self.model.a.topology.islands {
                rhs[island[0]] = 0.;
            }
            return self.model.a.solve_owned(ws, rhs);
        }
        // Finish reading the source before reusing its storage for x.
        let mut weights = [0.; MAX_ORDER];
        for (w, (mode, projection)) in weights.iter_mut().zip(projections(&self.model.modes, &rhs))
        {
            *w = projection / (1. + self.d * mode.tau);
        }
        rhs.fill(0.);
        add_modes(&mut rhs, &self.model.modes, |m| &m.v, |j, _| weights[j]);
        Ok(rhs)
    }

    /// b_r = b_b - Xᵀ b_i - d Yᵀ (I+dΛ)^-1 Vᵀ b_i.
    pub fn reduce_rhs(&self, bb: &[f64], bi: &[f64]) -> Result<Vec<f64>> {
        let mut br = bb.to_vec();
        if self.exact.is_some() {
            self.model.reduce_ports(&mut br, bi)?;
            let p = &self.model.p;
            let u = self.inverse(bi.to_vec())?;
            for (j, v) in br.iter_mut().enumerate() {
                *v -= self.d * dot(&p.f[j], &u) + dot(&p.e[j], &u);
            }
            finite_solution(&br)?;
        } else {
            self.model
                .project_rhs(&mut br, bi, &self.gains, |_, _| {})?;
        }
        Ok(br)
    }

    /// x_i = -X x_b + V (I+dΛ)^-1 (Vᵀ b_i - d Y x_b).
    pub fn expand(&self, xb: &[f64], bi: &[f64]) -> Result<Vec<f64>> {
        self.model.check(xb, bi)?;
        let p = &self.model.p;
        let mut rhs = bi.to_vec();
        for (j, &v) in xb.iter().enumerate() {
            axpy(&mut rhs, -self.d * v, &p.f[j]);
            if self.exact.is_some() {
                axpy(&mut rhs, -v, &p.e[j]);
            }
        }
        let mut xi = self.inverse(rhs)?;
        for (&v, x) in xb.iter().zip(&p.x) {
            axpy(&mut xi, -v, x);
        }
        finite_solution(&xi)?;
        Ok(xi)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::{solve, Backend};
    use std::time::{Duration, Instant};

    fn branch(a: &mut Matrix, i: usize, j: usize, value: f64) {
        a.add(i, i, value);
        a.add(j, j, value);
        a.add(i, j, -value);
        a.add(j, i, -value);
    }

    const N: usize = 8 * 82;
    type Parts = Vec<(usize, usize, f64)>;

    fn coupled_bus() -> (Parts, Parts, Parts) {
        let (mut ports, mut rs, mut cs) = (vec![], vec![], vec![]);
        for i in 0..N {
            if i % 82 == 0 {
                ports.push((i, i + 81, 35. + (i / 82) as f64));
            } else {
                rs.push((i - 1, i, 2.));
            }
            cs.push((i, N, 1e-15));
            if i >= 82 {
                cs.push((i - 82, i, 0.6e-15));
            }
        }
        (ports, rs, cs)
    }

    #[test]
    fn coupled_pex_congruence_delay_peaks_and_worker_bits() -> Result<()> {
        let (ports, rs, cs) = coupled_bus();
        let mut spec = PassiveSchur::coupled_pex_pencil_spec(&ports, 0.25e-12, 512, 8);
        let mut first = None;
        for workers in [1, 4, 8] {
            spec.workers = workers;
            let m = spec.certify(N, &rs, &cs)?;
            let (delay, peak) = (m.max_delay_error, m.max_peak_error);
            let r = m.basis.len();
            assert!(N - 2 * ports.len() >= 256 && 10 * r <= N);
            assert!(m.reduction_ratio >= 10. && delay < 0.005 && peak < 0.01);
            // Independent segment-major banded Cholesky reference.
            assert!((m.reference[0][0] / 1.0753639730651455e-11 - 1.).abs() < 1e-10);
            assert!((m.reference[0][1] - 0.1484300436948878).abs() < 1e-10);
            // Compare both projected forms with individual branch energies.
            let u: Vec<_> = (1..=r).map(|j| j as f64).collect();
            let mut x = vec![0.; N + 1];
            for (q, &w) in m.basis.iter().zip(&u) {
                axpy(&mut x[..N], w, q);
            }
            let mut g: f64 = ports.iter().map(|&(i, _, r)| x[i].powi(2) / r).sum();
            g += rs
                .iter()
                .map(|&(i, j, r)| (x[i] - x[j]).powi(2) / r)
                .sum::<f64>();
            let c: f64 = cs.iter().map(|&(i, j, c)| c * (x[i] - x[j]).powi(2)).sum();
            assert!((dot(&u, &m.g_r.product(&u)) / g - 1.).abs() < 1e-12);
            assert!((dot(&u, &m.c_r.product(&u)) / c - 1.).abs() < 1e-12);
            let mut bits = vec![delay.to_bits(), peak.to_bits(), m.reduction_ratio.to_bits()];
            for h in [&m.g_r, &m.c_r] {
                assert!(crate::linear::amg_pcg::Cholesky::factor(h).is_ok());
                for i in 0..h.dim() {
                    bits.extend((0..h.dim()).map(|j| h.get(i, j).to_bits()));
                }
            }
            for cols in [&m.basis, &m.reference, &m.reduced] {
                bits.extend(cols.iter().flatten().map(|x| x.to_bits()));
            }
            assert!(bits == *first.get_or_insert_with(|| bits.clone()));
        }
        Ok(())
    }

    #[test]
    fn coupled_pex_keeps_victim_peak_polarity() -> Result<()> {
        let spec = PassiveSchur::coupled_pex_pencil_spec(&[(0, 1, 1.), (2, 3, 1.)], 1., 3, 1);
        let mut bump = -0.25;
        let metrics = spec.measure(0, |v| {
            v.copy_from_slice(&[1., bump]);
            bump *= -0.5;
            Ok(())
        })?;
        assert_eq!(metrics[1], -0.25);
        Ok(())
    }

    #[test]
    fn coupled_pex_rejects_bad_parts_ports_and_pencils() {
        let (mut ports, mut rs, mut cs) = coupled_bus();
        let mut spec = PassiveSchur::coupled_pex_pencil_spec(&ports, 0.25e-12, 512, 8);
        let reject =
            |r: Result<CoupledPexCertReport>, msg: &str| assert_eq!(r.unwrap_err(), error(msg));
        let grid = "invalid coupled PEX dimensions or grid";
        for n in [(CACHE_BYTES / 8).isqrt() + 1, usize::MAX] {
            reject(spec.certify(n, &[], &[]), grid);
        }
        let tiny_dt = CoupledPexPencilSpec { dt: 1e-320, ..spec };
        reject(tiny_dt.certify(N, &rs, &cs), grid);
        reject(spec.certify(N, &rs, &[]), "non-SPD PEX pencil");
        reject(
            spec.certify(N, &rs, &[(0, N, 3e295); 2]),
            "overflowing PEX diagonal",
        );
        for x in [-1e-18, f64::NAN, f64::INFINITY, f64::MAX] {
            cs.push((0, 82, x));
            reject(spec.certify(N, &rs, &cs), "invalid PEX capacitor");
            cs.pop();
        }
        for x in [-1e-18, f64::NAN, f64::INFINITY, 1e-320] {
            rs.push((0, 1, x));
            reject(spec.certify(N, &rs, &cs), "invalid PEX resistor");
            rs.pop();
        }
        spec.blocks = 1;
        let err = spec.certify(N, &rs, &cs).unwrap_err();
        assert!(err.to_string().starts_with("PEX delay error "), "{err}");
        spec.blocks = 9;
        reject(spec.certify(N, &rs, &cs), "insufficient PEX reduction");
        spec.blocks = usize::MAX;
        reject(spec.certify(N, &rs, &cs), grid);
        for bad in [(0, N, 35.), (0, 81, 1e-320)] {
            ports[0] = bad;
            let invalid = PassiveSchur::coupled_pex_pencil_spec(&ports, 0.25e-12, 512, 8);
            reject(invalid.certify(N, &rs, &cs), "invalid coupled PEX port");
        }
    }

    #[test]
    fn modal_rom_cert_mesh_is_bit_exact() -> Result<()> {
        // Two strip contacts on an 8x8 mesh excite only longitudinal modes.
        let mut g = Matrix::new(66);
        let mut c = Matrix::new(66);
        for j in 0..64 {
            let i = j + 2;
            g.add(i, i, 0.0625);
            c.add(i, i, 0.125);
            for (stride, live) in [(1, j % 8 != 0), (8, j >= 8)] {
                if live {
                    branch(&mut g, i, i - stride, 1.);
                    branch(&mut c, i, i - stride, 0.03125);
                }
            }
            if matches!(j % 8, 0 | 7) {
                branch(&mut g, i, j % 8 / 7, 0.5);
                branch(&mut c, i, j % 8 / 7, 0.0625);
            }
        }
        let rom = PassiveSchur::modal_rc(&g, &c, 2, 0.25, 0.25..=16., 4)?;
        assert_eq!(rom.mode_count(), 8);
        let hz = [0., 0.001, 0.01, 0.1, 0.5, 1., 5., 10., 50., 100.];
        let mut spec = PassiveSchur::modal_rom_cert_spec(&hz, 0.125, 64);
        let mut first = None;
        for workers in [1, 4, 8] {
            spec.workers = workers;
            let r = rom.certify_modal_rom_passivity_and_step(&g, &c, &spec)?;
            eprintln!("{workers}T {r:?}");
            assert!(r.min_dc_eigenvalue > 0. && r.rightmost_pole < 0.);
            assert!(r.min_hermitian_eigenvalue > 0. && r.max_sigma <= 1.);
            assert!(r.peak_error < 1e-6 && r.rmse <= r.peak_error);
            let bits = [
                r.min_dc_eigenvalue,
                r.rightmost_pole,
                r.min_hermitian_eigenvalue,
                r.max_sigma,
                r.peak_error,
                r.rmse,
            ]
            .map(f64::to_bits);
            assert_eq!(bits, *first.get_or_insert(bits));
        }
        Ok(())
    }

    #[test]
    fn modal_rom_cert_rejects_bad_pencils_and_checks_both_limits() -> Result<()> {
        let (g, c) = pair();
        let build = || PassiveSchur::modal_rc(&g, &c, 2, 0.125, 0.125..=1250., 2);
        let mut spec = PassiveSchur::modal_rom_cert_spec(&[0., 1.], 0.25, 12);
        let run =
            |m: &ModalRc, s: &ModalRomCertSpec| m.certify_modal_rom_passivity_and_step(&g, &c, s);
        let mut rom = build()?;
        run(&rom, &spec)?;
        for z0 in [0., -50., f64::NAN, f64::INFINITY] {
            let err = run(&rom, &ModalRomCertSpec { z0, ..spec }).unwrap_err();
            assert_eq!(err, error("invalid modal ROM or certificate request"));
        }
        // One out of four port pairs has the same offset at every sample.
        rom.p.s0[0][0] += 0.125;
        spec.peak_tol = 0.13;
        assert!(run(&rom, &spec).is_err());
        spec.rmse_tol = 0.07;
        let r = run(&rom, &spec)?;
        assert!((r.peak_error - 0.125).abs() < 1e-12 && (r.rmse - 0.0625).abs() < 1e-12);
        spec.peak_tol = 0.1;
        assert!(run(&rom, &spec).is_err());
        spec.peak_tol = 100.;
        spec.rmse_tol = 100.;
        rom.p.s0[0][1] = rom.p.s0[0][1].next_up();
        assert!(run(&rom, &spec).is_err());
        rom.p.s0[0][1] = 2.;
        rom.p.s0[1][0] = 2.;
        assert!(run(&rom, &spec).is_err());
        for tau in [-1., 0., 8., 16., f64::NAN, f64::INFINITY, f64::from_bits(1)] {
            let mut rom = build()?;
            let m = &mut rom.modes[0];
            m.tau = tau;
            m.y_over_tau = m.y.iter().map(|y| y / tau).collect();
            assert!(run(&rom, &spec).is_err());
        }
        let mut rom = build()?;
        for grid in [&[][..], &[f64::NAN], &[-1.], &[f64::MAX]] {
            spec.frequencies_hz = grid;
            assert!(run(&rom, &spec).is_err());
        }
        spec.frequencies_hz = &[1.];
        rom.cinf[0][0] = f64::NAN;
        assert!(run(&rom, &spec).is_err());
        let mut rom = build()?;
        rom.modes.clear();
        assert!(run(&rom, &spec).is_err());
        Ok(())
    }

    fn max_error(x: &[f64], y: &[f64]) -> f64 {
        assert_eq!(x.len(), y.len());
        assert!(all_finite(x) && all_finite(y));
        x.iter()
            .zip(y)
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max)
    }

    fn log_grid(lo: f64, hi: f64) -> impl Iterator<Item = f64> {
        (0..=40).map(move |j| lo * (hi / lo).powf(f64::from(j) / 40.))
    }

    fn random_stamp(mut seed: u64) -> impl FnMut() -> f64 {
        move || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            0.1 + (seed >> 32) as f64 / u32::MAX as f64
        }
    }

    #[test]
    fn non_dyadic_meshes_certify_but_negative_shunts_fail() -> Result<()> {
        let mut g = Matrix::new(3);
        branch(&mut g, 0, 1, 0.1);
        branch(&mut g, 1, 2, 0.7);
        let c = Matrix::new(3);
        topology(&g, &c, 1)?;
        g.add(1, 1, -1e-12);
        assert!(topology(&g, &c, 1).is_err());

        let mut draw = random_stamp(3707);
        for _ in 0..50 {
            let mut g = Matrix::new(24);
            let mut c = Matrix::new(24);
            for i in 0..24 {
                c.add(i, i, draw());
                for (stride, live) in [(1, i % 6 != 0), (6, i >= 6)] {
                    if live {
                        branch(&mut g, i, i - stride, draw());
                        branch(&mut c, i, i - stride, draw());
                    }
                }
            }
            let model = PassiveSchur::modal_rc(&g, &c, 2, 1., 1. ..=10., 11)?;
            for k in [1., 3., 10.] {
                model.step(k, 1e-6)?;
            }
        }
        Ok(())
    }

    #[test]
    fn floating_two_ports_certify_but_indefinite_ports_fail() -> Result<()> {
        let mut draw = random_stamp(3708);
        for _ in 0..50 {
            let mut g = Matrix::new(4);
            let mut c = Matrix::new(4);
            for (i, j) in [(0, 2), (2, 3), (3, 1), (2, 1)] {
                branch(&mut g, i, j, draw());
                branch(&mut c, i, j, draw());
            }
            let model = PassiveSchur::modal_rc(&g, &c, 2, 1., 1. ..=10., 2)?;
            for k in [1., 3., 10.] {
                let step = model.step(k, 1e-6)?;
                assert!(norm(&step.admittance.product(&[1., 1.])) < 1e-12 * k);
            }
        }
        for scale in [1e-18_f64, 1., 1e18] {
            let near = -scale.next_up();
            check_psd(vec![vec![scale, near], vec![near, scale]])?;
            let off = -(1. + 1e-12) * scale;
            assert!(check_psd(vec![vec![scale, off], vec![off, scale]]).is_err());
            assert!(check_psd(vec![vec![0., scale], vec![scale, 0.]]).is_err());
        }
        Ok(())
    }

    #[test]
    fn elliptic_shifts_have_reciprocal_pairs_and_equal_ripple() -> Result<()> {
        for (lo, hi) in [(1., 1e4), (1e6, 1e14), (3., 9.)] {
            for order in [1, 2, 5, 8] {
                let shifts = zolotarev(lo..=hi, order)?;
                assert!(shifts.windows(2).all(|s| s[0] < s[1]));
                for (&s, &t) in shifts.iter().zip(shifts.iter().rev()) {
                    assert!(s > lo && s < hi);
                    assert!((s * t / (lo * hi) - 1.).abs() < 5e-14);
                }
                // For even orders, the equioscillating product has extrema
                // of equal magnitude at a band edge and the geometric mean.
                let ripple = |k: f64| {
                    shifts
                        .iter()
                        .map(|s| (k - s) / (k + s))
                        .product::<f64>()
                        .abs()
                };
                if order % 2 == 0 {
                    assert!((ripple(lo) / ripple((lo * hi).sqrt()) - 1.).abs() < 1e-11);
                }
            }
        }
        Ok(())
    }

    fn pair() -> (Matrix, Matrix) {
        let mut g = Matrix::new(6);
        let mut c = Matrix::new(6);
        for (i, j, r, cap) in [
            (0, 2, 1., 0.125),
            (1, 5, 0.5, 0.25),
            (2, 3, 2., 0.),
            (3, 4, 0.25, 0.5),
            (4, 5, 1.5, 0.125),
            (2, 5, 0., 0.375),
        ] {
            branch(&mut g, i, j, r);
            branch(&mut c, i, j, cap);
        }
        for i in 0..6 {
            c.add(i, i, 0.25);
        }
        g.add(5, 5, 0.25);
        (g, c)
    }

    #[test]
    fn modal_chord_reprojects_after_a_failed_trial() -> Result<()> {
        let (g, c) = pair();
        let options = ModalOptions {
            k0: 0.125,
            high: 1250.,
            order: 2,
            tolerance: 1e-6,
        };
        let mut block = ModalPassiveBlock::new(&g, &c, 2, options)?;
        let k = 4.;
        let xb = [-0.5, 0.375];
        let mut xi = [1.; 4];
        assert!(block.reduce(k, &mut [0.; 2], &[0.; 4])?.is_some());
        assert!(block.expand(k, &[0., f64::INFINITY], &mut xi).is_err());
        assert_eq!(xi, [1.; 4]);
        let mut bb = [1., -0.125];
        assert!(block.reduce(k, &mut bb, &[f64::NAN; 4]).is_err());
        assert!(block.expand(k, &xb, &mut xi).is_err());
        assert!(block.reduce(0., &mut bb, &[0.; 4])?.is_none());
        assert_eq!(bb, [1., -0.125]);

        let bi = [-0.25, 1.5, 0.125, 0.625];
        for _ in 0..2 {
            assert!(block.reduce(k, &mut [0.; 2], &[0.; 4])?.is_some());
        }
        assert!(block.cached.is_some());
        assert!(block.reduce(k, &mut bb, &bi)?.is_some());
        assert!(block.expand(k.next_up(), &xb, &mut xi).is_err());
        for _ in 0..2 {
            block.expand(k, &xb, &mut xi)?;
            // Scalar Newton formula, which rounds differently from ModalStep::expand.
            let mut reference = [0.; 4];
            let d = k - options.k0;
            for m in &block.model.modes {
                let w = dot(&m.v, &bi) / (1. + d * m.tau) - m.gain(d) * dot(&m.y, &xb);
                axpy(&mut reference, w, &m.v);
            }
            for (&v, x) in xb.iter().zip(&block.model.p.x) {
                axpy(&mut reference, -v, x);
            }
            assert_eq!(xi.map(f64::to_bits), reference.map(f64::to_bits));
        }
        Ok(())
    }

    #[test]
    fn congruence_is_passive_for_the_entire_positive_ray_and_histories_match() -> Result<()> {
        let (g, c) = pair();
        let k0 = 0.125;
        let model = PassiveSchur::modal_rc(&g, &c, 2, k0, k0..=1250., 2)?;
        assert_eq!(model.mode_count(), 4);
        // S_J = S0 + d C_inf + sum_j d y_j y_jᵀ / (tau_j (1+d tau_j)).
        // The two 2x2 principal-minor tests prove PSD for every d >= 0.
        let mut cinf = model.p.ce.clone();
        for m in &model.modes {
            assert!(m.tau > 0. && k0 * m.residual <= RITZ_TOL);
            for (i, row) in cinf.iter_mut().enumerate() {
                axpy(row, -m.y[i] / m.tau, &m.y);
            }
        }
        for a in [&model.p.s0, &cinf, &model.cinf] {
            assert!(a[0][0] >= 0. && a[1][1] >= 0. && a[0][0] * a[1][1] >= a[0][1].powi(2));
        }
        let mut full = PassiveSchur::new(g, c, 2, 1)?;
        let bb = [1., -0.125];
        let bi = [-0.25, 1.5, 0.125, 0.625];
        let xb = [-0.5, 0.375];
        for k in log_grid(k0, 1250.) {
            let step = model.step(k, 1e-6)?;
            let h = &step.admittance;
            assert_eq!(h.get(0, 1).to_bits(), h.get(1, 0).to_bits());
            assert!(h.get(0, 0) * h.get(1, 1) >= h.get(1, 0).powi(2));
            let br = full.reduce_passive_rhs(k, &bb, &bi)?;
            let xi = full.expand_passive_endpoint(k, &xb, &bi)?;
            assert!(max_error(&step.reduce_rhs(&bb, &bi)?, &br) < 1e-12);
            assert!(max_error(&step.expand(&xb, &bi)?, &xi) < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn open_one_port_and_disconnected_capacitors_have_exact_zero_response() -> Result<()> {
        let g = Matrix::new(5);
        let mut c = Matrix::new(5);
        branch(&mut c, 0, 1, 1e-15);
        branch(&mut c, 1, 2, 1e-15);
        branch(&mut c, 3, 4, 2e-15);
        let model = PassiveSchur::modal_rc(&g, &c, 1, 1., 1. ..=1e4, 2)?;
        for k in [1., 1e4] {
            let step = model.step(k, 0.)?;
            assert_eq!(step.theta, 0.);
            assert_eq!(step.admittance.get(0, 0), 0.);
            assert_eq!(step.expand(&[2.], &[0.; 4])?, [2., 2., 0., 0.]);
        }
        Ok(())
    }

    #[test]
    fn capacitor_only_rows_and_unreferenced_islands_use_a_gauge() -> Result<()> {
        let mut g = Matrix::new(7);
        let mut c = Matrix::new(7);
        // No conductance at nodes 2 and 3. The two ports float together.
        branch(&mut c, 0, 2, 2.);
        branch(&mut c, 2, 3, 1.);
        branch(&mut c, 3, 1, 2.);
        // No path even at k0 from 4,5 or 6 to a port or to ground.
        branch(&mut g, 4, 5, 1.);
        branch(&mut c, 4, 5, 1.);
        let model = PassiveSchur::modal_rc(&g, &c, 2, 1., 1. ..=1e4, 2)?;
        for k in [1., 10., 1e4] {
            let step = model.step(k, 1e-6)?.with_exact_history()?;
            let h = &step.admittance;
            assert!(max_error(&h.product(&[1., 1.]), &[0., 0.]) < 1e-10);
            assert!((h.get(0, 0) / k - 0.5).abs() < 1e-13);
            let bi = [1., -1., 2., -2., 0.];
            let xb = [1., -1.];
            let xi = step.expand(&xb, &bi)?;
            let x = [&xb[..], &xi].concat();
            let mut ax = g.product(&x);
            axpy(&mut ax, k, &c.product(&x));
            assert!(max_error(&ax[2..], &bi) < 1e-10);
            let br = step.reduce_rhs(&[0., 0.], &bi)?;
            let mut lhs = h.product(&xb);
            axpy(&mut lhs, -1., &br);
            assert!(max_error(&lhs, &ax[..2]) < 1e-10);
            assert!(step.expand(&xb, &[1.; 5]).is_err());
        }
        Ok(())
    }

    // One point contact on a grounded 10x10 plate. Gii has the five-point
    // Dirichlet stencil, Cii = I. The first shifted time constant is known
    // analytically, so k_max tau_1 = 100 with exactly four decades of k.
    fn plate() -> (Matrix, Matrix, f64, f64) {
        let mut g = Matrix::new(101);
        let mut c = Matrix::new(101);
        for j in 0..100 {
            let i = j + 1;
            c.add(i, i, 1.);
            g.add(i, i, 4.);
            for (stride, connected) in [(1, j % 10 != 0), (10, j >= 10)] {
                if connected {
                    g.add(i, i - stride, -1.);
                    g.add(i - stride, i, -1.);
                }
            }
        }
        g.add(0, 0, 1.);
        g.add(0, 1, -1.);
        g.add(1, 0, -1.);
        let lambda = 4. - 4. * (std::f64::consts::PI / 11.).cos();
        let k0 = lambda / 99.;
        let hi = k0 * 1e4;
        assert!((hi / (lambda + k0) - 100.).abs() < 1e-12);
        (g, c, k0, hi)
    }

    #[test]
    fn port_seed_with_zero_omitted_mass_fails_the_finite_ritz_certificate() -> Result<()> {
        let (g, c, k0, hi) = plate();
        let mut full = PassiveSchur::new(g.clone(), c.clone(), 1, 1)?;
        let mut low = PassiveSchur::modal_rc(&g, &c, 1, k0, k0..=hi, 1)?;
        assert_eq!(low.mode_count(), 0);
        assert!(low.step(hi, 1e-6).is_err());
        // Even if someone bypassed the convergence filter and supplied the
        // normalized M^-1 F seed, the certificate alone must reject it.
        let mut ws = LdlWorkspace::new(&low.a.plan);
        low.a.factor(0., &mut ws)?;
        let seed = low.a.solve(&ws, &low.p.f[0])?;
        let m = Mode::measure(&low.a, &ws, &low.p.f, seed)?;
        assert!(k0 * m.residual > RITZ_TOL);
        let d = hi - k0;
        let naive = low.p.s0[0][0] + d * (low.p.ce[0][0] - m.gain(d) * m.y[0].powi(2));
        let exact = full.h_red(hi)?.get(0, 0);
        low.modes.push(m);
        let (cinf, discrepancy) = low.p.limiting_capacitance(&c, &low.modes)?;
        low.cinf = cinf;
        low.cert = Certificate::new(&low.a, &ws, &low.p, &low.modes)?;
        low.cert.ce_error += discrepancy;
        let mass_only = d * d * low.cert.mass / exact;
        let error = (naive / exact - 1.).abs();
        eprintln!("port seed: mass only={mass_only:e}, actual error={error:e}");
        assert!(mass_only < 1e-6 && error > 1e-6);
        assert!(low.step(hi, 1e-6).is_err());
        assert!(low.cert.bound(d, &low.modes, &[low.modes[0].gain(d)]) >= (naive - exact).abs());
        Ok(())
    }

    #[test]
    fn converged_plate_passes_over_four_decades() -> Result<()> {
        let (g, c, k0, hi) = plate();
        let model = PassiveSchur::modal_rc(&g, &c, 1, k0, k0..=hi, 64)?;
        assert!(model.mode_count() > 0 && model.mode_count() < 100);
        let mut full = PassiveSchur::new(g, c, 1, 1)?;
        let mut worst = 0_f64;
        let mut theta = 0_f64;
        for k in log_grid(k0, hi) {
            let step = model.step(k, 1e-6)?;
            let exact = full.h_red(k)?.get(0, 0);
            let err = (step.admittance.get(0, 0) / exact - 1.).abs();
            assert!(err <= step.theta, "{err:e} > {:e}", step.theta);
            worst = worst.max(err);
            theta = theta.max(step.theta);
        }
        eprintln!(
            "100-node plate: q={}, max error={worst:e}, max theta={theta:e}",
            model.mode_count()
        );
        assert!(worst < 1e-6);
        Ok(())
    }

    #[test]
    fn eleven_port_layered_plate_gate_zero() -> Result<()> {
        // Eleven strip contacts run the length of an anisotropic 22x8x6
        // plate. Through-layer and in-plane conductances and coupling
        // capacitances differ. Uniformity along the strips leaves transverse
        // modes that are invisible to the ports.
        const B: usize = 11;
        const W: usize = 22;
        const PLANE: usize = W * 8;
        const N: usize = PLANE * 6;
        let mut g = Matrix::new(B + N);
        let mut c = Matrix::new(B + N);
        let unit_g = 1. / 64.;
        let unit_c = 2_f64.powi(-40);
        for i in 0..N {
            let j = B + i;
            c.add(j, j, unit_c * (1. + 0.25 * ((i / PLANE) % 2) as f64));
            for (stride, live, conductance, cap) in [
                (1, i % W != 0, 1., 0.125),
                (W, i % PLANE >= W, 0.5, 0.0625),
                (PLANE, i >= PLANE, 0.5, 0.25),
            ] {
                if live {
                    branch(&mut g, j, j - stride, unit_g * conductance);
                    branch(&mut c, j, j - stride, unit_c * cap);
                }
            }
            if i < PLANE && i % 2 == 0 {
                let port = (i % W) / 2;
                branch(&mut g, port, j, 2. * unit_g);
                branch(&mut c, port, j, 0.25 * unit_c);
            }
        }
        let hi = unit_g / unit_c;
        let k0 = hi * 1e-4;
        let start = Instant::now();
        let model = PassiveSchur::modal_rc(&g, &c, B, k0, k0..=hi, 40)?;
        let build = start.elapsed();
        let q = model.mode_count();
        assert!(q > 0 && q < N);
        let mut full = PassiveSchur::new(g, c, B, 1)?;
        let rhs: Vec<_> = (0..B).map(|i| (i + 1) as f64 / B as f64).collect();
        let mut cold = Duration::ZERO;
        let mut modal = Duration::ZERO;
        let mut worst = 0_f64;
        let mut theta = 0_f64;
        let mut count = 0;
        // Same port solve, unique k on every call, symbolic analysis outside
        // both timers. No assertion on platform-dependent wall clock ratios.
        for k in log_grid(k0, hi) {
            let start = Instant::now();
            let h = full.h_red(k)?;
            let (reference, _) = solve(h, &rhs, &Backend::Auto)?;
            cold += start.elapsed();
            let start = Instant::now();
            let step = model.step(k, 1e-6)?;
            let (x, _) = solve(&step.admittance, &rhs, &Backend::Auto)?;
            modal += start.elapsed();
            theta = theta.max(step.theta);
            let mut delta = 0_f64;
            let mut scale = 0_f64;
            for i in 0..B {
                for j in 0..B {
                    let v = h.get(i, j);
                    scale = scale.max(v.abs());
                    delta = delta.max((v - step.admittance.get(i, j)).abs());
                }
            }
            worst = worst.max(delta / scale);
            assert!(max_error(&x, &reference) < 1e-6 * norm(&reference));
            count += 1;
        }
        eprintln!("plate n={N} b={B} q={q} build={build:?}, {count} fresh k (1T), full={:?}/k modal={:?}/k speedup={:.2}x max theta={theta:e} max entry error={worst:e}",
            cold/count,modal/count,cold.as_secs_f64()/modal.as_secs_f64());
        assert_eq!(full.stats().cache_misses, u64::from(count));
        assert!(worst < 1e-6);
        Ok(())
    }

    #[test]
    fn exact_history_recovers_omitted_directions_on_a_certified_step() -> Result<()> {
        let (g, c, k0, hi) = plate();
        let model = PassiveSchur::modal_rc(&g, &c, 1, k0, k0..=hi, 1)?;
        let mut full = PassiveSchur::new(g, c, 1, 1)?;
        assert_eq!(model.mode_count(), 0);
        let k = k0 * 1.01;
        let step = model.step(k, 1e-6)?;
        let exact = full.h_red(k)?.get(0, 0);
        let err = (step.admittance.get(0, 0) / exact - 1.).abs();
        assert!(err > 0. && err <= step.theta);
        assert!(model.step(k, err * 0.5).is_err());
        let bi: Vec<_> = (0..100).map(|i| (i % 7) as f64 / 4. - 0.5).collect();
        let xb = [0.375];
        let reference = full.expand_passive_endpoint(k, &xb, &bi)?;
        assert!(max_error(&step.expand(&xb, &bi)?, &reference) > 0.1);
        let step = step.with_exact_history()?;
        assert!(max_error(&step.expand(&xb, &bi)?, &reference) < 1e-12);
        let br = full.reduce_passive_rhs(k, &[0.5], &bi)?;
        assert!(max_error(&step.reduce_rhs(&[0.5], &bi)?, &br) < 1e-12);
        Ok(())
    }

    #[test]
    fn rejects_invalid_stamps_shifts_and_queries() -> Result<()> {
        let (mut g, mut c) = pair();
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(PassiveSchur::modal_rc(&g, &c, 2, bad, 1. ..=10., 2).is_err());
        }
        assert!(zolotarev(1. ..=0.5, 1).is_err());
        assert!(zolotarev(1. ..=2., 0).is_err());
        let model = PassiveSchur::modal_rc(&g, &c, 2, 1., 1. ..=10., 2)?;
        assert!(model.step(0.5, 1e-6).is_err());
        assert!(model.step(1., f64::NAN).is_err());
        let step = model.step(1., 1e-6)?;
        assert!(step.reduce_rhs(&[0.], &[0.; 4]).is_err());
        assert!(step.expand(&[0.; 2], &[f64::NAN; 4]).is_err());
        g.add(2, 0, -0.25);
        assert!(PassiveSchur::modal_rc(&g, &c, 2, 1., 1. ..=10., 2).is_err());
        g.add(2, 0, 0.25);
        c.add(1, 1, -1.);
        assert!(PassiveSchur::modal_rc(&g, &c, 2, 1., 1. ..=10., 2).is_err());
        Ok(())
    }
}

#[cfg(test)]
#[path = "modal_transient.rs"]
mod transient;
