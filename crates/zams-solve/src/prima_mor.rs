//! PRIMA (Odabasioglu, Celik and Pileggi) for sparse interconnect pencils.
//!
//! The MNA convention is `C x' + G x = B i`, `v = Bᵀ x`. Branch incidence
//! appears with opposite signs in the voltage and current equations. Both
//! the dissipation H = (G + Gᵀ)/2 and the storage C must be symmetric PSD.
//! A single real basis V acts on **both** sides of the pencil. Consequently
//! for (Gᵣ + s Cᵣ)x = Bᵣ u,
//!
//! ```text
//! uᴴ (Zᵣ + Zᵣᴴ) u = 2 (Vx)ᴴ (H + Re(s) C) (Vx) ≥ 0.
//! ```
//!
//! This holds throughout the closed right half-plane wherever the solve
//! exists. Inverting an invertible Z preserves the inequality by congruence.
//! The sampled Hermitian eigenvalues also check the numerical realization.
//! Tall matrices (B and V) store columns. Port transfer matrices are row-major.

use crate::complex::ComplexSum;
use crate::linear::ldl_railless::{LdlWorkspace, Plan};
use crate::linear::{all_finite, parallel, symmetric_jacobi, two_sum, Csc, Matrix, OrderingPolicy};
use crate::sparse_lu::{ComplexSymbolicCache, CscPattern, HelixLu, SparseLuBackend};
use crate::{error, BranchPool, Complex64, Node, Result, GROUND};

type Columns = Vec<Vec<f64>>;

/// Two-terminal devices for [Mna::from_rlc], in SI units.
#[derive(Clone, Copy, Debug)]
pub enum Element {
    Resistor(f64),
    Capacitor(f64),
    Inductor { henries: f64, series_ohms: f64 },
}

/// Validated, collocated multi-port pencil in original or reduced coordinates.
#[derive(Clone, Debug)]
pub struct Mna {
    g: Matrix,
    c: Matrix,
    b: Columns,
    shunts: Option<Vec<f64>>,
}

#[derive(Debug)]
pub struct PrimaModel {
    /// Orthonormal columns in original MNA coordinates.
    pub basis: Columns,
    /// Number of retained directions at each Arnoldi step.
    pub block_widths: Vec<usize>,
    /// (Vᵀ G V, Vᵀ C V, Vᵀ B), independent of the full pencil.
    pub reduced: Mna,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Response {
    Impedance,
    Admittance,
}

#[derive(Clone, Debug)]
pub struct AcSample {
    /// Angular frequency in radians per second.
    pub omega: f64,
    /// Output port by input port, in ohms (Z) or siemens (Y).
    pub matrix: Vec<Complex64>,
    /// Least eigenvalue of the sum of the transfer and its adjoint.
    pub min_eigenvalue: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Trapezoidal,
    Bdf2,
}

fn finite(x: &[f64]) -> Result<()> {
    all_finite(x)
        .then_some(())
        .ok_or_else(|| error("nonfinite PRIMA vector"))
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    let (mut sum, mut tail) = (0., 0.);
    for (&a, &b) in x.iter().zip(y) {
        let p = a * b;
        let (s, r) = two_sum(sum, p);
        sum = s;
        tail += r + a.mul_add(b, -p);
    }
    sum + tail
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (yi, &xi) in y.iter_mut().zip(x) {
        *yi += a * xi;
    }
}

// Split once per projection, before rounding any bilinear forms. In
// particular even a large lossless incidence contributes exactly zero
// to the diagonal. A one-sided entry contributes to both components.
fn component(g: &Matrix, skew: bool) -> Matrix {
    let mut a = Matrix::new(g.dim());
    for i in 0..g.dim() {
        for &(j, x) in g.row(i) {
            let y = g.get(j, i);
            if x == 0. || (i > j && y != 0.) {
                continue;
            }
            let v = x.midpoint(if skew { -y } else { y });
            a.add(i, j, v);
            if i != j {
                a.add(j, i, if skew { -v } else { v });
            }
        }
    }
    a
}

// A diagonally dominant symmetric matrix with nonnegative diagonal is
// PSD. Bound the row slack downwards so rounding cannot grant this fast
// path to a borderline row. This avoids fill on large grounded RC meshes.
fn check_psd(a: &Matrix, name: &str) -> Result<()> {
    let invalid = || error(format!("non-passive PRIMA {name}"));
    let n = a.dim();
    let mut dominant = true;
    let mut scale = Vec::with_capacity(n);
    for i in 0..n {
        let d = a.get(i, i);
        if d < 0. || !d.is_finite() {
            return Err(invalid());
        }
        let mut slack = d;
        for &(j, x) in a.row(i) {
            if j >= n || !x.is_finite() || a.get(j, i) != x {
                return Err(invalid());
            }
            if j != i && x != 0. {
                // A zero-energy row must vanish. Also check the energies
                // of eᵢ ± eⱼ before any roundoff allowance for nullspaces.
                if d == 0. || x.abs() > d.midpoint(a.get(j, j)) {
                    return Err(invalid());
                }
                slack = (slack - x.abs()).next_down();
            }
        }
        dominant &= slack >= 0.;
        scale.push(d.sqrt());
    }
    if dominant {
        return Ok(());
    }

    // Sparse LDLᵀ on the equilibrated upper triangle. The diagonal-relative
    // roundoff allowance is confined to this test for semidefinite inputs.
    // It never changes the pencil being factored or projected.
    let mut ptr = vec![0];
    let mut rows = Vec::new();
    let mut values = Vec::new();
    for i in 0..n {
        for &(j, x) in a.row(i) {
            if j < i && x != 0. {
                rows.push(j);
                values.push(x / scale[i] / scale[j]);
            }
        }
        rows.push(i);
        values.push(1. + 64. * f64::EPSILON);
        ptr.push(rows.len());
    }
    let plan = Plan::build_interior(n, &ptr, &rows).map_err(|_| invalid())?;
    plan.factor_into(&values, &mut LdlWorkspace::new(&plan))
        .map_err(|_| invalid())?;
    Ok(())
}

impl Mna {
    /// Stamp a network from original device values, checking signs before
    /// combining parallel stamps. Use zero-based [Node]s or [GROUND].
    /// The two terminals of each port are its positive and negative nodes.
    /// Mutual entries give two zero-based inductor ordinals (in device
    /// order) and signed mutual henries. Each pair is stamped symmetrically.
    pub fn from_rlc(
        nodes: usize,
        devices: &[(Node, Node, Element)],
        mutual: &[(usize, usize, f64)],
        ports: &[(Node, Node)],
    ) -> Result<Self> {
        let coils = devices
            .iter()
            .filter(|d| matches!(d.2, Element::Inductor { .. }))
            .count();
        let n = nodes
            .checked_add(coils)
            .ok_or_else(|| error("PRIMA dimension overflow"))?;
        if nodes == 0 || ports.is_empty() || u32::try_from(n).is_err() {
            return Err(error("invalid PRIMA network dimensions"));
        }
        let terminals = |p: Node, m: Node| {
            if p == m || [p, m].iter().any(|&v| v != GROUND && v.0 >= nodes) {
                return Err(error("invalid PRIMA terminal pair"));
            }
            Ok([(p, 1.), (m, -1.)]
                .into_iter()
                .filter(|&(v, _)| v != GROUND))
        };
        let mut g = Matrix::new(n);
        let mut c = Matrix::new(n);
        let mut branch = nodes;
        for &(p, m, device) in devices {
            let ends = terminals(p, m)?;
            let (a, value) = match device {
                Element::Resistor(r) if r.is_finite() && r > 0. => (&mut g, r.recip()),
                Element::Capacitor(f) if f.is_finite() && f >= 0. => (&mut c, f),
                Element::Inductor {
                    henries,
                    series_ohms,
                } if henries.is_finite()
                    && henries > 0.
                    && series_ohms.is_finite()
                    && series_ohms >= 0. =>
                {
                    for (i, sign) in ends {
                        g.add(i.0, branch, sign);
                        g.add(branch, i.0, -sign);
                    }
                    g.add(branch, branch, series_ohms);
                    c.add(branch, branch, henries);
                    branch += 1;
                    continue;
                }
                _ => return Err(error("invalid PRIMA RLC value")),
            };
            for (i, x) in ends.clone() {
                for (j, y) in ends.clone() {
                    a.add(i.0, j.0, value * x * y);
                }
            }
        }
        for &(i, j, m) in mutual {
            if i >= coils || j >= coils || i == j || !m.is_finite() {
                return Err(error("invalid PRIMA mutual inductance"));
            }
            c.add(nodes + i, nodes + j, m);
            c.add(nodes + j, nodes + i, m);
        }
        let mut b = vec![vec![0.; n]; ports.len()];
        for (u, &(p, m)) in b.iter_mut().zip(ports) {
            for (i, sign) in terminals(p, m)? {
                u[i.0] = sign;
            }
        }
        let mut mna = Self::new(g, c, b)?;
        if coils == 0 {
            mna.set_rc_loads(devices.iter().filter_map(|&(p, m, device)| match device {
                Element::Resistor(r) => Some((p, m, r)),
                _ => None,
            }));
        }
        Ok(mna)
    }

    // Only the original nodal resistor stamps distinguish a small load
    // from rounding in the assembled diagonal. General pencils use the
    // ordinary congruence without inferring any ground connections.
    pub(crate) fn set_rc_loads(&mut self, resistors: impl Iterator<Item = (Node, Node, f64)>) {
        let mut loads = vec![0.; self.states()];
        for (p, m, r) in resistors {
            if p == GROUND && m != GROUND {
                loads[m.0] += r.recip();
            } else if m == GROUND && p != GROUND {
                loads[p.0] += r.recip();
            }
        }
        self.shunts = Some(loads);
    }

    /// Each column of `b` describes a port current injection and its dual
    /// voltage probe. Redundant ports are allowed. This checks the assembled
    /// energy matrices. Use [Self::from_rlc] to also validate each device.
    pub fn new(g: Matrix, c: Matrix, b: Columns) -> Result<Self> {
        let n = g.dim();
        if n == 0 || c.dim() != n || b.is_empty() || b.iter().any(|u| u.len() != n) {
            return Err(error("invalid PRIMA dimensions or empty ports"));
        }
        for u in &b {
            finite(u)?;
        }
        if b.iter().flatten().all(|&x| x == 0.) {
            return Err(error("zero PRIMA port excitation"));
        }
        if (0..n).any(|i| g.row(i).iter().any(|&(j, x)| j >= n || !x.is_finite())) {
            return Err(error("invalid PRIMA conductance entry"));
        }
        check_psd(&component(&g, false), "symmetric part of G")?;
        check_psd(&c, "storage C")?;
        Ok(Self {
            g,
            c,
            b,
            shunts: None,
        })
    }

    pub fn blocks(&self) -> (&Matrix, &Matrix, &[Vec<f64>]) {
        (&self.g, &self.c, &self.b)
    }

    pub fn states(&self) -> usize {
        self.g.dim()
    }

    pub fn ports(&self) -> usize {
        self.b.len()
    }

    fn factor(&self, shift: f64, workers: usize) -> Result<Shifted> {
        if shift < 0. || !shift.is_finite() || workers == 0 {
            return Err(error("invalid PRIMA shift or worker count"));
        }
        let mut a = self.g.clone();
        a.add_scaled(&self.c, shift);
        let csc = Csc::from(&a);
        finite(&csc.values)?;
        let pattern = CscPattern {
            n: a.dim(),
            col_ptr: csc.offsets,
            row_idx: csc.row_indices,
        };
        let mut lu =
            HelixLu::factor_with_policy(&pattern, &csc.values, workers, OrderingPolicy::AutoPex)
                .map_err(|_| error(format!("singular PRIMA pencil at shift {shift}")))?;
        // Parallelize independent columns, keeping each solve in fixed order.
        lu.set_workers(1);
        Ok(Shifted { a, lu })
    }

    // One factor serves the entire starting block and all subsequent powers
    // at a fixed shift. The previous block contains only surviving columns.
    fn block(&self, a: &Shifted, prev: &[Vec<f64>], workers: usize) -> Result<Columns> {
        let width = if prev.is_empty() {
            self.ports()
        } else {
            prev.len()
        };
        let mut out = vec![Vec::new(); width];
        parallel(&mut out, workers, 1, |i, col| {
            *col = if prev.is_empty() {
                a.solve(&self.b[i])?
            } else {
                let rhs: Vec<_> = self.c.product_rows(&prev[i]).map(|x| -x).collect();
                a.solve(&rhs)?
            };
            Ok(())
        })?;
        Ok(out)
    }

    /// Row-major Taylor coefficients of Z, starting at M₀. These are
    /// Bᵀ(-A⁻¹C)ᵏ A⁻¹B for A = G + shift C, without factorials.
    pub fn moments(&self, shift: f64, count: usize) -> Result<Vec<Vec<f64>>> {
        let a = self.factor(shift, 1)?;
        let mut x = Vec::new();
        let mut moments = Vec::new();
        for _ in 0..count {
            x = self.block(&a, &x, 1)?;
            let m: Vec<_> = self
                .b
                .iter()
                .flat_map(|u| x.iter().map(|v| dot(u, v)))
                .collect();
            finite(&m)?;
            moments.push(m);
        }
        Ok(moments)
    }
}

struct Shifted {
    a: Matrix,
    lu: HelixLu,
}

impl Shifted {
    fn solve(&self, rhs: &[f64]) -> Result<Vec<f64>> {
        finite(rhs)?;
        let mut x = rhs.to_vec();
        let mut work = vec![0.; x.len()];
        self.lu.solve(&mut x, &mut work);
        if self.a.backward_error(&x, rhs) > crate::policy::BACKWARD_LIMIT {
            let mut r = vec![0.; x.len()];
            self.a.compensated_residual(&x, rhs, &mut r);
            self.lu.solve(&mut r, &mut work);
            axpy(&mut x, 1., &r);
            if self.a.backward_error(&x, rhs) > crate::policy::BACKWARD_LIMIT {
                return Err(error("PRIMA solve failed residual check"));
            }
        }
        finite(&x)?;
        Ok(x)
    }
}

fn subtract_projection(x: &mut [f64], u: &[f64]) {
    let alpha = dot(u, x);
    axpy(x, -alpha, u);
}

// Pivoted block QR with two full MGS passes. Equilibrate each candidate
// before ranking the residuals so a time constant in ps is not compared
// with an absolute threshold in seconds. The first pass continues as new
// pivots join V. On selection repeat the whole pass, including those pivots.
fn extend_basis(v: &mut Columns, mut block: Columns, limit: usize) -> Result<()> {
    let n = block[0].len();
    let tol = 64. * f64::EPSILON * (n as f64).sqrt();
    for x in &mut block {
        let scale = x.iter().fold(0_f64, |s, xi| s.hypot(*xi));
        if !scale.is_finite() {
            return Err(error("nonfinite PRIMA block norm"));
        }
        if scale > 0. {
            for xi in x.iter_mut() {
                *xi /= scale;
            }
            for u in v.iter() {
                subtract_projection(x, u);
            }
        }
    }
    while !block.is_empty() && v.len() < limit {
        let (mut pivot, mut best) = (0, 0.);
        for (i, x) in block.iter().enumerate() {
            let d = dot(x, x);
            if !d.is_finite() {
                return Err(error("nonfinite PRIMA pivot"));
            }
            if d > best {
                (pivot, best) = (i, d);
            }
        }
        if best <= tol * tol {
            break;
        }
        let mut x = block.swap_remove(pivot);
        for u in v.iter() {
            subtract_projection(&mut x, u);
        }
        let norm = dot(&x, &x).sqrt();
        if norm <= tol {
            continue;
        }
        for xi in &mut x {
            *xi /= norm;
        }
        finite(&x)?;
        for y in &mut block {
            subtract_projection(y, &x);
        }
        v.push(x);
    }
    Ok(())
}

// Only compute one triangle and reflect it with the correct parity.
fn reflect(triangle: Columns, skew: bool) -> Matrix {
    let mut reduced = Matrix::new(triangle.len());
    for (j, col) in triangle.iter().enumerate() {
        for (i, &x) in col.iter().enumerate() {
            reduced.add(i, j, x);
            if i != j {
                reduced.add(j, i, if skew { -x } else { x });
            }
        }
    }
    reduced
}

// The full-size temporary A v_j lives for one column per worker.
fn project(a: &Matrix, v: &[Vec<f64>], skew: bool, workers: usize) -> Result<Matrix> {
    let mut triangle = vec![Vec::new(); v.len()];
    parallel(&mut triangle, workers, 1, |j, col| {
        let av = a.product(&v[j]);
        let end = if skew { j } else { j + 1 };
        col.extend(v[..end].iter().map(|u| dot(u, &av)));
        finite(col)
    })?;
    Ok(reflect(triangle, skew))
}

// Evaluate Vᵀ G V as the sum of resistor losses g (ΔV)ᵀ ΔV. Near DC
// the first column is almost constant. Forming G v first can introduce
// O(eps ||G||) spurious dissipation, much larger than the true loss.
fn project_laplacian(g: &Matrix, shunts: &[f64], v: &[Vec<f64>], workers: usize) -> Result<Matrix> {
    let mut triangle = vec![Vec::new(); v.len()];
    parallel(&mut triangle, workers, 1, |j, col| {
        col.resize(j + 1, 0.);
        let mut tail = vec![0.; j + 1];
        // Grounded and floating components can coexist. Include real
        // shunt losses separately so a load on one component cannot
        // contaminate the common mode of another.
        for (p, &shunt) in shunts.iter().enumerate() {
            if shunt > 0. {
                let current = shunt * v[j][p];
                for (i, u) in v[..=j].iter().enumerate() {
                    let (sum, residual) = two_sum(col[i], current * u[p]);
                    col[i] = sum;
                    tail[i] += residual;
                }
            }
            for &(m, x) in g.row(p) {
                if m >= p {
                    break;
                }
                let current = -x * (v[j][p] - v[j][m]);
                for (i, u) in v[..=j].iter().enumerate() {
                    let (sum, residual) = two_sum(col[i], current * (u[p] - u[m]));
                    col[i] = sum;
                    tail[i] += residual;
                }
            }
        }
        axpy(col, 1., &tail);
        finite(col)
    })?;
    Ok(reflect(triangle, false))
}

impl Mna {
    /// Block rational Arnoldi, using one nonnegative real shift per block.
    /// The final shift repeats until `order` states or an invariant space
    /// is reached. For example, `reduce(32, &[0.], 4)` expands at DC only.
    ///
    /// The first block solves A(s₀)⁻¹B, subsequent blocks solve
    /// -A(sᵢ)⁻¹C V_last. The resolvent identity gives divided differences
    /// for distinct shifts and Taylor coefficients for repeated shifts.
    /// With no numerical rank loss, each complete block matches one more
    /// moment at its shift. A truncated final block need not match all ports.
    pub fn reduce(&self, order: usize, shifts: &[f64], workers: usize) -> Result<PrimaModel> {
        if order == 0 || shifts.is_empty() || shifts.iter().any(|&s| !s.is_finite() || s < 0.) {
            return Err(error("invalid PRIMA order or shifts"));
        }
        let limit = order.min(self.states());
        let mut basis = Vec::new();
        let mut block_widths = Vec::new();
        let mut start = 0;
        let mut a = self.factor(shifts[0], workers)?;
        while basis.len() < limit {
            let k = block_widths.len();
            if k > 0 && k < shifts.len() && shifts[k] != shifts[k - 1] {
                a = self.factor(shifts[k], workers)?;
            }
            let block = self.block(&a, &basis[start..], workers)?;
            start = basis.len();
            extend_basis(&mut basis, block, limit)?;
            if basis.len() == start {
                break;
            }
            block_widths.push(basis.len() - start);
        }
        if basis.is_empty() {
            return Err(error("empty PRIMA subspace"));
        }
        let g = if let Some(shunts) = &self.shunts {
            project_laplacian(&self.g, shunts, &basis, workers)?
        } else {
            let mut g = project(&component(&self.g, false), &basis, false, workers)?;
            let skew = project(&component(&self.g, true), &basis, true, workers)?;
            g.add_scaled(&skew, 1.);
            g
        };
        let c = project(&self.c, &basis, false, workers)?;
        let b = self
            .b
            .iter()
            .map(|u| basis.iter().map(|v| dot(v, u)).collect())
            .collect();
        let reduced = Mna::new(g, c, b)?;
        // A regular descriptor pencil can have a singular compression,
        // e.g. an odd-dimensional projection of a lossless skew matrix.
        for (k, &s) in shifts.iter().take(block_widths.len()).enumerate() {
            if !shifts[..k].contains(&s) {
                reduced.factor(s, workers)?;
            }
        }
        Ok(PrimaModel {
            basis,
            block_widths,
            reduced,
        })
    }
}

// Realification of a Hermitian matrix duplicates each eigenvalue. Keep
// Im(Z - Zᵀ) even for a reciprocal original network, since an unsplit
// PRIMA space need not preserve reciprocity.
fn hermitian_margin(z: &[Complex64], p: usize) -> Result<f64> {
    let mut h = vec![vec![0.; 2 * p]; 2 * p];
    let mut scale = 0_f64;
    for i in 0..p {
        for j in 0..p {
            let x = z[i * p + j] + z[j * p + i].conj();
            if !x.is_finite() {
                return Err(error("nonfinite PRIMA Hermitian part"));
            }
            scale = scale.max(x.re.abs()).max(x.im.abs());
            h[i][j] = x.re;
            h[p + i][p + j] = x.re;
            h[i][p + j] = -x.im;
            h[p + i][j] = x.im;
        }
    }
    if scale == 0. {
        return Ok(0.);
    }
    for x in h.iter_mut().flatten() {
        *x /= scale;
    }
    symmetric_jacobi(&mut h).ok_or_else(|| error("unresolved PRIMA port spectrum"))?;
    let mut least = f64::INFINITY;
    for (i, row) in h.iter().enumerate() {
        finite(row)?;
        least = least.min(row[i]);
    }
    let margin = least * scale;
    if !margin.is_finite() {
        return Err(error("nonfinite PRIMA passivity margin"));
    }
    Ok(margin)
}

struct AcPencil {
    pattern: CscPattern,
    stamps: Vec<(f64, f64)>,
    probes: Vec<Vec<(usize, f64)>>,
}

impl Mna {
    // Each floating wire has its own common voltage, even
    // when coupled by capacitors. Make those rows/columns of G exactly
    // zero: low-frequency Z amplifies a last-bit shunt as 1/omega².
    fn relative_voltages(&self) -> Option<Self> {
        let shunts = self.shunts.as_ref()?;
        let n = self.states();
        let mut root = vec![n; n];
        let mut floating_root = vec![false; n];
        let mut pending = Vec::new();
        for r in 0..n {
            if root[r] != n {
                continue;
            }
            root[r] = r;
            floating_root[r] = true;
            pending.push(r);
            while let Some(i) = pending.pop() {
                floating_root[r] &= shunts[i] == 0.;
                for &(j, x) in self.g.row(i) {
                    if x != 0. && root[j] == n {
                        root[j] = r;
                        pending.push(j);
                    }
                }
            }
        }

        if !floating_root.contains(&true) {
            return None;
        }
        // Only floating wires use x_i = y_root + y_i for non-root nodes.
        // Grounded wires retain their nodal coordinates and all of G.
        // Apply Tᵀ C T and Tᵀ B sparsely, including inter-wire capacitors.
        let coordinates = |i: usize| {
            floating_root[root[i]]
                .then_some(root[i])
                .into_iter()
                .chain((!floating_root[i]).then_some(i))
        };
        let mut g = Matrix::new(n);
        let mut c = Matrix::new(n);
        let mut b = vec![vec![0.; n]; self.ports()];
        for i in 0..n {
            if !floating_root[i] {
                for &(j, x) in self.g.row(i) {
                    if !floating_root[j] {
                        g.add(i, j, x);
                    }
                }
            }
            for p in coordinates(i) {
                for (out, v) in b.iter_mut().zip(&self.b) {
                    out[p] += v[i];
                }
                for &(j, x) in self.c.row(i) {
                    for q in coordinates(j) {
                        if p <= q {
                            c.add(p, q, x);
                            if p != q {
                                c.add(q, p, x);
                            }
                        }
                    }
                }
            }
        }
        Some(Self {
            g,
            c,
            b,
            shunts: None,
        })
    }

    fn ac_pencil(&self, response: Response) -> Result<AcPencil> {
        let n = self.states();
        let voltage_drive = response == Response::Admittance;
        let mut union = Matrix::new(if voltage_drive { n + self.ports() } else { n });
        // Only the pattern of the original block is used. G and C are read
        // separately below, including entries which cancel in their sum.
        union.add_scaled(&self.g, 1.);
        union.add_scaled(&self.c, 1.);
        let mut probes = Vec::new();
        for (k, b) in self.b.iter().enumerate() {
            let entries = b.iter().copied().enumerate().filter(|&(_, x)| x != 0.);
            if voltage_drive {
                // [G+sC  -B] [x] = [0]. The added incidence is skew and
                // [ Bᵀ    0] [i]   [v]  the source currents give Yv.
                for (i, weight) in entries {
                    union.add(i, n + k, -weight);
                    union.add(n + k, i, weight);
                }
                probes.push(vec![(n + k, 1.)]);
            } else {
                probes.push(entries.collect());
            }
        }
        let pattern = CscPattern::from_matrix(&union)?.pattern;
        let mut stamps = Vec::with_capacity(pattern.row_idx.len());
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                stamps.push(if i < n && j < n {
                    (self.g.get(i, j), self.c.get(i, j))
                } else {
                    (union.get(i, j), 0.)
                });
            }
        }
        Ok(AcPencil {
            pattern,
            stamps,
            probes,
        })
    }

    /// Solve the complex pencil at each angular frequency, including DC.
    /// Z uses current drives and Y uses ideal port voltage constraints, so
    /// either response can be evaluated at a pole of the other. Reject
    /// singular solves and any sample with λ_min(T + Tᴴ) < -tol.
    pub fn sweep(
        &self,
        omega: &[f64],
        response: Response,
        tol: f64,
        workers: usize,
    ) -> Result<Vec<AcSample>> {
        if omega.is_empty() || !all_finite(omega) || !tol.is_finite() || tol < 0. || workers == 0 {
            return Err(error(
                "invalid PRIMA sweep, worker count or passivity tolerance",
            ));
        }
        let AcPencil {
            pattern,
            stamps,
            probes,
        } = self
            .relative_voltages()
            .as_ref()
            .unwrap_or(self)
            .ac_pencil(response)?;
        let cache = ComplexSymbolicCache::default();
        let p = self.ports();
        BranchPool::map_sweep(
            omega.len(),
            workers,
            || {
                let lu = cache.workspace(&pattern)?;
                let a = vec![Complex64::default(); stamps.len()];
                let x = vec![Complex64::default(); pattern.n];
                Ok((lu, a, x.clone(), x))
            },
            |(lu, a, x, work), k| {
                let w = omega[k];
                for (z, &(g, c)) in a.iter_mut().zip(&stamps) {
                    *z = Complex64::new(g, w * c);
                }
                // Share the symbolic ordering, never a lane's previous pivots.
                lu.start_frequency_chunk();
                lu.factor_frequency(a)?;
                let mut matrix = vec![Complex64::default(); p * p];
                for (j, b) in probes.iter().enumerate() {
                    x.fill(Complex64::default());
                    for &(i, u) in b {
                        x[i].re = u;
                    }
                    lu.solve(x, work);
                    if x.iter().any(|z| !z.is_finite()) {
                        return Err(error("nonfinite PRIMA phasor"));
                    }
                    for (i, probe) in probes.iter().enumerate() {
                        let mut v = ComplexSum::default();
                        for &(r, weight) in probe {
                            v.add_product(x[r], Complex64::new(weight, 0.));
                        }
                        matrix[i * p + j] = v.value();
                    }
                }
                let min_eigenvalue = hermitian_margin(&matrix, p)?;
                if min_eigenvalue < -tol {
                    return Err(error(format!(
                        "PRIMA passivity margin {min_eigenvalue} at {w} rad/s"
                    )));
                }
                Ok(AcSample {
                    omega: w,
                    matrix,
                    min_eigenvalue,
                })
            },
        )
    }

    /// Uniform-step zero-history response. Both the state and the drive
    /// are zero at t = 0. Input and output rows sample all ports at h, 2h, …
    /// BDF2 starts with backward Euler. Each distinct companion is factored
    /// once, without inverting the (possibly singular) storage matrix.
    pub fn transient(
        &self,
        h: f64,
        method: Method,
        currents: &[Vec<f64>],
        workers: usize,
    ) -> Result<Vec<Vec<f64>>> {
        if h <= 0.
            || !h.is_finite()
            || currents.is_empty()
            || currents
                .iter()
                .any(|u| u.len() != self.ports() || !all_finite(u))
        {
            return Err(error("invalid PRIMA time step or port currents"));
        }
        let alpha = match method {
            Method::Trapezoidal => 2. / h,
            Method::Bdf2 => 1.5 / h,
        };
        let companion = self.factor(alpha, workers)?;
        let mut prev = vec![0.; self.states()];
        let mut older = prev.clone();
        let mut voltages = Vec::with_capacity(currents.len());
        for (k, u) in currents.iter().enumerate() {
            let mut rhs = vec![0.; self.states()];
            for (j, b) in self.b.iter().enumerate() {
                let mut drive = u[j];
                if method == Method::Trapezoidal && k > 0 {
                    drive += currents[k - 1][j];
                }
                axpy(&mut rhs, drive, b);
            }
            let x = match method {
                Method::Trapezoidal => {
                    // (G + 2C/h)xₖ = B(uₖ + uₖ₋₁) + (2C/h - G)xₖ₋₁.
                    axpy(&mut rhs, alpha, &self.c.product(&prev));
                    axpy(&mut rhs, -1., &self.g.product(&prev));
                    companion.solve(&rhs)?
                }
                Method::Bdf2 if k == 0 => self.factor(1. / h, workers)?.solve(&rhs)?,
                Method::Bdf2 => {
                    // (G + 3C/2h)xₖ = Buₖ + C(4xₖ₋₁ - xₖ₋₂)/2h.
                    for (old, &last) in older.iter_mut().zip(&prev) {
                        *old = 4. * last - *old;
                    }
                    axpy(&mut rhs, 0.5 / h, &self.c.product(&older));
                    companion.solve(&rhs)?
                }
            };
            let y: Vec<_> = self.b.iter().map(|b| dot(b, &x)).collect();
            finite(&y)?;
            voltages.push(y);
            older = prev;
            prev = x;
        }
        Ok(voltages)
    }
}

#[cfg(test)]
#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[cfg(test)]
mod tests {
    use super::*;

    // Each grid edge is a lossy inductive trace with a coupling capacitor.
    // Neighbouring parallel traces share mutual inductance. Use a distributed
    // shunt load and decoupling capacitance, with nonuniform R and C stamps.
    fn mesh() -> Result<Mna> {
        const W: usize = 23;
        const H: usize = 22;
        const N: usize = W * H;
        let mut devices = Vec::new();
        let mut mutual = Vec::new();
        for i in 0..N {
            let r = 1. / (2.8 + 0.02 * (i % 9) as f64);
            let c = (69. + (i % 7) as f64) * 1e-12;
            devices.push((Node(i), GROUND, Element::Resistor(r)));
            devices.push((Node(i), GROUND, Element::Capacitor(c)));
        }
        let mut coil = 0;
        for (along, across, length, tracks) in [(1, W, W, H), (W, 1, H, W)] {
            for track in 0..tracks {
                for edge in 0..length - 1 {
                    let i = track * across + edge * along;
                    let j = i + along;
                    let trace = Element::Inductor {
                        henries: 72e-12,
                        series_ohms: 2.8 + 0.03 * ((N + coil) % 5) as f64,
                    };
                    devices.push((Node(i), Node(j), trace));
                    devices.push((Node(i), Node(j), Element::Capacitor(1.5e-12)));
                    if track > 0 {
                        mutual.push((coil - (length - 1), coil, 2e-12));
                    }
                    coil += 1;
                }
            }
        }
        let ports = [0, 1, W, W + 1].map(|offset| (Node(10 * W + 10 + offset), GROUND));
        Mna::from_rlc(N, &devices, &mutual, &ports)
    }

    fn gram_error(basis: &[Vec<f64>]) -> f64 {
        basis
            .iter()
            .enumerate()
            .map(|(i, v)| {
                basis
                    .iter()
                    .enumerate()
                    .map(|(j, u)| {
                        let x: f64 = v.iter().zip(u).map(|(x, y)| x * y).sum();
                        (x - f64::from(i == j)).abs()
                    })
                    .sum()
            })
            .fold(0., f64::max)
    }

    fn moment_error(full: &Mna, rom: &Mna, shift: f64, k: usize) -> Result<f64> {
        let mut worst = 0_f64;
        let reference = full.moments(shift, k)?;
        let reduced = rom.moments(shift, k)?;
        assert_eq!((reference.len(), reduced.len()), (k, k));
        for (a, b) in reference.iter().zip(&reduced) {
            assert_eq!(a.len(), full.ports().pow(2));
            assert_eq!(a.len(), b.len());
            let norm = a.iter().fold(0_f64, |s, x| s.hypot(*x));
            let err = a.iter().zip(b).fold(0_f64, |s, (x, y)| s.hypot(x - y));
            assert!(norm > 0. && err.is_finite());
            worst = worst.max(err / norm);
        }
        Ok(worst)
    }

    #[test]
    fn coupled_rlc_mesh_four_port_certificate() -> Result<()> {
        let full = mesh()?;
        let shift = 4e10;
        let model = full.reduce(32, &[shift], 4)?;
        let rom = &model.reduced;
        assert_eq!(full.states(), 1473);
        assert_eq!(full.ports(), 4);
        assert_eq!(model.block_widths, [4; 8]);
        assert!(full.states() > 15 * rom.states() && rom.states() <= 32);
        let gram = gram_error(&model.basis);
        let moments = moment_error(&full, rom, shift, 8)?;
        println!(
            "PRIMA {} -> {} states, Gram inf {gram:e}, M0..7 max relative {moments:e}",
            full.states(),
            rom.states()
        );
        let omega: Vec<_> = (0..=80).map(|k| 10_f64.powf(6. + k as f64 / 16.)).collect();
        let z = full.sweep(&omega, Response::Impedance, 0., 4)?;
        let zr = rom.sweep(&omega, Response::Impedance, 0., 4)?;
        assert_eq!((z.len(), zr.len()), (omega.len(), omega.len()));
        // Exercise both transfer and driving-point impedances in a band
        // which resolves appreciable frequency dependence.
        assert!(z[0].matrix[1].abs() > 0.01 * z[0].matrix[0].abs());
        assert!(z[80].matrix[0].abs() < 0.8 * z[0].matrix[0].abs());
        let mut ac = 0_f64;
        let mut margin = f64::INFINITY;
        for (a, b) in z.iter().zip(&zr) {
            let norm: f64 = a.matrix.iter().map(|z| z.norm2()).sum();
            let err: f64 = a
                .matrix
                .iter()
                .zip(&b.matrix)
                .map(|(&x, &y)| (x - y).norm2())
                .sum();
            assert!(norm > 0. && err.is_finite());
            ac = ac.max((err / norm).sqrt());
            margin = margin.min(b.min_eigenvalue);
        }
        println!("PRIMA five-decade max relative Z error {ac:e}, min lambda(Z+Zᴴ) {margin:e}");
        let mut tran = 0_f64;
        for method in [Method::Trapezoidal, Method::Bdf2] {
            let mut peak = 0_f64;
            let mut err = 0_f64;
            for port in 0..4 {
                let mut step = vec![0.; 4];
                step[port] = 1.;
                let inputs = vec![step; 160];
                let a = full.transient(2.5e-12, method, &inputs, 1)?;
                let b = rom.transient(2.5e-12, method, &inputs, 4)?;
                for (x, y) in a.iter().flatten().zip(b.iter().flatten()) {
                    peak = peak.max(x.abs());
                    err = err.max((x - y).abs());
                }
            }
            println!(
                "PRIMA {method:?} step max error {err:e} V, relative {:e}",
                err / peak
            );
            tran = tran.max(err).max(err / peak);
        }
        assert!(gram <= 1e-13 && moments <= 1e-11);
        assert!(ac <= 1e-4 && margin >= 0.);
        assert!(tran <= 1e-4);
        Ok(())
    }

    fn diagonal(entries: &[f64]) -> Matrix {
        let mut a = Matrix::new(entries.len());
        for (i, &x) in entries.iter().enumerate() {
            a.add(i, i, x);
        }
        a
    }

    #[test]
    fn parallel_resistor_roundoff_is_not_a_ground_load() -> Result<()> {
        let mut devices = vec![(Node(0), Node(1), Element::Resistor(16.))];
        devices.extend([(Node(0), Node(2), Element::Resistor(448.)); 8]);
        for loss in [0., 2_f64.powi(-60)] {
            if loss > 0. {
                devices.push((GROUND, Node(0), Element::Resistor(loss.recip())));
            }
            let full = Mna::from_rlc(3, &devices, &[], &[(Node(0), GROUND)])?;
            let loads = full.shunts.as_ref().unwrap();
            assert_eq!(loads, &[loss, 0., 0.]);
            for workers in [1, 4, 8] {
                let common = project_laplacian(&full.g, loads, &[vec![1.; 3]], workers)?;
                assert_eq!(common.get(0, 0).to_bits(), loss.to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn grounded_wire_does_not_add_dc_loss_to_a_floating_wire() -> Result<()> {
        let mut devices = vec![(Node(0), Node(1), Element::Resistor(16.))];
        devices.extend([(Node(0), Node(2), Element::Resistor(448.)); 8]);
        devices.extend([
            (Node(3), Node(4), Element::Resistor(8.)),
            (Node(4), GROUND, Element::Resistor(8.)),
            (Node(2), Node(3), Element::Capacitor(1e-12)),
        ]);
        let ports = [(Node(0), GROUND), (Node(3), GROUND)];
        let full = Mna::from_rlc(5, &devices, &[], &ports)?;
        let omega = [0., 1., 1e3, 1e6, 1e7, 1e8, 1e9, 1e10];
        let run = |workers| -> Result<_> {
            let y = full.sweep(&omega, Response::Admittance, 0., workers)?;
            assert_eq!(y[0].matrix[0].re.to_bits(), 0.0_f64.to_bits());
            assert_eq!(y[0].matrix[3].re, 1. / 16.);
            assert!(y[7].matrix[1].im < 0.);
            Ok(y.iter()
                .flat_map(|s| &s.matrix)
                .map(|z| (z.re.to_bits(), z.im.to_bits()))
                .collect::<Vec<_>>())
        };
        let one = run(1)?;
        assert_eq!(one, run(4)?);
        assert_eq!(one, run(8)?);
        Ok(())
    }

    #[test]
    fn floating_rc_wire_preserves_common_mode_and_port_losses() -> Result<()> {
        let ports = [(Node(0), GROUND), (Node(3), GROUND)];
        let high = std::f64::consts::TAU * 1e10;
        let low = high * 1e-6;
        for (r, c) in [
            ([73., 7., 16.], [48., 65., 17., 14.]),
            ([72., 44., 18.], [6., 3., 7., 2.]),
            ([500., 2., 3.], [6., 3., 7., 2.]),
        ] {
            let mut devices = Vec::new();
            for (i, &ohms) in r.iter().enumerate() {
                devices.push((Node(i), Node(i + 1), Element::Resistor(ohms)));
            }
            for (i, &ff) in c.iter().enumerate() {
                devices.push((Node(i), GROUND, Element::Capacitor(ff * 1e-15)));
            }
            let full = Mna::from_rlc(4, &devices, &[], &ports)?;
            // At low frequency the capacitors take current in proportion
            // to their capacitance. Sum the losses on the three segments.
            let mut resistance = [0.; 4];
            for (i, &ohms) in r.iter().enumerate() {
                let f = c[..=i].iter().sum::<f64>() / c.iter().sum::<f64>();
                let current = [1. - f, -f];
                for (j, z) in resistance.iter_mut().enumerate() {
                    *z += ohms * current[j / 2] * current[j % 2];
                }
            }
            let run = |workers| -> Result<_> {
                let model = full.reduce(4, &[low, 0.65 * high], workers)?;
                let mut bits = vec![];
                for mna in [&full, &model.reduced] {
                    let samples = mna.sweep(&[low, high], Response::Impedance, 0., workers)?;
                    for (z, expected) in samples[0].matrix.iter().zip(resistance) {
                        assert!((z.re - expected).abs() < 1e-9, "{z:?} vs {expected}");
                    }
                    for s in samples {
                        bits.push(s.min_eigenvalue.to_bits());
                        for z in s.matrix {
                            bits.extend([z.re.to_bits(), z.im.to_bits()]);
                        }
                    }
                }
                Ok(bits)
            };
            let one = run(1)?;
            assert_eq!(one, run(4)?);
            assert_eq!(one, run(8)?);

            devices.push((Node(1), GROUND, Element::Resistor(-1e9)));
            assert!(Mna::from_rlc(4, &devices, &[], &ports).is_err());
            // Even after assembly, a negative shunt with positive diagonal
            // entries is distinguishable from stamp roundoff.
            let mut active = full.g.clone();
            active.add(1, 1, -1e-9);
            assert!(Mna::new(active, full.c, full.b).is_err());
        }
        Ok(())
    }

    #[test]
    fn capacitively_coupled_wires_keep_both_floating_modes() -> Result<()> {
        let full = Mna::from_rlc(
            4,
            &[
                (Node(0), Node(1), Element::Resistor(10.)),
                (Node(2), Node(3), Element::Resistor(12.)),
                (Node(1), Node(2), Element::Capacitor(2e-15)),
                (Node(0), GROUND, Element::Capacitor(4e-15)),
                (Node(1), GROUND, Element::Capacitor(3e-15)),
                (Node(2), GROUND, Element::Capacitor(1e-15)),
                (Node(3), GROUND, Element::Capacitor(3e-15)),
            ],
            &[],
            &[(Node(0), GROUND), (Node(3), GROUND)],
        )?;
        let low = std::f64::consts::TAU * 1e4;
        let model = full.reduce(4, &[low, low * 6.5e5], 4)?;
        for mna in [&full, &model.reduced] {
            let z = mna.sweep(&[low], Response::Impedance, 0., 1)?;
            // Invert the common-mode capacitance [[9, -2], [-2, 6]] fF.
            for (v, k) in z[0].matrix.iter().zip([6., 2., 2., 9.]) {
                assert!((-low * v.im * 1e-15 - k / 50.).abs() < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn redundant_ports_and_invariant_subspace_deflate() -> Result<()> {
        let u = vec![1., 1., 1., 0., 0., 0.];
        let w = vec![0., 0., 0., 1., 0., 0.];
        let mut sum = u.clone();
        axpy(&mut sum, 1., &w);
        let full = Mna::new(
            diagonal(&[1.; 6]),
            diagonal(&[1., 2., 3., 4., 5., 6.]),
            vec![u.clone(), u, sum, w],
        )?;
        let model = full.reduce(6, &[0.], 4)?;
        assert_eq!(model.block_widths, [2, 1, 1]);
        assert_eq!(model.reduced.states(), 4);
        assert!(gram_error(&model.basis) < 1e-13);
        assert!(moment_error(&full, &model.reduced, 0., 8)? < 1e-11);
        let omega = [0., 0.1, 1., 10.];
        let z = model.reduced.sweep(&omega, Response::Impedance, 1e-12, 4)?;
        for sample in z {
            assert_eq!(sample.matrix[..4], sample.matrix[4..8]);
            assert!(sample.min_eigenvalue.abs() < 1e-12);
        }
        assert!(model
            .reduced
            .sweep(&omega, Response::Admittance, 1e-12, 4)
            .is_err());
        Ok(())
    }

    // Fixed dimensions and ordering. Serialize both signs of zero, every
    // entry including structural zeros, and both quadratures of each phasor.
    fn realization(full: &Mna, workers: usize) -> Result<(Vec<u8>, String)> {
        let shifts = [0., 0., 0., 1e10, 1e10, 3e10, 3e10, 1e11];
        let model = full.reduce(32, &shifts, workers)?;
        let rom = &model.reduced;
        assert_eq!(model.block_widths, [4; 8]);
        for (shift, k) in [(0., 3), (1e10, 2), (3e10, 2), (1e11, 1)] {
            assert!(moment_error(full, rom, shift, k)? < 1e-11);
        }
        let mut bytes = vec![];
        let mut record = |x: f64| bytes.extend_from_slice(&x.to_le_bytes());
        for &x in model.basis.iter().flatten() {
            record(x);
        }
        let (g, c, b) = rom.blocks();
        for a in [g, c] {
            for i in 0..rom.states() {
                for j in 0..rom.states() {
                    record(a.get(i, j));
                }
            }
        }
        for &x in b.iter().flatten() {
            record(x);
        }
        let omega = [0., 1e5, 1e7, 1e8, 1e9, 1e10, 5e10, 1e11, 4e11];
        for response in [Response::Impedance, Response::Admittance] {
            for sample in rom.sweep(&omega, response, 0., workers)? {
                record(sample.min_eigenvalue);
                for z in sample.matrix {
                    record(z.re);
                    record(z.im);
                }
            }
        }
        let input: Vec<_> = (0..96)
            .map(|i| vec![f64::from(i < 48), i as f64 / 96., -0.5, (i % 5) as f64])
            .collect();
        for method in [Method::Trapezoidal, Method::Bdf2] {
            for x in rom
                .transient(5e-12, method, &input, workers)?
                .into_iter()
                .flatten()
            {
                record(x);
            }
        }
        let hash = portable_sha::hex(&portable_sha::sha256_bytes(&bytes));
        Ok((bytes, hash))
    }

    #[test]
    fn multipoint_mesh_d1_one_and_four_workers() -> Result<()> {
        let full = mesh()?;
        let (one, sha_one) = realization(&full, 1)?;
        let (four, sha_four) = realization(&full, 4)?;
        assert!(one == four, "one and four workers differ");
        assert_eq!(sha_one, sha_four);
        println!("PRIMA D1 1T = 4T, {} bytes, SHA-256 {sha_one}", one.len());
        Ok(())
    }

    #[test]
    fn analytic_ac_passivity_and_companions() -> Result<()> {
        // Unit current probes expose the inverse of this two-state pencil.
        let mut g = diagonal(&[2., 3.]);
        g.add(0, 1, 1.);
        g.add(1, 0, -1.);
        let full = Mna::new(g, diagonal(&[1., 2.]), vec![vec![1., 0.], vec![0., 1.]])?;
        let rom = full.reduce(2, &[0.], 1)?.reduced;
        let omega = [0., 0.5, 7., 13.];
        let z = rom.sweep(&omega, Response::Impedance, 0., 4)?;
        let y = rom.sweep(&omega, Response::Admittance, 0., 4)?;
        let one = Complex64::new(1., 0.);
        for (z, y) in z.iter().zip(&y) {
            let a = Complex64::new(2., z.omega);
            let d = Complex64::new(3., 2. * z.omega);
            for (x, exact) in z.matrix.iter().zip([d, one * -1., one, a]) {
                assert!((*x - exact / (a * d + one)).abs() < 1e-13);
            }
            for (x, exact) in y.matrix.iter().zip([a, one, one * -1., d]) {
                assert!((*x - exact).abs() < 1e-13);
            }
            assert!((y.min_eigenvalue - 4.).abs() < 1e-13);
        }
        // Real parts alone would miss this coherent negative eigenvalue.
        let j = Complex64::new(0., 1.5);
        assert!((hermitian_margin(&[one, j, j * -1., one], 2)? + 1.).abs() < 1e-14);

        let rc = Mna::new(diagonal(&[1.]), diagonal(&[1.]), vec![vec![1.]])?;
        let inputs = [vec![1.], vec![1.], vec![0.]];
        for (method, exact) in [
            (Method::Trapezoidal, [1. / 3., 7. / 9., 16. / 27.]),
            (Method::Bdf2, [0.5, 0.8, 0.54]),
        ] {
            let v = rc.transient(1., method, &inputs, 1)?;
            for (row, voltage) in v.iter().zip(exact) {
                assert!((row[0] - voltage).abs() < 1e-15);
            }
        }
        Ok(())
    }

    #[test]
    fn lossless_ports_at_dc_and_resonance() -> Result<()> {
        let ports = [(Node(0), GROUND)];
        let cap = (Node(0), GROUND, Element::Capacitor(1.));
        let floating = Mna::from_rlc(1, &[cap], &[], &ports)?
            .reduce(1, &[1.], 1)?
            .reduced;
        assert!(floating.sweep(&[0.], Response::Impedance, 0., 1).is_err());
        for y in floating.sweep(&[-2., 0., 2.], Response::Admittance, 0., 1)? {
            assert_eq!(y.matrix, [Complex64::new(0., y.omega)]);
            assert_eq!(y.min_eigenvalue, 0.);
        }

        // Parallel LC has Z = s/(1+s²). At resonance only Y is regular.
        let coil = (
            Node(0),
            GROUND,
            Element::Inductor {
                henries: 1.,
                series_ohms: 0.,
            },
        );
        let lc = Mna::from_rlc(1, &[cap, coil], &[], &ports)?
            .reduce(2, &[0.], 1)?
            .reduced;
        let (g, c, _) = lc.blocks();
        assert_eq!(g.get(0, 0), 0.);
        assert_eq!(g.get(1, 1), 0.);
        assert_eq!(g.get(0, 1), -g.get(1, 0));
        assert_eq!(c.get(0, 1), c.get(1, 0));
        assert!(lc.sweep(&[1.], Response::Impedance, 0., 1).is_err());
        let y = lc.sweep(&[1.], Response::Admittance, 0., 1)?;
        assert_eq!(y[0].matrix, [Complex64::default()]);
        Ok(())
    }

    #[test]
    fn invalid_pencils_and_requests_fail_closed() -> Result<()> {
        let ports = [(Node(0), GROUND)];
        for device in [
            Element::Resistor(-10.),
            Element::Capacitor(-1e-15),
            Element::Inductor {
                henries: -1e-12,
                series_ohms: 1.,
            },
            Element::Inductor {
                henries: 1e-12,
                series_ohms: -1.,
            },
        ] {
            let devices = [
                (Node(0), GROUND, Element::Resistor(1.)),
                (Node(0), GROUND, Element::Capacitor(1e-12)),
                (Node(0), GROUND, device),
            ];
            assert!(Mna::from_rlc(1, &devices, &[], &ports).is_err());
        }
        let eye = || diagonal(&[1., 1.]);
        let port = || vec![vec![1., 0.]];
        assert!(Mna::new(eye(), eye(), vec![]).is_err());
        assert!(Mna::new(eye(), eye(), vec![vec![0.; 2]]).is_err());
        assert!(Mna::new(eye(), eye(), vec![vec![1.]]).is_err());
        assert!(Mna::new(eye(), eye(), vec![vec![1., f64::NAN]]).is_err());
        assert!(Mna::new(diagonal(&[-1., 1.]), eye(), port()).is_err());
        for storage in [[-1e-15, 1.], [1., -1e-12]] {
            assert!(Mna::new(eye(), diagonal(&storage), port()).is_err());
        }
        let mut bad = eye();
        bad.add(0, 1, 1.1);
        assert!(Mna::new(eye(), bad.clone(), port()).is_err());
        bad.add(1, 0, 1.1);
        assert!(Mna::new(eye(), bad.clone(), port()).is_err());
        assert!(Mna::new(bad, eye(), port()).is_err());
        // Each two-coil minor is positive but the common mode is active.
        let mut coupled = diagonal(&[1.; 3]);
        for i in 0..3 {
            for j in 0..i {
                coupled.add(i, j, -0.6);
                coupled.add(j, i, -0.6);
            }
        }
        assert!(Mna::new(diagonal(&[1.; 3]), coupled, vec![vec![1.; 3]]).is_err());
        let mut malformed = eye();
        malformed.add(0, 2, 1.);
        assert!(Mna::new(malformed, eye(), port()).is_err());
        let mut laplacian = eye();
        laplacian.add(0, 1, -1.);
        laplacian.add(1, 0, -1.);
        let floating = Mna::new(laplacian, eye(), vec![vec![1., -1.]])?;
        assert!(floating.reduce(2, &[0.], 1).is_err());
        let model = floating.reduce(2, &[1.], 1)?;
        assert_eq!(model.reduced.states(), 1);
        assert!(floating.reduce(0, &[1.], 1).is_err());
        for shifts in [&[][..], &[-1.], &[f64::INFINITY], &[f64::NAN]] {
            assert!(floating.reduce(1, shifts, 1).is_err());
        }
        assert!(floating.reduce(1, &[1.], 0).is_err());
        assert!(floating
            .transient(0., Method::Bdf2, &[vec![1.]], 1)
            .is_err());
        assert!(floating.sweep(&[0.], Response::Impedance, 0., 1).is_err());
        Ok(())
    }
}
