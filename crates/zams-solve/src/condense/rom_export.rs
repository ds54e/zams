//! Certified RC export on the imaginary axis. The first p nodes are the
//! electrical ports, in pin and Touchstone order. All frequencies are in Hz.
//!
//! Use the DC lift and starting block of lanczos3d, with fully reorthogonalized
//! block PRIMA for the small export basis. The transient macro owns its private
//! Ritz vectors. Export needs the *physical* lift only during certification,
//! then keeps just resistors and rank-one capacitors on p + r coordinates.
//! No sampled fit, frequency-dependent basis or internal mesh in the artifact.

use super::super::lanczos3d::Border;
use super::{apply_ldl, finite_solution, PassiveSchur, CACHE_BYTES};
use crate::circuit::circuit_components::Components;
use crate::complex::ComplexSum;
use crate::linear::complex_ldl::{ComplexLdlWorkspace, ComplexSymPlan};
use crate::linear::ldl_railless::{LdlWorkspace, Plan};
use crate::linear::{parallel_indexed_jobs, two_sum, Matrix};
use crate::passive::{scattering_sigma_max, MAX_PORTS};
use crate::{error, Complex64 as C, Result};
use std::f64::consts::TAU;
use std::fmt::Write;
use std::sync::{Arc, OnceLock};

type Columns = Vec<Vec<f64>>;
type Products = Vec<(f64, f64)>;

fn dot(x: &[f64], y: &[f64]) -> f64 {
    debug_assert_eq!(x.len(), y.len());
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn axpy(dst: &mut [f64], scale: f64, src: &[f64]) {
    debug_assert_eq!(dst.len(), src.len());
    for (a, b) in dst.iter_mut().zip(src) {
        *a += scale * b;
    }
}

fn norm(x: &[f64]) -> f64 {
    let squared = dot(x, x);
    if squared.is_normal() {
        squared.sqrt()
    } else {
        x.iter().fold(0., |s, &v| s.hypot(v))
    }
}

fn square(n: usize, mut entry: impl FnMut(usize, usize) -> f64) -> Result<Columns> {
    let mut m = vec![vec![0.; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let v = entry(i, j);
            m[i][j] = v;
            m[j][i] = v;
        }
        finite_solution(&m[i])?;
    }
    Ok(m)
}

fn gamma(ops: usize) -> f64 {
    let u = (ops + 4) as f64 * f64::EPSILON;
    u / (1. - u)
}

// A clamped row has the exact sum of its branch weights as its diagonal.
// That sum need not be representable as a single f64. Keep the stored stamp
// for LDL and bound the diagonal change separately for each physical unit.
struct Stamp<'a> {
    matrix: &'a Matrix,
    diagonal_error: Vec<f64>,
    product_error: f64,
}

impl Stamp<'_> {
    fn product(&self, x: &[f64], scale: f64) -> Vec<f64> {
        self.diagonal_error
            .iter()
            .enumerate()
            .map(|(i, &delta)| {
                let value = if delta == 0. {
                    self.matrix.boundary_product(i, x)
                } else {
                    // A constant voltage gives exactly zero branch current.
                    self.matrix
                        .row(i)
                        .iter()
                        .map(|&(j, v)| v * (x[j] - x[i]))
                        .sum()
                };
                scale * value
            })
            .collect()
    }
}

fn validate<'a>(a: &'a Matrix, mut graph: Option<&mut Components>) -> Result<Stamp<'a>> {
    let mut diagonal_error = Vec::with_capacity(a.dim());
    let mut width = 0;
    let mut peak = 0_f64;
    let mut shift = 0_f64;
    for i in 0..a.dim() {
        let diag = a.get(i, i);
        let mut sum = diag;
        let mut off = 0.;
        let mut tail = 0.;
        let mut uncertainty = 0.;
        for &(j, v) in a.row(i) {
            if j >= a.dim() || !v.is_finite() || (j != i && v > 0.) || a.get(j, i) != v {
                return Err(error("expected a finite reciprocal nodal RC stamp"));
            }
            if j != i {
                off -= v;
                if j < i && v < 0. {
                    if let Some(sets) = graph.as_deref_mut() {
                        sets.join(i, j);
                    }
                }
                let (s, lo) = two_sum(sum, v);
                sum = s;
                let (t, lost) = two_sum(tail, lo);
                tail = t;
                uncertainty += lost.abs();
            }
        }
        // Enclose the exact row sum, including the last low word. Doubling
        // the accumulated losses covers their rounding under the size budget.
        let (shunt, lost) = two_sum(sum, tail);
        let radius = 2. * (uncertainty + lost.abs());
        let (lower, upper) = if radius == 0. {
            (shunt, shunt)
        } else {
            ((shunt - radius).next_down(), (shunt + radius).next_up())
        };
        finite_solution(&[off, lower, upper])?;
        let slack = 64. * f64::EPSILON * off;
        let delta = if lower > slack {
            if let Some(sets) = graph.as_deref_mut() {
                sets.join(i, a.dim());
            }
            0.
        } else if lower >= -slack && upper <= slack {
            lower.abs().max(upper.abs())
        } else {
            return Err(error("negative or unresolved RC shunt"));
        };
        diagonal_error.push(delta);
        shift = shift.max(delta);
        peak = peak.max(diag + off);
        width = width.max(a.row(i).len());
    }
    // ||D||_2 = max |D_ii| for the clamped diagonal correction. Charge it
    // once per product, plus rounding on the corrected stamp (including the
    // branch differences and frequency scaling). Symmetry bounds || |A+D| ||_2
    // by ||A||_inf + ||D||_2.
    let product_error = shift + gamma(width + 2) * (peak + shift);
    Ok(Stamp {
        matrix: a,
        diagonal_error,
        product_error,
    })
}

// If no port has a DC path to another port or ground, the exact DC lift
// is constant on each resistive component. Preserve the zero moment exactly
// so the band certificate can divide out the common zero at the origin.
fn open_lift(mut sets: Components, n: usize, ports: usize) -> Option<Vec<usize>> {
    let ground = sets.root(n);
    let mut owner = vec![n; n + 1];
    for i in 0..ports {
        let k = sets.root(i);
        if k == ground || owner[k] != n {
            return None;
        }
        owner[k] = i;
    }
    Some((ports..n).map(|i| owner[sets.root(i)]).collect())
}

// The Z-matrix Gii has lambda_min >= min_i (Gii w)_i / w_i for
// any positive w. Account for rounding even if the LDL solve was poor.
fn coercivity(g: &Matrix, w: &[f64], diagonal_error: &[f64]) -> Result<f64> {
    let mut alpha = f64::INFINITY;
    for (i, &v) in w.iter().enumerate() {
        let row = g.row(i);
        let mag: f64 = row.iter().map(|&(j, a)| (a * w[j]).abs()).sum();
        let lower = g.boundary_product(i, w) - gamma(row.len()) * mag;
        let bound = (lower.next_down() / v).next_down();
        // (D w)_i / w_i = D_ii. A discarded positive residue must not
        // certify an otherwise floating interior.
        let bound = (bound - diagonal_error[i]).next_down();
        if !(v > 0. && bound.is_normal() && bound > 0.) {
            return Err(error("unresolved or floating resistive interior"));
        }
        alpha = alpha.min(bound);
    }
    Ok(alpha)
}

// Columns of U = [I 0; -X Q], and their full, unpartitioned products.
// Scale time by Omega so t = j omega / Omega satisfies |t| <= 1.
struct Lift {
    u: Vec<f64>,
    g: Vec<f64>,
    t: Vec<f64>,
}

impl Lift {
    fn new(g: &Stamp<'_>, c: &Stamp<'_>, omega: f64, u: Vec<f64>) -> Result<Self> {
        let gu = g.product(&u, 1.);
        let t = c.product(&u, omega);
        finite_solution(&gu)?;
        finite_solution(&t)?;
        Ok(Self { u, g: gu, t })
    }
}

impl PassiveSchur {
    /// Reduce a boundary-first RC mesh for `0..=f_max` Hz. Supply symmetric
    /// nodal stamps with nonnegative branches and shunts. Row sums within
    /// 64 machine epsilons of zero relative to the branch sum are interpreted
    /// as zero shunts, including at DC. The interior must be DC solvable.
    /// Each block adds at most `ports` states. The tolerance bounds relative
    /// spectral admittance error for this passive network throughout the band.
    ///
    /// Up to 64 common-ground ports and 512 total projected coordinates.
    /// The returned model owns its data and has no simulation history.
    pub fn export_rc(
        g: &Matrix,
        c: &Matrix,
        ports: usize,
        f_max: f64,
        tolerance: f64,
        max_blocks: usize,
        workers: usize,
    ) -> Result<RcRom> {
        let omega = (TAU * f_max).next_up();
        let n = g.dim();
        if n != c.dim()
            || !(1..n).contains(&ports)
            || ports > MAX_PORTS
            || !(f_max.is_normal() && f_max > 0. && omega.is_finite())
            || !(tolerance > 0. && tolerance < 1.)
            || max_blocks == 0
            || workers == 0
        {
            return Err(error("invalid RC export partition, band or budget"));
        }
        let size = ports.saturating_mul(max_blocks.saturating_add(1)).min(n);
        if size > 512 || n.saturating_mul(6 * size * size_of::<f64>()) > CACHE_BYTES {
            return Err(error("RC export basis exceeds budget"));
        }
        let mut sets = Components::new(n + 1);
        let g = validate(g, Some(&mut sets))?;
        let c = validate(c, None)?;
        let ground = sets.root(n);
        let grounded: Vec<_> = (0..ports).map(|i| sets.root(i) == ground).collect();
        let open = open_lift(sets, n, ports);
        let (gi, gb) = Border::split(g.matrix, ports)?;
        // Symmetric CSR supplies the full CSC in caller order.
        let mut ptr = Vec::with_capacity(gi.dim() + 1);
        ptr.push(0);
        let mut rows = Vec::with_capacity(gi.nnz());
        let mut values = Vec::with_capacity(gi.nnz());
        for i in 0..gi.dim() {
            for &(j, v) in gi.row(i) {
                rows.push(j);
                values.push(v);
            }
            ptr.push(values.len());
        }
        let plan = Plan::build_interior(gi.dim(), &ptr, &rows)
            .map_err(|_| error("invalid RC interior pattern"))?;
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&values, &mut ws)
            .map_err(|_| error("singular RC interior"))?;
        let solve = |x: &mut [f64]| {
            apply_ldl(&plan, &ws, x)?;
            finite_solution(x)
        };
        let mut w = vec![1.; gi.dim()];
        solve(&mut w)?;
        let alpha = coercivity(&gi, &w, &g.diagonal_error[ports..])?;

        let mut lift = Vec::with_capacity(size);
        for (i, col) in gb.ib.iter().enumerate() {
            let mut u = vec![0.; n];
            u[i] = 1.;
            if let Some(owners) = &open {
                for (v, &owner) in u[ports..].iter_mut().zip(owners) {
                    *v = f64::from(owner == i);
                }
            } else {
                axpy(&mut u[ports..], -1., col);
                solve(&mut u[ports..])?;
            }
            let mut dc = Lift::new(&g, &c, omega, u)?;
            if open.is_some() {
                dc.g.fill(0.);
            }
            lift.push(dc);
        }
        // Starting with (T P)_i includes capacitive taps even at ports
        // without DC excitation. All sums have a worker-independent order.
        let mut first = 0;
        let mut products = vec![Products::new(); size];
        for block in 0..max_blocks {
            let end = lift.len();
            let mut panel = vec![vec![0.; n]; end - first];
            parallel_indexed_jobs(panel.iter_mut(), workers, |j, u| {
                u[ports..].copy_from_slice(&lift[first + j].t[ports..]);
                solve(&mut u[ports..])
            })?;
            for mut u in panel {
                if lift.len() == n {
                    break;
                }
                let initial = dot(&u, &g.product(&u, 1.));
                for _ in 0..2 {
                    for q in &lift[ports..] {
                        let weight = dot(&q.g, &u);
                        axpy(&mut u[ports..], -weight, &q.u[ports..]);
                    }
                }
                let energy = dot(&u, &g.product(&u, 1.));
                finite_solution(&[energy, initial])?;
                if energy <= 128. * f64::EPSILON * initial.abs() {
                    continue;
                }
                let scale = energy.sqrt();
                for v in &mut u[ports..] {
                    *v /= scale;
                }
                lift.push(Lift::new(&g, &c, omega, u)?);
            }
            // Lifts are immutable once appended. Keep both triangles because
            // certification measures the rounding defect in each direction.
            for (row, q) in products.iter_mut().zip(&lift) {
                for col in &lift[row.len()..] {
                    row.push((dot(&q.u, &col.g), dot(&q.u, &col.t)));
                }
            }
            let candidate = RcRom::project(&lift, &products, &grounded, f_max, omega)?;
            let bound = candidate.certify(&lift, &products, &g, &c, alpha, open.is_some())?;
            if bound <= tolerance {
                return Ok(RcRom {
                    relative_bound: bound,
                    ..candidate
                });
            }
            if block + 1 == max_blocks || lift.len() == n || lift.len() == end {
                return Err(error(format!(
                    "RC spectral error bound {bound:e} exceeds {tolerance:e}"
                )));
            }
            first = end;
        }
        Err(error("exhausted RC export basis"))
    }
}

// Pivoted Cholesky with a checked null space. A small skipped remainder
// belongs to the projection discrepancy in certify(), including rank loss.
fn psd_factors(mut a: Columns) -> Result<Columns> {
    let n = a.len();
    let mut factors = vec![];
    let peak = (0..n).map(|i| a[i][i]).fold(0., f64::max);
    let floor = 32. * gamma(n) * peak;
    while let Some(k) = (0..n).max_by(|&i, &j| a[i][i].total_cmp(&a[j][j])) {
        let pivot = a[k][k];
        if pivot <= floor {
            if a.iter()
                .flatten()
                .any(|x| !x.is_finite() || x.abs() > 2. * floor)
            {
                return Err(error("indefinite reduced RC matrix"));
            }
            break;
        }
        let root = pivot.sqrt();
        let mut col: Vec<_> = a[k].iter().map(|x| x / root).collect();
        col[k] = root;
        finite_solution(&col)?;
        for (i, row) in a.iter_mut().enumerate() {
            axpy(row, -col[i], &col);
            row[k] = 0.;
        }
        a[k].fill(0.);
        factors.push(col);
    }
    Ok(factors)
}

struct Resistor {
    i: usize,
    j: Option<usize>,
    ohms: f64,
}

struct Capacitor {
    turns: Vec<f64>,
    farads: f64,
}

/// Immutable certified multiport. G_r = diag(G_dc,I) and Omega C_r = T.
/// The port block is a resistor graph. Each capacitor contributes c a a^T,
/// so no pole can enter the open right half-plane, even for singular C_r.
pub struct RcRom {
    // SPICE-only exports never need either symbolic frequency plan.
    plans: OnceLock<Result<[Arc<ComplexSymPlan>; 2]>>,
    g_dc: Columns,
    t: Columns,
    resistors: Vec<Resistor>,
    capacitors: Vec<Capacitor>,
    f_max: f64,
    omega: f64,
    relative_bound: f64,
}

impl RcRom {
    pub fn ports(&self) -> usize {
        self.g_dc.len()
    }

    pub fn order(&self) -> usize {
        self.t.len() - self.ports()
    }

    /// Upper bound on ||Y_rom - Y_exact||_2 / ||Y_exact||_2 for the
    /// realized pencil. At an open DC point both admittances are zero.
    pub fn relative_bound(&self) -> f64 {
        self.relative_bound
    }

    fn project(
        lift: &[Lift],
        products: &[Products],
        grounded: &[bool],
        f_max: f64,
        omega: f64,
    ) -> Result<Self> {
        let ports = grounded.len();
        let dc = square(ports, |i, j| products[i][j].0)?;
        let mut resistors = vec![];
        let mut g_dc = vec![vec![0.; ports]; ports];
        for (i, row) in dc.iter().enumerate() {
            let slack = gamma(lift[i].u.len()) * row.iter().map(|x| x.abs()).sum::<f64>();
            let branches = row[..i].iter().enumerate().map(|(j, &v)| (Some(j), -v));
            // Preserve a floating component's common mode even when other
            // ports have a DC path to ground. certify() charges the discrepancy.
            let shunt = grounded[i].then(|| (None, row.iter().sum()));
            for (j, g) in branches.chain(shunt) {
                if g < -slack {
                    return Err(error("negative reduced conductance"));
                }
                if g <= 0. {
                    continue;
                }
                let ohms = g.recip();
                if !ohms.is_normal() {
                    return Err(error("unrepresentable reduced resistance"));
                }
                resistors.push(Resistor { i, j, ohms });
                let value = ohms.recip();
                g_dc[i][i] += value;
                if let Some(j) = j {
                    g_dc[j][j] += value;
                    g_dc[i][j] = -value;
                    g_dc[j][i] = -value;
                }
            }
        }
        let projected = square(lift.len(), |i, j| products[i][j].1)?;
        let mut capacitors = vec![];
        for mut turns in psd_factors(projected)? {
            let peak = turns.iter().map(|x| x.abs()).fold(0., f64::max);
            let farads = peak * peak / omega;
            if !(farads.is_normal() && farads > 0.) {
                return Err(error("unrepresentable reduced capacitance"));
            }
            for a in &mut turns {
                *a /= peak;
            }
            capacitors.push(Capacitor { turns, farads });
        }
        // Rebuild using exactly the values serialized in the netlist.
        // Accumulate adjacent entries together, retaining sum's -0 seed,
        // multiplication order and capacitor order for every entry.
        let mut t = vec![vec![-0.; lift.len()]; lift.len()];
        for i in 0..lift.len() {
            for cap in &capacitors {
                let scale = (omega * cap.farads) * cap.turns[i];
                axpy(&mut t[i][..=i], scale, &cap.turns[..=i]);
            }
            finite_solution(&t[i][..=i])?;
            for j in 0..i {
                t[j][i] = t[i][j];
            }
        }
        Ok(Self {
            plans: OnceLock::new(),
            g_dc,
            t,
            resistors,
            capacitors,
            f_max,
            omega,
            relative_bound: f64::INFINITY,
        })
    }

    /// Emit one grounded .subckt with pins p1..pN. Each pair of VCCSs is
    /// skew-symmetric, hence power neutral. KCL at w enforces v(d) = a^T v.
    /// KCL at d returns the capacitor current to the ports multiplied by a.
    pub fn spice(&self, name: &str) -> Result<String> {
        if !name.starts_with(|c: char| c.is_ascii_alphabetic())
            || !name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
        {
            return Err(error("invalid RC subcircuit name"));
        }
        let p = self.ports();
        let label = |i: usize| {
            if i < p {
                format!("p{}", i + 1)
            } else {
                format!("q{}", i - p + 1)
            }
        };
        let nodes: Vec<_> = (0..self.t.len()).map(label).collect();
        let node = |i: usize| nodes[i].as_str();
        let mut text = format!(".subckt {name}");
        for i in 0..p {
            write!(text, " {}", node(i)).unwrap();
        }
        writeln!(
            text,
            "\n* DC through {:e} Hz, relative Y bound {:e}",
            self.f_max, self.relative_bound
        )
        .unwrap();
        for (k, r) in self.resistors.iter().enumerate() {
            let other = r.j.map_or("0", node);
            writeln!(text, "Rp{k} {} {other} {:e}", node(r.i), r.ohms).unwrap();
        }
        for i in 1..=self.order() {
            writeln!(text, "Rq{i} q{i} 0 1").unwrap();
        }
        for (k, cap) in self.capacitors.iter().enumerate() {
            writeln!(text, "C{k} d{k} 0 {:e}", cap.farads).unwrap();
            writeln!(text, "Gd{k} 0 d{k} w{k} 0 1\nGw{k} w{k} 0 d{k} 0 1").unwrap();
            for (i, &a) in cap.turns.iter().enumerate() {
                if a != 0. {
                    let pin = node(i);
                    writeln!(
                        text,
                        "Ga{k}_{i} 0 w{k} {pin} 0 {a:e}\nGb{k}_{i} {pin} 0 w{k} 0 {a:e}"
                    )
                    .unwrap();
                }
            }
        }
        writeln!(text, ".ends {name}").unwrap();
        Ok(text)
    }
}

impl RcRom {
    // H = T_qq, B = T_qp, Z = t (I + t H)^-1 B. For any trailing principal
    // block J, ||(I + t H_JJ)^-1|| <= 1 on j omega. Bound the rows of Z/|t|
    // in basis order, retaining the decay along the Krylov chain. The bound
    // uses every computed entry, even outside the block tridiagonal.
    fn state_bounds(&self, round: impl Fn(usize, usize) -> f64) -> Result<Vec<f64>> {
        let p = self.ports();
        let m = self.t.len();
        let entry = |i: usize, j: usize| self.t[i][j].abs() + round(i, j);
        let mut weights = vec![1.; p];
        let mut limit = f64::INFINITY;
        for i in p..m {
            let tail = |j| (i..m).fold(0_f64, |s, k| s.hypot(entry(k, j)));
            let mut bound = (0..p).map(tail).fold(0., f64::hypot);
            for (j, &w) in weights.iter().enumerate().skip(p) {
                bound += tail(j) * w;
            }
            finite_solution(&[bound])?;
            limit = limit.min(bound * (1. + gamma(4 * m)));
            weights.push(limit);
        }
        Ok(weights)
    }

    // Let V = [I; -Z], M = G + t Omega C, R = (M U V)_interior.
    // Completing the square (ordinary transpose, not Hermitian) gives
    //
    //   Y_exact - Y_rom = V' (U' M U - M_rom) V - R' M_ii^-1 R.
    //
    // ||M_ii^-1||_2 <= 1/alpha. For A = M U, expand the residual using
    // Z = t B - t H Z to expose the cancellation of matched moments:
    //
    // R = GP + t (TP - GQ B) - t (TQ - GQ H) Z   (interior rows only).
    //
    // Everything below is independent of frequency. Charge the full measured
    // defects, sparse products, dense dot products, and R/C reconstruction.
    fn certify(
        &self,
        lift: &[Lift],
        products: &[Products],
        g: &Stamp<'_>,
        c: &Stamp<'_>,
        alpha: f64,
        open: bool,
    ) -> Result<f64> {
        let p = self.ports();
        let m = lift.len();
        let n = g.matrix.dim();
        let ge = g.product_error;
        let te = c.product_error * self.omega;
        let root: Vec<_> = (0..m).map(|i| self.t[i][i].sqrt()).collect();
        let cap_round = |i: usize, j: usize| gamma(m + 4) * root[i] * root[j];
        let w = self.state_bounds(cap_round)?;
        let un: Vec<_> = lift.iter().map(|v| norm(&v.u)).collect();
        let gn: Vec<_> = lift.iter().map(|v| norm(&v.g)).collect();
        let mut mismatch = 0.;
        let mut residual = 0.;
        let mut r = Vec::with_capacity(n - p);
        for (j, col) in lift.iter().enumerate() {
            let tn = norm(&col.t);
            r.clear();
            r.extend_from_slice(&col.t[p..]);
            let mut rounding = un[j] * te + gamma(m) * tn;
            if j < p && !open {
                residual += norm(&col.g[p..]) + un[j] * ge;
            }
            for (i, row) in lift.iter().enumerate() {
                let t = self.t[i][j];
                let dt = cap_round(i, j);
                if i >= p {
                    axpy(&mut r, -t, &row.g[p..]);
                    rounding += (t.abs() + dt) * (un[i] * ge + gamma(m) * gn[i]) + dt * gn[i];
                }
                let gij = if i < p && j < p {
                    self.g_dc[i][j]
                } else {
                    f64::from(i == j)
                };
                let (ug, ut) = products[i][j];
                let dg = (ug - gij).abs()
                    + gamma(p) * gij.abs()
                    + un[i] * (ge * un[j] + gamma(n) * gn[j]);
                let dc = (ut - t).abs() + dt + un[i] * (te * un[j] + gamma(n) * tn);
                mismatch += w[i] * w[j] * (dg + dc);
            }
            residual += w[j] * (norm(&r) + rounding);
        }
        // Re Y_rom >= G_dc. For open DC ports GP vanishes
        // identically, so divide both sides by |t| (DC is exactly zero).
        // T >= 0 implies Im Y_rom / |t| >= T_pp / (1 + ||H||^2).
        let mut scale = (0..p).map(|i| self.g_dc[i][i]).fold(0., f64::max);
        if open {
            let h = self.t[p..]
                .iter()
                .map(|row| row[p..].iter().map(|v| v.abs()).sum())
                .fold(0., f64::max);
            scale = (0..p).map(|i| self.t[i][i]).fold(0., f64::max) / (1. + h * h);
        }
        // Guard accumulation of scalar bounds and the rounded denominator.
        let guard = 1. + 16. * gamma(n + m * m);
        let absolute = guard * (mismatch + (residual / alpha.sqrt()).powi(2));
        let lower = scale / guard - absolute;
        finite_solution(&[absolute, scale])?;
        if lower <= 0. {
            // A larger Krylov space can still give a positive lower bound.
            return Ok(f64::INFINITY);
        }
        let relative = (absolute / lower).next_up();
        if !(relative.is_finite() && relative >= 0.) {
            return Err(error("unresolved RC spectral error certificate"));
        }
        Ok(relative)
    }
}

/// Complex symmetric port matrices in row-major order, with real reference
/// impedance common to all ports. Admittances are in siemens.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RcPoint {
    pub frequency_hz: f64,
    pub y: Vec<C>,
    pub s: Vec<C>,
    pub sigma_max: f64,
}

// The upper triangle is dense and frequency independent. Share its symbolic
// analysis across jobs, each with private factors and excitation columns.
fn dense_plan(n: usize) -> Result<Arc<ComplexSymPlan>> {
    let ptr: Vec<_> = (0..=n).map(|j| j * (j + 1) / 2).collect();
    let mut rows = Vec::with_capacity(ptr[n]);
    for j in 0..n {
        rows.extend(0..=j);
    }
    ComplexSymPlan::build_interior(n, &ptr, &rows)
        .map_err(|_| error("invalid RC frequency pattern"))
}

struct Solve<'a> {
    plan: &'a Arc<ComplexSymPlan>,
    ws: ComplexLdlWorkspace,
    values: Vec<C>,
    rhs: Vec<Vec<C>>,
}

impl<'a> Solve<'a> {
    fn new(plan: &'a Arc<ComplexSymPlan>, ports: usize) -> Self {
        Self {
            plan,
            ws: ComplexLdlWorkspace::new(plan),
            values: Vec::with_capacity(plan.expected_values()),
            rhs: vec![vec![C::default(); plan.dim()]; ports],
        }
    }
}

// Both I + j x H and I + Z0 Y are strictly accretive.
fn solve_symmetric(
    work: &mut Solve<'_>,
    a: impl Fn(usize, usize) -> C,
    b: impl Fn(usize, usize) -> C,
) -> Result<()> {
    let plan = work.plan;
    let ws = &mut work.ws;
    let values = &mut work.values;
    let n = plan.dim();
    if n == 0 {
        return Ok(());
    }
    values.clear();
    for j in 0..n {
        values.extend((0..=j).map(|i| a(i, j)));
    }
    plan.factor_into(values, ws)
        .map_err(|_| error("RC frequency factor failed"))?;
    for (k, col) in work.rhs.iter_mut().enumerate() {
        for (i, v) in col.iter_mut().enumerate() {
            *v = b(i, k);
        }
        plan.apply_into(ws, col)
            .map_err(|_| error("RC frequency solve failed"))?;
        // Both inverses are contractions. A small relative RHS residual
        // therefore also controls absolute solution error in RHS units.
        let mut residual = 0_f64;
        let mut scale = 0_f64;
        let mut terms = 0_f64;
        for i in 0..n {
            let v = b(i, k);
            let mut r = v;
            let mut row = 0.;
            for (j, &x) in col.iter().enumerate() {
                let ax = a(i, j) * x;
                r -= ax;
                row += ax.re.abs() + ax.im.abs();
            }
            residual = residual.hypot(r.abs());
            scale = scale.hypot(v.abs());
            terms = terms.hypot(row);
        }
        // Across a low-resistance strap the individual Z0 Y x terms can
        // dwarf the excitation. Even a zero rounded residual is unreliable
        // when the dot product's roundoff exceeds the RHS error budget.
        let tolerance = 128. * gamma(n) * scale;
        if residual > tolerance || gamma(n) * terms > tolerance {
            let mut rhs = Vec::with_capacity(n);
            for i in 0..n {
                let mut r = ComplexSum::from(b(i, k));
                for (j, &x) in col.iter().enumerate() {
                    r.add_product(a(i, j), x * -1.);
                }
                rhs.push(r.value());
            }
            let mut correction = rhs.clone();
            plan.apply_into(ws, &mut correction)
                .map_err(|_| error("RC frequency refinement failed"))?;
            // Check b - A(x + dx) as (b - Ax) - A dx before the final
            // rounding of x + dx can reintroduce the large cancellation.
            residual = 0.;
            for (i, r) in rhs.into_iter().enumerate() {
                let error = correction
                    .iter()
                    .enumerate()
                    .fold(r, |r, (j, &d)| r - a(i, j) * d);
                residual = residual.hypot(error.abs());
                col[i] += correction[i];
            }
        }
        if !(scale.is_finite() && terms.is_finite() && residual <= tolerance) {
            return Err(error("unresolved RC frequency solution"));
        }
    }
    Ok(())
}

fn scattering_in(y: &[C], p: usize, z0: f64, work: &mut Solve<'_>) -> Result<(Vec<C>, f64)> {
    if !(z0 > 0. && z0.is_normal()) {
        return Err(error("expected a positive finite reference impedance"));
    }
    let identity = |i, j| C::new(f64::from(i == j), 0.);
    let a = |i: usize, j: usize| identity(i, j) + y[i * p + j] * z0;
    solve_symmetric(work, a, identity)?;
    let inv = &work.rhs;
    let mut s = vec![C::default(); p * p];
    for i in 0..p {
        for j in 0..=i {
            // 2 (I + Z0 Y)^-1 - I. Enforce exact reciprocity before auditing.
            let v = inv[i][j] + inv[j][i] - identity(i, j);
            s[i * p + j] = v;
            s[j * p + i] = v;
        }
    }
    let sigma = scattering_sigma_max(p, &s)?;
    if !(sigma.is_finite() && sigma <= 1. + 1e-12) {
        return Err(error("non-passive RC scattering response"));
    }
    Ok((s, sigma))
}

#[cfg(test)]
fn scattering(y: &[C], p: usize, z0: f64) -> Result<(Vec<C>, f64)> {
    scattering_in(y, p, z0, &mut Solve::new(&dense_plan(p)?, p))
}

// Each lane owns its numeric factors. Only extrema cross frequency jobs.
pub(super) fn modal_sweep(
    dc: &[Vec<f64>],
    cinf: &[Vec<f64>],
    modes: &[(f64, Vec<f64>)],
    spec: &super::modal::ModalRomCertSpec<'_>,
) -> Result<(f64, f64)> {
    if spec.frequencies_hz.is_empty() || spec.workers == 0 {
        return Err(error("modal sweep requires frequencies and workers"));
    }
    let p = dc.len();
    let plan = dense_plan(p)?;
    let lanes = spec.workers.min(spec.frequencies_hz.len()).min(MAX_PORTS);
    let initial = (f64::INFINITY, 0_f64);
    let mut extrema = vec![initial; lanes];
    parallel_indexed_jobs(extrema.iter_mut(), lanes, |lane, bounds| {
        let mut work = Solve::new(&plan, p);
        let mut y = vec![C::default(); p * p];
        for &hz in spec.frequencies_hz[lane..].iter().step_by(lanes) {
            let w = TAU * hz;
            if !(w.is_finite() && w >= 0.) {
                return Err(error("invalid modal frequency"));
            }
            for i in 0..p {
                for j in 0..p {
                    y[i * p + j] = C::new(dc[i][j], w * cinf[i][j]);
                }
            }
            for (rate, u) in modes {
                let gain = C::new(0., w) / C::new(*rate, w);
                for i in 0..p {
                    for j in 0..p {
                        y[i * p + j] += gain * (u[i] * u[j]);
                    }
                }
            }
            // Reciprocity makes Y + Yᴴ real symmetric.
            let h = square(p, |i, j| 2. * y[i * p + j].re)?;
            let least = super::modal::min_eigenvalue(h)?;
            let (_, sigma) = scattering_in(&y, p, spec.z0, &mut work)?;
            finite_solution(&[least, sigma])?;
            if !(least >= -spec.passivity_tol && sigma <= 1. + spec.passivity_tol) {
                return Err(error("non-passive modal frequency response"));
            }
            bounds.0 = bounds.0.min(least);
            bounds.1 = bounds.1.max(sigma);
        }
        Ok(())
    })?;
    Ok(extrema
        .into_iter()
        .fold(initial, |(a, b), (x, y)| (a.min(x), b.max(y))))
}

impl RcRom {
    /// Evaluate only in the certified band. None selects 50 ohms.
    pub fn evaluate(&self, hz: f64, z0: Option<f64>) -> Result<RcPoint> {
        let mut points = [RcPoint::default()];
        self.fill(&[hz], z0.unwrap_or(50.), 1, &mut points)?;
        let [point] = points;
        Ok(point)
    }

    fn evaluate_in(&self, hz: f64, z0: f64, work: &mut [Solve<'_>; 2]) -> Result<RcPoint> {
        let [state, port] = work;
        let x = TAU * hz / self.omega;
        let p = self.ports();
        solve_symmetric(
            state,
            |i, j| C::new(f64::from(i == j), x * self.t[p + i][p + j]),
            |i, j| C::new(self.t[j][p + i], 0.),
        )?;
        let z = &state.rhs;
        let mut y = vec![C::default(); p * p];
        for i in 0..p {
            for j in 0..=i {
                let mut v = C::new(self.g_dc[i][j], x * self.t[i][j]);
                for (&b, &u) in self.t[i][p..].iter().zip(&z[j]) {
                    v += u * (x * x * b);
                }
                y[i * p + j] = v;
                y[j * p + i] = v;
            }
        }
        // The Hermitian part of reciprocal Y is the real symmetric part.
        psd_factors(square(p, |i, j| y[i * p + j].re)?)?;
        let (s, sigma_max) = scattering_in(&y, p, z0, port)?;
        Ok(RcPoint {
            frequency_hz: hz,
            y,
            s,
            sigma_max,
        })
    }

    fn fill(&self, hz: &[f64], z0: f64, workers: usize, points: &mut [RcPoint]) -> Result<()> {
        if hz
            .iter()
            .any(|f| !(0. ..=self.f_max).contains(f) || f.is_subnormal())
        {
            return Err(error("frequency outside certified RC band"));
        }
        let plans = self
            .plans
            .get_or_init(|| Ok([dense_plan(self.order())?, dense_plan(self.ports())?]))
            .as_ref()
            .map_err(Clone::clone)?;
        let width = hz.len().div_ceil(workers);
        parallel_indexed_jobs(points.chunks_mut(width), workers, |j, chunk| {
            let mut work = plans.each_ref().map(|plan| Solve::new(plan, self.ports()));
            for (point, &f) in chunk.iter_mut().zip(&hz[j * width..]) {
                *point = self.evaluate_in(f, z0, &mut work)?;
            }
            Ok(())
        })
    }

    pub fn sweep(&self, hz: &[f64], z0: Option<f64>, workers: usize) -> Result<Vec<RcPoint>> {
        if hz.is_empty() || workers == 0 || hz.windows(2).any(|w| w[0] >= w[1]) {
            return Err(error(
                "expected increasing RC sweep frequencies and positive worker count",
            ));
        }
        let mut points = vec![RcPoint::default(); hz.len()];
        self.fill(hz, z0.unwrap_or(50.), workers, &mut points)?;
        Ok(points)
    }

    /// Touchstone 1.1 full matrix, RI, Hz. Two-port order is 11,21,12,22.
    /// For larger networks each row starts on a new line, four pairs per line.
    pub fn touchstone(&self, hz: &[f64], z0: Option<f64>, workers: usize) -> Result<String> {
        let points = self.sweep(hz, z0, workers)?;
        let mut text = format!("# Hz S RI R {}\n", z0.unwrap_or(50.));
        let p = self.ports();
        let mut pairs = vec![0..0; p * p];
        for mut point in points {
            write!(text, "{:e}", point.frequency_hz).unwrap();
            if p == 2 {
                point.s.swap(1, 2);
            }
            for (i, row) in point.s.chunks(if p == 2 { 4 } else { p }).enumerate() {
                for (j, v) in row.iter().enumerate() {
                    // Scattering writes both triangles from the same value.
                    // Copy just the RI pair, without its row or line ending.
                    if j < i {
                        text.extend_from_within(pairs[j * p + i].clone());
                    } else {
                        let start = text.len();
                        write!(text, " {:e} {:e}", v.re, v.im).unwrap();
                        pairs[i * p + j] = start..text.len();
                    }
                    if j + 1 == row.len() || j % 4 == 3 {
                        text.push('\n');
                    }
                }
            }
        }
        Ok(text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::Backend;
    use crate::{parse_netlist, Config, Method, Simulator};
    use std::time::{Duration, Instant};

    const HIGH: f64 = 20e9;
    const N: usize = 4 * 8 * 64;

    #[test]
    fn modal_sweep_rejects_empty_grid_or_zero_workers() {
        let zero = [vec![0.]];
        let mut s = PassiveSchur::modal_rom_cert_spec(&[], 1., 1);
        assert!(modal_sweep(&zero, &zero, &[], &s).is_err());
        s.frequencies_hz = &[0.];
        s.workers = 0;
        assert!(modal_sweep(&zero, &zero, &[], &s).is_err());
    }

    #[test]
    fn modal_rom_cert_frequency_limits_are_independent() {
        let mut s = PassiveSchur::modal_rom_cert_spec(&[0.], 1., 1);
        s.passivity_tol = 1e-14;
        let zero = vec![vec![0.]];
        assert!(modal_sweep(&[vec![-1e-15]], &zero, &[], &s).is_err()); // S alone
        s.z0 = 1e-20;
        assert!(modal_sweep(&[vec![-1.]], &zero, &[], &s).is_err()); // Y alone
        s.passivity_tol = f64::NAN;
        assert!(modal_sweep(&zero, &zero, &[], &s).is_err());
    }

    #[test]
    fn modal_rom_cert_one_pole_at_corner() -> Result<()> {
        // Y(s) = 1 + 0.5 s/(1+s), so Y(j) = 1.25 + 0.25j.
        let circuit = parse_netlist("R1 p 0 1\nR2 p x 2\nC1 x 0 0.5\n")?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let rom = PassiveSchur::modal_rc(&g, &c, 1, 1., 1. ..=1., 1)?;
        let hz = [1. / TAU];
        let mut spec = PassiveSchur::modal_rom_cert_spec(&hz, 1., 16);
        spec.z0 = 1.;
        let r = rom.certify_modal_rom_passivity_and_step(&g, &c, &spec)?;
        assert_eq!(r.rightmost_pole, -1.);
        assert_eq!(r.min_dc_eigenvalue, 1.);
        assert_eq!(r.min_hermitian_eigenvalue, 2.5);
        assert!((r.max_sigma - 1. / 41_f64.sqrt()).abs() < 1e-14);
        assert!(r.peak_error < 1e-14);
        Ok(())
    }

    // Four layers of a 64 by 8 interposer. All three axes carry R and
    // coupling C, with asymmetric face contacts and capacitive cross-taps.
    // The exported and simulated matrices come from the very same cards.
    fn mesh(p: usize) -> Result<(String, Matrix, Matrix)> {
        // PassiveSchur requires the ports in rows 0..p in pin order.
        // Give the interior fixed-width names after all the port names.
        let mut deck = String::new();
        for k in 1..=p {
            writeln!(deck, "Rterm{k} p{k} 0 10k\nCterm{k} p{k} 0 3f").unwrap();
        }
        for i in 0..N {
            writeln!(
                deck,
                "Rs{i} z{i:04} 0 5000\nCs{i} z{i:04} 0 {}e-18",
                260 + 2 * (i % 37)
            )
            .unwrap();
            for (stride, live, ohm, af) in [
                (1, i % 4 != 0, 330, 90),
                (4, i % 32 >= 4, 180, 68),
                (32, i >= 32, 110, 52),
            ] {
                if live {
                    let j = i - stride;
                    writeln!(
                        deck,
                        "R{i}_{j} z{i:04} z{j:04} {ohm}\nC{i}_{j} z{i:04} z{j:04} {af}e-18"
                    )
                    .unwrap();
                }
            }
        }
        for k in 0..p {
            let i = k * (N / p) + (k % 8) * 4 + 32;
            writeln!(
                deck,
                "Rt{k} p{} z{i:04} 50\nCt{k} p{} z{:04} 0.6f",
                k + 1,
                k + 1,
                i + 3
            )
            .unwrap();
        }
        let circuit = parse_netlist(&deck)?;
        let mut ports = vec![0; p];
        for k in 0..p {
            ports[circuit.node(&format!("p{}", k + 1)).unwrap().0] = k;
        }
        let pin_order = |matrix: Matrix| {
            let pin = |i: usize| ports.get(i).copied().unwrap_or(i);
            let mut out = Matrix::new(matrix.dim());
            for i in 0..matrix.dim() {
                for &(j, value) in matrix.row(i) {
                    out.add(pin(i), pin(j), value);
                }
            }
            out.freeze();
            out
        };
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let (g, c) = (pin_order(g), pin_order(c));
        assert_eq!(g.dim(), N + p);
        Ok((deck, g, c))
    }

    fn frequencies() -> Vec<f64> {
        let mut hz = vec![0.];
        hz.extend((0..100).map(|k| HIGH * 10_f64.powf((k as f64 - 99.) / 11.)));
        hz
    }

    fn instance(rom: &RcRom) -> Result<String> {
        let mut text = rom.spice("reduced")?;
        write!(text, "Xmesh").unwrap();
        for k in 1..=rom.ports() {
            write!(text, " p{k}").unwrap();
        }
        writeln!(text, " reduced").unwrap();
        Ok(text)
    }

    struct Run {
        ac: Vec<Vec<C>>,
        wave: Vec<Vec<f64>>,
        ac_time: Duration,
        tran_time: Duration,
    }

    fn simulate(mesh: &str, p: usize) -> Result<Run> {
        let driver = ".model n nmos level=1 vto=0.4 kp=300u lambda=0.08 cbd=1f
.model p pmos level=1 vto=-0.4 kp=100u lambda=0.08 cbd=1f
Vdd dd 0 1.8
Vin in 0 SIN(0.9 0.9 5G) AC 1
Mn p1 in 0 0 n w=8u l=0.15u
Mp p1 in dd dd p w=24u l=0.15u
";
        let circuit = parse_netlist(&format!("{driver}{mesh}"))?;
        let nodes: Vec<_> = (1..=p)
            .map(|k| circuit.node(&format!("p{k}")).unwrap())
            .collect();
        let hz = frequencies();
        let start = Instant::now();
        let ac = circuit.map_ac_frequencies(&hz, None, 1, &Backend::Auto, |point| {
            nodes.iter().map(|n| point.x[n.0]).collect()
        })?;
        let ac_time = start.elapsed();
        let start = Instant::now();
        let mut sim = Simulator::new(
            circuit,
            Config {
                method: Method::Gear2,
                adaptive: false,
                osdi_workers: 1,
                max_step: 2e-12,
                initial_step: 2e-12,
                rtol: 1e-6,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        let mut wave = vec![];
        let stop = 220e-12;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            while (wave.len() as f64) * 1e-12 <= step.end {
                let t = (wave.len() as f64 * 1e-12 - step.start) / (step.end - step.start);
                wave.push(nodes.iter().map(|&n| step.node_at(n, t)).collect());
            }
        }
        let tran_time = start.elapsed();
        Ok(Run {
            ac,
            wave,
            ac_time,
            tran_time,
        })
    }

    // Full sparse Gii + j omega Cii, including entries present only in C.
    // Neither the reduced basis nor its stored port matrices enter this solve.
    fn exact_y(g: &Matrix, c: &Matrix, p: usize, hz: &[f64]) -> Result<Vec<Vec<C>>> {
        let (gi, gb) = Border::split(g, p)?;
        let (ci, cb) = Border::split(c, p)?;
        let mut ptr = vec![0];
        let mut rows = vec![];
        let mut entries = vec![];
        for j in 0..gi.dim() {
            let mut indices: Vec<_> = gi
                .row(j)
                .iter()
                .chain(ci.row(j))
                .map(|&(i, _)| i)
                .filter(|&i| i <= j)
                .collect();
            indices.sort_unstable();
            indices.dedup();
            for i in indices {
                rows.push(i);
                entries.push((gi.get(i, j), ci.get(i, j)));
            }
            ptr.push(rows.len());
        }
        let plan = ComplexSymPlan::build_interior(gi.dim(), &ptr, &rows).unwrap();
        let mut sweep = vec![vec![]; hz.len()];
        parallel_indexed_jobs(sweep.iter_mut(), 4, |k, y| {
            let omega = TAU * hz[k];
            let mut ws = ComplexLdlWorkspace::new(&plan);
            let values: Vec<_> = entries.iter().map(|&(g, c)| C::new(g, omega * c)).collect();
            plan.factor_into(&values, &mut ws).unwrap();
            let taps: Vec<Vec<_>> = gb
                .ib
                .iter()
                .zip(&cb.ib)
                .map(|(g, c)| {
                    g.iter()
                        .zip(c)
                        .map(|(&g, &c)| C::new(g, omega * c))
                        .collect()
                })
                .collect();
            y.resize(p * p, C::default());
            for (j, b) in taps.iter().enumerate() {
                let mut x = b.clone();
                plan.apply_into(&ws, &mut x).unwrap();
                for (i, a) in taps.iter().enumerate() {
                    let direct = C::new(gb.bb[i][j], omega * cb.bb[i][j]);
                    y[i * p + j] = a.iter().zip(&x).fold(direct, |v, (&a, &b)| v - a * b);
                }
            }
            Ok(())
        })?;
        Ok(sweep)
    }

    fn distance(p: usize, a: &[C], b: &[C]) -> Result<f64> {
        let diff: Vec<_> = a.iter().zip(b).map(|(&a, &b)| a - b).collect();
        scattering_sigma_max(p, &diff)
    }

    #[test]
    fn full_mesh_spectral_error_and_touchstone() -> Result<()> {
        use crate::passive::touchstone64::{check_passivity, check_reciprocity, parse_touchstone};
        let hz = frequencies();
        for p in [8, 16] {
            let (_, g, c) = mesh(p)?;
            let build = |workers| PassiveSchur::export_rc(&g, &c, p, HIGH, 9.9e-5, 6, workers);
            let rom = build(1)?;
            assert!((1..=6 * p).contains(&rom.order()));
            let reference = exact_y(&g, &c, p, &hz)?;
            let baseline = rom.sweep(&hz, None, 1)?;
            let text = rom.touchstone(&hz, None, 1)?;
            assert!(text.starts_with("# Hz S RI R 50\n"));
            let parsed = parse_touchstone(&text, Some(p)).unwrap();
            assert_eq!(parsed.references(), vec![50.; p]);
            assert_eq!(parsed.samples().len(), 101);
            assert!(check_reciprocity(&parsed, 0.).reciprocal);
            let report = check_passivity(&parsed, 1e-12);
            assert!(report.passive);
            let mut worst = 0_f64;
            let mut worst_s = 0_f64;
            for ((point, exact), sample) in baseline.iter().zip(&reference).zip(parsed.samples()) {
                assert_eq!(point.frequency_hz.to_bits(), sample.freq_hz.to_bits());
                assert_eq!(point.s, sample.s);
                assert!(point.sigma_max <= 1. + 1e-12);
                for i in 0..p {
                    for j in 0..p {
                        assert_eq!(point.s[i * p + j], point.s[j * p + i]);
                        assert_eq!(point.y[i * p + j], point.y[j * p + i]);
                    }
                }
                let err = distance(p, &point.y, exact)? / scattering_sigma_max(p, exact)?;
                worst = worst.max(err);
                let (exact_s, _) = scattering(exact, p, 50.)?;
                worst_s = worst_s.max(distance(p, &point.s, &exact_s)?);
            }
            eprintln!("{p} ports order {}, peak relative Y {worst:.5e}, certified {:.5e}, peak absolute S {worst_s:.5e}, peak gain {:.12}",rom.order(),rom.relative_bound(),report.max_sigma);
            assert!(worst <= rom.relative_bound() && rom.relative_bound() < 1e-4);
            assert!(worst_s < 1e-4);
            for workers in [4, 8] {
                let other = build(workers)?;
                assert_eq!(
                    rom.relative_bound().to_bits(),
                    other.relative_bound().to_bits()
                );
                assert_eq!(rom.spice("dut")?, other.spice("dut")?);
                assert_eq!(text, other.touchstone(&hz, None, workers)?);
                for (a, b) in baseline.iter().zip(other.sweep(&hz, None, workers)?) {
                    assert_eq!(a.sigma_max.to_bits(), b.sigma_max.to_bits());
                    for (left, right) in a.y.iter().chain(&a.s).zip(b.y.iter().chain(&b.s)) {
                        assert_eq!(left.re.to_bits(), right.re.to_bits());
                        assert_eq!(left.im.to_bits(), right.im.to_bits());
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn parsed_pin_currents_match_every_admittance_column() -> Result<()> {
        let hz = [0., 1e9, HIGH];
        for p in [8, 16] {
            let (_, g, c) = mesh(p)?;
            let rom = PassiveSchur::export_rc(&g, &c, p, HIGH, 9.9e-5, 6, 1)?;
            let mut deck = instance(&rom)?;
            for i in 1..=p {
                writeln!(deck, "V{i} p{i} 0 0").unwrap();
            }
            let circuit = parse_netlist(&deck)?;
            let y = rom.sweep(&hz, None, 1)?;
            for j in 0..p {
                let source = format!("v{}", j + 1);
                let ac =
                    circuit
                        .map_ac_frequencies(&hz, Some(&source), 1, &Backend::Auto, |point| point)?;
                for i in 0..p {
                    let branch = circuit.branch(&format!("v{}", i + 1)).unwrap().0;
                    for (reference, point) in y.iter().zip(&ac) {
                        assert!((reference.y[i * p + j] + point.x[branch]).abs() < 1e-12);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn transient_energy_at_every_accepted_step() -> Result<()> {
        for p in [8, 16] {
            let (_, g, c) = mesh(p)?;
            let rom = PassiveSchur::export_rc(&g, &c, p, HIGH, 9.9e-5, 6, 1)?;
            let mut deck = instance(&rom)?;
            for k in 1..=p {
                let v = if k % 2 == 0 { 0.6 } else { -0.8 };
                writeln!(deck, "V{k} p{k} 0 PWL(0 0 {}p {v} 24p {v} 36p 0)", k + 4).unwrap();
            }
            let circuit = parse_netlist(&deck)?;
            let taps: Vec<_> = (1..=p)
                .map(|k| {
                    (
                        circuit.node(&format!("p{k}")).unwrap().0,
                        circuit.branch(&format!("v{k}")).unwrap().0,
                    )
                })
                .collect();
            let mut sim = Simulator::new(
                circuit,
                Config {
                    method: Method::BackwardEuler,
                    adaptive: false,
                    initial_step: 1e-12,
                    max_step: 1e-12,
                    ..Config::default()
                },
                vec![],
                true,
            )?;
            let mut work = 0.;
            let stop = 48e-12;
            while sim.time < stop {
                let (step, _) = sim.step(stop)?;
                let power = taps.iter().map(|&(v, i)| -sim.x[v] * sim.x[i]).sum::<f64>();
                work += (step.end - step.start) * power;
                let stored = 0.5 * dot(&sim.x, &sim.circuit.charges(&sim.x)?);
                assert!(
                    stored >= 0. && work >= stored,
                    "stored {stored:e}, supplied {work:e}"
                );
            }
            assert!(work > 1e-14);
        }
        Ok(())
    }

    #[test]
    fn one_pole_impedance_step_and_lanczos_reference() -> Result<()> {
        use super::super::super::lanczos3d::BlockLanczosModalRc;
        let original = "R1 p1 x 64\nR2 x 0 64\nC1 x 0 1p\n";
        let circuit = parse_netlist(original)?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let rom = PassiveSchur::export_rc(&g, &c, 1, HIGH, 1e-9, 1, 1)?;
        assert_eq!(rom.order(), 1);
        let (gi, gb) = Border::split(&g, 1)?;
        let (ci, cb) = Border::split(&c, 1)?;
        let lanczos = BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, 0. ..=rom.omega, 1e-9, 1, 1)?;
        for k in [0., 1e9, rom.omega] {
            let t = k / rom.omega;
            let y = rom.g_dc[0][0] + t * rom.t[0][0]
                - (t * rom.t[0][1]).powi(2) / (1. + t * rom.t[1][1]);
            assert!((y - lanczos.eval_schur(k)?[0][0]).abs() < 1e-14);
        }
        let hz = [0., 1e9, HIGH];
        let one = C::new(1., 0.);
        for z0 in [20., 50., 75.5] {
            for point in rom.sweep(&hz, Some(z0), 4)? {
                let v = C::new(1., TAU * point.frequency_hz * 64e-12);
                let y = v / ((v + one) * 64.);
                assert!((point.y[0] - y).abs() < 1e-14);
                assert!((point.s[0] - (one - y * z0) / (one + y * z0)).abs() < 1e-13);
            }
        }
        let run = |network: &str| -> Result<_> {
            let circuit = parse_netlist(&format!(
                "{network}Istep 0 p1 PWL(0 0 1p 1m 400p 1m) AC 1\n"
            ))?;
            let pin = circuit.node("p1").unwrap();
            let z = circuit.map_ac_frequencies(&hz, None, 1, &Backend::Auto, |a| a.x[pin.0])?;
            assert!((z[0].re - 128.).abs() < 1e-10);
            for (f, v) in hz.iter().zip(z) {
                assert!((v * rom.evaluate(*f, None)?.y[0] - one).abs() < 1e-12);
            }
            let mut sim = Simulator::new(
                circuit,
                Config {
                    method: Method::BackwardEuler,
                    adaptive: false,
                    initial_step: 2e-12,
                    max_step: 2e-12,
                    ..Config::default()
                },
                vec![],
                true,
            )?;
            let mut wave = vec![];
            while sim.time < 300e-12 {
                sim.step(300e-12)?;
                wave.push(sim.voltage(pin));
            }
            assert!((sim.voltage(pin) - 0.128).abs() < 0.001);
            Ok(wave)
        };
        let full = run(original)?;
        let reduced = run(&instance(&rom)?)?;
        assert_eq!(full.len(), reduced.len());
        assert!(full
            .iter()
            .zip(reduced)
            .all(|(&x, y)| (x - y).abs() < 1e-10));
        Ok(())
    }

    #[test]
    fn purely_capacitive_coupling_and_two_port_order() -> Result<()> {
        let circuit = parse_netlist("C1 p1 p2 10f\nC2 p1 x 20f\nC3 p2 x 40f\nR1 x 0 250")?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let rom = PassiveSchur::export_rc(&g, &c, 2, HIGH, 1e-9, 1, 1)?;
        let dc = rom.evaluate(0., None)?;
        assert!(dc.y.iter().all(|v| v.abs() == 0.));
        assert_eq!(dc.sigma_max, 1.);
        let y = exact_y(&g, &c, 2, &[HIGH])?;
        assert!(distance(2, &rom.evaluate(HIGH, None)?.y, &y[0])? < 1e-14);
        let data = rom.touchstone(&[0., HIGH], Some(75.), 4)?;
        assert_eq!(data.lines().count(), 3);
        assert!(data.starts_with("# Hz S RI R 75\n"));
        let reread = crate::passive::touchstone64::parse_touchstone(&data, Some(2)).unwrap();
        assert_eq!(reread.samples()[1].s, rom.evaluate(HIGH, Some(75.))?.s);
        Ok(())
    }

    #[test]
    fn static_floating_pair_keeps_its_lossless_common_mode() -> Result<()> {
        let circuit = parse_netlist("R1 p1 p2 128\nR2 p1 x 64\nR3 p2 x 64")?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let rom = PassiveSchur::export_rc(&g, &c, 2, HIGH, 1e-10, 1, 1)?;
        assert_eq!(rom.order(), 0);
        assert!(rom.capacitors.is_empty());
        for point in rom.sweep(&[0., HIGH], None, 4)? {
            assert!((point.sigma_max - 1.).abs() < 1e-14);
            assert!((point.y[0].re - 1. / 64.).abs() < 1e-15);
            assert_eq!(point.y[0] + point.y[1], C::default());
        }
        Ok(())
    }

    #[test]
    fn open_dc_port_preserves_the_origin() -> Result<()> {
        let circuit = parse_netlist("R1 p1 ya 64\nC1 ya 0 0.4p")?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let rom = PassiveSchur::export_rc(&g, &c, 1, HIGH, 1e-8, 1, 1)?;
        for f in [0., 1., 1e9, HIGH] {
            let response = rom.evaluate(f, None)?;
            let y = C::new(0., TAU * f * 0.4e-12);
            let expected = y / (C::new(1., 0.) + y * 64.);
            assert!((expected - response.y[0]).abs() <= 1e-13 * expected.abs());
        }
        Ok(())
    }

    // Measure the stamped residues independently of the exporter's shunt test.
    fn row_sums(a: &Matrix) -> Vec<f64> {
        let minus_one = vec![-1.; a.dim()];
        (0..a.dim())
            .map(|i| crate::linear::compensated_row(a.row(i).iter().copied(), &minus_one, 0.).0)
            .collect()
    }

    #[test]
    fn shunt_free_resistive_tee_stays_open_for_both_rounding_signs() -> Result<()> {
        let circuit = parse_netlist("R1 p1 x 330\nR2 x ya 180\nR3 x yb 110\nC1 yb 0 40f")?;
        let (mut g, c) = circuit.jacobians(0., &circuit.initial())?;
        let x = circuit.node("x").unwrap().0;
        let diag = g.get(x, x);
        for (bump, sign) in [(0., -1.), (diag.next_up() - diag, 1.)] {
            g.add(x, x, bump);
            assert!(sign * row_sums(&g)[x] > 0.);
            let rom = PassiveSchur::export_rc(&g, &c, 1, HIGH, 1e-8, 3, 1)?;
            assert!(rom.resistors.is_empty());
            assert_eq!(rom.evaluate(0., None)?.y[0], C::default());
            // The unloaded 180 ohm arm draws no current.
            for f in [1., 1e9, HIGH] {
                let y = C::new(0., TAU * f * 40e-15);
                let exact = y / (C::new(1., 0.) + y * 440.);
                let error = (rom.evaluate(f, None)?.y[0] - exact).abs();
                assert!(error <= rom.relative_bound() * exact.abs());
            }
        }
        Ok(())
    }

    #[test]
    fn mesh_without_interior_resistor_shunts_is_certified() -> Result<()> {
        let (deck, _, _) = mesh(8)?;
        let deck = deck
            .lines()
            .filter(|s| !s.starts_with("Rs"))
            .collect::<Vec<_>>()
            .join("\n");
        let circuit = parse_netlist(&deck)?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        assert_eq!(g.dim(), 2056);
        assert_eq!(row_sums(&g).iter().filter(|&&s| s < 0.).count(), 1154);
        let hz = [0., 1e9, HIGH];
        let rom = PassiveSchur::export_rc(&g, &c, 8, HIGH, 1e-4, 6, 1)?;
        for (point, exact) in rom
            .sweep(&hz, None, 1)?
            .iter()
            .zip(exact_y(&g, &c, 8, &hz)?)
        {
            let error = distance(8, &point.y, &exact)? / scattering_sigma_max(8, &exact)?;
            assert!(error <= rom.relative_bound());
            assert!(point.sigma_max <= 1. + 1e-12);
        }
        Ok(())
    }

    #[test]
    fn shunt_free_capacitive_tee_is_certified() -> Result<()> {
        // Suffix scaling and decimal parsing round differently. The mixed
        // spelling leaves a -1.58e-30 F residue at p1.
        for (a, b, d, sign) in [
            ("10f", "20f", "40f", -1.),
            ("1e-14", "2e-14", "40f", -1.),
            ("1e-14", "2e-14", "4e-14", 1.),
        ] {
            let circuit = parse_netlist(&format!(
                "C1 p1 p2 {a}\nC2 p1 p3 {b}\nC3 p1 x {d}\nR1 x 0 250"
            ))?;
            let (g, c) = circuit.jacobians(0., &circuit.initial())?;
            assert!(sign * row_sums(&c)[0] > 0.);
            let rom = PassiveSchur::export_rc(&g, &c, 3, HIGH, 1e-9, 1, 1)?;
            let exact = &exact_y(&g, &c, 3, &[HIGH])?[0];
            let point = rom.evaluate(HIGH, None)?;
            let error = distance(3, &point.y, exact)? / scattering_sigma_max(3, exact)?;
            assert!(error <= rom.relative_bound());
        }
        Ok(())
    }

    #[test]
    fn clamped_conductance_cannot_ground_a_port_or_certify_a_floating_interior() -> Result<()> {
        let circuit = parse_netlist("R1 p1 0 1\nR2 p2 x 1\nR3 ya yb 1")?;
        let (mut g, c) = circuit.jacobians(0., &circuit.initial())?;
        let slack = 64. * f64::EPSILON;
        let a = circuit.node("ya").unwrap().0;
        g.add(a, a, slack);
        let x = circuit.node("x").unwrap().0;
        g.add(x, x, slack);
        let stamp = validate(&g, None)?;
        assert!(stamp.product_error >= slack);
        assert_eq!(stamp.product(&[1.; 5], 1.), [1., 0., 0., 0., 0.]);
        let export = |g: &Matrix| PassiveSchur::export_rc(g, &c, 2, HIGH, 1e-8, 1, 1);
        // Stored Gii has positive pivots, but the passive a-b component floats.
        assert!(export(&g).is_err());
        g.add(a, a, slack);
        let rom = export(&g)?;
        assert_eq!(rom.evaluate(0., None)?.y[3], C::default());
        Ok(())
    }

    #[test]
    fn negative_shunts_beyond_row_roundoff_fail_closed() -> Result<()> {
        let circuit = parse_netlist("R1 p1 x 128\nR2 x 0 128\nC1 p1 x 10f")?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let export = |g: &Matrix, c: &Matrix| PassiveSchur::export_rc(g, c, 1, HIGH, 1e-8, 1, 1);
        export(&g, &c)?;
        let negative = |a: &Matrix| {
            let mut bad = a.clone();
            bad.add(0, 0, -128. * f64::EPSILON * a.get(0, 0));
            assert!(bad.get(0, 0) > 0.);
            bad
        };
        assert!(export(&negative(&g), &c).is_err());
        assert!(export(&g, &negative(&c)).is_err());
        Ok(())
    }

    #[test]
    fn export_fails_closed() -> Result<()> {
        let circuit =
            parse_netlist("R1 p1 ya 64\nR2 ya yb 64\nR3 yb 0 64\nC1 ya 0 50f\nC2 yb 0 100f")?;
        let (g, c) = circuit.jacobians(0., &circuit.initial())?;
        let export = |g: &Matrix, c: &Matrix, blocks| {
            PassiveSchur::export_rc(g, c, 1, HIGH, 1e-9, blocks, 1)
        };
        assert!(export(&g, &c, 1).is_err());
        let rom = export(&g, &c, 2)?;
        assert!(PassiveSchur::export_rc(&g, &c, 1, HIGH, 1e-30, 2, 1).is_err());
        for v in [-1., f64::NAN, f64::INFINITY] {
            let mut bad = c.clone();
            bad.add(1, 1, v);
            assert!(export(&g, &bad, 2).is_err());
            assert!(rom.evaluate(v, None).is_err());
            assert!(rom.touchstone(&[0., HIGH], Some(v), 4).is_err());
        }
        let mut bad = g.clone();
        bad.add(1, 2, -1.);
        assert!(export(&bad, &c, 2).is_err());
        bad.add(2, 1, -1.); // positive diagonals, negative common-mode energy
        assert!(export(&bad, &c, 2).is_err());
        assert!(export(&Matrix::new(3), &c, 2).is_err());
        assert!(rom.spice("x\n.ends").is_err());
        assert!(rom.touchstone(&[0., HIGH.next_up()], None, 8).is_err());
        assert!(rom.touchstone(&[0., 0.], None, 8).is_err());
        assert!(rom.touchstone(&[], None, 1).is_err());
        assert!(rom.evaluate(0., Some(0.)).is_err());
        // A non-passive eigenvector can hide behind positive diagonals.
        assert!(psd_factors(vec![vec![1., -2.], vec![-2., 1.]]).is_err());
        assert!(scattering(&[C::new(-0.001, 0.)], 1, 50.).is_err());
        Ok(())
    }

    // Median of three release solves per analysis to limit scheduling noise.
    // Reparse both networks for every trial. Time the DC-biased AC sweep
    // and simulator initialization through the last transient sample.
    fn timed_run(deck: &str, p: usize) -> Result<Run> {
        let mut run = simulate(deck, p)?;
        if !cfg!(debug_assertions) {
            let a = simulate(deck, p)?;
            let b = simulate(deck, p)?;
            let median = |mut t: [Duration; 3]| {
                t.sort_unstable();
                t[1]
            };
            run.ac_time = median([run.ac_time, a.ac_time, b.ac_time]);
            run.tran_time = median([run.tran_time, a.tran_time, b.tran_time]);
        }
        Ok(run)
    }

    #[test]
    fn nonlinear_spice_round_trip() -> Result<()> {
        for p in [8, 16] {
            let (deck, g, c) = mesh(p)?;
            let rom = PassiveSchur::export_rc(&g, &c, p, HIGH, 9.9e-5, 6, 4)?;
            let reduced = instance(&rom)?;
            eprintln!(
                "{p} ports order {} bound {:.4e}, {} reduced cards",
                rom.order(),
                rom.relative_bound(),
                reduced.lines().count()
            );
            let test = timed_run(&reduced, p)?;
            let full = timed_run(&deck, p)?;
            assert_eq!(test.wave.len(), full.wave.len());
            assert!(test.wave.len() >= 220 && full.ac.len() == 101 && test.ac.len() == 101);
            assert!(full.wave.iter().any(|v| v[0] > 1.) && full.wave.iter().any(|v| v[0] < 0.2));
            assert!(full.ac[0][0].abs() > 0.1);
            let mut tran = 0_f64;
            let mut ac = 0_f64;
            for k in 0..p {
                let err = test
                    .wave
                    .iter()
                    .zip(&full.wave)
                    .map(|(x, y)| (x[k] - y[k]).powi(2))
                    .sum::<f64>();
                let phasor = test
                    .ac
                    .iter()
                    .zip(&full.ac)
                    .map(|(x, y)| (x[k] - y[k]).abs().powi(2))
                    .sum::<f64>();
                tran = tran.max(1e3 * (err / test.wave.len() as f64).sqrt());
                ac = ac.max(1e3 * (phasor / test.ac.len() as f64).sqrt());
            }
            // Report wall times for benchmarking. Shared runners can delay either solve.
            let speed_ac = full.ac_time.as_secs_f64() / test.ac_time.as_secs_f64();
            let speed_tran = full.tran_time.as_secs_f64() / test.tran_time.as_secs_f64();
            eprintln!("{p} ports max per-pin RMSE tran {tran:.4e} mV, AC {ac:.4e} mV. TRAN {:?}/{:?} {speed_tran:.2}x, AC {:?}/{:?} {speed_ac:.2}x",full.tran_time,test.tran_time,full.ac_time,test.ac_time);
            assert!(tran < 0.05 && ac < 0.05);
        }
        Ok(())
    }
}
