//! Real-reference power waves at differential RF ports.
use super::{
    noise_weight, schedule_chunks, value, wave_transfer, AdjointWork, Circuit, ComplexSum, Factors,
    FixedFactors, FixedLuPlan, FrozenMatrix, Node, PlannedLane, PlannedSweep, Result, GROUND, ONE,
    SWEEP_CHUNKS, Z,
};
use crate::error;
use crate::linear::Backend;
use crate::sparse_lu::NoiseAdjointScratch;
use std::iter::empty;

type Matrix = Vec<Vec<Z>>;

/// One frequency of DUT parameters. Matrices are indexed `[output][input]` in
/// builder registration order. Noise entries (i, j) use `E[x_i conj(x_j)]`.
#[derive(Clone, Debug)]
pub struct PortPoint {
    pub frequency_hz: f64,
    /// Power-wave scattering parameters with real, per-port reference impedances.
    pub s: Vec<Vec<Z>>,
    /// Admittance in siemens, or `None` for a numerically singular voltage basis.
    pub y: Option<Vec<Vec<Z>>>,
    /// Impedance in ohms, or `None` for a numerically singular current basis.
    pub z: Option<Vec<Vec<Z>>>,
    /// One-sided outgoing noise-wave covariance with matched terminations (W/Hz).
    pub c_b: Vec<Vec<Z>>,
    /// Short-circuit current covariance (A²/Hz), available when Y is defined.
    pub c_y: Option<Vec<Vec<Z>>>,
}

impl PortPoint {
    fn valid_sample(&self, tol: f64) -> bool {
        tol.is_finite()
            && tol >= 0.
            && !self.s.is_empty()
            && self
                .s
                .iter()
                .all(|r| r.len() == self.s.len() && r.iter().all(|v| v.is_finite()))
    }

    /// Check |Sij - Sji| at this frequency without exporting a network file.
    pub fn is_reciprocal(&self, tol: f64) -> bool {
        self.valid_sample(tol)
            && self.s.iter().enumerate().all(|(i, row)| {
                row[..i].iter().enumerate().all(|(j, &s)| {
                    let d = s - self.s[j][i];
                    d.re.abs() + d.im.abs() < 0.5 * tol || d.abs() <= tol
                })
            })
    }

    /// Check sampled power-wave gain against 1 + tol. This does not certify
    /// passivity between frequency samples.
    pub fn is_passive(&self, tol: f64) -> bool {
        if !self.valid_sample(tol) {
            return false;
        }
        let n = self.s.len();
        if n <= crate::passive::MAX_PORTS {
            // Gershgorin on S S^H. Each dot has n complex terms, and each
            // radius has n magnitudes. Leave room for both rounding errors
            // and defer near-lossless or inconclusive cases to the SVD.
            let mut bounds = [0.; crate::passive::MAX_PORTS];
            for (i, row) in self.s.iter().enumerate() {
                for (j, other) in self.s[..=i].iter().enumerate() {
                    let g = row
                        .iter()
                        .zip(other)
                        .fold(Z::default(), |a, (&x, &y)| a + x * y.conj());
                    let m = g.abs();
                    bounds[i] += m;
                    if i != j {
                        bounds[j] += m;
                    }
                }
            }
            let guard = 32. * f64::EPSILON * (n * n) as f64;
            if bounds[..n].iter().all(|&b| b < 1. - guard) {
                return true;
            }
        }
        crate::passive::scattering_gain(&self.s.concat(), n).is_some_and(|s| s <= 1. + tol)
    }
}

fn zeros(n: usize) -> Matrix {
    vec![vec![Z::default(); n]; n]
}

// The port basis and MNA dimension are fixed for the entire sweep. Only
// the matrices returned in PortPoint need independent storage per frequency.
struct PortScratch {
    roots: Vec<f64>,
    inv_roots: Vec<f64>,
    rhs: Vec<Z>,
    panel: Vec<PanelRow>,
    noise: AdjointWork,
    adjoints: Vec<Vec<ComplexSum>>,
    v: Matrix,
    current: Matrix,
    elimination: Matrix,
    inv_v: Matrix,
    b: Vec<Z>,
    isc: Vec<Z>,
}

impl PortScratch {
    fn new(circuit: &Circuit, dim: usize, adjoints: bool) -> Self {
        let ports = &circuit.core.rf_ports;
        let n = ports.len();
        let outputs = if adjoints { n } else { 0 };
        Self {
            roots: ports.iter().map(|p| p.z0.sqrt()).collect(),
            inv_roots: ports.iter().map(|p| p.inv_root()).collect(),
            rhs: vec![Z::default(); dim],
            panel: Vec::new(),
            noise: AdjointWork::default(),
            adjoints: (0..outputs)
                .map(|_| vec![ComplexSum::default(); dim])
                .collect(),
            v: zeros(n),
            current: zeros(n),
            elimination: zeros(n),
            inv_v: zeros(n),
            b: vec![Z::default(); outputs],
            isc: vec![Z::default(); outputs],
        }
    }
}

// Eliminate independent branches once when their *ordered* LU schedules,
// terminal connections and G,C words agree. A separator column with many
// predecessors is common on extracted nets. The cut is only a heuristic:
// equality below is checked for every entry, including signed zeros.
fn share_branches(plan: &mut FixedLuPlan, terminals: &[bool]) -> bool {
    let Some(cut) = plan.columns.iter().position(|c| c.upper.len() > 16) else {
        return false;
    };
    let mut edges = vec![Vec::new(); cut];
    for (k, col) in plan.columns[..cut].iter().enumerate() {
        for &i in plan.upper[col.upper.clone()]
            .iter()
            .chain(&plan.lower[col.lower.clone()])
        {
            if i < cut {
                edges[k].push(i);
                edges[i].push(k);
            }
        }
    }

    let mut groups = std::collections::BTreeMap::<Vec<u64>, Vec<usize>>::new();
    let mut label: Vec<_> = (0..plan.columns.len()).collect();
    let mut seen = vec![false; cut];
    let mut shared = false;
    for start in 0..cut {
        if seen[start] {
            continue;
        }
        let mut branch = vec![start];
        seen[start] = true;
        let mut next = 0;
        while next < branch.len() {
            for &i in &edges[branch[next]] {
                if !std::mem::replace(&mut seen[i], true) {
                    branch.push(i);
                }
            }
            next += 1;
        }
        // Only matched pivots: no original-row tie break can distinguish
        // copies. Every port drive and selector inside must be zero.
        if branch.iter().any(|&k| {
            let col = &plan.columns[k];
            col.matched != k || terminals[col.input] || terminals[col.pivot]
        }) {
            continue;
        }
        branch.sort_unstable();
        for (i, &k) in branch.iter().enumerate() {
            label[k] = i;
        }
        // Every stamp row is the pivot or in the recorded reach (U or L).
        // Local row numbers are below cut. Separator rows keep their global
        // numbers so distinct connections to the rest of the circuit differ.
        let mut key = Vec::new();
        for &k in &branch {
            let col = &plan.columns[k];
            key.extend([
                col.stamps.len() as u64,
                col.upper.len() as u64,
                col.lower.len() as u64,
            ]);
            for &(i, g, c) in &plan.stamps[col.stamps.clone()] {
                key.extend([label[i] as u64, g.to_bits(), c.to_bits()]);
            }
            for &i in plan.upper[col.upper.clone()]
                .iter()
                .chain(&plan.lower[col.lower.clone()])
            {
                key.push(label[i] as u64);
            }
        }
        if let Some(first) = groups.get(&key) {
            if first.iter().zip(&branch).all(|(&a, &b)| a < b) {
                for (&a, &b) in first.iter().zip(&branch) {
                    plan.columns[b].numeric = a;
                }
                shared = true;
            }
        } else {
            groups.insert(key, branch);
        }
    }
    shared
}

// Uᵀ visits identical branch inputs, then Lᵀ sees the same separator
// solution. The residual uses the same rows in the same order, so this
// remains true on every correction pass. Keep every separator term, even
// multiple references to the same branch, in its original summation order.
struct PortAdjoint {
    plan: FixedLuPlan,
    input: Vec<usize>,
    output: Vec<usize>,
}

impl PortAdjoint {
    fn new(lu: &FixedLuPlan) -> Self {
        let n = lu.columns.len();
        let mut input = vec![0; n];
        let mut output = vec![0; n];
        let mut index = vec![0; n];
        let mut columns = Vec::new();
        let mut stamps = Vec::new();
        for (k, col) in lu.columns.iter().enumerate() {
            if col.numeric == k {
                index[k] = columns.len();
                let mut c = col.clone();
                c.input = index[k];
                c.pivot = index[k];
                let start = stamps.len();
                stamps.extend_from_slice(&lu.stamps[col.stamps.clone()]);
                c.stamps = start..stamps.len();
                columns.push(c);
            } else {
                index[k] = index[col.numeric];
            }
            input[col.input] = index[k];
            output[col.pivot] = index[k];
        }
        for (i, ..) in &mut stamps {
            *i = index[*i];
        }
        let plan = FixedLuPlan {
            columns,
            stamps,
            upper: lu.upper.iter().map(|&i| index[i]).collect(),
            lower: lu.lower.iter().map(|&i| index[i]).collect(),
        };
        Self {
            plan,
            input,
            output,
        }
    }
}

// The first two residuals see either an uncorrected solve or one TwoSum.
// In both cases the high word is the rounded value and subtracting that
// word recovers the low word. Use both words even for a tiny branch drop.
#[inline]
pub(super) fn port_residual<const FIRST: bool>(
    mut hi: Z,
    entries: &[(usize, Z, f64)],
    h: &[ComplexSum],
) -> Z {
    let mut lo = Z::default();
    // Each accumulator starts with a nonzero number or +0. Adding ±0
    // cannot change it (even exact cancellation produces +0). This lets
    // pure real and imaginary stamps omit their zero-axis products.
    for &(i, scale, low) in entries {
        let v = h[i];
        let a = v.value();
        let b = if FIRST {
            Z::default()
        } else {
            v.difference(ComplexSum::from(a))
        };
        let turn = Z::new(-a.im, a.re);
        if scale.re != 0. {
            residual_product(&mut hi, &mut lo, a, scale.re);
        }
        if scale.im != 0. {
            residual_product(&mut hi, &mut lo, turn, scale.im);
        }
        if !FIRST {
            residual_add(&mut hi, &mut lo, b * scale);
        }
        if low != 0. {
            residual_product(&mut hi, &mut lo, turn, low);
            if !FIRST {
                residual_add(&mut hi, &mut lo, b * Z::new(-0., low));
            }
        }
    }
    hi + lo
}

#[inline(always)]
fn residual_add(hi: &mut Z, lo: &mut Z, p: Z) {
    let s = *hi + p;
    let b = s - *hi;
    *lo += (*hi - (s - b)) + (p - b);
    *hi = s;
}

#[inline(always)]
fn residual_product(hi: &mut Z, lo: &mut Z, a: Z, x: f64) {
    let p = a * x;
    residual_add(hi, lo, p);
    // Vector form of linear::two_prod_err. The 26-bit split is exact
    // throughout this exponent interval. Use FMA for extreme exponents
    // or when it compiles to a native instruction.
    const MIN: u64 = (1023 - 459) << 52;
    const END: u64 = (1023 + 460) << 52;
    let safe = |v: f64| (MIN..END).contains(&v.abs().to_bits());
    if !cfg!(any(target_feature = "fma", target_arch = "aarch64"))
        && (safe(x) & safe(a.re) & safe(a.im))
    {
        let split = |v: f64| f64::from_bits((v.to_bits() + (1 << 26)) & (!0 << 27));
        let ah = Z::new(split(a.re), split(a.im));
        let al = a - ah;
        let xh = split(x);
        let xl = x - xh;
        *lo += (((ah * xh - p) + al * xh) + ah * xl) + al * xl;
    } else {
        lo.re += a.re.mul_add(x, -p.re);
        lo.im += a.im.mul_add(x, -p.im);
    }
}

// Keep the union of the L reach of the drives and the U dependencies
// of the readouts. Both can be marked in ascending pivot order. Other
// L columns have +0 RHS and only subtract signed zeros (finite L), and
// no omitted U column can send an update to a requested voltage.
fn port_columns(lu: &FixedLuPlan, terminals: &[bool]) -> Vec<usize> {
    let mut driven = vec![false; lu.columns.len()];
    let mut observed = vec![false; lu.columns.len()];
    let mut columns = Vec::new();
    for (k, col) in lu.columns.iter().enumerate() {
        if terminals[col.pivot] || driven[k] {
            driven[k] = true;
            for &i in &lu.lower[col.lower.clone()] {
                driven[i] = true;
            }
        }
        observed[k] =
            terminals[col.input] || lu.upper[col.upper.clone()].iter().any(|&i| observed[i]);
        if driven[k] || observed[k] {
            columns.push(k);
        }
    }
    columns
}

// Four independent right hand sides per factor traversal. Keep each
// quadrature contiguous so the inner loops need no horizontal reductions.
const WIDTH: usize = 4;

#[derive(Clone, Copy, Default)]
struct PanelRow {
    re: [f64; WIDTH],
    im: [f64; WIDTH],
}

impl PanelRow {
    fn get(self, j: usize) -> Z {
        Z::new(self.re[j], self.im[j])
    }

    #[inline]
    fn subtract(&mut self, a: Z, b: Self) {
        for j in 0..WIDTH {
            self.re[j] -= a.re * b.re[j] - a.im * b.im[j];
            self.im[j] -= a.re * b.im[j] + a.im * b.re[j];
        }
    }

    // Hoist the denominator of Complex64::div out of the lane loop.
    // Its overflow recovery halves the numerator before scaling.
    #[inline(always)]
    fn divide(self, pivot: Z) -> Self {
        let scale = pivot.re.abs().max(pivot.im.abs());
        let (c, d) = (pivot.re / scale, pivot.im / scale);
        let norm = c * c + d * d;
        let (c, d) = (c / norm, d / norm);
        let mut out = Self::default();
        let mut overflow = false;
        for j in 0..WIDTH {
            let (a, b) = (self.re[j] / scale, self.im[j] / scale);
            overflow |= !a.is_finite() | !b.is_finite();
            out.re[j] = a * c + b * d;
            out.im[j] = b * c - a * d;
        }
        if overflow {
            for j in 0..WIDTH {
                let z = self.get(j) / pivot;
                out.re[j] = z.re;
                out.im[j] = z.im;
            }
        }
        out
    }
}

struct PortSlots {
    drive: [usize; 2],
    voltage: [usize; 2],
}

impl PortScratch {
    // On growth, solve all rows so each correction can scatter b - A x.
    // Keep both stamp and solution words through the differential readout.
    fn solve_refined(&mut self, c: &Circuit, matrix: &FrozenMatrix, factors: &mut Factors<'_>) {
        let ports = &c.core.rf_ports;
        let mut x = vec![ComplexSum::default(); self.rhs.len()];
        let mut r = x.clone();
        let mut delta = self.rhs.clone();
        for (j, port) in ports.iter().enumerate() {
            let (p, n) = (c.residual_row(port.p), c.residual_row(port.n));
            self.rhs.fill(Z::default());
            inject(&mut self.rhs, p, n, 1.);
            delta.copy_from_slice(&self.rhs);
            x.fill(ComplexSum::default());
            for pass in 0..=3 {
                factors.solve(&mut delta);
                let mut converged = true;
                for (v, &d) in x.iter_mut().zip(&delta) {
                    converged &= d.abs() <= f64::EPSILON * v.value().abs();
                    v.add(d);
                }
                if converged || pass == 3 {
                    break;
                }
                for (sum, &b) in r.iter_mut().zip(&self.rhs) {
                    *sum = b.into();
                }
                for (k, col) in matrix.pattern.col_ptr.windows(2).enumerate() {
                    let (input, slots) = match factors {
                        Factors::Planned(plan, ..) => {
                            let col = &plan.columns[k];
                            (col.input, col.stamps.clone())
                        }
                        Factors::Pivoted(_) => (k, col[0]..col[1]),
                    };
                    for &(i, a, low) in &self.noise.residuals[slots] {
                        r[i].add_scaled(x[input], a);
                        if low != 0. {
                            r[i].add_scaled(x[input], Z::new(0., low));
                        }
                    }
                }
                for (d, sum) in delta.iter_mut().zip(&r) {
                    *d = sum.value();
                }
            }
            for (i, out) in ports.iter().enumerate() {
                let drop = noise_weight(&x, out.p).difference(noise_weight(&x, out.n));
                self.v[i][j] = (drop * self.inv_roots[j]) * self.inv_roots[i];
            }
        }
    }

    // Only the unrefined, uncompressed plan can use both traversals.
    // Leave the tail and any point requiring correction to the scalar solver.
    fn solve_panels<const NOISE: bool>(
        &mut self,
        plan: &FixedLuPlan,
        f: &FixedFactors,
        columns: &[usize],
        slots: &[PortSlots],
    ) -> usize {
        let x = &mut self.panel;
        let dim = plan.columns.len();
        x.resize(dim + 1, PanelRow::default());
        let inject = |x: &mut [PanelRow], j: usize, [p, n]: [usize; 2], gain| {
            x[p].re[j] += gain;
            x[n].re[j] -= gain;
        };
        let (groups, _) = slots.as_chunks::<WIDTH>();
        for (group, ports) in groups.iter().enumerate() {
            let start = group * WIDTH;
            x.fill(PanelRow::default());
            for (j, port) in ports.iter().enumerate() {
                let gain = if NOISE { self.inv_roots[start + j] } else { 1. };
                inject(x, j, port.drive, gain);
            }
            x[dim] = PanelRow::default(); // ground
            for &k in columns {
                let v = x[k];
                for t in plan.columns[k].lower.clone() {
                    x[plan.lower[t]].subtract(f.l[t], v);
                }
            }
            for &k in columns.iter().rev() {
                let v = x[k].divide(f.d[k]);
                x[k] = v;
                for t in plan.columns[k].upper.clone() {
                    x[plan.upper[t]].subtract(f.u[t], v);
                }
            }
            for (i, port) in slots.iter().enumerate() {
                let [p, n] = port.voltage;
                for j in 0..WIDTH {
                    let drop = x[p].get(j) - x[n].get(j);
                    let drive = self.inv_roots[start + j];
                    let normalized = if NOISE { drop } else { drop * drive };
                    self.v[i][start + j] = normalized * self.inv_roots[i];
                }
            }
            if !NOISE {
                continue;
            }
            x.fill(PanelRow::default());
            for (j, port) in ports.iter().enumerate() {
                inject(x, j, port.voltage, self.inv_roots[start + j]);
            }
            for (k, col) in plan.columns.iter().enumerate() {
                let mut v = x[k];
                for t in col.upper.clone() {
                    v.subtract(f.u[t], x[plan.upper[t]]);
                }
                x[k] = v.divide(f.d[k]);
            }
            for (k, col) in plan.columns.iter().enumerate().rev() {
                let mut v = x[k];
                for t in col.lower.clone() {
                    v.subtract(f.l[t], x[plan.lower[t]]);
                }
                x[k] = v;
                for j in 0..WIDTH {
                    self.adjoints[start + j][col.pivot] = ComplexSum::from(v.get(j));
                }
            }
        }
        groups.len() * WIDTH
    }
}

struct PortFactors<'a> {
    matrix: &'a FrozenMatrix,
    factors: Factors<'a>,
    columns: &'a [usize],
    slots: &'a [PortSlots],
    adjoint: Option<&'a PortAdjoint>,
}

// Preserve the same pivot-search boundaries for each bounded native tape.
// Both LU and port scratch live across batches, including the last short one.
struct PortSweep<'a> {
    sweep: PlannedSweep<'a>,
    lanes: Vec<(PlannedLane, PortScratch)>,
    columns: Vec<usize>,
    slots: Vec<PortSlots>,
    adjoint: Option<PortAdjoint>,
}

impl<'a> PortSweep<'a> {
    fn new(
        c: &Circuit,
        matrix: &'a FrozenMatrix,
        frequencies: &[f64],
        workers: usize,
    ) -> Result<Self> {
        Self::build(c, matrix, frequencies, workers, true)
    }

    fn build(
        c: &Circuit,
        matrix: &'a FrozenMatrix,
        frequencies: &[f64],
        workers: usize,
        adjoints: bool,
    ) -> Result<Self> {
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("frequency sweep requires 1..=20 workers"));
        }
        let mut sweep = PlannedSweep::new(matrix, frequencies);
        let mut columns = Vec::new();
        let mut slots = Vec::new();
        let mut adjoint = None;
        if let Some(plan) = &mut sweep.plan {
            let mut terminals = vec![false; matrix.pattern.n];
            for port in &c.core.rf_ports {
                for node in [
                    port.p,
                    port.n,
                    c.residual_row(port.p),
                    c.residual_row(port.n),
                ] {
                    if node != GROUND {
                        terminals[node.0] = true;
                    }
                }
            }
            columns = port_columns(plan, &terminals);
            if share_branches(plan, &terminals) && adjoints {
                adjoint = Some(PortAdjoint::new(plan));
            } else if c.core.rf_ports.len() >= WIDTH {
                let dim = plan.columns.len();
                let mut rows = vec![0; dim];
                let mut inputs = vec![0; dim];
                for (k, col) in plan.columns.iter().enumerate() {
                    rows[col.pivot] = k;
                    inputs[col.input] = k;
                }
                for port in &c.core.rf_ports {
                    let nodes = [port.p, port.n];
                    slots.push(PortSlots {
                        drive: nodes.map(|v| rows.get(c.residual_row(v).0).copied().unwrap_or(dim)),
                        voltage: nodes.map(|v| inputs.get(v.0).copied().unwrap_or(dim)),
                    });
                }
            }
        }
        let dim = matrix.pattern.n;
        let lanes = (0..workers.min(frequencies.len()))
            .map(|_| (sweep.lane(), PortScratch::new(c, dim, adjoints)))
            .collect();
        Ok(Self {
            sweep,
            lanes,
            columns,
            slots,
            adjoint,
        })
    }

    fn run<T: Send>(
        &mut self,
        frequencies: &[f64],
        sample: impl Fn(&mut PortScratch, usize, f64, PortFactors<'_>) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        let count = self.lanes.len().min(frequencies.len());
        let sweep = &self.sweep;
        schedule_chunks(
            &mut self.lanes[..count],
            frequencies,
            || Ok(()),
            |_, (lane, scratch), start, grid, points| {
                lane.start_chunk();
                for (offset, &hz) in grid.iter().enumerate() {
                    let factors = sweep.at(lane, hz)?;
                    points.push(sample(
                        scratch,
                        start + offset,
                        hz,
                        PortFactors {
                            matrix: sweep.matrix,
                            factors,
                            columns: &self.columns,
                            slots: &self.slots,
                            adjoint: self.adjoint.as_ref(),
                        },
                    )?);
                }
                Ok(())
            },
        )
    }
}

fn dot(row: &[Z], column: &[Z]) -> Z {
    row.iter()
        .zip(column)
        .fold(Z::default(), |s, (&a, &b)| s + a * b)
}

// These are small port-coordinate transforms, independent of the MNA factors.
// For I - V, account for roundoff from subtracting the incident wave.
fn inverse(a: &mut Matrix, inv: &mut Matrix, roundoff_scale: f64) -> bool {
    let n = a.len();
    // A strict factor-of-two gap skips hypot only for clear losers.
    // Retain the rounded magnitudes and the last row on exact pivot ties.
    let smaller = |z: Z, best: f64| z.re.abs() + z.im.abs() < 0.5 * best;
    let scale = a.iter().flatten().fold(roundoff_scale, |m, &v| {
        if smaller(v, m) {
            m
        } else {
            m.max(v.abs())
        }
    });
    let tol = 64. * f64::EPSILON * n as f64 * scale;
    for (i, row) in inv.iter_mut().enumerate() {
        row.fill(Z::default());
        row[i] = ONE;
    }
    for k in 0..n {
        let (mut p, mut best) = (k, a[k][k].abs());
        for (i, row) in a.iter().enumerate().skip(k + 1) {
            if !smaller(row[k], best) {
                let mag = row[k].abs();
                if !mag.total_cmp(&best).is_lt() {
                    (p, best) = (i, mag);
                }
            }
        }
        let pivot = a[p][k];
        if best <= tol {
            return false;
        }
        a.swap(k, p);
        inv.swap(k, p);
        let (above, rest) = a.split_at_mut(k);
        let (row, below) = rest.split_first_mut().unwrap();
        let (left, rest) = inv.split_at_mut(k);
        let (identity, right) = rest.split_first_mut().unwrap();
        let tail = &mut row[k + 1..];
        for v in tail.iter_mut().chain(identity.iter_mut()) {
            *v = *v / pivot;
        }
        // The pivot column and earlier columns are no longer needed.
        for (r, s) in above
            .iter_mut()
            .chain(below)
            .zip(left.iter_mut().chain(right))
        {
            let factor = r[k];
            for (dst, &v) in r[k + 1..].iter_mut().zip(tail.iter()) {
                *dst -= factor * v;
            }
            for (dst, &v) in s.iter_mut().zip(identity.iter()) {
                *dst -= factor * v;
            }
        }
    }
    true
}

// L * R with a diagonal physical-unit scale applied on both sides.
fn parameter(left: &Matrix, right: &Matrix, scale: &[f64]) -> Matrix {
    let mut result = zeros(left.len());
    for ((dst, row), &gain) in result.iter_mut().zip(left).zip(scale) {
        // Stream contiguous rows of R without changing the order of a dot.
        for (&v, r) in row.iter().zip(right) {
            for (sum, &x) in dst.iter_mut().zip(r) {
                *sum += v * x;
            }
        }
        for (v, &s) in dst.iter_mut().zip(scale) {
            *v = *v * gain * s;
        }
    }
    result
}

fn inject(rhs: &mut [Z], p: Node, n: Node, gain: f64) {
    if p != GROUND {
        rhs[p.0].re += gain;
    }
    if n != GROUND {
        rhs[n.0].re -= gain;
    }
}

fn outer_sum(c: &mut Matrix, t: &[Z]) {
    for (i, &v) in t.iter().enumerate() {
        for (sum, &u) in c[i][..=i].iter_mut().zip(t) {
            *sum += v * u.conj();
        }
    }
}

// Keep the small port transforms and both lower triangles in fixed-size
// arrays for the common cases. Sources are still added one at a time in
// registration order, including every copy of a repeated branch.
fn small_covariance<const N: usize>(
    sources: impl Iterator<Item = Result<(Node, Node, f64)>>,
    adjoints: &[Vec<ComplexSum>],
    inv_v: &Matrix,
    inv_roots: &[f64],
    c_b: &mut Matrix,
    c_y: &mut Matrix,
) -> Result<()> {
    let h: [&[_]; N] = std::array::from_fn(|i| adjoints[i].as_slice());
    let inv: [[Z; N]; N] = std::array::from_fn(|i| std::array::from_fn(|j| inv_v[i][j]));
    let mut cb = [[Z::default(); N]; N];
    let mut cy = cb;
    for source in sources {
        let (p, m, density) = source?;
        let amplitude = density.sqrt();
        let b: [Z; N] = std::array::from_fn(|i| {
            noise_weight(h[i], p).difference(noise_weight(h[i], m)) * amplitude
        });
        let isc: [Z; N] = std::array::from_fn(|i| dot(&inv[i], &b) * inv_roots[i]);
        for i in 0..N {
            for j in 0..=i {
                cb[i][j] += b[i] * b[j].conj();
                cy[i][j] += isc[i] * isc[j].conj();
            }
        }
    }
    for i in 0..N {
        c_b[i].copy_from_slice(&cb[i]);
        c_y[i].copy_from_slice(&cy[i]);
    }
    Ok(())
}

fn complete_covariance(c: &mut Matrix) {
    for i in 0..c.len() {
        for j in 0..i {
            c[j][i] = c[i][j].conj();
        }
    }
}

impl Circuit {
    /// Sweep all registered RF ports using up to 20 frequency workers.
    pub fn port_sweep(&self, frequencies: &[f64], backend: &Backend) -> Result<Vec<PortPoint>> {
        self.port_sweep_with_workers(frequencies, SWEEP_CHUNKS, backend)
    }

    /// Return one point per positive frequency, preserving the input order.
    /// At each frequency all port excitations and adjoints share the terminated
    /// circuit's numeric factors. A singular port-coordinate conversion (e.g.
    /// open-circuit Z) leaves the other representations available.
    pub fn port_sweep_with_workers(
        &self,
        frequencies: &[f64],
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<PortPoint>> {
        self.port_sweep_noise(frequencies, workers, false, backend)
    }

    /// Sweep S and the nonsingular Y/Z representations with one shared set
    /// of factors per frequency. No noise is evaluated (empty c_b, no c_y).
    pub fn port_sweep_scattering(
        &self,
        frequencies: &[f64],
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<PortPoint>> {
        if self.core.rf_ports.is_empty() || frequencies.is_empty() {
            return Err(error("RF sweep requires ports and frequencies"));
        }
        if frequencies.iter().any(|f| !f.is_normal() || *f < 0.) {
            return Err(error("RF sweep requires positive finite frequencies"));
        }
        self.with_phase_sweep(backend, |c, _, matrix| {
            let mut sweep = PortSweep::build(c, &matrix, frequencies, workers, false)?;
            sweep.run(frequencies, |scratch, _, hz, factors| {
                c.port_point::<false, false>(hz, scratch, factors, empty(), empty())
                    .map(|(point, _)| point)
            })
        })
    }

    /// Opt in to native BSIM4 and junction flicker. As in ngspice-47 .sp,
    /// explicit Verilog-A and behavioral noise injections always apply.
    pub fn port_sweep_noise(
        &self,
        frequencies: &[f64],
        workers: usize,
        flicker: bool,
        backend: &Backend,
    ) -> Result<Vec<PortPoint>> {
        self.map_port_noise::<false, _>(frequencies, workers, flicker, backend, |p, _| p)
    }

    /// S parameters and the two reflection margins 1 - |Sii|². Near total
    /// reflection the margins retain information lost in the rounded waves.
    /// With noise disabled, only S and the margins are computed.
    pub fn two_port_sweep(
        &self,
        frequencies: &[f64],
        workers: usize,
        noise: bool,
        backend: &Backend,
    ) -> Result<Vec<(PortPoint, [f64; 2])>> {
        if self.core.rf_ports.len() != 2 || frequencies.is_empty() {
            return Err(error("two-port sweep requires two ports and frequencies"));
        }
        if noise {
            return self
                .map_port_noise::<true, _>(frequencies, workers, false, backend, |p, m| (p, m));
        }
        if frequencies
            .iter()
            .any(|f| !f.is_finite() || *f < 0. || f.is_subnormal())
        {
            return Err(error("invalid two-port sweep frequency"));
        }
        self.with_lti(backend, |c, _, matrix| {
            let mut sweep = PortSweep::new(c, &matrix, frequencies, workers)?;
            sweep.run(frequencies, |scratch, _, hz, factors| {
                c.port_point::<false, true>(
                    hz,
                    scratch,
                    factors,
                    std::iter::empty(),
                    std::iter::empty(),
                )
            })
        })
    }

    fn map_port_noise<const MARGINS: bool, T: Send>(
        &self,
        frequencies: &[f64],
        workers: usize,
        flicker: bool,
        backend: &Backend,
        project: impl Fn(PortPoint, [f64; 2]) -> T + Sync,
    ) -> Result<Vec<T>> {
        self.reject_osdi_delay()?;
        if self.core.rf_ports.is_empty() || frequencies.is_empty() {
            return Err(error("RF sweep requires ports and frequencies"));
        }
        self.validate_noise_sweep(frequencies, workers)?;
        self.with_lti(backend, |c, bias, matrix| {
            let sources = c.bias_sources(bias, None, flicker)?;
            let chunk_len = c.noise_chunk_len();
            let mut points = Vec::new();
            let mut sweep = PortSweep::new(c, &matrix, frequencies, workers.min(chunk_len))?;
            for chunk in frequencies.chunks(chunk_len) {
                // Only native noise tapes require a strictly increasing grid.
                // Keep the matrix sweep in caller order, including repeats.
                let sorted =
                    (chunk_len != usize::MAX && !chunk.is_sorted_by(|a, b| a < b)).then(|| {
                        let mut grid = chunk.to_vec();
                        grid.sort_unstable_by(f64::total_cmp);
                        grid.dedup();
                        grid
                    });
                let tapes =
                    c.record_noise_tapes(bias, sorted.as_deref().unwrap_or(chunk), workers)?;
                let rows: Vec<_> = tapes
                    .iter()
                    .flat_map(|t| {
                        t.sources().iter().enumerate().map(move |(i, (_, p, n))| {
                            (
                                c.noise_tape_row(*p),
                                c.noise_tape_row(*n),
                                flicker || t.model_flicker != Some(i),
                            )
                        })
                    })
                    .collect();
                let batch = sweep.run(chunk, |scratch, index, hz, factors| {
                    let builtin = sources.iter().map(|s| Ok((s.p, s.n, s.density(hz)?)));
                    let tape_index = sorted.as_ref().map_or(index, |grid| {
                        grid.partition_point(|&frequency| frequency < hz)
                    });
                    // Each descriptor source drives its equation pair once. For
                    // PSP103 the AC matrix itself transfers the internal NOII flow.
                    let native = rows
                        .iter()
                        .zip(tapes.iter().flat_map(|t| t.densities(tape_index).unwrap()))
                        .filter_map(|(&(p, n, include), &density)| {
                            include.then_some(Ok((p, n, density)))
                        });
                    let (point, margins) = c.port_point::<true, MARGINS>(
                        hz,
                        scratch,
                        factors,
                        builtin.chain(native),
                        tapes.iter().filter_map(|t| t.drain_gate),
                    )?;
                    Ok(project(point, margins))
                })?;
                if chunk.len() == frequencies.len() {
                    return Ok(batch);
                }
                if points.is_empty() {
                    points.reserve_exact(frequencies.len());
                }
                points.extend(batch);
            }
            Ok(points)
        })
    }

    // The adjoint drive is 1/sqrt(Z0), so the incident power is 1/4.
    // In a reciprocal RLC network the adjoint voltages are also the driven
    // voltages. Sum only real losses, including the other matched load.
    // Neither reactive branches nor the driving termination dissipate DUT power.
    fn reflection_margin(&self, j: usize, h: &[ComplexSum]) -> f64 {
        let port = self.core.rf_ports[j];
        if self.core.passive_rlc && self.switches.is_empty() && self.core.shorts.is_empty() {
            let losses = self.core.resistors.iter().copied().chain(
                self.core
                    .rf_ports
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != j)
                    .map(|(_, p)| (p.p, p.n, p.z0)),
            );
            return 4.
                * losses
                    .map(|(p, n, r)| {
                        let drop = noise_weight(h, p).difference(noise_weight(h, n));
                        drop.power().weighted(r.recip()).value()
                    })
                    .sum::<f64>();
        }

        // Even for a nonreciprocal DUT the diagonal transfer is unchanged
        // by transposition. Use the stamped conductance and keep both words
        // until after forming the signed real power V * conj(I_in).
        let mut voltage = ComplexSum::default();
        voltage.add_scaled(noise_weight(h, self.residual_row(port.p)), ONE);
        voltage.add_scaled(noise_weight(h, self.residual_row(port.n)), ONE * -1.);
        let mut current = ComplexSum::from(ONE * port.inv_root());
        current.add_scaled(voltage, ONE * -port.z0.recip());
        4. * voltage.real_inner(current)
    }

    fn port_point<const NOISE: bool, const MARGINS: bool>(
        &self,
        hz: f64,
        scratch: &mut PortScratch,
        point: PortFactors<'_>,
        sources: impl Iterator<Item = Result<(Node, Node, f64)>>,
        pairs: impl Iterator<Item = zams_osdi::DrainGate>,
    ) -> Result<(PortPoint, [f64; 2])> {
        let PortFactors {
            matrix,
            mut factors,
            columns,
            slots,
            adjoint,
        } = point;
        let mut margins = [0.; 2];
        let ports = &self.core.rf_ports;
        let n = ports.len();
        // Check growth once for the whole point. Two-port margins can
        // still force refinement of an individual nearly reflecting port.
        scratch.noise.residuals.clear();
        let mut refine_all = false;
        let mut batched = 0;
        if NOISE || n >= WIDTH {
            match &factors {
                Factors::Planned(plan, f, _) => {
                    let plan = adjoint.map_or(*plan, |a| &a.plan);
                    // This prepares only the growth check and residual coefficients.
                    plan.prepare_adjoint(f, hz, false, &mut scratch.noise);
                    refine_all = !scratch.noise.residuals.is_empty();
                    if !MARGINS && !refine_all && !slots.is_empty() {
                        batched = scratch.solve_panels::<NOISE>(plan, f, columns, slots);
                    }
                }
                Factors::Pivoted(lane) if n >= WIDTH => {
                    refine_all = lane
                        .lu
                        .noise_factor(matrix.noise_tails(hz))
                        .needs_refinement();
                    if !NOISE && refine_all {
                        scratch
                            .noise
                            .residuals
                            .extend(matrix.noise_tails(hz).enumerate().map(|(k, tail)| {
                                (matrix.pattern.row_idx[k], lane.values[k] * -1., -tail.im)
                            }));
                    }
                }
                _ => {}
            }
        }
        if !NOISE && refine_all {
            scratch.solve_refined(self, matrix, &mut factors);
            batched = n;
        }
        let PortScratch {
            roots,
            inv_roots,
            rhs,
            noise,
            adjoints,
            v,
            current,
            elimination,
            inv_v,
            b,
            isc,
            ..
        } = scratch;
        for (j, port) in ports.iter().enumerate().skip(batched) {
            // Preserve the AC unit-current drive and normalization order
            // for noise-disabled sweeps, including selected port subsets.
            // Noise sweeps drive a normalized incident wave of 1/2.
            rhs.fill(Z::default());
            inject(
                rhs,
                self.residual_row(port.p),
                self.residual_row(port.n),
                if NOISE { inv_roots[j] } else { 1. },
            );
            match &mut factors {
                Factors::Planned(plan, f, work) => {
                    plan.solve_columns(f, rhs, work, columns.iter().copied())
                }
                Factors::Pivoted(_) => factors.solve(rhs),
            }
            for (i, out) in ports.iter().enumerate() {
                let drop = value(rhs, out.p) - value(rhs, out.n);
                let normalized = if NOISE { drop } else { drop * inv_roots[j] };
                v[i][j] = normalized * inv_roots[i];
            }

            // Refine before cancellation costs more than five decimal
            // digits, even when the LU pivots themselves are well scaled.
            if MARGINS {
                let u = ComplexSum::from(v[j][j]);
                let mut i = ComplexSum::from(ONE);
                i.add(v[j][j] * -1.);
                margins[j] = 4. * u.real_inner(i);
            }
            let refine = MARGINS && margins[j].abs() < 1e-5;
            if !NOISE && !refine {
                continue;
            }
            // Bilinear transpose gives the complex transfer directly. Conjugation
            // belongs on the second output in the spectral outer product.
            let out = &mut adjoints[j];
            match &mut factors {
                Factors::Pivoted(lane) => {
                    rhs.fill(Z::default());
                    inject(rhs, port.p, port.n, inv_roots[j]);
                    if n >= WIDTH && !refine_all && !refine {
                        lane.lu.solve_transpose(rhs, &mut lane.work);
                        for (x, &v) in out.iter_mut().zip(rhs.iter()) {
                            *x = ComplexSum::from(v);
                        }
                        continue;
                    }
                    let general = noise
                        .general
                        .get_or_insert_with(|| NoiseAdjointScratch::new(rhs.len()));
                    let h = general.solve_with_refinement(
                        &lane.lu,
                        matrix.noise_tails(hz),
                        rhs,
                        &mut lane.work,
                        refine_all || refine,
                    )?;
                    out.copy_from_slice(h);
                }
                Factors::Planned(plan, f, work) => {
                    let plan = adjoint.map_or(*plan, |a| &a.plan);
                    let rhs = &mut rhs[..plan.columns.len()];
                    rhs.fill(Z::default());
                    let row = |node: Node| match adjoint {
                        Some(a) if node != GROUND => Node(a.input[node.0]),
                        _ => node,
                    };
                    inject(rhs, row(port.p), row(port.n), inv_roots[j]);
                    if refine && noise.residuals.is_empty() {
                        plan.prepare_adjoint(f, hz, true, noise);
                    }
                    let h =
                        plan.solve_adjoint::<true>(f, rhs, work, noise, refine_all || refine)?;
                    if let Some(a) = adjoint {
                        for (x, &i) in out.iter_mut().zip(&a.output) {
                            *x = h[i];
                        }
                    } else {
                        out.copy_from_slice(h);
                    }
                }
            }
            if refine {
                margins[j] = self.reflection_margin(j, out);
            }
        }
        let mut s = zeros(n);
        for i in 0..n {
            for j in 0..n {
                let incident = Z::new(f64::from(i == j), 0.);
                current[i][j] = incident - v[i][j];
                s[i][j] = v[i][j] - current[i][j];
            }
        }
        // Only the noiseless two-port stability sweep needs S alone.
        let want_yz = NOISE || !MARGINS;
        let (y, z) = if want_yz {
            elimination.clone_from(v);
            let y = inverse(elimination, inv_v, 0.).then(|| parameter(current, inv_v, inv_roots));
            // Consume current after Y, preserving inv_v for optional noise.
            let z = inverse(current, elimination, 1.).then(|| parameter(v, elimination, roots));
            (y, z)
        } else {
            (None, None)
        };
        if !NOISE {
            if [Some(&s), y.as_ref(), z.as_ref()]
                .into_iter()
                .flatten()
                .any(|m| m.iter().flatten().any(|z| !z.is_finite()))
            {
                return Err(error(format!("non-finite RF port response at {hz} Hz")));
            }
            return Ok((
                PortPoint {
                    frequency_hz: hz,
                    s,
                    y,
                    z,
                    c_b: Vec::new(),
                    c_y: None,
                },
                margins,
            ));
        }
        let mut c_b = zeros(n);
        let mut c_y = y.is_some().then(|| zeros(n));
        let mut sources = sources.fuse();
        if let Some(c) = &mut c_y {
            match n {
                2 => small_covariance::<2>(&mut sources, adjoints, inv_v, inv_roots, &mut c_b, c)?,
                4 => small_covariance::<4>(&mut sources, adjoints, inv_v, inv_roots, &mut c_b, c)?,
                8 => small_covariance::<8>(&mut sources, adjoints, inv_v, inv_roots, &mut c_b, c)?,
                16 => {
                    small_covariance::<16>(&mut sources, adjoints, inv_v, inv_roots, &mut c_b, c)?
                }
                _ => {}
            }
        }
        let mut accumulate = |b: &[Z]| {
            outer_sum(&mut c_b, b);
            if let Some(c) = &mut c_y {
                // The short-circuit current is R^(-1/2) V^(-1) b, up to
                // a common sign that cancels in its covariance.
                for (i, row) in inv_v.iter().enumerate() {
                    isc[i] = dot(row, b) * inv_roots[i];
                }
                outer_sum(c, isc);
            }
        };
        for source in sources {
            let (p, m, density) = source?;
            let amplitude = density.sqrt();
            for (out, h) in b.iter_mut().zip(adjoints.iter()) {
                *out = noise_weight(h, p).difference(noise_weight(h, m)) * amplitude;
            }
            accumulate(b);
        }
        for pair in pairs {
            for (out, h) in b.iter_mut().zip(adjoints.iter()) {
                *out = self.pair_transfer(pair, h, hz);
            }
            accumulate(b);
        }
        let scattering: &[Vec<Z>] = match factors {
            Factors::Planned(..) => &[],
            Factors::Pivoted(lane) => &lane.scattering,
        };
        for (channel, s) in self.channels.iter().zip(scattering) {
            for mode in channel.noise_modes(s, self.core.temperature)? {
                for (out, h) in b.iter_mut().zip(adjoints.iter()) {
                    *out = wave_transfer(h, &channel.waves, &mode);
                }
                accumulate(b);
            }
        }
        complete_covariance(&mut c_b);
        if let Some(c) = &mut c_y {
            complete_covariance(c);
        }
        if [Some(&s), y.as_ref(), z.as_ref(), Some(&c_b), c_y.as_ref()]
            .into_iter()
            .flatten()
            .any(|matrix| matrix.iter().flatten().any(|v| !v.is_finite()))
        {
            return Err(error(format!("non-finite RF port response at {hz} Hz")));
        }
        Ok((
            PortPoint {
                frequency_hz: hz,
                s,
                y,
                z,
                c_b,
                c_y,
            },
            margins,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        tests::{baseline_sweep, four_way},
        BiasNoise, SweepLane,
    };
    use super::*;
    use crate::sparse_lu::SparseLuBackend;
    use crate::{mock_fixture, CircuitBuilder};

    #[test]
    fn port_diagnostics_detect_coherent_gain_and_asymmetry() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for _ in 0..8 {
            let p = b.private_node();
            b.rf_port(p, GROUND, 50., 0.)?;
            b.resistor(p, GROUND, 75.);
        }
        let mut p = b.build()?.port_sweep(&[1e6], &Backend::Auto)?.remove(0);
        assert!(p.is_reciprocal(0.) && p.is_passive(0.));
        // Every column has norm below one, yet the common mode gains 1.6.
        p.s = vec![vec![ONE * 0.2; 8]; 8];
        assert!(p.is_reciprocal(0.) && !p.is_passive(1e-10));
        p.s[1][0].im = 0.25;
        assert!(!p.is_reciprocal(0.24) && p.is_reciprocal(0.25));
        Ok(())
    }

    fn point_bits(p: &PortPoint) -> Vec<u64> {
        let mut words = vec![p.frequency_hz.to_bits()];
        for m in [
            Some(&p.s),
            p.y.as_ref(),
            p.z.as_ref(),
            Some(&p.c_b),
            p.c_y.as_ref(),
        ] {
            words.push(u64::from(m.is_some()));
            if let Some(m) = m {
                for row in m {
                    assert_eq!(row.len(), p.s.len());
                    for z in row {
                        words.extend([z.re.to_bits(), z.im.to_bits()]);
                    }
                }
            }
        }
        words
    }

    fn scattering_ladder(n: usize, shunt: f64) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let mut prev = GROUND;
        for i in 0..40 {
            let p = b.private_node();
            if i % (40 / n) == 0 {
                b.rf_port(p, GROUND, 37. + i as f64, 0.)?;
            }
            b.resistor(p, prev, if i == 0 { shunt } else { 11. });
            b.capacitor(p, GROUND, 1e-12);
            if i == 30 {
                b.capacitor(p, prev, 2e-9);
            }
            prev = p;
        }
        b.build()
    }

    fn network_entries(p: &PortPoint) -> impl Iterator<Item = Z> + '_ {
        p.s.iter()
            .chain(p.y.as_ref().unwrap())
            .chain(p.z.as_ref().unwrap())
            .flatten()
            .copied()
    }

    #[test]
    fn scattering_refines_planned_and_pivoted_drives() -> Result<()> {
        let short = [1e11, 1e8];
        let grid = short.repeat(SWEEP_CHUNKS);
        for n in [4, 5, 8] {
            // A 50 ohm shunt keeps Y11 small enough for an absolute 1e-12 check.
            let c = scattering_ladder(n, 50.)?;
            for (freqs, pivoted) in [(short.as_slice(), true), (grid.as_slice(), false)] {
                let points = c.port_sweep_scattering(freqs, 1, &Backend::Auto)?;
                let reference = c.port_sweep_with_workers(freqs, 1, &Backend::Auto)?;
                assert_eq!(points.len(), freqs.len());
                assert_eq!(reference.len(), freqs.len());
                for (p, q) in points.iter().zip(&reference) {
                    assert_eq!(p.frequency_hz, q.frequency_hz);
                    assert!(p.c_b.is_empty() && p.c_y.is_none());
                    for (u, v) in network_entries(p).zip(network_entries(q)) {
                        assert!((u - v).abs() <= 1e-12, "{u:?} vs {v:?}");
                    }
                }
                // The floating capacitor triggers refinement only at 100 GHz.
                c.with_phase_sweep(&Backend::Auto, |c, _, matrix| {
                    let mut sweep = PortSweep::build(c, &matrix, freqs, 1, false)?;
                    sweep.run(&short, |w, i, hz, f| {
                        assert_eq!(matches!(f.factors, Factors::Pivoted(_)), pivoted);
                        let (p, _) = c.port_point::<false, false>(hz, w, f, empty(), empty())?;
                        assert_eq!(w.noise.residuals.is_empty(), i == 1);
                        assert_eq!(w.panel.is_empty(), pivoted || i == 0);
                        assert_eq!(point_bits(&p), point_bits(&points[i]));
                        Ok(())
                    })
                })?;
            }
        }
        Ok(())
    }

    #[test]
    fn scattering_panels_match_scalar_near_reflection_and_noise_sweep() -> Result<()> {
        for n in [4, 5, 8] {
            let c = scattering_ladder(n, 1e-5)?;
            let short = [1e6, 1e8, 1e7, 1e11];
            let grid = short.repeat(SWEEP_CHUNKS);
            // A short grid forces scalar solves with the same pivot history.
            let scalar = c.port_sweep_scattering(&short, 1, &Backend::Auto)?;
            assert!(scalar[0].s[0][0].abs() > 0.999999);
            let reference = c.port_sweep_with_workers(&grid, 1, &Backend::Auto)?;
            for workers in [1, 4, 20] {
                let points = c.port_sweep_scattering(&grid, workers, &Backend::Auto)?;
                assert_eq!(points.len(), grid.len());
                for (k, (p, q)) in points.iter().zip(&reference).enumerate() {
                    assert_eq!(point_bits(p), point_bits(&scalar[k % short.len()]));
                    assert!(p.c_b.is_empty() && p.c_y.is_none());
                    for (u, v) in network_entries(p).zip(network_entries(q)) {
                        assert!((u - v).abs() <= 1e-12 * v.abs().max(1.), "{u:?} vs {v:?}");
                    }
                }
            }
        }
        Ok(())
    }

    // Independent allocating path for built-in sources and passive channels.
    // In particular, build the noise factor once and give each port its own
    // selector and freshly allocated, refined adjoint.
    fn baseline_point(
        c: &Circuit,
        matrix: &FrozenMatrix,
        sources: &[BiasNoise],
        hz: f64,
        lane: &mut SweepLane,
    ) -> Result<PortPoint> {
        let ports = &c.core.rf_ports;
        let n = ports.len();
        let roots: Vec<_> = ports.iter().map(|p| p.z0.sqrt()).collect();
        let inv_roots: Vec<_> = ports.iter().map(|p| p.inv_root()).collect();
        let factor = lane.lu.noise_factor(matrix.noise_tails(hz));
        let mut v = zeros(n);
        let mut adjoints = Vec::new();
        for (j, port) in ports.iter().enumerate() {
            let mut x = vec![Z::default(); lane.work.len()];
            inject(
                &mut x,
                c.residual_row(port.p),
                c.residual_row(port.n),
                inv_roots[j],
            );
            factor.lu.solve(&mut x, &mut lane.work);
            for (i, out) in ports.iter().enumerate() {
                v[i][j] = (value(&x, out.p) - value(&x, out.n)) * inv_roots[i];
            }
            let mut h = vec![Z::default(); lane.work.len()];
            inject(&mut h, port.p, port.n, inv_roots[j]);
            adjoints.push(factor.refined_adjoint(&h, &mut lane.work)?);
        }
        let mut current = zeros(n);
        let mut s = zeros(n);
        for i in 0..n {
            for j in 0..n {
                current[i][j] = Z::new(f64::from(i == j), 0.) - v[i][j];
                s[i][j] = v[i][j] - current[i][j];
            }
        }
        let invert = |mut a, scale| {
            let mut inv = zeros(n);
            inverse(&mut a, &mut inv, scale).then_some(inv)
        };
        let inv_v = invert(v.clone(), 0.);
        let y = inv_v.as_ref().map(|a| parameter(&current, a, &inv_roots));
        let z = invert(current, 1.).map(|a| parameter(&v, &a, &roots));
        let mut c_b = zeros(n);
        let mut c_y = inv_v.as_ref().map(|_| zeros(n));
        let mut accumulate = |b: Vec<Z>| {
            outer_sum(&mut c_b, &b);
            if let (Some(a), Some(c)) = (&inv_v, &mut c_y) {
                let isc: Vec<_> = a
                    .iter()
                    .zip(&inv_roots)
                    .map(|(row, &r)| dot(row, &b) * r)
                    .collect();
                outer_sum(c, &isc);
            }
        };
        for src in sources {
            let amplitude = (src.white + src.flicker.density(hz)?).sqrt();
            accumulate(
                adjoints
                    .iter()
                    .map(|h| noise_weight(h, src.p).difference(noise_weight(h, src.n)) * amplitude)
                    .collect(),
            );
        }
        for (channel, scattering) in c.channels.iter().zip(&lane.scattering) {
            for mode in channel.noise_modes(scattering, c.core.temperature)? {
                accumulate(
                    adjoints
                        .iter()
                        .map(|h| wave_transfer(h, &channel.waves, &mode))
                        .collect(),
                );
            }
        }
        complete_covariance(&mut c_b);
        if let Some(c) = &mut c_y {
            complete_covariance(c);
        }
        Ok(PortPoint {
            frequency_hz: hz,
            s,
            y,
            z,
            c_b,
            c_y,
        })
    }

    #[test]
    fn port_residual_matches_compensated_products_bitwise() {
        let bits = |z: Z| [z.re.to_bits(), z.im.to_bits()];
        let tiny = f64::from_bits(1);
        let mut seed = 0x7d13_0426_85cf_213b_u64;
        let mut next = |exp: i32| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            f64::from_bits((seed & !(0x7ff << 52)) | (((exp + 1023) as u64) << 52))
        };
        for e in [-1023, -512, -460, -459, -1, 0, 459, 460, 500] {
            for _ in 0..64 {
                let v = Z::new(next(e), next(e));
                let g = next(2);
                let c = next(-5);
                let entries = [
                    (0, Z::new(g, -0.), 0.),
                    (1, Z::new(-0., c), c * f64::EPSILON),
                    (0, Z::new(g, c), -tiny),
                ];
                let mut h = [ComplexSum::from(v), ComplexSum::from(Z::new(-0., -tiny))];
                for first in [true, false] {
                    let mut expected = ComplexSum::default();
                    for &(i, a, low) in &entries {
                        expected.add_scaled(h[i], a);
                        if low != 0. {
                            expected.add_scaled(h[i], Z::new(-0., low));
                        }
                    }
                    let actual = if first {
                        port_residual::<true>(Z::default(), &entries, &h)
                    } else {
                        port_residual::<false>(Z::default(), &entries, &h)
                    };
                    assert_eq!(bits(actual), bits(expected.value()));
                    h[0].add(Z::new(next(e), next(e)) * f64::EPSILON);
                    h[1].add(Z::new(-tiny, tiny));
                }
            }
        }
    }

    #[test]
    fn repeated_branches_keep_port_noise_and_reflection_bits() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, q] = ["p", "q"].map(|s| b.node(s));
        b.rf_port(p, GROUND, 37., 0.)?;
        b.rf_port(q, GROUND, 75., 0.)?;
        b.resistor(q, GROUND, 90.);
        b.capacitor(p, GROUND, 1e-3);
        let mut legs = Vec::new();
        for i in 0..40 {
            let t = b.private_node();
            legs.push(t);
            b.resistor(p, t, 19.);
            b.resistor(t, q, 31.);
            // A one-bit change must keep this branch separate.
            b.capacitor(p, t, if i == 0 { 1e-6_f64.next_up() } else { 1e-6 });
            b.capacitor(t, q, 4e-6);
        }
        let c = b.build()?;
        let grid = [1., 1e9, 1e4, 1., 1e7].repeat(9);
        let expected = c.with_lti(&Backend::Auto, |c, bias, matrix| {
            let sweep = PortSweep::new(c, &matrix, &grid, 1)?;
            let compact = sweep.adjoint.as_ref().unwrap();
            assert!(compact.plan.columns.len() < matrix.pattern.n);
            assert_ne!(compact.input[legs[0].0], compact.input[legs[1].0]);
            let sources = c.bias_sources(bias, None, false)?;
            baseline_sweep(&matrix, &grid, 1, |hz, lane| {
                Ok(point_bits(&baseline_point(c, &matrix, &sources, hz, lane)?))
            })
        })?;
        for workers in [1, 4, 8] {
            let actual = c.port_sweep_with_workers(&grid, workers, &Backend::Auto)?;
            assert_eq!(expected, actual.iter().map(point_bits).collect::<Vec<_>>());
        }
        for noise in [true, false] {
            let points = c.two_port_sweep(&grid, 4, noise, &Backend::Auto)?;
            for ((p, m), &hz) in points.iter().zip(&grid) {
                let (single, margins) =
                    c.two_port_sweep(&[hz], 1, noise, &Backend::Auto)?.remove(0);
                assert_eq!(point_bits(p), point_bits(&single));
                assert_eq!(m.map(f64::to_bits), margins.map(f64::to_bits));
            }
        }
        Ok(())
    }

    #[test]
    fn port_pivot_fallback_keeps_the_accepted_prefix() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, out] = ["a", "out"].map(|s| b.node(s));
        b.rf_port(a, GROUND, 100., 0.)?;
        b.rf_port(out, GROUND, 1.7, 0.)?;
        b.capacitor(a, GROUND, 1e-3);
        b.capacitor(out, GROUND, 2e-3);
        b.vccs(out, GROUND, a, GROUND, 1.);
        b.vccs(a, GROUND, out, GROUND, 0.37);
        for _ in 0..40 {
            let t = b.private_node();
            b.resistor(t, GROUND, 47.);
            b.capacitor(t, GROUND, 1e-9);
        }
        let c = b.build()?;
        let grid = [1., 73., 1e3, 73.].repeat(SWEEP_CHUNKS);
        let expected = c.with_lti(&Backend::Auto, |c, bias, matrix| {
            let mut sweep = PortSweep::new(c, &matrix, &grid, 1)?;
            let path = sweep.run(&grid, |_, _, _, point| {
                Ok(matches!(point.factors, Factors::Planned(..)))
            })?;
            assert_eq!(path, [true, true, false, false].repeat(SWEEP_CHUNKS));
            let sources = c.bias_sources(bias, None, false)?;
            baseline_sweep(&matrix, &grid, 1, |hz, lane| {
                Ok(point_bits(&baseline_point(c, &matrix, &sources, hz, lane)?))
            })
        })?;
        for workers in [1, 4, 8] {
            let actual = c.port_sweep_with_workers(&grid, workers, &Backend::Auto)?;
            assert_eq!(expected, actual.iter().map(point_bits).collect::<Vec<_>>());
        }
        Ok(())
    }

    #[test]
    fn port_scratch_four_way_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, q, r] = ["p", "q", "r"].map(|name| b.node(name));
        b.rf_port(p, r, 37., 0.3)?;
        b.rf_port(r, q, 81., 0.)?;
        b.resistor(r, GROUND, 10.);
        b.resistor(q, r, 120.);
        b.capacitor(p, q, 1.7e-6);
        b.diode_model(
            p,
            r,
            crate::DiodeModel {
                kf: 1e-14,
                ..Default::default()
            },
        )?;
        let model = crate::passive::PassiveModel::from_modes(
            vec![2e-9, 3e-9],
            vec![0.1, 0.3, 0.3, -0.2],
            vec![],
        )?;
        b.passive_nport(&[(p, r, 37.), (r, q, 81.)], model.into())?;
        let c = b.build()?;
        let grid = [0.5, 1e8, 1e8, 2.3e4, 1., 1e7, 1.7].repeat(7);
        for flicker in [false, true] {
            four_way(|baseline, workers| {
                if baseline {
                    c.with_lti(&Backend::Auto, |c, bias, matrix| {
                        let sources = c.bias_sources(bias, None, flicker)?;
                        baseline_sweep(&matrix, &grid, workers, |hz, lane| {
                            Ok(point_bits(&baseline_point(c, &matrix, &sources, hz, lane)?))
                        })
                    })
                } else {
                    Ok(c.port_sweep_noise(&grid, workers, flicker, &Backend::Auto)?
                        .iter()
                        .map(point_bits)
                        .collect())
                }
            })?;
        }
        Ok(())
    }

    #[test]
    fn port_scratch_survives_singular_bases_across_batches() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, q] = ["p", "q"].map(|name| b.node(name));
        b.rf_port(p, GROUND, 50., 0.)?;
        b.rf_port(q, GROUND, 50., 0.)?;
        b.resistor(p, GROUND, 50.);
        b.capacitor(q, GROUND, 1e-3);
        let c = b.build()?;
        c.with_lti(&Backend::Auto, |c, bias, matrix| {
            let sources = c.bias_sources(bias, None, false)?;
            let mut sweep = PortSweep::new(c, &matrix, &[1.], 1)?;
            let mut storage = None;
            for hz in [1., 1e-20, 1e16, 1.] {
                let points = sweep.run(&[hz], |scratch, _, hz, factors| {
                    let Factors::Pivoted(lane) = factors.factors else {
                        unreachable!()
                    };
                    let expected = baseline_point(c, &matrix, &sources, hz, lane)?;
                    let builtin = sources.iter().map(|s| Ok((s.p, s.n, s.density(hz)?)));
                    let (point, _) = c.port_point::<true, false>(
                        hz,
                        scratch,
                        PortFactors {
                            factors: Factors::Pivoted(lane),
                            ..factors
                        },
                        builtin,
                        std::iter::empty(),
                    )?;
                    assert_eq!(point_bits(&point), point_bits(&expected));
                    assert_eq!(point.c_b[0][1].im.to_bits(), (-0.0_f64).to_bits());
                    Ok(point)
                })?;
                assert_eq!(points[0].y.is_some(), hz != 1e16);
                assert_eq!(points[0].z.is_some(), hz != 1e-20);
                let scratch = &sweep.lanes[0].1;
                let buffers = (
                    scratch.rhs.as_ptr(),
                    scratch.adjoints[0].as_ptr(),
                    scratch.v[0].as_ptr(),
                );
                assert_eq!(*storage.get_or_insert(buffers), buffers);
            }
            Ok(())
        })
    }

    #[test]
    fn osdi_port_sweep_preserves_unsorted_and_repeated_frequencies() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        // The compatibility fixture exposes the resistor's 1/f noise source.
        unsafe { builder.load_osdi_library(mock_fixture::compile_mock("compat"))? };
        let p = builder.node("p");
        builder.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        builder.rf_port(p, GROUND, 50., 0.)?;
        let circuit = builder.build()?;
        let low = circuit.port_sweep(&[1.0], &Backend::Auto)?;
        let high = circuit.port_sweep(&[1e6], &Backend::Auto)?;
        assert!(low[0].c_b[0][0].re > high[0].c_b[0][0].re);

        let bits = |point: &PortPoint| {
            let matrices = [
                &point.s,
                point.y.as_ref().unwrap(),
                point.z.as_ref().unwrap(),
                &point.c_b,
                point.c_y.as_ref().unwrap(),
            ];
            let values = matrices.map(|m| [m[0][0].re.to_bits(), m[0][0].im.to_bits()]);
            (point.frequency_hz.to_bits(), values)
        };
        let grid = [1e6, 1.0, 1.0];
        let expected = [bits(&high[0]), bits(&low[0]), bits(&low[0])];
        for points in [
            circuit.port_sweep_with_workers(&grid, 1, &Backend::Auto)?,
            circuit.port_sweep(&grid, &Backend::Auto)?,
        ] {
            assert_eq!(points.iter().map(bits).collect::<Vec<_>>(), expected);
        }
        Ok(())
    }
}
