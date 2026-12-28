//! Incremental DC and small-signal sensitivities at a fixed linearization.
//!
//! Build one [DeltaAdjointCache] per frequency, drive b and readout c. The
//! transfer is H = cᴴx, so a unit voltage selector measures Vout. Each call to
//! [DeltaAdjointCache::apply] replaces element values in the last accepted
//! design. Rank counts nonzero element stamps relative to the original LU.
//! A cold solve leaves that LU available for later edits and reversions.
//!
//! Helix factors the real DC matrix or the sparse real representation of
//! G + jωC. Its real transpose then represents exactly the Hermitian adjoint.
//! The row-based [crate::sparse_lu::woodbury] kernel counts up to four real
//! rows for a floating AC branch. Here the same identity-plus-update system
//! is formed in complex element coordinates, one column per branch, and its
//! pivoted factors serve both directions. The cache uses O(n k) storage
//! beyond the sparse LU and network. After the two solves, a single pass
//! over the parameters yields all four real derivatives per element.

use crate::complex::ComplexSum;
use crate::linear::{all_finite, parallel, Csc, Matrix};
use crate::sparse_lu::woodbury::WoodburyConfig;
pub use crate::sparse_lu::woodbury::{WoodburyFallback, MAX_RANK};
use crate::sparse_lu::{CscPattern, HelixLu};
use crate::{error, Complex64 as Z, Node, OrderingPolicy, Result, GROUND};
use std::collections::BTreeMap;
use std::f64::consts::{LN_10, TAU};
use WoodburyFallback::{IllConditioned, NonFinite, RankExceeded, ResidualExceeded};

/// Terminals index the drive vector or are [GROUND]. Values are in SI units.
/// Each element owns one parameter, in slice order.
#[derive(Clone, Copy, Debug)]
pub enum Element {
    Resistor(Node, Node, f64),
    Capacitor(Node, Node, f64),
    Inductor(Node, Node, f64),
    Conductance(Node, Node, f64),
    /// Current from p to n is gm times V(cp, cn). Allows signed gains.
    Vccs(Node, Node, Node, Node, f64),
}

#[derive(Clone, Copy, Debug)]
pub struct DeltaAdjointConfig {
    /// Zero selects DC.
    pub frequency_hz: f64,
    pub workers: usize,
    /// Maximum componentwise backward error for each solve, including fallback.
    pub tol: f64,
}

impl Default for DeltaAdjointConfig {
    fn default() -> Self {
        Self {
            frequency_hz: 0.,
            workers: 1,
            tol: 1e-13,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DeltaAdjointMode {
    WoodburyReuse,
    ColdFallback { reason: WoodburyFallback },
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Gradient {
    /// Cartesian derivatives of cᴴx with respect to the physical parameter.
    pub d_output: Z,
    /// Derivative of 20 log10 |H|.
    pub d_db: f64,
    /// Local phase derivative in radians per parameter unit.
    pub d_phase_rad: f64,
}

#[derive(Debug)]
pub struct DeltaAdjointResult {
    pub mode: DeltaAdjointMode,
    pub rank: usize,
    /// Full sparse factorizations during this call.
    pub new_factorizations: u64,
    pub forward_residual: f64,
    pub adjoint_residual: f64,
    pub output: Z,
    /// Original unknowns followed by inductor currents in element order.
    pub forward: Vec<Z>,
    pub adjoint: Vec<Z>,
    pub gradients: Vec<Gradient>,
}

#[derive(Clone, Copy)]
struct Port(Node, Node);

impl Port {
    fn validate(self, n: usize) -> Result<()> {
        if self.0 == self.1 || [self.0, self.1].iter().any(|&p| p != GROUND && p.0 >= n) {
            return Err(error("invalid delta adjoint terminal pair"));
        }
        Ok(())
    }

    fn entries(self) -> impl Iterator<Item = (usize, f64)> {
        [(self.0, 1.), (self.1, -1.)]
            .into_iter()
            .filter_map(|(p, sign)| (p != GROUND).then_some((p.0, sign)))
    }

    fn project(self, x: &[Z]) -> Z {
        let at = |p: Node| if p == GROUND { Z::default() } else { x[p.0] };
        at(self.0) - at(self.1)
    }
}

#[derive(Clone, Copy)]
enum Law {
    Resistance,
    Capacitance,
    Inductance,
    Conductance,
    Gain,
}

impl Law {
    fn coefficient(self, p: f64, omega: f64) -> Result<Z> {
        let y = match self {
            Self::Resistance if p > 0. => Z::new(p.recip(), 0.),
            Self::Capacitance if p >= 0. => Z::new(0., omega * p),
            Self::Inductance if p > 0. => Z::new(0., -omega * p),
            Self::Conductance if p >= 0. => Z::new(p, 0.),
            Self::Gain => Z::new(p, 0.),
            _ => return Err(error("invalid delta adjoint element value")),
        };
        if !p.is_finite() || !y.is_finite() {
            return Err(error("nonfinite delta adjoint element stamp"));
        }
        Ok(y)
    }

    // -λᴴ u (dy/dp) vᵀ x. Split the two divisions by the *edited* R
    // as in sens.rs, so the intermediate derivative 1/R² need not fit.
    fn contract(self, left: Z, right: Z, p: f64, omega: f64) -> Z {
        let divide = |v: Z| Z::new(v.re / p, v.im / p);
        match self {
            Self::Resistance => divide(left) * divide(right),
            Self::Capacitance => left * (Z::new(0., -omega) * right),
            Self::Inductance => left * (Z::new(0., omega) * right),
            Self::Conductance | Self::Gain => left * right * -1.,
        }
    }
}

struct Parameter {
    u: Port,
    v: Port,
    law: Law,
    baseline: Z,
}

struct Network {
    n: usize,
    omega: f64,
    complex: bool,
    fixed: Vec<(usize, usize, Z)>,
    parameters: Vec<Parameter>,
}

impl Network {
    fn add(&mut self, element: Element, nodes: usize) -> Result<f64> {
        use Element::*;
        let (p, n, law, value) = match element {
            Resistor(p, n, r) => (p, n, Law::Resistance, r),
            Capacitor(p, n, c) => (p, n, Law::Capacitance, c),
            Inductor(p, n, l) => (p, n, Law::Inductance, l),
            Conductance(p, n, g) => (p, n, Law::Conductance, g),
            Vccs(p, n, _, _, g) => (p, n, Law::Gain, g),
        };
        let terminals = Port(p, n);
        terminals.validate(nodes)?;
        let (u, v) = match element {
            Vccs(_, _, cp, cn, _) => {
                let control = Port(cp, cn);
                control.validate(nodes)?;
                (terminals, control)
            }
            Inductor(..) => {
                // Keep the KCL/KVL incidence fixed even at DC. Only the
                // branch diagonal -jωL changes when the winding is edited.
                let branch = Port(Node(self.n), GROUND);
                for (i, sign) in terminals.entries() {
                    self.fixed.push((i, self.n, Z::new(sign, 0.)));
                    self.fixed.push((self.n, i, Z::new(sign, 0.)));
                }
                self.n += 1;
                (branch, branch)
            }
            _ => (terminals, terminals),
        };
        self.parameters.push(Parameter {
            u,
            v,
            law,
            baseline: law.coefficient(value, self.omega)?,
        });
        Ok(value)
    }

    // Traverse the physical stamps in declaration order. Re-evaluating
    // their live coefficients avoids losing a tiny surviving shunt to
    // cancellation in A₀ + ΔA, including on the cold path.
    fn entries(&self, coefficients: &[Z], mut add: impl FnMut(usize, usize, Z)) {
        for &(i, j, a) in &self.fixed {
            add(i, j, a);
        }
        for (parameter, &y) in self.parameters.iter().zip(coefficients) {
            for (i, u) in parameter.u.entries() {
                for (j, v) in parameter.v.entries() {
                    add(i, j, y * (u * v));
                }
            }
        }
    }

    fn dim(&self) -> usize {
        if self.complex {
            2 * self.n
        } else {
            self.n
        }
    }

    fn factor(&self, coefficients: &[Z], workers: usize) -> Result<HelixLu> {
        let n = self.n;
        let mut a = Matrix::new(self.dim());
        self.entries(coefficients, |i, j, y| {
            a.add(i, j, y.re);
            if self.complex {
                a.add(i, j + n, -y.im);
                a.add(i + n, j, y.im);
                a.add(i + n, j + n, y.re);
            }
        });
        let csc = Csc::from(&a);
        if !all_finite(&csc.values) {
            return Err(error("nonfinite assembled delta adjoint matrix"));
        }
        let pattern = CscPattern {
            n: a.dim(),
            col_ptr: csc.offsets,
            row_idx: csc.row_indices,
        };
        HelixLu::factor_with_policy(&pattern, &csc.values, workers, OrderingPolicy::AmdDefault)
    }

    fn solve(&self, lu: &HelixLu, b: &[Z], adjoint: bool) -> Vec<Z> {
        let mut rhs = vec![0.; self.dim()];
        for (i, z) in b.iter().enumerate() {
            rhs[i] = z.re;
            if self.complex {
                rhs[i + self.n] = z.im;
            }
        }
        let mut work = vec![0.; rhs.len()];
        if adjoint {
            lu.solve_transpose(&mut rhs, &mut work);
        } else {
            lu.solve(&mut rhs, &mut work);
        }
        (0..self.n)
            .map(|i| Z::new(rhs[i], if self.complex { rhs[i + self.n] } else { 0. }))
            .collect()
    }
}

type Trial<T> = std::result::Result<T, WoodburyFallback>;

/// Dense k-by-k capacitance matrix. P C = L U, with unit diagonal L.
struct Capacitance {
    lu: Vec<Vec<Z>>,
    perm: Vec<usize>,
}

impl Capacitance {
    fn factor(mut lu: Vec<Vec<Z>>) -> Trial<Self> {
        let k = lu.len();
        let mut perm: Vec<_> = (0..k).collect();
        // Keep the identity in the scale. In particular, a scalar 1 + Δ
        // close to zero would have an ordinary condition number of one.
        let mut scale = 1_f64;
        for j in 0..k {
            let norm = lu.iter().map(|row| row[j].abs()).sum::<f64>();
            if !norm.is_finite() {
                return Err(NonFinite);
            }
            scale = scale.max(norm);
        }
        let limit = WoodburyConfig::default().cond_tol;
        for j in 0..k {
            let p = (j..k).max_by_key(|&i| lu[i][j].abs().to_bits()).unwrap();
            lu.swap(j, p);
            perm.swap(j, p);
            let (top, below) = lu.split_at_mut(j + 1);
            let pivot = &top[j];
            if !pivot[j].is_finite() || pivot[j].abs() <= limit * scale {
                return Err(IllConditioned);
            }
            for row in below {
                let multiplier = row[j] / pivot[j];
                row[j] = multiplier;
                for (a, &b) in row[j + 1..].iter_mut().zip(&pivot[j + 1..]) {
                    *a -= multiplier * b;
                }
            }
        }
        let small = Self { lu, perm };
        // At most 32 short triangular solves give the full inverse 1-norm.
        // Pivot size alone misses e.g. a strongly nonnormal gain chain.
        let mut unit = vec![Z::default(); k];
        for i in 0..k {
            unit[i].re = 1.;
            let norm = small.solve(&unit).iter().map(|z| z.abs()).sum::<f64>();
            if !norm.is_finite() || scale * norm >= limit.recip() {
                return Err(IllConditioned);
            }
            unit[i].re = 0.;
        }
        Ok(small)
    }

    fn solve(&self, b: &[Z]) -> Vec<Z> {
        let mut x = Vec::with_capacity(b.len());
        for (row, &p) in self.lu.iter().zip(&self.perm) {
            let mut y = b[p];
            for (&a, &v) in row.iter().zip(&x) {
                y -= a * v;
            }
            x.push(y);
        }
        for (i, row) in self.lu.iter().enumerate().rev() {
            let mut y = x[i];
            for (&a, &v) in row[i + 1..].iter().zip(&x[i + 1..]) {
                y -= a * v;
            }
            x[i] = y / row[i];
        }
        x
    }

    fn solve_adjoint(&self, b: &[Z]) -> Vec<Z> {
        // Cᴴ = Uᴴ Lᴴ P. Scatter through the inverse permutation last.
        let mut x = b.to_vec();
        for (i, row) in self.lu.iter().enumerate() {
            let y = x[i] / row[i].conj();
            x[i] = y;
            for (v, &a) in x[i + 1..].iter_mut().zip(&row[i + 1..]) {
                *v -= a.conj() * y;
            }
        }
        let mut result = vec![Z::default(); b.len()];
        for (i, row) in self.lu.iter().enumerate().rev() {
            let y = x[i];
            result[self.perm[i]] = y;
            for (v, &a) in x[..i].iter_mut().zip(row) {
                *v -= a.conj() * y;
            }
        }
        result
    }
}

struct Pair {
    forward: Vec<Z>,
    adjoint: Vec<Z>,
}

impl Pair {
    fn solve(&self, net: &Network, lu: &HelixLu) -> Self {
        Self {
            forward: net.solve(lu, &self.forward, false),
            adjoint: net.solve(lu, &self.adjoint, true),
        }
    }

    fn finite(&self) -> bool {
        self.forward
            .iter()
            .chain(&self.adjoint)
            .all(|z| z.is_finite())
    }
}

fn norm(values: &[Z]) -> f64 {
    values.iter().fold(0_f64, |s, z| s.hypot(z.abs()))
}

struct Update<'a> {
    parameter: &'a Parameter,
    delta: Z,
    columns: &'a Pair,
}

// Z = A₀⁻¹ U, Y = A₀⁻ᴴ V. Use C = I + Vᵀ Z D to avoid reciprocals
// of small physical changes. Both corrections use the same small LU:
// x = x₀ - Z D C⁻¹ Vᵀ x₀, λ = λ₀ - Y C⁻ᴴ Dᴴ Uᵀ λ₀.
fn woodbury(base: &Pair, updates: &[Update<'_>]) -> Trial<Pair> {
    let k = updates.len();
    let mut matrix = Vec::with_capacity(k);
    let mut forward = Vec::with_capacity(k);
    let mut adjoint = Vec::with_capacity(k);
    for (i, row) in updates.iter().enumerate() {
        let p = row.parameter;
        let mut entries = Vec::with_capacity(k);
        for (j, col) in updates.iter().enumerate() {
            let mut a = ComplexSum::from(Z::new(f64::from(i == j), 0.));
            for (index, sign) in p.v.entries() {
                a.add_product(col.columns.forward[index], col.delta * sign);
            }
            entries.push(a.value());
        }
        matrix.push(entries);
        forward.push(p.v.project(&base.forward));
        adjoint.push(row.delta.conj() * p.u.project(&base.adjoint));
    }
    let small = Capacitance::factor(matrix)?;
    let alpha = small.solve(&forward);
    let beta = small.solve_adjoint(&adjoint);
    let mut x = base.forward.clone();
    let mut lambda = base.adjoint.clone();
    for ((update, a), b) in updates.iter().zip(alpha).zip(beta) {
        let weight = update.delta * a;
        for (v, &z) in x.iter_mut().zip(&update.columns.forward) {
            *v -= z * weight;
        }
        for (v, &y) in lambda.iter_mut().zip(&update.columns.adjoint) {
            *v -= y * b;
        }
    }
    Ok(Pair {
        forward: x,
        adjoint: lambda,
    })
}

/// One frozen sparse LU and the baseline inverse actions for active edits.
/// The two column sets use O(n k) storage and are evicted on reversion.
pub struct DeltaAdjointCache {
    net: Network,
    config: DeltaAdjointConfig,
    lu: HelixLu,
    rhs: Pair,
    base: Pair,
    columns: BTreeMap<usize, Pair>,
    values: Vec<f64>,
    cold_factorizations: u64,
}

impl DeltaAdjointCache {
    /// Set up a standalone network. The length of b gives the number of
    /// voltage nodes. Ground is implicit and inductor rows are automatic.
    pub fn new(elements: &[Element], b: &[Z], c: &[Z], config: DeltaAdjointConfig) -> Result<Self> {
        Self::build(None, elements, b, c, config)
    }

    /// Add the editable elements to a fixed MNA pencil, for example the
    /// [crate::Circuit::ac_jacobians] of the unedited subcircuit at its frozen
    /// bias. G and C must exclude the editable elements. Their original MNA
    /// unknowns, including any branch rows, are indexed like b and c.
    pub fn with_linearization(
        g: &Matrix,
        capacitance: &Matrix,
        elements: &[Element],
        b: &[Z],
        c: &[Z],
        config: DeltaAdjointConfig,
    ) -> Result<Self> {
        Self::build(Some((g, capacitance)), elements, b, c, config)
    }

    fn build(
        fixed: Option<(&Matrix, &Matrix)>,
        elements: &[Element],
        b: &[Z],
        c: &[Z],
        config: DeltaAdjointConfig,
    ) -> Result<Self> {
        let n = b.len();
        let omega = TAU * config.frequency_hz;
        let rhs_norms = [norm(b), norm(c)];
        if n == 0
            || c.len() != n
            || config.workers == 0
            || !omega.is_finite()
            || omega < 0.
            || !(0. < config.tol && config.tol < 1.)
            || rhs_norms.iter().any(|&v| !v.is_finite() || v == 0.)
        {
            return Err(error("invalid delta adjoint controls, drive or readout"));
        }
        let mut net = Network {
            n,
            omega,
            complex: omega != 0. || b.iter().chain(c).any(|z| z.im != 0.),
            fixed: Vec::new(),
            parameters: Vec::with_capacity(elements.len()),
        };
        if let Some((g, cap)) = fixed {
            for (a, scale) in [(g, Z::new(1., 0.)), (cap, Z::new(0., omega))] {
                if a.dim() != n {
                    return Err(error("delta adjoint linearization dimension mismatch"));
                }
                for i in 0..n {
                    for &(j, value) in a.row(i) {
                        let stamp = scale * value;
                        if j >= n || !stamp.is_finite() {
                            return Err(error("invalid delta adjoint linearization entry"));
                        }
                        net.fixed.push((i, j, stamp));
                    }
                }
            }
        }
        let values = elements
            .iter()
            .map(|&e| net.add(e, n))
            .collect::<Result<_>>()?;
        let coefficients: Vec<_> = net.parameters.iter().map(|p| p.baseline).collect();
        let lu = net.factor(&coefficients, config.workers)?;
        let mut rhs = Pair {
            forward: b.to_vec(),
            adjoint: c.to_vec(),
        };
        rhs.forward.resize(net.n, Z::default());
        rhs.adjoint.resize(net.n, Z::default());
        let base = rhs.solve(&net, &lu);
        if !base.finite() {
            return Err(error("nonfinite delta adjoint baseline solve"));
        }
        Ok(Self {
            net,
            config,
            lu,
            rhs,
            base,
            columns: BTreeMap::new(),
            values,
            cold_factorizations: 0,
        })
    }

    /// Successful full sparse factorizations, including the initial one.
    pub fn factorizations(&self) -> u64 {
        self.lu.stats().factor_calls + self.cold_factorizations
    }

    /// Physical values in declaration order after the last accepted edit.
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    fn reuse(&mut self, coefficients: &[Z], rank: usize) -> Trial<Pair> {
        if rank > MAX_RANK {
            return Err(RankExceeded);
        }
        let params = &self.net.parameters;
        self.columns
            .retain(|&i, _| coefficients[i] != params[i].baseline);
        for (i, p) in params.iter().enumerate() {
            if coefficients[i] == p.baseline {
                continue;
            }
            if let std::collections::btree_map::Entry::Vacant(slot) = self.columns.entry(i) {
                let incidence = |port: Port| {
                    let mut b = vec![Z::default(); self.net.n];
                    for (j, sign) in port.entries() {
                        b[j].re = sign;
                    }
                    b
                };
                let rhs = Pair {
                    forward: incidence(p.u),
                    adjoint: incidence(p.v),
                };
                let columns = rhs.solve(&self.net, &self.lu);
                if !columns.finite() {
                    return Err(NonFinite);
                }
                slot.insert(columns);
            }
        }
        let updates: Vec<_> = self
            .columns
            .iter()
            .map(|(&i, columns)| Update {
                parameter: &params[i],
                delta: coefficients[i] - params[i].baseline,
                columns,
            })
            .collect();
        woodbury(&self.base, &updates)
    }

    // Measure each KCL and KVL equation in its own units. A short has a
    // zero RHS but can subtract two large voltages. Conversely a small
    // drive in an unrelated row must not disappear under a global scale.
    fn certify(&self, x: Pair, coefficients: &[Z]) -> Trial<(Pair, [f64; 2])> {
        if !x.finite() {
            return Err(NonFinite);
        }
        let sums = |rhs: &[Z]| {
            rhs.iter()
                .copied()
                .map(|b| (ComplexSum::from(b), b.abs()))
                .collect::<Vec<_>>()
        };
        let mut r = sums(&self.rhs.forward);
        let mut s = sums(&self.rhs.adjoint);
        // Combine parallel stamps before taking |A| so cancelling gains
        // cannot inflate the denominator. Retain low words in the residual.
        let mut matrix = BTreeMap::<_, ComplexSum>::new();
        self.net.entries(coefficients, |i, j, y| {
            matrix.entry((i, j)).or_default().add(y);
        });
        for ((i, j), y) in matrix {
            let a = y.value().abs();
            r[i].0.add_scaled(y, x.forward[j] * -1.);
            r[i].1 += a * x.forward[j].abs();
            s[j].0.add_scaled(y.conj(), x.adjoint[i] * -1.);
            s[j].1 += a * x.adjoint[i].abs();
        }
        let mut relative = [0_f64; 2];
        for (peak, rows) in relative.iter_mut().zip([r, s]) {
            for (residual, scale) in rows {
                let magnitude = residual.value().abs();
                if !magnitude.is_finite() || !scale.is_finite() {
                    return Err(NonFinite);
                }
                // An identically zero equation contributes zero, with no
                // absolute floor that could hide a failed tiny solve.
                if magnitude != 0. {
                    *peak = peak.max(magnitude / scale);
                }
            }
            if *peak > self.config.tol {
                return Err(ResidualExceeded);
            }
        }
        Ok((x, relative))
    }

    /// Apply unique (element index, absolute value) edits. An empty slice
    /// measures the current design. A failed trial never commits any edit.
    /// A zero transfer is an error because dB and phase are undefined there.
    pub fn apply(&mut self, edits: &[(usize, f64)]) -> Result<DeltaAdjointResult> {
        let mut values = self.values.clone();
        let mut seen = vec![false; values.len()];
        for &(index, value) in edits {
            if index >= values.len() || seen[index] {
                return Err(error("unknown or repeated delta adjoint element"));
            }
            seen[index] = true;
            values[index] = value;
        }
        let params = &self.net.parameters;
        let omega = self.net.omega;
        let coefficients = params
            .iter()
            .zip(&values)
            .map(|(p, &v)| p.law.coefficient(v, omega))
            .collect::<Result<Vec<_>>>()?;
        let rank = params
            .iter()
            .zip(&coefficients)
            .filter(|(p, y)| p.baseline != **y)
            .count();
        let before = self.factorizations();
        let trial = self
            .reuse(&coefficients, rank)
            .and_then(|x| self.certify(x, &coefficients));
        let (mode, (x, [forward_residual, adjoint_residual])) = match trial {
            Ok(pair) => (DeltaAdjointMode::WoodburyReuse, pair),
            Err(reason) => {
                let cold = self.net.factor(&coefficients, self.config.workers)?;
                self.cold_factorizations += cold.stats().factor_calls;
                let pair = self
                    .certify(self.rhs.solve(&self.net, &cold), &coefficients)
                    .map_err(|why| {
                        error(format!(
                            "delta adjoint cold solve failed certification: {why:?}"
                        ))
                    })?;
                (DeltaAdjointMode::ColdFallback { reason }, pair)
            }
        };
        let mut h = ComplexSum::default();
        for (&c, &v) in self.rhs.adjoint.iter().zip(&x.forward) {
            h.add_product(c.conj(), v);
        }
        let output = h.value();
        if !output.is_finite() || output == Z::default() {
            return Err(error(
                "undefined delta adjoint dB or phase at zero or nonfinite output",
            ));
        }

        // Every parameter now costs two port differences and a scalar
        // contraction. Workers write independent slots in declaration order.
        let params = &self.net.parameters;
        let mut gradients = vec![Gradient::default(); params.len()];
        parallel(&mut gradients, self.config.workers, 32, |i, gradient| {
            let p = &params[i];
            let left = p.u.project(&x.adjoint).conj();
            let right = p.v.project(&x.forward);
            let d_output = p.law.contract(left, right, values[i], omega);
            let ratio = d_output / output;
            let d_db = (20. / LN_10) * ratio.re;
            if !d_output.is_finite() || !d_db.is_finite() || !ratio.im.is_finite() {
                return Err(error(format!(
                    "nonfinite delta adjoint gradient for element {i}"
                )));
            }
            *gradient = Gradient {
                d_output,
                d_db,
                d_phase_rad: ratio.im,
            };
            Ok(())
        })?;
        self.values = values;
        Ok(DeltaAdjointResult {
            mode,
            rank,
            new_factorizations: self.factorizations() - before,
            forward_residual,
            adjoint_residual,
            output,
            forward: x.forward,
            adjoint: x.adjoint,
            gradients,
        })
    }
}

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps its portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

impl DeltaAdjointResult {
    // Preserve signed zeros, order, and all solver decisions across workers.
    fn encoded(&self) -> Vec<u8> {
        let mut bytes = b"delta-adjoint/1".to_vec();
        bytes.push(match self.mode {
            DeltaAdjointMode::WoodburyReuse => 0,
            DeltaAdjointMode::ColdFallback { reason } => match reason {
                RankExceeded => 1,
                IllConditioned => 2,
                ResidualExceeded => 3,
                NonFinite => 4,
            },
        });
        for count in [
            self.rank as u64,
            self.new_factorizations,
            self.forward.len() as u64,
            self.adjoint.len() as u64,
            self.gradients.len() as u64,
        ] {
            bytes.extend(count.to_le_bytes());
        }
        let mut word = |v: f64| bytes.extend(v.to_le_bytes());
        word(self.forward_residual);
        word(self.adjoint_residual);
        for z in std::iter::once(&self.output)
            .chain(&self.forward)
            .chain(&self.adjoint)
        {
            word(z.re);
            word(z.im);
        }
        for g in &self.gradients {
            word(g.d_output.re);
            word(g.d_output.im);
            word(g.d_db);
            word(g.d_phase_rad);
        }
        bytes
    }

    /// SHA-256 of the mode, rank, new factor count, residuals, solution
    /// vectors, transfer and gradients encoded in little-endian order.
    pub fn sha256(&self) -> String {
        portable_sha::hex(&portable_sha::sha256_bytes(&self.encoded()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Backend, Circuit, CircuitBuilder, Source};
    use DeltaAdjointMode::*;
    use Element::*;

    const N: usize = 64;
    const OUT: usize = 27;
    const HZ: f64 = 0.17;
    const ONE: Z = Z::new(1., 0.);
    const ZERO: Z = Z::new(0., 0.);

    // Eight by eight periodic RC mesh, with an inductor, a shunt and a
    // directed coupling per row. The latter breaks transpose symmetry.
    fn mesh() -> Vec<Element> {
        let mut elements = Vec::new();
        for i in 0..N {
            let right = i / 8 * 8 + (i + 1) % 8;
            elements.push(Resistor(Node(i), Node(right), 1. + 0.03 * (i % 7) as f64));
            elements.push(Resistor(
                Node(i),
                Node((i + 8) % N),
                1.2 + 0.01 * (i % 9) as f64,
            ));
            elements.push(Capacitor(Node(i), GROUND, 0.06 + 0.004 * (i % 5) as f64));
        }
        for i in (0..N).step_by(8) {
            elements.push(Inductor(Node(i + 1), Node(i + 4), 0.75));
            elements.push(Conductance(Node(i + 2), GROUND, 0.25));
            elements.push(Vccs(
                Node(i + 2),
                Node(i + 4),
                Node(i + 1),
                Node(i + 6),
                0.08,
            ));
        }
        elements
    }

    fn experiment(hz: f64) -> ([Z; N], [Z; N]) {
        let mut b = [ZERO; N];
        let mut c = [ZERO; N];
        b[0] = if hz == 0. { ONE } else { Z::new(1., -0.25) };
        c[OUT] = ONE;
        (b, c)
    }

    // Independently rebuild the ordinary solver's circuit for every cold
    // adjoint and every point of the two centered differences.
    fn circuit(elements: &[Element], values: &[f64], b: &[Z]) -> Result<Circuit> {
        let mut builder = CircuitBuilder::new();
        for (i, &drive) in b.iter().enumerate() {
            assert_eq!(builder.node(&format!("v{i}")), Node(i));
            if drive != ZERO {
                builder.named_current(
                    &format!("i{i}"),
                    GROUND,
                    Node(i),
                    Source::Dc(drive.re),
                    drive,
                )?;
            }
        }
        assert_eq!(elements.len(), values.len());
        for (i, (&e, &p)) in elements.iter().zip(values).enumerate() {
            let name = format!("p{i}");
            let kind = match e {
                Resistor(a, b, _) => {
                    builder.resistor(a, b, p);
                    'r'
                }
                Capacitor(a, b, _) => {
                    builder.capacitor(a, b, p);
                    'c'
                }
                Inductor(a, b, _) => {
                    builder.inductor(a, b, p);
                    'l'
                }
                Conductance(a, b, _) | Vccs(a, b, ..) => {
                    let (u, v) = if let Vccs(_, _, u, v, _) = e {
                        (u, v)
                    } else {
                        (a, b)
                    };
                    builder.vccs(a, b, u, v, p);
                    builder.record_sens_gain(&name, (a, b), (u, v), p, false)?;
                    continue;
                }
            };
            builder.record_sens_primitive(&name, kind, None);
        }
        builder.build()
    }

    fn components(g: Gradient) -> [f64; 4] {
        [g.d_output.re, g.d_output.im, g.d_db, g.d_phase_rad]
    }

    fn compare(actual: Gradient, expected: [f64; 4], tol: f64, i: usize) -> f64 {
        let mut peak = 0_f64;
        for (got, want) in components(actual).into_iter().zip(expected) {
            let err = (got - want).abs();
            assert!(
                err <= tol,
                "p{i} error {err:e}, got {got:e}, expected {want:e}"
            );
            peak = peak.max(err);
        }
        peak
    }

    fn cold_error(
        cache: &DeltaAdjointCache,
        result: &DeltaAdjointResult,
        elements: &[Element],
        b: &[Z],
        out: usize,
        tol: f64,
    ) -> Result<f64> {
        let live = circuit(elements, cache.values(), b)?;
        let hz = cache.config.frequency_hz;
        let probe = (Node(out), GROUND);
        let reference = if hz == 0. {
            live.dc_sensitivity(probe, &Backend::Sparse)?
        } else {
            live.ac_sensitivity(&[hz], probe, &Backend::Sparse)?
        };
        let point = &reference.points[0];
        let h = point.output;
        assert!((h - result.output).abs() <= tol);
        assert_eq!(result.gradients.len(), elements.len());
        assert_eq!(point.derivatives.len(), elements.len());
        let mut peak = 0_f64;
        for (i, (&g, &d)) in result.gradients.iter().zip(&point.derivatives).enumerate() {
            assert_eq!(reference.parameters[i].1, cache.values()[i]);
            let power = h.re * h.re + h.im * h.im;
            let db = (20. / LN_10) * ((h.re * d.re + h.im * d.im) / power);
            let phase = (h.re * d.im - h.im * d.re) / power;
            peak = peak.max(compare(g, [d.re, d.im, db, phase], tol, i));
        }
        Ok(peak)
    }

    fn observables(elements: &[Element], values: &[f64], b: &[Z], hz: f64) -> Result<[f64; 4]> {
        let live = circuit(elements, values, b)?;
        let h = if hz == 0. {
            Z::new(live.dc(0., &Backend::Sparse)?[OUT], 0.)
        } else {
            live.map_ac_frequencies(&[hz], None, 1, &Backend::Sparse, |p| p.x[OUT])?[0]
        };
        Ok([h.re, h.im, 20. * h.abs().log10(), h.im.atan2(h.re)])
    }

    fn check_d1(a: &DeltaAdjointResult, b: &DeltaAdjointResult) {
        assert_eq!(a.mode, b.mode);
        assert_eq!(a.new_factorizations, b.new_factorizations);
        assert_eq!(a.encoded(), b.encoded());
        assert_eq!(a.sha256(), b.sha256());
    }

    fn mesh_cache(
        elements: &[Element],
        frequency_hz: f64,
        workers: usize,
    ) -> Result<DeltaAdjointCache> {
        let (b, c) = experiment(frequency_hz);
        DeltaAdjointCache::new(
            elements,
            &b,
            &c,
            DeltaAdjointConfig {
                frequency_hz,
                workers,
                ..Default::default()
            },
        )
    }

    fn certify_sequence(hz: f64) -> Result<()> {
        let elements = mesh();
        let (b, _) = experiment(hz);
        let mut cache = mesh_cache(&elements, hz, 1)?;
        let mut parallel = mesh_cache(&elements, hz, 4)?;
        let mut values = cache.values().to_vec();
        let mut rank = 0;
        assert_eq!(cache.factorizations(), 1);
        let mut worst = [0_f64; 4];
        for step in 0..10 {
            let row = step % 8;
            let local = row * 8 + if step < 8 { 2 } else { 4 };
            let indices = [3 * local, 3 * local + 2, 3 * N + 3 * row + step % 3];
            let edits = indices.map(|i| {
                values[i] *= 1.05 + step as f64 * 0.01;
                if hz != 0. || !matches!(elements[i], Capacitor(..) | Inductor(..)) {
                    rank += 1;
                }
                (i, values[i])
            });
            let result = cache.apply(&edits)?;
            check_d1(&result, &parallel.apply(&edits)?);
            assert_eq!(cache.values(), values);
            assert_eq!(parallel.values(), values);
            assert_eq!(result.mode, WoodburyReuse);
            assert_eq!(result.rank, rank);
            assert_eq!(result.new_factorizations, 0);
            assert_eq!(cache.factorizations(), 1);
            assert_eq!(parallel.factorizations(), 1);
            assert_eq!(cache.lu.stats().refactor_calls, 0);
            assert!(result.forward_residual <= 1e-13 && result.adjoint_residual <= 1e-13);
            worst[0] = worst[0]
                .max(result.forward_residual)
                .max(result.adjoint_residual);
            worst[1] = worst[1].max(cold_error(&cache, &result, &elements, &b, OUT, 1e-11)?);
            for (i, &g) in result.gradients.iter().enumerate() {
                let p = values[i];
                for (j, scale) in [2e-5, 1e-5].into_iter().enumerate() {
                    let h = scale * p.max(0.25);
                    values[i] = p + h;
                    let plus = observables(&elements, &values, &b, hz)?;
                    values[i] = p - h;
                    let minus = observables(&elements, &values, &b, hz)?;
                    values[i] = p;
                    let fd = std::array::from_fn(|q| (plus[q] - minus[q]) / (2. * h));
                    worst[j + 2] = worst[j + 2].max(compare(g, fd, 1e-6, i));
                }
            }
        }
        println!("{hz} Hz, 10 ECOs × {} parameters, 0 new factors, peak residual {:.3e}, cold {:.3e}, FD {:.3e}/{:.3e}",
            elements.len(), worst[0], worst[1], worst[2], worst[3]);
        Ok(())
    }

    #[test]
    fn ten_sequential_rlc_edits_match_cold_adjoint_and_two_central_steps() -> Result<()> {
        certify_sequence(0.)?;
        certify_sequence(HZ)
    }

    #[test]
    fn rank_boundary_cold_fallback_reversion_and_worker_bits() -> Result<()> {
        let elements = mesh();
        let (b, _) = experiment(HZ);
        let mut serial = mesh_cache(&elements, HZ, 1)?;
        let mut parallel = mesh_cache(&elements, HZ, 4)?;
        // 32 disjoint floating resistors touch 128 real AC rows.
        let edits: Vec<_> = (0..32).map(|i| (6 * i, 1.5)).collect();
        let original = serial.values()[1];
        let full = serial.apply(&edits)?;
        check_d1(&full, &parallel.apply(&edits)?);
        assert_eq!(
            (full.mode, full.rank, full.new_factorizations),
            (WoodburyReuse, 32, 0)
        );
        cold_error(&serial, &full, &elements, &b, OUT, 1e-11)?;
        let one_more = [(1, 1.73)];
        let cold = serial.apply(&one_more)?;
        check_d1(&cold, &parallel.apply(&one_more)?);
        assert_eq!(
            cold.mode,
            ColdFallback {
                reason: RankExceeded
            }
        );
        assert_eq!((cold.rank, cold.new_factorizations), (33, 1));
        cold_error(&serial, &cold, &elements, &b, OUT, 1e-12)?;
        let revert = [(1, original)];
        let again = serial.apply(&revert)?;
        check_d1(&again, &parallel.apply(&revert)?);
        check_d1(&again, &full);
        assert_eq!(serial.factorizations(), 2);
        assert_eq!(parallel.factorizations(), 2);
        println!(
            "1T = 4T at rank 32 and 33, SHA-256 {} and {}",
            full.sha256(),
            cold.sha256()
        );
        Ok(())
    }

    #[test]
    fn dc_both_directions_match_row_woodbury() -> Result<()> {
        use crate::sparse_lu::woodbury::Woodbury;

        let elements = mesh();
        let (b, _) = experiment(0.);
        let mut cache = mesh_cache(&elements, 0., 4)?;
        let matrix = |values: &[f64]| -> Result<Matrix> {
            let live = circuit(&elements, values, &b)?;
            Ok(live.jacobians(0., &live.initial())?.0)
        };
        let base = matrix(cache.values())?;
        let reactive = cache.apply(&[(2, 0.125), (3 * N, 1.1)])?;
        assert_eq!(reactive.rank, 0);
        let result = cache.apply(&[(0, 1.3), (3 * N + 1, 0.42), (3 * N + 2, -0.07)])?;
        assert_eq!((result.rank, result.mode), (3, WoodburyReuse));
        assert_eq!(cache.factorizations(), 1);
        assert_eq!(result.gradients[2].d_output, ZERO);
        assert_eq!(result.gradients[3 * N].d_output, ZERO);
        cold_error(&cache, &result, &elements, &b, OUT, 1e-11)?;

        // The original row kernel can represent this particular DC update.
        // Run it on both matrices with the same cached Helix pivots.
        let mut delta = matrix(cache.values())?;
        delta.add_scaled(&base, -1.);
        let mut triplets = Vec::new();
        for i in 0..delta.dim() {
            for &(j, a) in delta.row(i) {
                if a != 0. {
                    triplets.push((i, j, a));
                }
            }
        }
        let transpose = base.transpose()?;
        let mut work = vec![0.; base.dim()];
        for (adjoint, a, rhs, actual) in [
            (false, &base, &cache.rhs.forward, &result.forward),
            (true, &transpose, &cache.rhs.adjoint, &result.adjoint),
        ] {
            if adjoint {
                for (i, j, _) in &mut triplets {
                    std::mem::swap(i, j);
                }
            }
            let mut rows = Woodbury::factor(a, &triplets, Default::default(), |b, x| {
                x.copy_from_slice(b);
                if adjoint {
                    cache.lu.solve_transpose(x, &mut work);
                } else {
                    cache.lu.solve(x, &mut work);
                }
                Ok(())
            })
            .unwrap();
            let rhs: Vec<_> = rhs.iter().map(|z| z.re).collect();
            let expected = rows.solve(&rhs).unwrap();
            for (&z, &v) in actual.iter().zip(expected) {
                assert!((z - Z::new(v, 0.)).abs() <= 1e-13);
            }
        }
        Ok(())
    }

    #[test]
    fn nearly_singular_capacitance_forces_fresh_physical_stamps() -> Result<()> {
        // The scalar capacitance 1 + Δg / g₀ nearly cancels. Cold
        // assembly must recover the physical conductance without Δg.
        let elements = [Resistor(Node(0), GROUND, 1.)];
        let run = |workers| -> Result<_> {
            let config = DeltaAdjointConfig {
                workers,
                ..Default::default()
            };
            let mut cache = DeltaAdjointCache::new(&elements, &[ONE], &[ONE], config)?;
            let r = 3e13;
            let result = cache.apply(&[(0, r)])?;
            assert_eq!(
                result.mode,
                ColdFallback {
                    reason: IllConditioned
                }
            );
            assert_eq!((result.new_factorizations, cache.factorizations()), (1, 2));
            assert_eq!(result.forward[0], Z::new(r.recip().recip(), 0.));
            cold_error(&cache, &result, &elements, &[ONE], 0, 1e-12)?;
            Ok(result)
        };
        check_d1(&run(1)?, &run(4)?);

        // C = [[2, 2²²], [0, 1]] has ordinary pivots but κ₁ > 10¹².
        // This exercises the inverse norm check independently of cancellation.
        let elements = [
            Conductance(Node(0), GROUND, 1.),
            Conductance(Node(1), GROUND, 1.),
            Vccs(Node(0), GROUND, Node(1), GROUND, 0.),
        ];
        let b = [ZERO, ONE];
        let mut cache = DeltaAdjointCache::new(&elements, &b, &[ONE, ZERO], Default::default())?;
        let result = cache.apply(&[(0, 2.), (2, 2_f64.powi(22))])?;
        assert_eq!(
            result.mode,
            ColdFallback {
                reason: IllConditioned
            }
        );
        assert_eq!((result.rank, result.new_factorizations), (2, 1));
        cold_error(&cache, &result, &elements, &b, 0, 1e-12)?;
        Ok(())
    }

    #[test]
    fn backward_error_rejects_a_bad_small_row_despite_cancelling_stamps() -> Result<()> {
        let elements = [
            Conductance(Node(0), GROUND, 1.),
            Conductance(Node(1), GROUND, 1.),
            Vccs(Node(0), GROUND, Node(0), GROUND, 1e14),
            Vccs(Node(0), GROUND, Node(0), GROUND, -1e14),
        ];
        let tiny = Z::new(1e-80, 0.);
        let b = [tiny, ONE];
        let cache = DeltaAdjointCache::new(&elements, &b, &b, Default::default())?;
        let coefficients = [ONE, ONE, ONE * 1e14, ONE * -1e14];
        for forward in [true, false] {
            let mut x = Pair {
                forward: b.to_vec(),
                adjoint: b.to_vec(),
            };
            if forward {
                x.forward[0] = tiny * 2.;
            } else {
                x.adjoint[0] = tiny * 2.;
            }
            assert!(matches!(
                cache.certify(x, &coefficients),
                Err(ResidualExceeded)
            ));
        }
        Ok(())
    }

    #[test]
    fn either_relative_residual_can_force_a_cold_solve() -> Result<()> {
        let elements = [
            Conductance(Node(0), GROUND, 1.),
            Conductance(Node(1), GROUND, 1.),
        ];
        let tiny = Z::new(1e-80, 0.);
        // Only one RHS sees the catastrophic cancellation in 1 - Δ/(1+Δ).
        // A 1 + ||rhs|| denominator would accept this incorrect zero.
        for (b, c) in [([tiny, tiny], [ZERO, ONE]), ([ZERO, ONE], [tiny, tiny])] {
            let mut cache = DeltaAdjointCache::new(&elements, &b, &c, Default::default())?;
            let result = cache.apply(&[(0, 1e16)])?;
            assert_eq!(
                result.mode,
                ColdFallback {
                    reason: ResidualExceeded
                }
            );
            assert_eq!(result.new_factorizations, 1);
            assert!(result.forward_residual <= 1e-13 && result.adjoint_residual <= 1e-13);
            assert!(result.forward[0].re > 0. || result.adjoint[0].re > 0.);
        }
        Ok(())
    }

    #[test]
    fn pivoted_complex_update_on_frozen_nonsymmetric_pencil() -> Result<()> {
        let mut g = Matrix::new(2);
        let mut cap = Matrix::new(2);
        g.add(0, 0, 1.);
        g.add(1, 1, 1.);
        cap.add(1, 1, 1.);
        let a = Node(0);
        let d = Node(1);
        let elements = [
            Vccs(a, GROUND, a, GROUND, 0.),
            Vccs(a, GROUND, d, GROUND, 0.),
            Vccs(d, GROUND, a, GROUND, 0.),
        ];
        let b = [Z::new(0.5, 1.), Z::new(-2., 0.75)];
        let c = [Z::new(1., -0.25), Z::new(0.25, 0.5)];
        let config = DeltaAdjointConfig {
            frequency_hz: 1. / TAU,
            ..Default::default()
        };
        let mut cache = DeltaAdjointCache::with_linearization(&g, &cap, &elements, &b, &c, config)?;
        let result = cache.apply(&[(0, -1.), (1, 1.), (2, 2.)])?;
        assert_eq!(result.mode, WoodburyReuse);
        let y = Z::new(1., 1.);
        let x = [(b[1] - y * b[0]) * 0.5, b[0]];
        let dual = [c[1] - y.conj() * c[0] * 0.5, c[0] * 0.5];
        for i in 0..2 {
            assert!((x[i] - result.forward[i]).abs() < 1e-14);
            assert!((dual[i] - result.adjoint[i]).abs() < 1e-14);
        }
        assert!((result.output - (c[0].conj() * x[0] + c[1].conj() * x[1])).abs() < 1e-14);
        assert!((result.gradients[1].d_output + dual[0].conj() * x[1]).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn reject_invalid_inputs_and_rollback_failed_trials() -> Result<()> {
        let g = [Conductance(Node(0), GROUND, 1.)];
        let build = |e: &[Element], b: &[Z], config| DeltaAdjointCache::new(e, b, &[ONE], config);
        for tol in [0., f64::NAN, f64::INFINITY, -1.] {
            assert!(build(
                &g,
                &[ONE],
                DeltaAdjointConfig {
                    tol,
                    ..Default::default()
                }
            )
            .is_err());
        }
        assert!(build(
            &g,
            &[ONE],
            DeltaAdjointConfig {
                workers: 0,
                ..Default::default()
            }
        )
        .is_err());
        assert!(build(
            &g,
            &[ONE],
            DeltaAdjointConfig {
                frequency_hz: -1.,
                ..Default::default()
            }
        )
        .is_err());
        for b in [&[][..], &[ONE, ZERO], &[ZERO], &[Z::new(f64::NAN, 1.)]] {
            assert!(build(&g, b, Default::default()).is_err());
        }
        for e in [
            Resistor(Node(0), GROUND, 0.),
            Capacitor(Node(1), GROUND, 1.),
            Inductor(Node(0), Node(0), 1.),
            Vccs(Node(0), GROUND, Node(3), GROUND, 1.),
        ] {
            assert!(build(&[e], &[ONE], Default::default()).is_err());
        }
        let mut cache = build(&g, &[ONE], Default::default())?;
        let accepted = cache.apply(&[(0, 2.)])?;
        for edits in [
            vec![(0, 3.), (0, 4.)],
            vec![(1, 1.)],
            vec![(0, -0.1)],
            vec![(0, f64::NAN)],
            vec![(0, f64::INFINITY)],
            vec![(0, 0.)],
        ] {
            assert!(cache.apply(&edits).is_err());
            assert_eq!(cache.values(), &[2.]);
            check_d1(&accepted, &cache.apply(&[])?);
        }
        let mut strict = build(
            &g,
            &[ONE],
            DeltaAdjointConfig {
                tol: 1e-30,
                ..Default::default()
            },
        )?;
        assert!(strict.apply(&[(0, 3.)]).is_err());
        assert_eq!(strict.factorizations(), 2);
        assert_eq!(strict.values(), &[1.]);
        let isolated = [g[0], Conductance(Node(1), GROUND, 1.)];
        let mut null =
            DeltaAdjointCache::new(&isolated, &[ONE, ZERO], &[ZERO, ONE], Default::default())?;
        assert!(null.apply(&[]).is_err());
        Ok(())
    }
}
