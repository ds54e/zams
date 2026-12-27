//! Snapshot POD and discrete empirical interpolation for nonlinear circuits.
//! [SnapshotBasis] also supports externally collected transient snapshots
//! and multi-terminal device laws with a different current and voltage rank.
//!
//! The nodal equations are C x' + G x + f(x) = b u, with a Shockley diode
//! from each node to ground. Use [`DiodeCircuit::train`] with one or more
//! full transients, or [`DiodeCircuit::reduce`] with paired snapshot columns.
//! The reduced Newton solve uses only the rows of V at the interpolation
//! indices. Once per converged step, lift the voltage, check the Galerkin
//! defect and compare true and interpolated currents at disjoint nodes.
//! All bases and snapshot arrays store one column per inner vector.

use crate::circuit::JUNCTION_STEP;
use crate::device::diode_tangent;
use crate::linear::{self, all_finite, parallel, symmetric_jacobi, Backend, LinearLu, Matrix};
use crate::{error, Method, Result};

type Columns = Vec<Vec<f64>>;

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (yi, xi) in y.iter_mut().zip(x) {
        *yi += a * xi;
    }
}

fn finite(x: &[f64]) -> Result<()> {
    all_finite(x)
        .then_some(())
        .ok_or_else(|| error("non-finite POD-DEIM value"))
}

fn norm_inf(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0., f64::max)
}

// First index wins ties, both for the POD signs and for DEIM pivots.
fn largest(x: &[f64]) -> usize {
    (1..x.len()).fold(0, |p, i| if x[i].abs() > x[p].abs() { i } else { p })
}

fn combine(columns: &[Vec<f64>], weights: &[f64]) -> Vec<f64> {
    let mut result = vec![0.; columns[0].len()];
    for (col, &a) in columns.iter().zip(weights) {
        axpy(&mut result, a, col);
    }
    result
}

fn transpose(columns: &[Vec<f64>]) -> Columns {
    (0..columns[0].len())
        .map(|i| columns.iter().map(|v| v[i]).collect())
        .collect()
}

// Diagonalize the smaller of XᵀX and XXᵀ. A single scale preserves the
// relative snapshot energies even for very small currents. Each dot product
// is owned by one worker and accumulated in input order.
fn pod(snapshots: &[Vec<f64>], n: usize, rank: usize, workers: usize) -> Result<Columns> {
    let basis = pod_up_to(snapshots, n, rank, workers)?;
    if basis.len() != rank {
        return Err(error("rank-deficient POD snapshots"));
    }
    Ok(basis)
}

fn pod_up_to(snapshots: &[Vec<f64>], n: usize, rank: usize, workers: usize) -> Result<Columns> {
    let count = snapshots.len();
    let dim = count.min(n);
    if rank == 0 || rank > dim || workers == 0 {
        return Err(error("invalid POD rank, snapshot count or worker count"));
    }
    let mut scale = 0_f64;
    for x in snapshots {
        if x.len() != n {
            return Err(error("inconsistent POD snapshot dimensions"));
        }
        finite(x)?;
        scale = scale.max(norm_inf(x));
    }
    if scale == 0. {
        return Err(error("zero POD snapshot matrix"));
    }
    let mut data = if count < n {
        snapshots.to_vec()
    } else {
        transpose(snapshots)
    };
    for x in data.iter_mut().flatten() {
        *x /= scale;
    }
    let mut gram = vec![vec![0.; dim]; dim];
    parallel(&mut gram, workers, 1, |i, row| {
        for j in 0..=i {
            row[j] = dot(&data[i], &data[j]);
        }
        Ok(())
    })?;
    for i in 0..dim {
        for j in 0..i {
            gram[j][i] = gram[i][j];
        }
    }
    let vectors = symmetric_jacobi(&mut gram)
        .ok_or_else(|| error("POD Gram eigensolver did not converge"))?;
    let mut order: Vec<_> = (0..dim).collect();
    order.sort_by(|&i, &j| gram[j][j].total_cmp(&gram[i][i]));
    // Squaring singular values loses the small modes below the Gram
    // roundoff floor. Never replace a requested mode with arbitrary padding.
    let cutoff = f64::EPSILON * n.max(count) as f64 * gram[order[0]][order[0]];
    let mut basis = Columns::with_capacity(rank);
    for &i in &order[..rank] {
        let lambda = gram[i][i];
        if !lambda.is_finite() {
            return Err(error("rank-deficient POD snapshots"));
        }
        if lambda <= cutoff || lambda <= 0. {
            break;
        }
        let mut v = if count < n {
            combine(&data, &vectors[i])
        } else {
            vectors[i].clone()
        };
        // Two passes of modified Gram-Schmidt (DGKS reorthogonalization).
        for _ in 0..2 {
            for q in &basis {
                let d = dot(q, &v);
                axpy(&mut v, -d, q);
            }
        }
        let length = dot(&v, &v).sqrt();
        let expected = if count < n { lambda.sqrt() } else { 1. };
        if !length.is_finite() || length < 0.5 * expected {
            return Err(error("POD mode lost during orthogonalization"));
        }
        let signed = length.copysign(v[largest(&v)]);
        for x in &mut v {
            *x /= signed;
        }
        basis.push(v);
    }
    Ok(basis)
}

fn sampled_matrix(u: &[Vec<f64>], indices: &[usize]) -> Matrix {
    let mut a = Matrix::new(indices.len());
    for (i, &p) in indices.iter().enumerate() {
        for (j, col) in u.iter().enumerate() {
            a.add(i, j, col[p]);
        }
    }
    a
}

// Chaturantabut–Sorensen DEIM. Interpolate the next mode at all prior
// pivots, then maximize the magnitude of the interpolation residual.
fn deim_indices(u: &[Vec<f64>]) -> Result<Vec<usize>> {
    let mut indices = Vec::with_capacity(u.len());
    for (k, col) in u.iter().enumerate() {
        let mut residual = col.clone();
        if k != 0 {
            let a = sampled_matrix(&u[..k], &indices);
            let rhs: Vec<_> = indices.iter().map(|&i| col[i]).collect();
            let (c, _) = linear::solve(&a, &rhs, &Backend::Auto)?;
            for (&weight, q) in c.iter().zip(u) {
                axpy(&mut residual, -weight, q);
            }
        }
        finite(&residual)?;
        let p = largest(&residual);
        if residual[p].abs() <= linear::rank_threshold(k + 1) || indices.contains(&p) {
            return Err(error("singular DEIM interpolation pivot"));
        }
        indices.push(p);
    }
    Ok(indices)
}

// Hold out the nodes with the largest peak interpolation errors on the
// training snapshots. Stable sorting breaks ties in node order, even when
// the snapshots have exactly m independent modes.
fn deim_check_points(currents: &[Vec<f64>], p: &[usize], extension: &[Vec<f64>]) -> Vec<usize> {
    const LIMIT: usize = 4;
    let n = currents[0].len();
    let mut nodes: Vec<_> = (0..n).filter(|i| !p.contains(i)).collect();
    if nodes.len() > LIMIT {
        let mut peak = vec![0_f64; n];
        for f in currents {
            let samples: Vec<_> = p.iter().map(|&i| f[i]).collect();
            let interpolated = combine(extension, &samples);
            for &i in &nodes {
                peak[i] = peak[i].max((f[i] - interpolated[i]).abs());
            }
        }
        nodes.sort_by(|&i, &j| peak[j].total_cmp(&peak[i]));
        nodes.truncate(LIMIT);
    }
    nodes
}

// Factor once and solve against unit vectors. Reject A = PᵀU if its
// infinity-norm condition number would cost more than half the mantissa.
fn interpolation_inverse(a: &Matrix) -> Result<(Columns, f64)> {
    let m = a.dim();
    let norm = (0..m)
        .map(|i| a.row(i).iter().map(|(_, x)| x.abs()).sum::<f64>())
        .fold(0., f64::max);
    if norm == 0. || !norm.is_finite() {
        return Err(error("invalid DEIM interpolation norm"));
    }
    let mut lu = LinearLu::factor(a, &Backend::Auto, 1)?;
    let mut inverse = Columns::with_capacity(m);
    let mut sums = vec![0.; m];
    for j in 0..m {
        let mut unit = vec![0.; m];
        unit[j] = 1.;
        let col = lu.solve(&unit)?;
        finite(&col)?;
        for (sum, x) in sums.iter_mut().zip(&col) {
            *sum += x.abs();
        }
        inverse.push(col);
    }
    let condition = norm * norm_inf(&sums);
    if !condition.is_finite() || condition * f64::EPSILON.sqrt() >= 1. {
        return Err(error("ill-conditioned DEIM interpolation matrix"));
    }
    Ok((inverse, condition))
}

fn interpolation(u: &[Vec<f64>]) -> Result<(Vec<usize>, Columns, f64)> {
    let p = deim_indices(u)?;
    let (inverse, condition) = interpolation_inverse(&sampled_matrix(u, &p))?;
    let extension: Columns = inverse.iter().map(|q| combine(u, q)).collect();
    for column in &extension {
        finite(column)?;
    }
    Ok((p, extension, condition))
}

/// Projection and sampling operators for an externally assembled circuit.
#[derive(Debug)]
pub struct SnapshotBasis {
    /// Orthonormal voltage columns V.
    pub states: Columns,
    /// Zero-based rows in greedy interpolation order.
    pub indices: Vec<usize>,
    /// Columns of E = U (Pᵀ U)⁻¹, mapping samples to all nonlinear rows.
    pub extension: Columns,
    /// Rows of Vᵀ E, mapping samples directly to the reduced balance.
    pub weights: Columns,
    pub interpolation_condition: f64,
}

impl SnapshotBasis {
    /// Fit exactly `order` voltage modes. Retain up to `max_samples` nonlinear
    /// modes, since only a subset of nodes may carry nonlinear currents.
    /// Both ensembles have the same row order. The latter can also include
    /// separately scaled nonlinear charge snapshots for implicit stepping.
    pub fn fit(
        states: &[Vec<f64>],
        nonlinear: &[Vec<f64>],
        order: usize,
        max_samples: usize,
        workers: usize,
    ) -> Result<Self> {
        let n = states.first().map_or(0, Vec::len);
        let states = pod(states, n, order, workers)?;
        let limit = max_samples.min(n).min(nonlinear.len());
        let u = pod_up_to(nonlinear, n, limit, workers)?;
        if u.is_empty() {
            return Err(error("rank-deficient nonlinear snapshots"));
        }
        let (indices, extension, interpolation_condition) = interpolation(&u)?;
        let weights = sampling_weights(&states, &extension)?;
        Ok(Self {
            states,
            indices,
            extension,
            weights,
            interpolation_condition,
        })
    }
}

fn sampling_weights(v: &[Vec<f64>], extension: &[Vec<f64>]) -> Result<Columns> {
    v.iter()
        .map(|q| {
            let row: Vec<_> = extension.iter().map(|e| dot(q, e)).collect();
            finite(&row)?;
            Ok(row)
        })
        .collect()
}

/// A grounded diode with saturation current in amperes and effective thermal
/// voltage (including the ideality factor) in volts.
#[derive(Clone, Copy, Debug)]
pub struct ShuntDiode {
    pub isat: f64,
    pub vt: f64,
}

/// Uniform time grid starting from zero voltage and zero drive at t = 0.
/// The samples are u(dt), u(2 dt), ... . Each pulse can have its own grid.
#[derive(Clone, Copy, Debug)]
pub struct Drive<'a> {
    pub samples: &'a [f64],
    pub dt: f64,
    pub method: Method,
}

impl Drive<'_> {
    fn coefficient(self) -> Result<f64> {
        let k = match self.method {
            Method::BackwardEuler => 1. / self.dt,
            Method::Trapezoidal => 2. / self.dt,
            _ => {
                return Err(error(
                    "POD-DEIM requires backward Euler or trapezoidal steps",
                ))
            }
        };
        if !(k > 0. && k.is_finite()) || self.samples.is_empty() || !all_finite(self.samples) {
            return Err(error("invalid POD-DEIM drive or time step"));
        }
        Ok(k)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PodDeimMode {
    Full,
    Reduced,
    /// The complete input was replayed from the initial state at full order.
    FullFallback,
}

/// Cause of a full replay and zero-based index of the rejected drive sample.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fallback {
    ReducedStep {
        step: usize,
    },
    LiftOrGuard {
        step: usize,
    },
    /// Either or both infinity norms exceeded the tolerance in amperes.
    Residual {
        step: usize,
        galerkin: f64,
        deim: f64,
    },
}

#[derive(Debug, Default, PartialEq, Eq)]
pub struct Work {
    /// Includes the final convergence check and any discarded reduced steps.
    pub newton_iterations: usize,
    /// Diode evaluations in Newton and at the disjoint DEIM check points,
    /// including work discarded on fallback. Each also returns a conductance.
    pub nonlinear_evals: usize,
}

#[derive(Debug)]
pub struct Trajectory {
    pub mode: PodDeimMode,
    /// Node voltages at every drive sample, also for a reduced run.
    pub states: Columns,
    /// Currents in DEIM index order for reduced runs, node order otherwise.
    pub currents: Columns,
    /// Empty for a full solve or fallback.
    pub reduced_states: Columns,
    /// Maximum of the lifted Galerkin defect and the DEIM current error at
    /// disjoint check points (infinity norms in amperes). Includes the
    /// rejected endpoint on residual fallback and is zero for a full solve.
    pub max_residual: f64,
    /// Present only on full replay.
    pub fallback: Option<Fallback>,
    pub work: Work,
}

impl Trajectory {
    fn new(mode: PodDeimMode) -> Self {
        Self {
            mode,
            states: Vec::new(),
            currents: Vec::new(),
            reduced_states: Vec::new(),
            max_residual: 0.,
            fallback: None,
            work: Work::default(),
        }
    }
}

#[derive(Debug)]
struct Operators {
    g: Matrix,
    c: Matrix,
    b: Vec<f64>,
}

impl Operators {
    fn project(&self, v: &[Vec<f64>]) -> Result<Self> {
        let project = |a: &Matrix| -> Result<Matrix> {
            let mut out = Matrix::new(v.len());
            for (j, col) in v.iter().enumerate() {
                let av = a.product(col);
                for (i, row) in v.iter().enumerate() {
                    let entry = dot(row, &av);
                    if !entry.is_finite() {
                        return Err(error("non-finite projected RC operator"));
                    }
                    out.add(i, j, entry);
                }
            }
            Ok(out)
        };
        let b: Vec<_> = v.iter().map(|q| dot(q, &self.b)).collect();
        finite(&b)?;
        Ok(Self {
            g: project(&self.g)?,
            c: project(&self.c)?,
            b,
        })
    }
}

/// A single-input RC network with one local nonlinear current per node.
#[derive(Debug)]
pub struct DiodeCircuit {
    linear: Operators,
    diodes: Vec<ShuntDiode>,
}

impl DiodeCircuit {
    /// Supply nodal conductance and capacitance matrices, the source stamp
    /// b (amperes per unit drive), and the diode parameters in node order.
    pub fn new(g: Matrix, c: Matrix, b: Vec<f64>, diodes: Vec<ShuntDiode>) -> Result<Self> {
        let n = g.dim();
        if n == 0 || c.dim() != n || b.len() != n || diodes.len() != n {
            return Err(error("invalid diode circuit dimensions"));
        }
        finite(&b)?;
        for a in [&g, &c] {
            for i in 0..n {
                if a.row(i).iter().any(|&(j, x)| j >= n || !x.is_finite()) {
                    return Err(error("invalid diode circuit matrix entry"));
                }
            }
        }
        if diodes
            .iter()
            .any(|d| !(d.vt > 0. && d.vt.is_finite() && d.isat > 0. && d.isat.is_finite()))
        {
            return Err(error("invalid shunt diode parameters"));
        }
        Ok(Self {
            linear: Operators { g, c, b },
            diodes,
        })
    }

    /// Drive node 0 through a series resistor. Each further section adds
    /// the same resistance. All nodes have a shunt capacitor and diode.
    pub fn ladder(n: usize, resistance: f64, capacitance: f64, diode: ShuntDiode) -> Result<Self> {
        let conductance = resistance.recip();
        if n == 0
            || !(conductance > 0.
                && conductance.is_finite()
                && capacitance > 0.
                && capacitance.is_finite())
        {
            return Err(error("invalid RC ladder dimensions or component values"));
        }
        let mut g = Matrix::new(n);
        let mut c = Matrix::new(n);
        let mut b = vec![0.; n];
        b[0] = conductance;
        for i in 0..n {
            c.add(i, i, capacitance);
            g.add(i, i, conductance);
            if i > 0 {
                g.add(i - 1, i - 1, conductance);
                g.add(i - 1, i, -conductance);
                g.add(i, i - 1, -conductance);
            }
        }
        Self::new(g, c, b, vec![diode; n])
    }

    /// Full-order reference and paired voltage/current snapshot collector.
    pub fn full(&self, drive: Drive<'_>) -> Result<Trajectory> {
        let mut stage = Stage::new(&self.linear, drive.coefficient()?, drive.method);
        let mut x = vec![0.; self.diodes.len()];
        let mut trace = Trajectory::new(PodDeimMode::Full);
        for &u in drive.samples {
            let f = stage.step(u, &mut x, &self.diodes, None, &mut trace.work)?;
            trace.states.push(x.clone());
            trace.currents.push(f);
        }
        Ok(trace)
    }

    /// Collect all training endpoints in drive order and fit the two PODs.
    /// The worker budget applies to Gram assembly and trajectory lifting.
    pub fn train(
        &self,
        drives: &[Drive<'_>],
        r: usize,
        m: usize,
        workers: usize,
    ) -> Result<PodDeim<'_>> {
        let (mut states, mut currents) = (Columns::new(), Columns::new());
        for &drive in drives {
            let run = self.full(drive)?;
            states.extend(run.states);
            currents.extend(run.currents);
        }
        self.reduce(&states, &currents, r, m, workers)
    }

    /// Construct a model from paired full-order snapshot columns. Keep
    /// exactly r state and m current modes or return a rank error.
    pub fn reduce(
        &self,
        states: &[Vec<f64>],
        currents: &[Vec<f64>],
        r: usize,
        m: usize,
        workers: usize,
    ) -> Result<PodDeim<'_>> {
        if states.len() != currents.len() {
            return Err(error("unpaired voltage and current snapshots"));
        }
        let n = self.diodes.len();
        let v = pod(states, n, r, workers)?;
        let u = pod(currents, n, m, workers)?;
        let (p, extension, condition) = interpolation(&u)?;
        let check_points = deim_check_points(currents, &p, &extension);
        let w = sampling_weights(&v, &extension)?;
        let sampled = Sampling {
            v: p.iter()
                .map(|&i| v.iter().map(|q| q[i]).collect())
                .collect(),
            w,
        };
        Ok(PodDeim {
            circuit: self,
            linear: self.linear.project(&v)?,
            diodes: p.iter().map(|&i| self.diodes[i]).collect(),
            sampled,
            v,
            u,
            p,
            check_points,
            extension,
            condition,
            workers,
        })
    }
}

// These are the only two dense maps needed inside reduced Newton.
// Both are row-major, PᵀV (m × r) and W (r × m).
#[derive(Debug)]
struct Sampling {
    v: Vec<Vec<f64>>,
    w: Vec<Vec<f64>>,
}

/// A trained model bound to the circuit used for projection and full replay.
#[derive(Debug)]
pub struct PodDeim<'a> {
    circuit: &'a DiodeCircuit,
    linear: Operators,
    diodes: Vec<ShuntDiode>,
    sampled: Sampling,
    v: Columns,
    u: Columns,
    p: Vec<usize>,
    check_points: Vec<usize>,
    extension: Columns,
    condition: f64,
    workers: usize,
}

/// A fixed-step implicit stage. History is k C x_old for backward Euler,
/// and k C x_old − (G x_old + f_old − b u_old) for trapezoidal integration.
struct Stage<'a> {
    linear: &'a Operators,
    lhs: Matrix,
    history: Vec<f64>,
    k: f64,
    trap: bool,
}

impl<'a> Stage<'a> {
    fn new(linear: &'a Operators, k: f64, method: Method) -> Self {
        let mut lhs = linear.g.clone();
        lhs.add_scaled(&linear.c, k);
        Self {
            linear,
            lhs,
            history: vec![0.; linear.b.len()],
            k,
            trap: method == Method::Trapezoidal,
        }
    }

    fn rhs(&self, u: f64) -> Result<Vec<f64>> {
        let mut rhs = self.history.clone();
        axpy(&mut rhs, u, &self.linear.b);
        finite(&rhs)?;
        Ok(rhs)
    }

    fn residual(&self, x: &[f64], f: &[f64], rhs: &[f64]) -> Result<Vec<f64>> {
        let mut residual = self.lhs.product(x);
        axpy(&mut residual, 1., f);
        axpy(&mut residual, -1., rhs);
        finite(&residual)?;
        Ok(residual)
    }

    fn accept(&mut self, u: f64, x: &[f64], f: &[f64]) -> Result<()> {
        for (h, q) in self.history.iter_mut().zip(self.linear.c.product_rows(x)) {
            *h = self.k * q;
        }
        if self.trap {
            axpy(&mut self.history, -1., &self.linear.g.product(x));
            axpy(&mut self.history, -1., f);
            axpy(&mut self.history, u, &self.linear.b);
        }
        finite(&self.history)
    }

    fn step(
        &mut self,
        u: f64,
        x: &mut [f64],
        diodes: &[ShuntDiode],
        sampling: Option<&Sampling>,
        work: &mut Work,
    ) -> Result<Vec<f64>> {
        let rhs = self.rhs(u)?;
        let tol = 1e-14 + 1e-12 * dot(&rhs, &rhs).sqrt();
        if !tol.is_finite() {
            return Err(error("POD-DEIM stage scale overflow"));
        }
        let voltage = |i: usize, y: &[f64]| sampling.map_or_else(|| y[i], |s| dot(&s.v[i], y));
        let mut current = vec![0.; diodes.len()];
        let mut slope = vec![0.; diodes.len()];
        for _ in 0..64 {
            work.newton_iterations += 1;
            for (i, d) in diodes.iter().enumerate() {
                let v = voltage(i, x);
                if !v.is_finite() {
                    return Err(error("non-finite diode voltage"));
                }
                (_, current[i], slope[i]) = diode_tangent(v, d.isat, d.vt);
                work.nonlinear_evals += 1;
            }
            finite(&current)?;
            finite(&slope)?;
            let projected: Vec<f64>;
            let f = if let Some(s) = sampling {
                projected = s.w.iter().map(|row| dot(row, &current)).collect();
                &projected
            } else {
                &current
            };
            let residual = self.residual(x, f, &rhs)?;
            if dot(&residual, &residual).sqrt() <= tol {
                self.accept(u, x, f)?;
                return Ok(current);
            }

            let mut jac = self.lhs.clone();
            if let Some(s) = sampling {
                // Jᵣ = Gᵣ + k Cᵣ + W diag(f'(PᵀV y)) PᵀV.
                let mut gradient = vec![0.; x.len()];
                for (i, row) in s.w.iter().enumerate() {
                    gradient.fill(0.);
                    for ((w, g), v) in row.iter().zip(&slope).zip(&s.v) {
                        axpy(&mut gradient, w * g, v);
                    }
                    for (j, &entry) in gradient.iter().enumerate() {
                        jac.add(i, j, entry);
                    }
                }
            } else {
                for (i, &g) in slope.iter().enumerate() {
                    jac.add(i, i, g);
                }
            }
            let delta = LinearLu::factor(&jac, &Backend::Auto, 1)?.solve(&residual)?;
            let max_step = (0..diodes.len())
                .map(|i| voltage(i, &delta).abs())
                .fold(0., f64::max);
            let damping = if max_step > JUNCTION_STEP {
                JUNCTION_STEP / max_step
            } else {
                1.
            };
            axpy(x, -damping, &delta);
            finite(x)?;
        }
        Err(error("diode transient Newton did not converge"))
    }
}

impl PodDeim<'_> {
    /// Columns of the orthonormal voltage basis V.
    pub fn state_basis(&self) -> &[Vec<f64>] {
        &self.v
    }

    /// Columns of the orthonormal diode current basis U.
    pub fn current_basis(&self) -> &[Vec<f64>] {
        &self.u
    }

    /// Zero-based interpolation nodes in greedy selection order.
    pub fn indices(&self) -> &[usize] {
        &self.p
    }

    /// Up to four zero-based nodes outside the interpolation set with the
    /// largest peak training errors. Empty only for full interpolation.
    pub fn check_points(&self) -> &[usize] {
        &self.check_points
    }

    /// Row-major W = Vᵀ U (Pᵀ U)⁻¹.
    pub fn weights(&self) -> &[Vec<f64>] {
        &self.sampled.w
    }

    /// Infinity-norm condition number of Pᵀ U.
    pub fn interpolation_condition(&self) -> f64 {
        self.condition
    }

    /// Integrate in r coordinates. At each converged endpoint check the
    /// lifted Galerkin defect (discrete KCL with interpolated currents)
    /// and the true DEIM error f(Vy) − E Pᵀ f(Vy) at [`Self::check_points`].
    /// The latter samples the interpolation error even when V spans the
    /// full state space. It does not bound the error at unchecked nodes.
    /// If either infinity norm exceeds `tol` amperes or a reduced solve,
    /// lift or guard calculation fails, replay the entire drive at full order.
    pub fn simulate(&self, drive: Drive<'_>, tol: f64) -> Result<Trajectory> {
        let k = drive.coefficient()?;
        if !tol.is_finite() || tol <= 0. {
            return Err(error("invalid POD-DEIM residual tolerance"));
        }
        let mut stage = Stage::new(&self.linear, k, drive.method);
        let mut guard = Stage::new(&self.circuit.linear, k, drive.method);
        let mut y = vec![0.; self.v.len()];
        let mut trace = Trajectory::new(PodDeimMode::Reduced);
        for (step, &u) in drive.samples.iter().enumerate() {
            let Ok(samples) = stage.step(
                u,
                &mut y,
                &self.diodes,
                Some(&self.sampled),
                &mut trace.work,
            ) else {
                return self.fallback(drive, trace, Fallback::ReducedStep { step });
            };
            let Ok((x, galerkin, deim)) =
                self.lift_and_check(&mut guard, u, &y, &samples, &mut trace.work)
            else {
                return self.fallback(drive, trace, Fallback::LiftOrGuard { step });
            };
            trace.max_residual = trace.max_residual.max(galerkin).max(deim);
            if trace.max_residual > tol {
                return self.fallback(
                    drive,
                    trace,
                    Fallback::Residual {
                        step,
                        galerkin,
                        deim,
                    },
                );
            }
            trace.states.push(x);
            trace.currents.push(samples);
            trace.reduced_states.push(y.clone());
        }
        Ok(trace)
    }

    fn lift_and_check(
        &self,
        guard: &mut Stage<'_>,
        u: f64,
        y: &[f64],
        samples: &[f64],
        work: &mut Work,
    ) -> Result<(Vec<f64>, f64, f64)> {
        let mut x = vec![0.; self.circuit.diodes.len()];
        parallel(&mut x, self.workers, 32, |i, value| {
            *value = self.v.iter().zip(y).map(|(q, a)| q[i] * a).sum();
            Ok(())
        })?;
        finite(&x)?;
        let f = combine(&self.extension, samples);
        let galerkin = norm_inf(&guard.residual(&x, &f, &guard.rhs(u)?)?);
        let mut deim = 0_f64;
        for &i in &self.check_points {
            let d = self.circuit.diodes[i];
            let (_, current, _) = diode_tangent(x[i], d.isat, d.vt);
            work.nonlinear_evals += 1;
            let defect = (current - f[i]).abs();
            if !defect.is_finite() {
                return Err(error("non-finite DEIM check current"));
            }
            deim = deim.max(defect);
        }
        // Trapezoidal history must track the same interpolant as Newton.
        guard.accept(u, &x, &f)?;
        Ok((x, galerkin, deim))
    }

    fn fallback(
        &self,
        drive: Drive<'_>,
        reduced: Trajectory,
        cause: Fallback,
    ) -> Result<Trajectory> {
        let (max_residual, iterations, evals) = (
            reduced.max_residual,
            reduced.work.newton_iterations,
            reduced.work.nonlinear_evals,
        );
        // Release the lifted prefix before allocating a full-order history.
        drop(reduced);
        let mut full = self.circuit.full(drive)?;
        full.mode = PodDeimMode::FullFallback;
        full.fallback = Some(cause);
        full.max_residual = max_residual;
        full.work.newton_iterations += iterations;
        full.work.nonlinear_evals += evals;
        Ok(full)
    }
}

#[cfg(test)]
#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[cfg(test)]
mod tests {
    use super::*;

    const N: usize = 128;
    const R: usize = 11;
    const M: usize = 12;
    const DT: f64 = 10e-9;
    const TOL: f64 = 4e-7;
    const DIODE: ShuntDiode = ShuntDiode {
        isat: 1e-11,
        vt: 0.04,
    };

    fn pulse(amplitude: f64, rise: usize) -> Vec<f64> {
        (1..=200)
            .map(|t| {
                let ramp = t.min(rise).min((2 * rise + 80).saturating_sub(t));
                amplitude * ramp as f64 / rise as f64
            })
            .collect()
    }

    fn drive(samples: &[f64], method: Method) -> Drive<'_> {
        Drive {
            samples,
            dt: DT,
            method,
        }
    }

    fn train(circuit: &DiodeCircuit, method: Method, workers: usize) -> Result<PodDeim<'_>> {
        circuit.train(
            &[
                drive(&pulse(0.68, 16), method),
                drive(&pulse(0.80, 24), method),
            ],
            R,
            M,
            workers,
        )
    }

    fn orthogonality(q: &[Vec<f64>]) -> f64 {
        q.iter()
            .enumerate()
            .map(|(i, v)| {
                assert_eq!(v.len(), N);
                assert!(v[largest(v)] > 0.);
                q.iter()
                    .enumerate()
                    .map(|(j, u)| (dot(v, u) - f64::from(i == j)).abs())
                    .sum::<f64>()
            })
            .fold(0., f64::max)
    }

    // Reconstruct every full-order node balance independently from the
    // individual resistors, capacitors and diode law, including trap history.
    fn check_reference(input: Drive<'_>, full: &Trajectory) {
        let trap = input.method == Method::Trapezoidal;
        let mut old = [0.; N];
        let mut prev_flow = [0.; N];
        assert_eq!(full.states.len(), input.samples.len());
        assert_eq!(full.currents.len(), input.samples.len());
        for ((x, f), &source) in full.states.iter().zip(&full.currents).zip(input.samples) {
            for i in 0..N {
                let left = if i == 0 { source } else { x[i - 1] };
                let right = if i + 1 == N { x[i] } else { x[i + 1] };
                let current = DIODE.isat * (x[i] / DIODE.vt).exp_m1();
                assert!((current - f[i]).abs() < 1e-16);
                let flow = (2. * x[i] - left - right) / 100. + current;
                let rate = 1e-12 * (x[i] - old[i]) / input.dt;
                let defect = if trap {
                    2. * rate + flow + prev_flow[i]
                } else {
                    rate + flow
                };
                assert!(defect.abs() < 1e-12, "node {i} defect {defect:e}");
                old[i] = x[i];
                prev_flow[i] = flow;
            }
        }
        // Both the remote end and the nonlinear clamps must be active.
        assert!(full.states.iter().any(|x| x[N - 1] > 0.3));
        assert!(full.currents.iter().any(|f| f[0] > 2e-4));
    }

    #[test]
    fn ladder_128_unseen_pulse_generalization_and_hyper_reduction() -> Result<()> {
        let circuit = DiodeCircuit::ladder(N, 100., 1e-12, DIODE)?;
        let stimulus = pulse(0.76, 13);
        for (method, name, output_bound, state_bound, relative_bound) in [
            (Method::BackwardEuler, "BE", 2e-5, 3e-4, 4e-5),
            (Method::Trapezoidal, "Trap", 3e-4, 5e-4, 4e-4),
        ] {
            let model = train(&circuit, method, 1)?;
            let (v, u, p) = (model.state_basis(), model.current_basis(), model.indices());
            let (r, m) = (v.len(), u.len());
            assert_eq!((r, m, p.len()), (R, M, M));
            let checks = model.check_points();
            assert_eq!(checks.len(), 4);
            for (j, &node) in checks.iter().enumerate() {
                assert!(node < N && !p.contains(&node) && !checks[..j].contains(&node));
            }
            let (ev, eu) = (orthogonality(v), orthogonality(u));
            assert!(ev <= 1e-13 && eu <= 1e-13);
            let condition = model.interpolation_condition();
            assert!((1.0..100.).contains(&condition));
            for (j, &node) in p.iter().enumerate() {
                assert!(node < N && !p[..j].contains(&node));
                // Pᵀ U (Pᵀ U)⁻¹ = I certifies strict nonsingularity.
                for (i, col) in model.extension.iter().enumerate() {
                    assert!((col[node] - f64::from(i == j)).abs() < 1e-13);
                }
            }
            for (row, q) in model.weights().iter().zip(v) {
                for col in u {
                    let actual: f64 = row.iter().zip(p).map(|(w, &j)| w * col[j]).sum();
                    assert!((actual - dot(q, col)).abs() < 1e-13);
                }
            }

            let input = drive(&stimulus, method);
            let full = circuit.full(input)?;
            check_reference(input, &full);
            let rom = model.simulate(input, TOL)?;
            assert_eq!(rom.mode, PodDeimMode::Reduced);
            assert_eq!(rom.states.len(), stimulus.len());
            assert_eq!(rom.reduced_states.len(), stimulus.len());
            let (mut output, mut state, mut energy, mut squared) = (0_f64, 0_f64, 0., 0.);
            for (x, y) in full.states.iter().zip(&rom.states) {
                assert_eq!(y.len(), N);
                let diff: f64 = x.iter().zip(y).map(|(a, b)| (a - b).powi(2)).sum();
                state = state.max(diff.sqrt());
                output = output.max((x[N - 1] - y[N - 1]).abs());
                squared += diff;
                energy += dot(x, x);
            }
            let relative = (squared / energy).sqrt();
            let (nr, nf) = (rom.work.nonlinear_evals, full.work.nonlinear_evals);
            let reduction_x = nf as f64 / nr as f64;
            eprintln!(
                "{name} output_err={output:e} state_l2_err={state:e} max_residual={:e} \
                tol={TOL:e} evaluations={nr}/{nf} reduction_x={reduction_x}",
                rom.max_residual
            );
            assert!(output <= output_bound);
            assert!(state <= state_bound);
            assert!(rom.max_residual > 0. && rom.max_residual <= 3e-7);
            assert!(
                relative <= relative_bound,
                "{name} relative error {relative:e}"
            );
            assert_eq!(
                nr,
                m * rom.work.newton_iterations + checks.len() * stimulus.len()
            );
            assert_eq!(nf, N * full.work.newton_iterations);
            assert!(9 * nr <= nf);
        }
        Ok(())
    }

    fn certificate(model: &PodDeim<'_>, trace: &Trajectory) -> Vec<u8> {
        let mut bytes = Vec::new();
        for &i in model.indices() {
            bytes.extend_from_slice(&(i as u64).to_le_bytes());
        }
        for matrix in [
            model.state_basis(),
            model.current_basis(),
            model.weights(),
            &trace.reduced_states,
            &trace.states,
            &trace.currents,
        ] {
            bytes.extend_from_slice(&(matrix.len() as u64).to_le_bytes());
            for column in matrix {
                bytes.extend_from_slice(&(column.len() as u64).to_le_bytes());
                for x in column {
                    bytes.extend_from_slice(&x.to_le_bytes());
                }
            }
        }
        bytes
    }

    #[test]
    fn ladder_128_residual_replay_and_bit_exact_one_vs_four_workers() -> Result<()> {
        let circuit = DiodeCircuit::ladder(N, 100., 1e-12, DIODE)?;
        let method = Method::Trapezoidal;
        let one = train(&circuit, method, 1)?;
        let four = train(&circuit, method, 4)?;
        let stimulus = pulse(0.76, 13);
        let input = drive(&stimulus, method);
        let a = one.simulate(input, TOL)?;
        let b = four.simulate(input, TOL)?;
        assert_eq!(a.mode, PodDeimMode::Reduced);
        assert_eq!(a.mode, b.mode);
        assert_eq!(a.work, b.work);
        assert_eq!(a.max_residual.to_bits(), b.max_residual.to_bits());
        assert_eq!(one.indices(), four.indices());
        assert_eq!(one.check_points(), four.check_points());
        let left = certificate(&one, &a);
        let right = certificate(&four, &b);
        assert!(left == right);
        let digest = portable_sha::sha256_bytes(&left);
        eprintln!("1T == 4T SHA-256 {}", portable_sha::hex(&digest));

        for level in [-1., 1.3] {
            let mut step = stimulus[..8].to_vec();
            step.extend([level; 32]);
            let input = drive(&step, method);
            let guarded = four.simulate(input, TOL)?;
            let reference = circuit.full(input)?;
            eprintln!("step {level} V residual={:e}", guarded.max_residual);
            assert_eq!(guarded.mode, PodDeimMode::FullFallback);
            assert!(guarded.max_residual > TOL);
            assert!(guarded.reduced_states.is_empty());
            assert!(guarded.work.nonlinear_evals > reference.work.nonlinear_evals);
            assert_eq!(guarded.states, reference.states);
            assert_eq!(guarded.currents, reference.currents);
        }
        Ok(())
    }

    #[test]
    fn full_state_basis_replays_on_deim_error_alone() -> Result<()> {
        let n = 3;
        let circuit = DiodeCircuit::ladder(n, 100., 1e-12, DIODE)?;
        for method in [Method::BackwardEuler, Method::Trapezoidal] {
            let training = drive(&[0.2, 0.5, 0.6, 0.4, 0.1], method);
            let model = circuit.train(&[training], n, 1, 1)?;
            let input = drive(&[0.1, 1.2], method);
            let guarded = model.simulate(input, TOL)?;
            let reference = circuit.full(input)?;
            assert_eq!(guarded.mode, PodDeimMode::FullFallback);
            let Some(Fallback::Residual {
                step,
                galerkin,
                deim,
            }) = guarded.fallback
            else {
                panic!("expected residual fallback, got {:?}", guarded.fallback);
            };
            assert_eq!(step, 1);
            eprintln!("r=n={n} m=1 {method:?} step={step} galerkin={galerkin:e} deim={deim:e}");
            assert!(galerkin < 1e-12 && deim > 100. * TOL);
            assert_eq!(guarded.max_residual, deim);
            assert_eq!(guarded.states, reference.states);
            assert_eq!(guarded.currents, reference.currents);
            // Retain the rejected endpoint with a loose tolerance and
            // independently reconstruct the current error at every node.
            let relaxed = model.simulate(input, 1.)?;
            assert_eq!(relaxed.mode, PodDeimMode::Reduced);
            let sample = relaxed.currents[step][0];
            let peak = relaxed.states[step]
                .iter()
                .zip(&model.extension[0])
                .map(|(x, e)| (DIODE.isat * (x / DIODE.vt).exp_m1() - e * sample).abs())
                .fold(0., f64::max);
            assert_eq!(deim, peak);
            // One interpolation node per Newton iteration, all other nodes
            // once per endpoint, including the rejected one.
            let iterations = guarded.work.newton_iterations - reference.work.newton_iterations;
            assert_eq!(
                guarded.work.nonlinear_evals - reference.work.nonlinear_evals,
                iterations + (step + 1) * (n - 1)
            );
        }
        Ok(())
    }

    #[test]
    fn non_finite_check_current_replays_at_full_order() -> Result<()> {
        // Opposite source polarities. Training forward biases only node 0.
        // Reversing the source drives the interpolated node 1 to 40 V,
        // overflowing its true diode current. The full solve clamps it.
        let mut g = Matrix::new(2);
        g.add(0, 0, 0.01);
        g.add(1, 1, 0.01);
        let circuit = DiodeCircuit::new(g, Matrix::new(2), vec![0.001, -0.01], vec![DIODE; 2])?;
        let training = drive(&[4., 7.], Method::BackwardEuler);
        let model = circuit.train(&[training], 2, 1, 1)?;
        assert_eq!(model.check_points(), [1]);
        let input = drive(&[-40.], Method::BackwardEuler);
        let guarded = model.simulate(input, TOL)?;
        let reference = circuit.full(input)?;
        assert_eq!(guarded.mode, PodDeimMode::FullFallback);
        assert_eq!(guarded.fallback, Some(Fallback::LiftOrGuard { step: 0 }));
        assert_eq!(guarded.states, reference.states);
        assert_eq!(guarded.currents, reference.currents);
        Ok(())
    }

    #[test]
    fn exact_modes_on_both_gram_shapes_and_greedy_residual_pivots() -> Result<()> {
        // XXᵀ has eigenvalues 16 and 4, with dominant vector (1, 1, 0)/√2.
        let mut x = vec![vec![3., 1., 0.], vec![1., 3., 0.]];
        for count in [2, 4] {
            x.resize(count, vec![0.; 3]);
            let q = pod(&x, 3, 2, 1)?;
            assert!((q[0][0] - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-14);
            assert!((q[0][0] - q[0][1]).abs() < 1e-14);
            assert!((q[1][0] + q[1][1]).abs() < 1e-14);
            assert!(q[1][0] > 0.);
        }
        // First maximum ties at 0 and 1. Subtracting the interpolant
        // changes the second maximum from node 2 to node 1.
        let u = [vec![2., 2., 1.], vec![-1., 3., -4.]];
        assert_eq!(deim_indices(&u)?, [0, 1]);
        // Rank the non-pivots by peak error across both snapshots. The
        // large current at node 1 is interpolated exactly.
        let currents = [vec![1., 10., 2., 0., 0., 1.], vec![0., 0., 0., -3., 2., 0.]];
        let extension = [vec![1., 10., 0., 0., 0., 0.]];
        assert_eq!(deim_check_points(&currents, &[0], &extension), [3, 2, 4, 5]);
        Ok(())
    }

    #[test]
    fn symmetric_branches_preserve_an_algebraic_drive_node() -> Result<()> {
        // Two identical RC loads share a capacitance-free input node with
        // a stronger diode. Symmetry gives exactly two independent modes.
        let mut g = Matrix::new(3);
        let mut c = Matrix::new(3);
        for i in 0..2 {
            g.add(i, i, 0.01);
            g.add(i, 2, -0.01);
            g.add(2, i, -0.01);
            c.add(i, i, 1e-12);
        }
        g.add(2, 2, 0.03);
        let mut diodes = vec![DIODE; 3];
        diodes[2].isat *= 10.;
        let circuit = DiodeCircuit::new(g, c, vec![0., 0., 0.01], diodes)?;
        let training = Drive {
            samples: &[0.2, 0.5, 0.65, 0.65, 0.6, 0.35, 0.1],
            dt: 1e-10,
            method: Method::BackwardEuler,
        };
        let model = circuit.train(&[training], 2, 2, 1)?;
        let input = Drive {
            samples: &[0.58, 0.7, 0.3, 0.],
            ..training
        };
        let reference = circuit.full(input)?;
        let reduced = model.simulate(input, 1e-12)?;
        assert_eq!(reduced.mode, PodDeimMode::Reduced);
        assert_eq!(model.indices()[0], 2);
        for (x, y) in reference.states.iter().zip(&reduced.states) {
            assert!(x.iter().zip(y).all(|(a, b)| (a - b).abs() < 1e-10));
        }
        Ok(())
    }

    #[test]
    fn rejects_invalid_snapshots_stamps_interpolation_and_drives() -> Result<()> {
        let circuit = DiodeCircuit::ladder(3, 100., 1e-12, DIODE)?;
        let good = vec![vec![1., 2., 3.], vec![1., 0., 0.]];
        let bad = vec![vec![1., 2., 3.], vec![2., 4., 6.]];
        assert!(circuit.reduce(&[], &[], 1, 1, 1).is_err());
        assert!(circuit.reduce(&good, &good[..1], 1, 1, 1).is_err());
        for (r, m, workers) in [(0, 1, 1), (1, 0, 1), (3, 1, 1), (1, 3, 1), (1, 1, 0)] {
            assert!(circuit.reduce(&good, &good, r, m, workers).is_err());
        }
        for invalid in [bad, vec![vec![0.; 3]; 2], vec![vec![1.; 2]; 2]] {
            assert!(circuit.reduce(&invalid, &good, 2, 1, 1).is_err());
            assert!(circuit.reduce(&good, &invalid, 1, 2, 1).is_err());
        }
        for pivot in [0., 1e-12] {
            let mut a = Matrix::new(2);
            a.add(0, 0, 1.);
            a.add(1, 1, pivot);
            assert!(interpolation_inverse(&a).is_err());
        }
        let model = circuit.reduce(&good, &good, 1, 1, 1)?;
        let input = drive(&[0.1], Method::BackwardEuler);
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut invalid = good.clone();
            invalid[1][2] = value;
            assert!(circuit.reduce(&invalid, &good, 1, 1, 1).is_err());
            assert!(circuit.reduce(&good, &invalid, 1, 1, 1).is_err());
            assert!(DiodeCircuit::ladder(3, 100., value, DIODE).is_err());
            assert!(model
                .simulate(
                    Drive {
                        samples: &[value],
                        ..input
                    },
                    TOL
                )
                .is_err());
            assert!(model.simulate(Drive { dt: value, ..input }, TOL).is_err());
            assert!(model.simulate(input, value).is_err());
        }
        assert!(model.simulate(input, 0.).is_err());
        assert!(circuit.full(Drive { dt: 0., ..input }).is_err());
        assert!(circuit
            .full(Drive {
                method: Method::Gear2,
                ..input
            })
            .is_err());
        Ok(())
    }
}
