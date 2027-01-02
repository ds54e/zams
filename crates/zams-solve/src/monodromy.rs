//! Matrix-free shooting and small-signal analyses for forced and autonomous periodic orbits.
use crate::circuit::{continue_from, is_fatal_osdi_error, FlowScratch};
use crate::{
    adjoint::LuTemplatePool,
    error,
    linear::Matrix,
    sparse_lu::{SparseLuBackend, StoredLu},
    Complex64, DenseStep, Method, Node, Result, Simulator, GAMMA, GROUND,
};
use std::{f64::consts::TAU, sync::Arc};

#[path = "pstb.rs"]
mod pstb;
#[path = "shooting_noise.rs"]
mod shooting_noise;
use pstb::ConstantPencil;
pub use pstb::PstbReport;
use shooting_noise::Projection;

#[derive(Clone, Copy, Debug)]
pub struct Shooting {
    /// Period in seconds. Fixed for forced shooting and an initial estimate for autonomous shooting.
    pub period: f64,
    /// Maximum corrections per continuation stage or shooting mesh.
    pub max_newton: usize,
    /// Absolute componentwise endpoint tolerance. Forced shooting accounts
    /// for roundoff and caps this at 1% of the first peak when rtol is positive.
    pub atol: f64,
    /// Relative endpoint tolerance. Forced shooting floors positive values at 1e-10.
    pub rtol: f64,
}

/// A driven periodic solution, represented on a shooting mesh or, for
/// scattering channels with history, by its harmonic balance spectrum.
pub struct ForcedOrbit(ForcedSolution);

enum ForcedSolution {
    Mesh(Box<ShootingMesh>),
    Channels(Box<ChannelOrbit>),
}

struct ChannelOrbit {
    circuit: crate::Circuit,
    spectrum: crate::HarmonicBalance,
    states: Vec<Vec<f64>>,
    period: f64,
    iterations: usize,
    tail: f64,
}

struct ShootingMesh {
    circuit: crate::Circuit,
    workers: usize,
    sampled_band_step: f64,
    noise_basis: std::sync::OnceLock<Result<Option<shooting_noise::FourierBasis>>>,
    mesh_decay: std::sync::OnceLock<Result<bool>>,
    pnoise_stability: std::sync::OnceLock<Result<()>>,
    pnoise_validation: std::sync::OnceLock<Result<()>>,
    constant_pencil: Option<ConstantPencil>,
    steps: Vec<Step>,
    start: f64,
    initial: Arc<[f64]>,
    residual_rows: Vec<Node>,
    period: f64,
    newton_iterations: usize,
    closure_error: f64,
}

#[derive(Clone)]
struct Stage {
    lu: Arc<StoredLu>,
    left: Arc<History>,
}

#[derive(Clone)]
struct Middle {
    stage: Stage,
    time: f64,
    to_end: Arc<History>,
}

// Transpose weights for the independent RHS evaluations in Step::forward.
// TR uses the same weight for the left and intermediate evaluations.
#[derive(Default)]
struct DriveWeights {
    end: Vec<f64>,
    tr: Vec<f64>,
}

// One set of stage buffers suffices for a complete forward or transpose
// sweep, including both quadratures of a complex boundary product.
#[derive(Default)]
struct StepWorkspace {
    work: Vec<f64>,
    next: Vec<f64>,
    tr: Vec<f64>,
}

struct Step {
    start: f64,
    end: f64,
    middle: Option<Middle>,
    last: Stage,
    // The intermediate transient sample supplies the frozen noise bias.
    bias: Vec<f64>,
    state: Arc<[f64]>,
}

// These coupling matrices are only ever traversed in row order. Build the
// packed rows directly from the two sorted Jacobian rows, without a mutable
// Matrix and a separate allocation per row and stage.
struct History {
    lengths: Vec<usize>,
    entries: Vec<(usize, f64)>,
    diagonal: Vec<f64>,
}

impl History {
    fn new(charge: &Matrix, scale: f64, flow: Option<&Matrix>, clamps: &[Node]) -> Self {
        let n = charge.dim();
        // Grounded capacitors and uncoupled inductors need no row lengths
        // or column indices. An exact zero (including underflow) is absent.
        if flow.is_none()
            && charge.nnz() <= n
            && (0..n).all(|i| charge.row(i).iter().all(|&(j, _)| i == j))
        {
            let mut diagonal: Vec<_> = (0..n)
                .map(|i| charge.row(i).first().map_or(0., |&(_, q)| scale * q))
                .collect();
            for node in clamps {
                diagonal[node.0] = 0.;
            }
            return Self {
                lengths: vec![],
                entries: vec![],
                diagonal,
            };
        }
        let mut lengths = Vec::with_capacity(n);
        let mut entries = Vec::with_capacity(charge.nnz() + flow.map_or(0, Matrix::nnz));
        for i in 0..n {
            if clamps.contains(&Node(i)) {
                lengths.push(0);
                continue;
            }
            let start = entries.len();
            let mut g = flow
                .map_or(&[][..], |m| m.row(i))
                .iter()
                .filter(|&&(_, v)| v != 0.)
                .map(|&(j, v)| (j, -v))
                .peekable();
            for &(j, q) in charge.row(i) {
                let mut a = scale * q;
                // Matrix::add skips zero stamps but keeps exact cancellation.
                if a == 0. {
                    continue;
                }
                while let Some(entry) = g.next_if(|&(col, _)| col < j) {
                    entries.push(entry);
                }
                if let Some((_, v)) = g.next_if(|&(col, _)| col == j) {
                    a += v;
                }
                entries.push((j, a));
            }
            entries.extend(g);
            lengths.push(entries.len() - start);
        }
        entries.shrink_to_fit();
        Self {
            lengths,
            entries,
            diagonal: vec![],
        }
    }

    fn rows(&self) -> impl Iterator<Item = &[(usize, f64)]> {
        let mut entries = self.entries.as_slice();
        self.lengths.iter().map(move |&len| {
            let (row, rest) = entries.split_at(len);
            entries = rest;
            row
        })
    }

    #[inline]
    fn product<const ADD: bool>(&self, x: &[f64], out: &mut [f64]) {
        let store = |y: &mut f64, v| *y = if ADD { *y + v } else { v };
        if self.diagonal.is_empty() {
            for (row, y) in self.rows().zip(out) {
                store(y, row.iter().map(|&(j, a)| a * x[j]).sum());
            }
        } else {
            for ((y, &a), &v) in out.iter_mut().zip(&self.diagonal).zip(x) {
                // Preserve the negative zero identity of an empty sum.
                store(y, if a == 0. { -0. } else { a * v });
            }
        }
    }

    fn transpose_add(&self, x: &[f64], out: &mut [f64]) {
        if !self.diagonal.is_empty() {
            for ((y, &a), &v) in out.iter_mut().zip(&self.diagonal).zip(x) {
                if a != 0. {
                    *y += a * v;
                }
            }
            return;
        }
        for (row, &v) in self.rows().zip(x) {
            for &(j, a) in row {
                out[j] += a * v;
            }
        }
    }
}

// One recorder per replay. Neighboring steps share the unlimited endpoint
// linearization only when they share the exact same time and state.
struct StepRecorder {
    pool: LuTemplatePool,
    endpoint: Option<(f64, Arc<[f64]>, Matrix, Matrix)>,
    // One circuit and clamp set per recording. A nonlinear conductance
    // with linear storage can share just the charge-only histories.
    templates: Vec<(u64, Stage, Option<Middle>)>,
}

impl StepRecorder {
    fn new() -> Self {
        Self {
            pool: LuTemplatePool::new(),
            endpoint: None,
            templates: Vec::new(),
        }
    }
}

// Reserve room for two meshes (Newton trial or grounded probe), the
// simulator, shared symbolics, and the Krylov basis below 32 GiB.
const MESH_BUDGET: u128 = 14 << 30;

impl Step {
    fn storage(&self) -> u128 {
        let n = self.state.len() as u128;
        let stage = |s: &Stage| {
            8 * n + 40 * n + 16 * (s.left.entries.len() + s.lu.nnz() - 2 * self.state.len()) as u128
        };
        2048 + 16 * n
            + stage(&self.last)
            + self.middle.as_ref().map_or(0, |m| {
                stage(&m.stage) + 8 * n + 16 * m.to_end.entries.len() as u128
            })
    }

    fn factor(
        c: &crate::Circuit,
        s: DenseStep,
        recorder: &mut StepRecorder,
        clamps: &[Node],
        mut observe: impl FnMut(&Matrix, &Matrix),
    ) -> Result<Self> {
        let h = s.end - s.start;
        let tr = s.method == Method::TrBdf2;
        let alpha = if tr { 2. / (GAMMA * h) } else { 1. / h };
        if !(h > 0. && alpha.is_finite() && alpha > 0.) {
            return Err(error("unresolved shooting step"));
        }
        // With linear storage, transient charge uses the fixed capacitor
        // matrix. Sharing the LU also requires proof that only the RHS can
        // change. Both observers (pencil and connectivity) need each stamp once.
        let fixed_charge = c.evolution.is_none() && !c.traits().nl_charge;
        let fixed = fixed_charge && c.is_purely_linear_for_lu_reuse();
        let cached = if fixed_charge {
            recorder
                .templates
                .iter()
                .find(|(key, _, m)| *key == alpha.to_bits() && m.is_some() == tr)
        } else {
            None
        };
        if let Some((_, last, middle)) = cached.filter(|_| fixed) {
            return Ok(Self {
                start: s.start,
                end: s.end,
                middle: middle.as_ref().map(|m| Middle {
                    time: s.time_at(GAMMA),
                    ..m.clone()
                }),
                last: last.clone(),
                bias: s.stage,
                state: s.last,
            });
        }
        let (fl, ql) = match recorder.endpoint.take() {
            Some((time, state, f, q))
                if time.to_bits() == s.start.to_bits() && Arc::ptr_eq(&state, &s.first) =>
            {
                (f, q)
            }
            _ => c.transient_jacobians(s.start, &s.first)?,
        };
        let (fe, qe) = c.transient_jacobians(s.end, &s.last)?;
        observe(&fl, &ql);
        observe(&fe, &qe);
        let pool = &mut recorder.pool;
        let left = |scale| {
            cached.map_or_else(
                || Arc::new(History::new(&ql, scale, None, clamps)),
                |(_, last, _)| last.left.clone(),
            )
        };
        let (left, middle) = if tr {
            let k = alpha;
            let w = 1. / (GAMMA * (2. - GAMMA));
            let time = s.time_at(GAMMA);
            let (fm, qm) = c.transient_jacobians(time, &s.stage)?;
            observe(&fm, &qm);
            (
                left(k * (1. - w)),
                Some(Middle {
                    stage: Stage {
                        lu: Arc::new(pool.linearize(&fm, &qm, k, clamps)?.into_stored()),
                        left: Arc::new(History::new(&ql, k, Some(&fl), clamps)),
                    },
                    time,
                    to_end: cached.and_then(|(_, _, m)| m.as_ref()).map_or_else(
                        || Arc::new(History::new(&qm, k * w, None, clamps)),
                        |m| m.to_end.clone(),
                    ),
                }),
            )
        } else {
            (left(alpha), None)
        };
        let lu = match &middle {
            Some(m) if fixed => m.stage.lu.clone(),
            _ => Arc::new(pool.linearize(&fe, &qe, alpha, clamps)?.into_stored()),
        };
        let last = Stage { lu, left };
        // Bound lookup cost on irregular meshes with many distinct landings.
        if fixed_charge && cached.is_none() && recorder.templates.len() < 8 {
            recorder
                .templates
                .push((alpha.to_bits(), last.clone(), middle.clone()));
        }
        // Keep the native model evaluation sequence intact.
        if !c.traits().osdi {
            recorder.endpoint = Some((s.end, s.last.clone(), fe, qe));
        }
        Ok(Self {
            start: s.start,
            end: s.end,
            middle,
            last,
            bias: s.stage,
            state: s.last,
        })
    }

    // Drive adds an independent source to the residual RHS at the indicated time.
    fn forward(
        &self,
        x: &mut Vec<f64>,
        scratch: &mut StepWorkspace,
        drive: impl FnMut(f64, &mut [f64]),
    ) {
        let StepWorkspace { work, next, tr } = scratch;
        work.resize(x.len(), 0.);
        next.resize(x.len(), 0.);
        self.forward_into(x, next, work, tr, drive);
        std::mem::swap(x, next);
    }

    fn forward_into(
        &self,
        x: &[f64],
        next: &mut [f64],
        work: &mut [f64],
        tr: &mut Vec<f64>,
        mut drive: impl FnMut(f64, &mut [f64]),
    ) {
        self.last.left.product::<false>(x, next);
        if let Some(m) = &self.middle {
            tr.resize(x.len(), 0.);
            m.stage.left.product::<false>(x, tr);
            drive(self.start, tr);
            drive(m.time, tr);
            m.stage.lu.solve(tr, work);
            m.to_end.product::<true>(tr, next);
        }
        drive(self.end, next);
        self.last.lu.solve(next, work);
    }

    fn reverse_stages(
        &self,
        mut bar: Vec<f64>,
        work: &mut [f64],
        middle_readout: Option<((Node, Node), f64)>,
    ) -> (Vec<f64>, DriveWeights) {
        let mut left = vec![0.; bar.len()];
        let mut tr = Vec::new();
        self.reverse_into(&mut bar, work, middle_readout, &mut left, &mut tr);
        (left, DriveWeights { end: bar, tr })
    }

    fn reverse_into(
        &self,
        bar: &mut [f64],
        work: &mut [f64],
        middle_readout: Option<((Node, Node), f64)>,
        left: &mut [f64],
        tr: &mut Vec<f64>,
    ) {
        self.last.lu.solve_transpose(bar, work);
        left.fill(0.);
        self.last.left.transpose_add(bar, left);
        tr.clear();
        if let Some(m) = &self.middle {
            tr.resize(bar.len(), 0.);
            m.to_end.transpose_add(bar, tr);
            if let Some((probe, weight)) = middle_readout {
                seed_readout(tr, probe, weight);
            }
            m.stage.lu.solve_transpose(tr, work);
            m.stage.left.transpose_add(tr, left);
        }
    }
}

fn axpy(out: &mut [f64], a: f64, x: &[f64]) {
    for (y, &v) in out.iter_mut().zip(x) {
        *y += a * v;
    }
}

// A one-ulp change in an Arnoldi divisor changes the next Krylov vector
// and can be amplified by a high-Q timing adjoint. Recover the rounding
// errors of both squares and their sum before correcting the square root.
fn krylov_hypot(a: f64, b: f64) -> f64 {
    let (x, y) = if a.abs() >= b.abs() {
        (a.abs(), b.abs())
    } else {
        (b.abs(), a.abs())
    };
    if !x.is_finite() || !y.is_finite() {
        return x.hypot(y);
    }
    // Below 2^-27 the smaller term cannot affect rounding.
    if y <= x * 2_f64.powi(-27) {
        return x;
    }
    // Scale both terms exactly so the squared terms and their rounding
    // errors stay in range even for subnormals and near-overflow inputs.
    let scale = if x < 2_f64.powi(-450) {
        2_f64.powi(650)
    } else if x > 2_f64.powi(450) {
        2_f64.powi(-650)
    } else {
        1.
    };
    let (x, y) = (x * scale, y * scale);
    let xx = x * x;
    let yy = y * y;
    let sum = xx + yy;
    let low = ((xx - sum) + yy) + (x.mul_add(x, -xx) + y.mul_add(y, -yy));
    let root = sum.sqrt();
    (root + ((-root).mul_add(root, sum) + low) / (2. * root)) * scale.recip()
}

// Fixed reduction boundaries preserve the accumulation order across pools.
fn fixed_dot(x: &[f64], y: &[f64], workers: usize, parts: &mut Vec<f64>) -> f64 {
    const CHUNK: usize = 8192;
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(v, q)| v * q).sum::<f64>();
    if x.len() <= CHUNK {
        return dot(x, y);
    }
    parts.resize(x.len().div_ceil(CHUNK), 0.);
    crate::linear::parallel(parts, workers.max(1), 1, |i, p| {
        let start = i * CHUNK;
        let end = (start + CHUNK).min(x.len());
        *p = dot(&x[start..end], &y[start..end]);
        Ok(())
    })
    .expect("infallible GMRES dot");
    parts.iter().copied().sum()
}

fn norm(x: &[f64]) -> f64 {
    x.iter().copied().fold(0., krylov_hypot)
}

#[derive(Clone, Copy, Debug)]
pub(super) enum ShootingDirectionStatus {
    Unverified,
    VerifiedLarge,
    CertifiedSmall,
}

impl ShootingDirectionStatus {
    pub(super) fn accurate_step(self) -> bool {
        matches!(self, Self::VerifiedLarge | Self::CertifiedSmall)
    }

    pub(super) fn certified_small(self) -> bool {
        matches!(self, Self::CertifiedSmall)
    }
}

// Reserve a contiguous basis for each restart width, writing only the
// directions actually used. All buffers survive subsequent corrections.
#[derive(Default)]
pub(crate) struct GmresWorkspace {
    x: Vec<f64>,
    residual: Vec<f64>,
    product: Vec<f64>,
    dot_parts: Vec<f64>,
    basis: Vec<f64>,
    columns: Vec<f64>,
    pub(crate) iterations: usize,
    pub(crate) workers: usize,
    rotations: Vec<(f64, f64)>,
    g: Vec<f64>,
}

pub(crate) fn gmres(
    b: &[f64],
    product_roundoff: f64,
    rtol: f64,
    apply: impl FnMut(&[f64], &mut [f64]),
) -> Result<Vec<f64>> {
    let mut workspace = GmresWorkspace::default();
    workspace.solve(b, product_roundoff, rtol, 32, apply)?;
    Ok(workspace.x)
}

// Both GMRES variants use the same incremental QR. Flexible GMRES
// updates x in the preconditioned basis, ordinary GMRES in the Krylov basis.
fn rotate_column(h: &mut [f64], rotations: &[(f64, f64)]) {
    for (i, &(c, s)) in rotations.iter().enumerate() {
        (h[i], h[i + 1]) = (c * h[i] + s * h[i + 1], -s * h[i] + c * h[i + 1]);
    }
}

fn update_solution(
    x: &mut [f64],
    g: &mut [f64],
    columns: &[f64],
    stride: usize,
    basis: &[f64],
    used: usize,
) {
    let n = x.len();
    for j in (0..used).rev() {
        let h = &columns[j * stride..];
        let y = g[j] / h[j];
        axpy(x, y, &basis[j * n..][..n]);
        axpy(&mut g[..j], -y, &h[..j]);
    }
}

// Bound the exact row residual, including the errors left after compensation.
fn shooting_residual_bound(row: &[(usize, f64)], x: &[f64], rhs: f64) -> f64 {
    let (r, scale, _) = crate::linear::compensated_row(row.iter().copied(), x, rhs);
    if !r.is_finite() || !(0.0..=f64::MAX / 4.).contains(&scale) {
        return f64::INFINITY;
    }
    // The absolute sum bounds every rounded product and partial sum by
    // monotonicity. TwoSum is exact. Each low part is at most eps * scale
    // (floor scale at MIN_POSITIVE), with at most one subnormal ulp lost
    // per product remainder. For m <= 2048 the tail stays below 4m * eps *
    // scale. Thus each of the 2m additions into it loses at most another
    // 4m * eps^2 * scale. Round the final sum and all bounds outwards.
    let m = row.len() as f64;
    let u = m * f64::EPSILON;
    let tail = (8. * u * u * scale.max(f64::MIN_POSITIVE)).next_up();
    let underflow = m * f64::from_bits(1);
    (r.abs().next_up() + (tail + underflow).next_up()).next_up()
}

/// Bound the scaled correction for every matrix in the binary64 assembly
/// contract of [GmresWorkspace::verify_shooting_direction]. For a computed
/// approximate right inverse R, `alpha = ||I - A_hat R||_inf < 1` gives
/// `B = ||R||_inf / (1 - alpha) >= ||A_hat^-1||_inf`. If `B delta < 1`,
/// another Neumann bound gives `||A^-1 b||_inf` at most
/// `(||dx||_inf + B ||b - A_hat dx||_inf) / (1 - B delta)`.
/// Round upper bounds up and positive denominators down. Require the
/// resulting bound to be at most one even for a zero computed residual.
fn shooting_correction_bounded(
    a: &Matrix,
    factors: &mut crate::linear::Factorization,
    b: &[f64],
    dx: &[f64],
    product_roundoff: f64,
) -> bool {
    if !crate::determinism_cert::fp_control_word_ok()
        || !product_roundoff.is_finite()
        || product_roundoff < 0.
    {
        return false;
    }
    let n = a.dim();
    let mut unit = vec![0.; n];
    let mut row_e = vec![0.; n];
    let mut row_r = vec![0_f64; n];
    let mut column = Vec::new();
    // A diagonal inverse column costs no solve. Use it for weakly
    // coupled states, including dynamic ones. The threshold only selects
    // R. Include the full defect of each chosen column in the proof.
    let mut diagonal = vec![0.; n];
    if n > 512 {
        for (j, d) in diagonal.iter_mut().enumerate() {
            let reciprocal = 1. / a.get(j, j);
            if reciprocal.is_finite() {
                *d = reciprocal;
            }
        }
    }
    let mut delta = 0_f64;
    for i in 0..n {
        let mut scale = 1.;
        for &(j, v) in a.row(i) {
            scale = (scale + v.abs()).next_up();
            if i != j && (v * diagonal[j]).abs() > 0.25 / n as f64 {
                diagonal[j] = 0.;
            }
        }
        delta = delta.max((product_roundoff.max(f64::EPSILON) * scale).next_up());
    }
    if !delta.is_finite() || diagonal.iter().filter(|&&d| d == 0.).count() > 512 {
        return false;
    }
    // A nonzero reciprocal implies a stored diagonal. Missing entries
    // of these columns have exactly zero defect.
    for i in 0..n {
        row_r[i] = diagonal[i].abs();
        for &(j, v) in a.row(i) {
            if diagonal[j] != 0. {
                let identity = if i == j { 1. } else { 0. };
                let err = (-v).mul_add(diagonal[j], identity).abs().next_up();
                row_e[i] = (row_e[i] + err).next_up();
            }
        }
    }
    for j in 0..n {
        if diagonal[j] != 0. {
            continue;
        }
        unit[j] = 1.;
        let Ok((r, _)) = factors.solve_into(a, &unit, column) else {
            return false;
        };
        for i in 0..n {
            let err = shooting_residual_bound(a.row(i), &r, unit[i]);
            row_e[i] = (row_e[i] + err).next_up();
            row_r[i] = (row_r[i] + r[i].abs()).next_up();
            if !(0.0..0.5).contains(&row_e[i]) || !row_r[i].is_finite() {
                return false;
            }
        }
        unit[j] = 0.;
        column = r;
    }
    let alpha = row_e.into_iter().fold(0., f64::max);
    let inv_norm = row_r.into_iter().fold(0., f64::max);
    if alpha >= 0.5 || !inv_norm.is_finite() {
        return false;
    }
    let residual = (0..n)
        .map(|i| shooting_residual_bound(a.row(i), dx, b[i]))
        .fold(0., f64::max);
    // ||A^-1 (b - A dx)||_inf <= ||R||_inf ||b - A dx||_inf / (1 - alpha).
    let inverse = (inv_norm / (1. - alpha).next_down()).next_up();
    let perturbation = (inverse * delta).next_up();
    if !perturbation.is_finite() || perturbation >= 1. {
        return false;
    }
    let error = (inverse * residual).next_up();
    let peak = dx.iter().map(|d| d.abs()).fold(0., f64::max);
    ((peak + error).next_up() / (1. - perturbation).next_down()).next_up() <= 1.
}

impl GmresWorkspace {
    /// Right-preconditioned GMRES. For a fixed inverse the Krylov unknown
    /// is y and x = M⁻¹y. Only a changing inverse needs the separate Z basis.
    pub(crate) fn solve_flexible(
        &mut self,
        b: &[f64],
        restart: usize,
        varying: bool,
        mut inverse: impl FnMut(&[f64], &mut [f64]),
        mut apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<Vec<f64>> {
        let n = b.len();
        let mut direction = vec![0.; n];
        if !varying {
            let y = self.solve(b, 1e-14, 1e-10, restart, |v, out| {
                inverse(v, &mut direction);
                apply(&direction, out);
            })?;
            inverse(y, &mut direction);
            return Ok(direction);
        }

        let m = restart.min(n);
        let mut z = vec![0.; m * n];
        let mut x = vec![0.; n];
        let mut residual = b.to_vec();
        let target = 1e-10 * norm(b);
        for _ in 0..16 {
            let beta = norm(&residual);
            if !beta.is_finite() {
                return Err(error("non-finite FGMRES residual"));
            }
            if beta <= target {
                return Ok(x);
            }
            self.basis.clear();
            self.basis.extend(residual.iter().map(|v| v / beta));
            self.columns.resize(m * (m + 1), 0.);
            self.rotations.clear();
            self.g.resize(m + 1, 0.);
            self.g[0] = beta;
            for (j, zj) in z.chunks_exact_mut(n).enumerate() {
                inverse(&self.basis[j * n..], zj);
                apply(zj, &mut direction);
                let h = &mut self.columns[j * (m + 1)..][..j + 2];
                h.fill(0.);
                for _ in 0..2 {
                    for (i, q) in self.basis.chunks_exact(n).enumerate() {
                        let a = direction.iter().zip(q).map(|(v, q)| v * q).sum::<f64>();
                        h[i] += a;
                        axpy(&mut direction, -a, q);
                    }
                }
                let next = norm(&direction);
                rotate_column(h, &self.rotations);
                let d = h[j].hypot(next);
                if !d.is_finite() || d == 0. {
                    return Err(error("singular FGMRES system"));
                }
                let (c, s) = (h[j] / d, next / d);
                self.rotations.push((c, s));
                h[j] = d;
                self.g[j + 1] = -s * self.g[j];
                self.g[j] *= c;
                if self.g[j + 1].abs() <= target || j + 1 == m {
                    break;
                }
                self.basis.extend(direction.iter().map(|v| v / next));
            }
            update_solution(
                &mut x,
                &mut self.g,
                &self.columns,
                m + 1,
                &z,
                self.rotations.len(),
            );
            apply(&x, &mut direction);
            residual.copy_from_slice(b);
            axpy(&mut residual, -1., &direction);
        }
        Err(error("FGMRES failed to converge"))
    }

    // Restarted real GMRES with reorthogonalization and incremental Givens QR.
    // The operator overwrites the entire output, including on the fresh
    // product used to check each candidate.
    pub(crate) fn solve(
        &mut self,
        b: &[f64],
        product_roundoff: f64,
        rtol: f64,
        max_restart: usize,
        apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<&mut [f64]> {
        self.solve_with_stall_limit(b, product_roundoff, rtol, max_restart, 0., apply)
    }

    /// Return a Newton direction for smooth or event shooting. A stalled
    /// restart supplies a line-search direction only. A small direction can
    /// establish closure only under the binary64 assembly contract in
    /// [Self::verify_shooting_direction], using the same product_roundoff
    /// allowance as the matrix-free solve.
    pub(super) fn shooting_direction(
        &mut self,
        b: &[f64],
        product_roundoff: f64,
        rtol: f64,
        max_restart: usize,
        stall_rtol: f64,
        mut apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<(&[f64], ShootingDirectionStatus)> {
        if !product_roundoff.is_finite() || product_roundoff < 0. {
            self.x.clear();
            self.x.resize(b.len(), 0.);
            return Ok((&self.x, ShootingDirectionStatus::Unverified));
        }
        self.solve_with_stall_limit(
            b,
            product_roundoff,
            rtol,
            max_restart,
            stall_rtol,
            &mut apply,
        )?;
        self.verify_shooting_direction(b, product_roundoff, rtol, apply)
    }

    /// Assemble `A_hat = fl(I - Phi)` from binary64 `apply(e_j)` columns.
    /// The declared assembly error model bounds the absolute sum of row i
    /// of `A - A_hat` by `max(product_roundoff, f64::EPSILON) *
    /// (1 + sum_j |A_hat[i,j]|)`. The one accounts for subtracting the
    /// identity even if the diagonal cancels. Delta is the largest of
    /// these row bounds. Reject negative or nonfinite allowances.
    /// This contract covers assembly of the sampled map only.
    fn verify_shooting_direction(
        &mut self,
        b: &[f64],
        product_roundoff: f64,
        rtol: f64,
        mut apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<(&[f64], ShootingDirectionStatus)> {
        let target = rtol * norm(b);
        let n = b.len();
        // A nonnormal map can amplify even the rounding hidden in a
        // zero residual. Reapplying the same operator cannot verify it.
        let small = self.x.iter().all(|d| d.abs() <= 1.);
        // Only assemble larger maps for a proposed small correction.
        if n <= 128 || small && (n <= 512 || n <= 2048 && norm(&self.residual) <= target) {
            // A zero right-hand side needs no Arnoldi products.
            self.product.resize(n, 0.);
            let mut a = Matrix::new(n);
            let mut unit = vec![0.; n];
            for j in 0..n {
                unit[j] = 1.;
                apply(&unit, &mut self.product);
                unit[j] = 0.;
                if !crate::linear::all_finite(&self.product) {
                    return Ok((&self.x, ShootingDirectionStatus::Unverified));
                }
                // An exactly empty column of I-Phi is a unit multiplier
                // in the sampled map, even if the drift misses this mode.
                if self.product.iter().all(|&v| v == 0.) {
                    return Err(crate::api::AmsError::FloquetUnresolved(format!(
                        "UNDECIDABLE neutral shooting direction at column {j}"
                    )));
                }
                for (i, &v) in self.product.iter().enumerate() {
                    a.add(i, j, v);
                }
            }
            let mut factors = crate::linear::Factorization::new(&a, &crate::linear::Backend::Auto)?;
            let (mut dx, _) = factors.solve(&a, b)?;
            // The direct solve can also turn a large Krylov estimate into
            // a small candidate. Check the correction the caller would use.
            let candidate = dx.iter().all(|d| d.abs() <= 1.);
            if !crate::linear::all_finite(&dx) || small && !candidate {
                return Ok((&self.x, ShootingDirectionStatus::Unverified));
            }
            let mut residual = vec![0.; n];
            a.compensated_residual(&dx, b, &mut residual);
            if candidate {
                // A correction solve can itself cancel. Refinement improves
                // the candidate but never establishes the forward bound.
                for _ in 0..8 {
                    if residual.iter().all(|&r| r == 0.) {
                        break;
                    }
                    let Ok((delta, _)) = factors.solve(&a, &residual) else {
                        return Ok((&self.x, ShootingDirectionStatus::Unverified));
                    };
                    if dx.iter().zip(&delta).all(|(&x, &d)| x + d == x) {
                        break;
                    }
                    axpy(&mut dx, 1., &delta);
                    if !dx.iter().all(|d| d.abs() <= 1.) {
                        return Ok((&self.x, ShootingDirectionStatus::Unverified));
                    }
                    a.compensated_residual(&dx, b, &mut residual);
                }
            }
            // In a slow mode the small drift can be many digits below
            // the cancelling terms of an algebraic row. Bound the direct
            // product's rounding locally, never by another row's scale.
            let verified = norm(&residual) <= target
                || residual.iter().enumerate().all(|(i, r)| {
                    let row = a.row(i);
                    let terms = row.iter().map(|&(j, v)| (v * dx[j]).abs()).sum::<f64>();
                    let rounding = (row.len() + 1) as f64 * f64::EPSILON * terms;
                    rounding.is_finite() && r.abs() <= rtol * b[i].abs() + rounding
                });
            if verified
                && crate::linear::all_finite(&residual)
                && (!candidate
                    || shooting_correction_bounded(&a, &mut factors, b, &dx, product_roundoff))
            {
                self.x = dx;
                // A verified large direct step still helps backtracking,
                // but cannot certify a small correction.
                let status = if candidate {
                    ShootingDirectionStatus::CertifiedSmall
                } else {
                    ShootingDirectionStatus::VerifiedLarge
                };
                return Ok((&self.x, status));
            }
        }
        Ok((&self.x, ShootingDirectionStatus::Unverified))
    }

    // Only an outer Newton iteration with an independent nonlinear residual
    // check may request an inexact direction. Direct solves pass zero.
    pub(crate) fn solve_with_stall_limit(
        &mut self,
        b: &[f64],
        product_roundoff: f64,
        rtol: f64,
        max_restart: usize,
        stall_rtol: f64,
        mut apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<&mut [f64]> {
        self.iterations = 0;
        let Self {
            iterations,
            workers,
            x,
            residual,
            product,
            dot_parts,
            basis,
            columns,
            rotations,
            g,
        } = self;
        x.clear();
        x.resize(b.len(), 0.);
        residual.clear();
        residual.extend_from_slice(b);
        let rhs_norm = norm(b);
        let target = rtol * rhs_norm;
        // The first residual is b. Each restart already has a freshly
        // computed true residual norm from the preceding cycle.
        let mut beta = rhs_norm;
        for cycle in 0..16 {
            let m = b.len().min(if cycle == 0 { 32 } else { max_restart });
            if !beta.is_finite() || !target.is_finite() {
                return Err(error("non-finite GMRES residual"));
            }
            if beta <= target {
                return Ok(x);
            }
            product.resize(b.len(), 0.);
            let stride = m + 1;
            basis.clear();
            basis.reserve_exact(m * b.len());
            columns.resize(m * stride, 0.);
            rotations.clear();
            rotations.reserve_exact(m);
            g.resize(stride, 0.);
            g[0] = beta;
            // The next basis vector comes from the previous product. Only
            // the active prefix of the basis belongs to this restart.
            let mut divisor = beta;
            for j in 0..m {
                let source = if j == 0 { &*residual } else { &*product };
                basis.extend(source.iter().map(|v| v / divisor));
                *iterations += 1;
                apply(&basis[j * b.len()..], product);
                let h = &mut columns[j * stride..][..j + 2];
                h.fill(0.);
                for _ in 0..2 {
                    for (i, q) in basis.chunks_exact(b.len()).enumerate() {
                        let a = fixed_dot(product, q, *workers, dot_parts);
                        h[i] += a;
                        axpy(product, -a, q);
                    }
                }
                let next = norm(product);
                h[j + 1] = next;
                rotate_column(h, rotations);
                let diag = krylov_hypot(h[j], next);
                if diag == 0. || !diag.is_finite() {
                    return Err(error("singular or non-finite periodic GMRES system"));
                }
                let (c, s) = (h[j] / diag, next / diag);
                rotations.push((c, s));
                h[j] = diag;
                (g[j], g[j + 1]) = (c * g[j], -s * g[j]);
                if g[j + 1].abs() <= target {
                    break;
                }
                divisor = next;
            }
            update_solution(x, g, columns, stride, basis, rotations.len());
            residual.copy_from_slice(b);
            apply(x, product);
            axpy(residual, -1., product);
            // I-Phi loses digits in a slow mode. Its matrix-free residual has
            // absolute roundoff proportional to the propagated state correction.
            let tolerance = target + product_roundoff * norm(x);
            let defect = norm(residual);
            if !tolerance.is_finite() || !defect.is_finite() {
                return Err(error("non-finite periodic GMRES correction or residual"));
            }
            // A nearly singular I-Phi can amplify a correction until the
            // roundoff allowance alone covers the entire right-hand side.
            if tolerance >= rhs_norm && defect > target {
                return Err(error("unresolved near-singular periodic GMRES system"));
            }
            // Cancellation across a stiff link can stall the explicitly
            // recomputed product even when QR predicts convergence. Require
            // a full restart without improvement and a small true residual.
            if defect <= tolerance
                || (cycle > 0 && defect >= beta && defect <= stall_rtol * rhs_norm)
            {
                return Ok(x);
            }
            beta = defect;
        }
        Err(error("periodic GMRES failed to converge"))
    }
}

fn with_native_entry<T>(sim: &Simulator, shoot: impl FnOnce() -> Result<T>) -> Result<T> {
    let image = sim.circuit.native_snapshot();
    let result = shoot();
    let transaction = sim.circuit.native_transaction();
    let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
    sim.circuit.native_restore(&image)?;
    result
}

impl ForcedOrbit {
    /// Require decay before publishing a forced waveform or conversion.
    /// Channel orbits pass through the driven HB guard during construction.
    pub fn require_stable(&self) -> Result<()> {
        if let ForcedSolution::Mesh(mesh) = &self.0 {
            mesh.require_stable()?;
        }
        Ok(())
    }

    /// Shoot from the current strobe, replaying each Newton trial from the same
    /// time and controller state. Factor the accepted fixed-step BE/TR-BDF2 mesh.
    /// The caller retains its original simulator state. For passive
    /// scattering channels, solve at the source time origin using nine
    /// harmonics and HB convergence checks instead of shooting tolerances.
    /// That representation supports samples and time-average PNoise.
    pub fn shoot(sim: &Simulator, config: Shooting) -> Result<Self> {
        Self::shoot_with_harmonics(sim, config, 9)
    }

    /// Channel history is represented by K positive Fourier coefficients.
    pub fn shoot_with_harmonics(sim: &Simulator, config: Shooting, k: usize) -> Result<Self> {
        sim.circuit.reject_bjt_ptf("PSS")?;
        sim.circuit.reject_osdi_delay()?;
        let end = sim.time + config.period;
        if !end.is_finite()
            || end <= sim.time
            || !config.period.recip().is_finite()
            || !config.atol.is_finite()
            || config.atol <= 0.
            || !config.rtol.is_finite()
            || config.rtol < 0.
            || sim.x.is_empty()
            || sim.x.len() != sim.circuit.initial().len()
        {
            return Err(error(
                "invalid shooting period, dimension or closure tolerance",
            ));
        }
        if sim.x.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite forced shooting initial state"));
        }
        if !sim.circuit.channels.is_empty() {
            // A strobe state alone cannot carry a channel's delay history.
            // Retain the spectrum for the signed-sideband noise fold, which
            // also accounts for the channel's correlated thermal emission.
            if sim.time != 0. {
                return Err(error("nport harmonic balance requires a zero start time"));
            }
            if sim.config.method == Method::BackwardEuler {
                sim.circuit.check_channels("shooting")?;
            }
            let tail = sim.circuit.check_channel_drive(config.period.recip(), k)?;
            let (spectrum, iterations) = sim.harmonic_balance_counted(config.period.recip(), k)?;
            let states = spectrum.phase_states();
            return Ok(Self(ForcedSolution::Channels(Box::new(ChannelOrbit {
                circuit: sim.circuit.clone(),
                spectrum,
                tail,
                states,
                period: config.period,
                iterations,
            }))));
        }
        ShootingMesh::shoot(sim, config, end).map(|mesh| Self(ForcedSolution::Mesh(Box::new(mesh))))
    }

    fn mesh(&self) -> Result<&ShootingMesh> {
        match &self.0 {
            ForcedSolution::Mesh(mesh) => Ok(mesh),
            ForcedSolution::Channels(_) => Err(error("this analysis requires a shooting mesh")),
        }
    }
}

impl ShootingMesh {
    fn shoot(sim: &Simulator, config: Shooting, end: f64) -> Result<Self> {
        if !matches!(sim.config.method, Method::BackwardEuler | Method::TrBdf2)
            || !sim.circuit.forced_shooting_memoryless()
            || !sim.circuit.norton_drives.is_empty()
            || !sim.guards.is_empty()
            || sim.circuit.switches.iter().any(|s| s.control.is_some())
            || !sim.circuit.transitions.is_empty()
            || !sim.circuit.drivers.is_empty()
            || sim.config.white_noise_seed.is_some()
            || sim.config.tral.is_some()
            || sim.circuit.tral.is_some()
        {
            return Err(error(
                "forced shooting requires smooth deterministic memoryless BE or TR-BDF2 stages without Norton drives",
            ));
        }
        let intervals = (config.period / sim.config.max_step).ceil();
        let min_bytes = if sim.config.method == Method::TrBdf2 {
            120.
        } else {
            64.
        };
        // Count even a diagonal stage's indices, state, bias and matrix
        // offsets before allocating the first mesh. The replay below then
        // accounts for actual nonzeros and any additional event landings.
        if intervals * (2048. + sim.x.len() as f64 * min_bytes) > MESH_BUDGET as f64 {
            return Err(error("shooting mesh exceeds memory budget"));
        }
        sim.circuit
            .check_periodic_forcing(sim.time, config.period, &sim.x)?;
        with_native_entry(sim, || {
            let direct = Self::shoot_period(sim, config, end, sim.x.clone());
            if direct.is_ok()
                || config.max_newton == 0
                || direct.as_ref().is_err_and(is_fatal_osdi_error)
            {
                return direct;
            }
            let mut bias = sim.circuit.clone();
            if !bias.scale_drive(0.) {
                return direct;
            }
            // A supplied strobe can select one of several periodic branches.
            // Preserve that seed through the usual drive ramp before trying DC.
            let ramp = Self::shoot_ramp(sim, config, end, sim.x.clone());
            if ramp.is_ok()
                || !bias.has_pn_junctions()
                || ramp.as_ref().is_err_and(is_fatal_osdi_error)
            {
                return ramp;
            }
            // Reducing AC alone cannot turn on a cold junction. Its leakage
            // can make I - Phi numerically singular even at very small drive.
            match bias
                .worker_clone()
                .and_then(|c| c.dc(sim.time, &crate::linear::Backend::Sparse))
            {
                Ok(dc) if dc.as_slice() != sim.x.as_ref() => {
                    Self::shoot_ramp(sim, config, end, dc.into())
                }
                Err(e) if is_fatal_osdi_error(&e) => Err(e),
                _ => ramp,
            }
        })
    }

    fn shoot_ramp(sim: &Simulator, config: Shooting, end: f64, seed: Arc<[f64]>) -> Result<Self> {
        let mark = sim.snapshot()?;
        // Carry only a closed initial state between amplitudes. The
        // final solve uses the unmodified forcing and original mark.
        let mut result = None;
        let mut iterations = 0;
        continue_from(seed, "shooting drive", |seed, gain| {
            let mut trial;
            let stage = if gain == 1. {
                sim
            } else {
                trial = sim.replay(&mark)?;
                trial.circuit.scale_drive(gain);
                &trial
            };
            let mut orbit = Self::shoot_period(stage, config, end, seed)?;
            iterations += orbit.newton_iterations;
            let next = orbit.initial.clone();
            if gain == 1. {
                orbit.newton_iterations = iterations;
                result = Some(orbit);
            }
            Ok(next)
        })?;
        result.ok_or_else(|| error("shooting drive continuation did not reach full amplitude"))
    }

    fn shoot_period(sim: &Simulator, config: Shooting, end: f64, seed: Arc<[f64]>) -> Result<Self> {
        let mark = sim.snapshot()?;
        // A period replay and its matrix-free Newton correction accumulate
        // roundoff. Bound relative closure at the correction solve's precision,
        // preserving an explicitly absolute-only test.
        const NEWTON_RTOL: f64 = 1e-10;
        let rtol = if config.rtol > 0. {
            config.rtol.max(NEWTON_RTOL)
        } else {
            0.
        };
        // Use the first replay to bound the absolute tolerance on each
        // component. Its full excursion sets a scale even at a zero crossing.
        // Freeze these floors across Newton corrections and backtracking.
        let record = |initial: Arc<[f64]>, iterations, floors: &mut Vec<f64>| -> Result<Self> {
            if initial.iter().any(|x| !x.is_finite()) {
                return Err(error("non-finite forced shooting trial state"));
            }
            let mut trial = sim.replay(&mark)?;
            trial.circuit.tighten_shooting_stages();
            trial.prepare_forced_shooting(end);
            trial.x = initial.clone();
            let mut steps = Vec::new();
            let mut pencil = None;
            let traits = trial.circuit.traits();
            // A time-invariant device may conservatively declare a nonlinear
            // law even when its tangent is constant along this orbit. For
            // noise, compare both Jacobians at every recorded stage.
            let mut constant = !(traits.smooth_src || traits.osdi);
            let mut recorder = StepRecorder::new();
            let mut bytes = 0u128;
            while trial.time < end {
                let (s, _) = trial.step(end)?;
                if s.stage.iter().chain(s.last.iter()).any(|x| !x.is_finite()) {
                    return Err(error("non-finite forced shooting stage state"));
                }
                steps.push(Step::factor(
                    &trial.circuit,
                    s,
                    &mut recorder,
                    &[],
                    |g, c| {
                        if constant {
                            let reference = pencil.get_or_insert_with(|| ConstantPencil::new(g, c));
                            constant = reference.matches(g, c);
                        }
                    },
                )?);
                let step = steps.last().unwrap();
                let storage = step.storage();
                bytes += storage;
                let remaining = ((end - trial.time) / trial.config.max_step).ceil();
                if bytes > MESH_BUDGET
                    || (constant && bytes as f64 + remaining * storage as f64 > MESH_BUDGET as f64)
                {
                    return Err(error("shooting mesh exceeds memory budget"));
                }
            }
            if floors.is_empty() {
                floors.extend(initial.iter().map(|x| x.abs()));
                for step in &steps {
                    for (peak, x) in floors.iter_mut().zip(step.state.iter()) {
                        *peak = peak.max(x.abs());
                    }
                }
                // At a zero crossing allow the same per-step roundoff as
                // the monodromy product, scaled by the component's peak.
                // Idle branches also inherit cancellation noise from the
                // largest state. Estimate its RMS growth over the replay,
                // retaining a 64-epsilon minimum for short meshes.
                let n = steps.len() as f64;
                let accumulated = 8. * f64::EPSILON * n;
                let largest = floors.iter().copied().fold(0., f64::max);
                let cancellation = (8. * n.sqrt()).max(64.) * f64::EPSILON * largest;
                for peak in floors.iter_mut() {
                    let roundoff = (accumulated * *peak).max(cancellation);
                    let cap = 0.01 * *peak;
                    *peak = if rtol > 0. && (cap > 0. || roundoff > 0.) {
                        config.atol.min(cap).max(roundoff)
                    } else {
                        config.atol
                    };
                }
            }
            let mut closure_error = 0_f64;
            for ((&b, &a), &floor) in trial.x.iter().zip(initial.iter()).zip(floors.iter()) {
                let scale = floor + rtol * a.abs().max(b.abs());
                let mismatch = (b - a).abs() / scale;
                if !scale.is_finite() || !mismatch.is_finite() {
                    return Err(error("non-finite forced shooting endpoint mismatch"));
                }
                closure_error = closure_error.max(mismatch);
            }
            Ok(Self {
                circuit: sim.circuit.clone(),
                constant_pencil: if constant { pencil } else { None },
                workers: sim.config.osdi_workers.clamp(1, 256),
                sampled_band_step: 0.,
                noise_basis: Default::default(),
                mesh_decay: Default::default(),
                pnoise_stability: Default::default(),
                pnoise_validation: Default::default(),
                steps,
                residual_rows: (0..initial.len())
                    .map(|i| sim.circuit.residual_row(Node(i)))
                    .collect(),
                start: sim.time,
                initial,
                period: config.period,
                newton_iterations: iterations,
                closure_error,
            })
        };
        let mut floors = Vec::new();
        let mut orbit = record(seed, 0, &mut floors)?;
        let mut krylov = GmresWorkspace {
            workers: orbit.workers,
            ..Default::default()
        };
        let mut sweep = StepWorkspace::default();
        let mut scale = vec![0.; floors.len()];
        let mut rhs = vec![0.; floors.len()];
        // The first GMRES cycle still uses 32 vectors. A long RC line can
        // have many more slow modes of I - Phi, lost at each short restart.
        // Allow a wider retry, limiting the basis to 32 MiB or the original
        // 32 vectors if those already require more space.
        let restart = ((32 << 20) / std::mem::size_of_val(rhs.as_slice())).clamp(32, 256);
        loop {
            let endpoint = &orbit.steps.last().unwrap().state;
            for (i, (&b, &a)) in endpoint.iter().zip(orbit.initial.iter()).enumerate() {
                scale[i] = floors[i] + rtol * a.abs().max(b.abs());
                rhs[i] = b - a;
            }
            if orbit.closure_error <= 1. {
                orbit.refine_drift(&sim.circuit, &mut rhs, &mut sweep)?;
                if rhs.len() > 128
                    && sim.circuit.rc_correction_bounded(
                        config.period,
                        orbit.steps[0].end - orbit.start,
                        &rhs,
                        &floors,
                    )
                {
                    return Ok(orbit);
                }
            }
            // At an exact repeat, use the tightest coordinate tolerance
            // throughout. Otherwise a clamped OSDI capacitance can amplify
            // the voltage/current scale ratio by C/h in the sampled map.
            if sim.circuit.traits().osdi && rhs.iter().all(|&v| v == 0.) {
                let tightest = scale.iter().copied().fold(f64::INFINITY, f64::min);
                scale.fill(tightest);
            }
            for (v, s) in rhs.iter_mut().zip(&scale) {
                *v /= s;
            }
            // A stiff link can lose digits on a fresh tangent product.
            // A stalled direction must reduce the nonlinear mismatch and
            // can never by itself establish closure.
            let apply = |v: &[f64], out: &mut [f64]| {
                for ((x, v), s) in out.iter_mut().zip(v).zip(&scale) {
                    *x = v * s;
                }
                orbit.product_into(out, false, &mut sweep);
                for ((p, &v), s) in out.iter_mut().zip(v).zip(&scale) {
                    *p = v - *p / s;
                }
                // For a constant BE pencil, a weak physical leakage
                // can disappear in v - Phi(v). Accumulate the step
                // differences directly before declaring a neutral mode.
                if out.iter().all(|&d| d == 0.) {
                    if let Some(pencil) = &orbit.constant_pencil {
                        if orbit.steps.iter().all(|s| s.middle.is_none()) {
                            orbit.be_defect(pencil, v, &scale, out, &mut sweep);
                        }
                    }
                }
            };
            let (dx, status) = krylov.shooting_direction(
                &rhs,
                8. * f64::EPSILON * orbit.steps.len() as f64,
                NEWTON_RTOL,
                restart,
                1e-5,
                apply,
            )?;
            // A homogeneous linear circuit has an exact zero equilibrium
            // even if a marginal mode prevents proving uniqueness. Check
            // the forcing and every stage independently of the endpoint
            // subtraction. Stability still belongs to the Floquet analysis.
            if !status.certified_small()
                && rhs.iter().all(|&v| v == 0.)
                && orbit.initial.iter().all(|&v| v == 0.)
                && sim.circuit.is_purely_linear_for_lu_reuse()
                && sim.circuit.autonomous_after(orbit.start)
                && !sim.circuit.has_current_drive()
                && orbit
                    .steps
                    .iter()
                    .all(|step| step.bias.iter().chain(step.state.iter()).all(|&v| v == 0.))
            {
                let mut flow = FlowScratch::default();
                sim.circuit
                    .flow_into(orbit.start, &orbit.initial, &mut flow)?;
                if flow.r.iter().all(|&v| v == 0.) {
                    return Ok(orbit);
                }
            }
            // Slow modes have arbitrarily small endpoint drift far from the
            // fixed point. Check the scaled state correction on every trial.
            if status.certified_small() && orbit.closure_error <= 1. {
                // Near a zero crossing a small correction to a DC-biased
                // inductor current can become the entire voltage swing a
                // quarter cycle later. Test the propagated correction at
                // each output sample in that sample's own units.
                for ((v, d), s) in rhs.iter_mut().zip(dx.iter()).zip(&scale) {
                    *v = d * s;
                }
                if orbit.steps.iter().all(|step| {
                    step.forward(&mut rhs, &mut sweep, |_, _| {});
                    rhs.iter()
                        .zip(step.state.iter())
                        .zip(&floors)
                        .all(|((d, x), floor)| d.abs() <= floor + rtol * x.abs())
                }) {
                    return Ok(orbit);
                }
            }
            if orbit.newton_iterations == config.max_newton {
                return Err(error(format!("forced shooting did not close after {} Newton iterations (scaled residual {:e})",
                    orbit.newton_iterations, orbit.closure_error)));
            }
            // Keep the Newton row weights fixed during backtracking. Reweighting
            // could reward an overshoot into saturation just for increasing |x|.
            // Near closure the next correction still tests slow modes below
            // the endpoint roundoff floor.
            let improves = |next: &Self| {
                status.accurate_step() && next.closure_error <= 1.
                    || next
                        .steps
                        .last()
                        .unwrap()
                        .state
                        .iter()
                        .zip(next.initial.iter())
                        .zip(&scale)
                        .all(|((&b, &a), s)| (b - a).abs() / s < orbit.closure_error)
            };
            let mut damping = 1.;
            let mut junction_limit = 1.;
            orbit = loop {
                let initial: Arc<[f64]> = orbit
                    .initial
                    .iter()
                    .zip(dx.iter())
                    .zip(&scale)
                    .map(|((&a, &d), &s)| a + damping * d * s)
                    .collect();
                // Try the full correction first. If it fails, bound the
                // entire direction by the most restrictive PN junction
                // before spending the remaining trials on bisection.
                if damping == 1. {
                    junction_limit = sim.circuit.junction_damping(&orbit.initial, &initial);
                }
                let candidate = match record(initial, orbit.newton_iterations + 1, &mut floors) {
                    Ok(next)
                        if damping == junction_limit
                            && sim.circuit.has_pn_junctions()
                            && !improves(&next) =>
                    {
                        // One period of relaxation can settle fast collector
                        // voltages while retaining a slow capacitor correction.
                        // Replay from the original mark with the same weights.
                        let seed = next.steps.last().unwrap().state.clone();
                        drop(next);
                        record(seed, orbit.newton_iterations + 1, &mut floors)
                    }
                    other => other,
                };
                let exhausted = damping <= junction_limit / 128.;
                match candidate {
                    Ok(next) if improves(&next) => break next,
                    Err(e) if is_fatal_osdi_error(&e) || exhausted => return Err(e),
                    Ok(_) if exhausted => {
                        return Err(error(
                            "shooting Newton line search did not reduce endpoint mismatch",
                        ))
                    }
                    _ => (),
                }
                damping = (damping * 0.5).min(junction_limit);
            };
        }
    }

    // (G + C/h)(x_old - x_new) = G x_old. Summing these increments
    // retains a sub-ulp loss without perturbing the sampled Floquet map.
    // A genuinely neutral column has G x_old = 0 at every step.
    fn be_defect(
        &self,
        pencil: &ConstantPencil,
        v: &[f64],
        scale: &[f64],
        out: &mut [f64],
        scratch: &mut StepWorkspace,
    ) {
        let StepWorkspace { work, next, tr } = scratch;
        tr.clear();
        tr.extend(v.iter().zip(scale).map(|(x, s)| x * s));
        for step in &self.steps {
            next.clear();
            next.extend(pencil.g.product_rows(tr));
            step.last.lu.solve(next, work);
            axpy(out, 1., next);
            axpy(tr, -1., next);
        }
        for (d, s) in out.iter_mut().zip(scale) {
            *d /= s;
        }
    }

    /// Recover sub-ulp charge drift from the accepted stages' current integral.
    /// A tiny endpoint subtraction error is otherwise amplified by (I-Phi)^-1
    /// for a long time constant. Use the same quadrature as the discrete stages.
    fn refine_drift(
        &self,
        c: &crate::Circuit,
        drift: &mut [f64],
        sweep: &mut StepWorkspace,
    ) -> Result<()> {
        if !(0..drift.len()).any(|i| c.differential(i)) {
            return Ok(());
        }
        let mut dq = vec![0.; drift.len()];
        let mut left = FlowScratch::default();
        let mut right = FlowScratch::default();
        c.flow_into(self.start, &self.initial, &mut left)?;
        for s in &self.steps {
            let h = s.end - s.start;
            c.flow_into(s.end, &s.state, &mut right)?;
            if let Some(m) = &s.middle {
                let w = 0.5 / (2. - GAMMA);
                axpy(&mut dq, -h * w, &left.r);
                c.flow_into(m.time, &s.bias, &mut left)?;
                axpy(&mut dq, -h * w, &left.r);
                axpy(&mut dq, -h * (1. - 2. * w), &right.r);
            } else {
                axpy(&mut dq, -h, &right.r);
            }
            std::mem::swap(&mut left, &mut right);
        }
        let last = self.steps.last().unwrap();
        let alpha = if last.middle.is_some() {
            2. / GAMMA
        } else {
            1.
        } / (last.end - last.start);
        let start_q = c.charges_at(self.start, &self.initial)?;
        let end_q = c.charges_at(last.end, &last.state)?;
        for (i, x) in dq.iter_mut().enumerate() {
            *x = if c.differential(i) {
                alpha * (*x - (end_q[i] - start_q[i]))
            } else {
                0.
            };
        }
        // The last stage maps the charge defect to a consistent state update,
        // including the algebraic voltages and currents dependent on that charge.
        last.last.lu.solve(&mut dq, &mut left.r);
        // The integrated defect is needed for modes near +1. A fast
        // feedback loop instead forgets earlier stage roundoff, which
        // the last LU alone can turn into a large idle branch current.
        // Keep the measured endpoint drift intact and propagate only
        // the defect: (I-Phi)^-1 Phi = (I-Phi)^-1 - I retains the
        // full slow-mode amplification without the direct feedthrough.
        // In a varying pencil with coupled windings the defect also
        // contains the integrated loop flux. Preserve its direct correction
        // so a dissipative period cannot mask a flux constraint error.
        if self.constant_pencil.is_some() || !(0..dq.len()).any(|i| c.has_mutual_flux(i)) {
            self.product_into(&mut dq, false, sweep);
        }
        axpy(drift, 1., &dq);
        Ok(())
    }

    fn product_into(&self, x: &mut [f64], transpose: bool, scratch: &mut StepWorkspace) {
        apply_steps(&self.steps, x, transpose, scratch);
    }

    fn products(&self) -> impl FnMut(&[f64], bool) -> Vec<f64> + '_ {
        let mut scratch = StepWorkspace::default();
        move |v, transpose| {
            let mut x = v.to_vec();
            self.product_into(&mut x, transpose, &mut scratch);
            x
        }
    }

    fn leading(&self, workers: usize) -> Result<crate::floquet::Spectrum> {
        shooting_spectrum(self.initial.len(), workers, || self.products())
    }
}

fn apply_steps(steps: &[Step], x: &mut [f64], transpose: bool, scratch: &mut StepWorkspace) {
    let Some(first) = steps.first() else {
        return;
    };
    // Alternate the caller's slice and scratch. A complex product carries
    // both quadratures through each hot factor before moving to the next.
    let n = first.state.len();
    let StepWorkspace { work, next, tr } = scratch;
    work.resize(n, 0.);
    next.resize(x.len(), 0.);
    let (mut src, mut dst) = (&mut *x, next.as_mut_slice());
    if transpose {
        for step in steps.iter().rev() {
            for (bar, left) in src.chunks_mut(n).zip(dst.chunks_mut(n)) {
                step.reverse_into(bar, work, None, left, tr);
            }
            std::mem::swap(&mut src, &mut dst);
        }
    } else {
        for step in steps {
            for (v, out) in src.chunks(n).zip(dst.chunks_mut(n)) {
                step.forward_into(v, out, work, tr, |_, _| {});
            }
            std::mem::swap(&mut src, &mut dst);
        }
    }
    if steps.len() % 2 == 1 {
        dst.copy_from_slice(src);
    }
}

impl ShootingMesh {
    // Solve (exp(i*w*T) I - Phi) on packed real and imaginary components.
    // The transposed variant uses a bilinear complex output functional.
    fn boundary(&self, hz: f64, rhs: &[f64], transpose: bool) -> Result<Vec<f64>> {
        let z = phase(hz, self.period);
        if !z.is_finite() || rhs.len() != 2 * self.initial.len() {
            return Err(error("invalid forced shooting boundary phase or dimension"));
        }
        // A slow mode loses digits in z*x - Phi*x, as in shooting Newton.
        let roundoff = if transpose {
            0.
        } else {
            8. * f64::EPSILON * self.steps.len() as f64
        };
        let mut sweep = StepWorkspace::default();
        let mut krylov = GmresWorkspace::default();
        // Scale branch currents separately from voltages. Use the geometric
        // mean of unit scaling and the Newton tolerance ratio to avoid
        // over-weighting a quiet algebraic branch. Dual coordinates invert D.
        let [_, amp, volt] = self.circuit.newton_tolerances();
        let branch = (amp / volt).sqrt().clamp(1e-6, 1e6);
        let scales: Vec<_> = (0..self.initial.len())
            .map(|i| {
                if !self.circuit.source_branch(i) {
                    1.
                } else if transpose {
                    branch.recip()
                } else {
                    branch
                }
            })
            .collect();
        let diagonal = || scales.iter().copied().cycle();
        let scaled: Vec<_> = rhs.iter().zip(diagonal()).map(|(&v, d)| v / d).collect();
        krylov.solve(&scaled, roundoff, 1e-12, 32, |v, out| {
            let (r, i) = v.split_at(self.initial.len());
            for ((x, &v), d) in out.iter_mut().zip(v).zip(diagonal()) {
                *x = v * d;
            }
            self.product_into(out, transpose, &mut sweep);
            let (real, imag) = out.split_at_mut(r.len());
            for k in 0..r.len() {
                real[k] = z.re * r[k] - z.im * i[k] - real[k] / scales[k];
                imag[k] = z.im * r[k] + z.re * i[k] - imag[k] / scales[k];
            }
        })?;
        for (x, d) in krylov.x.iter_mut().zip(diagonal()) {
            *x *= d;
            if !x.is_finite() {
                return Err(error("non-finite forced shooting boundary correction"));
            }
        }
        Ok(krylov.x)
    }
}

/// Shooting controls for a free-running oscillator, seeded near a rising crossing.
#[derive(Clone, Copy, Debug)]
pub struct AutonomousShooting {
    /// Initial period estimate and componentwise endpoint closure tolerances.
    /// Shooting searches between half and twice this estimate on both meshes.
    pub shooting: Shooting,
    pub probe: Node,
    /// Probe value defining the phase section, at least 10% of the swing from either extreme.
    pub v_cross: f64,
    /// Smallest physical peak-to-peak probe swing accepted on either mesh.
    pub min_swing: f64,
    /// Number of equal phase intervals on the coarse mesh.
    pub intervals: usize,
    /// Relative frequency and swing-normalized probe waveform agreement at common nodes.
    pub mesh_rtol: f64,
}

impl AutonomousShooting {
    // Keep the search local to the requested fundamental. Recentering on each
    // Newton iterate (or on the HB seed) would allow drift to zero or a multiple.
    fn check_period(self, start: f64, period: f64) -> Result<()> {
        let estimate = self.shooting.period;
        let (lower, upper) = (0.5 * estimate, 2. * estimate);
        if !(lower > 0. && upper.is_finite()) {
            return Err(error(format!(
                "invalid autonomous shooting period estimate {estimate:e} s, expected a positive finite estimate with representable period bounds"
            )));
        }
        if !(lower..=upper).contains(&period) {
            return Err(error(format!(
                "autonomous trial period {period:e} s outside bounds [{lower:e}, {upper:e}] s, check the initial period estimate"
            )));
        }
        let end = start + period;
        if !start.is_finite() || !end.is_finite() || end <= start {
            return Err(error(format!(
                "autonomous shooting period {period:e} s must advance start time {start:e} s to a finite endpoint"
            )));
        }
        // Reject an unresolvable mesh before replay, even if its first steps
        // near t=0 would succeed. Rounding can also vary at interior nodes.
        let n = self.intervals;
        interval_end(start, start, period, 1, n)?;
        let last = start + period * ((n - 1) as f64 / n as f64);
        interval_end(start, last, period, n, n)?;
        Ok(())
    }
}

/// A verified free-running orbit on the refined mesh.
pub struct AutonomousOrbit {
    /// Rising crossings of the probe section in one complete circuit orbit.
    pub crossings: usize,
    /// Number of repetitions of the probe waveform per circuit orbit.
    pub probe_harmonic: usize,
    pub period: f64,
    pub coarse_period: f64,
    // Retain just the closed N-grid seam for an independent PPV replay.
    pub(crate) coarse_initial: Arc<[f64]>,
    pub newton_iterations: usize,
    /// Largest componentwise scaled closure residual on the final replay.
    pub closure_error: f64,
    samples: Vec<(f64, Arc<[f64]>)>,
    fine: Shot,
    damping: f64,
    weights: std::sync::OnceLock<Result<PhaseWeights>>,
    workers: usize,
    phase_bands: std::sync::OnceLock<shooting_noise::PhaseBands>,
    probe: Node,
    circuit: crate::Circuit,
}

struct PhaseWeights {
    stages: Vec<DriveWeights>,
    normalization_error: f64,
    transverse_radius: f64,
}

struct Shot {
    initial: Arc<[f64]>,
    period: f64,
    steps: Vec<Step>,
    // T * dPhi/dT with the initial state and normalized mesh held fixed.
    period_column: Vec<f64>,
    scale: Vec<f64>,
    residual: Vec<f64>,
    error: f64,
}

fn check_finite(values: &[f64], what: &str, period: f64) -> Result<()> {
    if let Some(i) = values.iter().position(|x| !x.is_finite()) {
        return Err(error(format!(
            "non-finite autonomous shooting {what} at component {i} (period {period:e} s)"
        )));
    }
    Ok(())
}

// A non-finite scale can turn a large mismatch into zero, and f64::max
// discards NaNs. Check each component before reducing the residual.
fn scaled_difference(x: f64, y: f64, tol: Shooting, i: usize) -> Result<(f64, f64)> {
    let scale = tol.atol + tol.rtol * x.abs().max(y.abs());
    let residual = (y - x) / scale;
    if !scale.is_finite() || !residual.is_finite() {
        return Err(error(format!(
            "non-finite autonomous shooting scale or residual at component {i}, check state and closure tolerances"
        )));
    }
    Ok((scale, residual))
}

fn scaled_mismatch(a: &[f64], b: &[f64], tol: Shooting) -> Result<f64> {
    let mut peak = 0_f64;
    for (i, (&x, &y)) in a.iter().zip(b).enumerate() {
        let (_, residual) = scaled_difference(x, y, tol, i)?;
        peak = peak.max(residual.abs());
    }
    Ok(peak)
}

// Check the stage time and derivative weight before calling the integrator.
fn interval_end(start: f64, left: f64, period: f64, m: usize, intervals: usize) -> Result<f64> {
    let end = start + period * (m as f64 / intervals as f64);
    let h = end - left;
    let middle = left + GAMMA * h;
    if !(left < middle && middle < end && (2. / (GAMMA * h)).is_finite()) {
        return Err(error(format!(
            "unresolved autonomous shooting period {period:e} s at TR-BDF2 interval {m}/{intervals} (start {start:e} s), check the period or use fewer intervals"
        )));
    }
    Ok(end)
}

// Every trial, including the independent verification, follows exactly these nodes.
fn march(
    sim: &mut Simulator,
    initial: Arc<[f64]>,
    period: f64,
    intervals: usize,
    mut visit: impl FnMut(&Simulator, DenseStep) -> Result<()>,
) -> Result<()> {
    let start = sim.time;
    sim.x = initial;
    sim.config.adaptive = false;
    for m in 1..=intervals {
        let end = interval_end(start, sim.time, period, m, intervals)?;
        // Autonomous shooting prescribes its own mesh on an isolated replay.
        // Its limit is the actual interval between successive mesh nodes.
        sim.config.max_step = end - sim.time;
        let step = sim.fixed_mesh_step(end)?;
        check_finite(&step.stage, "TR-BDF2 stage state", period)?;
        check_finite(&step.last, "endpoint state", period)?;
        visit(sim, step)?;
    }
    Ok(())
}

impl Shot {
    fn record(
        sim: &mut Simulator,
        initial: Arc<[f64]>,
        period: f64,
        cfg: AutonomousShooting,
    ) -> Result<Self> {
        check_finite(&initial, "trial state", period)?;
        let n = initial.len();
        let mut work = StepWorkspace::default();
        let mut column = vec![0.; n];
        let mut steps = Vec::with_capacity(cfg.intervals.min(4096));
        let mut bytes = 0;
        let mut q0 = sim.circuit.charges_at(sim.time, &initial)?;
        let mut recorder = StepRecorder::new();
        march(sim, initial.clone(), period, cfg.intervals, |sim, dense| {
            let tm = dense.time_at(GAMMA);
            let qm = sim.circuit.charges_at(tm, &dense.stage)?;
            let qe = sim.circuit.charges_at(dense.end, &dense.last)?;
            let step = Step::factor(&sim.circuit, dense, &mut recorder, &[], |_, _| {})?;
            bytes += step.storage();
            if bytes > MESH_BUDGET {
                return Err(error("autonomous shooting mesh exceeds memory budget"));
            }
            // k = 2/(gamma*h), so T*dk/dT = -k. Differentiating the
            // two implicit residuals adds k*(qm-q0) and k*(qe-qhist)
            // to the respective tangent RHS, including nonlinear storage.
            let k = 2. / (GAMMA * (step.end - step.start));
            let w = 1. / (GAMMA * (2. - GAMMA));
            step.forward(&mut column, &mut work, |time, rhs| {
                if time == tm {
                    for i in 0..n {
                        rhs[i] += k * (qm[i] - q0[i]);
                    }
                } else if time == step.end {
                    for i in 0..n {
                        rhs[i] += k * ((qe[i] - q0[i]) - w * (qm[i] - q0[i]));
                    }
                }
            });
            check_finite(&column, "period sensitivity", period)?;
            q0 = qe;
            steps.push(step);
            Ok(())
        })?;
        let tol = cfg.shooting;
        let mut scale = Vec::with_capacity(n);
        let mut residual = Vec::with_capacity(n + 1);
        for (i, (&x, &y)) in initial.iter().zip(sim.x.iter()).enumerate() {
            let (s, r) = scaled_difference(x, y, tol, i)?;
            scale.push(s);
            residual.push(r);
        }
        let p = cfg.probe.0;
        let phase = (cfg.v_cross - initial[p]) / scale[p];
        if !phase.is_finite() {
            return Err(error(format!(
                "non-finite autonomous shooting phase residual at probe {p}"
            )));
        }
        residual.push(phase);
        let error = residual.iter().fold(0_f64, |a, x| a.max(x.abs()));
        Ok(Self {
            initial,
            period,
            steps,
            period_column: column,
            scale,
            residual,
            error,
        })
    }

    fn solve(
        cfg: AutonomousShooting,
        crossings: usize,
        seed: Arc<[f64]>,
        period: f64,
        open: &mut bool,
        mut record: impl FnMut(Arc<[f64]>, f64) -> Result<Self>,
    ) -> Result<(Self, usize, f64)> {
        let tol = cfg.shooting;
        let mut shot = record(seed, period)?;
        let mut krylov = GmresWorkspace::default();
        let mut sweep = StepWorkspace::default();
        for iter in 0..=tol.max_newton {
            let p = cfg.probe.0;
            *open = shot.error > 1.;
            let closed = shot.error <= 1. && shot.initial[p] == cfg.v_cross;
            let dx = shot.correction(p, &mut krylov, &mut sweep)?;
            // Even a small endpoint mismatch can require a large correction
            // in a slow amplitude mode. Verify the section on a settled state.
            if closed && dx.iter().zip(&shot.scale).all(|(d, s)| d.abs() <= *s) {
                let swing = shot.verify_section(cfg, crossings)?;
                if (dx[shot.initial.len()] / shot.period).abs() <= tol.rtol + tol.atol / swing {
                    return Ok((shot, iter, swing));
                }
            }
            if iter == tol.max_newton {
                break;
            }
            let mut damping = 1.;
            shot = loop {
                let mut x = shot.initial.to_vec();
                axpy(&mut x, damping, dx);
                if damping == 1. {
                    x[p] = cfg.v_cross;
                }
                let trial = record(x.into(), shot.period + damping * dx[shot.initial.len()]);
                if trial.as_ref().is_err_and(is_fatal_osdi_error) {
                    return Err(trial.err().unwrap());
                }
                if trial
                    .as_ref()
                    .is_ok_and(|next| next.error < shot.error || next.error <= 1.)
                {
                    break trial?;
                }
                if damping <= 1. / 128. {
                    trial?;
                    return Err(error("autonomous Newton line search failed"));
                }
                damping *= 0.5;
            };
        }
        Err(error(format!(
            "autonomous shooting did not close (scaled residual {:e})",
            shot.error
        )))
    }

    fn period_sensitivity_scale(&self, scale: &[f64]) -> Result<f64> {
        // Balance the period unknown in units of fractional period change.
        let mut sensitivity = 0_f64;
        for (i, (c, s)) in self.period_column.iter().zip(scale).enumerate() {
            let scaled = (c / s).abs();
            if !scaled.is_finite() {
                return Err(error(format!(
                    "non-finite autonomous shooting scaled period sensitivity at component {i}"
                )));
            }
            sensitivity = sensitivity.max(scaled);
        }
        if sensitivity == 0. {
            return Err(error(
                "autonomous shooting lost period sensitivity (DC collapse)",
            ));
        }
        Ok(sensitivity)
    }

    fn correction<'a>(
        &self,
        p: usize,
        krylov: &'a mut GmresWorkspace,
        sweep: &mut StepWorkspace,
    ) -> Result<&'a [f64]> {
        let n = self.initial.len();
        let sensitivity = self.period_sensitivity_scale(&self.scale)?;
        let dx = krylov.solve(
            &self.residual,
            8. * f64::EPSILON * self.steps.len() as f64,
            1e-10,
            32,
            |v, out| {
                let tangent = &mut out[..n];
                for ((t, s), x) in tangent.iter_mut().zip(&self.scale).zip(v) {
                    *t = s * x;
                }
                apply_steps(&self.steps, tangent, false, sweep);
                for i in 0..n {
                    tangent[i] = v[i]
                        - (tangent[i] + self.period_column[i] * (v[n] / sensitivity))
                            / self.scale[i];
                }
                out[n] = v[p];
            },
        )?;
        for (x, s) in dx.iter_mut().zip(&self.scale) {
            *x *= s;
        }
        check_finite(&dx[..n], "Newton state correction", self.period)?;
        dx[n] *= self.period / sensitivity;
        if !dx[n].is_finite() {
            return Err(error(format!(
                "non-finite autonomous shooting Newton period correction (period {:e} s, sensitivity {sensitivity:e})",
                self.period
            )));
        }
        Ok(dx)
    }

    fn check_transverse_stability(&self, probe: Node, damping: f64) -> Result<f64> {
        // Differentiate the return map on x[probe] = v_cross. Adjusting the
        // period by -T * column[probe] / period_column[probe] returns each
        // perturbation to the section and removes the neutral phase direction.
        let n = self.initial.len();
        let p = probe.0;
        let speed = self.period_column[p];
        if speed == 0. || !speed.is_finite() {
            return Err(error(
                "singular phase section in transverse Floquet analysis",
            ));
        }
        if n == 1 {
            return Ok(0.);
        }
        let mut work = StepWorkspace::default();
        let mut column = vec![0.; n];
        // Arnoldi mixes voltages and ddt states that can differ by a factor
        // of omega. Apply D^-1 P D with the same component scales as the
        // shooting correction. A full projection already uses unmixed axes.
        const KRYLOV: usize = 24;
        let scale = |i: usize| if n - 1 > KRYLOV { self.scale[i] } else { 1. };
        let section = || (0..n).filter(|&i| i != p);
        let values = crate::floquet::projected_values(n - 1, n - 1, KRYLOV, |v| {
            column[p] = 0.;
            for (i, &x) in section().zip(v) {
                column[i] = x * scale(i);
            }
            apply_steps(&self.steps, &mut column, false, &mut work);
            let dt = column[p] / speed;
            Ok(section()
                .map(|i| (-dt).mul_add(self.period_column[i], column[i]) / scale(i))
                .collect())
        })
        .map_err(|e| error(e.to_string()))?;
        let tol = 8. * f64::EPSILON * self.steps.len() as f64;
        if values
            .iter()
            .any(|mu| !mu.is_finite() || mu.abs() >= 1. - tol)
        {
            return Err(error("autonomous shooting requires a stable cycle with all transverse Floquet multipliers inside the unit circle"));
        }
        let radius = values.iter().map(|mu| mu.abs()).fold(0., f64::max);
        if radius >= 1. - damping {
            return Err(crate::api::AmsError::FloquetUnresolved(format!(
                "autonomous transverse Floquet stability unresolved: mesh damping {damping:e} can hide growth at radius {radius:e}, reduce the .tran maximum step"
            )));
        }
        Ok(radius)
    }

    fn phase_adjoint(&self, probe: Node) -> Result<Vec<f64>> {
        let result = self.scaled_phase_adjoint(probe, &self.scale);
        if !matches!(&result, Err(crate::api::AmsError::ProtocolViolation(s))
            if s == "periodic GMRES failed to converge")
        {
            return result;
        }
        // At the phase crossing the closure tolerance can assign nearly
        // equal scales to volts and amperes. Retry with full-cycle swings
        // to balance the transpose, keeping the same true-residual test.
        let mut scale = self.scale.clone();
        for step in &self.steps {
            for ((s, x), x0) in scale
                .iter_mut()
                .zip(step.state.iter())
                .zip(self.initial.iter())
            {
                *s = s.max((x - x0).abs());
            }
        }
        self.scaled_phase_adjoint(probe, &scale)
    }

    // Transpose the same equilibrated border used by correction. With D =
    // diag(scale) and a = sensitivity, the upper block is D(I-Phi^T)D^-1,
    // and the bottom row is -period_column^T D^-1/a. Undo the scaling
    // so p0^T period_column / T = 1 in physical units.
    fn scaled_phase_adjoint(&self, probe: Node, scale: &[f64]) -> Result<Vec<f64>> {
        let n = self.initial.len();
        let a = self.period_sensitivity_scale(scale)?;
        let mut rhs = vec![0.; n + 1];
        rhs[n] = -1.;
        let mut sweep = StepWorkspace::default();
        let z = gmres(
            &rhs,
            8. * f64::EPSILON * self.steps.len() as f64,
            1e-10,
            |v, out| {
                let bar = &mut out[..n];
                for ((b, x), s) in bar.iter_mut().zip(v).zip(scale) {
                    *b = x / s;
                }
                let border = -self
                    .period_column
                    .iter()
                    .zip(bar.iter())
                    .map(|(col, x)| (col / a) * x)
                    .sum::<f64>();
                apply_steps(&self.steps, bar, true, &mut sweep);
                for i in 0..n {
                    bar[i] = v[i] - scale[i] * bar[i];
                }
                bar[probe.0] += v[n];
                out[n] = border;
            },
        )?;
        Ok(z.iter()
            .zip(scale)
            .map(|(v, s)| (v / s) * (self.period / a))
            .collect())
    }

    fn phase_stages(&self, probe: Node) -> Result<(Vec<DriveWeights>, f64)> {
        let mut bar = self.phase_adjoint(probe)?;
        let normalization = bar
            .iter()
            .zip(&self.period_column)
            .map(|(p, d)| p * d)
            .sum::<f64>()
            / self.period;
        if !normalization.is_finite() || (normalization - 1.).abs() > 1e-6 {
            return Err(error("unresolved shooting phase normalization"));
        }
        let mut work = vec![0.; bar.len()];
        let mut weights = Vec::with_capacity(self.steps.len());
        let mut normalization_error = 0_f64;
        let n = self.steps.len();
        let h = self.period / n as f64;
        for (i, step) in self.steps.iter().enumerate().rev() {
            let (left, w) = step.reverse_stages(bar, &mut work, None);
            let x = |k: usize| match k % n {
                0 => &self.initial,
                j => &self.steps[j - 1].state,
            };
            let norm = left
                .iter()
                .enumerate()
                .map(|(j, p)| {
                    let dx = 8. * (x(i + 1)[j] - x(i + n - 1)[j]) - (x(i + 2)[j] - x(i + n - 2)[j]);
                    p * (dx / (12. * h))
                })
                .sum::<f64>();
            if !norm.is_finite() {
                return Err(error("non-finite shooting phase normalization"));
            }
            normalization_error = normalization_error.max((norm - 1.).abs());
            weights.push(w);
            bar = left;
        }
        Ok((weights, normalization_error))
    }

    fn device_diffusion(&self, circuit: &crate::Circuit, weights: &[DriveWeights]) -> Result<f64> {
        let mut current = vec![0.; self.initial.len()];
        let mut variance = 0.;
        for (step, weights) in self.steps.iter().rev().zip(weights) {
            current.copy_from_slice(&weights.end);
            axpy(&mut current, 2., &weights.tr);
            let t = step.middle.as_ref().expect("autonomous TR-BDF2 stage").time;
            let power = circuit.phase_noise_power(t, &step.bias, &current)?;
            // reverse already integrated a constant current through both stages.
            variance += power / (2. * (step.end - step.start));
        }
        let c = variance / self.period;
        if !c.is_finite() {
            return Err(error("non-finite phase diffusion"));
        }
        Ok(c)
    }

    fn interpolate(&self, m: usize, u: f64, i: usize) -> f64 {
        let left = if m == 0 {
            &self.initial
        } else {
            &self.steps[m - 1].state
        };
        let step = &self.steps[m];
        crate::Quadratic::through(left[i], step.bias[i], step.state[i], GAMMA).at(u)
    }

    // Interpolate every state at the same section hit. Allow for mesh error
    // relative to each component's excursion, even if it crosses near zero.
    fn returns_at(&self, m: usize, u: f64, mesh_rtol: f64) -> bool {
        self.initial.iter().enumerate().all(|(i, &x)| {
            let y = self.interpolate(m, u, i);
            let excursion = self
                .steps
                .iter()
                .map(|s| (s.state[i] - x).abs())
                .fold(0., f64::max);
            (x - y).abs() <= self.scale[i] + mesh_rtol * excursion
        })
    }

    // Several rises can be unequal lobes of a single waveform. Scale output
    // phase only when a shift by T/k reproduces the probe on the fine mesh.
    fn probe_harmonic(&self, p: usize, crossings: usize, tolerance: f64) -> usize {
        let n = self.steps.len();
        for k in (2..=crossings)
            .rev()
            .filter(|&k| crossings.is_multiple_of(k))
        {
            let u = (n % k) as f64 / k as f64;
            if self.steps.iter().enumerate().all(|(j, step)| {
                let shifted = self.interpolate((j + 1 + n / k) % n, u, p);
                (step.state[p] - shifted).abs() <= tolerance
            }) {
                return k;
            }
        }
        1
    }

    // Count increasing zero crossings of the TR-BDF2 dense output on [0,T).
    // Split each parabola at its vertex, including crossings hidden between samples.
    fn verify_section(&self, cfg: AutonomousShooting, expected: usize) -> Result<f64> {
        let p = cfg.probe.0;
        let mut left = self.initial[p] - cfg.v_cross;
        let mut lo = left;
        let mut hi = left;
        let mut crossings = 0;
        let mut above = false;
        let mut slope = 0.;
        let mut incoming_slope = 0.;
        for (m, s) in self.steps.iter().enumerate() {
            // Identify the closed endpoint with the anchored initial sample.
            let right = if m + 1 == self.steps.len() {
                self.initial[p]
            } else {
                s.state[p]
            } - cfg.v_cross;
            let poly = crate::Quadratic::through(left, s.bias[p] - cfg.v_cross, right, GAMMA);
            if !poly.a.is_finite() || !poly.b.is_finite() {
                return Err(error(format!(
                    "non-finite autonomous shooting phase interpolation at probe {p}, interval {}",
                    m + 1
                )));
            }
            if m == 0 {
                slope = poly.b / (s.end - s.start);
            }
            if m + 1 == self.steps.len() {
                incoming_slope = (poly.b + 2. * poly.a) / (s.end - s.start);
            }
            let index = crossings;
            let mut segment = |end: f64| {
                // Ignore a zero at a segment boundary until its outgoing sign
                // is known. A tangent contact does not cross the section.
                if end != 0. {
                    if !above && end > 0. {
                        crossings += 1;
                    }
                    above = end > 0.;
                }
                hi = hi.max(end);
                lo = lo.min(end);
            };
            if poly.a != 0. {
                let vertex = -0.5 * poly.b / poly.a;
                if vertex > 0. && vertex < 1. {
                    segment(poly.at(vertex));
                }
            }
            segment(right);
            // The seam is crossing zero. A shorter closed orbit must repeat
            // an integral number of times, so only proper divisors qualify.
            if crossings > index && index > 0 && index < expected && expected.is_multiple_of(index)
            {
                let u = poly
                    .roots()
                    .into_iter()
                    .find(|&u| poly.b + 2. * poly.a * u >= 0.)
                    .ok_or_else(|| error("unresolved interior rising crossing"))?;
                if self.returns_at(m, u, cfg.mesh_rtol) {
                    return Err(error(format!(
                        "autonomous state repeats at crossing {index} of {expected}, use a shorter period"
                    )));
                }
            }
            left = right;
        }
        let swing = hi - lo;
        let resolution = cfg.shooting.atol + cfg.shooting.rtol * self.initial[p].abs();
        if !swing.is_finite() || swing < cfg.min_swing || swing <= 8. * resolution {
            return Err(error(
                "autonomous shooting collapsed to DC or unresolved probe swing",
            ));
        }
        if ![slope, incoming_slope]
            .iter()
            .all(|s| s.is_finite() && *s > 0.)
            || above
            || hi.min(-lo) < 0.1 * swing
        {
            return Err(error("phase anchor must be a mid-swing rising crossing"));
        }
        if crossings != expected {
            let count = if expected == 1 {
                "one rising crossing".to_owned()
            } else {
                format!("{expected} rising crossings")
            };
            return Err(error(format!(
                "expected {count} in [0,T), found {crossings}"
            )));
        }
        Ok(swing)
    }
}

impl AutonomousOrbit {
    /// Shoot from the current MNA state near the desired rising crossing. Supply
    /// a nonzero swing floor in probe units and a period estimate in seconds.
    /// Both meshes must close and contain one resolved crossing. The returned
    /// samples come from a fresh one-period integration on the 2N mesh.
    pub fn shoot(sim: &Simulator, cfg: AutonomousShooting) -> Result<Self> {
        Self::shoot_with_crossings(sim, cfg, 1, None)
    }

    pub(super) fn shoot_with_crossings(
        sim: &Simulator,
        cfg: AutonomousShooting,
        crossings: usize,
        diffusion_rtol: Option<f64>,
    ) -> Result<Self> {
        sim.circuit.reject_bjt_ptf("autonomous PSS")?;
        sim.circuit.reject_osdi_delay()?;
        let tol = cfg.shooting;
        if crossings == 0
            || cfg.probe.0 >= sim.x.len()
            || sim.x.len() != sim.circuit.initial().len()
            || !cfg.v_cross.is_finite()
            || !(cfg.min_swing.is_finite() && cfg.min_swing > 0.)
            || !(cfg.mesh_rtol.is_finite() && cfg.mesh_rtol > 0.)
            || !(tol.atol.is_finite() && tol.atol > 0. && tol.rtol.is_finite() && tol.rtol >= 0.)
            || cfg.intervals < 2
            || cfg.intervals.checked_mul(2).is_none()
        {
            return Err(error(
                "invalid autonomous shooting section, tolerance or mesh",
            ));
        }
        // The initial estimate must resolve the independent 2N verification.
        let refined = AutonomousShooting {
            intervals: 2 * cfg.intervals,
            ..cfg
        };
        refined.check_period(sim.time, tol.period)?;
        if refined.intervals as u128 * (2048 + 120 * sim.x.len() as u128) > MESH_BUDGET {
            return Err(error("autonomous shooting mesh exceeds memory budget"));
        }
        check_finite(&sim.x, "initial state", tol.period)?;
        if sim.config.method != Method::TrBdf2
            || !sim.circuit.periodic_memoryless()
            || !sim.circuit.norton_drives.is_empty()
            || !sim.circuit.autonomous_after(sim.time)
            || !sim.guards.is_empty()
            || sim.circuit.switches.iter().any(|s| s.control.is_some())
            || !sim.circuit.transitions.is_empty()
            || !sim.circuit.drivers.is_empty()
            || sim.config.white_noise_seed.is_some()
            || sim.config.tral.is_some()
            || sim.circuit.tral.is_some()
        {
            return Err(error("autonomous shooting requires unforced smooth deterministic memoryless TR-BDF2 stages without Norton drives"));
        }
        with_native_entry(sim, || {
            Self::shoot_meshes(sim, cfg, refined, crossings, diffusion_rtol)
        })
    }

    fn shoot_meshes(
        sim: &Simulator,
        cfg: AutonomousShooting,
        fine_cfg: AutonomousShooting,
        crossings: usize,
        diffusion_rtol: Option<f64>,
    ) -> Result<Self> {
        let tol = cfg.shooting;
        let mark = sim.snapshot()?;
        let mut scratch = None;
        let coarse_count = cfg.intervals;
        let mut solve = |cfg: AutonomousShooting, seed, period| -> Result<(Shot, usize, f64)> {
            let mut open = false;
            let mut record = |initial, period| {
                cfg.check_period(sim.time, period)?;
                sim.with_isolated_replay(&mark, &mut scratch, |trial| {
                    Shot::record(trial, initial, period, cfg)
                })
            };
            let direct = Shot::solve(cfg, crossings, seed, period, &mut open, &mut record);
            // Only reseed a stalled open coarse orbit. A closed orbit
            // failing section verification or mesh agreement must fail.
            if direct.is_err()
                && open
                && cfg.intervals == coarse_count
                && tol.max_newton > 0
                && !direct.as_ref().is_err_and(is_fatal_osdi_error)
            {
                match sim.circuit.hb_shooting_seed(sim.time, cfg) {
                    Ok((x, period)) => {
                        return Shot::solve(cfg, crossings, x, period, &mut open, record)
                    }
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => (),
                }
            }
            direct
        };
        let (coarse, coarse_iters, _) = solve(cfg, sim.x.clone(), tol.period)?;
        let p = cfg.probe.0;
        let coarse_period = coarse.period;
        let coarse_initial = coarse.initial.clone();
        let waveform: Vec<_> = coarse.steps.iter().map(|s| s.state[p]).collect();
        // The probe can converge even when a short transconductance pulse
        // is missed. Project device noise before releasing the N-grid factors.
        let coarse_noise = if let Some(rtol) = diffusion_rtol {
            let (weights, _) = coarse.phase_stages(cfg.probe)?;
            Some((coarse.device_diffusion(&sim.circuit, &weights)?, rtol))
        } else {
            None
        };
        drop(coarse);
        let (fine, fine_iters, swing) = solve(fine_cfg, coarse_initial.clone(), coarse_period)?;
        sim.circuit
            .check_lumped_band(fine.period.recip(), fine.period.recip())?;
        let freq_error = (fine.period / coarse_period - 1.).abs();
        let mut wave_error = 0_f64;
        for (a, b) in waveform
            .into_iter()
            .zip(fine.steps.iter().skip(1).step_by(2))
        {
            let mismatch = (a - b.state[p]).abs() / swing;
            if !mismatch.is_finite() {
                return Err(error(format!(
                    "non-finite autonomous N/2N waveform mismatch at probe {p}, time {:e} s",
                    b.end
                )));
            }
            wave_error = wave_error.max(mismatch);
        }
        if !freq_error.is_finite() || freq_error.max(wave_error) > cfg.mesh_rtol {
            return Err(error(format!("autonomous N/2N mesh disagreement: relative frequency {freq_error:e}, waveform {wave_error:e}")));
        }
        let mut samples = vec![(sim.time, fine.initial.clone())];
        let (closure_error, circuit) = sim.with_isolated_replay(&mark, &mut None, |trial| {
            march(
                trial,
                fine.initial.clone(),
                fine.period,
                fine_cfg.intervals,
                |_, step| {
                    let expected = &fine.steps[samples.len() - 1];
                    if scaled_mismatch(&step.last, &expected.state, tol)? > 1.
                        || scaled_mismatch(&step.stage, &expected.bias, tol)? > 1.
                    {
                        return Err(error("autonomous fixed-mesh replay diverged"));
                    }
                    samples.push((step.end, step.last));
                    Ok(())
                },
            )?;
            Ok((
                scaled_mismatch(&trial.x, &fine.initial, tol)?,
                trial.circuit.clone(),
            ))
        })?;
        if closure_error > 1. {
            return Err(error("autonomous one-period replay did not close"));
        }
        // The probe waveform can converge while TR-BDF2 damps a fast
        // transverse resonance on both meshes. Bound loss on the verified
        // orbit while native device state is still isolated. Unresolved
        // local growth leaves no margin for a stability claim.
        let damping = super::events::mesh_damping(fine.steps.iter().map(|s| {
            (
                &circuit,
                s.end,
                s.end - s.start,
                s.state.clone(),
                Method::TrBdf2,
            )
        }))?
        .unwrap_or(1.);
        let orbit = Self {
            crossings,
            probe_harmonic: fine.probe_harmonic(p, crossings, cfg.mesh_rtol * swing),
            period: fine.period,
            coarse_period,
            coarse_initial,
            newton_iterations: coarse_iters + fine_iters,
            closure_error,
            samples,
            fine,
            damping,
            weights: Default::default(),
            workers: sim.config.osdi_workers.clamp(1, 256),
            phase_bands: Default::default(),
            probe: cfg.probe,
            circuit,
        };
        if let Some((a, rtol)) = coarse_noise {
            let b = orbit
                .fine
                .device_diffusion(&orbit.circuit, orbit.phase_weights()?)?;
            if (a - b).abs() > rtol * a.max(b) {
                return Err(crate::api::AmsError::NoiseUnresolved(format!(
                    "autonomous phase noise N/2N mesh disagreement in device diffusion: {a:e} vs {b:e} s, reduce the .tran maximum step"
                )));
            }
        }
        Ok(orbit)
    }

    /// Require decay on the rising section of the refined shooting mesh.
    /// The phase direction is free and does not count as a growing mode.
    pub fn require_stable(&self) -> Result<()> {
        self.fine
            .check_transverse_stability(self.probe, self.damping)
            .map(|_| ())
    }

    // Reverse chronological order matches the quadrature sweep. The cache
    // belongs to the immutable verified mesh, including its stability result.
    fn phase_weights(&self) -> Result<&[DriveWeights]> {
        Ok(&self.phase_solution()?.stages)
    }

    /// Maximum sampled timing normalization defect on the fine mesh.
    /// The state adjoint already includes C^T. Differentiate the periodic
    /// waveform independently using fourth-order centered differences.
    pub fn phase_normalization_error(&self) -> Result<f64> {
        Ok(self.phase_solution()?.normalization_error)
    }

    /// Largest transverse multiplier magnitude on the verified shooting mesh.
    pub fn transverse_radius(&self) -> Result<f64> {
        Ok(self.phase_solution()?.transverse_radius)
    }

    fn phase_solution(&self) -> Result<&PhaseWeights> {
        self.weights
            .get_or_init(|| {
                let shot = &self.fine;
                let transverse_radius =
                    shot.check_transverse_stability(self.probe, self.damping)?;
                let (weights, normalization_error) = shot.phase_stages(self.probe)?;
                Ok(PhaseWeights {
                    stages: weights,
                    normalization_error,
                    transverse_radius,
                })
            })
            .as_ref()
            .map_err(Clone::clone)
    }

    /// Visit the white-noise quadrature in reverse chronological order.
    /// Each visit receives the TR stage time, interval duration, stage bias
    /// and timing gain per MNA row for a constant drive over that interval.
    pub fn visit_phase_weights(
        &self,
        mut visit: impl FnMut(f64, f64, &[f64], &[f64]) -> Result<()>,
    ) -> Result<()> {
        let shot = &self.fine;
        let mut current = vec![0.; shot.initial.len()];
        for (step, weights) in shot.steps.iter().rev().zip(self.phase_weights()?) {
            current.copy_from_slice(&weights.end);
            axpy(&mut current, 2., &weights.tr);
            let t = step.middle.as_ref().expect("autonomous TR-BDF2 stage").time;
            visit(t, step.end - step.start, &step.bias, &current)?;
        }
        Ok(())
    }

    /// White timing diffusion on the refined shooting mesh. Each independent
    /// one-sided source is sampled at the intermediate stage's time and bias.
    /// For a spectrum including flicker use [Self::phase_noise_at].
    pub fn phase_diffusion(&self) -> Result<PhaseDiffusion> {
        let shot = &self.fine;
        let c = shot.device_diffusion(&self.circuit, self.phase_weights()?)?
            + 0.5 * self.lumped_phase_power(0.)?;
        if !c.is_finite() {
            return Err(error("non-finite phase diffusion"));
        }
        Ok(PhaseDiffusion {
            c,
            f0_hz: 1. / shot.period,
        })
    }

    /// Absolute time and MNA state, including the verified endpoint.
    pub fn samples(&self) -> impl Iterator<Item = (f64, &[f64])> {
        self.samples.iter().map(|(t, x)| (*t, x.as_ref()))
    }
}

/// Timing variance accumulated per second and the carrier of the verified orbit.
#[derive(Clone, Copy, Debug)]
pub struct PhaseDiffusion {
    /// Diffusion coefficient in seconds (s²/s).
    pub c: f64,
    pub f0_hz: f64,
}

impl PhaseDiffusion {
    /// Single-sideband Lorentzian phase noise in dBc/Hz at an offset in Hz.
    pub fn l_dbc_per_hz(&self, offset_hz: f64) -> Result<f64> {
        if !offset_hz.is_finite()
            || offset_hz < 0.
            || !self.f0_hz.is_finite()
            || self.f0_hz <= 0.
            || !self.c.is_finite()
            || self.c < 0.
        {
            return Err(error(
                "invalid phase noise offset, carrier or diffusion coefficient",
            ));
        }
        if self.c == 0. {
            return Ok(f64::NEG_INFINITY);
        }
        // Evaluate log(rate / ((pi*rate)^2 + offset^2)) without forming
        // the linewidth, which can underflow even for a finite dB result.
        let log_rate = 2. * self.f0_hz.ln() + self.c.ln();
        let width = std::f64::consts::PI.ln() + log_rate;
        let offset = offset_hz.ln();
        let log_sum = 2. * width.max(offset) + (-2. * (width - offset).abs()).exp().ln_1p();
        Ok((10. / std::f64::consts::LN_10) * (log_rate - log_sum))
    }
}

fn phase(hz: f64, t: f64) -> Complex64 {
    let (s, c) = (TAU * (hz * t).fract()).sin_cos();
    Complex64::new(c, s)
}

fn valid_probe((p, n): (Node, Node), dim: usize) -> bool {
    (p != GROUND || n != GROUND) && [p, n].iter().all(|&node| node == GROUND || node.0 < dim)
}

fn probe_value<T: Copy + Default + std::ops::Sub<Output = T>>(
    x: &[T],
    probe: impl Into<(Node, Node)>,
) -> T {
    let (p, n) = probe.into();
    let at = |node: Node| x.get(node.0).copied().unwrap_or_default();
    at(p) - at(n)
}

// Both terminals belong to one functional. Project the signed adjoint
// through each coherent source before taking its squared magnitude.
fn seed_readout<T: Copy + std::ops::AddAssign + std::ops::SubAssign>(
    bar: &mut [T],
    (p, n): (Node, Node),
    weight: T,
) {
    if p == n {
        return;
    }
    if p != GROUND {
        bar[p.0] += weight;
    }
    if n != GROUND {
        bar[n.0] -= weight;
    }
}

/// Complex voltage/current at the strobe and its Fourier coefficient at f + k/T.
pub struct PacPoint {
    pub strobe: Complex64,
    pub sideband: Complex64,
}

impl ForcedOrbit {
    /// Number of linear corrections across the drive stages.
    pub fn newton_iterations(&self) -> usize {
        match &self.0 {
            ForcedSolution::Mesh(m) => m.newton_iterations,
            ForcedSolution::Channels(h) => h.iterations,
        }
    }

    /// Number of positive harmonics and relative RMS of unrepresented drive.
    pub fn hb_report(&self) -> Option<(usize, f64)> {
        match &self.0 {
            ForcedSolution::Channels(h) => Some((h.spectrum.harmonics.len() - 1, h.tail)),
            ForcedSolution::Mesh(_) => None,
        }
    }

    /// Scaled endpoint mismatch. Undefined for frequency-domain orbits.
    /// Use hb_report for the harmonic truncation estimate.
    pub fn closure_error(&self) -> f64 {
        match &self.0 {
            ForcedSolution::Mesh(m) => m.closure_error,
            ForcedSolution::Channels(_) => f64::NAN,
        }
    }

    /// Absolute time and MNA state from the initial strobe through the endpoint.
    pub fn samples(&self) -> impl Iterator<Item = (f64, &[f64])> {
        let intervals = match &self.0 {
            ForcedSolution::Mesh(m) => m.steps.len(),
            ForcedSolution::Channels(h) => h.states.len(),
        };
        (0..=intervals).map(move |i| match &self.0 {
            ForcedSolution::Mesh(m) if i == 0 => (m.start, &*m.initial),
            ForcedSolution::Mesh(m) => (m.steps[i - 1].end, &*m.steps[i - 1].state),
            ForcedSolution::Channels(h) => (
                h.period * (i as f64 / intervals as f64),
                h.states[i % intervals].as_slice(),
            ),
        })
    }

    /// Unit-source gains to one output at hz. Each signed input band is
    /// relative to hz and uses the same endpoint quadrature as PAC.
    pub fn pxf(
        &self,
        hz: f64,
        probe: impl Into<(Node, Node)>,
        bands: &[i32],
    ) -> Result<crate::XfTable> {
        let mesh = self.mesh()?;
        let n = mesh.initial.len();
        let probe = probe.into();
        if !valid_probe(probe, n) || !(hz * mesh.period).is_finite() {
            return Err(error("invalid PXF readout"));
        }
        let (sources, drives) = mesh.circuit.xf_drives();
        let mut points = Vec::with_capacity(bands.len());
        for &l in bands {
            let shift = f64::from(l) / mesh.period;
            let frequency_hz = hz + shift;
            let bandwidth = hz.abs().max(shift.abs()).max(frequency_hz.abs());
            if !bandwidth.is_finite()
                || mesh
                    .steps
                    .iter()
                    .any(|s| bandwidth * (s.end - s.start) >= 0.5)
            {
                return Err(error("PXF sideband exceeds the orbit mesh Nyquist limit"));
            }
            points.push(crate::XfPoint {
                frequency_hz,
                gains: vec![Complex64::default(); sources.len()],
            });
        }
        if let Some(pencil) = mesh.pac_pencil() {
            let mut selector = vec![Complex64::default(); n];
            seed_readout(&mut selector, probe, Complex64::new(1., 0.));
            pencil.solve_transpose(hz, &mut selector)?;
            for (&l, point) in bands.iter().zip(&mut points) {
                if l == 0 {
                    for (gain, d) in point.gains.iter_mut().zip(&drives) {
                        *gain = d.project(&selector);
                    }
                }
            }
        } else {
            let rhs = mesh.reverse_readout(hz, probe, None, &vec![0.; 2 * n], |_, _, _| Ok(()))?;
            let terminal = mesh.boundary(hz, &rhs, true)?;
            mesh.reverse_readout(hz, probe, None, &terminal, |step, _, w| {
                for point in &mut points {
                    let ph = |t| phase(point.frequency_hz, t - mesh.start);
                    let end = ph(step.end);
                    let tr = step.middle.as_ref().map(|m| ph(step.start) + ph(m.time));
                    for (gain, d) in point.gains.iter_mut().zip(&drives) {
                        *gain += d.project_parts(&w[0].end, &w[1].end) * end;
                        if let Some(tr) = tr {
                            *gain += d.project_parts(&w[0].tr, &w[1].tr) * tr;
                        }
                    }
                }
                Ok(())
            })?;
        }
        if points
            .iter()
            .any(|p| p.gains.iter().any(|g| !g.is_finite()))
        {
            return Err(error("non-finite shooting PXF response"));
        }
        Ok(crate::XfTable { sources, points })
    }

    /// The phasor of the additive MNA RHS is referenced to the initial strobe.
    /// A node reads a single unknown, while a pair reads the signed difference.
    pub fn pac(
        &self,
        hz: f64,
        rhs: &[Complex64],
        probe: impl Into<(Node, Node)>,
        sideband: i32,
    ) -> Result<PacPoint> {
        let probe = probe.into();
        if let ForcedSolution::Channels(h) = &self.0 {
            let k = h.spectrum.harmonics.len() - 1;
            if sideband.unsigned_abs() as usize > k || !valid_probe(probe, rhs.len()) {
                return Err(error(
                    "invalid HB PAC probe or sideband outside retained harmonics",
                ));
            }
            let bands = h.circuit.hb_pac(&h.spectrum, hz, rhs)?;
            let mut strobe = Complex64::default();
            for band in &bands {
                strobe += probe_value(band, probe);
            }
            return Ok(PacPoint {
                strobe,
                sideband: probe_value(
                    &bands[k.checked_add_signed(sideband as isize).unwrap()],
                    probe,
                ),
            });
        }
        Ok(self
            .mesh()?
            .pac_readouts(hz, rhs, &[probe], sideband)?
            .remove(0))
    }
}

impl ShootingMesh {
    // Keep the PAC/PSTB shortcut restricted to structurally linear circuits.
    fn pac_pencil(&self) -> Option<&ConstantPencil> {
        self.constant_pencil
            .as_ref()
            .filter(|_| !self.circuit.traits().nonlinear())
    }

    // Each readout sees the same driven trajectory and boundary solve.
    fn pac_readouts(
        &self,
        hz: f64,
        rhs: &[Complex64],
        probes: &[impl Copy + Into<(Node, Node)>],
        sideband: i32,
    ) -> Result<Vec<PacPoint>> {
        let n = self.initial.len();
        let output_hz = hz + f64::from(sideband) / self.period;
        if !hz.is_finite()
            || !(output_hz * self.period).is_finite()
            || rhs.len() != n
            || probes.iter().any(|&p| !valid_probe(p.into(), n))
            || rhs.iter().any(|z| !z.is_finite())
        {
            return Err(error("invalid PAC frequency, probe or drive"));
        }
        let bandwidth = hz
            .abs()
            .max(output_hz.abs())
            .max(f64::from(sideband).abs() / self.period);
        if self
            .steps
            .iter()
            .any(|s| bandwidth * (s.end - s.start) >= 0.5)
        {
            return Err(error("PAC sideband exceeds the orbit mesh Nyquist limit"));
        }
        let mut drive = vec![Complex64::default(); n];
        for (&row, &v) in self.residual_rows.iter().zip(rhs) {
            if row != GROUND {
                drive[row.0] += v;
            }
        }
        if let Some(pencil) = self.pac_pencil() {
            pencil.solve(hz, &mut drive)?;
            return Ok(probes
                .iter()
                .map(|&probe| {
                    let strobe = probe_value(&drive, probe);
                    PacPoint {
                        strobe,
                        sideband: if sideband == 0 {
                            strobe
                        } else {
                            Complex64::default()
                        },
                    }
                })
                .collect());
        }
        // The two driven and two readout sweeps use the same stage phases.
        let mut phases = Vec::with_capacity(3 * self.steps.len());
        let ph = |t| phase(hz, t - self.start);
        for step in &self.steps {
            if let Some(m) = &step.middle {
                phases.extend([ph(step.start), ph(m.time)]);
            }
            phases.push(ph(step.end));
        }
        let mut work = StepWorkspace::default();
        let mut sweep = |initial: &[f64], imaginary: bool, visit: &mut dyn FnMut(f64, &[f64])| {
            let mut phases = phases.iter();
            let mut x = initial.to_vec();
            visit(self.start, &x);
            for step in &self.steps {
                step.forward(&mut x, &mut work, |_, b| {
                    let p = *phases.next().unwrap();
                    for (b, &v) in b.iter_mut().zip(&drive) {
                        let v = v * p;
                        *b += if imaginary { v.im } else { v.re };
                    }
                });
                visit(step.end, &x);
            }
            x
        };
        let zero = vec![0.; n];
        let mut forcing = sweep(&zero, false, &mut |_, _| {});
        forcing.extend(sweep(&zero, true, &mut |_, _| {}));
        // Split off the direct endpoint response b/z. An algebraic unit
        // drive can dwarf a slow mode's per-period increment, so a residual
        // relative to all of b may discard the entire converted signal.
        // Solve (z I - Phi) delta = Phi (b/z) on the carried state instead.
        let z = phase(hz, self.period);
        let (real, imag) = forcing.split_at_mut(n);
        for (r, i) in real.iter_mut().zip(imag.iter_mut()) {
            let direct = Complex64::new(*r, *i) / z;
            (*r, *i) = (direct.re, direct.im);
        }
        let mut carried = forcing.clone();
        self.product_into(&mut carried, false, &mut StepWorkspace::default());
        let mut x0 = self.boundary(hz, &carried, false)?;
        axpy(&mut x0, 1., &forcing);
        let mut points: Vec<_> = probes
            .iter()
            .map(|&probe| PacPoint {
                strobe: Complex64::new(probe_value(&x0[..n], probe), probe_value(&x0[n..], probe)),
                sideband: Complex64::default(),
            })
            .collect();
        for (k, x) in x0.chunks(n).enumerate() {
            let mut prev = vec![Complex64::default(); probes.len()];
            let mut prev_time = self.start;
            sweep(x, k == 1, &mut |t, state| {
                let phase = phase(-output_hz, t - self.start);
                let weight = 0.5 * (t - prev_time) / self.period;
                for ((point, prev), &probe) in points.iter_mut().zip(&mut prev).zip(probes) {
                    let value = probe_value(state, probe);
                    let v = if k == 0 {
                        Complex64::new(value, 0.)
                    } else {
                        Complex64::new(0., value)
                    };
                    let sample = phase * v;
                    point.sideband += (sample + *prev) * weight;
                    *prev = sample;
                }
                prev_time = t;
            });
        }
        if points.iter().any(|p| !p.sideband.is_finite()) {
            return Err(error("non-finite PAC sideband"));
        }
        Ok(points)
    }
}

/// An independent noise source. All of its weighted MNA injections are coherent.
pub struct NoiseSource {
    pub rows: Vec<(Node, f64)>,
    pub spectrum: NoiseSpectrum,
}

impl NoiseSource {
    pub fn between(positive: Node, negative: Node, spectrum: NoiseSpectrum) -> Self {
        Self {
            rows: vec![(positive, 1.), (negative, -1.)],
            spectrum,
        }
    }

    pub(crate) fn pair(&self, dim: usize) -> Result<Option<zams_osdi::DrainGate>> {
        let NoiseSpectrum::DrainGate(p) = self.spectrum else {
            return Ok(None);
        };
        if !self.rows.is_empty()
            || [p.drain, p.source, p.gate]
                .iter()
                .any(|&r| r != zams_osdi::abi::GROUND && r as usize >= dim)
            || [p.drain_amplitude, p.gate_amplitude, p.tau]
                .iter()
                .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(error("invalid correlated injection"));
        }
        Ok(Some(p))
    }

    pub(crate) fn power_law(&self, dim: usize) -> Result<Option<crate::PowerLaw>> {
        let (NoiseSpectrum::PowerLaw(law) | NoiseSpectrum::Flicker(law)) = self.spectrum else {
            return Ok(None);
        };
        self.validate_rows(dim)?;
        if !law.pwr.is_finite() || law.pwr < 0. || !law.exp.is_finite() {
            return Err(error("invalid 1/f power-law density or exponent"));
        }
        Ok(Some(law))
    }

    pub(crate) fn white_density(&self, dim: usize) -> Result<f64> {
        let NoiseSpectrum::White(psd) = self.spectrum else {
            return Err(error("expected white noise"));
        };
        if !psd.is_finite() || psd < 0. {
            return Err(error("invalid periodic white noise density"));
        }
        self.validate_rows(dim)?;
        Ok(psd)
    }

    pub(crate) fn validate_rows(&self, dim: usize) -> Result<()> {
        if self
            .rows
            .iter()
            .any(|&(node, weight)| !weight.is_finite() || (node != GROUND && node.0 >= dim))
        {
            return Err(error("invalid periodic noise injection"));
        }
        Ok(())
    }
}

pub enum NoiseSpectrum {
    /// A single signed-frequency mode with its own intrinsic equation rows.
    DrainGate(zams_osdi::DrainGate),
    /// One-sided white density in A²/Hz (V²/Hz for a KVL source).
    White(f64),
    /// Stationary power law amplitude modulated by sqrt(pwr).
    Flicker(crate::PowerLaw),
    /// Equivalent spelling retained for HB callers.
    PowerLaw(crate::PowerLaw),
}

#[derive(Clone, Copy, PartialEq)]
pub enum NoiseReadout {
    /// Once-per-period samples, folded to the first Nyquist interval.
    Sampled,
    /// Continuous output spectrum, averaged over the forcing period.
    TimeAverage,
}

struct MonodromyColumns {
    columns: Vec<(usize, Vec<f64>)>,
    one_norm: f64,
}

impl MonodromyColumns {
    fn spectrum(&self) -> Result<Vec<Complex64>> {
        let phi = self
            .columns
            .iter()
            .map(|(i, _)| {
                self.columns
                    .iter()
                    .map(|(_, col)| Complex64::new(col[*i], 0.))
                    .collect()
            })
            .collect();
        crate::passive::eigen(phi)
    }

    fn collect<P>(n: usize, workers: usize, make_product: impl Fn() -> P + Sync) -> Result<Self>
    where
        P: FnMut(&[f64], bool) -> Vec<f64>,
    {
        // Each lane owns its sweep workspace. Keep columns in basis order
        // for the norm check, zero-mode removal and subsequent dense QR.
        let mut columns: Vec<_> = (0..n).map(|j| (j, Vec::new())).collect();
        let chunk = n.div_ceil(workers.max(1)).max(1);
        crate::linear::parallel_jobs(columns.chunks_mut(chunk), workers, |part| {
            let mut product = make_product();
            let mut basis = vec![0.; n];
            for (j, column) in part {
                basis[*j] = 1.;
                *column = product(&basis, false);
                basis[*j] = 0.;
            }
            Ok(())
        })?;
        // Removing zero columns and the corresponding rows only drops zero
        // eigenvalues (algebraic unknowns can outnumber dynamic ones).
        let mut one_norm = 0_f64;
        for (_, column) in &mut columns {
            let sum: f64 = column.iter().map(|v| v.abs()).sum();
            if !sum.is_finite() {
                return Err(error("non-finite shooting monodromy"));
            }
            if sum == 0. {
                column.clear();
            }
            one_norm = one_norm.max(sum);
        }
        columns.retain(|(_, column)| !column.is_empty());
        Ok(MonodromyColumns { columns, one_norm })
    }
}

// At 512 unknowns the real columns and dense QR workspace fit in
// 32 MiB (128 bytes per matrix entry). Keep the common case matrix-free.
pub(super) const DENSE_FALLBACK: usize = 512;
const DENSE_LIMIT: usize = 64;

fn stability_tolerance(n: usize, steps: usize) -> f64 {
    // Allow for stage-solve roundoff and, above the dense threshold,
    // the residual tolerance of the two Arnoldi projections.
    let tol = 8. * f64::EPSILON * steps as f64;
    if n > DENSE_LIMIT {
        tol.max(1e-9)
    } else {
        tol
    }
}

fn shooting_spectrum<P>(
    n: usize,
    workers: usize,
    make_product: impl Fn() -> P + Sync,
) -> Result<crate::floquet::Spectrum>
where
    P: FnMut(&[f64], bool) -> Vec<f64>,
{
    let mut products = n;
    if n > DENSE_LIMIT {
        let mut product = make_product();
        match crate::floquet::checked_multipliers(n, |v, transpose| {
            products += 1;
            product(v, transpose)
        }) {
            Err(crate::api::AmsError::FloquetUnresolved(_)) if n <= DENSE_FALLBACK => (),
            result => return result,
        }
    }
    let mut values = MonodromyColumns::collect(n, workers, make_product)?.spectrum()?;
    values.resize(n, Complex64::default());
    values.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
    Ok(crate::floquet::Spectrum {
        values,
        residuals: vec![],
        products,
    })
}

impl ShootingMesh {
    fn state_at(&self, t: f64) -> Vec<f64> {
        let phase = (t - self.start).rem_euclid(self.period);
        if phase == 0. || self.steps.is_empty() {
            return self.initial.to_vec();
        }
        let target = self.start + phase;
        let idx = self
            .steps
            .partition_point(|step| step.end < target)
            .min(self.steps.len() - 1);
        let step = &self.steps[idx];
        let left = if idx == 0 {
            self.initial.as_ref()
        } else {
            self.steps[idx - 1].state.as_ref()
        };
        let dt = step.end - step.start;
        let frac = if dt > 0. {
            ((target - step.start) / dt).clamp(0., 1.)
        } else {
            1.
        };
        left.iter()
            .zip(step.state.iter())
            .map(|(&a, &b)| a + frac * (b - a))
            .collect()
    }

    fn require_stable(&self) -> Result<()> {
        let steps: Vec<(f64, &[f64])> = self
            .steps
            .iter()
            .map(|s| (s.end, s.state.as_ref()))
            .collect();
        self.circuit.require_forced_stability(
            self.start,
            self.period,
            &steps,
            |t| self.state_at(t),
            || self.decays(),
        )
    }

    fn check_stability(&self) -> Result<()> {
        self.require_stable()?;
        if self.decays()? {
            Ok(())
        } else {
            Err(error(
                "PNoise requires a stable orbit with all Floquet multipliers inside the unit circle",
            ))
        }
    }

    // Continuous stability certification can request the discrete check
    // itself. PNoise still needs it when certification took another path.
    fn decays(&self) -> Result<bool> {
        self.mesh_decay.get_or_init(|| self.check_decay()).clone()
    }

    fn check_decay(&self) -> Result<bool> {
        let n = self.initial.len();
        let tol = stability_tolerance(n, self.steps.len());
        let multipliers = if n > DENSE_FALLBACK {
            self.leading(self.workers)?.values
        } else {
            let map = MonodromyColumns::collect(n, self.workers, || self.products())?;
            if map.one_norm < 1. - tol {
                return Ok(true);
            }
            map.spectrum()?
        };
        if multipliers.iter().any(|mu| !mu.is_finite()) {
            return Err(error("non-finite shooting multiplier"));
        }
        if multipliers.iter().any(|mu| mu.abs() > 1. + tol) {
            return Ok(false);
        }
        if multipliers.iter().any(|mu| mu.abs() >= 1. - tol) {
            return Err(error(
                "PNoise stability is numerically undecidable near the unit circle",
            ));
        }
        Ok(true)
    }

    fn reverse_readout(
        &self,
        hz: f64,
        probe: (Node, Node),
        readout: Option<NoiseReadout>,
        terminal: &[f64],
        mut visit: impl FnMut(&Step, &[f64], &[DriveWeights]) -> Result<()>,
    ) -> Result<Vec<f64>> {
        let n = self.initial.len();
        let (real, imag) = terminal.split_at(n);
        let mut bar = [real.to_vec(), imag.to_vec()];
        let mut weights = [DriveWeights::default(), DriveWeights::default()];
        let mut work = vec![0.; n];
        for (i, s) in self.steps.iter().enumerate().rev() {
            let weight = |t, w| {
                if readout == Some(NoiseReadout::Sampled) {
                    return Complex64::default();
                }
                phase(-hz, t - self.start) * (w * (s.end - s.start) / self.period)
            };
            let w = DenseStep::TR_WEIGHT;
            let (left, middle, right) = if readout.is_none() {
                // PAC integrates endpoint phasors with the trapezoidal rule.
                (
                    weight(s.start, 0.5),
                    Complex64::default(),
                    weight(s.end, 0.5),
                )
            } else if let Some(m) = &s.middle {
                (
                    weight(s.start, w),
                    weight(m.time, w),
                    weight(s.end, 1. - 2. * w),
                )
            } else {
                // BE has one drive per interval, at its right endpoint.
                // Its white variance scales as 1/h, so the entire readout
                // weight must use that same interval's duration.
                (
                    Complex64::default(),
                    Complex64::default(),
                    weight(s.end, 1.),
                )
            };
            // The visitor borrows the two stage weights only until this
            // iteration ends. Rotate the endpoint buffers into the next step.
            for (k, (b, w)) in bar.iter_mut().zip(&mut weights).enumerate() {
                let component = |z: Complex64| [z.re, z.im][k];
                seed_readout(b, probe, component(right));
                std::mem::swap(b, &mut w.end);
                b.resize(n, 0.);
                s.reverse_into(
                    &mut w.end,
                    &mut work,
                    Some((probe, component(middle))),
                    b,
                    &mut w.tr,
                );
                seed_readout(b, probe, component(left));
            }
            let first = if i == 0 {
                &self.initial
            } else {
                &self.steps[i - 1].state
            };
            visit(s, first, &weights)?;
        }
        let [mut re, im] = bar;
        re.extend(im);
        Ok(re)
    }
}

impl ForcedOrbit {
    pub(super) fn limit_sampled_flicker(&mut self, step: f64) {
        if let ForcedSolution::Mesh(mesh) = &mut self.0 {
            mesh.sampled_band_step = step;
        }
    }

    /// One-sided output PSD per Hz on a stable orbit. Scattering channels
    /// use the harmonic balance callback grid and time-average readout.
    /// On a shooting mesh the callback supplies independent source
    /// densities at the intermediate time and orbit bias. White noise uses
    /// an interval-average drive with two-sided variance S/(2h). For TR-BDF2
    /// time averages it is instead sampled at the
    /// intermediate and shared endpoint nodes with their quadrature widths.
    /// For a constant reactive pencil, time averages use the harmonic
    /// transfer at the readout frequency and integrate the modulated sources
    /// at the TR-BDF2 quadrature nodes or BE right endpoints.
    /// Flicker sources are also sampled at the endpoints.
    /// Keep their order, terminals and exponents fixed, including
    /// at zero power. Signed input bands below the coarsest step's Nyquist
    /// frequency are folded coherently within each band. Resolve the source
    /// modulation and noise bandwidth on the mesh. For intrinsic flicker use
    /// [Self::pnoise_devices].
    /// Pass a node or a pair (positive, negative) for a correlated readout.
    pub fn pnoise(
        &self,
        hz: f64,
        probe: impl Into<(Node, Node)>,
        readout: NoiseReadout,
        sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<f64> {
        let probe = probe.into();
        match &self.0 {
            ForcedSolution::Mesh(m) => m.project_noise(hz, probe, readout, false, sources),
            ForcedSolution::Channels(h) => h.noise(probe, readout, |pair| {
                h.circuit
                    .hb_pnoise_cross(&h.spectrum, hz, pair, pair, sources)
            }),
        }
    }

    /// Include circuit white and flicker sources using the same hooks as HB.
    pub fn pnoise_devices(
        &self,
        hz: f64,
        probe: impl Into<(Node, Node)>,
        readout: NoiseReadout,
    ) -> Result<f64> {
        self.model_noise(hz, probe.into(), readout, true)
    }

    /// Evaluate [Self::model_noise] in input order using the shooting
    /// simulator's worker budget. Built-in time-varying stages can share
    /// the frozen mesh across offsets. Keep native callbacks, HB channels
    /// and readouts that restamp the circuit in their original serial order.
    pub fn model_noise_sweep(
        &self,
        frequencies: &[f64],
        probe: (Node, Node),
        readout: NoiseReadout,
        flicker: bool,
    ) -> Result<Vec<f64>> {
        let workers = match &self.0 {
            ForcedSolution::Mesh(m)
                if readout == NoiseReadout::TimeAverage
                    && m.constant_pencil.is_none()
                    && !m.circuit.traits().osdi =>
            {
                m.workers
            }
            _ => 1,
        };
        let point = |hz| self.model_noise(hz, probe, readout, flicker);
        if workers == 1 || frequencies.len() < 3 {
            return frequencies.iter().copied().map(point).collect();
        }
        // Initialize stability and the Fourier grid on the caller before
        // dispatching offsets. Both initializations can use the same pool.
        let mut values = vec![0.; frequencies.len()];
        values[0] = point(frequencies[0])?;
        crate::linear::parallel(&mut values[1..], workers, 1, |i, value| {
            *value = point(frequencies[i + 1])?;
            Ok(())
        })?;
        Ok(values)
    }

    /// Driven device spectrum with explicit selection of model flicker.
    pub fn model_noise(
        &self,
        hz: f64,
        probe: (Node, Node),
        readout: NoiseReadout,
        flicker: bool,
    ) -> Result<f64> {
        match &self.0 {
            ForcedSolution::Mesh(m) => m.project_noise(hz, probe, readout, true, |t, x| {
                m.circuit.periodic_model_noise(t, x, flicker)
            }),
            ForcedSolution::Channels(h) => h.noise(probe, readout, |pair| {
                h.circuit
                    .hb_model_noise(&h.spectrum, hz, [pair; 2], flicker)
            }),
        }
    }
}

impl ChannelOrbit {
    fn noise(
        &self,
        probe: (Node, Node),
        readout: NoiseReadout,
        evaluate: impl FnOnce((Node, Node)) -> Result<crate::HbCrossNoisePoint>,
    ) -> Result<f64> {
        if readout != NoiseReadout::TimeAverage {
            return Err(error("nport PNoise requires time-average readout"));
        }
        if !valid_probe(probe, self.states[0].len()) {
            return Err(error("invalid PNoise probe"));
        }
        let point = evaluate(probe)?;
        // Match the default HB readout's full versus half-band check.
        let full = point.output_psd[0][0].re;
        let half = point.half_band_psd[0][0].re;
        if (full - half).abs() > 0.01 * full {
            return Err(error(
                "nport PNoise sideband truncation exceeds 1%. Increase the HB harmonic order",
            ));
        }
        Ok(full)
    }
}

impl ShootingMesh {
    // The constant-pencil shortcut must also solve a single transpose system
    // for e_p - e_n. The pooled single-node solver covers ordinary probes.
    fn harmonic_readout(
        &self,
        pencil: &ConstantPencil,
        hz: f64,
        probe: (Node, Node),
    ) -> Result<Vec<crate::complex::ComplexSum>> {
        use crate::complex::product_tail;
        use crate::sparse_lu::{ComplexGpLu, CscPattern};

        if probe.1 == GROUND {
            return pencil.noise_adjoint(hz, probe.0);
        }
        // The transient flow pattern reserves all charge entries. Use the
        // same tangent and frequency-stamp refinement as the scalar pencil.
        let (g, c) = self
            .circuit
            .transient_jacobians(self.start, &self.initial)?;
        let pattern = CscPattern::from_matrix(&g)?.pattern;
        let mut values = Vec::with_capacity(pattern.row_idx.len());
        let mut tails = Vec::with_capacity(pattern.row_idx.len());
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                let charge = c.get(i, j);
                values.push(Complex64::new(g.get(i, j), (charge * hz) * TAU));
                tails.push(Complex64::new(0., product_tail(charge, hz, TAU)));
            }
        }
        let mut lu = ComplexGpLu::analyze(&pattern)?;
        lu.factor(&values)?;
        let mut selector = vec![Complex64::default(); pattern.n];
        seed_readout(&mut selector, probe, Complex64::new(1., 0.));
        lu.noise_factor(tails.into_iter())
            .refined_adjoint(&selector, &mut vec![Complex64::default(); pattern.n])
    }

    fn project_noise(
        &self,
        hz: f64,
        probe: (Node, Node),
        readout: NoiseReadout,
        devices: bool,
        mut sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<f64> {
        let n = self.initial.len();
        if !valid_probe(probe, n)
            || !hz.is_finite()
            || hz < 0.
            || !(hz * self.period).is_finite()
            || (readout == NoiseReadout::Sampled && hz * self.period > 0.5)
        {
            return Err(error("invalid PNoise frequency or probe"));
        }
        if readout == NoiseReadout::TimeAverage
            && self.steps.iter().any(|s| hz * (s.end - s.start) >= 0.5)
        {
            return Err(error(
                "PNoise frequency exceeds the orbit mesh Nyquist limit",
            ));
        }
        // The orbit biases are frozen for every frequency and attribution callback.
        if !devices {
            self.pnoise_validation
                .get_or_init(|| {
                    for step in &self.steps {
                        self.circuit
                            .require_white_device_noise(&step.bias, "forced pnoise")?;
                    }
                    Ok(())
                })
                .clone()?;
        }
        // A singular signed capacitance can give direct white feedthrough
        // even when its Floquet rank is undecidable. Diagnose the invalid
        // sampled readout before checking stability for integration.
        if readout == NoiseReadout::Sampled {
            self.check_sampled_white(probe, &sources(self.start, &self.initial)?)?;
        }
        self.pnoise_stability
            .get_or_init(|| self.check_stability())
            .clone()?;
        let mut projection = Projection::new(&self.circuit, self.period, self.start);
        if let Some(pencil) = self
            .constant_pencil
            .as_ref()
            .filter(|p| readout == NoiseReadout::TimeAverage && p.reactive())
        {
            // A constant tangent cannot mix sidebands. Solve at the output
            // frequency before integrating the source envelopes. This avoids
            // stage dispersion near resonance and cancellation in zI - Phi.
            projection.harmonic = Some(self.harmonic_readout(pencil, hz, probe)?);
            for (i, step) in self.steps.iter().enumerate().rev() {
                let first = if i == 0 {
                    &self.initial
                } else {
                    &self.steps[i - 1].state
                };
                projection.step(step, first, &[], &mut sources)?;
            }
            return projection.output_power(hz, readout, self);
        }
        // Seed the period-average functional at each quadrature point.
        // Sampled readout instead observes the initial state.
        let mut rhs = vec![0.; 2 * n];
        if readout == NoiseReadout::Sampled {
            seed_readout(&mut rhs, probe, 1.);
        } else {
            rhs = self.reverse_readout(hz, probe, Some(readout), &rhs, |_, _, _| Ok(()))?;
        }
        let terminal = self.boundary(hz, &rhs, true)?;
        // A time average observes each TR stage with its own demodulation
        // phase. Combining the three gains before squaring would correlate
        // independent white samples, even on an exactly uniform mesh.
        if readout == NoiseReadout::TimeAverage && self.steps[0].middle.is_some() {
            projection.share_endpoints(hz);
        }
        self.reverse_readout(hz, probe, Some(readout), &terminal, |s, first, weights| {
            projection.step(s, first, weights, &mut sources)
        })?;
        projection.output_power(hz, readout, self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, NonlinearCapacitor};

    #[test]
    fn small_nilpotent_residual_cannot_certify_closure() -> Result<()> {
        let mut b = vec![0.; 300];
        b[0] = 0.5;
        check_nilpotent_correction(&b, 2_f64.powi(-37), 50, nilpotent_gain)
    }

    #[test]
    fn mixed_nilpotent_residual_cannot_certify_closure() -> Result<()> {
        let mut b = vec![0.; 300];
        b[0] = 0.5;
        b[298] = 2_f64.powi(-35);
        // The larger residual at index 299 vanishes after one product,
        // masking the doubling of the smaller component at index 1.
        check_nilpotent_correction(
            &b,
            krylov_hypot(2_f64.powi(-37), b[298]),
            50,
            nilpotent_gain,
        )
    }

    fn nilpotent_gain(i: usize) -> f64 {
        match i {
            1 => 2_f64.powi(-36),
            2..=50 => 2.,
            _ => 1.,
        }
    }

    #[test]
    fn delayed_nilpotent_amplification_cannot_certify_closure() -> Result<()> {
        // Both Phi*r and Phi²*r shrink before 85 doublings at rows 4..=88.
        let gain = |i| match i {
            1 => 2_f64.powi(-36),
            2..=3 => 2_f64.powi(-18),
            4..=88 => 2.,
            _ => 1.,
        };
        // Cover both direct verification and the matrix-free limit.
        for n in [300, 600] {
            let mut b = vec![0.; n];
            b[0] = 0.5;
            b[n - 2] = 2_f64.powi(-35);
            check_nilpotent_correction(&b, krylov_hypot(2_f64.powi(-37), b[n - 2]), 88, gain)?;
        }
        Ok(())
    }

    fn check_nilpotent_correction(
        b: &[f64],
        expected_defect: f64,
        peak: usize,
        gain: impl Fn(usize) -> f64,
    ) -> Result<()> {
        let mut exact = b.to_vec();
        for i in 1..b.len() {
            exact[i] += gain(i) * exact[i - 1];
        }
        assert_eq!(exact[peak], 4096.);
        assert_eq!(exact[b.len() - 1], 4096. + b[b.len() - 2]);
        // Both smooth and event shooting meet the residual target in one step.
        for (rtol, restart, stall) in [(1e-10, 256, 1e-5), (1e-9, 64, 1e-4)] {
            let mut solver = GmresWorkspace::default();
            let (dx, status) = solver.shooting_direction(
                b,
                8. * f64::EPSILON,
                rtol,
                restart,
                stall,
                |v, out| {
                    out[0] = v[0];
                    for i in 1..v.len() {
                        out[i] = v[i] - gain(i) * v[i - 1];
                    }
                },
            )?;
            assert_eq!(dx[0], 0.5);
            assert!(!status.certified_small());
            assert_eq!(norm(&solver.residual), expected_defect);
        }
        Ok(())
    }

    #[test]
    fn rounded_arnoldi_breakdown_cannot_certify_closure() -> Result<()> {
        // Phi[2] cancels on b / ||b|| = (0.6, 0.8, ...), but on b
        // the missing 2^-54 grows to 4096 after 66 doublings.
        for n in [300, 600] {
            let mut b = vec![0.; n];
            b[..2].copy_from_slice(&[0.375, 0.5]);
            let mut solver = GmresWorkspace::default();
            let (_, status) =
                solver.shooting_direction(&b, 8. * f64::EPSILON, 1e-10, 256, 1e-5, |v, out| {
                    out[..2].copy_from_slice(&v[..2]);
                    out[2] = v[2] - (v[0] - 0.7499999999999999 * v[1]);
                    for i in 3..n {
                        let gain = if i <= 68 { 2. } else { 1. };
                        out[i] = v[i] - gain * v[i - 1];
                    }
                })?;
            assert_eq!(solver.iterations, 1);
            assert_eq!(norm(&solver.residual), 2_f64.powi(-54));
            assert!(!status.certified_small(), "dimension {n}");
        }
        Ok(())
    }

    #[test]
    fn rounded_zero_residual_cannot_certify_closure() -> Result<()> {
        // Both the normalized Arnoldi vector and b give rounded zero at
        // row 2. Retaining the product error gives 2^-55, then 67 doublings.
        let a = 1.0000000000000007_f64;
        let c = 0.7500000000000004;
        assert_eq!(a * 0.375 - c * 0.5, 0.);
        assert_eq!(a.mul_add(0.375, -c * 0.5) * 2_f64.powi(67), 4096.);
        for n in [70, 300, 600, 2049] {
            let mut b = vec![0.; n];
            b[..2].copy_from_slice(&[0.375, 0.5]);
            let mut solver = GmresWorkspace::default();
            let (dx, status) =
                solver.shooting_direction(&b, 8. * f64::EPSILON, 1e-10, 256, 1e-5, |v, out| {
                    out[..2].copy_from_slice(&v[..2]);
                    out[2] = v[2] - (a * v[0] - c * v[1]);
                    for i in 3..n {
                        let gain = if i <= 69 { 2. } else { 1. };
                        out[i] = v[i] - gain * v[i - 1];
                    }
                })?;
            assert_eq!(dx, b);
            assert_eq!(solver.iterations, 1);
            assert_eq!(norm(&solver.residual), 0.);
            assert!(!status.certified_small(), "dimension {n}");
        }
        Ok(())
    }

    #[test]
    fn double_cancellation_cannot_certify_closure() -> Result<()> {
        // Each rounded difference vanishes. The first exact remainder
        // seeds a scaled copy of the same cancellation in the first
        // refinement, leaving 2^-112 to grow through 124 doublings.
        let a = 1.0000000000000007_f64;
        let c = 0.7500000000000004;
        let first = a.mul_add(0.375, -c * 0.5);
        let second = (0.25 * a).mul_add(0.375 * first, -0.25 * c * (0.5 * first));
        assert_eq!(first, 2_f64.powi(-55));
        assert_eq!(a * (0.375 * first) - c * (0.5 * first), 0.);
        assert_eq!(second, 2_f64.powi(-112));
        assert_eq!(second * 2_f64.powi(124), 4096.);

        let mut b = [0.; 254];
        b[..2].copy_from_slice(&[0.375, 0.5]);
        let mut solver = GmresWorkspace::default();
        let (dx, status) =
            solver.shooting_direction(&b, 8. * f64::EPSILON, 1e-10, 256, 1e-5, |v, out| {
                out[..2].copy_from_slice(&v[..2]);
                out[2] = v[2] - (a * v[0] - c * v[1]);
                out[3] = v[3] - 0.375 * v[2];
                out[4] = v[4] - 0.5 * v[2];
                out[5] = v[5] - 0.25 * (a * v[3] - c * v[4]);
                for i in 6..v.len() {
                    let gain = if i < 130 { 2. } else { 1. };
                    out[i] = v[i] - gain * v[i - 1];
                }
            })?;
        assert_eq!(dx.iter().map(|d| d.abs()).fold(0., f64::max), 0.5);
        assert_eq!(solver.iterations, 1);
        assert_eq!(norm(&solver.residual), 0.);
        assert!(!status.certified_small());
        Ok(())
    }

    #[test]
    fn rounded_unit_correction_needs_a_forward_bound() -> Result<()> {
        // The exact first component exceeds one even when the update
        // rounds away, or the product underflows before refinement.
        for gain in [2_f64.powi(-55), f64::from_bits(1)] {
            let mut solver = GmresWorkspace::default();
            let (_, status) = solver.shooting_direction(
                &[1., 0.5],
                8. * f64::EPSILON,
                1e-10,
                256,
                1e-5,
                |v, out| {
                    out[0] = v[0] - gain * v[1];
                    out[1] = v[1];
                },
            )?;
            assert!(!status.certified_small());
        }
        Ok(())
    }

    #[test]
    fn rounded_diagonal_cannot_certify_closure() -> Result<()> {
        // fl(1 - leak) = 1. The sampled columns lose the leakage, so
        // the assembled residual is exactly zero. In the actual system
        // dx[0] - dx[1] = leak / (2 (1 - leak)) > 2^-56.
        let leak = 2_f64.powi(-55);
        assert_eq!(1. - leak, 1.);
        for n in [254, 2048] {
            for split in [false, true] {
                let mut b = vec![0.; n];
                b[..2].fill(0.5);
                let mut solver = GmresWorkspace::default();
                let (dx, status) = solver.shooting_direction(
                    &b,
                    8. * f64::EPSILON,
                    1e-10,
                    256,
                    1e-5,
                    |v, out| {
                        out.copy_from_slice(v);
                        out[0] -= leak * v[0];
                        out[2] -= v[0] - v[1];
                        // Both chains amplify the missing difference by
                        // 2^68, to more than 4096. The second has 124
                        // doublings with a 2^-56 attenuation in the middle.
                        let end = if split { 128 } else { 71 };
                        for i in 3..end {
                            let gain = if split && i == 65 {
                                2_f64.powi(-56)
                            } else {
                                2.
                            };
                            out[i] -= gain * v[i - 1];
                        }
                    },
                )?;
                assert!(dx.iter().all(|d| d.abs() <= 1.));
                assert!(!status.certified_small(), "dimension {n}, split {split}");
            }
        }
        Ok(())
    }

    #[test]
    fn verified_large_shooting_step_is_accurate_only_for_backtracking() -> Result<()> {
        let mut solver = GmresWorkspace::default();
        let (dx, status) =
            solver.shooting_direction(&[0.5], 8. * f64::EPSILON, 1e-10, 32, 1e-5, |v, out| {
                out[0] = 0.25 * v[0];
            })?;
        assert_eq!(dx, &[2.]);
        assert!(status.accurate_step());
        assert!(!status.certified_small());
        Ok(())
    }

    #[test]
    fn shooting_certificate_accounts_for_the_assembly_margin() -> Result<()> {
        // With A_hat = I and allowance 1/16, delta = 1/8. Only the
        // first correction stays below one for every admitted matrix.
        for (rhs, expected) in [(0.75, true), (0.9375, false), (2., false)] {
            let mut solver = GmresWorkspace::default();
            let (dx, status) =
                solver.shooting_direction(&[rhs], 1. / 16., 1e-10, 32, 1e-5, |v, out| {
                    out.copy_from_slice(v)
                })?;
            assert_eq!(dx, &[rhs]);
            assert_eq!(status.certified_small(), expected);
        }
        Ok(())
    }

    #[test]
    fn shooting_assembly_budget_scales_with_the_row() -> Result<()> {
        // An unscaled perturbation of 1/64 would admit this correction.
        // The large coefficient makes the declared assembly budget larger
        // than the distance to singularity.
        for roundoff in [1. / 64., -1., f64::NAN, f64::INFINITY] {
            let mut solver = GmresWorkspace::default();
            let (_, status) =
                solver.shooting_direction(&[0.5, 0.], roundoff, 1e-10, 32, 1e-5, |v, out| {
                    out[0] = v[0];
                    out[1] = 128. * v[1];
                })?;
            assert!(!status.certified_small());
        }
        Ok(())
    }

    #[test]
    fn shooting_certificate_respects_inverse_budget() -> Result<()> {
        // Every column needs a solve. A constant right-hand side is
        // nevertheless an eigenvector, so Arnoldi converges immediately.
        for n in [512, 513] {
            let b = vec![0.25; n];
            let mut solver = GmresWorkspace::default();
            let (_, status) =
                solver.shooting_direction(&b, 8. * f64::EPSILON, 1e-10, 256, 1e-5, |v, out| {
                    for i in 0..n {
                        out[i] = v[i] - 0.5 * v[(i + 1) % n];
                    }
                })?;
            assert_eq!(status.certified_small(), n == 512);
        }
        Ok(())
    }

    #[test]
    fn large_forced_inverse_counts_only_solved_columns() -> Result<()> {
        // The diagonal columns need no solve even when far from identity.
        // Include both a strongly coupled and a weakly coupled column.
        let mut b = [0.; 513];
        b[0] = 0.5;
        let mut solver = GmresWorkspace::default();
        let (dx, status) =
            solver.shooting_direction(&b, 8. * f64::EPSILON, 1e-10, 256, 1e-5, |v, out| {
                for (y, x) in out.iter_mut().zip(v) {
                    *y = 2. * x;
                }
                out[1] -= v[0];
                out[0] -= 1e-6 * v[2];
            })?;
        assert!(status.certified_small());
        assert_eq!(&dx[..2], &[0.25, 0.125]);
        Ok(())
    }

    #[test]
    fn zero_residual_still_checks_unexcited_neutral_columns() {
        for b in [[0., 0.], [0.5, 0.]] {
            let mut solver = GmresWorkspace::default();
            let err = solver
                .shooting_direction(&b, 8. * f64::EPSILON, 1e-10, 256, 1e-5, |v, out| {
                    out[0] = v[0];
                    out[1] = 0.;
                })
                .unwrap_err();
            assert!(matches!(err, crate::api::AmsError::FloquetUnresolved(_)));
        }
    }

    #[test]
    fn stalled_nilpotent_shooting_direction_cannot_certify_closure() -> Result<()> {
        // Phi is strictly lower triangular, so all multipliers vanish.
        // Forward substitution nevertheless gives dx[32..] = 4096.
        let mut b = vec![0.; 300];
        b[0] = 0.5;
        let mut solver = GmresWorkspace::default();
        let gain = |i| match i {
            1 => 2_f64.powi(-18),
            2..=32 => 2.,
            _ => 1.,
        };
        let mut exact = b.clone();
        for i in 1..b.len() {
            exact[i] += gain(i) * exact[i - 1];
        }
        assert_eq!(exact[299], 4096.);
        let (dx, status) =
            solver.shooting_direction(&b, 8. * f64::EPSILON, 1e-10, 256, 1e-5, |v, out| {
                out[0] = v[0];
                for i in 1..v.len() {
                    out[i] = v[i] - gain(i) * v[i - 1];
                }
            })?;
        assert!(dx.iter().all(|v| v.abs() <= 1.));
        assert!(!status.certified_small());
        assert!(!status.accurate_step());
        let defect = norm(&solver.residual);
        assert!((1.6e-6..1.7e-6).contains(&defect), "{defect}");
        assert!(defect / norm(&b) < 1e-5);
        Ok(())
    }

    #[test]
    fn monodromy_differential_noise_keeps_both_dynamic_terminals_coherent() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, n] = ["p", "n"].map(|name| b.node(name));
        // Equal time constants, but twice the transimpedance at n.
        for (node, r) in [(p, 1.), (n, 2.)] {
            b.resistor(node, GROUND, r);
            b.capacitor(node, GROUND, 0.25 / r);
        }
        let sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::TrBdf2,
                initial_step: 0.03,
                max_step: 0.03,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1.,
                max_newton: 2,
                atol: 1e-10,
                rtol: 1e-8,
            },
        )?;
        for mode in [NoiseReadout::Sampled, NoiseReadout::TimeAverage] {
            let psd = |probe, weight| {
                orbit.pnoise(0.25, probe, mode, |_, _| {
                    Ok(vec![NoiseSource {
                        rows: vec![(p, 1.), (n, weight)],
                        spectrum: NoiseSpectrum::White(1.),
                    }])
                })
            };
            let single = psd((p, GROUND), 0.)?;
            assert!(single > 0.);
            assert!(psd((p, n), 0.5)? < 1e-20 * single);
            assert!((psd((p, n), -1.)? / single - 9.).abs() < 1e-10);
            assert!(psd((p, Node(2)), 1.).is_err());
        }
        Ok(())
    }

    #[test]
    fn forced_shooting_merges_adjacent_pulse_clocks_on_fixed_steps() -> Result<()> {
        let late = 1_f64.next_up();
        let c = crate::parse_netlist(&format!(
            "I1 0 p PULSE(0 1 1 1 1 1 8)\nI2 0 p PULSE(0 1 {late} 1 1 1 8)\nR1 p 0 1"
        ))?;
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            let run = |osdi_workers| -> Result<_> {
                let cfg = Config {
                    method,
                    osdi_workers,
                    adaptive: false,
                    initial_step: 0.75,
                    max_step: 0.75,
                    ..Default::default()
                };
                let sim = Simulator::new(c.clone(), cfg, vec![], true)?;
                let orbit = ForcedOrbit::shoot(
                    &sim,
                    Shooting {
                        period: 8.,
                        max_newton: 2,
                        atol: 1e-10,
                        rtol: 1e-8,
                    },
                )?;
                let steps = &orbit.mesh()?.steps;
                assert_eq!(steps[1].end, late);
                assert!(steps
                    .iter()
                    .all(|s| (0.01..=0.75).contains(&(s.end - s.start))));
                Ok(steps
                    .iter()
                    .map(|s| (s.end.to_bits(), s.state[0].to_bits()))
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn stiff_reactive_noise_at_and_near_series_resonance() -> Result<()> {
        let run = |method, steps: f64, osdi_workers, tabulated| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [a, out] = ["a", "out"].map(|name| b.node(name));
            let r = 1e-3;
            if tabulated {
                // The generic device reports a nonlinear law, but the
                // recorded Jacobian is the same at every stage.
                b.device(Box::new(crate::TabulatedPassive::resistor(
                    [a, GROUND],
                    300.15,
                    &[-1., 1.],
                    &[300.15],
                    &[r, r],
                )?));
            } else {
                b.resistor(a, GROUND, r);
            }
            b.inductor(a, out, 1. / TAU);
            b.capacitor(out, GROUND, 1. / TAU);
            let sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    osdi_workers,
                    initial_step: steps.recip(),
                    max_step: steps.recip(),
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1.,
                    max_newton: 3,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
            )?;
            let mut bits = vec![];
            for hz in [0.9995, 1., 1.0005] {
                let psd = orbit.pnoise_devices(hz, out, NoiseReadout::TimeAverage)?;
                // Johnson voltage drives the series RLC transfer to the capacitor.
                let expected = crate::device::thermal_noise(300.15, r) * r * r
                    / ((1. - hz * hz).powi(2) + (r * hz).powi(2));
                assert!(
                    (psd / expected - 1.).abs() < 1e-10,
                    "{hz}: {psd:e} vs {expected:e}"
                );
                bits.push(psd.to_bits());
            }
            Ok(bits)
        };
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            for steps in [32., 32.125] {
                let expected = run(method, steps, 1, false)?;
                assert_eq!(expected, run(method, steps, 20, false)?);
                assert_eq!(expected, run(method, steps, 1, true)?);
                assert_eq!(expected, run(method, steps, 20, true)?);
            }
        }
        Ok(())
    }

    #[test]
    fn backward_euler_white_noise_with_short_final_interval() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 2.);
        let sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::BackwardEuler,
                initial_step: 0.25,
                max_step: 0.25,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        for period in [1., 1. + 1e-8] {
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period,
                    max_newton: 3,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
            )?;
            for hz in [0., 0.375] {
                let psd = orbit.pnoise(hz, out, NoiseReadout::TimeAverage, |_, _| {
                    Ok(vec![NoiseSource::between(
                        out,
                        GROUND,
                        NoiseSpectrum::White(3.),
                    )])
                })?;
                // A memoryless resistor gives S_v = R² S_i on any mesh.
                assert!((psd - 12.).abs() < 1e-12, "{period} {hz} {psd}");
            }
        }
        Ok(())
    }

    #[test]
    fn krylov_norm_rounds_the_arnoldi_divisor_and_handles_extreme_scales() {
        // Pair from the high-Q LC orbit, rounded from the exact sum of squares.
        let x = 4.247917040967113e-7;
        let y = 2.709975930124873e-10;
        assert_eq!(norm(&[x, y]), 4.2479179053871006e-7);
        assert_eq!(norm(&[-y, x]), norm(&[x, y]));
        for scale in [1e-300, 1., 1e300] {
            assert_eq!(norm(&[3. * scale, 4. * scale]), 5. * scale);
        }
        assert!(norm(&[f64::NAN, 1.]).is_nan());
    }

    #[test]
    fn varying_right_inverse_uses_each_arnoldi_direction() -> Result<()> {
        let mut calls = 0;
        let x = GmresWorkspace::default().solve_flexible(
            &[5., 5.],
            2,
            true,
            |v, z| {
                calls += 1;
                z[0] = v[0] * calls as f64;
                z[1] = v[1] / calls as f64;
            },
            |x, r| {
                r[0] = 3. * x[0] + x[1];
                r[1] = x[0] + 2. * x[1];
            },
        )?;
        assert_eq!(calls, 2);
        assert!((x[0] - 1.).abs() < 1e-12 && (x[1] - 2.).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn gmres_reuses_storage_across_restarts_errors_and_rhs_changes() -> Result<()> {
        fn buffers(w: &GmresWorkspace) -> [*const f64; 7] {
            [
                w.x.as_ptr(),
                w.residual.as_ptr(),
                w.product.as_ptr(),
                w.basis.as_ptr(),
                w.columns.as_ptr(),
                w.rotations.as_ptr().cast(),
                w.g.as_ptr(),
            ]
        }

        // I - 0.75 S, with a nilpotent downshift S. Starting at e0
        // forces a restart after 32 directions and a wider second cycle.
        let solve = |w: &mut GmresWorkspace, sign: f64| -> Result<_> {
            let mut b = [0.; 48];
            b[0] = sign;
            b[7] = -0.;
            let mut calls = 0;
            let mut output = None;
            let x = w.solve(&b, 1e-14, 1e-10, 64, |v, out| {
                calls += 1;
                assert_eq!(*output.get_or_insert(out.as_ptr()), out.as_ptr());
                out[0] = v[0];
                for i in 1..out.len() {
                    out[i] = v[i] - 0.75 * v[i - 1];
                }
            })?;
            assert!(calls > 33);
            Ok((calls, x.iter().map(|v| v.to_bits()).collect::<Vec<_>>()))
        };
        let mut w = GmresWorkspace::default();
        let first = solve(&mut w, 1.)?;
        let storage = buffers(&w);
        assert!(w
            .solve(&[1.], 1e-14, 1e-10, 32, |_, out| out.fill(0.))
            .is_err());
        let zero = w.solve(&[-0.; 48], 1e-14, 1e-10, 32, |_, _| panic!("zero RHS"))?;
        assert!(zero.iter().all(|v| v.to_bits() == 0));
        assert_eq!(
            solve(&mut w, -1.)?,
            solve(&mut GmresWorkspace::default(), -1.)?
        );
        assert_eq!(solve(&mut w, 1.)?, first);
        assert_eq!(buffers(&w), storage);
        Ok(())
    }

    #[test]
    fn gmres_rejects_an_overflowing_correction() {
        // Both the fresh residual and roundoff bound overflow. Comparing
        // infinity <= infinity would otherwise certify an infinite state.
        assert!(gmres(&[1.], 1e-14, 1e-10, |x, out| out[0] = 1e-310 * x[0]).is_err());
    }

    #[test]
    fn near_neutral_mode_requires_a_resolved_boundary_residual() {
        let solve = |b| {
            gmres(&[b], 8. * f64::EPSILON, 1e-10, |x, out| {
                out[0] = x[0] - (1. - f64::EPSILON) * x[0];
            })
        };
        // At x = 3/eps the fresh subtraction rounds to 4, although
        // Arnoldi predicts zero residual. The even RHS remains resolvable.
        assert!(solve(3.).unwrap_err().to_string().contains("near-singular"));
        assert_eq!(solve(2.).unwrap(), vec![2. / f64::EPSILON]);
    }

    #[test]
    fn krylov_dot_reuses_partial_sums_in_fixed_order() {
        let x: Vec<_> = (0..65539).map(|i| (i as f64 - 30000.) / 17.).collect();
        let mut parts = Vec::new();
        for n in [x.len(), 8193, 8192, x.len()] {
            let expected: f64 = x[..n]
                .chunks(8192)
                .map(|row| row.iter().map(|v| v * v).sum::<f64>())
                .sum();
            for workers in [1, 4, 8] {
                let dot = fixed_dot(&x[..n], &x[..n], workers, &mut parts);
                assert_eq!(dot.to_bits(), expected.to_bits());
            }
        }
    }

    impl AutonomousOrbit {
        // Expose the private reverse sweep in endpoint order for the dense
        // PPV cross-check, without putting stage factors in the public API.
        pub(crate) fn phase_stage_weights(
            &self,
        ) -> Result<impl ExactSizeIterator<Item = (&[f64], &[f64])>> {
            Ok(self
                .phase_weights()?
                .iter()
                .rev()
                .map(|w| (w.tr.as_slice(), w.end.as_slice())))
        }
    }

    // Unit-radius attracting cycle with angular frequency 1 rad/s. Capacitors
    // supply storage; this device stamps the two autonomous current equations.
    struct Hopf([Node; 2], f64, fn(&[f64]) -> crate::PowerLaw);
    impl crate::DeviceEval for Hopf {
        fn noise_capability(&self) -> crate::NoiseCapability {
            crate::NoiseCapability::Colored
        }
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(Vec::new())
        }
        fn flicker_noise_sources(
            &self,
            bias: &[f64],
        ) -> Result<Vec<(Node, Node, crate::PowerLaw)>> {
            Ok(vec![(self.0[0], GROUND, (self.2)(bias))])
        }
        fn evaluate(
            &self,
            pt: &crate::EvalPoint<'_>,
            s: &mut crate::LocalStamp,
        ) -> crate::EvalFlags {
            let (x, y) = (pt.x[0], pt.x[1]);
            let r = self.1 * (x * x + y * y - 1.);
            s.clear(2);
            s.f.copy_from_slice(&[x * r + y, y * r - x]);
            s.jf.copy_from_slice(&[
                r + 2. * self.1 * x * x,
                2. * self.1 * x * y + 1.,
                2. * self.1 * x * y - 1.,
                r + 2. * self.1 * y * y,
            ]);
            Default::default()
        }
    }

    fn oscillator(
        y0: f64,
        nonlinear_charge: bool,
        relaxation: f64,
    ) -> Result<(Simulator, AutonomousShooting)> {
        oscillator_on(CircuitBuilder::new(), y0, nonlinear_charge, relaxation)
    }

    fn oscillator_on(
        mut b: CircuitBuilder,
        y0: f64,
        nonlinear_charge: bool,
        relaxation: f64,
    ) -> Result<(Simulator, AutonomousShooting)> {
        let x = b.node("x");
        let y = b.node("y");
        b.capacitor(x, GROUND, 1.);
        b.capacitor(y, GROUND, 1.);
        if nonlinear_charge {
            b.nonlinear_capacitor(NonlinearCapacitor::new(x, GROUND, 0.1, 0.3));
        }
        b.device(Box::new(Hopf([x, y], relaxation, |bias| crate::PowerLaw {
            pwr: bias[0].max(0.),
            exp: 1.5,
        })));
        b.ic(y, y0);
        let sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period: TAU * 1.01,
                max_newton: 8,
                atol: 1e-10,
                rtol: 1e-8,
            },
            intervals: 48,
            probe: x,
            v_cross: 0.,
            min_swing: 1.,
            mesh_rtol: 0.002,
        };
        Ok((sim, cfg))
    }

    #[test]
    fn autonomous_section_distinguishes_tangency_from_a_hidden_crossing() -> Result<()> {
        let (mut sim, mut cfg) = oscillator(-0.9, false, 1.)?;
        cfg.intervals = 4;
        let seed = sim.x.clone();
        let mut shot = Shot::record(&mut sim, seed, 0.25, cfg)?;
        // Prescribe just the probe's dense output. The seam is rising and
        // the third interval falls through zero, leaving one rising crossing.
        let p = cfg.probe.0;
        let mut left = 0.;
        for (step, right) in shot.steps.iter_mut().zip([1., 1., -1., 0.]) {
            step.bias[p] = left + GAMMA * (right - left);
            Arc::make_mut(&mut step.state)[p] = right;
            left = right;
        }
        // (2u - 1)^2 touches zero at u=1/2 between the left and TR nodes.
        let contact = 1. - 4. * GAMMA * (1. - GAMMA);
        shot.steps[1].bias[p] = contact;
        cfg.min_swing = 2.;
        assert_eq!(shot.verify_section(cfg, 1)?, 2.);
        cfg.min_swing = 2_f64.next_up();
        let err = shot.verify_section(cfg, 1).unwrap_err();
        assert!(err.to_string().contains("probe swing"), "{err}");

        // Lower the vertex below zero while all three samples stay positive.
        cfg.min_swing = 2.;
        shot.steps[1].bias[p] = contact / 2.;
        assert!(shot.steps[1].bias[p] > 0.);
        let err = shot.verify_section(cfg, 1).unwrap_err();
        assert!(err.to_string().contains("found 2"), "{err}");
        assert_eq!(shot.probe_harmonic(p, 2, 1e-3), 1);
        Ok(())
    }

    #[test]
    fn autonomous_rejects_two_traversals_even_with_two_requested_crossings() -> Result<()> {
        let (sim, mut cfg) = oscillator(-0.9, false, 1.)?;
        cfg.shooting.period = 2. * TAU;
        // Exercise both an aligned return and one between mesh points.
        for intervals in [96, 97] {
            cfg.intervals = intervals;
            let err = AutonomousOrbit::shoot_with_crossings(&sim, cfg, 2, None)
                .err()
                .expect("accepted twice the fundamental period");
            assert!(err.to_string().contains("shorter period"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn autonomous_signed_zero_section_and_refined_replay_are_bit_exact() -> Result<()> {
        let run = |workers| -> Result<_> {
            let (mut sim, mut cfg) = oscillator(-0.9, false, 1.)?;
            sim.config.osdi_workers = workers;
            sim.circuit.set_osdi_workers(workers);
            sim.time = 3.25;
            cfg.intervals = 49;
            cfg.v_cross = -0.;
            let seed = sim.x.clone();
            // No corrections means an open seed must fail without HB reseeding.
            let mut disabled = cfg;
            disabled.shooting.max_newton = 0;
            let err = AutonomousOrbit::shoot(&sim, disabled).err().unwrap();
            assert!(err.to_string().contains("did not close"), "{err}");
            assert!(Arc::ptr_eq(&sim.x, &seed));
            assert_eq!(sim.time, 3.25);

            let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
            assert!(orbit.newton_iterations > 0 && orbit.closure_error <= 1.);
            assert!((orbit.period / TAU - 1.).abs() < 0.001);
            let initial = orbit.samples().next().unwrap().1;
            assert_eq!(initial[cfg.probe.0].to_bits(), (-0_f64).to_bits());
            assert_eq!(orbit.samples().count(), 2 * cfg.intervals + 1);
            let mut words = vec![
                orbit.newton_iterations as u64,
                orbit.coarse_period.to_bits(),
                orbit.period.to_bits(),
                orbit.closure_error.to_bits(),
            ];
            for (i, (time, state)) in orbit.samples().enumerate() {
                let expected = 3.25 + orbit.period * (i as f64 / (2 * cfg.intervals) as f64);
                assert_eq!(time.to_bits(), expected.to_bits());
                words.push(time.to_bits());
                words.extend(state.iter().map(|v| v.to_bits()));
            }
            assert!(Arc::ptr_eq(&sim.x, &seed));
            assert_eq!(sim.time, 3.25);
            Ok(words)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn autonomous_period_bounds_stay_anchored_to_the_estimate() -> Result<()> {
        let (sim, cfg) = oscillator(-0.9, false, 1.)?;
        let lower = cfg.shooting.period * 0.5;
        let upper = cfg.shooting.period * 2.;
        for mesh in [
            cfg,
            AutonomousShooting {
                intervals: 2 * cfg.intervals,
                ..cfg
            },
        ] {
            mesh.check_period(sim.time, lower)?;
            mesh.check_period(sim.time, upper)?;
            for period in [lower.next_down(), upper.next_up(), f64::NAN, f64::INFINITY] {
                let err = mesh.check_period(sim.time, period).unwrap_err();
                assert!(err.to_string().contains("outside bounds"), "{err}");
            }
        }
        Ok(())
    }

    #[test]
    fn autonomous_rejects_invalid_periods_and_unresolved_meshes() -> Result<()> {
        let (mut sim, mut cfg) = oscillator(-0.9, false, 1.)?;
        for period in [
            0.,
            -1.,
            f64::NAN,
            f64::INFINITY,
            f64::from_bits(1),
            f64::MAX,
        ] {
            cfg.shooting.period = period;
            let err = AutonomousOrbit::shoot(&sim, cfg).err().unwrap();
            assert!(err.to_string().contains("period estimate"), "{err}");
        }
        for (start, period, diagnostic) in [
            (f64::NAN, 1., "start time"),
            (f64::MAX, f64::MAX / 2., "finite endpoint"),
            (1., 1e-30, "advance start time"),
            // The coarse step spans two ulps, the refined step only one.
            (1., 96. * f64::EPSILON, "TR-BDF2 interval 1/96"),
            (0., f64::MIN_POSITIVE, "TR-BDF2 interval"),
        ] {
            sim.time = start;
            cfg.shooting.period = period;
            let err = AutonomousOrbit::shoot(&sim, cfg).err().unwrap();
            assert!(err.to_string().contains(diagnostic), "{err}");
        }
        // The first step advances at the origin but the last nodes coincide.
        if usize::BITS > 53 {
            cfg.intervals = usize::MAX / 2;
            cfg.shooting.period = 1.;
            let err = cfg.check_period(0., 1.).unwrap_err();
            assert!(err.to_string().contains("TR-BDF2 interval"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn autonomous_rejects_overflow_when_unscaling_the_period_correction() {
        // With identity propagation this scaled border is a rotation. GMRES
        // returns a finite correction but T / sensitivity overflows.
        let shot = Shot {
            initial: vec![0.].into(),
            period: 4.,
            steps: vec![],
            period_column: vec![1e-308],
            scale: vec![1.],
            residual: vec![1., 0.],
            error: 1.,
        };
        let err = shot
            .correction(
                0,
                &mut GmresWorkspace::default(),
                &mut StepWorkspace::default(),
            )
            .unwrap_err();
        assert!(
            err.to_string().contains("Newton period correction"),
            "{err}"
        );
    }

    #[test]
    fn autonomous_rejects_non_finite_states_before_evaluating_charges() -> Result<()> {
        let (mut sim, cfg) = oscillator(-0.9, false, 1.)?;
        let seed = sim.x.clone();
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let bad: Arc<[f64]> = vec![0., value].into();
            let err = Shot::record(&mut sim, bad.clone(), cfg.shooting.period, cfg)
                .err()
                .unwrap();
            assert!(
                err.to_string().contains("trial state at component 1"),
                "{err}"
            );
            assert_eq!(sim.x, seed);
            sim.x = bad;
            let err = AutonomousOrbit::shoot(&sim, cfg).err().unwrap();
            assert!(
                err.to_string().contains("initial state at component 1"),
                "{err}"
            );
            sim.x = seed.clone();
        }
        Ok(())
    }

    #[test]
    fn autonomous_closure_cannot_hide_non_finite_components() -> Result<()> {
        let (sim, mut cfg) = oscillator(-2., false, 1.)?;
        for (x, y) in [(0., f64::NAN), (f64::INFINITY, 0.), (-f64::MAX, f64::MAX)] {
            let err = scaled_mismatch(&[1., x], &[1., y], cfg.shooting).unwrap_err();
            assert!(err.to_string().contains("component 1"), "{err}");
        }
        // Finite states and tolerances can overflow the scale, falsely
        // reporting zero mismatch for an open orbit.
        cfg.shooting.rtol = f64::MAX;
        assert!(scaled_mismatch(&[1.], &[2.], cfg.shooting).is_err());
        let err = AutonomousOrbit::shoot(&sim, cfg).err().unwrap();
        assert!(
            err.to_string()
                .contains("non-finite autonomous shooting scale"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn autonomous_shoot_restores_the_live_native_image_on_success_and_failure() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe {
            b.load_osdi_library(crate::mock_fixture::mock_mos())?;
        }
        let drain = b.node("d");
        b.resistor(drain, GROUND, 1.);
        b.add_osdi_instance("mos4", &[], &[], &[], &[drain, GROUND, GROUND, GROUND], 27.)?;
        let (sim, cfg) = oscillator_on(b, -0.9, false, 1.)?;

        // Leave the live native arena at a bias different from the accepted mark.
        let mut bias = sim.x.to_vec();
        bias[drain.0] = 0.75;
        sim.circuit.transient_jacobians(sim.time, &bias)?;
        let entry = sim.circuit.native_snapshot().unwrap();
        for (swing, succeeds) in [(cfg.min_swing, true), (3., false)] {
            let shot = AutonomousOrbit::shoot(
                &sim,
                AutonomousShooting {
                    min_swing: swing,
                    ..cfg
                },
            );
            assert_eq!(shot.is_ok(), succeeds, "{:?}", shot.err());
            let restored = sim.circuit.native_snapshot().unwrap();
            assert_eq!(entry[0].1.epoch(), restored[0].1.epoch());
            assert_eq!(entry[0].1.prev_solve(), restored[0].1.prev_solve());
        }
        Ok(())
    }

    #[test]
    fn harmonic_seed_recovers_open_coarse_shot() -> Result<()> {
        let (sim, mut cfg) = oscillator(-0.7, false, 0.2)?;
        cfg.shooting.max_newton = 2;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        assert!(orbit.closure_error <= 1. && (orbit.period / TAU - 1.).abs() < 0.001);
        Ok(())
    }

    #[test]
    fn nonlinear_charge_period_column_matches_normalized_mesh_difference() -> Result<()> {
        let (mut sim, mut cfg) = oscillator(-0.8, true, 1.)?;
        cfg.intervals = 5;
        let period = 1.25;
        // Test dPhi/dT at a nonzero absolute start and away from closure.
        sim.time = 3.;
        let mark = sim.snapshot()?;
        let make = |t| Shot::record(&mut sim.replay(&mark)?, sim.x.clone(), t, cfg);
        let shot = make(period)?;
        let eps = 1e-5;
        let plus = make(period * (1. + eps))?;
        let minus = make(period * (1. - eps))?;
        for (i, &column) in shot.period_column.iter().enumerate() {
            let fd = (plus.steps.last().unwrap().state[i] - minus.steps.last().unwrap().state[i])
                / (2. * eps);
            assert!((column - fd).abs() < 1e-7, "{column} vs {fd}");
        }
        Ok(())
    }

    #[test]
    fn phase_adjoint_satisfies_physical_border() -> Result<()> {
        let (sim, cfg) = oscillator(-0.8, true, 1.)?;
        // Away from the limit cycle Phi need not have a unit eigenvalue.
        // Use a nonzero probe index so the section column is observable.
        let mark = sim.snapshot()?;
        let shot = Shot::record(&mut sim.replay(&mark)?, sim.x.clone(), 1.25, cfg)?;
        let probe = Node(1);
        let p0 = shot.phase_adjoint(probe)?;
        let normalization: f64 = p0
            .iter()
            .zip(&shot.period_column)
            .map(|(p, c)| p * c / shot.period)
            .sum();
        assert!((normalization - 1.).abs() < 1e-9);
        // Test against forward products independently of Step::reverse_into.
        let mut tangent = vec![1., 0.];
        let mut work = StepWorkspace::default();
        for step in &shot.steps {
            step.forward(&mut tangent, &mut work, |_, _| {});
        }
        let phi_t_p0_0: f64 = tangent.iter().zip(&p0).map(|(v, p)| v * p).sum();
        assert!((p0[0] - phi_t_p0_0).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn shooting_flicker_ppv_matches_hb_and_cubic_slope() -> Result<()> {
        let solve = |workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let x = b.node("x");
            let y = b.node("y");
            b.capacitor(x, GROUND, 1.);
            b.capacitor(y, GROUND, 1.);
            // v1_x = -y on the unit circle. The modulated projection
            // -y(1-y/2) has DC coefficient 1/4 and bands at ±1 and ±2.
            b.device(Box::new(Hopf([x, y], 0.2, |v| crate::PowerLaw {
                pwr: (1. - v[1] / 2.).powi(2),
                exp: 1.,
            })));
            b.ic(y, -1.);
            let sim = Simulator::new(
                b.build()?,
                Config {
                    osdi_workers: workers,
                    ..Config::default()
                },
                vec![],
                false,
            )?;
            let c = &sim.circuit;
            let hb = c.harmonic_balance_auto(crate::AutoHb {
                probe: (x, GROUND),
                frequency_band_hz: (0.8 / TAU, 1.2 / TAU),
                harmonics: 5,
                initial_amplitude: 0.05,
            })?;
            let orbit = AutonomousOrbit::shoot(
                &sim,
                AutonomousShooting {
                    shooting: Shooting {
                        period: TAU,
                        max_newton: 8,
                        atol: 1e-10,
                        rtol: 1e-8,
                    },
                    intervals: 128,
                    probe: x,
                    v_cross: 0.,
                    min_swing: 1.,
                    mesh_rtol: 0.001,
                },
            )?;
            assert!(orbit.phase_noise_at(0.).is_err());
            let mut bits = Vec::new();
            for df in [1e-8, 1e-7, 0.04] {
                let reference = c.hb_auto_pnoise_at(&hb, df)?;
                let point = orbit.phase_noise_at(df)?;
                let psd = point.flicker_phase_psd;
                assert!(
                    (psd / reference.flicker_phase_psd - 1.).abs() < 1e-3,
                    "{point:?} vs {reference:?}"
                );
                if df < 1e-6 {
                    assert!((psd * df.powi(3) * (4. * TAU).powi(2) - 1.).abs() < 1e-3);
                }
                bits.push([psd, point.phase_psd, point.l_dbc_per_hz].map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(solve(1)?, solve(20)?);
        Ok(())
    }

    #[test]
    fn phase_diffusion_rejects_repelling_cycle() -> Result<()> {
        let (sim, cfg) = oscillator(-1., false, -0.05)?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        assert!(orbit.require_stable().is_err());
        let err = orbit.phase_diffusion().unwrap_err();
        assert!(err.to_string().contains("transverse Floquet"), "{err}");
        Ok(())
    }

    #[test]
    fn phase_diffusion_rejects_flicker_active_on_part_of_the_cycle() -> Result<()> {
        let (sim, cfg) = oscillator(-1., false, 1.)?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        let err = orbit.phase_diffusion().unwrap_err();
        assert!(err.to_string().contains("nonzero device flicker"), "{err}");
        Ok(())
    }

    #[test]
    fn lorentzian_handles_extreme_linewidths_and_invalid_inputs() -> Result<()> {
        let tiny = PhaseDiffusion {
            f0_hz: 1e-150,
            c: 1e-150,
        };
        assert!((tiny.l_dbc_per_hz(1.)? + 4500.).abs() < 1e-10);
        let peak = 4500. - 20. * std::f64::consts::PI.log10();
        assert!((tiny.l_dbc_per_hz(0.)? - peak).abs() < 1e-10);
        for (carrier, diffusion, offset) in [
            (0., 0., 1.),
            (-1., 1., 1.),
            (f64::INFINITY, 1., 0.),
            (1., -1., 0.),
            (1., f64::NAN, 0.),
            (1., 0., -1.),
        ] {
            assert!(PhaseDiffusion {
                f0_hz: carrier,
                c: diffusion
            }
            .l_dbc_per_hz(offset)
            .is_err());
        }
        assert_eq!(
            PhaseDiffusion { f0_hz: 1., c: 0. }.l_dbc_per_hz(0.)?,
            f64::NEG_INFINITY
        );
        Ok(())
    }

    #[test]
    fn parallel_rlc_phase_diffusion_matches_thermal_noise() -> Result<()> {
        const C: f64 = 200e-12;
        const L: f64 = 50e-9;
        const R: f64 = 4e3;
        const A: f64 = 0.7;
        // A noiseless radial restoring force stabilizes the tank energy.
        // In (v, sqrt(L/C)*i) coordinates it leaves d(theta)/dt constant,
        // so the exact voltage PPV is a sinusoid with amplitude 1/(omega*C*A)
        // for injected current. The only noisy component is the parallel R.
        struct Restore([Node; 2]);
        impl crate::DeviceEval for Restore {
            fn noise_capability(&self) -> crate::NoiseCapability {
                crate::NoiseCapability::WhiteOnly
            }
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn is_time_invariant(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
                Ok(vec![])
            }
            fn evaluate(
                &self,
                pt: &crate::EvalPoint<'_>,
                s: &mut crate::LocalStamp,
            ) -> crate::EvalFlags {
                let (v, i) = (pt.x[0], pt.x[1]);
                let alpha = 0.2 / (L * C).sqrt();
                let radial = (v * v + (L / C) * i * i) / (A * A) - 1.;
                let dv = 2. * v / (A * A);
                let di = 2. * (L / C) * i / (A * A);
                s.clear(2);
                s.f.copy_from_slice(&[C * alpha * v * radial, -L * alpha * i * radial]);
                s.jf.copy_from_slice(&[
                    C * alpha * (radial + v * dv),
                    C * alpha * v * di,
                    -L * alpha * i * dv,
                    -L * alpha * (radial + i * di),
                ]);
                Default::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let v = b.node("tank");
        let out = b.node("probe");
        let i = b.inductor(v, GROUND, L);
        b.capacitor(v, GROUND, C);
        b.resistor(v, GROUND, R);
        b.vccs(v, GROUND, v, GROUND, -1. / R);
        b.device(Box::new(Restore([v, i])));
        // Algebraic voltage probe makes the full MNA charge Jacobian singular.
        b.vcvs(out, GROUND, v, GROUND, 1.);
        b.ic(i, -A * (C / L).sqrt());
        let circuit = b.build()?;
        let nominal_hz = 1. / (TAU * (L * C).sqrt());
        let hb = circuit.harmonic_balance_auto(crate::AutoHb {
            probe: (v, GROUND),
            frequency_band_hz: (0.8 * nominal_hz, 1.2 * nominal_hz),
            harmonics: 5,
            initial_amplitude: 0.05,
        })?;
        let hb_noise = circuit.hb_auto_pnoise(&hb)?;
        let sim = Simulator::new(circuit, Config::default(), vec![], false)?;
        let orbit = AutonomousOrbit::shoot(
            &sim,
            AutonomousShooting {
                shooting: Shooting {
                    period: TAU * (L * C).sqrt(),
                    max_newton: 8,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
                intervals: 96,
                probe: out,
                v_cross: 0.,
                min_swing: A,
                mesh_rtol: 0.001,
            },
        )?;
        let noise = orbit.phase_diffusion()?;
        let linear = orbit.phase_noise_at(1e5)?;
        assert_eq!(linear.flicker_phase_psd, 0.);
        let white = 2. * noise.c * (noise.f0_hz / 1e5).powi(2);
        assert!((linear.phase_psd / white - 1.).abs() < 1e-12);
        for df in [1e4, 1e5, 1e6] {
            let expected =
                10. * (1.380649e-23 * 300.15 / (R * C * C * A * A * (TAU * df).powi(2))).log10();
            let actual = noise.l_dbc_per_hz(df)?;
            let spectral = hb_noise.l_dbc_per_hz(df)?;
            assert!(
                (spectral - actual).abs() <= 0.2,
                "HB {spectral} vs shooting {actual}"
            );
            eprintln!("parallel RLC at {df} Hz: {actual:.6} vs {expected:.6} dBc/Hz");
            assert!((actual - expected).abs() <= 0.1, "{actual} vs {expected}");
        }
        let half_width = std::f64::consts::PI * noise.f0_hz.powi(2) * noise.c;
        let peak = noise.l_dbc_per_hz(0.)?;
        assert!((peak - noise.l_dbc_per_hz(half_width)? - 10. * 2_f64.log10()).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn slow_amplitude_correction_precedes_section_verification() -> Result<()> {
        let (sim, mut cfg) = oscillator(-0.87, false, 0.005)?;
        cfg.shooting.period = TAU;
        cfg.shooting.atol = 0.01;
        cfg.intervals = 96;
        cfg.min_swing = 1.9;
        let mark = sim.snapshot()?;
        let shot = Shot::record(&mut sim.replay(&mark)?, sim.x.clone(), TAU, cfg)?;
        assert!(shot.error <= 1. && shot.verify_section(cfg, 1).is_err());
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        assert!(orbit.newton_iterations > 0);
        Ok(())
    }

    #[test]
    fn shooting_rejects_registered_norton_ports() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        b.norton_port(p, None, 1e-4, 0.)?;
        let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period: 1.,
                max_newton: 1,
                atol: 1e-6,
                rtol: 1e-5,
            },
            probe: p,
            v_cross: 0.,
            min_swing: 0.1,
            intervals: 8,
            mesh_rtol: 0.01,
        };
        for failure in [
            ForcedOrbit::shoot(&sim, cfg.shooting).err(),
            AutonomousOrbit::shoot(&sim, cfg).err(),
        ] {
            assert!(failure.unwrap().to_string().contains("Norton"));
        }
        Ok(())
    }

    #[test]
    fn verifies_fundamental_and_rejects_wrong_section_or_mesh() -> Result<()> {
        let (mut sim, cfg) = oscillator(-0.9, false, 1.)?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        assert!((orbit.period / TAU - 1.).abs() < 0.001);
        assert_eq!(sim.time, 0.);
        for (m, (t, _)) in orbit.samples().enumerate() {
            assert_eq!(t, orbit.period * (m as f64 / (2 * cfg.intervals) as f64));
        }
        let rejection = |s: &Simulator, cfg| {
            AutonomousOrbit::shoot(s, cfg)
                .err()
                .expect("accepted invalid orbit")
                .to_string()
        };
        let mut twice = cfg;
        twice.shooting.period *= 2.;
        assert!(rejection(&sim, twice).contains("found 2"));
        assert!(rejection(
            &sim,
            AutonomousShooting {
                mesh_rtol: 1e-10,
                ..cfg
            }
        )
        .contains("mesh disagreement"));
        let (falling, _) = oscillator(1., false, 1.)?;
        assert!(rejection(&falling, cfg).contains("rising crossing"));
        let (dc, _) = oscillator(0., false, 1.)?;
        assert!(rejection(&dc, cfg).contains("DC"));
        sim.config.method = Method::BackwardEuler;
        assert!(rejection(&sim, cfg).contains("TR-BDF2"));
        Ok(())
    }

    #[test]
    fn pss_gmres_closes_a_long_rc_line() -> Result<()> {
        let endpoint = |sections: usize, load: &str| -> Result<f64> {
            use std::fmt::Write;
            let mut deck = String::from(
                "V1 in 0 SIN(0 1 1meg)\nR0 in a 100\nD1 a x0 dd\nCj x0 0 1p\n.model dd d is=1e-14\n",
            );
            for i in 1..=sections {
                writeln!(deck, "R{i} x{} x{i} 1k\nC{i} x{i} 0 1n", i - 1).unwrap();
            }
            writeln!(deck, "Rt x{sections} 0 {load}").unwrap();
            let circuit = crate::parse_netlist(&deck)?;
            let x0 = circuit.node("x0").unwrap().0;
            let config = Config {
                initial_step: 5e-9,
                max_step: 5e-9,
                adaptive: false,
                ..Config::default()
            };
            let sim = Simulator::new(circuit, config, vec![], false)?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1e-6,
                    max_newton: 10,
                    atol: 1e-9,
                    rtol: 1e-7,
                },
            )?;
            assert!(orbit.closure_error() <= 1.);
            let end = orbit.samples().last().unwrap().1[x0];
            Ok(end)
        };
        // At 1 MHz only DC reaches the last seventy sections.
        let reference = endpoint(30, "71k")?;
        assert!(reference > 0.3);
        assert!((endpoint(100, "1k")? - reference).abs() < 1e-7);
        Ok(())
    }

    #[test]
    fn shooting_cold_diode_limits_a_nearly_open_junction() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        b.capacitor(v, GROUND, 1e-7);
        b.current(GROUND, v, crate::Source::Dc(1e-3));
        b.diode(v, GROUND, 1e-15, 0.025);
        let period = 1. / 1048576.;
        let sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::BackwardEuler,
                initial_step: period / 32.,
                max_step: period / 32.,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            false,
        )?;
        // There is no AC drive to step. The initial tangent suggests a
        // multi-gigavolt correction, but the fixed point is the DC drop.
        let cfg = Shooting {
            period,
            max_newton: 8,
            atol: 1e-10,
            rtol: 1e-7,
        };
        assert!(ForcedOrbit::shoot(
            &sim,
            Shooting {
                max_newton: 0,
                ..cfg
            }
        )
        .is_err());
        let orbit = ForcedOrbit::shoot(&sim, cfg)?;
        let expected = 0.025 * 1e12_f64.ln_1p();
        assert!(orbit.closure_error() <= 1.);
        assert!(orbit
            .samples()
            .all(|(_, x)| (x[v.0] - expected).abs() < 1e-7));
        assert_eq!(sim.voltage(v), 0.);
        Ok(())
    }

    #[test]
    fn shooting_cold_bjt_mixer_closes_bit_exactly() -> Result<()> {
        use crate::{AnalyticWaveform, Bjt, BjtModel, BjtType, Source};
        let f = 1048576.;
        let period = 1. / f;
        let h = period / 32.;
        let mut b = CircuitBuilder::new();
        let [base, out, rail] = ["base", "out", "rail"].map(|name| b.node(name));
        b.voltage(rail, GROUND, Source::Dc(3.));
        b.resistor(rail, out, 1000.);
        b.bjt(Bjt::new(
            BjtType::Npn,
            [out, base, GROUND, GROUND],
            BjtModel::default(),
            300.15,
        )?);
        // The base changes very little per period at cutoff. Mixing the
        // second and third harmonics produces a collector tone at f.
        let cap = 1e-7;
        b.capacitor(base, GROUND, cap);
        for (dc, swing, harmonic) in [(1e-5, 0.04, 3.), (0., 0.02, 2.)] {
            let args = [dc, cap * TAU * f * swing, harmonic * f];
            b.current(
                GROUND,
                base,
                Source::Analytic(AnalyticWaveform::parse("sin", &args, h, period)?),
            );
        }
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    method: Method::BackwardEuler,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    osdi_workers,
                    ..Config::default()
                },
                vec![],
                false,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period,
                    max_newton: 8,
                    atol: 1e-10,
                    rtol: 1e-7,
                },
            )?;
            assert_eq!(sim.time, 0.);
            assert_eq!(sim.voltage(base), 0.);
            assert!(orbit.closure_error() <= 1.);
            let mut dc = 0.;
            let mut mixed = Complex64::default();
            let mut previous = 0.;
            for (t, x) in orbit.samples().skip(1) {
                let weight = (t - previous) / period;
                dc += x[out.0] * weight;
                mixed += phase(-f, t) * (x[out.0] * weight);
                previous = t;
            }
            // With beta=100 the 10 uA mean base current drops 1 V across Rc.
            assert!((dc - 2.).abs() < 1e-5, "{dc}");
            assert!(mixed.abs() > 0.03, "{mixed:?}");
            let bits: Vec<_> = orbit
                .samples()
                .flat_map(|(t, x)| {
                    std::iter::once(t.to_bits()).chain(x.iter().map(|v| v.to_bits()))
                })
                .collect();
            Ok((
                orbit.newton_iterations(),
                orbit.closure_error().to_bits(),
                bits,
            ))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn shoots_nonlinear_charge_from_a_cold_capacitor() -> Result<()> {
        // Manufacture I(t)=dQ(v(t))/dt+Gv(t) for a known periodic solution.
        let v = |t: f64| 0.5 + 0.2 * (TAU * t).cos();
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.resistor(out, GROUND, 5.);
            b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 0.4, 0.7));
            b.smooth_current(GROUND, out, move |t| {
                let x = v(t);
                let dx = -0.2 * TAU * (TAU * t).sin();
                let ddx = -0.2 * TAU * TAU * (TAU * t).cos();
                let c = 0.4 + 2.1 * x * x;
                (c * dx + 0.2 * x, c * ddx + 4.2 * x * dx * dx + 0.2 * dx)
            });
            let h = 1. / 512.;
            let sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    ..Config::default()
                },
                vec![],
                false,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1.,
                    max_newton: 10,
                    atol: 1e-9,
                    rtol: 1e-7,
                },
            )?;
            assert!(orbit.newton_iterations() > 1);
            assert_eq!(sim.time, 0.);
            for (t, x) in orbit.samples() {
                assert!(
                    (x[out.0] - v(t)).abs() < 0.003,
                    "{method:?} at {t}: {} vs {}",
                    x[out.0],
                    v(t)
                );
            }
        }
        Ok(())
    }
}
