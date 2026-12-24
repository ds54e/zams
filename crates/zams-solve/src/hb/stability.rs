//! Floquet test on the supplied Fourier orbit. Propagate charge perturbations
//! so algebraic voltages and branch currents do not introduce unit multipliers.
use super::{parallel, AutoHbDiagnostic, Circuit, HarmonicBalance, Jacobian, Z};
use crate::{
    api::AmsError,
    error,
    linear::Matrix,
    passive::{eigen, eigen_block, eigen_blocks},
    sparse_lu::CscPattern,
    Node, Result, GROUND,
};
use std::collections::BTreeMap;
use std::sync::{Arc, Weak};

#[path = "floquet.rs"]
mod floquet;
use floquet::{propagate, StepScratch};

#[path = "poles.rs"]
mod poles;
use poles::check_poles;

// A failed decay certificate is not evidence of growth. Keep that
// distinction typed until the caller chooses its publication policy.
#[derive(Clone, Debug)]
enum Failure {
    Growing(AmsError),
    Unresolved(AmsError),
}

type Assessment<T> = std::result::Result<T, Failure>;

impl From<AmsError> for Failure {
    fn from(e: AmsError) -> Self {
        Self::Unresolved(e)
    }
}

impl Failure {
    fn into_error(self) -> AmsError {
        match self {
            Self::Growing(e) | Self::Unresolved(e) => e,
        }
    }
}

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Growing(e) | Self::Unresolved(e) => e.fmt(f),
        }
    }
}

struct WavePort {
    input: Node,
    launch: Vec<(Node, f64)>,
    group: usize,
}

fn wave_ports(c: &Circuit) -> Result<Vec<WavePort>> {
    let mut ports = BTreeMap::new();
    c.core.for_each_delay_stamp(|_, stamp| {
        for &(row, col, gain) in stamp {
            if col != GROUND {
                ports
                    .entry(row.0)
                    .or_insert_with(Vec::new)
                    .push((col, gain));
            }
        }
        Ok(())
    })?;
    // Each directional delay acts independently. A passive scattering
    // channel may mix all its ports, but its total power gain is at most one.
    let mut ports: Vec<_> = ports
        .into_iter()
        .enumerate()
        .map(|(group, (row, launch))| WavePort {
            input: Node(row),
            launch,
            group,
        })
        .collect();
    let delay_count = ports.len();
    for (index, channel) in c.channels.iter().enumerate() {
        ports.extend(channel.waves.iter().map(|&wave| WavePort {
            input: wave,
            launch: vec![(wave, 1.)],
            group: delay_count + index,
        }));
    }
    Ok(ports)
}

// For each independent propagation operator, bound its incident L2 norm in
// terms of the emitted norms. If a power of this nonnegative gain matrix
// contracts, a cascade is stable even with unity gain at an internal junction.
fn wave_contraction(bound: &[Vec<f64>]) -> bool {
    let mut gain = vec![1.; bound.len()];
    for _ in 0..=bound.len() {
        gain = bound
            .iter()
            .map(|row| row.iter().zip(&gain).map(|(a, b)| a * b).sum())
            .collect();
        if gain.iter().all(|&g| g < 1. - 1e-12) {
            return true;
        }
    }
    false
}

const MAX_DENSE_ORDER: usize = 256;
const GROWTH_TOL: f64 = 1e-9;
const NOISE_REQUIRES_DECAY: &str =
    "HB PNoise requires a stable orbit with all Floquet multipliers inside the unit circle";
const MAX_WAVE_ORDER: usize = 64;
const MAX_STEP_BYTES: usize = 32 * 1024 * 1024;
const MAX_DENSE_WORK: u128 = 1 << 36;
const MAX_SPARSE_DENSE_WORK: u128 = 1 << 28;

// Publication runs at every sweep point. Keep its cumulative budget
// separate from strict noise certification and its sparse fallback.
// Also bound long common periods even for a single charge row.
const MAX_DRIVEN_ORDER: usize = 64;
const MAX_DRIVEN_WORK: u128 = 1 << 25;
const MAX_DRIVEN_SAMPLES: usize = 1 << 15;

fn check_driven_work(order: usize, samples: usize) -> Result<()> {
    if order > MAX_DRIVEN_ORDER
        || samples > MAX_DRIVEN_SAMPLES
        || (order as u128).pow(3) * samples as u128 > MAX_DRIVEN_WORK
    {
        return Err(error("driven Floquet test exceeds the dense work limit"));
    }
    Ok(())
}

// Budget the full MNA pencil (including possible dense LU fill), assembly
// and solve vectors, plus charge maps and eigensolver scratch per worker.
fn batch_size(n: usize, sample: &Jacobian, workers: usize, count: usize) -> Result<usize> {
    let dim = sample.0.dim() as u128;
    let slots = sample.0.nnz() as u128 + sample.1.nnz() as u128;
    let bytes = 128 * (n as u128).pow(2) + 32 * dim * dim + 128 * slots + 256 * dim;
    let capacity = MAX_STEP_BYTES as u128 / bytes.max(1);
    if capacity == 0 {
        return Err(error(
            "HB Floquet stability undecidable above the step memory limit",
        ));
    }
    Ok(workers.min(count).min(capacity as usize))
}

fn check_mesh(sample: &Jacobian, count: usize) -> Result<()> {
    let dim = sample.0.dim() as u128;
    let slots = sample.0.nnz() as u128 + sample.1.nnz() as u128;
    // Both sparse matrices, per-row storage and synthesized phase states.
    if count as u128 * (256 + 64 * dim + 16 * slots) > 256 * 1024 * 1024 {
        return Err(error(
            "HB Floquet stability undecidable above the refined mesh memory limit",
        ));
    }
    Ok(())
}

fn check_lumped_work(n: usize, total_samples: usize) -> Result<()> {
    // n has passed the dense order check. Widen the mesh count before multiplying.
    if (n as u128).pow(3) * total_samples as u128 > MAX_DENSE_WORK {
        return Err(error(
            "HB Floquet stability undecidable above the dense work limit",
        ));
    }
    Ok(())
}

fn charge_rows(samples: &[Jacobian]) -> Vec<usize> {
    let dim = samples[0].0.dim();
    (0..dim)
        .filter(|&i| {
            samples
                .iter()
                .any(|(_, c)| c.row(i).iter().any(|&(_, v)| v != 0.))
        })
        .collect()
}

fn sparse_needed(n: usize, sample: &Jacobian, count: usize) -> bool {
    n > MAX_DENSE_ORDER
        || batch_size(n, sample, 1, count).is_err()
        || check_mesh(sample, count).is_err()
        || check_lumped_work(n, count).is_err()
}

// Exclude strictly dissipative RC blocks before applying the Cayley map.
// For fixed C >= 0, E = x^T C x / 2 satisfies E' = -x^T G(t) x.
// Strict diagonal dominance of sym(G) - gamma C with positive diagonal bounds
// every finite multiplier by exp(-gamma / f0), even for singular C.
// Zero-energy algebraic directions are not dynamical modes. This avoids
// mapping them (and very fast poles) to -1 without dropping a genuine
// growing pole near -1 on the basis of its magnitude.
fn uncertified_blocks(samples: &[Jacobian], pinned: &[bool], f0: f64) -> Result<Vec<Vec<usize>>> {
    let dim = samples[0].0.dim();
    // Use the union over all phases: the period map is block triangular
    // in the same order, so a certified block can be omitted throughout.
    // A grounded ideal source fixes the incremental voltage. Its KCL
    // determines only the unused branch current. Omitting the voltage
    // isolates the algebraic branch instead of connecting all its loads.
    let mut graph = Matrix::new(dim);
    for (g, c) in samples {
        for i in 0..dim {
            for &(j, v) in g.row(i).iter().chain(c.row(i)) {
                if v != 0. && !pinned[i] && !pinned[j] {
                    graph.add(i, j, 1.);
                }
            }
        }
    }
    let blocks = CscPattern::from_matrix(&graph)?.pattern.diagonal_blocks();
    let mut owner = vec![0; dim];
    for (k, block) in blocks.iter().enumerate() {
        for &i in block {
            owner[i] = k;
        }
    }
    let cap = &samples[0].1;
    let mut certified = vec![true; blocks.len()];
    let mut radius = vec![0.; dim];
    for (g, c) in samples {
        radius.fill(0.);
        for i in 0..dim {
            for &(j, v) in g.row(i) {
                if i != j && owner[i] == owner[j] {
                    radius[i] += 0.5 * v.abs();
                    radius[j] += 0.5 * v.abs();
                }
            }
        }
        for i in 0..dim {
            let k = owner[i];
            if !certified[k] {
                continue;
            }
            let mut off = 0.;
            for &(j, v) in c.row(i) {
                if i != j && owner[j] == k {
                    certified[k] &= v == c.get(j, i);
                    off += v.abs();
                }
            }
            let d = c.get(i, i);
            // Row-wise Gershgorin bounds for C and sym(G) - gamma C.
            let margin = 1e-8 * f0 * (d + off);
            certified[k] &= cap.row(i) == c.row(i)
                && d >= off
                && g.get(i, i) > radius[i] * (1. + 64. * f64::EPSILON) + margin;
        }
    }
    Ok(blocks
        .into_iter()
        .enumerate()
        .filter_map(|(k, block)| (!certified[k] && !pinned[block[0]]).then_some(block))
        .collect())
}

// A large circuit can still have small diagonal pencils. Resolve those
// locally, including the sign of stiff poles before implicit propagation.
// Keep only the leading roots for the mesh comparison, as in Arnoldi.
fn sparse_spectrum(
    samples: &[Jacobian],
    rows: &[usize],
    f0: f64,
    pinned: &[bool],
    shunts: &[Option<f64>],
    driven: Option<&[bool]>,
    constant: bool,
) -> Assessment<(Vec<Z>, bool)> {
    let dim = samples[0].0.dim();
    let mut local = vec![usize::MAX; dim];
    let mut remaining = Vec::new();
    let mut non_dissipative = vec![false; samples.len()];
    let mut values = Vec::new();
    let mut resolved = true;
    let mut work = 0u128;
    for block in uncertified_blocks(samples, pinned, f0)? {
        let n = block.len();
        if !block.iter().any(|i| rows.binary_search(i).is_ok()) {
            continue;
        }
        let (g0, c0) = &samples[0];
        let fixed = samples[1..].iter().all(|(g, c)| {
            block
                .iter()
                .all(|&i| g.row(i) == g0.row(i) && c.row(i) == c0.row(i))
        });
        let count = if fixed { 1 } else { samples.len() };
        let cost = (n as u128).pow(3) * count as u128;
        if n > MAX_DENSE_ORDER || work + cost > MAX_SPARSE_DENSE_WORK {
            if !constant {
                for (sample_idx, (g, c)) in samples.iter().enumerate() {
                    if !non_dissipative[sample_idx] && !block_dissipative(g, c, &block) {
                        non_dissipative[sample_idx] = true;
                    }
                }
            }
            remaining.extend(block.into_iter().filter(|i| rows.binary_search(i).is_ok()));
            continue;
        }
        work += cost;
        for (j, &i) in block.iter().enumerate() {
            local[i] = j;
        }
        let restrict = |matrix: &Matrix| {
            let mut out = Matrix::new(n);
            for (r, &i) in block.iter().enumerate() {
                for &(j, v) in matrix.row(i) {
                    if local[j] != usize::MAX && v != 0. {
                        out.add(r, local[j], v);
                    }
                }
            }
            out
        };
        let pencil: Vec<_> = samples[..count]
            .iter()
            .map(|(g, c)| (restrict(g), restrict(c)))
            .collect();
        let storage = charge_rows(&pencil);
        // Coupling to a pinned voltage becomes a shunt in the local pencil.
        let local_shunts: Vec<_> = block
            .iter()
            .map(|&i| {
                shunts[i].map(|s| {
                    s - c0
                        .row(i)
                        .iter()
                        .filter(|&&(j, _)| local[j] == usize::MAX)
                        .map(|&(_, v)| v)
                        .sum::<f64>()
                })
            })
            .collect();
        if fixed {
            check_poles(&pencil[0], &storage, &local_shunts, f0, true, &mut work)?;
            resolved &= !driven.is_some_and(|mask| storage.iter().any(|&i| mask[block[i]]));
        } else {
            for sample in &pencil {
                check_poles(
                    sample,
                    &storage,
                    &local_shunts,
                    f0 * count as f64,
                    false,
                    &mut work,
                )?;
            }
            let mask = driven.map(|mask| block.iter().map(|&i| mask[i]).collect::<Vec<_>>());
            let (roots, evidence) =
                multipliers(&pencil, &storage, f0, &[], mask.as_deref(), false, 1)?;
            values.extend(roots);
            resolved &= evidence;
        }
        for i in block {
            local[i] = usize::MAX;
        }
    }
    remaining.sort_unstable();
    let check_samples: Vec<usize> = non_dissipative
        .into_iter()
        .enumerate()
        .filter_map(|(i, flagged)| flagged.then_some(i))
        .collect();
    values.extend(sparse_midpoint(
        samples,
        &remaining,
        f0,
        constant,
        &check_samples,
    )?);
    values.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
    values.truncate(8);
    Ok((values, resolved))
}

// Certify that every finite generalized eigenvalue of (G + s C) on `block` at
// a single frozen sample has Re(s) < 0, using either:
// 1. Gershgorin row dominance of G with nonnegative diagonal C on `block`, or
// 2. Lyapunov energy: symmetric diagonally dominant C >= 0 and strictly
//    diagonally dominant sym(G) > 0 on `block`.
fn block_dissipative(g: &Matrix, c: &Matrix, block: &[usize]) -> bool {
    let dim = g.dim();
    let mut in_block = vec![false; dim];
    for &i in block {
        in_block[i] = true;
    }
    // Clause 1: diagonal C >= 0 and strictly row-diagonally dominant G.
    let diag_c_row_dom_g = block.iter().all(|&i| {
        let c_diag = c.get(i, i);
        let c_is_diag = c_diag >= 0.
            && c.row(i)
                .iter()
                .all(|&(j, v)| j == i || !in_block[j] || v == 0.);
        if !c_is_diag {
            return false;
        }
        let row_off: f64 = g
            .row(i)
            .iter()
            .filter(|&&(j, _)| j != i && in_block[j])
            .map(|&(_, v)| v.abs())
            .sum();
        g.get(i, i) > row_off * (1. + 64. * f64::EPSILON)
    });
    if diag_c_row_dom_g {
        return true;
    }
    // Clause 2: symmetric diagonally dominant C >= 0 and sym(G) > 0.
    let mut radius = vec![0.; dim];
    for &i in block {
        for &(j, v) in g.row(i) {
            if i != j && in_block[j] {
                radius[i] += 0.5 * v.abs();
                radius[j] += 0.5 * v.abs();
            }
        }
    }
    for &i in block {
        let mut off = 0.;
        for &(j, v) in c.row(i) {
            if i != j && in_block[j] {
                if v != c.get(j, i) {
                    return false;
                }
                off += v.abs();
            }
        }
        let d = c.get(i, i);
        if !(d >= off && g.get(i, i) > radius[i] * (1. + 64. * f64::EPSILON)) {
            return false;
        }
    }
    true
}

// Only irreducible blocks beyond the local QR budget still need the
// midpoint action. Without a frozen-pole check, backward Euler could
// spuriously damp a growing mode, and midpoint maps fast growing poles near -1
// where decay elsewhere in the period could hide them. Reverse both operations
// and phase order for the transpose.
fn sparse_midpoint(
    samples: &[Jacobian],
    rows: &[usize],
    f0: f64,
    constant: bool,
    non_dissipative_samples: &[usize],
) -> Result<Vec<Z>> {
    let dim = samples[0].0.dim();
    let alpha = 2. * f0 * samples.len() as f64;
    let mut pool = crate::adjoint::LuTemplatePool::new();
    let mut factors = Vec::new();
    let mut bytes = 0u128;
    for (g, c) in samples {
        let lu = pool.linearize(g, c, alpha, &[])?.into_stored();
        bytes += 40 * dim as u128 + 16 * lu.nnz() as u128;
        if bytes > 8 << 30 {
            return Err(error("HB PNoise sparse factor memory limit"));
        }
        factors.push(lu);
    }
    // Even when all storage is certified, factor the full pencils above
    // to check regularity of the remaining algebraic constraints.
    if rows.is_empty() {
        return Ok(vec![]);
    }
    let mut work = vec![0.; dim];
    let mut rhs = vec![0.; dim];
    // For time-varying blocks that fail sample-wise dissipativity, certify
    // each non-dissipative frozen pencil before composing the period map:
    // any frozen pole with Re(s) >= 0 maps to |m(s)| >= 1 under Cayley.
    if !constant {
        for &sample_idx in non_dissipative_samples {
            let c = &samples[sample_idx].1;
            let factor = &factors[sample_idx];
            let frozen = crate::floquet::checked_multipliers(rows.len(), |v, transpose| {
                let mut x = v.to_vec();
                rhs.fill(0.);
                if transpose {
                    for (&r, &a) in rows.iter().zip(&x) {
                        for &(col, b) in c.row(r) {
                            rhs[col] += a * b;
                        }
                    }
                    factor.solve_transpose(&mut rhs, &mut work);
                    for (&r, a) in rows.iter().zip(&mut x) {
                        *a = 2. * alpha * rhs[r] - *a;
                    }
                } else {
                    for (&r, &a) in rows.iter().zip(&x) {
                        rhs[r] = alpha * a;
                    }
                    factor.solve(&mut rhs, &mut work);
                    for (&r, a) in rows.iter().zip(&mut x) {
                        *a = 2. * c.row(r).iter().map(|&(col, b)| rhs[col] * b).sum::<f64>() - *a;
                    }
                }
                x
            })
            .map_err(|_| {
                error("HB Floquet stability undecidable: unresolved frozen mode on large time-varying block")
            })?;
            if frozen.values.iter().any(|z| z.abs() >= 1. - 1e-9) {
                return Err(error(
                    "HB Floquet stability undecidable: non-decaying frozen mode on large time-varying block",
                ));
            }
        }
    }
    let mut apply = |v: &[f64], transpose: bool| {
        let mut x = v.to_vec();
        for j in 0..samples.len() {
            let i = if transpose { samples.len() - 1 - j } else { j };
            let c = &samples[i].1;
            rhs.fill(0.);
            if transpose {
                for (&r, &a) in rows.iter().zip(&x) {
                    for &(col, b) in c.row(r) {
                        rhs[col] += a * b;
                    }
                }
                factors[i].solve_transpose(&mut rhs, &mut work);
                for (&r, a) in rows.iter().zip(&mut x) {
                    *a = 2. * alpha * rhs[r] - *a;
                }
            } else {
                for (&r, &a) in rows.iter().zip(&x) {
                    rhs[r] = alpha * a;
                }
                factors[i].solve(&mut rhs, &mut work);
                for (&r, a) in rows.iter().zip(&mut x) {
                    *a = 2. * c.row(r).iter().map(|&(col, b)| rhs[col] * b).sum::<f64>() - *a;
                }
            }
        }
        x
    };
    let values = match crate::floquet::checked_multipliers(rows.len(), &mut apply) {
        Ok(spectrum) => spectrum.values,
        Err(crate::api::AmsError::FloquetUnresolved(_)) if constant && rows.len() <= 512 => {
            let m = rows.len();
            let mut basis = vec![0.; m];
            let mut cols = Vec::with_capacity(m);
            let mut one_norm = 0_f64;
            for j in 0..m {
                basis[j] = 1.;
                let col = apply(&basis, false);
                basis[j] = 0.;
                let sum: f64 = col.iter().map(|v| v.abs()).sum();
                if !sum.is_finite() {
                    return Err(error("non-finite sparse midpoint multiplier"));
                }
                one_norm = one_norm.max(sum);
                cols.push(col);
            }
            if constant && one_norm < 1. - 1e-9 {
                vec![Z::new(one_norm, 0.)]
            } else {
                let phi: Vec<Vec<Z>> = (0..m)
                    .map(|i| cols.iter().map(|col| Z::new(col[i], 0.)).collect())
                    .collect();
                let mut roots = eigen(phi)?;
                roots.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
                roots
            }
        }
        Err(e) => return Err(e),
    };
    if constant && values.iter().any(|z| z.abs() >= 1. - 1e-9) {
        return Err(error("HB PNoise requires decaying continuous-time poles; unresolved or unstable sparse pencil"));
    }
    Ok(values)
}

fn driven_rows(
    samples: &[Jacobian],
    ports: &[WavePort],
    total_samples: usize,
) -> Result<Vec<usize>> {
    let rows = charge_rows(samples);
    let n = rows.len();
    if ports.is_empty() && sparse_needed(n, &samples[0], total_samples) {
        return Ok(rows);
    }
    let limit = if ports.is_empty() {
        MAX_DENSE_ORDER
    } else {
        MAX_WAVE_ORDER
    };
    if n.max(ports.len()) > limit {
        return Err(error(
            "HB Floquet stability undecidable above the dense dimension limit",
        ));
    }
    if ports.is_empty() {
        check_lumped_work(n, total_samples)?;
    }
    Ok(rows)
}

// For b = alpha/(alpha-s), Re(s)/alpha = 1 - Re(b)/|b|².
// Require a positive margin beyond both the tolerance and QR roundoff.
fn growing_pole(b: Z, tolerance: f64) -> bool {
    (1. - tolerance) * b.norm2() > b.re + 64. * f64::EPSILON * b.abs()
}

// A voltage constraint between charge rows gives the step map an exact
// nullspace. QR can return those algebraic modes on either side of zero.
// Only the diagonal block passed to QR contributes to its backward error.
// An isolated scalar is already an eigenvalue, however small it is.
fn any_step_mode(step: &[Vec<Z>], reject: impl Fn(Z) -> bool) -> Result<bool> {
    for block in eigen_blocks(step) {
        if let [i] = block[..] {
            let z = step[i][i];
            if !z.is_finite() {
                return Err(error("non-finite Floquet step eigenvalue"));
            }
            if z != Z::default() && reject(z) {
                return Ok(true);
            }
            continue;
        }
        let map = if block.len() == step.len() {
            step.to_vec()
        } else {
            block
                .iter()
                .map(|&i| block.iter().map(|&j| step[i][j]).collect())
                .collect()
        };
        let norm = map
            .iter()
            .map(|row| row.iter().map(|z| z.abs()).sum::<f64>())
            .fold(0., f64::max);
        let zero = 64. * f64::EPSILON * norm.min(1.);
        for z in eigen_block(map)? {
            if !z.is_finite() {
                return Err(error("non-finite Floquet step eigenvalue"));
            }
            if z.abs() > zero && reject(z) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

impl Circuit {
    // Nonzero eigenvalues of alpha C(G+alpha C)^-1 are alpha/(alpha-s).
    // Zero modes are algebraic constraints, not infinite growth rates.
    pub(crate) fn growth_resolved(&self, t: f64, x: &[f64], h: f64) -> Result<bool> {
        let pencil = self.transient_jacobians(t, x)?;
        let rows = charge_rows(std::slice::from_ref(&pencil));
        if rows.is_empty() {
            return Ok(true);
        }
        if rows.len() > MAX_DENSE_ORDER {
            // Bound Re(s) < 0.5/h without forming a dense step matrix.
            // Shifting G by 0.5 C/h moves the growth threshold to zero.
            // Reverse negative flux rows in both matrices so the energy
            // test sees positive inductances. Row signs leave poles intact.
            let (g, c) = pencil;
            let mut shifted = Matrix::new(x.len());
            let mut storage = Matrix::new(x.len());
            for i in 0..x.len() {
                let sign = if c.get(i, i) < 0. { -1. } else { 1. };
                for &(j, v) in g.row(i) {
                    shifted.add(i, j, sign * v);
                }
                for &(j, v) in c.row(i) {
                    storage.add(i, j, sign * v);
                }
            }
            shifted.add_scaled(&storage, 0.5 / h);
            let pinned = self.pinned_supplies(x.len());
            let remaining = uncertified_blocks(&[(shifted, storage)], &pinned, 0.)?;
            // Purely algebraic diagonal blocks carry no finite poles.
            return Ok(remaining.iter().flatten().all(|i| rows.binary_search(i).is_err()));
        }
        let mut step = StepScratch::new(x.len(), rows.len(), 0);
        let mut alpha = h.recip();
        if step.driven(&pencil, &rows, &[], alpha, alpha).is_err() {
            alpha *= 2.;
            step.driven(&pencil, &rows, &[], alpha, alpha)?;
        }
        Ok(!any_step_mode(&step.charge, |b| {
            growing_pole(b, 0.5 / (alpha * h))
        })?)
    }
}

fn check_resolved_step(step: &[Vec<Z>], count: usize) -> Result<()> {
    if any_step_mode(step, |z| {
        (z - Z::new(1., 0.)).norm2() * count as f64 > 0.25
            && z.norm2() >= z.re - 32. * f64::EPSILON * z.abs()
    })? {
        return Err(error(
            "HB Floquet stability undecidable for an unresolved non-decaying mode",
        ));
    }
    Ok(())
}

// The union of directed charge transfers is block triangular on every phase
// of this mesh. Only entries inside a diagonal block affect its multipliers.
struct ChargeBlocks {
    first: Vec<Vec<Z>>,
    linked: Vec<Vec<bool>>,
    deviation: Vec<Vec<f64>>,
}

impl ChargeBlocks {
    fn new(n: usize) -> Self {
        Self {
            first: Vec::new(),
            linked: vec![vec![false; n]; n],
            deviation: vec![vec![0.; n]; n],
        }
    }

    fn observe(&mut self, map: &[Vec<Z>]) {
        if self.first.is_empty() {
            self.first = map.to_vec();
        }
        for (i, row) in map.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                self.linked[i][j] |= v != Z::default();
                self.deviation[i][j] = self.deviation[i][j].max((v.re - self.first[i][j].re).abs());
            }
        }
    }

    fn resolved(&self, rows: &[usize], driven: Option<&[bool]>) -> Assessment<bool> {
        let mut graph = Matrix::new(rows.len());
        for (i, row) in self.linked.iter().enumerate() {
            for (j, &edge) in row.iter().enumerate() {
                if edge {
                    graph.add(i, j, 1.);
                }
            }
        }
        for block in CscPattern::from_matrix(&graph)?.pattern.diagonal_blocks() {
            let mut changed = false;
            for &i in &block {
                let mut row_changed = false;
                for &j in &block {
                    let base = self.first[i][j].re;
                    row_changed |= self.deviation[i][j] > 64. * f64::EPSILON * base.abs();
                }
                changed |= row_changed;
                if !row_changed && driven.is_some_and(|d| d[rows[i]]) {
                    return Ok(false);
                }
            }
            if changed {
                continue;
            }
            // For a constant pencil b = alpha/(alpha-s). A finite pole
            // decays exactly when |b|² < Re(b), independent of mesh damping.
            let map: Vec<_> = block
                .iter()
                .map(|&i| block.iter().map(|&j| self.first[i][j]).collect())
                .collect();
            if any_step_mode(&map, |b| b.norm2() >= b.re - 64. * f64::EPSILON * b.abs())? {
                let reason = error(NOISE_REQUIRES_DECAY);
                if any_step_mode(&map, |b| growing_pole(b, GROWTH_TOL))? {
                    return Err(Failure::Growing(reason));
                }
                return Err(reason.into());
            }
        }
        Ok(true)
    }
}

// With the remote waves disconnected, d(delta q)/dt = -G delta x,
// delta q = C delta x. A backward Euler step in charge coordinates is
// B = alpha C (G + alpha C)^-1. Only rows that ever store charge are needed.
//
// For a constant pencil, G must be invertible on a stable regular DAE.
// The nonzero eigenvalues of C G^-1 are -1/s for the finite poles of
// G + s C. Restricting to charge rows removes the other zero eigenvalues.
fn multipliers(
    samples: &[Jacobian],
    rows: &[usize],
    f0: f64,
    ports: &[WavePort],
    driven: Option<&[bool]>,
    constant: bool,
    workers: usize,
) -> Assessment<(Vec<Z>, bool)> {
    if rows.is_empty() && ports.is_empty() {
        return Ok((Vec::new(), true));
    }
    let n = rows.len();
    let alpha = if constant {
        0.
    } else {
        samples.len() as f64 * f0
    };
    let mut phi = vec![vec![0.; n]; n];
    for (i, row) in phi.iter_mut().enumerate() {
        row[i] = 1.;
    }
    let groups = ports.last().map_or(0, |p| p.group + 1);
    let mut bound = vec![vec![0_f64; groups]; groups];
    let mut directly_contractive = true;
    let mut blocks = ChargeBlocks::new(n);
    let workers = if ports.is_empty() { workers } else { 1 };
    let batch_size = batch_size(n.max(ports.len()), &samples[0], workers, samples.len())?;
    let scale = if constant { 1. } else { alpha };
    let mut steps: Vec<_> = (0..batch_size)
        .map(|_| StepScratch::new(samples[0].0.dim(), n, ports.len()))
        .collect();
    let mut next = vec![vec![0.; n]; n];
    let mut wave_norms = vec![vec![0_f64; groups]; groups];
    for batch in samples.chunks(batch_size) {
        let steps = &mut steps[..batch.len()];
        // One slot per phase. parallel joins and reports errors in slice order.
        parallel(steps, batch_size, 1, |i, step| {
            step.driven(&batch[i], rows, ports, alpha, scale)?;
            // Backward Euler can damp a stiff growing pole. Reject unresolved
            // non-decaying frozen modes before composing the period map.
            if !constant {
                check_resolved_step(&step.charge, samples.len())?;
            }
            Ok(())
        })?;
        // Only the variational solves are independent. Compose in phase order.
        for scratch in steps {
            if !ports.is_empty() {
                let returns = &scratch.returns;
                directly_contractive &= crate::passive::sigma(returns, ports.len()) < 1. - 1e-12;
                // The Frobenius norm bounds each block's induced power-wave gain.
                // Take the maximum over the orbit before composing delayed blocks.
                for row in &mut wave_norms {
                    row.fill(0.);
                }
                for (row, out) in returns.chunks_exact(ports.len()).zip(ports) {
                    for (v, input) in row.iter().zip(ports) {
                        let norm = &mut wave_norms[out.group][input.group];
                        *norm = norm.hypot(v.re);
                    }
                }
                for (peak, sample) in bound.iter_mut().flatten().zip(wave_norms.iter().flatten()) {
                    *peak = peak.max(*sample);
                }
            }

            if constant {
                let norm = scratch
                    .charge
                    .iter()
                    .map(|row| row.iter().map(|z| z.abs()).sum::<f64>())
                    .fold(0., f64::max);
                let zero = 64. * f64::EPSILON * norm;
                for root in eigen(std::mem::take(&mut scratch.charge))? {
                    if !root.is_finite()
                        || (root.abs() > zero && root.re <= 64. * f64::EPSILON * root.abs())
                    {
                        return Err(error("HB Floquet analysis requires a stable orbit with decaying continuous-time poles").into());
                    }
                }
                break;
            }
            blocks.observe(&scratch.charge);
            propagate(&scratch.charge, &phi, &mut next);
            std::mem::swap(&mut phi, &mut next);
        }
    }
    if !directly_contractive && !wave_contraction(&bound) {
        return Err(error("HB Floquet stability undecidable for wave feedback").into());
    }
    if constant {
        return Ok((Vec::new(), true));
    }
    let matrix: Vec<Vec<_>> = phi
        .into_iter()
        .map(|row| row.into_iter().map(|x| Z::new(x, 0.)).collect())
        .collect();
    if matrix.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("non-finite HB monodromy").into());
    }
    let roots = eigen(matrix)?;
    if roots.iter().any(|mu| !mu.is_finite()) {
        return Err(error("non-finite HB Floquet multiplier").into());
    }
    Ok((roots, blocks.resolved(rows, driven)?))
}

// Pair closest complex multipliers one-to-one. The change of each root
// estimates its discretization error, including changes in phase. A newly
// discovered charge dimension requires another pair of comparable meshes.
fn radius_bounds(previous: &[Z], current: &[Z], factor: f64, floor: f64) -> (f64, f64) {
    if previous.len() != current.len() {
        return (0., f64::INFINITY);
    }
    let mut distances: Vec<_> = previous
        .iter()
        .enumerate()
        .flat_map(|(i, &p)| {
            current
                .iter()
                .enumerate()
                .map(move |(j, &q)| ((p - q).abs(), i, j))
        })
        .collect();
    distances.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let mut used_p = vec![false; previous.len()];
    let mut used_q = vec![false; current.len()];
    let (mut lower, mut upper) = (0_f64, 0_f64);
    for (delta, i, j) in distances {
        if !used_p[i] && !used_q[j] {
            used_p[i] = true;
            used_q[j] = true;
            let uncertainty = factor * delta + floor;
            lower = lower.max(current[j].abs() - uncertainty);
            upper = upper.max(current[j].abs() + uncertainty);
        }
    }
    (lower, upper)
}

// Advance the charge perturbation through one period with a midpoint
// half-step and a BDF2 endpoint. For B = alpha C (G + alpha C)^-1,
// q_half = (2 B_quarter - I) q_start and
// q_end = B_end (4 q_half - q_start) / 3. The implicit endpoint damps
// algebraic modes even when the charge rows are linearly dependent.
fn autonomous_multipliers(
    rows: &[usize],
    shunts: &[Option<f64>],
    count: usize,
    f0: f64,
    sample: &impl Fn(f64) -> Result<Jacobian>,
) -> Result<(Z, Vec<Z>)> {
    let n = rows.len();
    // Keep sparse charge actions in phase order. Resolve every local
    // mode before retaining the action, including fast growing modes
    // that an implicit integrator could otherwise damp.
    let mut bytes = 0usize;
    let mut actions = Vec::with_capacity(2 * count);
    let dim = shunts.len();
    let mut work = 0;
    let mut scratch = StepScratch::new(dim, n, 0);
    let mut step = |site: usize, alpha| -> Result<()> {
        let theta = std::f64::consts::TAU * (site % (4 * count)) as f64 / (4 * count) as f64;
        let (g, c) = sample(theta)?;
        // The initial charge subspace must cover every sampled storage row.
        if (0..dim)
            .any(|i| rows.binary_search(&i).is_err() && c.row(i).iter().any(|&(_, v)| v != 0.))
        {
            return Err(error("unresolved autonomous Floquet charge subspace"));
        }
        let pencil = (g, c);
        check_poles(&pencil, rows, shunts, alpha, false, &mut work).map_err(Failure::into_error)?;
        scratch.autonomous(&pencil, rows, alpha)?;
        check_resolved_step(&scratch.charge, count)?;
        let mut offsets = vec![0];
        let mut entries = Vec::new();
        for row in &scratch.charge {
            entries.extend(
                row.iter()
                    .enumerate()
                    .filter(|(_, v)| v.re != 0.)
                    .map(|(j, v)| (j, v.re)),
            );
            offsets.push(entries.len());
        }
        bytes += offsets.capacity() * size_of::<usize>()
            + entries.capacity() * size_of::<(usize, f64)>();
        if bytes > 256 * 1024 * 1024 {
            return Err(error("autonomous Floquet refined mesh memory limit"));
        }
        actions.push((offsets, entries));
        Ok(())
    };
    for i in 0..count {
        step(4 * i + 1, 4. * count as f64 * f0)?;
        step(4 * i + 4, 3. * count as f64 * f0)?;
    }
    let mut history = vec![0.; n];
    let mut apply = |v: &[f64]| {
        let mut q = v.to_vec();
        for (stage, (offsets, entries)) in actions.iter().enumerate() {
            let product = |i: usize, x: &[f64]| {
                entries[offsets[i]..offsets[i + 1]]
                    .iter()
                    .map(|&(j, a)| a * x[j])
                    .sum::<f64>()
            };
            if stage % 2 == 0 {
                for (i, h) in history.iter_mut().enumerate() {
                    *h = (8. * product(i, &q) - 5. * q[i]) / 3.;
                }
            } else {
                for (i, x) in q.iter_mut().enumerate() {
                    *x = product(i, &history);
                }
            }
        }
        q
    };
    // When all modes fit in the requested eight, applying the map to
    // coordinate vectors avoids the change of basis and retains the
    // established column-wise rounding of the full spectrum.
    let mut roots = if n <= 8 {
        let mut columns = Vec::with_capacity(n);
        for j in 0..n {
            let mut axis = vec![0.; n];
            axis[j] = 1.;
            columns.push(apply(&axis).into_iter().map(|x| Z::new(x, 0.)).collect());
        }
        eigen(columns)?
    } else {
        crate::floquet::projected_values(n, n, 24, |v| Ok(apply(v)))
            .map_err(|e| error(e.to_string()))?
    };
    if roots.iter().any(|z| !z.is_finite()) {
        return Err(error("non-finite autonomous Floquet multiplier"));
    }
    let one = Z::new(1., 0.);
    let neutral = (0..roots.len())
        .min_by(|&i, &j| (roots[i] - one).abs().total_cmp(&(roots[j] - one).abs()))
        .unwrap();
    let phase = roots.swap_remove(neutral);
    Ok((phase, roots))
}

// A pair unresolved by time stepping is eligible for spectral deflation
// only when both meshes isolate it and bound every other root strictly.
#[derive(Debug)]
pub(super) enum AutonomousMesh {
    Resolved(f64),
    UnresolvedPair,
}

pub(super) fn check_autonomous(
    samples: &[Jacobian],
    shunts: &[Option<f64>],
    f0: f64,
    refine_margin: bool,
    sample: impl Fn(f64) -> Result<Jacobian>,
) -> Result<AutonomousMesh> {
    let rows = charge_rows(samples);
    if rows.is_empty() {
        return Err(error("empty autonomous Floquet charge dimension"));
    }
    batch_size(rows.len(), &samples[0], 1, 1)?;
    let spectrum = |count| autonomous_multipliers(&rows, shunts, count, f0, &sample);
    let mut count = (samples.len() / 4).max(64);
    let mut previous = spectrum(count)?;
    let one = Z::new(1., 0.);
    // Coprime refinements sample different phases. Stream both implicit
    // stages so refinement does not retain a mesh of dense Jacobians.
    loop {
        count = 2 * count + 1;
        let (phase, transverse) = spectrum(count)?;
        let roundoff = 32. * f64::EPSILON * count as f64;
        let phase_error = (phase - previous.0).abs() * 2. + roundoff;
        let (lower, upper) = radius_bounds(&previous.1, &transverse, 2., roundoff);
        if lower >= 1. {
            return Err(AutoHbDiagnostic::Squegging
                .error("unstable transverse Floquet multiplier on autonomous HB orbit"));
        }
        // Resolve a single real +1 multiplier separately from every other
        // multiplier, including a second neutral or nearly neutral mode.
        let phase_offset = (phase - one).abs();
        if phase.im.abs() <= roundoff
            && phase_offset <= 1e-6
            && phase_offset <= phase_error + 1e-9
            && upper + phase_offset + phase_error < 1.
        {
            let radius = transverse.iter().map(|z| z.abs()).fold(0., f64::max);
            // Resolving the sign of a small gap can leave percent-level
            // error in its value. Refine a reported margin further, without
            // changing where an unresolved pair goes to HB deflation.
            if !refine_margin || upper - lower <= 1e-3 * (1. - radius) || count >= 8192 {
                return Ok(AutonomousMesh::Resolved(radius));
            }
            previous = (phase, transverse);
            continue;
        }
        if count >= 4096 {
            // O(N^-2) phase lag can turn the two slow real roots into a
            // complex conjugate pair. Never discard a third near-unit root.
            let outside = |phase: Z, roots: &[Z], n: usize| {
                let near = |z: Z| (z - one).abs() <= 128. / (n as f64).powi(2);
                let rest: Vec<_> = roots.iter().copied().filter(|&z| !near(z)).collect();
                (near(phase) && rest.len() + 1 == roots.len()).then_some(rest)
            };
            if let (Some(a), Some(b)) = (
                outside(previous.0, &previous.1, count / 2),
                outside(phase, &transverse, count),
            ) {
                if radius_bounds(&a, &b, 2., roundoff).1 < 1. {
                    return Ok(AutonomousMesh::UnresolvedPair);
                }
            }
            if count >= 16384 {
                break;
            }
        }
        previous = (phase, transverse);
    }
    Err(error(
        "autonomous transverse Floquet stability undecidable near the unit circle",
    ))
}

#[derive(Debug)]
pub(in crate::circuit) struct Certificate {
    core: Weak<crate::circuit::Core>,
    channels: Weak<[crate::passive::Channel]>,
    orbit: HarmonicBalance,
    noise: bool,
    result: Assessment<()>,
}

// A device can distinguish the sign of zero in a synthesized bias. Match
// every coefficient bit, including the imaginary parts of zero harmonics.
pub(super) fn same_orbit(a: &HarmonicBalance, b: &HarmonicBalance) -> bool {
    a.frequency_hz.to_bits() == b.frequency_hz.to_bits()
        && a.harmonics.len() == b.harmonics.len()
        && a.harmonics.iter().zip(&b.harmonics).all(|(x, y)| {
            x.len() == y.len()
                && x.iter().zip(y).all(|(u, v)| {
                    u.re.to_bits() == v.re.to_bits() && u.im.to_bits() == v.im.to_bits()
                })
        })
}

fn check_assessment(
    c: &Circuit,
    orbit: &HarmonicBalance,
    fine: &[Jacobian],
    coarse: &[Jacobian],
    refine: impl Fn(usize) -> Result<Vec<Jacobian>>,
) -> Assessment<()> {
    cached(c, orbit, true, |workers| {
        let driven = orbit_driven_blocks(c, orbit, &fine[0])?;
        let ports = wave_ports(c)?;
        certify(
            fine,
            coarse,
            driven.as_ref(),
            orbit.frequency_hz,
            Boundary {
                ports: &ports,
                circuit: Some(c),
            },
            workers,
            refine,
        )
    })
}

pub(super) fn check(
    c: &Circuit,
    orbit: &HarmonicBalance,
    fine: &[Jacobian],
    coarse: &[Jacobian],
    refine: impl Fn(usize) -> Result<Vec<Jacobian>>,
) -> Result<()> {
    check_assessment(c, orbit, fine, coarse, refine).map_err(Failure::into_error)
}

// Noise requires a strict certificate on its conversion grids. A driven
// result published with a warning must never satisfy that requirement.
fn cached(
    c: &Circuit,
    orbit: &HarmonicBalance,
    noise: bool,
    evaluate: impl FnOnce(usize) -> Assessment<()>,
) -> Assessment<()> {
    // Keep one sweep's certificate. Public harmonic coefficients can be
    // edited, and Circuit clones may acquire different COW model data.
    let mut workspace = c.workspace.lock().unwrap();
    let core = Arc::downgrade(&c.core);
    let channels = Arc::downgrade(&c.channels);
    if let Some(saved) = &workspace.hb_stability {
        if saved.noise == noise
            && saved.core.ptr_eq(&core)
            && saved.channels.ptr_eq(&channels)
            && same_orbit(&saved.orbit, orbit)
        {
            return saved.result.clone();
        }
    }
    let result = evaluate(workspace.workers);
    workspace.hb_stability = Some(Certificate {
        core,
        channels,
        orbit: orbit.clone(),
        noise,
        result: result.clone(),
    });
    result
}

pub(super) fn driven(c: &Circuit, orbit: &HarmonicBalance, local: &Circuit) -> Result<()> {
    publish(cached(c, orbit, false, |workers| {
        assess_driven(c, orbit, local, workers, None)
    }))
}

// A load changes the variational pencil independently of the Fourier
// coefficients. Never reuse the unloaded circuit's certificate here.
pub(super) fn loaded(
    c: &Circuit,
    orbit: &HarmonicBalance,
    local: &Circuit,
    load: super::load_pull::Boundary,
    gamma: &[Z],
) -> Result<()> {
    let workers = c.workspace.lock().unwrap().workers;
    publish(assess_driven(c, orbit, local, workers, Some((load, gamma))))
}

fn assess_constant_forced(c: &Circuit, dc: Jacobian, period: f64) -> Assessment<()> {
    let rows = charge_rows(std::slice::from_ref(&dc));
    if rows.is_empty() {
        return Ok(());
    }
    let peak = |m: &Matrix, i| m.row(i).iter().map(|&(_, v)| v.abs()).fold(0., f64::max);
    let rate = rows
        .iter()
        .filter_map(|&i| {
            let rate = peak(&dc.0, i) / peak(&dc.1, i);
            rate.is_normal().then_some(rate)
        })
        .fold(period.recip(), f64::min);
    certify(
        &[dc],
        &[],
        None,
        rate,
        Boundary {
            circuit: Some(c),
            ports: &[],
        },
        1,
        |_| unreachable!("constant shooting pencil"),
    )
}

impl Circuit {
    pub(crate) fn require_forced_stability(
        &self,
        start: f64,
        period: f64,
        steps: &[(f64, &[f64])],
        sample_state: impl Fn(f64) -> Vec<f64>,
        mesh_decay: impl FnOnce() -> Result<bool>,
    ) -> Result<()> {
        // Numerical damping of BE/TR-BDF2 can hide fast RHP poles or a
        // lossless pair even when nonlinear elements are present. Certify
        // continuous-time poles and refined Floquet growth along the orbit.
        let assess = || -> Assessment<()> {
            if !self.traits().nonlinear() {
                let state = steps
                    .first()
                    .map(|s| s.1.to_vec())
                    .unwrap_or_else(|| sample_state(start));
                let dc = self.transient_jacobians(start, &state)?;
                return assess_constant_forced(self, dc, period);
            }
            if steps.is_empty() {
                return Ok(());
            }
            let floating = floating_bjt_charge(self);
            let mut initial_samples: Vec<Jacobian> = steps
                .iter()
                .map(|&(t, x)| self.transient_jacobians(t, x))
                .collect::<Result<_>>()?;
            let plan = FloatingPlan::build(&floating, &initial_samples);
            plan.apply_all(&mut initial_samples)?;
            let rows = charge_rows(&initial_samples);
            if rows.is_empty() {
                return Ok(());
            }
            let (g0, c0) = &initial_samples[0];
            let differs = |(g, c): &Jacobian| {
                (0..g.dim()).any(|i| g.row(i) != g0.row(i) || c.row(i) != c0.row(i))
            };
            if !initial_samples.iter().any(differs) {
                return assess_constant_forced(
                    self,
                    initial_samples.into_iter().next().unwrap(),
                    period,
                );
            }
            let eval_pencil = |t: f64, x: &[f64]| -> Result<Jacobian> {
                let mut j = self.transient_jacobians(t, x)?;
                plan.apply_one(&mut j)?;
                Ok(j)
            };
            let n = rows.len();
            let f0 = period.recip();
            let workers = self.workspace.lock().unwrap().workers;
            let driven = shooting_driven_blocks(self, steps, &initial_samples[0])?;
            let intrinsic = self.core.layouts.is_empty()
                && self.core.devices.len()
                    == self.core.diode_charge_count
                        + self.core.mos1_group.len()
                        + self.core.bjts.len();
            let mask = if intrinsic { None } else { driven.as_ref() };
            if n > 16 {
                let template = initial_samples[0].clone();
                let sample = |m: usize| -> Result<Vec<Jacobian>> {
                    if m > MAX_DRIVEN_SAMPLES {
                        return Err(error(
                            "forced shooting Floquet test exceeds the sparse sample limit",
                        ));
                    }
                    check_mesh(&template, m)?;
                    (0..m)
                        .map(|j| {
                            let t = start + period * (j as f64 / m as f64);
                            let x = sample_state(t);
                            eval_pencil(t, &x)
                        })
                        .collect()
                };
                // Screen every accepted shooting step so short growth windows on
                // the accepted mesh can never hide between uniform refinement
                // samples, then pass a strictly uniform mesh to `certify`.
                {
                    let shunts = self.capacitor_shunts();
                    let pinned = self.pinned_supplies(template.0.dim());
                    let step_mask = mask.map(|slots| slots.charge_mask(&rows));
                    let (roots, _) = sparse_spectrum(
                        &initial_samples,
                        &rows,
                        f0,
                        &pinned,
                        &shunts,
                        step_mask.as_deref(),
                        false,
                    )?;
                    if roots
                        .iter()
                        .any(|z| !z.is_finite() || z.abs() >= 1. - GROWTH_TOL)
                    {
                        return Err(Failure::Growing(error(NOISE_REQUIRES_DECAY)));
                    }
                }
                let target = if n > MAX_DENSE_ORDER {
                    initial_samples.len().clamp(16, 4096)
                } else {
                    initial_samples.len().clamp(16, 64)
                };
                let fine = sample(target)?;
                let coarse = sample((fine.len() / 2).max(1))?;
                certify(
                    &fine,
                    &coarse,
                    mask,
                    f0,
                    Boundary {
                        circuit: Some(self),
                        ports: &[],
                    },
                    workers,
                    sample,
                )?;
                return match mesh_decay() {
                    Ok(true) => Ok(()),
                    Ok(false) => Err(Failure::Growing(error(NOISE_REQUIRES_DECAY))),
                    Err(e) => Err(e.into()),
                };
            }
            let shunts = self.capacitor_shunts();
            // Pole-check every accepted shooting step before downsampling so a
            // short growth window on a fine accepted mesh can never hide.
            {
                let mut step_work = 0u128;
                let step_alpha = f0 * initial_samples.len() as f64;
                for s in &initial_samples {
                    check_poles(s, &rows, &shunts, step_alpha, false, &mut step_work)?;
                }
            }
            let count = steps.len().next_power_of_two().clamp(64, 256);
            let mut order = n;
            let mut total = 0usize;
            let mut sample = |m: usize, shift: f64| -> Result<Vec<Jacobian>> {
                total += m;
                check_driven_work(order, total)?;
                check_mesh(&initial_samples[0], m)?;
                let out: Vec<Jacobian> = (0..m)
                    .map(|j| {
                        let t = start + period * ((j as f64 + shift) / m as f64);
                        let x = sample_state(t);
                        eval_pencil(t, &x)
                    })
                    .collect::<Result<_>>()?;
                order = order.max(charge_rows(&out).len());
                check_driven_work(order, total)?;
                Ok(out)
            };
            let fine = sample(count, 0.)?;
            let mut previous = log_radius(&fine, f0, &shunts, mask, false)?;
            let mut stable = false;
            let mut extrapolated = None::<f64>;
            for i in 1..=4 {
                let m = count << i;
                let current = log_radius(&sample(m, 0.5)?, f0, &shunts, mask, i == 4)?;
                if let (Some((a, _)), Some((b, resolved))) = (previous, current) {
                    let error_bound = if a == b {
                        GROWTH_TOL
                    } else {
                        4. * (b - a).abs() + GROWTH_TOL
                    };
                    if b > error_bound {
                        return Err(Failure::Growing(error(NOISE_REQUIRES_DECAY)));
                    }
                    let contracting = b < a && a < 0. && {
                        let fine_r = b.exp();
                        fine_r + 4. * (a.exp() - fine_r) + GROWTH_TOL < 1.
                    };
                    let estimate = 2. * b - a;
                    let refined = b < 0.
                        && a < b
                        && extrapolated.is_some_and(|last| {
                            estimate + 4. * (estimate - last).abs() + GROWTH_TOL < 0.
                        });
                    extrapolated = (resolved && b < 0. && a < b).then_some(estimate);
                    let decay = resolved && (b < -error_bound || contracting || refined);
                    if stable && decay {
                        return match mesh_decay() {
                            Ok(true) => Ok(()),
                            Ok(false) => Err(Failure::Growing(error(NOISE_REQUIRES_DECAY))),
                            Err(e) => Err(e.into()),
                        };
                    }
                    stable = decay;
                } else {
                    stable = false;
                    extrapolated = None;
                }
                previous = current;
            }
            Err(error(
                "forced shooting Floquet stability is numerically undecidable near the unit circle",
            )
            .into())
        };
        publish_for("forced shooting", assess())
    }
}

fn publish(result: Assessment<()>) -> Result<()> {
    publish_for("driven HB", result)
}

fn publish_for(analysis: &str, result: Assessment<()>) -> Result<()> {
    match result {
        Ok(()) => Ok(()),
        Err(Failure::Growing(_)) => Err(error(format!(
            "unstable orbit in {analysis}: Floquet multiplier magnitude exceeds one",
        ))),
        Err(Failure::Unresolved(e)) if super::is_fatal_osdi_error(&e) => Err(e),
        Err(Failure::Unresolved(e)) => Err(super::HbInputDiagnostic::StabilityUndecidable
            .error(format!("{analysis} Floquet stability: UNKNOWN ({e})"))),
    }
}

// A passive line or scattering model cannot supply net incremental
// energy. For an RC termination with fixed C >= 0, the derivative of
// total stored energy is bounded by -v^T sym(G_load) v. Full column
// rank of the port incidences rules out undamped circulating currents
// when all terminal voltages vanish.
fn dissipative_wave_load(c: &Circuit, cap: &Matrix, ports: &[WavePort]) -> bool {
    let core = &c.core;
    let g = &core.g;
    if g.dim() > MAX_DRIVEN_ORDER
        || !core.delay_taps.is_empty()
        || !core.layouts.is_empty()
        || !core.devices.is_empty()
        || !core.shorts.is_empty()
        || c.traits().nl_charge
        || core.has_negative_capacitance
    {
        return false;
    }
    let waves: Vec<_> = ports.iter().map(|p| p.input.0).collect();
    let nodes: Vec<_> = (0..g.dim()).filter(|i| !waves.contains(i)).collect();
    // Built-in junctions add a nonnegative differential conductance.
    // They must not touch the private wave variables.
    if core
        .diodes
        .iter()
        .any(|d| waves.contains(&d.p.0) || waves.contains(&d.n.0))
    {
        return false;
    }
    for i in 0..g.dim() {
        let mut off = 0.;
        for &(j, v) in cap.row(i) {
            if v != 0. && (waves.contains(&i) || v != cap.get(j, i)) {
                return false;
            }
            if i != j {
                off += v.abs();
            }
        }
        if cap.get(i, i) < off {
            return false;
        }
    }
    // Line current columns contain the incidence directly. Power-wave
    // ports stamp I = 2a/sqrt(Z) - V/Z, a = V/sqrt(Z) - b. Undo
    // the local -1/Z stamp before checking the physical termination.
    let mut load = g.clone();
    for &w in &waves {
        if waves.iter().any(|&v| v != w && g.get(w, v) != 0.) {
            return false;
        }
        if let Some(line) = core
            .tlines
            .iter()
            .find(|line| line.currents.contains(&Node(w)))
        {
            let terms = line.wave_terms(false);
            if g.row(w).iter().any(|&(_, v)| v != 0.)
                || nodes.iter().any(|&i| {
                    let incidence: f64 = terms
                        .iter()
                        .filter(|&&(r, col, _)| r == Node(w) && col == Node(i))
                        .map(|&(_, _, v)| v)
                        .sum();
                    g.get(i, w) != incidence
                })
            {
                return false;
            }
        } else {
            if g.get(w, w) != 1. {
                return false;
            }
            for &i in &nodes {
                if g.get(i, w) != -2. * g.get(w, i) {
                    return false;
                }
                for &j in &nodes {
                    load.add(i, j, -0.5 * g.get(i, w) * g.get(w, j));
                }
            }
        }
    }
    let positive = |indices: &[usize], entry: &dyn Fn(usize, usize) -> f64| {
        let mut l = vec![vec![0.; indices.len()]; indices.len()];
        for (i, &u) in indices.iter().enumerate() {
            for (j, &v) in indices[..=i].iter().enumerate() {
                let x = entry(u, v) - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
                if i == j {
                    if !x.is_finite() || x <= 1e-10 * entry(u, u).abs() {
                        return false;
                    }
                    l[i][i] = x.sqrt();
                } else {
                    l[i][j] = x / l[j][j];
                }
            }
        }
        true
    };
    positive(&nodes, &|i, j| 0.5 * (load.get(i, j) + load.get(j, i)))
        && positive(&waves, &|i, j| {
            nodes.iter().map(|&r| g.get(r, i) * g.get(r, j)).sum()
        })
}

// A charge law can depend only on an algebraically imposed combination
// of voltages. A proportional KCL row pins that charge perturbation to
// zero. Require exact proportionality, including the product residuals:
// a tiny independent capacitance can carry an arbitrarily fast pole.
fn pinned_charge((g, c): &Jacobian, row: usize) -> bool {
    let Some(&(j, q)) = c.row(row).iter().find(|(_, x)| *x != 0.) else {
        return true;
    };
    (0..g.dim()).any(|i| {
        let v = g.get(i, j);
        i != row
            && v != 0.
            && g.row(i).iter().chain(c.row(row)).all(|&(k, _)| {
                let a = g.get(i, k);
                let b = c.get(row, k);
                let product = a * q;
                (a == 0. && b == 0.)
                    || (product.is_normal()
                        && product.abs() >= f64::MIN_POSITIVE / f64::EPSILON
                        && product == b * v
                        && a.mul_add(q, -product) == b.mul_add(v, -product))
            })
    })
}

// A floating set of charge-conserving terminals (built-in BJTs or
// charge-conserving OSDI compact models such as VBIC/HBT) has zero total
// charge, including transit-time charge. Use structural connections plus a
// purely relative per-sample cancellation check, never an absolute tolerance
// on C: a tiny physical shunt must still count. Voltage probes constrain
// voltages but do not add charge, so leave their KVL rows in G.
fn floating_bjt_charge(c: &Circuit) -> Vec<Vec<usize>> {
    let core = &c.core;
    if (core.bjts.is_empty() && core.layouts.is_empty()) || !core.shorts.is_empty() {
        return Vec::new();
    }
    let mut edges = core
        .capacitors
        .iter()
        .filter(|&&(_, _, cap)| cap != 0.)
        .map(|&(p, n, _)| (p, n))
        .collect::<Vec<_>>();
    edges.extend(c.inductor_branches().map(|b| (b, crate::GROUND)));
    for dev in &core.devices {
        if !dev.0.has_nonlinear_charge() {
            continue;
        }
        let nodes = dev.0.nodes();
        if !dev.0.charge_conserving_terminals() {
            edges.extend(nodes.iter().map(|&n| (n, crate::GROUND)));
            continue;
        }
        for (i, &p) in nodes.iter().enumerate() {
            for (j, &n) in nodes.iter().enumerate() {
                if dev.0.charge_entry(i, j) {
                    edges.push((p, n));
                }
            }
        }
    }
    for layout in core.layouts.iter() {
        layout.conserved_charge_edges(&mut edges);
    }
    super::super::floating_caps(core.init.len(), &edges)
        .into_iter()
        .filter(|group| group.len() >= 2)
        .collect()
}

fn group_charge_conserved(j: &Jacobian, group: &[usize]) -> bool {
    if group.len() < 2 {
        return false;
    }
    let mut col_sums = std::collections::BTreeMap::<usize, (f64, f64)>::new();
    for &r in group {
        for &(col, value) in j.1.row(r) {
            if value == 0. {
                continue;
            }
            let entry = col_sums.entry(col).or_insert((0., 0.));
            entry.0 += value;
            entry.1 += value.abs();
        }
    }
    !col_sums.is_empty()
        && col_sums
            .values()
            .all(|&(sum, norm)| sum.is_finite() && sum.abs() <= 64. * f64::EPSILON * norm)
}

// Orbit-constant floating-charge elimination plan. Holding both the island
// partition and the eliminated hub row fixed across every sample and every
// refinement mesh guarantees a constant invertible coordinate change (zero
// artificial projection damping when capacitances vary over the period).
struct FloatingPlan {
    eliminations: Vec<(Vec<usize>, usize)>,
}

impl FloatingPlan {
    fn build(floating: &[Vec<usize>], samples: &[Jacobian]) -> Self {
        let mut eliminations = Vec::new();
        if samples.is_empty() {
            return Self { eliminations };
        }
        let pick_hub = |sub: &[usize]| -> usize {
            *sub.iter()
                .max_by(|&&a, &&b| {
                    let peak = |r: usize| {
                        samples
                            .iter()
                            .map(|j| j.1.row(r).iter().map(|&(_, v)| v.abs()).sum::<f64>())
                            .fold(0., f64::max)
                    };
                    peak(a).total_cmp(&peak(b)).then_with(|| b.cmp(&a))
                })
                .unwrap()
        };
        for group in floating {
            if group.len() < 2 {
                continue;
            }
            // Build union nonzero charge adjacency across all samples in the orbit.
            let mut adj = vec![Vec::new(); group.len()];
            for j in samples {
                for (a, &r) in group.iter().enumerate() {
                    for &(col, value) in j.1.row(r) {
                        if value == 0. {
                            continue;
                        }
                        if let Some(b) = group.iter().position(|&n| n == col) {
                            if a != b {
                                adj[a].push(b);
                                adj[b].push(a);
                            }
                        }
                    }
                }
            }
            let mut seen = vec![false; group.len()];
            let mut subs = Vec::new();
            for start in 0..group.len() {
                if seen[start] {
                    continue;
                }
                seen[start] = true;
                let mut stack = vec![start];
                let mut sub = Vec::new();
                while let Some(u) = stack.pop() {
                    sub.push(group[u]);
                    for &v in &adj[u] {
                        if !seen[v] {
                            seen[v] = true;
                            stack.push(v);
                        }
                    }
                }
                sub.sort_unstable();
                subs.push(sub);
            }
            let mut added_sub = false;
            if subs.len() > 1 {
                for sub in subs {
                    if sub.len() >= 2 && samples.iter().all(|j| group_charge_conserved(j, &sub)) {
                        let hub = pick_hub(&sub);
                        eliminations.push((sub, hub));
                        added_sub = true;
                    }
                }
            }
            if !added_sub && samples.iter().all(|j| group_charge_conserved(j, group)) {
                let hub = pick_hub(group);
                eliminations.push((group.clone(), hub));
            }
        }
        Self { eliminations }
    }

    fn apply_one(&self, j: &mut Jacobian) -> Result<()> {
        for (group, hub) in &self.eliminations {
            if !group_charge_conserved(j, group) {
                return Err(error(
                    "floating charge conservation violated on refined stability mesh",
                ));
            }
            let row = *hub;
            for &other in group {
                if other == row {
                    continue;
                }
                for (col, value) in j.0.row(other).to_vec() {
                    j.0.add(row, col, value);
                }
            }
            j.1.replace_row(row, Vec::new());
        }
        Ok(())
    }

    fn apply_all(&self, samples: &mut [Jacobian]) -> Result<()> {
        for j in samples {
            self.apply_one(j)?;
        }
        Ok(())
    }
}

// Scale the entire fundamental matrix, preserving the eigenvectors. Compare
// log radii across meshes: a small error in the exponent is an enormous
// absolute error in a multiplier such as exp(90).
fn log_radius(
    samples: &[Jacobian],
    f0: f64,
    shunts: &[Option<f64>],
    driven: Option<&DrivenSlots>,
    last: bool,
) -> Assessment<Option<(f64, bool)>> {
    let rows = charge_rows(samples);
    let n = rows.len();
    if n == 0 {
        return Ok(Some((f64::NEG_INFINITY, true)));
    }
    if n == 1 && samples.iter().all(|sample| pinned_charge(sample, rows[0])) {
        // Still require nonsingular algebraic equations at every phase.
        let mut step = StepScratch::new(samples[0].0.dim(), 1, 0);
        for sample in samples {
            step.driven(sample, &rows, &[], 0., 1.)?;
        }
        return Ok(Some((f64::NEG_INFINITY, true)));
    }
    let alpha = f0 * samples.len() as f64;
    let mut phi = vec![vec![0.; n]; n];
    for (i, row) in phi.iter_mut().enumerate() {
        row[i] = 1.;
    }
    let mut next = phi.clone();
    let mut step = StepScratch::new(samples[0].0.dim(), n, 0);
    let mut blocks = ChargeBlocks::new(n);
    let mut log_scale = 0.;
    let mut work = 0;
    for sample in samples {
        // A fast frozen pole requests finer sampling. Its sign alone says
        // nothing about the stability of a time-varying period.
        if let Err(e) = check_poles(sample, &rows, shunts, alpha, false, &mut work) {
            if last {
                return Err(e);
            }
            return Ok(None);
        }
        if step.driven(sample, &rows, &[], alpha, alpha).is_err()
            || any_step_mode(&step.charge, |b| {
                b.norm2() >= b.re - 64. * f64::EPSILON * b.abs()
                    && (b - Z::new(1., 0.)).abs() > 0.5 * b.abs()
            })?
        {
            return Ok(None);
        }
        blocks.observe(&step.charge);
        propagate(&step.charge, &phi, &mut next);
        let norm = next.iter().flatten().map(|x| x.abs()).fold(0., f64::max);
        if !norm.is_finite() {
            return Err(error("non-finite scaled Floquet product").into());
        }
        if norm > 0. {
            for x in next.iter_mut().flatten() {
                *x /= norm;
            }
            log_scale += norm.ln();
        }
        std::mem::swap(&mut phi, &mut next);
    }
    let mask = driven.map(|d| d.charge_mask(&rows));
    let resolved = blocks.resolved(&rows, mask.as_deref())?;
    let roots = eigen(
        phi.into_iter()
            .map(|r| r.into_iter().map(|v| Z::new(v, 0.)).collect())
            .collect(),
    )?;
    let radius = roots.iter().map(|v| v.abs()).fold(0., f64::max);
    if roots.iter().any(|v| !v.is_finite()) || radius < 64. * f64::EPSILON && log_scale > 0. {
        return Err(error("unresolved scaled Floquet spectrum").into());
    }
    Ok(Some((log_scale + radius.ln(), resolved)))
}

fn assess_driven(
    c: &Circuit,
    orbit: &HarmonicBalance,
    local: &Circuit,
    workers: usize,
    load: Option<(super::load_pull::Boundary, &[Z])>,
) -> Assessment<()> {
    let ports = wave_ports(c)?;
    let bias: Vec<_> = orbit.harmonics[0].iter().map(|z| z.re).collect();
    let mut dc = local.transient_jacobians(0., &bias)?;
    let n = charge_rows(std::slice::from_ref(&dc)).len();
    let mut order = n.max(ports.len());
    // Above the dense limit reuse the sparse block and Arnoldi
    // certificates, with their own work and memory preflights.
    let sparse = n > MAX_DENSE_ORDER && ports.is_empty();
    if !sparse {
        check_driven_work(order, 1)?;
    }
    let traits = c.traits();
    if n == 0 && ports.is_empty() && !traits.nl_charge && !traits.osdi {
        return Ok(());
    }
    if !ports.is_empty() && n != 0 && load.is_none() && dissipative_wave_load(c, &dc.1, &ports) {
        return Ok(());
    }
    if let Some((load, gamma)) = load {
        if let Err(reason) = load.stamp_incremental(&mut dc.0, gamma) {
            if !traits.nonlinear() && ports.is_empty() && n == 1 {
                let row = charge_rows(std::slice::from_ref(&dc))[0];
                if load.passive_one_port(&dc, row)? {
                    return Ok(());
                }
            }
            return Err(reason.into());
        }
    }
    let boundary = Boundary {
        circuit: Some(c),
        ports: &ports,
    };
    // Feed-forward mixing can change the off-diagonal blocks without
    // changing any pole. Test these constant diagonal pencils directly,
    // before a fast growing pole can be obscured by step damping.
    let driven = orbit_driven_blocks(c, orbit, &dc)?;
    let floating = floating_bjt_charge(c);
    if !traits.nonlinear()
        || ports.is_empty() && driven.as_ref().is_some_and(|slots| slots.rows.is_empty())
    {
        let plan = FloatingPlan::build(&floating, std::slice::from_ref(&dc));
        plan.apply_one(&mut dc)?;
        return certify(
            &[dc],
            &[],
            None,
            orbit.frequency_hz,
            boundary,
            workers,
            |_| unreachable!("constant diagonal pencils"),
        );
    }
    // A unit-frequency rotation needs > (2 pi)^2 / 0.25 steps to
    // resolve its frozen poles. Use the next radix-two mesh even at low K.
    // A projected two-tone orbit can span many harmonics of the beat.
    let k = orbit.harmonics.len() - 1;
    let count = (4 * k + 1)
        .next_power_of_two()
        .max(if sparse { 16 } else { 256 });
    let mut total = 0;
    let mut synthesize_raw =
        |x: &[Vec<Z>], n, plan: Option<&FloatingPlan>| -> Result<Vec<Jacobian>> {
            // Preflight before synthesis, then include any charge rows that
            // were invisible at DC or on the previous mesh.
            total += n;
            if !sparse {
                check_driven_work(order, total)?;
            } else if total > MAX_DRIVEN_SAMPLES {
                return Err(error("driven Floquet test exceeds the sparse sample limit"));
            }
            check_mesh(&dc, n)?;
            let samples = super::synthesize(x, n)
                .iter()
                .map(|state| {
                    if state.iter().any(|v| !v.is_finite()) {
                        return Err(error("non-finite driven Floquet bias"));
                    }
                    let mut j = local.transient_jacobians(0., state)?;
                    if let Some((load, gamma)) = load {
                        load.stamp_incremental(&mut j.0, gamma)?;
                    }
                    if let Some(plan) = plan {
                        plan.apply_one(&mut j)?;
                    }
                    Ok(j)
                })
                .collect::<Result<Vec<_>>>()?;
            order = order.max(charge_rows(&samples).len());
            if !sparse {
                check_driven_work(order, total)?;
            }
            Ok(samples)
        };
    let mut fine = synthesize_raw(&orbit.harmonics, count, None)?;
    let plan = FloatingPlan::build(&floating, &fine);
    plan.apply_all(&mut fine)?;
    let mut sample = |x: &[Vec<Z>], n| synthesize_raw(x, n, Some(&plan));
    let shifted = |n| {
        super::shifted_harmonics(
            &orbit.harmonics,
            super::TAU * std::f64::consts::FRAC_1_SQRT_2 / n as f64,
        )
    };
    if ports.is_empty() && charge_rows(&fine).len() <= 16 {
        let shunts = c.capacitor_shunts();
        // Intrinsic diode/MOS/BJT stamps can be constant at working precision
        // (e.g. cutoff). Keep the variation requirement for arbitrary laws.
        let intrinsic = c.core.layouts.is_empty()
            && c.core.devices.len()
                == c.core.diode_charge_count + c.core.mos1_group.len() + c.core.bjts.len();
        let mask = if intrinsic { None } else { driven.as_ref() };
        let radius =
            |mesh: &[Jacobian], last| log_radius(mesh, orbit.frequency_hz, &shunts, mask, last);
        let mut previous = radius(&fine, false)?;
        let mut stable = false;
        let mut extrapolated = None::<f64>;
        for i in 1..=4 {
            // Offset each refinement to avoid repeatedly sampling the
            // same zeros of a higher harmonic.
            let n = count << i;
            let current = radius(&sample(&shifted(n), n)?, i == 4)?;
            if let (Some((a, _)), Some((b, resolved))) = (previous, current) {
                let error_bound = if a == b {
                    GROWTH_TOL
                } else {
                    4. * (a - b).abs() + GROWTH_TOL
                };
                if b > error_bound {
                    return Err(Failure::Growing(error(NOISE_REQUIRES_DECAY)));
                }
                // For stiff decay the log can change by hundreds even
                // when both multipliers are below machine precision.
                // Bound the multiplier itself only if refinement makes
                // it smaller. Weakening decay can be integration damping.
                let contracting = b < a && a < 0. && {
                    let fine = b.exp();
                    fine + 4. * (a.exp() - fine) + GROWTH_TOL < 1.
                };
                // Backward Euler adds O(h) damping to lightly damped
                // oscillatory modes. Cancel that leading term and compare
                // successive Richardson estimates, also requiring two
                // successive certificates on the original decaying meshes.
                let estimate = 2. * b - a;
                let refined = b < 0.
                    && a < b
                    && extrapolated.is_some_and(|last| {
                        estimate + 4. * (estimate - last).abs() + GROWTH_TOL < 0.
                    });
                extrapolated = (resolved && b < 0. && a < b).then_some(estimate);
                let decay = resolved && (b < -error_bound || contracting || refined);
                if stable && decay {
                    return Ok(());
                }
                stable = decay;
            } else {
                stable = false;
                extrapolated = None;
            }
            previous = current;
        }
        return Err(error("Floquet log radius unresolved after mesh refinement").into());
    }
    let coarse = sample(&shifted(count / 2), count / 2)?;
    certify(
        &fine,
        &coarse,
        driven.as_ref(),
        orbit.frequency_hz,
        boundary,
        workers,
        |n| sample(&orbit.harmonics, n),
    )
}

/// Restrict the torus to the trajectory through the source phase origin.
/// The transient variational equations then have period 1/f0. No rational
/// approximation beyond arithmetic roundoff is a stability certificate.
fn qp_periodic(
    c: &Circuit,
    orbit: &super::QpHarmonicBalance,
    max_samples: usize,
) -> Result<(Circuit, HarmonicBalance)> {
    let undecidable = || {
        super::HbInputDiagnostic::StabilityUndecidable
            .error("QP stability undecidable within the common-period mesh budget")
    };
    let [f1, f2] = orbit.frequencies_hz;
    let orders = orbit.indices.iter().fold([0, 0], |[a, b], &(i, j)| {
        [a.max(i as usize), b.max(j.unsigned_abs() as usize)]
    });
    let (_, sources) = c.hb_drives([f1, f2], orders)?;
    let active = sources
        .each_ref()
        .map(|axis| axis.iter().flatten().any(|&v| v != Z::default()));
    let mut local = c.worker_clone()?;
    local.hb_instantaneous();
    let dc = orbit.harmonics[0].iter().map(|z| z.re).collect::<Vec<_>>();
    let tangent = local.transient_jacobians(0., &dc)?;
    let (f0, m, n) = match active {
        [true, false] => (f1, 1, 0),
        [false, true] => (f2, 0, 1),
        _ => {
            let mut found = None;
            for m in 1..=1_048_576 {
                let minimum = 4 * m * orders[0];
                if minimum >= max_samples || check_mesh(&tangent, minimum).is_err() {
                    break;
                }
                let n = (f2 / f1 * m as f64).round();
                if !(1. ..=1_048_576.).contains(&n) {
                    continue;
                }
                let (u, v) = (f1 * n, f2 * m as f64);
                if u.is_finite() && v.is_finite() && (u - v).abs() <= 64. * f64::EPSILON * u.max(v)
                {
                    found = Some((f1 / m as f64, m as i64, n as i64));
                    break;
                }
            }
            found.ok_or_else(undecidable)?
        }
    };
    let index = |(a, b): (i32, i32)| i64::from(a) * m + i64::from(b) * n;
    let k = orbit
        .indices
        .iter()
        .map(|&key| index(key).unsigned_abs() as usize)
        .max()
        .unwrap();
    let count = (4 * k + 1).next_power_of_two().max(64);
    if count > max_samples {
        return Err(undecidable());
    }
    check_mesh(&tangent, count).map_err(|_| undecidable())?;
    let mut harmonics = vec![vec![Z::default(); dc.len()]; k + 1];
    for (&(a, b), block) in orbit.indices.iter().zip(&orbit.harmonics) {
        if (m == 0 && a != 0) || (n == 0 && b != 0) {
            continue;
        }
        let h = index((a, b));
        for (z, &v) in harmonics[h.unsigned_abs() as usize].iter_mut().zip(block) {
            *z = if h < 0 { v.conj() } else { v };
        }
    }
    let periodic = HarmonicBalance {
        frequency_hz: f0,
        harmonics,
        fft_size: count,
    };
    Ok((local, periodic))
}

pub(super) fn driven_qp(c: &Circuit, orbit: &super::QpHarmonicBalance) -> Result<()> {
    // A purely algebraic memoryless mixer has no dynamic multiplier.
    // Noise still needs a common period for the translated sidebands.
    let ports = wave_ports(c)?;
    if !c.has_storage() && !c.traits().nl_charge && !c.traits().osdi && ports.is_empty() {
        return Ok(());
    }
    // Linear and strictly feed-forward mixing cannot move the poles.
    // Test the diagonal blocks even for incommensurate drives. Scattering
    // channels can mix ports, so retain the general guard for those.
    if c.channels.is_empty() && c.core.layouts.is_empty() {
        let mut local = c.worker_clone()?;
        local.hb_instantaneous();
        let dc = orbit.harmonics[0].iter().map(|z| z.re).collect::<Vec<_>>();
        let pencil = local.transient_jacobians(0., &dc)?;
        let driven = driven_blocks(c, &orbit.harmonics, (&pencil.0, &pencil.1), &ports)?;
        if !c.traits().nonlinear() || driven.is_some_and(|d| d.rows.is_empty()) {
            return publish(certify(
                &[pencil],
                &[],
                None,
                orbit.frequencies_hz[0],
                Boundary {
                    circuit: Some(c),
                    ports: &ports,
                },
                1,
                |_| unreachable!("constant diagonal pencils"),
            ));
        }
    }
    match qp_periodic(c, orbit, MAX_DRIVEN_SAMPLES) {
        Ok((local, periodic)) => driven(c, &periodic, &local),
        Err(e) => publish(Err(e.into())),
    }
}

pub(super) fn check_qp(c: &Circuit, orbit: &super::QpHarmonicBalance) -> Result<()> {
    let (local, periodic) = qp_periodic(c, orbit, usize::MAX)?;
    let count = periodic.fft_size;
    let sample = |n| {
        super::synthesize(&periodic.harmonics, n)
            .iter()
            .map(|state| local.transient_jacobians(0., state))
            .collect::<Result<Vec<_>>>()
    };
    let fine = sample(count)?;
    let coarse = sample(count / 2)?;
    publish_for("QP noise", check_assessment(c, &periodic, &fine, &coarse, sample))
}

struct DrivenSlots {
    rows: Vec<usize>,
    // Matched equation of an unknown -> dependent equations in the same block.
    dependents: Vec<Vec<usize>>,
}

impl DrivenSlots {
    fn charge_mask(&self, storage: &[usize]) -> Vec<bool> {
        let mut retained = vec![false; self.dependents.len()];
        for &row in storage {
            retained[row] = true;
        }
        let mut reached = vec![false; retained.len()];
        let mut pending = self.rows.clone();
        while let Some(row) = pending.pop() {
            if !std::mem::replace(&mut reached[row], true) && !retained[row] {
                // Eliminating this algebraic unknown carries the varying stamp
                // into its dependent equations. A charge row survives elimination.
                pending.extend(&self.dependents[row]);
            }
        }
        reached
    }
}

// A time-invariant device at DC bias has a constant Jacobian everywhere on
// the Fourier orbit. A pumped device can affect a pole only through a stamp
// inside a diagonal block of the structural G+sC pencil.
fn orbit_driven_blocks(
    c: &Circuit,
    orbit: &HarmonicBalance,
    (g, cap): &Jacobian,
) -> Result<Option<DrivenSlots>> {
    driven_blocks(c, &orbit.harmonics, (g, cap), &[])
}

fn shooting_driven_blocks(
    c: &Circuit,
    steps: &[(f64, &[f64])],
    (g, cap): &Jacobian,
) -> Result<Option<DrivenSlots>> {
    let mut ac = vec![false; g.dim()];
    if let Some(&(_, x0)) = steps.first() {
        for &(_, x) in steps.iter().skip(1) {
            for (driven, (&v, &v0)) in ac.iter_mut().zip(x.iter().zip(x0)) {
                *driven |= v != v0;
            }
        }
    }
    driven_blocks_for_ac(c, &ac, (g, cap), &[])
}

fn driven_blocks(
    c: &Circuit,
    harmonics: &[Vec<Z>],
    (g, cap): (&Matrix, &Matrix),
    ports: &[WavePort],
) -> Result<Option<DrivenSlots>> {
    let mut ac = vec![false; g.dim()];
    for h in harmonics.iter().skip(1) {
        for (driven, &v) in ac.iter_mut().zip(h) {
            *driven |= v != Z::default();
        }
    }
    driven_blocks_for_ac(c, &ac, (g, cap), ports)
}

fn driven_blocks_for_ac(
    c: &Circuit,
    ac: &[bool],
    (g, cap): (&Matrix, &Matrix),
    ports: &[WavePort],
) -> Result<Option<DrivenSlots>> {
    let mut slots = Matrix::new(g.dim());
    let mut mark = |row, col: Node| {
        let row = c.residual_row(row);
        if row != GROUND && col != GROUND {
            slots.add(row.0, col.0, 1.);
        }
    };
    let driven = |n: Node| n != GROUND && ac[n.0];
    for d in &c.core.diodes {
        if driven(d.p) || driven(d.n) {
            mark(d.p, d.p);
            mark(d.n, d.n);
            mark(d.p, d.n);
            mark(d.n, d.p);
        }
    }
    // The behavioral voltage-source adapter binds [ground, KVL branch,
    // controls...]. The controls are read-only, even when the adapter
    // reserves a dense terminal stencil. Keep all possible control columns
    // in the branch equation so real feedback paths still form a block.
    let voltage_laws: std::collections::BTreeSet<_> = c
        .core
        .branches
        .iter()
        .filter_map(|(name, &row)| {
            let i = c.core.kvl.binary_search_by_key(&row, |k| k.row).ok()?;
            (c.core.kvl[i].source.is_some() && !c.core.named_sources.contains_key(name))
                .then_some(row)
        })
        .collect();
    for d in &c.core.devices {
        let d = &*d.0;
        let nodes = d.nodes();
        if !d.has_constant_jacobian() && nodes.iter().copied().any(driven) {
            let voltage_law = !d.has_nonlinear_charge()
                && matches!(nodes, [GROUND, branch, ..] if voltage_laws.contains(branch));
            for (i, &row) in nodes.iter().enumerate() {
                if voltage_law && i >= 2 {
                    continue;
                }
                for (j, &col) in nodes.iter().enumerate() {
                    if d.has_nonlinear_resist() && d.resist_entry(i, j)
                        || d.has_nonlinear_charge() && d.charge_entry(i, j)
                    {
                        mark(row, col);
                    }
                }
            }
        }
    }
    for native in c.core.layouts.iter() {
        if native.rows().iter().any(|&i| ac[i]) {
            for (row, col, _) in native.entries() {
                if row != GROUND
                    && native.is_thermal_row(row.0)
                    && !ac[row.0]
                    && g.row(row.0).iter().all(|&(c, v)| c == row.0 || v == 0.)
                    && cap.row(row.0).iter().all(|&(c, v)| c == row.0 || v == 0.)
                {
                    continue;
                }
                mark(row, col);
            }
        }
    }
    if slots.nnz() == 0 {
        return Ok(None);
    }
    // The solver reserves dense terminal stencils, including unused slots.
    // Use the actual DC/linear entries plus the full declared support of
    // every pumped device, even where its derivative is zero at this phase.
    let mut graph = slots.clone();
    // Closing a delay can turn a feed-forward stamp into feedback.
    for port in ports {
        for &(col, _) in &port.launch {
            graph.add(port.input.0, col.0, 1.);
        }
    }
    for i in 0..g.dim() {
        for &(j, v) in g.row(i).iter().chain(cap.row(i)) {
            if v != 0. {
                graph.add(i, j, 1.);
            }
        }
    }
    let mut driven = DrivenSlots {
        rows: Vec::new(),
        dependents: vec![Vec::new(); g.dim()],
    };
    // Match the G+sC pencil before decomposing it. In MNA a branch
    // current can be determined by a node KCL, and the branch KVL can
    // determine the node voltage. Pairing by index would invent a feedback
    // path through an unloaded voltage source's identically zero current.
    let mut owner = vec![None; g.dim()];
    for block in crate::sparse_lu::dc_blocks(&graph)? {
        for &(row, col) in &block {
            owner[col] = Some(row);
        }
        for &(i, _) in &block {
            if slots.row(i).iter().any(|&(j, _)| owner[j].is_some()) {
                driven.rows.push(i);
            }
            for &(j, _) in graph.row(i) {
                if let Some(row) = owner[j] {
                    driven.dependents[row].push(i);
                }
            }
        }
        for (_, col) in block {
            owner[col] = None;
        }
    }
    Ok(Some(driven))
}

#[derive(Default)]
struct Boundary<'a> {
    ports: &'a [WavePort],
    circuit: Option<&'a Circuit>,
}

fn certify(
    fine: &[Jacobian],
    coarse: &[Jacobian],
    driven: Option<&DrivenSlots>,
    f0: f64,
    boundary: Boundary<'_>,
    workers: usize,
    mut refine: impl FnMut(usize) -> Result<Vec<Jacobian>>,
) -> Assessment<()> {
    let ports = boundary.ports;
    let pinned = std::cell::OnceCell::new();
    let (g0, c0) = &fine[0];
    let shunts = boundary
        .circuit
        .map_or_else(|| vec![None; g0.dim()], Circuit::capacitor_shunts);
    let spectrum = |samples: &[Jacobian], rows: &[usize], constant| {
        let mask = driven.map(|slots| slots.charge_mask(rows));
        if ports.is_empty() && sparse_needed(rows.len(), &samples[0], samples.len()) {
            let pinned = pinned.get_or_init(|| match boundary.circuit {
                Some(c) => c.pinned_supplies(g0.dim()),
                None => vec![false; g0.dim()],
            });
            sparse_spectrum(
                samples,
                rows,
                f0,
                pinned,
                &shunts,
                mask.as_deref(),
                constant,
            )
        } else {
            batch_size(rows.len().max(ports.len()), &samples[0], 1, samples.len())?;
            let mut work = (rows.len() as u128).pow(3) * samples.len() as u128;
            for sample in samples {
                let poles = check_poles(
                    sample,
                    rows,
                    &shunts,
                    f0 * samples.len() as f64,
                    constant,
                    &mut work,
                );
                // The frozen pencil disconnects delayed waves. Its poles
                // alone cannot establish growth in the closed loop.
                if ports.is_empty() {
                    poles?;
                } else {
                    poles.map_err(Failure::into_error)?;
                }
            }
            multipliers(samples, rows, f0, ports, mask.as_deref(), constant, workers)
        }
    };
    let differs =
        |(g, c): &Jacobian| (0..g.dim()).any(|i| g.row(i) != g0.row(i) || c.row(i) != c0.row(i));
    let mut varying = fine.iter().chain(coarse).any(differs);
    if driven.is_none() && !varying {
        let sample = &fine[..1];
        let rows = driven_rows(sample, ports, 1)?;
        spectrum(sample, &rows, true)?;
        return Ok(());
    }

    // Compare successive, nested meshes of the actual Fourier orbit. For
    // first-order backward Euler the difference estimates the remaining
    // fine-grid error. Leave a safety factor before deciding the sign.
    let mut count = fine.len();
    let mut total_samples = count;
    let rows = driven_rows(fine, ports, total_samples)?;

    let (mut previous, mut resolved) = spectrum(fine, &rows, false)?;
    let mut previous_stable = false;
    for _ in 0..4 {
        count *= 2;
        total_samples += count;
        if !ports.is_empty() {
            check_mesh(&fine[0], count)?;
        } else if count as u128 * (256 + 64 * g0.dim() as u128 + 16 * (g0.nnz() + c0.nnz()) as u128)
            > 8 << 30
        {
            return Err(error("HB sparse mesh memory limit").into());
        }
        let samples = refine(count)?;
        // Refinement can reveal additional charge rows.
        let rows = driven_rows(&samples, ports, total_samples)?;

        let (current, block_evidence) = spectrum(&samples, &rows, false)?;
        resolved = block_evidence;
        let floor = if sparse_needed(rows.len(), &samples[0], count) {
            1e-9
        } else {
            8. * f64::EPSILON * count as f64
        };
        let (lower, upper) = radius_bounds(&previous, &current, 4., floor);
        // A nonlinear conductance or capacitance pocket can fall between
        // all sampled phases. Identical pencils alone cannot certify decay.
        varying = varying || samples.iter().any(differs);
        // Confirm a driven pencil on a second refined mesh. A weak smooth
        // modulation and a narrow pocket can agree on the first refinement.
        if upper < 1.
            && (driven.is_none() || previous_stable)
            && resolved
            && (varying || !rows.is_empty() && ports.is_empty())
        {
            return Ok(());
        }
        if lower > 1. + GROWTH_TOL {
            return Err(Failure::Growing(error(NOISE_REQUIRES_DECAY)));
        }
        previous_stable = resolved && upper < 1.;
        previous = current;
    }
    Err(error(if varying && resolved {
        "HB Floquet stability is numerically undecidable near the unit circle"
    } else {
        "HB Floquet stability undecidable without material variation in the sampled nonlinear Jacobian"
    }).into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Matrix, CircuitBuilder, GROUND};
    use std::cell::Cell;

    // A commuting, periodically modulated rotation has exact log radius
    // equal to the mean growth. Its backward Euler damping is O(1/N).
    fn rotation(count: usize, growth: f64) -> Vec<Jacobian> {
        modulated_rotation(count, growth, 0.001)
    }

    fn modulated_rotation(count: usize, growth: f64, amplitude: f64) -> Vec<Jacobian> {
        (0..count)
            .map(|j| {
                let mut g = Matrix::new(2);
                let mut c = Matrix::new(2);
                let rate =
                    growth + amplitude * (std::f64::consts::TAU * j as f64 / count as f64).cos();
                for i in 0..2 {
                    g.add(i, i, -rate);
                    c.add(i, i, 1.);
                }
                g.add(1, 0, 1.);
                g.add(0, 1, -1.);
                (g, c)
            })
            .collect()
    }

    #[test]
    fn smooth_small_signal_driven_rotation_decays() -> Result<()> {
        let mesh = |n| modulated_rotation(n, -1., 0.0004);
        certify(
            &mesh(64),
            &mesh(32),
            Some(&DrivenSlots {
                rows: vec![0, 1],
                dependents: vec![vec![]; 2],
            }),
            1.,
            Boundary::default(),
            1,
            |n| Ok(mesh(n)),
        )
        .map_err(Failure::into_error)
    }

    #[test]
    fn algebraic_pumped_stamp_reaches_first_storage_row_in_a_ladder() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [pump, mid, near, far] = ["pump", "mid", "near", "far"].map(|name| b.node(name));
        b.diode(pump, GROUND, 1e-12, 0.025);
        for (left, right) in [(pump, mid), (mid, near), (near, far)] {
            b.resistor(left, right, 1.);
        }
        for node in [near, far] {
            b.capacitor(node, GROUND, 1.);
        }
        let c = b.build()?;
        let mut orbit = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![vec![Z::default(); 4]; 2],
            fft_size: 16,
        };
        orbit.harmonics[1][pump.0].re = 1.;
        let pencil = c.jacobians(0., &[0.; 4])?;
        let rows = charge_rows(std::slice::from_ref(&pencil));
        let mask = orbit_driven_blocks(&c, &orbit, &pencil)?
            .unwrap()
            .charge_mask(&rows);
        assert_eq!(rows, [near.0, far.0]);
        assert!(mask[near.0]);
        assert!(!mask[far.0]);
        Ok(())
    }

    #[test]
    fn refinement_resolves_margin_and_cache_tracks_orbit_edits() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for name in ["x", "y"] {
            let node = b.node(name);
            b.resistor(node, GROUND, 1.);
        }
        let circuit = b.build()?;
        let mut orbit = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![vec![Z::default(); 2]; 2],
            fft_size: 16,
        };
        let count = Cell::new(0);
        let stable = -0.005;
        let refine = |n| {
            count.set(count.get() + 1);
            Ok(rotation(n, stable))
        };
        let (fine, coarse) = (rotation(64, stable), rotation(32, stable));
        check(&circuit, &orbit, &fine, &coarse, refine)?;
        assert!(count.get() > 1);
        check(&circuit, &orbit, &fine, &coarse, |_| {
            panic!("recomputed cached Floquet spectrum")
        })?;
        for z in [Z::new(-0., 0.), Z::new(-0., -0.)] {
            orbit.harmonics[1][0] = z;
            let before = count.get();
            check(&circuit, &orbit, &fine, &coarse, refine)?;
            assert!(
                count.get() > before,
                "reused certificate across a zero sign change"
            );
        }
        orbit.harmonics[1][0].re = 1.;
        let growth = 0.005;
        let err = check(
            &circuit,
            &orbit,
            &rotation(64, growth),
            &rotation(32, growth),
            |n| Ok(rotation(n, growth)),
        )
        .unwrap_err();
        assert!(err.to_string().contains("requires a stable orbit"), "{err}");
        Ok(())
    }

    #[test]
    fn stable_rc_does_not_mask_a_growing_lc_pair() {
        // Exact exponents -0.01 and +0.0005 ± 3.5j. A feedforward
        // modulation leaves them unchanged while exercising the periodic path.
        let mesh = |count| {
            (0..count)
                .map(|i| {
                    let (mut g, c) = identity_pencil(3);
                    g.add(0, 0, -0.99);
                    g.add(1, 1, -1.0005);
                    g.add(2, 2, -1.0005);
                    g.add(1, 2, 3.5);
                    g.add(2, 1, -3.5);
                    g.add(
                        0,
                        1,
                        (std::f64::consts::TAU * i as f64 / count as f64).cos(),
                    );
                    (g, c)
                })
                .collect::<Vec<_>>()
        };
        for workers in [1, 20] {
            let err = certify(
                &mesh(65),
                &mesh(32),
                Some(&DrivenSlots {
                    rows: vec![0, 1, 2],
                    dependents: vec![vec![]; 3],
                }),
                1.,
                Boundary::default(),
                workers,
                |n| Ok(mesh(n)),
            )
            .unwrap_err();
            assert!(err.to_string().contains("undecidable"), "{err}");
        }
    }

    #[test]
    fn stable_rc_cannot_mask_a_stiff_growing_scalar() {
        let mesh = |count| {
            (0..count)
                .map(|i| {
                    let theta = std::f64::consts::TAU * i as f64 / count as f64;
                    let mut g = Matrix::new(2);
                    let mut c = Matrix::new(2);
                    g.add(0, 0, 1.);
                    g.add(1, 1, -1. - 0.25 * theta.cos());
                    c.add(0, 0, 1.);
                    c.add(1, 1, 1e-17);
                    (g, c)
                })
                .collect::<Vec<_>>()
        };
        // The second pole grows throughout the period, but backward Euler
        // maps it to a tiny negative value on both meshes.
        for workers in [1, 20] {
            let err = certify(
                &mesh(64),
                &mesh(32),
                None,
                1.,
                Boundary::default(),
                workers,
                |n| Ok(mesh(n)),
            )
            .unwrap_err();
            assert!(
                err.to_string().contains("unresolved non-decaying mode"),
                "{err}"
            );
        }
    }

    #[test]
    fn algebraic_step_roundoff_is_relative_to_the_map() -> Result<()> {
        for scale in [0.5, 1e-12] {
            // A coupled block with eigenvalues scale and z. Only a root
            // computed within this block can incur QR error at its scale.
            let step = |z| {
                let a = Z::new(0.5 * (scale + z), 0.);
                let b = Z::new(0.5 * (scale - z), 0.);
                let zero = Z::default();
                vec![
                    vec![a, b, zero],
                    vec![b, a, zero],
                    vec![zero, zero, Z::new(0.5, 0.)],
                ]
            };
            check_resolved_step(&step(-scale * f64::EPSILON), 64)?;
            assert!(check_resolved_step(&step(-scale * 1e-10), 64).is_err());
        }
        // A large off-diagonal gain must not hide a resolved growing pole.
        let mut feedforward = vec![
            vec![Z::new(0.5, 0.), Z::new(1e6, 0.)],
            vec![Z::default(), Z::new(-1e-18, 0.)],
        ];
        assert!(check_resolved_step(&feedforward, 64).is_err());
        for z in [-0., 1e-18] {
            feedforward[1][1].re = z;
            check_resolved_step(&feedforward, 64)?;
        }
        Ok(())
    }

    fn identity_pencil(n: usize) -> Jacobian {
        let mut identity = Matrix::new(n);
        for i in 0..n {
            identity.add(i, i, 1.);
        }
        (identity.clone(), identity)
    }

    fn no_refinement(_: usize) -> Result<Vec<Jacobian>> {
        unreachable!("constant pencil requested refinement")
    }

    #[test]
    fn oversized_charge_system_is_undecidable() {
        let samples = [identity_pencil(257)];
        // Sparse certification now covers the lumped pencil. A wave
        // boundary still requires the bounded dense calculation.
        certify(
            &samples,
            &samples,
            None,
            1.,
            Boundary::default(),
            1,
            no_refinement,
        )
        .unwrap();
        let ports = [WavePort {
            input: Node(0),
            launch: vec![],
            group: 0,
        }];
        let boundary = Boundary {
            ports: &ports,
            circuit: None,
        };
        let err = certify(&samples, &samples, None, 1., boundary, 1, no_refinement).unwrap_err();
        assert!(err.to_string().contains("dense dimension limit"), "{err}");
    }

    #[test]
    fn fixed_block_resolves_both_signs_across_frequency_scales() -> Result<()> {
        // det(G + s C) = (1 + s)(g + 1e-20 s) + 0.4. The slow
        // pole decays for either sign of g, the fast one only for g > 0.
        let mut g = Matrix::new(2);
        g.add(0, 0, 1.);
        g.add(0, 1, 4.);
        g.add(1, 0, -0.1);
        g.add(1, 1, 1.);
        let mut c = Matrix::new(2);
        c.add(0, 0, 1.);
        c.add(1, 1, 1e-20);
        let mut pencil = (g, c);
        for f0 in [1e-9, 1., 1e5] {
            check_poles(&pencil, &[0, 1], &[None; 2], f0, true, &mut 0)
                .map_err(Failure::into_error)?;
            pencil.0.add(1, 1, -2.);
            let err = check_poles(&pencil, &[0, 1], &[None; 2], f0, true, &mut 0).unwrap_err();
            assert!(err.to_string().contains("stable orbit"), "{err}");
            pencil.0.add(1, 1, 2.);
        }
        Ok(())
    }

    #[test]
    fn dense_constant_distinguishes_algebraic_and_fast_common_modes() -> Result<()> {
        // With no shunt the only finite pole is -2. A tiny shunt adds a
        // growing common mode, even when both assembled C matrices coincide.
        for cap in [0., 1e-20] {
            let mut b = CircuitBuilder::new();
            let [a, z] = ["a", "z"].map(|name| b.node(name));
            b.resistor(a, GROUND, 1.);
            b.resistor(z, GROUND, 1.);
            b.vccs(GROUND, z, z, GROUND, 3.);
            b.capacitor(a, z, 1.);
            b.capacitor(a, GROUND, cap);
            let circuit = b.build()?;
            let samples = [circuit.jacobians(0., &[0.; 2])?];
            let result = certify(
                &samples,
                &samples,
                None,
                1.,
                Boundary {
                    circuit: Some(&circuit),
                    ports: &[],
                },
                1,
                no_refinement,
            );
            if cap == 0. {
                result.map_err(Failure::into_error)?;
            } else {
                let err = result.unwrap_err();
                assert!(err.to_string().contains("non-decaying"), "{err}");
            }
        }
        Ok(())
    }

    #[test]
    fn sparse_event_growth_requires_a_resolved_step() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for i in 0..=MAX_DENSE_ORDER {
            let node = b.node(&format!("x{i}"));
            b.capacitor(node, GROUND, 1.);
            b.resistor(node, GROUND, 1.);
            if i == MAX_DENSE_ORDER {
                b.vccs(GROUND, node, node, GROUND, 2.);
            }
        }
        let circuit = b.build()?;
        let x = vec![0.; MAX_DENSE_ORDER + 1];
        // The last branch has a pole at +1. Coarse implicit propagation
        // alone could make it appear stable.
        assert!(!circuit.growth_resolved(0., &x, 4.)?);
        assert!(circuit.growth_resolved(0., &x, 0.25)?);
        Ok(())
    }

    #[test]
    fn sparse_rc_blocks_do_not_mask_stiff_growth_or_marginal_poles() -> Result<()> {
        let mut pencil = identity_pencil(260);
        pencil.1.add(0, 1, -1.);
        pencil.1.add(1, 0, -1.);
        pencil.1.add(2, 2, 1e-7 - 1.);
        let samples = [pencil.clone()];
        certify(
            &samples,
            &samples,
            None,
            1.,
            Boundary::default(),
            1,
            no_refinement,
        )
        .map_err(Failure::into_error)?;
        for g in [-1e15, -9., 0., 1e-12] {
            let mut bad = pencil.clone();
            bad.0.add(3, 3, g - 1.);
            let samples = [bad];
            assert!(
                certify(
                    &samples,
                    &samples,
                    None,
                    1.,
                    Boundary::default(),
                    1,
                    no_refinement
                )
                .is_err(),
                "g={g}"
            );
        }
        Ok(())
    }

    #[test]
    fn driven_lumped_limit_does_not_extend_to_wave_or_autonomous_systems() -> Result<()> {
        let samples = [identity_pencil(256)];
        certify(
            &samples,
            &samples,
            None,
            1.,
            Boundary::default(),
            20,
            no_refinement,
        )
        .map_err(Failure::into_error)?;
        let samples = [identity_pencil(65)];
        let ports = [WavePort {
            input: Node(0),
            launch: vec![],
            group: 0,
        }];
        let wave = certify(
            &samples,
            &samples,
            None,
            1.,
            Boundary {
                ports: &ports,
                circuit: None,
            },
            20,
            no_refinement,
        )
        .unwrap_err();
        assert!(wave.to_string().contains("dense dimension limit"), "{wave}");
        let auto = check_autonomous(&samples, &[None; 65], 1., false, |_| {
            Err(error("sampled autonomous pencil"))
        })
        .unwrap_err();
        assert!(
            auto.to_string().contains("sampled autonomous pencil"),
            "{auto}"
        );
        Ok(())
    }

    #[test]
    fn batch_storage_and_cumulative_refinement_work_are_bounded() -> Result<()> {
        let n = 256;
        let pencil = identity_pencil(n);
        let workers = batch_size(n, &pencil, 20, 65)?;
        assert!((1..20).contains(&workers));
        assert_eq!(batch_size(n, &pencil, 1, 65)?, 1);
        assert!(batch_size(1, &identity_pencil(2048), 20, 65).is_err());
        assert!(check_mesh(&pencil, 1 << 20).is_err());
        // At maximum order 4096 sample solves exactly exhaust the budget.
        check_lumped_work(n, 4096)?;
        assert!(check_lumped_work(n, 4097).is_err());
        Ok(())
    }

    #[test]
    fn hundred_row_radius_matches_serial_to_the_bit() -> Result<()> {
        let n = 100;
        let count = 43; // two full 20-worker batches and a short tail
        let rows: Vec<_> = (0..n).collect();
        let samples: Vec<_> = (0..count)
            .map(|k| {
                let (mut g, c) = identity_pencil(n);
                // Noncommuting shears on the two least damped rows.
                let phase = std::f64::consts::TAU * k as f64 / count as f64;
                g.add(0, 0, -0.2);
                g.add(1, 1, -0.4);
                g.add(0, 1, 0.2 * phase.sin());
                g.add(1, 0, 0.3 * phase.cos());
                (g, c)
            })
            .collect();
        let (serial, _) =
            multipliers(&samples, &rows, 1., &[], None, false, 1).map_err(Failure::into_error)?;
        assert!(serial.iter().all(|z| z.abs() > 0. && z.abs() < 1.));
        let (parallel, _) =
            multipliers(&samples, &rows, 1., &[], None, false, 20).map_err(Failure::into_error)?;
        for (a, b) in serial.iter().zip(parallel) {
            assert_eq!(
                [a.re.to_bits(), a.im.to_bits()],
                [b.re.to_bits(), b.im.to_bits()]
            );
        }
        Ok(())
    }
}
