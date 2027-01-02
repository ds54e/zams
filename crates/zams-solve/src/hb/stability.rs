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
use poles::{check_poles, check_poles_into};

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
    // A few powers need not contract in the original units (line
    // voltages and normalized nport waves can have very different gains).
    // A common positive scaling w with B w < w bounds every round trip
    // in the weighted maximum norm, independently of propagation delays.
    let mut comparison = Matrix::new(bound.len());
    for (i, row) in bound.iter().enumerate() {
        let d = (1. - 1e-12 - row[i]).next_down();
        if d <= 0. || !row.iter().all(|v| v.is_finite()) {
            return false;
        }
        comparison.add(i, i, d);
        for (j, &v) in row.iter().enumerate() {
            if i != j {
                comparison.add(i, j, -v);
            }
        }
    }
    scaled_diagonal_dominance(&comparison)
}

const MAX_DENSE_ORDER: usize = 256;
use crate::policy::HB_GROWTH_TOL as GROWTH_TOL;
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

// Above the small-orbit log-radius path, a varying charge block may
// admit a sparse comparison even when dense propagation is over budget.
fn sparse_charge(order: usize, circuit: Option<&Circuit>) -> bool {
    order > 16 && circuit.is_some_and(|c| c.traits().nl_charge)
}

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

pub(super) fn check_mesh(sample: &Jacobian, count: usize) -> Result<()> {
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

// A NaN can disappear in a max reduction or an algebraic block that never
// reaches the eigensolver. Validate the stamps before classifying the pencil.
pub(super) fn check_jacobian((g, c): &Jacobian) -> Result<()> {
    for matrix in [g, c] {
        if (0..matrix.dim()).any(|i| matrix.row(i).iter().any(|entry| !entry.1.is_finite())) {
            return Err(error("non-finite HB Jacobian"));
        }
    }
    Ok(())
}

const VARIATION_TOL: f64 = 64. * f64::EPSILON;
const DECAY_MARGIN: f64 = 1e-8;

// Measure roundoff on one KCL row of G or C. A small junction conductance
// can vary appreciably relative to itself but by only a few ulps of the
// row admittance. Always retain a change in the support of the pencil.
fn changed_columns<'a>(
    base: &'a Matrix,
    current: &'a Matrix,
    i: usize,
) -> impl Iterator<Item = usize> + 'a {
    let scale = base.row(i).iter().map(|&(_, v)| v.abs()).sum::<f64>();
    base.row(i)
        .iter()
        .chain(current.row(i))
        .filter_map(move |&(j, _)| {
            let (a, b) = (base.get(i, j), current.get(i, j));
            ((a == 0.) != (b == 0.) || (a - b).abs() > VARIATION_TOL * scale).then_some(j)
        })
}

// Exclude strictly dissipative RC blocks before applying the Cayley map.
// For fixed C >= 0, E = x^T C x / 2 satisfies E' = -x^T G(t) x.
// Strict diagonal dominance of sym(G) - gamma C with positive diagonal bounds
// every finite multiplier by exp(-gamma / f0), even for singular C.
// Zero-energy algebraic directions are not dynamical modes. This avoids
// mapping them (and very fast poles) to -1 without dropping a genuine
// growing pole near -1 on the basis of its magnitude.
fn uncertified_blocks(
    samples: &[Jacobian],
    pinned: &[bool],
    f0: f64,
    driven: Option<&[bool]>,
) -> Result<Vec<(Vec<usize>, bool)>> {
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
    let (flow, cap) = &samples[0];
    let mut certified = vec![true; blocks.len()];
    // Sampled positive conductance alone cannot discharge an unresolved
    // driven block. Only variation inside the diagonal block counts.
    let mut resolved = vec![true; blocks.len()];
    if let Some(mask) = driven {
        for (i, &active) in mask.iter().enumerate() {
            if active {
                resolved[owner[i]] = false;
            }
        }
    }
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
            if !resolved[k] {
                resolved[k] = [(flow, g), (cap, c)].iter().any(|&(first, now)| {
                    first.row(i) != now.row(i)
                        && changed_columns(first, now, i).any(|j| owner[j] == k)
                });
            }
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
            let margin = DECAY_MARGIN * f0 * (d + off);
            certified[k] &= cap.row(i) == c.row(i)
                && d >= off
                && g.get(i, i) > radius[i] * (1. + 64. * f64::EPSILON) + margin;
        }
    }
    Ok(blocks
        .into_iter()
        .enumerate()
        .filter_map(|(k, block)| {
            (!(certified[k] && resolved[k]) && !pinned[block[0]]).then_some((block, resolved[k]))
        })
        .collect())
}

fn block_pencil((g, c): &Jacobian, block: &[usize], local: &mut [usize]) -> Jacobian {
    for (j, &i) in block.iter().enumerate() {
        local[i] = j;
    }
    let mut sub = (Matrix::new(block.len()), Matrix::new(block.len()));
    for (j, &i) in block.iter().enumerate() {
        sub.0.gather_block_row(j, g.row(i), local);
        sub.1.gather_block_row(j, c.row(i), local);
    }
    for &i in block {
        local[i] = usize::MAX;
    }
    sub
}

enum SparseMesh {
    Constant,
    Driven { total_samples: usize },
    Sampled,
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
    mesh: SparseMesh,
) -> Assessment<(Vec<Z>, bool)> {
    let constant = matches!(mesh, SparseMesh::Constant);
    let dim = samples[0].0.dim();
    let mut local = vec![usize::MAX; dim];
    let mut remaining = Vec::new();
    let mut non_dissipative = vec![false; samples.len()];
    let mut values = Vec::new();
    let mut resolved = true;
    let mut work = 0u128;
    for (block, evidence) in uncertified_blocks(samples, pinned, f0, driven)? {
        let n = block.len();
        if !block.iter().any(|i| rows.binary_search(i).is_ok()) {
            continue;
        }
        resolved &= evidence;
        let (g0, c0) = &samples[0];
        let fixed = samples[1..].iter().all(|(g, c)| {
            block
                .iter()
                .all(|&i| g.row(i) == g0.row(i) && c.row(i) == c0.row(i))
        });
        let count = if fixed { 1 } else { samples.len() };
        let cost = (n as u128).pow(3) * count as u128;
        let over_budget = n > MAX_DENSE_ORDER || work + cost > MAX_SPARSE_DENSE_WORK;
        if fixed && (n > MAX_DRIVEN_ORDER || over_budget) {
            // Only a fixed pencil can use the directed paths in the
            // union graph. Try the unscaled RC bound before factoring.
            let sub = block_pencil(&samples[0], &block, &mut local);
            let rate = DECAY_MARGIN * f0;
            if chained_rc_decay(&sub, rate) || scaled_rc_decay(&sub, rate) {
                continue;
            }
        }
        // A varying C rules out the fixed-energy proof above. Test charge
        // decay before mapping fast RC poles to a cluster near -1.
        if !fixed
            && evidence
            && n > 16
            && samples[1..]
                .iter()
                .any(|(_, c)| block.iter().any(|&i| c.row(i) != c0.row(i)))
        {
            for (j, &i) in block.iter().enumerate() {
                local[i] = j;
            }
            let decay = varying_rc_decay(samples, &block, &local, DECAY_MARGIN * f0);
            for &i in &block {
                local[i] = usize::MAX;
            }
            if decay {
                continue;
            }
        }
        if over_budget {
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
        } else {
            // Only a varying block that actually reaches local dense
            // refinement incurs the driven mesh budget.
            if let SparseMesh::Driven { total_samples } = mesh {
                check_driven_work(storage.len(), total_samples)?;
            }
            let mut scratch = None;
            for sample in &pencil {
                check_poles_into(
                    sample,
                    &storage,
                    &local_shunts,
                    f0 * count as f64,
                    false,
                    &mut work,
                    &mut scratch,
                )?;
            }
            drop(scratch);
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
            if frozen
                .values
                .iter()
                .any(|z| !z.is_finite() || z.abs() >= 1. - 1e-9)
            {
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
    if values.iter().any(|z| !z.is_finite()) {
        return Err(error("non-finite sparse midpoint multiplier"));
    }
    if constant && values.iter().any(|z| z.abs() >= 1. - 1e-9) {
        return Err(error("HB PNoise requires decaying continuous-time poles; unresolved or unstable sparse pencil"));
    }
    Ok(values)
}

fn driven_rows(samples: &[Jacobian], ports: &[WavePort]) -> Result<Vec<usize>> {
    let rows = charge_rows(samples);
    // Lumped systems can fall back to sparse certification. Wave returns
    // require the full dense step regardless of the charge dimension.
    if !ports.is_empty() && rows.len().max(ports.len()) > MAX_WAVE_ORDER {
        return Err(error(
            "HB Floquet stability undecidable above the dense dimension limit",
        ));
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
fn any_step_mode(step: &[Vec<Z>], mut reject: impl FnMut(Z) -> bool) -> Result<bool> {
    fn scalar(z: Z, reject: &mut impl FnMut(Z) -> bool) -> Result<bool> {
        if !z.is_finite() {
            return Err(error("non-finite Floquet step eigenvalue"));
        }
        Ok(z != Z::default() && reject(z))
    }
    fn coupled(map: Vec<Vec<Z>>, reject: &mut impl FnMut(Z) -> bool) -> Result<bool> {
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
        Ok(false)
    }
    if let [row] = step {
        return scalar(row[0], &mut reject);
    }
    // Two-way edges to a common vertex prove irreducibility. The full map
    // goes to QR in its original order, exactly as for one block below.
    if step.len() > 1
        && (1..step.len()).all(|i| step[0][i] != Z::default() && step[i][0] != Z::default())
    {
        return coupled(step.to_vec(), &mut reject);
    }
    let blocks = eigen_blocks(step);
    if blocks.len() == 1 {
        return coupled(step.to_vec(), &mut reject);
    }
    for block in blocks {
        if let [i] = block[..] {
            if scalar(step[i][i], &mut reject)? {
                return Ok(true);
            }
            continue;
        }
        let map = block
            .iter()
            .map(|&i| block.iter().map(|&j| step[i][j]).collect())
            .collect();
        if coupled(map, &mut reject)? {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Circuit {
    // Bound the entire correction, including all intermediate samples, on
    // a constant reciprocal RC mesh with grounded ideal voltage sources.
    // G > C/T gives rates lambda > 1/T in the C norm. For t = lambda*h,
    // both BE and TR-BDF2 satisfy |R(-t)| <= 1/(1+t/8). Hence the period
    // contracts by at least 1/9 and ||(I-Phi)^-1||_C <= 9.
    pub(crate) fn rc_correction_bounded(
        &self,
        period: f64,
        first_step: f64,
        rhs: &[f64],
        floors: &[f64],
    ) -> bool {
        if !self.linear_rc() || self.evolution.is_some() || self.core.has_negative_capacitance {
            return false;
        }
        let pencil = ((*self.core.g).clone(), self.core.q.lin.clone());
        let (g, c) = &pencil;
        let n = g.dim();
        let mut free = Vec::new();
        let mut pinned = vec![false; n];
        let mut gain = 1_f64;
        for i in 0..n {
            if c.row(i).iter().any(|&(j, v)| i != j && v != 0.)
                || g.row(i).iter().any(|&(j, v)| v != g.get(j, i))
            {
                return false;
            }
            if self.core.current_rows[i] {
                let &[(pin, sign)] = g.row(i) else {
                    return false;
                };
                if sign.abs() != 1. || self.core.current_rows[pin] || pinned[pin] {
                    return false;
                }
                pinned[pin] = true;
                // At each endpoint KCL determines the source current.
                gain = gain.max(g.row(pin).iter().map(|(_, v)| v.abs()).sum());
            }
        }
        let mut smallest = f64::INFINITY;
        let mut energy = 0_f64;
        for i in 0..n {
            if pinned[i] || self.core.current_rows[i] {
                if c.get(i, i) != 0. {
                    return false;
                }
                continue;
            }
            let cap = c.get(i, i);
            if cap <= 0. || g.get(i, i) <= 0. {
                return false;
            }
            free.push(i);
            smallest = smallest.min(cap);
            // Only the first trapezoidal stage sees the initial pin error.
            // Its contribution through both stage inverses is bounded by
            // h ||C^(-1/2) G_free,pin rhs_pin||.
            let drive: f64 = g.row(i).iter().filter(|(j, _)| pinned[*j])
                .map(|&(j, v)| (v * rhs[j]).abs()).sum();
            energy = energy.hypot(cap.sqrt() * rhs[i].abs() + first_step * drive / cap.sqrt());
        }
        let peak = rhs.iter().map(|x| x.abs()).fold(0., f64::max);
        let bound = peak + gain * 9. * energy / smallest.sqrt();
        !free.is_empty()
            && floors.iter().all(|&floor| 2. * bound < floor)
            && scaled_rc_decay(&block_pencil(&pencil, &free, &mut vec![usize::MAX; n]), period.recip())
    }

    pub(crate) fn growth_resolved(&self, t: f64, x: &[f64], h: f64) -> Result<bool> {
        Ok(self.resolved_growth_frequency(t, x, h)?.is_some())
    }

    // None requests refinement for rapid growth. Also track the fastest
    // non-decaying oscillation for the event mesh.
    pub(crate) fn resolved_growth_frequency(
        &self,
        t: f64,
        x: &[f64],
        h: f64,
    ) -> Result<Option<f64>> {
        let mut pencil = self.transient_jacobians(t, x)?;
        // The event mesh screens each frozen pencil before refinement.
        // A dependent charge row here can mimic arbitrarily fast growth.
        if !self.floating_charge_groups().is_empty() {
            FloatingPlan::build(self, std::slice::from_ref(&pencil)).apply_one(&mut pencil)?;
        }
        let rows = charge_rows(std::slice::from_ref(&pencil));
        if rows.is_empty() {
            return Ok(Some(0.));
        }
        let pinned = std::cell::LazyCell::new(|| self.pinned_supplies(x.len()));
        // A pinned plate can give C full rank even when signed shunts
        // cancel on the free voltages. Check that block before either
        // shift can mistake the missing fast pole for a constraint.
        if self.core.has_negative_capacitance
            && rows.iter().any(|&i| pencil.1.row(i).iter().any(|&(j, v)| j != i && v != 0.))
        {
            let free: Vec<_> = (0..x.len()).filter(|&i| !pinned[i]).collect();
            let sub = block_pencil(&pencil, &free, &mut vec![usize::MAX; x.len()]);
            let storage = charge_rows(std::slice::from_ref(&sub));
            poles::reduce_charge(&sub, &storage, &vec![None; free.len()])
                .map_err(|e| AmsError::FloquetUnresolved(e.to_string()))?;
        }
        if rows.len() > MAX_DENSE_ORDER {
            // Bound Re(s) < 0.5/h without forming a dense step matrix.
            // Shifting G by 0.5 C/h moves the growth threshold to zero.
            // Reverse negative flux rows in both matrices so the energy
            // test sees positive inductances. Row signs leave poles intact.
            let (g, c) = &pencil;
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
            let remaining = uncertified_blocks(&[(shifted, storage)], &pinned, 0., None)?;
            // A shift cannot improve a purely algebraic KCL row. Give the
            // unshifted block a chance to prove the stronger decay bound.
            let mut needs_decay = vec![false; x.len()];
            for i in remaining.into_iter().flat_map(|(block, _)| block) {
                needs_decay[i] = rows.binary_search(&i).is_ok();
            }
            return sparse_growth_frequency(
                &pencil,
                &pinned,
                h,
                &needs_decay,
                &self.core.current_rows,
            );
        }
        dense_frequency(&pencil, &rows, h, false)
    }
}

// The shifted bound allows slow growth at nonzero frequency. Only the
// unshifted pencil can certify decay. Its diagonal blocks contain all the
// poles, so independent RC loads need not enter the dense step map.
fn sparse_growth_frequency(
    pencil: &Jacobian,
    pinned: &[bool],
    h: f64,
    needs_decay: &[bool],
    currents: &[bool],
) -> Result<Option<f64>> {
    let mut local = vec![usize::MAX; pinned.len()];
    let mut omega = 0_f64;
    let mut work = 0u128;
    for (block, _) in uncertified_blocks(std::slice::from_ref(pencil), pinned, 0., None)? {
        let require_decay = block.iter().any(|&i| needs_decay[i]);
        if block.len() < 2 && !require_decay {
            continue;
        }
        let sub = block_pencil(pencil, &block, &mut local);
        let rows = charge_rows(std::slice::from_ref(&sub));
        if require_decay || rows.len() > MAX_DENSE_ORDER {
            if sparse_event_decay(&sub, |i| currents[block[i]]) {
                continue;
            }
            if require_decay {
                return Ok(None);
            }
            return Err(AmsError::FloquetUnresolved(format!(
                "cannot certify decay of an event block with {} storage rows",
                rows.len()
            )));
        }
        // A complex pair requires at least two storage rows.
        if rows.len() < 2 {
            continue;
        }
        work += (rows.len() as u128).pow(3);
        if work > MAX_SPARSE_DENSE_WORK {
            return Err(AmsError::FloquetUnresolved(
                "event oscillation check exceeds the dense block budget".into(),
            ));
        }
        let Some(frequency) = dense_frequency(&sub, &rows, h, false)? else {
            return Ok(None);
        };
        omega = omega.max(frequency);
    }
    Ok(Some(omega))
}

// Round toward +infinity, preserving exact ties.
fn add_up(a: f64, b: f64) -> f64 {
    let (sum, tail) = crate::linear::two_sum(a, b);
    if tail > 0. {
        sum.next_up()
    } else {
        sum
    }
}

// Check symmetric diagonal dominance of SC.
fn charge_radius(c: &Matrix, i: usize, sign: impl Fn(usize) -> f64) -> Option<f64> {
    let mut off = 0.;
    for &(j, v) in c.row(i) {
        if !v.is_finite() || sign(i) * v != sign(j) * c.get(j, i) {
            return None;
        }
        if i != j {
            off = add_up(off, v.abs());
        }
    }
    (c.get(i, i).abs() >= off).then_some(off)
}

// The block is a strongly connected component of the union pencil. With
// fixed G and diagonal C, every path within it uses only G. For Re(s) >= 0
// a largest |x_i| in (G + s C)x = 0 would have to propagate unchanged
// along every outgoing edge, contradicting a strict row (Taussky).
fn chained_rc_decay((g, c): &Jacobian, rate: f64) -> bool {
    let mut anchor = 0_f64;
    let mut link = f64::INFINITY;
    let mut storage = 0_f64;
    let mut reciprocal = true;
    for i in 0..g.dim() {
        let cap = c.get(i, i);
        let d = g.get(i, i);
        if !(cap > 0. && d > 0.) || c.row(i).len() != 1 {
            return false;
        }
        storage = add_up(storage, cap);
        // Allow for accumulation of the diagonal at a high-degree hub.
        // This guard only disqualifies edges and anchors, never deficits.
        let floor = (g.row(i).len().max(64) as f64 * f64::EPSILON * d).max(f64::MIN_POSITIVE);
        let (mut off, mut tail) = (0., 0.);
        for &(j, v) in g.row(i) {
            if i == j {
                continue;
            }
            // Never rely on a roundoff-sized edge for reachability.
            if v.abs() <= floor {
                return false;
            }
            link = link.min(v.abs());
            reciprocal = reciprocal && v == g.get(j, i);
            // Keep the low words until the end. Four equal mesh links
            // can tie exactly even when the third addition rounded.
            let (sum, low) = crate::linear::two_sum(off, v.abs());
            off = sum;
            tail = add_up(tail, low);
        }
        let radius = add_up(off, tail);
        if !radius.is_finite() || d < radius {
            return false;
        }
        let gap = (d - radius).next_down();
        if gap > floor {
            anchor = anchor.max(gap);
        }
    }
    if anchor == 0. {
        return false;
    }
    if reciprocal {
        // Retain the quantitative decay margin. Along a simple path
        // from max |x_i| to the anchor and then ground, Cauchy gives
        // x*Gx >= min(link, anchor) max |x_i|² / n, even for signed links.
        let loss = (rate.next_up() * storage).next_up();
        return link.min(anchor) > (loss * g.dim() as f64).next_up();
    }
    // Directed paths prove strict decay but can have arbitrarily small
    // rates. Check the requested shift by weighted row dominance.
    let mut comparison = Matrix::new(g.dim());
    for i in 0..g.dim() {
        let margin = (rate.next_up() * c.get(i, i)).next_up();
        let lower = (g.get(i, i) - margin).next_down();
        if !lower.is_finite() || lower <= 0. {
            return false;
        }
        comparison.add(i, i, lower);
        for &(j, v) in g.row(i) {
            if i != j {
                comparison.add(i, j, -v.abs());
            }
        }
    }
    scaled_diagonal_dominance(&comparison)
}

// For diagonal positive C(t), q = C(t)x satisfies q' = -G(t) C(t)^-1 q.
// One set of positive weights with
//   w_j (G_jj - rate C_jj) > sum_{i != j} w_i |G_ij|
// makes sum w_j |q_j| decay at every phase, even when junction storage
// varies. Frozen voltages or a separate scaling per phase would not suffice.
fn varying_rc_decay(samples: &[Jacobian], block: &[usize], local: &[usize], rate: f64) -> bool {
    let base = &samples[0].0;
    let mut flow = Matrix::new(block.len());
    let mut storage = Matrix::new(block.len());
    let mut links = BTreeMap::<usize, f64>::new();
    for (r, &i) in block.iter().enumerate() {
        let branch = base.get(i, i) < 0.;
        let mut diagonal = f64::INFINITY;
        let mut peak_cap = 0_f64;
        links.clear();
        for (g, c) in samples {
            let cap = c.get(i, i);
            let d = g.get(i, i);
            if !d.is_finite()
                || !cap.is_finite()
                || c.row(i)
                    .iter()
                    .any(|&(j, v)| j != i && local[j] != usize::MAX && v != 0.)
            {
                return false;
            }
            // Only eliminate fixed, reciprocal series-current equations.
            if branch {
                if cap != 0. || g.row(i) != base.row(i) {
                    return false;
                }
            } else if cap <= 0. || d < 0. {
                return false;
            }
            diagonal = diagonal.min(d);
            peak_cap = peak_cap.max(cap);
            for &(j, v) in g.row(i) {
                if j != i && local[j] != usize::MAX {
                    if !v.is_finite() || (branch || base.get(j, j) < 0.) && v != g.get(j, i) {
                        return false;
                    }
                    let link = links.entry(local[j]).or_default();
                    *link = link.max(v.abs());
                }
            }
        }
        // Transpose so that the comparison bounds columns of G.
        flow.add(r, r, diagonal);
        storage.add(r, r, peak_cap);
        for (&col, &peak) in &links {
            flow.add(col, r, -peak);
        }
    }
    scaled_rc_bound(&flow, &storage, rate)
}

// For a reciprocal constant block prove G - rate C > 0 after eliminating
// series currents. C is bounded above by diag(|C| 1).
fn scaled_rc_decay((g, c): &Jacobian, rate: f64) -> bool {
    (0..g.dim()).all(|i| g.row(i).iter().all(|&(j, v)| v == g.get(j, i)))
        && scaled_rc_bound(g, c, rate)
}

// Bound diagonals below and radii above before scaling. Both the energy
// and charge tests require reciprocal incidence on series currents.
fn scaled_rc_bound(g: &Matrix, c: &Matrix, rate: f64) -> bool {
    let mut comparison = Matrix::new(g.dim());
    for i in 0..g.dim() {
        let Some(off) = charge_radius(c, i, |_| 1.) else {
            return false;
        };
        let cap = c.get(i, i);
        let d = g.get(i, i);
        let branch = d < 0.;
        if cap < 0. || branch && (cap != 0. || g.row(i).len() > 3) {
            return false;
        }
        // HB can stamp a sub-ohm R as Vp - Vn - R I = 0. Replace I by
        // a midpoint voltage between two R/2 links. Eliminating it gives
        // the same terminal conductance, without filling in the graph.
        let mut diagonal = if branch { (-4. / d).next_down() } else { d };
        for &(j, v) in g.row(i) {
            if i == j {
                continue;
            }
            let other = g.get(j, j);
            let coupling = if branch || other < 0. {
                if v.abs() != 1. || branch && other < 0. {
                    return false;
                }
                let y = -2. / d.min(other);
                if !branch {
                    diagonal = (diagonal + y.next_down()).next_down();
                }
                y.next_up()
            } else {
                v.abs()
            };
            comparison.add(i, j, -coupling);
        }
        let margin = (rate.next_up() * (cap + off).next_up()).next_up();
        let lower = (diagonal - margin).next_down();
        if !lower.is_finite() || lower <= 0. {
            return false;
        }
        comparison.add(i, i, lower);
    }
    scaled_diagonal_dominance(&comparison)
}

// Reverse the flux rows with S. For every finite pole,
// x* sym(SG) x = -Re(s) x* SC x. With SC >= 0 and sym(SG) positive
// definite on the lossy coordinates, a non-decaying mode must vanish
// there. Check that the remaining coordinates are then forced to zero.
fn sparse_event_decay((g, c): &Jacobian, current: impl Fn(usize) -> bool) -> bool {
    let n = g.dim();
    // An ideal series voltage probe has the same skew incidence as an
    // inductor but no flux. Reverse its algebraic KVL row as well.
    let sign = |i| {
        if c.get(i, i) < 0. || (c.get(i, i) == 0. && current(i)) {
            -1.
        } else {
            1.
        }
    };
    let loss: Vec<_> = (0..n).map(|i| sign(i) * g.get(i, i)).collect();
    let mut constrained = vec![false; n];
    let mut comparison = Matrix::new(n);
    for (i, &d) in loss.iter().enumerate() {
        if charge_radius(c, i, sign).is_none() || !d.is_finite() || d < 0. {
            return false;
        }
        // For reciprocal G, opposite-sign couplings cancel exactly in
        // sym(SG). Replace isolated zero rows by identity for the solve.
        comparison.add(i, i, if d == 0. { 1. } else { d });
        for &(j, v) in g.row(i) {
            if !v.is_finite() || v != g.get(j, i) {
                return false;
            }
            if j != i && sign(i) == sign(j) {
                if d == 0. {
                    return false;
                }
                comparison.add(i, j, -v.abs());
            }
        }
        if c.row(i).iter().all(|&(j, _)| loss[j] > 0.) {
            // With all lossy coordinates zero, a KCL or algebraic KVL
            // row can force one remaining current or voltage to vanish.
            let mut free = g.row(i).iter().filter(|&&(j, v)| loss[j] == 0. && v != 0.);
            if let (Some(&(j, _)), None) = (free.next(), free.next()) {
                constrained[j] = true;
            }
        }
    }
    (0..n).all(|i| loss[i] > 0. || constrained[i]) && scaled_diagonal_dominance(&comparison)
}

// A positive scaling w with comparison * w > 0 proves strict
// diagonal dominance after scaling, even for an end-grounded ladder.
// The solve only proposes w. Bound each weighted row outwards.
fn scaled_diagonal_dominance(comparison: &Matrix) -> bool {
    let n = comparison.dim();
    let Ok((w, _)) =
        crate::linear::solve(comparison, &vec![1.; n], &crate::linear::Backend::Sparse)
    else {
        return false;
    };
    if !w.iter().all(|&v| v.is_finite() && v > 0.) {
        return false;
    }
    (0..n).all(|i| {
        let mut radius = 0.;
        for &(j, v) in comparison.row(i) {
            if j != i {
                radius = (radius + (v.abs() * w[j]).next_up()).next_up();
            }
        }
        (comparison.get(i, i) * w[i]).next_down() > radius
    })
}

// Nonzero eigenvalues of alpha C(G+alpha C)^-1 are alpha/(alpha-s).
// Zero modes are algebraic constraints, not infinite growth rates.
fn dense_frequency(
    pencil: &Jacobian,
    rows: &[usize],
    h: f64,
    include_damped: bool,
) -> Result<Option<f64>> {
    let mut step = StepScratch::new(pencil.0.dim(), rows.len(), 0);
    let mut alpha = h.recip();
    if step.driven(pencil, rows, &[], alpha, alpha).is_err() {
        alpha *= 2.;
        step.driven(pencil, rows, &[], alpha, alpha)?;
    }
    let mut omega = 0_f64;
    let too_fast = any_step_mode(&step.charge, |b| {
        if b.im != 0. && (include_damped || b.norm2() >= b.re - 64. * f64::EPSILON * b.abs()) {
            omega = omega.max(alpha * (b.im / b.norm2()).abs());
        }
        growing_pole(b, 0.5 / (alpha * h))
    })?;
    Ok((!too_fast).then_some(omega))
}

fn check_resolved_step(step: &[Vec<Z>], count: usize, method: crate::Method) -> Result<()> {
    if any_step_mode(step, |z| {
        // For a real backward Euler multiplier b > 1, 0 < s h = 1 - 1/b < 1.
        // Euler overestimates this growth (b >= exp(s h)). Leave its sign
        // over a full period to the refined product. Still screen negative
        // images of stiff poles, rotating pairs and individual TR-BDF2 stages.
        if method == crate::Method::BackwardEuler
            && z.re > 1.
            && z.im.abs() <= 64. * f64::EPSILON * z.re
        {
            return false;
        }
        (z - Z::new(1., 0.)).norm2() * count as f64 > 0.25
            && z.norm2() >= z.re - 32. * f64::EPSILON * z.abs()
    })? {
        return Err(AmsError::FloquetUnresolved(
            "unresolved non-decaying mode".into(),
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
            // A transfer without an internal edge is purely algebraic.
            // Test variation across the whole coupled block because an
            // individual series link can be exactly constant.
            if !block
                .iter()
                .any(|&i| block.iter().any(|&j| self.linked[i][j]))
            {
                continue;
            }
            if block.iter().any(|&i| {
                block
                    .iter()
                    .any(|&j| self.deviation[i][j] > VARIATION_TOL * self.first[i][j].re.abs())
            }) {
                continue;
            }
            if driven.is_some_and(|d| block.iter().any(|&i| d[rows[i]])) {
                return Ok(false);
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
    // One scratch must accumulate both wave transfers across the entire mesh.
    let workers = if ports.is_empty() { workers } else { 1 };
    // Charge maps cost less than full step workspaces. Use spare capacity
    // for contiguous phases per lane, leaving serial and wave solves streamed.
    let capacity = batch_size(n.max(ports.len()), &samples[0], usize::MAX, samples.len())?;
    let lanes = workers.min(capacity);
    let span = if lanes == 1 || constant {
        1
    } else {
        (capacity / lanes).min(64)
    };
    let scale = if constant { 1. } else { alpha };
    let mut steps: Vec<_> = (0..lanes)
        .map(|_| {
            let step = StepScratch::new(samples[0].0.dim(), n, ports.len());
            let maps: Vec<_> = (1..span).map(|_| step.charge.clone()).collect();
            (step, maps)
        })
        .collect();
    let mut next = vec![vec![0.; n]; n];
    let mut wave_norms = vec![vec![0_f64; groups]; groups];
    let mut reflection = Vec::new();
    for batch in samples.chunks(lanes * span) {
        let steps = &mut steps[..batch.len().div_ceil(span)];
        parallel(steps, lanes, 1, |i, (step, maps)| {
            for (j, sample) in batch[i * span..].iter().take(span).enumerate() {
                step.driven(sample, rows, ports, alpha, scale)?;
                // Backward Euler can damp a stiff growing pole.
                if !constant {
                    check_resolved_step(&step.charge, samples.len(), crate::Method::BackwardEuler)?;
                }
                if let Some(map) = maps.get_mut(j) {
                    std::mem::swap(map, &mut step.charge);
                }
            }
            Ok(())
        })?;
        // Only the variational solves are independent. Compose in phase order.
        for ((scratch, maps), chunk) in steps.iter_mut().zip(batch.chunks(span)) {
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
                // The Frobenius bound counts even independent reflections
                // together. Use the induced norm for each multiport's own
                // return, which matters when a stub reflects nearly fully.
                let mut start = 0;
                for group in ports.chunk_by(|a, b| a.group == b.group) {
                    let end = start + group.len();
                    if group.len() > 1 {
                        reflection.clear();
                        for i in start..end {
                            let row = i * ports.len();
                            reflection.extend_from_slice(&returns[row + start..row + end]);
                        }
                        let k = group[0].group;
                        wave_norms[k][k] = crate::passive::sigma(&reflection, group.len());
                    }
                    start = end;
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
                if !zero.is_finite() {
                    return Err(error("non-finite HB pole tolerance").into());
                }
                for root in eigen(std::mem::take(&mut scratch.charge))? {
                    if !root.is_finite()
                        || (root.abs() > zero && root.re <= 64. * f64::EPSILON * root.abs())
                    {
                        return Err(error("HB Floquet analysis requires a stable orbit with decaying continuous-time poles").into());
                    }
                }
                break;
            }
            for map in maps.iter().chain([&scratch.charge]).take(chunk.len()) {
                blocks.observe(map);
                propagate(map, &phi, &mut next);
                std::mem::swap(&mut phi, &mut next);
            }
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
    // Pack the small full-spectrum maps together. For larger Arnoldi
    // problems keep the per-action capacity bound even on a sparse mesh.
    let mut actions = Vec::with_capacity(if n > 8 { 2 * count } else { 1 });
    let mut offsets = Vec::new();
    let mut entries = Vec::new();
    let dim = shunts.len();
    let mut work = 0;
    let mut scratch = StepScratch::new(dim, n, 0);
    let mut poles = None;
    let mut step = |site: usize, alpha| -> Result<()> {
        let theta = std::f64::consts::TAU * (site % (4 * count)) as f64 / (4 * count) as f64;
        let pencil = sample(theta)?;
        check_jacobian(&pencil)?;
        // The initial charge subspace must cover every sampled storage row.
        if (0..dim).any(|i| {
            rows.binary_search(&i).is_err() && pencil.1.row(i).iter().any(|&(_, v)| v != 0.)
        }) {
            return Err(error("unresolved autonomous Floquet charge subspace"));
        }
        check_poles_into(&pencil, rows, shunts, alpha, false, &mut work, &mut poles)
            .map_err(Failure::into_error)?;
        scratch.autonomous(&pencil, rows, alpha)?;
        check_resolved_step(&scratch.charge, count, crate::Method::TrBdf2)?;
        offsets.push(entries.len());
        for row in &scratch.charge {
            entries.extend(
                row.iter()
                    .enumerate()
                    .filter(|(_, v)| v.re != 0.)
                    .map(|(j, v)| (j, v.re)),
            );
            offsets.push(entries.len());
        }
        let used = offsets.capacity() * size_of::<usize>()
            + entries.capacity() * size_of::<(usize, f64)>();
        if bytes + used > 256 * 1024 * 1024 {
            return Err(error("autonomous Floquet refined mesh memory limit"));
        }
        if n > 8 || site == 4 * count {
            bytes += used;
            actions.push((std::mem::take(&mut offsets), std::mem::take(&mut entries)));
        }
        Ok(())
    };
    for i in 0..count {
        step(4 * i + 1, 4. * count as f64 * f0)?;
        step(4 * i + 4, 3. * count as f64 * f0)?;
    }
    let mut history = vec![0.; n];
    let mut apply = |v: &[f64]| -> Result<Vec<f64>> {
        let mut q = v.to_vec();
        let stages = actions
            .iter()
            .flat_map(|(offsets, entries)| offsets.chunks_exact(n + 1).map(move |o| (o, entries)));
        for (stage, (offsets, entries)) in stages.enumerate() {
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
        if q.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite autonomous HB monodromy"));
        }
        Ok(q)
    };
    // When all modes fit in the requested eight, applying the map to
    // coordinate vectors avoids the change of basis and retains the
    // established column-wise rounding of the full spectrum.
    let mut roots = if n <= 8 {
        let mut columns = Vec::with_capacity(n);
        for j in 0..n {
            let mut axis = vec![0.; n];
            axis[j] = 1.;
            columns.push(apply(&axis)?.into_iter().map(|x| Z::new(x, 0.)).collect());
        }
        eigen(columns)?
    } else {
        crate::floquet::projected_values(n, n, 24, |v| apply(v).map_err(Into::into))
            .map_err(|e| error(e.to_string()))?
    };
    if roots.is_empty() || roots.iter().any(|z| !z.is_finite()) {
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

fn phase_resolved(phase: Z, roundoff: f64, phase_error: f64, upper: f64) -> bool {
    let phase_offset = (phase - Z::new(1., 0.)).abs();
    phase.im.abs() <= roundoff
        && phase_offset <= 1e-6
        && phase_offset <= phase_error + 1e-9
        && upper + phase_offset + phase_error < 1.
}

pub(super) fn check_autonomous(
    samples: &[Jacobian],
    shunts: &[Option<f64>],
    f0: f64,
    refine_margin: bool,
    sample: impl Fn(f64) -> Result<Jacobian>,
) -> Result<AutonomousMesh> {
    samples.iter().try_for_each(check_jacobian)?;
    let rows = charge_rows(samples);
    if rows.is_empty() {
        return Err(error("empty autonomous Floquet charge dimension"));
    }
    batch_size(rows.len(), &samples[0], 1, 1)?;
    let spectrum = |count| autonomous_multipliers(&rows, shunts, count, f0, &sample);
    let mut count = (samples.len() / 4).max(64);
    // A higher resonant mode can be too fast for the first implicit
    // mesh. Require a resolved starting spectrum before comparing two
    // refinements. Keep the same step test and bounded mesh budget.
    let mut previous = loop {
        match spectrum(count) {
            Err(AmsError::FloquetUnresolved(_)) if count < 4096 => count = 2 * count + 1,
            result => break result?,
        }
    };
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
        if phase_resolved(phase, roundoff, phase_error, upper) {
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
        let ports = wave_ports(c)?;
        if !ports.is_empty() && dissipative_wave_load(c, &fine[0].1, &ports, orbit) {
            return Ok(());
        }
        let driven = orbit_driven_blocks(c, orbit, &fine[0])?;
        // Conversion reuses the unmodified Jacobians. Make the same
        // change of KCL basis on the stability grids only.
        let plan = FloatingPlan::build(c, fine);
        let fine = plan.project(fine)?;
        let coarse = plan.project(coarse)?;
        certify(
            &fine,
            &coarse,
            driven.as_ref(),
            orbit.frequency_hz,
            Boundary {
                ports: &ports,
                circuit: Some(c),
                analysis: Analysis::Noise,
            },
            workers,
            |n| {
                let mut samples = refine(n)?;
                plan.apply_all(&mut samples)?;
                Ok(samples)
            },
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
    match check_assessment(c, orbit, fine, coarse, refine) {
        Err(Failure::Growing(e)) => Err(e),
        result => publish_for("HB PNoise", result),
    }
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
            analysis: Analysis::Shooting,
        },
        1,
        |_| unreachable!("constant shooting pencil"),
    )
}

impl Circuit {
    // K cards contribute off-diagonal entries to the winding's linear
    // charge row, even when the circuit has no device charge callbacks.
    pub(crate) fn has_mutual_flux(&self, row: usize) -> bool {
        self.core.coupled_windings && self.core.q.lin.row(row).iter().any(|&(j, _)| j != row)
    }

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
                let mut dc = self.transient_jacobians(start, &state)?;
                FloatingPlan::build(self, std::slice::from_ref(&dc)).apply_one(&mut dc)?;
                return assess_constant_forced(self, dc, period);
            }
            if steps.is_empty() {
                return Ok(());
            }
            let mut initial_samples: Vec<Jacobian> = steps
                .iter()
                .map(|&(t, x)| self.transient_jacobians(t, x))
                .collect::<Result<_>>()?;
            let pinned = self.pinned_supplies(initial_samples[0].0.dim());
            let plan = FloatingPlan::build(self, &initial_samples);
            plan.apply_all(&mut initial_samples)?;
            let rows = charge_rows(&initial_samples);
            if rows.is_empty() {
                return Ok(());
            }
            let (g0, c0) = &initial_samples[0];
            let differs = |(g, c): &Jacobian| {
                (0..g.dim()).any(|i| g.row(i) != g0.row(i) || c.row(i) != c0.row(i))
            };
            let driven = shooting_driven_blocks(self, steps, &initial_samples[0])?;
            let mask = variation_mask(self, driven);
            let mask = mask.as_ref();
            if !initial_samples.iter().any(differs) && mask.is_none() {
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
                    let step_mask = mask.map(|slots| slots.charge_mask(&rows));
                    let (roots, _) = sparse_spectrum(
                        &initial_samples,
                        &rows,
                        f0,
                        &pinned,
                        &shunts,
                        step_mask.as_deref(),
                        SparseMesh::Sampled,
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
                        analysis: Analysis::Shooting,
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
                let mut scratch = None;
                for s in &initial_samples {
                    check_poles_into(
                        s,
                        &rows,
                        &shunts,
                        step_alpha,
                        false,
                        &mut step_work,
                        &mut scratch,
                    )?;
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
            let mut history = mask.and_then(|_| SampledDrive::new(self, &fine, &initial_samples));
            let substeps = ringing_substeps(&fine, f0);
            let mut previous = log_radius(&fine, f0, &shunts, mask, false, 1, substeps)?;
            let mut stable = false;
            let mut extrapolated = None::<f64>;
            for i in 1..=5 {
                if i == 5 && !stable {
                    break;
                }
                let m = count << i;
                let mesh = sample(m, 0.5)?;
                let observed = history.as_mut().map_or(Ok(None), |h| h.refined(&mesh, i))?;
                let current = log_radius(
                    &mesh,
                    f0,
                    &shunts,
                    observed.as_ref().or(mask),
                    i >= 4,
                    1,
                    substeps,
                )?;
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

// For a junction the incremental energy C(t) u²/2 has derivative
// u d(Cu)/dt - C'(t) u²/2. Bound the worst loss of damping between
// samples using the Fourier voltage and slew envelopes. Without avalanche
// the conductance increases with voltage. The depletion contribution to
// dC/dV increases up to the depletion knee and stays constant beyond it.
fn junction_damping(c: &Circuit, orbit: &HarmonicBalance, load: &mut Matrix) -> bool {
    let mut counted = 0;
    for d in &c.core.diodes {
        let Some(index) = d.charge_device else {
            continue;
        };
        counted += 1;
        let voltage = |band: &[Z]| {
            let v = |node: Node| band.get(node.0).copied().unwrap_or_default();
            v(d.p) - v(d.n)
        };
        let dc = voltage(&orbit.harmonics[0]).re;
        let mut swing = 0.;
        let mut slew = 0.;
        for (h, band) in orbit.harmonics.iter().enumerate().skip(1) {
            let peak = 2. * voltage(band).abs();
            swing += peak;
            slew += h as f64 * peak;
        }
        slew *= super::TAU * orbit.frequency_hz;
        if d.breakdown.is_some() {
            return false;
        }
        let Some(mut curvature) = c.core.devices[index].0.ac_charge_curvature(dc + swing) else {
            return false;
        };
        // For level one, d.vt = N kT/q. Below -3*d.vt the charge law
        // already uses G' = -4 G/V, so TT*G' has a left limit 4/3 times
        // its right limit. Each branch increases separately. On a crossing,
        // scaling the continuous depletion slope too is conservative.
        let join = -3. * d.vt;
        if d.level_one && dc - swing < join && dc + swing >= join {
            curvature *= 4. / 3.;
        }
        let lower = d.tangent(dc - swing).2 - 0.5 * slew * curvature;
        if !lower.is_finite() || curvature < 0. {
            return false;
        }
        super::super::contact(load, d.p, d.n, lower, true);
    }
    counted == c.core.devices.len()
}

// A passive line or scattering model cannot supply net incremental
// energy. With C >= 0 and positive inductances, the derivative of total
// stored energy is bounded by -v^T sym(G_load) v. Full column rank of
// the line and inductor incidences rules out undamped circulating currents
// when all terminal voltages vanish.
fn dissipative_wave_load(
    c: &Circuit,
    cap: &Matrix,
    ports: &[WavePort],
    orbit: &HarmonicBalance,
) -> bool {
    let core = &c.core;
    let g = &core.g;
    if g.dim() > MAX_DRIVEN_ORDER
        || !core.delay_taps.is_empty()
        || !core.layouts.is_empty()
        || !core.only_diode_charges
        || !core.shorts.is_empty()
        || core.has_negative_capacitance
    {
        return false;
    }
    let waves: Vec<_> = ports.iter().map(|p| p.input.0).collect();
    let dim = g.dim();
    let mut branches = waves.clone();
    let mut merged = super::super::circuit_components::Components::new(dim + 1);
    // An independent voltage source imposes equal incremental voltages
    // at its terminals. Sum their KCLs to eliminate its unknown current.
    for (law, _) in c.startup_voltage_sources() {
        if c.branch_used_by_other_element(law) {
            return false;
        }
        let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
        let (p, n) = (p.0.min(dim), n.0.min(dim));
        if merged.root(p) == merged.root(n) {
            return false;
        }
        merged.join(p, n);
        merged.join(dim, law.row.0);
    }
    for &(p, n, Node(i), l) in &core.inductors {
        if l <= 0.
            || cap.get(i, i) != -l
            || cap.row(i).iter().any(|&(j, v)| j != i && v != 0.)
            || (0..dim).any(|j| {
                let incidence = f64::from(p.0 == j) - f64::from(n.0 == j);
                g.get(i, j) != incidence || g.get(j, i) != incidence
            })
        {
            return false;
        }
        branches.push(i);
    }
    let nodes: Vec<_> = (0..dim).filter(|i| !waves.contains(i)).collect();
    // Built-in junctions add a nonnegative differential conductance.
    // They must not touch the private wave variables.
    if core
        .diodes
        .iter()
        .any(|d| branches.contains(&d.p.0) || branches.contains(&d.n.0))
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
        if !branches.contains(&i) && cap.get(i, i) < off {
            return false;
        }
        // An algebraic output (e.g. the private PNoise readout) with no
        // feedback into any other equation cannot store or supply energy.
        if !branches.contains(&i)
            && g.get(i, i) != 0.
            && cap.get(i, i) == 0.
            && branches.iter().all(|&b| g.get(i, b) == 0.)
            && (0..dim).all(|j| j == i || g.get(j, i) == 0.)
            && !core.diodes.iter().any(|d| d.p.0 == i || d.n.0 == i)
        {
            merged.join(dim, i);
        }
    }
    // Line current columns contain the incidence directly. Power-wave
    // ports stamp I = 2a/sqrt(Z) - V/Z, a = V/sqrt(Z) - b. Undo
    // the local -1/Z stamp before checking the physical termination.
    let mut load = Matrix::clone(g);
    if !core.devices.is_empty() && !junction_damping(c, orbit, &mut load) {
        return false;
    }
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
    // Project the dissipative form and the incidence columns into the
    // same independent voltage coordinates. KVL rows do not dissipate.
    let ground = merged.root(dim);
    let at: Vec<_> = (0..dim).map(|i| merged.root(i)).collect();
    let voltages: Vec<_> = (0..dim)
        .filter(|&i| at[i] == i && i != ground && !branches.contains(&i))
        .collect();
    let mut reduced = Matrix::new(dim);
    for &i in &nodes {
        if at[i] != ground && !branches.contains(&i) {
            for &(j, v) in load.row(i) {
                if at[j] != ground {
                    reduced.add(at[i], at[j], v);
                }
            }
        }
    }
    // A clamped line end has no free KCL. Once the opposite end has
    // zero voltage and current, propagation forces this current to zero
    // too. Never discard both ends, or an inductor's DC current mode.
    for line in &core.tlines {
        let clamped = line
            .currents
            .map(|w| voltages.iter().all(|&i| reduced.get(i, w.0) == 0.));
        if clamped == [true, true] {
            return false;
        }
        for (w, fixed) in line.currents.into_iter().zip(clamped) {
            if fixed {
                branches.retain(|&i| i != w.0);
            }
        }
    }
    positive(&voltages, &|i, j| {
        0.5 * (reduced.get(i, j) + reduced.get(j, i))
    }) && positive(&branches, &|i, j| {
        voltages
            .iter()
            .map(|&r| reduced.get(r, i) * reduced.get(r, j))
            .sum()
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

// A compact model may reserve a dense reactive stencil, even to grounded
// terminals. Only a nonzero sampled derivative connects two charge rows.
// Since ground has no matrix row or column, keep explicit capacitor shunts
// even if rounded out of C. Check device shunts by column conservation below.
fn floating_charge(c: &Circuit, samples: &[Jacobian]) -> Vec<(Vec<usize>, bool)> {
    let core = &c.core;
    if samples.is_empty() || !core.shorts.is_empty() {
        return Vec::new();
    }
    if let Some(groups) = poles::nqs_groups(c) {
        return groups;
    }
    let mut edges = core
        .capacitors
        .iter()
        .filter(|&&(_, _, cap)| cap != 0.)
        .map(|&(p, n, _)| (p, n))
        .collect::<Vec<_>>();
    edges.extend(c.inductor_branches().map(|b| (b, GROUND)));
    let mut candidates = Vec::new();
    for dev in &core.devices {
        if !dev.0.has_nonlinear_charge() {
            continue;
        }
        // A controlled two-plate law has derivative columns on its
        // controls, but returns no charge there. The conservation check
        // below still tests every column, including those controls.
        if let Some([p, n]) = dev.0.charge_plates() {
            edges.push((p, n));
            continue;
        }
        let nodes = dev.0.nodes();
        if !dev.0.charge_conserving_terminals() {
            edges.extend(nodes.iter().map(|&n| (n, GROUND)));
            continue;
        }
        for (i, &p) in nodes.iter().enumerate() {
            for (j, &n) in nodes.iter().enumerate() {
                if dev.0.charge_entry(i, j) {
                    candidates.push((p, n));
                }
            }
        }
    }
    let mut plates = Vec::new();
    for (instance, layout) in core.layouts.iter().enumerate() {
        // As in the NQS model, PSP103's grounded NOI state controls
        // terminal charges without receiving their return current. Use
        // the complete plate graph even when a terminal is supply-pinned.
        if core
            .recipes
            .get(instance)
            .is_some_and(|(r, _)| r.library.is_pinned_psp103(&r.model))
        {
            let terminal = |pin: Node| layout.node_name(pin.0) != Some("NOI");
            edges.extend(layout.entries().filter_map(|(p, n, reactive)| {
                (reactive && p != n && terminal(p) && terminal(n)).then_some((p, n))
            }));
            continue;
        }
        layout.conserved_charge_edges(&mut plates);
        poles::filter_vbic_controls(c, instance, &mut plates);
        candidates.append(&mut plates);
        edges.extend(layout.absolute_storage_rows().map(|r| (Node(r), GROUND)));
    }
    edges.extend(candidates.iter().copied().filter(|&(p, n)| {
        p != GROUND
            && n != GROUND
            && p != n
            && samples.iter().any(|(_, cap)| cap.get(p.0, n.0) != 0.)
    }));
    let dim = core.init.len();
    let groups = super::super::floating_caps(dim, &edges);
    if groups.is_empty() {
        return Vec::new();
    }
    // A voltage source pins a voltage, but supplies no charge derivative.
    // The transient projection also anchors such pins. Here only a possible
    // charge connection leaving the sampled group requires subtracting the
    // linear plates. Include unstamped device entries and ground in this test.
    let mut owner = vec![groups.len(); dim + 1];
    for (k, group) in groups.iter().enumerate() {
        for &i in group {
            owner[i] = k;
        }
    }
    let mut isolated = vec![true; groups.len() + 1];
    for (p, n) in candidates {
        let (a, b) = (owner[p.0.min(dim)], owner[n.0.min(dim)]);
        if a != b {
            isolated[a] = false;
            isolated[b] = false;
        }
    }
    groups
        .into_iter()
        .zip(isolated)
        .filter(|(g, _)| g.len() >= 2)
        .collect()
}

struct FloatingGroup<'c> {
    rows: Vec<usize>,
    hub: usize,
    // Use the full column scale for complete charge components. Subtracting
    // a large coupling capacitor can lose many digits of a junction tangent.
    subtract: Option<&'c Matrix>,
}

impl FloatingGroup<'_> {
    fn conserved(&self, j: &Jacobian) -> bool {
        let mut col_sums = BTreeMap::<usize, (f64, f64)>::new();
        for &r in &self.rows {
            for &(col, value) in j.1.row(r) {
                let mut value = value;
                if let Some(linear) = self.subtract {
                    let (difference, lost) = crate::linear::two_sum(value, -linear.get(r, col));
                    if lost != 0. {
                        return false;
                    }
                    value = difference;
                }
                let entry = col_sums.entry(col).or_insert((0., 0.));
                // A sampled subset may have a real return outside the
                // group. Only a structurally isolated component can rely
                // on topology to cancel rounded plate stamps.
                let (sum, lost) = crate::linear::two_sum(entry.0, value);
                if self.subtract.is_some() && lost != 0. {
                    return false;
                }
                entry.0 = sum;
                entry.1 += value.abs();
            }
        }
        !col_sums.is_empty()
            && col_sums.values().all(|&(sum, norm)| {
                sum == 0.
                    || self.subtract.is_none()
                        && sum.is_finite()
                        && norm.is_finite()
                        && sum.abs() <= 64. * f64::EPSILON * norm
            })
    }
}

// Orbit-constant floating-charge elimination plan. Holding both the island
// partition and the eliminated hub row fixed across every sample and every
// refinement mesh guarantees a constant invertible coordinate change (zero
// artificial projection damping when capacitances vary over the period).
pub(super) struct FloatingPlan<'c> {
    eliminations: Vec<FloatingGroup<'c>>,
    flux: super::drive::FluxRows,
    meters: Vec<(usize, usize)>,
    unresolved_shunt: bool,
}

impl<'c> FloatingPlan<'c> {
    pub(super) fn build(c: &'c Circuit, samples: &[Jacobian]) -> Self {
        let linear = &c.core.q.lin;
        let mut plan = Self {
            eliminations: Vec::new(),
            flux: c.loop_flux_rows(samples.first().map_or(linear, |j| &j.1)),
            meters: Vec::new(),
            unresolved_shunt: false,
        };
        // An independent voltage source imposes identical voltage
        // perturbations on its two plates. A shunt behind an unobserved
        // ammeter contributes to the same state as the device charge.
        if c.core.shorts.is_empty() {
            for (law, _) in c.startup_voltage_sources() {
                let (_, _, a, b, _) = c.core.linear_branches[law.voltage_term];
                if a == GROUND || b == GROUND || a == b {
                    continue;
                }
                for (p, q) in [(a.0, b.0), (b.0, a.0)] {
                    if c.device_storage(p)
                        && !c.device_storage(q)
                        && linear.get(q, q) != 0.
                        && linear.row(q).iter().all(|&(j, v)| j == q || v == 0.)
                        && !c.branch_used_by_other_element(law)
                    {
                        plan.meters.push((p, q));
                    }
                }
            }
        }
        let floating = floating_charge(c, samples);
        if floating.is_empty() {
            return plan;
        }
        // A two-terminal charge law tied to ground has no other plate
        // in the system. If its return disappears entirely in the addition
        // to a large linear plate, even subtraction cannot recover it.
        // Dense multi-terminal models can reserve unused ground entries.
        let mut ground_return = vec![false; linear.dim()];
        for dev in &c.core.devices {
            if let &[p, GROUND] | &[GROUND, p] = dev.0.nodes() {
                if p != GROUND && linear.get(p.0, p.0) != 0. && dev.0.has_nonlinear_charge() {
                    ground_return[p.0] = true;
                }
            }
        }
        let pinned = c.pinned_supplies(samples[0].0.dim());
        let pick_hub = |sub: &[usize]| -> usize {
            *sub.iter()
                .max_by(|&&a, &&b| {
                    let peak = |r: usize| {
                        samples
                            .iter()
                            .map(|j| j.1.row(r).iter().map(|&(_, v)| v.abs()).sum::<f64>())
                            .fold(0., f64::max)
                    };
                    // Keep supply currents confined to pinned rows. Otherwise
                    // uncertified_blocks drops them from a retained KCL sum.
                    pinned[a]
                        .cmp(&pinned[b])
                        .then_with(|| peak(a).total_cmp(&peak(b)))
                        .then_with(|| b.cmp(&a))
                })
                .unwrap()
        };
        for (mut rows, isolated) in floating {
            rows.sort_unstable();
            let group = FloatingGroup {
                hub: pick_hub(&rows),
                rows,
                subtract: (!isolated).then_some(linear),
            };
            if samples.iter().all(|j| group.conserved(j)) {
                if group.rows.iter().any(|&i| ground_return[i]) {
                    plan.unresolved_shunt = true;
                    return plan;
                }
                plan.eliminations.push(group);
            }
        }
        poles::winding_constraints(c, &mut plan);
        // The summed KCL also contains each plate's meter current. Folding
        // just the two original rows would miss that term or restore a
        // derivative on the algebraic hub. Keep such meters explicit.
        plan.meters.retain(|&(p, q)| {
            !plan
                .eliminations
                .iter()
                .any(|group| group.rows.contains(&p) || group.rows.contains(&q))
        });
        plan
    }

    pub(super) fn project<'a>(
        &self,
        samples: &'a [Jacobian],
    ) -> Result<std::borrow::Cow<'a, [Jacobian]>> {
        let mut projected = std::borrow::Cow::Borrowed(samples);
        if self.unresolved_shunt
            || !self.eliminations.is_empty()
            || !self.flux.is_empty()
            || !self.meters.is_empty()
        {
            self.apply_all(projected.to_mut())?;
        }
        Ok(projected)
    }

    pub(super) fn apply_one(&self, j: &mut Jacobian) -> Result<()> {
        if self.unresolved_shunt {
            return Err(error(
                "unresolved device charge return on a floating capacitor group",
            ));
        }
        for group in &self.eliminations {
            if !group.conserved(j) {
                return Err(error(
                    "floating charge conservation violated on refined stability mesh",
                ));
            }
            let row = group.hub;
            for &other in &group.rows {
                if other == row {
                    continue;
                }
                for (col, value) in j.0.row(other).to_vec() {
                    j.0.add(row, col, value);
                }
            }
            j.1.replace_row(row, Vec::new());
        }
        for (&row, terms) in &self.flux {
            j.0.replace_row(row, terms.clone());
            j.1.replace_row(row, Vec::new());
        }
        // Substitute I' = I ± dQ_q/dt in the two KCLs. Keep the
        // original column to avoid adding a tiny shunt to a large plate.
        for &(p, q) in &self.meters {
            for (col, value) in j.1.row(q).to_vec() {
                j.1.add(p, col, value);
            }
            j.1.replace_row(q, Vec::new());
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

// A worker factors a contiguous run of phases. Only the resulting maps
// are retained until propagation, so there are two LU workspaces per lane.
struct FrozenSteps {
    substeps: usize,
    poles: Option<StepScratch>,
    step: StepScratch,
    maps: Vec<FrozenMap>,
}

struct FrozenMap {
    charge: Vec<Vec<Z>>,
    work: u128,
    resolved: Assessment<bool>,
}

impl FrozenSteps {
    fn check(
        &mut self,
        sample: &Jacobian,
        rows: &[usize],
        shunts: &[Option<f64>],
        alpha: f64,
        last: bool,
        work: &mut u128,
    ) -> Assessment<bool> {
        // A fast frozen pole requests finer sampling. Its sign alone says
        // nothing about the stability of a time-varying period.
        if let Err(e) = check_poles_into(sample, rows, shunts, alpha, false, work, &mut self.poles)
        {
            return if last { Err(e) } else { Ok(false) };
        }
        // Subdivide propagation only. The frozen non-decaying pole
        // cutoff |s| h = 1/2 still uses the full phase interval h.
        let shift = 2. * alpha * self.substeps as f64 / crate::GAMMA;
        Ok(self.step.driven(sample, rows, &[], shift, shift).is_ok()
            && !any_step_mode(&self.step.charge, |b| {
                b.norm2() >= b.re - 64. * f64::EPSILON * b.abs()
                    && (b - Z::new(1., 0.)).abs()
                        > (crate::GAMMA / (4. * self.substeps as f64)) * b.abs()
            })?)
    }
}

// A fast pair can lose more to TR-BDF2 damping than to physical loss.
// Aim for half a radian on the initial propagation mesh. A fixed substep
// cap can leave the log radius dominated by numerical loss even on the
// last refinements. Reuse each frozen factor up to the dense work limit.
// This is only a sizing hint, never a stability certificate.
fn ringing_substeps(samples: &[Jacobian], f0: f64) -> usize {
    let rows = charge_rows(samples);
    if rows.len() < 2 {
        return 1;
    }
    // Reserve the entire phase budget. In particular, a long beat
    // period can already need the last mesh for its second bound.
    let limit = MAX_DRIVEN_WORK / MAX_DRIVEN_SAMPLES as u128 / (rows.len() as u128).pow(3);
    if limit < 2 {
        return 1;
    }
    let h = (f0 * samples.len() as f64).recip();
    let Ok(Some(omega)) = dense_frequency(&samples[0], &rows, h, true) else {
        return 1;
    };
    (2. * omega * h).ceil().clamp(1., limit as f64) as usize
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
    workers: usize,
    substeps: usize,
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
    // Refinement may expose additional charge rows after sizing.
    if substeps > 1 && (n as u128).pow(3) * (2 * samples.len() * substeps) as u128 > MAX_DRIVEN_WORK
    {
        return Err(error("driven Floquet propagation exceeds the dense work limit").into());
    }
    let alpha = f0 * samples.len() as f64;
    let mut phi = vec![vec![0.; n]; n];
    for (i, row) in phi.iter_mut().enumerate() {
        row[i] = 1.;
    }
    let mut next = phi.clone();
    // Half the step budget for the two pencils per lane, half for maps.
    // Keep the original streaming path for a single lane. In particular a
    // large algebraic dimension must not require a second mesh of pencils.
    let capacity = batch_size(n, &samples[0], usize::MAX, usize::MAX).unwrap_or(1);
    let lanes = workers.min(samples.len()).min(capacity / 4).max(1);
    let map_bytes = size_of::<FrozenMap>() + n * (size_of::<Vec<Z>>() + n * size_of::<Z>());
    let span = if lanes == 1 {
        1
    } else {
        samples
            .len()
            .div_ceil(lanes)
            .min(128)
            .min(MAX_STEP_BYTES / 2 / lanes / map_bytes)
            .max(1)
    };
    let mut steps: Vec<_> = (0..lanes)
        .map(|_| FrozenSteps {
            substeps,
            poles: None,
            step: StepScratch::new(samples[0].0.dim(), n, 0),
            maps: (0..span)
                .map(|_| FrozenMap {
                    charge: vec![vec![Z::default(); n]; n],
                    work: 0,
                    resolved: Ok(false),
                })
                .collect(),
        })
        .collect();
    let mut blocks = ChargeBlocks::new(n);
    let mut log_scale = 0.;
    let mut work = 0;
    // Each fast shift increases a positive rate by 2^26 or reaches its
    // target. Even from the smallest subnormal, 82 shifts span binary64.
    // Near the work limit stream one phase at a time with the exact budget.
    let max_cost = 82 * (samples[0].0.dim() as u128).pow(3);
    let mut remaining = samples;
    while !remaining.is_empty() {
        let affordable = (MAX_DENSE_WORK - work) / max_cost;
        let size = affordable.clamp(1, (lanes * span) as u128) as usize;
        let (batch, rest) = remaining.split_at(size.min(remaining.len()));
        remaining = rest;
        let active = &mut steps[..batch.len().div_ceil(span)];
        parallel(active, lanes, 1, |i, lane| {
            let chunk = &batch[i * span..batch.len().min((i + 1) * span)];
            for (j, sample) in chunk.iter().enumerate() {
                let mut cost = work;
                let resolved = lane.check(sample, &rows, shunts, alpha, last, &mut cost);
                let map = &mut lane.maps[j];
                map.work = cost - work;
                map.resolved = resolved;
                if !matches!(map.resolved, Ok(true)) {
                    break;
                }
                std::mem::swap(&mut map.charge, &mut lane.step.charge);
            }
            Ok(())
        })?;
        // Replay in phase order, including the first failure and work limit.
        for map in active
            .iter_mut()
            .flat_map(|lane| &mut lane.maps)
            .take(batch.len())
        {
            work += map.work;
            if !std::mem::replace(&mut map.resolved, Ok(false))? {
                return Ok(None);
            }
            blocks.observe(&map.charge);
            for _ in 0..substeps {
                // Freeze the pencil at this phase. For its resolvent B the
                // trapezoidal stage is (2B-I)q. Fold it into the BDF2 history
                // and reuse B, retaining stiff decay without Euler's O(h)
                // artificial damping of a rapidly rotating pair.
                propagate(&map.charge, &phi, &mut next);
                for (v, &q) in next.iter_mut().flatten().zip(phi.iter().flatten()) {
                    *v = q + (1. + std::f64::consts::SQRT_2) * (*v - q);
                }
                propagate(&map.charge, &next, &mut phi);
                let norm = phi.iter().flatten().fold(0_f64, |peak, x| {
                    if x.is_finite() {
                        peak.max(x.abs())
                    } else {
                        f64::INFINITY
                    }
                });
                if !norm.is_finite() {
                    return Err(error("non-finite scaled Floquet product").into());
                }
                if norm > 0. {
                    for x in phi.iter_mut().flatten() {
                        *x /= norm;
                    }
                    log_scale += norm.ln();
                }
            }
        }
    }
    let mask = driven.map(|d| d.charge_mask(&rows));
    let resolved = blocks.resolved(&rows, mask.as_deref())?;
    let roots = eigen(
        phi.into_iter()
            .map(|r| r.into_iter().map(|v| Z::new(v, 0.)).collect())
            .collect(),
    )?;
    let radius = roots.iter().map(|v| v.abs()).fold(0., f64::max);
    if !radius.is_finite()
        || roots.iter().any(|v| !v.is_finite())
        || radius < 64. * f64::EPSILON && log_scale > 0.
    {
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
    check_jacobian(&dc)?;
    let n = charge_rows(std::slice::from_ref(&dc)).len();
    let mut order = n.max(ports.len());
    // Above the dense limit reuse the sparse block and Arnoldi
    // certificates, with their own work and memory preflights.
    let large = ports.is_empty() && order > MAX_DRIVEN_ORDER;
    // Constant lumped pencils have their own bounded, single-sample
    // certificate. Charge the driven mesh budget only when synthesizing
    // phases below. Wave feedback still requires the smaller dense limit.
    if !ports.is_empty() {
        check_driven_work(order, 1)?;
    }
    let traits = c.traits();
    if n == 0 && ports.is_empty() && !traits.nl_charge && !traits.osdi {
        return Ok(());
    }
    if !ports.is_empty()
        && n != 0
        && load.is_none()
        && dissipative_wave_load(c, &dc.1, &ports, orbit)
    {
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
        analysis: Analysis::Driven,
    };
    // Feed-forward mixing can change the off-diagonal blocks without
    // changing any pole. Test these constant diagonal pencils directly,
    // before a fast growing pole can be obscured by step damping.
    let driven = orbit_driven_blocks(c, orbit, &dc)?;
    // The structural check for transient LU reuse also certifies
    // constant pencils with coupled windings.
    if !traits.nonlinear()
        || c.is_purely_linear_for_lu_reuse()
        || ports.is_empty() && driven.as_ref().is_some_and(|slots| slots.rows.is_empty())
    {
        let plan = FloatingPlan::build(c, std::slice::from_ref(&dc));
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
    let mut count = (4 * k + 1)
        .next_power_of_two()
        .max(if large { 16 } else { 256 });
    // The log-radius test needs at least three meshes (N, 2N, 4N).
    // For long beat periods start at the Nyquist grid for the retained
    // series so both refinements fit the cumulative sample budget.
    if ports.is_empty() && n <= 16 && count > MAX_DRIVEN_SAMPLES / 7 {
        count /= 2;
    }
    // Keep the original sampling density. Charge dense work only to
    // blocks that still need propagation after the sparse decay tests.
    let sparse =
        |order| ports.is_empty() && (order > MAX_DRIVEN_ORDER || sparse_charge(order, Some(c)));
    let mut total = 0;
    let mut grid = super::PhaseGrid::default();
    let mut synthesize_raw =
        |x: &[Vec<Z>], n, plan: Option<&FloatingPlan>| -> Result<Vec<Jacobian>> {
            // Preflight before synthesis, then include any charge rows that
            // were invisible at DC or on the previous mesh.
            if n <= 2 * k {
                return Err(error("driven Floquet mesh aliases retained harmonics"));
            }
            total += n;
            if !sparse(order) {
                check_driven_work(order, total)?;
            } else if total > MAX_DRIVEN_SAMPLES {
                return Err(error("driven Floquet test exceeds the sparse sample limit"));
            }
            check_mesh(&dc, n)?;
            grid.synthesize(x, n, x[0].len());
            let samples = grid
                .states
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
                    check_jacobian(&j)?;
                    Ok(j)
                })
                .collect::<Result<Vec<_>>>()?;
            order = order.max(charge_rows(&samples).len());
            if !sparse(order) {
                check_driven_work(order, total)?;
            }
            Ok(samples)
        };
    let mut fine = synthesize_raw(&orbit.harmonics, count, None)?;
    let plan = FloatingPlan::build(c, &fine);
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
        let mask = variation_mask(c, driven);
        let mask = mask.as_ref();
        let mut history = mask.and_then(|_| SampledDrive::new(c, &fine, &[]));
        let substeps = ringing_substeps(&fine, orbit.frequency_hz);
        let mut previous = log_radius(
            &fine,
            orbit.frequency_hz,
            &shunts,
            mask,
            false,
            workers,
            substeps,
        )?;
        let mut stable = false;
        let mut extrapolated = None::<f64>;
        for i in 1..=5 {
            // Allow one more mesh within the work budget to confirm a
            // first decay certificate on the fourth refinement.
            if i == 5 && !stable {
                break;
            }
            // Offset each refinement to avoid repeatedly sampling the
            // same zeros of a higher harmonic.
            let n = count << i;
            let mesh = sample(&shifted(n), n)?;
            let observed = history.as_mut().map_or(Ok(None), |h| h.refined(&mesh, i))?;
            if i == 4 && observed.as_ref().is_some_and(|d| d.rows.is_empty()) {
                return certify(
                    &fine[..1],
                    &[],
                    None,
                    orbit.frequency_hz,
                    boundary,
                    workers,
                    |_| unreachable!("constant sampled diagonal pencils"),
                );
            }
            let current = log_radius(
                &mesh,
                orbit.frequency_hz,
                &shunts,
                observed.as_ref().or(mask),
                i >= 4,
                workers,
                substeps,
            )?;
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
                // Extrapolate conservatively at first order and compare
                // successive estimates. Still require two successive
                // certificates on the original decaying meshes.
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
                    analysis: Analysis::Driven,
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
    publish_for(
        "QP noise",
        check_assessment(c, &periodic, &fine, &coarse, sample),
    )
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
    let mut driven = vec![false; g.dim()];
    if let Some(&(_, x0)) = steps.first() {
        for &(_, x) in steps.iter().skip(1) {
            for (i, (&v, &v0)) in x.iter().zip(x0).enumerate() {
                ac[i] |= v != v0;
                driven[i] |= (v - v0).abs() > 64. * f64::EPSILON * v0.abs();
            }
        }
    }
    // A DC island can jitter by a few ulps between shooting steps.
    // Ignore this only in components without an independent drive,
    // a time-dependent law or any resolved motion.
    if ac != driven && c.core.layouts.is_empty() && c.core.smooth.is_empty() {
        for &(p, n, ref source) in &c.core.sources {
            if !matches!(source, crate::Source::Dc(_)) {
                for pin in [p, n] {
                    if pin != GROUND {
                        driven[pin.0] = true;
                    }
                }
            }
        }
        for d in &c.core.devices {
            if !d.0.is_time_invariant() {
                for &pin in d.0.nodes() {
                    if pin != GROUND {
                        driven[pin.0] = true;
                    }
                }
            }
        }
        for group in c.connected_components(&[])?.components {
            if !group.iter().any(|n| driven[n.0]) {
                for n in group {
                    ac[n.0] = false;
                }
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
    let mut storage = Matrix::new(g.dim());
    let mut mark = |row, col: Node, reactive: bool| {
        let row = c.residual_row(row);
        if row != GROUND && col != GROUND {
            slots.add(row.0, col.0, 1.);
            if reactive {
                storage.add(row.0, col.0, 1.);
            }
        }
    };
    let driven = |n: Node| n != GROUND && ac[n.0];
    for d in &c.core.diodes {
        if driven(d.p) || driven(d.n) {
            mark(d.p, d.p, false);
            mark(d.n, d.n, false);
            mark(d.p, d.n, false);
            mark(d.n, d.p, false);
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
    // A DC tuning source can also be the PAC drive. Its column may vary
    // along the orbit, but it cannot modulate the homogeneous dynamics.
    let dc = std::cell::LazyCell::new(|| {
        let mut fixed = vec![false; g.dim()];
        for (law, index) in c.startup_voltage_sources() {
            if !matches!(c.core.sources[index].2, crate::Source::Dc(_)) {
                continue;
            }
            let (_, _, p, n, _) = c.core.linear_branches[law.voltage_term];
            if let [v, GROUND] | [GROUND, v] = [p, n] {
                if v != GROUND && !driven(v) {
                    fixed[v.0] = true;
                }
            }
        }
        fixed
    });
    let fixed = |node: Node| node == GROUND || dc[node.0];
    for d in &c.core.devices {
        let d = &*d.0;
        let nodes = d.nodes();
        if !d.has_constant_jacobian()
            && (!d.is_time_invariant() || nodes.iter().copied().any(driven))
        {
            let voltage_law = !d.has_nonlinear_charge()
                && matches!(nodes, [GROUND, branch, ..] if voltage_laws.contains(branch));
            let fixed_feedback = c.transitions.is_empty() && d.has_constant_feedback(&fixed);
            for (i, &row) in nodes.iter().enumerate() {
                if voltage_law && i >= 2 {
                    continue;
                }
                for (j, &col) in nodes.iter().enumerate() {
                    if fixed_feedback && !fixed(col) {
                        continue;
                    }
                    let reactive = d.has_nonlinear_charge() && d.charge_entry(i, j);
                    if reactive || d.has_nonlinear_resist() && d.resist_entry(i, j) {
                        mark(row, col, reactive);
                    }
                }
            }
        }
    }
    for native in c.core.layouts.iter() {
        if native.rows().iter().any(|&i| ac[i]) {
            for (row, col, reactive) in native.entries() {
                if row != GROUND
                    && native.is_thermal_row(row.0)
                    && !ac[row.0]
                    && g.row(row.0).iter().all(|&(c, v)| c == row.0 || v == 0.)
                    && cap.row(row.0).iter().all(|&(c, v)| c == row.0 || v == 0.)
                {
                    continue;
                }
                mark(row, col, reactive);
            }
        }
    }
    if slots.nnz() == 0 {
        return Ok(None);
    }
    Ok(Some(dynamic_slots((g, cap), &slots, &storage, ports)?))
}

fn intrinsic_device_count(c: &Circuit) -> usize {
    let core = &c.core;
    // A MOS1 with Meyer storage registers the gate separately from the
    // channel. Its partition can be constant throughout a driven orbit.
    let gates = core
        .sens_devices
        .ordinary()
        .iter()
        .filter(|(_, d)| matches!(d, crate::circuit::sens::Device::Mos1(_, Some(_), _)))
        .count();
    core.diode_charge_count + core.mos1_group.len() + gates + core.bjts.len()
}

fn intrinsic_devices(c: &Circuit) -> bool {
    // A fixed affine load contributes the same constant Jacobians as a
    // linear stamp. Only devices capable of varying need a drive mask.
    c.core.layouts.is_empty()
        && c.core
            .devices
            .iter()
            .filter(|d| !d.0.has_constant_jacobian())
            .count()
            == intrinsic_device_count(c)
}

// Only arbitrary feedback laws need to demonstrate modulation on the
// mesh. A compact model can stay in a constant partition (e.g. cutoff).
// Keep the full graph for elimination, but seed the variation requirement
// only at equations that an unverified law can actually stamp.
fn variation_mask(c: &Circuit, driven: Option<DrivenSlots>) -> Option<DrivenSlots> {
    let mut slots = driven.filter(|s| !s.rows.is_empty())?;
    let core = &c.core;
    // A JFET can also have a constant partition. Limit this exception to
    // variation checks, leaving sampled feedback and wave proofs unchanged.
    if !core.layouts.is_empty()
        || core.devices.len()
            != intrinsic_device_count(c) + core.jfets.len() + core.external_devices.len()
    {
        return Some(slots);
    }
    if core.external_devices.is_empty() {
        return None;
    }
    let mut required = vec![false; slots.dependents.len()];
    // pinned_supplies excludes branches used by other elements. A sensed
    // supply current would expose the individual shunt modulation.
    let pinned = c.pinned_supplies(required.len());
    let mut modulation = BTreeMap::new();
    for &index in &core.external_devices {
        let d = &*core.devices[index].0;
        if d.has_constant_jacobian() {
            continue;
        }
        if let Some((out, add, law)) = d.shunt_modulation(&pinned) {
            *modulation.entry((out, law)).or_insert(0isize) += if add { 1 } else { -1 };
            continue;
        }
        for (i, &pin) in d.nodes().iter().enumerate() {
            let row = c.residual_row(pin);
            if row != GROUND && super::stamps_terminal(d, i) {
                required[row.0] = true;
            }
        }
    }
    // Complementary shunts on one node have constant total conductance.
    // The pinned control columns still participate in the sampled pencil.
    for ((out, _), balance) in modulation {
        let row = c.residual_row(out);
        if balance != 0 && row != GROUND {
            required[row.0] = true;
        }
    }
    slots.rows.retain(|&row| required[row]);
    (!slots.rows.is_empty()).then_some(slots)
}

// The behavioral adapter identifies its complete bound expression by the
// checkpoint identity of B:{expr:?}. Reconstruct a candidate polynomial in
// terminal voltages, in the adapter's sum-of-products representation. Other
// spellings or a change to that representation conservatively keep the mask.
fn polynomial_identity(
    offset: f64,
    gradient: &[f64],
    quadratic: &[(f64, [usize; 2])],
) -> Option<u64> {
    let mut terms = Vec::new();
    let mut add = |coefficient: f64, factors: &[usize]| {
        if coefficient == 0. {
            return;
        }
        let mut term = format!("Number({:?})", coefficient.abs());
        if coefficient < 0. && terms.is_empty() {
            term = format!("Neg({term})");
        }
        for i in factors {
            term = format!(r#"Op("*", {term}, Op("-", Input({i}), Input(1)))"#);
        }
        terms.push((coefficient < 0., term));
    };
    add(offset, &[]);
    for (i, &g) in gradient.iter().enumerate() {
        if i != 1 {
            add(g, &[i]);
        }
    }
    for (h, pair) in quadratic {
        add(*h, pair);
    }
    // The expression tree is left associative.
    let (first, rest) = terms.split_first()?;
    let mut expr = String::from("B:");
    for (negative, _) in rest.iter().rev() {
        expr.push_str(if *negative {
            r#"Op("-", "#
        } else {
            r#"Op("+", "#
        });
    }
    expr.push_str(&first.1);
    for (_, term) in rest {
        expr.push_str(", ");
        expr.push_str(term);
        expr.push(')');
    }
    Some(crate::fnv1a(crate::FNV_OFFSET, expr.as_bytes()))
}

// A grounded output may have an affine shunt and a separate quadratic
// injection from imposed voltages. Analytic derivatives give the coefficients
// of a candidate law, never proof that higher terms are absent. Require the
// identity of the entire law before releasing any structural feedback slot.
fn affine_feedback(d: &dyn crate::DeviceEval, pinned: &[bool]) -> bool {
    if d.behavioral_source().is_none() || !d.is_time_invariant() || d.has_nonlinear_charge() {
        return false;
    }
    let Some(identity) = d.checkpoint_fingerprint() else {
        return false;
    };
    let nodes = d.nodes();
    let &[out, GROUND, ref controls @ ..] = nodes else {
        return false;
    };
    if out == GROUND
        || nodes.len() > MAX_DRIVEN_ORDER
        || controls.iter().any(|&v| v == GROUND || !pinned[v.0])
    {
        return false;
    }
    let n = nodes.len();
    let bias = vec![0.; n];
    let mut stamp = crate::LocalStamp::with_capacity(n);
    let mut quadratic = Vec::new();
    for axis in 0..n {
        if axis == 1 {
            continue;
        }
        stamp.clear(n);
        if !d.ac_jacobian_partial(&bias, axis, &mut stamp) || stamp.jf.len() != n * n {
            return false;
        }
        for (j, &h) in stamp.jf[..n].iter().enumerate().skip(axis) {
            if h == 0. || j == 1 {
                continue;
            }
            if axis == 0 || !h.is_finite() {
                return false;
            }
            quadratic.push((if j == axis { h * 0.5 } else { h }, [axis, j]));
        }
    }
    stamp.clear(n);
    d.evaluate(
        &crate::EvalPoint {
            x: &bias,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: true,
        },
        &mut stamp,
    );
    stamp.validate(n, false).is_ok()
        && polynomial_identity(stamp.f[0], &stamp.jf[..n], &quadratic) == Some(identity)
}

// Only compact models and identified affine feedback laws may use
// arbitrary sampled support. A unilateral current has a narrower test below.
fn allows_sampled_drive(c: &Circuit) -> bool {
    let core = &c.core;
    let intrinsic = intrinsic_device_count(c);
    if core.devices.len() == intrinsic {
        return true;
    }
    let pinned = c.pinned_supplies(core.init.len());
    core.devices
        .iter()
        .filter(|d| !d.0.has_constant_jacobian() && !affine_feedback(&*d.0, &pinned))
        .count()
        == intrinsic
}

// A grounded, memoryless transconductor can reserve both terminal rows
// and columns (e.g. typed VAMS). Isolate its stamp against the linear
// circuit. Require a materially modulated transfer and exactly zero
// self and reverse stamps, including on every confirmation mesh.
fn unilateral_transfer(c: &Circuit, fine: &[Jacobian]) -> Option<[usize; 2]> {
    let core = &c.core;
    let [device] = core.devices.as_slice() else {
        return None;
    };
    let d = &*device.0;
    let &[a, b, GROUND] = d.nodes() else {
        return None;
    };
    if a == b
        || a == GROUND
        || b == GROUND
        || !core.diodes.is_empty()
        || !core.layouts.is_empty()
        || !core.shorts.is_empty()
        || !d.is_time_invariant()
        || !d.has_nonlinear_resist()
        || d.has_nonlinear_charge()
        || d.behavioral_source().is_some()
        || d.checkpoint_fingerprint().is_none()
    {
        return None;
    }
    let first = &fine[0].0;
    [[a.0, b.0], [b.0, a.0]].into_iter().find(|&[i, j]| {
        first.get(i, i) == core.g.get(i, i)
            && first.get(j, j) == core.g.get(j, j)
            && first.get(j, i) == core.g.get(j, i)
            && fine
                .iter()
                .any(|(g, _)| changed_columns(first, g, i).any(|k| k == j))
    })
}

// Keep the union of entries which actually change, including values
// appearing or disappearing at zero crossings. A device can have both a
// modulated transfer and a constant diagonal stamp. Keep its full stencil
// initially because narrow conductance pockets can miss both first grids.
struct SampledDrive<'a> {
    reference: &'a Jacobian,
    changed: Matrix,
    reactive: Matrix,
    transfer: Option<[usize; 2]>,
}

impl<'a> SampledDrive<'a> {
    fn new(c: &Circuit, fine: &'a [Jacobian], other: &[Jacobian]) -> Option<Self> {
        let transfer = if allows_sampled_drive(c) {
            None
        } else {
            Some(unilateral_transfer(c, fine)?)
        };
        let reference = &fine[0];
        let n = reference.0.dim();
        let mut history = Self {
            reference,
            changed: Matrix::new(n),
            reactive: Matrix::new(n),
            transfer,
        };
        history.observe(&fine[1..]);
        history.observe(other);
        Some(history)
    }

    fn observe(&mut self, mesh: &[Jacobian]) {
        let (g0, c0) = self.reference;
        for (g, c) in mesh {
            if let Some([i, j]) = self.transfer {
                for (r, s) in [(i, i), (j, j), (j, i)] {
                    if g.get(r, s) != g0.get(r, s) {
                        self.changed.add(r, s, 1.);
                    }
                }
            }
            for (base, current, reactive) in [(g0, g, false), (c0, c, true)] {
                for i in 0..base.dim() {
                    if base.row(i) == current.row(i) {
                        continue;
                    }
                    for j in changed_columns(base, current, i) {
                        self.changed.add(i, j, 1.);
                        if reactive {
                            self.reactive.add(i, j, 1.);
                        }
                    }
                }
            }
        }
    }

    // Only confirmation grids may use sampled support. Rebuild it on each
    // so a newly visible feedback path always counts.
    fn refined(&mut self, mesh: &[Jacobian], level: usize) -> Result<Option<DrivenSlots>> {
        self.observe(mesh);
        if level < 3 {
            return Ok(None);
        }
        let (g, cap) = self.reference;
        let slots = dynamic_slots((g, cap), &self.changed, &self.reactive, &[])?;
        if self.transfer.is_some() && (self.changed.nnz() != 1 || !slots.rows.is_empty()) {
            return Ok(None);
        }
        Ok(Some(slots))
    }
}

fn dynamic_slots(
    (g, cap): (&Matrix, &Matrix),
    slots: &Matrix,
    storage: &Matrix,
    ports: &[WavePort],
) -> Result<DrivenSlots> {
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
        // An algebraic diagonal block has only zero multipliers, even
        // when a pumped control varies inside it. Include possible charge
        // stamps that happen to be zero at DC, and delayed feedback.
        let dynamic = !ports.is_empty()
            || block.iter().any(|&(i, _)| {
                cap.row(i)
                    .iter()
                    .chain(storage.row(i))
                    .any(|&(j, v)| v != 0. && owner[j].is_some())
            });
        for &(i, _) in &block {
            if dynamic && slots.row(i).iter().any(|&(j, _)| owner[j].is_some()) {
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
    Ok(driven)
}

#[derive(Default, PartialEq)]
enum Analysis {
    #[default]
    Driven,
    Noise,
    Shooting,
}

#[derive(Default)]
struct Boundary<'a> {
    ports: &'a [WavePort],
    circuit: Option<&'a Circuit>,
    analysis: Analysis,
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
    fine.iter().chain(coarse).try_for_each(check_jacobian)?;
    let pinned = std::cell::OnceCell::new();
    let (g0, c0) = &fine[0];
    let pins = || {
        pinned.get_or_init(|| match boundary.circuit {
            Some(c) => c.pinned_supplies(g0.dim()),
            None => vec![false; g0.dim()],
        })
    };
    let shunts = boundary
        .circuit
        .map_or_else(|| vec![None; g0.dim()], Circuit::capacitor_shunts);
    // Keep the shooting and wave budgets independent of the smaller HB
    // threshold. The larger dense order still applies inside sparse blocks.
    let dense_order = match boundary.analysis {
        Analysis::Driven | Analysis::Noise => MAX_DRIVEN_ORDER,
        Analysis::Shooting => MAX_DENSE_ORDER,
    };
    let mut total_samples = 0;
    let mut spectrum = |samples: &[Jacobian], rows: &[_], fixed: bool, d: Option<&DrivenSlots>| {
        let mask = d.map(|slots| slots.charge_mask(rows));
        total_samples += samples.len();
        let n = rows.len();
        let sparse = ports.is_empty()
            && (n > dense_order
                // A fixed supply can carry charge but its voltage perturbation
                // is exactly zero. Use the block reduction even on small
                // pencils so charge elimination cannot turn that constraint
                // into a tiny negative step eigenvalue.
                || fixed && rows.iter().any(|&i| pins()[i])
                || !fixed
                    && boundary.analysis != Analysis::Noise
                    && sparse_charge(n, boundary.circuit)
                || batch_size(n, &samples[0], 1, samples.len()).is_err()
                || check_mesh(&samples[0], samples.len()).is_err()
                || check_lumped_work(n, total_samples).is_err());
        let (values, resolved) = if sparse {
            sparse_spectrum(
                samples,
                rows,
                f0,
                pins(),
                &shunts,
                mask.as_deref(),
                if fixed {
                    SparseMesh::Constant
                } else if boundary.analysis == Analysis::Driven {
                    SparseMesh::Driven {
                        total_samples: total_samples + coarse.len(),
                    }
                } else {
                    SparseMesh::Sampled
                },
            )
        } else {
            batch_size(rows.len().max(ports.len()), &samples[0], 1, samples.len())?;
            let mut work = (rows.len() as u128).pow(3) * samples.len() as u128;
            let mut scratch = None;
            for sample in samples {
                let poles = check_poles_into(
                    sample,
                    rows,
                    &shunts,
                    f0 * samples.len() as f64,
                    fixed,
                    &mut work,
                    &mut scratch,
                );
                // The frozen pencil disconnects delayed waves. Its poles
                // alone cannot establish growth in the closed loop.
                if ports.is_empty() {
                    poles?;
                } else {
                    poles.map_err(Failure::into_error)?;
                }
            }
            drop(scratch);
            multipliers(samples, rows, f0, ports, mask.as_deref(), fixed, workers)
        }?;
        Ok((values, resolved, sparse))
    };
    let differs =
        |(g, c): &Jacobian| (0..g.dim()).any(|i| g.row(i) != g0.row(i) || c.row(i) != c0.row(i));
    let mut varying = fine.iter().chain(coarse).any(differs);
    // A modulated transfer between distinct diagonal blocks cannot change
    // their poles. Noise still checks its own projected conversion pencil.
    let feedforward = boundary.analysis == Analysis::Noise
        && ports.is_empty()
        && driven.is_some_and(|slots| slots.rows.is_empty());
    if driven.is_none() && !varying || feedforward {
        let sample = &fine[..1];
        let rows = driven_rows(sample, ports)?;
        return match spectrum(sample, &rows, true, None) {
            Err(Failure::Growing(_)) if varying => {
                Err(Failure::Growing(error(NOISE_REQUIRES_DECAY)))
            }
            result => result.map(|_| ()),
        };
    }

    // Compare successive, nested meshes of the actual Fourier orbit. For
    // first-order backward Euler the difference estimates the remaining
    // fine-grid error. Leave a safety factor before deciding the sign.
    let mut count = fine.len();
    let mut rows = driven_rows(fine, ports)?;

    // Only refine masks inferred from a device stencil. Without an
    // underlying device, an explicitly driven row remains authoritative.
    let mut history = boundary
        .circuit
        .filter(|c| driven.is_some() && (ports.is_empty() || intrinsic_devices(c)))
        .filter(|c| !c.core.devices.is_empty() || !c.core.layouts.is_empty())
        .and_then(|c| SampledDrive::new(c, fine, coarse));
    let mut next_mesh = |count: usize| {
        if !ports.is_empty() {
            check_mesh(&fine[0], count)?;
        } else if count as u128 * (256 + 64 * g0.dim() as u128 + 16 * (g0.nnz() + c0.nnz()) as u128)
            > 8 << 30
        {
            return Err(error("HB sparse mesh memory limit"));
        }
        let samples = refine(count)?;
        samples.iter().try_for_each(check_jacobian)?;
        let rows = driven_rows(&samples, ports)?;
        Ok((samples, rows))
    };
    // Growth during part of a period can coexist with net decay. If a
    // frozen mode is too fast for the conversion grid, refine until the
    // same pole screen passes before starting any multiplier comparisons.
    // Reserve room for the new base and its four doublings (1+2+4+8+16).
    const REFINEMENTS: usize = 4;
    const COMPARISON_SAMPLES: usize = (2 << REFINEMENTS) - 1;
    let mut first = spectrum(fine, &rows, false, driven);
    while matches!(
        first,
        Err(Failure::Unresolved(AmsError::FloquetUnresolved(_)))
    ) && ports.is_empty()
        && rows.len() <= 16
        && count <= MAX_DRIVEN_SAMPLES / (2 * COMPARISON_SAMPLES)
    {
        count *= 2;
        check_mesh(&fine[0], count << REFINEMENTS)?;
        let (samples, refined_rows) = next_mesh(count)?;
        rows = refined_rows;
        varying |= samples.iter().any(differs);
        if let Some(h) = &mut history {
            h.observe(&samples);
        }
        first = spectrum(&samples, &rows, false, driven);
    }
    let (mut previous, mut resolved, _) = first?;
    let mut previous_stable = false;
    for level in 1..=REFINEMENTS {
        count *= 2;
        let (samples, rows) = next_mesh(count)?;

        let observed = history
            .as_mut()
            .map_or(Ok(None), |h| h.refined(&samples, level))?;
        // A varying MOS transconductance may feed a fixed RC pole.
        // Even then the wave return must contract on the entire mesh.
        if ports.is_empty()
            && level == REFINEMENTS
            && observed.as_ref().is_some_and(|d| d.rows.is_empty())
        {
            let sample = &fine[..1];
            spectrum(sample, &driven_rows(sample, ports)?, true, None)?;
            return Ok(());
        }
        let (current, block_evidence, sparse) =
            spectrum(&samples, &rows, false, observed.as_ref().or(driven))?;
        resolved = block_evidence;
        let floor = if sparse {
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
#[path = "stability_tests.rs"]
mod tests;

#[cfg(test)]
mod driven_regressions {
    use super::*;
    use crate::{
        AnalyticWaveform, CircuitBuilder, DeviceEval, DiodeCapacitance, EvalFlags, EvalPoint,
        LocalStamp, Source,
    };

    const F0: f64 = 1e6;

    fn sine(peak: f64) -> Result<Source> {
        Ok(Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., peak, F0],
            1e-9,
            F0.recip(),
        )?))
    }

    // Solve the original Fourier equations so the two independent stability
    // checks can inspect the orbit even when publication is refused.
    pub(super) fn stationary(c: &Circuit, k: usize) -> Result<HarmonicBalance> {
        let (system, seed) = c.driven_hb(F0, k, None)?;
        let (harmonics, _) = system.stationary_counted(seed)?;
        Ok(HarmonicBalance {
            harmonics,
            frequency_hz: F0,
            fft_size: system.system.n,
        })
    }

    #[test]
    fn large_rc_mesh_replays_every_harmonic_bit_exactly() -> Result<()> {
        let run = |workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let input = b.node("in");
            b.voltage(input, GROUND, sine(1.)?);
            let nodes: Vec<_> = (0..23 * 23).map(|i| b.node(&format!("x{i}"))).collect();
            b.resistor(input, nodes[0], 10.);
            for (i, &v) in nodes.iter().enumerate() {
                b.capacitor(v, GROUND, 10e-12);
                if i >= 23 {
                    b.resistor(nodes[i - 23], v, 10.);
                }
                if i % 23 != 0 {
                    b.resistor(nodes[i - 1], v, 10.);
                }
            }
            let out = *nodes.last().unwrap();
            b.resistor(out, GROUND, 500.);
            let circuit = b.build()?;
            circuit.set_osdi_workers(workers);
            let orbit = circuit.harmonic_balance(F0, 3)?;
            // Corner transfer from the cosine modes of the square grid
            // with the source and load conductances applied at its corners.
            assert!((2. * orbit.harmonics[1][out.0].abs() - 0.679014508165).abs() < 1e-10);
            Ok(orbit)
        };
        assert!(same_orbit(&run(1)?, &run(4)?));
        Ok(())
    }

    #[test]
    fn capacitive_coupling_cannot_supply_a_missing_ground_return() {
        // All three nodes share a pencil block. A capacitor alone joins
        // the anchored first node to the resistive pair at the far end.
        let mut g = Matrix::new(3);
        let mut c = Matrix::new(3);
        for i in 0..3 {
            g.add(i, i, 1.);
            c.add(i, i, 1.);
        }
        g.add(1, 2, -1.);
        g.add(2, 1, -1.);
        c.add(0, 1, -0.5);
        c.add(1, 0, -0.5);
        for shunt in [0., -0.01, 1e-12, 0.01] {
            let mut pencil = (g.clone(), c.clone());
            pencil.0.add(2, 2, shunt);
            assert_eq!(scaled_rc_decay(&pencil, DECAY_MARGIN), shunt > DECAY_MARGIN);
        }
    }

    #[test]
    fn sampled_plate_group_cannot_discard_a_small_charge_return() {
        let linear = Matrix::new(2);
        let group = FloatingGroup {
            rows: vec![0, 1],
            hub: 0,
            subtract: Some(&linear),
        };
        let mut c = Matrix::new(2);
        c.add(0, 0, 1.);
        c.add(0, 1, -1.);
        c.add(1, 0, -1.);
        c.add(1, 1, 1. + 2_f64.powi(-48));
        assert!(!group.conserved(&(Matrix::new(2), c)));
    }

    #[test]
    fn diode_shunt_survives_a_large_coupling_capacitor() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [input, p, n] = ["in", "p", "n"].map(|name| b.node(name));
        b.voltage(input, GROUND, sine(0.01)?);
        b.resistor(input, p, 1e3);
        b.capacitor(p, n, 1.);
        b.diode_with_capacitance(
            n,
            GROUND,
            1e-14,
            0.025865,
            DiodeCapacitance::new(1e-15, 1., 0.5, 0.5, 0.)?,
        );
        b.vccs(n, GROUND, n, GROUND, -2e-3);
        let c = b.build()?;
        let orbit = stationary(&c, 5)?;
        // The slow differential pole is near -0.002 rad/s. Removing the
        // 1 fF ground return would lose the common pole near +1e12 rad/s.
        let result = assess_driven(&c, &orbit, &c, 1, None);
        assert!(result.is_err(), "{result:?}");
        let mut sample = c.transient_jacobians(0., &c.initial())?;
        assert!(FloatingPlan::build(&c, std::slice::from_ref(&sample))
            .eliminations
            .is_empty());
        // Even a return rounded out of the assembled matrix cannot be
        // treated as an algebraic common mode.
        sample.1 = c.core.q.lin.clone();
        let plan = FloatingPlan::build(&c, std::slice::from_ref(&sample));
        assert!(plan.apply_one(&mut sample).is_err());
        Ok(())
    }

    // Mirror the current-source adapter's [output, ground, control] stencil.
    enum CurrentLaw {
        Window([Node; 3]),
        Square([Node; 3]),
        SquareWithWindow([Node; 3]),
    }

    impl DeviceEval for CurrentLaw {
        fn nodes(&self) -> &[Node] {
            match self {
                Self::Window(nodes) | Self::Square(nodes) | Self::SquareWithWindow(nodes) => nodes,
            }
        }
        fn behavioral_source(&self) -> Option<&str> {
            Some("B")
        }
        fn checkpoint_fingerprint(&self) -> Option<u64> {
            // The bound expression for the square-law adapter reads
            // 0.001*v(out) + 0.001*v(in)*v(in).
            let law = match self {
                Self::Square(_) => concat!(
                    r#"B:Op("+", Op("*", Number(0.001), Op("-", Input(0), Input(1))), "#,
                    r#"Op("*", Op("*", Number(0.001), Op("-", Input(2), Input(1))), "#,
                    r#"Op("-", Input(2), Input(1))))"#,
                ),
                Self::Window(_) => "window",
                Self::SquareWithWindow(_) => "square with window",
            };
            Some(crate::fnv1a(crate::FNV_OFFSET, law.as_bytes()))
        }
        fn noise_capability(&self) -> crate::NoiseCapability {
            crate::NoiseCapability::WhiteOnly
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
        fn resist_entry(&self, row: usize, _: usize) -> bool {
            row < 2
        }
        fn ac_jacobian_partial(&self, x: &[f64], axis: usize, out: &mut LocalStamp) -> bool {
            if matches!(self, Self::Window(_))
                || matches!(self, Self::SquareWithWindow(_)) && x[2] != x[1]
            {
                return false;
            }
            out.clear(3);
            let h = [0., -0.002, 0.002][axis];
            out.jf[..6].copy_from_slice(&[0., -h, h, 0., h, -h]);
            true
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let (y, x) = (p.x[0] - p.x[1], p.x[2] - p.x[1]);
            let (g, injection, dx) = match self {
                Self::Window(_) | Self::SquareWithWindow(_) => {
                    let width = 5.154847020775219e-6;
                    let z = (x - 0.9107118931661992) / width;
                    let dip = 200. * (-z * z).exp();
                    let slope = y * dip * 2. * z / width;
                    if matches!(self, Self::Window(_)) {
                        (1e-5 - dip, 1e-6 * x, 1e-6 + slope)
                    } else {
                        (0.001 - dip, 0.001 * x * x, 0.002 * x + slope)
                    }
                }
                Self::Square(_) => (0.001, 0.001 * x * x, 0.002 * x),
            };
            s.f[0] = g * y + injection;
            s.f[1] = -s.f[0];
            s.jf[..6].copy_from_slice(&[g, -g - dx, dx, -g, g + dx, -dx]);
            EvalFlags::default()
        }
    }

    #[test]
    fn unsampled_negative_conductance_blocks_hb_and_pnoise() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [input, out] = ["in", "out"].map(|name| b.node(name));
        b.voltage(input, GROUND, sine(1.)?);
        b.device(Box::new(CurrentLaw::Window([out, GROUND, input])));
        b.capacitor(out, GROUND, 1e-12);
        let c = b.build()?;
        let orbit = stationary(&c, 5)?;
        // Integrating -g(sin(2πf₀t))/C over one cycle gives log |μ| ≈ +1398.
        // The sampled derivative is +10 µS even on the last refinement.
        let hb = c.harmonic_balance(F0, 5);
        let noise = c.hb_pnoise(&orbit, 1e5, out, |_, _| Ok(vec![]));
        for err in [hb.unwrap_err(), noise.unwrap_err()] {
            assert!(err.to_string().contains("Floquet"), "{err}");
        }
        let state = |t: f64| {
            let mut x = c.initial();
            x[input.0] = (std::f64::consts::TAU * F0 * t).sin();
            x
        };
        let steps: Vec<_> = (0..64)
            .map(|k| {
                let t = k as f64 / (64. * F0);
                (t, state(t))
            })
            .collect();
        let steps = steps
            .iter()
            .map(|(t, x)| (*t, x.as_slice()))
            .collect::<Vec<_>>();
        let shooting = c.require_forced_stability(0., F0.recip(), &steps, state, || Ok(true));
        assert!(shooting.unwrap_err().to_string().contains("Floquet"));
        Ok(())
    }

    #[test]
    fn local_square_law_curvature_does_not_prove_constant_feedback() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [input, out] = ["in", "out"].map(|name| b.node(name));
        b.voltage(input, GROUND, sine(1.)?);
        b.device(Box::new(CurrentLaw::SquareWithWindow([out, GROUND, input])));
        b.capacitor(out, GROUND, 1e-12);
        let c = b.build()?;
        // All sampled derivatives match the safe square law, including
        // its Hessian at zero. Only the feedforward derivative varies.
        let orbit = stationary(&c, 5)?;
        assert!(assess_driven(&c, &orbit, &c, 1, None).is_err());
        Ok(())
    }

    #[test]
    fn tabulated_law_keeps_its_driven_row_on_flat_samples() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [input, out] = ["in", "out"].map(|name| b.node(name));
        b.voltage(input, GROUND, sine(1.)?);
        b.device(Box::new(crate::TabulatedPassive::resistor(
            [input, out],
            300.,
            &[-1., 0.9, 0.900001, 0.900002, 1.],
            &[300.],
            &[1e5, 1e5, 2e5, 1e5, 1e5],
        )?));
        b.capacitor(out, GROUND, 1e-12);
        let c = b.build()?;
        let mut orbit = HarmonicBalance {
            frequency_hz: F0,
            harmonics: vec![vec![Z::default(); c.core.init.len()]; 2],
            fft_size: 16,
        };
        orbit.harmonics[1][input.0].im = -0.5;
        let dc = c.transient_jacobians(0., &c.initial())?;
        let driven = orbit_driven_blocks(&c, &orbit, &dc)?.unwrap();
        assert!(driven.rows.contains(&out.0));
        let rows = [out.0];
        let (_, resolved) = sparse_spectrum(
            std::slice::from_ref(&dc),
            &rows,
            F0,
            &c.pinned_supplies(dc.0.dim()),
            &c.capacitor_shunts(),
            Some(&driven.charge_mask(&rows)),
            SparseMesh::Sampled,
        )
        .map_err(Failure::into_error)?;
        assert!(!resolved);
        let result = certify(
            &vec![dc.clone(); 16],
            &[],
            Some(&driven),
            F0,
            Boundary {
                ports: &[],
                circuit: Some(&c),
                analysis: Analysis::Driven,
            },
            1,
            |n| Ok(vec![dc.clone(); n]),
        );
        assert!(matches!(result, Err(Failure::Unresolved(_))), "{result:?}");
        Ok(())
    }

    #[test]
    fn ac_coupled_square_law_stage_has_a_decaying_differential_mode() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [x, n1, n2] = ["x", "n1", "n2"].map(|name| b.node(name));
        b.voltage(x, GROUND, sine(1e-3)?);
        b.resistor(x, n1, 50.);
        b.resistor(n1, GROUND, 1e4);
        b.resistor(n2, GROUND, 50.);
        b.capacitor(n1, n2, 1e-6);
        b.diode_with_capacitance(
            n2,
            n1,
            1e-14,
            0.025865,
            DiodeCapacitance::new(1e-14, 1., 0.5, 0.5, 0.)?,
        );
        b.device(Box::new(CurrentLaw::Square([n1, GROUND, x])));
        let c = b.build()?;
        // The pinned input leaves 21.1 mS and 20 mS in series across C3.
        // The diode changes the differential pole only at roundoff scale.
        let orbit = c.harmonic_balance(F0, 3)?;
        c.hb_pnoise(&orbit, 1e5, n2, |_, _| Ok(vec![]))?;
        Ok(())
    }
}

#[cfg(test)]
mod pinned_supply_tests {
    use super::*;
    use crate::{Bjt, BjtModel, BjtType, CircuitBuilder, Source};

    // At zero bias the BJT stamps are tiny. With the base pinned, the
    // (c, e) capacitance matrix is approximately [[10, -10], [-10, 11]].
    fn pinned_base(cells: usize) -> Result<(CircuitBuilder, Node, Node)> {
        let mut b = CircuitBuilder::new();
        let [c, base, e] = ["c", "b", "e"].map(|name| b.node(name));
        let mut model = BjtModel::default();
        model.set("cjs", 0.)?;
        model.set("cje", 1e-12)?;
        b.bjt(Bjt::new(BjtType::Npn, [c, base, e, GROUND], model, 300.15)?);
        b.voltage(base, GROUND, Source::Dc(0.));
        b.capacitor(c, e, 10.);
        b.capacitor(base, e, 1.);
        for i in 0..cells {
            let node = b.node(&format!("rc{i}"));
            b.resistor(node, GROUND, 1.);
            b.capacitor(node, GROUND, 1.);
        }
        Ok((b, c, e))
    }

    #[test]
    fn sparse_hb_detects_growing_pinned_base_mode() -> Result<()> {
        // det(G + s C) = 10 s² - 9 s - 2 has a pole at +1.0844 rad/s.
        let (mut b, c, e) = pinned_base(MAX_DENSE_ORDER + 1)?;
        b.resistor(c, GROUND, 1.);
        b.vccs(e, GROUND, e, GROUND, -2.);
        let circuit = b.build()?;
        let orbit = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![vec![Z::default(); circuit.core.init.len()]; 2],
            fft_size: 16,
        };
        let result = assess_driven(&circuit, &orbit, &circuit, 1, None);
        assert!(matches!(result, Err(Failure::Growing(_))), "{result:?}");
        Ok(())
    }

    #[test]
    fn sparse_shooting_certifies_decaying_pinned_base_pair() -> Result<()> {
        // det(G + s C) = 10 s² + 5 s + 22.5 gives Re(s) = -0.25 rad/s.
        let (mut b, c, e) = pinned_base(16)?;
        b.resistor(c, GROUND, 0.1);
        b.vccs(c, GROUND, e, GROUND, 1.);
        b.vccs(e, GROUND, c, GROUND, -12.5);
        b.resistor(e, GROUND, 1.);
        // Vary one independent RC cell to reach the sparse shooting check
        // while keeping the transistor block constant.
        let rc = b.node("rc0");
        b.diode(rc, GROUND, 1e-3, 0.025);
        let circuit = b.build()?;
        let state = |t: f64| {
            let mut x = circuit.initial();
            x[rc.0] = 0.025 * (std::f64::consts::TAU * t).cos();
            x
        };
        circuit.require_forced_stability(
            0.,
            1.,
            &[(0.5, &state(0.5)), (1., &state(1.))],
            state,
            || Ok(true),
        )
    }

    #[test]
    fn constant_pencil_keeps_pinned_hub_on_a_feedforward_pump() -> Result<()> {
        let (mut b, c, e) = pinned_base(MAX_DENSE_ORDER + 1)?;
        b.resistor(c, GROUND, 1.);
        b.vccs(e, GROUND, e, GROUND, -2.);
        // The pumped diode changes the supply current only. The constant
        // diagonal pencil has the same growing pole as the unpumped pair.
        let pump = b.node("pump");
        b.voltage(pump, GROUND, crate::Source::Dc(0.));
        b.diode(pump, GROUND, 1e-12, 0.025);
        let circuit = b.build()?;
        let mut orbit = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![vec![Z::default(); circuit.core.init.len()]; 2],
            fft_size: 16,
        };
        orbit.harmonics[1][pump.0].re = 0.01;
        let dc = circuit.transient_jacobians(0., &circuit.initial())?;
        assert!(orbit_driven_blocks(&circuit, &orbit, &dc)?
            .unwrap()
            .rows
            .is_empty());
        let result = assess_driven(&circuit, &orbit, &circuit, 1, None);
        assert!(matches!(result, Err(Failure::Growing(_))), "{result:?}");
        Ok(())
    }
}
