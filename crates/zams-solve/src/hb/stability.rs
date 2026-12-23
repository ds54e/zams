//! Floquet test on the supplied Fourier orbit. Propagate charge perturbations
//! so algebraic voltages and branch currents do not introduce unit multipliers.
use super::{parallel, Circuit, HarmonicBalance, Jacobian, Z};
use crate::{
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
const MAX_WAVE_ORDER: usize = 64;
const MAX_STEP_BYTES: usize = 32 * 1024 * 1024;
const MAX_DENSE_WORK: u128 = 1 << 36;

// Budget the full MNA pencil (including possible dense LU fill), assembly
// and solve vectors, plus charge maps and eigensolver scratch per worker.
fn batch_size(n: usize, sample: &Jacobian, workers: usize, count: usize) -> Result<usize> {
    let dim = sample.0.dim() as u128;
    let slots = sample.0.nnz() as u128 + sample.1.nnz() as u128;
    let bytes = 128 * (n as u128).pow(2) + 32 * dim * dim + 128 * slots + 256 * dim;
    let capacity = MAX_STEP_BYTES as u128 / bytes.max(1);
    if capacity == 0 {
        return Err(error(
            "HB PNoise Floquet stability undecidable above the step memory limit",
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
            "HB PNoise Floquet stability undecidable above the refined mesh memory limit",
        ));
    }
    Ok(())
}

fn check_lumped_work(n: usize, total_samples: usize) -> Result<()> {
    // n has passed the dense order check. Widen the mesh count before multiplying.
    if (n as u128).pow(3) * total_samples as u128 > MAX_DENSE_WORK {
        return Err(error(
            "HB PNoise Floquet stability undecidable above the dense work limit",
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

fn driven_rows(
    samples: &[Jacobian],
    ports: &[WavePort],
    total_samples: usize,
) -> Result<Vec<usize>> {
    let rows = charge_rows(samples);
    let n = rows.len();
    let limit = if ports.is_empty() {
        MAX_DENSE_ORDER
    } else {
        MAX_WAVE_ORDER
    };
    if n.max(ports.len()) > limit {
        return Err(error(
            "HB PNoise Floquet stability undecidable above the dense dimension limit",
        ));
    }
    if ports.is_empty() {
        check_lumped_work(n, total_samples)?;
    }
    Ok(rows)
}

// A voltage constraint between charge rows gives the step map an exact
// nullspace. QR can return those algebraic modes on either side of zero.
// Only the diagonal block passed to QR contributes to its backward error.
// An isolated scalar is already an eigenvalue, however small it is.
fn any_step_mode(step: &[Vec<Z>], reject: impl Fn(Z) -> bool) -> Result<bool> {
    for block in eigen_blocks(step) {
        if let [i] = block[..] {
            let z = step[i][i];
            if !z.is_finite() || z != Z::default() && reject(z) {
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
        if eigen_block(map)?
            .into_iter()
            .any(|z| !z.is_finite() || z.abs() > zero && reject(z))
        {
            return Ok(true);
        }
    }
    Ok(false)
}

fn check_resolved_step(step: &[Vec<Z>], count: usize) -> Result<()> {
    if any_step_mode(step, |z| {
        (z - Z::new(1., 0.)).norm2() * count as f64 > 0.25
            && z.norm2() >= z.re - 32. * f64::EPSILON * z.abs()
    })? {
        return Err(error(
            "HB PNoise Floquet stability undecidable for an unresolved non-decaying mode",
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

    fn resolved(&self, rows: &[usize], driven: Option<&[bool]>) -> Result<bool> {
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
                return Err(error("HB PNoise requires a stable orbit with all Floquet multipliers inside the unit circle"));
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
) -> Result<(Vec<Z>, bool)> {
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
                for root in eigen(std::mem::take(&mut scratch.charge))? {
                    if !root.is_finite()
                        || (root != Z::default() && root.re <= 64. * f64::EPSILON * root.abs())
                    {
                        return Err(error("HB PNoise Floquet analysis requires a stable orbit with decaying continuous-time poles"));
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
        return Err(error(
            "HB PNoise Floquet stability undecidable for wave feedback",
        ));
    }
    if constant {
        return Ok((Vec::new(), true));
    }
    let matrix: Vec<Vec<_>> = phi
        .into_iter()
        .map(|row| row.into_iter().map(|x| Z::new(x, 0.)).collect())
        .collect();
    if matrix.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("non-finite HB PNoise monodromy"));
    }
    let roots = eigen(matrix)?;
    if roots.iter().any(|mu| !mu.is_finite()) {
        return Err(error("non-finite HB PNoise Floquet multiplier"));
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
    dim: usize,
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
        scratch.autonomous(&(g, c), rows, alpha)?;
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
        crate::floquet::leading_multipliers(n, n, 24, |v| Ok(apply(v)))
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

pub(super) fn check_autonomous(
    samples: &[Jacobian],
    f0: f64,
    sample: impl Fn(f64) -> Result<Jacobian>,
) -> Result<()> {
    let rows = charge_rows(samples);
    if rows.is_empty() {
        return Err(error("empty autonomous Floquet charge dimension"));
    }
    batch_size(rows.len(), &samples[0], 1, 1)?;
    let spectrum = |count| autonomous_multipliers(&rows, samples[0].0.dim(), count, f0, &sample);
    let mut count = (samples.len() / 4).max(64);
    let mut previous = spectrum(count)?;
    let one = Z::new(1., 0.);
    // Coprime refinements sample different phases. Stream both implicit
    // stages so refinement does not retain a mesh of dense Jacobians.
    while count < 4096 {
        count = 2 * count + 1;
        let (phase, transverse) = spectrum(count)?;
        let roundoff = 32. * f64::EPSILON * count as f64;
        let phase_error = (phase - previous.0).abs() * 2. + roundoff;
        let (lower, upper) = radius_bounds(&previous.1, &transverse, 2., roundoff);
        if lower >= 1. {
            return Err(error(
                "unstable transverse Floquet multiplier on autonomous HB orbit",
            ));
        }
        // Resolve a single real +1 multiplier separately from every other
        // multiplier, including a second neutral or nearly neutral mode.
        let phase_offset = (phase - one).abs();
        if phase.im.abs() <= roundoff
            && phase_offset <= 1e-6
            && phase_offset <= phase_error + 1e-9
            && upper + phase_offset + phase_error < 1.
        {
            return Ok(());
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
    result: Result<()>,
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

pub(super) fn check(
    c: &Circuit,
    orbit: &HarmonicBalance,
    fine: &[Jacobian],
    coarse: &[Jacobian],
    refine: impl Fn(usize) -> Result<Vec<Jacobian>>,
) -> Result<()> {
    // Keep one sweep's certificate. Public harmonic coefficients can be
    // edited, and Circuit clones may acquire different COW model data.
    let mut workspace = c.workspace.lock().unwrap();
    let core = Arc::downgrade(&c.core);
    let channels = Arc::downgrade(&c.channels);
    if let Some(saved) = &workspace.hb_stability {
        if saved.core.ptr_eq(&core)
            && saved.channels.ptr_eq(&channels)
            && same_orbit(&saved.orbit, orbit)
        {
            return saved.result.clone();
        }
    }
    let driven = orbit_driven_blocks(c, orbit, &fine[0])?;
    let ports = wave_ports(c)?;
    let result = certify(
        fine,
        coarse,
        driven.as_ref(),
        orbit.frequency_hz,
        &ports,
        workspace.workers,
        refine,
    );
    workspace.hb_stability = Some(Certificate {
        core,
        channels,
        orbit: orbit.clone(),
        result: result.clone(),
    });
    result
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
    let mut slots = Matrix::new(g.dim());
    let mut mark = |row, col: Node| {
        let row = c.residual_row(row);
        if row != GROUND && col != GROUND {
            slots.add(row.0, col.0, 1.);
        }
    };
    let mut ac = vec![false; g.dim()];
    for h in orbit.harmonics.iter().skip(1) {
        for (driven, &v) in ac.iter_mut().zip(h) {
            *driven |= v != Z::default();
        }
    }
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
        if nodes.iter().copied().any(driven) {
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

fn certify(
    fine: &[Jacobian],
    coarse: &[Jacobian],
    driven: Option<&DrivenSlots>,
    f0: f64,
    ports: &[WavePort],
    workers: usize,
    refine: impl Fn(usize) -> Result<Vec<Jacobian>>,
) -> Result<()> {
    let (g0, c0) = &fine[0];
    let differs =
        |(g, c): &Jacobian| (0..g.dim()).any(|i| g.row(i) != g0.row(i) || c.row(i) != c0.row(i));
    let mut varying = fine.iter().chain(coarse).any(differs);
    if driven.is_none() && !varying {
        let sample = &fine[..1];
        let rows = driven_rows(sample, ports, 1)?;
        multipliers(sample, &rows, f0, ports, None, true, workers)?;
        return Ok(());
    }

    // Compare successive, nested meshes of the actual Fourier orbit. For
    // first-order backward Euler the difference estimates the remaining
    // fine-grid error. Leave a safety factor before deciding the sign.
    let mut count = fine.len();
    let mut total_samples = count;
    let rows = driven_rows(fine, ports, total_samples)?;
    let mut peak_order = rows.len();
    let spectrum = |samples: &[Jacobian], rows: &[usize]| {
        let mask = driven.map(|slots| slots.charge_mask(rows));
        multipliers(samples, rows, f0, ports, mask.as_deref(), false, workers)
    };
    let (mut previous, mut resolved) = spectrum(fine, &rows)?;
    let mut previous_stable = false;
    for _ in 0..4 {
        count *= 2;
        total_samples += count;
        if ports.is_empty() {
            check_lumped_work(peak_order, total_samples)?;
        }
        check_mesh(&fine[0], count)?;
        let samples = refine(count)?;
        // Refinement can reveal additional charge rows.
        let rows = driven_rows(&samples, ports, total_samples)?;
        peak_order = peak_order.max(rows.len());
        let (current, block_evidence) = spectrum(&samples, &rows)?;
        resolved = block_evidence;
        let (lower, upper) =
            radius_bounds(&previous, &current, 4., 8. * f64::EPSILON * count as f64);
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
        if lower > 1. {
            return Err(error("HB PNoise requires a stable orbit with all Floquet multipliers inside the unit circle"));
        }
        previous_stable = resolved && upper < 1.;
        previous = current;
    }
    Err(error(if varying && resolved {
        "HB PNoise Floquet stability is numerically undecidable near the unit circle"
    } else {
        "HB PNoise Floquet stability undecidable without material variation in the sampled nonlinear Jacobian"
    }))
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
            &[],
            1,
            |n| Ok(mesh(n)),
        )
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
                &[],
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
            let err = certify(&mesh(64), &mesh(32), None, 1., &[], workers, |n| {
                Ok(mesh(n))
            })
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
        let err = certify(&samples, &samples, None, 1., &[], 1, no_refinement).unwrap_err();
        assert!(err.to_string().contains("dense dimension limit"), "{err}");
    }

    #[test]
    fn driven_lumped_limit_does_not_extend_to_wave_or_autonomous_systems() -> Result<()> {
        let samples = [identity_pencil(256)];
        certify(&samples, &samples, None, 1., &[], 20, no_refinement)?;
        let samples = [identity_pencil(65)];
        let ports = [WavePort {
            input: Node(0),
            launch: vec![],
            group: 0,
        }];
        let wave = certify(&samples, &samples, None, 1., &ports, 20, no_refinement).unwrap_err();
        assert!(wave.to_string().contains("dense dimension limit"), "{wave}");
        let auto = check_autonomous(&samples, 1., |_| Err(error("sampled autonomous pencil")))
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
        let (serial, _) = multipliers(&samples, &rows, 1., &[], None, false, 1)?;
        assert!(serial.iter().all(|z| z.abs() > 0. && z.abs() < 1.));
        let (parallel, _) = multipliers(&samples, &rows, 1., &[], None, false, 20)?;
        for (a, b) in serial.iter().zip(parallel) {
            assert_eq!(
                [a.re.to_bits(), a.im.to_bits()],
                [b.re.to_bits(), b.im.to_bits()]
            );
        }
        Ok(())
    }
}
