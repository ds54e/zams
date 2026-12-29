//! Passive mesh elimination and local assembly for matched DC Newton blocks.
use super::*;
use crate::linear::amg_pcg::{self, AmgPcg};

const AMG_MIN_ROWS: usize = 4096;
const AMG_TOL: f64 = 1e-12;
const AMG_ITERATIONS: usize = 128;
const SMALL_BOUNDARY: usize = 512;
const MIN_PEX_INTERIOR: usize = 2048;

pub(super) fn passive_branches(
    c: &Circuit,
    t: f64,
    guess: &[f64],
    backend: &Backend,
    terms: DcTerms,
) -> Option<Vec<f64>> {
    let core = &c.core;
    if !terms.clean()
        || !c.is_purely_linear_for_lu_reuse()
        || !core.dc_chords.is_empty()
        || c.doctor.is_some()
        || !matches!(backend, Backend::Auto | Backend::Sparse)
    {
        return None;
    }

    let mut w = c.workspace.lock().unwrap();
    w.mode = DC_MODE;
    w.stamp(c, t, guess, Equation::Dc(terms));
    if w.native_error.take().is_some() {
        return None;
    }
    let (a, rhs, mut lu) = branch_factor(core, &w)?;
    w.lu_calls.0 += lu.sparse_numeric()?.stats().factor_calls;
    let (x, _) = lu.solve_checked_into(&a, &rhs, Vec::new()).ok()?;
    // Only the equations moved. Check physical currents and voltages on
    // the original stamp before accepting, otherwise retry ordinary LU.
    if !c.dc_converged(t, &x, terms, &mut w, ResidualCheck::Strict) {
        return None;
    }
    w.dc_stats.iterations += 1;
    Some(x)
}

// Root the KVL forest at ground first, then at the first resistive diagonal
// in each remaining tree. Pair each branch with its child so structural LU
// starts with a complete diagonal even when the leaves are capacitive.
fn branch_rows(core: &Core, matrix: &Matrix) -> Option<Vec<usize>> {
    let ground = matrix.dim();
    // Link both incidences in one buffer to avoid an allocation per terminal.
    let mut head = vec![usize::MAX; ground + 1];
    let mut edges = Vec::with_capacity(2 * core.kvl.len());
    for law in &core.kvl {
        let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
        let (p, n) = (p.0.min(ground), n.0.min(ground));
        for (u, v) in [(p, n), (n, p)] {
            edges.push((v, law.row.0, head[u]));
            head[u] = edges.len() - 1;
        }
    }

    let mut rows = vec![usize::MAX; ground + 1];
    let mut stack = Vec::new();
    for root in std::iter::once(ground).chain(0..ground) {
        if rows[root] != usize::MAX
            || (root != ground && (core.current_rows[root] || matrix.get(root, root) == 0.))
        {
            continue;
        }
        rows[root] = root;
        stack.push(root);
        while let Some(node) = stack.pop() {
            let mut edge = head[node];
            while let Some(&(child, branch, next)) = edges.get(edge) {
                edge = next;
                if rows[node] == branch {
                    continue; // Incoming edge.
                }
                if rows[child] != usize::MAX || rows[branch] != usize::MAX {
                    return None; // A cycle would reuse a matched row.
                }
                rows[child] = branch;
                rows[branch] = child;
                stack.push(child);
            }
        }
    }
    rows.pop(); // Ground has no equation. Unvisited components have no root.
    (!rows.contains(&usize::MAX)).then_some(rows)
}

fn branch_factor(core: &Core, w: &Workspace) -> Option<(Matrix, Vec<f64>, Factorization)> {
    let _phase = crate::profiling::Stage::Factor.enter();
    let rows = branch_rows(core, &w.matrix)?;
    let mut a = Matrix::new(rows.len());
    let mut rhs = Vec::with_capacity(rows.len());
    for (i, &row) in rows.iter().enumerate() {
        if w.matrix.get(row, i) == 0. {
            return None;
        }
        // Capacitors are open. Omit their slots from the elimination graph.
        for &(j, g) in w.matrix.row(row) {
            a.add(i, j, g);
        }
        rhs.push(w.rhs[row]);
    }
    a.freeze();
    let mut lu = Factorization::symbolic_sparse(&a, w.workers, &Default::default()).ok()?;
    lu.sparse_numeric()?.factor(&a).ok()?;
    Some((a, rhs, lu))
}

fn grid_size(core: &Core) -> bool {
    let n = core.init.len();
    n >= AMG_MIN_ROWS && core.resistors.len() >= n + n / 4
}

// Check stamps only after the grid or PEX size and density gates.
// Both mesh solvers use full, unlimited stamps. A fingerprint declares
// a memoryless law (including native BSIM4 tiles). For OSDI require
// history-independent samples and, for state, replayable limiters.
fn eligible(search: &DcSearch<'_>, guess: &[f64]) -> bool {
    let c = search.circuit;
    let core = &c.core;
    let terms = search.terms;
    terms.clean()
        && terms.swept.is_none()
        && terms.swept2.is_none()
        && (terms.cold_init || guess == core.init)
        && core.nodeset.is_empty()
        && core.port_backend.is_none()
        && c.doctor.is_none()
        && !core.has_behavioral_sources
        && core.shorts.is_empty()
        && core.dc_chords.is_empty()
        && core.temperature_rows.is_empty()
        && core.norton_ports.is_empty()
        && core.tlines.is_empty()
        && core.delay_taps.is_empty()
        && c.channels.is_empty()
        && c.switches.is_empty()
        && c.drivers.is_empty()
        && !core.osdi05
        && (!core.traits.osdi || core.pure_osdi_transient)
        && (!core.stateful || core.replayable_limiters)
        && core
            .devices
            .iter()
            .all(|d| d.0.is_time_invariant() && d.0.checkpoint_fingerprint().is_some())
}

pub(super) fn eligible_amg(search: &DcSearch<'_>, guess: &[f64]) -> bool {
    auto_grid(search) && eligible(search, guess)
}

fn auto_grid(search: &DcSearch<'_>) -> bool {
    let core = &search.circuit.core;
    grid_size(core) && core.init.len() >= AMG_MIN_ROWS + 2 * core.kvl.len() && auto_mesh(search)
}

fn auto_mesh(search: &DcSearch<'_>) -> bool {
    let c = search.circuit;
    let core = &c.core;
    matches!(search.backend, Backend::Auto)
        && core.smooth.is_empty()
        && core.ports.is_empty()
        && c.transitions.is_empty()
}

pub(super) fn mark_pins(core: &Core, active: &mut [bool]) {
    for d in &core.diodes {
        for pin in [d.p, d.n] {
            if pin != GROUND {
                active[pin.0] = true;
            }
        }
    }
    for pin in core.devices.iter().flat_map(|d| d.0.nodes()) {
        if *pin != GROUND {
            active[pin.0] = true;
        }
    }
    for &i in core.layouts.iter().flat_map(|l| l.rows()) {
        active[i] = true;
    }
}

// In addition to dc_converged(Strict), honor a deck with an even
// smaller RELTOL. Source branch equations are measured in volts.
pub(super) fn mesh_residual(c: &Circuit, flow: &FlowScratch) -> bool {
    let [rel, abs, volt] = c.core.tolerances;
    flow.r
        .iter()
        .zip(&flow.scale)
        .enumerate()
        .all(|(i, (r, s))| {
            let floor = if c.source_branch(i) { volt } else { abs };
            r.abs() < AMG_TOL && r.abs() <= floor + rel * s
        })
}

// Check the expanded solution in the original coordinates, including
// private equations and supply currents. Check (J + shift I) dx = F
// directly. Subtracting shift * dx from F can cancel almost every digit
// on a row held by a 1 pS shunt.
pub(super) fn check_expansion(
    w: &mut Workspace,
    step: &[f64],
    shift: f64,
    shunts: impl Iterator<Item = usize> + Clone,
) -> bool {
    let saved = &mut w.newton_scratch.native_rows;
    saved.clear();
    if shift != 0. {
        // Both meshes filter the sorted Gmin rows. Reject repeats before
        // saving any diagonal, or a later restore could reinstate a shift.
        if !shunts.clone().is_sorted_by(|a, b| a < b) {
            return false;
        }
        let entries = w.matrix.entries_mut();
        for i in shunts.clone() {
            let diagonal = &mut entries[w.voltage_slots[i]].1;
            saved.push(*diagonal);
            *diagonal += shift;
        }
    }
    let (eta, relative) = w
        .matrix
        .ldl_residual(step, &w.newton_scratch.flow.r, w.workers);
    if shift != 0. {
        let entries = w.matrix.entries_mut();
        for (i, &original) in shunts.zip(saved.iter()) {
            entries[w.voltage_slots[i]].1 = original;
        }
        saved.clear();
    }
    eta <= crate::linear::BACKWARD_LIMIT && relative <= crate::linear::RELATIVE_LIMIT
}

// Removing ideal supplies separates the distributed R grid from local
// device nodes, including private D/S access resistances and inverter
// outputs. Capacitive coupling is open at DC. Keep original order within
// each part so that neither pivot order nor accumulation depends on lanes.
pub(super) fn grid_order(core: &Core, local: &mut [usize], rows: &mut [usize]) -> Option<usize> {
    let mut sets = circuit_components::Components::new(local.len());
    for &(p, n, _) in &core.resistors {
        if p != GROUND && n != GROUND && local[p.0] != usize::MAX && local[n.0] != usize::MAX {
            sets.join(p.0, n.0);
        }
    }
    let mut count = vec![0; local.len()];
    for &i in rows.iter() {
        count[sets.root(i)] += 1;
    }
    let root = (0..count.len()).max_by_key(|&i| count[i])?;
    let grid = count[root];
    // Limit per-iteration refactorization to a minority of the rows.
    if grid < AMG_MIN_ROWS || rows.len() - grid > grid / 4 {
        return None;
    }
    if grid != rows.len() {
        rows.sort_by_key(|&i| sets.root(i) != root);
        for (k, &i) in rows.iter().enumerate() {
            local[i] = k;
        }
    }
    Some(grid)
}

// At one bias J = [G B; C D]. Factor the small independent D blocks
// with the existing nonsymmetric Schur machinery. Rebuild them at every
// stamp. A one-tap load updates only a diagonal of G, irrespective of
// its internal transconductances. Multi-tap updates must pass the same
// symmetry and grounding proof as any other PCG operator.
pub(super) enum GridTangent {
    Grid(Matrix),
    Loaded(Box<PassiveSchur>),
}

impl GridTangent {
    pub(super) fn new(mut a: Matrix, grid: usize) -> Option<Self> {
        let n = a.dim();
        if n == grid {
            a.freeze();
            Some(Self::Grid(a))
        } else {
            let blocks = PassiveSchur::new(a, Matrix::new(n), grid, 1).ok()?;
            Some(Self::Loaded(Box::new(blocks)))
        }
    }

    fn matrix(&mut self) -> Option<&Matrix> {
        match self {
            Self::Grid(a) => Some(a),
            Self::Loaded(blocks) => blocks.prepare_for_k(0.).ok(),
        }
    }

    pub(super) fn certified(mut self) -> bool {
        self.matrix().is_some_and(|m| amg_pcg::validate(m).is_ok())
    }

    pub(super) fn solve(mut self, grid: &[f64], loads: &[f64], workers: usize) -> Option<Vec<f64>> {
        let factor = crate::profiling::Stage::Factor.enter();
        let reduced;
        let rhs = if let Self::Loaded(blocks) = &mut self {
            reduced = blocks.reduce_passive_rhs(0., grid, loads).ok()?;
            &reduced[..]
        } else {
            grid
        };
        let mut pcg =
            AmgPcg::build(self.matrix()?, 0.25, workers.min(amg_pcg::MAX_WORKERS)).ok()?;
        drop(factor);
        let _solve = crate::profiling::Stage::Solve.enter();
        let mut step = vec![0.; grid.len() + loads.len()];
        let (delta, extra) = step.split_at_mut(grid.len());
        let peak = rhs.iter().fold(1_f64, |s, v| s.max(v.abs()));
        let report = pcg
            .solve_into(rhs, delta, AMG_TOL / peak, AMG_ITERATIONS)
            .ok()?;
        if report.kcl_inf > AMG_TOL {
            return None;
        }
        if let Self::Loaded(blocks) = &mut self {
            blocks
                .expand_passive_internal_into(0., delta, loads, extra)
                .ok()?;
        }
        Some(step)
    }
}

// PassiveSchur already factors each connected interior separately. Bound
// its fill by the number of distinct pins on each net, not the total pin
// count. On a wide net retain the junctions so each remaining run has at
// most two endpoints. Diagonal shunts do not change connectivity or degree.
fn split_wide_nets(g: &Matrix, keep: &mut [bool]) {
    let mut seen = vec![usize::MAX; keep.len()];
    let mut net = Vec::new();
    for seed in 0..keep.len() {
        if keep[seed] || seen[seed] != usize::MAX {
            continue;
        }
        net.clear();
        net.push(seed);
        seen[seed] = seed;
        let mut pins = 0;
        let mut next = 0;
        while let Some(&i) = net.get(next) {
            next += 1;
            for &(j, v) in g.row(i) {
                if v == 0. || seen[j] == seed {
                    continue;
                }
                seen[j] = seed;
                if keep[j] {
                    pins += 1;
                } else {
                    net.push(j);
                }
            }
        }
        if pins > 64 || !condense::reduced::border_fits(net.len(), pins, pins) {
            for &i in &net {
                keep[i] = g.row(i).iter().filter(|&&(j, v)| i != j && v != 0.).count() > 2;
            }
        }
    }
}

// Keep every device pin (including native private nodes) and every
// non-resistive linear stamp on the boundary. Only A_bb can change in
// J = [A_bb G_bi; G_ib G_ii]. The factor belongs to this DC attempt alone.
pub(super) struct Mesh {
    passive: PassiveSchur,
    // Boundary first, then interior, in original row order within each.
    order: Vec<usize>,
    reduced: Matrix,
    // Full CSR slot, reduced CSR slot and fixed -G_bi G_ii^-1 G_ib entry.
    scatter: Vec<(usize, usize, f64)>,
    shunts: Vec<(usize, usize)>,
    lu: Factorization,
    scale: Vec<f64>,
    interior_rhs: Vec<f64>,
    interior_step: Vec<f64>,
    boundary_rhs: Vec<f64>,
    boundary_step: Vec<f64>,
}

impl Mesh {
    pub(super) fn new(search: &DcSearch<'_>, guess: &[f64]) -> Option<Self> {
        let c = search.circuit;
        let core = &c.core;
        let n = core.init.len();
        // Retain explicit Sparse for the original MOS1/diode Schur path.
        // For compact models it remains a full-system LU reference.
        let legacy = matches!(search.backend, Backend::Auto | Backend::Sparse)
            && !core.traits.osdi
            && core.devices.len() == core.mos1_group.len() + core.diode_charge_count;
        let grid = (legacy && grid_size(core)) || auto_grid(search);
        let pex = n > SMALL_BOUNDARY + MIN_PEX_INTERIOR
            && core.resistors.len() >= n / 2
            && auto_mesh(search);
        if !core.traits.nl_static || !(grid || pex) || !eligible(search, guess) {
            return None;
        }

        let _phase = crate::profiling::Stage::Factor.enter();
        let mut keep = core.current_rows.clone();
        let mut protect = |pin: Node| {
            if pin != GROUND {
                keep[pin.0] = true;
            }
        };
        for &(p, q, a, b, g) in &core.linear_branches {
            if p != a || q != b || g <= 0. {
                [p, q, a, b].into_iter().for_each(&mut protect);
            }
        }
        mark_pins(core, &mut keep);
        let pins = keep.iter().filter(|&&k| k).count();
        if pins > SMALL_BOUNDARY {
            // Explicit Sparse remains a full-system reference for PEX.
            if !pex || pins > n / 2 {
                return None;
            }
            // At transient startup, full Newton can retain the partition
            // for the first step. The reduced factor belongs to DC alone.
            if c.run_inputs.is_some()
                && search.terms.cold_init
                && crate::linear::partition_candidate(search.backend, &core.g)
                && !c.projects_floating_kcl()
            {
                return None;
            }
            split_wide_nets(&core.g, &mut keep);
        } else if !grid {
            return None;
        }
        let mut order = Vec::with_capacity(n);
        order.extend((0..n).filter(|&i| keep[i]));
        let m = order.len();
        if m == 0 || m > n / 2 || n - m < MIN_PEX_INTERIOR {
            return None;
        }

        order.extend((0..n).filter(|&i| !keep[i]));
        let (boundary, interior) = order.split_at(m);
        // Capacitors are open. Exclude even their structural zeros from
        // the elimination graph, and leave the entire live A_bb to Newton.
        let mut index = vec![0; n];
        for (k, &i) in order.iter().enumerate() {
            index[i] = k;
        }
        let mut g = Matrix::new(n);
        for (k, &i) in boundary.iter().enumerate() {
            for &(j, a) in core.g.row(i) {
                if index[j] >= m {
                    g.add(k, index[j], a);
                }
            }
        }
        for (k, &i) in interior.iter().enumerate() {
            g.gather_block_row(m + k, core.g.row(i), &index);
        }
        let mut passive = PassiveSchur::new(g, Matrix::new(n), m, search.workers).ok()?;
        let h = passive.prepare_for_k(0.).ok()?;
        let mut reduced = h.clone();
        let w = c.workspace.lock().unwrap();
        let mut scatter = Vec::new();
        for (k, &i) in boundary.iter().enumerate() {
            for slot in w.matrix.row_slots(i) {
                let col = index[w.matrix.column_at(slot)];
                if col < m {
                    // Reserve even a currently zero derivative.
                    reduced.add(k, col, 1.);
                    scatter.push((slot, (k, col), h.get(k, col)));
                }
            }
        }
        reduced.freeze();
        let scatter = scatter
            .into_iter()
            .map(|(slot, (i, j), base)| (slot, reduced.slot(i, j), base))
            .collect();
        let shunts = core
            .gmin_nodes
            .iter()
            .filter_map(|&Node(i)| {
                let k = index[i];
                (k < m).then(|| (i, reduced.slot(k, k)))
            })
            .collect();
        let lu =
            Factorization::symbolic_sparse(&reduced, search.workers, &Default::default()).ok()?;
        Some(Self {
            passive,
            order,
            reduced,
            scatter,
            shunts,
            lu,
            scale: vec![0.; m],
            interior_rhs: vec![0.; n - m],
            interior_step: vec![0.; n - m],
            boundary_rhs: vec![0.; m],
            boundary_step: Vec::new(),
        })
    }

    fn factor(&mut self, w: &mut Workspace, iter: usize) -> Result<()> {
        let _phase = crate::profiling::Stage::Refactor.enter();
        // Include the uncondensed row norm so cancellation in the
        // Schur update cannot manufacture a reference.
        for (k, (scale, &i)) in self.scale.iter_mut().zip(&self.order).enumerate() {
            *scale = w
                .matrix
                .row(i)
                .iter()
                .chain(self.reduced.row(k))
                .map(|&(_, v)| v.abs())
                .sum();
        }
        let factor = self.lu.sparse_numeric().unwrap();
        let before = factor.stats();
        CachedNewtonLu::enter_dc_stage(factor, &self.reduced, iter)?;
        let after = factor.stats();
        w.lu_calls.0 += after.factor_calls - before.factor_calls;
        w.lu_calls.1 += after.refactor_calls - before.refactor_calls;
        if !self.scale.iter().all(|s| s.is_finite())
            || factor.schur_rank_warning(&self.scale, self.order.len())
        {
            return Err(error("unresolved DC mesh rank"));
        }
        Ok(())
    }

    fn correction(&mut self, w: &mut Workspace, step: &mut [f64], shift: f64) -> Result<()> {
        let _phase = crate::profiling::Stage::Solve.enter();
        let r = &mut w.newton_scratch.flow.r;
        let (boundary, interior) = self.order.split_at(self.reduced.dim());
        for (dst, &i) in self.interior_rhs.iter_mut().zip(interior) {
            *dst = r[i];
        }
        self.passive
            .reduce_passive_rhs_into(0., &self.interior_rhs, &mut self.boundary_rhs)?;
        for (dst, &i) in self.boundary_rhs.iter_mut().zip(boundary) {
            *dst += r[i];
        }
        self.boundary_step = self
            .lu
            .solve_checked_into(
                &self.reduced,
                &self.boundary_rhs,
                std::mem::take(&mut self.boundary_step),
            )?
            .0;
        self.passive.expand_passive_internal_into(
            0.,
            &self.boundary_step,
            &self.interior_rhs,
            &mut self.interior_step,
        )?;
        for (&i, &v) in self
            .order
            .iter()
            .zip(self.boundary_step.iter().chain(&self.interior_step))
        {
            step[i] = v;
        }
        if !check_expansion(w, step, shift, self.shunts.iter().map(|&(i, _)| i)) {
            return Err(error("DC mesh correction failed backward error"));
        }
        Ok(())
    }

    pub(super) fn solve(mut self, search: &DcSearch<'_>, guess: &[f64]) -> Result<Vec<f64>> {
        let c = search.circuit;
        let mut x = guess.to_vec();
        let mut trial = vec![0.; x.len()];
        let mut small = false;
        let mut damping = 1e-3;
        // Halving the shift from 1e-3 to 1e-8 can take 17 corrections.
        // Eight-stage paths can need 48 steps plus the final rank check.
        let (release, limit) = if self.reduced.dim() > SMALL_BOUNDARY {
            (0.5, 64)
        } else {
            (0.1, 24)
        };
        for iter in 0..c.core.itl1.min(limit) {
            search.resume()?;
            let mut w = c.workspace.lock().unwrap();
            w.mode = DC_MODE;
            w.stamp(c, search.t, &x, Equation::Dc(search.terms));
            if let Some(e) = w.native_error.take() {
                return Err(e);
            }
            if w.limited || w.jacobian_corrected || w.native.as_ref().is_some_and(|n| n.limited) {
                return Err(error("limited DC mesh stamp"));
            }
            // Use physical branch currents for both Newton and certification.
            let balanced =
                c.dc_converged(search.t, &x, search.terms, &mut w, ResidualCheck::Strict);
            let entries = self.reduced.entries_mut();
            let full = w.matrix.entries_mut();
            for &(src, dst, base) in &self.scatter {
                entries[dst].1 = full[src].1 + base;
            }
            let factor = self.factor(&mut w, iter);
            if small && balanced && mesh_residual(c, &w.newton_scratch.flow) {
                factor?;
                return Ok(x);
            }
            // A current-fed mesh can have only cutoff devices at zero bias.
            // Dampen the boundary correction there, leaving F and the entire
            // passive factor unchanged. Always retry the clean tangent first.
            let mut shift = 0.;
            if factor.is_err() {
                if balanced || damping < 1e-8 || self.shunts.is_empty() {
                    return Err(error("singular DC mesh tangent"));
                }
                shift = damping;
                // In cascaded gates the next stage may still be at cutoff
                // when the first one turns on. Release the shift gradually
                // so their combined gain does not swamp the next pivot.
                damping *= release;
                let entries = self.reduced.entries_mut();
                for &(_, slot) in &self.shunts {
                    entries[slot].1 += shift;
                }
                self.factor(&mut w, 0)?;
            }
            w.dc_stats.iterations += 1;
            self.correction(&mut w, &mut trial, shift)?;
            for (v, &old) in trial.iter_mut().zip(&x) {
                *v = corrected(old, *v);
            }
            c.validate_dc_guess(&trial, "mesh")?;
            let alpha = c
                .newton_damping(&x, &trial, &mut w, true)
                .min(1. / c.excursion_by(|i| trial[i] - x[i]).max(1.));
            if w.limited || (!balanced && x == trial) {
                return Err(error("stalled DC mesh step"));
            }
            // Match the direct DC update tolerances, including tight
            // ABSTOL on ideal source currents. A shifted or damped step
            // can only supply the next iterate.
            small = shift == 0.
                && alpha == 1.
                && x.iter().zip(&trial).enumerate().all(|(i, (a, b))| {
                    let atol = if c.source_branch(i) {
                        c.core.tolerances[1].min(1e-12)
                    } else {
                        c.state_atol(i, 1e-12)
                    };
                    (a - b).abs() <= atol + 1e-10 * b.abs()
                });
            if alpha != 1. {
                for (v, &old) in trial.iter_mut().zip(&x) {
                    *v = old + alpha * (*v - old);
                }
            }
            std::mem::swap(&mut x, &mut trial);
        }
        Err(error("DC mesh iteration limit"))
    }
}

#[derive(Default)]
struct Incidence {
    full: bool,
    branches: Vec<usize>,
    sources: Vec<usize>,
    diodes: Vec<usize>,
    devices: Vec<usize>,
    damping: Vec<usize>,
    voltage_steps: Vec<usize>,
}

pub(super) struct Plan {
    incidence: Vec<Incidence>,
    row_owner: Vec<usize>,
    // Same CSR slots as Workspace. Only the current block's rows are live.
    // Keep partial stamps out of the full solver's cached matrix.
    pub(super) jacobian: Matrix,
}

impl Plan {
    pub(super) fn new(c: &Circuit, terms: DcTerms, blocks: &Blocks) -> Option<Self> {
        let core = &c.core;
        // Native arena history and continuation terms require a global stamp.
        // Small nested sweeps reuse BlockScratch across biases. Keep their
        // allocation-free block solves instead of building a plan per point.
        if !c.dc_block_local
            || (terms.swept2.is_some() && core.init.len() <= DENSE_MAX)
            || !terms.clean()
            || core.traits.osdi
            || core.stateful
            || !core.layouts.is_empty()
        {
            return None;
        }

        // Matching need not pair row i with column i. Include writers by
        // equation and readers (including control currents) by unknown.
        let mut row_owner = vec![0; core.init.len()];
        let mut col_owner = vec![0; core.init.len()];
        let mut incidence: Vec<_> = blocks.iter().map(|_| Incidence::default()).collect();
        for (id, block) in blocks.iter().enumerate() {
            for &(row, col) in block {
                row_owner[row] = id;
                col_owner[col] = id;
            }
        }
        // A fingerprint declares a memoryless terminal law. Other callbacks
        // and stamps outside rc.base need full assembly at their pins only.
        let mut full = |pin: Node| {
            if pin != GROUND {
                incidence[row_owner[pin.0]].full = true;
                incidence[col_owner[pin.0]].full = true;
            }
        };
        for Device(d) in &core.devices {
            if d.checkpoint_fingerprint().is_none() {
                // Without a declared stencil an opaque callback can reach any row.
                if d.nodes().is_empty() {
                    return None;
                }
                d.nodes().iter().copied().for_each(&mut full);
            }
        }
        // Include private JFET series terminals and the ports of line
        // chords even when a redundant DC voltage equation was dropped.
        for jf in &core.jfets {
            jf.nodes().iter().copied().for_each(&mut full);
        }
        for &(p, n) in &core.shorts {
            full(p);
            full(n);
        }
        for &i in &core.temperature_rows {
            full(Node(i));
        }
        for SmoothCurrent(p, n, _) in &core.smooth {
            full(*p);
            full(*n);
        }
        for tr in c.transitions.iter() {
            full(tr.branch);
        }
        for port in &core.ports {
            full(port.dd);
            full(port.ss);
            port.currents.into_iter().for_each(&mut full);
        }
        for port in &core.norton_ports {
            full(port.node);
            full(port.return_node);
        }
        for tap in &core.delay_taps {
            full(tap.a);
            full(tap.y);
        }
        for line in &core.tlines {
            let [a, b] = line.currents;
            let s = line.spec;
            [s.p1, s.n1, s.p2, s.n2, a, b]
                .into_iter()
                .for_each(&mut full);
        }
        for channel in c.channels.iter() {
            channel.waves.iter().copied().for_each(&mut full);
        }
        for sw in c.switches.iter() {
            full(sw.p);
            full(sw.n);
        }
        core.switch_branches.values().copied().for_each(&mut full);
        for d in c.drivers.iter() {
            full(d.pad);
            full(d.vdd);
            full(d.vss);
        }
        // Control voltages are read but never written by the switch.
        for sw in c.switches.iter() {
            if let Some((p, n)) = sw.control {
                for pin in [p, n] {
                    if pin != GROUND {
                        incidence[col_owner[pin.0]].full = true;
                    }
                }
            }
        }
        if incidence.iter().all(|block| block.full) {
            return None;
        }
        // Static K contributes only to Q. Any parallel winding constraint
        // is already represented by ordinary linear branches at DC.
        let mut bind =
            |index, rows: &[Node], cols: &[Node], list: fn(&mut Incidence) -> &mut Vec<usize>| {
                let writers = rows.iter().filter_map(|n| row_owner.get(n.0));
                let readers = cols.iter().filter_map(|n| col_owner.get(n.0));
                for &id in writers.chain(readers) {
                    if incidence[id].full {
                        continue;
                    }
                    let indices = list(&mut incidence[id]);
                    // A device can have repeated pins and multiple roles in a
                    // block. Appending once in card order also preserves ties.
                    if indices.last() != Some(&index) {
                        indices.push(index);
                    }
                }
            };
        for (i, &(p, n, a, b, _)) in core.linear_branches.iter().enumerate() {
            bind(i, &[p, n], &[a, b], |l| &mut l.branches);
        }
        for (i, &(p, n, _)) in core.sources.iter().enumerate() {
            bind(i, &[p, n], &[], |l| &mut l.sources);
        }
        for (i, d) in core.diodes.iter().enumerate() {
            let nodes = [d.p, d.n];
            bind(i, &nodes, &nodes, |l| &mut l.diodes);
        }
        for (i, d) in core.devices.iter().enumerate() {
            bind(i, d.0.nodes(), d.0.nodes(), |l| &mut l.devices);
        }
        for &i in &core.damping_devices {
            // External limiters run once per trial, even for an unchanged pin.
            if core.external_devices.binary_search(&i).is_err() {
                bind(i, &[], core.devices[i].0.nodes(), |l| &mut l.damping);
            }
        }
        for &col in &core.nonlinear_voltage_rows {
            let id = col_owner[col];
            incidence[id].voltage_steps.push(col);
        }
        Some(Self {
            incidence,
            row_owner,
            jacobian: c.workspace.lock().unwrap().matrix.clone(),
        })
    }

    pub(super) fn local(&self, id: usize) -> bool {
        !self.incidence[id].full
    }

    pub(super) fn excursion(&self, id: usize, local: &[usize], correction: &[f64]) -> f64 {
        self.incidence[id]
            .voltage_steps
            .iter()
            .map(|&i| correction[local[i]].abs())
            .fold(0., f64::max)
    }

    pub(super) fn damping(
        &self,
        id: usize,
        c: &Circuit,
        x: &[f64],
        y: &[f64],
        w: &mut Workspace,
    ) -> f64 {
        let list = &self.incidence[id];
        let diodes = list.diodes.iter().map(|&i| &c.core.diodes[i]);
        let alpha = Circuit::diode_damping_for(x, y, diodes);
        let alpha = c.device_damping(x, y, w, alpha, &list.damping);
        // An external limiter may shorten even a zero terminal update.
        // These devices were excluded from the local damping lists.
        c.device_damping(x, y, w, alpha, &c.core.external_devices)
    }

    // Raw SCC tangents and physical flow both use DC_MODE, with no limiting
    // or history. Keep the trial tangent for the next iteration on acceptance.
    pub(super) fn sample(
        &mut self,
        search: &DcSearch<'_>,
        id: usize,
        block: &[(usize, usize)],
        x: &[f64],
        flow: &mut FlowScratch,
    ) -> Result<()> {
        check_stop(search.stop)?;
        let c = search.circuit;
        let core = &c.core;
        let list = &self.incidence[id];
        let mut w = c.workspace.lock().unwrap();
        let FlowScratch {
            r,
            scale,
            tails,
            local,
            out,
            ..
        } = flow;
        for &(i, j) in block {
            if !x[j].is_finite() {
                return Err(error("non-finite DC block trial"));
            }
            r[i] = 0.;
            scale[i] = 0.;
            if !tails.0.is_empty() {
                tails.0[i] = 0.;
            }
            let slots = self.jacobian.row_slots(i);
            for (entry, &g) in self.jacobian.entries_mut()[slots.clone()]
                .iter_mut()
                .zip(&w.rc.base[slots])
            {
                entry.1 = g;
            }
        }
        // Only this block's residuals are live. Reuse the other scale
        // slots for absolute current sums, clearing just the touched pins.
        // Individually finite contributions can overflow a shared row.
        let mut clear = |pin: Node| {
            if pin != GROUND {
                scale[pin.0] = 0.;
            }
        };
        for &i in &list.branches {
            let (p, n, ..) = core.linear_branches[i];
            clear(p);
            clear(n);
        }
        for &i in &list.sources {
            let (p, n, _) = core.sources[i];
            clear(p);
            clear(n);
        }
        for &i in &list.diodes {
            clear(core.diodes[i].p);
            clear(core.diodes[i].n);
        }
        for &i in &list.devices {
            for &pin in core.devices[i].0.nodes() {
                clear(pin);
            }
        }
        let mut finite = true;
        let mut add = |row: Node, v: f64| {
            if row == GROUND {
                return;
            }
            if self.row_owner[row.0] == id {
                tails.add(r, row, v);
            }
            scale[row.0] += v.abs();
            finite &= scale[row.0].is_finite();
        };
        // Same order as physical_flow_into. Always read the current global
        // state, including upstream terminals frozen during this solve.
        for &i in &list.branches {
            let (p, n, a, b, g) = core.linear_branches[i];
            let current = g * (voltage(x, a) - voltage(x, b));
            add(p, current);
            add(n, -current);
        }
        for &i in &list.sources {
            let (p, n, _) = core.sources[i];
            let v = c.source_value(search.terms, i, search.t, false);
            add(p, -v);
            add(n, v);
        }
        let entries = self.jacobian.entries_mut();
        for &i in &list.diodes {
            let d = &core.diodes[i];
            let (_, current, g) = d.tangent(voltage(x, d.p) - voltage(x, d.n));
            add(d.p, current);
            add(d.n, -current);
            if !g.is_finite() {
                return Err(error("non-finite DC block conductance"));
            }
            w.diodes[i].add(entries, g);
        }
        for &i in &list.devices {
            let dev = &*core.devices[i].0;
            evaluate(dev, search.t, x, DC_MODE, local, out);
            check_storage(dev, local, out)?;
            for (&pin, &v) in dev.nodes().iter().zip(&out.f) {
                add(pin, v);
            }
            // PreparedDevice::scatter uses terminal-major order, even when
            // several pins alias the very same matrix slot.
            for (&slot, &g) in w.prepared[i].jf.iter().zip(&out.jf) {
                if let Some(slot) = slot {
                    if !g.is_finite() {
                        return Err(error("non-finite DC block conductance"));
                    }
                    entries[slot].1 += g;
                }
            }
        }
        w.dc_stats.scc_device_evals += list.diodes.len() + list.devices.len();
        if !finite {
            return Err(error("non-finite DC block coupling"));
        }
        for &(i, _) in block {
            if !tails.0.is_empty() {
                r[i] += tails.0[i];
            }
            if !r[i].is_finite() || !scale[i].is_finite() {
                return Err(error("non-finite DC block residual"));
            }
        }
        Ok(())
    }
}

#[test]
fn wide_dc_mesh_yields_to_the_transient_partition() -> Result<()> {
    use crate::{Config, Method, Simulator};

    // Align the strips with partition blocks so only the rail is shared.
    // Load one more pin than the small mesh allows.
    let n = crate::policy::PARTITION_MIN_N;
    let mut b = CircuitBuilder::new();
    let rail = b.private_node();
    b.current(GROUND, rail, Source::Pwl(vec![(0., 0.5), (1e-9, 1.)]));
    b.resistor(rail, GROUND, 1.);
    for (strip, start) in (1..n).step_by(128).enumerate() {
        let mut end = rail;
        for _ in 0..128.min(n - start) {
            let next = b.private_node();
            b.resistor(end, next, 10.);
            b.capacitor(next, GROUND, 1e-14);
            end = next;
        }
        b.resistor(end, GROUND, 1e4);
        if strip <= SMALL_BOUNDARY {
            b.diode(end, GROUND, 1e-14, 0.026);
        }
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let terms = DcTerms {
        cold_init: true,
        ..DcTerms::CLEAN
    };
    let path = DcSearch::new(&c, 0., &Backend::Auto, terms, &stop);
    assert!(Mesh::new(&path, &c.initial()).is_some());

    let run = |workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            osdi_workers: workers,
            ..Config::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        let mut bits = sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        let updates = {
            let w = sim.circuit.workspace.lock().unwrap();
            assert!(w.sparse.partition_lu.is_some());
            assert_eq!(w.lu_calls.0, 1);
            w.lu_calls.1
        };
        sim.step(1e-9)?;
        assert_eq!(sim.stats.last_linear.gamma_dim, 1);
        assert!(!sim.stats.last_linear.sparse_fallback);
        let (after, refactors) = sim.circuit.sparse_calls();
        assert_eq!(after, 1);
        assert!(refactors > updates);
        bits.extend(sim.x.iter().map(|v| v.to_bits()));
        Ok(bits)
    };
    let expected = run(1)?;
    assert_eq!(run(4)?, expected);
    assert_eq!(run(8)?, expected);
    Ok(())
}

#[test]
fn sparse_dc_mesh_rechecks_rank_even_with_zero_residual() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let pins: Vec<_> = (0..2048).map(|_| b.private_node()).collect();
    for (i, &pin) in pins.iter().enumerate() {
        let next = pins[(i + 1) % pins.len()];
        let mid = b.private_node();
        b.resistor(pin, mid, 3.);
        b.resistor(mid, next, 7.);
        b.diode(pin, next, 1e-14, 0.026);
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let path = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
    let x = c.initial();
    let mesh = Mesh::new(&path, &x).unwrap();
    assert_eq!(mesh.reduced.dim(), pins.len());
    assert_eq!(mesh.reduced.nnz(), 3 * pins.len());
    assert!(mesh.solve(&path, &x).is_err());
    let err = c.dc(0., &Backend::Auto).unwrap_err();
    assert!(err.to_string().contains("no DC path to ground"), "{err}");
    Ok(())
}

#[cfg(test)]
fn assert_linear_branch_fill(c: &Circuit) {
    let (a, _, mut lu) = branch_factor(&c.core, &c.workspace.lock().unwrap()).unwrap();
    assert!((0..a.dim()).all(|i| a.get(i, i) != 0.));
    let work = lu.sparse_numeric().unwrap().stats();
    assert!(work.nnz_l + work.nnz_u + work.nnz_off_block <= 6 * a.dim());
}

#[test]
fn series_inductors_and_ammeters_have_a_complete_match_and_linear_fill() -> Result<()> {
    for inductor in [true, false] {
        for sections in [256, 8000] {
            let mut b = CircuitBuilder::new();
            let mut end = b.private_node();
            let drive = b.named_voltage("v1", end, GROUND, Source::Dc(1.), Default::default())?;
            let mut currents = Vec::new();
            for _ in 0..sections {
                let mid = b.private_node();
                b.resistor(end, mid, 1.);
                end = b.private_node();
                currents.push(if inductor {
                    b.inductor(mid, end, 1e-9)
                } else {
                    b.voltage(mid, end, Source::Dc(0.))
                });
                b.capacitor(end, GROUND, 1e-15);
            }
            b.resistor(end, GROUND, 50.);
            let c = b.build()?;
            let run = |workers| -> Result<_> {
                let c = c.worker_clone()?;
                c.set_osdi_workers(workers);
                let x = c.dc(0., &Backend::Auto)?;
                let current = 1. / (50. + sections as f64);
                assert!((x[end.0] - 50. * current).abs() < 1e-11);
                assert!((x[drive.0] + current).abs() < 1e-12);
                assert!(currents.iter().all(|i| (x[i.0] - current).abs() < 1e-12));
                assert_eq!(c.sparse_calls(), (1, 0));
                assert_linear_branch_fill(&c);
                let mut bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
                for p in c.dc_sweep_values("v1", &[1., -0.5], &Backend::Auto)? {
                    assert!((p.x[end.0] - 50. * current * p.value).abs() < 1e-11);
                    bits.extend(p.x.into_iter().map(f64::to_bits));
                }
                assert_eq!(c.sparse_calls(), (3, 0));
                Ok(bits)
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }
    Ok(())
}

#[test]
fn open_rlc_ladders_match_in_either_card_and_pin_order() -> Result<()> {
    // A single decap, an open ladder and a long KVL tree with one resistive root.
    for (sections, windings) in [(1, 1), (1024, 1), (1, 256)] {
        for reverse_cards in [false, true] {
            for reverse_pins in [false, true] {
                let mut b = CircuitBuilder::new();
                let mut end = b.private_node();
                let mut branches = vec![(end, GROUND)];
                for _ in 0..sections {
                    let mid = b.private_node();
                    b.resistor(end, mid, 1.);
                    end = mid;
                    for _ in 0..windings {
                        let next = b.private_node();
                        branches.push((end, next));
                        end = next;
                    }
                    b.capacitor(end, GROUND, 1e-15);
                }
                if reverse_cards {
                    branches.reverse();
                }
                for (p, n) in branches {
                    let (p, n) = if reverse_pins { (n, p) } else { (p, n) };
                    if let Some((_, sign)) = circuit_components::grounded_rail(p, n) {
                        b.voltage(p, n, Source::Dc(sign));
                    } else {
                        b.inductor(p, n, 1e-9);
                    }
                }
                let c = b.build()?;
                let run = |workers| -> Result<_> {
                    let c = c.worker_clone()?;
                    c.set_osdi_workers(workers);
                    let x = passive_branches(&c, 0., &c.initial(), &Backend::Auto, DcTerms::CLEAN)
                        .expect("open line must take the branch fast path");
                    assert_linear_branch_fill(&c);
                    for (i, &v) in x.iter().enumerate() {
                        let expected = if c.core.current_rows[i] { 0. } else { 1. };
                        assert!((v - expected).abs() < 1e-12, "row {i}: {v}");
                    }
                    Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
                };
                assert_eq!(run(1)?, run(4)?);
            }
        }
    }
    Ok(())
}

#[test]
fn floating_ammeter_and_inductor_rings_are_rejected_before_lu() -> Result<()> {
    for inductor in [false, true] {
        for shunted in [false, true] {
            let mut b = CircuitBuilder::new();
            let [a, m, z] = std::array::from_fn(|_| b.private_node());
            for (p, n) in [(a, m), (m, z), (z, a)] {
                if inductor {
                    b.inductor(p, n, 1e-9);
                } else {
                    b.voltage(p, n, Source::Dc(0.));
                }
            }
            // Even a resistor that pins the common voltage leaves the loop current free.
            if shunted {
                b.resistor(a, GROUND, 100.);
            }
            let c = b.build()?;
            assert!(branch_rows(&c.core, &c.core.g).is_none());
        }
    }
    Ok(())
}

#[test]
fn raw_rows_match_full_stamp_before_convergence() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let drain = b.node("d");
    let gate = b.node("gate");
    let rail = b.node("vdd");
    let load = b.node("load");
    let branch = b.voltage(rail, GROUND, Source::Dc(1.2));
    b.vcvs(gate, GROUND, rail, GROUND, 0.6);
    b.vccs(load, GROUND, branch, GROUND, -0.75);
    b.resistor(load, GROUND, 500.);
    b.diode(load, GROUND, 1e-14, 0.026);
    b.current(GROUND, load, Source::Dc(1e-6));
    b.capacitor(load, drain, 1e-12);
    for kind in [crate::MosType::Pmos, crate::MosType::Nmos] {
        let source = if kind == crate::MosType::Pmos {
            rail
        } else {
            GROUND
        };
        b.mos1(Mos1::new(kind, drain, gate, source, source));
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let search = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
    let blocks = c.dc_blocks()?;
    assert!(blocks.len() > 1);
    let mut plan = Plan::new(&c, search.terms, blocks).unwrap();
    let mut flow = FlowScratch::default();
    for bias in [0., 0.15, 0.59, 0.93] {
        let mut x = c.initial();
        x[gate.0] = 0.7;
        x[rail.0] = 1.2;
        x[branch.0] = -0.001;
        x[load.0] = bias;
        x[drain.0] = 1. - bias;
        let full = search.tangent(&x)?;
        search.sample_into(&x, &mut flow)?;
        let r = flow.r.clone();
        let scale = flow.scale.clone();
        for (id, block) in blocks.iter().enumerate() {
            plan.sample(&search, id, block, &x, &mut flow)?;
            for &(i, _) in block {
                assert_eq!(flow.r[i].to_bits(), r[i].to_bits());
                assert_eq!(flow.scale[i].to_bits(), scale[i].to_bits());
                let bits = |m: &Matrix| {
                    m.row(i)
                        .iter()
                        .map(|&(j, v)| (j, v.to_bits()))
                        .collect::<Vec<_>>()
                };
                assert_eq!(bits(&plan.jacobian), bits(&full), "row {i}, bias {bias}");
            }
        }
    }
    Ok(())
}

#[test]
fn rejects_overflow_on_another_blocks_row() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("input");
    let load = b.node("load");
    b.resistor(input, GROUND, 10.);
    b.diode(load, GROUND, 1e-14, 0.026);
    for _ in 0..2 {
        b.vccs(load, GROUND, input, GROUND, 1.);
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let search = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
    let blocks = c.dc_blocks()?;
    assert_eq!(blocks[0], [(input.0, input.0)]);
    let mut plan = Plan::new(&c, search.terms, blocks).unwrap();
    let mut flow = FlowScratch::default();
    let mut x = c.initial();
    x[input.0] = 6e307;
    search.sample_into(&x, &mut flow)?;
    plan.sample(&search, 0, &blocks[0], &x, &mut flow)?;
    x[input.0] = 1e308;
    assert!(plan.sample(&search, 0, &blocks[0], &x, &mut flow).is_err());
    assert!(search.sample_into(&x, &mut flow).is_err());
    Ok(())
}

#[test]
fn issue_1131_mixed_chain_matches_full_dc_at_linear_cost() -> Result<()> {
    struct Square([Node; 3], bool);
    impl DeviceEval for Square {
        fn behavioral_source(&self) -> Option<&str> {
            Some("Bz z 0 V=V(a)^2")
        }
        fn checkpoint_fingerprint(&self) -> Option<u64> {
            self.1.then_some(1)
        }
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn resist_entry(&self, row: usize, col: usize) -> bool {
            row < 2 && col == 2
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            s.f[0] = p.x[2] * p.x[2];
            s.f[1] = -s.f[0];
            s.jf[2] = 2. * p.x[2];
            s.jf[5] = -s.jf[2];
            Default::default()
        }
    }

    let models = crate::parse_spice_str("JFET\n.model nj njf(vto=-1 beta=1m rd=2 rs=1)", None)?;
    for extra in ["B", "opaque", "switch", "smooth", "T", "K", "JFET"] {
        let mut previous = 0;
        for (stages, coupled) in [(50, false), (100, false), (200, false), (50, true)] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("vdd");
            let input = b.node("a");
            b.voltage(rail, GROUND, Source::Dc(1.2));
            b.voltage(input, GROUND, Source::Dc(0.1));
            let mut gate = input;
            let mut tap = input;
            for k in 0..stages {
                let drain = b.private_node();
                b.mos1(Mos1::new(crate::MosType::Pmos, drain, gate, rail, rail));
                b.mos1(Mos1::new(crate::MosType::Nmos, drain, gate, GROUND, GROUND));
                gate = drain;
                if coupled && k == 20 {
                    tap = gate;
                }
            }
            let z = b.node("z");
            b.resistor(z, GROUND, 1e3);
            match extra {
                "B" | "opaque" => {
                    let branch = b.dependent_voltage("bz", z, GROUND)?;
                    b.device(Box::new(Square([GROUND, branch, tap], extra == "B")));
                }
                "switch" | "smooth" => {
                    b.branch_switch(Switch {
                        p: z,
                        n: rail,
                        control: Some((tap, GROUND)),
                        ron: 1e3,
                        roff: 1e8,
                        threshold: 0.6,
                        hysteresis: if extra == "smooth" { -0.1 } else { 0.1 },
                        on: false,
                    });
                }
                "T" => {
                    b.tline(Tline {
                        p1: tap,
                        n1: GROUND,
                        p2: z,
                        n2: GROUND,
                        z0: 50.,
                        td: 1e-9,
                    })?;
                }
                "K" => {
                    let p = b.private_node();
                    let q = b.private_node();
                    b.resistor(tap, p, 1e3);
                    b.resistor(q, GROUND, 1e3);
                    let a = b.inductor(p, GROUND, 1e-6);
                    let d = b.inductor(q, z, 2e-6);
                    b.mutual_inductance("k1", (a, d), (1e-6, 2e-6), 0.5);
                }
                _ => {
                    b.current(GROUND, z, Source::Dc(1e-5));
                    b.netlist_jfet([z, GROUND, tap], &models.models["nj"], &[], 1., (27., 27.))?;
                }
            }
            let c = b.build()?;
            let solve = |local, workers| -> Result<_> {
                let mut c = c.worker_clone()?;
                c.set_dc_block_local(local);
                c.set_osdi_workers(workers);
                let x = c.dc(0., &Backend::Auto)?;
                let stats = c.dc_stats();
                assert_eq!(stats.stage, 0);
                assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
                Ok((
                    x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                    stats.scc_local_blocks,
                    stats.scc_device_evals,
                ))
            };
            let full = solve(false, 1)?;
            let local = solve(true, 1)?;
            assert!(
                local.1 >= stages - 1 && local.2 < 100 * stages && local.2 < full.2,
                "{extra} with {stages} stages and coupled={coupled}: {} blocks, {} evaluations vs {}",
                local.1, local.2, full.2
            );
            if !coupled {
                if previous != 0 {
                    assert!(local.2 <= 2 * previous + 16, "{extra} with {stages} stages");
                }
                previous = local.2;
            }
            assert_eq!(local.0, full.0);
            assert_eq!(solve(true, 4)?, local);
        }
    }
    Ok(())
}
