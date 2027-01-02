//! Globalization of the static MNA solve. Continuation parameters and pseudo-time
//! affect the search only. Every exit goes through the original DC equations.
use super::*;
use crate::detmath;
#[path = "dc_local.rs"]
mod dc_local;
mod dc_ptc;
mod dc_root;
use crate::api::AmsError;
use crate::integrate::NativeImage;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::sync::atomic::Ordering;

pub(super) type Blocks = Vec<Vec<(usize, usize)>>;

// Match the lifetime of the DC statistics, including early returns on failure.
#[cfg(any(test, feature = "profiling-counters"))]
pub(super) struct DcProfile<'a>(&'a Circuit, crate::profiling::Counters);

#[cfg(any(test, feature = "profiling-counters"))]
impl Drop for DcProfile<'_> {
    fn drop(&mut self) {
        let counters = self.1.restore();
        if let Ok(mut w) = self.0.workspace.lock() {
            w.dc_stats.counters = counters;
        }
    }
}

#[cfg(any(test, feature = "profiling-counters"))]
impl Circuit {
    pub(super) fn profile_dc(&self) -> Option<DcProfile<'_>> {
        crate::profiling::Counters::take().map(|previous| DcProfile(self, previous))
    }
}

// Recheck the live topology and tangent at every bias.
#[derive(Debug)]
pub(super) struct DcScratch {
    components: circuit_components::Components,
    block: BlockScratch,
    audit: Option<SweepAudit>,
}

#[derive(Debug)]
struct SweepAudit {
    diagonal: Option<Box<dc_root::DiagonalSweep>>,
    ranks: dc_root::Budget,
}

impl DcScratch {
    pub(super) fn begin_sweep(&mut self, circuit: &Circuit) {
        self.audit = Some(SweepAudit {
            diagonal: dc_root::DiagonalSweep::new(circuit),
            ranks: dc_root::Budget::default(),
        });
    }

    pub(super) fn end_sweep(&mut self) {
        self.audit = None;
    }

    pub(super) fn new() -> Self {
        Self {
            components: circuit_components::Components::new(0),
            block: BlockScratch::new(),
            audit: None,
        }
    }
}

enum BlockPass<'a> {
    Seed(&'a [f64]),
    Verify,
    Polish,
}

#[derive(Debug)]
struct BlockScratch {
    dense: DenseScratch,
    x: Vec<f64>,
    trial: Vec<f64>,
    flow: FlowScratch,
    local: Vec<usize>,
    a: Matrix,
    rhs: Vec<f64>,
    correction: Vec<f64>,
}

impl BlockScratch {
    fn new() -> Self {
        Self {
            dense: DenseScratch::default(),
            x: Vec::new(),
            trial: Vec::new(),
            flow: FlowScratch::default(),
            local: Vec::new(),
            a: Matrix::new(0),
            rhs: Vec::new(),
            correction: Vec::new(),
        }
    }
}

// Sum a linear leaf's KCL into its neighbour before adding device
// tangents. This removes the series conductance from the neighbour's
// diagonal, so even a junction conductance below one ulp survives.
// The leaf equation itself still determines the actual voltage drop.
#[derive(Debug)]
pub(super) struct Leaf {
    row: usize,
    parent: usize,
    pub(super) diagonal: usize,
    coupling: usize,
    conductance: f64,
    reduced_diagonal: f64,
}

impl Leaf {
    pub(super) fn find(core: &Core, pattern: &Matrix) -> (Vec<Self>, Vec<Self>) {
        if !core.shorts.is_empty()
            || (!core.traits.osdi && core.devices.is_empty() && core.diodes.is_empty())
            || core.linear_branches.is_empty()
        {
            return Default::default();
        }
        // Capacitors are open at DC, regardless of the transient pattern.
        let mut device = vec![false; pattern.dim()];
        for node in core.devices.iter().flat_map(|d| d.0.nodes()) {
            if *node != GROUND {
                device[node.0] = true;
            }
        }
        let mut protected = device.clone();
        for node in core
            .diodes
            .iter()
            .flat_map(|d| [d.p, d.n])
            .chain(core.temperature_rows.iter().copied().map(Node))
            .chain(
                core.layouts
                    .iter()
                    .flat_map(|l| l.rows())
                    .copied()
                    .map(Node),
            )
            .chain(core.smooth.iter().flat_map(|s| [s.0, s.1]))
            .chain(core.kvl.iter().map(|k| k.row))
            .chain(core.ic_nodes.iter().copied())
            .chain(
                core.norton_ports
                    .iter()
                    .flat_map(|p| [p.node, p.return_node]),
            )
            .chain(core.tlines.iter().flat_map(|line| {
                let s = line.spec;
                [s.p1, s.n1, s.p2, s.n2, line.currents[0], line.currents[1]]
            }))
        {
            if node != GROUND {
                protected[node.0] = true;
            }
        }

        // Count physical branches before rounding. XOR lets us remove an
        // edge in constant time and gives its index when only one remains.
        let mut degree = vec![0usize; pattern.dim()];
        let mut edge_xor = vec![0usize; pattern.dim()];
        for (edge, &(p, n, c, d, g)) in core.linear_branches.iter().enumerate() {
            if p == c && n == d && p != GROUND && n != GROUND && p != n && g > 0. {
                for node in [p, n] {
                    degree[node.0] += 1;
                    edge_xor[node.0] ^= edge;
                }
            } else {
                for node in [p, n, c, d] {
                    if node != GROUND {
                        protected[node.0] = true;
                    }
                }
            }
        }
        let neighbour = |row: usize, edge: usize| {
            let (p, n, ..) = core.linear_branches[edge];
            if p.0 == row {
                n
            } else {
                p
            }
        };
        let bind = |row, parent: Node, edge: usize| Self {
            row,
            parent: parent.0,
            diagonal: pattern.slot(parent.0, parent.0),
            coupling: pattern.slot(parent.0, row),
            conductance: core.linear_branches[edge].4,
            reduced_diagonal: 0.,
        };
        let mut omit_at = vec![GROUND; core.linear_branches.len()];
        // Keep the original one-hop KCL sum for an injected current
        // reaching a device through a single resistor. The source fixes
        // a nonzero drop. Never peel it or decrement its neighbour's degree.
        let mut contacts = Vec::new();
        for node in core.sources.iter().flat_map(|&(p, n, _)| [p, n]) {
            if node == GROUND || protected[node.0] {
                continue;
            }
            let row = node.0;
            protected[row] = true;
            if degree[row] == 1 {
                let edge = edge_xor[row];
                let parent = neighbour(row, edge);
                if device[parent.0] {
                    contacts.push(bind(row, parent, edge));
                    omit_at[edge] = parent;
                }
            }
        }
        // Reuse the DC graph before peeling changes the degrees. Capacitive
        // taps are open, and source, control and device pins are protected.
        core.plans
            .series_gmin
            .get_or_init(|| series_shunts(core, &protected, &degree, &edge_xor));
        let mut ready: BinaryHeap<_> = (0..pattern.dim())
            .filter(|&i| !protected[i] && degree[i] == 1)
            .map(Reverse)
            .collect();
        let mut leaves = Vec::new();
        while let Some(Reverse(row)) = ready.pop() {
            // Both ends of the last edge of a floating tree can be queued.
            if degree[row] == 0 {
                continue;
            }
            let edge = edge_xor[row];
            let parent = neighbour(row, edge);
            omit_at[edge] = parent;
            degree[row] = 0;
            degree[parent.0] -= 1;
            edge_xor[parent.0] ^= edge;
            if degree[parent.0] == 1 && !protected[parent.0] {
                ready.push(Reverse(parent.0));
            }
            leaves.push(bind(row, parent, edge));
        }
        if !leaves.is_empty() || !contacts.is_empty() {
            // Reassemble in branch order to retain sub-ulp leakage. Drop
            // each peeled edge only at its parent: the child still needs
            // that conductance in its own voltage-drop equation.
            let mut diagonal = vec![0.; pattern.dim()];
            for (&(p, n, c, d, g), parent) in core.linear_branches.iter().zip(omit_at) {
                for (i, j, gain) in [(p, c, g), (p, d, -g), (n, c, -g), (n, d, g)] {
                    if i != GROUND && i == j && i != parent {
                        diagonal[i.0] += gain;
                    }
                }
            }
            for leaf in leaves.iter_mut().chain(&mut contacts) {
                leaf.reduced_diagonal = diagonal[leaf.parent];
            }
        }
        (leaves, contacts)
    }

    pub(super) fn reduce(&self, entries: &mut [(usize, f64)], rhs: &mut [f64]) {
        rhs[self.parent] += rhs[self.row];
        entries[self.diagonal].1 = self.reduced_diagonal;
        entries[self.coupling].1 = 0.;
    }

    fn unreduce(&self, entries: &mut [(usize, f64)]) {
        entries[self.diagonal].1 += self.conductance;
        entries[self.coupling].1 = -self.conductance;
    }
}

// Shunting every interior of a long series run turns it into an attenuator.
// For equal sections the decaying mode is exp(-k * acosh(1 + gR/2)).
// At 1 mS and 50 ohms it reaches subnormal voltages in ~3200 sections.
// A failed backward-error check then sends DC through the other portfolio
// lanes and their native-history replays. Regularize the endpoints instead
// on the first Gmin path. Keep all physical rows and the clean polish.
fn series_shunts(
    core: &Core,
    protected: &[bool],
    degree: &[usize],
    edge_xor: &[usize],
) -> Option<Arc<[Node]>> {
    // Leave short local access networks on the ordinary continuation path.
    const MIN_RUN: usize = 128;
    if core.gmin_nodes.len() < MIN_RUN {
        return None;
    }
    let interior = |i: usize| !protected[i] && degree[i] == 2;
    let mut omit = vec![false; degree.len()];
    let mut run = Vec::new();
    // Enter only from a boundary. Each edge is visited at most twice,
    // and isolated cycles retain their shunts. XOR selects the other edge.
    for (edge, &(p, n, ..)) in core.linear_branches.iter().enumerate() {
        if p == GROUND || n == GROUND || interior(p.0) == interior(n.0) {
            continue;
        }
        let mut node = if interior(p.0) { p } else { n };
        let mut incoming = edge;
        run.clear();
        while interior(node.0) && !omit[node.0] {
            run.push(node);
            incoming ^= edge_xor[node.0];
            let (a, b, ..) = core.linear_branches[incoming];
            node = if a == node { b } else { a };
        }
        if run.len() >= MIN_RUN {
            for i in &run {
                omit[i.0] = true;
            }
        }
    }
    omit.contains(&true).then(|| {
        core.gmin_nodes
            .iter()
            .copied()
            .filter(|i| !omit[i.0])
            .collect()
    })
}

// Stiff access resistances can dominate both the intrinsic and terminal
// diagonals. On a failed DC solve, replace one KCL per connected group
// by the sum of its KCLs. The access currents cancel before scaling, so
// the small signal that fixes the common voltage gets its own pivot.
// Keep the other equations to determine the individual voltage drops.
#[cold]
pub(super) fn retry_access_kcl(
    a: &Matrix,
    b: &[f64],
    core: &Core,
    backend: &Backend,
) -> Option<(Vec<f64>, Metrics)> {
    // Only sum electrical KCLs. A passive chain may extend a native
    // contact in either direction.
    let voltage = |i| core.is_dc_voltage_row(i);
    let pairs = core
        .layouts
        .iter()
        .flat_map(|layout| layout.entries())
        .filter_map(|(Node(i), Node(j), _)| (i != j && voltage(i) && voltage(j)).then_some((i, j)));
    let resistors = core
        .resistors
        .iter()
        .filter(|&&(p, n, _)| p != GROUND && n != GROUND && p != n && voltage(p.0) && voltage(n.0))
        .flat_map(|&(p, n, _)| [(p.0, n.0), (n.0, p.0)]);
    solve_access_kcl(a, b, pairs.chain(resistors), backend)
}

fn solve_access_kcl(
    a: &Matrix,
    b: &[f64],
    pairs: impl IntoIterator<Item = (usize, usize)>,
    backend: &Backend,
) -> Option<(Vec<f64>, Metrics)> {
    let (reduced, rhs) = access_kcl_rows(a, b, pairs)?;
    let (x, metrics) = dc_linear_solve(&reduced, &rhs, backend, dc_workers(a))?;
    (a.backward_error(&x, b) <= crate::linear::BACKWARD_LIMIT).then_some((x, metrics))
}

fn access_kcl_rows(
    a: &Matrix,
    b: &[f64],
    pairs: impl IntoIterator<Item = (usize, usize)>,
) -> Option<(Matrix, Vec<f64>)> {
    let mut sets = circuit_components::Components::new(a.dim());
    let mut joined = false;
    for (i, j) in pairs {
        // The reciprocal conductance accounts for at least half the
        // significant bits of one diagonal. The far end can be shared.
        let d = a.get(i, i);
        let threshold = detmath::sqrt(f64::EPSILON) * d;
        let ij = a.get(i, j);
        let ji = a.get(j, i);
        let dominant = (d + ij).abs() <= threshold && (d + ji).abs() <= threshold;
        // Inside a chain several reciprocal edges share the diagonal.
        // Check the net row conductance, including continuation shunts.
        let chain = || {
            let mut sum = 0.;
            let mut tail = 0.;
            for &(_, v) in a.row(i) {
                let (next, low) = crate::linear::two_sum(sum, v);
                sum = next;
                tail += low;
            }
            (sum + tail).abs() <= threshold
        };
        if d > 0. && (dominant || (ij < 0. && ji == ij && -ij >= 0.25 * d && chain())) {
            sets.join(j, i);
            joined = true;
        }
    }
    if !joined {
        return None;
    }

    // Accumulate the RHS as an additional column, with compensation
    // for terminals shared by more than two devices.
    let mut groups = BTreeMap::<usize, Vec<usize>>::new();
    let mut reduced = Matrix::new(a.dim());
    let mut rhs = b.to_vec();
    for i in 0..a.dim() {
        let root = sets.root(i);
        if root != i {
            groups.entry(root).or_default().push(i);
        }
        reduced.replace_row(i, a.row(i).to_vec());
    }
    for (root, members) in groups {
        let mut row = BTreeMap::<usize, (f64, f64)>::new();
        for i in std::iter::once(root).chain(members) {
            for &(j, v) in a.row(i).iter().chain(&[(a.dim(), b[i])]) {
                let (sum, tail) = row.entry(j).or_default();
                let (next, low) = crate::linear::two_sum(*sum, v);
                *sum = next;
                *tail += low;
            }
        }
        let (sum, tail) = row.remove(&a.dim())?;
        rhs[root] = sum + tail;
        reduced.replace_row(
            root,
            row.into_iter()
                .map(|(j, (hi, lo))| (j, hi + lo))
                .filter(|&(_, g)| g != 0.)
                .collect(),
        );
    }
    Some((reduced, rhs))
}

fn dc_linear_solve(
    a: &Matrix,
    rhs: &[f64],
    backend: &Backend,
    workers: usize,
) -> Option<(Vec<f64>, Metrics)> {
    if rhs.len() != a.dim() || !crate::linear::all_finite(rhs) {
        return None;
    }
    let mut factor = Factorization::with_workers(a, backend, workers).ok()?;
    #[cfg(test)]
    DC_SOLVE.with_borrow(|scope| {
        if let Some(probe) = scope.as_ref().and_then(|s| s.linear_probe.as_ref()) {
            probe.get_or_init(|| (workers, factor.metrics.factor_nnz));
        }
    });
    factor.solve(a, rhs).ok()
}

pub(super) const LANES: usize = 20;

// Temporary continuation shunts, independent of the deck's device GMIN.
const GMIN_RELEASE: f64 = 1e-12;
const GMIN_FLOOR: f64 = 1e-18;

impl DcPass {
    // The bounded-miss test checks this against the iteration count
    // of an exhausted Endpoint pass in Circuit::newton.
    const ENDPOINT_BUDGET: usize = 10;
}

// A single bad tangent is common at turn-on. Cut back only after several
// consecutive stamps without a meaningful reduction from the best residual.
// Use a fixed row order and no additional device evaluations.
#[derive(Default)]
pub(super) struct Progress {
    best: Option<f64>,
    stale: usize,
}

impl Progress {
    pub(super) fn stalled(&mut self, rhs: &[f64]) -> bool {
        let residual = rhs.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let Some(best) = self.best else {
            self.best = Some(residual);
            return false;
        };
        if residual < best * 0.999 || residual <= 1e-12 {
            self.best = Some(residual);
            self.stale = 0;
        } else {
            self.stale += 1;
        }
        self.stale >= 6 || (self.stale >= 3 && residual > 8. * best)
    }
}

// The shared Newton loop calls the access retry without a worker count.
// Match the workspace matrix so a nested device callback cannot inherit
// the outer solve's budget or Gmin trial. Never dereference the key.
struct DcSolve {
    matrix: *const Matrix,
    workers: usize,
    trial: Option<GminTrial>,
    #[cfg(test)]
    linear_probe: Option<Arc<std::sync::OnceLock<(usize, usize)>>>,
}

struct GminTrial {
    core: Arc<Core>,
    iter: usize,
    residual: f64,
    state_bound: f64,
}

thread_local! {
    static DC_SOLVE: std::cell::RefCell<Option<DcSolve>> = const { std::cell::RefCell::new(None) };
}

fn dc_workers(matrix: &Matrix) -> usize {
    DC_SOLVE.with_borrow(|slot| {
        slot.as_ref()
            .filter(|s| std::ptr::eq(s.matrix, matrix))
            .map_or(1, |s| s.workers)
    })
}

impl GminTrial {
    fn interior(&mut self, rhs: &[f64], delta: &[f64]) -> bool {
        // Nonlinear delta stamps already contain -F(x). max_abs propagates
        // both NaNs and infinities, including from triangular substitution.
        let residual = crate::sparse_lu::max_abs(0., rhs.iter().copied());
        if !residual.is_finite() || residual >= self.residual {
            return false;
        }
        let step = crate::sparse_lu::max_abs(0., delta.iter().copied());
        // Bound |x + delta| by accumulating full, undamped corrections.
        // Leave a factor of two for rounding in the update and small-step
        // test. A tiny correction can also trigger nonlinear refinement.
        self.state_bound += step;
        let atol = if self.core.temperature_rows.is_empty() {
            REFINEMENT_LIMIT
        } else {
            THERMAL_X_ATOL
        };
        if !self.state_bound.is_finite() || step <= 2. * (atol + 1e-10 * self.state_bound) {
            return false;
        }
        // From iteration 12 a built-in plateau can pass deck_update
        // with a larger correction. Require a voltage outside that screen.
        // Branch currents have a separate roundoff allowance.
        if self.iter >= 12 && !self.core.traits.osdi {
            let [reltol, _, vntol] = self.core.tolerances;
            let limit = 2. * (vntol + reltol * self.state_bound);
            if !self
                .core
                .dc_voltage_rows
                .iter()
                .any(|&i| !self.core.current_rows[i] && delta[i].abs() > limit)
            {
                return false;
            }
        }
        self.residual = residual;
        self.iter += 1;
        true
    }
}

impl Matrix {
    pub(crate) fn gmin_trial(&self, rhs: &[f64], delta: &[f64], healthy: bool) -> bool {
        // A quiescent string can present the same DC tangent at every
        // time step. A homogeneous correction is unique if the live stamp
        // independently certifies positive pivots all the way to ground.
        if !healthy && rhs.iter().chain(delta).all(|&v| v == 0.) && self.grounded_series() {
            return true;
        }
        DC_SOLVE.with_borrow_mut(|slot| {
            let Some(solve) = slot else { return false };
            if !std::ptr::eq(solve.matrix, self) {
                return false;
            }
            let Some(trial) = &mut solve.trial else {
                return false;
            };
            if healthy && trial.interior(rhs, delta) {
                return true;
            }
            // Certify this very correction and every remaining solve.
            solve.trial = None;
            false
        })
    }

    // A single reciprocal path is tridiagonal in traversal order. Require
    // resolved references at both ends and certify positive LDL pivots
    // without dividing by the tiny coupling between adjacent RS pairs.
    #[cold]
    fn grounded_series(&self) -> bool {
        let n = self.dim();
        let links = |i, prev| {
            self.row(i)
                .iter()
                .copied()
                .filter(move |&(j, g)| i != j && prev != j && g != 0.)
        };
        let Some(mut i) = (0..n).find(|&i| links(i, n).count() == 1) else {
            return false;
        };
        let mut prev = n;
        let mut pivot = self.get(i, i);
        for k in 1..n {
            let mut row = links(i, prev);
            let Some((j, v)) = row.next() else {
                return false;
            };
            if row.next().is_some() || v >= 0. || self.get(j, i) != v {
                return false;
            }
            let d = self.get(j, j);
            let anchored = |g: f64| g + v > detmath::sqrt(f64::EPSILON) * g;
            if !d.is_finite() || (k == 1 && !anchored(pivot)) || (k + 1 == n && !anchored(d)) {
                return false;
            }
            // Round the multiplier up and d - v²/pivot down to retain a
            // lower bound even when the subtraction cancels.
            pivot = detmath::mul_add((-v / pivot).next_up(), v, d).next_down();
            if pivot <= 0. || !pivot.is_finite() {
                return false;
            }
            (prev, i) = (i, j);
        }
        links(i, prev).next().is_none()
    }
}

// Rounded quarter-steps can coincide with each other or an endpoint.
// Leave the exact target (including its zero sign) to the final solve.
fn interior_biases(start: f64, target: f64) -> impl Iterator<Item = f64> {
    let mid = start.midpoint(target);
    let mut previous = start;
    [start.midpoint(mid), mid, mid.midpoint(target)]
        .into_iter()
        .filter(move |&value| {
            if value == previous || value == target {
                return false;
            }
            previous = value;
            true
        })
}

// Steps are in decades for Gmin and fractions of full bias for sources.
// Keep the first success after a cutback from immediately undoing it.
struct Ramp {
    step: f64,
    min: f64,
    max: f64,
    retry: bool,
    mx_gmin: bool,
    failed_step: Option<f64>,
}

impl Ramp {
    fn new(step: f64, min: f64, max: f64) -> Self {
        Self {
            step: step.clamp(min, max),
            min,
            max,
            retry: false,
            mx_gmin: false,
            failed_step: None,
        }
    }

    fn accepted(&mut self, iterations: usize) {
        let growth = match iterations {
            0..=6 => 2.,
            7..=12 => 1.5,
            13..=25 => 1.,
            _ => 0.5,
        };
        if !self.retry || growth < 1. {
            self.step = (self.step * growth).clamp(self.min, self.max);
        }
        // Keep the first retry at half width. On the second success
        // grow only partway back to the failed (possibly clipped) width.
        if !self.retry {
            if let Some(attempted) = self.failed_step.take() {
                self.step = self.step.min((0.75 * attempted).max(self.min));
            }
        }
        self.retry = false;
    }

    fn cutback(&mut self, attempted: f64) {
        self.step = (0.5 * attempted).max(self.min);
        self.retry = true;
        self.failed_step = self.mx_gmin.then_some(attempted);
    }
}

#[derive(Clone, Copy)]
pub(super) enum Watchdog {
    Disabled,
    Standard,
    ColdDirect,
    AccessKcl,
    Wide,
}

impl Watchdog {
    pub(super) fn radius(self) -> Option<TrustRegion> {
        let radius = match self {
            Self::Disabled => return None,
            Self::Standard | Self::ColdDirect | Self::AccessKcl => 1.,
            Self::Wide => 64.,
        };
        Some(TrustRegion {
            radius,
            max_radius: radius,
            ..Default::default()
        })
    }
}

const LARGE_DC_ROWS: usize = 4096;
const COLD_WINDOW: usize = 16;
const COLD_STALL: &str = "cold DC Newton stalled";

// Preserve evidence from either side of the SCC retry before annotating errors.
#[derive(Default)]
struct DirectFailures {
    stalled: bool,
    fatal: bool,
    retry_access: bool,
}

// Keep progress with the trust radius, local to one Newton invocation.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct TrustRegion {
    radius: f64,
    max_radius: f64,
    residual: f64,
    excursion: f64,
    stale: usize,
    crossed_jump: bool,
}

impl TrustRegion {
    pub(super) fn radius(self) -> f64 {
        self.radius
    }

    fn stalled(&mut self, residual: f64, excursion: f64) -> bool {
        // A fixed leakage target S gives corrections S, S - radius, ...
        // Compare both drops to the start of the window. Near the trust
        // radius keep giving even a small contraction a fresh window.
        let progress = if excursion > 10. * self.radius {
            excursion < 0.95 * self.excursion || residual < 0.99 * self.residual
        } else {
            excursion < self.excursion || residual < 0.999 * self.residual
        };
        if self.stale == 0 || progress {
            self.residual = residual;
            self.excursion = excursion;
            self.stale = 0;
        }
        self.stale += 1;
        self.stale >= COLD_WINDOW
    }
}

#[derive(Clone, Copy)]
pub(super) enum ResidualCheck {
    Standard,
    /// A relaxed voltage correction needs both the deck and search
    /// current tolerances, with no credit for Jacobian roundoff.
    Strict,
    Audit,
}

const DC_MODE: EvalMode = EvalMode {
    analysis: Analysis::Dc,
    ..EvalMode::SAMPLE
};

// Absolute ceiling for a stalled update outside the usual small-step
// test. This only permits a refinement attempt, never acceptance.
pub(super) const REFINEMENT_LIMIT: f64 = 1e-9;

// A zero correction must preserve the sign of an existing zero.
fn corrected(value: f64, delta: f64) -> f64 {
    if delta == 0. {
        value
    } else {
        value - delta
    }
}

// A weakly coupled group has a well determined internal voltage
// distribution, but its offset is controlled only by crossing currents.
// Use the endpoint audit's branch sums for Newton as well. This keeps
// the small derivative and residual together under row equilibration.
pub(super) fn refine_diode_cuts(
    c: &Circuit,
    t: f64,
    candidate: &[f64],
    backend: &Backend,
    terms: DcTerms,
    w: &mut Workspace,
) -> Result<Option<Vec<f64>>> {
    let Ok(forest) = voltage_forest::VoltageForest::new(c, t, terms) else {
        return Ok(None);
    };
    let mut x = candidate.to_vec();
    w.mode = DC_MODE;
    for _ in 0..6 {
        w.stamp(c, t, &x, Equation::Dc(terms));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        if w.limited || !c.dc_converged(t, &x, terms, w, ResidualCheck::Strict) {
            break;
        }
        let Some((a, b)) = dc_root::correction_rows(c, t, terms, &x, w, &forest) else {
            break;
        };
        let Some((mut trial, _)) = dc_linear_solve(&a, &b, backend, w.workers) else {
            break;
        };
        for (d, &v) in trial.iter_mut().zip(&x) {
            *d = corrected(v, *d);
        }
        if c.small_update(&x, &trial) && c.dc_converged(t, &trial, terms, w, ResidualCheck::Strict)
        {
            return Ok(Some(trial));
        }
        x = trial;
    }
    Ok(None)
}

fn norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |s, &a| detmath::hypot(a, s))
}

fn dc_rank_failure(message: &str) -> bool {
    message.starts_with("singular ") || message.starts_with("ill-conditioned ")
}

pub(super) fn check_stop(stop: &AtomicBool) -> Result<()> {
    if stop.load(Ordering::Relaxed) {
        Err(error("DC candidate superseded"))
    } else {
        Ok(())
    }
}

const STIFF_CONDUCTANCE: f64 = 1e2;

impl Core {
    // At a stiff supply, forming the diagonal and then subtracting G*x
    // can lose more than the total leakage. Use the same branch drops
    // as the line search before scattering the native device currents.
    pub(super) fn subtract_native_dc_linear(
        &self,
        linear: &[(usize, usize, usize)],
        entries: &[(usize, f64)],
        base: &[f64],
        x: &[f64],
        rhs: &mut [f64],
    ) {
        for row in linear.chunk_by(|a, b| a.0 == b.0) {
            let i = row[0].0;
            let terms = row.iter().map(|&(_, j, slot)| (j, entries[slot].1));
            if row.len() == 1 || !terms.clone().any(|(_, g)| g.abs() >= STIFF_CONDUCTANCE) {
                for (j, g) in terms {
                    rhs[i] -= g * x[j];
                }
            } else if self.ports.is_empty() && row.iter().all(|&(_, _, k)| entries[k].1 == base[k])
            {
                let flow = self.plans.screened_flow.get_or_init(|| FlowRows::new(self));
                for &(p, n, g) in &flow.terms[flow.offsets[i]..flow.offsets[i + 1]] {
                    rhs[i] -= g * (voltage(x, p) - voltage(x, n));
                }
            } else {
                // Lumped ports, mutable stamps and reduced leaves need the
                // live coefficients. Retain the low bits of their products.
                rhs[i] = crate::linear::compensated_row(terms, x, rhs[i]).0;
            }
        }
    }
}

#[derive(Debug, Default)]
pub(super) struct StiffIslands {
    visited: Vec<bool>,
    queue: Vec<usize>,
}

impl StiffIslands {
    // Series current roundoff cancels between the two terminals. It
    // cannot explain a net current into the whole connected island.
    fn balanced(
        &mut self,
        c: &Circuit,
        a: &Matrix,
        flow: &FlowScratch,
        start: usize,
        abstol: f64,
    ) -> bool {
        let voltage = |i| {
            !c.source_branch(i)
                && !c.core.thermal[i]
                && (!c.traits().osdi || c.core.is_dc_voltage_row(i))
        };
        if !voltage(start) {
            return true;
        }
        if self.visited.is_empty() {
            self.visited.resize(a.dim(), false);
        }
        if self.visited[start] {
            return true;
        }
        self.queue.clear();
        self.queue.push(start);
        self.visited[start] = true;
        let mut next = 0;
        let mut island_r = 0.;
        let mut tail = 0.;
        let mut island_s = 0.;
        let mut island_atol = 0.;
        while next < self.queue.len() {
            let i = self.queue[next];
            next += 1;
            let (sum, low) = crate::linear::two_sum(island_r, flow.r[i]);
            island_r = sum;
            tail += low;
            island_s += flow.scale[i];
            island_atol += c.residual_atol(i, abstol);
            for &(j, g) in a.row(i) {
                if g > -STIFF_CONDUCTANCE || self.visited[j] || !voltage(j) {
                    continue;
                }
                let reverse = a.get(j, i);
                // A diode-connected native MOSFET stamps its gate derivative
                // on one side of the reciprocal access resistor. Recognize
                // that shared conductance only if both directions and one
                // contact diagonal agree to within one part per million.
                let shared = (-g).min(-reverse);
                let contact = || {
                    let tol = 1e-6 * shared;
                    c.traits().osdi
                        && shared >= STIFF_CONDUCTANCE
                        && (g - reverse).abs() <= tol
                        && [i, j].iter().any(|&k| (a.get(k, k) - shared).abs() <= tol)
                };
                if reverse == g || contact() {
                    self.visited[j] = true;
                    self.queue.push(j);
                }
            }
        }
        // Ordinary device rows without a stiff pair retain the local bound.
        self.queue.len() == 1 || (island_r + tail).abs() <= island_atol + 1e-10 * island_s
    }
}

impl Circuit {
    /// Request backward Euler pseudo-time recovery after the DC portfolio.
    /// Cold native and rank-deficient CMOS solves also have automatic
    /// recovery. Explicit recovery is disabled by default.
    pub fn set_implicit_ptc(&mut self, enabled: bool) {
        self.implicit_ptc = enabled;
    }

    /// Enable differential feedback-block seeding after nested DC fails.
    /// Independent of implicit PTC and disabled by default.
    pub fn set_latch_scc(&mut self, enabled: bool) {
        self.latch_scc = enabled;
    }
}

impl Circuit {
    // Test the rounded update, just as Newton does after adding the
    // correction. This is a conservative screen for the unlimited DC
    // check, including native voltage jitter. The late plateau probe can
    // accept a larger update, so certify all of its solves.
    pub(super) fn dc_candidate(&self, x: &[f64], delta: &[f64], eq: Equation, iter: usize) -> bool {
        if !self.traits().osdi && iter >= 12 {
            return true;
        }
        x.iter().zip(delta).enumerate().all(|(i, (&old, &step))| {
            let y = old + step;
            let change = (y - old).abs();
            change <= self.state_atol(i, 1e-12) + 1e-10 * y.abs()
                || self.dc_voltage_jitter(eq, iter, i, change)
        })
    }

    // These intermediate solves only produce Newton seeds. Requiring the
    // final ABSTOL on every continuation step can stall a path before it
    // reaches full bias. Every candidate must still pass dc_converged.
    fn search_row_balanced(&self, i: usize, residual: f64, scale: f64) -> bool {
        residual.is_finite()
            && scale.is_finite()
            && residual.abs() <= self.residual_atol(i, 1e-12) + 1e-10 * scale
    }

    fn search_balanced(&self, r: &[f64], scale: &[f64]) -> bool {
        r.iter()
            .zip(scale)
            .enumerate()
            .all(|(i, (&r, &s))| self.search_row_balanced(i, r, s))
    }

    // Only the source selections and explicit physical IC holds belong
    // to the endpoint. Search shunts, stepping and limiting end upstream.
    fn accept_dc_root(&self, t: f64, x: &[f64], terms: DcTerms) -> dc_root::Check<dc_root::Report> {
        self.accept_dc_root_with_budget(t, x, terms, &mut dc_root::Budget::new(u64::MAX))
    }

    fn accept_dc_root_with_budget(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        budget: &mut dc_root::Budget,
    ) -> dc_root::Check<dc_root::Report> {
        assert_eq!(
            terms.g.to_bits(),
            0.0_f64.to_bits(),
            "permanent DC shunt must be 0.0 S"
        );
        assert_eq!(terms.alpha, 1.);
        assert!(!terms.clamp_nodeset);
        let clean = DcTerms {
            swept: terms.swept,
            swept2: terms.swept2,
            waveform_bias: terms.waveform_bias,
            clamp_ic: terms.clamp_ic,
            ..DcTerms::CLEAN
        };
        // A state snapshot is owned by its native arena. Memoryless
        // unlimited laws (including limiter-only models) can use a cold
        // private worker. Preserve true model history in its owning arena
        // with separate numerical storage and unconditional rollback.
        let history = self.stateful() && !self.core.disk_limiters;
        let mut sample = if history {
            self.replay_circuit()
        } else {
            self.worker_without_probes(&[])
        }
        .map_err(|_| "clean workspace setup")?;
        if !history {
            sample
                .disable_adjoint_bypass()
                .map_err(|_| "clean bypass reset")?;
            return dc_root::check(&sample, t, x, clean, budget);
        }
        if sample
            .workspace
            .lock()
            .unwrap()
            .native
            .as_mut()
            .is_some_and(|n| !n.disable_sample_bypass())
        {
            return Err("cannot disable shared native adapter for DC audit");
        }
        let entry = sample.sweep_snapshot();
        let bypass = sample.snapshot_bypass();
        let replay = self
            .workspace
            .lock()
            .unwrap()
            .native
            .as_ref()
            .unwrap()
            .inner
            .restore_dc_inputs(t, x, self.core.gmin);
        let verdict = replay
            .map_err(|_| "clean native replay")
            .and_then(|()| dc_root::check(&sample, t, x, clean, budget));
        let restored = sample.native_restore(&entry);
        sample.restore_bypass(bypass.as_deref());
        restored.map_err(|_| "clean native rollback")?;
        verdict
    }

    pub(super) fn audit_dc_root(&self, t: f64, x: &[f64], terms: DcTerms) -> Result<()> {
        self.audit_dc_endpoint(t, x, terms, None)
    }

    pub(super) fn begin_dc_endpoint(&self) {
        if let Some(capture) = &self.forensics {
            capture.begin_dc(None);
        }
        self.workspace.lock().unwrap().dc_stats = DcStats::default();
    }

    pub(super) fn audit_dc_endpoint(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        scratch: Option<&mut DcScratch>,
    ) -> Result<()> {
        assert_eq!(
            terms.g.to_bits(),
            0.0_f64.to_bits(),
            "permanent DC shunt must be 0.0 S"
        );
        let mut local = dc_root::Budget::new(u64::MAX);
        let (diagonal, ranks) = match scratch.and_then(|s| s.audit.as_mut()) {
            Some(SweepAudit { diagonal, ranks }) => {
                ranks.restart(u64::MAX);
                (diagonal.as_mut(), ranks)
            }
            None => (None, &mut local),
        };
        ranks.certify_blocks = true;
        ranks.reduced = false;
        ranks.rank_log.get_mut().unwrap().clear();
        let result = diagonal
            .filter(|_| t == 0. && terms.clean() && terms.swept.is_some())
            .and_then(|d| d.check(x, terms))
            .unwrap_or_else(|| self.accept_dc_root_with_budget(t, x, terms, ranks));
        if let Some(capture) = &self.forensics {
            let stage = self.dc_stats().stage;
            for probe in ranks.rank_log.get_mut().unwrap().drain(..) {
                let outcome = if probe.failure.is_some() {
                    DcOutcome::RankReject(probe)
                } else {
                    DcOutcome::RankPass(probe)
                };
                capture.record(self, stage, terms, outcome);
            }
            if let Err(reason) = result.as_ref() {
                capture.record(
                    self,
                    stage,
                    terms,
                    match *reason {
                        "unbalanced clean KCL or KVL" => DcOutcome::PhysicalResidual,
                        _ => DcOutcome::CleanStepFail(reason),
                    },
                );
            }
        }
        if let Some(failure) = ranks.block_failure.take() {
            return Err(failure);
        }
        if ranks.reduced {
            if let Err(reason) = &result {
                return Err(error(format!("unverified reduced DC endpoint: {reason}")));
            }
        }
        if terms.swept.is_some() && matches!(result, Err("unbalanced clean KCL or KVL")) {
            return Err(error("DC residual exceeds tolerance"));
        }
        if let Some(capture) = &self.forensics {
            capture.record(self, self.dc_stats().stage, terms, DcOutcome::Accepted);
        }
        let mut w = self.workspace.lock().unwrap();
        w.dc_stats.clean_open_modes = result.as_ref().map_or(0, |r| r.open);
        w.dc_stats.clean_warning = match &result {
            Ok(r) if r.index_two => Some("regular index-two L/I cutset"),
            Ok(_) => None,
            Err(reason) => Some(*reason),
        };
        Ok(())
    }

    pub(super) fn dc_balanced(&self, t: f64, x: &[f64], terms: DcTerms) -> Result<bool> {
        // A recovery candidate may come from a different workspace. Rebuild
        // its unlimited tangent before checking the caller's equations.
        let mut w = self.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp(self, t, x, Equation::Dc(terms));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        Ok(self.dc_converged(t, x, terms, &mut w, ResidualCheck::Standard))
    }

    // The physical KVL scale sees gain * (Vc - Vd). A high-gain feedback
    // law can lose the low bits of that difference when storing Vc and Vd.
    // Use the original operands even when a control is also an output.
    fn control_roundoff(&self, row: usize, t: f64, x: &[f64], terms: DcTerms) -> Option<f64> {
        let core = &self.core;
        let i = core
            .kvl
            .binary_search_by_key(&Node(row), |law| law.row)
            .ok()?;
        let law = &core.kvl[i];
        let magnitude = if let Some(control) = law.control_term {
            let (_, _, p, n, gain) = core.linear_branches[control];
            if !law.is_voltage_source && p == law.row && n == GROUND {
                // A series resistor stamps V(a) - V(b) - R*i. The small
                // drop cannot resolve the last bit of either stored potential.
                // Bound only operand rounding, independently of R and gain.
                let (_, _, a, b, _) = core.linear_branches[law.voltage_term];
                let half_ulp = |node| {
                    let v = voltage(x, node).abs();
                    0.5 * (v.next_up() - v)
                };
                let bound = half_ulp(a) + half_ulp(b);
                return bound
                    .is_finite()
                    .then(|| bound.min(core.tolerances[2].min(1e-6)));
            }
            (gain * voltage(x, p)).abs() + (gain * voltage(x, n)).abs()
        } else if core.has_behavioral_sources && law.source.is_some() {
            // A behavioral voltage law stamps -f into its placeholder
            // branch. Use its own unlimited tangent at the candidate,
            // before combining controls with the output voltage terms.
            let Device(dev) = core.devices.iter().find(|d| {
                d.0.nodes().starts_with(&[GROUND, law.row]) && d.0.behavioral_source().is_some()
            })?;
            let mut local = Vec::new();
            let mut stamp = LocalStamp::default();
            evaluate(
                dev.as_ref(),
                t,
                x,
                DC_MODE.with_sources(terms),
                &mut local,
                &mut stamp,
            );
            local
                .iter()
                .zip(&stamp.jf[local.len()..])
                .map(|(v, d)| (v * d).abs())
                .sum()
        } else {
            return None;
        };
        magnitude
            .is_finite()
            .then(|| (8. * f64::EPSILON * magnitude).min(core.tolerances[2].min(1e-6)))
    }

    // A passive series resistor sees the difference of two rounded
    // potentials. At high common mode even half an ulp on each end can
    // exceed the usual current cap. Count only reciprocal stiff links
    // whose opposite terminal participates in the island KCL check.
    fn series_roundoff(&self, a: &Matrix, x: &[f64], row: usize) -> f64 {
        if self.core.thermal[row] {
            return 0.;
        }
        let ulp = |v: f64| v.abs().next_up() - v.abs();
        a.row(row)
            .iter()
            .filter(|&&(j, g)| {
                j != row
                    && g <= -STIFF_CONDUCTANCE
                    && !self.source_branch(j)
                    && !self.core.thermal[j]
                    && a.get(j, row) == g
            })
            .map(|&(j, g)| -0.5 * g * (ulp(x[row]) + ulp(x[j])))
            .sum()
    }

    pub(super) fn dc_converged(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        w: &mut Workspace,
        check: ResidualCheck,
    ) -> bool {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        let abstol = match check {
            ResidualCheck::Standard => self.current_tolerance(),
            ResidualCheck::Strict | ResidualCheck::Audit
                if w.native.as_ref().is_some_and(|n| n.limited) =>
            {
                return false
            }
            ResidualCheck::Strict | ResidualCheck::Audit => self.current_tolerance().min(1e-12),
        };
        let flow = &mut w.newton_scratch.flow;
        self.physical_flow_into(t, x, terms, false, w.native.as_ref(), None, flow);
        if flow.storage_error.is_some() {
            return false;
        }
        // The tangent can change on every iteration. Retain capacity only.
        let islands = &mut w.newton_scratch.stiff_islands;
        islands.visited.clear();
        flow.r
            .iter()
            .zip(&flow.scale)
            .enumerate()
            .all(|(i, (&r, &s))| {
                if !r.is_finite() || !s.is_finite() {
                    return false;
                }
                // Voltage-source branch equations test KVL in volts.
                let atol = if matches!(check, ResidualCheck::Audit) && self.core.thermal[i] {
                    1e-12
                } else if self.source_branch(i) {
                    self.core.tolerances[2].min(1e-12)
                } else {
                    self.residual_atol(i, abstol)
                };
                // On an almost open node even ABSTOL of imbalance can
                // move the voltage by volts. Limit the absolute KCL
                // allowance to one VNTOL across its driving conductance.
                // Keep the relative flow term and roundoff checks for
                // cancellation, and leave intermediate homotopies alone.
                let atol = if terms.swept.is_some()
                    && terms.clean()
                    && !self.source_branch(i)
                    && !self.core.thermal[i]
                {
                    let g = w.matrix.get(i, i).abs();
                    if g > 0. {
                        atol.min(g * self.core.tolerances[2])
                    } else {
                        atol
                    }
                } else {
                    atol
                };
                let tol = atol + 1e-10 * s;
                if r.abs() <= tol {
                    return true;
                }
                if !matches!(check, ResidualCheck::Standard) {
                    return false;
                }
                if self.source_branch(i) {
                    return self
                        .control_roundoff(i, t, x, terms)
                        .is_some_and(|bound| r.abs() <= tol + bound);
                }
                // The physical residual uses both ends of each resistor.
                // Restore them once for the row bound and island traversal.
                if std::mem::replace(&mut w.dc_reduced, false) {
                    for leaf in w.dc_leaves.iter().chain(&w.dc_contacts) {
                        leaf.unreduce(w.matrix.entries_mut());
                    }
                }
                // Limit the roundoff allowance even if the Jacobian grows arbitrarily large.
                let cap = self.residual_atol(i, 1e-9) + 1e-6 * s;
                if r.abs() > cap {
                    let states = &self.core.indirect_states;
                    let bound = if let Ok(k) = states.binary_search_by_key(&i, |&(row, _)| row) {
                        // Only a private OSDI ddt(V(n)) = (a - V(n)) / td
                        // equation measures a rate. A picosecond delay can
                        // amplify one ulp of V(n). Count only the state term,
                        // never the derivatives of the drive a.
                        let col = states[k].1;
                        8. * f64::EPSILON * (w.matrix.get(i, col) * x[col]).abs()
                    } else {
                        self.series_roundoff(&w.matrix, x, i)
                    };
                    if !bound.is_finite() || r.abs() > tol + bound {
                        return false;
                    }
                }
                // A series drop may be only a few ulps of the two potentials.
                // Bound the current uncertainty by |J| |x| on this row alone.
                let magnitude: f64 = w.matrix.row(i).iter().map(|&(k, g)| (g * x[k]).abs()).sum();
                magnitude.is_finite()
                    && r.abs() <= tol + 8. * f64::EPSILON * magnitude
                    && islands.balanced(self, &w.matrix, flow, i, abstol)
            })
    }

    pub(super) fn excursion(&self, d: &[f64]) -> f64 {
        self.excursion_by(|i| d[i])
    }

    pub(super) fn excursion_by(&self, step: impl Fn(usize) -> f64 + Copy) -> f64 {
        self.core
            .layouts
            .iter()
            .map(|l| l.voltage_excursion(step, &self.core.thermal))
            .chain(
                self.core
                    .nonlinear_voltage_rows
                    .iter()
                    .map(|&i| step(i).abs()),
            )
            .chain(
                self.core
                    .temperature_rows
                    .iter()
                    .map(|&i| step(i).abs() / THERMAL_TRUST_RADIUS),
            )
            .fold(0., f64::max)
    }

    // The voltage drop across a BSIM4 access resistor can round to
    // a few ulps. Its current error cancels in the terminal + private
    // KCL sum, exposing progress on the weak intrinsic device currents.
    fn bsim4_terminal_norm(&self, rows: &[f64], scratch: &mut Vec<f64>) -> f64 {
        scratch.clear();
        scratch.extend_from_slice(rows);
        for batch in &self.core.bsim4_batches {
            batch.sum_access_kcl(scratch);
        }
        norm(scratch)
    }

    // A clamped amplifier has zero gain at either rail. Halving a
    // Newton step between the rails can skip its entire active range.
    // Locate the first point off the initial plateau with a live tangent.
    fn limiter_crossing(&self, time: f64, x: &[f64], step: &[f64], end: f64) -> Option<f64> {
        let mut local = Vec::new();
        let mut stamp = LocalStamp::default();
        let mut first = None;
        for Device(dev) in &self.core.devices {
            let [GROUND, row, ..] = dev.nodes() else {
                continue;
            };
            if *row == GROUND
                || !self.source_branch(row.0)
                || dev.behavioral_source().is_none()
                || dev.has_dc_discontinuity()
                || dev.has_nonlinear_charge()
            {
                continue;
            }
            let mut probe = |a: f64| {
                local.clear();
                local.extend(
                    dev.nodes()
                        .iter()
                        .map(|&pin| voltage(x, pin) + a * voltage(step, pin)),
                );
                stamp.clear(local.len());
                dev.evaluate(
                    &EvalPoint {
                        x: &local,
                        time,
                        init_lim: false,
                        enable_lim: false,
                        tran: false,
                    },
                    &mut stamp,
                );
                (
                    stamp.f[0],
                    stamp.jf[..local.len()]
                        .iter()
                        .any(|&v| v.is_finite() && v != 0.),
                )
            };
            let (base, active) = probe(0.);
            let mut hi = first.unwrap_or(end);
            if active || !base.is_finite() || probe(hi).0 == base {
                continue;
            }
            let mut lo = 0_f64;
            for _ in 0..64 {
                let mid = lo.midpoint(hi);
                if mid == hi || mid == lo {
                    break;
                }
                if probe(mid).0 == base {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let (value, active) = probe(hi);
            if active && value.is_finite() && hi < end {
                first = Some(hi);
            }
        }
        first
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn watchdog(
        &self,
        time: f64,
        x: &[f64],
        trial: &mut [f64],
        terms: DcTerms,
        mut alpha: f64,
        mut region: TrustRegion,
        w: &mut Workspace,
        mut arenas: Option<&mut osdi::Arenas>,
        sample_history: &[(usize, zams_osdi::OsdiStateSnapshot)],
        stop: &AtomicBool,
    ) -> Result<TrustRegion> {
        check_stop(stop)?;
        let radius = region.radius;
        // The solve has consumed the RHS. Keep the undamped correction
        // there across backtracks until the next stamp resets it.
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        let step = &mut w.rhs;
        for ((d, &b), &a) in step.iter_mut().zip(trial.iter()).zip(x) {
            *d = b - a;
        }
        let size = self.excursion(step);
        if size > radius {
            alpha = alpha.min(radius / size);
        }
        let history = arenas.as_ref().map(|p| p.snapshots()).unwrap_or_default();
        let native_limited = w.native.as_ref().is_some_and(|n| n.limited);
        // Unlimited merit samples are speculative. Preserve the device limiter's
        // post-Newton history, including on errors or a rejected line search.
        let mut sample = |v: &[f64], flow: &mut FlowScratch| -> Result<()> {
            if let (Some(n), Some(p)) = (&mut w.native, arenas.as_deref_mut()) {
                p.restore(sample_history)?;
                n.eval_locked(
                    time,
                    v,
                    DC_MODE.with_sources(terms),
                    self.core.gmin,
                    false,
                    p,
                )?;
            }
            self.physical_flow_into(time, v, terms, false, w.native.as_ref(), None, flow);
            flow.storage_error.take().map_or(Ok(()), Err)
        };
        let mut accepted = None;
        let result = (|| {
            let flow = &mut w.newton_scratch.flow;
            sample(x, flow)?;
            // On .nodeset release the built-in BSIM4 limiter can pull a
            // balanced block solution away from the selected root. As for
            // OSDI, keep x until Newton can take an unlimited step and
            // check the physical residual.
            let nodeset_limited = w.limited
                && terms.cold_init
                && !terms.clamp_nodeset
                && !self.nodeset_clamps().is_empty();
            if (native_limited || nodeset_limited) && self.search_balanced(&flow.r, &flow.scale) {
                trial.copy_from_slice(x);
                return Ok(radius);
            }
            let initial = norm(&flow.r);
            // Only native models adapt the trust radius using F(x) + alpha Jd.
            let r = &mut w.newton_scratch.native_rows;
            if self.traits().osdi {
                std::mem::swap(r, &mut flow.r);
            }
            let terminal_norm = (matches!(terms.watchdog, Watchdog::AccessKcl)
                && !w.limited
                && alpha == 1.
                && self.search_balanced(&flow.r, &flow.scale))
            .then(|| self.bsim4_terminal_norm(&flow.r, r));
            let mut storage_failure = None;
            let mut uphill = None;
            // Probe the limiter once, outside the 32 ordinary halvings.
            // A flat or invalid probe must leave the next scale intact.
            let mut ordinary = alpha;
            let mut crossing = None;
            let mut attempts = 0;
            while attempts < 32 {
                let first = attempts == 0;
                let probe = crossing.take();
                alpha = probe.unwrap_or_else(|| {
                    attempts += 1;
                    let scale = ordinary;
                    ordinary *= 0.5;
                    scale
                });
                check_stop(stop)?;
                for ((v, &a), &d) in trial.iter_mut().zip(x).zip(step.iter()) {
                    *v = a + alpha * d;
                }
                if trial.iter().all(|v| v.is_finite()) {
                    match sample(trial, flow) {
                        Ok(()) => (),
                        Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                        Err(e) => {
                            if probe.is_none() && is_storage_error(&e) {
                                storage_failure = Some(e);
                            }
                            #[cfg(any(test, feature = "profiling-counters"))]
                            crate::profiling::count(|c| &mut c.watchdog_backtracks);
                            continue;
                        }
                    };
                    let actual = norm(&flow.r);
                    if first && actual.is_finite() && actual > initial {
                        uphill = Some((alpha, actual));
                        if self.core.has_behavioral_sources && !self.traits().osdi && terms.clean()
                        {
                            crossing = self.limiter_crossing(time, x, step, alpha);
                        }
                    }
                    // Access resistance roundoff can dominate the merit norm
                    // even when the unlimited Newton correction is tiny. Let
                    // the next iteration test the full correction instead of
                    // backtracking until the terminal voltages round back to x.
                    let polish = terms.clean()
                        && self.traits().osdi
                        && !w.limited
                        && alpha == 1.
                        && size <= self.core.tolerances[2].min(1e-9);
                    if actual < initial
                        || (probe.is_none()
                            && (actual <= initial
                                || polish
                                || (first
                                    && terminal_norm.is_some_and(|before| {
                                        self.bsim4_terminal_norm(&flow.r, r) < before
                                    })))
                            && self.search_balanced(&flow.r, &flow.scale))
                    {
                        accepted = Some(actual);
                        if !self.traits().osdi {
                            // A physical IC clamp or a continuation stage can
                            // also require a kilovolt excursion. With only diode
                            // nonlinearities, junction damping already bounds
                            // every exponential drop. Keep the conservative
                            // continuation path for coupled device limiters.
                            // Require the predicted decrease for Jd = -F.
                            let tracking = (terms.clean() || self.core.only_diode_charges)
                                && matches!(terms.pass, DcPass::Standard)
                                && size >= self.core.itl1 as f64
                                && self.core.temperature_rows.is_empty()
                                && !w.limited
                                && initial - actual
                                    > (0.75 * alpha * initial).max(self.current_tolerance());
                            if size > radius
                                && alpha == radius / size
                                && (self.core.has_behavioral_sources || tracking)
                            {
                                return Ok(2. * radius);
                            }
                            return Ok(radius);
                        }
                        let predicted = r
                            .iter()
                            .zip(w.matrix.product_rows(step))
                            .fold(0.0_f64, |s, (a, b)| detmath::hypot(s, a + alpha * b));
                        let ratio = (initial - actual) / (initial - predicted);
                        let radius = if ratio < 0.25 {
                            (0.5 * radius).max(1e-6)
                        } else if ratio > 0.75 {
                            (2. * radius).min(1.)
                        } else {
                            radius
                        };
                        return Ok(radius);
                    }
                }
                #[cfg(any(test, feature = "profiling-counters"))]
                crate::profiling::count(|c| &mut c.watchdog_backtracks);
            }
            // At a comparator threshold every decreasing step can stay on
            // the wrong side. Once per solve, retry the finite, radius-limited
            // first trial as an iterate. The next tangent sees the new law
            // and the usual update and physical residual tests still apply.
            if let Some((scale, actual)) = uphill {
                if !region.crossed_jump
                    && terms.clean()
                    && !w.limited
                    && !self.traits().osdi
                    && storage_failure.is_none()
                    && self.core.devices.iter().any(|d| d.0.has_dc_discontinuity())
                {
                    region.crossed_jump = true;
                    alpha = scale;
                    accepted = Some(actual);
                    for ((v, &a), &d) in trial.iter_mut().zip(x).zip(step.iter()) {
                        *v = a + alpha * d;
                    }
                    return Ok(radius);
                }
            }
            Err(storage_failure.unwrap_or_else(|| error("DC line search exhausted")))
        })();
        if let Some(pool) = arenas {
            pool.restore(&history)?;
        }
        let next_radius = result?;
        if matches!(terms.watchdog, Watchdog::ColdDirect) {
            // A high-voltage law can still reach a distant root while its
            // radius expands. Regaining an earlier radius buys no extra steps.
            let expanded = next_radius > region.max_radius;
            region.max_radius = region.max_radius.max(next_radius);
            if (alpha == 1. && !native_limited && !w.limited) || (!self.traits().osdi && expanded) {
                region.stale = 0;
            } else {
                let residual = accepted.unwrap_or_else(|| norm(&w.newton_scratch.flow.r));
                if region.stalled(residual, size) {
                    return Err(error(COLD_STALL));
                }
            }
        }
        region.radius = next_radius;
        Ok(region)
    }

    fn use_series_gmin(&self) -> bool {
        self.core
            .plans
            .series_gmin
            .get()
            .is_some_and(Option::is_some)
            && self.core.shorts.is_empty()
            && self.switches.is_empty()
            && self.drivers.is_empty()
            && self.core.norton_ports.is_empty()
            && !self.has_delay_history()
            && self.channels.is_empty()
    }

    /// Fixed seed order. Do not retain an N by dimension array of guesses.
    pub fn dc_search_seeds(&self, count: usize) -> impl Iterator<Item = Option<Vec<f64>>> + '_ {
        let mut base = self.core.init.clone();
        let mut free = vec![false; base.len()];
        for &i in &self.core.dc_voltage_rows {
            free[i] = self.core.representative(Node(i)) == Node(i);
        }
        let (mut lo, mut hi) = (0_f64, 0_f64);
        for (law, index) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            if let Some((rail, sign)) = circuit_components::grounded_rail(p, n) {
                let v = sign * self.source_value(DcTerms::CLEAN, index, 0., false);
                base[rail.0] = v;
                free[rail.0] = false;
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        if lo == hi {
            hi = 1.;
        }
        let mut pairs = Vec::new();
        if let Ok(blocks) = self.dc_blocks() {
            for block in blocks {
                let mut rows: Vec<_> = block.iter().map(|&(_, i)| i).filter(|&i| free[i]).collect();
                rows.sort_unstable();
                for pair in rows.windows(2).take(count.saturating_sub(pairs.len())) {
                    pairs.push((pair[0], pair[1]));
                }
            }
        }
        // Each free voltage has a distinct prime base in the Halton fill.
        let mut primes = Vec::new();
        let mut candidate = 2_usize;
        for _ in free.iter().filter(|&&v| v) {
            while primes
                .iter()
                .take_while(|&&p| p * p <= candidate)
                .any(|&p| candidate.is_multiple_of(p))
            {
                candidate += 1;
            }
            primes.push(candidate);
            candidate += 1;
        }
        (0..count).map(move |k| {
            if k == 0 {
                return None;
            }
            let mut x = base.clone();
            for ((_, v), &prime) in x
                .iter_mut()
                .enumerate()
                .filter(|(i, _)| free[*i])
                .zip(&primes)
            {
                *v = match k {
                    1 => 0.,
                    2 => {
                        if hi == 0. {
                            lo
                        } else {
                            hi
                        }
                    }
                    _ if (k - 3) / 2 < pairs.len() => 0.5 * (hi + lo),
                    _ => {
                        // Start at a fixed offset to avoid clustering near
                        // the lower rail for high-dimensional early samples.
                        let mut index = k - 2 - 2 * pairs.len() + 997;
                        let mut weight = 1.;
                        let mut fraction = 0.;
                        while index > 0 {
                            weight /= prime as f64;
                            fraction += weight * (index % prime) as f64;
                            index /= prime;
                        }
                        lo + (hi - lo) * fraction
                    }
                };
            }
            if k >= 3 {
                if let Some(&(i, j)) = pairs.get((k - 3) / 2) {
                    (x[i], x[j]) = if k % 2 == 1 { (lo, hi) } else { (hi, lo) };
                }
            }
            Some(x)
        })
    }

    /// Public electrical names survive the addition of a virtual probe,
    /// even though its extra voltage and branch change the MNA ordering.
    pub fn named_voltages(&self) -> impl Iterator<Item = (&str, Node)> {
        self.core.names.iter().map(|(name, &n)| (name, n))
    }

    pub fn named_branches(&self) -> impl Iterator<Item = (&str, Node)> {
        self.core
            .branches
            .iter()
            .map(|(name, &n)| (name.as_str(), n))
    }

    pub fn same_dc_root(&self, a: &[f64], b: &[f64]) -> bool {
        let [rel, _, abs] = self.newton_tolerances();
        a.len() == self.core.init.len()
            && a.len() == b.len()
            && a.iter().zip(b).enumerate().all(|(i, (a, b))| {
                (a - b).abs()
                    <= 10. * (self.storage_state_atol(i, abs) + rel * a.abs().max(b.abs()))
            })
    }

    /// Re-evaluate the unlimited full-strength equations, then remove the
    /// constant -1 sign per branch constraint from the MNA determinant.
    pub fn dc_root_sign(&self, x: &[f64]) -> Result<i8> {
        self.validate_dc_guess(x, "dc search")?;
        let mut w = self.workspace.lock().unwrap();
        let mut flow = FlowScratch::default();
        self.terminal_balance_locked(0., x, DcTerms::CLEAN, false, w.native.as_mut(), &mut flow)?;
        if !self.dc_converged(0., x, DcTerms::CLEAN, &mut w, ResidualCheck::Standard) {
            return Err(error("DC root failed residual check"));
        }
        drop(w);
        let sign = crate::sparse_lu::determinant_sign(&self.jacobians(0., x)?.0).unwrap_or(0);
        // Of the two line rows, only V1 - V2 = 0 adds a KVL constraint.
        // I1 + I2 = 0 has a positive pivot, as does the replacement I1 = 0
        // on a redundant through (see Line::dc_terms).
        let throughs = self
            .core
            .tlines
            .iter()
            .filter(|line| !line.dc_chord)
            .count();
        Ok(if (self.core.kvl.len() + throughs).is_multiple_of(2) {
            sign
        } else {
            -sign
        })
    }

    // With upstream pins fixed, nonnegative channel, body and junction
    // slopes make each scalar MOS1 current monotone in its own voltage.
    fn monotone_mos1_blocks(&self) -> bool {
        let c = &self.core;
        c.diodes.is_empty()
            && self.switches.is_empty()
            && c.bsim4_batches.is_empty()
            && !c.has_behavioral_sources
            && c.resistors
                .iter()
                .all(|&(_, _, r)| r.is_finite() && r >= 0.)
            && c.mos1_group.iter().all(|(_, m)| {
                [m.kp, m.lambda, m.gamma, m.gmin, m.isat, m.js, m.ad, m.asrc]
                    .iter()
                    .all(|&v| v.is_finite() && v >= 0.)
            })
    }

    fn dc_blocks(&self) -> Result<&Blocks> {
        self.core
            .plans
            .dc_blocks
            .get()
            .ok_or_else(|| error("no nonlinear DC blocks"))?
            .as_deref()
            .map_err(Clone::clone)
    }

    // Check in MNA row order before any device evaluation, including paths
    // that enter Newton directly without going through dc_op_with_terms.
    pub(super) fn validate_dc_guess(&self, guess: &[f64], origin: &str) -> Result<()> {
        let dim = self.core.init.len();
        if guess.len() != dim {
            return Err(error(format!(
                "DC initial guess dimension mismatch: origin={origin} len={} dim={dim}",
                guess.len()
            )));
        }
        if let Some(row) = guess.iter().position(|v| !v.is_finite()) {
            return Err(error(format!(
                "non-finite DC initial guess: origin={origin} row={row} name={} value={} dim={dim}",
                self.diagnostic_row_name(row),
                guess[row]
            )));
        }
        Ok(())
    }

    pub(super) fn dc_newton(
        &self,
        t: f64,
        x: &[f64],
        backend: &Backend,
        terms: DcTerms,
        stop: &AtomicBool,
    ) -> Result<Vec<f64>> {
        self.validate_dc_guess(x, "Newton")?;
        if self.core.passive_rlc && self.core.kvl.len() >= DENSE_MAX {
            check_stop(stop)?;
            if let Some(root) = dc_local::passive_branches(self, t, x, backend, terms) {
                return Ok(root);
            }
        }
        self.newton(t, x, Equation::Dc(terms), backend, &mut None, stop)
            .map(|v| v.0)
            .map_err(|e| e.cause)
    }

    // Summing many ordinary branches can lose as many bits on the
    // diagonal as a weak shunt in parallel with a large conductance.
    // Start from the failed physical check and retain the strict LU checks.
    #[cold]
    pub(super) fn refine_linear_dc(
        &self,
        t: f64,
        x: &mut [f64],
        backend: &Backend,
        terms: DcTerms,
        w: &mut Workspace,
    ) -> Result<bool> {
        // Use the original rows for both the physical RHS and backward error.
        w.mode = DC_MODE;
        w.stamp(self, t, x, Equation::Dc(terms));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        let mut factor = Factorization::with_workers(&w.matrix, backend, w.workers)?;
        for _ in 0..8 {
            let (delta, _) = factor.solve(&w.matrix, &w.newton_scratch.flow.r)?;
            let mut changed = false;
            for (v, d) in x.iter_mut().zip(delta) {
                let next = corrected(*v, d);
                changed |= next != *v;
                *v = next;
            }
            if !changed {
                break;
            }
            self.physical_flow_into(t, x, terms, false, None, None, &mut w.newton_scratch.flow);
        }
        Ok(
            w.matrix.backward_error(x, &w.rhs) <= crate::linear::BACKWARD_LIMIT
                && self.dc_converged(t, x, terms, w, ResidualCheck::Standard),
        )
    }

    // The assembled Newton RHS can stall at a roundoff floor even when
    // the branch currents resolve a smaller correction. Start at the last
    // accepted iterate with an unlimited, unreduced Jacobian.
    #[cold]
    pub(super) fn refine_nonlinear_dc(
        &self,
        t: f64,
        candidate: &[f64],
        backend: &Backend,
        terms: DcTerms,
        w: &mut Workspace,
        check: ResidualCheck,
    ) -> Result<Option<Vec<f64>>> {
        let mut x = candidate.to_vec();
        w.mode = DC_MODE;
        w.stamp(self, t, &x, Equation::Dc(terms));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        if w.limited {
            return Ok(None);
        }
        self.physical_flow_into(
            t,
            &x,
            terms,
            false,
            w.native.as_ref(),
            None,
            &mut w.newton_scratch.flow,
        );
        for _ in 0..3 {
            let Ok((mut trial, _)) = Factorization::with_workers(&w.matrix, backend, w.workers)
                .and_then(|mut f| f.solve(&w.matrix, &w.newton_scratch.flow.r))
            else {
                break;
            };
            for (d, &v) in trial.iter_mut().zip(&x) {
                *d = corrected(v, *d);
            }
            // Bound the total displacement from the accepted iterate.
            if !matches!(check, ResidualCheck::Audit)
                && !candidate
                    .iter()
                    .zip(&trial)
                    .all(|(a, b)| (a - b).abs() <= REFINEMENT_LIMIT)
            {
                break;
            }
            w.stamp(self, t, &trial, Equation::Dc(terms));
            if let Some(e) = w.native_error.take() {
                return Err(e);
            }
            if w.limited {
                break;
            }
            if self.dc_converged(t, &trial, terms, w, check) && self.small_update(&x, &trial) {
                return Ok(Some(trial));
            }
            if x == trial {
                break;
            }
            x = trial;
        }
        Ok(None)
    }

    /// Name floating DC components without factoring the matrix. During
    /// startup the independent IC clamps also establish DC references.
    pub fn dc_path_witness(&self, initial: bool) -> Option<String> {
        let mut sets = circuit_components::Components::new(0);
        if initial {
            let active = self.initial_dc_clamps().ok().flatten();
            self.initial_dc_components(active.as_deref().unwrap_or(&self.core.ic_nodes), &mut sets);
        } else {
            self.dc_voltage_components(false, None, &mut sets);
        }
        self.unreferenced_names(&mut sets)
    }

    /// Name components whose common voltage is unconstrained even when
    /// stored charge participates in a transient or jump projection.
    pub fn transient_path_witness(&self) -> Option<String> {
        let mut sets = circuit_components::Components::new(0);
        self.dc_voltage_components(false, None, &mut sets);
        let ground = self.core.init.len();
        for &(p, n, c) in &self.core.capacitors {
            if c != 0. {
                sets.join(p.0.min(ground), n.0.min(ground));
            }
        }
        self.unreferenced_names(&mut sets)
    }

    // The assembled diagonal can round a sum of branch conductances
    // by an ulp. That fictitious shunt can even yield an exact Ax=b.
    // A common shift of an unreferenced component leaves every DC law
    // unchanged. No continuation seed can resolve that ambiguity.
    fn floating_dc_nodes(
        &self,
        terms: DcTerms,
        sets: &mut circuit_components::Components,
    ) -> Option<String> {
        if terms.g != 0. {
            return None;
        }
        self.dc_voltage_components(terms.clamp_ic, None, sets);
        self.unreferenced_names(sets)
    }

    // Omit a single voltage law to test whether the source alone fixes
    // the common potential of an otherwise isolated component.
    pub(super) fn dc_voltage_components(
        &self,
        clamp_ic: bool,
        omit: Option<usize>,
        sets: &mut circuit_components::Components,
    ) {
        // Preserve the conservative boundary assumptions of DC recovery and sweeps.
        let clamps = if clamp_ic { self.dc_clamps() } else { &[] };
        self.dc_components(omit, clamps, sets);
        let ground = self.core.init.len();
        for port in &self.core.norton_ports {
            sets.join(port.node.0, port.return_node.0.min(ground));
        }
        for d in self.drivers.iter() {
            for node in [d.pad, d.vdd, d.vss] {
                sets.join(node.0.min(ground), ground);
            }
        }
    }

    fn initial_dc_components(&self, clamps: &[Node], sets: &mut circuit_components::Components) {
        let core = &self.core;
        let ground = core.init.len();
        self.dc_components(None, clamps, sets);
        for (i, port) in core.norton_ports.iter().enumerate() {
            if self.initial_norton_connected(i) {
                sets.join(port.node.0, port.return_node.0.min(ground));
            }
        }
        for d in self.drivers.iter() {
            for (rail, g) in [d.vdd, d.vss].into_iter().zip(d.conductances(0.)) {
                if g > 0. {
                    sets.join(d.pad.0.min(ground), rail.0.min(ground));
                }
            }
        }
    }

    pub(super) fn initial_dc_floating_nodes(&self, clamps: &[Node]) -> Vec<Node> {
        let core = &self.core;
        let mut sets = circuit_components::Components::new(0);
        self.initial_dc_components(clamps, &mut sets);
        let reference = sets.root(core.init.len());
        let mut nodes: Vec<_> = core
            .names
            .values()
            .chain(&core.private_nodes)
            .copied()
            .filter(|n| sets.root(n.0) != reference)
            .collect();
        nodes.sort_unstable();
        nodes.dedup();
        nodes
    }

    fn dc_components(
        &self,
        omit: Option<usize>,
        clamps: &[Node],
        sets: &mut circuit_components::Components,
    ) {
        let core = &self.core;
        let ground = core.init.len();
        sets.reset(ground + 1);
        // Each linear law senses a voltage difference. A voltage source
        // or inductor joins its pins through its KVL row. Capacitors and
        // independent current sources impose no voltage constraint.
        for (i, &(_, _, p, n, g)) in core.linear_branches.iter().enumerate() {
            if g != 0. && Some(i) != omit {
                sets.join(p.0.min(ground), n.0.min(ground));
            }
        }
        for &(p, n) in &core.shorts {
            sets.join(p.0.min(ground), n.0.min(ground));
        }
        for d in &core.diodes {
            sets.join(d.p.0.min(ground), d.n.0.min(ground));
        }
        for s in self.switches.iter() {
            if s.resistance().is_finite() {
                sets.join(s.p.0.min(ground), s.n.0.min(ground));
            }
        }
        for &node in clamps {
            sets.join(node.0, ground);
        }
        for line in &core.tlines {
            let s = line.spec;
            for (p, n) in [(s.p1, s.n1), (s.p2, s.n2)] {
                sets.join(p.0.min(ground), n.0.min(ground));
            }
        }
        // Other models may sense absolute potentials. Treat their terminals
        // as possible references without hiding unrelated passive islands.
        // An insulated gate controls channel current but cannot supply
        // its own KCL. Its other connections still participate as usual.
        for (i, d) in core.devices.iter().enumerate() {
            let insulated = self.insulated_gates(circuit_components::Stamp::Device(i));
            for &node in d.0.nodes() {
                if !insulated(node) {
                    sets.join(node.0.min(ground), ground);
                }
            }
        }
        for (i, layout) in core.layouts.iter().enumerate() {
            let insulated = self.insulated_gates(circuit_components::Stamp::Native(i));
            for &row in layout.rows() {
                if !insulated(Node(row)) {
                    sets.join(row, ground);
                }
            }
        }
        for &node in core.wave_rows.iter().flat_map(|rows| rows.iter()) {
            sets.join(node.0, ground);
        }
    }

    /// All public nodes in components without a DC reference.
    pub fn unreferenced_nodes(&self) -> Vec<&str> {
        let mut sets = circuit_components::Components::new(0);
        self.dc_voltage_components(false, None, &mut sets);
        let reference = sets.root(self.core.init.len());
        self.named_nodes()
            .filter_map(|(name, n)| (sets.root(n.0) != reference).then_some(name))
            .collect()
    }
    fn unreferenced_names(&self, sets: &mut circuit_components::Components) -> Option<String> {
        let reference = sets.root(self.core.init.len());
        let names: Vec<_> = self
            .core
            .names
            .iter()
            .filter(|(_, node)| sets.root(node.0) != reference)
            .map(|(name, _)| name)
            .take(5)
            .collect();
        if !names.is_empty() {
            return Some(names.join(", "));
        }
        // Fall back to a row label for a private resistor network.
        for &(p, n, _) in &self.core.resistors {
            for node in [p, n] {
                if node != GROUND && sets.root(node.0) != reference {
                    return Some(self.diagnostic_row_name(node.0));
                }
            }
        }
        None
    }

    fn diode_contacts(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.core.diodes.iter().filter_map(|d| {
            let (p, j, _) = self.core.resistors[d.series_resistor?];
            (p != GROUND && j != GROUND).then_some((p.0, j.0))
        })
    }

    fn needs_diode_access(&self, cause: &AmsError) -> bool {
        let AmsError::ProtocolViolation(message) = cause else {
            return false;
        };
        if dc_rank_failure(message) {
            return self.diode_contacts().next().is_some();
        }
        let iteration_limit = message == "Newton iteration limit";
        if !iteration_limit && message != "DC line search exhausted" {
            return false;
        }
        let mut contacts: Vec<_> = self.diode_contacts().collect();
        if contacts.is_empty() {
            return false;
        }
        contacts.sort_unstable();
        let w = self.workspace.lock().unwrap();
        let a = &w.matrix;
        // The watchdog leaves the full step in rhs unless a small-step
        // refinement restamped the absolute equations. When available,
        // require the largest update on the weak group itself.
        let peak = w
            .mode
            .limit
            .then(|| crate::sparse_lu::max_abs(0., w.rhs.iter().copied()));
        // ITL1=1 can stop before Newton verifies an unchanged initial guess.
        if peak.is_some_and(|step| !step.is_finite() || (step == 0. && !iteration_limit)) {
            return false;
        }
        // Each private junction must be weakly referenced. At a shared
        // anode all its RS contacts contribute to the same diagonal.
        let weak = |row, g: f64, edges: &[(usize, usize)]| {
            let tol = detmath::sqrt(f64::EPSILON) * g;
            g.is_finite()
                && g > 0.
                && (a.get(row, row) - g).abs() <= tol
                && a.row(row).iter().all(|&(k, v)| {
                    k == row || v.abs() <= tol || edges.binary_search(&(row, k)).is_ok()
                })
        };
        contacts.chunk_by(|x, y| x.0 == y.0).any(|group| {
            let i = group[0].0;
            if peak.is_some_and(|step| {
                w.rhs[i].abs() != step && !group.iter().any(|&(_, j)| w.rhs[j].abs() == step)
            }) {
                return false;
            }
            let mut total = 0.;
            for &(_, j) in group {
                let g = -a.get(i, j);
                if a.get(j, i) != -g || !weak(j, g, &[(j, i)]) {
                    return false;
                }
                total += g;
            }
            weak(i, total, group)
        })
    }

    // Inspect the failed direct tangent before a shunted retry overwrites it.
    // Cutoff and roundoff can erase a reference at just this bias, so keep
    // trying recovery even if a common voltage shift is numerically invisible.
    fn describe_dc_tangent(&self, cause: &mut AmsError) {
        let AmsError::ProtocolViolation(message) = cause else {
            return;
        };
        if !dc_rank_failure(message) {
            return;
        }
        let w = self.workspace.lock().unwrap();
        let ground = w.matrix.dim();
        let mut sets = circuit_components::Components::new(ground + 1);
        for i in 0..ground {
            let mut first = None;
            let mut sum = 0.;
            let mut scale = 0.;
            for &(j, g) in w.matrix.row(i) {
                if g != 0. {
                    // Only columns with a live coefficient participate in
                    // the shift. A completely empty column stays isolated.
                    sets.join(*first.get_or_insert(j), j);
                    sum += g;
                    scale += g.abs();
                }
            }
            if let Some(j) = first {
                if !scale.is_finite() || sum.abs() > 8. * f64::EPSILON * scale {
                    sets.join(j, ground);
                }
            }
        }
        drop(w);
        if let Some(names) = self.unreferenced_names(&mut sets) {
            message.push_str(&format!(
                "; possibly floating or weakly grounded at {names}"
            ));
        }
    }

    fn visit_dc_junctions(&self, mut visit: impl FnMut(Node, Node, f64, f64)) {
        for d in &self.core.diodes {
            visit(d.p, d.n, d.unit_isat, d.vt);
        }
        for device in &self.core.devices {
            device.0.dc_junctions(&mut visit);
        }
    }

    // Newton's pnjlim needs a previous iterate. Before even the first
    // residual sample, bound forward bias at the junction's critical voltage.
    // Move only offending terminals toward zero. In particular, a bad hint
    // on one clamp must not attenuate a gate or a separate latch's seed.
    fn limit_dc_seed(&self, x: &mut [f64]) {
        loop {
            let mut changed = false;
            self.visit_dc_junctions(|p, n, isat, vt| {
                let a = voltage(x, p);
                let b = voltage(x, n);
                if a <= b || isat <= 0. {
                    return;
                }
                let critical = crate::device::junction_critical(isat, vt).max(0.);
                if a - b <= critical {
                    return;
                }
                // If the terminals straddle zero, share the allowable drop.
                // Otherwise preserve the terminal nearer ground.
                let high = if b >= 0. {
                    b + critical
                } else {
                    critical * 0.5
                };
                let low = if a <= 0. {
                    a - critical
                } else {
                    -critical * 0.5
                };
                if a > high {
                    x[p.0] = high;
                    changed = true;
                }
                if b < low {
                    x[n.0] = low;
                    changed = true;
                }
            });
            // A changed cathode can expose another junction in a stack.
            if !changed {
                break;
            }
        }
    }

    // Replacing two KCL rows in the same ideal voltage-source component
    // leaves a branch current undetermined. Keep all guesses, but hold at
    // most one node per floating component and none on a driven rail.
    pub(super) fn nodeset_clamps(&self) -> &[(Node, f64)] {
        let core = &self.core;
        if core.nodeset.is_empty() || core.kvl.is_empty() {
            return &core.nodeset;
        }
        core.plans.nodeset_clamps.get_or_init(|| {
            let ground = core.init.len();
            let mut sets = circuit_components::Components::new(ground + 1);
            for (law, _) in self.startup_voltage_sources() {
                let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
                sets.join(p.0.min(ground), n.0.min(ground));
            }
            let mut hints = Vec::new();
            for &(node, value) in &core.nodeset {
                if sets.root(node.0) != sets.root(ground) {
                    sets.join(ground, node.0);
                    hints.push((node, value));
                }
            }
            hints
        })
    }

    fn junction_bias_matrix(
        &self,
        rhs: &[f64],
        controls: &[bool],
        singular: bool,
    ) -> Option<Matrix> {
        // Without a bleeder the load may be tied to the supply solely
        // through junction GMIN. That gives the unloaded solve zero drop
        // across the entire string, even when it is invertible.
        let gmin = self.core.diode_gmin;
        let mut open_loads = Vec::new();
        self.visit_dc_junctions(|p, n, _, _| {
            for (node, other) in [(p, n), (n, p)] {
                let i = node.0;
                if node != GROUND
                    && controls[i]
                    && rhs[i] == 0.
                    && self.core.g.row(i).iter().all(|&(j, g)| {
                        g == 0. || (j == i && g == gmin) || (j == other.0 && g == -gmin)
                    })
                {
                    open_loads.push(i);
                }
            }
        });
        if !singular && open_loads.is_empty() {
            return None;
        }
        // Opening a diode string can isolate its interior nodes.
        // Use weak junction contacts (1 nA at each critical drop)
        // to divide the available voltage in proportion to the drops.
        // This trial only selects junctions for the fresh solve below.
        let mut trial = None;
        self.visit_dc_junctions(|p, n, isat, vt| {
            let drop = crate::device::junction_critical(isat, vt);
            if drop > 0. && drop.is_finite() {
                let matrix = trial.get_or_insert_with(|| Matrix::clone(&self.core.g));
                contact(matrix, p, n, 1e-9 / drop, true);
            }
        });
        let mut trial = trial?;
        // Hold the open load at its initial zero for this estimate only.
        for i in open_loads {
            trial.replace_row(i, vec![(i, 1.)]);
        }
        Some(trial)
    }

    // At zero bias even a finite current (e.g. sqrt(V)) can have a
    // singular slope. Try the unloaded linear circuit for just the unknown
    // controls of such laws. Assembly still validates the complete stamps.
    fn seed_behavioral_controls(&self, t: f64, terms: DcTerms, x: &mut [f64]) {
        let mut controls = Vec::new();
        let mut local = Vec::new();
        let mut out = LocalStamp::default();
        for Device(dev) in &self.core.devices {
            if dev.behavioral_source().is_none() {
                continue;
            }
            evaluate(dev.as_ref(), t, x, EvalMode::SAMPLE, &mut local, &mut out);
            if out.validate(dev.nodes().len(), false).is_err() {
                controls.resize(x.len(), false);
                for &n in dev.nodes() {
                    if n != GROUND {
                        controls[n.0] = x[n.0] == 0.;
                    }
                }
            }
        }
        if controls.is_empty() {
            return;
        }
        // Preserve explicit zeros, including a grounded supply whose linear
        // solve might otherwise leave a small roundoff voltage.
        for &n in &self.core.ic_nodes {
            controls[n.0] = false;
        }
        for &(n, _) in &self.core.nodeset {
            controls[n.0] = false;
        }
        for (law, _) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            if let Some((rail, _)) = circuit_components::grounded_rail(p, n) {
                controls[rail.0] = false;
            }
        }
        if !self.core.dc_voltage_rows.iter().any(|&i| controls[i]) {
            return;
        }
        let mut w = self.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp_sources(self, t, Equation::Dc(terms));
        let unloaded = dc_linear_solve(&self.core.g, &w.rhs, &Backend::Auto, w.workers);
        let trial = self
            .junction_bias_matrix(&w.rhs, &controls, unloaded.is_none())
            .and_then(|matrix| dc_linear_solve(&matrix, &w.rhs, &Backend::Auto, w.workers));
        let Some((bias, _)) = trial.as_ref().or(unloaded.as_ref()) else {
            return;
        };
        // An open junction can hide the supply from the unloaded
        // linear network. Reconnect forward-biased junctions at their
        // critical drop for this seed only. Solving the network again
        // also propagates through series access resistors on either side.
        let mut path = None;
        let mut terminals = vec![];
        self.visit_dc_junctions(|p, n, isat, vt| {
            let drop = crate::device::junction_critical(isat, vt);
            if drop > 0. && voltage(bias, p) - voltage(bias, n) > drop {
                terminals.extend([p, n]);
                let (matrix, rhs) =
                    path.get_or_insert_with(|| (Matrix::clone(&self.core.g), w.rhs.clone()));
                // dI/dV at Vcrit = Is exp(Vcrit/Vt) / Vt.
                let g = std::f64::consts::FRAC_1_SQRT_2;
                contact(matrix, p, n, g, true);
                inject(rhs, p, g * drop);
                inject(rhs, n, -g * drop);
            }
        });
        let bias = if let Some((loaded, _)) =
            path.and_then(|(matrix, rhs)| dc_linear_solve(&matrix, &rhs, &Backend::Auto, w.workers))
        {
            // Seed both sides of the junction. Leaving a private
            // series node at zero would turn the diode off again.
            for n in terminals {
                if n != GROUND
                    && !self.core.ic_nodes.contains(&n)
                    && !self.core.nodeset.iter().any(|&(node, _)| node == n)
                {
                    x[n.0] = loaded[n.0];
                }
            }
            loaded
        } else if let Some((bias, _)) = unloaded {
            bias
        } else {
            return;
        };
        drop(w);
        for &i in &self.core.dc_voltage_rows {
            if controls[i] {
                x[i] = bias[i];
            }
        }
        self.limit_dc_seed(x);
    }

    pub(super) fn cold_dc_seed(
        &self,
        t: f64,
        guess: &[f64],
        terms: DcTerms,
    ) -> Result<Option<Vec<f64>>> {
        if !terms.cold_init {
            return Ok(None);
        }
        let hinted = self.core.needs_supply_seed
            || !self.core.nodeset.is_empty()
            || self.core.dc_voltage_rows.iter().any(|&i| guess[i] != 0.);
        if !hinted && self.core.diode_supplies.is_empty() {
            return Ok(None);
        }
        let mut seed = hinted.then(|| guess.to_vec());
        if let Some(x) = &mut seed {
            for &(node, value) in &self.core.nodeset {
                x[node.0] = value;
            }
        }
        // Establish grounded supplies before judging a drain-to-well drop.
        // A high latch node with an uninitialized PMOS bulk looks forward biased.
        for (law, index) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            let Some((rail, sign)) = circuit_components::grounded_rail(p, n) else {
                continue;
            };
            let mut bias = self.source_value(terms, index, t, false);
            if let Some(tr) = self.transitions.iter().find(|tr| tr.branch == law.row) {
                bias += terms.alpha * tr.value(t);
            }
            // A reverse-biased diode may sit directly on a high-voltage
            // supply. Avoid walking the known rail one volt at a time.
            if hinted || (bias.abs() > 1. && self.core.diode_supplies.binary_search(&index).is_ok())
            {
                seed.get_or_insert_with(|| guess.to_vec())[rail.0] = sign * bias;
            }
        }
        let Some(mut x) = seed else { return Ok(None) };
        // A limiter could otherwise turn an infinite supply into a finite hint.
        self.validate_dc_guess(&x, "cold")?;
        self.limit_dc_seed(&mut x);
        if self.core.has_behavioral_sources {
            self.seed_behavioral_controls(t, terms, &mut x);
        }
        Ok(Some(x))
    }

    // Settle discrete controls while the hints still hold. The released
    // solution of an open feedback loop can be in a different basin, and a
    // self-controlled switch may never change state after release.
    pub(super) fn seed_nodeset_switches(
        &mut self,
        t: f64,
        backend: &Backend,
        terms: DcTerms,
    ) -> Result<()> {
        if !terms.cold_init
            || self.core.nodeset.is_empty()
            || !self.has_discrete_switches()
            || self.nodeset_clamps().is_empty()
        {
            return Ok(());
        }
        let Some(mut seed) = self.cold_dc_seed(t, &self.core.init, terms)? else {
            return Ok(());
        };
        // A conflicting hint is optional. Only adopt a settled switch word,
        // never the clamped voltages or a partial sequence of transitions.
        let mut trial = self.clone();
        let stop = AtomicBool::new(false);
        for _ in 0..32 {
            let search = DcSearch::new(&trial, t, backend, terms, &stop);
            let Some(x) = search.nodeset_trial(&seed)? else {
                break;
            };
            if !trial.update_switches(&x) {
                self.switches = trial.switches;
                break;
            }
            seed = x;
        }
        Ok(())
    }

    pub(super) fn dc_op_with_terms(
        &self,
        t: f64,
        guess: &[f64],
        backend: &Backend,
        terms: DcTerms,
    ) -> Result<Vec<f64>> {
        self.dc_op_with_scratch(t, guess, backend, terms, None, &mut DcScratch::new())
    }

    pub(super) fn dc_op_with_scratch(
        &self,
        t: f64,
        guess: &[f64],
        backend: &Backend,
        terms: DcTerms,
        prev_bias: Option<f64>,
        scratch: &mut DcScratch,
    ) -> Result<Vec<f64>> {
        if !t.is_finite() {
            return Err(error(format!("non-finite DC time: t={t}")));
        }
        let origin = if terms.cold_init {
            "initial"
        } else {
            "warmstart"
        };
        self.validate_dc_guess(guess, origin)?;
        #[cfg(any(test, feature = "profiling-counters"))]
        let _profile = self.profile_dc();
        self.begin_dc_endpoint();
        let stop = AtomicBool::new(false);
        let warm = terms.swept.is_some() && !terms.cold_init && self.traits().nonlinear();
        let mut search = if warm {
            DcSearch::with_history(self, t, backend, terms, &stop, self.sweep_snapshot())
        } else {
            DcSearch::new(self, t, backend, terms, &stop)
        };
        let result = if terms.pending_charge_projection
            && self.charge_closure.as_ref().is_some_and(|p| p.coupled())
        {
            // Moving a gate after solving its channel would invalidate KCL.
            // Solve the physical charge rows and the external bias together.
            let result = search.ptc_stage(guess, true);
            search.resume()?;
            result
        } else if let Some(cache) = self.dcop_cache.as_ref().filter(|_| terms.cold_init) {
            cache.get_or_solve(self, t, terms, backend, || {
                self.dc_attempt(guess, &search, prev_bias, scratch, true)
            })
        } else {
            let result = self.dc_attempt(guess, &search, prev_bias, scratch, !warm);
            if warm && result.as_ref().is_err_and(|e| !is_fatal_osdi_error(e)) {
                // Only restart initialization and nodesets after exhausting the
                // warm portfolio. Never reset the accepted switch configuration.
                search.resume()?;
                search.terms.cold_init = true;
                self.dc_attempt(&self.core.init, &search, None, scratch, true)
            } else {
                result
            }
        };
        result.and_then(|root| {
            let root = match prev_bias {
                Some(start) if warm => search.track_sweep(guess, start, root)?,
                _ => root,
            };
            self.clear_dc_failure();
            // A physical .ic can be the final constraint even when a
            // closure plan exists. Only defer for a pending projection.
            if !terms.pending_charge_projection {
                self.audit_dc_endpoint(t, &root, terms, Some(scratch))?;
            }
            Ok(root)
        })
    }

    fn large_dc_recovery(&self) -> bool {
        // Built-in BSIM4 instances occupy batch lanes instead of OSDI layouts.
        self.core.init.len() >= LARGE_DC_ROWS
            || self.core.layouts.len().max(self.core.recipes.len()) + self.bsim4_terminal_count()
                >= 256
    }

    // The first Gmin search after a cold stall can borrow the direct LU.
    // Equal budgets at 1T alone must not qualify a small circuit.
    // Its clone is private to this attempt. Move the factor exclusively,
    // leaving counters in each workspace. Stage entry still checks every
    // coefficient and certifies the fresh pivot choices.
    fn transfer_dc_lu(&self, target: &Self, plan: &Backend) -> bool {
        if !self.large_dc_recovery()
            || self.sparse_lu_mode != crate::SparseLuMode::CrossStageRefactor
            || self.ordering_policy != crate::OrderingPolicy::AmdDefault
            || !Arc::ptr_eq(&self.core, &target.core)
        {
            return false;
        }
        let mut from = self.workspace.lock().unwrap();
        let mut to = target.workspace.lock().unwrap();
        if from.workers != to.workers
            || to.sparse.sparse[0].is_some()
            || from.sparse.sparse[0]
                .as_ref()
                .is_none_or(|lu| !lu.frozen_pattern || &lu.backend != plan)
        {
            return false;
        }
        from.sparse.flush_lu_updates();
        to.sparse.sparse[0] = from.sparse.sparse[0].take();
        true
    }

    fn dc_attempt(
        &self,
        guess: &[f64],
        search: &DcSearch<'_>,
        prev_bias: Option<f64>,
        scratch: &mut DcScratch,
        last_attempt: bool,
    ) -> Result<Vec<f64>> {
        let (t, backend, terms, stop) = (search.t, search.backend, search.terms, search.stop);
        let _scope = (search.workers > 1).then(|| search.solve_scope(None));
        let history = &search.history;
        let mut check_reference = |direct: &Result<Vec<f64>>| -> Result<()> {
            if let Some(names) = self.floating_dc_nodes(terms, &mut scratch.components) {
                self.native_restore(history)?;
                let mut message = format!("singular matrix: no DC path to ground at {names}");
                if let Err(AmsError::ProtocolViolation(detail)) = direct {
                    message.push_str(&format!("; {detail}"));
                }
                return Err(self.diagnose_dc_failure(t, terms, error(message)));
            }
            Ok(())
        };
        // Small dense nested sweeps use the block ordering below for
        // reproducible rounding. Single-axis sweeps always try full Newton.
        let nested_blocks = terms.swept2.is_some()
            && guess.len() <= DENSE_MAX
            && !matches!(backend, Backend::Sparse)
            && !self.traits().osdi
            && self.traits().nl_static
            && self.dc_blocks().is_ok_and(|blocks| blocks.len() > 1);
        if terms.swept.is_some() && !terms.cold_init && self.traits().nonlinear() && !nested_blocks
        {
            if let Some(x) = search.sweep_newton(guess, prev_bias)? {
                let direct = Ok(x);
                check_reference(&direct)?;
                return direct;
            }
        }
        let mut cold = self.cold_dc_seed(t, guess, terms)?;
        // Let internal nodes settle with the hinted voltages held. Only
        // the released solve below may supply the operating point. A hint
        // conflicting with an ideal source can make this trial singular.
        if terms.cold_init && self.traits().nonlinear() && !self.nodeset_clamps().is_empty() {
            let seed = cold.as_deref().unwrap_or(guess);
            if let Some(x) = search.nodeset_trial(seed)? {
                // Releasing a feedback node can require a large motion
                // of a linear output while its clamped load barely moves.
                // Try the free equations directly before merit backtracking
                // or an SCC restart can discard the selected branch.
                if self.core.controlled_sources != 0 {
                    let release = DcTerms {
                        watchdog: Watchdog::Disabled,
                        ..terms
                    };
                    if let Some(root) = search.try_newton(&x, release)? {
                        let direct = Ok(root);
                        check_reference(&direct)?;
                        return direct;
                    }
                    search.resume()?;
                }
                cold = Some(x);
            }
        }
        let guess = cold.as_deref().unwrap_or(guess);
        // A declined setup or correction leaves the original seed intact.
        // Explicit Sparse also retains the direct path for comparisons.
        if let Some(x) = search.amg_mesh(guess)? {
            let direct = Ok(x);
            check_reference(&direct)?;
            return direct;
        }
        // Even a single DC block can contain many independent resistor
        // nets once device pins are held on the Newton boundary.
        if let Some(mesh) = dc_local::Mesh::new(search, guess) {
            let direct = mesh.solve(search, guess);
            if direct.is_ok() {
                check_reference(&direct)?;
                return direct;
            }
            search.resume()?;
            if direct.as_ref().is_err_and(is_fatal_osdi_error) {
                return direct;
            }
        }
        // Only the first full-system attempt may hand off early to Gmin.
        // SCC retries, standalone Newton and continuation keep their budgets.
        let mut direct_terms = search.terms;
        if guess.len() >= LARGE_DC_ROWS
            && terms.cold_init
            && terms.clean()
            && !terms.can_cutback
            && matches!(terms.pass, DcPass::Standard)
            && matches!(terms.watchdog, Watchdog::Standard)
            && self.core.itl1 > COLD_WINDOW
            && self.traits().nonlinear()
            && !self.core.gmin_nodes.is_empty()
        {
            direct_terms.watchdog = Watchdog::ColdDirect;
        }
        let mut failures = DirectFailures::default();
        // On a reducible MNA pattern settle upstream SCCs before downstream loads.
        let mut seed = None;
        let mut direct_failure = None;
        let mut deferred_cold_scc = false;
        if self.traits().nl_static && self.dc_blocks().is_ok_and(|b| b.len() > 1) {
            // Preserve the full-system attempt on fragmented extractions:
            // changing the seed order here can select a different root.
            // A dominant feedback block also costs nearly a full solve
            // per iteration, with a fresh factorization and line search.
            let blocks = self.dc_blocks()?;
            let fragmented = guess.len() >= 2048 && blocks.len() > 64;
            if fragmented
                || (guess.len() >= 64 && blocks.iter().any(|b| b.len() >= guess.len() / 2))
            {
                let direct = search.direct_newton(guess, direct_terms, &mut failures);
                if direct.is_ok() {
                    check_reference(&direct)?;
                    return direct;
                }
                self.native_restore(history)?;
                if failures.fatal {
                    return direct;
                }
                direct_failure = direct.err();
            }
            // Every block iteration re-evaluates all OSDI devices. On large
            // fragmented decks, let homotopy run before the portfolio's SCC lane.
            if fragmented && self.traits().osdi {
                // Preserve block damping without restarting native initialization
                // during continuation or the final Newton polish.
                deferred_cold_scc = terms.cold_init;
            } else {
                match search.scc_into(BlockPass::Seed(guess), &mut scratch.block, terms.cold_init) {
                    Ok(()) => seed = Some(scratch.block.x.as_slice()),
                    Err(e) if is_fatal_osdi_error(&e) => {
                        self.native_restore(history)?;
                        return Err(e);
                    }
                    Err(_) => (),
                }
                self.native_restore(history)?;
            }
        }
        // The block seed remains untouched until the final SCC polish. Replay
        // it only if it was the input to the first full-system attempt.
        let seeded = seed.is_some();
        let direct_before_scc = direct_failure.is_some();
        let direct = match (seed, direct_failure) {
            (None, Some(failure)) => Err(failure),
            (Some(x), Some(_)) => search.direct_newton(x, search.terms, &mut failures),
            (seed, None) => {
                search.direct_newton(seed.unwrap_or(guess), direct_terms, &mut failures)
            }
        };
        if failures.fatal {
            self.native_restore(history)?;
            return direct;
        }
        check_reference(&direct)?;
        // A converged block seed already selected a basin.
        if seeded && direct.is_ok() {
            return direct;
        }
        if let Some(root) = search.bjt_feedback(guess, direct.as_deref().ok())? {
            return Ok(root);
        }
        let Err(mut cause) = direct else {
            return direct;
        };
        self.native_restore(history)?;
        if failures.retry_access {
            if let Some(root) = search.diode_access(seed.unwrap_or(guess))? {
                return Ok(root);
            }
        }
        if !self.traits().nonlinear() {
            return Err(self.diagnose_dc_failure(t, terms, cause));
        }
        let can_polish = seeded
            && terms.clean()
            && !self.traits().osdi
            && self.dc_blocks()?.len() == guess.len();
        // In a triangular MOS1 cascade, full Newton propagates an upstream
        // rounding correction through every gain. Check each scalar tangent
        // at its rounded inputs and verify the full clean residual before
        // perturbing the bias with homotopy. Keep the seed for stall replay.
        let scalar_mos1 = can_polish
            && !failures.stalled
            && !self.core.mos1_group.is_empty()
            && self.core.devices.len() == self.core.mos1_group.len()
            && self.core.controlled_sources == 0;
        // A negative SPICE resistor stamps a conductance without counting
        // as a controlled source. Even a single such row can be bistable.
        let early_polish = scalar_mos1 && self.monotone_mos1_blocks();
        if early_polish {
            // The final sweep recovery starts cold. A warm block seed can
            // round the first stage differently and move the last by volts.
            // Recreate that seed before polishing, keeping the ordinary
            // warm portfolio available if the cold blocks fail.
            let trial = if last_attempt {
                search.finish_blocks(BlockPass::Polish, &mut scratch.block)
            } else {
                let cold = DcTerms {
                    cold_init: true,
                    ..terms
                };
                let retry = DcSearch::new(self, t, backend, cold, stop);
                let initial = self.cold_dc_seed(t, &self.core.init, cold)?;
                let pass = BlockPass::Seed(initial.as_deref().unwrap_or(&self.core.init));
                retry
                    .scc_into(pass, &mut scratch.block, true)
                    .and_then(|()| retry.finish_blocks(BlockPass::Polish, &mut scratch.block))
            };
            if let Ok(root) = trial {
                return Ok(root);
            }
        } else if scalar_mos1 && !last_attempt {
            // A warm seed may already solve every block on its selected
            // branch. Verify it in place without taking any Newton steps.
            if let Ok(root) = search.finish_blocks(BlockPass::Verify, &mut scratch.block) {
                return Ok(root);
            }
        }
        // A grounded Gmin ladder can erase the state selected by a clock
        // pulse. First hold the sources at their final values and let the
        // transient charge relax. Verify the clean DC equations on release.
        if search.continuing_transient() {
            for stage in [3, 1] {
                let trial = match stage {
                    3 => self.record_stage("pta", || {
                        let seed = search.pta(guess, 1e-10)?;
                        search.newton(&seed, terms)
                    }),
                    // Weakly conducting internal nodes may still need
                    // regularization. Start at the release end of the
                    // ladder to avoid overwhelming the latch feedback.
                    _ => self.record_stage("gmin", || {
                        DcSearch::with_history(self, t, backend, terms, stop, history.clone())
                            .gmin(guess, GMIN_RELEASE)
                    }),
                };
                search.resume()?;
                match trial {
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Ok(root) if self.dc_balanced(t, &root, terms)? => {
                        self.workspace.lock().unwrap().dc_stats.stage = stage;
                        return Ok(root);
                    }
                    _ => search.resume()?,
                }
            }
        }
        let cold_sweep = terms.cold_init && terms.swept.is_some() && self.traits().osdi;
        let terms = DcTerms {
            cold_init: false,
            ..terms
        };
        // The first native sweep point has no preceding bias. Try a short
        // shunt ladder in the caller's arenas before cloning models.
        if cold_sweep {
            let warm = self.record_stage("warm_start", || search.warm_start(guess, terms));
            if let Ok(root) = warm {
                self.workspace.lock().unwrap().dc_stats.stage = 1;
                return Ok(root);
            }
            self.native_restore(history)?;
            if warm.as_ref().is_err_and(is_fatal_osdi_error) {
                return warm;
            }
        }
        let (outer_lanes, inner_workers) = search.recovery_workers();
        let plan = backend.limited_workers(inner_workers);
        let run = |worker: &Circuit,
                   index: usize,
                   stop: &AtomicBool,
                   start: Instant,
                   terms,
                   trace: Option<&FailureCapture>| {
            let before = worker.doctor.as_ref().map(|_| worker.dc_stats().iterations);
            let mut search = DcSearch::new(worker, t, &plan, terms, stop);
            let _scope = (search.workers > 1).then(|| search.solve_scope(None));
            let stage = index % 5 + 1;
            search.trace = trace.map(|log| (stage, log.clone()));
            let root = search.lane(guess, index, deferred_cold_scc);
            if let (Some((_, capture)), Err(reason)) = (&search.trace, &root) {
                capture.record(
                    worker,
                    stage,
                    terms,
                    DcOutcome::GenerationFail(reason.to_string()),
                );
            }
            let elapsed = start.elapsed();
            if let Some(before) = before {
                let attempt = RecoveryAttempt {
                    stage: ["gmin", "sources", "pta", "arclength", "scc"][index % 5],
                    lane: Some(index),
                    seed_variant: index / 5,
                    reached: search.reached,
                    iterations: worker.dc_stats().iterations.saturating_sub(before),
                    success: root.is_ok(),
                    worst: worker.failed_rows().into_iter().next(),
                };
                self.doctor
                    .as_ref()
                    .unwrap()
                    .lock()
                    .unwrap()
                    .pending
                    .insert(index, attempt);
            }
            let mut w = self.workspace.lock().unwrap();
            let stats = &mut w.dc_stats.candidates[index];
            stats.attempts += 1;
            stats.elapsed += elapsed;
            stats.bordered_pivots += search.bordered_pivots;
            root.map(|x| (x, search.steps))
        };
        let result = (|| {
            // On large cold MOS systems a deficient tangent or a floating
            // charge constraint can defeat all four seeds of every static
            // continuation. Try the moving C/h regularization once, before
            // cloning and replaying the portfolio. Preserve explicit basin
            // selection and the ordinary order for warm starts and sweeps.
            let cold = last_attempt
                && search.terms.cold_init
                && (terms.clean() || self.charge_closure.is_some())
                && terms.swept.is_none()
                && terms.swept2.is_none()
                && matches!(terms.pass, DcPass::Standard);
            let rank_failure =
                |e: &AmsError| matches!(e, AmsError::ProtocolViolation(s) if dc_rank_failure(s));
            let builtin_bsim4 = !self.core.bsim4_batches.is_empty();
            let large = self.large_dc_recovery();
            let early_ptc = cold
                && large
                && (rank_failure(&cause) || terms.physical_ic_count.is_some())
                && !self.latch_scc
                && self.nodeset_clamps().is_empty()
                && (builtin_bsim4
                    || (self.traits().osdi
                        && self
                            .core
                            .recipes
                            .iter()
                            .any(|(r, _)| dc_root::native_mos(&r.model))));
            let mut ptc_failure = String::new();
            if early_ptc {
                // A failed backward-error check after factorization need
                // not imply a missing DC equation. At a cold zero seed a
                // stiff contact can also defeat the first limiter-only
                // tangent. Establish the shunted bias with the merit search,
                // then let the native limiters follow the release. Keep
                // the usual order for other rank errors and explicit seeds.
                if terms.clean()
                    && terms.physical_ic_count.is_none()
                    && guess.len() >= LARGE_DC_ROWS
                    && self.core.nodeset.is_empty()
                    && self.core.ic_nodes.is_empty()
                    && guess.iter().all(|&x| x == 0.)
                    && matches!(&cause, AmsError::ProtocolViolation(s)
                        if s.starts_with("singular or inaccurate linear solve"))
                {
                    let mut path =
                        DcSearch::with_history(self, t, backend, terms, stop, history.clone());
                    let trial = self.record_stage("gmin", || path.gmin_with_damped_anchor(guess));
                    search.resume()?;
                    match trial {
                        Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                        Ok((root, split_pairs))
                            if matches!(self.dc_balanced(t, &root, terms), Ok(true))
                                && self
                                    .accept_dc_root(t, &root, terms)
                                    .is_ok_and(|r| r.open == 0 && !r.index_two) =>
                        {
                            if split_pairs > 0 {
                                let plural = if split_pairs == 1 { "" } else { "s" };
                                let _ = writeln!(
                                    std::io::stderr(),
                                    "warning: DC assigned a state to {split_pairs} bistable pair{plural}. Use .ic or .nodeset to choose the state."
                                );
                            }
                            let mut w = self.workspace.lock().unwrap();
                            w.dc_stats.steps = path.steps;
                            w.dc_stats.stage = 1;
                            w.dc_stats.split_pairs = split_pairs;
                            return Ok(root);
                        }
                        _ => (),
                    }
                }
                if let Some(root) = search.try_ptc(guess, true, &mut ptc_failure)? {
                    return Ok(root);
                }
            }
            let mut next = 0;
            let mut gmin_failures = String::new();
            let mut series_gmin = terms.clean() && self.use_series_gmin();
            while next < LANES {
                let terms = DcTerms {
                    series_gmin,
                    ..terms
                };
                // Give the endpoint-shunted solve one pass before launching
                // speculative whole-network continuations on long RC runs.
                let count = if series_gmin {
                    1
                } else {
                    outer_lanes.min(LANES - next)
                };
                let stops = [const { AtomicBool::new(false) }; LANES];
                // Scope evidence to this batch. Cancelled lanes drop their
                // private attempts before the same index can be restarted.
                let traces = self.forensics.as_ref().map(|_| {
                    (0..count)
                        .map(|_| FailureCapture::default())
                        .collect::<Vec<_>>()
                });
                let trace = |offset: usize| traces.as_ref().map(|logs| &logs[offset]);
                let mut candidates = vec![None; count];
                crate::linear::parallel(&mut candidates, count, 1, |offset, slot| {
                    if !stops[offset].load(Ordering::Relaxed) {
                        let start = Instant::now();
                        let result = self.worker_clone().and_then(|mut worker| {
                            if self.doctor.is_some() {
                                worker.enable_convergence_trace();
                            }
                            worker.set_osdi_workers(inner_workers);
                            let index = next + offset;
                            let borrowed = failures.stalled
                                && index == 0
                                && self.transfer_dc_lu(&worker, &plan);
                            let result =
                                run(&worker, index, &stops[offset], start, terms, trace(offset));
                            if borrowed {
                                worker.transfer_dc_lu(self, &plan);
                            }
                            result.map(|(root, steps)| {
                                let w = worker.workspace.lock().unwrap();
                                let (factors, refactors) = w.lu_calls;
                                let calls = (factors, refactors, w.other_factorizations);
                                (root, steps, w.dc_stats.iterations, calls)
                            })
                        });
                        if result.is_ok() || result.as_ref().is_err_and(is_fatal_osdi_error) {
                            for stop in &stops[offset + 1..count] {
                                stop.store(true, Ordering::Relaxed);
                            }
                        }
                        *slot = Some(result);
                    }
                    Ok(())
                })?;
                // Verification can use the caller's full budget once lanes join.
                // If a provisional root fails verification, resume at the first
                // cancelled lane with the original priority and native history.
                for (offset, candidate) in candidates.into_iter().enumerate() {
                    if stops[offset].load(Ordering::Relaxed) {
                        break;
                    }
                    let index = next;
                    next += 1;
                    let result = candidate.unwrap();
                    let generated = result.is_ok();
                    // A direct replay can replace the original cause. Keep
                    // the Gmin detail separately until recovery is exhausted.
                    if let (0, Err(AmsError::ProtocolViolation(detail))) = (index, &result) {
                        gmin_failures.push_str(&format!("; Gmin stepping: {detail}"));
                    }
                    // Native images belong to their creating arena. Verify against
                    // the caller's history and replay there if the clone misses a root.
                    self.native_restore(history)?;
                    let candidate = match result {
                        Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                        Ok((root, steps, iters, calls)) if self.dc_balanced(t, &root, terms)? => {
                            Some((root, steps, iters, calls))
                        }
                        _ if self.stateful() => {
                            self.native_restore(history)?;
                            match run(self, index, stop, Instant::now(), terms, trace(offset)) {
                                Ok((root, steps)) => {
                                    self.native_restore(history)?;
                                    self.dc_balanced(t, &root, terms)?.then_some((
                                        root,
                                        steps,
                                        0,
                                        (0, 0, 0),
                                    ))
                                }
                                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                                Err(_) => None,
                            }
                        }
                        _ => None,
                    };
                    if let (Some(capture), Some(log)) = (&self.forensics, trace(offset)) {
                        capture.append(log);
                        if candidate.is_none() && generated {
                            capture.record(self, index % 5 + 1, terms, DcOutcome::PhysicalResidual);
                        }
                    }
                    if let Some(trace) = &self.doctor {
                        let mut trace = trace.lock().unwrap();
                        if let Some(mut item) = trace.pending.remove(&index) {
                            item.success = candidate.is_some();
                            trace.attempts.push(item);
                        }
                    }
                    if let Some((root, steps, iterations, (factors, refactors, other))) = candidate
                    {
                        let mut w = self.workspace.lock().unwrap();
                        w.dc_stats.steps = steps;
                        w.dc_stats.stage = index % 5 + 1;
                        w.dc_stats.portfolio_index = Some(index);
                        w.dc_stats.iterations += iterations;
                        // Only import the verified winner. A replay in the
                        // caller's workspace has already counted its work.
                        w.lu_calls.0 += factors;
                        w.lu_calls.1 += refactors;
                        w.other_factorizations += other;
                        return Ok(root);
                    }
                    // A plateau can end just beyond the observation window.
                    // If full Gmin misses, replay from the original seed and
                    // native history with the ordinary ITL1 before other lanes.
                    if failures.stalled && index == 0 && !series_gmin {
                        let last = if seeded {
                            scratch.block.x.as_slice()
                        } else {
                            guess
                        };
                        let initial = if direct_before_scc { guess } else { last };
                        let failed_access = failures.retry_access.then_some(last);
                        if let Some(root) =
                            search.replay_direct(initial, &mut cause, failed_access)?
                        {
                            return Ok(root);
                        }
                    }
                }
                if series_gmin {
                    // On a miss (including failed verification), retry from
                    // the original seed with the full set of shunts.
                    series_gmin = false;
                    next = 0;
                }
            }
            // A warm sweep still has a cold restart. Only after that
            // portfolio also fails may a zero-source ramp choose a root.
            if last_attempt {
                match self.record_stage("nested", || self.nested_dc(t, backend, terms, history)) {
                    Ok(root) => return Ok(root),
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => (), // Preserve the original portfolio diagnostic.
                }
                if self.latch_scc {
                    search.resume()?;
                    let result = self.record_stage("latch_scc", || search.latch_scc(guess));
                    search.resume()?;
                    match result {
                        Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                        Ok(root) if self.dc_balanced(t, &root, terms)? => {
                            let mut w = self.workspace.lock().unwrap();
                            w.dc_stats.stage = 8;
                            w.dc_stats.portfolio_index = None;
                            return Ok(root);
                        }
                        _ => (),
                    }
                }
            }
            // Keep the portfolio's root preference. For a potentially bistable
            // MOS1 cascade, exhaust the warm seed before restarting cold.
            if can_polish && !early_polish && (last_attempt || scalar_mos1) {
                if let Ok(root) = search.finish_blocks(BlockPass::Polish, &mut scratch.block) {
                    return Ok(root);
                }
            }
            if last_attempt {
                // A failed cold attempt is independent of the portfolio
                // seeds. Keep its diagnostic without spending a second budget.
                let automatic = cold
                    && (self.traits().osdi
                        || (large && builtin_bsim4)
                        || (rank_failure(&cause)
                            && (!self.core.mos1_group.is_empty() || builtin_bsim4)));
                if !early_ptc && (self.implicit_ptc || automatic) {
                    if let Some(root) = search.try_ptc(guess, automatic, &mut ptc_failure)? {
                        return Ok(root);
                    }
                }
                // Keep the original root and rounding of every successful
                // portfolio lane. Only a failed clean solve needs a second
                // merit test for the built-in BSIM4 access resistors.
                if terms.clean() && !self.traits().osdi && builtin_bsim4 {
                    let retry = DcTerms {
                        watchdog: Watchdog::AccessKcl,
                        ..search.terms
                    };
                    if let Ok(root) =
                        self.record_stage("bsim4_access", || search.newton(guess, retry))
                    {
                        if self.dc_balanced(t, &root, terms)? {
                            return Ok(root);
                        }
                    }
                }
                gmin_failures.push_str(&ptc_failure);
            }
            if let AmsError::ProtocolViolation(message) = &mut cause {
                message.insert_str(
                    0,
                    "DC portfolio exhausted without a clean operating point; direct Newton: ",
                );
                message.push_str(&gmin_failures);
            }
            Err(cause)
        })();
        if result.is_err() {
            self.native_restore(history)?;
        }
        result.map_err(|e| self.diagnose_dc_failure(t, terms, e))
    }
}

// Positive diagonal conductances and positive determinant give
// restoring common and differential modes for a two-node RC latch.
fn stable_pair(j: &Matrix, i: usize, k: usize) -> bool {
    let (a, b) = (j.get(i, i), j.get(k, k));
    a > 0. && b > 0. && a * b > j.get(i, k) * j.get(k, i)
}

struct DcSearch<'a> {
    circuit: &'a Circuit,
    t: f64,
    backend: &'a Backend,
    terms: DcTerms,
    // Continuation evaluations all start from the same native callback history.
    history: Option<NativeImage>,
    stop: &'a AtomicBool,
    workers: usize,
    #[cfg(test)]
    linear_probe: Option<Arc<std::sync::OnceLock<(usize, usize)>>>,
    steps: DcSteps,
    reached: Option<f64>,
    trace: Option<(usize, FailureCapture)>,
    bordered_pivots: usize,
}

// Fix each grounded supply and recover its branch current from rail KCL.
// Inside the free block, order the large resistive component before any
// local loads. Only the resulting grid operator is submitted to PCG.
struct GroundedMesh {
    // Original row -> free row, or usize::MAX for an eliminated unknown.
    local: Vec<usize>,
    rows: Vec<usize>,
    grid: usize,
    shunts: Vec<usize>,
    // Rail voltage, source current, polarity.
    rails: Vec<(usize, usize, f64)>,
}

impl GroundedMesh {
    fn new(search: &DcSearch<'_>, x: &mut [f64]) -> Option<Self> {
        let c = search.circuit;
        let core = &c.core;
        let mut local = vec![0; x.len()];
        let mut rails = Vec::with_capacity(core.kvl.len());
        for (law, index) in c.startup_voltage_sources() {
            let (_, _, p, q, _) = core.linear_branches[law.voltage_term];
            let (rail, sign) = circuit_components::grounded_rail(p, q)?;
            if core.current_rows[rail.0] || local[rail.0] == usize::MAX {
                return None;
            }
            local[rail.0] = usize::MAX;
            local[law.row.0] = usize::MAX;
            x[rail.0] = sign * c.source_value(search.terms, index, search.t, false);
            rails.push((rail.0, law.row.0, sign));
        }
        if rails.len() != core.kvl.len() || !crate::linear::all_finite(x) {
            return None;
        }
        let mut rows = Vec::with_capacity(x.len() - 2 * rails.len());
        for (i, k) in local.iter_mut().enumerate() {
            if *k != usize::MAX {
                *k = rows.len();
                rows.push(i);
            }
        }
        // On a single-supply IR grid solve for the drops. Starting at the
        // rail keeps large contact conductances out of the forcing scale.
        if let &[(rail, _, _)] = rails.as_slice() {
            if !core.traits.nl_static
                && core
                    .resistors
                    .iter()
                    .all(|&(p, q, _)| p != GROUND && q != GROUND)
            {
                for &i in &rows {
                    x[i] = x[rail];
                }
            }
        }
        let grid = if core.traits.nl_static {
            dc_local::grid_order(core, &mut local, &mut rows)?
        } else {
            rows.len()
        };
        let mut shunts = Vec::new();
        if grid < rows.len() {
            let mut active = vec![false; x.len()];
            dc_local::mark_pins(core, &mut active);
            for &Node(i) in &core.gmin_nodes {
                if active[i] && local[i] != usize::MAX && !c.is_charge_row(i) {
                    shunts.push(i);
                }
            }
        }
        Some(Self {
            local,
            rows,
            grid,
            shunts,
            rails,
        })
    }

    fn tangent(&self, full: &Matrix, shift: f64) -> Option<dc_local::GridTangent> {
        let _factor = crate::profiling::Stage::Factor.enter();
        let mut a = Matrix::new(self.rows.len());
        for (k, &i) in self.rows.iter().enumerate() {
            // Drop the structural zeros of open capacitors.
            a.gather_block_row(k, full.row(i), &self.local);
        }
        if shift != 0. {
            for &i in &self.shunts {
                let k = self.local[i];
                a.add(k, k, shift);
            }
        }
        dc_local::GridTangent::new(a, self.grid)
    }

    fn correction(&self, w: &mut Workspace, step: &mut [f64], shift: f64) -> Option<()> {
        let tangent = self.tangent(&w.matrix, shift)?;
        let r = &w.newton_scratch.flow.r;
        let rhs: Vec<_> = self.rows.iter().map(|&i| r[i]).collect();
        let (grid, loads) = rhs.split_at(self.grid);
        let delta = tangent.solve(grid, loads, w.workers)?;
        let _solve = crate::profiling::Stage::Solve.enter();
        // J dx = F. Rail voltage corrections vanish, and the remaining
        // rail KCL equations determine the source current corrections.
        step.fill(0.);
        for (&i, d) in self.rows.iter().zip(delta) {
            step[i] = d;
        }
        for &(rail, branch, sign) in &self.rails {
            let row = w.matrix.row(rail).iter().copied();
            step[branch] = sign * crate::linear::compensated_row(row, step, r[rail]).0;
        }
        // The PCG certificate covers only the Schur complement.
        (loads.is_empty() || dc_local::check_expansion(w, step, shift, self.shunts.iter().copied()))
            .then_some(())
    }
}

impl<'a> DcSearch<'a> {
    fn new(
        circuit: &'a Circuit,
        t: f64,
        backend: &'a Backend,
        terms: DcTerms,
        stop: &'a AtomicBool,
    ) -> Self {
        Self::with_history(circuit, t, backend, terms, stop, circuit.native_snapshot())
    }

    fn with_history(
        circuit: &'a Circuit,
        t: f64,
        backend: &'a Backend,
        terms: DcTerms,
        stop: &'a AtomicBool,
        history: Option<NativeImage>,
    ) -> Self {
        let workers = circuit.workspace.lock().unwrap().workers;
        Self {
            circuit,
            t,
            backend,
            terms,
            history,
            stop,
            workers,
            #[cfg(test)]
            linear_probe: None,
            steps: DcSteps::default(),
            reached: None,
            trace: None,
            bordered_pivots: 0,
        }
    }

    // Large factors and native batches use the whole budget in priority
    // order. This also keeps the first Gmin clone eligible for the direct LU.
    fn recovery_workers(&self) -> (usize, usize) {
        let core = &self.circuit.core;
        // Worker clones share external DeviceEval instances. Unless the law
        // declares itself memoryless, speculative lanes can change another
        // lane's limiter history. Keep the parallel budget inside each solve.
        if self.workers == 1
            || self.circuit.large_dc_recovery()
            || core
                .external_devices
                .iter()
                .any(|&i| core.devices[i].0.checkpoint_fingerprint().is_none())
        {
            (1, self.workers)
        } else {
            let lanes = if core.layouts.is_empty() && core.recipes.is_empty() {
                LANES
            } else {
                4
            };
            (self.workers.min(lanes), 1)
        }
    }

    fn lane(&mut self, guess: &[f64], index: usize, deferred_cold_scc: bool) -> Result<Vec<f64>> {
        let variant = index / 5;
        let mut seed = guess.to_vec();
        for (k, &i) in self.circuit.core.dc_voltage_rows.iter().enumerate() {
            seed[i] = match variant {
                0 => seed[i],
                1 => 0.,
                2 => {
                    if k % 2 == 0 {
                        0.25
                    } else {
                        -0.25
                    }
                }
                _ => {
                    if k % 2 == 0 {
                        -0.25
                    } else {
                        0.25
                    }
                }
            };
        }
        let x = match index % 5 {
            0 => return self.gmin(&seed, [1e-3, 1e-2, 1e-4, 1e-1][variant]),
            1 => {
                let step = 0.125 / (variant + 1) as f64;
                let ramp = self
                    .sources(&seed, step, 0.)
                    .and_then(|x| self.newton(&x, self.terms));
                if variant == 0 || ramp.is_ok() || ramp.as_ref().is_err_and(is_fatal_osdi_error) {
                    return ramp;
                }
                // Cutoff devices can leave floating nodes with the sources off.
                // If the ramp or its clean polish failed, later lanes retry
                // under a temporary shunt and release it at full bias.
                let g = [0., 1e-3, 1e-4, 1e-5][variant];
                let x = self.sources(&seed, step, g)?;
                return self.reduce_gmin(x, g, self.terms);
            }
            2 => self.pta(&seed, [1e-9, 1e-10, 1e-8, 1e-7][variant])?,
            3 => return self.arclength(&seed, 0.125 / (variant + 1) as f64, |_| ()),
            _ => self.scc(&seed, variant == 0 && deferred_cold_scc)?,
        };
        self.newton(&x, self.terms)
    }

    fn resume(&self) -> Result<()> {
        check_stop(self.stop)?;
        self.circuit.native_restore(&self.history)
    }

    // At cutoff the RS stamp can dwarf both junction conductances on a
    // shared terminal. Sum the terminal and private KCLs for the correction,
    // retaining the private equation for the drop. Use physical currents
    // throughout, since even the rounded diagonal can perturb the weak mode.
    #[cold]
    fn diode_access(&self, seed: &[f64]) -> Result<Option<Vec<f64>>> {
        let c = self.circuit;
        let mut x = seed.to_vec();
        let mut w = c.workspace.lock().unwrap();
        w.mode = DC_MODE;
        for _ in 0..c.core.itl1 {
            check_stop(self.stop)?;
            w.stamp(c, self.t, &x, Equation::Dc(self.terms));
            if let Some(e) = w.native_error.take() {
                if is_fatal_osdi_error(&e) {
                    return Err(e);
                }
                break;
            }
            if w.limited {
                break;
            }
            let balanced = c.dc_converged(self.t, &x, self.terms, &mut w, ResidualCheck::Standard);
            let pairs = c.diode_contacts().map(|(i, j)| (j, i));
            let Some((mut trial, _)) =
                solve_access_kcl(&w.matrix, &w.newton_scratch.flow.r, pairs, self.backend)
            else {
                break;
            };
            w.dc_stats.iterations += 1;
            for (d, &v) in trial.iter_mut().zip(&x) {
                *d = corrected(v, *d);
            }
            if !crate::linear::all_finite(&trial) {
                break;
            }
            if balanced && c.small_update(&x, &trial) {
                return Ok(Some(x));
            }
            let alpha = c.newton_damping(&x, &trial, &mut w, false);
            if alpha != 1. {
                for (v, &old) in trial.iter_mut().zip(&x) {
                    *v = old + alpha * (*v - old);
                }
            }
            x = trial;
        }
        // An unsuccessful unlimited stamp must not seed the next recovery
        // lane with the trial's native device state.
        drop(w);
        self.resume()?;
        Ok(None)
    }

    // Only cold, multiply connected meshes with replayable DC loads.
    // Leave ladders, sweeps and explicitly selected solvers on their paths.
    fn amg_mesh(&self, guess: &[f64]) -> Result<Option<Vec<f64>>> {
        let c = self.circuit;
        let core = &c.core;
        let n = guess.len();
        let terms = self.terms;
        if !dc_local::eligible_amg(self, guess)
            // A controlled source can sense an eliminated branch current.
            || (core.controlled_sources != 0 && !core.kvl.is_empty())
        {
            return Ok(None);
        }

        let mut x = guess.to_vec();
        let Some(mesh) = GroundedMesh::new(self, &mut x) else {
            return Ok(None);
        };
        let mut trial = vec![0.; n];
        let mut small = false;
        let mut damping = 1e-3;
        let limit = core.itl1.min(24);
        for iter in 0..=limit {
            self.resume()?;
            let mut w = c.workspace.lock().unwrap();
            w.mode = DC_MODE;
            w.stamp(c, self.t, &x, Equation::Dc(terms));
            if let Some(e) = w.native_error.take() {
                if is_fatal_osdi_error(&e) {
                    drop(w);
                    self.resume()?;
                    return Err(e);
                }
                break;
            }
            if w.limited || w.jacobian_corrected {
                break;
            }
            let balanced = c.dc_converged(self.t, &x, terms, &mut w, ResidualCheck::Strict);
            if iter > 0 && balanced && dc_local::mesh_residual(c, &w.newton_scratch.flow) {
                let accepted = if core.traits.nl_static {
                    // A zero residual alone cannot rule out a singular endpoint.
                    small
                        && mesh
                            .tangent(&w.matrix, 0.)
                            .is_some_and(dc_local::GridTangent::certified)
                } else {
                    let (eta, relative) = w.matrix.ldl_residual(&x, &w.rhs, self.workers);
                    eta <= crate::linear::BACKWARD_LIMIT
                        && relative <= crate::linear::RELATIVE_LIMIT
                };
                if accepted {
                    w.dc_stats.iterations += iter;
                    return Ok(Some(x));
                }
            }
            if iter == limit {
                break;
            }
            // At zero bias both sides of a CMOS gate may be off. A
            // temporary diagonal on device voltages can supply a seed.
            // Always retry the original tangent and require a clean step.
            let clean = mesh.correction(&mut w, &mut trial, 0.).is_some();
            if !clean {
                if balanced
                    || damping < 1e-8
                    || mesh.shunts.is_empty()
                    || mesh.correction(&mut w, &mut trial, damping).is_none()
                {
                    break;
                }
                damping *= 0.1;
            }
            for (v, &old) in trial.iter_mut().zip(&x) {
                *v = corrected(old, *v);
            }
            if !crate::linear::all_finite(&trial) {
                break;
            }
            let alpha = c
                .newton_damping(&x, &trial, &mut w, true)
                .min(1. / c.excursion_by(|i| trial[i] - x[i]).max(1.));
            if w.limited || (!balanced && x == trial) {
                break;
            }
            small = clean
                && alpha == 1.
                && c.small_update(&x, &trial)
                && mesh.rails.iter().all(|&(_, i, _)| {
                    (x[i] - trial[i]).abs() <= c.current_tolerance() + 1e-10 * trial[i].abs()
                });
            if alpha != 1. {
                for (v, &old) in trial.iter_mut().zip(&x) {
                    *v = old + alpha * (*v - old);
                }
            }
            std::mem::swap(&mut x, &mut trial);
        }
        // A failed solve must not supply a seed or limiter state to LU.
        self.resume()?;
        Ok(None)
    }

    fn solve_scope(&self, trial: Option<GminTrial>) -> impl Drop {
        struct Restore(Option<DcSolve>);
        impl Drop for Restore {
            fn drop(&mut self) {
                DC_SOLVE.set(self.0.take());
            }
        }
        Restore(DC_SOLVE.replace(Some(DcSolve {
            matrix: std::ptr::from_ref(&self.circuit.workspace.lock().unwrap().matrix),
            workers: self.workers,
            trial,
            #[cfg(test)]
            linear_probe: self.linear_probe.clone(),
        })))
    }

    // Only a temporary shunt above the requested bias can use raw Newton
    // corrections. Endpoints, releases and unshunted source ramps stay checked.
    fn with_gmin_trials<T>(
        &self,
        x: &[f64],
        terms: DcTerms,
        solve: impl Fn() -> Result<T>,
    ) -> Result<T> {
        let c = self.circuit;
        if !terms.g.is_finite()
            || terms.g <= self.terms.g
            || terms.g <= 0.
            || !matches!(terms.pass, DcPass::Standard)
            || !c.traits().nonlinear()
            || !c.drivers.is_empty()
        {
            return solve();
        }
        let restore = self.solve_scope(Some(GminTrial {
            core: c.core.clone(),
            iter: 0,
            residual: f64::INFINITY,
            state_bound: crate::sparse_lu::max_abs(0., x.iter().copied()),
        }));
        let result = solve();
        let pending = DC_SOLVE.with_borrow(|slot| {
            slot.as_ref()
                .and_then(|s| s.trial.as_ref())
                .is_some_and(|t| t.iter != 0)
        });
        drop(restore);
        // A line search or stamp may fail before another solve. Restore
        // the original native history and retry strictly before cutback.
        if pending && !result.as_ref().is_err_and(is_fatal_osdi_error) {
            return solve();
        }
        result
    }

    fn trace_shunt(&self, terms: DcTerms) {
        if let Some((stage, capture)) = &self.trace {
            capture.record(self.circuit, *stage, terms, DcOutcome::Continuation);
        }
    }

    fn newton(&self, x: &[f64], terms: DcTerms) -> Result<Vec<f64>> {
        self.trace_shunt(terms);
        let solve = || {
            self.resume()?;
            self.circuit
                .dc_newton(self.t, x, self.backend, terms, self.stop)
        };
        // A weak anchor at release can already require refinement.
        if terms.g > GMIN_RELEASE {
            self.with_gmin_trials(x, terms, solve)
        } else {
            solve()
        }
    }

    fn direct_newton(
        &self,
        seed: &[f64],
        terms: DcTerms,
        failures: &mut DirectFailures,
    ) -> Result<Vec<f64>> {
        let c = self.circuit;
        if let Some(capture) = &c.forensics {
            // Stage 0 is direct Newton. Exclude warm probes and nodeset trials.
            capture.begin_dc(Some(0));
        }
        let mut result = if c.doctor.is_some() {
            c.dc_newton_traced(self.t, seed, self.backend, terms, self.stop)
                .map_err(|(failure, iterate)| {
                    c.record_direct_failure(self.t, iterate, terms);
                    failure.cause
                })
        } else {
            c.dc_newton(self.t, seed, self.backend, terms, self.stop)
        };
        if let Err(cause) = &mut result {
            if let Some(capture) = &c.forensics {
                capture.direct_failure();
                capture.record(c, 0, terms, DcOutcome::GenerationFail(cause.to_string()));
            }
            // Inspect the failed tangent before an SCC or access retry replaces it.
            failures.stalled |= matches!(cause, AmsError::ProtocolViolation(s) if s == COLD_STALL);
            failures.fatal = is_fatal_osdi_error(cause);
            failures.retry_access |= c.needs_diode_access(cause);
            c.describe_dc_tangent(cause);
        }
        result
    }

    fn replay_direct(
        &self,
        seed: &[f64],
        cause: &mut AmsError,
        failed_access: Option<&[f64]>,
    ) -> Result<Option<Vec<f64>>> {
        self.resume()?;
        let mut failures = DirectFailures::default();
        match self.direct_newton(seed, self.terms, &mut failures) {
            Ok(root) => Ok(Some(root)),
            Err(e) => {
                // Roll back before another lane can capture the replay's limiter state.
                self.circuit.native_restore(&self.history)?;
                if failures.fatal {
                    return Err(e);
                }
                *cause = e;
                if failures.retry_access
                    && !failed_access.is_some_and(|x| crate::sparse_lu::same_stamp(x, seed))
                {
                    self.diode_access(seed)
                } else {
                    Ok(None)
                }
            }
        }
    }

    // A sweep probe is speculative. Evaluate the unlimited Jacobian
    // at its own source coordinate without committing limiter history.
    fn sweep_tangent(&self, x: &[f64], terms: DcTerms) -> Result<Matrix> {
        let c = self.circuit;
        let image = c.sweep_snapshot();
        self.resume()?;
        let result = {
            let mut w = c.workspace.lock().unwrap();
            w.mode = DC_MODE;
            w.stamp(c, self.t, x, Equation::Dc(terms));
            match w.native_error.take() {
                Some(e) => Err(e),
                None => Ok(w.matrix.clone()),
            }
        };
        c.native_restore(&image)?;
        result
    }

    // A recovery lane solves the whole system and can reset other
    // feedback loops at a fold. The matched DC blocks exclude prescribed
    // rails even when several stages share their input and supply.
    fn track_sweep(&self, old: &[f64], start: f64, mut root: Vec<f64>) -> Result<Vec<f64>> {
        let c = self.circuit;
        let (source, target) = self.terms.swept.unwrap();
        let Ok(blocks) = c.dc_blocks() else {
            return Ok(root);
        };
        if start == target || c.can_predict_dc() {
            return Ok(root);
        }
        let probe = DcTerms {
            cold_init: false,
            ..self.terms.sweep_probe()
        };
        let previous = DcTerms {
            swept: Some((source, start)),
            ..probe
        };
        let mut local = Vec::new();
        let mut tangents = None;
        for block in blocks {
            if block.len() < 2 {
                continue;
            }
            let distance = |x: &[f64]| {
                block
                    .iter()
                    .filter(|&&(_, j)| c.core.is_dc_voltage_row(j))
                    .map(|&(_, j)| (x[j] - old[j]).abs())
                    .fold(0., f64::max)
            };
            let jump = distance(&root);
            if jump <= c.core.tolerances[2] {
                continue;
            }
            local.resize(old.len(), usize::MAX);
            // Use identical matched permutations at both biases. Two
            // reversing blocks could cancel in the global determinant.
            let orientation = |matrix: &Matrix, local: &mut [usize]| {
                for (k, &(_, j)) in block.iter().enumerate() {
                    local[j] = k;
                }
                let mut a = Matrix::new(block.len());
                for (k, &(i, _)) in block.iter().enumerate() {
                    a.gather_block_row(k, matrix.row(i), local);
                }
                for &(_, j) in block {
                    local[j] = usize::MAX;
                }
                crate::sparse_lu::determinant_sign(&a).unwrap_or(0)
            };
            let (last, current) = match &tangents {
                Some(pair) => pair,
                None => tangents.insert((
                    self.sweep_tangent(old, previous)?,
                    self.sweep_tangent(&root, probe)?,
                )),
            };
            let before = orientation(last, &mut local);
            let changed = before != 0 && orientation(current, &mut local) == -before;
            // A steep change without sign reversal may be a jump to
            // another stable branch. Retry it but allow genuine folds.
            // Compare voltage to voltage, including for current sweeps.
            let scale = block
                .iter()
                .filter(|&&(_, j)| c.core.is_dc_voltage_row(j))
                .map(|&(_, j)| old[j].abs().max(root[j].abs()))
                .fold(0., f64::max);
            if !changed && jump <= 0.25 * scale {
                continue;
            }
            let accepted = c.sweep_snapshot();
            // Keep every other recovered block on its target branch.
            // Restart this one from its last accepted coordinates. All
            // intermediate solutions are seeds, never spliced endpoints.
            let mut seed = root.clone();
            for (law, index) in c.startup_voltage_sources() {
                if index == source {
                    let (_, _, p, n, _) = c.core.linear_branches[law.voltage_term];
                    if let Some((rail, _)) = circuit_components::grounded_rail(p, n) {
                        seed[rail.0] = old[rail.0];
                    }
                }
            }
            for &(_, j) in block {
                seed[j] = old[j];
            }
            let mut replacement = None;
            'refine: for parts in [1, 2, 4, 8, 16, 32] {
                let mut x = seed.clone();
                for step in 1..=parts {
                    let value = if step == parts {
                        target
                    } else {
                        start + (target - start) * (step as f64 / parts as f64)
                    };
                    let terms = DcTerms {
                        swept: Some((source, value)),
                        ..probe
                    };
                    let next = match self.try_newton(&x, terms)? {
                        Some(next) => next,
                        None => {
                            let full = DcTerms {
                                swept: terms.swept,
                                ..self.terms
                            };
                            let Some(next) = self.try_newton(&x, full)? else {
                                continue 'refine;
                            };
                            next
                        }
                    };
                    if before != 0
                        && orientation(&self.sweep_tangent(&next, terms)?, &mut local) != before
                    {
                        continue 'refine;
                    }
                    x = next;
                }
                if changed || distance(&x) < 0.5 * jump {
                    replacement = Some(x);
                    break;
                }
                if parts >= 4 {
                    break;
                }
            }
            c.native_restore(&accepted)?;
            if let Some(x) = replacement {
                // Replay at the exact requested source and history.
                root = self.newton(&x, probe)?;
                tangents = None;
            } else if changed {
                // No same-orientation continuation reached the target. A
                // switched input can reverse the determinant even with the
                // feedback state frozen. Exchange only the block coordinates
                // and require the sign to follow the external bias at both
                // states. A jump to a middle branch follows the state instead.
                let mut at_start = old.to_vec();
                let mut at_target = root.clone();
                for &(_, j) in block {
                    at_start[j] = root[j];
                    at_target[j] = old[j];
                }
                if orientation(&self.sweep_tangent(&at_target, probe)?, &mut local) != -before
                    || orientation(&self.sweep_tangent(&at_start, previous)?, &mut local) != before
                {
                    return Err(error("DC sweep lost the previous feedback branch"));
                }
            }
        }
        Ok(root)
    }

    fn sweep_newton(&self, guess: &[f64], prev_bias: Option<f64>) -> Result<Option<Vec<f64>>> {
        // Use the same warm iteration and excursion bounds at the target
        // and at every intermediate bias.
        let probe = self.terms.sweep_probe();
        let attempt = |seed: &[f64], terms| match self.circuit.dc_newton(
            self.t,
            seed,
            self.backend,
            terms,
            self.stop,
        ) {
            Ok(root) => Ok(Some(root)),
            Err(e) => {
                self.resume()?;
                if is_fatal_osdi_error(&e) {
                    return Err(e);
                }
                Ok(None)
            }
        };
        if let Some(root) = attempt(guess, probe)? {
            return Ok(Some(root));
        }
        let (Some(start), Some((index, target))) = (prev_bias, probe.swept) else {
            return Ok(None);
        };
        if start == target {
            return Ok(None);
        }
        // Bisect twice, changing only this source. Keep the exact target
        // (including signed zero) and use intermediate roots only as seeds.
        let mut seed = std::borrow::Cow::Borrowed(guess);
        let mut steps = 0;
        for value in interior_biases(start, target) {
            let step = DcTerms {
                swept: Some((index, value)),
                ..probe
            };
            let Some(next) = attempt(&seed, step)? else {
                return Ok(None);
            };
            seed = std::borrow::Cow::Owned(next);
            steps += 1;
            // Each substep solves against the original callback history.
            self.resume()?;
        }
        if steps == 0 {
            return Ok(None);
        }
        let Some(root) = attempt(&seed, probe)? else {
            return Ok(None);
        };
        let mut w = self.circuit.workspace.lock().unwrap();
        w.dc_stats.stage = 2;
        w.dc_stats.steps.sources = steps + 1;
        Ok(Some(root))
    }

    // Retry from the accepted point and original native history. A wide
    // radius can get a flat junction stack moving before we subdivide.
    fn continuation_step(
        &mut self,
        x: &[f64],
        mut terms: DcTerms,
        ramp: &mut Ramp,
        attempted: f64,
    ) -> Result<Option<Vec<f64>>> {
        // A smaller step cannot repair an invalid accepted point.
        self.circuit.validate_dc_guess(x, "continuation")?;
        terms.can_cutback = attempted > ramp.min;
        self.trace_shunt(terms);
        let solve = |terms| {
            self.with_gmin_trials(x, terms, || {
                self.resume()?;
                self.circuit
                    .newton(
                        self.t,
                        x,
                        Equation::Dc(terms),
                        self.backend,
                        &mut None,
                        self.stop,
                    )
                    .map(|(y, report)| (y, report.iterations))
                    .map_err(|e| e.cause)
            })
        };
        let mut result = solve(terms);
        if matches!(terms.watchdog, Watchdog::Standard)
            && !self.circuit.traits().osdi
            && result.as_ref().is_err_and(|e| !is_fatal_osdi_error(e))
        {
            result = solve(DcTerms {
                watchdog: Watchdog::Wide,
                ..terms
            });
            // In a high-gain feedback loop even the smallest Gmin step
            // can require a temporary increase in the residual. Retry
            // from the last accepted bias with device limiting alone.
            // Keep the merit search for the final unshunted solve.
            if !terms.can_cutback
                && terms.g > GMIN_RELEASE
                && terms.alpha == 1.
                && result.as_ref().is_err_and(|e| !is_fatal_osdi_error(e))
            {
                result = solve(DcTerms {
                    watchdog: Watchdog::Disabled,
                    ..terms
                });
            }
        }
        match result {
            Ok((y, iterations)) => {
                ramp.accepted(iterations);
                Ok(Some(y))
            }
            Err(e) if !terms.can_cutback || is_fatal_osdi_error(&e) => Err(e),
            Err(_) => {
                check_stop(self.stop)?;
                self.steps.cutbacks += 1;
                ramp.cutback(attempted);
                Ok(None)
            }
        }
    }

    fn sample(&self, x: &[f64]) -> Result<(Vec<f64>, Vec<f64>)> {
        let mut flow = FlowScratch::default();
        self.sample_into(x, &mut flow)?;
        Ok((flow.r, flow.scale))
    }

    fn sample_into(&self, x: &[f64], flow: &mut FlowScratch) -> Result<()> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        self.circuit.validate_dc_guess(x, "continuation")?;
        self.resume()?;
        self.circuit
            .terminal_balance_into(self.t, x, self.terms, false, flow)?;
        if let Some(e) = flow.storage_error.take() {
            return Err(e);
        }
        finite_sample(&flow.r)?;
        finite_sample(&flow.scale)?;
        Ok(())
    }

    fn tangent(&self, x: &[f64]) -> Result<Matrix> {
        self.with_tangent(x, Matrix::clone)
    }

    fn with_tangent<T>(&self, x: &[f64], extract: impl FnOnce(&Matrix) -> T) -> Result<T> {
        let c = self.circuit;
        self.resume()?;
        let mut w = c.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp(c, self.t, x, Equation::Dc(self.terms));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        w.dc_stats.iterations += 1;
        Ok(extract(&w.matrix))
    }

    // One regularized solution can already be in the full-bias root's
    // basin. On a miss, the next step resumes from the same accepted x
    // and callback history. Never use a partial Newton iterate as a seed.
    fn try_endpoint(&self, x: &[f64], terms: DcTerms) -> Result<Option<Vec<f64>>> {
        self.try_newton(
            x,
            DcTerms {
                pass: DcPass::Endpoint,
                ..terms
            },
        )
    }

    fn try_newton(&self, x: &[f64], terms: DcTerms) -> Result<Option<Vec<f64>>> {
        match self.newton(x, terms) {
            Ok(root) => Ok(Some(root)),
            Err(e) if is_fatal_osdi_error(&e) => Err(e),
            Err(_) => {
                check_stop(self.stop)?;
                Ok(None)
            }
        }
    }

    // Near cutoff, a current servo can close through the two GMIN shunts
    // alone. Try forward transport on cold failure or an unhinted cold
    // solution with implausible reverse bias on both intrinsic junctions.
    fn bjt_feedback(&self, guess: &[f64], direct: Option<&[f64]>) -> Result<Option<Vec<f64>>> {
        let c = self.circuit;
        if !self.terms.cold_init
            || c.core.bjts.is_empty()
            || (c.core.controlled_sources == 0 && !c.core.has_behavioral_sources)
        {
            return Ok(None);
        }
        // Explicit guesses (including --all-op seeds) are warm. Nodesets
        // and initial conditions can also select a root on a cold solve.
        if direct.is_some()
            && (!c.core.nodeset.is_empty()
                || !c.dc_clamps().is_empty()
                || c.core.init.iter().any(|&v| v != 0.))
        {
            return Ok(None);
        }
        let excessive_reverse = |q: &Bjt, x: &[f64]| {
            // Keep the threshold far beyond ordinary off-state voltages,
            // independent of GMIN, device multiplicity and Newton tolerances.
            const REVERSE_FLOOR_V: f64 = 10_000.;
            let [(b, e), (_, collector), _] = q.junction_pairs();
            q.netlist_leakage > 0.
                && [e, collector]
                    .into_iter()
                    .all(|pin| q.polarity() * (voltage(x, pin) - voltage(x, b)) > REVERSE_FLOOR_V)
        };
        let mut seed = None;
        for q in &c.core.bjts {
            let [(b, e), (_, collector), _] = q.junction_pairs();
            if b == GROUND || b == e || direct.is_some_and(|x| !excessive_reverse(q, x)) {
                continue;
            }
            // Bias the intrinsic junctions, including behind RB/RC/RE.
            // Start at Vbc = 0 to avoid seeding reverse transport.
            let v = voltage(guess, e) + q.critical_vbe();
            if v.is_finite() {
                let x = seed.get_or_insert_with(|| guess.to_vec());
                x[b.0] = v;
                if collector != GROUND && collector != e {
                    x[collector.0] = v;
                }
            }
        }
        let Some(mut x) = seed else { return Ok(None) };
        // newton() resumes the pre-solve history. On rejection we need the
        // converged device and limiter image instead. Opaque external laws
        // have no rollback API, so never speculate past their direct root.
        if direct.is_some()
            && c.core
                .external_devices
                .iter()
                .any(|&i| c.core.devices[i].0.checkpoint_fingerprint().is_none())
        {
            return Ok(None);
        }
        let fallback = direct.and_then(|_| c.sweep_snapshot());
        c.limit_dc_seed(&mut x);
        match c.record_stage("bjt_feedback", || self.newton(&x, self.terms)) {
            Ok(root) if !c.core.bjts.iter().any(|q| excessive_reverse(q, &root)) => Ok(Some(root)),
            Err(e) if is_fatal_osdi_error(&e) => Err(e),
            _ => {
                if direct.is_some() {
                    c.native_restore(&fallback)?;
                }
                Ok(None)
            }
        }
    }

    fn nodeset_trial(&self, seed: &[f64]) -> Result<Option<Vec<f64>>> {
        let held = DcTerms {
            clamp_nodeset: true,
            ..self.terms
        };
        // A saturated device can have zero output conductance at the
        // first tangent. Retain the hints throughout Gmin recovery.
        let trial = match self
            .circuit
            .dc_newton(self.t, seed, self.backend, held, self.stop)
        {
            Err(e) if !is_fatal_osdi_error(&e) => self.warm_start(seed, held),
            result => result,
        };
        self.circuit.native_restore(&self.history)?;
        match trial {
            Ok(x) => Ok(Some(x)),
            Err(e) if is_fatal_osdi_error(&e) => Err(e),
            Err(_) => Ok(None),
        }
    }

    fn warm_start(&self, seed: &[f64], terms: DcTerms) -> Result<Vec<f64>> {
        let limited = DcTerms {
            watchdog: Watchdog::Disabled,
            ..terms
        };
        let x = self.newton(seed, DcTerms { g: 1e-3, ..limited })?;
        let root = if let Some(root) = self.try_endpoint(&x, limited)? {
            root
        } else {
            let mut x = x;
            for g in [1e-4, 1e-5, 1e-6] {
                x = self.newton(&x, DcTerms { g, ..limited })?;
            }
            match self.newton(&x, terms) {
                // A cold device limiter can point uphill from the last
                // shunted solution. Before discarding the held bias, retry
                // without the line search, as on the preceding Gmin steps.
                // The unshunted check below and the free solve still apply.
                Err(e) if terms.clamp_nodeset && !is_fatal_osdi_error(&e) => {
                    self.newton(&x, limited)?
                }
                result => result?,
            }
        };
        // Check the unshunted equations from the original limiter history.
        self.resume()?;
        if !self.circuit.dc_balanced(self.t, &root, terms)? {
            return Err(error("DC residual exceeds tolerance after Gmin warm start"));
        }
        Ok(root)
    }

    fn gmin_with_damped_anchor(&mut self, seed: &[f64]) -> Result<(Vec<f64>, usize)> {
        let g = 1e-3;
        let anchor = self.newton(seed, DcTerms { g, ..self.terms })?;
        let release = DcTerms {
            watchdog: Watchdog::Disabled,
            ..self.terms
        };
        let root = self.reduce_gmin(anchor.clone(), g, release)?;
        let j = self.tangent(&root)?;
        if self.stable_feedback(&j) {
            return Ok((root, 0));
        }

        // A symmetric equilibrium can pass KCL even when the differential
        // mode of every latch is unstable. Split only independent pairs
        // in the seed. Leave overlapping loops to cold PTC.
        let c = self.circuit;
        let mut fixed = vec![false; root.len()];
        let (mut lo, mut hi) = (0_f64, 0_f64);
        for (law, index) in c.startup_voltage_sources() {
            let (_, _, p, n, _) = c.core.linear_branches[law.voltage_term];
            if let Some((rail, sign)) = circuit_components::grounded_rail(p, n) {
                let v = sign * c.source_value(self.terms, index, self.t, false);
                fixed[rail.0] = true;
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        let mut split = root;
        let mut split_pairs = 0;
        let vntol = c.core.tolerances[2];
        for (i, k) in self.unstable_pairs(&j) {
            if lo == hi
                || [i, k].iter().any(|&r| {
                    fixed[r] || c.is_charge_row(r) || c.core.representative(Node(r)) != Node(r)
                })
            {
                return Err(error("no independent differential DC seed"));
            }
            fixed[i] = true;
            fixed[k] = true;
            // The released saddle can move against the input bias. Use
            // the pre-bifurcation sign and alternate row order only on ties.
            let bias = anchor[i] - anchor[k];
            let i_high = if bias.abs() > vntol {
                bias > 0.
            } else {
                split_pairs % 2 == 1
            };
            let (low, high) = if i_high { (k, i) } else { (i, k) };
            split[low] = lo;
            split[high] = hi;
            split_pairs += 1;
        }
        // Restart at the weakest regularization and require full release.
        let x = self.gmin_steps(&split, GMIN_FLOOR, Watchdog::Disabled)?;
        if !self.stable_feedback(&self.tangent(&x)?) {
            return Err(error("unstable differential mode after Gmin release"));
        }
        Ok((x, split_pairs))
    }

    fn gmin(&mut self, seed: &[f64], g: f64) -> Result<Vec<f64>> {
        if !g.is_finite() || g < GMIN_FLOOR {
            return Err(error("invalid Gmin continuation shunt"));
        }
        // Continuation already regularizes the tangent and reduces the gmin
        // increment on failure. First allow native voltage limiters to guide
        // Newton; fall back to the merit search from the same entry image.
        if self.circuit.traits().osdi {
            let direct = self.gmin_steps(seed, g, Watchdog::Disabled);
            if direct.is_ok() || direct.as_ref().is_err_and(is_fatal_osdi_error) {
                return direct;
            }
        }
        self.gmin_steps(seed, g, Watchdog::Standard)
    }

    fn gmin_steps(&mut self, seed: &[f64], g: f64, watchdog: Watchdog) -> Result<Vec<f64>> {
        let terms = DcTerms {
            watchdog,
            ..self.terms
        };
        let x = self.newton(seed, DcTerms { g, ..terms })?;
        self.reduce_gmin(x, g, terms)
    }

    fn reduce_gmin(&mut self, mut x: Vec<f64>, mut g: f64, terms: DcTerms) -> Result<Vec<f64>> {
        self.reached = Some(g);
        // Count the initial probe if the anchor is already in the probe range.
        let probe_decade = |g: f64| (g <= 1e-6).then(|| (-detmath::log10(g)).floor());
        let mut last_probe_decade = probe_decade(g);
        if g > GMIN_RELEASE {
            if let Some(root) = self.try_endpoint(&x, terms)? {
                return Ok(root);
            }
        }
        let mut floor = GMIN_RELEASE;
        // Near an inverter's switching point a long cascade can amplify a
        // small conductance change enough to overflow its next tangent.
        // The 20k MOS baseline needs one 1/2048-decade limiter-only step
        // through that interval before full-decade progress resumes.
        let min_decades = if terms.watchdog.radius().is_some() {
            1. / 128.
        } else {
            1. / 2048.
        };
        let mut ramp = Ramp::new(1., min_decades, 2.);
        // OSDI starts the clean release with the same damping and history
        // as DcPass::Endpoint. If ITL1 covers its entire budget, a failed
        // probe at the floor would just repeat that work on the next pass.
        let release_covers_probe = x.len() >= LARGE_DC_ROWS
            && self.circuit.traits().osdi
            && terms.clean()
            && matches!(terms.pass, DcPass::Standard)
            && self.circuit.core.itl1 >= DcPass::ENDPOINT_BUDGET;
        for remaining in (0..2048).rev() {
            if g <= floor {
                // A pS can still dominate a high-impedance node. If removing
                // it in one Newton solve fails, continue from the shunted
                // solution. Only the original equations can finish the lane.
                let mut release = self.newton(&x, terms);
                if matches!(terms.watchdog, Watchdog::Disabled)
                    && release.as_ref().is_err_and(|e| !is_fatal_osdi_error(e))
                {
                    release = self.newton(&x, self.terms);
                }
                let mut cause = match release {
                    Err(e) if !is_fatal_osdi_error(&e) => e,
                    result => return result,
                };
                check_stop(self.stop)?;
                if g <= GMIN_FLOOR {
                    if let AmsError::ProtocolViolation(message) = &mut cause {
                        message.insert_str(0, &format!("release failed at {g:e} S lower bound: "));
                    }
                    return Err(cause);
                }
                floor = GMIN_FLOOR;
            }
            let next = (g * detmath::pow(10f64, -ramp.step)).max(floor);
            // Bisect the actual interval after clipping. At a nearly
            // coincident floor the remaining step can already be minimal.
            let attempted = if next == floor {
                detmath::log10(g / next).min(ramp.step)
            } else {
                ramp.step
            };
            let step =
                self.continuation_step(&x, DcTerms { g: next, ..terms }, &mut ramp, attempted);
            let accepted = match step {
                Ok(y) => y,
                Err(e) if g <= 1e-10 && !is_fatal_osdi_error(&e) => {
                    // The shunted tangent can be singular even when the clean
                    // solve only needs more iterations than an endpoint probe.
                    return match self.newton(&x, terms) {
                        Err(release) if !is_fatal_osdi_error(&release) => Err(e),
                        result => result,
                    };
                }
                Err(e) => return Err(e),
            };
            if let Some(y) = accepted {
                self.reached = Some(next);
                self.steps.gmin += 1;
                self.circuit
                    .workspace
                    .lock()
                    .unwrap()
                    .newton_scratch
                    .recycle(x);
                x = y;
                g = next;
                // Probe only from accepted points, once per new decade even
                // when cutbacks divide it into many small intervals.
                let decade = probe_decade(g);
                if decade != last_probe_decade {
                    let first_weak = last_probe_decade.is_none();
                    last_probe_decade = decade;
                    let skip_probe = g == floor && remaining > 0 && release_covers_probe;
                    if !skip_probe {
                        // On release, weakly driven CMOS stack nodes can move
                        // by only a thermal voltage per Newton iteration. Give
                        // the first weak-shunt point one ordinary limiter-only
                        // solve before smaller shunts amplify voltage noise.
                        // Keep the anchor and subsequent probes bounded.
                        let root = if first_weak
                            && matches!(terms.watchdog, Watchdog::Disabled)
                            && terms.clean()
                            && self.circuit.core.itl1 > DcPass::ENDPOINT_BUDGET
                        {
                            self.try_newton(&x, terms)?
                        } else {
                            self.try_endpoint(&x, terms)?
                        };
                        if let Some(root) = root {
                            return Ok(root);
                        }
                    }
                }
            }
        }
        Err(error("Gmin continuation step limit"))
    }

    fn sources(&mut self, seed: &[f64], step: f64, g: f64) -> Result<Vec<f64>> {
        let mut alpha = 0.;
        let terms = DcTerms { g, ..self.terms };
        let mut x = self.newton(seed, DcTerms { alpha, ..terms })?;
        self.reached = Some(0.);
        let mut ramp = Ramp::new(step, 1e-6, 0.5);
        for attempt in 0..2048 {
            let next = (alpha + ramp.step).min(1.);
            let attempted = (next - alpha).min(ramp.step);
            if let Some(y) = self.continuation_step(
                &x,
                DcTerms {
                    alpha: next,
                    ..terms
                },
                &mut ramp,
                attempted,
            )? {
                self.reached = Some(next);
                self.steps.sources += 1;
                self.circuit
                    .workspace
                    .lock()
                    .unwrap()
                    .newton_scratch
                    .recycle(x);
                if next == 1. {
                    return Ok(y);
                }
                // Only jump ahead on an unshunted ramp that did not
                // need subdivision to leave zero bias.
                if attempt == 0 && g == 0. {
                    if let Some(root) = self.try_endpoint(&y, self.terms)? {
                        return Ok(root);
                    }
                }
                x = y;
                alpha = next;
            }
        }
        Err(error("source continuation step limit"))
    }

    fn rosenbrock_step(&self, x: &[f64], rhs: &[f64], h: f64) -> Result<(Matrix, Vec<f64>)> {
        let j = self.tangent(x)?;
        // Compact models can suppress storage in ANALYSIS_STATIC. Load the
        // dynamic charge Jacobian at the same bias, time and callback history.
        self.resume()?;
        let q = self.circuit.capacitance(self.t, x)?;
        let mut a = Matrix::new(x.len());
        for i in 0..x.len() {
            for &(col, v) in j.row(i) {
                a.add(i, col, v);
            }
            if self.terms.clamp_ic && self.circuit.dc_clamps().contains(&Node(i)) {
                continue;
            }
            let row = q.row(i);
            for &(j, v) in row {
                if v != 0. {
                    a.add(i, j, v / h);
                }
            }
            if row.iter().all(|v| v.1 == 0.)
                && self.circuit.core.is_dc_voltage_row(i)
                && self.circuit.core.representative(Node(i)) == Node(i)
            {
                a.add(i, i, 1e-12 / h);
            }
        }
        check_stop(self.stop)?;
        Factorization::with_workers(&a, self.backend, self.workers)?
            .solve(&a, rhs)
            .map(|(d, _)| (j, d))
    }

    /// One linear solve per Rosenbrock-Euler attempt, (J_F + J_Q/h) d = -F.
    /// Supply a pseudo-capacitance on voltage rows without physical storage.
    fn pta(&self, seed: &[f64], mut h: f64) -> Result<Vec<f64>> {
        let mut x = seed.to_vec();
        let (mut r, mut scale) = self.sample(&x)?;
        let mut trial = Vec::new();
        let mut flow = FlowScratch::default();
        for _ in 0..160 {
            check_stop(self.stop)?;
            if self.circuit.search_balanced(&r, &scale) {
                return Ok(x);
            }
            trial.clear();
            trial.extend(r.iter().map(|v| -v));
            let step = self.rosenbrock_step(&x, &trial, h);
            if let Err(e) = &step {
                if is_fatal_osdi_error(e) {
                    return Err(e.clone());
                }
            }
            if let Ok((j, d)) = step {
                let alpha = 1. / self.circuit.excursion(&d).max(1.);
                for ((y, &v), &delta) in trial.iter_mut().zip(&x).zip(&d) {
                    *y = v + alpha * delta;
                }
                let sample = self.sample_into(&trial, &mut flow);
                if let Err(e) = &sample {
                    if is_fatal_osdi_error(e) {
                        return Err(e.clone());
                    }
                }
                if sample.is_ok() {
                    let before = norm(&r);
                    let after = norm(&flow.r);
                    // Regeneration initially increases |F| on the way out of
                    // a negative-conductance region. Follow that motion only
                    // while the tangent predicts it accurately. Limit growth
                    // per step and keep h small until the residual turns over.
                    let defect = flow
                        .r
                        .iter()
                        .zip(&r)
                        .zip(j.product_rows(&d))
                        .fold(0_f64, |e, ((b, a), j)| {
                            detmath::hypot(e, (b - a) - alpha * j)
                        });
                    let rising = after > before && after <= 1.25 * before && defect < 0.1 * before;
                    if after < before || rising {
                        let growth = if rising {
                            (1.1 * before / after).clamp(0.8, 1.1)
                        } else if defect > 0.75 * before {
                            0.5
                        } else {
                            (before / after).clamp(1.25, 8.)
                        };
                        h = (h * growth).min(1e9);
                        std::mem::swap(&mut x, &mut trial);
                        std::mem::swap(&mut r, &mut flow.r);
                        std::mem::swap(&mut scale, &mut flow.scale);
                        continue;
                    }
                }
            }
            h *= 0.25;
            if h < 1e-22 {
                break;
            }
        }
        Err(error("pseudo-time continuation stalled"))
    }

    // A small residual can also describe a metastable latch. Check
    // reciprocal inverting paths even outside the pair we seeded.
    fn stable_feedback(&self, j: &Matrix) -> bool {
        self.unstable_pairs(j).next().is_none()
    }

    fn unstable_pairs<'b>(&'b self, j: &'b Matrix) -> impl Iterator<Item = (usize, usize)> + 'b {
        let rows = &self.circuit.core.dc_voltage_rows;
        rows.iter().flat_map(move |&i| {
            j.row(i).iter().filter_map(move |&(k, g)| {
                (k > i
                    && g > 0.
                    && j.get(k, i) > 0.
                    && rows.binary_search(&k).is_ok()
                    && !stable_pair(j, i, k))
                .then_some((i, k))
            })
        })
    }

    fn continuing_transient(&self) -> bool {
        self.circuit.implicit_ptc
            && self.circuit.run_inputs.is_some()
            && self.t > 0.
            && !self.terms.cold_init
            && self.terms.clean()
            && self.terms.swept.is_none()
            && self.terms.swept2.is_none()
    }

    // Select reciprocally coupled voltage unknowns within a matched SCC.
    // Fixed supplies and branch currents must never receive the split.
    fn latch_scc(&self, seed: &[f64]) -> Result<Vec<f64>> {
        let c = self.circuit;
        let mut base = seed.to_vec();
        let mut free = vec![false; seed.len()];
        for &i in &c.core.dc_voltage_rows {
            free[i] = c.core.representative(Node(i)) == Node(i)
                && !(self.terms.clamp_ic && c.dc_clamps().contains(&Node(i)));
        }
        let mut lo = 0.0_f64;
        let mut hi = 0.0_f64;
        for (law, index) in c.startup_voltage_sources() {
            let (_, _, p, n, _) = c.core.linear_branches[law.voltage_term];
            if let Some((rail, sign)) = circuit_components::grounded_rail(p, n) {
                let v = sign * c.source_value(self.terms, index, self.t, false);
                base[rail.0] = v;
                free[rail.0] = false;
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        if hi == lo {
            hi = 1.;
        }
        let mut probes = 0;
        for block in c.dc_blocks()?.iter().filter(|b| b.len() > 1) {
            let mut rows: Vec<_> = block.iter().map(|&(_, i)| i).filter(|&i| free[i]).collect();
            rows.sort_unstable();
            if rows.len() < 2 {
                continue;
            }
            let mut split = base.clone();
            for &i in &rows {
                split[i] = 0.5 * (hi + lo);
            }
            let pattern = self.tangent(&split)?;
            for &i in &rows {
                for &(k, _) in pattern.row(i) {
                    if k <= i
                        || rows.binary_search(&k).is_err()
                        || pattern.row(k).binary_search_by_key(&i, |p| p.0).is_err()
                    {
                        continue;
                    }
                    for (a, b) in [(hi, lo), (lo, hi)] {
                        probes += 1;
                        if probes > 64 {
                            return Err(error("latch SCC seed limit"));
                        }
                        split[i] = a;
                        split[k] = b;
                        // Release the differential seed before solving the
                        // block. Polish the result on the full original MNA.
                        let candidate = self
                            .scc(&split, false)
                            .and_then(|x| self.newton(&x, self.terms));
                        match candidate {
                            Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                            Ok(root) if (root[i] - root[k]).abs() > 0.1 * (hi - lo) => {
                                let j = self.tangent(&root)?;
                                if stable_pair(&j, i, k) && self.stable_feedback(&j) {
                                    return Ok(root);
                                }
                            }
                            _ => (),
                        }
                    }
                    split[i] = 0.5 * (hi + lo);
                    split[k] = split[i];
                }
            }
        }
        Err(error("no stable differential latch root"))
    }

    fn finish_blocks(&self, pass: BlockPass<'_>, scratch: &mut BlockScratch) -> Result<Vec<f64>> {
        self.circuit.record_stage("scc", || {
            self.scc_into(pass, scratch, self.terms.cold_init)?;
            Ok(())
        })?;
        self.circuit.workspace.lock().unwrap().dc_stats.stage = 5;
        Ok(scratch.x.clone())
    }

    fn scc(&self, seed: &[f64], cold_init: bool) -> Result<Vec<f64>> {
        let mut scratch = BlockScratch::new();
        self.scc_into(BlockPass::Seed(seed), &mut scratch, cold_init)?;
        Ok(scratch.x)
    }

    fn scc_into(
        &self,
        pass: BlockPass<'_>,
        scratch: &mut BlockScratch,
        cold_init: bool,
    ) -> Result<()> {
        let BlockScratch {
            dense,
            x,
            trial,
            flow,
            local,
            a,
            rhs,
            correction,
        } = scratch;
        let blocks = self.circuit.dc_blocks()?;
        let c = self.circuit;
        let full_cost = c.core.diodes.len() + c.core.devices.len();
        let full_sample = |x: &[f64], flow: &mut FlowScratch| {
            #[cfg(any(test, feature = "profiling-counters"))]
            crate::profiling::count(|c| &mut c.scc_evals);
            self.sample_into(x, flow)?;
            c.workspace.lock().unwrap().dc_stats.scc_device_evals += full_cost;
            Ok::<_, AmsError>(())
        };
        if let BlockPass::Seed(seed) = pass {
            seed.clone_into(x);
        }
        full_sample(x, flow)?;
        let mut plan = dc_local::Plan::new(c, self.terms, blocks);
        // An earlier block solve may have failed with a partial column map.
        local.clear();
        local.resize(x.len(), usize::MAX);
        trial.clone_from(x);
        let mut full_flow = plan.is_none();
        for (id, block) in blocks.iter().enumerate() {
            let mut plan = plan.as_mut().filter(|p| p.local(id));
            if let Some(plan) = &mut plan {
                plan.sample(self, id, block, x, flow)?;
                c.workspace.lock().unwrap().dc_stats.scc_local_blocks += 1;
            } else if !full_flow {
                // A local trial refreshed only its own residual and reused
                // other rows' scales as scratch. Resample at the accepted x.
                full_sample(x, flow)?;
            }
            full_flow = plan.is_none();
            let mut cached: Option<Factorization> = None;
            check_stop(self.stop)?;
            for (k, &(_, j)) in block.iter().enumerate() {
                local[j] = k;
            }
            for iter in 0..100 {
                check_stop(self.stop)?;
                let balanced = block
                    .iter()
                    .all(|&(i, _)| c.search_row_balanced(i, flow.r[i], flow.scale[i]));
                if balanced && matches!(pass, BlockPass::Seed(_)) {
                    break;
                }
                if iter == 99 {
                    return Err(error("DC block Newton iteration limit"));
                }
                // Gather the same matched rows in either path, omitting numeric zeros.
                a.reset_rows(block.len());
                rhs.clear();
                let mut gather = |j: &Matrix| {
                    for (k, &(i, _)) in block.iter().enumerate() {
                        rhs.push(-flow.r[i]);
                        a.gather_block_row(k, j.row(i), local);
                    }
                };
                if let Some(plan) = &plan {
                    gather(&plan.jacobian);
                    c.workspace.lock().unwrap().dc_stats.iterations += 1;
                } else {
                    self.with_tangent(x, gather)?;
                    c.workspace.lock().unwrap().dc_stats.scc_device_evals += full_cost;
                }
                check_stop(self.stop)?;
                let sparse = a.dim() > DENSE_MAX && !requires_numeric_dispatch(&Backend::Auto, a);
                *correction = if sparse {
                    let reuse = match &mut cached {
                        Some(f) => f.update_block(a)?,
                        None => false,
                    };
                    if !reuse {
                        cached = Some(Factorization::with_workers(
                            a,
                            &Backend::Auto,
                            self.workers,
                        )?);
                    }
                    cached
                        .as_mut()
                        .unwrap()
                        .solve_checked_into(a, rhs, std::mem::take(correction))?
                        .0
                } else if a.dim() <= DENSE_MAX {
                    let mut factor = match cached.take().and_then(|f| f.refactor_dense_dc(a, true))
                    {
                        Some(f) => f,
                        None => Factorization::with_dense_scratch(
                            a,
                            &Backend::Auto,
                            self.workers,
                            true,
                            dense,
                        )?,
                    };
                    let (x, _) = factor.solve_into(a, rhs, std::mem::take(correction))?;
                    if factor.is_dense() {
                        cached = Some(factor);
                    }
                    x
                } else {
                    Factorization::with_workers(a, &Backend::Auto, self.workers)?
                        .solve_into(a, rhs, std::mem::take(correction))?
                        .0
                };
                // For a final root even a balanced row needs a nonsingular
                // tangent and a small undamped correction. A tiny current
                // mismatch on a weak node can still require a large step.
                if balanced
                    && correction
                        .iter()
                        .zip(block)
                        .all(|(d, &(_, j))| d.abs() < c.state_atol(j, 1e-12) + 1e-10 * x[j].abs())
                {
                    break;
                }
                if matches!(pass, BlockPass::Verify) {
                    return Err(error("warm DC block needs a correction"));
                }
                // Columns outside this block have no correction. Read the
                // local solve in global index order without expanding it.
                let size = match &plan {
                    Some(plan) => plan.excursion(id, local, correction),
                    None => c.excursion_by(|i| correction.get(local[i]).copied().unwrap_or(0.)),
                };
                let mut alpha = 1. / size.max(1.);
                let update = |trial: &mut [f64], alpha: f64| {
                    for (&(_, j), &d) in block.iter().zip(correction.iter()) {
                        trial[j] = x[j] + alpha * d;
                    }
                };
                if cold_init {
                    // Block Newton samples its own trial before full Newton
                    // gets a chance to apply device damping.
                    update(trial, alpha);
                    let mut w = self.circuit.workspace.lock().unwrap();
                    alpha *= match &plan {
                        Some(plan) => plan.damping(id, c, x, trial, &mut w),
                        None => c.newton_damping(x, trial, &mut w, true),
                    };
                }
                let initial = norm(rhs);
                let mut storage_failure = None;
                loop {
                    update(trial, alpha);
                    // The accepted residual is already in rhs. Trial samples
                    // can overwrite the previous one, even after a cutback.
                    let sample = if let Some(plan) = &mut plan {
                        plan.sample(self, id, block, trial, flow)
                    } else {
                        full_sample(trial, flow)
                    };
                    match sample {
                        Err(e) if is_storage_error(&e) => storage_failure = Some(e),
                        Err(e) => return Err(e),
                        Ok(()) => {
                            let residual = block
                                .iter()
                                .fold(0.0_f64, |s, &(i, _)| detmath::hypot(s, flow.r[i]));
                            if residual < initial {
                                std::mem::swap(x, trial);
                                break;
                            }
                        }
                    }
                    alpha *= 0.5;
                    if alpha < 1e-12 {
                        return Err(storage_failure
                            .unwrap_or_else(|| error("DC block line search exhausted")));
                    }
                }
            }
            if let Some(factor) = cached {
                dense.recycle(factor);
            }
            for &(_, j) in block {
                local[j] = usize::MAX;
                trial[j] = x[j];
            }
        }
        if matches!(pass, BlockPass::Verify | BlockPass::Polish) {
            let mut w = c.workspace.lock().unwrap();
            w.mode = DC_MODE;
            w.stamp(c, self.t, x, Equation::Dc(self.terms));
            if let Some(e) = w.native_error.take() {
                return Err(e);
            }
            if w.limited || !c.dc_converged(self.t, x, self.terms, &mut w, ResidualCheck::Strict) {
                return Err(error("DC block polish failed full residual check"));
            }
        } else if plan.is_some() {
            // Independently verify every equation before exposing even a seed.
            full_sample(x, flow)?;
            if !c.search_balanced(&flow.r, &flow.scale) {
                return Err(error("DC block solution failed full residual check"));
            }
        }
        Ok(())
    }

    // H(x,lambda) = F(x) - (1-lambda) F(seed). Both the predictor and
    // corrector allow lambda to reverse direction at a turning point.
    fn arclength(
        &mut self,
        seed: &[f64],
        mut ds: f64,
        mut accepted: impl FnMut(f64),
    ) -> Result<Vec<f64>> {
        let mut flow = FlowScratch::default();
        self.sample_into(seed, &mut flow)?;
        if self.circuit.search_balanced(&flow.r, &flow.scale) {
            return self.newton(seed, self.terms);
        }
        let anchor = std::mem::take(&mut flow.r);
        let mut x = seed.to_vec();
        let mut lambda = 0.;
        let mut tangent = vec![0.; x.len() + 1];
        flow.r.resize(x.len(), 0.);
        *tangent.last_mut().unwrap() = 1.;
        for _ in 0..512 {
            let j = self.tangent(&x)?;
            flow.r.fill(0.);
            let mut direction = self.bordered(&j, &anchor, &tangent, &flow.r, 1.)?;
            let length = norm(&direction);
            for v in &mut direction {
                *v /= length;
            }
            let dl = direction[x.len()];
            let mut y: Vec<_> = x.iter().zip(&direction).map(|(v, d)| v + ds * d).collect();
            let mut param = lambda + ds * dl;
            let mut converged = false;
            for _ in 0..12 {
                // The predictor can overshoot the model's finite domain.
                // Backtrack from the accepted point just as for a failed
                // corrector, without swallowing cancellation or fatal errors.
                match self.sample_into(&y, &mut flow) {
                    Ok(()) => (),
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => {
                        check_stop(self.stop)?;
                        break;
                    }
                };
                let h = &mut flow.r;
                for (v, a) in h.iter_mut().zip(&anchor) {
                    *v -= (1. - param) * a;
                }
                let plane = y
                    .iter()
                    .zip(&x)
                    .zip(&direction)
                    .map(|((y, x), d)| (y - x) * d)
                    .sum::<f64>()
                    + (param - lambda) * dl
                    - ds;
                if self.circuit.search_balanced(h, &flow.scale) && plane.abs() < 1e-11 {
                    converged = true;
                    break;
                }
                let j = self.tangent(&y)?;
                for v in h.iter_mut() {
                    *v = -*v;
                }
                let Ok(delta) = self.bordered(&j, &anchor, &direction, h, -plane) else {
                    break;
                };
                if norm(&delta) > 2. * ds {
                    break;
                }
                for (v, d) in y.iter_mut().zip(&delta) {
                    *v += d;
                }
                param += delta[x.len()];
            }
            if converged && param < 1. {
                accepted(param);
                x = y;
                lambda = param;
                self.reached = Some(param);
                tangent = direction;
                ds = (1.4 * ds).min(0.5);
                continue;
            }
            if converged {
                let frac = (1. - lambda) / (param - lambda);
                let endpoint: Vec<_> = x.iter().zip(&y).map(|(v, w)| v + frac * (w - v)).collect();
                match self.newton(&endpoint, self.terms) {
                    Ok(root) => {
                        accepted(param);
                        return Ok(root);
                    }
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => check_stop(self.stop)?,
                }
            }
            ds *= 0.5;
            if ds < 1e-8 {
                break;
            }
        }
        Err(error("pseudo-arclength path did not reach full bias"))
    }

    /// Solve [J b; t' beta] using a rank-one (Sherman-Morrison) correction.
    /// Use the largest tangent component as the border variable. Exchanging its
    /// column with b keeps the base factorization nonsingular at a simple fold
    /// even when J itself is singular. Both RHS share a single factorization.
    fn bordered(
        &mut self,
        j: &Matrix,
        b: &[f64],
        tangent: &[f64],
        rhs: &[f64],
        plane: f64,
    ) -> Result<Vec<f64>> {
        let n = j.dim();
        check_stop(self.stop)?;
        let mut pivots: Vec<_> = (0..=n).filter(|&k| tangent[k] != 0.).collect();
        pivots.sort_unstable_by(|&i, &k| {
            tangent[k]
                .abs()
                .total_cmp(&tangent[i].abs())
                .then(i.cmp(&k))
        });
        for pivot in pivots {
            check_stop(self.stop)?;
            self.bordered_pivots += 1;
            if let Ok(solution) = self.bordered_at(j, b, tangent, rhs, plane, pivot) {
                return Ok(solution);
            }
        }
        check_stop(self.stop)?;
        Err(error("singular pseudo-arclength border"))
    }

    fn bordered_at(
        &self,
        j: &Matrix,
        b: &[f64],
        tangent: &[f64],
        rhs: &[f64],
        plane: f64,
        pivot: usize,
    ) -> Result<Vec<f64>> {
        let n = j.dim();
        let mut border = b.to_vec();
        let mut bottom = tangent.to_vec();
        bottom.swap(pivot, n);
        let swapped;
        let base = if pivot == n {
            j
        } else {
            let mut a = Matrix::new(n);
            for i in 0..n {
                border[i] = j.get(i, pivot);
                for &(k, v) in j.row(i) {
                    if k != pivot {
                        a.add(i, k, v);
                    }
                }
                a.add(i, pivot, b[i]);
            }
            swapped = a;
            &swapped
        };
        let mut lu = Factorization::with_workers(base, self.backend, self.workers)?;
        let (mut u, _) = lu.solve(base, rhs)?;
        check_stop(self.stop)?;
        let (v, _) = lu.solve(base, &border)?;
        // Eliminating the border variable gives (base - border*t'/beta).
        let dot = |x: &[f64]| x.iter().zip(&bottom).map(|(x, t)| x * t).sum::<f64>();
        let denominator = bottom[n] - dot(&v);
        let z = (plane - dot(&u)) / denominator;
        for (x, v) in u.iter_mut().zip(v) {
            *x -= v * z;
        }
        u.push(z);
        u.swap(pivot, n);
        // The two inner solves are backward checked individually. A nearly zero
        // Sherman-Morrison denominator can still lose precision in the update.
        let u = finite_sample(u)?;
        let accurate = |value: f64, scale: f64| {
            value.is_finite()
                && scale.is_finite()
                && value.abs() <= 1e-10 * scale.max(f64::MIN_POSITIVE)
        };
        for i in 0..n {
            let mut r = b[i] * u[n] - rhs[i];
            let mut scale = (b[i] * u[n]).abs() + rhs[i].abs();
            for &(k, a) in j.row(i) {
                r += a * u[k];
                scale += (a * u[k]).abs();
            }
            if !accurate(r, scale) {
                return Err(error("inaccurate pseudo-arclength correction"));
            }
        }
        let (r, scale) = u
            .iter()
            .zip(tangent)
            .fold((-plane, plane.abs()), |(r, s), (x, t)| {
                (r + x * t, s + (x * t).abs())
            });
        if !accurate(r, scale) {
            return Err(error("inaccurate pseudo-arclength constraint"));
        }
        Ok(u)
    }
}

#[cfg(test)]
#[path = "dc_tests.rs"]
mod tests;

#[cfg(test)]
mod recovery_tests {
    use super::*;

    #[test]
    fn large_builtin_bsim4_passive_closure_precedes_static_recovery() -> Result<()> {
        // Limit direct Newton so the passive hold, not a singular solve,
        // qualifies this cold bias for PTC. No floating MOS gate can
        // bypass the recovery order through coupled charge closure.
        let mut deck = String::from(
            ".options itl1=1\nV1 rail 0 1.8\nR1 rail bias 1k\n\
             C1 rail island 1p\nC2 island 0 1p\n.model n nmos level=54 vth0=0.45\n",
        );
        for i in 0..256 {
            deck.push_str(&format!("M{i} bias bias 0 0 n w=1u l=0.18u\n"));
        }
        let c = crate::parse_netlist(&deck)?;
        assert!(!c.traits().osdi);
        assert_eq!(c.bsim4_terminal_count(), 256);
        let island = c.node("island").unwrap().0;
        let run = |workers| -> Result<_> {
            let mut worker = c.worker_clone()?;
            worker.set_osdi_workers(workers);
            worker.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert!(!worker.charge_closure.as_ref().unwrap().coupled());
            let x = worker.initial_dc(&worker.initial(), true, &Backend::Sparse)?;
            let stats = worker.dc_stats();
            assert_eq!(stats.stage, 7);
            assert!(stats.candidates.iter().all(|lane| lane.attempts == 0));
            assert!(worker.dc_clamps().is_empty());
            assert_eq!(DcTerms::FROZEN.g.to_bits(), 0.0_f64.to_bits());
            let report = worker.accept_dc_root(0., &x, DcTerms::FROZEN).unwrap();
            assert_eq!(report.open, 1);
            assert!(!report.index_two);
            assert!((x[island] - 0.9).abs() < 1e-12);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        let reference = run(1)?;
        assert_eq!(reference, run(4)?);
        assert_eq!(reference, run(8)?);
        Ok(())
    }

    #[test]
    fn dc_forensics_keeps_the_successful_rank_and_literal_release() -> Result<()> {
        let mut c = crate::parse_netlist("V1 s 0 1\nR1 s a 10\nR2 a b 50\nR3 b 0 20")?;
        let capture = FailureCapture::default();
        c.set_failure_capture(&capture);
        c.initial_dc(&c.initial(), true, &Backend::Sparse)?;
        let report = capture.report();
        assert!(report
            .dc_attempts
            .iter()
            .any(|a| matches!(&a.outcome,DcOutcome::RankPass(p) if p.size==2 && p.rcond>p.tau)));
        let last = report.dc_attempts.last().unwrap();
        assert!(matches!(last.outcome, DcOutcome::Accepted));
        assert_eq!(last.shunt.to_bits(), 0.0_f64.to_bits());
        Ok(())
    }

    #[test]
    fn forensics_isolates_direct_newton_from_probes_and_recovery() -> Result<()> {
        let mut c = crate::parse_netlist("Vone out 0 1\nVtwo out 0 2")?;
        let capture = FailureCapture::default();
        c.set_failure_capture(&capture);
        let stop = AtomicBool::new(false);
        let search = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
        let seed = c.initial();
        assert!(search.newton(&seed, search.terms).is_err());
        assert_eq!(capture.report().dc_stage, None);
        assert!(search
            .direct_newton(&seed, search.terms, &mut DirectFailures::default())
            .is_err());
        assert!(search.newton(&seed, search.terms).is_err());
        let report = capture.report();
        assert_eq!(report.dc_stage, Some(0));
        assert_eq!(report.newton_iterations, 1);
        assert!(matches!(
            report.dc_attempts[0].outcome,
            DcOutcome::GenerationFail(_)
        ));
        Ok(())
    }

    #[test]
    fn gmin_trials_recheck_a_stall_and_replay_an_interrupted_stage() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.diode(p, GROUND, 1e-14, 0.026);
        let c = b.build()?;
        c.set_osdi_workers(8);
        let stop = AtomicBool::new(false);
        let path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let terms = DcTerms {
            g: 1e-4,
            ..DcTerms::CLEAN
        };
        for (rhs, step) in [
            (1., 0.5),
            (0.5, f64::INFINITY),
            (0.5, f64::NAN),
            (0.5, 1e-13),
        ] {
            path.with_gmin_trials(&[0.], terms, || {
                let w = c.workspace.lock().unwrap();
                let trial = |r, d| w.matrix.gmin_trial(&[r], &[d], true);
                let other = w.matrix.clone();
                assert_eq!(dc_workers(&other), 1);
                assert!(!other.gmin_trial(&[1.], &[1.], true));
                assert!(trial(1., 1.));
                assert!(!trial(rhs, step));
                assert!(!trial(0.25, 0.25));
                // A failed probe ends speculation, but an access retry
                // still factors the same full-size system.
                assert_eq!(dc_workers(&w.matrix), 8);
                Ok(())
            })?;
        }
        let calls = std::cell::Cell::new(0);
        path.with_gmin_trials(&[0.], terms, || {
            calls.set(calls.get() + 1);
            let w = c.workspace.lock().unwrap();
            if w.matrix.gmin_trial(&[1.], &[1.], true) {
                return Err(error("interrupted before next stamp"));
            }
            Ok(())
        })?;
        assert_eq!(calls.get(), 2);
        assert_eq!(dc_workers(&c.workspace.lock().unwrap().matrix), 1);
        Ok(())
    }

    #[test]
    fn mx_gmin_remembers_the_clipped_failure_for_two_successes() {
        let mut ramp = Ramp::new(1., 1. / 128., 2.);
        ramp.mx_gmin = true;
        ramp.cutback(0.5);
        ramp.accepted(2);
        assert_eq!(ramp.step, 0.25);
        ramp.accepted(2);
        assert_eq!(ramp.step, 0.375);
        ramp.accepted(2);
        assert_eq!(ramp.step, 0.75);
        ramp.cutback(0.25);
        ramp.accepted(2);
        ramp.cutback(0.125);
        ramp.accepted(2);
        ramp.accepted(2);
        assert_eq!(ramp.step, 0.09375);
        ramp.cutback(1.1 * ramp.min);
        ramp.accepted(30);
        ramp.accepted(2);
        assert_eq!(ramp.step, ramp.min);
    }

    #[test]
    fn dc_recovery_imports_the_winning_workers_sparse_calls() -> Result<()> {
        // The zero-bias tangent is singular. Compare with the same Gmin
        // lane run on its own, before the portfolio discards its workspace.
        struct Square([Node; 1]);
        impl DeviceEval for Square {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                (s.f[0], s.jf[0]) = (p.x[0] * p.x[0] - 1., 2. * p.x[0]);
                Default::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.device(Box::new(Square([p])));
        let c = b.build()?;
        let worker = c.worker_clone()?;
        let stop = AtomicBool::new(false);
        let mut search = DcSearch::new(&worker, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let root = search.gmin(&worker.initial(), 1e-3)?;
        let calls = worker.sparse_calls();
        assert!(calls.0 > 0 && calls.1 > 0);
        assert_eq!(c.dc(0., &Backend::Sparse)?, root);
        assert_eq!(c.dc_stats().portfolio_index, Some(0));
        assert_eq!(c.sparse_calls(), calls);
        Ok(())
    }

    #[test]
    fn reduced_dc_continuation_checks_the_released_bias() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("out");
        b.resistor(p, GROUND, 1000.);
        b.current(GROUND, p, Source::Dc(1e-3));
        b.diode(p, GROUND, 1e-10, 0.026);
        let c = b.build()?;
        let stop = AtomicBool::new(false);
        let mut reference = None;
        for enabled in [false, true] {
            let mut c = c.worker_clone()?;
            c.reduced_newton = enabled;
            let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
            let warm = path.sources(&[0.], 0.125, 1e-3)?;
            assert!(path.steps.sources > 1);
            let x = path.newton(&warm, DcTerms::CLEAN)?;
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            let w = c.workspace.lock().unwrap();
            assert_eq!(!w.newton_scratch.dc_csc.is_empty(), enabled);
            assert_eq!(*reference.get_or_insert(x[0].to_bits()), x[0].to_bits());
        }
        Ok(())
    }

    #[test]
    fn series_gmin_keeps_terminals_injections_and_short_runs() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..=520).map(|_| b.private_node()).collect();
        for pair in nodes.windows(2) {
            b.resistor(pair[0], pair[1], 50.);
        }
        b.capacitor(nodes[64], nodes[320], 1e-15);
        b.current(GROUND, nodes[256], Source::Dc(1e-6));
        b.mos1(Mos1::new(
            crate::MosType::Nmos,
            nodes[0],
            nodes[512],
            GROUND,
            GROUND,
        ));
        let c = b.build()?;
        let terms = DcTerms {
            series_gmin: true,
            ..DcTerms::CLEAN
        };
        let mut expected = vec![nodes[0], nodes[256]];
        expected.extend_from_slice(&nodes[512..]);
        assert_eq!(terms.shunts(&c.core), expected);
        assert_eq!(DcTerms::CLEAN.shunts(&c.core), nodes);
        Ok(())
    }

    #[test]
    fn gmin_floor_releases_to_the_original_weak_conductance() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let drain = b.node("drain");
        let mut mos = Mos1::new(crate::MosType::Nmos, drain, GROUND, GROUND, GROUND);
        mos.gmin = 1e-18;
        mos.isat = 0.;
        b.mos1(mos);
        b.current(GROUND, drain, Source::Dc(1e-18));
        let c = b.build()?;
        let stop = AtomicBool::new(false);
        let mut path = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
        for g in [0., GMIN_FLOOR / 2., f64::NAN, f64::INFINITY] {
            assert!(path.gmin(&[0.], g).is_err());
        }
        assert_eq!(c.dc_stats().iterations, 0);
        // Keeping the temporary shunt would halve the drain voltage.
        let x = path.gmin(&[0.], GMIN_FLOOR)?;
        assert!((x[0] - 1.).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn cutoff_drain_reports_clean_singularity_at_gmin_floor() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let drain = b.node("isolated_drain");
        let mut mos = Mos1::new(crate::MosType::Nmos, drain, GROUND, GROUND, GROUND);
        mos.gmin = 0.;
        mos.isat = 0.;
        b.mos1(mos);
        b.current(GROUND, drain, Source::Dc(1e-18));
        let c = b.build()?;
        let stop = AtomicBool::new(false);
        let mut path = DcSearch::new(&c, 0., &Backend::Auto, DcTerms::CLEAN, &stop);
        // At the smallest temporary shunt a 1 V solution still exists.
        let x = path.newton(
            &[0.],
            DcTerms {
                g: GMIN_FLOOR,
                ..DcTerms::CLEAN
            },
        )?;
        assert!((x[0] - 1.).abs() < 1e-12);
        let msg = path
            .reduce_gmin(x, GMIN_FLOOR, DcTerms::CLEAN)
            .unwrap_err()
            .to_string();
        assert!(msg.contains("1e-18 S lower bound"), "{msg}");
        for backend in [Backend::Auto, Backend::Sparse] {
            let msg = c.dc(0., &backend).unwrap_err().to_string();
            assert!(
                msg.contains("singular") && msg.contains("isolated_drain"),
                "{msg}"
            );
            assert!(msg.contains("1e-18 S lower bound"), "{msg}");
            assert!(!msg.contains("no DC path to ground"), "{msg}");
            assert!(c.dc_stats().portfolio_index.is_none());
        }
        Ok(())
    }

    #[test]
    fn rounded_away_shunt_is_distinct_from_a_missing_dc_path() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let a = b.node("sense_a");
        let b_node = b.node("sense_b");
        b.resistor(a, b_node, 1.);
        b.resistor(b_node, GROUND, 1e30);
        b.current(GROUND, a, Source::Dc(1e-12));
        let c = b.build()?;
        for backend in [Backend::Auto, Backend::Sparse] {
            let msg = c.dc(0., &backend).unwrap_err().to_string();
            assert!(msg.contains("sense_a, sense_b"), "{msg}");
            assert!(!msg.contains("no DC path to ground"), "{msg}");
        }
        Ok(())
    }

    #[test]
    fn floating_island_names_survive_factorization_and_recovery() -> Result<()> {
        for nonlinear in [false, true] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("rail");
            let left = b.node("left_pad");
            let mid = b.node("midpoint");
            let right = b.node("right_pad");
            b.voltage(rail, GROUND, Source::Dc(0.));
            b.capacitor(rail, left, 1e-9);
            b.resistor(left, mid, 3e3);
            b.resistor(mid, right, 5e3);
            b.current(mid, GROUND, Source::Dc(50e-15));
            if nonlinear {
                b.diode(rail, GROUND, 1e-15, 0.026);
            }
            let c = b.build()?;
            for backend in [Backend::Auto, Backend::Sparse] {
                let msg = c.dc(0., &backend).unwrap_err().to_string();
                assert!(
                    msg.contains("singular matrix: no DC path to ground"),
                    "{msg}"
                );
                assert!(msg.contains("left_pad, midpoint, right_pad"), "{msg}");
                assert!(!msg.contains("rail"), "{msg}");
            }
        }
        Ok(())
    }

    #[test]
    fn explicit_ic_with_charge_plan_audits_the_selected_root() -> Result<()> {
        let mut c = crate::parse_netlist("R1 pad 0 1k\nC1 pad f 1p\n.ic v(pad)=1")?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        let pad = c.node("pad").unwrap();
        let f = c.node("f").unwrap();
        assert!(c.is_charge_row(f.0));
        let terms = DcTerms {
            clamp_ic: true,
            ..DcTerms::CLEAN
        };
        // Select the clamped solve directly, bypassing projection. Holding
        // f at its initial zero leaves a detectable 1 pC charge mismatch.
        c.active_clamps = Some(Arc::from([pad, f]));
        let x = c.dc_op_with_terms(0., &c.initial(), &Backend::Auto, terms)?;
        assert_eq!((x[pad.0], x[f.0]), (1., 0.));
        assert_eq!(c.dc_stats().clean_warning, Some("unbalanced island charge"));

        // Ordinary startup keeps the explicit .ic and audits after projection.
        let x = c.initial_dc(&c.initial(), true, &Backend::Auto)?;
        assert_eq!((x[pad.0], x[f.0]), (1., 1.));
        assert_eq!(c.dc_stats().clean_warning, None);
        assert_eq!(c.dc_stats().clean_open_modes, 1);
        Ok(())
    }

    #[test]
    fn floating_capacitor_is_referenced_only_while_ic_is_clamped() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let pad = b.node("held_pad");
        b.capacitor(pad, GROUND, 1e-9);
        b.spice_ic(pad, 0.25);
        let c = b.build()?;
        let terms = DcTerms {
            clamp_ic: true,
            ..DcTerms::CLEAN
        };
        assert_eq!(
            c.dc_op_with_terms(0., &[0.], &Backend::Auto, terms)?,
            [0.25]
        );
        let msg = c.dc(0., &Backend::Auto).unwrap_err().to_string();
        assert!(msg.contains("no DC path to ground at held_pad"), "{msg}");
        assert!(msg.contains("structurally singular"), "{msg}");
        Ok(())
    }
}
