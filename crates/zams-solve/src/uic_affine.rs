//! Two-stage projection of the declared initial charge. Only the free
//! voltages enter Newton. Branch impulses never occupy a state slot.
use super::circuit_components::Components;
use super::vsrc_forest::Forest;
use super::{
    compensated_sum, inject, summed_kcl, voltage, Circuit, Core, DcTerms, Equation, EvalMode,
    Factorization, FlowRequest, FlowScratch, InjectionTails, JumpCharge, Matrix, Metrics, Result,
    Source, SourceLimit, StageReport, Workspace, GROUND,
};

#[derive(Clone, Copy, Debug, Default)]
pub struct UicStats {
    pub u1_used: u64,
    pub u1_fallback: u64,
    pub u1_factorizations: u64,
}

impl Circuit {
    /// Counts per workspace, including work discarded on fallback.
    pub fn uic_stats(&self) -> UicStats {
        self.workspace.lock().unwrap().uic_stats
    }

    fn affine_eligible(&self, target: JumpCharge) -> bool {
        let c = &self.core;
        // The front end shares an evaluator between behavioral sources
        // and physical C(Q) / R(V) cards. Only the latter can opt into
        // the static charge/resistance contract.
        let builtin = !c.has_behavioral_sources
            && c.devices.len() == c.mos1_group.len() + c.diode_charge_count + c.bsim4_batches.len();
        c.controlled_sources == 0
            && c.inductors.is_empty()
            && c.tlines.is_empty()
            && c.delay_taps.is_empty()
            && self.channels.is_empty()
            && self.evolution.is_none()
            && self.switches.is_empty()
            && self.drivers.is_empty()
            && c.norton_ports.is_empty()
            && c.ports.is_empty()
            && c.smooth.is_empty()
            && c.shorts.is_empty()
            && !c.heat_capacity.iter().any(|&v| v > 0.)
            && c.auxiliary_rows.is_empty()
            && c.implicit_rows.is_empty()
            && c.q.derivatives.is_empty()
            && c.q.corners.is_empty()
            && !c.has_negative_capacitance
            && !c.seeded_capacitor
            && c.capacitor_ic.is_empty()
            && c.jfet_ic.is_empty()
            && target.knees.is_empty()
            && target.sources.is_none_or(|s| s.holds.branches.is_empty())
            && matches!(self.source_limit, SourceLimit::Normal)
            && c.sources
                .iter()
                .all(|(_, _, s)| !matches!(s, Source::Analytic(_)))
            && (builtin || self.has_admissible_static_qr())
            && c.devices.iter().all(|d| d.0.is_time_invariant())
            && !c.osdi_may_depend_on_time
            && (c.layouts.is_empty()
                || (c.pure_osdi_transient && c.recipes.iter().all(|(r, _)| r.uic_bsim4())))
            && self.startup_voltage_sources().count() == c.kvl.len()
    }

    pub(super) fn try_uic_affine(
        &self,
        guess: &[f64],
        target: JumpCharge,
        w: &mut Workspace,
    ) -> Result<Option<(Vec<f64>, StageReport)>> {
        if self.affine_eligible(target) {
            if let Some(forest) = Forest::new(&self.core) {
                let saved = w.native.as_ref().map(|n| n.snapshots());
                let mut factors = 0;
                let result = solve(self, w, &forest, guess, target.charge, &mut factors);
                w.uic_stats.u1_factorizations += factors;
                w.lu_calls.0 += factors;
                if let Some((x, iterations)) = result {
                    w.uic_stats.u1_used += 1;
                    return Ok(Some((
                        x,
                        StageReport {
                            iterations,
                            floating_groups: vec![],
                            // Startup precedes binding the transient terminal probes.
                            jump_rates: None,
                            metrics: Metrics::default(),
                            balance: None,
                        },
                    )));
                }
                // Restore the limiter history before the ordinary jump. The
                // integrator still owns the outer terminal-bias rollback.
                if let (Some(native), Some(saved)) = (&mut w.native, saved) {
                    native.restore(&saved)?;
                }
            }
        }
        w.uic_stats.u1_fallback += 1;
        Ok(None)
    }
}

struct Drive {
    e: Vec<f64>,
    slope: Vec<f64>,
    ft: Vec<f64>,
    ft_tails: InjectionTails,
}

impl Drive {
    fn new(c: &Circuit, forest: &Forest) -> Option<Self> {
        let n = forest.column.len();
        let mut e = vec![0.; n];
        let mut slope = vec![0.; n];
        let mut ft = vec![0.; n];
        let mut ft_tails = InjectionTails::new(&c.core);
        for edge in &forest.edges {
            let wave = &c.core.sources[edge.source].2;
            let row = edge.branch;
            e[row] = wave.value(0.);
            // Source::slope and Transition::slope select the outgoing PWL
            // segment at a knot, including PULSE with zero delay.
            slope[row] = wave.slope(0.);
            if let Some(i) = c.transition_index(super::Node(row)) {
                e[row] += c.transitions[i].value(0.);
                slope[row] += c.transitions[i].slope(0.);
            }
        }
        for &(p, n, ref source) in &c.core.sources {
            if p != GROUND && c.source_branch(p.0) {
                continue;
            }
            // Source pins are stored in RHS injection order. F = f - b.
            let rate = source.slope(0.);
            ft_tails.add(&mut ft, p, -rate);
            ft_tails.add(&mut ft, n, rate);
        }
        e.iter()
            .chain(&slope)
            .chain(&ft)
            .all(|a| a.is_finite())
            .then_some(Self {
                e,
                slope,
                ft,
                ft_tails,
            })
    }
}

// A charge row sums one column of P. A KCL row sums all columns of
// an isolated component, including a singleton without storage.
#[derive(Default)]
struct Row {
    nodes: Vec<usize>,
    kcl: bool,
}

fn partition(core: &Core, forest: &Forest) -> Option<Vec<Row>> {
    let m = forest.roots.len();
    let mut groups = Components::new(m + 1);
    let col = |i: usize| forest.column.get(i).copied().flatten().unwrap_or(m);
    // Build charge connectivity from the structural stamps, retaining
    // grounded pins and excluding pure series conductances. The descriptor
    // of the native Berkeley model is a superset of its charge pattern.
    for &(p, n, _) in &core.capacitors {
        groups.join(col(p.0), col(n.0));
    }
    for layout in core.layouts.iter() {
        let [d, s, g, b, sb, db, mid] = layout.bsim4_charge_nodes()?;
        for pin in [d, s, b, mid] {
            groups.join(col(g.0), col(pin.0));
        }
        groups.join(col(sb.0), col(s.0));
        groups.join(col(db.0), col(d.0));
    }
    for dev in &core.devices {
        let dev = &dev.0;
        if dev.has_nonlinear_charge() {
            // A static C(Q) card deposits opposite charges on its first
            // two pins. Additional voltage inputs control the magnitude
            // but do not transfer charge between components.
            if dev.ax_static_qr_eligible() {
                let [p, n, ..] = dev.nodes() else {
                    return None;
                };
                groups.join(col(p.0), col(n.0));
                continue;
            }
            for (r, &i) in dev.nodes().iter().enumerate() {
                for (k, &j) in dev.nodes().iter().enumerate() {
                    if dev.charge_entry(r, k) {
                        let pin = if dev.charge_conserving_terminals() {
                            j
                        } else {
                            GROUND
                        };
                        groups.join(col(i.0), col(pin.0));
                    }
                }
            }
        }
    }
    let grounded = groups.root(m);
    let mut rows: Vec<_> = (0..m).map(|_| Row::default()).collect();
    let mut representative = vec![None; m + 1];
    for (j, row) in rows.iter_mut().enumerate() {
        let root = groups.root(j);
        if root != grounded && representative[root].is_none() {
            representative[root] = Some(j);
            row.kcl = true;
        }
    }
    for (i, &column) in forest.column.iter().enumerate() {
        if let Some(j) = column {
            if !rows[j].kcl {
                rows[j].nodes.push(i);
            }
            if let Some(k) = representative[groups.root(j)] {
                rows[k].nodes.push(i);
            }
        }
    }
    Some(rows)
}

// A private frozen m by m pattern and sparse_lu symbolic plan. The
// converged numeric factor is also the Stage 2 factor, with no restamp.
struct Reduced {
    rows: Vec<Row>,
    matrix: Matrix,
    lu: Option<Factorization>,
    scale: Vec<f64>,
}

impl Reduced {
    fn new(core: &Core, forest: &Forest, g: &Matrix, workers: usize) -> Option<Self> {
        let rows = partition(core, forest)?;
        let m = rows.len();
        let mut matrix = Matrix::new(m);
        for (r, row) in rows.iter().enumerate() {
            let pattern = if row.kcl { g } else { &core.q.pat };
            for &i in &row.nodes {
                for &(j, _) in pattern.row(i) {
                    if let Some(k) = forest.column[j] {
                        matrix.add(r, k, 1.);
                    }
                }
            }
        }
        matrix.freeze();
        let lu = if m == 0 {
            None
        } else {
            Some(Factorization::symbolic_sparse(&matrix, workers, &Default::default()).ok()?)
        };
        Some(Self {
            rows,
            matrix,
            lu,
            scale: vec![0.; m],
        })
    }

    fn factor(&mut self, forest: &Forest, g: &Matrix, cap: &Matrix, count: &mut u64) -> Option<()> {
        for entry in self.matrix.entries_mut() {
            entry.1 = 0.;
        }
        for (r, row) in self.rows.iter().enumerate() {
            let tangent = if row.kcl { g } else { cap };
            for &i in &row.nodes {
                for &(j, v) in tangent.row(i) {
                    if let Some(k) = forest.column[j] {
                        if v != 0. {
                            *self.matrix.checked_entry_mut(r, k)? += v;
                        }
                    }
                }
            }
            let slots = self.matrix.row_slots(r);
            let entries = &mut self.matrix.entries_mut()[slots];
            let peak = entries.iter().map(|v| v.1.abs()).fold(0., f64::max);
            if peak == 0. || !peak.is_finite() {
                return None;
            }
            self.scale[r] = peak;
            for (_, v) in entries {
                *v /= peak;
            }
        }
        if let Some(lu) = &mut self.lu {
            lu.sparse_numeric()?.factor(&self.matrix).ok()?;
            *count += 1;
        }
        Some(())
    }

    fn solve(&mut self, charge: &[f64], flow: &[f64], tails: &InjectionTails) -> Option<Vec<f64>> {
        let Some(lu) = &mut self.lu else {
            return Some(vec![]);
        };
        let rhs: Vec<_> = self
            .rows
            .iter()
            .zip(&self.scale)
            .map(|(row, scale)| {
                let sum = if row.kcl {
                    summed_kcl(&row.nodes, flow, &tails.0)
                } else {
                    summed_kcl(&row.nodes, charge, &[])
                };
                -sum / scale
            })
            .collect();
        let (x, _) = lu.solve(&self.matrix, &rhs).ok()?;
        x.iter().all(|v| v.is_finite()).then_some(x)
    }
}

fn solve(
    c: &Circuit,
    w: &mut Workspace,
    forest: &Forest,
    guess: &[f64],
    q_uic: &[f64],
    factors: &mut u64,
) -> Option<(Vec<f64>, usize)> {
    let drive = Drive::new(c, forest)?;
    let d = forest.offset(&drive.e);
    let mut y: Vec<_> = forest.roots.iter().map(|&i| guess[i]).collect();
    // An .ic defines charge, never a forest edge. Decline inconsistent
    // clamps, including two incompatible declarations on one floating tree.
    let mut fixed = vec![None; y.len()];
    for &pin in &c.core.ic_nodes {
        let i = pin.0;
        let value = c.core.init[i] - d[i];
        if let Some(j) = forest.column[i] {
            if *fixed[j].get_or_insert(value) != value {
                return None;
            }
        } else if value != 0. {
            return None;
        }
    }
    let mut reduced = Reduced::new(&c.core, forest, &w.matrix, w.workers)?;
    let mut flow = FlowScratch::default();
    let mut q = Vec::new();
    for iter in 1..=32 {
        let mut x = forest.expand(&y, &d);
        // Unlimited, unprojected J, F, Q and C, with all source currents
        // still zero. Explicit Q_t is excluded by the eligibility gate.
        w.mode = EvalMode::SAMPLE;
        w.stamp(c, 0., &x, Equation::Transient(0., &[]));
        if w.native_error.take().is_some()
            || w.limited
            || w.prepared
                .iter()
                .any(|p| p.out.dq_dt.iter().any(|&v| v != 0.))
        {
            return None;
        }
        c.core.q.linear_into(&x, w.workers, &mut q).ok()?;
        c.physical_flow_into(
            0.,
            &x,
            DcTerms::CLEAN,
            true,
            w.native.as_ref(),
            Some(FlowRequest::Uic(&w.prepared, &mut q, w.workers)),
            &mut flow,
        );
        if let Some(native) = &w.native {
            for (v, value) in q.iter_mut().zip(&native.q) {
                *v += value;
            }
        }
        let cap = c.total_capacitance(0., &x, w.native.as_mut(), Some(&w.prepared), &[], &mut flow);
        let dq: Vec<_> = q.iter().zip(q_uic).map(|(v, target)| v - target).collect();
        if iter == 1 || c.traits().nonlinear() {
            reduced.factor(forest, &w.matrix, &cap, factors)?;
        }
        let delta = reduced.solve(&dq, &flow.r, &flow.tails)?;
        let step = delta.iter().map(|v| v.abs()).fold(0., f64::max);
        if delta
            .iter()
            .zip(&y)
            .any(|(v, a)| v.abs() > 2e-13 * (1. + a.abs()))
        {
            let damping = if c.traits().nonlinear() && step > 0.5 {
                0.5 / step
            } else {
                1.
            };
            for (a, v) in y.iter_mut().zip(delta) {
                *a += damping * v;
            }
            continue;
        }

        flow.tails.finish(&mut flow.r);
        let impulse = forest.sweep(dq.clone());
        let dd = forest.offset(&drive.slope);
        // Differential RHS = -(F + C d'), algebraic RHS = -(J d' + F_t).
        let plus = |a: &Matrix, b: &[f64]| -> Vec<_> {
            a.product_rows(&dd).zip(b).map(|(v, f)| v + f).collect()
        };
        let dy = reduced.solve(
            &plus(&cap, &flow.r),
            &plus(&w.matrix, &drive.ft),
            &drive.ft_tails,
        )?;
        let rate = forest.expand(&dy, &dd);
        let finite = forest.sweep(
            cap.product_rows(&rate)
                .zip(&flow.r)
                .map(|(a, b)| a + b)
                .collect(),
        );
        for edge in &forest.edges {
            x[edge.branch] = finite[edge.branch];
        }
        let check = Verification {
            forest,
            rows: &reduced.rows,
            circuit: c,
            e: &drive.e,
            cap: &cap,
            g: &w.matrix,
        };
        return check
            .passes(&x, &rate, &impulse, &dq, q_uic, &flow)
            .then_some((x, iter));
    }
    None
}

struct Verification<'a> {
    forest: &'a Forest,
    rows: &'a [Row],
    circuit: &'a Circuit,
    e: &'a [f64],
    cap: &'a Matrix,
    g: &'a Matrix,
}

fn small(value: f64, scale: f64, floor: f64) -> bool {
    value.is_finite()
        && scale.is_finite()
        && floor.is_finite()
        && value.abs() <= floor + 2e-10 * scale
}

impl Verification<'_> {
    fn passes(
        &self,
        x: &[f64],
        rate: &[f64],
        impulse: &[f64],
        dq: &[f64],
        q_uic: &[f64],
        flow: &FlowScratch,
    ) -> bool {
        // Reassemble both full systems in original MNA order, including
        // every eliminated root and every discarded charge equation.
        // Restamp the complete derivative of the original RHS without
        // using either Stage 2 input (d' or F_t). This also checks the
        // sign and pin order of the current ramps in an algebraic row.
        let mut db = vec![0.; x.len()];
        let mut tails = InjectionTails::new(&self.circuit.core);
        for (p, n, wave) in &self.circuit.core.sources {
            let slope = wave.slope(0.);
            tails.add(&mut db, *p, slope);
            tails.add(&mut db, *n, -slope);
        }
        for tr in self.circuit.transitions.iter() {
            tails.add(&mut db, tr.branch, tr.slope(0.));
        }
        let mut jump = dq.to_vec();
        let mut finite = flow.r.clone();
        let mut qs: Vec<_> = q_uic
            .iter()
            .zip(dq)
            .map(|(q, d)| q.abs() + d.abs())
            .collect();
        let mut fs = flow.scale.clone();
        for edge in &self.forest.edges {
            let b = edge.branch;
            for (node, sign) in [(edge.p, 1.), (edge.n, -1.)] {
                inject(&mut jump, node, sign * impulse[b]);
                inject(&mut qs, node, impulse[b].abs());
                inject(&mut finite, node, sign * x[b]);
                inject(&mut fs, node, x[b].abs());
            }
            let kvl = |v: &[f64], rhs: f64| {
                let (p, n) = (voltage(v, edge.p), voltage(v, edge.n));
                small(p - n - rhs, p.abs() + n.abs() + rhs.abs(), 1e-14)
            };
            if !kvl(x, self.e[b]) || !kvl(rate, db[b]) {
                return false;
            }
        }
        for i in 0..x.len() {
            for &(j, v) in self.cap.row(i) {
                let term = v * rate[j];
                finite[i] += term;
                fs[i] += term.abs();
                qs[i] += (v * x[j]).abs();
            }
            // The native series-current stamp may have already subtracted
            // two close pin voltages. Bound their input rounding in amperes
            // using the original (unscaled) conductance row.
            let roundoff = 4.
                * f64::EPSILON
                * self
                    .g
                    .row(i)
                    .iter()
                    .map(|&(j, a)| (a * x[j]).abs())
                    .sum::<f64>();
            if !small(jump[i], qs[i], 1e-27) || !small(finite[i], fs[i], 1e-15 + roundoff) {
                return false;
            }
        }
        // Independent of the projected matrix and its RHS. Branch-current
        // derivatives cancel within every complete tree in this sum.
        for row in self.rows.iter().filter(|row| row.kcl) {
            let mut scale = 0.;
            let current = compensated_sum(row.nodes.iter().map(|&i| {
                scale += db[i].abs();
                compensated_sum(self.g.row(i).iter().map(|&(j, a)| {
                    let term = a * rate[j];
                    scale += term.abs();
                    term
                }))
            }));
            let error = current - summed_kcl(&row.nodes, &db, &tails.0);
            if !small(error, scale, 1e-20) {
                return false;
            }
        }
        true
    }
}
