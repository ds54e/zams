//! Forward form of the cell tape's implicit stage and charge-jump equations.
use super::*;
use crate::floquet::{Boundary, Phases};

use crate::Complex64 as Z;
use std::f64::consts::TAU;

struct TangentStage {
    forcing: Vec<(f64, f64)>,
    lu: Arc<AdjointLu>,
    parents: Vec<(usize, Matrix)>,
    left_time: Vec<f64>,
    right_time: Vec<f64>,
    // (residual row, originating event, dR/dtau)
    ramps: Vec<(usize, usize, f64)>,
}

struct CrossingTime {
    event: usize,
    normal: Vec<(Node, f64)>,
    rate: f64,
    pinned: bool,
}

struct Landing {
    ties: Vec<CrossingTime>,
    event: usize,
    normal: Vec<(Node, f64)>,
    velocity: Vec<f64>,
    rate: f64,
}

enum EndTime {
    Fixed,
    FromStart,
    FromEvent(usize),
    Landing(Landing),
}

struct TangentStep {
    groups: Arc<[Vec<usize>]>,
    start: Point,
    end: Point,
    stages: Vec<TangentStage>,
    end_time: EndTime,
}

struct Jump {
    t: f64,
    flow_row: Vec<Option<usize>>,
    // Differential rows in the extra block for a source-constrained jump.
    rate_rows: Vec<usize>,
    corrections: Vec<(usize, Vec<f64>, Vec<f64>)>,
    lu: AdjointLu,
    charge: Matrix,
    time: Vec<f64>,
    ramps: Vec<(usize, usize, f64)>,
}

enum Op {
    Step(TangentStep),
    Jump(Box<Jump>),
}

/// Factored one-period map on MNA perturbations. Every application streams
/// sparse stage products and solves; storage is independent of the number of
/// Arnoldi vectors subsequently requested.
pub struct Monodromy {
    n: usize,
    cell_dimension: usize,
    ops: Vec<Op>,
    events: usize,
}

fn lift(m: Matrix, phases: Option<&Phases>) -> Matrix {
    match phases {
        Some(p) => p.lift(m),
        None => m,
    }
}

// A transition's KVL residual contains -V(t-tau).
fn ramp_columns(segment: &Segment, t: f64, h: f64, scale: f64, out: &mut Vec<(usize, usize, f64)>) {
    for &(i, event) in &segment.ramp_origins {
        let tr = &segment.circuit.transitions[i];
        let (lo, hi) = time_stencil(t, h);
        out.push((
            tr.branch.0,
            event,
            scale * (tr.value(hi) - tr.value(lo)) / (hi - lo),
        ));
    }
}

fn add_row(dest: &mut Matrix, i: usize, src: &Matrix, row: usize, scale: f64) {
    for &(j, v) in src.row(row) {
        dest.add(i, j, scale * v);
    }
}

impl TangentStep {
    fn build(
        segment: &Segment,
        start: &Point,
        step: &Step,
        phases: Option<&Phases>,
        pool: &mut AdjointPool,
        cache: &mut StepCache,
        groups: Arc<[Vec<usize>]>,
    ) -> Result<Self> {
        let h = step.end.t - start.t;
        // A Gear step needs an older charge tangent outside the one-step map.
        if step.method == Method::Gear2 {
            return Err(error("monodromy requires a one-step method without Gear history").into());
        }
        if !(h > 0. && h.is_finite()) {
            return Err(error("invalid monodromy step width").into());
        }
        if phases.is_some() && step.guard.is_some() {
            return Err(
                error("Bloch boundary requires fixed event times in the repeated cell").into(),
            );
        }
        let points: &[_] = match step.middle() {
            Some(mid) => &[start, mid, &step.end],
            None => &[start, &step.end],
        };
        // Sum floating KCL before adding alpha*C. At recovery edges
        // C/h can otherwise erase the entire return path. Apply the same
        // row operation to histories, event time columns and PAC drives.
        let (biases, mut stages) = linearize_step_with_pool(
            &segment.circuit,
            points,
            step,
            h,
            |mut m| {
                for group in groups.iter() {
                    for &row in &group[1..] {
                        for (j, v) in m.row(row).to_vec() {
                            m.add(group[0], j, v);
                        }
                    }
                }
                lift(m, phases)
            },
            pool,
            cache,
        )?;
        for stage in &mut stages {
            for column in &mut stage.time {
                if !column.is_empty() {
                    for group in groups.iter() {
                        column[group[0]] = group.iter().map(|&i| column[i]).sum();
                    }
                }
            }
        }
        let n = biases[0].f.dim();
        let end_time = if let Some(g) = &step.guard {
            let (velocity, rate) = guard_velocity(g, &biases, &stages, &mut vec![0.; n])?;
            let mut ties = vec![];
            for tie in &g.ties {
                let rate = normal_product(&tie.normal, &velocity);
                if !rate.is_finite() || rate.abs() <= g.min_rate {
                    return Err(CellError::Grazing(tie.event));
                }
                ties.push(CrossingTime {
                    event: tie.event,
                    normal: tie.normal.clone(),
                    rate,
                    pinned: tie.change.is_none(),
                });
            }
            EndTime::Landing(Landing {
                ties,
                event: g.event,
                normal: g.normal.clone(),
                velocity,
                rate,
            })
        } else if let Some(event) = step.corner_origin {
            EndTime::FromEvent(event)
        } else if step.moving_end {
            EndTime::FromStart
        } else {
            EndTime::Fixed
        };
        let mut factors = Vec::with_capacity(stages.len());
        for (k, stage) in stages.into_iter().enumerate() {
            let mut ramps = vec![];
            ramp_columns(segment, points[k + 1].t, h, 1., &mut ramps);
            let mut parents = Vec::with_capacity(stage.history.len());
            let mut forcing = Vec::with_capacity(2);
            forcing.push((points[k + 1].t, 1.));
            for term in stage.history {
                if term.flow != 0. {
                    forcing.push((biases[term.parent].t, term.flow));
                }
                let b = &biases[term.parent];
                let mut rhs = Matrix::new(n);
                for i in 0..n {
                    add_row(&mut rhs, i, &b.q, i, term.charge);
                    if term.flow != 0. {
                        add_row(&mut rhs, i, &b.f, i, -term.flow);
                    }
                }
                ramp_columns(segment, b.t, h, term.flow, &mut ramps);
                parents.push((term.parent, rhs));
            }
            let [left_time, right_time, _] = stage.time;
            cache.factors[k] = Some(stage.lu.clone());
            factors.push(TangentStage {
                forcing,
                lu: stage.lu,
                parents,
                left_time,
                right_time,
                ramps,
            });
        }
        Ok(Self {
            groups,
            start: start.clone(),
            end: step.end.clone(),
            stages: factors,
            end_time,
        })
    }

    fn apply(
        &self,
        states: &mut [Vec<f64>],
        time: &mut f64,
        events: &mut [f64],
        work: &mut Vec<f64>,
        mut tone: Option<&mut Tone>,
    ) -> Result<()> {
        let mut end = match self.end_time {
            EndTime::FromStart => *time,
            EndTime::FromEvent(i) => events[i],
            _ => 0.,
        };
        for (k, stage) in self.stages.iter().enumerate() {
            let (parents, outputs) = states.split_at_mut(k + 1);
            let rhs = &mut outputs[0];
            rhs.fill(0.);
            stage.add_parents(parents, rhs);
            subtract_scaled(rhs, &stage.left_time, *time);
            subtract_scaled(rhs, &stage.right_time, end);
            for &(row, event, a) in &stage.ramps {
                rhs[row] -= a * events[event];
            }
            if let Some(tone) = tone.as_ref() {
                for &(t, w) in &stage.forcing {
                    let z = tone.phase(t) * w;
                    for group in self.groups.iter() {
                        for &i in &group[1..] {
                            rhs[group[0]] += tone.part(z * tone.drive[i]);
                        }
                    }
                    for (r, &b) in rhs.iter_mut().zip(tone.drive) {
                        *r += tone.part(z * b);
                    }
                }
            }
            stage.lu.solve(rhs, work)?;
        }
        let (parents, outputs) = states.split_at_mut(self.stages.len());
        let out = &mut outputs[0];
        if let EndTime::Landing(g) = &self.end_time {
            end = -normal_product(&g.normal, out) / g.rate;
            for tie in &g.ties {
                let dt = -normal_product(&tie.normal, out) / tie.rate;
                if !dt.is_finite() {
                    return Err(error("non-finite Floquet tangent").into());
                }
                if tie.pinned
                    && tone.is_some()
                    && (dt - end).abs() > 1e-10 * dt.abs().max(end.abs())
                {
                    return Err(CellError::AmbiguousTie(tie.event));
                }
                events[tie.event] = dt;
            }
            subtract_scaled(out, &g.velocity, -end);
            check_tangent(out, "non-finite Floquet tangent")?;
            events[g.event] = end;
        }
        if let Some(tone) = &mut tone {
            // Differentiate h/2 (y0 exp(-jwt0) + y1 exp(-jwt1)) on
            // each smooth interval. Adjacent intervals use opposite
            // limits at a jump, yielding (y- - y+) delta_t.
            let h = self.end.t - self.start.t;
            for (p, dx, dt) in [(&self.start, &parents[0], *time), (&self.end, &*out, end)] {
                let phase = tone.read_phase(p.t) * 0.5;
                let measure = Z::new(end - *time, -tone.omega * h * dt);
                for (sum, &node) in tone.integrals.iter_mut().zip(tone.nodes) {
                    *sum += phase
                        * (measure * crate::voltage(&p.x, node)
                            + Z::new(h * crate::voltage(dx, node), 0.));
                }
            }
        }
        *time = end;
        states.swap(0, self.stages.len());
        Ok(())
    }
}

// A later algebraic projection can discard a divergent intermediate state.
fn check_tangent(x: &[f64], message: &str) -> Result<()> {
    if x.iter().any(|a| !a.is_finite()) {
        return Err(error(message).into());
    }
    Ok(())
}

fn normal_product(normal: &[(Node, f64)], x: &[f64]) -> f64 {
    normal
        .iter()
        .map(|&(node, a)| a * crate::voltage(x, node))
        .sum()
}

fn subtract_scaled(out: &mut [f64], v: &[f64], scale: f64) {
    for (x, y) in out.iter_mut().zip(v) {
        *x -= scale * y;
    }
}

impl TangentStage {
    fn add_parents(&self, states: &[Vec<f64>], rhs: &mut [f64]) {
        for (j, m) in &self.parents {
            let x = &states[*j];
            for (i, b) in rhs.iter_mut().enumerate() {
                *b += m.boundary_product(i, x);
            }
        }
    }
}

impl Jump {
    // With linear storage, P = [Q_d; F_a] can leave a source current,
    // a cutset voltage or a winding current combination undetermined.
    // The outgoing DAE fixes the finite state x via
    //     F_d x + Q_d x' = b_d,   F_a x' = b'_a.
    // Each free rate in ker(P) can instead carry an impulse z in that
    // same direction. Integrated KCL/KVL then conserves Q_d x + F_d z.
    fn constrained_projection(
        c: &Circuit,
        point: &Point,
        projection: &Matrix,
        rows: &[usize],
    ) -> Result<Matrix> {
        if c.traits().nl_charge {
            return Err(CellError::SingularProjection);
        }
        let n = projection.dim();
        let (flow, _) = c.transient_jacobians(point.t, &point.x)?;
        let null =
            crate::linear::jump_nullspace(projection).map_err(|_| CellError::SingularProjection)?;
        let mut system = Matrix::new(2 * n);
        for i in 0..n {
            for &(j, a) in projection.row(i) {
                system.add(i, j, a);
                // Only pivot columns are needed for x'. The other
                // slots hold the impulse amplitudes in the upper block.
                if null.get(j, j) == 0. {
                    system.add(n + i, n + j, a);
                }
            }
        }
        for &i in rows {
            for &(j, a) in flow.row(i) {
                system.add(n + i, j, a);
                for &(k, weight) in null.row(j) {
                    system.add(i, n + k, a * weight);
                }
            }
        }
        Ok(system)
    }

    fn build(
        pre: &Segment,
        post: &Segment,
        phases: Option<&Phases>,
        pool: &mut AdjointPool,
    ) -> Result<Self> {
        let left = pre.last();
        let right = &post.start;
        let c = &post.circuit;
        let n = left.x.len();
        let (mut projection, rows) = c.jump_linearization(right.t, &right.x)?;
        let minus = lift(pre.circuit.capacitance(left.t, &left.x)?, phases);
        let dim = minus.dim();
        let mut charge = Matrix::new(dim);
        for base in (0..dim).step_by(n.max(1)) {
            for &i in &rows {
                add_row(&mut charge, i + base, &minus, i + base, 1.);
            }
        }
        let mut flow_row: Vec<_> = (0..n).map(Some).collect();
        for &i in &rows {
            flow_row[i] = None;
        }
        for group in c.floating_charge_groups() {
            for &i in group {
                flow_row[i] = Some(group[0]);
            }
        }
        if let Some(phases) = phases {
            // Apply phase to the original KCL stamps before forming summed
            // floating-group rows in the post-event projection.
            let (f, q) = c.transient_jacobians(right.t, &right.x)?;
            let f = phases.lift_jump_flow(f, c)?;
            let q = phases.lift(q);
            projection = Matrix::new(dim);
            for base in [0, n] {
                for &i in &rows {
                    add_row(&mut projection, i + base, &q, i + base, 1.);
                }
                for (i, target) in flow_row.iter().enumerate() {
                    if let Some(row) = target {
                        add_row(&mut projection, *row + base, &f, i + base, 1.);
                    }
                }
            }
        }
        let (lu, rate_rows) = match pool.factor_matrix(&projection) {
            Ok(lu) => (lu, Vec::new()),
            Err(_) if phases.is_none() => {
                let system = Self::constrained_projection(c, right, &projection, &rows)?;
                let lu = pool
                    .factor_matrix(&system)
                    .map_err(|_| CellError::SingularProjection)?;
                (lu, rows.clone())
            }
            Err(_) => return Err(CellError::SingularProjection),
        };
        let h = left.t
            - pre
                .steps
                .iter()
                .rev()
                .nth(1)
                .map_or(pre.start.t, |s| s.end.t);
        let mut time = vec![];
        if pre.steps.last().is_some_and(|s| s.guard.is_some()) {
            let (ft, qt) = time_partials(c, right, h)?;
            let (_, old_qt) = time_partials(&pre.circuit, left, h)?;
            time.resize(n, 0.);
            for &i in &rows {
                time[i] = qt[i] - old_qt[i];
            }
            for (i, target) in flow_row.iter().enumerate() {
                if let Some(row) = target {
                    time[*row] += ft[i];
                }
            }
            if !rate_rows.is_empty() {
                time.resize(2 * n, 0.);
                for &i in &rate_rows {
                    time[n + i] = ft[i];
                }
            }
        }
        let mut ramps = vec![];
        ramp_columns(post, right.t, h, 1., &mut ramps);
        let ramps = ramps
            .into_iter()
            .filter_map(|(i, e, a)| flow_row[i].map(|r| (r, e, a)))
            .collect();
        Ok(Self {
            t: right.t,
            flow_row,
            rate_rows,
            corrections: pre
                .steps
                .last()
                .and_then(|s| s.guard.as_ref())
                .into_iter()
                .flat_map(|g| &g.ties)
                .filter_map(|tie| {
                    let (change, flow) = tie.change.as_ref()?;
                    let mut delta = vec![0.; dim];
                    for &i in &rows {
                        delta[i] = flow[i];
                    }
                    Some((tie.event, delta, change.clone()))
                })
                .collect(),
            lu,
            charge,
            time,
            ramps,
        })
    }
}

pub(crate) struct Tone<'a> {
    pub start: f64,
    pub hz: f64,
    pub omega: f64,
    pub imaginary: bool,
    pub drive: &'a [Z],
    pub nodes: &'a [Node],
    pub integrals: Vec<Z>,
}
impl Tone<'_> {
    fn phase(&self, t: f64) -> Z {
        let (s, c) = (TAU * self.hz * (t - self.start)).sin_cos();
        Z::new(c, s)
    }
    fn part(&self, z: Z) -> f64 {
        if self.imaginary {
            z.im
        } else {
            z.re
        }
    }
    fn read_phase(&self, t: f64) -> Z {
        let (s, c) = (-self.omega * (t - self.start)).sin_cos();
        if self.imaginary {
            Z::new(-s, c)
        } else {
            Z::new(c, s)
        }
    }
}

impl CellTape {
    pub(crate) fn initial_circuit(&self) -> &Circuit {
        &self.segments[0].circuit
    }
    pub fn monodromy(&self, boundary: Boundary<'_>) -> Result<Monodromy> {
        let n = self.segments[0].start.x.len();
        let phases = match boundary {
            Boundary::Periodic => None,
            Boundary::Bloch { k, entries } => Some(Phases::new(k, entries, n)?),
        };
        // Reuse symbolic analysis across the full sequence of steps and jumps.
        let mut pool = AdjointPool::new(self.workers);
        let mut ops = Vec::with_capacity(self.step_count() + self.segments.len() - 1);
        for (i, segment) in self.segments.iter().enumerate() {
            if i > 0 {
                ops.push(Op::Jump(Box::new(Jump::build(
                    &self.segments[i - 1],
                    segment,
                    phases.as_ref(),
                    &mut pool,
                )?)));
            }
            // Share identical factors only within a continuous segment.
            let c = &segment.circuit;
            let groups: Arc<[Vec<usize>]> =
                if phases.is_none() && c.has_diffusion() && c.projects_floating_kcl() {
                    c.floating_charge_groups()
                        .iter()
                        .filter(|g| g.iter().all(|&i| !c.device_storage(i)))
                        .cloned()
                        .collect()
                } else {
                    Arc::default()
                };
            let mut cache = StepCache::default();
            let mut start = &segment.start;
            for step in &segment.steps {
                ops.push(Op::Step(TangentStep::build(
                    segment,
                    start,
                    step,
                    phases.as_ref(),
                    &mut pool,
                    &mut cache,
                    groups.clone(),
                )?));
                start = &step.end;
            }
        }
        Ok(Monodromy {
            n: if phases.is_some() { 2 * n } else { n },
            cell_dimension: n,
            ops,
            events: self.path.events.len(),
        })
    }
}

impl Monodromy {
    /// Number of MNA unknowns in one cell, and dimension of one k sector.
    pub fn cell_dimension(&self) -> usize {
        self.cell_dimension
    }

    /// Real vector length accepted by `apply` (doubled for a Bloch boundary).
    pub fn dimension(&self) -> usize {
        self.n
    }

    /// Apply the signed forward one-period derivative to a single direction.
    pub fn apply(&self, v: &[f64]) -> Result<Vec<f64>> {
        Ok(self.apply_with_time(v)?.0)
    }

    /// Return the state tangent and directional return-time derivative dT/dx · v.
    pub fn apply_with_time(&self, v: &[f64]) -> Result<(Vec<f64>, f64)> {
        self.propagate(v, None)
    }

    pub(crate) fn propagate(&self, v: &[f64], tone: Option<&mut Tone>) -> Result<(Vec<f64>, f64)> {
        self.propagate_observed(v, tone, |_| {})
    }

    // Each step endpoint and outgoing jump corresponds to one sample
    // after the initial point in CellTape::samples().
    pub(crate) fn propagate_observed(
        &self,
        v: &[f64],
        mut tone: Option<&mut Tone>,
        mut observe: impl FnMut(&[f64]),
    ) -> Result<(Vec<f64>, f64)> {
        if v.len() != self.n || v.iter().any(|a| !a.is_finite()) {
            return Err(error("invalid monodromy perturbation").into());
        }
        // Left endpoint, optional TR stage and right endpoint. Rotate the
        // finished state into slot zero without copying any coordinates.
        let mut states = [v.to_vec(), vec![0.; self.n], vec![0.; self.n]];
        let mut work = vec![0.; self.n];
        let mut events = vec![0.; self.events];
        let mut time = 0.;
        for op in &self.ops {
            match op {
                Op::Step(step) => step.apply(
                    &mut states,
                    &mut time,
                    &mut events,
                    &mut work,
                    tone.as_deref_mut(),
                )?,
                Op::Jump(jump) => {
                    let [x, rhs, _] = &mut states;
                    for (dst, value) in rhs.iter_mut().zip(jump.charge.product_rows(x)) {
                        *dst = value;
                    }
                    if !jump.rate_rows.is_empty() {
                        rhs.resize(2 * self.n, 0.);
                    }
                    subtract_scaled(rhs, &jump.time, time);
                    for &(row, event, a) in &jump.ramps {
                        rhs[row] -= a * events[event];
                    }
                    if let Some(tone) = tone.as_ref() {
                        let z = tone.phase(jump.t);
                        for (row, &b) in jump.flow_row.iter().zip(tone.drive) {
                            if let Some(i) = row {
                                rhs[*i] += tone.part(z * b);
                                if !jump.rate_rows.is_empty() {
                                    rhs[self.n + i] += tone.part(z * b * Z::new(0., TAU * tone.hz));
                                }
                            }
                        }
                        for &i in &jump.rate_rows {
                            rhs[self.n + i] += tone.part(z * tone.drive[i]);
                        }
                    }
                    for (event, flow, change) in &jump.corrections {
                        let delta = events[*event] - time;
                        subtract_scaled(rhs, flow, -delta);
                        if let Some(tone) = &mut tone {
                            let z = tone.read_phase(jump.t) * delta;
                            for (sum, &node) in tone.integrals.iter_mut().zip(tone.nodes) {
                                *sum -= z * crate::voltage(change, node);
                            }
                        }
                    }
                    jump.lu.solve(rhs, &mut work)?;
                    rhs.truncate(self.n);
                    std::mem::swap(x, rhs);
                }
            };
            observe(&states[0]);
        }
        if !time.is_finite() {
            return Err(error("non-finite Floquet tangent").into());
        }
        let [x, _, _] = states;
        Ok((x, time))
    }
}

impl Monodromy {
    /// Reverse the factored operations, including the shared time and
    /// persistent ramp origins. No columns of the period map are assembled.
    pub fn apply_transpose(&self, v: &[f64]) -> Result<Vec<f64>> {
        if v.len() != self.n || v.iter().any(|a| !a.is_finite()) {
            return Err(error("invalid monodromy covector").into());
        }
        let mut states = [v.to_vec(), vec![0.; self.n], vec![0.; self.n]];
        let mut work = vec![0.; self.n];
        let mut events = vec![0.; self.events];
        let mut time = 0.;
        for op in self.ops.iter().rev() {
            let [x, pre, _] = &mut states;
            match op {
                Op::Jump(jump) => {
                    if !jump.rate_rows.is_empty() {
                        x.resize(2 * self.n, 0.);
                    }
                    jump.lu.solve_transpose(x, &mut work)?;
                    time -= dot(x, &jump.time);
                    x.truncate(self.n);
                    for &(row, event, a) in &jump.ramps {
                        events[event] -= a * x[row];
                    }
                    for (event, flow, _) in &jump.corrections {
                        let weight = dot(x, flow);
                        events[*event] += weight;
                        time -= weight;
                    }
                    pre.fill(0.);
                    transpose_add(pre, &jump.charge, x, 1.);
                    std::mem::swap(x, pre);
                }
                Op::Step(step) => {
                    let mut end = time;
                    time = 0.;
                    if let EndTime::Landing(g) = &step.end_time {
                        let weight = (end + events[g.event] + dot(&g.velocity, x)) / g.rate;
                        for &(node, a) in &g.normal {
                            if node != GROUND {
                                x[node.0] -= a * weight;
                            }
                        }
                        for tie in &g.ties {
                            for &(node, a) in &tie.normal {
                                if node != GROUND {
                                    x[node.0] -= a * events[tie.event] / tie.rate;
                                }
                            }
                        }
                        end = 0.;
                    }
                    let count = step.stages.len();
                    states.swap(0, count);
                    for parent in &mut states[..count] {
                        parent.fill(0.);
                    }
                    for (k, stage) in step.stages.iter().enumerate().rev() {
                        let (parents, outputs) = states.split_at_mut(k + 1);
                        let y = &mut outputs[0];
                        stage.lu.solve_transpose(y, &mut work)?;
                        time -= dot(y, &stage.left_time);
                        end -= dot(y, &stage.right_time);
                        for &(row, event, a) in &stage.ramps {
                            events[event] -= a * y[row];
                        }
                        for (j, m) in &stage.parents {
                            transpose_add(&mut parents[*j], m, y, 1.);
                        }
                    }
                    match step.end_time {
                        EndTime::FromStart => time += end,
                        EndTime::FromEvent(i) => events[i] += end,
                        _ => (),
                    }
                }
            }
        }
        let [x, _, _] = states;
        if !time.is_finite() || x.iter().chain(&events).any(|a| !a.is_finite()) {
            return Err(error("non-finite transposed monodromy").into());
        }
        Ok(x)
    }
}
