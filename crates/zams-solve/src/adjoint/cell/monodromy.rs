//! Forward form of the cell tape's implicit stage and charge-jump equations.
use super::*;
use crate::floquet::{Boundary, Phases};
use crate::sparse_lu::SparseLuBackend;

struct TangentStage {
    lu: GpLu,
    parents: Vec<(usize, Matrix)>,
    left_time: Vec<f64>,
    right_time: Vec<f64>,
    // (residual row, originating event, dR/dtau)
    ramps: Vec<(usize, usize, f64)>,
}

struct Landing {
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
    stages: Vec<TangentStage>,
    end_time: EndTime,
}

struct Jump {
    lu: GpLu,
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
    ) -> Result<Self> {
        let h = step.end.t - start.t;
        if phases.is_some() && step.guard.is_some() {
            return Err(
                error("Bloch boundary requires fixed event times in the repeated cell").into(),
            );
        }
        let points: Vec<_> = std::iter::once(start)
            .chain(step.middle())
            .chain([&step.end])
            .collect();
        let (biases, stages) =
            linearize_step(&segment.circuit, &points, step, h, |m| lift(m, phases))?;
        let n = biases[0].f.dim();
        let end_time = if let Some(g) = &step.guard {
            let (velocity, rate) = guard_velocity(g, h, &biases, &stages, &mut vec![0.; n])?;
            EndTime::Landing(Landing {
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
            let mut parents = vec![];
            for term in stage.history {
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
            factors.push(TangentStage {
                lu: stage.lu,
                parents,
                left_time,
                right_time,
                ramps,
            });
        }
        Ok(Self {
            stages: factors,
            end_time,
        })
    }

    fn apply(&self, x: Vec<f64>, time: &mut f64, events: &mut [f64], work: &mut [f64]) -> Vec<f64> {
        let mut end = match self.end_time {
            EndTime::FromStart => *time,
            EndTime::FromEvent(i) => events[i],
            _ => 0.,
        };
        let mut states = vec![x];
        for stage in &self.stages {
            let mut rhs = vec![0.; work.len()];
            stage.add_parents(&states, &mut rhs);
            subtract_scaled(&mut rhs, &stage.left_time, *time);
            subtract_scaled(&mut rhs, &stage.right_time, end);
            for &(row, event, a) in &stage.ramps {
                rhs[row] -= a * events[event];
            }
            stage.lu.solve(&mut rhs, work);
            states.push(rhs);
        }
        let mut out = states.pop().unwrap();
        if let EndTime::Landing(g) = &self.end_time {
            end = -normal_product(&g.normal, &out) / g.rate;
            subtract_scaled(&mut out, &g.velocity, -end);
            events[g.event] = end;
        }
        *time = end;
        out
    }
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
                *b += m.row(i).iter().map(|&(k, a)| a * x[k]).sum::<f64>();
            }
        }
    }
}

impl Jump {
    fn build(pre: &Segment, post: &Segment, phases: Option<&Phases>) -> Result<Self> {
        let left = pre.last();
        let right = &post.start;
        let c = &post.circuit;
        let n = left.x.len();
        let (mut projection, rows) = c.jump_linearization(right.t, &right.x)?;
        let minus = lift(pre.circuit.capacitance(left.t, &left.x)?, phases);
        let dim = minus.dim();
        let mut charge = Matrix::new(dim);
        for base in (0..dim).step_by(n) {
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
        }
        let mut ramps = vec![];
        ramp_columns(post, right.t, h, 1., &mut ramps);
        let ramps = ramps
            .into_iter()
            .filter_map(|(i, e, a)| flow_row[i].map(|r| (r, e, a)))
            .collect();
        Ok(Self {
            lu: factor(&projection).map_err(|_| CellError::SingularProjection)?,
            charge,
            time,
            ramps,
        })
    }
}

impl CellTape {
    pub fn monodromy(&self, boundary: Boundary<'_>) -> Result<Monodromy> {
        let n = self.segments[0].start.x.len();
        let phases = match boundary {
            Boundary::Periodic => None,
            Boundary::Bloch { k, entries } => Some(Phases::new(k, entries, n)?),
        };
        let mut ops = vec![];
        for (i, segment) in self.segments.iter().enumerate() {
            if i > 0 {
                ops.push(Op::Jump(Box::new(Jump::build(
                    &self.segments[i - 1],
                    segment,
                    phases.as_ref(),
                )?)));
            }
            let mut start = &segment.start;
            for step in &segment.steps {
                ops.push(Op::Step(TangentStep::build(
                    segment,
                    start,
                    step,
                    phases.as_ref(),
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
        if v.len() != self.n || v.iter().any(|a| !a.is_finite()) {
            return Err(error("invalid monodromy perturbation").into());
        }
        let mut x = v.to_vec();
        let mut work = vec![0.; self.n];
        let mut events = vec![0.; self.events];
        let mut time = 0.;
        for op in &self.ops {
            x = match op {
                Op::Step(step) => step.apply(x, &mut time, &mut events, &mut work),
                Op::Jump(jump) => {
                    let mut rhs = jump.charge.product(&x);
                    subtract_scaled(&mut rhs, &jump.time, time);
                    for &(row, event, a) in &jump.ramps {
                        rhs[row] -= a * events[event];
                    }
                    jump.lu.solve(&mut rhs, &mut work);
                    rhs
                }
            };
        }
        if !time.is_finite() || x.iter().any(|a| !a.is_finite()) {
            return Err(error("non-finite Floquet tangent").into());
        }
        Ok((x, time))
    }
}
