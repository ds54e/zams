//! Galerkin replay of the free KCL equations on the full solve's time grid.
//! Prescribed voltages are inputs. Voltage source currents need no POD modes.
use super::Request;
use crate::{deck::LoadedDeck, outcome, quoted_list, sim, Result};
use std::io::Write;
use zams_solve::{
    linear::{self, Backend, Matrix},
    pod_deim::SnapshotBasis,
    voltage, Circuit, Method, Node, GAMMA, GROUND,
};

const ENERGY_MIN: f64 = 0.999;

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn project(rows: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    rows.iter().map(|row| dot(row, x)).collect()
}

fn lift(columns: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    let mut result = vec![0.; columns[0].len()];
    for (col, a) in columns.iter().zip(x) {
        for (z, v) in result.iter_mut().zip(col) {
            *z += v * a;
        }
    }
    result
}

struct Coordinates {
    free: Vec<(String, Node)>,
    // Full node, source name, orientation.
    inputs: Vec<(Node, String, f64)>,
}

impl Coordinates {
    fn new(deck: &LoadedDeck, c: &Circuit) -> Result<Self> {
        let mut inputs = Vec::new();
        for e in deck.elements().iter().filter(|e| e.kind == 'v') {
            let p = c.node(&e.nodes[0]).ok_or("missing voltage source pin")?;
            let n = c.node(&e.nodes[1]).ok_or("missing voltage source pin")?;
            let (node, sign) = match (p, n) {
                (p, GROUND) if p != GROUND => (p, 1.),
                (GROUND, n) if n != GROUND => (n, -1.),
                _ => return Err("POD-DEIM requires grounded voltage sources".into()),
            };
            inputs.push((node, e.name.clone(), sign));
        }
        let mut free: Vec<_> = c
            .named_nodes()
            .filter(|(_, row)| !inputs.iter().any(|(node, ..)| node == row))
            .map(|(name, row)| (name.to_owned(), row))
            .collect();
        free.sort_by_key(|(_, row)| row.0);
        if free.len() + 2 * inputs.len() != c.initial().len() {
            return Err("POD-DEIM does not support private nodes or extra branch currents".into());
        }
        Ok(Self { free, inputs })
    }

    fn drive(&self, c: &Circuit, time: f64) -> Result<Vec<f64>> {
        self.inputs
            .iter()
            .map(|(_, name, sign)| {
                Ok(sign
                    * c.source_bias(name, time, true)
                        .ok_or("unknown transient voltage drive")?)
            })
            .collect()
    }
}

// Reuse the elaborated model cards, device evaluators and source waveforms.
// Rebuilding a subset changes node numbering, so bind every column by name.
struct Block {
    circuit: Circuit,
    free: Vec<Node>,
    inputs: Vec<Node>,
}

struct Balance {
    flow: Vec<f64>,
    charge: Vec<f64>,
}

impl Block {
    fn build(
        deck: &LoadedDeck,
        full: &Circuit,
        coords: &Coordinates,
        nonlinear: bool,
        selected: Option<&[usize]>,
    ) -> Result<Self> {
        let remove: Vec<_> = deck
            .elements()
            .iter()
            .filter(|e| {
                matches!(e.kind, 'd' | 'm') != nonlinear
                    || selected.is_some_and(|indices| {
                        !e.nodes.iter().any(|name| {
                            indices
                                .iter()
                                .any(|&i| full.node(name) == Some(coords.free[i].1))
                        })
                    })
            })
            .map(|e| e.name.as_str())
            .collect();
        let mut base = deck.without_elements(&remove);
        // Initial conditions belong to the full solve. Global shunts belong
        // to the fixed linear operator, even on purely nonlinear nodes.
        base.ic.clear();
        base.nodeset.clear();
        base.capacitor_ic.clear();
        if nonlinear {
            base.options.remove("rshunt");
            base.options.remove("cshunt");
        }
        let mut builder = deck.base_builder_with_observer(&base, None, None, true)?;
        if !nonlinear {
            for (name, _) in &coords.free {
                builder.node(name);
            }
        }
        let circuit = builder.build()?;
        let free = coords
            .free
            .iter()
            .map(|(name, _)| circuit.node(name).unwrap_or(GROUND))
            .collect();
        let mut inputs = vec![GROUND; coords.inputs.len()];
        for (name, row) in circuit.named_nodes() {
            if let Some(i) = coords
                .inputs
                .iter()
                .position(|(node, ..)| Some(*node) == full.node(name))
            {
                inputs[i] = row;
            }
        }
        Ok(Self {
            circuit,
            free,
            inputs,
        })
    }

    fn state(&self, volts: &[f64], drive: &[f64]) -> Vec<f64> {
        let mut x = self.circuit.initial();
        x.fill(0.);
        for (&node, &v) in self
            .free
            .iter()
            .zip(volts)
            .chain(self.inputs.iter().zip(drive))
        {
            if node != GROUND {
                x[node.0] = v;
            }
        }
        x
    }
}

impl Balance {
    fn step_residual(&self, last: &Self, k: f64, back: &[f64]) -> Vec<f64> {
        self.flow
            .iter()
            .enumerate()
            .map(|(i, f)| f + k * (self.charge[i] - last.charge[i]) + back[i])
            .collect()
    }

    fn evaluate(circuit: &Circuit, time: f64, x: &[f64], rows: &[Node]) -> Result<Self> {
        let read = |values: Vec<f64>| rows.iter().map(|&row| voltage(&values, row)).collect();
        Ok(Balance {
            flow: read(circuit.flow(time, x)?),
            charge: read(circuit.charges_at(time, x)?),
        })
    }
}

struct Projection<'a> {
    block: Block,
    rows: Vec<Node>,
    left: &'a [Vec<f64>],
    trial: Vec<Vec<f64>>,
}

impl<'a> Projection<'a> {
    fn new(block: Block, basis: &'a SnapshotBasis, nonlinear: bool) -> Self {
        let (rows, left) = if nonlinear {
            (
                basis.indices.iter().map(|&i| block.free[i]).collect(),
                &basis.weights,
            )
        } else {
            (block.free.clone(), &basis.states)
        };
        let trial = basis.states.iter().map(|v| block.state(v, &[])).collect();
        Self {
            block,
            rows,
            left,
            trial,
        }
    }

    fn balance(&self, circuit: &Circuit, t: f64, x: &[f64]) -> Result<Balance> {
        let b = Balance::evaluate(circuit, t, x, &self.rows)?;
        Ok(Balance {
            flow: project(self.left, &b.flow),
            charge: project(self.left, &b.charge),
        })
    }

    // Linear rows use V^T. Only devices incident on P participate in the
    // nonlinear Newton loop, with projection V^T E P^T for flow and charge.
    fn tangents(&self, t: f64, x: &[f64]) -> Result<(Matrix, Matrix)> {
        let (g, c) = self.block.circuit.transient_jacobians(t, x)?;
        let reduce = |a: Matrix| {
            let mut out = Matrix::new(self.trial.len());
            for (j, v) in self.trial.iter().enumerate() {
                let col = a.product(v);
                let samples: Vec<_> = self.rows.iter().map(|&n| voltage(&col, n)).collect();
                for (i, row) in self.left.iter().enumerate() {
                    out.add(i, j, dot(row, &samples));
                }
            }
            out
        };
        Ok((reduce(g), reduce(c)))
    }
}

struct Replay<'a> {
    linear: Projection<'a>,
    sampled: Projection<'a>,
    g: Matrix,
    c: Matrix,
}

impl Replay<'_> {
    fn balance(&self, t: f64, y: &[f64], x: &[f64], forcing: &Balance) -> Result<Balance> {
        let mut b = self.sampled.balance(&self.sampled.block.circuit, t, x)?;
        for (out, a, source) in [
            (&mut b.flow, &self.g, &forcing.flow),
            (&mut b.charge, &self.c, &forcing.charge),
        ] {
            for ((f, z), u) in out.iter_mut().zip(a.product(y)).zip(source) {
                *f += z + u;
            }
        }
        Ok(b)
    }

    // A POD rotation can mix algebraic and differential equations even at
    // full rank. Reduce [C | q - q_minus] and apply the same row operations
    // to [G | flow]. In the left nullspace of C, enforce outgoing KCL.
    fn jump_system(
        &self,
        b: &Balance,
        incoming: &Balance,
        dg: &Matrix,
        dc: &Matrix,
    ) -> Result<(Matrix, Vec<f64>)> {
        let n = b.flow.len();
        let mut rows = vec![vec![0.; 2 * (n + 1)]; n];
        let mut scale = 0_f64;
        for (i, row) in rows.iter_mut().enumerate() {
            let (charge, flow) = row.split_at_mut(n + 1);
            for j in 0..n {
                charge[j] = self.c.get(i, j) + dc.get(i, j);
                scale = scale.max(charge[j].abs());
                flow[j] = self.g.get(i, j) + dg.get(i, j);
            }
            charge[n] = b.charge[i] - incoming.charge[i];
            flow[n] = b.flow[i];
        }
        let roundoff = 64. * n as f64 * f64::EPSILON;
        let cutoff = roundoff * scale;
        let charge_scale = b
            .charge
            .iter()
            .chain(&incoming.charge)
            .map(|q| q.abs())
            .fold(scale, f64::max);
        let mut rank = 0;
        for j in 0..n {
            let mut pivot = rank;
            for i in rank + 1..n {
                if rows[i][j].abs() > rows[pivot][j].abs() {
                    pivot = i;
                }
            }
            if rows[pivot][j].abs() <= cutoff {
                continue;
            }
            rows.swap(rank, pivot);
            let (pivot, rest) = rows[rank..].split_first_mut().unwrap();
            for row in rest {
                let factor = row[j] / pivot[j];
                for (v, p) in row.iter_mut().zip(pivot.iter()) {
                    *v -= factor * p;
                }
            }
            rank += 1;
        }
        let mut jac = Matrix::new(n);
        let mut residual = Vec::with_capacity(n);
        for (i, row) in rows.iter().enumerate() {
            let (charge, flow) = row.split_at(n + 1);
            // A discarded dependent equation must also have a compatible
            // charge target. An inconsistent projection cannot conserve it.
            if i >= rank && charge[n].abs() > roundoff * charge_scale {
                return Err("incompatible POD-DEIM charge at source jump".into());
            }
            let equation = if i < rank { charge } else { flow };
            // Scale charge and current equations independently to volts.
            let norm = equation[..n].iter().map(|v| v.abs()).fold(0., f64::max);
            let scale = if norm == 0. { 1. } else { norm };
            for (j, value) in equation[..n].iter().enumerate() {
                jac.add(i, j, value / scale);
            }
            residual.push(equation[n] / scale);
        }
        Ok((jac, residual))
    }

    fn solve(
        &self,
        y: &mut [f64],
        sources: &Circuit,
        drive: &[f64],
        t: f64,
        history: Option<History<'_>>,
    ) -> Result<Balance> {
        let forcing = self
            .linear
            .balance(sources, t, &self.linear.block.state(&[], drive))?;
        let offset = self.sampled.block.state(&[], drive);
        let evaluate = |y: &[f64]| -> Result<_> {
            let mut x = lift(&self.sampled.trial, y);
            for (v, input) in x.iter_mut().zip(&offset) {
                *v += input;
            }
            let b = self.balance(t, y, &x, &forcing)?;
            Ok((x, b))
        };
        let Some(history) = history else {
            return Ok(evaluate(y)?.1);
        };
        let norm = |v: &[f64]| v.iter().fold(0_f64, |a, v| a.hypot(*v));
        let mut trial = vec![0.; y.len()];
        for _ in 0..64 {
            let (x, b) = evaluate(y)?;
            let (jac, residual) = match &history {
                History::Jump(incoming) => {
                    let (dg, dc) = self.sampled.tangents(t, &x)?;
                    self.jump_system(&b, incoming, &dg, &dc)?
                }
                History::Step { last, k, back } => {
                    let residual = b.step_residual(last, *k, back);
                    if residual.iter().all(|r| r.abs() <= 1e-14) {
                        return Ok(b);
                    }
                    let (dg, dc) = self.sampled.tangents(t, &x)?;
                    let mut jac = Matrix::new(y.len());
                    for i in 0..y.len() {
                        for j in 0..y.len() {
                            jac.add(
                                i,
                                j,
                                self.g.get(i, j)
                                    + dg.get(i, j)
                                    + k * (self.c.get(i, j) + dc.get(i, j)),
                            );
                        }
                    }
                    (jac, residual)
                }
            };
            let (delta, _) = linear::solve(&jac, &residual, &Backend::Auto)?;
            let update = norm(&delta);
            if !update.is_finite() {
                return Err("nonfinite POD-DEIM Newton update".into());
            }
            // POD is orthonormal. Use a relative voltage tolerance too,
            // since differencing biased charges loses absolute precision.
            if update <= 1e-12 * (1. + norm(y)) {
                return Ok(b);
            }
            // Large common-mode motion can leave junction voltages nearly
            // unchanged. Try the full step and backtrack on the actual
            // reduced equations before resorting to the small local step.
            let mut damping = 1.;
            loop {
                for ((v, a), step) in trial.iter_mut().zip(y.iter()).zip(&delta) {
                    *v = a - damping * step;
                }
                if damping * update <= 0.1 {
                    break;
                }
                let defect = evaluate(&trial).and_then(|(x, b)| match &history {
                    History::Step { last, k, back } => Ok(b.step_residual(last, *k, back)),
                    History::Jump(incoming) => {
                        let (dg, dc) = self.sampled.tangents(t, &x)?;
                        Ok(self.jump_system(&b, incoming, &dg, &dc)?.1)
                    }
                });
                if defect.is_ok_and(|r| norm(&r) < norm(&residual)) {
                    break;
                }
                damping *= 0.5;
            }
            y.copy_from_slice(&trial);
        }
        Err(format!("POD-DEIM Newton did not converge at {t:e} s").into())
    }
}

enum History<'a> {
    Jump(&'a Balance),
    Step {
        last: &'a Balance,
        k: f64,
        back: Vec<f64>,
    },
}

impl<'a> History<'a> {
    fn trap(last: &'a Balance, dt: f64) -> Self {
        Self::Step {
            last,
            k: 2. / dt,
            back: last.flow.clone(),
        }
    }

    fn new(last: &'a Balance, previous: Option<(&Balance, f64)>, dt: f64, method: Method) -> Self {
        // Euler startup. On later steps the charge derivative uses the
        // preceding *reduced* endpoint(s), never a full trajectory sample.
        let (k, back) = match (method, previous) {
            (Method::Gear2, Some((old, h))) => {
                let fraction = dt / (dt + h);
                let back = old
                    .charge
                    .iter()
                    .zip(&last.charge)
                    .map(|(a, b)| (a - b) * fraction / h)
                    .collect();
                ((1. + fraction) / dt, back)
            }
            (Method::BackwardEuler, _) | (_, None) => (1. / dt, vec![0.; last.flow.len()]),
            _ => return Self::trap(last, dt),
        };
        Self::Step { last, k, back }
    }
}

#[derive(Default)]
struct ErrorNorm {
    reference: f64,
    difference: f64,
    peak: f64,
}

impl ErrorNorm {
    fn compare(&mut self, reference: &[f64], actual: &[f64]) {
        for (x, y) in reference.iter().zip(actual) {
            self.reference = self.reference.hypot(*x);
            self.difference = self.difference.hypot(x - y);
            self.peak = self.peak.max((x - y).abs());
        }
    }

    fn relative(&self) -> Result<f64> {
        let ratio = self.difference / self.reference;
        if !self.reference.is_finite() || !ratio.is_finite() {
            return Err("unresolved POD-DEIM relative error".into());
        }
        Ok(ratio)
    }
}

struct Snapshots {
    times: Vec<(f64, Method)>,
    states: Vec<Vec<f64>>,
}

fn collect(
    deck: &LoadedDeck,
    circuit: Circuit,
    coords: &Coordinates,
) -> Result<(Snapshots, Circuit)> {
    let stop = deck.tran.ok_or("POD-DEIM requires .tran")?.1;
    let r = deck.resistances(&circuit)?;
    let config = deck.transient_config()?;
    let mut sim = sim::start_transient(deck, circuit, config, &r)?;
    let jumps = sim::prepare_transient(&mut sim, deck, &r)?;
    let sample = |x: &[f64]| coords.free.iter().map(|(_, row)| x[row.0]).collect();
    let mut snapshots = Snapshots {
        times: vec![(sim.time, sim.config.method)],
        states: vec![sample(&sim.x)],
    };
    sim::advance(
        &mut sim,
        deck,
        stop,
        &jumps,
        &r,
        &mut [],
        |sim, step, _, _| {
            let n = coords.free.len();
            if (snapshots.states.len() + 1).saturating_mul(n) > (256 << 20) / (6 * size_of::<f64>())
            {
                return Err("POD-DEIM snapshots exceed memory budget".into());
            }
            snapshots.times.push((sim.time, step.method));
            snapshots.states.push(sample(&sim.x));
            Ok(())
        },
    )?;
    Ok((snapshots, sim.circuit))
}

impl Snapshots {
    fn train(
        &self,
        coords: &Coordinates,
        full: &Circuit,
        devices: &Block,
        request: &Request,
    ) -> Result<SnapshotBasis> {
        let mut flows = Vec::new();
        let mut charges = Vec::new();
        for (&(time, _), v) in self.times.iter().zip(&self.states) {
            let x = devices.state(v, &coords.drive(full, time)?);
            let b = Balance::evaluate(&devices.circuit, time, &x, &devices.free)?;
            flows.push(b.flow);
            charges.push(b.charge);
        }
        // Keep the relative magnitudes within each physical unit. A single
        // interpolation operator serves both static currents and stored charge.
        let normalize = |data: &mut Vec<Vec<f64>>| {
            let scale = data.iter().flatten().map(|x| x.abs()).fold(0., f64::max);
            if scale > 0. {
                for x in data.iter_mut().flatten() {
                    *x /= scale;
                }
            }
            scale
        };
        if normalize(&mut flows) == 0. {
            return Err("no nonlinear current in POD-DEIM snapshots".into());
        }
        if normalize(&mut charges) > 0. {
            flows.extend(charges);
        }
        Ok(SnapshotBasis::fit(
            &self.states,
            &flows,
            request.order,
            request.order + 1,
            request.workers,
        )?)
    }

    fn certify(
        &self,
        coords: &Coordinates,
        full: &Circuit,
        devices: &Block,
        basis: &SnapshotBasis,
        replay: &Replay<'_>,
    ) -> Result<Certificate> {
        let mut projection = ErrorNorm::default();
        let mut volts = ErrorNorm::default();
        let mut interpolation = ErrorNorm::default();
        let mut y = project(&basis.states, &self.states[0]);
        let mut last = None;
        let mut previous = None;
        let sources = &replay.linear.block.circuit;
        for (i, (&(time, method), reference)) in self.times.iter().zip(&self.states).enumerate() {
            let drive = coords.drive(full, time)?;
            let start = self.times[i.saturating_sub(1)].0;
            let dt = time - start;
            let stage;
            let history = match &last {
                None => None,
                Some(_) if dt <= 0. => return Err("non-increasing POD snapshot times".into()),
                Some(b) if method == Method::TrBdf2 => {
                    // Integrate the intermediate state from the drive alone.
                    // No full-order stage is used to seed the BDF2 solve.
                    let h = GAMMA * dt;
                    let mid = self.times[i - 1].0 + h;
                    stage = replay.solve(
                        &mut y,
                        sources,
                        &coords.drive(full, mid)?,
                        mid,
                        Some(History::trap(b, h)),
                    )?;
                    Some(History::new(&stage, Some((b, h)), dt - h, Method::Gear2))
                }
                Some(b) => Some(History::new(
                    b,
                    previous.as_ref().map(|(old, h)| (old, *h)),
                    dt,
                    method,
                )),
            };
            if let Some(incoming) = sources.before_source_jump(start, time) {
                // Integrate up to the edge with the incoming voltage and current
                // sources. Restart from the outgoing flow without advancing time.
                let left = replay.solve(
                    &mut y,
                    &incoming,
                    &coords.drive(&incoming, time)?,
                    time,
                    history,
                )?;
                last = Some(replay.solve(
                    &mut y,
                    sources,
                    &drive,
                    time,
                    Some(History::Jump(&left)),
                )?);
                previous = None;
            } else {
                let next = replay.solve(&mut y, sources, &drive, time, history)?;
                previous = last.replace(next).map(|b| (b, dt));
            }
            let x = lift(&basis.states, &y);
            projection.compare(
                reference,
                &lift(&basis.states, &project(&basis.states, reference)),
            );
            volts.compare(reference, &x);

            // Evaluate every nonlinear row once at the lifted state. Include
            // rows outside the interpolation set in the error certificate.
            let state = devices.state(&x, &drive);
            let currents = Balance::evaluate(&devices.circuit, time, &state, &devices.free)?.flow;
            let samples: Vec<_> = basis.indices.iter().map(|&j| currents[j]).collect();
            interpolation.compare(&currents, &lift(&basis.extension, &samples));
        }
        Ok(Certificate {
            energy: 1. - projection.relative()?.powi(2),
            trajectory: volts.relative()?,
            peak_volts: volts.peak,
            deim: interpolation.relative()?,
            peak_amps: interpolation.peak,
            final_volts: lift(&basis.states, &y),
        })
    }
}

struct Certificate {
    energy: f64,
    trajectory: f64,
    peak_volts: f64,
    deim: f64,
    peak_amps: f64,
    final_volts: Vec<f64>,
}

pub(super) fn run(deck: &LoadedDeck, request: &Request) -> Result<()> {
    let supported = deck.elements().iter().all(|e| match e.kind {
        'r' | 'c' | 'v' | 'i' | 'd' => true,
        'm' => e
            .args
            .first()
            .and_then(|name| deck.models.get(name))
            .is_some_and(|m| m.is_mos1()),
        _ => false,
    });
    if !supported || !deck.extra.is_empty() || !deck.element_kinds().any(|k| matches!(k, 'd' | 'm'))
    {
        return Err(outcome::input(
            "POD-DEIM requires an RC circuit with diodes or MOS1 devices",
        ));
    }
    if deck.tran.is_none() {
        return Err(outcome::input("POD-DEIM requires .tran"));
    }
    let full = deck.circuit().map_err(outcome::input_source)?;
    let coords = Coordinates::new(deck, &full).map_err(outcome::input)?;
    let n = coords.free.len();
    request.check_order(n)?;
    let devices = Block::build(deck, &full, &coords, true, None).map_err(outcome::input)?;
    let (snapshots, full) = collect(deck, full, &coords).map_err(outcome::execution)?;
    let basis = snapshots
        .train(&coords, &full, &devices, request)
        .map_err(outcome::input)?;
    let linear = Block::build(deck, &full, &coords, false, None).map_err(outcome::input)?;
    let sampled =
        Block::build(deck, &full, &coords, true, Some(&basis.indices)).map_err(outcome::input)?;
    let linear = Projection::new(linear, &basis, false);
    let sampled = Projection::new(sampled, &basis, true);
    let (g, c) = linear
        .tangents(0., &linear.block.circuit.initial())
        .map_err(outcome::execution)?;
    let replay = Replay {
        linear,
        sampled,
        g,
        c,
    };
    let cert = snapshots
        .certify(&coords, &full, &devices, &basis, &replay)
        .map_err(outcome::execution)?;
    outcome::limit(
        "energy_captured",
        "accuracy",
        Some(cert.energy),
        ENERGY_MIN,
        true,
    );
    outcome::limit(
        "trajectory_relative_error",
        "accuracy",
        Some(cert.trajectory),
        request.rtol,
        false,
    );
    outcome::limit(
        "deim_relative_error",
        "accuracy",
        Some(cert.deim),
        request.rtol,
        false,
    );
    let summary = request.summary("pod-deim", n, basis.states.len());
    let count = snapshots.times.len();
    if outcome::json() {
        outcome::field("snapshots", count.to_string());
        outcome::field("energy_captured", cert.energy.to_string());
        outcome::field("trajectory_relative_error", cert.trajectory.to_string());
        outcome::field("max_voltage_error_v", cert.peak_volts.to_string());
        outcome::field("deim_interpolation_error_a", cert.peak_amps.to_string());
        outcome::field("deim_relative_error", cert.deim.to_string());
        outcome::field("deim_indices", format!("{:?}", basis.indices));
        outcome::field("deim_condition", basis.interpolation_condition.to_string());
        outcome::field(
            "reference_final_v",
            format!("{:?}", snapshots.states[count - 1]),
        );
        outcome::field("reduced_final_v", format!("{:?}", cert.final_volts));
        outcome::field(
            "state_nodes",
            format!(
                "[{}]",
                quoted_list(coords.free.iter().map(|(name, _)| name))
            ),
        );
    } else {
        writeln!(
            outcome::stdout(),
            "{summary} snapshots={count} energy_captured={} trajectory_relative_error={:e} \
             max_voltage_error_v={:e} deim_interpolation_error_a={:e} deim_relative_error={:e} \
             deim_indices={:?}",
            cert.energy,
            cert.trajectory,
            cert.peak_volts,
            cert.peak_amps,
            cert.deim,
            basis.indices
        )?;
    }
    Ok(())
}
