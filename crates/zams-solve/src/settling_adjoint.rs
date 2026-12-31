//! Step-response sensitivities on the accepted TR-BDF2 mesh.
//!
//! The forward path is ordinary [Simulator::step]. Times, breakpoints and
//! stencil choices are frozen for differentiation. Each reverse stage shares
//! one numeric factorization across slew, settling, energy, delay and every
//! active sample peak. For K active peaks, each stage and the initial DC
//! equation take 4 + K transpose solves regardless of the parameter count.
//! Contractions and output storage scale with the number of parameters.
//!
//! Threshold times and integrated supply current use the quadratic through
//! the two endpoints and the implicit TR sample. Peak voltage uses the
//! recorded samples themselves. All times are in seconds, voltages in volts.

use super::sens::{Device, Stamp};
use crate::adjoint::{CrossingDirection, PencilLu, TransientParameter};
use crate::checkpoint_sens::MosPartial;
use crate::linear::{all_finite, parallel};
use crate::{
    error, voltage, Circuit, DenseStep, LocalStamp, Method, Node, Result, Simulator, Source, GAMMA,
    GROUND,
};
use std::collections::BTreeMap;
use std::sync::Arc;
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};

/// A fixed reference or a fraction of the named DC supply. The latter
/// contributes an explicit derivative with respect to the supply voltage.
#[derive(Clone, Copy, Debug)]
pub enum Level {
    Volts(f64),
    Supply(f64),
}

impl Level {
    fn resolve(self, vdd: f64) -> Reference {
        match self {
            Self::Volts(v) => Reference { v, dv: 0. },
            Self::Supply(dv) => Reference { v: dv * vdd, dv },
        }
    }
}

#[derive(Clone, Debug)]
pub struct SettlingSpec {
    /// Name of the independent positive DC voltage source delivering power.
    pub supply: String,
    pub input: Node,
    pub input_threshold: Level,
    pub input_direction: CrossingDirection,
    pub output: Node,
    /// Output levels defining the 0% and 100% points, in transition order.
    pub start: Level,
    pub target: Level,
    /// Half-width of the symmetric band around the target.
    pub eps_band: Level,
    /// Include competing sample extrema this many volts below the maximum
    /// excursion. Zero selects exact ties only.
    pub peak_tolerance: f64,
}

#[derive(Clone, Debug)]
pub struct Metric {
    pub value: f64,
    /// Signed physical derivatives in request order.
    pub gradient: Vec<f64>,
    /// Parameter indices in descending order of |p dJ/dp|, stable on ties.
    pub ranking: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct Peak {
    pub time: f64,
    pub voltage: f64,
    /// Excursion past the target in the transition direction, without clipping.
    pub overshoot: Metric,
    /// 100 times the excursion divided by the absolute step amplitude.
    pub os_pct: Metric,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolveCounts {
    pub forward_steps: usize,
    /// Counts include the initial DC equation.
    pub reverse_factorizations: usize,
    pub transpose_solves: usize,
}

#[derive(Debug)]
pub struct SettlingReport {
    pub parameters: Vec<(String, f64)>,
    pub t10: f64,
    pub t50: f64,
    pub t90: f64,
    pub trigger_time: f64,
    /// Signed (V90 - V10) / (t90 - t10), in V/s.
    pub slew_rate: Metric,
    /// Absolute last re-entry time. The entire remaining trace is in band.
    pub t_settle: Metric,
    /// Signed work delivered over the full recorded interval, in joules.
    pub e_sw: Metric,
    /// Output 50% time minus the input threshold time.
    pub t_pd: Metric,
    pub edp: Metric,
    /// The extremum is first. At a tie these gradients generate the Clarke
    /// hull. A nonzero tolerance conservatively includes nearby competitors.
    /// Only a singleton bundle identifies a unique peak derivative.
    pub peak_bundle: Vec<Peak>,
    pub counts: SolveCounts,
}

#[derive(Clone, Copy)]
struct Reference {
    v: f64,
    dv: f64,
}

impl Reference {
    fn plus(self, scale: f64, other: Self) -> Self {
        Self {
            v: self.v + scale * other.v,
            dv: self.dv + scale * other.dv,
        }
    }
}

struct Levels {
    start: Reference,
    span: Reference,
    target: Reference,
    band: Reference,
    trigger: Reference,
    tol: f64,
}

impl Levels {
    fn new(spec: &SettlingSpec, vdd: f64, atol: f64) -> Result<Self> {
        let start = spec.start.resolve(vdd);
        let target = spec.target.resolve(vdd);
        let span = target.plus(-1., start);
        let band = spec.eps_band.resolve(vdd);
        let trigger = spec.input_threshold.resolve(vdd);
        let scale = [start, target, span, band, trigger]
            .into_iter()
            .map(|r| r.v.abs())
            .fold(vdd, f64::max);
        let tol = (16. * atol).max(64. * f64::EPSILON * scale);
        if !all_finite(&[
            start.v,
            target.v,
            span.v,
            span.dv,
            target.v + band.v,
            target.v - band.v,
            trigger.v,
            spec.peak_tolerance,
            atol,
            tol,
        ]) || spec.peak_tolerance < 0.
            || band.v <= tol
            || band.v >= span.v.abs() - tol
            || span.v.abs() * 0.1 <= tol
        {
            return Err(error(
                "invalid step levels, settling band or peak tolerance",
            ));
        }
        Ok(Self {
            start,
            span,
            target,
            band,
            trigger,
            tol,
        })
    }
}

// Sparse objective rows. Sample 2i is the left endpoint of step i, 2i+1
// its implicit stage and 2i+2 the shared right endpoint.
const SLEW: usize = 0;
const SETTLE: usize = 1;
const ENERGY: usize = 2;
const DELAY: usize = 3;
const PEAK: usize = 4;

struct Seed {
    objective: usize,
    node: Node,
    weight: f64,
}

struct Edge {
    time: f64,
    step: usize,
    node: Node,
    basis: [f64; 3],
    inv_slope: f64,
    level: Reference,
}

impl Edge {
    fn seed(&self, rows: &mut [Vec<Seed>], objective: usize, scale: f64) -> f64 {
        // dt = (dlevel - sum_j L_j(u) dx_j) / (dv/dt).
        let gain = scale * self.inv_slope;
        for (row, basis) in rows[2 * self.step..].iter_mut().zip(self.basis) {
            row.push(Seed {
                objective,
                node: self.node,
                weight: -gain * basis,
            });
        }
        gain * self.level.dv
    }
}

fn basis(u: f64) -> [f64; 3] {
    [
        (u - GAMMA) * (u - 1.) / GAMMA,
        u * (1. - u) / (GAMMA * (1. - GAMMA)),
        u * (u - GAMMA) / (1. - GAMMA),
    ]
}

// A small time step can put several consecutive knots within the voltage
// tolerance. Require the whole run to traverse that interval once. The
// derivative of each dense quadratic is linear, so its endpoints suffice.
fn crossing_span(
    steps: &[DenseStep],
    i: usize,
    node: Node,
    level: Reference,
    tol: f64,
) -> Result<std::ops::Range<usize>> {
    let ambiguous = || error("ambiguous crossing near a step boundary");
    let offset = |x: &[f64]| x[node.0] - level.v;
    let (mut first, mut last) = (i, i);
    while offset(&steps[first].first).abs() <= tol {
        first = first.checked_sub(1).ok_or_else(ambiguous)?;
    }
    while offset(&steps[last].last).abs() <= tol {
        last += 1;
        if last == steps.len() {
            return Err(ambiguous());
        }
    }
    let direction = offset(&steps[last].last).signum();
    if direction * offset(&steps[first].first) >= -tol {
        return Err(ambiguous());
    }
    let floor = 64. * f64::EPSILON * level.v.abs();
    for step in &steps[first..=last] {
        let p = step.sample_polynomial(offset);
        // A nonzero residual at the roundoff floor cannot select which
        // step owns the root. Exact joins have a separate slope check.
        if !all_finite(&[p.a, p.b, p.c])
            || (p.c != 0. && p.c.abs() <= floor)
            || direction * p.b <= floor
            || direction * (2. * p.a + p.b) <= floor
        {
            return Err(ambiguous());
        }
    }
    Ok(first..last + 1)
}

// Check the vertex even if there is no sign change. Two roots of the same
// boundary can lie inside a single accepted step with both endpoints in band.
fn edges(
    steps: &[DenseStep],
    i: usize,
    node: Node,
    level: Reference,
    tol: f64,
    checked: &mut std::ops::Range<usize>,
) -> Result<Vec<Edge>> {
    let step = &steps[i];
    let h = step.end - step.start;
    let p = step.sample_polynomial(|x| x[node.0] - level.v);
    let right = step.last[node.0] - level.v;
    if !all_finite(&[p.a, p.b, p.c, right]) || p.grazing(tol) {
        return Err(error("grazing or non-finite step-response crossing"));
    }
    let mut roots = p.roots();
    let near = p.c.abs() <= tol || right.abs() <= tol;
    if near && !checked.contains(&i) {
        *checked = crossing_span(steps, i, node, level, tol)?;
    }
    if p.c == 0. {
        // The previous step owns the shared endpoint.
        roots.retain(|&u| u != 0.);
    }
    if right == 0. {
        // An input ramp often lands exactly on a mesh point. A simple join
        // has a unique derivative only when its two physical slopes agree.
        let next = &steps[i + 1];
        let incoming = (2. * p.a + p.b) / h;
        let outgoing = next.polynomial(node).b / (next.end - next.start);
        if !outgoing.is_finite() || (incoming - outgoing).abs() > 1e-10 * incoming.abs() {
            return Err(error("grazing or ambiguous crossing at a waveform corner"));
        }
        // The validated span is monotone. Pin its unique root.
        roots.clear();
        roots.push(1.);
    }
    roots
        .into_iter()
        .map(|u| {
            let slope = 2. * p.a * u + p.b;
            let inv_slope = h / slope;
            let time = step.time_at(u);
            if (!near && slope.abs() <= tol)
                || !all_finite(&[slope, slope / h, inv_slope, time])
                || inv_slope == 0.
                || time <= step.start
                || (u < 1. && time >= step.end)
            {
                return Err(error("grazing or unresolved step-response crossing"));
            }
            Ok(Edge {
                time,
                step: i,
                node,
                basis: basis(u),
                inv_slope,
                level,
            })
        })
        .collect()
}

fn first_edge(
    steps: &[DenseStep],
    node: Node,
    level: Reference,
    direction: CrossingDirection,
    tol: f64,
) -> Result<Edge> {
    let mut checked = 0..0;
    for i in 0..steps.len() {
        for edge in edges(steps, i, node, level, tol, &mut checked)? {
            if match direction {
                CrossingDirection::Rising => edge.inv_slope > 0.,
                CrossingDirection::Falling => edge.inv_slope < 0.,
                CrossingDirection::Either => true,
            } {
                return Ok(edge);
            }
        }
    }
    Err(error("missing step-response threshold crossing"))
}

fn last_entry(steps: &[DenseStep], node: Node, levels: &Levels) -> Result<Edge> {
    let last = steps.last().ok_or_else(|| error("empty step response"))?;
    let error_v = (last.last[node.0] - levels.target.v).abs();
    if error_v >= levels.band.v - levels.tol {
        return Err(error("unsettled or ambiguous at the stop time"));
    }
    let mut checked = [0..0, 0..0];
    for i in (0..steps.len()).rev() {
        let mut latest: Option<Edge> = None;
        for (side, span) in [-1., 1.].into_iter().zip(&mut checked) {
            let boundary = levels.target.plus(side, levels.band);
            for edge in edges(steps, i, node, boundary, levels.tol, span)? {
                if side * edge.inv_slope < 0.
                    && latest.as_ref().is_none_or(|other| other.time < edge.time)
                {
                    latest = Some(edge);
                }
            }
        }
        if let Some(edge) = latest {
            return Ok(edge);
        }
    }
    Err(error("missing settling-band entry"))
}

struct Objectives {
    rows: Vec<Vec<Seed>>,
    direct: Vec<f64>,
    t10: f64,
    t50: f64,
    t90: f64,
    trigger: f64,
    slew: f64,
    settle: f64,
    energy: f64,
    peaks: Vec<(f64, f64)>,
}

impl Objectives {
    fn measure(
        steps: &[DenseStep],
        spec: &SettlingSpec,
        levels: &Levels,
        branch: Node,
        vdd: f64,
    ) -> Result<Self> {
        let output = spec.output;
        let sign = levels.span.v.signum();
        let direction = if sign > 0. {
            CrossingDirection::Rising
        } else {
            CrossingDirection::Falling
        };
        let cross = |fraction| {
            first_edge(
                steps,
                output,
                levels.start.plus(fraction, levels.span),
                direction,
                levels.tol,
            )
        };
        let lo = cross(0.1)?;
        let mid = cross(0.5)?;
        let hi = cross(0.9)?;
        let trigger = first_edge(
            steps,
            spec.input,
            levels.trigger,
            spec.input_direction,
            levels.tol,
        )?;
        let entry = last_entry(steps, output, levels)?;
        if !(lo.time < mid.time && mid.time < hi.time) {
            return Err(error("ambiguous order of step-response crossings"));
        }
        let duration = hi.time - lo.time;
        let slew = (hi.level.v - lo.level.v) / duration;
        let mut rows: Vec<Vec<Seed>> = (0..=2 * steps.len()).map(|_| Vec::new()).collect();
        let mut direct = vec![0.; PEAK];
        direct[SLEW] = (hi.level.dv - lo.level.dv) / duration
            + lo.seed(&mut rows, SLEW, slew / duration)
            + hi.seed(&mut rows, SLEW, -slew / duration);
        direct[SETTLE] = entry.seed(&mut rows, SETTLE, 1.);
        direct[DELAY] = mid.seed(&mut rows, DELAY, 1.) + trigger.seed(&mut rows, DELAY, -1.);

        // Exact integrals of the three Lagrange basis functions on [0,1].
        let integral = [
            0.5 - 1. / (6. * GAMMA),
            1. / (6. * GAMMA * (1. - GAMMA)),
            0.5 - 1. / (6. * (1. - GAMMA)),
        ];
        let mut samples = vec![(steps[0].start, steps[0].first[output.0])];
        for (i, step) in steps.iter().enumerate() {
            let h = step.end - step.start;
            let states = [&*step.first, &step.stage, &*step.last];
            for (j, weight) in integral.into_iter().enumerate() {
                let w = -h * weight;
                direct[ENERGY] += w * states[j][branch.0];
                rows[2 * i + j].push(Seed {
                    objective: ENERGY,
                    node: branch,
                    weight: w * vdd,
                });
            }
            samples.push((step.time_at(GAMMA), step.stage[output.0]));
            samples.push((step.end, step.last[output.0]));
        }
        let energy = vdd * direct[ENERGY];
        let best = samples
            .iter()
            .map(|&(_, v)| sign * v)
            .fold(f64::NEG_INFINITY, f64::max);
        let mut active: Vec<_> = samples
            .into_iter()
            .enumerate()
            .filter(|&(_, (_, v))| best - sign * v <= spec.peak_tolerance)
            .collect();
        active.sort_by(|(_, a), (_, b)| (sign * b.1).total_cmp(&(sign * a.1)));
        let mut peaks = Vec::with_capacity(active.len());
        for (index, sample) in active {
            rows[index].push(Seed {
                objective: direct.len(),
                node: output,
                weight: 1.,
            });
            direct.push(0.);
            peaks.push(sample);
        }
        if peaks.is_empty() || !all_finite(&direct) || !all_finite(&[slew, energy]) {
            return Err(error("non-finite step-response objective"));
        }
        Ok(Self {
            rows,
            direct,
            t10: lo.time,
            t50: mid.time,
            t90: hi.time,
            trigger: trigger.time,
            slew,
            settle: entry.time,
            energy,
            peaks,
        })
    }
}

// Resolve the assembled card once. In particular, use the solver's routed
// flux stamps (including dM/dL), stiff resistor branches and MOS charge laws.
struct MosAxis {
    partial: MosPartial,
    terminals: [Node; 4],
    gate: Option<Arc<crate::device::MeyerGate>>,
    axis: String,
    stamp: LocalStamp,
}

enum Partial {
    Supply(Node),
    Linear(Arc<[Stamp]>),
    Mos(Box<MosAxis>),
}

struct Column {
    name: String,
    nominal: f64,
    partial: Partial,
    gradient: Vec<f64>,
}

fn columns(
    circuit: &Circuit,
    params: &[TransientParameter],
    supply: &str,
    branch: Node,
    vdd: f64,
) -> Result<Vec<Column>> {
    if params.is_empty() {
        return Ok(Vec::new());
    }
    let devices = &circuit.core.sens_devices;
    let parts = circuit.hb_linear_partials(devices.iter().filter(|(_, d)| {
        matches!(
            d,
            Device::Resistor(..)
                | Device::Capacitor(_)
                | Device::Inductor(_)
                | Device::Mutual { .. }
        )
    }))?;
    let mut groups: Vec<Vec<Stamp>> = parts.labels.iter().map(|_| Vec::new()).collect();
    for stamp in parts.stamps {
        groups[stamp.param].push(stamp);
    }
    let mut linear = BTreeMap::new();
    for ((name, value), group) in parts.labels.into_iter().zip(groups) {
        linear
            .entry(name.to_ascii_lowercase())
            .and_modify(|v| *v = None)
            .or_insert(Some((value, Arc::<[Stamp]>::from(group))));
    }
    let mut mos = BTreeMap::new();
    for (name, device) in devices.iter() {
        if let Device::Mos1(model, gate, _) = device {
            mos.entry(name.to_ascii_lowercase())
                .and_modify(|v| *v = None)
                .or_insert(Some((model, gate)));
        }
    }

    params
        .iter()
        .map(|param| {
            let TransientParameter::Primitive(name) = param else {
                return Err(error(
                    "settling adjoint requires analytic primitive parameters",
                ));
            };
            let key = name.to_ascii_lowercase();
            let unknown = || {
                error(format!(
                    "unknown, ambiguous or unsupported settling parameter {name}"
                ))
            };
            let (base, axis) = key.rsplit_once('.').unwrap_or(("", ""));
            let is_supply = key == supply || (base == supply && axis == "dc");
            let (nominal, partial) = if let Some(entry) = linear.get(&key) {
                if is_supply || mos.contains_key(base) {
                    return Err(unknown());
                }
                let (value, stamps) = entry.as_ref().ok_or_else(unknown)?;
                (*value, Partial::Linear(stamps.clone()))
            } else if is_supply {
                (vdd, Partial::Supply(circuit.residual_row(branch)))
            } else {
                let (model, gate) = mos.get(base).copied().flatten().ok_or_else(unknown)?;
                let axis = if axis == "vth0" { "vto" } else { axis };
                if !matches!(axis, "w" | "l" | "vto" | "kp" | "lambda") {
                    return Err(unknown());
                }
                let partial = MosPartial::new(model, gate.as_deref(), axis, model.multiplier)
                    .ok_or_else(unknown)?;
                (
                    partial.nominal,
                    Partial::Mos(Box::new(MosAxis {
                        partial,
                        terminals: model.terminals,
                        gate: gate.clone(),
                        axis: axis.to_owned(),
                        stamp: LocalStamp::default(),
                    })),
                )
            };
            if !nominal.is_finite() {
                return Err(unknown());
            }
            Ok(Column {
                name: name.clone(),
                nominal,
                partial,
                gradient: Vec::new(),
            })
        })
        .collect()
}

// Accumulated history contributions to F and Q at the current stage.
// The BDF stage also reaches across the TR stage to the previous endpoint.
struct Adjoint {
    f: Vec<f64>,
    q: Vec<f64>,
    older_q: Vec<f64>,
    lambda: Vec<f64>,
}

impl Adjoint {
    fn new(n: usize) -> Self {
        Self {
            f: vec![0.; n],
            q: vec![0.; n],
            older_q: vec![0.; n],
            lambda: vec![0.; n],
        }
    }

    fn history(&mut self, alpha: f64, endpoint: bool) {
        let weight = 1. / (GAMMA * (2. - GAMMA));
        for (i, &l) in self.lambda.iter().enumerate() {
            if endpoint {
                self.f[i] = 0.;
                self.q[i] = alpha * weight * l;
                self.older_q[i] = alpha * (1. - weight) * l;
            } else {
                self.f[i] = -l;
                self.q[i] = self.older_q[i] + alpha * l;
            }
        }
        self.lambda.fill(0.);
    }
}

// One evaluation of each local partial serves every objective. Workers own
// disjoint columns and visit samples in the same order for any worker count.
fn contract(
    columns: &mut [Column],
    adjoints: &[Adjoint],
    sim: &Simulator,
    time: f64,
    x: &[f64],
    flags: u32,
) -> Result<()> {
    let circuit = &sim.circuit;
    parallel(columns, sim.config.osdi_workers, 1, |_, col| {
        let mut add = |rows: (Node, Node), df: f64, dq: f64| {
            let (p, n) = rows;
            for (g, a) in col.gradient.iter_mut().zip(adjoints) {
                *g += (voltage(&a.f, p) - voltage(&a.f, n)) * df
                    + (voltage(&a.q, p) - voltage(&a.q, n)) * dq;
            }
        };
        match &mut col.partial {
            Partial::Supply(row) => add((*row, GROUND), -1., 0.),
            Partial::Linear(stamps) => {
                for s in stamps.iter() {
                    let v = voltage(x, s.control.0) - voltage(x, s.control.1);
                    add(s.rows, s.g * v, s.c * v);
                }
            }
            Partial::Mos(m) => {
                let mut scatter = |nodes: &[Node], stamp: &LocalStamp| {
                    for (i, &node) in nodes.iter().enumerate() {
                        add((circuit.residual_row(node), GROUND), stamp.f[i], stamp.q[i]);
                    }
                };
                m.partial.evaluate(time, x, flags, &mut m.stamp);
                scatter(&m.terminals, &m.stamp);
                if let Some(gate) = &m.gate {
                    gate.partial(&m.axis, x, &mut m.stamp);
                    scatter(&gate.nodes, &m.stamp);
                }
            }
        }
        Ok(())
    })?;
    Ok(())
}

fn reverse(
    sim: &Simulator,
    steps: &[DenseStep],
    objectives: &Objectives,
    columns: &mut [Column],
) -> Result<SolveCounts> {
    let mut counts = SolveCounts {
        forward_steps: steps.len(),
        ..Default::default()
    };
    if columns.is_empty() {
        return Ok(counts);
    }
    let n = sim.x.len();
    let mut work = vec![0.; n];
    let mut solver = PencilLu::new();
    let mut adjoints: Vec<_> = objectives.direct.iter().map(|_| Adjoint::new(n)).collect();
    for col in columns.iter_mut() {
        col.gradient = if matches!(col.partial, Partial::Supply(_)) {
            objectives.direct.clone()
        } else {
            vec![0.; adjoints.len()]
        };
    }

    for (k, seeds) in objectives.rows.iter().enumerate().rev() {
        let step = &steps[k.saturating_sub(1) / 2];
        let endpoint = k.is_multiple_of(2);
        let (time, x): (_, &[f64]) = if k == 0 {
            (step.start, &step.first)
        } else if endpoint {
            (step.end, &step.last)
        } else {
            (step.time_at(GAMMA), &step.stage)
        };
        let (f, q) = sim.circuit.transient_jacobians(time, x)?;
        for seed in seeds {
            adjoints[seed.objective].lambda[seed.node.0] += seed.weight;
        }
        // Pull the pending F/Q weights through their own bias Jacobians
        // before adding the current residual's -lambda and -alpha*lambda.
        for a in &mut adjoints {
            for i in 0..n {
                for &(j, v) in f.row(i) {
                    a.lambda[j] += v * a.f[i];
                }
                for &(j, v) in q.row(i) {
                    a.lambda[j] += v * a.q[i];
                }
            }
        }
        let (f, q, alpha, flags) = if k == 0 {
            // Initial transient history and the implicit DC operating point
            // are separate residuals, even at the same state and timestamp.
            contract(columns, &adjoints, sim, time, x, ANALYSIS_TRAN)?;
            for a in &mut adjoints {
                a.f.fill(0.);
                a.q.fill(0.);
            }
            let (g, c) = sim.circuit.jacobians(time, x)?;
            (g, c, 0., ANALYSIS_DC | ANALYSIS_STATIC)
        } else {
            (f, q, 2. / (GAMMA * (step.end - step.start)), ANALYSIS_TRAN)
        };
        if !alpha.is_finite() {
            return Err(error("non-finite settling stage coefficient"));
        }
        let lu = solver.factor(&f, &q, alpha)?;
        counts.reverse_factorizations += 1;
        for a in &mut adjoints {
            lu.solve_transpose(&mut a.lambda, &mut work);
            counts.transpose_solves += 1;
            for (i, &l) in a.lambda.iter().enumerate() {
                a.f[i] -= l;
                a.q[i] -= alpha * l;
            }
            if !all_finite(&a.f) || !all_finite(&a.q) {
                return Err(error("non-finite settling adjoint"));
            }
        }
        contract(columns, &adjoints, sim, time, x, flags)?;
        for a in &mut adjoints {
            a.history(alpha, endpoint);
        }
    }
    Ok(counts)
}

impl Metric {
    fn new(value: f64, columns: &[Column], derivative: impl Fn(&Column) -> f64) -> Result<Self> {
        let gradient: Vec<_> = columns.iter().map(derivative).collect();
        let scores: Vec<_> = columns
            .iter()
            .zip(&gradient)
            .map(|(p, g)| (p.nominal * g).abs())
            .collect();
        if !value.is_finite() || !all_finite(&gradient) || !all_finite(&scores) {
            return Err(error("non-finite settling result"));
        }
        let mut ranking: Vec<_> = (0..columns.len()).collect();
        ranking.sort_by(|&i, &j| scores[j].total_cmp(&scores[i]));
        Ok(Self {
            value,
            gradient,
            ranking,
        })
    }
}

impl Objectives {
    fn report(
        self,
        levels: &Levels,
        columns: &[Column],
        counts: SolveCounts,
    ) -> Result<SettlingReport> {
        let delay = self.t50 - self.trigger;
        let edp = Metric::new(self.energy * delay, columns, |p| {
            delay * p.gradient[ENERGY] + self.energy * p.gradient[DELAY]
        })?;
        let mut peak_bundle = Vec::with_capacity(self.peaks.len());
        let sign = levels.span.v.signum();
        for (i, (time, voltage)) in self.peaks.into_iter().enumerate() {
            let excess = voltage - levels.target.v;
            let ratio = excess / levels.span.v;
            let rail = |p: &Column| f64::from(matches!(p.partial, Partial::Supply(_)));
            let de = |p: &Column| p.gradient[PEAK + i] - rail(p) * levels.target.dv;
            peak_bundle.push(Peak {
                time,
                voltage,
                overshoot: Metric::new(sign * excess, columns, |p| sign * de(p))?,
                os_pct: Metric::new(100. * ratio, columns, |p| {
                    100. * (de(p) - ratio * rail(p) * levels.span.dv) / levels.span.v
                })?,
            });
        }
        Ok(SettlingReport {
            parameters: columns
                .iter()
                .map(|p| (p.name.clone(), p.nominal))
                .collect(),
            t10: self.t10,
            t50: self.t50,
            t90: self.t90,
            trigger_time: self.trigger,
            slew_rate: Metric::new(self.slew, columns, |p| p.gradient[SLEW])?,
            t_settle: Metric::new(self.settle, columns, |p| p.gradient[SETTLE])?,
            e_sw: Metric::new(self.energy, columns, |p| p.gradient[ENERGY])?,
            t_pd: Metric::new(delay, columns, |p| p.gradient[DELAY])?,
            edp,
            peak_bundle,
            counts,
        })
    }
}

/// Advance from a fresh DC operating point to `stop` and differentiate a
/// single transition. Uses the simulator's configured worker count. Pass
/// an empty parameter list for measurements only. A measurement failure
/// can leave the simulator advanced.
///
/// Request case-insensitive flattened primitive names for R, L, C, the
/// supply (bare or with `.dc`), or MOS1 `.w`, `.l`, signed `.vto`, `.kp`
/// and `.lambda`. MOS coordinates refer to the assembled instance at its
/// operating temperature. Changing the independent supply leaves other
/// source waveforms fixed.
///
/// Requires smooth TR-BDF2 stages without projections or hidden state.
/// Near a threshold, consecutive knots within the voltage tolerance must
/// form a monotone crossing. Exact knot hits require matching physical slopes.
/// Grazing, ambiguous band contact and missing crossings return errors.
pub fn settling_adjoint(
    sim: &mut Simulator,
    stop: f64,
    spec: &SettlingSpec,
    params: &[TransientParameter],
) -> Result<SettlingReport> {
    let c = &sim.circuit;
    c.check_checkpointed_adjoint()?;
    if sim.config.method != Method::TrBdf2
        || sim.config.osdi_workers == 0
        || sim.config.white_noise_seed.is_some()
        || sim.config.tral.is_some()
        || !c.core.recipes.is_empty()
        || !c.feedthrough_rows().is_empty()
        || !sim.guards.is_empty()
        || !stop.is_finite()
        || stop <= sim.time
        || !sim.at_initial_dc()
        || sim.config.uic
        || !c.dc_clamps().is_empty()
        || c.initial_source_jump()
        || c.before_source_jump(sim.time, stop).is_some()
    {
        return Err(error(
            "settling adjoint requires a smooth, deterministic TR-BDF2 interval from DC",
        ));
    }
    for node in [spec.input, spec.output] {
        if node.0 >= c.physical_unknowns() || c.source_branch(node.0) {
            return Err(error("invalid step-response voltage node"));
        }
    }
    let supply = spec.supply.to_ascii_lowercase();
    let source = c
        .core
        .named_sources
        .get(&supply)
        .ok_or_else(|| error("unknown step-response supply"))?;
    let (branch, GROUND, Source::Dc(vdd)) = c.core.sources[source.index] else {
        return Err(error("settling adjoint requires a DC voltage supply"));
    };
    if c.branch(&supply) != Some(branch) || !vdd.is_finite() || vdd <= 0. {
        return Err(error("invalid step-response voltage supply"));
    }
    let levels = Levels::new(spec, vdd, sim.config.atol)?;
    let mut columns = columns(c, params, &supply, branch, vdd)?;
    let steps = record(sim, stop)?;
    let objectives = Objectives::measure(&steps, spec, &levels, branch, vdd)?;
    let counts = reverse(sim, &steps, &objectives, &mut columns)?;
    objectives.report(&levels, &columns, counts)
}

fn record(sim: &mut Simulator, stop: f64) -> Result<Vec<DenseStep>> {
    let circuit = sim.circuit.clone();
    let mut steps = Vec::new();
    while sim.time < stop {
        // A capacitive drive corner can project algebraic currents at
        // fixed charge. The outgoing sample then has its own equation.
        let left = sim.x.clone();
        let (step, events) = sim.step(stop)?;
        if step.method != Method::TrBdf2
            || step.middle != GAMMA
            || !step.end.is_finite()
            || step.end <= step.start
            || !circuit.same_devices(&sim.circuit)
            || !events.is_empty()
            || !Arc::ptr_eq(&step.first, &left)
            || !Arc::ptr_eq(&step.last, &sim.x)
            || sim.circuit.floating_jump.is_some()
            || !all_finite(&step.first)
            || !all_finite(&step.stage)
            || !all_finite(&step.last)
        {
            return Err(error("unsupported event or stage in step response"));
        }
        steps.push(step);
    }
    Ok(steps)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, Mos1, MosType};

    const NAMES: [&str; 14] = [
        "Rs",
        "L1",
        "Cload",
        "Vdd.dc",
        "Mn.w",
        "Mn.l",
        "Mn.vto",
        "Mn.kp",
        "Mn.lambda",
        "Mp.w",
        "Mp.l",
        "Mp.vto",
        "Mp.kp",
        "Mp.lambda",
    ];
    const DESIGN: [f64; 14] = [
        64., 45e-9, 0.38e-12, 1.2, 14e-6, 0.40e-6, 0.32, 215e-6, 0.12, 27e-6, 0.42e-6, -0.34,
        119e-6, 0.09,
    ];
    const STOP: f64 = 3.01e-9;
    const METRICS: [&str; 7] = ["SR", "settle", "OS%", "E_sw", "t_pd", "EDP", "OS"];

    fn params() -> [TransientParameter; 14] {
        NAMES.map(|name| TransientParameter::Primitive(name.into()))
    }

    fn config(workers: usize, h: f64) -> Config {
        Config {
            osdi_workers: workers,
            adaptive: false,
            initial_step: h,
            max_step: h,
            atol: 1e-13,
            rtol: 1e-10,
            ..Default::default()
        }
    }

    // CMOS inverter driving a lossy underdamped line and a finite load.
    // Both channels include mobile charge, overlap and junction capacitance.
    fn stage(p: &[f64; 14], workers: usize) -> Result<(Simulator, SettlingSpec)> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-17, 1e-14)?;
        let [vdd, input, drain, line, output] =
            ["vdd", "in", "d", "line", "out"].map(|s| b.node(s));
        b.named_voltage("Vdd", vdd, GROUND, Source::Dc(p[3]), Default::default())?;
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 1.2), (45e-12, 1.2), (282e-12, 0.)]),
        );
        for (i, kind, rail, name) in [
            (4, MosType::Nmos, GROUND, "Mn"),
            (9, MosType::Pmos, vdd, "Mp"),
        ] {
            let mut m = Mos1::new(kind, drain, input, rail, rail);
            m.w = p[i];
            m.l = p[i + 1];
            m.vth = if kind == MosType::Nmos {
                p[i + 2]
            } else {
                -p[i + 2]
            };
            m.kp = p[i + 3];
            m.lambda = p[i + 4];
            b.named_mos1(name, m);
        }
        b.resistor(drain, line, p[0]);
        b.record_sens_primitive("Rs", 'r', None);
        b.named_inductor("L1", line, output, p[1])?;
        b.record_sens_primitive("L1", 'l', None);
        b.capacitor(output, GROUND, p[2]);
        b.record_sens_primitive("Cload", 'c', None);
        b.resistor(output, GROUND, 7200.);
        let sim = Simulator::new(b.build()?, config(workers, 5e-12), vec![], true)?;
        Ok((
            sim,
            SettlingSpec {
                supply: "Vdd".into(),
                input,
                output,
                input_threshold: Level::Supply(0.5),
                input_direction: CrossingDirection::Falling,
                start: Level::Volts(0.),
                target: Level::Supply(0.97),
                eps_band: Level::Supply(0.017),
                peak_tolerance: 0.,
            },
        ))
    }

    fn metrics(r: &SettlingReport) -> [&Metric; 7] {
        let [peak] = r.peak_bundle.as_slice() else {
            panic!("expected an isolated peak")
        };
        [
            &r.slew_rate,
            &r.t_settle,
            &peak.os_pct,
            &r.e_sw,
            &r.t_pd,
            &r.edp,
            &peak.overshoot,
        ]
    }

    // Independent forward-only readout. Bisect crossings in the two halves
    // of each step, integrate current with Simpson's rule at the true half
    // time and use the analytic input ramp for the trigger.
    fn oracle(p: &[f64; 14]) -> Result<[f64; 7]> {
        let (mut sim, spec) = stage(p, 1)?;
        let rail = sim.circuit.branch("Vdd").unwrap();
        let target = 0.97 * p[3];
        let band = 0.017 * p[3];
        let mut times = [None; 3];
        let mut entries = Vec::new();
        let mut energy = 0.;
        let mut peak = sim.voltage(spec.output);
        while sim.time < STOP {
            let (s, _) = sim.step(STOP)?;
            let h = s.end - s.start;
            peak = peak.max(s.stage[spec.output.0]).max(s.last[spec.output.0]);
            energy -=
                h * p[3] * (s.first[rail.0] + 4. * s.node_at(rail, 0.5) + s.last[rail.0]) / 6.;
            let v = |u| s.node_at(spec.output, u);
            for (a, b) in [(0., 0.5), (0.5, 1.)] {
                let bisect = |threshold: f64| {
                    let (mut l, mut r) = (a, b);
                    for _ in 0..55 {
                        let m = (l + r) / 2.;
                        if (v(m) < threshold) == (v(a) < threshold) {
                            l = m;
                        } else {
                            r = m;
                        }
                    }
                    s.start + h * (l + r) / 2.
                };
                for (time, frac) in times.iter_mut().zip([0.1, 0.5, 0.9]) {
                    let level = frac * target;
                    if time.is_none() && v(a) < level && v(b) >= level {
                        *time = Some(bisect(level));
                    }
                }
                if (v(a) - target).abs() > band && (v(b) - target).abs() < band {
                    entries.push(bisect(target + band.copysign(v(a) - target)));
                }
            }
        }
        let [lo, mid, hi] = times.map(Option::unwrap);
        let delay = mid - (45e-12 + 237e-12 * (1. - 0.5 * p[3] / 1.2));
        let excess = peak - target;
        assert!(entries.len() >= 2 && excess > band);
        assert!((sim.voltage(spec.output) - target).abs() < band);
        Ok([
            0.8 * target / (hi - lo),
            *entries.last().unwrap(),
            100. * excess / target,
            energy,
            delay,
            energy * delay,
            excess,
        ])
    }

    #[test]
    fn nonlinear_cmos_rlc_two_step_central_fd_and_constant_solves() -> Result<()> {
        let (mut sim, spec) = stage(&DESIGN, 1)?;
        let r = settling_adjoint(&mut sim, STOP, &spec, &params())?;
        let (mut one, _) = stage(&DESIGN, 1)?;
        let reduced = settling_adjoint(&mut one, STOP, &spec, &params()[..1])?;
        let counts = r.counts;
        assert_eq!(counts, reduced.counts);
        assert_eq!(counts.reverse_factorizations, 2 * counts.forward_steps + 1);
        assert_eq!(counts.transpose_solves, 5 * counts.reverse_factorizations);
        let values = metrics(&r);
        let nominal = oracle(&DESIGN)?;
        eprintln!("CMOS values {nominal:?} {counts:?}");
        for (j, m) in values.iter().enumerate() {
            assert_eq!(m.gradient.len(), DESIGN.len());
            assert!((m.value / nominal[j] - 1.).abs() < 1e-11, "{}", METRICS[j]);
        }
        let mut worst = 0_f64;
        for (i, &p) in DESIGN.iter().enumerate() {
            assert_eq!(r.parameters[i], (NAMES[i].into(), p));
            // Lambda multiplies Vds. Perturb the dimensionless channel
            // modulation at the rail so the small off-going contribution
            // stays above cancellation in the two independent solves.
            let width = if NAMES[i].ends_with(".lambda") {
                1e-4 / DESIGN[3]
            } else {
                2e-5 * p.abs()
            };
            for h in [width, width / 2.] {
                let sample = |delta| {
                    let mut trial = DESIGN;
                    trial[i] += delta;
                    oracle(&trial)
                };
                let (plus, minus) = (sample(h)?, sample(-h)?);
                for (j, m) in values.iter().enumerate() {
                    let fd = (plus[j] - minus[j]) / (2. * h);
                    let adj = m.gradient[i];
                    let relative = ((adj - fd) / fd).abs();
                    assert!(
                        relative <= 1e-6,
                        "{} {} h={h:e} adj={adj:e} fd={fd:e} relative={relative:e}",
                        NAMES[i],
                        METRICS[j]
                    );
                    worst = worst.max(relative);
                }
            }
        }
        eprintln!(
            "{} parameters x {} metrics x 2 steps, worst relative error {worst:e}",
            DESIGN.len(),
            METRICS.len()
        );
        Ok(())
    }

    fn bits(x: &[f64]) -> Vec<u64> {
        x.iter().map(|v| v.to_bits()).collect()
    }

    #[test]
    fn d1_four_workers_match_serial_and_unobserved_forward_at_zero_ulp() -> Result<()> {
        let (mut reference, _) = stage(&DESIGN, 1)?;
        let mut plain = Vec::new();
        while reference.time < STOP {
            plain.push(reference.step(STOP)?.0);
        }
        let digest = reference.trajectory_digest().unwrap();
        let run = |workers| -> Result<_> {
            let (mut observed, _) = stage(&DESIGN, workers)?;
            let tape = record(&mut observed, STOP)?;
            assert_eq!(tape.len(), plain.len());
            for (step, expected) in tape.iter().zip(&plain) {
                assert_eq!(step.method, expected.method);
                assert_eq!(step.start.to_bits(), expected.start.to_bits());
                assert_eq!(step.end.to_bits(), expected.end.to_bits());
                assert_eq!(bits(&step.first), bits(&expected.first));
                assert_eq!(bits(&step.stage), bits(&expected.stage));
                assert_eq!(bits(&step.last), bits(&expected.last));
            }
            let (mut sim, spec) = stage(&DESIGN, workers)?;
            let report = settling_adjoint(&mut sim, STOP, &spec, &params())?;
            assert_eq!(sim.trajectory_digest(), Some(digest));
            assert_eq!(bits(&sim.x), bits(&reference.x));
            assert_eq!(report.counts.forward_steps, plain.len());
            Ok(report)
        };
        let (a, b) = (run(1)?, run(4)?);
        assert_eq!(a.counts, b.counts);
        assert_eq!(a.parameters, b.parameters);
        let times = |r: &SettlingReport| {
            bits(&[
                r.t10,
                r.t50,
                r.t90,
                r.trigger_time,
                r.peak_bundle[0].time,
                r.peak_bundle[0].voltage,
            ])
        };
        assert_eq!(times(&a), times(&b));
        for (u, v) in metrics(&a).into_iter().zip(metrics(&b)) {
            assert_eq!(u.value.to_bits(), v.value.to_bits());
            assert_eq!(bits(&u.gradient), bits(&v.gradient));
            assert_eq!(u.ranking, v.ranking);
            let mut expected: Vec<_> = (0..DESIGN.len()).collect();
            let magnitude = |i: usize| (DESIGN[i] * u.gradient[i]).abs();
            expected.sort_by(|&i, &j| magnitude(j).total_cmp(&magnitude(i)));
            assert_eq!(u.ranking, expected);
        }
        Ok(())
    }

    // Two equal ringing peaks on an equal-resistance divider. Exchanging
    // the two drives at the second peak reverses the two partials.
    #[test]
    fn clarke_bundle_keeps_both_peak_gradients_and_stable_tie_order() -> Result<()> {
        let c = crate::parse_netlist(
            "Vdd vdd 0 1
Va a 0 PWL(0 0 1 1.5 2 0.75 3 1 4 1)
Vb b 0 PWL(0 0 1 1 2 0.75 3 1.5 4 1)
Ra a out 1024
Rb b out 1024
Rload vdd 0 1024",
        )?;
        let spec = SettlingSpec {
            supply: "vdd".into(),
            input: c.node("a").unwrap(),
            output: c.node("out").unwrap(),
            input_threshold: Level::Volts(0.5),
            input_direction: CrossingDirection::Rising,
            start: Level::Volts(0.),
            target: Level::Supply(1.),
            eps_band: Level::Volts(0.05),
            peak_tolerance: 0.,
        };
        let axes = ["Ra", "Rb", "Vdd"].map(|s| TransientParameter::Primitive(s.into()));
        let mut sim = Simulator::new(c, config(4, 0.25), vec![], true)?;
        let r = settling_adjoint(&mut sim, 5., &spec, &axes)?;
        assert_eq!(
            r.counts.transpose_solves,
            6 * r.counts.reverse_factorizations
        );
        assert_eq!(r.peak_bundle.len(), 2);
        let g = 0.125 / 1024.;
        for (peak, (time, da)) in r.peak_bundle.iter().zip([(1., -g), (3., g)]) {
            assert_eq!(peak.time, time);
            assert_eq!(peak.voltage, 1.25);
            assert_eq!(peak.overshoot.gradient, [da, -da, -1.]);
            assert_eq!(peak.os_pct.gradient, [100. * da, -100. * da, -125.]);
            assert_eq!(peak.os_pct.ranking, [2, 0, 1]);
        }
        assert!((r.t_settle.value - 3.8).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn falling_output_and_resistive_input_at_smooth_mesh_knots() -> Result<()> {
        // V(in) = t through a divider. V(out) = 1 - t until 1.25 s.
        // The input trigger and output 50% crossing land exactly on accepted endpoints.
        let c = crate::parse_netlist(
            "Vdd vdd 0 1
Vdrive drive 0 PWL(0 0 1 2)
Vout out 0 PWL(0 1 1.25 -0.25 1.5 0)
Ra drive in 1024
Rb in 0 1024
Rload vdd 0 1024",
        )?;
        let spec = SettlingSpec {
            supply: "Vdd".into(),
            input: c.node("in").unwrap(),
            output: c.node("out").unwrap(),
            input_threshold: Level::Volts(0.25),
            input_direction: CrossingDirection::Rising,
            start: Level::Supply(1.),
            target: Level::Volts(0.),
            eps_band: Level::Supply(0.08),
            peak_tolerance: 0.,
        };
        let axes = ["Ra", "Rb", "Vdd"].map(|s| TransientParameter::Primitive(s.into()));
        let mut sim = Simulator::new(c, config(1, 0.25), vec![], true)?;
        let r = settling_adjoint(&mut sim, 2., &spec, &axes)?;
        let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-14, "{a} vs {b}");
        close(r.slew_rate.value, -1.);
        close(r.slew_rate.gradient[2], 0.);
        close(r.t_settle.value, 1.42);
        close(r.t_settle.gradient[2], -0.08);
        close(r.peak_bundle[0].os_pct.value, 25.);
        close(r.peak_bundle[0].os_pct.gradient[2], -25.);
        close(r.t_pd.value, 0.25);
        close(r.t_pd.gradient[0], -0.125 / 1024.);
        close(r.t_pd.gradient[1], 0.125 / 1024.);
        close(r.t_pd.gradient[2], -0.5);
        close(r.e_sw.value, 2. / 1024.);
        close(r.e_sw.gradient[2], 4. / 1024.);
        close(r.edp.gradient[2], 0.);
        Ok(())
    }

    #[test]
    fn settling_near_knots_reject_touch_reversal_and_corner() {
        let edge = |values: &[f64]| {
            let steps: Vec<_> = values
                .windows(2)
                .enumerate()
                .map(|(i, v)| DenseStep {
                    start: i as f64,
                    end: (i + 1) as f64,
                    middle: GAMMA,
                    method: Method::TrBdf2,
                    first: vec![v[0]].into(),
                    last: vec![v[1]].into(),
                    stage: vec![v[0] + GAMMA * (v[1] - v[0])],
                })
                .collect();
            first_edge(
                &steps,
                Node(0),
                Reference { v: 0., dv: 0. },
                CrossingDirection::Either,
                1.,
            )
        };
        assert!(edge(&[2., 0.2, 0., 0.1, 2.]).is_err());
        assert!(edge(&[-2., 0.2, -0.1, 2.]).is_err());
        assert!(edge(&[-2., 0., 3.]).is_err());
        let crossing = edge(&[2., 0.5, -0.25, -2.]).unwrap();
        assert!((crossing.time - 5. / 3.).abs() < 1e-14);
        assert!((crossing.inv_slope + 4. / 3.).abs() < 1e-14);
    }

    #[test]
    fn interior_last_exit_and_unresolved_boundary_guards() -> Result<()> {
        let (_, spec) = stage(&DESIGN, 1)?;
        let spec = SettlingSpec {
            target: Level::Volts(1.),
            eps_band: Level::Volts(0.1),
            ..spec
        };
        let levels = Levels::new(&spec, 1., 1e-12)?;
        let arc = |v: f64, curvature: f64| DenseStep {
            start: 0.,
            end: 1.,
            middle: GAMMA,
            method: Method::TrBdf2,
            first: vec![v].into(),
            last: vec![v].into(),
            stage: vec![v + curvature * GAMMA * (1. - GAMMA)],
        };
        let node = Node(0);
        // Both endpoints are inside. The later of the two interior roots
        // is the re-entry, for excursions on either side of the band.
        for curvature in [0.48, -0.48] {
            let hit = last_entry(&[arc(1., curvature)], node, &levels)?;
            assert!((hit.time - (1. + (1_f64 / 6.).sqrt()) / 2.).abs() < 1e-14);
        }
        for curvature in [0.4, -0.4, 0.4 - 1e-12] {
            assert!(last_entry(&[arc(1., curvature)], node, &levels).is_err());
        }
        for end in [0.5, 0.9, 0.9 + 1e-13, 1.1] {
            assert!(last_entry(&[arc(end, 0.)], node, &levels).is_err());
        }
        for s in [arc(0.5, 0.), arc(0., 2.), arc(0., 0.)] {
            assert!(first_edge(
                &[s],
                node,
                levels.trigger,
                CrossingDirection::Either,
                levels.tol
            )
            .is_err());
        }
        Ok(())
    }

    #[test]
    fn missing_unsettled_and_unsupported_fail_closed() -> Result<()> {
        let (mut sim, mut spec) = stage(&DESIGN, 1)?;
        let bad = [TransientParameter::Primitive("Mn.unknown".into())];
        assert!(settling_adjoint(&mut sim, STOP, &spec, &bad).is_err());
        sim.config.method = Method::Gear2;
        assert!(settling_adjoint(&mut sim, STOP, &spec, &params()).is_err());
        assert_eq!(sim.time, 0.);
        sim.config.method = Method::TrBdf2;
        spec.input_threshold = Level::Volts(2.);
        let missing = settling_adjoint(&mut sim, STOP, &spec, &[]).unwrap_err();
        assert!(missing.to_string().contains("missing"));
        let (mut sim, mut spec) = stage(&DESIGN, 1)?;
        spec.target = Level::Supply(0.7);
        let unsettled = settling_adjoint(&mut sim, STOP, &spec, &params()).unwrap_err();
        assert!(unsettled.to_string().contains("unsettled"));
        let switch = crate::parse_netlist(
            "Vdd vdd 0 1\nVin in 0 0\nR1 vdd out 1k\nS1 out 0 in 0 10 1meg 0.5 0.05",
        )?;
        spec.input = switch.node("in").unwrap();
        spec.output = switch.node("out").unwrap();
        let mut sim = Simulator::new(switch, config(1, 1e-12), vec![], true)?;
        let unsupported = settling_adjoint(&mut sim, STOP, &spec, &[]).unwrap_err();
        assert!(unsupported.to_string().contains("switch"));
        assert_eq!(sim.time, 0.);
        Ok(())
    }
}
