//! Self-heated low-side MOS1 power stages on a shared thermal RC network.
//!
//! Each output has a TC load from Vdd to the drain and a grounded source.
//! Both dissipations heat the same junction. State order is drain voltages
//! followed by rises above ambient. Electrical coefficients are specified
//! at T0, so their temperature offset d is (Tamb - T0) + rise. The load
//! has R = R0 (1 + tc1 d + tc2 d²). The threshold shifts by tc_vth d
//! and the channel mobility scales by (T0 / (T0 + d))^alpha_mu.
//!
//! Use [ThermalSpec::dc] or [ThermalSpec::transient], then request any
//! number of [Metric]s from [ThermalSolution::sensitivities]. Each scalar
//! output (each generator at a peak tie) costs one transpose solve per
//! implicit stage through its sample, independent of the number of axes.
//! The tape retains the converged sparse factors. The grid and gate pulse
//! multipliers are fixed when taking derivatives.

use crate::linear::{all_finite, parallel_indexed_jobs, Matrix};
use crate::sparse_lu::{SparseLuBackend, StoredLu};
use crate::{adjoint, detmath, error, Method, Result, GAMMA};
use std::collections::BTreeMap;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// One MOS1 channel with a resistive load. SI units including W and L in m.
/// The gate voltage is vgs in DC and vgs times the pulse multiplier in transient.
#[derive(Clone, Debug)]
pub struct PowerStage {
    pub junction: usize,
    pub r0: f64,
    pub tc1: f64,
    pub tc2: f64,
    pub vgs: f64,
    pub vth0: f64,
    pub tc_vth: f64,
    pub kp0: f64,
    pub alpha_mu: f64,
    pub w: f64,
    pub l: f64,
    pub lambda: f64,
}

/// Thermal resistor (K/W) or capacitor (J/K). None denotes ambient.
/// Edges may run between any two nodes, including passive package nodes.
#[derive(Clone, Copy, Debug)]
pub struct ThermalEdge {
    pub a: usize,
    pub b: Option<usize>,
    pub value: f64,
}

#[derive(Clone, Debug)]
pub struct ThermalSpec {
    pub devices: Vec<PowerStage>,
    pub vdd: f64,
    /// Absolute ambient and model reference temperatures in K.
    pub t_amb: f64,
    pub t0: f64,
    /// Number of nodes excluding ambient. Each must have a path to
    /// ambient in both the resistive and capacitive networks.
    pub thermal_nodes: usize,
    /// Includes junction-to-ambient resistances and mutual coupling.
    pub r_th: Vec<ThermalEdge>,
    /// Use shunts for Cauer ladders or parallel RC sections for Foster.
    pub c_th: Vec<ThermalEdge>,
    /// Reject a trajectory exceeding this rise in K at any thermal node.
    pub max_rise: f64,
}

/// Hold each gate multiplier constant over this interval (seconds).
#[derive(Clone, Debug)]
pub struct PulseStep {
    pub dt: f64,
    pub drive: Vec<f64>,
}

/// Indices refer to the corresponding input edge or device list.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Parameter {
    Vdd,
    TAmb,
    T0,
    RTh(usize),
    CTh(usize),
    R0(usize),
    Tc1(usize),
    Tc2(usize),
    Vgs(usize),
    Vth0(usize),
    TcVth(usize),
    Kp0(usize),
    AlphaMu(usize),
    W(usize),
    L(usize),
    Lambda(usize),
}

/// Sample 0 is DC or the cold start. A transient sample k > 0 is the
/// endpoint of pulse interval k - 1, just before any further gate change.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Metric {
    /// Use sample 0 of a DC solution for the steady-state rise.
    DeltaT { sample: usize, node: usize },
    /// Hot current from the supply through the TC resistor, in A.
    ILoad { sample: usize, device: usize },
    /// Hot drain voltage, in V.
    VOut { sample: usize, device: usize },
    /// Maximum absolute temperature over all device junctions and samples.
    TjPeak,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Sample {
    pub time: f64,
    /// Device order, in V, A and W.
    pub v_out: Vec<f64>,
    pub i_load: Vec<f64>,
    pub power: Vec<f64>,
    /// Thermal node order, in K.
    pub delta_t: Vec<f64>,
}

pub type Gradient = BTreeMap<Parameter, f64>;

#[derive(Debug, PartialEq)]
pub struct ActivePeak {
    pub sample: usize,
    pub device: usize,
    pub gradient: Gradient,
}

#[derive(Debug, PartialEq)]
pub struct Sensitivity {
    pub metric: Metric,
    pub value: f64,
    /// At an exact tie this is the equal-weight Clarke subgradient.
    pub gradient: Gradient,
    /// All active peak generators in sample and device order. Empty for
    /// metrics other than TjPeak.
    pub active_peaks: Vec<ActivePeak>,
    /// Decreasing |parameter * derivative|, using the largest absolute
    /// contribution across peak generators. Ties use parameter order.
    pub culprits: Vec<(Parameter, f64)>,
    pub reverse_solves: usize,
}

#[derive(Debug, PartialEq)]
pub struct ThermalReport {
    pub sensitivities: Vec<Sensitivity>,
    /// SHA-256 of sampled states, objectives, gradients, ties and rankings.
    pub sha256: String,
}

fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.
}

impl ThermalEdge {
    fn drop(self, x: &[f64]) -> f64 {
        x[self.a] - self.b.map_or(0., |b| x[b])
    }

    fn inject(self, x: &mut [f64], flow: f64) {
        x[self.a] += flow;
        if let Some(b) = self.b {
            x[b] -= flow;
        }
    }

    fn stamp(self, j: &mut Matrix, offset: usize, g: f64) {
        let a = offset + self.a;
        j.add(a, a, g);
        if let Some(b) = self.b {
            let b = offset + b;
            j.add(a, b, -g);
            j.add(b, a, -g);
            j.add(b, b, g);
        }
    }
}

// Both G and C need a path to ambient for every node. In particular,
// a finite time step must never hide a floating DC component.
fn validate_network(edges: &[ThermalEdge], n: usize) -> Result<()> {
    if edges.len() < n {
        return Err(error("insufficient thermal paths to ambient"));
    }
    let mut neighbors = vec![vec![]; n + 1];
    for &ThermalEdge { a, b, value } in edges {
        if a >= n || b.is_some_and(|i| i >= n || i == a) || !positive(value) {
            return Err(error("invalid thermal RC edge"));
        }
        let b = b.unwrap_or(n);
        neighbors[a].push(b);
        neighbors[b].push(a);
    }
    let mut seen = vec![false; n + 1];
    let mut stack = vec![n];
    while let Some(i) = stack.pop() {
        if !seen[i] {
            seen[i] = true;
            stack.extend_from_slice(&neighbors[i]);
        }
    }
    if seen.contains(&false) {
        return Err(error("floating thermal RC component"));
    }
    Ok(())
}

impl ThermalSpec {
    fn validate(&self) -> Result<()> {
        if self.devices.is_empty()
            || self.thermal_nodes == 0
            || ![self.t_amb, self.t0, self.vdd, self.max_rise]
                .into_iter()
                .all(positive)
        {
            return Err(error("invalid electro-thermal specification"));
        }
        validate_network(&self.r_th, self.thermal_nodes)?;
        validate_network(&self.c_th, self.thermal_nodes)?;
        for d in &self.devices {
            if d.junction >= self.thermal_nodes
                || ![d.r0, d.kp0, d.w, d.l].into_iter().all(positive)
                || !all_finite(&[d.tc1, d.tc2, d.vth0, d.tc_vth, d.vgs, d.alpha_mu, d.lambda])
                || d.alpha_mu < 0.
                || d.lambda < 0.
                || d.vgs < 0.
            {
                return Err(error("invalid power stage"));
            }
        }
        Ok(())
    }
}

// Derivatives of Id - Ir, -P and the load-current readout, respectively.
#[derive(Clone, Copy)]
struct Partial {
    kcl: f64,
    heat: f64,
    load: f64,
}

struct Bias {
    kcl: f64,
    power: f64,
    load: f64,
    dv: Partial,
    dt: Partial,
    // (axis, nominal value, fixed-state partial)
    parameters: [(Parameter, f64, Partial); 14],
}

impl ThermalSpec {
    fn bias(&self, i: usize, v: f64, rise: f64, drive: f64) -> Result<Bias> {
        use Parameter::*;
        let d = &self.devices[i];
        let temp = self.t_amb + rise;
        let delta = (self.t_amb - self.t0) + rise;
        let scale = 1. + delta * (d.tc1 + d.tc2 * delta);
        let r = d.r0 * scale;
        if !positive(temp) || !positive(self.t0 + delta) || !positive(r) {
            return Err(error("non-positive junction temperature or hot resistance"));
        }
        let drop = self.vdd - v;
        let load = drop / r;
        let load_t = -load * (d.tc1 + 2. * d.tc2 * delta) / scale;

        // MOS1 with grounded source/body, including cutoff, triode and
        // saturation. The two conducting branches agree to first order.
        let u = d.vgs * drive - (d.vth0 + d.tc_vth * delta);
        let log_ratio = detmath::log(self.t0 / temp);
        let beta = d.kp0 * detmath::exp(d.alpha_mu * log_ratio) * d.w / d.l;
        if !positive(beta) || !u.is_finite() || !(0. ..=self.vdd).contains(&v) {
            return Err(error("invalid electro-thermal bias"));
        }
        let channel = u.max(0.);
        let pinch = v.min(channel);
        let raw = beta * pinch * (channel - 0.5 * pinch);
        let modulation = 1. + d.lambda * v;
        let id = raw * modulation;
        let gm = beta * modulation * pinch;
        let gds = beta * modulation * (channel - pinch) + d.lambda * raw;
        let id_t = -d.alpha_mu * id / temp - gm * d.tc_vth;

        // Differentiate the two powers before enforcing KCL. Substituting
        // Vdd * Id off the solution would change the Newton Jacobian.
        let partial = |di: f64, dr: f64, dv: f64, ds: f64| Partial {
            kcl: di - dr,
            heat: -(v * di + id * dv + drop * dr + load * (ds - dv)),
            load: dr,
        };
        let mos = |di| partial(di, 0., 0., 0.);
        let resistor = |dr| partial(0., dr, 0., 0.);
        let dt = partial(id_t, load_t, 0., 0.);
        let dt0 = partial(d.alpha_mu * id / self.t0 + gm * d.tc_vth, -load_t, 0., 0.);
        let bias = Bias {
            kcl: id - load,
            power: v * id + drop * load,
            load,
            dv: partial(gds, -r.recip(), 1., 0.),
            dt,
            parameters: [
                (Vdd, self.vdd, partial(0., r.recip(), 0., 1.)),
                (TAmb, self.t_amb, dt),
                (T0, self.t0, dt0),
                (R0(i), d.r0, resistor(-load / d.r0)),
                (Tc1(i), d.tc1, resistor(-load * delta / scale)),
                (Tc2(i), d.tc2, resistor(-load * delta * delta / scale)),
                (Vgs(i), d.vgs, mos(gm * drive)),
                (Vth0(i), d.vth0, mos(-gm)),
                (TcVth(i), d.tc_vth, mos(-gm * delta)),
                (Kp0(i), d.kp0, mos(id / d.kp0)),
                (AlphaMu(i), d.alpha_mu, mos(id * log_ratio)),
                (W(i), d.w, mos(id / d.w)),
                (L(i), d.l, mos(-id / d.l)),
                (Lambda(i), d.lambda, mos(raw * v)),
            ],
        };
        if !all_finite(&[bias.kcl, bias.power, bias.load])
            || bias
                .parameters
                .iter()
                .map(|p| p.2)
                .chain([bias.dv, bias.dt])
                .any(|p| !all_finite(&[p.kcl, p.heat, p.load]))
        {
            return Err(error("non-finite power stage or derivative"));
        }
        Ok(bias)
    }
}

// At a gate edge, re-establish KCL at fixed temperature before the
// trapezoidal stage. Otherwise it would integrate the old gate's power.
#[derive(Clone, Copy)]
enum Rule {
    Dc,
    Hold(Option<usize>),
    Euler { left: usize, alpha: f64 },
    Tr { left: usize, alpha: f64 },
    Bdf2 { left: usize, mid: usize, alpha: f64 },
}

impl Rule {
    fn alpha(self) -> f64 {
        match self {
            Self::Dc | Self::Hold(_) => 0.,
            Self::Euler { alpha, .. } | Self::Tr { alpha, .. } | Self::Bdf2 { alpha, .. } => alpha,
        }
    }

    // T' = sum_j weight_j * (T - T_j). Use the very same weights for
    // reverse history propagation and for the C parameter contractions.
    fn history(self) -> impl Iterator<Item = (usize, f64)> {
        let w = 1. / (GAMMA * (2. - GAMMA));
        match self {
            Self::Dc | Self::Hold(_) => [None, None],
            Self::Euler { left, alpha } | Self::Tr { left, alpha } => [Some((left, alpha)), None],
            Self::Bdf2 { left, mid, alpha } => {
                [Some((left, alpha * (1. - w))), Some((mid, alpha * w))]
            }
        }
        .into_iter()
        .flatten()
    }
}

struct Stage {
    sample: Sample,
    rule: Rule,
    lu: StoredLu,
    devices: Vec<Bias>,
    flow: Vec<f64>,
    rate: Vec<f64>,
}

struct Linearization {
    residual: Vec<f64>,
    jac: Matrix,
    devices: Vec<Bias>,
    flow: Vec<f64>,
    rate: Vec<f64>,
}

impl Linearization {
    fn norm(&self) -> f64 {
        self.residual.iter().fold(0_f64, |m, f| m.max(f.abs()))
    }

    // Eliminate V only for this stability check. The thermal Schur
    // complement S is symmetric with nonpositive off-diagonals (each
    // electrical row touches just its own junction). S is positive
    // definite iff S^-1 * 1 is strictly positive. Test it using the
    // coupled factors, including C/h for an implicit transient stage.
    fn check_stability(&self, lu: &StoredLu, work: &mut [f64]) -> Result<()> {
        let n = self.devices.len();
        let mut rhs = vec![1.; self.jac.dim()];
        rhs[..n].fill(0.);
        let mut response = rhs.clone();
        lu.solve(&mut response, work);
        if response[n..].iter().any(|&v| !positive(v))
            || self.jac.backward_error(&response, &rhs) > 1e-10
        {
            return Err(error("thermal runaway or singular coupled Jacobian"));
        }
        Ok(())
    }
}

/// Converged states and factorizations for replaying several objectives.
pub struct ThermalSolution<'a> {
    spec: &'a ThermalSpec,
    tape: Vec<Stage>,
    endpoints: Vec<usize>,
}

impl ThermalSolution<'_> {
    pub fn samples(&self) -> impl ExactSizeIterator<Item = &Sample> {
        self.endpoints.iter().map(|&k| &self.tape[k].sample)
    }

    fn linearize(&self, rule: Rule, drive: &[f64], x: &[f64]) -> Result<Linearization> {
        let s = self.spec;
        let n = s.devices.len();
        let rise = &x[n..];
        if rise
            .iter()
            .any(|&t| !positive(s.t_amb + t) || t > s.max_rise)
        {
            return Err(error(
                "junction temperature out of range or thermal runaway",
            ));
        }
        let mut jac = Matrix::new(x.len());
        let mut residual = vec![0.; x.len()];
        let mut flow = vec![0.; rise.len()];
        let mut rate = vec![0.; rise.len()];
        let mut devices = Vec::with_capacity(n);
        let held = matches!(rule, Rule::Hold(_));
        for (i, d) in s.devices.iter().enumerate() {
            let j = d.junction;
            let b = s.bias(i, x[i], rise[j], drive[i])?;
            residual[i] = b.kcl;
            flow[j] -= b.power;
            jac.add(i, i, b.dv.kcl);
            jac.add(i, n + j, b.dt.kcl);
            if !held {
                jac.add(n + j, i, b.dv.heat);
                jac.add(n + j, n + j, b.dt.heat);
            }
            devices.push(b);
        }
        for &r in &s.r_th {
            r.inject(&mut flow, r.drop(rise) / r.value);
            if !held {
                r.stamp(&mut jac, n, r.value.recip());
            }
        }
        let heat = &mut residual[n..];
        if let Rule::Hold(parent) = rule {
            for j in 0..rise.len() {
                heat[j] = rise[j] - parent.map_or(0., |k| self.tape[k].sample.delta_t[j]);
                jac.add(n + j, n + j, 1.);
            }
        } else {
            heat.copy_from_slice(&flow);
            if let Rule::Tr { left, .. } = rule {
                for (f, prev) in heat.iter_mut().zip(&self.tape[left].flow) {
                    *f += prev;
                }
            }
            for (p, weight) in rule.history() {
                let previous = &self.tape[p].sample.delta_t;
                for j in 0..rise.len() {
                    rate[j] += weight * (rise[j] - previous[j]);
                }
            }
            for &c in &s.c_th {
                c.inject(heat, c.value * c.drop(&rate));
                c.stamp(&mut jac, n, rule.alpha() * c.value);
            }
        }
        if !all_finite(&residual)
            || !all_finite(&flow)
            || !all_finite(&rate)
            || (0..jac.dim()).any(|i| jac.row(i).iter().any(|(_, v)| !v.is_finite()))
        {
            return Err(error("non-finite coupled residual or Jacobian"));
        }
        Ok(Linearization {
            residual,
            jac,
            devices,
            flow,
            rate,
        })
    }

    fn advance(&mut self, time: f64, rule: Rule, drive: &[f64]) -> Result<usize> {
        let s = self.spec;
        let n = s.devices.len();
        let mut x = vec![0.; n + s.thermal_nodes];
        if let Some(last) = self.tape.last() {
            x[..n].copy_from_slice(&last.sample.v_out);
            x[n..].copy_from_slice(&last.sample.delta_t);
        } else {
            x[..n].fill(s.vdd);
        }
        let mut work = vec![0.; x.len()];
        let mut system = self.linearize(rule, drive, &x)?;
        for _ in 0..64 {
            let lu = adjoint::factor(&system.jac)?;
            let mut dx = system.residual.clone();
            lu.solve(&mut dx, &mut work);
            if !all_finite(&dx) {
                return Err(error("singular coupled Newton system"));
            }
            // A small correction alone can hide a finite heat imbalance
            // on a cold node when C/h is large. Check the residual in
            // each row against its local roundoff scale as well.
            if dx.iter().enumerate().all(|(i, v)| {
                let scale = if i < n { s.vdd } else { x[i].abs().max(1.) };
                let row_scale = system
                    .jac
                    .row(i)
                    .iter()
                    .map(|&(j, a)| (a * x[j]).abs())
                    .sum::<f64>();
                v.abs() <= 16. * f64::EPSILON * scale
                    && row_scale.is_finite()
                    && system.residual[i].abs() <= 64. * f64::EPSILON * row_scale
            }) {
                // Stiff TR-BDF2 cooling can undershoot ambient, and a gate
                // change holds that rise. linearize checks absolute temperature.
                if (matches!(rule, Rule::Dc | Rule::Euler { .. }) && x[n..].iter().any(|&t| t < 0.))
                    || system.jac.backward_error(&dx, &system.residual) > 1e-10
                {
                    return Err(error("unphysical or unresolved coupled equilibrium"));
                }
                let lu = lu.into_stored();
                system.check_stability(&lu, &mut work)?;
                let sample = Sample {
                    time,
                    delta_t: x.split_off(n),
                    v_out: x,
                    i_load: system.devices.iter().map(|b| b.load).collect(),
                    power: system.devices.iter().map(|b| b.power).collect(),
                };
                self.tape.push(Stage {
                    sample,
                    rule,
                    lu,
                    devices: system.devices,
                    flow: system.flow,
                    rate: system.rate,
                });
                return Ok(self.tape.len() - 1);
            }
            let norm = system.norm();
            let mut damping = 1.;
            loop {
                let trial: Vec<_> = x.iter().zip(&dx).map(|(x, d)| x - damping * d).collect();
                if let Ok(next) = self.linearize(rule, drive, &trial) {
                    if next.norm() < norm {
                        x = trial;
                        system = next;
                        break;
                    }
                }
                damping *= 0.5;
                if damping < 1e-10 {
                    return Err(error("coupled Newton stalled or thermal runaway"));
                }
            }
        }
        Err(error("coupled Newton iteration limit or thermal runaway"))
    }
}

impl ThermalSpec {
    fn solution(&self) -> Result<ThermalSolution<'_>> {
        self.validate()?;
        Ok(ThermalSolution {
            spec: self,
            tape: Vec::new(),
            endpoints: Vec::new(),
        })
    }

    /// Full-drive steady state. All C derivatives are identically zero.
    pub fn dc(&self) -> Result<ThermalSolution<'_>> {
        let mut sol = self.solution()?;
        let k = sol.advance(0., Rule::Dc, &vec![1.; self.devices.len()])?;
        sol.endpoints.push(k);
        Ok(sol)
    }

    /// Start at ambient. Only accepted endpoints and the cold start are
    /// eligible for a sampled peak. TR-BDF2 interior stages stay on the tape.
    pub fn transient(&self, steps: &[PulseStep], method: Method) -> Result<ThermalSolution<'_>> {
        let mut sol = self.solution()?;
        if steps.is_empty() || !matches!(method, Method::BackwardEuler | Method::TrBdf2) {
            return Err(error("expected a nonempty backward Euler or TR-BDF2 pulse"));
        }
        let mut time = 0.;
        for (i, step) in steps.iter().enumerate() {
            let end = time + step.dt;
            let drive = &step.drive;
            if !end.is_finite()
                || end <= time
                || drive.len() != self.devices.len()
                || drive.iter().any(|&v| v < 0. || !v.is_finite())
            {
                return Err(error("invalid pulse duration or gate drive"));
            }
            if i == 0 {
                let start = sol.advance(0., Rule::Hold(None), drive)?;
                sol.endpoints.push(start);
            }
            let mut left = sol.endpoints[i];
            let rule = if method == Method::TrBdf2 {
                if i > 0 && *drive != steps[i - 1].drive {
                    left = sol.advance(time, Rule::Hold(Some(left)), drive)?;
                }
                let alpha = 2. / (GAMMA * step.dt);
                let mid = sol.advance(time + GAMMA * step.dt, Rule::Tr { left, alpha }, drive)?;
                Rule::Bdf2 { left, mid, alpha }
            } else {
                Rule::Euler {
                    left,
                    alpha: step.dt.recip(),
                }
            };
            let k = sol.advance(end, rule, drive)?;
            sol.endpoints.push(k);
            time = end;
        }
        Ok(sol)
    }
}

impl ThermalSolution<'_> {
    /// Nominal values in canonical axis order, including zero DC axes.
    pub fn parameters(&self) -> BTreeMap<Parameter, f64> {
        let mut p = BTreeMap::new();
        for b in &self.tape[0].devices {
            for &(key, value, _) in &b.parameters {
                p.insert(key, value);
            }
        }
        for (i, r) in self.spec.r_th.iter().enumerate() {
            p.insert(Parameter::RTh(i), r.value);
        }
        for (i, c) in self.spec.c_th.iter().enumerate() {
            p.insert(Parameter::CTh(i), c.value);
        }
        p
    }
}

// The thermal network and its factored stages also support prescribed
// Joule loads. Those stages have no MOS rows and return the adjoints of
// the heat injections to the electrical solve.
struct ReverseTape<'a> {
    tape: &'a [Stage],
    devices: &'a [PowerStage],
    r_th: &'a [ThermalEdge],
    c_th: &'a [ThermalEdge],
}

impl ReverseTape<'_> {
    // Subtract lambda^T d(GT - P). The TR left endpoint also needs
    // this flow's state derivative in its adjoint right-hand side.
    fn pull_heat(
        &self,
        k: usize,
        lambda: &[f64],
        gradient: &mut Gradient,
        mut rhs: Option<&mut [f64]>,
    ) {
        let stage = &self.tape[k];
        let n = stage.devices.len();
        for (i, b) in stage.devices.iter().enumerate() {
            let j = self.devices[i].junction;
            for &(p, _, d) in &b.parameters {
                *gradient.entry(p).or_default() -= lambda[j] * d.heat;
            }
            if let Some(r) = &mut rhs {
                r[i] -= lambda[j] * b.dv.heat;
                r[n + j] -= lambda[j] * b.dt.heat;
            }
        }
        for (i, &r) in self.r_th.iter().enumerate() {
            let weight = r.drop(lambda) / r.value;
            *gradient.entry(Parameter::RTh(i)).or_default() +=
                weight * (r.drop(&stage.sample.delta_t) / r.value);
            if let Some(row) = &mut rhs {
                r.inject(&mut row[n..], -weight);
            }
        }
    }

    fn sweep(
        &self,
        seed: Vec<f64>,
        gradient: &mut Gradient,
        mut power_seed: impl FnMut(usize, &[f64]),
    ) -> Result<usize> {
        let dim = seed.len();
        let n = self.devices.len();
        let end = self.tape.len() - 1;
        let mut rhs = vec![vec![0.; dim]; end];
        rhs.push(seed);
        let mut work = vec![0.; dim];
        let mut solves = 0;
        for k in (0..=end).rev() {
            let stage = &self.tape[k];
            let mut lambda = rhs.pop().unwrap();
            stage.lu.solve_transpose(&mut lambda, &mut work);
            solves += 1;
            if !all_finite(&lambda) {
                return Err(error("non-finite coupled adjoint"));
            }
            for (b, &l) in stage.devices.iter().zip(&lambda) {
                for &(p, _, d) in &b.parameters {
                    *gradient.entry(p).or_default() -= l * d.kcl;
                }
            }
            let thermal = &lambda[n..];
            if let Rule::Hold(parent) = stage.rule {
                if let Some(p) = parent {
                    for (dst, l) in rhs[p][n..].iter_mut().zip(thermal) {
                        *dst += l;
                    }
                }
                continue;
            }
            power_seed(k, thermal);
            self.pull_heat(k, thermal, gradient, None);
            if let Rule::Tr { left, .. } = stage.rule {
                self.pull_heat(left, thermal, gradient, Some(&mut rhs[left]));
            }
            for (i, &c) in self.c_th.iter().enumerate() {
                let l = c.drop(thermal);
                *gradient.entry(Parameter::CTh(i)).or_default() -= l * c.drop(&stage.rate);
                for (p, weight) in stage.rule.history() {
                    c.inject(&mut rhs[p][n..], weight * c.value * l);
                }
            }
        }
        if gradient.values().any(|g| !g.is_finite()) {
            return Err(error("non-finite electro-thermal gradient"));
        }
        Ok(solves)
    }
}

impl ThermalSolution<'_> {
    // J_k^T lambda_k = g_xk - sum_{l>k} (dF_l/dx_k)^T lambda_l
    // dg/dp = g_p - sum_k lambda_k^T dF_k/dp.
    fn reverse(&self, metric: Metric, parameters: &Gradient) -> Result<(f64, Gradient, usize)> {
        let n = self.spec.devices.len();
        let dim = n + self.spec.thermal_nodes;
        let mut gradient: Gradient = parameters.keys().map(|&p| (p, 0.)).collect();
        let mut seed = vec![0.; dim];
        let (sample, axis) = match metric {
            Metric::DeltaT { sample, node } if node < self.spec.thermal_nodes => (sample, n + node),
            Metric::ILoad { sample, device } | Metric::VOut { sample, device } if device < n => {
                (sample, device)
            }
            _ => return Err(error("invalid thermal readout")),
        };
        let &end = self
            .endpoints
            .get(sample)
            .ok_or_else(|| error("invalid thermal sample"))?;
        let target = &self.tape[end];
        let value = if matches!(metric, Metric::ILoad { .. }) {
            let b = &target.devices[axis];
            seed[axis] = b.dv.load;
            seed[n + self.spec.devices[axis].junction] = b.dt.load;
            for &(p, _, d) in &b.parameters {
                *gradient.entry(p).or_default() += d.load;
            }
            b.load
        } else {
            seed[axis] = 1.;
            if axis < n {
                target.sample.v_out[axis]
            } else {
                target.sample.delta_t[axis - n]
            }
        };
        let solves = ReverseTape {
            tape: &self.tape[..=end],
            devices: &self.spec.devices,
            r_th: &self.spec.r_th,
            c_th: &self.spec.c_th,
        }
        .sweep(seed, &mut gradient, |_, _| {})?;
        Ok((value, gradient, solves))
    }

    fn sensitivity(&self, metric: Metric, parameters: &Gradient) -> Result<Sensitivity> {
        let mut active_peaks = Vec::new();
        let (value, gradient, reverse_solves) = if metric == Metric::TjPeak {
            // Compare rises before adding the common ambient. Addition
            // could otherwise round distinct contenders to the same K.
            let devices = &self.spec.devices;
            let peak = self
                .samples()
                .flat_map(|x| devices.iter().map(|d| x.delta_t[d.junction]))
                .fold(f64::NEG_INFINITY, f64::max);
            let mut solves = 0;
            for (sample, x) in self.samples().enumerate() {
                for (device, d) in devices.iter().enumerate() {
                    if x.delta_t[d.junction] == peak {
                        let m = Metric::DeltaT {
                            sample,
                            node: d.junction,
                        };
                        let (_, mut gradient, count) = self.reverse(m, parameters)?;
                        *gradient.entry(Parameter::TAmb).or_default() += 1.;
                        active_peaks.push(ActivePeak {
                            sample,
                            device,
                            gradient,
                        });
                        solves += count;
                    }
                }
            }
            let mut mean = Gradient::new();
            for a in &active_peaks {
                for (&p, &g) in &a.gradient {
                    *mean.entry(p).or_default() += g / active_peaks.len() as f64;
                }
            }
            (self.spec.t_amb + peak, mean, solves)
        } else {
            self.reverse(metric, parameters)?
        };
        let mut culprits = Vec::with_capacity(parameters.len());
        for (&p, &nominal) in parameters {
            let magnitude = active_peaks
                .iter()
                .map(|a| a.gradient[&p].abs())
                .reduce(f64::max)
                .unwrap_or_else(|| gradient[&p].abs());
            let score = nominal.abs() * magnitude;
            if !score.is_finite() || !gradient[&p].is_finite() {
                return Err(error("non-finite thermal sensitivity score"));
            }
            culprits.push((p, score));
        }
        culprits.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        Ok(Sensitivity {
            metric,
            value,
            gradient,
            active_peaks,
            culprits,
            reverse_solves,
        })
    }

    /// Independent objective sweeps may run concurrently. All contractions,
    /// peak comparisons, and returned results retain their serial order.
    pub fn sensitivities(&self, metrics: &[Metric], workers: usize) -> Result<ThermalReport> {
        if metrics.is_empty() || workers == 0 {
            return Err(error(
                "expected thermal objectives and a positive worker count",
            ));
        }
        let parameters = self.parameters();
        let mut results: Vec<_> = metrics.iter().map(|_| None).collect();
        parallel_indexed_jobs(results.iter_mut(), workers, |i, result| {
            *result = Some(self.sensitivity(metrics[i], &parameters)?);
            Ok(())
        })?;
        let sensitivities: Vec<_> = results.into_iter().flatten().collect();
        let sha256 = self.digest(&parameters, &sensitivities);
        Ok(ThermalReport {
            sensitivities,
            sha256,
        })
    }

    // Fixed little-endian binary64 values and u64 indices. The input
    // counts determine the full Parameter order used by every gradient.
    fn digest(&self, parameters: &Gradient, results: &[Sensitivity]) -> String {
        let mut bytes = b"zams.thermal-adjoint/1".to_vec();
        let index = |i: usize| (i as u64).to_le_bytes();
        let s = self.spec;
        for n in [
            s.devices.len(),
            s.thermal_nodes,
            s.r_th.len(),
            s.c_th.len(),
            self.endpoints.len(),
            results.len(),
        ] {
            bytes.extend(index(n));
        }
        let order: BTreeMap<_, _> = parameters.keys().enumerate().map(|(i, p)| (p, i)).collect();
        for v in parameters.values() {
            bytes.extend(v.to_le_bytes());
        }
        for x in self.samples() {
            bytes.extend(x.time.to_le_bytes());
            for v in x
                .v_out
                .iter()
                .chain(&x.i_load)
                .chain(&x.power)
                .chain(&x.delta_t)
            {
                bytes.extend(v.to_le_bytes());
            }
        }
        for r in results {
            let id = match r.metric {
                Metric::DeltaT { sample, node } => [0, sample, node],
                Metric::ILoad { sample, device } => [1, sample, device],
                Metric::VOut { sample, device } => [2, sample, device],
                Metric::TjPeak => [3, 0, 0],
            };
            for i in id {
                bytes.extend(index(i));
            }
            bytes.extend(r.value.to_le_bytes());
            bytes.extend(index(r.reverse_solves));
            for g in r.gradient.values() {
                bytes.extend(g.to_le_bytes());
            }
            bytes.extend(index(r.active_peaks.len()));
            for a in &r.active_peaks {
                bytes.extend(index(a.sample));
                bytes.extend(index(a.device));
                for g in a.gradient.values() {
                    bytes.extend(g.to_le_bytes());
                }
            }
            for (p, score) in &r.culprits {
                bytes.extend(index(order[p]));
                bytes.extend(score.to_le_bytes());
            }
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

/// Pullback of a wire rise to the shunt, cold wire resistance at fixed
/// current, and each signed electrical sample. The latter must be composed
/// with the electrical adjoint to include current redistribution.
pub struct JouleGradient {
    pub rise: f64,
    pub peak_time: Option<f64>,
    pub r_th: f64,
    pub r0: f64,
    pub current: Vec<f64>,
}

/// One independent wire-to-ambient branch of the EM/IR heating model.
/// With zero capacity use the steady full-window mean square. Otherwise
/// differentiate the peak over the initial DC state and backward Euler endpoints.
/// Samples are (seconds, amperes), including DC at zero.
pub fn joule_adjoint(
    samples: &[(f64, f64)],
    r0: f64,
    tcr: f64,
    r_th: f64,
    c_th: f64,
) -> Result<JouleGradient> {
    if samples.is_empty()
        || samples[0].0 != 0.
        || !positive(r0)
        || !positive(r_th)
        || !tcr.is_finite()
        || tcr < 0.
        || !c_th.is_finite()
        || c_th < 0.
        || samples
            .iter()
            .any(|&(t, i)| !t.is_finite() || !i.is_finite())
        || samples.windows(2).any(|s| s[0].0 >= s[1].0)
        || c_th > 0. && samples.len() < 2
    {
        return Err(error("invalid Joule adjoint samples or thermal parameters"));
    }
    let edge = |value| ThermalEdge {
        a: 0,
        b: None,
        value,
    };
    let duration = samples[samples.len() - 1].0;
    let transient = c_th > 0.;
    let mut tape = Vec::new();
    let mut peak = 0;
    let mut previous = 0.;
    let mut advance = |time, rule: Rule, square: f64| -> Result<()> {
        // (G + C/h - alpha_R R0 <I²>) T = R0 <I²> + C/h T_prev
        let history = c_th * rule.alpha();
        let power = square * r0;
        let mut jac = Matrix::new(1);
        let pivot = r_th.recip() + history - tcr * power;
        let rise = (power + history * previous) / pivot;
        if !positive(pivot) || !rise.is_finite() || rise < 0. {
            return Err(error("thermal runaway or non-finite Joule adjoint"));
        }
        jac.add(0, 0, pivot);
        let stage = Stage {
            sample: Sample {
                time,
                delta_t: vec![rise],
                power: vec![power * (1. + tcr * rise)],
                i_load: vec![],
                v_out: vec![],
            },
            rule,
            lu: adjoint::factor(&jac)?.into_stored(),
            devices: vec![],
            flow: vec![],
            rate: vec![rule.alpha() * (rise - previous)],
        };
        previous = rise;
        tape.push(stage);
        if rise > tape[peak].sample.delta_t[0] {
            peak = tape.len() - 1;
        }
        Ok(())
    };
    let mut mean = 0.;
    let mut tail = 0.;
    if transient {
        advance(0., Rule::Dc, samples[0].1.powi(2))?;
    }
    for (left, pair) in samples.windows(2).enumerate() {
        let [(t, a), (end, b)] = [pair[0], pair[1]];
        let dt = end - t;
        let q = 0.5 * (a * a + b * b);
        if transient {
            advance(
                end,
                Rule::Euler {
                    left,
                    alpha: dt.recip(),
                },
                q,
            )?;
        } else {
            (mean, tail) = crate::linear::two_sum(mean, (dt / duration) * q + tail);
        }
    }
    if !transient {
        if samples.len() == 1 {
            mean = samples[0].1 * samples[0].1;
        }
        advance(0., Rule::Dc, mean)?;
    }
    let mut current = vec![0.; samples.len()];
    let mut direct = 0.;
    let mut gradient = Gradient::new();
    ReverseTape {
        tape: &tape[..=peak],
        devices: &[],
        r_th: &[edge(r_th)],
        c_th: &[edge(c_th)],
    }
    .sweep(vec![1.], &mut gradient, |k, lambda| {
        let sample = &tape[k].sample;
        direct += lambda[0] * sample.power[0] / r0;
        let scale = lambda[0] * r0 * (1. + tcr * sample.delta_t[0]);
        if samples.len() == 1 || transient && k == 0 {
            // The first sample also drives the first interval's mean square.
            current[0] += 2. * scale * samples[0].1;
        } else {
            let intervals = if transient {
                k - 1..k
            } else {
                0..samples.len() - 1
            };
            for i in intervals {
                let (t, a) = samples[i];
                let (end, b) = samples[i + 1];
                let weight = if transient {
                    scale
                } else {
                    scale * ((end - t) / duration)
                };
                current[i] += weight * a;
                current[i + 1] += weight * b;
            }
        }
    })?;
    if !direct.is_finite() || !all_finite(&current) || !gradient.contains_key(&Parameter::RTh(0)) {
        return Err(error("undefined or non-finite Joule gradient"));
    }
    Ok(JouleGradient {
        rise: tape[peak].sample.delta_t[0],
        peak_time: transient.then_some(tape[peak].sample.time),
        r_th: gradient[&Parameter::RTh(0)],
        r0: direct,
        current,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use Parameter::*;

    const HOT_SAMPLE: usize = 32;

    fn network(a: f64, b: f64, mutual: f64) -> Vec<ThermalEdge> {
        vec![
            ThermalEdge {
                a: 0,
                b: None,
                value: a,
            },
            ThermalEdge {
                a: 1,
                b: None,
                value: b,
            },
            ThermalEdge {
                a: 0,
                b: Some(1),
                value: mutual,
            },
        ]
    }

    fn driver() -> ThermalSpec {
        ThermalSpec {
            vdd: 5.,
            t0: 300.15,
            t_amb: 308.15,
            thermal_nodes: 2,
            max_rise: 180.,
            r_th: network(14., 11., 6.),
            c_th: network(93e-6, 70e-6, 14e-6),
            devices: vec![
                PowerStage {
                    junction: 0,
                    r0: 3.,
                    tc1: 0.0039,
                    tc2: 1.5e-5,
                    vth0: 0.95,
                    vgs: 3.45,
                    tc_vth: -0.0025,
                    kp0: 2.2e-4,
                    w: 3e-3,
                    l: 1e-6,
                    alpha_mu: 1.6,
                    lambda: 0.055,
                },
                PowerStage {
                    junction: 1,
                    r0: 3.6,
                    tc1: 0.0031,
                    tc2: 1.2e-5,
                    vth0: 1.05,
                    vgs: 2.95,
                    tc_vth: -0.0018,
                    kp0: 1.7e-4,
                    w: 2e-3,
                    l: 1.1e-6,
                    alpha_mu: 1.35,
                    lambda: 0.06,
                },
            ],
        }
    }

    fn pulse() -> Vec<PulseStep> {
        let mut steps = Vec::new();
        for (count, dt, drive) in [
            (2, 20e-6, [0., 0.]),
            (12, 45e-6, [1., 0.85]),
            (18, 75e-6, [0.94, 1.05]),
            (5, 65e-6, [0., 0.]),
        ] {
            steps.extend(std::iter::repeat_n(
                PulseStep {
                    dt,
                    drive: drive.to_vec(),
                },
                count,
            ));
        }
        steps
    }

    fn metrics(sample: usize) -> [Metric; 4] {
        [
            Metric::DeltaT { sample, node: 0 },
            Metric::ILoad { sample, device: 0 },
            Metric::VOut { sample, device: 0 },
            Metric::TjPeak,
        ]
    }

    fn perturb(s: &mut ThermalSpec, p: Parameter, change: f64) {
        let x = match p {
            Vdd => &mut s.vdd,
            TAmb => &mut s.t_amb,
            T0 => &mut s.t0,
            RTh(i) => &mut s.r_th[i].value,
            CTh(i) => &mut s.c_th[i].value,
            R0(i) => &mut s.devices[i].r0,
            Tc1(i) => &mut s.devices[i].tc1,
            Tc2(i) => &mut s.devices[i].tc2,
            Vgs(i) => &mut s.devices[i].vgs,
            Vth0(i) => &mut s.devices[i].vth0,
            TcVth(i) => &mut s.devices[i].tc_vth,
            Kp0(i) => &mut s.devices[i].kp0,
            AlphaMu(i) => &mut s.devices[i].alpha_mu,
            W(i) => &mut s.devices[i].w,
            L(i) => &mut s.devices[i].l,
            Lambda(i) => &mut s.devices[i].lambda,
        };
        *x += change;
    }

    // Independent forward oracle. Bisect I in [0, Vdd/R], eliminate drain
    // voltages, then close the thermal feedback by fixed-point iteration.
    // No production devices, stamps, factors or iteration logic are used.
    fn electrical(s: &ThermalSpec, drive: &[f64], t: [f64; 2]) -> [(f64, f64); 2] {
        std::array::from_fn(|i| {
            let d = &s.devices[i];
            let temp = s.t_amb + t[i];
            let dt = temp - s.t0;
            let r = d.r0 * (1. + d.tc1 * dt + d.tc2 * dt.powi(2));
            let beta = d.kp0 * (s.t0 / temp).powf(d.alpha_mu) * (d.w / d.l);
            let u = (drive[i] * d.vgs - d.vth0 - d.tc_vth * dt).max(0.);
            let (mut lo, mut hi) = (0., s.vdd / r);
            for _ in 0..60 {
                let current = 0.5 * (lo + hi);
                let v = s.vdd - r * current;
                let id = beta
                    * (1. + d.lambda * v)
                    * if v < u {
                        u * v - v * v / 2.
                    } else {
                        u * u / 2.
                    };
                if current < id {
                    lo = current;
                } else {
                    hi = current;
                }
            }
            (lo, s.vdd - r * lo)
        })
    }

    fn reference(
        s: &ThermalSpec,
        steps: &[PulseStep],
        method: Option<Method>,
        sample: usize,
    ) -> [f64; 4] {
        let g = [0, 1, 2].map(|i| 1. / s.r_th[i].value);
        let c = [0, 1, 2].map(|i| s.c_th[i].value);
        let power = |t, drive: &[f64]| electrical(s, drive, t).map(|(i, _)| i * s.vdd);
        let solve = |drive: &[f64], alpha: f64, history: [f64; 2]| {
            let [a, b, m] = [0, 1, 2].map(|i| g[i] + alpha * c[i]);
            let det = a * b + m * (a + b);
            let mut t = [0.; 2];
            for _ in 0..64 {
                let p = power(t, drive);
                let [x, y] = [0, 1].map(|i| history[i] + p[i]);
                let next = [((b + m) * x + m * y) / det, ((a + m) * y + m * x) / det];
                if (0..2).all(|i| (next[i] - t[i]).abs() < 5e-14) {
                    return next;
                }
                t = next;
            }
            panic!("reference fixed point did not converge");
        };
        let read = |t: [f64; 2], drive: &[f64], peak: f64| {
            let (i, v) = electrical(s, drive, t)[0];
            [t[0], i, v, s.t_amb + peak]
        };
        let Some(method) = method else {
            let t = solve(&[1., 1.], 0., [0.; 2]);
            return read(t, &[1., 1.], t[0].max(t[1]));
        };
        let apply =
            |a: [f64; 3], t: [f64; 2]| [0, 1].map(|i| a[i] * t[i] + a[2] * (t[i] - t[1 - i]));
        let mut t = [0.; 2];
        let mut peak = 0_f64;
        let mut result = [0.; 4];
        for (k, step) in steps.iter().enumerate() {
            let drive = &step.drive;
            let q = apply(c, t);
            if method == Method::BackwardEuler {
                t = solve(drive, 1. / step.dt, q.map(|v| v / step.dt));
            } else {
                let gamma = 2. - 2_f64.sqrt();
                let a = 2. / (gamma * step.dt);
                let p = power(t, drive);
                let loss = apply(g, t);
                let mid = solve(drive, a, [0, 1].map(|i| a * q[i] + p[i] - loss[i]));
                let qm = apply(c, mid);
                // Differentiate the interpolating quadratic at the
                // endpoint, with knots at 0, gamma*dt and dt.
                let h = (1. - gamma) * step.dt;
                let b = (1. - gamma) / (gamma * step.dt);
                t = solve(
                    drive,
                    (2. - gamma) / h,
                    [0, 1].map(|i| qm[i] / (gamma * h) - b * q[i]),
                );
            }
            peak = peak.max(t[0]).max(t[1]);
            if k + 1 == sample {
                result = read(t, drive, peak);
            }
        }
        result[3] = s.t_amb + peak;
        result
    }

    fn relative(got: f64, expected: f64) -> f64 {
        if got == expected {
            0.
        } else {
            (got - expected).abs() / expected.abs()
        }
    }

    fn certify(
        s: &ThermalSpec,
        steps: &[PulseStep],
        method: Option<Method>,
    ) -> Result<ThermalReport> {
        let (solution, sample, solves) = match method {
            None => (s.dc()?, 0, 1),
            Some(m) => (
                s.transient(steps, m)?,
                HOT_SAMPLE,
                if m == Method::TrBdf2 { 67 } else { 33 },
            ),
        };
        let report = solution.sensitivities(&metrics(sample), 4)?;
        for r in &report.sensitivities {
            assert_eq!(r.reverse_solves, solves);
        }
        let peak = &report.sensitivities[3].active_peaks;
        assert_eq!(peak.len(), 1);
        assert_eq!((peak[0].sample, peak[0].device), (sample, 0));
        check_central_fd(&solution, steps, method, sample, &report);
        Ok(report)
    }

    fn check_central_fd(
        solution: &ThermalSolution<'_>,
        steps: &[PulseStep],
        method: Option<Method>,
        sample: usize,
        report: &ThermalReport,
    ) {
        let s = solution.spec;
        let params = solution.parameters();
        assert_eq!(params.len(), 31);
        let values = reference(s, steps, method, sample);
        for (i, r) in report.sensitivities.iter().enumerate() {
            assert_eq!(r.metric, metrics(sample)[i]);
            let expected = values[i];
            assert!(
                relative(r.value, expected) < 1e-12,
                "{:?} {} vs {expected}",
                r.metric,
                r.value
            );
            assert_eq!(r.gradient.len(), params.len());
        }
        for fraction in [5e-5, 2.5e-5] {
            let mut worst = 0_f64;
            for (&p, &x) in &params {
                let h = x.abs() * fraction;
                let [plus, minus] = [h, -h].map(|delta| {
                    let mut trial = s.clone();
                    perturb(&mut trial, p, delta);
                    reference(&trial, steps, method, sample)
                });
                for (i, r) in report.sensitivities.iter().enumerate() {
                    let fd = (plus[i] - minus[i]) / (2. * h);
                    let g = r.gradient[&p];
                    let err = relative(g, fd);
                    assert!(
                        err <= 1e-6,
                        "{method:?} {:?} {p:?} h={h:e}: {g:e} vs {fd:e}, relative {err:e}",
                        r.metric
                    );
                    worst = worst.max(err);
                }
            }
            let count = report.sensitivities.len();
            let solves = report.sensitivities[0].reverse_solves;
            println!("{method:?} at h/p={fraction:e}, 31 axes x {count} metrics, max relative error {worst:e}, {solves} transpose solves/metric");
        }
    }

    #[test]
    fn mutually_heated_driver_two_step_central_fd() -> Result<()> {
        let s = driver();
        let steps = pulse();
        let dc = certify(&s, &steps, None)?;
        assert!(dc.sensitivities[0].value > 40.);
        for m in [Method::BackwardEuler, Method::TrBdf2] {
            let pulse = certify(&s, &steps, Some(m))?;
            assert!(pulse.sensitivities[0].value < dc.sensitivities[0].value);
        }
        Ok(())
    }

    #[test]
    fn stiff_tr_bdf2_cooldown_two_step_central_fd() -> Result<()> {
        let mut s = driver();
        // Each thermal RC pair has a time constant near 3 ms.
        s.c_th = network(220e-6, 270e-6, 500e-6);
        let steps = [1., 0.].map(|gate| PulseStep {
            dt: 0.1,
            drive: vec![gate; 2],
        });
        let method = Method::TrBdf2;
        let sol = s.transient(&steps, method)?;
        let metric = Metric::DeltaT { sample: 2, node: 0 };
        let report = sol.sensitivities(&[metric], 1)?;
        let rise = report.sensitivities[0].value;
        assert!(rise < 0. && s.t_amb + rise > 0.);
        println!("TR-BDF2 cooldown endpoint rise {rise} K");
        check_central_fd(&sol, &steps, Some(method), 2, &report);
        Ok(())
    }

    #[test]
    fn frozen_temperature_ablation() -> Result<()> {
        let s = driver();
        let mut sol = s.dc()?;
        let metric = Metric::ILoad {
            sample: 0,
            device: 0,
        };
        let full = sol.sensitivities(&[metric], 1)?;
        let hot = &sol.tape[0].sample;
        let x: Vec<_> = hot.v_out.iter().chain(&hot.delta_t).copied().collect();
        let system = sol.linearize(Rule::Dc, &[1., 1.], &x)?;
        assert_ne!(system.jac.get(0, 2), 0.);
        assert_ne!(system.jac.get(2, 0), 0.);
        // At the same hot bias, replace heat balance by dT = 0. Keep
        // electrical partials and the direct load-current terms intact.
        let frozen = sol.linearize(Rule::Hold(None), &[1., 1.], &x)?;
        sol.tape[0].rule = Rule::Hold(None);
        sol.tape[0].lu = adjoint::factor(&frozen.jac)?.into_stored();
        let ablated = sol.sensitivities(&[metric], 1)?;
        let g = &full.sensitivities[0].gradient;
        let cold = &ablated.sensitivities[0].gradient;
        // The second MOS can affect the first output only through heat.
        assert!(g[&W(1)].abs() > 1.);
        assert_eq!(cold[&W(1)], 0.);
        assert_eq!(relative(cold[&W(1)], g[&W(1)]), 1.);
        let own = relative(cold[&W(0)], g[&W(0)]);
        assert!(own > 0.1);
        println!("frozen_temperature_ablation relative current errors: own width {own:e}, neighbor width 1");
        Ok(())
    }

    #[test]
    fn reverse_solve_count_is_independent_of_parameter_count() -> Result<()> {
        let s = driver();
        let steps = pulse();
        // Split each edge into parallel elements with independent values.
        let mut expanded = s.clone();
        expanded.r_th.clear();
        expanded.c_th.clear();
        for _ in 0..16 {
            expanded.r_th.extend(s.r_th.iter().map(|&r| ThermalEdge {
                value: 16. * r.value,
                ..r
            }));
            expanded.c_th.extend(s.c_th.iter().map(|&c| ThermalEdge {
                value: c.value / 16.,
                ..c
            }));
        }
        let check = |a: ThermalSolution<'_>, b: ThermalSolution<'_>, sample| -> Result<()> {
            assert_eq!((a.parameters().len(), b.parameters().len()), (31, 121));
            let small = a.sensitivities(&metrics(sample), 1)?;
            let large = b.sensitivities(&metrics(sample), 1)?;
            for (x, y) in small.sensitivities.iter().zip(&large.sensitivities) {
                assert_eq!(x.reverse_solves, y.reverse_solves);
                assert!(relative(y.value, x.value) < 1e-12);
                assert!(relative(256. * y.gradient[&RTh(45)], x.gradient[&RTh(0)]) < 1e-11);
                assert!(relative(y.gradient[&CTh(45)], x.gradient[&CTh(0)]) < 1e-11);
            }
            Ok(())
        };
        check(s.dc()?, expanded.dc()?, 0)?;
        for m in [Method::BackwardEuler, Method::TrBdf2] {
            check(
                s.transient(&steps, m)?,
                expanded.transient(&steps, m)?,
                HOT_SAMPLE,
            )?;
        }
        Ok(())
    }

    fn tied_driver() -> ThermalSpec {
        let d = PowerStage {
            junction: 0,
            r0: 1.,
            tc1: 0.,
            tc2: 0.,
            vgs: 4.,
            vth0: 2.,
            tc_vth: 0.,
            alpha_mu: 0.,
            kp0: 0.5,
            w: 1e-6,
            l: 1e-6,
            lambda: 0.,
        };
        ThermalSpec {
            devices: vec![d.clone(), PowerStage { junction: 1, ..d }],
            vdd: 4.,
            t0: 300.,
            t_amb: 300.,
            thermal_nodes: 2,
            max_rise: 100.,
            r_th: network(2., 2., 4.),
            c_th: (0..2)
                .map(|a| ThermalEdge {
                    a,
                    b: None,
                    value: 1.5 / 1024.,
                })
                .collect(),
        }
    }

    fn deterministic(
        spec: &ThermalSpec,
        steps: &[PulseStep],
        method: Option<Method>,
        sample: usize,
    ) -> Result<ThermalReport> {
        let run = |workers| -> Result<_> {
            let sol = match method {
                Some(m) => spec.transient(steps, m)?,
                None => spec.dc()?,
            };
            let temperatures: Vec<_> = sol
                .samples()
                .flat_map(|x| &x.delta_t)
                .map(|t| t.to_bits())
                .collect();
            let report = sol.sensitivities(&metrics(sample), workers)?;
            Ok((temperatures, report))
        };
        let (one, serial) = run(1)?;
        let (four, parallel) = run(4)?;
        assert_eq!(one, four);
        assert_eq!(serial, parallel);
        let bits = |report: &ThermalReport| {
            let mut values = Vec::new();
            for r in &report.sensitivities {
                values.push(r.value.to_bits());
                values.extend(r.gradient.values().map(|x| x.to_bits()));
                values.extend(r.culprits.iter().map(|(_, x)| x.to_bits()));
                for peak in &r.active_peaks {
                    values.extend(peak.gradient.values().map(|x| x.to_bits()));
                }
            }
            values
        };
        assert_eq!(bits(&serial), bits(&parallel));
        assert_eq!(serial.sha256.len(), 64);
        println!("{method:?} 1T == 4T SHA-256 {}", serial.sha256);
        Ok(serial)
    }

    #[test]
    fn d1_and_clarke_multi_device_multi_sample_peak() -> Result<()> {
        deterministic(&driver(), &[], None, 0)?;
        for m in [Method::TrBdf2, Method::BackwardEuler] {
            deterministic(&driver(), &pulse(), Some(m), HOT_SAMPLE)?;
        }
        let s = tied_driver();
        // 4 W heats both junctions by 2 K in one BE step. At 1 W
        // they stay at exactly 2 K for a second sample, then cool.
        let steps = [1., 0.75, 0.].map(|gate| PulseStep {
            dt: 1. / 1024.,
            drive: vec![gate; 2],
        });
        let report = deterministic(&s, &steps, Some(Method::BackwardEuler), 2)?;
        let r = &report.sensitivities[3];
        assert_eq!(r.value, 302.);
        let active = &r.active_peaks;
        assert_eq!(
            active
                .iter()
                .map(|a| (a.sample, a.device))
                .collect::<Vec<_>>(),
            [(1, 0), (1, 1), (2, 0), (2, 1)]
        );
        assert_eq!(r.gradient[&TAmb], 1.);
        for (p, g) in &r.gradient {
            let mean = active.iter().map(|a| a.gradient[p]).sum::<f64>() / 4.;
            assert_eq!(*g, mean);
        }
        let p = Vgs(0);
        let slopes: Vec<_> = active.iter().map(|a| a.gradient[&p]).collect();
        let lo = slopes.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = slopes.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(lo < hi);
        // Right and left derivatives of the maximum select opposite
        // extremes of the bundle, even across a tie in time.
        for (sign, expected) in [(1., hi), (-1., lo)] {
            let mut trial = s.clone();
            let h = sign * 1e-6;
            perturb(&mut trial, p, h);
            let sol = trial.transient(&steps, Method::BackwardEuler)?;
            let peak = sol
                .samples()
                .flat_map(|x| &x.delta_t)
                .copied()
                .fold(0., f64::max);
            assert!(relative((peak - 2.) / h, expected) < 1e-6);
        }
        Ok(())
    }

    #[test]
    fn fail_closed_invalid_domains_runaway_and_singular_jacobian() -> Result<()> {
        let nominal = driver().dc()?.parameters();
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            for axis in [
                RTh(0),
                RTh(2),
                CTh(0),
                CTh(2),
                TAmb,
                T0,
                R0(1),
                W(0),
                L(0),
                Vdd,
            ] {
                let mut s = driver();
                perturb(&mut s, axis, bad - nominal[&axis]);
                assert!(s.dc().is_err(), "{axis:?} accepted {bad}");
                assert!(s.transient(&pulse(), Method::TrBdf2).is_err());
            }
        }
        let mut s = driver();
        assert!(s.bias(0, 1., -s.t_amb, 1.).is_err());
        assert!(s.bias(0, 1., -s.t_amb - 1., 1.).is_err());
        s.devices[0].tc1 = -1.;
        assert!(s.dc().is_err());
        let mut s = driver();
        s.r_th.drain(..2);
        assert!(s.transient(&pulse(), Method::BackwardEuler).is_err());
        let mut s = driver();
        s.c_th[0].b = Some(0);
        assert!(s.dc().is_err());
        let mut s = driver();
        s.devices[0].junction = 2;
        assert!(s.dc().is_err());
        let s = driver();
        assert!(s.transient(&[], Method::BackwardEuler).is_err());
        assert!(s.transient(&pulse(), Method::Trapezoidal).is_err());
        for step in [
            PulseStep {
                dt: 1e-6,
                drive: vec![1.],
            },
            PulseStep {
                dt: 0.,
                drive: vec![1., 1.],
            },
            PulseStep {
                dt: 1e-6,
                drive: vec![f64::NAN, 1.],
            },
        ] {
            assert!(s.transient(&[step], Method::TrBdf2).is_err());
        }
        let sol = s.dc()?;
        assert!(sol.sensitivities(&metrics(1), 1).is_err());
        assert!(sol.sensitivities(&metrics(0), 0).is_err());

        // One channel at 4 V. At the Newton starting point V = Vdd,
        // J = [[1/2, 1/4], [-1, -1/2]] is exactly singular.
        let mut s = tied_driver();
        s.thermal_nodes = 1;
        s.devices.truncate(1);
        s.r_th.truncate(1);
        s.c_th.truncate(1);
        s.devices[0].r0 = 2.;
        s.devices[0].tc_vth = -0.25;
        assert!(s.dc().is_err());

        // Exact unstable root at (3 V, 8 K). Positive feedback is
        // 0.75 W/K while the path to ambient removes only 0.5 W/K.
        s.devices[0].r0 = 1.;
        s.devices[0].vth0 = 3.5;
        s.devices[0].tc_vth = -0.1875;
        let sol = s.solution()?;
        let root = sol.linearize(Rule::Dc, &[1.], &[3., 8.])?;
        assert_eq!(root.norm(), 0.);
        let lu = adjoint::factor(&root.jac)?.into_stored();
        assert!(root.check_stability(&lu, &mut [0.; 2]).is_err());

        // Strong positive feedback, no equilibrium within the allowed rise.
        s.devices[0].vth0 = 2.;
        s.max_rise = 6.;
        assert!(s.dc().is_err());
        let on = PulseStep {
            dt: 0.01,
            drive: vec![1.],
        };
        assert!(s.transient(&[on], Method::BackwardEuler).is_err());
        Ok(())
    }

    #[test]
    fn cauer_and_foster_ladders_with_a_passive_package_node() -> Result<()> {
        let mut s = tied_driver();
        s.devices.truncate(1);
        // 4 W source at node 0, through the case (1) to ambient.
        s.r_th.remove(0);
        let dc = s.dc()?.sensitivities(&[Metric::TjPeak], 1)?;
        let peak = &dc.sensitivities[0];
        assert_eq!(peak.value, 300. + 4. * (2. + 4.));
        for i in 0..2 {
            assert!(relative(peak.gradient[&RTh(i)], 4.) < 1e-14);
            assert_eq!(peak.gradient[&CTh(i)], 0.);
        }

        // Move each capacitor across its resistor. For one BE step
        // the two effective thermal resistances simply add in series.
        let dt = 1. / 1024.;
        s.c_th = s
            .r_th
            .iter()
            .map(|&edge| ThermalEdge { value: dt, ..edge })
            .collect();
        let step = PulseStep {
            dt,
            drive: vec![1.],
        };
        let sol = s.transient(&[step], Method::BackwardEuler)?;
        let report = sol.sensitivities(&[Metric::TjPeak], 1)?;
        let peak = &report.sensitivities[0];
        let mut rise = 0.;
        for (i, r) in s.r_th.iter().enumerate() {
            let z = (r.value.recip() + 1.).recip();
            rise += 4. * z;
            assert!(relative(peak.gradient[&RTh(i)], 4. * (z / r.value).powi(2)) < 1e-13);
            assert!(relative(peak.gradient[&CTh(i)], -4. * z * z / dt) < 1e-13);
        }
        assert!(relative(peak.value - s.t_amb, rise) < 1e-13);
        Ok(())
    }
}
