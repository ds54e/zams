//! Discrete adjoints through SPICE UIC and clamped DC startup.
//!
//! The forward pass is an ordinary fresh [Simulator] run. The reverse pass
//! holds the accepted grid and method choices fixed. It uses the actual
//! outgoing bias of the first dense step, which can differ from the DC
//! solution even when both have exactly the same stored charge.
//!
//! The smooth domain here is built-in RLC, independent sources, MOS1
//! (charge-based, without Meyer rate histories) and junction diodes.
//! Projection equations must determine the requested voltage response.
//! Switching, noise, hidden state and changes to the DAE are unsupported.

use super::{sens::Device, ChargeLaw};
use crate::adjoint::{factor, step_linearize, Measurement, Midpoint, PencilLu};
pub use crate::adjoint::{TransientObjective, TransientParameter};
use crate::checkpoint_sens::MosPartial;
use crate::linear::{all_finite, constrained_solution, parallel, Matrix};
use crate::{
    error, voltage, Circuit, Config, DcMismatchDerivative, DenseStep, LocalStamp, Method, Node,
    Result, Simulator, GAMMA, GROUND,
};
use std::collections::BTreeMap;
use std::sync::Arc;
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};

/// Value and absolute derivatives in request order and physical units.
#[derive(Debug)]
pub struct StartupSensitivity {
    pub value: f64,
    pub gradients: Vec<DcMismatchDerivative>,
    pub forward_steps: usize,
    /// Number of implicit transient stages differentiated, excluding startup.
    pub reverse_stages: usize,
    /// Identical to [Simulator::trajectory_digest] for the uninstrumented run.
    pub trajectory_digest: Option<u64>,
}

/// Differentiate a terminal voltage. See [objective_sensitivity] for axes.
pub fn transient_sensitivity(
    circuit: Circuit,
    config: Config,
    stop: f64,
    output: Node,
    params: &[TransientParameter],
) -> Result<StartupSensitivity> {
    objective_sensitivity(
        circuit,
        config,
        stop,
        TransientObjective::Terminal(output),
        params,
    )
}

/// Start at time zero with the supplied transient configuration. UIC skips
/// DC. Otherwise at least one independent SPICE voltage clamp is required.
/// All measurements use the released trajectory, including samples at 0+.
///
/// Use [TransientParameter::Primitive] with flattened names such as
/// `R1`, `C1`, `L1`, `M1.w`, `M1.l`, `M1.vto`, `M1.kp`, `D1.is` and
/// `.ic V(out)`. MOS model axes belong to one temperature-adjusted instance.
/// Under UIC, `C1.ic` addresses an explicit branch voltage override and
/// `L1.ic` the initial winding current (default zero). Node ICs then seed
/// charge instead of replacing DC rows. Independent columns run on
/// `config.osdi_workers` workers and share one reverse sweep.
pub fn objective_sensitivity(
    circuit: Circuit,
    config: Config,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
) -> Result<StartupSensitivity> {
    if !stop.is_finite() || stop <= 0. || config.osdi_workers == 0 {
        return Err(error(
            "startup adjoint requires a positive finite stop and worker count",
        ));
    }
    circuit.check_checkpointed_adjoint()?;
    if config.tral.is_some() || config.white_noise_seed.is_some() {
        return Err(error("startup adjoint does not support TRAL or noise"));
    }
    let core = &circuit.core;
    if !config.uic && core.ic_nodes.is_empty() {
        return Err(error("startup adjoint requires UIC or .ic voltage clamps"));
    }
    if !core.layouts.is_empty()
        || circuit.has_meyer_gates()
        || core.devices.len() != core.mos1_group.len() + core.diode_charge_count + core.mutual_count
        || core.controlled_sources != 0
        || core.has_behavioral_sources
        || !core.smooth.is_empty()
        || !core.shorts.is_empty()
        || !core.flux_loops.is_empty()
        || !core.dc_chords.is_empty()
        || core.has_negative_capacitance
        || !circuit.drivers.is_empty()
        || !circuit.norton_ports().is_empty()
        || !circuit.transitions.is_empty()
        || circuit.typed_guards().next().is_some()
    {
        return Err(error("unsupported device or constraint in startup adjoint"));
    }
    if circuit.initial_source_jump() || circuit.before_source_jump(0., stop).is_some() {
        return Err(error("startup adjoint does not support source jumps"));
    }
    let n = core.init.len();
    let mut measurement = Measurement::new(objective, 0., stop, n)?;
    let branch = |node: Node| node != GROUND && circuit.source_branch(node.0);
    use TransientObjective::*;
    if match objective {
        Terminal(node)
        | Sample { node, .. }
        | Integral { node, .. }
        | Average { node, .. }
        | Crossing { node, .. } => branch(node),
        Differential { p, n } => branch(p) || branch(n),
    } {
        return Err(error("startup objectives require voltage nodes"));
    }
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    let c = sim.circuit.clone();
    if !sim.config.uic && c.dc_clamps().len() != c.core.ic_nodes.len() {
        return Err(error(
            "redundant .ic clamp is not an independent startup axis",
        ));
    }
    let axes = params
        .iter()
        .map(|p| Axis::bind(&c, sim.config.uic, p))
        .collect::<Result<Vec<_>>>()?;
    let dc = (!sim.config.uic).then(|| sim.x.clone());
    let mut steps = Vec::new();
    while sim.time < stop {
        let prior = sim.previous_charge_sample().map(|s| s.time);
        let incoming = sim.x.clone();
        let (step, events) = sim.step(stop)?;
        if !events.is_empty()
            || !sim.circuit.same_devices(&c)
            || sim.circuit.floating_jump.is_some()
            || sim.circuit.active_spans().is_some()
            || sim.x != step.last
            || ((step.start > 0. || sim.config.uic) && step.first != incoming)
            || !step.end.is_finite()
            || step.end <= step.start
        {
            return Err(error(
                "unsupported event or projection during startup transient",
            ));
        }
        measurement.observe_step(&sim, &step, prior)?;
        steps.push(step);
    }
    let value = measurement.value()?;
    let forward_steps = steps.len();
    let (mut samples, mut rhs) = reverse(&c, &measurement, steps)?;
    let reverse_stages = samples.len() - 1;
    let seed = startup(&c, dc, &mut samples[0], &mut rhs)?;
    let mut gradients = vec![DcMismatchDerivative::default(); axes.len()];
    parallel(&mut gradients, sim.config.osdi_workers, 1, |i, out| {
        *out = axes[i].contract(&c, &seed, &rhs, &samples)?;
        if !out.nominal.is_finite() || !out.derivative.is_finite() {
            return Err(error("non-finite startup derivative"));
        }
        Ok(())
    })?;
    Ok(StartupSensitivity {
        value,
        gradients,
        forward_steps,
        reverse_stages,
        trajectory_digest: sim.trajectory_digest(),
    })
}

// At a saved bias w holds the accumulated coefficients of (dF,dQ).
// Applying the state Jacobians just before the solve lets a Gear parent
// receive both of its contributions without saving any LU factors.
struct Bias {
    t: f64,
    x: Arc<[f64]>,
    w: Vec<(f64, f64)>,
}

impl Bias {
    fn new(t: f64, x: Arc<[f64]>) -> Self {
        Self {
            t,
            w: vec![(0., 0.); x.len()],
            x,
        }
    }

    fn history(&mut self, lambda: &[f64], charge: f64, flow: bool) {
        for ((f, q), &l) in self.w.iter_mut().zip(lambda) {
            if flow {
                *f -= l;
            }
            *q += charge * l;
        }
    }

    fn pullback(&self, f: &Matrix, q: &Matrix, rhs: &mut [f64]) {
        for (i, &(wf, wq)) in self.w.iter().enumerate() {
            for &(j, g) in f.row(i) {
                rhs[j] += wf * g;
            }
            for &(j, c) in q.row(i) {
                rhs[j] += wq * c;
            }
        }
    }

    fn charge_weight(&self, p: Node, n: Node) -> f64 {
        let weight = |node: Node| if node == GROUND { 0. } else { self.w[node.0].1 };
        weight(p) - weight(n)
    }
}

struct Sweep<'a> {
    c: &'a Circuit,
    lu: PencilLu,
    work: Vec<f64>,
    rhs: Vec<f64>,
}

impl Sweep<'_> {
    // R = F + alpha Q - history. Solve R_x^T lambda = dJ/dx and
    // retain -lambda^T R_p at the stage for the shared parameter sweep.
    fn solve(&mut self, bias: &mut Bias, alpha: f64) -> Result<()> {
        let (f, q) = self.c.transient_jacobians(bias.t, &bias.x)?;
        bias.pullback(&f, &q, &mut self.rhs);
        self.lu
            .factor(&f, &q, alpha)?
            .solve_transpose(&mut self.rhs, &mut self.work);
        if !all_finite(&self.rhs) {
            return Err(error("non-finite transient adjoint"));
        }
        bias.history(&self.rhs, -alpha, true);
        Ok(())
    }
}

fn reverse(
    c: &Circuit,
    objective: &Measurement,
    steps: Vec<DenseStep>,
) -> Result<(Vec<Bias>, Vec<f64>)> {
    let n = c.core.init.len();
    let mut sweep = Sweep {
        c,
        lu: PencilLu::new(),
        work: vec![0.; n],
        rhs: vec![0.; n],
    };
    let mut samples = vec![Bias::new(0., steps[0].first.clone())];
    samples.extend(steps.iter().map(|s| Bias::new(s.end, s.last.clone())));
    let mut next = None;
    for (i, step) in steps.into_iter().enumerate().rev() {
        let h = step.end - step.start;
        let (alpha, back) = match step.method {
            Method::BackwardEuler => (1. / h, 0.),
            Method::SpiceTrap | Method::Trapezoidal => (2. / h, 0.),
            Method::TrBdf2 => (2. / (GAMMA * h), 0.),
            Method::Gear2 if i > 0 => {
                crate::integrate::gear_coefficients(h, step.start - samples[i - 1].t)
            }
            Method::Gear2 => return Err(error("missing startup Gear history")),
        };
        sweep.rhs.fill(0.);
        objective.seed(Some(step.start), step.end, next, &mut sweep.rhs);
        next = Some(step.end);
        sweep.solve(&mut samples[i + 1], alpha)?;
        let interior = objective.stage_seed(step.start);
        if step.method == Method::TrBdf2 {
            let weight = 1. / (GAMMA * (2. - GAMMA));
            let mut middle = Bias::new(step.start + GAMMA * h, step.stage.into());
            samples[i].history(&sweep.rhs, alpha * (1. - weight), false);
            middle.history(&sweep.rhs, alpha * weight, false);
            sweep.rhs.fill(0.);
            if let Some((node, value, _)) = interior {
                sweep.rhs[node.0] = value;
            }
            sweep.solve(&mut middle, alpha)?;
            samples[i].history(&sweep.rhs, alpha, true);
            samples.push(middle);
        } else {
            if step.method == Method::Gear2 {
                samples[i - 1].history(&sweep.rhs, -back, false);
            }
            let trap = matches!(step.method, Method::Trapezoidal | Method::SpiceTrap);
            if step.method == Method::SpiceTrap {
                // SpiceTrap explicitly clears the previous algebraic residual.
                for (row, l) in sweep.rhs.iter_mut().enumerate() {
                    if !c.trap_storage(row) {
                        *l = 0.;
                    }
                }
            }
            samples[i].history(&sweep.rhs, alpha + back, trap);
            // Only a crossing can depend on an auxiliary half step.
            if let Some((node, value, Midpoint::Half { alpha, flow })) = interior {
                let mut half = Bias::new(step.start + 0.5 * h, step.stage.into());
                sweep.rhs.fill(0.);
                sweep.rhs[node.0] = value;
                sweep.solve(&mut half, alpha)?;
                samples[i].history(&sweep.rhs, alpha, flow != 0.);
                samples.push(half);
            }
        }
    }
    sweep.rhs.fill(0.);
    objective.seed(None, 0., next, &mut sweep.rhs);
    Ok((samples, sweep.rhs))
}

// At a jump P consists of Q_x on independent storage rows and F_x
// elsewhere. The latter include summed KCL on floating capacitor groups.
fn projection_multipliers(c: &Circuit, p: &Matrix, rhs: &mut [f64]) -> Result<()> {
    let sources = c.uic_sources()?;
    let n = rhs.len();
    if sources.released.is_empty() {
        factor(p)?.solve_transpose(rhs, &mut vec![0.; n]);
        return Ok(());
    }

    // An ideal voltage source can transfer impulse charge. Omit a grounded
    // component's released rows and give a floating component just one
    // multiplier for total charge. The remaining projection is rectangular:
    // finite source currents may need outgoing rates, but voltage objectives
    // do not. Require a consistent transpose with unique multipliers.
    let mut columns = 0;
    let mut column = vec![None; n];
    for (i, slot) in column.iter_mut().enumerate() {
        if !sources.released[i] {
            *slot = Some(columns);
            columns += 1;
        }
    }
    for group in sources.supernodes {
        for i in group {
            column[i] = Some(columns);
        }
        columns += 1;
    }
    let mut equations: Vec<_> = rhs.iter().map(|&v| (BTreeMap::new(), v, 0.)).collect();
    for (i, &slot) in column.iter().enumerate() {
        if let Some(k) = slot {
            for &(j, a) in p.row(i) {
                *equations[j].0.entry(k).or_default() += a;
            }
        }
    }
    let mu = constrained_solution(equations, columns, 0..columns, true)?;
    for (r, slot) in rhs.iter_mut().zip(column) {
        *r = slot.map_or(0., |k| mu[k]);
    }
    Ok(())
}

struct Startup {
    charge: Bias,
    dc: Option<Bias>,
}

// Pull back the released state to the declared seed or the *selected*
// clamped operating point. On return rhs holds the IC sensitivities.
fn startup(
    c: &Circuit,
    dc: Option<Arc<[f64]>>,
    post: &mut Bias,
    rhs: &mut [f64],
) -> Result<Startup> {
    let mut pre = Bias::new(0., dc.clone().unwrap_or_else(|| c.core.init.clone().into()));
    if dc.is_some() {
        // The integrator uses Q(DC) directly, including Gear's older sample,
        // but the outgoing flow and dense interpolant use the released x.
        for (old, new) in pre.w.iter_mut().zip(&mut post.w) {
            old.1 = std::mem::take(&mut new.1);
        }
    }
    let (f, q) = c.transient_jacobians(0., &post.x)?;
    post.pullback(&f, &q, rhs);
    if dc.is_none() || c.has_algebraic_constraints() {
        let (p, storage) = c.jump_linearization(0., &post.x)?;
        projection_multipliers(c, &p, rhs)?;
        // -mu^T dF_plus on algebraic rows, and
        // mu^T (dQ_minus - dQ_plus) on continuity rows.
        for group in &c.core.groups {
            for &i in &group[1..] {
                post.w[i].0 -= rhs[group[0]];
            }
        }
        for i in storage {
            post.w[i].1 -= rhs[i];
            pre.w[i].1 += rhs[i];
            rhs[i] = 0.;
        }
        for (w, &l) in post.w.iter_mut().zip(rhs.iter()) {
            w.0 -= l;
        }
        rhs.fill(0.);
    }
    let (f, q) = c.transient_jacobians(0., &pre.x)?;
    pre.pullback(&f, &q, rhs);
    let dc = if let Some(x) = dc {
        // Zams replaces each clamped KCL by x_i - v_ic = 0. Its
        // multiplier is dJ/dv_ic, with no conductance scale. Suppress
        // the replaced physical row only in the DC parameter sample.
        let (f, q) = c.jacobians(0., &x)?;
        let clamps = c.dc_clamps();
        step_linearize(&f, &q, 0., clamps)?.solve_transpose(rhs, &mut vec![0.; x.len()]);
        let mut op = Bias::new(0., x);
        for (w, &l) in op.w.iter_mut().zip(rhs.iter()) {
            w.0 = -l;
        }
        for node in clamps {
            op.w[node.0].0 = 0.;
        }
        Some(op)
    } else {
        // Each override substitutes C * v_ic for this branch alone.
        // Remove its original C * (x_p - x_n) from the seed Jacobian.
        for ic in c.capacitor_ics() {
            let ChargeLaw::Linear(cap) = ic.law else {
                return Err(error("tabulated capacitor IC is not differentiable here"));
            };
            let delta = cap * pre.charge_weight(ic.p, ic.n);
            super::inject(rhs, ic.p, -delta);
            super::inject(rhs, ic.n, delta);
        }
        None
    };
    if !all_finite(rhs) {
        return Err(error("non-finite initial-state adjoint"));
    }
    Ok(Startup { charge: pre, dc })
}

enum Axis<'a> {
    Initial(Node),
    CapacitorIc(&'a crate::CapacitorIc, f64),
    Capacitor(Node, Node, f64, Option<f64>),
    Mos([Node; 4], Box<MosPartial>),
    Primitive(&'a TransientParameter),
}

impl<'a> Axis<'a> {
    fn bind(c: &'a Circuit, uic: bool, param: &'a TransientParameter) -> Result<Self> {
        let TransientParameter::Primitive(name) = param else {
            return Err(error("startup adjoint requires a built-in parameter"));
        };
        let unknown = || error(format!("unknown or unsupported startup parameter {name}"));
        let key = name.to_ascii_lowercase();
        if let Some(node) = key.strip_prefix(".ic v(").and_then(|s| s.strip_suffix(')')) {
            let node = c.probe_node(node).ok_or_else(unknown)?;
            if !c.dc_clamps().contains(&node) {
                return Err(unknown());
            }
            return Ok(Self::Initial(node));
        }
        let (base, suffix) = key.rsplit_once('.').unwrap_or(("", ""));
        let mut matches = c.core.sens_devices.iter().filter(|(id, d)| {
            let target = match d {
                Device::Resistor(..) => key.as_str(),
                Device::Capacitor(_) | Device::Inductor(_) if suffix == "ic" => base,
                Device::Capacitor(_) | Device::Inductor(_) => key.as_str(),
                Device::Mos1(..) | Device::Diode { .. } => base,
                _ => return false,
            };
            id.eq_ignore_ascii_case(target)
        });
        let (id, device) = matches.next().ok_or_else(unknown)?;
        if matches.next().is_some() {
            return Err(error(format!("ambiguous startup parameter {name}")));
        }
        match device {
            Device::Inductor(i) if suffix == "ic" && uic => {
                Ok(Self::Initial(c.core.inductors[*i].2))
            }
            Device::Inductor(_) if suffix == "ic" => Err(unknown()),
            Device::Capacitor(i) => {
                let (p, n, cap) = c.core.capacitors[*i];
                let ic = c
                    .capacitor_ics()
                    .iter()
                    .find(|ic| uic && id.eq_ignore_ascii_case(&ic.name));
                if suffix == "ic" {
                    Ok(Self::CapacitorIc(ic.ok_or_else(unknown)?, cap))
                } else {
                    Ok(Self::Capacitor(p, n, cap, ic.map(|ic| ic.volts)))
                }
            }
            Device::Mos1(mos, None, _) if matches!(suffix, "w" | "l" | "vto" | "kp") => {
                let partial =
                    MosPartial::new(mos, None, suffix, mos.multiplier).ok_or_else(unknown)?;
                Ok(Self::Mos(mos.terminals, Box::new(partial)))
            }
            Device::Resistor(..) | Device::Inductor(_) => Ok(Self::Primitive(param)),
            Device::Diode { .. } if suffix == "is" => Ok(Self::Primitive(param)),
            _ => Err(unknown()),
        }
    }

    fn contract(
        &self,
        c: &Circuit,
        seed: &Startup,
        initial: &[f64],
        stages: &[Bias],
    ) -> Result<DcMismatchDerivative> {
        let pre = &seed.charge;
        let samples = seed
            .dc
            .iter()
            .map(|b| (b, ANALYSIS_DC | ANALYSIS_STATIC))
            .chain(
                std::iter::once(pre)
                    .chain(stages)
                    .map(|b| (b, ANALYSIS_TRAN)),
            );
        let (nominal, derivative) = match self {
            Self::Initial(node) => (c.core.init[node.0], initial[node.0]),
            Self::CapacitorIc(ic, cap) => (ic.volts, cap * pre.charge_weight(ic.p, ic.n)),
            Self::Capacitor(p, n, cap, ic) => {
                // In the seed partial dQ/dC is the override voltage, even
                // when other branches between these nodes have different ICs.
                let v = |b: &Bias| voltage(&b.x, *p) - voltage(&b.x, *n);
                let mut d = ic.unwrap_or_else(|| v(pre)) * pre.charge_weight(*p, *n);
                for b in stages {
                    d += v(b) * b.charge_weight(*p, *n);
                }
                (*cap, d)
            }
            Self::Mos(nodes, partial) => {
                let mut stamp = LocalStamp::default();
                let mut d = 0.;
                for (b, flags) in samples {
                    partial.evaluate(b.t, &b.x, flags, &mut stamp);
                    for (i, &node) in nodes.iter().enumerate() {
                        if node != GROUND {
                            let (f, q) = b.w[node.0];
                            d += f * stamp.f[i] + q * stamp.q[i];
                        }
                    }
                }
                (partial.nominal, d)
            }
            Self::Primitive(param) => {
                return c.transient_derivative(
                    param,
                    samples.map(|(b, flags)| (b.t, b.x.as_ref(), flags, b.w.as_slice())),
                );
            }
        };
        Ok(DcMismatchDerivative {
            nominal,
            derivative,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, parse_spice_str};

    const METHODS: [Method; 5] = [
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::Gear2,
        Method::TrBdf2,
    ];

    fn setup(cards: &str, method: Method, workers: usize) -> Result<(Circuit, Config, f64)> {
        let text = format!("* startup\n.options reltol=1e-10 vntol=1e-12 abstol=1e-16\n{cards}");
        let deck = parse_spice_str(&text, None)?;
        let (step, stop) = deck.tran.unwrap();
        // Keep the five stencils on the same prescribed mesh, including
        // a short final interval to exercise Gear's nonuniform weights.
        let config = Config {
            adaptive: false,
            initial_step: step,
            osdi_workers: workers,
            method,
            ..deck.transient_config()?
        };
        let c = parse_netlist(text.split_once(".tran").unwrap().0)?;
        Ok((c, config, stop))
    }

    // Independent oracle. Re-parse and re-initialize both sides, including
    // the DC branch selection, the charge override and the jump. No tape,
    // perturbed residual stamps or reuse of the nominal operating point.
    fn forward(cards: &str, method: Method) -> Result<Simulator> {
        let (c, config, stop) = setup(cards, method, 1)?;
        let mut sim = Simulator::new(c, config, vec![], true)?;
        while sim.time < stop {
            let first = sim.time == 0.;
            let step = sim.step(stop)?.0;
            let restart = first && matches!(method, Method::Gear2 | Method::SpiceTrap);
            assert_eq!(
                step.method,
                if restart {
                    Method::BackwardEuler
                } else {
                    method
                }
            );
        }
        Ok(sim)
    }

    fn output(sim: &Simulator) -> f64 {
        sim.voltage(sim.circuit.node("out").unwrap())
    }

    fn relative(d: f64, reference: f64) -> f64 {
        (d - reference).abs() / reference.abs()
    }

    fn certify<const N: usize>(
        name: &str,
        axes: [(&str, f64); N],
        cards: fn([f64; N]) -> String,
        check: impl Fn(&str, Method, [f64; N]) -> Result<()>,
    ) -> Result<()> {
        let center = axes.map(|(_, p)| p);
        let text = cards(center);
        let params = axes.map(|(label, _)| TransientParameter::Primitive(label.into()));
        for method in METHODS {
            let run = |workers| {
                let (c, config, stop) = setup(&text, method, workers)?;
                let out = c.node("out").unwrap();
                transient_sensitivity(c, config, stop, out, &params)
            };
            let plain = forward(&text, method)?;
            let one = run(1)?;
            let four = run(4)?;
            assert!(plain.trajectory_digest().is_some());
            for result in [&one, &four] {
                assert_eq!(output(&plain).to_bits(), result.value.to_bits());
                assert_eq!(plain.trajectory_digest(), result.trajectory_digest);
                assert_eq!(plain.stats.accepted, result.forward_steps as u64);
                assert!(result.forward_steps > 2);
                assert_eq!(
                    result.reverse_stages,
                    result.forward_steps * if method == Method::TrBdf2 { 2 } else { 1 }
                );
                assert_eq!(result.gradients.len(), N);
            }
            let mut reference = [0.; N];
            let mut worst = [0_f64; 2];
            for (i, &(label, nominal)) in axes.iter().enumerate() {
                let g = one.gradients[i];
                let other = four.gradients[i];
                assert_eq!(g.nominal.to_bits(), other.nominal.to_bits());
                assert_eq!(g.derivative.to_bits(), other.derivative.to_bits());
                assert!(relative(g.nominal, nominal) < 1e-13, "{label}: {g:?}");
                let mut fd = [0.; 2];
                for (j, scale) in [4e-5, 2e-5].into_iter().enumerate() {
                    let h = nominal.abs() * scale;
                    let shifted = |offset| {
                        let mut p = center;
                        p[i] += offset;
                        forward(&cards(p), method).map(|s| output(&s))
                    };
                    fd[j] = (shifted(h)? - shifted(-h)?) / (2. * h);
                    let err = relative(g.derivative, fd[j]);
                    assert!(
                        err <= 1e-6,
                        "{name} {method:?} {label} adj={:.12e} fd={:.12e} h={h:e} rel={err:e}",
                        g.derivative,
                        fd[j]
                    );
                    worst[j] = worst[j].max(err);
                }
                assert!(
                    relative(fd[0], fd[1]) <= 1e-6,
                    "unstable oracle for {label} {fd:?}"
                );
                reference[i] = fd[1];
            }
            println!("{name} {method:?} {N} axes, max relative error h={:.3e}, h/2={:.3e}, 1T=4T, forward 0 ULP", worst[0], worst[1]);
            check(&text, method, reference)?;
        }
        Ok(())
    }

    #[test]
    fn impulse_charge_and_oriented_ic() -> Result<()> {
        let cases = [
            // Qout = 3p * 0.3 - 2p * 0.25. Only the source plate is
            // released. The override is oriented from the rail to out.
            (
                "V1 ref 0 1
              .model plate c(cap=2p)
              C1 ref out plate ic=0.25
              C2 out 0 3p
              R1 out 0 1k
              .ic v(out)=0.3
              .tran 100p 200p uic",
                0.48,
                "C1.ic",
                -0.4,
                0.6,
            ),
            // V1 fixes Vout - Vref. Its impulse cannot change the total
            // 1p * Vout + 2p * Vref = 0.45p of this floating supernode.
            (
                "V1 out ref 0.3
              C1 out 0 1p
              C2 ref 0 2p
              R1 out 0 1k
              .ic v(out)=0.45
              .tran 100p 200p uic",
                0.35,
                "C1",
                0.1 / 3e-12,
                1. / 3.,
            ),
        ];
        for (text, value, axis, derivative, node) in cases {
            let (c, config, stop) = setup(text, Method::TrBdf2, 1)?;
            let objective = TransientObjective::Sample {
                node: c.node("out").unwrap(),
                time: 0.,
            };
            let params = [axis, ".ic V(out)"].map(|s| TransientParameter::Primitive(s.into()));
            let result = objective_sensitivity(c, config, stop, objective, &params)?;
            assert!(relative(result.value, value) < 1e-12);
            assert!(relative(result.gradients[0].derivative, derivative) < 1e-12);
            assert!(relative(result.gradients[1].derivative, node) < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn clamped_storage_row_is_replaced_only_at_dc() -> Result<()> {
        let (c, config, stop) = setup(
            "R1 out 0 1k\nC1 out 0 1p\n.ic V(out)=0.75\n.tran 100p 100p",
            Method::BackwardEuler,
            1,
        )?;
        let out = c.node("out").unwrap();
        let params = ["R1", ".ic V(out)"].map(|s| TransientParameter::Primitive(s.into()));
        let result = transient_sensitivity(c, config, stop, out, &params)?;
        // One BE step gives v_ic / (1 + h/(R*C)).
        assert!(relative(result.value, 0.75 / 1.1) < 1e-12);
        assert!(relative(result.gradients[0].derivative, 0.075 / 1210.) < 1e-12);
        assert!(relative(result.gradients[1].derivative, 1. / 1.1) < 1e-12);
        Ok(())
    }

    #[test]
    fn smooth_crossing_on_the_accepted_adaptive_grid() -> Result<()> {
        let circuit =
            |ic: f64| parse_netlist(&format!("R1 out 0 1k\nC1 out 0 1p\n.ic V(out)={ic:e}"));
        let threshold = 0.48;
        let stop = 1e-9;
        for method in METHODS {
            let config = Config {
                uic: true,
                method,
                max_step: 100e-12,
                rtol: 1e-3,
                ..Config::default()
            };
            let c = circuit(0.75)?;
            let out = c.node("out").unwrap();
            let crossing = TransientObjective::Crossing {
                node: out,
                threshold,
                direction: crate::adjoint::CrossingDirection::Falling,
            };
            let params = [TransientParameter::Primitive(".ic V(out)".into())];
            let result = objective_sensitivity(c.clone(), config.clone(), stop, crossing, &params)?;
            let mut plain = Simulator::new(c, config.clone(), vec![], true)?;
            let mut grid = Vec::new();
            while plain.time < stop {
                let step = plain.step(stop)?.0;
                grid.push((step.end, step.method));
            }
            assert_eq!(plain.trajectory_digest(), result.trajectory_digest);
            // Hold the adaptively selected stencils fixed. Find the root
            // independently by bisecting the simulator's dense output.
            let time = |ic| -> Result<f64> {
                let mut sim = Simulator::new(circuit(ic)?, config.clone(), vec![], true)?;
                for &(end, stencil) in &grid {
                    let step = sim.frozen_adjoint_step(end, stencil)?;
                    if step.last[out.0] <= threshold {
                        let (mut lo, mut hi) = (0., 1.);
                        for _ in 0..55 {
                            let mid = 0.5 * (lo + hi);
                            if step.node_at(out, mid) > threshold {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        return Ok(step.time_at(hi));
                    }
                }
                Err(error("missing RC crossing"))
            };
            assert!(relative(result.value, time(0.75)?) < 1e-12);
            for h in [1e-5, 5e-6] {
                let fd = (time(0.75 + h)? - time(0.75 - h)?) / (2. * h);
                assert!(
                    relative(result.gradients[0].derivative, fd) < 1e-6,
                    "{method:?} {result:?} {fd:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn rejects_unsupported_modes_and_grazing() -> Result<()> {
        let (mut c, mut config, stop) = setup(
            "R1 out 0 1k\nC1 out 0 1p\n.ic V(out)=0\n.tran 50p 1n uic",
            Method::Trapezoidal,
            1,
        )?;
        let out = c.node("out").unwrap();
        let params = [TransientParameter::Primitive(".ic V(out)".into())];
        let crossing = TransientObjective::Crossing {
            node: out,
            threshold: 0.,
            direction: crate::adjoint::CrossingDirection::Either,
        };
        let err =
            objective_sensitivity(c.clone(), config.clone(), stop, crossing, &params).unwrap_err();
        assert!(err.to_string().contains("grazing"), "{err}");
        for s in ["L1.ic", "C1.ic", ".ic V(missing)", "R1.ic"] {
            let unknown = [TransientParameter::Primitive(s.into())];
            assert!(transient_sensitivity(c.clone(), config.clone(), stop, out, &unknown).is_err());
        }
        config.tral = Some(Default::default());
        let err = transient_sensitivity(c.clone(), config.clone(), stop, out, &params).unwrap_err();
        assert!(err.to_string().contains("TRAL"));
        config.tral = None;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: config.max_step,
        }));
        let err = transient_sensitivity(c, config, stop, out, &params).unwrap_err();
        assert!(err.to_string().contains("--preset mx"));
        Ok(())
    }

    #[test]
    fn mos1_diode_uic() -> Result<()> {
        // The parallel load and nonlinear diode retain their node IC.
        // Overwriting the whole node with C1.ic would lose both derivatives.
        certify(
            "MOS1 + diode UIC",
            [
                ("Rbias", 1850.),
                ("C1", 1.6e-12),
                ("M1.w", 6e-6),
                ("M1.l", 1e-6),
                ("M1.vto", 0.36),
                ("M1.kp", 185e-6),
                ("D1.is", 2e-10),
                ("C1.ic", 0.2),
                (".ic V(out)", 0.12),
            ],
            |[r, c, w, l, vt, kp, is, ic, node]| {
                format!(
                    "Vs vdd 0 1.15
             Vg gate 0 0.79
             Rbias vdd out {r:e}
             .model cbias c(cap={c:e})
             C1 out 0 cbias ic={ic:e}
             Cload out 0 0.45p
             M1 out gate 0 0 nm w={w:e} l={l:e}
             .model nm nmos(level=1 vto={vt:e} kp={kp:e} lambda=0.05 cox=0.003 cgdo=0.1n)
             D1 out 0 junction
             .model junction d(is={is:e} n=1.05 cjo=0.09p vj=0.8 m=0.4 tt=8p)
             .ic V(out)={node:e}
             .tran 50p 1.73n uic"
                )
            },
            |_, _, _| Ok(()),
        )
    }

    #[test]
    fn inductor_ic_rlc() -> Result<()> {
        certify(
            "RLC UIC",
            [
                ("L1", 120e-9),
                ("C1", 16e-12),
                ("R1", 38.),
                ("L1.ic", 2.5e-3),
            ],
            |[l, c, r, ic]| {
                format!(
                    "V1 vdd 0 0.9
             R1 vdd tap {r:e}
             L1 tap out {l:e} ic={ic:e}
             C1 out 0 {c:e}
             .ic V(out)=0.13
             .tran 40p 1.37n uic"
                )
            },
            |_, _, _| Ok(()),
        )
    }

    #[test]
    fn cross_coupled_latch_clamp_release() -> Result<()> {
        certify(
            "clamped latch",
            [
                ("R1", 5100.),
                ("C1", 0.7e-12),
                ("M1.w", 10e-6),
                ("M1.vto", 0.36),
                ("M2.kp", 200e-6),
                (".ic V(kick)", 0.62),
            ],
            |[r, c, w, vt, kp, kick]| {
                format!(
                    "Vs vdd 0 1.1
             R1 vdd out {r:e}
             R2 vdd other 5k
             C1 out 0 {c:e}
             C2 other 0 0.98p
             Rlink out kick 8k
             M1 out other 0 0 left w={w:e} l=1u
             M2 other kick 0 0 right w=8u l=1u
             .model left nmos(level=1 vto={vt:e} kp=180u lambda=0.04)
             .model right nmos(level=1 vto=0.36 kp={kp:e} lambda=0.04)
             .ic V(kick)={kick:e}
             .tran 35p 1.03n"
                )
            },
            |text, method, oracle| {
                // Deliberately omit both startup maps and seed the released
                // gate directly. It has no storage, but the clamped DC solve
                // has charged BOTH latch capacitors as a function of its bias.
                let (c, config, stop) = setup(text, method, 1)?;
                let out = c.node("out").unwrap();
                let kick = c.node("kick").unwrap();
                let mut sim = Simulator::new(c, config, vec![], true)?;
                let clamped = sim.voltage(kick);
                let mut steps = Vec::new();
                while sim.time < stop {
                    steps.push(sim.step(stop)?.0);
                }
                assert!((steps[0].first[kick.0] - clamped).abs() > 0.05);
                let m = Measurement::new(TransientObjective::Terminal(out), 0., stop, sim.x.len())?;
                let (samples, mut rhs) = reverse(&sim.circuit, &m, steps)?;
                let (f, q) = sim.circuit.transient_jacobians(0., &samples[0].x)?;
                samples[0].pullback(&f, &q, &mut rhs);
                let naive = rhs[kick.0];
                let err = relative(naive, oracle[5]);
                println!("{method:?} dV/d.ic without startup={naive:.6}, FD={:.6}, relative error={err:.3}", oracle[5]);
                assert!(oracle[5].abs() > 0.5 && err > 0.9);
                Ok(())
            },
        )
    }
}
