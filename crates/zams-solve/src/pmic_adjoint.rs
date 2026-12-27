//! Windowed converter measurements on the accepted transient mesh.
//!
//! The forward path is an ordinary [Simulator::step] loop. The reverse path
//! holds that mesh and the source breakpoints fixed. It factors each implicit
//! stage once for input power, load power, mean voltage, ripple and optional winding loss.
//! Efficiency is a quotient of the two averages. The number of reverse solves
//! is independent of the number of requested parameters and tied extrema.
//! Storage scales with the recorded states. Device contractions and output
//! storage still scale with the number of parameters.

use crate::adjoint::{
    check_adjoint_start, Measurement, PencilLu, TransientObjective, TransientParameter,
};
use crate::checkpoint_sens::MosPartial;
use crate::linear::{all_finite, parallel, Matrix};
use crate::{
    compensated_sum, error, voltage, Circuit, LocalStamp, Method, Node, Result, Simulator,
    XfSource, GAMMA, GROUND,
};
use std::sync::Arc;
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};

/// Absolute times in seconds and case-insensitive flattened element names.
/// Output voltage is measured across the load in its netlist orientation.
#[derive(Clone, Copy, Debug)]
pub struct PmicWindow<'a> {
    pub input: &'a str,
    pub load: &'a str,
    /// Optional (inductor, series resistance) for mean I(L)² R_dcr.
    pub winding: Option<(&'a str, &'a str)>,
    pub t_start: f64,
    pub t_end: f64,
    /// Absolute tolerance in volts for the reported active sets.
    pub tie_tol: f64,
}

/// Mean powers in watts, dimensionless efficiency, ripple in volts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PmicMetrics {
    pub p_in: f64,
    pub p_out: f64,
    pub eta: f64,
    /// Signed mean load voltage, using the same clipped window as power.
    pub v_out: f64,
    pub v_ripple_pp: f64,
    pub p_dcr: Option<f64>,
}

/// Active endpoint times in seconds. At an exact tie the Clarke bundle is
/// the convex hull of all peak-minus-trough pairs. Listing the two supports
/// separately avoids forming their Cartesian product.
#[derive(Clone, Debug, PartialEq)]
pub enum RippleExtrema {
    Unique { peak: f64, trough: f64 },
    TieBundle { peaks: Vec<f64>, troughs: Vec<f64> },
}

#[derive(Clone, Debug, PartialEq)]
pub struct PmicGradient {
    pub parameter: String,
    pub nominal: f64,
    pub d_p_in: f64,
    pub d_p_out: f64,
    pub d_eta: f64,
    pub d_v_out: f64,
    /// Uniform Clarke representative over the exact maxima and minima.
    /// Near ties are reported without biasing this derivative.
    pub d_v_ripple_pp: f64,
    pub d_p_dcr: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EfficiencyCulprit {
    pub parameter_index: usize,
    /// Signed p dη/dp, i.e. dη/d ln |p| for nonzero p.
    pub d_eta_d_ln_p: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PmicReport {
    pub metrics: PmicMetrics,
    pub ripple: RippleExtrema,
    /// Absolute derivatives in request order.
    pub gradients: Vec<PmicGradient>,
    /// Decreasing absolute log sensitivity, then increasing request index.
    pub ranking: Vec<EfficiencyCulprit>,
    pub forward_steps: usize,
    /// Shared factorizations, including the initial DC solve.
    pub reverse_stages: usize,
}

#[derive(Clone, Copy)]
struct Port(Node, Node);

impl Port {
    fn read(self, x: &[f64]) -> f64 {
        voltage(x, self.0) - voltage(x, self.1)
    }

    fn seed(self, rhs: &mut [f64], value: f64) {
        let Self(p, n) = self;
        if p != GROUND {
            rhs[p.0] += value;
        }
        if n != GROUND {
            rhs[n.0] -= value;
        }
    }

    // Only called on a verified independent voltage source or winding.
    // Read the signed incidence from its KVL equation, including floating rails.
    fn kvl(g: &Matrix, branch: Node) -> Result<Self> {
        let mut port = Self(GROUND, GROUND);
        for &(i, v) in g.row(branch.0) {
            match v {
                1. if port.0 == GROUND => port.0 = Node(i),
                -1. if port.1 == GROUND => port.1 = Node(i),
                0. => (),
                _ => return Err(error("unsupported converter branch equation")),
            }
        }
        if port.0 == port.1 {
            return Err(error("missing converter branch terminals"));
        }
        Ok(port)
    }
}

struct Resistor {
    pins: Port,
    resistance: f64,
}

impl Resistor {
    fn bind(c: &Circuit, name: &str, n: usize) -> Result<Self> {
        // This iterator exposes the named resistor's two assembled rows.
        // Only ordinary two-terminal conductances have voltage rows here.
        let (_, (p, q, _)) = c
            .named_resistor_noise()
            .find(|(label, _)| label.eq_ignore_ascii_case(name))
            .ok_or_else(|| error(format!("unknown converter resistor {name}")))?;
        if c.residual_row(p) == c.residual_row(q)
            || [p, q].iter().any(|r| *r != GROUND && c.source_branch(r.0))
        {
            return Err(error(format!("unsupported converter resistor {name}")));
        }
        // A scaled SPICE card can have R_eff != R_card. On a unit test
        // voltage, -R_card dG/dR_card gives the assembled conductance.
        let node = if c.residual_row(p) == GROUND { q } else { p };
        let mut x = vec![0.; n];
        let mut w = vec![(0., 0.); n];
        x[node.0] = 1.;
        w[c.residual_row(node).0] = (1., 0.);
        let param = TransientParameter::Primitive(name.to_owned());
        let d =
            c.transient_derivative(&param, std::iter::once((0., &x[..], ANALYSIS_TRAN, &w[..])))?;
        let resistance = (-d.nominal * d.derivative).recip();
        if !(d.nominal > 0. && resistance.is_finite() && resistance > 0.) {
            return Err(error(format!("invalid converter resistance {name}")));
        }
        Ok(Self {
            pins: Port(p, q),
            resistance,
        })
    }
}

struct Ports {
    supply: Node,
    input: Port,
    load: Resistor,
    winding: Option<(Node, f64)>,
}

impl Ports {
    fn bind(c: &Circuit, spec: PmicWindow<'_>, (dc, q): &(Matrix, Matrix)) -> Result<Self> {
        if !matches!(c.xf_source(spec.input)?, XfSource::Voltage(_)) {
            return Err(error(
                "converter input must be an independent voltage source",
            ));
        }
        let supply = c
            .branch(spec.input)
            .ok_or_else(|| error("missing supply current"))?;
        let input = Port::kvl(dc, supply)?;
        let load = Resistor::bind(c, spec.load, dc.dim())?;
        let winding = if let Some((name, dcr)) = spec.winding {
            let branch = c
                .branch(name)
                .filter(|&b| c.inductor_branches().any(|l| l == b))
                .ok_or_else(|| error(format!("unknown converter inductor {name}")))?;
            let Port(a, b) = Port::kvl(dc, branch)?;
            let r = Resistor::bind(c, dcr, dc.dim())?;
            // The common KCL must be an unbranched series connection.
            // A shunt at the output is not the winding's copper resistance.
            let mut shared = [a, b]
                .into_iter()
                .filter(|&p| p != GROUND && [r.pins.0, r.pins.1].contains(&p));
            let joint = shared
                .next()
                .ok_or_else(|| error("disconnected winding resistance"))?;
            if shared.next().is_some()
                || spec.load.eq_ignore_ascii_case(dcr)
                || q.row(joint.0).iter().any(|&(_, v)| v != 0.)
                || dc
                    .row(joint.0)
                    .iter()
                    .any(|&(i, v)| v != 0. && ![branch, r.pins.0, r.pins.1].contains(&Node(i)))
            {
                return Err(error("expected a series winding resistance"));
            }
            Some((branch, r.resistance))
        } else {
            None
        };
        Ok(Self {
            supply,
            input,
            load,
            winding,
        })
    }
}

// One entry per implicit stage. History gives the coefficients of F and Q
// of the previous stage and, for BDF, the Q of one earlier endpoint.
#[derive(Default)]
struct Stencil {
    alpha: f64,
    flow: f64,
    charge: f64,
    older: Option<(usize, f64)>,
}

struct Stage {
    time: f64,
    x: Arc<[f64]>,
    stencil: Stencil,
    average: f64,
    ripple: f64,
}

impl Stage {
    fn new(time: f64, x: Arc<[f64]>, stencil: Stencil) -> Self {
        Self {
            time,
            x,
            stencil,
            average: 0.,
            ripple: 0.,
        }
    }
}

struct Tape {
    stages: Vec<Stage>,
    endpoints: Vec<usize>,
}

impl Tape {
    fn record(sim: &mut Simulator, stop: f64) -> Result<Self> {
        let mut stages = vec![Stage::new(sim.time, sim.x.clone(), Stencil::default())];
        let mut endpoints = vec![0];
        while sim.time < stop {
            let (step, events) = sim.step(stop)?;
            let h = step.end - step.start;
            let left = stages.len() - 1;
            if !h.is_finite()
                || h <= 0.
                || !events.is_empty()
                || !Arc::ptr_eq(&stages[left].x, &step.first)
                || !Arc::ptr_eq(&sim.x, &step.last)
                || sim
                    .circuit
                    .before_source_jump(step.start, step.end)
                    .is_some()
            {
                return Err(error("unsupported converter event or projected step"));
            }
            let trap = |alpha| Stencil {
                alpha,
                flow: -1.,
                charge: alpha,
                older: None,
            };
            let stencil = match step.method {
                Method::TrBdf2 => {
                    let alpha = 2. / (GAMMA * h);
                    let weight = 1. / (GAMMA * (2. - GAMMA));
                    stages.push(Stage::new(
                        step.start + GAMMA * h,
                        step.stage.into(),
                        trap(alpha),
                    ));
                    Stencil {
                        alpha,
                        flow: 0.,
                        charge: alpha * weight,
                        older: Some((left, alpha * (1. - weight))),
                    }
                }
                Method::Gear2 => {
                    let older = endpoints
                        .iter()
                        .rev()
                        .nth(1)
                        .copied()
                        .ok_or_else(|| error("missing converter Gear history"))?;
                    let (alpha, back) =
                        crate::integrate::gear_coefficients(h, step.start - stages[older].time);
                    Stencil {
                        alpha,
                        flow: 0.,
                        charge: alpha + back,
                        older: Some((older, -back)),
                    }
                }
                Method::BackwardEuler => Stencil {
                    alpha: 1. / h,
                    charge: 1. / h,
                    ..Default::default()
                },
                Method::Trapezoidal | Method::SpiceTrap => trap(2. / h),
            };
            endpoints.push(stages.len());
            stages.push(Stage::new(step.end, step.last, stencil));
        }
        Ok(Self { stages, endpoints })
    }

    fn measure(
        &mut self,
        spec: PmicWindow<'_>,
        ports: &Ports,
    ) -> Result<(PmicMetrics, RippleExtrema)> {
        let Self { stages, endpoints } = self;
        let output = ports.load.pins;
        let node = if output.0 == GROUND {
            output.1
        } else {
            output.0
        };
        let n = stages[0].x.len();
        // Reuse the solver's clipped linear basis. Apply it to instantaneous
        // power, so the nonlinearity precedes interpolation and averaging.
        let average = Measurement::new(
            TransientObjective::Average {
                node,
                t1: spec.t_start,
                t2: spec.t_end,
            },
            stages[0].time,
            stages.last().unwrap().time,
            n,
        )?;
        let mut scratch = vec![0.; n];
        let mut prev = None;
        let mut inside = Vec::new();
        let (mut high, mut low) = (f64::NEG_INFINITY, f64::INFINITY);
        for (i, &k) in endpoints.iter().enumerate() {
            let t = stages[k].time;
            let next = endpoints.get(i + 1).map(|&j| stages[j].time);
            average.seed(prev, t, next, &mut scratch);
            stages[k].average = scratch[node.0];
            prev = Some(t);
            if (spec.t_start..=spec.t_end).contains(&t) {
                let v = output.read(&stages[k].x);
                high = high.max(v);
                low = low.min(v);
                inside.push((k, v));
            }
        }
        if inside.is_empty() || !(high - low).is_finite() {
            return Err(error("no finite converter ripple samples in window"));
        }
        let mut active = |target: f64, sign: f64| {
            let count = inside.iter().filter(|&&(_, v)| v == target).count();
            let mut times = Vec::new();
            for &(k, v) in &inside {
                if (target - v).abs() <= spec.tie_tol {
                    times.push(stages[k].time);
                }
                if target == v {
                    stages[k].ripple += sign / count as f64;
                }
            }
            times
        };
        let peaks = active(high, 1.);
        let troughs = active(low, -1.);
        let ripple = match (&peaks[..], &troughs[..]) {
            (&[peak], &[trough]) => RippleExtrema::Unique { peak, trough },
            _ => RippleExtrema::TieBundle { peaks, troughs },
        };
        let mean = |value: &dyn Fn(&[f64]) -> f64| {
            compensated_sum(
                endpoints
                    .iter()
                    .map(|&k| &stages[k])
                    .filter(|s| s.average != 0.)
                    .map(|s| s.average * value(&s.x)),
            )
        };
        let p_in = mean(&|x| -ports.input.read(x) * x[ports.supply.0]);
        if !(p_in.is_finite() && p_in > 0.) {
            return Err(error("converter input power must be positive and finite"));
        }
        let p_out = mean(&|x| output.read(x).powi(2) / ports.load.resistance);
        let eta = p_out / p_in;
        let v_out = mean(&|x| output.read(x));
        let p_dcr = ports.winding.map(|(b, r)| mean(&|x| x[b.0].powi(2) * r));
        if !all_finite(&[p_out, eta, v_out]) || p_dcr.is_some_and(|p| !p.is_finite()) {
            return Err(error("non-finite converter measurement"));
        }
        Ok((
            PmicMetrics {
                p_in,
                p_out,
                eta,
                v_out,
                v_ripple_pp: high - low,
                p_dcr,
            },
            ripple,
        ))
    }
}

const INPUT: usize = 0;
const OUTPUT: usize = 1;
const RIPPLE: usize = 2;
const VOLTAGE: usize = 3;
const COPPER: usize = 4;

impl Ports {
    fn seed(&self, stage: &Stage, lane: usize, rhs: &mut [f64]) {
        let w = stage.average;
        let x = &stage.x;
        match lane {
            INPUT => {
                self.input.seed(rhs, -w * x[self.supply.0]);
                rhs[self.supply.0] -= w * self.input.read(x);
            }
            OUTPUT => self
                .load
                .pins
                .seed(rhs, 2. * w * self.load.pins.read(x) / self.load.resistance),
            RIPPLE => self.load.pins.seed(rhs, stage.ripple),
            VOLTAGE => self.load.pins.seed(rhs, w),
            COPPER => {
                if let Some((b, r)) = self.winding {
                    rhs[b.0] += 2. * w * r * x[b.0];
                }
            }
            _ => unreachable!(),
        }
    }
}

// One (flow, charge) cotangent per MNA row. Children contribute to these
// weights before the local transpose solve. Afterwards they multiply the
// physical device partials at fixed bias, including charge history.
type Weights = Vec<(f64, f64)>;

impl Tape {
    fn reverse(&self, c: &Circuit, ports: &Ports, dc: &(Matrix, Matrix)) -> Result<Vec<Weights>> {
        let n = dc.0.dim();
        let lanes = COPPER + usize::from(ports.winding.is_some());
        // Row block zero is the DC residual. Block one holds the transient
        // history at the same state, possibly with different device laws.
        let mut weights = vec![vec![(0., 0.); n * (self.stages.len() + 1)]; lanes];
        let mut lu = PencilLu::new();
        let mut rhs = vec![0.; n];
        let mut work = vec![0.; n];
        for (k, stage) in self.stages.iter().enumerate().rev() {
            let Stencil {
                alpha,
                flow,
                charge,
                older,
            } = stage.stencil;
            let (g, q) = c.transient_jacobians(stage.time, &stage.x)?;
            let factor = if k == 0 {
                lu.factor(&dc.0, &dc.1, 0.)?
            } else {
                lu.factor(&g, &q, alpha)?
            };
            for (lane, row) in weights.iter_mut().enumerate() {
                let (prior, current) = row.split_at_mut((k + 1) * n);
                rhs.fill(0.);
                ports.seed(stage, lane, &mut rhs);
                for (i, &(wf, wq)) in current[..n].iter().enumerate() {
                    for &(j, v) in g.row(i) {
                        rhs[j] += v * wf;
                    }
                    for &(j, v) in q.row(i) {
                        rhs[j] += v * wq;
                    }
                }
                factor.solve_transpose(&mut rhs, &mut work);
                if !all_finite(&rhs) {
                    return Err(error("non-finite converter adjoint"));
                }
                for (i, &lambda) in rhs.iter().enumerate() {
                    if k == 0 {
                        prior[i].0 = -lambda;
                        continue;
                    }
                    current[i].0 -= lambda;
                    current[i].1 -= alpha * lambda;
                    prior[k * n + i].0 += flow * lambda;
                    prior[k * n + i].1 += charge * lambda;
                    if let Some((j, scale)) = older {
                        prior[(j + 1) * n + i].1 += scale * lambda;
                    }
                }
            }
        }
        Ok(weights)
    }

    fn samples<'a>(
        &'a self,
        weights: &'a Weights,
    ) -> impl Iterator<Item = (f64, &'a [f64], u32, &'a [(f64, f64)])> {
        std::iter::once((&self.stages[0], ANALYSIS_STATIC | ANALYSIS_DC))
            .chain(self.stages.iter().map(|s| (s, ANALYSIS_TRAN)))
            .zip(weights.chunks_exact(self.stages[0].x.len()))
            .map(|((stage, flags), w)| (stage.time, stage.x.as_ref(), flags, w))
    }
}

fn dual(w: &[(f64, f64)], node: Node) -> (f64, f64) {
    if node == GROUND {
        (0., 0.)
    } else {
        w[node.0]
    }
}

// Reuse the solver's device-local parameter contractions. Smooth switches
// have an additional bias-dependent conductance, including in the off state.
fn contract<'a>(
    c: &Circuit,
    name: &str,
    samples: impl Iterator<Item = (f64, &'a [f64], u32, &'a [(f64, f64)])>,
) -> Result<crate::DcMismatchDerivative> {
    let (base, axis) = name.rsplit_once('.').unwrap_or(("", ""));
    let unknown = || error(format!("unsupported converter parameter {name}"));
    let (nominal, derivative) = if let Some(i) = c.switch_index(base) {
        let s = &c.switches[i];
        let (cp, cn) = s.control.ok_or_else(unknown)?;
        let branch = c.branch(base);
        let width = -s.hysteresis;
        if width <= 0. || (branch.is_some() && s.ron <= 1e-12) {
            return Err(unknown());
        }
        let nominal = match axis {
            "ron" => s.ron,
            "roff" => s.roff,
            "vt" => s.threshold,
            "vh" => s.hysteresis,
            _ => return Err(unknown()),
        };
        let (p, n) = branch.map_or((s.p, s.n), |b| (b, GROUND));
        let rows = (c.residual_row(p), c.residual_row(n));
        let derivative = compensated_sum(samples.map(|(_, x, _, w)| {
            let control = Port(cp, cn).read(x);
            let (f, df) = crate::device::SmoothSwitch::fraction(control, s.threshold, width);
            let dg = match axis {
                "ron" => -f / s.ron / s.ron,
                "roff" => -(1. - f) / s.roff / s.roff,
                "vt" => -(s.ron.recip() - s.roff.recip()) * df,
                _ if df == 0. => 0.,
                _ => (s.ron.recip() - s.roff.recip()) * df * ((control - s.threshold) / width),
            };
            (dual(w, rows.0).0 - dual(w, rows.1).0) * Port(s.p, s.n).read(x) * dg
        }));
        (nominal, derivative)
    } else if let Some(mos) = c.mos1_instance(base).filter(|_| !matches!(axis, "w" | "l")) {
        // Geometry, including separate Meyer gate stamps, goes through the
        // ordinary transient path. Reject axes requiring unseen gate stamps.
        let axis = if axis == "vth0" { "vto" } else { axis };
        if axis == "m"
            || (!matches!(axis, "kp" | "lambda")
                && c.transient_mos1_instances()
                    .any(|(n, gate)| gate && n.eq_ignore_ascii_case(base)))
        {
            return Err(unknown());
        }
        let part = MosPartial::new(mos, None, axis, mos.multiplier).ok_or_else(unknown)?;
        let mut stamp = LocalStamp::default();
        let rows = mos.terminals.map(|node| c.residual_row(node));
        let derivative = compensated_sum(samples.map(|(t, x, flags, w)| {
            part.evaluate(t, x, flags, &mut stamp);
            rows.iter()
                .enumerate()
                .map(|(i, &r)| {
                    let (wf, wq) = dual(w, r);
                    wf * stamp.f[i] + wq * stamp.q[i]
                })
                .sum()
        }));
        (part.nominal, derivative)
    } else {
        return c.transient_derivative(&TransientParameter::Primitive(name.to_owned()), samples);
    };
    if !nominal.is_finite() || !derivative.is_finite() {
        return Err(error(format!("non-finite converter derivative for {name}")));
    }
    Ok(crate::DcMismatchDerivative {
        nominal,
        derivative,
    })
}

/// Advance a simulator from its original DC point to `stop` and differentiate
/// all named parameters on that one trajectory. The window must lie in
/// [0, stop]. Power integrates the linear interpolant of endpoint powers.
/// Ripple uses only accepted endpoints in the closed window, never internal
/// integration stages. A partial interval contributes to power even when
/// its exterior endpoint is excluded from the ripple measurement.
///
/// Use flattened R/L/C, DC source, diode (.is, .vt, .rs, depletion),
/// MOS1 (.w, .l, .kp, .lambda, intrinsic .vto and charge coefficients)
/// and smooth switch (.ron, .roff, .vt, .vh) names. Switch parameters
/// are the effective values of one assembled switch. A negative VH
/// defines its smooth transition band. Explicit jumps, noise and
/// parameter-dependent startup projections are unsupported.
pub fn pmic_adjoint(
    sim: &mut Simulator,
    stop: f64,
    window: PmicWindow<'_>,
    parameters: &[&str],
) -> Result<PmicReport> {
    if !(stop.is_finite()
        && 0. <= window.t_start
        && window.t_start < window.t_end
        && window.t_end <= stop
        && window.tie_tol.is_finite()
        && window.tie_tol >= 0.)
    {
        return Err(error(
            "invalid converter measurement window or tie tolerance",
        ));
    }
    check_adjoint_start(sim)?;
    let c = &sim.circuit;
    if !sim.at_initial_dc()
        || !c.dc_clamps().is_empty()
        || c.initial_source_jump()
        || !c.periodic_memoryless()
        || !c.supports_adjoint()
        || c.switches.iter().any(|s| s.hysteresis >= 0.)
        || !sim.guards.is_empty()
        || !c.event_bindings.is_empty()
        || c.tral.is_some()
        || sim.config.tral.is_some()
        || c.evolution.is_some()
        || sim.config.white_noise_seed.is_some()
        || sim.config.osdi_workers == 0
    {
        return Err(error(
            "converter adjoint requires deterministic smooth stages from unclamped DC",
        ));
    }
    let dc = c.jacobians(sim.time, &sim.x)?;
    let ports = Ports::bind(c, window, &dc)?;
    let mut gradients = Vec::with_capacity(parameters.len());
    for &name in parameters {
        let parameter = name.to_ascii_lowercase();
        let nominal = contract(c, &parameter, std::iter::empty())?.nominal;
        gradients.push(PmicGradient {
            parameter,
            nominal,
            d_p_in: 0.,
            d_p_out: 0.,
            d_eta: 0.,
            d_v_out: 0.,
            d_v_ripple_pp: 0.,
            d_p_dcr: None,
        });
    }
    let mut tape = Tape::record(sim, stop)?;
    let (metrics, ripple) = tape.measure(window, &ports)?;
    let c = &sim.circuit;
    let weights = tape.reverse(c, &ports, &dc)?;
    parallel(&mut gradients, sim.config.osdi_workers, 1, |_, gradient| {
        let name = &gradient.parameter;
        let mut d = [0.; COPPER + 1];
        for (i, w) in weights.iter().enumerate() {
            d[i] = contract(c, name, tape.samples(w))?.derivative;
        }
        // Direct dependence of the measurements at fixed endpoint state.
        if name.eq_ignore_ascii_case(window.load) {
            d[OUTPUT] -= metrics.p_out / gradient.nominal;
        }
        if let (Some((_, dcr)), Some(power)) = (window.winding, metrics.p_dcr) {
            if name.eq_ignore_ascii_case(dcr) {
                d[COPPER] += power / gradient.nominal;
            }
        }
        // Divide through once before subtracting to avoid squaring P_in.
        let d_eta = (d[OUTPUT] - metrics.eta * d[INPUT]) / metrics.p_in;
        if !all_finite(&d) || !(d_eta * gradient.nominal).is_finite() {
            return Err(error(format!("non-finite converter gradient for {name}")));
        }
        gradient.d_p_in = d[INPUT];
        gradient.d_p_out = d[OUTPUT];
        gradient.d_eta = d_eta;
        gradient.d_v_out = d[VOLTAGE];
        gradient.d_v_ripple_pp = d[RIPPLE];
        gradient.d_p_dcr = metrics.p_dcr.map(|_| d[COPPER]);
        Ok(())
    })?;
    let mut ranking: Vec<_> = gradients
        .iter()
        .enumerate()
        .map(|(parameter_index, g)| EfficiencyCulprit {
            parameter_index,
            d_eta_d_ln_p: g.nominal * g.d_eta,
        })
        .collect();
    ranking.sort_by(|a, b| b.d_eta_d_ln_p.abs().total_cmp(&a.d_eta_d_ln_p.abs()));
    Ok(PmicReport {
        metrics,
        ripple,
        gradients,
        ranking,
        forward_steps: tape.endpoints.len() - 1,
        reverse_stages: tape.stages.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, Config};

    const AXES: [&str; 14] = [
        "rdcr", "l1", "cout", "resr", "rload", "vin.dc", "shi.ron", "shi.roff", "d1.is", "d1.rs",
        "mlo.w", "mlo.vto", "shi.vt", "shi.vh",
    ];
    type Values = [f64; AXES.len()];
    const NOMINAL: Values = [
        0.08, 2.2e-6, 1.2e-6, 0.1, 2.5, 5., 0.11, 150., 1e-6, 0.06, 1e-3, 0.7, 0.5, -0.4,
    ];
    const STOP: f64 = 21e-6;
    // Four complete cycles after startup. Both edges clip a time step.
    const WINDOW: PmicWindow = PmicWindow {
        input: "Vin",
        load: "Rload",
        winding: Some(("L1", "Rdcr")),
        t_start: 16.127e-6,
        t_end: 20.127e-6,
        tie_tol: 1e-11,
    };

    fn simulator(deck: &str, h: f64, workers: usize) -> Result<Simulator> {
        Simulator::new(
            parse_netlist(deck)?,
            Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: h,
                max_step: h,
                osdi_workers: workers,
                ..Config::default()
            },
            vec![],
            true,
        )
    }

    fn buck(p: Values, workers: usize) -> Result<Simulator> {
        let [rdcr, l, c, esr, load, vin, ron, roff, is, rs, w, vto, vt, vh] = p;
        simulator(
            &format!(
                "* synchronous buck with diode freewheel intervals
.option reltol=1e-11 vntol=1e-13 abstol=1e-14
Vin in 0 {vin:e}
Vhigh hi 0 PULSE(0 1 80n 100n 100n 300n 1u)
Vlow lo 0 PULSE(0 3.3 630n 80n 80n 180n 1u)
Shi in sw hi 0 {ron:e} {roff:e} {vt:e} {vh:e}
Mlo sw lo 0 0 nm w={w:e} l=1u
.model nm nmos(level=1 kp=1m vto={vto:e} lambda=0.02)
D1 0 sw dm
.model dm d(is={is:e} rs={rs:e} n=1.1)
L1 sw coil {l:e}
Rdcr coil out {rdcr:e}
Resr out cap {esr:e}
Cout cap 0 {c:e}
Rload out 0 {load:e}"
            ),
            5e-9,
            workers,
        )
    }

    // Independent forward-only oracle. Rebuild and re-bias the netlist for
    // every perturbation. Clip each trapezoid by interpolating its endpoint
    // powers, without using any objective seeds or the adjoint tape.
    struct Forward {
        values: [f64; 5],
        grid: Vec<(u64, Method)>,
        digest: u64,
    }

    fn oracle(p: Values) -> Result<Forward> {
        let mut sim = buck(p, 1)?;
        let c = &sim.circuit;
        let supply = c.branch("vin").unwrap().0;
        let out = c.node("out").unwrap().0;
        let coil = c.node("coil").unwrap().0;
        let powers = |x: &[f64]| {
            [
                -p[5] * x[supply],
                x[out] * x[out] / p[4],
                (x[coil] - x[out]).powi(2) / p[0],
            ]
        };
        let mut grid = Vec::new();
        let mut energies = [0.; 3];
        let (mut max, mut min) = (f64::NEG_INFINITY, f64::INFINITY);
        while sim.time < STOP {
            let (step, _) = sim.step(STOP)?;
            grid.push((step.end.to_bits(), step.method));
            if (WINDOW.t_start..=WINDOW.t_end).contains(&step.end) {
                max = max.max(step.last[out]);
                min = min.min(step.last[out]);
            }
            let a = step.start.max(WINDOW.t_start);
            let b = step.end.min(WINDOW.t_end);
            if b > a {
                let left = powers(&step.first);
                let right = powers(&step.last);
                for i in 0..3 {
                    let at = |t| {
                        left[i]
                            + (right[i] - left[i]) * ((t - step.start) / (step.end - step.start))
                    };
                    energies[i] += 0.5 * (b - a) * (at(a) + at(b));
                }
            }
        }
        let [pin, pout, dcr] = energies.map(|e| e / (WINDOW.t_end - WINDOW.t_start));
        Ok(Forward {
            values: [pin, pout, pout / pin, max - min, dcr],
            grid,
            digest: sim.trajectory_digest().unwrap(),
        })
    }

    fn metrics(m: PmicMetrics) -> [f64; 5] {
        [m.p_in, m.p_out, m.eta, m.v_ripple_pp, m.p_dcr.unwrap()]
    }
    fn derivatives(g: &PmicGradient) -> [f64; 5] {
        [
            g.d_p_in,
            g.d_p_out,
            g.d_eta,
            g.d_v_ripple_pp,
            g.d_p_dcr.unwrap(),
        ]
    }

    #[test]
    fn nonlinear_buck_two_step_central_fd() -> Result<()> {
        let mut sim = buck(NOMINAL, 1)?;
        let report = pmic_adjoint(&mut sim, STOP, WINDOW, &AXES)?;
        let reference = oracle(NOMINAL)?;
        assert_eq!(sim.trajectory_digest(), Some(reference.digest));
        assert_eq!(report.forward_steps, reference.grid.len());
        assert_eq!(report.reverse_stages, 2 * report.forward_steps + 1);
        assert!(matches!(report.ripple, RippleExtrema::Unique { .. }));
        println!(
            "Buck {:?}, {} accepted steps",
            report.metrics, report.forward_steps
        );
        for (a, b) in metrics(report.metrics).into_iter().zip(reference.values) {
            assert!((a / b - 1.).abs() < 1e-11, "{a:e} vs {b:e}");
        }
        let mut worst = [[0_f64; 5]; 2];
        let mut scores = [[0.; 2]; AXES.len()];
        for (i, g) in report.gradients.iter().enumerate() {
            assert_eq!(g.parameter, AXES[i]);
            assert!((g.nominal / NOMINAL[i] - 1.).abs() < 1e-12, "{g:?}");
            // Switch control parameters move the steep transition along the
            // gate ramp and require smaller steps than the component values.
            let coarse = if matches!(AXES[i], "shi.vt" | "shi.vh") {
                1e-6
            } else {
                6e-5
            };
            for (j, relative) in [coarse, coarse / 2.].into_iter().enumerate() {
                let h = relative * NOMINAL[i].abs();
                let side = |delta| {
                    let mut p = NOMINAL;
                    p[i] += delta;
                    oracle(p)
                };
                let (plus, minus) = (side(h)?, side(-h)?);
                assert_eq!(plus.grid, reference.grid);
                assert_eq!(minus.grid, reference.grid);
                for (k, adj) in derivatives(g).into_iter().enumerate() {
                    let fd = (plus.values[k] - minus.values[k]) / (2. * h);
                    let rel = ((adj - fd) / fd).abs();
                    if rel > 1e-6 {
                        println!(
                            "{} metric {k} h={h:e}: {adj:e} vs {fd:e} rel={rel:e}",
                            g.parameter
                        );
                    }
                    assert!(rel.is_finite() && fd != 0.);
                    worst[j][k] = worst[j][k].max(rel);
                    if k == 2 {
                        scores[i][j] = NOMINAL[i] * fd;
                    }
                }
            }
        }
        for (size, errors) in ["h", "h/2"].into_iter().zip(worst) {
            println!(
                "Max relative errors at {size} [P_in, P_out, eta, V_ripple_pp, P_dcr] = {errors:?}"
            );
        }
        println!(
            "Efficiency Loss-Budget Culprit Ranking  d(eta)/d(ln |p|)     FD(h)       FD(h/2)"
        );
        for item in &report.ranking {
            let i = item.parameter_index;
            println!(
                "{:10} {:+.9e} {:+.9e} {:+.9e}",
                AXES[i], item.d_eta_d_ln_p, scores[i][0], scores[i][1]
            );
        }
        assert!(worst.into_iter().flatten().all(|e| e <= 1e-6));
        for j in 0..2 {
            let mut order: Vec<_> = (0..AXES.len()).collect();
            order.sort_by(|&a, &b| scores[b][j].abs().total_cmp(&scores[a][j].abs()));
            assert_eq!(report.ranking.len(), AXES.len());
            for (item, i) in report.ranking.iter().zip(order) {
                assert_eq!(item.parameter_index, i);
                assert!(
                    (item.d_eta_d_ln_p / scores[i][j] - 1.).abs() <= 1e-6,
                    "{}",
                    AXES[i]
                );
            }
        }
        Ok(())
    }

    #[test]
    fn clarke_ripple_ties_guards_and_determinism() -> Result<()> {
        let run = |workers| -> Result<_> {
            let mut sim = buck(NOMINAL, workers)?;
            let report = pmic_adjoint(&mut sim, STOP, WINDOW, &AXES)?;
            Ok((
                report,
                sim.trajectory_digest(),
                sim.x.iter().copied().map(f64::to_bits).collect::<Vec<_>>(),
            ))
        };
        let (one, digest, x) = run(1)?;
        let (four, parallel_digest, y) = run(4)?;
        assert_eq!(one, four);
        assert_eq!(digest, parallel_digest);
        assert_eq!(x, y);
        assert_eq!(
            metrics(one.metrics).map(f64::to_bits),
            metrics(four.metrics).map(f64::to_bits)
        );
        for (a, b) in one.gradients.iter().zip(&four.gradients) {
            assert_eq!(a.nominal.to_bits(), b.nominal.to_bits());
            assert_eq!(
                derivatives(a).map(f64::to_bits),
                derivatives(b).map(f64::to_bits)
            );
        }
        for (a, b) in one.ranking.iter().zip(&four.ranking) {
            assert_eq!(a.d_eta_d_ln_p.to_bits(), b.d_eta_d_ln_p.to_bits());
        }
        // Compare every recorded stage against an uninstrumented simulation.
        let mut plain = buck(NOMINAL, 1)?;
        let tape = Tape::record(&mut buck(NOMINAL, 4)?, STOP)?;
        let bits = |x: &[f64]| x.iter().copied().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(bits(&plain.x), bits(&tape.stages[0].x));
        for &k in &tape.endpoints[1..] {
            let (step, _) = plain.step(STOP)?;
            assert_eq!(step.end.to_bits(), tape.stages[k].time.to_bits());
            assert_eq!(bits(&step.stage), bits(&tape.stages[k - 1].x));
            assert_eq!(bits(&step.last), bits(&tape.stages[k].x));
        }
        assert_eq!(digest, plain.trajectory_digest());
        assert_eq!(x, bits(&plain.x));

        // A 2-ohm feed and two parallel 4-ohm loads give Vout = 2 - Istep.
        let divider = "Vin in 0 4\nRfeed in out 2\nRload out 0 4 m=2";
        let deck = format!("{divider}\nIstep out 0 PWL(0 0 1 1 2 0 3 1 4 0)");
        let window = PmicWindow {
            winding: None,
            t_start: 0.,
            t_end: 4.,
            tie_tol: 1e-12,
            ..WINDOW
        };
        let tied = pmic_adjoint(
            &mut simulator(&deck, 0.5, 1)?,
            4.,
            window,
            &["Rload", "Rfeed"],
        )?;
        assert_eq!(
            tied.ripple,
            RippleExtrema::TieBundle {
                peaks: vec![0., 2., 4.],
                troughs: vec![1., 3.]
            }
        );
        assert_eq!(tied.metrics.v_ripple_pp, 1.);
        assert!((tied.gradients[0].d_v_ripple_pp - 0.125).abs() < 1e-13);
        assert_eq!(tied.metrics.p_dcr, None);
        assert_eq!(tied.metrics.p_in, 5.);
        assert_eq!(tied.metrics.p_out, 1.1875);
        let near = format!("{divider}\nIstep out 0 PWL(0 0 1 1 2 1e-8 3 0.99999999 4 2e-8)");
        let measure = |tie_tol| {
            pmic_adjoint(
                &mut simulator(&near, 0.5, 1)?,
                4.,
                PmicWindow { tie_tol, ..window },
                &["Rload"],
            )
        };
        let unique = measure(0.)?;
        let bundle = measure(3e-8)?;
        assert_eq!(
            unique.ripple,
            RippleExtrema::Unique {
                peak: 0.,
                trough: 1.
            }
        );
        assert_eq!(bundle.ripple, tied.ripple);
        assert_eq!(bundle.gradients, unique.gradients);

        for (t_start, t_end, tie_tol) in [
            (-1., 1., 0.),
            (2., 2., 0.),
            (3., 1., 0.),
            (0., 5., 0.),
            (f64::NAN, 1., 0.),
            (0., f64::INFINITY, 0.),
            (0., 4., -1.),
            (0., 4., f64::NAN),
            (0.1, 0.2, 0.),
        ] {
            let invalid = PmicWindow {
                t_start,
                t_end,
                tie_tol,
                ..window
            };
            assert!(
                pmic_adjoint(&mut simulator(divider, 0.5, 1)?, 4., invalid, &["Rload"]).is_err()
            );
        }
        for invalid in [
            "Vin in 0 0\nRload in 0 1",
            "Vin in 0 1\nRload in 0 1\nIback 0 in 2",
        ] {
            let err =
                pmic_adjoint(&mut simulator(invalid, 0.5, 1)?, 4., window, &["Rload"]).unwrap_err();
            assert!(err.to_string().contains("input power"), "{err}");
        }
        let hard = format!("{divider}\nS1 in out in 0 1 1000 2 0");
        assert!(pmic_adjoint(&mut simulator(&hard, 0.5, 1)?, 4., window, &["S1.ron"]).is_err());
        let mut bad = simulator(divider, 0.5, 1)?;
        assert!(pmic_adjoint(&mut bad, 4., window, &["unsupported"]).is_err());
        assert!(pmic_adjoint(
            &mut bad,
            4.,
            PmicWindow {
                load: "vin",
                ..window
            },
            &["rload"]
        )
        .is_err());
        bad.config.white_noise_seed = Some(42);
        assert!(pmic_adjoint(&mut bad, 4., window, &["rload"]).is_err());
        println!(
            "{:?}, 1T == 4T, forward stages and endpoints identical at 0 ULP",
            tied.ripple
        );
        Ok(())
    }

    #[test]
    fn floating_supply_smooth_switch_dc_and_history() -> Result<()> {
        // G = (1/Ron + 1/Roff)/2 = 3/8 at the transition center.
        // On this invariant trajectory eta = G Rload / (1 + G Rload).
        // The large C makes dropping the initial DC pullback visible.
        for form in ["conductance", "branch"] {
            let deck = format!(
                "* floating supply
.option switch={form}
Vref ref 0 1
Vin in ref 4
Vg gate 0 1
S1 in out gate 0 2 4 1 -0.5
Rload out ref 8
Cout out 0 1"
            );
            let window = PmicWindow {
                winding: None,
                t_start: 0.,
                t_end: 1.,
                ..WINDOW
            };
            for method in [
                Method::TrBdf2,
                Method::Gear2,
                Method::Trapezoidal,
                Method::SpiceTrap,
                Method::BackwardEuler,
            ] {
                let mut sim = simulator(&deck, 0.125, 1)?;
                sim.config.method = method;
                let r = pmic_adjoint(
                    &mut sim,
                    1.,
                    window,
                    &["s1.ron", "s1.roff", "s1.vt", "Rload"],
                )?;
                assert!((r.metrics.eta - 0.75).abs() < 1e-12);
                for (g, expected) in
                    r.gradients
                        .iter()
                        .zip([-1. / 16., -1. / 64., -1. / 8., 3. / 128.])
                {
                    assert!(
                        (g.d_eta - expected).abs() < 1e-12,
                        "{form} {method:?} {g:?}"
                    );
                }
            }
        }
        Ok(())
    }
}
