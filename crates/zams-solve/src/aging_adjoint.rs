//! Coupled MOS1 aging on a DC bias or a fixed TR-BDF2 switching trajectory.
//!
//! The fresh run supplies both the reference metric and all stress histories.
//! One EOL adjoint gives the sensitivities to both shifts of every transistor.
//! Their weighted sum is one objective on the fresh trajectory. Its reverse sweep
//! shares each factorization with the reference metric. Solve counts are
//! independent of the number of devices and design parameters on a given mesh.
//!
//! Derivatives are of the discrete equations, with source times, mesh and
//! crossing brackets fixed. Stress uses the integrator's three-point weights
//! on whole steps clipped to the window. At an exact zero of an absolute
//! value we use the symmetric slope zero. Use simple, isolated crossings.

use crate::detmath;
use crate::{
    adjoint::{Measurement, PencilLu, TransientObjective},
    checkpoint_sens::MosPartial,
    error, linear, voltage, Circuit, CircuitBuilder, Config, DenseStep, DeviceEval, EvalPoint,
    LocalStamp, Method, Mos1, MosType, Node, Result, Simulator, Source, GAMMA, GROUND,
};
use std::{borrow::Cow, collections::BTreeMap, sync::Arc};

pub use crate::adjoint::CrossingDirection;
pub use crate::delta_eco::{Block, Device};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

const KB_EV: f64 = 8.617333262145e-5;

/// Coefficients use seconds, amperes, volts and eV. Softplus is ln(1+exp(x))
/// with voltages expressed in volts. Either prefactor may be zero.
#[derive(Clone, Copy, Debug)]
pub struct AgingLaw {
    pub lifetime_s: f64,
    /// Uniform operating temperature for devices and the BTI Arrhenius law.
    pub temperature_k: f64,
    pub a_bti: f64,
    pub ea_ev: f64,
    pub gamma: f64,
    pub n: f64,
    pub a_hci: f64,
    pub vds_min: f64,
    pub beta: f64,
    pub n_hci: f64,
}

/// First crossing in the requested direction at a fixed voltage.
#[derive(Clone, Copy, Debug)]
pub struct Edge {
    pub node: Node,
    pub threshold: f64,
    pub direction: CrossingDirection,
}

#[derive(Clone, Copy, Debug)]
pub enum Analysis {
    /// Stress at the initial operating point and measure a node voltage.
    Dc { output: Node },
    /// Also differentiate the two shifts of one MOS1 (Block device index)
    /// and the positive lifetime. All transistors still age together.
    DcWithStress { output: Node, device: usize },
    /// Target time minus trigger time in seconds. None selects DC stress.
    Delay {
        trigger: Edge,
        target: Edge,
        step_s: f64,
        stop_s: f64,
        /// Absolute [start, end] in seconds, contained in [0, stop_s].
        stress_window: Option<[f64; 2]>,
    },
}

/// Indices refer to the original `Block::devices` order, including passives.
/// MOS1 axes refer to nominal cards, before operating-temperature scaling.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Parameter {
    Width(usize),
    Length(usize),
    Multiplier(usize),
    /// Signed SPICE VTO (negative for an enhancement PMOS).
    Vto(usize),
    Kp(usize),
    Resistance(usize),
    Capacitance(usize),
    /// DC value, pulse low/high, or PWL ordinates in zero-based order.
    SourceLevel(usize, usize),
    TemperatureK,
    LifetimeS,
}

/// SPICE temperature coefficients of a nominal linear resistor or capacitor.
/// The device index refers to the original `Block::devices` order.
#[derive(Clone, Copy, Debug)]
pub struct PassiveTemperature {
    pub device: usize,
    pub tnom_c: f64,
    pub tc1: f64,
    pub tc2: f64,
}

struct PassiveScale {
    nominal: f64,
    factor: f64,
    slope: f64,
}

impl PassiveTemperature {
    fn bind(self, block: &mut Block, temperature_k: f64) -> Result<PassiveScale> {
        let value = match block.devices.get_mut(self.device) {
            Some(Device::Resistor(_, _, v) | Device::Capacitor(_, _, v)) => v,
            _ => {
                return Err(error(
                    "aging temperature coefficients require a linear R or C",
                ))
            }
        };
        let nominal = *value;
        let dt = temperature_k - 273.15 - self.tnom_c;
        let factor = 1. + dt * (self.tc1 + dt * self.tc2);
        let slope = nominal * (self.tc1 + 2. * dt * self.tc2);
        if self.tnom_c <= -273.15 || !factor.is_finite() || factor <= 0. || !slope.is_finite() {
            return Err(error("invalid aging passive temperature law"));
        }
        *value = nominal * factor;
        Ok(PassiveScale {
            nominal,
            factor,
            slope,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Metrics {
    pub fresh: f64,
    pub eol: f64,
    pub shift: f64,
}

impl Metrics {
    fn new(fresh: f64, eol: f64) -> Result<Self> {
        let shift = eol - fresh;
        if !shift.is_finite() {
            return Err(error("non-finite aging metric or gradient"));
        }
        Ok(Self { fresh, eol, shift })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Gradient {
    pub parameter: Parameter,
    pub nominal: f64,
    pub derivative: Metrics,
    /// Shift derivative with the fresh stress waveform held fixed. Includes
    /// the explicit device and Arrhenius partials, omits only state feedback.
    pub frozen_stress_ablation: f64,
    /// Derivatives of the selected device's shifts for DcWithStress.
    pub stress: Option<StressGradient>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StressGradient {
    pub delta_vth: f64,
    pub delta_kp_over_kp: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Degradation {
    pub device: usize,
    /// Increase of the polarity-normalized threshold, in volts.
    pub delta_vth: f64,
    pub delta_kp_over_kp: f64,
    /// Signed operating VTO and positive operating KP used for EOL.
    pub vto_aged: f64,
    pub kp_aged: f64,
    /// EOL metric gradient dotted with this device's two parameter shifts.
    /// This signed first-order estimate approximates the nonlinear impact.
    pub impact: f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolveCounts {
    pub forward_runs: usize,
    /// Number of scalar objectives propagated through a complete trajectory.
    pub reverse_sweeps: usize,
    /// Includes the DC initialization in each run.
    pub reverse_factorizations: usize,
    pub transpose_solves: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct AgingResult {
    pub metrics: Metrics,
    pub degradation: Vec<Degradation>,
    /// Device indices in descending absolute impact, ties in input order.
    pub culprits: Vec<usize>,
    pub gradients: Vec<Gradient>,
    pub solves: SolveCounts,
}

impl AgingResult {
    /// SHA-256 over the versioned report in device and parameter order.
    /// Integer fields and binary64 bit patterns use little-endian encoding.
    pub fn sha256(&self) -> String {
        let mut bytes = b"zams.aging_adjoint/1".to_vec();
        let mut numbers = |values: &[f64]| {
            for x in values {
                bytes.extend(x.to_le_bytes());
            }
        };
        let m = self.metrics;
        numbers(&[m.fresh, m.eol, m.shift]);
        for d in &self.degradation {
            numbers(&[
                d.delta_vth,
                d.delta_kp_over_kp,
                d.vto_aged,
                d.kp_aged,
                d.impact,
            ]);
        }
        for g in &self.gradients {
            let m = g.derivative;
            numbers(&[g.nominal, m.fresh, m.eol, m.shift, g.frozen_stress_ablation]);
            if let Some(s) = g.stress {
                numbers(&[s.delta_vth, s.delta_kp_over_kp]);
            }
        }
        let mut index = |i: usize| bytes.extend((i as u64).to_le_bytes());
        let s = self.solves;
        for i in [
            s.forward_runs,
            s.reverse_sweeps,
            s.reverse_factorizations,
            s.transpose_solves,
        ] {
            index(i);
        }
        index(self.degradation.len());
        for d in &self.degradation {
            index(d.device);
        }
        index(self.culprits.len());
        for &i in &self.culprits {
            index(i);
        }
        index(self.gradients.len());
        for g in &self.gradients {
            use Parameter::*;
            let [tag, device, level] = match g.parameter {
                Width(i) => [0, i, 0],
                Length(i) => [1, i, 0],
                Multiplier(i) => [2, i, 0],
                Vto(i) => [3, i, 0],
                Kp(i) => [4, i, 0],
                Resistance(i) => [5, i, 0],
                Capacitance(i) => [6, i, 0],
                SourceLevel(i, j) => [7, i, j],
                TemperatureK => [8, 0, 0],
                LifetimeS => [9, 0, 0],
            };
            index(tag);
            index(device);
            index(level);
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

struct Rates {
    bti: f64,
    hci: f64,
    dlog_bti_dt: f64,
}

impl AgingLaw {
    fn rates(&self) -> Result<Rates> {
        for (name, value) in [
            ("lifetime", self.lifetime_s),
            ("A_bti", self.a_bti),
            ("Ea", self.ea_ev),
            ("A_hci", self.a_hci),
            ("Vds_min", self.vds_min),
        ] {
            if !value.is_finite() || value < 0. {
                return Err(error(format!("invalid aging {name}")));
            }
        }
        let t = self.temperature_k;
        if !t.is_finite() || t <= 0. || t - 273.15 <= -273.15 {
            return Err(error("invalid aging temperature in kelvin"));
        }
        if [self.gamma, self.beta, self.n, self.n_hci]
            .iter()
            .any(|a| !a.is_finite() || *a <= 0.)
            || self.n > 1.
            || self.n_hci > 1.
        {
            return Err(error("invalid aging stress or lifetime exponent"));
        }
        let activation = self.ea_ev / (KB_EV * t);
        let bti = self.a_bti * detmath::exp(-activation) * detmath::pow(self.lifetime_s, self.n);
        let hci = self.a_hci * detmath::pow(self.lifetime_s, self.n_hci);
        if !linear::all_finite(&[bti, hci, activation / t]) {
            return Err(error("non-finite aging rate"));
        }
        Ok(Rates {
            bti,
            hci,
            dlog_bti_dt: activation / t,
        })
    }
}

impl Analysis {
    fn validate(self, nodes: usize) -> Result<()> {
        match self {
            Self::Dc { output } | Self::DcWithStress { output, .. } if output.0 < nodes => Ok(()),
            Self::Delay {
                trigger,
                target,
                step_s,
                stop_s,
                stress_window,
            } if [trigger, target]
                .iter()
                .all(|edge| edge.node.0 < nodes && edge.threshold.is_finite())
                && step_s.is_finite()
                && step_s > 0.
                && stop_s.is_finite()
                && stop_s > 0.
                && stress_window.is_none_or(|[a, b]| 0. <= a && a < b && b <= stop_s) =>
            {
                Ok(())
            }
            _ => Err(error("invalid aging objective, mesh or stress window")),
        }
    }
}

fn polarity(m: &Mos1) -> f64 {
    match m.kind {
        MosType::Nmos => 1.,
        MosType::Pmos => -1.,
    }
}

#[derive(Clone)]
struct Transistor<'a> {
    device: usize,
    card: &'a Mos1,
    model: Mos1,
    thermal: Thermal,
}

fn transistors(block: &Block, temperature_k: f64) -> Result<Vec<Transistor<'_>>> {
    let mut result = Vec::new();
    let valid = |n: Node| n == GROUND || n.0 < block.nodes;
    for (device, item) in block.devices.iter().enumerate() {
        match item {
            Device::Mos1(card) => {
                card.validate_parameters()?;
                if !card.terminals.into_iter().all(valid)
                    || card.kp <= 0.
                    || card.phi <= 0.
                    || card.meyer_cox != 0.
                    || card.tnom.is_some_and(|t| !t.is_finite() || t <= -273.15)
                    || [
                        card.gamma, card.isat, card.js, card.ad, card.asrc, card.cox, card.cgso,
                        card.cgdo, card.cgbo, card.cj, card.gmin,
                    ]
                    .iter()
                    .any(|v| !v.is_finite() || *v < 0.)
                {
                    return Err(error(format!(
                        "invalid or unsupported MOS1 at device {device}"
                    )));
                }
                let mut model = card.as_ref().clone();
                model.apply_temperature(temperature_k - 273.15)?;
                model.validate_parameters()?;
                if model.kp <= 0. || !model.isat.is_finite() || !model.js.is_finite() {
                    return Err(error("invalid temperature-scaled MOS1"));
                }
                let thermal = Thermal::new(card, &model)?;
                result.push(Transistor {
                    device,
                    card,
                    model,
                    thermal,
                });
            }
            Device::Diode(..) => return Err(error("unsupported device in MOS1 aging analysis")),
            Device::Resistor(p, n, v) | Device::Capacitor(p, n, v) => {
                if !valid(*p) || !valid(*n) || p == n || !v.is_finite() || *v <= 0. {
                    return Err(error("invalid aging passive"));
                }
            }
            Device::Voltage(p, n, s) | Device::Current(p, n, s) => {
                let continuous = match s {
                    Source::Dc(v) => v.is_finite(),
                    Source::Pwl(knots) => {
                        !knots.is_empty()
                            && knots
                                .iter()
                                .all(|(t, v)| t.is_finite() && *t >= 0. && v.is_finite())
                            && knots.windows(2).all(|w| w[0].0 < w[1].0)
                    }
                    Source::Pulse(pulse) => {
                        pulse.valid() && pulse.rise + pulse.width + pulse.fall <= pulse.period
                    }
                    _ => false,
                };
                if !valid(*p) || !valid(*n) || p == n || !continuous {
                    return Err(error("invalid or unsupported aging source"));
                }
            }
        }
    }
    if result.is_empty() {
        return Err(error("aging requires at least one MOS1"));
    }
    Ok(result)
}

// The circuit is rebuilt for EOL. No state, DC bias, or model mutation is
// inherited from the end of the stress run.
fn assemble(block: &Block, models: &[Transistor<'_>]) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    b.set_newton_tolerances(1e-12, 1e-16, 1e-13)?;
    for i in 0..block.nodes {
        b.node(&format!("n{i}"));
    }
    for (i, device) in block.devices.iter().enumerate() {
        match device {
            Device::Resistor(p, n, r) => b.resistor(*p, *n, *r),
            Device::Capacitor(p, n, c) => b.capacitor(*p, *n, *c),
            Device::Voltage(p, n, s) => {
                b.named_voltage(&format!("v{i}"), *p, *n, s.clone(), Default::default())?;
            }
            Device::Current(p, n, s) => b.current(*p, *n, s.clone()),
            Device::Mos1(_) => (),
            Device::Diode(..) => return Err(error("unsupported device in aging analysis")),
        }
    }
    for m in models {
        b.named_mos1(&format!("m{}", m.device), m.model.clone());
    }
    b.build()
}

struct Sample {
    time: f64,
    x: Arc<[f64]>,
    /// Normalized weight in the stress integral, zero outside the window.
    weight: f64,
}

type Seed = Vec<Vec<f64>>;
// Coefficients of explicit residual partials (F_p, Q_p) at each sample.
type Weights = Vec<Vec<(f64, f64)>>;

struct Tape {
    circuit: Circuit,
    samples: Vec<Sample>,
    value: f64,
}

fn record(
    circuit: Circuit,
    analysis: Analysis,
    workers: usize,
    counts: &mut SolveCounts,
) -> Result<(Tape, Seed)> {
    counts.forward_runs += 1;
    let (h, stop, window) = match analysis {
        Analysis::Dc { .. } | Analysis::DcWithStress { .. } => (1., 0., None),
        Analysis::Delay {
            step_s,
            stop_s,
            stress_window,
            ..
        } => (step_s, stop_s, stress_window),
    };
    let config = Config {
        method: Method::TrBdf2,
        initial_step: h,
        max_step: h,
        adaptive: false,
        min_step: h.min(1e-21),
        osdi_workers: workers,
        rtol: 1e-12,
        atol: 1e-13,
        ..Config::default()
    };
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    if !sim.at_initial_dc() || !sim.circuit.dc_clamps().is_empty() {
        return Err(error("aging requires an unprojected DC operating point"));
    }
    let n = sim.x.len();
    let mut samples = vec![Sample {
        time: 0.,
        x: sim.x.clone(),
        weight: f64::from(window.is_none()),
    }];
    let mut objectives = Vec::new();
    match analysis {
        Analysis::Dc { output } | Analysis::DcWithStress { output, .. } => {
            let mut seed = vec![vec![0.; n]];
            seed[0][output.0] = 1.;
            return Ok((
                Tape {
                    circuit: sim.circuit,
                    samples,
                    value: sim.x[output.0],
                },
                seed,
            ));
        }
        Analysis::Delay {
            trigger, target, ..
        } => {
            for (edge, sign) in [(trigger, -1.), (target, 1.)] {
                let obj = TransientObjective::Crossing {
                    node: edge.node,
                    threshold: edge.threshold,
                    direction: edge.direction,
                };
                objectives.push((edge.node, sign, Measurement::new(obj, 0., stop, n)?));
            }
        }
    }
    let [start, end] = window.unwrap_or([0., 0.]);
    for limit in [start, end, stop] {
        while sim.time < limit {
            let (step, _) = sim.step(limit)?;
            if step.method != Method::TrBdf2 || step.middle != GAMMA || step.end <= step.start {
                return Err(error("aging requires smooth TR-BDF2 steps"));
            }
            for (_, _, measurement) in &mut objectives {
                measurement.observe_step(&sim, &step, None)?;
            }
            let dt = step.end - step.start;
            let share = if start <= step.start && step.end <= end {
                dt / (end - start)
            } else {
                0.
            };
            let w = DenseStep::TR_WEIGHT;
            samples.last_mut().unwrap().weight += w * share;
            samples.push(Sample {
                time: step.start + GAMMA * dt,
                x: step.stage.into(),
                weight: w * share,
            });
            samples.push(Sample {
                time: step.end,
                x: step.last,
                weight: (1. - 2. * w) * share,
            });
        }
    }
    let mut seed = vec![vec![0.; n]; samples.len()];
    let mut value = 0.;
    let mut scratch = vec![0.; n];
    for (node, sign, measurement) in objectives {
        value += sign * measurement.value()?;
        for i in (0..samples.len()).step_by(2) {
            let t = samples[i].time;
            scratch[node.0] = 0.;
            measurement.seed(None, t, None, &mut scratch);
            seed[i][node.0] += sign * scratch[node.0];
            if let Some((_, w, _)) = measurement.stage_seed(t) {
                seed[i + 1][node.0] += sign * w;
            }
        }
    }
    Ok((
        Tape {
            circuit: sim.circuit,
            samples,
            value,
        },
        seed,
    ))
}

impl Tape {
    // At each bias the children have already contributed weights on F and Q.
    // Apply their Jacobian transposes before solving the implicit row. The TR
    // residual uses F_mid + F_left + alpha*(Q_mid - Q_left). BDF2 uses
    // F_end + alpha*(Q_end - b*Q_mid - (1-b)*Q_left).
    fn reverse<const N: usize>(
        &self,
        mut seeds: [Seed; N],
        counts: &mut SolveCounts,
    ) -> Result<[Weights; N]> {
        let n = self.samples[0].x.len();
        let mut weights = std::array::from_fn(|_| vec![vec![(0., 0.); n]; self.samples.len()]);
        let mut pool = PencilLu::new();
        let mut work = vec![0.; n];
        counts.reverse_sweeps += N;
        for (i, sample) in self.samples.iter().enumerate().rev() {
            let alpha = if i == 0 {
                0.
            } else {
                let end = i + i % 2;
                2. / (GAMMA * (self.samples[end].time - self.samples[end - 2].time))
            };
            let (f, q) = self.circuit.transient_jacobians(sample.time, &sample.x)?;
            let lu = pool.factor(&f, &q, alpha)?;
            counts.reverse_factorizations += 1;
            for (seed, w) in seeds.iter_mut().zip(&mut weights) {
                let rhs = &mut seed[i];
                for (row, &(wf, wq)) in w[i].iter().enumerate() {
                    for &(col, val) in f.row(row) {
                        rhs[col] += wf * val;
                    }
                    for &(col, val) in q.row(row) {
                        rhs[col] += wq * val;
                    }
                }
                lu.solve_transpose(rhs, &mut work);
                counts.transpose_solves += 1;
                if !linear::all_finite(rhs) {
                    return Err(error("non-finite aging adjoint"));
                }
                let b = 1. / (GAMMA * (2. - GAMMA));
                for (r, &lambda) in rhs.iter().enumerate() {
                    w[i][r].0 -= lambda;
                    w[i][r].1 -= alpha * lambda;
                    if i % 2 == 1 {
                        w[i - 1][r].0 -= lambda;
                        w[i - 1][r].1 += alpha * lambda;
                    } else if i > 0 {
                        w[i - 1][r].1 += (alpha * b) * lambda;
                        w[i - 2][r].1 += (alpha * (1. - b)) * lambda;
                    }
                }
            }
        }
        Ok(weights)
    }
}

// MOS1 uses different physical constants for channel and depletion scaling.
// Differentiate Mos1::apply_temperature and DiodeCapacitance::mos_junction
// at the original TNOM, including the effects on charge and leakage.
#[derive(Clone)]
struct Thermal {
    t: f64,
    dvth: f64,
    dphi: f64,
    dlog_is: f64,
    dlog_cj: f64,
    dlog_pb: f64,
}

impl Thermal {
    fn new(card: &Mos1, m: &Mos1) -> Result<Self> {
        const KQ: f64 = 1.38064852e-23 / 1.6021766208e-19;
        const KJ: f64 = crate::device::BOLTZMANN / 1.602176634e-19;
        const REF: f64 = 300.15;
        let t0 = card.tnom.unwrap_or(27.) + 273.15;
        let t = m.tnom.unwrap_or(27.) + 273.15;
        let eg = |x: f64| 1.16 - 7.02e-4 * x * x / (x + 1108.);
        let deg = -7.02e-4 * t * (t + 2216.) / detmath::powi(t + 1108., 2);
        let ratio = t / t0;
        let phi = ratio * (card.phi - eg(t0)) + eg(t) - 3. * KQ * t * detmath::log(ratio);
        let dphi = if phi <= 0. {
            0.
        } else {
            (card.phi - eg(t0)) / t0 + deg - 3. * KQ * (1. + detmath::log(ratio))
        };
        let dvth = 0.5 * (dphi - polarity(m) * deg + m.gamma * dphi / detmath::sqrt(m.phi));
        let dlog_is = (eg(t) / t - deg) / (KQ * t);
        let (dlog_cj, dlog_pb) = if card.cj == 0. {
            (0., 0.)
        } else {
            let shift = |x: f64| eg(x) - x / REF * 1.1150877 - 3. * KJ * x * detmath::log(x / REF);
            let p0 = (card.pb - shift(t0)) * REF / t0;
            let pb = shift(t) + t / REF * p0;
            let dpb = deg + (p0 - 1.1150877) / REF - 3. * KJ * (1. + detmath::log(t / REF));
            let slope = 4e-4 * (t - REF) - (pb - p0) / p0;
            let dc = card.mj * (4e-4 - dpb / p0) / (1. + card.mj * slope);
            (dc, if pb <= 0. { 0. } else { dpb / m.pb })
        };
        if !linear::all_finite(&[dvth, dphi, dlog_is, dlog_cj, dlog_pb]) {
            return Err(error("invalid MOS1 thermal derivative"));
        }
        Ok(Self {
            t,
            dvth,
            dphi,
            dlog_is,
            dlog_cj,
            dlog_pb,
        })
    }

    // Return (dVon/dT, -dVon/dVbs) in the polarity-normalized coordinates.
    fn threshold(&self, m: &Mos1, vbs: f64) -> (f64, f64) {
        let root = detmath::sqrt(m.phi);
        let (droot, slope) = if vbs <= 0. {
            let a = 0.5 / detmath::sqrt(m.phi - vbs);
            (a, a)
        } else if vbs < 2. * m.phi {
            ((1. + 0.5 * vbs / m.phi) * 0.5 / root, 0.5 / root)
        } else {
            (0., 0.)
        };
        (
            self.dvth + m.gamma * (droot - 0.5 / root) * self.dphi,
            m.gamma * slope,
        )
    }
}

fn evaluate(m: &Mos1, x: &[f64; 4], stamp: &mut LocalStamp) {
    m.evaluate(
        &EvalPoint {
            x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: true,
        },
        stamp,
    );
}

// The first five slots are operating W, L, M, normalized VTH and KP.
// The last includes *all* changes of the operating model per kelvin.
type Local = [f64; 6];
const MULTIPLIER: usize = 2;
const VTH: usize = 3;
const KP: usize = 4;
const TEMP: usize = 5;

struct Partials<'a> {
    axes: Vec<MosPartial>,
    intrinsic: Mos1,
    junction: Mos1,
    thermal: &'a Thermal,
    scratch: LocalStamp,
}

impl<'a> Partials<'a> {
    fn new(mos: &'a Transistor<'_>) -> Result<Self> {
        let mut intrinsic = mos.model.clone();
        intrinsic.terminals = [Node(0), Node(1), Node(2), Node(3)];
        let axes = ["w", "l", "m", "vth", "kp"]
            .into_iter()
            .map(|name| {
                MosPartial::new(&intrinsic, None, name, intrinsic.multiplier)
                    .ok_or_else(|| error("unsupported MOS1 aging partial"))
            })
            .collect::<Result<_>>()?;
        intrinsic.cgso = 0.;
        intrinsic.cgdo = 0.;
        intrinsic.cgbo = 0.;
        intrinsic.gmin = 0.;
        let mut junction = intrinsic.clone();
        junction.kp = 0.;
        junction.cox = 0.;
        intrinsic.isat = 0.;
        intrinsic.js = 0.;
        intrinsic.cj = 0.;
        Ok(Self {
            axes,
            intrinsic,
            junction,
            thermal: &mos.thermal,
            scratch: LocalStamp::default(),
        })
    }

    fn contract(&mut self, x: &[f64; 4], weights: [(f64, f64); 4], result: &mut Local) {
        for (sum, partial) in result.iter_mut().zip(&self.axes) {
            partial.evaluate(0., x, zams_osdi::abi::ANALYSIS_TRAN, &mut self.scratch);
            for (i, (wf, wq)) in weights.into_iter().enumerate() {
                *sum += wf * self.scratch.f[i] + wq * self.scratch.q[i];
            }
        }
        let m = &self.intrinsic;
        let t = self.thermal;
        let s = polarity(m);
        let (d, _, u, _) = m.op_bias(x);
        let source = 2 - d;
        let (ds, bs) = t.threshold(m, s * (x[3] - x[source]));
        let (dd, bd) = t.threshold(m, s * (x[3] - x[d]));
        let stamp = &mut self.scratch;
        evaluate(m, x, stamp);
        // Current depends only on active-source overdrive and mobility.
        let df = -s * ds * stamp.jf[4 * d + 1] - 1.5 * stamp.f[d] / t.t;
        result[TEMP] += (weights[d].0 - weights[source].0) * df;

        // Ward-Dutton charge uses both endpoint overdrives. A virtual shift
        // of each endpoint by sign*dVon/(1+body) generates exactly its change
        // of overdrive. With no body effect use a common gate shift instead.
        for (i, (_, wq)) in weights.into_iter().enumerate() {
            let dq = if m.gamma == 0. {
                -s * t.dvth * stamp.jq[4 * i + 1]
            } else {
                s * (ds / (1. + bs) * stamp.jq[4 * i + source]
                    + dd / (1. + bd) * stamp.jq[4 * i + d])
            };
            result[TEMP] += wq * dq;
        }
        // Explicit phi dependence of the integrated gate/bulk depletion ramp.
        let dep = if m.gamma == 0. {
            s * (x[1] - x[3]) - m.vth
        } else {
            const WIDTH: f64 = 0.025;
            let b = s * (x[3] - x[d]);
            let root = detmath::sqrt(m.phi);
            let body = if b <= 0. {
                detmath::sqrt(m.phi - b)
            } else {
                (root - 0.5 * b / root).max(0.)
            };
            let v = s * (x[1] - x[d]) - (m.vth + m.gamma * (body - root));
            0.5 * (u + v + detmath::hypot(u - v, WIDTH) - WIDTH)
        };
        let depth = (-dep / m.phi).clamp(0., 1.);
        let phi_partial = 0.5 * depth * depth - detmath::powi((2. * depth).min(1.), 2) / 6.;
        let charge = s * m.cox * m.w * m.l * m.multiplier;
        result[TEMP] += (weights[1].1 - weights[3].1) * charge * phi_partial * t.dphi;

        // Junction current is Is*f(v/T), charge is Cj*Pb*g(v/Pb).
        evaluate(&self.junction, x, stamp);
        for i in [0, 2] {
            let v = x[i] - x[3];
            let df = stamp.f[i] * t.dlog_is - stamp.jf[5 * i] * v / t.t;
            let dq = stamp.q[i] * (t.dlog_cj + t.dlog_pb) - stamp.jq[5 * i] * v * t.dlog_pb;
            result[TEMP] += (weights[i].0 - weights[3].0) * df + (weights[i].1 - weights[3].1) * dq;
        }
    }
}

fn weight(row: &[(f64, f64)], node: Node) -> (f64, f64) {
    if node == GROUND {
        (0., 0.)
    } else {
        row[node.0]
    }
}

fn mos_gradients(
    models: &[Transistor<'_>],
    tape: &Tape,
    weights: &Weights,
    workers: usize,
) -> Result<Vec<Local>> {
    let mut result = vec![[0.; 6]; models.len()];
    linear::parallel(&mut result, workers, 1, |i, sum| {
        let mos = &models[i];
        let pins = mos.model.terminals;
        let mut partials = Partials::new(mos)?;
        for (sample, row) in tape.samples.iter().zip(weights) {
            let x = pins.map(|p| voltage(&sample.x, p));
            partials.contract(&x, pins.map(|p| weight(row, p)), sum);
        }
        if !linear::all_finite(sum) {
            return Err(error("non-finite aging MOS1 gradient"));
        }
        Ok(())
    })?;
    Ok(result)
}

// Return the powered softplus and its derivative without exp(+large).
fn softplus_power(x: f64, exponent: f64) -> (f64, f64) {
    let a = detmath::exp(-x.abs());
    let value = x.max(0.) + detmath::log1p(a);
    if value == 0. {
        // exp(x) underflowed, but the fractional power can still be normal.
        let power = detmath::exp(exponent * x);
        return (power, exponent * power);
    }
    let slope = if x >= 0. { 1. / (1. + a) } else { a / (1. + a) };
    let power = detmath::pow(value, exponent);
    (power, exponent * power * (slope / value))
}

fn abs_slope(v: f64) -> f64 {
    if v == 0. {
        0.
    } else {
        v.signum()
    }
}

struct Stress {
    source: usize,
    bti: f64,
    hci: f64,
    d_bti: f64,
    d_hci: f64,
    d_id: f64,
}

impl AgingLaw {
    fn stress(&self, m: &Mos1, x: &[f64; 4], stamp: &mut LocalStamp) -> Stress {
        let source = 2 - m.bias(x).d;
        let vgs = x[1] - x[source];
        let vds = x[0] - x[2];
        let (bti, d_bti) = softplus_power(vgs.abs() - m.vth, self.gamma);
        let (field, slope) = softplus_power(vds.abs() - self.vds_min, self.beta);
        // Relative KP loss uses the drain conduction current per copy,
        // including the bulk junction. The stamp sums all parallel copies.
        evaluate(m, x, stamp);
        let id = stamp.f[0] / m.multiplier;
        Stress {
            source,
            bti,
            d_bti,
            hci: id.abs() * field,
            d_hci: id.abs() * slope * abs_slope(vds),
            d_id: abs_slope(id) * field / m.multiplier,
        }
    }

    fn degrade(&self, rates: &Rates, tape: &Tape, mos: &mut Transistor<'_>) -> Result<Degradation> {
        let m = &mut mos.model;
        let mut stamp = LocalStamp::default();
        let mut bti = 0.;
        let mut hci = 0.;
        for sample in tape.samples.iter().filter(|s| s.weight != 0.) {
            let x = m.terminals.map(|p| voltage(&sample.x, p));
            let stress = self.stress(m, &x, &mut stamp);
            bti += sample.weight * stress.bti;
            hci += sample.weight * stress.hci;
        }
        let delta_vth = rates.bti * bti;
        let delta_kp_over_kp = -rates.hci * hci;
        // Internally PMOS thresholds are polarity normalized. Adding here
        // gives the signed SPICE shifts +delta_vth (N) and -delta_vth (P).
        m.vth += delta_vth;
        m.kp *= 1. + delta_kp_over_kp;
        if !m.vth.is_finite() || !m.kp.is_finite() || m.kp <= 0. {
            return Err(error(format!(
                "invalid aged threshold or kp_aged <= 0 at device {}",
                mos.device
            )));
        }
        Ok(Degradation {
            device: mos.device,
            delta_vth,
            delta_kp_over_kp,
            vto_aged: polarity(m) * m.vth,
            kp_aged: m.kp,
            impact: 0.,
        })
    }

    // One weighted sum over ALL devices. Scatter every voltage dependence of
    // |Id| (including bulk) as well as the separate gate and field terms.
    // The local term holds the trajectory fixed but differentiates the card.
    fn stress_pullback(
        &self,
        rates: &Rates,
        tape: &Tape,
        models: &[Transistor<'_>],
        aged: &[Local],
    ) -> Result<(Seed, Vec<Local>)> {
        let mut seed = vec![vec![0.; tape.samples[0].x.len()]; tape.samples.len()];
        let mut explicit = vec![[0.; 6]; models.len()];
        let mut stamp = LocalStamp::default();
        for ((mos, gradient), direct) in models.iter().zip(aged).zip(&mut explicit) {
            let m = &mos.model;
            let mut partials = Partials::new(mos)?;
            for (sample, rhs) in tape.samples.iter().zip(&mut seed) {
                if sample.weight == 0. {
                    continue;
                }
                let x = m.terminals.map(|p| voltage(&sample.x, p));
                let st = self.stress(m, &x, &mut stamp);
                let b = sample.weight * gradient[VTH] * rates.bti;
                let h = -sample.weight * gradient[KP] * m.kp * rates.hci;
                let dg = b * st.d_bti * abs_slope(x[1] - x[st.source]);
                let dd = h * st.d_hci;
                let di = h * st.d_id;
                let mut dv = [dd, dg, -dd, 0.];
                dv[st.source] -= dg;
                for (j, dv) in dv.into_iter().enumerate() {
                    let p = m.terminals[j];
                    if p != GROUND {
                        rhs[p.0] += dv + di * stamp.jf[j];
                    }
                }
                let mut weights = [(0., 0.); 4];
                weights[0].0 = di;
                partials.contract(&x, weights, direct);
                // The contraction differentiates the numerator of Id/m.
                // Include the denominator's explicit multiplier dependence.
                direct[MULTIPLIER] -= di * (stamp.f[0] / m.multiplier);
                direct[VTH] -= b * st.d_bti;
                direct[TEMP] += b * (st.bti * rates.dlog_bti_dt - st.d_bti * mos.thermal.dvth);
            }
        }
        Ok((seed, explicit))
    }
}

impl Gradient {
    fn new(
        parameter: Parameter,
        nominal: f64,
        [fresh, frozen, feedback]: [f64; 3],
    ) -> Result<Self> {
        let frozen_stress_ablation = frozen - fresh;
        if !nominal.is_finite() || !frozen_stress_ablation.is_finite() {
            return Err(error("non-finite aging gradient"));
        }
        Ok(Self {
            parameter,
            nominal,
            derivative: Metrics::new(fresh, frozen + feedback)?,
            frozen_stress_ablation,
            stress: None,
        })
    }

    fn set_stress(&mut self, [delta_vth, delta_kp_over_kp]: [f64; 2]) -> Result<()> {
        if !delta_vth.is_finite() || !delta_kp_over_kp.is_finite() {
            return Err(error("non-finite aging stress gradient"));
        }
        self.stress = Some(StressGradient {
            delta_vth,
            delta_kp_over_kp,
        });
        Ok(())
    }
}

// Contract RC edges directly, with one lookup per stiff branch. Source knot
// times stay fixed. Scatter PWL sensitivities onto the two active ordinates.
fn linear_gradients<const N: usize>(
    block: &Block,
    scales: &BTreeMap<usize, PassiveScale>,
    sweeps: [(&Tape, &Weights); N],
    mut emit: impl FnMut(Parameter, f64, [f64; N]) -> Result<()>,
) -> Result<[f64; N]> {
    let mut temperature = [0.; N];
    let branches = sweeps.map(|(tape, _)| tape.circuit.stiff_currents());
    for (device, item) in block.devices.iter().enumerate() {
        match item {
            Device::Resistor(p, n, v) | Device::Capacitor(p, n, v) => {
                let resistor = matches!(item, Device::Resistor(..));
                let parameter = if resistor {
                    Parameter::Resistance(device)
                } else {
                    Parameter::Capacitance(device)
                };
                let mut values = [0.; N];
                for (j, (tape, w)) in sweeps.into_iter().enumerate() {
                    let branch = branches[j].get(&(*p, *n, v.to_bits())).filter(|_| resistor);
                    for (s, row) in tape.samples.iter().zip(w) {
                        // KVL uses Vp - Vn - R*I. Ordinary KCL and charge
                        // stamps use (Vp - Vn)/R and C*(Vp - Vn).
                        if let Some(&b) = branch {
                            values[j] -= row[b.0].0 * s.x[b.0];
                            continue;
                        }
                        let dv = voltage(&s.x, *p) - voltage(&s.x, *n);
                        let (fp, qp) = weight(row, *p);
                        let (fn_, qn) = weight(row, *n);
                        values[j] += if resistor {
                            -(fp - fn_) * (dv / v) / v
                        } else {
                            (qp - qn) * dv
                        };
                    }
                }
                if let Some(scale) = scales.get(&device) {
                    // Above, dG/dR = -1/R² for KCL, or dF/dR = -I for
                    // stiff KVL. Chain each sweep through the same dR/dT
                    // (or dC/dT) before converting to the nominal card axis.
                    for (dt, partial) in temperature.iter_mut().zip(&mut values) {
                        *dt += *partial * scale.slope;
                        *partial *= scale.factor;
                    }
                    emit(parameter, scale.nominal, values)?;
                } else {
                    emit(parameter, *v, values)?;
                }
            }
            Device::Voltage(p, n, src) | Device::Current(p, n, src) => {
                let levels = match src {
                    Source::Dc(v) => vec![*v],
                    Source::Pwl(knots) => knots.iter().map(|k| k.1).collect(),
                    Source::Pulse(pulse) => vec![pulse.lo, pulse.hi],
                    _ => return Err(error("unsupported aging waveform")),
                };
                let mut values = vec![[0.; N]; levels.len()];
                for (j, (tape, w)) in sweeps.into_iter().enumerate() {
                    let (plus, minus) = if matches!(item, Device::Voltage(..)) {
                        let branch = tape
                            .circuit
                            .branch(&format!("v{device}"))
                            .ok_or_else(|| error("missing voltage source branch"))?;
                        (GROUND, branch)
                    } else {
                        (*p, *n)
                    };
                    for (s, row) in tape.samples.iter().zip(w) {
                        let df = weight(row, plus).0 - weight(row, minus).0;
                        match src {
                            Source::Dc(_) => values[0][j] += df,
                            Source::Pulse(pulse) => {
                                let u = Source::Pulse(crate::PulseWaveform {
                                    lo: 0.,
                                    hi: 1.,
                                    ..*pulse
                                })
                                .value(s.time);
                                values[0][j] += (1. - u) * df;
                                values[1][j] += u * df;
                            }
                            Source::Pwl(knots) => {
                                let k = knots.partition_point(|&(t, _)| t <= s.time);
                                if k == 0 || k == knots.len() {
                                    values[k.saturating_sub(1)][j] += df;
                                } else {
                                    let (a, b) = (knots[k - 1].0, knots[k].0);
                                    let u = (s.time - a) / (b - a);
                                    values[k - 1][j] += (1. - u) * df;
                                    values[k][j] += u * df;
                                }
                            }
                            _ => return Err(error("unsupported aging waveform")),
                        }
                    }
                }
                for (k, (nominal, v)) in levels.into_iter().zip(values).enumerate() {
                    emit(Parameter::SourceLevel(device, k), nominal, v)?;
                }
            }
            _ => (),
        }
    }
    Ok(temperature)
}

/// Evaluate the coupled objective and all primitive design gradients in one
/// invocation. Voltage nodes are `Node(0)..Node(block.nodes)` and `GROUND`.
/// Use unscaled MOS1 cards at their own TNOM, positive linear R/C and
/// independent DC, continuous PWL or pulse sources. No input is mutated.
/// For temperature-dependent R/C use [aging_adjoint_with_passives].
/// Worker lanes own independent local contractions, with chronological sums.
pub fn aging_adjoint(
    block: &Block,
    law: &AgingLaw,
    analysis: Analysis,
    workers: usize,
) -> Result<AgingResult> {
    aging_adjoint_with_passives(block, law, analysis, workers, &[])
}

/// As [aging_adjoint], with R/C values specified at each passive's TNOM.
/// Unlisted passives are constant. R/C gradients refer to nominal values.
pub fn aging_adjoint_with_passives(
    block: &Block,
    law: &AgingLaw,
    analysis: Analysis,
    workers: usize,
    passives: &[PassiveTemperature],
) -> Result<AgingResult> {
    let rates = law.rates()?;
    analysis.validate(block.nodes)?;
    if !(1..=256).contains(&workers) {
        return Err(error("aging requires 1 to 256 workers"));
    }
    let mut bound = Cow::Borrowed(block);
    let mut scales = BTreeMap::new();
    for &passive in passives {
        if scales.contains_key(&passive.device) {
            return Err(error("duplicate aging passive temperature law"));
        }
        scales.insert(
            passive.device,
            passive.bind(bound.to_mut(), law.temperature_k)?,
        );
    }
    let block = bound.as_ref();
    let models = transistors(block, law.temperature_k)?;
    let selected = if let Analysis::DcWithStress { device, .. } = analysis {
        if law.lifetime_s <= 0. {
            return Err(error("lifetime derivative requires a positive lifetime"));
        }
        Some(
            models
                .iter()
                .position(|m| m.device == device)
                .ok_or_else(|| error("aging stress device must be a MOS1"))?,
        )
    } else {
        None
    };
    let mut solves = SolveCounts::default();
    let (fresh, reference) = record(assemble(block, &models)?, analysis, workers, &mut solves)?;
    let mut aged_models = models.clone();
    let mut degradation = aged_models
        .iter_mut()
        .map(|mos| law.degrade(&rates, &fresh, mos))
        .collect::<Result<Vec<_>>>()?;
    let (eol, objective) = record(
        assemble(block, &aged_models)?,
        analysis,
        workers,
        &mut solves,
    )?;
    let metrics = Metrics::new(fresh.value, eol.value)?;
    let [aged_w] = eol.reverse([objective], &mut solves)?;
    let aged = mos_gradients(&aged_models, &eol, &aged_w, workers)?;
    let (stress, explicit) = law.stress_pullback(&rates, &fresh, &models, &aged)?;
    // Two unit objectives on the selected transistor share the fresh LU
    // with the circuit objectives. The KP shift is a fraction of fresh KP.
    let (fresh_w, feedback_w, shifts) = if let Some(i) = selected {
        let mos = &models[i];
        let seed = |axis, scale| {
            let mut unit = [0.; 6];
            unit[axis] = scale;
            law.stress_pullback(&rates, &fresh, std::slice::from_ref(mos), &[unit])
        };
        let (bti, bti_direct) = seed(VTH, 1.)?;
        let (hci, hci_direct) = seed(KP, mos.model.kp.recip())?;
        let [base, feedback, bti_w, hci_w] =
            fresh.reverse([reference, stress, bti, hci], &mut solves)?;
        let partials = |weights: &Weights, direct: Local| -> Result<_> {
            let mut local = mos_gradients(&models, &fresh, weights, workers)?;
            for (v, d) in local[i].iter_mut().zip(direct) {
                *v += d;
            }
            Ok(local)
        };
        let bti = partials(&bti_w, bti_direct[0])?;
        let hci = partials(&hci_w, hci_direct[0])?;
        (base, feedback, Some([(bti, bti_w), (hci, hci_w)]))
    } else {
        let [base, feedback] = fresh.reverse([reference, stress], &mut solves)?;
        (base, feedback, None)
    };
    let baseline = mos_gradients(&models, &fresh, &fresh_w, workers)?;
    let feedback = mos_gradients(&models, &fresh, &feedback_w, workers)?;
    let mut gradients = Vec::new();
    let mut temperature = [0.; 3];
    let mut lifetime = 0.;
    for (i, mos) in models.iter().enumerate() {
        let (m, card, d) = (&mos.model, mos.card, mos.device);
        let budget = &mut degradation[i];
        let bti = aged[i][VTH] * budget.delta_vth;
        let hci = aged[i][KP] * m.kp * budget.delta_kp_over_kp;
        budget.impact = bti + hci;
        // Fresh bias is independent of lifetime. Each EOL shift scales
        // with its own power of time, including when a prefactor is zero.
        lifetime += law.n * bti + law.n_hci * hci;
        if !budget.impact.is_finite() {
            return Err(error("non-finite aging attribution"));
        }
        let sign = polarity(m);
        // dKP_aged/dKP_nom has both the temperature scale and the retained
        // fraction. d(fraction) already has a factor of KP_fresh. The thermal
        // partial of KP_aged itself used the degraded mobility above.
        let scale = m.kp / card.kp;
        let axes = [
            (Parameter::Width(d), card.w, 1.),
            (Parameter::Length(d), card.l, 1.),
            (Parameter::Multiplier(d), card.multiplier, 1.),
            (Parameter::Vto(d), sign * card.vth, sign),
            (Parameter::Kp(d), card.kp, scale),
        ];
        for (k, (axis, nominal, chain)) in axes.into_iter().enumerate() {
            let retained = if k == KP {
                1. + budget.delta_kp_over_kp
            } else {
                1.
            };
            let mut gradient = Gradient::new(
                axis,
                nominal,
                [
                    baseline[i][k] * chain,
                    (aged[i][k] * retained + explicit[i][k]) * chain,
                    feedback[i][k] * chain,
                ],
            )?;
            if let Some(shifts) = &shifts {
                gradient.set_stress(shifts.each_ref().map(|(g, _)| g[i][k] * chain))?;
            }
            gradients.push(gradient);
        }
        temperature[0] += baseline[i][TEMP];
        temperature[1] += aged[i][TEMP] + explicit[i][TEMP];
        temperature[2] += feedback[i][TEMP];
    }
    let temp_index = gradients.len();
    let sweeps = [(&fresh, &fresh_w), (&eol, &aged_w), (&fresh, &feedback_w)];
    let (linear_temp, stress_temp) = if let (Some(i), Some(shifts)) = (selected, &shifts) {
        let t = law.lifetime_s;
        let mut time = Gradient::new(Parameter::LifetimeS, t, [0., lifetime / t, 0.])?;
        time.set_stress([
            law.n * degradation[i].delta_vth / t,
            law.n_hci * degradation[i].delta_kp_over_kp / t,
        ])?;
        gradients.push(time);
        let all = [
            sweeps[0],
            sweeps[1],
            sweeps[2],
            (&fresh, &shifts[0].1),
            (&fresh, &shifts[1].1),
        ];
        let [a, b, c, dv, dk] =
            linear_gradients(block, &scales, all, |p, v, [a, b, c, dv, dk]| {
                let mut g = Gradient::new(p, v, [a, b, c])?;
                g.set_stress([dv, dk])?;
                gradients.push(g);
                Ok(())
            })?;
        let [bt, hc] = shifts
            .each_ref()
            .map(|(g, _)| g.iter().map(|v| v[TEMP]).sum::<f64>());
        ([a, b, c], Some([bt + dv, hc + dk]))
    } else {
        let dt = linear_gradients(block, &scales, sweeps, |p, v, values| {
            gradients.push(Gradient::new(p, v, values)?);
            Ok(())
        })?;
        (dt, None)
    };
    for (total, linear) in temperature.iter_mut().zip(linear_temp) {
        *total += linear;
    }
    let mut temp = Gradient::new(Parameter::TemperatureK, law.temperature_k, temperature)?;
    if let Some(stress) = stress_temp {
        temp.set_stress(stress)?;
    }
    gradients.insert(temp_index, temp);
    let mut ranked: Vec<_> = degradation.iter().collect();
    ranked.sort_by(|a, b| b.impact.abs().total_cmp(&a.impact.abs()));
    let culprits = ranked.into_iter().map(|d| d.device).collect();
    Ok(AgingResult {
        metrics,
        degradation,
        culprits,
        gradients,
        solves,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PulseWaveform;
    use CrossingDirection::{Falling, Rising};
    use Device::{Capacitor, Resistor, Voltage};

    const PS: f64 = 1e-12;

    fn inverter_chain() -> (Block, AgingLaw, Analysis) {
        let [vdd, rail, input, a, b, out] = [0, 1, 2, 3, 4, 5].map(Node);
        let mut devices = vec![
            Voltage(vdd, GROUND, Source::Dc(1.24)),
            Voltage(
                input,
                GROUND,
                Source::Pulse(PulseWaveform {
                    lo: 0.112,
                    hi: 1.13,
                    delay: 10.1 * PS,
                    rise: 37. * PS,
                    fall: 30. * PS,
                    width: 350. * PS,
                    period: 700. * PS,
                }),
            ),
            Resistor(vdd, rail, 58.),
            Capacitor(rail, GROUND, 53e-15),
        ];
        for (stage, (gate, drain)) in [(input, a), (a, b), (b, out)].into_iter().enumerate() {
            let taper = 1. + 0.35 * stage as f64;
            for (kind, source, kp, w, vth) in [
                (MosType::Nmos, GROUND, 2.85e-4, 1.2e-6, 0.365),
                (MosType::Pmos, rail, 1.27e-4, 2.4e-6, 0.382),
            ] {
                devices.push(Device::Mos1(Box::new(Mos1 {
                    vth,
                    kp,
                    w: w * taper,
                    l: 0.19e-6,
                    lambda: 0.064,
                    gamma: 0.22,
                    cox: 5e-3,
                    cj: 0.52e-15,
                    multiplier: 1.15,
                    ..Mos1::new(kind, drain, gate, source, source)
                })));
            }
            devices.push(Capacitor(drain, GROUND, 6.1e-15 * taper));
            devices.push(Resistor(drain, GROUND, 42e3));
            devices.push(Resistor(drain, rail, 61e3));
        }
        let block = Block { nodes: 6, devices };
        let law = AgingLaw {
            lifetime_s: 10. * 365.25 * 86400.,
            temperature_k: 346.15,
            a_bti: 0.045,
            ea_ev: 0.13,
            gamma: 2.3,
            n: 0.21,
            a_hci: 16.,
            vds_min: 0.27,
            beta: 2.1,
            n_hci: 0.21,
        };
        let analysis = Analysis::Delay {
            trigger: Edge {
                node: input,
                threshold: 0.54,
                direction: Rising,
            },
            target: Edge {
                node: out,
                threshold: 0.56,
                direction: Falling,
            },
            step_s: 0.8 * PS,
            stop_s: 175. * PS,
            stress_window: Some([16.2 * PS, 135. * PS]),
        };
        (block, law, analysis)
    }

    #[test]
    fn deterministic_budget_and_fail_closed_guards() -> Result<()> {
        let (block, law, analysis) = inverter_chain();
        let one = aging_adjoint(&block, &law, analysis, 1)?;
        let four = aging_adjoint(&block, &law, analysis, 4)?;
        println!(
            "aging 1T == 4T {} {:?} {:?}",
            one.sha256(),
            one.metrics,
            one.solves
        );
        assert_eq!(one, four);
        assert_eq!(one.sha256(), four.sha256());
        assert_eq!(one.degradation.len(), 6);
        assert_eq!(one.culprits.len(), 6);
        let mut previous = f64::INFINITY;
        for &i in &one.culprits {
            let d = one.degradation.iter().find(|d| d.device == i).unwrap();
            assert!(d.impact.abs() <= previous);
            previous = d.impact.abs();
        }
        for d in &one.degradation {
            let Device::Mos1(m) = &block.devices[d.device] else {
                unreachable!()
            };
            let op = m
                .as_ref()
                .clone()
                .at_temperature(law.temperature_k - 273.15);
            assert_eq!(d.vto_aged, polarity(m) * (op.vth + d.delta_vth));
            assert_eq!(d.kp_aged, op.kp * (1. + d.delta_kp_over_kp));
            assert!(d.delta_vth > 0. && d.delta_kp_over_kp < 0. && d.kp_aged > 0.);
        }
        let invalid = |bad: AgingLaw, reason: &str| {
            let e = aging_adjoint(&block, &bad, analysis, 1).unwrap_err();
            assert!(e.to_string().contains(reason), "{e}");
        };
        invalid(
            AgingLaw {
                lifetime_s: -1.,
                ..law
            },
            "lifetime",
        );
        invalid(
            AgingLaw {
                temperature_k: 0.,
                ..law
            },
            "temperature",
        );
        invalid(
            AgingLaw {
                temperature_k: f64::NAN,
                ..law
            },
            "temperature",
        );
        invalid(AgingLaw { a_bti: -0.5, ..law }, "A_bti");
        invalid(AgingLaw { a_hci: -1., ..law }, "A_hci");
        invalid(AgingLaw { beta: -1., ..law }, "exponent");
        invalid(
            AgingLaw {
                vds_min: -0.5,
                ..law
            },
            "Vds_min",
        );
        invalid(AgingLaw { a_hci: 1e10, ..law }, "kp_aged");
        let mut bad_window = analysis;
        if let Analysis::Delay { stress_window, .. } = &mut bad_window {
            *stress_window = Some([-PS, PS]);
        }
        assert!(aging_adjoint(&block, &law, bad_window, 1).is_err());
        let mut unsupported = block.clone();
        unsupported
            .devices
            .push(Device::Diode(Node(2), GROUND, 1e-15, 0.026));
        let e = aging_adjoint(&unsupported, &law, analysis, 1).unwrap_err();
        assert!(e.to_string().contains("unsupported device"));
        Ok(())
    }

    #[test]
    fn divider_and_pmos_temperature_match_central_differences() -> Result<()> {
        let [vdd, out, gate] = [0, 1, 2].map(Node);
        let divider = Block {
            nodes: 2,
            devices: vec![
                Voltage(vdd, GROUND, Source::Dc(1.)),
                Resistor(vdd, out, 1e3),
                Resistor(out, GROUND, 1e3),
                Device::Mos1(Box::new(Mos1 {
                    vth: 0.4,
                    kp: 1e-4,
                    w: 1e-6,
                    l: 1e-6,
                    ..Mos1::level1(MosType::Nmos, [out, GROUND, GROUND, GROUND])
                })),
            ],
        };
        let amplifier = Block {
            nodes: 3,
            devices: vec![
                Voltage(vdd, GROUND, Source::Dc(1.2)),
                Resistor(out, GROUND, 1e3),
                Voltage(gate, GROUND, Source::Dc(0.16)),
                Device::Mos1(Box::new(Mos1 {
                    vth: 0.37,
                    kp: 2e-4,
                    w: 3e-6,
                    l: 0.5e-6,
                    lambda: 0.04,
                    ..Mos1::level1(MosType::Pmos, [out, gate, vdd, vdd])
                })),
            ],
        };
        let analysis = Analysis::DcWithStress {
            output: out,
            device: 3,
        };
        let (_, mut law, _) = inverter_chain();
        law.a_hci = 1.;
        // The two dividers both present 1160 ohms at 67 C but have
        // different slopes. The PMOS load reverses the fresh slope's sign.
        for (block, temp_c, tc1, tc2) in [
            (&divider, 67., 0.004, 0.),
            (&divider, 67., 0.0032, 2e-5),
            (&amplifier, 85., 0.002, 4e-6),
        ] {
            law.temperature_k = temp_c + 273.15;
            let tc = PassiveTemperature {
                device: 1,
                tnom_c: 27.,
                tc1,
                tc2,
            };
            let run = |n| aging_adjoint_with_passives(block, &law, analysis, n, &[tc]);
            let one = run(1)?;
            for n in [4, 8] {
                assert_eq!(one.sha256(), run(n)?.sha256());
            }
            let gradient = |p| one.gradients.iter().find(|g| g.parameter == p).unwrap();
            let temp = gradient(Parameter::TemperatureK);
            let d = temp.derivative;
            let stress = temp.stress.unwrap();
            let r = gradient(Parameter::Resistance(1));
            assert_eq!(r.nominal, 1e3);
            // Rebuild the effective card independently at each perturbed T.
            let forward = |delta: f64, nominal: f64| -> Result<_> {
                let mut effective = block.clone();
                let Resistor(_, _, ohms) = &mut effective.devices[1] else {
                    unreachable!()
                };
                let dt = temp_c + delta - 27.;
                *ohms = nominal * (1. + tc1 * dt + tc2 * dt * dt);
                let shifted = AgingLaw {
                    temperature_k: law.temperature_k + delta,
                    ..law
                };
                let result = aging_adjoint(&effective, &shifted, analysis, 1)?;
                let m = result.metrics;
                let damage = &result.degradation[0];
                Ok([
                    m.fresh,
                    m.eol,
                    m.shift,
                    damage.delta_vth,
                    damage.delta_kp_over_kp,
                ])
            };
            let h = 1e-3;
            let (plus, minus) = (forward(h, 1e3)?, forward(-h, 1e3)?);
            for (j, actual) in [
                d.fresh,
                d.eol,
                d.shift,
                stress.delta_vth,
                stress.delta_kp_over_kp,
            ]
            .into_iter()
            .enumerate()
            {
                let fd = (plus[j] - minus[j]) / (2. * h);
                assert!(
                    (actual - fd).abs() < 1e-13 + 1e-7 * fd.abs(),
                    "T={temp_c} metric {j}, adjoint={actual:e}, FD={fd:e}"
                );
            }
            let fd = (forward(0., 1e3 + h)?[0] - forward(0., 1e3 - h)?[0]) / (2. * h);
            assert!((r.derivative.fresh / fd - 1.).abs() < 1e-7);
            if temp_c == 67. {
                // Allow the small leakage slope of the off MOS.
                let ideal = -1e6 * (tc1 + 80. * tc2) / 2160_f64.powi(2);
                assert!((d.fresh - ideal).abs() < 2e-10);
            } else {
                assert!(d.fresh > 0. && d.eol < 0.);
            }
        }
        Ok(())
    }

    #[test]
    fn switching_temperature_includes_linear_charge_and_stress_feedback() -> Result<()> {
        let (block, law, analysis) = inverter_chain();
        let tc = PassiveTemperature {
            device: 3,
            tnom_c: 25.,
            tc1: 0.002,
            tc2: 1e-5,
        };
        let run = |passives: &[PassiveTemperature], n| {
            aging_adjoint_with_passives(&block, &law, analysis, n, passives)
        };
        let result = run(&[tc], 1)?;
        for n in [4, 8] {
            assert_eq!(result.sha256(), run(&[tc], n)?.sha256());
        }
        let d = result
            .gradients
            .iter()
            .find(|g| g.parameter == Parameter::TemperatureK)
            .unwrap()
            .derivative;
        let forward = |h| {
            let mut effective = block.clone();
            let mut shifted = law;
            shifted.temperature_k += h;
            let dt = shifted.temperature_k - 273.15 - tc.tnom_c;
            let Capacitor(_, _, c) = &mut effective.devices[3] else {
                unreachable!()
            };
            *c *= 1. + tc.tc1 * dt + tc.tc2 * dt * dt;
            oracle(&effective, &shifted, analysis)
        };
        let h = 1e-3;
        let (plus, minus) = (forward(h)?, forward(-h)?);
        for (i, actual) in [d.fresh, d.eol, d.shift].into_iter().enumerate() {
            let fd = (plus[i] - minus[i]) / (2. * h);
            assert!(
                (actual / fd - 1.).abs() < 1e-6,
                "adjoint={actual:e}, FD={fd:e}"
            );
        }
        assert!(run(&[tc, tc], 1).is_err());
        for bad in [
            PassiveTemperature { device: 0, ..tc },
            PassiveTemperature { device: 4, ..tc },
            PassiveTemperature { tc1: -1., ..tc },
            PassiveTemperature {
                tc2: f64::NAN,
                ..tc
            },
        ] {
            assert!(run(&[bad], 1).is_err());
        }
        Ok(())
    }

    #[test]
    fn dc_saturated_amplifier_and_zero_lifetime() -> Result<()> {
        let (_, mut law, _) = inverter_chain();
        law.temperature_k = 300.15;
        let [vdd, gate, out] = [0, 1, 2].map(Node);
        let mos = Mos1 {
            vth: 0.37,
            kp: 2e-4,
            w: 3e-6,
            l: 0.5e-6,
            multiplier: 1.2,
            lambda: 0.04,
            gmin: 0.,
            isat: 0.,
            ..Mos1::level1(MosType::Nmos, [out, gate, GROUND, GROUND])
        };
        let block = Block {
            nodes: 3,
            devices: vec![
                Voltage(vdd, GROUND, Source::Dc(1.2)),
                Voltage(gate, GROUND, Source::Dc(0.82)),
                Resistor(vdd, out, 900.),
                Device::Mos1(Box::new(mos)),
            ],
        };
        let analysis = Analysis::Dc { output: out };
        let result = aging_adjoint(&block, &law, analysis, 1)?;
        assert_eq!(result.solves.transpose_solves, 3);
        // In saturation Id = c*(1 + lambda*Vout). The resistive load
        // determines Vout explicitly at both ages.
        let closed = |vg: f64| {
            let vo = |vth: f64, kp: f64| {
                let c = 0.5 * kp * 1.2 * 6. * (vg - vth).powi(2);
                (1.2 - 900. * c) / (1. + 900. * 0.04 * c)
            };
            let fresh = vo(0.37, 2e-4);
            let dv = law.a_bti
                * (-law.ea_ev / (KB_EV * law.temperature_k)).exp()
                * (1. + (vg - 0.37).exp()).ln().powf(law.gamma)
                * law.lifetime_s.powf(law.n);
            let loss = law.a_hci * (1.2 - fresh) / (900. * 1.2)
                * (1. + (fresh - law.vds_min).exp()).ln().powf(law.beta)
                * law.lifetime_s.powf(law.n_hci);
            vo(0.37 + dv, 2e-4 * (1. - loss))
        };
        assert!((result.metrics.eol - closed(0.82)).abs() < 1e-12);
        let gate_grad = result
            .gradients
            .iter()
            .find(|g| g.parameter == Parameter::SourceLevel(1, 0))
            .unwrap();
        let fd = (closed(0.82 + 1e-6) - closed(0.82 - 1e-6)) / 2e-6;
        assert!((gate_grad.derivative.eol / fd - 1.).abs() < 1e-7);
        law.lifetime_s = 0.;
        let zero = aging_adjoint(&block, &law, analysis, 1)?;
        assert_eq!(zero.metrics.shift, 0.);
        assert!(zero.gradients.iter().all(|g| g.derivative.shift == 0.));
        Ok(())
    }

    // Independent forward-only oracle. Start from the perturbed nominal cards,
    // rebind at temperature, integrate raw terminal flows, then rebuild from
    // shifted nominal cards. Locate the two roots by dense-output bisection.
    fn oracle(block: &Block, law: &AgingLaw, analysis: Analysis) -> Result<[f64; 3]> {
        let Analysis::Delay {
            trigger,
            target,
            step_s,
            stop_s,
            stress_window: Some([start, end]),
        } = analysis
        else {
            panic!("expected switching stress");
        };
        let build = |shifts: &[(f64, f64)]| -> Result<Simulator> {
            let mut b = CircuitBuilder::new();
            b.set_newton_tolerances(1e-12, 1e-16, 1e-13)?;
            b.temp_c = Some(law.temperature_k - 273.15);
            for i in 0..block.nodes {
                b.node(&format!("node{i}"));
            }
            let mut index = 0;
            for device in &block.devices {
                match device {
                    Voltage(p, n, drive) => {
                        b.voltage(*p, *n, drive.clone());
                    }
                    Resistor(p, n, r) => b.resistor(*p, *n, *r),
                    Capacitor(p, n, c) => b.capacitor(*p, *n, *c),
                    Device::Mos1(card) => {
                        let mut m = card.as_ref().clone();
                        if let Some(&(dv, loss)) = shifts.get(index) {
                            m.vth += dv;
                            m.kp *= 1. - loss;
                        }
                        b.mos1(m);
                        index += 1;
                    }
                    _ => panic!("unexpected inverter-chain element"),
                }
            }
            Simulator::new(
                b.build()?,
                Config {
                    method: Method::TrBdf2,
                    initial_step: step_s,
                    max_step: step_s,
                    adaptive: false,
                    rtol: 1e-12,
                    atol: 1e-13,
                    ..Config::default()
                },
                vec![],
                true,
            )
        };
        let mut sim = build(&[])?;
        let models: Vec<_> = sim.circuit.mos_models().cloned().collect();
        let mut integrals = vec![(0., 0.); models.len()];
        let mut values = [0.; 3];
        let mut stamp = LocalStamp::default();
        for (pass, value) in values[..2].iter_mut().enumerate() {
            let mut times = [None, None];
            for limit in [start, end, stop_s] {
                while sim.time < limit {
                    let (step, _) = sim.step(limit)?;
                    for (edge, time) in [trigger, target].into_iter().zip(&mut times) {
                        let above = |u| step.node_at(edge.node, u) >= edge.threshold;
                        let rising = edge.direction == Rising;
                        if time.is_none() && above(0.) != rising && above(1.) == rising {
                            let (mut lo, mut hi) = (0., 1.);
                            for _ in 0..55 {
                                let mid = 0.5 * (lo + hi);
                                if above(mid) == rising {
                                    hi = mid;
                                } else {
                                    lo = mid;
                                }
                            }
                            *time = Some(step.time_at(hi));
                        }
                    }
                    if pass == 0 && limit == end {
                        for &(u, w) in step.weights() {
                            let dt = w * (step.end - step.start);
                            for (m, (b, h)) in models.iter().zip(&mut integrals) {
                                let x = m.terminals.map(|node| step.node_at(node, u));
                                m.flow(&x, &mut stamp);
                                let source = match m.kind {
                                    MosType::Nmos => x[0].min(x[2]),
                                    MosType::Pmos => x[0].max(x[2]),
                                };
                                let gate = (x[1] - source).abs() - m.vth;
                                let field = (x[0] - x[2]).abs() - law.vds_min;
                                *b += dt * (1. + gate.exp()).ln().powf(law.gamma);
                                *h += dt
                                    * (stamp.f[0] / m.multiplier).abs()
                                    * (1. + field.exp()).ln().powf(law.beta);
                            }
                        }
                    }
                }
            }
            *value = times[1].unwrap() - times[0].unwrap();
            if pass == 0 {
                let shifts = integrals
                    .iter()
                    .map(|(b, h)| {
                        (
                            law.a_bti
                                * (-law.ea_ev / (KB_EV * law.temperature_k)).exp()
                                * (b / (end - start))
                                * law.lifetime_s.powf(law.n),
                            law.a_hci * (h / (end - start)) * law.lifetime_s.powf(law.n_hci),
                        )
                    })
                    .collect::<Vec<_>>();
                sim = build(&shifts)?;
            }
        }
        values[2] = values[1] - values[0];
        Ok(values)
    }

    fn perturb(block: &mut Block, law: &mut AgingLaw, p: Parameter, delta: f64) {
        use Parameter::*;
        match p {
            Width(i) | Length(i) | Multiplier(i) | Vto(i) | Kp(i) => {
                let Device::Mos1(m) = &mut block.devices[i] else {
                    unreachable!()
                };
                match p {
                    Width(_) => m.w += delta,
                    Length(_) => m.l += delta,
                    Multiplier(_) => m.multiplier += delta,
                    Vto(_) => {
                        m.vth += if m.kind == MosType::Nmos {
                            delta
                        } else {
                            -delta
                        }
                    }
                    Kp(_) => m.kp += delta,
                    _ => unreachable!(),
                }
            }
            Resistance(i) | Capacitance(i) => match &mut block.devices[i] {
                Resistor(_, _, v) | Capacitor(_, _, v) => *v += delta,
                _ => unreachable!(),
            },
            SourceLevel(i, k) => match &mut block.devices[i] {
                Voltage(_, _, Source::Dc(v)) => *v += delta,
                Voltage(_, _, Source::Pulse(w)) if k == 0 => w.lo += delta,
                Voltage(_, _, Source::Pulse(w)) => w.hi += delta,
                _ => unreachable!(),
            },
            TemperatureK => law.temperature_k += delta,
            LifetimeS => law.lifetime_s += delta,
        }
    }

    #[test]
    fn ten_year_coupled_delay_two_step_central_fd() -> Result<()> {
        let (block, law, analysis) = inverter_chain();
        let result = aging_adjoint(&block, &law, analysis, 1)?;
        let m = result.metrics;
        assert!(m.fresh > 0. && m.eol > m.fresh && m.shift == m.eol - m.fresh);
        for (reference, actual) in oracle(&block, &law, analysis)?
            .into_iter()
            .zip([m.fresh, m.eol, m.shift])
        {
            assert!((actual / reference - 1.).abs() < 1e-10);
        }
        assert_eq!(result.gradients.len(), 45);
        let mut worst = [0_f64; 3];
        let mut ablation = 0_f64;
        for g in &result.gradients {
            let d = g.derivative;
            for relative_step in [2e-5, 1e-5] {
                let h = g.nominal.abs() * relative_step;
                let solve = |delta| {
                    let (mut circuit, mut aging) = (block.clone(), law);
                    perturb(&mut circuit, &mut aging, g.parameter, delta);
                    oracle(&circuit, &aging, analysis)
                };
                let (plus, minus) = (solve(h)?, solve(-h)?);
                for (j, actual) in [d.fresh, d.eol, d.shift].into_iter().enumerate() {
                    let fd = (plus[j] - minus[j]) / (2. * h);
                    let relative = (actual / fd - 1.).abs();
                    assert!(
                        relative <= 1e-6,
                        "{:?} metric {j}, h={h:e}, adjoint={actual:e}, FD={fd:e}, error={relative:e}",
                        g.parameter,
                    );
                    worst[j] = worst[j].max(relative);
                    if j == 2 && g.parameter == Parameter::SourceLevel(0, 0) {
                        ablation = (g.frozen_stress_ablation / fd - 1.).abs();
                        assert!(ablation >= 1. && g.frozen_stress_ablation.signum() != fd.signum());
                    }
                }
            }
        }
        println!("45 axes, worst relative errors {worst:?}, Vdd frozen_stress_ablation error {ablation:e}");
        assert!(ablation >= 1.);

        // Add independent load parameters without changing the state dimension.
        let mut wider = block.clone();
        wider
            .devices
            .extend((0..40).map(|_| Capacitor(Node(5), GROUND, 0.025e-15)));
        let extra = aging_adjoint(&wider, &law, analysis, 1)?;
        assert_eq!(extra.gradients.len(), result.gradients.len() + 40);
        assert_eq!(extra.solves, result.solves);
        // Double the number of independently aged transistors at fixed
        // total drive. Each now has its own damage history and five axes.
        let mut parallel = Vec::new();
        for device in &mut wider.devices {
            if let Device::Mos1(m) = device {
                m.multiplier *= 0.5;
                m.gmin *= 0.5;
                parallel.push(device.clone());
            }
        }
        wider.devices.extend(parallel);
        let doubled = aging_adjoint(&wider, &law, analysis, 4)?;
        assert_eq!(doubled.gradients.len(), 115);
        assert_eq!(doubled.degradation.len(), 12);
        assert_eq!(doubled.solves, result.solves);
        println!("45, 85 and 115 parameters yield {:?}", result.solves);
        assert_eq!(result.solves.forward_runs, 2);
        assert_eq!(result.solves.reverse_sweeps, 3);
        assert_eq!(
            2 * result.solves.transpose_solves,
            3 * result.solves.reverse_factorizations
        );
        Ok(())
    }
}
