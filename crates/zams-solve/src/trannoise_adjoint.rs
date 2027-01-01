//! Pathwise sensitivities of clocked white-noise transients.
//!
//! Each trial runs the ordinary simulator once. One reverse traversal carries
//! up to two right-hand sides through the same factorizations, independent of
//! the number of parameters. Storage is linear in accepted states per worker.
//! The mesh, source times, random counters and chosen crossing are held fixed.
//!
//! The columns cover R, C, DC/PWL/PULSE levels, registered linear gains,
//! standard diode IS/VT, depletion charge and TT, and intrinsic MOS1 W/L, signed
//! VTO, KP, lambda, multiplier and charge coefficients. Unnamed R/C and
//! diode cards have zero-based assembly indices. `temperature_k` is a common
//! increment to resistor and channel noise temperatures at fixed device laws.
//! A deck temperature sweep can additionally change those laws.
//!
//! The adjoint requires smooth white-only devices and regular charge
//! projections. Switch events, floating charge groups, delay history,
//! extrinsic MOS1 networks, native models and flicker are unsupported.

use super::sens::{diode_partials, Device, Stamp};
use crate::adjoint::{factor, step_linearize, Measurement, PencilLu, TransientObjective};
use crate::checkpoint_sens::MosPartial;
use crate::detmath;
use crate::linear::Matrix;
use crate::noise::{white_draws, NoiseCell};
use crate::{
    error, voltage, BranchPool, Circuit, Config, DenseStep, DiodeCapacitance, LocalStamp, Method,
    Node, Result, Simulator, Source, GAMMA, GROUND,
};
use std::{borrow::Cow, sync::Arc};
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};

pub use crate::adjoint::CrossingDirection;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// With cell duration dt = 1/(2 fmax), S is the one-sided current PSD.
/// Both conventions use the same draws and honor Config::noise_scale.
#[derive(Clone, Copy, Debug)]
pub enum Normalization {
    /// Zams clocked noise, variance S/(2 dt). Gives kT/C at equilibrium.
    OneSided,
    /// Variance S/dt, i.e. Johnson amplitude sqrt(4 kT G / dt).
    PerStep,
}

#[derive(Clone, Copy, Debug)]
pub struct NoiseStudy {
    /// Population size M, at least two. Trial zero replays the base seed.
    pub trials: usize,
    /// Parallel trials. All reductions are in absolute trial order.
    pub workers: usize,
    /// Last accepted endpoint in seconds, measured from DC at zero.
    pub stop: f64,
    pub normalization: Normalization,
    /// Linear interpolation of accepted voltages, right limit at interior knots.
    pub sample: Option<(Node, f64)>,
    /// First simple crossing on the integrator's dense interpolant.
    pub crossing: Option<(Node, f64, CrossingDirection)>,
}

#[derive(Debug, PartialEq)]
pub struct Gradient {
    pub parameter: String,
    pub nominal: f64,
    /// Total signed derivative of the population RMS about the sample mean.
    pub derivative: f64,
    /// Portion due to direct noise-amplitude dependence at fixed bias.
    /// Bias feedback is already included in the adjoint of the dynamics.
    pub amplitude: f64,
}

#[derive(Debug, PartialEq)]
pub struct NoiseMetric {
    pub mean: f64,
    /// Square root of the mean squared deviation, with divisor M.
    pub sigma: f64,
    pub gradients: Vec<Gradient>,
    /// Gradient indices in descending |nominal * derivative|, stable on ties.
    pub culprits: Vec<usize>,
}

#[derive(Debug, PartialEq)]
pub struct NoiseAdjoint {
    pub voltage: Option<NoiseMetric>,
    pub jitter: Option<NoiseMetric>,
    /// SHA-256 over trial count and both results in canonical little-endian order.
    pub sha256: String,
}

/// Run a fixed-grid TR-BDF2 ensemble using the configured white noise seed
/// and clock. Each failed trial invalidates the entire result.
pub fn analyze(circuit: &Circuit, config: &Config, study: NoiseStudy) -> Result<NoiseAdjoint> {
    if study.trials < 2 || study.workers == 0 {
        return Err(error(
            "noise adjoint needs at least two trials and one worker",
        ));
    }
    if !study.stop.is_finite()
        || study.stop <= 0.
        || (study.sample.is_none() && study.crossing.is_none())
    {
        return Err(error(
            "noise adjoint needs a positive horizon and a measurement",
        ));
    }
    if config.method != Method::TrBdf2
        || config.adaptive
        || config.uic
        || config.tral.is_some()
        || config.flight_record_path.is_some()
        || config.white_noise_seed.is_none()
    {
        return Err(error("noise adjoint requires seeded fixed-step TR-BDF2 from DC without TRAL or flight recording"));
    }
    let fmax = config
        .noise_fmax
        .ok_or_else(|| error("noise adjoint needs a noise clock"))?;
    NoiseCell::width(fmax)?;
    let mut config = config.clone();
    if matches!(study.normalization, Normalization::PerStep) {
        config.noise_scale *= std::f64::consts::SQRT_2;
    }
    if config.noise_scale == 0. {
        return Err(error("zero noise variance has no RMS derivative"));
    }
    config.osdi_workers = 1;
    config.backend = config.backend.limited_workers(1);
    let params = Parameters::new(circuit)?;
    let mut objectives = Vec::new();
    if let Some((node, time)) = study.sample {
        objectives.push(TransientObjective::Sample { node, time });
    }
    if let Some((node, threshold, direction)) = study.crossing {
        objectives.push(TransientObjective::Crossing {
            node,
            threshold,
            direction,
        });
    }
    let paths = BranchPool::map_sweep(
        study.trials,
        study.workers,
        || circuit.worker_clone(),
        |worker, index| {
            let cfg = config.clone().for_noise_trial(index as u64);
            let sim = Simulator::new(worker.clone(), cfg, vec![], true)?;
            trial(sim, study.stop, &objectives, &params)
        },
    )?;
    let voltage = study
        .sample
        .map(|_| reduce(&params, &paths, 0))
        .transpose()?;
    let jitter = study
        .crossing
        .map(|_| reduce(&params, &paths, objectives.len() - 1))
        .transpose()?;
    let sha256 = digest(study.trials, [&voltage, &jitter]);
    Ok(NoiseAdjoint {
        voltage,
        jitter,
        sha256,
    })
}

fn digest(trials: usize, metrics: [&Option<NoiseMetric>; 2]) -> String {
    let mut bytes = b"zams.trannoise-adjoint/1".to_vec();
    bytes.extend((trials as u64).to_le_bytes());
    for metric in metrics {
        bytes.push(u8::from(metric.is_some()));
        if let Some(m) = metric {
            bytes.extend(m.mean.to_le_bytes());
            bytes.extend(m.sigma.to_le_bytes());
            bytes.extend((m.gradients.len() as u64).to_le_bytes());
            for g in &m.gradients {
                bytes.extend((g.parameter.len() as u64).to_le_bytes());
                bytes.extend(g.parameter.as_bytes());
                bytes.extend(g.nominal.to_le_bytes());
                bytes.extend(g.derivative.to_le_bytes());
                bytes.extend(g.amplitude.to_le_bytes());
            }
            for &i in &m.culprits {
                bytes.extend((i as u64).to_le_bytes());
            }
        }
    }
    portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
}

struct Path {
    value: f64,
    dynamics: Vec<f64>,
    amplitude: Vec<f64>,
}

fn reduce(params: &Parameters, paths: &[Vec<Path>], index: usize) -> Result<NoiseMetric> {
    // Shift both the observable and its tangent by trial zero. This removes
    // large common offsets (e.g. latency) before any summation and gives an
    // exact zero for identical samples, even for non-power-of-two counts.
    let first = &paths[0][index];
    let count = paths.len() as f64;
    let rows = || paths.iter().map(|p| &p[index]);
    let offset = rows().map(|p| p.value - first.value).sum::<f64>() / count;
    let centered = |p: &Path| (p.value - first.value) - offset;
    let sigma = detmath::sqrt(rows().map(|p| detmath::powi(centered(p), 2)).sum::<f64>() / count);
    if !sigma.is_finite() || sigma <= 0. {
        return Err(error(
            "zero or non-finite noise variance has no RMS derivative",
        ));
    }
    let mut gradients = Vec::with_capacity(params.labels.len());
    for (i, (name, nominal)) in params.labels.iter().enumerate() {
        let mut dynamics = 0.;
        let mut amplitude = 0.;
        for p in rows() {
            let weight = centered(p) / sigma / count;
            dynamics += weight * (p.dynamics[i] - first.dynamics[i]);
            amplitude += weight * (p.amplitude[i] - first.amplitude[i]);
        }
        let derivative = dynamics + amplitude;
        if !derivative.is_finite() || !(nominal * derivative).is_finite() {
            return Err(error(format!("non-finite noise sensitivity for {name}")));
        }
        gradients.push(Gradient {
            parameter: name.clone(),
            nominal: *nominal,
            derivative,
            amplitude,
        });
    }
    let mut culprits: Vec<_> = (0..gradients.len()).collect();
    let score = |i: usize| (gradients[i].nominal * gradients[i].derivative).abs();
    culprits.sort_by(|&a, &b| score(b).total_cmp(&score(a)));
    Ok(NoiseMetric {
        mean: first.value + offset,
        sigma,
        gradients,
        culprits,
    })
}

type Pair = (Node, Node);
type Weights = (f64, f64);

// Intrinsic white-noise partials precede the independent-copy multiplier.
// The device calls the signed VTO derivative vth0.
const MOS_NOISE_AXES: [&str; 5] = ["w", "l", "vth0", "kp", "lambda"];

fn checked_mos_partials(dp: &[(&str, f64)]) -> Result<[f64; MOS_NOISE_AXES.len()]> {
    if !dp.iter().map(|&(axis, _)| axis).eq(MOS_NOISE_AXES) {
        return Err(error("unexpected MOS1 noise partial axes"));
    }
    Ok(std::array::from_fn(|i| dp[i].1))
}

fn difference(x: &[f64], (p, n): Pair) -> f64 {
    voltage(x, p) - voltage(x, n)
}

fn weight(w: &[Weights], row: Node) -> Weights {
    if row == GROUND {
        (0., 0.)
    } else {
        w[row.0]
    }
}

fn contract(w: &[Weights], (p, n): Pair, df: f64, dq: f64) -> f64 {
    let (fp, qp) = weight(w, p);
    let (fn_, qn) = weight(w, n);
    (fp - fn_) * df + (qp - qn) * dq
}

// Resolve once in assembly order. The first columns are exactly the
// resistor stream indices, including quiet or shorted sources.
struct Parameters {
    labels: Vec<(String, f64)>,
    linear: Vec<Stamp>,
    sources: Vec<usize>,
    diodes: Vec<(usize, DiodeCapacitance)>,
    channels: Vec<(usize, Vec<MosPartial>)>,
    temperature: usize,
}

impl Parameters {
    fn new(c: &Circuit) -> Result<Self> {
        c.check_checkpointed_adjoint()?;
        let core = &c.core;
        let positive = |t: f64| t.is_finite() && t > 0.;
        if !positive(core.temperature)
            || core.resistor_temperatures.values().any(|&t| !positive(t))
            || core
                .mos1_group
                .iter()
                .any(|(_, m)| !positive(m.tnom.unwrap_or(27.) + 273.15))
        {
            return Err(error(
                "noise temperature must be finite and positive in kelvin",
            ));
        }
        if core.devices.len() != core.diode_charge_count + core.mos1_group.len()
            || !core.layouts.is_empty()
            || !core.inductors.is_empty()
            || !core.groups.is_empty()
            || !core.shorts.is_empty()
            || !core.smooth.is_empty()
            || !core.norton_ports.is_empty()
            || !c.drivers.is_empty()
            || !c.event_bindings.is_empty()
            || !c.transitions.is_empty()
            || !c.channels.is_empty()
            || !core.temperature_rows.is_empty()
            || core.has_behavioral_sources
            || c.has_diode_flicker()
            || core.resistor_models.values().any(|m| m.kf != 0.)
            || core
                .mos1_group
                .iter()
                .any(|(_, m)| m.kf != 0. || !positive(m.kp))
            || core.diodes.iter().any(|d| d.breakdown.is_some())
        {
            return Err(error(
                "unsupported device, projection or spectrum for noise adjoint",
            ));
        }

        // Include unnamed CircuitBuilder elements as well as named deck cards.
        let nr = core.resistors.len();
        let mut devices: Vec<_> = core
            .resistors
            .iter()
            .enumerate()
            .map(|(i, &(_, _, r))| (format!("r[{i}]"), Device::Resistor(i, r, 1.)))
            .chain((0..core.capacitors.len()).map(|i| (format!("c[{i}]"), Device::Capacitor(i))))
            .collect();
        let mut diode_cards = vec![None; core.diodes.len()];
        let mut names = vec![None; core.sources.len()];
        for (name, source) in &core.named_sources {
            names[source.index] = Some(name.as_str());
        }
        let mut mos_names = vec![None; core.devices.len()];
        for entry @ (name, device) in &core.sens_devices {
            match device {
                Device::Resistor(i, ..) | Device::DiodeSeries(i, _) => devices[*i] = entry.clone(),
                Device::Capacitor(i) => devices[nr + i] = entry.clone(),
                Device::Gain { .. } => devices.push(entry.clone()),
                Device::Source { index, .. } => names[*index] = Some(name.as_str()),
                Device::Diode { index, cap } => diode_cards[*index] = Some((name.clone(), *cap)),
                Device::Mos1(_, None, stamps)
                    if stamps.series.is_empty() && stamps.junctions == 0 =>
                {
                    mos_names[stamps.channel] = Some(name);
                }
                _ => return Err(error(format!("unsupported noise adjoint device {name}"))),
            }
        }
        let parts = c.hb_linear_partials(devices.iter())?;
        let mut labels = parts.labels;
        let mut sources = Vec::new();
        for (i, (_, _, source)) in core.sources.iter().enumerate() {
            let name = names[i].map_or_else(|| format!("source[{i}]"), str::to_owned);
            sources.push(labels.len());
            match source {
                Source::Dc(v) => labels.push((format!("{name}.dc"), *v)),
                Source::Pwl(points)
                    if !points.is_empty() && points.windows(2).all(|p| p[0].0 < p[1].0) =>
                {
                    for (j, &(_, v)) in points.iter().enumerate() {
                        labels.push((format!("{name}.v[{j}]"), v));
                    }
                }
                Source::Pulse(p) if p.rise > 0. && p.fall > 0. => {
                    labels.push((format!("{name}.lo"), p.lo));
                    labels.push((format!("{name}.hi"), p.hi));
                }
                _ => return Err(error(format!("unsupported noise adjoint source {name}"))),
            }
            if !matches!(source, Source::Dc(_)) && core.explicit_bias(i).is_some() {
                return Err(error(
                    "separate source DC bias is unsupported by noise adjoint",
                ));
            }
        }
        let mut diodes = Vec::new();
        for (i, (d, card)) in core.diodes.iter().zip(diode_cards).enumerate() {
            if card.is_none() && d.charge_device.is_some() {
                return Err(error("missing diode charge sensitivity card"));
            }
            let (name, cap) = card.unwrap_or_else(|| (format!("d[{i}]"), Default::default()));
            if cap.tt != 0. {
                labels.push((format!("{name}.tt"), cap.tt));
            }
            diodes.push((labels.len(), cap));
            for (axis, value, _) in diode_partials(d, 0., cap) {
                labels.push((format!("{name}.{axis}"), value));
            }
        }
        let mut channels = Vec::new();
        for (i, m) in &core.mos1_group {
            let name = mos_names[*i].ok_or_else(|| error("missing MOS1 sensitivity card"))?;
            let first = labels.len();
            let mut partials = Vec::new();
            for axis in MOS_NOISE_AXES
                .into_iter()
                .chain(["m", "cox", "cgdo", "cgso", "cgbo"])
            {
                let axis = if axis == "vth0" { "vto" } else { axis };
                let p = MosPartial::new(m, None, axis, m.multiplier)
                    .ok_or_else(|| error("unsupported MOS1 sensitivity"))?;
                labels.push((format!("{name}.{axis}"), p.nominal));
                partials.push(p);
            }
            channels.push((first, partials));
        }
        let temperature = labels.len();
        labels.push(("temperature_k".into(), core.temperature));
        if labels.iter().any(|(_, v)| !v.is_finite()) {
            return Err(error("non-finite noise adjoint parameter"));
        }
        Ok(Self {
            labels,
            linear: parts.stamps,
            sources,
            diodes,
            channels,
            temperature,
        })
    }

    /// Contract one pair of flow and charge multipliers with every local stamp.
    fn contract(&self, c: &Circuit, t: f64, x: &[f64], flags: u32, w: &[Weights], out: &mut [f64]) {
        for s in &self.linear {
            let v = difference(x, s.control);
            out[s.param] += contract(w, s.rows, s.g * v, s.c * v);
        }
        for (&j, &(p, n, ref src)) in self.sources.iter().zip(&c.core.sources) {
            let gain = contract(w, (p, n), -1., 0.);
            match src {
                Source::Dc(_) => out[j] += gain,
                Source::Pulse(pulse) => {
                    let hi = Source::Pulse(crate::PulseWaveform {
                        lo: 0.,
                        hi: 1.,
                        ..*pulse
                    })
                    .value(t);
                    out[j] += gain * (1. - hi);
                    out[j + 1] += gain * hi;
                }
                Source::Pwl(points) => {
                    let k = points.partition_point(|&(time, _)| time <= t);
                    if k == 0 || k == points.len() {
                        out[j + k.saturating_sub(1)] += gain;
                    } else {
                        let f = (t - points[k - 1].0) / (points[k].0 - points[k - 1].0);
                        out[j + k - 1] += gain * (1. - f);
                        out[j + k] += gain * f;
                    }
                }
                _ => unreachable!(),
            }
        }
        for (&(j, cap), d) in self.diodes.iter().zip(&c.core.diodes) {
            let v = difference(x, (d.p, d.n));
            if cap.tt != 0. {
                // Q_diffusion = TT * (I_junction + GMIN * V).
                let dq = d.current(x) + (d.gmin_cap / cap.tt) * v;
                out[j - 1] += contract(w, (d.p, d.n), 0., dq);
            }
            for (i, (_, _, part)) in diode_partials(d, v, cap).enumerate() {
                out[j + i] += contract(w, (d.p, d.n), -part.rhs, part.q);
            }
        }
        let mut stamp = LocalStamp::default();
        for ((j, parts), (_, m)) in self.channels.iter().zip(&c.core.mos1_group) {
            for (i, part) in parts.iter().enumerate() {
                part.evaluate(t, x, flags, &mut stamp);
                for (k, &row) in m.terminals.iter().enumerate() {
                    let (wf, wq) = weight(w, row);
                    out[j + i] += wf * stamp.f[k] + wq * stamp.q[k];
                }
            }
        }
    }
}

struct Frame {
    step: DenseStep,
    /// Incoming bias used by NoiseCell, before its algebraic projection.
    freeze: Option<Arc<[f64]>>,
}

struct Lane {
    path: Path,
    bracket: usize,
    node: Node,
    seed: [f64; 3],
    rhs: Vec<f64>,
    middle: Vec<f64>,
    held: Vec<f64>,
}

impl Lane {
    fn new(
        objective: TransientObjective,
        measurement: Measurement,
        frames: &[Frame],
        n: usize,
        p: usize,
    ) -> Result<Self> {
        let value = measurement.value()?;
        // Seed just the observed interval. At a clock edge the incoming
        // endpoint and the projected outgoing state can be different.
        let (node, bracket) = match objective {
            TransientObjective::Sample { node, time } => (
                node,
                frames
                    .partition_point(|f| f.step.end <= time)
                    .min(frames.len() - 1),
            ),
            TransientObjective::Crossing { node, .. } => {
                // A root just inside a step may round to its start time.
                // The nonzero interior weight identifies the actual bracket.
                let bracket = frames
                    .iter()
                    .position(|f| measurement.stage_seed(f.step.start).is_some())
                    .unwrap_or_else(|| frames.partition_point(|f| f.step.end < value));
                (node, bracket)
            }
            _ => unreachable!(),
        };
        let s = &frames[bracket].step;
        let mut rhs = vec![0.; n];
        measurement.seed(None, s.start, Some(s.end), &mut rhs);
        let start = rhs[node.0];
        let mid = measurement.stage_seed(s.start).map_or(0., |(_, w, _)| w);
        measurement.seed(Some(s.start), s.end, None, &mut rhs);
        let end = rhs[node.0];
        rhs[node.0] = 0.;
        Ok(Self {
            path: Path {
                value,
                dynamics: vec![0.; p],
                amplitude: vec![0.; p],
            },
            bracket,
            node,
            seed: [start, mid, end],
            rhs,
            middle: vec![0.; n],
            held: vec![0.; n],
        })
    }
}

fn record(
    sim: &mut Simulator,
    stop: f64,
    objectives: &[TransientObjective],
    columns: usize,
) -> Result<(Vec<Frame>, Vec<Lane>)> {
    let n = sim.x.len();
    let mut measurements = objectives
        .iter()
        .map(|&o| Measurement::new(o, 0., stop, n))
        .collect::<Result<Vec<_>>>()?;
    if !sim.at_initial_dc() || sim.circuit.initial_source_jump() {
        return Err(error(
            "noise adjoint requires an unprojected initial DC point",
        ));
    }
    let mut frames = Vec::new();
    while sim.time < stop {
        let freeze = sim.will_freeze_noise().then(|| sim.x.clone());
        if frames.is_empty() && freeze.is_none() {
            return Err(error("noise adjoint missing initial noise freeze"));
        }
        let (step, events) = sim.step(stop)?;
        if step.method != Method::TrBdf2
            || step.end <= step.start
            || !events.is_empty()
            || sim.circuit.floating_jump.is_some()
            || sim.x != step.last
            || sim
                .circuit
                .before_source_jump(step.start, step.end)
                .is_some()
        {
            return Err(error("unsupported event or stage in noise adjoint"));
        }
        for (&objective, measurement) in objectives.iter().zip(&mut measurements) {
            if let (
                Some(pre),
                TransientObjective::Crossing {
                    node, threshold, ..
                },
            ) = (&freeze, objective)
            {
                let (a, b) = (pre[node.0], step.first[node.0]);
                if a != b
                    && (a.min(b)..=a.max(b)).contains(&threshold)
                    && measurement.value().is_err()
                {
                    return Err(error("non-differentiable crossing at a noise jump"));
                }
            }
            measurement.observe_step(sim, &step, None)?;
        }
        frames.push(Frame { step, freeze });
    }
    let lanes = objectives
        .iter()
        .zip(measurements)
        .map(|(&o, m)| Lane::new(o, m, &frames, n, columns))
        .collect::<Result<Vec<_>>>()?;
    Ok((frames, lanes))
}

fn trial(
    mut sim: Simulator,
    stop: f64,
    objectives: &[TransientObjective],
    params: &Parameters,
) -> Result<Vec<Path>> {
    let dc = sim.x.clone();
    let n = dc.len();
    let (frames, mut lanes) = record(&mut sim, stop, objectives, params.labels.len())?;
    let c = &sim.circuit;
    let mut pencil = PencilLu::new();
    let mut work = vec![0.; n];
    let mut w = vec![(0., 0.); n];
    let b = 1. / (GAMMA * (2. - GAMMA));
    let project = c.has_algebraic_constraints();
    let fixed = c
        .is_purely_linear_for_lu_reuse()
        .then(|| c.transient_jacobians(0., &dc))
        .transpose()?;
    let matrices = |t, x: &[f64]| match &fixed {
        Some(pair) => Ok(Cow::Borrowed(pair)),
        None => c.transient_jacobians(t, x).map(Cow::Owned),
    };
    let mut previous_k = None;
    for (index, Frame { step: s, freeze }) in frames.into_iter().enumerate().rev() {
        let h = s.end - s.start;
        let mid = s.start + GAMMA * h;
        let k = 2. / (GAMMA * h);
        let end = matrices(s.end, &s.last)?;
        let middle = matrices(mid, &s.stage)?;
        let left = matrices(s.start, &s.first)?;
        // Storage rows have RHS k[(1-b)Q_l + b Q_m] + I at the end,
        // k Q_l - F_l + 2I at the TR stage. Algebraic RHS is simply I.
        let lu = if previous_k == Some(k) {
            pencil.last().unwrap()
        } else {
            pencil.factor(&end.0, &end.1, k)?
        };
        for lane in &mut lanes {
            if index == lane.bracket {
                lane.rhs[lane.node.0] += lane.seed[2];
            }
            lu.solve_transpose(&mut lane.rhs, &mut work);
            lane.middle.fill(0.);
            if index == lane.bracket {
                lane.middle[lane.node.0] = lane.seed[1];
            }
            for (i, (&lambda, weight)) in lane.rhs.iter().zip(&mut w).enumerate() {
                *weight = (-lambda, -k * lambda);
                if c.has_charge_storage(i) {
                    pull_row(&middle.1, i, k * b * lambda, &mut lane.middle);
                }
            }
            params.contract(
                c,
                s.end,
                &s.last,
                ANALYSIS_TRAN,
                &w,
                &mut lane.path.dynamics,
            );
        }
        // Both stages have the same coefficient. A constant pencil can
        // also reuse these numeric factors across coincident step sizes.
        let lu = if fixed.is_some() {
            previous_k = Some(k);
            pencil.last().unwrap()
        } else {
            pencil.factor(&middle.0, &middle.1, k)?
        };
        for lane in &mut lanes {
            lu.solve_transpose(&mut lane.middle, &mut work);
            for (i, weight) in w.iter_mut().enumerate() {
                let m = lane.middle[i];
                let e = lane.rhs[i];
                let storage = c.has_charge_storage(i);
                *weight = (-m, -k * m + if storage { k * b * e } else { 0. });
                lane.held[i] += e + if storage { 2. * m } else { m };
            }
            params.contract(c, mid, &s.stage, ANALYSIS_TRAN, &w, &mut lane.path.dynamics);
            for (i, weight) in w.iter_mut().enumerate() {
                let m = lane.middle[i];
                *weight = if c.has_charge_storage(i) {
                    (-m, k * (m + (1. - b) * lane.rhs[i]))
                } else {
                    (0., 0.)
                };
            }
            lane.rhs.fill(0.);
            if index == lane.bracket {
                lane.rhs[lane.node.0] = lane.seed[0];
            }
            for (i, &(f, q)) in w.iter().enumerate() {
                pull_row(&left.0, i, f, &mut lane.rhs);
                pull_row(&left.1, i, q, &mut lane.rhs);
            }
            params.contract(
                c,
                s.start,
                &s.first,
                ANALYSIS_TRAN,
                &w,
                &mut lane.path.dynamics,
            );
        }
        if let Some(pre) = freeze {
            if project {
                // At a freeze Q+ = Q- on differential rows, F+ = I on
                // algebraic rows. Both sides of Q have explicit partials.
                let (matrix, differential) = c.jump_linearization(s.start, &s.first)?;
                let lu = factor(&matrix)?;
                let prior = c.capacitance(s.start, &pre)?;
                for lane in &mut lanes {
                    lu.solve_transpose(&mut lane.rhs, &mut work);
                    for (weight, &l) in w.iter_mut().zip(&lane.rhs) {
                        *weight = (-l, 0.);
                    }
                    for &i in &differential {
                        w[i] = (0., -lane.rhs[i]);
                    }
                    params.contract(
                        c,
                        s.start,
                        &s.first,
                        ANALYSIS_TRAN,
                        &w,
                        &mut lane.path.dynamics,
                    );
                    lane.rhs.fill(0.);
                    for (i, (f, q)) in w.iter_mut().enumerate() {
                        lane.held[i] -= *f;
                        *f = 0.;
                        *q = -*q;
                        pull_row(&prior, i, *q, &mut lane.rhs);
                    }
                    params.contract(c, s.start, &pre, ANALYSIS_TRAN, &w, &mut lane.path.dynamics);
                }
            }
            params.noise(c, &sim.config, s.start, &pre, &mut lanes)?;
        }
    }
    if lanes.iter().any(|lane| lane.held.iter().any(|&v| v != 0.)) {
        return Err(error("unconsumed held noise adjoint after cell zero"));
    }

    let (f, q) = c.jacobians(0., &dc)?;
    let lu = step_linearize(&f, &q, 0., c.dc_clamps())?;
    for lane in &mut lanes {
        lu.solve_transpose(&mut lane.rhs, &mut work);
        for (weight, &l) in w.iter_mut().zip(&lane.rhs) {
            *weight = (-l, 0.);
        }
        for node in c.dc_clamps() {
            w[node.0] = (0., 0.);
        }
        params.contract(
            c,
            0.,
            &dc,
            ANALYSIS_DC | ANALYSIS_STATIC,
            &w,
            &mut lane.path.dynamics,
        );
    }
    Ok(lanes.into_iter().map(|l| l.path).collect())
}

fn pull_row(jacobian: &Matrix, i: usize, multiplier: f64, rhs: &mut [f64]) {
    for &(j, v) in jacobian.row(i) {
        rhs[j] += v * multiplier;
    }
}

impl Parameters {
    /// Pull back each held current only once, after accumulating all uses
    /// (including the algebraic projection). For i = z sqrt(S fmax),
    /// di = i dS/(2 S). The bias part belongs to the incoming state.
    fn noise(
        &self,
        c: &Circuit,
        cfg: &Config,
        time: f64,
        x: &[f64],
        lanes: &mut [Lane],
    ) -> Result<()> {
        let fmax = cfg.noise_fmax.unwrap();
        let k = NoiseCell::index_at(time, NoiseCell::width(fmax)?);
        let z = white_draws(cfg.white_noise_seed.unwrap(), k);
        // NoiseCell::freeze_band and Circuit::scatter_white_noise reserve
        // even streams in R, diode, then device order, including quiet pins.
        let draw = |i: usize, psd: f64| {
            (detmath::sqrt(psd) * detmath::sqrt(fmax)) * z(2 * i as u64) * cfg.noise_scale
        };
        let core = &c.core;
        let nr = core.resistors.len();
        for i in 0..nr {
            let (p, n, psd) = c.resistor_noise(i);
            if psd == 0. || p == n {
                continue;
            }
            let current = draw(i, psd);
            let temp = core
                .resistor_temperatures
                .get(&i)
                .copied()
                .unwrap_or(core.temperature);
            // A stiff series branch is driven by voltage noise (4 kT R).
            let sign = if core.resistor_branches.contains_key(&i) {
                1.
            } else {
                -1.
            };
            for lane in &mut *lanes {
                let gain = 0.5 * current * difference(&lane.held, (p, n));
                lane.path.amplitude[i] += sign * gain / self.labels[i].1;
                lane.path.amplitude[self.temperature] += gain / temp;
            }
        }
        for (i, (d, &(j, cap))) in core.diodes.iter().zip(&self.diodes).enumerate() {
            if d.p == d.n {
                continue;
            }
            let (v, current, g) = d.operating_point(x);
            let shot = draw(nr + i, crate::device::shot_noise(current));
            for lane in &mut *lanes {
                let gain = difference(&lane.held, (d.p, d.n));
                if gain == 0. {
                    continue;
                }
                if current == 0. {
                    return Err(error("non-differentiable shot noise at zero diode current"));
                }
                let di = gain * 0.5 * shot / current;
                super::inject(&mut lane.rhs, d.p, di * g);
                super::inject(&mut lane.rhs, d.n, -di * g);
                for (a, (_, _, partial)) in diode_partials(d, v, cap).enumerate() {
                    lane.path.amplitude[j + a] -= di * partial.rhs;
                }
            }
        }
        let sources = c.transient_device_noise(x, crate::noise::Flicker::RequireWhite)?;
        if sources.len() != self.channels.len() {
            return Err(error("unsupported white noise source set"));
        }
        for (i, (&(p, n, psd), (_, m))) in sources.iter().zip(&core.mos1_group).enumerate() {
            if p == n {
                continue;
            }
            let local = m.terminals.map(|pin| voltage(x, pin));
            m.check_ac_bias(&local)?;
            if psd == 0. {
                continue; // Interior of cutoff.
            }
            let current = draw(nr + core.diodes.len() + i, psd);
            let (dx, dp) = m.noise_partials(&local, fmax, None)?;
            let slopes = checked_mos_partials(&dp)?;
            let j = self.channels[i].0;
            for lane in &mut *lanes {
                let gain = 0.5 * current * difference(&lane.held, (p, n));
                let ds = gain / psd;
                for (pin, v) in m.terminals.into_iter().zip(dx) {
                    super::inject(&mut lane.rhs, pin, ds * v);
                }
                for (a, v) in slopes.into_iter().enumerate() {
                    lane.path.amplitude[j + a] += ds * v;
                }
                lane.path.amplitude[j + slopes.len()] += gain / m.multiplier;
                // Mos1::white_power uses the instance temperature stored by apply_temperature.
                lane.path.amplitude[self.temperature] += gain / (m.tnom.unwrap_or(27.) + 273.15);
            }
        }
        for lane in lanes {
            if !crate::linear::all_finite(&lane.rhs) || !crate::linear::all_finite(&lane.held) {
                return Err(error("non-finite transient noise adjoint"));
            }
            lane.held.fill(0.);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, Mos1, MosType, PulseWaveform};

    const DT: f64 = 1. / (1_u64 << 36) as f64;
    const SEED: u64 = 0x7d35_98b2_6c41_03ad;
    const TRIALS: usize = 16;
    const STOP: f64 = 46. * DT;
    const SAMPLE: f64 = 24.375 * DT;
    const LEVEL: f64 = 0.474;
    const FD_STEPS: [f64; 2] = [2e-5, 1e-5];

    fn config() -> Config {
        Config {
            white_noise_seed: Some(SEED),
            noise_fmax: Some(0.5 / DT),
            noise_scale: 4.,
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: DT / 2.,
            max_step: DT / 2.,
            atol: 1e-13,
            ..Default::default()
        }
    }

    fn study(out: Node, workers: usize) -> NoiseStudy {
        NoiseStudy {
            trials: TRIALS,
            workers,
            stop: STOP,
            normalization: Normalization::PerStep,
            sample: Some((out, SAMPLE)),
            crossing: Some((out, LEVEL, CrossingDirection::Falling)),
        }
    }

    fn gradient<'a>(metric: &'a NoiseMetric, name: &str) -> &'a Gradient {
        metric
            .gradients
            .iter()
            .find(|g| g.parameter == name)
            .unwrap()
    }

    fn mean_sigma(samples: &[f64]) -> (f64, f64) {
        let count = samples.len() as f64;
        let mean = samples.iter().sum::<f64>() / count;
        let sigma = (samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / count).sqrt();
        (mean, sigma)
    }

    #[test]
    fn mos_noise_axes_reject_missing_extra_or_misnamed_partials() {
        let mut dp = MOS_NOISE_AXES.map(|axis| (axis, 1.)).to_vec();
        assert!(checked_mos_partials(&dp[..dp.len() - 1]).is_err());
        dp.push(("tox", 1.));
        assert!(checked_mos_partials(&dp).is_err());
        dp.pop();
        dp.swap(0, 1);
        assert!(checked_mos_partials(&dp).is_err());
        dp.swap(0, 1);
        dp[2].0 = "vto";
        assert!(checked_mos_partials(&dp).is_err());
    }

    #[test]
    fn rejects_missing_first_freeze_and_empty_pwl() -> Result<()> {
        let mut c = parse_netlist("R1 out 0 1k")?;
        let node = c.node("out").unwrap();
        let cfg = Config {
            white_noise_seed: None,
            noise_fmax: None,
            ..config()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let objective = TransientObjective::Sample { node, time: DT };
        assert!(matches!(record(&mut sim, DT, &[objective], 1),
            Err(e) if e.to_string().contains("initial noise freeze")));

        // Bypass the builder's waveform validation to exercise the adjoint guard.
        c.add_test_tone(node, Source::Pwl(vec![]));
        assert!(matches!(Parameters::new(&c),
            Err(e) if e.to_string().contains("unsupported noise adjoint source")));
        Ok(())
    }

    #[test]
    fn algebraic_clock_edge_uses_the_new_draw_and_its_projection() -> Result<()> {
        check_clock_edge(0.5 / DT, 1)
    }

    #[test]
    fn non_dyadic_clock_replays_the_same_cell_when_division_rounds_down() -> Result<()> {
        let fmax = 23.1e9;
        let dt = 0.5 / fmax;
        assert!(3. * dt / dt < 3.);
        check_clock_edge(fmax, 3)
    }

    fn check_clock_edge(fmax: f64, cell: u64) -> Result<()> {
        let c = parse_netlist("R1 out 0 1k")?;
        let out = c.node("out").unwrap();
        let dt = 0.5 / fmax;
        let cfg = Config {
            noise_fmax: Some(fmax),
            initial_step: dt / 2.,
            max_step: dt / 2.,
            ..config()
        };
        let request = NoiseStudy {
            stop: (cell + 1) as f64 * dt,
            sample: Some((out, cell as f64 * dt)),
            crossing: None,
            ..study(out, 1)
        };
        let metric = analyze(&c, &cfg, request)?.voltage.unwrap();
        let r = gradient(&metric, "r1");
        let t = gradient(&metric, "temperature_k");
        let samples: Vec<_> = (0..TRIALS)
            .map(|i| {
                let seed = cfg
                    .clone()
                    .for_noise_trial(i as u64)
                    .white_noise_seed
                    .unwrap();
                let z = white_draws(seed, cell)(0);
                (4. * crate::device::BOLTZMANN * t.nominal * r.nominal / dt).sqrt()
                    * cfg.noise_scale
                    * z
            })
            .collect();
        let (mean, sigma) = mean_sigma(&samples);
        assert!((metric.mean - mean).abs() < 1e-12 * sigma);
        assert!((metric.sigma / sigma - 1.).abs() < 1e-12);
        assert!((r.derivative * r.nominal / sigma - 0.5).abs() < 1e-12);
        assert!((r.amplitude * r.nominal / sigma + 0.5).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn stiff_series_and_local_temperature_two_step_crn_central_differences() -> Result<()> {
        let build = |[r, temp]: [f64; 2]| -> Result<_> {
            let mut b = CircuitBuilder::new();
            b.temp_c = Some(temp - 273.15);
            let out = b.node("out");
            b.series_resistor(out, GROUND, r, temp + 58.);
            Ok((b.build()?, out))
        };
        let nominal = [5e-7, 300.15];
        let (c, out) = build(nominal)?;
        assert!(c.core.resistor_branches.contains_key(&0));
        assert_eq!(c.core.resistor_temperatures[&0], 358.15);
        let cfg = Config {
            initial_step: DT,
            max_step: DT,
            ..config()
        };
        let request = NoiseStudy {
            stop: DT,
            sample: Some((out, DT)),
            crossing: None,
            normalization: Normalization::OneSided,
            ..study(out, 1)
        };
        let metric = analyze(&c, &cfg, request)?.voltage.unwrap();
        // The open-circuit KVL voltage is entirely the cell-zero draw.
        let sigma = |p| -> Result<f64> {
            let (c, out) = build(p)?;
            let mut samples = Vec::with_capacity(TRIALS);
            for i in 0..TRIALS {
                let cfg = cfg.clone().for_noise_trial(i as u64);
                let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
                let (s, _) = sim.step(DT)?;
                assert_eq!(s.end, DT);
                samples.push(s.last[out.0]);
            }
            Ok(mean_sigma(&samples).1)
        };
        assert!((metric.sigma / sigma(nominal)? - 1.).abs() < 1e-12);
        for (j, name) in ["r[0]", "temperature_k"].into_iter().enumerate() {
            let g = gradient(&metric, name);
            assert_eq!(g.nominal, nominal[j]);
            assert!(g.amplitude > 0.);
            for fraction in FD_STEPS {
                let h = nominal[j] * fraction;
                let mut p = nominal;
                p[j] += h;
                let plus = sigma(p)?;
                p[j] = nominal[j] - h;
                let fd = (plus - sigma(p)?) / (2. * h);
                let relative = ((g.derivative - fd) / fd).abs();
                eprintln!("stiff {name} step={fraction:e} relative error {relative:e}");
                assert!(relative <= 1e-6);
                assert!(((g.amplitude - fd) / fd).abs() <= 1e-6);
            }
        }
        Ok(())
    }

    #[test]
    fn equilibrium_rc_noise_and_capacitance_scaling() -> Result<()> {
        let c = parse_netlist("R1 out 0 1k\nC1 out 0 116.41532182693481f")?;
        let out = c.node("out").unwrap();
        let cfg = Config {
            noise_scale: 1.,
            initial_step: DT,
            max_step: DT,
            ..config()
        };
        let request = NoiseStudy {
            trials: 3072,
            workers: 4,
            stop: 48. * DT,
            sample: Some((out, 48. * DT)),
            crossing: None,
            normalization: Normalization::OneSided,
        };
        let result = analyze(&c, &cfg, request)?.voltage.unwrap();
        let cap = gradient(&result, "c1");
        let temp = gradient(&result, "temperature_k");
        let thermal = (crate::device::BOLTZMANN * temp.nominal / cap.nominal).sqrt();
        let slope = cap.nominal * cap.derivative / result.sigma;
        eprintln!(
            "RC seed={SEED:#x} M={} sigma={:e} sqrt(kT/C)={thermal:e} dln(sigma)/dln(C)={slope}",
            request.trials, result.sigma
        );
        assert!((result.sigma / thermal - 1.).abs() < 0.05);
        assert!((slope + 0.5).abs() < 0.05);
        assert!((temp.nominal * temp.derivative / result.sigma - 0.5).abs() < 1e-12);
        Ok(())
    }

    const AXES: [&str; 20] = [
        "r[0]",
        "r[1]",
        "r[2]",
        "c[0]",
        "c[1]",
        "d[0].is",
        "d[0].vt",
        "mn.w",
        "mn.vto",
        "mn.kp",
        "mn.lambda",
        "mp.w",
        "mp.vto",
        "vin.hi",
        "vdd.dc",
        "temperature_k",
        "d[0].cjo",
        "d[0].tt",
        "mn.l",
        "mn.m",
    ];
    const NOMINAL: [f64; AXES.len()] = [
        5e3, 25e3, 30e3, 10e-15, 8e-15, 4e-11, 0.052, 4e-6, 0.245, 2.5e-4, 0.12, 6e-6, -0.28, 0.74,
        1., 358.15, 1e-15, 6e-12, 2e-6, 2.,
    ];

    // A ramp drives the gate RC of a CMOS threshold detector. Its load
    // includes a conducting junction, so shot and channel PSDs change on
    // every cell. Each held draw feeds two separate TR-BDF2 intervals.
    fn comparator(p: [f64; AXES.len()]) -> Result<(Circuit, Node)> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-19, 1e-15)?;
        let ambient = p[15] - 273.15;
        b.temp_c = Some(ambient);
        let (vdd, input, gate, out) = (b.node("vdd"), b.node("in"), b.node("gate"), b.node("out"));
        b.named_voltage("vdd", vdd, GROUND, Source::Dc(p[14]), Default::default())?;
        let drive = Source::Pulse(PulseWaveform {
            lo: 0.32,
            hi: p[13],
            delay: 0.,
            rise: 40. * DT,
            fall: 40. * DT,
            width: 20. * DT,
            period: 120. * DT,
        });
        b.named_voltage("vin", input, GROUND, drive, Default::default())?;
        b.resistor(input, gate, p[0]);
        b.resistor(vdd, out, p[1]);
        b.resistor(out, GROUND, p[2]);
        b.capacitor(gate, GROUND, p[3]);
        b.capacitor(out, GROUND, p[4]);
        let cap = DiodeCapacitance::new(p[16], 0.85, 0.42, 0.5, p[17])?;
        b.diode_with_capacitance(out, GROUND, p[5], p[6], cap);
        b.record_sens_diode("d[0]", cap);
        for (name, kind, rail, w, vth, kp, lambda) in [
            ("mn", MosType::Nmos, GROUND, p[7], p[8], p[9], p[10]),
            ("mp", MosType::Pmos, vdd, p[11], -p[12], 1.6e-4, 0.08),
        ] {
            // Shift both baths by the same increment, keeping MN 58 K cooler.
            // Refer each card to its own operating temperature to hold its laws fixed.
            let (temp, l, copies) = match kind {
                MosType::Nmos => (ambient - 58., p[18], p[19]),
                MosType::Pmos => (ambient, 1e-6, 1.),
            };
            let mut m = Mos1::level1(kind, [out, gate, rail, rail]);
            m.tnom = Some(temp);
            m.isat = 0.;
            m.w = w;
            m.l = l;
            m.multiplier = copies;
            m.kp = kp;
            m.vth = vth;
            m.lambda = lambda;
            b.named_mos1_at(name, m, temp, None, 0, [0; 2]);
        }
        Ok((b.build()?, out))
    }

    // Forward-only oracle. No adjoint tape, Measurement, root solver or
    // statistical reduction is shared with the engine.
    fn oracle(p: [f64; AXES.len()]) -> Result<[f64; 2]> {
        let (c, out) = comparator(p)?;
        let mut cfg = config();
        cfg.noise_scale *= 2_f64.sqrt();
        let mut values = Vec::new();
        for trial in 0..TRIALS {
            let cfg = cfg.clone().for_noise_trial(trial as u64);
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            let (mut sample, mut crossing) = (None, None);
            while sim.time < STOP {
                let (s, _) = sim.step(STOP)?;
                let (a, b) = (s.first[out.0], s.last[out.0]);
                if s.start <= SAMPLE && SAMPLE <= s.end {
                    sample = Some(a + (b - a) * ((SAMPLE - s.start) / (s.end - s.start)));
                }
                if crossing.is_none() && a > LEVEL && b <= LEVEL {
                    let (mut lo, mut hi) = (0., 1.);
                    for _ in 0..60 {
                        let mid = 0.5 * (lo + hi);
                        if s.node_at(out, mid) > LEVEL {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    crossing = Some(s.time_at(hi));
                }
            }
            values.push([sample.unwrap(), crossing.unwrap()]);
        }
        Ok(std::array::from_fn(|i| {
            let mean = values.iter().map(|v| v[i]).sum::<f64>() / TRIALS as f64;
            (values.iter().map(|v| (v[i] - mean).powi(2)).sum::<f64>() / TRIALS as f64).sqrt()
        }))
    }

    #[test]
    fn nonlinear_comparator_two_step_crn_central_differences() -> Result<()> {
        let (c, out) = comparator(NOMINAL)?;
        let mn = &c.core.mos1_group[0].1;
        assert_eq!(mn.tnom, Some(27.));
        assert_eq!(c.core.temperature, 358.15);
        assert_ne!(mn.multiplier, 1.);
        let result = analyze(&c, &config(), study(out, 4))?;
        let metrics = [result.voltage.unwrap(), result.jitter.unwrap()];
        let baseline = oracle(NOMINAL)?;
        for (m, sigma) in metrics.iter().zip(baseline) {
            assert!((m.sigma / sigma - 1.).abs() < 1e-11);
        }
        let mut worst = [0_f64; 2];
        let mut omitted = [0_f64; 2];
        for (j, name) in AXES.iter().enumerate() {
            let mut errors = [0_f64; 2];
            for fraction in FD_STEPS {
                let h = NOMINAL[j].abs() * fraction;
                let mut p = NOMINAL;
                p[j] += h;
                let plus = oracle(p)?;
                p[j] = NOMINAL[j] - h;
                let minus = oracle(p)?;
                for (i, m) in metrics.iter().enumerate() {
                    let g = gradient(m, name);
                    assert_eq!(g.nominal, NOMINAL[j]);
                    let fd = (plus[i] - minus[i]) / (2. * h);
                    let relative = ((g.derivative - fd) / fd).abs();
                    assert!(fd.is_finite() && fd != 0. && relative.is_finite());
                    errors[i] = errors[i].max(relative);
                    worst[i] = worst[i].max(relative);
                    if j == 0 {
                        omitted[i] = ((g.derivative - g.amplitude - fd) / fd).abs();
                    }
                    if matches!(*name, "mn.l" | "mn.m") {
                        assert!(((g.derivative - g.amplitude - fd) / fd).abs() > 1e-5);
                    }
                    if *name == "temperature_k" {
                        // S_MN scales with both M and T. Substitute the ambient
                        // denominator for MN alone as a negative control.
                        let copies = gradient(m, "mn.m");
                        let wrong = g.derivative
                            + copies.amplitude
                                * copies.nominal
                                * (1. / c.core.temperature - 1. / 300.15);
                        assert!(((wrong - fd) / fd).abs() > 1e-5);
                    }
                }
            }
            eprintln!("{name:15} voltage/jitter max relative error {errors:?}");
        }
        eprintln!("full={worst:?} omitted R amplitude={omitted:?}");
        assert!(worst.iter().all(|&e| e <= 1e-6));
        assert!(omitted.iter().all(|&e| e > 0.1));
        Ok(())
    }

    #[test]
    fn deterministic_workers_and_fail_closed_guards() -> Result<()> {
        let (c, out) = comparator(NOMINAL)?;
        let cfg = config();
        let serial = analyze(&c, &cfg, study(out, 1))?;
        let parallel = analyze(&c, &cfg, study(out, 4))?;
        assert_eq!(serial, parallel);
        for (a, b) in [
            (&serial.voltage, &parallel.voltage),
            (&serial.jitter, &parallel.jitter),
        ] {
            let (a, b) = (a.as_ref().unwrap(), b.as_ref().unwrap());
            assert_eq!(a.sigma.to_bits(), b.sigma.to_bits());
            assert_eq!(a.mean.to_bits(), b.mean.to_bits());
            assert_eq!(a.culprits, b.culprits);
            for (g, h) in a.gradients.iter().zip(&b.gradients) {
                assert_eq!(g.derivative.to_bits(), h.derivative.to_bits());
                assert_eq!(g.amplitude.to_bits(), h.amplitude.to_bits());
            }
        }
        assert_eq!(serial.sha256.len(), 64);
        eprintln!("seed={SEED:#x} M={TRIALS} 1T=4T SHA-256={}", serial.sha256);
        for trials in [0, 1] {
            assert!(analyze(
                &c,
                &cfg,
                NoiseStudy {
                    trials,
                    ..study(out, 1)
                }
            )
            .is_err());
        }
        let request = NoiseStudy {
            trials: 3,
            stop: DT,
            sample: Some((out, DT)),
            crossing: None,
            ..study(out, 1)
        };
        let quiet = Config {
            noise_scale: 0.,
            ..cfg.clone()
        };
        assert!(analyze(&c, &quiet, request).is_err());
        let fixed = parse_netlist("V1 fixed 0 0.37\nR1 x 0 1k\nC1 x 0 1p")?;
        let node = fixed.node("fixed").unwrap();
        let flat = NoiseStudy {
            sample: Some((node, DT)),
            ..request
        };
        assert!(analyze(&fixed, &cfg, flat)
            .unwrap_err()
            .to_string()
            .contains("variance"));
        let grazing = NoiseStudy {
            sample: None,
            crossing: Some((node, 0.37, CrossingDirection::Either)),
            ..request
        };
        assert!(analyze(&fixed, &cfg, grazing)
            .unwrap_err()
            .to_string()
            .contains("grazing"));
        for temp in [-273.15, -300.] {
            let mut b = CircuitBuilder::new();
            b.temp_c = Some(temp);
            let n = b.node("x");
            b.resistor(n, GROUND, 1e3);
            let bad = NoiseStudy {
                sample: Some((n, DT)),
                ..request
            };
            assert!(analyze(&b.build()?, &cfg, bad)
                .unwrap_err()
                .to_string()
                .contains("temperature"));
        }
        let bad = parse_netlist("V1 in 0 1\nS1 in x in 0 10 1e9 0.5 0.2\nR1 x 0 1k")?;
        assert!(analyze(
            &bad,
            &cfg,
            NoiseStudy {
                sample: Some((bad.node("x").unwrap(), DT)),
                ..request
            }
        )
        .is_err());
        Ok(())
    }
}
