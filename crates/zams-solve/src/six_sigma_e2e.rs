//! FORM, Breitung SORM and a defensive importance sample of a SPICE deck.
//!
//! Use title-free SPICE cards (a leading `*` comment is fine). Bind top-level
//! `.param` names directly, in SI units, e.g. `Rbias vdd out {rb}`,
//! `M1 out in 0 0 nm w={width} l=1u` and `.model nm nmos(vto={vt})`.
//! A parameter may feed several stamps. Arithmetic transformations of bound
//! parameters, changes of topology and parameterized time grids are unsupported.
//! A transient uses the deck's method, adaptive LTE control and source breakpoints.
//! Derivatives are local to the accepted integration path and crossing branch.
//!
//! A positive margin passes. Only an isolated regular nearest point has a
//! smooth design gradient. Finite starts cannot guarantee global optimality.
//! The fixed-budget probability check evaluates the actual failure event,
//! including both sides of a window, independently of its local approximation.

use crate::adjoint::danskin_mpp::{
    evaluate_with_grad_and_culprits, Culprit, LimitState, MppConfig, MppRegime, MppReport,
};
use crate::adjoint::{
    normal_tail, CrossingDirection, Measurement, TransientObjective, TransientParameter,
};
use crate::checkpoint_sens::checkpointed_objective_sensitivity;
use crate::high_sigma::{
    estimate_multi_spec_union_failure, MixtureIsConfig, MixtureIsReport, Proposal,
};
use crate::linear::Backend;
use crate::{
    error, CheckpointSchedule, Circuit, CircuitBuilder, Config, DcMismatchDerivative, Result,
    Simulator, SpiceDeck, SpiceTemplate, GROUND,
};
use std::{
    collections::BTreeMap,
    ops::Range,
    sync::{
        atomic::{AtomicUsize, Ordering},
        Mutex, OnceLock,
    },
};

/// One independent standard normal per entry, in declaration order.
#[derive(Clone, Copy, Debug)]
pub enum Variation {
    /// `x = p + sigma * u` in the parameter's units.
    Normal(f64),
    /// `x = p * exp(sigma * u)` with dimensionless log standard deviation.
    LogNormal(f64),
}

/// Voltage in volts or first threshold time in seconds.
#[derive(Clone, Copy, Debug)]
pub enum Objective<'a> {
    Dc(&'a str),
    Terminal(&'a str),
    Average {
        node: &'a str,
        t1: f64,
        t2: f64,
    },
    Crossing {
        node: &'a str,
        threshold: f64,
        direction: CrossingDirection,
    },
}

/// Touching either bound counts as failure.
#[derive(Clone, Copy, Debug)]
pub enum Spec {
    Lower(f64),
    Upper(f64),
    Window { lower: f64, upper: f64 },
}

impl Spec {
    // At an interior tie select the lower branch deterministically. Both
    // signs of every draw coordinate also start independent HL-RF searches.
    fn margin(self, value: f64) -> Result<(f64, f64)> {
        let (g, sign) = match self {
            Self::Lower(lo) => (value - lo, 1.),
            Self::Upper(hi) => (hi - value, -1.),
            Self::Window { lower, upper }
                if lower < upper && lower.is_finite() && upper.is_finite() =>
            {
                if value - lower <= upper - value {
                    (value - lower, 1.)
                } else {
                    (upper - value, -1.)
                }
            }
            _ => return Err(error("invalid specification window")),
        };
        if !g.is_finite() {
            return Err(error("non-finite SPICE margin"));
        }
        Ok((g, sign))
    }
}

#[derive(Clone, Debug)]
pub struct SixSigmaConfig {
    /// The same worker budget applies to independent starts and IS draws.
    pub search: MppConfig,
    /// State budget for a transient reverse sweep.
    pub checkpoints: usize,
    /// Fixed IS budget. Both Kish sizes must reach max(16, 2% of samples).
    pub samples: usize,
    pub seed: u64,
}

impl Default for SixSigmaConfig {
    fn default() -> Self {
        Self {
            search: MppConfig::default(),
            checkpoints: 8,
            samples: 4096,
            seed: 63,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SixSigmaRegime {
    Smooth,
    SubgradientOrMfisFallback,
}

#[derive(Clone, Debug)]
pub struct SixSigmaReport {
    /// Objective at zero draw for the supplied design, before applying the spec.
    pub nominal_value: f64,
    /// Circuit evaluations across all MPP searches, curvature probes and IS draws.
    pub spice_evaluations: usize,
    /// Includes the design ranking, Clarke generators and curvature diagnostics.
    /// FORM and SORM describe the closest mode even for a smooth window.
    /// Use `importance.p_union` for the failure probability of the whole spec.
    pub mpp: MppReport,
    /// Squared direction cosines of the closest shift, sorted by decreasing
    /// contribution with ties broken by draw index.
    pub variation_culprits: Vec<Culprit>,
    /// Non-nominal IS centers in standard normal coordinates, ordered by beta.
    pub proposal_centers: Vec<Vec<f64>>,
    /// Unnormalized mean of likelihood ratio times failure indicator.
    pub importance: MixtureIsReport,
    /// Empirical standard error of that mean, for comparison with FORM/SORM.
    /// The conservative interval in `importance` uses the prior weight bound.
    pub standard_error: f64,
}

const BETA_BAND: f64 = 2.;

fn draw_key(u: &[f64]) -> Vec<u64> {
    u.iter().map(|x| x.to_bits()).collect()
}

// Local to one analysis, even when callers share the parsed deck. Only the
// searches have variable cost. A successful IS run solves once per draw.
#[derive(Default)]
struct SearchStats {
    nominal: OnceLock<f64>,
    evaluations: AtomicUsize,
    probes: Option<Mutex<BTreeMap<Vec<u64>, LimitState>>>,
}

impl SearchStats {
    fn local_report(
        &mut self,
        p: &[f64],
        search: &MppConfig,
        wide: MppReport,
    ) -> Result<MppReport> {
        let Some(probes) = self.probes.take() else {
            return Ok(wide);
        };
        if wide
            .subgradient_bundle
            .iter()
            .all(|m| m.beta - wide.beta <= search.delta_beta_tol)
        {
            return Ok(wide);
        }
        // A wide bundle hides unresolved starts and withholds SORM. Let
        // Danskin apply the local cutoff to the recorded probes so its
        // fallback and ranking rules still apply. Never re-solve a circuit.
        let probes = probes.into_inner().unwrap();
        evaluate_with_grad_and_culprits(p, wide.u_star.len(), search, |u, _| {
            probes
                .get(&draw_key(u))
                .cloned()
                .ok_or_else(|| error("missing MPP probe"))
        })
    }
}

impl SixSigmaReport {
    pub fn regime(&self) -> SixSigmaRegime {
        match self.mpp.regime {
            MppRegime::Smooth => SixSigmaRegime::Smooth,
            _ => SixSigmaRegime::SubgradientOrMfisFallback,
        }
    }
}

struct Axis {
    name: String,
    nominal: f64,
    draw: Option<(usize, Variation)>,
    design: Option<usize>,
    columns: Range<usize>,
}

impl Axis {
    // Physical value and exact partials at fixed design and fixed draw.
    fn realize(&self, u: &[f64], p: &[f64]) -> Result<(f64, f64, f64)> {
        let base = self.design.map_or(self.nominal, |i| p[i]);
        let (x, du, dp) = match self.draw {
            None => (base, 0., 1.),
            Some((i, Variation::Normal(s))) => (base + s * u[i], s, 1.),
            Some((i, Variation::LogNormal(s))) => {
                let scale = (s * u[i]).exp();
                let x = base * scale;
                if x <= 0. {
                    return Err(error(format!("nonpositive log-normal {}", self.name)));
                }
                (x, x * s, scale)
            }
        };
        if !(x.is_finite() && du.is_finite() && dp.is_finite()) {
            return Err(error(format!("non-finite realization of {}", self.name)));
        }
        Ok((x, du, dp))
    }
}

// Elaboration folds parallel copies into scalar R, C and I values. The
// resistor adjoint already uses the per-copy resistance, whereas capacitance
// and current columns differentiate the total stamped value.
#[derive(Clone, Copy, PartialEq)]
enum Binding {
    Direct,
    Resistance(f64),
    Parallel(f64),
    MosVto,
    MosKp,
}

#[derive(PartialEq)]
struct Change {
    binding: Binding,
    values: (f64, f64),
}

impl Binding {
    fn change(self, base: f64, point: f64) -> Option<Change> {
        let fold = |x| match self {
            Self::Resistance(m) => x / m,
            Self::Parallel(m) => x * m,
            Self::Direct | Self::MosVto | Self::MosKp => x,
        };
        let values = (fold(base), fold(point));
        (values.0 != values.1).then_some(Change {
            binding: self,
            values,
        })
    }

    fn is_mos_process(self) -> bool {
        matches!(self, Self::MosVto | Self::MosKp)
    }
}

// At fixed temperature the signed threshold shifts by a constant and
// mobility scales KP by a constant. Read those constants from the marked
// assembly once per device, including for shared models with local TEMP.
// The nonzero tag also determines the KP scale when the card starts at zero.
struct Column {
    binding: Binding,
    scale: f64,
    offset: f64,
}

impl Column {
    fn new(binding: Binding, probe: &str, tag: f64, marked: Option<&Circuit>) -> Result<Self> {
        let (scale, offset) = match binding {
            Binding::MosVto | Binding::MosKp => {
                let mos = probe
                    .rsplit_once('.')
                    .and_then(|(name, _)| marked?.mos1_probe(name))
                    .ok_or_else(|| error(format!("missing MOS1 binding for {probe}")))?;
                let m = mos.model();
                if binding == Binding::MosVto {
                    let sign = if m.kind == crate::MosType::Pmos {
                        -1.
                    } else {
                        1.
                    };
                    (1., sign * m.vth - tag)
                } else {
                    (m.kp / tag, 0.)
                }
            }
            Binding::Parallel(m) => (m, 0.),
            Binding::Direct | Binding::Resistance(_) => (1., 0.),
        };
        Ok(Self {
            binding,
            scale,
            offset,
        })
    }
}

// Compare elaborated cards, including *all* uses of a shared model. This
// inventory is also checked on the actual joint draws. Single-axis checks
// alone would miss terms that vanish at the other axes' nominal values.
fn changes(base: &SpiceDeck, point: &SpiceDeck) -> Result<BTreeMap<String, Change>> {
    let invalid = || error("SPICE binding changes topology, analysis or unsupported stamp");
    let mut probes = BTreeMap::new();
    if point.models.len() != base.models.len() || base.elements().len() != point.elements().len() {
        return Err(invalid());
    }
    for (model, card) in &base.models {
        let other = point.models.get(model).ok_or_else(invalid)?;
        if card.model_type != other.model_type
            || card.strings != other.strings
            || card.numeric.len() != other.numeric.len()
        {
            return Err(invalid());
        }
        for ((key, a), (field, b)) in card.numeric.iter().zip(&other.numeric) {
            if key != field {
                return Err(invalid());
            }
            if a == b {
                continue;
            }
            let (kind, suffix) = match key.as_str() {
                "vto" | "vt0" if card.is_mos1() => ('m', "vth0"),
                "kp" | "lambda" if card.is_mos1() => ('m', key.as_str()),
                "is" if card.model_type == "d" => ('d', "is"),
                _ => return Err(invalid()),
            };
            for device in base.elements() {
                if device.kind == kind && device.args.first() == Some(model) {
                    let probe = format!("{}.{suffix}", device.name);
                    let change = Change {
                        binding: match suffix {
                            "vth0" => Binding::MosVto,
                            "kp" => Binding::MosKp,
                            _ => Binding::Direct,
                        },
                        values: (*a, *b),
                    };
                    if probes.insert(probe, change).is_some() {
                        return Err(invalid());
                    }
                }
            }
        }
    }
    // Exclude the model data just compared from the metadata check.
    let same_metadata = if base.models == point.models {
        base.same_non_element_state(point)
    } else {
        let mut metadata = base.clone();
        metadata.models.clone_from(&point.models);
        metadata.same_non_element_state(point)
    };
    if !same_metadata {
        return Err(invalid());
    }
    for (a, b) in base.elements().iter().zip(point.elements()) {
        if a.kind != b.kind
            || a.name != b.name
            || a.nodes != b.nodes
            || a.multiplier != b.multiplier
            || a.ac != b.ac
            || a.args.len() != b.args.len()
        {
            return Err(invalid());
        }
        for (i, (v, w)) in a.args.iter().zip(&b.args).enumerate() {
            if v == w {
                continue;
            }
            let probe = match a.kind {
                // A positional resistance or model may precede key/value pairs.
                // The resistor adjoint already differentiates the card value.
                'r' if (a.args.len() - i) % 2 == 1 && (i == 0 || a.args[i - 1] == "r") => {
                    a.name.clone()
                }
                'c' | 'v' | 'i' if a.args.len() == 1 => a.name.clone(),
                'v' | 'i' if i == 1 && a.args.len() == 2 && a.args[0] == "dc" => a.name.clone(),
                'm' if i >= 2
                    && i.is_multiple_of(2)
                    && matches!(a.args[i - 1].as_str(), "w" | "l") =>
                {
                    format!("{}.{}", a.name, a.args[i - 1])
                }
                _ => return Err(invalid()),
            };
            let binding = match a.kind {
                'r' => Binding::Resistance(a.multiplier),
                'c' | 'i' => Binding::Parallel(a.multiplier),
                _ => Binding::Direct,
            };
            let values = (crate::expr::number(v)?, crate::expr::number(w)?);
            if values.0 != values.1 && probes.insert(probe, Change { binding, values }).is_some() {
                return Err(invalid());
            }
        }
    }
    Ok(probes)
}

fn template(netlist: &str) -> Result<SpiceTemplate> {
    let mut cards: Vec<String> = Vec::new();
    for line in netlist.lines() {
        let line = line.split(';').next().unwrap_or_default().trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        if let Some(tail) = line.strip_prefix('+') {
            let card = cards
                .last_mut()
                .ok_or_else(|| error("unexpected continuation"))?;
            card.push(' ');
            card.push_str(tail);
        } else {
            cards.push(line.to_owned());
        }
    }
    let template = SpiceTemplate::from_stream(cards.into_iter().map(|card| (card, None)))?;
    if template.grid().point_count() != 1 {
        return Err(error("six-sigma analysis needs a single SPICE point"));
    }
    Ok(template)
}

/// A reusable parsed deck. Each point has independent device and Newton state.
pub struct SixSigmaDesignAnalyzer<'a> {
    template: SpiceTemplate,
    base: SpiceDeck,
    axes: Vec<Axis>,
    probes: Vec<TransientParameter>,
    bindings: Vec<Column>,
    draws: usize,
    design: Vec<f64>,
    objective: Objective<'a>,
    spec: Spec,
    transient: Option<(Config, f64)>,
}

impl<'a> SixSigmaDesignAnalyzer<'a> {
    /// Draw and design order follow the two input slices independently. A
    /// name in both lists varies around the current design value. Supported
    /// direct targets are R, C, DC sources, MOS1 W/L/VTO/KP/LAMBDA and diode
    /// IS, subject to the selected adjoint's stamp support. Use one model
    /// per instance for uncorrelated device mismatch.
    pub fn new(
        netlist: &str,
        variations: &[(&str, Variation)],
        design: &[&str],
        objective: Objective<'a>,
        spec: Spec,
    ) -> Result<Self> {
        if variations.is_empty() || design.is_empty() {
            return Err(error("specify both draw and design parameters"));
        }
        spec.margin(0.)?;
        let template = template(netlist)?.with_meyer_mos1();
        let base = template.point(0)?;
        let transient = match objective {
            Objective::Dc(_) => None,
            _ => {
                let mut config = base.transient_config()?;
                let (_, stop) = base.tran.ok_or_else(|| error("missing .tran"))?;
                // TSTEP is a print interval. Seed the LTE controller from
                // the explicit TMAX or the SPICE default of 1/50 of the run.
                config.max_step = base.tran_max_step().unwrap_or(stop / 50.0).min(stop);
                config.initial_step = (0.01 * config.max_step).max(config.min_step);
                Some((config, stop))
            }
        };
        let mut axes: Vec<Axis> = Vec::new();
        let mut probes = Vec::new();
        let mut bindings = Vec::new();
        let mut nominal = Vec::new();
        for (i, &name) in design
            .iter()
            .chain(variations.iter().map(|(s, _)| s))
            .enumerate()
        {
            let key = name.to_ascii_lowercase();
            let axis = if let Some(k) = axes.iter().position(|a| a.name == key) {
                &mut axes[k]
            } else {
                let &x = base
                    .parameters
                    .get(&key)
                    .ok_or_else(|| error(format!("unknown SPICE parameter {name}")))?;
                let start = probes.len();
                // Identify literal copies with one elaboration, without
                // solving a circuit or estimating any derivative.
                let tag = if x == 0. { 1. } else { x * 0.5 };
                let marked = template.point_with_parameters(0, &[(&key, tag)])?;
                let copies = changes(&base, &marked)?;
                if copies.is_empty()
                    || copies
                        .values()
                        .any(|c| c.binding.change(x, tag).as_ref() != Some(c))
                {
                    return Err(error(format!("expected direct SPICE bindings for {name}")));
                }
                let circuit = copies
                    .values()
                    .any(|c| c.binding.is_mos_process())
                    .then(|| marked.builtin_builder()?.build())
                    .transpose()?;
                for (probe, change) in copies {
                    bindings.push(Column::new(change.binding, &probe, tag, circuit.as_ref())?);
                    probes.push(TransientParameter::Primitive(probe));
                }
                axes.push(Axis {
                    name: key,
                    nominal: x,
                    draw: None,
                    design: None,
                    columns: start..probes.len(),
                });
                axes.last_mut().unwrap()
            };
            if i < design.len() {
                if axis.design.replace(i).is_some() {
                    return Err(error(format!("duplicate design parameter {name}")));
                }
                nominal.push(axis.nominal);
            } else {
                let j = i - design.len();
                let variation = variations[j].1;
                let (Variation::Normal(s) | Variation::LogNormal(s)) = variation;
                if !s.is_finite() || s <= 0. || axis.draw.replace((j, variation)).is_some() {
                    return Err(error(format!("invalid or duplicate variation for {name}")));
                }
            }
        }
        Ok(Self {
            template,
            base,
            axes,
            probes,
            bindings,
            draws: variations.len(),
            design: nominal,
            objective,
            spec,
            transient,
        })
    }

    /// The design vector from the unmodified deck, in native units.
    pub fn nominal_design(&self) -> &[f64] {
        &self.design
    }

    fn evaluate(
        &self,
        u: &[f64],
        p: &[f64],
        schedule: Option<CheckpointSchedule>,
    ) -> Result<LimitState> {
        self.evaluate_spec(self.spec, u, p, schedule)
            .map(|(state, _)| state)
    }

    fn evaluate_spec(
        &self,
        spec: Spec,
        u: &[f64],
        p: &[f64],
        schedule: Option<CheckpointSchedule>,
    ) -> Result<(LimitState, f64)> {
        if u.len() != self.draws || p.len() != self.design.len() {
            return Err(error("incorrect SPICE draw or design dimension"));
        }
        let mut values = Vec::with_capacity(self.axes.len());
        let mut partials = Vec::with_capacity(self.axes.len());
        for axis in &self.axes {
            let (x, du, dp) = axis.realize(u, p)?;
            values.push((axis.name.as_str(), x));
            partials.push((du, dp));
        }
        let mut circuit = CircuitBuilder::new().build()?;
        circuit.apply_parameters_with(
            &self.template,
            0,
            &values,
            &Default::default(),
            |deck, _| {
                let mut observed = changes(&self.base, deck)?;
                for (axis, &(_, x)) in self.axes.iter().zip(&values) {
                    for j in axis.columns.clone() {
                        let TransientParameter::Primitive(probe) = &self.probes[j] else {
                            return Err(error("expected a built-in SPICE primitive"));
                        };
                        let expected = self.bindings[j].binding.change(axis.nominal, x);
                        if observed.remove(probe) != expected {
                            return Err(error(format!("inconsistent SPICE binding for {probe}")));
                        }
                    }
                }
                if !observed.is_empty() {
                    return Err(error("unmapped parameter dependence in SPICE deck"));
                }
                Ok(())
            },
        )?;
        let (value, columns) = self.measure(circuit, schedule)?;
        let (g, sign) = spec.margin(value)?;
        let mut state = LimitState {
            g,
            grad_u: Vec::new(),
            grad_p: Vec::new(),
        };
        if schedule.is_none() {
            return Ok((state, value));
        }
        state.grad_u.resize(u.len(), 0.);
        state.grad_p.resize(p.len(), 0.);
        for ((axis, (_, x)), (du, dp)) in self.axes.iter().zip(values).zip(partials) {
            let mut derivative = 0.;
            for j in axis.columns.clone() {
                let column = &columns[j];
                let Column { scale, offset, .. } = self.bindings[j];
                let expected = scale * x + offset;
                let tolerance = 32. * f64::EPSILON * expected.abs().max(offset.abs());
                if !column.nominal.is_finite()
                    || !expected.is_finite()
                    || (column.nominal - expected).abs() > tolerance
                {
                    return Err(error(format!(
                        "{} is not in assembled stamp units",
                        axis.name
                    )));
                }
                derivative += sign * column.derivative * scale;
            }
            if let Some((i, _)) = axis.draw {
                state.grad_u[i] = derivative * du;
            }
            if let Some(i) = axis.design {
                state.grad_p[i] = derivative * dp;
            }
        }
        Ok((state, value))
    }

    fn measure(
        &self,
        mut circuit: Circuit,
        schedule: Option<CheckpointSchedule>,
    ) -> Result<(f64, Vec<DcMismatchDerivative>)> {
        let resolve = |name| {
            circuit
                .node(name)
                .filter(|n| *n != GROUND)
                .ok_or_else(|| error(format!("unknown or grounded output {name}")))
        };
        let objective = match self.objective {
            Objective::Dc(name) => {
                let node = resolve(name)?;
                if schedule.is_none() {
                    let x = circuit.operating_point(None, None, &Backend::Sparse)?;
                    return Ok((x[node.0], Vec::new()));
                }
                // Request just the physical columns. An empty sparse loading
                // leaves their projection to the common draw and design maps.
                let result = circuit.dc_mismatch_projected(
                    (node, GROUND),
                    &self.probes,
                    &[[]],
                    None,
                    &Backend::Sparse,
                )?;
                return Ok((result.output, result.parameters));
            }
            Objective::Terminal(name) => TransientObjective::Terminal(resolve(name)?),
            Objective::Average { node, t1, t2 } => TransientObjective::Average {
                node: resolve(node)?,
                t1,
                t2,
            },
            Objective::Crossing {
                node,
                threshold,
                direction,
            } => TransientObjective::Crossing {
                node: resolve(node)?,
                threshold,
                direction,
            },
        };
        let (config, stop) = self
            .transient
            .as_ref()
            .ok_or_else(|| error("missing .tran"))?;
        let config = if circuit.traits().nonlinear()
            && circuit.min_source_edge_time_before(*stop).is_finite()
        {
            // At a switching edge, relaxing the deck ceiling or rounding LTE
            // proposals to a ladder can move the terminal voltage and introduce
            // jumps as the draw changes. Use sim's controller for both sweeps.
            self.base.transient_config()?
        } else {
            // With smooth drives and nonlinear charge, small changes in the
            // adaptive history can swamp the HL-RF residual.
            let mut config = config.clone();
            config.step_ladder = circuit.nonlinear_nodal_charge();
            config
        };
        let mut sim = Simulator::new(circuit, config, vec![], true)?;
        if let Some(schedule) = schedule {
            let result = checkpointed_objective_sensitivity(
                &mut sim,
                *stop,
                objective,
                &self.probes,
                schedule,
            )?;
            return Ok((result.value(), result.gradients));
        }
        // As in the checkpointed forward sweep, let step choose each accepted
        // endpoint up to the next source breakpoint or stop. Observe only
        // accepted steps, using the same dense interpolant as the taped probes.
        let mut measurement = Measurement::new(objective, sim.time, *stop, sim.x.len())?;
        sim.prepare_adjoint_replay()?;
        while sim.time < *stop {
            let prior = sim.previous_charge_sample().map(|s| s.time);
            let (step, _) = sim.step(*stop)?;
            measurement.observe_step(&sim, &step, prior)?;
            sim.recycle_step(step);
        }
        Ok((measurement.value()?, Vec::new()))
    }

    /// Re-solve the nearest point without spending the sampling budget.
    pub fn solve_mpp(&self, p: &[f64], config: &SixSigmaConfig) -> Result<MppReport> {
        self.solve_spec(self.spec, p, config, &SearchStats::default())
    }

    fn solve_spec(
        &self,
        spec: Spec,
        p: &[f64],
        config: &SixSigmaConfig,
        stats: &SearchStats,
    ) -> Result<MppReport> {
        let schedule = CheckpointSchedule::single_sweep(config.checkpoints)?;
        evaluate_with_grad_and_culprits(p, self.draws, &config.search, |u, p| {
            let (state, value) = self.evaluate_spec(spec, u, p, Some(schedule))?;
            stats.evaluations.fetch_add(1, Ordering::Relaxed);
            if u.iter().all(|&x| x == 0.) {
                stats.nominal.get_or_init(|| value);
            }
            if let Some(probes) = &stats.probes {
                probes.lock().unwrap().insert(draw_key(u), state.clone());
            }
            Ok(state)
        })
    }

    fn proposal(
        &self,
        p: &[f64],
        config: &SixSigmaConfig,
        mpp: &MppReport,
        stats: &SearchStats,
    ) -> Result<(Proposal, Vec<f64>)> {
        let mut edges = Vec::new();
        if let Spec::Window { lower, upper } = self.spec {
            // All starts can favor the same branch of the window margin.
            let mut sampling = config.clone();
            sampling.search.delta_beta_tol = BETA_BAND;
            for bound in [Spec::Lower(lower), Spec::Upper(upper)] {
                edges.push(self.solve_spec(bound, p, &sampling, stats)?);
            }
        }

        let mut shifts = Vec::new();
        for report in std::iter::once(mpp).chain(&edges) {
            shifts.push((report.beta, &report.u_star));
            for mode in &report.subgradient_bundle {
                shifts.push((mode.beta, &mode.u_star));
            }
        }
        shifts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let cutoff = shifts[0].0 + BETA_BAND;
        let mut proposal = Proposal::new(config.seed, self.draws);
        let mut weights = vec![0.];
        for (beta, u) in shifts {
            if beta > cutoff {
                break;
            }
            // Merge repeated convergence across searches as in danskin_mpp.
            if proposal.centers.iter().any(|v| {
                u.iter().zip(v).fold(0_f64, |r, (x, y)| r.hypot(x - y))
                    <= 64. * config.search.tolerance
            }) {
                continue;
            }
            proposal.centers.push(u.clone());
            // The mixture rejects the estimate if any selected mode
            // loses its mass on the sampler's grid.
            weights.push(normal_tail(beta));
        }
        weights[0] = weights.iter().sum::<f64>() / 7.;
        Ok((proposal, weights))
    }

    /// Search from the nominal and signed axis starts, then cross-check the
    /// local tails against a fresh defensive sample. Of the modes found by
    /// the search, those within two sigma of the closest share 7/8 in
    /// proportion to their FORM tails. The nominal mass bounds p/q by 8.
    pub fn analyze(&self, p: &[f64], config: &SixSigmaConfig) -> Result<SixSigmaReport> {
        let mut stats = SearchStats::default();
        let mut sampling = config.clone();
        let tie = config.search.delta_beta_tol;
        if !matches!(self.spec, Spec::Window { .. }) && (0.0..BETA_BAND).contains(&tie) {
            // The cutoff only filters converged modes. Search a single bound
            // once at the sampling width, keeping its probes for the local fit.
            sampling.search.delta_beta_tol = BETA_BAND;
            stats.probes = Some(Mutex::default());
        }
        let wide = self.solve_spec(self.spec, p, &sampling, &stats)?;
        let (proposal, weights) = self.proposal(p, config, &wide, &stats)?;
        let mpp = stats.local_report(p, &config.search, wide)?;
        let mut variation_culprits: Vec<_> = mpp
            .grad_u_importance
            .iter()
            .enumerate()
            .map(|(parameter_index, &score)| Culprit {
                parameter_index,
                score,
            })
            .collect();
        variation_culprits.sort_by(|a, b| {
            b.score
                .total_cmp(&a.score)
                .then_with(|| a.parameter_index.cmp(&b.parameter_index))
        });

        let count = proposal.centers.len();
        let n = config.samples as f64;
        let sampling = MixtureIsConfig {
            samples: config.samples,
            workers: config.search.workers,
            min_ess: (0.02 * n).max(16.),
            weights: &weights,
            scales: &vec![1.; count],
            half_space_cover: false,
        };
        let importance = estimate_multi_spec_union_failure(&proposal, sampling, |u| {
            // The mixture routine uses strict negativity. Include equality
            // and let any failed circuit solve veto the entire estimate.
            [match self.evaluate(u, p, None) {
                Ok(state) if state.g == 0. => -f64::MIN_POSITIVE,
                Ok(state) => state.g,
                Err(_) => f64::NAN,
            }]
        })
        .map_err(|why| {
            error(format!(
                "SPICE importance sampling failed ({})",
                why.label()
            ))
        })?;
        // Kish size of the event contributions is (sum X)^2 / sum X^2.
        let standard_error =
            importance.p_union * ((n / importance.failure_ess - 1.).max(0.) / (n - 1.)).sqrt();
        Ok(SixSigmaReport {
            nominal_value: stats
                .nominal
                .into_inner()
                .ok_or_else(|| error("missing nominal SPICE evaluation"))?,
            spice_evaluations: stats.evaluations.into_inner() + config.samples,
            mpp,
            variation_culprits,
            proposal_centers: proposal.centers,
            importance,
            standard_error,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Variation::{LogNormal, Normal};

    // Resolve the gate ramp with a 10 ps ceiling. At the six-sigma point
    // this agrees with reltol=1e-11 to within 1 uV without requiring tens
    // of thousands of accepted steps per draw in the sampling tests.
    const DISCHARGE: &str = "* Diode-clamped, resistor-loaded NMOS discharge
.param vt=400m gain=170u leakage=100f width=4u bias=2.2k load=1p
.options method=trbdf2 reltol=1e-5 abstol=1e-16 vntol=1e-13
Vdd rail 0 1.2
Vgate gate 0 PULSE(0 1.2 100p 200p 200p 5n 12n)
Rbias rail out {bias}
Cload out 0 {load}
M1 out gate 0 0 ndrive W={width} L=500n
D1 out 0 clamp
.model ndrive nmos(level=1 vto={vt} kp={gain} lambda=0.03)
.model clamp d(is={leakage} n=1)
.tran 100p 2n 0 10p
.end";

    fn discharge(upper: f64) -> Result<SixSigmaDesignAnalyzer<'static>> {
        SixSigmaDesignAnalyzer::new(
            DISCHARGE,
            &[
                ("vt", Normal(0.012)),
                ("gain", LogNormal(0.03)),
                ("leakage", LogNormal(0.18)),
                ("bias", LogNormal(0.025)),
                ("load", LogNormal(0.04)),
            ],
            &["width", "bias", "load"],
            Objective::Terminal("out"),
            Spec::Upper(upper),
        )
    }

    fn config(workers: usize, samples: usize) -> SixSigmaConfig {
        SixSigmaConfig {
            search: MppConfig {
                workers,
                ..Default::default()
            },
            samples,
            ..Default::default()
        }
    }

    fn check_sampling(report: &SixSigmaReport) {
        let mpp = &report.mpp;
        let sample = report.importance;
        let sorm = mpp.pf_sorm_breitung.unwrap();
        eprintln!(
            "beta={:.8} FORM={:.6e} SORM={sorm:.6e} IS={:.6e} SE={:.3e} failure ESS={:.1}",
            mpp.beta, mpp.pf_form, sample.p_union, report.standard_error, sample.failure_ess,
        );
        assert_eq!(report.regime(), SixSigmaRegime::Smooth);
        assert!(sample.ess > 100. && sample.failure_ess > 100.);
        assert!(report.standard_error > 0. && report.standard_error < 0.1 * sample.p_union);
        assert!((sample.p_union - sorm).abs() < 4. * report.standard_error);
        assert!((sample.beta_union - mpp.beta).abs() < 0.1);
    }

    // V(out) = (1 + 0.1 u) / 2.
    const DIVIDER: &str = ".param supply=1
Vin in 0 {supply}
R1 in out 1k
R2 out 0 1k
.op
.end";

    fn divider(spec: Spec) -> Result<SixSigmaDesignAnalyzer<'static>> {
        SixSigmaDesignAnalyzer::new(
            DIVIDER,
            &[("supply", Normal(0.1))],
            &["supply"],
            Objective::Dc("out"),
            spec,
        )
    }

    #[test]
    fn dc_divider_matches_exact_six_sigma_tail() -> Result<()> {
        let analyzer = divider(Spec::Upper(0.8))?;
        let report = analyzer.analyze(analyzer.nominal_design(), &config(1, 2048))?;
        let exact = 9.865_876_450_376_98e-10; // Phi(-6)
        assert!((report.mpp.beta - 6.).abs() < 1e-10);
        assert!((report.mpp.pf_form / exact - 1.).abs() < 1e-10);
        assert_eq!(report.mpp.pf_sorm_breitung, Some(report.mpp.pf_form));
        check_sampling(&report);
        Ok(())
    }

    #[test]
    fn yield_single_limit_samples_both_modes_of_a_maximum() -> Result<()> {
        // On opposite sides of 3 V only the higher input is connected.
        // On the same side any weighted average stays on that side. Thus
        // V(out) >= 3 iff max(x, y) >= 3, with independent Gaussian inputs.
        let deck = ".param x=80.75m y=-20.25m
Vx a 0 {x}
Vy b 0 {y}
Ex ax 0 a 0 0.5
Ey by 0 b 0 0.5
Sx a out ax b 1m 1e15 -1.5 0
Sy b out by a 1m 1e15 -1.5 0
Eneg neg 0 out 0 -1
.op
.end";
        let run = |node, spec, workers| {
            let analyzer = SixSigmaDesignAnalyzer::new(
                deck,
                &[("x", Normal(1.)), ("y", Normal(1.))],
                &["x", "y"],
                Objective::Dc(node),
                spec,
            )?;
            analyzer.analyze(analyzer.nominal_design(), &config(workers, 4096))
        };
        let upper = run("out", Spec::Upper(3.), 1)?;
        let window = run(
            "out",
            Spec::Window {
                lower: -50.,
                upper: 3.,
            },
            4,
        )?;
        let lower = run("neg", Spec::Lower(-3.), 8)?;
        let px = normal_tail(3. - 0.08075);
        let py = normal_tail(3. + 0.02025);
        let exact = px + py - px * py;
        eprintln!(
            "exact={exact:.6e} upper={:.6e} ({:.5} sigma) window={:.6e} lower={:.6e}",
            upper.importance.p_union,
            upper.importance.beta_union,
            window.importance.p_union,
            lower.importance.p_union,
        );
        assert!((2.7..2.8).contains(&upper.importance.beta_union));
        assert!((upper.importance.p_union - exact).abs() < 4. * upper.standard_error);
        assert_eq!(upper.regime(), SixSigmaRegime::Smooth);
        assert!(upper.mpp.subgradient_bundle.is_empty());
        assert_eq!(upper.proposal_centers.len(), 2);
        assert_eq!(upper.proposal_centers, window.proposal_centers);
        assert_eq!(upper.proposal_centers, lower.proposal_centers);
        assert_eq!(upper.importance, window.importance);
        assert_eq!(upper.importance, lower.importance);
        Ok(())
    }

    #[test]
    fn yield_single_limit_samples_off_axis_modes_in_one_search() -> Result<()> {
        // Rotate two independent unit normals. The switch pair selects
        // max(a, b), where a and b still have independent unit variance.
        let analyzer = SixSigmaDesignAnalyzer::new(
            ".param x=76m y=32m
Vx x 0 {x}
Vy y 0 {y}
Eax ax 0 x 0 0.8
Eay a ax y 0 0.6
Ebx bx 0 x 0 -0.6
Eby b bx y 0 0.8
Sa a out a b 1 1e30 0 0
Sb b out b a 1 1e30 0 0
.end",
            &[("x", Normal(1.)), ("y", Normal(1.))],
            &["x", "y"],
            Objective::Dc("out"),
            Spec::Upper(3.),
        )?;
        let p = analyzer.nominal_design();
        let cfg = config(4, 4096);
        let stats = SearchStats::default();
        let local = analyzer.solve_spec(analyzer.spec, p, &cfg, &stats)?;
        let report = analyzer.analyze(p, &cfg)?;
        assert_eq!(
            report.spice_evaluations,
            stats.evaluations.into_inner() + cfg.samples
        );
        assert_eq!(report.mpp.regime, MppRegime::Smooth);
        assert_eq!(report.mpp.grad_beta_wrt_p, local.grad_beta_wrt_p);
        assert_eq!(report.mpp.pf_sorm_breitung, local.pf_sorm_breitung);
        assert_eq!(report.mpp.culprits, local.culprits);

        // Nominal a = 0.08 and b = -0.02. Both projections are off-axis.
        let expected = [[2.92 * 0.8, 2.92 * 0.6], [-3.02 * 0.6, 3.02 * 0.8]];
        assert_eq!(report.proposal_centers.len(), expected.len());
        for (center, target) in report.proposal_centers.iter().zip(expected) {
            assert!((center[0] - target[0]).hypot(center[1] - target[1]) < 1e-9);
        }
        let (pa, pb) = (normal_tail(2.92), normal_tail(3.02));
        assert!(
            (report.importance.p_union - (pa + pb - pa * pb)).abs() < 4. * report.standard_error
        );
        Ok(())
    }

    #[test]
    fn yield_rectifier_covers_both_tails_or_withholds_the_estimate() -> Result<()> {
        // The small switch offset selects a nonzero derivative at zero.
        // Above 1 mV the failure event is exactly |x| >= upper.
        let run = |mean, upper| {
            let analyzer = SixSigmaDesignAnalyzer::new(
                ".param x=0
Vin a 0 {x}
Eneg b 0 a 0 -1
Sp a out a 0 1 1e30 -1m 0
Sn b out 0 a 1 1e30 1m 0
.end",
                &[("x", Normal(1.))],
                &["x"],
                Objective::Dc("out"),
                Spec::Upper(upper),
            )?;
            analyzer.analyze(&[mean], &config(4, 4096))
        };
        let symmetric = run(0., 3.)?;
        assert_eq!(symmetric.proposal_centers.len(), 2);
        assert!(
            (symmetric.importance.p_union - 2. * normal_tail(3.)).abs()
                < 4. * symmetric.standard_error
        );
        // At beta 20 and 21.9 both modes are in band, but the second
        // mixture mass rounds to zero on the 52-bit sampling grid.
        assert_eq!(
            run(0.95, 20.95).err(),
            Some(error(
                "SPICE importance sampling failed (unsupported_distribution)"
            ))
        );
        Ok(())
    }

    fn rlc(tran: &str, options: &str) -> Result<SixSigmaDesignAnalyzer<'static>> {
        let deck = format!(
            ".param cap=100p
{options}
Vstep in 0 PWL(0 0 1n 0 1.001n 1)
R1 in n 10
L1 n out 1u
C1 out 0 {{cap}}
.tran {tran}
.end"
        );
        SixSigmaDesignAnalyzer::new(
            &deck,
            &[("cap", LogNormal(0.03))],
            &["cap"],
            Objective::Terminal("out"),
            Spec::Upper(0.83),
        )
    }

    #[test]
    fn yield_transient_resolves_rlc_step_between_print_times() -> Result<()> {
        // Series RLC step response, evaluated at the midpoint of the
        // 1 ps rise (the averaging error is below 1 nV).
        let t = 14e-9 - 0.5e-12;
        let alpha: f64 = 10. / (2. * 1e-6);
        let omega = (1. / (1e-6 * 100e-12) - alpha * alpha).sqrt();
        let exact =
            1. - (-alpha * t).exp() * ((omega * t).cos() + alpha / omega * (omega * t).sin());
        let run = |tran| {
            let analyzer = rlc(tran, "")?;
            analyzer.analyze(analyzer.nominal_design(), &config(4, 512))
        };
        let uncapped = rlc("10n 15n", "")?;
        let (settings, stop) = uncapped.transient.as_ref().unwrap();
        assert_eq!(settings.max_step, stop / 50.);
        assert_eq!(settings.initial_step, 0.01 * settings.max_step);
        let coarse = check_determinism(&uncapped, 512)?;
        let fine = run("0.1n 15n")?;
        let capped = run("10n 15n 0 0.1n")?;
        // Also check the common SPICE reltol of 1e-3, looser than the
        // deck reader's default of 1e-4.
        let loose = check_determinism(&rlc("10n 15n", ".options reltol=1e-3")?, 512)?;
        for r in [&coarse, &fine, &capped, &loose] {
            eprintln!(
                "V(out)={:.7} beta={:.5} sigma={:.5}",
                r.nominal_value, r.mpp.beta, r.importance.beta_union
            );
            // The closed form reaches 0.83 V at cap = 100 pF * exp(-0.03 * 1.790715).
            assert!((r.mpp.beta - 1.790715).abs() < 0.05);
            assert!((r.importance.beta_union - 1.8).abs() < 0.15);
            assert!((r.nominal_value - exact).abs() < 1e-3);
        }
        assert_eq!(coarse.nominal_value.to_bits(), fine.nominal_value.to_bits());
        assert_eq!(coarse.importance, fine.importance);
        assert!((capped.nominal_value - exact).abs() < 2e-5);
        Ok(())
    }

    fn richardson(h: f64, value: impl Fn(f64) -> Result<f64>) -> Result<f64> {
        let central = |h: f64| -> Result<f64> { Ok((value(h)? - value(-h)?) / (2. * h)) };
        Ok((4. * central(h / 2.)? - central(h)?) / 3.)
    }

    #[test]
    fn uncapped_rlc_checkpoint_matches_forward_value_and_richardson_gradients() -> Result<()> {
        let cfg = config(4, 0);
        for options in ["", ".options reltol=1e-3"] {
            let analyzer = rlc("10n 15n", options)?;
            let p = analyzer.nominal_design();
            let schedule = CheckpointSchedule::single_sweep(cfg.checkpoints)?;
            let (taped, value) = analyzer.evaluate_spec(analyzer.spec, &[0.], p, Some(schedule))?;
            let (_, forward) = analyzer.evaluate_spec(analyzer.spec, &[0.], p, None)?;
            assert_eq!(value.to_bits(), forward.to_bits());

            let cap = p[0];
            let margin = richardson(cap * 1e-3, |d| {
                Ok(analyzer.evaluate(&[0.], &[cap + d], None)?.g)
            })?;
            let draw = richardson(1e-2, |u| Ok(analyzer.evaluate(&[u], p, None)?.g))?;
            let beta = richardson(cap * 1e-3, |d| {
                Ok(analyzer.solve_mpp(&[cap + d], &cfg)?.beta)
            })?;
            let mpp = analyzer.solve_mpp(p, &cfg)?;
            for (adjoint, oracle) in [
                (taped.grad_p[0], margin),
                (taped.grad_u[0], draw),
                (mpp.grad_beta_wrt_p.unwrap()[0], beta),
            ] {
                let relative = (adjoint - oracle).abs() / oracle.abs();
                eprintln!("RLC adjoint={adjoint:e} oracle={oracle:e} relative={relative:e}");
                assert!(relative <= 1e-4);
            }
        }
        Ok(())
    }

    #[test]
    fn asymmetric_window_samples_both_tails_with_one_smooth_mpp() -> Result<()> {
        let analyzer = divider(Spec::Window {
            lower: 0.35,
            upper: 0.655,
        })?;
        let report = analyzer.analyze(analyzer.nominal_design(), &config(4, 4096))?;
        assert_eq!(report.regime(), SixSigmaRegime::Smooth);
        assert!(report.mpp.subgradient_bundle.is_empty());
        assert!((report.mpp.beta - 3.).abs() < 1e-10);
        assert!((report.mpp.grad_beta_wrt_p.unwrap()[0] - 10.).abs() < 1e-10);
        assert_eq!(report.proposal_centers.len(), 2);
        assert!((report.proposal_centers[0][0] + 3.).abs() < 1e-10);
        assert!((report.proposal_centers[1][0] - 3.1).abs() < 1e-10);
        let exact = normal_tail(3.) + normal_tail(3.1);
        let sample = report.importance;
        eprintln!(
            "asymmetric window exact={exact:.6e} IS={:.6e} SE={:.3e} ESS={:.1} failure ESS={:.1}",
            sample.p_union, report.standard_error, sample.ess, sample.failure_ess,
        );
        assert!(sample.ess > 400. && sample.failure_ess > 400.);
        assert!((sample.p_union - exact).abs() < 4. * report.standard_error);
        Ok(())
    }

    #[test]
    fn window_proposal_respects_beta_band_and_defensive_weight() -> Result<()> {
        let mut cfg = config(1, 0);
        // All window starts favor the upper edge at +3. Search the lower
        // edge independently, just inside (-4.9) and outside (-5.1) the band.
        cfg.search.start_radius = 0.01;
        let proposal = |lower| {
            let analyzer = divider(Spec::Window { lower, upper: 0.65 })?;
            let p = analyzer.nominal_design();
            analyzer.proposal(
                p,
                &cfg,
                &analyzer.solve_mpp(p, &cfg)?,
                &SearchStats::default(),
            )
        };
        let (inside, weights) = proposal(0.255)?;
        assert_eq!(inside.centers.len(), 2);
        assert!((weights[0] / weights.iter().sum::<f64>() - 0.125).abs() < 1e-14);
        let tail_ratio = normal_tail(4.9) / normal_tail(3.);
        assert!((weights[2] / weights[1] / tail_ratio - 1.).abs() < 1e-10);
        let (outside, _) = proposal(0.245)?;
        assert_eq!(outside.centers.len(), 1);
        assert!((outside.centers[0][0] - 3.).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn duplicate_axes_and_invalid_windows_fail_closed() {
        let build = |draws: &[(&str, Variation)], design: &[&str]| {
            SixSigmaDesignAnalyzer::new(
                DIVIDER,
                draws,
                design,
                Objective::Dc("out"),
                Spec::Upper(0.8),
            )
            .err()
        };
        let draw = ("supply", Normal(0.1));
        assert_eq!(
            build(&[draw], &["supply", "SUPPLY"]),
            Some(error("duplicate design parameter SUPPLY"))
        );
        assert_eq!(
            build(&[draw, ("SUPPLY", Normal(0.1))], &["supply"]),
            Some(error("invalid or duplicate variation for SUPPLY"))
        );
        for lower in [0.6, 0.7] {
            assert_eq!(
                divider(Spec::Window { lower, upper: 0.6 }).err(),
                Some(error("invalid specification window"))
            );
        }
    }

    #[test]
    fn nonlinear_transient_six_sigma_danskin_vs_resolved_richardson() -> Result<()> {
        let analyzer = discharge(0.50755)?;
        let cfg = config(4, 4096);
        let p = analyzer.nominal_design();
        let report = analyzer.analyze(p, &cfg)?;
        check_sampling(&report);
        let r = &report.mpp;
        assert!((6.0..6.01).contains(&r.beta));
        assert_eq!(r.principal_curvatures.len(), 4);
        assert!(r.principal_curvatures[0] < 0. && r.principal_curvatures[3] > 0.);
        let boundary = analyzer.evaluate(&r.u_star, p, None)?;
        assert!(boundary.g.abs() < 1e-11);
        assert!(r.grad_u_importance.iter().all(|&x| x > 0.));
        assert!((r.grad_u_importance.iter().sum::<f64>() - 1.).abs() < 1e-13);
        assert_eq!(report.variation_culprits[0].parameter_index, 1);
        assert_eq!(r.culprits[0].parameter_index, 1);

        // Independent, cold, multi-start optimizations. Only distances enter
        // the oracle, including for R and C whose loadings change with p.
        let mut peak = 0_f64;
        for (i, &adjoint) in r.grad_beta_wrt_p.as_ref().unwrap().iter().enumerate() {
            let distance = |offset: f64| -> Result<f64> {
                let mut perturbed = p.to_vec();
                perturbed[i] += offset;
                let other = analyzer.solve_mpp(&perturbed, &cfg)?;
                assert_eq!(other.regime, MppRegime::Smooth);
                Ok(other.beta)
            };
            let oracle = richardson(p[i] * 1e-3, distance)?;
            let relative = (adjoint - oracle).abs() / oracle.abs();
            assert!(
                relative <= 1e-4,
                "p[{i}] adjoint={adjoint:e} oracle={oracle:e} relative={relative:e}"
            );
            peak = peak.max(relative);
        }
        eprintln!(
            "MOS/diode/RC, 5 draws, 3 design axes, peak Richardson relative error {peak:.3e}"
        );
        Ok(())
    }

    #[test]
    fn three_design_steps_increase_beta_and_reduce_sampled_failures() -> Result<()> {
        let analyzer = discharge(0.485)?;
        let mut cfg = config(4, 2048);
        let mut p = analyzer.nominal_design().to_vec();
        let mut report = analyzer.analyze(&p, &cfg)?;
        check_sampling(&report);
        assert!((3.45..3.55).contains(&report.mpp.beta));
        for _ in 0..3 {
            // Ascend in fractional coordinates so metres, ohms and farads
            // share a single 3% Euclidean step budget.
            let gradient = report.mpp.grad_beta_wrt_p.as_ref().unwrap();
            let norm = p
                .iter()
                .zip(gradient)
                .fold(0_f64, |r, (x, g)| r.hypot(x * g));
            for (x, g) in p.iter_mut().zip(gradient) {
                *x += 0.03 * *x * *x * g / norm;
            }
            cfg.seed += 1;
            let next = analyzer.analyze(&p, &cfg)?;
            check_sampling(&next);
            assert!(next.mpp.beta > report.mpp.beta + 0.5);
            assert!(
                next.importance.p_union + 4. * next.standard_error
                    < report.importance.p_union - 4. * report.standard_error
            );
            report = next;
        }
        assert!(report.mpp.beta >= 6. && report.importance.beta_union >= 6.);
        Ok(())
    }

    #[test]
    fn symmetric_diode_window_returns_clarke_bundle_and_samples_both_tails() -> Result<()> {
        let deck = "* Matched diode limiter
.param offset=0
.options reltol=1e-11 abstol=1e-16 vntol=1e-13
Vin in 0 {offset}
R1 in out 1k
Dhi out 0 diode
Dlo 0 out diode
.model diode d(is=1p n=1)
.op
.end";
        let analyzer = SixSigmaDesignAnalyzer::new(
            deck,
            &[("offset", Normal(0.1))],
            &["offset"],
            Objective::Dc("out"),
            Spec::Window {
                lower: -0.45,
                upper: 0.45,
            },
        )?;
        let report = analyzer.analyze(analyzer.nominal_design(), &config(4, 2048))?;
        assert_eq!(report.regime(), SixSigmaRegime::SubgradientOrMfisFallback);
        let r = &report.mpp;
        assert_eq!(r.regime, MppRegime::MultiMppSubgradient);
        assert!(r.recommend_mfis);
        assert_eq!(r.grad_beta_wrt_p, None);
        assert_eq!(r.pf_sorm_breitung, None);
        assert_eq!(r.subgradient_bundle.len(), 2);
        let modes = &r.subgradient_bundle;
        assert!((modes[0].u_star[0] + modes[1].u_star[0]).abs() < 1e-9);
        for mode in modes {
            // The input needed to reach either edge is independent of the
            // location parameter. The two derivatives are +/- 1/sigma.
            assert!((mode.grad_beta_wrt_p[0] + mode.u_star[0].signum() * 10.).abs() < 1e-10);
        }
        assert!((report.importance.p_union - 2. * r.pf_form).abs() < 4. * report.standard_error);
        Ok(())
    }

    #[test]
    fn balanced_mos_pair_rejects_nearly_singular_breitung_factor() -> Result<()> {
        // Summing the two saturated currents cancels the linear imbalance.
        // In volts, g is approximately 0.08 + 0.02 u0 - 0.0025 u1^2,
        // up to leakage. At beta = 4 the tangent curvature is -1/4.
        let deck = "* Balanced square-law pair, common load
.param supply=2 imbalance=0
.options reltol=1e-11 abstol=1e-16 vntol=1e-13
Vdd rail 0 {supply}
Vref ref 0 1
Voffset plus ref {imbalance}
Emirror minus ref plus ref -1
Rload rail out 1k
M1 out plus 0 0 nm w=1u l=1u
M2 out minus 0 0 nm w=1u l=1u
.model nm nmos(level=1 vto=0.5 kp=1m lambda=0)
.op
.end";
        let analyzer = SixSigmaDesignAnalyzer::new(
            deck,
            &[("supply", Normal(0.02)), ("imbalance", Normal(0.05))],
            &["supply"],
            Objective::Dc("out"),
            Spec::Lower(1.67),
        )?;
        let report = analyzer.analyze(analyzer.nominal_design(), &config(4, 1024))?;
        assert_eq!(report.regime(), SixSigmaRegime::SubgradientOrMfisFallback);
        let r = report.mpp;
        let MppRegime::SingularCurvatureFallback { min_factor } = r.regime else {
            panic!("unexpected regime {:?}", r.regime);
        };
        assert!(min_factor.abs() < 1e-6);
        assert!((r.beta - 4.).abs() < 1e-6);
        assert_eq!(r.grad_beta_wrt_p, None);
        assert_eq!(r.breitung_factor, None);
        assert_eq!(r.pf_sorm_breitung, None);
        assert!(r.recommend_mfis);
        Ok(())
    }

    #[test]
    fn nonlinear_transient_one_and_four_workers_are_bit_identical() -> Result<()> {
        check_determinism(&discharge(0.50755)?, 1024)?;
        Ok(())
    }

    fn check_determinism(
        analyzer: &SixSigmaDesignAnalyzer<'_>,
        samples: usize,
    ) -> Result<SixSigmaReport> {
        let run = |workers| analyzer.analyze(analyzer.nominal_design(), &config(workers, samples));
        let snapshot = |report: &SixSigmaReport| {
            let r = &report.mpp;
            assert_eq!(r.regime, MppRegime::Smooth);
            assert!(!r.recommend_mfis && r.subgradient_bundle.is_empty());
            let i = report.importance;
            let bits: Vec<_> = [
                report.nominal_value,
                r.beta,
                r.pf_form,
                r.pf_sorm_breitung.unwrap(),
                r.breitung_factor.unwrap(),
                i.p_union,
                i.beta_union,
                i.ess,
                i.failure_ess,
                i.ci_low,
                i.ci_high,
                report.standard_error,
            ]
            .iter()
            .chain(&r.u_star)
            .chain(&r.alpha)
            .chain(&r.grad_u_importance)
            .chain(r.grad_beta_wrt_p.as_ref().unwrap())
            .chain(&r.principal_curvatures)
            .chain(report.proposal_centers.iter().flatten())
            .map(|x| x.to_bits())
            .collect();
            let ranking = |v: &[Culprit]| {
                v.iter()
                    .map(|c| (c.parameter_index, c.score.to_bits()))
                    .collect::<Vec<_>>()
            };
            (
                bits,
                ranking(&report.variation_culprits),
                ranking(&r.culprits),
                i.failures,
                report.spice_evaluations,
            )
        };
        let serial = run(1)?;
        let expected = snapshot(&serial);
        assert_eq!(expected, snapshot(&run(4)?));
        assert_eq!(expected, snapshot(&run(8)?));
        Ok(serial)
    }

    #[test]
    fn yield_saturated_buffer_tracks_the_internal_inverter_trip() -> Result<()> {
        let deck = ".param vt=0.4
.model n1 nmos level=1 vto={vt} kp=200u lambda=0.05
.model n nmos level=1 vto=0.4 kp=200u lambda=0.05
.model p pmos level=1 vto=-0.4 kp=100u lambda=0.05
Vdd vdd 0 1.2
Vin a 0 0.54
Mn1 b a 0 0 n1 w=2u l=1u
Mp1 b a vdd vdd p w=4u l=1u
Mn2 c b 0 0 n w=2u l=1u
Mp2 c b vdd vdd p w=4u l=1u
.end";
        // Equal overdrives put both nodes at half supply at vt = 0.28 V.
        for sd in [0.020, 0.015, 0.010, 0.005, 0.018] {
            for (node, spec) in [("b", Spec::Lower(0.6)), ("c", Spec::Upper(0.6))] {
                let a = SixSigmaDesignAnalyzer::new(
                    deck,
                    &[("vt", Normal(sd))],
                    &["vt"],
                    Objective::Dc(node),
                    spec,
                )?;
                let mpp = a.solve_mpp(a.nominal_design(), &config(1, 0))?;
                assert!((mpp.u_star[0] + 0.12 / sd).abs() < 1e-9, "{mpp:?}");
                assert!((mpp.grad_beta_wrt_p.unwrap()[0] * sd - 1.).abs() < 1e-10);
            }
        }
        Ok(())
    }

    #[test]
    fn hot_mos_threshold_spread_matches_the_operating_point_limit() -> Result<()> {
        let deck = ".param vt=0.5
V1 g 0 1
Vdd vdd 0 2
R1 vdd out 2k
M1 out g 0 0 n W=10u L=1u
.model n nmos(level=1 vto={vt} kp=100u lambda=0.05)
.temp 50
.op
.end";
        let a = SixSigmaDesignAnalyzer::new(
            deck,
            &[("vt", Normal(0.02))],
            &["vt"],
            Objective::Dc("out"),
            Spec::Lower(1.68),
        )?;
        let mpp = a.solve_mpp(a.nominal_design(), &config(1, 0))?;
        // A direct DC solve brackets the boundary between 0.4485 and 0.4486 V.
        assert!((2.57..2.575).contains(&mpp.beta), "{mpp:?}");
        Ok(())
    }

    #[test]
    fn mos_temperature_gradients_match_draw_and_design_perturbations() -> Result<()> {
        for (kind, sign, temp) in [("nmos", 1., 50.), ("pmos", -1., -20.)] {
            let deck = format!(
                ".param vt={} gain=100u
Vg g 0 {sign}
Vdd rail 0 {}
R1 rail out 2k
M1 out g 0 0 dut w=4u l=1u
M2 out g 0 0 dut w=6u l=1u temp=85
.model dut {kind}(level=1 vt0={{vt}} kp={{gain}} lambda=0.05 tnom=30)
.temp {temp}
.op
.end",
                sign * 0.5,
                sign * 2.
            );
            let a = SixSigmaDesignAnalyzer::new(
                &deck,
                &[("vt", Normal(0.02)), ("gain", LogNormal(0.04))],
                &["vt", "gain"],
                Objective::Dc("out"),
                Spec::Lower(0.),
            )?;
            let u = [0.35, -0.5];
            let p = a.nominal_design();
            let state = a.evaluate(&u, p, Some(CheckpointSchedule::single_sweep(4)?))?;
            for i in 0..2 {
                let perturb = |delta: f64, draw: bool| {
                    let (mut u, mut p) = (u, p.to_vec());
                    if draw {
                        u[i] += delta;
                    } else {
                        p[i] += delta;
                    }
                    a.evaluate(&u, &p, None).map(|s| s.g)
                };
                for (draw, step, gradient) in [
                    (true, 1e-4, state.grad_u[i]),
                    (false, p[i].abs() * 1e-5, state.grad_p[i]),
                ] {
                    let fd = (perturb(step, draw)? - perturb(-step, draw)?) / (2. * step);
                    assert!(
                        (gradient / fd - 1.).abs() < 1e-6,
                        "{kind} {i}: {gradient} vs {fd}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn parallel_card_spreads_match_separate_devices_and_gradients() -> Result<()> {
        for (deck, card, name, sigma, objective, lower) in [
            (
                ".param r=2k\nV1 in 0 1\nR2 out 0 1k",
                "R1 in out {r}",
                "r",
                200.,
                Objective::Dc("out"),
                0.4,
            ),
            (
                ".param i=0.5m\nR2 out 0 1k",
                "I1 0 out dc {i}",
                "i",
                0.05e-3,
                Objective::Dc("out"),
                0.7,
            ),
            (
                ".param c=0.5p\nV1 in 0 pwl(0 0 1p 1)\nR2 in out 1k\n.tran 1p 1n",
                "C1 out 0 {c}",
                "c",
                0.05e-12,
                Objective::Terminal("out"),
                0.55,
            ),
        ] {
            let build = |devices: &str| {
                SixSigmaDesignAnalyzer::new(
                    &format!("{deck}\n{devices}\n.end"),
                    &[(name, Normal(sigma))],
                    &[name],
                    objective,
                    Spec::Lower(lower),
                )
            };
            let parallel = build(&format!("{card} m=2"))?;
            let pair = build(&format!("{card}\n{}", card.replacen('1', "1b", 1)))?;
            let evaluate = |a: &SixSigmaDesignAnalyzer<'_>| {
                a.evaluate(
                    &[0.75],
                    a.nominal_design(),
                    Some(CheckpointSchedule::single_sweep(4)?),
                )
            };
            let a = evaluate(&parallel)?;
            let b = evaluate(&pair)?;
            for (got, want) in [
                (a.g, b.g),
                (a.grad_p[0], b.grad_p[0]),
                (a.grad_u[0], b.grad_u[0]),
            ] {
                assert!((got / want - 1.).abs() < 1e-8, "{card} {got} vs {want}");
            }
            if name != "c" {
                let mpp = parallel.solve_mpp(parallel.nominal_design(), &config(1, 0))?;
                let expected = if name == "r" { 5. } else { 3. };
                assert!((mpp.beta - expected).abs() < 1e-7);
            }
            assert!(build(&format!("{card} m={{{name}}}")).is_err());
        }
        Ok(())
    }

    #[test]
    fn tied_stamps_add_and_unmapped_joint_changes_fail_closed() -> Result<()> {
        let deck = ".param supply=1 rb=1k
Vin in 0 {supply}
R1 in mid {rb}
R2 mid out {rb}
R3 out 0 2k
.end";
        let build = |text: &str| {
            SixSigmaDesignAnalyzer::new(
                text,
                &[("supply", Normal(0.05))],
                &["rb"],
                Objective::Dc("out"),
                Spec::Upper(0.65),
            )
        };
        let analyzer = build(deck)?;
        // The input needed for 650 mV is 0.65 (1 + 2 rb / 2000).
        let r = analyzer.solve_mpp(analyzer.nominal_design(), &config(1, 0))?;
        assert!((r.beta - 6.).abs() < 1e-8);
        assert!((r.grad_beta_wrt_p.unwrap()[0] - 0.013).abs() < 1e-10);
        assert!(build(&deck.replace("{rb}", "{2*rb}")).is_err());
        let coupled = build(&deck.replace("2k", "{2000+(supply-1)*(rb-1000)}"))?;
        assert!(coupled.evaluate(&[1.], &[1100.], None).is_err());
        Ok(())
    }

    #[test]
    fn crossing_and_average_use_identical_primal_and_adjoint_measurements() -> Result<()> {
        for objective in [
            Objective::Average {
                node: "out",
                t1: 1e-9,
                t2: 2e-9,
            },
            Objective::Crossing {
                node: "out",
                threshold: 0.5,
                direction: CrossingDirection::Falling,
            },
        ] {
            let analyzer = SixSigmaDesignAnalyzer::new(
                DISCHARGE,
                &[("vt", Normal(0.012))],
                &["width"],
                objective,
                Spec::Upper(0.),
            )?;
            let p = analyzer.nominal_design();
            let taped = analyzer.evaluate(&[0.], p, Some(CheckpointSchedule::single_sweep(4)?))?;
            let primal = analyzer.evaluate(&[0.], p, None)?;
            assert_eq!(taped.g.to_bits(), primal.g.to_bits());
            assert!(taped.grad_u[0] < 0. && taped.grad_p[0] > 0.);
        }
        Ok(())
    }
}
