//! Closed-loop LDO sensitivities for a named, assembled MOS1 / RC circuit.
//!
//! The DC solution supplies both the small-signal bias and the initial charge
//! of the load transient. All gradients differentiate that solution. The
//! frequency and time grids and the additive load waveform are held fixed.
//! Extrema are over the supplied samples, including time zero for droop.
//! At an exact tie the Clarke subdifferential is the convex hull of all
//! returned branch gradients. Indices always refer to the original grid.
//!
//! For P design variables, K frequencies and N time steps the number of
//! solves is independent of P. One complex transpose serves both experiments
//! at each frequency. Each active droop sample gets its own reverse sweep
//! through its prefix. Forming and returning the gradient entries costs
//! at least O(P) per metric.

use crate::adjoint::{factor, PencilLu, StageCsc};
use crate::checkpoint_sens::MosPartial;
use crate::device::MeyerGate;
use crate::linear::Backend;
use crate::sparse_lu::{ComplexGpLu, GpLu, SparseLuBackend};
use crate::{
    error, voltage, ActiveStampSummary, BranchPool, Circuit, Complex64 as Z, DcMismatchParameter,
    DeviceEval, LocalStamp, Mos1, Node, Result, XfSource, GROUND,
};
use std::f64::consts::{LN_10, TAU};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 implementation private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// Independent source names are case insensitive. The input voltage source
/// feeds the regulator at its non-ground terminal, or its positive terminal
/// for a floating supply. The load sinks current from `output` to ground.
/// Source parameters retain the signed DC values on the cards, in SI units.
#[derive(Clone, Copy, Debug)]
pub struct LdoSpec<'a> {
    pub supply: &'a str,
    pub load: &'a str,
    pub output: Node,
    /// Positive frequencies in Hz, in any order. Repetitions are retained.
    pub frequencies_hz: &'a [f64],
    /// (absolute seconds, additional amperes sunk at the output). Each entry
    /// ends one backward Euler step. Time zero is implicit with no extra load.
    pub load_step: &'a [(f64, f64)],
    /// Width of the independent frequency sweep.
    pub workers: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Metric {
    pub value: f64,
    /// Signed derivatives in request order, per unit of the physical parameter.
    pub gradient: Vec<f64>,
    /// Parameter indices by decreasing |nominal * derivative|, then input order.
    pub culprits: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Extremum {
    pub value: f64,
    /// All active (zero-based index, differentiable branch) pairs in grid order.
    pub active: Vec<(usize, Metric)>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct FrequencyPoint {
    pub frequency_hz: f64,
    pub psrr_db: Metric,
    pub z_out_ohm: Metric,
    /// Diagnostic only. Direct derivative with the DC operating point frozen.
    pub fixed_bias_psrr_gradient: Vec<f64>,
}

/// Counts at the solve sites. Nonlinear work is reported separately from
/// the linear RHS counts. A complex RHS counts once.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolveCounts {
    pub dc_operating_points: usize,
    pub dc_iterations: usize,
    pub dc_forward: usize,
    pub dc_transpose: usize,
    pub ac_forward: usize,
    pub ac_transpose: usize,
    pub transient_steps: usize,
    pub transient_iterations: usize,
    pub transient_transpose: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct LdoReport {
    pub parameters: Vec<(String, f64)>,
    pub v_out_dc: Metric,
    /// Current drawn from the input supply less the external DC load, in A.
    pub i_q: Metric,
    /// Signed local slope dVout/dVin, in V/V.
    pub line_regulation: Metric,
    /// Signed local slope dVout/dIload, in V/A, positive load current sinking.
    pub load_regulation: Metric,
    pub sweep: Vec<FrequencyPoint>,
    pub worst_psrr_db: Extremum,
    pub peak_z_out_ohm: Extremum,
    /// (seconds, volts), starting at the DC operating point.
    pub waveform: Vec<(f64, f64)>,
    /// Vout(0) - min Vout(t), in volts.
    pub droop: Extremum,
    pub solves: SolveCounts,
}

fn finite(values: &[f64]) -> Result<()> {
    if values.iter().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(error("non-finite LDO solve or derivative"))
    }
}

fn selector(n: usize, node: Node, weight: f64) -> Vec<f64> {
    let mut rhs = vec![0.; n];
    rhs[node.0] = weight;
    rhs
}

struct Ports {
    input: Node,
    output: Node,
    load_dc: f64,
}

impl LdoSpec<'_> {
    /// Convert a grounded regulator input voltage to the signed source value.
    /// A floating source has no ground-referenced sweep direction.
    pub fn grounded_supply_polarity(&self, c: &Circuit) -> Option<f64> {
        match c.voltage_source_pins(c.branch(self.supply)?.0)? {
            [GROUND, _] => Some(-1.),
            [_, GROUND] => Some(1.),
            _ => None,
        }
    }

    fn validate(&self, c: &Circuit) -> Result<Ports> {
        if self.frequencies_hz.is_empty()
            || self
                .frequencies_hz
                .iter()
                .any(|&f| f <= 0. || !(TAU * f).is_finite())
        {
            return Err(error(
                "LDO requires a nonempty grid of finite positive frequencies",
            ));
        }
        if self.workers == 0 || self.load_step.is_empty() {
            return Err(error("LDO requires workers and a nonempty load-step grid"));
        }
        let mut last = 0.;
        for &(time, amps) in self.load_step {
            if !time.is_finite()
                || time <= last
                || !(time - last).recip().is_finite()
                || !amps.is_finite()
            {
                return Err(error("invalid LDO load step or non-increasing time"));
            }
            last = time;
        }
        let n = c.initial().len();
        if self.output.0 >= n || !c.named_voltages().any(|(_, v)| v == self.output) {
            return Err(error("LDO output must be a non-ground voltage node"));
        }

        // Check the whole assembly, including fixed devices. An unsupported
        // fixed nonlinear stamp would also invalidate the bias derivative.
        let (sources, drives) = c.xf_drives();
        let mut allowed = ActiveStampSummary {
            devices: c.mos_models().count() + c.meyer_gates().count(),
            ..Default::default()
        };
        let mut input = None;
        let mut load_dc = None;
        for (src, drive) in sources.iter().zip(drives) {
            let name = match src {
                XfSource::Voltage(name) => {
                    allowed.voltage_sources += 1;
                    if name.eq_ignore_ascii_case(self.supply) {
                        input = c.branch(name);
                    }
                    name
                }
                XfSource::Current(name) => {
                    allowed.current_sources += 1;
                    if name.eq_ignore_ascii_case(self.load) {
                        // A unit sink has RHS -e_out. The constant probe rules
                        // out a second, non-ground terminal.
                        let mut probe = vec![Z::new(1., 0.); n];
                        if drive.project(&probe) != Z::default() {
                            probe.fill(Z::default());
                            probe[self.output.0].re = 1.;
                            if drive.project(&probe) == Z::new(-1., 0.) {
                                load_dc = c.source_bias(name, 0., false);
                            }
                        }
                    }
                    name
                }
                XfSource::RfPort(_) => return Err(error("unsupported LDO RF port")),
            };
            // Only independent sources with DC coordinates may be rebased.
            let p = DcMismatchParameter::Primitive(format!("{name}.dc"));
            c.transient_derivative(&p, std::iter::empty())?;
        }
        if c.passive_linear_decomposition().active != allowed
            || c.mos_models().any(|m| !m.ac_charge_integrable())
            || c.max_source_frequency() != 0.
        {
            return Err(error(
                "unsupported LDO device, expected R, C, DC sources and MOS1",
            ));
        }
        c.check_checkpointed_adjoint()?;
        Ok(Ports {
            input: input.ok_or_else(|| error("unknown LDO supply voltage source"))?,
            output: self.output,
            load_dc: load_dc
                .ok_or_else(|| error("LDO load must sink current from output to ground"))?,
        })
    }
}

// A residual pullback is a sum of wf·F_p + wq·Q_p at fixed sample states.
// For linear devices the same primitive contracts G_p and C_p with the
// real and imaginary parts of a small-signal solution.
struct Sample<'a> {
    x: &'a [f64],
    weights: Vec<(f64, f64)>,
}

struct MosAxis<'a> {
    model: &'a Mos1,
    partial: MosPartial,
    gate: Option<&'a MeyerGate>,
    field: String,
    process: Option<&'static str>,
}

enum Axis<'a> {
    Mos(Box<MosAxis<'a>>),
    Linear(DcMismatchParameter),
    Source {
        parameter: DcMismatchParameter,
        load: bool,
    },
}

impl<'a> Axis<'a> {
    fn bind(c: &'a Circuit, name: &str, load: &str) -> Result<(Self, f64)> {
        let key = name.to_ascii_lowercase();
        if let Some((device, field)) = key.rsplit_once('.') {
            if let Some((model, gate)) = c.mos1_with_gate(device) {
                let field = match field {
                    "vth0" | "vt0" => "vto",
                    "w" | "l" | "vto" | "kp" | "lambda" | "cox" | "cgdo" | "cgso" | "cgbo" => field,
                    _ => return Err(error(format!("unsupported LDO MOS1 parameter {name}"))),
                };
                let partial = MosPartial::new(model, gate, field, model.multiplier)
                    .ok_or_else(|| error(format!("unknown LDO parameter {name}")))?;
                let nominal = partial.nominal;
                let process = match field {
                    "vto" => Some("vth0"),
                    "lambda" => Some("lambda"),
                    _ => None,
                };
                return Ok((
                    Self::Mos(Box::new(MosAxis {
                        model,
                        partial,
                        gate,
                        field: field.to_owned(),
                        process,
                    })),
                    nominal,
                ));
            }
        }
        let source = key.strip_suffix(".dc").unwrap_or(&key);
        let parameter = DcMismatchParameter::Primitive(key.clone());
        let nominal = c
            .transient_derivative(&parameter, std::iter::empty())?
            .nominal;
        let axis = if c.xf_source(source).is_ok() {
            Self::Source {
                parameter,
                load: source.eq_ignore_ascii_case(load),
            }
        } else {
            Self::Linear(parameter)
        };
        Ok((axis, nominal))
    }

    fn contract(&self, circuit: &Circuit, samples: &[Sample<'_>]) -> Result<f64> {
        match self {
            Self::Linear(p) | Self::Source { parameter: p, .. } => {
                let points = samples.iter().map(|s| (0., s.x, 0, s.weights.as_slice()));
                Ok(circuit.transient_derivative(p, points)?.derivative)
            }
            Self::Mos(m) => {
                let mut stamp = LocalStamp::default();
                let mut sum = 0.;
                for s in samples {
                    let mut add = |nodes: &[Node], stamp: &LocalStamp| {
                        for (i, &row) in nodes.iter().enumerate() {
                            if row != GROUND {
                                let (wf, wq) = s.weights[row.0];
                                sum += wf * stamp.f[i] + wq * stamp.q[i];
                            }
                        }
                    };
                    m.partial.evaluate(0., s.x, 0, &mut stamp);
                    add(&m.model.terminals, &stamp);
                    if let Some(gate) = m.gate {
                        gate.partial(&m.field, s.x, &mut stamp);
                        add(&gate.nodes, &stamp);
                    }
                }
                Ok(sum)
            }
        }
    }
}

// Precompute each non-ground terminal's exact mixed derivative at the OP.
// Aliased terminals (e.g. body tied to source) contribute separately.
struct Curvature<'a> {
    nodes: &'a [Node],
    bias_node: Node,
    stamp: LocalStamp,
}

fn curvature<'a>(c: &'a Circuit, x: &[f64]) -> Result<Vec<Curvature<'a>>> {
    let mut result = Vec::new();
    let mut append = |device: &'a dyn DeviceEval| -> Result<()> {
        let nodes = device.nodes();
        let local: Vec<_> = nodes.iter().map(|&node| voltage(x, node)).collect();
        for (i, &bias_node) in nodes.iter().enumerate() {
            if bias_node == GROUND {
                continue;
            }
            let mut stamp = LocalStamp::default();
            if !device.ac_jacobian_partial(&local, i, &mut stamp) {
                return Err(error("missing LDO MOS1 bias derivative"));
            }
            stamp.validate(nodes.len(), false)?;
            result.push(Curvature {
                nodes,
                bias_node,
                stamp,
            });
        }
        Ok(())
    };
    for mos in c.mos_models() {
        mos.check_ac_bias(&mos.terminals.map(|node| voltage(x, node)))?;
        append(mos)?;
    }
    for gate in c.meyer_gates() {
        append(gate)?;
    }
    Ok(result)
}

fn mixed(nodes: &[Node], stamp: &LocalStamp, signals: &[Sample<'_>]) -> f64 {
    let mut sum = 0.;
    for s in signals {
        for (i, &row) in nodes.iter().enumerate() {
            if row == GROUND {
                continue;
            }
            let (wf, wq) = s.weights[row.0];
            for (j, &col) in nodes.iter().enumerate() {
                let k = nodes.len() * i + j;
                sum += (wf * stamp.jf[k] + wq * stamp.jq[k]) * voltage(s.x, col);
            }
        }
    }
    sum
}

struct Bias<'a> {
    circuit: &'a Circuit,
    ports: Ports,
    x: Vec<f64>,
    dc: GpLu,
    curvature: Vec<Curvature<'a>>,
    axes: Vec<Axis<'a>>,
    parameters: Vec<(String, f64)>,
}

impl Bias<'_> {
    fn metric(&self, value: f64, gradient: Vec<f64>) -> Result<Metric> {
        finite(&[value])?;
        finite(&gradient)?;
        let impact: Vec<_> = self
            .parameters
            .iter()
            .zip(&gradient)
            .map(|((_, p), g)| (p * g).abs())
            .collect();
        finite(&impact)?;
        let mut culprits: Vec<_> = (0..gradient.len()).collect();
        culprits.sort_by(|&a, &b| impact[b].total_cmp(&impact[a]));
        Ok(Metric {
            value,
            gradient,
            culprits,
        })
    }

    fn gradient(&self, samples: &[Sample<'_>]) -> Result<Vec<f64>> {
        self.axes
            .iter()
            .map(|p| p.contract(self.circuit, samples))
            .collect()
    }

    fn transpose(&self, mut rhs: Vec<f64>, counts: &mut SolveCounts) -> Result<Vec<f64>> {
        finite(&rhs)?;
        self.dc
            .solve_transpose(&mut rhs, &mut vec![0.; self.x.len()]);
        counts.dc_transpose += 1;
        finite(&rhs)?;
        Ok(rhs)
    }

    fn dc_gradient(&self, lambda: &[f64]) -> Result<Vec<f64>> {
        self.gradient(&[Sample {
            x: &self.x,
            weights: lambda.iter().map(|&l| (-l, 0.)).collect(),
        }])
    }

    // For Y y = b and Yᵀ h = e_out, the readout differential is
    // Re(-s hᵀ (dG + jω dC) y). The real signal samples already contain
    // the minus sign and the polar readout seed s. At ω = 0 the identical
    // pullback gives the derivative of a signed DC regulation slope.
    fn coupled(
        &self,
        signals: &[Sample<'_>],
        counts: &mut SolveCounts,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let mut direct = Vec::with_capacity(self.axes.len());
        let mut stamp = LocalStamp::default();
        for axis in &self.axes {
            direct.push(match axis {
                Axis::Source { .. } => 0., // normalized test excitations are constant
                Axis::Linear(_) => axis.contract(self.circuit, signals)?,
                Axis::Mos(m) => {
                    let nodes = m.model.terminals;
                    if let Some(field) = m.process {
                        let local = nodes.map(|node| voltage(&self.x, node));
                        m.model.process_stamp(&local, field, &mut stamp);
                    } else {
                        m.partial.evaluate(0., &self.x, 0, &mut stamp);
                    }
                    let mut value = mixed(&nodes, &stamp, signals);
                    if let Some(gate) = m.gate {
                        gate.partial(&m.field, &self.x, &mut stamp);
                        value += mixed(&gate.nodes, &stamp, signals);
                    }
                    value
                }
            });
        }
        finite(&direct)?;
        let mut rhs = vec![0.; self.x.len()];
        for d in &self.curvature {
            rhs[d.bias_node.0] += mixed(d.nodes, &d.stamp, signals);
        }
        // Gᵀ w = ∂metric/∂x_dc, then add -wᵀ F_p to every direct partial.
        let w = self.transpose(rhs, counts)?;
        let mut gradient = self.dc_gradient(&w)?;
        for (g, &fixed) in gradient.iter_mut().zip(&direct) {
            *g += fixed;
        }
        Ok((gradient, direct))
    }

    fn regulation(&self, mut y: Vec<f64>, h: &[f64], counts: &mut SolveCounts) -> Result<Metric> {
        self.dc.solve(&mut y, &mut vec![0.; self.x.len()]);
        counts.dc_forward += 1;
        finite(&y)?;
        let signal = Sample {
            x: &y,
            weights: h.iter().map(|&l| (-l, 0.)).collect(),
        };
        let (gradient, _) = self.coupled(&[signal], counts)?;
        self.metric(y[self.ports.output.0], gradient)
    }

    fn ac_metric(
        &self,
        omega: f64,
        h: &[Z],
        y: &[Z],
        psrr: bool,
        counts: &mut SolveCounts,
    ) -> Result<(Metric, Vec<f64>)> {
        let transfer = y[self.ports.output.0];
        let magnitude = transfer.abs();
        if magnitude == 0. || !magnitude.is_finite() {
            return Err(error("zero or non-finite LDO transfer magnitude"));
        }
        let (value, seed) = if psrr {
            (
                -20. * magnitude.log10(),
                Z::new(-20. / LN_10, 0.) / transfer,
            )
        } else {
            (
                magnitude,
                Z::new(transfer.re / magnitude, -transfer.im / magnitude),
            )
        };
        let re: Vec<_> = y.iter().map(|z| z.re).collect();
        let im: Vec<_> = y.iter().map(|z| z.im).collect();
        let mut real = Sample {
            x: &re,
            weights: Vec::with_capacity(h.len()),
        };
        let mut imag = Sample {
            x: &im,
            weights: Vec::with_capacity(h.len()),
        };
        for &v in h {
            let z = seed * v;
            real.weights.push((-z.re, omega * z.im));
            imag.weights.push((z.im, omega * z.re));
        }
        let (gradient, fixed) = self.coupled(&[real, imag], counts)?;
        Ok((self.metric(value, gradient)?, fixed))
    }

    fn sweep(&self, spec: &LdoSpec<'_>, counts: &mut SolveCounts) -> Result<Vec<FrequencyPoint>> {
        let (g, c) = self.circuit.ac_jacobians(0., &self.x)?;
        // Use the union of G and C, retaining slots even at G + C cancellation.
        let mut stage = StageCsc::new();
        let (pattern, _) = stage.pencil(&g, &c, 1.)?;
        let mut entries = Vec::with_capacity(pattern.row_idx.len());
        for (col, bounds) in pattern.col_ptr.windows(2).enumerate() {
            for &row in &pattern.row_idx[bounds[0]..bounds[1]] {
                entries.push((g.get(row, col), c.get(row, col)));
            }
        }
        let rows = BranchPool::map_sweep(
            spec.frequencies_hz.len(),
            spec.workers,
            || ComplexGpLu::analyze(pattern),
            |lu, i| {
                let mut work = SolveCounts::default();
                let frequency_hz = spec.frequencies_hz[i];
                let omega = TAU * frequency_hz;
                let values: Vec<_> = entries.iter().map(|&(g, c)| Z::new(g, omega * c)).collect();
                lu.factor(&values)?;
                let mut scratch = vec![Z::default(); pattern.n];
                let mut h = vec![Z::default(); pattern.n];
                h[self.ports.output.0].re = 1.;
                lu.solve_transpose(&mut h, &mut scratch);
                work.ac_transpose += 1;
                let mut measure = |drive: Node, psrr| {
                    let mut y = vec![Z::default(); pattern.n];
                    y[drive.0].re = 1.;
                    lu.solve(&mut y, &mut scratch);
                    work.ac_forward += 1;
                    if !y.iter().chain(&h).all(|z| z.is_finite()) {
                        return Err(error("non-finite LDO AC solution"));
                    }
                    self.ac_metric(omega, &h, &y, psrr, &mut work)
                };
                // Unit supply voltage, then a unit current injected into Vout.
                let (psrr_db, fixed_bias_psrr_gradient) = measure(self.ports.input, true)?;
                let (z_out_ohm, _) = measure(self.ports.output, false)?;
                Ok((
                    FrequencyPoint {
                        frequency_hz,
                        psrr_db,
                        z_out_ohm,
                        fixed_bias_psrr_gradient,
                    },
                    work,
                ))
            },
        )?;
        Ok(rows
            .into_iter()
            .map(|(point, work)| {
                counts.ac_forward += work.ac_forward;
                counts.ac_transpose += work.ac_transpose;
                counts.dc_transpose += work.dc_transpose;
                point
            })
            .collect())
    }

    fn transient(
        &self,
        step: &[(f64, f64)],
        counts: &mut SolveCounts,
    ) -> Result<(Vec<(f64, f64)>, Extremum)> {
        let c = self.circuit;
        let output = self.ports.output;
        let v0 = self.x[output.0];
        let mut frames = vec![Frame {
            time: 0.,
            x: self.x.clone(),
            alpha: 0.,
        }];
        let mut waveform = vec![(0., v0)];
        let mut vmin = v0;
        for &(time, amps) in step {
            let prev = &frames[frames.len() - 1];
            let alpha = (time - prev.time).recip();
            // F_k + alpha Q_k = alpha Q_{k-1} - e_out ΔI_k.
            let mut history = c.charges_at(prev.time, &prev.x)?;
            for q in &mut history {
                *q *= alpha;
            }
            history[output.0] -= amps;
            if c.projects_floating_kcl() {
                c.project_floating_history(&mut history, &selector(self.x.len(), output, -amps));
            }
            finite(&history)?;
            let (x, report) = c
                .factored_stage(time, &prev.x, alpha, &history, &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            counts.transient_steps += 1;
            counts.transient_iterations += report.iterations;
            finite(&x)?;
            vmin = vmin.min(x[output.0]);
            waveform.push((time, x[output.0]));
            frames.push(Frame { time, x, alpha });
        }
        let value = v0 - vmin;
        let mut active = Vec::new();
        for (i, &(_, v)) in waveform.iter().enumerate() {
            if v == vmin {
                let gradient = self.reverse(&frames[..=i], counts)?;
                active.push((i, self.metric(value, gradient)?));
            }
        }
        Ok((waveform, Extremum { value, active }))
    }

    fn reverse(&self, frames: &[Frame], counts: &mut SolveCounts) -> Result<Vec<f64>> {
        if frames.len() == 1 {
            return Ok(vec![0.; self.axes.len()]);
        }
        let mut pencil = PencilLu::new();
        let mut samples = Vec::with_capacity(frames.len());
        let mut scratch = vec![0.; self.x.len()];
        // carry = alpha_{k+1} lambda_{k+1}. The same charge appears in two
        // residuals with opposite signs, also for nonlinear intrinsic charges.
        let mut carry = vec![0.; self.x.len()];
        for (i, frame) in frames.iter().enumerate().rev() {
            let (g, c) = self.circuit.transient_jacobians(frame.time, &frame.x)?;
            let mut rhs = vec![0.; self.x.len()];
            for (row, &weight) in carry.iter().enumerate() {
                for &(col, cap) in c.row(row) {
                    rhs[col] += cap * weight;
                }
            }
            if i + 1 == frames.len() {
                rhs[self.ports.output.0] -= 1.;
            }
            if i == 0 {
                // Initial charge depends on the DC solution, as does Vout(0).
                rhs[self.ports.output.0] += 1.;
                rhs = self.transpose(rhs, counts)?;
            } else {
                finite(&rhs)?;
                pencil
                    .factor(&g, &c, frame.alpha)?
                    .solve_transpose(&mut rhs, &mut scratch);
                counts.transient_transpose += 1;
                finite(&rhs)?;
            }
            let weights = carry
                .iter_mut()
                .zip(rhs)
                .map(|(next, lambda)| {
                    let prev = frame.alpha * lambda;
                    let charge = *next - prev;
                    *next = prev;
                    (-lambda, charge)
                })
                .collect();
            samples.push(Sample {
                x: &frame.x,
                weights,
            });
        }
        self.gradient(&samples)
    }
}

struct Frame {
    time: f64,
    x: Vec<f64>,
    alpha: f64,
}

fn extreme<'a>(
    metrics: impl Iterator<Item = &'a Metric> + Clone,
    reduce: fn(f64, f64) -> f64,
) -> Extremum {
    let value = metrics
        .clone()
        .map(|m| m.value)
        .reduce(reduce)
        .expect("validated nonempty grid");
    let active = metrics
        .enumerate()
        .filter(|(_, m)| m.value == value)
        .map(|(i, m)| (i, m.clone()))
        .collect();
    Extremum { value, active }
}

/// Differentiate all LDO metrics with one common DC operating point.
///
/// Use an assembled circuit with named constant sources, linear R/C and
/// MOS1 devices with Ward–Dutton charges or separate Meyer rate rows.
/// Extra nonlinear junction devices are unsupported. Parameter names are flattened R/C names, source
/// names (optionally suffixed `.dc`), or MOS1 instance names with `.w`, `.l`,
/// `.kp`, `.lambda`, signed `.vto` (`.vth0`), `.cox`, `.cgdo`, `.cgso` or
/// `.cgbo`. MOS parameters are effective, local, temperature-adjusted values.
/// Set tight Newton tolerances on the circuit for small derivative readouts.
/// Independent unit AC tests ignore any existing AC excitation in the deck.
pub fn analyze(circuit: &Circuit, spec: &LdoSpec<'_>, parameters: &[&str]) -> Result<LdoReport> {
    let ports = spec.validate(circuit)?;
    let c = circuit.sweep_worker(&[], &[])?;
    let mut axes = Vec::with_capacity(parameters.len());
    let mut labels = Vec::with_capacity(parameters.len());
    for &name in parameters {
        let (axis, value) = Axis::bind(&c, name, spec.load)?;
        finite(&[value])?;
        labels.push((name.to_owned(), value));
        axes.push(axis);
    }
    let mut counts = SolveCounts::default();
    let x = c.dc(0., &Backend::Sparse)?;
    counts.dc_operating_points += 1;
    counts.dc_iterations = c.dc_stats().iterations;
    finite(&x)?;
    let bias = Bias {
        dc: factor(&c.jacobians(0., &x)?.0)?,
        curvature: curvature(&c, &x)?,
        circuit: &c,
        ports,
        x,
        axes,
        parameters: labels,
    };
    let Ports {
        input,
        output,
        load_dc,
    } = bias.ports;
    let n = bias.x.len();
    let h = bias.transpose(selector(n, output, 1.), &mut counts)?;
    let v_out_dc = bias.metric(bias.x[output.0], bias.dc_gradient(&h)?)?;
    // Branch current enters the positive pin. Orient both delivered
    // current and the line perturbation toward the regulator input.
    let polarity = spec.grounded_supply_polarity(&c).unwrap_or(1.);
    let iq_dual = bias.transpose(selector(n, input, -polarity), &mut counts)?;
    let mut iq_grad = bias.dc_gradient(&iq_dual)?;
    for (g, axis) in iq_grad.iter_mut().zip(&bias.axes) {
        if matches!(axis, Axis::Source { load: true, .. }) {
            *g -= 1.;
        }
    }
    let i_q = bias.metric(-polarity * bias.x[input.0] - load_dc, iq_grad)?;
    let line_regulation = bias.regulation(selector(n, input, polarity), &h, &mut counts)?;
    let load_regulation = bias.regulation(selector(n, output, -1.), &h, &mut counts)?;
    let sweep = bias.sweep(spec, &mut counts)?;
    let worst_psrr_db = extreme(sweep.iter().map(|p| &p.psrr_db), f64::min);
    let peak_z_out_ohm = extreme(sweep.iter().map(|p| &p.z_out_ohm), f64::max);
    let (waveform, droop) = bias.transient(spec.load_step, &mut counts)?;
    Ok(LdoReport {
        parameters: bias.parameters,
        v_out_dc,
        i_q,
        line_regulation,
        load_regulation,
        sweep,
        worst_psrr_db,
        peak_z_out_ohm,
        waveform,
        droop,
        solves: counts,
    })
}

impl LdoReport {
    /// SHA-256 of a length-prefixed little-endian encoding of the report.
    /// IEEE-754 bits preserve signed zero. Worker count and wall time are absent.
    pub fn sha256(&self) -> String {
        fn word(bytes: &mut Vec<u8>, value: usize) {
            bytes.extend_from_slice(&(value as u64).to_le_bytes());
        }
        fn scalar(bytes: &mut Vec<u8>, value: f64) {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        fn vector(bytes: &mut Vec<u8>, gradient: &[f64]) {
            word(bytes, gradient.len());
            for &g in gradient {
                scalar(bytes, g);
            }
        }
        fn metric(bytes: &mut Vec<u8>, m: &Metric) {
            scalar(bytes, m.value);
            vector(bytes, &m.gradient);
            word(bytes, m.culprits.len());
            for &i in &m.culprits {
                word(bytes, i);
            }
        }
        let mut bytes = b"ldo-adjoint/v1\0".to_vec();
        word(&mut bytes, self.parameters.len());
        for (name, value) in &self.parameters {
            word(&mut bytes, name.len());
            bytes.extend_from_slice(name.as_bytes());
            scalar(&mut bytes, *value);
        }
        for m in [
            &self.v_out_dc,
            &self.i_q,
            &self.line_regulation,
            &self.load_regulation,
        ] {
            metric(&mut bytes, m);
        }
        word(&mut bytes, self.sweep.len());
        for p in &self.sweep {
            scalar(&mut bytes, p.frequency_hz);
            metric(&mut bytes, &p.psrr_db);
            metric(&mut bytes, &p.z_out_ohm);
            vector(&mut bytes, &p.fixed_bias_psrr_gradient);
        }
        word(&mut bytes, self.waveform.len());
        for &(t, v) in &self.waveform {
            scalar(&mut bytes, t);
            scalar(&mut bytes, v);
        }
        for e in [&self.worst_psrr_db, &self.peak_z_out_ohm, &self.droop] {
            scalar(&mut bytes, e.value);
            word(&mut bytes, e.active.len());
            for (i, m) in &e.active {
                word(&mut bytes, *i);
                metric(&mut bytes, m);
            }
        }
        let s = self.solves;
        for count in [
            s.dc_operating_points,
            s.dc_iterations,
            s.dc_forward,
            s.dc_transpose,
            s.ac_forward,
            s.ac_transpose,
            s.transient_steps,
            s.transient_iterations,
            s.transient_transpose,
        ] {
            word(&mut bytes, count);
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, Config, Method, SensOutput, Simulator};

    const GRID: [f64; 7] = [80e3, 240e3, 650e3, 1.4e6, 3e6, 9e6, 30e6];
    const DESIGN: [(&str, f64); 22] = [
        ("vin", 2.2),
        ("vref", 0.8),
        ("iload", 2e-3),
        ("itail", 300e-6),
        ("rtop", 3e3),
        ("rbot", 3e3),
        ("resr", 3.2),
        ("cout", 8e-9),
        ("cgate", 18e-12),
        ("rgate", 35e3),
        ("mpass.w", 1000e-6),
        ("mpass.l", 1e-6),
        ("mpass.kp", 90e-6),
        ("mpass.vto", -0.42),
        ("mpass.lambda", 0.22),
        ("mpass.cox", 4e-3),
        ("mref.w", 90e-6),
        ("mfb.l", 1e-6),
        ("mmirror.w", 80e-6),
        ("mload.w", 80e-6),
        ("mref.vto", 0.41),
        ("mfb.kp", 200e-6),
    ];

    fn step() -> Vec<(f64, f64)> {
        (1..=90)
            .map(|i| (f64::from(i) * 5e-9, if i < 3 { 0. } else { 2e-3 }))
            .collect()
    }

    fn design(p: [f64; DESIGN.len()], dynamic: bool, extra: &str) -> Result<Circuit> {
        let [vin, vref, iload, itail, rt, rb, esr, co, cg, rg, wp, lp, kp, vt, lam, cox, wr, lf, wm, wl, vtr, kf] =
            p;
        let storage = if dynamic {
            format!("Cgate gate 0 {cg:e}\nResr out cap {esr:e}\nCout cap 0 {co:e}")
        } else {
            String::new()
        };
        // NMOS differential pair and PMOS current mirror. A rise at FB
        // raises the pass gate, reducing PMOS drive and closing the loop.
        parse_netlist(&format!(
            "Vin in 0 {vin:e}
Vref ref 0 {vref:e}
Iload out 0 {iload:e}
Itail tail 0 {itail:e}
Mref gate ref tail 0 nr W={wr:e} L=1u
Mfb mirror fb tail 0 nf W=90u L={lf:e}
Mmirror mirror mirror in in pm W={wm:e} L=1u
Mload gate mirror in in pm W={wl:e} L=1u
Mpass out gate in in pp W={wp:e} L={lp:e}
Rtop out fb {rt:e}
Rbot fb 0 {rb:e}
Rgate gate 0 {rg:e}
{storage}
.model nr nmos(level=1 vto={vtr:e} kp=200u lambda=0.22 gamma=0.15 cox=4m cgdo=0.25n)
.model nf nmos(level=1 vto=0.41 kp={kf:e} lambda=0.22 gamma=0.15 cox=4m cgdo=0.25n)
.model pm pmos(level=1 vto=-0.42 kp=90u lambda=0.24 cox=4m cgdo=0.25n)
.model pp pmos(level=1 vto={vt:e} kp={kp:e} lambda={lam:e} cox={cox:e} cgdo=0.3n cgso=0.25n)
.option reltol=1e-12 vntol=1e-14 abstol=1e-16
{extra}"
        ))
    }

    fn spec<'a>(
        c: &Circuit,
        grid: &'a [f64],
        load: &'a [(f64, f64)],
        workers: usize,
    ) -> LdoSpec<'a> {
        LdoSpec {
            supply: "Vin",
            load: "Iload",
            output: c.node("out").unwrap(),
            frequencies_hz: grid,
            load_step: load,
            workers,
        }
    }

    // Independent values-only reference. Reparse and rebias every displaced
    // deck. Use ordinary .TF, single-source AC sweeps and the simulator's
    // fixed BE integrator with a separate physical PWL current source.
    fn reference(p: [f64; DESIGN.len()], step: &[(f64, f64)]) -> Result<Vec<f64>> {
        // Open the external capacitors for DC, including the dangling ESR.
        // This makes its exact zero derivative independent of LU roundoff
        // on the two equal voltages at either end of the series resistor.
        let c = design(p, false, "")?;
        let out = c.node("out").unwrap();
        let vin = c.branch("vin").unwrap();
        let port = SensOutput::Voltage("out".into(), "0".into());
        let backend = &Backend::Sparse;
        let x = c.dc(0., backend)?;
        let mut values = vec![
            x[out.0],
            -x[vin.0] - p[2],
            c.dc_transfer_function(&port, "vin", backend)?.gain,
            c.dc_transfer_function(&port, "iload", backend)?.gain,
        ];
        // The series RC draws no DC current. Keep its nominal stamp in the
        // AC solves so rebiasing and refactoring it cannot bury the small
        // low-frequency PSRR difference in roundoff.
        let mut ac = p;
        ac[6] = DESIGN[6].1; // Resr
        ac[7] = DESIGN[7].1; // Cout
        let c = design(ac, true, "")?;
        let out = c.node("out").unwrap();
        let response =
            |source| c.map_ac_frequencies(&GRID, Some(source), 1, backend, |a| a.x[out.0]);
        let mut worst = f64::INFINITY;
        let mut peak: f64 = 0.;
        let pairs = response("vin")?.into_iter().zip(response("iload")?);
        for (f, (h, v)) in GRID.into_iter().zip(pairs) {
            // Iload is a unit sink, so v = -Zout. Adding a shunt ΔY
            // divides both transfers by 1 + Zout ΔY exactly.
            let one = Z::new(1., 0.);
            let y = |r, c| one / Z::new(r, -1. / (TAU * f * c));
            let divisor = (one - v * (y(p[6], p[7]) - y(ac[6], ac[7]))).abs();
            let psrr = -20. * (h.abs() / divisor).log10();
            let z = v.abs() / divisor;
            values.extend([psrr, z]);
            worst = worst.min(psrr);
            peak = peak.max(z);
        }
        let c = design(p, true, "Istep out 0 PWL(0 0 10n 0 15n 2m)")?;
        let out = c.node("out").unwrap();
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            backend: Backend::Sparse,
            max_step: 5e-9,
            initial_step: 5e-9,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let initial = sim.voltage(out);
        let mut min = initial;
        for &(t, _) in step {
            sim.frozen_adjoint_step(t, Method::BackwardEuler)?;
            min = min.min(sim.voltage(out));
        }
        values.extend([worst, peak, initial - min]);
        Ok(values)
    }

    fn metrics(report: &LdoReport) -> Vec<&Metric> {
        let mut list = vec![
            &report.v_out_dc,
            &report.i_q,
            &report.line_regulation,
            &report.load_regulation,
        ];
        for point in &report.sweep {
            list.extend([&point.psrr_db, &point.z_out_ohm]);
        }
        for e in [&report.worst_psrr_db, &report.peak_z_out_ohm, &report.droop] {
            assert_eq!(e.active.len(), 1);
            list.push(&e.active[0].1);
        }
        list
    }

    #[test]
    fn nonlinear_cmos_ldo_two_step_central_fd_and_solve_counts() -> Result<()> {
        let p = DESIGN.map(|(_, v)| v);
        let names = DESIGN.map(|(name, _)| name);
        let c = design(p, true, "")?;
        let step = step();
        let spec = spec(&c, &GRID, &step, 1);
        let report = analyze(&c, &spec, &names)?;
        let results = metrics(&report);
        let reference_values = reference(p, &step)?;
        println!(
            "Vout={} V, Iq={} A, line={} V/V, load={} V/A, worst PSRR={} dB, peak Zout={} ohm, droop={} V",
            report.v_out_dc.value, report.i_q.value, report.line_regulation.value,
            report.load_regulation.value, report.worst_psrr_db.value, report.peak_z_out_ohm.value,
            report.droop.value
        );
        assert_eq!(results.len(), reference_values.len());
        for (i, (m, v)) in results.iter().zip(reference_values).enumerate() {
            assert!(
                (m.value - v).abs() <= 1e-10 * v.abs(),
                "value {i}: {} vs {v}",
                m.value
            );
        }
        assert!(report.droop.value > 0.);
        let active = report.droop.active[0].0;
        assert!(active > 3 && active < step.len());
        assert_eq!(report.solves.dc_operating_points, 1);
        assert_eq!(report.solves.dc_forward, 2);
        assert_eq!(report.solves.dc_transpose, 5 + 2 * GRID.len());
        assert_eq!(report.solves.ac_forward, 2 * GRID.len());
        assert_eq!(report.solves.ac_transpose, GRID.len());
        assert_eq!(report.solves.transient_steps, step.len());
        assert_eq!(report.solves.transient_transpose, active);
        for size in [1, 8, 18] {
            let small = analyze(&c, &spec, &names[..size])?;
            assert_eq!(report.solves, small.solves);
            for (a, b) in results.iter().zip(metrics(&small)) {
                assert_eq!(a.gradient[..size], b.gradient);
            }
        }
        println!(
            "P=1/8/18/{} identical counts {:?}",
            names.len(),
            report.solves
        );
        let mut worst = [0_f64; 2];
        let mut ablation = [0_f64; 2];
        for (j, &(name, nominal)) in DESIGN.iter().enumerate() {
            for (k, scale) in [1e-4, 5e-5].into_iter().enumerate() {
                let h = nominal.abs() * scale;
                let mut plus = p;
                let mut minus = p;
                plus[j] += h;
                minus[j] -= h;
                let high = reference(plus, &step)?;
                let low = reference(minus, &step)?;
                for (i, m) in results.iter().enumerate() {
                    let fd = (high[i] - low[i]) / (plus[j] - minus[j]);
                    let adj = m.gradient[j];
                    let err = if adj == fd {
                        0.
                    } else {
                        ((adj - fd) / fd).abs()
                    };
                    assert!(
                        fd.is_finite() && err <= 1e-6,
                        "{name}, metric {i}, step {scale:e}, adj={adj:e} fd={fd:e} err={err:e}"
                    );
                    worst[k] = worst[k].max(err);
                    if name == "mpass.w" && i == 4 {
                        let fixed = report.sweep[0].fixed_bias_psrr_gradient[j];
                        ablation[k] = ((fixed - fd) / fd).abs();
                        println!(
                            "fixed={fixed:e} coupled={adj:e} fd={fd:e} ablation={:e}",
                            ablation[k]
                        );
                    }
                }
            }
        }
        println!(
            "P={} metrics={} max relative errors={worst:?}",
            names.len(),
            results.len()
        );
        assert!(ablation.iter().all(|&e| e > 0.5));
        Ok(())
    }

    #[test]
    fn clarke_bundles_determinism_and_guards() -> Result<()> {
        let c = design(DESIGN.map(|(_, v)| v), true, "")?;
        let names = DESIGN.map(|(name, _)| name);
        let step = step();
        let a = analyze(&c, &spec(&c, &GRID, &step, 1), &names)?;
        let b = analyze(&c, &spec(&c, &GRID, &step, 4), &names)?;
        assert_eq!(a, b);
        assert_eq!(a.sha256(), b.sha256());
        println!("1T == 4T SHA-256 {}", a.sha256());

        // The two arms have equal time constants. H = 1/2 for all ω, but
        // varying a single component breaks the balance differently at each ω.
        let rc = parse_netlist(
            "Vin in 0 2\nIload out 0 0.5\nR1 in out 1\nR2 out 0 1\nC1 in out 0.5\nC2 out 0 0.5",
        )?;
        let grid = [1., 2., 4., 1.].map(|w| w / TAU);
        let loads = [(0.5, 1.), (1., 0.5), (1.5, 0.)];
        let axes = ["r1", "r2", "c1", "c2"];
        let tied = analyze(&rc, &spec(&rc, &grid, &loads, 4), &axes)?;
        let indices = |e: &Extremum| e.active.iter().map(|(i, _)| *i).collect::<Vec<_>>();
        assert_eq!(indices(&tied.worst_psrr_db), [0, 1, 2, 3]);
        assert_eq!(indices(&tied.peak_z_out_ohm), [0, 3]);
        assert_eq!(indices(&tied.droop), [1, 2]);
        // Closed-form branches from H=(1/R1+jωC1)/(G+jωC) and
        // D_k=(ΔI_k+2 C D_{k-1})/(G+2 C), G=1/R1+1/R2, C=C1+C2.
        for (i, m) in &tied.worst_psrr_db.active {
            let w2 = (grid[*i] * TAU).powi(2);
            let a = 20. / LN_10 / (4. + w2);
            for (&actual, expected) in m.gradient.iter().zip([2. * a, -2. * a, -w2 * a, w2 * a]) {
                assert!((actual - expected).abs() < 1e-13);
            }
        }
        assert_eq!(tied.droop.value, 0.25);
        assert_eq!(
            tied.droop.active[0].1.gradient,
            [0.0625, 0.0625, -0.125, -0.125]
        );
        assert_eq!(
            tied.droop.active[1].1.gradient,
            [0.09375, 0.09375, -0.0625, -0.0625]
        );
        let one = analyze(&rc, &spec(&rc, &grid, &loads, 1), &axes)?;
        assert_eq!(one.sha256(), tied.sha256());
        assert_eq!(one, tied);
        assert_eq!(one.solves.transient_transpose, 3);
        for bad in [&[][..], &[0.], &[-1.], &[1., f64::NAN], &[f64::INFINITY]] {
            assert!(analyze(&c, &spec(&c, bad, &step, 1), &names).is_err());
        }
        for bad in [
            &[][..],
            &[(0., 0.)],
            &[(1., f64::NAN)],
            &[(1., 0.), (1., 1.)],
        ] {
            assert!(analyze(&c, &spec(&c, &grid, bad, 1), &names).is_err());
        }
        assert!(analyze(&c, &spec(&c, &grid, &step, 0), &names).is_err());
        assert!(analyze(&c, &spec(&c, &grid, &step, 1), &["mpass.invalid"]).is_err());
        let mut bad_load = spec(&c, &grid, &step, 1);
        bad_load.load = "itail";
        assert!(analyze(&c, &bad_load, &names).is_err());
        let null = parse_netlist("Vin in 0 2\nIload out 0 0.5\nR1 out 0 1")?;
        let err = analyze(&null, &spec(&null, &grid, &loads, 1), &["r1"]).unwrap_err();
        assert!(err.to_string().contains("transfer magnitude"), "{err}");
        let other = design(DESIGN.map(|(_, v)| v), true, "D1 out 0 1e-14 0.026")?;
        let err = analyze(&other, &spec(&other, &grid, &loads, 1), &names).unwrap_err();
        assert!(err.to_string().contains("unsupported LDO device"), "{err}");
        Ok(())
    }
}
