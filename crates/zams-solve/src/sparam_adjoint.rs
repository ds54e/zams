//! Total derivatives of real-reference power waves at the settled DC bias.
//!
//! For port incidence vectors e and matched admittance A = G + jωC, solve
//! A x_j = e_j / sqrt(Z_j) and Aᵀ h_i = e_i / sqrt(Z_i). The measured wave
//! is S_ij = 2 e_iᵀ x_j / sqrt(Z_i) - δ_ij. The transpose is bilinear. Only
//! real projections such as power require complex conjugation.
//!
//! At F(u,p) = 0, form q_k = -h_iᵀ A_{u_k} x_j from device curvature.
//! With F_uᵀ λ = q the derivative is 2(-h_iᵀ A_p x_j - λᵀ F_p).
//! Each distinct frequency needs one complex factorization, N forward and N
//! transpose solves for N ports. With bias curvature, the real and imaginary
//! parts of q for each ordered port pair require `2*N^2` real DC transpose
//! solves per frequency in total. They share one DC factorization across the
//! grid. Only local contractions and storage scale with the parameter count.

use super::sens::{difference, diode_capacitance_partials, Device, SourceBias};
use super::{lti, voltage, Circuit, CircuitBuilder, Diode, Node, RfPort, Source, GROUND};
use crate::device::{DiodeCapacitance, DiodeModel, MeyerGate};
use crate::linear::Backend;
use crate::sparse_lu::{ComplexGpLu, GpLu, SparseLuBackend};
use crate::{
    adjoint::factor, error, Complex64 as Z, DeviceEval, EvalPoint, LocalStamp, Mos1, MosType,
    Result,
};
use std::collections::BTreeMap;
use std::f64::consts::{LN_10, TAU};

type Pair = (Node, Node);

/// Absolute derivatives per real parameter, in the order of the sweep's columns.
#[derive(Clone, Debug)]
pub struct Gradient {
    pub value: f64,
    pub derivatives: Vec<f64>,
}

impl Gradient {
    fn new(value: f64, derivatives: Vec<f64>) -> Result<Self> {
        if !value.is_finite() || derivatives.iter().any(|d| !d.is_finite()) {
            return Err(error("non-finite RF metric or derivative"));
        }
        Ok(Self { value, derivatives })
    }

    /// Column indices sorted by decreasing absolute derivative, preserving
    /// column order for ties. Derivatives use the original parameter units.
    pub fn ranking(&self) -> Vec<usize> {
        let mut order: Vec<_> = (0..self.derivatives.len()).collect();
        order.sort_by(|&a, &b| {
            self.derivatives[b]
                .abs()
                .total_cmp(&self.derivatives[a].abs())
        });
        order
    }
}

/// Port indices are zero-based, in builder registration order (output, input).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Metric {
    /// 20 log10 |Sij|. For S11 the worst match has the largest value.
    Db(usize, usize),
    /// Principal angle in radians with the local unwrapped derivative.
    PhaseRad(usize, usize),
    RollettK,
    DeltaAbs,
    /// 10 log10 (|S21| / |S12|).
    MsgDb,
    /// Maximum available gain for K > 1 and |Δ| < 1.
    MagDb,
}

#[derive(Clone, Debug)]
pub struct SParameterPoint {
    pub solves: SolveCounts,
    pub frequency_hz: f64,
    /// Complex power waves indexed by [output][input].
    pub s: Vec<Vec<Z>>,
    /// Total derivatives indexed by [output][input][parameter].
    pub derivatives: Vec<Vec<Vec<Z>>>,
}

#[derive(Clone, Debug)]
pub struct SParameterSweep {
    /// Flattened element names and nominal values in derivative column order.
    pub parameters: Vec<(String, f64)>,
    pub points: Vec<SParameterPoint>,
}

fn inner(a: Z, b: Z) -> f64 {
    a.re.mul_add(b.re, a.im * b.im)
}

impl SParameterPoint {
    /// Project the stored complex sensitivities without additional solves.
    pub fn metric(&self, metric: Metric) -> Result<Gradient> {
        use Metric::*;
        if let Db(i, j) | PhaseRad(i, j) = metric {
            let Some((&s, ds)) = self
                .s
                .get(i)
                .and_then(|row| row.get(j))
                .zip(self.derivatives.get(i).and_then(|row| row.get(j)))
            else {
                return Err(error("invalid S-parameter port index"));
            };
            if s == Z::default() {
                return Err(error("dB and phase are undefined at zero S magnitude"));
            }
            let log_derivative = ds.iter().map(|&dz| dz / s);
            return if matches!(metric, Db(..)) {
                Gradient::new(
                    20. * s.abs().log10(),
                    log_derivative.map(|d| (20. / LN_10) * d.re).collect(),
                )
            } else {
                Gradient::new(s.im.atan2(s.re), log_derivative.map(|d| d.im).collect())
            };
        }
        if self.s.len() != 2
            || self.s.iter().any(|r| r.len() != 2)
            || self.derivatives.len() != 2
            || self.derivatives.iter().any(|r| r.len() != 2)
        {
            return Err(error("RF stability metrics require exactly two ports"));
        }
        let [a, b, c, d] = [self.s[0][0], self.s[0][1], self.s[1][0], self.s[1][1]];
        let ds = &self.derivatives;
        let n = ds[0][0].len();
        if ds.iter().flatten().any(|v| v.len() != n) {
            return Err(error("inconsistent S-parameter derivative columns"));
        }
        let delta = a * d - b * c;
        let d_delta =
            |p: usize| ds[0][0][p] * d + a * ds[1][1][p] - ds[0][1][p] * c - b * ds[1][0][p];
        if metric == DeltaAbs {
            let abs = delta.abs();
            if abs == 0. {
                return Err(error("undefined magnitude derivative at zero determinant"));
            }
            return Gradient::new(
                abs,
                (0..n).map(|p| inner(delta, d_delta(p)) / abs).collect(),
            );
        }
        if b == Z::default() || c == Z::default() {
            return Err(error("K and gain metrics require nonzero S12 and S21"));
        }
        let msg = (10. / LN_10) * (c.abs().ln() - b.abs().ln());
        let d_msg = |p: usize| (10. / LN_10) * ((ds[1][0][p] / c).re - (ds[0][1][p] / b).re);
        if metric == MsgDb {
            return Gradient::new(msg, (0..n).map(d_msg).collect());
        }
        // Expand |Δ|² before subtracting near-unit reflected powers.
        let t = b * c;
        let feedback = t.abs();
        let margin = |s: Z| (-s.re).mul_add(s.re, 1.) - s.im * s.im;
        let k = (margin(a) * margin(d) + t.norm2() - 2. * inner(a * d, t)) / (2. * feedback);
        let d_k = |p: usize| {
            (inner(delta, d_delta(p)) - inner(a, ds[0][0][p]) - inner(d, ds[1][1][p])) / feedback
                - k * ((ds[0][1][p] / b).re + (ds[1][0][p] / c).re)
        };
        if metric == RollettK {
            return Gradient::new(k, (0..n).map(d_k).collect());
        }
        if !(k > 1. && delta.abs() < 1.) {
            return Err(error("MAG requires K > 1 and |Delta| < 1"));
        }
        // ln(K - sqrt(K²-1)) = -acosh(K), avoiding cancellation at high K.
        let slope = (10. / LN_10) / ((k - 1.).sqrt() * (k + 1.).sqrt());
        Gradient::new(
            msg - (10. / LN_10) * k.acosh(),
            (0..n).map(|p| d_msg(p) - slope * d_k(p)).collect(),
        )
    }
}

/// One member of a sampled Clarke bundle. The index distinguishes repeated frequencies.
#[derive(Clone, Debug)]
pub struct ActiveFrequency {
    pub index: usize,
    pub frequency_hz: f64,
    pub db: Gradient,
}

/// For a reflection entry, the maximum is the worst in-band match. For
/// transmission, the difference between the maximum and minimum is gain ripple.
#[derive(Clone, Debug)]
pub struct BandDb {
    pub maximum_db: f64,
    pub minimum_db: f64,
    pub maxima: Vec<ActiveFrequency>,
    pub minima: Vec<ActiveFrequency>,
}

impl BandDb {
    pub fn ripple_db(&self) -> f64 {
        self.maximum_db - self.minimum_db
    }

    /// The convex hull of these peak-minus-valley gradients gives the
    /// sampled ripple subdifferential at an exact tie. Yield pairs lazily.
    pub fn ripple_bundle(&self) -> impl Iterator<Item = (usize, usize, Vec<f64>)> + '_ {
        self.maxima.iter().flat_map(|hi| {
            self.minima.iter().map(move |lo| {
                let d = hi
                    .db
                    .derivatives
                    .iter()
                    .zip(&lo.db.derivatives)
                    .map(|(h, l)| h - l)
                    .collect();
                (hi.index, lo.index, d)
            })
        })
    }
}

impl SParameterSweep {
    /// Retain all extrema within an absolute tolerance in dB, in grid order.
    /// Use zero tolerance for exact ties.
    pub fn band_db(&self, output: usize, input: usize, tie_db: f64) -> Result<BandDb> {
        if !tie_db.is_finite() || tie_db < 0. || self.points.is_empty() {
            return Err(error("invalid RF band or dB tie tolerance"));
        }
        let mut maximum_db = f64::NEG_INFINITY;
        let mut minimum_db = f64::INFINITY;
        let mut samples = Vec::with_capacity(self.points.len());
        for (index, point) in self.points.iter().enumerate() {
            let db = point.metric(Metric::Db(output, input))?;
            maximum_db = maximum_db.max(db.value);
            minimum_db = minimum_db.min(db.value);
            samples.push(ActiveFrequency {
                index,
                frequency_hz: point.frequency_hz,
                db,
            });
        }
        let maxima = samples
            .iter()
            .filter(|x| maximum_db - x.db.value <= tie_db)
            .cloned()
            .collect();
        let minima = samples
            .into_iter()
            .filter(|x| x.db.value - minimum_db <= tie_db)
            .collect();
        Ok(BandDb {
            maximum_db,
            minimum_db,
            maxima,
            minima,
        })
    }
}

// One rank-one term of dG + jω dC. The index selects either a parameter
// column or a DC state coordinate. Rows are routed through ideal contacts,
// while control voltages and bias coordinates retain their original nodes.
struct MatrixPartial {
    index: usize,
    rows: Pair,
    control: Pair,
    g: f64,
    c: f64,
}

impl MatrixPartial {
    fn contract(&self, x: &[Z], h: &[Z], hz: f64) -> Z {
        difference(h, self.rows)
            * (Z::new(-self.g, -self.c * hz * TAU) * difference(x, self.control))
    }
}

struct DcPartial {
    param: usize,
    rows: Pair,
    rhs: f64,
}

#[derive(Default)]
struct Partials {
    parameters: Vec<(String, f64)>,
    direct: Vec<MatrixPartial>,
    bias: Vec<MatrixPartial>,
    dc: Vec<DcPartial>,
}

fn rows(circuit: &Circuit, (p, n): Pair) -> Pair {
    (circuit.residual_row(p), circuit.residual_row(n))
}

impl CircuitBuilder {
    /// Stamp an ordinary junction and retain its nominal charge parameters
    /// for sensitivity analysis, as the SPICE reader does for a diode card.
    pub fn named_diode(&mut self, name: &str, p: Node, n: Node, model: DiodeModel) -> Result<()> {
        if model.foundry.is_some() || model.breakdown.is_some() {
            return Err(error("unsupported RF diode model"));
        }
        self.diode_model(p, n, model)?;
        self.record_sens_diode(name, model.capacitance);
        Ok(())
    }
}

// The card ledger includes MOS1 instances even for programmatic builders.
// Supply stable assembly indices for raw builder primitives lacking a card.
fn builder_parameters(circuit: &Circuit) -> Result<Vec<(String, Device)>> {
    let core = &circuit.core;
    let mut r = vec![false; core.resistors.len()];
    let mut c = vec![false; core.capacitors.len()];
    let mut l = vec![false; core.inductors.len()];
    let mut d = vec![false; core.diodes.len()];
    let mut sources = vec![false; core.sources.len()];
    let mut gains = 0;
    let mut gates = 0;
    let mut extra = circuit.mos1_series_parameters();
    for (name, device) in core.sens_devices.iter().chain(&extra) {
        match *device {
            Device::Resistor(i, ..) | Device::DiodeSeries(i, _) => r[i] = true,
            Device::Capacitor(i) => c[i] = true,
            Device::Inductor(i) => l[i] = true,
            Device::Diode { index, .. } => d[index] = true,
            Device::Source { index, .. } => sources[index] = true,
            Device::Gain { .. } => gains += 1,
            Device::Mos1(ref mos, ref gate, ..) => {
                // A multiplier column would also need the instance's series
                // resistances and separately stamped junction charges.
                if mos.multiplier != 1. {
                    return Err(error(format!("unsupported RF MOS1 multiplier on {name}")));
                }
                gates += usize::from(gate.is_some());
            }
            Device::Mutual { .. } => (),
            Device::Switch(_) | Device::Osdi(_) | Device::FoundryDiode(_) => {
                return Err(error("unsupported RF sensitivity device"))
            }
        }
    }
    // A fixed opaque law may shift the bias and the AC matrix. Refuse it
    // even if the caller only plans to inspect a passive column.
    if core.devices.len() != core.mos1_group.len() + core.diode_charge_count + gates
        || gains != core.controlled_sources
        || circuit.traits().osdi
        || !circuit.switches.is_empty()
        || !core.tlines.is_empty()
        || !core.delay_taps.is_empty()
        || !core.norton_ports.is_empty()
        || !circuit.drivers.is_empty()
        || !circuit.channels.is_empty()
        || !core.lumped_channels.is_empty()
        || !core.die.nodes.is_empty()
        || !core.smooth.is_empty()
        || core.has_behavioral_sources
        || core.nport_origin.is_some()
    {
        return Err(error(
            "unsupported device or source for exact RF sensitivity",
        ));
    }
    for (i, &(_, _, value)) in core.resistors.iter().enumerate() {
        if !r[i] {
            extra.push((format!("r[{i}]"), Device::Resistor(i, value, 1.)));
        }
    }
    for (i, known) in c.into_iter().enumerate() {
        if !known {
            extra.push((format!("c[{i}]"), Device::Capacitor(i)));
        }
    }
    for (i, known) in l.into_iter().enumerate() {
        if !known {
            extra.push((format!("l[{i}]"), Device::Inductor(i)));
        }
    }
    for (index, known) in d.into_iter().enumerate() {
        if !known {
            if core.diodes[index].charge_device.is_some() {
                return Err(error(
                    "RF diode charge requires registered capacitance parameters (use named_diode)",
                ));
            }
            extra.push((
                format!("d[{index}]"),
                Device::Diode {
                    index,
                    cap: DiodeCapacitance::default(),
                },
            ));
        }
    }
    for (name, source) in &core.named_sources {
        if !sources[source.index] {
            sources[source.index] = true;
            extra.push((
                name.clone(),
                Device::Source {
                    index: source.index,
                    polar: None,
                    bias_axis: SourceBias::Independent,
                },
            ));
        }
    }
    // The offset of a dependent voltage law shares its KVL row with the
    // gain. It is an assembly detail, not an independent bias source.
    for law in &core.kvl {
        if let (Some(_), Some(index)) = (law.control_term, law.source) {
            sources[index] = true;
        }
    }
    // Each port adds one anonymous Norton current in registration order.
    // Exclude these fixed drives while retaining independent builder biases.
    let mut ports = core.rf_ports.iter().peekable();
    for (index, &(p, n, ref source)) in core.sources.iter().enumerate() {
        let Source::Dc(dc) = *source else {
            return Err(error("unsupported time-varying RF bias source"));
        };
        if sources[index]
            || ports
                .next_if(|port| (p, n) == (port.p, port.n) && dc == port.dc / port.z0)
                .is_some()
        {
            continue;
        }
        extra.push((
            format!("source[{index}]"),
            Device::Source {
                index,
                polar: None,
                bias_axis: SourceBias::Independent,
            },
        ));
    }
    if ports.next().is_some() {
        return Err(error("inconsistent RF port bias sources"));
    }
    Ok(extra)
}

impl Partials {
    fn at(circuit: &Circuit, u: &[f64], extra: &[(String, Device)]) -> Result<Self> {
        let devices = circuit.core.sens_devices.iter().chain(extra);
        // Share the linear sensitivity ledger, including branch-form
        // resistors, K cards and integrated flux constraints. Its stamps at
        // zero state give db/dp. At the actual bias add -(dG/dp) u.
        let linear = circuit.hb_linear_partials(devices.clone())?;
        let mut result = Self {
            parameters: linear.labels,
            ..Self::default()
        };
        for s in linear.stamps {
            let v = voltage(u, s.control.0) - voltage(u, s.control.1);
            result.parameter(s.param, s.rows, s.control, s.dc_rhs() - s.g * v, s.g, s.c);
        }
        for (name, device) in devices {
            match device {
                Device::Mos1(mos, gate, ..) => {
                    result.mos(circuit, u, name, mos, gate.as_deref())?
                }
                Device::Diode { index, cap } => {
                    result.diode(circuit, u, name, &circuit.core.diodes[*index], *cap)?
                }
                _ => (),
            }
        }
        // Terminal-coordinate mixed derivatives include charge partition
        // and any Meyer rate rows. A two-terminal charge-only device has
        // the smaller, scalar curvature interface.
        let mut stamp = LocalStamp::default();
        for device in &circuit.core.devices {
            let dev = device.0.as_ref();
            if dev.has_constant_jacobian() {
                continue;
            }
            let nodes = dev.nodes();
            let local = super::terminal_bias(dev, u);
            if let &[p, n] = nodes {
                if !dev.has_nonlinear_resist() {
                    if let Some(dc) = dev.ac_charge_curvature(local[0] - local[1]) {
                        result.pair_curvature(circuit, (p, n), 0., dc);
                        continue;
                    }
                }
            }
            for (axis, &node) in nodes.iter().enumerate() {
                if node != GROUND {
                    if !dev.ac_jacobian_partial(&local, axis, &mut stamp) {
                        return Err(error("unsupported RF device bias derivative"));
                    }
                    Self::local_matrix(&mut result.bias, circuit, node.0, nodes, &stamp);
                }
            }
        }
        if result.parameters.iter().any(|(_, v)| !v.is_finite())
            || result.dc.iter().any(|s| !s.rhs.is_finite())
            || result
                .direct
                .iter()
                .chain(&result.bias)
                .any(|s| !s.g.is_finite() || !s.c.is_finite())
        {
            return Err(error("non-finite RF device partial"));
        }
        Ok(result)
    }

    fn label(&mut self, name: &str, axis: &str, nominal: f64) -> usize {
        let p = self.parameters.len();
        self.parameters.push((format!("{name}.{axis}"), nominal));
        p
    }

    fn parameter(&mut self, param: usize, rows: Pair, control: Pair, rhs: f64, g: f64, c: f64) {
        if rhs != 0. {
            self.dc.push(DcPartial { param, rows, rhs });
        }
        if g != 0. || c != 0. {
            self.direct.push(MatrixPartial {
                index: param,
                rows,
                control,
                g,
                c,
            });
        }
    }

    fn pair_curvature(&mut self, circuit: &Circuit, pair: Pair, g: f64, c: f64) {
        for (node, sign) in [(pair.0, 1.), (pair.1, -1.)] {
            if node != GROUND && (g != 0. || c != 0.) {
                self.bias.push(MatrixPartial {
                    index: node.0,
                    rows: rows(circuit, pair),
                    control: pair,
                    g: sign * g,
                    c: sign * c,
                });
            }
        }
    }

    fn diode(
        &mut self,
        circuit: &Circuit,
        u: &[f64],
        name: &str,
        d: &Diode,
        cap: DiodeCapacitance,
    ) -> Result<()> {
        if d.breakdown.is_some() {
            return Err(error(format!(
                "unsupported RF diode avalanche model on {name}"
            )));
        }
        let pair = (d.p, d.n);
        let rows = rows(circuit, pair);
        let (v, i, g) = d.operating_point(u);
        let curvature =
            d.copies * crate::device::junction_curvature(v, d.unit_isat, d.vt, None, d.level_one);
        self.pair_curvature(circuit, pair, curvature, 0.);
        // At fixed junction voltage, both I and G scale with IS. The
        // reverse continuation has G proportional to VT^3. TT multiplies
        // the same conduction slope in the diffusion capacitance.
        let z = if d.level_one && v < -3. * d.vt {
            -4.
        } else {
            v / d.vt
        };
        let dis = g / d.nominal_is;
        let dvt = -g * (1. + z + d.log_is_scale) / d.nominal_vt;
        let p = self.label(name, "is", d.nominal_is);
        self.parameter(p, rows, pair, -i / d.nominal_is, dis, cap.tt * dis);
        let p = self.label(name, "vt", d.nominal_vt);
        self.parameter(
            p,
            rows,
            pair,
            (g * v + i * d.log_is_scale) / d.nominal_vt,
            dvt,
            cap.tt * dvt,
        );
        for (axis, value, dc) in diode_capacitance_partials(d, cap, v, g) {
            let p = self.label(name, axis, value);
            self.parameter(p, rows, pair, 0., 0., dc);
        }
        Ok(())
    }

    fn local_matrix(
        terms: &mut Vec<MatrixPartial>,
        circuit: &Circuit,
        index: usize,
        nodes: &[Node],
        stamp: &LocalStamp,
    ) {
        for (r, &row) in nodes.iter().enumerate() {
            let row = circuit.residual_row(row);
            if row == GROUND {
                continue;
            }
            for (j, &col) in nodes.iter().enumerate() {
                let k = r * nodes.len() + j;
                let (g, c) = (stamp.jf[k], stamp.jq[k]);
                if col != GROUND && (g != 0. || c != 0.) {
                    terms.push(MatrixPartial {
                        index,
                        rows: (row, GROUND),
                        control: (col, GROUND),
                        g,
                        c,
                    });
                }
            }
        }
    }

    fn local_parameter(
        &mut self,
        circuit: &Circuit,
        param: usize,
        nodes: &[Node],
        stamp: &LocalStamp,
    ) {
        for (&node, &f) in nodes.iter().zip(&stamp.f) {
            let row = circuit.residual_row(node);
            if row != GROUND && f != 0. {
                self.dc.push(DcPartial {
                    param,
                    rows: (row, GROUND),
                    rhs: -f,
                });
            }
        }
        Self::local_matrix(&mut self.direct, circuit, param, nodes, stamp);
    }

    fn mos(
        &mut self,
        circuit: &Circuit,
        u: &[f64],
        name: &str,
        mos: &Mos1,
        gate: Option<&MeyerGate>,
    ) -> Result<()> {
        let x = mos.terminals.map(|node| voltage(u, node));
        mos.check_ac_bias(&x)?;
        let point = EvalPoint {
            x: &x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: false,
        };
        let mut stamp = LocalStamp::default();
        for (axis, value, partial) in mos.geometry_partials() {
            let p = self.label(name, axis, value);
            partial.evaluate_ac(&point, &mut stamp);
            self.local_parameter(circuit, p, &mos.terminals, &stamp);
            if let Some(gate) = gate {
                gate.partial(axis, u, &mut stamp);
                self.local_parameter(circuit, p, &gate.nodes, &stamp);
            }
        }
        // Only the stored threshold needs conversion. Both the channel
        // (vth0) and Meyer gate (vto) already differentiate signed VTO.
        let sign = if mos.kind == MosType::Nmos { 1. } else { -1. };
        for (axis, value) in [
            ("vto", sign * mos.vth),
            ("kp", mos.kp),
            ("lambda", mos.lambda),
        ] {
            let p = self.label(name, axis, value);
            mos.process_stamp(&x, if axis == "vto" { "vth0" } else { axis }, &mut stamp);
            self.local_parameter(circuit, p, &mos.terminals, &stamp);
            if let Some(gate) = gate.filter(|_| axis == "vto") {
                gate.partial(axis, u, &mut stamp);
                self.local_parameter(circuit, p, &gate.nodes, &stamp);
            }
        }
        if let Some(gate) = gate {
            let p = self.label(name, "tox", gate.oxide.tox);
            gate.partial("tox", u, &mut stamp);
            self.local_parameter(circuit, p, &gate.nodes, &stamp);
        }
        Ok(())
    }
}

/// RHS solves at a single frequency, excluding the shared operating point.
/// A repeated sample reuses the first result and reports zero solves.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolveCounts {
    pub ac_forward: usize,
    pub ac_transpose: usize,
    pub dc_transpose: usize,
}

struct Workspace {
    x: Vec<Vec<Z>>,
    h: Vec<Z>,
    q: Vec<Z>,
    re: Vec<f64>,
    im: Vec<f64>,
    work: Vec<f64>,
}

fn drive(rhs: &mut [Z], (p, n): Pair, port: RfPort) {
    rhs.fill(Z::default());
    if p != GROUND {
        rhs[p.0].re += port.inv_root();
    }
    if n != GROUND {
        rhs[n.0].re -= port.inv_root();
    }
}

impl Workspace {
    fn new(dim: usize, ports: usize) -> Self {
        Self {
            x: vec![vec![Z::default(); dim]; ports],
            h: vec![Z::default(); dim],
            q: vec![Z::default(); dim],
            re: vec![0.; dim],
            im: vec![0.; dim],
            work: vec![0.; dim],
        }
    }

    fn sample(
        &mut self,
        circuit: &Circuit,
        parts: &Partials,
        dc: Option<&GpLu>,
        hz: f64,
        ac: &ComplexGpLu,
        scratch: &mut [Z],
    ) -> Result<SParameterPoint> {
        let ports = &circuit.core.rf_ports;
        let mut solves = SolveCounts::default();
        for (x, &port) in self.x.iter_mut().zip(ports) {
            drive(x, rows(circuit, (port.p, port.n)), port);
            ac.solve(x, scratch);
            solves.ac_forward += 1;
            if !x.iter().all(|v| v.is_finite()) {
                return Err(error(format!("non-finite RF drive at {hz} Hz")));
            }
        }
        let mut s = vec![vec![Z::default(); ports.len()]; ports.len()];
        let mut derivatives = Vec::with_capacity(ports.len());
        for (i, &port) in ports.iter().enumerate() {
            let pair = (port.p, port.n);
            drive(&mut self.h, pair, port);
            ac.solve_transpose(&mut self.h, scratch);
            solves.ac_transpose += 1;
            if !self.h.iter().all(|v| v.is_finite()) {
                return Err(error(format!("non-finite RF transpose solve at {hz} Hz")));
            }
            let mut row = Vec::with_capacity(ports.len());
            for (j, x) in self.x.iter().enumerate() {
                let v = difference(x, pair) * port.inv_root();
                s[i][j] = v - (Z::new(f64::from(i == j), 0.) - v);
                let mut ds = vec![Z::default(); parts.parameters.len()];
                for term in &parts.direct {
                    ds[term.index] += term.contract(x, &self.h, hz);
                }
                if let Some(dc) = dc {
                    self.q.fill(Z::default());
                    for term in &parts.bias {
                        self.q[term.index] += term.contract(x, &self.h, hz);
                    }
                    for (k, q) in self.q.iter().enumerate() {
                        self.re[k] = q.re;
                        self.im[k] = q.im;
                    }
                    dc.solve_transpose(&mut self.re, &mut self.work);
                    dc.solve_transpose(&mut self.im, &mut self.work);
                    solves.dc_transpose += 2;
                    if !self.re.iter().chain(&self.im).all(|v| v.is_finite()) {
                        return Err(error(format!("non-finite RF bias adjoint at {hz} Hz")));
                    }
                    for term in &parts.dc {
                        let drop = |u: &[f64]| voltage(u, term.rows.0) - voltage(u, term.rows.1);
                        ds[term.param] += Z::new(drop(&self.re), drop(&self.im)) * term.rhs;
                    }
                }
                for d in &mut ds {
                    *d = *d * 2.;
                }
                if !s[i][j].is_finite() || !ds.iter().all(|v| v.is_finite()) {
                    return Err(error(format!("non-finite RF sensitivity at {hz} Hz")));
                }
                row.push(ds);
            }
            derivatives.push(row);
        }
        Ok(SParameterPoint {
            solves,
            frequency_hz: hz,
            s,
            derivatives,
        })
    }
}

impl Partials {
    fn sweep(
        self,
        circuit: &Circuit,
        u: &[f64],
        matrix: &lti::FrozenMatrix,
        frequencies: &[f64],
        workers: usize,
    ) -> Result<SParameterSweep> {
        let dc = if self.bias.is_empty() {
            None
        } else {
            Some(factor(&circuit.jacobians(0., u)?.0)?)
        };
        // Different refactor histories can round the same frequency a few
        // ulps apart. Solve each distinct input once so exact ties survive
        // scheduling and preserve the original order when expanding repeats.
        let mut first = BTreeMap::new();
        let mut grid = Vec::new();
        for (i, &hz) in frequencies.iter().enumerate() {
            first.entry(hz.to_bits()).or_insert_with(|| {
                grid.push(hz);
                i
            });
        }
        let mut points = matrix.sweep_with_workers(
            &grid,
            workers,
            || Ok(Workspace::new(u.len(), circuit.core.rf_ports.len())),
            |worker, _, hz, ac, work, _| worker.sample(circuit, &self, dc.as_ref(), hz, ac, work),
        )?;
        if points.len() != frequencies.len() {
            let mut unique = points.into_iter();
            points = Vec::with_capacity(frequencies.len());
            for &hz in frequencies {
                let i = first[&hz.to_bits()];
                if i == points.len() {
                    points.push(unique.next().unwrap());
                } else {
                    let mut copy = points[i].clone();
                    copy.solves = SolveCounts::default();
                    points.push(copy);
                }
            }
        }
        Ok(SParameterSweep {
            parameters: self.parameters,
            points,
        })
    }
}

impl Circuit {
    /// Differentiate the complete scattering matrix of the registered RF
    /// ports. Port references, Norton biases and ordinary AC drives are fixed.
    /// Frequencies are positive Hz in caller order, including repeats.
    /// The worker budget schedules independent frequencies.
    ///
    /// Columns include R, C, L, mutual and registered controlled gains,
    /// DC sources, unit-multiplier MOS1 geometry, signed VTO, KP and lambda
    /// at operating temperature, Meyer TOX and ordinary junction parameters.
    /// Unnamed components use zero-based assembly indices. Use [`CircuitBuilder::named_diode`]
    /// for junctions with charge. Unsupported device laws return errors.
    pub fn sparam_adjoint(
        &self,
        frequencies: &[f64],
        workers: usize,
        backend: &Backend,
    ) -> Result<SParameterSweep> {
        let ports = &self.core.rf_ports;
        if ports.is_empty()
            || ports
                .iter()
                .any(|p| p.p == p.n || !p.z0.is_finite() || p.z0 <= 0. || !p.z0.recip().is_finite())
        {
            return Err(error(
                "RF adjoint requires valid ports and positive finite reference impedances",
            ));
        }
        if !(1..=lti::SWEEP_CHUNKS).contains(&workers)
            || frequencies.is_empty()
            || frequencies.iter().any(|hz| !hz.is_finite() || *hz <= 0.)
        {
            return Err(error(format!(
                "RF adjoint requires positive finite frequencies and 1 through {} workers",
                lti::SWEEP_CHUNKS
            )));
        }
        // Foundry paths are recorded as instances even without a named card.
        if self
            .core
            .diode_instances
            .iter()
            .any(|d| matches!(d, super::DiodeInstance::Foundry { .. }))
        {
            return Err(error("unsupported foundry diode for RF sensitivity"));
        }
        self.check_full_sensitivity()?;
        self.check_ac_sensitivity_devices()?;
        let extra = builder_parameters(self)?;
        self.with_lti(backend, |c, u, matrix| {
            Partials::at(c, u, &extra)?.sweep(c, u, &matrix, frequencies, workers)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{device::Oxide, FoundryDiodeModel, NonlinearCapacitor, PortPoint};
    use Metric::*;

    const GRID: [f64; 5] = [1.8e9, 2.3e9, 2.4e9, 2.7e9, 2.8e9];
    const METRICS: [Metric; 7] = [
        Db(0, 0),
        Db(1, 0),
        PhaseRad(1, 0),
        RollettK,
        MsgDb,
        DeltaAbs,
        MagDb,
    ];
    const AXES: [(&str, f64); 21] = [
        ("vdd.dc", 1.8),
        ("rhi", 12e3),
        ("rlo", 8e3),
        ("rd", 130.),
        ("rs", 10.),
        ("lg", 7e-9),
        ("ls", 0.65e-9),
        ("lo", 3.8e-9),
        ("ci", 4e-12),
        ("co", 3e-12),
        ("cg", 0.3e-12),
        ("cd", 0.45e-12),
        ("rf", 520.),
        ("m1.w", 240e-6),
        ("m1.l", 0.24e-6),
        ("m1.kp", 240e-6),
        ("m1.vto", 0.4),
        ("m1.lambda", 0.11),
        ("d1.is", 3e-16),
        ("d1.vt", 0.026),
        ("d1.tt", 60e-12),
    ];
    type Design = [f64; AXES.len()];

    // Common-source MOS1 LNA. A forward-biased junction loads the gate
    // divider. RF feedback across both matching networks makes even the
    // lossless matching elements affect K and the forward/reverse ratio.
    fn lna_builder(p: Design, extra: usize) -> Result<CircuitBuilder> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-16, 1e-14)?;
        let [input, output, vdd, g, d, s, a, bypass, deg] =
            ["in", "out", "vdd", "g", "d", "s", "a", "b", "deg"].map(|name| b.node(name));
        b.rf_port(input, GROUND, 50., 0.)?;
        b.rf_port(output, GROUND, 65., 0.)?;
        b.named_voltage("vdd", vdd, GROUND, Source::Dc(p[0]), Z::default())?;
        for (i, u, v) in [
            (1, vdd, g),
            (2, g, GROUND),
            (3, vdd, d),
            (4, deg, GROUND),
            (12, input, output),
        ] {
            b.resistor(u, v, p[i]);
            b.record_sens_primitive(AXES[i].0, 'r', None);
        }
        for (i, u, v) in [(5, a, g), (6, s, deg), (7, d, bypass)] {
            b.inductor(u, v, p[i]);
            b.record_sens_primitive(AXES[i].0, 'l', None);
        }
        for (i, u, v) in [
            (8, input, a),
            (9, bypass, output),
            (10, g, GROUND),
            (11, d, GROUND),
        ] {
            b.capacitor(u, v, p[i]);
            b.record_sens_primitive(AXES[i].0, 'c', None);
        }
        let mut m = Mos1::new(MosType::Nmos, d, g, s, GROUND);
        m.w = p[13];
        m.l = p[14];
        m.kp = p[15];
        m.vth = p[16];
        m.lambda = p[17];
        m.gamma = 0.25;
        m.cox = 0.006;
        m.cgdo = 0.17e-9;
        m.cgso = 0.35e-9;
        m.cj = 35e-15;
        b.named_mos1("m1", m);
        let cap = DiodeCapacitance::new(0., 1., 0.5, 0.5, p[20])?;
        b.named_diode(
            "d1",
            g,
            GROUND,
            DiodeModel {
                isat: p[18],
                vt: p[19],
                capacitance: cap,
                ..Default::default()
            },
        )?;
        for _ in 0..extra {
            b.capacitor(g, d, 1e-16);
        }
        Ok(b)
    }

    fn lna(p: Design, extra: usize) -> Result<Circuit> {
        lna_builder(p, extra)?.build()
    }

    // Independent oracle. Rebuild all devices, settle the operating point
    // and run the existing port analysis for every side of every step.
    fn oracle(p: Design) -> Result<Vec<PortPoint>> {
        lna(p, 0)?.port_sweep_with_workers(&GRID, 1, &Backend::Sparse)
    }

    fn values(point: &PortPoint) -> [f64; METRICS.len()] {
        let s = &point.s;
        let delta = (s[0][0] * s[1][1] - s[0][1] * s[1][0]).abs();
        let k = (1. - s[0][0].abs().powi(2) - s[1][1].abs().powi(2) + delta.powi(2))
            / (2. * s[0][1].abs() * s[1][0].abs());
        let gain = s[1][0].abs() / s[0][1].abs();
        [
            20. * s[0][0].abs().log10(),
            20. * s[1][0].abs().log10(),
            s[1][0].im.atan2(s[1][0].re),
            k,
            10. * gain.log10(),
            delta,
            10. * (gain * (k - (k * k - 1.).sqrt())).log10(),
        ]
    }

    fn column(table: &SParameterSweep, name: &str) -> usize {
        table
            .parameters
            .iter()
            .position(|(n, _)| n == name)
            .unwrap()
    }

    fn check_two_step_s<const N: usize>(
        c: &Circuit,
        axes: [(&str, f64); N],
        build: impl Fn([f64; N]) -> Result<Circuit>,
    ) -> Result<()> {
        let p = axes.map(|(_, v)| v);
        let table = c.sparam_adjoint(&GRID, 1, &Backend::Sparse)?;
        let sample = |v| build(v)?.port_sweep_with_workers(&GRID, 1, &Backend::Sparse);
        for step in [3e-5, 1.5e-5] {
            let mut worst = 0_f64;
            for (axis, (name, value)) in axes.into_iter().enumerate() {
                let col = column(&table, name);
                assert_eq!(table.parameters[col].1, value);
                let (mut high, mut low) = (p, p);
                high[axis] += value.abs() * step;
                low[axis] -= value.abs() * step;
                let span = high[axis] - low[axis];
                let (plus, minus) = (sample(high)?, sample(low)?);
                for (k, point) in table.points.iter().enumerate() {
                    for i in 0..2 {
                        for j in 0..2 {
                            let fd = (plus[k].s[i][j] - minus[k].s[i][j]) * span.recip();
                            let adj = point.derivatives[i][j][col];
                            let rel = (adj - fd).abs() / fd.abs();
                            assert!(rel <= 1e-6, "{name} S[{i}][{j}] {} Hz step {step:e} rel {rel:e} {adj:?} vs {fd:?}", point.frequency_hz);
                            worst = worst.max(rel);
                        }
                    }
                }
            }
            eprintln!("{N} axes at step {step:e}, worst relative error for S {worst:.3e}");
        }
        Ok(())
    }

    #[test]
    fn cmos_meyer_signed_vto_and_oxide_two_step_oracle() -> Result<()> {
        let axes = [
            ("mn.w", 80e-6),
            ("mn.l", 0.32e-6),
            ("mn.vto", 0.4),
            ("mn.kp", 240e-6),
            ("mn.lambda", 0.11),
            ("mn.tox", 4e-9),
            ("mp.w", 160e-6),
            ("mp.l", 0.32e-6),
            ("mp.vto", -0.42),
            ("mp.kp", 120e-6),
            ("mp.lambda", 0.09),
            ("mp.tox", 5e-9),
        ];
        // Bias each transistor in triode in turn. Both Cgd and Cgs then
        // depend on the drain voltage established by the other transistor.
        for bias in [0.7, 0.9] {
            let build = |p: [f64; 12]| -> Result<_> {
                let mut b = CircuitBuilder::new();
                b.set_newton_tolerances(1e-12, 1e-16, 1e-14)?;
                let [g, d, out, vdd] = ["g", "d", "out", "vdd"].map(|n| b.node(n));
                b.rf_port(g, GROUND, 65., bias)?;
                b.rf_port(out, GROUND, 50., 0.)?;
                b.capacitor(d, out, 4e-12);
                b.named_voltage("vdd", vdd, GROUND, Source::Dc(1.6), Z::default())?;
                let devices = [
                    ("mn", MosType::Nmos, GROUND, 1.),
                    ("mp", MosType::Pmos, vdd, -1.),
                ];
                for ((name, kind, rail, sign), &[w, l, vto, kp, lambda, tox]) in
                    devices.into_iter().zip(p.as_chunks::<6>().0)
                {
                    let mut m = Mos1::level1(kind, [d, g, rail, rail]);
                    m.w = w;
                    m.l = l;
                    m.vth = sign * vto;
                    m.kp = kp;
                    m.lambda = lambda;
                    m.cgdo = 0.17e-9;
                    m.cgso = 0.35e-9;
                    m.cox = 3.9 * 8.854214871e-12 / tox;
                    let gate = m.stamp_meyer(
                        &mut b,
                        27.,
                        Oxide {
                            tox,
                            ..Default::default()
                        },
                    )?;
                    b.named_mos1_at(name, m, 27., Some(gate), 0, [0; 2]);
                }
                b.build()
            };
            let c = build(axes.map(|(_, v)| v))?;
            let u = c.dc(0., &Backend::Sparse)?;
            let drain = voltage(&u, c.node("d").unwrap());
            if bias == 0.7 {
                assert!((bias + 0.42..1.6).contains(&drain));
            } else {
                assert!((0. ..bias - 0.4).contains(&drain));
            }
            check_two_step_s(&c, axes, build)?;
        }
        Ok(())
    }

    #[test]
    fn reverse_biased_lna_varactor_two_step_oracle() -> Result<()> {
        let axes = [
            ("d2.cjo", 0.55e-12),
            ("d2.vj", 0.72),
            ("d2.m", 0.44),
            ("d2.is", 2e-6),
            ("d2.vt", 0.026),
            ("d2.tt", 500e-12),
            ("vtune.dc", 0.12),
        ];
        let build = |[cjo, vj, m, isat, vt, tt, tune]: [f64; 7]| -> Result<_> {
            let mut b = lna_builder(AXES.map(|(_, v)| v), 0)?;
            let input = b.node("in");
            let cathode = b.node("tune");
            b.named_voltage("vtune", cathode, GROUND, Source::Dc(tune), Z::default())?;
            // Match the reader's single-junction LEVEL=1 path. Non-unit
            // area and temperature scaling exercise nominal card derivatives.
            let process = FoundryDiodeModel {
                area: 2.,
                ..Default::default()
            };
            let (temp, nominal) = (310.15, 300.15);
            let emission = vt / (crate::device::BOLTZMANN * nominal / 1.602176634e-19);
            let capacitance = DiodeCapacitance::new(cjo, vj, m, 0.5, tt)?;
            b.temperature_scaled_diode(
                input,
                cathode,
                DiodeModel {
                    isat,
                    vt,
                    capacitance,
                    foundry: Some(process),
                    ..Default::default()
                },
                (temp, nominal),
                process.log_saturation_scale(temp, nominal, emission),
                1.,
            )?;
            b.record_sens_diode("d2", capacitance);
            b.build()
        };
        let c = build(axes.map(|(_, v)| v))?;
        let d = &c.core.diodes[1];
        let (v, _, _) = d.operating_point(&c.dc(0., &Backend::Sparse)?);
        assert!(d.level_one && v < -3. * d.vt);
        check_two_step_s(&c, axes, build)
    }

    #[test]
    fn nonlinear_lna_two_step_full_rebias_oracle_and_ablation() -> Result<()> {
        let p = AXES.map(|(_, v)| v);
        let c = lna(p, 0)?;
        let table = c.sparam_adjoint(&GRID, 1, &Backend::Sparse)?;
        assert_eq!(table.parameters.len(), AXES.len());
        let nominal = oracle(p)?;
        for (point, reference) in table.points.iter().zip(&nominal) {
            assert_eq!(point.frequency_hz, reference.frequency_hz);
            assert_eq!(
                point.solves,
                SolveCounts {
                    ac_forward: 2,
                    ac_transpose: 2,
                    dc_transpose: 8
                }
            );
            for (&z, &want) in point.s.iter().flatten().zip(reference.s.iter().flatten()) {
                assert!((z - want).abs() <= 1e-12 * want.abs());
            }
            for (metric, want) in METRICS.into_iter().zip(values(reference)) {
                let found = point.metric(metric)?.value;
                assert!(
                    (found - want).abs() <= 1e-12,
                    "{metric:?} {found} vs {want}"
                );
            }
        }
        assert!(table.points[2].metric(Db(1, 0))?.value > 9.);
        let frozen = c.with_lti(&Backend::Sparse, |c, u, matrix| {
            let mut parts = Partials::at(c, u, &builder_parameters(c)?)?;
            parts.bias.clear();
            parts.sweep(c, u, &matrix, &GRID, 1)
        })?;
        for step in [3e-5, 1.5e-5] {
            let mut worst = [0_f64; METRICS.len()];
            let mut complex = 0_f64;
            for (axis, (name, value)) in AXES.into_iter().enumerate() {
                let col = column(&table, name);
                assert_eq!(table.parameters[col].1, value);
                let (mut high, mut low) = (p, p);
                high[axis] += value * step;
                low[axis] -= value * step;
                let span = high[axis] - low[axis];
                let (plus, minus) = (oracle(high)?, oracle(low)?);
                for (k, point) in table.points.iter().enumerate() {
                    let hz = point.frequency_hz;
                    for i in 0..2 {
                        for j in 0..2 {
                            let fd = (plus[k].s[i][j] - minus[k].s[i][j]) * span.recip();
                            let adj = point.derivatives[i][j][col];
                            let rel = (adj - fd).abs() / fd.abs();
                            assert!(rel<=1e-6,"{name} S[{i}][{j}] {hz} Hz step {step:e} rel {rel:e} {adj:?} vs {fd:?}");
                            complex = complex.max(rel);
                        }
                    }
                    let (hi, lo) = (values(&plus[k]), values(&minus[k]));
                    for (m, metric) in METRICS.into_iter().enumerate() {
                        let fd = (hi[m] - lo[m]) / span;
                        let adj = point.metric(metric)?.derivatives[col];
                        let rel = ((adj - fd) / fd).abs();
                        assert!(
                            rel <= 1e-6,
                            "{name} {metric:?} {hz} Hz step {step:e} rel {rel:e} {adj:e} vs {fd:e}"
                        );
                        worst[m] = worst[m].max(rel);
                        if k == 2
                            && matches!(name, "rhi" | "m1.vto")
                            && matches!(metric, Db(1, 0) | RollettK)
                        {
                            let fixed = frozen.points[k].metric(metric)?.derivatives[col];
                            let omitted = ((fixed - fd) / fd).abs();
                            assert!(omitted > 0.5, "{name} {metric:?} ablation {omitted}");
                            eprintln!("{name} {metric:?} at {hz} Hz, relative error with fixed bias {omitted:.3e}, coupled {rel:.3e}");
                        }
                    }
                }
            }
            eprintln!("{} axes x {} frequencies at step {step:e}, worst relative error for S {complex:.3e}, {METRICS:?} {worst:?}",AXES.len(), GRID.len());
        }
        Ok(())
    }

    fn bits(z: &Z) -> [u64; 2] {
        [z.re.to_bits(), z.im.to_bits()]
    }

    #[test]
    fn one_and_four_workers_preserve_all_bits_and_tie_bundles() -> Result<()> {
        let p = AXES.map(|(_, v)| v);
        let mut grid = [2.4e9, 2.7e9, 1.8e9, 2.3e9, 2.8e9].repeat(9);
        grid.extend((0..32).map(|k| 1.9e9 + f64::from(k) * 1e7));
        let run = |workers| lna(p, 0)?.sparam_adjoint(&grid, workers, &Backend::Sparse);
        let (one, four) = (run(1)?, run(4)?);
        assert_eq!(one.parameters, four.parameters);
        assert_eq!(one.points.len(), grid.len());
        assert_eq!(four.points.len(), grid.len());
        assert!(one.points[5..45]
            .iter()
            .all(|p| p.solves == SolveCounts::default()));
        for ((a, b), hz) in one.points.iter().zip(&four.points).zip(grid) {
            assert_eq!(a.frequency_hz.to_bits(), hz.to_bits());
            assert_eq!(b.frequency_hz.to_bits(), hz.to_bits());
            assert_eq!(a.solves, b.solves);
            assert!(a
                .s
                .iter()
                .flatten()
                .map(bits)
                .eq(b.s.iter().flatten().map(bits)));
            assert!(a.derivatives.iter().flatten().flatten().map(bits).eq(b
                .derivatives
                .iter()
                .flatten()
                .flatten()
                .map(bits)));
            for metric in METRICS {
                let (x, y) = (a.metric(metric)?, b.metric(metric)?);
                assert_eq!(x.value.to_bits(), y.value.to_bits());
                assert_eq!(x.ranking(), y.ranking());
                assert!(x
                    .derivatives
                    .iter()
                    .zip(y.derivatives)
                    .all(|(u, v)| u.to_bits() == v.to_bits()));
            }
        }
        let large = lna(p, 256)?.sparam_adjoint(&[GRID[2]], 1, &Backend::Sparse)?;
        assert_eq!(large.parameters.len(), AXES.len() + 256);
        assert_eq!(large.points[0].solves, one.points[0].solves);
        let reflection = one.band_db(0, 0, 0.)?;
        let gain = one.band_db(1, 0, 0.)?;
        assert_eq!(reflection.maxima.len(), 9);
        assert!(reflection.maxima.iter().all(|x| x.frequency_hz == 2.8e9));
        assert_eq!(gain.maxima.len(), 9);
        assert_eq!(gain.minima.len(), 9);
        assert!(gain.ripple_db() > 2.);
        assert_eq!(gain.ripple_bundle().count(), 81);
        for (peak, valley, d) in gain.ripple_bundle() {
            assert_eq!((peak % 5, valley % 5), (0, 2));
            assert_eq!(
                d[0],
                gain.maxima[0].db.derivatives[0] - gain.minima[0].db.derivatives[0]
            );
        }
        Ok(())
    }

    #[test]
    fn differential_three_port_and_distinct_frequency_ties() -> Result<()> {
        let build = |r| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [a, bn, c] = ["a", "b", "c"].map(|name| b.node(name));
            b.rf_port(a, bn, 37., 0.)?;
            b.rf_port(bn, c, 60., 0.)?;
            b.rf_port(c, GROUND, 75., 0.)?;
            b.resistor(a, GROUND, r);
            b.resistor(bn, GROUND, 82.);
            b.resistor(a, c, 115.);
            b.build()
        };
        let table = build(40.)?.sparam_adjoint(&GRID, 4, &Backend::Sparse)?;
        let sample = |r| -> Result<_> {
            Ok(build(r)?
                .port_sweep(&[GRID[0]], &Backend::Sparse)?
                .remove(0)
                .s)
        };
        let (hi, lo) = (sample(40.001)?, sample(39.999)?);
        let point = &table.points[0];
        for i in 0..3 {
            for j in 0..3 {
                let fd = (hi[i][j] - lo[i][j]) * 500.;
                assert!((point.derivatives[i][j][0] - fd).abs() <= 1e-6 * fd.abs());
            }
        }
        assert_eq!(
            point.solves,
            SolveCounts {
                ac_forward: 3,
                ac_transpose: 3,
                dc_transpose: 0
            }
        );
        for metric in [RollettK, MsgDb, DeltaAbs, MagDb, Db(3, 0)] {
            assert!(point.metric(metric).is_err());
        }
        let band = table.band_db(2, 0, 0.)?;
        assert_eq!(band.ripple_db(), 0.);
        assert_eq!(band.maxima.len(), GRID.len());
        assert_eq!(band.minima.len(), GRID.len());
        Ok(())
    }

    #[test]
    fn resonant_tie_keeps_opposite_matching_slopes() -> Result<()> {
        // The series reactance is -50 ohm at f and +50 ohm at 2f.
        // Both reflection maxima are active, with opposite L sensitivities.
        let f = 1e9;
        let mut b = CircuitBuilder::new();
        let [a, x, y] = ["a", "x", "y"].map(|n| b.node(n));
        b.rf_port(a, GROUND, 50., 0.)?;
        b.resistor(a, x, 50.);
        b.inductor(x, y, 50. / (TAU * f));
        b.capacitor(y, GROUND, 1. / (100. * TAU * f));
        let table = b
            .build()?
            .sparam_adjoint(&[f, 1.5 * f, 2. * f], 1, &Backend::Sparse)?;
        let band = table.band_db(0, 0, 1e-12)?;
        assert_eq!((band.maxima.len(), band.minima.len()), (2, 1));
        let l = column(&table, "l[0]");
        let (lo, hi) = (
            band.maxima[0].db.derivatives[l],
            band.maxima[1].db.derivatives[l],
        );
        assert!(lo < 0. && hi > 0. && (hi + 2. * lo).abs() <= 1e-12 * hi);
        assert_eq!(
            band.ripple_bundle()
                .map(|(i, j, _)| (i, j))
                .collect::<Vec<_>>(),
            [(0, 1), (2, 1)]
        );
        Ok(())
    }

    #[test]
    fn anonymous_diode_and_dc_bias_exclude_the_port_norton_drive() -> Result<()> {
        let build = |current| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.set_newton_tolerances(1e-12, 1e-16, 1e-14)?;
            b.current(GROUND, a, Source::Dc(current));
            b.rf_port(a, GROUND, 65., 0.7)?;
            b.diode(a, GROUND, 1e-12, 0.026);
            b.build()
        };
        let table = build(1e-3)?.sparam_adjoint(&GRID, 1, &Backend::Sparse)?;
        assert_eq!(table.parameters.len(), 3);
        assert_eq!(table.parameters[column(&table, "d[0].is")].1, 1e-12);
        let i = column(&table, "source[0].dc");
        let sample = |v| -> Result<_> {
            Ok(build(v)?.port_sweep_with_workers(&GRID, 1, &Backend::Sparse)?[0].s[0][0])
        };
        let fd = (sample(1e-3 + 1e-8)? - sample(1e-3 - 1e-8)?) * 5e7;
        assert!(fd.abs() > 1.);
        assert!((table.points[0].derivatives[0][0][i] - fd).abs() <= 1e-6 * fd.abs());
        Ok(())
    }

    #[test]
    fn invalid_ports_nulls_and_unsupported_devices_fail_closed() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.resistor(a, GROUND, 1.);
        for z in [0., -50., f64::INFINITY, f64::NAN] {
            assert!(b.rf_port(a, GROUND, z, 0.).is_err());
        }
        assert!(b.rf_port(a, a, 50., 0.).is_err());
        assert!(b
            .build()?
            .sparam_adjoint(&GRID, 1, &Backend::Sparse)
            .is_err());
        let mut b = CircuitBuilder::new();
        let [a, z] = ["a", "z"].map(|n| b.node(n));
        b.rf_port(a, GROUND, 1., 0.)?;
        b.resistor(a, GROUND, 1.);
        b.rf_port(z, GROUND, 2., 0.)?;
        b.resistor(z, GROUND, 4.);
        let c = b.build()?;
        for (freq, workers) in [(&[][..], 1), (&[0.], 1), (&[f64::NAN], 1), (&GRID, 0)] {
            assert!(c.sparam_adjoint(freq, workers, &Backend::Sparse).is_err());
        }
        let err = c
            .sparam_adjoint(&GRID, lti::SWEEP_CHUNKS + 1, &Backend::Sparse)
            .unwrap_err();
        assert!(err
            .to_string()
            .contains(&format!("1 through {} workers", lti::SWEEP_CHUNKS)));
        let table = c.sparam_adjoint(&GRID, 1, &Backend::Sparse)?;
        let point = &table.points[0];
        assert_eq!(point.s[0][0], Z::default());
        assert_eq!(point.derivatives[0][0][0].re, 0.5);
        for metric in [Db(0, 0), PhaseRad(1, 0), RollettK, MsgDb, DeltaAbs, MagDb] {
            assert!(point.metric(metric).is_err());
        }
        assert!(table.band_db(1, 0, 0.).is_err());
        assert!(table.band_db(1, 1, -1.).is_err());
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.rf_port(a, GROUND, 50., 0.)?;
        b.resistor(a, GROUND, 100.);
        b.nonlinear_capacitor(NonlinearCapacitor::new(a, GROUND, 1e-12, 1e-13));
        let err = b
            .build()?
            .sparam_adjoint(&GRID, 1, &Backend::Sparse)
            .unwrap_err();
        assert!(err.to_string().contains("unsupported"));
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.rf_port(a, GROUND, 50., 0.)?;
        b.diode_model(
            a,
            GROUND,
            DiodeModel {
                foundry: Some(FoundryDiodeModel::default()),
                ..Default::default()
            },
        )?;
        let err = b
            .build()?
            .sparam_adjoint(&GRID, 1, &Backend::Sparse)
            .unwrap_err();
        assert!(err.to_string().contains("unsupported foundry diode"));
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.rf_port(a, GROUND, 50., 0.7)?;
        let mut mos = Mos1::new(MosType::Nmos, a, a, GROUND, GROUND);
        mos.multiplier = 2.;
        b.named_mos1("m1", mos);
        let err = b
            .build()?
            .sparam_adjoint(&GRID, 1, &Backend::Sparse)
            .unwrap_err();
        assert!(err
            .to_string()
            .contains("unsupported RF MOS1 multiplier on m1"));
        Ok(())
    }
}
