//! Reverse derivatives of one-sided noise power, RMS voltage and noise figure.
//!
//! With a real output selector, h = conj(z) solves Yᵀh = c. For t_j = hᵀe_j,
//! differentiate the noise sources and the common transfer separately:
//!
//! ```text
//! dS = Σ |t_j|² dS_j - Re(hᵀ dY w),   Y w = Σ 2 S_j conj(t_j) e_j
//! d ln |H|² = -Re(hᵀ dY u),          Y u = 2 b / H,  H = hᵀb.
//! ```
//!
//! DUT noise, log gain and (when present) external termination noise share
//! one forward substitution through the AC factors.
//! Their real bias derivatives likewise share one solve against the transposed
//! DC Jacobian. Only sparse contractions and result storage scale with the
//! number of parameters. Integration reuses the total spot derivatives.

use super::{
    lti::BiasNoise,
    sens::{difference, diode_capacitance_partials, Device},
    voltage, Circuit, Node, XfSource, GROUND,
};
use crate::detmath;
use crate::{
    device::{shot_noise, thermal_noise, MeyerGate},
    error,
    linear::{parallel_jobs, Backend, Csc, Matrix},
    sparse_lu::{CscPattern, HelixLu, Symbolic},
    Complex64 as Z, LocalStamp, Mos1, MosType, Result,
};
use std::{collections::BTreeMap, f64::consts::TAU, sync::Arc};

type Pair = (Node, Node);

/// Resistance used for the input noise reference.
#[derive(Clone, Copy, Debug)]
pub enum SourceResistance<'a> {
    /// Effective resistance and temperature of this flattened SPICE resistor,
    /// or the series impedance of a named RF input at the 290 K reference.
    /// Its derivative includes the explicit reference term in the noise figure.
    /// A noiseless resistor sets the reference but supplies no deck noise.
    Resistor(&'a str),
    /// Fixed reference in ohms at the circuit temperature (290 K for RF ports).
    /// An ordinary drive supplies the reference noise externally unless
    /// a matching series (voltage) or shunt (current) resistor supplies it.
    Fixed(f64),
}

#[derive(Clone, Copy, Debug)]
pub enum NoiseQuadrature {
    /// Trapezoids on S(f) against f.
    Trapezoid,
    /// Trapezoids on f S(f) against ln(f).
    LogTrapezoid,
    /// Exact integral of each log-log interpolant, as in Zams INTNOIZ.
    PowerLaw,
}

#[derive(Clone, Copy, Debug)]
pub struct NoiseAdjointOptions<'a> {
    /// Unit independent voltage drive, or a Norton current drive referred
    /// to the equivalent open-circuit voltage across the source resistance.
    pub source: &'a str,
    pub resistance: SourceResistance<'a>,
    pub quadrature: NoiseQuadrature,
    /// Frequency workers, 1 through 20.
    pub workers: usize,
}

#[derive(Debug, Default)]
pub struct NoiseAdjointPoint {
    pub frequency_hz: f64,
    /// One-sided output voltage PSD in V²/Hz.
    pub output_psd: f64,
    /// Noise figure in dB relative to the selected source.
    pub nf_db: f64,
    /// Absolute derivatives in the order of [NoiseAdjoint::parameters].
    pub d_output_psd: Vec<f64>,
    pub d_nf_db: Vec<f64>,
    /// Source labels and transferred V²/Hz, largest first. Ties retain
    /// assembly order, as in [Circuit::ranked_noise_sweep].
    pub contributors: Vec<(Arc<str>, f64)>,
}

#[derive(Debug)]
pub struct NoiseAdjoint {
    /// True if the source contribution was added separately to the noise
    /// factor. Otherwise the deck already includes the reference noise.
    pub reference_added: bool,
    /// Flattened names and nominal values. MOS1 VTO uses the signed
    /// `.vth0` convention of [Circuit::ac_sensitivity].
    pub parameters: Vec<(String, f64)>,
    pub points: Vec<NoiseAdjointPoint>,
    /// RMS output noise in volts over the supplied band.
    pub vn_rms: f64,
    pub d_vn_rms: Vec<f64>,
}

impl Circuit {
    /// Differentiate all spots and their band integral at a single DC bias.
    /// Frequencies must be positive, finite and strictly increasing. A single
    /// spot has zero bandwidth and returns zero RMS and RMS derivatives.
    ///
    /// Columns cover named R/C/L and mutual coupling, controlled-source gains,
    /// constant voltage and current drives (`.dc`), Shockley diode `.is` and,
    /// when present, `.rs`, depletion `.cjo`, `.vj`, `.m` and diffusion `.tt`.
    /// Diode KF and AF are fixed coefficients of the bias-dependent flicker noise.
    ///
    /// Intrinsic MOS1 columns are `.w`, `.l`, signed VTO (`.vth0`), `.kp`
    /// and `.lambda` at operating temperature, plus nonzero `.gamma` and
    /// per-copy series resistances `.rd` and `.rs`. A Meyer gate adds `.tox`,
    /// including the change in KP when derived from mobility and TOX.
    /// The reference is a unit excitation independent of AC card magnitude
    /// and phase. Both the AC and DC derivatives use analytic device stamps.
    pub fn noise_adjoint(
        &self,
        frequencies: &[f64],
        output: Pair,
        options: NoiseAdjointOptions<'_>,
        backend: &Backend,
    ) -> Result<NoiseAdjoint> {
        self.validate_noise_sweep(frequencies, options.workers)?;
        if frequencies.windows(2).any(|w| w[0] >= w[1]) {
            return Err(error(
                "noise adjoint frequencies must be strictly increasing",
            ));
        }
        if output.0 == output.1 {
            return Err(error("noise output nodes must be distinct"));
        }
        self.check_channels("noise-sens")?;
        self.check_ac_sensitivity_devices()?;
        self.check_full_sensitivity()?;
        let core = &self.core;
        let gates = core
            .sens_devices
            .ordinary()
            .iter()
            .filter(|(_, d)| matches!(d, Device::Mos1(_, Some(_), _)))
            .count();
        if self.traits().osdi
            || !self.switches.is_empty()
            || !core.tlines.is_empty()
            || !core.delay_taps.is_empty()
            || core.devices.len() != core.diode_charge_count + core.mos1_group.len() + gates
            || core.resistor_models.values().any(|m| m.kf != 0.)
            || core.diodes.iter().any(|d| d.breakdown.is_some())
        {
            return Err(error("unsupported noise adjoint device or noise model"));
        }
        let selector = self.sens_output(output)?;
        let drive = self.drive_rows(options.source)?;
        self.with_sweep_state(|c| {
            let bias = c.operating_point(None, None, backend)?;
            let (model, mut reference) = Model::new(c, &bias, output, options)?;
            let jac = c.ac_jacobians(0., &bias)?;
            if let SourceResistance::Fixed(r) = options.resistance {
                reference.external = reference.input_port.is_some()
                    || !c.has_source_resistor(drive, &selector, r, &jac);
            }
            let ac = Admittance::new(jac)?;
            let dc = c
                .traits()
                .nonlinear()
                .then(|| {
                    let g = c.jacobians(0., &bias)?.0.transpose()?;
                    let csc = Csc::from(&g);
                    factor(
                        &CscPattern {
                            n: g.dim(),
                            col_ptr: csc.offsets,
                            row_idx: csc.row_indices,
                        },
                        &csc.values,
                    )
                })
                .transpose()?;
            let points = ac.sweep(frequencies, options.workers, |hz, lu| {
                model.spot(hz, lu, dc.as_ref(), &selector, drive, reference)
            })?;
            let (vn_rms, d_vn_rms) = integrate(&points, options.quadrature)?;
            Ok(NoiseAdjoint {
                reference_added: reference.external,
                parameters: model.parameters,
                points,
                vn_rms,
                d_vn_rms,
            })
        })
    }

    // Identify an already modeled reference once per bias, independently
    // of element spelling, frequency and the measured noise level.
    fn has_source_resistor(
        &self,
        drive: Pair,
        selector: &[f64],
        r: f64,
        (g, cap): &(Matrix, Matrix),
    ) -> bool {
        let noisy = |i: usize| {
            self.core
                .resistor_temperatures
                .get(&i)
                .is_none_or(|&t| t == self.core.temperature)
                && self.resistor_noise(i).2 > 0.
        };
        let (row, other) = drive;
        let Some(pins) = self.voltage_source_pins(row.0) else {
            // A Norton reference drives the same two KCL rows.
            return self
                .core
                .resistors
                .iter()
                .enumerate()
                .any(|(i, &(p, n, value))| {
                    value == r && noisy(i) && [drive, (other, row)].contains(&rows(self, (p, n)))
                });
        };
        let leg = |pin: Node, opposite: Node| {
            if pin == GROUND || selector[pin.0] != 0. {
                return None;
            }
            // An ideal grounded drive fixes the pin voltage. A shunt at
            // that pin can affect only its branch current, unless sensed.
            let ignore_shunts = opposite == GROUND
                && (0..g.dim())
                    .all(|j| j == pin.0 || (g.get(j, row.0) == 0. && cap.get(j, row.0) == 0.));
            let mut attached =
                self.core
                    .resistors
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &(p, n, value))| {
                        let (p, n) = rows(self, (p, n));
                        let end = if p == pin {
                            n
                        } else if n == pin {
                            p
                        } else {
                            return None;
                        };
                        (end != opposite).then_some((i, end, value))
                    });
            let (i, end, value) = attached.next()?;
            if !noisy(i) || attached.next().is_some() {
                return None;
            }
            // Aside from the drive and this resistor, no equation may
            // sense the shared pin. Check both DC and reactive stamps.
            let branch = self.core.resistor_branches.get(&i);
            let isolated = (0..g.dim()).all(|j| {
                if j == row.0 || (ignore_shunts && j == pin.0) {
                    return true;
                }
                let expected = match branch {
                    Some(branch) if j == branch.0 => 1.,
                    None if j == pin.0 || j == end.0 => value.recip(),
                    _ => 0.,
                };
                cap.get(j, pin.0) == 0. && g.get(j, pin.0).abs() == expected
            });
            isolated.then_some(value)
        };
        let [p, n] = pins;
        let a = leg(p, n);
        let b = leg(n, p);
        a == Some(r) || b == Some(r) || a.zip(b).is_some_and(|(x, y)| x + y == r)
    }
}

// Split Y into [G -ωC; ωC G] so the existing sparse multi-RHS kernel can
// solve the two complex columns in one pass. Its real transpose represents
// Yᴴ. Freeze the pattern and the C slots once for the entire sweep.
struct Admittance {
    plan: Arc<Symbolic>,
    values: Vec<f64>,
    reactive: Vec<(usize, f64)>,
}

fn factor(pattern: &CscPattern, values: &[f64]) -> Result<HelixLu> {
    let mut lu = HelixLu::analyze(pattern, values, 1)?;
    lu.factor(values)?;
    Ok(lu)
}

impl Admittance {
    fn new((g, c): (Matrix, Matrix)) -> Result<Self> {
        let n = g.dim();
        let (g, c) = (Csc::from(&g), Csc::from(&c));
        let mut col_ptr = vec![0];
        let mut row_idx = Vec::new();
        let mut values = Vec::new();
        let mut reactive = Vec::new();
        for col in [0, n] {
            for j in 0..n {
                for row in [0, n] {
                    let block = if row == col { &g } else { &c };
                    for k in block.offsets[j]..block.offsets[j + 1] {
                        let v = block.values[k];
                        if v == 0. {
                            continue;
                        }
                        row_idx.push(row + block.row_indices[k]);
                        if row != col {
                            reactive.push((values.len(), if row == 0 { -v } else { v }));
                        }
                        values.push(v);
                    }
                }
                col_ptr.push(values.len());
            }
        }
        Ok(Self {
            plan: HelixLu::newton_plan(&CscPattern {
                n: 2 * n,
                col_ptr,
                row_idx,
            })?,
            values,
            reactive,
        })
    }

    fn sweep(
        &self,
        frequencies: &[f64],
        workers: usize,
        spot: impl Fn(f64, &HelixLu) -> Result<NoiseAdjointPoint> + Sync,
    ) -> Result<Vec<NoiseAdjointPoint>> {
        let mut points = Vec::new();
        points.resize_with(frequencies.len(), NoiseAdjointPoint::default);
        let size = frequencies.len().div_ceil(workers);
        let jobs = frequencies.chunks(size).zip(points.chunks_mut(size));
        parallel_jobs(jobs, workers, |(grid, chunk)| {
            // Share the symbolic schedule. Each worker owns the numeric
            // storage and factors each frequency with independent pivoting.
            let mut lu = HelixLu::from_newton_plan(self.plan.clone(), 1);
            let mut values = self.values.clone();
            for (&hz, point) in grid.iter().zip(chunk) {
                for &(i, c) in &self.reactive {
                    values[i] = c * hz * TAU;
                }
                lu.factor(&values)
                    .map_err(|e| error(format!("noise at {hz} Hz: {e}")))?;
                *point = spot(hz, &lu)?;
            }
            Ok(())
        })?;
        Ok(points)
    }
}

fn inject(x: &mut [f64], (p, n): Pair, value: f64) {
    if p != GROUND {
        x[p.0] += value;
    }
    if n != GROUND {
        x[n.0] -= value;
    }
}

fn excite(x: &mut [f64], rows: Pair, z: Z) {
    let (re, im) = x.split_at_mut(x.len() / 2);
    inject(re, rows, z.re);
    inject(im, rows, z.im);
}

fn complex(x: &[f64]) -> Vec<Z> {
    let (re, im) = x.split_at(x.len() / 2);
    re.iter().zip(im).map(|(&a, &b)| Z::new(a, b)).collect()
}

#[derive(Clone, Copy)]
struct Reference {
    density: f64,
    // Whether the source's thermal noise is absent from the DUT sum.
    external: bool,
    // KVL row of the selected RF source, even when its noise is disabled.
    input_port: Option<Node>,
    // Column and logarithmic derivative of the thermal input PSD.
    slope: Option<(usize, f64)>,
}

#[derive(Clone, Copy)]
enum Axis {
    Parameter(usize),
    Bias(Pair),
}

struct Gradient {
    direct: Vec<f64>,
    bias: Vec<f64>,
}

impl Gradient {
    fn add(&mut self, axis: Axis, v: f64) {
        match axis {
            Axis::Parameter(j) => self.direct[j] += v,
            Axis::Bias(pair) => inject(&mut self.bias, pair, v),
        }
    }
}

struct Stamp {
    axis: Axis,
    rows: Pair,
    control: Pair,
    g: f64,
    c: f64,
}

struct Channel<'a> {
    mos: &'a Mos1,
    gate: Option<&'a MeyerGate>,
    x: [f64; 4],
    rows: Pair,
    columns: BTreeMap<&'static str, usize>,
    gamma: Option<(usize, f64)>,
}

struct Junction {
    rows: Pair,
    pins: Pair,
    current: f64,
    g: f64,
    kf: f64,
    af: f64,
    is_column: Option<usize>,
}

struct PortNoise {
    label: Arc<str>,
    source: BiasNoise,
    column: Option<usize>,
    external: bool,
}

#[derive(Clone, Copy)]
enum ThermalSlope {
    Relative(f64),
    Short(Node, f64),
}

// Sparse partials at the operating point. Each AC derivative is either a
// direct card derivative or a mixed derivative with respect to a bias.
#[derive(Default)]
struct Model<'a> {
    parameters: Vec<(String, f64)>,
    sources: Vec<BiasNoise>,
    labels: Vec<Arc<str>>,
    ports: Vec<PortNoise>,
    ac: Vec<Stamp>,
    dc: Vec<(usize, Pair, f64)>,
    // Source index, parameter column and density derivative.
    thermal: Vec<(usize, usize, ThermalSlope)>,
    junctions: Vec<Junction>,
    channels: Vec<Channel<'a>>,
}

fn rows(c: &Circuit, (p, n): Pair) -> Pair {
    (c.residual_row(p), c.residual_row(n))
}

impl<'a> Model<'a> {
    fn new(
        c: &'a Circuit,
        bias: &[f64],
        output: Pair,
        options: NoiseAdjointOptions<'_>,
    ) -> Result<(Self, Reference)> {
        let devices = &c.core.sens_devices;
        // The linear stamps already handle KVL resistors, flux constraints,
        // controlled sources and residual-row routing.
        let series = c.mos1_series_parameters();
        let linear = c.hb_linear_partials(devices.iter().chain(&series))?;
        let mut model = Self {
            parameters: linear.labels,
            ..Self::default()
        };
        for s in linear.stamps {
            model.stamp(Axis::Parameter(s.param), s.rows, s.control, s.g, s.c);
            // hb_linear_partials supplies the source term at zero bias.
            let v = voltage(bias, s.control.0) - voltage(bias, s.control.1);
            let rhs = s.dc_rhs() - s.g * v;
            if rhs != 0. {
                model.dc.push((s.param, s.rows, rhs));
            }
        }
        model.sources = c.noise_at_bias(bias, Some(&mut model.labels))?;
        if model.labels.len() != model.sources.len() {
            return Err(error("noise source and label counts differ"));
        }
        for d in &c.core.diodes {
            let (v, current, g) = d.operating_point(bias);
            let pins = (d.p, d.n);
            let curvature =
                crate::device::junction_curvature(v, d.unit_isat, d.vt, d.breakdown, d.level_one);
            model.stamp(
                Axis::Bias(pins),
                rows(c, pins),
                pins,
                d.copies * curvature,
                0.,
            );
            model.junctions.push(Junction {
                pins,
                rows: rows(c, pins),
                current,
                g,
                kf: d.kf,
                af: d.af,
                is_column: None,
            });
        }
        let mut local = LocalStamp::default();
        for device in &c.core.devices {
            let dev = device.0.as_ref();
            // Mutual flux is linear. Its L and K derivatives are already
            // in hb_linear_partials and there is no bias curvature.
            if dev.has_constant_jacobian() {
                continue;
            }
            let nodes = dev.nodes();
            let x = super::terminal_bias(dev, bias);
            if let &[p, n] = nodes {
                let pins = (p, n);
                let curvature = dev
                    .ac_charge_curvature(x[0] - x[1])
                    .ok_or_else(|| error("missing junction charge curvature"))?;
                model.stamp(Axis::Bias(pins), rows(c, pins), pins, 0., curvature);
                continue;
            }
            for (i, &pin) in nodes.iter().enumerate() {
                if pin != GROUND {
                    if !dev.ac_jacobian_partial(&x, i, &mut local) {
                        return Err(error("missing analytic AC bias derivative"));
                    }
                    model.local_stamp(c, Axis::Bias((pin, GROUND)), nodes, &local);
                }
            }
        }
        let columns: BTreeMap<_, _> = model
            .parameters
            .iter()
            .enumerate()
            .map(|(i, (name, _))| (name.clone(), i))
            .collect();
        // The ordinary sweep groups series noise with the channel. The
        // adjoint needs the individual thermal powers for RD and RS.
        for (name, device) in series {
            if let Device::Resistor(i, _, scale) = device {
                model.labels[i] = name.as_str().into();
                model.add_thermal(&columns, &name, c, i, scale)?;
            }
        }
        for (name, device) in devices {
            match device {
                Device::Resistor(i, _, scale) => {
                    model.add_thermal(&columns, name, c, *i, *scale)?;
                }
                Device::DiodeSeries(i, area) => {
                    model.add_thermal(&columns, name, c, *i, 1. / area)?;
                }
                Device::Diode { index, cap } => {
                    // Without avalanche both the current and conductance
                    // scale linearly with nominal IS, also in reverse leakage.
                    let d = &c.core.diodes[*index];
                    let j = model.parameters.len();
                    model.parameters.push((format!("{name}.is"), d.nominal_is));
                    let junction = &mut model.junctions[*index];
                    junction.is_column = Some(j);
                    let g = junction.g;
                    let dg = g / d.nominal_is;
                    let (rows, pins) = (junction.rows, junction.pins);
                    model.dc.push((j, rows, -junction.current / d.nominal_is));
                    model.stamp(Axis::Parameter(j), rows, pins, dg, cap.tt * dg);
                    let v = voltage(bias, d.p) - voltage(bias, d.n);
                    for (axis, value, dc) in diode_capacitance_partials(d, *cap, v, g) {
                        let j = model.parameters.len();
                        model.parameters.push((format!("{name}.{axis}"), value));
                        model.stamp(Axis::Parameter(j), rows, pins, 0., dc);
                    }
                }
                Device::Mos1(mos, gate, stamps) => {
                    let x = mos.terminals.map(|node| voltage(bias, node));
                    mos.check_ac_bias(&x)?;
                    let mut channel = Channel {
                        mos,
                        gate: gate.as_deref(),
                        x,
                        columns: BTreeMap::new(),
                        gamma: None,
                        rows: rows(c, (mos.terminals[0], mos.terminals[2])),
                    };
                    let mut add = |axis, nominal, channel_stamp: Option<&LocalStamp>| {
                        let j = model.parameters.len();
                        channel.columns.insert(axis, j);
                        model.parameters.push((format!("{name}.{axis}"), nominal));
                        if let Some(stamp) = channel_stamp {
                            model.local_stamp(c, Axis::Parameter(j), &mos.terminals, stamp);
                        }
                        if let Some(gate) = gate
                            .as_ref()
                            .filter(|_| matches!(axis, "w" | "l" | "vth0" | "tox"))
                        {
                            // The seven-node gate owns the entire TOX partial,
                            // including dKP/dTOX when KP is derived from U0.
                            let mut stamp = LocalStamp::default();
                            let key = if axis == "vth0" { "vto" } else { axis };
                            gate.partial(key, bias, &mut stamp);
                            model.local_stamp(c, Axis::Parameter(j), &gate.nodes, &stamp);
                        }
                    };
                    for (axis, nominal, partial) in mos.geometry_partials() {
                        super::evaluate(
                            &partial,
                            0.,
                            bias,
                            super::EvalMode {
                                analysis: super::Analysis::Ac,
                                ..super::EvalMode::SAMPLE
                            },
                            &mut Vec::new(),
                            &mut local,
                        );
                        add(axis, nominal, Some(&local));
                    }
                    let vto = if mos.kind == MosType::Nmos {
                        mos.vth
                    } else {
                        -mos.vth
                    };
                    for (axis, nominal) in [("vth0", vto), ("kp", mos.kp), ("lambda", mos.lambda)] {
                        mos.process_stamp(&x, axis, &mut local);
                        add(axis, nominal, Some(&local));
                    }
                    if let Some(gate) = gate {
                        add("tox", gate.oxide.tox, None);
                    }
                    if let Some(dv) = mos.gamma_stamp(&x, stamps.nominal_phi, &mut local) {
                        add("gamma", mos.gamma, Some(&local));
                        let j = channel.columns["gamma"];
                        if let Some(gate) = gate {
                            gate.gamma_partial(dv, bias, &mut local);
                            model.local_stamp(c, Axis::Parameter(j), &gate.nodes, &local);
                        }
                        channel.gamma = Some((j, dv));
                    }
                    model.channels.push(channel);
                }
                _ => {}
            }
        }
        let mut unique = std::collections::BTreeSet::new();
        for (name, nominal) in &model.parameters {
            if !nominal.is_finite() || !unique.insert(name.to_ascii_lowercase()) {
                return Err(error(format!(
                    "invalid or ambiguous noise parameter {name}"
                )));
            }
        }
        let reference = model.reference(c, options)?;
        // A series noise source drives its KVL row, but the load is selected
        // by the physical terminals, in either polarity. Reserve the first
        // matching non-input port even if it is silent.
        let (p, n) = rows(c, output);
        let mut have_load = false;
        for (i, (port, source)) in c.port_noise().enumerate() {
            let pins = match port {
                Some(port) => c
                    .voltage_source_pins(port.row.0)
                    .ok_or_else(|| error("missing RF port voltage branch"))?,
                None => [source.p, source.n],
            };
            let input = port.is_some_and(|port| Some(port.row) == reference.input_port);
            let load = !input && !have_load && (pins == [p, n] || pins == [n, p]);
            have_load |= load;
            if source.density(1.)? == 0. {
                continue;
            }
            model.ports.push(PortNoise {
                label: port.map_or_else(
                    || format!("port[{i}]").into(),
                    |p| Arc::from(p.name.as_str()),
                ),
                source,
                column: port.map(|p| columns[&format!("{}.z0", p.name)]),
                external: input || load,
            });
        }
        Ok((model, reference))
    }

    fn add_thermal(
        &mut self,
        columns: &BTreeMap<String, usize>,
        name: &str,
        c: &Circuit,
        i: usize,
        scale: f64,
    ) -> Result<()> {
        let j = columns
            .get(name)
            .copied()
            .ok_or_else(|| error(format!("missing noise parameter column for {name}")))?;
        // Validate the resistor prefix of noise_at_bias before using its
        // indices for the unsorted powers at every frequency.
        let label = self.labels.get(i).map(AsRef::as_ref);
        if label != Some(name) {
            return Err(error(format!(
                "noise source label mismatch at index {i}: expected {name}, got {label:?}"
            )));
        }
        // KVL voltage noise is proportional to R, KCL current noise to 1/R.
        let nominal = self.parameters[j].1;
        let slope = if nominal == 0. {
            let (row, slope) = c.short_noise_partial(i, scale);
            ThermalSlope::Short(row, slope)
        } else {
            let sign = if c.core.resistor_branches.contains_key(&i) {
                1.
            } else {
                -1.
            };
            ThermalSlope::Relative(sign / nominal)
        };
        self.thermal.push((i, j, slope));
        Ok(())
    }

    fn stamp(&mut self, axis: Axis, rows: Pair, control: Pair, g: f64, c: f64) {
        if (g != 0. || c != 0.) && rows.0 != rows.1 && control.0 != control.1 {
            self.ac.push(Stamp {
                axis,
                rows,
                control,
                g,
                c,
            });
        }
    }

    fn local_stamp(&mut self, c: &Circuit, axis: Axis, pins: &[Node], stamp: &LocalStamp) {
        for (i, &row) in pins.iter().enumerate() {
            if row == GROUND {
                continue;
            }
            let rows = (c.residual_row(row), GROUND);
            if let Axis::Parameter(j) = axis {
                if stamp.f[i] != 0. {
                    self.dc.push((j, rows, -stamp.f[i]));
                }
            }
            for (k, &col) in pins.iter().enumerate() {
                let e = i * pins.len() + k;
                self.stamp(axis, rows, (col, GROUND), stamp.jf[e], stamp.jq[e]);
            }
        }
    }

    fn reference(&self, c: &Circuit, options: NoiseAdjointOptions<'_>) -> Result<Reference> {
        let port = |name: &str| {
            c.core
                .sens_devices
                .ports
                .iter()
                .find(|p| p.name.eq_ignore_ascii_case(name))
        };
        let mut input_port = port(options.source).map(|p| p.row);
        let mut noiseless = false;
        let (r, kelvin, column) = match options.resistance {
            SourceResistance::Fixed(r) => {
                let temperature = if input_port.is_some() {
                    super::RF_T0_K
                } else {
                    c.core.temperature
                };
                (r, temperature, None)
            }
            SourceResistance::Resistor(name) if let Some(port) = port(name) => {
                input_port = Some(port.row);
                let key = format!("{}.z0", port.name);
                let j = self
                    .parameters
                    .iter()
                    .position(|(n, _)| *n == key)
                    .ok_or_else(|| error("missing RF port impedance column"))?;
                (port.z0, super::RF_T0_K, Some(j))
            }
            SourceResistance::Resistor(name) => {
                let &(i, j, _) = self
                    .thermal
                    .iter()
                    .find(|&&(_, j, _)| self.parameters[j].0.eq_ignore_ascii_case(name))
                    .ok_or_else(|| error(format!("unknown noise reference resistor {name}")))?;
                noiseless = c.resistor_noise(i).2 == 0.;
                let temperature = c
                    .core
                    .resistor_temperatures
                    .get(&i)
                    .copied()
                    .unwrap_or(c.core.temperature);
                (c.core.resistors[i].2, temperature, Some(j))
            }
        };
        if !r.is_finite() || r <= 0. {
            return Err(error("source resistance must be positive and finite"));
        }
        // For a Norton drive H = Z_transfer / R_s, so use 4kT/R_s
        // with the unit-current transfer and reverse the reference slope.
        let norton = matches!(c.xf_source(options.source)?, XfSource::Current(_));
        let density = if norton {
            thermal_noise(kelvin, r)
        } else {
            thermal_noise(kelvin, 1.) * r
        };
        if !density.is_finite() || density <= 0. {
            return Err(error("invalid input thermal noise reference"));
        }
        let sign = if norton { -1. } else { 1. };
        Ok(Reference {
            density,
            external: input_port.is_some() || noiseless,
            input_port,
            slope: column.map(|j| (j, sign / self.parameters[j].1)),
        })
    }

    fn source_partials(
        &self,
        hz: f64,
        h: &[Z],
        power: &[(Arc<str>, f64)],
        grad: &mut Gradient,
    ) -> Result<()> {
        for &(i, j, slope) in &self.thermal {
            let name = &self.parameters[j].0;
            let (_, psd) = power
                .get(i)
                .filter(|(label, _)| label.as_ref() == name)
                .ok_or_else(|| error(format!("missing or misplaced noise power for {name}")))?;
            grad.direct[j] += match slope {
                ThermalSlope::Relative(d) => d * psd,
                ThermalSlope::Short(row, d) => h[row.0].power().weighted(d).value(),
            };
        }
        for d in &self.junctions {
            let weight = difference(h, d.rows).norm2();
            if weight == 0. {
                continue;
            }
            if d.current == 0. {
                return Err(error("non-differentiable shot noise at zero diode current"));
            }
            let flicker = if d.kf == 0. {
                0.
            } else {
                d.kf * d.af * detmath::pow(d.current.abs(), d.af - 1.) / hz
            };
            let slope = weight * d.current.signum() * (shot_noise(1.) + flicker);
            inject(&mut grad.bias, d.pins, slope * d.g);
            if let Some(j) = d.is_column {
                grad.direct[j] += slope * (d.current / self.parameters[j].1);
            }
        }
        for m in &self.channels {
            let (dx, dp) = m.mos.noise_partials(&m.x, hz, m.gate.map(|g| &g.oxide))?;
            let weight = difference(h, m.rows).norm2();
            if let Some((j, dv)) = m.gamma {
                grad.direct[j] += weight * dx[1] * dv;
            }
            for (node, v) in m.mos.terminals.into_iter().zip(dx) {
                inject(&mut grad.bias, (node, GROUND), weight * v);
            }
            for (axis, v) in dp {
                let &j = m
                    .columns
                    .get(axis)
                    .ok_or_else(|| error("missing MOS1 noise column"))?;
                grad.direct[j] += weight * v;
            }
        }
        Ok(())
    }

    fn propagate<const N: usize>(
        &self,
        hz: f64,
        h: &[Z],
        ac: &HelixLu,
        dc: Option<&HelixLu>,
        mut rhs: [&mut [f64]; N],
        mut gradients: [&mut Gradient; N],
    ) -> Result<()> {
        ac.solve_many(&mut rhs, &mut vec![[0.; N]; 2 * h.len()]);
        if !rhs.iter().all(|v| v.iter().all(|x| x.is_finite())) {
            return Err(error(format!("non-finite forward noise solve at {hz} Hz")));
        }
        let solutions = rhs.map(|v| complex(v));
        for s in &self.ac {
            let weight = difference(h, s.rows) * Z::new(-s.g, -s.c * hz * TAU);
            for (grad, x) in gradients.iter_mut().zip(&solutions) {
                grad.add(s.axis, (weight * difference(x, s.control)).re);
            }
        }
        if let Some(dc) = dc {
            // J_dcᵀ λ = ∂objective/∂bias. Every column then needs only
            // the local dot product with -∂F/∂p.
            let mut bias = gradients.each_mut().map(|g| g.bias.as_mut_slice());
            dc.solve_many(&mut bias, &mut vec![[0.; N]; h.len()]);
            if !bias.iter().all(|v| v.iter().all(|x| x.is_finite())) {
                return Err(error(format!("non-finite DC noise adjoint at {hz} Hz")));
            }
            for &(j, (p, q), rhs) in &self.dc {
                for grad in &mut gradients {
                    grad.direct[j] += (voltage(&grad.bias, p) - voltage(&grad.bias, q)) * rhs;
                }
            }
        }
        Ok(())
    }

    fn spot(
        &self,
        hz: f64,
        ac: &HelixLu,
        dc: Option<&HelixLu>,
        selector: &[f64],
        drive: Pair,
        reference: Reference,
    ) -> Result<NoiseAdjointPoint> {
        let n = selector.len();
        let mut z = vec![0.; 2 * n];
        z[..n].copy_from_slice(selector);
        ac.solve_transpose(&mut z, &mut vec![0.; 2 * n]);
        if !z.iter().all(|v| v.is_finite()) {
            return Err(error(format!("non-finite noise adjoint at {hz} Hz")));
        }
        let h: Vec<_> = (0..n).map(|i| Z::new(z[i], -z[n + i])).collect();
        let gain = difference(&h, drive);
        if !gain.power().is_positive_finite() {
            return Err(error(format!(
                "zero or non-finite transfer gain at {hz} Hz"
            )));
        }

        let mut w = vec![0.; 2 * n];
        let mut u = vec![0.; 2 * n];
        let mut contributors = Vec::with_capacity(self.sources.len() + self.ports.len());
        let project = |src: &BiasNoise, rhs: &mut [f64]| -> Result<f64> {
            let pair = (src.p, src.n);
            let transfer = difference(&h, pair);
            let density = src.density(hz)?;
            excite(rhs, pair, transfer.conj() * (2. * density));
            Ok(transfer.power().weighted(density).value())
        };
        let mut dut = 0.;
        for (src, label) in self.sources.iter().zip(&self.labels) {
            let power = project(src, &mut w)?;
            dut += power;
            contributors.push((label.clone(), power));
        }
        let gradient = || Gradient {
            direct: vec![0.; self.parameters.len()],
            bias: vec![0.; n],
        };
        let (mut noise, mut log_gain) = (gradient(), gradient());
        self.source_partials(hz, &h, &contributors, &mut noise)?;
        // Keep external noise separate through the adjoints. Subtracting hot
        // terminations from the total could erase a quiet DUT's entire spectrum.
        let mut output_psd = dut;
        let mut external = None;
        for port in &self.ports {
            let (rhs, grad) = if port.external {
                let (v, ports) = external.get_or_insert_with(|| (vec![0.; 2 * n], gradient()));
                (v, ports)
            } else {
                (&mut w, &mut noise)
            };
            let power = project(&port.source, rhs)?;
            if !port.external {
                dut += power;
            }
            output_psd += power;
            contributors.push((port.label.clone(), power));
            if let Some(j) = port.column {
                grad.direct[j] += power / self.parameters[j].1;
            }
        }
        if !dut.is_finite() || (!reference.external && dut <= 0.) {
            return Err(error(format!("undefined noise figure at {hz} Hz")));
        }
        let input_psd = crate::complex::ScaledPower::from(dut).ratio(gain.power());
        // For an external reference, F = 1 + S_dut / (|H|² S_ref).
        // Include the same unity term in the logarithmic derivative, but
        // keep the reported output PSD and its derivatives deck-only.
        let ratio = input_psd / reference.density;
        let (nf_db, norm) = if reference.external {
            let reference_psd = gain.power().weighted(reference.density).value();
            (
                (10. / std::f64::consts::LN_10) * detmath::log1p(ratio),
                dut + reference_psd,
            )
        } else {
            (10. * detmath::log10(ratio), dut)
        };
        excite(&mut u, drive, Z::new(2., 0.) / gain);

        if let Some((v, ports)) = &mut external {
            self.propagate(
                hz,
                &h,
                ac,
                dc,
                [&mut w, &mut u, v],
                [&mut noise, &mut log_gain, ports],
            )?;
        } else {
            self.propagate(
                hz,
                &h,
                ac,
                dc,
                [&mut w, &mut u],
                [&mut noise, &mut log_gain],
            )?;
        }
        if let Some((j, slope)) = reference.slope {
            log_gain.direct[j] += slope;
        }
        let mut d_output_psd = noise.direct;
        let d_nf_db: Vec<_> = d_output_psd
            .iter()
            .zip(log_gain.direct)
            .map(|(&ds, dlog)| (10. / std::f64::consts::LN_10) * (ds / norm - dlog * (dut / norm)))
            .collect();
        if let Some((_, ports)) = external {
            for (d, extra) in d_output_psd.iter_mut().zip(ports.direct) {
                *d += extra;
            }
        }
        if !nf_db.is_finite()
            || !output_psd.is_finite()
            || !d_output_psd.iter().chain(&d_nf_db).all(|v| v.is_finite())
        {
            return Err(error(format!(
                "non-finite noise figure or derivative at {hz} Hz"
            )));
        }
        contributors.sort_by(|a, b| b.1.total_cmp(&a.1));
        Ok(NoiseAdjointPoint {
            frequency_hz: hz,
            output_psd,
            nf_db,
            d_output_psd,
            d_nf_db,
            contributors,
        })
    }
}

impl NoiseQuadrature {
    // Return the area and its partials with respect to the endpoint PSDs.
    fn interval(self, f: f64, g: f64, a: f64, b: f64) -> (f64, f64, f64) {
        match self {
            Self::Trapezoid => ((g - f) * a.midpoint(b), (g - f) * 0.5, (g - f) * 0.5),
            Self::LogTrapezoid => {
                let half = 0.5 * detmath::log(g / f);
                (half * (f * a + g * b), half * f, half * g)
            }
            Self::PowerLaw => {
                let span = detmath::log(g / f);
                let exponent = 1. + detmath::log(b / a) / span;
                let t = exponent * span;
                let area = if a == b {
                    a * (g - f)
                } else if exponent.abs() < 1e-10 {
                    a * f * span
                } else {
                    a * f * detmath::expm1(t) / exponent
                };
                // In log frequency the integrand is exponential. Its
                // normalized first moment is d ln(expm1(t)/t) / dt.
                // Keep both endpoint derivatives at a flat PSD and at 1/f.
                let moment = if t.abs() < 1e-3 {
                    0.5 + t * (1. / 12. - t * t / 720.)
                } else {
                    -1. / detmath::expm1(-t) - 1. / t
                };
                (area, area * (1. - moment) / a, area * moment / b)
            }
        }
    }
}

fn integrate(points: &[NoiseAdjointPoint], rule: NoiseQuadrature) -> Result<(f64, Vec<f64>)> {
    let mut derivatives = vec![0.; points[0].d_output_psd.len()];
    if points
        .iter()
        .all(|p| p.output_psd == 0. && p.d_output_psd.iter().all(|&d| d == 0.))
    {
        return Ok((0., derivatives));
    }
    let mut variance = 0.;
    for w in points.windows(2) {
        let (a, b) = (&w[0], &w[1]);
        let (area, left, right) =
            rule.interval(a.frequency_hz, b.frequency_hz, a.output_psd, b.output_psd);
        variance += area;
        for ((sum, da), db) in derivatives
            .iter_mut()
            .zip(&a.d_output_psd)
            .zip(&b.d_output_psd)
        {
            *sum += left * da + right * db;
        }
    }
    let rms = detmath::sqrt(variance);
    if points.len() > 1 {
        for d in &mut derivatives {
            *d /= 2. * rms;
        }
    }
    if !rms.is_finite() || !derivatives.iter().all(|d| d.is_finite()) {
        return Err(error("non-finite integrated noise or sensitivity"));
    }
    Ok((rms, derivatives))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, Source};

    const N: usize = 21;
    const NAMES: [&str; N] = [
        "rs",
        "rload",
        "rfb",
        "cin",
        "cout",
        "ldeg",
        "m1.w",
        "m1.l",
        "m1.vth0",
        "m1.kp",
        "d1.is",
        "m1.lambda",
        "rdeg",
        "rout",
        "vin.dc",
        "vdd.dc",
        "d1.cjo",
        "d1.vj",
        "d1.m",
        "d1.tt",
        "m1.gamma",
    ];
    const NOMINAL: [f64; N] = [
        100., 1200., 2500., 3e-12, 0.9e-12, 15e-9, 55e-6, 0.5e-6, 0.45, 140e-6, 1e-14, 0.08, 75.,
        220., 0.72, 1.8, 0.25e-12, 1., 0.5, 0.1e-9, 0.2,
    ];
    const GRID: [f64; 6] = [4e7, 8e7, 1.6e8, 2.7e8, 5e8, 9e8];
    const OPTIONS: NoiseAdjointOptions<'_> = NoiseAdjointOptions {
        source: "vin",
        resistance: SourceResistance::Resistor("Rs"),
        quadrature: NoiseQuadrature::PowerLaw,
        workers: 1,
    };
    const BACKEND: Backend = Backend::Sparse;

    // Shunt feedback from the load side of the drain interconnect makes
    // both capacitances visible in the noise figure. The diode conducts
    // at the drain bias and adds diffusion and depletion capacitance.
    fn lna(p: [f64; N]) -> Result<Circuit> {
        let [rs, rl, rf, ci, co, ld, w, l, vt, kp, is, lambda, rd, ro, vin, vdd, cjo, vj, m, tt, gamma] =
            p;
        parse_netlist(&format!(
            "* Common source LNA
Vin input 0 DC {vin} AC 0.7 31
Vdd dd 0 {vdd}
Rs input gate {rs}
Rload dd out {rl}
Rfb out gate {rf}
Rout out drain {ro}
Cin gate 0 {ci}
Cout drain 0 {co}
Ldeg src tail {ld}
Rdeg tail 0 {rd}
M1 drain gate src 0 nch W={w} L={l}
.model nch NMOS(level=1 kp={kp} vto={vt} lambda={lambda} gamma={gamma} cox=3m cgdo=0.5n kf=7e-25 af=1.1 nlev=1)
D1 drain 0 detector
.model detector D(is={is} n=1.3 cjo={cjo} vj={vj} m={m} tt={tt})"
        ))
    }

    struct Measurements {
        rms: [f64; 3],
        spots: Vec<(f64, f64)>,
    }

    // Independent full re-elaboration and DC solve on each side. Only
    // noise_sweep supplies the two port spectra. Integrate their values
    // directly, without calling the derivative quadrature.
    fn oracle(
        c: Circuit,
        options: NoiseAdjointOptions<'_>,
        reference: f64,
    ) -> Result<Measurements> {
        let output = (c.node("out").unwrap(), GROUND);
        let points = c.noise_sweep(&GRID, output, options.source, &BACKEND)?;
        let mut variance = [0.; 3];
        for pair in points.windows(2) {
            let (f, g) = (pair[0].frequency_hz, pair[1].frequency_hz);
            let (a, b) = (pair[0].output_psd, pair[1].output_psd);
            let span = (g / f).ln();
            // The logarithmic mean of f*S integrated over d ln(f).
            let t = (g * b / (f * a)).ln();
            variance[0] += span * (g * b - f * a) / t;
            variance[1] += 0.5 * (g - f) * (a + b);
            variance[2] += 0.5 * span * (f * a + g * b);
        }
        // The fixed reference in the Norton test is external. All other
        // fixtures track the actual source resistor in the deck.
        let source_noise = match options.resistance {
            SourceResistance::Fixed(_) => reference,
            SourceResistance::Resistor(_) => 0.,
        };
        let spots = points
            .iter()
            .map(|pt| {
                (
                    pt.output_psd,
                    10. * ((pt.input_psd + source_noise) / reference).log10(),
                )
            })
            .collect();
        Ok(Measurements {
            rms: variance.map(f64::sqrt),
            spots,
        })
    }

    fn relative(adjoint: f64, expected: f64) -> f64 {
        assert!(expected.is_finite() && expected != 0. && adjoint.is_finite());
        ((adjoint - expected) / expected).abs()
    }

    const FOUR_KT: f64 = 4. * 1.380649e-23 * 300.15;

    fn certify<const P: usize>(
        names: [&str; P],
        values: [f64; P],
        build: impl Fn([f64; P]) -> Result<Circuit>,
        options: NoiseAdjointOptions<'_>,
        reference: impl Fn([f64; P]) -> f64,
        frozen: Option<&NoiseAdjointPoint>,
    ) -> Result<()> {
        let c = build(values)?;
        let output = (c.node("out").unwrap(), GROUND);
        let table = c.noise_adjoint(&GRID, output, options, &BACKEND)?;
        assert_eq!(table.points.len(), GRID.len());
        let measure = |p| oracle(build(p)?, options, reference(p));
        let nominal = measure(values)?;
        let rms = [
            (table.vn_rms, table.d_vn_rms.clone()),
            integrate(&table.points, NoiseQuadrature::Trapezoid)?,
            integrate(&table.points, NoiseQuadrature::LogTrapezoid)?,
        ];
        for ((value, _), expected) in rms.iter().zip(nominal.rms) {
            assert!(relative(*value, expected) < 1e-11);
        }
        for (pt, (psd, nf)) in table.points.iter().zip(nominal.spots) {
            assert!(relative(pt.output_psd, psd) < 1e-11);
            assert!(relative(pt.nf_db, nf) < 1e-11);
        }
        assert_eq!(table.parameters.len(), P, "{:?}", table.parameters);
        let mut worst = 0_f64;
        for (i, name) in names.iter().enumerate() {
            let j = table
                .parameters
                .iter()
                .position(|(key, _)| key == name)
                .unwrap();
            assert!(relative(table.parameters[j].1, values[i]) < 1e-13);
            let compare = |actual, expected| {
                if name.ends_with(".dc") && !c.traits().nonlinear() {
                    assert_eq!((actual, expected), (0., 0.));
                    0.
                } else {
                    relative(actual, expected)
                }
            };
            let mut max_error = [0_f64; 3];
            for step in [2e-5, 1e-5] {
                let (mut lo, mut hi) = (values, values);
                lo[i] *= 1. - step;
                hi[i] *= 1. + step;
                let width = hi[i] - lo[i];
                let (minus, plus) = (measure(lo)?, measure(hi)?);
                for (k, (_, grad)) in rms.iter().enumerate() {
                    let fd = (plus.rms[k] - minus.rms[k]) / width;
                    max_error[0] = max_error[0].max(compare(grad[j], fd));
                }
                for (k, pt) in table.points.iter().enumerate() {
                    let ds = (plus.spots[k].0 - minus.spots[k].0) / width;
                    let dn = (plus.spots[k].1 - minus.spots[k].1) / width;
                    max_error[1] = max_error[1].max(compare(pt.d_output_psd[j], ds));
                    max_error[2] = max_error[2].max(compare(pt.d_nf_db[j], dn));
                    if let Some(frozen) = frozen.filter(|_| {
                        k == 2 && matches!(*name, "vin.dc" | "m1.kp" | "m1.vth0" | "rload")
                    }) {
                        let omitted = relative(frozen.d_nf_db[j], dn);
                        assert!(omitted > 0.5, "{name} frozen NF error {omitted:e}");
                        println!(
                            "{name} h={step:e} NF frozen={omitted:e} coupled={:e}",
                            relative(pt.d_nf_db[j], dn)
                        );
                    }
                }
            }
            println!("{name} max relative errors [RMS, PSD, NF] {max_error:?}");
            worst = max_error.into_iter().fold(worst, f64::max);
        }
        assert!(worst <= 1e-6, "worst error {worst:e}");
        Ok(())
    }

    #[test]
    fn rebiased_lna_two_central_steps_and_frozen_bias_ablation() -> Result<()> {
        let mut c = lna(NOMINAL)?;
        let output = (c.node("out").unwrap(), GROUND);
        let bias = c.operating_point(None, None, &BACKEND)?;
        let (model, reference) = Model::new(&c, &bias, output, OPTIONS)?;
        let selector = c.sens_output(output)?;
        let drive = c.drive_rows("vin")?;
        let frozen =
            Admittance::new(c.ac_jacobians(0., &bias)?)?.sweep(&[GRID[2]], 1, |hz, lu| {
                model.spot(hz, lu, None, &selector, drive, reference)
            })?;
        certify(
            NAMES,
            NOMINAL,
            lna,
            OPTIONS,
            |p| FOUR_KT * p[0],
            frozen.first(),
        )
    }

    #[test]
    fn meyer_triode_charge_tox_and_signed_pmos_threshold_two_steps() -> Result<()> {
        use crate::device::Oxide;

        const TOX: f64 = 10e-9;
        const KP: f64 = 400. * 1e-4 * (3.9 * 8.854214871e-12 / TOX);
        for (kind, sign, derived_kp, nlev) in [("PMOS", -1., false, 0), ("NMOS", 1., true, 2)] {
            let build = |[rs, rl, vin, vdd, w, l, vt, kp, lambda, tox]: [f64; 10]| {
                // Use the parser's KP and Cox defaults. Perturb mobility to
                // move KP at nominal TOX, keeping mobility fixed for d/dTOX.
                let process = if derived_kp {
                    format!("u0={}", 400. * kp / KP)
                } else {
                    format!("kp={kp}")
                };
                let card = parse_netlist(&format!(
                    "M1 out gate 0 0 ch W={w} L={l}
.model ch {kind}(level=1 vto={vt} {process} tox={tox} lambda={lambda} kf=8e-23 af=1.1 nlev={nlev})"
                ))?;
                let mut m = card.mos1_instance("m1").unwrap().clone();
                let mut b = CircuitBuilder::new();
                let [input, gate, dd, out] = ["in", "gate", "dd", "out"].map(|s| b.node(s));
                for (name, pin, v) in [("vin", input, vin), ("vdd", dd, vdd)] {
                    b.named_voltage(name, pin, GROUND, Source::Dc(v), Z::default())?;
                    b.record_sens_source(name, None)?;
                }
                for (name, p, n, r) in [("rs", input, gate, rs), ("rl", dd, out, rl)] {
                    b.resistor(p, n, r);
                    b.record_sens_resistor(name, r, 1.);
                }
                m.terminals = [out, gate, GROUND, GROUND];
                let oxide = Oxide {
                    tox,
                    derived_kp,
                    ..Oxide::default()
                };
                let rates = m.stamp_meyer(&mut b, 27., oxide)?;
                b.named_mos1_at("m1", m, 27., Some(rates), 0, [0; 2]);
                b.build()
            };
            let values = [
                1100.,
                720.,
                sign * 1.1,
                sign * 0.75,
                40e-6,
                1.5e-6,
                sign * 0.44,
                KP,
                0.08,
                TOX,
            ];
            // In triode both gate fractions vary with the DC terminal voltages.
            let c = build(values)?;
            let x = c.dc(0., &BACKEND)?;
            let vd = sign * x[c.node("out").unwrap().0];
            assert!(vd > 0. && vd < sign * (values[2] - values[6]));
            certify(
                [
                    "rs",
                    "rl",
                    "vin.dc",
                    "vdd.dc",
                    "m1.w",
                    "m1.l",
                    "m1.vth0",
                    "m1.kp",
                    "m1.lambda",
                    "m1.tox",
                ],
                values,
                build,
                OPTIONS,
                |p| FOUR_KT * p[0],
                None,
            )?;
        }
        Ok(())
    }

    #[test]
    fn nonlinear_norton_diode_series_flicker_and_controlled_gains_two_steps() -> Result<()> {
        // The diode sees both gains and the DC drive. A nonunit AF makes
        // its flicker slope distinct from the shot-noise slope.
        let build = |[rs, i, e, g, rl, r, is, cjo, vj, m, tt]: [f64; 11]| {
            parse_netlist(&format!(
                "Iin 0 in DC {i} AC 2m
Rs in 0 {rs}
E1 boost 0 in 0 {e}
G1 0 out in 0 {g}
Rl boost out {rl}
D1 out 0 det area=2
.model det D(is={is} n=1.3 rs={r} cjo={cjo} vj={vj} m={m} tt={tt} kf=2e-10 af=1.35)"
            ))
        };
        for resistance in [
            SourceResistance::Fixed(350.),
            SourceResistance::Resistor("Rs"),
        ] {
            certify(
                [
                    "rs", "iin.dc", "e1", "g1", "rl", "d1.rs", "d1.is", "d1.cjo", "d1.vj", "d1.m",
                    "d1.tt",
                ],
                [
                    400., 1.4e-3, 1.5, 1.3e-3, 200., 75., 5e-14, 0.4e-12, 1., 0.5, 0.1e-9,
                ],
                build,
                NoiseAdjointOptions {
                    source: "iin",
                    resistance,
                    ..OPTIONS
                },
                |p| {
                    FOUR_KT
                        / match resistance {
                            SourceResistance::Fixed(r) => r,
                            SourceResistance::Resistor(_) => p[0],
                        }
                },
                None,
            )?;
        }
        Ok(())
    }

    #[test]
    fn kvl_resistors_have_positive_voltage_noise_slope_two_steps() -> Result<()> {
        certify(
            ["rs", "rl", "vin.dc"],
            [6e-7, 4e-7, 0.8],
            |[rs, rl, v]| {
                let c = parse_netlist(&format!("Vin in 0 {v}\nRs in out {rs}\nRl out 0 {rl}"))?;
                assert_eq!(c.core.resistor_branches.len(), 2);
                Ok(c)
            },
            OPTIONS,
            |p| FOUR_KT * p[0],
            None,
        )
    }

    #[test]
    fn coupled_windings_and_current_controlled_gains_two_steps() -> Result<()> {
        certify(
            ["rs", "rl", "rp", "l1", "l2", "k1", "f1", "h1"],
            [110., 95., 145., 100e-9, 130e-9, 0.4, 0.25, 30.],
            |[rs, rl, rp, l1, l2, k, f, h]| {
                let mut b = CircuitBuilder::new();
                let [input, a, p, s, out] = ["in", "a", "p", "s", "out"].map(|name| b.node(name));
                let drive = b.named_voltage("vin", input, GROUND, Source::Dc(0.), Z::default())?;
                for (name, x, y, r) in [
                    ("rs", input, a, rs),
                    ("rl", out, GROUND, rl),
                    ("rp", p, GROUND, rp),
                ] {
                    b.resistor(x, y, r);
                    b.record_sens_resistor(name, r, 1.);
                }
                let primary = b.named_inductor("l1", a, p, l1)?;
                b.record_sens_primitive("l1", 'l', None);
                let secondary = b.named_inductor("l2", out, s, l2)?;
                b.record_sens_primitive("l2", 'l', None);
                b.mutual_inductance("k1", (primary, secondary), (l1, l2), k);
                b.vccs(out, GROUND, drive, GROUND, f);
                b.record_sens_gain("f1", (out, GROUND), (drive, GROUND), f, false)?;
                let row = b.vcvs(s, GROUND, drive, GROUND, h);
                b.record_sens_gain("h1", (row, GROUND), (drive, GROUND), h, true)?;
                b.build()
            },
            OPTIONS,
            |p| FOUR_KT * p[0],
            None,
        )
    }

    #[test]
    fn missing_thermal_columns_and_permuted_labels_return_errors() -> Result<()> {
        let c = parse_netlist("Rs in out 50\nRl out 0 2")?;
        let mut model = Model {
            labels: vec!["d1.rs".into(), "rs".into()],
            parameters: vec![("rs".into(), 50.), ("d1.rs".into(), 2.)],
            ..Model::default()
        };
        let columns = BTreeMap::from([("rs".into(), 0), ("d1.rs".into(), 1)]);
        for (i, name) in ["rs", "d1.rs"].into_iter().enumerate() {
            let err = model
                .add_thermal(&BTreeMap::new(), name, &c, i, 1.)
                .unwrap_err();
            assert!(
                err.to_string().contains("missing noise parameter column"),
                "{err}"
            );
            for index in [i, 2] {
                let err = model
                    .add_thermal(&columns, name, &c, index, 1.)
                    .unwrap_err();
                assert!(err.to_string().contains("label mismatch"), "{err}");
            }
        }
        assert!(model.thermal.is_empty());
        model.labels.swap(0, 1);
        model.add_thermal(&columns, "rs", &c, 0, 1.)?;
        let reversed = [("d1.rs".into(), 1.), ("rs".into(), 2.)];
        let mut grad = Gradient {
            direct: vec![0.; 2],
            bias: vec![],
        };
        let err = model
            .source_partials(GRID[0], &[], &reversed, &mut grad)
            .unwrap_err();
        assert!(err.to_string().contains("misplaced noise power"), "{err}");
        Ok(())
    }

    fn assert_same_bits(lhs: &[f64], rhs: &[f64]) {
        assert_eq!(lhs.len(), rhs.len());
        for (a, b) in lhs.iter().zip(rhs) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }

    #[test]
    fn d1_noise_rankings_and_gradients() -> Result<()> {
        let c = lna(NOMINAL)?;
        let output = (c.node("out").unwrap(), GROUND);
        let grid: Vec<_> = (0..41).map(|k| 10_f64.powf(5. + 0.1 * k as f64)).collect();
        let solve = |workers| {
            c.noise_adjoint(
                &grid,
                output,
                NoiseAdjointOptions { workers, ..OPTIONS },
                &BACKEND,
            )
        };
        let one = solve(1)?;
        let four = solve(4)?;
        let expected = c.ranked_noise_sweep(&grid, output, "vin", usize::MAX, 1, &BACKEND)?;
        assert_eq!(one.parameters, four.parameters);
        assert_eq!(one.vn_rms.to_bits(), four.vn_rms.to_bits());
        assert_same_bits(&one.d_vn_rms, &four.d_vn_rms);
        assert_eq!(one.points.len(), grid.len());
        assert_eq!(four.points.len(), grid.len());
        for ((a, b), reference) in one.points.iter().zip(&four.points).zip(expected) {
            assert_eq!(a.frequency_hz.to_bits(), b.frequency_hz.to_bits());
            assert_eq!(a.output_psd.to_bits(), b.output_psd.to_bits());
            assert_eq!(a.nf_db.to_bits(), b.nf_db.to_bits());
            assert_same_bits(&a.d_output_psd, &b.d_output_psd);
            assert_same_bits(&a.d_nf_db, &b.d_nf_db);
            assert_eq!(a.contributors.len(), reference.contributors.len());
            assert_eq!(a.contributors.len(), b.contributors.len());
            for (((name, x), (label, y)), (source, psd)) in a
                .contributors
                .iter()
                .zip(&b.contributors)
                .zip(reference.contributors)
            {
                assert_eq!(name, label);
                assert_eq!(name, &source);
                assert_eq!(x.to_bits(), y.to_bits());
                assert!(relative(*x, psd) < 1e-10);
            }
        }
        Ok(())
    }

    #[test]
    fn norton_input_excludes_only_one_load_even_when_silent_or_reversed() -> Result<()> {
        for kelvin in [0., 290.] {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.named_current("iin", GROUND, out, Source::Dc(0.), Z::new(1., 0.))?;
            b.record_sens_source("iin", None)?;
            b.resistor(out, GROUND, 50.);
            b.record_sens_resistor("rs", 50., 1.);
            b.rf_port_at(GROUND, out, 50., 0., kelvin)?;
            b.rf_port_at(out, GROUND, 50., 0., 300.15)?;
            let c = b.build()?;
            let options = NoiseAdjointOptions {
                source: "iin",
                resistance: SourceResistance::Fixed(50.),
                ..OPTIONS
            };
            let result = c.noise_adjoint(&[1e6], (out, GROUND), options, &BACKEND)?;
            let point = &result.points[0];
            // Rs and the second parallel termination contribute equal currents.
            assert!(relative(point.nf_db, 10. * 2_f64.log10()) < 1e-13);
            let j = result
                .parameters
                .iter()
                .position(|(n, _)| n == "rs")
                .unwrap();
            assert!(relative(point.d_nf_db[j], -0.1 / std::f64::consts::LN_10) < 1e-13);
            assert!(point
                .contributors
                .iter()
                .any(|(name, _)| &**name == "port[1]"));
        }
        Ok(())
    }

    #[test]
    fn thermal_reference_and_flat_or_inverse_frequency_integrals() -> Result<()> {
        // Thevenin and Norton equivalents have the same noise factor
        // 1 + Rs/Rl. Equal contributions must keep their original order.
        for (drive, source) in [
            ("Vin in 0 0\nRs in out 50", "vin"),
            ("Iin 0 out 0\nRs out 0 50", "iin"),
        ] {
            let c = parse_netlist(&format!("{drive}\nRl out 0 50"))?;
            let output = (c.node("out").unwrap(), GROUND);
            let options = NoiseAdjointOptions { source, ..OPTIONS };
            let table = c.noise_adjoint(&[1., 101.], output, options, &BACKEND)?;
            let single = c.noise_adjoint(
                &[1.],
                output,
                NoiseAdjointOptions {
                    resistance: SourceResistance::Fixed(50.),
                    ..options
                },
                &BACKEND,
            )?;
            assert_eq!(single.vn_rms, 0.);
            assert_eq!(single.d_vn_rms, vec![0.; table.parameters.len()]);
            assert_eq!(single.points[0].nf_db, table.points[0].nf_db);
            let four_kt = 4. * 1.380649e-23 * 300.15;
            let pt = &table.points[0];
            assert!(relative(table.vn_rms, (four_kt * 25. * 100_f64).sqrt()) < 1e-12);
            assert!(relative(pt.nf_db, 10. * 2_f64.log10()) < 1e-12);
            for (k, (name, sign)) in [("rl", -1.), ("rs", 1.)].into_iter().enumerate() {
                assert_eq!(&*pt.contributors[k].0, name);
                let i = table
                    .parameters
                    .iter()
                    .position(|(key, _)| key == name)
                    .unwrap();
                assert!(relative(pt.d_output_psd[i], four_kt / 4.) < 1e-12);
                assert!(relative(pt.d_nf_db[i], sign * 0.1 / std::f64::consts::LN_10) < 1e-12);
                assert!(relative(table.d_vn_rms[i], table.vn_rms / 200.) < 1e-12);
            }
        }
        let (area, a, b) = NoiseQuadrature::PowerLaw.interval(1., 8., 1., 0.125);
        assert!(relative(area, 8_f64.ln()) < 1e-14);
        assert!(relative(a, area / 2.) < 1e-14);
        assert!(relative(b, 4. * area) < 1e-14);
        Ok(())
    }

    #[test]
    fn invalid_inputs_and_unsupported_noise_fail_closed() -> Result<()> {
        let c = parse_netlist("Vin in 0 0\nRs in out 50\nRl out 0 1k\nRiso iso 0 1k")?;
        let output = (c.node("out").unwrap(), GROUND);
        for grid in [
            &[][..],
            &[0.],
            &[-1.],
            &[1., f64::NAN],
            &[f64::INFINITY],
            &[1., 1.],
            &[2., 1.],
        ] {
            assert!(c.noise_adjoint(grid, output, OPTIONS, &BACKEND).is_err());
        }
        for r in [0., -50., f64::NAN, f64::INFINITY] {
            let options = NoiseAdjointOptions {
                resistance: SourceResistance::Fixed(r),
                ..OPTIONS
            };
            let err = c
                .noise_adjoint(&GRID, output, options, &BACKEND)
                .unwrap_err();
            assert!(err.to_string().contains("source resistance"), "{err}");
        }
        let null = (c.node("iso").unwrap(), GROUND);
        let err = c.noise_adjoint(&GRID, null, OPTIONS, &BACKEND).unwrap_err();
        assert!(err.to_string().contains("transfer gain"), "{err}");
        let switched = parse_netlist("Vin in 0 1\nRs in out 50\nS1 out 0 in 0 2 1meg 0.5 0")?;
        let output = (switched.node("out").unwrap(), GROUND);
        let err = switched
            .noise_adjoint(&GRID, output, OPTIONS, &BACKEND)
            .unwrap_err();
        assert!(err.to_string().contains("unsupported"), "{err}");
        Ok(())
    }
}
