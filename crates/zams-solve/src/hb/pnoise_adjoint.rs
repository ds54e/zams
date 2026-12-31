//! Scalar RF adjoints in the real Fourier metric (DC once, positive bands twice).
//!
//! A driven readout seeds one real transpose solve, including both terms of a
//! ratio. For a free-running circuit we differentiate the normalized timing
//! adjoint itself. All device derivatives below are local analytic stamps.
use super::*;
use crate::circuit::sens::{difference, diode_partials, Device};
use crate::device::{junction_curvature, shot_noise};
use crate::linear::LinearLu;
use crate::{voltage, LocalStamp, Node};
use std::collections::BTreeMap;
use std::f64::consts::{LN_10, PI};

type Pair = (Node, Node);

/// Absolute derivative of a driven scalar per unit of the named parameter.
#[derive(Clone, Debug)]
pub struct HbRfGradient {
    pub name: String,
    pub nominal: f64,
    pub derivative: f64,
}

/// All parameter columns from one real transpose solve.
#[derive(Clone, Debug)]
pub struct HbRfAdjoint {
    pub value: f64,
    pub gradients: Vec<HbRfGradient>,
}

/// Derivatives at fixed offset in Hz, per unit of the named parameter.
#[derive(Clone, Debug)]
pub struct HbPnoiseGradient {
    pub name: String,
    pub nominal: f64,
    pub df0_dp: f64,
    pub dc_dp: f64,
    pub dl_dbc_per_hz_dp: f64,
}

/// White timing diffusion and the single-sideband Lorentzian, in the same
/// convention as [Circuit::hb_auto_pnoise].
#[derive(Clone, Debug)]
pub struct HbPnoiseAdjoint {
    pub frequency_hz: f64,
    pub c: f64,
    pub offset_hz: f64,
    pub l_dbc_per_hz: f64,
    /// Decreasing |p dL/dp| (equal fractional changes), ties by name.
    pub gradients: Vec<HbPnoiseGradient>,
    /// Independent generators ranked by contribution to c, in seconds.
    pub contributors: Vec<(String, f64)>,
}

fn finite(value: f64) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(error("non-finite HB adjoint value or derivative"))
    }
}

fn inner(a: Z, b: Z) -> f64 {
    a.re * b.re + a.im * b.im
}

fn delta(x: &[f64], (p, n): Pair) -> f64 {
    voltage(x, p) - voltage(x, n)
}

fn add(x: &mut [f64], (p, n): Pair, value: f64) {
    if p != GROUND {
        x[p.0] += value;
    }
    if n != GROUND {
        x[n.0] -= value;
    }
}

impl Circuit {
    fn adjoint_order(&self, orbit: &HarmonicBalance) -> Result<usize> {
        let k = orbit.harmonics.len().saturating_sub(1);
        let dim = self.core.init.len();
        if !(1..=MAX_HARMONICS).contains(&k)
            || dim == 0
            || !(orbit.frequency_hz > 0. && (TAU * orbit.frequency_hz * k as f64).is_finite())
            || orbit
                .harmonics
                .iter()
                .any(|b| b.len() != dim || b.iter().any(|z| !z.is_finite()))
            || orbit.harmonics[0].iter().any(|z| z.im != 0.)
        {
            return Err(error("invalid HB adjoint orbit"));
        }
        self.check_full_sensitivity()?;
        if self.traits().osdi {
            return Err(error(
                "analytic HB gradients require built-in parameter derivatives",
            ));
        }
        Ok(k)
    }

    // Public Fourier coefficients may have been edited. Rebuild the physical
    // drives and verify the orbit without running DC or a second nonlinear HB.
    fn verify_driven_adjoint(&self, orbit: &HarmonicBalance, k: usize) -> Result<()> {
        let f = orbit.frequency_hz;
        let n = driven_grid(self.needs_fine_hb_grid(), f, k, 1)?;
        let (bias, [drive]) = self.hb_drives([f], [k])?;
        let mut local = self.hb_biased_worker(bias)?;
        let dc_drive = local.take_hb_dc_drive();
        local.hb_instantaneous();
        let dc: Vec<_> = orbit.harmonics[0].iter().map(|z| z.re).collect();
        let driven = DrivenSystem {
            // Only bias-independent rows use this stamp in verify().
            jacobian: local.transient_jacobians(0., &dc)?,
            devices: HbDevices::new(&local),
            system: System {
                n,
                drive_bin: 1,
                load: None,
                omega: TAU * f,
                workers: local.into_phase_workers(n)?,
                dc_drive,
                drive,
                waves: (0..=k)
                    .map(|h| self.hb_wave_terms(f * h as f64))
                    .collect::<Result<_>>()?,
            },
        };
        driven.verify(&orbit.harmonics)?;
        stability::driven(self, orbit, &driven.system.workers[0])
    }

    /// Mean power in watts dissipated in a named resistor at harmonic h > 0.
    /// The load's own column includes the explicit derivative of 2 |Vh|² / R.
    pub fn hb_harmonic_power_adjoint(
        &self,
        orbit: &HarmonicBalance,
        harmonic: usize,
        load: &str,
    ) -> Result<HbRfAdjoint> {
        let k = self.adjoint_order(orbit)?;
        let mut loads = self.core.sens_devices.iter().filter_map(|(name, d)| {
            let Device::Resistor(i, nominal, _) = *d else {
                return None;
            };
            name.eq_ignore_ascii_case(load)
                .then_some((name, i, nominal))
        });
        let (name, i, nominal) = loads
            .next()
            .ok_or_else(|| error(format!("unknown HB power load {load}")))?;
        if loads.next().is_some() {
            return Err(error(format!("ambiguous HB power load {load}")));
        }
        let (p, n, r) = self.core.resistors[i];
        if !(1..=k).contains(&harmonic) || p == n || r <= 0. || !r.is_finite() {
            return Err(error(
                "HB power requires a retained AC harmonic and a positive load",
            ));
        }
        let v = difference(&orbit.harmonics[harmonic], (p, n));
        let power = finite(2. * v.norm2() / r)?;
        let mut rhs = vec![vec![Z::default(); self.core.init.len()]; k + 1];
        for (z, a) in rhs[harmonic].iter_mut().zip(self.sens_output((p, n))?) {
            *z = v * (2. * a / r);
        }
        self.rf_adjoint(orbit, rhs, power, Some((name, -power / nominal)))
    }

    /// Conversion gain in dB between two retained tones, with equal reference
    /// impedances. Each tone is a differential voltage and a harmonic index.
    /// Both voltages can move with the operating point or the source levels.
    pub fn hb_conversion_gain_adjoint(
        &self,
        orbit: &HarmonicBalance,
        output: (Pair, usize),
        input: (Pair, usize),
    ) -> Result<HbRfAdjoint> {
        let k = self.adjoint_order(orbit)?;
        let mut rhs = vec![vec![Z::default(); self.core.init.len()]; k + 1];
        let mut value = 0.;
        for (((p, n), h), sign) in [(output, 1.), (input, -1.)] {
            if !(1..=k).contains(&h) || p == n {
                return Err(error("invalid HB conversion tone"));
            }
            let selector = self.sens_output((p, n))?;
            let v = difference(&orbit.harmonics[h], (p, n));
            let amplitude = v.abs();
            if !amplitude.is_normal() {
                return Err(error("undefined HB gain at a zero or non-finite tone"));
            }
            value += sign * 20. * amplitude.log10();
            // The factor 1/2 converts a packed gradient to the waveform metric.
            let weight = v * (1. / amplitude) * (sign * 10. / LN_10 / amplitude);
            for (z, a) in rhs[h].iter_mut().zip(selector) {
                *z += weight * a;
            }
        }
        self.rf_adjoint(orbit, rhs, finite(value)?, None)
    }

    /// Third-harmonic distortion in dBc, 20 log10(|V3| / |V1|).
    pub fn hb_hd3_adjoint(&self, orbit: &HarmonicBalance, output: Pair) -> Result<HbRfAdjoint> {
        self.hb_conversion_gain_adjoint(orbit, (output, 3), (output, 1))
    }

    fn rf_adjoint(
        &self,
        orbit: &HarmonicBalance,
        rhs: Spectrum,
        value: f64,
        direct: Option<(&str, f64)>,
    ) -> Result<HbRfAdjoint> {
        let k = rhs.len() - 1;
        self.verify_driven_adjoint(orbit, k)?;
        let tangent = tangent::Tangent::new(self, orbit)?;
        let (n, count, shift) = tangent.verification_grid();
        let lambda = tangent.solve_adjoint(rhs)?;
        drop(tangent);
        let project = |n, shift| {
            let grid = Grid::new(orbit, &lambda, n, shift);
            self.rf_columns(orbit, &lambda, &grid, None)
        };
        let mut columns = project(n, 0.)?;
        columns.verify(&project(count, shift)?)?;
        if let Some((name, partial)) = direct {
            columns.get_mut(name)?.sum[0] += partial;
        }
        let gradients = columns
            .rows
            .into_iter()
            .map(|col| {
                Ok(HbRfGradient {
                    name: col.name,
                    nominal: col.nominal,
                    derivative: finite(col.sum[0])?,
                })
            })
            .collect::<Result<_>>()?;
        Ok(HbRfAdjoint { value, gradients })
    }
}

// Two reductions per parameter. The first is dJ (driven) or d log(f0)
// (autonomous). The second is d log(c). Track the magnitudes before
// cancellation to check the projections on an independent phase grid.
struct Column {
    name: String,
    nominal: f64,
    sum: [f64; 2],
    magnitude: [f64; 2],
}

impl Column {
    fn accumulate(&mut self, terms: [f64; 2]) {
        for (i, term) in terms.into_iter().enumerate() {
            self.sum[i] += term;
            self.magnitude[i] += term.abs();
        }
    }
}

#[derive(Default)]
struct Columns {
    rows: Vec<Column>,
    index: BTreeMap<String, usize>,
}

impl Columns {
    fn push(&mut self, name: String, nominal: f64) -> Result<&mut Column> {
        if self.index.insert(name.clone(), self.rows.len()).is_some() {
            return Err(error(format!("ambiguous HB parameter {name}")));
        }
        self.rows.push(Column {
            name,
            nominal: finite(nominal)?,
            sum: [0.; 2],
            magnitude: [0.; 2],
        });
        Ok(self.rows.last_mut().unwrap())
    }

    fn get_mut(&mut self, name: &str) -> Result<&mut Column> {
        let j = self
            .index
            .get(name)
            .ok_or_else(|| error(format!("missing HB parameter {name}")))?;
        Ok(&mut self.rows[*j])
    }

    fn verify(&self, check: &Self) -> Result<()> {
        if self.rows.is_empty() || self.rows.len() != check.rows.len() {
            return Err(error("missing HB sensitivity parameters"));
        }
        for (a, b) in self.rows.iter().zip(&check.rows) {
            for j in 0..2 {
                let scale = finite(a.magnitude[j] + b.magnitude[j])?;
                if a.name != b.name
                    || (a.sum[j] - b.sum[j]).abs() > 1e-8 * b.sum[j].abs() + 1e-12 * scale
                {
                    return Err(error(format!(
                        "unresolved HB parameter projection for {}",
                        a.name
                    )));
                }
            }
        }
        Ok(())
    }
}

type Samples = Vec<Vec<f64>>;

struct Grid {
    x: Samples,
    w: Samples,
    rate: Samples,
}

impl Grid {
    fn new(orbit: &HarmonicBalance, w: &Spectrum, n: usize, shift: f64) -> Self {
        let sample = |s: &Spectrum| synthesize(&shifted_harmonics(s, shift), n);
        Self {
            x: sample(&orbit.harmonics),
            w: sample(w),
            rate: sample(&time_derivative(w, TAU * orbit.frequency_hz)),
        }
    }
}

struct NoiseWeights {
    direction: Spectrum,
    y: Samples,
    eta: f64,
    t: Spectrum,
    dual: Samples,
    rate: Samples,
    c: f64,
    signs: Vec<Vec<f64>>,
}

struct Projection<'a> {
    grid: &'a Grid,
    noise: Option<&'a NoiseWeights>,
}

impl Projection<'_> {
    fn direction(&self, i: usize, nodes: Pair) -> f64 {
        self.noise.map_or(0., |a| delta(&a.y[i], nodes))
    }

    // Periodic integration by parts puts the time derivative on the
    // residual-row weight. df and dq are the parameter's F and Q stamps,
    // dg and dc their voltage derivatives applied to the direction y.
    fn stamp(&self, col: &mut Column, i: usize, rows: Pair, [df, dq, dg, dc]: [f64; 4]) {
        let w = delta(&self.grid.w[i], rows);
        let rate = delta(&self.grid.rate[i], rows);
        let noise = self.noise.map_or(0., |a| {
            -delta(&a.dual[i], rows) * df + delta(&a.rate[i], rows) * dq - w * dg
                + rate * (dc + a.eta * dq)
        });
        col.accumulate([rate * dq - w * df, noise]);
    }

    fn local(&self, c: &Circuit, col: &mut Column, i: usize, nodes: &[Node], stamp: &LocalStamp) {
        for (r, &node) in nodes.iter().enumerate() {
            let (mut dg, mut dc) = (0., 0.);
            if let Some(a) = self.noise {
                for (j, &control) in nodes.iter().enumerate() {
                    let y = voltage(&a.y[i], control);
                    dg += stamp.jf[r * nodes.len() + j] * y;
                    dc += stamp.jq[r * nodes.len() + j] * y;
                }
            }
            self.stamp(
                col,
                i,
                (c.residual_row(node), GROUND),
                [stamp.f[r], stamp.q[r], dg, dc],
            );
        }
    }

    fn density(&self, col: &mut Column, i: usize, rows: Pair, ds: f64) {
        if let Some(a) = self.noise {
            col.accumulate([0., 0.5 * delta(&self.grid.w[i], rows).powi(2) * ds / a.c]);
        }
    }
}

impl Circuit {
    fn rf_rows(&self, (p, n): Pair) -> Pair {
        (self.residual_row(p), self.residual_row(n))
    }

    fn diode_columns(
        &self,
        cols: &mut Columns,
        projection: &Projection<'_>,
        name: &str,
        index: usize,
        cap: crate::DiodeCapacitance,
    ) -> Result<()> {
        let grid = projection.grid;
        let noise = projection.noise;
        let d = &self.core.diodes[index];
        let pins = (d.p, d.n);
        let rows = self.rf_rows(pins);
        if noise.is_some() && d.breakdown.is_some() {
            return Err(error("missing avalanche mixed parameter derivatives"));
        }
        let start = cols.rows.len();
        for (axis, nominal, _) in diode_partials(d, 0., cap) {
            cols.push(format!("{name}.{axis}"), nominal)?;
        }
        for (i, x) in grid.x.iter().enumerate() {
            let v = delta(x, pins);
            let u = projection.direction(i, pins);
            let (_, _, g) = d.tangent(v);
            let z = if d.level_one && v < -3. * d.vt {
                -4.
            } else {
                v / d.vt
            };
            let depletion = cap.nominal_partials(v, d.cap_scale.as_deref());
            for (j, (axis, nominal, p)) in diode_partials(d, v, cap).enumerate() {
                let col = &mut cols.rows[start + j];
                let dg = match axis {
                    "is" => g / nominal,
                    "vt" => -g * (1. + z + d.log_is_scale) / nominal,
                    _ => 0.,
                };
                let dc = if j < 2 {
                    cap.tt * dg
                } else {
                    d.area * depletion.as_ref().unwrap()[j - 2].3
                };
                projection.stamp(col, i, rows, [-p.rhs, p.q, dg * u, dc * u]);
                if let Some(a) = noise {
                    let ds = -shot_noise(1.) * a.signs[index][i] * p.rhs;
                    projection.density(col, i, rows, ds);
                }
            }
        }
        Ok(())
    }

    fn mos_columns(
        &self,
        cols: &mut Columns,
        projection: &Projection<'_>,
        name: &str,
        mos: &crate::Mos1,
        gate: Option<&crate::device::MeyerGate>,
    ) -> Result<()> {
        let grid = projection.grid;
        let noise = projection.noise;
        let geometry = mos.geometry_partials();
        let sign = if mos.kind == crate::MosType::Nmos {
            1.
        } else {
            -1.
        };
        let process = [
            ("vth0", sign * mos.vth),
            ("kp", mos.kp),
            ("lambda", mos.lambda),
        ];
        let first = cols.rows.len();
        for (axis, nominal, _) in &geometry {
            cols.push(format!("{name}.{axis}"), *nominal)?;
        }
        for (axis, nominal) in process {
            cols.push(format!("{name}.{axis}"), nominal)?;
        }
        let tox = cols.rows.len();
        if let Some(gate) = gate {
            cols.push(format!("{name}.tox"), gate.oxide.tox)?;
        }
        let mut stamp = LocalStamp::default();
        let mut local = Vec::new();
        let mut q = LocalStamp::default();
        let mut intrinsic = mos.clone();
        intrinsic.cgbo = 0.;
        intrinsic.cgdo = 0.;
        intrinsic.cgso = 0.;
        // HB always uses conservative transient charge.
        intrinsic.xqc = 0.4;
        for (i, x) in grid.x.iter().enumerate() {
            let bias = mos.terminals.map(|node| voltage(x, node));
            let mut evaluate = |m: &crate::Mos1, s: &mut LocalStamp| {
                crate::circuit::evaluate(m, 0., x, crate::circuit::EvalMode::SAMPLE, &mut local, s);
            };
            for (j, (axis, _, partial)) in geometry.iter().enumerate() {
                let col = &mut cols.rows[first + j];
                evaluate(partial, &mut stamp);
                projection.local(self, col, i, &mos.terminals, &stamp);
                if let Some(gate) = gate {
                    gate.partial(axis, x, &mut stamp);
                    projection.local(self, col, i, &gate.nodes, &stamp);
                }
            }

            evaluate(&intrinsic, &mut q);
            for (j, (axis, _)) in process.iter().enumerate() {
                let col = &mut cols.rows[first + geometry.len() + j];
                intrinsic.process_stamp(&bias, axis, &mut stamp);
                if *axis == "vth0" {
                    // Signed VTO is the negative of a gate shift on
                    // intrinsic charge. Overlap is independent of VTO.
                    for r in 0..4 {
                        stamp.q[r] = -q.jq[4 * r + 1];
                    }
                    if let Some(gate) = gate {
                        gate.partial("vto", x, &mut q);
                        projection.local(self, col, i, &gate.nodes, &q);
                    }
                }
                projection.local(self, col, i, &mos.terminals, &stamp);
            }
            if let Some(gate) = gate {
                gate.partial("tox", x, &mut stamp);
                projection.local(self, &mut cols.rows[tox], i, &gate.nodes, &stamp);
            }
            if noise.is_some() {
                let rows = self.rf_rows((mos.terminals[0], mos.terminals[2]));
                let oxide = gate.map(|g| &g.oxide);
                for (axis, ds) in mos.noise_partials(&bias, 1., oxide)?.1 {
                    projection.density(cols.get_mut(&format!("{name}.{axis}"))?, i, rows, ds);
                }
            }
        }
        Ok(())
    }

    fn rf_columns(
        &self,
        orbit: &HarmonicBalance,
        w: &Spectrum,
        grid: &Grid,
        noise: Option<&NoiseWeights>,
    ) -> Result<Columns> {
        let mut cols = Columns::default();
        let projection = Projection { grid, noise };
        let devices = &self.core.sens_devices;
        // Handle sources separately in Fourier space, including builder-named
        // sources and the change from declared levels to total stamped drive.
        let linear = self.hb_linear_partials(
            devices
                .iter()
                .filter(|(_, d)| !matches!(d, Device::Source { .. })),
        )?;
        for (name, value) in linear.labels {
            cols.push(name, value)?;
        }
        for (name, d) in devices {
            match d {
                Device::Resistor(j, ..) | Device::DiodeSeries(j, _) if noise.is_some() => {
                    let (p, n, density) = self.resistor_noise(*j);
                    let col = cols.get_mut(name)?;
                    // KVL voltage PSD grows with R, KCL current PSD falls with R.
                    let sign = if self.core.resistor_branches.contains_key(j) {
                        1.
                    } else {
                        -1.
                    };
                    let ds = sign * density / col.nominal;
                    for i in 0..grid.x.len() {
                        projection.density(col, i, self.rf_rows((p, n)), ds);
                    }
                }
                Device::Diode { index, cap } => {
                    self.diode_columns(&mut cols, &projection, name, *index, *cap)?
                }
                Device::Mos1(mos, gate, _) => {
                    self.mos_columns(&mut cols, &projection, name, mos, gate.as_deref())?
                }
                _ => {}
            }
        }
        for col in &mut cols.rows {
            for v in col.sum.iter_mut().chain(&mut col.magnitude) {
                *v /= grid.x.len() as f64;
            }
        }
        // A small AC perturbation can be below an ulp of the DC bias.
        // Contract linear stamps directly in Fourier space, keeping the
        // physical charge frequency and both signs of each AC bin.
        let omega = TAU * orbit.frequency_hz;
        for s in linear.stamps {
            let col = &mut cols.rows[s.param];
            for (h, band) in orbit.harmonics.iter().enumerate() {
                let x = difference(band, s.control);
                let jw_c = Z::new(0., omega * h as f64 * s.c);
                let gain = Z::new(s.g, jw_c.im);
                let mut hp = gain * x;
                if h == 0 {
                    hp.re -= s.dc_rhs();
                }
                let v = difference(&w[h], s.rows);
                let noise_term = noise.map_or(0., |a| {
                    let y = difference(&a.direction[h], s.control);
                    let mixed = gain * y + jw_c * x * a.eta;
                    -inner(difference(&a.t[h], s.rows), hp) - inner(v, mixed)
                });
                let weight = if h == 0 { 1. } else { 2. };
                col.accumulate([-weight * inner(v, hp), weight * noise_term]);
            }
        }
        for (name, s) in &self.core.named_sources {
            let (p, n, ref source) = self.core.sources[s.index];
            let rows = self.source_rows(s.index);
            let scale = s.multiplier.apply(1.)?;
            let mut source_column = |suffix: &str, value, h: usize, drive: Z| -> Result<()> {
                let dot = |a: &Spectrum| {
                    let z = difference(&a[h], rows);
                    inner(z, drive) * if h == 0 { 1. } else { 2. }
                };
                cols.push(format!("{name}.{suffix}"), value)?
                    .accumulate([dot(w), noise.map_or(0., |a| dot(&a.t))]);
                Ok(())
            };
            let unsupported = |kind: &str| {
                let analysis = if noise.is_some() {
                    "autonomous"
                } else {
                    "driven"
                };
                HbInputDiagnostic::UnsupportedAdjointSource.error(format_args!(
                    "unsupported {kind} source {name} for {analysis} HB adjoint"
                ))
            };
            match source {
                Source::Dc(dc) => source_column("dc", dc / scale, 0, Z::new(scale, 0.))?,
                Source::Analytic(wave) if noise.is_none() => {
                    let sin = wave
                        .hb_sin_parameters(orbit.frequency_hz)
                        .ok_or_else(|| unsupported("non-SIN analytic"))?;
                    source_column("offset", sin.offset / scale, 0, Z::new(scale, 0.))?;
                    if let Some(unit) = sin.unit_tone {
                        let unit = self.hb_sin_quadratures((p, n), unit, sin.phase_degrees);
                        source_column("amplitude", sin.amplitude / scale, 1, unit * scale)?;
                        source_column(
                            "phase",
                            sin.phase_degrees,
                            1,
                            unit * Z::new(0., sin.amplitude.to_radians()),
                        )?;
                    }
                }
                Source::Analytic(_) => return Err(unsupported("analytic")),
                Source::Pulse(_) => return Err(unsupported("PULSE")),
                Source::Pwl(_) | Source::RepeatingPwl(_) => return Err(unsupported("PWL")),
            }
        }
        Ok(cols)
    }
}

// A is the HB Jacobian in independent real coordinates, bordered by the
// physical log-frequency column and a fixed phase condition. Assemble it
// with the solver's own G dX + d(C dX)/dt product. Only the two noise
// pullbacks need these factors, regardless of the number of parameters.
fn bordered_matrix(
    system: &System,
    orbit: &HarmonicBalance,
    jac: &[Jacobian],
    b: &Spectrum,
) -> Result<Matrix> {
    let dim = b[0].len();
    let column = pack(b);
    let size = column.len();
    let mut matrix = Matrix::new(size + 1);
    let mut unit = vec![0.; size];
    let mut dx = Spectrum::new();
    let mut residual = Spectrum::new();
    let mut grid = PhaseGrid::default();
    let mut product = vec![0.; size];
    for j in 0..size {
        unit[j] = 1.;
        unpack_into(&unit, dim, &mut dx);
        unit[j] = 0.;
        system.product_into(&dx, jac, &mut grid, &mut residual);
        pack_into(&residual, &mut product);
        for (i, &v) in product.iter().enumerate() {
            if v != 0. {
                matrix.add(i, j, v);
            }
        }
    }
    for (i, value) in column.into_iter().enumerate() {
        if value != 0. {
            matrix.add(i, size, value);
        }
    }
    // Same gauge as the PPV. Its derivative along a unit phase shift is one.
    let (i, z) = orbit.harmonics[1]
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()))
        .ok_or_else(|| error("empty HB phase condition"))?;
    let (slot, tangent) = if z.re.abs() >= z.im.abs() {
        (2 * dim + i, z.re)
    } else {
        (dim + i, -z.im)
    };
    matrix.add(size, slot, finite(tangent.recip())?);
    Ok(matrix)
}

// Use dimensionless row and column scales for the conditioning test. A
// perfect residual on a particular RHS cannot exclude a second neutral mode.
fn checked_factor(matrix: &Matrix) -> Result<LinearLu<'_>> {
    let n = matrix.dim();
    let mut rows = vec![0_f64; n];
    let mut cols = vec![0_f64; n];
    for (i, r) in rows.iter_mut().enumerate() {
        for &(_, v) in matrix.row(i) {
            *r = r.max(v.abs());
        }
        for &(j, v) in matrix.row(i) {
            cols[j] = cols[j].max(v.abs() / *r);
        }
    }
    if rows.iter().chain(&cols).any(|s| !s.is_normal()) {
        return Err(error("singular HB phase border"));
    }
    let mut sums = vec![0.; n];
    for (i, &r) in rows.iter().enumerate() {
        for &(j, v) in matrix.row(i) {
            sums[j] += v.abs() / r / cols[j];
        }
    }
    let norm = sums.into_iter().fold(0., f64::max);
    let mut lu = LinearLu::factor(matrix, &Backend::Sparse, 1)?;
    let inv = crate::sparse_lu::inverse_norm_1(&mut vec![0.; n], |v, transpose| {
        let (a, b) = if transpose {
            (&cols, &rows)
        } else {
            (&rows, &cols)
        };
        for (x, scale) in v.iter_mut().zip(a) {
            *x *= scale;
        }
        let solution = if transpose {
            lu.solve_transpose(v)
        } else {
            lu.solve(v)
        };
        match solution {
            Ok(x) => {
                for ((out, x), scale) in v.iter_mut().zip(x).zip(b) {
                    *out = x * scale;
                }
            }
            Err(_) => v.fill(f64::NAN),
        }
    });
    let rcond = 1. / (norm * inv);
    if !rcond.is_finite() || rcond <= crate::linear::rank_threshold(n).max(1e-10) {
        return Err(error(format!(
            "ill-conditioned HB phase border (rcond={rcond:e})"
        )));
    }
    Ok(lu)
}

// Project a sampled covector into the real waveform metric. The PPV lives
// in this metric, so d log(c)/d(packed PPV) has no factor of two. The
// state gradient passed to a packed transpose solve does have that factor.
pub(super) fn spectrum(samples: &[Vec<f64>], k: usize) -> Spectrum {
    let mut result = vec![vec![Z::default(); samples[0].len()]; k + 1];
    let mut bins = vec![Z::default(); samples.len()];
    for j in 0..samples[0].len() {
        for (z, sample) in bins.iter_mut().zip(samples) {
            *z = Z::new(sample[j], 0.);
        }
        fft(&mut bins, false);
        for (band, z) in result.iter_mut().zip(&bins) {
            band[j] = *z;
        }
    }
    result
}

// The derivative of |I| is sign(I) dI. There is no moving-boundary term
// because I vanishes at every reversal. Integrate the smooth product with
// the Fourier coefficients of the sign function, including the seam.
fn shot_signs(d: &crate::circuit::Diode, x: &Spectrum, states: &[Vec<f64>]) -> Result<Vec<f64>> {
    let n = states.len();
    let values: Vec<_> = states.iter().map(|s| d.current(s)).collect();
    if values.iter().all(|i| *i == 0.) {
        if d.p == d.n {
            return Ok(vec![0.; n]);
        }
        return Err(error("undefined HB shot-noise derivative at zero current"));
    }
    let v: Vec<_> = x.iter().map(|band| difference(band, (d.p, d.n))).collect();
    let mut sign = vec![Z::default(); n];
    sign[0].re = values[0].signum();
    let step = TAU / n as f64;
    for i in 0..n {
        let left = values[i].signum();
        let jump = values[(i + 1) % n].signum() - left;
        if jump == 0. {
            continue;
        }
        let (mut lo, mut hi) = (i as f64 * step, (i + 1) as f64 * step);
        for _ in 0..54 {
            let mid = 0.5 * (lo + hi);
            let z = phase(mid);
            let ac = v[1..]
                .iter()
                .rev()
                .fold(Z::default(), |sum, &a| (sum + a) * z);
            if d.tangent(v[0].re + 2. * ac.re).1.signum() == left {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let theta = 0.5 * (lo + hi);
        sign[0].re += jump * (1. - theta / TAU);
        for h in 1..=(n - 1) / 2 {
            sign[h] += phase(-(h as f64) * theta) * Z::new(0., -jump / (TAU * h as f64));
            sign[n - h] = sign[h].conj();
        }
    }
    fft(&mut sign, true);
    Ok(sign.into_iter().map(|z| z.re).collect())
}

struct WhiteNoise {
    dv: Samples,
    dx: Samples,
    signs: Vec<Vec<f64>>,
    parts: BTreeMap<String, f64>,
}

impl Circuit {
    // At fixed v and state, differentiate c = <v, S v> / 2, where S is
    // the one-sided white covariance. Reuse the solver's residual-row map.
    fn white_pullback(&self, x: &Spectrum, grid: &Grid, c: f64) -> Result<WhiteNoise> {
        let n = grid.x.len();
        let signs = self
            .core
            .diodes
            .iter()
            .map(|d| shot_signs(d, x, &grid.x))
            .collect::<Result<Vec<_>>>()?;
        let mut dv = vec![vec![0.; x[0].len()]; n];
        let mut dx = dv.clone();
        let mut parts = BTreeMap::new();
        let nr = self.core.resistors.len();
        let nd = self.core.diodes.len();
        let mut labels = Vec::new();
        let mut oxides = vec![None; self.core.mos1_group.len()];
        for (i, (state, w)) in grid.x.iter().zip(&grid.w).enumerate() {
            let mut sources = self.noise_at_bias(state, (i == 0).then_some(&mut labels))?;
            if sources.len() != nr + nd + self.core.mos1_group.len() {
                return Err(error("missing analytic HB white noise density derivative"));
            }
            // Fixed port temperatures affect the projection but have no bias derivative.
            self.append_port_noise(&mut sources, (i == 0).then_some(&mut labels))?;
            if i == 0 {
                // BiasNoise names generic device slots. Report the corresponding
                // MOS instance when the builder registered a channel.
                for (name, device) in &self.core.sens_devices {
                    if let Device::Mos1(_, gate, stamps) = device {
                        let j = self
                            .core
                            .mos1_group
                            .binary_search_by_key(&stamps.channel, |(j, _)| *j)
                            .map_err(|_| error("missing HB MOS1 channel"))?;
                        labels[nr + nd + j] = name.as_str().into();
                        oxides[j] = gate.as_ref().map(|g| &g.oxide);
                    }
                }
            }
            for (j, source) in sources.iter().enumerate() {
                let rows = (source.p, source.n);
                let gain = delta(w, rows);
                let mut density = source.density(1.)?;
                if (nr..nr + nd).contains(&j) {
                    let d = &self.core.diodes[j - nr];
                    let (_, current, g) = d.operating_point(state);
                    let slope = shot_noise(1.) * signs[j - nr][i];
                    density = slope * current;
                    add(&mut dx[i], (d.p, d.n), 0.5 * gain * gain * slope * g / c);
                }
                add(&mut dv[i], rows, gain * density / c);
                *parts.entry(labels[j].to_string()).or_default() +=
                    0.5 * gain * gain * density / n as f64;
            }
            for ((_, m), &oxide) in self.core.mos1_group.iter().zip(&oxides) {
                let local = m.terminals.map(|node| voltage(state, node));
                m.check_ac_bias(&local)?;
                let rows = self.rf_rows((m.terminals[0], m.terminals[2]));
                let weight = 0.5 * delta(w, rows).powi(2) / c;
                let (bias, _) = m.noise_partials(&local, 1., oxide)?;
                for (node, ds) in m.terminals.into_iter().zip(bias) {
                    add(&mut dx[i], (node, GROUND), weight * ds);
                }
            }
        }
        let total = finite(parts.values().sum())?;
        if (total - c).abs() > 1e-8 * c || parts.values().any(|&v| v < 0.) {
            return Err(error("unresolved HB diffusion contributions"));
        }
        Ok(WhiteNoise {
            dv,
            dx,
            signs,
            parts,
        })
    }

    // Subtract the state Hessian of <v, F + dQ/dt> applied to y. Device laws
    // must supply exact curvature. Numerical bias stencils cannot certify
    // this derivative, especially near a weakly damped amplitude mode.
    fn subtract_curvature(
        &self,
        gates: &[Option<&crate::Mos1>],
        x: &[f64],
        w: &[f64],
        rate: &[f64],
        y: &[f64],
        dx: &mut [f64],
    ) -> Result<()> {
        for d in &self.core.diodes {
            let pins = (d.p, d.n);
            let curvature = d.copies
                * junction_curvature(delta(x, pins), d.unit_isat, d.vt, d.breakdown, d.level_one);
            add(
                dx,
                pins,
                -delta(w, self.rf_rows(pins)) * delta(y, pins) * curvature,
            );
        }
        let mut stamp = LocalStamp::default();
        for (dev, gate) in self.core.devices.iter().zip(gates) {
            let dev = &*dev.0;
            if dev.has_constant_jacobian()
                || !(dev.has_nonlinear_resist() || dev.has_nonlinear_charge())
            {
                continue;
            }
            if let Some(m) = gate {
                // In accumulation or saturation the Meyer fractions are
                // constant, so even nonzero gate rates have zero curvature.
                // Use the same 25 mV saturation floor as meyer_partition.
                let u = m.overdrive(x);
                let vds = delta(x, (m.terminals[0], m.terminals[2])).abs();
                if u < -m.phi || u > 0. && vds > u.max(0.025) {
                    continue;
                }
            }
            let nodes = dev.nodes();
            if let &[p, n] = nodes {
                if !dev.has_nonlinear_resist() {
                    let pins = (p, n);
                    if let Some(curvature) = dev.ac_charge_curvature(delta(x, pins)) {
                        add(
                            dx,
                            pins,
                            delta(rate, self.rf_rows(pins)) * delta(y, pins) * curvature,
                        );
                        continue;
                    }
                }
            }
            let local: Vec<_> = nodes.iter().map(|&node| voltage(x, node)).collect();
            if !dev.has_nonlinear_charge() && nodes.len() >= 2 {
                if let Some(h) = dev.behavioral_hessian(&local) {
                    if h.len() != nodes.len() * nodes.len() {
                        return Err(error("invalid HB behavioral Hessian"));
                    }
                    let gain = delta(w, self.rf_rows((nodes[0], nodes[1])));
                    for (&node, row) in nodes.iter().zip(h.chunks_exact(nodes.len())) {
                        let dy: f64 = row.iter().zip(nodes).map(|(a, &n)| a * voltage(y, n)).sum();
                        add(dx, (node, GROUND), -gain * dy);
                    }
                    continue;
                }
            }
            for (axis, &node) in nodes.iter().enumerate() {
                if node == GROUND {
                    continue;
                }
                stamp.clear(nodes.len());
                if !dev.ac_charge_integrable() || !dev.ac_jacobian_partial(&local, axis, &mut stamp)
                {
                    return Err(error("missing analytic HB device curvature"));
                }
                stamp.validate(nodes.len(), false)?;
                for (r, &row) in nodes.iter().enumerate() {
                    let dest = self.residual_row(row);
                    let a = voltage(w, dest);
                    let b = voltage(rate, dest);
                    for (j, &control) in nodes.iter().enumerate() {
                        let l = r * nodes.len() + j;
                        dx[node.0] += voltage(y, control) * (b * stamp.jq[l] - a * stamp.jf[l]);
                    }
                }
            }
        }
        Ok(())
    }

    // Let z=(X,log f0), h=(H,phase), A=h_z and A^T v=e_last. For l=log c
    //
    //   A y   = l_v
    //   A^T t = l_z - (v^T A y)_z
    //   dl/dp = l_p - v^T A_p y - t^T h_p.
    //
    // y and t include the log-frequency row. In particular differentiating
    // the normalization column b=dQ/dt gives both C^T v_dot and Q_p terms.
    fn noise_columns(
        &self,
        orbit: &HarmonicBalance,
        ppv: &HbAdjoint,
        lu: &mut LinearLu<'_>,
        jac: &[Jacobian],
        c: f64,
        shift: f64,
    ) -> Result<(Columns, BTreeMap<String, f64>)> {
        let dim = self.core.init.len();
        let k = orbit.harmonics.len() - 1;
        let n = jac.len();
        let grid = Grid::new(orbit, &ppv.harmonics, n, shift);
        let x = shifted_harmonics(&orbit.harmonics, shift);
        let WhiteNoise {
            dv,
            mut dx,
            signs,
            parts,
        } = self.white_pullback(&x, &grid, c)?;
        let project = |s: &Samples| pack(&shifted_harmonics(&spectrum(s, k), -shift));
        let sample = |s: &Spectrum| synthesize(&shifted_harmonics(s, shift), n);
        let mut rhs = project(&dv);
        rhs.push(0.);
        let mut solution = lu.solve(&rhs)?;
        let eta = finite(solution.pop().unwrap())?;
        let direction = unpack(&solution, dim);
        let y = sample(&direction);

        let mut gates = vec![None; self.core.devices.len()];
        for (_, device) in self.core.sens_devices.ordinary() {
            if let Device::Mos1(_, Some(gate), _) = device {
                gates[gate.index] = Some(&gate.model);
            }
        }
        // <v_dot, Q> = -1 from the PPV normalization.
        let mut d_eta = -eta;
        for (i, (_, cap)) in jac.iter().enumerate() {
            let rate = &grid.rate[i];
            for (r, &v) in rate.iter().enumerate() {
                for &(col, a) in cap.row(r) {
                    dx[i][col] += eta * v * a;
                    d_eta += v * a * y[i][col] / n as f64;
                }
            }
            self.subtract_curvature(&gates, &grid.x[i], &grid.w[i], rate, &y[i], &mut dx[i])?;
        }
        let mut rhs = project(&dx);
        for x in &mut rhs[dim..] {
            *x *= 2.;
        }
        rhs.push(d_eta);
        let mut solution = lu.solve_transpose(&rhs)?;
        solution.pop();
        for x in &mut solution[dim..] {
            *x *= 0.5;
        }
        let t = unpack(&solution, dim);
        let weights = NoiseWeights {
            direction,
            y,
            eta,
            dual: sample(&t),
            rate: sample(&time_derivative(&t, TAU * orbit.frequency_hz)),
            t,
            c,
            signs,
        };
        Ok((
            self.rf_columns(orbit, &ppv.harmonics, &grid, Some(&weights))?,
            parts,
        ))
    }

    /// Frequency and SSB phase-noise derivatives of a converged autonomous
    /// orbit. Supports white resistor, junction and MOS1 noise. Other
    /// nonlinear devices require analytic curvature and no noise sources.
    /// The bordered system is limited to 2048 real unknowns. One factorization
    /// serves every device and an independent shifted quadrature check.
    pub fn hb_pnoise_adjoint(
        &self,
        orbit: &HarmonicBalance,
        offset_hz: f64,
    ) -> Result<HbPnoiseAdjoint> {
        let k = self.adjoint_order(orbit)?;
        if !(offset_hz > 0. && offset_hz.is_finite()) {
            return Err(error("expected positive finite HB phase-noise offset"));
        }
        if self.core.init.len() > 2047 / (2 * k + 1) {
            return Err(error("HB phase-noise adjoint exceeds bordered order 2048"));
        }
        if !self.lumped_channels().is_empty() || self.has_model_flicker() {
            return Err(error(
                "HB phase-noise gradients require independent white device noise",
            ));
        }
        let ppv = self.cached_adjoint(orbit)?;
        ppv.check_frequency()?;
        if ppv.transverse_margin <= f64::EPSILON.sqrt() {
            return Err(error(
                "unresolved transverse Floquet margin for HB gradients",
            ));
        }
        let diffusion = self.hb_auto_pnoise(orbit)?;
        let c = diffusion.c;
        if !c.is_normal() || c <= 0. {
            return Err(error(
                "undefined HB phase-noise derivative at zero or invalid diffusion",
            ));
        }
        let f = orbit.frequency_hz;
        let n = orbit.pnoise_sample_count();
        tangent::verify_regions(self, &orbit.harmonics, n + 1)?;
        let system = self.autonomous_system(self.autonomous_bias()?, TAU * f, k, n)?;
        let mut b = vec![vec![Z::default(); self.core.init.len()]; k + 1];
        let base =
            system.evaluate_grid(&orbit.harmonics, 0., SampleMode::Newton, n, k, Some(&mut b))?;
        let matrix = bordered_matrix(&system, orbit, &base.jacobians, &b)?;
        let mut lu = checked_factor(&matrix)?;
        let (cols, parts) = self.noise_columns(orbit, &ppv, &mut lu, &base.jacobians, c, 0.)?;
        let shift = TAU * std::f64::consts::FRAC_1_SQRT_2 / (n + 1) as f64;
        let shifted = shifted_harmonics(&orbit.harmonics, shift);
        let check = system.evaluate_grid(&shifted, 0., SampleMode::Newton, n + 1, k, None)?;
        let (other, _) = self.noise_columns(orbit, &ppv, &mut lu, &check.jacobians, c, shift)?;
        cols.verify(&other)?;

        // L = 10 log10(r / ((pi r)^2 + df^2)), r = c f0². The derivative
        // changes sign inside the linewidth. Stay in log space at either tail.
        let log_width = PI.ln() + c.ln() + 2. * f.ln();
        let slope = (10. / LN_10) * (offset_hz.ln() - log_width).tanh();
        let mut gradients = Vec::with_capacity(cols.rows.len());
        for col in cols.rows {
            let [df, dc] = col.sum;
            let dl = finite(slope * (dc + 2. * df))?;
            finite(dl * col.nominal)?;
            gradients.push(HbPnoiseGradient {
                name: col.name,
                nominal: col.nominal,
                df0_dp: finite(f * df)?,
                dc_dp: finite(c * dc)?,
                dl_dbc_per_hz_dp: dl,
            });
        }
        let impact = |p: &HbPnoiseGradient| (p.nominal * p.dl_dbc_per_hz_dp).abs();
        gradients.sort_by(|a, b| {
            impact(b)
                .total_cmp(&impact(a))
                .then_with(|| a.name.cmp(&b.name))
        });
        let mut contributors: Vec<_> = parts.into_iter().collect();
        contributors.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        Ok(HbPnoiseAdjoint {
            frequency_hz: f,
            c,
            offset_hz,
            l_dbc_per_hz: finite(diffusion.l_dbc_per_hz(offset_hz)?)?,
            gradients,
            contributors,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AnalyticWaveform, CircuitBuilder, DiodeCapacitance, Mos1, MosType};

    // Rebuild and re-solve for both signs of both steps. Each pair of solves
    // produces all scalar measurements, independent of the adjoint code.
    fn richardson<const M: usize, const N: usize>(
        p: [f64; M],
        j: usize,
        relative_step: f64,
        mut measure: impl FnMut([f64; M]) -> Result<[f64; N]>,
    ) -> Result<[f64; N]> {
        let mut central = |h: f64| -> Result<[f64; N]> {
            let (mut plus, mut minus) = (p, p);
            plus[j] += h;
            minus[j] -= h;
            let (a, b) = (measure(plus)?, measure(minus)?);
            Ok(std::array::from_fn(|i| {
                (a[i] - b[i]) / (plus[j] - minus[j])
            }))
        };
        let h = p[j].abs() * relative_step;
        let coarse = central(h)?;
        let fine = central(h / 2.)?;
        Ok(std::array::from_fn(|i| {
            fine[i] + (fine[i] - coarse[i]) / 3.
        }))
    }

    fn certify(name: &str, actual: f64, expected: f64, tolerance: f64) {
        let relative = ((actual - expected) / expected).abs();
        eprintln!("{name} analytic={actual:e} Richardson={expected:e} relative={relative:.3e}");
        assert!(
            expected.is_normal() && relative <= tolerance,
            "{name} relative error {relative:e}"
        );
    }

    const RF: [f64; 11] = [
        100., 70e-9, 6e-12, 680., 1e-12, 0.026, 0.7e-12, 20e-6, 1e-6, 0.45, 0.065,
    ];
    const RF_NAMES: [&str; 11] = [
        "rs",
        "lg",
        "cg",
        "rl",
        "d1.is",
        "d1.vt",
        "d1.cjo",
        "m1.w",
        "m1.l",
        "m1.vth0",
        "vin.amplitude",
    ];

    fn add_mos1(
        b: &mut CircuitBuilder,
        name: &str,
        mut m: Mos1,
        tox: Option<f64>,
        derived_kp: bool,
    ) -> Result<()> {
        let Some(tox) = tox else {
            b.named_mos1(name, m);
            return Ok(());
        };
        m.cox = 3.9 * 8.854214871e-12 / tox;
        if derived_kp {
            m.kp = 0.03 * m.cox;
        }
        let oxide = crate::device::Oxide {
            tox,
            derived_kp,
            ..Default::default()
        };
        let gate = m.stamp_meyer(b, 27., oxide)?;
        b.named_mos1_at(name, m, 27., Some(gate), 0, [0; 2]);
        Ok(())
    }

    fn amplifier(
        [rs, l, c, rl, is, vt, cjo, w, length, vth, amp]: [f64; 11],
        workers: usize,
        tox: Option<f64>,
    ) -> Result<(Circuit, HarmonicBalance, Node, Node)> {
        let mut b = CircuitBuilder::new();
        let [input, a, g, out, supply, bias] =
            ["in", "a", "gate", "out", "supply", "bias"].map(|s| b.node(s));
        let f = 150e6;
        let wave = AnalyticWaveform::parse("sin", &[0.82, amp, f, 0., 0., 31.], 1e-11, 1e-6)?;
        b.named_voltage("vin", input, GROUND, Source::Analytic(wave), Z::default())?;
        b.voltage(supply, GROUND, Source::Dc(1.8));
        b.voltage(bias, GROUND, Source::Dc(1.2));
        b.resistor(input, a, rs);
        b.record_sens_primitive("rs", 'r', None);
        b.inductor(a, g, l);
        b.record_sens_primitive("lg", 'l', None);
        b.capacitor(g, GROUND, c);
        b.record_sens_primitive("cg", 'c', None);
        b.resistor(supply, out, rl);
        b.record_sens_primitive("rl", 'r', None);
        let mut m = Mos1::new(MosType::Nmos, out, g, GROUND, GROUND);
        m.w = w;
        m.l = length;
        m.vth = vth;
        // Hold KP fixed so only the Meyer charge moves with TOX.
        add_mos1(&mut b, "m1", m, tox, false)?;
        let cap = DiodeCapacitance::new(cjo, 1.35, 0.5, 0.5, 3e-11)?;
        b.diode_with_capacitance(out, bias, is, vt, cap);
        b.record_sens_diode("d1", cap);
        let circuit = b.build()?;
        circuit.set_osdi_workers(workers);
        let orbit = circuit.harmonic_balance(f, 31)?;
        Ok((circuit, orbit, out, input))
    }

    #[test]
    fn nonlinear_amplifier_power_hd3_and_conversion() -> Result<()> {
        let (circuit, hb, out, input) = amplifier(RF, 1, None)?;
        let power = circuit.hb_harmonic_power_adjoint(&hb, 1, "rl")?;
        let hd3 = circuit.hb_hd3_adjoint(&hb, (out, GROUND))?;
        let gain =
            circuit.hb_conversion_gain_adjoint(&hb, ((out, GROUND), 3), ((input, GROUND), 1))?;
        let read = |x: &HarmonicBalance, r: f64| {
            let v1 = x.harmonics[1][out.0].abs();
            let v3 = x.harmonics[3][out.0].abs();
            let vin = x.harmonics[1][input.0].abs();
            [
                2. * v1 * v1 / r,
                20. * (v3 / v1).log10(),
                20. * (v3 / vin).log10(),
            ]
        };
        let results = [power, hd3, gain];
        for (result, expected) in results.iter().zip(read(&hb, RF[3])) {
            assert!((result.value / expected - 1.).abs() < 1e-12);
        }
        let mut solves = 0;
        for (j, name) in RF_NAMES.into_iter().enumerate() {
            let reference = richardson(RF, j, 1e-3, |p| {
                solves += 1;
                Ok(read(&amplifier(p, 1, None)?.1, p[3]))
            })?;
            for (result, fd) in results.iter().zip(reference) {
                let col = result.gradients.iter().find(|g| g.name == name).unwrap();
                assert!((col.nominal / RF[j] - 1.).abs() < 1e-12);
                certify(name, col.derivative, fd, 1e-5);
            }
        }
        assert_eq!(solves, 2 * 2 * RF.len());
        Ok(())
    }

    #[test]
    fn meyer_gate_tox_power() -> Result<()> {
        let tox = 10e-9;
        let (c, x, _, _) = amplifier(RF, 1, Some(tox))?;
        let power = c.hb_harmonic_power_adjoint(&x, 1, "RL")?;
        let g = power.gradients.iter().find(|g| g.name == "m1.tox").unwrap();
        assert_eq!(g.nominal, tox);
        let [dp] = richardson([tox], 0, 1e-3, |[t]| {
            let (_, x, out, _) = amplifier(RF, 1, Some(t))?;
            Ok([2. * x.harmonics[1][out.0].norm2() / RF[3]])
        })?;
        certify("m1.tox power", g.derivative, dp, 1e-5);
        Ok(())
    }

    const TANK: [f64; 8] = [10e-9, 10e-12, 1200., -1.95e-3, -0.385, 5e-12, 0.026, 1e-12];
    const TANK_NAMES: [&str; 8] = [
        "lt", "ct", "rt", "gm", "vb.dc", "dlim.is", "dlim.vt", "dlim.cjo",
    ];
    const OFFSET: f64 = 10e3;

    // The biased exponential junction limits the negative conductance.
    // Its stored charge pulls the frequency and its shot PSD varies over
    // the orbit. No prescribed waveform, frequency or amplitude is used.
    fn oscillator(p: [f64; 8], workers: usize) -> Result<(Circuit, HarmonicBalance)> {
        loaded_oscillator(p, workers, None)
    }

    fn loaded_oscillator(
        [l, c, r, gm, vb, is, vt, cjo]: [f64; 8],
        workers: usize,
        load: Option<(f64, Option<f64>)>,
    ) -> Result<(Circuit, HarmonicBalance)> {
        let mut b = CircuitBuilder::new();
        let tank = b.node("tank");
        let bias = b.node("bias");
        b.inductor(tank, GROUND, l);
        b.record_sens_primitive("lt", 'l', None);
        b.capacitor(tank, GROUND, c);
        b.record_sens_primitive("ct", 'c', None);
        b.resistor(tank, GROUND, r);
        b.record_sens_primitive("rt", 'r', None);
        b.vccs(tank, GROUND, tank, GROUND, gm);
        b.record_sens_gain("gm", (tank, GROUND), (tank, GROUND), gm, false)?;
        b.named_voltage("vb", bias, GROUND, Source::Dc(vb), Z::default())?;
        let cap = DiodeCapacitance::new(cjo, 1.25, 0.5, 0.5, 25e-12)?;
        b.diode_with_capacitance(tank, bias, is, vt, cap);
        b.record_sens_diode("dlim", cap);
        if let Some((width, tox)) = load {
            // A level-shifted channel loads the tank. The gate swing
            // modulates gm and hence its channel noise throughout the cycle.
            let gate = b.node("gate");
            let drain = b.node("drain");
            b.voltage(gate, tank, Source::Dc(0.8));
            b.voltage(drain, tank, Source::Dc(1.3));
            let mut m = Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND);
            m.w = width;
            // Derive KP from mobility so TOX also moves the white channel PSD.
            add_mos1(&mut b, "mload", m, tox, true)?;
        }
        let circuit = b.build()?;
        circuit.set_osdi_workers(workers);
        let hb = circuit.harmonic_balance_auto(AutoHb {
            probe: (tank, GROUND),
            frequency_band_hz: (400e6, 550e6),
            harmonics: 15,
            initial_amplitude: 0.005,
        })?;
        Ok((circuit, hb))
    }

    #[test]
    fn nonlinear_lc_frequency_diffusion_and_ssb() -> Result<()> {
        let (circuit, hb) = oscillator(TANK, 1)?;
        let report = circuit.hb_pnoise_adjoint(&hb, OFFSET)?;
        let diffusion = circuit.hb_auto_pnoise(&hb)?;
        assert_eq!(report.c, diffusion.c);
        assert_eq!(report.l_dbc_per_hz, diffusion.l_dbc_per_hz(OFFSET)?);
        // Also check the opposite sign of the SSB slope inside the linewidth.
        // This offset stays fixed while rebuilding the perturbed oscillators.
        let close_hz = 0.3 * PI * diffusion.c * hb.frequency_hz.powi(2);
        let close = circuit.hb_pnoise_adjoint(&hb, close_hz)?;
        let mut ranked = Vec::new();
        for (j, name) in TANK_NAMES.into_iter().enumerate() {
            let [df, dc, dl, near] = richardson(TANK, j, 5e-4, |p| {
                let (c, x) = oscillator(p, 1)?;
                let noise = c.hb_auto_pnoise(&x)?;
                Ok([
                    x.frequency_hz,
                    noise.c,
                    noise.l_dbc_per_hz(OFFSET)?,
                    noise.l_dbc_per_hz(close_hz)?,
                ])
            })?;
            let col = report.gradients.iter().find(|g| g.name == name).unwrap();
            assert_eq!(col.nominal, TANK[j]);
            certify(name, col.df0_dp, df, 1e-4);
            certify(name, col.dc_dp, dc, 1e-4);
            certify(name, col.dl_dbc_per_hz_dp, dl, 1e-4);
            let inside = close.gradients.iter().find(|g| g.name == name).unwrap();
            certify(name, inside.dl_dbc_per_hz_dp, near, 1e-4);
            ranked.push((name, (TANK[j] * dl).abs()));
        }
        ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
        assert_eq!(report.gradients[0].name, ranked[0].0);
        let mut reference = BTreeMap::<String, f64>::new();
        for part in circuit.hb_auto_white_parts(&hb)? {
            *reference.entry(part.contributor.to_string()).or_default() += part.power * 0.5;
        }
        assert_eq!(reference.len(), 2);
        let top = reference
            .iter()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap()
            .0;
        assert_eq!(&report.contributors[0].0, top);
        for (source, c) in report.contributors {
            certify(&source, c, reference[&source], 1e-8);
        }
        Ok(())
    }

    #[test]
    fn cyclostationary_mos_channel_noise() -> Result<()> {
        let w = 7e-6;
        let (c, x) = loaded_oscillator(TANK, 1, Some((w, None)))?;
        let report = c.hb_pnoise_adjoint(&x, OFFSET)?;
        assert!(report
            .contributors
            .iter()
            .any(|(name, power)| name == "mload" && *power > 0.));
        let g = report
            .gradients
            .iter()
            .find(|g| g.name == "mload.w")
            .unwrap();
        let [df, dl] = richardson([w], 0, 1e-3, |[width]| {
            let (c, x) = loaded_oscillator(TANK, 1, Some((width, None)))?;
            Ok([x.frequency_hz, c.hb_auto_pnoise(&x)?.l_dbc_per_hz(OFFSET)?])
        })?;
        certify("mload.w frequency", g.df0_dp, df, 1e-4);
        certify("mload.w SSB", g.dl_dbc_per_hz_dp, dl, 1e-4);
        Ok(())
    }

    #[test]
    fn meyer_gate_tox_phase_noise() -> Result<()> {
        let tox = 10e-9;
        let solve = |t| loaded_oscillator(TANK, 1, Some((7e-6, Some(t))));
        let (c, x) = solve(tox)?;
        let report = c.hb_pnoise_adjoint(&x, OFFSET)?;
        let g = report
            .gradients
            .iter()
            .find(|g| g.name == "mload.tox")
            .unwrap();
        assert_eq!(g.nominal, tox);
        let [df, dc, dl] = richardson([tox], 0, 1e-3, |[t]| {
            let (c, x) = solve(t)?;
            let noise = c.hb_auto_pnoise(&x)?;
            Ok([x.frequency_hz, noise.c, noise.l_dbc_per_hz(OFFSET)?])
        })?;
        certify("mload.tox frequency", g.df0_dp, df, 1e-4);
        certify("mload.tox diffusion", g.dc_dp, dc, 1e-4);
        certify("mload.tox SSB", g.dl_dbc_per_hz_dp, dl, 1e-4);
        Ok(())
    }

    #[test]
    fn reversing_junction_shot_noise() -> Result<()> {
        let mut p = TANK;
        p[4] = 0.;
        p[5] = 13e-6;
        let (c, x) = oscillator(p, 1)?;
        let report = c.hb_pnoise_adjoint(&x, OFFSET)?;
        let derivative = report
            .gradients
            .iter()
            .find(|g| g.name == "dlim.is")
            .unwrap();
        let [dl] = richardson(p, 5, 5e-4, |p| {
            let (c, x) = oscillator(p, 1)?;
            Ok([c.hb_auto_pnoise(&x)?.l_dbc_per_hz(OFFSET)?])
        })?;
        certify(
            "reversing shot noise",
            derivative.dl_dbc_per_hz_dp,
            dl,
            1e-4,
        );
        Ok(())
    }

    #[test]
    fn one_and_four_workers_are_word_exact() -> Result<()> {
        let run = |workers| -> Result<_> {
            // Independent builds and solves prevent cache hits across runs.
            let (amp, x, out, input) = amplifier(RF, workers, None)?;
            let driven = [
                amp.hb_harmonic_power_adjoint(&x, 1, "rl")?,
                amp.hb_hd3_adjoint(&x, (out, GROUND))?,
                amp.hb_conversion_gain_adjoint(&x, ((out, GROUND), 3), ((input, GROUND), 1))?,
            ]
            .map(|m| {
                (
                    m.value.to_bits(),
                    m.gradients
                        .into_iter()
                        .map(|g| (g.name, g.nominal.to_bits(), g.derivative.to_bits()))
                        .collect::<Vec<_>>(),
                )
            });
            let (osc, x) = oscillator(TANK, workers)?;
            let report = osc.hb_pnoise_adjoint(&x, OFFSET)?;
            let levels = [report.frequency_hz, report.c, report.l_dbc_per_hz].map(f64::to_bits);
            let gradients = report
                .gradients
                .into_iter()
                .map(|g| {
                    (
                        g.name,
                        [g.nominal, g.df0_dp, g.dc_dp, g.dl_dbc_per_hz_dp].map(f64::to_bits),
                    )
                })
                .collect::<Vec<_>>();
            let contributors = report
                .contributors
                .into_iter()
                .map(|(name, c)| (name, c.to_bits()))
                .collect::<Vec<_>>();
            Ok((driven, levels, gradients, contributors))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn ambiguous_loads_and_unsupported_named_drives_are_refused() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        for name in ["rl", "RL", "rs"] {
            b.resistor(out, GROUND, 1000.);
            b.record_sens_primitive(name, 'r', None);
        }
        let pulse = crate::PulseWaveform::from_spice(&[0., 1e-3, 0., 0.1, 0.1, 0.4, 1.], 0.01, 2.)?;
        b.named_current("idrive", GROUND, out, Source::Pulse(pulse), Z::default())?;
        let c = b.build()?;
        let x = c.harmonic_balance(1., 3)?;
        let err = c.hb_harmonic_power_adjoint(&x, 1, "rl").unwrap_err();
        assert!(
            err.to_string().contains("ambiguous HB power load rl"),
            "{err}"
        );
        let err = c.hb_harmonic_power_adjoint(&x, 1, "rs").unwrap_err();
        assert_eq!(
            HbInputDiagnostic::from_error(&err),
            Some(HbInputDiagnostic::UnsupportedAdjointSource)
        );
        assert!(err.to_string().contains("idrive"), "{err}");
        Ok(())
    }

    #[test]
    fn edited_orbits_invalid_offsets_and_dc_are_refused() -> Result<()> {
        let (amp, mut x, out, _) = amplifier(RF, 1, None)?;
        x.harmonics[1][out.0].re += 0.1;
        assert!(amp.hb_harmonic_power_adjoint(&x, 1, "rl").is_err());
        assert!(amp.hb_hd3_adjoint(&x, (out, GROUND)).is_err());
        x.harmonics.clear();
        assert!(amp.hb_hd3_adjoint(&x, (out, GROUND)).is_err());

        let (osc, mut hb) = oscillator(TANK, 1)?;
        for offset in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(osc.hb_pnoise_adjoint(&hb, offset).is_err());
        }
        // Populate the cache before mutating public coefficients.
        osc.hb_pnoise_adjoint(&hb, OFFSET)?;
        hb.frequency_hz *= 1.01;
        assert!(osc.hb_pnoise_adjoint(&hb, OFFSET).is_err());
        for v in &mut hb.harmonics[1..] {
            v.fill(Z::default());
        }
        let err = osc.hb_pnoise_adjoint(&hb, OFFSET).unwrap_err();
        assert!(err.to_string().contains("fundamental"), "{err}");
        Ok(())
    }

    #[test]
    fn neutral_amplitude_and_ill_conditioned_borders_are_refused() -> Result<()> {
        // Lossless LC satisfies the physical equations at any amplitude.
        // A phase condition leaves a second neutral direction.
        let mut b = CircuitBuilder::new();
        let tank = b.node("tank");
        let branch = b.inductor(tank, GROUND, 1.);
        b.record_sens_primitive("lt", 'l', None);
        b.capacitor(tank, GROUND, 1.);
        let c = b.build()?;
        let mut x = vec![vec![Z::default(); 2]; 4];
        x[1][tank.0].re = 0.5;
        x[1][branch.0].im = -0.5;
        let hb = HarmonicBalance {
            frequency_hz: 1. / TAU,
            harmonics: x,
            fft_size: 16,
        };
        let err = c.hb_pnoise_adjoint(&hb, OFFSET).unwrap_err().to_string();
        assert!(err.contains("Floquet") || err.contains("singular"), "{err}");
        let mut matrix = Matrix::new(2);
        for i in 0..2 {
            matrix.add(i, 0, 1.);
            matrix.add(i, 1, 1. + i as f64 * 1e-12);
        }
        assert!(checked_factor(&matrix).is_err());
        Ok(())
    }
}
