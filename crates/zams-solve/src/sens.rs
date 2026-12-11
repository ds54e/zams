//! Operating-point and phasor sensitivities of flattened element parameters.
use super::{voltage, Circuit, CircuitBuilder, DcTerms, Equation, EvalMode, Node, Source, GROUND};
use crate::linear::Backend;
use crate::sparse_lu::{GpLu, SparseLuBackend};
use crate::{adjoint::factor, error, Complex64 as Z, Result};
use std::f64::consts::TAU;
use zams_osdi::{abi, OsdiError, ParamScope};

type Pair = (Node, Node);

#[derive(Debug)]
pub struct SensitivityTable {
    /// Flattened parameter names and nominal values in derivative column order.
    pub parameters: Vec<(String, f64)>,
    pub points: Vec<SensitivityPoint>,
}

#[derive(Debug)]
pub struct SensitivityPoint {
    pub frequency_hz: Option<f64>,
    pub output: Z,
    /// Absolute derivatives of the output with respect to real-valued parameters.
    pub derivatives: Vec<Z>,
}

#[derive(Clone, Debug)]
pub(super) enum Device {
    Resistor(usize),
    Capacitor(usize),
    Inductor(usize),
    Source(usize, Option<(f64, f64)>),
    Diode {
        index: usize,
        tt: f64,
    },
    Switch(usize),
    Osdi(usize),
    Gain {
        rows: Pair,
        control: Pair,
        gain: f64,
        voltage: bool,
    },
    Mutual {
        branches: Pair,
        inductances: (f64, f64),
        k: f64,
    },
}

impl CircuitBuilder {
    pub(crate) fn record_sens_primitive(
        &mut self,
        name: &str,
        kind: char,
        polar: Option<(f64, f64)>,
    ) {
        let device = match kind {
            'r' => Device::Resistor(self.resistors.len() - 1),
            'c' => Device::Capacitor(self.capacitors.len() - 1),
            'l' => Device::Inductor(self.inductors.len() - 1),
            's' => Device::Switch(self.switches.len() - 1),
            'm' | 'n' => Device::Osdi(self.arenas.len() - 1),
            'v' | 'i' => Device::Source(self.sources.len() - 1, polar),
            _ => return,
        };
        self.sens_devices.push((name.into(), device));
    }

    pub(crate) fn record_sens_diode(&mut self, name: &str, tt: f64) {
        if let Some(i) = self.diodes.last().and_then(|d| d.series_resistor) {
            self.sens_devices
                .push((format!("{name}.rs"), Device::Resistor(i)));
        }
        self.sens_devices.push((
            name.into(),
            Device::Diode {
                index: self.diodes.len() - 1,
                tt,
            },
        ));
    }

    /// Register the derivative of a named controlled-source gain. For a voltage
    /// source, `rows` is its KVL branch and ground.
    pub fn record_sens_gain(
        &mut self,
        name: &str,
        rows: Pair,
        control: Pair,
        gain: f64,
        voltage: bool,
    ) -> Result<()> {
        if !gain.is_finite()
            || [rows.0, rows.1, control.0, control.1]
                .iter()
                .any(|&n| n != GROUND && n.0 >= self.init.len())
        {
            return Err(error("invalid controlled source sensitivity stamp"));
        }
        self.sens_devices.push((
            name.into(),
            Device::Gain {
                rows,
                control,
                gain,
                voltage,
            },
        ));
        Ok(())
    }

    /// Register M = k sqrt(L1 L2) for both coupled branch equations.
    pub fn record_sens_mutual(
        &mut self,
        name: &str,
        branches: Pair,
        inductances: (f64, f64),
        k: f64,
    ) {
        self.sens_devices.push((
            name.into(),
            Device::Mutual {
                branches,
                inductances,
                k,
            },
        ));
    }
}

// One local derivative stamp. The DC RHS already includes -∂F/∂p at the
// operating point. The AC RHS is ∂b/∂p - (∂G/∂p + jω ∂C/∂p) x_ac.
#[derive(Default)]
struct Partials {
    labels: Vec<(String, f64)>,
    stamps: Vec<Stamp>,
}
struct Stamp {
    param: usize,
    rows: Pair,
    control: Pair,
    dc: f64,
    drive: Z,
    g: f64,
    c: f64,
}
impl Partials {
    fn label(&mut self, name: &str, value: f64) -> usize {
        self.labels.push((name.into(), value));
        self.labels.len() - 1
    }
    fn stamp(&mut self, param: usize, rows: Pair, control: Pair, dc: f64, g: f64, c: f64) {
        self.stamps.push(Stamp {
            param,
            rows,
            control,
            dc,
            drive: Z::default(),
            g,
            c,
        });
    }
}

fn value(x: &[Z], node: Node) -> Z {
    if node == GROUND {
        Z::default()
    } else {
        x[node.0]
    }
}
fn difference(x: &[Z], (p, n): Pair) -> Z {
    value(x, p) - value(x, n)
}

impl Circuit {
    fn osdi_geometry_partials(
        &self,
        index: usize,
        name: &str,
        bias: &[f64],
        ac: bool,
        parts: &mut Partials,
    ) -> Result<()> {
        let (recipe, _) = &self.core.recipes[index];
        let workspace = self.workspace.lock().unwrap();
        let mut pool = workspace.native.as_ref().unwrap().pool.lock().unwrap();
        let nominal = &mut pool.devices[index];
        let local: Vec<_> = nominal
            .scatter()
            .local_to_external
            .iter()
            .map(|&r| bias[r as usize])
            .collect();
        for axis in ["w", "l"] {
            let id = match nominal.real_instance_param_id(axis) {
                Ok(id) => id,
                Err(OsdiError::UnknownParam(_) | OsdiError::UnsupportedFeature(_)) => continue,
                Err(e) => return Err(super::native_error(e)),
            };
            // Perturb the last card assignment to this descriptor, including aliases.
            let value = match recipe
                .instance
                .iter()
                .rev()
                .find(|(name, _)| nominal.real_instance_param_id(name).ok() == Some(id))
            {
                Some((_, value)) => *value,
                None => nominal
                    .get_real_param(ParamScope::Instance, axis)
                    .map_err(super::native_error)?,
            };
            let label = format!("{name}.{axis}");
            let shadow = |v| {
                let mut side = recipe.clone();
                // Apply the override last, including when the card used a default.
                // Each side runs native setup and binds its own Jacobian pointers.
                side.instance.push((axis.into(), v));
                side.common_mode = None;
                let arena = side.build()?;
                if arena.collapsed_pairs() != nominal.collapsed_pairs()
                    || arena.scatter().node_mapping != nominal.scatter().node_mapping
                    || arena.scatter().local_to_external != nominal.scatter().local_to_external
                {
                    return Err(error(format!(
                        "geometry sensitivity changes node collapse for {label}"
                    )));
                }
                Ok(arena)
            };
            let centered = |step: f64| -> Result<_> {
                let (hi, lo) = (value + step, value - step);
                let span = hi - lo;
                if !(lo < value && value < hi && span.is_finite()) {
                    return Err(error(format!(
                        "invalid geometry sensitivity step for {label}"
                    )));
                }
                let (mut plus, mut minus) = (shadow(hi)?, shadow(lo)?);
                let dc = abi::ANALYSIS_DC | abi::ANALYSIS_STATIC;
                let p = plus
                    .eval_dae_with_gmin(&local, 0., dc, self.core.gmin, false)
                    .map_err(super::native_error)?;
                let m = minus
                    .eval_dae_with_gmin(&local, 0., dc, self.core.gmin, false)
                    .map_err(super::native_error)?;
                let rhs: Vec<_> =
                    m.f.iter()
                        .zip(p.f)
                        .map(|(lo, hi)| (lo - hi) / span)
                        .collect();
                let mut jac = Vec::new();
                if ac {
                    let p = plus
                        .eval_dae_with_gmin(&local, 0., abi::ANALYSIS_AC, self.core.gmin, true)
                        .map_err(super::native_error)?;
                    let m = minus
                        .eval_dae_with_gmin(&local, 0., abi::ANALYSIS_AC, self.core.gmin, true)
                        .map_err(super::native_error)?;
                    jac.extend(
                        (0..p.jr.len())
                            .map(|i| ((p.jr[i] - m.jr[i]) / span, (p.jq[i] - m.jq[i]) / span)),
                    );
                }
                Ok((rhs, jac))
            };
            // A fourth-order centered stencil allows a larger geometry change
            // to resolve small off-state currents without losing curvature.
            // For a model that accepts zero geometry, use a micron as the
            // reference length for the otherwise relative perturbation.
            let length_scale = if value == 0. { 1e-6 } else { value.abs() };
            let step = length_scale * f64::EPSILON.powf(0.2);
            let (rhs, jac) = centered(step)?;
            let (coarse_rhs, coarse_jac) = centered(2. * step)?;
            let extrapolate = |fine, coarse| fine + (fine - coarse) / 3.;
            let param = parts.label(&label, value);
            for (i, &row) in nominal.scatter().local_to_external.iter().enumerate() {
                let b = extrapolate(rhs[i], coarse_rhs[i]);
                if b != 0. {
                    parts.stamp(
                        param,
                        (Node(row as usize), GROUND),
                        (GROUND, GROUND),
                        b,
                        0.,
                        0.,
                    );
                }
            }
            for (((g, c), (g2, c2)), (row, col, _)) in jac
                .into_iter()
                .zip(coarse_jac)
                .zip(self.core.layouts[index].entries())
            {
                let (dg, dc) = (extrapolate(g, g2), extrapolate(c, c2));
                if row != GROUND && col != GROUND && (dg != 0. || dc != 0.) {
                    parts.stamp(param, (row, GROUND), (col, GROUND), 0., dg, dc);
                }
            }
        }
        Ok(())
    }

    fn sens_partials(&self, bias: &[f64], ac: bool) -> Result<Partials> {
        let mut parts = Partials::default();
        let ground = (GROUND, GROUND);
        let mut inductors = std::collections::BTreeMap::new();
        let mut couplings = Vec::new();
        let v = |p, n| voltage(bias, p) - voltage(bias, n);
        for (name, device) in &self.core.sens_devices {
            match *device {
                Device::Osdi(i) => self.osdi_geometry_partials(i, name, bias, ac, &mut parts)?,
                Device::Resistor(i) => {
                    let (p, n, r) = self.core.resistors[i];
                    let j = parts.label(name, r);
                    parts.stamp(j, (p, n), (p, n), v(p, n) / r / r, -1. / r / r, 0.);
                }
                Device::Capacitor(i) => {
                    let (p, n, c) = self.core.capacitors[i];
                    let j = parts.label(name, c);
                    parts.stamp(j, (p, n), (p, n), 0., 0., 1.);
                }
                Device::Inductor(i) => {
                    let (_, _, b, l) = self.core.inductors[i];
                    let j = parts.label(name, l);
                    inductors.insert(b, j);
                    parts.stamp(j, (b, GROUND), (b, GROUND), 0., 0., -1.);
                }
                Device::Source(i, polar) => {
                    let (p, n, ref src) = self.core.sources[i];
                    if let Source::Dc(dc) = *src {
                        let j = parts.label(&format!("{name}.dc"), dc);
                        parts.stamp(j, (p, n), ground, 1., 0., 0.);
                    }
                    if let Some((mag, phase)) = polar.filter(|_| ac) {
                        let (sin, cos) = (phase % 360.).to_radians().sin_cos();
                        for (suffix, val, drive) in [
                            ("acmag", mag, Z::new(cos, sin)),
                            ("acphase", phase, Z::new(-sin, cos) * mag.to_radians()),
                        ] {
                            let param = parts.label(&format!("{name}.{suffix}"), val);
                            parts.stamps.push(Stamp {
                                param,
                                rows: (p, n),
                                control: ground,
                                dc: 0.,
                                drive,
                                g: 0.,
                                c: 0.,
                            });
                        }
                    }
                }
                Device::Gain {
                    rows,
                    control,
                    gain,
                    voltage,
                } => {
                    let j = parts.label(name, gain);
                    let dg = if voltage { -1. } else { 1. };
                    parts.stamp(j, rows, control, -dg * v(control.0, control.1), dg, 0.);
                }
                Device::Diode { index, tt } => {
                    let d = &self.core.diodes[index];
                    let dv = v(d.p, d.n);
                    let (v0, i0, g) = crate::device::diode_tangent(dv, d.isat, d.vt);
                    let current = i0 + g * (dv - v0);
                    let z = if dv / d.vt < 80. { dv / d.vt } else { 0. };
                    let dg_dis = g / d.nominal_is;
                    // VT(T) scales with nominal VT. The exponent in IS(T)
                    // also varies inversely with that same nominal parameter.
                    let dg_dvt = -g * (1. + z + d.log_is_scale) / d.nominal_vt;
                    let mut rhs_is = -current / d.nominal_is;
                    let mut rhs_vt = (g * dv + current * d.log_is_scale) / d.nominal_vt;
                    let (mut conductance_is, mut conductance_vt) = (dg_dis, dg_dvt);
                    if let Some(b) = d.breakdown {
                        // Differentiate the calibrated amplitude as well as the
                        // avalanche exponential. Only forward diffusion stores charge.
                        let (shape, slope) = b.shape(dv, d.vt);
                        let u = -b.bv / d.vt;
                        let z = -(b.bv + dv) / d.vt;
                        let amplitude_is = -d.isat / d.nominal_is;
                        let amplitude_log_vt = d.isat * d.log_is_scale
                            - b.ibv / b.normalization * (u * b.zero_exp / b.normalization);
                        let shape_log_vt = -u * b.zero_exp + z * (slope * d.vt);
                        let slope_log_vt = -slope * (1. + if z < 80. { z } else { 0. });
                        rhs_is -= shape * amplitude_is;
                        conductance_is += slope * amplitude_is;
                        rhs_vt -=
                            (amplitude_log_vt * shape + b.amplitude * shape_log_vt) / d.nominal_vt;
                        conductance_vt +=
                            (amplitude_log_vt * slope + b.amplitude * slope_log_vt) / d.nominal_vt;
                    }
                    let rows = (d.p, d.n);
                    let is = parts.label(&format!("{name}.is"), d.nominal_is);
                    parts.stamp(
                        is,
                        rows,
                        rows,
                        rhs_is,
                        conductance_is,
                        if tt == 0. { 0. } else { tt * dg_dis },
                    );
                    let vt = parts.label(&format!("{name}.vt"), d.nominal_vt);
                    parts.stamp(
                        vt,
                        rows,
                        rows,
                        rhs_vt,
                        conductance_vt,
                        if tt == 0. { 0. } else { tt * dg_dvt },
                    );
                }
                Device::Switch(i) => {
                    let s = &self.switches[i];
                    for (suffix, r, active) in [("ron", s.ron, s.on), ("roff", s.roff, !s.on)] {
                        let j = parts.label(&format!("{name}.{suffix}"), r);
                        if !active {
                            continue;
                        }
                        if let Some(&row) = self.core.switch_branches.get(&i) {
                            let branch = (row, GROUND);
                            if s.on {
                                if s.ron >= s.branch_ron() {
                                    parts.stamp(j, branch, branch, bias[row.0], -1., 0.);
                                }
                            } else {
                                parts.stamp(
                                    j,
                                    branch,
                                    (s.p, s.n),
                                    v(s.p, s.n) / r / r,
                                    -1. / r / r,
                                    0.,
                                );
                            }
                        } else {
                            parts.stamp(
                                j,
                                (s.p, s.n),
                                (s.p, s.n),
                                v(s.p, s.n) / r / r,
                                -1. / r / r,
                                0.,
                            );
                        }
                    }
                }
                Device::Mutual {
                    branches,
                    inductances,
                    k,
                } => {
                    let j = parts.label(name, k);
                    couplings.push((j, branches, inductances, k));
                }
            }
        }
        for (j, (a, b), (la, lb), k) in couplings {
            let inductor = |b| {
                inductors
                    .get(&b)
                    .copied()
                    .ok_or_else(|| error("unknown coupled sensitivity inductor"))
            };
            let scale = la.sqrt() * lb.sqrt();
            for (param, dm) in [
                (j, scale),
                (inductor(a)?, 0.5 * k * scale / la),
                (inductor(b)?, 0.5 * k * scale / lb),
            ] {
                for (row, col) in [(a, b), (b, a)] {
                    parts.stamp(param, (row, GROUND), (col, GROUND), 0., 0., -dm);
                }
            }
        }
        for s in &mut parts.stamps {
            s.rows = (self.residual_row(s.rows.0), self.residual_row(s.rows.1));
        }
        if parts.labels.is_empty() {
            return Err(error("no supported named sensitivity parameters"));
        }
        Ok(parts)
    }

    fn sens_selector(&self, (p, n): Pair) -> Result<Vec<f64>> {
        if !self.core.tlines.is_empty() {
            return Err(error("Tline parameter sensitivity is unsupported"));
        }
        if !self.core.delay_taps.is_empty() {
            return Err(error(
                "transport delay (TD) parameter sensitivity is unsupported",
            ));
        }
        for device in &self.core.devices {
            device.0.check_sensitivity()?;
        }
        let mut h = vec![0.; self.core.init.len()];
        for (row, sign) in [(p, 1.), (n, -1.)] {
            if row != GROUND {
                *h.get_mut(row.0)
                    .ok_or_else(|| error("unknown sensitivity output row"))? += sign;
            }
        }
        Ok(h)
    }

    /// Derivatives of named SPICE element values at the settled DC operating
    /// point for a voltage pair or a branch-current row paired with ground. Linear circuits share one LU for primal and adjoint.
    pub fn dc_sensitivity(&self, output: Pair, backend: &Backend) -> Result<SensitivityTable> {
        let mut h = self.sens_selector(output)?;
        self.with_sweep_state(|c| {
            let mut work = vec![0.; h.len()];
            let (x, lu) = if !c.traits().nonlinear() && c.switches.is_empty() {
                let mut w = c.workspace.lock().unwrap();
                w.mode = EvalMode {
                    analysis: super::Analysis::Dc,
                    ..EvalMode::SAMPLE
                };
                w.stamp(c, 0., &c.core.init, Equation::Dc(DcTerms::CLEAN));
                let lu = factor(&w.matrix)?;
                let mut x = w.rhs.clone();
                lu.solve(&mut x, &mut work);
                (x, lu)
            } else {
                let x = c.operating_point(None, None, backend)?;
                let lu = factor(&c.jacobians(0., &x)?.0)?;
                (x, lu)
            };
            lu.solve_transpose(&mut h, &mut work);
            let parts = c.sens_partials(&x, false)?;
            let mut derivatives = vec![Z::default(); parts.labels.len()];
            for s in parts.stamps {
                derivatives[s.param].re += (voltage(&h, s.rows.0) - voltage(&h, s.rows.1)) * s.dc;
            }
            let y = Z::new(voltage(&x, output.0) - voltage(&x, output.1), 0.);
            Ok(SensitivityTable {
                parameters: parts.labels,
                points: vec![point(None, y, derivatives)?],
            })
        })
    }

    /// Derivatives of the complex phasor per named SPICE element unit at each
    /// frequency. Primal and plain-transpose adjoint use the same complex LU.
    pub fn ac_sensitivity(
        &self,
        frequencies: &[f64],
        output: Pair,
        backend: &Backend,
    ) -> Result<SensitivityTable> {
        if frequencies.is_empty() {
            return Err(error("empty sensitivity frequency grid"));
        }
        let selector: Vec<_> = self
            .sens_selector(output)?
            .into_iter()
            .map(|v| Z::new(v, 0.))
            .collect();
        let rhs = self.ac_rhs(None)?;
        self.with_lti(backend, |c, bias, matrix| {
            let parts = c.sens_partials(bias, true)?;
            let dc = if c.traits().nonlinear() {
                Some(factor(&c.jacobians(0., bias)?.0)?)
            } else {
                None
            };
            // Bias perturbations of native arenas use a single transaction.
            let workers = if c.traits().osdi { 1 } else { 20 };
            let points = matrix.parallel_sweep(frequencies, workers, |hz, lu, work| {
                let mut x = rhs.clone();
                lu.solve(&mut x, work);
                let mut h = selector.clone();
                lu.solve_transpose(&mut h, work);
                let omega = TAU * hz;
                let bias_dual = dc
                    .as_ref()
                    .map(|dc| c.sens_bias_dual(bias, dc, &x, &h, omega))
                    .transpose()?;
                let mut derivatives = vec![Z::default(); parts.labels.len()];
                for s in &parts.stamps {
                    let direct = s.drive - Z::new(s.g, omega * s.c) * difference(&x, s.control);
                    derivatives[s.param] += difference(&h, s.rows) * direct;
                    if let Some(dual) = &bias_dual {
                        derivatives[s.param] += difference(dual, s.rows) * s.dc;
                    }
                }
                point(Some(hz), difference(&x, output), derivatives)
            })?;
            Ok(SensitivityTable {
                parameters: parts.labels,
                points,
            })
        })
    }

    // Hessian symmetry gives (∂G/∂bias[j]) x = (D_x G)[:,j], likewise for C.
    // Two directional samples per nonzero real/imaginary direction suffice
    // regardless of parameter count. The real DC LU serves both adjoint RHS.
    fn sens_bias_dual(
        &self,
        bias: &[f64],
        dc: &GpLu,
        x: &[Z],
        h: &[Z],
        omega: f64,
    ) -> Result<Vec<Z>> {
        let mut gradient = vec![Z::default(); bias.len()];
        if self.core.devices.is_empty() && !self.traits().osdi {
            for d in &self.core.diodes {
                let v = voltage(bias, d.p) - voltage(bias, d.n);
                let mut curvature = if v / d.vt < 80. {
                    crate::device::diode_tangent(v, d.isat, d.vt).2 / d.vt
                } else {
                    0.
                };
                if let Some(b) = d.breakdown {
                    if -(b.bv + v) / d.vt < 80. {
                        curvature -= b.amplitude * b.shape(v, d.vt).1 / d.vt;
                    }
                }
                if curvature == 0. {
                    continue;
                }
                let weighted = difference(h, (self.residual_row(d.p), self.residual_row(d.n)))
                    * difference(x, (d.p, d.n))
                    * curvature;
                if d.p != GROUND {
                    gradient[d.p.0] -= weighted;
                }
                if d.n != GROUND {
                    gradient[d.n.0] += weighted;
                }
            }
        } else {
            let history = self.native_snapshot();
            for imag in [false, true] {
                let component = |v: Z| if imag { v.im } else { v.re };
                let norm = x.iter().map(|&v| component(v).abs()).fold(0., f64::max);
                if norm == 0. {
                    continue;
                }
                // Scale the direction to the local bias. Compare successive
                // centered derivatives to resolve curvature below that scale.
                let mut step = bias
                    .iter()
                    .zip(x)
                    .filter(|(_, u)| component(**u) != 0.)
                    .map(|(v, u)| v.abs().max(1.) / (component(*u).abs() / norm))
                    .fold(f64::INFINITY, f64::min)
                    * if self.traits().osdi {
                        f64::EPSILON.powf(0.2)
                    } else {
                        f64::EPSILON.cbrt()
                    };
                let sample = |sign: f64, step: f64| {
                    self.native_restore(&history)?;
                    let at = bias
                        .iter()
                        .zip(x)
                        .map(|(v, &u)| v + sign * step * (component(u) / norm))
                        .collect::<Vec<_>>();
                    self.ac_jacobians(0., &at)
                };
                let mut previous: Option<Vec<Z>> = None;
                let mut previous_extrapolated: Option<Vec<Z>> = None;
                for refinement in 0..24 {
                    let (gp, cp) = sample(1., step)?;
                    let (gm, cm) = sample(-1., step)?;
                    let mut estimate = vec![Z::default(); bias.len()];
                    for (plus, minus, weight) in
                        [(&gp, &gm, Z::new(1., 0.)), (&cp, &cm, Z::new(0., omega))]
                    {
                        let scale = if imag {
                            Z::new(0., 1.) * weight
                        } else {
                            weight
                        };
                        for (r, &dual) in h.iter().enumerate() {
                            let weight = dual * scale;
                            // Charge may omit numeric zero slots in just one sample.
                            let mut a = plus.row(r).iter().peekable();
                            let mut b = minus.row(r).iter().peekable();
                            while a.peek().is_some() || b.peek().is_some() {
                                let col = a
                                    .peek()
                                    .map_or(usize::MAX, |e| e.0)
                                    .min(b.peek().map_or(usize::MAX, |e| e.0));
                                let hi = a.next_if(|e| e.0 == col).map_or(0., |e| e.1);
                                let lo = b.next_if(|e| e.0 == col).map_or(0., |e| e.1);
                                estimate[col] -= weight * (((hi - lo) / (2. * step)) * norm);
                            }
                        }
                    }
                    if let Some(coarse) = &previous {
                        // Cancel the leading O(step^2) curvature error before
                        // further refinement magnifies noise in compact models.
                        let extrapolated: Vec<_> = estimate
                            .iter()
                            .zip(coarse)
                            .map(|(&fine, &old)| fine + (fine - old) * (1. / 3.))
                            .collect();
                        let close = |a: &[Z], b: &[Z]| {
                            a.iter().zip(b).all(|(a, b)| {
                                (*a - *b).abs() <= 1e-6 * a.abs().max(b.abs()) + 1e-14
                            })
                        };
                        if close(&estimate, coarse)
                            || previous_extrapolated
                                .as_ref()
                                .is_some_and(|old| close(&extrapolated, old))
                        {
                            for (sum, value) in gradient.iter_mut().zip(extrapolated) {
                                *sum += value;
                            }
                            break;
                        }
                        previous_extrapolated = Some(extrapolated);
                    }
                    if refinement == 23 {
                        return Err(error(
                            "nonlinear bias sensitivity difference did not converge",
                        ));
                    }
                    previous = Some(estimate);
                    step *= 0.5;
                }
            }
            self.native_restore(&history)?;
        }
        let mut re = gradient.iter().map(|z| z.re).collect::<Vec<_>>();
        let mut im = gradient.iter().map(|z| z.im).collect::<Vec<_>>();
        let mut work = vec![0.; bias.len()];
        dc.solve_transpose(&mut re, &mut work);
        dc.solve_transpose(&mut im, &mut work);
        Ok(re.into_iter().zip(im).map(|(r, i)| Z::new(r, i)).collect())
    }
}

fn point(frequency_hz: Option<f64>, output: Z, derivatives: Vec<Z>) -> Result<SensitivityPoint> {
    if !output.is_finite() || derivatives.iter().any(|z| !z.is_finite()) {
        return Err(error("non-finite sensitivity result"));
    }
    Ok(SensitivityPoint {
        frequency_hz,
        output,
        derivatives,
    })
}
