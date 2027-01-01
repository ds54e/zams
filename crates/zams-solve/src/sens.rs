//! Operating-point and phasor sensitivities of flattened element parameters.
use super::lti::SWEEP_CHUNKS;
use super::osdi::{ArenaRecipe, InstanceBinding};
use super::{voltage, Circuit, CircuitBuilder, DcTerms, Equation, EvalMode, Node, Source, GROUND};
use crate::dae_ir::adjoint::{self as dae_adjoint, reactive, AcBranch, DcRhs};
use crate::dae_ir::lower::{try_lower_circuit, LoweredCircuit};
use crate::device::{DiodeCapacitance, TransistorSensitivity};
use crate::linear::{row_divisor, Backend, Csc, Matrix};
use crate::sparse_lu::{CscPattern, SparseLuBackend};
use crate::{adjoint::AdjointLu, error, Complex64 as Z, Result};
use std::borrow::Cow;
use std::f64::consts::TAU;
use std::sync::Arc;
use zams_osdi::{abi, OsdiArena, OsdiError, ParamScope};

mod ac_mismatch;
pub use ac_mismatch::*;
mod ac_ratio;
pub use ac_ratio::*;
mod dc_mismatch;
pub use dc_mismatch::*;

mod mutual;

mod stb_mismatch;
pub use stb_mismatch::*;

mod noise;
mod transient;

mod wire;

impl crate::SpiceDeck {
    /// Nominal card value and d(stamp)/d(card) for a folded primitive.
    /// Resistor-aware solvers already apply the R axis during assembly.
    pub fn sensitivity_axis(&self, e: &crate::SpiceElement) -> Result<Option<(f64, f64)>> {
        if let Some(card) = self.parameterized_storage(e)? {
            return Ok(Some((card.nominal, card.scale)));
        }
        let m = e.multiplier;
        if m == 1. {
            return Ok(None);
        }
        let number = crate::expr::stamp_number;
        Ok(match (e.kind, e.args.as_slice()) {
            // A scalar current is stored as the total of all copies.
            // Waveforms have separate bias, amplitude and phase axes.
            ('i', [v]) | ('c', [v, ..]) | ('g', [v]) | ('f', [_, v]) => Some((number(v)? / m, m)),
            ('i', [dc, v]) if dc == "dc" => Some((number(v)? / m, m)),
            ('r' | 'l', [v, ..]) | ('h', [_, v]) => Some((number(v)? * m, m.recip())),
            _ => None,
        })
    }
}

type Entry = (String, Device);
#[derive(Clone, Debug)]
enum Passive {
    R(usize, f64, f64),
    C(usize),
}

// In a sensitivity circuit the source and its series impedance share a KVL row.
#[derive(Clone, Debug)]
pub(super) struct SeriesPort {
    pub name: String,
    pub row: Node,
    pub z0: f64,
    pub kelvin: f64,
}

// Keep card order even when a native or controlled device separates
// passive runs. Most analyses never request the owned sensitivity list.
#[derive(Clone, Debug, Default)]
pub(super) struct Devices {
    #[cfg(test)]
    trace: Arc<std::sync::Mutex<SensTrace>>,
    // Reporting order is independent of the numerical device indices.
    pub(super) card: Option<usize>,
    ordinals: Vec<usize>,
    other: Vec<Entry>,
    names: String,
    rc: Vec<(usize, usize, Passive)>,
    all: std::sync::OnceLock<Vec<Entry>>,
    // The device objects already live in typed Core arrays. Keep only the
    // flattened names, indexed in the same assembly order as those arrays.
    bjts: Vec<String>,
    jfets: Vec<String>,
    tlines: Vec<String>,
    pub(super) ports: Vec<SeriesPort>,
}
impl Devices {
    pub(super) fn reserve(&mut self, n: usize) {
        self.other.reserve(n);
    }
    fn in_card_order(&self) -> impl Iterator<Item = &Entry> {
        let entries = self.expanded();
        let mut order: Vec<_> = (0..entries.len()).collect();
        order.sort_by_key(|&i| self.ordinals[i]);
        order.into_iter().map(|i| &entries[i])
    }

    pub(super) fn push(&mut self, e: Entry) {
        self.ordinals.push(self.card.unwrap_or(usize::MAX));
        if let Some(all) = self.all.get_mut() {
            all.push(e)
        } else {
            self.other.push(e)
        }
    }
    fn passive(&mut self, name: &str, d: Passive) {
        self.ordinals.push(self.card.unwrap_or(usize::MAX));
        if let Some(all) = self.all.get_mut() {
            all.push((name.into(), d.device()));
            return;
        }
        self.names.push_str(name);
        self.rc.push((self.other.len(), self.names.len(), d));
    }
    // Stable device indices even after lazy expansion of passive runs.
    pub(super) fn non_passives(&self) -> &[Entry] {
        &self.other
    }
    pub(super) fn ordinary(&self) -> &[Entry] {
        self.all.get().unwrap_or(&self.other)
    }
    pub(super) fn ordinary_mut(&mut self) -> &mut [Entry] {
        self.all.get_mut().unwrap_or(&mut self.other)
    }
    fn expanded(&self) -> &Vec<Entry> {
        if self.rc.is_empty() {
            return &self.other;
        }
        self.all.get_or_init(|| {
            let mut out = Vec::with_capacity(self.rc.len() + self.other.len());
            let mut offset = 0;
            let mut first = 0;
            for &(pos, end, ref d) in &self.rc {
                out.extend_from_slice(&self.other[first..pos]);
                first = pos;
                out.push((self.names[offset..end].into(), d.device()));
                offset = end;
            }
            out.extend_from_slice(&self.other[first..]);
            out
        })
    }
}
impl Passive {
    fn device(&self) -> Device {
        match *self {
            Self::R(i, r, s) => Device::Resistor(i, r, s),
            Self::C(i) => Device::Capacitor(i),
        }
    }
}
impl std::ops::Deref for Devices {
    type Target = Vec<Entry>;
    fn deref(&self) -> &Self::Target {
        self.expanded()
    }
}
impl<'a> IntoIterator for &'a Devices {
    type Item = &'a Entry;
    type IntoIter = std::slice::Iter<'a, Entry>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
impl<'a> IntoIterator for &'a mut Devices {
    type Item = &'a mut Entry;
    type IntoIter = std::slice::IterMut<'a, Entry>;
    fn into_iter(self) -> Self::IntoIter {
        self.expanded();
        self.ordinary_mut().iter_mut()
    }
}

fn card_name<'a>(names: &'a [String], kind: &str, index: usize) -> Cow<'a, str> {
    match names.get(index) {
        Some(name) if !name.is_empty() => Cow::Borrowed(name),
        _ => Cow::Owned(format!("{kind}[{index}]")),
    }
}

type Pair = (Node, Node);

// Keep native fatal-error prefixes and the solver's original diagnostic.
fn with_context(
    mut e: crate::api::AmsError,
    context: std::fmt::Arguments<'_>,
) -> crate::api::AmsError {
    if let crate::api::AmsError::ProtocolViolation(message) = &mut e {
        message.push_str(&format!(" ({context})"));
    }
    e
}

#[derive(Clone)]
struct AcExperiment {
    output: Pair,
    selector: Vec<Z>,
    rhs: Vec<Z>,
}

#[derive(Default)]
struct BiasScratch {
    gradient: Vec<Z>,
    re: Vec<f64>,
    im: Vec<f64>,
    work: Vec<f64>,
}

impl BiasScratch {
    fn save_rhs(&mut self) {
        self.re.clear();
        self.im.clear();
        self.re.extend(self.gradient.iter().map(|v| v.re));
        self.im.extend(self.gradient.iter().map(|v| v.im));
    }

    fn solve(&mut self, dc: &AdjointLu, hz: f64) -> Result<()> {
        self.save_rhs();
        let BiasScratch {
            gradient,
            re,
            im,
            work,
        } = self;
        dc.solve_transpose(re, work)?;
        dc.solve_transpose(im, work)?;
        for ((z, &r), &i) in gradient.iter_mut().zip(re.iter()).zip(im.iter()) {
            *z = Z::new(r, i);
            if !z.is_finite() {
                return Err(error(format!("non-finite AC bias adjoint at {hz} Hz")));
            }
        }
        Ok(())
    }
}

struct AcResults<T> {
    parameters: Vec<(String, f64)>,
    points: Vec<T>,
}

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

/// Assembly indices of the channel and any extrinsic drain/source resistors.
#[derive(Clone, Debug)]
pub(super) struct Mos1Stamps {
    pub channel: usize,
    /// Surface potential before the operating-temperature adjustment to VTO.
    pub nominal_phi: f64,
    pub junctions: usize,
    pub drain_junctions: usize,
    pub series: std::ops::Range<usize>,
}

#[derive(Clone, Copy, Debug)]
pub(super) enum SourceBias {
    Independent,
    FileLevel,
    ExternalSamples,
}

#[derive(Clone, Debug)]
pub(super) enum Device {
    Resistor(usize, f64, f64),
    DiodeSeries(usize, f64),
    Capacitor(usize),
    Inductor(usize),
    Source {
        index: usize,
        polar: Option<(f64, f64)>,
        bias_axis: SourceBias,
    },
    Diode {
        index: usize,
        cap: DiodeCapacitance,
    },
    FoundryDiode(Arc<FoundryDiode>),
    Switch(usize),
    Mos1(
        std::sync::Arc<crate::Mos1>,
        Option<std::sync::Arc<crate::device::MeyerGate>>,
        Mos1Stamps,
    ),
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

#[derive(Debug)]
pub(super) struct FoundryDiode {
    pub model: crate::DiodeModel,
    pub kelvin: f64,
    pub junctions: Vec<Pair>,
}

impl CircuitBuilder {
    /// Complete a named voltage branch with the port's series impedance.
    /// Its one-sided voltage noise is 4 k T Z0 on the same KVL row.
    pub fn sens_port_impedance(
        &mut self,
        name: &str,
        row: Node,
        z0: f64,
        kelvin: f64,
    ) -> Result<()> {
        super::check_port_temperature(kelvin)?;
        if !z0.is_finite() || z0 <= 0. {
            return Err(error("invalid RF reference impedance"));
        }
        let branch = (row, GROUND);
        self.add_voltage_control(row, row, GROUND, z0)?;
        self.record_sens_gain(&format!("{name}.z0"), branch, branch, z0, true)?;
        self.sens_devices.ports.push(SeriesPort {
            name: name.into(),
            row,
            z0,
            kelvin,
        });
        Ok(())
    }

    /// Register a named source supplied by a front end. Preserve the declared
    /// phase in degrees even when the magnitude is zero. Externally supplied
    /// PWL samples have no independent DC parameter.
    pub fn record_sens_source(&mut self, name: &str, polar: Option<(f64, f64)>) -> Result<()> {
        self.register_source_axes(name, polar, SourceBias::ExternalSamples)
    }

    /// A file card exposes its operating level in DC sensitivity tables.
    /// Its waveform has no independent bias axis for AC sensitivity.
    pub fn record_sens_file_source(&mut self, name: &str, polar: Option<(f64, f64)>) -> Result<()> {
        self.register_source_axes(name, polar, SourceBias::FileLevel)
    }

    fn register_source_axes(
        &mut self,
        name: &str,
        polar: Option<(f64, f64)>,
        pwl: SourceBias,
    ) -> Result<()> {
        let source = self
            .named_sources
            .get(&name.to_ascii_lowercase())
            .ok_or_else(|| error("unknown sensitivity source"))?;
        if polar.is_some_and(|(mag, phase)| !mag.is_finite() || !phase.is_finite()) {
            return Err(error("invalid AC source sensitivity"));
        }
        let index = source.index;
        let bias_axis = match self.sources[index].2 {
            Source::Pwl(_) | Source::RepeatingPwl(_) => pwl,
            _ => SourceBias::Independent,
        };
        self.sens_devices.push((
            name.into(),
            Device::Source {
                index,
                polar,
                bias_axis,
            },
        ));
        Ok(())
    }

    /// Register the on and off resistances of a switch in either formulation.
    pub fn record_sens_switch(&mut self, name: &str, index: usize) -> Result<()> {
        if index >= self.switches.len() {
            return Err(error("unknown sensitivity switch"));
        }
        self.sens_devices.push((name.into(), Device::Switch(index)));
        Ok(())
    }

    /// Restore card values for resistors reduced to scalar stamps by a front end.
    pub fn set_resistor_nominals(
        &mut self,
        values: &std::collections::BTreeMap<String, (f64, f64)>,
    ) {
        if values.is_empty() {
            return;
        }
        for (name, device) in &mut self.sens_devices {
            if let Device::Resistor(_, nominal, scale) = device {
                if let Some(&(v, factor)) = values.get(name) {
                    *nominal = v;
                    *scale = factor;
                }
            }
        }
    }

    pub(crate) fn record_sens_resistor(&mut self, name: &str, nominal: f64, scale: f64) {
        self.sens_devices
            .passive(name, Passive::R(self.resistors.len() - 1, nominal, scale));
    }

    pub(crate) fn record_sens_primitive(
        &mut self,
        name: &str,
        kind: char,
        polar: Option<(f64, f64)>,
    ) {
        let device = match kind {
            'r' => return self.record_sens_resistor(name, self.resistors.last().unwrap().2, 1.),
            'c' => {
                return self
                    .sens_devices
                    .passive(name, Passive::C(self.capacitors.len() - 1))
            }
            'l' => Device::Inductor(self.inductors.len() - 1),
            'q' | 'j' | 't' => {
                let (names, count) = match kind {
                    'q' => (&mut self.sens_devices.bjts, self.bjts.len()),
                    'j' => (&mut self.sens_devices.jfets, self.jfets.len()),
                    _ => (&mut self.sens_devices.tlines, self.tlines.len()),
                };
                if let Some(index) = count.checked_sub(1) {
                    names.resize_with(index, String::new);
                    names.push(name.into());
                }
                return;
            }
            's' | 'w' => Device::Switch(self.switches.len() - 1),
            'm' | 'n' => {
                let Some(InstanceBinding::Osdi(index)) = self.libraries.last_instance else {
                    return;
                };
                Device::Osdi(index)
            }
            'v' | 'i' => Device::Source {
                index: self.sources.len() - 1,
                polar,
                bias_axis: SourceBias::Independent,
            },
            _ => return,
        };
        self.sens_devices.push((name.into(), device));
    }

    pub(crate) fn record_foundry_diode(
        &mut self,
        name: &str,
        model: crate::DiodeModel,
        kelvin: f64,
    ) {
        let Some(super::DiodeInstance::Foundry { junctions, .. }) = self.diode_instances.last()
        else {
            unreachable!("expected a just-stamped foundry diode")
        };
        let junctions = junctions
            .clone()
            .map(|i| {
                let nodes = self.devices[i].0.nodes();
                (nodes[0], nodes[1])
            })
            .collect();
        self.sens_devices.push((
            name.into(),
            Device::FoundryDiode(Arc::new(FoundryDiode {
                model,
                kelvin,
                junctions,
            })),
        ));
    }

    pub(crate) fn record_sens_diode(&mut self, name: &str, cap: DiodeCapacitance) {
        let d = self.diodes.last().unwrap();
        if let Some(i) = d.series_resistor {
            self.sens_devices
                .push((format!("{name}.rs"), Device::DiodeSeries(i, d.area)));
        }
        self.sens_devices.push((
            name.into(),
            Device::Diode {
                index: self.diodes.len() - 1,
                cap,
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
    /// Build checks each K card and the complete winding groups before assembly.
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

// One local derivative stamp. The DC RHS is -∂F/∂p at the operating point.
// The AC RHS is ∂b/∂p - (∂G/∂p + jω ∂C/∂p) x_ac.
#[derive(Default)]
pub(super) struct Partials {
    pub(super) labels: Vec<(String, f64)>,
    pub(super) stamps: Vec<Stamp>,
    // Branin propagation depends on frequency and cannot be folded into G+sC.
    lines: Vec<(usize, [usize; 2])>,
}
pub(super) struct Stamp {
    pub(super) param: usize,
    pub(super) rows: Pair,
    pub(super) control: Pair,
    dc: DcRhs,
    resistance: Option<f64>,
    drive: Z,
    pub(super) g: f64,
    pub(super) c: f64,
}
impl Stamp {
    pub(super) fn dc_rhs(&self) -> f64 {
        self.dc.value()
    }

    fn ac_branch(&self) -> AcBranch {
        let pins = |(p, n): Pair| [p.0, n.0];
        AcBranch {
            rows: pins(self.rows),
            control: pins(self.control),
            dc: self.dc,
            resistance: self.resistance,
            g: self.g,
            c: self.c,
            drive: self.drive,
        }
    }

    fn ac_matrix(&self, h: &[Z], x: &[Z], hz: f64) -> Z {
        self.ac_branch().ac_matrix(h, x, hz)
    }

    fn ac_bias(&self, dual: &[Z]) -> Z {
        self.ac_branch().ac_bias(dual)
    }
}
impl Partials {
    fn route_rows(&mut self, circuit: &Circuit) {
        for stamp in &mut self.stamps {
            stamp.rows = (
                circuit.residual_row(stamp.rows.0),
                circuit.residual_row(stamp.rows.1),
            );
        }
    }

    fn dc_derivatives(&self, lambda: &[f64]) -> Result<Vec<f64>> {
        self.dc_columns(lambda, |v| v)
    }

    // Fill either a scalar mismatch vector or the real lanes of the final
    // phasor table directly, preserving the contribution order per column.
    fn dc_columns<T: Default + Clone>(
        &self,
        lambda: &[f64],
        real: fn(&mut T) -> &mut f64,
    ) -> Result<Vec<T>> {
        let mut derivatives = vec![T::default(); self.labels.len()];
        dae_adjoint::project_branches(
            lambda,
            self.stamps.iter().map(|s| {
                let (p, n) = s.rows;
                (s.param, [p.0, n.0], s.dc)
            }),
            &mut derivatives,
            real,
        );
        for ((label, value), d) in self.labels.iter().zip(&mut derivatives) {
            let d = real(d);
            // Ideal isolation has limiting d(1/R)/dR = 0 in either state.
            let open = *value == f64::INFINITY && label.ends_with(".roff") && *d == 0.;
            if (!value.is_finite() && !open) || !d.is_finite() {
                return Err(error(format!(
                    "non-finite DC sensitivity for {label} (nominal={value:e})"
                )));
            }
        }
        Ok(derivatives)
    }

    fn label(&mut self, name: &str, value: f64) -> usize {
        self.labels.push((name.into(), value));
        self.labels.len() - 1
    }
    fn stamp(&mut self, param: usize, rows: Pair, control: Pair, dc: f64, g: f64, c: f64) {
        self.stamps.push(Stamp {
            param,
            rows,
            control,
            dc: DcRhs::new(dc, 1.),
            resistance: None,
            drive: Z::default(),
            g,
            c,
        });
    }

    // Differentiate the integrated loop equation as well as each
    // independent dynamic KVL. The derivative of the arbitrary row scaling
    // multiplies a zero residual and drops out.
    fn flux(
        &mut self,
        circuit: &Circuit,
        bias: &[f64],
        param: usize,
        row: Node,
        col: Node,
        dl: f64,
    ) {
        let loops = &circuit.core.flux_loops;
        if !loops.contains_key(&row) {
            self.stamp(param, (row, GROUND), (col, GROUND), 0., 0., -dl);
        }
        for (&chord, gauge) in loops {
            let sign = if chord == row {
                1.
            } else if gauge.tree == row {
                -gauge.sign
            } else {
                continue;
            };
            let g = sign * gauge.scale * dl;
            self.stamp(
                param,
                (chord, GROUND),
                (col, GROUND),
                -g * bias[col.0],
                g,
                0.,
            );
        }
    }

    fn device_stamp(&mut self, param: usize, nodes: &[Node], stamp: &crate::LocalStamp, ac: bool) {
        for (r, &row) in nodes.iter().enumerate() {
            if row == GROUND {
                continue;
            }
            if stamp.f[r] != 0. {
                self.stamp(param, (row, GROUND), (GROUND, GROUND), -stamp.f[r], 0., 0.);
            }
            if ac {
                for (k, &col) in nodes.iter().enumerate() {
                    let i = r * nodes.len() + k;
                    let (g, c) = (stamp.jf[i], stamp.jq[i]);
                    if col != GROUND && (g != 0. || c != 0.) {
                        self.stamp(param, (row, GROUND), (col, GROUND), 0., g, c);
                    }
                }
            }
        }
    }

    fn resistance(
        &mut self,
        param: usize,
        rows: Pair,
        terminals: Pair,
        dv: f64,
        r: f64,
    ) -> Result<()> {
        let (name, nominal) = &self.labels[param];
        if !(r != 0. && r.is_finite() && *nominal != 0. && nominal.is_finite()) {
            return Err(error(format!(
                "invalid sensitivity resistance for {name} (nominal={nominal:e})"
            )));
        }
        // Contract (Δλ / R_card) * (ΔV / R) so a tiny R need not produce
        // an unrepresentable DC stamp. R_card includes the diode area factor.
        self.stamps.push(Stamp {
            param,
            rows,
            control: terminals,
            dc: DcRhs::new(dv / r, *nominal),
            resistance: Some(r),
            drive: Z::default(),
            g: -1. / r / nominal,
            c: 0.,
        });
        Ok(())
    }
}

fn value(x: &[Z], node: Node) -> Z {
    if node == GROUND {
        Z::default()
    } else {
        x[node.0]
    }
}
pub(super) fn difference(x: &[Z], (p, n): Pair) -> Z {
    value(x, p) - value(x, n)
}

pub(super) struct ParameterPair {
    pub(super) plus: OsdiArena,
    pub(super) minus: OsdiArena,
    pub(super) span: f64,
}

// Richardson extrapolation needs distinct, finite fine and coarse samples.
// Keep the micron reference at zero for W/L. A relative step alone can
// round to zero for subnormals. Explicit mismatch steps are never resized.
fn parameter_step(value: f64) -> f64 {
    let scale = if value == 0. { 1e-6 } else { value.abs() };
    (scale * f64::EPSILON.powf(0.2)).max(f64::MIN_POSITIVE)
}

fn parameter_bounds(label: &str, value: f64, step: f64) -> Result<(f64, f64, f64)> {
    let (hi, lo) = (value + step, value - step);
    let span = hi - lo;
    if !(lo < value && value < hi && span.is_normal()) {
        return Err(error(format!(
            "invalid parameter sensitivity step for {label} (nominal={value:e}, step={step:e})"
        )));
    }
    Ok((hi, lo, span))
}

pub(crate) struct ParameterStencil<const EXTRAPOLATE: bool = true> {
    gmin: f64,
    center: OsdiArena,
    reference: OsdiArena,
    pub(super) fine: ParameterPair,
    pub(super) coarse: Option<ParameterPair>,
    pub(super) label: String,
    pub(super) value: f64,
}

pub(super) struct DiodePartial {
    pub(super) rhs: f64,
    pub(super) q: f64,
    g: f64,
    c: f64,
}

// Fixed-bias capacitance slopes shared by the two RF adjoints. TT also
// stores charge on the noiseless GMIN shunt inside the series resistance.
pub(super) fn diode_capacitance_partials(
    d: &super::Diode,
    cap: DiodeCapacitance,
    v: f64,
    g: f64,
) -> impl Iterator<Item = (&'static str, f64, f64)> {
    let area = d.area;
    (cap.tt != 0.)
        .then(|| ("tt", cap.tt, g + d.gmin_cap / cap.tt))
        .into_iter()
        .chain(
            cap.nominal_partials(v, d.cap_scale.as_deref())
                .into_iter()
                .flatten()
                .map(move |(axis, value, _, dc)| (axis, value, area * dc)),
        )
}

// Fixed-voltage derivatives of (-I, G) with respect to nominal IS and VT.
fn conduction_partials(
    d: &super::Diode,
    dv: f64,
    breakdown: Option<crate::device::Breakdown>,
    level_one: bool,
) -> [(f64, f64); 2] {
    let reverse = level_one && dv < -3. * d.vt;
    // Differentiate a single physical junction, excluding avalanche here
    // because its calibration also depends on the model parameters.
    let (_, mut current, mut g) =
        crate::device::junction_tangent(dv, d.unit_isat, d.vt, None, level_one);
    // In the reverse continuation g is proportional to VT^3 / V^4.
    let z = if reverse { -4. } else { dv / d.vt };
    let dg_dis = g / d.nominal_is;
    // VT(T) scales with nominal VT. The exponent in IS(T)
    // also varies inversely with that same nominal parameter.
    let dg_dvt = -g * (1. + z + d.log_is_scale) / d.nominal_vt;
    let mut rhs_is = -current / d.nominal_is;
    let mut rhs_vt = (g * dv + current * d.log_is_scale) / d.nominal_vt;
    let (mut conductance_is, mut conductance_vt) = (dg_dis, dg_dvt);
    if let Some(b) = breakdown {
        if level_one || b.unshifted {
            // Differentiate the excess avalanche current, including
            // the onset shift and the constant-slope continuation.
            let [di, dt] = b.onset_partials;
            let shift_vt = dt - di * d.log_is_scale;
            if let Some((over, i_rev, g_rev)) = b.excess_tangent(dv, d.unit_isat, d.vt) {
                let z = over / d.vt;
                let slope = if z < crate::device::AVALANCHE_LIMIT {
                    g_rev
                } else {
                    0.
                };
                rhs_is += (i_rev - g_rev * di) / d.nominal_is;
                conductance_is += (g_rev - slope * di / d.vt) / d.nominal_is;
                rhs_vt -= (g_rev * (over + shift_vt) + i_rev * d.log_is_scale) / d.nominal_vt;
                conductance_vt -=
                    (g_rev * (1. + d.log_is_scale) + slope * (z + shift_vt / d.vt)) / d.nominal_vt;
                current -= i_rev;
                g += g_rev;
            }
            if let Some((direct, w, dw)) = b.handover(level_one, d.vt) {
                let (_, id, gd) =
                    crate::device::junction_tangent(dv, d.unit_isat, d.vt, Some(direct), false);
                let [is, vt] = conduction_partials(d, dv, Some(direct), false);
                // Product rule for w(onset / VT).
                let mix = |(r, c): (f64, f64), rhs, conductance, dx| {
                    (
                        (1. - w) * r + w * rhs + (id - current) * dw * dx,
                        (1. - w) * c + w * conductance + (g - gd) * dw * dx,
                    )
                };
                let dx_is = di / d.vt / d.nominal_is;
                let dx_vt = (shift_vt - b.bv) / d.vt / d.nominal_vt;
                return [
                    mix(is, rhs_is, conductance_is, dx_is),
                    mix(vt, rhs_vt, conductance_vt, dx_vt),
                ];
            }
        } else if b.amplitude > 0. {
            // Differentiate the calibrated amplitude as well as the
            // avalanche exponential before forming the TT charge derivatives.
            let (shape, slope) = b.shape(dv, d.vt);
            let u = -b.bv / d.vt;
            let z = -(b.bv + dv) / d.vt;
            let amplitude_is = -d.unit_isat / d.nominal_is;
            let amplitude_log_vt = d.unit_isat * d.log_is_scale
                - b.ibv / b.normalization * (u * b.zero_exp / b.normalization);
            let shape_log_vt = -u * b.zero_exp + z * (slope * d.vt);
            let slope_log_vt = -slope
                * (1.
                    + if z < crate::device::AVALANCHE_LIMIT {
                        z
                    } else {
                        0.
                    });
            rhs_is -= shape * amplitude_is;
            conductance_is += slope * amplitude_is;
            rhs_vt -= (amplitude_log_vt * shape + b.amplitude * shape_log_vt) / d.nominal_vt;
            conductance_vt +=
                (amplitude_log_vt * slope + b.amplitude * slope_log_vt) / d.nominal_vt;
        }
    }
    [(rhs_is, conductance_is), (rhs_vt, conductance_vt)]
}

pub(super) fn diode_partials(
    d: &super::Diode,
    dv: f64,
    cap: DiodeCapacitance,
) -> impl Iterator<Item = (&'static str, f64, DiodePartial)> {
    let tt = cap.tt;
    let area = d.area;
    let stored = |v| if tt == 0. { 0. } else { tt * v };
    let [(rhs_is, conductance_is), (rhs_vt, conductance_vt)] =
        conduction_partials(d, dv, d.breakdown, d.level_one);
    let scaled = |rhs: f64, g: f64| DiodePartial {
        rhs: d.copies * rhs,
        q: d.copies * stored(-rhs),
        g: d.copies * g,
        c: d.copies * stored(g),
    };
    [
        ("is", d.nominal_is, scaled(rhs_is, conductance_is)),
        ("vt", d.nominal_vt, scaled(rhs_vt, conductance_vt)),
    ]
    .into_iter()
    .chain(
        cap.nominal_partials(dv, d.cap_scale.as_deref())
            .into_iter()
            .flatten()
            .map(move |(name, value, q, c)| {
                (
                    name,
                    value,
                    DiodePartial {
                        rhs: 0.,
                        g: 0.,
                        q: q * area,
                        c: c * area,
                    },
                )
            }),
    )
}

impl<const EXTRAPOLATE: bool> ParameterStencil<EXTRAPOLATE> {
    fn new(
        recipe: &ArenaRecipe,
        nominal: &OsdiArena,
        scope: ParamScope,
        axis: &str,
        label: String,
        step: Option<f64>,
        gmin: f64,
    ) -> Result<Self> {
        let mut base = recipe.clone();
        base.common_mode = None;
        let mut reference = base.build()?;
        let value = match scope {
            ParamScope::Instance => {
                let id = nominal
                    .real_instance_param_id(axis)
                    .map_err(super::native_error)?;
                match recipe
                    .instance
                    .iter()
                    .rev()
                    .find(|(key, _)| nominal.real_instance_param_id(key).ok() == Some(id))
                {
                    Some((_, v)) => *v,
                    None => reference
                        .get_real_param(scope, axis)
                        .map_err(super::native_error)?,
                }
            }
            ParamScope::Model => {
                let default = reference
                    .get_real_param(scope, axis)
                    .map_err(super::native_error)?;
                recipe.model_axis_value(axis, default)?
            }
        };
        let step = step.unwrap_or_else(|| parameter_step(value));
        let fine = parameter_bounds(&label, value, step)?;
        let coarse = EXTRAPOLATE
            .then(|| parameter_bounds(&label, value, 2. * step))
            .transpose()?;
        if coarse.is_some_and(|(hi, lo, _)| hi <= fine.0 || lo >= fine.1) {
            return Err(error(format!(
                "indistinguishable sensitivity steps for {label} (nominal={value:e}, step={step:e})"
            )));
        }
        let build = |v| {
            let arena = match scope {
                ParamScope::Instance => {
                    let mut side = base.clone();
                    side.instance.make_mut().push((axis.into(), v));
                    side.build()?
                }
                ParamScope::Model => {
                    let mut b = base.configure_model()?;
                    b.set_real_param(scope, axis, v)
                        .map_err(super::native_error)?;
                    base.setup(b)?
                }
            };
            if arena.collapsed_pairs() != nominal.collapsed_pairs()
                || arena.scatter().node_mapping != nominal.scatter().node_mapping
                || arena.scatter().local_to_external != nominal.scatter().local_to_external
            {
                return Err(error(format!(
                    "parameter sensitivity changes node collapse for {label}"
                )));
            }
            Ok(arena)
        };
        let shadow =
            |v| build(v).map_err(|e| with_context(e, format_args!("sensitivity {label}={v:e}")));
        let centered = |(hi, lo, span)| -> Result<_> {
            Ok(ParameterPair {
                plus: shadow(hi)?,
                minus: shadow(lo)?,
                span,
            })
        };
        Ok(Self {
            gmin,
            center: shadow(value)?,
            reference,
            fine: centered(fine)?,
            coarse: coarse.map(centered).transpose()?,
            label,
            value,
        })
    }

    // Writing even the nominal value can change $param_given or apply setup's
    // unit conversion twice. Compare native stamps at the actual local bias.
    pub(super) fn check_center(&mut self, local: &[f64], time: f64, flags: u32) -> Result<()> {
        let center = self
            .center
            .eval_dae_with_gmin(local, time, flags, self.gmin, true)
            .map_err(super::native_error)?;
        let nominal = self
            .reference
            .eval_dae_with_gmin(local, time, flags, self.gmin, true)
            .map_err(super::native_error)?;
        let matches = |a: &[f64], b: &[f64]| {
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.is_finite() && x == y)
        };
        if !matches(center.f, nominal.f)
            || !matches(center.jr, nominal.jr)
            || (flags & (abi::ANALYSIS_AC | abi::ANALYSIS_TRAN) != 0
                && !matches(center.jq, nominal.jq))
            || (flags & abi::ANALYSIS_TRAN != 0 && !matches(center.q, nominal.q))
        {
            return Err(error(format!(
                "parameter sensitivity axis {} changes nominal device behavior when explicitly set. Specify an explicit value on the card",
                self.label
            )));
        }
        Ok(())
    }
}

// A test can independently check dispatch and compare the same circuit
// with lowering disabled, including sweeps running on multiple threads.
#[cfg(test)]
#[derive(Debug, Default)]
struct SensTrace {
    force_legacy: bool,
    dc_threads: usize,
    ac_solves: (usize, usize),
}

struct DcTableIr {
    lowered: LoweredCircuit,
    #[cfg(test)]
    trace: Arc<std::sync::Mutex<SensTrace>>,
}

// The perturbations change the residual at fixed bias. Every parameter
// uses this same Jacobian, even when the nominal RHS is identically zero.
// Check its rank independently of the RHS after equilibrating the mixed
// KCL/KVL units. Powers of two keep the scaling exact for normal values.
fn dc_solve_many(
    matrix: &Matrix,
    rhs: &[f64],
    bias: Option<Vec<f64>>,
    mut lambda: Vec<f64>,
    extra: &mut [Vec<f64>],
    workers: usize,
    ir: Option<DcTableIr>,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = matrix.dim();
    let mut a = Csc::from(matrix);
    let mut rows = vec![0_f64; n];
    for (&i, &v) in a.row_indices.iter().zip(&a.values) {
        if !v.is_finite() {
            return Err(error(format!("non-finite Jacobian entry at row {i}")));
        }
        rows[i] = rows[i].max(v.abs());
    }
    for (d, &b) in rows.iter_mut().zip(rhs) {
        *d = row_divisor(*d);
        // Rounding the row maximum down to a power of two can overflow
        // b/d even when b/max fits. Keep the scaled RHS representable.
        while *d < 1. && b.abs() > f64::MAX * *d {
            *d *= 2.;
        }
    }
    for (&i, v) in a.row_indices.iter().zip(&mut a.values) {
        *v /= rows[i];
    }
    let mut cols = Vec::with_capacity(n);
    for range in a.offsets.windows(2) {
        let column = &mut a.values[range[0]..range[1]];
        let d = row_divisor(column.iter().map(|v| v.abs()).fold(0., f64::max));
        cols.push(d);
        for v in column {
            *v /= d;
        }
    }
    let pattern = CscPattern {
        n,
        col_ptr: a.offsets,
        row_idx: a.row_indices,
    };
    // Pivoted and relaxed static solves check their own residuals. Only
    // evidence of rank loss calls for the original-unit block checks below.
    let (lu, condition, rank_warning) = AdjointLu::factor_scaled_dc(pattern, &a.values, workers)?;
    let mut work = vec![0.; n];

    // B = R⁻¹ A C⁻¹, so the two solves exchange row and column divisors.
    let divide = |values: &mut [f64], divisors: &[f64]| {
        for (v, d) in values.iter_mut().zip(divisors) {
            *v /= d;
        }
    };
    let linear = bias.is_none();
    let mut x = if let Some(x) = bias {
        x
    } else {
        let mut x = rhs.to_vec();
        divide(&mut x, &rows);
        lu.solve(&mut x, &mut work)?;
        divide(&mut x, &cols);
        x
    };
    // The full table has one readout. Retain the original solver for
    // rank restoration and multi-readout designs.
    if let Some(mut ir) = ir.filter(|_| !rank_warning) {
        check_dc_finite(&x, "operating point")?;
        let assembly = ir.lowered.assemble(crate::dae_ir::DaeEvalContract::new(
            crate::dae_ir::EvalMode::CleanAudit,
            &x,
            &[],
        ));
        if assembly.matches_dc_jacobian(matrix) {
            divide(&mut lambda, &cols);
            lu.solve_dae_transpose(matrix, a.values, assembly, &mut lambda, &mut work)?;
            divide(&mut lambda, &rows);
            check_dc_finite(&lambda, "adjoint")?;
            #[cfg(test)]
            {
                ir.trace.lock().unwrap().dc_threads = ir.lowered.assembly_threads();
            }
            return Ok((x, lambda));
        }
    }
    let solve = |lambda: &mut [f64], work: &mut Vec<f64>| -> Result<()> {
        divide(lambda, &cols);
        lu.solve_transpose(lambda, work)?;
        divide(lambda, &rows);
        Ok(())
    };
    // The rank-warning path may restore the common forward solution. Keep
    // that verification serial. Otherwise all readouts share immutable LU.
    let lanes = workers.min(extra.len().saturating_mul(n) / 4096);
    let parallel = !rank_warning && lanes > 1;
    let (serial, rest) = extra.split_at_mut(if parallel { 0 } else { extra.len() });
    for (i, lambda) in std::iter::once(&mut lambda).chain(serial).enumerate() {
        let selector = rank_warning.then(|| lambda.clone());
        solve(lambda, &mut work)?;
        if let Some(selector) = selector {
            let forward = linear.then_some((rhs, x.as_mut_slice()));
            crate::linear::verify_dc_adjoint(matrix, forward, &selector, lambda).map_err(|e| {
                with_context(
                    e,
                    format_args!(
                        "singular or ill-conditioned Jacobian (size={n}, scaled condition estimate={condition:e})"
                    ),
                )
            })?;
        }
        if rank_warning || i == 0 {
            check_dc_finite(&x, "operating point")?;
        }
        check_dc_finite(lambda, "adjoint")?;
    }
    if parallel {
        let chunk_size = rest.len().div_ceil(lanes);
        crate::linear::parallel_jobs(rest.chunks_mut(chunk_size), lanes, |chunk| {
            let mut work = vec![0.; n];
            for h in chunk {
                solve(h, &mut work)?;
                check_dc_finite(h, "adjoint")?;
            }
            Ok(())
        })?;
    }
    Ok((x, lambda))
}

fn check_dc_finite(v: &[f64], stage: &str) -> Result<()> {
    if !crate::linear::all_finite(v) {
        let i = v.iter().position(|x| !x.is_finite()).unwrap();
        return Err(error(format!("non-finite {stage} at row {i}")));
    }
    Ok(())
}

impl Circuit {
    /// Resolve a netlist switch into its zero-based event guard index.
    pub fn switch_index(&self, name: &str) -> Option<usize> {
        self.core
            .sens_devices
            .iter()
            .find_map(|(label, device)| match device {
                Device::Switch(i) if name.eq_ignore_ascii_case(label) => Some(*i),
                _ => None,
            })
    }

    pub(super) fn geometry_stencils(
        &self,
        index: usize,
        name: &str,
    ) -> Result<Vec<ParameterStencil>> {
        self.instance_stencils(index, name, &["w", "l"])
    }

    fn instance_stencils(
        &self,
        index: usize,
        name: &str,
        axes: &[&str],
    ) -> Result<Vec<ParameterStencil>> {
        let (recipe, _) = &self.core.recipes[index];
        let workspace = self.workspace.lock().unwrap();
        let pool = workspace.native.as_ref().unwrap().pool.lock().unwrap();
        let nominal = &pool.devices[index];
        let mut stencils = Vec::new();
        for &axis in axes {
            match nominal.real_instance_param_id(axis) {
                Ok(_) => stencils.push(ParameterStencil::new(
                    recipe,
                    nominal,
                    ParamScope::Instance,
                    axis,
                    format!("{name}.{axis}"),
                    None,
                    self.core.gmin,
                )?),
                Err(OsdiError::UnknownParam(_) | OsdiError::UnsupportedFeature(_)) => continue,
                Err(e) => return Err(super::native_error(e)),
            }
        }
        if nominal
            .scatter()
            .slot_class
            .contains(&zams_osdi::SlotClass::Thermal)
        {
            let mut probe = recipe.build()?;
            for scope in [ParamScope::Instance, ParamScope::Model] {
                if probe.get_real_param(scope, "rth").is_ok_and(|r| r > 0.) {
                    stencils.push(ParameterStencil::new(
                        recipe,
                        nominal,
                        scope,
                        "rth",
                        format!("{name}.rth"),
                        None,
                        self.core.gmin,
                    )?);
                    break;
                }
            }
        }
        Ok(stencils)
    }

    fn osdi_partials(
        &self,
        index: usize,
        stencils: impl IntoIterator<Item = ParameterStencil>,
        bias: &[f64],
        ac: bool,
        parts: &mut Partials,
    ) -> Result<()> {
        for mut stencil in stencils {
            let rows = stencil.fine.plus.scatter().local_to_external.clone();
            let local: Vec<_> = rows.iter().map(|&r| bias[r as usize]).collect();
            let dc = abi::ANALYSIS_DC | abi::ANALYSIS_STATIC;
            stencil.check_center(&local, 0., dc)?;
            if ac {
                stencil.check_center(&local, 0., abi::ANALYSIS_AC)?;
            }
            let centered = |ParameterPair {
                                mut plus,
                                mut minus,
                                span,
                            }|
             -> Result<_> {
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
            let sample = |pair: ParameterPair| {
                let span = pair.span;
                centered(pair).map_err(|e| {
                    with_context(
                        e,
                        format_args!("sensitivity {} span={span:e}", stencil.label),
                    )
                })
            };
            let (rhs, jac) = sample(stencil.fine)?;
            let (coarse_rhs, coarse_jac) = sample(stencil.coarse.expect("two-scale stencil"))?;
            let extrapolate = |fine, coarse| fine + (fine - coarse) / 3.;
            let param = parts.label(&stencil.label, stencil.value);
            for (i, &row) in rows.iter().enumerate() {
                let b = extrapolate(rhs[i], coarse_rhs[i]);
                if !b.is_finite() {
                    return Err(error(format!(
                        "non-finite DC sensitivity residual for {} at row {row}",
                        stencil.label
                    )));
                }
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

    pub(super) fn transistors(
        &self,
    ) -> impl Iterator<Item = (Cow<'_, str>, Arc<dyn TransistorSensitivity>)> {
        let names = &self.core.sens_devices;
        self.core
            .bjts
            .iter()
            .enumerate()
            .map(|(i, b)| {
                (
                    card_name(&names.bjts, "bjt", i),
                    b.clone() as Arc<dyn TransistorSensitivity>,
                )
            })
            .chain(self.core.jfets.iter().enumerate().map(|(i, j)| {
                (
                    card_name(&names.jfets, "jfet", i),
                    j.clone() as Arc<dyn TransistorSensitivity>,
                )
            }))
    }

    pub(super) fn tline_name(&self, index: usize) -> Cow<'_, str> {
        card_name(&self.core.sens_devices.tlines, "tline", index)
    }

    fn transistor_partials(
        &self,
        bias: &[f64],
        parts: &mut Partials,
        wants: impl Fn(&str) -> bool,
    ) -> Result<()> {
        let mut stamp = crate::LocalStamp::default();
        let mut local = Vec::new();
        let mut rows = Vec::new();
        for (name, transistor) in self.transistors() {
            local.clear();
            rows.clear();
            for &node in transistor.nodes() {
                local.push(voltage(bias, node));
                rows.push(self.residual_row(node));
            }
            for (axis, nominal) in transistor.parameters() {
                let label = format!("{name}.{axis}");
                if wants(&label) {
                    transistor.partial(axis, &local, &mut stamp)?;
                    let j = parts.label(&label, nominal);
                    parts.device_stamp(j, &rows, &stamp, false);
                }
            }
        }
        Ok(())
    }

    fn line_partials(&self, parts: &mut Partials, ac: bool) {
        // The ideal DC through constraint contains neither Z0 nor TD.
        for (i, line) in self.core.tlines.iter().enumerate() {
            let name = self.tline_name(i);
            let z0 = parts.label(&format!("{name}.z0"), line.spec.z0 * line.copies);
            let td = parts.label(&format!("{name}.td"), line.spec.td);
            if ac {
                parts.lines.push((i, [z0, td]));
            }
        }
    }

    fn sens_partials(&self, bias: &[f64], ac: bool) -> Result<Partials> {
        let mut parts = self.collect_partials(bias, ac, self.core.sens_devices.in_card_order())?;
        for device in &self.core.devices {
            let dev = &device.0;
            if dev.behavioral_source().is_none() {
                continue;
            }
            let nodes = dev.nodes();
            let &[p, n, ..] = nodes else { continue };
            let local: Vec<_> = nodes.iter().map(|&n| voltage(bias, n)).collect();
            let rows = (self.residual_row(p), self.residual_row(n));
            dev.behavioral_parameters(&local, ac, &mut |name, value, partial, gradient| {
                let j = parts.label(name, value);
                // The DC term also drives the AC bias adjoint. Stamp it once,
                // independently of the number of nonzero Jacobian columns.
                parts.stamp(j, rows, (GROUND, GROUND), -partial, 0., 0.);
                if ac {
                    for (&node, &dg) in nodes.iter().zip(gradient) {
                        if node != GROUND && dg != 0. {
                            parts.stamp(j, rows, (node, GROUND), 0., dg, 0.);
                        }
                    }
                }
            });
        }
        if !ac {
            self.transistor_partials(bias, &mut parts, |_| true)?;
        }
        self.line_partials(&mut parts, ac);
        self.thermal_partials(bias, &mut parts)?;
        if parts.labels.is_empty() {
            return Err(error("no supported named sensitivity parameters"));
        }
        Ok(parts)
    }

    fn thermal_partials(&self, bias: &[f64], parts: &mut Partials) -> Result<()> {
        for (i, &(p, n, r)) in self.core.die.resistors.iter().enumerate() {
            let j = parts.label(&format!("rth[{i}]"), r);
            parts.resistance(
                j,
                (self.residual_row(p), self.residual_row(n)),
                (p, n),
                voltage(bias, p) - voltage(bias, n),
                r,
            )?;
        }
        for &p in &self.core.die.nodes {
            let j = parts.label(&format!("p_inj[{}]", p.0), 0.);
            parts.stamp(
                j,
                (self.residual_row(p), GROUND),
                (GROUND, GROUND),
                1.,
                0.,
                0.,
            );
        }
        Ok(())
    }

    // Both RF adjoints differentiate the extrinsic resistance per copy.
    // The private endpoint identifies the terminal even if only RS exists.
    pub(super) fn mos1_series_parameters(&self) -> Vec<Entry> {
        let mut series = Vec::new();
        for (name, device) in self.core.sens_devices.ordinary() {
            if let Device::Mos1(mos, _, stamps) = device {
                for i in stamps.series.clone() {
                    let (_, pin, r) = self.core.resistors[i];
                    let axis = if pin == mos.terminals[0] { "rd" } else { "rs" };
                    series.push((
                        format!("{name}.{axis}"),
                        Device::Resistor(i, r * mos.multiplier, 1. / mos.multiplier),
                    ));
                }
            }
        }
        series
    }

    pub(super) fn hb_linear_partials<'a>(
        &self,
        devices: impl Iterator<Item = &'a (String, Device)>,
    ) -> Result<Partials> {
        let devices = devices.filter(|(_, d)| match d {
            Device::Diode { .. } | Device::FoundryDiode(_) | Device::Osdi(_) | Device::Mos1(..) => {
                false
            }
            // HB drives a SIN with its offset, independently of the OP bias.
            Device::Source { index, .. } => matches!(self.core.sources[*index].2, Source::Dc(_)),
            _ => true,
        });
        self.collect_partials(&vec![0.; self.core.init.len()], false, devices)
    }

    fn collect_partials<'a>(
        &self,
        bias: &[f64],
        ac: bool,
        devices: impl Iterator<Item = &'a (String, Device)>,
    ) -> Result<Partials> {
        self.collect_partials_with_diode_filter(bias, ac, devices, |_| true)
    }

    fn collect_partials_with_diode_filter<'a>(
        &self,
        bias: &[f64],
        ac: bool,
        devices: impl Iterator<Item = &'a (String, Device)>,
        wants_foundry_axis: impl Fn(&str) -> bool,
    ) -> Result<Partials> {
        #[cfg(test)]
        crate::profiling::count(|c| &mut c.partial_collections);
        let mut parts = Partials::default();
        let ground = (GROUND, GROUND);
        let mut inductors = std::collections::BTreeMap::new();
        let mut couplings = Vec::new();
        let v = |p, n| voltage(bias, p) - voltage(bias, n);
        for (name, device) in devices {
            match *device {
                Device::Mos1(ref mos, ref gate, ..) => {
                    let x = mos.terminals.map(|node| voltage(bias, node));
                    if ac {
                        mos.check_ac_bias(&x)?;
                    }
                    let mut local = Vec::new();
                    let mut stamp = crate::LocalStamp::default();
                    let mode = EvalMode {
                        analysis: super::Analysis::Dc,
                        ..EvalMode::SAMPLE
                    };
                    for (axis, nominal, partial) in mos.geometry_partials() {
                        let j = parts.label(&format!("{name}.{axis}"), nominal);
                        super::evaluate(&partial, 0., bias, mode, &mut local, &mut stamp);
                        parts.device_stamp(j, &mos.terminals, &stamp, ac);
                        if let Some(gate) = gate {
                            gate.partial(axis, bias, &mut stamp);
                            parts.device_stamp(j, &gate.nodes, &stamp, ac);
                        }
                    }
                    let sign = if mos.kind == crate::MosType::Nmos {
                        1.
                    } else {
                        -1.
                    };
                    for (axis, nominal) in [
                        ("vth0", sign * mos.vth),
                        ("kp", mos.kp),
                        ("lambda", mos.lambda),
                    ] {
                        let j = parts.label(&format!("{name}.{axis}"), nominal);
                        mos.process_stamp(&x, axis, &mut stamp);
                        parts.device_stamp(j, &mos.terminals, &stamp, ac);
                        if let Some(gate) = gate.as_ref().filter(|_| axis == "vth0") {
                            gate.partial("vto", bias, &mut stamp);
                            parts.device_stamp(j, &gate.nodes, &stamp, ac);
                        }
                    }
                    if let Some(gate) = gate {
                        let j = parts.label(&format!("{name}.tox"), gate.oxide.tox);
                        gate.partial("tox", bias, &mut stamp);
                        parts.device_stamp(j, &gate.nodes, &stamp, ac);
                    }
                }
                Device::Osdi(i) => {
                    self.osdi_partials(i, self.geometry_stencils(i, name)?, bias, ac, &mut parts)?
                }
                Device::Resistor(i, ..) | Device::DiodeSeries(i, _) => {
                    let (p, n, r) = self.core.resistors[i];
                    let (nominal, scale) = match *device {
                        Device::DiodeSeries(_, area) => (r * area, 1. / area),
                        Device::Resistor(_, value, scale) => (value, scale),
                        _ => unreachable!(),
                    };
                    let j = parts.label(name, nominal);
                    if let Some(&row) = self.core.resistor_branches.get(&i) {
                        // Differentiate -I * R_eff with respect to the card value.
                        let branch = (row, GROUND);
                        parts.stamp(j, branch, branch, bias[row.0] * scale, -scale, 0.);
                    } else {
                        parts.resistance(j, (p, n), (p, n), v(p, n), r)?;
                    }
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
                    parts.flux(self, bias, j, b, b, 1.);
                }
                Device::Source {
                    index,
                    polar,
                    bias_axis,
                } => {
                    let (p, n, _) = self.core.sources[index];
                    if matches!(bias_axis, SourceBias::Independent)
                        || (!ac && matches!(bias_axis, SourceBias::FileLevel))
                    {
                        let dc = DcTerms::CLEAN.source_value(index, &self.core, 0., false);
                        let j = parts.label(&format!("{name}.dc"), dc);
                        parts.stamp(j, (p, n), ground, 1., 0., 0.);
                    }
                    if let Some((mag, phase)) = polar.filter(|_| ac) {
                        let Z { re: cos, im: sin } = Z::unit_degrees(phase);
                        for (suffix, val, drive) in [
                            ("acmag", mag, Z::new(cos, sin)),
                            ("acphase", phase, Z::new(-sin, cos) * mag.to_radians()),
                        ] {
                            let param = parts.label(&format!("{name}.{suffix}"), val);
                            parts.stamps.push(Stamp {
                                param,
                                rows: (p, n),
                                control: ground,
                                dc: DcRhs::new(0., 1.),
                                resistance: None,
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
                Device::FoundryDiode(ref d) => {
                    for axis in ["is", "vt"] {
                        // At zero IS, breakdown can make only the IS derivative undefined.
                        let label = format!("{name}.{axis}");
                        if !wants_foundry_axis(&label) {
                            continue;
                        }
                        let (value, laws) = d.model.foundry_partials(d.kelvin, axis)?;
                        let param = parts.label(&label, value);
                        for (&pins, law) in d.junctions.iter().zip(laws) {
                            let (di, dg, _, dc) = law.evaluate(v(pins.0, pins.1))?;
                            parts.stamp(param, pins, pins, -di, dg, dc);
                        }
                    }
                }
                Device::Diode { index, cap } => {
                    let d = &self.core.diodes[index];
                    let dv = v(d.p, d.n);
                    let rows = (d.p, d.n);
                    // DC has no charge stamps or depletion parameter columns.
                    let cap = if ac { cap } else { DiodeCapacitance::default() };
                    for (suffix, value, part) in diode_partials(d, dv, cap) {
                        let param = parts.label(&format!("{name}.{suffix}"), value);
                        parts.stamp(param, rows, rows, part.rhs, part.g, part.c);
                    }
                }
                Device::Switch(i) => {
                    let s = &self.switches[i];
                    if s.hysteresis < 0. {
                        let control = s.control.unwrap();
                        let (f, df) = crate::device::SmoothSwitch::fraction(
                            v(control.0, control.1),
                            s.threshold,
                            -s.hysteresis,
                        );
                        let pair = (s.p, s.n);
                        let branch = self.core.switch_branches.get(&i);
                        let rows = branch.map_or(pair, |&row| (row, GROUND));
                        let dv = v(s.p, s.n);
                        for (suffix, r, weight, slope) in
                            [("ron", s.ron, f, df), ("roff", s.roff, 1. - f, -df)]
                        {
                            let j = parts.label(&format!("{name}.{suffix}"), r);
                            if suffix == "ron" && branch.is_some() && r < s.branch_ron() {
                                continue;
                            }
                            // The AC control gain is V * dG/dcontrol.
                            let dg = -weight / r / r;
                            parts.stamp(j, rows, pair, -dv * dg, dg, 0.);
                            parts.stamp(j, rows, control, 0., -dv * slope / r / r, 0.);
                        }
                        continue;
                    }
                    for (suffix, r, active) in [("ron", s.ron, s.on), ("roff", s.roff, !s.on)] {
                        let j = parts.label(&format!("{name}.{suffix}"), r);
                        if !active || (suffix == "roff" && r == f64::INFINITY) {
                            continue;
                        }
                        if let Some(&row) = self.core.switch_branches.get(&i) {
                            let branch = (row, GROUND);
                            if s.on {
                                if s.ron >= s.branch_ron() {
                                    parts.stamp(j, branch, branch, bias[row.0], -1., 0.);
                                }
                            } else {
                                parts.resistance(j, branch, (s.p, s.n), v(s.p, s.n), r)?;
                            }
                        } else {
                            let pair = (s.p, s.n);
                            parts.resistance(j, pair, pair, v(s.p, s.n), r)?;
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
        // A winding's column also receives both flux terms from every
        // incident K card. Fold them in path order without reordering
        // the public parameter columns, which follow the input deck.
        couplings.sort_unstable_by(|a, b| parts.labels[a.0].0.cmp(&parts.labels[b.0].0));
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
                    parts.flux(self, bias, param, row, col, dm);
                }
            }
        }
        parts.route_rows(self);
        Ok(parts)
    }

    fn sens_selector(&self, output: Pair) -> Result<Vec<f64>> {
        // The STB frequency derivative and noise projections have no
        // propagation term. Only the DC and phasor paths below include it.
        if !self.core.tlines.is_empty() {
            return Err(error("unsupported Tline sensitivity in this analysis"));
        }
        self.dc_ac_selector(output)
    }

    fn dc_ac_selector(&self, output: Pair) -> Result<Vec<f64>> {
        self.check_wire_adjoint()?;
        self.check_lossless_lines()?;
        if !self.core.delay_taps.is_empty() {
            return Err(error(
                "transport delay (TD) parameter sensitivity is unsupported",
            ));
        }
        self.sens_output(output)
    }

    /// Check device support for small-signal derivatives.
    pub fn check_ac_sensitivity_devices(&self) -> Result<()> {
        for device in &self.core.devices {
            device.0.check_ac_sensitivity()?;
        }
        Ok(())
    }

    /// Check the entire circuit when no draw uses small-signal derivatives.
    pub fn check_paired_ac_mismatch_devices(&self) -> Result<()> {
        for device in &self.core.devices {
            device.0.check_paired_ac_mismatch()?;
        }
        Ok(())
    }

    // A full table must not silently omit unsupported device parameters.
    // Mismatch validates its explicit axes separately and still uses every
    // fixed device's Jacobian and bias dependence.
    pub(super) fn check_full_sensitivity(&self) -> Result<()> {
        if !self.core.tlines.is_empty() {
            return Err(error("unsupported Tline sensitivity in this analysis"));
        }
        self.check_table_sensitivity(true)
    }

    fn check_table_sensitivity(&self, ac: bool) -> Result<()> {
        if ac && !self.core.bjts.is_empty() {
            return Err(error(
                "BJT small-signal parameter sensitivity is unsupported",
            ));
        }
        if ac && !self.core.jfets.is_empty() {
            return Err(error(
                "JFET small-signal parameter sensitivity is unsupported",
            ));
        }
        self.check_wire_adjoint()?;
        self.reject_osdi_delay()?;
        for device in &self.core.devices {
            device.0.check_sensitivity()?;
        }
        Ok(())
    }

    pub(super) fn sens_output(&self, output: Pair) -> Result<Vec<f64>> {
        let mut h = vec![0.; self.core.init.len()];
        Self::select_output(output, &mut h, |v| v)?;
        Ok(h)
    }

    fn select_output<T>((p, n): Pair, h: &mut [T], real: fn(&mut T) -> &mut f64) -> Result<()> {
        for (row, sign) in [(p, 1.), (n, -1.)] {
            if row != GROUND {
                let entry = h
                    .get_mut(row.0)
                    .ok_or_else(|| error("unknown sensitivity output row"))?;
                *real(entry) += sign;
            }
        }
        Ok(())
    }

    // Factor the unlimited, full-strength DC stamp at the settled switch state.
    // A linear circuit uses these same factors for its forward solve.
    fn dc_adjoint(
        &mut self,
        output: Pair,
        backend: &Backend,
        ir: Option<LoweredCircuit>,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let workers = self.workspace.lock().unwrap().workers;
        let ir = ir.map(|lowered| DcTableIr {
            lowered,
            #[cfg(test)]
            trace: self.core.sens_devices.trace.clone(),
        });
        self.dc_adjoint_with(output, backend, |a, rhs, bias, selector| {
            if !crate::linear::partition_candidate(backend, a) {
                return dc_solve_many(a, rhs, bias, selector, &mut [], 1, ir);
            }
            let mut lu = crate::linear::LinearLu::factor(a, backend, workers)?;
            let x = match bias {
                Some(x) => x,
                None => lu.solve(rhs)?,
            };
            Ok((x, lu.solve_transpose(&selector)?))
        })
    }

    fn dc_adjoint_with(
        &mut self,
        output: Pair,
        backend: &Backend,
        solve: impl FnOnce(&Matrix, &[f64], Option<Vec<f64>>, Vec<f64>) -> Result<(Vec<f64>, Vec<f64>)>,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let lambda = self.dc_ac_selector(output)?;
        let bias = if self.traits().nonlinear() || !self.switches.is_empty() {
            Some(
                self.operating_point(None, None, backend)
                    .map_err(|e| with_context(e, format_args!("DC sensitivity operating point")))?,
            )
        } else {
            None
        };
        let mut w = self.workspace.lock().unwrap();
        w.mode = EvalMode {
            analysis: super::Analysis::Dc,
            ..EvalMode::SAMPLE
        };
        w.stamp(
            self,
            0.,
            bias.as_deref().unwrap_or(&self.core.init),
            Equation::Dc(DcTerms::CLEAN),
        );
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        let result = solve(&w.matrix, &w.rhs, bias, lambda);
        drop(w);
        result.map_err(|e| {
            let cause = self.diagnose_dc_failure(0., DcTerms::CLEAN, e);
            let name = |node: Node| {
                if node == GROUND {
                    "0".into()
                } else {
                    self.diagnostic_row_name(node.0)
                }
            };
            with_context(
                cause,
                format_args!(
                    "DC sensitivity solve, output=({}, {})",
                    name(output.0),
                    name(output.1)
                ),
            )
        })
    }

    #[cfg(test)]
    fn sens_trace(&self) -> std::sync::MutexGuard<'_, SensTrace> {
        self.core.sens_devices.trace.lock().unwrap()
    }

    // A table requests every exposed axis. Only admit devices whose
    // columns are analytic signed branch stamps. In particular a lowered
    // native model can supply J without supplying geometry derivatives.
    fn lower_sensitivity(&self) -> Option<LoweredCircuit> {
        #[cfg(test)]
        if self.sens_trace().force_legacy {
            return None;
        }
        if !self.core.recipes.is_empty()
            || !self.core.bsim4_batches.is_empty()
            || !self.core.die.nodes.is_empty()
            || !self.core.die.resistors.is_empty()
            || !self.core.bjts.is_empty()
            || !self.core.jfets.is_empty()
            || !self.core.sens_devices.iter().all(|(_, d)| {
                matches!(
                    d,
                    Device::Resistor(..)
                        | Device::DiodeSeries(..)
                        | Device::Capacitor(_)
                        | Device::Inductor(_)
                        | Device::Mutual { .. }
                        | Device::Gain { .. }
                        | Device::Source { .. }
                        | Device::Diode { .. }
                        | Device::Mos1(_, None, _)
                )
            })
        {
            return None;
        }
        let workers = self.workspace.lock().unwrap().workers;
        try_lower_circuit(self, workers).ok()
    }

    /// Derivatives of named SPICE element values at the settled DC operating
    /// point for a voltage pair or a branch-current row paired with ground.
    /// Inline sources expose the explicit DC bias or, when omitted, the
    /// waveform value at time zero. MOS1 geometry is in meters.
    /// BJT and JFET coordinates are per instance in model-card units.
    /// Disabled Early terms and absent series branches have no column.
    /// Both Z0 and TD have zero derivative in the lossless DC through.
    /// Linear circuits share one LU for primal and adjoint.
    /// Returns an error for a numerically rank-deficient DC Jacobian or
    /// an unrepresentable derivative, even at a zero-output bias.
    pub fn dc_sensitivity(&self, output: Pair, backend: &Backend) -> Result<SensitivityTable> {
        self.check_table_sensitivity(false)?;
        self.with_sweep_state(|c| {
            let ir = c.lower_sensitivity();
            let (x, h) = c.dc_adjoint(output, backend, ir)?;
            let parts = c.sens_partials(&x, false)?;
            let derivatives = parts.dc_columns(&h, |z: &mut Z| &mut z.re)?;
            let y = Z::new(voltage(&x, output.0) - voltage(&x, output.1), 0.);
            Ok(SensitivityTable {
                parameters: parts.labels,
                points: vec![point(None, y, derivatives)?],
            })
        })
    }

    // Extra OSDI probes only for explicitly supplied diffusion geometry.
    fn design_partials(&self, bias: &[f64], ac: bool) -> Result<Partials> {
        let mut parts = self.sens_partials(bias, ac)?;
        let mut extra = Partials::default();
        for (name, device) in &self.core.sens_devices {
            if let Device::Osdi(i) = *device {
                let recipe = &self.core.recipes[i].0;
                let axes: Vec<_> = ["as", "ad", "ps", "pd"]
                    .into_iter()
                    .filter(|axis| {
                        recipe
                            .instance
                            .iter()
                            .any(|(k, _)| k.eq_ignore_ascii_case(axis))
                    })
                    .collect();
                if !axes.is_empty() {
                    self.osdi_partials(
                        i,
                        self.instance_stencils(i, name, &axes)?,
                        bias,
                        ac,
                        &mut extra,
                    )?;
                }
            }
        }
        extra.route_rows(self);
        for stamp in &mut extra.stamps {
            stamp.param += parts.labels.len();
        }
        parts.stamps.extend(extra.stamps);
        parts.labels.extend(extra.labels);
        Ok(parts)
    }

    /// One DC bias and one factorization for all requested readouts.
    pub fn dc_design(&self, outputs: &[Pair], backend: &Backend) -> Result<SensitivityTable> {
        self.check_table_sensitivity(false)?;
        let (&first, rest) = outputs
            .split_first()
            .ok_or_else(|| error("missing DC output"))?;
        self.with_sweep_state(|c| {
            let mut extra = rest
                .iter()
                .map(|&p| c.dc_ac_selector(p))
                .collect::<Result<Vec<_>>>()?;
            let (workers, _) = c.sens_workers(outputs.len());
            let (x, h) = c.dc_adjoint_with(first, backend, |a, b, bias, v| {
                dc_solve_many(a, b, bias, v, &mut extra, workers, None)
            })?;
            let parts = c.design_partials(&x, false)?;
            let points = outputs
                .iter()
                .zip(std::iter::once(h).chain(extra))
                .map(|(&(p, n), h)| {
                    let d = parts.dc_columns(&h, |z: &mut Z| &mut z.re)?;
                    point(None, Z::new(voltage(&x, p) - voltage(&x, n), 0.), d)
                })
                .collect::<Result<_>>()?;
            Ok(SensitivityTable {
                parameters: parts.labels,
                points,
            })
        })
    }

    /// One frequency, shared AC drive, one adjoint per output.
    pub fn ac_design(
        &self,
        hz: f64,
        outputs: &[Pair],
        backend: &Backend,
    ) -> Result<SensitivityTable> {
        self.check_table_sensitivity(true)?;
        let (&first, rest) = outputs
            .split_first()
            .ok_or_else(|| error("missing AC output"))?;
        let path = self.ac_experiment(first, self.ac_rhs(None)?)?;
        let result = self.ac_experiments(
            &[hz],
            backend,
            |c, bias| c.design_partials(bias, true),
            |_, p, _| Ok(p),
            |solve| {
                let mut path = path.clone();
                let mut points = Vec::with_capacity(outputs.len());
                points.push(solve(&path)?);
                for &output in rest {
                    path.output = output;
                    path.selector.fill(Z::default());
                    Self::select_output(output, &mut path.selector, |z| &mut z.re)?;
                    points.push(solve(&path)?);
                }
                Ok(points)
            },
        )?;
        Ok(SensitivityTable {
            parameters: result.parameters,
            points: result.points.into_iter().flatten().collect(),
        })
    }

    /// Derivatives of the complex phasor per named SPICE element unit at each
    /// frequency. Primal and plain-transpose adjoint use the same complex LU.
    /// Source DC columns differentiate the operating point with the AC
    /// phasor held fixed. MOS1 geometry is in meters.
    /// Built-in diodes with nonzero CJO expose cjo, vj and m columns.
    /// Lossless lines expose the card Z0 in ohms (before parallel scaling)
    /// and TD in seconds.
    /// Stateless frequency sweeps use up to 20 workers from
    /// [`Circuit::set_osdi_workers`].
    pub fn ac_sensitivity(
        &self,
        frequencies: &[f64],
        output: Pair,
        backend: &Backend,
    ) -> Result<SensitivityTable> {
        let path = self.ac_experiment(output, self.ac_rhs(None)?)?;
        self.check_table_sensitivity(true)?;
        let result = self.ac_experiments(
            frequencies,
            backend,
            |c, bias| c.sens_partials(bias, true),
            |_, point, _| Ok(point),
            |solve| solve(&path),
        )?;
        Ok(SensitivityTable {
            parameters: result.parameters,
            points: result.points,
        })
    }

    fn sens_workers(&self, count: usize) -> (usize, impl Fn() -> Result<Self> + Sync + '_) {
        // Stateful snapshots belong to the arena that settled the bias.
        let workers = if self.stateful() {
            1
        } else {
            self.workspace
                .lock()
                .unwrap()
                .workers
                .clamp(1, SWEEP_CHUNKS)
        };
        let init = move || {
            if self.traits().osdi && workers > 1 && count > 1 {
                let worker = self.worker_clone()?;
                worker.set_osdi_workers(1);
                Ok(worker)
            } else {
                Ok(self.clone())
            }
        };
        (workers, init)
    }

    fn ac_experiment(&self, output: Pair, rhs: Vec<Z>) -> Result<AcExperiment> {
        self.check_ac_sensitivity_devices()?;
        let selector = self
            .dc_ac_selector(output)?
            .into_iter()
            .map(|v| Z::new(v, 0.))
            .collect();
        Ok(AcExperiment {
            output,
            selector,
            rhs,
        })
    }

    // Primitive table and mismatch columns are resolved before lowering.
    // Unknown or ambiguous axes already failed lookup. Exclude every
    // non-branch producer, even when its nominal Jacobian is lowerable.
    fn ac_sweep_ir(
        &self,
        bias: &[f64],
        matrix: &super::lti::FrozenMatrix,
        dc: Option<&Matrix>,
        parts: &Partials,
        frequencies: &[f64],
    ) -> Option<dae_adjoint::AcLinearization> {
        use crate::dae_ir::{DaeEvalContract as At, EvalMode};
        if !parts.lines.is_empty()
            || parts.labels.iter().any(|(_, v)| !v.is_finite())
            || frequencies
                .iter()
                .any(|&hz| hz <= 0. || !(TAU * hz).is_finite())
        {
            return None;
        }
        let mut ir = self.lower_sensitivity()?;
        if !matrix.matches_dae(ir.assemble(At::new(EvalMode::Ac, bias, &[]))) {
            return None;
        }
        if let Some(j) = dc {
            if !ir
                .assemble(At::new(EvalMode::CleanAudit, bias, &[]))
                .matches_dc_jacobian(j)
            {
                return None;
            }
        }
        ir.ac_linearization(bias).ok()
    }

    // Share the bias, local stamps, frequency LU and (for equal outputs) adjoint.
    fn ac_experiments<T: Send, U>(
        &self,
        frequencies: &[f64],
        backend: &Backend,
        partials: impl FnOnce(&Self, &[f64]) -> Result<Partials>,
        project: impl Fn(f64, SensitivityPoint, &[Z]) -> Result<U> + Sync,
        sample: impl Fn(&mut dyn FnMut(&AcExperiment) -> Result<U>) -> Result<T> + Sync,
    ) -> Result<AcResults<T>> {
        if frequencies.is_empty() {
            return Err(error("empty sensitivity frequency grid"));
        }
        self.with_lti(backend, |c, bias, matrix| {
            let parts = partials(c, bias)?;
            let jacobian = c
                .traits()
                .nonlinear()
                .then(|| c.jacobians(0., bias).map(|p| p.0))
                .transpose()?;
            let ir = c.ac_sweep_ir(bias, &matrix, jacobian.as_ref(), &parts, frequencies);
            let (workers, init) = c.sens_workers(frequencies.len());
            // Borrow an exact final Newton factor if available. A limited or
            // earlier iterate is not the physical tangent. In that case bind
            // the clean J once for the whole grid, as on the checked path.
            let mut workspace = ir
                .as_ref()
                .and(jacobian.as_ref())
                .map(|_| c.workspace.lock().unwrap());
            let cached = workspace
                .as_mut()
                .zip(jacobian.as_ref())
                .and_then(|(w, j)| {
                    w.sparse.sparse[0]
                        .as_mut()?
                        .factorization
                        .sparse_numeric()
                        .filter(|lu| lu.matches_bias(j))
                });
            let owned;
            let (dc, sparse) = match (cached, jacobian.as_ref()) {
                (Some(lu), _) => (None, Some((&*lu, None))),
                (None, Some(j)) => {
                    let lu = AdjointLu::factor(j)?;
                    if ir.is_some() {
                        owned = lu.into_bias_factor(j)?;
                        (None, Some((&owned.0, owned.1.as_deref())))
                    } else {
                        (Some(lu), None)
                    }
                }
                (None, None) => (None, None),
            };
            #[cfg(test)]
            let solves = std::sync::atomic::AtomicUsize::new(0);
            let points = matrix.sweep_with_workers(
                frequencies,
                workers,
                || {
                    Ok((
                        ir.is_none().then(&init).transpose()?,
                        [Vec::new(), Vec::new(), Vec::new()],
                        BiasScratch::default(),
                    ))
                },
                |(worker, [x, h, drive], dual), _, hz, lu, work, _| {
                    // Reuse storage across frequencies, never solved values.
                    let mut last_output = None;
                    drive.clear();
                    sample(&mut |path| {
                        if *drive != path.rhs {
                            drive.clone_from(&path.rhs);
                            x.clone_from(drive);
                            lu.solve(x, work);
                        }
                        if last_output != Some(path.output) {
                            h.clone_from(&path.selector);
                            if let Some(lin) = &ir {
                                lin.sweep_transpose(lu, h, work)?;
                            } else {
                                lu.solve_transpose(h, work);
                            }
                            last_output = Some(path.output);
                        }
                        // A zero adjoint weight can otherwise hide overflow
                        // in a disconnected part of the forward solution.
                        if !x.iter().chain(h.iter()).all(|v| v.is_finite()) {
                            return Err(error(format!(
                                "non-finite AC sensitivity solve at {hz} Hz"
                            )));
                        }
                        if let Some(lin) = &ir {
                            if let Some((factor, verify)) = sparse {
                                dual.gradient.resize(bias.len(), Z::default());
                                lin.bias_rhs(TAU * hz, x, h, &mut dual.gradient);
                                if verify.is_some() {
                                    dual.save_rhs();
                                }
                                lin.bias_transpose(factor, &mut dual.gradient, work)?;
                                if let Some(p) = verify {
                                    AdjointLu::verify_bias(
                                        p,
                                        factor,
                                        &dual.re,
                                        &mut dual.gradient,
                                        |z| &mut z.re,
                                        &mut dual.work,
                                    )?;
                                    AdjointLu::verify_bias(
                                        p,
                                        factor,
                                        &dual.im,
                                        &mut dual.gradient,
                                        |z| &mut z.im,
                                        &mut dual.work,
                                    )?;
                                }
                            }
                            #[cfg(test)]
                            solves.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        } else if let Some(dc) = &dc {
                            worker
                                .as_ref()
                                .unwrap()
                                .fill_bias_dual(bias, dc, x, h, hz, dual)?;
                        }
                        let mut derivatives = vec![Z::default(); parts.labels.len()];
                        dae_adjoint::project_ac_branches(
                            hz,
                            x,
                            h,
                            jacobian.as_ref().map(|_| dual.gradient.as_slice()),
                            parts.stamps.iter().map(|s| (s.param, s.ac_branch())),
                            &mut derivatives,
                        );
                        for &(i, [z0, td]) in &parts.lines {
                            let [dz, dt] = c.core.tlines[i].ac_partials(hz, x, h);
                            derivatives[z0] += dz;
                            derivatives[td] += dt;
                        }
                        let point = point(Some(hz), difference(x, path.output), derivatives)?;
                        project(hz, point, h)
                    })
                },
            )?;
            #[cfg(test)]
            {
                c.sens_trace().ac_solves = (solves.into_inner(), usize::from(sparse.is_some()));
            }
            Ok(AcResults {
                parameters: parts.labels,
                points,
            })
        })
    }

    // For Jacobians of currents and charges, Hessian symmetry gives
    // (∂G/∂bias[j]) x = (D_x G)[:,j], likewise for C. Nonintegrable AC
    // models instead difference each bias coordinate and contract with x.
    fn sens_bias_dual(
        &self,
        bias: &[f64],
        dc: &AdjointLu,
        x: &[Z],
        h: &[Z],
        hz: f64,
    ) -> Result<Vec<Z>> {
        let mut dual = BiasScratch::default();
        self.fill_bias_dual(bias, dc, x, h, hz, &mut dual)?;
        Ok(dual.gradient)
    }

    fn fill_bias_dual(
        &self,
        bias: &[f64],
        dc: &AdjointLu,
        x: &[Z],
        h: &[Z],
        hz: f64,
        dual: &mut BiasScratch,
    ) -> Result<()> {
        dual.gradient.clear();
        dual.gradient.resize(bias.len(), Z::default());
        self.ac_bias_gradient(bias, x, h, hz, &mut dual.gradient)?;
        dual.solve(dc, hz)
    }

    fn ac_bias_gradient(
        &self,
        bias: &[f64],
        x: &[Z],
        h: &[Z],
        hz: f64,
        gradient: &mut [Z],
    ) -> Result<()> {
        let pair = |gradient: &mut [Z], p: Node, n: Node, curvature: Z| {
            if curvature == Z::default() {
                return;
            }
            let weight =
                difference(h, (self.residual_row(p), self.residual_row(n))) * difference(x, (p, n));
            let weighted = if curvature.im == 0. {
                weight * curvature.re
            } else {
                weight * curvature
            };
            if p != GROUND {
                gradient[p.0] -= weighted;
            }
            if n != GROUND {
                gradient[n.0] += weighted;
            }
        };
        for d in &self.core.diodes {
            let v = voltage(bias, d.p) - voltage(bias, d.n);
            let curvature =
                crate::device::junction_curvature(v, d.unit_isat, d.vt, d.breakdown, d.level_one);
            pair(gradient, d.p, d.n, Z::new(d.copies * curvature, 0.));
        }

        // Normalize and difference each device before scattering. An unrelated
        // large AC signal can otherwise round both samples to the same bias.
        type Jacobians = (Vec<f64>, Vec<f64>);
        let accumulate = |gradient: &mut [Z],
                          nodes: &[Node],
                          entries: &[(usize, usize)],
                          integrable: bool,
                          conserving: bool,
                          relative_step: f64,
                          eval: &mut dyn FnMut(&[f64]) -> Result<Jacobians>|
         -> Result<()> {
            let dual: Vec<_> = nodes
                .iter()
                .map(|&n| value(h, self.residual_row(n)))
                .collect();
            if dual.iter().all(|&z| z == Z::default()) {
                return Ok(());
            }
            let bias: Vec<_> = nodes.iter().map(|&n| voltage(bias, n)).collect();
            let x: Vec<_> = nodes.iter().map(|&n| value(x, n)).collect();
            if x.iter().all(|&v| v == Z::default()) {
                return Ok(());
            }
            let (g0, c0) = eval(&bias)?;
            // Charge conservation can leave a small off-diagonal capacitance
            // as a difference of much larger terminal contributions. Its mean
            // cannot track the center below the device's rounding precision.
            let charge_floor = if conserving {
                8. * f64::EPSILON * c0.iter().map(|c| c.abs()).fold(0., f64::max)
            } else {
                0.
            };
            // D_x is linear in x. For mixed units, difference each driven
            // coordinate independently so a small current verification step
            // cannot erase a voltage perturbation. For two terminals a nearly
            // common-mode drive can likewise hide the differential step.
            // Larger voltage-only models still need just two directions.
            let coordinate = !integrable
                || nodes.len() == 2
                || nodes
                    .iter()
                    .zip(&x)
                    .any(|(&n, &v)| v != Z::default() && self.source_branch(n.0));
            for axis in 0..if coordinate { nodes.len() } else { 2 } {
                if coordinate && (nodes[axis] == GROUND || (integrable && x[axis] == Z::default()))
                {
                    continue;
                }
                let imag = !coordinate && axis == 1;
                let direction: Vec<_> = x
                    .iter()
                    .enumerate()
                    .map(|(i, v)| {
                        if coordinate {
                            f64::from(i == axis)
                        } else if imag {
                            v.im
                        } else {
                            v.re
                        }
                    })
                    .collect();
                let norm = direction.iter().map(|v| v.abs()).fold(0., f64::max);
                if norm == 0. {
                    continue;
                }
                // Restore the complex drive only after the normalized derivative
                // converges. Nonintegrable models contract with x in the stencil.
                let weight = if coordinate && integrable {
                    x[axis]
                } else if imag {
                    Z::new(0., norm)
                } else {
                    Z::new(norm, 0.)
                };
                // A one-volt reference is useful near zero voltage, but a
                // one-amp reference can saturate a current-controlled law
                // on both sides of several successive centered differences.
                let mut verification_step = f64::INFINITY;
                let mut step = bias
                    .iter()
                    .zip(&direction)
                    .zip(nodes)
                    .filter(|((_, u), _)| **u != 0.)
                    .map(|((&v, &u), &node)| {
                        let current = self.source_branch(node.0);
                        let reference = if current { 1e-6 } else { 1. };
                        let scale = v.abs().max(reference) / (u.abs() / norm);
                        if current && v.abs() < reference {
                            // A symmetric saturated pair can even have the correct
                            // mean. Probe below the centered-difference scale.
                            verification_step = verification_step.min(scale * f64::EPSILON.sqrt());
                        }
                        scale
                    })
                    .fold(f64::INFINITY, f64::min)
                    * relative_step;
                let initial_step = step;
                let mut sample = |step: f64| {
                    let at = bias
                        .iter()
                        .zip(&direction)
                        .map(|(v, &u)| v + step * (u / norm))
                        .collect::<Vec<_>>();
                    if at == bias {
                        return Err(error("nonlinear bias sensitivity step rounded to zero"));
                    }
                    eval(&at)
                };
                let mut previous: Option<Vec<Z>> = None;
                let mut previous_extrapolated: Option<Vec<Z>> = None;
                let mut verifying = false;
                let mut offsets = vec![[0.; 2]; entries.len()];
                const REFINEMENTS: usize = 32;
                for refinement in 0.. {
                    // Retry a failed BSIM4 direction with the equivalent
                    // column-referenced adjoint. Restart the entire stencil
                    // so the two roundoff histories never mix.
                    if refinement == REFINEMENTS && conserving {
                        step = initial_step;
                        offsets.fill([0.; 2]);
                        previous = None;
                        previous_extrapolated = None;
                        verifying = false;
                    } else if refinement == REFINEMENTS || refinement == 2 * REFINEMENTS {
                        return Err(error(
                            "nonlinear bias sensitivity difference did not converge",
                        ));
                    }
                    let recenter = refinement >= REFINEMENTS;
                    let (gp, cp) = sample(step)?;
                    let (gm, cm) = sample(-step)?;
                    let mut estimate = vec![Z::default(); nodes.len()];
                    let mut roundoff = vec![0.; nodes.len()];
                    let mut stalled = false;
                    for (k, &(row, col)) in entries.iter().enumerate() {
                        // Native ground indices are outside the local vector.
                        if (row >= nodes.len() && !recenter)
                            || col >= nodes.len()
                            || nodes[col] == GROUND
                        {
                            continue;
                        }
                        // Two saturated samples can give the same slope at
                        // every refinement. Their mean must also approach the
                        // bias Jacobian, normally with O(step²) error.
                        for (old, (plus, minus, center, floor)) in offsets[k].iter_mut().zip([
                            (gp[k], gm[k], g0[k], 0.),
                            (cp[k], cm[k], c0[k], charge_floor),
                        ]) {
                            let offset = (0.5 * plus + 0.5 * minus - center).abs();
                            let scale = plus.abs().max(minus.abs()).max(center.abs());
                            stalled |= offset > (1e-6 * scale).max(floor) && offset > 0.5 * *old;
                            *old = offset;
                        }
                        let dg = (gp[k] - gm[k]) / (2. * step);
                        let dc = (cp[k] - cm[k]) / (2. * step);
                        // BSIM4 series conductances can bury the channel
                        // derivative on the diagonal. Each electrical column
                        // sums to zero, including ground. Reference the dual
                        // to that column's node so its diagonal weight is zero.
                        let adj = dual.get(row).copied().unwrap_or_default();
                        let adj = if recenter { adj - dual[col] } else { adj };
                        let dy = Z::new(dg, reactive(hz, dc));
                        // Refining past the precision of the Jacobian can
                        // produce several identical zero differences. Track
                        // subtraction noise in the same units as the gradient.
                        let noise = (f64::EPSILON / step)
                            * Z::new(g0[k], reactive(hz, c0[k])).abs()
                            * adj.abs();
                        if integrable {
                            estimate[col] -= adj * dy;
                            roundoff[col] += noise;
                        } else {
                            estimate[axis] -= adj * dy * x[col];
                            roundoff[axis] += noise * x[col].abs();
                        }
                    }
                    let close = |a: &[Z], b: &[Z]| {
                        a.iter().zip(b).zip(&roundoff).all(|((a, b), &noise)| {
                            let scale = a.abs().max(b.abs());
                            // Never let an ill-conditioned stencil certify an
                            // arbitrary change, even with a huge linear term.
                            let tol = (2. * noise).min(1e-3 * scale).max(1e-6 * scale);
                            (*a - *b).abs() <= tol + 1e-14
                        })
                    };
                    if stalled {
                        verifying = false;
                        previous_extrapolated = None;
                    } else if let Some(coarse) = &previous {
                        // Cancel the leading O(step²) error. Confirm apparent
                        // convergence with a finer independent stencil before
                        // scaling by the (possibly very weak) drive.
                        let extrapolated: Vec<_> = estimate
                            .iter()
                            .zip(coarse)
                            .map(|(&fine, &old)| fine + (fine - old) * (1. / 3.))
                            .collect();
                        let consistent = previous_extrapolated
                            .as_ref()
                            .filter(|old| close(&extrapolated, old));
                        if let Some(verified) = consistent.filter(|_| verifying) {
                            for (&node, &value) in nodes.iter().zip(verified) {
                                if node != GROUND {
                                    gradient[node.0] += value * weight;
                                }
                            }
                            break;
                        }
                        verifying = close(&estimate, coarse) || consistent.is_some();
                        previous_extrapolated = Some(extrapolated);
                        if verifying && verification_step < step * 0.5 {
                            // Restart Richardson's 2:1 stencil after a larger
                            // reduction so the two scales never mix.
                            step = verification_step;
                            previous = None;
                            continue;
                        }
                    }
                    previous = Some(estimate);
                    step *= 0.5;
                }
            }
            Ok(())
        };

        for device in &self.core.devices {
            let dev = &device.0;
            if !dev.has_nonlinear_resist() && !dev.has_nonlinear_charge() {
                continue;
            }
            let nodes = dev.nodes();
            let local: Vec<_> = nodes.iter().map(|&n| voltage(bias, n)).collect();
            let mut partial = crate::LocalStamp::default();
            if dev.ac_jacobian_partial(&local, 0, &mut partial) {
                for (i, &node) in nodes.iter().enumerate() {
                    if node == GROUND {
                        continue;
                    }
                    if i != 0 && !dev.ac_jacobian_partial(&local, i, &mut partial) {
                        return Err(error("incomplete AC bias derivative"));
                    }
                    for (r, &row) in nodes.iter().enumerate() {
                        let adj = value(h, self.residual_row(row));
                        for (k, &col) in nodes.iter().enumerate() {
                            let j = r * nodes.len() + k;
                            gradient[node.0] -= adj
                                * value(x, col)
                                * Z::new(partial.jf[j], reactive(hz, partial.jq[j]));
                        }
                    }
                }
                continue;
            }
            if dev.behavioral_source().is_some() {
                // Differencing a rounded Jacobian loses weak curvature
                // completely when a large linear term shares the column.
                if let Some(hessian) = dev.behavioral_hessian(&local) {
                    let dual = difference(
                        h,
                        (self.residual_row(nodes[0]), self.residual_row(nodes[1])),
                    );
                    for (&node, row) in nodes.iter().zip(hessian.chunks_exact(nodes.len())) {
                        if node != GROUND {
                            for (&other, &d) in nodes.iter().zip(row) {
                                gradient[node.0] -= dual * value(x, other) * d;
                            }
                        }
                    }
                    continue;
                }
            }
            if let &[p, n] = nodes {
                if !dev.has_nonlinear_resist() {
                    let v = voltage(bias, p) - voltage(bias, n);
                    if let Some(dc) = dev.ac_charge_curvature(v) {
                        pair(gradient, p, n, Z::new(0., reactive(hz, dc)));
                        continue;
                    }
                }
            }
            let n = nodes.len();
            let entries: Vec<_> = (0..n).flat_map(|r| (0..n).map(move |c| (r, c))).collect();
            accumulate(
                gradient,
                nodes,
                &entries,
                dev.ac_charge_integrable(),
                false,
                // Richardson extrapolation removes the leading quadratic
                // error. Start wide enough to resolve weak curvature on a
                // large linear Jacobian before refining the stencil.
                f64::EPSILON.powf(1. / 6.),
                &mut |at| {
                    let mut stamp = crate::LocalStamp::default();
                    stamp.clear(n);
                    dev.evaluate(
                        &crate::EvalPoint {
                            x: at,
                            time: 0.,
                            init_lim: false,
                            enable_lim: false,
                            tran: false,
                        },
                        &mut stamp,
                    );
                    if !dev.has_nonlinear_charge() {
                        stamp.jq.fill(0.);
                    }
                    Ok((stamp.jf, stamp.jq))
                },
            )?;
        }
        if self.traits().osdi {
            let workspace = self.workspace.lock().unwrap();
            let mut pool = workspace.native.as_ref().unwrap().pool.lock().unwrap();
            for ((layout, arena), (recipe, _)) in self
                .core
                .layouts
                .iter()
                .zip(&mut pool.devices)
                .zip(self.core.recipes.iter())
            {
                let nodes: Vec<_> = layout.rows().iter().copied().map(Node).collect();
                let entries: Vec<_> = arena
                    .scatter()
                    .jacobian
                    .iter()
                    .map(|&(r, c)| (r as usize, c as usize))
                    .collect();
                let history = super::osdi::needs_snapshot(arena).then(|| arena.snapshot());
                let result = accumulate(
                    gradient,
                    &nodes,
                    &entries,
                    true,
                    recipe.model.eq_ignore_ascii_case("bsim4_ecl"),
                    f64::EPSILON.powf(0.2),
                    &mut |at| {
                        if let Some(image) = &history {
                            arena.restore(image).map_err(super::native_error)?;
                        }
                        let stamp = arena
                            .eval_dae_with_gmin(at, 0., abi::ANALYSIS_AC, self.core.gmin, true)
                            .map_err(super::native_error)?;
                        Ok((stamp.jr.to_vec(), stamp.jq.to_vec()))
                    },
                );
                if let Some(image) = &history {
                    arena.restore(image).map_err(super::native_error)?;
                }
                result?;
            }
        }
        Ok(())
    }
}

pub(super) fn point(
    frequency_hz: Option<f64>,
    output: Z,
    derivatives: Vec<Z>,
) -> Result<SensitivityPoint> {
    if !output.is_finite() || derivatives.iter().any(|z| !z.is_finite()) {
        return Err(error("non-finite sensitivity result"));
    }
    Ok(SensitivityPoint {
        frequency_hz,
        output,
        derivatives,
    })
}

#[cfg(test)]
mod dae_ir_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{api::AmsError, parse_netlist, DeviceEval, EvalFlags, EvalPoint, LocalStamp};
    use std::collections::HashSet;
    use std::sync::{Arc, Mutex};
    use std::thread::{self, ThreadId};

    #[test]
    fn shuffled_sens_shared_winding_is_bit_exact() -> Result<()> {
        let mut cards = [
            "Vin in 0 1 AC 1 32",
            "Rp in p {r}",
            "Lp p 0 1u",
            "Ra a 0 {2*r}",
            "La a 0 1u",
            "Rb b 0 {3*r}",
            "Lb b 0 1u",
            "Rc c 0 {4*r}",
            "Lc c 0 1u",
        ];
        let mut couplings = [("ka", "la", 0.4), ("kb", "lb", -0.3), ("kc", "lc", 0.2)];
        let mut reference = None;
        for shuffle in 0..18 {
            let deck = crate::parse_spice_str(
                &format!(
                    "Shared winding\n.param r=17\n{}\n.sens V(p) AC DEC 3 10k 100meg",
                    cards.join("\n")
                ),
                None,
            )?;
            // Like the CLI, bind K cards after resolving all named windings.
            let mut builder = deck.builtin_builder()?;
            let primary = builder.lookup_branch("lp")?;
            for (name, other, k) in couplings {
                let secondary = builder.lookup_branch(other)?;
                builder.mutual_inductance(name, (primary, secondary), (1e-6, 1e-6), k);
            }
            let c = builder.build()?;
            let sens = deck.sens.unwrap();
            let hz = sens.sweep.unwrap().frequencies()?;
            let table = c.ac_sensitivity(&hz, sens.output.resolve(&c)?, &Backend::Sparse)?;
            let columns: std::collections::BTreeMap<_, _> = table
                .parameters
                .iter()
                .enumerate()
                .map(|(i, (name, _))| {
                    let bits: Vec<_> = table
                        .points
                        .iter()
                        .map(|p| {
                            let v = p.derivatives[i];
                            (v.re.to_bits(), v.im.to_bits())
                        })
                        .collect();
                    (name.clone(), bits)
                })
                .collect();
            assert!(columns["lp"].iter().any(|&(re, _)| re != 0));
            assert_eq!(
                &columns,
                reference.get_or_insert_with(|| columns.clone()),
                "shuffle {shuffle}"
            );
            cards.rotate_left(1);
            couplings.swap(0, 1 + shuffle % 2);
        }
        Ok(())
    }

    #[test]
    fn skipped_primitives_do_not_reserve_device_names() {
        let mut b = CircuitBuilder::new();
        for kind in ['q', 'j', 't'] {
            b.record_sens_primitive("skipped", kind, None);
        }
        assert!(b.sens_devices.bjts.is_empty());
        assert!(b.sens_devices.jfets.is_empty());
        assert!(b.sens_devices.tlines.is_empty());
    }

    #[test]
    fn dae_ir_dc_table_matches_legacy_and_forward_on_real_workers() -> Result<()> {
        let mut deck = String::from(
            "Vdd supply 0 0.6
Vg gate 0 0.75
L1 supply rail 1u
R1 rail out 1k
C1 out 0 1p
D1 out 0 1e-14 0.026
M1 out gate 0 0 nch w=2u l=1u
.model nch NMOS(level=1 vto=0.4 kp=100u lambda=0.02)
",
        );
        // Exercise the real parallel gather even at eight workers.
        for i in 0..4100 {
            deck.push_str(&format!("Rload{i} out 0 1e8\n"));
        }
        let c = parse_netlist(&deck)?;
        let out = c.node("out").unwrap();
        let output = (out, GROUND);
        let backend = &Backend::Auto;
        let (x, lambda) = c.with_sweep_state(|c| c.dc_adjoint(output, backend, None))?;
        let parts = c.sens_partials(&x, false)?;
        let legacy = parts.dc_derivatives(&lambda)?;
        let (j, _) = c.jacobians(0., &x)?;
        let mut lu = crate::linear::SparseFactor::analyze(&j)?;
        lu.factor(&j)?;
        let mut reference = Vec::new();
        for workers in [1, 4, 8] {
            c.set_osdi_workers(workers);
            c.sens_trace().dc_threads = 0;
            let table = c.dc_sensitivity(output, backend)?;
            assert_eq!(c.sens_trace().dc_threads, workers);
            assert_eq!(table.parameters, parts.labels);
            let point = &table.points[0];
            assert_eq!(point.output.re.to_bits(), x[out.0].to_bits());
            let bits: Vec<_> = point.derivatives.iter().map(|z| z.re.to_bits()).collect();
            if workers == 1 {
                reference = bits;
            } else {
                assert_eq!(bits, reference);
            }
            for (p, ((name, _), value)) in
                table.parameters.iter().zip(&point.derivatives).enumerate()
            {
                assert_eq!(value.re.to_bits(), legacy[p].to_bits(), "{name}");
                if name.starts_with("rload") {
                    continue;
                }
                let mut rhs = vec![0.; x.len()];
                for s in parts.stamps.iter().filter(|s| s.param == p) {
                    for (node, sign) in [(s.rows.0, 1.), (s.rows.1, -1.)] {
                        if node != GROUND {
                            rhs[node.0] += sign * s.dc_rhs();
                        }
                    }
                }
                lu.solve(&mut rhs, &mut vec![0.; x.len()]);
                let want = rhs[out.0];
                assert!(
                    (value.re - want).abs() <= 1e-10 * want.abs().max(1.),
                    "{name}: {value:?} vs {want}"
                );
            }
            for name in ["r1", "d1.is", "m1.kp", "m1.vth0", "vg.dc"] {
                let p = parts.labels.iter().position(|(n, _)| n == name).unwrap();
                assert_ne!(point.derivatives[p].re, 0., "{name}");
            }
        }
        Ok(())
    }

    #[test]
    fn dae_ir_dc_table_rejects_an_unsupported_device_as_a_whole() -> Result<()> {
        let c = parse_netlist("V1 a 0 1\nR1 a out 1k\nS1 out 0 a 0 10 1e6 0.5 0")?;
        let output = (c.node("out").unwrap(), GROUND);
        c.sens_trace().dc_threads = 0;
        let table = c.dc_sensitivity(output, &Backend::Auto)?;
        assert_eq!(c.sens_trace().dc_threads, 0);
        let legacy = c.dc_design(&[output], &Backend::Auto)?;
        assert_eq!(table.parameters, legacy.parameters);
        assert_eq!(table.points[0].derivatives, legacy.points[0].derivatives);
        Ok(())
    }

    #[test]
    fn dae_ir_dc_table_requires_every_axis_even_when_lowering_succeeds() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let tile = b.thermal_node("tile");
        b.rth(tile, GROUND, 8.)?;
        let out = b.node("out");
        b.named_spice_resistor("r1", out, GROUND, 4., None)?;
        b.current(GROUND, out, Source::Dc(1.));
        let c = b.build()?;
        // Thermal power is a separate axis even though its nominal
        // conductance can be lowered as an ordinary linear link.
        try_lower_circuit(&c, 1)?;
        c.sens_trace().dc_threads = 0;
        let table = c.dc_sensitivity((out, tile), &Backend::Auto)?;
        assert_eq!(c.sens_trace().dc_threads, 0);
        assert_eq!(
            table.points[0].derivatives,
            [Z::new(1., 0.), Z::default(), Z::new(-8., 0.)]
        );
        Ok(())
    }

    #[test]
    fn mixed_device_adjoints_match_rebiased_central_differences() -> Result<()> {
        let nominal = [2., 0., 1.5, 10., 1e-10, 4e-6, 1000.];
        let build = |[e, g, f, h, isat, width, quiet]: [f64; 7]| {
            parse_netlist(&format!(
                "Vd d 0 DC 0.3 AC 0.02 30
Vin a 0 DC 0.45 AC 0.1
Rin a 0 1k
E1 gate 0 a 0 {e}
G1 d 0 gate 0 {g}
F1 d 0 Vin {f}
H1 h 0 Vin {h}
Rh h d 1k
D1 d 0 {isat:e} 0.025
M1 d gate 0 0 nch w={width:e} l=1u
.model nch NMOS(level=1 vto=0.4 kp=100u lambda=0.02 cgdo=1n)
Rquiet x 0 {quiet}"
            ))
        };
        let backend = &Backend::Sparse;
        let hz = [1e7];
        let c = build(nominal)?;
        let output = (c.branch("vd").unwrap(), GROUND);
        let dc = c.dc_sensitivity(output, backend)?;
        let ac = c.ac_sensitivity(&hz, output, backend)?;
        let sample = |params| -> Result<_> {
            let c = build(params)?;
            let branch = c.branch("vd").unwrap().0;
            Ok([
                Z::new(c.dc(0., backend)?[branch], 0.),
                c.map_ac_frequencies_ref(&hz, None, 1, backend, |p| p.x[branch])?[0],
            ])
        };
        let names = ["e1", "g1", "f1", "h1", "d1.is", "m1.w", "rquiet"];
        for (j, name) in names.into_iter().enumerate() {
            let step = if nominal[j] == 0. {
                1e-6
            } else {
                nominal[j] * 1e-4
            };
            let (mut plus, mut minus) = (nominal, nominal);
            plus[j] += step;
            minus[j] -= step;
            let (high, low) = (sample(plus)?, sample(minus)?);
            for (i, table) in [&dc, &ac].into_iter().enumerate() {
                let column = table.parameters.iter().position(|p| p.0 == name).unwrap();
                let d = table.points[0].derivatives[column];
                let fd = (high[i] - low[i]) * (1. / (plus[j] - minus[j]));
                assert!((d - fd).abs() <= 1e-6 * fd.abs(), "{name}: {d:?} vs {fd:?}");
                if name == "g1" {
                    // At zero transconductance the gain derivative still
                    // measures the full controlling voltage with reversed sign.
                    let expected = [-0.9, -0.2][i];
                    assert!((d - Z::new(expected, 0.)).abs() < 1e-14);
                }
                if name == "rquiet" {
                    assert_eq!(d, Z::default());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn noise_sensitivity_at_zero_resistance_uses_series_voltage_noise() -> Result<()> {
        let four_kt = 4. * crate::device::BOLTZMANN * 300.15;
        for (jumper, slope) in [
            ("0", four_kt),
            ("0 temp=77 m=2", 4. * crate::device::BOLTZMANN * 350.15 / 2.),
            ("quiet r=0", 0.),
        ] {
            let c = parse_netlist(&format!(
                "V1 a 0 AC 1\nR1 a b 1k\nRJ b o {jumper}\nR2 o 0 3k\n.model quiet R(isnoisy=0)"
            ))?;
            let out = (c.node("o").unwrap(), GROUND);
            let table = c.noise_sensitivity(&[1e3], out, None, &Backend::Auto)?;
            let point = &table.points[0];
            // At RJ = 0 the transfer derivatives of R1 and R2 noise cancel.
            // The jumper's own voltage noise sees a gain of 3/4.
            for (name, expected) in [
                ("r1", four_kt * 9. / 16.),
                ("rj", slope * 9. / 16.),
                ("r2", four_kt / 16.),
            ] {
                let j = table.parameters.iter().position(|p| p.0 == name).unwrap();
                let d = point.derivatives[j];
                assert!(
                    (d - Z::new(expected, 0.)).abs() < 1e-14 * four_kt,
                    "{name} {d:?}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn ac_zero_weight_does_not_hide_an_overflowing_solution() -> Result<()> {
        let c = parse_netlist("I1 0 a AC 1e308\nR1 a 0 10\nR2 b 0 1")?;
        let err = c
            .ac_sensitivity(&[1.], (c.node("b").unwrap(), GROUND), &Backend::Sparse)
            .unwrap_err();
        assert!(err.to_string().contains("non-finite"), "{err}");
        Ok(())
    }

    #[test]
    fn audit_current_driven_ac_resistance() -> Result<()> {
        for r in [1e200, 1e-200] {
            let c = parse_netlist(&format!("I1 0 a DC 0 AC 2 90\nR1 a 0 {r:e}"))?;
            let t = c.ac_sensitivity(&[1000.], (c.node("a").unwrap(), GROUND), &Backend::Sparse)?;
            let j = t.parameters.iter().position(|p| p.0 == "r1").unwrap();
            let d = t.points[0].derivatives[j];
            assert!((d - Z::new(0., 2.)).abs() < 1e-13, "R={r:e}, dV/dR={d:?}");
        }
        Ok(())
    }

    #[test]
    fn audit_large_frequency_resistive_sensitivity() -> Result<()> {
        let c = parse_netlist("I1 0 a DC 0 AC 1\nR1 a 0 10")?;
        let t = c.ac_sensitivity(
            &[f64::MAX],
            (c.node("a").unwrap(), GROUND),
            &Backend::Sparse,
        )?;
        assert_eq!(t.points[0].derivatives.last(), Some(&Z::new(1., 0.)));
        Ok(())
    }

    #[test]
    fn ac_capacitor_current_at_large_frequency_and_small_drive() -> Result<()> {
        let c = parse_netlist("V1 a 0 DC 0 AC 1e-300\nC1 a 0 1e-300")?;
        let t = c.ac_sensitivity(
            &[1e308],
            (c.branch("v1").unwrap(), GROUND),
            &Backend::Sparse,
        )?;
        let d = *t.points[0].derivatives.last().unwrap();
        assert_eq!(d.re, 0.);
        assert!((d.im / (-TAU * 1e8) - 1.).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn open_switch_has_zero_limiting_resistance_derivative() -> Result<()> {
        for form in ["conductance", "branch"] {
            let c = parse_netlist(&format!(
                "V1 a 0 DC 1 AC 1\nS1 a 0 0 a 2 inf 0.5 0\n.option switch={form}"
            ))?;
            let port = (c.branch("v1").unwrap(), GROUND);
            for t in [
                c.dc_sensitivity(port, &Backend::Auto)?,
                c.ac_sensitivity(&[1.], port, &Backend::Auto)?,
            ] {
                assert_eq!(t.points[0].output, Z::default());
                for suffix in ["s1.ron", "s1.roff"] {
                    let j = t.parameters.iter().position(|p| p.0 == suffix).unwrap();
                    assert_eq!(t.points[0].derivatives[j], Z::default());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn fixed_bjt_load_mismatch_matches_rebuilt_stage_at_one_and_twenty_workers() -> Result<()> {
        let stage = |rc: f64| {
            parse_netlist(&format!(
                "Vcc vcc 0 5
Vb base 0 SIN(0.8 0.05 1e6) AC 1
Rb base b 2k
Rc vcc out {rc}
Re e 0 200
Cload out 0 10p
Vprobe out out_p 0
Q1 out_p b e 0 npn_mod
.model npn_mod NPN(IS=1e-16 BF=100 VAF=50 CJE=0.5p CJC=0.2p TF=50p)"
            ))
        };
        let backend = &Backend::Sparse;
        let grid = [1e5, 1e6];
        let c = stage(2000.)?;
        let out = c.node("out").unwrap();
        let output = (out, GROUND);
        let samples = |rc| -> Result<_> {
            let mut side = stage(rc)?;
            let dc = side.operating_point(None, None, backend)?[out.0];
            let ac = side.ac_sweep(
                &crate::AcSweep {
                    scale: crate::AcScale::Lin,
                    points: 2,
                    start: grid[0],
                    stop: grid[1],
                },
                backend,
            )?;
            let stb = side.stb_sweep(&grid, "vprobe", backend)?;
            let hb = side.harmonic_balance(1e6, 7)?;
            Ok([
                Z::new(dc, 0.),
                ac[0].x[out.0],
                ac[1].x[out.0],
                stb[0].return_ratio,
                stb[1].return_ratio,
                hb.harmonics[0][out.0],
                hb.harmonics[1][out.0],
            ])
        };
        let lo = samples(1999.9)?;
        let hi = samples(2000.1)?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let draws = [[(0, 100.)]];
            let dc = c.dc_mismatch_projected(
                output,
                &[DcMismatchParameter::Primitive("rc".into())],
                &draws,
                None,
                backend,
            )?;
            assert!(dc.factors[0].sensitivity < 0.);
            assert_eq!(dc.variance, dc.factors[0].sensitivity.powi(2));
            let axes = [AcMismatchParameter::Primitive("rc".into())];
            let ac = c.ac_mismatch(&grid, output, &axes, &draws, None, backend)?;
            let stb = c.stb_mismatch(&grid, "vprobe", &axes, &draws, None, backend)?;
            let orbit = c.harmonic_balance(1e6, 7)?;
            let hb = c.hb_mismatch(&orbit, &[0, 1], output, &axes, &draws, None)?;
            let mut bits = vec![dc.variance.to_bits()];
            let changes = std::iter::once(Z::new(dc.factors[0].sensitivity, 0.))
                .chain(ac.points.iter().map(|p| p.sensitivities[0]))
                .chain(stb.points.iter().map(|p| p.sensitivities[0]))
                .chain(hb.points.iter().map(|p| p.sensitivities[0]));
            for (i, change) in changes.enumerate() {
                let expected = (hi[i] - lo[i]) * (100. / 0.2);
                assert!(
                    (change - expected).abs() < 1e-5 * expected.abs() + 1e-9,
                    "sample {i}: {change:?} vs {expected:?}"
                );
                bits.extend([change.re.to_bits(), change.im.to_bits()]);
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        let unsupported = [AcMismatchParameter::Primitive("q1.bf".into())];
        assert!(c
            .ac_mismatch(&grid, output, &unsupported, &[[(0, 1.)]], None, backend)
            .unwrap_err()
            .to_string()
            .contains("q1.bf"));
        Ok(())
    }

    #[test]
    fn parameter_samples_use_representable_spans() -> Result<()> {
        for value in [
            0.,
            -1e-6,
            f64::MIN_POSITIVE,
            f64::from_bits(1),
            -f64::from_bits(1),
        ] {
            let step = parameter_step(value);
            let (hi, lo, span) = parameter_bounds("m1.w", value, step)?;
            let (outer_hi, outer_lo, _) = parameter_bounds("m1.w", value, 2. * step)?;
            assert!(outer_lo < lo && lo < value && value < hi && hi < outer_hi);
            assert_eq!((hi - lo) / span, 1.);
        }
        for (value, step) in [
            (0., 0.),
            (1., f64::EPSILON / 4.),
            (f64::MAX, parameter_step(f64::MAX)),
        ] {
            let e = parameter_bounds("m1.w", value, step).unwrap_err();
            assert!(
                matches!(e, AmsError::ProtocolViolation(s) if s.contains("m1.w") && s.contains("step="))
            );
        }
        Ok(())
    }

    #[test]
    fn dc_invalid_resistance_is_rejected_before_sensitivity() {
        for r in ["NaN", "inf", "-inf"] {
            assert!(parse_netlist(&format!("I1 0 a 1\nR1 a 0 {r}")).is_err());
        }
        for r in [0., -0., -10., -1e-10, 5e-324, 1e-20, 1e-15, 1e-10, 1e-6] {
            let c = parse_netlist(&format!("I1 0 a 1\nR1 a 0 {r:e}")).unwrap();
            let t = c
                .dc_sensitivity((c.node("a").unwrap(), GROUND), &Backend::Auto)
                .unwrap();
            assert_eq!(t.points[0].output.re, r);
            assert_eq!(t.points[0].derivatives[1].re, 1.);
        }
    }

    #[test]
    fn dc_zero_and_signed_sources_have_absolute_derivatives() -> Result<()> {
        for (v, i) in [(0., 0.), (-2., -0.5), (0., -f64::from_bits(1))] {
            let c = parse_netlist(&format!("V1 a 0 {v:e}\nI1 0 b {i:e}\nR1 a b 4"))?;
            let t = c.dc_sensitivity((c.node("b").unwrap(), GROUND), &Backend::Auto)?;
            assert_eq!(
                t.parameters,
                [("v1.dc".into(), v), ("i1.dc".into(), i), ("r1".into(), 4.)]
            );
            let p = &t.points[0];
            assert_eq!(p.output, Z::new(v + 4. * i, 0.));
            assert_eq!(
                p.derivatives,
                [Z::new(1., 0.), Z::new(4., 0.), Z::new(i, 0.)]
            );
        }
        Ok(())
    }

    #[test]
    fn dc_tiny_resistance_preserves_finite_derivative_and_reports_overflow() -> Result<()> {
        // dV/dR = I even when I/R exceeds the largest representable stamp.
        let c = parse_netlist("I1 0 a 4\nR1 a 0 1e-308")?;
        let t = c.dc_sensitivity((c.node("a").unwrap(), GROUND), &Backend::Sparse)?;
        let d = &t.points[0].derivatives;
        assert!((d[0].re / 1e-308 - 1.).abs() < 1e-14);
        assert!((d[1].re - 4.).abs() < 1e-14);

        // With voltage drive the branch current derivative really is too large.
        let c = parse_netlist("V1 a 0 1\nR1 a 0 1e-200")?;
        let e = c
            .dc_sensitivity((c.branch("v1").unwrap(), GROUND), &Backend::Auto)
            .unwrap_err();
        assert!(
            matches!(e, AmsError::ProtocolViolation(s) if s.contains("non-finite") && s.contains("r1"))
        );
        Ok(())
    }

    #[test]
    fn dc_extreme_finite_voltage_preserves_resistance_derivative() -> Result<()> {
        for current in [1.4, -1.4] {
            let c = parse_netlist(&format!("I1 0 a {current}\nR1 a 0 1e308"))?;
            let t = c.dc_sensitivity((c.node("a").unwrap(), GROUND), &Backend::Sparse)?;
            let p = &t.points[0];
            assert!((p.output.re / 1e308 - current).abs() < 1e-14);
            assert!((p.derivatives[0].re / 1e308 - 1.).abs() < 1e-14);
            assert!((p.derivatives[1].re - current).abs() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn dc_on_switch_with_infinite_roff_keeps_zero_column() -> Result<()> {
        for form in ["conductance", "branch"] {
            let c = parse_netlist(&format!(
                "V1 a 0 1\nS1 a 0 a 0 2 inf 0.5 0\n.option switch={form}"
            ))?;
            let t = c.dc_sensitivity((c.branch("v1").unwrap(), GROUND), &Backend::Auto)?;
            assert_eq!(t.parameters[2], ("s1.roff".into(), f64::INFINITY));
            assert_eq!(t.points[0].output.re, -0.5);
            assert_eq!(t.points[0].derivatives[1].re, 0.25);
            assert_eq!(t.points[0].derivatives[2], Z::default());
        }
        Ok(())
    }

    #[test]
    fn ac_diffusion_uses_the_conduction_branch_at_breakdown_onset() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let branch = b.named_voltage("v", a, GROUND, Source::Dc(-1.), Z::new(1., 0.))?;
        b.record_sens_primitive("v", 'v', None);
        let tt = 1e-6;
        let cjo = 1e-9;
        b.diode_model(
            a,
            GROUND,
            crate::DiodeModel {
                isat: 1e-4,
                vt: 0.25,
                breakdown: Some((1., 1e-5)),
                capacitance: DiodeCapacitance::new(cjo, 1., 1., 0.5, tt)?,
                ..Default::default()
            },
        )?;
        let c = b.build()?;
        // At -BV the unshifted avalanche is still off. Centered
        // differences would sample its discontinuous conductance.
        let curvature = 1e-4 * (-4_f64).exp() / 0.25_f64.powi(2);
        let grid = (1..=41).map(|i| f64::from(i) * 1e6).collect::<Vec<_>>();
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let table = c.ac_sensitivity(&grid, (branch, GROUND), &Backend::Sparse)?;
            let mut bits = vec![];
            for (point, hz) in table.points.iter().zip(&grid) {
                let got = point.derivatives[0];
                let expected = Z::new(-curvature, -TAU * hz * (tt * curvature + cjo / 4.));
                assert!((got - expected).abs() < 1e-12 * expected.abs(), "{got:?}");
                bits.push((got.re.to_bits(), got.im.to_bits()));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn unshifted_breakdown_partials_follow_the_junction_tangent() -> Result<()> {
        let cap = DiodeCapacitance::new(0., 1., 0.5, 0.5, 2e-9)?;
        let build = |[isat, vt]: [f64; 2]| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.diode_model(
                a,
                GROUND,
                crate::DiodeModel {
                    isat,
                    vt,
                    breakdown: Some((4., 2e-12)),
                    capacitance: cap,
                    ..Default::default()
                },
            )?;
            Ok(b.diodes.pop().unwrap())
        };
        let params = [1e-12, 0.03125];
        let d = build(params)?;
        assert_eq!(d.tangent(-0.).1.to_bits(), (-0_f64).to_bits());
        // Include the onset (still forward only) and the reverse linear tail.
        for v in [-4.03125, -4., -3.96875, -7.] {
            for (j, (name, value, part)) in diode_partials(&d, v, cap).enumerate() {
                let mut hi = params;
                let mut lo = params;
                hi[j] += value * 1e-6;
                lo[j] -= value * 1e-6;
                let (_, ih, gh) = build(hi)?.tangent(v);
                let (_, il, gl) = build(lo)?.tangent(v);
                let di = (ih - il) / (hi[j] - lo[j]);
                let dg = (gh - gl) / (hi[j] - lo[j]);
                for (got, expected) in [
                    (part.rhs, -di),
                    (part.g, dg),
                    (part.q, cap.tt * di),
                    (part.c, cap.tt * dg),
                ] {
                    assert!(
                        (got - expected).abs() <= 1e-7 * expected.abs() + 1e-60,
                        "{name} at {v}: {got:e} vs {expected:e}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn zero_is_breakdown_mismatch_evaluates_only_requested_axes() -> Result<()> {
        let c = parse_netlist(
            "V1 d 0 DC -49.99 AC 1
D1 d 0 dm
.model dm d(is=0 bv=50 ibv=1m ikf=10m)",
        )?;
        let output = (c.branch("v1").unwrap(), GROUND);
        let draws = [[(0, 1.)]];
        let dc = |name: &str| {
            let axes = [DcMismatchParameter::Primitive(name.into())];
            c.dc_mismatch_projected(output, &axes, &draws, None, &Backend::Auto)
        };
        let ac = |name: &str| {
            let axes = [AcMismatchParameter::Primitive(name.into())];
            c.ac_mismatch(&[1e3], output, &axes, &draws, None, &Backend::Auto)
        };
        let bias = dc("D1.VT")?.parameters[0].derivative;
        let gain = ac("D1.VT")?.points[0].derivatives[0];
        assert!(bias.is_finite() && bias > 0.);
        assert!(gain.is_finite() && gain.re > 0.);
        for err in [dc("D1.IS").unwrap_err(), ac("D1.IS").unwrap_err()] {
            assert!(err.to_string().contains("use a positive IS"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn dc_diode_bias_matches_independent_central_differences() -> Result<()> {
        let build = |[v, i, r]: [f64; 3]| {
            let deck = crate::parse_spice_str(&format!(
                "diode bias\nV1 a 0 {v:e}\nI1 out 0 {i:e}\nR1 a out {r:e}\nD1 out 0 1e-13 0.026\n.option reltol=1e-12 vntol=1e-13 abstol=1e-16"
            ), None)?;
            // This deck contains only built-in elements.
            unsafe { deck.build_circuit() }
        };
        let nominal = [0.75, 0., 1000.];
        let c = build(nominal)?;
        let out = c.node("out").unwrap();
        let table = c.dc_sensitivity((out, GROUND), &Backend::Sparse)?;
        let forward = |params| Ok::<_, AmsError>(build(params)?.dc(0., &Backend::Auto)?[out.0]);
        for (j, step) in [1e-5, 1e-9, 0.01].into_iter().enumerate() {
            let (mut hi, mut lo) = (nominal, nominal);
            hi[j] += step;
            lo[j] -= step;
            let fd = (forward(hi)? - forward(lo)?) / (hi[j] - lo[j]);
            let got = table.points[0].derivatives[j].re;
            assert!(
                (got - fd).abs() < 1e-6 * fd.abs(),
                "axis {j}: {got:e} vs {fd:e}"
            );
        }
        Ok(())
    }

    #[test]
    fn dc_resolved_ground_matches_operating_point() -> Result<()> {
        // A weak but representable shunt fixes the common voltage. Include an
        // independent MNA block so the exemption must be local to the pair.
        for (r, shunt) in [(1., 1e15), (2_f64.powi(-20), 2_f64.powi(28))] {
            let c = parse_netlist(&format!(
                "I1 b a 1\nR1 a b {r:e}\nR2 b 0 {shunt:e}\nV1 c 0 1"
            ))?;
            let a = c.node("a").unwrap();
            let run = |workers| -> Result<_> {
                c.set_osdi_workers(workers);
                let op = c.dc(0., &Backend::Auto)?;
                let t = c.dc_sensitivity((a, GROUND), &Backend::Auto)?;
                let p = &t.points[0];
                assert_eq!(p.output.re, op[a.0]);
                assert_eq!(p.output.re, r);
                assert_eq!(p.derivatives[0].re, r);
                assert_eq!(p.derivatives[1].re, 1.);
                assert_eq!(p.derivatives[2].re, 0.);
                Ok(p.derivatives
                    .iter()
                    .map(|z| z.re.to_bits())
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn dc_singular_and_nearly_floating_jacobians_report_failure() -> Result<()> {
        // The all-zero bias satisfies KCL even when the derivative is undefined.
        for (cards, reason) in [
            ("I1 a 0 0", "singular"),
            ("R1 a b 1", "singular"),
            ("R1 a b 1\nR2 b 0 1e17", "singular"), // shunt rounds away
            ("R1 a 0 1\nR2 b c 1\nG1 b 0 c 0 1e-15", "ill-conditioned"),
            ("V1 a 0 0\nV2 a 0 1", "ideal constraint conflict"),
        ] {
            let c = parse_netlist(cards)?;
            let e = c
                .dc_sensitivity((c.node("a").unwrap(), GROUND), &Backend::Auto)
                .unwrap_err();
            assert!(
                matches!(&e, AmsError::ProtocolViolation(s) if s.contains("DC sensitivity") && s.contains(reason)),
                "{cards}: {e}"
            );
        }
        Ok(())
    }

    struct Shunt {
        node: Node,
        threads: Arc<Mutex<HashSet<ThreadId>>>,
    }

    impl DeviceEval for Shunt {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.node)
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.clear(1);
            let v = p.x[0];
            if v != 0. {
                self.threads.lock().unwrap().insert(thread::current().id());
            }
            let (sin, cos) = (1e6 * v).sin_cos();
            s.f[0] = v + (1. - cos) / 1e6;
            s.jf[0] = 1. + sin;
            EvalFlags::default()
        }
    }

    #[test]
    fn numerical_diode_curvature_resolves_nearly_common_mode_drive() -> Result<()> {
        // Exercise the numerical path independently of DiodeCharge's analytic
        // curvature. Both quadratures have a large common-mode component.
        let mut b = CircuitBuilder::new();
        let (a, k) = (b.node("a"), b.node("k"));
        let drive = Z::new(1., -2.);
        let branch = b.named_voltage("v1", a, GROUND, Source::Dc(0.), drive)?;
        b.record_sens_source("v1", None)?;
        b.named_voltage("v2", k, GROUND, Source::Dc(0.), drive * 0.99998)?;
        let mut diode = crate::device::NonlinearDiode::new(a, k, 1e-14, 0.026);
        diode.cj = 100e-12;
        diode.pb = 1.;
        diode.tt = 0.;
        let curvature = Z::new(
            diode.isat / diode.vt.powi(2),
            TAU * 1e7 * diode.cj * diode.mj,
        );
        b.device(Box::new(diode));
        let table = b
            .build()?
            .ac_sensitivity(&[1e7], (branch, GROUND), &Backend::Auto)?;
        let actual = table.points[0].derivatives[0];
        let expected = drive * -2e-5 * curvature;
        assert!(
            (actual - expected).abs() < 1e-6 * expected.abs(),
            "{actual:?}"
        );
        Ok(())
    }

    #[test]
    fn small_control_current_preserves_ac_curvature_sign() -> Result<()> {
        struct Limiter([Node; 2], f64);
        impl DeviceEval for Limiter {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                s.clear(2);
                let x = p.x[1] / self.1;
                let y = x.tanh();
                s.f[0] = self.1 * (y + 0.1 * x * x);
                s.jf[1] = 1. - y * y + 0.2 * x;
                EvalFlags::default()
            }
        }
        for scale in [1e-9, 1e-14] {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            let sense = b.node("sense");
            let control = b.voltage(sense, GROUND, Source::Dc(0.));
            b.resistor(out, GROUND, 1.);
            b.device(Box::new(Limiter([out, control], scale)));
            let drive = Z::new(scale, -2. * scale);
            b.named_current("i1", GROUND, sense, Source::Dc(0.5 * scale), drive)?;
            b.record_sens_primitive("i1", 'i', None);
            let c = b.build()?;
            // Vout = -I_limiter. Saturated samples see only the quadratic term.
            let y = 0.5_f64.tanh();
            let expected = drive * ((2. * y * (1. - y * y) - 0.2) / scale);
            let run = |workers| -> Result<Vec<_>> {
                c.set_osdi_workers(workers);
                let grid = (1..=41).map(f64::from).collect::<Vec<_>>();
                let table = c.ac_sensitivity(&grid, (out, GROUND), &Backend::Sparse)?;
                Ok(table
                    .points
                    .iter()
                    .map(|p| {
                        let d = p.derivatives[0];
                        assert!((d - expected).abs() < 1e-6 * expected.abs(), "{d:?}");
                        [d.re.to_bits(), d.im.to_bits()]
                    })
                    .collect())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn saturated_symmetric_samples_cannot_certify_ac_curvature() -> Result<()> {
        const SCALE: f64 = 1e-14;
        struct ShapedCurrent([Node; 2]);
        impl DeviceEval for ShapedCurrent {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                s.clear(2);
                let x = p.x[1] / SCALE;
                let y = x.tanh();
                // The mean Jacobian equals its center even on the outer plateau.
                s.f[0] = SCALE * (0.5 * y * y - 0.1 * x * x);
                s.jf[1] = y * (1. - y * y) - 0.2 * x;
                EvalFlags::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let sense = b.node("sense");
        let control = b.voltage(sense, GROUND, Source::Dc(0.));
        b.resistor(out, GROUND, 1.);
        b.device(Box::new(ShapedCurrent([out, control])));
        b.named_current("i1", GROUND, sense, Source::Dc(0.), Z::new(SCALE, 0.))?;
        b.record_sens_primitive("i1", 'i', None);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let table = c.ac_sensitivity(&[1.], (out, GROUND), &Backend::Sparse)?;
            let d = table.points[0].derivatives[0].re;
            assert!((d + 0.8).abs() < 1e-6, "{d}");
            Ok(d.to_bits())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn weak_ac_bias_derivatives_respect_worker_count_and_match_bitwise() -> Result<()> {
        weak_shunt_response(false)
    }

    #[test]
    fn unrelated_ac_drive_preserves_weak_shunt_derivative() -> Result<()> {
        weak_shunt_response(true)
    }

    fn weak_shunt_response(strong_neighbor: bool) -> Result<()> {
        let mut b = CircuitBuilder::new();
        let node = b.node("out");
        let threads = Arc::new(Mutex::new(HashSet::new()));
        b.device(Box::new(Shunt {
            node,
            threads: threads.clone(),
        }));
        let drive = Z::new(1e-30, -2e-30);
        b.named_current("i1", GROUND, node, Source::Dc(0.), drive)?;
        b.record_sens_primitive("i1", 'i', None);
        if strong_neighbor {
            let other = b.node("other");
            b.device(Box::new(Shunt {
                node: other,
                threads: threads.clone(),
            }));
            b.named_current("i2", GROUND, other, Source::Dc(0.), Z::new(1., 2.))?;
        }
        let c = b.build()?;
        let run = |workers| -> Result<Vec<_>> {
            threads.lock().unwrap().clear();
            c.set_osdi_workers(workers);
            let grid = (1..=41).map(f64::from).collect::<Vec<_>>();
            let table = c.ac_sensitivity(&grid, (node, GROUND), &Backend::Sparse)?;
            assert_eq!(threads.lock().unwrap().len(), workers);
            // At zero bias G = 1 and G' = 1e6, so d(Iac/G)/dIdc = -1e6 Iac.
            let expected = drive * -1e6;
            let mut bits = Vec::new();
            for point in table.points {
                let d = point.derivatives[0];
                assert!((d - expected).abs() < 1e-6 * expected.abs(), "{d:?}");
                bits.push([point.output.re, point.output.im, d.re, d.im].map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }
}
