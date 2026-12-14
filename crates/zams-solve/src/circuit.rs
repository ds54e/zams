use crate::postmortem::{NewtonEvidence, StageFailure, TopFive};
use crate::NortonRamp;
use std::ops::ControlFlow::{self, Break, Continue};
use std::sync::atomic::AtomicBool;
use zams_osdi::SlotClass;
#[path = "hb.rs"]
mod hb;
pub(crate) use hb::continue_from;
#[cfg(test)]
pub(crate) use hb::fft;
pub use hb::{
    AutoHb, EnvelopeOptions, EnvelopeTrace, EnvelopeWork, HarmonicBalance, HbAdjoint,
    HbCrossNoisePoint, HbMismatch, HbMismatchParameter, HbMismatchPoint, HbNoisePoint,
    HbPhaseNoisePoint, HbSpBand, HbSpFullPoint, HbSpPlan, HbSpPoint, HotPortPoint, LoadPullPoint,
    QpHarmonicBalance, QpLattice, QpOptions,
};
#[path = "lti.rs"]
mod lti;
pub use lti::{NoisePoint, PoleZero, PortPoint, StabilityPoint, XfPoint, XfSource, XfTable};
#[path = "sens.rs"]
mod sens;
pub use sens::{
    AcMismatch, AcMismatchParameter, AcMismatchPoint, AcMismatchPolar, AcRatioMismatch,
    AcRatioMismatchPoint, DcMismatch, DcMismatchAxis, DcMismatchContribution, DcMismatchDerivative,
    DcMismatchFactor, DcMismatchParameter, DcMismatchProjection, IqImbalance, SensitivityPoint,
    SensitivityTable, StbMetric, StbMismatch, StbMismatchPoint, XfPath,
};
#[path = "sweep.rs"]
mod sweep;
pub use sweep::{AcPoint, AcScale, AcSweep, DcPoint, NestedDcPoint, TransferFunction};

#[path = "circuit_components.rs"]
mod circuit_components;
pub use circuit_components::{
    BoundaryVeto, BoundaryVetoReason, CircuitComponents, DcBoundary, IslandReport,
};
#[path = "circuit_fork.rs"]
mod circuit_fork;
#[path = "tline.rs"]
mod tline;
use tline::Line;
pub(crate) use tline::LineHistory;
pub use tline::{DelayTap, Tline};
#[path = "diagnosis.rs"]
mod diagnosis;
use diagnosis::Kvl;
pub use diagnosis::{ConflictTerm, ConstraintAnalysis, IdealConflict, SourceLine};
#[path = "dc.rs"]
mod dc;
#[path = "osdi.rs"]
mod osdi;
pub(crate) use crate::tral::TralImage;
pub use crate::tral::{TralConfig, TralStats};
use crate::{
    api::{AmsValue, Coupling},
    device::{
        Bjt, Breakdown, DeviceEval, DiodeCapacitance, DiodeCharge, DiodeModel, EvalPoint,
        LocalStamp, Mos1, NonlinearCapacitor, NonlinearDiode, PowerLaw,
    },
    driver_breaks::Drivers,
    error,
    linear::{all_rows, Backend, Factorization, Matrix, Metrics, DENSE_MAX},
    PortReports, Result, SsL2e,
};
pub(crate) use osdi::{is_fatal_osdi_error, native_error};
pub use osdi::{
    DeckModelCache, MosOperatingPoint, NewtonTiming, PelgromMismatch, PelgromParameter,
};
use osdi::{Libraries, Native};
use std::{collections::BTreeMap, sync::Arc, time::Instant};
pub(crate) const SPICE_STORAGE_REFERENCE: f64 = 1e-14;
const THERMAL_X_ATOL: f64 = 1e-4; // K
const THERMAL_F_ATOL: f64 = 1e-9; // W
const THERMAL_Q_ATOL: f64 = 1e-12; // J
const THERMAL_TRUST_RADIUS: f64 = 10.; // K

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct Node(pub usize);
pub const GROUND: Node = Node(usize::MAX);
pub fn voltage(x: &[f64], n: Node) -> f64 {
    if n == GROUND {
        0.
    } else {
        x[n.0]
    }
}

#[derive(Clone, Debug)]
pub enum Source {
    Dc(f64),
    Pwl(Vec<(f64, f64)>),
    Pulse(PulseWaveform),
    Analytic(crate::AnalyticWaveform),
}
pub(crate) fn whole_cycles(cycles: f64) -> bool {
    cycles == 0.
        || cycles.is_finite()
            && cycles.round() >= 1.
            && (cycles - cycles.round()).abs() <= (32. * f64::EPSILON * cycles).min(1e-8)
}
impl Source {
    pub fn value(&self, t: f64) -> f64 {
        match self {
            Self::Dc(v) => *v,
            Self::Analytic(w) => w.sample(t).0,
            Self::Pwl(p) => pwl_value(p, t),
            Self::Pulse(p) => pwl_value(&p.points(t), t),
        }
    }
    fn slope(&self, t: f64) -> f64 {
        match self {
            Self::Dc(_) => 0.,
            Self::Analytic(w) => w.sample(t).1,
            Self::Pwl(p) => pwl_slope(p, t),
            Self::Pulse(p) => pwl_slope(&p.points(t), t),
        }
    }
    fn valid(&self) -> bool {
        match self {
            Self::Dc(v) => v.is_finite(),
            Self::Analytic(_) => true,
            Self::Pulse(p) => p.valid(),
            Self::Pwl(p) => {
                !p.is_empty()
                    && p.iter()
                        .all(|(t, v)| t.is_finite() && *t >= 0. && v.is_finite())
                    && p.windows(2).all(|w| w[0].0 < w[1].0)
            }
        }
    }
}
/// Periodic piecewise-linear source. Only the current cycle is materialized, on the stack.
#[derive(Clone, Copy, Debug)]
pub struct PulseWaveform {
    pub lo: f64,
    pub hi: f64,
    pub delay: f64,
    pub rise: f64,
    pub fall: f64,
    pub width: f64,
    pub period: f64,
}

impl PulseWaveform {
    fn active_duration(&self) -> f64 {
        // Decimal conversion and two additions can put an exactly full
        // pulse a few ulps above the period. Use the same edge everywhere.
        let end = self.rise + self.width + self.fall;
        if end > self.period && end - self.period <= 4. * f64::EPSILON * self.period {
            self.period
        } else {
            end
        }
    }

    fn periodic_start(&self) -> f64 {
        // A delay inside the preceding low plateau is just a phase shift.
        self.delay - (self.period - self.active_duration())
    }

    pub(crate) fn valid(&self) -> bool {
        self.lo.is_finite()
            && self.hi.is_finite()
            && self.delay.is_finite()
            && self.delay >= 0.
            && self.rise > 0.
            && self.fall > 0.
            && self.width >= 0.
            && self.period.is_finite()
            && self.period >= self.active_duration()
    }

    fn points(&self, t: f64) -> [(f64, f64); 5] {
        let cycle_start = |cycle: f64| cycle.mul_add(self.period, self.delay);
        let mut k = (t - self.delay).div_euclid(self.period).max(0.);
        // Division can round to the adjacent cycle at a represented edge.
        if k > 0. && cycle_start(k) > t {
            k -= 1.;
        } else if cycle_start(k + 1.) <= t {
            k += 1.;
        }
        let start = cycle_start(k);
        let next = cycle_start(k + 1.);
        let high = self.rise + self.width;
        let end = self.active_duration();
        let edge = |offset: f64| {
            if offset == self.period {
                next
            } else {
                (start + offset).min(next)
            }
        };
        [
            (start, self.lo),
            (edge(self.rise), self.hi),
            (edge(high), self.hi),
            (edge(end), self.lo),
            (next, self.lo),
        ]
    }

    fn next_break(&self, t: f64) -> Option<f64> {
        if t < self.delay {
            return Some(self.delay);
        }
        self.points(t)
            .into_iter()
            .map(|(s, _)| s)
            .find(|&s| s > t && s.is_finite())
    }
}

pub(crate) fn pwl_value(p: &[(f64, f64)], t: f64) -> f64 {
    let k = p.partition_point(|&(s, _)| s <= t);
    if k == 0 {
        return p[0].1;
    }
    if k == p.len() {
        return p[k - 1].1;
    }
    let (a, v) = p[k - 1];
    let (b, w) = p[k];
    v + (w - v) * ((t - a) / (b - a))
}
pub(crate) fn pwl_slope(p: &[(f64, f64)], t: f64) -> f64 {
    let k = p.partition_point(|&(s, _)| s <= t);
    if k > 0 && k < p.len() {
        return (p[k].1 - p[k - 1].1) / (p[k].0 - p[k - 1].0);
    }
    0.
}
#[derive(Clone, Debug)]
pub struct Switch {
    pub p: Node,
    pub n: Node,
    pub control: Option<(Node, Node)>,
    pub ron: f64,
    pub roff: f64,
    pub threshold: f64,
    pub hysteresis: f64,
    pub on: bool,
}
impl Switch {
    // A charge constraint can replace both terminal KCL rows at a jump.
    // Keep a pivot for the branch current in the switch equation itself.
    const MIN_BRANCH_RON: f64 = 1e-12;

    fn branch_ron(&self) -> f64 {
        self.ron.max(Self::MIN_BRANCH_RON)
    }

    // ON: Vp - Vn - Ron I = 0. OFF: Goff (Vp - Vn) - I = 0.
    fn branch_coefficients(&self) -> (f64, f64) {
        if self.on {
            (1., -self.branch_ron())
        } else {
            (1. / self.roff, -1.)
        }
    }

    fn resistance(&self) -> f64 {
        if self.on {
            self.ron
        } else {
            self.roff
        }
    }
}

/// Netlist-order lookup for consumers sampling a single physical diode.
#[derive(Clone, Debug)]
enum DiodeInstance {
    Standard(usize),
    Foundry {
        has_flicker: bool,
        junctions: std::ops::Range<usize>,
        resistors: std::ops::Range<usize>,
    },
}

#[derive(Clone, Debug)]
struct Diode {
    kf: f64,
    af: f64,
    series_resistor: Option<usize>,
    breakdown: Option<Breakdown>,
    cap_scale: Option<Box<crate::device::DepletionScale>>,
    level_one_area: Option<f64>,
    nominal_is: f64,
    nominal_vt: f64,
    log_is_scale: f64,
    p: Node,
    n: Node,
    isat: f64,
    vt: f64,
}
/// Structural properties used by Newton, factor caching, and quiescence proofs.
#[derive(Clone, Copy, Debug)]
pub struct Traits {
    pub nl_static: bool,
    pub nl_charge: bool,
    pub osdi: bool,
    pub smooth_src: bool,
}
impl Traits {
    pub(crate) fn nonlinear(self) -> bool {
        self.nl_static || self.nl_charge || self.osdi
    }
    pub(crate) fn can_prove_clear(self) -> bool {
        !(self.nl_charge || self.osdi || self.smooth_src)
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum StorageKind {
    Linear,
    Device,
    Integrator,
}

#[derive(Clone, Debug)]
struct ChargeModel {
    kind: Vec<StorageKind>,
    // Rows whose entire storage consists of multiple linear capacitors.
    shared_caps: Vec<bool>,
    diffusion_rows: Vec<bool>,
    corners: Vec<(Node, Node, f64)>,
    lin: Matrix,
    pat: Matrix,
    atol: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct JumpSeed {
    pub x_minus: Arc<[f64]>,
    pub q_minus: Arc<[f64]>,
}

#[derive(Clone)]
struct Device(Arc<dyn DeviceEval>);

fn terminal_bias(device: &dyn DeviceEval, bias: &[f64]) -> Vec<f64> {
    device.nodes().iter().map(|&n| voltage(bias, n)).collect()
}

fn valid_noise_nodes(p: Node, n: Node, dim: usize) -> bool {
    [p, n]
        .into_iter()
        .all(|node| node == GROUND || node.0 < dim)
}

impl Device {
    fn flicker_sources(&self, local: &[f64], dim: usize) -> Result<Vec<(Node, Node, PowerLaw)>> {
        let sources = self.0.flicker_noise_sources(local)?;
        for &(p, n, law) in &sources {
            if !valid_noise_nodes(p, n, dim)
                || !law.pwr.is_finite()
                || law.pwr < 0.
                || !law.exp.is_finite()
            {
                return Err(error("invalid device flicker noise source"));
            }
        }
        Ok(sources)
    }

    fn require_white(&self, local: &[f64], dim: usize, analysis: &str) -> Result<()> {
        if self.0.noise_capability() == crate::NoiseCapability::Colored {
            return Err(error(format!(
                "{analysis} does not support a declared 1/f flicker noise source"
            )));
        }
        if self
            .flicker_sources(local, dim)?
            .iter()
            .any(|s| s.2.pwr > 0.)
        {
            return Err(error(format!(
                "{analysis} does not support nonzero device flicker noise"
            )));
        }
        Ok(())
    }

    fn white_sources(&self, local: &[f64], dim: usize) -> Result<Vec<(Node, Node, f64)>> {
        let sources = self.0.white_noise_sources(local)?;
        for &(p, n, psd) in &sources {
            if !valid_noise_nodes(p, n, dim) || !psd.is_finite() || psd < 0. {
                return Err(error("invalid device white noise source"));
            }
        }
        Ok(sources)
    }
}
impl std::fmt::Debug for Device {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("Device").field(&self.0.nodes()).finish()
    }
}
#[derive(Clone)]
struct SmoothCurrent(Node, Node, Arc<dyn Fn(f64) -> (f64, f64) + Send + Sync>);
impl std::fmt::Debug for SmoothCurrent {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("SmoothCurrent")
            .field(&self.0)
            .field(&self.1)
            .finish()
    }
}
/// Index of a DE/MS Norton boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NortonPortId(pub(crate) usize);
pub const DEFAULT_NORTON_G_PUB: f64 = 1e-3;

/// Which voltage-level crossings publish. The band follows both directions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NortonDirection {
    #[default]
    Both,
    Rise,
    Fall,
}

impl NortonDirection {
    pub(crate) fn accepts(self, rising: bool) -> bool {
        self == Self::Both || (self == Self::Rise) == rising
    }
}

#[derive(Clone, Debug)]
pub(crate) struct NortonPort {
    pub node: Node,
    pub return_node: Node,
    pub ref_node: Node,
    pub levels: Arc<[f64]>,
    pub direction: NortonDirection,
    pub slope: Option<f64>,
    pub g_pub: f64,
    pub delta_abs: f64,
    pub delta_rel: f64,
    pub transition: f64,
}

impl NortonPort {
    fn stencil(&self) -> Stencil {
        stencil(self.node, self.return_node, self.return_node)
    }

    pub(crate) fn terminal_voltage(&self, x: &[f64]) -> f64 {
        x[self.node.0] - voltage(x, self.return_node)
    }

    pub(crate) fn dense_voltage(&self, step: &crate::DenseStep, u: f64) -> f64 {
        step.sample_at(u).map_or_else(
            || step.sample_polynomial(|x| self.terminal_voltage(x)).at(u),
            |x| self.terminal_voltage(x),
        )
    }

    pub(crate) fn has_triggers(&self) -> bool {
        !self.levels.is_empty() || self.slope.is_some()
    }

    pub(crate) fn sense(&self, x: &[f64]) -> f64 {
        x[self.node.0] - voltage(x, self.ref_node)
    }
}

pub(crate) fn canonical_norton_drive(g: f64, j: f64) -> Result<(f64, f64)> {
    if !g.is_finite() || g < 0. || !j.is_finite() {
        return Err(error("Norton drive requires finite g >= 0 and finite j"));
    }
    Ok((AmsValue::canonical_f64(g), AmsValue::canonical_f64(j)))
}

/// Converts one copy's source amplitudes to the total stamped by the solver.
/// Elaboration applies this to declared values. After registration only
/// replacement values (DC sweeps and bias overrides) need conversion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SourceMultiplier(f64);

impl SourceMultiplier {
    pub const ONE: Self = Self(1.);

    /// Validate the product of inherited and local instance multipliers.
    pub fn new(m: f64) -> Result<Self> {
        if !m.is_finite() || m <= 0. {
            return Err(error("instance multiplier m must be finite and positive"));
        }
        Ok(Self(m))
    }

    /// Convert a declared amplitude to its total. Pass unscaled coordinates
    /// to DC sweeps and bias overrides, which perform this conversion internally.
    pub fn apply(self, value: f64) -> Result<f64> {
        let total = value * self.0;
        if !total.is_finite() {
            return Err(error("non-finite scaled source value"));
        }
        Ok(total)
    }
}

#[derive(Clone, Copy, Debug)]
struct NamedSource {
    index: usize,
    ac: crate::Complex64,
    multiplier: SourceMultiplier,
}

impl NamedSource {
    fn swept(self, value: f64) -> Result<(usize, f64)> {
        Ok((self.index, self.multiplier.apply(value)?))
    }
}

#[derive(Clone, Copy, Debug)]
struct RfPort {
    p: Node,
    n: Node,
    z0: f64,
    dc: f64,
    conductance_index: usize,
}

impl RfPort {
    fn inv_root(self) -> f64 {
        self.z0.sqrt().recip()
    }
}

#[derive(Default)]
pub struct CircuitBuilder {
    tlines: Vec<Line>,
    delay_taps: Vec<DelayTap>,
    channels: Vec<crate::passive::Channel>,
    controlled_sources: bool,
    transitions: Vec<crate::vams::Transition>,
    norton_ports: Vec<NortonPort>,
    rf_ports: Vec<RfPort>,
    tolerances: Option<[f64; 3]>,
    pub(crate) gmin: Option<f64>,
    libraries: Libraries,
    arenas: Vec<zams_osdi::OsdiArena>,
    pub(crate) tnom: Option<f64>,
    pub(crate) temp_c: Option<f64>,
    pub(crate) branches: BTreeMap<String, Node>,
    kvl: Vec<Kvl>,
    origins: diagnosis::Origins,
    ic_nodes: Vec<Node>,
    private_nodes: Vec<Node>,
    auxiliary_rows: Vec<Node>,
    pub(crate) initial_conditions: Vec<(String, f64, Option<SourceLine>)>,
    names: BTreeMap<String, Node>,
    init: Vec<f64>,
    g: Vec<(Node, Node, f64)>,
    sens_devices: Vec<(String, sens::Device)>,
    resistors: Vec<(Node, Node, f64)>,
    inductors: Vec<(Node, Node, Node, f64)>,
    capacitors: Vec<(Node, Node, f64)>,
    linear_branches: Vec<(Node, Node, Node, Node, f64)>,
    q: Vec<(Node, Node, f64)>,
    named_sources: BTreeMap<String, NamedSource>,
    sources: Vec<(Node, Node, Source)>,
    // Optional DC operating bias of an otherwise time-varying source.
    source_bias: Vec<Option<f64>>,
    diodes: Vec<Diode>,
    diode_instances: Vec<DiodeInstance>,
    bjts: Vec<Arc<Bjt>>,
    devices: Vec<Device>,
    smooth: Vec<SmoothCurrent>,
    drivers: Vec<SsL2e>,
    switches: Vec<Switch>,
    switch_branches: BTreeMap<usize, Node>,
    caps: Vec<(Node, Node)>,
    voltage_terminals: Vec<Node>,
    diffusion_nodes: Vec<Node>,
    charge_atol: BTreeMap<Node, f64>,
}
// A qualified path wins. Within that path the final node identifier may
// itself contain literal dots or percent signs.
fn resolve_probe(names: &BTreeMap<String, Node>, name: &str) -> Option<Node> {
    let name = name.to_ascii_lowercase();
    if matches!(name.as_str(), "0" | "gnd") {
        return Some(GROUND);
    }
    names.get(&name).copied().or_else(|| {
        name.match_indices('.')
            .rev()
            .map(|(i, _)| i + 1)
            .chain([0])
            .find_map(|i| {
                let escaped = crate::escape_spice_name(&name[i..]);
                (escaped != name[i..])
                    .then(|| names.get(&format!("{}{escaped}", &name[..i])).copied())
                    .flatten()
            })
    })
}

impl CircuitBuilder {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn set_newton_tolerances(&mut self, reltol: f64, abstol: f64, vntol: f64) -> Result<()> {
        if ![reltol, abstol, vntol]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        {
            return Err(error("invalid Newton tolerance"));
        }
        self.tolerances = Some([reltol, abstol, vntol]);
        Ok(())
    }
    /// Associate a branch with its defining driver, or record a node's first terminal use.
    pub fn record_source_line(&mut self, row: Node, source: SourceLine) {
        if row != GROUND {
            self.origins.unknowns.entry(row).or_insert(source);
        }
    }

    /// Resolve a terminal while retaining its physical source location.
    pub fn node_at(&mut self, name: &str, source: Option<&SourceLine>) -> Node {
        let node = self.node(name);
        if let Some(source) = source {
            self.record_source_line(node, source.clone());
        }
        node
    }

    pub(crate) fn record_ic_line(&mut self, row: Node, source: SourceLine) {
        self.origins.initial.insert(row, source);
    }

    /// Attach the source location of a Verilog-AMS voltage contribution.
    pub fn record_transition_line(
        &mut self,
        id: crate::vams::TransitionId,
        source: SourceLine,
    ) -> Result<()> {
        let tr = self
            .transitions
            .get(id.0)
            .ok_or_else(|| error("unknown transition contribution"))?;
        self.record_source_line(tr.branch, source);
        Ok(())
    }

    pub fn node(&mut self, name: &str) -> Node {
        let key = name.to_ascii_lowercase();
        if key == "0" || key == "gnd" {
            return GROUND;
        }
        *self.names.entry(key).or_insert_with(|| {
            self.init.push(0.);
            Node(self.init.len() - 1)
        })
    }
    /// Allocate a voltage unknown outside the SPICE namespace.
    pub fn private_node(&mut self) -> Node {
        let node = self.branch();
        self.private_nodes.push(node);
        node
    }

    /// Look up an existing voltage terminal without allocating an unknown.
    pub fn probe_node(&self, name: &str) -> Option<Node> {
        resolve_probe(&self.names, name)
    }

    /// Resolve a branch that has already been stamped.
    pub fn lookup_branch(&self, name: &str) -> Result<Node> {
        self.branches
            .get(&name.to_ascii_lowercase())
            .copied()
            .ok_or_else(|| error(format!("unknown controlling branch {name}")))
    }

    pub fn ic(&mut self, n: Node, v: f64) {
        self.init[n.0] = v
    }
    pub(crate) fn spice_ic(&mut self, n: Node, v: f64) {
        self.ic(n, v);
        self.ic_nodes.push(n);
    }
    /// Allocate a private MNA row and unknown with no electrical gmin shunt.
    /// For a closed-loop `idt(u)`, stamp Q = state and F = -u on this row.
    /// The feedback equations must determine the state at the DC operating point.
    pub fn aux_unknown(&mut self) -> Node {
        let node = self.branch();
        self.auxiliary_rows.push(node);
        node
    }

    fn branch(&mut self) -> Node {
        self.init.push(0.);
        Node(self.init.len() - 1)
    }
    fn quad(entries: &mut Vec<(Node, Node, f64)>, p: Node, n: Node, c: Node, d: Node, v: f64) {
        entries.extend([(p, c, v), (p, d, -v), (n, c, -v), (n, d, v)])
    }
    pub fn resistor(&mut self, p: Node, n: Node, r: f64) {
        self.resistors.push((p, n, r));
        self.stamp_vccs(p, n, p, n, if r > 0. { 1. / r } else { f64::NAN });
    }
    pub(crate) fn valid_port_pair(&self, p: Node, n: Node) -> bool {
        p != n && [p, n].iter().all(|&v| v == GROUND || v.0 < self.init.len())
    }

    /// Register a differential power-wave port and return its zero-based sweep index.
    /// The open-circuit DC voltage is V(p) - V(n), and `z0` is real and in ohms.
    /// Its Norton equivalent loads every analysis. Only DUT elements generate noise.
    pub fn rf_port(&mut self, p: Node, n: Node, z0: f64, dc: f64) -> Result<usize> {
        if p == n
            || [p, n]
                .iter()
                .any(|&v| v != GROUND && v.0 >= self.init.len())
        {
            return Err(error("RF port requires two distinct, allocated terminals"));
        }
        if !z0.is_finite() || z0 <= 0. || !z0.recip().is_finite() || !(dc / z0).is_finite() {
            return Err(error("invalid RF reference impedance or DC voltage"));
        }
        let index = self.rf_ports.len();
        self.rf_ports.push(RfPort {
            p,
            n,
            z0,
            dc,
            conductance_index: self.linear_branches.len(),
        });
        self.stamp_vccs(p, n, p, n, z0.recip());
        self.current(n, p, Source::Dc(dc / z0));
        Ok(index)
    }
    pub fn capacitor(&mut self, p: Node, n: Node, c: f64) {
        Self::quad(&mut self.q, p, n, p, n, if c > 0. { c } else { f64::NAN });
        self.capacitors.push((p, n, c));
        self.caps.push((p, n))
    }
    pub(crate) fn semiconductor_capacitor(&mut self, p: Node, n: Node, c: f64) {
        if c == 0. {
            // A zero effective area and perimeter store no charge. Keep the
            // element index for parameter sensitivity without adding a storage row.
            self.capacitors.push((p, n, c));
        } else {
            self.capacitor(p, n, c);
        }
    }
    pub fn vccs(&mut self, p: Node, n: Node, c: Node, d: Node, g: f64) {
        self.controlled_sources = true;
        self.stamp_vccs(p, n, c, d, g);
    }
    fn stamp_vccs(&mut self, p: Node, n: Node, c: Node, d: Node, g: f64) {
        self.linear_branches.push((p, n, c, d, g));
        Self::quad(&mut self.g, p, n, c, d, g)
    }
    fn branch_kvl(
        &mut self,
        p: Node,
        n: Node,
        control: Option<(Node, Node, f64)>,
        source: Option<usize>,
    ) -> Node {
        let b = self.branch();
        self.linear_branches.push((p, n, b, GROUND, 1.));
        let start = self.linear_branches.len();
        self.linear_branches.push((b, GROUND, p, n, 1.));
        self.g
            .extend([(p, b, 1.), (n, b, -1.), (b, p, 1.), (b, n, -1.)]);
        if let Some((c, d, gain)) = control {
            self.linear_branches.push((b, GROUND, c, d, -gain));
            self.g.extend([(b, c, -gain), (b, d, gain)]);
        }
        self.kvl.push(Kvl {
            row: b,
            voltage_term: start,
            control_term: control.map(|_| start + 1),
            source,
        });
        b
    }
    pub fn vcvs(&mut self, p: Node, n: Node, c: Node, d: Node, gain: f64) -> Node {
        self.controlled_sources = true;
        self.branch_kvl(p, n, Some((c, d, gain)), None)
    }
    /// Complete a voltage law with a controlling voltage or branch current
    /// after forward references to other branch currents have been resolved.
    pub fn add_voltage_control(&mut self, row: Node, p: Node, n: Node, gain: f64) -> Result<()> {
        let i = self
            .kvl
            .binary_search_by_key(&row, |k| k.row)
            .map_err(|_| error("unknown voltage branch"))?;
        if self.kvl[i].control_term.is_some() {
            return Err(error("voltage branch already has a control"));
        }
        self.kvl[i].control_term = Some(self.linear_branches.len());
        self.vccs(row, GROUND, p, n, -gain);
        Ok(())
    }
    pub fn inductor(&mut self, p: Node, n: Node, l: f64) -> Node {
        let b = self.branch_kvl(p, n, None, None);
        self.inductors.push((p, n, b, l));
        self.q.push((b, b, if l > 0. { -l } else { f64::NAN }));
        b
    }
    pub(crate) fn set_next_source_bias(&mut self, value: f64) -> Result<()> {
        if !value.is_finite() {
            return Err(error("non-finite DC source value"));
        }
        self.source_bias.resize(self.sources.len(), None);
        self.source_bias.push(Some(value));
        Ok(())
    }
    pub fn current(&mut self, p: Node, n: Node, s: Source) {
        self.sources.push((n, p, s))
    }
    pub fn voltage(&mut self, p: Node, n: Node, s: Source) -> Node {
        let b = self.branch_kvl(p, n, None, Some(self.sources.len()));
        self.sources.push((b, GROUND, s));
        self.voltage_terminals.extend([p, n]);
        b
    }
    /// Add a Verilog-AMS transition voltage contribution to the MNA circuit.
    /// Times are seconds. A zero rise or fall uses the simulator minimum step.
    pub fn transition_voltage(
        &mut self,
        p: Node,
        n: Node,
        initial: f64,
        delay: f64,
        rise: f64,
        fall: f64,
    ) -> Result<crate::vams::TransitionId> {
        if !initial.is_finite()
            || [delay, rise, fall]
                .iter()
                .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(error("invalid transition parameters"));
        }
        let branch = self.voltage(p, n, Source::Dc(0.));
        let index = self.transitions.len();
        self.transitions.push(crate::vams::Transition::new(
            branch, initial, delay, rise, fall,
        ));
        Ok(crate::vams::TransitionId(index))
    }
    fn available_source_name(&self, name: &str) -> Result<String> {
        let key = name.to_ascii_lowercase();
        if key.is_empty()
            || self.named_sources.contains_key(&key)
            || self.branches.contains_key(&key)
        {
            return Err(error(format!("empty or duplicate source name '{name}'")));
        }
        Ok(key)
    }

    /// Register an independent source for named DC sweeps and AC excitation.
    fn name_source(
        &mut self,
        name: &str,
        ac: crate::Complex64,
        multiplier: SourceMultiplier,
    ) -> Result<()> {
        let key = self.available_source_name(name)?;
        if !ac.is_finite() {
            return Err(error("non-finite AC excitation"));
        }
        self.named_sources.insert(
            key,
            NamedSource {
                index: self.sources.len(),
                ac,
                multiplier,
            },
        );
        Ok(())
    }

    /// Independent source from p to n, with an AC current phasor in amperes.
    pub fn named_current(
        &mut self,
        name: &str,
        p: Node,
        n: Node,
        s: Source,
        ac: crate::Complex64,
    ) -> Result<()> {
        self.named_current_scaled(name, p, n, s, ac, 1.)
    }

    /// Register an elaborated current source with its total waveform and AC
    /// phasor. DC sweeps and operating-point overrides are always per copy.
    pub fn named_current_scaled(
        &mut self,
        name: &str,
        p: Node,
        n: Node,
        s: Source,
        ac: crate::Complex64,
        multiplier: f64,
    ) -> Result<()> {
        self.name_source(name, ac, SourceMultiplier::new(multiplier)?)?;
        self.current(p, n, s);
        Ok(())
    }

    /// Register a file-backed current using raw samples or a per-copy DC
    /// replacement. The AC phasor is already a total from elaboration.
    /// Use the same product of inherited and local `m` for the initial
    /// waveform and any later named overrides.
    pub fn named_pwl_current(
        &mut self,
        name: &str,
        [p, n]: [Node; 2],
        points: &[(f64, f64)],
        dc: Option<f64>,
        ac: crate::Complex64,
        multiplier: SourceMultiplier,
    ) -> Result<()> {
        let wave = match dc {
            Some(value) => Source::Dc(multiplier.apply(value)?),
            None if multiplier == SourceMultiplier::ONE => Source::Pwl(points.to_vec()),
            None => Source::Pwl(
                points
                    .iter()
                    .map(|&(t, v)| Ok((t, multiplier.apply(v)?)))
                    .collect::<Result<_>>()?,
            ),
        };
        self.name_source(name, ac, multiplier)?;
        self.current(p, n, wave);
        Ok(())
    }

    /// Independent source fixing V(p)-V(n), with an AC voltage phasor in volts.
    pub fn named_voltage(
        &mut self,
        name: &str,
        p: Node,
        n: Node,
        s: Source,
        ac: crate::Complex64,
    ) -> Result<Node> {
        self.name_source(name, ac, SourceMultiplier::ONE)?;
        let b = self.voltage(p, n, s);
        self.branches.insert(name.to_ascii_lowercase(), b);
        Ok(b)
    }
    /// Allocate a named KVL branch for a controlled or behavioral voltage source.
    pub fn dependent_voltage(&mut self, name: &str, p: Node, n: Node) -> Result<Node> {
        let key = self.available_source_name(name)?;
        let branch = self.voltage(p, n, Source::Dc(0.));
        self.branches.insert(key, branch);
        Ok(branch)
    }

    /// Connect the ports of a fitted scattering channel to ground-referenced
    /// voltage nodes using a common, real reference impedance in ohms.
    pub fn passive_channel(
        &mut self,
        ports: &[Node],
        z0: f64,
        model: Arc<crate::passive::PassiveModel>,
    ) -> Result<crate::passive::ChannelId> {
        if ports.len() != model.ports()
            || !z0.is_finite()
            || z0 <= 0.
            || !(2. / z0).is_finite()
            || ports
                .iter()
                .any(|p| *p != GROUND && !self.names.values().any(|n| n == p))
        {
            return Err(error(
                "invalid scattering port connection or reference impedance",
            ));
        }
        let mut waves = Vec::with_capacity(ports.len());
        for &port in ports {
            // V = a+b, I = (a-b)/Z0. Eliminate I to leave one incident
            // voltage-wave unknown per port, including for an ideal through.
            waves.push(self.scattering_port(port, GROUND, z0, 2. / z0, 1.));
        }
        Ok(self.add_channel(waves, z0, model))
    }

    /// Connect a power-wave scattering model. Each tuple gives its positive
    /// terminal, negative terminal and real reference impedance in ohms.
    /// Port order matches the rows and columns of the scattering matrix.
    pub fn passive_nport(
        &mut self,
        ports: &[(Node, Node, f64)],
        model: Arc<crate::passive::PassiveModel>,
    ) -> Result<crate::passive::ChannelId> {
        if ports.len() != model.ports()
            || ports.iter().any(|&(p, n, z0)| {
                !self.valid_port_pair(p, n)
                    || !z0.is_finite()
                    || z0 <= 0.
                    || !z0.recip().is_finite()
            })
        {
            return Err(error("expected one pair of distinct allocated terminals and a positive finite reference impedance per scattering port"));
        }
        let waves = ports
            .iter()
            .map(|&(p, n, z0)| {
                let inv_root = z0.sqrt().recip();
                self.scattering_port(p, n, z0, 2. * inv_root, inv_root)
            })
            .collect();
        Ok(self.add_channel(waves, 1., model))
    }

    fn scattering_port(
        &mut self,
        p: Node,
        n: Node,
        z0: f64,
        current_gain: f64,
        voltage_gain: f64,
    ) -> Node {
        // With power waves, I = 2a/sqrt(Z0) - V/Z0. The channel adds b = S a
        // (and any history) to the row a - V/sqrt(Z0) below.
        let a = self.branch();
        self.vccs(p, n, a, GROUND, current_gain);
        self.vccs(p, n, p, n, -1. / z0);
        self.vccs(a, GROUND, a, GROUND, 1.);
        self.vccs(a, GROUND, p, n, -voltage_gain);
        a
    }

    fn add_channel(
        &mut self,
        waves: Vec<Node>,
        energy_divisor: f64,
        model: Arc<crate::passive::PassiveModel>,
    ) -> crate::passive::ChannelId {
        let id = crate::passive::ChannelId(self.channels.len());
        self.channels
            .push(crate::passive::Channel::new(waves, energy_divisor, model));
        id
    }

    /// Resolve an optional SW or CSW model resistance before calling
    /// `switch` or `branch_switch`. A zero GMIN uses the SPICE 1 TΩ default.
    pub fn switch_roff(&self, roff: Option<f64>) -> f64 {
        roff.unwrap_or_else(|| match self.gmin {
            Some(gmin) if gmin > 0. => gmin.recip(),
            _ => 1e12,
        })
    }

    /// Register a switch with its off resistance already resolved.
    pub fn switch(&mut self, s: Switch) -> usize {
        self.switches.push(s);
        self.switches.len() - 1
    }
    pub(crate) fn bind_switch_current(&mut self, index: usize, name: &str) -> Result<()> {
        let branch = self.lookup_branch(name)?;
        self.switches[index].control = Some((branch, GROUND));
        Ok(())
    }
    /// Add a switch with an explicit current unknown, positive from p to n.
    /// The switch index controls its state and the returned node reads its current.
    pub fn branch_switch(&mut self, s: Switch) -> (usize, Node) {
        let row = self.branch();
        let index = self.switch(s);
        self.switch_branches.insert(index, row);
        (index, row)
    }
    pub fn diode(&mut self, p: Node, n: Node, isat: f64, vt: f64) {
        self.diode_with_capacitance(p, n, isat, vt, DiodeCapacitance::default())
    }
    /// Add a built-in diode with optional depletion and diffusion charge in parallel.
    pub fn diode_with_capacitance(
        &mut self,
        p: Node,
        n: Node,
        isat: f64,
        vt: f64,
        cap: DiodeCapacitance,
    ) {
        self.diode_model(
            p,
            n,
            DiodeModel {
                isat,
                vt,
                capacitance: cap,
                ..Default::default()
            },
        )
        .expect("default diode series resistance and breakdown are valid");
    }

    /// Add a junction with optional series resistance and reverse breakdown.
    pub fn diode_model(&mut self, p: Node, n: Node, model: DiodeModel) -> Result<()> {
        if let Some(process) = model.foundry {
            let first_junction = self.devices.len();
            let first_resistor = self.resistors.len();
            process.stamp(self, [p, n], model)?;
            self.diode_instances.push(DiodeInstance::Foundry {
                has_flicker: model.kf != 0.,
                junctions: first_junction..self.devices.len(),
                resistors: first_resistor..self.resistors.len(),
            });
            return Ok(());
        }
        self.temperature_scaled_diode(p, n, model, (300.15, 300.15), 0.)
    }

    pub(crate) fn set_netlist_gmin(&mut self, gmin: f64) -> Result<()> {
        if !gmin.is_finite() || gmin < 0. {
            return Err(error("invalid gmin"));
        }
        self.gmin = Some(gmin);
        Ok(())
    }

    // One noiseless shunt across the intrinsic junction, after RS. SPICE
    // includes its current in TT charge, even for a multiplied diode.
    pub(crate) fn diode_gmin(&mut self, p: Node, n: Node, tt: f64) {
        if tt != 0. {
            self.diffusion_nodes.extend([p, n]);
        }
        let g = self.gmin.unwrap_or(0.);
        if g != 0. {
            self.stamp_vccs(p, n, p, n, g);
            if tt != 0. {
                Self::quad(&mut self.q, p, n, p, n, tt * g);
            }
        }
    }

    pub(crate) fn temperature_scaled_diode(
        &mut self,
        p: Node,
        n: Node,
        model: DiodeModel,
        (kelvin, nominal): (f64, f64),
        log_is_scale: f64,
    ) -> Result<()> {
        let level_one_area = model.foundry.map(|p| p.area * p.multiplier);
        let area = level_one_area.unwrap_or(1.);
        let isat = model.isat * area * log_is_scale.exp();
        let vt = model.vt * (kelvin / nominal);
        let (cap, cap_scale) = model.capacitance.at_temperature(kelvin, nominal)?;
        let cap = cap.scaled_area(area)?;
        if !isat.is_finite() {
            return Err(error("invalid scaled diode parameters"));
        }
        let breakdown = model
            .breakdown
            .map(|(bv, ibv)| Breakdown::new(bv, ibv, isat, vt))
            .transpose()?;
        if !model.rs.is_finite() || model.rs < 0. {
            return Err(error("diode RS must be finite and nonnegative"));
        }
        // Parallel junctions have independent flicker noise. The compact
        // law uses total current, so absorb M * (1/M)^AF into KF.
        let kf = match model.foundry {
            Some(process) if model.kf != 0. => model.kf * process.multiplier.powf(1. - model.af),
            _ => model.kf,
        };
        if !kf.is_finite() || model.kf < 0. || !model.af.is_finite() {
            return Err(error(
                "diode KF must be finite and nonnegative and AF must be finite",
            ));
        }
        let (p, series_resistor) = if model.rs > 0. {
            let junction = self.branch(); // Private voltage unknown, outside the netlist namespace.
            let index = self.resistors.len();
            self.resistor(p, junction, model.rs / area);
            (junction, Some(index))
        } else {
            (p, None)
        };
        self.diode_gmin(p, n, cap.tt);
        if cap.enabled() {
            self.device(Box::new(DiodeCharge {
                level_one: level_one_area.is_some(),
                nodes: [p, n],
                isat,
                vt,
                breakdown,
                cap,
            }));
        }
        self.diode_instances
            .push(DiodeInstance::Standard(self.diodes.len()));
        self.diodes.push(Diode {
            kf,
            af: model.af,
            p,
            n,
            isat,
            vt,
            cap_scale,
            level_one_area,
            nominal_is: model.isat,
            nominal_vt: model.vt,
            log_is_scale,
            breakdown,
            series_resistor,
        });
        Ok(())
    }
    /// Ground-referenced Norton port. Pass `None` for the default 1 mS publication conductance.
    /// A moving continuous voltage needs a representable nonzero deadband between publications.
    pub fn norton_port(
        &mut self,
        node: Node,
        g_pub: impl Into<Option<f64>>,
        delta_abs: f64,
        delta_rel: f64,
    ) -> Result<NortonPortId> {
        self.norton_port_with_ramp(node, g_pub, delta_abs, delta_rel, 0.)
    }

    /// Ramp each new external stamp over `transition` seconds. The DC bias is immediate.
    pub fn norton_port_with_ramp(
        &mut self,
        node: Node,
        g_pub: impl Into<Option<f64>>,
        delta_abs: f64,
        delta_rel: f64,
        transition: f64,
    ) -> Result<NortonPortId> {
        self.norton_port_between_with_ramp(node, GROUND, g_pub, delta_abs, delta_rel, transition)
    }

    /// Register a Norton equivalent across two terminals. Positive j injects into
    /// `node` and withdraws from `return_node`. Observers default to V(node) - V(return).
    pub fn norton_port_between(
        &mut self,
        node: Node,
        return_node: Node,
        g_pub: impl Into<Option<f64>>,
        delta_abs: f64,
        delta_rel: f64,
    ) -> Result<NortonPortId> {
        self.norton_port_between_with_ramp(node, return_node, g_pub, delta_abs, delta_rel, 0.)
    }

    /// Linearly ramp both g and j from their instantaneous values on each update.
    pub fn norton_port_between_with_ramp(
        &mut self,
        node: Node,
        return_node: Node,
        g_pub: impl Into<Option<f64>>,
        delta_abs: f64,
        delta_rel: f64,
        transition: f64,
    ) -> Result<NortonPortId> {
        if !transition.is_finite() || transition < 0. {
            return Err(error(
                "Norton transition time must be finite and nonnegative",
            ));
        }
        let g_pub = g_pub.into().unwrap_or(DEFAULT_NORTON_G_PUB);
        if node == GROUND || !self.names.values().any(|n| *n == node) {
            return Err(error("Norton port requires a non-ground voltage node"));
        }
        if node == return_node {
            return Err(error("Norton terminals must be distinct"));
        }
        if return_node != GROUND
            && !self.names.values().any(|&n| n == return_node)
            && !self.private_nodes.contains(&return_node)
        {
            return Err(error("Norton return must be a voltage node"));
        }
        if !(g_pub.is_finite() && g_pub > 0.)
            || [delta_abs, delta_rel]
                .iter()
                .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(error(
                "invalid Norton publication conductance or voltage tolerance",
            ));
        }
        if delta_abs == 0. && delta_rel == 0. {
            return Err(error(
                "Norton voltage deadband requires a positive absolute or relative tolerance",
            ));
        }
        let id = NortonPortId(self.norton_ports.len());
        self.norton_ports.push(NortonPort {
            node,
            return_node,
            ref_node: return_node,
            levels: Arc::default(),
            direction: NortonDirection::Both,
            slope: None,
            g_pub,
            delta_abs,
            delta_rel,
            transition,
        });
        Ok(id)
    }
    /// Observe pad minus reference independently of the electrical return. Levels must be finite and strictly increasing (V).
    /// A signed slope threshold (V/s) observes crossings in either direction.
    /// Explicit crossings publish independently of the voltage deadband. Use
    /// `delta_abs = f64::MAX` for a port observing only explicit crossings.
    pub fn set_norton_observer(
        &mut self,
        port: NortonPortId,
        ref_node: Node,
        levels: Vec<f64>,
        direction: NortonDirection,
        slope: Option<f64>,
    ) -> Result<()> {
        if ref_node != GROUND
            && !self.names.values().any(|&n| n == ref_node)
            && !self.private_nodes.contains(&ref_node)
        {
            return Err(error("Norton reference must be a voltage node"));
        }
        if levels.iter().any(|v| !v.is_finite()) || levels.windows(2).any(|w| w[0] >= w[1]) {
            return Err(error(
                "Norton levels must be finite and strictly increasing",
            ));
        }
        if slope.is_some_and(|s| !s.is_finite()) {
            return Err(error("Norton slope threshold must be finite"));
        }
        let port = self
            .norton_ports
            .get_mut(port.0)
            .ok_or_else(|| error("unknown Norton port"))?;
        port.ref_node = ref_node;
        port.levels = levels.into();
        port.direction = direction;
        port.slope = slope;
        Ok(())
    }

    pub fn l2e(&mut self, d: SsL2e) -> usize {
        self.drivers.push(d);
        self.drivers.len() - 1
    }
    pub fn device(&mut self, d: Box<dyn DeviceEval>) -> usize {
        self.devices.push(Device(d.into()));
        self.devices.len() - 1
    }
    /// Register a BJT and return its index in BJT assembly order.
    pub fn bjt(&mut self, bjt: Bjt) -> usize {
        let bjt = Arc::new(bjt);
        self.devices.push(Device(bjt.clone()));
        self.bjts.push(bjt);
        self.bjts.len() - 1
    }
    pub(crate) fn netlist_bjt(&mut self, bjt: Bjt, multiplier: f64, gmin: f64) {
        // Noiseless leakage across each intrinsic junction, inside RB/RC/RE.
        let g = gmin * multiplier;
        if g != 0. {
            let pins = bjt.nodes();
            for other in [pins[0], pins[2]] {
                self.stamp_vccs(pins[1], other, pins[1], other, g);
            }
        }
        self.bjt(bjt.parallel(multiplier));
    }
    /// Unnamed front-end instances use the returned device index in sensitivity labels.
    pub fn mos1(&mut self, m: Mos1) -> usize {
        self.named_mos1(&format!("mos1[{}]", self.devices.len()), m)
    }
    /// Register a level-one MOS and expose its physical W/L in meters.
    pub fn named_mos1(&mut self, name: &str, mut m: Mos1) -> usize {
        if let Some(temp) = self.temp_c {
            m.tnom = m.tnom.or(self.tnom);
            m = m.at_temperature(temp);
        }
        let m = Arc::new(m);
        self.sens_devices
            .push((name.into(), sens::Device::Mos1(m.clone())));
        self.devices.push(Device(m));
        self.devices.len() - 1
    }
    pub fn nonlinear_diode(&mut self, d: NonlinearDiode) -> usize {
        if d.tt != 0. {
            self.diffusion_nodes.extend(d.terminals);
        }
        self.device(Box::new(d))
    }
    pub fn nonlinear_capacitor(&mut self, c: NonlinearCapacitor) -> usize {
        self.device(Box::new(c))
    }
    /// Additional absolute LTE allowance on a storage row (C, or Wb for an
    /// inductor branch). On a scalar auxiliary integrator a positive allowance
    /// supplies the absolute scale in the integrator's own charge units.
    pub fn charge_atol(&mut self, row: Node, atol: f64) {
        self.charge_atol.insert(row, atol);
    }
    /// Independent current from p to n. The law returns (amperes, amperes/second).
    pub fn smooth_current(
        &mut self,
        p: Node,
        n: Node,
        law: impl Fn(f64) -> (f64, f64) + Send + Sync + 'static,
    ) {
        self.smooth.push(SmoothCurrent(p, n, Arc::new(law)));
    }
    pub fn build(mut self) -> Result<Circuit> {
        for (name, value, source) in std::mem::take(&mut self.initial_conditions) {
            let node = self
                .probe_node(&name)
                .ok_or_else(|| error(format!("unknown .ic node {name}")))?;
            if node == GROUND {
                return Err(error("cannot initialize ground"));
            }
            self.spice_ic(node, value);
            if let Some(loc) = source {
                self.record_ic_line(node, loc);
            }
        }
        let physical_unknowns = self.init.len();
        let mut ports = crate::lumped::ports(&self.drivers)?;
        for p in &mut ports {
            for (branch, rail) in p.currents.iter_mut().zip([p.dd, p.ss]) {
                if rail != GROUND {
                    *branch = self.branch();
                    // I_port = sum of currents into the partition. Only the
                    // single branch unknown appears in the external rail KCL.
                    self.g.extend([(rail, *branch, 1.), (*branch, *branch, 1.)]);
                }
            }
        }
        let dim = self.init.len();
        let valid = |p: Node| p == GROUND || p.0 < dim;
        let matrix = |entries: Vec<(Node, Node, f64)>| -> Result<Matrix> {
            let mut a = Matrix::new(dim);
            for (i, j, v) in entries {
                if !valid(i) || !valid(j) || !v.is_finite() {
                    return Err(error("invalid device parameter or node"));
                }
                stamp(&mut a, i, j, v)
            }
            Ok(a)
        };
        if self.init.iter().any(|v| !v.is_finite())
            || self
                .sources
                .iter()
                .any(|(p, n, s)| !valid(*p) || !valid(*n) || !s.valid())
            || self
                .diodes
                .iter()
                .any(|d| !valid(d.p) || !valid(d.n) || !(d.isat > 0. && d.vt > 0.))
            || self.switches.iter().enumerate().any(|(i, s)| {
                let branch = self.switch_branches.contains_key(&i);
                let on_resistance = if branch { s.branch_ron() } else { s.ron };
                !valid(s.p)
                    || !valid(s.n)
                    || s.control.is_some_and(|(p, n)| !valid(p) || !valid(n))
                    || !(s.ron > 0. || (branch && s.ron == 0.))
                    || !(s.roff >= on_resistance && s.hysteresis >= 0.)
            })
            || self.drivers.iter().any(|d| {
                ![d.vdd, d.pad, d.vss].into_iter().all(valid)
                    || [d.trise, d.tfall]
                        .into_iter()
                        .flatten()
                        .any(|t| !t.is_finite() || t < 0.)
                    || !(d.resistance > 0. && d.transition >= 0. && d.rz > 0. && d.supply_tol >= 0.)
            })
        {
            return Err(error("invalid circuit data"));
        }
        let mut breaks = Vec::new();
        let mut exp_edges = Vec::new();
        for (_, _, src) in &self.sources {
            match src {
                Source::Pwl(p) => breaks.extend(p.iter().map(|&(t, _)| t)),
                Source::Analytic(w) => {
                    breaks.extend_from_slice(w.breaks());
                    if let Some(edges) = w.exp_edges() {
                        exp_edges.extend(edges);
                    }
                }
                _ => (),
            }
        }
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();
        let port_border: std::collections::BTreeSet<_> = ports
            .iter()
            .flat_map(|p| [p.dd, p.ss])
            .filter(|&n| n != GROUND)
            .map(|n| n.0)
            .collect();
        let port_backend = (!port_border.is_empty()).then(|| Backend::Schur {
            border: port_border.into_iter().collect(),
            num_workers: 1,
        });
        let q = matrix(self.q)?;
        let mut pat = Matrix::new(dim);
        for i in 0..dim {
            for &(j, _) in q.row(i) {
                pat.add(i, j, 1.);
            }
        }
        let layouts = osdi::BoundLayout::collect(&self.arenas);
        let native = !layouts.is_empty();
        for l in &layouts {
            l.pattern(&mut pat, &mut self.caps);
        }
        let traits = Traits {
            nl_static: native
                || !self.diodes.is_empty()
                || self.devices.iter().any(|d| d.0.has_nonlinear_resist()),
            nl_charge: native || self.devices.iter().any(|d| d.0.has_nonlinear_charge()),
            osdi: native,
            smooth_src: !self.tlines.is_empty()
                || !self.delay_taps.is_empty()
                || !self.channels.is_empty()
                || !self.smooth.is_empty()
                || self.devices.iter().any(|d| !d.0.is_time_invariant()),
        };
        let mut kind = vec![StorageKind::Linear; dim];
        let mut corners = Vec::new();
        for dev in &self.devices {
            let nodes = dev.0.nodes();
            if nodes.is_empty() || !nodes.iter().copied().all(valid) {
                return Err(error("invalid device terminals"));
            }
            let mut sample = LocalStamp::default();
            evaluate(
                &*dev.0,
                0.,
                &self.init,
                EvalMode::SAMPLE,
                &mut Vec::new(),
                &mut sample,
            );
            sample.validate(
                nodes.len(),
                dev.0.has_nonlinear_charge() && dev.0.charge_conserving_terminals(),
            )?;
            if dev.0.has_nonlinear_charge() {
                dev.0.charge_corners(&mut corners);
                for (r, &i) in nodes.iter().enumerate() {
                    // Q(t) contributes to LTE even with no structural dQ/dx.
                    if !dev.0.is_time_invariant() && i != GROUND {
                        kind[i.0] = StorageKind::Device;
                    }
                    for (c, &j) in nodes.iter().enumerate() {
                        if dev.0.charge_entry(r, c) {
                            stamp(&mut pat, i, j, 1.);
                            if i != GROUND && j != GROUND {
                                kind[i.0] = StorageKind::Device;
                            }
                            let anchor = if dev.0.charge_conserving_terminals() {
                                j
                            } else {
                                GROUND
                            };
                            self.caps.push((i, anchor));
                        }
                    }
                }
            }
        }
        if corners
            .iter()
            .any(|&(p, n, v)| !valid(p) || !valid(n) || !v.is_finite())
        {
            return Err(error("invalid charge corner"));
        }
        // Ideal voltage constraints supply an algebraic reference. Their
        // undetermined branch currents are recovered by differentiated KCL.
        self.caps
            .extend(self.voltage_terminals.iter().map(|&n| (n, GROUND)));
        if self.smooth.iter().any(|s| !valid(s.0) || !valid(s.1)) {
            return Err(error("invalid current source terminals"));
        }
        let groups = floating_caps(dim, &self.caps);
        let mut atol = vec![0.; dim];
        for (node, value) in self.charge_atol {
            if node.0 >= dim || !value.is_finite() || value < 0. {
                return Err(error("invalid charge LTE allowance"));
            }
            atol[node.0] = value;
        }
        for Node(i) in self.auxiliary_rows {
            if atol[i] > 0.
                && kind[i] == StorageKind::Linear
                && matches!(q.row(i), [(j, c)] if *j == i && *c != 0.)
            {
                kind[i] = StorageKind::Integrator;
            }
        }
        // Only replace a nodal LTE stencil when the branch stencils
        // cover all its storage. Keep device charges and flux linkages.
        let mut counts = vec![0usize; dim];
        for &(p, n, cap) in &self.capacitors {
            if p != n && cap != 0. {
                for node in [p, n].into_iter().filter(|&v| v != GROUND) {
                    counts[node.0] += 1;
                }
            }
        }
        let mut shared_caps: Vec<_> = counts.into_iter().map(|n| n > 1).collect();
        for dev in &self.devices {
            if dev.0.has_nonlinear_charge() {
                for &node in dev.0.nodes().iter().filter(|&&v| v != GROUND) {
                    shared_caps[node.0] = false;
                }
            }
        }
        for &(_, _, branch, _) in &self.inductors {
            shared_caps[branch.0] = false;
        }
        let mut diffusion_rows = vec![false; dim];
        for node in self.diffusion_nodes {
            if node != GROUND {
                diffusion_rows[node.0] = true;
            }
        }
        let q = ChargeModel {
            kind,
            lin: q,
            pat,
            atol,
            shared_caps,
            diffusion_rows,
            corners,
        };
        let g = matrix(self.g)?;
        let stateful = self.arenas.iter().any(osdi::needs_snapshot);
        // The LTE history starts with assembled rows, followed by each device's
        // compact local storage rows in scatter order.
        let mut thermal = vec![false; dim];
        let mut native_storage = vec![false; dim];
        let mut storage_rows: Vec<_> = (0..dim)
            .map(|i| q.kind[i] == StorageKind::Device || !q.pat.row(i).is_empty())
            .collect();
        let mut dc_voltage_rows = Vec::new();
        let mut gmin_nodes = Vec::new();
        if traits.nonlinear() || !self.devices.is_empty() {
            gmin_nodes.extend(self.names.values().copied());
            gmin_nodes.extend(self.private_nodes);
            gmin_nodes.extend(
                self.diodes
                    .iter()
                    .filter(|d| d.series_resistor.is_some())
                    .map(|d| d.p),
            );
            dc_voltage_rows.extend(gmin_nodes.iter().map(|n| n.0));
            for arena in &self.arenas {
                let map = arena.scatter();
                let start = storage_rows.len();
                storage_rows.resize(start + map.local_to_external.len(), false);
                for (&(row, col), reactive) in map.jacobian.iter().zip(arena.reactive_entries()) {
                    if reactive && row != zams_osdi::abi::GROUND && col != zams_osdi::abi::GROUND {
                        storage_rows[start + row as usize] = true;
                    }
                }
                for (&row, reactive) in map.node_mapping.iter().zip(arena.reactive_residuals()) {
                    if reactive && row != zams_osdi::abi::GROUND {
                        storage_rows[start + row as usize] = true;
                        storage_rows[map.local_to_external[row as usize] as usize] = true;
                    }
                }
                for (slot, (&row, &class)) in map
                    .local_to_external
                    .iter()
                    .zip(&map.slot_class)
                    .enumerate()
                {
                    native_storage[row as usize] |= storage_rows[start + slot];
                    let is_thermal = class == SlotClass::Thermal;
                    thermal.push(is_thermal);
                    thermal[row as usize] |= is_thermal;
                    if class != SlotClass::Flow {
                        dc_voltage_rows.push(row as usize);
                    }
                }
            }
            gmin_nodes.retain(|n| !thermal[n.0]);
            dc_voltage_rows.sort_unstable();
            dc_voltage_rows.dedup();
        }
        let temperature_rows = dc_voltage_rows
            .iter()
            .copied()
            .filter(|&i| thermal[i])
            .collect();
        dc_voltage_rows.retain(|&i| !thermal[i]);
        let norton_drives = vec![NortonRamp::default(); self.norton_ports.len()].into();
        let line_history =
            vec![LineHistory::default(); self.tlines.len() + self.delay_taps.len()].into();
        let core = Arc::new(Core {
            line_bound: self
                .tlines
                .iter()
                .map(|line| line.spec.td)
                .chain(self.delay_taps.iter().map(|tap| tap.td))
                .chain(self.channels.iter().filter_map(|c| c.flight_time()))
                .fold(f64::INFINITY, f64::min),
            wave_rows: self.channels.iter().map(|c| c.waves.clone()).collect(),
            dc_prediction: traits.nonlinear()
                && !self.controlled_sources
                && self.switches.is_empty()
                && self.bjts.is_empty()
                && self.devices.iter().all(|d| d.0.allows_dc_prediction())
                && self
                    .libraries
                    .recipes
                    .iter()
                    .all(|(r, _)| r.terminals.len() <= 2),
            passive_rlc: self.tlines.is_empty()
                && self.delay_taps.is_empty()
                && self.channels.is_empty()
                && !self.controlled_sources
                && !traits.nonlinear()
                && self.devices.is_empty()
                && self.norton_ports.is_empty()
                && self.drivers.is_empty(),
            norton_ports: self.norton_ports,
            rf_ports: self.rf_ports,
            gmin: self.gmin.unwrap_or(1e-12),
            tolerances: self.tolerances.unwrap_or([1e-4, 1e-12, 1e-6]),
            layouts: layouts.into(),
            stateful,
            limiter_only: stateful
                && self.devices.is_empty()
                && self.diodes.is_empty()
                && self.arenas.iter().all(|a| {
                    a.stateless_instance()
                        && a.purity_report().periodic_memoryless()
                        && a.purity_report().time_independent
                }),
            recipes: self.libraries.recipes.into(),
            checkpoint_key: Default::default(),
            ic_nodes: self.ic_nodes,
            thermal,
            storage_rows,
            native_storage,
            temperature_rows,
            dc_voltage_rows,
            gmin_nodes,
            dc_blocks: Default::default(),
            native_stamps: Default::default(),
            current_rows: {
                let mut rows = vec![false; dim];
                for line in &self.tlines {
                    for i in line.currents {
                        rows[i.0] = true;
                    }
                }
                for kvl in &self.kvl {
                    rows[kvl.row.0] = true;
                }
                for branch in self.switch_branches.values() {
                    rows[branch.0] = true;
                }
                rows
            },
            tlines: self.tlines,
            delay_taps: self.delay_taps,
            switch_initial_on: self.switches.iter().map(|s| s.on).collect(),
            switch_branches: self.switch_branches,
            kvl: self.kvl,
            origins: self.origins,
            branches: self.branches,
            traits,
            devices: self.devices,
            smooth: self.smooth,
            physical_unknowns,
            caps: self.caps,
            shorts: vec![],
            names: self.names,
            init: self.init,
            g,
            sens_devices: self.sens_devices,
            resistors: self.resistors,
            inductors: self.inductors,
            capacitors: self.capacitors,
            temperature: self.temp_c.unwrap_or(27.) + 273.15,
            linear_branches: self.linear_branches,
            q,
            named_sources: self.named_sources,
            has_pulse: self
                .sources
                .iter()
                .any(|(_, _, s)| matches!(s, Source::Pulse(_))),
            sources: self.sources,
            source_bias: self.source_bias,
            diodes: self.diodes,
            diode_instances: self.diode_instances,
            bjts: self.bjts,
            breaks,
            exp_edges,
            groups,
            ports,
            port_backend,
            report_rail: self
                .drivers
                .iter()
                .filter(|d| d.coupling != Coupling::Sense)
                .flat_map(|d| [d.vdd, d.vss])
                .find(|&n| n != GROUND),
        });
        let workspace = Workspace::new(
            &core,
            &self.switches,
            &self.drivers,
            native.then(|| Arc::new(std::sync::Mutex::new(osdi::Arenas::new(self.arenas)))),
        );
        let circuit = Circuit {
            line_history,
            channels: self.channels.into(),
            topology: Arc::new(()),
            transaction: Default::default(),
            transitions: self.transitions.into(),
            tral: None,
            hb_transient_control: None,
            sparse_lu_mode: Default::default(),
            norton_drives,
            core,
            workspace: Arc::new(std::sync::Mutex::new(workspace)),
            drivers: Drivers::new(self.drivers.into()),
            switches: self.switches.into(),
        };
        circuit.check_norton_shorts(None)?;
        Ok(circuit)
    }
}
fn floating_caps(dim: usize, caps: &[(Node, Node)]) -> Vec<Vec<usize>> {
    let mut graph = vec![vec![]; dim + 1];
    for &(a, b) in caps {
        let i = a.0.min(dim);
        let j = b.0.min(dim);
        graph[i].push(j);
        graph[j].push(i)
    }
    let mut seen = vec![false; dim + 1];
    let mut groups = vec![];
    for i in 0..dim {
        if seen[i] || graph[i].is_empty() {
            continue;
        }
        let mut group = vec![i];
        seen[i] = true;
        let mut k = 0;
        while k < group.len() {
            for &j in &graph[group[k]] {
                if !seen[j] {
                    seen[j] = true;
                    group.push(j)
                }
            }
            k += 1
        }
        if !group.contains(&dim) {
            groups.push(group)
        }
    }
    groups
}
#[derive(Clone, Debug)]
struct Core {
    tlines: Vec<Line>,
    delay_taps: Vec<DelayTap>,
    line_bound: f64,
    wave_rows: Vec<Arc<[Node]>>,
    passive_rlc: bool,
    dc_prediction: bool,
    temperature: f64,
    norton_ports: Vec<NortonPort>,
    rf_ports: Vec<RfPort>,
    tolerances: [f64; 3],
    gmin: f64,
    layouts: Arc<[osdi::BoundLayout]>,
    branches: BTreeMap<String, Node>,
    current_rows: Vec<bool>,
    switch_initial_on: Vec<bool>,
    switch_branches: BTreeMap<usize, Node>,
    kvl: Vec<Kvl>,
    origins: diagnosis::Origins,
    // Same ordering as truncation_charges (assembled rows, then compact device slots).
    thermal: Vec<bool>,
    storage_rows: Vec<bool>,
    native_storage: Vec<bool>,
    temperature_rows: Vec<usize>,
    dc_voltage_rows: Vec<usize>,
    gmin_nodes: Vec<Node>,
    dc_blocks: std::sync::OnceLock<Result<Arc<dc::Blocks>>>,
    native_stamps: std::sync::OnceLock<Arc<osdi::StampPlan>>,
    ic_nodes: Vec<Node>,
    stateful: bool,
    limiter_only: bool,
    recipes: Arc<[(osdi::ArenaRecipe, zams_osdi::PurityReport)]>,
    checkpoint_key: std::sync::OnceLock<Result<(u64, u64)>>,
    physical_unknowns: usize,
    caps: Vec<(Node, Node)>,
    shorts: Vec<(Node, Node)>,
    names: BTreeMap<String, Node>,
    init: Vec<f64>,
    g: Matrix,
    sens_devices: Vec<(String, sens::Device)>,
    resistors: Vec<(Node, Node, f64)>,
    inductors: Vec<(Node, Node, Node, f64)>,
    capacitors: Vec<(Node, Node, f64)>,
    linear_branches: Vec<(Node, Node, Node, Node, f64)>,
    q: ChargeModel,
    traits: Traits,
    named_sources: BTreeMap<String, NamedSource>,
    sources: Vec<(Node, Node, Source)>,
    // Optional DC operating bias of an otherwise time-varying source.
    source_bias: Vec<Option<f64>>,
    diodes: Vec<Diode>,
    diode_instances: Vec<DiodeInstance>,
    bjts: Vec<Arc<Bjt>>,
    devices: Vec<Device>,
    smooth: Vec<SmoothCurrent>,
    breaks: Vec<f64>,
    exp_edges: Vec<(f64, f64)>,
    has_pulse: bool,
    groups: Vec<Vec<usize>>,
    ports: Vec<crate::lumped::PartitionPort>,
    port_backend: Option<Backend>,
    report_rail: Option<Node>,
}
impl Core {
    fn dc_bias(&self, index: usize) -> Option<f64> {
        match self.sources[index].2 {
            Source::Dc(value) => Some(value),
            _ => self.source_bias.get(index).copied().flatten(),
        }
    }
    fn representative(&self, mut n: Node) -> Node {
        for &(keep, tie) in &self.shorts {
            if n == tie {
                n = keep;
            }
        }
        n
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Analysis {
    Dc,
    Ac,
    Tran,
}
impl Analysis {
    fn from_tran(tran: bool) -> Self {
        if tran {
            Self::Tran
        } else {
            Self::Dc
        }
    }
}
#[derive(Clone, Copy, Debug)]
struct EvalMode {
    init: bool,
    limit: bool,
    analysis: Analysis,
}
impl EvalMode {
    const SAMPLE: Self = Self {
        init: false,
        limit: false,
        analysis: Analysis::Tran,
    };
}
fn evaluate(
    dev: &dyn DeviceEval,
    t: f64,
    x: &[f64],
    mode: EvalMode,
    local: &mut Vec<f64>,
    out: &mut LocalStamp,
) -> crate::EvalFlags {
    local.clear();
    local.extend(dev.nodes().iter().map(|&i| voltage(x, i)));
    out.clear(local.len());
    dev.evaluate(
        &EvalPoint {
            x: local,
            time: t,
            init_lim: mode.init,
            enable_lim: mode.limit,
            tran: mode.analysis == Analysis::Tran,
        },
        out,
    )
}
#[derive(Clone, Debug)]
pub struct Circuit {
    pub(crate) line_history: Arc<[LineHistory]>,
    pub(crate) channels: Arc<[crate::passive::Channel]>,
    transaction: Arc<std::sync::Mutex<()>>,
    pub(crate) topology: Arc<()>,
    pub(crate) transitions: Arc<[crate::vams::Transition]>,
    pub(crate) tral: Option<TralConfig>,
    // Analysis controls carried by a circuit taken from a simulator.
    pub(crate) hb_transient_control: Option<&'static str>,
    pub(crate) sparse_lu_mode: crate::SparseLuMode,
    pub(crate) norton_drives: Arc<[NortonRamp]>,
    workspace: Arc<std::sync::Mutex<Workspace>>,
    core: Arc<Core>,
    pub(crate) drivers: Drivers,
    pub(crate) switches: Arc<[Switch]>,
}
// Each four-entry stencil has the same order as a two-terminal contact.
type Stencil = [(Node, Node); 4];
fn stencil(p: Node, n: Node, return_row: Node) -> Stencil {
    [(p, p), (p, n), (return_row, n), (return_row, p)]
}
#[derive(Debug)]
struct NortonStamp {
    rhs_row: Node,
    return_row: Node,
    slots: [Option<usize>; 4],
}

impl NortonStamp {
    fn stamp_rhs(&self, j: f64, mut add: impl FnMut(Node, f64)) {
        add(self.rhs_row, j);
        if self.return_row != GROUND {
            add(self.return_row, -j);
        }
    }

    fn stamp_shunt(&self, g: f64, mut add: impl FnMut(usize, f64)) {
        for (slot, value) in self.slots.iter().zip([g, -g, g, -g]) {
            if let Some(slot) = slot {
                add(*slot, value);
            }
        }
    }
}

#[derive(Debug)]
struct Slots {
    index: [Option<usize>; 4],
    sign: f64,
}

impl Slots {
    // During source stepping the rail targets are scaled, retaining the
    // output conductance at alpha=0 and equal/opposite contact currents.
    fn drive(&self, entries: &mut [(usize, f64)], g: f64, alpha: f64) {
        if alpha == 1. {
            self.add(entries, g);
            return;
        }
        for (k, v) in self
            .index
            .iter()
            .zip([g, -alpha * g, self.sign * alpha * g, -self.sign * g])
        {
            if let Some(k) = k {
                entries[*k].1 += v;
            }
        }
    }
    fn add(&self, entries: &mut [(usize, f64)], g: f64) {
        for (slot, value) in self
            .index
            .iter()
            .zip([g, -g, self.sign * g, -self.sign * g])
        {
            if let Some(k) = slot {
                entries[*k].1 += value;
            }
        }
    }
}
#[derive(Debug)]
struct ShortStamp {
    keep: Node,
    tie: Node,
    moves: Vec<(usize, Option<usize>)>,
    diag: usize,
    other: Option<usize>,
}
enum FlowRequest<'a> {
    Defect(&'a [bool], &'a mut [f64]),
    QpAc(&'a [f64], &'a mut [f64]),
    Jump(&'a [f64]),
}

// Accumulate external currents per node before reducing a floating group.
// Keep the workspace empty for circuits without summed KCL rows.
#[derive(Debug)]
struct InjectionTails(Vec<f64>);
impl InjectionTails {
    fn new(core: &Core) -> Self {
        Self(if core.groups.is_empty() {
            Vec::new()
        } else {
            vec![0.; core.init.len()]
        })
    }

    fn add(&mut self, rhs: &mut [f64], node: Node, value: f64) {
        if node == GROUND {
            return;
        }
        let sum = &mut rhs[node.0];
        if self.0.is_empty() {
            *sum += value;
        } else {
            let (next, low) = crate::linear::two_sum(*sum, value);
            *sum = next;
            self.0[node.0] += low;
        }
    }

    fn merge(&mut self, rhs: &mut [f64], keep: Node, tie: Node) {
        let value = std::mem::take(&mut rhs[tie.0]);
        self.add(rhs, keep, value);
        if !self.0.is_empty() {
            let low = std::mem::take(&mut self.0[tie.0]);
            self.add(rhs, keep, low);
        }
    }

    // Round the representative only after reducing both halves of every
    // injection. Differential rows still need their individual node sums.
    fn project(&mut self, rhs: &mut [f64], groups: &[Vec<usize>]) {
        for group in groups {
            rhs[group[0]] = summed_kcl(group, rhs, &self.0);
            self.0[group[0]] = 0.;
        }
        self.finish(rhs);
    }

    fn finish(&self, rhs: &mut [f64]) {
        for (sum, tail) in rhs.iter_mut().zip(&self.0) {
            *sum += *tail;
        }
    }
}

// Keep the low parts in node order. A small external injection can be
// the only current left after two much larger sources cancel.
fn summed_kcl(group: &[usize], values: &[f64], tails: &[f64]) -> f64 {
    let mut sum = 0.;
    let mut tail = 0.;
    for &i in group {
        let (next, low) = crate::linear::two_sum(sum, values[i]);
        sum = next;
        tail += low;
        if let Some(&comp) = tails.get(i) {
            let (next, low) = crate::linear::two_sum(sum, comp);
            sum = next;
            tail += low;
        }
    }
    sum + tail
}

// A floating capacitor component retains one summed KCL row. Jump
// equations replace differential rows with specified charges, while
// linear transient equations retain their ordinary G + kC rows.
#[derive(Debug)]
struct Projection {
    matrix: Matrix,
    base: Vec<f64>,
    moves: Vec<(usize, usize)>,
    differential: Vec<usize>,
    summed: Vec<bool>,
}
impl Projection {
    fn new(g: &Matrix, core: &Core, transient: bool) -> Self {
        let n = g.dim();
        let mut pattern = Matrix::new(n);
        let mut dest: Vec<_> = (0..n)
            .map(|i| core.q.pat.row(i).is_empty().then_some(i))
            .collect();
        let mut summed = vec![false; n];
        for group in &core.groups {
            summed[group[0]] = true;
            for &i in group {
                dest[i] = Some(group[0]);
            }
        }
        let mut differential = vec![];
        let mut rows = vec![];
        for (i, target) in dest.into_iter().enumerate() {
            if let Some(d) = target {
                rows.push((i, d));
            }
            if !core.q.pat.row(i).is_empty() && !summed[i] {
                differential.push(i);
                // A transient retains G on differential rows too. The group
                // representative gets only the summed static KCL, since all
                // internal capacitor currents cancel before rounding G + kC.
                if transient {
                    rows.push((i, i));
                }
                for &(j, _) in core.q.pat.row(i) {
                    pattern.add(i, j, 1.);
                }
            }
        }
        for &(i, d) in &rows {
            for &(j, _) in g.row(i) {
                pattern.add(d, j, 1.);
            }
        }
        pattern.freeze();
        let mut base = vec![0.; pattern.nnz()];
        for &i in &differential {
            for &(j, q) in core.q.lin.row(i) {
                base[pattern.slot(i, j)] = q;
            }
        }
        let mut moves = vec![];
        for (i, d) in rows {
            for &(j, _) in g.row(i) {
                moves.push((pattern.slot(d, j), g.slot(i, j)));
            }
        }
        Self {
            matrix: pattern,
            base,
            moves,
            differential,
            summed,
        }
    }
    fn stamp_matrix(&mut self, g: &[(usize, f64)], k: f64) {
        let target = self.matrix.entries_mut();
        for (entry, base) in target.iter_mut().zip(&self.base) {
            entry.1 = k * base;
        }
        for &(d, s) in &self.moves {
            target[d].1 += g[s].1;
        }
    }
    fn stamp(&mut self, g: &[(usize, f64)], rhs: &mut [f64], q: &[f64]) {
        self.stamp_matrix(g, 1.);
        for &i in &self.differential {
            rhs[i] = q[i];
        }
    }
}
struct CachedSchur {
    coefficient: f64,
    backend: Backend,
    factors: Factorization,
}
impl std::fmt::Debug for CachedSchur {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CachedSchur")
            .field("coefficient", &self.coefficient)
            .field("backend", &self.backend)
            .finish_non_exhaustive()
    }
}
#[derive(Debug)]
struct PreparedDevice {
    proposed: Vec<f64>,
    local: Vec<f64>,
    out: LocalStamp,
    jf: Vec<Option<usize>>,
    // Reactive rows are already mapped to their supernode representatives.
    rows: Vec<Node>,
    jq: Vec<Option<usize>>,
    jump_jq: Vec<Option<usize>>,
    jump_rows: Vec<Node>,
}
impl PreparedDevice {
    fn new(dev: &dyn DeviceEval, core: &Core, a: &Matrix, proj: &Projection) -> Self {
        let nodes = dev.nodes();
        let rows: Vec<_> = nodes.iter().map(|&n| core.representative(n)).collect();
        let jump_rows: Vec<_> = rows
            .iter()
            .map(|&n| {
                if n != GROUND && proj.differential.binary_search(&n.0).is_ok() {
                    n
                } else {
                    GROUND
                }
            })
            .collect();
        let slots = |rows: &[Node], matrix: &Matrix| {
            rows.iter()
                .flat_map(|&i| {
                    nodes
                        .iter()
                        .map(move |&j| (i != GROUND && j != GROUND).then(|| matrix.slot(i.0, j.0)))
                })
                .collect()
        };
        let jump_jq = jump_rows
            .iter()
            .enumerate()
            .flat_map(|(r, &i)| {
                nodes.iter().enumerate().map(move |(c, &j)| {
                    (i != GROUND && j != GROUND && dev.charge_entry(r, c))
                        .then(|| proj.matrix.slot(i.0, j.0))
                })
            })
            .collect();
        Self {
            proposed: Vec::with_capacity(nodes.len()),
            local: Vec::with_capacity(nodes.len()),
            out: Default::default(),
            jf: slots(nodes, a),
            jq: slots(&rows, a),
            jump_jq,
            rows,
            jump_rows,
        }
    }
    #[allow(clippy::too_many_arguments)]
    fn scatter(
        &self,
        nodes: &[Node],
        slots: &[Option<usize>],
        current: &[f64],
        delta: bool,
        jac: &[f64],
        k: f64,
        entries: &mut [(usize, f64)],
        rhs: &mut [f64],
    ) {
        let m = nodes.len();
        for (i, &row) in nodes.iter().enumerate() {
            if row == GROUND {
                continue;
            }
            let mut offset = -current[i];
            for j in 0..m {
                let g = jac[i * m + j];
                if let Some(slot) = slots[i * m + j] {
                    entries[slot].1 += k * g;
                }
                if !delta {
                    offset += g * self.local[j];
                }
            }
            rhs[row.0] += k * offset;
        }
    }
}
fn requires_numeric_dispatch(plan: &Backend, a: &Matrix) -> bool {
    matches!(plan, Backend::Schur { .. })
        || ((a.dim() > DENSE_MAX || matches!(plan, Backend::Sparse))
            && a.dim() >= 3
            && a.nnz() == 3 * a.dim() - 2
            && (0..a.dim()).any(|i| a.row(i).len() == a.dim()))
}

struct CachedNewtonLu {
    factorization: Factorization,
    backend: Backend,
}
impl CachedNewtonLu {
    fn record_update(
        &mut self,
        before: crate::sparse_lu::LuStats,
        calls: &mut (u64, u64),
        n: usize,
    ) {
        let after = self.factorization.sparse_numeric().unwrap().stats();
        calls.0 += after.factor_calls - before.factor_calls;
        calls.1 += after.refactor_calls - before.refactor_calls;
        self.factorization.metrics.factor_nnz = after.nnz_l + after.nnz_u + after.nnz_off_block - n;
        self.factorization.metrics.off_block_nnz = after.nnz_off_block;
    }

    fn prepare(
        cache: &mut Option<Self>,
        matrix: &Matrix,
        plan: &Backend,
        workers: usize,
    ) -> Result<()> {
        if cache.as_ref().is_none_or(|c| &c.backend != plan) {
            *cache = Some(Self {
                factorization: Factorization::symbolic_sparse(matrix, workers)?,
                backend: plan.clone(),
            });
        }
        Ok(())
    }
}

impl std::fmt::Debug for CachedNewtonLu {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CachedNewtonLu")
            .field("backend", &self.backend)
            .finish_non_exhaustive()
    }
}
#[derive(Clone, Copy, Debug, Default)]
pub struct DcCandidateStats {
    /// Includes speculative attempts and replays of this index.
    pub attempts: usize,
    /// Total wall time in clone setup and candidate searches.
    pub elapsed: std::time::Duration,
    /// Number of border columns tried across all arclength solves.
    pub bordered_pivots: usize,
}
#[derive(Clone, Copy, Debug, Default)]
pub struct DcStats {
    /// 0 for Newton, 1 for Gmin, 2 for sources, 3 for PTA, 4 for arclength, 5 for SCC.
    pub stage: usize,
    /// Index of the accepted homotopy worker, when direct Newton needed recovery.
    pub portfolio_index: Option<usize>,
    /// Recovery work grouped by portfolio index, including superseded candidates.
    pub candidates: [DcCandidateStats; dc::LANES],
    pub iterations: usize,
}
type DeviceIdentities = (
    std::sync::Weak<[SsL2e]>,
    std::sync::Weak<[Switch]>,
    std::sync::Weak<[NortonRamp]>,
);

// Owned by the Newton solution. A retry, midpoint solve or shared workspace
// cannot accidentally associate these values with a different state vector.
struct VerifiedBalance {
    time: f64,
    builtin_charge: Vec<f64>,
    flow: Vec<f64>,
    bound_step: f64,
    generation: Option<u64>,
}

pub(crate) struct StageReport {
    pub(crate) metrics: Metrics,
    balance: Option<VerifiedBalance>,
}

pub(crate) struct EndpointSample {
    pub(crate) native: Option<crate::integrate::NativeImage>,
    pub(crate) charge: Vec<f64>,
    pub(crate) flow: Vec<f64>,
    pub(crate) bound_step: f64,
    pub(crate) truncation: Option<Arc<[f64]>>,
}

#[derive(Debug)]
struct Workspace {
    hb_stability: Option<hb::Certificate>,
    tap_upstream: Vec<Vec<usize>>,
    native: Option<Native>,
    workers: usize,
    other_nonlinear: bool,
    direct_csc: bool,
    delta_plan: Option<osdi::LinearDeltaPlan>,
    fused: Option<osdi::Fused>,
    timing: NewtonTiming,
    native_error: Option<crate::api::AmsError>,
    projection: Projection,
    floating: Option<Projection>,
    shorts: Vec<ShortStamp>,
    matrix: Matrix,
    base: Vec<f64>,
    charge: Vec<(usize, f64)>,
    charge_base: Vec<f64>,
    constant_devices: Option<DeviceIdentities>,
    cached_schur: Option<CachedSchur>,
    frozen_linear: Vec<(usize, f64)>,
    prepared: Vec<PreparedDevice>,
    mode: EvalMode,
    limited: bool,
    dc_stats: DcStats,
    sparse: [Option<CachedNewtonLu>; 2],
    // Promotion survives numeric cache invalidation, separately for jump
    // projection and ordinary Newton matrices.
    dense_promoted: [bool; 2],
    lu_calls: (u64, u64),
    linear_terms: Vec<(usize, usize, usize)>,
    dc_leaves: Vec<dc::Leaf>,
    voltage_slots: Vec<usize>,
    line_dc: Vec<(usize, f64)>,
    line_local: Vec<(usize, f64)>,
    wave_slots: Vec<Vec<usize>>,
    norton_stamps: Vec<NortonStamp>,
    switches: Vec<SwitchStamp<Option<usize>>>,
    drivers: Vec<[Slots; 2]>,
    diodes: Vec<Slots>,
    rhs: Vec<f64>,
    injection_tails: InjectionTails,
}
// Coordinate stencils are shared by assembly and the failure-only structural check.
#[derive(Debug)]
enum SwitchStamp<T> {
    Conductance([T; 4]),
    Branch([T; 5]),
}
impl<T> SwitchStamp<T> {
    fn entries(&self) -> &[T] {
        match self {
            Self::Conductance(a) => a,
            Self::Branch(a) => a,
        }
    }
}
struct ContactStencils {
    drivers: Vec<[Stencil; 2]>,
    switches: Vec<SwitchStamp<(Node, Node)>>,
    diodes: Vec<Stencil>,
}
impl ContactStencils {
    fn new(core: &Core, switches: &[Switch], drivers: &[SsL2e]) -> Self {
        let mut returns: Vec<_> = drivers
            .iter()
            .map(|d| {
                if d.coupling == Coupling::Pin4 {
                    [d.vdd, d.vss]
                } else {
                    [GROUND; 2]
                }
            })
            .collect();
        for p in &core.ports {
            for &i in &p.drivers {
                returns[i] = p.currents;
            }
        }
        let ds: Vec<_> = drivers
            .iter()
            .zip(returns)
            .map(|(d, r)| [stencil(d.pad, d.vdd, r[0]), stencil(d.pad, d.vss, r[1])])
            .collect();
        let sw = switches
            .iter()
            .enumerate()
            .map(|(index, s)| {
                if let Some(&i) = core.switch_branches.get(&index) {
                    SwitchStamp::Branch([(s.p, i), (s.n, i), (i, s.p), (i, s.n), (i, i)])
                } else {
                    SwitchStamp::Conductance(stencil(s.p, s.n, s.n))
                }
            })
            .collect();
        let pn: Vec<_> = core.diodes.iter().map(|d| stencil(d.p, d.n, d.n)).collect();
        Self {
            drivers: ds,
            switches: sw,
            diodes: pn,
        }
    }
    fn flow_pattern(&self, core: &Core) -> Matrix {
        let mut pattern = core.g.clone();
        for st in self
            .drivers
            .iter()
            .flatten()
            .map(|st| st.as_slice())
            .chain(self.switches.iter().map(SwitchStamp::entries))
            .chain(self.diodes.iter().map(|st| st.as_slice()))
        {
            for &(i, j) in st {
                stamp(&mut pattern, i, j, 1.);
            }
        }
        for l in core.layouts.iter() {
            for (i, j, _) in l.entries() {
                stamp(&mut pattern, i, j, 1.);
            }
        }
        for line in &core.tlines {
            for (i, j, _) in line
                .dc_terms()
                .into_iter()
                .chain(line.wave_terms(false))
                .chain(line.wave_terms(true))
            {
                stamp(&mut pattern, i, j, 1.);
            }
        }
        for tap in &core.delay_taps {
            stamp(&mut pattern, tap.y, tap.a, 1.);
        }
        for nodes in &core.wave_rows {
            for &i in nodes.iter() {
                for &j in nodes.iter() {
                    stamp(&mut pattern, i, j, 1.);
                }
            }
        }
        for p in &core.norton_ports {
            for (row, col) in p.stencil() {
                stamp(&mut pattern, row, col, 1.);
            }
        }
        pattern
    }
}

impl Core {
    fn stamp_short_pattern(&self, pattern: &mut Matrix) {
        for &(keep, tie) in &self.shorts {
            stamp(pattern, tie, tie, 1.);
            stamp(pattern, tie, keep, -1.);
            if keep != GROUND {
                for (j, _) in pattern.row(tie.0).to_vec() {
                    pattern.add(keep.0, j, 1.);
                }
            }
        }
    }
    fn stamp_device_flow_pattern(&self, pattern: &mut Matrix) {
        for dev in &self.devices {
            for (r, &i) in dev.0.nodes().iter().enumerate() {
                for (c, &j) in dev.0.nodes().iter().enumerate() {
                    if dev.0.resist_entry(r, c) {
                        stamp(pattern, i, j, 1.);
                    }
                }
            }
        }
    }
}

impl Workspace {
    fn new(
        core: &Core,
        switches: &[Switch],
        drivers: &[SsL2e],
        arenas: Option<osdi::ArenaPool>,
    ) -> Self {
        let (g, q) = (&core.g, &core.q.lin);
        let stencils = ContactStencils::new(core, switches, drivers);
        let mut pattern = stencils.flow_pattern(core);
        let ContactStencils {
            drivers: ds,
            switches: sw,
            diodes: pn,
        } = stencils;
        for &i in &core.ic_nodes {
            stamp(&mut pattern, i, i, 1.);
        }
        if core.traits.nonlinear() {
            core.dc_blocks.get_or_init(|| {
                // Capacitively coupled stages can be independent at DC.
                let mut dc = pattern.clone();
                core.stamp_device_flow_pattern(&mut dc);
                core.stamp_short_pattern(&mut dc);
                crate::sparse_lu::dc_blocks(&dc).map(Arc::new)
            });
        }
        pattern.add_scaled(&core.q.pat, 1.);
        for dev in &core.devices {
            for &i in dev.0.nodes() {
                for &j in dev.0.nodes() {
                    stamp(&mut pattern, i, j, 1.);
                }
            }
        }
        if core.traits.nonlinear() {
            for i in &core.gmin_nodes {
                stamp(&mut pattern, *i, *i, 1.);
            }
        }
        core.stamp_short_pattern(&mut pattern);
        pattern.freeze();
        let shorts = core
            .shorts
            .iter()
            .map(|&(keep, tie)| ShortStamp {
                keep,
                tie,
                diag: pattern.slot(tie.0, tie.0),
                other: (keep != GROUND).then(|| pattern.slot(tie.0, keep.0)),
                moves: pattern
                    .row(tie.0)
                    .iter()
                    .map(|&(j, _)| {
                        (
                            pattern.slot(tie.0, j),
                            (keep != GROUND).then(|| pattern.slot(keep.0, j)),
                        )
                    })
                    .collect(),
            })
            .collect();
        let projection = Projection::new(&pattern, core, false);
        // Keep the extra summed-row slots out of the DC and small-signal
        // patterns. Even structural zeros can change sparse pivot order.
        let floating = (!core.traits.nonlinear() && !core.groups.is_empty())
            .then(|| Projection::new(&pattern, core, true));
        let prepared = core
            .devices
            .iter()
            .map(|d| PreparedDevice::new(&*d.0, core, &pattern, &projection))
            .collect();
        let slot =
            |(i, j): (Node, Node)| (i != GROUND && j != GROUND).then(|| pattern.slot(i.0, j.0));
        let slots = |pairs: &Stencil, sign: f64| Slots {
            index: pairs.map(slot),
            sign,
        };
        let switches: Vec<_> = sw
            .into_iter()
            .map(|s| match s {
                SwitchStamp::Conductance(a) => SwitchStamp::Conductance(a.map(slot)),
                SwitchStamp::Branch(a) => SwitchStamp::Branch(a.map(slot)),
            })
            .collect();
        let drivers: Vec<[Slots; 2]> = ds
            .iter()
            .zip(drivers)
            .map(|(s, d)| {
                std::array::from_fn(|i| {
                    slots(
                        &s[i],
                        if d.coupling == Coupling::Lumped {
                            -1.
                        } else {
                            1.
                        },
                    )
                })
            })
            .collect();
        let diodes = pn.iter().map(|s| slots(s, 1.)).collect();
        let mut charge = vec![];
        let mut base = vec![0.; pattern.nnz()];
        for i in 0..g.dim() {
            for &(j, v) in g.row(i) {
                base[pattern.slot(i, j)] = v;
            }
            for &(j, v) in q.row(i) {
                let slot = pattern.slot(i, j);
                charge.push((slot, v));
            }
        }
        let mut voltage_slots = vec![0; g.dim()];
        if core.traits.nonlinear() {
            for n in &core.gmin_nodes {
                voltage_slots[n.0] = pattern.slot(n.0, n.0);
            }
        }
        let mut linear_mask: Vec<_> = base.iter().map(|&v| v != 0.).collect();
        for &slot in switches
            .iter()
            .map(SwitchStamp::entries)
            .chain(drivers.iter().flatten().map(|s| s.index.as_slice()))
            .flatten()
            .flatten()
        {
            linear_mask[slot] = true;
        }
        // A released port has no numeric DC stamp. Its entire incidence stencil
        // still participates in delta-form Newton, including the direct CSC plan.
        let norton_stamps = core
            .norton_ports
            .iter()
            .map(|p| {
                let slots = p.stencil().map(slot);
                for &k in slots.iter().flatten() {
                    linear_mask[k] = true;
                }
                NortonStamp {
                    rhs_row: p.node,
                    return_row: p.return_node,
                    slots,
                }
            })
            .collect();
        let mut line_slots = |terms: fn(&Line) -> [(Node, Node, f64); 6]| {
            core.tlines
                .iter()
                .flat_map(terms)
                .filter_map(|(i, j, g)| {
                    let k = slot((i, j))?;
                    linear_mask[k] = true;
                    Some((k, g))
                })
                .collect()
        };
        let mut line_dc: Vec<_> = line_slots(Line::dc_terms);
        let line_local = line_slots(|line| line.wave_terms(false));
        for tap in &core.delay_taps {
            let k = pattern.slot(tap.y.0, tap.a.0);
            linear_mask[k] = true;
            line_dc.push((k, -1.));
        }
        let wave_slots: Vec<Vec<usize>> = core
            .wave_rows
            .iter()
            .map(|nodes| {
                let mut slots = Vec::new();
                for i in nodes.iter() {
                    for j in nodes.iter() {
                        let slot = pattern.slot(i.0, j.0);
                        linear_mask[slot] = true;
                        slots.push(slot);
                    }
                }
                slots
            })
            .collect();
        let mut linear_terms = Vec::new();
        for i in 0..pattern.dim() {
            for &(j, _) in pattern.row(i) {
                let slot = pattern.slot(i, j);
                if linear_mask[slot] {
                    linear_terms.push((i, j, slot));
                }
            }
        }
        let pattern_nnz = pattern.nnz();
        let native = arenas.map(|pool| Native::new(core, &pattern, &projection, pool));
        Self {
            hb_stability: None,
            tap_upstream: core.tap_upstream(&pattern),
            shorts,
            projection,
            floating,
            native,
            direct_csc: false,
            delta_plan: None,
            fused: None,
            workers: 1,
            other_nonlinear: !core.devices.is_empty()
                || !core.diodes.is_empty()
                || !core.shorts.is_empty(),
            timing: Default::default(),
            native_error: None,
            wave_slots,
            line_local,
            line_dc,
            norton_stamps,
            dc_leaves: dc::Leaf::find(core, &pattern),
            matrix: pattern,
            base,
            charge_base: vec![0.; charge.len()],
            frozen_linear: if core.traits.nonlinear() || !core.devices.is_empty() {
                vec![(0, 0.); pattern_nnz]
            } else {
                vec![]
            },
            linear_terms,
            voltage_slots,
            prepared,
            mode: EvalMode::SAMPLE,
            limited: false,
            dc_stats: Default::default(),
            sparse: [None, None],
            dense_promoted: [false; 2],
            lu_calls: (0, 0),
            constant_devices: None,
            cached_schur: None,
            charge,
            switches,
            drivers,
            diodes,
            rhs: vec![0.; g.dim()],
            injection_tails: InjectionTails::new(core),
        }
    }
    fn use_fused(&self) -> bool {
        // Large native-only systems retain their parallel linear reductions.
        self.workers == 1 || self.other_nonlinear
    }

    // Only symbolic bindings survive a change of switches or Norton drives.
    // Reload their numerical values from frozen_linear on each direct pass.
    fn prepare_fused(&mut self, core: &Core) {
        if self.fused.is_none() {
            let factor = self.sparse[0]
                .as_mut()
                .unwrap()
                .factorization
                .sparse_numeric()
                .unwrap();
            self.fused = Some(osdi::Fused::new(
                factor.csr_to_csc(),
                core,
                &self.linear_terms,
                &self.charge,
                &self.diodes,
                &mut self.prepared,
                self.native.as_ref(),
            ));
        }
    }

    fn stamp(&mut self, circuit: &Circuit, t: f64, x: &[f64], eq: Equation) {
        self.stamp_locked(circuit, t, x, eq, None);
    }
    fn stamp_locked(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        eq: Equation,
        arenas: Option<&mut osdi::Arenas>,
    ) {
        self.direct_csc = false;
        self.stamp_newton(circuit, t, x, eq, arenas, false);
    }
    fn stamp_newton(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        eq: Equation,
        arenas: Option<&mut osdi::Arenas>,
        delta: bool,
    ) {
        let _assembly = crate::profiling::Stage::Assembly.enter();
        let perturb = eq.perturb();
        self.limited = false;
        let entries = self.matrix.entries_mut();
        self.rhs.fill(0.);
        self.injection_tails.0.fill(0.);
        let mut add = |node, value| self.injection_tails.add(&mut self.rhs, node, value);
        for (i, (p, n, _)) in circuit.core.sources.iter().enumerate() {
            let v = perturb.source_value(i, &circuit.core, t, self.mode.analysis == Analysis::Tran);
            add(*p, v);
            add(*n, -v);
        }
        for tr in circuit.transitions.iter() {
            add(tr.branch, perturb.alpha * tr.value(t));
        }
        for SmoothCurrent(p, n, law) in &circuit.core.smooth {
            let v = law(t).0 * perturb.alpha;
            add(*p, -v);
            add(*n, v);
        }
        for (stamp, &drive) in self.norton_stamps.iter().zip(circuit.norton_drives.iter()) {
            stamp.stamp_rhs(drive.at(t).1 * perturb.alpha, &mut add);
        }
        let projected = matches!(eq, Equation::Jump(..) | Equation::Differentiated(_))
            || matches!(eq, Equation::Transient(k, _) if k != 0. && self.floating.is_some());
        if !projected {
            self.injection_tails.finish(&mut self.rhs);
        }
        // With fixed linear devices only the Q slots change between stages.
        // Weak identities survive address reuse and distinguish rollback states.
        // The same drive identity can be queried at earlier times during replay.
        let fixed_norton_g = circuit
            .norton_drives
            .iter()
            .all(|r| r.from.0 == r.target.0 || t >= r.end);
        let reusable = fixed_norton_g
            && self
                .constant_devices
                .as_ref()
                .is_some_and(|(drivers, switches, norton)| {
                    std::ptr::eq(norton.as_ptr(), Arc::as_ptr(&circuit.norton_drives))
                        && std::ptr::eq(drivers.as_ptr(), Arc::as_ptr(circuit.drivers.storage()))
                        && std::ptr::eq(switches.as_ptr(), Arc::as_ptr(&circuit.switches))
                });

        if reusable && perturb.clean() && !self.frozen_linear.is_empty() {
            if !self.direct_csc {
                entries.copy_from_slice(&self.frozen_linear);
            }
        } else if reusable && perturb.clean() {
            for (&(k, _), &base) in self.charge.iter().zip(&self.charge_base) {
                entries[k].1 = base;
            }
        } else {
            self.constant_devices = None;
            self.cached_schur = None;
            for (v, &base) in entries.iter_mut().zip(&self.base) {
                v.1 = base;
            }
            for (stamp, &drive) in self.norton_stamps.iter().zip(circuit.norton_drives.iter()) {
                stamp.stamp_shunt(drive.at(t).0, |slot, gain| entries[slot].1 += gain);
            }
            let line_terms = if self.mode.analysis == Analysis::Dc {
                &self.line_dc
            } else {
                &self.line_local
            };
            for &(slot, g) in line_terms {
                entries[slot].1 += g;
            }
            if self.mode.analysis == Analysis::Tran {
                for (tap, hist) in circuit.tap_histories() {
                    self.rhs[tap.y.0] += hist.tap_value(t, tap.td);
                }
                for (line, hist) in circuit.core.tlines.iter().zip(circuit.line_history.iter()) {
                    for (row, v) in line
                        .currents
                        .into_iter()
                        .zip(hist.incoming(t, line.spec.td))
                    {
                        self.rhs[row.0] += v;
                    }
                }
            }
            for (channel, slots) in circuit.channels.iter().zip(&self.wave_slots) {
                channel.stamp(t, matches!(eq, Equation::Dc(_)), |law| {
                    for (&slot, &gain) in slots.iter().zip(&law.gain) {
                        entries[slot].1 += gain;
                    }
                    for (&row, &bias) in channel.waves.iter().zip(&law.bias) {
                        self.rhs[row.0] -= bias;
                    }
                });
            }
            for (s, slots) in circuit.switches.iter().zip(&self.switches) {
                match slots {
                    SwitchStamp::Conductance(index) => {
                        Slots {
                            index: *index,
                            sign: 1.,
                        }
                        .add(entries, 1. / s.resistance());
                    }
                    SwitchStamp::Branch(index) => {
                        let (g, d) = s.branch_coefficients();
                        for (&slot, v) in index.iter().zip([1., -1., g, -g, d]) {
                            if let Some(k) = slot {
                                entries[k].1 += v;
                            }
                        }
                    }
                }
            }
            for (d, slots) in circuit.drivers.iter().zip(&self.drivers) {
                for (slot, g) in slots.iter().zip(d.conductances(t)) {
                    slot.drive(entries, g, perturb.alpha);
                }
            }
            let linear_frozen = fixed_norton_g
                && !circuit.has_delay_history()
                && self.shorts.is_empty()
                && perturb.clean()
                && circuit.drivers.iter().all(|d| d.ramp_duration() == 0.);
            if linear_frozen {
                if !self.frozen_linear.is_empty() {
                    self.frozen_linear.copy_from_slice(entries);
                }
                self.constant_devices = Some((
                    Arc::downgrade(circuit.drivers.storage()),
                    Arc::downgrade(&circuit.switches),
                    Arc::downgrade(&circuit.norton_drives),
                ));
                for (&(k, _), base) in self.charge.iter().zip(&mut self.charge_base) {
                    *base = entries[k].1;
                }
            }
        }
        if self.direct_csc && self.constant_devices.is_some() {
            if self.use_fused() {
                let Equation::Transient(k, history) = eq else {
                    unreachable!()
                };
                match self.stamp_fused(&circuit.core, t, x, k, history, arenas) {
                    Ok(limited) => self.limited = limited,
                    Err(e) => self.native_error = Some(e),
                }
                return;
            }
            if let (Equation::Transient(k, history), Some(native), Some(pool)) =
                (eq, &mut self.native, arenas)
            {
                let result = native
                    .eval_stamp(
                        t,
                        x,
                        self.mode,
                        circuit.core.gmin,
                        true,
                        pool,
                        osdi::StampForm::TransientDelta(k),
                    )
                    .and_then(|()| {
                        let plan = self.delta_plan.get_or_insert_with(|| {
                            osdi::LinearDeltaPlan::new(
                                native,
                                &self.linear_terms,
                                &circuit.core.q.lin,
                                &self.charge,
                            )
                        });
                        native.delta_system(&mut self.rhs, plan, &self.frozen_linear, x, k, history)
                    });
                self.native_error = result.err();
                self.limited = native.limited;
                return;
            }
            unreachable!("direct CSC requires a native transient Newton stage");
        }
        self.direct_csc = false;
        if delta {
            if matches!(eq, Equation::Dc(_))
                && perturb.clean()
                && circuit.switches.is_empty()
                && circuit.drivers.is_empty()
                && circuit.core.norton_ports.is_empty()
                && !circuit.has_delay_history()
                && circuit.channels.is_empty()
            {
                for leaf in &self.dc_leaves {
                    leaf.reduce(entries, &mut self.rhs);
                }
            }
            for &(i, j, slot) in &self.linear_terms {
                self.rhs[i] -= entries[slot].1 * x[j];
            }
        }
        for (d, slots) in circuit.core.diodes.iter().zip(&self.diodes) {
            let v = voltage(x, d.p) - voltage(x, d.n);
            let (v0, i0, g) = d.tangent(v);
            let offset = if delta {
                -(i0 + g * (v - v0))
            } else {
                g * v0 - i0
            };
            slots.add(entries, g);
            inject(&mut self.rhs, d.p, offset);
            inject(&mut self.rhs, d.n, -offset);
        }
        for (dev, prepared) in circuit.core.devices.iter().zip(&mut self.prepared) {
            let flags = evaluate(
                &*dev.0,
                t,
                x,
                self.mode,
                &mut prepared.local,
                &mut prepared.out,
            );
            self.limited |= flags.limited;
            prepared.scatter(
                dev.0.nodes(),
                &prepared.jf,
                &prepared.out.f,
                delta,
                &prepared.out.jf,
                1.,
                entries,
                &mut self.rhs,
            );
        }
        if let Some(native) = &mut self.native {
            let gmin = circuit.core.gmin;
            let form = match (delta, eq) {
                (true, Equation::Transient(k, _)) if self.shorts.is_empty() => {
                    osdi::StampForm::TransientDelta(k)
                }
                (true, _) => osdi::StampForm::Delta,
                _ => osdi::StampForm::Absolute,
            };
            let result = match arenas {
                Some(pool) => native.eval_stamp(t, x, self.mode, gmin, true, pool, form),
                None => native.eval(t, x, self.mode, gmin, true),
            };
            if let Err(e) = result {
                self.native_error = Some(e);
                return;
            }
            self.limited |= native.limited;
            native.resist(&mut self.matrix, &mut self.rhs, (!delta).then_some(x));
        }
        let entries = self.matrix.entries_mut();
        if perturb.g != 0. {
            for i in &circuit.core.gmin_nodes {
                let k = self.voltage_slots[i.0];
                entries[k].1 += perturb.g;
                if delta {
                    self.rhs[i.0] -= perturb.g * x[i.0];
                }
            }
        }
        for s in &self.shorts {
            for &(src, dst) in &s.moves {
                if let Some(dst) = dst {
                    entries[dst].1 += entries[src].1;
                }
                entries[src].1 = 0.;
            }
            entries[s.diag].1 = 1.;
            if let Some(k) = s.other {
                entries[k].1 = -1.;
            }
            if projected {
                self.injection_tails.merge(&mut self.rhs, s.keep, s.tie);
            } else {
                let rhs = self.rhs[s.tie.0];
                inject(&mut self.rhs, s.keep, rhs);
            }
            self.rhs[s.tie.0] = if delta {
                voltage(x, s.keep) - x[s.tie.0]
            } else {
                0.
            };
        }
        match eq {
            Equation::Dc(terms) => {
                if terms.clamp_ic {
                    for i in &circuit.core.ic_nodes {
                        let diag = self.matrix.slot(i.0, i.0);
                        let n = self.matrix.row(i.0).len();
                        let first = self.matrix.slot(i.0, self.matrix.row(i.0)[0].0);
                        let entries = self.matrix.entries_mut();
                        for e in &mut entries[first..first + n] {
                            e.1 = 0.;
                        }
                        entries[diag].1 = 1.;
                        self.rhs[i.0] = circuit.core.init[i.0] - if delta { x[i.0] } else { 0. };
                    }
                }
            }
            Equation::Jump(_, current) | Equation::Differentiated(current) => {
                for (i, &value) in current.iter().take(self.rhs.len()).enumerate() {
                    self.injection_tails.add(&mut self.rhs, Node(i), value);
                }
                self.injection_tails
                    .project(&mut self.rhs, &circuit.core.groups);
                let Equation::Jump(q, _) = eq else {
                    // Differentiated KCL needs both the summed static rows
                    // and the individual terminal flows on all other rows.
                    if !circuit.core.groups.is_empty() {
                        self.projection.stamp_matrix(entries, 0.);
                    }
                    return;
                };
                self.projection.stamp(entries, &mut self.rhs, q);
                if delta {
                    for &i in &self.projection.differential {
                        for &(j, c) in circuit.core.q.lin.row(i) {
                            self.rhs[i] -= c * x[j];
                        }
                    }
                }
                if let Some(native) = &mut self.native {
                    native.charge(
                        1.,
                        true,
                        &mut self.projection.matrix,
                        &mut self.rhs,
                        (!delta).then_some(x),
                        &self.projection.differential,
                    );
                }
                for (dev, d) in circuit.core.devices.iter().zip(&self.prepared) {
                    if dev.0.has_nonlinear_charge() {
                        d.scatter(
                            &d.jump_rows,
                            &d.jump_jq,
                            &d.out.q,
                            delta,
                            &d.out.jq,
                            1.,
                            self.projection.matrix.entries_mut(),
                            &mut self.rhs,
                        );
                    }
                }
            }
            Equation::Transient(c, history) => {
                if let Some(floating) = self.floating.as_mut().filter(|_| c != 0.) {
                    floating.stamp_matrix(entries, c);
                    // The history uses the same summed and differential rows
                    // as the projected matrix (see project_floating_history).
                    self.injection_tails
                        .project(&mut self.rhs, &circuit.core.groups);
                    for (b, h) in self.rhs.iter_mut().zip(history) {
                        *b += h;
                    }
                    return;
                }
                for &(k, q) in &self.charge {
                    entries[k].1 += c * q;
                }
                if delta {
                    for (i, b) in self.rhs.iter_mut().enumerate() {
                        for &(j, q) in circuit.core.q.lin.row(i) {
                            *b -= c * q * x[j];
                        }
                    }
                }
                if c != 0. {
                    for (dev, d) in circuit.core.devices.iter().zip(&self.prepared) {
                        if dev.0.has_nonlinear_charge() {
                            d.scatter(
                                &d.rows,
                                &d.jq,
                                &d.out.q,
                                delta,
                                &d.out.jq,
                                c,
                                entries,
                                &mut self.rhs,
                            );
                        }
                    }
                }
                if c != 0. {
                    if let Some(native) = &mut self.native {
                        native.charge(
                            c,
                            false,
                            &mut self.matrix,
                            &mut self.rhs,
                            (!delta).then_some(x),
                            &[],
                        );
                    }
                }
                for (b, h) in self.rhs.iter_mut().zip(history) {
                    *b += h;
                }
            }
        }
    }
    // A device subtracts node potentials internally. An ulp at the local
    // bias scale, amplified by a stiff tangent, can exceed the current
    // tolerance even when the Newton correction has converged. Bound this
    // rounding error within each physical domain.
    fn transient_roundoff(&self, row: usize, bias: &[f64], core: &Core) -> Option<f64> {
        let mut magnitude = [0.0_f64; 3];
        let mut slope = [0.; 3];
        for &(col, csr) in self.matrix.row(row) {
            let value = if self.direct_csc {
                self.native
                    .as_ref()?
                    .jacobian_at_csr_slot(self.matrix.slot(row, col))
            } else {
                csr
            };
            if value != 0. {
                let group = if core.thermal[col] {
                    2
                } else {
                    usize::from(core.dc_voltage_rows.binary_search(&col).is_ok())
                };
                magnitude[group] = magnitude[group].max(bias[col].abs());
                slope[group] += value.abs();
            }
        }
        let floor = 8.
            * f64::EPSILON
            * (magnitude[0] * slope[0] + magnitude[1] * slope[1] + magnitude[2] * slope[2]);
        floor.is_finite().then_some(floor)
    }

    #[cold]
    fn failed_solve(
        &self,
        cause: crate::api::AmsError,
        eq: Equation,
        delta: bool,
        x: &[f64],
    ) -> StageFailure {
        if !matches!(eq, Equation::Transient(..)) {
            return cause.into();
        }
        StageFailure {
            cause,
            evidence: Some(Box::new(NewtonEvidence {
                residual: self.residual_ranking(eq, delta, x),
                ..Default::default()
            })),
        }
    }

    #[cold]
    fn residual_ranking(&self, eq: Equation, delta: bool, x: &[f64]) -> TopFive {
        let matrix = self.system(eq).0;
        TopFive::from_scores(self.rhs.iter().enumerate().map(|(i, &rhs)| {
            let r = if delta {
                rhs
            } else {
                rhs - matrix.row(i).iter().map(|&(j, v)| v * x[j]).sum::<f64>()
            };
            (i, r)
        }))
    }

    // Both direct CSC assembly and the solve must agree on the backend.
    // A dense backward-error retry promotes this pattern for future stages.
    fn use_cached_sparse(&self, a: &Matrix, plan: &Backend, nonlinear: bool, jump: bool) -> bool {
        nonlinear
            && (a.dim() > DENSE_MAX
                || matches!(plan, Backend::Sparse)
                || (self.native.is_some() && a.dim() >= 8)
                || (matches!(plan, Backend::Auto) && self.dense_promoted[usize::from(jump)]))
    }

    // The unlimited, residual-only callback leaves the direct CSC
    // Jacobian intact. Estimate the remaining correction with its factors.
    // Keep the verified state and device history, never apply this estimate.
    fn chord_converged(
        &mut self,
        eq: Equation,
        sample: &VerifiedBalance,
        y: &[f64],
        small: impl Fn(usize, f64, f64) -> bool,
    ) -> bool {
        let Equation::Transient(k, history) = eq else {
            return false;
        };
        let Some(lu) = self.sparse[0]
            .as_mut()
            .and_then(|f| f.factorization.sparse_numeric())
        else {
            return false;
        };
        let native = self.native.as_ref().unwrap();
        let _stage = crate::profiling::Stage::Solve.enter();
        let start = Instant::now();
        for (i, rhs) in self.rhs.iter_mut().enumerate() {
            let stored = k * (sample.builtin_charge[i] + native.q[i]);
            *rhs = history.get(i).copied().unwrap_or(0.) - stored - sample.flow[i];
        }
        self.timing.chord_solves += 1;
        let delta = lu.solve_csc(&self.matrix, &native.jr, &self.rhs, self.workers);
        self.timing.lu_solve_time += start.elapsed();
        delta.is_ok_and(|d| {
            d.iter()
                .zip(y)
                .enumerate()
                .all(|(i, (&change, &value))| small(i, change, value))
        })
    }

    fn solve_iteration(
        &mut self,
        eq: Equation,
        plan: &Backend,
        iter: usize,
        nonlinear: bool,
        lu_mode: crate::SparseLuMode,
        factors: &mut Option<Factorization>,
    ) -> Result<(Vec<f64>, Metrics)> {
        let jump = matches!(eq, Equation::Jump(..));
        let a = eq.matrix(&self.matrix, &self.projection, self.floating.as_ref());
        let csc = self.direct_csc.then(|| {
            self.native.as_ref().map_or_else(
                || self.fused.as_ref().unwrap().values.as_slice(),
                |native| native.jr.as_slice(),
            )
        });
        // Positive transient coefficients always use the same frozen
        // pattern (including the floating-row projection). Keep linear
        // numeric matching separate from nonlinear symbolic matching.
        let linear_sparse = !nonlinear
            && matches!(eq, Equation::Transient(k, _) if k > 0.)
            && lu_mode == crate::SparseLuMode::CrossStageRefactor
            && (a.dim() > DENSE_MAX || matches!(plan, Backend::Sparse))
            && !requires_numeric_dispatch(plan, a);
        let sparse = self.use_cached_sparse(a, plan, nonlinear, jump);
        let cache = &mut self.sparse[usize::from(jump)];
        // On the first iteration re-run dispatch for patterns where the star
        // or Schur decision depends on numerical values. A speculative solve
        // may previously have selected a sparse fallback for the same pattern.
        let dispatch_again = sparse && iter == 0 && requires_numeric_dispatch(plan, a);
        if jump && sparse && !requires_numeric_dispatch(plan, a) {
            // Keep singular projection failures on the ordinary jump-repair path.
            CachedNewtonLu::prepare(cache, a, plan, self.workers)?;
        }
        if linear_sparse {
            // Remove the entry until the update succeeds. A failed pivot
            // search must never leave a false hit on the newly loaded stamp.
            if let Some(mut cached) = cache.take().filter(|c| &c.backend == plan) {
                let factor = cached.factorization.sparse_numeric().unwrap();
                factor.set_workers(self.workers);
                // A switch change or rollback can change G even at fixed k.
                let reused = factor.same_values(a);
                let before = factor.stats();
                let ready = reused || {
                    let start = Instant::now();
                    let _stage = crate::profiling::Stage::Refactor.enter();
                    let updated = factor.update_linear(a)?;
                    self.timing.lu_refactor_time += start.elapsed();
                    updated
                };
                if ready {
                    cached.record_update(before, &mut self.lu_calls, a.dim());
                    let start = Instant::now();
                    let _stage = crate::profiling::Stage::Solve.enter();
                    let (x, mut metrics) = cached.factorization.solve(a, &self.rhs)?;
                    self.timing.lu_solve_time += start.elapsed();
                    metrics.reused_factor = reused;
                    *cache = Some(cached);
                    return Ok((x, metrics));
                }
            }
        }
        if sparse && !dispatch_again {
            if let Some(cached) = cache.as_mut().filter(|c| &c.backend == plan) {
                let factor = cached.factorization.sparse_numeric().unwrap();
                factor.set_workers(self.workers);
                let before = factor.stats();
                let start = Instant::now();
                let cross_stage = matches!(eq, Equation::Transient(..))
                    && lu_mode == crate::SparseLuMode::CrossStageRefactor;
                if cross_stage {
                    let _stage = crate::profiling::Stage::Refactor.enter();
                    factor.update_stage(
                        a,
                        csc,
                        iter,
                        self.native
                            .as_ref()
                            .and_then(|n| n.changed_columns())
                            .filter(|_| iter > 0 && !self.other_nonlinear),
                    )?;
                    self.timing.lu_refactor_time += start.elapsed();
                } else if iter == 0 {
                    let _stage = crate::profiling::Stage::Factor.enter();
                    if let Some(v) = csc {
                        factor.factor_csc(v)?;
                    } else {
                        factor.factor(a)?;
                    }
                    self.timing.lu_factor_time += start.elapsed();
                } else {
                    let _stage = crate::profiling::Stage::Refactor.enter();
                    if let Some(v) = csc {
                        factor.refactor_csc(v)?;
                    } else {
                        factor.refactor(a)?;
                    }
                    self.timing.lu_refactor_time += start.elapsed();
                }
                cached.record_update(before, &mut self.lu_calls, a.dim());
                let start = Instant::now();
                let _stage = crate::profiling::Stage::Solve.enter();
                let result = if let Some(csc) = csc {
                    let mut metrics = cached.factorization.metrics;
                    cached
                        .factorization
                        .sparse_numeric()
                        .unwrap()
                        .solve_csc(a, csc, &self.rhs, self.workers)
                        .map(|y| {
                            metrics.rail_solve = start.elapsed();
                            (y, metrics)
                        })
                } else {
                    cached.factorization.solve(a, &self.rhs)
                };
                self.timing.lu_solve_time += start.elapsed();
                return result;
            }
        }
        let fresh = factors.is_none();
        if fresh {
            let start = Instant::now();
            let _stage = crate::profiling::Stage::Factor.enter();
            *factors = Some(Factorization::with_pivoting(
                a,
                plan,
                self.workers,
                self.native.is_some(),
            )?);
            self.timing.lu_factor_time += start.elapsed();
        }
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let fact = factors.as_mut().unwrap();
        let dense = fact.is_dense();
        // For non-native digital bridges the drive/rollback schedule must
        // not change the arithmetic of a later dense solve. Reuse the exact
        // numeric retry only when the same driven stamp fails its check.
        let driven = self.native.is_none() && !self.drivers.is_empty();
        let mut replay = if driven { fact.bridge_replay(a) } else { None };
        if driven && dense {
            if let Some(previous) = cache.as_mut().filter(|c| &c.backend == plan) {
                let retry = &mut previous.factorization;
                if retry.sparse_numeric().unwrap().same_values(a) {
                    let candidate = replay.as_mut().unwrap_or(fact);
                    let result = candidate.solve_checked(a, &self.rhs).or_else(|_| {
                        self.timing.dense_fallbacks += 1;
                        retry.solve(a, &self.rhs)
                    });
                    // A cached retry must leave the same guarded alternative
                    // available as a freshly factored one.
                    let result = if replay.is_some() {
                        result.or_else(|e| fact.solve_checked(a, &self.rhs).map_err(|_| e))
                    } else {
                        result
                    };
                    self.timing.lu_solve_time += start.elapsed();
                    return result;
                }
            }
        }
        // Preserve the bridge's sparse retry order as well as its dense one.
        // Cache the factor that actually produced the accepted correction.
        let solution = if let Some(mut candidate) = replay {
            match candidate.solve(a, &self.rhs) {
                Ok(solution) => {
                    *fact = candidate;
                    solution
                }
                Err(e) => fact.solve_checked(a, &self.rhs).map_err(|_| e)?,
            }
        } else {
            fact.solve(a, &self.rhs)?
        };
        self.timing.lu_solve_time += start.elapsed();
        drop(_stage);
        // A rank warning can select sparse LU during factorization, before
        // the first solve. Promote it just like a failed dense residual check.
        let dense_retry = !sparse
            && matches!(plan, Backend::Auto)
            && a.dim() <= DENSE_MAX
            && solution.1.sparse_fallback;
        if dense_retry {
            self.timing.dense_fallbacks += 1;
            self.dense_promoted[usize::from(jump)] = nonlinear && !driven;
        }
        // Include uncached linear stages in the cost of full factorization.
        // A second TR-BDF2 solve may already have the first stage's factor.
        if fresh && (nonlinear || matches!(eq, Equation::Transient(..))) {
            if let Some(num) = fact.sparse_numeric() {
                self.lu_calls.0 += num.stats().factor_calls;
            }
        }
        if linear_sparse || sparse || (nonlinear && dense_retry) {
            let mut fact = factors.take().unwrap();
            // The fallback belongs to this solve, not to future refactors.
            if dense_retry && !driven {
                fact.metrics.sparse_fallback = false;
            }
            *cache = if fact.sparse_numeric().is_some() {
                Some(CachedNewtonLu {
                    factorization: fact,
                    backend: plan.clone(),
                })
            } else {
                None
            };
        }
        Ok(solution)
    }
    fn system(&self, eq: Equation) -> (&Matrix, &[f64]) {
        (
            eq.matrix(&self.matrix, &self.projection, self.floating.as_ref()),
            &self.rhs,
        )
    }
}
impl Circuit {
    pub(crate) fn has_diode_flicker(&self) -> bool {
        self.core.diodes.iter().any(|d| d.kf != 0.)
            || self.core.diode_instances.iter().any(|d| {
                matches!(
                    d,
                    DiodeInstance::Foundry {
                        has_flicker: true,
                        ..
                    }
                )
            })
    }

    pub(crate) fn require_white_device_noise(&self, bias: &[f64], analysis: &str) -> Result<()> {
        for device in &self.core.devices {
            let local = terminal_bias(device.0.as_ref(), bias);
            device.require_white(&local, bias.len(), analysis)?;
        }
        Ok(())
    }

    /// Sample an assembled device at a full circuit bias. Use the index returned
    /// by `CircuitBuilder::device`. Each tuple contains the positive and negative
    /// circuit nodes and the one-sided white density. Active flicker is an error.
    pub fn device_white_noise(&self, index: usize, bias: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        let device = self
            .core
            .devices
            .get(index)
            .ok_or_else(|| error("invalid noise device index"))?;
        if bias.len() != self.core.init.len() {
            return Err(error("device noise bias has the wrong dimension"));
        }
        let local = terminal_bias(device.0.as_ref(), bias);
        device.require_white(&local, bias.len(), "white noise sampling")?;
        device.white_sources(&local, bias.len())
    }

    /// C′, B′, E′ and substrate, followed by the external C, B, E rows for
    /// nonzero series resistances. Index BJTs in assembly order.
    pub fn bjt_nodes(&self, index: usize) -> &[Node] {
        self.core.bjts[index].nodes()
    }

    /// Independent intrinsic shot and series-resistance thermal current noise
    /// densities at a full circuit bias, in BJT assembly order.
    pub fn bjt_white_noise(
        &self,
        index: usize,
        bias: &[f64],
    ) -> impl Iterator<Item = (Node, Node, f64)> {
        let device = &self.core.bjts[index];
        let local = terminal_bias(device.as_ref(), bias);
        device.white_noise(&local).into_iter()
    }

    /// Intrinsic anode row in diode assembly order, including private RS junctions.
    pub fn diode_anode(&self, index: usize) -> Node {
        match &self.core.diode_instances[index] {
            DiodeInstance::Standard(i) => self.core.diodes[*i].p,
            DiodeInstance::Foundry { junctions, .. } => {
                self.core.devices[junctions.start].0.nodes()[0]
            }
        }
    }

    /// Independent one-sided white current densities at the instantaneous bias.
    pub fn diode_white_noise(
        &self,
        index: usize,
        bias: &[f64],
    ) -> impl Iterator<Item = (Node, Node, f64)> {
        let thermal = |i: usize| {
            let (p, n, r) = self.core.resistors[i];
            (p, n, crate::device::thermal_noise(self.core.temperature, r))
        };
        let mut extra = Vec::new();
        let standard = match &self.core.diode_instances[index] {
            DiodeInstance::Standard(i) => {
                let d = &self.core.diodes[*i];
                [
                    d.series_resistor.map(thermal),
                    Some((d.p, d.n, crate::device::shot_noise(d.current(bias)))),
                ]
            }
            DiodeInstance::Foundry {
                junctions,
                resistors,
                ..
            } => {
                extra.extend(resistors.clone().map(thermal));
                for i in junctions.clone() {
                    let junction = &self.core.devices[i].0;
                    let local = terminal_bias(junction.as_ref(), bias);
                    extra.extend(
                        junction
                            .white_noise_sources(&local)
                            .expect("foundry junctions supply shot noise"),
                    );
                }
                [None, None]
            }
        };
        standard.into_iter().flatten().chain(extra)
    }
}

impl Diode {
    fn current(&self, bias: &[f64]) -> f64 {
        self.operating_point(bias).1
    }

    fn operating_point(&self, bias: &[f64]) -> (f64, f64, f64) {
        let v = voltage(bias, self.p) - voltage(bias, self.n);
        let (v0, i0, g) = self.tangent(v);
        (v, i0 + g * (v - v0), g)
    }

    fn tangent(&self, v: f64) -> (f64, f64, f64) {
        crate::device::junction_tangent(
            v,
            self.isat,
            self.vt,
            self.breakdown,
            self.level_one_area.is_some(),
        )
    }
}
fn merge_row(m: &mut Matrix, keep: Node, tie: Node) {
    for (j, v) in m.row(tie.0).to_vec() {
        if keep != GROUND {
            m.add(keep.0, j, v)
        }
    }
    m.replace_row(tie.0, vec![]);
}
fn stamp(a: &mut Matrix, i: Node, j: Node, v: f64) {
    if i != GROUND && j != GROUND {
        a.add(i.0, j.0, v)
    }
}
fn inject(b: &mut [f64], i: Node, v: f64) {
    if i != GROUND {
        b[i.0] += v
    }
}
fn contact(a: &mut Matrix, p: Node, n: Node, g: f64, conserve: bool) {
    stamp(a, p, p, g);
    stamp(a, p, n, -g);
    if conserve {
        stamp(a, n, n, g);
        stamp(a, n, p, -g)
    }
}
impl Circuit {
    pub(crate) fn residual_row(&self, row: Node) -> Node {
        self.core.representative(row)
    }
    pub(crate) fn dc_clamps(&self) -> &[Node] {
        &self.core.ic_nodes
    }
    /// Resolve a descriptor node even when setup shorted it to another terminal.
    pub fn osdi_node(&self, instance: usize, name: &str) -> Option<Node> {
        let w = self.workspace.lock().unwrap();
        let pool = w.native.as_ref()?.pool.lock().unwrap();
        let arena = pool.devices.get(instance)?;
        let id = arena.node_names().iter().position(|n| n == name)?;
        let row = arena.scatter().external_node(id).ok()?;
        Some(if row == zams_osdi::abi::GROUND {
            GROUND
        } else {
            Node(row as usize)
        })
    }
    pub(crate) fn diagnostic_row_name(&self, index: usize) -> String {
        if let Some(mut local) = index.checked_sub(self.core.init.len()) {
            for (instance, layout) in self.core.layouts.iter().enumerate() {
                let names = layout.local_names();
                if let Some(name) = names.get(local) {
                    return format!("osdi[{instance}].{name}");
                }
                local -= names.len();
            }
            return format!("storage[{index}]");
        }
        if let Some((name, _)) = self.core.branches.iter().find(|(_, n)| n.0 == index) {
            return format!("i({name})");
        }
        self.core
            .names
            .iter()
            .find(|(_, n)| n.0 == index)
            .map(|(name, _)| name.as_str())
            .map(str::to_owned)
            .or_else(|| {
                self.osdi_node_name(index)
                    .map(|name| format!("{name}[{index}]"))
            })
            .unwrap_or_else(|| format!("row[{index}]"))
    }
    pub fn osdi_node_name(&self, index: usize) -> Option<&str> {
        self.core.layouts.iter().find_map(|l| l.node_name(index))
    }
    pub fn is_osdi_flow_unknown(&self, index: usize) -> bool {
        self.core.layouts.iter().any(|l| l.has_flow_row(index))
    }
    pub fn node(&self, name: &str) -> Option<Node> {
        if name == "0" || name.eq_ignore_ascii_case("gnd") {
            Some(GROUND)
        } else {
            self.core.names.get(&name.to_ascii_lowercase()).copied()
        }
    }
    /// Resolve a probe as a hierarchy path, then as a literal top-level identifier.
    pub fn probe_node(&self, name: &str) -> Option<Node> {
        resolve_probe(&self.core.names, name)
    }
    /// Bound only the extrapolation used to seed Newton. Scale the direction
    /// uniformly so a large common update cannot distort a junction voltage.
    pub(crate) fn extrapolate(&self, base: &[f64], prior: &[f64], mut ratio: f64) -> Vec<f64> {
        const JUNCTION_STEP: f64 = 0.2; // V
        let change = |i: usize| base[i] - prior[i];
        for layout in self.core.layouts.iter() {
            let dv = layout.voltage_excursion(change, &self.core.thermal);
            if ratio * dv > JUNCTION_STEP {
                ratio = JUNCTION_STEP / dv;
            }
        }
        for &i in &self.core.temperature_rows {
            let dt = change(i).abs();
            if ratio * dt > THERMAL_TRUST_RADIUS {
                ratio = THERMAL_TRUST_RADIUS / dt;
            }
        }
        base.iter()
            .zip(prior)
            .map(|(a, b)| a + ratio * (a - b))
            .collect()
    }

    pub(crate) fn state_atol(&self, row: usize, electrical: f64) -> f64 {
        if self.core.thermal[row] {
            THERMAL_X_ATOL
        } else {
            electrical
        }
    }
    // Storage Jacobian columns may differentiate flux with respect to a
    // branch current (including mutual inductance), not a node voltage.
    pub(crate) fn storage_state_atol(&self, column: usize, vntol: f64) -> f64 {
        if self.source_branch(column) {
            self.current_tolerance()
        } else {
            self.state_atol(column, vntol)
        }
    }
    fn residual_atol(&self, row: usize, electrical: f64) -> f64 {
        if self.core.thermal[row] {
            THERMAL_F_ATOL
        } else {
            electrical
        }
    }
    pub(crate) fn flow_atol(&self, row: usize) -> f64 {
        self.residual_atol(row, self.current_tolerance())
    }
    /// Built-in charge scales with its actual magnitude. Flux and native
    /// electrical models retain their SPICE reference. All storage slots
    /// past the assembled rows are local to native instances.
    pub(crate) fn relative_storage_tolerance(&self, row: usize, magnitude: f64, rtol: f64) -> f64 {
        let native = self.core.native_storage.get(row).copied().unwrap_or(true);
        if (native || self.source_branch(row)) && !self.core.thermal[row] {
            rtol * magnitude.max(SPICE_STORAGE_REFERENCE)
        } else {
            rtol * magnitude
        }
    }
    pub(crate) fn current_tolerance(&self) -> f64 {
        self.core.tolerances[1]
    }
    pub fn branch(&self, name: &str) -> Option<Node> {
        self.core.branches.get(&name.to_ascii_lowercase()).copied()
    }
    /// Raw MNA residual and charge Jacobians at an unlimited bias point.
    pub fn jacobians(&self, t: f64, x: &[f64]) -> Result<(Matrix, Matrix)> {
        self.bias_jacobians(t, x, Analysis::Dc)
    }

    /// Small-signal Jacobians with native models evaluated in OSDI AC mode.
    pub fn ac_jacobians(&self, t: f64, x: &[f64]) -> Result<(Matrix, Matrix)> {
        self.bias_jacobians(t, x, Analysis::Ac)
    }

    /// Unlimited flow and charge Jacobians with transient device laws.
    pub fn transient_jacobians(&self, t: f64, x: &[f64]) -> Result<(Matrix, Matrix)> {
        self.bias_jacobians(t, x, Analysis::Tran)
    }

    // Restamp the same unlimited post-jump equations used by jump_with_charge.
    // The target charge only enters the RHS, so zero is sufficient for P.
    pub(crate) fn jump_linearization(&self, t: f64, x: &[f64]) -> Result<(Matrix, Vec<usize>)> {
        let mut w = self.workspace.lock().unwrap();
        w.mode = EvalMode::SAMPLE;
        w.stamp(self, t, x, Equation::Jump(&vec![0.; x.len()], &[]));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        Ok((
            w.projection.matrix.clone(),
            w.projection.differential.clone(),
        ))
    }

    pub(crate) fn projects_floating_kcl(&self) -> bool {
        !self.traits().nonlinear() && !self.core.groups.is_empty()
    }

    // Every internal capacitor contributes equal and opposite currents.
    // Enforce that identity before summing KCL: even an exact sum of the
    // rounded terminal histories can leave a spurious common-mode current.
    // External injections survive once, without a trapezoidal weight.
    pub(crate) fn project_floating_history(&self, history: &mut [f64], current: &[f64]) {
        if self.projects_floating_kcl() {
            for group in &self.core.groups {
                history[group[0]] = if current.is_empty() {
                    0.
                } else {
                    summed_kcl(group, current, &[])
                };
            }
        }
    }

    pub(crate) fn floating_charge_groups(&self) -> &[Vec<usize>] {
        &self.core.groups
    }

    pub(crate) fn charge_connections(&self) -> &[(Node, Node)] {
        &self.core.caps
    }

    fn bias_jacobians(&self, t: f64, x: &[f64], analysis: Analysis) -> Result<(Matrix, Matrix)> {
        if x.len() != self.core.init.len() {
            return Err(error("invalid bias dimension"));
        }
        let mut w = self.workspace.lock().unwrap();
        // A static stamp omits the reactive Jacobian. Sample the dynamic
        // charge law at the same bias and history before forming the DC stamp.
        let dynamic_charge = if analysis == Analysis::Dc {
            if let Some(native) = &mut w.native {
                let history = native.snapshots();
                let result = native.eval(t, x, EvalMode::SAMPLE, self.core.gmin, true);
                native.restore(&history)?;
                result?;
                Some(self.total_capacitance(t, x, Some(native), EvalMode::SAMPLE))
            } else {
                None
            }
        } else {
            None
        };
        w.mode = EvalMode {
            analysis,
            ..EvalMode::SAMPLE
        };
        w.stamp(self, t, x, Equation::Dc(DcTerms::CLEAN));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        let charge_mode = if analysis == Analysis::Ac {
            w.mode
        } else {
            EvalMode::SAMPLE
        };
        Ok((
            w.matrix.clone(),
            dynamic_charge
                .unwrap_or_else(|| self.total_capacitance(t, x, w.native.as_ref(), charge_mode)),
        ))
    }
    pub fn newton_timing(&self) -> NewtonTiming {
        let w = self.workspace.lock().unwrap();
        let mut timing = w.timing.clone();
        if let Some(native) = &w.native {
            native.record_timing(&mut timing);
        }
        timing
    }
    pub(crate) fn configure_tral(&mut self, config: Option<TralConfig>) {
        if !self.core.traits.osdi {
            return;
        }
        // Independent simulators may share a builder's circuit. Only clones
        // within one simulation should share its trial scratch and counters.
        if Arc::strong_count(&self.workspace) > 1 {
            self.workspace = self.fresh_workspace();
        }
        self.tral = config;
        if let Some(n) = &mut self.workspace.lock().unwrap().native {
            n.tral_stats = Default::default();
        }
    }
    pub fn tral_stats(&self) -> TralStats {
        self.workspace
            .lock()
            .unwrap()
            .native
            .as_ref()
            .map_or_else(Default::default, |n| n.tral_stats)
    }
    pub(crate) fn begin_tral(&self, image: Option<&TralImage>, end: f64, sync: bool) {
        if let Some(config) = self.tral {
            if let Some(native) = &mut self.workspace.lock().unwrap().native {
                native.begin_trial(config, image, end, sync);
            }
        }
    }
    pub(crate) fn repair_tral_history(
        &self,
        history: &[crate::integrate::ChargeSample],
        t: f64,
        x: &Arc<[f64]>,
        q: &mut Arc<[f64]>,
    ) -> Result<Option<Vec<crate::integrate::ChargeSample>>> {
        if self.tral.is_none() {
            return Ok(None);
        }
        let mut w = self.workspace.lock().unwrap();
        let Some(n) = &mut w.native else {
            return Ok(None);
        };
        n.repair_history(history, t, x, q)
    }
    pub(crate) fn finish_tral(&self) -> Option<TralImage> {
        self.tral?;
        self.workspace
            .lock()
            .unwrap()
            .native
            .as_mut()?
            .finish_trial()
    }
    /// Set the maximum number of workers for native OSDI evaluation and sparse numeric LU.
    pub fn set_osdi_workers(&self, workers: usize) {
        let mut w = self.workspace.lock().unwrap();
        w.workers = workers.max(1);
        if let Some(native) = &mut w.native {
            native.set_workers(workers);
        }
    }
    pub(crate) fn truncation_size(&self) -> usize {
        self.core.init.len()
            + self
                .core
                .layouts
                .iter()
                .map(|l| l.local_names().len())
                .sum::<usize>()
    }
    pub(crate) fn truncation_charges(&self, t: f64, x: &[f64]) -> Result<Arc<[f64]>> {
        let mut w = self.workspace.lock().unwrap();
        let mut q = self.builtin_charge(t, x, w.workers)?;
        if let Some(n) = &mut w.native {
            n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, false)?;
            q.extend_from_slice(&n.local_charge);
        }
        Ok(q.into())
    }
    pub(crate) fn native_transaction(&self) -> Option<Arc<std::sync::Mutex<()>>> {
        (self.stateful() || self.tral.is_some()).then(|| self.transaction.clone())
    }
    pub(crate) fn native_snapshot(&self) -> Option<crate::integrate::NativeImage> {
        self.stateful().then(|| {
            self.workspace
                .lock()
                .unwrap()
                .native
                .as_ref()
                .unwrap()
                .pool
                .lock()
                .unwrap()
                .native_snapshot()
        })
    }
    pub(crate) fn native_restore(
        &self,
        image: &Option<crate::integrate::NativeImage>,
    ) -> Result<()> {
        if let Some(image) = image {
            self.workspace
                .lock()
                .unwrap()
                .native
                .as_mut()
                .ok_or_else(|| error("OSDI snapshot has no matching circuit"))?
                .restore(image)?;
        }
        Ok(())
    }
    // These devices have limiter state, but their unlimited transient
    // laws are independent of both time and the Newton trajectory.
    pub(crate) fn limiter_only(&self) -> bool {
        self.core.limiter_only
    }
    pub(crate) fn stateful(&self) -> bool {
        self.core.stateful
    }
    pub(crate) fn initial_dc(
        &self,
        guess: &[f64],
        cold_init: bool,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        self.dc_op_with_terms(
            0.,
            guess,
            backend,
            DcTerms {
                cold_init,
                clamp_ic: !self.core.ic_nodes.is_empty(),
                waveform_bias: true,
                ..DcTerms::CLEAN
            },
        )
    }
    pub fn initial(&self) -> Vec<f64> {
        self.core.init.clone()
    }
    /// Close an ideal contact. The two KCL equations become supernode KCL
    /// plus equipotentiality. Capture both terminal charges before merging rows.
    pub fn close_contact_at_jump(
        &mut self,
        t: f64,
        a: Node,
        b: Node,
        old: &[f64],
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        if old.len() != self.core.init.len() {
            return Err(error("invalid contact state"));
        }
        let seed = JumpSeed {
            x_minus: old.into(),
            q_minus: self.charges_at(t, old)?.into(),
        };
        self.close_contact_from(t, a, b, &seed, backend)
    }
    /// Apply an ideal closure using left-limit charges captured by the integrator.
    pub fn close_contact_from(
        &mut self,
        t: f64,
        a: Node,
        b: Node,
        seed: &JumpSeed,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        let old = &seed.x_minus;
        let rep = |n: Node| self.core.representative(n);
        let (mut keep, mut tie) = (rep(a), rep(b));
        if tie == GROUND {
            std::mem::swap(&mut keep, &mut tie)
        }
        let dim = self.core.q.lin.dim();
        if old.len() != dim
            || seed.q_minus.len() != dim
            || [keep, tie].iter().any(|n| *n != GROUND && n.0 >= dim)
        {
            return Err(error("invalid contact or jump state"));
        }
        if keep == tie {
            return self.jump_with_charge(t, old, &seed.q_minus, backend);
        }
        self.check_norton_shorts(Some((keep, tie)))?;
        let mut charge = seed.q_minus.to_vec();
        let old_tie = charge[tie.0];
        inject(&mut charge, keep, old_tie);
        charge[tie.0] = 0.;
        let mut next = self.clone();
        next.topology = Arc::new(());
        let core = Arc::make_mut(&mut next.core);
        core.checkpoint_key.take();
        core.dc_blocks.take();
        core.native_stamps.take();
        core.shorts.push((keep, tie));
        let tied_atol = core.q.atol[tie.0];
        inject(&mut core.q.atol, keep, tied_atol);
        core.q.atol[tie.0] = 0.;
        merge_row(&mut core.q.lin, keep, tie);
        merge_row(&mut core.q.pat, keep, tie);
        if keep != GROUND {
            core.storage_rows[keep.0] |= core.storage_rows[tie.0];
            core.native_storage[keep.0] |= core.native_storage[tie.0];
            core.q.kind[keep.0] = if [keep, tie]
                .iter()
                .any(|n| core.q.kind[n.0] == StorageKind::Device)
            {
                StorageKind::Device
            } else {
                StorageKind::Linear
            };
            core.q.shared_caps[keep.0] &= core.q.shared_caps[tie.0];
            core.q.diffusion_rows[keep.0] |= core.q.diffusion_rows[tie.0];
        }
        core.storage_rows[tie.0] = false;
        let mut graph = core.caps.clone();
        graph.extend_from_slice(&core.shorts);
        core.groups = floating_caps(dim, &graph)
            .into_iter()
            .filter_map(|mut group| {
                group.retain(|&i| !core.q.pat.row(i).is_empty());
                if group.is_empty() {
                    None
                } else {
                    Some(group)
                }
            })
            .collect();
        let pool = next
            .workspace
            .lock()
            .unwrap()
            .native
            .as_ref()
            .map(|n| n.pool.clone());
        next.workspace = Arc::new(std::sync::Mutex::new(Workspace::new(
            core,
            &next.switches,
            &next.drivers,
            pool,
        )));
        let x = next.jump_with_charge(t, old, &charge, backend)?;
        *self = next;
        Ok(x)
    }
    pub(crate) fn norton_ports(&self) -> &[NortonPort] {
        &self.core.norton_ports
    }
    pub fn driver(&self, i: usize) -> &SsL2e {
        &self.drivers[i]
    }
    pub fn driver_mut(&mut self, i: usize) -> &mut SsL2e {
        self.drivers.get_mut(i)
    }
    pub(super) fn switch_noise(&self, index: usize, s: &Switch) -> (Node, Node, f64) {
        let thermal = |r| crate::device::thermal_noise(self.core.temperature, r);
        if let Some(&row) = self.core.switch_branches.get(&index) {
            // The ON equation has voltage units, the OFF equation current units.
            (
                row,
                GROUND,
                if s.on {
                    thermal(1.) * s.branch_ron()
                } else {
                    thermal(s.roff)
                },
            )
        } else {
            (s.p, s.n, thermal(s.resistance()))
        }
    }

    pub fn switch_mut(&mut self, i: usize) -> &mut Switch {
        &mut Arc::make_mut(&mut self.switches)[i]
    }
    pub(crate) fn clamped_switch_currents(&self) -> impl Iterator<Item = Node> + '_ {
        self.core.switch_branches.iter().filter_map(|(&i, &row)| {
            let sw = &self.switches[i];
            (sw.on
                && sw.ron <= Switch::MIN_BRANCH_RON
                && [sw.p, sw.n]
                    .iter()
                    .any(|&n| n != GROUND && self.has_charge_storage(n.0)))
            .then_some(row)
        })
    }
    pub fn charges(&self, x: &[f64]) -> Result<Vec<f64>> {
        self.charges_at(0., x)
    }
    pub fn traits(&self) -> Traits {
        self.core.traits
    }
    pub fn charges_at(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        let mut w = self.workspace.lock().unwrap();
        let mut q = self.builtin_charge(t, x, w.workers)?;
        if let Some(n) = &mut w.native {
            n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, false)?;
            for (a, b) in q.iter_mut().zip(&n.q) {
                *a += b;
            }
        }
        finite_sample(q)
    }
    pub(crate) fn sample_endpoint(
        &self,
        t: f64,
        x: &[f64],
        report: StageReport,
        storage: bool,
    ) -> Result<EndpointSample> {
        let mut w = self.workspace.lock().unwrap();
        let (mut charge, checked_flow) = match report.balance.filter(|b| b.time == t) {
            Some(b) => (b.builtin_charge, Some((b.generation, b.flow, b.bound_step))),
            None => (self.builtin_charge(t, x, w.workers)?, None),
        };
        let (flow, bound_step, truncation, native) = if let Some(n) = &mut w.native {
            let verified = checked_flow.as_ref().and_then(|b| b.0);
            let (current, image) =
                n.sample_endpoint(t, x, self.core.gmin, verified, self.stateful())?;
            let truncation =
                storage.then(|| charge.iter().chain(&n.local_charge).copied().collect());
            for (a, b) in charge.iter_mut().zip(&n.q) {
                *a += b;
            }
            // A later stage or a restore can replace the native residual.
            let (flow, bound) = match checked_flow {
                Some((_, flow, bound)) if current => (flow, bound),
                _ => {
                    let (flow, _, bound) =
                        self.physical_flow(t, x, DcTerms::CLEAN, true, Some(n), None);
                    (flow, bound)
                }
            };
            (finite_sample(flow)?, bound, truncation, image)
        } else {
            drop(w);
            let (flow, bound) = self.flow_with_bound(t, x)?;
            (flow, bound, storage.then(|| Arc::from(&charge[..])), None)
        };
        Ok(EndpointSample {
            native,
            charge: finite_sample(charge)?,
            flow,
            bound_step,
            truncation,
        })
    }
    fn builtin_charge(&self, t: f64, x: &[f64], workers: usize) -> Result<Vec<f64>> {
        let mut q = vec![0.; self.core.q.lin.dim()];
        self.core.q.lin.product_into(x, &mut q, workers)?;
        if self.core.traits.nl_charge {
            let mut stamp = LocalStamp::default();
            let mut local = Vec::new();
            for dev in &self.core.devices {
                if !dev.0.has_nonlinear_charge() {
                    continue;
                }
                evaluate(&*dev.0, t, x, EvalMode::SAMPLE, &mut local, &mut stamp);
                for (&i, &v) in dev.0.nodes().iter().zip(&stamp.q) {
                    inject(&mut q, self.core.representative(i), v);
                }
            }
        }
        Ok(q)
    }
    pub(crate) fn absolute_charge_tolerance(&self, i: usize) -> f64 {
        self.core.q.atol.get(i).copied().unwrap_or(0.) + self.thermal_charge_atol(i)
    }
    pub(crate) fn device_storage(&self, i: usize) -> bool {
        self.core.q.kind[i] == StorageKind::Device || self.core.native_storage[i]
    }
    // Scalar integrator states can have arbitrary units. Their explicit
    // charge allowance already includes the scale from state to output.
    pub(crate) fn integrator_storage(&self, i: usize) -> bool {
        self.core.q.kind.get(i) == Some(&StorageKind::Integrator)
            && !self.core.native_storage[i]
            && !self.source_branch(i)
    }
    pub(crate) fn thermal_charge_atol(&self, i: usize) -> f64 {
        if self.core.thermal[i] {
            THERMAL_Q_ATOL
        } else {
            0.
        }
    }
    pub(crate) fn source_branch(&self, i: usize) -> bool {
        self.core.current_rows[i]
    }
    pub(crate) fn differential(&self, i: usize) -> bool {
        !self.core.q.pat.row(i).is_empty()
    }
    // A capacitor returned through a grounded ammeter still has only one
    // moving plate. Only a changing second voltage can feed through into Q.
    pub(crate) fn coupled_charge(&self, i: usize, first: &[f64], last: &[f64]) -> bool {
        self.core
            .q
            .pat
            .row(i)
            .iter()
            .any(|&(j, _)| j != i && first[j] != last[j])
    }

    // Overshoot relative to the distance from the start to the knee.
    // The largest overshoot corresponds to the first knot on the chord.
    // Ignore roundoff at the start so a landed knot cannot retrigger.
    pub(crate) fn charge_overshoot(&self, first: &[f64], last: &[f64]) -> Option<f64> {
        self.core
            .q
            .corners
            .iter()
            .filter_map(|&(p, n, knee)| {
                let v0 = voltage(first, p) - voltage(first, n);
                let v1 = voltage(last, p) - voltage(last, n);
                let eps = 32. * f64::EPSILON * knee.abs().max(v0.abs()).max(v1.abs());
                if (v0 - knee).abs() <= eps {
                    None
                } else if (v1 - knee).abs() <= eps {
                    Some(0.)
                } else {
                    let excess = (v1 - knee) / (knee - v0);
                    (excess > 0.).then_some(excess)
                }
            })
            .max_by(f64::total_cmp)
    }
    pub(crate) fn diffusion_row(&self, i: usize) -> bool {
        self.core.q.diffusion_rows[i]
    }
    pub(crate) fn history_storage_row(&self, i: usize) -> bool {
        self.has_charge_storage(i) && !self.core.q.shared_caps.get(i).copied().unwrap_or(false)
    }
    // The diagonal sums incident linear capacitances. Flux and native rows
    // have their own scales, even if a linear capacitor shares a terminal.
    pub(crate) fn linear_capacitance(&self, i: usize) -> Option<f64> {
        if i >= self.core.q.lin.dim() || self.source_branch(i) || self.core.native_storage[i] {
            return None;
        }
        let cap = self.core.q.lin.get(i, i);
        (cap != 0.).then_some(cap)
    }
    pub(crate) fn linear_capacitors(&self) -> &[(Node, Node, f64)] {
        &self.core.capacitors
    }
    pub(crate) fn has_nonlinear_devices_and_caps(&self) -> bool {
        self.traits().nl_static && !self.core.devices.is_empty() && !self.core.capacitors.is_empty()
    }
    pub(crate) fn has_diodes_and_storage(&self) -> bool {
        !self.core.diodes.is_empty() && self.core.storage_rows.contains(&true)
    }

    pub(crate) fn has_charge_storage(&self, i: usize) -> bool {
        self.core.storage_rows[i]
    }
    pub(crate) fn capacitance(&self, t: f64, x: &[f64]) -> Result<Matrix> {
        if self.traits().osdi {
            let mut w = self.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, true)?;
            return Ok(self.total_capacitance(t, x, Some(n), EvalMode::SAMPLE));
        }
        Ok(self.total_capacitance(t, x, None, EvalMode::SAMPLE))
    }
    fn total_capacitance(
        &self,
        t: f64,
        x: &[f64],
        native: Option<&Native>,
        mode: EvalMode,
    ) -> Matrix {
        if self.core.devices.is_empty() {
            if let Some(n) = native {
                return n.capacitance();
            }
        }
        let mut c = self.core.q.lin.clone();
        if let Some(n) = native {
            for i in 0..x.len() {
                for &(j, v) in n.jq.row(i) {
                    c.add(i, j, v);
                }
            }
        }
        let mut local = Vec::new();
        let mut stamp = LocalStamp::default();
        for dev in &self.core.devices {
            if !dev.0.has_nonlinear_charge() {
                continue;
            }
            evaluate(&*dev.0, t, x, mode, &mut local, &mut stamp);
            let nodes = dev.0.nodes();
            for (&i, row) in nodes.iter().zip(stamp.jq.chunks_exact(nodes.len())) {
                for (&j, &v) in nodes.iter().zip(row) {
                    self::stamp(&mut c, self.core.representative(i), j, v);
                }
            }
        }
        c
    }
    pub(crate) fn is_corner(&self, t: f64) -> bool {
        self.source_corner(t)
            || self.line_history.iter().any(|h| h.corner(t))
            || self.next_segmented_break(t.next_down()) == Some(t)
    }
    fn source_corner(&self, t: f64) -> bool {
        self.fixed_source_corner(t) || self.transitions.iter().any(|tr| tr.is_corner(t))
    }
    fn next_pulse_break(&self, t: f64) -> Option<f64> {
        if !self.core.has_pulse {
            return None;
        }
        self.core
            .sources
            .iter()
            .filter_map(|(_, _, s)| match s {
                Source::Pulse(pulse) => pulse.next_break(t),
                _ => None,
            })
            .min_by(f64::total_cmp)
    }
    pub(crate) fn fixed_corner(&self, t: f64) -> bool {
        self.fixed_source_corner(t)
            || self.line_history.iter().any(|h| h.corner(t))
            || self.next_segmented_break(t.next_down()) == Some(t)
    }
    fn fixed_source_corner(&self, t: f64) -> bool {
        self.core
            .breaks
            .binary_search_by(|b| b.total_cmp(&t))
            .is_ok()
            || self.next_pulse_break(t.next_down()) == Some(t)
            || self.drivers.is_corner(t)
            || self
                .norton_drives
                .iter()
                .any(|r| r.next_break(t.next_down()) == Some(t))
    }
    fn analytic_sources(&self) -> impl Iterator<Item = &crate::AnalyticWaveform> {
        self.core
            .sources
            .iter()
            .filter_map(|(_, _, source)| match source {
                Source::Analytic(wave) => Some(wave),
                _ => None,
            })
    }
    // Change only the AC swing on a private replay. Keep pulse edges and
    // sinusoidal bias, frequency and phase identical to the target strobe.
    pub(crate) fn scale_drive(&mut self, gain: f64) -> bool {
        let mut changed = false;
        for (_, _, src) in &mut Arc::make_mut(&mut self.core).sources {
            match src {
                Source::Pulse(p) if p.hi != p.lo => {
                    p.hi = p.lo + (p.hi - p.lo) * gain;
                    changed = true;
                }
                Source::Analytic(w) => changed |= w.scale_drive(gain),
                _ => (),
            }
        }
        changed
    }

    pub(crate) fn autonomous_after(&self, start: f64) -> bool {
        !self.traits().smooth_src
            && self.core.sources.iter().all(|(_, _, src)| match src {
                Source::Dc(_) => true,
                Source::Pulse(p) => p.lo == p.hi,
                // A completed startup pulse may leave a constant bias.
                Source::Pwl(points) => points
                    .iter()
                    .filter(|(t, _)| *t > start)
                    .all(|(_, v)| *v == src.value(start)),
                Source::Analytic(_) => false,
            })
    }

    // A bank of phase-shifted pulses can begin inside the active part of
    // the preceding cycle, which SPICE omits prior to the first rising edge.
    pub(crate) fn needs_pulse_startup(&self) -> bool {
        self.core.has_pulse
            && self.core.sources.iter().all(|(_, _, s)| match s {
                Source::Dc(_) => true,
                Source::Pulse(p) => p.delay < p.period,
                _ => false,
            })
            && self.core.sources.iter().any(|(_, _, s)| {
                matches!(s, Source::Pulse(p) if p.lo != p.hi && p.periodic_start() > 0.)
            })
    }

    pub(crate) fn check_periodic_forcing(&self, start: f64, period: f64) -> Result<()> {
        if !self.forcing_repeats(start, period) {
            return Err(error(
                "prescribed forcing does not repeat at the requested period",
            ));
        }
        Ok(())
    }

    fn forcing_repeats(&self, start: f64, period: f64) -> bool {
        let independent = self.core.sources.iter().all(|(_, _, s)| match s {
            Source::Dc(_) => true,
            Source::Analytic(w) => w.repeats(start, period),
            Source::Pulse(p) => {
                p.lo == p.hi || start >= p.periodic_start() && whole_cycles(period / p.period)
            }
            Source::Pwl(points) => {
                let value = s.value(start);
                points
                    .iter()
                    .filter(|(t, _)| *t > start)
                    .all(|(_, v)| *v == value)
            }
        });
        let devices = self.core.devices.iter().all(|d| {
            let (tones, complete) = d.0.forcing_tones();
            complete && tones.iter().all(|hz| whole_cycles(hz * period))
        });
        // Smooth callback sources expose values and slopes, but no symbolic
        // waveform. Compare both across the requested strobe at several phases.
        independent
            && devices
            && self.core.smooth.iter().all(|s| {
                let mut scale = [0_f64; 2];
                let mut mismatch = [0_f64; 2];
                for i in 0..32 {
                    let t = start + period * (i as f64 / 32.);
                    let (a, da) = (s.2)(t);
                    let (b, db) = (s.2)(t + period);
                    for (j, (x, y)) in [(a, b), (da, db)].into_iter().enumerate() {
                        if !x.is_finite() || !y.is_finite() {
                            return false;
                        }
                        scale[j] = scale[j].max(x.abs()).max(y.abs());
                        mismatch[j] = mismatch[j].max((x - y).abs());
                    }
                }
                (0..2).all(|j| mismatch[j] <= 1e-10 * scale[j])
            })
    }

    pub(crate) fn has_inductors(&self) -> bool {
        !self.core.inductors.is_empty()
    }

    pub(crate) fn inductive_parameter(&self, name: &str) -> bool {
        self.core.sens_devices.iter().any(|(key, device)| {
            matches!(
                device,
                sens::Device::Inductor(_) | sens::Device::Mutual { .. }
            ) && key.eq_ignore_ascii_case(name)
        })
    }

    pub(crate) fn inductor_branches(&self) -> impl Iterator<Item = Node> + '_ {
        self.core.inductors.iter().map(|&(_, _, branch, _)| branch)
    }

    pub(crate) fn supports_adjoint(&self) -> bool {
        self.core.devices.iter().all(|d| d.0.supports_adjoint())
    }

    pub(crate) fn has_opaque_time_law(&self) -> bool {
        self.core.devices.iter().any(|d| !d.0.soa_time_resolved()) || !self.core.smooth.is_empty()
    }

    fn device_tone_frequency(&self) -> f64 {
        self.core
            .devices
            .iter()
            .flat_map(|d| d.0.forcing_tones().0)
            .copied()
            .fold(0., f64::max)
    }
    /// Highest known source frequency used to resolve the time mesh, in Hz.
    pub fn max_source_frequency(&self) -> f64 {
        self.analytic_sources()
            .map(crate::AnalyticWaveform::max_frequency)
            .fold(self.device_tone_frequency(), f64::max)
    }
    // A slope change across stored charge can change the ideal source's
    // branch current instantaneously, even though its voltage is continuous.
    pub(crate) fn capacitive_source_corner(&self, t: f64) -> bool {
        (t == 0. || self.fixed_source_corner(t))
            && self.core.kvl.iter().any(|kvl| {
                let Some(index) = kvl.source else {
                    return false;
                };
                let (_, _, p, n, _) = self.core.linear_branches[kvl.voltage_term];
                if ![p, n]
                    .iter()
                    .any(|&node| node != GROUND && self.differential(node.0))
                {
                    return false;
                }
                let source = &self.core.sources[index].2;
                let incoming = if t == 0. {
                    0.
                } else {
                    source.slope(t.next_down())
                };
                source.slope(t) != incoming
            })
    }

    // Only the outgoing segment matters for the first BE step. A distant
    // short edge or an unrelated device breakpoint must not set this scale.
    pub(crate) fn source_ramp_duration(&self, t: f64) -> Option<f64> {
        if self.core.q.pat.nnz() == 0 {
            return None;
        }
        let ramp = |points: &[(f64, f64)]| {
            let i = points.partition_point(|&(time, _)| time <= t);
            let &(end, to) = points.get(i)?;
            let &(start, from) = points.get(i.checked_sub(1)?)?;
            // A stop merged with a source corner can lie a few ulps
            // inside the ramp. Bound a restart by the remaining segment.
            (from != to && t - start <= 8. * f64::EPSILON * t).then_some(end - t)
        };
        self.core
            .sources
            .iter()
            .filter_map(|(_, _, source)| match source {
                Source::Pwl(points) => ramp(points),
                Source::Pulse(pulse) => ramp(&pulse.points(t)),
                _ => None,
            })
            .min_by(f64::total_cmp)
    }
    // Change in impressed current over a ramp step, including grounded
    // voltage sources driving through linear conductances. Do not include
    // the response of the storage nodes in the excitation scale.
    pub(crate) fn ramp_current_change(&self, t: f64, end: f64) -> Vec<f64> {
        let delta = |s: &Source| match s {
            Source::Pwl(_) | Source::Pulse(_) => s.value(end) - s.value(t),
            _ => 0.,
        };
        let mut drive = vec![0.; self.core.g.dim()];
        for kvl in &self.core.kvl {
            let Some(index) = kvl.source else { continue };
            let (_, _, p, n, _) = self.core.linear_branches[kvl.voltage_term];
            let dv = delta(&self.core.sources[index].2);
            if n == GROUND {
                inject(&mut drive, p, dv);
            } else if p == GROUND {
                inject(&mut drive, n, -dv);
            }
        }
        let mut change = self.core.g.product(&drive);
        for &(p, n, ref source) in &self.core.sources {
            if p != GROUND && self.source_branch(p.0) {
                continue;
            }
            let di = delta(source);
            inject(&mut change, p, -di);
            inject(&mut change, n, di);
        }
        change
    }

    /// Shortest positive interval between corners on a piecewise-linear source.
    pub fn min_source_interval(&self) -> f64 {
        self.core
            .sources
            .iter()
            .map(|(_, _, source)| match source {
                Source::Pwl(points) => points
                    .windows(2)
                    .map(|w| w[1].0 - w[0].0)
                    .fold(f64::INFINITY, f64::min),
                Source::Pulse(p) => [p.rise, p.width, p.fall, p.period - p.active_duration()]
                    .into_iter()
                    .filter(|width| *width > 0.)
                    .fold(f64::INFINITY, f64::min),
                _ => f64::INFINITY,
            })
            .fold(f64::INFINITY, f64::min)
    }
    pub(crate) fn reset_channels(&mut self, dc: bool, prepare_band: bool) -> Result<()> {
        if self.channels.is_empty() {
            return Ok(());
        }
        for channel in Arc::make_mut(&mut self.channels) {
            channel.reset(dc);
        }
        if prepare_band && self.channels.iter().any(|c| c.fit_band_hz().is_some()) {
            // Engineering bandwidth of a linear ramp (0.35 / rise time).
            // Ignore constant PWL intervals, including short plateaus.
            let mut hz = self
                .core
                .devices
                .iter()
                .map(|d| {
                    d.0.forcing_tones().0.iter().copied().fold(0., f64::max)
                        * d.0.forcing_harmonic_order() as f64
                })
                .chain(self.transitions.iter().map(|tr| tr.bandwidth()))
                .fold(0., f64::max);
            let mut pulse_band = 0_f64;
            for (_, _, source) in &self.core.sources {
                let rate = match source {
                    Source::Pwl(points) => points
                        .windows(2)
                        .filter(|w| w[0].1 != w[1].1)
                        .map(|w| 0.35 / (w[1].0 - w[0].0))
                        .fold(0., f64::max),
                    Source::Pulse(p) if p.lo != p.hi => {
                        // Even a triangular pulse has a third harmonic. Keep it
                        // inside the verified band of the segmented line so it
                        // cannot coincide with the first Bragg reflection.
                        pulse_band = pulse_band.max(3. / p.period);
                        (0.35 / p.rise.min(p.fall)).max(p.period.recip())
                    }
                    Source::Analytic(w) => w.transient_bandwidth(),
                    _ => 0.,
                };
                hz = hz.max(rate);
            }
            for channel in Arc::make_mut(&mut self.channels) {
                channel.prepare_band(hz, pulse_band)?;
            }
        }
        self.refresh_line_bound();
        Ok(())
    }
    pub(crate) fn source_extrema(&self, start: f64, end: f64) -> impl Iterator<Item = f64> + '_ {
        self.analytic_sources()
            .filter_map(move |w| w.sin_extremum(start, end))
    }

    pub(crate) fn max_source_step(&self) -> f64 {
        self.analytic_sources()
            .map(crate::AnalyticWaveform::max_step)
            .fold((20. * self.device_tone_frequency()).recip(), f64::min)
    }

    pub(crate) fn exp_step_limit(&self, time: f64) -> f64 {
        let mut limit = f64::INFINITY;
        for &(delay, tau) in &self.core.exp_edges {
            if time < delay {
                continue;
            }
            // Resolve the first four time constants uniformly. Thereafter
            // grow h as the inverse square root of curvature, keeping the
            // leading interpolation error proportional to h² exp(-age).
            let age = (time - delay) / tau;
            let bound = if age <= 4. {
                tau / 20.
            } else if age < 38. {
                tau / 20. * (0.5 * (age - 4.)).exp()
            } else {
                // The sampled 1 - exp(-age) has rounded to unity.
                continue;
            };
            limit = limit.min(bound);
        }
        limit
    }

    fn next_source_break(&self, t: f64) -> Option<f64> {
        self.core
            .breaks
            .get(self.core.breaks.partition_point(|&v| v <= t))
            .copied()
            .into_iter()
            .chain(self.next_pulse_break(t))
            .min_by(f64::total_cmp)
    }

    // A dense output polynomial spanning the ballistic arrival would
    // interpolate its edge backwards, even with a causal delayed stamp.
    fn next_segmented_break(&self, t: f64) -> Option<f64> {
        self.channels
            .iter()
            .filter_map(|channel| channel.next_break(t))
            .min_by(f64::total_cmp)
    }

    // Independent pulse clocks can compute the same edge a few ulps
    // apart. Only group edges from distinct clocks, never a short pulse
    // or a scheduled driver, PWL knot or wave arrival.
    pub(crate) fn coincident_pulse_end(&self, corner: f64, latest: f64) -> f64 {
        if latest <= corner || self.next_pulse_break(corner).is_none_or(|t| t > latest) {
            return corner;
        }
        let start = corner.next_down();
        let mut end = corner;
        for (_, _, source) in &self.core.sources {
            let Source::Pulse(pulse) = source else {
                continue;
            };
            if let Some(edge) = pulse.next_break(start).filter(|&t| t <= latest) {
                if pulse.next_break(edge).is_some_and(|t| t <= latest) {
                    return corner;
                }
                end = end.max(edge);
            }
        }
        let knots = &self.core.breaks;
        if knots
            .get(knots.partition_point(|&v| v < corner))
            .is_some_and(|&t| t <= end)
            || self.next_event_break(start).is_some_and(|t| t <= end)
        {
            return corner;
        }
        end
    }

    // Only an isolated independent-source corner may move to the requested
    // endpoint. Driver events and waves in flight have exact arrival times.
    pub(crate) fn isolated_source_break(&self, corner: f64, limit: f64) -> bool {
        self.next_source_break(corner).is_none_or(|t| t > limit)
            && self
                .next_event_break(corner.next_down())
                .is_none_or(|t| t > limit)
    }

    pub fn next_break(&self, t: f64) -> Option<f64> {
        self.next_source_break(t)
            .into_iter()
            .chain(self.next_event_break(t))
            .min_by(f64::total_cmp)
    }

    fn next_event_break(&self, t: f64) -> Option<f64> {
        self.drivers
            .next_break(t)
            .into_iter()
            .chain(self.norton_drives.iter().filter_map(|r| r.next_break(t)))
            .chain(self.transitions.iter().filter_map(|tr| tr.next_break(t)))
            .chain(self.next_segmented_break(t))
            .chain(self.line_history.iter().filter_map(|h| h.next_break(t)))
            .min_by(f64::total_cmp)
    }
    pub fn flow(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        self.flow_with_bound(t, x).map(|(f, _)| f)
    }
    pub(crate) fn flow_with_bound(&self, t: f64, x: &[f64]) -> Result<(Vec<f64>, f64)> {
        if self.traits().osdi || !self.core.devices.is_empty() {
            let (flow, _, bound) = self.terminal_balance(t, x, DcTerms::CLEAN, true)?;
            return Ok((finite_sample(flow)?, bound));
        }
        let mut w = self.workspace.lock().unwrap();
        w.mode = EvalMode::SAMPLE;
        w.stamp(self, t, x, Equation::Transient(0., &[]));
        let mut flow = vec![0.; w.matrix.dim()];
        w.matrix.product_into(x, &mut flow, w.workers)?;
        for (v, b) in flow.iter_mut().zip(&w.rhs) {
            *v -= b;
        }
        Ok((finite_sample(flow)?, self.core.line_bound))
    }
    /// Prove stationarity, or bound a scalar passive RC trajectory by its
    /// initial voltage and its unique DC solution. A general coupled network
    /// can overshoot its DC operating point, so that bound does not apply.
    pub(crate) fn clear_at_constant_input(
        &self,
        t: f64,
        x: &[f64],
        guards: &[crate::SsE2l],
        norton_clear: impl Fn(&[f64], bool) -> bool,
    ) -> bool {
        if !self.traits().can_prove_clear() {
            return false;
        }
        let mut w = self.workspace.lock().unwrap();
        w.mode = EvalMode::SAMPLE;
        w.stamp(self, t, x, Equation::Transient(0., &[]));
        if (0..x.len())
            .all(|i| w.matrix.row(i).iter().map(|&(j, g)| g * x[j]).sum::<f64>() == w.rhs[i])
        {
            return norton_clear(x, true);
        }
        if x.len() != 1 || self.traits().nl_static || !self.switches.is_empty() {
            return false;
        }
        let capacitance = self.core.q.lin.get(0, 0);
        let conductance = w.matrix.get(0, 0);
        if !(capacitance > 0. && conductance > 0.) {
            return false;
        }
        let dc = w.rhs[0] / conductance;
        dc.is_finite()
            && norton_clear(x, false)
            && norton_clear(&[dc], false)
            && guards.iter().all(|guard| guard.clear_on_segment(x, &[dc]))
    }
    pub fn dc(&self, t: f64, backend: &Backend) -> Result<Vec<f64>> {
        self.dc_op_with_terms(
            t,
            &self.initial(),
            backend,
            DcTerms {
                cold_init: true,
                ..DcTerms::CLEAN
            },
        )
    }
    pub fn dc_stats(&self) -> DcStats {
        self.workspace.lock().unwrap().dc_stats
    }
    /// Solve the operating point at time zero, settling controlled switches.
    /// Reuse the circuit and the preceding solution to continue a source sweep
    /// through hysteresis. A bias override applies only to this solve.
    pub fn operating_point(
        &mut self,
        guess: Option<&[f64]>,
        bias: Option<(&str, f64)>,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        self.operating_point_at(0., guess, bias, backend)
    }

    /// Settle an operating point with independent waveforms evaluated at `t`.
    pub fn operating_point_at(
        &mut self,
        t: f64,
        guess: Option<&[f64]>,
        bias: Option<(&str, f64)>,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        let swept = bias
            .map(|(name, value)| self.sweep_source(name)?.swept(value))
            .transpose()?;
        let mut terms = DcTerms {
            swept,
            cold_init: guess.is_none(),
            ..DcTerms::CLEAN
        };
        let mut x = self.dc_op_with_terms(t, guess.unwrap_or(&self.core.init), backend, terms)?;
        if !self.switches.is_empty() {
            terms.cold_init = false;
            for _ in 0..32 {
                if !self.update_switches(&x) {
                    return Ok(x);
                }
                x = self.dc_op_with_terms(t, &x, backend, terms)?;
            }
            return Err(error("DC operating point switch state did not settle"));
        }
        Ok(x)
    }
    /// Successful sparse factorizations and fixed-pivot refactors across this
    /// workspace, including speculative work. Counts never affect solve decisions.
    pub fn sparse_calls(&self) -> (u64, u64) {
        self.workspace.lock().unwrap().lu_calls
    }
    /// True DC terminal residuals with independent sources at full strength.
    pub fn dc_residual(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        if x.len() != self.core.init.len() || !t.is_finite() || !x.iter().all(|v| v.is_finite()) {
            return Err(error("invalid DC residual evaluation point"));
        }
        finite_sample(self.terminal_balance(t, x, DcTerms::CLEAN, false)?.0)
    }
    fn terminal_balance(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        tran: bool,
    ) -> Result<(Vec<f64>, Vec<f64>, f64)> {
        if self.traits().osdi {
            let mut w = self.workspace.lock().unwrap();
            let native = w.native.as_mut().unwrap();
            native.eval(
                t,
                x,
                EvalMode {
                    analysis: Analysis::from_tran(tran),
                    ..EvalMode::SAMPLE
                },
                self.core.gmin,
                false,
            )?;
            Ok(self.physical_flow(t, x, terms, tran, Some(native), None))
        } else {
            Ok(self.physical_flow(t, x, terms, tran, None, None))
        }
    }

    // Unlimited DAE sample for a ledger stage. A device incident to multiple
    // selected rows is evaluated once, including compact-model internal nodes.
    pub(crate) fn defect_sample(
        &self,
        t: f64,
        x: &[f64],
        support: &[bool],
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let mut q = vec![0.; x.len()];
        for (i, qi) in q.iter_mut().enumerate().filter(|(i, _)| support[*i]) {
            *qi = self.core.q.lin.row(i).iter().map(|&(j, a)| a * x[j]).sum();
        }
        let (mut f, _, _) = self.physical_flow(
            t,
            x,
            DcTerms::CLEAN,
            true,
            None,
            Some(FlowRequest::Defect(support, &mut q)),
        );
        if let Some(native) = self.workspace.lock().unwrap().native.as_mut() {
            native.defect_sample(t, x, self.core.gmin, support, &mut f, &mut q)?;
        }
        Ok((finite_sample(f)?, finite_sample(q)?))
    }

    fn physical_flow(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        tran: bool,
        native: Option<&Native>,
        request: Option<FlowRequest<'_>>,
    ) -> (Vec<f64>, Vec<f64>, f64) {
        let mut bound = self
            .core
            .line_bound
            .min(native.map_or(f64::INFINITY, |d| d.bound_step));
        let n = x.len();
        let mut r = vec![0.; n];
        let mut scale = vec![0.; n];
        let (mask, mut charge, jump, linear) = match request {
            Some(FlowRequest::Defect(mask, q)) => (Some(mask), Some(q), None, x),
            Some(FlowRequest::QpAc(ac, q)) => (None, Some(q), None, ac),
            Some(FlowRequest::Jump(current)) => (None, None, Some(current), x),
            None => (None, None, None, x),
        };
        let selected = |row: Node| mask.is_none_or(|m| m.get(row.0) == Some(&true));
        let mut tails = InjectionTails::new(&self.core);
        let mut add = |row: Node, v: f64| {
            let i = self.core.representative(row);
            if !selected(i) {
                return;
            }
            tails.add(&mut r, i, v);
            inject(&mut scale, i, v.abs());
        };
        for &(p, n, c, d, g) in &self.core.linear_branches {
            let current = g * (voltage(linear, c) - voltage(linear, d));
            add(p, current);
            add(n, -current);
        }
        for port in &self.core.ports {
            for (rail, branch) in [port.dd, port.ss].into_iter().zip(port.currents) {
                let current = voltage(x, branch);
                add(rail, current);
                add(branch, current);
            }
        }
        for (i, (p, n, _)) in self.core.sources.iter().enumerate() {
            let v = terms.source_value(i, &self.core, t, tran);
            add(*p, -v);
            add(*n, v);
        }
        for tr in self.transitions.iter() {
            add(tr.branch, -terms.alpha * tr.value(t));
        }
        for SmoothCurrent(p, n, law) in &self.core.smooth {
            if mask.is_some()
                && !selected(self.residual_row(*p))
                && !selected(self.residual_row(*n))
            {
                continue;
            }
            let v = law(t).0 * terms.alpha;
            add(*p, v);
            add(*n, -v);
        }
        for (port, drive) in self.norton_ports().iter().zip(self.norton_drives.iter()) {
            let (g, j) = drive.at(t);
            let current = g * port.terminal_voltage(x) - terms.alpha * j;
            add(port.node, current);
            add(port.return_node, -current);
        }
        for (tap, hist) in self.tap_histories() {
            add(
                tap.y,
                -if tran {
                    hist.tap_value(t, tap.td)
                } else {
                    x[tap.a.0]
                },
            );
        }
        for (line, hist) in self.core.tlines.iter().zip(self.line_history.iter()) {
            let terms = if tran {
                line.wave_terms(false)
            } else {
                line.dc_terms()
            };
            for (row, col, g) in terms {
                add(row, g * voltage(x, col));
            }
            if tran {
                for (row, v) in line
                    .currents
                    .into_iter()
                    .zip(hist.incoming(t, line.spec.td))
                {
                    add(row, -v);
                }
            }
        }
        for channel in self.channels.iter() {
            channel.stamp(t, !tran, |law| {
                for ((&row, &bias), gains) in channel
                    .waves
                    .iter()
                    .zip(&law.bias)
                    .zip(law.gain.chunks_exact(channel.waves.len()))
                {
                    add(row, bias);
                    for (&col, &g) in channel.waves.iter().zip(gains) {
                        add(row, g * x[col.0]);
                    }
                }
            });
        }
        for (index, sw) in self.switches.iter().enumerate() {
            let dv = voltage(x, sw.p) - voltage(x, sw.n);
            let current = if let Some(&row) = self.core.switch_branches.get(&index) {
                let (g, d) = sw.branch_coefficients();
                add(row, g * dv);
                add(row, d * x[row.0]);
                x[row.0]
            } else {
                dv / sw.resistance()
            };
            add(sw.p, current);
            add(sw.n, -current);
        }
        let rail_currents = |d: &SsL2e| {
            let [gp, gn] = d.conductances(t);
            [
                gp * (terms.alpha * voltage(x, d.vdd) - voltage(x, d.pad)),
                gn * (terms.alpha * voltage(x, d.vss) - voltage(x, d.pad)),
            ]
        };
        for d in self.drivers.iter() {
            let [id, is] = rail_currents(d);
            add(d.pad, -(id + is));
            if d.coupling == Coupling::Pin4 {
                add(d.vdd, id);
                add(d.vss, is);
            }
        }
        for port in &self.core.ports {
            for &i in &port.drivers {
                let [id, is] = rail_currents(&self.drivers[i]);
                add(port.currents[0], -id);
                add(port.currents[1], -is);
            }
        }
        for d in &self.core.diodes {
            if mask.is_some() && ![d.p, d.n].iter().any(|&n| selected(self.residual_row(n))) {
                continue;
            }
            let v = voltage(x, d.p) - voltage(x, d.n);
            let (v0, i0, g) = d.tangent(v);
            let current = i0 + g * (v - v0);
            add(d.p, current);
            add(d.n, -current);
        }
        let mut local = Vec::new();
        let mut out = LocalStamp::default();
        for dev in &self.core.devices {
            if mask.is_some()
                && !dev
                    .0
                    .nodes()
                    .iter()
                    .any(|&n| selected(self.residual_row(n)))
            {
                continue;
            }
            let flags = evaluate(
                &*dev.0,
                t,
                x,
                EvalMode {
                    analysis: Analysis::from_tran(tran),
                    ..EvalMode::SAMPLE
                },
                &mut local,
                &mut out,
            );
            if let Some(q) = charge
                .as_deref_mut()
                .filter(|_| dev.0.has_nonlinear_charge())
            {
                for (&i, &v) in dev.0.nodes().iter().zip(&out.q) {
                    let row = self.residual_row(i);
                    if selected(row) {
                        inject(q, row, v);
                    }
                }
            }
            if let Some(h) = flags.bound_step.filter(|h| h.is_finite() && *h > 0.) {
                bound = bound.min(h);
            }
            for (&i, &v) in dev.0.nodes().iter().zip(&out.f) {
                add(i, v);
            }
        }
        if terms.g != 0. {
            for i in &self.core.gmin_nodes {
                add(*i, terms.g * x[i.0]);
            }
        }
        if let Some(native) = native {
            for (i, (&v, &magnitude)) in native.f.iter().zip(&native.current_scale).enumerate() {
                let row = self.core.representative(Node(i));
                tails.add(&mut r, row, v);
                inject(&mut scale, row, magnitude);
            }
        }
        if let Some(current) = jump {
            for (i, (s, &value)) in scale.iter_mut().zip(current).enumerate() {
                tails.add(&mut r, Node(i), -value);
                *s += value.abs();
            }
            tails.project(&mut r, &self.core.groups);
            for group in &self.core.groups {
                scale[group[0]] = group.iter().map(|&i| scale[i]).sum();
            }
        } else {
            tails.finish(&mut r);
        }
        for &(keep, tie) in &self.core.shorts {
            let target = voltage(x, self.core.representative(keep));
            r[tie.0] = voltage(x, tie) - target;
            scale[tie.0] = voltage(x, tie).abs().max(target.abs());
        }
        if terms.clamp_ic {
            for &i in &self.core.ic_nodes {
                r[i.0] = x[i.0] - self.core.init[i.0];
                scale[i.0] = self.core.init[i.0].abs();
            }
        }
        (r, scale, bound)
    }
    pub fn dc_op(&self, t: f64, guess: &[f64], backend: &Backend) -> Result<Vec<f64>> {
        self.dc_op_with_terms(t, guess, backend, DcTerms::CLEAN)
    }
    pub fn solve_consistent_ic_at_jump(
        &self,
        t: f64,
        old: &[f64],
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        if old.len() != self.core.init.len() {
            return Err(error("state dimension mismatch"));
        }
        self.jump_with_charge(t, old, &self.charges_at(t, old)?, backend)
    }
    /// Map an ideal contact closure onto the equivalent merged circuit before
    /// calling this method. Sum the pre-closure terminal charges on each merged net.
    pub fn jump_with_charge(
        &self,
        t: f64,
        guess: &[f64],
        charge: &[f64],
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        self.jump_with_current(t, guess, charge, &[], backend)
    }

    // A continuous stamp can change algebraic currents through differentiated
    // charge constraints. Purely resistive circuits have no such constraints.
    pub(crate) fn needs_slope_projection(&self) -> bool {
        self.core.q.pat.nnz() != 0 && self.has_algebraic_constraints()
    }

    // A structurally reactive device can have a zero capacitance row at this bias.
    pub(crate) fn has_algebraic_constraints(&self) -> bool {
        self.traits().nl_charge
            || !self.core.groups.is_empty()
            || (0..self.core.init.len()).any(|i| !self.differential(i))
    }

    pub(crate) fn jump_with_current(
        &self,
        t: f64,
        guess: &[f64],
        charge: &[f64],
        current: &[f64],
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        if charge.len() != self.core.q.lin.dim() {
            return Err(error("charge dimension mismatch"));
        }
        for group in &self.core.groups {
            let total: f64 = group.iter().map(|&i| charge[i]).sum();
            let scale: f64 = group.iter().map(|&i| charge[i].abs()).sum();
            if total.abs() > 1e-12 * scale.max(1e-30) {
                return Err(error("inconsistent floating capacitor terminal charges"));
            }
        }
        self.newton(
            t,
            guess,
            Equation::Jump(charge, current),
            backend,
            &mut None,
            &AtomicBool::new(false),
        )
        .map(|solution| solution.0)
        .map_err(|e| self.diagnose_failure(t, ConstraintAnalysis::Jump, DcTerms::CLEAN, e.cause))
    }
    #[cfg(test)]
    pub(crate) fn stage(
        &self,
        t: f64,
        guess: &[f64],
        c: f64,
        history: &[f64],
        backend: &Backend,
    ) -> Result<(Vec<f64>, Metrics)> {
        let mut history = history.to_vec();
        self.project_floating_history(&mut history, &[]);
        self.factored_stage(t, guess, c, &history, backend, &mut None)
            .map(|(x, report)| (x, report.metrics))
            .map_err(|e| self.diagnose_transient_failure(t, e.cause))
    }
    pub(crate) fn factor_reusable(&self, a: f64, b: f64) -> bool {
        !self.traits().nonlinear()
            && self.channels.is_empty()
            && self
                .norton_drives
                .iter()
                .all(|r| r.from.0 == r.target.0 || r.at(a).0 == r.at(b).0)
            && self
                .drivers
                .iter()
                .all(|d| d.conductances(a) == d.conductances(b))
    }
    pub(crate) fn same_devices(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.line_history, &other.line_history)
            && Arc::ptr_eq(&self.channels, &other.channels)
            && Arc::ptr_eq(&self.transitions, &other.transitions)
            && Arc::ptr_eq(&self.norton_drives, &other.norton_drives)
            && Arc::ptr_eq(&self.core, &other.core)
            && Arc::ptr_eq(&self.switches, &other.switches)
            && Arc::ptr_eq(self.drivers.storage(), other.drivers.storage())
    }
    // The history must use the same row projection as the stage matrix.
    pub(crate) fn factored_stage(
        &self,
        t: f64,
        guess: &[f64],
        c: f64,
        history: &[f64],
        backend: &Backend,
        factors: &mut Option<Factorization>,
    ) -> std::result::Result<(Vec<f64>, StageReport), StageFailure> {
        self.newton(
            t,
            guess,
            Equation::Transient(c, history),
            backend,
            factors,
            &AtomicBool::new(false),
        )
    }
    fn newton(
        &self,
        t: f64,
        guess: &[f64],
        eq: Equation,
        backend: &Backend,
        factors: &mut Option<Factorization>,
        stop: &AtomicBool,
    ) -> std::result::Result<(Vec<f64>, StageReport), StageFailure> {
        if guess.len() != self.core.q.lin.dim() {
            return Err(error("state dimension mismatch").into());
        }
        let plan = match backend {
            Backend::Auto => self.core.port_backend.as_ref().unwrap_or(backend),
            _ => backend,
        };
        let mut w = self.workspace.lock().unwrap();
        let nonlinear = self.traits().nonlinear();
        let fixed_sparse = w.use_cached_sparse(&w.matrix, plan, nonlinear, false)
            && !requires_numeric_dispatch(plan, &w.matrix);
        if fixed_sparse && !matches!(eq, Equation::Jump(..)) {
            let Workspace {
                matrix,
                sparse,
                workers,
                ..
            } = &mut *w;
            CachedNewtonLu::prepare(&mut sparse[0], matrix, plan, *workers)?;
        }
        let direct = fixed_sparse && matches!(eq, Equation::Transient(..)) && w.shorts.is_empty();
        if direct && w.use_fused() {
            w.prepare_fused(&self.core);
        }
        let pool = w.native.as_ref().map(|n| n.pool.clone());
        let mut arenas = pool.as_ref().map(|p| p.lock().unwrap());
        let private_history = arenas
            .as_ref()
            .map(|pool| pool.iteration_history())
            .unwrap_or_default();
        let mut trust_radius = 1.;
        let mut count = 0;
        let mut balance = None;
        let result = (|| {
            type Iteration =
                std::result::Result<ControlFlow<(Vec<f64>, Metrics), Vec<f64>>, StageFailure>;
            let mut iteration = |iter, x: &[f64]| -> Iteration {
                dc::check_stop(stop)?;
                count = iter + 1;
                w.mode = EvalMode {
                    init: iter == 0 && eq.perturb().cold_init,
                    limit: true,
                    analysis: Analysis::from_tran(!matches!(eq, Equation::Dc(_))),
                };
                let start = Instant::now();
                if let Some(pool) = arenas.as_mut() {
                    pool.restore(&private_history)?;
                }
                let sample_history = if matches!(eq, Equation::Dc(terms) if terms.watchdog) {
                    arenas
                        .as_deref()
                        .map(osdi::Arenas::snapshots)
                        .unwrap_or_default()
                } else {
                    Vec::new()
                };
                let delta = nonlinear;
                w.direct_csc = direct;
                w.stamp_newton(self, t, x, eq, arenas.as_deref_mut(), delta);
                if let Some(e) = w.native_error.take() {
                    return Err(e.into());
                }
                let assembly = start.elapsed();
                if let Equation::Transient(k, _) = eq {
                    if w.constant_devices.is_some()
                        && !self.traits().nonlinear()
                        && matches!(plan, Backend::Schur { .. })
                    {
                        // With fixed G and Q, changing only the history or source
                        // leaves the factors of G + kQ valid across mesh steps.
                        let reused = w
                            .cached_schur
                            .as_ref()
                            .is_some_and(|f| f.coefficient == k && &f.backend == plan);
                        let solved = (|| {
                            let Workspace {
                                cached_schur,
                                matrix,
                                projection,
                                floating,
                                rhs,
                                ..
                            } = &mut *w;
                            let matrix = eq.matrix(matrix, projection, floating.as_ref());
                            if !reused {
                                *cached_schur = Some(CachedSchur {
                                    coefficient: k,
                                    backend: plan.clone(),
                                    factors: Factorization::new(matrix, plan)?,
                                });
                            }
                            cached_schur.as_mut().unwrap().factors.solve(matrix, rhs)
                        })();
                        let (y, mut metrics) =
                            solved.map_err(|e| w.failed_solve(e, eq, delta, x))?;
                        metrics.assembly = assembly;
                        metrics.reused_factor = reused;
                        return Ok(Break((y, metrics)));
                    }
                }
                let was_limited = w.limited;
                let reused = factors.is_some();
                let solve = w.solve_iteration(
                    eq,
                    plan,
                    iter,
                    self.traits().nonlinear(),
                    self.sparse_lu_mode,
                    factors,
                );
                let mut differentiated = None;
                let (mut y, mut metrics) = match (solve, eq) {
                    (Ok((mut y, m)), _) => {
                        if delta {
                            for (v, &old) in y.iter_mut().zip(x.iter()) {
                                *v += old;
                            }
                        }
                        (y, m)
                    }
                    (Err(_), Equation::Jump(q, current)) => {
                        // The chord repair and differentiated constraints use
                        // absolute coordinates for the singular projection.
                        if delta {
                            let ax = w.projection.matrix.product(x);
                            for (b, v) in w.rhs.iter_mut().zip(ax) {
                                *b += v;
                            }
                        }
                        if let Some(solution) = self.flat_charge_projection(t, x, &mut w, plan) {
                            solution
                        } else {
                            differentiated = Some((q, current));
                            w.stamp_locked(
                                self,
                                t,
                                x,
                                Equation::Differentiated(current),
                                arenas.as_deref_mut(),
                            );
                            if let Some(e) = w.native_error.take() {
                                return Err(e.into());
                            }
                            (
                                self.differentiated_jump(t, x, q, &w, !self.traits().nonlinear())?,
                                Metrics::default(),
                            )
                        }
                    }
                    (Err(e), _) => return Err(w.failed_solve(e, eq, delta, x)),
                };
                metrics.assembly = assembly;
                metrics.reused_factor |= reused;
                if metrics.rail_row_nnz == 0 {
                    if let Some(rail) = self.core.report_rail {
                        metrics.rail_row_nnz = w.system(eq).0.row(rail.0).len();
                    }
                }
                if matches!(eq, Equation::Dc(_)) {
                    w.dc_stats.iterations += 1;
                }
                if !self.traits().nonlinear() {
                    if let Equation::Dc(terms) = eq {
                        if !self.dc_converged(t, &y, terms, &w) {
                            return Err(error("DC residual exceeds tolerance").into());
                        }
                    }
                    return Ok(Break((y, metrics)));
                }
                *factors = None;
                if self.traits().osdi && !was_limited {
                    let [reltol, abstol, vntol] = self.core.tolerances;
                    let (rtol, atol) = if matches!(eq, Equation::Transient(..)) {
                        (reltol, vntol)
                    } else {
                        (1e-10, 1e-12)
                    };
                    let small = |i, change: f64, value: f64| {
                        let floor = if self.source_branch(i) {
                            abstol.min(atol)
                        } else {
                            self.state_atol(i, atol)
                        };
                        if change.abs() <= floor + rtol * value.abs() {
                            return true;
                        }
                        // Leakage through a stack of off devices can leave a
                        // weakly driven node jittering by sub-nV amounts. Give
                        // Newton its usual quadratic steps first. Then allow
                        // VNTOL (at most 1 nV) on voltage corrections only.
                        // The unlimited DC residual must still pass below.
                        iter >= 3
                            && matches!(eq, Equation::Dc(_))
                            && change.abs() <= vntol.min(1e-9)
                            && !self.source_branch(i)
                            && self.core.dc_voltage_rows.binary_search(&i).is_ok()
                    };
                    let converged = x
                        .iter()
                        .zip(&y)
                        .enumerate()
                        .all(|(i, (a, b))| small(i, a - b, *b));
                    // Try one modified Newton iteration near the predictor.
                    // The radius only controls whether to try the chord. Both
                    // physical residual and update tests still have to pass.
                    let chord = !converged
                        && iter == 0
                        && w.direct_csc
                        && self.limiter_only()
                        && w.native
                            .as_ref()
                            .is_some_and(|n| n.changed_columns().is_none())
                        && x.iter().zip(&y).all(|(x, y)| (x - y).abs() <= 1e-4);
                    if converged || chord {
                        let native = w.native.as_mut().unwrap();
                        let tran = !matches!(eq, Equation::Dc(_));
                        let pool = arenas.as_deref_mut().unwrap();
                        pool.restore(&private_history)?;
                        native.eval_locked(
                            t,
                            &y,
                            EvalMode {
                                analysis: Analysis::from_tran(tran),
                                ..EvalMode::SAMPLE
                            },
                            self.core.gmin,
                            false,
                            pool,
                        )?;
                        if self.native_balanced(t, &y, eq, &w, &mut balance)? {
                            if chord && !w.chord_converged(eq, balance.as_ref().unwrap(), &y, small)
                            {
                                balance = None;
                                return Ok(Continue(y));
                            }
                            if let Some((q, current)) = differentiated {
                                w.mode = EvalMode::SAMPLE;
                                w.stamp_locked(
                                    self,
                                    t,
                                    &y,
                                    Equation::Differentiated(current),
                                    arenas.as_deref_mut(),
                                );
                                if let Some(e) = w.native_error.take() {
                                    return Err(e.into());
                                }
                                let verified = self.differentiated_jump(t, &y, q, &w, true)?;
                                if !self.small_update(&y, &verified) {
                                    return Ok(Continue(y));
                                }
                            }
                            return Ok(Break((y, metrics)));
                        }
                    }
                }
                if !self.traits().osdi && !was_limited && self.small_update(x, &y) && iter != 0 {
                    w.mode = EvalMode {
                        init: false,
                        limit: false,
                        analysis: Analysis::from_tran(!matches!(eq, Equation::Dc(_))),
                    };
                    w.stamp_locked(self, t, &y, eq, arenas.as_deref_mut());
                    if let Some(e) = w.native_error.take() {
                        return Err(e.into());
                    }
                    let (a, b) = w.system(eq);
                    let balanced = match eq {
                        Equation::Dc(p) => self.dc_converged(t, &y, p, &w),
                        _ if self.core.devices.is_empty() && !self.traits().osdi => {
                            a.backward_error(&y, b) <= 1e-10
                        }
                        _ => (0..y.len()).all(|i| {
                            let mut sum = 0.;
                            let mut scale = b[i].abs();
                            for &(j, g) in a.row(i) {
                                let v = g * y[j];
                                sum += v;
                                scale += v.abs();
                            }
                            let floor = if matches!(eq, Equation::Jump(..))
                                && w.projection.differential.binary_search(&i).is_ok()
                            {
                                self.thermal_charge_atol(i).max(1e-26)
                            } else {
                                1e-12
                            };
                            (sum - b[i]).abs() <= floor + 1e-10 * scale
                        }),
                    };
                    if !w.limited && balanced {
                        if let Some((q, current)) = differentiated {
                            w.stamp_locked(
                                self,
                                t,
                                &y,
                                Equation::Differentiated(current),
                                arenas.as_deref_mut(),
                            );
                            if let Some(e) = w.native_error.take() {
                                return Err(e.into());
                            }
                            let verified = self.differentiated_jump(t, &y, q, &w, true)?;
                            if self.small_update(&y, &verified) {
                                return Ok(Break((verified, metrics)));
                            }
                        } else {
                            return Ok(Break((y, metrics)));
                        }
                    }
                }
                let mut alpha = self.diode_damping(x, &y);
                for (dev, prepared) in self.core.devices.iter().zip(&mut w.prepared) {
                    prepared.local.clear();
                    prepared
                        .local
                        .extend(dev.0.nodes().iter().map(|&i| voltage(x, i)));
                    prepared.proposed.clear();
                    prepared
                        .proposed
                        .extend(dev.0.nodes().iter().map(|&i| voltage(&y, i)));
                    alpha = alpha.min(dev.0.damping(&prepared.local, &prepared.proposed));
                }
                if let Equation::Dc(terms @ DcTerms { watchdog: true, .. }) = eq {
                    let (trial, radius) = self.watchdog(
                        t,
                        x,
                        &y,
                        terms,
                        alpha,
                        trust_radius,
                        &mut w,
                        arenas.as_deref_mut(),
                        &sample_history,
                        stop,
                    )?;
                    trust_radius = radius;
                    return Ok(Continue(trial));
                }
                for &i in &self.core.temperature_rows {
                    let change = (y[i] - x[i]).abs();
                    if change > THERMAL_TRUST_RADIUS {
                        alpha = alpha.min(THERMAL_TRUST_RADIUS / change);
                    }
                }
                if alpha != 1. {
                    for (&a, b) in x.iter().zip(&mut y) {
                        *b = a + alpha * (*b - a);
                    }
                }
                Ok(Continue(y))
            };
            // Each solve already returns an owned next iterate. Keep the last
            // three updates alive at the limit without copying or monitoring
            // corrections on convergent iterations.
            let mut x = std::borrow::Cow::Borrowed(guess);
            const LIMIT: usize = 100;
            for i in 0..LIMIT - 3 {
                match iteration(i, &x)? {
                    Break(solution) => return Ok(solution),
                    Continue(next) => x = std::borrow::Cow::Owned(next),
                }
            }
            let a = match iteration(LIMIT - 3, &x)? {
                Break(solution) => return Ok(solution),
                Continue(next) => next,
            };
            let b = match iteration(LIMIT - 2, &a)? {
                Break(solution) => return Ok(solution),
                Continue(next) => next,
            };
            let last = match iteration(LIMIT - 1, &b)? {
                Break(solution) => return Ok(solution),
                Continue(next) => next,
            };
            let cause = error("Newton iteration limit");
            if !matches!(eq, Equation::Transient(..)) {
                return Err(cause.into());
            }
            // Read the last assembled Newton equations without evaluating any
            // device again. A delta solve already stamped -residual at its
            // input. The unlimited small-update check uses an absolute stamp.
            Err(StageFailure {
                cause,
                evidence: Some(Box::new(NewtonEvidence {
                    residual: w.residual_ranking(eq, w.mode.limit, &last),
                    oscillation: NewtonEvidence::reversals([&x, &a, &b, &last]),
                })),
            })
        })();
        if self.traits().osdi {
            w.timing.stage(count);
        }
        result.map(|(x, metrics)| (x, StageReport { metrics, balance }))
    }
    /// Test the unlimited terminal laws at the candidate. Static bias charge
    /// cancels against the history before it contributes to the current scale.
    fn native_balanced(
        &self,
        t: f64,
        y: &[f64],
        eq: Equation,
        workspace: &Workspace,
        checked: &mut Option<VerifiedBalance>,
    ) -> Result<bool> {
        if let Equation::Dc(terms) = eq {
            return Ok(self.dc_converged(t, y, terms, workspace));
        }
        let native = workspace.native.as_ref().unwrap();
        let differential = &workspace.projection.differential;
        let [reltol, abstol, _] = self.core.tolerances;
        let request = match eq {
            Equation::Jump(_, current) => Some(FlowRequest::Jump(current)),
            _ => None,
        };
        let (mut residual, mut scale, bound_step) =
            self.physical_flow(t, y, eq.perturb(), true, Some(native), request);
        if let Equation::Transient(k, hist) = eq {
            // Compare the dynamic balance in place. Native charge and the
            // built-in charge use the same accepted node representatives.
            let q = self.builtin_charge(t, y, workspace.workers)?;
            let balanced = all_rows(y.len(), workspace.workers, |i| {
                let stored = k * (q[i] + native.q[i]);
                let history = hist.get(i).copied().unwrap_or(0.);
                let dynamic = stored - history;
                // The subtraction can lose low bits when a scaled internal
                // charge is large even at a stationary bias (e.g. idt).
                let roundoff = 8. * f64::EPSILON * stored.abs().max(history.abs());
                let r = residual[i] + dynamic;
                let s = scale[i] + dynamic.abs();
                if !r.is_finite() || !s.is_finite() {
                    return false;
                }
                let tolerance = self.residual_atol(i, abstol) + reltol * s + roundoff;
                if r.abs() <= tolerance {
                    return true;
                }
                self.differential(i)
                    && workspace
                        .transient_roundoff(i, y, &self.core)
                        .is_some_and(|floor| r.abs() <= tolerance + floor)
            })?;
            if balanced {
                *checked = Some(VerifiedBalance {
                    time: t,
                    builtin_charge: q,
                    flow: residual,
                    bound_step,
                    generation: native
                        .generation
                        .filter(|_| !workspace.limited && !native.limited),
                });
            }
            return Ok(balanced);
        }
        let mut floor: Vec<_> = (0..y.len())
            .map(|i| self.residual_atol(i, abstol))
            .collect();
        if let Equation::Jump(target, _) = eq {
            let mut q = self.builtin_charge(t, y, workspace.workers)?;
            for (a, b) in q.iter_mut().zip(&native.q) {
                *a += b;
            }
            for &i in differential {
                residual[i] = q[i] - target[i];
                scale[i] = q[i].abs().max(target[i].abs());
                floor[i] = self.thermal_charge_atol(i).max(1e-26);
            }
        }
        Ok(residual
            .iter()
            .zip(scale)
            .zip(floor)
            .all(|((&r, s), a)| r.is_finite() && s.is_finite() && r.abs() <= a + reltol * s))
    }
    fn small_update(&self, x: &[f64], y: &[f64]) -> bool {
        x.iter()
            .zip(y)
            .enumerate()
            .all(|(i, (a, b))| (a - b).abs() < self.state_atol(i, 1e-12) + 1e-10 * b.abs())
    }
    fn diode_damping(&self, x: &[f64], y: &[f64]) -> f64 {
        let mut alpha = 1f64;
        for d in &self.core.diodes {
            let old = voltage(x, d.p) - voltage(x, d.n);
            let new = voltage(y, d.p) - voltage(y, d.n);
            let limit = match d.breakdown {
                Some(b) if new < -b.bv - 2. * d.vt && new < old => {
                    -b.bv - pnjlim(-b.bv - new, -b.bv - old, d.vt, 0.)
                }
                _ => pnjlim(new, old, d.vt, d.vt * (d.vt / (2f64.sqrt() * d.isat)).ln()),
            };
            if new != old {
                alpha = alpha.min(((limit - old) / (new - old)).clamp(1e-12, 1.))
            }
        }
        alpha
    }
    // At a stationary point such as q=v^3 at v=0 the projection has a
    // zero tangent even though its charge fixes v uniquely. Use a local
    // chord for this Newton direction. Acceptance re-stamps the exact law.
    fn flat_charge_projection(
        &self,
        t: f64,
        x: &[f64],
        w: &mut Workspace,
        plan: &Backend,
    ) -> Option<(Vec<f64>, Metrics)> {
        if !self.traits().nl_charge || self.traits().osdi {
            return None;
        }
        let a = &mut w.projection.matrix;
        let mut changed = false;
        let mut v = x.to_vec();
        for &i in &w.projection.differential {
            if a.row(i).iter().any(|e| e.1 != 0.) {
                continue;
            }
            for &(j, _) in self.core.q.pat.row(i) {
                let h = f64::EPSILON.cbrt() * x[j].abs().max(1.);
                v[j] = x[j] + h;
                let hi = self.builtin_charge(t, &v, w.workers).ok()?[i];
                v[j] = x[j] - h;
                let lo = self.builtin_charge(t, &v, w.workers).ok()?[i];
                v[j] = x[j];
                let chord = (hi - lo) / (2. * h);
                if chord != 0. {
                    let k = a.slot(i, j);
                    a.entries_mut()[k].1 = chord;
                    w.rhs[i] += chord * x[j];
                    changed = true;
                }
            }
        }
        if changed {
            crate::linear::solve(a, &w.rhs, plan).ok()
        } else {
            None
        }
    }
    // Ideal voltage constraints can leave an algebraic branch current
    // undetermined by the charge projection alone. Recover it from KCL and
    // the differentiated voltage constraints, at the same physical time.
    fn differentiated_jump(
        &self,
        t: f64,
        x: &[f64],
        charge: &[f64],
        workspace: &Workspace,
        verify: bool,
    ) -> Result<Vec<f64>> {
        let g = &workspace.matrix;
        let b = &workspace.rhs;
        let native = workspace.native.as_ref();
        let n = x.len();
        let q = self.total_capacitance(t, x, native, EvalMode::SAMPLE);
        let mut qx = self.builtin_charge(t, x, 1)?;
        if let Some(d) = native {
            for (v, b) in qx.iter_mut().zip(&d.q) {
                *v += b;
            }
        }
        let mut dq_dt = vec![0.; n];
        let mut db = vec![0.; n];
        let mut tails = InjectionTails::new(&self.core);
        let mut stamp = LocalStamp::default();
        let mut near = LocalStamp::default();
        let mut far = LocalStamp::default();
        let mut local = Vec::new();
        for dev in &self.core.devices {
            evaluate(&*dev.0, t, x, EvalMode::SAMPLE, &mut local, &mut stamp);
            for (&row, &value) in dev.0.nodes().iter().zip(&stamp.dq_dt) {
                inject(&mut dq_dt, self.core.representative(row), value);
            }
            // The differentiated algebraic constraint is J_f x' = b' - ∂f/∂t.
            // DeviceEval supplies J_f but behavioral laws can also depend on
            // time explicitly. Take a second-order right derivative at fixed x
            // so a breakpoint never samples the preceding segment.
            if !dev.0.is_time_invariant() {
                let h = (t + t.abs().max(1e-12) * f64::EPSILON.cbrt()) - t;
                evaluate(&*dev.0, t + h, x, EvalMode::SAMPLE, &mut local, &mut near);
                evaluate(
                    &*dev.0,
                    t + 2. * h,
                    x,
                    EvalMode::SAMPLE,
                    &mut local,
                    &mut far,
                );
                for (i, &row) in dev.0.nodes().iter().enumerate() {
                    let slope =
                        (4. * (near.f[i] - stamp.f[i]) - (far.f[i] - stamp.f[i])) / (2. * h);
                    tails.add(&mut db, row, -slope);
                }
            }
        }
        let cx = q.product(x);
        let mut dg = Matrix::new(n);
        for (p, n, s) in &self.core.sources {
            tails.add(&mut db, *p, s.slope(t));
            tails.add(&mut db, *n, -s.slope(t))
        }
        for tr in self.transitions.iter() {
            tails.add(&mut db, tr.branch, tr.slope(t));
        }
        for SmoothCurrent(p, n, law) in &self.core.smooth {
            let slope = law(t).1;
            tails.add(&mut db, *p, -slope);
            tails.add(&mut db, *n, slope);
        }
        for (port, drive) in self.norton_ports().iter().zip(self.norton_drives.iter()) {
            let (g_dot, j_dot) = drive.slopes(t);
            contact(&mut dg, port.node, port.return_node, g_dot, true);
            tails.add(&mut db, port.node, j_dot);
            tails.add(&mut db, port.return_node, -j_dot);
        }
        for d in self.drivers.iter() {
            let [gp, gn] = d.slopes(t);
            contact(&mut dg, d.pad, d.vdd, gp, d.coupling == Coupling::Pin4);
            contact(&mut dg, d.pad, d.vss, gn, d.coupling == Coupling::Pin4)
        }
        for port in &self.core.ports {
            port.stamp_slopes(t, &self.drivers, &mut dg);
        }
        for &(p, tie) in &self.core.shorts {
            merge_row(&mut dg, p, tie);
            tails.merge(&mut db, p, tie);
        }
        let mut equations = vec![];
        let floor: f64 = if native.is_some() { 1e-26 } else { 0. };
        let derivative = |ids: &[usize]| {
            let mut r = BTreeMap::new();
            let rhs = summed_kcl(ids, &db, &tails.0);
            for &i in ids {
                for &(j, v) in dg.row(i) {
                    *r.entry(j).or_insert(0.) += v
                }
                for &(j, v) in g.row(i) {
                    *r.entry(n + j).or_insert(0.) += v
                }
            }
            (r, rhs, floor)
        };
        for i in 0..n {
            // Use the same independent set of KCL rows as the ordinary
            // jump. Eliminating the terminal currents numerically would
            // round away the low parts of the external injections.
            let stored = self.differential(i);
            let summed = workspace.projection.summed[i];
            let flow = if summed {
                &workspace.projection.matrix
            } else {
                g
            };
            let mut r: BTreeMap<_, _> = flow.row(i).iter().copied().collect();
            if !stored {
                equations.push(derivative(&[i]))
            } else {
                equations.push((
                    q.row(i).iter().copied().collect(),
                    if self.traits().nl_charge {
                        charge[i] + (cx[i] - qx[i])
                    } else {
                        charge[i]
                    },
                    // A clamped voltage can land within roundoff of zero.
                    // Allow the corresponding charge roundoff even when the
                    // redundant constraint itself has vanishing scale.
                    floor.max(self.thermal_charge_atol(i)).max(
                        8. * f64::EPSILON * q.row(i).iter().map(|(_, c)| c.abs()).sum::<f64>(),
                    ),
                ));
                if !summed {
                    for &(j, v) in q.row(i) {
                        r.insert(n + j, v);
                    }
                }
            }
            let rhs = if summed { b[i] } else { b[i] - dq_dt[i] };
            equations.push((r, rhs, floor));
        }
        for group in &self.core.groups {
            equations.push(derivative(group))
        }
        crate::linear::constrained_state(equations, n, verify)
    }
    pub(crate) fn settled_jump(
        &mut self,
        t: f64,
        seed: &JumpSeed,
        current: &[f64],
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        for _ in 0..32 {
            let x = self.jump_with_current(t, &seed.x_minus, &seed.q_minus, current, backend)?;
            if !self.update_switches(&x) {
                return Ok(x);
            }
        }
        Err(error("switch iteration limit"))
    }
    pub(crate) fn update_switches(&mut self, x: &[f64]) -> bool {
        let mut changed = false;
        for s in Arc::make_mut(&mut self.switches) {
            if let Some((p, n)) = s.control {
                let v = voltage(x, p) - voltage(x, n);
                let old = s.on;
                if v > s.threshold + s.hysteresis {
                    s.on = true
                } else if v < s.threshold - s.hysteresis {
                    s.on = false
                }
                changed |= old != s.on
            }
        }
        changed
    }
    pub(crate) fn observe_conservation(
        &self,
        step: &crate::DenseStep,
        stats: &mut crate::Conservation,
    ) {
        let h = step.end - step.start;
        let workspace = self.workspace.lock().unwrap();
        let mid = step.time_at(step.middle);
        let intervals = [(step.start, mid), (mid, step.end)];
        // A ramp interpolates g and j between breakpoints. With quadratic dense
        // voltage its current is cubic and its power is at most degree five.
        // Compare the physical law against each actual stamped KCL row in
        // isolation, including the return even when its observation reference differs.
        for ((port, &drive), stamp) in self
            .norton_ports()
            .iter()
            .zip(self.norton_drives.iter())
            .zip(&workspace.norton_stamps)
            .filter(|((p, _), _)| p.transition > 0. || p.return_node != GROUND)
        {
            let terminal = step.sample_polynomial(|x| port.terminal_voltage(x));
            for (row, sign, diagonal, cross) in [
                (port.node, 1., stamp.slots[0], stamp.slots[1]),
                (port.return_node, -1., stamp.slots[2], stamp.slots[3]),
            ] {
                if row == GROUND {
                    continue;
                }
                let row_slots = workspace.matrix.row_slots(row.0);
                let column = |slot: Option<usize>| {
                    slot.map_or(GROUND, |k| Node(workspace.matrix.column_at(k)))
                };
                let stamped = step.sample_polynomial(|x| {
                    voltage(x, column(diagonal)) - voltage(x, column(cross))
                });
                // Accumulate each actual stencil row at unit conductance before
                // fitting, so its common mode also cancels at the dense knots.
                let shunt = step.sample_polynomial(|x| {
                    let mut sum = 0.;
                    stamp.stamp_shunt(1., |slot, gain| {
                        if row_slots.contains(&slot) {
                            sum += gain * x[workspace.matrix.column_at(slot)];
                        }
                    });
                    sum
                });
                for (a, b) in intervals {
                    stats.observe(a, b, |t| {
                        let u = (t - step.start) / h;
                        let v = terminal.at(u);
                        let (g, j) = drive.at(t);
                        let mut rhs = 0.;
                        stamp.stamp_rhs(j, |r, value| {
                            if r == row {
                                rhs += value;
                            }
                        });
                        [
                            (sign * v, sign * drive.terminal_current(t, v)),
                            (stamped.at(u), rhs - g * shunt.at(u)),
                        ]
                    });
                }
            }
        }
        for port in &self.core.ports {
            for (side, rail) in [port.dd, port.ss].into_iter().enumerate() {
                if rail == GROUND {
                    continue;
                }
                let supply = step.polynomial(rail);
                // Between device breakpoints g is affine and the dense voltage
                // is quadratic. Sum the independent terminal laws once, then
                // evaluate the resulting cubic at each conservation sample.
                let mut load = [0.; 4];
                for &i in &port.drivers {
                    let d = &self.drivers[i];
                    let pad = step.polynomial(d.pad);
                    let (a, b, c) = (supply.a - pad.a, supply.b - pad.b, supply.c - pad.c);
                    let g = d.conductances(step.start)[side];
                    let dg = d.conductances(step.end)[side] - g;
                    load[0] += g * c;
                    load[1] += g * b + dg * c;
                    load[2] += g * a + dg * b;
                    load[3] += dg * a;
                }
                let branch = step.polynomial(port.currents[side]);
                for (a, b) in intervals {
                    stats.observe(a, b, |t| {
                        let u = (t - step.start) / h;
                        let v = supply.at(u);
                        let current = ((load[3] * u + load[2]) * u + load[1]) * u + load[0];
                        [(v, current), (v, -branch.at(u))]
                    });
                }
            }
        }
        for (a, b) in intervals {
            for (d, stamps) in self
                .drivers
                .iter()
                .zip(&workspace.drivers)
                .filter(|(d, _)| d.coupling == Coupling::Pin4)
            {
                for (side, rail) in [d.vdd, d.vss].into_iter().enumerate() {
                    if rail == GROUND {
                        continue;
                    }
                    let slots = &stamps[side];
                    // Read the actual rail-side matrix stencil independently
                    // from the device terminal law on the partition side.
                    let column = |k: Option<usize>| {
                        k.map_or(GROUND, |slot| Node(workspace.matrix.column_at(slot)))
                    };
                    let stamped_rail = column(slots.index[2]);
                    let stamped_pad = column(slots.index[3]);
                    stats.observe(a, b, |t| {
                        let u = (t - step.start) / h;
                        let v = step.node_at(rail, u);
                        let pdn = step.node_at(stamped_rail, u);
                        let pad = step.node_at(d.pad, u);
                        let g = d.conductances(t)[side];
                        [
                            (v, g * (v - pad)),
                            (
                                pdn,
                                slots.sign * (g * step.node_at(stamped_pad, u) - g * pdn),
                            ),
                        ]
                    });
                }
            }
        }
    }
    pub(crate) fn account(&mut self, step: &crate::DenseStep, reports: &mut PortReports) {
        let (t, h) = (step.start, step.end - step.start);
        // Adjacent drivers commonly share a partition. Fetch its report once
        // per run while retaining device order for all floating-point sums.
        for run in self
            .drivers
            .chunk_by(|a, b| (a.partition, a.domain) == (b.partition, b.domain))
        {
            let report = reports
                .entry((run[0].partition, run[0].domain))
                .or_insert_with(|| {
                    let mut r = crate::PortReport::default();
                    r.begin(step.start, step.end, step.middle);
                    r
                });
            for d in run {
                let rails = [d.vdd, d.vss];
                let drops = rails.map(|rail| {
                    [&step.first[..], &step.stage[..], &step.last[..]]
                        .map(|x| voltage(x, rail) - voltage(x, d.pad))
                });
                let start_g = d.conductances(t);
                let end_g = d.conductances(step.end);
                let dg = [end_g[0] - start_g[0], end_g[1] - start_g[1]];
                let mid_g = d.conductances(step.time_at(step.middle));
                let rail = voltage(&step.last, d.vdd) - voltage(&step.last, d.vss);
                report.update(step.end, rail, d.supply_tol);
                report.conductance += end_g[0];
                let mut increment = 0.;
                for &(u, w) in step.weights() {
                    let (k, g) = if u == 0. {
                        (0, start_g)
                    } else if u == 1. {
                        (2, end_g)
                    } else {
                        (1, mid_g)
                    };
                    let i = g[0] * drops[0][k];
                    let s = g[1] * drops[1][k];
                    let dq = h * w * i;
                    increment += dq;
                    report.charge += dq;
                    report.return_charge += h * w * s;
                }
                let curves = drops.map(|[a, m, b]| crate::Quadratic::through(a, m, b, step.middle));
                let v = curves[0];
                let g = start_g[0];
                report.add_interval(
                    [
                        g * v.c,
                        g * v.b + dg[0] * v.c,
                        g * v.a + dg[0] * v.b,
                        dg[0] * v.a,
                    ],
                    increment,
                );
                for (u, w) in [
                    (0.5 - (0.15f64).sqrt(), 5. / 18.),
                    (0.5, 4. / 9.),
                    (0.5 + (0.15f64).sqrt(), 5. / 18.),
                ] {
                    let vd = v.at(u);
                    let vs = curves[1].at(u);
                    let power = (g + dg[0] * u) * vd * vd + (start_g[1] + dg[1] * u) * vs * vs;
                    report.dissipation += h * w * power;
                }
            }
        }
    }
}
fn finite_sample(values: Vec<f64>) -> Result<Vec<f64>> {
    if values.iter().all(|v| v.is_finite()) {
        Ok(values)
    } else {
        Err(error("non-finite DAE residual or charge"))
    }
}

#[derive(Clone, Copy)]
struct DcTerms {
    swept: Option<(usize, f64)>,
    swept2: Option<(usize, f64)>,
    cold_init: bool,
    clamp_ic: bool,
    waveform_bias: bool,
    watchdog: bool,
    g: f64,
    alpha: f64,
}
impl DcTerms {
    const CLEAN: Self = Self {
        swept: None,
        swept2: None,
        cold_init: false,
        clamp_ic: false,
        waveform_bias: false,
        watchdog: true,
        g: 0.,
        alpha: 1.,
    };
    fn source_value(self, index: usize, core: &Core, t: f64, tran: bool) -> f64 {
        let bias = match (self.swept, self.swept2) {
            (Some((i, v)), _) if i == index => v,
            (_, Some((i, v))) if i == index => v,
            _ if !tran && !self.waveform_bias => core
                .dc_bias(index)
                .unwrap_or_else(|| core.sources[index].2.value(t)),
            _ => core.sources[index].2.value(t),
        };
        bias * self.alpha
    }

    fn clean(self) -> bool {
        !self.clamp_ic && self.g == 0. && self.alpha == 1.
    }
}
impl<'a> Equation<'a> {
    fn matrix<'m>(
        self,
        normal: &'m Matrix,
        jump: &'m Projection,
        floating: Option<&'m Projection>,
    ) -> &'m Matrix {
        match self {
            Self::Jump(..) => &jump.matrix,
            Self::Transient(k, _) if k != 0. => floating.map_or(normal, |p| &p.matrix),
            _ => normal,
        }
    }
    fn perturb(self) -> DcTerms {
        if let Self::Dc(p) = self {
            p
        } else {
            DcTerms::CLEAN
        }
    }
}
#[derive(Clone, Copy)]
enum Equation<'a> {
    Dc(DcTerms),
    Transient(f64, &'a [f64]),
    Jump(&'a [f64], &'a [f64]),
    Differentiated(&'a [f64]),
}
pub fn pnjlim(new: f64, old: f64, vt: f64, critical: f64) -> f64 {
    if new > critical && (new - old).abs() > 2. * vt {
        if old > 0. {
            let arg = 1. + (new - old) / vt;
            if arg > 0. {
                old + vt * arg.ln()
            } else {
                critical
            }
        } else if new > 0. {
            vt * (new / vt).ln()
        } else {
            new
        }
    } else {
        new
    }
}
impl Circuit {
    // Norton port currents are exact linear outputs of the controlled voltages.
    pub(crate) fn physical_unknowns(&self) -> usize {
        self.core.physical_unknowns
    }

    // DD3 of stored charge alone can miss an entire diode conduction
    // interval. For a locally linear voltage ramp, the leading trapezoid
    // error in mean junction current is delta_V * delta_conductance / 12.
    pub(crate) fn diode_quadrature_errors<'a>(
        &'a self,
        first: &'a [f64],
        last: &'a [f64],
        rtol: f64,
        trtol: f64,
    ) -> impl Iterator<Item = (usize, f64)> + Clone + 'a {
        self.core.diodes.iter().map(move |d| {
            let (v0, i0, g0) = d.operating_point(first);
            let (v1, i1, g1) = d.operating_point(last);
            let tol = self.current_tolerance() + rtol * i0.abs().max(i1.abs());
            let row = if d.p == GROUND { d.n } else { d.p };
            (row.0, ((v1 - v0) * (g1 - g0)).abs() / (12. * trtol * tol))
        })
    }

    pub(crate) fn port_quadrature_errors<'a>(
        &'a self,
        time: f64,
        states: [&'a [f64]; 3],
        weights: [f64; 2],
        atol: f64,
        rtol: f64,
    ) -> impl Iterator<Item = (usize, f64)> + Clone + 'a {
        // flow(end, last) has stamped the endpoint conductances, but a
        // simulator clone may share the workspace. Read the actual devices.
        self.core.ports.iter().flat_map(move |port| {
            port.quadrature_errors(
                time,
                &self.drivers,
                states,
                weights,
                [atol, self.current_tolerance()],
                rtol,
            )
        })
    }
    /// Rayleigh quotient of the *increment* at each suspect terminal. For a
    /// passive RC mode the Trap amplification changes sign when h G > 2 C,
    /// equivalently h ΔP_R > 4 ΔE, with ΔE the energy of the perturbation.
    /// Using terminal differences removes DC bias and common-mode voltage.
    pub(crate) fn needs_ringing_probe(
        &self,
        left: &[f64],
        right: &[f64],
        h: f64,
        suspect: impl Fn(usize) -> bool,
    ) -> bool {
        // In a general DAE the explicit RLC stamps need not account for all
        // storage and losses. Resolve the candidate by step refinement there.
        if !self.core.passive_rlc || !self.core.shorts.is_empty() {
            return true;
        }
        // RC networks cannot sustain a free oscillation. A near-lossless
        // magnetic mode can, so screen each suspect row for local LC exchange.
        if self.core.inductors.is_empty() {
            return true;
        }
        #[derive(Clone, Copy, Default)]
        struct Energy {
            electric: f64,
            magnetic: f64,
            loss: f64,
        }
        let mut energy = vec![Energy::default(); self.physical_unknowns()];
        let delta =
            |p, n| (voltage(right, p) - voltage(right, n)) - (voltage(left, p) - voltage(left, n));
        for &(p, n, c) in &self.core.capacitors {
            let stored = 0.5 * c * delta(p, n).powi(2);
            for node in [p, n].into_iter().filter(|&v| v != GROUND) {
                energy[node.0].electric += stored;
            }
        }
        for &(p, n, branch, l) in &self.core.inductors {
            let stored = 0.5 * l * delta(branch, GROUND).powi(2);
            for node in [p, n].into_iter().filter(|&v| v != GROUND) {
                energy[node.0].magnetic += stored;
            }
        }
        let losses = self
            .core
            .resistors
            .iter()
            .copied()
            .chain(
                self.core
                    .rf_ports
                    .iter()
                    .map(|port| (port.p, port.n, port.z0)),
            )
            .map(|(p, n, r)| (p, n, h * delta(p, n).powi(2) / r));
        let switch_losses = self.switches.iter().enumerate().map(|(i, s)| {
            let loss = if let Some(&row) = self.core.switch_branches.get(&i).filter(|_| s.on) {
                h * delta(row, GROUND).powi(2) * s.branch_ron()
            } else {
                h * delta(s.p, s.n).powi(2) / s.resistance()
            };
            (s.p, s.n, loss)
        });
        for (p, n, loss) in losses.chain(switch_losses) {
            for node in [p, n].into_iter().filter(|&v| v != GROUND) {
                energy[node.0].loss += loss;
            }
        }
        for &(p, n, branch, _) in &self.core.inductors {
            for node in [p, n].into_iter().filter(|&v| v != GROUND) {
                let terminal = energy[node.0];
                energy[branch.0].electric += terminal.electric;
                energy[branch.0].magnetic += terminal.magnetic;
                energy[branch.0].loss += terminal.loss;
            }
        }
        energy.iter().enumerate().any(|(i, e)| {
            suspect(i)
                && (e.electric == 0. || e.magnetic == 0. || e.loss > 4. * (e.electric + e.magnetic))
        })
    }
    pub(crate) fn charge_scale(
        &self,
        cap: Option<&Matrix>,
        i: usize,
        x: &[f64],
        y: &[f64],
        a: f64,
        r: f64,
    ) -> f64 {
        cap.unwrap_or(&self.core.q.lin)
            .row(i)
            .iter()
            .map(|&(j, c)| {
                c.abs() * (self.storage_state_atol(j, a) + r * x[j].abs().max(y[j].abs()))
            })
            .sum()
    }
}

#[cfg(test)]
mod workspace_tests {
    use super::*;
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::cell::Cell;

    #[test]
    fn zero_gmin_defaults_to_finite_switch_resistance() -> Result<()> {
        for form in ["conductance", "branch"] {
            let text = format!(
                "* off switches
Vctrl ctrl 0 0
Vs s 0 1
S1 s 0 ctrl 0 sm
W1 s 0 Vctrl wm
.model sm sw(vt=1)
.model wm csw(it=1)
.options gmin=0 switch={form}"
            );
            // Only the hierarchical reader accepts inline key/value switches.
            let inline = format!("{text}\nS2 s 0 ctrl 0 vt=1");
            let deck = crate::parse_spice_str(&inline, None)?;
            for (c, count) in [
                (crate::parse_netlist(&text)?, 2),
                (unsafe { deck.build_circuit()? }, 3),
            ] {
                let run = |workers| -> Result<_> {
                    c.set_osdi_workers(workers);
                    let output = (c.branch("vs").unwrap(), GROUND);
                    let table = c.dc_sensitivity(output, &Backend::Auto)?;
                    let point = &table.points[0];
                    let mut bits = vec![point.output.re.to_bits()];
                    for ((name, value), d) in table.parameters.iter().zip(&point.derivatives) {
                        if name.ends_with(".roff") {
                            assert_eq!(*value, 1e12);
                            assert!((d.re - 1e-24).abs() < 1e-38);
                            bits.push(d.re.to_bits());
                        }
                    }
                    assert_eq!(bits.len(), count + 1);
                    Ok(bits)
                };
                assert_eq!(run(1)?, run(20)?);
            }
        }
        Ok(())
    }

    #[test]
    fn prebound_switch_preserves_explicit_teraohm() -> Result<()> {
        for branch in [false, true] {
            let mut b = CircuitBuilder::new();
            b.set_netlist_gmin(1e-6)?;
            let ctrl = b.node("ctrl");
            let control = b.voltage(ctrl, GROUND, Source::Dc(0.));
            assert_eq!(b.switch_roff(None), 1e6);
            let sw = Switch {
                p: b.node("out"),
                n: GROUND,
                control: Some((control, GROUND)),
                ron: 1.,
                roff: b.switch_roff(Some(1e12)),
                threshold: 1.,
                hysteresis: 0.,
                on: false,
            };
            let i = if branch {
                b.branch_switch(sw).0
            } else {
                b.switch(sw)
            };
            assert_eq!(b.switches[i].roff, 1e12);
        }
        Ok(())
    }

    #[test]
    fn inherited_file_current_matches_inline_waveform_and_overrides() -> Result<()> {
        use crate::Complex64;
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        // A caller with elaborated totals and one with raw file samples must
        // produce identical circuits for two instances of three copies.
        let wave = Source::Pwl(vec![(0., 6.), (2., 18.)]);
        let ac = Complex64::new(24., 0.);
        for invalid in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(b
                .named_current_scaled("x.i", GROUND, out, wave.clone(), ac, invalid)
                .is_err());
        }
        b.named_current_scaled("x.i", GROUND, out, wave, ac, 6.)?;
        let file = b.build()?;
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        let copies = SourceMultiplier::new(6.)?;
        let pins = [GROUND, out];
        let points = [(0., 1.), (2., 3.)];
        assert!(b
            .named_pwl_current("x.i", pins, &points, Some(f64::MAX), ac, copies)
            .is_err());
        assert!(b
            .named_pwl_current("x.i", pins, &[(0., f64::MAX)], None, ac, copies)
            .is_err());
        b.named_pwl_current("x.i", pins, &points, None, ac, copies)?;
        let raw = b.build()?;
        let mut deck = crate::parse_spice_str(
            "* inline equivalent
.subckt cell p
I 0 p PWL(0 1 2 3) AC 4 m=3
.ends
X out cell m=2
R out 0 1",
            None,
        )?;
        let inline = unsafe { deck.build_circuit()? };
        let run = |mut c: Circuit, workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let out = c.node("out").unwrap().0;
            let backend = &Backend::Auto;
            let mut values = vec![c.dc(1., backend)?[out]];
            for (p, value) in c
                .dc_sweep_values("X.I", &[1., 2., 3.], backend)?
                .iter()
                .zip([1., 2., 3.])
            {
                assert_eq!(p.value, value);
                assert_eq!(p.x[out], value * 6.);
                values.push(p.x[out]);
            }
            values.push(c.operating_point(None, Some(("x.i", -2.)), backend)?[out]);
            assert!(c.dc_sweep_values("x.i", &[f64::MAX], backend).is_err());
            values.push(c.dc(0., backend)?[out]);
            assert_eq!(values, [12., 6., 12., 18., -12., 6.]);
            let phasors = c.map_ac_frequencies(&[1.; 24], None, workers, backend, |p| p.x[out])?;
            assert_eq!(phasors, [ac; 24]);
            for phasor in phasors {
                values.extend([phasor.re, phasor.im]);
            }
            Ok(values.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        let expected = run(inline.clone(), 1)?;
        assert_eq!(expected, run(inline, 20)?);
        assert_eq!(expected, run(file.clone(), 1)?);
        assert_eq!(expected, run(file, 20)?);
        assert_eq!(expected, run(raw.clone(), 1)?);
        assert_eq!(expected, run(raw, 20)?);
        assert!(deck.set_dc_source("x.i", f64::MAX).is_err());
        deck.set_dc_source("x.i", 5.)?;
        let c = unsafe { deck.build_circuit()? };
        assert_eq!(c.dc(0., &Backend::Auto)?[c.node("out").unwrap().0], 30.);
        Ok(())
    }

    #[test]
    fn floating_kcl_keeps_cancelling_sources_on_one_node() -> Result<()> {
        use crate::{Config, Method, Simulator};
        let mut b = CircuitBuilder::new();
        let nodes = ["a", "b", "c"].map(|name| b.node(name));
        let r = 2_f64.powi(55);
        let h = 2_f64.powi(-30);
        for node in nodes {
            b.resistor(node, GROUND, r);
        }
        for pair in nodes.windows(2) {
            b.capacitor(pair[0], pair[1], h);
        }
        for i in [1., 1. / r, -1.] {
            b.current(GROUND, nodes[0], Source::Dc(i));
        }
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                osdi_workers,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
            let mut bits = vec![];
            for t in [0., h] {
                sim.advance(t)?;
                let x = nodes.map(|n| sim.voltage(n));
                assert!((x.iter().sum::<f64>() - 1.).abs() < 1e-12, "{t} {x:?}");
                bits.extend(x.map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn linear_sparse_checks_conductance_on_switch_and_replay() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.capacitor(out, GROUND, 0.5);
        let switch = b.switch(Switch {
            p: out,
            n: GROUND,
            control: None,
            ron: 0.25,
            roff: 8.,
            threshold: 1.,
            hysteresis: 0.,
            on: false,
        });
        let off = b.build()?;
        let mut on = off.clone();
        on.switch_mut(switch).on = true;
        // Both snapshots share the workspace. Only the RHS changes on
        // the second call, then only G changes, then we replay the first.
        for (c, rhs, g, reused) in [
            (&off, 1., 0.125, false),
            (&off, 2., 0.125, true),
            (&on, 2., 4., false),
            (&off, 1., 0.125, false),
        ] {
            let (x, metrics) = c.stage(0., &[0.], 2., &[rhs], &Backend::Sparse)?;
            assert_eq!(metrics.reused_factor, reused);
            assert!((x[0] - rhs / (1. + g)).abs() < 1e-15);
        }
        assert_eq!(off.sparse_calls(), (1, 2));
        Ok(())
    }

    #[test]
    fn linear_sparse_rematches_and_recovers_after_singular_stage() -> Result<()> {
        // G + kC = [[k, 2], [2, k]]. The maximum product match swaps
        // rows below k=2. At k=2 the equations become dependent.
        let mut b = CircuitBuilder::new();
        let (p, q) = (b.node("p"), b.node("q"));
        for (i, j) in [(p, q), (q, p)] {
            b.capacitor(i, GROUND, 1.);
            b.vccs(i, GROUND, j, GROUND, 2.);
        }
        let circuit = b.build()?;
        let stage = |k| circuit.stage(0., &[0.; 2], k, &[1., 0.], &Backend::Sparse);
        for (step, k) in [1., 4., 3., 2., 2., 4., 4.].into_iter().enumerate() {
            if k == 2. {
                assert!(stage(k).is_err());
                continue;
            }
            let (x, metrics) = stage(k)?;
            assert_eq!(metrics.reused_factor, step == 6);
            let denom = k * k - 4.;
            assert!((x[0] - k / denom).abs() < 1e-15);
            assert!((x[1] + 2. / denom).abs() < 1e-15);
        }
        assert_eq!(circuit.sparse_calls(), (3, 1));
        Ok(())
    }

    #[test]
    fn dense_retry_promotes_the_newton_pattern_only_once() -> Result<()> {
        // The driven row pivots ahead of x=0. Dense elimination leaves a
        // tiny nonzero x, which has unit componentwise backward error.
        let mut builder = CircuitBuilder::new();
        let x = builder.node("x");
        let y = builder.node("y");
        builder.resistor(x, GROUND, 1.);
        builder.vccs(y, GROUND, x, GROUND, 1.7);
        builder.vccs(y, GROUND, y, GROUND, 0.3);
        let c = builder.build()?;
        let mut w = c.workspace.lock().unwrap();
        let eq = Equation::Dc(DcTerms::CLEAN);
        w.stamp(&c, 0., &[0., 0.], eq);
        w.rhs[y.0] = 1.;
        for (call, iter) in [0, 1, 0, 1].into_iter().enumerate() {
            let (values, metrics) = w.solve_iteration(
                eq,
                &Backend::Auto,
                iter,
                true,
                Default::default(),
                &mut None,
            )?;
            assert_eq!(values[x.0], 0.);
            assert_eq!(metrics.sparse_fallback, call == 0);
        }
        assert_eq!(w.timing.dense_fallbacks, 1);
        assert_eq!(w.lu_calls, (2, 2));
        Ok(())
    }

    #[test]
    fn endpoint_uses_builtin_charge_at_the_requested_time() -> Result<()> {
        struct ClockCharge([Node; 2]);
        impl DeviceEval for ClockCharge {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_charge(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                s.q.copy_from_slice(&[p.time, -p.time]);
                crate::EvalFlags::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        b.device(Box::new(ClockCharge([p, GROUND])));
        let c = b.build()?;
        let x = [0.];
        let time = 1_f64;
        let report = StageReport {
            metrics: Metrics::default(),
            balance: Some(VerifiedBalance {
                time,
                builtin_charge: c.charges_at(time, &x)?,
                flow: vec![0.],
                bound_step: f64::INFINITY,
                generation: None,
            }),
        };
        let end = time.next_up();
        let sample = c.sample_endpoint(end, &x, report, true)?;
        assert_eq!(sample.charge, [end]);
        assert_eq!(sample.truncation.as_deref(), Some([end].as_slice()));
        Ok(())
    }

    #[test]
    fn rf_termination_damps_transient_lc_mode() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.capacitor(p, GROUND, 1e-9);
        let branch = b.inductor(p, GROUND, 1e-6);
        b.rf_port(p, GROUND, 50., 0.)?;
        let c = b.build()?;
        let zero = vec![0.; c.physical_unknowns()];
        let mut step = zero.clone();
        step[p.0] = 1.;
        step[branch.0] = 0.01;
        assert!(!c.needs_ringing_probe(&zero, &step, 1e-9, |i| i == p.0));
        assert!(c.needs_ringing_probe(&zero, &step, 1e-6, |i| i == p.0));
        Ok(())
    }

    struct CountingAllocator;
    thread_local! {static ALLOCATIONS: Cell<Option<usize>> = const {Cell::new(None)};}
    #[global_allocator]
    static ALLOCATOR: CountingAllocator = CountingAllocator;
    unsafe impl GlobalAlloc for CountingAllocator {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            let _ = ALLOCATIONS.try_with(|count| {
                if let Some(n) = count.get() {
                    count.set(Some(n + 1));
                }
            });
            // SAFETY: forward the original layout to the system allocator.
            unsafe { System.alloc(layout) }
        }
        unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
            // SAFETY: every allocation above came from System with this layout.
            unsafe { System.dealloc(p, layout) }
        }
    }

    #[test]
    fn native_step_images_reuse_storage_without_overwriting_saved_history() -> Result<()> {
        let mut deck = crate::parse_spice_str(
            "snapshot\n.model dut mos4\nM1 d g 0 0 dut\nVd d 0 0.1\nVg g 0 0.2",
            None,
        )?;
        deck.libraries.push(crate::mock_fixture::mock_mos().into());
        let c = unsafe { deck.build_circuit()? };
        let saved = c.native_snapshot();
        let epoch = saved.as_ref().unwrap()[0].1.epoch();
        c.charges_at(1., &c.initial())?;
        // Warm both slots while retaining an older checkpoint.
        let mut accepted = c.native_snapshot();
        c.native_restore(&accepted)?;
        accepted = c.native_snapshot();
        assert_ne!(accepted.as_ref().unwrap()[0].1.epoch(), epoch);
        ALLOCATIONS.with(|count| count.set(Some(0)));
        for _ in 0..32 {
            c.native_restore(&accepted)?;
            accepted = c.native_snapshot();
        }
        assert_eq!(ALLOCATIONS.with(|count| count.take()), Some(0));
        c.native_restore(&saved)?;
        assert_eq!(c.native_snapshot().unwrap()[0].1.epoch(), epoch);
        Ok(())
    }

    #[test]
    fn pulse_filling_period_rounds_to_the_cycle_boundary() -> Result<()> {
        let line = "V1 p 0 PULSE(0 1 0 1n 1n 8n 10n)";
        let deck = crate::parse_spice_str(&format!("clock\n{line}\n.tran 1p 20n"), None)?;
        for c in [crate::parse_netlist(line)?, unsafe {
            deck.build_circuit()?
        }] {
            assert!(c.forcing_repeats(0., 10e-9));
            assert_eq!(c.min_source_interval(), 1e-9);
            let source = &c.core.sources[0].2;
            assert_eq!(source.value(10e-9), 0.);
            assert_eq!(c.next_break(10e-9), Some(10e-9 + 1e-9));
        }
        assert!(crate::parse_netlist(&line.replace("8n", "8.000001n")).is_err());
        Ok(())
    }

    #[test]
    fn coincident_clocks_preserve_short_pulses_and_pwl_knots() -> Result<()> {
        let first = 1_f64;
        let last = first.next_up().next_up();
        let pulse = |delay, rise| {
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 1.,
                delay,
                rise,
                width: 1.,
                fall: 1.,
                period: 4.,
            })
        };
        let merged = |extra: Option<Source>| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let n = b.node("n");
            b.resistor(n, GROUND, 1.);
            b.current(n, GROUND, pulse(first, 1.));
            b.current(n, GROUND, pulse(last, 1.));
            if let Some(source) = extra {
                b.current(n, GROUND, source);
            }
            Ok(b.build()?.coincident_pulse_end(first, last))
        };
        assert_eq!(merged(None)?, last);
        assert_eq!(merged(Some(pulse(first, last - first)))?, first);
        let knot = Source::Pwl(vec![(0., 0.), (first.next_up(), 1.)]);
        assert_eq!(merged(Some(knot))?, first);
        Ok(())
    }

    #[test]
    fn analytical_pulse_at_the_hundred_millionth_cycle() {
        let deck = crate::parse_spice_str(
            "Long clock\nVclk p 0 PULSE(0 1 20p 100p 200p 300p 1n)\n.tran 1p 100m\n.end",
            None,
        )
        .unwrap();
        let c = unsafe { deck.build_circuit() }.unwrap();
        let p = c.node("p").unwrap();
        let start = (99_999_999_f64).mul_add(1e-9, 20e-12);
        let mut t = start;
        for (offset, value) in [(100e-12, 1.), (400e-12, 1.), (600e-12, 0.)] {
            t = c.next_break(t).unwrap();
            assert!((t - (start + offset)).abs() <= f64::EPSILON * start);
            assert_eq!(c.dc(t, &Backend::Auto).unwrap()[p.0], value);
            assert_eq!(c.next_break(t.next_down()), Some(t));
        }
        assert_eq!(c.next_break(t), Some(100_000_000_f64.mul_add(1e-9, 20e-12)));
        let source = &c.core.sources[0].2;
        assert!(matches!(source, Source::Pulse(_)) && c.core.breaks.is_empty());
        assert!(size_of_val(source) <= 1024);
        ALLOCATIONS.set(Some(0));
        let copy = std::hint::black_box(source.clone());
        let mut edge = start;
        for _ in 0..32 {
            assert!(c.fixed_corner(edge));
            std::hint::black_box((copy.value(edge), copy.slope(edge)));
            edge = c.next_break(edge).unwrap();
        }
        assert_eq!(ALLOCATIONS.replace(None), Some(0));
    }

    #[test]
    fn empty_bridge_ticks_allocate_nothing() {
        use crate::{api::*, AnalogSolverBridge, Config, Simulator};
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.voltage(p, GROUND, Source::Dc(1.));
        let guard = crate::cross(
            p,
            crate::Threshold::Absolute {
                low: 0.3,
                high: 0.7,
            },
            41,
            0,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
        );
        let sim =
            Simulator::new(b.build().unwrap(), Config::default(), vec![guard], false).unwrap();
        let mut bridge = AnalogSolverBridge::new(sim, 1., 8).unwrap();
        let Certification::Clear(proofs) = bridge.negotiate(None, 0).unwrap() else {
            panic!()
        };
        bridge.recycle_proofs(proofs);
        ALLOCATIONS.set(Some(0));
        for generation in 0..64 {
            assert!(bridge.open(SvTick(0)).unwrap().is_empty());
            assert!(bridge
                .settle(PhysTime(0), generation, &[])
                .unwrap()
                .is_empty());
            bridge.seal(SvTick(0), PhysTime(0)).unwrap();
            let Certification::Clear(proofs) = bridge
                .certify(PhysTime(0), PhysTime(0), generation, &[41])
                .unwrap()
            else {
                panic!()
            };
            assert_eq!(proofs[0].generation, generation);
            bridge.recycle_proofs(proofs);
            let Certification::Clear(proofs) = bridge.negotiate(None, generation).unwrap() else {
                panic!()
            };
            assert_eq!(proofs[0].through, PhysTime(u128::MAX));
            bridge.recycle_proofs(proofs);
        }
        assert_eq!(ALLOCATIONS.replace(None), Some(0));
    }

    #[test]
    fn fused_stamps_match_csr_bits_and_allocate_nothing() -> Result<()> {
        for (count, primitives) in [(0, true), (7, true), (385, true), (385, false)] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("rail");
            b.resistor(rail, GROUND, 1.7);
            b.norton_port(rail, None, 0.1, 0.)?;
            let rows = if primitives { 65 } else { 8193 };
            let nodes: Vec<_> = (0..rows).map(|i| b.node(&format!("n{i}"))).collect();
            for &n in &nodes {
                b.resistor(n, rail, 3.1);
                b.capacitor(n, rail, 0.125);
                if primitives {
                    b.diode(n, GROUND, 1e-15, 0.025);
                    b.diode_with_capacitance(
                        n,
                        rail,
                        1e-14,
                        0.026,
                        DiodeCapacitance::new(0.001, 0.8, 0.5, 0.2, 1e-10)?,
                    );
                    b.nonlinear_capacitor(NonlinearCapacitor::new(n, GROUND, 0.03, 0.01));
                }
            }
            if count > 0 {
                unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
                for i in 0..count {
                    b.add_osdi_instance(
                        "mos4",
                        &[],
                        &[],
                        &[("rd".into(), 0.)],
                        &[nodes[i % 65], nodes[(i + 1) % 65], rail, rail],
                        27.,
                    )?;
                }
            }
            let mut c = b.build()?;
            let mut w = c.workspace.lock().unwrap();
            let Workspace { sparse, matrix, .. } = &mut *w;
            CachedNewtonLu::prepare(&mut sparse[0], matrix, &Backend::Sparse, 1)?;
            w.prepare_fused(&c.core);
            let pool = w.native.as_ref().map(|n| n.pool.clone());
            let mut arenas = pool.as_ref().map(|p| p.lock().unwrap());
            let snapshots = arenas.as_ref().map(|p| p.snapshots()).unwrap_or_default();
            w.mode.limit = true;
            for (g, k) in [(0.11, 3.1), (1., 0.), (0.11, 5e10)] {
                let x: Vec<_> = (0..w.matrix.dim())
                    .map(|i| (i % 11) as f64 / (11. + g))
                    .collect();
                let eq = Equation::Transient(k, &x[..x.len() - 1]);
                let mut reference = None;
                for (direct, workers) in [
                    (false, 1),
                    (true, 1),
                    (true, 20),
                    (true, 4),
                    (true, 8),
                    (true, 20),
                    (true, 1),
                ] {
                    if let Some(pool) = &mut arenas {
                        pool.restore(&snapshots)?;
                    }
                    w.workers = workers;
                    if let Some(n) = &mut w.native {
                        n.set_workers(workers);
                    }
                    if !direct || workers == 20 {
                        c.norton_drives = vec![NortonRamp::constant((g, 0.25))].into();
                    }
                    w.direct_csc = direct;
                    // Arm each pool thread as well as the caller after binding.
                    let measure = direct && (w.use_fused() || w.delta_plan.is_some());
                    let mut counts = [0; 20];
                    if measure {
                        crate::linear::parallel(&mut counts, 20, 1, |_, _| {
                            ALLOCATIONS.set(Some(0));
                            Ok(())
                        })?;
                    }
                    w.stamp_newton(&c, 1., &x, eq, arenas.as_deref_mut(), true);
                    if measure {
                        crate::linear::parallel(&mut counts, 20, 1, |_, n| {
                            *n = ALLOCATIONS.replace(None).unwrap();
                            Ok(())
                        })?;
                        assert_eq!(counts, [0; 20], "{workers}T count={count} k={k}");
                    }
                    assert!(w.native_error.is_none());
                    assert_eq!(w.direct_csc, direct);
                    let values = if direct {
                        w.native.as_ref().map_or_else(
                            || w.fused.as_ref().unwrap().values.clone(),
                            |n| n.jr.clone(),
                        )
                    } else {
                        crate::linear::Csc::from(&w.matrix).values
                    };
                    let bits: Vec<_> = values.iter().chain(&w.rhs).map(|v| v.to_bits()).collect();
                    let image = (bits, w.limited);
                    assert_eq!(&image, reference.get_or_insert_with(|| image.clone()));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn repeated_transient_and_jump_matrix_assembly_allocate_nothing() {
        let mut builder = CircuitBuilder::new();
        let rail = builder.node("rail");
        let pad = builder.node("pad");
        builder.capacitor(pad, rail, 1.);
        builder.diode(pad, GROUND, 1e-15, 0.025);
        builder.resistor(rail, GROUND, 10.);
        builder.l2e(SsL2e::new(rail, pad, GROUND, 50., Coupling::Lumped));
        builder.switch(Switch {
            p: rail,
            n: pad,
            control: None,
            on: true,
            ron: 1.,
            roff: 1e12,
            threshold: 0.,
            hysteresis: 0.,
        });
        let c = builder.build().unwrap();
        let x = c.initial();
        let mut workspace = c.workspace.lock().unwrap();
        ALLOCATIONS.set(Some(0));
        for k in 0..32 {
            workspace.stamp(&c, k as f64, &x, Equation::Transient(4., &x));
            workspace.stamp(&c, k as f64, &x, Equation::Jump(&x, &[]));
        }
        assert_eq!(ALLOCATIONS.replace(None), Some(0));
    }
}

#[cfg(test)]
mod norton_conservation_tests {
    use crate::{CircuitBuilder, Config, Method, Result, Simulator, GROUND};

    #[test]
    fn conservation_detects_a_missing_floating_return_injection() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("pad");
        let n = b.node("return");
        b.voltage(p, n, crate::Source::Dc(2.));
        let ground_current = b.voltage(n, GROUND, crate::Source::Dc(3.));
        let port = b.norton_port_between_with_ramp(p, n, None, 1., 0., 1.)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::Trapezoidal,
                initial_step: 1.,
                max_step: 1.,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        sim.set_norton_drive(port, 0., 1.)?;
        // Leave the pad row correct. Only the return-side ledger can see the fault.
        sim.circuit.workspace.lock().unwrap().norton_stamps[port.0].return_row = GROUND;
        sim.step(1.)?;
        assert_eq!(sim.voltage(ground_current), 1.);
        let stats = sim.conservation_stats;
        assert_eq!(stats.r_v, 0.);
        assert!((stats.r_i - (0.75 + 0.25 * (3_f64 / 5.).sqrt())).abs() < 1e-15);
        assert!((stats.r_q - 0.375).abs() < 1e-15);
        assert!((stats.r_e - 0.75).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn misdirected_norton_rhs_is_visible_in_charge_and_energy_residuals() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        let other = b.node("other");
        b.resistor(pad, GROUND, 1.);
        b.resistor(other, GROUND, 1.);
        let bias = b.norton_port(pad, None, 1., 0.)?;
        let ramp = b.norton_port_with_ramp(pad, None, 1., 0., 1.)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::Trapezoidal,
                initial_step: 1.,
                max_step: 1.,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        sim.set_norton_drive(bias, 0., 2.)?;
        sim.set_norton_drive(ramp, 0., 1.)?;
        sim.circuit.workspace.lock().unwrap().norton_stamps[ramp.0].rhs_row = other;
        sim.step(1.)?;
        assert_eq!((sim.voltage(pad), sim.voltage(other)), (2., 1.));

        // The missing injection at the pad is t A. Its integral on the
        // second half-step is 3/8 C, delivered at a constant 2 V.
        let stats = sim.conservation_stats;
        assert_eq!(stats.intervals, 2);
        assert_eq!(stats.r_v, 0.);
        assert!((stats.r_i - (0.75 + 0.25 * (3_f64 / 5.).sqrt())).abs() < 1e-15);
        assert!((stats.r_q - 0.375).abs() < 1e-15);
        assert!((stats.r_e - 0.75).abs() < 1e-15);
        Ok(())
    }
}
