use std::io::Write as _;
use crate::postmortem::{NewtonEvidence, StageFailure, TopFive};
use crate::NortonRamp;
use std::ops::ControlFlow::{self, Break, Continue};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use zams_osdi::SlotClass;
#[path = "hb.rs"]
mod hb;
pub(crate) use hb::continue_from;
#[cfg(test)]
pub(crate) use hb::fft;
pub use hb::{
    qp_zero_drive_iip3, AutoHb, AutoHbDiagnostic, CertifiedQp, EnvelopeOptions, EnvelopeTrace,
    EnvelopeWork, GcroDr, GcroError, HarmonicBalance, HbAdjoint, HbCrossNoisePoint,
    HbFrequencyNoise, HbInputDiagnostic, HbKrylov, HbMismatch, HbMismatchParameter,
    HbMismatchPoint, HbNewtonDiagnostic, HbNewtonFailure, HbNoisePart, HbNoisePoint, HbPacPlan,
    HbPacStats, HbPhaseNoisePoint, HbPnoiseAdjoint, HbPnoiseGradient, HbPowerPoint,
    HbPowerSweepConfig, HbPowerSweepReport, HbRfAdjoint, HbRfGradient, HbSpBand, HbSpFullPoint,
    HbSpPlan, HbSpPoint, HotPortPoint, KrylovWork, LoadPullPoint, QpHarmonicBalance, QpLattice,
    QpOptions, ResonatorPoint, ResonatorReport,
};
#[path = "lti.rs"]
mod lti;
pub use lti::OperatingPointJacobian;
pub use lti::{
    AcDispatchKind, FeedbackBias, NoisePoint, PoleZero, PortPoint, StabilityPoint, XfPoint,
    XfSource, XfTable,
};
#[path = "sens.rs"]
mod sens;
pub(crate) use sens::compensated_sum;
pub use sens::{
    AcMismatch, AcMismatchParameter, AcMismatchPoint, AcMismatchPolar, AcRatioMismatch,
    AcRatioMismatchPoint, DcMismatch, DcMismatchAxis, DcMismatchContribution, DcMismatchDerivative,
    DcMismatchFactor, DcMismatchParameter, DcMismatchProjection, IqImbalance, SensitivityPoint,
    SensitivityTable, StbMetric, StbMismatch, StbMismatchPoint, XfPath,
};
#[path = "sweep.rs"]
mod sweep;
pub use sweep::{AcPoint, AcScale, AcSweep, DcPoint, NestedDcPoint, TransferFunction};

#[path = "circuit/capacitance.rs"]
mod capacitance;
#[path = "circuit/terminal.rs"]
mod terminal;
pub use terminal::{CapLaw, DevicePoint, Mos1Probe, Mos1Sample, Reduction, TerminalCaps};
#[path = "circuit_components.rs"]
mod circuit_components;
pub use circuit_components::{
    BoundaryVeto, BoundaryVetoReason, CircuitComponents, DcBoundary, IslandReport,
};
#[path = "circuit/factors.rs"]
mod factors;
use factors::{CachedLinearLu, CachedNewtonLu, CachedSchur, FactorCaches, LuUpdates};
#[path = "circuit/flux.rs"]
mod flux;
#[path = "circuit_fork.rs"]
mod circuit_fork;
#[path = "circuit_probe.rs"]
mod circuit_probe;
pub use circuit_probe::probe_overrides;
pub(crate) use circuit_probe::ProbeBiases;
#[path = "condense.rs"]
mod condense;
use condense::lanczos3d::{Band, LanczosBlock, ModalPencil};
use condense::reduced::modal::{ModalOptions, ModalPassiveBlock};
#[doc(hidden)]
pub use condense::reduced::PassiveSchur;
pub(crate) use condense::reduced::PASSIVE_BORDER_TAG;
#[path = "tline.rs"]
mod tline;
use tline::Line;
pub(crate) use tline::LineHistory;
pub use tline::{DelayTap, Tline};
#[path = "circuit/derivative.rs"]
mod derivative;
use derivative::{DerivativeGuard, PrescribedRate, RateGuard};
#[path = "diagnosis.rs"]
mod diagnosis;
use diagnosis::Kvl;
pub use diagnosis::{
    ConflictTerm, ConstraintAnalysis, IdealConflict, InitialDcEvidence, SourceLine,
};
#[path = "dc.rs"]
mod dc;
#[path = "circuit/doctor.rs"]
mod doctor;
pub use doctor::{ConvergenceTrace, RecoveryAttempt, Residual, RowId};
#[cfg_attr(
    not(test),
    allow(
        unfulfilled_lint_expectations,
        reason = "the OSDI reduced entry points still expect dead_code"
    )
)]
#[path = "osdi.rs"]
mod osdi;
mod thermal;
pub mod energy;
pub use crate::sparse_lu::ordering::SymbolicCostModel;
pub use crate::tral::{TralArenaStats, TralConfig, TralStats};
use crate::{
    api::{AmsValue, Coupling},
    device::{
        Bjt, Breakdown, DeviceEval, DiodeCapacitance, DiodeCharge, DiodeModel, EvalPoint,
        LocalStamp, MeyerGate, Mos1, NonlinearCapacitor, NonlinearDiode, PowerLaw,
    },
    driver_breaks::Drivers,
    error,
    linear::{
        all_rows, Backend, DenseScratch, Factorization, JumpSolve, Matrix, Metrics, RankPolicy,
        DENSE_MAX,
    },
    PortReports, Result, SsL2e,
};
pub(crate) use osdi::TralImage;
pub(crate) use osdi::{is_fatal_osdi_error, native_error, Bsim};
pub use osdi::{
    DeckModelCache, MosOperatingPoint, NewtonTiming, PelgromMismatch, PelgromParameter,
};
use osdi::{Libraries, Native};
use std::{collections::BTreeMap, sync::Arc, time::Instant};
pub use thermal::{ThermalAudit, ThermalStatus};
pub(crate) const SPICE_STORAGE_REFERENCE: f64 = 1e-14;
pub(crate) const DEVICE_CHARGE_FLOOR: f64 = 1e-18;
const THERMAL_X_ATOL: f64 = 1e-4; // K
const THERMAL_F_ATOL: f64 = 1e-9; // W
const THERMAL_Q_FLOOR: f64 = 1e-20; // J, including algebraic thermal rows

fn thermal_energy_tolerance(cth: f64) -> f64 {
    if cth.is_finite() {
        (cth * THERMAL_X_ATOL).max(THERMAL_Q_FLOOR)
    } else {
        THERMAL_Q_FLOOR
    }
}
const THERMAL_TRUST_RADIUS: f64 = 10.; // K
pub(crate) const JUNCTION_STEP: f64 = 0.2; // V

// Bound every layout's voltage range by the range of all actual updates,
// including ground. Extra current and thermal rows can only widen it.
#[derive(Debug, Default)]
pub(crate) struct PredictionRange {
    lo: f64,
    hi: f64,
}

impl PredictionRange {
    #[inline]
    pub(crate) fn include(&mut self, delta: f64) {
        // min/max alone would silently discard a NaN.
        self.lo = self.lo.min(delta);
        self.hi = if delta.is_finite() {
            self.hi.max(delta)
        } else {
            f64::INFINITY
        };
    }

    pub(crate) fn merge(&mut self, other: &Self) {
        self.lo = self.lo.min(other.lo);
        self.hi = self.hi.max(other.hi);
    }

    fn within_limit(&self) -> bool {
        self.hi - self.lo <= JUNCTION_STEP
    }
}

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

/// Relative time tolerance shared by source corners, projections and print samples.
pub const SOURCE_SNAP_REL: f64 = 8. * f64::EPSILON;

#[derive(Clone, Copy, Debug)]
enum SourceLimit {
    Dc,
    Normal,
    Incoming { start: f64, end: f64, onset: Option<f64> },
    OutgoingPwl(f64),
}

impl SourceLimit {
    // Return the time for the segment's slope and the exact boundary level.
    // Independent wraps can round to one stop alongside an unrelated corner.
    fn pwl_sample(self, source: &Source, t: f64) -> Option<(f64, f64)> {
        let Source::RepeatingPwl(p) = source else { return None };
        match self {
            Self::Incoming { start, end, .. } => {
                let (wrap, _) = p.reset_level(end)?;
                (start < wrap && wrap <= t).then(|| (wrap.next_down(), p.points.last().unwrap().1))
            }
            Self::OutgoingPwl(start) if t == start => p.reset_level(t).map(|(_, v)| (t, v)),
            _ => None,
        }
    }
}

#[derive(Clone, Debug)]
pub enum Source {
    Dc(f64),
    Pwl(Vec<(f64, f64)>),
    RepeatingPwl(RepeatingPwl),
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
    /// Whether this drive repeats from the shooting start time onward.
    pub fn repeats(&self, start: f64, period: f64) -> bool {
        match self {
            Source::Dc(_) => true,
            Source::Analytic(w) => w.repeats(start, period),
            Source::RepeatingPwl(p) => {
                start >= p.points[p.repeat].0 && whole_cycles(period / p.period)
            }
            Source::Pulse(p) => {
                p.lo == p.hi || start >= p.periodic_start() && whole_cycles(period / p.period)
            }
            Source::Pwl(points) => {
                let value = self.value(start);
                points
                    .iter()
                    .filter(|(t, _)| *t > start)
                    .all(|(_, v)| *v == value)
            }
        }
    }

    fn min_edge_time_before(&self, stop: f64) -> f64 {
        match self {
            Self::Pwl(points) | Self::RepeatingPwl(RepeatingPwl { points, .. }) => points
                .windows(2)
                .take_while(|w| w[0].0 < stop)
                .filter(|w| w[0].1 != w[1].1 && w[1].0 > w[0].0)
                .map(|w| w[1].0 - w[0].0)
                .fold(f64::INFINITY, f64::min),
            Self::Pulse(p) if p.lo != p.hi && p.delay < stop => {
                // Match the first falling corner in PulseWaveform::points.
                if p.delay + (p.rise + p.width) < stop {
                    p.rise.min(p.fall)
                } else {
                    p.rise
                }
            }
            _ => f64::INFINITY,
        }
    }

    pub fn value(&self, t: f64) -> f64 {
        match self {
            Self::Dc(v) => *v,
            Self::Analytic(w) => w.sample(t).0,
            Self::Pwl(p) => pwl_value(p, t),
            Self::RepeatingPwl(p) => p.value(t),
            Self::Pulse(p) => pwl_value(&p.points(t), t),
        }
    }
    fn slope(&self, t: f64) -> f64 {
        match self {
            Self::Dc(_) => 0.,
            Self::Analytic(w) => w.sample(t).1,
            Self::Pwl(p) => pwl_slope(p, t),
            Self::RepeatingPwl(p) => pwl_slope(&p.segment(t).0, t),
            Self::Pulse(p) => pwl_slope(&p.points(t), t),
        }
    }
    fn next_periodic_break(&self, t: f64) -> Option<f64> {
        match self {
            Self::Pulse(p) => p.next_break(t),
            Self::RepeatingPwl(p) => p.next_break(t),
            _ => None,
        }
    }
    fn valid(&self) -> bool {
        match self {
            Self::Dc(v) => v.is_finite(),
            Self::Analytic(_) | Self::RepeatingPwl(_) => true,
            Self::Pulse(p) => p.valid(),
            Self::Pwl(p) => {
                !p.is_empty()
                    && p.iter()
                        .all(|(t, v)| t.is_finite() && *t >= 0. && v.is_finite())
                    && p.windows(2).all(|w| w[0].0 <= w[1].0)
            }
        }
    }
}

/// A validated PWL with a nonempty repeating suffix. Keep the original knots
/// so evaluating a late cycle never requires replaying earlier cycles.
#[derive(Clone, Debug)]
pub struct RepeatingPwl {
    pub(crate) points: Vec<(f64, f64)>,
    pub(crate) repeat: usize,
    // Compute before adding TD to avoid losing low bits to the delay.
    pub(crate) period: f64,
}

impl RepeatingPwl {
    fn end(&self) -> f64 {
        self.points.last().unwrap().0
    }

    // Use the same absolute knot times for interpolation and breakpoints.
    // Repeated addition, or reducing t with %, can miss a represented corner.
    fn segment(&self, t: f64) -> ([(f64, f64); 2], bool) {
        let end = self.end();
        let period = self.period;
        let (points, cycle) = if t < end {
            (&self.points[..], 0.)
        } else {
            let mut k = ((t - end) / period).floor();
            if k > 0. && k.mul_add(period, end) > t {
                k -= 1.;
            } else if (k + 1.).mul_add(period, end) <= t {
                k += 1.;
            }
            (&self.points[self.repeat..], k + 1.)
        };
        let shift = |(time, value): (f64, f64)| {
            let time = if cycle > 0. && time == points[0].0 {
                (cycle - 1.).mul_add(period, end)
            } else {
                cycle.mul_add(period, time)
            };
            (time, value)
        };
        let i = points.partition_point(|&p| shift(p).0 <= t);
        let a = shift(points[i.saturating_sub(1)]);
        let b = shift(points[i.min(points.len() - 1)]);
        ([a, b], cycle > 0. && i == 1)
    }

    fn value(&self, t: f64) -> f64 {
        let (segment, first) = self.segment(t);
        // The last specified level owns the exact endpoint. The outgoing
        // segment starts at the repeat level even if the two levels differ.
        if first && t == segment[0].0 {
            return self.points.last().unwrap().1;
        }
        pwl_value(&segment, t)
    }

    fn reset_level(&self, t: f64) -> Option<(f64, f64)> {
        let level = self.points[self.repeat].1;
        if level == self.points.last().unwrap().1 || t < self.end() {
            return None;
        }
        let (segment, first) = self.segment(t);
        // A caller can resume at a stop snapped just past the wrap. Project
        // onto the outgoing segment without changing ordinary point samples.
        let wrap = segment[0].0;
        (first && t - wrap <= SOURCE_SNAP_REL * t).then(|| (wrap, pwl_value(&segment, t)))
    }

    pub(crate) fn next_break(&self, t: f64) -> Option<f64> {
        let ([_, (next, _)], _) = self.segment(t);
        (next.is_finite() && next > t).then_some(next)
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
    /// Resolve trailing SPICE3 defaults once the transient window is bound.
    pub fn from_spice(values: &[f64], step: f64, stop: f64) -> Result<Self> {
        if !(2..=7).contains(&values.len()) {
            return Err(error(
                "expected two to seven PULSE parameters (V1 V2 TD TR TF PW PER)",
            ));
        }
        let mut args = [0., 0., 0., step, step, stop, stop];
        args[..values.len()].copy_from_slice(values);
        let [lo, hi, delay, rise, fall, width, period] = args;

        if rise < 0. {
            return Err(error("rise time (TR) must be nonnegative"));
        }
        if fall < 0. {
            return Err(error("fall time (TF) must be nonnegative"));
        }
        if period <= 0. {
            return Err(error("period (PER) must be positive"));
        }
        if width < 0. {
            return Err(error("pulse width (PW) must be nonnegative"));
        }

        let rise = if rise == 0. { step } else { rise };
        let fall = if fall == 0. { step } else { fall };
        // An omitted period cannot repeat inside the window. Allow a
        // one-shot to finish beyond TSTOP without truncating its high level.
        let period = if values.len() < 7 {
            period.max(rise + width + fall)
        } else {
            Self::period_for_window(delay, rise, fall, width, period, stop)
        };
        let pulse = Self {
            lo,
            hi,
            delay,
            rise,
            fall,
            width,
            period,
        };
        if !pulse.valid() {
            return Err(error("invalid PULSE timing or levels"));
        }
        Ok(pulse)
    }

    /// A PULSE used as a single ramp can have a trailing edge that
    /// overlaps the next cycle. Only extend that unused cycle when the
    /// transient ends on the first rise, strictly before any repetition.
    pub fn period_for_window(
        delay: f64,
        rise: f64,
        fall: f64,
        width: f64,
        period: f64,
        stop: f64,
    ) -> f64 {
        if width <= period && period > 0. && stop <= delay + rise && stop < delay + period {
            period.max(rise + width + fall)
        } else {
            period
        }
    }

    // Decimal TR, PW and TF are rounded separately, then added. When the
    // fall fills the period, use the same restart for both the last knot
    // and jump detection. Keep a genuinely interrupted ramp distinct.
    fn fall_end(&self) -> f64 {
        let high = self.rise + self.width;
        let end = high + self.fall;
        if self.period.is_finite()
            && high < self.period
            && (end - self.period).abs() <= 4. * f64::EPSILON * self.period
        {
            self.period
        } else {
            end
        }
    }

    fn active_duration(&self) -> f64 {
        self.fall_end().min(self.period)
    }

    fn periodic_start(&self) -> f64 {
        // A delay inside the preceding low plateau is just a phase shift.
        self.delay - (self.period - self.active_duration())
    }

    pub(crate) fn valid(&self) -> bool {
        self.lo.is_finite()
            && self.hi.is_finite()
            && self.delay.is_finite()
            && self.rise.is_finite()
            && self.fall.is_finite()
            && self.width.is_finite()
            && self.rise > 0.
            && self.fall > 0.
            && self.width >= 0.
            && self.period.is_finite()
            && self.period > 0.
    }

    fn points(&self, t: f64) -> [(f64, f64); 5] {
        let cycle_start = |cycle: f64| cycle.mul_add(self.period, self.delay);
        let mut k = if t < self.delay + self.period {
            0.
        } else {
            (t - self.delay).div_euclid(self.period).max(0.)
        };
        // Division can round to the adjacent cycle at a represented edge.
        if k > 0. && cycle_start(k) > t {
            k -= 1.;
        } else if cycle_start(k + 1.) <= t {
            k += 1.;
        }
        // The first cycle also covers a one-shot with an infinite period.
        let start = if k == 0. { self.delay } else { cycle_start(k) };
        let next = cycle_start(k + 1.);
        let high = self.rise + self.width;
        // Preserve the slope if the period cuts through either ramp.
        let peak = if self.rise > self.period {
            self.lo + (self.hi - self.lo) * (self.period / self.rise)
        } else {
            self.hi
        };
        let end = self.fall_end();
        let last = if high < self.period && end > self.period {
            self.hi + (self.lo - self.hi) * ((self.period - high) / self.fall)
        } else {
            self.lo
        };
        let edge = |offset: f64| {
            if offset >= self.period {
                next
            } else {
                (start + offset).min(next)
            }
        };
        [
            (start, self.lo),
            (edge(self.rise), peak),
            (edge(high), self.hi),
            (edge(end), last),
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
    // Interpolation can turn a stored -0.0 into +0.0 at a knot or on a hold.
    if t == a || v.to_bits() == w.to_bits() {
        return v;
    }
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
// ngspice prefixes flattened voltage sources with the element type.
// Prefer a literal branch name whenever one exists.
fn resolve_branch(branches: &BTreeMap<String, Node>, name: &str) -> Option<Node> {
    let name = name.to_ascii_lowercase();
    branches
        .get(&name)
        .or_else(|| {
            let path = name.strip_prefix("v.")?;
            let (parent, source) = path.rsplit_once('.')?;
            if parent.starts_with('x') && source.starts_with('v') {
                branches.get(path)
            } else {
                None
            }
        })
        .copied()
}

impl Switch {
    pub(crate) fn discrete_control(&self) -> Option<(Node, Node)> {
        self.control.filter(|_| self.hysteresis >= 0.)
    }

    fn needs_change(&self, x: &[f64]) -> bool {
        self.discrete_control().is_some_and(|(p, n)| {
            let v = voltage(x, p) - voltage(x, n);
            if self.on {
                v < self.threshold - self.hysteresis
            } else {
                v > self.threshold + self.hysteresis
            }
        })
    }

    pub(crate) fn default_roff(gmin: f64) -> f64 {
        if gmin > 0. {
            gmin.recip()
        } else {
            1e12
        }
    }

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
        pins: [Node; 2],
        has_flicker: bool,
        gmin_caps: [f64; 2],
        junctions: std::ops::Range<usize>,
        resistors: std::ops::Range<usize>,
    },
}

#[derive(Clone, Debug)]
struct Diode {
    charge_device: Option<usize>,
    diffusion_only: bool,
    gmin_cap: f64,
    kf: f64,
    af: f64,
    series_resistor: Option<usize>,
    breakdown: Option<Breakdown>,
    cap_scale: Option<Box<crate::device::DepletionScale>>,
    area: f64,
    level_one: bool,
    nominal_is: f64,
    nominal_vt: f64,
    log_is_scale: f64,
    p: Node,
    n: Node,
    // Aggregate IS identifies the assembled branch in cache fingerprints.
    isat: f64,
    unit_isat: f64,
    copies: f64,
    vt: f64,
    vcrit: f64,
}
/// Structural properties used by Newton, factor caching, and quiescence proofs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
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

#[derive(Clone, Copy)]
pub(crate) struct ChargeKnee {
    pub(crate) terminals: [Node; 2],
    voltage: f64,
    rising: bool,
}

/// Quantity compared across a discrete predicate in a derivative law.
#[derive(Clone, Copy, Debug)]
pub enum DerivativeLaw {
    /// The private rate row owns the charge or flux allowance.
    Argument(Node),
    Current,
    Voltage,
}

// A behavioral derivative has two private unknowns, z = argument and
// y = dz/dt. Its storage is in row y, column z. The gain converts the
// private rate to the current or voltage contributed by the source.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Derivative {
    state: Node,
    rate: Node,
    pub(crate) flux: bool,
    pub(crate) gain: f64,
}

#[derive(Clone, Debug)]
struct ChargeModel {
    derivatives: Vec<Derivative>,
    derivative_outputs: BTreeMap<usize, Vec<usize>>,
    kind: Vec<StorageKind>,
    // Rows whose entire storage consists of multiple linear capacitors.
    shared_caps: Vec<bool>,
    // Only allocated when some branch history stencils are redundant.
    history_caps: Option<Vec<(Node, Node, f64)>>,
    has_diffusion: bool,
    switched_diffusion: Vec<Node>,
    diffusion_rows: Vec<bool>,
    corners: Vec<(Node, Node, f64)>,
    lin: Matrix,
    floating_plate: Vec<bool>,
    delta_newton: bool,
    sparse_linear_rows: Option<u64>,
    diagonal_charge: Option<Box<[f64]>>,
    pat: Matrix,
    atol: Vec<f64>,
}

fn invalid_matrix_entry(kind: &str, i: Node, j: Node, v: f64, dim: usize) -> String {
    format!(
        "invalid device parameter or node: {kind} entry ({}, {}) value={v} dim={dim}",
        i.0, j.0
    )
}

fn assemble_linear<const CHARGE: bool>(
    dim: usize,
    entries: Vec<(Node, Node, f64)>,
) -> Result<Matrix> {
    assemble_entries::<CHARGE>(dim, entries, std::iter::empty())
}

fn assemble_entries<const CHARGE: bool>(
    dim: usize,
    entries: Vec<(Node, Node, f64)>,
    structural: impl Iterator<Item = (Node, Node, f64)>,
) -> Result<Matrix> {
    let kind = if CHARGE { "capacitance" } else { "conductance" };
    // CSC of the transpose gives Matrix its sorted rows. Only capacitance
    // uses compensation. Conductance must match successive Matrix::add.
    let triplets = entries
        .into_iter()
        .map(|term| (term, false))
        .chain(structural.map(|term| (term, true)))
        .filter_map(|((i, j, v), keep_zero)| {
            if (i != GROUND && i.0 >= dim) || (j != GROUND && j.0 >= dim) || !v.is_finite() {
                return Some(Err(error(invalid_matrix_entry(kind, i, j, v, dim))));
            }
            (i != GROUND && j != GROUND && (v != 0. || keep_zero)).then_some(Ok((j.0, i.0, v)))
        })
        .collect::<Result<Vec<_>>>()?;
    if triplets.is_empty() {
        return Ok(Matrix::new(dim));
    }
    let (pattern, values) = crate::sparse_lu::CscPattern::from_triplets::<CHARGE>(dim, &triplets);
    drop(triplets);
    // Keep both large linear matrices in CSR for repeated sweeps.
    let packed = values.len() >= crate::linear::CHUNK_ROWS;
    Ok(Matrix::from_transposed_csc(pattern, values, packed))
}

impl ChargeModel {
    // A grounded capacitor bank needs just one contiguous multiply per
    // populated row. Reserve zero for empty rows, whose CSR sum is -0.
    // Keep explicit zeros, floating plates and coupled rows on the
    // ordinary product path.
    fn diagonal(lin: &Matrix, floating: &[bool]) -> Option<Box<[f64]>> {
        if lin.nnz() <= lin.dim() / 2 || lin.nnz() > lin.dim() || floating.contains(&true) {
            return None;
        }
        (0..lin.dim())
            .map(|i| match lin.row(i) {
                [] => Some(0.),
                &[(j, c)] if j == i && c != 0. => Some(c),
                _ => None,
            })
            .collect()
    }

    // A small native circuit often has only one explicit load capacitor.
    // Empty rows contribute no subtraction and their charge is the signed
    // identity of the same floating-point sum used by linear_row.
    fn sparse_rows(lin: &Matrix) -> Option<u64> {
        let n = lin.dim();
        if n > u64::BITS as usize || lin.nnz() > n / 2 {
            return None;
        }
        Some(
            (0..n)
                .filter(|&i| !lin.row(i).is_empty())
                .fold(0, |bits, i| bits | (1 << i)),
        )
    }

    fn for_each_linear_row(mut rows: u64, mut visit: impl FnMut(usize)) {
        while rows != 0 {
            visit(rows.trailing_zeros() as usize);
            rows &= rows - 1;
        }
    }

    // A long C row can accumulate more error than the eight-epsilon
    // allowance in native_balanced. In delta Newton the error is amplified
    // by 1/h at a corner. Sum those rows with compensation, and scale the
    // same rounded Q once in both Newton and the accepted history. Linear
    // solves use absolute voltages and keep their ordered matrix product.
    fn sum_plate(&self, i: usize) -> bool {
        self.floating_plate[i] || (self.delta_newton && self.lin.row(i).len() > 8)
    }

    fn linear_row(&self, i: usize, x: &[f64]) -> f64 {
        let row = self.lin.row(i);
        if !self.floating_plate[i] && (!self.delta_newton || row.len() <= 8) {
            return row.iter().map(|&(j, v)| v * x[j]).sum();
        }
        // Floating plates have no shunt. Use voltage differences there so
        // a common-mode shift injects no charge.
        let mut sum = 0.;
        let mut tail = 0.;
        for &(j, a) in row {
            let voltage = if self.floating_plate[i] {
                if i == j {
                    continue;
                }
                x[j] - x[i]
            } else {
                x[j]
            };
            let (next, low) = crate::linear::two_sum(sum, a * voltage);
            sum = next;
            tail += low;
        }
        sum + tail
    }

    // Trailing native equations often have no linear charge at all. An
    // empty floating plate still uses the compensated sum's +0 identity.
    fn linear_prefix(&self) -> usize {
        (0..self.lin.dim())
            .rposition(|i| self.floating_plate[i] || !self.lin.row_is_empty(i))
            .map_or(0, |i| i + 1)
    }

    fn linear_chunk(&self, start: usize, prefix: usize, x: &[f64], out: &mut [f64]) {
        let n = prefix.saturating_sub(start).min(out.len());
        let (rows, empty) = out.split_at_mut(n);
        for (i, dst) in rows.iter_mut().enumerate() {
            *dst = self.linear_row(start + i, x);
        }
        empty.fill(-0.);
    }

    // Match the sampled plate law in every delta-form Newton path.
    // Other rows retain the per-term scaling and subtraction order.
    fn subtract_linear(&self, i: usize, x: &[f64], k: f64, b: &mut f64) {
        if self.sum_plate(i) {
            *b -= k * self.linear_row(i, x);
        } else {
            for &(j, c) in self.lin.row(i) {
                *b -= k * c * x[j];
            }
        }
    }

    fn map_linear(
        &self,
        x: &[f64],
        workers: usize,
        out: &mut [f64],
        map: impl Fn(usize, f64) -> Result<f64> + Sync,
    ) -> Result<()> {
        const ROWS: usize = 4 * crate::linear::CHUNK_ROWS;
        debug_assert_eq!(out.len(), self.lin.dim());
        crate::linear::parallel_jobs(
            out.chunks_mut(ROWS).enumerate(),
            self.lin.product_workers(workers),
            |(chunk, rows)| {
                for (index, value) in rows.iter_mut().enumerate() {
                    let i = chunk * ROWS + index;
                    *value = map(i, self.linear_row(i, x))?;
                }
                Ok(())
            },
        )
    }

    fn linear_into(&self, x: &[f64], workers: usize, q: &mut Vec<f64>) -> Result<()> {
        q.resize(self.lin.dim(), 0.);
        self.fill_linear(x, workers, q)
    }

    fn fill_linear(&self, x: &[f64], workers: usize, q: &mut [f64]) -> Result<()> {
        if let Some(diagonal) = &self.diagonal_charge {
            for ((dst, &c), &v) in q.iter_mut().zip(diagonal.iter()).zip(x) {
                *dst = if c == 0. { -0. } else { c * v };
            }
            Ok(())
        } else if let Some(rows) = self.sparse_linear_rows {
            q.fill(std::iter::empty::<f64>().sum());
            Self::for_each_linear_row(rows, |i| q[i] = self.linear_row(i, x));
            Ok(())
        } else {
            self.map_linear(x, workers, q, |_, value| Ok(value))
        }
    }

    fn subtract_rows(&self, x: &[f64], k: f64, rhs: &mut [f64], workers: usize) -> Result<()> {
        if let Some(rows) = self.sparse_linear_rows {
            Self::for_each_linear_row(rows, |i| self.subtract_linear(i, x, k, &mut rhs[i]));
            return Ok(());
        }
        crate::linear::parallel_chunks(
            rhs,
            4 * crate::linear::CHUNK_ROWS,
            self.lin.product_workers(workers),
            |start, rows| {
                for (offset, b) in rows.iter_mut().enumerate() {
                    self.subtract_linear(start + offset, x, k, b);
                }
            },
        )
    }
}

// Linear two-terminal stamps have already been reduced in card order. Bind
// the two sorted rows to the final CSR pattern in one pass. Store G-only
// coordinates in the full reset image, and pair G and C at every reactive
// slot so repeated stages need only one stream of coefficients.
//
// A reactive slot is static if no other stamp can write to it. Its value is
// always base + kC, so a linear stage never needs its base restored. The
// remaining, dynamic slots reload G after the mutable stamps have run. Both
// kinds stay in one CSR-ordered stream.
#[derive(Debug)]
struct RcStamp {
    base: Vec<f64>,
    slots: Vec<usize>,
    gc: Vec<(f64, f64)>,
    // Number of static reactive slots.
    static_count: usize,
    // Indices of the dynamic slots in `slots`.
    dynamic: Vec<usize>,
    // Every entry except the static slots. Empty if there are none.
    restore: Vec<usize>,
}

impl RcStamp {
    fn bind(pattern: &Matrix, g: &Matrix, c: &Matrix) -> Self {
        let mut base = vec![0.; pattern.nnz()];
        let nnz = c.nnz();
        let mut slots = Vec::with_capacity(nnz);
        let mut gc = Vec::with_capacity(nnz);
        for i in 0..pattern.dim() {
            let mut conductance = g.row(i).iter().peekable();
            let mut charge = c.row(i).iter().peekable();
            for slot in pattern.row_slots(i) {
                let col = pattern.column_at(slot);
                if let Some(&(_, value)) = conductance.next_if(|e| e.0 == col) {
                    base[slot] = value;
                }
                if let Some(&(_, value)) = charge.next_if(|e| e.0 == col) {
                    slots.push(slot);
                    gc.push((base[slot], value));
                }
            }
            debug_assert!(conductance.next().is_none() && charge.next().is_none());
        }
        let dynamic = (0..slots.len()).collect();
        Self {
            base,
            slots,
            gc,
            static_count: 0,
            dynamic,
            restore: Vec::new(),
        }
    }

    // Until this call every slot counts as dynamic, which is always safe.
    fn separate_static(&mut self, shared: impl IntoIterator<Item = usize>) {
        let mut mask = vec![false; self.base.len()];
        for slot in shared {
            mask[slot] = true;
        }
        self.dynamic.retain(|&i| mask[self.slots[i]]);
        self.static_count = self.slots.len() - self.dynamic.len();
        self.restore.clear();
        if self.static_count != 0 {
            mask.fill(true);
            for &slot in &self.slots {
                mask[slot] = false;
            }
            for &i in &self.dynamic {
                mask[self.slots[i]] = true;
            }
            self.restore
                .extend(mask.iter().enumerate().filter_map(|(i, &m)| m.then_some(i)));
        }
    }

    // `deferred` promises that reload_dynamic and an assignment of G + kC
    // to every reactive slot follow before the matrix is read.
    fn restore_base(&self, entries: &mut [(usize, f64)], deferred: bool) {
        // Indirect writes only pay off if they skip most of the matrix.
        if deferred && 2 * self.static_count > entries.len() {
            for &slot in &self.restore {
                entries[slot].1 = self.base[slot];
            }
        } else {
            for (v, &base) in entries.iter_mut().zip(&self.base) {
                v.1 = base;
            }
        }
    }

    fn reload_dynamic(&mut self, entries: &[(usize, f64)]) {
        for &i in &self.dynamic {
            self.gc[i].0 = entries[self.slots[i]].1;
        }
    }

    fn stamp(
        &self,
        entries: &mut [(usize, f64)],
        workers: usize,
        update: impl Fn(&mut f64, f64, f64) + Sync,
    ) -> Result<()> {
        stamp_slots(entries, &self.slots, &self.gc, workers, |v, &(g, c)| {
            update(&mut v.1, g, c);
        })
    }

    fn capacitance(&self) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.slots.iter().zip(&self.gc).map(|(&s, &(_, c))| (s, c))
    }
}

// CSR and mapped CSC slots are unique and strictly increasing. Split at
// their destinations so no worker reduction can change the rounding order.
fn stamp_slots<T: Send, V: Sync>(
    entries: &mut [T],
    slots: &[usize],
    values: &[V],
    workers: usize,
    stamp: impl Fn(&mut T, &V) + Sync,
) -> Result<()> {
    const BLOCK: usize = 4 * crate::linear::CHUNK_CSC;
    debug_assert_eq!(slots.len(), values.len());
    let mut tail = entries;
    let mut start = 0;
    let jobs = slots
        .chunks(BLOCK)
        .zip(values.chunks(BLOCK))
        .map(|(indices, terms)| {
            let end = indices.last().unwrap() + 1;
            let (part, rest) = std::mem::take(&mut tail).split_at_mut(end - start);
            tail = rest;
            let offset = std::mem::replace(&mut start, end);
            (part, offset, indices, terms)
        });
    crate::linear::parallel_jobs(jobs, workers, |(part, offset, indices, terms)| {
        // Dense extracted blocks need no indirect loads in the inner loop.
        let first = indices[0] - offset;
        if part.len() - first == terms.len() {
            for (dst, value) in part[first..].iter_mut().zip(terms) {
                stamp(dst, value);
            }
        } else {
            for (&dst, value) in indices.iter().zip(terms) {
                stamp(&mut part[dst - offset], value);
            }
        }
        Ok(())
    })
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
    fn can_bend_ramp(&self) -> bool {
        self.0.has_nonlinear_resist()
            && (self.0.is_time_invariant() || self.0.behavioral_source().is_some())
    }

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
struct SmoothCurrent(
    Node,
    Node,
    Arc<dyn Fn(f64, SourceLimit) -> (f64, Option<f64>) + Send + Sync>,
);
impl SmoothCurrent {
    fn sample_with_slope(&self, t: f64, limit: SourceLimit) -> (f64, f64) {
        let (value, slope) = (self.2)(t, limit);
        // Only differentiated jump equations need the slope of a rate.
        // As for time-dependent devices, use a right stencil when the
        // expression supplies its first derivative but no curvature.
        let slope = slope.unwrap_or_else(|| {
            let h = (t + t.abs().max(1e-12) * f64::EPSILON.cbrt()) - t;
            let near = (self.2)(t + h, limit).0;
            let far = (self.2)(t + 2. * h, limit).0;
            (4. * (near - value) - (far - value)) / (2. * h)
        });
        (value, slope)
    }
}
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
    pub fixed_cap: Option<f64>,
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
    noise_kelvin: f64,
    conductance_index: usize,
}

/// Reference temperature for RF noise factors and the default port temperature.
pub const RF_T0_K: f64 = 290.;

fn check_port_temperature(kelvin: f64) -> Result<()> {
    if !kelvin.is_finite() || kelvin < 0. {
        return Err(error("RF noisetemp_k must be finite and >= 0 Kelvin"));
    }
    Ok(())
}

impl RfPort {
    fn inv_root(self) -> f64 {
        self.z0.sqrt().recip()
    }
}

#[derive(Clone, Debug)]
enum ChargeLaw {
    Linear(f64),
    Table(Arc<crate::TabulatedPassive>),
}

#[derive(Clone, Debug)]
struct JfetIc {
    device: usize,
    jfet: Arc<crate::device::jfet::Jfet>,
    terminal: usize,
    volts: f64,
}

impl JfetIc {
    fn nodes(&self) -> [Node; 2] {
        let nodes = self.jfet.nodes();
        [nodes[1], nodes[self.terminal]]
    }
}

/// A flattened capacitor voltage override and the branch it initializes.
#[derive(Clone, Debug)]
pub struct CapacitorIc {
    /// Zero-based ordinal among all SPICE capacitors, including tables.
    pub ordinal: usize,
    pub name: String,
    pub p: Node,
    pub n: Node,
    pub volts: f64,
    law: ChargeLaw,
}

impl CapacitorIc {
    /// Fingerprint the resolved Q(V) law, independent of the voltage override.
    pub fn charge_law_fingerprint(&self) -> Result<u64> {
        let mut digest = crate::fingerprint::Digest::new();
        match &self.law {
            ChargeLaw::Linear(c) => {
                digest.bytes(b"LinearQ");
                digest.word(c.to_bits());
            }
            ChargeLaw::Table(table) => {
                digest.bytes(b"TableQ");
                digest.word(
                    table
                        .checkpoint_fingerprint()
                        .ok_or_else(|| error("capacitor charge law has no portable fingerprint"))?,
                );
            }
        }
        Ok(digest.0)
    }
}

/// Series resistance stamps for the selected solve. A single SPICE deck
/// can request several analyses with different matrix requirements.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SeriesBranchMode {
    /// Protect nonlinear terminals and blocking junctions in transient circuits.
    #[default]
    Standard,
    /// Keep the driven HB conductance stamp for finite diode contacts.
    HarmonicBalance,
    /// Protect reverse junction currents at the operating point.
    Dc,
    /// Also preserve weak returns in AC, transfer and noise Jacobians.
    SmallSignal,
}

#[derive(Default)]
pub struct CircuitBuilder {
    observations: ObservationRegistry,
    probe_stiff_links: bool,
    die: thermal::Die,
    tlines: Vec<Line>,
    delay_taps: Vec<DelayTap>,
    channels: Vec<crate::passive::Channel>,
    pub(crate) tran_stop: Option<f64>,
    pub(crate) lumped_channels: Vec<crate::passive::Channel>,
    pub(crate) lumped_states: usize,
    controlled_sources: usize,
    pub(crate) event_bindings: Vec<crate::vams::EventBinding>,
    pub(crate) transitions: Vec<crate::vams::Transition>,
    norton_ports: Vec<NortonPort>,
    rf_ports: Vec<RfPort>,
    tolerances: Option<[f64; 3]>,
    sim_limits: Option<[f64; 2]>,
    pub(crate) gmin: Option<f64>,
    pub(crate) rshunt: Option<f64>,
    pub(crate) cshunt: Option<f64>,
    shunt_exclusions: std::collections::BTreeSet<Node>,
    pub(crate) defw: Option<f64>,
    pub(crate) resistor_offsets_per_side: bool,
    pub(crate) itl1: Option<usize>,
    libraries: Libraries,
    arenas: Vec<zams_osdi::OsdiArena>,
    pub(crate) tnom: Option<f64>,
    pub(crate) temp_c: Option<f64>,
    // During hierarchy expansion temp_c follows the current instance.
    // Thermal noise defaults to the circuit temperature after expansion.
    pub(crate) circuit_temp_c: Option<f64>,
    // Device registration returns an index. Report the first error at build.
    invalid_device: Option<crate::api::AmsError>,
    // Retain the original resistance until build knows the final matrix dimension.
    invalid_resistor: Option<(usize, Option<SourceLine>)>,
    invalid_ic: Option<crate::api::AmsError>,
    pub(crate) branches: BTreeMap<String, Node>,
    pub(crate) branch_controls: Vec<(crate::netlist::BranchControl, String, Option<SourceLine>)>,
    kvl: Vec<Kvl>,
    origins: diagnosis::Origins,
    ic_nodes: Vec<Node>,
    osdi_ic_nodes: BTreeMap<String, Node>,
    private_nodes: Vec<Node>,
    auxiliary_rows: Vec<Node>,
    difference_inputs: BTreeMap<Node, [Node; 2]>,
    pub(crate) nodeset: BTreeMap<String, f64>,
    pub(crate) initial_conditions: Vec<(String, f64, Option<SourceLine>)>,
    capacitor_ic: Vec<CapacitorIc>,
    jfet_ic: Vec<JfetIc>,
    names: crate::names::Nodes,
    init: Vec<f64>,
    g: Vec<(Node, Node, f64)>,
    sens_devices: sens::Devices,
    resistors: Vec<(Node, Node, f64)>,
    resistor_noise_streams: Vec<u64>,
    pub(crate) series_branch_mode: SeriesBranchMode,
    // (resistor, linear branch, first conductance triplet) for small floating links.
    stiff_links: Vec<(usize, usize, usize)>,
    resistor_branches: BTreeMap<usize, Node>,
    resistor_temperatures: BTreeMap<usize, f64>,
    resistor_models: BTreeMap<usize, crate::ResistorNoise>,
    inductors: Vec<(Node, Node, Node, f64)>,
    capacitors: Vec<(Node, Node, f64)>,
    has_negative_capacitance: bool,
    linear_branches: Vec<(Node, Node, Node, Node, f64)>,
    q: Vec<(Node, Node, f64)>,
    named_sources: BTreeMap<String, NamedSource>,
    sources: Vec<(Node, Node, Source)>,
    // Optional DC operating bias of an otherwise time-varying source.
    source_bias: Vec<Option<f64>>,
    diode_charge_count: usize,
    external_devices: Vec<usize>,
    windings: Vec<(Node, Node, f64)>,
    ideal_turns: BTreeMap<Node, (Node, f64)>,
    nport_origin: Option<(String, SourceLine)>,
    diodes: Vec<Diode>,
    diode_instances: Vec<DiodeInstance>,
    bjts: Vec<Arc<Bjt>>,
    jfets: Vec<Arc<crate::device::jfet::Jfet>>,
    charge_devices: Vec<(String, usize, usize)>,
    devices: Vec<Device>,
    mos1_group: Vec<(usize, Arc<Mos1>)>,
    damping_devices: Vec<usize>,
    smooth: Vec<SmoothCurrent>,
    prescribed_rates: Vec<PrescribedRate>,
    current_jumps: Vec<f64>,
    periodic_current_jumps: std::collections::BTreeSet<usize>,
    rate_guards: Vec<RateGuard>,
    derivative_guards: Vec<DerivativeGuard>,
    stepped_voltages: Vec<(Node, Node, Node)>,
    linearize_sources: bool,
    drivers: Vec<SsL2e>,
    switches: Vec<Switch>,
    switch_branches: BTreeMap<usize, Node>,
    caps: Vec<(Node, Node)>,
    voltage_terminals: Vec<Node>,
    diffusion_nodes: Vec<Node>,
    charge_atol: BTreeMap<Node, f64>,
    derivatives: Vec<Derivative>,
    derivative_outputs: BTreeMap<usize, Vec<usize>>,
}

// Keep the resistor prefix of the transient laws and its keys in stamp order.
fn flicker_resistors(
    models: &BTreeMap<usize, crate::ResistorNoise>,
) -> impl Iterator<Item = usize> + '_ {
    models
        .iter()
        .filter_map(|(&i, m)| (m.enabled && m.kf != 0.).then_some(i))
}

// White resistor keys are even. Flicker has its own draw namespace, so
// the adjacent odd key is free there even for circuits with OSDI sources.
fn ticer_flicker_key(white: u64) -> u64 {
    white | 1
}

// A qualified path wins. Within that path the final node identifier may
// itself contain literal dots or percent signs.
fn resolve_probe(names: &crate::names::Nodes, name: &str) -> Option<Node> {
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

    pub(crate) fn reserve_spice(
        &mut self,
        counts: &crate::netlist::SpiceCounts,
        branch_switch: bool,
    ) {
        let kvl = counts.voltages + counts.inductors + counts.vcvs;
        let branches = kvl + if branch_switch { counts.switches } else { 0 };
        // Estimate one new voltage node per primitive. Nodes and branches
        // still share init and receive their row only at first use.
        self.init.reserve(counts.elements + branches);
        self.kvl.reserve(kvl);
        self.voltage_terminals.reserve(2 * counts.voltages);
        self.sources.reserve(counts.voltages + counts.currents);

        // A conductance stamps one quad. KVL stamps two linear branches
        // and four entries, plus the control term for a VCVS.
        let conductances = counts.resistors + counts.vccs;
        self.linear_branches
            .reserve(conductances + 2 * kvl + counts.vcvs);
        self.g.reserve(4 * (conductances + kvl) + 2 * counts.vcvs);
        self.q.reserve(4 * counts.capacitors + counts.inductors);
        self.resistors.reserve(counts.resistors);
        self.inductors.reserve(counts.inductors);
        self.capacitors.reserve(counts.capacitors);
        self.caps.reserve(counts.capacitors);
        self.switches.reserve(counts.switches);
        self.diodes.reserve(counts.diodes);
        self.diode_instances.reserve(counts.diodes);
        self.bjts.reserve(counts.bjts);
        self.devices.reserve(counts.bjts + counts.jfets + counts.mos);
        self.damping_devices.reserve(counts.bjts + counts.jfets + counts.mos);
        self.sens_devices
            .reserve(counts.elements - counts.bjts - counts.resistors - counts.capacitors);
    }

    pub(crate) const DEFAULT_GMIN: f64 = 1e-12;
    const DC_SERIES_LIMIT: f64 = 0.1;
    // At a one-volt common mode, an ulp of terminal voltage divided
    // by R can exceed the 1 pA Newton floor even above one microohm.
    const NONLINEAR_SERIES_LIMIT: f64 = f64::EPSILON / 1e-12;
    const DEFAULT_SIM_LIMITS: [f64; 2] = [1e-28, 0.];
    pub(crate) const DEFAULT_NEWTON_TOLERANCES: [f64; 3] = [1e-4, 1e-12, 1e-6];

    pub fn set_osdi_limits(&mut self, epsmin: f64, ini_lim: f64) -> Result<()> {
        if !epsmin.is_finite() || epsmin <= 0. || !ini_lim.is_finite() {
            return Err(error("invalid epsmin or iniLim"));
        }
        self.sim_limits = Some([epsmin, ini_lim]);
        Ok(())
    }

    /// Effective Newton tolerances before assembly, in RELTOL, ABSTOL, VNTOL order.
    pub fn newton_tolerances(&self) -> [f64; 3] {
        self.tolerances.unwrap_or(Self::DEFAULT_NEWTON_TOLERANCES)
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
            self.origins.unknowns.record(row, source);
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

    /// Reserve extraction storage without allocating any unknowns.
    pub fn reserve_rc(&mut self, nodes: usize, r: usize, c: usize) {
        self.init.reserve(nodes);
        self.resistors.reserve(r);
        self.capacitors.reserve(c);
        self.caps.reserve(c);
        self.linear_branches.reserve(r);
        self.g.reserve(4 * r);
        self.q.reserve(4 * c);
    }
    pub fn share_names(&mut self, arena: Arc<crate::NameArena>) {
        self.names.share(arena);
    }
    pub fn node(&mut self, name: &str) -> Node {
        if name == "0" || name.eq_ignore_ascii_case("gnd") {
            return GROUND;
        }
        let folded;
        let key = if name.bytes().any(|b| b.is_ascii_uppercase()) {
            folded = name.to_ascii_lowercase();
            &folded
        } else {
            name
        };
        if let Some(&n) = self.names.get(key) {
            return n;
        }
        let node = Node(self.init.len());
        self.init.push(0.);
        self.names.bind(key, node);
        node
    }
    /// Allocate a voltage unknown outside the SPICE namespace.
    pub fn private_node(&mut self) -> Node {
        let node = self.branch();
        self.private_nodes.push(node);
        node
    }

    /// A named terminal introduced by instrumentation can share the original
    /// node's RSHUNT and CSHUNT instead of receiving its own pair.
    pub fn exclude_from_shunts(&mut self, node: Node) {
        self.shunt_exclusions.insert(node);
    }

    /// Look up an existing voltage terminal without allocating an unknown.
    pub fn probe_node(&self, name: &str) -> Option<Node> {
        let n = resolve_probe(&self.names, name)?;
        if n != GROUND {
            self.observations.observe(n.0);
        }
        Some(n)
    }

    /// Look up an exact existing voltage terminal without escaping fallback.
    pub fn existing_node(&self, name: &str) -> Option<Node> {
        let name = name.to_ascii_lowercase();
        if matches!(name.as_str(), "0" | "gnd") {
            Some(GROUND)
        } else {
            self.names.get(&name).copied()
        }
    }

    /// Resolve a branch that has already been stamped.
    pub fn lookup_branch(&self, name: &str) -> Result<Node> {
        resolve_branch(&self.branches, name)
            .ok_or_else(|| error(format!("unknown controlling branch {name}")))
    }

    /// Hint a node voltage for cold DC solves only. The last hint wins.
    /// Build resolves the terminal and gives explicit .ic values precedence.
    pub fn nodeset(&mut self, name: &str, value: f64) {
        self.nodeset.insert(name.to_ascii_lowercase(), value);
    }

    /// Seed a voltage or branch current for startup. Invalid seeds are
    /// reported by build, even if a later assignment replaces the value.
    pub fn ic(&mut self, n: Node, v: f64) {
        if let Some(slot) = self.init.get_mut(n.0) {
            if v.is_finite() {
                *slot = v;
                return;
            }
        }
        self.invalid_ic.get_or_insert_with(|| {
            if n == GROUND {
                return error("cannot initialize ground");
            }
            if n.0 >= self.init.len() {
                return error(format!("unknown initial condition row {}", n.0));
            }
            let name = self
                .names
                .iter()
                .chain(self.branches.iter().map(|(k, n)| (k.as_str(), n)))
                .find(|(_, row)| **row == n)
                .map_or_else(
                    || format!("row={}", n.0),
                    |(name, _)| format!("{name}: row={}", n.0),
                );
            error(format!("non-finite initial condition for {name} value={v}"))
        });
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

    /// Allocate a private argument z = x[p] - x[n] for a ddt stamp.
    /// Retain the operands for roundoff when the difference is small.
    pub fn aux_difference(&mut self, p: Node, n: Node) -> Node {
        let z = self.aux_unknown();
        if p != GROUND && n != GROUND && self.valid_port_pair(p, n) {
            self.difference_inputs.insert(z, [p, n]);
        }
        z
    }

    /// Allocate the argument and rate of a behavioral derivative together.
    /// A voltage output differentiates flux, a current output charge.
    pub fn derivative_pair(
        &mut self,
        outputs: [Node; 2],
        flux: bool,
        gain: f64,
        difference: Option<(Node, Node)>,
    ) -> [Node; 2] {
        let state = match difference {
            Some((p, n)) => self.aux_difference(p, n),
            None => self.aux_unknown(),
        };
        let rate = self.aux_unknown();
        let gain = gain.abs();
        let gain = if gain.is_finite() { gain } else { 1. };
        let index = self.derivatives.len();
        self.derivatives.push(Derivative {
            state,
            rate,
            flux,
            gain,
        });
        // A zero multiplier leaves the equations intact, but neither
        // private unknown contributes to the output error.
        if gain != 0. {
            for output in outputs.into_iter().filter(|&node| node != GROUND) {
                self.derivative_outputs
                    .entry(output.0)
                    .or_default()
                    .push(index);
            }
            self.charge_atol(rate, DEVICE_CHARGE_FLOOR / gain);
        }
        [state, rate]
    }

    fn branch(&mut self) -> Node {
        self.init.push(0.);
        Node(self.init.len() - 1)
    }
    fn quad(p: Node, n: Node, c: Node, d: Node, v: f64) -> [(Node, Node, f64); 4] {
        [(p, c, v), (p, d, -v), (n, c, -v), (n, d, v)]
    }
    /// Keep a current unknown for every eligible sub-microohm wire.
    pub fn probe_stiff_links(&mut self) {
        self.probe_stiff_links = true;
    }
    pub fn resistor_count(&self) -> usize {
        self.resistors.len()
    }

    /// Bind streams only after a transient-noise TICER replacement. Surviving
    /// cards retain their qualified identity. The reduced graph has exactly
    /// one conductance per unordered pair of qualified terminal names.
    pub fn bind_ticer_noise_streams(&mut self, mesh_start: usize) -> Result<()> {
        fn stream(domain: &[u8], names: &[&str], suffix: &[u64]) -> u64 {
            let mut id = crate::fingerprint::Digest::new();
            id.bytes(domain);
            for name in names {
                id.bytes(name.as_bytes());
            }
            id.words(suffix);
            // Keep the low even counters for other primitive devices and
            // the odd counters for descriptor sources.
            (crate::noise::mix(id.0) | (1 << 63)) & !1
        }

        let mut keys = vec![0; self.resistors.len()];
        for (name, device) in &self.sens_devices {
            if let sens::Device::Resistor(i, ..) = device {
                keys[*i] = stream(b"card", &[name], &[]);
            }
        }
        let mut names = vec![""; self.init.len()];
        for (name, &node) in self.names.iter() {
            names[node.0] = name;
        }
        let terminal = |n: Node| if n == GROUND { "0" } else { names[n.0] };
        let mut copies = BTreeMap::new();
        for (i, &(p, n, r)) in self.resistors.iter().enumerate() {
            if keys[i] != 0 {
                continue;
            }
            let (a, b) = (terminal(p), terminal(n));
            let pair = [a.min(b), a.max(b)];
            keys[i] = if i >= mesh_start {
                stream(b"mesh", &pair, &[])
            } else {
                // Unnamed device-internal stamps may have identical parallel
                // copies. Number only the copies of that same branch.
                let copy = copies.entry((pair, r.to_bits())).or_insert(0);
                *copy += 1;
                stream(b"internal", &pair, &[r.to_bits(), *copy])
            };
        }
        // Check the final counters, including any collisions after masking.
        // Preserve stamp order in the table used for scattering.
        let mut sorted = Vec::with_capacity(keys.len() + self.resistor_models.len());
        sorted.extend_from_slice(&keys);
        sorted.extend(flicker_resistors(&self.resistor_models).map(|i| ticer_flicker_key(keys[i])));
        sorted.sort_unstable();
        if let Some(pair) = sorted.windows(2).find(|pair| pair[0] == pair[1]) {
            return Err(error(format!(
                "duplicate TICER noise stream key {:#x}",
                pair[0]
            )));
        }
        self.resistor_noise_streams = keys;
        Ok(())
    }

    pub fn resistor(&mut self, p: Node, n: Node, r: f64) {
        self.resistor_with_source(p, n, r, None);
    }
    pub(crate) fn resistor_with_source(
        &mut self,
        p: Node,
        n: Node,
        r: f64,
        source: Option<&SourceLine>,
    ) {
        let index = self.resistors.len();
        self.resistors.push((p, n, r));
        let g = Self::conductance(r);
        if !r.is_finite() || r <= 0. || !g.is_finite() {
            self.invalid_resistor
                .get_or_insert_with(|| (index, source.cloned()));
            return;
        }
        let limit = match self.series_branch_mode {
            SeriesBranchMode::SmallSignal => 1e-3,
            // Across a floating supply even 0.1 S can lose picoampere
            // returns at line voltages. Screen the terminals below.
            SeriesBranchMode::Standard | SeriesBranchMode::HarmonicBalance => 10.,
            SeriesBranchMode::Dc => Self::DC_SERIES_LIMIT,
        };
        if r <= limit && p != GROUND && n != GROUND && self.valid_port_pair(p, n) {
            // Nonlinear terminals may be registered later.
            self.stiff_links
                .push((index, self.linear_branches.len(), self.g.len()));
        }
        self.stamp_vccs(p, n, p, n, g);
    }

    // Ideal branches in a loop leave a circulating current undetermined.
    // Keep a spanning forest of exact shorts. Parallel jumpers share current
    // equally (including reversed cards), and a self-loop carries no current.
    fn constrain_jumper_loops(&mut self) {
        let jumpers: Vec<_> = self
            .resistor_branches
            .iter()
            .filter_map(|(&i, &row)| {
                let (p, n, r) = self.resistors[i];
                (r == 0.).then_some((p, n, row))
            })
            .collect();
        if jumpers.is_empty() {
            return;
        }
        let dim = self.init.len();
        let mut sets = circuit_components::Components::new(dim + 1);
        let mut link = |p: Node, n: Node| {
            let (a, b) = (p.0.min(dim), n.0.min(dim));
            let redundant = sets.root(a) == sets.root(b);
            sets.join(a, b);
            redundant
        };
        // An inductor imposes zero volts at DC. Series resistor rows
        // also use KVL, but only the exact jumpers below impose a short.
        for &(p, n, ..) in &self.inductors {
            link(p, n);
        }
        for law in &self.kvl {
            if law.is_voltage_source {
                let (_, _, p, n, _) = self.linear_branches[law.voltage_term];
                link(p, n);
            }
        }
        let mut parallel = BTreeMap::new();
        for (p, n, row) in jumpers {
            let key = (p.min(n), p.max(n));
            let sign = if p < n { 1. } else { -1. };
            if link(p, n) {
                if let Some(&(peer, orientation)) = parallel.get(&key) {
                    self.stamp_vccs(row, GROUND, row, GROUND, -1.);
                    self.stamp_vccs(row, GROUND, peer, GROUND, sign * orientation);
                } else {
                    // Retain the legacy tie-break only on a redundant chord.
                    self.stamp_vccs(row, GROUND, row, GROUND, -1e-12);
                }
            }
            parallel.insert(key, (row, sign));
        }
    }

    fn weak_return_links(&self, junctions: Option<&std::collections::BTreeSet<Node>>) -> Vec<bool> {
        // Only a diagonal conductance can mask a return in the same KCL row.
        // Compare separate stamps: subtracting the link from the assembled
        // diagonal would itself lose a picosiemens return. Device derivatives
        // that are unknown until bias cannot establish a strong return here.
        let mut incident = vec![Vec::new(); self.init.len()];
        let mut load = vec![0.; self.init.len()];
        let mut links = self.stiff_links.iter().peekable();
        for (term, &(p, n, c, d, g)) in self.linear_branches.iter().enumerate() {
            if links.next_if(|&&(_, t, _)| t == term).is_some() {
                incident[p.0].push(term);
                incident[n.0].push(term);
            } else if p != n && c != d {
                for node in [p, n] {
                    if (node == c || node == d) && node.0 < load.len() {
                        load[node.0] += g.abs();
                    }
                }
            }
        }
        let g = |term: usize| self.linear_branches[term].4;
        // A rounded lead drop can swamp the reverse current through RS.
        // Follow the current through series ammeters and windings as well.
        // These already have current rows, so keep them out of the
        // conductance comparison below.
        let contacts = junctions.map(|pins| {
            let mut remaining: Vec<_> = incident.iter().map(Vec::len).collect();
            let mut through = BTreeMap::<Node, Vec<usize>>::new();
            for law in &self.kvl {
                let (_, _, p, n, _) = self.linear_branches[law.voltage_term];
                let series = law.control_term.is_none()
                    && law
                        .source
                        .is_none_or(|i| matches!(self.sources[i].2, Source::Dc(0.)))
                    && p != GROUND
                    && n != GROUND
                    && self.valid_port_pair(p, n);
                for pin in [p, n] {
                    if pin.0 < remaining.len() {
                        remaining[pin.0] += 1;
                        if series {
                            through.entry(pin).or_default().push(law.voltage_term);
                        }
                    }
                }
            }
            let mut reached = vec![false; self.linear_branches.len()];
            let mut pending: Vec<_> = pins
                .iter()
                .copied()
                .filter(|n| n.0 < incident.len())
                .collect();
            while let Some(pin) = pending.pop() {
                let leads = incident[pin.0]
                    .iter()
                    .filter(|&&t| g(t) >= Self::DC_SERIES_LIMIT.recip());
                for &term in leads.chain(through.get(&pin).into_iter().flatten()) {
                    if reached[term] {
                        continue;
                    }
                    reached[term] = true;
                    let (_, _, p, n, _) = self.linear_branches[term];
                    let next = if p == pin { n } else { p };
                    // Several diode legs can drain through one common lead.
                    // Continue only once all but one path are accounted for.
                    remaining[next.0] -= 1;
                    if remaining[next.0] == 1 && load[next.0] == 0. {
                        pending.push(next);
                    }
                }
            }
            reached
        });
        for terms in &mut incident {
            terms.sort_unstable_by(|&a, &b| g(a).total_cmp(&g(b)));
        }
        // Once a link uses a current row it no longer contributes to either
        // diagonal. Recheck both ends to protect a series chain all the way
        // back to a strong return. Comparable mesh neighbours stop the walk.
        let mut promote = vec![false; self.linear_branches.len()];
        let mut pending: Vec<_> = (0..incident.len()).collect();
        while let Some(i) = pending.pop() {
            let terms = &mut incident[i];
            let Some(term) = std::iter::from_fn(|| terms.pop()).find(|&t| !promote[t]) else {
                continue;
            };
            while terms.last().is_some_and(|&t| promote[t]) {
                terms.pop();
            }
            // Only the largest link can dominate. The next largest bounds
            // the competition from the remaining links, even at a mesh hub.
            let other = load[i] + terms.last().map_or(0., |&t| g(t));
            // In a transient, retain a series contact even with a finite
            // shunt. Peel chains of small resistors, stopping at a mesh
            // with competing low-resistance paths on both ends.
            let series = self.series_branch_mode == SeriesBranchMode::Standard
                && terms.last().is_none_or(|&t| g(t) < Self::DC_SERIES_LIMIT.recip());
            if series || g(term) >= 1e9 * other {
                promote[term] = true;
                let (p, n, ..) = self.linear_branches[term];
                pending.extend([p.0, n.0]);
            } else {
                terms.push(term);
            }
        }
        if let Some(contacts) = contacts {
            for (link, contact) in promote.iter_mut().zip(contacts) {
                *link &= contact;
            }
        }
        promote
    }

    fn stamp_stiff_links(&mut self) {
        if self.stiff_links.is_empty() {
            return;
        }
        let weak = (self.series_branch_mode == SeriesBranchMode::SmallSignal)
            .then(|| self.weak_return_links(None));
        // A nonlinear terminal couples the link into the HB Krylov product.
        // Subtracting two megasiemens terms there can swamp the correction
        // even when the time-domain residual uses the voltage difference.
        let mut terminals = std::collections::BTreeSet::new();
        if weak.is_none() {
            for d in &self.devices {
                if d.0.has_nonlinear_resist() || d.0.has_nonlinear_charge() {
                    terminals.extend(d.0.nodes().iter().copied());
                }
            }
            // A static junction has no separate charge device.
            if self.series_branch_mode == SeriesBranchMode::Dc {
                for d in self.diodes.iter().filter(|d| d.area > 0.) {
                    terminals.extend([d.p, d.n]);
                }
            }
        }
        // The source-current update test accounts for cancellation on
        // the supply row itself. Behind a series feed, a milliohm link
        // can lose picoamps at bus voltages without appearing on that row.
        // Follow series feeds without crossing ground or treating a
        // grounded zero-volt current probe as a supply.
        let mut rails = std::collections::BTreeSet::new();
        let mut mos_feeds = std::collections::BTreeSet::new();
        let mut drains = std::collections::BTreeSet::new();
        let supply = self.init.len();
        let mut feeds = None;
        if self.series_branch_mode == SeriesBranchMode::Standard
            && !terminals.is_empty()
            && !self.voltage_terminals.is_empty()
        {
            let mut paths = circuit_components::Components::new(supply + 1);
            for &(p, n, _) in &self.resistors {
                if p.0 < supply && n.0 < supply {
                    paths.join(p.0, n.0);
                }
            }
            for law in &self.kvl {
                let (_, _, p, n, _) = self.linear_branches[law.voltage_term];
                if p.0 < supply && n.0 < supply {
                    paths.join(p.0, n.0);
                } else if let (Some(src), Some((pin, _))) =
                    (law.source, circuit_components::grounded_rail(p, n))
                {
                    rails.insert(pin);
                    if pin.0 < supply && !matches!(self.sources[src].2, Source::Dc(0.)) {
                        paths.join(supply, pin.0);
                    }
                }
            }
            // In a half-bridge the high-side channel can bias the low-side
            // drain even through off-state leakage. Protect the intervening
            // lead only. Joining channels into paths would turn source
            // returns into supply feeds and propagate through other devices.
            let rail = paths.root(supply);
            for (_, mos) in &self.mos1_group {
                let [d, _, s, _] = mos.terminals;
                if d.0 < supply && s.0 < supply {
                    let (drain_fed, source_fed) =
                        (paths.root(d.0) == rail, paths.root(s.0) == rail);
                    if drain_fed != source_fed {
                        mos_feeds.insert(if drain_fed { s } else { d });
                    }
                }
            }
            if !mos_feeds.is_empty() {
                drains.extend(self.mos1_group.iter().map(|(_, m)| m.terminals[0]));
            }
            feeds = Some(paths);
        }
        let mut supply_link = |p: Node, n: Node| {
            p.0 < supply
                && n.0 < supply
                && !rails.contains(&p)
                && !rails.contains(&n)
                && feeds.as_mut().is_some_and(|paths| {
                    paths.root(p.0) == paths.root(supply)
                        || mos_feeds.contains(&p) && drains.contains(&n)
                        || mos_feeds.contains(&n) && drains.contains(&p)
                })
        };
        // Even a static divider can lose the reverse leakage across a
        // small RS. Use the DC limit there, and protect larger links
        // when an open switch or a winding can remove the return.
        // Match both intrinsic RS and an equivalent external R card.
        let mut junctions = std::collections::BTreeSet::new();
        let mut blocking = std::collections::BTreeSet::new();
        let mut floating = std::collections::BTreeSet::new();
        let standard_links = matches!(
            self.series_branch_mode,
            SeriesBranchMode::Standard | SeriesBranchMode::HarmonicBalance
        );
        if standard_links && !self.diodes.is_empty() {
            for d in self.diodes.iter().filter(|d| d.area > 0.) {
                if self.series_branch_mode == SeriesBranchMode::Standard {
                    junctions.extend([d.p, d.n]);
                    // RS moves d.p to a private node. The external anode
                    // remains a contact even if other devices share it.
                    if let Some(i) = d.series_resistor {
                        let anode = self.resistors[i].0;
                        junctions.insert(anode);
                        // A floating clamp can see a common-mode slew
                        // across an inductive cut. Keep its RS current
                        // explicit so the differentiated KCL need not
                        // recover leakage from two voltage rates.
                        if anode != GROUND && d.n != GROUND && !self.inductors.is_empty() {
                            floating.insert(d.p);
                        }
                    }
                }
                if d.charge_device.is_none() || d.diffusion_only {
                    blocking.extend([d.p, d.n]);
                }
            }
            // In a bridge the source can float when both legs turn off.
            // A link on the opposite source terminal sees the same weak
            // common-mode return, even without line inductance.
            for &[p, n] in self.voltage_terminals.as_chunks::<2>().0 {
                if p != GROUND && n != GROUND && (blocking.contains(&p) || blocking.contains(&n)) {
                    floating.extend([p, n]);
                }
            }
        }
        // Skip the grid walk unless a junction can enter it directly
        // or through a series branch. A grounded supply ends the walk.
        let touches = |p, n| junctions.contains(&p) || junctions.contains(&n);
        let contacts = (!junctions.is_empty()
            && self.stiff_links.iter().any(|&(i, ..)| {
                let r = self.resistors[i].2;
                r > 1e-6 && r <= Self::DC_SERIES_LIMIT
            })
            && (self.stiff_links.iter().any(|&(i, ..)| {
                let (p, n, r) = self.resistors[i];
                r <= Self::DC_SERIES_LIMIT && touches(p, n)
            }) || self.kvl.iter().any(|law| {
                let (_, _, p, n, _) = self.linear_branches[law.voltage_term];
                p != GROUND && n != GROUND && touches(p, n)
            })))
        .then(|| self.weak_return_links(Some(&junctions)));
        // A DC current source sets the current at a passive leaf. Above 1 µΩ
        // keep the one-hop KCL sum in dc::Leaf for static current drives.
        // At or below 1 µΩ the explicit branch rule still applies.
        let mut injected = BTreeMap::new();
        if self.series_branch_mode == SeriesBranchMode::Standard
            && !self.probe_stiff_links
            && !terminals.is_empty()
            && self.kvl.is_empty()
            && self.q.is_empty()
            && self.arenas.is_empty()
            && self.diodes.is_empty()
            && self.switches.is_empty()
            && self.smooth.is_empty()
            && self.controlled_sources == 0
            && self.sources.iter().all(|(_, _, s)| matches!(s, Source::Dc(_)))
        {
            for pin in self.sources.iter().flat_map(|&(p, n, _)| [p, n]) {
                if pin != GROUND && !terminals.contains(&pin) {
                    injected.insert(pin, 0);
                }
            }
            for pin in self.linear_branches.iter().flat_map(|&(p, n, ..)| [p, n]) {
                if let Some(degree) = injected.get_mut(&pin) {
                    *degree += 1;
                }
            }
        }
        for (index, term, start) in std::mem::take(&mut self.stiff_links) {
            let (p, n, r) = self.resistors[index];
            let nonlinear = terminals.contains(&p) || terminals.contains(&n);
            let promote = match &weak {
                Some(links) => self.probe_stiff_links || links[term],
                None if (r <= Self::NONLINEAR_SERIES_LIMIT
                    || r <= Self::DC_SERIES_LIMIT && supply_link(p, n))
                    && nonlinear
                    && injected.get(&p) != Some(&1)
                    && injected.get(&n) != Some(&1) =>
                {
                    true
                }
                // Probing passive wires must leave ordinary RC grids nodal for AMG.
                None if r <= 1e-6 => self.probe_stiff_links || nonlinear,
                None if !standard_links => nonlinear,
                None => {
                    floating.contains(&p)
                        || floating.contains(&n)
                        || contacts.as_ref().is_some_and(|links| links[term])
                        || r <= 1.
                            && (!self.inductors.is_empty() || !self.switches.is_empty())
                            && (blocking.contains(&p) || blocking.contains(&n))
                }
            };
            if !promote {
                continue;
            }
            // As for a stiff diode series resistance, solve Vp - Vn - R I = 0.
            // Reuse the conductance stamp for -R I so other branches retain
            // their indices and summation order.
            let row = self.branch_kvl(p, n, None, None);
            self.kvl.last_mut().unwrap().control_term = Some(term);
            self.linear_branches[term] = (row, GROUND, row, GROUND, -r);
            self.g[start..start + 4].copy_from_slice(&Self::quad(row, GROUND, row, GROUND, -r));
            self.resistor_branches.insert(index, row);
        }
    }
    // Preserve the signed limiting value for the build diagnostic without
    // performing a division by zero while collecting invalid cards.
    fn conductance(r: f64) -> f64 {
        if r == 0. {
            f64::INFINITY.copysign(r)
        } else {
            r.recip()
        }
    }
    pub(crate) fn allocated_terminals(&self, p: Node, n: Node) -> bool {
        [p, n].iter().all(|&v| v == GROUND || v.0 < self.init.len())
    }
    pub(crate) fn valid_port_pair(&self, p: Node, n: Node) -> bool {
        p != n && self.allocated_terminals(p, n)
    }

    /// Register a differential power-wave port and return its zero-based sweep index.
    /// The open-circuit DC voltage is V(p) - V(n), and `z0` is real and in ohms.
    /// Its Norton equivalent loads every analysis. Scalar noise sweeps include
    /// the 290 K termination. Power-wave covariance includes only DUT noise.
    pub fn rf_port(&mut self, p: Node, n: Node, z0: f64, dc: f64) -> Result<usize> {
        self.rf_port_at(p, n, z0, dc, RF_T0_K)
    }

    /// As [Self::rf_port], with a noise temperature in Kelvin. Zero silences
    /// the termination without changing the impedance or bias.
    pub fn rf_port_at(
        &mut self,
        p: Node,
        n: Node,
        z0: f64,
        dc: f64,
        noise_kelvin: f64,
    ) -> Result<usize> {
        check_port_temperature(noise_kelvin)?;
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
            noise_kelvin,
            conductance_index: self.linear_branches.len(),
        });
        self.stamp_vccs(p, n, p, n, z0.recip());
        self.current(n, p, Source::Dc(dc / z0));
        Ok(index)
    }

    /// An unselected port terminates the DUT inside the measured reference planes.
    pub fn rf_termination(&mut self, p: Node, n: Node, z0: f64, kelvin: f64) -> Result<()> {
        check_port_temperature(kelvin)?;
        self.record_resistor_temperature(kelvin);
        self.resistor(p, n, z0);
        Ok(())
    }

    /// Stamp each public voltage unknown once, excluding private model rows.
    pub fn add_cmin(&mut self, farads: f64) -> usize {
        let mut nodes: Vec<_> = self
            .names
            .values()
            .copied()
            .filter(|n| *n != GROUND && !self.die.nodes.contains(n))
            .collect();
        nodes.sort_unstable();
        nodes.dedup();
        for &n in &nodes {
            self.capacitor(n, GROUND, farads);
        }
        nodes.len()
    }

    /// Zero capacitance and shorted terminals contribute no charge or storage.
    /// Signed capacitors on distinct terminals require a positive semidefinite
    /// linear capacitance matrix at build time.
    pub fn capacitor(&mut self, p: Node, n: Node, c: f64) {
        self.stamp_capacitor(p, n, c);
    }
    /// Add a capacitor and optionally seed V(p) - V(n), holding n fixed
    /// unless p is ground. An open or shorted capacitor accepts only a
    /// missing or zero initial voltage and leaves both nodes unchanged.
    pub fn capacitor_ic(
        &mut self,
        p: Node,
        n: Node,
        c: f64,
        ic: impl Into<Option<f64>>,
    ) -> Result<()> {
        if !self.allocated_terminals(p, n) || !c.is_finite() || (p == n && c < 0.) {
            return Err(error("invalid capacitor terminals or capacitance"));
        }
        let ic = ic.into();
        if ic.is_some_and(|v| !v.is_finite() || (v != 0. && (c == 0. || p == n))) {
            return Err(error("invalid capacitor initial voltage"));
        }
        if c == 0. || p == n {
            return Ok(());
        }
        if let Some(v) = ic {
            let (node, value) = if p == GROUND {
                (n, -v)
            } else {
                (p, voltage(&self.init, n) + v)
            };
            if !value.is_finite() {
                return Err(error("non-finite capacitor initial condition"));
            }
            self.ic(node, value);
        }
        self.stamp_capacitor(p, n, c);
        Ok(())
    }
    pub(crate) fn record_capacitor_ic(
        &mut self,
        p: Node,
        n: Node,
        c: f64,
        (ordinal, name, volts): (usize, &str, f64),
    ) {
        self.capacitor_ic.push(CapacitorIc {
            ordinal,
            name: name.to_owned(),
            p,
            n,
            volts,
            law: ChargeLaw::Linear(c),
        });
    }
    pub(crate) fn tabulated_passive(
        &mut self,
        device: crate::TabulatedPassive,
        ic: Option<(usize, &str, f64)>,
    ) -> usize {
        let device = Arc::new(device);
        if let Some((ordinal, name, volts)) = ic {
            self.capacitor_ic.push(CapacitorIc {
                ordinal,
                name: name.to_owned(),
                p: device.nodes()[0],
                n: device.nodes()[1],
                volts,
                law: ChargeLaw::Table(device.clone()),
            });
        }
        self.register_device(None, device, false)
    }
    // Netlist sensitivity registration needs to know whether a slot was added.
    pub(crate) fn stamp_capacitor(&mut self, p: Node, n: Node, c: f64) -> bool {
        if !c.is_finite() {
            // Preserve signed infinities for the matrix entry diagnostic.
            self.q.push((p, p, c));
            return false;
        }
        if c < 0. {
            if p == n {
                let node = capacitance::node_name(&self.names, p);
                self.invalid_device.get_or_insert_with(|| {
                    error(format!(
                        "invalid device parameter: negative capacitance {c:e} F on shorted node {node}"
                    ))
                });
                return false;
            }
            self.has_negative_capacitance = true;
        }
        if c == 0. || p == n {
            // Retain only unresolved terminals for the final dimension check.
            if !self.allocated_terminals(p, n) {
                self.q.push((p, n, 0.));
            }
            return false;
        }
        self.q.extend(Self::quad(p, n, p, n, c));
        self.capacitors.push((p, n, c));
        self.caps.push((p, n));
        true
    }
    pub(crate) fn semiconductor_capacitor(&mut self, p: Node, n: Node, c: f64) -> bool {
        if c == 0. && p != n {
            // A zero effective area and perimeter store no charge. Keep the
            // element index for parameter sensitivity without adding a storage row.
            self.capacitors.push((p, n, c));
            true
        } else {
            self.stamp_capacitor(p, n, c)
        }
    }
    pub fn vccs(&mut self, p: Node, n: Node, c: Node, d: Node, g: f64) {
        self.controlled_sources += 1;
        self.stamp_vccs(p, n, c, d, g);
    }
    fn stamp_vccs(&mut self, p: Node, n: Node, c: Node, d: Node, g: f64) {
        self.linear_branches.push((p, n, c, d, g));
        self.g.extend(Self::quad(p, n, c, d, g))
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
            is_voltage_source: source.is_some() || control.is_some(),
            control_term: control.map(|_| start + 1),
            source,
        });
        b
    }
    pub fn vcvs(&mut self, p: Node, n: Node, c: Node, d: Node, gain: f64) -> Node {
        self.controlled_sources += 1;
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
        self.q.push((b, b, -l));
        b
    }
    /// Bind an elaborated linear flux law to an ordinary winding.
    pub fn named_inductor(&mut self, name: &str, p: Node, n: Node, l: f64) -> Result<Node> {
        let key = self.available_source_name(name)?;
        let branch = self.inductor(p, n, l);
        self.branches.insert(key, branch);
        Ok(branch)
    }

    /// Bind a K card to two winding currents. Validate all pairs before
    /// adding the symmetric off-diagonal terms to the linear flux matrix.
    pub fn mutual_inductance(
        &mut self,
        name: &str,
        branches: (Node, Node),
        inductances: (f64, f64),
        k: f64,
    ) {
        self.record_sens_mutual(name, branches, inductances, k);
        let m = k * inductances.0.sqrt() * inductances.1.sqrt();
        self.windings.push((branches.0, branches.1, m));
        if k.abs() == 1. {
            // Orient each ideal group towards earlier branches. Its lowest
            // numbered winding retains the flux equation, even for cyclic K cards.
            let ((p, s), (lp, ls)) = if branches.0 < branches.1 {
                (branches, inductances)
            } else {
                ((branches.1, branches.0), (inductances.1, inductances.0))
            };
            self.ideal_turns
                .entry(s)
                .or_insert((p, k * ls.sqrt() / lp.sqrt()));
        }
    }

    /// Set the explicit DC bias of the next independent source. Its waveform
    /// still supplies transient values, including the initial value.
    pub fn set_next_source_bias(&mut self, value: f64) -> Result<()> {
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
        self.dependent_voltage_with_offset(name, p, n, 0.)
    }

    /// Keep a constant behavioral voltage in the KVL law without making
    /// the branch an independently sweepable source.
    pub fn dependent_voltage_with_offset(&mut self, name: &str, p: Node, n: Node, offset: f64) -> Result<Node> {
        let key = self.available_source_name(name)?;
        let branch = self.voltage(p, n, Source::Dc(offset));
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

    /// Record the first scattering device for analysis-specific diagnostics.
    pub fn record_nport(&mut self, name: &str, site: &SourceLine) {
        self.nport_origin
            .get_or_insert_with(|| (name.to_owned(), site.clone()));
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
                !self.allocated_terminals(p, n)
                    || !z0.is_finite()
                    || z0 <= 0.
                    || !z0.recip().is_finite()
            })
        {
            return Err(error(
                "expected one pair of allocated terminals and a positive finite reference impedance per scattering port",
            ));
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

    pub(crate) fn scattering_port(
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
        if p == n {
            // A short enforces a + b = 0. Keep the wave in the coupled
            // model, but inject no current into the common terminal.
            self.vccs(a, GROUND, a, GROUND, 1.);
            return a;
        }
        self.vccs(p, n, a, GROUND, current_gain);
        self.vccs(p, n, p, n, -1. / z0);
        self.vccs(a, GROUND, a, GROUND, 1.);
        self.vccs(a, GROUND, p, n, -voltage_gain);
        a
    }

    pub(crate) fn add_channel(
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
        roff.unwrap_or_else(|| Switch::default_roff(self.gmin.unwrap_or(0.)))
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
        self.diode_model_at(p, n, model, self.temp_c.unwrap_or(27.) + 273.15)
    }

    pub(crate) fn diode_model_at(
        &mut self,
        p: Node,
        n: Node,
        model: DiodeModel,
        kelvin: f64,
    ) -> Result<()> {
        if let Some(process) = model.foundry {
            let first_junction = self.devices.len();
            let first_resistor = self.resistors.len();
            let gmin_caps = process.stamp(self, [p, n], model, kelvin)?;
            self.diode_instances.push(DiodeInstance::Foundry {
                pins: [p, n],
                has_flicker: model.kf != 0. && first_junction < self.devices.len(),
                gmin_caps,
                junctions: first_junction..self.devices.len(),
                resistors: first_resistor..self.resistors.len(),
            });
            return Ok(());
        }
        self.temperature_scaled_diode(p, n, model, (300.15, 300.15), 0., 1.)
    }

    pub(crate) fn set_netlist_gmin(&mut self, gmin: f64) -> Result<()> {
        if !gmin.is_finite() || gmin < 0. {
            return Err(error("invalid gmin"));
        }
        self.gmin = Some(gmin);
        Ok(())
    }

    /// Restore noise parameters after front-end reduction to ohms.
    pub fn set_resistor_noise(
        &mut self,
        values: &BTreeMap<String, crate::ResistorNoise>,
    ) -> Result<()> {
        if values.is_empty() {
            return Ok(());
        }
        let mut pending: std::collections::BTreeSet<_> = values.keys().collect();
        for (name, device) in &self.sens_devices {
            if let sens::Device::Resistor(i, ..) = device {
                if pending.remove(name) {
                    self.resistor_models.insert(*i, values[name]);
                }
            }
        }
        if let Some(name) = pending.first() {
            return Err(error(format!("unbound resistor noise model on {name}")));
        }
        Ok(())
    }

    pub(crate) fn set_last_resistor_noise(&mut self, model: crate::ResistorNoise) {
        self.resistor_models.insert(self.resistors.len() - 1, model);
    }

    // Temperature is independent of the resistance law. Store only overrides
    // in the same index space as the electrical and KVL branch records.
    fn record_resistor_temperature(&mut self, kelvin: f64) {
        if kelvin != self.circuit_temp_c.or(self.temp_c).unwrap_or(27.) + 273.15 {
            self.resistor_temperatures
                .insert(self.resistors.len(), kelvin);
        }
    }

    /// SPICE R cards also represent jumpers and active negative conductances.
    /// Keep the passive builder API (and its thermal noise law) positive.
    pub fn spice_resistor(&mut self, p: Node, n: Node, r: f64) {
        self.resistor_at(p, n, r, self.temp_c.unwrap_or(27.) + 273.15);
    }

    /// Stamp a resolved SPICE resistance with its own thermal noise temperature.
    pub fn spice_resistor_at(&mut self, p: Node, n: Node, r: f64, kelvin: f64) -> Result<()> {
        crate::device::positive_parameter("resistor", "kelvin", kelvin)?;
        self.resistor_at(p, n, r, kelvin);
        Ok(())
    }

    pub(crate) fn resistor_at(&mut self, p: Node, n: Node, r: f64, kelvin: f64) {
        if r.is_finite() && r < -1e-6 {
            // Keep the card index for sensitivity, even for an active one-port.
            self.resistors.push((p, n, r));
            self.stamp_vccs(p, n, p, n, r.recip());
        } else {
            self.record_resistor_temperature(kelvin);
            // Include positive sub-microohm mesh links in the small-signal
            // load check. Keep exact jumpers and tiny signed R cards explicit.
            if self.series_branch_mode == SeriesBranchMode::SmallSignal
                && r > 0.
                && r.recip().is_finite()
                && p != GROUND
                && n != GROUND
                && p != n
            {
                self.resistor(p, n, r);
            } else {
                self.stamp_series_resistor(p, n, r, 1e-6);
            }
        }
    }

    pub(crate) fn series_resistor(&mut self, p: Node, j: Node, r: f64, kelvin: f64) {
        self.record_resistor_temperature(kelvin);
        // Even a 0.1 ohm series stamp can lose femtoamps at one volt,
        // enough to swamp the reverse junction current. Solve Vp - Vj - R I = 0
        // directly, retaining the physical resistor index.
        let limit = match self.series_branch_mode {
            SeriesBranchMode::Standard | SeriesBranchMode::HarmonicBalance => 1e-6,
            SeriesBranchMode::Dc | SeriesBranchMode::SmallSignal => Self::DC_SERIES_LIMIT,
        };
        self.stamp_series_resistor(p, j, r, limit);
    }

    fn stamp_series_resistor(&mut self, p: Node, j: Node, r: f64, limit: f64) {
        if r.abs() <= limit {
            let row = self.branch_kvl(p, j, None, None);
            self.kvl.last_mut().unwrap().control_term = Some(self.linear_branches.len());
            self.stamp_vccs(row, GROUND, row, GROUND, -r);
            self.resistor_branches.insert(self.resistors.len(), row);
            self.resistors.push((p, j, r));
        } else {
            self.resistor(p, j, r);
        }
    }

    // The noiseless shunt is inside RS and contributes to TT charge.
    pub(crate) fn diode_gmin(&mut self, p: Node, n: Node, tt: f64) -> f64 {
        if tt != 0. {
            self.diffusion_nodes.extend([p, n]);
        }
        let g = self.gmin.unwrap_or(0.);
        if g != 0. {
            self.stamp_vccs(p, n, p, n, g);
            if tt != 0. {
                self.q.extend(Self::quad(p, n, p, n, tt * g));
            }
        }
        tt * g
    }

    pub(crate) fn temperature_scaled_diode(
        &mut self,
        p: Node,
        n: Node,
        model: DiodeModel,
        (kelvin, nominal): (f64, f64),
        log_is_scale: f64,
        copies: f64,
    ) -> Result<()> {
        let level_one = model.foundry.is_some();
        let unit_area = model.foundry.map_or(1., |p| p.area);
        let area = crate::device::diode_area(unit_area, copies)?;
        let unit_isat = model.isat * unit_area * log_is_scale.exp();
        let isat = unit_isat * copies;
        let vt = model.vt * (kelvin / nominal);
        let (cap, cap_scale) = model.capacitance.at_temperature(kelvin, nominal)?;
        let cap = cap.scaled_area(unit_area)?;
        if !isat.is_finite() {
            return Err(error("invalid scaled diode parameters"));
        }
        let breakdown = model
            .breakdown
            .map(|(bv, ibv)| Breakdown::new(bv, ibv, unit_isat, vt))
            .transpose()?;
        if !model.rs.is_finite() || model.rs < 0. {
            return Err(error("diode RS must be finite and nonnegative"));
        }
        // Parallel junctions have independent flicker noise. The compact
        // law uses total current, so absorb M * (1/M)^AF into KF.
        let kf = if model.kf == 0. {
            0.
        } else {
            model.kf * copies.powf(1. - model.af)
        };
        if !kf.is_finite() || model.kf < 0. || !model.af.is_finite() {
            return Err(error(
                "diode KF must be finite and nonnegative and AF must be finite",
            ));
        }
        // Keep the instance and its sensitivity index even for a missing
        // junction, without creating an RS node, shunt or storage row.
        let (p, series_resistor) = if area > 0. && model.rs > 0. {
            let junction = self.branch(); // Private voltage unknown, outside the netlist namespace.
            let index = self.resistors.len();
            self.series_resistor(p, junction, model.rs / area, kelvin);
            (junction, Some(index))
        } else {
            (p, None)
        };
        let gmin_cap = if area > 0. {
            self.diode_gmin(p, n, cap.tt)
        } else {
            0.
        };
        let charge_device = (area > 0. && cap.enabled()).then_some(self.devices.len());
        if charge_device.is_some() {
            self.register_diode_charge(DiodeCharge {
                level_one,
                nodes: [p, n],
                isat: unit_isat,
                copies,
                vt,
                breakdown,
                cap,
            });
        }
        self.diode_instances
            .push(DiodeInstance::Standard(self.diodes.len()));
        self.diodes.push(Diode {
            charge_device,
            diffusion_only: area > 0. && cap.diffusion_only(),
            gmin_cap,
            kf: if area > 0. { kf } else { 0. },
            af: model.af,
            p,
            n,
            isat,
            unit_isat,
            copies,
            vt,
            vcrit: crate::device::junction_critical(unit_isat, vt),
            cap_scale,
            area,
            level_one,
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
            fixed_cap: None,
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
    /// Attach a permanent EEnet capacitor to the return of the indicated leg.
    pub fn norton_capacitance(&mut self, id: NortonPortId, c: f64) -> Result<()> {
        let port = self.norton_ports.get_mut(id.0).ok_or_else(|| error("unknown Norton port"))?;
        if port.fixed_cap.is_some() || !c.is_finite() || c < 0. {
            return Err(error("COSIM-EE-CAP: invalid or duplicate C"));
        }
        port.fixed_cap = Some(c);
        let (p, n) = (port.node, port.return_node);
        if c > 0. {
            self.capacitor(p, n, c);
        }
        Ok(())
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
        // An external law can override damping independently of its Jacobian.
        self.external_devices.push(self.devices.len());
        self.register_device(None, d.into(), true)
    }
    pub(crate) fn register_diode_charge(&mut self, charge: DiodeCharge) {
        // The parent diode or MOS1 handles limiting. Both reduced Newton
        // and local DC need to distinguish these callbacks from opaque laws.
        self.register_device(None, Arc::new(charge), false);
        self.diode_charge_count += 1;
    }
    pub(crate) fn register_meyer(&mut self, mut gate: MeyerGate) -> Arc<MeyerGate> {
        gate.index = self.devices.len();
        let gate = Arc::new(gate);
        self.register_device(None, gate.clone(), false);
        gate
    }

    fn register_device(
        &mut self,
        name: Option<&str>,
        d: Arc<dyn DeviceEval>,
        damping: bool,
    ) -> usize {
        if let Err(e) = d.validate_parameters() {
            self.invalid_device.get_or_insert_with(|| match (name, e) {
                (Some(name), crate::api::AmsError::ProtocolViolation(msg)) => {
                    error(format!("{name}: {msg}"))
                }
                (_, e) => e,
            });
        }
        if damping {
            self.damping_devices.push(self.devices.len());
        }
        self.devices.push(Device(d));
        self.devices.len() - 1
    }

    pub(crate) fn netlist_jfet(
        &mut self,
        nodes: [Node; 3],
        card: &crate::ModelCard,
        params: &[&str],
        m: f64,
        (temp, tnom): (f64, f64),
    ) -> Result<()> {
        let mut area = 1.;
        let mut local = None;
        let mut dt = 0.;
        let (mut vds, mut vgs) = (None, None);
        for pair in params.chunks(2) {
            let [key, v] = pair else {
                return Err(error("missing JFET parameter value"));
            };
            let v = crate::expr::number(v)?;
            match *key {
                "area" => area = v,
                "temp" => local = Some(v),
                "dtemp" => dt = v,
                "off" => {}
                "vds" => vds = Some(v),
                "vgs" => vgs = Some(v),
                _ => return Err(error("invalid JFET parameter")),
            }
        }
        let ic = match (vds, vgs) {
            (None, None) => None,
            (Some(d), Some(g)) if (g - d).is_finite() => Some([g - d, g]),
            (Some(_), Some(_)) => return Err(error("non-finite JFET initial junction voltage")),
            _ => return Err(error("JFET ic requires vds,vgs")),
        };
        let gmin = self.gmin.unwrap_or(Self::DEFAULT_GMIN);
        let jf = Arc::new(crate::device::jfet::Jfet::new(
            nodes,
            card,
            (area, m),
            (local.unwrap_or(temp + dt) + 273.15, tnom),
            gmin,
            || self.private_node(),
        )?);
        if let Some(voltages) = ic {
            for (terminal, volts) in [0, 2].into_iter().zip(voltages) {
                self.jfet_ic.push(JfetIc {
                    device: self.devices.len(),
                    jfet: jf.clone(),
                    terminal,
                    volts,
                });
            }
        }
        self.register_device(None, jf.clone(), true);
        self.jfets.push(jf);
        Ok(())
    }

    /// Register a BJT and return its index in BJT assembly order.
    pub fn bjt(&mut self, bjt: Bjt) -> usize {
        self.diffusion_nodes.extend(bjt.diffusion_terminals());
        let bjt = Arc::new(bjt);
        self.register_device(None, bjt.clone(), true);
        self.bjts.push(bjt);
        self.bjts.len() - 1
    }
    pub(crate) fn netlist_bjt(&mut self, bjt: Bjt, multiplier: f64) -> Result<()> {
        let mut bjt = bjt.parallel(multiplier)?;
        // Noiseless leakage across each intrinsic junction, inside RB/RC/RE.
        let gmin = self.gmin.unwrap_or(Self::DEFAULT_GMIN);
        let g = bjt.junction_gmin(gmin);
        if !g.is_finite() {
            return Err(error(format!(
                "non-finite BJT conductance for gmin={gmin} m={multiplier}"
            )));
        }
        if g != 0. {
            for (p, n) in bjt.junction_pairs() {
                if p != n {
                    self.stamp_vccs(p, n, p, n, g);
                }
            }
        }
        bjt.netlist_leakage = g;
        self.bjt(bjt);
        Ok(())
    }
    /// Unnamed front-end instances use the returned device index in sensitivity labels.
    pub fn mos1(&mut self, m: Mos1) -> usize {
        self.named_mos1(&format!("mos1[{}]", self.devices.len()), m)
    }
    /// Register a level-one MOS and expose its physical W/L in meters.
    pub fn named_mos1(&mut self, name: &str, m: Mos1) -> usize {
        let temp = self.temp_c.or(m.tnom).or(self.tnom).unwrap_or(27.);
        self.named_mos1_at(name, m, temp, None, 0, [0; 2])
    }

    /// Bind independent per-copy drain and source depletion capacitances to
    /// the channel. The terminal matrix and multiplier adjoint both consume
    /// the junctions immediately preceding the channel in D, S order.
    pub fn named_mos1_with_junctions(
        &mut self,
        name: &str,
        m: Mos1,
        caps: [f64; 2],
    ) -> Result<usize> {
        let temp = self.temp_c.or(m.tnom).or(self.tnom).unwrap_or(27.);
        let nominal = m.tnom.or(self.tnom).unwrap_or(27.);
        let [d, _, s, bulk] = m.terminals;
        for (pin, cj) in [d, s].into_iter().zip(caps) {
            if cj == 0. {
                continue;
            }
            let nodes = if m.kind == crate::MosType::Nmos {
                [bulk, pin]
            } else {
                [pin, bulk]
            };
            let charge = DiodeCharge::mos_junction(
                nodes, m.multiplier, cj, m.pb, m.mj, 0.5,
                (temp + 273.15, nominal + 273.15),
            ).map_err(|e| error(format!("invalid MOS1 junction capacitance for {name}: {e}")))?;
            self.register_diode_charge(charge);
        }
        Ok(self.named_mos1_at(name, m, temp, None, 0, caps.map(|c| usize::from(c != 0.))))
    }

    pub(crate) fn named_mos1_at(
        &mut self,
        name: &str,
        mut m: Mos1,
        temp: f64,
        gate: Option<Arc<MeyerGate>>,
        series_count: usize,
        junctions: [usize; 2],
    ) -> usize {
        m.tnom = m.tnom.or(self.tnom);
        let nominal_phi = m.phi;
        if m.apply_temperature(temp).is_err() {
            self.invalid_device.get_or_insert_with(|| {
                error(format!(
                    "invalid MOS1 junction capacitance for {name} after temperature scaling, \
                     expected finite CJ >= 0, PB > 0 and MJ >= 0"
                ))
            });
        }
        let m = Arc::new(m);
        let channel = self.register_device(Some(name), m.clone(), true);
        self.mos1_group.push((channel, m.clone()));
        let end = self.resistors.len();
        let stamps = sens::Mos1Stamps {
            channel,
            nominal_phi,
            junctions: junctions.iter().sum(),
            drain_junctions: junctions[0],
            series: end - series_count..end,
        };
        self.sens_devices
            .push((name.into(), sens::Device::Mos1(m, gate, stamps)));
        channel
    }

    pub fn nonlinear_diode(&mut self, d: NonlinearDiode) -> usize {
        if d.tt != 0. {
            self.diffusion_nodes.extend(d.terminals);
        }
        self.device(Box::new(d))
    }
    pub fn nonlinear_capacitor(&mut self, c: NonlinearCapacitor) -> usize {
        self.register_device(None, Arc::new(c), false)
    }
    /// Additional absolute LTE allowance on a storage row (C, or Wb for an
    /// inductor branch). On a scalar auxiliary integrator a positive allowance
    /// supplies the absolute scale in the integrator's own charge units.
    pub fn charge_atol(&mut self, row: Node, atol: f64) {
        self.charge_atol.insert(row, atol);
    }
    /// Register a piecewise constant behavioral voltage for transient edge detection.
    pub fn stepped_voltage(&mut self, row: Node) -> Result<()> {
        let i = self
            .kvl
            .binary_search_by_key(&row, |k| k.row)
            .map_err(|_| error("unknown voltage branch"))?;
        let (_, _, p, n, _) = self.linear_branches[self.kvl[i].voltage_term];
        self.stepped_voltages.push((row, p, n));
        Ok(())
    }
    /// Independent current from p to n. The law returns (amperes, amperes/second).
    pub fn smooth_current(
        &mut self,
        p: Node,
        n: Node,
        law: impl Fn(f64) -> (f64, f64) + Send + Sync + 'static,
    ) {
        self.smooth.push(SmoothCurrent(
            p,
            n,
            Arc::new(move |t, _| {
                let (v, d) = law(t);
                (v, Some(d))
            }),
        ));
    }
    // A compact model cannot decide whether a wired temperature port has
    // an external DC path. Resolve deferred grounds once all devices exist.
    fn ground_idle_thermal_ports(&mut self) {
        let mut idle: std::collections::BTreeSet<Node> = self.arenas.iter()
            .flat_map(|a| &a.scatter().thermal_ground_requests)
            .map(|&id| Node(id as usize))
            .collect();
        if idle.is_empty() {
            return;
        }
        // A resistor chain only supplies a DC path if it reaches a
        // reference or another active device. Capacitors alone never do.
        let reference = self.init.len();
        let mut paths = circuit_components::Components::new(reference + 1);
        let id = |node: Node| node.0.min(reference);
        for &(p, n, c, d, g) in &self.linear_branches {
            if g == 0. {
                continue;
            }
            if (p, n) == (c, d) {
                paths.join(id(p), id(n));
            } else {
                // Preserve externally imposed voltage and controlled laws.
                paths.join(reference, id(p));
                paths.join(reference, id(n));
            }
        }
        for d in &self.diodes {
            paths.join(id(d.p), id(d.n));
        }
        for s in &self.switches {
            paths.join(id(s.p), id(s.n));
        }
        for dev in &self.devices {
            if dev.0.has_nonlinear_resist() {
                for &node in dev.0.nodes() {
                    paths.join(reference, id(node));
                }
            }
        }
        for arena in &self.arenas {
            let map = arena.scatter();
            for row in &map.local_to_external {
                if !map.thermal_ground_requests.contains(row) {
                    paths.join(reference, *row as usize);
                }
            }
        }
        idle.retain(|node| paths.root(node.0) != paths.root(reference));
        // Preserve the probeable circuit node, including when several
        // devices request the same ideal short. No artificial conductance.
        for node in idle {
            self.branch_kvl(node, GROUND, None, None);
        }
    }

    /// Build the circuit and its solver workspace.
    ///
    /// Set `ZAMS_FAST_SOLVE=1` before building to skip linear residual checks
    /// and refinement on finite, pivot-screened sparse corrections in iterations
    /// 0–2 of nonlinear transient Newton. The last correction is certified
    /// before convergence, and the physical convergence test still applies. This can change rounding and the accepted trajectory. Leave
    /// unset for checked solves throughout.
    pub fn build(self) -> Result<Circuit> {
        self.assemble(None)
    }

    /// Restamp a circuit with the same node, branch and device layout. Retain
    /// its topology and matrix storage, but retire all numerical plans. This
    /// consumes the previous point. Use a clone to retain it on failure.
    /// Use [Self::build] for topology changes, ideal contacts, switches,
    /// mixed-signal interfaces, smooth callbacks or delayed interconnect.
    pub fn restamp(self, circuit: Circuit) -> Result<Circuit> {
        self.assemble(Some(circuit))
    }

    fn mutual_flux(windings: &[(Node, Node, f64)]) -> impl Iterator<Item = (Node, Node, f64)> + '_ {
        windings
            .iter()
            .flat_map(|&(a, b, m)| [(a, b, -m), (b, a, -m)])
    }

    // Subtract the oriented tree KVL from each parallel chord. The result
    // is d(phi_chord - sign*phi_tree)/dt = 0. Integrate once, preserving the
    // initial flux difference under UIC and using zero otherwise. For every
    // nonzero harmonic this is the same row divided by jω.
    // At DC (including HB bin zero) it selects the otherwise undetermined
    // current split. Shooting has no neutral mode.
    fn constrain_parallel_flux(&mut self) -> Result<BTreeMap<Node, FluxLoop>> {
        let mut first = BTreeMap::new();
        let mut loops = BTreeMap::new();
        // Prefer a scalar tree, including its mutual terms. For two
        // behavioral windings bind_flux_constraint sets the scale.
        let laws = self.winding_laws();
        let behavioral = laws.iter().map(|(&row, &(p, n, _))| (p, n, row, 0.));
        for (p, n, row, l) in self.inductors.iter().copied().chain(behavioral) {
            let (pin, tree, other) = *first.entry((p.min(n), p.max(n))).or_insert((p, row, l));
            if tree != row {
                let sign = if pin == p { 1. } else { -1. };
                loops.insert(
                    row,
                    FluxLoop {
                        tree,
                        sign,
                        scale: if other > 0. { l.max(other).recip() } else { 1. },
                        nonlinear: None,
                    },
                );
            }
        }
        if loops.is_empty() {
            return Ok(loops);
        }
        let mut flux = BTreeMap::<Node, Vec<(Node, f64)>>::new();
        for (row, col, q) in self
            .q
            .iter()
            .copied()
            .chain(Self::mutual_flux(&self.windings))
        {
            flux.entry(row).or_default().push((col, -q));
        }
        self.g.retain(|(row, ..)| !loops.contains_key(row));
        self.q.retain(|(row, ..)| !loops.contains_key(row));
        self.kvl.retain(|law| {
            if !loops.contains_key(&law.row) {
                return true;
            }
            self.linear_branches[law.voltage_term].4 = 0.;
            false
        });
        for (&row, gauge) in &mut loops {
            if let Some(&(_, _, index)) = laws.get(&row) {
                let tree = laws
                    .get(&gauge.tree)
                    .map(|&(_, _, i)| self.devices[i].clone());
                self.bind_flux_constraint(index, gauge, tree);
            }
            for (branch, weight) in [(row, gauge.scale), (gauge.tree, -gauge.sign * gauge.scale)] {
                if let Some(terms) = flux.get(&branch) {
                    for &(col, l) in terms {
                        self.stamp_vccs(row, GROUND, col, GROUND, weight * l);
                    }
                }
            }
        }
        Ok(loops)
    }

    // With no depletion charge, a reverse-biased diode can have only
    // TT * GMIN left. At a switch edge its displacement current can
    // settle within a few time ulps. Apply the same charge resolution
    // to both junction plates and to the currents feeding that switch.
    fn switched_diffusion_rows(&self) -> (std::collections::BTreeSet<Node>, Vec<Node>) {
        use std::collections::BTreeSet;
        let mut rows = BTreeSet::new();
        if self.switches.is_empty() || !self.diodes.iter().any(|d| d.diffusion_only) {
            return (rows, Vec::new());
        }
        let switches = self
            .switches
            .iter()
            .enumerate()
            .filter(|(_, s)| s.hysteresis >= 0.);
        let switch_pins: BTreeSet<_> = switches
            .clone()
            .flat_map(|(_, s)| [s.p, s.n])
            .filter(|&pin| pin != GROUND)
            .collect();
        // A series current probe or low-ohm branch carries the same
        // recovery pulse. Follow it from the switch, never through ground.
        let probes = self.kvl.iter().filter_map(|law| {
            let (_, _, p, n, _) = self.linear_branches[law.voltage_term];
            matches!(self.sources[law.source?].2, Source::Dc(0.)).then_some((p, n, law.row))
        });
        let leads = self.resistor_branches.iter().map(|(&i, &row)| {
            let (p, n, _) = self.resistors[i];
            (p, n, row)
        });
        let mut links = BTreeMap::<Node, Vec<_>>::new();
        for (p, n, row) in probes.chain(leads) {
            for (pin, sw) in [(p, n), (n, p)] {
                if pin != GROUND && switch_pins.contains(&sw) {
                    links.entry(pin).or_default().push((sw, row));
                }
            }
        }
        let mut junctions = BTreeSet::new();
        for d in self.diodes.iter().filter(|d| d.diffusion_only) {
            // Match on the external pins, before any series resistance.
            // Either pin of a switch-adjacent diode can carry the bias feed.
            let p = d.series_resistor.map_or(d.p, |i| self.resistors[i].0);
            let mut switched = false;
            for pin in [p, d.n] {
                switched |= switch_pins.contains(&pin);
                for &(sw, row) in links.get(&pin).into_iter().flatten() {
                    switched = true;
                    rows.insert(row);
                    junctions.insert(sw);
                }
            }
            if switched {
                rows.extend([d.p, d.n]);
                junctions.extend([p, d.n]);
            }
        }
        junctions.remove(&GROUND);
        if junctions.is_empty() {
            return (rows, Vec::new());
        }
        let mut supplies = BTreeSet::new();
        for (index, s) in switches {
            if junctions.contains(&s.p) || junctions.contains(&s.n) {
                supplies.extend([s.p, s.n]);
                rows.extend(self.switch_branches.get(&index));
            }
        }
        // A rail stays clamped through a stack of voltage sources, including
        // zero-volt current probes. Remove each adjacency list on first visit.
        let mut sources = BTreeMap::<Node, Vec<Node>>::new();
        for &[p, n] in self.voltage_terminals.as_chunks::<2>().0 {
            sources.entry(p).or_default().push(n);
            sources.entry(n).or_default().push(p);
        }
        let mut pending = vec![GROUND];
        while let Some(rail) = pending.pop() {
            if let Some(neighbors) = sources.remove(&rail) {
                junctions.remove(&rail);
                pending.extend(neighbors);
            }
        }
        // A bias resistor converts the junction voltage step into a pulse
        // in its supply current. Follow just one resistor from each free pin.
        for &(p, n, r) in &self.resistors {
            if r > 0. && (junctions.contains(&p) || junctions.contains(&n)) {
                supplies.extend([p, n]);
            }
        }
        supplies.remove(&GROUND);
        for law in self.kvl.iter().filter(|law| law.is_voltage_source) {
            let (_, _, p, n, _) = self.linear_branches[law.voltage_term];
            if supplies.contains(&p) || supplies.contains(&n) {
                rows.insert(law.row);
            }
        }
        rows.remove(&GROUND);
        (rows, junctions.into_iter().collect())
    }

    fn assemble(mut self, live: Option<Circuit>) -> Result<Circuit> {
        for (device, control, loc) in std::mem::take(&mut self.branch_controls) {
            device
                .bind(&mut self, &control)
                .map_err(|e| crate::netlist::located(loc.as_ref(), e))?;
        }
        if let Some(e) = self.names.failure.take() {
            return Err(e);
        }
        // A forest of DC shorts already enforces KVL on each chord.
        // Set the free chord currents to zero only in the DC solve.
        let mut dc_chords = Vec::new();
        if !self.inductors.is_empty() {
            let ground = self.init.len();
            let mut forest = circuit_components::Components::new(ground + 1);
            for &(p, n, branch, l) in &self.inductors {
                if !l.is_finite() || l <= 0. {
                    return Err(error(format!(
                        "inductor branch {}: inductance must be finite and positive, got {l:e} H",
                        branch.0
                    )));
                }
                let (a, b) = (p.0.min(ground), n.0.min(ground));
                if forest.root(a) == forest.root(b) {
                    dc_chords.push(branch);
                } else {
                    forest.join(a, b);
                }
            }
        }
        // W controls may refer to a branch declared later in the deck.
        // Once bound, continuous switches need no discrete state changes.
        let mut smooth_switch_devices = Vec::new();
        for i in 0..self.switches.len() {
            let s = &mut self.switches[i];
            if s.hysteresis < 0. {
                let (cp, cn) = s
                    .control
                    .ok_or_else(|| error("missing smooth switch control"))?;
                s.on = false;
                let mut nodes = vec![s.p, s.n, cp, cn];
                let ron = if let Some(&row) = self.switch_branches.get(&i) {
                    nodes.push(row);
                    s.branch_ron()
                } else {
                    s.ron
                };
                let law = crate::device::SmoothSwitch {
                    nodes,
                    threshold: s.threshold,
                    width: -s.hysteresis,
                    delta_g: ron.recip() - s.roff.recip(),
                    kelvin: self.temp_c.unwrap_or(27.) + 273.15,
                };
                let device = self.register_device(None, Arc::new(law), false);
                smooth_switch_devices.push((i, device));
            }
        }
        if let Some(e) = self.invalid_device {
            return Err(e);
        }
        let (env, inputs) = crate::solve_env::from_env()?;
        self.sync_osdi_tolerances()?;
        self.validate_mutual()?;
        for a in &self.arenas {
            let map = a.scatter();
            for (&row, &class) in map.local_to_external.iter().zip(&map.slot_class) {
                if class == SlotClass::Thermal {
                    self.die.nodes.insert(Node(row as usize));
                }
            }
        }
        let shunt_start = self.linear_branches.len();
        if self.rshunt.is_some() || self.cshunt.is_some() {
            // Stamp after all devices, including CLI-controlled sources, have
            // registered their terminals. Branch currents are not voltage nodes.
            let mut nodes: Vec<_> = self.names.values().copied().collect();
            nodes.sort_unstable();
            nodes.dedup();
            for node in nodes {
                if self.die.nodes.contains(&node) || self.shunt_exclusions.contains(&node) {
                    continue;
                }
                if let Some(r) = self.rshunt {
                    // RSHUNT is a numerical conductance. Keep it out of the
                    // physical resistor list used for Johnson noise.
                    self.stamp_vccs(node, GROUND, node, GROUND, r.recip());
                }
                if let Some(c) = self.cshunt {
                    self.capacitor(node, GROUND, c);
                }
            }
        }
        let numerical_shunts = shunt_start..self.linear_branches.len();
        self.stamp_stiff_links();
        self.constrain_jumper_loops();
        let flux_loops = self.constrain_parallel_flux()?;
        // A parallel chord already has an integrated flux constraint in place of KVL.
        self.ideal_turns
            .retain(|s, (p, _)| !flux_loops.contains_key(p) && !flux_loops.contains_key(s));
        let coupled_windings = !self.windings.is_empty();
        // Integrated flux already fixes the current split on these chords.
        dc_chords.retain(|row| !flux_loops.contains_key(row));
        self.ground_idle_thermal_ports();
        for (name, value, source) in std::mem::take(&mut self.initial_conditions) {
            let node = self
                .probe_node(&name)
                .or_else(|| self.osdi_ic_nodes.get(&name).copied())
                .ok_or_else(|| {
                    crate::netlist::located(
                        source.as_ref(),
                        error(format!("unknown .ic node {name}")),
                    )
                })?;
            if node == GROUND {
                return Err(crate::netlist::located(
                    source.as_ref(),
                    error("cannot initialize ground"),
                ));
            }
            self.spice_ic(node, value);
            if let Some(loc) = source {
                self.record_ic_line(node, loc);
            }
        }
        if let Some(e) = self.invalid_ic {
            return Err(e);
        }
        // Resolve forward references only after all terminals have been added.
        // A declared .ic takes precedence, including an explicit zero.
        let mut nodeset = Vec::new();
        for (name, &value) in &self.nodeset {
            let node = self
                .probe_node(name)
                .ok_or_else(|| error(format!("unknown .nodeset node {name}")))?;
            if node == GROUND {
                return Err(error(format!("invalid .nodeset voltage for {name}")));
            }
            if !value.is_finite() {
                return Err(error(format!(
                    "non-finite .nodeset voltage for {name}: row={} value={value}",
                    node.0
                )));
            }
            if !self.ic_nodes.contains(&node) {
                nodeset.push((node, value));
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
        if let Some((index, source)) = self.invalid_resistor {
            let (p, n, r) = self.resistors[index];
            let row = if p == GROUND { n } else { p };
            let entry = invalid_matrix_entry("conductance", row, row, Self::conductance(r), dim);
            let err = error(format!(
                "{entry} (resistance={r:?}, expected finite positive resistance and finite conductance)"
            ));
            return Err(crate::netlist::located(source.as_ref(), err));
        }
        let valid = |p: Node| p == GROUND || p.0 < dim;
        if self
            .sources
            .iter()
            .any(|(p, n, s)| !valid(*p) || !valid(*n) || !s.valid())
            || self.diodes.iter().any(|d| {
                let valid_is = d.isat > 0. || (d.area == 0. && d.isat == 0.);
                !valid(d.p) || !valid(d.n) || !(valid_is && d.vt > 0.)
            })
            || self.switches.iter().enumerate().any(|(i, s)| {
                let branch = self.switch_branches.contains_key(&i);
                !valid(s.p)
                    || !valid(s.n)
                    || s.control.is_some_and(|(p, n)| !valid(p) || !valid(n))
                    || !(s.ron > 0. || (branch && s.ron == 0.))
                    || !(s.roff > 0. && s.hysteresis.is_finite())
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
        let (pulse_rows, switched_diffusion) = self.switched_diffusion_rows();
        let mut breaks = Vec::new();
        let mut source_jumps = self.current_jumps;
        let mut pulse_resets = Vec::new();
        let mut pwl_resets = Vec::new();
        breaks.extend_from_slice(&source_jumps);
        let mut exp_edges = Vec::new();
        for (index, (_, _, src)) in self.sources.iter().enumerate() {
            match src {
                Source::Pwl(p) | Source::RepeatingPwl(RepeatingPwl { points: p, .. }) => {
                    if let Source::RepeatingPwl(wave) = src {
                        if p[wave.repeat].1 != p.last().unwrap().1 {
                            pwl_resets.push(index);
                        }
                    } else {
                        breaks.extend(p.iter().map(|&(t, _)| t));
                    }
                    for pair in p.windows(2) {
                        if pair[0].0 == pair[1].0 && pair[0].1 != pair[1].1 {
                            source_jumps.push(pair[0].0);
                            if matches!(src, Source::RepeatingPwl(_)) {
                                self.periodic_current_jumps.insert(index);
                            }
                        }
                    }
                }
                Source::Analytic(w) => {
                    breaks.extend_from_slice(w.breaks());
                    source_jumps.extend(w.onset_jump());
                    if let Some(edges) = w.exp_edges() {
                        exp_edges.extend(edges);
                    }
                }
                Source::Pulse(p) if p.lo != p.hi && p.period < p.fall_end() => {
                    pulse_resets.push(index);
                }
                _ => (),
            }
        }
        source_jumps.sort_by(f64::total_cmp);
        source_jumps.dedup();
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
        // A declared K=0 still owns both slots when restamped through zero.
        // Integrated chord equations already include their mutual flux.
        let flux =
            Self::mutual_flux(&self.windings).filter(|(row, ..)| !flux_loops.contains_key(row));
        let q = assemble_entries::<true>(dim, self.q, flux)?;
        let mut pat = Matrix::frozen_pattern(dim, |i| q.row(i));
        let layouts = osdi::BoundLayout::collect(&self.arenas);
        let native = !layouts.is_empty();
        let heat_capacity = osdi::heat_capacities(&mut self.arenas, &self.init, &self.die)?;
        for l in &layouts {
            l.pattern(&mut pat, &mut self.caps, &heat_capacity);
        }
        let traits = Traits {
            nl_static: native
                || !self.diodes.is_empty()
                || self.devices.iter().any(|d| d.0.has_nonlinear_resist()),
            // A time-only charge can have a residual without a Jacobian.
            nl_charge: self
                .arenas
                .iter()
                .any(|a| a.reactive_entries().any(|q| q) || a.reactive_residuals().any(|q| q))
                || self.devices.iter().any(|d| d.0.has_nonlinear_charge()),
            osdi: native,
            smooth_src: !self.tlines.is_empty()
                || !self.delay_taps.is_empty()
                || !self.channels.is_empty()
                || !self.smooth.is_empty()
                || self.devices.iter().any(|d| !d.0.is_time_invariant()),
        };
        let mut kind = vec![StorageKind::Linear; dim];
        let mut corners = Vec::new();
        let mut behavioral_sources = Vec::new();
        for (index, dev) in self.devices.iter().enumerate() {
            let nodes = dev.0.nodes();
            if nodes.is_empty() || !nodes.iter().copied().all(valid) {
                return Err(error("invalid device terminals"));
            }
            // Only the assembled circuit can distinguish independent rails
            // from controlled KVL rows and behavioral placeholders.
            if dev.0.behavioral_source().is_some() {
                behavioral_sources.push(index);
            } else {
                validate_initial_stamp(&*dev.0, &self.init)?;
            }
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
        // The connection list is part of the checkpoint layout. Keep
        // the original source anchors when there is no charge or flux.
        let algebraic = self.caps.is_empty() && self.inductors.is_empty();
        // A floating source fixes only a difference. Preserve summed
        // capacitor KCL even for a resistive return, which can disappear
        // next to C/h long before a leakage path actually vanishes.
        for &[p, n] in self.voltage_terminals.as_chunks::<2>().0 {
            if algebraic || p == GROUND || n == GROUND {
                self.caps.extend([(p, GROUND), (n, GROUND)]);
            }
        }
        if self.smooth.iter().any(|s| !valid(s.0) || !valid(s.1)) {
            return Err(error("invalid current source terminals"));
        }
        let groups = if let Some(c) = &live {
            if self.caps != c.core.caps || dim != c.core.init.len() {
                return Err(error("restamp changed charge topology"));
            }
            std::borrow::Cow::Borrowed(&c.core.groups)
        } else {
            std::borrow::Cow::Owned(floating_caps(dim, &self.caps))
        };
        let mut atol = vec![0.; dim];
        for (node, value) in self.charge_atol {
            if node.0 >= dim || !value.is_finite() || value < 0. {
                return Err(error("invalid charge LTE allowance"));
            }
            atol[node.0] = value;
        }
        for Node(i) in pulse_rows {
            atol[i] = atol[i].max(DEVICE_CHARGE_FLOOR);
        }
        for &Node(i) in &self.auxiliary_rows {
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
        let mut shared_caps: Vec<_> = counts.iter().map(|&n| n > 1).collect();
        for dev in &self.devices {
            if dev.0.has_nonlinear_charge() {
                for &node in dev.0.nodes().iter().filter(|&&v| v != GROUND) {
                    shared_caps[node.0] = false;
                    counts[node.0] = 0;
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
        // Floating components have no grounded capacitance. Keep any
        // separate diode diffusion or inductor flux terms in matrix form.
        let mut floating_plate = vec![false; dim];
        for &i in groups.iter().flatten() {
            floating_plate[i] = !diffusion_rows[i] && !q.row(i).is_empty();
        }
        for &(_, _, branch, _) in &self.inductors {
            floating_plate[branch.0] = false;
        }
        // Midpoint and ringing checks repeatedly visit the structural
        // charge rows. Keep their offsets and entries contiguous.
        pat.freeze();
        let mut q = ChargeModel {
            derivatives: self.derivatives,
            derivative_outputs: self.derivative_outputs,
            sparse_linear_rows: ChargeModel::sparse_rows(&q),
            diagonal_charge: ChargeModel::diagonal(&q, &floating_plate),
            floating_plate,
            delta_newton: traits.nonlinear(),
            history_caps: None,
            kind,
            lin: q,
            pat,
            atol,
            shared_caps,
            has_diffusion: diffusion_rows.contains(&true),
            switched_diffusion,
            diffusion_rows,
            corners,
        };
        let g = assemble_linear::<false>(dim, self.g)?;
        // A Meyer input presents a load through its private rate equations
        // even though its gate has no nodal charge row. Only strengthen the
        // drain regularization when no gate, linear path or storage loads it.
        if self.mos1_group.iter().any(|(_, m)| m.meyer_cox > 0.) {
            let mut gates = vec![false; dim];
            for (_, m) in &self.mos1_group {
                let gate = m.terminals[1];
                if gate != GROUND {
                    gates[gate.0] = true;
                }
            }
            for (_, device) in self.sens_devices.ordinary_mut() {
                if let sens::Device::Mos1(m, Some(gate), _) = device {
                    let d = m.terminals[0];
                    if gate.model.cgdo == 0.
                        && gate.model.cgso == 0.
                        && d != GROUND
                        && !gates[d.0]
                        && g.row_is_empty(d.0)
                        && q.pat.row_is_empty(d.0)
                    {
                        Arc::make_mut(gate).unloaded = true;
                        self.devices[gate.index] = Device(gate.clone());
                    }
                }
            }
        }
        let stateful = self.arenas.iter().any(osdi::needs_snapshot);
        // The LTE history starts with assembled rows, followed by each device's
        // compact local storage rows in scatter order.
        let mut thermal = vec![false; dim];
        // Allocate energy scales only for circuits with a thermal row.
        for n in &self.die.nodes {
            thermal[n.0] = true;
        }
        let mut native_storage = vec![false; dim];
        let mut implicit_storage = Vec::new();
        let mut native_voltage_rows = Vec::new();
        let mut storage_rows: Vec<_> = (0..dim)
            .map(|i| q.kind[i] == StorageKind::Device || !q.pat.row(i).is_empty())
            .collect();
        let mut dc_voltage_rows = Vec::new();
        let mut gmin_nodes = Vec::new();
        if traits.nonlinear() || !self.devices.is_empty() {
            gmin_nodes.extend(self.names.values().copied());
            gmin_nodes.extend_from_slice(&self.private_nodes);
            gmin_nodes.extend(
                self.diodes
                    .iter()
                    .filter(|d| d.series_resistor.is_some())
                    .map(|d| d.p),
            );
            dc_voltage_rows.extend(gmin_nodes.iter().map(|n| n.0));
            for arena in &mut self.arenas {
                let start = storage_rows.len();
                // DD3 samples native Q in compact device order, separately
                // from the built-in charge on the corresponding MNA row.
                for (slot, gains) in arena.integrator_gains().map_err(osdi::native_error)? {
                    implicit_storage.push((start + slot, gains));
                }
                let map = arena.scatter();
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
                    } else if arena.is_voltage_residual(slot) {
                        // Newton checks assembled rows. The integration
                        // history also checks device-local slots. Allocate
                        // the mask only for models with a voltage law.
                        native_voltage_rows.resize(storage_rows.len(), false);
                        native_voltage_rows[row as usize] = true;
                        native_voltage_rows[start + slot] = true;
                    }
                }
            }
            implicit_storage.sort_unstable_by_key(|&(i, _)| i);
            gmin_nodes.retain(|n| !thermal[n.0]);
            gmin_nodes.sort_unstable();
            gmin_nodes.dedup();
            dc_voltage_rows.sort_unstable();
            dc_voltage_rows.dedup();
        }
        let temperature_rows = self.die.nodes.iter().map(|n| n.0).collect();
        dc_voltage_rows.retain(|&i| !thermal[i]);
        let prediction_topology = traits.nonlinear()
            && self.controlled_sources == 0
            && self.switches.is_empty()
            && self.bjts.is_empty()
            && self.devices.iter().all(|d| d.0.allows_dc_prediction())
            && self
                .libraries
                .allows_dc_prediction(&self.voltage_terminals, &self.arenas);
        let laws = DeviceLaws {
            // A PWL input need not produce a linear output through a
            // static I(V) law or behavioral source. Preserve the restart
            // mesh for opaque devices with their own time dependence.
            memoryless_nonlinear_ramp: traits.nl_static
                && !storage_rows.contains(&true)
                && self.devices.iter().any(Device::can_bend_ramp)
                && self.sources.iter().any(|(_, _, source)| {
                    matches!(
                        source,
                        Source::Pwl(_) | Source::RepeatingPwl(_) | Source::Pulse(_)
                    )
                }),
            has_behavioral_sources: !behavioral_sources.is_empty(),
            difference_inputs: self.difference_inputs,
            aperiodic_behavioral_sources: behavioral_sources
                .iter()
                .copied()
                .filter(|&i| {
                    let dev = &self.devices[i].0;
                    !dev.is_time_invariant() && !dev.forcing_tones().1
                })
                .collect(),
            prediction_topology,
            dc_prediction: prediction_topology && osdi::predictable_models(&self.libraries.recipes),
            // The local ringing screen counts only diagonal magnetic energy.
            passive_rlc: !coupled_windings
                && self.tlines.is_empty()
                && self.delay_taps.is_empty()
                && self.channels.is_empty()
                && self.controlled_sources == 0
                && !traits.nonlinear()
                && self.devices.is_empty()
                && self.norton_ports.is_empty()
                && self.drivers.is_empty(),
            rf_ports: self.rf_ports,
            itl1: self.itl1.unwrap_or(100),
            gmin: self.gmin.unwrap_or(Self::DEFAULT_GMIN),
            tolerances: self.tolerances.unwrap_or(Self::DEFAULT_NEWTON_TOLERANCES),
            // SPICE decks supply VNTOL here. Bare builders without a
            // tolerance declaration retain the historical 1 pV resolution
            // so replay of their flux histories remains bit-exact.
            flux_rate_atol: self.tolerances.map_or(1e-12, |[_, _, vntol]| vntol),
            stateful,
            disk_limiters: Core::disk_limiters(&self.arenas),
            osdi05: self
                .libraries
                .recipes
                .iter()
                .any(|(r, _)| r.library.version() == zams_osdi::AbiVersion::V0_5),
            osdi_accept: self.arenas.iter().any(zams_osdi::OsdiArena::has_accept),
            osdi_events: self.arenas.iter().any(zams_osdi::OsdiArena::has_events),
            osdi_final_step: self
                .arenas
                .iter()
                .any(|a| a.module_flags() & zams_osdi::abi::MODULEFLAG_FINAL_STEP != 0),
            osdi_absdelay: self.arenas.iter().any(zams_osdi::OsdiArena::has_absdelay),
            diode_charge_count: self.diode_charge_count,
            external_devices: self.external_devices,
            coupled_windings,
            ideal_turns: self.ideal_turns,
            only_diode_charges: self.devices.len() == self.diode_charge_count,
            pure_osdi_transient: osdi::pure_osdi_transient(&self.arenas, stateful),
            replayable_limiters: circuit_probe::replayable_limiters(&self.arenas),
            recipes: self.libraries.recipes.into(),
            nodeset,
            capacitor_ic: self.capacitor_ic,
            jfet_ic: self.jfet_ic,
            heat_capacity,
            temperature_rows,
            dc_voltage_rows,
            gmin_nodes,
            origins: self.origins,
            devices: self.devices,
            mos1_group: self.mos1_group,
            damping_devices: self.damping_devices,
            init: self.init,
            sens_devices: self.sens_devices,
            resistors: self.resistors,
            resistor_noise_streams: self.resistor_noise_streams,
            die: self.die,
            resistor_branches: self.resistor_branches,
            resistor_temperatures: self.resistor_temperatures,
            resistor_models: self.resistor_models,
            dc_chords,
            nport_origin: self.nport_origin,
            flux_loops,
            inductors: self.inductors,
            capacitors: self.capacitors,
            has_negative_capacitance: self.has_negative_capacitance,
            temperature: self.temp_c.unwrap_or(27.) + 273.15,
            numerical_shunts,
            linear_branches: self.linear_branches,
            named_sources: self.named_sources,
            has_periodic_source: self
                .sources
                .iter()
                .any(|(_, _, s)| matches!(s, Source::Pulse(_) | Source::RepeatingPwl(_))),
            sources: self.sources,
            source_bias: self.source_bias,
            diodes: self.diodes,
            diode_instances: self.diode_instances,
            bjts: self.bjts,
            jfets: self.jfets,
            charge_devices: self.charge_devices,
            breaks,
            source_jumps,
            pulse_resets,
            pwl_resets,
            periodic_current_jumps: self.periodic_current_jumps,
            rate_guards: self.rate_guards,
            derivative_guards: self.derivative_guards,
            stepped_voltages: self.stepped_voltages,
            exp_edges,
        };
        if let Some(mut circuit) = live {
            // The retained component graph and damping rows depend on the
            // complete linear pattern, nonlinear terminals and native scatter.
            // Reject structural edits instead of silently falling back to build.
            let core = &circuit.core;
            if !core.shorts.is_empty()
                || !core.tlines.is_empty()
                || !self.tlines.is_empty()
                || !core.delay_taps.is_empty()
                || !self.delay_taps.is_empty()
                || !circuit.channels.is_empty()
                || !self.channels.is_empty()
                || !core.norton_ports.is_empty()
                || !self.norton_ports.is_empty()
                || !circuit.transitions.is_empty()
                || !self.transitions.is_empty()
                || !circuit.switches.is_empty()
                || !self.switches.is_empty()
                || !circuit.drivers.is_empty()
                || !self.drivers.is_empty()
                || !core.smooth.is_empty()
                || !self.smooth.is_empty()
                || core.names != self.names
                || core.branches != self.branches
                || core.private_nodes != self.private_nodes
                || core.kvl != self.kvl
                || core.controlled_sources != self.controlled_sources
                || core.layouts.as_ref() != layouts
                || core.thermal != thermal
                || core.storage_rows != storage_rows
                || core.native_storage != native_storage
                || core.native_voltage_rows != native_voltage_rows
                || core.dc_voltage_rows != laws.dc_voltage_rows
                || core.traits != traits
                || core.ic_nodes != self.ic_nodes
                || !core.g.same_pattern(&g)
                || !core.q.lin.same_pattern(&q.lin)
                || !core.q.pat.same_pattern(&q.pat)
                || core
                    .diodes
                    .iter()
                    .map(|d| (d.p, d.n))
                    .ne(laws.diodes.iter().map(|d| (d.p, d.n)))
                || core.devices.len() != laws.devices.len()
                || core.devices.iter().zip(&laws.devices).any(|(a, b)| {
                    a.0.nodes() != b.0.nodes()
                        || a.0.has_nonlinear_resist() != b.0.has_nonlinear_resist()
                        || a.0.has_nonlinear_charge() != b.0.has_nonlinear_charge()
                })
            {
                return Err(error("incompatible circuit layout for restamp"));
            }
            let core = Arc::make_mut(&mut circuit.core);
            core.retire_plans();
            core.native_stamps.take();
            core.g.copy_values(&g);
            core.q.lin.copy_values(&q.lin);
            core.q.pat.copy_values(&q.pat);
            std::mem::swap(&mut core.q.lin, &mut q.lin);
            std::mem::swap(&mut core.q.pat, &mut q.pat);
            core.q = q;
            core.implicit_storage = implicit_storage;
            core.laws = laws;
            core.refresh_row_flags();
            core.prepare_history_caps(&counts);
            circuit.restore_inputs()?;
            circuit.dcop_cache = None;
            circuit.bind_workspace(self.arenas);
            return circuit.validate_assembly(behavioral_sources);
        }
        // Keep the damping of resistive feeds to nonlinear terminals, but
        // never couple separate DC networks through ground or capacitance.
        let mut nonlinear_voltage_rows = Vec::new();
        let mut diode_supplies = Vec::new();
        if traits.nl_static {
            let mut sets = circuit_components::Components::new(dim + 1);
            for i in 0..dim {
                for &(j, _) in g.row(i) {
                    sets.join(i, j);
                }
            }
            // Use the extra root to mark components. Identify diode feeds
            // before including other devices with their own startup behavior.
            for node in laws.diodes.iter().flat_map(|d| [d.p, d.n]) {
                if node != GROUND {
                    sets.join(dim, node.0);
                }
            }
            for law in &self.kvl {
                if let Some(index) = law.source {
                    if sets.root(law.row.0) == dim {
                        diode_supplies.push(index);
                    }
                }
            }
            for node in laws
                .devices
                .iter()
                .filter(|d| d.0.has_nonlinear_resist())
                .flat_map(|d| d.0.nodes().iter().copied())
                .chain(
                    self.switches
                        .iter()
                        .filter_map(|s| s.control)
                        .flat_map(|(p, n)| [p, n]),
                )
            {
                if node != GROUND {
                    sets.join(dim, node.0);
                }
            }
            for &row in layouts.iter().flat_map(|l| l.rows()) {
                sets.join(dim, row);
            }
            // Only voltages participate, even if a device reads a branch current.
            nonlinear_voltage_rows.extend(
                laws.dc_voltage_rows
                    .iter()
                    .copied()
                    .filter(|&i| sets.root(i) == dim),
            );
        }
        if !self.channels.is_empty() {
            // A current source drives a terminal row, a voltage source its
            // own branch row. Apart from its diagonal, an incident wave
            // row contains only the two physical terminals of that port.
            let mut driven = vec![false; dim];
            for &(p, n, _) in &laws.sources {
                for node in [p, n] {
                    if node != GROUND {
                        driven[node.0] = true;
                    }
                }
            }
            for channel in &mut self.channels {
                channel.current_ports = channel
                    .waves
                    .iter()
                    .enumerate()
                    .filter_map(|(i, wave)| {
                        g.row(wave.0)
                            .iter()
                            .any(|&(j, _)| j != wave.0 && driven[j])
                            .then_some(i)
                    })
                    .collect();
            }
        }
        let norton_drives = vec![NortonRamp::default(); self.norton_ports.len()].into();
        let line_history =
            vec![LineHistory::default(); self.tlines.len() + self.delay_taps.len()].into();
        let mut core = Core {
            laws,
            native_stamps: Default::default(),
            plans: Default::default(),
            env,
            affine_probe_limits: circuit_probe::affine_probe_limits(inputs),
            // A measured channel only needs to resolve sources driving it
            // during this .tran. Unbounded simulations keep the full waveform.
            channel_stop: self
                .tran_stop
                .filter(|_| self.channels.iter().any(|c| c.measured_through().is_some()))
                .unwrap_or(f64::INFINITY),
            line_bound: self
                .tlines
                .iter()
                .map(|line| line.spec.td)
                .chain(self.delay_taps.iter().map(|tap| tap.td))
                .chain(self.channels.iter().filter_map(|c| c.flight_time()))
                .fold(f64::INFINITY, f64::min),
            lumped_channels: self.lumped_channels,
            wave_rows: self.channels.iter().map(|c| c.waves.clone()).collect(),
            controlled_sources: self.controlled_sources,
            norton_ports: self.norton_ports,
            implicit_rows: layouts
                .iter()
                .flat_map(osdi::BoundLayout::implicit_rows)
                .collect(),
            layouts: layouts.into(),
            ic_nodes: self.ic_nodes,
            thermal,
            storage_rows,
            native_storage,
            implicit_storage,
            native_voltage_rows,
            auxiliary_rows: self.auxiliary_rows,
            row_flags: Vec::new(),
            nonlinear_voltage_rows,
            diode_supplies,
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
            smooth_switch_devices,
            kvl: self.kvl,
            branches: self.branches,
            traits,
            smooth: self.smooth,
            prescribed_rates: self.prescribed_rates,
            physical_unknowns,
            private_nodes: self.private_nodes,
            caps: self.caps,
            shorts: vec![],
            names: self.names,
            g,
            q,
            groups: groups.into_owned(),
            ports,
            port_backend,
            report_rail: self
                .drivers
                .iter()
                .filter(|d| d.coupling != Coupling::Sense)
                .flat_map(|d| [d.vdd, d.vss])
                .find(|&n| n != GROUND),
        };
        core.refresh_row_flags();
        core.prepare_history_caps(&counts);
        // A held VM value can enter Q even when its initial derivative is
        // zero. Use the structural columns, and never seed a physical output.
        if !self.event_bindings.is_empty() && core.q.pat.nnz() != 0 {
            let mut input = vec![false; dim];
            for slot in 0..core.q.pat.nnz() {
                input[core.q.pat.column_at(slot)] = true;
            }
            for binding in &mut self.event_bindings {
                binding.bind_charge_nodes(|id| {
                    let row = self.transitions[id.0].branch;
                    let i = core.kvl.binary_search_by_key(&row, |k| k.row).ok()?;
                    let (_, _, p, n, _) = core.linear_branches[core.kvl[i].voltage_term];
                    (n == GROUND
                        && p != GROUND
                        && input[p.0]
                        && core.private_nodes.binary_search(&p).is_ok())
                    .then_some(p)
                });
            }
        }
        let core = Arc::new(core);
        let workspace = Workspace::new(
            &core,
            &self.switches,
            &self.drivers,
            native.then(|| Arc::new(std::sync::Mutex::new(osdi::Arenas::new(self.arenas)))),
            inputs.fast_solve,
        );
        let circuit = Circuit {
            run_inputs: None,
            dcop_cache: None,
            doctor: None,
            implicit_ptc: false,
            latch_scc: false,
            dc_block_local: true,
            rail_rows: None,
            line_history,
            active_clamps: None,
            tight_initial_dc: false,
            adapter_mode: zams_api::AdapterMode::Off,
            reduced_preset: None,
            explicit_ax_static_qr: false,
            modal_rc: None,
            observations: Arc::new(self.observations),
            candidates: Default::default(),
            evolution: None,
            channels: self.channels.into(),
            legacy_line_model: false,
            topology: Arc::new(()),
            transaction: Default::default(),
            event_bindings: self.event_bindings.into(),
            transitions: self.transitions.into(),
            tral: None,
            hb_transient_control: None,
            source_limit: SourceLimit::Normal,
            trapped_flux: Vec::new(),
            floating_jump: None,
            sparse_lu_mode: Default::default(),
            ordering_policy: Default::default(),
            linear_capacity: 1,
            linear_landing: false,
            spd_ldlt: false,
            chord_depth: 1,
            condense: false,
            reduced_newton: false,
            norton_drives,
            core,
            workspace: Arc::new(std::sync::Mutex::new(workspace)),
            drivers: Drivers::new(self.drivers.into()),
            switches: self.switches.into(),
        };
        circuit.validate_assembly(behavioral_sources)
    }
}

impl Circuit {
    fn validate_assembly(self, behavioral_sources: Vec<usize>) -> Result<Self> {
        if self.core.has_negative_capacitance {
            self.validate_capacitance()?;
        }
        if !behavioral_sources.is_empty() {
            let terms = DcTerms {
                cold_init: true,
                ..DcTerms::CLEAN
            };
            let seed = self.cold_dc_seed(0., &self.core.init, terms)?;
            let bias = seed.as_deref().unwrap_or(&self.core.init);
            for index in behavioral_sources {
                let dev = &*self.core.devices[index].0;
                validate_initial_stamp(dev, bias)?;
            }
        }
        self.check_norton_shorts(None)?;
        Ok(self)
    }
}
fn floating_caps(dim: usize, caps: &[(Node, Node)]) -> Vec<Vec<usize>> {
    if caps.is_empty() {
        return Vec::new();
    }
    let mut sets = circuit_components::Components::new(dim + 1);
    for &(a, b) in caps {
        sets.join(a.0.min(dim), b.0.min(dim));
    }
    let ground = sets.root(dim);
    // Keep breadth-first order (including edge insertion order) within
    // floating components. Grounded components need no adjacency storage.
    let mut offsets = vec![0usize; dim + 1];
    for &(a, b) in caps {
        if sets.root(a.0.min(dim)) != ground {
            offsets[a.0 + 1] += 1;
            offsets[b.0 + 1] += 1;
        }
    }
    for i in 0..dim {
        offsets[i + 1] += offsets[i];
    }
    if offsets[dim] == 0 {
        return Vec::new();
    }
    let mut edges = vec![0; offsets[dim]];
    for &(a, b) in caps.iter().rev() {
        if sets.root(a.0.min(dim)) != ground {
            for (i, j) in [(a, b), (b, a)] {
                offsets[i.0 + 1] -= 1;
                edges[offsets[i.0 + 1]] = j.0;
            }
        }
    }
    offsets.remove(0);
    offsets.push(edges.len());
    let mut seen = vec![false; dim];
    let mut groups = vec![];
    for i in 0..dim {
        if seen[i] || offsets[i] == offsets[i + 1] {
            continue;
        }
        let mut group = vec![i];
        seen[i] = true;
        let mut k = 0;
        while k < group.len() {
            for &j in &edges[offsets[group[k]]..offsets[group[k] + 1]] {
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
struct Feedthrough {
    row: usize,
    terms: Vec<(usize, f64)>,
}

#[derive(Clone, Debug)]
struct PrescribedPlate {
    row: usize,
    other: Node,
    branch: usize,
    sign: f64,
    terms: Vec<(usize, f64)>,
}

// Keep the original truncation indices, including device-local slots.
// Only the iteration space is compacted, never the saved charge samples.
#[derive(Clone, Debug)]
pub(crate) struct HistoryLte {
    pub(crate) rows: Box<[(usize, Option<f64>)]>,
    pub(crate) caps: Box<[(Node, Node, f64, usize)]>,
}

// Per-row voltage drops (p, n, scale) subject to common-mode cancellation.
type WireDrops = BTreeMap<usize, Vec<(usize, usize, f64)>>;

// A plan is valid for exactly one assembled parameter set. Read-only
// workers share the cells through Arc<Core>. A parameter edit retires
// the entire group before Workspace::new binds numeric storage to it.
#[derive(Clone, Debug, Default)]
struct NumericalPlans {
    spd: std::sync::OnceLock<Result<Option<Arc<crate::sparse_lu::ldl::Plan>>>>,
    current_tone: std::sync::OnceLock<bool>,
    prescribed_plates: std::sync::OnceLock<Vec<PrescribedPlate>>,
    feedthrough: std::sync::OnceLock<Vec<Feedthrough>>,
    capacitive_drives: std::sync::OnceLock<Vec<usize>>,
    exp_projection: std::sync::OnceLock<Vec<(f64, f64)>>,
    charge_branches: std::sync::OnceLock<Vec<bool>>,
    weak_floating_return: std::sync::OnceLock<bool>,
    diode_windings: std::sync::OnceLock<BTreeMap<Node, f64>>,
    rail_feeds: std::sync::OnceLock<WireDrops>,
    shooting_wires: WireDrops,
    diode_plates: std::sync::OnceLock<BTreeMap<usize, Vec<usize>>>,
    algebraic_osdi_pins: std::sync::OnceLock<Vec<bool>>,
    history_lte: std::sync::OnceLock<HistoryLte>,
    feedback_rows: std::sync::OnceLock<Box<[usize]>>,
    series_gmin: std::sync::OnceLock<Option<Arc<[Node]>>>,
    nodeset_clamps: std::sync::OnceLock<Vec<(Node, f64)>>,
    dc_blocks: std::sync::OnceLock<Result<Arc<dc::Blocks>>>,
    newton_plan: std::sync::OnceLock<Result<crate::linear::NewtonPlan>>,
    ordered_plans: [std::sync::OnceLock<Arc<factors::NewtonSlot>>; 3],
    condense_plan: std::sync::OnceLock<Option<Arc<condense::Plan>>>,
    tral_condense_plan: std::sync::OnceLock<Option<Arc<condense::Plan>>>,
    tral_chord_columns: std::sync::OnceLock<bool>,
    checkpoint_key: std::sync::OnceLock<Result<(u64, u64)>>,
    flow_branches: std::sync::OnceLock<Vec<Vec<usize>>>,
    screened_flow: std::sync::OnceLock<FlowRows>,
    junctions: std::sync::OnceLock<JunctionRows>,
}

// Compact the voltage-only pins once for the predictor. Each range
// retains the original device and pin order, including repeated pins.
#[derive(Clone, Debug)]
struct JunctionRows {
    rows: Vec<usize>,
    ends: Vec<usize>,
}

impl JunctionRows {
    fn bind(core: &Core) -> Self {
        let mut rows = Vec::with_capacity(core.layouts.iter().map(|l| l.rows().len()).sum());
        let mut ends = Vec::with_capacity(core.layouts.len());
        for layout in core.layouts.iter() {
            rows.extend(
                layout
                    .rows()
                    .iter()
                    .copied()
                    .filter(|&i| !core.thermal[i] && !layout.has_flow_row(i)),
            );
            ends.push(rows.len());
        }
        Self { rows, ends }
    }
}

#[derive(Clone, Debug)]
struct Core {
    laws: DeviceLaws,
    // Only scatter coordinates and batch schedules. Forks must validate
    // the complete node map and flow pattern before sharing this wiring.
    native_stamps: std::sync::OnceLock<Arc<osdi::StampPlan>>,
    plans: NumericalPlans,
    env: &'static zams_api::env::ZamsEnv,
    // Inherit the same probe policy in new worker and replay workspaces.
    affine_probe_limits: Option<(f64, f64)>,
    tlines: Vec<Line>,
    delay_taps: Vec<DelayTap>,
    channel_stop: f64,
    line_bound: f64,
    wave_rows: Vec<Arc<[Node]>>,
    lumped_channels: Vec<crate::passive::Channel>,
    controlled_sources: usize,
    norton_ports: Vec<NortonPort>,
    layouts: Arc<[osdi::BoundLayout]>,
    implicit_rows: Box<[usize]>,
    branches: BTreeMap<String, Node>,
    current_rows: Vec<bool>,
    switch_initial_on: Vec<bool>,
    switch_branches: BTreeMap<usize, Node>,
    // (switch, device) for the nonlinear conductance in parallel with Roff.
    smooth_switch_devices: Vec<(usize, usize)>,
    kvl: Vec<Kvl>,
    // Same ordering as truncation_charges (assembled rows, then compact device slots).
    thermal: Vec<bool>,
    storage_rows: Vec<bool>,
    native_storage: Vec<bool>,
    implicit_storage: Vec<(usize, [f64; 2])>,
    native_voltage_rows: Vec<bool>,
    auxiliary_rows: Vec<Node>,
    row_flags: Vec<u8>,
    nonlinear_voltage_rows: Vec<usize>,
    diode_supplies: Vec<usize>,
    ic_nodes: Vec<Node>,
    physical_unknowns: usize,
    private_nodes: Vec<Node>,
    caps: Vec<(Node, Node)>,
    shorts: Vec<(Node, Node)>,
    names: crate::names::Nodes,
    g: Matrix,
    q: ChargeModel,
    traits: Traits,
    smooth: Vec<SmoothCurrent>,
    prescribed_rates: Vec<PrescribedRate>,
    groups: Vec<Vec<usize>>,
    ports: Vec<crate::lumped::PartitionPort>,
    port_backend: Option<Backend>,
    report_rail: Option<Node>,
}

const ROW_INDUCTOR: u8 = 1;
const ROW_AUXILIARY: u8 = 2;
const ROW_DC_VOLTAGE: u8 = 4;

impl Core {
    fn refresh_row_flags(&mut self) {
        let dim = self.g.dim();
        self.row_flags.clear();
        self.row_flags.resize(dim, 0);
        for &(_, _, Node(b), _) in &self.laws.inductors {
            if b < dim {
                self.row_flags[b] |= ROW_INDUCTOR;
            }
        }
        for &Node(i) in &self.auxiliary_rows {
            if i < dim {
                self.row_flags[i] |= ROW_AUXILIARY;
            }
        }
        for &i in &self.laws.dc_voltage_rows {
            if i < dim {
                self.row_flags[i] |= ROW_DC_VOLTAGE;
            }
        }
    }

    #[inline]
    fn is_inductor_row(&self, row: usize) -> bool {
        self.row_flags
            .get(row)
            .is_some_and(|&f| f & ROW_INDUCTOR != 0)
    }

    #[inline]
    fn is_auxiliary_row(&self, row: usize) -> bool {
        self.row_flags
            .get(row)
            .is_some_and(|&f| f & ROW_AUXILIARY != 0)
    }

    #[inline]
    pub(super) fn is_dc_voltage_row(&self, row: usize) -> bool {
        self.row_flags
            .get(row)
            .is_some_and(|&f| f & ROW_DC_VOLTAGE != 0)
    }
}
// Everything rebound from device cards at a fixed layout. Build and restamp
// share this initializer so native policy and temperature scaling cannot drift.
#[derive(Clone, Debug)]
struct FluxLoop {
    tree: Node,
    sign: f64,
    scale: f64,
    nonlinear: Option<Arc<flux::ParallelFlux>>,
}

#[derive(Clone, Debug)]
struct DeviceLaws {
    nport_origin: Option<(String, SourceLine)>,
    flux_loops: BTreeMap<Node, FluxLoop>,
    die: thermal::Die,
    has_behavioral_sources: bool,
    difference_inputs: BTreeMap<Node, [Node; 2]>,
    aperiodic_behavioral_sources: Vec<usize>,
    passive_rlc: bool,
    prediction_topology: bool,
    dc_prediction: bool,
    temperature: f64,
    rf_ports: Vec<RfPort>,
    itl1: usize,
    tolerances: [f64; 3],
    flux_rate_atol: f64,
    gmin: f64,
    origins: diagnosis::Origins,
    heat_capacity: Vec<f64>,
    memoryless_nonlinear_ramp: bool,
    temperature_rows: Vec<usize>,
    dc_voltage_rows: Vec<usize>,
    gmin_nodes: Vec<Node>,
    nodeset: Vec<(Node, f64)>,
    capacitor_ic: Vec<CapacitorIc>,
    jfet_ic: Vec<JfetIc>,
    stateful: bool,
    disk_limiters: bool,
    osdi05: bool,
    osdi_accept: bool,
    osdi_events: bool,
    osdi_absdelay: bool,
    osdi_final_step: bool,
    diode_charge_count: usize,
    external_devices: Vec<usize>,
    coupled_windings: bool,
    ideal_turns: BTreeMap<Node, (Node, f64)>,
    only_diode_charges: bool,
    pure_osdi_transient: bool,
    replayable_limiters: bool,
    recipes: Arc<[(osdi::ArenaRecipe, zams_osdi::PurityReport)]>,
    init: Vec<f64>,
    sens_devices: sens::Devices,
    dc_chords: Vec<Node>,
    numerical_shunts: std::ops::Range<usize>,
    resistors: Vec<(Node, Node, f64)>,
    resistor_noise_streams: Vec<u64>,
    resistor_branches: BTreeMap<usize, Node>,
    resistor_temperatures: BTreeMap<usize, f64>,
    resistor_models: BTreeMap<usize, crate::ResistorNoise>,
    inductors: Vec<(Node, Node, Node, f64)>,
    capacitors: Vec<(Node, Node, f64)>,
    has_negative_capacitance: bool,
    linear_branches: Vec<(Node, Node, Node, Node, f64)>,
    named_sources: BTreeMap<String, NamedSource>,
    sources: Vec<(Node, Node, Source)>,
    // Optional DC operating bias of an otherwise time-varying source.
    source_bias: Vec<Option<f64>>,
    diodes: Vec<Diode>,
    diode_instances: Vec<DiodeInstance>,
    bjts: Vec<Arc<Bjt>>,
    jfets: Vec<Arc<crate::device::jfet::Jfet>>,
    charge_devices: Vec<(String, usize, usize)>,
    devices: Vec<Device>,
    mos1_group: Vec<(usize, Arc<Mos1>)>,
    damping_devices: Vec<usize>,
    breaks: Vec<f64>,
    source_jumps: Vec<f64>,
    pulse_resets: Vec<usize>,
    pwl_resets: Vec<usize>,
    periodic_current_jumps: std::collections::BTreeSet<usize>,
    rate_guards: Vec<RateGuard>,
    derivative_guards: Vec<DerivativeGuard>,
    stepped_voltages: Vec<(Node, Node, Node)>,
    exp_edges: Vec<(f64, f64)>,
    has_periodic_source: bool,
}

impl std::ops::Deref for Core {
    type Target = DeviceLaws;

    fn deref(&self) -> &DeviceLaws {
        &self.laws
    }
}

impl std::ops::DerefMut for Core {
    fn deref_mut(&mut self) -> &mut DeviceLaws {
        &mut self.laws
    }
}

impl Core {
    // At a switch edge C/h can overwhelm even a low-ohm return. Sum
    // the linear plates before adding C/h, leaving separate nonlinear
    // charge groups on their ordinary transient equations. A fixed-charge
    // jump still needs one static KCL equation for every floating group.
    fn projection_groups(&self, transient: bool) -> impl Iterator<Item = &Vec<usize>> {
        self.groups.iter().filter(move |group| {
            !transient
                || self.q.switched_diffusion.is_empty()
                || group.iter().all(|&i| self.q.kind[i] == StorageKind::Linear)
        })
    }

    fn projects_transient(&self) -> bool {
        self.projects_floating_kcl()
            || (!self.ideal_turns.is_empty()
                && self.groups.is_empty()
                && !(self.traits.osdi && self.traits.nl_charge))
    }

    // Built-in junctions store equal and opposite charges, so their
    // displacement currents cancel in a floating component just like
    // those of a linear capacitor.
    fn projects_floating_kcl(&self) -> bool {
        if self.groups.is_empty() || (self.traits.osdi && self.traits.nl_charge) {
            return false;
        }
        if !self.traits.nonlinear() {
            return true;
        }
        *self.plans.weak_floating_return.get_or_init(|| {
            if !self.q.switched_diffusion.is_empty() {
                return self.projection_groups(true).next().is_some();
            }
            if !self.only_diode_charges
                && self
                    .groups
                    .iter()
                    .flatten()
                    .any(|&i| self.q.kind[i] != StorageKind::Linear)
            {
                return false;
            }
            // The same projection replaces dependent winding fluxes with
            // the turns constraint. Even a well-grounded pair of capacitor
            // plates must keep that constraint at perfect coupling.
            if !self.ideal_turns.is_empty() {
                return true;
            }
            // Delta Newton and passive elimination can retain the individual
            // plate equations when every plate has a strong resistive return.
            // A drop of VNTOL across a weak link can hide inside ABSTOL.
            let [_, abstol, vntol] = self.tolerances;
            let ground = self.init.len();
            let mut paths = circuit_components::Components::new(ground + 1);
            for &(p, n, r) in &self.resistors {
                if r > 0. && r * abstol < vntol {
                    paths.join(p.0.min(ground), n.0.min(ground));
                }
            }
            let root = paths.root(ground);
            self.groups.iter().flatten().any(|&i| paths.root(i) != root)
        })
    }

    fn prepare_history_caps(&mut self, counts: &[usize]) {
        // A single grounded capacitor has the same charge and tolerance
        // as its diagonal LTE row. Keep just that row, unless a device,
        // flow variable or another storage element changes its meaning.
        let covered = |&(p, n, cap): &(Node, Node, f64)| {
            let i = if n == GROUND {
                p
            } else if p == GROUND {
                n
            } else {
                return false;
            };
            i != GROUND
                && counts[i.0] == 1
                && !self.current_rows[i.0]
                && !self.native_storage[i.0]
                && self.q.kind[i.0] == StorageKind::Linear
                && matches!(self.q.lin.row(i.0), [(j, c)] if *j == i.0 && *c == cap)
        };
        // Identical parallel branches also produce the same score and
        // TopFive index. Preserve the physical stamp and sensitivity order.
        if self.capacitors.iter().any(covered) || self.capacitors.windows(2).any(|w| w[0] == w[1]) {
            self.q.history_caps = Some(
                self.capacitors
                    .chunk_by(|a, b| a == b)
                    .map(|run| run[0])
                    .filter(|c| !covered(c))
                    .collect(),
            );
        }
    }

    fn retire_plans(&mut self) {
        self.plans = NumericalPlans::default();
    }

    // A SIN offset has unit derivative at every time, including the DC
    // initialization. An explicit operating bias takes precedence.
    fn dc_bias(&self, index: usize) -> Option<f64> {
        self.explicit_bias(index)
            .or_else(|| match &self.sources[index].2 {
                Source::Analytic(w) => w.hb_sin_parameters(w.max_frequency()).map(|sin| sin.offset),
                _ => None,
            })
    }

    fn explicit_bias(&self, index: usize) -> Option<f64> {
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
    // Preserve the exact source factor in native sample identities.
    SourceStep(u64),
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
    fast_residual: bool,
    init: bool,
    limit: bool,
    analysis: Analysis,
}
impl EvalMode {
    fn with_sources(mut self, terms: DcTerms) -> Self {
        if self.analysis == Analysis::Dc && terms.alpha != 1. {
            self.analysis = Analysis::SourceStep(terms.alpha.to_bits());
        }
        self
    }

    const SAMPLE: Self = Self {
        fast_residual: false,
        init: false,
        limit: false,
        analysis: Analysis::Tran,
    };
}

const STORAGE_FAILURE: &str = "storage evaluation failed:";

pub(crate) fn is_storage_error(cause: &crate::api::AmsError) -> bool {
    matches!(cause, crate::api::AmsError::ProtocolViolation(msg) if msg.starts_with(STORAGE_FAILURE))
}

fn check_storage(dev: &dyn DeviceEval, local: &[f64], stamp: &LocalStamp) -> Result<()> {
    // Behavioral storage uses the first row of Q, or F for a flux loop.
    if stamp.q.first().is_some_and(|v| !v.is_finite())
        || stamp.f.first().is_some_and(|v| !v.is_finite())
    {
        if let Some(reason) = dev.storage_error(local) {
            return Err(error(format!("{STORAGE_FAILURE} {reason}")));
        }
    }
    Ok(())
}

fn validate_initial_stamp(dev: &dyn DeviceEval, bias: &[f64]) -> Result<()> {
    let mut sample = LocalStamp::default();
    let mut local = Vec::new();
    evaluate(dev, 0., bias, EvalMode::SAMPLE, &mut local, &mut sample);
    check_storage(dev, &local, &sample)?;
    sample
        .validate(
            dev.nodes().len(),
            dev.has_nonlinear_charge() && dev.charge_conserving_terminals(),
        )
        .map_err(|e| match (dev.behavioral_source(), e) {
            (Some(name), crate::api::AmsError::ProtocolViolation(msg)) => {
                error(format!("{name}: {msg}"))
            }
            (_, e) => e,
        })
}

fn evaluate(
    dev: &dyn DeviceEval,
    t: f64,
    x: &[f64],
    mode: EvalMode,
    local: &mut Vec<f64>,
    out: &mut LocalStamp,
) -> crate::EvalFlags {
    // Sample buffers can change owners even when their dimensions match.
    out.clear(dev.nodes().len());
    evaluate_cleared(dev, t, x, mode, local, out)
}

fn evaluate_cleared(
    dev: &dyn DeviceEval,
    t: f64,
    x: &[f64],
    mode: EvalMode,
    local: &mut Vec<f64>,
    out: &mut LocalStamp,
) -> crate::EvalFlags {
    local.clear();
    local.extend(dev.nodes().iter().map(|&i| voltage(x, i)));
    let point = EvalPoint {
        x: local,
        time: t,
        init_lim: mode.init,
        enable_lim: mode.limit,
        tran: mode.analysis == Analysis::Tran,
    };
    if mode.analysis == Analysis::Ac {
        dev.evaluate_ac(&point, out)
    } else {
        dev.evaluate(&point, out)
    }
}
/// Explicit CLI selection keeps experiments isolated even when tolerance
/// overrides make the two reduced presets numerically indistinguishable.
#[derive(Clone, Copy, Debug)]
pub enum ReducedPreset {
    Ax,
    Mx { reference_max_step: f64 },
}

#[derive(Debug)]
enum ModalReduction {
    Ritz(ModalOptions),
    Lanczos {
        band: Band,
        order: usize,
        tolerance: f64,
    },
}

// Keep the time-zero controls separate from the evolving accepted snapshot.
// These are COW handles, never a link to a previous workspace or trajectory.
#[derive(Clone, Debug)]
pub(crate) struct RunInputs {
    editing: Option<InputEdit>,
    switches: Arc<[Switch]>,
    drivers: Drivers,
    transitions: Arc<[crate::vams::Transition]>,
    norton_drives: Arc<[NortonRamp]>,
}

#[derive(Clone, Copy, Debug)]
enum InputEdit {
    Driver(usize),
    Switch(usize),
}

#[derive(Clone, Debug)]
pub struct Circuit {
    doctor: Option<Arc<std::sync::Mutex<doctor::Capture>>>,
    pub(crate) run_inputs: Option<Arc<RunInputs>>,
    dcop_cache: Option<DcopCache>,
    pub(crate) implicit_ptc: bool,
    pub(crate) latch_scc: bool,
    dc_block_local: bool,
    pub(crate) rail_rows: Option<Arc<[usize]>>,
    adapter_mode: zams_api::AdapterMode,
    pub(crate) reduced_preset: Option<ReducedPreset>,
    explicit_ax_static_qr: bool,
    modal_rc: Option<Arc<ModalReduction>>,
    // Bindings may be resolved on any sibling, even after a worker starts.
    observations: Arc<ObservationRegistry>,
    candidates: Arc<[Arc<ModalPencil>]>,
    pub(crate) evolution: Option<Arc<ModalLayout>>,
    // The deck retains all ICs for diagnostics. Only independent voltage
    // clamps replace KCL in the initial operating point and its adjoint.
    active_clamps: Option<Arc<[Node]>>,
    tight_initial_dc: bool,
    pub(crate) line_history: Arc<[LineHistory]>,
    pub(crate) channels: Arc<[crate::passive::Channel]>,
    pub(crate) legacy_line_model: bool,
    transaction: Arc<std::sync::Mutex<()>>,
    pub(crate) topology: Arc<()>,
    pub(crate) event_bindings: Arc<[crate::vams::EventBinding]>,
    pub(crate) transitions: Arc<[crate::vams::Transition]>,
    pub(crate) tral: Option<TralConfig>,
    // Analysis controls carried by a circuit taken from a simulator.
    source_limit: SourceLimit,
    trapped_flux: Vec<(Node, f64)>,
    // Belongs to the accepted circuit snapshot, never to its shared workspace.
    pub(crate) floating_jump: Option<f64>,
    pub(crate) hb_transient_control: Option<&'static str>,
    pub(crate) sparse_lu_mode: crate::SparseLuMode,
    pub(crate) ordering_policy: crate::OrderingPolicy,
    pub(crate) linear_capacity: usize,
    linear_landing: bool,
    pub(crate) spd_ldlt: bool,
    pub(crate) chord_depth: u8,
    pub(crate) condense: bool,
    pub(crate) reduced_newton: bool,
    pub(crate) norton_drives: Arc<[NortonRamp]>,
    workspace: Arc<std::sync::Mutex<Workspace>>,
    core: Arc<Core>,
    pub(crate) drivers: Drivers,
    pub(crate) switches: Arc<[Switch]>,
}

#[derive(Debug, Default)]
struct Observations {
    rows: std::collections::BTreeSet<usize>,
    full: bool,
}

#[derive(Debug, Default)]
struct ObservationRegistry {
    bindings: std::sync::Mutex<Observations>,
    version: AtomicU64,
}

impl ObservationRegistry {
    fn observe(&self, row: usize) {
        let mut bindings = self.bindings.lock().unwrap();
        if bindings.rows.insert(row) {
            self.version.fetch_add(1, Ordering::Release);
        }
    }

    fn observe_all(&self) {
        let mut bindings = self.bindings.lock().unwrap();
        if !bindings.full {
            bindings.full = true;
            self.version.fetch_add(1, Ordering::Release);
        }
    }
}

/// The native scatter and external Node handles require stable full indices.
/// Keep unused slots at zero. Only the active spans are integration rows.
/// This immutable layout survives dropping a Newton plan or forking a worker.
#[derive(Debug)]
pub(crate) struct ModalLayout {
    pencils: Vec<Arc<ModalPencil>>,
    replaced: Vec<bool>,
    checked_observations: AtomicU64,
    active: Vec<std::ops::Range<usize>>,
    active_rows: Vec<usize>,
    padding_factors: Vec<u64>,
    charge: ChargeModel,
    flow: FlowRows,
    storage: Vec<bool>,
    connections: Vec<(Node, Node)>,
    history: std::sync::OnceLock<HistoryLte>,
    feedback: std::sync::OnceLock<Box<[usize]>>,
}

impl ModalLayout {
    fn new(core: &Core, pencils: Vec<Arc<ModalPencil>>, version: u64) -> Self {
        let n = core.init.len();
        let mut replaced = vec![false; n];
        let mut live = vec![true; n];
        let mut storage = core.storage_rows.clone();
        let mut charge = core.q.clone();
        for p in &pencils {
            for &i in &p.rows {
                replaced[i] = true;
                live[i] = false;
                storage[i] = false;
                charge.shared_caps[i] = false;
                charge.floating_plate[i] = false;
            }
        }
        let keep = |p: Node| p == GROUND || !replaced[p.0];
        // Rebuild the unlimited endpoint equations independently of the
        // Schur factor. KCL is checked on the actual port and modal rows,
        // including the external devices and the original source terms.
        let mut branches: Vec<_> = core
            .linear_branches
            .iter()
            .copied()
            .filter(|&(p, n, c, d, _)| keep(p) && keep(n) && keep(c) && keep(d))
            .collect();
        let mut connections: Vec<_> = core
            .caps
            .iter()
            .copied()
            .filter(|&(p, n)| keep(p) && keep(n))
            .collect();
        charge.history_caps = Some(
            core.q
                .history_caps
                .as_ref()
                .unwrap_or(&core.capacitors)
                .iter()
                .copied()
                .filter(|&(p, n, _)| keep(p) && keep(n))
                .collect(),
        );
        for matrix in [&mut charge.lin, &mut charge.pat] {
            for i in 0..n {
                if replaced[i] {
                    matrix.replace_row(i, Vec::new());
                } else if matrix.row(i).iter().any(|&(j, _)| replaced[j]) {
                    matrix.replace_row(
                        i,
                        matrix
                            .row(i)
                            .iter()
                            .copied()
                            .filter(|&(j, _)| !replaced[j])
                            .collect(),
                    );
                }
            }
        }
        for p in &pencils {
            for (a, &i) in p.ports.iter().enumerate() {
                charge.shared_caps[i] = false;
                charge.floating_plate[i] = false;
                storage[i] |= p.ce[a][a] > 0.;
                charge.lin.add(i, i, -p.taps[a].1);
                // Monitor differential port charge as well as total Q.
                // A biased plate or a common-mode excursion can conceal
                // a much smaller transition on the opposite plate.
                let caps = charge.history_caps.as_mut().unwrap();
                for (b, &j) in p.ports[..a].iter().enumerate() {
                    let cap = -p.ce[a][b];
                    if cap > 0. {
                        caps.push((Node(i), Node(j), cap));
                    }
                }
                // Stamp the static port operator as transfers and shunts.
                // KCL scales must reflect branch currents, including at a
                // large common mode where separate G_ij*v_j terms cancel.
                let shunt = p.s0[a].iter().sum::<f64>();
                if shunt != 0. {
                    branches.push((Node(i), GROUND, Node(i), GROUND, shunt));
                }
                for (b, &j) in p.ports.iter().enumerate() {
                    if b < a && p.s0[a][b] != 0. {
                        branches.push((Node(i), Node(j), Node(i), Node(j), -p.s0[a][b]));
                    }
                    charge.lin.add(i, j, p.ce[a][b]);
                    charge.pat.add(i, j, p.ce[a][b]);
                }
            }
            for ((&i, &(g, c)), y) in p.rows.iter().zip(&p.diagonal).zip(&p.coupling) {
                live[i] = true;
                storage[i] = true;
                branches.push((Node(i), GROUND, Node(i), GROUND, g));
                // Score the mode's own C*z as well as total C*z + Y*v.
                // The two can cancel during a fast change of port bias.
                charge
                    .history_caps
                    .as_mut()
                    .unwrap()
                    .push((Node(i), GROUND, c));
                charge.lin.add(i, i, c);
                charge.pat.add(i, i, c);
                for (&j, &cap) in p.ports.iter().zip(y) {
                    if cap != 0. {
                        connections.push((Node(i), Node(j)));
                        for m in [&mut charge.lin, &mut charge.pat] {
                            m.add(i, j, cap);
                            m.add(j, i, cap);
                        }
                    }
                }
            }
        }
        charge.lin.freeze();
        charge.pat.freeze();
        charge.sparse_linear_rows = None;
        charge.diagonal_charge = None;
        let mut active = Vec::new();
        let mut start = 0;
        for (i, &used) in live.iter().enumerate() {
            if !used {
                if start < i {
                    active.push(start..i);
                }
                start = i + 1;
            }
        }
        if start < n {
            active.push(start..n);
        }
        let active_rows = active.iter().flat_map(|r| r.clone()).collect();
        // A zero byte in the trajectory checksum only multiplies the
        // running word. Fold each invariant padding run once at setup.
        let mut end = 0;
        let padding_factors = active
            .iter()
            .chain(std::iter::once(&(n..n)))
            .map(|r| {
                let factor = (end..r.start).fold(1, |h, _| crate::fnv1a(h, &[0; 8]));
                end = r.end;
                factor
            })
            .collect();
        Self {
            pencils,
            replaced,
            checked_observations: AtomicU64::new(version),
            active,
            active_rows,
            padding_factors,
            charge,
            storage,
            connections,
            flow: FlowRows::bind(n, &branches),
            history: Default::default(),
            feedback: Default::default(),
        }
    }

    // Preserve the full MNA byte stream, including its positive zeros,
    // without loading any of the discarded interior slots.
    pub(crate) fn hash_rows(&self, mut h: u64, x: &[f64]) -> u64 {
        for (r, &pad) in self.active.iter().zip(&self.padding_factors) {
            h = h.wrapping_mul(pad);
            for v in &x[r.clone()] {
                h = crate::fnv1a(h, &v.to_bits().to_le_bytes());
            }
        }
        h.wrapping_mul(self.padding_factors[self.active.len()])
    }
}

pub(crate) fn active_ranges(
    spans: &[std::ops::Range<usize>],
    start: usize,
    len: usize,
) -> impl Iterator<Item = std::ops::Range<usize>> + '_ {
    let first = spans.partition_point(|r| r.end <= start);
    spans[first..]
        .iter()
        .take_while(move |r| r.start < start + len)
        .map(move |r| r.start.saturating_sub(start)..(r.end - start).min(len))
}

impl Circuit {
    fn observe_node(&self, node: Option<Node>) -> Option<Node> {
        let node = node?;
        if node != GROUND {
            // Publish the request even if this clone already knows the
            // voltage is unavailable. Its siblings can have other layouts.
            self.observations.observe(node.0);
            // A late lookup must never expose a mode as a node voltage.
            if self.evolution.as_ref().is_some_and(|m| m.replaced[node.0]) {
                return None;
            }
        }
        Some(node)
    }

    pub(crate) fn active_spans(&self) -> Option<&[std::ops::Range<usize>]> {
        self.evolution.as_ref().map(|m| m.active.as_slice())
    }

    pub(crate) fn active_rows(&self) -> Option<&[usize]> {
        self.evolution.as_ref().map(|m| m.active_rows.as_slice())
    }

    pub(crate) fn fill_active<'a>(
        &self,
        buffer: &'a mut Vec<f64>,
        mut value: impl FnMut(usize) -> f64,
    ) -> &'a mut [f64] {
        buffer.resize(self.core.init.len(), 0.);
        if let Some(spans) = self.active_spans() {
            for span in spans {
                for i in span.clone() {
                    buffer[i] = value(i);
                }
            }
        } else {
            for (i, dst) in buffer.iter_mut().enumerate() {
                *dst = value(i);
            }
        }
        buffer
    }

    fn transient_charge(&self) -> &ChargeModel {
        self.evolution.as_ref().map_or(&self.core.q, |m| &m.charge)
    }

    pub(crate) fn clear_evolution(&mut self) {
        self.evolution = None;
        self.candidates = Default::default();
    }

    pub(crate) fn modal_slot(&self, i: usize) -> bool {
        self.evolution.as_ref().is_some_and(|m| m.replaced[i])
    }

    // A real pole has negative trapezoidal amplification if h > 2*C/G.
    // Test the signed modal voltage directly. A resolved alternating
    // tail merits one Gear damping interval, never a physical zero-crossing
    // rejection. Shifts of a port bias alone do not contribute to z's rate.
    pub(crate) fn modal_ringing(
        &self,
        h: f64,
        first: &[f64],
        last: &[f64],
        atol: f64,
        rtol: f64,
    ) -> bool {
        let Some(m) = &self.evolution else {
            return false;
        };
        m.pencils.iter().any(|p| {
            p.rows.iter().zip(&p.diagonal).any(|(&i, &(g, c))| {
                let (a, b) = (first[i], last[i]);
                h * g > 2. * c
                    && a * b < 0.
                    && a.abs().min(b.abs()) > 16. * (atol + rtol * a.abs().max(b.abs()))
            })
        })
    }

    pub(crate) fn prepare_evolution(&mut self, x: &[f64]) -> Result<()> {
        let Some(ReducedPreset::Mx { reference_max_step }) = self.reduced_preset else {
            return Ok(());
        };
        let core = &self.core;
        if x.len() <= condense::reduced::MIN_MODAL_ROWS
            || self.modal_rc.is_some()
            || core.has_negative_capacitance
            || !core.ic_nodes.is_empty()
            || !core.capacitor_ic.is_empty()
            || !core.groups.is_empty()
            || !self.channels.is_empty()
            || !core.ports.is_empty()
            || !core.source_jumps.is_empty()
            || !core.pulse_resets.is_empty()
            || !self.event_bindings.is_empty()
            || !self.transitions.is_empty()
            || self.initial_source_jump()
        {
            return Ok(());
        }
        let mut observed = vec![false; x.len()];
        {
            let bindings = self.observations.bindings.lock().unwrap();
            if bindings.full {
                return Ok(());
            }
            for &i in &bindings.rows {
                observed[i] = true;
            }
        }
        let mut w = self.workspace.lock().unwrap();
        if !w.prepare_reduced(self) {
            return Ok(());
        }
        let plan = w.reduced.as_mut().unwrap();
        let Some(assembler) = &mut plan.assembler else {
            return Ok(());
        };
        // A one-port RC network with no resistive ground return can
        // exchange the port and ground. Determine the actual ground taps
        // from branches, never from a cancellation-prone matrix row sum.
        let ground_pin = |a: Node, b: Node| match (a, b) {
            (GROUND, GROUND) => None,
            (GROUND, n) | (n, GROUND) => Some(n.0),
            _ => None,
        };
        let mut shunts = vec![Some(0.); x.len()];
        for &(a, b, _, _, _) in &core.linear_branches {
            if let Some(i) = ground_pin(a, b) {
                shunts[i] = None;
            }
        }
        for &(a, b, c) in &core.capacitors {
            if let Some(i) = ground_pin(a, b) {
                if let Some(cap) = &mut shunts[i] {
                    *cap += c;
                }
            }
        }
        self.candidates = assembler
            .certify_evolution(reference_max_step, x, &observed, &shunts)
            .into();
        Ok(())
    }

    // Current probes and guards can be installed with raw Node handles
    // after initialization. Check their live terminals before each step.
    // Once reduced there is no physical history to return to a new probe.
    fn monitored(
        guards: &[crate::SsE2l],
        probes: &[crate::CurrentProbe],
        includes: impl Fn(usize) -> bool,
    ) -> bool {
        use crate::Threshold;
        let touches = |n: Node| n != GROUND && includes(n.0);
        probes.iter().any(|p| touches(p.p) || touches(p.n))
            || guards.iter().any(|guard| {
                touches(guard.pad)
                    || match guard.threshold {
                        Threshold::Nonlinear { .. } => true,
                        Threshold::Differential { reference, .. } => touches(reference),
                        Threshold::Ratio { vdd, vss, .. } => touches(vdd) || touches(vss),
                        _ => false,
                    }
            })
    }

    pub(crate) fn check_modal_monitors(
        &self,
        guards: &[crate::SsE2l],
        probes: &[crate::CurrentProbe],
    ) -> Result<()> {
        self.check_modal_layout(self.evolution.as_deref(), guards, probes)
    }

    pub(crate) fn check_modal_layout(
        &self,
        layout: Option<&ModalLayout>,
        guards: &[crate::SsE2l],
        probes: &[crate::CurrentProbe],
    ) -> Result<()> {
        if let Some(layout) = layout {
            let version = self.observations.version.load(Ordering::Acquire);
            if (version != 0
                && version != layout.checked_observations.load(Ordering::Relaxed)
                && !self.recheck_observations(layout))
                || Self::monitored(guards, probes, |i| layout.replaced[i])
            {
                return Err(error(
                    "cannot monitor a reduced interior after transient start",
                ));
            }
        }
        Ok(())
    }

    #[cold]
    fn recheck_observations(&self, layout: &ModalLayout) -> bool {
        let bindings = self.observations.bindings.lock().unwrap();
        if bindings.full || bindings.rows.iter().any(|&i| layout.replaced[i]) {
            return false;
        }
        // Publish only the version inspected under the lock. A veto must
        // remain visible on every retry and on every clone of this layout.
        layout.checked_observations.store(
            self.observations.version.load(Ordering::Relaxed),
            Ordering::Relaxed,
        );
        true
    }

    fn compatible_modal_rows(
        bindings: &Observations,
        p: &ModalPencil,
        guards: &[crate::SsE2l],
        probes: &[crate::CurrentProbe],
    ) -> bool {
        !bindings.full
            && !p.rows.iter().any(|i| bindings.rows.contains(i))
            && !Self::monitored(guards, probes, |i| p.rows.contains(&i))
    }

    // Some clients bind .meas after Simulator::new. Keep DC physical until
    // all time-zero observations have been sampled. A cold continuation
    // already owns the transformed samples and only needs the same layout.
    pub(crate) fn activate_evolution(
        &mut self,
        dc: &mut Arc<[f64]>,
        guards: &[crate::SsE2l],
        probes: &[crate::CurrentProbe],
    ) -> Result<bool> {
        if self.candidates.is_empty() {
            return Ok(false);
        }
        let (pencils, version) = {
            let bindings = self.observations.bindings.lock().unwrap();
            let pencils: Vec<_> = self
                .candidates
                .iter()
                .filter(|p| Self::compatible_modal_rows(&bindings, p, guards, probes))
                .cloned()
                .collect();
            (pencils, self.observations.version.load(Ordering::Relaxed))
        };
        if pencils.is_empty() {
            return Ok(false);
        }
        let layout = ModalLayout::new(&self.core, pencils, version);
        {
            let mut w = self.workspace.lock().unwrap();
            if w.mx_lanczos_disabled {
                return Ok(false);
            }
            if let Some(plan) = &mut w.reduced {
                plan.bind_evolution(&layout)?;
            }
            w.newton_scratch.reset_charge_rings();
        }
        let x = Arc::make_mut(dc);
        for p in &layout.pencils {
            for &i in &p.rows {
                x[i] = 0.;
            }
        }
        self.evolution = Some(Arc::new(layout));
        Ok(true)
    }

    // The per-row Trap controller has two live states (0 and 1).
    // An eliminated row has no turn history. Reserve a third state on
    // the first padding slot to encode the block's coordinate system in
    // the existing checked image, without altering any numerical state.
    const MODAL_PADDING: usize = 2;

    pub(crate) fn save_modal_rows(&self, turns: &mut Arc<[usize]>) {
        if let Some(layout) = &self.evolution {
            let turns = Arc::make_mut(turns);
            for p in &layout.pencils {
                turns[p.rows[p.diagonal.len()]] = Self::MODAL_PADDING;
            }
        }
    }

    // A restore must use every marked block or fail before installing any
    // state. Unlike cold activation it cannot keep a newly observed block
    // physical, since its physical history is absent from the image.
    pub(crate) fn restore_modal_rows(
        &self,
        turns: &mut Arc<[usize]>,
        guards: &[crate::SsE2l],
        probes: &[crate::CurrentProbe],
    ) -> Result<Option<Arc<ModalLayout>>> {
        if self.candidates.is_empty() {
            return Ok(None);
        }
        let bindings = self.observations.bindings.lock().unwrap();
        let mut pencils = Vec::new();
        for p in self.candidates.iter() {
            let row = p.rows[p.diagonal.len()];
            if turns[row] == Self::MODAL_PADDING {
                if !Self::compatible_modal_rows(&bindings, p, guards, probes) {
                    return Err(error("cannot restore a monitored reduced interior"));
                }
                Arc::make_mut(turns)[row] = 0;
                pencils.push(p.clone());
            }
        }
        let version = self.observations.version.load(Ordering::Relaxed);
        drop(bindings);
        Ok((!pencils.is_empty()).then(|| Arc::new(ModalLayout::new(&self.core, pencils, version))))
    }

    pub(crate) fn hash_evolution(&self, hash: &mut crate::fingerprint::Digest) {
        // The disk loader verifies the candidate set before .meas binds.
        // Which of those candidates actually ran is controller state.
        if !self.candidates.is_empty() {
            hash.bytes(b"mx modal coordinates v2");
            for p in self.candidates.iter() {
                for rows in [&p.rows, &p.ports] {
                    hash.word(rows.len() as u64);
                    for &i in rows {
                        hash.word(i as u64);
                    }
                }
                hash.word(p.diagonal.len() as u64);
                for &(g, c) in &p.diagonal {
                    hash.numbers(&[g, c]);
                }
                for row in p.coupling.iter().chain(&p.s0).chain(&p.ce) {
                    hash.numbers(row);
                }
            }
        }
    }
}

/// Fixed R/C contributions to the raw MNA Jacobians. Triplets are
/// (row, column, value) in circuit coordinates, with ground omitted.
/// Parallel contributions retain their stamp order and must be summed.
#[derive(Clone, Debug, PartialEq)]
pub struct PassiveLinearDecomposition {
    pub g_lin: Vec<(usize, usize, f64)>,
    pub c_lin: Vec<(usize, usize, f64)>,
    pub active: ActiveStampSummary,
}

/// Stamp families left outside the fixed R/C matrices. Counts describe
/// registrations, so a composite model can contribute to multiple families.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ActiveStampSummary {
    pub osdi_instances: usize,
    pub diodes: usize,
    /// All DeviceEval registrations, including behavioral R/C and diode charge.
    pub devices: usize,
    /// Includes placeholder voltage branches for behavioral laws.
    pub voltage_sources: usize,
    /// Includes smooth current laws.
    pub current_sources: usize,
    pub controlled_sources: usize,
    pub inductors: usize,
    pub switches: usize,
    pub drivers: usize,
    pub norton_ports: usize,
    pub transmission_lines: usize,
    pub delay_taps: usize,
    pub channels: usize,
    pub shorts: usize,
}

/// OSDI instances served during one iteration, counted once per instance.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TralBlockActivityStats {
    pub block: usize,
    pub active: usize,
    pub latent: usize,
    /// No per-instance request, for example on a whole-circuit cache hit.
    pub idle: usize,
}

// One u64 dirty mask per circuit_probe batch, in arena order.
const TRAL_BATCH: usize = u64::BITS as usize;

impl TralBlockActivityStats {
    fn observe(&mut self, old: &TralArenaStats, new: &TralArenaStats) {
        if new.latent_hits > old.latent_hits {
            self.latent += 1;
        } else if new.active_evals > old.active_evals {
            self.active += 1;
        } else {
            self.idle += 1;
        }
    }
}

// A passive row can fail without implicating any affine stamp. Leave
// unrelated anchors intact and let the caller handle a balance miss.
fn wake_failed_rows(native: &mut Native, rows: &[bool]) -> bool {
    native.wake_dormant_rows(rows, None) || native.wake_latent_on_rows(Some(rows))
}

// Keep the true stage entry at zero. A restamp after one or many wakes
// consumes a retry, but is not evidence of slow Newton convergence.
#[derive(Default)]
struct PivotProgress {
    ordinary: usize,
}

impl PivotProgress {
    fn iteration(&mut self, iter: usize, woke: bool) -> usize {
        if iter == 0 {
            return 0;
        }
        if woke {
            return 1;
        }
        self.ordinary += 1;
        self.ordinary
    }
}

// Reduced plans exclude ideal shorts, so F and Q share a row. Include
// tied pins separately, in instance order and then local descriptor order.
#[derive(Debug, Default)]
struct EndpointRefresh {
    rows: Vec<usize>,
    ranges: Vec<std::ops::Range<usize>>,
    slots: Vec<(usize, usize)>,
    #[cfg(test)]
    calls: Vec<u64>,
}

impl EndpointRefresh {
    fn new<'a>(n: usize, layouts: impl Iterator<Item = &'a [usize]> + Clone) -> Self {
        let mut counts = vec![0; n];
        for &r in layouts.clone().flatten() {
            counts[r] += 1;
        }
        let mut plan = Self::default();
        for (r, count) in counts.iter_mut().enumerate() {
            if *count < 2 {
                *count = usize::MAX;
                continue;
            }
            let start = plan.slots.len();
            plan.rows.push(r);
            plan.ranges.push(start..start + *count);
            plan.slots.resize(start + *count, (0, 0));
            *count = start;
        }
        for (i, rows) in layouts.enumerate() {
            for (j, &r) in rows.iter().enumerate() {
                if counts[r] != usize::MAX {
                    plan.slots[counts[r]] = (i, j);
                    counts[r] += 1;
                }
            }
        }
        plan
    }

    fn sum_shared(
        &self,
        f: &mut [f64],
        scale: &mut [f64],
        q: &mut [f64],
        sample: impl Fn(usize, usize) -> [f64; 2],
    ) {
        for (&r, range) in self.rows.iter().zip(&self.ranges) {
            let (mut flow, mut magnitude, mut charge) = (0., 0., 0.);
            for &(i, j) in &self.slots[range.clone()] {
                let [fi, qi] = sample(i, j);
                flow += fi;
                magnitude += fi.abs();
                charge += qi;
            }
            f[r] = flow;
            scale[r] = magnitude;
            q[r] = charge;
        }
    }

    fn displaced(image: &TralImage, i: usize, rows: &[usize], x: &[f64]) -> bool {
        image.anchors[i].as_ref().is_some_and(|a| {
            rows.iter()
                .zip(&a.rows)
                .any(|(&r, v)| x[r].to_bits() != v[0].to_bits())
        })
    }

    // Independent scalar reference for osdi's indexed-batch parity test.
    // That test has already sampled the affine or refreshed residual.
    #[cfg(test)]
    fn sample(
        &mut self,
        core: &Core,
        point: (f64, &[f64]),
        image: &TralImage,
        before: &[TralArenaStats],
        native: &mut Native,
        arenas: &mut osdi::Arenas,
    ) -> Result<()> {
        let (t, x) = point;
        let after = native.tral_arena_stats();
        self.calls.resize(core.layouts.len(), 0);
        if native.refreshed_displaced {
            return Ok(());
        }
        native.f.fill(0.);
        native.current_scale.fill(0.);
        native.q.fill(0.);
        let mut offset = 0;
        for (i, layout) in core.layouts.iter().enumerate() {
            let rows = layout.rows();
            let start = offset;
            offset += rows.len();
            // Only the scalar reference still needs to replace affine hits.
            let out = if after[i].latent_hits != before[i].latent_hits
                && Self::displaced(image, i, rows, x)
            {
                let out = arenas.devices[i]
                    .eval_dae_mapped(x, rows, t, zams_osdi::abi::ANALYSIS_TRAN, core.gmin, false)
                    .map_err(native_error)?;
                self.calls[i] += 1;
                native.tral_stats.active_evals += 1;
                native.tral_stats.total_device_evals += 1;
                native.limited |= out.limited;
                if let Some(h) = out.bound_step {
                    native.bound_step = native.bound_step.min(h);
                }
                Some(out)
            } else {
                None
            };
            for (j, &r) in rows.iter().enumerate() {
                let [f, q] = out
                    .as_ref()
                    .map_or_else(|| native.endpoint_pair(i, j), |out| [out.f[j], out.q[j]]);
                native.f[r] += f;
                native.current_scale[r] += f.abs();
                native.q[r] += q;
                native.local_charge[start + j] = q;
            }
        }
        Ok(())
    }
}

enum ReducedFailure {
    Rank,
    Nonconverged,
    Balance,
    PrivateExpand,
    /// The history reduction or the endpoint expansion could not be formed.
    /// Neither depends on the rank of the reduced boundary matrix.
    ExpandAssemble,
    Fatal(crate::api::AmsError),
}

impl ReducedFailure {
    fn name(&self) -> &'static str {
        match self {
            Self::Rank => "rank",
            Self::Nonconverged => "nonconverged",
            Self::Balance => "balance",
            Self::PrivateExpand => "private_expand",
            Self::ExpandAssemble => "expand_assemble",
            Self::Fatal(_) => "fatal",
        }
    }

    // OSDI callbacks can fail while forming a Schur block or sampling
    // an endpoint. A fatal callback must never be retried on the full path.
    fn or_fatal(self, cause: crate::api::AmsError) -> Self {
        if is_fatal_osdi_error(&cause) {
            Self::Fatal(cause)
        } else {
            self
        }
    }
}

/// Consecutive failed stages after which a workspace stops trying the reduced
/// path. Only `Workspace::reset_reduced` or restored state clears the latch.
pub(crate) const REDUCED_FAILURE_LIMIT: u8 = 2;
const REDUCED_FALLBACK_LATCHED: &str = "reduced_fallback_latched";

/// Numerical choices that must follow a snapshot even when its factors don't.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ReducedFallbacks {
    pub(crate) failures: u8,
    pub(crate) mx_lanczos_disabled: bool,
}

#[derive(Debug, Default, PartialEq)]
struct FallbackCounts {
    rank: u64,
    nonconverged: u64,
    balance: u64,
    private_expand: u64,
    /// Ordinary condensation retries inside the full linear solve.
    linear: u64,
    expand_assemble: u64,
}

/// Recoveries and the first latch of the reduced path. Counted on every run,
/// printed with the profile and never part of a snapshot or a hash.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct ReducedRecovery {
    /// Frozen endpoints that could not expand and went on to a live tangent.
    frozen_expand_fallback: u64,
    /// Stages rescued by the retry with every boundary capacitor.
    exact_retry_succeeded: u64,
    first_latch: Option<ReducedLatch>,
}

/// The failure that exhausted `REDUCED_FAILURE_LIMIT`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct ReducedLatch {
    cause: &'static str,
    k: f64,
    /// Interior backward error before and after refinement, if it decided.
    eta: Option<(f64, f64)>,
}

impl ReducedRecovery {
    fn latch_line(&self) -> Option<String> {
        let latch = self.first_latch?;
        let (before, after) = latch.eta.map_or_else(
            || ("unavailable".into(), "unavailable".into()),
            |(a, b)| (format!("{a:e}"), format!("{b:e}")),
        );
        Some(format!(
            "profile {REDUCED_FALLBACK_LATCHED} cause={} k={:e} eta_before={before} eta_after={after}",
            latch.cause, latch.k,
        ))
    }
}

/// Partition of the reduced Newton system, as observed by its builder.
/// A build that runs out of border budget still reports what it retained.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct ReducedShape {
    /// Rows kept in the reduced system, including retained components.
    boundary_dim: usize,
    /// Passive rows eliminated before the Newton solve.
    interior_dim: usize,
    /// Private device rows eliminated in their own blocks.
    private_rows: usize,
    /// Passive components, and their rows, that exceeded the border budget.
    retained_components: usize,
    retained_rows: usize,
    /// Largest component and widest border before the budget was applied.
    max_comp_n: usize,
    max_comp_b: usize,
    /// Retained rows that couple to only one or two other nodes.
    deg12_remaining_rows: usize,
}

impl ReducedShape {
    const AUTO_MIN_INTERIOR: usize = 2048;

    fn favors_reduction(&self, total: usize) -> bool {
        // Every component that fails border_fits is retained.
        self.interior_dim >= Self::AUTO_MIN_INTERIOR
            && self.boundary_dim.saturating_mul(4) <= total
            && self.retained_components == 0
    }
}

/// The factor that served the most recent solves, by source.
#[derive(Clone, Copy, Debug, PartialEq)]
struct LuShape {
    source: &'static str,
    factor: Option<crate::sparse_lu::FactorShape>,
}

impl Default for LuShape {
    fn default() -> Self {
        Self {
            source: "unavailable",
            factor: None,
        }
    }
}

#[derive(Debug, Default)]
struct ReducedProfile {
    shape: Option<ReducedShape>,
    lu_shape: LuShape,
    lu_updates: LuUpdates,
    fallbacks: FallbackCounts,
    recovery: ReducedRecovery,
    ax_lumped_caps: Option<(usize, usize)>,
    timings: crate::profiling::StageTimings,
    phases: condense::ReducePhaseStats,
    probe_anchor_hits: u64,
    probe_anchor_misses: u64,
    frozen_endpoint_attempts: u64,
    frozen_endpoint_failed: u64,
    active_osdi: u64,
    latent_osdi: u64,
    full_active_blocks: u64,
    full_latent_blocks: u64,
    active: bool,
    reason: Option<&'static str>,
    pending: bool,
}

impl ReducedProfile {
    fn record_activity(
        &mut self,
        before: &[TralArenaStats],
        after: &[TralArenaStats],
        reduced: bool,
    ) {
        // Only reduced passes belong in Simulator::take_reduced_timings.
        let (active, latent) = if reduced {
            (
                &mut self.timings.tral_active_blocks,
                &mut self.timings.tral_latent_blocks,
            )
        } else {
            (&mut self.full_active_blocks, &mut self.full_latent_blocks)
        };
        for (old, new) in before.chunks(TRAL_BATCH).zip(after.chunks(TRAL_BATCH)) {
            let mut block = TralBlockActivityStats::default();
            for (a, b) in old.iter().zip(new) {
                block.observe(a, b);
            }
            self.active_osdi += block.active as u64;
            self.latent_osdi += block.latent as u64;
            if block.active != 0 {
                *active += 1;
            } else if block.latent != 0 {
                *latent += 1;
            }
        }
    }

    fn record_reduced_pass(
        &mut self,
        before: Option<&[TralArenaStats]>,
        native: &Native,
        count: usize,
    ) {
        if let Some(before) = before {
            self.record_activity(before, &native.tral_arena_stats(), true);
        } else {
            // Outside a TRAL trial the reduced pass resets bypass and
            // invalidates the sample, so both callbacks visit every arena.
            self.active_osdi += count as u64;
            self.timings.tral_active_blocks += count.div_ceil(TRAL_BATCH) as u64;
        }
    }

    fn record_phases(&mut self, old: condense::ReducePhaseStats, new: condense::ReducePhaseStats) {
        let p = &mut self.phases;
        p.cache_hits += new.cache_hits - old.cache_hits;
        p.cache_misses += new.cache_misses - old.cache_misses;
        p.fallbacks += new.fallbacks - old.fallbacks;
        p.rhs_reductions += new.rhs_reductions - old.rhs_reductions;
        p.endpoint_expansions += new.endpoint_expansions - old.endpoint_expansions;
        p.gather_b_ns += new.gather_b_ns - old.gather_b_ns;
        p.rhs_solve_ns += new.rhs_solve_ns - old.rhs_solve_ns;
        p.schur_solve_ns += new.schur_solve_ns - old.schur_solve_ns;
        p.assemble_red_ns += new.assemble_red_ns - old.assemble_red_ns;
        p.expand_ns += new.expand_ns - old.expand_ns;
        p.interior_refine_attempts +=
            new.interior_refine_attempts - old.interior_refine_attempts;
        p.interior_refine_recovered +=
            new.interior_refine_recovered - old.interior_refine_recovered;
        self.timings.reduce_gather_s = p.gather_b_ns as f64 * 1e-9;
        self.timings.reduce_rhs_s = p.rhs_solve_ns as f64 * 1e-9;
        self.timings.reduce_schur_s = p.schur_solve_ns as f64 * 1e-9;
        self.timings.reduce_assemble_s = p.assemble_red_ns as f64 * 1e-9;
        self.timings.reduce_expand_s = p.expand_ns as f64 * 1e-9;
    }

    // Log readers search for the first occurrence of keys such as
    // "sparse_factors=" or "accepted=". No key below may end in one.
    fn shape_line(&self) -> String {
        use std::fmt::Write;
        let mut line = String::from("profile reduced_shape");
        if let Some(s) = &self.shape {
            let _ = write!(
                line,
                " boundary_dim={} interior_dim={} private_rows={} retained_components={} retained_rows={} max_comp_n={} max_comp_b={} deg12_remaining_rows={}",
                s.boundary_dim, s.interior_dim, s.private_rows, s.retained_components,
                s.retained_rows, s.max_comp_n, s.max_comp_b, s.deg12_remaining_rows,
            );
        }
        let lu = self.lu_shape;
        let (kind, nnz, width, pct) = lu.factor.map_or(("unavailable", 0, 0, 0.), |f| {
            (f.kind.name(), f.factor_nnz, f.root_width, f.root_flops_pct)
        });
        let _ = write!(
            line,
            " lu_source={} lu_kind={kind} factor_nnz={nnz} root_width={width} root_flops_pct={pct:.3}",
            lu.source
        );
        line
    }

    fn updates_line(&self) -> String {
        let u = &self.lu_updates;
        let [b0, b1, b2, b3] = u.root_m_hist;
        format!(
            "profile lu_updates lu_identity={} lu_partial={} lu_full={} lu_repivot={} lu_updated_cols={} root_m_hist=[{b0},{b1},{b2},{b3}]",
            u.identity, u.partial, u.full, u.repivot, u.updated_cols,
        )
    }

    fn report(&mut self, full_phases: Option<condense::ReducePhaseStats>) {
        if !std::mem::take(&mut self.pending) {
            return;
        }
        if let Some((before, after)) = self.ax_lumped_caps {
            let _ = writeln!(std::io::stderr(), "profile ax_lumped_caps={before}->{after}");
        }
        if self.active {
            let _ = writeln!(std::io::stderr(), "profile reduced_newton_active=true");
            let _ = writeln!(std::io::stderr(),
                "profile probe_anchor_hits={} probe_anchor_misses={}",
                self.probe_anchor_hits, self.probe_anchor_misses,
            );
        } else {
            let _ = writeln!(std::io::stderr(),
                "profile reduced_newton_active=false fallback_reason={}",
                self.reason.unwrap_or("no_reduced_stage")
            );
        }
        let _ = writeln!(std::io::stderr(), "{}", self.shape_line());
        let _ = writeln!(std::io::stderr(), "{}", self.updates_line());
        let _ = writeln!(std::io::stderr(),
            "profile frozen_endpoint_attempts={} frozen_endpoint_failed={}",
            self.frozen_endpoint_attempts, self.frozen_endpoint_failed,
        );
        let _ = writeln!(std::io::stderr(),
            "profile reduced_recovery frozen_expand_fallback={} exact_retry_succeeded={}",
            self.recovery.frozen_expand_fallback, self.recovery.exact_retry_succeeded,
        );
        if let Some(line) = self.recovery.latch_line() {
            let _ = writeln!(std::io::stderr(), "{line}");
        }
        let counts = &self.fallbacks;
        if *counts != FallbackCounts::default() {
            let _ = writeln!(std::io::stderr(),
                "profile condense_fallbacks rank={} nonconverged={} balance={} private_expand={} linear={} expand_assemble={}",
                counts.rank, counts.nonconverged, counts.balance, counts.private_expand,
                counts.linear, counts.expand_assemble,
            );
        }
        for p in [Some(self.phases), full_phases].into_iter().flatten() {
            if p == Default::default() {
                continue;
            }
            let _ = writeln!(std::io::stderr(),
                "profile ReducePhaseStats cache_hits={} cache_misses={} fallbacks={} rhs_reductions={} endpoint_expansions={} gather_b_ns={} rhs_solve_ns={} schur_solve_ns={} assemble_red_ns={} expand_ns={} interior_refine_attempts={} interior_refine_recovered={}",
                p.cache_hits, p.cache_misses, p.fallbacks, p.rhs_reductions, p.endpoint_expansions,
                p.gather_b_ns, p.rhs_solve_ns, p.schur_solve_ns, p.assemble_red_ns, p.expand_ns,
                p.interior_refine_attempts, p.interior_refine_recovered,
            );
        }
        let _ = writeln!(std::io::stderr(), "profile TralBlockActivityStats active_blocks={} latent_blocks={} active_osdi={} latent_osdi={}",
            self.timings.tral_active_blocks + self.full_active_blocks,
            self.timings.tral_latent_blocks + self.full_latent_blocks,
            self.active_osdi, self.latent_osdi);
    }
}

// Indexed by OSDI instance, with the same sorted row order used by the
// device Schur stamp. Passive mesh rows never appear in a private block.
struct PrivateBlock {
    rows: Vec<usize>,
    boundary: Vec<usize>,
}

// The arena lends its descriptor arrays only until the end of a reduced
// pass. Keep their uncondensed values across the unlimited endpoint sample.
struct PhysicalStamp {
    device: usize,
    jr: Vec<f64>,
    jq: Vec<f64>,
}

impl PhysicalStamp {
    fn read_active(&mut self, jr: &[f64], jq: &[f64]) {
        self.jr.copy_from_slice(jr);
        self.jq.copy_from_slice(jq);
    }

    fn read_affine(&mut self, terms: &[crate::tral::Term], slots: &[(usize, usize)]) {
        // Anchors omit zero descriptors. Tied pins sharing a static slot
        // have the same physical coordinates, so match them in order.
        self.jr.fill(0.);
        self.jq.fill(0.);
        let mut slots = slots.iter();
        for term in terms {
            let &(entry, _) = slots.find(|&&(_, s)| s == term.static_slot).unwrap();
            self.jr[entry] = term.jr;
            self.jq[entry] = term.jq;
        }
    }
}

// Offsets only. The full workspace can hold a different stage, and the
// reduced matrix includes Schur terms that are absent from physical KCL.
enum PhysicalSource {
    Builtin(usize),
    Native { slot: usize, entry: usize },
}

struct PhysicalColumn {
    g: Option<usize>,
    c: Option<usize>,
    group: usize,
    end: usize,
}

struct PhysicalRow {
    columns: Vec<PhysicalColumn>,
    sources: Vec<PhysicalSource>,
}

fn roundoff_group(core: &Core, col: usize) -> usize {
    if core.thermal[col] {
        2
    } else {
        usize::from(core.is_dc_voltage_row(col))
    }
}

impl PhysicalRow {
    fn bind(
        core: &Core,
        pattern: &Matrix,
        row: usize,
        mut sources: Vec<(usize, PhysicalSource)>,
    ) -> Self {
        // Stable order keeps every tied pin and shared terminal in stamp order.
        sources.sort_by_key(|&(col, _)| col);
        let mut end = 0;
        let columns = pattern
            .row(row)
            .iter()
            .map(|&(col, _)| {
                let pattern_offset =
                    |a: &Matrix| a.row(row).binary_search_by_key(&col, |p| p.0).ok();
                while end < sources.len() && sources[end].0 == col {
                    end += 1;
                }
                PhysicalColumn {
                    g: pattern_offset(&core.g),
                    c: pattern_offset(&core.q.lin),
                    group: roundoff_group(core, col),
                    end,
                }
            })
            .collect();
        debug_assert_eq!(end, sources.len());
        Self {
            columns,
            sources: sources.into_iter().map(|(_, source)| source).collect(),
        }
    }
}

enum ReducedEndpoint<'a> {
    Sample(&'a [f64]),
    Expanded {
        y: &'a [f64],
        // A residual probe retains the screened factor's physical slopes.
        frozen: bool,
        storage: Option<Arc<[f64]>>,
    },
}

#[derive(Clone, Copy)]
struct ReducedHistory<'a> {
    rhs: &'a [f64],
    iteration: &'a [(usize, zams_osdi::OsdiStateSnapshot)],
}

impl ReducedHistory<'_> {
    fn restore_iteration(self, w: &Workspace) -> std::result::Result<(), ReducedFailure> {
        if !self.iteration.is_empty() {
            w.native
                .as_ref()
                .unwrap()
                .pool
                .lock()
                .unwrap()
                .restore(self.iteration)
                .map_err(|e| ReducedFailure::Nonconverged.or_fatal(e))?;
        }
        Ok(())
    }
}

#[derive(Debug)]
struct ReducedEntryImage {
    image: crate::integrate::NativeImage,
    generation: Option<u64>,
}

impl ReducedEntryImage {
    fn current(&self, native: &Native, arenas: &osdi::Arenas) -> bool {
        // Native records the arena generation at SAMPLE. A probe can
        // advance limiters without changing it, so also compare the state
        // bits under the lock. Opaque instances require a fresh capture.
        self.generation.is_some()
            && self.generation == native.generation
            && self.image.iter().all(|(i, snapshot)| {
                let arena = &arenas.devices[*i];
                arena.stateless_instance()
                    && crate::sparse_lu::same_stamp(arena.state_slice(), snapshot.state_values())
            })
    }
}

// A replayable limiter's entire input history is its state slice. Keep
// the accepted image immutable and save only exceptions at stage or chord
// entry. Opaque models and shared pools use the ordinary full checkpoint.
#[derive(Debug, Default)]
struct LimiterRollback {
    dirty: condense::DirtySlots,
    saved: Vec<Option<zams_osdi::OsdiStateSnapshot>>,
}

impl LimiterRollback {
    fn capture(
        &mut self,
        base: &crate::integrate::NativeImage,
        arenas: &mut osdi::Arenas,
    ) -> Result<()> {
        let _timer = crate::profiling::Other::SnapshotRestore.enter();
        self.dirty.reset_len(base.len());
        // Replayable banks have one image per device in registration order.
        // Each chunk owns complete dirty words. A probe can advance a
        // limiter without publishing a new SAMPLE generation.
        const CHUNK: usize = 256;
        let lanes = crate::linear::workers_for(arenas.workers, base.len(), CHUNK);
        // Leave a clean bank allocation-free until the first exception.
        // Once warm, refresh changed images on the lane comparing them.
        let warm = self.saved.len() >= base.len();
        let mut saved = self.saved.chunks_mut(CHUNK);
        let jobs = arenas
            .devices
            .chunks_mut(CHUNK)
            .zip(base.chunks(CHUNK))
            .zip(self.dirty.words_mut().chunks_mut(CHUNK / 64))
            .map(|job| (job, warm.then(|| saved.next().unwrap())));
        crate::linear::parallel_jobs(jobs, lanes, |(((devices, images), words), mut slots)| {
            for (j, (arena, (_, image))) in devices.iter().zip(images).enumerate() {
                if !crate::sparse_lu::same_stamp(arena.state_slice(), image.state_values()) {
                    words[j / 64] |= 1 << (j % 64);
                    if let Some(slots) = &mut slots {
                        Self::save(arena, &mut slots[j]);
                    }
                }
            }
            Ok(())
        })?;
        if !warm {
            for i in self.dirty.indices(0, base.len()) {
                self.saved.resize_with(base.len(), || None);
                Self::save(&arenas.devices[i], &mut self.saved[i]);
            }
        }
        Ok(())
    }

    fn save(arena: &zams_osdi::OsdiArena, slot: &mut Option<zams_osdi::OsdiStateSnapshot>) {
        match slot {
            Some(saved) => arena.snapshot_states_into(saved),
            slot => *slot = Some(arena.snapshot_states()),
        }
    }

    fn restore(
        &self,
        base: &crate::integrate::NativeImage,
        arenas: &mut osdi::Arenas,
    ) -> Result<()> {
        // Let Arenas revoke the generation and the Newton witness even
        // when all limiter bits matched at capture. A probe can change
        // any lane after that point, including a previously clean one.
        arenas.restore(base)?;
        for i in self.dirty.indices(0, base.len()) {
            arenas.devices[i]
                .restore(self.saved[i].as_ref().unwrap())
                .map_err(native_error)?;
        }
        Ok(())
    }
}

fn scaled_boundary_norm(mut norm: f64, rhs: &[f64], scales: &[(usize, f64)]) -> f64 {
    let mut start = 0;
    for &(end, scale) in scales {
        let peak = crate::sparse_lu::max_abs(0., rhs[start..end].iter().copied());
        if !peak.is_finite() {
            return f64::INFINITY;
        }
        norm = norm.max(peak / scale);
        start = end;
    }
    norm
}

// Back substitution has checked each private delta for finiteness. Use
// independent lanes so the maximum and tolerance checks can vectorize.
// Measure the change after rounding x + dx, even for tiny corrections.
fn private_correction(
    x: &[f64],
    dx: &mut [f64],
    atol: &[f64],
    nonlinear: bool,
    reltol: f64,
) -> (bool, f64) {
    packed_correction(x, dx, None, atol, nonlinear, reltol)
}

// Private back substitution overwrites its tile in place. The boundary
// reads the original delta separately so a strict retry still owns it.
fn packed_correction(
    x: &[f64],
    dx: &mut [f64],
    source: Option<&[f64]>,
    atol: &[f64],
    nonlinear: bool,
    reltol: f64,
) -> (bool, f64) {
    const WIDTH: usize = 4;
    let input = source.map(|d| d.as_chunks::<WIDTH>());
    let (xs, xt) = x.as_chunks::<WIDTH>();
    let (steps, dt) = dx.as_chunks_mut::<WIDTH>();
    let (floors, at) = atol.as_chunks::<WIDTH>();
    let mut peaks = [0_f64; WIDTH];
    let mut passed = [true; WIDTH];
    let mut invalid = [false; WIDTH];
    for (j, ((x, step), floor)) in xs.iter().zip(steps).zip(floors).enumerate() {
        let delta = input.map_or(*step, |(d, _)| d[j]);
        for i in 0..WIDTH {
            let y = if nonlinear { x[i] + delta[i] } else { delta[i] };
            step[i] = y;
            let change = (x[i] - y).abs();
            invalid[i] |= !y.is_finite();
            passed[i] &= change <= floor[i] + reltol * y.abs();
            if change > peaks[i] {
                peaks[i] = change;
            }
        }
    }
    if invalid.contains(&true) {
        return (false, f64::INFINITY);
    }
    let mut small = !passed.contains(&false);
    let mut largest = peaks.into_iter().fold(0., f64::max);
    for (j, ((&x, step), &floor)) in xt.iter().zip(dt).zip(at).enumerate() {
        let delta = input.map_or(*step, |(_, d)| d[j]);
        let y = if nonlinear { x + delta } else { delta };
        *step = y;
        if !y.is_finite() {
            return (false, f64::INFINITY);
        }
        let change = (x - y).abs();
        largest = largest.max(change);
        small &= change <= floor + reltol * y.abs();
    }
    (small, largest)
}

// In device CSR order. Cache H at the active coefficient so scattering
// does not need an indirect read from the full reduced matrix per slot.
struct DeviceSlot {
    seed: f64,
    csc: usize,
}

type FactorGeneration = [u64; 4];

#[derive(Clone, Copy)]
enum FactorCertificate {
    Unavailable,
    Pending(FactorGeneration),
    Healthy(FactorGeneration),
    Failed(FactorGeneration),
}

// A full native Newton evaluation can also serve as the endpoint SAMPLE.
// Reading its accumulated F,Q,JR,JQ back into the reduced stamp preserves
// descriptor order only for independent Class A pins and unique entries.
struct FullNewtonStamp {
    rows: Vec<(usize, usize)>,
    slots: Vec<(usize, usize, usize, usize)>,
}

impl FullNewtonStamp {
    fn bind(
        circuit: &Circuit,
        native: &osdi::ReducedDevicePlan,
        boundary: &[usize],
        pattern: &Matrix,
        devices: &Matrix,
    ) -> Option<Self> {
        if circuit.stateful()
            || !circuit.pure_osdi_transient()
            || circuit.tral.is_some()
            || circuit.osdi_bypass_config().is_some()
            || (circuit.reduced_newton && circuit.chord_depth != 0)
        {
            return None;
        }
        let mut seen = vec![false; boundary.len()];
        let mut written = vec![false; devices.nnz()];
        let mut rows = Vec::new();
        let mut slots = Vec::new();
        for device in &native.devices {
            let osdi::OsdiBoundaryOwnership::ClassA { red_rows, stamps } = device else {
                return None;
            };
            for &r in red_rows {
                let row = r as usize;
                if std::mem::replace(&mut seen[row], true) {
                    return None;
                }
                rows.push((row, boundary[row]));
            }
            for stamp in stamps {
                let (r, c) = (stamp.red_row as usize, stamp.red_col as usize);
                let slot = devices.slot(r, c);
                if std::mem::replace(&mut written[slot], true) {
                    return None;
                }
                let (i, j) = (boundary[r], boundary[c]);
                slots.push((slot, pattern.slot(i, j), i, j));
            }
        }
        Some(Self { rows, slots })
    }

    fn scatter(&self, native: &mut Native, k: f64, devices: &mut Matrix, rhs: &mut [f64]) {
        native.clear_stale_jq();
        for &(r, i) in &self.rows {
            rhs[r] += (0. - native.f[i]) + k * (0. - native.q[i]);
        }
        let entries = devices.entries_mut();
        for &(slot, csr, i, j) in &self.slots {
            entries[slot].1 += native.jacobian_at_csr_slot(csr) + k * native.jq.get(i, j);
        }
    }
}

// Only immutable linear data belongs to a rung. History, private pivots,
// device stamps and numeric LU certificates stay in the Newton workspace.
struct StageSeed {
    k_bits: Option<u64>,
    values: Vec<f64>,
    h: Matrix,
    // First mutable CSR slot and L1 sum strictly before it.
    rank_prefix: Vec<(usize, f64)>,
    zero_rows: Vec<bool>,
    diag: Vec<f64>,
    pairs: Vec<(u16, u16, f64)>,
}

impl StageSeed {
    const CAPACITY: usize = 8;

    fn boundary_rhs(
        &self,
        base: &[f64],
        xb: &[f64],
        rhs: &mut [f64],
        workers: usize,
    ) -> Result<()> {
        use crate::linear::{parallel_chunks, CHUNK_ROWS};
        // A Schur complement can have few rows but many entries per row.
        // Dispatch short, wide operators by work rather than dimension.
        // Each job owns whole dot products, even on a dense border.
        let chunks = if self.values.len() >= 4 * CHUNK_ROWS {
            self.values.len() / CHUNK_ROWS
        } else {
            1
        };
        let grain = (rhs.len() / chunks).clamp(64, CHUNK_ROWS);
        parallel_chunks(rhs, grain, workers, |start, rows| {
            let end = start + rows.len();
            let diagonal = (!self.diag.is_empty()).then(|| &self.diag[start..end]);
            for (j, (b, &base)) in rows.iter_mut().zip(&base[start..end]).enumerate() {
                let i = start + j;
                // For a -0 base the signs of zero products still matter.
                *b = if self.zero_rows[i] && base.to_bits() != (-0_f64).to_bits() {
                    base
                } else {
                    base - self.h.boundary_product(i, xb)
                };
                // Undo the lumped diagonal before the ordered two-terminal
                // scatter. With no lumping, skip even +0.
                if let Some(diag) = diagonal {
                    *b += diag[j] * xb[i];
                }
            }
        })
    }

    fn vacant(&self) -> Self {
        Self {
            k_bits: None,
            values: vec![0.; self.values.len()],
            h: self.h.clone(),
            rank_prefix: self.rank_prefix.clone(),
            zero_rows: vec![false; self.h.dim()],
            diag: Vec::new(),
            pairs: Vec::new(),
        }
    }
}

struct ReducedCorrection {
    metrics: Metrics,
    step: f64,
    small: bool,
    unrefined: bool,
}

// A grounded voltage source has a singleton constraint row and a
// singleton current column. Remove these pairs from the diagonal
// dominance test, but bound both the imposed voltages and their currents.
// Only the pattern survives a refactor. Every bound uses the current LU's
// matrix and the same perturbation scales as the inverse estimator.
struct SchurMargin {
    // (constraint row, voltage row, voltage pivot, current pivot)
    sources: Vec<(usize, usize, usize, usize)>,
    // (free row, diagonal slot, end of couplings to imposed voltages)
    free: Vec<(usize, usize, usize)>,
    pinned: Vec<usize>,
    norms: Vec<f64>,
}

impl SchurMargin {
    fn bind(h: &Matrix, plan: &crate::linear::ReducedPlan) -> Option<Self> {
        let (pattern, map) = plan.slots();
        let mut sources = Vec::new();
        let mut paired = vec![false; h.dim()];
        for i in 0..h.dim() {
            let [(j, _)] = h.row(i) else { continue };
            let col = pattern.col_ptr[i]..pattern.col_ptr[i + 1];
            if *j != i && pattern.row_idx[col.clone()] == [*j] && !paired[i] && !paired[*j] {
                sources.push((i, *j, map[h.row_slots(i).start], col.start));
                paired[i] = true;
                paired[*j] = true;
            }
        }
        if sources.is_empty() {
            return None;
        }
        let mut free = Vec::new();
        let mut pinned = Vec::new();
        for i in 0..h.dim() {
            if !paired[i] {
                let diagonal = h.row(i).binary_search_by_key(&i, |p| p.0).ok()?;
                for slot in h.row_slots(i) {
                    if paired[h.column_at(slot)] {
                        pinned.push(map[slot]);
                    }
                }
                free.push((i, map[h.row_slots(i).start + diagonal], pinned.len()));
            }
        }
        Some(Self {
            sources,
            free,
            pinned,
            norms: vec![0.; h.dim()],
        })
    }

    // For |S x| <= D, a free row attaining max |x_free| bounds that
    // maximum by (D_i + pinned_i * max |x_pin|) / (diag_i - off_i).
    // Inflate the rounded row sums before cancellation and leave a factor
    // of two, as in the triangular pivot screen. Fall back on any doubt.
    fn resolved(&self, a: &[f64], scales: &[f64], threshold: f64) -> bool {
        let limit = 0.5 / threshold;
        let pad = 8. * f64::EPSILON * (scales.len() + 1) as f64;
        let mut imposed = 0_f64;
        for &(i, _, pivot, _) in &self.sources {
            let v = scales[i] / a[pivot].abs();
            if !a[pivot].is_normal() || !v.is_finite() || v >= limit {
                return false;
            }
            imposed = imposed.max(v);
        }
        let mut peak = imposed;
        let mut start = 0;
        for &(i, diagonal, end) in &self.free {
            let pinned: f64 = self.pinned[start..end].iter().map(|&s| a[s].abs()).sum();
            start = end;
            let norm = self.norms[i];
            let diag = a[diagonal].abs();
            let gap = diag - ((norm - diag) - pinned) - pad * norm;
            let bound = (scales[i] + pinned * imposed) / gap;
            if gap < f64::MIN_POSITIVE || !bound.is_finite() || bound >= limit {
                return false;
            }
            peak = peak.max(bound);
        }
        self.sources.iter().all(|&(_, j, _, pivot)| {
            let p = a[pivot].abs();
            let rest = (self.norms[j] - p) + pad * self.norms[j];
            p.is_normal() && (scales[j] + rest * peak) / p < limit
        })
    }
}

struct ReducedNewton {
    ax_static_qr: bool,
    boundary: Vec<usize>,
    boundary_span: Option<std::ops::Range<usize>>,
    interior: Vec<usize>,
    index: Vec<usize>,
    assembler: Option<condense::reduced::ReducedDomainAssembler<true>>,
    fuse_charge: bool,
    linear_prefix: usize,
    sparse_charge_rows: Option<Vec<usize>>,
    symbolic: crate::linear::ReducedPlan,
    lu: CachedNewtonLu,
    // Most recent rung plus seven older seeds, oldest first.
    stage: StageSeed,
    older: Vec<StageSeed>,
    // H_lu retains the two diagonal stamps. These pairs complete H_rhs.
    boundary_couplings: usize,
    dropped_caps: Vec<(u16, u16, f64)>,
    dropped_diag: Vec<f64>,
    chord_defect: Vec<f64>,
    devices: Matrix,
    device_slots: Vec<DeviceSlot>,
    full_newton: Option<FullNewtonStamp>,
    fresh_full: bool,
    exact_native_stamp: bool,
    // A complete comparison is valid only until the CSC banks exchange.
    dirty_cols: condense::DirtySlots,
    factored_current: bool,
    linear_key: Option<factors::LinearKey>,
    dirty_ready: bool,
    builtin_slots: Vec<usize>,
    values: Vec<f64>,
    factored: Vec<f64>,
    // Only valid for the current numeric LU, including its pivot order.
    healthy_rank: Vec<u64>,
    rank_scratch: Vec<f64>,
    rank_margin: Option<SchurMargin>,
    chord: bool,
    // Consecutive uses of the frozen factor at a smooth endpoint.
    carry: Option<u8>,
    // No full-coordinate intermediate iterate for packed-only banks.
    x: Vec<f64>,
    y: Vec<f64>,
    xb: Vec<f64>,
    next_xb: Vec<f64>,
    // A declined residual probe may immediately restamp the same bias.
    probe_rhs: Vec<f64>,
    rhs: Vec<f64>,
    delta: Vec<f64>,
    bi: Vec<f64>,
    interior_span: Option<std::ops::Range<usize>>,
    mapped_history: bool,
    base: Vec<f64>,
    // Empty between passes. The borrowed slices only live through evaluation.
    inputs: Vec<Option<osdi::PrivateStep<'static>>>,
    row_norms: Vec<[f64; 2]>,
    class_b_rows: BTreeMap<usize, PhysicalRow>,
    builtin_slopes: Vec<f64>,
    // Consecutive row-major G_ii, C_ii pairs in device order. A zero
    // width in private_offsets denotes a device without private equations.
    private_matrices: Vec<f64>,
    five_private_rows: bool,
    scratch: osdi::ReducedScratch,
    // A second set of private factors lets stationary TRAL anchors
    // survive a step cutback. The live scratch always belongs to the live rung.
    alternate_private: Option<Box<osdi::ReducedScratch>>,
    active_g: Vec<(usize, usize, f64)>,
    active_c: Vec<(usize, usize, f64)>,
    capacitance: Vec<f64>,
    native: osdi::ReducedDevicePlan,
    private_count: usize,
    // Private OSDI banks without built-in or thermal limiters consume
    // only the two packed biases until the full endpoint is sampled.
    packed_only: bool,
    // Boundary first, then private rows in block order. Private offsets
    // index the flat tail, so back substitution writes convergence order.
    correction_rows: Vec<usize>,
    correction_atol: Vec<f64>,
    residual_scales: Vec<(usize, f64)>,
    private_offsets: Vec<usize>,
    private_span: Option<std::ops::Range<usize>>,
    private_history: Vec<f64>,
    private_x: Vec<f64>,
    // Expansion writes dx. The convergence pass replaces it with the rounded candidate.
    private_dx: Vec<f64>,
    private_thermal: Vec<(usize, usize)>,
    expansion: Vec<std::ops::Range<usize>>,
}

impl std::fmt::Debug for ReducedNewton {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReducedNewton")
            .field("boundary", &self.boundary.len())
            .field("interior", &self.interior.len())
            .finish_non_exhaustive()
    }
}

impl ReducedNewton {
    // Work on the assembled passive matrix so parallel copies share a
    // single eligibility test. A two-terminal stamp already includes +C
    // at both diagonals. Remove only the symmetric -C pair, before analysis.
    fn lump_boundary(c: &mut Matrix, m: usize) -> (Vec<(u16, u16, f64)>, Vec<f64>) {
        if m > usize::from(u16::MAX) + 1 {
            return Default::default();
        }
        let diag: Vec<_> = (0..m).map(|i| c.get(i, i)).collect();
        let mut dropped = vec![0.; m];
        let mut pairs = Vec::new();
        let mut omit = vec![Vec::new(); m];
        for i in 0..m {
            for &(j, v) in c.row(i) {
                if j <= i || j >= m || v >= 0. {
                    continue;
                }
                let cap = -v;
                let scale = diag[i].min(diag[j]);
                if scale > 0.
                    && cap / scale < 0.002
                    && (dropped[i] + cap) / diag[i] < 0.01
                    && (dropped[j] + cap) / diag[j] < 0.01
                    && c.get(j, i) == v
                {
                    dropped[i] += cap;
                    dropped[j] += cap;
                    pairs.push((i as u16, j as u16, cap));
                    omit[i].push(j);
                    omit[j].push(i);
                }
            }
        }
        if pairs.is_empty() {
            return Default::default();
        }
        // Both halves arrive in increasing column order.
        for (i, columns) in omit.into_iter().enumerate() {
            if !columns.is_empty() {
                let mut columns = columns.into_iter().peekable();
                let row = c
                    .row(i)
                    .iter()
                    .copied()
                    .filter(|&(j, _)| columns.next_if_eq(&j).is_none())
                    .collect();
                c.replace_row(i, row);
            }
        }
        (pairs, dropped)
    }

    #[cfg(test)]
    fn build(
        circuit: &Circuit,
        workers: usize,
        pattern: &Matrix,
    ) -> std::result::Result<Self, &'static str> {
        Self::build_observed(circuit, workers, pattern, &mut None, false)
    }

    #[cfg(test)]
    fn build_observed(
        circuit: &Circuit,
        workers: usize,
        pattern: &Matrix,
        shape: &mut Option<ReducedShape>,
        mx_lanczos_disabled: bool,
    ) -> std::result::Result<Self, &'static str> {
        Self::build_with_setup(
            circuit,
            workers,
            pattern,
            shape,
            &mut LanczosSetup::Fresh,
            mx_lanczos_disabled,
        )
    }

    /// Build the plan and describe the partition, even if the build then
    /// declines. `shape` stays empty when no partition was attempted.
    fn build_with_setup(
        circuit: &Circuit,
        workers: usize,
        pattern: &Matrix,
        shape: &mut Option<ReducedShape>,
        setup: &mut LanczosSetup,
        mx_lanczos_disabled: bool,
    ) -> std::result::Result<Self, &'static str> {
        if mx_lanczos_disabled {
            *setup = LanczosSetup::Declined;
        }
        let modal = circuit.modal_rc.as_deref();
        // Certify the original RC stamps, including boundary coupling.
        let lump = circuit.reduced_newton && !matches!(modal, Some(ModalReduction::Lanczos { .. }));
        let request = modal.filter(|_| matches!(setup, LanczosSetup::Fresh));
        let mut plan = Self::build_tangent_observed(circuit, workers, pattern, lump, shape, request)?;
        if let Some(ModalReduction::Lanczos { .. }) = modal {
            if let LanczosSetup::Reuse(block) = std::mem::take(setup) {
                plan.assembler.as_mut().ok_or("missing_passive_partition")?.lanczos = Some(block);
                plan.mapped_history = false;
            } else if !plan.uses_lanczos() {
                *setup = LanczosSetup::Declined;
            }
        }
        if let Some(layout) = &circuit.evolution {
            plan.bind_evolution(layout)
                .map_err(|_| "modal_layout_mismatch")?;
        }
        Ok(plan)
    }

    fn bind_evolution(&mut self, layout: &ModalLayout) -> Result<()> {
        let assembler = self
            .assembler
            .as_mut()
            .ok_or_else(|| error("missing modal partition"))?;
        self.interior = assembler.bind_evolution(&layout.pencils)?;
        // Intermediate iterates may swap places. From here on only live
        // rows are written, and neither buffer may come from physical DC.
        self.x.fill(0.);
        self.y.fill(0.);
        self.interior_span = None;
        self.mapped_history = true;
        self.bi.resize(self.interior.len(), 0.);
        self.fuse_charge = false;
        self.linear_prefix = layout.charge.linear_prefix();
        self.sparse_charge_rows = Some(
            layout
                .active_rows
                .iter()
                .copied()
                .filter(|&i| !layout.charge.lin.row_is_empty(i))
                .collect(),
        );
        Ok(())
    }

    fn build_tangent(
        circuit: &Circuit,
        workers: usize,
        pattern: &Matrix,
        lump: bool,
    ) -> std::result::Result<Self, &'static str> {
        let mut plan =
            Self::build_tangent_observed(circuit, workers, pattern, lump, &mut None, None)?;
        if let Some(layout) = &circuit.evolution {
            plan.bind_evolution(layout)
                .map_err(|_| "modal_layout_mismatch")?;
        }
        Ok(plan)
    }

    fn build_tangent_observed(
        circuit: &Circuit,
        workers: usize,
        pattern: &Matrix,
        lump: bool,
        shape: &mut Option<ReducedShape>,
        modal: Option<&ModalReduction>,
    ) -> std::result::Result<Self, &'static str> {
        let core = &circuit.core;
        // A reduced private block has already combined dF and k*dQ.
        // Leave switchable integrator constraints to full Newton.
        if !core.implicit_rows.is_empty() {
            return Err("implicit_storage");
        }
        let ax_qr = modal.is_none() && circuit.ax_static_qr_active_with(true);
        if !ax_qr
            && (core.devices.len() != core.diode_charge_count + circuit.mos1_devices().count()
                || circuit.has_unsupported_reduced_elements())
        {
            return Err("unsupported_elements");
        }
        let n = core.init.len();
        let mut passive_candidate = vec![false; n];
        for &(p, q, _) in core.resistors.iter().chain(&core.capacitors) {
            for node in [p, q] {
                if node != GROUND && !core.current_rows[node.0] {
                    passive_candidate[node.0] = true;
                }
            }
        }
        let mut kept = vec![false; n];
        let mut keep = |node: Node| {
            if node != GROUND {
                kept[node.0] = true;
            }
        };
        for &(p, q, c, d, g) in &core.linear_branches {
            if p != c || q != d || g <= 0. {
                [p, q, c, d].into_iter().for_each(&mut keep);
            }
        }
        for &(p, q, _) in &core.sources {
            keep(p);
            keep(q);
        }
        for SmoothCurrent(p, q, _) in &core.smooth {
            keep(*p);
            keep(*q);
        }
        for tr in circuit.transitions.iter() {
            keep(tr.branch);
        }
        for d in &core.diodes {
            keep(d.p);
            keep(d.n);
        }
        for d in &core.devices {
            d.0.nodes().iter().copied().for_each(&mut keep);
        }
        let mut owners = vec![None; n];
        let mut private = Vec::with_capacity(core.layouts.len());
        for (id, layout) in core.layouts.iter().enumerate() {
            let mut rows: Vec<_> = layout.internal_rows().collect();
            if rows.is_empty() {
                private.push(None);
                continue;
            }
            if layout.rows().len() > DENSE_MAX {
                return Err("oversized_private_block");
            }
            rows.sort_unstable();
            for &i in &rows {
                if kept[i] || owners[i].replace(id).is_some() {
                    return Err("ClassC_shared_private_row");
                }
            }
            let mut boundary: Vec<_> = layout
                .rows()
                .iter()
                .copied()
                .filter(|i| rows.binary_search(i).is_err())
                .collect();
            boundary.sort_unstable();
            private.push(Some(PrivateBlock { rows, boundary }));
        }
        let mut class_b_rows = BTreeMap::new();
        for (layout, block) in core.layouts.iter().zip(&private) {
            for &i in layout.rows() {
                if block.is_some() && circuit.differential(i) {
                    class_b_rows.entry(i).or_insert_with(Vec::new);
                }
                kept[i] = owners[i].is_none();
            }
        }
        let mut index = vec![usize::MAX; n];
        let mut interior = Vec::new();
        for i in 0..n {
            if owners[i].is_none() {
                kept[i] |= !passive_candidate[i];
                if !kept[i] {
                    index[i] = interior.len();
                    interior.push(i);
                }
            }
        }
        let split = circuit.passive_linear_decomposition();
        let shape = shape.insert(ReducedShape {
            private_rows: private.iter().flatten().map(|b| b.rows.len()).sum(),
            ..Default::default()
        });
        let mut cliques = Self::passive_cliques(
            &split,
            &index,
            &mut interior,
            &mut kept,
            private.iter().any(Option::is_some),
            shape,
        )?;
        let boundary: Vec<_> = (0..n).filter(|&i| kept[i]).collect();
        shape.boundary_dim = boundary.len();
        shape.interior_dim = interior.len();
        let m = boundary.len();
        if m == 0 || m > u32::MAX as usize {
            return Err("no_reducible_partition");
        }
        // An all-boundary circuit can still reduce its symbolic pattern.
        // Keep the ordinary Newton path if there is no candidate coupling.
        if m == n
            && (!circuit.reduced_newton
                || !core
                    .capacitors
                    .iter()
                    .any(|&(p, q, _)| p != GROUND && q != GROUND && p != q))
        {
            return Err("no_reducible_partition");
        }
        for (r, &i) in boundary.iter().chain(&interior).enumerate() {
            index[i] = r;
        }
        for i in cliques.iter_mut().flatten() {
            *i = index[*i];
        }
        let red: Vec<_> = index.iter().map(|&r| (r < m).then_some(r as u32)).collect();
        let blocks: Vec<_> = private
            .iter()
            .map(|b| {
                b.as_ref().map(|b| osdi::PrivateDeviceBlock {
                    interior: &b.rows,
                    boundary: &b.boundary,
                })
            })
            .collect();
        let native = osdi::ReducedDevicePlan::build(core, &kept, &red, &blocks);
        if !native.eligible_for_reduced_newton {
            return Err("ClassC_osdi_ownership");
        }

        // PrivateStep accepts only the fixed ii submatrix. Any other
        // linear coupling through a private row requires the full solver.
        for a in [&core.g, &core.q.lin] {
            for i in 0..n {
                if a.row(i)
                    .iter()
                    .any(|&(j, v)| v != 0. && owners[i] != owners[j])
                {
                    return Err("ClassC_private_coupling");
                }
            }
        }
        let dim = m + interior.len();
        // During scatter, only the current interior voltage and the kept
        // voltages are guaranteed to be available to a capacitor row.
        let fuse_charge = !interior.is_empty()
            && interior.iter().all(|&i| {
                core.q
                    .lin
                    .row(i)
                    .iter()
                    .all(|&(j, _)| i == j || index[j] < m)
            });
        // A densely coupled boundary can hide thousands of empty private
        // rows behind a large nnz. Count populated rows for these banks,
        // keeping floating plates even when their linear row is empty.
        let sparse_charge_rows = (n > 64
            && (core.q.lin.nnz() < n / 2 || shape.private_rows > n / 2))
            .then(|| {
                (0..n)
                    .filter(|&i| !core.q.lin.row_is_empty(i) || core.q.floating_plate[i])
                    .collect::<Vec<_>>()
            })
            .filter(|rows| rows.len() < n / 2);
        let permute = |(i, j, v): (usize, usize, f64)| {
            (index[i] < dim && index[j] < dim).then_some((Node(index[i]), Node(index[j]), v))
        };
        let g =
            assemble_linear::<false>(dim, split.g_lin.into_iter().filter_map(permute).collect())
                .map_err(|_| "invalid_passive_conductance")?;
        let mut c =
            assemble_linear::<true>(dim, split.c_lin.into_iter().filter_map(permute).collect())
                .map_err(|_| "invalid_passive_capacitance")?;
        let active = |full: &Matrix, passive: &Matrix| {
            let mut a = Matrix::new(m);
            for (r, &i) in boundary.iter().chain(&interior).enumerate() {
                for &(j, v) in full.row(i) {
                    let s = index[j];
                    if s >= dim {
                        continue;
                    }
                    let diff = v - passive.get(r, s);
                    if r < m && s < m {
                        a.add(r, s, diff);
                    } else if diff != 0. {
                        return Err("non_passive_interior");
                    }
                }
                for &(s, v) in passive.row(r) {
                    let j = if s < m { boundary[s] } else { interior[s - m] };
                    if full.get(i, j) == 0. && v != 0. {
                        return Err("unmatched_passive_stamp");
                    }
                }
            }
            Ok(a)
        };
        let mut active_g = active(&core.g, &g)?;
        let mut active_c = active(&core.q.lin, &c)?;
        // Retain the scales before subtracting the passive Schur correction.
        // A cancelled row could otherwise equilibrate to a unit pivot.
        let norm = |a: &Matrix, i| a.row(i).iter().map(|(_, v)| v.abs()).sum::<f64>();
        let row_norms = (0..m)
            .map(|i| {
                [
                    norm(&g, i) + norm(&active_g, i),
                    norm(&c, i) + norm(&active_c, i),
                ]
            })
            .collect();

        // active_c and the physical rank scales above use the exact C.
        // Count each assembled boundary pair once, before symbolic pruning.
        let boundary_couplings = (0..m)
            .map(|i| {
                c.row(i)
                    .iter()
                    .filter(|&&(j, v)| i < j && j < m && v < 0.)
                    .count()
            })
            .sum();
        let (dropped_caps, dropped_diag) = if lump {
            Self::lump_boundary(&mut c, m)
        } else {
            Default::default()
        };
        if m == n && lump && dropped_caps.is_empty() {
            return Err("no_reducible_partition");
        }

        // Include zero derivatives and all possible private Schur pairs.
        let mut devices = Matrix::new(m);
        let mut builtin_slots = Vec::new();
        let mut needs_builtin_slopes = false;
        let mut pair = |i: Node, j: Node| {
            if i != GROUND && j != GROUND {
                devices.add(index[i.0], index[j.0], 1.);
                if let Some(row) = class_b_rows.get_mut(&i.0) {
                    row.push((j.0, PhysicalSource::Builtin(builtin_slots.len())));
                    needs_builtin_slopes = true;
                }
                builtin_slots.push((index[i.0], index[j.0]));
            }
        };
        for d in &core.diodes {
            pair(d.p, d.p);
            pair(d.p, d.n);
            pair(d.n, d.n);
            pair(d.n, d.p);
        }
        for d in &core.devices {
            for &i in d.0.nodes() {
                for &j in d.0.nodes() {
                    pair(i, j);
                }
            }
        }
        let builtin_slopes = if needs_builtin_slopes {
            vec![0.; builtin_slots.len()]
        } else {
            Vec::new()
        };
        // Shared terminals need every contributing stamp, including Class A.
        let mut scratch = osdi::ReducedScratch::default();
        let mut alternate_private = (circuit.tral.is_some()
            && private.iter().flatten().any(|block| block.rows.len() == 5))
        .then(Box::<osdi::ReducedScratch>::default);
        if !class_b_rows.is_empty() {
            for (device, layout) in core.layouts.iter().enumerate() {
                if !layout.rows().iter().any(|i| class_b_rows.contains_key(i)) {
                    continue;
                }
                for (entry, (i, j, _)) in layout.entries().enumerate() {
                    if j != GROUND {
                        if let Some(row) = class_b_rows.get_mut(&i.0) {
                            row.push((
                                j.0,
                                PhysicalSource::Native {
                                    slot: scratch.physical.len(),
                                    entry,
                                },
                            ));
                        }
                    }
                }
                let n = layout.entries().len();
                let stamp = || PhysicalStamp {
                    device,
                    jr: vec![0.; n],
                    jq: vec![0.; n],
                };
                scratch.physical.push(stamp());
                if let Some(other) = &mut alternate_private {
                    other.physical.push(stamp());
                }
            }
        }
        let class_b_rows = class_b_rows
            .into_iter()
            .map(|(row, sources)| (row, PhysicalRow::bind(core, pattern, row, sources)))
            .collect();
        for device in &native.devices {
            if let osdi::OsdiBoundaryOwnership::ClassA { stamps, .. } = device {
                for s in stamps {
                    devices.add(s.red_row as usize, s.red_col as usize, 1.);
                }
            }
        }
        for block in private.iter().flatten() {
            for &i in &block.boundary {
                for &j in &block.boundary {
                    devices.add(index[i], index[j], 1.);
                }
            }
        }
        devices.freeze();
        let mut h = Self::pattern(&devices, [&g, &c], [&active_g, &active_c], cliques);
        h.freeze();
        let symbolic =
            crate::linear::ReducedPlan::analyze(&h).map_err(|_| "invalid_reduced_pattern")?;
        let lu = CachedNewtonLu {
            factorization: symbolic
                .factorization(&h, workers)
                .map_err(|_| "singular_reduced_pattern")?,
            backend: Backend::Sparse,
            frozen_pattern: true,
            updates: LuUpdates::default(),
        };
        let mut device_slots = Vec::with_capacity(devices.nnz());
        let mut rank_prefix = Vec::with_capacity(m);
        for i in 0..m {
            let start = devices
                .row(i)
                .first()
                .map_or(h.row_slots(i).end, |&(j, _)| h.slot(i, j));
            for &(j, _) in devices.row(i) {
                device_slots.push(DeviceSlot {
                    seed: 0.,
                    csc: symbolic.slots().1[h.slot(i, j)],
                });
            }
            rank_prefix.push((start, 0.));
        }
        // Native stamps require a Matrix. On mixed banks accumulate the
        // builtins there first, preserving the order at shared coordinates.
        let builtin_slots = builtin_slots
            .into_iter()
            .map(|(i, j)| {
                let slot = devices.slot(i, j);
                if native.devices.is_empty() {
                    device_slots[slot].csc
                } else {
                    slot
                }
            })
            .collect();
        let assembler = if interior.is_empty() {
            // No passive system to factor, even for a boundary-only LU.
            active_g.add_scaled(&g, 1.);
            active_c.add_scaled(&c, 1.);
            None
        } else {
            // Only a successful projection can replace an exact Schur
            // action. The identical G,C partition backs every fallback.
            let (modal, lanczos) = match modal {
                Some(ModalReduction::Ritz(options)) => {
                    (ModalPassiveBlock::new(&g, &c, m, *options).ok(), None)
                }
                Some(ModalReduction::Lanczos {
                    band,
                    order,
                    tolerance,
                }) => (
                    None,
                    LanczosBlock::new(&g, &c, m, band.clone(), *tolerance, *order, workers).ok(),
                ),
                None => (None, None),
            };
            let mut passive = condense::reduced::PassiveSchur::new_timed(g, c, m, workers)
                .map_err(|_| "invalid_passive_partition")?;
            passive.prepare_endpoint_origins();
            let mut assembler = condense::reduced::ReducedDomainAssembler::new(passive, &symbolic)
                .map_err(|_| "invalid_reduced_pattern")?;
            assembler.bind_rows(n, &boundary, &interior);
            assembler.modal = modal.map(Box::new);
            assembler.lanczos = lanczos.map(Box::new);
            Some(assembler)
        };
        let triplets = |a: &Matrix| {
            (0..m)
                .flat_map(|i| a.row(i).iter().map(move |&(j, v)| (i, j, v)))
                .collect::<Vec<_>>()
        };
        let active_c = triplets(&active_c);
        let private_count = private.iter().flatten().count();
        let packed_only = private_count != 0
            && !ax_qr
            && core.diodes.is_empty()
            && core.devices.is_empty()
            && !core.thermal.contains(&true);
        drop(blocks);
        if private_count == 0 {
            private.clear();
        }
        let mut correction_rows = boundary.clone();
        let mut private_offsets = Vec::with_capacity(private.len() + 1);
        let mut private_matrices = Vec::new();
        private_offsets.push(0);
        for block in &private {
            if let Some(block) = block {
                correction_rows.extend_from_slice(&block.rows);
                for a in [&core.g, &core.q.lin] {
                    for &i in &block.rows {
                        private_matrices.extend(block.rows.iter().map(|&j| a.get(i, j)));
                    }
                }
            }
            private_offsets.push(correction_rows.len() - m);
        }
        // Bind contiguous partitions once. Both the reduced RHS and
        // endpoint expansion borrow the same immutable stage history.
        let span = |rows: &[usize]| {
            let start = rows.first().copied().unwrap_or(0);
            let range = start..start + rows.len();
            range.clone().eq(rows.iter().copied()).then_some(range)
        };
        let private_span = span(&correction_rows[m..]);
        let interior_span = span(&interior);
        let mapped_history = interior_span.is_none()
            && assembler
                .as_ref()
                .is_some_and(|a| a.modal.is_none() && a.lanczos.is_none());
        let [_, abstol, vntol] = core.tolerances;
        let correction_atol = correction_rows
            .iter()
            .map(|&i| {
                if circuit.source_branch(i) {
                    abstol.min(vntol)
                } else {
                    circuit.state_atol(i, vntol)
                }
            })
            .collect();
        // Consecutive KCL rows typically have the same positive tolerance.
        // Division is monotone, so scale only the largest magnitude of each
        // run. Keep the original division for exact contraction decisions.
        let mut residual_scales = Vec::new();
        for (row, &i) in boundary.iter().enumerate() {
            let scale = if circuit.source_branch(i) {
                vntol
            } else {
                circuit.transient_residual_atol(i)
            };
            match residual_scales.last_mut() {
                Some((end, last)) if *last == scale => *end = row + 1,
                _ => residual_scales.push((row + 1, scale)),
            }
        }
        // This driver builds one block per device, including empty entries
        // for Class A. Each worker can read just its own saved factors.
        let lanes = crate::linear::workers_for(workers.min(4), private_count, 256);
        let mut expansion = Vec::new();
        if lanes > 1 {
            let width = private.len().div_ceil(lanes);
            for first in (0..private.len()).step_by(width) {
                expansion.push(first..(first + width).min(private.len()));
            }
        }
        Ok(Self {
            ax_static_qr: ax_qr,
            class_b_rows,
            builtin_slopes,
            row_norms,
            assembler,
            fuse_charge,
            linear_prefix: core.q.linear_prefix(),
            sparse_charge_rows,
            values: vec![0.; h.nnz()],
            factored: vec![0.; h.nnz()],
            healthy_rank: Vec::with_capacity(4 + 2 * m),
            rank_scratch: vec![0.; m],
            rank_margin: SchurMargin::bind(&h, &symbolic),
            older: Vec::with_capacity(StageSeed::CAPACITY - 1),
            chord: false,
            carry: None,
            x: if packed_only { Vec::new() } else { vec![0.; n] },
            y: vec![0.; n],
            xb: vec![0.; m],
            next_xb: vec![0.; m],
            probe_rhs: Vec::with_capacity(if native.devices.is_empty() { 0 } else { m }),
            rhs: vec![0.; m],
            delta: vec![0.; m],
            bi: vec![0.; interior.len()],
            interior_span,
            mapped_history,
            base: vec![0.; m],
            inputs: Vec::with_capacity(private.len()),
            builtin_slots,
            symbolic,
            lu,
            stage: StageSeed {
                k_bits: None,
                values: vec![0.; h.nnz()],
                h,
                rank_prefix,
                zero_rows: vec![false; m],
                diag: Vec::new(),
                pairs: Vec::new(),
            },
            boundary_couplings,
            dropped_caps,
            chord_defect: vec![0.; dropped_diag.len()],
            dropped_diag,
            full_newton: FullNewtonStamp::bind(circuit, &native, &boundary, pattern, &devices),
            fresh_full: false,
            devices,
            device_slots,
            exact_native_stamp: false,
            dirty_cols: condense::DirtySlots::new(m),
            factored_current: false,
            linear_key: None,
            dirty_ready: false,
            active_g: triplets(&active_g),
            capacitance: active_c.iter().map(|t| t.2).collect(),
            active_c,
            private_count,
            packed_only,
            private_thermal: correction_rows[m..]
                .iter()
                .enumerate()
                .filter_map(|(j, &i)| core.thermal[i].then_some((i, j)))
                .collect(),
            private_history: if private_span.is_some() {
                Vec::new()
            } else {
                vec![0.; correction_rows.len() - m]
            },
            private_span,
            private_x: vec![0.; correction_rows.len() - m],
            private_dx: vec![0.; correction_rows.len() - m],
            correction_rows,
            correction_atol,
            residual_scales,
            five_private_rows: private_offsets.windows(2).all(|p| p[1] - p[0] == 5),
            private_offsets,
            expansion,
            private_matrices,
            scratch,
            alternate_private,
            boundary_span: span(&boundary),
            boundary,
            interior,
            index,
            native,
        })
    }

    // Work in circuit coordinates before binding any boundary slots. The
    // fixed R/C stamps exclude ground and zero values. Only interior edges
    // join components, even when several nets share a supply terminal.
    fn passive_cliques(
        split: &PassiveLinearDecomposition,
        index: &[usize],
        interior: &mut Vec<usize>,
        kept: &mut [bool],
        has_private: bool,
        shape: &mut ReducedShape,
    ) -> std::result::Result<Vec<Vec<usize>>, &'static str> {
        if interior.is_empty() {
            return Ok(Vec::new());
        }
        let mut sets = circuit_components::Components::new(interior.len());
        let stamps = split.g_lin.iter().chain(&split.c_lin);
        for &(i, j, _) in stamps.clone() {
            if i != j && index[i] != usize::MAX && index[j] != usize::MAX {
                sets.join(index[i], index[j]);
            }
        }
        let mut terminals = vec![Vec::new(); interior.len()];
        for &(i, j, _) in stamps {
            if kept[i] && index[j] != usize::MAX {
                terminals[sets.root(index[j])].push(i);
            }
        }
        let mut sizes = vec![0; interior.len()];
        for i in 0..interior.len() {
            sizes[sets.root(i)] += 1;
        }
        // A retained component stays sparse in the boundary. Components
        // have no interior edges between them, so retention cannot widen
        // any of the other borders. Keep the original row and clique order.
        let mut retain = vec![false; interior.len()];
        for ((block, n), keep) in terminals.iter_mut().zip(sizes).zip(&mut retain) {
            block.sort_unstable();
            block.dedup();
            shape.max_comp_n = shape.max_comp_n.max(n);
            shape.max_comp_b = shape.max_comp_b.max(block.len());
            if !condense::reduced::border_fits(n, block.len(), block.len()) {
                *keep = true;
                shape.retained_components += 1;
                shape.retained_rows += n;
                block.clear();
            }
        }
        if shape.retained_components != 0 {
            let mut neighbors = vec![Vec::new(); interior.len()];
            for &(i, j, _) in split.g_lin.iter().chain(&split.c_lin) {
                if i != j && index[i] != usize::MAX && retain[sets.root(index[i])] {
                    neighbors[index[i]].push(j);
                }
            }
            for row in &mut neighbors {
                row.sort_unstable();
                row.dedup();
                shape.deg12_remaining_rows += usize::from(matches!(row.len(), 1 | 2));
            }
        }
        interior.retain(|&i| {
            kept[i] = retain[sets.root(index[i])];
            !kept[i]
        });
        shape.boundary_dim = kept.iter().filter(|&&k| k).count();
        shape.interior_dim = interior.len();
        if interior.is_empty() && !has_private {
            return Err("passive_border_budget");
        }
        terminals.retain(|block| !block.is_empty());
        Ok(terminals)
    }

    fn pattern(
        devices: &Matrix,
        passive: [&Matrix; 2],
        active: [&Matrix; 2],
        cliques: Vec<Vec<usize>>,
    ) -> Matrix {
        let m = devices.dim();
        let mut rows = vec![Vec::new(); m];
        for (i, row) in rows.iter_mut().enumerate() {
            for a in [devices, active[0], active[1], passive[0], passive[1]] {
                for &(j, _) in a.row(i) {
                    if j < m {
                        row.push((j, 0.));
                    }
                }
            }
        }
        for block in cliques {
            for &i in &block {
                rows[i].extend(block.iter().map(|&j| (j, 0.)));
            }
        }
        let mut pattern = Matrix::new(m);
        for (i, mut row) in rows.into_iter().enumerate() {
            row.sort_unstable_by_key(|p| p.0);
            row.dedup_by_key(|p| p.0);
            pattern.replace_row(i, row);
        }
        pattern
    }

    // A weighted retry can retain the permutation and scales of an earlier
    // Jacobian. Checkpoints omit both. Rebuild only this numeric factor so
    // the next step starts with the same matching and retry as a replay.
    fn clear_reduced_retry(&mut self, workers: usize) {
        let lu = self.lu.factorization.sparse_numeric().unwrap();
        if lu.used_reduced_retry() {
            self.lu.factorization = self
                .symbolic
                .factorization(&self.stage.h, workers)
                .expect("already analyzed reduced plan");
            self.carry = None;
            self.linear_key = None;
            self.healthy_rank.clear();
            self.factored_current = false;
            self.dirty_ready = false;
            self.exact_native_stamp = false;
        }
    }

    fn assemble(&mut self, k: f64, history: &[f64]) -> Result<()> {
        self.probe_rhs.clear();
        let interior = if self.mapped_history {
            history
        } else if let Some(span) = &self.interior_span {
            &history[span.clone()]
        } else {
            for (&i, b) in self.interior.iter().zip(&mut self.bi) {
                *b = history[i];
            }
            &self.bi
        };
        if let Some(span) = &self.boundary_span {
            self.base.copy_from_slice(&history[span.clone()]);
        } else {
            for (&i, b) in self.boundary.iter().zip(&mut self.base) {
                *b = history[i];
            }
        }
        let key = Some(k.to_bits());
        let current = self.stage.k_bits == key;
        let hit = (!current)
            .then(|| self.older.iter().position(|s| s.k_bits == key))
            .flatten();
        let build = !current && hit.is_none();
        if build {
            for (entry, c) in self.active_c.iter_mut().zip(&self.capacitance) {
                entry.2 = k * c;
            }
        }
        // Passive reduction must select k and replay the new history even
        // on a hit. Only misses need the active overlay and CSC projection.
        let assembled = if let Some(assembler) = &mut self.assembler {
            assembler.assemble_in_place(
                k,
                build.then_some((&self.active_g, &self.active_c)),
                &mut self.base,
                interior,
                self.mapped_history,
            )?
        } else {
            None
        };
        if current {
            return Ok(());
        }
        self.healthy_rank.clear();
        self.factored_current = false;
        self.dirty_ready = false;
        if self.stage.k_bits.is_some() {
            let next = if let Some(index) = hit {
                self.older.remove(index)
            } else if self.older.len() == StageSeed::CAPACITY - 1 {
                self.older.remove(0)
            } else {
                self.stage.vacant()
            };
            self.older.push(std::mem::replace(&mut self.stage, next));
            if let Some(other) = &mut self.alternate_private {
                std::mem::swap(&mut self.scratch, other);
            }
        }
        let seed = &mut self.stage;
        if build {
            let map = self.lu.factorization.sparse_numeric().unwrap().csr_to_csc();
            if let Some(values) = assembled {
                seed.values.copy_from_slice(values);
            } else {
                seed.values.fill(0.);
                for &(i, j, v) in self.active_g.iter().chain(&self.active_c) {
                    seed.values[map[seed.h.slot(i, j)]] += v;
                }
            }
            for ((_, v), &slot) in seed.h.entries_mut().iter_mut().zip(map) {
                *v = seed.values[slot];
            }
            for (i, (start, norm)) in seed.rank_prefix.iter_mut().enumerate() {
                let len = *start - seed.h.row_slots(i).start;
                let row = seed.h.row(i);
                *norm = row[..len].iter().map(|p| p.1.abs()).sum();
                seed.zero_rows[i] = row.iter().all(|p| p.1 == 0.);
            }
            seed.diag.clear();
            seed.diag.extend(self.dropped_diag.iter().map(|c| k * c));
            seed.pairs.clear();
            seed.pairs
                .extend(self.dropped_caps.iter().map(|&(i, j, c)| (i, j, k * c)));
            seed.k_bits = key;
        }
        self.values.copy_from_slice(&seed.values);
        self.exact_native_stamp = false;
        for ((_, v), slot) in self
            .devices
            .entries_mut()
            .iter_mut()
            .zip(&mut self.device_slots)
        {
            slot.seed = self.values[slot.csc];
            *v = slot.seed;
        }
        // Both CSC buffers retain the same linear-only slots across swaps.
        self.factored.copy_from_slice(&seed.values);
        Ok(())
    }

    fn sources(&mut self, circuit: &Circuit, t: f64) {
        let mut add = |p: Node, v| {
            if p != GROUND {
                self.base[self.index[p.0]] += v;
            }
        };
        for (i, &(p, n, _)) in circuit.core.sources.iter().enumerate() {
            let v = circuit.source_value(DcTerms::CLEAN, i, t, true);
            add(p, v);
            add(n, -v);
        }
        for &(row, flux) in &circuit.trapped_flux {
            add(row, flux);
        }
        for tr in circuit.transitions.iter() {
            add(tr.branch, tr.value(t));
        }
        for SmoothCurrent(p, n, law) in &circuit.core.smooth {
            let v = law(t, circuit.source_limit).0;
            add(*p, -v);
            add(*n, v);
        }
    }

    // Delta form: J_active contributes only to the matrix. The RHS
    // already contains -H_red x_b, so subtract the actual terminal laws.
    fn stamp_builtin(&mut self, core: &Core, w: &Workspace, k: f64, jacobian: bool) -> bool {
        let x = &self.x;
        let rhs = &mut self.rhs;
        let node = |i: Node| {
            if i == GROUND {
                i
            } else {
                Node(self.index[i.0])
            }
        };
        let direct = self.native.devices.is_empty();
        let entries = self.devices.entries_mut();
        if direct && jacobian {
            for slot in &self.device_slots {
                self.values[slot.csc] = slot.seed;
            }
        }
        let mut slots = self.builtin_slots.iter();
        let mut slopes = self.builtin_slopes.iter_mut();
        let mut add = |i: Node, j: Node, v: f64| {
            if jacobian && i != GROUND && j != GROUND {
                let slot = *slots.next().unwrap();
                // Save the live, uncondensed derivative, including transitions
                // to zero. The unlimited sample must not replace this tangent.
                if let Some(slope) = slopes.next() {
                    *slope = v;
                }
                if v != 0. {
                    if direct {
                        self.values[slot] += v;
                    } else {
                        entries[slot].1 += v;
                    }
                }
            }
        };
        for d in &core.diodes {
            let (_, current, g) = d.operating_point(x);
            let (p, n) = (node(d.p), node(d.n));
            add(p, p, g);
            add(p, n, -g);
            add(n, n, g);
            add(n, p, -g);
            inject(rhs, p, -current);
            inject(rhs, n, current);
        }
        let mut limited = false;
        for (dev, prepared) in core.devices.iter().zip(&w.prepared) {
            limited |= prepared.flags.limited;
            let nodes = dev.0.nodes();
            let out = &prepared.out;
            let charge = dev.0.has_nonlinear_charge();
            for (i, &row) in nodes.iter().enumerate() {
                let r = node(row);
                inject(rhs, r, -out.f[i]);
                if charge {
                    inject(rhs, r, -k * out.q[i]);
                }
                if !jacobian {
                    continue;
                }
                for (j, &col) in nodes.iter().enumerate() {
                    let slot = i * nodes.len() + j;
                    let g = out.jf[slot] + if charge { k * out.jq[slot] } else { 0. };
                    add(r, col, g);
                }
            }
        }
        limited
    }

    fn update_factor(
        &mut self,
        w: &mut Workspace,
        k: f64,
        iter: usize,
    ) -> std::result::Result<(), ReducedFailure> {
        use crate::profiling::Stage;
        // Invalidate before even attempting a refactor or pivot search.
        self.healthy_rank.clear();
        let sparse = self.lu.factorization.sparse_numeric().unwrap();
        let before = sparse.stats();
        let _factor = if before.factor_calls == 0 || iter == crate::sparse_lu::REPIVOT_ITER {
            Stage::Factor
        } else {
            Stage::Refactor
        }
        .enter();
        self.factored_current = false;
        if std::mem::take(&mut self.dirty_ready) && self.stage.k_bits == Some(k.to_bits()) {
            sparse.update_jacobian_with_dirty_cols(k, &self.values, iter, self.dirty_cols.words())
        } else {
            sparse.update_jacobian(k, &self.values, iter)
        }
        .map_err(|_| ReducedFailure::Rank)?;
        // Finishing a CSC update clears the previous stage coefficient.
        sparse.record_stage(k, &self.values);
        let prior_updates = w.lu_calls.1;
        self.lu
            .record_update(before, &mut w.lu_calls, self.stage.h.dim());
        w.newton_scratch.limited_nr.record_stamp_refactors(
            w.lu_calls.1 - prior_updates,
            w.limited,
            self.scratch.has_limit_correction(),
        );
        // solve_csc must see the exact coefficients that produced L and U,
        // even when the next evaluation stamps a different tangent.
        std::mem::swap(&mut self.values, &mut self.factored);
        self.factored_current = true;
        self.exact_native_stamp = false;
        self.chord = false;
        Ok(())
    }

    fn solve_and_check(
        &mut self,
        workers: usize,
        policy: RankPolicy,
        candidate: Option<&ReducedCorrection>,
        nonlinear: bool,
        tolerances: [f64; 3],
        live_chord: Option<f64>,
    ) -> std::result::Result<ReducedCorrection, ReducedFailure> {
        let _solve = crate::profiling::Stage::Solve.enter();
        let (mut metrics, unrefined) = self.solve_correction(workers, policy, candidate)?;
        if let Some(previous) = candidate {
            metrics.rail_solve += previous.metrics.rail_solve;
            if crate::sparse_lu::same_stamp(&self.delta, &self.rank_scratch) {
                return Ok(ReducedCorrection {
                    metrics,
                    unrefined,
                    small: previous.small,
                    step: previous.step,
                });
            }
        }
        // The live Schur defect only depends on the boundary delta. Reject
        // before any private back substitution. The strict retry above can
        // reuse this check only when every bit of that delta survived.
        if live_chord.is_some_and(|k| !self.chord_accurate(k, tolerances)) {
            return Err(ReducedFailure::Nonconverged);
        }
        let reltol = tolerances[0];
        let private = self.expand_private(workers, nonlinear, reltol)?;
        drop(_solve);
        let (small, step) = self.apply_correction(nonlinear, reltol, private);
        Ok(ReducedCorrection {
            metrics,
            small,
            step,
            unrefined,
        })
    }

    #[inline]
    fn solve_correction(
        &mut self,
        workers: usize,
        policy: RankPolicy,
        candidate: Option<&ReducedCorrection>,
    ) -> std::result::Result<(Metrics, bool), ReducedFailure> {
        use ReducedFailure::*;
        #[cfg(any(test, feature = "profiling-counters"))]
        if candidate.is_none() {
            crate::profiling::count(|c| &mut c.reduced_solves);
        }
        let start = Instant::now();
        let factor = &mut self.lu.factorization;
        let sparse = factor.sparse_numeric().unwrap();
        let a = &self.stage.h;
        let unrefined = if policy == RankPolicy::InteriorNewton {
            // A small trial is certified against this same CSC stamp under
            // Strict before acceptance. Frozen probes solve strictly too.
            sparse
                .solve_csc_trial(
                    a,
                    &self.factored,
                    &self.rhs,
                    workers,
                    &mut self.delta,
                    crate::linear::InteriorScreen::Pivots,
                )
                .map_err(|_| Rank)?
        } else {
            // The retry follows the small correction without a restamp or
            // factor update. A warning may have refined the trial already,
            // in which case strict policy must start from a fresh solve.
            if candidate.is_some_and(|c| c.unrefined) {
                sparse.certify_csc_existing(
                    a,
                    &self.factored,
                    &self.rhs,
                    workers,
                    &mut self.delta,
                    policy,
                )
            } else {
                sparse.solve_csc_into(
                    a,
                    &self.factored,
                    &self.rhs,
                    workers,
                    &mut self.delta,
                    policy,
                )
            }
            .map_err(|_| Rank)?;
            false
        };
        let mut metrics = factor.metrics;
        metrics.rail_solve = start.elapsed();
        metrics.reused_factor = self.chord;
        Ok((metrics, unrefined))
    }

    fn expand_private(
        &mut self,
        workers: usize,
        nonlinear: bool,
        reltol: f64,
    ) -> std::result::Result<(bool, f64), ReducedFailure> {
        use ReducedFailure::PrivateExpand;
        if self.private_count == 0 {
            return Ok((true, 0.));
        }
        let offsets = &self.private_offsets;
        let devices = offsets.len() - 1;
        if self.private_dx.len() != offsets[devices] {
            return Err(PrivateExpand);
        }
        let atol = &self.correction_atol[self.boundary.len()..];
        // Consume the rounded update while each tile of back substitutions
        // is still local to its worker. Keep the original bias for rollback.
        let expand = |range: std::ops::Range<usize>, dx: &mut [f64]| -> Result<(bool, f64)> {
            let base = offsets[range.start];
            let mut small = true;
            let mut peak = 0_f64;
            for first in (range.start..range.end).step_by(128) {
                let end = (first + 128).min(range.end);
                let rows = offsets[first]..offsets[end];
                let tile = &mut dx[rows.start - base..rows.end - base];
                self.native.expand_private_range(
                    &self.scratch,
                    &self.delta,
                    first..end,
                    offsets,
                    tile,
                )?;
                let (passed, change) = private_correction(
                    &self.private_x[rows.clone()],
                    tile,
                    &atol[rows],
                    nonlinear,
                    reltol,
                );
                small &= passed;
                peak = peak.max(change);
            }
            Ok((small, peak))
        };
        if self.expansion.is_empty() {
            return expand(0..devices, &mut self.private_dx).map_err(|_| PrivateExpand);
        }
        // The expansion schedule has at most four lanes. Merge by job
        // index, including the infinity sentinel for invalid candidates.
        let mut checks = [(true, 0.); 4];
        let checks = &mut checks[..self.expansion.len()];
        let mut rest = self.private_dx.as_mut_slice();
        let jobs = self
            .expansion
            .iter()
            .zip(&mut *checks)
            .map(|(range, check)| {
                let len = offsets[range.end] - offsets[range.start];
                let (dx, tail) = std::mem::take(&mut rest).split_at_mut(len);
                rest = tail;
                (range.clone(), dx, check)
            });
        crate::linear::parallel_jobs(jobs, workers, |(range, dx, check)| {
            *check = expand(range, dx)?;
            Ok(())
        })
        .map_err(|_| PrivateExpand)?;
        Ok(checks
            .iter()
            .fold((true, 0_f64), |(small, peak), &(ok, change)| {
                (small && ok, peak.max(change))
            }))
    }

    // Stamp the full two-terminal current when reconstructing the exact RHS.
    fn stamp_couplings(pairs: &[(u16, u16, f64)], x: &[f64], rhs: &mut [f64]) {
        for &(i, j, c) in pairs {
            let (i, j) = (i as usize, j as usize);
            let current = c * (x[i] - x[j]);
            rhs[i] -= current;
            rhs[j] += current;
        }
    }

    fn coupling_accurate(&mut self, k: f64, [_, abstol, vntol]: [f64; 3]) -> bool {
        if self.dropped_caps.is_empty() {
            return true;
        }
        self.chord_defect.fill(0.);
        // The factored matrix retains both diagonals. Only the omitted
        // off-diagonal entries contribute to the correction defect.
        for &(i, j, c) in &self.stage.pairs {
            let (i, j) = (i as usize, j as usize);
            self.chord_defect[i] += c * self.delta[j];
            self.chord_defect[j] += c * self.delta[i];
        }
        // Compare currents in each row, converting the absolute voltage
        // tolerance with that row's capacitive slope. The expanded endpoint
        // must still pass unlimited KCL with the original charge matrix.
        self.chord_defect
            .iter()
            .zip(&self.row_norms)
            .all(|(v, scale)| v.is_finite() && v.abs() <= abstol + k * scale[1] * vntol)
    }

    // Bound the lost linearized current in each boundary equation. Sum
    // magnitudes in CSR order so tied terminals cannot cancel a defect or
    // spend the row's tolerance once per column. The reduced RHS is a net
    // current, not the sum of branch magnitudes. Cap its relative allowance
    // at the absolute floor since private elimination can amplify that RHS.
    // The full, unlimited endpoint still has to pass reduced_balance.
    fn chord_accurate(&mut self, k: f64, tolerances: [f64; 3]) -> bool {
        if !self.coupling_accurate(k, tolerances) {
            return false;
        }
        let [reltol, abstol, _] = tolerances;
        let floor = abstol.min(THERMAL_F_ATOL);
        self.exact_native_stamp
            || self.rhs.iter().enumerate().all(|(i, rhs)| {
                let mut defect = 0.;
                for csr in self.devices.row_slots(i) {
                    let slot = self.device_slots[csr].csc;
                    let a = self.values[slot];
                    let frozen = self.factored[slot];
                    if a != frozen {
                        defect += ((a - frozen) * self.delta[self.devices.column_at(csr)]).abs();
                    }
                }
                let budget = 0.1 * (floor + (reltol * rhs.abs()).min(floor));
                rhs.is_finite() && defect <= budget
            })
    }

    fn factor_generation(&mut self, k: f64, gmin: f64) -> FactorGeneration {
        let stats = self.lu.factorization.sparse_numeric().unwrap().stats();
        [
            stats.factor_calls,
            stats.refactor_calls,
            k.to_bits(),
            gmin.to_bits(),
        ]
    }

    // A residual-only probe has no live tangent. Screen exactly the
    // unperturbed LU that seeded the chain, preserving the probe delta.
    fn certified_factor(&mut self, cert: &mut FactorCertificate, k: f64, gmin: f64) -> bool {
        use FactorCertificate::*;
        let current = self.factor_generation(k, gmin);
        match *cert {
            Pending(g) if g == current => {
                let _rank = crate::profiling::NewtonMisc::Rank.enter();
                *cert = if self.rank_warning(current, k, false) {
                    Failed(g)
                } else {
                    Healthy(g)
                };
            }
            Healthy(g) | Failed(g) if g == current => {}
            _ => *cert = Unavailable,
        }
        matches!(*cert, Healthy(_))
    }

    // A zero residual alone cannot resolve a floating boundary.
    fn unresolved_rank(&mut self, k: f64, gmin: f64) -> bool {
        let generation = self.factor_generation(k, gmin);
        self.rank_warning(generation, k, self.chord)
    }

    fn rank_warning(&mut self, generation: FactorGeneration, k: f64, live_chord: bool) -> bool {
        let sparse = self.lu.factorization.sparse_numeric().unwrap();
        let perturbed = live_chord
            && !self.exact_native_stamp
            && self
                .device_slots
                .iter()
                .any(|s| self.values[s.csc].to_bits() != self.factored[s.csc].to_bits());
        let norms = self.row_norms.as_flattened().iter().map(|v| v.to_bits());
        if !perturbed
            && generation
                .into_iter()
                .chain(norms.clone())
                .eq(self.healthy_rank.iter().copied())
        {
            return false;
        }
        let map = sparse.csr_to_csc();
        // For a chord include the change in tangent in the Schur perturbation
        // bound. Even a well-conditioned frozen LU cannot certify a new null
        // mode. If the bound is inconclusive, check the current factor instead.
        let threshold = crate::linear::schur_warning_threshold(self.index.len());
        for (i, (scale, &[g, c])) in self
            .rank_scratch
            .iter_mut()
            .zip(&self.row_norms)
            .enumerate()
        {
            let (start, mut norm) = self.stage.rank_prefix[i];
            let slots = &map[start..self.stage.h.row_slots(i).end];
            let mut factored_norm = norm;
            if live_chord {
                for &slot in slots {
                    let a = self.factored[slot];
                    factored_norm += a.abs();
                    norm += self.values[slot].abs() + (self.values[slot] - a).abs() / threshold;
                }
            } else {
                for &slot in slots {
                    norm += self.factored[slot].abs();
                }
                factored_norm = norm;
            }
            if let Some(margin) = &mut self.rank_margin {
                margin.norms[i] = factored_norm;
            }
            *scale = g + k * c + norm;
            // Even a fresh lumped factor can hide a floating mode. Include
            // ||H_rhs - H_lu|| by row in the same inverse perturbation test.
            if let Some(&dc) = self.dropped_diag.get(i) {
                *scale += k * dc / threshold;
            }
            if !scale.is_finite() {
                self.healthy_rank.clear();
                return true;
            }
        }
        self.healthy_rank.clear();
        let warning =
            if self.rank_margin.as_ref().is_some_and(|margin| {
                margin.resolved(&self.factored, &self.rank_scratch, threshold)
            }) {
                sparse.pivot_warning(self.index.len())
            } else {
                let _rank = crate::profiling::Other::InverseNorm1.enter();
                sparse.schur_rank_warning(&self.rank_scratch, self.index.len())
            };
        if !warning {
            // A passing perturbed chord may carry the factor into the next
            // stage, but only an exact tangent can cache the rank screen.
            self.healthy_rank.extend(generation);
            if !perturbed {
                self.healthy_rank.extend(norms);
            }
        }
        warning
    }

    // Reconstruct each Class B column in the frozen full pattern's order.
    // Sum every descriptor at a coordinate before taking its absolute value.
    fn physical_row<'a>(
        &'a self,
        core: &'a Core,
        k: f64,
        row: usize,
    ) -> Option<impl Iterator<Item = (usize, f64)> + 'a> {
        let physical = self.class_b_rows.get(&row)?;
        let g = core.g.row(row);
        let c = core.q.lin.row(row);
        let mut start = 0;
        Some(physical.columns.iter().map(move |column| {
            let mut value = column.g.map_or(0., |s| g[s].1) + k * column.c.map_or(0., |s| c[s].1);
            for source in &physical.sources[start..column.end] {
                value += match *source {
                    PhysicalSource::Builtin(slot) => self.builtin_slopes[slot],
                    PhysicalSource::Native { slot, entry } => {
                        let stamp = &self.scratch.physical[slot];
                        stamp.jr[entry] + k * stamp.jq[entry]
                    }
                };
            }
            start = column.end;
            (column.group, value)
        }))
    }

    // The full workspace may contain a different stage. Recover physical
    // slopes on demand, excluding the passive Schur contribution.
    fn tangent_entry(&self, core: &Core, k: f64, stamp: &[f64], row: usize, col: usize) -> f64 {
        let mut value = core.g.get(row, col) + k * core.q.lin.get(row, col);
        let (i, j) = (self.index[row], self.index[col]);
        if i < self.stage.h.dim() && j < self.stage.h.dim() {
            let entries = self.devices.row(i);
            if let Ok(slot) = entries.binary_search_by_key(&j, |p| p.0) {
                let csc = self.device_slots[self.devices.row_slots(i).start + slot].csc;
                value += stamp[csc] - self.stage.h.get(i, j);
            }
        }
        value
    }

    fn phases(&self) -> condense::ReducePhaseStats {
        self.assembler
            .as_ref()
            .map_or_else(Default::default, |p| p.stats())
    }

    fn expand_endpoint(
        &mut self,
        k: f64,
        history: &[f64],
        charge: &ChargeModel,
        q: &mut [f64],
    ) -> Result<()> {
        let Some(assembler) = &mut self.assembler else {
            return Ok(());
        };
        let interior = if self.mapped_history {
            history
        } else {
            self.interior_span
                .as_ref()
                .map_or(self.bi.as_slice(), |span| &history[span.clone()])
        };
        let y = &mut self.y;
        // The packed block order is a permutation, so finish scatter before
        // splitting the charge output into disjoint contiguous row ranges.
        let workers = assembler.workers();
        if self.fuse_charge
            && self.sparse_charge_rows.is_none()
            && charge.lin.product_workers(workers) == 1
        {
            assembler.expand_interior(k, &self.xb, interior, self.mapped_history, |i, value| {
                y[i] = value;
                q[i] = charge.linear_row(i, y);
            })?;
            // These rows may depend on the last interior to be scattered.
            for &i in &self.correction_rows {
                q[i] = charge.linear_row(i, y);
            }
        } else {
            assembler.expand_interior(k, &self.xb, interior, self.mapped_history, |i, value| {
                y[i] = value;
            })?;
            if self.fuse_charge {
                self.linear_charge_into(charge, &self.y, q, workers)?;
            }
        }
        Ok(())
    }

    fn linear_charge_into(
        &self,
        charge: &ChargeModel,
        y: &[f64],
        q: &mut [f64],
        workers: usize,
    ) -> Result<()> {
        let Some(rows) = &self.sparse_charge_rows else {
            return charge.fill_linear(y, workers, q);
        };
        q.fill(-0.);
        // A short boundary can own nearly all the nonzeros (and all
        // compensated plate sums). Partition the populated rows, not
        // the much longer vector containing empty private equations.
        let lanes = crate::linear::workers_for(workers, charge.lin.nnz(), 2048);
        if lanes > 1 && rows.len() >= 128 {
            let mut rest = q;
            let mut start = 0;
            let jobs = rows.chunks(64).map(|indices| {
                let end = indices[indices.len() - 1] + 1;
                let (out, tail) = std::mem::take(&mut rest).split_at_mut(end - start);
                rest = tail;
                (std::mem::replace(&mut start, end), out, indices)
            });
            return crate::linear::parallel_jobs(jobs, lanes, |(start, out, indices)| {
                for &i in indices {
                    out[i - start] = charge.linear_row(i, y);
                }
                Ok(())
            });
        }
        for &i in rows {
            q[i] = charge.linear_row(i, y);
        }
        Ok(())
    }

    fn stamp_iteration(
        &mut self,
        core: &Core,
        w: &mut Workspace,
        t: f64,
        k: f64,
        history: &[f64],
        jacobian: bool,
    ) -> std::result::Result<(), ReducedFailure> {
        use crate::profiling::Stage;
        use ReducedFailure::*;
        let assembly = Stage::Assembly.enter();
        let profiled = assembly.is_some();
        if !self.probe_rhs.is_empty() {
            std::mem::swap(&mut self.rhs, &mut self.probe_rhs);
            self.probe_rhs.clear();
        } else if self.ax_static_qr || core.traits.nonlinear() || !self.dropped_caps.is_empty() {
            let seed = &self.stage;
            seed.boundary_rhs(&self.base, &self.xb, &mut self.rhs, w.workers)
                .map_err(|_| ExpandAssemble)?;
            Self::stamp_couplings(&seed.pairs, &self.xb, &mut self.rhs);
            if !jacobian {
                self.probe_rhs.extend_from_slice(&self.rhs);
            }
        } else {
            self.rhs.copy_from_slice(&self.base);
        }
        w.mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        if !core.devices.is_empty() {
            w.evaluate_devices(core, t, &self.x, w.workers, false)
                .map_err(|e| Nonconverged.or_fatal(e))?;
        }
        self.dirty_ready = false;
        if jacobian {
            self.dirty_cols.clear();
        }
        w.limited = !self.packed_only && self.stamp_builtin(core, w, k, jacobian);
        if let Some(native) = &mut w.native {
            native.generation = None;
            let before = (profiled && (!jacobian || native.changed_columns().is_some()))
                .then(|| native.tral_arena_stats());
            let _eval = Stage::Eval.enter();
            self.fresh_full = false;
            if let Some(full) = self.full_newton.as_ref().filter(|_| {
                jacobian
                    && native.changed_columns().is_none()
                    && Arc::strong_count(&native.pool) == 1
            }) {
                let pool = native.pool.clone();
                let mut arenas = pool.lock().unwrap();
                native
                    .eval_locked(t, &self.x, w.mode, core.gmin, true, &mut arenas)
                    .map_err(|e| Rank.or_fatal(e))?;
                if !native.limited && !native.has_limit_correction() {
                    full.scatter(native, k, &mut self.devices, &mut self.rhs);
                    self.fresh_full = true;
                }
            }
            if !self.fresh_full {
                let mut inputs = std::mem::take(&mut self.inputs);
                let sources = self
                    .private_span
                    .as_ref()
                    .map_or(self.private_history.as_slice(), |span| {
                        &history[span.clone()]
                    });
                // Reborrow the two changing vectors without following a
                // separate heap allocation for each device's fixed stamp.
                if self.five_private_rows {
                    // The five-row tape consumes two 5x5 stamps per device.
                    // Walk all three streams in lockstep without loading
                    // offsets or computing variable strides in each pass.
                    let biases = self.private_x.as_chunks::<5>().0;
                    let rhs = sources.as_chunks::<5>().0;
                    let blocks = self.private_matrices.as_chunks::<50>().0;
                    inputs.extend(biases.iter().zip(rhs).zip(blocks).map(
                        |((x, sources), stamp)| {
                            let (g_ii, c_ii) = stamp.split_at(25);
                            Some(osdi::PrivateStep {
                                x,
                                sources,
                                g_ii,
                                c_ii,
                            })
                        },
                    ));
                } else {
                    let mut matrices = self.private_matrices.as_slice();
                    inputs.extend(self.private_offsets.windows(2).map(|pair| {
                        let rows = pair[0]..pair[1];
                        let n = rows.len();
                        if n == 0 {
                            return None;
                        }
                        let (stamp, rest) = matrices.split_at(2 * n * n);
                        matrices = rest;
                        let (g_ii, c_ii) = stamp.split_at(n * n);
                        Some(osdi::PrivateStep {
                            x: &self.private_x[rows.clone()],
                            sources: &sources[rows],
                            g_ii,
                            c_ii,
                        })
                    }));
                    debug_assert!(matrices.is_empty());
                }
                let (limited, _) = self
                    .native
                    .evaluate_and_stamp_reduced(
                        &mut *native,
                        &mut self.scratch,
                        osdi::ReducedStep {
                            x: &self.xb,
                            private: &inputs,
                            t,
                            mode: w.mode,
                            gmin: core.gmin,
                            k,
                        },
                        jacobian.then_some(&mut self.devices),
                        &mut self.rhs,
                    )
                    .map_err(|e| Rank.or_fatal(e))?;
                // Drop borrowed descriptors and reuse the allocation via
                // Vec's in-place collection, as in ReducedScratch::outputs.
                inputs.clear();
                self.inputs = inputs.into_iter().map(|_| None).collect();
                w.limited |= limited;
            }
            w.reduced_native_passes += u64::from(jacobian && !self.fresh_full);
            if profiled {
                let profile = w.reduced_profile.as_mut().unwrap();
                profile.probe_anchor_hits += self.scratch.probe_anchor_hits;
                profile.probe_anchor_misses += self.scratch.probe_anchor_misses;
                profile.record_reduced_pass(before.as_deref(), native, self.native.devices.len());
            }
            if !jacobian {
                return Ok(());
            }
            if self.devices.nnz() != self.device_slots.len() {
                return Err(Rank);
            }
            // Every native writer accumulates into CSR, including latent
            // devices. Compare the actual stamp, not the activity list. The
            // two CSC buffers swap after LU, so a return to the seed can
            // still require a write. Fold the exact chord check into this pass.
            let dirty = self.dirty_cols.words_mut();
            for ((col, v), slot) in self
                .devices
                .entries_mut()
                .iter_mut()
                .zip(&self.device_slots)
            {
                let changed = v.to_bits() != self.factored[slot.csc].to_bits();
                dirty[*col / 64] |= u64::from(changed) << (*col % 64);
                self.values[slot.csc] = std::mem::replace(v, slot.seed);
            }
            self.exact_native_stamp = dirty.iter().all(|&word| word == 0);
        } else if jacobian && self.factored_current {
            // Builtin-only stamps write CSC directly. Compare after the
            // final writer, including tied terminals and returns to seed.
            for (csr, slot) in self.device_slots.iter().enumerate() {
                if self.values[slot.csc].to_bits() != self.factored[slot.csc].to_bits() {
                    self.dirty_cols.mark(self.devices.column_at(csr));
                }
            }
        }
        self.dirty_ready = jacobian && self.factored_current;
        drop(assembly);
        Ok(())
    }

    fn apply_correction(
        &mut self,
        nonlinear: bool,
        reltol: f64,
        private: (bool, f64),
    ) -> (bool, f64) {
        use crate::profiling::NewtonMisc;
        let _conv = NewtonMisc::ConvCheck.enter();
        // Keep delta intact for strict refinement. Only scatter intermediate
        // candidates when full-coordinate evaluation or damping needs them.
        let (mut small, mut largest) = private;
        if self.packed_only {
            let (ok, peak) = packed_correction(
                &self.xb,
                &mut self.next_xb,
                Some(&self.delta),
                &self.correction_atol[..self.xb.len()],
                nonlinear,
                reltol,
            );
            return (small && ok, largest.max(peak));
        }
        for (j, ((y, &x), &dx)) in self
            .next_xb
            .iter_mut()
            .zip(&self.xb)
            .zip(&self.delta)
            .enumerate()
        {
            *y = if nonlinear { x + dx } else { dx };
            self.y[self.boundary[j]] = *y;
            let change = (x - *y).abs();
            small &= change <= self.correction_atol[j] + reltol * y.abs();
            largest = largest.max(change);
            if !y.is_finite() {
                return (false, f64::INFINITY);
            }
        }
        // Only thermal damping reads private voltages before acceptance.
        for &(i, j) in &self.private_thermal {
            self.x[i] = self.private_x[j];
            self.y[i] = self.private_dx[j];
        }
        (small, largest)
    }

    fn advance(&mut self, alpha: f64, endpoint: bool) {
        self.probe_rhs.clear();
        debug_assert!(!self.packed_only || alpha == 1.);
        if alpha == 1. {
            std::mem::swap(&mut self.xb, &mut self.next_xb);
            // Keep the pre-probe bias packed for a possible rollback.
            std::mem::swap(&mut self.private_x, &mut self.private_dx);
        } else {
            for (&i, v) in self.boundary.iter().zip(&mut self.xb) {
                self.y[i] = self.x[i] + alpha * (self.y[i] - self.x[i]);
                *v = self.y[i];
            }
            for (x, &y) in self.private_x.iter_mut().zip(&self.private_dx) {
                *x += alpha * (y - *x);
            }
        }
        if !endpoint {
            if !self.packed_only {
                std::mem::swap(&mut self.x, &mut self.y);
            }
            return;
        }
        if self.packed_only {
            if let Some(span) = &self.boundary_span {
                self.y[span.clone()].copy_from_slice(&self.xb);
            } else {
                for (&i, &v) in self.boundary.iter().zip(&self.xb) {
                    self.y[i] = v;
                }
            }
        }
        if let Some(span) = &self.private_span {
            self.y[span.clone()].copy_from_slice(&self.private_x);
        } else {
            for (&i, &v) in self.correction_rows[self.boundary.len()..]
                .iter()
                .zip(&self.private_x)
            {
                self.y[i] = v;
            }
        }
    }

    // Compare the same scaled equations throughout a chain, including
    // private KCL before elimination. The endpoint uses reduced_balance.
    fn scaled_residual(&self, circuit: &Circuit) -> f64 {
        let _conv = crate::profiling::NewtonMisc::ConvCheck.enter();
        let norm = self.scratch.private_norm() / circuit.core.tolerances[1];
        scaled_boundary_norm(norm, &self.rhs, &self.residual_scales)
    }

    // The reduced LU and every private pivot belong to the same fresh
    // iteration. Neither matrix may be refreshed independently in this solve.
    fn frozen_correction(
        &mut self,
        circuit: &Circuit,
        w: &mut Workspace,
        norm: f64,
        previous_norm: Option<f64>,
        previous_step: f64,
        wakes: u64,
    ) -> Option<(Metrics, bool, f64)> {
        let native = w.native.as_ref()?;
        if w.limited
            || self.scratch.has_limit_correction()
            || native.chord_wakes() != wakes
            || !norm.is_finite()
            || match previous_norm {
                Some(before) => norm > 0.35 * before || !native.can_probe_reduced(&self.scratch),
                // A new history has no contraction witness. Use the entry
                // step cap and require a live defect check instead.
                None => !native.can_check_chord(),
            }
        {
            return None;
        }
        self.chord = true;
        let ReducedCorrection {
            metrics,
            small,
            step,
            ..
        } = self
            .solve_and_check(
                w.workers,
                RankPolicy::Strict,
                None,
                true,
                circuit.core.tolerances,
                None,
            )
            .ok()?;
        let limit = if previous_norm.is_some() {
            0.6 * previous_step
        } else {
            1e-4
        };
        if step > limit
            || (!self.packed_only && circuit.newton_damping(&self.x, &self.y, w, false) != 1.)
            || w.limited
        {
            return None;
        }
        Some((metrics, small, step))
    }

    // Traverse the complete packed endpoint in a fixed order, independent
    // of the worker partition. Compare squared RMS without taking a root.
    fn nearby_predictor(&self, guess: &[f64], peak: f64) -> bool {
        let mut changes = self
            .correction_rows
            .iter()
            .chain(&self.interior)
            .zip(self.xb.iter().chain(&self.private_x).chain(&self.bi))
            .map(|(&i, &old)| (guess[i] - old).abs());
        // At the ordinary carry radius the RMS limit is redundant.
        if peak <= 1e-5 {
            return changes.all(|change| change <= peak);
        }
        let mut squared = 0.;
        for change in changes {
            if change > peak {
                return false;
            }
            let millivolts = change * 1e3;
            squared += millivolts * millivolts;
        }
        squared <= guess.len() as f64
    }

    // Try the strict probe directly. Keep the pre-probe iterate intact for
    // a live tangent retry, including private rows normally held only packed.
    fn try_frozen_endpoint(
        &mut self,
        circuit: &Circuit,
        w: &mut Workspace,
        t: f64,
        k: f64,
        stage: ReducedHistory<'_>,
    ) -> std::result::Result<Option<VerifiedBalance>, ReducedFailure> {
        let native = w.native.as_ref().unwrap();
        // restore_probe owns the inputs of every native miss. SAMPLE may
        // also write limiters on lanes skipped by the probe.
        // VX SAMPLE already saves the complete input history before any
        // native miss. Reuse it for rollback instead of taking a second
        // copy and displacing the accepted snapshot from the pool.
        let vx_rollback = self.scratch.probe_anchor_hits != 0 && native.has_dormancy();
        let skipped = (!vx_rollback && (self.scratch.probe_anchor_hits != 0 || native.has_latent()))
            .then(|| native.pool.lock().unwrap().native_snapshot());
        self.advance(1., true);
        let balance = match self.sample_endpoint(circuit, w, t, k, stage, true) {
            Ok((None, _)) if vx_rollback => {
                w.native
                    .as_ref()
                    .unwrap()
                    .restore_sample_inputs()
                    .map_err(|e| ReducedFailure::Nonconverged.or_fatal(e))?;
                None
            }
            Ok((balance, _)) => balance,
            // The expansion precedes every device callback. The live tangent
            // moves to another boundary, whose interior may still resolve.
            Err(ReducedFailure::ExpandAssemble) => {
                w.reduced_recovery.frozen_expand_fallback += 1;
                None
            }
            Err(e) => return Err(e),
        };
        if balance.is_none() {
            if let Some(image) = skipped {
                w.native
                    .as_ref()
                    .unwrap()
                    .pool
                    .lock()
                    .unwrap()
                    .restore(&image)
                    .map_err(|e| ReducedFailure::Nonconverged.or_fatal(e))?;
            }
            std::mem::swap(&mut self.xb, &mut self.next_xb);
            std::mem::swap(&mut self.private_x, &mut self.private_dx);
        }
        Ok(balance)
    }

    fn uses_lanczos(&self) -> bool {
        self.assembler.as_ref().is_some_and(|a| a.lanczos.is_some())
    }

    fn sample_endpoint(
        &mut self,
        circuit: &Circuit,
        w: &mut Workspace,
        t: f64,
        k: f64,
        history: ReducedHistory<'_>,
        frozen: bool,
    ) -> std::result::Result<(Option<VerifiedBalance>, bool), ReducedFailure> {
        use crate::profiling::NewtonMisc;
        use ReducedFailure::*;
        let core = &circuit.core;
        let sample = NewtonMisc::SampleCopy.enter();
        let profiled = sample.is_some();
        // Every returned stage (including midpoints and embedded LTE
        // solves) owns an expanded state before any charge is sampled.
        // Even a frozen SAMPLE records the full bias for generation checks,
        // and physical KCL reads the interior voltages. Reuse independent
        // blocks inside expand_interior, before publishing that bias.
        // Start the LTE stencil in its final allocation. Even a fused
        // interior expansion writes directly to the built-in prefix.
        let scratch = &mut w.newton_scratch;
        let rows = self.y.len();
        let mut storage = w
            .native
            .as_ref()
            .filter(|n| {
                circuit.reduced_preset.is_some()
                    && core.groups.is_empty()
                    && core.shorts.is_empty()
                    && circuit.can_check_stage(n)
            })
            .map(|n| {
                let len = rows + n.local_charge.len();
                if circuit.evolution.is_some() {
                    scratch.storage.take_filled(len, -0.)
                } else {
                    scratch.storage.take(len)
                }
            });
        let q = if let Some(q) = &mut storage {
            &mut Arc::get_mut(q).unwrap()[..rows]
        } else {
            scratch.charge.resize(rows, 0.);
            scratch.charge.as_mut_slice()
        };
        self.expand_endpoint(k, history.rhs, circuit.transient_charge(), q)
            .map_err(|_| ExpandAssemble)?;
        if let Some(modal) = self.assembler.as_mut().and_then(|a| a.active_modal()) {
            modal
                .audit(
                    &self.interior,
                    &core.g,
                    &core.q.lin,
                    k,
                    &self.y,
                    history.rhs,
                )
                .map_err(|_| ExpandAssemble)?;
        }
        let mut refreshed_generation = None;
        if let Some(native) = &mut w.native {
            let pool = native.pool.clone();
            let mut arenas = pool.lock().unwrap();
            // A live chord freezes the solve, not the preceding full stamp.
            // Only that stamp owns F, Q, local charges and scales. A packed
            // or frozen probe cannot publish them. The native witness checks
            // every bias bit, including passive expansion and signed zero.
            let reuse = std::mem::take(&mut self.fresh_full)
                && !frozen
                && !w.limited
                && history.iteration.is_empty()
                && native.reuse_newton_residual(t, &self.x, &self.y, core.gmin, &mut arenas);
            if !reuse {
                arenas
                    .restore(history.iteration)
                    .map_err(|e| Nonconverged.or_fatal(e))?;
                native.generation = None;
                let before = (profiled && native.changed_columns().is_some())
                    .then(|| native.tral_arena_stats());
                // Absolute SAMPLE selects displaced survivors during the
                // trust check and runs eval_mapped_batch_indexed once for
                // each compacted batch. EndpointReplay would also evaluate
                // every stationary anchor on a shared rail.
                native
                    .eval_locked(t, &self.y, EvalMode::SAMPLE, core.gmin, false, &mut arenas)
                    .map_err(|e| Nonconverged.or_fatal(e))?;
                if native.refreshed_displaced {
                    refreshed_generation = native.generation;
                }
                if profiled {
                    w.reduced_profile.as_mut().unwrap().record_reduced_pass(
                        before.as_deref(),
                        native,
                        self.native.devices.len(),
                    );
                }
            }
            if frozen && native.limited {
                return Ok((None, false));
            }
            if native.limited {
                return Err(Nonconverged);
            }
        }
        let endpoint = if frozen || self.fuse_charge || storage.is_some() {
            ReducedEndpoint::Expanded {
                y: &self.y,
                frozen,
                storage,
            }
        } else {
            ReducedEndpoint::Sample(&self.y)
        };
        drop(sample);
        let (balance, woke) = circuit
            .reduced_balance(w, t, endpoint, history.rhs, self, k)
            .map_err(|e| Balance.or_fatal(e))?;
        // Never iterate past a failed physical audit on a projected stage.
        if balance.is_none() && self.uses_lanczos() {
            return Err(Balance);
        }
        Ok((
            balance.map(|mut b| {
                b.refreshed_generation = refreshed_generation;
                b
            }),
            woke,
        ))
    }

    fn finish_stage(
        &mut self,
        circuit: &Circuit,
        w: &mut Workspace,
        iterations: usize,
        metrics: Metrics,
        balance: VerifiedBalance,
        carry: Option<u8>,
    ) -> (Vec<f64>, StageReport) {
        use crate::profiling::NewtonMisc;
        let _copy = NewtonMisc::SampleCopy.enter();
        self.carry = carry;
        w.timing.condensed_rows = self.index.len() - self.boundary.len();
        if w.native.is_some() {
            w.timing.stage(iterations);
        }
        // A modal endpoint returns directly to this plan. The general
        // iterate pool can contain nonzero voltages in its padding slots.
        let mut endpoint = if circuit.evolution.is_some() {
            Vec::new()
        } else {
            w.newton_scratch.take_iterate()
        };
        if self.carry.is_some() {
            // xb and private_x are already current. Only passive rows
            // need saving for the next stage's entry chord check.
            if let Some(assembler) = &mut self.assembler {
                assembler.take_expanded_interior(&mut self.bi);
            }
        }
        std::mem::swap(&mut endpoint, &mut self.y);
        (
            endpoint,
            StageReport {
                floating_groups: Vec::new(),
                iterations,
                metrics,
                balance: Some(balance),
            },
        )
    }

    // History (including any noise) is fixed throughout a Newton stage,
    // but is never reused across stages, even when k has identical bits.
    fn solve(
        &mut self,
        circuit: &Circuit,
        w: &mut Workspace,
        t: f64,
        guess: &[f64],
        k: f64,
        stage: ReducedHistory<'_>,
    ) -> std::result::Result<(Vec<f64>, StageReport), ReducedFailure> {
        use crate::profiling::{NewtonMisc, Stage};
        use ReducedFailure::*;
        let ReducedHistory {
            rhs: history,
            iteration: iteration_history,
        } = stage;
        let core = &circuit.core;
        let assembly = Stage::Assembly.enter();
        let profiled = assembly.is_some();
        // A lumped linear solve also needs residual corrections. Start it
        // at zero to retain the absolute solver's predictor independence.
        let ax_qr = self.ax_static_qr;
        let nonlinear = ax_qr || core.traits.nonlinear();
        let linear_lumped = !nonlinear && !self.dropped_caps.is_empty();
        let corrections = nonlinear || linear_lumped;
        let chords = nonlinear && !ax_qr && circuit.chord_depth >= 1;
        // Compare the packed certified endpoint before overwriting history.
        // A changed coefficient or distant predictor requires a fresh LU.
        // Ax and Mx can carry the boundary LU across a wider prediction
        // even with private rows. The ordinary entry stamp rebuilds the
        // private pivots and RHS before testing the live chord defect.
        let wide_entry = circuit.reduced_newton
            && (self.private_count == 0 || circuit.reduced_preset.is_some());
        let mut entry = self.carry.take().filter(|&used| {
            chords
                && used < circuit.chord_depth
                && self.stage.k_bits == Some(k.to_bits())
                && !self.healthy_rank.is_empty()
                && self.nearby_predictor(guess, if wide_entry { 5e-3 } else { 1e-5 })
        });
        // After a fresh solve x still holds the factorization bias. A
        // memoryless bank at those exact bits has an unchanged live J,
        // even if the passive predictor or history moved. Boundary bits
        // alone cannot license a residual-only probe of a private block.
        let unchanged = entry.is_some()
            && !self.chord
            && circuit.reduced_newton
            && self.private_count == 0
            && circuit.tral.is_none()
            && circuit.pure_osdi_transient()
            && self
                .boundary
                .iter()
                .all(|&i| guess[i].to_bits() == self.x[i].to_bits());
        self.assemble(k, history).map_err(|_| ExpandAssemble)?;
        // The passive Schur seed has already reduced the current history.
        // Only a fixed, absolute boundary system can skip the live tangent.
        let linear_key = if corrections {
            None
        } else {
            factors::LinearKey::new(circuit, k, w.workers, &Backend::Sparse)
        };
        let reuse_linear = self.factored_current
            && self
                .linear_key
                .as_ref()
                .zip(linear_key.as_ref())
                .is_some_and(|(previous, key)| previous.matches(key));
        self.linear_key = None;
        if let Some(span) = &self.private_span {
            self.private_x.copy_from_slice(&guess[span.clone()]);
        } else {
            for ((&i, v), source) in self.correction_rows[self.boundary.len()..]
                .iter()
                .zip(&mut self.private_x)
                .zip(&mut self.private_history)
            {
                *v = guess[i];
                *source = history[i];
            }
        }
        self.sources(circuit, t);
        drop(assembly);

        // Corrections overwrite every boundary and private row of y. Only
        // the thermal trust check can read passive rows before expansion.
        self.y.resize(guess.len(), 0.);
        if self.full_newton.is_some() {
            for &i in &self.interior {
                self.x[i] = guess[i];
            }
        }
        for &i in &core.temperature_rows {
            self.x[i] = guess[i];
            self.y[i] = guess[i];
        }
        if let Some(span) = &self.boundary_span {
            if linear_lumped {
                self.xb.fill(0.);
            } else {
                self.xb.copy_from_slice(&guess[span.clone()]);
            }
            if !self.packed_only {
                self.x[span.clone()].copy_from_slice(&self.xb);
            }
        } else {
            for (&i, v) in self.boundary.iter().zip(&mut self.xb) {
                *v = if linear_lumped { 0. } else { guess[i] };
                if !self.packed_only {
                    self.x[i] = *v;
                }
            }
        }
        let reltol = core.tolerances[0];
        // A speculative frozen endpoint may legitimately fail KCL before
        // Newton convergence. Reserve the Lanczos audit for the live solve.
        let probing = chords
            && !ax_qr
            && circuit.reduced_newton
            && iteration_history.is_empty()
            && circuit.osdi_bypass_config().is_none()
            && !self.uses_lanczos();
        let mut frozen_norm = None;
        // Local to this stage and discarded before any live restamp.
        let mut certificate = FactorCertificate::Unavailable;
        // Ax normally starts with three chords, native Mx with two. Only
        // offer one more probe, keeping a single chord and the four-chord
        // ceiling intact. A restamp clears the contraction evidence below.
        let mut adaptive = probing
            && matches!(
                (circuit.reduced_preset, circuit.chord_depth),
                (Some(ReducedPreset::Ax), 2 | 3) | (Some(ReducedPreset::Mx { .. }), 2)
            );
        let mut strong = 0;
        let mut frozen_failed = false;
        let mut previous_small = false;
        let mut previous_norm = 0.;
        let mut previous_step = 0.;
        let mut depth = entry.unwrap_or(0);
        let mut smooth = chords;
        let mut progress = PivotProgress::default();
        let mut stalled = 0;
        let mut wakes = w.native.as_ref().map_or(0, |n| n.chord_wakes());
        for iter in 0..100 {
            let start = Instant::now();
            w.newton_scratch.limited_nr.total_nr_iterations += 1;
            if iter != 0 {
                stage.restore_iteration(w)?;
            }

            // A changed bias needs a live stamp for the chord defect anyway.
            let entry_probe = iter == 0
                && unchanged
                && probing
                && w.native.as_ref().is_some_and(|n| {
                    n.can_check_chord()
                        && n.changed_columns()
                            .is_none_or(|columns| !columns.is_empty())
                });
            let mut terminal = None;
            let mut probe_limits = (false, false);
            if entry_probe || frozen_norm.is_some() {
                if entry_probe {
                    self.scratch.probe_tolerances = None;
                }
                self.stamp_iteration(core, w, t, k, history, false)?;
                probe_limits = (w.limited, self.scratch.has_limit_correction());
                let norm = self.scaled_residual(circuit);
                let before = frozen_norm.take();
                if let Some(old) = before.filter(|&old| !norm.is_finite() || norm >= old) {
                    if let Some(native) = w.native.as_mut().filter(|n| n.has_dormancy()) {
                        // Retire only writers whose scaled row failed to contract.
                        // The packed RHS excludes private rows, checked separately.
                        let rows = &mut w.newton_scratch.wake_rows;
                        rows.clear();
                        rows.resize(guess.len(), false);
                        let mut start = 0;
                        for &(end, scale) in &self.residual_scales {
                            for i in start..end {
                                let v = self.rhs[i].abs() / scale;
                                rows[self.boundary[i]] = !v.is_finite() || v >= old;
                            }
                            start = end;
                        }
                        native.wake_dormant_rows(rows, Some((&self.scratch, old)));
                    }
                }
                let probe = self
                    .frozen_correction(circuit, w, norm, before, previous_step, wakes)
                    .filter(|_| !entry_probe || self.coupling_accurate(k, core.tolerances));
                if let Some((mut metrics, small, step)) = probe {
                    // Loose update tolerances alone do not predict KCL. Require
                    // a resolved residual or contraction toward one before
                    // paying for expansion and the unlimited endpoint SAMPLE.
                    let contracts = before.is_some_and(|old| norm * (norm / old) <= 1.);
                    let ax_gate = matches!(circuit.reduced_preset, Some(ReducedPreset::Ax))
                        && core.env.frozen_gate;
                    let promising = if reltol >= 2.5e-4 || ax_gate {
                        norm <= 1.
                            || contracts
                            || (step <= 2e-5 && before.is_some_and(|old| norm <= 0.01 * old))
                    } else {
                        self.private_count == 0 || step <= 2e-5 || contracts
                    };
                    if small
                        && !frozen_failed
                        && promising
                        && (entry_probe
                            || (self.coupling_accurate(k, core.tolerances)
                                && self.certified_factor(&mut certificate, k, core.gmin)))
                    {
                        metrics.assembly = start.elapsed();
                        let result = self.try_frozen_endpoint(circuit, w, t, k, stage);
                        if profiled {
                            let profile = w.reduced_profile.as_mut().unwrap();
                            profile.frozen_endpoint_attempts += 1;
                            profile.frozen_endpoint_failed +=
                                u64::from(!matches!(result, Ok(Some(_))));
                        }
                        if let Some(balance) = result? {
                            w.timing.chord_solves += 1;
                            let carry = (smooth && step <= 0.01).then_some(depth + 1);
                            return Ok(self.finish_stage(
                                circuit, w, iter + 1, metrics, balance, carry,
                            ));
                        }
                        // The restored bias needs a fresh correction. Do not
                        // offer this delta for terminal reuse or seed another
                        // chord from the replacement factor in this stage.
                        frozen_failed = true;
                        smooth = false;
                        entry = None;
                    } else if small {
                        terminal = Some((metrics, step));
                    } else {
                        depth += 1;
                        w.timing.chord_solves += 1;
                        #[cfg(test)]
                        {
                            w.chords.deepest = w.chords.deepest.max(depth);
                        }
                        if adaptive
                            && before.is_some_and(|r| norm <= 0.10 * r)
                            && previous_step > 0.
                            && step <= 0.25 * previous_step
                        {
                            strong += 1;
                        } else {
                            strong = 0;
                        }
                        previous_small = false;
                        previous_step = step;
                        smooth &= step <= 0.01;
                        let extra = depth == circuit.chord_depth
                            && strong >= 2
                            && matches!(certificate, FactorCertificate::Pending(_));
                        frozen_norm =
                            ((depth < circuit.chord_depth || extra) && norm > 0.).then_some(norm);
                        self.advance(1., false);
                        continue;
                    }
                } else {
                    adaptive = false;
                    smooth = false;
                    entry = None;
                }
                // A retry starts with the same limiter history as the probe.
                self.scratch
                    .restore_probe(w.native.as_ref().unwrap())
                    .map_err(|e| Nonconverged.or_fatal(e))?;
            }
            // A declined or uncertified endpoint needs the live tangent
            // for rank and physical roundoff.
            certificate = FactorCertificate::Unavailable;
            strong = 0;
            let refreshing = terminal.is_some();
            let probing = probing && !frozen_failed;
            self.scratch.probe_tolerances = (probing && !refreshing).then_some(core.tolerances);
            if reuse_linear {
                self.rhs.copy_from_slice(&self.base);
                w.limited = false;
            } else {
                self.stamp_iteration(core, w, t, k, history, true)?;
            }
            let elapsed = start.elapsed();
            // A declined frozen probe can be restamped at the same iterate.
            // Preserve its veto even if the replacement stamp is clean.
            let limited = probe_limits.0 || w.limited;
            let correction = probe_limits.1 || self.scratch.has_limit_correction();
            w.newton_scratch.limited_nr.record_limits(limited, correction);
            // VX restamps ordinary motion in place. A failed residual or
            // a TRAL wake revokes the chord on the first replacement stamp.
            let current = w.native.as_ref().map_or(0, |n| n.chord_wakes());
            let woke = current != wakes;
            adaptive &=
                !woke && !w.limited && !self.scratch.has_limit_correction() && !frozen_failed;
            let pivot_iter = progress.iteration(iter, woke);
            wakes = current;
            // A fully latent bank already replays its affine stamps. Probing
            // would only duplicate the final pass, with no native work saved.
            let residual_chords = probing
                && w.native.as_ref().is_some_and(|native| {
                    native
                        .changed_columns()
                        .is_none_or(|columns| !columns.is_empty())
                });
            let eligible = chords
                && !frozen_failed
                && !w.limited
                && (residual_chords || iter < 3)
                && !self.scratch.has_limit_correction()
                // The reduced pass owns its limiter flags. Native's full
                // stamp buffers can still describe a different stage.
                && w.native.as_ref().is_none_or(|n| {
                    if residual_chords && !woke && (iter != 0 || entry.is_none()) {
                        n.can_probe_reduced(&self.scratch)
                    } else {
                        n.can_check_chord()
                    }
                });
            if refreshing {
                // self.delta is still the strict boundary solution. The
                // fresh stamp replaced the private RHS, pivots and factors.
                // Recheck both convergence and contraction on the live stamp.
                if woke
                    || w.limited
                    || self.scratch.has_limit_correction()
                    // This strict probe already passed contraction. As for
                    // an unlumped probe, the refreshed tangent screens rank.
                    || !self.coupling_accurate(k, core.tolerances)
                {
                    terminal = None;
                } else if self.private_count != 0 {
                    // Unlike an ordinary chord, this strict correction
                    // already passed residual contraction. Test the live
                    // private correction, then certify the entire endpoint
                    // with the perturbed rank bound and unlimited KCL.
                    let private = self.expand_private(w.workers, true, reltol)?;
                    let (small, step) = self.apply_correction(true, reltol, private);
                    terminal = terminal
                        .filter(|_| small && step <= 0.6 * previous_step)
                        .map(|(metrics, _)| (metrics, step));
                }
                smooth &= terminal.is_some();
            }
            // Only ordinary chords need a norm to select the factor.
            // The solve borrows the RHS and private residuals unchanged.
            let norm = if terminal.is_none() && eligible && !residual_chords {
                self.rhs.iter().fold(0_f64, |m, v| m.max(v.abs()))
            } else {
                0.
            };
            // A moving device can still produce the same Jacobian. Require
            // the same k, every CSC slot unchanged, no builtin writers and
            // no failed-row wake before reusing the existing LU.
            let stationary = circuit.adapter_mode == zams_api::AdapterMode::Vx
                && self.packed_only
                && self.factored_current
                && self.exact_native_stamp
                && !woke
                && !self.healthy_rank.is_empty();
            self.chord = terminal.is_some()
                || (!refreshing
                    && eligible
                    && (!woke || circuit.adapter_mode != zams_api::AdapterMode::Vx)
                    && (stationary
                        || if iter == 0 {
                            entry.is_some()
                        } else {
                            !residual_chords
                                && depth < circuit.chord_depth
                                && norm < 0.01 * previous_norm
                        }));
            // A chord is speculative. If it does not contract, solve again
            // at this same stamp without advancing the device limiters.
            if !self.chord && !reuse_linear {
                self.update_factor(w, k, pivot_iter)?;
            }
            let mut candidate = None;
            let (mut metrics, small, step) = loop {
                if let Some((metrics, step)) = terminal {
                    break (metrics, true, step);
                }
                let policy = if corrections && candidate.is_none() {
                    RankPolicy::InteriorNewton
                } else {
                    RankPolicy::Strict
                };
                let result = self.solve_and_check(
                    w.workers,
                    policy,
                    candidate.take().as_ref(),
                    corrections,
                    core.tolerances,
                    self.chord.then_some(k),
                );
                if self.chord && result.is_err() {
                    self.update_factor(w, k, pivot_iter)?;
                    smooth = false;
                    continue;
                }
                let correction = result?;
                let largest = correction.step;
                if self.chord && largest > if iter == 0 { 1e-4 } else { previous_step * 0.5 } {
                    self.update_factor(w, k, pivot_iter)?;
                    smooth = false;
                    continue;
                }
                if !largest.is_finite() {
                    return Err(Nonconverged);
                }
                if correction.small && !w.limited && policy == RankPolicy::InteriorNewton {
                    // Only a strict retry needs the original bits to decide
                    // whether to repeat private back substitution.
                    self.rank_scratch.copy_from_slice(&self.delta);
                    candidate = Some(correction);
                    continue;
                }
                break (correction.metrics, correction.small, largest);
            };
            if metrics.reused_factor {
                w.timing.chord_solves += 1;
                depth += 1;
            } else {
                depth = 0;
            }
            metrics.assembly = elapsed;
            let consecutive_small = previous_small && small;
            previous_small = small;
            let done = !w.limited && (small || !corrections);
            let alpha = if done || self.packed_only {
                1.
            } else {
                circuit.newton_damping(&self.x, &self.y, w, false)
            };
            let clean = eligible && !w.limited && alpha == 1. && step <= 0.01;
            // A stationary LU is the live factor. Use the same contraction
            // witness and wake check as a freshly factored Newton step.
            let live_factor = !self.chord || stationary;
            // A terminal or damped correction cannot seed a residual
            // probe. Avoid scanning all private blocks in those cases.
            let norm = if residual_chords
                && eligible
                && !done
                && !w.limited
                && alpha == 1.
                && (live_factor || clean)
            {
                let scaled = self.scaled_residual(circuit);
                if live_factor && scaled.is_finite() && scaled > 0. {
                    frozen_norm = Some(scaled);
                }
                scaled
            } else {
                norm
            };
            smooth &= clean;
            previous_norm = if clean && !done { norm } else { 0. };
            if !self.dropped_caps.is_empty()
                && !done
                && !woke
                && !w.limited
                && previous_step > 0.
                && step >= 0.95 * previous_step
            {
                stalled += 1;
                if stalled == 3 {
                    return Err(Nonconverged);
                }
            } else {
                stalled = 0;
            }
            previous_step = step;
            self.advance(alpha, done);
            if !done {
                // TRAL predictions alone can seed probes, but newly active
                // writers still need a live tangent before terminal SAMPLE.
                if frozen_norm.is_some()
                    && live_factor
                    && w.native.as_ref().is_some_and(|n| n.can_check_chord())
                {
                    certificate = FactorCertificate::Pending(self.factor_generation(k, core.gmin));
                }
                continue;
            }

            if ax_qr && step != 0. {
                // A small correction can land exactly on a fold. The LU at
                // the previous bias and even zero endpoint KCL cannot rule
                // out a singular tangent there. advance() has already moved
                // the packed rows to the candidate, but it is still in y.
                stage.restore_iteration(w)?;
                std::mem::swap(&mut self.x, &mut self.y);
                self.stamp_iteration(core, w, t, k, history, true)?;
                std::mem::swap(&mut self.x, &mut self.y);
                if w.limited || self.scratch.has_limit_correction() {
                    return Err(Nonconverged);
                }
                self.update_factor(w, k, pivot_iter)?;
            }
            let rank = NewtonMisc::Rank.enter();
            // Always certify the live tangent, including any chord perturbation.
            if self.unresolved_rank(k, core.gmin) {
                if !self.chord {
                    return Err(Rank);
                }
                self.update_factor(w, k, pivot_iter)?;
                if self.unresolved_rank(k, core.gmin) {
                    return Err(Rank);
                }
            }

            drop(rank);
            let (balance, woke) = self.sample_endpoint(circuit, w, t, k, stage, false)?;
            let Some(balance) = balance else {
                adaptive = false;
                smooth = false;
                self.healthy_rank.clear();
                // Waking a device changes the next stamp. Only count small
                // corrections against the same set of affine models.
                if woke {
                    previous_small = false;
                } else if !corrections
                    || (consecutive_small && !metrics.reused_factor)
                    || iter == 99
                {
                    return Err(Balance);
                }
                if !self.packed_only {
                    std::mem::swap(&mut self.x, &mut self.y);
                }
                continue;
            };
            self.linear_key = linear_key;
            if reuse_linear {
                metrics.reused_factor = true;
                w.sparse.linear_hits += 1;
            }
            return Ok(self.finish_stage(
                circuit,
                w,
                iter + 1,
                metrics,
                balance,
                smooth.then_some(depth),
            ));
        }
        Err(Nonconverged)
    }
}

impl Circuit {
    // Check the unlimited physical equations at the expanded endpoint.
    // This also catches cancellation in the passive complement without
    // constructing a full Jacobian or trusting the reduced residual alone.
    fn reduced_balance(
        &self,
        w: &mut Workspace,
        t: f64,
        endpoint: ReducedEndpoint<'_>,
        history: &[f64],
        reduced: &ReducedNewton,
        k: f64,
    ) -> Result<(Option<VerifiedBalance>, bool)> {
        let _balance = crate::profiling::NewtonMisc::Balance.enter();
        let [reltol, abstol, _] = self.core.tolerances;
        let scratch = &mut w.newton_scratch;
        let native = w.native.as_ref();
        // Only a live chord stamped values after the LU buffer swap. A
        // residual-only probe still has the factor's Class B jr/jq and
        // must use that same factor for the remaining device columns.
        let (y, frozen, mut storage, ready) = match endpoint {
            ReducedEndpoint::Sample(y) => (y, false, None, false),
            ReducedEndpoint::Expanded { y, frozen, storage } => {
                (y, frozen, storage, reduced.fuse_charge)
            }
        };
        let stamp = if reduced.chord && !frozen {
            &reduced.values
        } else {
            &reduced.factored
        };
        // Write the rounded total directly into a candidate history slot.
        // Pinned accepted rows and the separate LTE prefix stay immutable.
        let mut rows = storage.as_ref().map(|_| scratch.totals.take(y.len()));
        let (q, total) = if let (Some(storage), Some(rows)) = (&mut storage, &mut rows) {
            scratch.charge.clear();
            (
                &mut Arc::get_mut(storage).unwrap()[..y.len()],
                Arc::get_mut(rows).unwrap(),
            )
        } else {
            scratch.charge.resize(y.len(), 0.);
            (scratch.charge.as_mut_slice(), &mut [][..])
        };
        // The unlimited transient flow sample also supplies the terminal
        // charges, accumulated after C_lin * y in device registration order.
        // Screen KCL while merging the unlimited native sample. With no
        // projections these are the final rows. Only inconclusive samples
        // need a second pass with row-specific floors and tangent roundoff.
        let can_screen =
            native.is_some() && self.core.groups.is_empty() && self.core.shorts.is_empty();
        // A coupled RC interior may need all expanded voltages before C*x.
        // With no built-in devices to add charge, let the KCL worker write
        // its slice of the dense prefix and consume it while still hot.
        let assemble_charge = !ready
            && can_screen
            && self.core.devices.is_empty()
            && (self.evolution.is_some()
                || (reduced.sparse_charge_rows.is_none()
                    && self.core.q.diagonal_charge.is_none()
                    && self.core.q.sparse_linear_rows.is_none()
                    && crate::linear::linear_workers(w.workers, y.len()) > 1));
        if !ready && !assemble_charge {
            reduced.linear_charge_into(self.transient_charge(), y, q, w.workers)?;
        }
        if can_screen {
            scratch
                .inconclusive
                .resize_with(y.len().div_ceil(64), Default::default);
            for word in &mut scratch.inconclusive {
                *word.get_mut() = 0;
            }
        }
        let screen = can_screen.then(|| BalanceScreen {
            history,
            linear_prefix: assemble_charge.then_some(reduced.linear_prefix),
            k,
            atol: abstol.min(THERMAL_F_ATOL).min(self.core.tolerances[2]),
            reltol,
            inconclusive: &scratch.inconclusive,
            injections: &mut scratch.injections,
        });
        let bound = self.physical_flow_into(
            t,
            y,
            DcTerms::CLEAN,
            true,
            native,
            Some(FlowRequest::Charge(
                q,
                screen.map(|check| (check, total)),
                w.workers,
            )),
            &mut scratch.flow,
        );
        let native = w.native.as_deref();
        let flow = &w.newton_scratch.flow;
        let builtin = storage.as_deref().unwrap_or(&w.newton_scratch.charge);
        let equation = |f: f64, scale: f64, charge: f64, h: f64, atol: f64| {
            // A large common DC charge must not mask a current imbalance.
            // Only allow the rounding error of the history subtraction.
            let stored = k * charge;
            let dynamic = stored - h;
            let residual = f + dynamic;
            let scale = scale + dynamic.abs();
            let roundoff = 8. * f64::EPSILON * stored.abs().max(h.abs());
            let tolerance = atol + reltol * scale + roundoff;
            (
                scale.is_finite() & residual.is_finite(),
                residual.abs(),
                tolerance,
            )
        };
        let failed = |i: usize, w: &Workspace| {
            let (finite, residual, tolerance) = equation(
                flow.r[i],
                flow.scale[i],
                builtin[i] + native.map_or(0., |n| n.q[i]),
                history[i],
                self.transient_residual_atol(i),
            );
            if !finite {
                return true;
            }
            if residual <= tolerance {
                return false;
            }
            !self
                .balance_roundoff(w, i, y, Some((reduced, k, stamp)))
                .is_some_and(|floor| residual <= tolerance + floor)
        };
        let balanced = if can_screen {
            !BalanceScreen::rows(&w.newton_scratch.inconclusive).any(|i| failed(i, w))
        } else if let Some(layout) = &self.evolution {
            layout.active_rows.iter().all(|&i| !failed(i, w))
        } else if native.is_none() && crate::linear::linear_workers(w.workers, y.len()) == 1 {
            // Test independent built-in rows together, with the same lower
            // absolute floor as the native screen. Only inconclusive groups
            // need the row-specific thermal and tangent roundoff checks.
            const WIDTH: usize = 4;
            let (current, tail) = flow.r.as_chunks::<WIDTH>();
            let (scale, _) = flow.scale.as_chunks::<WIDTH>();
            let (charge, _) = builtin.as_chunks::<WIDTH>();
            let (source, _) = history.as_chunks::<WIDTH>();
            let atol = abstol.min(THERMAL_F_ATOL);
            current.iter().enumerate().all(|(j, f)| {
                let (s, q, h) = (&scale[j], &charge[j], &source[j]);
                let mut pass = true;
                for i in 0..WIDTH {
                    let (finite, residual, tol) = equation(f[i], s[i], q[i] + 0., h[i], atol);
                    pass &= finite & (residual <= tol);
                }
                pass || (j * WIDTH..(j + 1) * WIDTH).all(|i| !failed(i, w))
            }) && (y.len() - tail.len()..y.len()).all(|i| !failed(i, w))
        } else {
            all_rows(y.len(), w.workers, |i| !failed(i, w))?
        };
        if !balanced {
            let woke = if native.is_some_and(|n| n.has_latent() || n.has_dormancy()) {
                // A failed absolute sample can wake more than one device.
                // Retain the row mask for the next retry on this workspace.
                let mut rows = std::mem::take(&mut w.newton_scratch.wake_rows);
                rows.clear();
                if can_screen {
                    rows.resize(y.len(), false);
                    for i in BalanceScreen::rows(&w.newton_scratch.inconclusive) {
                        rows[i] = failed(i, w);
                    }
                } else {
                    rows.extend((0..y.len()).map(|i| failed(i, w)));
                }
                let woke = wake_failed_rows(w.native.as_mut().unwrap(), &rows);
                w.newton_scratch.wake_rows = rows;
                woke
            } else {
                false
            };
            if let Some(storage) = storage {
                w.newton_scratch.storage.recycle(storage);
            }
            if let Some(rows) = rows {
                w.newton_scratch.totals.recycle(rows);
            }
            return Ok((None, woke));
        }
        let generation = native
            .filter(|n| self.can_check_stage(n) && !w.limited && !n.limited)
            .and_then(|n| n.generation);
        let mut balance = w.newton_scratch.take_balance(t, bound, generation);
        if let (Some(storage), Some(rows)) = (storage, rows) {
            if generation.is_some() {
                balance.total_charge = Some(MergedCharge { rows, storage });
            } else {
                // SAMPLE did not publish a replayable native generation.
                balance.builtin_charge.resize(y.len(), 0.);
                balance.builtin_charge.copy_from_slice(&storage[..y.len()]);
                w.newton_scratch.storage.recycle(storage);
                w.newton_scratch.totals.recycle(rows);
            }
        }
        Ok((Some(balance), false))
    }

    fn reduced_stage(
        &self,
        t: f64,
        guess: &[f64],
        k: f64,
        history: &[f64],
    ) -> Result<Option<(Vec<f64>, StageReport)>> {
        if guess.len() != self.core.init.len()
            || history.len() != guess.len()
            || !k.is_finite()
            || k <= 0.
        {
            return Ok(None);
        }
        let mut w = self.workspace.lock().unwrap();
        if !w.prepare_reduced(self) {
            return Ok(None);
        }
        let _spin = crate::linear::wide_spin_scope(true);
        let mut reduced = w.reduced.take().unwrap();
        // Successive stages can share the accepted image. Record changes
        // from the previous stage before the next limited stamp.
        let mut entry = w.reduced_entry_image.take();
        enum ExactRetry {
            Cold,
            DisableModal,
        }
        let mut retry = None;
        loop {
            let before = crate::profiling::Stage::Assembly
                .enter()
                .map(|_| reduced.phases());
            if before.is_some() {
                let profile = w.reduced_profile.get_or_insert_with(Default::default);
                if retry.is_none() {
                    let count = reduced.boundary_couplings;
                    profile.ax_lumped_caps = Some((count, count - reduced.dropped_caps.len()));
                }
            }
            // Keep the stage rollback separate from the per-probe limiter
            // history held by ReducedScratch.
            let mut iteration_history = Vec::new();
            let mut rollback = None;
            let mut sparse_history = false;
            let Workspace {
                native,
                limiter_rollback,
                ..
            } = &mut *w;
            if let Some(native) = native {
                // A replay workspace can mutate a shared arena independently
                // of this workspace's last recorded SAMPLE generation.
                let restored = std::mem::take(native.restored.get_mut());
                let exclusive = Arc::strong_count(&native.pool) == 1;
                let pool = native.pool.clone();
                native.set_fast_residual(self.reduced_newton);
                let mut arenas = pool.lock().unwrap();
                iteration_history = arenas.iteration_history();
                if exclusive && iteration_history.is_empty() {
                    if let Some(e) = entry.take() {
                        sparse_history = self.core.replayable_limiters
                            && !self.core.osdi05
                            && e.image.len() == arenas.devices.len();
                        if sparse_history {
                            if restored {
                                limiter_rollback.dirty.reset_len(e.image.len());
                            } else {
                                limiter_rollback.capture(&e.image, &mut arenas)?;
                            }
                            rollback = Some(e);
                        } else if e.current(native, &arenas) {
                            rollback = Some(e);
                        }
                    }
                }
                if rollback.is_none() {
                    native.save_chord_history(&mut arenas)?;
                }
            }
            w.stage_tangent = None;
            w.invalidate_probes();
            // Count each attempt, including chord re-solves and failed retries.
            let before_refactors = w.lu_calls.1;
            let result = reduced.solve(
                self,
                &mut w,
                t,
                guess,
                k,
                ReducedHistory {
                    rhs: history,
                    iteration: &iteration_history,
                },
            );
            w.newton_scratch.limited_nr.total_refactors += w.lu_calls.1 - before_refactors;
            if let Some(before) = before {
                let p = w.reduced_profile.as_mut().unwrap();
                p.record_phases(before, reduced.phases());
                p.pending = true;
                p.active |= result.is_ok();
            }
            match result {
                Ok(stage) => {
                    w.reduced_failures = 0;
                    w.reduced_recovery.exact_retry_succeeded += u64::from(retry.is_some());
                    // A rejected history or boundary lump is stage-local.
                    // Keep the exact plan after a failed port audit.
                    if matches!(retry, Some(ExactRetry::Cold)) {
                        reduced.lu.flush_updates(&mut w.sparse.lu_updates);
                    } else {
                        w.reduced = Some(reduced);
                        if sparse_history {
                            w.reduced_entry_image = rollback;
                        }
                    }
                    return Ok(Some(stage));
                }
                Err(cause) => {
                    // Neither the retry nor the next stage keeps this LU.
                    reduced.lu.flush_updates(&mut w.sparse.lu_updates);
                    // A failed update may have left partial factors or an
                    // unpacked stamp. Only successful stages publish the plan.
                    if w.native.is_some() {
                        // Roll back device bytes and revoke every candidate made
                        // by the rejected stage. Retry from the accepted image
                        // with all devices active, including any already woken.
                        let trial = w.reduced_trial.clone();
                        w.chord_anchors = None;
                        let Workspace {
                            native,
                            limiter_rollback,
                            ..
                        } = &mut *w;
                        let native = native.as_mut().unwrap();
                        native.discard_trial();
                        {
                            let mut arenas = native.pool.lock().unwrap();
                            // Limiter history alone preserves Berkeley tangents.
                            // Neither retry may reuse the failed stage's stamp.
                            arenas.reset_bypass();
                            match &rollback {
                                Some(entry) if sparse_history => {
                                    limiter_rollback.restore(&entry.image, &mut arenas)?
                                }
                                Some(entry) => arenas.restore(&entry.image)?,
                                None => native.restore_chord_history(&mut arenas)?,
                            }
                        }
                        if let Some((image, end)) = trial {
                            native.begin_trial(self.tral.unwrap(), image.as_ref(), end, true);
                        }
                    }
                    if let ReducedFailure::Fatal(e) = cause {
                        return Err(e);
                    }
                    if before.is_some() {
                        let counts = &mut w.reduced_profile.as_mut().unwrap().fallbacks;
                        match cause {
                            ReducedFailure::Rank => counts.rank += 1,
                            ReducedFailure::Nonconverged => counts.nonconverged += 1,
                            ReducedFailure::Balance => counts.balance += 1,
                            ReducedFailure::PrivateExpand => counts.private_expand += 1,
                            ReducedFailure::ExpandAssemble => counts.expand_assemble += 1,
                            ReducedFailure::Fatal(_) => unreachable!(),
                        }
                    }
                    w.timing.condense_fallbacks += 1;
                    let latch = ReducedLatch {
                        cause: cause.name(),
                        k,
                        eta: matches!(cause, ReducedFailure::ExpandAssemble)
                            .then(|| reduced.assembler.as_ref()?.rejected_solve())
                            .flatten(),
                    };
                    // Retry the original stage once with all boundary stamps.
                    // Discard every symbolic slot, chord and rank memo together.
                    let projected = reduced
                        .assembler
                        .as_ref()
                        .and_then(|a| a.modal.as_deref())
                        .is_some_and(ModalPassiveBlock::active);
                    // The diagnostic projection uses physical histories.
                    // A failed port audit vetoes the projection for this
                    // partition. A bad history only vetoes this stage. In
                    // either case never pay for Lanczos setup again.
                    let lanczos = reduced.assembler.as_mut().and_then(|a| a.lanczos.take());
                    let disable = projected
                        || (lanczos.is_some() && matches!(cause, ReducedFailure::Balance));
                    let projected = projected || lanczos.is_some();
                    if let Some(block) = lanczos {
                        w.lanczos_setup = if disable {
                            if matches!(self.reduced_preset, Some(ReducedPreset::Mx { .. })) {
                                w.mx_lanczos_disabled = true;
                            }
                            LanczosSetup::Declined
                        } else {
                            LanczosSetup::Reuse(block)
                        };
                    }
                    if !reduced.dropped_caps.is_empty()
                        || projected
                        || (self.evolution.is_some() && retry.is_none())
                    {
                        if let Ok(exact) =
                            ReducedNewton::build_tangent(self, w.workers, &w.matrix, false)
                        {
                            reduced = Box::new(exact);
                            retry = Some(if disable {
                                ExactRetry::DisableModal
                            } else {
                                ExactRetry::Cold
                            });
                            continue;
                        }
                    }
                    if self.evolution.is_some() {
                        // The caller can retry with a shorter step. A full
                        // physical Newton solve cannot consume modal history.
                        return Err(error("modal transient stage failed verification"));
                    }
                    // The next stage would rebuild the plan from scratch. Stop
                    // paying for that once a second stage in a row has failed.
                    w.record_reduced_failure();
                    if w.reduced_failures == REDUCED_FAILURE_LIMIT {
                        w.reduced_recovery.first_latch.get_or_insert(latch);
                    }
                    return Ok(None);
                }
            }
        }
    }

    pub(crate) fn take_reduced_timings(&self) -> crate::profiling::StageTimings {
        self.workspace
            .lock()
            .unwrap()
            .reduced_profile
            .take()
            .map(|profile| profile.timings)
            .unwrap_or_default()
    }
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
// Each linear current contributes to at most two rows. Group those
// contributions once in card order, including both pins of a tied branch.
// The KCL workers then stream their own rows without indirect branch
// lookups, cross-chunk pin tests or writes to a neighbouring worker.
#[derive(Clone, Debug)]
struct FlowRows {
    offsets: Vec<usize>,
    terms: Vec<(Node, Node, f64)>,
}

impl FlowRows {
    fn new(core: &Core) -> Self {
        Self::bind(core.init.len(), &core.linear_branches)
    }

    fn bind(dim: usize, branches: &[(Node, Node, Node, Node, f64)]) -> Self {
        let mut offsets = vec![0; dim + 1];
        for &(p, n, ..) in branches {
            for pin in [p, n] {
                if pin != GROUND {
                    offsets[pin.0 + 1] += 1;
                }
            }
        }
        for i in 1..offsets.len() {
            offsets[i] += offsets[i - 1];
        }
        let mut terms = vec![(GROUND, GROUND, 0.); offsets[dim]];
        // Fill backwards so the end offsets become the row starts.
        for &(p, n, c, d, g) in branches.iter().rev() {
            for (pin, gain) in [(n, -g), (p, g)] {
                if pin != GROUND {
                    let end = &mut offsets[pin.0 + 1];
                    *end -= 1;
                    terms[*end] = (c, d, gain);
                }
            }
        }
        offsets.rotate_left(1);
        offsets[dim] = terms.len();
        Self { offsets, terms }
    }

    fn initialize(&self, start: usize, x: &[f64], r: &mut [f64], scale: &mut [f64]) {
        if self.offsets[start] == self.offsets[start + r.len()] {
            r.fill(0.);
            scale.fill(0.);
            return;
        }
        for ((f, s), pair) in r
            .iter_mut()
            .zip(scale)
            .zip(self.offsets[start..].windows(2))
        {
            let mut current = 0.;
            let mut magnitude = 0.;
            let mut add = |&(c, d, g): &(Node, Node, f64)| {
                let v = g * (voltage(x, c) - voltage(x, d));
                current += v;
                magnitude += v.abs();
            };
            // Taps and junctions in extracted nets usually have one to
            // three pins. Preserve the initial +0 and the card order.
            match &self.terms[pair[0]..pair[1]] {
                [a] => add(a),
                [a, b] => {
                    add(a);
                    add(b);
                }
                [a, b, c] => {
                    add(a);
                    add(b);
                    add(c);
                }
                terms => terms.iter().for_each(add),
            }
            *f = current;
            *s = magnitude;
        }
    }
}

struct BalanceScreen<'a> {
    reltol: f64,
    history: &'a [f64],
    linear_prefix: Option<usize>,
    k: f64,
    atol: f64,
    inconclusive: &'a [std::sync::atomic::AtomicU64],
    injections: &'a mut Vec<Vec<(usize, f64)>>,
}

impl BalanceScreen<'_> {
    // Merge contiguous native rows in independent lanes. Each worker
    // owns complete mask words except at the very end of the matrix.
    // Keep the addition and subtraction order of the scalar KCL check.
    fn merge<const N: usize>(
        &self,
        start: usize,
        native: &Native,
        r: &mut [f64],
        scale: &mut [f64],
        q: &[f64],
        total: &mut [f64],
    ) {
        let end = start + r.len();
        let current = native.f[start..end].as_chunks::<N>().0;
        let magnitude = native.current_scale[start..end].as_chunks::<N>().0;
        let extra = native.q[start..end].as_chunks::<N>().0;
        let history = self.history[start..end].as_chunks::<N>().0;
        let scale = scale.as_chunks_mut::<N>().0;
        let q = q.as_chunks::<N>().0;
        let total = total.as_chunks_mut::<N>().0;
        for (j, f) in r.as_chunks_mut::<N>().0.iter_mut().enumerate() {
            let s = &mut scale[j];
            let h = &history[j];
            let mut charge = [0.; N];
            let mut failed = 0u64;
            for i in 0..N {
                f[i] += current[j][i];
                s[i] += magnitude[j][i];
                charge[i] = q[j][i] + extra[j][i];
                let stored = self.k * charge[i];
                let dynamic = stored - h[i];
                let scale = s[i] + dynamic.abs();
                let residual = f[i] + dynamic;
                let roundoff = 8. * f64::EPSILON * stored.abs().max(h[i].abs());
                let ok = scale.is_finite()
                    & residual.is_finite()
                    & (residual.abs() <= self.atol + self.reltol * scale + roundoff);
                failed |= u64::from(!ok) << i;
            }
            if !total.is_empty() {
                total[j] = charge;
            }
            if failed != 0 {
                let row = start + j * N;
                self.inconclusive[row / 64]
                    .fetch_or(failed << (row % 64), std::sync::atomic::Ordering::Relaxed);
            }
        }
    }

    fn rows(mask: &[std::sync::atomic::AtomicU64]) -> impl Iterator<Item = usize> + '_ {
        mask.iter().enumerate().flat_map(|(block, word)| {
            let mut bits = word.load(std::sync::atomic::Ordering::Relaxed);
            std::iter::from_fn(move || {
                if bits == 0 {
                    return None;
                }
                let row = block * 64 + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                Some(row)
            })
        })
    }
}

enum FlowRequest<'a> {
    // Only the supply rows without device stamps will be consumed.
    Rails,
    Charge(
        &'a mut [f64],
        Option<(BalanceScreen<'a>, &'a mut [f64])>,
        usize,
    ),
    Defect(&'a [bool], &'a mut [f64]),
    Prepared(&'a [PreparedDevice], &'a mut [f64], usize),
    QpAc(&'a [f64], &'a mut [f64]),
    Floating(&'a Projection, &'a [f64], &'a mut Vec<f64>),
    Jump(&'a [f64]),
}

/// Transient Newton work, including retries, excluding the initial DC solve.
/// A residual probe and its replacement stamp belong to one iteration.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LimitedNrTelemetry {
    /// Attempted Newton iterations, including failed trials and rollbacks.
    pub total_nr_iterations: u64,
    /// Iterations in which the device stamp signaled voltage limiting.
    pub limited_nr_iterations: u64,
    /// Iterations with nonzero current or charge limiter corrections.
    pub limit_correction_iterations: u64,
    /// Fixed-pivot LU updates on stamps with limiting or a nonzero correction.
    /// Includes updates that would have been needed even without limiting.
    pub limited_stamp_refactors: u64,
    /// Same fixed-pivot convention as the second count in [Circuit::sparse_calls].
    pub total_refactors: u64,
    /// Cost of the active sparse factor, absent for dense solves.
    pub symbolic_r_hat: Option<f64>,
}

impl LimitedNrTelemetry {
    fn record_limits(&mut self, limited: bool, correction: bool) {
        self.limited_nr_iterations += u64::from(limited);
        self.limit_correction_iterations += u64::from(correction);
    }

    // Attribute only the updates made on this stamp. The whole Newton
    // attempt contributes to total_refactors, including any other solves.
    fn record_stamp_refactors(&mut self, updates: u64, limited: bool, correction: bool) {
        if limited || correction {
            self.limited_stamp_refactors += updates;
        }
    }
}

// Lazily sized, private to a Newton workspace. The accepted continuation
// seed stays live until its replacement has passed all convergence checks.
#[derive(Default, Debug)]
struct NewtonScratch {
    clamped: Vec<bool>,
    limited_nr: LimitedNrTelemetry,
    dc_dense: DenseScratch,
    inconclusive: Vec<std::sync::atomic::AtomicU64>,
    wake_rows: Vec<bool>,
    // Nonlinear and source injections between linear branches and the
    // native sample, in card order within each disjoint range of rows.
    injections: Vec<Vec<(usize, f64)>>,
    storage: crate::integrate::HistoryRing<4>,
    totals: crate::integrate::HistoryRing<4>,
    stiff_islands: dc::StiffIslands,
    // Keep the first reduced-mode sparse DC stamp for continuation tests.
    #[cfg(test)]
    dc_csc: Vec<f64>,
    #[cfg(test)]
    dc_trace: Option<Vec<Vec<u64>>>,
    #[cfg(test)]
    force_dc_pivoting: bool,
    // Accepted seed or pre-chord state, current iterate and next correction.
    iterates: [Vec<f64>; 3],
    // Native DC line search retains F(x), transient checks retain projected
    // KCL and jump checks retain row tolerances.
    native_rows: Vec<f64>,
    flow: FlowScratch,
    charge: Vec<f64>,
    // Adaptive BE can hold the endpoint while solving the half step.
    spare_balance: [Vec<f64>; 2],
    spare_probe: Option<Box<ProbeEndpoint>>,
}

impl NewtonScratch {
    fn new(core: &Core) -> Self {
        // Serial samples need their own unlimited stamp while the parallel
        // Newton stamps and their limiting flags are still live.
        let m = core
            .devices
            .iter()
            .map(|d| d.0.nodes().len())
            .max()
            .unwrap_or(0);
        Self {
            clamped: if core.implicit_rows.is_empty() {
                Vec::new()
            } else {
                vec![false; core.q.lin.dim()]
            },
            flow: FlowScratch {
                local: Vec::with_capacity(m),
                out: LocalStamp::with_capacity(m),
                ..Default::default()
            },
            ..Default::default()
        }
    }

    // The total and linear charge rings have different signed zeros.
    // Drop old slots when a new set of physical rows becomes padding.
    fn reset_charge_rings(&mut self) {
        self.storage = Default::default();
        self.totals = Default::default();
    }

    fn take_balance(
        &mut self,
        time: f64,
        bound_step: f64,
        generation: Option<u64>,
    ) -> VerifiedBalance {
        let [charge, flow] = std::mem::take(&mut self.spare_balance);
        VerifiedBalance {
            time,
            total_charge: None,
            builtin_charge: std::mem::replace(&mut self.charge, charge),
            flow: std::mem::replace(&mut self.flow.r, flow),
            bound_step,
            generation,
            refreshed_generation: None,
            probe: None,
        }
    }

    fn recycle_balance(&mut self, b: VerifiedBalance) {
        if let Some(total) = b.total_charge {
            self.totals.recycle(total.rows);
            self.storage.recycle(total.storage);
        }
        if let Some(mut probe) = b.probe {
            probe.image = None;
            self.spare_probe = Some(probe);
        }
        self.spare_balance = [
            std::mem::replace(&mut self.charge, b.builtin_charge),
            std::mem::replace(&mut self.flow.r, b.flow),
        ];
    }

    fn take_iterate(&mut self) -> Vec<f64> {
        let buffer = std::mem::take(&mut self.iterates[0]);
        self.iterates.rotate_left(1);
        buffer
    }

    fn recycle(&mut self, old: Vec<f64>) {
        self.iterates.rotate_right(1);
        self.iterates[0] = old;
    }
}

#[derive(Debug, Default)]
pub(crate) struct FlowScratch {
    pub(crate) r: Vec<f64>,
    scale: Vec<f64>,
    storage_error: Option<crate::api::AmsError>,
    tails: InjectionTails,
    local: Vec<f64>,
    out: LocalStamp,
}

impl FlowScratch {
    fn sample(&mut self, dev: &dyn DeviceEval, t: f64, x: &[f64]) -> &LocalStamp {
        evaluate(dev, t, x, EvalMode::SAMPLE, &mut self.local, &mut self.out);
        &self.out
    }
}

// Each job owns every addition to its rows, including the compensation
// buffer when floating groups are present. No partial sums cross jobs.
fn flow_chunks(
    r: &mut [f64],
    scale: &mut [f64],
    tails: &mut InjectionTails,
    workers: usize,
    grain: usize,
    (builtin, total): (&mut [f64], &mut [f64]),
    visit: impl Fn(usize, &mut [f64], &mut [f64], &mut [f64], &mut [f64], &mut [f64]) + Sync,
) {
    use crate::linear::{parallel_jobs, workers_for};
    let lanes = workers_for(workers, r.len(), grain);
    if lanes == 1 {
        visit(0, r, scale, &mut tails.0, builtin, total);
        return;
    }
    let mut low = tails.0.chunks_mut(grain);
    let mut charges = builtin.chunks_mut(grain);
    let mut totals = total.chunks_mut(grain);
    let jobs = r
        .chunks_mut(grain)
        .zip(scale.chunks_mut(grain))
        .enumerate()
        .map(|(chunk, (r, scale))| {
            (
                chunk * grain,
                r,
                scale,
                low.next().unwrap_or_default(),
                charges.next().unwrap_or_default(),
                totals.next().unwrap_or_default(),
            )
        });
    parallel_jobs(jobs, lanes, |(start, r, scale, low, q, total)| {
        visit(start, r, scale, low, q, total);
        Ok(())
    })
    .expect("infallible physical flow accumulation");
}

// Accumulate external currents per node before reducing a floating group.
// Keep the workspace empty for circuits without summed KCL rows.
#[derive(Debug, Default)]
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
        Self::add_row(rhs, &mut self.0, node.0, value);
    }

    fn add_row(rhs: &mut [f64], tails: &mut [f64], i: usize, value: f64) {
        let sum = &mut rhs[i];
        if tails.is_empty() {
            *sum += value;
        } else {
            let (next, low) = crate::linear::two_sum(*sum, value);
            *sum = next;
            tails[i] += low;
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
    fn project<'a>(&mut self, rhs: &mut [f64], groups: impl IntoIterator<Item = &'a Vec<usize>>) {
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
// transient equations retain G + kC except for dependent winding fluxes.
#[derive(Debug)]
struct Projection {
    matrix: Matrix,
    base: Vec<f64>,
    moves: Vec<(usize, usize)>,
    turns: Vec<(usize, f64)>,
    differential: Vec<usize>,
    summed: Vec<bool>,
    // Algebraic terminal KCL added to the floating rows.
    terminals: Vec<(usize, usize)>,
    clamped_winding: bool,
    // Primary and secondary KVL rows and the signed turns ratio.
    perfect_couplings: Vec<(usize, usize, f64)>,
}
impl Projection {
    fn new(g: &Matrix, core: &Core, transient: bool) -> Self {
        let n = g.dim();
        let mut dest: Vec<_> = (0..n)
            .map(|i| core.q.pat.row(i).is_empty().then_some(i))
            .collect();
        let mut summed = vec![false; n];
        for group in core.projection_groups(transient) {
            summed[group[0]] = true;
            for &i in group {
                dest[i] = Some(group[0]);
            }
        }
        let mut differential = vec![];
        let mut rows = vec![];
        let mut terminals = Vec::new();
        let mut internal = BTreeMap::new();
        if !core.groups.is_empty() && core.shorts.is_empty() {
            // A charged junction already belongs to the floating group.
            // Add a charge-free private RS node just once, keeping its own
            // KCL to determine the small junction current in either case.
            for diode in &core.diodes {
                let Some(rs) = diode.series_resistor else {
                    continue;
                };
                let p = core.resistors[rs].0;
                let n = diode.n;
                if p == GROUND || n == GROUND {
                    continue;
                }
                if let Some(d) = dest[p.0].filter(|&d| summed[d] && dest[n.0] == Some(d)) {
                    if core.q.pat.row_is_empty(diode.p.0) {
                        terminals.push((diode.p.0, d));
                    }
                    internal.insert(diode.p.0, d);
                }
            }
        }
        // Include the other end of a floating source when it stores no
        // charge. Its own KCL stays in the system. Cancelling the source
        // current here exposes the return before numerical elimination.
        if transient && core.shorts.is_empty() {
            for law in core.kvl.iter().filter(|law| law.is_voltage_source) {
                let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
                if p == GROUND || n == GROUND {
                    continue;
                }
                for (plate, pin) in [(p.0, n.0), (n.0, p.0)] {
                    if let Some(d) =
                        dest[plate].filter(|&d| summed[d] && core.q.pat.row_is_empty(pin))
                    {
                        terminals.push((pin, d));
                    }
                }
            }
            terminals.sort_unstable();
            terminals.dedup();
        }
        // A winding crossing a clamped group can determine its common
        // voltage only through the winding rate. An unrelated inductor
        // elsewhere in the circuit needs no change of jump equations.
        let clamped_winding = !transient && !internal.is_empty() && {
            let groups: std::collections::BTreeSet<_> = internal.values().copied().collect();
            let group = |pin: Node| dest.get(pin.0).copied().flatten();
            core.inductors.iter().any(|&(p, n, ..)| {
                let (a, b) = (group(p), group(n));
                a != b && [a, b].into_iter().flatten().any(|d| groups.contains(&d))
            })
        };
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
            }
        }
        rows.extend_from_slice(&terminals);
        // At |K| = 1, phi_s = n phi_p. Subtract n times the primary
        // KVL before scaling by 1/h. This leaves Vs - n Vp = 0 without
        // exposing a pivot of order h²/(LC) to numerical cancellation.
        let mut turns = Vec::new();
        if transient && !core.ideal_turns.is_empty() {
            differential.retain(|&i| !core.ideal_turns.contains_key(&Node(i)));
        }
        let pattern = if !transient && core.groups.is_empty() {
            // Without floating components each jump row comes entirely
            // from either the charge pattern or the static equations.
            Matrix::frozen_pattern(n, |i| {
                let q = core.q.pat.row(i);
                if q.is_empty() {
                    g.row(i)
                } else {
                    q
                }
            })
        } else {
            let mut pattern = Matrix::new(n);
            for &i in &differential {
                for &(j, _) in core.q.pat.row(i) {
                    pattern.add(i, j, 1.);
                }
            }
            for &(i, d) in &rows {
                for &(j, _) in g.row(i) {
                    pattern.add(d, j, 1.);
                }
            }
            if transient {
                for (&Node(s), &(Node(p), ratio)) in &core.ideal_turns {
                    for &(j, g) in core.g.row(p) {
                        pattern.add(s, j, 1.);
                        turns.push((s, j, -ratio * g));
                    }
                }
            }
            pattern.freeze();
            pattern
        };
        let turns = turns
            .into_iter()
            .map(|(i, j, v)| (pattern.slot(i, j), v))
            .collect();
        let mut base = vec![0.; pattern.nnz()];
        for &i in &differential {
            for &(j, q) in core.q.lin.row(i) {
                base[pattern.slot(i, j)] = q;
            }
        }
        let mut moves = Vec::with_capacity(rows.iter().map(|&(i, _)| g.row(i).len()).sum());
        for (i, d) in rows {
            for src in g.row_slots(i) {
                let j = g.column_at(src);
                // Every current controlled by this private voltage stays
                // inside the group. Summing rounded RS and junction
                // conductances can otherwise invent a path out of the
                // inductive cut and remove its winding-rate constraint.
                if !summed[d] || internal.get(&j) != Some(&d) {
                    moves.push((pattern.slot(d, j), src));
                }
            }
        }
        let mut perfect_couplings = Vec::new();
        if !transient {
            for (_, device) in core.sens_devices.ordinary() {
                if let &sens::Device::Mutual {
                    branches: (primary, secondary),
                    inductances: (lp, ls),
                    k,
                } = device
                {
                    if k.abs() == 1. {
                        perfect_couplings.push((primary.0, secondary.0, k * ls.sqrt() / lp.sqrt()));
                    }
                }
            }
        }
        Self {
            matrix: pattern,
            base,
            moves,
            turns,
            differential,
            summed,
            terminals,
            clamped_winding,
            perfect_couplings,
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
        for &(slot, value) in &self.turns {
            target[slot].1 += value;
        }
    }
    fn project_kcl<'a>(
        &self,
        groups: impl IntoIterator<Item = &'a Vec<usize>>,
        rhs: &mut [f64],
        tails: &mut InjectionTails,
    ) {
        // Fold external injections before rounding either KCL.
        for &(pin, d) in &self.terminals {
            let value = rhs[pin];
            let tail = tails.0[pin];
            tails.add(rhs, Node(d), value);
            tails.add(rhs, Node(d), tail);
        }
        tails.project(rhs, groups);
    }
    // The turns constraint has no history. Subtracting two rounded,
    // scaled flux histories would inject a false voltage at small steps.
    fn winding_rhs(&self, core: &Core, rhs: &mut [f64], delta: Option<&[f64]>) {
        for &Node(s) in core.ideal_turns.keys() {
            rhs[s] = delta.map_or(0., |x| -self.matrix.boundary_product(s, x));
        }
    }
}
#[derive(Debug)]
struct PreparedDevice {
    flags: crate::EvalFlags,
    local: Vec<f64>,
    out: LocalStamp,
    jf: Vec<Option<usize>>,
    // Reactive rows are already mapped to their supernode representatives.
    rows: Vec<Node>,
    floating_rows: Option<Box<[Node]>>,
    jq: Vec<Option<usize>>,
    jump_jq: Vec<Option<usize>>,
    jump_rows: Box<[Node]>,
}
impl PreparedDevice {
    fn evaluate(&mut self, dev: &dyn DeviceEval, t: f64, x: &[f64], mode: EvalMode) {
        dev.clear_stamp(&mut self.out);
        self.flags = evaluate_cleared(dev, t, x, mode, &mut self.local, &mut self.out);
    }

    fn new(
        dev: &dyn DeviceEval,
        core: &Core,
        a: &Matrix,
        proj: &Projection,
        floating: Option<&Projection>,
    ) -> Self {
        let nodes = dev.nodes();
        let rows: Vec<_> = nodes.iter().map(|&n| core.representative(n)).collect();
        // A jump sums every floating group. A transient can sum just the
        // linear plates and still need both rows of a switched junction.
        let projected_rows = |p: &Projection| -> Box<[Node]> {
            rows.iter()
                .map(|&n| {
                    if n != GROUND && p.differential.binary_search(&n.0).is_ok() {
                        n
                    } else {
                        GROUND
                    }
                })
                .collect()
        };
        let jump_rows = projected_rows(proj);
        let floating_rows = floating.map(projected_rows);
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
        // Keep the unmasked rows for pole-zero analysis.
        let jq = slots(
            floating_rows.as_deref().unwrap_or(&rows),
            floating.map_or(a, |p| &p.matrix),
        );
        Self {
            flags: Default::default(),
            local: Vec::with_capacity(nodes.len()),
            out: LocalStamp::with_capacity(nodes.len()),
            jf: slots(nodes, a),
            jq,
            jump_jq,
            rows,
            floating_rows,
            jump_rows,
        }
    }
    fn transient_rows(&self) -> &[Node] {
        self.floating_rows.as_deref().unwrap_or(&self.rows)
    }
    // A small bank of purely resistive MOS devices can scatter each
    // fixed-size stamp immediately. Retain the terminal currents for
    // the physical flow sample at the unlimited endpoint.
    fn stamp_resist(
        &mut self,
        mos: &Mos1,
        x: &[f64],
        delta: bool,
        entries: &mut [(usize, f64)],
        rhs: &mut [f64],
    ) {
        let bias = mos.terminals.map(|node| voltage(x, node));
        let (f, jf) = mos.resist_only(&bias);
        if !delta {
            self.flags = Default::default();
            self.out.f.clear();
            self.out.f.extend_from_slice(&f);
        }
        let slots = &self.jf[..16];
        for (i, row) in mos.terminals.into_iter().enumerate() {
            if row == GROUND {
                continue;
            }
            let mut offset = -f[i];
            for j in 0..4 {
                let g = jf[4 * i + j];
                if let Some(slot) = slots[4 * i + j] {
                    entries[slot].1 += g;
                }
                if !delta {
                    offset += g * bias[j];
                }
            }
            rhs[row.0] += offset;
        }
    }

    #[inline]
    fn scatter_delta<const N: usize>(
        nodes: &[Node],
        slots: &[Option<usize>],
        current: &[f64],
        jac: &[f64],
        k: f64,
        entries: &mut [(usize, f64)],
        rhs: &mut [f64],
    ) {
        let slots = &slots[..N * N];
        let jac = &jac[..N * N];
        for (i, &row) in nodes[..N].iter().enumerate() {
            if row != GROUND {
                for j in N * i..N * i + N {
                    if let Some(slot) = slots[j] {
                        entries[slot].1 += k * jac[j];
                    }
                }
                rhs[row.0] += k * -current[i];
            }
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
fn balanced_row(a: &Matrix, b: &[f64], y: &[f64], i: usize, floor: f64) -> bool {
    let mut sum = 0.;
    let mut scale = b[i].abs();
    for &(j, g) in a.row(i) {
        let v = g * y[j];
        sum += v;
        scale += v.abs();
    }
    scale.is_finite() && (sum - b[i]).abs() <= floor + 1e-10 * scale
}

fn requires_numeric_dispatch(plan: &Backend, a: &Matrix) -> bool {
    crate::linear::partition_candidate(plan, a)
        || matches!(plan, Backend::Schur { .. })
        || ((a.dim() > DENSE_MAX || matches!(plan, Backend::Sparse))
            && a.dim() >= 3
            && a.nnz() == 3 * a.dim() - 2
            && (0..a.dim()).any(|i| a.row(i).len() == a.dim()))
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
/// Continuation intervals in the accepted sweep subdivision or portfolio lane.
/// Excludes initial anchors, speculative probes and the final unshunted polish.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DcSteps {
    pub gmin: usize,
    pub sources: usize,
    /// Failed intervals retried at a smaller step, counting a wide retry
    /// at the same parameter as part of the original attempt.
    pub cutbacks: usize,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct DcStats {
    pub steps: DcSteps,
    /// 0 for Newton, 1 for Gmin, 2 for sources, 3 for PTA, 4 for arclength,
    /// 5 for SCC, 6 for nested source stepping, 7 for implicit PTC, 8 for latch SCC.
    pub stage: usize,
    /// Index of the accepted homotopy worker, when direct Newton needed recovery.
    pub portfolio_index: Option<usize>,
    /// Recovery work grouped by portfolio index, including superseded candidates.
    pub candidates: [DcCandidateStats; dc::LANES],
    pub iterations: usize,
    /// Built-in diode and DeviceEval calls in SCC samples and tangents,
    /// including the full residual checks, excluding the final Newton polish.
    pub scc_device_evals: usize,
    /// SCCs sampled with block-local assembly (zero on the full path).
    pub scc_local_blocks: usize,
    /// Driving-thread work for this DC solve inside `StageTimings::measure`.
    #[cfg(any(test, feature = "profiling-counters"))]
    pub counters: crate::profiling::Counters,
}
type DeviceIdentities = (
    std::sync::Weak<[SsL2e]>,
    std::sync::Weak<[Switch]>,
    std::sync::Weak<[NortonRamp]>,
);

// The built-in rows occupy the prefix of the private LTE allocation until
// the endpoint verifies the native generation and appends the local slots.
struct MergedCharge {
    rows: Arc<[f64]>,
    storage: Arc<[f64]>,
}

impl std::ops::Deref for MergedCharge {
    type Target = [f64];
    fn deref(&self) -> &Self::Target {
        &self.rows
    }
}

// Owned by the Newton solution. A retry, midpoint solve or shared workspace
// cannot accidentally associate these values with a different state vector.
struct VerifiedBalance {
    time: f64,
    // Scratch only when the built-in rows live in total_charge.storage.
    builtin_charge: Vec<f64>,
    total_charge: Option<MergedCharge>,
    flow: Vec<f64>,
    bound_step: f64,
    generation: Option<u64>,
    // A reduced TRAL refresh verifies the native stamp even when built-in
    // callbacks (e.g. MOS1) prevent reuse of the whole stage balance.
    refreshed_generation: Option<u64>,
    probe: Option<Box<ProbeEndpoint>>,
}

impl VerifiedBalance {
    fn native_sample(&self) -> Option<u64> {
        self.generation.or(self.refreshed_generation)
    }
}

// A mapped SAMPLE does not create a Native generation. Bind its charges
// and limiter image to the checked solution instead of publishing a
// partially populated Native stamp to other evaluator modes.
#[derive(Default, Debug)]
struct ProbeEndpoint {
    x: Vec<f64>,
    gmin: f64,
    q: Vec<f64>,
    local: Vec<f64>,
    image: Option<crate::integrate::NativeImage>,
}

impl ProbeEndpoint {
    // Keep the exact bias key for validation even if another stage intervenes.
    // Exchange the two charge buffers with scratch instead of copying them.
    fn capture(&mut self, x: &[f64], gmin: f64, native: &mut Native, pool: &mut osdi::Arenas) {
        self.x.clear();
        self.x.extend_from_slice(x);
        self.gmin = gmin;
        self.q.resize(native.q.len(), 0.);
        self.local.resize(native.local_charge.len(), 0.);
        std::mem::swap(&mut self.q, &mut native.q);
        std::mem::swap(&mut self.local, &mut native.local_charge);
        self.image = Some(pool.native_snapshot());
    }

    fn matches(&self, x: &[f64], gmin: f64) -> bool {
        self.gmin.to_bits() == gmin.to_bits() && crate::sparse_lu::same_stamp(&self.x, x)
    }
}

pub(crate) struct JumpSolution {
    pub(crate) x: Vec<f64>,
    pub(crate) floating_group: bool,
}

pub(crate) struct StageReport {
    floating_groups: Vec<Vec<usize>>,
    pub(crate) iterations: usize,
    pub(crate) metrics: Metrics,
    balance: Option<VerifiedBalance>,
}

impl StageReport {
    pub(crate) fn discard_balance(&mut self) {
        self.balance = None;
    }
}

#[derive(Debug, Default)]
pub(crate) struct EndpointSample {
    storage: crate::integrate::HistoryRing<4>,
    pub(crate) native: Option<crate::integrate::NativeImage>,
    pub(crate) charge: EndpointCharge,
    pub(crate) flow: Vec<f64>,
    pub(crate) bound_step: f64,
    // Only native models have a separate device-local LTE stencil.
    pub(crate) native_truncation: Option<Arc<[f64]>>,
}

// Ordinary stages swap a Vec with Newton. A verified native endpoint
// already owns the exact row totals in an immutable history allocation.
#[derive(Debug)]
pub(crate) enum EndpointCharge {
    Scratch(Vec<f64>),
    Merged(Arc<[f64]>),
}

impl Default for EndpointCharge {
    fn default() -> Self {
        Self::Scratch(Vec::new())
    }
}

impl EndpointCharge {
    pub(crate) fn buffer(&mut self) -> &mut Vec<f64> {
        if !matches!(self, Self::Scratch(_)) {
            *self = Self::default();
        }
        let Self::Scratch(rows) = self else {
            unreachable!()
        };
        rows
    }

    pub(crate) fn accepted(&self, ring: &mut crate::integrate::HistoryRing<4>) -> Arc<[f64]> {
        match self {
            Self::Merged(rows) => rows.clone(),
            Self::Scratch(rows) => ring.write(rows.len(), |q| q.copy_from_slice(rows)),
        }
    }
}

impl std::ops::Deref for EndpointCharge {
    type Target = [f64];
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Scratch(rows) => rows,
            Self::Merged(rows) => rows,
        }
    }
}

impl<'a> IntoIterator for &'a EndpointCharge {
    type Item = &'a f64;
    type IntoIter = std::slice::Iter<'a, f64>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

#[cfg(test)]
impl std::ops::DerefMut for EndpointCharge {
    fn deref_mut(&mut self) -> &mut Self::Target {
        match self {
            Self::Scratch(rows) => rows,
            Self::Merged(rows) => Arc::make_mut(rows),
        }
    }
}

#[cfg(test)]
impl<T: AsRef<[f64]>> PartialEq<T> for EndpointCharge {
    fn eq(&self, other: &T) -> bool {
        &self[..] == other.as_ref()
    }
}

#[derive(Debug)]
struct StageTangent {
    k_bits: u64,
    armed: bool,
    gate: EntryGate,
}

// Count only eligible stage entries. A large predictor correction can
// repeatedly cost a whole native pass before tight_entry rejects it.
// The gate is local to one step attempt. Only the checked factor may
// survive into a subsequent step, since replay starts without a tangent.
#[derive(Clone, Copy, Debug, Default)]
struct EntryGate {
    declines: u8,
    cooldown: u8,
}

impl EntryGate {
    fn permit(&mut self) -> bool {
        if self.cooldown == 0 {
            return true;
        }
        self.cooldown -= 1;
        false
    }

    fn record(&mut self, accepted: bool) {
        if accepted {
            self.declines = 0;
        } else {
            self.declines += 1;
            if self.declines == 2 {
                self.declines = 0;
                self.cooldown = 4;
            }
        }
    }
}

impl Native {
    fn can_seed_chord(&self) -> bool {
        self.can_check_chord() && !self.limited && !self.has_limit_correction()
    }
}

// Valid only while this workspace has exclusive access. Weak identities
// keep neither an external snapshot nor a replay arena alive.
#[derive(Debug)]
struct ArenaResidency {
    pool: std::sync::Weak<std::sync::Mutex<osdi::Arenas>>,
    image: std::sync::Weak<[(usize, zams_osdi::OsdiStateSnapshot)]>,
    generation: u64,
}

// Only the first user of an exclusively restored pool may borrow the
// accepted rollback image without reading the device states. Even shared
// access can lock and mutate the arenas (or clone the pool for replay).
// Revoke the permission on both kinds of access, including failed probes.
#[derive(Debug)]
struct WorkspaceNative {
    inner: Native,
    residency: Option<ArenaResidency>,
    resident: AtomicBool,
    restored: AtomicBool,
}

impl WorkspaceNative {
    fn remember_endpoint(&mut self, image: &crate::integrate::NativeImage) {
        if let Some(generation) = self
            .inner
            .generation
            .filter(|_| Arc::strong_count(&self.inner.pool) == 1)
        {
            self.residency = Some(ArenaResidency {
                pool: Arc::downgrade(&self.inner.pool),
                image: Arc::downgrade(image),
                generation,
            });
            *self.resident.get_mut() = true;
        }
    }

    fn take_residency(&mut self, image: &crate::integrate::NativeImage) -> bool {
        let token = self.residency.take();
        std::mem::take(self.resident.get_mut())
            && token.is_some_and(|r| {
                self.inner.generation == Some(r.generation)
                    && Arc::strong_count(&self.inner.pool) == 1
                    && r.pool.as_ptr() == Arc::as_ptr(&self.inner.pool)
                    && std::ptr::eq(r.image.as_ptr(), Arc::as_ptr(image))
            })
    }

    fn sample_endpoint(
        &mut self,
        t: f64,
        x: &[f64],
        gmin: f64,
        verified: Option<u64>,
        stateful: bool,
    ) -> Result<(bool, Option<crate::integrate::NativeImage>)> {
        self.residency = None;
        *self.resident.get_mut() = false;
        *self.restored.get_mut() = false;
        self.inner.sample_endpoint(t, x, gmin, verified, stateful)
    }
}

impl<'a> From<&'a mut WorkspaceNative> for osdi::ReducedContext<'a> {
    fn from(native: &'a mut WorkspaceNative) -> Self {
        Self::Native(native)
    }
}

impl std::ops::Deref for WorkspaceNative {
    type Target = Native;
    fn deref(&self) -> &Native {
        // Parallel row checks can share this reference. Only the owner
        // under the workspace lock can arm it again.
        use std::sync::atomic::Ordering::Relaxed;
        if self.resident.load(Relaxed) {
            self.resident.store(false, Relaxed);
        }
        if self.restored.load(Relaxed) {
            self.restored.store(false, Relaxed);
        }
        &self.inner
    }
}

impl std::ops::DerefMut for WorkspaceNative {
    fn deref_mut(&mut self) -> &mut Native {
        self.residency = None;
        *self.resident.get_mut() = false;
        *self.restored.get_mut() = false;
        &mut self.inner
    }
}

#[cfg(test)]
#[derive(Debug, Default)]
struct Certificates {
    checked: usize,
    rejected: usize,
    // Reject this many otherwise acceptable corrections.
    inject: usize,
}

#[cfg(test)]
impl Certificates {
    fn record(&mut self, certified: bool) -> bool {
        let certified = certified && self.inject == 0;
        self.inject = self.inject.saturating_sub(1);
        self.checked += 1;
        self.rejected += usize::from(!certified);
        certified
    }
}

// Scoped to a fixed partition and worker budget. reduce() overwrites
// the projected RHS and invalidates the old coefficient before expansion.
#[derive(Default)]
enum LanczosSetup {
    #[default]
    Fresh,
    Declined,
    Reuse(Box<LanczosBlock>),
}

impl std::fmt::Debug for LanczosSetup {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Fresh => "Fresh",
            Self::Declined => "Declined",
            Self::Reuse(_) => "Reuse",
        })
    }
}

#[derive(Clone, Debug, Default)]
struct LinearRows {
    rows: Vec<(u32, u32)>,
    cols_slots: Vec<(u32, u32)>,
}

impl LinearRows {
    fn from_terms(terms: &[(usize, usize, usize)]) -> Option<Self> {
        u32::try_from(terms.len()).ok()?;
        let mut packed = Self {
            rows: Vec::new(),
            cols_slots: Vec::with_capacity(terms.len()),
        };
        for &(i, j, slot) in terms {
            packed.push(
                u32::try_from(i).ok()?,
                u32::try_from(j).ok()?,
                u32::try_from(slot).ok()?,
            )?;
        }
        Some(packed)
    }

    // Only coalesce adjacent entries. A repeated row resumes from its
    // stored accumulator without reordering any of its subtractions.
    fn push(&mut self, row: u32, col: u32, slot: u32) -> Option<()> {
        let end = u32::try_from(self.cols_slots.len()).ok()?.checked_add(1)?;
        self.cols_slots.push((col, slot));
        match self.rows.last_mut() {
            Some((prev, n)) if *prev == row => *n = end,
            _ => self.rows.push((row, end)),
        }
        Some(())
    }

    #[inline]
    fn subtract(&self, entries: &[(usize, f64)], x: &[f64], rhs: &mut [f64]) {
        let mut start = 0usize;
        for &(row, end) in &self.rows {
            let end = end as usize;
            let mut acc = rhs[row as usize];
            for &(col, slot) in &self.cols_slots[start..end] {
                acc -= entries[slot as usize].1 * x[col as usize];
            }
            rhs[row as usize] = acc;
            start = end;
        }
    }
}

#[derive(Debug)]
struct Workspace {
    stage_tangent: Option<StageTangent>,
    tral_active: bool,
    chord_anchors: Option<TralImage>,
    empty_transient_row: Option<usize>,
    hb_stability: Option<hb::Certificate>,
    hb_adjoint: Option<hb::AdjointCache>,
    tap_upstream: Vec<Vec<usize>>,
    native: Option<WorkspaceNative>,
    workers: usize,
    other_nonlinear: bool,
    direct_csc: bool,
    fast_solve: bool,
    persist_probes: bool,
    condensed_probes: bool,
    restored_probes: bool,
    interior_newton: bool,
    // Stage-wide permission to defer direct Newton, chord and defect checks.
    // A failed certificate revokes it until the next stage.
    interior_full_newton: bool,
    #[cfg(test)]
    certificates: Certificates,
    compare_entry_columns: bool,
    condense: Option<Box<condense::State>>,
    reduced: Option<Box<ReducedNewton>>,
    lanczos_setup: LanczosSetup,
    reduced_ineligible: Option<&'static str>,
    /// Consecutive reduced stages that fell back to the full matrix.
    /// Snapshots carry it, since it selects the arithmetic of later stages.
    reduced_failures: u8,
    // A failed mx port audit keeps projection off across stage and cache
    // retries. A fresh workspace or an earlier checkpoint can rearm it.
    mx_lanczos_disabled: bool,
    // Last observed partition, kept after the plan itself is dropped.
    reduced_shape: Option<ReducedShape>,
    reduced_profile: Option<Box<ReducedProfile>>,
    reduced_recovery: ReducedRecovery,
    reduced_native_passes: u64,
    reduced_trial: Option<(Option<TralImage>, f64)>,
    reduced_entry_image: Option<ReducedEntryImage>,
    limiter_rollback: LimiterRollback,
    chord_base: Option<crate::integrate::NativeImage>,
    probe_cache: Option<Box<circuit_probe::ProbeCache>>,
    jacobian_cache: Option<Box<circuit_probe::ProbeCache>>,
    jacobian_corrected: bool,
    used_probe_jacobian: bool,
    used_probe_residual: bool,
    // Follows the factored tangent through residual-only chord steps.
    jacobian_displaced: bool,
    delta_plan: Option<osdi::LinearDeltaPlan>,
    fused: Option<osdi::Fused>,
    timing: NewtonTiming,
    native_error: Option<crate::api::AmsError>,
    projection: Projection,
    floating: Option<Projection>,
    shorts: Vec<ShortStamp>,
    matrix: Matrix,
    rc: RcStamp,
    // Valid only together with constant_devices on a pure linear stamp.
    stamped_coefficient: Option<u64>,
    constant_devices: Option<DeviceIdentities>,
    frozen_linear: Vec<(usize, f64)>,
    prepared: Vec<PreparedDevice>,
    mode: EvalMode,
    limited: bool,
    dc_stats: DcStats,
    dc_scratch: Option<Box<dc::DcScratch>>,
    newton_scratch: NewtonScratch,
    floating_groups: Vec<Vec<usize>>,
    sparse: FactorCaches,
    lu_calls: (u64, u64),
    other_factorizations: u64,
    #[cfg(test)]
    full_newton: bool,
    #[cfg(test)]
    chords: chord_depth::Counts,
    linear_rows: Option<LinearRows>,
    linear_terms: Vec<(usize, usize, usize)>,
    dc_leaves: Vec<dc::Leaf>,
    dc_contacts: Vec<dc::Leaf>,
    dc_reduced: bool,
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
// Coordinate stencils are shared by assembly and structural diagnostics.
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
        // Keep the probe and scatter indices, but an absent junction
        // cannot supply an equation for an otherwise isolated terminal.
        let pn = core
            .diodes
            .iter()
            .map(|d| {
                if d.area == 0. {
                    [(GROUND, GROUND); 4]
                } else {
                    stencil(d.p, d.n, d.n)
                }
            })
            .collect();
        Self {
            drivers: ds,
            switches: sw,
            diodes: pn,
        }
    }
    // Assembly needs slots for every future drive. Only an InitialDc witness
    // can discard the open legs before merging them with other stamps.
    fn flow_pattern(&self, core: &Core, initial: Option<&Circuit>) -> Matrix {
        let mut pattern = core.g.clone();
        for (i, legs) in self.drivers.iter().enumerate() {
            let conductances = initial.map(|c| c.drivers[i].conductances(0.));
            for (side, st) in legs.iter().enumerate() {
                if conductances.is_none_or(|g| g[side] > 0.) {
                    for &(row, col) in st {
                        stamp(&mut pattern, row, col, 1.);
                    }
                }
            }
        }
        for st in self
            .switches
            .iter()
            .map(SwitchStamp::entries)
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
        for (i, p) in core.norton_ports.iter().enumerate() {
            if initial.is_some_and(|c| !c.initial_norton_connected(i)) {
                continue;
            }
            for (row, col) in p.stencil() {
                stamp(&mut pattern, row, col, 1.);
            }
        }
        pattern
    }
}

impl Core {
    // Jacobian caching and chord checks amortize only on large banks.
    fn large_limiter_bank(&self) -> bool {
        self.replayable_limiters && self.layouts.len() >= 512
    }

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
                    if dev.0.dc_block_entry(r, c) {
                        stamp(pattern, i, j, 1.);
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum StampForm {
    Raw,
    Absolute,
    Delta,
    // Dense built-in Newton shares the row buffer but uses the same
    // arithmetic as the small MOS solve, including its sparse retry.
    DenseDelta,
}

// Minimum size of a built-in device evaluation chunk.
const DEVICE_GRAIN: usize = 128;

impl Workspace {
    fn prepare_reduced(&mut self, circuit: &Circuit) -> bool {
        if self.reduced.is_none() && self.reduced_ineligible.is_none() {
            let shape = &mut self.reduced_shape;
            match ReducedNewton::build_with_setup(
                circuit,
                self.workers,
                &self.matrix,
                shape,
                &mut self.lanczos_setup,
                self.mx_lanczos_disabled,
            ) {
                Ok(plan) => {
                    if circuit.evolution.is_some() {
                        self.newton_scratch.reset_charge_rings();
                    }
                    self.reduced = Some(Box::new(plan));
                }
                Err(reason) => self.reduced_ineligible = Some(reason),
            }
        }
        self.reduced.is_some()
    }

    fn drop_reduced(&mut self) {
        if let Some(mut plan) = self.reduced.take() {
            plan.lu.flush_updates(&mut self.sparse.lu_updates);
        }
    }

    // Collect counters that still sit on live factors, and describe the
    // factor in use. Reads numeric state without changing it.
    fn observe_lu(&mut self) -> (LuShape, LuUpdates) {
        let total = &mut self.sparse.lu_updates;
        if let Some(plan) = &mut self.reduced {
            plan.lu.flush_updates(total);
        }
        if let Some(state) = &mut self.condense {
            state.flush_lu_updates(total);
        }
        self.sparse.flush_lu_updates();
        (self.active_lu_shape(), self.sparse.lu_updates)
    }

    // Only fixed cache slots and stored shape metadata. Unlike observe_lu,
    // reading this snapshot never drains update counters.
    fn active_lu_shape(&mut self) -> LuShape {
        let reduced = self.reduced.as_mut().and_then(|plan| {
            let factor = plan.lu.factorization.sparse_numeric()?;
            Some(("reduced", factor.shape()?))
        });
        let condensed = || {
            let state = self.condense.as_mut().filter(|s| s.active())?;
            state.lu_shape()
        };
        let caches = &mut self.sparse;
        let full = || {
            let partition = caches.partition_lu.as_deref_mut();
            let linear = caches.linear_lu.as_deref_mut().map(|c| &mut c.lu);
            let mut live = caches.sparse.iter_mut().flatten();
            live.by_ref()
                .chain(partition)
                .chain(linear)
                .find_map(|c| Some(("full", c.factorization.sparse_numeric()?.shape()?)))
        };
        reduced.or_else(condensed).or_else(full).map_or_else(
            LuShape::default,
            |(source, factor)| LuShape {
                source,
                factor: Some(factor),
            },
        )
    }

    fn reset_reduced(&mut self) {
        self.drop_reduced();
        self.lanczos_setup = LanczosSetup::Fresh;
        self.reduced_ineligible = None;
        self.reduced_failures = 0;
        self.reduced_entry_image = None;
    }

    fn record_reduced_failure(&mut self) {
        self.set_reduced_failures(self.reduced_failures + 1);
    }

    pub(crate) fn set_reduced_failures(&mut self, failures: u8) {
        self.reduced_failures = failures.min(REDUCED_FAILURE_LIMIT);
        if self.reduced_failures == REDUCED_FAILURE_LIMIT {
            self.drop_reduced();
            self.reduced_ineligible = Some(REDUCED_FALLBACK_LATCHED);
        } else if self.reduced_ineligible == Some(REDUCED_FALLBACK_LATCHED) {
            self.reduced_ineligible = None;
        }
    }

    fn new(
        core: &Core,
        switches: &[Switch],
        drivers: &[SsL2e],
        arenas: Option<osdi::ArenaPool>,
        fast_solve: bool,
    ) -> Self {
        let (g, q) = (&core.g, &core.q.lin);
        let stencils = ContactStencils::new(core, switches, drivers);
        let mut pattern = stencils.flow_pattern(core, None);
        let ContactStencils {
            drivers: ds,
            switches: sw,
            diodes: pn,
        } = stencils;
        let stamp_ic = |m: &mut Matrix| {
            for &i in &core.ic_nodes {
                stamp(m, i, i, 1.);
            }
        };
        if core.traits.nonlinear() {
            core.plans.dc_blocks.get_or_init(|| {
                // Capacitively coupled stages can be independent at DC.
                let mut dc = pattern.clone();
                stamp_ic(&mut dc);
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
        core.stamp_short_pattern(&mut pattern);
        // Neither an IC clamp nor a temporary gmin shunt supplies a transient equation.
        let empty_transient_row = (0..g.dim()).find(|&i| pattern.row(i).is_empty());
        if core.traits.nonlinear() {
            for i in &core.gmin_nodes {
                stamp(&mut pattern, *i, *i, 1.);
            }
        }
        stamp_ic(&mut pattern);
        pattern.freeze();
        let shorts: Vec<_> = core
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
        // Keep the extra projection slots out of the DC and small-signal
        // patterns. Even structural zeros can change sparse pivot order.
        let floating = core
            .projects_transient()
            .then(|| Projection::new(&pattern, core, true));
        let prepared = core
            .devices
            .iter()
            .map(|d| PreparedDevice::new(&*d.0, core, &pattern, &projection, floating.as_ref()))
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
        let mut rc = RcStamp::bind(&pattern, g, q);
        let mut voltage_slots = vec![0; g.dim()];
        if core.traits.nonlinear() {
            for n in &core.gmin_nodes {
                voltage_slots[n.0] = pattern.slot(n.0, n.0);
            }
        }
        let norton_stamps: Vec<_> = core
            .norton_ports
            .iter()
            .map(|p| NortonStamp {
                rhs_row: p.node,
                return_row: p.return_node,
                slots: p.stencil().map(slot),
            })
            .collect();
        let line_slots = |terms: fn(&Line) -> [(Node, Node, f64); 6]| {
            core.tlines
                .iter()
                .flat_map(terms)
                .filter_map(|(i, j, g)| Some((slot((i, j))?, g)))
                .collect::<Vec<_>>()
        };
        let mut line_dc = line_slots(Line::dc_terms);
        let line_local = line_slots(|line| line.wave_terms(false));
        for tap in &core.delay_taps {
            line_dc.push((pattern.slot(tap.y.0, tap.a.0), -1.));
        }
        let wave_slots: Vec<Vec<usize>> = core
            .wave_rows
            .iter()
            .map(|nodes| {
                let mut slots = Vec::with_capacity(nodes.len() * nodes.len());
                for i in nodes.iter() {
                    for j in nodes.iter() {
                        slots.push(pattern.slot(i.0, j.0));
                    }
                }
                slots
            })
            .collect();
        let linear = !core.traits.nonlinear() && core.devices.is_empty();
        if linear && shorts.is_empty() {
            // Nonlinear workspaces reload a frozen G image instead.
            let mutable = switches
                .iter()
                .map(SwitchStamp::entries)
                .chain(drivers.iter().flatten().map(|s| s.index.as_slice()))
                .chain(norton_stamps.iter().map(|s| s.slots.as_slice()))
                .flatten()
                .flatten()
                .copied();
            let lines = line_dc.iter().chain(&line_local).map(|&(slot, _)| slot);
            let waves = wave_slots.iter().flatten().copied();
            rc.separate_static(mutable.chain(lines).chain(waves));
        }
        let (dc_leaves, dc_contacts) = dc::Leaf::find(core, &pattern);
        // Only delta-form Newton needs the G*x scatter. Linear RC stages
        // solve for absolute voltages, with history and sources on the RHS.
        let mut linear_terms = Vec::new();
        if core.traits.nonlinear() {
            let mut linear_mask: Vec<_> = rc.base.iter().map(|&v| v != 0.).collect();
            // A passive stub can cancel a negative diagonal in the base
            // matrix, leaving a nonzero term only after DC reduction.
            for leaf in dc_leaves.iter().chain(&dc_contacts) {
                linear_mask[leaf.diagonal] = true;
            }
            // Include released ports and other currently zero dynamic stamps.
            for &slot in switches
                .iter()
                .map(SwitchStamp::entries)
                .chain(drivers.iter().flatten().map(|s| s.index.as_slice()))
                .chain(norton_stamps.iter().map(|s| s.slots.as_slice()))
                .flatten()
                .flatten()
            {
                linear_mask[slot] = true;
            }
            for &(slot, _) in line_dc.iter().chain(&line_local) {
                linear_mask[slot] = true;
            }
            for &slot in wave_slots.iter().flatten() {
                linear_mask[slot] = true;
            }
            linear_terms.reserve_exact(linear_mask.iter().filter(|&&active| active).count());
            for i in 0..pattern.dim() {
                for slot in pattern.row_slots(i) {
                    if linear_mask[slot] {
                        linear_terms.push((i, pattern.column_at(slot), slot));
                    }
                }
            }
        }
        let pattern_nnz = pattern.nnz();
        let native = arenas.map(|pool| WorkspaceNative {
            inner: Native::new(core, &pattern, &projection, pool),
            residency: None,
            resident: Default::default(),
            restored: Default::default(),
        });
        Self {
            empty_transient_row,
            hb_stability: None,
            hb_adjoint: None,
            tap_upstream: core.tap_upstream(&pattern),
            shorts,
            projection,
            floating,
            native,
            direct_csc: false,
            fast_solve,
            persist_probes: fast_solve,
            condensed_probes: false,
            restored_probes: false,
            interior_newton: false,
            interior_full_newton: false,
            #[cfg(test)]
            certificates: Default::default(),
            compare_entry_columns: false,
            stage_tangent: None,
            tral_active: false,
            chord_anchors: None,
            condense: None,
            reduced: None,
            lanczos_setup: LanczosSetup::Fresh,
            reduced_ineligible: None,
            reduced_failures: 0,
            mx_lanczos_disabled: false,
            reduced_shape: None,
            reduced_profile: None,
            reduced_recovery: ReducedRecovery::default(),
            reduced_native_passes: 0,
            reduced_trial: None,
            reduced_entry_image: None,
            limiter_rollback: LimiterRollback::default(),
            chord_base: None,
            probe_cache: None,
            jacobian_cache: None,
            jacobian_corrected: false,
            used_probe_jacobian: false,
            used_probe_residual: false,
            jacobian_displaced: false,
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
            dc_leaves,
            dc_contacts,
            dc_reduced: false,
            matrix: pattern,
            rc,
            stamped_coefficient: None,
            frozen_linear: if linear {
                vec![]
            } else {
                vec![(0, 0.); pattern_nnz]
            },
            linear_rows: LinearRows::from_terms(&linear_terms),
            linear_terms,
            voltage_slots,
            prepared,
            mode: EvalMode::SAMPLE,
            limited: false,
            dc_stats: Default::default(),
            dc_scratch: None,
            newton_scratch: NewtonScratch::new(core),
            floating_groups: Vec::new(),
            sparse: FactorCaches::default(),
            lu_calls: (0, 0),
            other_factorizations: 0,
            #[cfg(test)]
            full_newton: false,
            #[cfg(test)]
            chords: Default::default(),
            constant_devices: None,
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

    fn direct_csc_slots<'a>(
        factors: &'a mut FactorCaches,
        condense: Option<&'a condense::State>,
    ) -> &'a [usize] {
        if let Some(state) = condense {
            state.slots()
        } else {
            factors.sparse[0]
                .as_mut()
                .unwrap()
                .factorization
                .sparse_numeric()
                .unwrap()
                .csr_to_csc()
        }
    }

    fn direct_csc_values<'a>(
        native: Option<&'a WorkspaceNative>,
        fused: Option<&'a osdi::Fused>,
    ) -> &'a [f64] {
        native.map_or_else(
            || fused.unwrap().values.as_slice(),
            |native| native.jr.as_slice(),
        )
    }

    // Only symbolic bindings survive a change of switches or Norton drives.
    // Reload their numerical values from frozen_linear on each direct pass.
    fn prepare_fused(&mut self, core: &Core) -> Result<()> {
        if self.fused.is_none() {
            let slots = Self::direct_csc_slots(&mut self.sparse, self.condense.as_deref());
            self.fused = Some(osdi::Fused::new(
                slots,
                core,
                &self.linear_terms,
                &self.rc,
                &self.diodes,
                &self.prepared,
                self.native.as_deref(),
            )?);
        }
        Ok(())
    }

    fn stamp(&mut self, circuit: &Circuit, t: f64, x: &[f64], eq: Equation) {
        // Jacobian callers combine the raw MNA rows with independently
        // assembled forcing or charge terms. Only Newton transforms both
        // sides of the system together.
        self.direct_csc = false;
        self.stamp_system(circuit, t, x, eq, None, StampForm::Raw);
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
    fn stamp_sources(&mut self, circuit: &Circuit, t: f64, eq: Equation) -> bool {
        let perturb = eq.perturb();
        self.rhs.fill(0.);
        self.injection_tails.0.fill(0.);
        let mut add = |node, value| self.injection_tails.add(&mut self.rhs, node, value);
        for (i, (p, n, _)) in circuit.core.sources.iter().enumerate() {
            let v = circuit.source_value(perturb, i, t, self.mode.analysis == Analysis::Tran);
            add(*p, v);
            add(*n, -v);
        }
        if self.mode.analysis == Analysis::Tran {
            for &(row, flux) in &circuit.trapped_flux {
                add(row, flux);
            }
        }
        for tr in circuit.transitions.iter() {
            add(tr.branch, perturb.alpha * tr.value(t));
        }
        for SmoothCurrent(p, n, law) in &circuit.core.smooth {
            let limit = if self.mode.analysis == Analysis::Tran {
                circuit.source_limit
            } else {
                SourceLimit::Dc
            };
            let v = law(t, limit).0 * perturb.alpha;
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
        projected
    }

    // Local terminal laws are independent. Scatter in netlist and terminal
    // order only after joining, including on residual-only visits.
    fn evaluate_devices(
        &mut self,
        core: &Core,
        t: f64,
        x: &[f64],
        workers: usize,
        mos_delta: bool,
    ) -> Result<()> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Eval.enter();
        let mode = self.mode;
        let group = &core.mos1_group;
        let check = |i: usize, d: &PreparedDevice| {
            check_storage(&*core.devices[i].0, &d.local, &d.out)
        };
        if group.len() < 4 {
            crate::linear::parallel(&mut self.prepared, workers, DEVICE_GRAIN, |i, d| {
                d.evaluate(&*core.devices[i].0, t, x, mode);
                check(i, d)
            })?;
            return Ok(());
        }
        // A MOS channel can have several cheap charge-only callbacks.
        // Count channels for worker dispatch without changing batch boundaries.
        let workers = if group.len() + core.diode_charge_count == core.devices.len() {
            crate::linear::workers_for(workers, group.len(), 256)
        } else {
            workers
        };
        // Keep even large mixed netlists in the pool's inline job array.
        // Round up to whole quads so contiguous MOS runs stay packed.
        let chunk = self
            .prepared
            .len()
            .div_ceil(crate::linear::INLINE_JOBS)
            .next_multiple_of(4)
            .max(DEVICE_GRAIN);
        crate::linear::parallel_chunks(&mut self.prepared, chunk, workers, |start, part| {
            let first = group.partition_point(|(i, _)| *i < start);
            let last = group.partition_point(|(i, _)| *i < start + part.len());
            let (batches, _) = group[first..last].as_chunks::<4>();
            let mut cursor = 0;
            for batch in batches {
                let indices = batch.each_ref().map(|(i, _)| i - start);
                // Mixed devices (including Meyer gates) stay in their
                // original slots. Scatter reads those slots in netlist order.
                for i in indices {
                    for (j, d) in part[cursor..i].iter_mut().enumerate() {
                        let dev = &*core.devices[start + cursor + j].0;
                        if mos_delta {
                            // Only DiodeCharge can occur between these MOS
                            // lanes. Its pair stamp overwrites every entry.
                            let pins = dev.nodes();
                            let bias = [voltage(x, pins[0]), voltage(x, pins[1])];
                            d.flags = dev.evaluate(
                                &EvalPoint {
                                    x: &bias,
                                    time: t,
                                    init_lim: mode.init,
                                    enable_lim: mode.limit,
                                    tran: mode.analysis == Analysis::Tran,
                                },
                                &mut d.out,
                            );
                        } else {
                            d.evaluate(dev, t, x, mode);
                        }
                    }
                    cursor = i + 1;
                }
                let mut lane = 0;
                let mut stamps = part.get_disjoint_mut(indices).unwrap().map(|d| {
                    let m = batch[lane].1.as_ref();
                    lane += 1;
                    let bias = m.terminals.map(|node| voltage(x, node));
                    if !mos_delta {
                        d.local.clear();
                        d.local.extend(bias);
                    }
                    d.flags = Default::default();
                    (m, bias, &mut d.out)
                });
                Mos1::evaluate_batch(&mut stamps, mode.analysis == Analysis::Tran);
            }
            for (j, d) in part[cursor..].iter_mut().enumerate() {
                d.evaluate(&*core.devices[start + cursor + j].0, t, x, mode);
            }
        })?;
        if group.len() + core.diode_charge_count != core.devices.len() {
            for (i, d) in self.prepared.iter().enumerate() {
                check(i, d)?;
            }
        }
        Ok(())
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
        let form = if delta {
            StampForm::Delta
        } else {
            StampForm::Absolute
        };
        self.stamp_system(circuit, t, x, eq, arenas, form);
        if matches!(eq, Equation::Transient(..)) && self.native_error.is_none() {
            for &i in circuit.implicit_rows() {
                let native = self.native.as_ref().unwrap();
                if native.integral_clamped(i, x[i]) {
                    // A reset replaces the entire private row with F = 0.
                    // Copy dF directly, since subtracting k*dQ would lose
                    // small derivatives of a voltage-dependent initial value.
                    let mut rhs = -native.f[i];
                    let slots = self.matrix.row_slots(i);
                    let entries = self.matrix.entries_mut();
                    for slot in slots {
                        let (j, g) = &mut entries[slot];
                        *g = native.jacobian_at_csr_slot(slot);
                        if !delta {
                            rhs += *g * x[*j];
                        }
                    }
                    self.rhs[i] = rhs;
                }
            }
        }
    }

    fn same_constant_devices(&self, circuit: &Circuit) -> bool {
        self.constant_devices
            .as_ref()
            .is_some_and(|(drivers, switches, norton)| {
                std::ptr::eq(norton.as_ptr(), Arc::as_ptr(&circuit.norton_drives))
                    && std::ptr::eq(drivers.as_ptr(), Arc::as_ptr(circuit.drivers.storage()))
                    && std::ptr::eq(switches.as_ptr(), Arc::as_ptr(&circuit.switches))
            })
    }

    fn stamp_system(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        eq: Equation,
        arenas: Option<&mut osdi::Arenas>,
        form: StampForm,
    ) {
        self.dc_reduced = false;
        self.jacobian_corrected = false;
        self.used_probe_jacobian = false;
        self.used_probe_residual = false;
        let delta = matches!(form, StampForm::Delta | StampForm::DenseDelta);
        let _assembly = crate::profiling::Stage::Assembly.enter();
        let perturb = eq.perturb();
        self.limited = false;
        let projected = self.stamp_sources(circuit, t, eq);
        // With fixed linear devices only the Q slots change between stages.
        // Weak identities survive address reuse and distinguish rollback states.
        // The extra DC current constraints must never enter a cached G
        // image or a direct CSC stamp shared with dynamic analyses.
        let constrain_currents = matches!(eq, Equation::Dc(_))
            && form != StampForm::Raw
            && !circuit.core.dc_chords.is_empty();
        let cacheable = circuit.fixed_norton_g(t) && !constrain_currents;
        let reusable = cacheable && self.same_constant_devices(circuit);
        if !reusable {
            self.invalidate_probe_jr();
        }
        if self.direct_csc {
            if self.condensed_probes != circuit.condense {
                self.condensed_probes = circuit.condense;
                // A policy change can switch the descriptor width.
                self.jacobian_cache = None;
                self.probe_cache = None;
            }
            self.persist_probes = self.fast_solve
                || circuit.condense
                || circuit.osdi_bypass_config().is_some()
                || circuit
                    .core
                    .affine_probe_limits
                    .is_some_and(|(r, _)| r > 0.);
            // Restoring a snapshot clears the linear identity. Portable
            // checkpoints also rebuild the driver storage on attachment.
            // A new worker has no frozen linear identity yet. Its replayed
            // anchors already belong to this checkpoint and rebuild all sums.
            let restored = std::mem::take(&mut self.restored_probes);
            if !reusable && self.persist_probes && !restored {
                self.invalidate_probes();
            }
        }
        let entries = self.matrix.entries_mut();

        // Only an unprojected, absolute linear stage can defer restoring
        // the charge slots until G + kC is written below.
        let linear_stage = self.frozen_linear.is_empty()
            && !projected
            && !delta
            && matches!(eq, Equation::Transient(..));
        // Without perturbations or merged rows, every reactive slot can be
        // assigned once, even while a ramp prevents reuse of the G image.
        let deferred = linear_stage && perturb.clean() && self.shorts.is_empty();
        let previous = self.stamped_coefficient.take().filter(|_| reusable);
        if reusable && perturb.clean() && !self.frozen_linear.is_empty() {
            if !self.direct_csc {
                entries.copy_from_slice(&self.frozen_linear);
            }
        } else if reusable && perturb.clean() {
            // Only a previous unprojected transient changed the G image.
            if !linear_stage && previous.is_some() {
                if let Err(e) = self.rc.stamp(entries, self.workers, |v, g, _| *v = g) {
                    self.constant_devices = None;
                    self.native_error = Some(e);
                    return;
                }
            }
        } else {
            self.constant_devices = None;
            self.sparse.cached_schur = None;
            self.rc.restore_base(entries, deferred);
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
                let corner = |start| circuit.source_corner(start);
                channel.stamp(t, matches!(eq, Equation::Dc(_)), corner, |law| {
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
            let linear_frozen = cacheable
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
            }
            // Static slots already have G bound. Only mutable conductances
            // can change the base for this or a later stage.
            if deferred || (linear_frozen && self.frozen_linear.is_empty()) {
                self.rc.reload_dynamic(entries);
            }
        }
        let devices = &circuit.core.devices;
        // Purely resistive MOS banks need neither charge stamps nor the
        // generic local buffers on transient Newton visits. The absolute
        // restamp still saves terminal currents for prepared_balance.
        let mos = &circuit.core.mos1_group;
        let resist = mos.len() >= 4
            && mos.len() == devices.len()
            && !circuit.core.traits.nl_charge
            && form != StampForm::Raw
            && matches!(eq, Equation::Transient(..));
        let direct = self.direct_csc && self.constant_devices.is_some();
        // A SPICE MOS bank can include separate CBD/CBS charge devices.
        // Delta Newton uses -F and -kQ directly, without the J*x offset.
        let mos_delta = delta
            && !direct
            && !resist
            && mos.len() >= 4
            && mos.len() + circuit.core.diode_charge_count == devices.len()
            && matches!(eq, Equation::Transient(..));
        if resist && direct {
            // Independent evaluations, followed by the usual ordered CSC scatter.
            if let Err(e) = crate::linear::parallel(&mut self.prepared, self.workers, DEVICE_GRAIN, |i, d| {
                let m = &mos[i].1;
                let bias = m.terminals.map(|node| voltage(x, node));
                let (f, jf) = m.resist_only(&bias);
                d.flags = Default::default();
                d.out.f.clear();
                d.out.f.extend_from_slice(&f);
                d.out.jf.clear();
                d.out.jf.extend_from_slice(&jf);
                Ok(())
            }) {
                self.native_error = Some(e);
                return;
            }
        } else if !resist && !devices.is_empty() {
            let workers = if matches!(eq, Equation::Transient(..)) {
                self.workers
            } else {
                1
            };
            if let Err(e) = self.evaluate_devices(&circuit.core, t, x, workers, mos_delta) {
                self.native_error = Some(e);
                return;
            }
        }
        if direct {
            match self.stamp_direct::<true>(&circuit.core, t, x, eq, arenas) {
                Ok(limited) => self.limited = limited,
                Err(e) => self.native_error = Some(e),
            }
            return;
        }
        self.direct_csc = false;
        self.invalidate_probe_jr();
        let entries = self.matrix.entries_mut();
        if matches!(eq, Equation::Dc(terms) if terms.g == 0. && !terms.clamp_ic && !terms.clamp_nodeset)
            && form != StampForm::Raw
            && circuit.switches.is_empty()
            && circuit.drivers.is_empty()
            && circuit.core.norton_ports.is_empty()
            && !circuit.has_delay_history()
            && circuit.channels.is_empty()
        {
            for leaf in self.dc_leaves.iter().chain(&self.dc_contacts) {
                leaf.reduce(entries, &mut self.rhs);
            }
            self.dc_reduced = !self.dc_leaves.is_empty() || !self.dc_contacts.is_empty();
        }
        // Sum the static coefficients before multiplying by x. Summing
        // rounded G*x terms can move an otherwise isolated return by mV.
        let floating_stage = projected && matches!(eq, Equation::Transient(..));
        let project_delta = delta && floating_stage && self.shorts.is_empty();
        if let Some(floating) = self.floating.as_mut().filter(|_| project_delta) {
            floating.stamp_matrix(entries, 0.);
        } else if delta && matches!(eq, Equation::Dc(_)) && self.native.is_some() {
            circuit.core.subtract_native_dc_linear(
                &self.linear_terms,
                entries,
                &self.rc.base,
                x,
                &mut self.rhs,
            );
        } else if delta && floating_stage {
            // Contact rows still have to merge. Preserve the low parts of
            // each branch current until both ends reach the KCL sum.
            for &(i, j, slot) in &self.linear_terms {
                self.injection_tails
                    .add(&mut self.rhs, Node(i), -entries[slot].1 * x[j]);
            }
        } else if delta {
            if let Some(rows) = &self.linear_rows {
                rows.subtract(entries, x, &mut self.rhs);
            } else {
                for &(i, j, slot) in &self.linear_terms {
                    self.rhs[i] -= entries[slot].1 * x[j];
                }
            }
        }
        // The residual above needs G alone. Match the direct CSC order on
        // shared slots. Shorted and floating rows project the static system first.
        let seed_delta = form == StampForm::Delta
            && self.shorts.is_empty()
            && self.floating.is_none()
            && circuit.implicit_rows().is_empty();
        let seed_rc = seed_delta && osdi::seed_charge(devices.len(), self.native.as_deref());
        if let (true, Equation::Transient(k, _)) = (seed_rc, eq) {
            if let Err(e) = self.rc.stamp(entries, self.workers, |v, _, c| *v += k * c) {
                self.constant_devices = None;
                self.native_error = Some(e);
                return;
            }
        }
        // An ideal contact replaces its tied pin's KCL with a voltage
        // constraint. Stamp conduction on that pin before the short merges
        // the rows. Only untied junctions can reuse the projected Q slots.
        for (d, slots) in circuit.core.diodes.iter().zip(&self.diodes) {
            if floating_stage && d.projected_junction(&self.prepared).is_some() {
                continue;
            }
            let v = voltage(x, d.p) - voltage(x, d.n);
            let (_, i, g) = d.tangent(v);
            let offset = if delta { -i } else { g * v - i };
            slots.add(entries, g);
            if floating_stage && !self.shorts.is_empty() {
                self.injection_tails.add(&mut self.rhs, d.p, offset);
                self.injection_tails.add(&mut self.rhs, d.n, -offset);
            } else {
                inject(&mut self.rhs, d.p, offset);
                inject(&mut self.rhs, d.n, -offset);
            }
        }
        #[cfg(any(test, feature = "profiling-counters"))]
        let scatter = (!devices.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
        if mos_delta {
            // DiodeCharge has identically zero F and JF.
            for (index, m) in mos {
                let d = &self.prepared[*index];
                PreparedDevice::scatter_delta::<4>(
                    &m.terminals,
                    &d.jf,
                    &d.out.f,
                    &d.out.jf,
                    1.,
                    entries,
                    &mut self.rhs,
                );
            }
        } else if resist {
            for ((_, m), d) in mos.iter().zip(&mut self.prepared) {
                d.stamp_resist(m, x, delta, entries, &mut self.rhs);
            }
        } else {
            for (dev, prepared) in devices.iter().zip(&self.prepared) {
                self.limited |= prepared.flags.limited;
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
        }
        #[cfg(any(test, feature = "profiling-counters"))]
        drop(scatter);
        if let Some(native) = &mut self.native {
            let gmin = circuit.core.gmin;
            let mode = self.mode.with_sources(perturb);
            let form = match (delta, eq) {
                (true, Equation::Transient(k, _)) if seed_delta => {
                    native.seed_csr(entries);
                    osdi::StampForm::SeededDelta(k)
                }
                (true, _) => osdi::StampForm::Delta,
                (false, Equation::Differentiated(_)) => osdi::StampForm::Split,
                _ => osdi::StampForm::Absolute,
            };
            let seeded = matches!(form, osdi::StampForm::SeededDelta(_));
            let result = match arenas {
                Some(pool) => native.eval_stamp(t, x, mode, gmin, true, pool, form),
                None if seeded => {
                    let pool = native.pool.clone();
                    let mut pool = pool.lock().unwrap();
                    native.eval_stamp(t, x, mode, gmin, true, &mut pool, form)
                }
                None => native.eval(t, x, mode, gmin, true),
            };
            if let Err(e) = result {
                self.native_error = Some(e);
                return;
            }
            self.limited |= native.limited;
            if seeded {
                native.resist_seeded(&mut self.matrix, &mut self.rhs);
            } else {
                native.resist(&mut self.matrix, &mut self.rhs, (!delta).then_some(x));
            }
        }
        let entries = self.matrix.entries_mut();
        if perturb.g != 0. {
            for i in perturb.shunts(&circuit.core) {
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
                // Raw G also feeds AC, charge linearization and shooting.
                // Keep it physical. Only DC Newton needs a current constraint.
                if constrain_currents {
                    for &Node(i) in &circuit.core.dc_chords {
                        let slot = self.matrix.slot(i, i);
                        self.matrix.entries_mut()[slot].1 = -1.;
                        if delta {
                            self.rhs[i] += x[i];
                        }
                    }
                }
                for (i, value) in terms.clamps(circuit) {
                    let diag = self.matrix.slot(i.0, i.0);
                    let n = self.matrix.row(i.0).len();
                    let first = self.matrix.slot(i.0, self.matrix.row(i.0)[0].0);
                    let entries = self.matrix.entries_mut();
                    for e in &mut entries[first..first + n] {
                        e.1 = 0.;
                    }
                    entries[diag].1 = 1.;
                    self.rhs[i.0] = value - if delta { x[i.0] } else { 0. };
                }
            }
            Equation::Jump(_, current) | Equation::Differentiated(current) => {
                for (i, &value) in current.iter().take(self.rhs.len()).enumerate() {
                    self.injection_tails.add(&mut self.rhs, Node(i), value);
                }
                self.projection.project_kcl(
                    &circuit.core.groups,
                    &mut self.rhs,
                    &mut self.injection_tails,
                );
                // Refresh the summed conductances on every Newton tangent.
                // Differentiated KCL uses only G here and reads the individual
                // terminal flows from the unprojected matrix.
                let jump = matches!(eq, Equation::Jump(..));
                if jump || !circuit.core.groups.is_empty() {
                    self.projection
                        .stamp_matrix(entries, if jump { 1. } else { 0. });
                }
                let Equation::Jump(q, _) = eq else {
                    return;
                };
                // Match builtin_charge_into's summation order. Subtracting
                // the linear and junction charges separately from a rounded
                // target can move an already consistent switch voltage by
                // an ulp on every iteration, amplified by 1/RS in the lead.
                let charge_delta = delta && self.native.is_none() && circuit.core.traits.nl_charge;
                for &i in &self.projection.differential {
                    if charge_delta {
                        self.rhs[i] = -circuit.core.q.linear_row(i, x);
                    } else {
                        self.rhs[i] = q.charge[i];
                        if delta {
                            circuit.core.q.subtract_linear(i, x, 1., &mut self.rhs[i]);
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
                #[cfg(any(test, feature = "profiling-counters"))]
                let _scatter =
                    (!devices.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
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
                if charge_delta {
                    for &i in &self.projection.differential {
                        self.rhs[i] += q.charge[i];
                    }
                }
            }
            Equation::Transient(c, history) => {
                let scatter_charge = |entries: &mut [(usize, f64)], rhs: &mut [f64]| {
                    for (dev, d) in devices.iter().zip(&self.prepared) {
                        if dev.0.has_nonlinear_charge() {
                            d.scatter(
                                d.transient_rows(),
                                &d.jq,
                                &d.out.q,
                                delta,
                                &d.out.jq,
                                c,
                                entries,
                                rhs,
                            );
                        }
                    }
                };
                if let Some(floating) = self.floating.as_mut().filter(|_| c != 0.) {
                    floating.project_kcl(
                        circuit.core.projection_groups(true),
                        &mut self.rhs,
                        &mut self.injection_tails,
                    );
                    if project_delta {
                        for (i, b) in self.rhs.iter_mut().enumerate() {
                            for &(j, g) in floating.matrix.row(i) {
                                *b -= g * x[j];
                            }
                        }
                    }
                    floating.stamp_matrix(entries, c);
                    if circuit.core.traits.nl_charge {
                        // The conducting junction has the same two pins as
                        // its charge. Keep its large incremental conductance
                        // out of the KCL sum too. Adding it to a load before
                        // cancellation can leave a fictitious ground path.
                        let entries = floating.matrix.entries_mut();
                        for d in &circuit.core.diodes {
                            if let Some(i) = d.projected_junction(&self.prepared) {
                                let stamp = &self.prepared[i];
                                let (_, current, g) = d.tangent(voltage(x, d.p) - voltage(x, d.n));
                                stamp.scatter(
                                    stamp.transient_rows(),
                                    &stamp.jq,
                                    &[current, -current],
                                    delta,
                                    &[g, -g, -g, g],
                                    1.,
                                    entries,
                                    &mut self.rhs,
                                );
                            }
                        }
                        scatter_charge(entries, &mut self.rhs);
                    }
                    if delta {
                        for &i in &floating.differential {
                            circuit.core.q.subtract_linear(i, x, c, &mut self.rhs[i]);
                        }
                    }
                    for (b, h) in self.rhs.iter_mut().zip(history) {
                        *b += h;
                    }
                    for &(pin, d) in &floating.terminals {
                        if let Some(h) = history.get(pin) {
                            self.rhs[d] += h;
                        }
                    }
                    floating.winding_rhs(&circuit.core, &mut self.rhs, delta.then_some(x));
                    return;
                }
                // Both TR-BDF2 stages use the same coefficient. For a new
                // coefficient always start from G, never a rounded G + kC.
                let fixed = linear_stage && self.constant_devices.is_some();
                let stamp = if seed_rc || (fixed && previous == Some(c.to_bits())) {
                    Ok(())
                } else if fixed || deferred {
                    self.rc
                        .stamp(entries, self.workers, |v, g, q| *v = g + c * q)
                } else {
                    self.rc.stamp(entries, self.workers, |v, _, q| *v += c * q)
                };
                if let Err(e) = stamp {
                    self.constant_devices = None;
                    self.native_error = Some(e);
                    return;
                }
                self.stamped_coefficient = fixed.then_some(c.to_bits());
                if delta && !self.rc.slots.is_empty() {
                    if let Err(e) = circuit
                        .core
                        .q
                        .subtract_rows(x, c, &mut self.rhs, self.workers)
                    {
                        self.native_error = Some(e);
                        return;
                    }
                }
                if c != 0. && circuit.core.traits.nl_charge {
                    #[cfg(any(test, feature = "profiling-counters"))]
                    let _scatter =
                        (!devices.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
                    if mos_delta {
                        // Preserve the full charge scatter order, even for
                        // junctions with coincident pins or merged rows.
                        for (dev, d) in devices.iter().zip(&self.prepared) {
                            if !dev.0.has_nonlinear_charge() {
                                continue;
                            }
                            if d.rows.len() == 2 {
                                PreparedDevice::scatter_delta::<2>(
                                    &d.rows,
                                    &d.jq,
                                    &d.out.q,
                                    &d.out.jq,
                                    c,
                                    entries,
                                    &mut self.rhs,
                                );
                            } else {
                                PreparedDevice::scatter_delta::<4>(
                                    &d.rows,
                                    &d.jq,
                                    &d.out.q,
                                    &d.out.jq,
                                    c,
                                    entries,
                                    &mut self.rhs,
                                );
                            }
                        }
                    } else {
                        scatter_charge(entries, &mut self.rhs);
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
    fn transient_roundoff(
        &self,
        row: usize,
        bias: &[f64],
        core: &Core,
        reduced: Option<(&ReducedNewton, f64, &[f64])>,
    ) -> Option<f64> {
        let mut magnitude = [0.0_f64; 3];
        let mut slope = [0.; 3];
        // A projected stage leaves only G in the original matrix. The
        // solved tangent has kC on the remaining differential rows and
        // only the static return on each summed row.
        let matrix = self.floating.as_ref().map_or(&self.matrix, |p| &p.matrix);
        let pattern = matrix.row(row);
        if let Some(entries) = reduced.and_then(|(plan, k, _)| plan.physical_row(core, k, row)) {
            for (&(col, _), (group, value)) in pattern.iter().zip(entries) {
                if value != 0. {
                    magnitude[group] = magnitude[group].max(bias[col].abs());
                    slope[group] += value.abs();
                }
            }
        } else {
            let slots = matrix.row_slots(row);
            for (&(col, csr), slot) in pattern.iter().zip(slots) {
                let value = if let Some((plan, k, stamp)) = reduced {
                    plan.tangent_entry(core, k, stamp, row, col)
                } else if self.direct_csc {
                    self.native.as_ref()?.jacobian_at_csr_slot(slot)
                } else {
                    csr
                };
                if value != 0. {
                    let group = roundoff_group(core, col);
                    magnitude[group] = magnitude[group].max(bias[col].abs());
                    slope[group] += value.abs();
                }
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
                || (matches!(plan, Backend::Auto) && self.sparse.dense_promoted[usize::from(jump)]))
    }

    // A maximum in row order is independent of the worker partition. Reject
    // non-finite entries explicitly since f64::max would discard a NaN.
    fn residual_norm(&self) -> Option<f64> {
        self.rhs
            .iter()
            .try_fold(0_f64, |norm, r| r.is_finite().then(|| norm.max(r.abs())))
    }

    // Full and modified Newton must accumulate the very same -F(x). On a
    // residual-only pass leave the CSC values intact for solve_csc's check
    // against the matrix that actually produced the numeric factors.
    fn stamp_direct<const JACOBIAN: bool>(
        &mut self,
        core: &Core,
        t: f64,
        x: &[f64],
        eq: Equation,
        arenas: Option<&mut osdi::Arenas>,
    ) -> Result<bool> {
        let Equation::Transient(k, history) = eq else {
            unreachable!("direct CSC requires a transient Newton stage");
        };
        if JACOBIAN {
            self.sparse.full_direct_solved = false;
            if let Some(state) = &mut self.condense {
                state.valid = false;
            }
            if core.large_limiter_bank()
                && core.pure_osdi_transient
                && !core.osdi05
                && !self.other_nonlinear
                && self.mode.analysis == Analysis::Tran
                && self.mode.limit
                && !self.mode.init
                && k.is_finite()
                && k > 0.
                && self
                    .native
                    .as_ref()
                    .is_some_and(|n| n.changed_columns().is_none() && !n.has_limit_correction())
            {
                self.used_probe_jacobian = true;
                return self.stamp_cached_jacobian(core, arenas.unwrap(), t, x, k, history);
            }
            self.invalidate_probe_jr();
        }
        // The cache evaluates the native law directly. TRAL probes must
        // instead check anchor regions and select the affine or exact law.
        let probe = !JACOBIAN
            && core.large_limiter_bank()
            && core.pure_osdi_transient
            && !core.osdi05
            && !self.other_nonlinear
            && self.mode.limit
            && !self.mode.init
            && self.native.as_ref().is_some_and(|n| {
                n.changed_columns().is_none()
                    && !n.has_limit_correction()
                    // After an endpoint only use an exact probe that can
                    // supply the next direct Jacobian on a clean decline.
                    && (n.generation.is_none()
                        || (self.jacobian_cache.is_some()
                            && core.probe_limits(self.fast_solve, self.condensed_probes).is_none()))
            });
        self.used_probe_residual = false;
        if !probe && self.use_fused() {
            return self.stamp_fused::<JACOBIAN>(core, t, x, k, history, arenas);
        }
        let native = self.native.as_mut().unwrap();
        let arenas = arenas.unwrap();
        if self.delta_plan.is_none() {
            self.delta_plan = Some(osdi::LinearDeltaPlan::new(
                native,
                &self.linear_terms,
                &self.rc,
            )?);
        }
        let plan = self.delta_plan.as_ref().unwrap();
        if probe {
            let cache = self.probe_cache.get_or_insert_with(|| {
                Box::new(circuit_probe::ProbeCache::new(
                    core,
                    arenas,
                    None,
                    self.fast_solve,
                    self.condensed_probes,
                ))
            });
            let declined = cache.evaluate(core, arenas, native, self.workers, t, x)?;
            // Capture displacement while the sums are valid. Rollback
            // invalidates them and the replacement stamp clears this flag.
            self.used_probe_residual = cache.had_displaced_hits() || declined;
            if declined {
                // The caller restores the pre-probe image before restamping.
                return Ok(true);
            }
        } else {
            if JACOBIAN {
                native.seed_delta(
                    plan,
                    &self.frozen_linear,
                    k,
                    core.gmin,
                    self.constant_devices.as_ref(),
                );
            }
            native.eval_stamp(
                t,
                x,
                self.mode,
                core.gmin,
                JACOBIAN,
                arenas,
                osdi::StampForm::SeededDelta(k),
            )?;
            if JACOBIAN {
                native.finish_delta(plan, k);
            }
        }
        // The Jacobian is complete. Only the history-dependent rows remain.
        native.delta_system::<false>(
            &mut self.rhs,
            plan,
            &self.frozen_linear,
            &core.q,
            x,
            (k, history),
        )?;
        Ok(native.limited)
    }

    // Waking a device consumes its first limited evaluation. Leave that
    // decision to fresh Newton if a speculative bias would leave the anchor.
    fn inside_chord_region(
        &self,
        circuit: &Circuit,
        x: &[f64],
        arenas: Option<&osdi::Arenas>,
    ) -> bool {
        let (Some(image), Some(config), Some(pool)) = (&self.chord_anchors, circuit.tral, arenas)
        else {
            return true;
        };
        image
            .anchors
            .iter()
            .zip(&*circuit.core.layouts)
            .zip(&pool.devices)
            .all(|((anchor, layout), arena)| {
                anchor.as_ref().is_some_and(|a| {
                    a.in_region(
                        x,
                        layout.rows(),
                        &arena.scatter().local_is_flow,
                        &mut [],
                        false,
                        config.rho_v,
                    )
                })
            })
    }

    fn restore_chord(
        &mut self,
        pool: &mut osdi::Arenas,
        image: Option<&crate::integrate::NativeImage>,
    ) -> Result<()> {
        // A declined chord wrote only the residual probe's sums.
        self.invalidate_residual_probe_only();
        match image {
            Some(image) => pool.restore(image),
            None => match &self.chord_base {
                Some(base) => self.limiter_rollback.restore(base, pool),
                None => self.native.as_ref().unwrap().restore_chord_history(pool),
            },
        }
    }

    fn try_chord(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        eq: Equation,
        arenas: Option<&mut osdi::Arenas>,
        previous: f64,
    ) -> Result<Option<(Vec<f64>, Metrics, f64)>> {
        let Equation::Transient(k, _) = eq else {
            return Ok(None);
        };
        let start = Instant::now();
        let assembly = crate::profiling::Stage::Assembly.enter();
        self.stamp_sources(circuit, t, eq);
        if !self.prepared.is_empty() {
            self.evaluate_devices(&circuit.core, t, x, self.workers, false)?;
        }
        match self.stamp_direct::<false>(&circuit.core, t, x, eq, arenas) {
            Err(e) if is_fatal_osdi_error(&e) => return Err(e),
            Err(_) | Ok(true) => return Ok(None),
            Ok(false) => {}
        }
        // Demand two orders of magnitude of contraction. This only chooses
        // a tangent. The usual update and unlimited residual tests still apply.
        let Some(norm) = self.residual_norm() else {
            return Ok(None);
        };
        // The predictor itself can leave an anchor's trust region. Rebuild
        // at this same iterate before solving with any newly active device.
        if self.native.as_ref().is_some_and(|n| !n.can_seed_chord()) || norm >= 0.01 * previous {
            return Ok(None);
        }
        drop(assembly);
        let elapsed = start.elapsed();
        let mut y = self.newton_scratch.take_iterate();
        let policy = self.chord_rank_policy();
        let Some(Ok(mut metrics)) = self.direct_solve(k, &mut y, policy) else {
            self.newton_scratch.recycle(y);
            return Ok(None);
        };
        metrics.assembly = elapsed;
        metrics.reused_factor = true;
        let tral = self
            .native
            .as_ref()
            .is_some_and(|n| n.changed_columns().is_some());
        // With condensation, relaxed rank checks or inline bypass, keep
        // entry probes inside the endpoint check radius. Standalone strict
        // sparse chords can still start a longer chain and test contraction.
        let tight_entry = previous == f64::INFINITY
            && (circuit.condense || self.fast_solve || circuit.osdi_bypass_config().is_some());
        for (v, &old) in y.iter_mut().zip(x) {
            // A zero TRAL correction must preserve a predictor's -0.0.
            if tral && *v == 0. {
                *v = old;
            } else {
                *v += old;
            }
            if !v.is_finite() || (tight_entry && (*v - old).abs() > 1e-4) {
                self.newton_scratch.recycle(y);
                return Ok(None);
            }
        }
        if metrics.sparse_fallback
            || circuit.newton_damping(x, &y, self, false) != 1.
            || self.limited
        {
            self.newton_scratch.recycle(y);
            return Ok(None);
        }
        #[cfg(any(test, feature = "profiling-counters"))]
        crate::profiling::count(|c| &mut c.chord_hits);
        Ok(Some((y, metrics, norm)))
    }

    // Chords and their defect estimates also require explicit fast mode.
    fn chord_rank_policy(&self) -> RankPolicy {
        if self.interior_full_newton && self.fast_solve {
            RankPolicy::InteriorNewton
        } else {
            RankPolicy::Strict
        }
    }

    // Estimate the charge defect with the last direct tangent, even for a
    // partially latent circuit. Never apply this correction to the candidate.
    // None means the tangent was unavailable or failed certification,
    // so there was no defect solve to count.
    fn check_defect(
        &mut self,
        eq: Equation,
        sample: &VerifiedBalance,
        y: &[f64],
        small: impl Fn(usize, f64, f64) -> bool,
    ) -> Option<bool> {
        self.check_defect_rows(eq, sample, y, small, false, None)
    }

    fn check_defect_rows(
        &mut self,
        eq: Equation,
        sample: &VerifiedBalance,
        y: &[f64],
        small: impl Fn(usize, f64, f64) -> bool,
        wake_latent: bool,
        dense: Option<&mut Factorization>,
    ) -> Option<bool> {
        let Equation::Transient(k, history) = eq else {
            return None;
        };
        // A second RHS on the same LU consumes or replaces its candidate.
        // Certify the correction that produced y before estimating the defect.
        if !self.certify_full_newton(eq) {
            return None;
        }
        let native = self.native.as_ref().unwrap();
        for (i, rhs) in self.rhs.iter_mut().enumerate() {
            let stored = k * (sample.builtin_charge[i] + native.q[i]);
            *rhs = history.get(i).copied().unwrap_or(0.) - stored - sample.flow[i];
        }
        let mut delta = self.newton_scratch.take_iterate();
        let policy = self.chord_rank_policy();
        let solved = if let Some(lu) = dense {
            let _solve = crate::profiling::Stage::Solve.enter();
            let result = lu.solve_checked_into(&self.matrix, &self.rhs, std::mem::take(&mut delta));
            Some(result.map(|(correction, metrics)| {
                delta = correction;
                metrics
            }))
        } else {
            self.direct_solve(k, &mut delta, policy)
        };
        let passes = |i: usize| small(i, delta[i], y[i]);
        let converged = solved
            .as_ref()
            .map(|result| result.is_ok() && (0..y.len()).all(passes));
        if wake_latent && converged != Some(true) {
            let native = self.native.as_mut().unwrap();
            if matches!(solved, Some(Ok(_))) {
                // Collect every failing row, including weak nodes whose
                // residuals passed KCL. Never inspect a partial solve.
                let wake_rows = &mut self.newton_scratch.wake_rows;
                wake_rows.clear();
                wake_rows.extend((0..y.len()).map(|i| !passes(i)));
                wake_failed_rows(native, wake_rows);
            } else {
                // No correction exists to localize. Let the native evaluator
                // compare its sampled and affine laws for a fresh tangent.
                if !native.wake_latent() {
                    native.wake_latent_on_rows(None);
                }
            }
        }
        self.newton_scratch.recycle(delta);
        converged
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
        defect_checked: bool,
    ) -> bool {
        // The residual visit can wake a latent device. In that case take a
        // full Newton step with the new tangent before accepting the state.
        let native = self.native.as_ref().unwrap();
        if native.limited || !native.can_check_chord() {
            return false;
        }
        // Certified TRAL already checked the very same RHS and tangent.
        // Otherwise use its correction path for both direct sparse
        // and condensed systems, including the exact CSC and k checks.
        let converged = if defect_checked {
            true
        } else if let Some(ok) = self.check_defect(eq, sample, y, small) {
            ok
        } else {
            return false;
        };
        self.timing.chord_solves += 1;
        #[cfg(any(test, feature = "profiling-counters"))]
        if converged {
            crate::profiling::count(|c| &mut c.chord_hits);
        }
        converged
    }

    /// Finish the checks deferred by the last direct correction. On any
    /// failure use checked solves for the remainder of this stage and let
    /// Newton continue, so that a singular tangent reports its own error.
    fn certify_full_newton(&mut self, eq: Equation) -> bool {
        let Some(lu) = self.sparse.sparse[0]
            .as_mut()
            .and_then(|lu| lu.factorization.sparse_numeric())
            .filter(|lu| lu.has_pending())
        else {
            return true;
        };
        let a = eq.matrix(&self.matrix, &self.projection, self.floating.as_ref());
        // This is deferred linear-solve work. Report it with the solve.
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let certified = matches!(
            lu.certify_pending(a, self.workers, RankPolicy::NonlinearNewton),
            Ok(true)
        );
        self.timing.lu_solve_time += start.elapsed();
        #[cfg(test)]
        let certified = self.certificates.record(certified);
        self.interior_full_newton &= certified;
        certified
    }

    // At the end of a decay a single subnormal rounding can exceed the
    // relative residual budget. Solve and verify the same system in larger
    // units, then bound the rounding of the actual transient state or delta.
    #[cold]
    fn retry_subnormal_transient(
        &mut self,
        eq: Equation,
        plan: &Backend,
    ) -> Option<(Vec<f64>, Metrics)> {
        let norm = self.residual_norm()?;
        if norm == 0. || norm >= crate::linear::ETA_FLOOR {
            return None;
        }
        let live = if self.direct_csc {
            let slots = Self::direct_csc_slots(&mut self.sparse, self.condense.as_deref());
            let values = Self::direct_csc_values(self.native.as_ref(), self.fused.as_ref());
            if slots.len() != self.matrix.nnz() || values.len() != slots.len() {
                return None;
            }
            let mut live = self.matrix.clone();
            for ((_, v), &slot) in live.entries_mut().iter_mut().zip(slots) {
                *v = *values.get(slot)?;
            }
            Some(live)
        } else {
            None
        };
        let (matrix, rhs) = self.system(eq);
        let a = live.as_ref().unwrap_or(matrix);
        if a.dim() != rhs.len() {
            return None;
        }
        let lift = 2_f64.powi(512);
        let lifted: Vec<_> = rhs.iter().map(|b| b * lift).collect();
        let mut lu = Factorization::with_workers(a, plan, self.workers).ok()?;
        let (mut y, mut metrics) = lu.solve(a, &lifted).ok()?;
        // Never cache the failed sparse factor for another history RHS.
        metrics.sparse_fallback |= lu.sparse_numeric().is_some();
        for v in &mut y {
            *v /= lift;
        }
        for (i, &b) in rhs.iter().enumerate() {
            let row = a.row(i);
            let (r, _, peak) = crate::linear::compensated_row(row.iter().copied(), &y, b);
            // Half a quantum each for the rounded unknown and product.
            let floor: f64 = row
                .iter()
                .filter(|&&(_, g)| g != 0.)
                .map(|&(_, g)| (0.5 * (g.abs() + 1.)).ceil() * f64::from_bits(1))
                .sum();
            if b.abs() / crate::linear::row_divisor(peak) >= f64::MIN_POSITIVE
                || !r.is_finite()
                || r.abs() > floor
                || r.abs() >= f64::MIN_POSITIVE
            {
                return None;
            }
        }
        Some((y, metrics))
    }

    fn solve_iteration(
        &mut self,
        eq: Equation,
        plan: &Backend,
        iteration: impl Into<Option<usize>>,
        nonlinear: bool,
        lu_mode: crate::SparseLuMode,
        factors: &mut Option<Factorization>,
    ) -> Result<(Vec<f64>, Metrics)> {
        let jump = matches!(eq, Equation::Jump(..));
        // A chord rollback restarts pivot selection, but must not restart
        // the window for skipping residual checks.
        let iteration = iteration.into();
        let iter = iteration.unwrap_or(0);
        let mut policy = eq.rank_policy(
            nonlinear,
            self.interior_full_newton && self.direct_csc,
            iteration,
        );
        // At |K| = 1 the windings share one flux. Go straight to the
        // differentiated constraints even if rounding sqrt(L1)*sqrt(L2)
        // would leave a spurious pivot in the charge projection.
        if jump && !self.projection.perfect_couplings.is_empty() {
            return Err(error("dependent winding fluxes"));
        }
        let a = eq.matrix(&self.matrix, &self.projection, self.floating.as_ref());
        let csc = self
            .direct_csc
            .then(|| Self::direct_csc_values(self.native.as_ref(), self.fused.as_ref()));
        let mut rank_check = None;
        if let (Some(state), Some(values), Equation::Transient(k, _)) =
            (&mut self.condense, csc, eq)
        {
            if state.active() {
                let mut y = self.newton_scratch.take_iterate();
                let system = condense::System {
                    matrix: a,
                    values,
                    rhs: &self.rhs,
                    workers: self.workers,
                };
                let stamp = condense::Stamp {
                    k,
                    iter,
                    mode: lu_mode,
                    limited: self.limited,
                    calls: &mut self.lu_calls,
                };
                match state.try_iteration(system, stamp, &mut y, policy, &mut self.timing) {
                    condense::Iteration::Solved(metrics) => return Ok((y, metrics)),
                    condense::Iteration::Fallback => {}
                    condense::Iteration::VerifyRank => rank_check = Some(values),
                }
                self.newton_scratch.recycle(y);
            }
        } else if !self.direct_csc {
            // A time-varying linear stamp can decline direct assembly.
            if let Some(mut state) = self.condense.take() {
                state.flush_lu_updates(&mut self.sparse.lu_updates);
            }
        }
        // Positive transient coefficients always use the same frozen
        // pattern (including the floating-row projection). Keep linear
        // numeric matching separate from nonlinear symbolic matching.
        let ordered = self.sparse.ordered.is_some() && eq.positive_transient();
        let linear_sparse = !nonlinear
            && !ordered
            && matches!(eq, Equation::Transient(k, _) if k > 0.)
            && lu_mode == crate::SparseLuMode::CrossStageRefactor
            && (a.dim() > DENSE_MAX || matches!(plan, Backend::Sparse))
            && !requires_numeric_dispatch(plan, a);
        let sparse = self.use_cached_sparse(a, plan, nonlinear || ordered, jump);
        let refresh_linear = linear_sparse && self.sparse.take_linear_refresh();
        let cache = &mut self.sparse.sparse[usize::from(jump)];
        let auxiliary = self.sparse.ordered.is_some() && !ordered;
        let (cache, linear_lu, order) = match &mut self.sparse.ordered {
            Some(o) if auxiliary => (if jump { cache } else { &mut o.dc }, &mut o.linear_lu, None),
            order => (cache, &mut self.sparse.linear_lu, order.as_deref()),
        };
        // On the first iteration re-run dispatch for patterns where the star
        // or Schur decision depends on numerical values. A speculative solve
        // may previously have selected a sparse fallback for the same pattern.
        let dispatch_again = sparse && iter == 0 && requires_numeric_dispatch(plan, a);
        // A dense retry can promote the normal pattern mid-stage. Like a
        // new jump pattern, it needs symbolic analysis and fresh pivots.
        let new_pattern = cache.is_none()
            || (ordered && cache.as_ref().is_some_and(|c| &c.backend != plan));
        if sparse && (jump || new_pattern) && !requires_numeric_dispatch(plan, a) {
            if let Some(order) = order {
                CachedNewtonLu::prepare(cache, a, plan, self.workers, order.plan(a))?;
            } else {
                CachedNewtonLu::prepare(cache, a, plan, self.workers, &Default::default())?;
            }
        }
        if linear_sparse {
            // Keep the schedule through failed trials. Loading a failed stamp
            // invalidates the numeric factor, including for exact stamp hits.
            if let Some(cached) = cache.as_mut().filter(|c| &c.backend == plan) {
                let factor = cached.factorization.sparse_numeric().unwrap();
                factor.set_workers(self.workers);
                // A switch change or rollback can change G even at fixed k.
                let reused = !refresh_linear && factor.same_values(a);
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
                    let result = cached.factorization.solve_into(
                        a,
                        &self.rhs,
                        self.newton_scratch.take_iterate(),
                    );
                    self.timing.lu_solve_time += start.elapsed();
                    let (x, mut metrics) = result.inspect_err(|_| {
                        cached
                            .factorization
                            .sparse_numeric()
                            .unwrap()
                            .invalidate_numeric();
                    })?;
                    metrics.reused_factor = reused;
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
                // A latent network often changes only the history RHS.
                // Compare the complete stamp, including kC and any switches.
                // Preserve the forced pivot search on iteration four.
                let reused = cross_stage
                    && !self.limited
                    && matches!((eq, csc), (Equation::Transient(k, _), Some(v))
                        if factor.reuse_stage(k, v, iter));
                if cached.frozen_pattern
                    && matches!(eq, Equation::Dc(_))
                    && lu_mode == crate::SparseLuMode::CrossStageRefactor
                {
                    let _stage = crate::profiling::Stage::Refactor.enter();
                    CachedNewtonLu::enter_dc_stage(factor, a, iter)?;
                    self.timing.lu_refactor_time += start.elapsed();
                } else if cross_stage && !reused {
                    let _stage = crate::profiling::Stage::Refactor.enter();
                    let active = self.native.as_ref().and_then(|n| n.changed_columns());
                    // Consecutive Trap half steps often share k but differ
                    // in the MOS tangent. Compare the assembled columns and
                    // recertify entry pivots before reusing any of the LU.
                    let compare = iter != 0 || self.compare_entry_columns
                        || matches!(eq, Equation::Transient(k, _) if factor.same_coefficient(k));
                    if let (Equation::Transient(k, _), Some(values), None, true) =
                        (eq, csc, active, compare)
                    {
                        factor.update_jacobian(k, values, iter)?;
                    } else {
                        // A full factor may predate intervening reduced solves.
                        let columns = active.filter(|_| {
                            iter > 0 && !self.other_nonlinear && self.condense.is_none()
                        });
                        factor.update_stage(a, csc, iter, columns)?;
                    }
                    self.timing.lu_refactor_time += start.elapsed();
                } else if !cross_stage && (iter == 0 || new_pattern || self.condense.is_some()) {
                    let _stage = crate::profiling::Stage::Factor.enter();
                    if let Some(v) = csc {
                        factor.factor_csc(v)?;
                    } else {
                        factor.factor(a)?;
                    }
                    self.timing.lu_factor_time += start.elapsed();
                } else if !cross_stage {
                    let _stage = crate::profiling::Stage::Refactor.enter();
                    if let Some(v) = csc {
                        factor.refactor_csc(v)?;
                    } else {
                        factor.refactor(a)?;
                    }
                    self.timing.lu_refactor_time += start.elapsed();
                }
                // Let the full factorization report singular pivots first.
                // Even if it succeeds, a zero Newton correction cannot prove
                // uniqueness after cancellation in the reduced system.
                if let Some(values) = rank_check {
                    // Rank verification is the boundary available here for
                    // the block inverse 1-norm estimate.
                    let _rank = crate::profiling::Other::InverseNorm1.enter();
                    crate::linear::verify_csc_rank(a, factor.csr_to_csc(), values)?;
                    policy = RankPolicy::Strict;
                }
                if let (false, Equation::Transient(k, _), Some(v)) = (reused, eq, csc) {
                    factor.record_stage(k, v);
                }
                cached.record_update(before, &mut self.lu_calls, a.dim());
                let start = Instant::now();
                let _stage = crate::profiling::Stage::Solve.enter();
                let mut y = self.newton_scratch.take_iterate();
                let result = if let Some(values) = csc {
                    cached
                        .solve_full_csc(a, values, &self.rhs, self.workers, &mut y, policy)
                        .map(|mut metrics| {
                            metrics.reused_factor = reused;
                            (y, metrics)
                        })
                } else {
                    cached
                        .factorization
                        .solve_checked_with_policy(a, &self.rhs, y, policy)
                };
                self.timing.lu_solve_time += start.elapsed();
                if !auxiliary {
                    self.sparse.full_direct_solved = csc.is_some() && result.is_ok();
                }
                return result;
            }
        }
        // Dense and partitioned linear transients and source sweeps share the exact
        // stamp cache. Exclude floating projections (different pattern),
        // driven bridge replay and all RHS-dependent sparse retries.
        let cached_tran = matches!(eq, Equation::Transient(k, _) if k > 0.)
            && matches!(plan, Backend::Auto)
            && (a.dim() <= DENSE_MAX || crate::linear::partition_candidate(plan, a))
            && self.floating.is_none()
            && lu_mode == crate::SparseLuMode::CrossStageRefactor;
        let cache_linear = !nonlinear
            && self.drivers.is_empty()
            && (cached_tran
                || matches!(eq, Equation::Dc(terms) if terms.swept.is_some() && terms.clean()));
        if let Some(mut previous) = linear_lu.take() {
            if cache_linear && previous.matches(a, plan, self.workers) {
                let start = Instant::now();
                let _stage = crate::profiling::Stage::Solve.enter();
                let result = previous.lu.factorization.solve_checked_into(
                    a,
                    &self.rhs,
                    self.newton_scratch.take_iterate(),
                );
                self.timing.lu_solve_time += start.elapsed();
                if let Ok((x, mut metrics)) = result {
                    metrics.reused_factor = true;
                    *linear_lu = Some(previous);
                    return Ok((x, metrics));
                }
                // Repeat ordinary dispatch, including its sparse retry.
            } else if cache_linear && &previous.lu.backend == plan
                && crate::linear::partition_candidate(plan, a)
            {
                let start = Instant::now();
                let _stage = crate::profiling::Stage::Refactor.enter();
                *factors = previous.lu.factorization.refactor_auto(a, 0, self.workers);
                self.timing.lu_refactor_time += start.elapsed();
            }
        }
        // A nonlinear DC stage owns its factors for just this Newton loop.
        // Restamp and refactor even when the last row order still works.
        if nonlinear && matches!(eq, Equation::Dc(_)) {
            if let Some(previous) = factors.take() {
                let start = Instant::now();
                let _stage = crate::profiling::Stage::Refactor.enter();
                *factors = previous.refactor_dense_dc(a, self.native.is_some());
                self.timing.lu_refactor_time += start.elapsed();
            }
        }
        // A frozen normal stamp can reuse the same cuts and local CSC
        // schedules even when the coefficients and history both change.
        let cache_partition = nonlinear && crate::linear::partition_candidate(plan, a)
            && matches!(eq, Equation::Dc(_) | Equation::Transient(..))
            && self.floating.is_none();
        if cache_partition && factors.is_none() {
            if let Some(previous) = self.sparse.partition_lu.take() {
                if iter != 0 || lu_mode == crate::SparseLuMode::CrossStageRefactor {
                    let start = Instant::now();
                    let _stage = crate::profiling::Stage::Refactor.enter();
                    *factors = previous.factorization.refactor_auto(a, iter, self.workers);
                    self.timing.lu_refactor_time += start.elapsed();
                }
            }
        }
        let fresh = factors.is_none();
        if fresh {
            let start = Instant::now();
            let _stage = crate::profiling::Stage::Factor.enter();
            *factors = Some(Factorization::with_dense_scratch(
                a,
                plan,
                self.workers,
                self.native.is_some(),
                &mut self.newton_scratch.dc_dense,
            )?);
            self.timing.lu_factor_time += start.elapsed();
        }
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let fact = factors.as_mut().unwrap();
        let dense = fact.is_dense();
        // Dense nonlinear DC reuses the storage but refactors the tangent.
        // A shared linear stage with an existing factor only solves a new RHS.
        if dense && (fresh || (nonlinear && matches!(eq, Equation::Dc(_)))) {
            self.other_factorizations += 1;
        }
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
                    let result = candidate
                        .solve_checked_with_policy(a, &self.rhs, Vec::new(), policy)
                        .or_else(|_| {
                            self.timing.dense_fallbacks += 1;
                            retry.solve_with_policy(a, &self.rhs, policy)
                        });
                    // A cached retry must leave the same guarded alternative
                    // available as a freshly factored one.
                    let result = if replay.is_some() {
                        result.or_else(|e| {
                            fact.solve_checked_with_policy(a, &self.rhs, Vec::new(), policy)
                                .map_err(|_| e)
                        })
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
            match candidate.solve_with_policy(a, &self.rhs, policy) {
                Ok(solution) => {
                    *fact = candidate;
                    solution
                }
                Err(e) => fact
                    .solve_checked_with_policy(a, &self.rhs, Vec::new(), policy)
                    .map_err(|_| e)?,
            }
        } else if matches!(eq, Equation::Transient(..)) || eq.perturb().swept.is_some() {
            fact.solve_into_with_policy(a, &self.rhs, self.newton_scratch.take_iterate(), policy)?
        } else {
            fact.solve_with_policy(a, &self.rhs, policy)?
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
            self.sparse.dense_promoted[usize::from(jump)] = nonlinear && !driven;
        }
        // Include uncached linear stages in the cost of full factorization.
        // A second TR-BDF2 solve may already have the first stage's factor.
        if fresh && (nonlinear || matches!(eq, Equation::Transient(..))) {
            if let Some(num) = fact.sparse_numeric() {
                self.lu_calls.0 += num.stats().factor_calls;
            }
        }
        // A solve-time fallback may depend on this RHS. Never make it
        // the starting factorization for another source value.
        if cache_partition && fact.cacheable_auto() && !solution.1.sparse_fallback {
            if !fresh {
                self.lu_calls.1 += 1;
            } else if fact.sparse_numeric().is_none() {
                self.lu_calls.0 += 1;
            }
            self.sparse.partition_lu = Some(Box::new(CachedNewtonLu {
                factorization: factors.take().unwrap(),
                backend: plan.clone(),
                frozen_pattern: true,
                updates: LuUpdates::default(),
            }));
        } else if cache_linear && !solution.1.sparse_fallback {
            *linear_lu = Some(Box::new(CachedLinearLu {
                values: fact
                    .sparse_numeric()
                    .is_none()
                    .then(|| a.value_bits().collect()),
                workers: self.workers,
                lu: CachedNewtonLu {
                    factorization: factors.take().unwrap(),
                    backend: plan.clone(),
                    frozen_pattern: false,
                    updates: LuUpdates::default(),
                },
            }));
        } else if nonlinear && dense_retry && !driven && !requires_numeric_dispatch(plan, a) {
            // The retry scales by this stamp's values. Prepare the same
            // unit-scaled symbolic plan as a restart on the next iteration.
            *factors = None;
            if let Some(mut old) = cache.take() {
                old.flush_updates(&mut self.sparse.lu_updates);
            }
        } else if linear_sparse || sparse || (nonlinear && dense_retry) {
            let mut fact = factors.take().unwrap();
            // The fallback belongs to this solve, not to future refactors.
            if dense_retry && !driven {
                fact.metrics.sparse_fallback = false;
            }
            if let Some(old) = cache {
                old.flush_updates(&mut self.sparse.lu_updates);
            }
            *cache = if fact.sparse_numeric().is_some() {
                Some(CachedNewtonLu {
                    factorization: fact,
                    backend: plan.clone(),
                    frozen_pattern: linear_sparse,
                    updates: LuUpdates::default(),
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
            DiodeInstance::Foundry {
                pins, junctions, ..
            } => junctions
                .clone()
                .next()
                .map_or(pins[0], |j| self.core.devices[j].0.nodes()[0]),
        }
    }

    fn resistor_flicker(&self, i: usize, bias: &[f64]) -> PowerLaw {
        let Some(model) = self.core.resistor_models.get(&i) else {
            return PowerLaw::default();
        };
        let (p, n, r) = self.core.resistors[i];
        if let Some(&row) = self.core.resistor_branches.get(&i) {
            let mut law = model.flicker(bias[row.0]);
            law.pwr *= r * r;
            law
        } else {
            model.flicker((voltage(bias, p) - voltage(bias, n)) / r)
        }
    }

    fn resistor_noise(&self, i: usize) -> (Node, Node, f64) {
        let (p, n, r) = self.core.resistors[i];
        let kelvin = self
            .core
            .resistor_temperatures
            .get(&i)
            .copied()
            .unwrap_or(self.core.temperature);
        // An active one-port has no passive Johnson noise contribution.
        if r <= 0.
            || self
                .core
                .resistor_models
                .get(&i)
                .is_some_and(|m| !m.enabled)
        {
            return (p, n, 0.);
        }
        let thermal = |r| crate::device::thermal_noise(kelvin, r);
        if let Some(&row) = self.core.resistor_branches.get(&i) {
            // Series voltage noise (4 kT R) drives the KVL row.
            (row, GROUND, thermal(1.) * r)
        } else {
            (p, n, thermal(r))
        }
    }

    /// Independent one-sided white densities at the instantaneous bias.
    /// KCL sources have units A²/Hz and series KVL sources V²/Hz.
    pub fn diode_white_noise(
        &self,
        index: usize,
        bias: &[f64],
    ) -> impl Iterator<Item = (Node, Node, f64)> {
        let thermal = |i| self.resistor_noise(i);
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
    fn projected_junction(&self, prepared: &[PreparedDevice]) -> Option<usize> {
        self.charge_device.filter(|&i| prepared[i].rows == [self.p, self.n])
    }

    fn current(&self, bias: &[f64]) -> f64 {
        self.operating_point(bias).1
    }

    fn operating_point(&self, bias: &[f64]) -> (f64, f64, f64) {
        let v = voltage(bias, self.p) - voltage(bias, self.n);
        self.tangent(v)
    }

    fn tangent(&self, v: f64) -> (f64, f64, f64) {
        let (_, i, g) = crate::device::junction_tangent(
            v,
            self.unit_isat,
            self.vt,
            self.breakdown,
            self.level_one,
        );
        (v, self.copies * i, self.copies * g)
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
    pub(crate) fn lumped_channels(&self) -> &[crate::passive::Channel] {
        &self.core.lumped_channels
    }
    pub(crate) fn residual_row(&self, row: Node) -> Node {
        self.core.representative(row)
    }
    pub(crate) fn dc_clamps(&self) -> &[Node] {
        self.active_clamps.as_deref().unwrap_or(&self.core.ic_nodes)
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
            .map(|(name, _)| name.to_owned())
            .or_else(|| {
                self.osdi_node_name(index)
                    .map(|name| format!("{name}[{index}]"))
            })
            .unwrap_or_else(|| format!("row[{index}]"))
    }
    pub fn osdi_node_name(&self, index: usize) -> Option<&str> {
        self.core.layouts.iter().find_map(|l| l.node_name(index))
    }
    /// Native terminal voltages without native charge history. A static
    /// output law can jump within a dense step, even with an external load.
    pub fn algebraic_osdi_pins(&self) -> &[bool] {
        if self.core.recipes.is_empty() {
            return &[];
        }
        self.core.plans.algebraic_osdi_pins.get_or_init(|| {
            let mut pins = vec![false; self.core.init.len()];
            for (recipe, _) in self.core.recipes.iter() {
                for &pin in recipe.terminals.iter() {
                    if pin != zams_osdi::abi::GROUND {
                        pins[pin as usize] = !self.core.native_storage[pin as usize];
                    }
                }
            }
            // Retain smooth extrema on independent ground-referenced inputs.
            for law in self.core.kvl.iter().filter(|law| law.source.is_some()) {
                let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
                if p != n && (p == GROUND || n == GROUND) {
                    pins[p.min(n).0] = false;
                }
            }
            pins
        })
    }
    pub fn is_osdi_flow_unknown(&self, index: usize) -> bool {
        self.core.layouts.iter().any(|l| l.has_flow_row(index))
    }
    /// Resolve a voltage probe to an MNA row without registering a probe
    /// or pinning a node for future reductions. Ground has no matrix row.
    pub fn inspect_node_index(&self, name: &str) -> Option<usize> {
        let node = resolve_probe(&self.core.names, name)?;
        if node == GROUND || self.evolution.as_ref().is_some_and(|m| m.replaced[node.0]) {
            return None;
        }
        Some(node.0)
    }

    pub fn node(&self, name: &str) -> Option<Node> {
        if name == "0" || name.eq_ignore_ascii_case("gnd") {
            Some(GROUND)
        } else {
            self.observe_node(self.core.names.get(&name.to_ascii_lowercase()).copied())
        }
    }
    /// Resolve a probe as a hierarchy path, then as a literal top-level identifier.
    pub fn probe_node(&self, name: &str) -> Option<Node> {
        self.observe_node(resolve_probe(&self.core.names, name))
    }
    /// Bound only the extrapolation used to seed Newton. Scale the direction
    /// uniformly so a large common update cannot distort a junction voltage.
    pub(crate) fn extrapolation_ratio(
        &self,
        mut ratio: f64,
        change: impl Fn(usize) -> f64 + Copy,
    ) -> f64 {
        let junctions = self
            .core
            .plans
            .junctions
            .get_or_init(|| JunctionRows::bind(&self.core));
        let mut start = 0;
        for &end in &junctions.ends {
            let (mut lo, mut hi) = (0_f64, 0_f64);
            for &i in &junctions.rows[start..end] {
                let delta = change(i);
                lo = lo.min(delta);
                hi = hi.max(delta);
            }
            start = end;
            let dv = hi - lo;
            if ratio * dv > JUNCTION_STEP {
                ratio = JUNCTION_STEP / dv;
            }
        }
        self.thermal_prediction_ratio(ratio, change)
    }

    fn thermal_prediction_ratio(&self, mut ratio: f64, change: impl Fn(usize) -> f64) -> f64 {
        for &i in &self.core.temperature_rows {
            let dt = change(i).abs();
            if ratio * dt > THERMAL_TRUST_RADIUS {
                ratio = THERMAL_TRUST_RADIUS / dt;
            }
        }
        ratio
    }

    pub(crate) fn limit_prediction(&self, base: &[f64], guess: &mut [f64], range: PredictionRange) {
        let change = |i: usize| guess[i] - base[i];
        let ratio = if range.within_limit() {
            self.thermal_prediction_ratio(1., change)
        } else {
            self.extrapolation_ratio(1., change)
        };
        if ratio < 1. {
            let limit = |dst: &mut [f64], src: &[f64]| {
                for (y, &x) in dst.iter_mut().zip(src) {
                    *y = x + ratio * (*y - x);
                }
            };
            if let Some(spans) = self.active_spans() {
                for r in spans {
                    limit(&mut guess[r.clone()], &base[r.clone()]);
                }
            } else {
                limit(guess, base);
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn extrapolate(&self, base: &[f64], prior: &[f64], ratio: f64) -> Vec<f64> {
        let mut guess = Vec::new();
        self.extrapolate_into(base, prior, ratio, &mut guess);
        guess
    }

    pub(crate) fn extrapolate_into(
        &self,
        base: &[f64],
        prior: &[f64],
        ratio: f64,
        guess: &mut Vec<f64>,
    ) {
        let ratio = self.extrapolation_ratio(ratio, |i| base[i] - prior[i]);
        if self.evolution.is_some() {
            self.fill_active(guess, |i| base[i] + ratio * (base[i] - prior[i]));
        } else {
            guess.clear();
            guess.extend(base.iter().zip(prior).map(|(a, b)| a + ratio * (a - b)));
        }
    }

    #[inline]
    pub(crate) fn state_atol(&self, row: usize, electrical: f64) -> f64 {
        if self.core.thermal[row] {
            THERMAL_X_ATOL
        } else {
            electrical
        }
    }

    pub(crate) fn derivative(&self, row: usize) -> Option<&Derivative> {
        let pairs = &self.core.q.derivatives;
        pairs
            .binary_search_by_key(&row, |d| d.rate.0)
            .ok()
            .map(|k| &pairs[k])
    }

    // A BE rate is an interval average. Bound its contribution to the
    // KCL change, then convert that current to a terminal voltage through
    // the linear load. Without a conductance there is no such bound.
    pub(crate) fn derivative_voltage_change(&self, row: usize, first: &[f64], mid: &[f64]) -> f64 {
        let q = &self.core.q;
        let Some(indices) = q.derivative_outputs.get(&row) else {
            return 0.;
        };
        let g = self.core.g.get(row, row);
        if g <= 0. || self.source_branch(row) {
            return 0.;
        }
        let current: f64 = indices
            .iter()
            .map(|&index| {
                let d = q.derivatives[index];
                let i = d.rate.0;
                d.gain * (mid[i] - first[i]).abs()
            })
            .sum();
        current / g
    }

    // Both the interpolation and storage checks see the argument in
    // column z. Its absolute allowance belongs to the charge in row y.
    #[inline]
    pub(crate) fn interpolation_atol(&self, column: usize, vntol: f64) -> f64 {
        let pairs = &self.core.q.derivatives;
        if let Ok(k) = pairs.binary_search_by_key(&column, |d| d.state.0) {
            if pairs[k].gain == 0. {
                return f64::INFINITY;
            }
            return self.absolute_charge_tolerance(pairs[k].rate.0);
        }
        self.state_atol(column, vntol)
    }

    // Storage Jacobian columns may differentiate flux with respect to a
    // branch current (including mutual inductance), not a node voltage.
    #[inline]
    pub(crate) fn storage_state_atol(&self, column: usize, vntol: f64) -> f64 {
        if self.source_branch(column) {
            self.current_tolerance()
        } else {
            self.interpolation_atol(column, vntol)
        }
    }
    fn residual_atol(&self, row: usize, electrical: f64) -> f64 {
        if self.core.thermal[row] {
            THERMAL_F_ATOL
        } else {
            electrical
        }
    }
    // A native V contribution solves for a current, but the constraint
    // on that row is in volts. Keep DC's separate strict residual budget.
    fn transient_residual_atol(&self, row: usize) -> f64 {
        if self.core.native_voltage_rows.get(row) == Some(&true) {
            self.core.tolerances[2]
        } else {
            self.residual_atol(row, self.current_tolerance())
        }
    }
    pub(crate) fn flow_atol(&self, row: usize) -> f64 {
        if let Some(d) = self.derivative(row) {
            if d.gain == 0. {
                return f64::INFINITY;
            }
            let flow = if d.flux {
                self.core.flux_rate_atol
            } else {
                self.current_tolerance()
            };
            return flow / d.gain;
        }
        // Inductor branches are allocated in row order. Their flux rate
        // is a voltage, even though the state used in dQ/dx is a current.
        if self.core.is_inductor_row(row) {
            self.core.flux_rate_atol
        } else {
            self.transient_residual_atol(row)
        }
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
    // Shooting integrates stage currents to recover slow-mode charge drift.
    // Native device residuals at ordinary transient accuracy can dominate
    // this integral even when the strobe voltages already repeat.
    pub(crate) fn tighten_shooting_stages(&mut self) {
        if self.core.traits.osdi {
            // Tightening ABSTOL can expose the rounding of a supply drop
            // on the load side too. In nodal KCL the drop is multiplied by
            // G. An explicit series current instead leaves Vp - Vn - R*I
            // in its own KVL row. Keep both local to this shooting replay.
            let mut wires = WireDrops::new();
            for &(rail, pad, g) in self.rail_feeds().values().flatten() {
                wires.entry(pad).or_default().push((rail, pad, g));
            }
            for (&index, &row) in &self.core.resistor_branches {
                let (p, n, r) = self.core.resistors[index];
                if r > 0. && p != GROUND && n != GROUND {
                    wires.entry(row.0).or_default().push((p.0, n.0, 1.));
                }
            }
            let core = Arc::make_mut(&mut self.core);
            for (v, limit) in core.tolerances.iter_mut().zip([1e-8, 1e-16, 1e-12]) {
                *v = v.min(limit);
            }
            // ABSTOL and VNTOL select the transient row pattern. Keep a
            // replay's projection and factors separate if that choice flips.
            let previous = core.plans.weak_floating_return.take();
            let rebuild = previous.is_some_and(|old| old != core.projects_floating_kcl());
            if rebuild {
                core.retire_plans();
            }
            core.plans.shooting_wires = wires;
            if rebuild {
                let workers = self.workspace.lock().unwrap().workers;
                self.workspace = self.fresh_workspace();
                self.set_osdi_workers(workers);
            }
        }
    }

    /// Effective Newton tolerances in RELTOL, ABSTOL, VNTOL order.
    pub fn newton_tolerances(&self) -> [f64; 3] {
        self.core.tolerances
    }
    pub(crate) fn current_tolerance(&self) -> f64 {
        self.core.tolerances[1]
    }
    pub fn branch(&self, name: &str) -> Option<Node> {
        resolve_branch(&self.core.branches, name)
    }

    // A series stamp moves the noise injection to KVL, but power and
    // voltage measurements still refer to the physical resistor pins.
    pub(crate) fn named_resistor(&self, name: &str) -> Option<(Node, Node, f64, Option<Node>)> {
        self.core.sens_devices.iter().find_map(|(key, device)| match device {
            sens::Device::Resistor(i, ..) if key.eq_ignore_ascii_case(name) => {
                let (p, n, r) = self.core.resistors[*i];
                Some((p, n, r, self.core.resistor_branches.get(i).copied()))
            }
            _ => None,
        })
    }

    pub(crate) fn stiff_currents(&self) -> BTreeMap<(Node, Node, u64), Node> {
        self.core
            .resistor_branches
            .iter()
            .map(|(&i, &row)| {
                let (p, n, r) = self.core.resistors[i];
                ((p, n, r.to_bits()), row)
            })
            .collect()
    }

    /// Effective SPICE resistance and the current row of a series stamp.
    /// Recover jumper currents directly since Vp - Vn can round to zero.
    pub fn spice_resistor_probe(&self, p: Node, n: Node, r: f64) -> (f64, Option<Node>) {
        let row = if r.abs() <= CircuitBuilder::DC_SERIES_LIMIT {
            self.core
                .resistor_branches
                .iter()
                .find_map(|(&i, &row)| (self.core.resistors[i] == (p, n, r)).then_some(row))
        } else {
            None
        };
        (r, row)
    }

    /// Extract the fixed R/C stamps without sampling devices or touching the
    /// solver workspace. Only builder-owned R/C records and numerical shunts
    /// prove a constant law. A controlled source can look like a resistor in G. A
    /// time-varying or nonlinear device can have a constant tangent at one bias.
    pub fn passive_linear_decomposition(&self) -> PassiveLinearDecomposition {
        let core = &self.core;
        let mut g_lin = Vec::with_capacity(core.resistors.len());
        let mut c_lin = Vec::with_capacity(core.capacitors.len());
        let emit = |out: &mut Vec<_>, (row, col, value): (Node, Node, f64)| {
            // Ideal contacts merge residual rows but retain the original columns.
            let row = core.representative(row);
            if row != GROUND && col != GROUND && value != 0. {
                out.push((row.0, col.0, value));
            }
        };
        for (index, &(p, n, r)) in core.resistors.iter().enumerate() {
            if let Some(&b) = core.resistor_branches.get(&index) {
                // Stiff links use a branch current and Vp - Vn - R I = 0.
                for term in [(p, b, 1.), (n, b, -1.), (b, p, 1.), (b, n, -1.), (b, b, -r)] {
                    emit(&mut g_lin, term);
                }
            } else if p != n {
                for term in CircuitBuilder::quad(p, n, p, n, r.recip()) {
                    emit(&mut g_lin, term);
                }
            }
        }
        // Replay the builder's exact post-resistor stamps. Never infer ownership
        // from the shape of a VCCS or the value of an assembled diagonal.
        for &(node, _, _, _, g) in &core.linear_branches[core.numerical_shunts.clone()] {
            emit(&mut g_lin, (node, node, g));
        }
        for &(p, n, c) in &core.capacitors {
            for term in CircuitBuilder::quad(p, n, p, n, c) {
                emit(&mut c_lin, term);
            }
        }
        let voltage_sources = core.kvl.iter().filter(|law| law.source.is_some()).count();
        PassiveLinearDecomposition {
            g_lin,
            c_lin,
            active: ActiveStampSummary {
                osdi_instances: core.layouts.len(),
                diodes: core.diode_instances.len(),
                devices: core.devices.len(),
                voltage_sources,
                current_sources: core.sources.len() - voltage_sources + core.smooth.len(),
                controlled_sources: core.controlled_sources,
                inductors: core.inductors.len(),
                switches: self.switches.len(),
                drivers: self.drivers.len(),
                norton_ports: core.norton_ports.len(),
                transmission_lines: core.tlines.len(),
                delay_taps: core.delay_taps.len(),
                channels: self.channels.len(),
                shorts: core.shorts.len(),
            },
        }
    }

    /// Raw MNA residual and charge Jacobians at an unlimited bias point.
    pub fn jacobians(&self, t: f64, x: &[f64]) -> Result<(Matrix, Matrix)> {
        self.bias_jacobians(t, x, Analysis::Dc, None, None)
    }

    /// Small-signal Jacobians with native models evaluated in OSDI AC mode.
    pub fn ac_jacobians(&self, t: f64, x: &[f64]) -> Result<(Matrix, Matrix)> {
        self.reject_bjt_delay()?;
        self.reject_osdi_delay()?;
        self.bias_jacobians(t, x, Analysis::Ac, None, None)
    }

    pub(crate) fn reject_bjt_delay(&self) -> Result<()> {
        if self.core.bjts.iter().any(|b| b.excess_delay() != 0.) {
            return Err(error(
                "BJT PTF excess phase is supported only in DC and small-signal frequency sweeps",
            ));
        }
        Ok(())
    }

    pub(crate) fn reject_osdi_delay(&self) -> Result<()> {
        if self.core.osdi_absdelay {
            return Err(error("OSDI absdelay is unsupported in this analysis"));
        }
        Ok(())
    }

    /// Unlimited flow and charge Jacobians with transient device laws.
    pub fn transient_jacobians(&self, t: f64, x: &[f64]) -> Result<(Matrix, Matrix)> {
        self.bias_jacobians(t, x, Analysis::Tran, None, None)
    }

    // The periodic LTE worker evaluates both endpoints without bypass.
    pub(crate) fn transient_probe_jacobians(
        &self,
        t: f64,
        x: &[f64],
        private_scale: &mut [Option<f64>],
    ) -> Result<(Matrix, Matrix)> {
        self.bias_jacobians(t, x, Analysis::Tran, Some(private_scale), None)
    }

    // Restamp the same unlimited post-jump equations used by jump_with_charge.
    // The target charge only enters the RHS, so zero is sufficient for P.
    pub(crate) fn jump_linearization(&self, t: f64, x: &[f64]) -> Result<(Matrix, Vec<usize>)> {
        let mut w = self.workspace.lock().unwrap();
        w.mode = EvalMode::SAMPLE;
        w.stamp(
            self,
            t,
            x,
            Equation::Jump(JumpCharge::fixed(&vec![0.; x.len()]), &[]),
        );
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        Ok((
            w.projection.matrix.clone(),
            w.projection.differential.clone(),
        ))
    }

    pub(crate) fn projects_floating_kcl(&self) -> bool {
        self.core.projects_floating_kcl()
    }

    // Every internal capacitor contributes equal and opposite currents.
    // Enforce that identity before summing KCL: even an exact sum of the
    // rounded terminal histories can leave a spurious common-mode current.
    // External injections survive once, without a trapezoidal weight.
    pub(crate) fn project_floating_history(&self, history: &mut [f64], current: &[f64]) {
        if !history.is_empty() && self.projects_floating_kcl() {
            for group in self.core.projection_groups(true) {
                history[group[0]] = if current.is_empty() {
                    0.
                } else {
                    summed_kcl(group, current, &[])
                };
            }
        }
    }

    // Basis for the kernel of a lumped C matrix. Each floating capacitor
    // component has one common voltage and one summed KCL. Grounded components
    // and inductor currents have zero instantaneous response. Leave voltage
    // source branches in G so their KVL equations still constrain this basis.
    pub(crate) fn high_frequency_nodes(&self) -> Option<Vec<Node>> {
        let core = &self.core;
        // Signed stamps can cancel or leave null modes invisible to connectivity.
        if core.has_negative_capacitance
            || core.traits.nl_charge
            || core.q.has_diffusion
            || !core.shorts.is_empty()
        {
            return None;
        }
        let n = core.init.len();
        // A self-edge retains singletons in floating_caps. A flux row
        // has the same zero direct term as a grounded voltage component.
        let mut edges: Vec<_> = (0..n).map(|i| (Node(i), Node(i))).collect();
        edges.extend(
            core.capacitors
                .iter()
                .filter_map(|&(p, m, c)| (c > 0.).then_some((p, m))),
        );
        edges.extend(self.inductor_branches().map(|b| (b, GROUND)));
        let mut nodes = vec![GROUND; n];
        for group in floating_caps(n, &edges) {
            for &i in &group {
                nodes[i] = Node(group[0]);
            }
        }
        Some(nodes)
    }

    // Row sums for the linear capacitor Laplacian. Summing the assembled
    // matrix instead would lose a small ground return on a large plate.
    pub(crate) fn capacitor_shunts(&self) -> Vec<Option<f64>> {
        let core = &self.core;
        let mut shunts = vec![None; core.init.len()];
        if core.has_negative_capacitance || !core.shorts.is_empty() {
            return shunts;
        }
        for &(a, b, cap) in &core.capacitors {
            for (p, n) in [(a, b), (b, a)] {
                if p != GROUND
                    && core.q.kind[p.0] == StorageKind::Linear
                    && !core.native_storage[p.0]
                    && !core.q.diffusion_rows[p.0]
                    && !core.current_rows[p.0]
                {
                    let shunt = shunts[p.0].get_or_insert(0.);
                    if n == GROUND {
                        *shunt += cap;
                    }
                }
            }
        }
        shunts
    }

    pub(crate) fn floating_charge_groups(&self) -> &[Vec<usize>] {
        &self.core.groups
    }

    pub(crate) fn charge_connections(&self) -> &[(Node, Node)] {
        self.evolution
            .as_ref()
            .map_or(&self.core.caps, |m| &m.connections)
    }

    fn bias_jacobians(
        &self,
        t: f64,
        x: &[f64],
        analysis: Analysis,
        private_scale: Option<&mut [Option<f64>]>,
        ac_delays: Option<&mut Vec<(usize, usize, f64)>>,
    ) -> Result<(Matrix, Matrix)> {
        self.bias_jacobians_with(t, x, analysis, private_scale, ac_delays, |_, _, _| {})
    }

    // Use the unassembled device derivatives while the workspace still
    // holds the same linearization as the two global matrices.
    fn bias_jacobians_with(
        &self,
        t: f64,
        x: &[f64],
        analysis: Analysis,
        private_scale: Option<&mut [Option<f64>]>,
        ac_delays: Option<&mut Vec<(usize, usize, f64)>>,
        prepare: impl FnOnce(&mut Matrix, &mut Matrix, &[PreparedDevice]),
    ) -> Result<(Matrix, Matrix)> {
        if x.len() != self.core.init.len() {
            return Err(error("invalid bias dimension"));
        }
        let mut w = self.workspace.lock().unwrap();
        let w = &mut *w;
        // A static stamp omits the reactive Jacobian. Sample the dynamic
        // charge law at the same bias and history before forming the DC stamp.
        let dynamic_charge = if analysis == Analysis::Dc {
            w.invalidate_probe_jr();
            if let Some(native) = &mut w.native {
                let history = native.snapshots();
                let result = native.eval(t, x, EvalMode::SAMPLE, self.core.gmin, true);
                native.restore(&history)?;
                result?;
                Some(self.total_capacitance(
                    t,
                    x,
                    Some(native),
                    None,
                    &[],
                    &mut w.newton_scratch.flow,
                ))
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
        // Capture instance-local delays under the same workspace lock as
        // the AC stamp. A later evaluation can overwrite native storage.
        if let (Some(delays), Some(native)) = (ac_delays, &w.native) {
            for arena in &native.pool.lock().unwrap().devices {
                delays.extend(arena.ac_delays().map_err(|e| error(e.to_string()))?);
            }
        }
        // Read each arena's unassembled residual while this bias still owns
        // the stamp. Shared terminals already contain other devices in native.f.
        if let (Some(scales), Some(native)) = (private_scale, &w.native) {
            let pool = native.pool.lock().unwrap();
            for (layout, arena) in self.core.layouts.iter().zip(&pool.devices) {
                let current = arena.last_terminal_current_scale();
                for row in layout.internal_rows() {
                    scales[row] = Some(scales[row].unwrap_or(0.).max(current));
                }
            }
        }
        // AC and transient stamps already contain the requested terminal
        // charge derivatives. DC flow uses a different device law.
        let prepared = (analysis != Analysis::Dc).then_some(w.prepared.as_slice());
        let mut g = w.matrix.clone();
        let mut c = dynamic_charge.unwrap_or_else(|| {
            self.total_capacitance(
                t,
                x,
                w.native.as_mut(),
                prepared,
                &[],
                &mut w.newton_scratch.flow,
            )
        });
        prepare(&mut g, &mut c, prepared.unwrap_or_default());
        Ok((g, c))
    }
    pub fn newton_timing(&self) -> NewtonTiming {
        let mut w = self.workspace.lock().unwrap();
        // The CLI samples cumulative Newton counts twice after the timed
        // transient. Publish the measured interval only on the first read.
        #[cfg(any(test, feature = "profiling-counters"))]
        let full_phases = w.condense.as_ref().map(|state| state.phase_stats);
        #[cfg(not(any(test, feature = "profiling-counters")))]
        let full_phases = None;
        if w.reduced_profile.as_ref().is_some_and(|p| p.pending) {
            let observed = (w.reduced_shape, w.observe_lu());
            let recovery = w.reduced_recovery;
            let profile = w.reduced_profile.as_mut().unwrap();
            profile.recovery = recovery;
            (profile.shape, (profile.lu_shape, profile.lu_updates)) = observed;
            profile.report(full_phases);
            if let Some(line) = w
                .reduced
                .as_ref()
                .and_then(|plan| plan.assembler.as_ref())
                .and_then(|a| a.lanczos_profile())
            {
                let _ = writeln!(std::io::stderr(), "{line}");
            }
        }
        let mut timing = w.timing.clone();
        if let Some(native) = &w.native {
            native.record_timing(&mut timing);
        }
        timing.osdi_newton_evals += w.reduced_native_passes;
        if let Some(cache) = &w.probe_cache {
            timing.osdi_eval_time += cache.elapsed;
            timing.osdi_residual_evals += cache.passes + cache.samples;
        }
        if let Some(cache) = &w.jacobian_cache {
            timing.osdi_eval_time += cache.elapsed;
            timing.osdi_newton_evals += cache.passes;
            timing.osdi_residual_evals += cache.samples;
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
        let mut w = self.workspace.lock().unwrap();
        w.reset_reduced();
        w.reduced_trial = None;
        w.reduced_native_passes = 0;
        w.reduced_profile = None;
        w.reduced_recovery = ReducedRecovery::default();
        w.probe_cache = None;
        w.jacobian_cache = None;
        if let Some(n) = &mut w.native {
            n.reset_tral_stats(Default::default());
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
    /// Snapshot in OSDI instance order, empty for circuits without native devices.
    /// Counts include initialization and start over on disk restart, since the
    /// checkpoint stores only the circuit-wide totals.
    pub fn tral_arena_stats(&self) -> Vec<TralArenaStats> {
        let w = self.workspace.lock().unwrap();
        let mut stats = w
            .native
            .as_ref()
            .map_or_else(Vec::new, |n| n.tral_arena_stats());
        if let Some(cache) = &w.probe_cache {
            cache.record_calls(&mut stats);
        }
        if let Some(cache) = &w.jacobian_cache {
            cache.record_calls(&mut stats);
        }
        stats
    }

    /// Compare a [Self::tral_arena_stats] snapshot taken immediately before
    /// one iteration with the current counters. By default each block is one
    /// circuit_probe batch. Supply a block ID per OSDI instance to use a
    /// different partition. Results are ordered by block ID.
    ///
    /// A latent hit takes precedence over an accompanying native time probe.
    /// A certification-only evaluation counts as active work. No counters are reset.
    pub fn tral_block_activity_stats(
        &self,
        before: &[TralArenaStats],
        block_ids: Option<&[usize]>,
    ) -> Result<Vec<TralBlockActivityStats>> {
        let after = self.tral_arena_stats();
        if before.len() != after.len() || block_ids.is_some_and(|ids| ids.len() != after.len()) {
            return Err(error(
                "TRAL snapshot or partition has the wrong instance count",
            ));
        }
        // The usual probe partition is dense. Only caller-defined, possibly
        // sparse block IDs need a map.
        let batch_count = block_ids.map_or(after.len().div_ceil(TRAL_BATCH), |_| 0);
        let mut batches: Vec<_> = (0..batch_count)
            .map(|block| TralBlockActivityStats {
                block,
                ..Default::default()
            })
            .collect();
        let mut subblocks = BTreeMap::new();
        for (i, (old, new)) in before.iter().zip(after).enumerate() {
            if new.active_evals < old.active_evals || new.latent_hits < old.latent_hits {
                return Err(error("TRAL counters reset since the snapshot"));
            }
            let stats = if let Some(ids) = block_ids {
                subblocks.entry(ids[i]).or_insert(TralBlockActivityStats {
                    block: ids[i],
                    ..Default::default()
                })
            } else {
                &mut batches[i / TRAL_BATCH]
            };
            stats.observe(old, &new);
        }
        batches.extend(subblocks.into_values());
        Ok(batches)
    }

    pub(crate) fn begin_tral(&self, image: Option<&TralImage>, end: f64, sync: bool) {
        self.begin_full_tral(image, end, sync, self.core.tolerances[0]);
    }

    pub(crate) fn begin_full_tral(
        &self,
        image: Option<&TralImage>,
        end: f64,
        sync: bool,
        rtol: f64,
    ) {
        if let Some(mut config) = self.tral {
            if !self.reduced_newton {
                config.rho_v = config.full_radius(rtol.min(self.core.tolerances[0]));
            }
            let mut w = self.workspace.lock().unwrap();
            w.reduced_trial = self.reduced_newton.then(|| (image.cloned(), end));
            w.chord_anchors = image
                .filter(|_| self.stateful() && self.chord_depth > 1 && !sync)
                .cloned();
            if let Some(native) = &mut w.native {
                native.begin_trial(config, image, end, sync);
                w.tral_active = true;
            }
        }
    }
    // LTE samples append compact per-device charges to the assembled rows.
    // Project failed slots back to the same representatives as the DAE stamp.
    pub(crate) fn wake_tral_storage(&self, failed: &mut [bool]) {
        let (rows, local) = failed.split_at_mut(self.core.init.len());
        let slots = self.core.layouts.iter().flat_map(|layout| layout.rows());
        for (&i, &bad) in slots.zip(local.iter()) {
            if bad {
                let row = self.residual_row(Node(i));
                if row != GROUND {
                    rows[row.0] = true;
                }
            }
        }
        let mut w = self.workspace.lock().unwrap();
        if let Some(native) = &mut w.native {
            if wake_failed_rows(native, rows) {
                w.chord_anchors = None;
            }
        }
    }

    pub(crate) fn repair_tral_history(
        &self,
        history: &crate::integrate::ChargeHistory,
        t: f64,
        x: &Arc<[f64]>,
        q: &mut Arc<[f64]>,
    ) -> Result<Option<crate::integrate::ChargeHistory>> {
        if self.tral.is_none() {
            return Ok(None);
        }
        let mut w = self.workspace.lock().unwrap();
        let Some(n) = &mut w.native else {
            return Ok(None);
        };
        n.repair_history(history, t, x, q)
    }
    /// A failed projection may have woken a device whose accepted charge
    /// was affine. Rebuild only the jump target, leaving DAE history intact.
    pub(crate) fn exact_jump_charge(
        &self,
        t: f64,
        x: &[f64],
        q: &[f64],
    ) -> Result<Option<Vec<f64>>> {
        if self.tral.is_none() {
            return Ok(None);
        }
        let woke = {
            let mut w = self.workspace.lock().unwrap();
            w.chord_anchors = None;
            w.native
                .as_mut()
                .is_some_and(|n| n.wake_latent_on_rows(None))
        };
        let exact = self.charges_at(t, x)?;
        let changed = exact.iter().zip(q).any(|(a, b)| a.to_bits() != b.to_bits());
        Ok((woke || changed).then_some(exact))
    }

    pub(crate) fn finish_tral(&self) -> Option<TralImage> {
        self.tral?;
        let mut w = self.workspace.lock().unwrap();
        w.tral_active = false;
        w.reduced_trial = None;
        w.chord_anchors = None;
        w.native.as_mut()?.finish_trial()
    }
    /// Set the worker budget for transient device evaluation and sparse numeric LU.
    pub fn set_osdi_workers(&self, workers: usize) {
        let mut w = self.workspace.lock().unwrap();
        w.reset_reduced();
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
        let mut q = self.builtin_charge(t, x, &mut w)?;
        if let Some(n) = &mut w.native {
            n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, false)?;
            q.extend_from_slice(&n.local_charge);
        }
        Ok(q.into())
    }
    pub(crate) fn native_transaction(&self) -> Option<Arc<std::sync::Mutex<()>>> {
        (self.stateful() || self.core.osdi05 || self.tral.is_some())
            .then(|| self.transaction.clone())
    }
    pub(crate) fn native_snapshot(&self) -> Option<crate::integrate::NativeImage> {
        self.capture_native(false)
    }

    pub(crate) fn capture_native(&self, retry: bool) -> Option<crate::integrate::NativeImage> {
        self.stateful().then(|| {
            let mut w = self.workspace.lock().unwrap();
            let workers = w.workers;
            let native = w.native.as_mut().unwrap();
            let image = {
                let mut pool = native.pool.lock().unwrap();
                pool.workers = workers;
                pool.native_snapshot()
            };
            // After a rejection the accepted slot has just been refreshed
            // from the restored arenas. Let the next reduced stage use it
            // for rollback too, instead of saving the identical bank twice.
            if retry
                && self.reduced_newton
                && self.core.replayable_limiters
                && !self.core.osdi05
                && Arc::strong_count(&native.pool) == 1
            {
                let generation = native.generation;
                *native.restored.get_mut() = true;
                w.reduced_entry_image = Some(ReducedEntryImage {
                    image: image.clone(),
                    generation,
                });
            }
            image
        })
    }
    pub(crate) fn native_restore(
        &self,
        image: &Option<crate::integrate::NativeImage>,
    ) -> Result<()> {
        if image.is_none() && !self.reduced_newton {
            return Ok(());
        }
        self.restore_native_image(image, false, false)
    }
    pub(crate) fn restore_accepted_trial(
        &self,
        image: &Option<crate::integrate::NativeImage>,
    ) -> Result<()> {
        if image.is_none() && !self.reduced_newton {
            return Ok(());
        }
        self.restore_native_image(image, false, true)
    }
    pub(crate) fn restore_rejected_trial(
        &self,
        image: &Option<crate::integrate::NativeImage>,
    ) -> Result<()> {
        self.restore_native_image(image, true, false)
    }
    fn restore_native_image(
        &self,
        image: &Option<crate::integrate::NativeImage>,
        rejected: bool,
        accepted_entry: bool,
    ) -> Result<()> {
        let mut w = self.workspace.lock().unwrap();
        w.reduced_entry_image = None;
        if !accepted_entry && self.adapter_mode == zams_api::AdapterMode::Vx {
            if let Some(native) = &mut w.native {
                if rejected {
                    native.inner.reject_dormancy();
                } else {
                    native.inner.wake_dormant();
                }
            }
        }
        if rejected {
            w.sparse.reject_linear_stage();
            if let Some(reduced) = &mut w.reduced {
                reduced.linear_key = None;
            }
            w.invalidate_probes();
        }
        if let Some(image) = image {
            let native = w
                .native
                .as_mut()
                .ok_or_else(|| error("OSDI snapshot has no matching circuit"))?;
            // Rejections and external restores always execute the rollback.
            // On a hit only the native transfer is redundant. Re-arm the
            // ordinary reduced-entry bookkeeping in either case.
            if !accepted_entry || !native.take_residency(image) {
                native.restore(image)?;
            }
            // Leave the accepted slot unpinned for restore_retry's owner check.
            if !rejected
                && (self.reduced_newton || self.core.large_limiter_bank())
                && Arc::strong_count(&native.pool) == 1
            {
                let generation = native.generation;
                *native.restored.get_mut() = true;
                w.reduced_entry_image = Some(ReducedEntryImage {
                    image: image.clone(),
                    generation,
                });
            }
        } else if rejected && self.osdi_bypass_config().is_some() {
            // Stateless devices can still own inline tangents.
            w.native.as_mut().unwrap().restore(&[])?;
        }
        Ok(())
    }
    // The quadratic predictor and chord check require history-independent
    // unlimited laws. Built-in diode currents and their optional charge
    // companions are memoryless. Arbitrary DeviceEval callbacks are not certified.
    pub(crate) fn pure_osdi_transient(&self) -> bool {
        self.core.only_diode_charges && self.core.pure_osdi_transient
    }
    // Older limiter libraries may lack a time-independence declaration.
    // Only use their checked sample within this stage. The predictor,
    // TRAL and the cross-time probe cache still require the declaration.
    fn can_check_stage(&self, native: &Native) -> bool {
        self.pure_osdi_transient()
            || (self.core.large_limiter_bank()
                && self.core.only_diode_charges
                && !self.core.osdi05
                && native.changed_columns().is_none())
    }
    fn can_chain_chords(&self) -> bool {
        !self.stateful()
            || (self.core.disk_limiters
                && self.core.replayable_limiters
                && self.core.pure_osdi_transient)
    }
    fn can_modify_tral(&self, native: &Native) -> bool {
        self.chord_depth > 1
            && self.tral.is_some()
            && self.can_chain_chords()
            && !self.core.osdi05
            && self.pure_osdi_transient()
            && native.has_latent()
            // After each stamp, an empty active column set proves that every
            // device stayed latent only if each can mark at least one column.
            && *self.core.plans.tral_chord_columns.get_or_init(|| {
                self.core.layouts.iter().all(|layout| {
                    layout.entries().any(|(i, j, _)| i != GROUND && j != GROUND)
                })
            })
    }
    pub(crate) fn stateful(&self) -> bool {
        self.core.stateful
    }
    pub(crate) fn check_startup_rows(&self) -> Result<()> {
        if let Some(i) = self.workspace.lock().unwrap().empty_transient_row {
            // A zero-area junction is a valid open circuit for residual and
            // probe queries. Only a solve needs an equation at its terminal.
            if self
                .core
                .diodes
                .iter()
                .any(|d| d.area == 0. && (d.p.0 == i || d.n.0 == i))
            {
                return Err(error(format!(
                    "transient initialization: diode area=0 leaves {} without an equation",
                    self.diagnostic_row_name(i)
                )));
            }
            return Err(error(format!(
                "transient initialization: {} has no capacitance or algebraic equation",
                self.diagnostic_row_name(i)
            )));
        }
        Ok(())
    }
    /// Whether [`ReducedMode::Auto`] enables reduced Newton. The passive interior
    /// must be large, dominate the matrix and fit the border budget everywhere.
    /// Call this after selecting the adapter mode.
    pub(crate) fn favors_reduced_newton(&self) -> bool {
        if self.core.projects_transient() {
            return false;
        }
        let w = self.workspace.lock().unwrap();
        let mut shape = None;
        // A discarded plan is the only complete eligibility check. The
        // partition itself does not depend on the number of workers.
        let built =
            ReducedNewton::build_tangent_observed(self, 1, &w.matrix, true, &mut shape, None);
        built.is_ok() && shape.is_some_and(|s| s.favors_reduction(w.matrix.dim()))
    }

    /// Select the reduced transient policy before initialization or restart.
    pub fn set_reduced_preset(&mut self, preset: Option<ReducedPreset>) {
        self.reduced_preset = preset;
    }

    /// Opt in only for an explicitly selected AX transient, before initialization.
    pub fn set_explicit_ax_static_qr(&mut self, enabled: bool) {
        self.explicit_ax_static_qr = enabled && self.has_admissible_static_qr();
    }

    fn has_unsupported_reduced_elements(&self) -> bool {
        self.core.diodes.iter().any(|d| d.series_resistor.is_some())
            || !self.core.shorts.is_empty()
            || !self.switches.is_empty()
            || !self.drivers.is_empty()
            || !self.core.norton_ports.is_empty()
            || self.has_delay_history()
    }

    pub(crate) fn has_admissible_static_qr(&self) -> bool {
        let core = &self.core;
        // The builder registers external callbacks, diode charges and MOS1
        // channels in disjoint slots. Every external slot must opt in, and
        // no other builtin (e.g. nonlinear storage) may be left over.
        !core.external_devices.is_empty()
            && core.devices.len()
                == core.external_devices.len() + core.diode_charge_count + core.mos1_group.len()
            && core.external_devices.iter().all(|&i| {
                let d = &core.devices[i].0;
                d.ax_static_qr_eligible()
                    && d.nodes().iter().all(|&n| n == GROUND || !core.current_rows[n.0])
            })
            && !self.has_unsupported_reduced_elements()
    }

    pub(crate) fn ax_static_qr_active_with(&self, reduced_newton: bool) -> bool {
        self.explicit_ax_static_qr
            && reduced_newton
            && matches!(self.reduced_preset, Some(ReducedPreset::Ax))
            && self.tral.is_none()
            && self.modal_rc.is_none()
            && self.evolution.is_none()
            && self.has_admissible_static_qr()
    }

    /// Opt in before Simulator::new creates a fresh Newton workspace.
    /// For standalone diagnostics only. Public presets and checkpoint keys
    /// do not select or record this mode.
    #[cfg_attr(not(test), expect(dead_code, reason = "internal Gate 1 diagnostic"))]
    pub(crate) fn with_modal_rc(
        mut self,
        k0: f64,
        high: f64,
        order: usize,
        tolerance: f64,
    ) -> Self {
        self.modal_rc = Some(Arc::new(ModalReduction::Ritz(ModalOptions {
            k0,
            high,
            order,
            tolerance,
        })));
        self
    }

    /// Select a certified DC block Lanczos projection before creating the
    /// transient workspace. Neither presets nor checkpoint keys select
    /// this diagnostic. Use the same options on a cold replay.
    #[cfg_attr(not(test), expect(dead_code, reason = "internal modal diagnostic"))]
    pub(crate) fn with_block_lanczos_rc(
        mut self,
        k: std::ops::RangeInclusive<f64>,
        f_knee: f64,
        order: usize,
        tolerance: f64,
    ) -> Self {
        self.modal_rc = Some(Arc::new(ModalReduction::Lanczos {
            band: Band { k, f_knee },
            order,
            tolerance,
        }));
        self
    }

    /// Defer the weak-island and residual checks of early direct transient
    /// corrections to convergence. Off for cx, which stays bit-exact.
    pub(crate) fn interior_full_newton(&self, fast_solve: bool) -> bool {
        fast_solve || self.reduced_preset.is_some()
    }

    /// Keep operating-point continuation at the default accuracy when the
    /// transient preset relaxes Newton and LTE tolerances.
    pub fn tighten_initial_dc(&mut self) {
        self.tight_initial_dc = true;
    }

    fn initial_dc_tolerances(&self) -> [f64; 3] {
        let mut tolerances = self.core.tolerances;
        if self.tight_initial_dc {
            tolerances[0] = tolerances[0].min(1e-4);
        }
        tolerances
    }

    pub(crate) fn initial_dc(
        &mut self,
        guess: &[f64],
        cold_init: bool,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        self.active_clamps = self.initial_dc_clamps()?;
        let transient = self.core.tolerances[0];
        let initial = self.initial_dc_tolerances()[0];
        let tighten = initial < transient;
        if tighten {
            Arc::make_mut(&mut self.core).tolerances[0] = initial;
        }
        let terms = DcTerms {
            cold_init,
            clamp_ic: !self.dc_clamps().is_empty(),
            waveform_bias: true,
            ..DcTerms::CLEAN
        };
        let result = self
            .seed_nodeset_switches(0., backend, terms)
            .and_then(|()| self.dc_op_with_terms(0., guess, backend, terms));
        if tighten {
            Arc::make_mut(&mut self.core).tolerances[0] = transient;
        }
        result
    }
    /// Resolved overrides in the same order used to initialize stored charge.
    pub fn capacitor_ics(&self) -> &[CapacitorIc] {
        &self.core.capacitor_ic
    }
    /// Device index, intrinsic [gate, drain/source] nodes and initial voltage
    /// for each JFET gate junction, in gate-drain then gate-source order.
    pub fn jfet_ics(&self) -> impl ExactSizeIterator<Item = (usize, [Node; 2], f64)> + '_ {
        self.core.jfet_ic.iter().map(|ic| (ic.device, ic.nodes(), ic.volts))
    }
    // Only the component containing ground has an absolute voltage.
    // Walk it once, independent of source order and polarity. Explicit
    // initial conditions still take precedence over the implied voltages.
    fn seed_uic_supplies(&self, x: &mut [f64], fixed: &mut [bool]) -> Result<()> {
        let mut edges = BTreeMap::<Node, Vec<(Node, f64)>>::new();
        for source in self.uic_voltages() {
            let (p, n, value) = source?;
            edges.entry(n).or_default().push((p, value));
            edges.entry(p).or_default().push((n, -value));
        }
        let mut pending = vec![(GROUND, 0.)];
        while let Some((node, volts)) = pending.pop() {
            let Some(neighbors) = edges.remove(&node) else {
                continue;
            };
            if node != GROUND && !fixed[node.0] {
                x[node.0] = volts;
                fixed[node.0] = true;
            }
            for (next, offset) in neighbors {
                if edges.contains_key(&next) {
                    pending.push((next, volts + offset));
                }
            }
        }
        Ok(())
    }

    // A speculative bias must not change native state or prevent a valid
    // startup. Retry without the extra holds, using the ordinary UIC policy.
    pub(crate) fn uic_event_bias(
        &self,
        state: &[f64],
        followed: bool,
        backend: &Backend,
    ) -> Vec<f64> {
        let project = |event_trial: bool| -> Result<Vec<f64>> {
            let trial = self.worker_clone()?;
            let mut seed = state.to_vec();
            trial.seed_uic_devices(&mut seed);
            if !event_trial && trial.has_meyer_gates() {
                return Ok(seed);
            }
            let sources = trial.uic_projection_sources(event_trial)?;
            let (jump, _, _) = trial.initial_uic_jump(&seed, followed, &sources, backend)?;
            Ok(jump.x)
        };
        project(true)
            .or_else(|_| project(false))
            .unwrap_or_else(|_| state.to_vec())
    }

    // Sampling Q can itself reject a speculative OSDI terminal bias. Restore
    // native state before retrying both Q and the jump from declared values.
    pub(crate) fn initial_uic_jump(
        &self,
        seed: &[f64],
        followed: bool,
        sources: &UicSources,
        backend: &Backend,
    ) -> Result<(JumpSolution, Vec<f64>, bool)> {
        let original = if followed {
            self.native_snapshot()
        } else {
            None
        };
        let project = |x: &[f64], retried| {
            let charge = self.initial_charge(x)?;
            let jump = self.uic_jump(x, &charge, sources, backend)?;
            Ok((jump, charge, retried))
        };
        match project(seed, false) {
            Err(_) if followed => {
                self.native_restore(&original)?;
                let mut declared = self.initial();
                self.seed_uic_devices(&mut declared);
                project(&declared, true)
            }
            result => result,
        }
    }

    pub(crate) fn seed_uic_devices(&self, state: &mut [f64]) {
        self.seed_uic_event_nodes(state);
        for dev in &self.core.devices {
            dev.0.seed_uic(state);
        }
    }

    /// Seed private OSDI rows from their held terminal voltages. Keep the
    /// changed instance indices for diagnostics if the global jump fails.
    pub(crate) fn uic_state(
        &self,
        warnings: &mut Vec<(usize, &'static str)>,
    ) -> Result<(Vec<f64>, Vec<usize>)> {
        let mut x = self.initial();
        let core = &self.core;
        let bias_terminals = x.iter().any(|&v| v != 0.);
        if core.layouts.is_empty()
            || (!bias_terminals && !core.layouts.iter().any(|l| l.has_implicit_storage()))
        {
            return Ok((x, Vec::new()));
        }
        let mut fixed = core.thermal[..x.len()].to_vec();
        for n in &core.ic_nodes {
            fixed[n.0] = true;
        }
        if bias_terminals {
            self.seed_uic_supplies(&mut x, &mut fixed)?;
        }
        for i in 0..x.len() {
            let other = self.residual_row(Node(i));
            if other != Node(i) {
                fixed[i] = true;
                if other != GROUND {
                    fixed[other.0] = true;
                }
            }
        }
        for ((recipe, _), layout) in core.recipes.iter().zip(core.layouts.iter()) {
            for &pin in recipe.terminals.iter() {
                if pin != zams_osdi::abi::GROUND {
                    fixed[pin as usize] = true;
                }
            }
            for &row in layout.rows() {
                if core.native_storage[row] && layout.has_flow_row(row) {
                    fixed[row] = true;
                }
            }
        }
        let mut w = self.workspace.lock().unwrap();
        let skipped = w.native.as_mut().unwrap().follow_terminals(
            &core.layouts,
            &mut x,
            &fixed,
            core.gmin,
        )?;
        warnings.extend(skipped.into_iter().map(|i| {
            (
                i,
                "uic internal bias did not converge, keeping the declared initial state",
            )
        }));
        let changed = core
            .layouts
            .iter()
            .enumerate()
            .filter_map(|(i, layout)| {
                layout
                    .rows()
                    .iter()
                    .any(|&r| x[r].to_bits() != core.init[r].to_bits())
                    .then_some(i)
            })
            .collect();
        Ok((x, changed))
    }

    fn meyer_gates(&self) -> impl Iterator<Item = &MeyerGate> {
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .filter_map(|(_, d)| match d {
                sens::Device::Mos1(_, Some(gate), ..) => Some(gate.as_ref()),
                _ => None,
            })
    }

    pub(crate) fn has_meyer_gates(&self) -> bool {
        self.meyer_gates().next().is_some()
    }

    /// Count registered nonlinear stamps, including charge laws shared by
    /// the standard diode and MOS1 builders. Overlaps live on the channel.
    pub(crate) fn mos1_and_diode_stamp_count(&self) -> Option<usize> {
        let core = &self.core;
        core.diode_instances
            .iter()
            .all(|d| matches!(d, DiodeInstance::Standard(_)))
            .then(|| core.mos1_group.len() + self.meyer_gates().count() + core.diode_charge_count)
    }

    pub(crate) fn meyer_start(&self, x: &[f64]) -> Result<(Self, Vec<f64>)> {
        // The first Newton tangent needs the driven gate bias, especially
        // for a common source node with no independent storage. Only the
        // guess sees these voltages. History still uses the declared IC.
        let mut guess = x.to_vec();
        self.seed_uic_supplies(&mut guess, &mut vec![false; x.len()])?;
        let mut start = self.clone();
        let core = &mut Arc::make_mut(&mut start.core).laws;
        for gate in self.meyer_gates() {
            core.devices[gate.index] = Device(Arc::new(gate.at_start(x)));
            core.damping_devices.push(gate.index);
        }
        Ok((start, guess))
    }

    pub(crate) fn initial_charge(&self, x: &[f64]) -> Result<Vec<f64>> {
        let mut q = self.charges_at(0., x)?;
        // Resolve against the actual initial state after binding all .ic
        // targets, including escaped node names and subcircuit ports.
        for ic in &self.core.capacitor_ic {
            let v0 = voltage(x, ic.p) - voltage(x, ic.n);
            let delta = match &ic.law {
                ChargeLaw::Linear(c) => c * (ic.volts - v0),
                ChargeLaw::Table(table) => table.interpolate(ic.volts).0 - table.interpolate(v0).0,
            };
            inject(&mut q, ic.p, delta);
            inject(&mut q, ic.n, -delta);
        }
        // Instance IC replaces only this junction's contribution to Q(0).
        // Other devices on the same nodes retain their own initial charge.
        for ic in &self.core.jfet_ic {
            let [p, n] = ic.nodes();
            if p != n {
                let charge = |v| ic.jfet.gate_charge(ic.terminal, v).0;
                let delta = charge(ic.volts) - charge(voltage(x, p) - voltage(x, n));
                inject(&mut q, p, delta);
                inject(&mut q, n, -delta);
            }
        }
        Ok(q)
    }
    pub fn initial(&self) -> Vec<f64> {
        // Full-state waveform bindings request this vector before launch.
        if self.run_inputs.is_none() || (!self.candidates.is_empty() && self.evolution.is_none()) {
            self.observations.observe_all();
        }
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
        core.retire_plans();
        core.native_stamps.take();
        core.shorts.push((keep, tie));
        // The diagonal stencils may no longer represent individual branches.
        core.q.history_caps = None;
        core.q.floating_plate[tie.0] = false;
        if keep != GROUND {
            core.q.floating_plate[keep.0] = false;
        }
        let tied_atol = core.q.atol[tie.0];
        inject(&mut core.q.atol, keep, tied_atol);
        core.q.atol[tie.0] = 0.;
        merge_row(&mut core.q.lin, keep, tie);
        core.q.sparse_linear_rows = ChargeModel::sparse_rows(&core.q.lin);
        merge_row(&mut core.q.pat, keep, tie);
        core.q.pat.freeze();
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
        next.workspace = next.fresh_workspace();
        let x = next.jump_with_charge(t, old, &charge, backend)?;
        *self = next;
        Ok(x)
    }
    pub(crate) fn norton_ports(&self) -> &[NortonPort] {
        &self.core.norton_ports
    }
    fn initial_norton_connected(&self, index: usize) -> bool {
        // Neither publication conductance nor injected current fixes voltage.
        self.norton_drives[index].at(0.).0 > 0.
    }
    pub fn driver(&self, i: usize) -> &SsL2e {
        &self.drivers[i]
    }
    // Public accessors return plain mutable references. Capture the finished
    // edit at the next borrow, before a runtime write or a cold analysis.
    // Only that input changes the baseline, even on a settled snapshot.
    pub(crate) fn finish_input_edit(&mut self) {
        if let Some(inputs) = &mut self.run_inputs {
            if let Some(edit) = inputs.editing {
                let inputs = Arc::make_mut(inputs);
                match edit {
                    InputEdit::Driver(i) => inputs.drivers.get_mut(i).clone_from(&self.drivers[i]),
                    InputEdit::Switch(i) => {
                        Arc::make_mut(&mut inputs.switches)[i].on = self.switches[i].on
                    }
                }
                inputs.editing = None;
            }
        }
    }

    pub(crate) fn runtime_driver_mut(&mut self, i: usize) -> &mut SsL2e {
        self.finish_input_edit();
        self.drivers.get_mut(i)
    }

    /// Edit a driver, including its initial ramp for subsequent cold analyses.
    pub fn driver_mut(&mut self, i: usize) -> &mut SsL2e {
        self.finish_input_edit();
        if let Some(inputs) = &mut self.run_inputs {
            Arc::make_mut(inputs).editing = Some(InputEdit::Driver(i));
        }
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

    pub(crate) fn runtime_switch_mut(&mut self, i: usize) -> &mut Switch {
        self.finish_input_edit();
        &mut Arc::make_mut(&mut self.switches)[i]
    }

    /// Edit a switch, including its initial state for subsequent cold analyses.
    pub fn switch_mut(&mut self, i: usize) -> &mut Switch {
        self.finish_input_edit();
        if let Some(inputs) = &mut self.run_inputs {
            Arc::make_mut(inputs).editing = Some(InputEdit::Switch(i));
        }
        &mut Arc::make_mut(&mut self.switches)[i]
    }
    pub(crate) fn switched_storage(&self) -> impl Iterator<Item = usize> + '_ {
        self.switches
            .iter()
            .filter(|s| s.discrete_control().is_some())
            .flat_map(|s| [s.p, s.n])
            .filter(|&n| n != GROUND && self.has_charge_storage(n.0))
            .map(|n| n.0)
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
    /// Whether a transient Jacobian depends only on the fixed G and C
    /// stamps and the integration coefficient. Independent source waveforms
    /// (including PWL) change only the RHS. R/L/C/K and linear controlled
    /// sources are already bound into G and C.
    pub fn is_purely_linear_for_lu_reuse(&self) -> bool {
        let c = &self.core;
        // Never infer constancy from a DeviceEval's nonlinear flags. Even
        // a memoryless model can change its derivatives with time or bias.
        !c.traits.nl_static
            && !c.traits.osdi
            && !c.has_behavioral_sources
            && !c.stateful
            && c.devices.is_empty()
            && c.diodes.is_empty()
            && c.diode_instances.is_empty()
            && c.bjts.is_empty()
            && c.layouts.is_empty()
            && c.recipes.is_empty()
            && c.smooth.is_empty()
            && c.shorts.is_empty()
            && c.tlines.is_empty()
            && c.delay_taps.is_empty()
            && c.norton_ports.is_empty()
            && self.norton_drives.is_empty()
            && self.channels.is_empty()
            && self.transitions.is_empty()
            && self.drivers.is_empty()
            && self.switches.is_empty()
    }

    fn linear_rc(&self) -> bool {
        self.core.passive_rlc
            && self.core.inductors.is_empty()
            && self.core.resistor_branches.is_empty()
            && self.is_purely_linear_for_lu_reuse()
    }

    fn emir_nodal_rc(&self) -> bool {
        self.linear_rc() && self.core.kvl.is_empty() && self.core.numerical_shunts.is_empty()
    }

    /// Build an opt-in transient EMIR solver for a nodal RC grid with
    /// independent current sources. Supply pads terminate at ground in
    /// rail-relative coordinates. Reject KVL rows and artificial RSHUNT
    /// paths. Currents follow resistor registration order, then capacitors.
    /// The returned voltage uses the original rows for [Self::wire_traces].
    pub fn emir_amg(
        &self,
        alpha: f64,
        workers: usize,
    ) -> crate::emir::amg::Result<crate::emir::amg::SaAmg<'static>> {
        use crate::emir::amg::{AmgError, SaAmg};
        use crate::ticer::Branch;
        let n = self.core.init.len();
        if !self.emir_nodal_rc() || n >= u32::MAX as usize {
            return Err(AmgError::InvalidInput);
        }
        let id = |v: Node| if v == GROUND { n as u32 } else { v.0 as u32 };
        let mut edges = Vec::with_capacity(self.core.resistors.len() + self.core.capacitors.len());
        for &(p, m, r) in &self.core.resistors {
            edges.push((id(p), id(m), Branch { g: r.recip(), c: 0. }));
        }
        for &(p, m, c) in &self.core.capacitors {
            edges.push((id(p), id(m), Branch { g: 0., c }));
        }
        SaAmg::build(n, edges, alpha, workers)
    }

    /// Sample the external injection for [Self::emir_amg] using the
    /// transient source limits at the requested stage time.
    pub fn emir_injection(&self, t: f64) -> crate::emir::amg::Result<Vec<f64>> {
        use crate::emir::amg::AmgError;
        if !self.emir_nodal_rc() || !t.is_finite() {
            return Err(AmgError::InvalidInput);
        }
        let mut b = vec![0.; self.core.init.len()];
        let mut tails = InjectionTails::new(&self.core);
        for (i, &(p, n, _)) in self.core.sources.iter().enumerate() {
            let value = self.source_value(DcTerms::CLEAN, i, t, true);
            tails.add(&mut b, p, value);
            tails.add(&mut b, n, -value);
        }
        tails.finish(&mut b);
        crate::linear::all_finite(&b).then_some(b).ok_or(AmgError::NonFinite)
    }

    /// Sparse RC candidate for automatic transient configuration. The stage
    /// still checks rail constraints, matrix symmetry, pivots and residuals.
    pub fn sparse_rc_candidate(&self) -> bool {
        self.core.init.len() > DENSE_MAX && self.linear_rc()
    }

    /// Transient stages that skipped Jacobian assembly using a fixed linear stamp.
    pub fn linear_lu_hits(&self) -> u64 {
        self.workspace.lock().unwrap().sparse.linear_hits
    }

    /// Maximum componentwise backward error accepted by LDLᵀ on the full MNA matrix.
    pub fn ldlt_max_error(&self) -> f64 {
        self.workspace.lock().unwrap().sparse.max_spd_error
    }
    /// Successful certified solves, RHS retries, and panel counts by width minus one.
    pub fn ldlt_stats(&self) -> (u64, u64, [usize; 32]) {
        let w = self.workspace.lock().unwrap();
        let h = self
            .core
            .plans
            .spd
            .get()
            .and_then(|r| r.as_ref().ok())
            .and_then(Option::as_ref)
            .map_or([0; 32], |p| p.histogram());
        (w.sparse.spd_hits, w.sparse.spd_retries, h)
    }
    pub fn traits(&self) -> Traits {
        self.core.traits
    }
    pub fn charges_at(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        let mut w = self.workspace.lock().unwrap();
        let mut q = self.builtin_charge(t, x, &mut w)?;
        self.add_native_charge(t, x, &mut w.native, &mut q)?;
        finite_sample(q)
    }

    fn add_native_charge(
        &self,
        t: f64,
        x: &[f64],
        native: &mut Option<WorkspaceNative>,
        q: &mut [f64],
    ) -> Result<()> {
        if let Some(n) = native {
            n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, false)?;
            for (a, b) in q.iter_mut().zip(&n.q) {
                *a += b;
            }
        }
        Ok(())
    }

    pub(crate) fn midpoint_state(&self, (state, report): (Vec<f64>, StageReport)) -> Vec<f64> {
        if let Some(b) = report.balance {
            self.workspace
                .lock()
                .unwrap()
                .newton_scratch
                .recycle_balance(b);
        }
        state
    }

    // The second ringing half-step only needs flow. Preserve the ordinary
    // native SAMPLE (including its bypass and limiter effects). On a cache
    // hit the expanded KCL check already evaluated exactly these rows.
    pub(crate) fn refined_flow(
        &self,
        t: f64,
        (x, report): (Vec<f64>, StageReport),
        flow: &mut FlowScratch,
    ) -> Result<Vec<f64>> {
        if !report.balance.as_ref().is_some_and(|b| {
            b.total_charge.is_some()
                && b.time.to_bits() == t.to_bits()
                && self.core.devices.is_empty()
                && self.core.smooth.is_empty()
        }) {
            let x = self.midpoint_state((x, report));
            self.flow_into(t, &x, flow)?;
            return Ok(x);
        }
        let mut balance = report.balance.unwrap();
        let mut w = self.workspace.lock().unwrap();
        let native = w.native.as_mut().unwrap();
        native.eval(
            t,
            &x,
            EvalMode::SAMPLE.with_sources(DcTerms::CLEAN),
            self.core.gmin,
            false,
        )?;
        if native.generation == balance.generation {
            std::mem::swap(&mut flow.r, &mut balance.flow);
        } else {
            self.physical_flow_into(t, &x, DcTerms::CLEAN, true, Some(native), None, flow);
            finite_sample(&flow.r)?;
        }
        w.newton_scratch.recycle_balance(balance);
        Ok(x)
    }

    // Fold the midpoint directly into the second TR-BDF2 history. A native
    // sample still needs its model image, even with a verified balance.
    pub(crate) fn stage_history(
        &self,
        t: f64,
        x: &[f64],
        report: StageReport,
        out: &mut [f64],
        flow: Option<&mut FlowScratch>,
        history: impl Fn(usize, f64) -> f64 + Sync,
    ) -> Result<()> {
        let mut balance = report.balance.filter(|b| b.time.to_bits() == t.to_bits());
        let mut w = self.workspace.lock().unwrap();
        let mut flow = flow;
        if !self.traits().nl_charge && balance.is_none() {
            self.transient_charge()
                .map_linear(x, w.workers, out, |i, q| {
                    if !q.is_finite() {
                        return Err(error("non-finite DAE residual or charge"));
                    }
                    Ok(history(i, q))
                })?;
        } else {
            let Workspace {
                native,
                workers,
                newton_scratch: scratch,
                ..
            } = &mut *w;
            // eval checks time, bias and gmin bits and the arena generation.
            // A miss (including a rollback or a Jacobian upgrade) gives the
            // new sample a different generation from the verified balance.
            let probe = balance.as_mut().and_then(|b| b.probe.as_mut()).filter(|p| {
                p.matches(x, self.core.gmin)
                    && native.as_ref().is_some_and(|n| n.generation.is_none())
            });
            let verified = if let Some(p) = probe {
                std::mem::swap(&mut native.as_mut().unwrap().q, &mut p.q);
                true
            } else if let Some(n) = native {
                if let Some(generation) = balance.as_ref().and_then(VerifiedBalance::native_sample)
                {
                    // Validate under the arena lock, even with bypass enabled.
                    // An ordinary SAMPLE can otherwise replay the callback.
                    let (current, _) =
                        n.sample_endpoint(t, x, self.core.gmin, Some(generation), false)?;
                    current && balance.as_ref().is_some_and(|b| b.generation.is_some())
                } else {
                    n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, false)?;
                    false
                }
            } else {
                balance.is_some()
            };
            if let Some(mut b) = balance {
                // Pure linear flow uses the stamped matrix product instead
                // of branch accumulation and has its own rounding order.
                if verified && (native.is_some() || !self.core.devices.is_empty()) {
                    if let Some(dst) = flow.take() {
                        std::mem::swap(&mut dst.r, &mut b.flow);
                        if b.total_charge.is_none() {
                            finite_sample(&dst.r)?;
                        }
                    }
                }
                // A verified reduced balance has already rounded and checked
                // each total. The requested flow was transferred above.
                if let Some(total) = b.total_charge.as_ref().filter(|_| verified) {
                    debug_assert!(flow.is_none());
                    for (i, (dst, &value)) in out.iter_mut().zip(total.iter()).enumerate() {
                        *dst = history(i, value);
                    }
                    scratch.recycle_balance(b);
                    return Ok(());
                }
                scratch.recycle_balance(b);
            }
            let q = &mut scratch.charge;
            if !verified {
                self.builtin_charge_into(t, x, *workers, q, &mut scratch.flow)?;
            }
            let checked = |i, value: f64| {
                if !value.is_finite() {
                    return Err(error("non-finite DAE residual or charge"));
                }
                Ok(history(i, value))
            };
            if let Some(n) = native {
                for (i, ((dst, &builtin), &extra)) in
                    out.iter_mut().zip(q.iter()).zip(&n.q).enumerate()
                {
                    *dst = checked(i, builtin + extra)?;
                }
            } else {
                for (i, (dst, &value)) in out.iter_mut().zip(q.iter()).enumerate() {
                    *dst = checked(i, value)?;
                }
            }
        }
        drop(w);
        if let Some(dst) = flow {
            self.flow_into(t, x, dst)?;
        }
        Ok(())
    }
    #[cfg(test)]
    pub(crate) fn sample_endpoint(
        &self,
        t: f64,
        x: &[f64],
        report: StageReport,
        storage: bool,
    ) -> Result<EndpointSample> {
        let mut sample = EndpointSample::default();
        self.sample_endpoint_into(t, x, report, storage, &mut sample)?;
        Ok(sample)
    }

    pub(crate) fn sample_endpoint_into(
        &self,
        t: f64,
        x: &[f64],
        report: StageReport,
        storage: bool,
        sample: &mut EndpointSample,
    ) -> Result<()> {
        let _timer = crate::profiling::Other::EndpointCopy.enter();
        let mut w = self.workspace.lock().unwrap();
        w.reduced_entry_image = None;
        let mut balance = report.balance.filter(|b| b.time.to_bits() == t.to_bits());
        let probe = balance.as_mut().and_then(|b| b.probe.as_mut()).filter(|p| {
            p.matches(x, self.core.gmin)
                && w.native.as_ref().is_some_and(|n| n.generation.is_none())
        });
        let exclusive = w
            .native
            .as_ref()
            .is_some_and(|n| Arc::strong_count(&n.pool) == 1);
        sample.native = if let Some(p) = probe {
            let n = w.native.as_mut().unwrap();
            std::mem::swap(&mut n.q, &mut p.q);
            std::mem::swap(&mut n.local_charge, &mut p.local);
            p.image.take()
        } else if let Some(n) = &mut w.native {
            let verified = balance.as_ref().and_then(VerifiedBalance::native_sample);
            let (current, image) =
                n.sample_endpoint(t, x, self.core.gmin, verified, self.stateful())?;
            // Re-evaluate built-ins unless the whole balance is still valid.
            if !current || balance.as_ref().is_some_and(|b| b.generation.is_none()) {
                if let Some(b) = balance.take() {
                    w.newton_scratch.recycle_balance(b);
                }
            }
            image
        } else {
            None
        };
        // Release the previous trial before choosing a writable history
        // buffer. Accepted stencils and snapshots keep their own Arc.
        sample.native_truncation = None;
        if let Some(mut b) = balance {
            // Return the preceding trial's allocations to Newton for the next
            // balance check, even if this candidate later fails the LTE test.
            std::mem::swap(&mut sample.flow, &mut b.flow);
            sample.bound_step = b.bound_step;
            if let Some(total) = &mut b.total_charge {
                // A current native generation and successful physical screen
                // certify finite total charge and flow. Preserve the separate
                // built-in and device-local LTE samples in registration order.
                sample.charge = EndpointCharge::Merged(total.rows.clone());
                sample.native_truncation = storage.then(|| {
                    let local = &w.native.as_ref().unwrap().local_charge;
                    Arc::get_mut(&mut total.storage).unwrap()[total.rows.len()..]
                        .copy_from_slice(local);
                    total.storage.clone()
                });
                w.newton_scratch.recycle_balance(b);
                if exclusive
                    && self.core.replayable_limiters
                    && !self.core.osdi_accept
                    && !self.core.osdi05
                {
                    if let Some(image) = &sample.native {
                        w.native.as_mut().unwrap().remember_endpoint(image);
                    }
                }
                return Ok(());
            }
            std::mem::swap(sample.charge.buffer(), &mut b.builtin_charge);
            w.newton_scratch.recycle_balance(b);
        } else {
            let charge = sample.charge.buffer();
            self.transient_charge().linear_into(x, w.workers, charge)?;
            if self.evolution.is_none() && w.native.is_none() && self.core.devices.is_empty() {
                self.linear_flow_into(t, x, &mut w, &mut sample.flow)?;
                sample.bound_step = self.core.line_bound;
            } else {
                let w = &mut *w;
                let flow = &mut w.newton_scratch.flow;
                sample.bound_step = self.physical_flow_into(
                    t,
                    x,
                    DcTerms::CLEAN,
                    true,
                    w.native.as_ref(),
                    Some(FlowRequest::Charge(charge, None, w.workers)),
                    flow,
                );
                std::mem::swap(&mut sample.flow, &mut flow.r);
            }
        }
        let charge = sample.charge.buffer();
        if let Some(n) = &w.native {
            if storage {
                // Save the separate LTE stencil before forming total MNA
                // charge. Check the rounded sum and flow during that pass.
                let mut peak = 0_u64;
                sample.native_truncation = Some(sample.storage.write(
                    charge.len() + n.local_charge.len(),
                    |out| {
                        let (builtin, local) = out.split_at_mut(charge.len());
                        for (((dst, q), &extra), &f) in
                            builtin.iter_mut().zip(charge).zip(&n.q).zip(&sample.flow)
                        {
                            *dst = *q;
                            *q += extra;
                            peak = peak.max(q.abs().to_bits()).max(f.abs().to_bits());
                        }
                        local.copy_from_slice(&n.local_charge);
                    },
                ));
                return finite_sample([f64::from_bits(peak)]).map(|_| ());
            }
            let mut peak = 0_u64;
            for ((q, &extra), &f) in charge.iter_mut().zip(&n.q).zip(&sample.flow) {
                *q += extra;
                peak = peak.max(q.abs().to_bits()).max(f.abs().to_bits());
            }
            return finite_sample([f64::from_bits(peak)]).map(|_| ());
        }
        finite_sample(&sample.flow)?;
        finite_sample(charge)?;
        Ok(())
    }
    fn builtin_charge(&self, t: f64, x: &[f64], w: &mut Workspace) -> Result<Vec<f64>> {
        let mut q = Vec::new();
        self.builtin_charge_into(t, x, w.workers, &mut q, &mut w.newton_scratch.flow)?;
        Ok(q)
    }

    fn builtin_charge_into(
        &self,
        t: f64,
        x: &[f64],
        workers: usize,
        q: &mut Vec<f64>,
        scratch: &mut FlowScratch,
    ) -> Result<()> {
        self.transient_charge().linear_into(x, workers, q)?;
        if self.core.traits.nl_charge {
            for dev in &self.core.devices {
                if !dev.0.has_nonlinear_charge() {
                    continue;
                }
                let stamp = scratch.sample(&*dev.0, t, x);
                for (&i, &v) in dev.0.nodes().iter().zip(&stamp.q) {
                    inject(q, self.core.representative(i), v);
                }
            }
        }
        Ok(())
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
    pub(crate) fn integrator_atol(&self, i: usize, vntol: f64) -> Option<f64> {
        if i >= self.core.init.len() {
            // Refer the voltage and current budgets back to Q = x through
            // the output gains. Keep unit resolution for unobserved states.
            let states = &self.core.implicit_storage;
            let k = states.binary_search_by_key(&i, |&(row, _)| row).ok()?;
            let [voltage, current] = states[k].1;
            let absolute = vntol / voltage.max(1.);
            Some(if current > 0. {
                absolute.min(self.current_tolerance() / current)
            } else {
                absolute
            })
        } else {
            self.integrator_storage(i)
                .then(|| self.absolute_charge_tolerance(i))
        }
    }
    pub(crate) fn thermal_charge_atol(&self, i: usize) -> f64 {
        if self.core.thermal[i] {
            thermal_energy_tolerance(self.core.heat_capacity[i])
        } else {
            0.
        }
    }
    #[inline]
    pub(crate) fn source_branch(&self, i: usize) -> bool {
        self.core.current_rows[i]
    }
    // Exclude imposed voltages, explicit current drives and non-electrical
    // equations from the single-pole estimate. Check plate motion per step.
    pub(crate) fn decay_rows(&self) -> Vec<usize> {
        let mut driven = vec![false; self.core.init.len()];
        let mut mark = |node: Node| {
            if node != GROUND {
                driven[self.core.representative(node).0] = true;
            }
        };
        for &(p, n, _) in &self.core.sources {
            mark(p);
            mark(n);
        }
        for law in &self.core.kvl {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            mark(p);
            mark(n);
        }
        for port in &self.core.norton_ports {
            mark(port.node);
            mark(port.return_node);
        }
        (0..self.physical_unknowns())
            .filter(|&i| {
                !driven[i]
                    && !self.modal_slot(i)
                    && !self.source_branch(i)
                    && !self.core.thermal[i]
                    && self.differential(i)
                    && !self.diffusion_row(i)
            })
            .collect()
    }

    // A voltage source carries the quantization error of k*Q on either
    // incident KCL row. Its own KVL row has voltage units.
    fn voltage_source_pins(&self, i: usize) -> Option<[Node; 2]> {
        let index = self
            .core
            .kvl
            .binary_search_by_key(&Node(i), |law| law.row)
            .ok()?;
        let law = &self.core.kvl[index];
        law.source?;
        let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
        Some([p, n].map(|pin| self.residual_row(pin)))
    }
    fn ideal_jumpers(&self) -> impl Iterator<Item = (Node, Node, Node)> + '_ {
        self.core.resistor_branches.iter().filter_map(|(&i, &row)| {
            let (p, n, r) = self.core.resistors[i];
            (r == 0.).then_some((row, p, n))
        })
    }

    pub(crate) fn drives_differentiated_charge(&self, i: usize) -> bool {
        // Every series branch can carry the same differentiated charge.
        // Ground terminates the path, so independent supplies do
        // not lose their algebraic LTE checks.
        self.core.plans.charge_branches.get_or_init(|| {
            let dim = self.core.init.len();
            let mut sets = circuit_components::Components::new(dim + 1);
            let mut branches = Vec::new();
            let sources = self
                .core
                .kvl
                .iter()
                .filter(|law| law.is_voltage_source)
                .map(|law| {
                    let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
                    let meter = law
                        .source
                        .is_some_and(|s| matches!(self.core.sources[s].2, Source::Dc(0.)));
                    (law.row, p, n, meter)
                });
            let jumpers = self.ideal_jumpers().map(|(row, p, n)| (row, p, n, true));
            for (row, p, n, meter) in sources.chain(jumpers) {
                let [p, n] = [p, n].map(|pin| self.residual_row(pin));
                if p != GROUND && n != GROUND {
                    sets.join(p.0, n.0);
                }
                branches.push((row, p.min(n), !meter || p.max(n) == GROUND));
            }
            // A native voltage contribution imposes the plate voltage too.
            // Register each terminal KCL receiving its branch current before
            // following series meters to built-in or native charge.
            for (layout, (recipe, _)) in self.core.layouts.iter().zip(self.core.recipes.iter()) {
                for (pin, flow, reactive) in layout.entries() {
                    if !reactive
                        && pin != GROUND
                        && layout.has_flow_row(flow.0)
                        && recipe.terminals.contains(&(pin.0 as u32))
                    {
                        branches.push((flow, self.residual_row(pin), true));
                    }
                }
            }
            // A floating chain of ammeters only observes the network current.
            // Keep its algebraic LTE check. A source imposing a plate voltage,
            // even through a series meter, differentiates linear charge and
            // can amplify roundoff without bound as the step shrinks.
            let mut imposed = vec![false; dim + 1];
            for &(_, pin, drives) in &branches {
                if drives && pin != GROUND {
                    imposed[sets.root(pin.0)] = true;
                }
            }
            for j in 0..dim {
                if self.device_storage(j)
                    || (imposed[sets.root(j)]
                        && self.core.q.lin.row(j).iter().any(|&(_, c)| c != 0.))
                {
                    sets.join(dim, j);
                }
            }
            // When self capacitance cancels, the opposite plate follows
            // a source derivative. Its supply current differentiates that
            // voltage again and need not start at the DC current.
            for row in self.feedthrough_rows() {
                for &(rail, cap) in self.core.q.lin.row(row.row) {
                    if cap != 0. {
                        sets.join(dim, rail);
                    }
                }
            }
            // Differential device laws may store a plate voltage in
            // a private rate equation rather than on the KCL row itself.
            for dev in &self.core.devices {
                if dev.0.has_nonlinear_charge() && !dev.0.charge_conserving_terminals() {
                    let nodes = dev.0.nodes();
                    for (col, &pin) in nodes.iter().enumerate() {
                        let pin = self.residual_row(pin);
                        if pin != GROUND
                            && (0..nodes.len()).any(|row| dev.0.charge_entry(row, col))
                        {
                            sets.join(dim, pin.0);
                        }
                    }
                }
            }
            let mut driven = vec![false; dim];
            for (row, pin, _) in branches {
                driven[row.0] |= pin != GROUND && sets.root(pin.0) == dim;
            }
            driven
        })[i]
    }
    // Independent sources fix the rail even through a series ammeter.
    // Only fixed rows qualify for the branch-order retry.
    fn rail_feeds(&self) -> &WireDrops {
        self.core.plans.rail_feeds.get_or_init(|| {
            let mut rails = WireDrops::new();
            if self.core.resistors.is_empty() || self.core.kvl.is_empty() {
                return rails;
            }
            let ground = self.core.init.len();
            let mut fixed = circuit_components::Components::new(ground + 1);
            for (law, _) in self.startup_voltage_sources() {
                let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
                fixed.join(p.0.min(ground), n.0.min(ground));
            }
            let reference = fixed.root(ground);
            for (index, &(p, n, r)) in self.core.resistors.iter().enumerate() {
                if p == GROUND
                    || n == GROUND
                    || p == n
                    || r <= 0.
                    || self.core.resistor_branches.contains_key(&index)
                {
                    continue;
                }
                for (pin, pad) in [(p, n), (n, p)] {
                    if fixed.root(pin.0) == reference
                        && !self.source_branch(pin.0)
                        && !self.core.thermal[pin.0]
                        && (!self.trap_storage(pin.0) || self.startup_rc(pin.0).is_some())
                    {
                        rails
                            .entry(pin.0)
                            .or_default()
                            .push((pin.0, pad.0, r.recip()));
                    }
                }
            }
            // A branch-order retry must leave every device stamp intact,
            // including any limiting corrections on its terminals.
            for &i in self.core.layouts.iter().flat_map(|l| l.rows()) {
                rails.remove(&i);
            }
            for pin in self.core.devices.iter().flat_map(|d| d.0.nodes()) {
                rails.remove(&pin.0);
            }
            rails
        })
    }

    fn rail_roundoff(&self, i: usize, y: &[f64]) -> Option<f64> {
        if self.evolution.is_some() || !self.core.shorts.is_empty() || !y[i].is_finite() {
            return None;
        }
        // G*Vi and -G*Vj cancel only for like-signed voltages. Count the
        // common part of each pair in card order. RELTOL already covers
        // the load current. A tap at zero contributes nothing.
        let mut cancelled = 0.;
        let drops = self
            .rail_feeds()
            .get(&i)
            .or_else(|| self.core.plans.shooting_wires.get(&i))?;
        for &(p, n, g) in drops {
            if !y[p].is_finite() || !y[n].is_finite() {
                return None;
            }
            if y[p].is_sign_positive() == y[n].is_sign_positive() {
                cancelled += g * y[p].abs().min(y[n].abs());
            }
        }
        let floor = 8. * f64::EPSILON * cancelled;
        (floor.is_finite() && floor > 0.).then_some(floor)
    }

    // Include quiet algebraic rails that can ramp later. A grounded linear
    // capacitor also permits branch-order evaluation, but only switch that
    // row when its own resistive cancellation already exhausts ABSTOL.
    pub(crate) fn retry_rail_rows(&mut self, bias: Option<&[f64]>) -> bool {
        if self.rail_rows.is_some()
            || !self.traits().nonlinear()
            || self.evolution.is_some()
            || !self.core.shorts.is_empty()
            || !self.core.smooth.is_empty()
        {
            return false;
        }
        let mut rows = Vec::new();
        let mut retry = bias.is_none();
        for &i in self.rail_feeds().keys() {
            let stiff = bias.is_some_and(|x| {
                self.rail_roundoff(i, x)
                    .is_some_and(|f| f > self.current_tolerance())
            });
            retry |= stiff;
            if stiff || !self.trap_storage(i) {
                rows.push(i);
            }
        }
        if !retry || rows.is_empty() {
            return false;
        }
        self.rail_rows = Some(rows.into());
        true
    }

    fn balance_roundoff(
        &self,
        w: &Workspace,
        i: usize,
        y: &[f64],
        reduced: Option<(&ReducedNewton, f64, &[f64])>,
    ) -> Option<f64> {
        if self.differential(i) {
            w.transient_roundoff(i, y, &self.core, reduced)
        } else {
            self.rail_roundoff(i, y)
        }
    }

    fn voltage_source_roundoff(
        &self,
        w: &Workspace,
        i: usize,
        y: &[f64],
        allow_charge: bool,
    ) -> Option<f64> {
        self.voltage_source_pins(i)?
            .into_iter()
            .filter(|&row| row != GROUND && (allow_charge || !self.differential(row.0)))
            .filter_map(|row| self.balance_roundoff(w, row.0, y, None))
            .reduce(f64::max)
    }
    #[inline]
    pub(crate) fn differential(&self, i: usize) -> bool {
        !self.transient_charge().pat.row_is_empty(i)
    }
    // A capacitor returned through a grounded ammeter still has only one
    // moving plate. Only a changing second voltage can feed through into Q.
    #[inline]
    pub(crate) fn coupled_charge(&self, i: usize, first: &[f64], last: &[f64]) -> bool {
        self.transient_charge()
            .pat
            .row(i)
            .iter()
            .any(|&(j, _)| j != i && first[j] != last[j])
    }

    // Overshoot relative to the distance from the start to the knee.
    // The largest overshoot corresponds to the first knot on the chord.
    // Ignore roundoff at the start so a landed knot cannot retrigger.
    pub(crate) fn charge_crossings<'a>(
        &'a self,
        first: &'a [f64],
        last: &'a [f64],
    ) -> impl Iterator<Item = (f64, ChargeKnee)> + 'a {
        // The builder records only nonlinear device knees. Check their
        // storage representatives after any ideal-short projection.
        self.core.q.corners.iter().filter_map(move |&(p, n, knee)| {
            if ![p, n]
                .into_iter()
                .map(|pin| self.residual_row(pin))
                .any(|row| row != GROUND && self.device_storage(row.0))
            {
                return None;
            }
            let v0 = voltage(first, p) - voltage(first, n);
            let v1 = voltage(last, p) - voltage(last, n);
            let eps = 32. * f64::EPSILON * knee.abs().max(v0.abs()).max(v1.abs());
            if (v0 - knee).abs() <= eps {
                return None;
            }
            let excess = if (v1 - knee).abs() <= eps {
                0.
            } else {
                let excess = (v1 - knee) / (knee - v0);
                (excess > 0.).then_some(excess)?
            };
            Some((
                excess,
                ChargeKnee {
                    terminals: [p, n],
                    voltage: knee,
                    // Continuing across the knee is only the initial guess.
                    rising: v0 < knee,
                },
            ))
        })
    }
    #[inline]
    pub(crate) fn has_diffusion(&self) -> bool {
        self.core.q.has_diffusion
    }
    #[inline]
    pub(crate) fn diffusion_row(&self, i: usize) -> bool {
        self.core.q.diffusion_rows[i]
    }
    // A voltage constraint (including an ammeter) may carry the entire
    // diffusion current even when neither terminal voltage alternates.
    #[inline]
    pub(crate) fn diffusion_branch(&self, i: usize) -> bool {
        self.has_diffusion()
            && self.source_branch(i)
            && !self.differential(i)
            && self
                .core
                .g
                .row(i)
                .iter()
                .any(|&(j, _)| self.diffusion_row(j))
    }
    pub(crate) fn history_lte(&self) -> &HistoryLte {
        self.evolution
            .as_ref()
            .map_or(&self.core.plans.history_lte, |m| &m.history)
            .get_or_init(|| HistoryLte {
                rows: (0..self.core.storage_rows.len())
                    .filter(|&i| self.history_storage_row(i))
                    .map(|i| (i, self.linear_capacitance(i)))
                    .collect(),
                caps: self
                    .history_capacitors()
                    .iter()
                    .filter(|&&(p, n, cap)| p != n && cap != 0.)
                    .map(|&(p, n, cap)| (p, n, cap, if p == GROUND { n.0 } else { p.0 }))
                    .collect(),
            })
    }

    pub(crate) fn history_storage_row(&self, i: usize) -> bool {
        self.has_charge_storage(i)
            && !self
                .transient_charge()
                .shared_caps
                .get(i)
                .copied()
                .unwrap_or(false)
    }
    // The algebraic feedback check only needs these rows, in physical
    // order, even when the charge stencil is cold or has been repaired.
    pub(crate) fn feedback_rows(&self) -> &[usize] {
        self.evolution
            .as_ref()
            .map_or(&self.core.plans.feedback_rows, |m| &m.feedback)
            .get_or_init(|| {
                (0..self.physical_unknowns())
                    .filter(|&i| {
                        !self.differential(i)
                            && !self.source_branch(i)
                            && self.evolution.as_ref().is_none_or(|m| !m.replaced[i])
                    })
                    .collect()
            })
    }
    // The diagonal sums incident linear capacitances. Flux and native rows
    // have their own scales, even if a linear capacitor shares a terminal.
    pub(crate) fn linear_capacitance(&self, i: usize) -> Option<f64> {
        if i >= self.core.q.lin.dim() || self.source_branch(i) || self.core.native_storage[i] {
            return None;
        }
        let cap = self.transient_charge().lin.get(i, i);
        (cap != 0.).then_some(cap)
    }
    // A local RC estimate is meaningful for a grounded linear storage row.
    // Coupled plates and device charge need the full trial solution.
    pub(crate) fn startup_rc(&self, i: usize) -> Option<(f64, f64)> {
        if self.evolution.is_some()
            || self.core.q.kind[i] != StorageKind::Linear
            || self.core.q.pat.row(i).len() != 1
        {
            return None;
        }
        let cap = self.linear_capacitance(i)?;
        let g = self.core.g.get(i, i);
        (cap > 0. && g > 0.).then(|| (cap, cap / g))
    }
    pub(crate) fn history_capacitors(&self) -> &[(Node, Node, f64)] {
        self.transient_charge()
            .history_caps
            .as_deref()
            .unwrap_or(&self.core.capacitors)
    }
    pub(crate) fn has_nonlinear_devices_and_caps(&self) -> bool {
        // After the first ramp sample, bound curvature in algebraic
        // outputs even when there are no charge rows to drive LTE.
        self.core.memoryless_nonlinear_ramp
            || (self.traits().nl_static
                && !self.core.devices.is_empty()
                && !self.core.capacitors.is_empty())
    }
    pub(crate) fn has_diodes(&self) -> bool {
        !self.core.diodes.is_empty()
    }

    // A current uncertainty of ABSTOL in a winding represents L * ABSTOL
    // of flux. At a switch edge, differencing that flux over h can dominate
    // the algebraic voltage at a nearly open diode. Keep the tightest bound
    // at a shared pin. The flux and all stored voltages retain their own LTE.
    fn diode_windings(&self) -> &BTreeMap<Node, f64> {
        self.core.plans.diode_windings.get_or_init(|| {
            let mut pins = BTreeMap::<Node, f64>::new();
            if self.switches.is_empty() || !self.has_diodes() || !self.has_inductors() {
                return pins;
            }
            let mut incident = BTreeMap::<Node, f64>::new();
            for &(p, n, _, l) in &self.core.inductors {
                for pin in [p, n] {
                    if pin != GROUND && self.core.q.pat.row_is_empty(pin.0) {
                        incident
                            .entry(pin)
                            .and_modify(|v| *v = v.min(l))
                            .or_insert(l);
                    }
                }
            }
            for d in self.core.diodes.iter().filter(|d| d.charge_device.is_none()) {
                let p = d.series_resistor.map_or(d.p, |r| self.core.resistors[r].0);
                if let Some(&l) = incident.get(&p) {
                    pins.insert(p, l);
                    pins.insert(d.p, l);
                }
                if let Some(&l) = incident.get(&d.n) {
                    pins.insert(d.n, l);
                }
            }
            // An ammeter separates a recovery junction from the switch
            // and leaves an algebraic copy of its voltage on the winding.
            for &pin in &self.core.q.switched_diffusion {
                if let Some(&l) = incident.get(&pin) {
                    pins.insert(pin, l);
                }
            }
            pins
        })
    }

    pub(crate) fn winding_voltage_atol(&self, i: usize, k: f64) -> f64 {
        self.diode_windings()
            .get(&Node(i))
            .map_or(0., |l| l * self.current_tolerance() * k)
    }

    // A diode's intrinsic KCL includes the current through its own RS.
    // Rounding at the external anode can therefore reach both junction
    // plates, including private bottom and sidewall nodes.
    fn diode_plates(&self) -> BTreeMap<usize, Vec<usize>> {
        let mut plates = BTreeMap::<usize, Vec<usize>>::new();
        let linear = |pin| {
            let pin = self.residual_row(pin);
            (pin != GROUND
                && !self.core.thermal[pin.0]
                && !self.source_branch(pin.0)
                && !self.core.q.lin.row_is_empty(pin.0))
            .then_some(pin.0)
        };
        let mut junction = |device: usize, anode| {
            let dev = &self.core.devices[device].0;
            if !dev.has_nonlinear_charge() {
                return;
            }
            for &pin in dev.nodes() {
                let row = self.residual_row(pin);
                if row != GROUND {
                    let rows = plates.entry(row.0).or_default();
                    rows.extend(dev.nodes().iter().copied().filter_map(linear));
                    if self.diffusion_row(row.0) {
                        rows.extend(linear(anode));
                    }
                }
            }
        };
        for diode in &self.core.diode_instances {
            match diode {
                DiodeInstance::Standard(i) => {
                    let d = &self.core.diodes[*i];
                    if let Some(device) = d.charge_device {
                        let anode = d.series_resistor.map_or(d.p, |r| self.core.resistors[r].0);
                        junction(device, anode);
                    }
                }
                DiodeInstance::Foundry {
                    pins, junctions, ..
                } => {
                    for device in junctions.clone() {
                        junction(device, pins[0]);
                    }
                }
            }
        }

        // TT * GMIN can be the only linear diagonal on a row that also
        // stores device charge. A shared gate, for example, couples the
        // two overlaps of a MOSFET. Stay within that charge stamp.
        if self.has_diffusion() && !plates.is_empty() {
            for Device(dev) in &self.core.devices {
                if !dev.has_nonlinear_charge() || !dev.charge_conserving_terminals() {
                    continue;
                }
                let nodes = dev.nodes();
                for (col, &bias) in nodes.iter().enumerate() {
                    if bias == GROUND {
                        continue;
                    }
                    let coupled = nodes
                        .iter()
                        .enumerate()
                        .filter_map(|(r, &pin)| dev.charge_entry(r, col).then_some(pin));
                    for pin in coupled.clone() {
                        let row = self.residual_row(pin);
                        if row != GROUND && self.diffusion_row(row.0) {
                            if let Some(rows) = plates.get_mut(&row.0) {
                                rows.extend(coupled.clone().filter_map(linear));
                            }
                        }
                    }
                }
            }
        }
        for rows in plates.values_mut() {
            rows.sort_unstable();
            rows.dedup();
        }
        plates
    }

    // At a junction, a rounded capacitive KCL balance on either terminal
    // perturbs the same diode charge. Bound the linear terms before they
    // cancel, even when both plates sit at almost the same DC potential.
    #[inline]
    pub(crate) fn diode_charge_roundoff(&self, i: usize, x: &[f64]) -> f64 {
        if self.core.diode_instances.is_empty()
            || self.core.q.kind.get(i) != Some(&StorageKind::Device)
            || self.core.thermal[i]
            || self.source_branch(i)
        {
            return 0.;
        }
        let plates = self
            .core
            .plans
            .diode_plates
            .get_or_init(|| self.diode_plates());
        let Some(rows) = plates.get(&i) else {
            return 0.;
        };
        rows.iter()
            .map(|&row| self.charge_scale(None, row, x, x, 0., 64. * f64::EPSILON))
            .fold(0., f64::max)
    }

    pub(crate) fn voltage_steps<'a>(
        &'a self,
        first: &'a [f64],
        last: &'a [f64],
    ) -> impl Iterator<Item = Node> + 'a {
        self.core
            .stepped_voltages
            .iter()
            .filter_map(move |&(row, p, n)| {
                let at = |x| voltage(x, p) - voltage(x, n);
                ((at(last) - at(first)).abs() > self.core.tolerances[2]).then_some(row)
            })
    }

    // A memoryless comparator stamps two flat levels. Check the law itself
    // so an unrelated behavioral device cannot turn ordinary curvature
    // into a step. Both current and voltage laws stamp their value in f[0].
    pub(crate) fn behavioral_jump(&self, samples: [(f64, &[f64]); 3]) -> bool {
        let mut local = Vec::new();
        let mut stamp = LocalStamp::default();
        self.core.devices.iter().any(|device| {
            let dev = &*device.0;
            if dev.behavioral_source().is_none() || dev.has_nonlinear_charge() {
                return false;
            }
            let mut flat = true;
            let [a, m, b] = samples.map(|(t, x)| {
                evaluate(dev, t, x, EvalMode::SAMPLE, &mut local, &mut stamp);
                flat &= stamp.jf[..local.len()].iter().all(|&d| d == 0.);
                stamp.f[0]
            });
            flat && a.is_finite() && b.is_finite() && a != b && (m == a || m == b)
        })
    }

    // Without a scheduled corner or a known clock, endpoint LTE can miss
    // an entire pulse. Probe the explicit time law at fixed accepted bias.
    // Keep long steps on flat and linear segments. At a bend, let the
    // integrator solve through the first off-chord sample and check LTE.
    pub(crate) fn behavioral_step_end(
        &self,
        start: f64,
        end: f64,
        x: &[f64],
        resolution: f64,
    ) -> f64 {
        let h = end - start;
        if self.core.aperiodic_behavioral_sources.is_empty() || h <= resolution {
            return end;
        }
        let intervals = (h / resolution).ceil().min(16.) as usize;
        let mut first = intervals;
        let mut local = Vec::new();
        let mut stamp = LocalStamp::default();
        for &i in &self.core.aperiodic_behavioral_sources {
            let dev = &*self.core.devices[i].0;
            let mut sample = |time| {
                evaluate(dev, time, x, EvalMode::SAMPLE, &mut local, &mut stamp);
                stamp.f[0]
            };
            let (a, b) = (sample(start), sample(end));
            let roundoff = 16. * f64::EPSILON * a.abs().max(b.abs());
            for j in 1..first {
                let t = start + h * (j as f64 / intervals as f64);
                let chord = a + (b - a) * ((t - start) / h);
                let value = sample(t);
                if !value.is_finite() || (value - chord).abs() > roundoff {
                    first = j;
                    break;
                }
            }
        }
        if first == intervals {
            end
        } else {
            start + h * (first as f64 / intervals as f64)
        }
    }
    /// Whether the assembled equations contain charge or flux storage,
    /// including linear windings lowered from behavioral expressions.
    pub fn has_storage(&self) -> bool {
        self.core.storage_rows.contains(&true)
    }

    pub(crate) fn has_charge_storage(&self, i: usize) -> bool {
        self.evolution
            .as_ref()
            .map_or(&self.core.storage_rows, |m| &m.storage)[i]
    }
    pub(crate) fn trap_storage(&self, i: usize) -> bool {
        self.has_charge_storage(i) || self.core.native_storage[i]
    }
    pub(crate) fn implicit_rows(&self) -> &[usize] {
        &self.core.implicit_rows
    }

    pub(crate) fn clamped_integrals(&self, t: f64, x: &[f64]) -> Result<Vec<usize>> {
        let mut w = self.workspace.lock().unwrap();
        w.invalidate_probe_jr();
        let n = w.native.as_mut().unwrap();
        n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, true)?;
        Ok(self
            .implicit_rows()
            .iter()
            .copied()
            .filter(|&i| n.integral_clamped(i, x[i]))
            .collect())
    }

    pub(crate) fn capacitance(&self, t: f64, x: &[f64]) -> Result<Matrix> {
        let mut w = self.workspace.lock().unwrap();
        let w = &mut *w;
        w.invalidate_probe_jr();
        if let Some(n) = &mut w.native {
            n.eval(t, x, EvalMode::SAMPLE, self.core.gmin, true)?;
        }
        Ok(self.total_capacitance(
            t,
            x,
            w.native.as_mut(),
            None,
            &[],
            &mut w.newton_scratch.flow,
        ))
    }
    fn total_capacitance(
        &self,
        t: f64,
        x: &[f64],
        native: Option<&mut WorkspaceNative>,
        prepared: Option<&[PreparedDevice]>,
        knees: &[ChargeKnee],
        scratch: &mut FlowScratch,
    ) -> Matrix {
        if self.core.devices.is_empty() {
            if let Some(n) = native {
                return n.capacitance();
            }
        }
        let mut c = self.transient_charge().lin.clone();
        if let Some(n) = native {
            n.clear_stale_jq();
            for i in 0..x.len() {
                for &(j, v) in n.jq.row(i) {
                    c.add(i, j, v);
                }
            }
        }
        for (index, dev) in self.core.devices.iter().enumerate() {
            if !dev.0.has_nonlinear_charge() {
                continue;
            }
            let nodes = dev.0.nodes();
            // Keep Q(x) continuous. Only select a side for dQ/dV on
            // matching branches, without nudging the operating point.
            let outgoing = knees
                .iter()
                .filter(|k| k.terminals == nodes)
                .find_map(|k| dev.0.outgoing_capacitance(k.voltage, k.rising))
                .map(|c| [c, -c, -c, c]);
            let jq: &[f64] = if let Some(ref pair) = outgoing {
                pair
            } else if let Some(devices) = prepared {
                &devices[index].out.jq
            } else {
                &scratch.sample(&*dev.0, t, x).jq
            };
            for (&i, row) in nodes.iter().zip(jq.chunks_exact(nodes.len())) {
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
            || self.arrival_near(t)
    }
    fn source_corner(&self, t: f64) -> bool {
        self.fixed_source_corner(t) || self.transitions.iter().any(|tr| tr.is_corner(t))
    }
    fn next_periodic_break(&self, t: f64) -> Option<f64> {
        if !self.core.has_periodic_source {
            return None;
        }
        self.core
            .sources
            .iter()
            .filter_map(|(_, _, s)| s.next_periodic_break(t))
            .min_by(f64::total_cmp)
    }
    pub(crate) fn fixed_corner(&self, t: f64) -> bool {
        self.fixed_source_corner(t)
            || self.line_history.iter().any(|h| h.corner(t))
            || self.next_segmented_break(t.next_down()) == Some(t)
            || self.arrival_near(t)
    }
    fn fixed_source_corner(&self, t: f64) -> bool {
        self.core
            .breaks
            .binary_search_by(|b| b.total_cmp(&t))
            .is_ok()
            || self.next_periodic_break(t.next_down()) == Some(t)
            || self.drivers.is_corner(t)
            || self
                .norton_drives
                .iter()
                .any(|r| r.next_break(t.next_down()) == Some(t))
    }
    fn analytic_sources(&self) -> impl Iterator<Item = &crate::AnalyticWaveform> {
        let stop = self.core.channel_stop;
        self.core
            .sources
            .iter()
            .filter_map(move |(_, _, source)| match source {
                Source::Analytic(wave) if wave.breaks()[0] < stop => Some(wave),
                _ => None,
            })
    }
    // Independent currents enter nodal charge balance directly. Voltage
    // sources instead drive a branch equation. Cache this for LTE trials.
    pub(crate) fn has_current_tone(&self) -> bool {
        *self.core.plans.current_tone.get_or_init(|| {
            self.core.sources.iter().any(|(p, _, source)| {
                (*p == GROUND || !self.source_branch(p.0))
                    && matches!(source, Source::Analytic(w) if w.max_frequency() > 0.)
            })
        })
    }
    // A forcing-only continuation keeps the accepted charge and native
    // history. Its matrix pattern is unchanged, but cached source metadata
    // and the checkpoint fingerprint belong to the previous forcing.
    fn edit_sources(&mut self) -> &mut [(Node, Node, Source)] {
        let core = Arc::make_mut(&mut self.core);
        core.plans.checkpoint_key.take();
        core.plans.current_tone.take();
        core.plans.prescribed_plates.take();
        core.plans.capacitive_drives.take();
        core.plans.exp_projection.take();
        &mut core.sources
    }

    // FRA runs on private replays. An additive RHS needs no new MNA
    // unknowns or breakpoints because the sine starts at zero.
    pub(crate) fn add_test_tone(&mut self, row: Node, tone: Source) {
        self.edit_sources();
        Arc::make_mut(&mut self.core).sources.push((row, GROUND, tone));
    }

    // Change only the AC swing on a private replay. Keep pulse edges and
    // sinusoidal bias, frequency and phase identical to the target strobe.
    pub(crate) fn scale_drive(&mut self, gain: f64) -> bool {
        let mut changed = false;
        for (_, _, src) in self.edit_sources() {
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
                Source::RepeatingPwl(p) => {
                    let value = src.value(start);
                    p.points
                        .iter()
                        .enumerate()
                        .all(|(i, &(t, v))| (i < p.repeat && t <= start) || v == value)
                }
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
        self.core.has_periodic_source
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

    fn device_forcing_repeats(&self, period: f64) -> bool {
        self.core.devices.iter().all(|d| {
            let (tones, complete) = d.0.forcing_tones();
            complete && tones.iter().all(|hz| whole_cycles(hz * period))
        })
    }

    pub(crate) fn envelope_laws(&self) -> impl Iterator<Item = &dyn DeviceEval> {
        self.core
            .devices
            .iter()
            .map(|d| d.0.as_ref())
            .filter(|d| d.needs_envelope_trace())
    }

    // A flat load permits clock skips only up to its next knot. Comparing
    // endpoint values alone would miss a pulse wholly inside a macro-step.
    pub(crate) fn periodic_until(&self, start: f64, period: f64) -> f64 {
        if !self.core.smooth.is_empty() || !self.device_forcing_repeats(period) {
            return start;
        }
        let mut limit = f64::INFINITY;
        for (_, _, src) in &self.core.sources {
            let next = match src {
                Source::Pwl(p) => p.get(p.partition_point(|&(t, _)| t <= start)).map(|k| k.0),
                _ if src.repeats(start, period) => continue,
                Source::Analytic(_) => return start,
                _ => src.next_periodic_break(start),
            };
            if src.slope(start) != 0. {
                return start;
            }
            limit = limit.min(next.unwrap_or(f64::INFINITY));
        }
        limit
    }

    fn forcing_repeats(&self, start: f64, period: f64) -> bool {
        let independent = self.core.sources.iter().all(|(_, _, s)| s.repeats(start, period));
        let devices = self.device_forcing_repeats(period);
        // Smooth callback sources expose values and slopes, but no symbolic
        // waveform. Compare both across the requested strobe at several phases.
        independent
            && devices
            && self.core.smooth.iter().all(|s| {
                let mut scale = [0_f64; 2];
                let mut mismatch = [0_f64; 2];
                for i in 0..32 {
                    let t = start + period * (i as f64 / 32.);
                    let (a, da) = s.sample_with_slope(t, SourceLimit::Normal);
                    let (b, db) = s.sample_with_slope(t + period, SourceLimit::Normal);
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

    /// Structural dependency block of each transient unknown, in solve order.
    /// Use declared flow and charge support so that a saturated device cannot
    /// hide a feedback path by having zero gain at the current bias.
    pub fn transient_dependency_blocks(&self) -> Result<Vec<usize>> {
        let core = &self.core;
        let mut pattern =
            ContactStencils::new(core, &self.switches, &self.drivers).flow_pattern(core, None);
        core.stamp_device_flow_pattern(&mut pattern);
        pattern.add_scaled(&core.q.pat, 1.);
        // A discrete switch changes its contact law outside Newton.
        for s in self.switches.iter() {
            if let Some((p, n)) = s.discrete_control() {
                for row in [s.p, s.n] {
                    stamp(&mut pattern, row, p, 1.);
                    stamp(&mut pattern, row, n, 1.);
                }
            }
        }
        core.stamp_short_pattern(&mut pattern);
        let mut blocks = vec![0; pattern.dim()];
        for (id, block) in crate::sparse_lu::dc_blocks(&pattern)?
            .into_iter()
            .enumerate()
        {
            for (_, column) in block {
                blocks[column] = id;
            }
        }
        Ok(blocks)
    }

    /// The voltage across an independent source is fixed by its waveform
    /// even if a nonlinear load draws a much narrower current pulse.
    pub fn is_prescribed_voltage(&self, p: Node, n: Node) -> bool {
        self.startup_voltage_sources().any(|(law, _)| {
            let (_, _, a, b, _) = self.core.linear_branches[law.voltage_term];
            (p, n) == (a, b) || (p, n) == (b, a)
        })
    }

    /// Storage elsewhere in the circuit does not bound the width of a driven nonlinear peak.
    pub fn has_driven_nonlinearity(&self, time: f64) -> bool {
        self.traits().nonlinear()
            && (self
                .core
                .sources
                .iter()
                .any(|(_, _, s)| !matches!(s, Source::Dc(_)))
                || self.core.devices.iter().any(|d| !d.0.is_time_invariant())
                || self.next_drive_break(time).is_some())
    }

    /// Absolute rail bound for a ground-referenced voltage starting from DC.
    /// At a voltage extremum, resistors, diodes and charge-free MOS1 channels
    /// can only conduct toward the other terminal. With only grounded storage,
    /// no node can cross the outermost supply. This says nothing about current
    /// peaks, or even the time at which the voltage reaches its maximum.
    pub fn soa_voltage_bound(&self, p: Node, n: Node) -> Option<f64> {
        let c = &self.core;
        let (node, _) = circuit_components::grounded_rail(p, n)?;
        if *c.current_rows.get(node.0)?
            || !c.ic_nodes.is_empty()
            || !c.capacitor_ic.is_empty()
            || c.source_bias.iter().any(Option::is_some)
            || c.controlled_sources != 0
            || c.sources.len() != c.kvl.len()
            || !self.transitions.is_empty()
            || !self.switches.is_empty()
            || !self.drivers.is_empty()
            || !c.norton_ports.is_empty()
            || !c.layouts.is_empty()
            || self.has_delay_history()
            || self.has_opaque_time_law()
            || c.devices.len() != c.mos1_group.len()
            || self.traits().nl_charge
            // SPICE R cards may stamp active negative conductances.
            || c.resistors.iter().any(|&(_, _, r)| !r.is_finite() || r < 0.)
            || c.mos1_group.iter().any(|(_, m)| m.lambda < 0. || m.kp < 0.)
            || c.capacitors.iter().any(|&(a, b, cap)| cap < 0. || (a != GROUND && b != GROUND))
        {
            return None;
        }
        let mut bound = 0_f64;
        for law in &c.kvl {
            let (_, _, a, b, _) = c.linear_branches[law.voltage_term];
            circuit_components::grounded_rail(a, b)?;
            let peak = match &c.sources[law.source?].2 {
                Source::Dc(v) => v.abs(),
                Source::Pwl(points) | Source::RepeatingPwl(RepeatingPwl { points, .. }) =>
                    points.iter().map(|(_, v)| v.abs()).fold(0., f64::max),
                Source::Pulse(p) => p.lo.abs().max(p.hi.abs()),
                Source::Analytic(w) => w.absolute_bound()?,
            };
            bound = bound.max(peak);
        }
        Some(bound)
    }

    pub(crate) fn has_driven_nonlinear_component(&self, time: f64, uic: bool) -> bool {
        // Releasing initial charge or flux can drive a nonlinear transition
        // even when every independent source stays at its DC value.
        if uic || !self.core.ic_nodes.is_empty() {
            return self.traits().nonlinear();
        }
        if !self.has_driven_nonlinearity(time) {
            return false;
        }
        let c = &self.core;
        if !self.has_storage() && !c.native_storage.contains(&true) {
            return true;
        }

        // Reuse the structural partition, including private device rows
        // and controls. Ground and fixed supply rails separate islands.
        let Ok(topology) = self.connected_components(&[]) else {
            return true;
        };
        let mut nonlinear = vec![false; c.init.len()];
        let mut driven = vec![self.next_drive_break(time).is_some(); c.init.len()];
        for &(p, n, ref source) in &c.sources {
            if !matches!(source, Source::Dc(_)) {
                for node in [p, n].into_iter().filter(|&n| n != GROUND) {
                    driven[node.0] = true;
                }
            }
        }
        for diode in &c.diodes {
            for node in [diode.p, diode.n].into_iter().filter(|&n| n != GROUND) {
                nonlinear[node.0] = true;
            }
        }
        for dev in &c.devices {
            for &node in dev.0.nodes().iter().filter(|&&n| n != GROUND) {
                nonlinear[node.0] |= dev.0.has_nonlinear_resist() || dev.0.has_nonlinear_charge();
                driven[node.0] |= !dev.0.is_time_invariant();
            }
        }
        for layout in c.layouts.iter() {
            for &row in layout.rows() {
                nonlinear[row] = true;
            }
        }
        // Even storage in this component can follow an ideal ramp exactly
        // and contribute no step error through a narrow conduction window.
        topology.components.iter().any(|rows| {
            rows.iter().any(|n| driven[n.0]) && rows.iter().any(|n| nonlinear[n.0])
        })
    }

    /// Compare energy-storage variables and device voltages to the initial
    /// bias. Algebraic supply currents alone can show displacement-current
    /// roundoff when a native charge stamp is divided by a tiny timestep.
    pub(crate) fn nonlinear_stress(&self, initial: &[f64], x: &[f64]) -> bool {
        let [_, ia, va] = self.newton_tolerances();
        let changed = |i: usize, tol: f64| {
            (initial[i] - x[i]).abs() > tol + 64. * f64::EPSILON * initial[i].abs().max(x[i].abs())
        };
        self.core.dc_voltage_rows.iter().any(|&i| changed(i, va))
            || self.inductor_branches().any(|n| changed(n.0, ia))
    }

    pub fn peak_refinement(&self) -> Option<&'static str> {
        self.traits().nonlinear().then_some(
            if self.traits().osdi || self.core.mos1_group.is_empty() {
                "voltage_split"
            } else {
                "mos_region"
            },
        )
    }

    pub(crate) fn split_peak_step(&self, a: &[f64], b: &[f64]) -> bool {
        // Subdivide both sides of cutoff, including intervals entirely inside
        // a narrow overlap. A sign change alone would miss its interior peak.
        self.core.mos1_group.iter().any(|(_, m)| {
            let (x, y) = (m.overdrive(a), m.overdrive(b));
            let distance = if x.signum() != y.signum() {
                0.
            } else {
                x.abs().min(y.abs())
            };
            // Scale the near-cutoff increment by the square-law current
            // sensitivity. A strong channel needs much finer voltage steps
            // than a small-signal transistor at the same overdrive.
            let beta = m.kp * m.w / m.l;
            let floor = (1.5e-10 / beta).sqrt().clamp(2e-7, 0.01);
            let fraction = if distance < 500. * floor { 0.01 } else { 0.15 };
            (x - y).abs() > floor + fraction * distance
        }) || self
            .core
            .dc_voltage_rows
            .iter()
            .any(|&i| (a[i] - b[i]).abs() > 0.01 + 0.05 * a[i].abs().max(b[i].abs()))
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
    // Device flux on branch currents does not make the nodal
    // capacitance nonlinear at a voltage source corner.
    pub(crate) fn nonlinear_nodal_charge(&self) -> bool {
        self.traits().osdi
            || (self.traits().nl_charge
                && self
                    .core
                    .q
                    .kind
                    .iter()
                    .enumerate()
                    .any(|(i, kind)| *kind == StorageKind::Device && !self.source_branch(i)))
    }

    // A constant ideal voltage drop transmits a slope to the other terminal.
    // Ground ends a path. Joining through it would couple unrelated supplies.
    fn capacitive_drives(&self) -> Vec<usize> {
        self.capacitive_drives_for((0..self.core.init.len()).filter(|&i| self.differential(i)))
    }

    fn capacitive_drives_for(&self, rows: impl Iterator<Item = usize>) -> Vec<usize> {
        let core = &self.core;
        if core.kvl.is_empty() || core.q.pat.nnz() == 0 {
            return Vec::new();
        }
        let dim = core.init.len();
        let mut sets = circuit_components::Components::new(dim + 1);
        let mut drives = Vec::new();
        for (law, index) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
            let [p, n] = [p, n].map(|node| core.representative(node));
            if matches!(core.sources[index].2, Source::Dc(_)) {
                if p != GROUND
                    && n != GROUND
                    && !self.transitions.iter().any(|tr| tr.branch == law.row)
                {
                    sets.join(p.0, n.0);
                }
            } else {
                drives.push((index, [p, n]));
            }
        }
        for (_, p, n) in self.ideal_jumpers() {
            let [p, n] = [p, n].map(|pin| self.residual_row(pin));
            if p != GROUND && n != GROUND {
                sets.join(p.0, n.0);
            }
        }
        // A grounded VCVS imposes a plate slope through its controls. Walk
        // backwards from charged components, including cascaded buffers,
        // without coupling a control to other loads through ground.
        let mut controls = BTreeMap::<usize, Vec<usize>>::new();
        for law in &core.kvl {
            let Some(term) = law.control_term else { continue };
            let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
            let Some((out, _)) = circuit_components::grounded_rail(p, n) else { continue };
            let (_, _, a, b, gain) = core.linear_branches[term];
            if gain == 0. || a == b {
                continue;
            }
            for node in [a, b] {
                if node != GROUND && !self.source_branch(node.0) {
                    controls.entry(sets.root(core.representative(out).0))
                        .or_default().push(sets.root(core.representative(node).0));
                }
            }
        }
        // Mark every component containing charge with a single extra root.
        let mut pending = Vec::new();
        for i in rows {
            pending.push(i);
            while let Some(node) = pending.pop() {
                let root = sets.root(node);
                if let Some(inputs) = controls.remove(&root) {
                    pending.extend(inputs);
                }
                sets.join(dim, root);
            }
        }
        drives
            .into_iter()
            .filter_map(|(index, terminals)| {
                terminals
                    .into_iter()
                    .any(|n| n != GROUND && sets.root(n.0) == dim)
                    .then_some(index)
            })
            .collect()
    }

    // A continuous voltage corner can jump the current supplying stored
    // charge. Dually, a current constraint on inductor flux can jump the
    // algebraic voltage across the winding. Project both at fixed Q.
    pub(crate) fn capacitive_source_corner(&self, t: f64) -> bool {
        // Match the rounding allowance used when landing on a stop a
        // few ulps beyond an independent source breakpoint.
        let before = (t - 8. * f64::EPSILON * t).next_down();
        if t != 0. && self.next_source_break(before).is_none_or(|edge| edge > t) {
            return false;
        }
        let changed = |source: &Source| {
            // A smooth derivative also varies between adjacent times.
            // Only its own onset or delayed edge can jump the constraint.
            if let Source::Analytic(wave) = source {
                if t != 0. && !wave.breaks().iter().any(|&edge| before < edge && edge <= t) {
                    return false;
                }
            }
            let incoming = if t == 0. { 0. } else { source.slope(before) };
            source.slope(t) != incoming
        };
        self.core
            .plans
            .capacitive_drives
            .get_or_init(|| self.capacitive_drives())
            .iter()
            .any(|&index| changed(&self.core.sources[index].2))
            || (!self.core.inductors.is_empty()
                && self.core.sources.iter().any(|(p, n, source)| {
                    // Voltage sources inject into a branch row. Independent
                    // currents inject into nodal KCL (in either orientation).
                    (*p == GROUND || !self.source_branch(p.0))
                        && [*p, *n]
                            .into_iter()
                            .any(|node| node != GROUND && !self.differential(node.0))
                        && changed(source)
                }))
    }

    // With exact cancellation of self capacitance, a row storing only
    // charge on driven rails is an algebraic constraint. Differencing that
    // charge injects a secant error into the solved voltage, which Trap then
    // differentiates a second time in the source current.
    pub(crate) fn feedthrough_history(&self, t: f64, k: f64, history: &mut [f64]) {
        for row in self.feedthrough_rows() {
            // F + k Q = history, with F = -dQ/dt at the endpoint.
            history[row.row] = row
                .terms
                .iter()
                .map(|&(index, cap)| {
                    let source = &self.core.sources[index].2;
                    let v = self.source_value(DcTerms::CLEAN, index, t, true);
                    // An incoming step owns the left slope at a waveform corner.
                    cap * (k * v - source.slope(t.next_down()))
                })
                .sum();
        }
    }

    fn feedthrough_rows(&self) -> &[Feedthrough] {
        self.core.plans.feedthrough.get_or_init(|| self.find_feedthrough_rows())
    }

    fn find_feedthrough_rows(&self) -> Vec<Feedthrough> {
        let q = &self.core.q.lin;
        let mut rows = Vec::new();
        if !self.core.shorts.is_empty() || !self.core.capacitors.iter().any(|c| c.2 < 0.) {
            return rows;
        }
        let mut rails = BTreeMap::new();
        for kvl in &self.core.kvl {
            let Some(index) = kvl.source else { continue };
            if kvl.control_term.is_some() || self.transitions.iter().any(|tr| tr.branch == kvl.row)
            {
                continue;
            }
            let (_, _, p, n, _) = self.core.linear_branches[kvl.voltage_term];
            if let Some((node, sign)) = circuit_components::grounded_rail(p, n) {
                rails.insert(node.0, (index, sign));
            }
        }
        for row in 0..q.dim() {
            if self.device_storage(row)
                || self.source_branch(row)
                || q.get(row, row) != 0.
                || rails.contains_key(&row)
            {
                continue;
            }
            let terms = q
                .row(row)
                .iter()
                .filter(|(_, v)| *v != 0.)
                .map(|&(j, c)| {
                    let &(index, sign) = rails.get(&j)?;
                    Some((index, c * sign))
                })
                .collect::<Option<Vec<_>>>();
            if let Some(terms) = terms.filter(|v| !v.is_empty()) {
                rows.push(Feedthrough { row, terms });
            }
        }
        rows
    }

    // For a prescribed voltage Euler returns a secant current. Carrying
    // that error into Trap makes it alternate forever. Where all plates
    // have prescribed slopes, KCL recovers the instantaneous source current
    // without perturbing any voltage or the charge used by the LTE stencil.
    fn prescribed_plates(&self) -> Vec<PrescribedPlate> {
        let mut plates = Vec::new();
        let mut drives = BTreeMap::new();
        for kvl in &self.core.kvl {
            let Some(index) = kvl.source else { continue };
            let (_, _, p, n, _) = self.core.linear_branches[kvl.voltage_term];
            // A merged KCL row need not belong to an individual plate.
            // Contacts elsewhere leave this voltage constraint intact.
            if self.core.shorts.iter().any(|&(keep, tie)| {
                [p, n]
                    .into_iter()
                    .any(|node| node != GROUND && (node == keep || node == tie))
            }) {
                continue;
            }
            let linear = |node: Node| {
                node != GROUND && self.differential(node.0) && !self.device_storage(node.0)
            };
            if kvl.control_term.is_some()
                || (!linear(p) && !linear(n))
                || self.transitions.iter().any(|tr| tr.branch == kvl.row)
                || self.branch_used_by_other_element(kvl)
            {
                continue;
            }
            if let Some((node, sign)) = circuit_components::grounded_rail(p, n) {
                drives.insert(node.0, (kvl.row.0, sign, index));
            } else if linear(p) && linear(n) {
                // A floating source also prescribes the charge across
                // parallel capacitors regardless of their common mode.
                let cap = self.core.q.lin.get(p.0, p.0);
                if [p, n].into_iter().all(|i| {
                    let row = self.core.q.lin.row(i.0);
                    row.len() == 2 && self.core.q.lin.get(i.0, i.0) == cap
                }) && self.core.q.lin.get(p.0, n.0) == -cap
                {
                    plates.push(PrescribedPlate {
                        row: p.0,
                        other: n,
                        branch: kvl.row.0,
                        sign: 1.,
                        terms: vec![(index, cap)],
                    });
                }
            }
        }
        plates.extend(drives.iter().filter_map(|(&row, &(branch, sign, _))| {
            let terms = self
                .core
                .q
                .lin
                .row(row)
                .iter()
                .map(|&(j, c)| {
                    let &(_, polarity, source) = drives.get(&j)?;
                    Some((source, polarity * c))
                })
                .collect::<Option<Vec<_>>>()?;
            Some(PrescribedPlate {
                row,
                other: GROUND,
                branch,
                sign,
                terms,
            })
        }));
        plates
    }

    pub(crate) fn recover_plate_currents(
        &self,
        times: std::ops::Range<f64>,
        first: &[f64],
        mid: &mut [f64],
        last: &mut [f64],
        flow: &mut [f64],
    ) {
        if self.core.capacitors.is_empty() {
            return;
        }
        for plate in self
            .core
            .plans
            .prescribed_plates
            .get_or_init(|| self.prescribed_plates())
        {
            // On a linear segment use the start slope, including when
            // the endpoint was rounded just beyond a waveform corner.
            let rate: f64 = plate
                .terms
                .iter()
                .map(|&(index, cap)| {
                    let source = &self.core.sources[index].2;
                    let t = match source {
                        Source::Analytic(wave) => wave
                            .breaks()
                            .iter()
                            .copied()
                            .filter(|&edge| times.start < edge && edge <= times.end)
                            .min_by(f64::total_cmp)
                            .map_or(times.end, f64::next_down),
                        _ => times.start,
                    };
                    cap * source.slope(t)
                })
                .sum();
            let i = plate.branch;
            let correction = plate.sign * (flow[plate.row] + rate);
            if correction != 0. {
                last[i] -= correction;
                flow[plate.row] = -rate;
                if plate.other != GROUND {
                    flow[plate.other.0] = rate;
                }
                mid[i] = 0.5 * (first[i] + last[i]);
            }
        }
    }

    // BE evaluates the conductance at the endpoint. Integrate the known
    // linear forcing separately, so a change of mesh cannot inject charge.
    // Only correct independent currents driving grounded capacitor rows.
    // Algebraic constraints (including voltage-source currents) must still
    // see the instantaneous endpoint drive.
    // Report whether the step needs an independent charge error estimate.
    fn euler_ramp_plate(&self, p: Node, n: Node) -> bool {
        let free_plate = |node: Node| {
            if node == GROUND {
                return true;
            }
            let i = node.0;
            self.core.q.pat.row(i).len() == 1
                && self.linear_capacitance(i).is_some()
                && !self
                    .core
                    .g
                    .row(i)
                    .iter()
                    .any(|&(j, _)| self.source_branch(j))
        };
        self.core.passive_rlc
            && self.core.shorts.is_empty()
            && self.switches.is_empty()
            && p != n
            && free_plate(p)
            && free_plate(n)
    }
    pub(crate) fn euler_ramp_history(&self, t: f64, end: f64, history: &mut [f64]) -> bool {
        if !self.core.passive_rlc
            || !self.core.shorts.is_empty()
            || !self.switches.is_empty()
            || self.core.q.pat.nnz() == 0
        {
            return false;
        }
        let mut corrected = false;
        for (p, n, source) in &self.core.sources {
            if !matches!(
                source,
                Source::Pwl(_) | Source::Pulse(_) | Source::RepeatingPwl(_)
            ) || !self.euler_ramp_plate(*p, *n)
            {
                continue;
            }
            // Breakpoints delimit each segment. At a repeating PWL seam
            // the outgoing slope belongs to the new segment.
            let correction = -0.5 * source.slope(t) * (end - t);
            if correction != 0. && correction.is_finite() {
                inject(history, *p, correction);
                inject(history, *n, -correction);
                corrected = true;
            }
        }
        corrected
    }

    // DeviceEval can conservatively declare a linear VCCS nonlinear. Keep
    // the ordinary PWL mesh for prescribed voltages and affine feedthrough.
    // Branch currents aren't part of the algebraic voltage error estimate.
    fn needs_ramp_samples(&self, start: f64, end: f64) -> bool {
        let mut bias = self.core.init.clone();
        let mut rails = BTreeMap::new();
        for (law, index) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            if let Some((node, sign)) = circuit_components::grounded_rail(p, n) {
                rails.insert(node, (sign, &self.core.sources[index].2));
            }
        }
        let free = |node: Node| node != GROUND && !rails.contains_key(&node);
        let mut local = Vec::new();
        for device in self.core.devices.iter().filter(|d| d.can_bend_ramp()) {
            let dev = &*device.0;
            let nodes = dev.nodes();
            if !nodes.iter().copied().any(free) {
                continue;
            }
            if !dev.is_time_invariant() {
                return true;
            }
            let mut sample = |t| {
                for &node in nodes {
                    if let Some(&(sign, source)) = rails.get(&node) {
                        bias[node.0] = sign * source.value(t);
                    }
                }
                let mut stamp = LocalStamp::default();
                evaluate(dev, t, &bias, EvalMode::SAMPLE, &mut local, &mut stamp);
                stamp
            };
            // Hold unknown voltages at the seed. Feedback through them
            // needs a solved interior point. A flat tangent alone cannot
            // distinguish a cutoff region from a linear transfer.
            let a = sample(start);
            if a.jf.iter().all(|&g| g == 0.)
                || a.jf
                    .iter()
                    .enumerate()
                    .any(|(i, &g)| g != 0. && free(nodes[i % nodes.len()]))
            {
                return true;
            }
            let m = sample(start + 0.5 * (end - start));
            let b = sample(end);
            if a.jf != m.jf
                || a.jf != b.jf
                || (0..nodes.len()).any(|i| {
                    let chord = 0.5 * a.f[i] + 0.5 * b.f[i];
                    let roundoff = 16. * f64::EPSILON * a.f[i].abs().max(b.f[i].abs());
                    !chord.is_finite() || !m.f[i].is_finite() || (m.f[i] - chord).abs() > roundoff
                })
            {
                return true;
            }
        }
        false
    }

    // Only the outgoing segment matters for the first BE step. A distant
    // short edge or an unrelated device breakpoint must not set this scale.
    pub(crate) fn source_ramp_duration(&self, t: f64) -> Option<f64> {
        if self.core.q.pat.nnz() == 0 && !self.core.memoryless_nonlinear_ramp {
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
                Source::RepeatingPwl(p) => ramp(&p.segment(t).0),
                Source::Pulse(pulse) => ramp(&pulse.points(t)),
                _ => None,
            })
            .min_by(f64::total_cmp)
            .filter(|&h| !self.core.memoryless_nonlinear_ramp || self.needs_ramp_samples(t, t + h))
    }

    // For a single grounded RC driven directly by a voltage ramp, the
    // full ramp supplies at most |ΔV| * duration / (2 R) incremental
    // charge. Use this reference only for small, fast edges. On a slow
    // ramp the impressed area can dwarf the entire capacitor swing.
    pub(crate) fn initial_rc_ramp_charge(&self, i: usize) -> Option<f64> {
        let core = &self.core;
        if !core.passive_rlc
            || !core.smooth.is_empty()
            || !self.switches.is_empty()
            || !core.shorts.is_empty()
            || !core.inductors.is_empty()
        {
            return None;
        }
        let ([(p, n, r)], [kvl], [(_, _, source)]) =
            (&core.resistors[..], &core.kvl[..], &core.sources[..])
        else {
            return None;
        };
        let (_, _, a, b, _) = core.linear_branches[kvl.voltage_term];
        let drive = if b == GROUND {
            a
        } else if a == GROUND {
            b
        } else {
            return None;
        };
        if !((*p == Node(i) && *n == drive) || (*n == Node(i) && *p == drive)) {
            return None;
        }
        let (cap, _) = self.startup_rc(i)?;
        let duration = self.source_ramp_duration(0.)?;
        let swing = (source.value(duration) - source.value(0.)).abs();
        let area = 0.5 * swing * duration / r;
        (area <= SPICE_STORAGE_REFERENCE && area <= 2. * cap * swing).then_some(area)
    }

    /// Shortest nonconstant PULSE or PWL ramp in seconds, or infinity if absent.
    pub fn min_source_edge_time(&self) -> f64 {
        self.min_source_edge_time_before(f64::INFINITY)
    }

    /// Full duration of the shortest nonconstant PULSE or PWL ramp starting
    /// strictly before `stop`, in seconds, or infinity if none starts by then.
    pub fn min_source_edge_time_before(&self, stop: f64) -> f64 {
        self.core
            .sources
            .iter()
            .map(|(_, _, source)| source.min_edge_time_before(stop))
            .fold(f64::INFINITY, f64::min)
    }

    /// Shortest positive interval between corners on a piecewise-linear source.
    pub fn min_source_interval(&self) -> f64 {
        self.min_source_interval_before(f64::INFINITY)
    }

    fn min_source_interval_before(&self, stop: f64) -> f64 {
        self.core
            .sources
            .iter()
            .map(|(_, _, source)| match source {
                Source::Pwl(points) | Source::RepeatingPwl(RepeatingPwl { points, .. }) => points
                    .windows(2)
                    .take_while(|w| w[0].0 < stop)
                    .map(|w| w[1].0 - w[0].0)
                    .filter(|width| *width > 0.)
                    .fold(f64::INFINITY, f64::min),
                Source::Pulse(p) => [
                    (0., p.rise),
                    (p.rise, p.width),
                    (p.rise + p.width, p.fall),
                    (p.active_duration(), p.period - p.active_duration()),
                ]
                .into_iter()
                .filter_map(|(start, width)| {
                    (p.delay + start < stop && width > 0.).then_some(width)
                })
                .fold(f64::INFINITY, f64::min),
                _ => f64::INFINITY,
            })
            .fold(f64::INFINITY, f64::min)
    }
    /// True when disk restore matched a historical transmission line fingerprint.
    pub fn uses_legacy_line_model(&self) -> bool {
        self.legacy_line_model
    }
    fn channel_element(&self, kind: zams_api::support::Kind) -> zams_api::support::Element<'_> {
        let site = self.core.nport_origin.as_ref();
        zams_api::support::Element {
            kind,
            name: site.map_or("nport", |(name, _)| name),
            origin: site.map(|(_, loc)| loc as &dyn std::fmt::Display),
        }
    }

    pub(crate) fn check_channels(&self, analysis: &str) -> Result<()> {
        use zams_api::support::{support, Kind};
        if !self.channels.is_empty() {
            support(self.channel_element(Kind::Nport), analysis).map_err(|e| error(e.to_string()))?;
        }
        Ok(())
    }

    pub(crate) fn reset_channels(&mut self, dc: bool, prepare_band: bool) -> Result<()> {
        self.legacy_line_model = false;
        // A nonmodal line with only static losses still cascades delays
        // and needs the ramp bound even when it has no fitted channels.
        if !self.channels.is_empty() {
            for channel in Arc::make_mut(&mut self.channels) {
                channel.reset(dc);
            }
        }
        if prepare_band && self.channels.iter().any(|c| c.fit_band_hz().is_some()) {
            let stop = self.core.channel_stop;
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
                    Source::Pulse(p) if p.lo != p.hi && p.delay < stop => {
                        // Even a triangular pulse has a third harmonic. Keep it
                        // inside the verified band of the segmented line so it
                        // cannot coincide with the first Bragg reflection.
                        pulse_band = pulse_band.max(3. / p.period);
                        p.period.recip()
                    }
                    Source::Analytic(w) => w.transient_bandwidth(stop),
                    _ => 0.,
                };
                hz = hz.max(rate).max(0.35 / source.min_edge_time_before(stop));
            }
            for channel in Arc::make_mut(&mut self.channels) {
                channel.prepare_band(hz, pulse_band)?;
            }
        }
        self.refresh_line_bound();
        Ok(())
    }
    pub(crate) fn source_extrema(&self, start: f64, end: f64) -> impl Iterator<Item = f64> + '_ {
        self.analytic_sources().filter_map(move |w| {
            let peak = w.sin_extremum(start, end)?;
            // Repeated step additions can miss a peak by many time ulps.
            // The signal error there is quadratic in phase. Within sqrt(eps)
            // of a source-limited step (at most 1/20 cycle), the endpoint
            // already samples the peak to roundoff in the amplitude.
            let margin = (f64::EPSILON.sqrt() * w.max_step()).min(0.25 * (end - start));
            (peak - start > margin && end - peak > margin).then_some(peak)
        })
    }

    pub(crate) fn max_source_step(&self) -> f64 {
        // The channel substeps resolve all incoming boundaries. Also
        // resolve the shortest driven pulse at the external ports, on
        // every subsequent reflection and on fixed as well as adaptive grids.
        let delay_limit = if self.channels.iter().any(|c| c.needs_delay_resolution()) {
            self.min_source_interval_before(self.core.channel_stop) / 16.
        } else {
            f64::INFINITY
        };
        self.analytic_sources()
            .map(crate::AnalyticWaveform::max_step)
            .chain([delay_limit])
            .fold((20. * self.device_tone_frequency()).recip(), f64::min)
    }

    // A series plate, ideal ammeter or Meyer gate has no single local
    // KCL correction. Its branch current requires differentiated KVL.
    // Return whether the outgoing slope changes at t and whether to
    // recover the instantaneous current on the following interval.
    pub(crate) fn exp_projection(&self, t: f64) -> (bool, bool) {
        let core = &self.core;
        if core.exp_edges.is_empty() || self.traits().osdi || self.active_spans().is_some() {
            return (false, false);
        }
        let edges = core.plans.exp_projection.get_or_init(|| {
            // Direct plates already have an exact local correction. A Meyer
            // model stores Q on auxiliary rate rows, so trace the physical
            // pins back to their drives as well.
            let mut covered = vec![false; core.init.len()];
            for plate in core
                .plans
                .prescribed_plates
                .get_or_init(|| self.prescribed_plates())
            {
                covered[plate.row] = true;
                if plate.other != GROUND {
                    covered[plate.other.0] = true;
                }
            }
            let rows = (0..core.init.len()).filter(|&i| !covered[i] && self.differential(i));
            let pins = core
                .sens_devices
                .ordinary()
                .iter()
                .filter_map(|(_, d)| {
                    if let sens::Device::Mos1(_, Some(gate), ..) = d {
                        Some(&gate.nodes[..4])
                    } else {
                        None
                    }
                })
                .flatten()
                .filter(|&&node| node != GROUND)
                .map(|&node| core.representative(node).0);
            self.capacitive_drives_for(rows.chain(pins))
                .into_iter()
                .filter_map(|i| match &core.sources[i].2 {
                    Source::Analytic(w) => w.exp_edges(),
                    _ => None,
                })
                .flatten()
                .collect()
        });
        let before = (t - 8. * f64::EPSILON * t).next_down();
        let corner = edges.iter().any(|&(delay, _)| before < delay && delay <= t);
        (corner, Self::exp_limit(edges, t).is_finite())
    }

    pub(crate) fn has_behavioral_sources(&self) -> bool {
        self.core.has_behavioral_sources
    }

    pub(crate) fn exp_step_limit(&self, time: f64) -> f64 {
        Self::exp_limit(&self.core.exp_edges, time)
    }

    fn exp_limit(edges: &[(f64, f64)], time: f64) -> f64 {
        let mut limit = f64::INFINITY;
        for &(delay, tau) in edges {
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

    pub(crate) fn initial_source_jump(&self) -> bool {
        self.core.source_jumps.first() == Some(&0.)
    }

    // Only the restart jumps. Ordinary pulse corners change slope only.
    fn pulse_resets_after(&self, start: f64) -> impl Iterator<Item = f64> + '_ {
        self.core.pulse_resets.iter().filter_map(move |&i| {
            let Source::Pulse(p) = &self.core.sources[i].2 else { return None };
            let next = p.points(start)[4].0;
            (next > start).then_some(next)
        })
    }

    /// First truncated PULSE restart strictly after the given time.
    pub fn next_pulse_reset(&self, start: f64) -> Option<f64> {
        self.pulse_resets_after(start).min_by(f64::total_cmp)
    }

    /// A truncated PULSE owns its new cycle's value at the exact restart.
    /// The dense step ending there still carries the incoming limit.
    pub fn is_pulse_reset(&self, time: f64) -> bool {
        self.pulse_resets_after(time.next_down()).any(|t| t == time)
    }

    // Only the incoming trial sees the left limit. Keep the actual time for
    // all other sources, device evaluations and coincident events.
    pub(crate) fn before_source_jump(&self, start: f64, end: f64) -> Option<Self> {
        let jumps = &self.core.source_jumps;
        let fixed = jumps.get(jumps.partition_point(|&t| t <= start)).copied();
        let periodic = self
            .core
            .periodic_current_jumps
            .iter()
            .filter_map(|&i| self.core.sources[i].2.next_periodic_break(start));
        let crossing = self
            .core
            .rate_guards
            .iter()
            .any(|g| g.changes(start, end))
            .then_some(end);
        let td = fixed
            .into_iter()
            .chain(self.next_pulse_reset(start))
            .chain(periodic)
            .chain(crossing)
            .min_by(f64::total_cmp)?;
        (td <= end).then(|| Self {
            source_limit: SourceLimit::Incoming { start, end, onset: Some(td) },
            ..self.clone()
        })
    }

    fn pwl_resets_at(&self, t: f64) -> impl Iterator<Item = f64> + '_ {
        self.core.pwl_resets.iter().filter_map(move |&i| {
            let Source::RepeatingPwl(p) = &self.core.sources[i].2 else { return None };
            p.reset_level(t).map(|(wrap, _)| wrap)
        })
    }

    // Exact wraps already publish the last point. Keep that same limit
    // through a coincident event projection if the stop rounded past it.
    pub(crate) fn before_pwl_jump(&self, step: std::ops::Range<f64>, sample: f64) -> Option<Self> {
        let std::ops::Range { start, end } = step;
        self.pwl_resets_at(end)
            .any(|wrap| start < wrap && wrap < sample)
            .then(|| Self {
                source_limit: SourceLimit::Incoming { start, end, onset: None },
                ..self.clone()
            })
    }

    pub(crate) fn clear_source_limit(&mut self) {
        self.source_limit = SourceLimit::Normal;
    }

    // Only the projection launching the next interval needs the repeat level.
    pub(crate) fn after_pwl_jump(&self, t: f64) -> Option<Self> {
        self.pwl_resets_at(t).next().map(|_| Self {
            source_limit: SourceLimit::OutgoingPwl(t),
            ..self.clone()
        })
    }

    fn source_value(&self, terms: DcTerms, index: usize, t: f64, tran: bool) -> f64 {
        let source = &self.core.sources[index].2;
        if let Some((_, level)) = self.source_limit.pwl_sample(source, t) {
            return level * terms.alpha;
        }
        if let SourceLimit::Incoming { start, onset: Some(td), .. } = self.source_limit {
            if t >= td {
                // Interpolate up to the first knot at the edge. Normal
                // evaluation selects the last knot for the outgoing state.
                match source {
                    Source::Analytic(w) if w.onset_jump() == Some(td) => return 0.,
                    Source::Pulse(p) => {
                        // The first coincident knot retains the incoming level
                        // even if the period truncates the rise or fall.
                        let points = p.points(start);
                        let reset = points[4].0;
                        if reset > start && reset <= t {
                            let i = points.partition_point(|&(time, _)| time < reset);
                            return points[i].1 * terms.alpha;
                        }
                    }
                    Source::Pwl(points) => {
                        let i = points.partition_point(|&(time, _)| time < td);
                        if let Some(&(_, level)) = points.get(i).filter(|p| p.0 == td) {
                            return level * terms.alpha;
                        }
                    }
                    Source::RepeatingPwl(p) => {
                        let [_, (time, level)] = p.segment(td.next_down()).0;
                        if time == td {
                            return level * terms.alpha;
                        }
                    }
                    _ => (),
                }
            }
        }
        terms.source_value(index, &self.core, t, tran)
    }

    fn next_source_break(&self, t: f64) -> Option<f64> {
        self.core
            .breaks
            .get(self.core.breaks.partition_point(|&v| v <= t))
            .copied()
            .into_iter()
            .chain(self.next_periodic_break(t))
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

    pub(crate) fn line_step_limit(&self) -> f64 {
        self.core.line_bound
    }

    pub(crate) fn coincident_break_end(&self, corner: f64, latest: f64) -> f64 {
        // Different line modes can return the same smooth reflection one
        // ulp apart. There is no intermediate time for a stage or secant.
        // Keep exact landings for jumps, delay taps and other event sources.
        let adjacent = corner.next_up();
        if self.core.tlines.len() >= 2 && adjacent <= latest {
            let (lines, taps) = self.line_history.split_at(self.core.tlines.len());
            if lines.iter().any(|h| h.corner(corner))
                && lines.iter().any(|h| h.corner(adjacent))
                && !taps.iter().any(|h| h.corner(corner))
                && !self.source_corner(corner)
                && self.next_segmented_break(corner.next_down()) != Some(corner)
                && !self.line_jump_arrives(corner)
            {
                return adjacent;
            }
        }
        self.coincident_pulse_end(corner, latest, true)
    }

    // Independent pulse clocks can compute the same edge a few ulps apart.
    // Fixed meshes retain all explicit knots and line arrivals.
    pub(crate) fn coincident_pulse_end(&self, corner: f64, latest: f64, adaptive: bool) -> f64 {
        if latest <= corner || !self.core.has_periodic_source {
            return corner;
        }
        let Some(next) = self.next_source_break(corner).filter(|&t| t <= latest) else {
            return corner;
        };
        let start = corner.next_down();
        // A PWL wrap and pulse reset can straddle the same decimal edge.
        // Avoid a one-ulp step while preserving each source's own limit.
        if !self.core.pwl_resets.is_empty()
            && self.next_pulse_reset(start).is_some_and(|t| t <= next)
            && self.next_source_break(next).is_none_or(|t| t > latest)
            && self.isolated_source_break(corner, next)
        {
            return next;
        }
        let mut pulse_end = None;
        for (_, _, source) in &self.core.sources {
            if let Source::RepeatingPwl(p) = source {
                if p.next_break(start).is_some_and(|t| t <= latest) {
                    return corner;
                }
            }
            let Source::Pulse(pulse) = source else {
                continue;
            };
            if let Some(edge) = pulse.next_break(start).filter(|&t| t <= latest) {
                if pulse.next_break(edge).is_some_and(|t| t <= latest) {
                    return corner;
                }
                pulse_end = Some(edge.max(pulse_end.unwrap_or(corner)));
            }
        }
        let Some(end) = pulse_end else { return corner };
        let knots = &self.core.breaks;
        let first = knots.partition_point(|&v| v < corner);
        if let Some(&knot) = knots.get(first).filter(|&&t| t <= latest) {
            // Only adaptive steps can combine a pulse and a continuous fixed
            // corner. Both latest edges can be one ULP after an earlier
            // pulse. Require adjacent times with no second
            // fixed knot or repeating seam hidden in the rounding window.
            if adaptive
                && knot.max(end) == corner.next_up()
                && knots.get(first + 1).is_none_or(|&t| t > latest)
                && self
                    .core
                    .source_jumps
                    .binary_search_by(|t| t.total_cmp(&knot))
                    .is_err()
                && self
                    .next_event_break(start)
                    .is_none_or(|t| t > corner.next_up())
            {
                return corner.next_up();
            }
            if knot <= end {
                return corner;
            }
        }
        if self.next_drive_break(start).is_some_and(|t| t <= end)
            || self.next_segmented_break(start).is_some_and(|t| t <= end)
        {
            return corner;
        }
        // A smooth line reflection can round to the immediate predecessor
        // of the pulse edge. There is no representable time between them.
        if self.line_history.iter().enumerate().any(|(i, h)| {
            h.next_break(start).is_some_and(|t| {
                t <= end
                    && (!adaptive
                        || i >= self.core.tlines.len()
                        || t != corner
                        || corner.next_up() != end)
            })
        }) || self.line_jump_arrives(corner)
        {
            return corner;
        }
        end
    }

    // Driver events and waves in flight have exact arrival times. A
    // single source corner can share the stop with independent PWL wraps,
    // but never hide a second knot of the same source or a short pulse.
    pub(crate) fn isolated_source_break(&self, corner: f64, limit: f64) -> bool {
        let start = corner.next_down();
        if self.next_exact_event(start).is_some_and(|t| t <= limit) {
            return false;
        }
        if self.next_source_break(corner).is_none_or(|t| t > limit) {
            return true;
        }
        if !self.pwl_resets_at(limit).any(|wrap| wrap >= corner) {
            return false;
        }
        let knots = &self.core.breaks;
        let i = knots.partition_point(|&t| t < corner);
        if knots.get(i + 1).is_some_and(|&t| t <= limit) {
            return false;
        }
        let mut other = knots.get(i).copied().filter(|&t| t <= limit);
        for (_, _, source) in &self.core.sources {
            let Some(edge) = source.next_periodic_break(start).filter(|&t| t <= limit) else {
                continue;
            };
            if source.next_periodic_break(edge).is_some_and(|t| t <= limit) {
                return false;
            }
            if matches!(source, Source::RepeatingPwl(p) if p.reset_level(limit).is_some_and(|(wrap, _)| wrap == edge)) {
                continue;
            }
            if other.replace(edge).is_some_and(|t| t != edge) {
                return false;
            }
        }
        true
    }

    pub(crate) fn arrival_near(&self, t: f64) -> bool {
        self.channels.iter().any(|c| c.arrival_near(t))
    }

    // Repeated additions of TD can put a smooth reflection on either
    // side of a source edge. Allow one rounding per flight within the
    // integrator's endpoint window. Keep jumps and other events exact.
    fn smooth_line_near(&self, arrival: f64, edge: f64) -> bool {
        let start = arrival.next_down();
        self.core
            .tlines
            .iter()
            .zip(self.line_history.iter())
            .any(|(line, h)| {
                let td = line.spec.td;
                let additions = (edge / td).max(8.);
                (arrival - edge).abs() <= (additions * f64::EPSILON * edge).min(0.25 * td)
                    && h.corner(arrival)
            })
            && !self.line_jump_arrives(arrival)
            && !self.tap_corner(arrival)
            && self.next_source_break(start) != Some(arrival)
            && self.next_drive_break(start) != Some(arrival)
            && self.next_segmented_break(start) != Some(arrival)
    }

    // A caller stop or another source can spell the same PWL corner one
    // ulp earlier. Never consume a jump, a scheduled event or two knots of
    // the same ramp. Digital replay needs both the host stop and the
    // source knot to reproduce the original mesh, even in adaptive mode.
    pub(crate) fn adjacent_pwl_corner(&self, t: f64, next: f64) -> bool {
        if next != t.next_up()
            || !self.drivers.is_empty()
            || self
                .core
                .source_jumps
                .binary_search_by(|b| b.total_cmp(&next))
                .is_ok()
            || self.next_event_break(t) == Some(next)
            || self.next_periodic_break(t) == Some(next)
        {
            return false;
        }
        let mut found = false;
        for (_, _, source) in &self.core.sources {
            match source {
                Source::Pwl(points) => {
                    let i = points.partition_point(|&(time, _)| time < next);
                    if points.get(i).is_some_and(|p| p.0 == next) {
                        if i > 0 && points[i - 1].0 == t {
                            return false;
                        }
                        found = true;
                    }
                }
                Source::Analytic(w) if w.breaks().contains(&next) => return false,
                _ => (),
            }
        }
        found
    }

    // The source has already landed. Do not follow it with a C/h stamp
    // across a rounding gap that can swamp the resistive return.
    pub(crate) fn next_transient_break(&self, t: f64, limit: f64, slack: f64) -> Option<f64> {
        let mut next = self.next_step_break(t, limit)?;
        if next < limit && next - t <= slack && self.adjacent_pwl_corner(t, next) {
            next = self.next_step_break(next, limit)?;
        }
        if next - t <= slack
            && !self.core.tlines.is_empty()
            && self.next_source_break(t.next_down()) == Some(t)
        {
            while next < limit && next - t <= slack && self.smooth_line_near(next, t) {
                next = self.next_step_break(next, limit)?;
            }
        }
        Some(next)
    }

    // An early arrival can share the next source corner or requested stop.
    // Moving the cap here preserves the integrator's history restart.
    pub(crate) fn coincident_line_end(&self, corner: f64, limit: f64, latest: f64) -> Option<f64> {
        if self.core.tlines.is_empty() {
            return None;
        }
        let edge = self.next_source_break(corner).unwrap_or(limit).min(limit);
        if edge > latest {
            return None;
        }
        let mut next = corner;
        while next < edge {
            if !self.smooth_line_near(next, edge) {
                return None;
            }
            next = self.next_break(next).unwrap_or(limit);
        }
        Some(edge)
    }

    // Every event except arrivals that can share a nearby endpoint.
    fn next_exact_event(&self, t: f64) -> Option<f64> {
        self.next_drive_break(t)
            .into_iter()
            .chain(
                self.channels
                    .iter()
                    .filter(|c| !c.merges_arrivals())
                    .filter_map(|c| c.next_break(t)),
            )
            .chain(self.line_history.iter().filter_map(|h| h.next_break(t)))
            .min_by(f64::total_cmp)
    }

    /// Next breakpoint for a step from `t`. A delayed n-port arrival within
    /// roundoff of `t` is already behind it. One just before another stop or
    /// `limit` moves there, instead of leaving a step of a few ulps.
    pub(crate) fn next_step_break(&self, t: f64, limit: f64) -> Option<f64> {
        if !self.channels.iter().any(|c| c.merges_arrivals()) {
            return self.next_break(t);
        }
        let exact = self
            .next_source_break(t)
            .into_iter()
            .chain(self.next_exact_event(t))
            .min_by(f64::total_cmp);
        let after = t + crate::passive::arrival_roundoff(t);
        let arrival = self
            .channels
            .iter()
            .filter(|c| c.merges_arrivals())
            .filter_map(|c| c.next_break(after))
            .min_by(f64::total_cmp);
        let stop = exact.map_or(limit, |e| e.min(limit));
        match arrival {
            Some(a) if a <= stop && stop - a <= crate::passive::arrival_roundoff(stop) => Some(stop),
            _ => exact.into_iter().chain(arrival).min_by(f64::total_cmp),
        }
    }

    pub fn next_break(&self, t: f64) -> Option<f64> {
        self.next_source_break(t)
            .into_iter()
            .chain(self.next_event_break(t))
            .min_by(f64::total_cmp)
    }

    fn next_drive_break(&self, t: f64) -> Option<f64> {
        self.drivers
            .next_break(t)
            .into_iter()
            .chain(self.norton_drives.iter().filter_map(|r| r.next_break(t)))
            .chain(self.transitions.iter().filter_map(|tr| tr.next_break(t)))
            .chain(self.next_timer(t))
            .min_by(f64::total_cmp)
    }

    fn next_event_break(&self, t: f64) -> Option<f64> {
        self.next_drive_break(t)
            .into_iter()
            .chain(self.next_segmented_break(t))
            .chain(self.line_history.iter().filter_map(|h| h.next_break(t)))
            .min_by(f64::total_cmp)
    }
    pub fn flow(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        self.flow_with_bound(t, x).map(|(f, _)| f)
    }
    pub(crate) fn flow_with_bound(&self, t: f64, x: &[f64]) -> Result<(Vec<f64>, f64)> {
        let mut w = self.workspace.lock().unwrap();
        let w = &mut *w;
        let (r, bound) = if self.evolution.is_some()
            || self.traits().osdi
            || !self.core.devices.is_empty()
        {
            let flow = &mut w.newton_scratch.flow;
            let bound =
                self.terminal_balance_locked(t, x, DcTerms::CLEAN, true, w.native.as_mut(), flow)?;
            (std::mem::take(&mut flow.r), bound)
        } else {
            let mut r = Vec::new();
            self.linear_flow_into(t, x, w, &mut r)?;
            (r, self.core.line_bound)
        };
        Ok((finite_sample(r)?, bound))
    }
    // Sample the built-in contribution to KCL without disturbing a native
    // model's endpoint, limiter history or pending transient trial.
    pub(crate) fn builtin_flow_into(&self, t: f64, x: &[f64], flow: &mut FlowScratch) -> Result<()> {
        self.physical_flow_into(t, x, DcTerms::CLEAN, true, None, None, flow);
        finite_sample(&flow.r)?;
        Ok(())
    }

    pub(crate) fn flow_into(&self, t: f64, x: &[f64], flow: &mut FlowScratch) -> Result<f64> {
        let bound =
            if self.evolution.is_some() || self.traits().osdi || !self.core.devices.is_empty() {
                self.terminal_balance_into(t, x, DcTerms::CLEAN, true, flow)?
            } else {
                let mut w = self.workspace.lock().unwrap();
                self.linear_flow_into(t, x, &mut w, &mut flow.r)?;
                self.core.line_bound
            };
        finite_sample(&flow.r)?;
        Ok(bound)
    }

    fn linear_flow_into(
        &self,
        t: f64,
        x: &[f64],
        w: &mut Workspace,
        flow: &mut Vec<f64>,
    ) -> Result<()> {
        w.mode = EvalMode::SAMPLE;
        w.stamp(self, t, x, Equation::Transient(0., &[]));
        flow.resize(w.matrix.dim(), 0.);
        w.matrix.product_into(x, flow, w.workers)?;
        for (v, b) in flow.iter_mut().zip(&w.rhs) {
            *v -= b;
        }
        Ok(())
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
        if self.run_inputs.is_some() {
            return self.analysis_start()?.dc(t, backend);
        }
        self.dc_op_with_terms(
            t,
            &self.core.init,
            backend,
            DcTerms {
                cold_init: true,
                ..DcTerms::CLEAN
            },
        )
    }
    /// Disable local SCC assembly to compare against full-netlist stamping.
    /// Enabling it still requires a circuit with supported device laws.
    pub fn set_dc_block_local(&mut self, enabled: bool) {
        self.dc_block_local = enabled;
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
        self.operating_point_at_with_prev_bias(t, guess, bias, None, backend)
    }

    /// Continue a sweep from an accepted solution at `prev_bias`. Both biases
    /// are in the named source's declared units, before instance scaling.
    /// Omit the previous value when the guess has no known sweep coordinate.
    pub fn operating_point_at_with_prev_bias(
        &mut self,
        t: f64,
        guess: Option<&[f64]>,
        bias: Option<(&str, f64)>,
        prev_bias: Option<f64>,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        if guess.is_none() && self.run_inputs.is_some() {
            // An unseeded solve starts a new analysis. Never overwrite the
            // arena associated with a live simulator's accepted image.
            let mut worker = self.analysis_start()?;
            let result =
                worker.operating_point_at_with_prev_bias(t, guess, bias, prev_bias, backend)?;
            self.finish_input_edit();
            self.switches = worker.switches;
            return Ok(result);
        }
        let (swept, prev_bias) = match bias {
            Some((name, value)) => {
                let source = self.sweep_source(name)?;
                let prev = prev_bias.map(|v| source.multiplier.apply(v)).transpose()?;
                (Some(source.swept(value)?), prev)
            }
            None => (None, None),
        };
        let mut terms = DcTerms {
            swept,
            cold_init: guess.is_none(),
            ..DcTerms::CLEAN
        };
        // A previous point can leave limiter history in the native arenas.
        // Recreate the numerical workspace for an explicitly cold device
        // sweep, retaining switches and the requested worker budget. Warm
        // continuation still uses the accepted history.
        if terms.cold_init && swept.is_some() && self.traits().osdi {
            *self = self.worker_without_probes(&[])?;
        }
        self.seed_nodeset_switches(t, backend, terms)?;
        self.with_dc_scratch(|c, scratch| {
            let mut x = c.dc_op_with_scratch(
                t,
                guess.unwrap_or(&c.core.init),
                backend,
                terms,
                prev_bias,
                scratch,
            )?;
            if c.switches.is_empty() {
                return Ok(x);
            }
            let mut switches = SwitchSettlement::new(terms.cold_init);
            terms.cold_init = false;
            for _ in 0..32 {
                if !switches.update(c, &x) {
                    return Ok(x);
                }
                // The first bias was a continuation seed, not the settled OP.
                if let Some(cache) = &mut c.dcop_cache {
                    cache.clear();
                }
                let next = c.dc_op_with_scratch(t, &x, backend, terms, None, scratch)?;
                c.recycle_solution(x);
                x = next;
            }
            Err(error("DC operating point switch state did not settle"))
        })
    }

    // Newton locks the workspace itself. Check out the buffers for the
    // entire sweep or operating point and return them even on errors.
    fn with_dc_scratch<T>(
        &mut self,
        run: impl FnOnce(&mut Self, &mut dc::DcScratch) -> Result<T>,
    ) -> Result<T> {
        let mut scratch = self
            .workspace
            .lock()
            .unwrap()
            .dc_scratch
            .take()
            .unwrap_or_else(|| Box::new(dc::DcScratch::new()));
        let result = run(self, &mut scratch);
        self.workspace.lock().unwrap().dc_scratch = Some(scratch);
        result
    }

    /// Successful sparse factorizations and fixed-pivot refactors across this
    /// workspace, including the verified DC recovery worker. Counts never
    /// affect solve decisions.
    pub fn sparse_calls(&self) -> (u64, u64) {
        self.workspace.lock().unwrap().lu_calls
    }

    /// Numeric work for MC budgets under automatic backend selection. Include
    /// dense LU and RC LDLᵀ builds without changing the sparse phase counters.
    pub fn factorization_calls(&self) -> u64 {
        let w = self.workspace.lock().unwrap();
        w.lu_calls.0 + w.lu_calls.1 + w.other_factorizations
    }

    // Transfer trial work once per step, independently of profile collection.
    pub(crate) fn collect_limited_nr(&self, total: &mut LimitedNrTelemetry) {
        let mut w = self.workspace.lock().unwrap();
        let step = std::mem::take(&mut w.newton_scratch.limited_nr);
        total.total_nr_iterations += step.total_nr_iterations;
        total.limited_nr_iterations += step.limited_nr_iterations;
        total.limit_correction_iterations += step.limit_correction_iterations;
        total.total_refactors += step.total_refactors;
        total.limited_stamp_refactors += step.limited_stamp_refactors;
        if step.total_nr_iterations != 0 {
            total.symbolic_r_hat = w.active_lu_shape().factor.map(|f| f.cost.r_hat);
        }
    }
    /// Evaluate the DC residual and recapture equilibrium with the accepted
    /// switch positions fixed and independent waveforms sampled at `t`.
    /// A failed recapture leaves the residual available for diagnostics.
    pub fn frozen_dc_recapture(
        &self,
        t: f64,
        x: &[f64],
        backend: &Backend,
    ) -> Result<(Vec<f64>, Option<Vec<f64>>)> {
        self.with_preserved_state(|c| {
            let residual = c.dc_residual_with_terms(t, x, DcTerms::FROZEN)?;
            let equilibrium = c.dc_op_with_terms(t, x, backend, DcTerms::FROZEN).ok();
            Ok((residual, equilibrium))
        })
    }

    /// Check a frozen snapshot against the same drives as recapture, without
    /// solving for another operating point or advancing device history.
    pub fn frozen_dc_residual(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        self.with_preserved_state(|c| c.dc_residual_with_terms(t, x, DcTerms::FROZEN))
    }

    /// True DC terminal residuals with independent sources at full strength.
    pub fn dc_residual(&self, t: f64, x: &[f64]) -> Result<Vec<f64>> {
        self.dc_residual_with_terms(t, x, DcTerms::CLEAN)
    }

    fn dc_residual_with_terms(&self, t: f64, x: &[f64], terms: DcTerms) -> Result<Vec<f64>> {
        if x.len() != self.core.init.len() || !t.is_finite() || !x.iter().all(|v| v.is_finite()) {
            return Err(error("invalid DC residual evaluation point"));
        }
        finite_sample(self.terminal_balance(t, x, terms, false)?.0)
    }
    fn terminal_balance(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        tran: bool,
    ) -> Result<(Vec<f64>, Vec<f64>, f64)> {
        let mut w = self.workspace.lock().unwrap();
        let w = &mut *w;
        let flow = &mut w.newton_scratch.flow;
        let bound = self.terminal_balance_locked(t, x, terms, tran, w.native.as_mut(), flow)?;
        Ok((
            std::mem::take(&mut flow.r),
            std::mem::take(&mut flow.scale),
            bound,
        ))
    }

    fn terminal_balance_into(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        tran: bool,
        flow: &mut FlowScratch,
    ) -> Result<f64> {
        if self.traits().osdi {
            let mut w = self.workspace.lock().unwrap();
            self.terminal_balance_locked(t, x, terms, tran, w.native.as_mut(), flow)
        } else {
            Ok(self.physical_flow_into(t, x, terms, tran, None, None, flow))
        }
    }

    fn terminal_balance_locked(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        tran: bool,
        native: Option<&mut WorkspaceNative>,
        flow: &mut FlowScratch,
    ) -> Result<f64> {
        if let Some(native) = native {
            native.eval(
                t,
                x,
                EvalMode {
                    analysis: Analysis::from_tran(tran),
                    ..EvalMode::SAMPLE
                }
                .with_sources(terms),
                self.core.gmin,
                false,
            )?;
            Ok(self.physical_flow_into(t, x, terms, tran, Some(native), None, flow))
        } else {
            Ok(self.physical_flow_into(t, x, terms, tran, None, None, flow))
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
            *qi = self.transient_charge().linear_row(i, x);
        }
        let mut w = self.workspace.lock().unwrap();
        let flow = &mut w.newton_scratch.flow;
        self.physical_flow_into(
            t,
            x,
            DcTerms::CLEAN,
            true,
            None,
            Some(FlowRequest::Defect(support, &mut q)),
            flow,
        );
        let mut f = std::mem::take(&mut flow.r);
        if let Some(native) = w.native.as_mut() {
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
        native: Option<&WorkspaceNative>,
        request: Option<FlowRequest<'_>>,
    ) -> (Vec<f64>, Vec<f64>, f64) {
        let mut scratch = FlowScratch::default();
        let bound = self.physical_flow_into(t, x, terms, tran, native, request, &mut scratch);
        (scratch.r, scratch.scale, bound)
    }

    #[allow(clippy::too_many_arguments)]
    fn physical_flow_into(
        &self,
        t: f64,
        x: &[f64],
        terms: DcTerms,
        tran: bool,
        native: Option<&WorkspaceNative>,
        request: Option<FlowRequest<'_>>,
        scratch: &mut FlowScratch,
    ) -> f64 {
        let _timer = crate::profiling::Other::PhysicalFlow.enter();
        let native = native.map(|n| &**n);
        let mut bound = self
            .core
            .line_bound
            .min(native.map_or(f64::INFINITY, |d| d.bound_step));
        let n = x.len();
        let FlowScratch {
            r,
            scale,
            storage_error,
            tails,
            local,
            out,
        } = scratch;
        *storage_error = None;
        use crate::linear::{workers_for, CHUNK_ROWS};
        let mut workers = native.map_or(1, |n| n.workers);
        r.resize(n, 0.);
        scale.resize(n, 0.);
        if self.core.groups.is_empty() {
            tails.0.clear();
        } else {
            tails.0.resize(n, 0.);
        }
        let mut prepared = None;
        let mut screen = None;
        let mut floating = None;
        let mut devices = self.core.devices.as_slice();
        let (mask, mut charge, jump, linear) = match request {
            Some(FlowRequest::Rails) => {
                devices = &[];
                (None, None, None, x)
            }
            Some(FlowRequest::Charge(q, check, budget)) => {
                // Built-in reduced endpoints also own a worker budget, even
                // when there is no native device bank.
                workers = budget;
                screen = check;
                (None, Some(q), None, x)
            }
            Some(FlowRequest::Prepared(devices, q, budget)) => {
                workers = budget;
                prepared = Some(devices);
                (None, Some(q), None, x)
            }
            Some(FlowRequest::Defect(mask, q)) => (Some(mask), Some(q), None, x),
            Some(FlowRequest::QpAc(ac, q)) => (None, Some(q), None, ac),
            Some(FlowRequest::Floating(projection, history, rows)) => {
                floating = Some((projection, history, rows));
                (None, None, None, x)
            }
            Some(FlowRequest::Jump(current)) => (None, None, Some(current), x),
            None => (None, None, None, x),
        };
        let selected = |row: Node| mask.is_none_or(|m| m.get(row.0) == Some(&true));
        // A screened row also merges F and Q, stores the endpoint charge
        // and checks the physical residual. Budget lanes for that extra
        // work even when a plain linear pass would stay serial.
        let workers = if screen.is_some() {
            workers
        } else {
            crate::linear::linear_workers(workers, n.max(self.core.linear_branches.len()))
        };
        let parallel = workers_for(workers, n, CHUNK_ROWS) > 1 && self.core.shorts.is_empty();
        let modal = self.evolution.as_deref().filter(|_| tran);
        let fused = parallel && screen.is_some();
        let screened = (fused && modal.is_none()).then(|| {
            self.core
                .plans
                .screened_flow
                .get_or_init(|| FlowRows::new(&self.core))
        });
        let chunks = (parallel && !fused && modal.is_none()).then(|| {
            // A branch crossing chunks appears once on each side. Visit
            // both pins in card order, even when they share the same row.
            let branches = &self.core.linear_branches;
            self.core.plans.flow_branches.get_or_init(|| {
                let mut chunks = vec![Vec::new(); n.div_ceil(CHUNK_ROWS)];
                for (index, &(p, neg, ..)) in branches.iter().enumerate() {
                    if p != GROUND {
                        chunks[p.0 / CHUNK_ROWS].push(index);
                    }
                    if neg != GROUND && neg.0 / CHUNK_ROWS != p.0 / CHUNK_ROWS {
                        chunks[neg.0 / CHUNK_ROWS].push(index);
                    }
                }
                chunks
            })
        });
        let initialize = |start: usize, r: &mut [f64], scale: &mut [f64], low: &mut [f64]| {
            r.fill(0.);
            scale.fill(0.);
            low.fill(0.);
            if let Some(m) = modal {
                for span in active_ranges(&m.active, start, r.len()) {
                    m.flow.initialize(
                        start + span.start,
                        linear,
                        &mut r[span.clone()],
                        &mut scale[span],
                    );
                }
            }
            if let Some(chunks) = chunks {
                for &index in &chunks[start / CHUNK_ROWS] {
                    let (p, neg, c, d, g) = self.core.linear_branches[index];
                    let current = g * (voltage(linear, c) - voltage(linear, d));
                    for (pin, value) in [(p, current), (neg, -current)] {
                        let i = pin.0.wrapping_sub(start);
                        if i < r.len() && selected(pin) {
                            InjectionTails::add_row(r, low, i, value);
                            scale[i] += value.abs();
                        }
                    }
                }
            }
        };
        // A dense screen streams flow, scale, charge and history together.
        // Keep the output tile small and distribute the expensive coupled
        // plates across lanes. Each tile still owns complete KCL mask words.
        let grain = if screened.is_some() && n >= 4 * CHUNK_ROWS {
            CHUNK_ROWS / 4
        } else {
            CHUNK_ROWS
        };
        // A reduced KCL screen has neither shorted pins nor floating
        // groups. Defer the branch pass to the worker that also adds the
        // native sample and checks this row, avoiding a second dispatch.
        if fused {
            let injections = &mut screen.as_mut().unwrap().0.injections;
            injections.resize_with(n.div_ceil(grain), Vec::new);
            for chunk in injections.iter_mut() {
                chunk.clear();
            }
        } else if parallel {
            flow_chunks(
                r,
                scale,
                tails,
                workers,
                grain,
                (&mut [], &mut []),
                |start, r, scale, low, _, _| initialize(start, r, scale, low),
            );
        } else {
            initialize(0, r, scale, &mut tails.0);
        }
        let mut add = |row: Node, v: f64| {
            if fused {
                if row != GROUND {
                    let injections = &mut screen.as_mut().unwrap().0.injections;
                    injections[row.0 / grain].push((row.0 % grain, v));
                }
                return;
            }
            let i = self.core.representative(row);
            if !selected(i) {
                return;
            }
            tails.add(r, i, v);
            inject(scale, i, v.abs());
        };
        if !parallel && modal.is_none() {
            for &(p, n, c, d, g) in &self.core.linear_branches {
                let current = g * (voltage(linear, c) - voltage(linear, d));
                add(p, current);
                add(n, -current);
            }
        }
        for port in &self.core.ports {
            for (rail, branch) in [port.dd, port.ss].into_iter().zip(port.currents) {
                let current = voltage(x, branch);
                add(rail, current);
                add(branch, current);
            }
        }
        for (i, (p, n, _)) in self.core.sources.iter().enumerate() {
            let v = self.source_value(terms, i, t, tran);
            add(*p, -v);
            add(*n, v);
        }
        if tran {
            for &(row, flux) in &self.trapped_flux {
                add(row, -flux);
            }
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
            let limit = if tran {
                self.source_limit
            } else {
                SourceLimit::Dc
            };
            let v = law(t, limit).0 * terms.alpha;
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
            channel.stamp(t, !tran, |start| self.source_corner(start), |law| {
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
            let (_, current, _) = d.tangent(v);
            add(d.p, current);
            add(d.n, -current);
        }
        let mos = &self.core.mos1_group;
        let mos_flow = tran
            && mask.is_none()
            && !mos.is_empty()
            && mos.len() + self.core.diode_charge_count == self.core.devices.len();
        let mut channels = mos.iter().peekable();
        for (index, dev) in devices.iter().enumerate() {
            if mask.is_some()
                && !dev
                    .0
                    .nodes()
                    .iter()
                    .any(|&n| selected(self.residual_row(n)))
            {
                continue;
            }
            let (flags, out) = if let Some(devices) = prepared {
                let d = &devices[index];
                (d.flags, &d.out)
            } else if mos_flow && channels.peek().is_some_and(|(i, _)| *i == index) {
                let m = &channels.next().unwrap().1;
                m.flow(&m.terminals.map(|node| voltage(x, node)), out);
                (Default::default(), &*out)
            } else {
                let flags = evaluate(
                    &*dev.0,
                    t,
                    x,
                    EvalMode {
                        analysis: Analysis::from_tran(tran),
                        ..EvalMode::SAMPLE
                    },
                    local,
                    out,
                );
                // DC merit samples bypass the prepared stamps. Q is absent
                // from the merit norm, but a trial still needs a valid law.
                if !tran && storage_error.is_none() {
                    *storage_error = check_storage(&*dev.0, local, out).err();
                }
                (flags, &*out)
            };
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
            for i in terms.shunts(&self.core) {
                add(*i, terms.g * x[i.0]);
            }
        }
        // Shorted nodes can inject several native currents into one row.
        // Keep that projection in pin order before the independent row pass.
        let native = if self.core.shorts.is_empty() {
            native
        } else {
            if let Some(native) = native {
                for (i, (&v, &magnitude)) in native.f.iter().zip(&native.current_scale).enumerate()
                {
                    let row = self.core.representative(Node(i));
                    tails.add(r, row, v);
                    inject(scale, row, magnitude);
                }
            }
            None
        };
        if native.is_some() || jump.is_some() || !tails.0.is_empty() {
            let (screen, q, total) = match screen {
                Some((check, total)) => (Some(check), charge.unwrap(), total),
                None => (None, &mut [][..], &mut [][..]),
            };
            flow_chunks(
                r,
                scale,
                tails,
                workers,
                grain,
                (q, total),
                |start, r, scale, low, q, total| {
                    if let (Some(native), Some(check)) = (native, screen.as_ref()) {
                        debug_assert!(low.is_empty());
                        if let Some(m) = modal {
                            // The low and high ends of an active run need
                            // not be word aligned. Keep the four-row screen
                            // inside a mask word, just as on the dense path.
                            if fused {
                                r.fill(0.);
                                scale.fill(0.);
                                for span in active_ranges(&m.active, start, r.len()) {
                                    m.flow.initialize(
                                        start + span.start,
                                        x,
                                        &mut r[span.clone()],
                                        &mut scale[span],
                                    );
                                }
                                for &(i, value) in &check.injections[start / grain] {
                                    r[i] += value;
                                    scale[i] += value.abs();
                                }
                            }
                            // Nonempty totals and their paired q prefix
                            // are layout-local history slots. Only unpaired
                            // scratch may still carry a physical sample.
                            if total.is_empty() && check.linear_prefix.is_some() {
                                q.fill(-0.);
                            }
                            for span in active_ranges(&m.active, start, r.len()) {
                                if let Some(prefix) = check.linear_prefix {
                                    m.charge.linear_chunk(
                                        start + span.start,
                                        prefix,
                                        x,
                                        &mut q[span.clone()],
                                    );
                                }
                                let mut merge = |range: std::ops::Range<usize>, wide: bool| {
                                    let i = start + range.start;
                                    let out = if total.is_empty() {
                                        &mut [][..]
                                    } else {
                                        &mut total[range.clone()]
                                    };
                                    let f = &mut r[range.clone()];
                                    let s = &mut scale[range.clone()];
                                    if wide {
                                        check.merge::<4>(i, native, f, s, &q[range], out);
                                    } else {
                                        check.merge::<1>(i, native, f, s, &q[range], out);
                                    }
                                };
                                let first = span.start.next_multiple_of(4).min(span.end);
                                let end = first + (span.end - first) / 4 * 4;
                                if first > span.start {
                                    merge(span.start..first, false);
                                }
                                if end > first {
                                    merge(first..end, true);
                                }
                                if end < span.end {
                                    merge(end..span.end, false);
                                }
                            }
                            return;
                        }
                        if let Some(rows) = screened {
                            rows.initialize(start, x, r, scale);
                            for &(i, value) in &check.injections[start / grain] {
                                r[i] += value;
                                scale[i] += value.abs();
                            }
                        }
                        if let Some(prefix) = check.linear_prefix {
                            self.core.q.linear_chunk(start, prefix, x, q);
                        }
                        const WIDTH: usize = 4;
                        let n = r.len() / WIDTH * WIDTH;
                        let (head, tail) = total.split_at_mut(n.min(total.len()));
                        check.merge::<WIDTH>(
                            start,
                            native,
                            &mut r[..n],
                            &mut scale[..n],
                            &q[..n],
                            head,
                        );
                        check.merge::<1>(
                            start + n,
                            native,
                            &mut r[n..],
                            &mut scale[n..],
                            &q[n..],
                            tail,
                        );
                        return;
                    }
                    if let Some(native) = native {
                        for (i, s) in scale.iter_mut().enumerate() {
                            InjectionTails::add_row(r, low, i, native.f[start + i]);
                            *s += native.current_scale[start + i];
                        }
                    }
                    if let Some(current) = jump {
                        let values = current.get(start..).unwrap_or_default();
                        for (i, (s, &value)) in scale.iter_mut().zip(values).enumerate() {
                            InjectionTails::add_row(r, low, i, -value);
                            *s += value.abs();
                        }
                    } else if floating.is_none() {
                        for (sum, tail) in r.iter_mut().zip(low) {
                            *sum += *tail;
                        }
                    }
                },
            );
        }
        let projected = jump.is_some() || floating.is_some();
        if let Some((projection, history, rows)) = floating {
            // Check the same summed static KCL as Newton, but retain the
            // physical plate currents for the next integration history.
            rows.clone_from(r);
            tails.finish(r);
            projection.project_kcl(self.core.projection_groups(true), rows, tails);
            for &(pin, d) in &projection.terminals {
                let h = history.get(pin).copied().unwrap_or(0.);
                rows[d] -= h;
                scale[d] += scale[pin] + h.abs();
            }
        } else if jump.is_some() {
            tails.project(r, &self.core.groups);
        }
        if projected {
            for group in self.core.projection_groups(jump.is_none()) {
                scale[group[0]] = group.iter().map(|&i| scale[i]).sum();
            }
        }
        for &(keep, tie) in &self.core.shorts {
            let target = voltage(x, self.core.representative(keep));
            r[tie.0] = voltage(x, tie) - target;
            scale[tie.0] = voltage(x, tie).abs().max(target.abs());
        }
        for (i, value) in terms.clamps(self) {
            r[i.0] = x[i.0] - value;
            scale[i.0] = value.abs();
        }
        bound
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
        if !t.is_finite() || old.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite initial time or state at jump"));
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
        Ok(self
            .jump_with_current(t, guess, charge, &[], &[], backend)?
            .x)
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
        knees: &[ChargeKnee],
        backend: &Backend,
    ) -> Result<JumpSolution> {
        let target = JumpCharge {
            knees,
            ..JumpCharge::fixed(charge)
        };
        self.project_jump(t, guess, target, current, backend)
    }

    pub(crate) fn uic_jump(
        &self,
        guess: &[f64],
        charge: &[f64],
        sources: &UicSources,
        backend: &Backend,
    ) -> Result<JumpSolution> {
        let target = JumpCharge {
            charge,
            mode: JumpSolve::Strict,
            sources: (!sources.released.is_empty()).then_some(sources),
            knees: &[],
        };
        // A live ddt divisor can be singular at the all-zero Newton
        // guess even when its control is an ideal nonzero supply. Seed
        // only the iterate, keeping the declared initial charge intact.
        if !self.core.q.derivatives.is_empty() {
            let mut bias = guess.to_vec();
            self.seed_uic_supplies(&mut bias, &mut vec![false; guess.len()])?;
            return self.project_jump(0., &bias, target, &[], backend);
        }
        self.project_jump(0., guess, target, &[], backend)
    }

    fn project_jump(
        &self,
        t: f64,
        guess: &[f64],
        target: JumpCharge,
        current: &[f64],
        backend: &Backend,
    ) -> Result<JumpSolution> {
        let charge = target.charge;
        if charge.len() != self.core.q.lin.dim() {
            return Err(error("charge dimension mismatch"));
        }
        if !t.is_finite()
            || guess
                .iter()
                .chain(charge)
                .chain(current)
                .any(|v| !v.is_finite())
        {
            return Err(error(
                "non-finite jump time, initial state, charge or current",
            ));
        }
        for group in &self.core.groups {
            let total = summed_kcl(group, charge, &[]);
            let scale: f64 = group.iter().map(|&i| charge[i].abs()).sum();
            if total.abs() > 1e-12 * scale.max(1e-30) {
                return Err(error("inconsistent floating capacitor terminal charges"));
            }
        }
        let (x, report) = self
            .newton(
                t,
                guess,
                Equation::Jump(target, current),
                backend,
                &mut None,
                &AtomicBool::new(false),
            )
            .map_err(|e| {
                self.diagnose_failure(t, ConstraintAnalysis::Jump, DcTerms::CLEAN, e.cause)
            })?;
        let floating_group = !report.floating_groups.is_empty();
        if floating_group {
            // Recovery may have replaced a charge equation with differentiated
            // KCL. Check the original physical total at the converged bias,
            // independent of relative tolerances on cancelling plate charges.
            let mut residual = self.charges_at(t, &x)?;
            for (q, target) in residual.iter_mut().zip(charge) {
                *q -= target;
            }
            for rows in &report.floating_groups {
                let net = summed_kcl(rows, &residual, &[]);
                if !net.is_finite() || net.abs() > 1e-21 {
                    return Err(error("inconsistent floating capacitor terminal charges"));
                }
            }
        }
        Ok(JumpSolution { x, floating_group })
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
    // A replay can revisit the moving segment with the same drive identity
    // that supplied the settled conductance for a later stage.
    fn fixed_norton_g(&self, t: f64) -> bool {
        self.norton_drives
            .iter()
            .all(|r| r.from.0 == r.target.0 || t >= r.end)
    }

    // Check the time-dependent linear part. A nonlinear tangent may only
    // be probed with a fresh residual, never reused as an exact factor.
    pub(crate) fn factor_reusable(&self, a: f64, b: f64) -> bool {
        self.channels.is_empty()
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
    /// Return an unpublished stage to the same pool that supplies Newton corrections.
    pub(crate) fn recycle_solution(&self, state: Vec<f64>) {
        self.workspace.lock().unwrap().newton_scratch.recycle(state);
    }

    // Only the integrator's private endpoint qualifies. A midpoint
    // returned by a dense-output observer may contain arbitrary values.
    pub(crate) fn recycle_endpoint(&self, state: Vec<f64>) {
        if self.evolution.is_none() {
            return self.recycle_solution(state);
        }
        if let Some(plan) = &mut self.workspace.lock().unwrap().reduced {
            if plan.y.is_empty() {
                plan.y = state;
            }
        }
    }

    // Small memoryless MOS stages share one source image across all
    // corrections. Use a stack copy of the predictor. Any inconclusive
    // solve, damping, or slow convergence replays the original predictor
    // through the general Newton path, including its sparse retry.
    fn mos_stage(
        &self,
        t: f64,
        guess: &[f64],
        k: f64,
        history: &[f64],
    ) -> Option<(Vec<f64>, StageReport)> {
        let n = guess.len();
        let core = &self.core;
        if n > 8
            || !self.norton_drives.is_empty()
            || core.mos1_group.is_empty()
            || core.mos1_group.len() > 128
            || core.mos1_group.len() != core.devices.len()
            // OSDI currents are stamped separately from core.devices, even without charge.
            || core.traits.osdi
            || core.traits.nl_charge
            || core.traits.smooth_src
            || !core.diodes.is_empty()
            || !self.drivers.is_empty()
            || !core.temperature_rows.is_empty()
            || core.port_backend.is_some()
            || self.reduced_newton
            || n != core.q.lin.dim()
            || history.len() != n
            || !(k > 0. && k.is_finite())
        {
            return None;
        }
        let mut guard = self.workspace.lock().unwrap();
        let w = &mut *guard;
        if w.sparse.dense_promoted[0]
            || w.floating.is_some()
            || !w.shorts.is_empty()
            || !w.same_constant_devices(self)
            || w.native_error.is_some()
        {
            return None;
        }
        w.direct_csc = false;
        w.limited = false;
        w.dc_reduced = false;
        w.mode = EvalMode {
            analysis: Analysis::Tran,
            ..EvalMode::SAMPLE
        };
        w.stamp_sources(self, t, Equation::Transient(k, history));
        let mut source = [0.; 8];
        source[..n].copy_from_slice(&w.rhs);
        let mut current = [0.; 8];
        let x = &mut current[..n];
        x.copy_from_slice(guess);
        let mut y = w.newton_scratch.take_iterate();
        for iter in 0..8 {
            let start = Instant::now();
            w.newton_scratch.limited_nr.total_nr_iterations += 1;
            let stamp = |w: &mut Workspace, bias: &[f64], delta: bool| {
                let _assembly = crate::profiling::Stage::Assembly.enter();
                w.rhs.copy_from_slice(&source[..n]);
                let entries = w.matrix.entries_mut();
                entries.copy_from_slice(&w.frozen_linear);
                if delta {
                    if let Some(rows) = &w.linear_rows {
                        rows.subtract(entries, bias, &mut w.rhs);
                    } else {
                        for &(i, j, slot) in &w.linear_terms {
                            w.rhs[i] -= entries[slot].1 * bias[j];
                        }
                    }
                }
                for ((_, mos), prepared) in core.mos1_group.iter().zip(&mut w.prepared) {
                    prepared.stamp_resist(mos, bias, delta, entries, &mut w.rhs);
                }
                for (slot, c) in w.rc.capacitance() {
                    entries[slot].1 += k * c;
                }
                for (i, (b, h)) in w.rhs.iter_mut().zip(history).enumerate() {
                    if delta {
                        core.q.subtract_linear(i, bias, k, b);
                    }
                    *b += h;
                }
            };
            stamp(w, x, true);
            let factor = Instant::now();
            let Some(mut metrics) = w.matrix.dominant_step(&w.rhs, &mut y) else {
                break;
            };
            // This small MOS path factors and eliminates the RHS together.
            w.other_factorizations += 1;
            metrics.assembly = factor.duration_since(start);
            w.timing.lu_factor_time += factor.elapsed().saturating_sub(metrics.rail_solve);
            w.timing.lu_solve_time += metrics.rail_solve;
            for (v, &old) in y.iter_mut().zip(x.iter()) {
                *v += old;
            }
            if iter > 0 && self.small_update(x, &y) {
                stamp(w, &y, false);
                if !(0..n).all(|i| balanced_row(&w.matrix, &w.rhs, &y, i, 1e-12)) {
                    break;
                }
                if let Some(rail) = core.report_rail {
                    metrics.rail_row_nnz = w.matrix.row(rail.0).len();
                }
                let balance = self.prepared_balance(w, t, &y).ok()?;
                return Some((
                    y,
                    StageReport {
                        iterations: iter + 1,
                        metrics,
                        balance: Some(balance),
                        floating_groups: Vec::new(),
                    },
                ));
            }
            if core.mos1_group.iter().any(|(_, m)| {
                let local = |v: &[f64]| m.terminals.map(|node| voltage(v, node));
                m.damping(&local(x), &local(&y)) != 1.
            }) {
                break;
            }
            x.copy_from_slice(&y);
        }
        w.newton_scratch.recycle(y);
        None
    }

    fn prepared_balance(&self, w: &mut Workspace, t: f64, y: &[f64]) -> Result<VerifiedBalance> {
        let q = &mut w.newton_scratch.charge;
        q.resize(self.core.q.lin.dim(), 0.);
        self.core
            .q
            .map_linear(y, w.workers, q, |_, value| Ok(value))?;
        let bound_step = self.physical_flow_into(
            t,
            y,
            DcTerms::CLEAN,
            true,
            None,
            Some(FlowRequest::Prepared(&w.prepared, q, w.workers)),
            &mut w.newton_scratch.flow,
        );
        Ok(w.newton_scratch.take_balance(t, bound_step, None))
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
        // Reduced Newton consumes physical row histories. Only the stage
        // dispatcher receives a history with a summed KCL row in its place.
        if self.reduced_newton
            && !self.core.projects_transient()
            && self.rail_rows.is_none()
            && !matches!(backend, Backend::Schur { .. })
        {
            if let Some(stage) = self.reduced_stage(t, guess, c, history)? {
                *factors = None;
                return Ok(stage);
            }
        }
        if self.evolution.is_some() {
            return Err(error("modal transient requires its reduced plan").into());
        }
        let before = crate::profiling::Stage::Assembly.enter().map(|_| {
            let fallbacks = self.workspace.lock().unwrap().timing.condense_fallbacks;
            (self.tral_arena_stats(), fallbacks)
        });
        let mos = if factors.is_none() && matches!(backend, Backend::Auto) {
            self.mos_stage(t, guess, c, history)
        } else {
            None
        };
        let result = if let Some(solution) = mos {
            Ok(solution)
        } else {
            self.newton(
                t,
                guess,
                Equation::Transient(c, history),
                backend,
                factors,
                &AtomicBool::new(false),
            )
        };
        if let Some((before, fallbacks)) = before {
            let after = self.tral_arena_stats();
            let mut w = self.workspace.lock().unwrap();
            let reason = if !self.reduced_newton {
                "disabled"
            } else if matches!(backend, Backend::Schur { .. }) {
                "unsupported_backend"
            } else {
                w.reduced_ineligible.unwrap_or("reduced_stage_failed")
            };
            // Ordinary condensation retries arise inside the linear solve.
            let linear_fallbacks = w.timing.condense_fallbacks - fallbacks;
            let profile = w.reduced_profile.get_or_insert_with(Default::default);
            profile.fallbacks.linear += linear_fallbacks;
            profile.pending = true;
            profile.reason = Some(reason);
            profile.record_activity(&before, &after, false);
        }
        result
    }
    pub(crate) fn arm_stage_tangent(&self) {
        self.arm_stage_tangent_if(|| true);
    }

    // A reduced solve has its own packed entry check and clears the full
    // tangent. Only inspect the full predictor if there is a tangent to arm.
    pub(crate) fn arm_stage_tangent_if(&self, nearby: impl FnOnce() -> bool) {
        if self.chord_depth > 1 {
            if let Some(c) = &mut self.workspace.lock().unwrap().stage_tangent {
                if nearby() {
                    c.armed = true;
                }
            }
        }
    }

    pub(crate) fn clear_stage_tangent(&self) {
        if self.chord_depth > 1 || self.reduced_newton {
            let mut w = self.workspace.lock().unwrap();
            w.stage_tangent = None;
            // Snapshots omit numerical tangents. The live continuation
            // must enter with the same fresh stamp as a restored worker.
            if let Some(plan) = &mut w.reduced {
                plan.carry = None;
            }
        }
    }

    pub(crate) fn clear_reduced_retry(&self) {
        let mut w = self.workspace.lock().unwrap();
        let workers = w.workers;
        if let Some(plan) = &mut w.reduced {
            plan.clear_reduced_retry(workers);
        }
    }

    pub(crate) fn reset_entry_gate(&self) {
        if self.chord_depth > 1 {
            if let Some(tangent) = &mut self.workspace.lock().unwrap().stage_tangent {
                tangent.gate = EntryGate::default();
            }
        } else if self.reduced_newton {
            // At depth one keep reduced reuse within a single step.
            self.clear_stage_tangent();
        }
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
        let mut w = self.workspace.lock().unwrap();
        // A projected nonlinear transient and DC can have different
        // sparse patterns even under the default ordering.
        let ordered = self.ordering_policy != crate::OrderingPolicy::AmdDefault
            || (self.traits().nonlinear() && w.floating.is_some());
        if (ordered || w.sparse.ordered.is_some()) && w.sparse.select_ordering(self) {
            w.stage_tangent = None;
            *factors = None;
        }
        let auxiliary = ordered && !eq.positive_transient();
        w.floating_groups.clear();
        w.interior_full_newton = self.interior_full_newton(w.fast_solve);
        // A failed stage can leave a correction that was never accepted.
        if let Some(lu) = &mut w.sparse.sparse[0] {
            if let Some(lu) = lu.factorization.sparse_numeric() {
                lu.discard_pending();
            }
        }
        if let Some(native) = &mut w.native {
            native.set_fast_residual(self.reduced_newton);
        }
        let chord_base = w.reduced_entry_image.take().filter(|entry| {
            self.core.large_limiter_bank()
                && !self.core.osdi05
                && entry.image.len() == self.core.layouts.len()
                && w.native
                    .as_ref()
                    .is_some_and(|n| Arc::strong_count(&n.pool) == 1)
        });
        // A full fallback or intervening DC continuation ends rank reuse
        // even if the reduced plan itself survives the backend change.
        if let Some(plan) = &mut w.reduced {
            plan.healthy_rank.clear();
            plan.linear_key = None;
        }
        let _spin = crate::linear::wide_spin_scope(
            self.condense || w.fast_solve || self.osdi_bypass_config().is_some(),
        );
        let mut gate = w.stage_tangent.as_ref().map(|c| c.gate).unwrap_or_default();
        let mut entry_outcome = None;
        let carried = if auxiliary { None } else { w.stage_tangent.take().filter(|c| c.armed) };
        if carried.is_some() {
            // A pivoted full solve certifies chords only within its own stage.
            // Require reuse_stage on the full CSC across the stage boundary.
            w.sparse.full_direct_solved = false;
        }
        if guess.len() != self.core.q.lin.dim() {
            return Err(error("state dimension mismatch").into());
        }
        let plan = match backend {
            Backend::Auto => self.core.port_backend.as_ref().unwrap_or(backend),
            _ => backend,
        };
        let nonlinear = self.traits().nonlinear();
        let linear_key = if auxiliary {
            None
        } else {
            w.prepare_linear_stage(self, eq, plan)
        };
        // UIC source impulses replace nodal charge constraints with KVL
        // and any floating supernode totals. Recover finite branch currents
        // from differentiated KCL in the same solve.
        // An internal clamp cannot set the common voltage of an inductive
        // cut. Rounded junction tangents can make even the first static
        // projection look invertible, so use rates throughout Newton.
        let (stamp, source_jump) = match eq {
            Equation::Jump(q, current) if q.sources.is_some() || w.projection.clamped_winding => {
                (Equation::Differentiated(current), Some((q, current)))
            }
            _ => (eq, None),
        };
        let sparse = w.use_cached_sparse(&w.matrix, plan, nonlinear, false);
        let dense_builtin = !sparse && matches!(plan, Backend::Auto) && w.native.is_none();
        let fixed_sparse = sparse
            && !(w.floating.is_some() && eq.positive_transient())
            && !requires_numeric_dispatch(plan, &w.matrix)
            && !(auxiliary && matches!(eq, Equation::Transient(..)));
        if fixed_sparse && !matches!(eq, Equation::Jump(..)) {
            let Workspace {
                matrix,
                sparse: FactorCaches { sparse, ordered, .. },
                workers,
                ..
            } = &mut *w;
            let amd = &self.core.plans.newton_plan;
            let (cache, shared) = match ordered {
                Some(o) if auxiliary => (&mut o.dc, amd),
                Some(o) => (&mut sparse[0], o.plan(matrix)),
                None => (&mut sparse[0], amd),
            };
            CachedNewtonLu::prepare(
                cache,
                matrix,
                plan,
                *workers,
                shared,
            )?;
        }
        // Direct CSC and seeded native stamps can fold k*dQ into dF.
        // Implicit rows need the separate tangents to recognize a reset.
        let direct = fixed_sparse
            && matches!(eq, Equation::Transient(..))
            && w.shorts.is_empty()
            && self.implicit_rows().is_empty();
        w.prepare_condense(self, direct);
        // Rapid motion can skip a configured TRAL trial. In that case
        // the native evaluator uses the ordinary inline bypass policy.
        let bypass = matches!(eq, Equation::Transient(..))
            && !w.tral_active
            && self.osdi_bypass_config().is_some();
        let accelerated = self.condense || self.chord_depth > 1 || w.fast_solve || bypass;
        w.compare_entry_columns = accelerated;
        if direct && w.use_fused() {
            w.prepare_fused(&self.core)?;
        }
        let pool = w.native.as_ref().map(|n| n.pool.clone());
        let mut arenas = pool.as_ref().map(|p| p.lock().unwrap());
        let private_history = arenas
            .as_mut()
            .map(|pool| {
                pool.workers = w.workers;
                pool.iteration_history()
            })
            .unwrap_or_default();
        let mut trust_radius = match eq {
            Equation::Dc(terms) => terms.watchdog.radius(),
            _ => None,
        };
        let bound_sweep = matches!(
            eq,
            Equation::Dc(DcTerms {
                pass: DcPass::Sweep,
                watchdog: dc::Watchdog::Disabled,
                ..
            })
        ) && !self.can_predict_dc();
        // Only the fixed sparse path retains a checked CSC stamp and its
        // numeric LU. Keep dense dispatch and bridge replay arithmetic intact.
        // Contraction evidence never crosses a stage, step change or retry.
        enum Tangent {
            Fresh,
            Probe { norm: f64, used: u8 },
            CheckChord(f64),
            Retry,
        }
        let can_modify = direct
            && self.rail_rows.is_none()
            && self.drivers.is_empty()
            && matches!(eq, Equation::Transient(k, _) if k > 0. && k.is_finite())
            && w.floating.is_none()
            && w.native.as_ref().is_none_or(|native| {
                native.can_modify_newton(arenas.as_deref().unwrap(), self.can_check_stage(native))
                    || (private_history.is_empty() && self.can_modify_tral(native))
            });
        let chord_depth = if self.can_chain_chords() {
            self.chord_depth
        } else {
            1
        };
        #[cfg(test)]
        let can_modify = can_modify && !w.full_newton;
        // Certified residual-only stamps evaluate the native law, whereas
        // full stamps use the affine law. Never compare their norms. Only
        // try a stage-entry chord that can be certified immediately.
        let certified = w.tral_active && self.tral.is_some_and(|t| t.certify);
        #[cfg(test)]
        let prior_entries = w.chords.entries;
        #[cfg(test)]
        if matches!(eq, Equation::Transient(..)) {
            w.chords.stages += 1;
            w.chords.modifiable += usize::from(can_modify);
        }
        if can_modify {
            // A trial needs all three buffers live at once. Warm them with
            // the stage workspace even if its first solve takes no chord.
            for buffer in &mut w.newton_scratch.iterates {
                buffer.reserve(guess.len().saturating_sub(buffer.len()));
            }
        }
        let mut count = 0;
        let mut progress = dc::Progress::default();
        let mut balance = None;
        // Include probes, rollbacks and condensed-to-full retries even when
        // the iteration returns before or after its main solve.
        let before_refactors = w.lu_calls.1;
        let result = (|| {
            type Iteration =
                std::result::Result<ControlFlow<(Vec<f64>, Metrics), Vec<f64>>, StageFailure>;
            let limit = match eq {
                Equation::Dc(terms) => match terms.pass {
                    DcPass::Standard => self.core.itl1,
                    DcPass::Endpoint => 10,
                    DcPass::Sweep => 20,
                },
                _ => 100,
            };
            let transient = matches!(eq, Equation::Transient(..));
            let mut prev_norm = None;
            let mut refined_dc = false;
            let mut last_delta = None;
            let mut iteration = |iter,
                                 x: &[f64],
                                 w: &mut Workspace,
                                 next: &mut Tangent,
                                 followup_image: &mut Option<crate::integrate::NativeImage>|
             -> Iteration {
                dc::check_stop(stop)?;
                count = iter + 1;
                if transient {
                    w.newton_scratch.limited_nr.total_nr_iterations += 1;
                }
                // After exhausting strict jump iterations, equilibrate the
                // differentiated system. A buffered nonlinear gate can mix
                // femtofarad charge rows with unit voltage constraints.
                let mode = if iter >= limit {
                    JumpSolve::Refined
                } else {
                    JumpSolve::Strict
                };
                w.mode = EvalMode {
                    fast_residual: false,
                    init: iter == 0 && eq.perturb().cold_init,
                    limit: true,
                    analysis: Analysis::from_tran(!matches!(eq, Equation::Dc(_))),
                };
                let start = Instant::now();
                if !auxiliary && w.sparse.has_linear_stamp() {
                    if let Some(solution) = w.solve_linear_stage(self, t, eq) {
                        return Ok(Break(solution));
                    }
                }
                // The first stamp still owns the history captured at entry.
                // A failed probe can rebuild at the same iteration number.
                let tangent = std::mem::replace(next, Tangent::Fresh);
                w.interior_newton = transient && iter > 0 && !matches!(tangent, Tangent::Retry);
                if iter > 0 || matches!(tangent, Tangent::Retry) {
                    if let Some(pool) = arenas.as_mut() {
                        pool.restore(&private_history)?;
                    }
                }
                let sample_history = if trust_radius.is_some() {
                    arenas
                        .as_deref()
                        .map(osdi::Arenas::snapshots)
                        .unwrap_or_default()
                } else {
                    Vec::new()
                };
                // In a clamp, subtracting G*x can lose the difference of
                // two winding currents before stamping the open diode.
                // Retry a stalled jump in absolute coordinates. Keep the
                // same unlimited balance and fixed-flux checks.
                let absolute_jump = iter >= 8
                    && matches!(eq, Equation::Jump(..))
                    && !self.traits().osdi
                    && !self.diode_windings().is_empty();
                let delta = nonlinear && source_jump.is_none() && !absolute_jump;
                if self.stateful() && matches!(tangent, Tangent::Retry) {
                    w.restore_chord(arenas.as_deref_mut().unwrap(), followup_image.as_ref())?;
                }
                let used_now = match tangent {
                    Tangent::Probe { used, .. } => used,
                    _ => 0,
                };
                let chord = if matches!(tangent, Tangent::Probe { used: 0, .. })
                    && !w.inside_chord_region(self, x, arenas.as_deref())
                {
                    None
                } else if let Tangent::Probe { norm, .. } = tangent {
                    if self.stateful() {
                        let pool = arenas.as_deref_mut().unwrap();
                        // A follow-up can decline and then fail its full stamp.
                        // Keep the preceding checkpoint live until that check passes.
                        if used_now == 0 {
                            if let Some(entry) = &chord_base {
                                w.limiter_rollback.capture(&entry.image, pool)?;
                                w.chord_base = Some(entry.image.clone());
                            } else {
                                w.native.as_mut().unwrap().save_chord_history(pool)?;
                            }
                        } else {
                            *followup_image = Some(pool.native_snapshot());
                        }
                    }
                    let passes = w.probe_cache.as_ref().map_or(0, |c| c.passes);
                    let probe = w.try_chord(self, t, x, eq, arenas.as_deref_mut(), norm);
                    if iter == 0 && w.native.is_some() {
                        entry_outcome = Some(matches!(probe, Ok(Some(_))));
                    }
                    // Only a completed, uncorrected probe from this call
                    // can supply derivatives to the immediately following stamp.
                    if matches!(probe, Ok(None))
                        && w.probe_cache.as_ref().is_some_and(|c| c.passes != passes)
                    {
                        if let Equation::Transient(k, _) = eq {
                            w.handoff_probe(t, k);
                        }
                    }
                    if self.stateful() && !matches!(probe, Ok(Some(_))) {
                        // Even a declined residual callback can advance a
                        // junction limiter. Restamp x from its original state.
                        w.restore_chord(arenas.as_deref_mut().unwrap(), followup_image.as_ref())?;
                    }
                    probe?.map(|(y, metrics, residual)| {
                        *next = Tangent::CheckChord(residual);
                        (y, metrics)
                    })
                } else {
                    None
                };
                // A rollback to the predictor also wasted the entry pass.
                if iter == 0 && matches!(tangent, Tangent::Retry) && entry_outcome.is_some() {
                    entry_outcome = Some(false);
                }
                let modified = chord.is_some();
                let entry = modified && iter == 0;
                #[cfg(test)]
                if modified {
                    w.chords.solves += 1;
                    w.chords.entries += usize::from(entry);
                    w.chords.deepest = w.chords.deepest.max(used_now + 1);
                }
                // A declined follow-up still owes the previous chord its
                // contraction, correction and limiting checks.
                let tangent = match tangent {
                    Tangent::Probe { norm, .. } if !modified && used_now > 0 => {
                        Tangent::CheckChord(norm)
                    }
                    other => other,
                };
                // A chord replaces the residual but keeps the previous
                // tangent. Either can require an unlimited defect check.
                let inline_bypass = if !modified {
                    let before = bypass.then(|| w.native.as_ref().unwrap().tral_stats.latent_hits);
                    w.direct_csc = direct;
                    if dense_builtin && transient && delta {
                        w.stamp_system(self, t, x, stamp, None, StampForm::DenseDelta);
                    } else {
                        w.stamp_newton(self, t, x, stamp, arenas.as_deref_mut(), delta);
                    }
                    w.jacobian_displaced = w.used_probe_jacobian
                        && w.jacobian_cache
                            .as_ref()
                            .is_some_and(|c| c.had_displaced_hits());
                    before.is_some_and(|hits| {
                        w.native.as_ref().unwrap().tral_stats.latent_hits != hits
                    })
                } else {
                    false
                };
                let used_bypass = inline_bypass || w.used_probe_residual || w.jacobian_displaced;
                if let Some(e) = w.native_error.take() {
                    return Err(e.into());
                }
                if let (Some(rows), Equation::Transient(k, history)) = (&self.rail_rows, eq) {
                    let flow = &mut w.newton_scratch.flow;
                    self.physical_flow_into(
                        t,
                        x,
                        eq.perturb(),
                        true,
                        None,
                        Some(FlowRequest::Rails),
                        flow,
                    );
                    for &i in rows.iter() {
                        // Cancel the same rounded k*Q against history as in KCL.
                        let mut h = history.get(i).copied().unwrap_or(0.);
                        if self.differential(i) {
                            h -= k * self.core.q.linear_row(i, x);
                        }
                        w.rhs[i] = h - flow.r[i];
                    }
                }
                // A declined probe is restamped at x from the original
                // limiter history. Read that stamp once, before an unlimited
                // endpoint sample can clear the correction buffers.
                let stamp_corrected = transient
                    && !modified
                    && (w.jacobian_corrected
                        || w.native.as_ref().is_some_and(|n| n.has_limit_correction()));
                if transient && !modified {
                    w.newton_scratch.limited_nr.record_limits(w.limited, stamp_corrected);
                }
                #[cfg(test)]
                if self.reduced_newton
                    && fixed_sparse
                    && matches!(eq, Equation::Dc(_))
                    && w.newton_scratch.dc_csc.is_empty()
                {
                    w.newton_scratch.dc_csc = crate::linear::Csc::from(&w.matrix).values;
                }
                // The first full stamp after a chord also checks its result.
                // Reject before factoring a tangent in a divergent region.
                if let Tangent::CheckChord(before) = tangent {
                    if w.limited
                        || w.jacobian_corrected
                        || w.native.as_ref().is_some_and(|n| n.has_limit_correction())
                        || !w.residual_norm().is_some_and(|r| r < before)
                    {
                        return Err(error("chord failed to contract").into());
                    }
                }
                // A nonlinear delta stamp already contains -F(x). Only a
                // subdividable trial may abandon Newton on this evidence.
                if delta && matches!(eq, Equation::Dc(p) if p.can_cutback) {
                    if w.limited {
                        progress = dc::Progress::default();
                    } else if progress.stalled(&w.rhs) {
                        return Err(error("DC continuation Newton stalled").into());
                    }
                }
                let assembly = start.elapsed();
                let retry_subnormal = |w: &mut Workspace, err| {
                    if transient {
                        w.retry_subnormal_transient(eq, plan).ok_or(err)
                    } else {
                        Err(err)
                    }
                };
                if let Equation::Transient(k, _) = eq {
                    if w.constant_devices.is_some()
                        && !self.traits().nonlinear()
                        && matches!(plan, Backend::Schur { .. })
                    {
                        // With fixed G and Q, changing only the history or source
                        // leaves the factors of G + kQ valid across mesh steps.
                        let reused = self.sparse_lu_mode == crate::SparseLuMode::CrossStageRefactor
                            && w.sparse.cached_schur.as_ref().is_some_and(|f| {
                                f.coefficient.to_bits() == k.to_bits() && &f.backend == plan
                            });
                        let solved = (|| {
                            let Workspace {
                                sparse: FactorCaches { cached_schur, .. },
                                matrix,
                                projection,
                                floating,
                                rhs,
                                ..
                            } = w;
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
                        let reused = reused && solved.is_ok();
                        let (y, mut metrics) = solved
                            .or_else(|e| retry_subnormal(w, e))
                            .map_err(|e| w.failed_solve(e, eq, delta, x))?;
                        metrics.assembly = assembly;
                        metrics.reused_factor = reused;
                        return Ok(Break((y, metrics)));
                    }
                }
                let was_limited = w.limited;
                let prior_updates = w.lu_calls.1;
                let reused = !nonlinear && factors.is_some();
                let solve = match (source_jump, chord) {
                    (Some((q, _)), _) => Ok((
                        self.differentiated_jump(t, x, q, w, !nonlinear, mode)?,
                        Metrics::default(),
                    )),
                    (_, Some(solution)) => Ok(solution),
                    (_, None) => {
                        // A singular trial invalidates the numeric factors.
                        // On rollback start a new pivot search, retaining the
                        // Newton iteration number for convergence and limits.
                        let rollback = matches!(tangent, Tangent::Retry);
                        let factor_iter = (!rollback).then_some(iter);
                        // Preserve the default single-chord pivot order
                        // when no transient acceleration was requested.
                        let default_refresh = !accelerated
                            && (1..4).contains(&iter)
                            && matches!(tangent, Tangent::Probe { .. } | Tangent::CheckChord(_));
                        let mode = if rollback || default_refresh {
                            crate::SparseLuMode::FullFactorPerStage
                        } else {
                            self.sparse_lu_mode
                        };
                        if let Some(solution) = w.try_spd(self, eq, plan) {
                            solution
                        } else {
                            w.solve_iteration(eq, plan, factor_iter, nonlinear, mode, factors)
                        }
                    }
                };
                if transient {
                    w.newton_scratch.limited_nr.record_stamp_refactors(
                        w.lu_calls.1 - prior_updates,
                        was_limited,
                        stamp_corrected,
                    );
                }
                let reused = reused && solve.is_ok();
                let solve = solve.or_else(|err| {
                    if self.traits().osdi && matches!(eq, Equation::Dc(_)) {
                        *factors = None;
                        dc::retry_access_kcl(&w.matrix, &w.rhs, &self.core, plan).ok_or(err)
                    } else {
                        retry_subnormal(w, err)
                    }
                });
                // Check that the conservative DC screen covers every small
                // rounded update, without using it to select a solve policy.
                let dc_candidate = cfg!(debug_assertions)
                    && matches!(eq, Equation::Dc(_))
                    && solve
                        .as_ref()
                        .is_ok_and(|(step, _)| self.dc_candidate(x, step, eq, iter));
                let mut differentiated = source_jump;
                let (mut y, mut metrics) = match (solve, eq) {
                    (Ok((mut y, m)), _) => {
                        if delta && !modified {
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
                        if let Some(solution) = self.flat_charge_projection(t, x, w, plan) {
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
                                self.differentiated_jump(
                                    t,
                                    x,
                                    q,
                                    w,
                                    !self.traits().nonlinear(),
                                    mode,
                                )?,
                                Metrics::default(),
                            )
                        }
                    }
                    (Err(e), _) => return Err(w.failed_solve(e, eq, delta, x)),
                };
                if matches!(tangent, Tangent::CheckChord(_))
                    && (metrics.sparse_fallback || y.iter().any(|v| !v.is_finite()))
                {
                    w.newton_scratch.recycle(y);
                    return Err(error("invalid Newton correction after chord").into());
                }
                // This output can feed an unlimited check or the next
                // limited probe. Check it before either can wake a limiter.
                if (modified || matches!(tangent, Tangent::CheckChord(_)))
                    && !w.inside_chord_region(self, &y, arenas.as_deref())
                {
                    w.newton_scratch.recycle(y);
                    return Err(error("chord left the TRAL anchor region").into());
                }
                if !modified {
                    metrics.assembly = assembly;
                }
                metrics.reused_factor |= reused;
                if metrics.rail_row_nnz == 0 {
                    if let Some(rail) = self.core.report_rail {
                        metrics.rail_row_nnz = w.system(eq).0.row(rail.0).len();
                    }
                }
                if matches!(eq, Equation::Dc(_)) {
                    w.dc_stats.iterations += 1;
                    #[cfg(test)]
                    if let Some(trace) = &mut w.newton_scratch.dc_trace {
                        trace.push(x.iter().map(|v| v.to_bits()).collect());
                    }
                }
                if !self.traits().nonlinear() {
                    if let Equation::Dc(terms) = eq {
                        if !self.dc_converged(t, &y, terms, w, dc::ResidualCheck::Standard)
                            && !self.refine_linear_dc(t, &mut y, plan, terms, w)?
                        {
                            return Err(error("DC residual exceeds tolerance").into());
                        }
                    }
                    return Ok(Break((y, metrics)));
                }
                // Keep only checked direct dense pivots. Driven bridges
                // select their own replay order and sparse retry.
                let keep = matches!(eq, Equation::Dc(_))
                    && w.drivers.is_empty()
                    && factors.as_ref().is_some_and(Factorization::is_dense);
                #[cfg(test)]
                let keep = keep && !w.newton_scratch.force_dc_pivoting;
                // A dense transient has no cached CSC tangent. Retain this
                // iteration's factor only through its own certification.
                let mut dense_defect = if certified
                    && self.reduced_newton
                    && transient
                    && !modified
                    && !w.direct_csc
                    && w.floating.is_none()
                    && w.shorts.is_empty()
                    && factors.as_ref().is_some_and(Factorization::is_dense)
                {
                    factors.take()
                } else {
                    None
                };
                if !keep {
                    // Return only storage. The next tangent still starts
                    // with an unrestricted, freshly ordered factorization.
                    if let Some(factor) = factors.take() {
                        w.newton_scratch.dc_dense.recycle(factor);
                    }
                }
                // Any tangent on a multi-root law can cross a turning point.
                // Keep the 1 V bound on every warm iteration, including when
                // a large absolute voltage makes the relative update small.
                let sweep_scale = if bound_sweep {
                    1. / self.excursion_by(|i| y[i] - x[i]).max(1.)
                } else {
                    1.
                };
                let check_update = !was_limited && sweep_scale == 1.;
                let mut corrected = false;
                if self.traits().osdi && check_update {
                    let [reltol, abstol, vntol] = self.core.tolerances;
                    let (rtol, atol) = if matches!(eq, Equation::Transient(..)) {
                        (reltol, vntol)
                    } else {
                        (1e-10, 1e-12)
                    };
                    let small = |i, change: f64, value: f64| {
                        if mode == JumpSolve::Refined {
                            // Source currents are certified by KCL. Their own
                            // updates can jitter at an ideal supply step.
                            return self.source_branch(i)
                                || change.abs()
                                    <= self.state_atol(i, vntol / 1000.) + 1e-9 * value.abs();
                        }
                        let floor = if self.source_branch(i) {
                            abstol.min(atol)
                        } else {
                            self.state_atol(i, atol)
                        };
                        change.abs() <= floor + rtol * value.abs()
                    };
                    let mut dc_check = dc::ResidualCheck::Standard;
                    let conv = crate::profiling::NewtonMisc::ConvCheck.enter();
                    let small_update = x.iter().zip(&y).enumerate().all(|(i, (a, b))| {
                        if small(i, a - b, *b) {
                            return true;
                        }
                        // A voltage source carries its resistive rail's
                        // cancellation error. Keep the existing k*Q allowance
                        // for reduced Newton and repeated full TRAL iterations.
                        if transient && self.source_branch(i) {
                            let allow_charge =
                                self.reduced_newton || (self.tral.is_some() && iter >= 8);
                            return self
                                .voltage_source_roundoff(w, i, &y, allow_charge)
                                .is_some_and(|floor| {
                                    (a - b).abs() <= abstol.min(atol) + rtol * b.abs() + floor
                                });
                        }
                        // Leakage through off devices can leave a weak node
                        // jittering in common mode. If any voltage needs
                        // this allowance, every unlimited row must balance
                        // without the Jacobian roundoff allowance.
                        if self.dc_voltage_jitter(eq, iter, i, a - b)
                            && ((a - b).abs() <= 1e-9 || self.shared_supply_shift(x, &y, a - b))
                        {
                            dc_check = dc::ResidualCheck::Strict;
                            return true;
                        }
                        false
                    });
                    debug_assert!(!matches!(eq, Equation::Dc(_)) || !small_update || dc_candidate);
                    // A large predictor error can require a fresh tangent
                    // before the limiter bank settles. Check the remaining
                    // correction with that LU just as after a chord, saving
                    // a limited device pass at y. The wider radius only
                    // schedules the unlimited balance and defect solve below.
                    let near = !small_update
                        && w.direct_csc
                        && (iter == 0
                            || (can_modify
                                && self.core.large_limiter_bank()
                                && !metrics.sparse_fallback))
                        && x.iter().zip(&y).enumerate().all(|(i, (a, b))| {
                            (a - b).abs() <= 1e-4
                                && ((iter == 0 && !used_bypass) || small(i, (a - b) * 0.1, *b))
                        })
                        && w.native
                            .as_ref()
                            .is_some_and(|n| self.can_check_stage(n) && n.can_check_chord());
                    drop(conv);
                    // Probes already rejected corrections. Check fresh stamps
                    // once, before an unlimited sample clears the buffers.
                    // A failed balance must retain the veto on seeding a probe.
                    corrected = (near || (small_update && iter < 3))
                        && can_modify
                        && self.stateful()
                        && !modified
                        && (w.jacobian_corrected
                            || w.native.as_ref().unwrap().has_limit_correction());
                    let chord = near && (iter == 0 || !corrected);
                    if entry && certified && !(small_update || chord) {
                        w.newton_scratch.recycle(y);
                        return Err(error("certified chord exceeds the update tolerance").into());
                    }
                    if small_update || chord {
                        let exact = !w.limited && !w.jacobian_corrected;
                        w.jacobian_corrected = false;
                        let native = w.native.as_mut().unwrap();
                        // The unlimited sample can itself wake the last latent device.
                        let used_latent = certified
                            && matches!(eq, Equation::Transient(..))
                            && native.has_latent();
                        let tran = !matches!(eq, Equation::Dc(_));
                        let pool = arenas.as_deref_mut().unwrap();
                        pool.restore(&private_history)?;
                        // Check the terminal bits independently of the chord
                        // radius. TRAL keeps ownership of its own endpoint.
                        let reuse = exact
                            && !used_bypass
                            && self.core.implicit_rows.is_empty()
                            && matches!(eq, Equation::Transient(..))
                            && self.pure_osdi_transient()
                            && native.reuse_newton_residual(t, x, &y, self.core.gmin, pool);
                        let residual =
                            modified && w.probe_cache.as_ref().is_some_and(|c| c.ready());
                        let cache = if residual {
                            &mut w.probe_cache
                        } else {
                            &mut w.jacobian_cache
                        };
                        let cached = !reuse
                            && direct
                            && self.core.large_limiter_bank()
                            && native.changed_columns().is_none()
                            && cache.as_ref().is_some_and(|c| c.ready());
                        let affine = if reuse {
                            false
                        } else {
                            let result = if cached {
                                cache
                                    .as_mut()
                                    .unwrap()
                                    .sample_unlimited(&self.core, pool, native, t, &y, false)
                            } else {
                                native
                                    .eval_locked(
                                        t,
                                        &y,
                                        EvalMode {
                                            analysis: Analysis::from_tran(tran),
                                            ..EvalMode::SAMPLE
                                        }
                                        .with_sources(eq.perturb()),
                                        self.core.gmin,
                                        mode == JumpSolve::Refined
                                            || (transient && !self.core.implicit_rows.is_empty()),
                                        pool,
                                    )
                                    .map(|_| false)
                            };
                            result.inspect_err(|_| w.invalidate_displaced_probes())?
                        };
                        let mut balanced = match eq {
                            Equation::Dc(terms) => self.dc_converged(t, &y, terms, w, dc_check),
                            _ => self.native_balanced(t, &y, eq, w, &mut balance, mode)?,
                        };
                        if balanced && affine {
                            // Only a surviving prediction needs the shifted
                            // limiter states for disk replay. Materialize those
                            // lanes alone and verify the actual curvature.
                            w.newton_scratch.recycle_balance(balance.take().unwrap());
                            let cache = if residual {
                                &mut w.probe_cache
                            } else {
                                &mut w.jacobian_cache
                            };
                            cache
                                .as_mut()
                                .unwrap()
                                .sample_unlimited(
                                    &self.core,
                                    pool,
                                    w.native.as_mut().unwrap(),
                                    t,
                                    &y,
                                    true,
                                )
                                .inspect_err(|_| w.invalidate_displaced_probes())?;
                            balanced = self.native_balanced(t, &y, eq, w, &mut balance, mode)?;
                        }
                        if self.stateful()
                            && w.native.as_ref().unwrap().limited
                            && (modified || matches!(tangent, Tangent::CheckChord(_)))
                        {
                            w.invalidate_displaced_probes();
                            return Err(error("limited chord endpoint").into());
                        }
                        // A sub-abstol residual can still imply a large voltage
                        // correction on a weak node. Without a matching direct
                        // tangent, require a fresh stamp at the candidate too.
                        // An ordinary balance miss continues through Newton
                        // damping. Certified latent devices must also wake
                        // on a miss, or the affine law would be used again.
                        let check_defect = balanced && (used_latent || used_bypass);
                        let failed_defect = check_defect
                            && w.check_defect_rows(
                                eq,
                                balance.as_ref().unwrap(),
                                &y,
                                small,
                                used_latent && self.reduced_newton,
                                dense_defect.as_mut(),
                            ) != Some(true);
                        if !balanced || failed_defect {
                            w.invalidate_displaced_probes();
                        }
                        // Preserve the full solver's configured certification
                        // policy when reduced Newton is disabled.
                        if !self.reduced_newton && used_latent && (!balanced || failed_defect) {
                            w.native.as_mut().unwrap().wake_latent();
                        }
                        // Even a small update can cross the trust boundary.
                        // The old affine residual no longer measures contraction.
                        if failed_defect
                            || (used_latent && !balanced)
                            || (modified && !w.native.as_ref().unwrap().can_check_chord())
                        {
                            if let Some(b) = balance.take() {
                                w.newton_scratch.recycle_balance(b);
                            }
                            if self.stateful()
                                && (modified || matches!(tangent, Tangent::CheckChord(_)))
                            {
                                w.newton_scratch.recycle(y);
                                return Err(error("TRAL chord requires a fresh tangent").into());
                            }
                            *next = Tangent::Fresh;
                            return Ok(Continue(y));
                        }
                        if balanced {
                            if (chord || entry)
                                && !w.chord_converged(
                                    eq,
                                    balance.as_ref().unwrap(),
                                    &y,
                                    small,
                                    check_defect,
                                )
                            {
                                w.invalidate_displaced_probes();
                                #[cfg(test)]
                                if entry {
                                    w.chords.advanced += 1;
                                    w.chords.small_advanced += usize::from(small_update);
                                }
                                w.newton_scratch.recycle_balance(balance.take().unwrap());
                                return Ok(Continue(y));
                            }
                            if let Some((q, current)) = differentiated {
                                w.mode = EvalMode::SAMPLE;
                                w.stamp_locked(
                                    self,
                                    t,
                                    &y,
                                    Equation::Differentiated(current),
                                    Some(pool),
                                );
                                if let Some(e) = w.native_error.take() {
                                    return Err(e.into());
                                }
                                let verified = self.differentiated_jump(t, &y, q, w, true, mode)?;
                                let converged = if mode == JumpSolve::Refined {
                                    y.iter()
                                        .zip(&verified)
                                        .enumerate()
                                        .all(|(i, (a, b))| small(i, a - b, *b))
                                } else {
                                    self.small_update(&y, &verified)
                                };
                                if !converged {
                                    return Ok(Continue(y));
                                }
                            }
                            // Balance alone does not establish uniqueness.
                            // Keep iterating from y with checked solves.
                            if transient && !w.certify_full_newton(eq) {
                                w.invalidate_displaced_probes();
                                w.newton_scratch.recycle_balance(balance.take().unwrap());
                                return Ok(Continue(y));
                            }
                            let native = w.native.as_mut().unwrap();
                            // Every balanced prediction has been confirmed above.
                            if cached && !native.limited {
                                let mut probe =
                                    w.newton_scratch.spare_probe.take().unwrap_or_default();
                                probe.capture(&y, self.core.gmin, native, pool);
                                balance.as_mut().unwrap().probe = Some(probe);
                            }
                            #[cfg(test)]
                            if entry {
                                w.chords.accepted += 1;
                            }
                            return Ok(Break((y, metrics)));
                        }
                    }
                }
                let builtin = !self.traits().osdi && check_update && iter != 0;
                let small = builtin && self.small_update_in(x, &y, mode);
                // Compare consecutive corrections only within an unlimited
                // stage. Iteration 11 seeds the norm for the first probe.
                let plateau = if iter >= 11
                    && builtin
                    && !w.limited
                    && (transient || (!small && matches!(eq, Equation::Dc(_) | Equation::Jump(..))))
                {
                    let norm = x
                        .iter()
                        .zip(&y)
                        .map(|(a, b)| (a - b).abs())
                        .fold(0., f64::max);
                    let stalled = prev_norm.replace(norm).is_some_and(|p| norm >= 0.5 * p);
                    // Slow linear convergence can look like a stall, so
                    // always bound the update. On a contracting DC
                    // solve, keep polishing until x already balances with
                    // the ordinary Jacobian allowance. The proposed y must
                    // then pass without that allowance.
                    let balanced_input = |w: &mut Workspace| match eq {
                        Equation::Dc(p) => {
                            self.dc_converged(t, x, p, w, dc::ResidualCheck::Standard)
                        }
                        // Across a switch edge, roundoff in a low-resistance
                        // feed can jitter a dependent voltage. Require a real
                        // stall and verify KCL and charge at y below.
                        Equation::Jump(..) => false,
                        _ => true,
                    };
                    iter >= 12
                        && norm.is_finite()
                        && trust_radius
                            .is_none_or(|r| self.excursion_by(|i| y[i] - x[i]) <= r.radius())
                        && self.deck_update(x, &y, w, eq)
                        && (stalled || balanced_input(w))
                } else {
                    prev_norm = None;
                    false
                };
                if small || plateau {
                    debug_assert!(!matches!(eq, Equation::Dc(_)) || dc_candidate);
                    // A failed plateau probe replaces the delta stamp at x
                    // with the trial at y. Keep the original failure evidence.
                    if !small && transient && iter + 1 == limit {
                        last_delta = Some(w.residual_ranking(eq, true, x));
                    }
                    w.mode = EvalMode {
                        analysis: Analysis::from_tran(!matches!(eq, Equation::Dc(_))),
                        ..EvalMode::SAMPLE
                    };
                    w.stamp_locked(self, t, &y, eq, arenas.as_deref_mut());
                    if let Some(e) = w.native_error.take() {
                        return Err(e.into());
                    }
                    #[cfg(any(test, feature = "profiling-counters"))]
                    let residual = crate::profiling::Phase::Residual.enter();
                    let (a, b) = w.system(eq);
                    let balanced = match eq {
                        Equation::Dc(p) => {
                            let check = if small {
                                dc::ResidualCheck::Standard
                            } else {
                                dc::ResidualCheck::Strict
                            };
                            self.dc_converged(t, &y, p, w, check)
                        }
                        // A purely relative error is unreliable on nearly
                        // open diode rows. Use the full KCL test there too.
                        _ if !plateau && self.core.devices.is_empty() && differentiated.is_none() => {
                            a.backward_error(&y, b) <= 1e-10
                        }
                        _ => (0..y.len()).all(|i| {
                            if source_jump.is_some_and(|(q, _)| q.released(i)) {
                                // The differentiated solve verifies KCL and supernode charge.
                                return true;
                            }
                            let floor = if matches!(eq, Equation::Jump(..))
                                && w.projection.differential.binary_search(&i).is_ok()
                            {
                                self.thermal_charge_atol(i).max(1e-26)
                            } else {
                                1e-12
                            };
                            balanced_row(a, b, &y, i, floor)
                        }),
                    };
                    #[cfg(any(test, feature = "profiling-counters"))]
                    drop(residual);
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
                            let verified = self.differentiated_jump(t, &y, q, w, true, mode)?;
                            if self.small_update_in(&y, &verified, mode) {
                                return Ok(Break((verified, metrics)));
                            }
                        } else if transient && !w.certify_full_newton(eq) {
                            return Ok(Continue(y));
                        } else {
                            // The unlimited restamp just evaluated both terminal
                            // laws at y. Capture the physical sample before the
                            // workspace can be reused by another stage or retry.
                            if matches!(eq, Equation::Transient(..)) && !w.prepared.is_empty() {
                                balance = Some(self.prepared_balance(w, t, &y)?);
                            }
                            return Ok(Break((y, metrics)));
                        }
                    }
                }
                let alpha = if modified {
                    1.
                } else {
                    self.newton_damping(x, &y, w, trust_radius.is_some())
                        .min(sweep_scale)
                };
                if (modified || matches!(tangent, Tangent::CheckChord(_)))
                    && (alpha != 1. || w.limited)
                {
                    w.newton_scratch.recycle(y);
                    return Err(error("limited chord trial").into());
                }
                if let (Equation::Dc(terms), Some(radius)) = (eq, trust_radius) {
                    let search = self.watchdog(
                        t,
                        x,
                        &mut y,
                        terms,
                        alpha,
                        radius,
                        w,
                        arenas.as_deref_mut(),
                        &sample_history,
                        stop,
                    );
                    // A line search can round back to x or exhaust its
                    // backtracks before the plateau probe. The watchdog
                    // retains the full undamped update in rhs. An unchanged
                    // first trial is normal for an already balanced seed.
                    if !refined_dc
                        && !self.traits().osdi
                        && check_update
                        && !w.limited
                        && alpha == 1.
                        && (small
                            || ((plateau || search.is_err() || (iter != 0 && y == x))
                                && w.rhs.iter().all(|d| d.abs() <= dc::REFINEMENT_LIMIT)))
                    {
                        dc::check_stop(stop)?;
                        refined_dc = true;
                        let check = if plateau {
                            dc::ResidualCheck::Strict
                        } else {
                            dc::ResidualCheck::Standard
                        };
                        if let Some(root) = self.refine_nonlinear_dc(t, x, plan, terms, w, check)? {
                            return Ok(Break((root, metrics)));
                        }
                    }
                    trust_radius = Some(search?);
                    return Ok(Continue(y));
                }
                // Allow a wider undamped step only after the first update.
                // Stop before iteration four's pivot search.
                if alpha != 1. {
                    for (&a, b) in x.iter().zip(&mut y) {
                        *b = a + alpha * (*b - a);
                    }
                } else {
                    let radius = if chord_depth > 1 && iter >= 1 {
                        0.15
                    } else {
                        0.01
                    };
                    let seedable = can_modify
                        && !certified
                        && (!modified || used_now + 1 < chord_depth)
                        && !corrected
                        && !w.jacobian_corrected
                        && !was_limited
                        && !w.limited
                        && w.mode.limit
                        && iter < 3
                        && w.direct_csc
                        && !metrics.sparse_fallback
                        && x.iter().zip(&y).all(|(a, b)| (a - b).abs() <= radius)
                        && w.native.as_ref().is_none_or(|n| n.can_seed_chord());
                    if seedable && !modified {
                        if let Some(norm) = w.residual_norm().filter(|&norm| norm > 0.) {
                            *next = Tangent::Probe { norm, used: 0 };
                        }
                    } else if seedable {
                        if let Tangent::CheckChord(norm) = *next {
                            *next = Tangent::Probe {
                                norm,
                                used: used_now + 1,
                            };
                        }
                    }
                }
                Ok(Continue(y))
            };
            // Each solve already returns an owned next iterate. Keep the last
            // three updates alive at the limit without copying or monitoring
            // corrections on convergent iterations.
            if carried.is_some() && can_modify {
                // The unlimited built-in balance check uses the row matrix
                // and clears direct_csc. The saved CSC can still serve a
                // residual probe if its frozen linear devices are current.
                w.direct_csc = self.fixed_norton_g(t) && w.same_constant_devices(self);
            }
            let mut tangent = match (carried, eq) {
                (Some(c), Equation::Transient(k, _))
                    if can_modify
                        && chord_depth > 1
                        && c.k_bits == k.to_bits()
                        && w.direct_csc
                        && w.direct_factor_current(k)
                        && gate.permit() =>
                {
                    Tangent::Probe {
                        norm: f64::INFINITY,
                        used: 0,
                    }
                }
                _ => Tangent::Fresh,
            };
            // An entry chord must be able to roll back to the predictor.
            let mut x = if matches!(tangent, Tangent::Probe { .. }) {
                #[cfg(test)]
                {
                    w.chords.entry_probes += 1;
                }
                let mut seed = w.newton_scratch.take_iterate();
                seed.clear();
                seed.extend_from_slice(guess);
                std::borrow::Cow::Owned(seed)
            } else {
                std::borrow::Cow::Borrowed(guess)
            };
            let recycle_until = if transient {
                limit - 3
            } else if matches!(eq, Equation::Jump(..)) {
                limit + 20
            } else {
                limit
            };
            // Keep the pre-chord iterate alive through the next fresh
            // factorization. A contracting step can still land on a flat
            // segment. Retry from the saved point without a second probe.
            let mut saved = None;
            let mut followup_image = None;
            let mut i = 0;
            while i < recycle_until {
                let result = iteration(i, &x, &mut w, &mut tangent, &mut followup_image);
                let trial = matches!(
                    tangent,
                    Tangent::CheckChord(_) | Tangent::Probe { used: 1.., .. }
                );
                if (trial || saved.is_some())
                    && result
                        .as_ref()
                        .is_err_and(|e| !is_fatal_osdi_error(&e.cause))
                {
                    if let Some((old, image)) = saved.take() {
                        followup_image = image;
                        #[cfg(test)]
                        {
                            w.chords.rollbacks += 1;
                            w.chords.entry_rollbacks += usize::from(i == 1);
                        }
                        w.newton_scratch.recycle(x.into_owned());
                        x = std::borrow::Cow::Owned(old);
                        i -= 1;
                    }
                    tangent = Tangent::Retry;
                    continue;
                }
                if let Some((old, _)) = saved.take() {
                    w.newton_scratch.recycle(old);
                }
                if result.is_err() {
                    self.capture_failure(t, &x, eq);
                }
                if let std::borrow::Cow::Owned(old) = x {
                    if trial && matches!(result, Ok(Continue(_))) {
                        saved = Some((old, followup_image));
                    } else {
                        w.newton_scratch.recycle(old);
                    }
                }
                match result? {
                    Break(solution) => return Ok(solution),
                    Continue(next) => x = std::borrow::Cow::Owned(next),
                }
                followup_image = None;
                i += 1;
            }
            if !transient {
                self.capture_failure(t, &x, eq);
                return Err(error("Newton iteration limit").into());
            }
            let a = match iteration(limit - 3, &x, &mut w, &mut tangent, &mut None)? {
                Break(solution) => return Ok(solution),
                Continue(next) => next,
            };
            let b = match iteration(limit - 2, &a, &mut w, &mut tangent, &mut None)? {
                Break(solution) => return Ok(solution),
                Continue(next) => next,
            };
            let last = match iteration(limit - 1, &b, &mut w, &mut tangent, &mut None)? {
                Break(solution) => return Ok(solution),
                Continue(next) => next,
            };
            self.capture_failure(t, &last, eq);
            let cause = error("Newton iteration limit");
            // Read the last assembled Newton equations without evaluating any
            // device again. A delta solve already stamped -residual at its
            // input. The unlimited small-update check uses an absolute stamp.
            Err(StageFailure {
                cause,
                evidence: Some(Box::new(NewtonEvidence {
                    residual: last_delta
                        .unwrap_or_else(|| w.residual_ranking(eq, w.mode.limit, &last)),
                    oscillation: NewtonEvidence::reversals([&x, &a, &b, &last]),
                })),
            })
        })();
        w.interior_newton = false;
        w.chord_base = None;
        // Both native and built-in balance checks can accept a tiny
        // correction. Neither establishes uniqueness of the tangent.
        let result = result.and_then(|solution| {
            w.certify_condensed_rank()?;
            Ok(solution)
        });
        if matches!(eq, Equation::Transient(..)) {
            w.newton_scratch.limited_nr.total_refactors += w.lu_calls.1 - before_refactors;
        }
        if let (Some(key), Ok((_, metrics))) = (linear_key, &result) {
            if !nonlinear && !w.sparse.has_linear_stamp() && !metrics.sparse_fallback {
                w.remember_linear_stage(key, eq, self.linear_capacity);
            }
        }
        #[cfg(test)]
        if w.chords.entries > prior_entries {
            w.chords.failed += usize::from(result.is_err());
        }
        if result.is_ok()
            && can_modify
            && chord_depth > 1
            && !w.limited
            && w.native.as_ref().is_none_or(|n| n.can_seed_chord())
        {
            if let Equation::Transient(k, _) = eq {
                if let Some(accepted) = entry_outcome {
                    gate.record(accepted);
                }
                w.stage_tangent = Some(StageTangent {
                    k_bits: k.to_bits(),
                    armed: false,
                    gate,
                });
            }
        }
        if nonlinear && matches!(eq, Equation::Dc(terms) if terms.swept.is_some()) {
            if let Some(factor) = factors.take() {
                w.newton_scratch.dc_dense.recycle(factor);
            }
        }
        if self.traits().osdi {
            w.timing.stage(count);
        }
        result.map(|(x, metrics)| {
            (
                x,
                StageReport {
                    floating_groups: std::mem::take(&mut w.floating_groups),
                    iterations: count,
                    metrics,
                    balance,
                },
            )
        })
    }
    // Conservative screen shared with dc_candidate. Newton also checks
    // the direction of larger shifts against the rounded solution.
    fn dc_voltage_jitter(&self, eq: Equation, iter: usize, row: usize, change: f64) -> bool {
        let cap = if iter >= 12 { 1e-6 } else { 1e-9 };
        iter >= 3
            && matches!(eq, Equation::Dc(terms) if terms.clean())
            && change.abs() <= self.core.tolerances[2].min(cap)
            && !self.source_branch(row)
            && self.core.is_dc_voltage_row(row)
    }
    fn shared_supply_shift(&self, x: &[f64], y: &[f64], change: f64) -> bool {
        // Keep the 1 nV ceiling for individual weak nodes. A floating
        // supply island can move by more in common mode. Require both
        // terminals of an independent supply to share that displacement
        // before scheduling the strict unlimited residual check.
        self.core.kvl.iter().any(|law| {
            if law.source.is_none() {
                return false;
            }
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            p != GROUND
                && n != GROUND
                && p != n
                && [p, n].iter().all(|node| {
                    ((x[node.0] - y[node.0]) - change).abs() <= 1e-9
                })
        })
    }

    // Convert the recovery voltage tolerance to charge. The absolute cap
    // prevents a large capacitor from masking incompatible target charges.
    fn jump_charge_floor(&self, c: &Matrix, i: usize) -> f64 {
        let scale: f64 = c.row(i).iter().map(|(_, v)| v.abs()).sum();
        (self.core.tolerances[2] / 1000. * scale).min(1e-21)
    }

    /// Test the unlimited non-DC terminal laws. Static bias charge
    /// cancels against the history before it contributes to the current scale.
    fn native_balanced(
        &self,
        t: f64,
        y: &[f64],
        eq: Equation,
        workspace: &mut Workspace,
        checked: &mut Option<VerifiedBalance>,
        mode: JumpSolve,
    ) -> Result<bool> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Residual.enter();
        let native = workspace.native.as_mut().unwrap();
        let differential = &workspace.projection.differential;
        let _balance = crate::profiling::NewtonMisc::Balance.enter();
        let [reltol, _, _] = self.core.tolerances;
        let scratch = &mut workspace.newton_scratch;
        let recovery_capacitance = match eq {
            Equation::Jump(target, _) if mode == JumpSolve::Refined => Some(
                self.total_capacitance(t, y, Some(native), None, target.knees, &mut scratch.flow),
            ),
            _ => None,
        };
        // At the unlimited candidate a single device SAMPLE supplies F
        // and Q. Add Q in registration order after the linear plate law.
        let floating = workspace
            .floating
            .as_ref()
            .filter(|_| matches!(eq, Equation::Transient(k, _) if k != 0.));
        let request = match eq {
            Equation::Transient(_, history) => {
                self.core
                    .q
                    .linear_into(y, workspace.workers, &mut scratch.charge)?;
                // With OSDI, only linear charge can use the floating projection.
                if let Some(p) = floating {
                    Some(FlowRequest::Floating(p, history, &mut scratch.native_rows))
                } else {
                    Some(FlowRequest::Charge(
                        &mut scratch.charge,
                        None,
                        workspace.workers,
                    ))
                }
            }
            Equation::Jump(_, current) => Some(FlowRequest::Jump(current)),
            _ => None,
        };
        let bound_step = self.physical_flow_into(
            t,
            y,
            eq.perturb(),
            true,
            Some(native),
            request,
            &mut scratch.flow,
        );
        let native = workspace.native.as_deref().unwrap();
        if let Equation::Transient(k, hist) = eq {
            // Compare the dynamic balance in place. Native charge and the
            // built-in charge use the same accepted node representatives.
            let mut wake_rows = std::mem::take(&mut workspace.newton_scratch.wake_rows);
            let q = &workspace.newton_scratch.charge;
            let residual = &workspace.newton_scratch.flow.r;
            let scale = &workspace.newton_scratch.flow.scale;
            // Recheck the algebraic constraint at the unlimited solution.
            for &i in self.implicit_rows() {
                workspace.newton_scratch.clamped[i] = native.integral_clamped(i, y[i]);
            }
            let row_balanced = |i: usize| {
                if workspace.newton_scratch.clamped.get(i) == Some(&true) {
                    return residual[i].abs() <= self.transient_residual_atol(i);
                }
                let (flow, stored) = if floating.is_some_and(|p| p.summed[i]) {
                    // The projected history contains only external current.
                    (workspace.newton_scratch.native_rows[i], 0.)
                } else {
                    (residual[i], k * (q[i] + native.q[i]))
                };
                let history = hist.get(i).copied().unwrap_or(0.);
                let dynamic = stored - history;
                // The subtraction can lose low bits when a scaled internal
                // charge is large even at a stationary bias (e.g. idt).
                let roundoff = 8. * f64::EPSILON * stored.abs().max(history.abs());
                let r = flow + dynamic;
                let s = scale[i] + dynamic.abs();
                if !r.is_finite() || !s.is_finite() {
                    return false;
                }
                let tolerance = self.transient_residual_atol(i) + reltol * s + roundoff;
                if r.abs() <= tolerance {
                    return true;
                }
                self.balance_roundoff(workspace, i, y, None)
                    .is_some_and(|floor| r.abs() <= tolerance + floor)
            };
            let balanced = all_rows(y.len(), workspace.workers, row_balanced)?;
            if !balanced
                && self.reduced_newton
                && self.tral.is_some_and(|t| t.certify)
                && native.has_latent()
            {
                wake_rows.clear();
                wake_rows.extend((0..y.len()).map(|i| !row_balanced(i)));
                wake_failed_rows(workspace.native.as_mut().unwrap(), &wake_rows);
                workspace.newton_scratch.wake_rows = wake_rows;
                return Ok(false);
            }
            if balanced {
                let scratch = &mut workspace.newton_scratch;
                let generation = native.generation.filter(|_| {
                    // Small limiter banks also replay an unlimited sample exactly
                    // at the same time and bias. Retain its generation only for
                    // endpoint validation, without enabling earlier chord checks.
                    let endpoint = self.core.replayable_limiters
                        && self.core.layouts.len() < 512
                        && self.core.only_diode_charges
                        && !self.core.osdi05;
                    (self.can_check_stage(native) || endpoint)
                        && !workspace.limited
                        && !native.limited
                });
                *checked = Some(scratch.take_balance(t, bound_step, generation));
            }
            workspace.newton_scratch.wake_rows = wake_rows;
            return Ok(balanced);
        }
        self.builtin_charge_into(
            t,
            y,
            workspace.workers,
            &mut scratch.charge,
            &mut scratch.flow,
        )?;
        let q = &mut scratch.charge;
        let residual = &mut scratch.flow.r;
        let scale = &mut scratch.flow.scale;
        let floor = &mut scratch.native_rows;
        floor.resize(y.len(), 0.);
        crate::linear::parallel_chunks(
            floor,
            crate::linear::CHUNK_ROWS,
            workspace.workers,
            |start, rows| {
                for (i, a) in rows.iter_mut().enumerate() {
                    *a = self.transient_residual_atol(start + i);
                }
            },
        )?;
        if let Equation::Jump(target, _) = eq {
            crate::linear::parallel_chunks(
                q,
                crate::linear::CHUNK_ROWS,
                workspace.workers,
                |start, rows| {
                    for (a, b) in rows.iter_mut().zip(&native.q[start..]) {
                        *a += b;
                    }
                },
            )?;
            for &i in differential {
                if target.released(i) {
                    // The differentiated solve verifies KCL and supernode charge.
                    residual[i] = 0.;
                    continue;
                }
                residual[i] = q[i] - target.charge[i];
                scale[i] = q[i].abs().max(target.charge[i].abs());
                floor[i] = self.thermal_charge_atol(i).max(1e-26);
                if let Some(c) = &recovery_capacitance {
                    if !self.core.thermal[i] {
                        floor[i] = floor[i].max(self.jump_charge_floor(c, i));
                    }
                }
            }
            if let Some(sources) = target.sources {
                // The differentiated solve checks the trial voltage laws
                // and the net current of each floating set of held plates.
                for &i in &sources.holds.nodes {
                    residual[i] = 0.;
                }
            }
        }
        all_rows(y.len(), workspace.workers, |i| {
            let (r, s) = (residual[i], scale[i]);
            r.is_finite() && s.is_finite() && r.abs() <= floor[i] + reltol * s
        })
    }
    fn small_update(&self, x: &[f64], y: &[f64]) -> bool {
        self.small_update_in(x, y, JumpSolve::Strict)
    }

    fn small_update_in(&self, x: &[f64], y: &[f64], mode: JumpSolve) -> bool {
        x.iter().zip(y).enumerate().all(|(i, (a, b))| {
            // A floating pair of linear capacitor plates can jitter in
            // common mode too. Only the refined jump uses a fraction of
            // VNTOL, retaining full charge and differentiated KCL checks.
            let atol = if mode == JumpSolve::Refined
                && !self.source_branch(i)
                && (self.device_storage(i) || self.differential(i))
            {
                (self.core.tolerances[2] / 1000.).max(1e-12)
            } else {
                1e-12
            };
            (a - b).abs() < self.state_atol(i, atol) + 1e-10 * b.abs()
        })
    }

    // A private derivative equation stores its argument on a separate
    // auxiliary unknown. Ordinary terminal charge and flux do not qualify.
    pub(crate) fn auxiliary_rate_input(&self, i: usize) -> Option<usize> {
        let &[(j, _)] = self.core.q.pat.row(i) else {
            return None;
        };
        (self.device_storage(i)
            && i != j
            && self.core.is_auxiliary_row(i)
            && self.core.is_auxiliary_row(j))
        .then_some(j)
    }

    pub(crate) fn rate_input_scale(&self, j: usize, x: &[f64]) -> f64 {
        let mut scale = x[j].abs();
        if let Some(&[p, n]) = self.core.difference_inputs.get(&Node(j)) {
            scale = scale.max(x[p.0].abs()).max(x[n.0].abs());
        }
        scale
    }

    fn deck_update(&self, x: &[f64], y: &[f64], w: &mut Workspace, eq: Equation) -> bool {
        let [reltol, abstol, vntol] = self.core.tolerances;
        let matrix = &w.matrix;
        let direct = w.direct_csc.then(|| {
            let slots = Workspace::direct_csc_slots(&mut w.sparse, w.condense.as_deref());
            (slots, &w.fused.as_ref().unwrap().values)
        });
        let coefficient = |g, slot: usize| direct.map_or(g, |(map, values)| values[map[slot]]);
        x.iter().zip(y).enumerate().all(|(i, (&a, &b))| {
            let change = (a - b).abs();
            let relative = reltol * a.abs().max(b.abs());
            if !self.source_branch(i) {
                let tolerance = self.state_atol(i, vntol) + relative;
                if change <= tolerance {
                    return true;
                }
                if let Equation::Transient(k, _) = eq {
                    if change <= self.winding_voltage_atol(i, k) {
                        return true;
                    }
                }
                // In a private ddt equation y - k*z = history, one ulp
                // of either input can move the rate by more than VNTOL. Bound
                // only the rate update. The unlimited restamp still checks
                // every equation, including the KCL that consumes y.
                if w.mode.analysis != Analysis::Tran {
                    return false;
                }
                let Some(j) = self.auxiliary_rate_input(i) else {
                    return false;
                };
                let mut unit = false;
                let mut scale = 0.;
                for (&(col, g), slot) in matrix.row(i).iter().zip(matrix.row_slots(i)) {
                    let g = coefficient(g, slot);
                    if col == i {
                        unit = g == 1.;
                    } else if col == j {
                        scale = g.abs() * self.rate_input_scale(j, x);
                    } else if g != 0. {
                        return false;
                    }
                }
                return unit
                    && scale.is_finite()
                    && change <= tolerance + 8. * f64::EPSILON * scale;
            }
            if change <= abstol + relative {
                return true;
            }
            // A branch equation is in volts. Bound current roundoff by
            // |J| |x| on the incident KCL rows instead.
            let scale = matrix
                .row(i)
                .iter()
                .filter(|&&(r, _)| {
                    !self.source_branch(r)
                        && matrix.row(r).binary_search_by_key(&i, |p| p.0).is_ok()
                })
                .map(|&(r, _)| {
                    matrix
                        .row(r)
                        .iter()
                        .zip(matrix.row_slots(r))
                        .map(|(&(j, g), slot)| (coefficient(g, slot) * x[j]).abs())
                        .sum::<f64>()
                })
                .fold(0., f64::max);
            scale.is_finite() && change <= abstol + relative + 8. * f64::EPSILON * scale
        })
    }

    /// Temperature-adjusted intrinsic model, including any private series nodes.
    pub fn mos1_instance(&self, name: &str) -> Option<&Mos1> {
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .find_map(|(key, device)| match device {
                sens::Device::Mos1(mos, ..) if key.eq_ignore_ascii_case(name) => Some(mos.as_ref()),
                _ => None,
            })
    }

    fn mos1_devices(&self) -> impl Iterator<Item = &Mos1> {
        // Both named and unnamed MOS1 instances register their scaled model here.
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .filter_map(|(_, device)| match device {
                sens::Device::Mos1(mos, ..) => Some(mos.as_ref()),
                _ => None,
            })
    }

    pub(crate) fn has_pn_junctions(&self) -> bool {
        !self.core.diode_instances.is_empty()
            || !self.core.bjts.is_empty()
            || self.mos1_devices().next().is_some()
    }

    // A periodic Newton correction can span many thermal voltages when
    // the initial strobe leaves a charged junction nearly open.
    pub(crate) fn junction_damping(&self, x: &[f64], y: &[f64]) -> f64 {
        let mut alpha = self.diode_damping(x, y);
        for diode in &self.core.diode_instances {
            let DiodeInstance::Foundry { junctions, .. } = diode else {
                continue;
            };
            // Bottom and sidewall can have distinct intrinsic anodes behind RS and RSW.
            for Device(junction) in &self.core.devices[junctions.clone()] {
                let terminals = |state: &[f64]| [0, 1].map(|i| voltage(state, junction.nodes()[i]));
                alpha = alpha.min(junction.damping(&terminals(x), &terminals(y)));
            }
        }
        for bjt in &self.core.bjts {
            let terminals = |state: &[f64]| [0, 1, 2].map(|i| voltage(state, bjt.nodes()[i]));
            alpha = alpha.min(bjt.damping(&terminals(x), &terminals(y)));
        }
        for mos in self.mos1_devices() {
            let terminals = |state: &[f64]| mos.terminals.map(|node| voltage(state, node));
            alpha = alpha.min(mos.damping(&terminals(x), &terminals(y)));
        }
        alpha
    }

    fn newton_damping(&self, x: &[f64], y: &[f64], w: &mut Workspace, watchdog: bool) -> f64 {
        let alpha = self.diode_damping(x, y);
        let mut alpha = self.device_damping(x, y, w, alpha, &self.core.damping_devices);
        if watchdog {
            return alpha;
        }
        for &i in &self.core.temperature_rows {
            let change = (y[i] - x[i]).abs();
            if change > THERMAL_TRUST_RADIUS {
                alpha = alpha.min(THERMAL_TRUST_RADIUS / change);
            }
        }
        alpha
    }

    fn device_damping(
        &self,
        x: &[f64],
        y: &[f64],
        w: &mut Workspace,
        mut alpha: f64,
        devices: &[usize],
    ) -> f64 {
        // Damping visits one device at a time, after the parallel evaluation.
        let proposed = &mut w.newton_scratch.flow.local;
        let mut old_buf = [0.; 72];
        let mut new_buf = [0.; 72];
        for &index in devices {
            let dev = &self.core.devices[index];
            let nodes = dev.0.nodes();
            let damping = if nodes.len() <= 72 {
                let m = nodes.len();
                for (k, &node) in nodes.iter().enumerate() {
                    old_buf[k] = voltage(x, node);
                    new_buf[k] = voltage(y, node);
                }
                dev.0.damping(&old_buf[..m], &new_buf[..m])
            } else {
                let prepared = &mut w.prepared[index];
                prepared.local.clear();
                prepared.local.extend(nodes.iter().map(|&i| voltage(x, i)));
                proposed.clear();
                proposed.extend(nodes.iter().map(|&i| voltage(y, i)));
                dev.0.damping(&prepared.local, proposed)
            };
            // min ignores NaN. Preserve the full step's damping policy but
            // never let an invalid limiter result authorize a frozen tangent.
            w.limited |= !damping.is_finite();
            alpha = alpha.min(damping);
        }
        alpha
    }

    fn diode_damping(&self, x: &[f64], y: &[f64]) -> f64 {
        Self::diode_damping_for(x, y, &self.core.diodes)
    }

    fn diode_damping_for<'a>(
        x: &[f64],
        y: &[f64],
        diodes: impl IntoIterator<Item = &'a Diode>,
    ) -> f64 {
        let mut alpha = 1f64;
        for d in diodes {
            let old = voltage(x, d.p) - voltage(x, d.n);
            let new = voltage(y, d.p) - voltage(y, d.n);
            if new == old {
                continue;
            }
            let limit = match d.breakdown {
                Some(b) if new < -b.bv - 2. * d.vt && new < old => {
                    -b.bv - pnjlim(-b.bv - new, -b.bv - old, d.vt, 0.)
                }
                _ => pnjlim(new, old, d.vt, d.vcrit),
            };
            alpha = alpha.min(((limit - old) / (new - old)).clamp(1e-12, 1.));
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
        let scratch = &mut w.newton_scratch;
        let mut v = x.to_vec();
        for &i in &w.projection.differential {
            if a.row(i).iter().any(|e| e.1 != 0.) {
                continue;
            }
            for &(j, _) in self.core.q.pat.row(i) {
                let h = f64::EPSILON.cbrt() * x[j].abs().max(1.);
                v[j] = x[j] + h;
                self.builtin_charge_into(t, &v, w.workers, &mut scratch.charge, &mut scratch.flow)
                    .ok()?;
                let hi = scratch.charge[i];
                v[j] = x[j] - h;
                self.builtin_charge_into(t, &v, w.workers, &mut scratch.charge, &mut scratch.flow)
                    .ok()?;
                let lo = scratch.charge[i];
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
        target: JumpCharge,
        workspace: &mut Workspace,
        verify: bool,
        mode: JumpSolve,
    ) -> Result<Vec<f64>> {
        // A simultaneous source corner can reverse the branch voltage.
        // Use the outgoing trial rates to choose dQ/dV, rechecking all
        // coincident knees because changing one slope can affect another.
        let mut knees = target.knees.to_vec();
        for _ in 0..32 {
            let trial_target = JumpCharge {
                knees: &knees,
                mode,
                ..target
            };
            let first = self.differentiated_trial(t, x, trial_target, workspace, verify);
            // A free common-mode rate can spoil rank on a floating plate
            // even in an intermediate Newton tangent. A private ddt input
            // can mix a femtofarad coefficient with a unit rate. At a linear
            // corner, cancelling DC flux terms can leave a spurious winding
            // voltage. Refine in scaled rate units and verify the original rows.
            let retry = || {
                !self.core.groups.is_empty()
                    || (verify
                        && (workspace.native.is_some()
                            || self.is_purely_linear_for_lu_reuse()
                            || (!self.has_inductors() && self.traits().nl_charge)))
            };
            let mut trial = match first {
                Err(e) if mode == JumpSolve::Strict && retry() => {
                    let refined = JumpCharge {
                        mode: JumpSolve::Refined,
                        ..trial_target
                    };
                    self.differentiated_trial(t, x, refined, workspace, verify)
                        .map_err(|_| e)?
                }
                result => result?,
            };
            let rates = &trial[x.len()..];
            let mut changed = false;
            for knee in &mut knees {
                let [p, n] = knee.terminals;
                let dv = voltage(rates, p) - voltage(rates, n);
                if dv != 0. && knee.rising != (dv > 0.) {
                    knee.rising = dv > 0.;
                    changed = true;
                }
            }
            if !changed {
                trial.truncate(x.len());
                return Ok(trial);
            }
        }
        Err(error("charge knee slope iteration limit"))
    }

    // Structural zeros can join unrelated gate nets to a supply. Recover
    // the actual components from the evaluated Jacobian for this jump.
    fn floating_charge_components(
        &self,
        split_groups: bool,
        q: &Matrix,
        g: &Matrix,
        target: JumpCharge,
    ) -> Vec<ChargeComponent> {
        let n = q.dim();
        let mut edges = Vec::new();
        for i in 0..n {
            let excluded = !self.differential(i)
                || target.released(i)
                || self.core.thermal[i]
                || self.residual_row(Node(i)) != Node(i)
                || g.row(i)
                    .iter()
                    .any(|&(j, v)| v != 0. && self.source_branch(j));
            // Ground an excluded component. A self edge keeps isolated
            // patterned rows whose evaluated capacitance is exactly zero.
            edges.push((Node(i), if excluded { GROUND } else { Node(i) }));
            for &(j, c) in q.row(i) {
                // Temperature dependence of Q does not transfer charge.
                if c == 0. || j == i || self.core.thermal[j] {
                    continue;
                }
                // A saturated junction can have a derivative below the
                // rounding error of a neighbouring diagonal. Ignore it for
                // connectivity only. The charge equations keep every entry.
                if split_groups
                    && c.abs() <= f64::EPSILON * q.get(i, i).abs().max(q.get(j, j).abs())
                {
                    continue;
                }
                edges.push((Node(i), Node(j)));
            }
        }
        for group in &self.core.groups {
            // Only the representative already has summed KCL. Structural
            // zeros can split off further floating junctions in a device
            // whose temperature is a separate state.
            let projected = if split_groups {
                &group[..1]
            } else {
                group.as_slice()
            };
            edges.extend(projected.iter().map(|&i| (Node(i), GROUND)));
        }
        floating_caps(n, &edges)
            .into_iter()
            .filter_map(|mut rows| {
                rows.sort_unstable();
                let mut columns = BTreeMap::<usize, (f64, f64)>::new();
                for &i in &rows {
                    for &(j, c) in q.row(i) {
                        let (sum, scale) = columns.entry(j).or_default();
                        *sum += c;
                        *scale += c.abs();
                    }
                }
                let peak = columns.values().map(|&(_, scale)| scale).fold(0., f64::max);
                if columns.values().any(|&(sum, _)| sum.abs() > peak / 1024.) {
                    return None;
                }
                let cutoff = peak / (1_u64 << 24) as f64;
                let column_sums = columns
                    .into_iter()
                    .filter_map(|(j, (sum, _))| (sum.abs() > cutoff).then_some((j, sum)))
                    .collect();
                Some(ChargeComponent { rows, column_sums })
            })
            .collect()
    }

    fn differentiated_trial(
        &self,
        t: f64,
        x: &[f64],
        target: JumpCharge,
        workspace: &mut Workspace,
        verify: bool,
    ) -> Result<Vec<f64>> {
        // A failed solve consumed its equations. Rebuild only on the
        // native failure path, using the same unlimited device stamp.
        match self.solve_jump_trial(t, x, target, workspace, verify, None) {
            Err(e) if workspace.native.is_some() => {
                self.solve_jump_trial(t, x, target, workspace, verify, Some(e))
            }
            result => result,
        }
    }

    fn solve_jump_trial(
        &self,
        t: f64,
        x: &[f64],
        target: JumpCharge,
        workspace: &mut Workspace,
        verify: bool,
        failure: Option<crate::api::AmsError>,
    ) -> Result<Vec<f64>> {
        let g = &workspace.matrix;
        let b = &workspace.rhs;
        let n = x.len();
        let scratch = &mut workspace.newton_scratch;
        let q = self.total_capacitance(
            t,
            x,
            workspace.native.as_mut(),
            None,
            target.knees,
            &mut scratch.flow,
        );
        let native = workspace.native.as_ref();
        // A self-heating model can have several independent electrical
        // charge groups sharing a temperature. Project the same groups
        // throughout Newton, even if a rounded pivot looks nonsingular.
        let heated = native.is_some() && self.core.heat_capacity.iter().any(|&c| c > 0.);
        let mut recovery = if heated || failure.is_some() {
            let split = heated || (t > 0. && !self.core.heat_capacity.is_empty());
            let groups = self.floating_charge_components(split, &q, g, target);
            if groups.is_empty() {
                if let Some(e) = failure {
                    return Err(e);
                }
                None
            } else {
                Some((groups, Vec::with_capacity(n)))
            }
        } else {
            None
        };
        let qx = &mut scratch.charge;
        self.builtin_charge_into(t, x, 1, qx, &mut scratch.flow)?;
        if let Some(d) = native {
            for (v, b) in qx.iter_mut().zip(&d.q) {
                *v += b;
            }
        }
        let mut dq_dt = vec![0.; n];
        let mut db = vec![0.; n];
        let mut tails = InjectionTails::new(&self.core);
        let stamp = &mut scratch.flow.out;
        let mut near = LocalStamp::default();
        let mut far = LocalStamp::default();
        let local = &mut scratch.flow.local;
        for dev in &self.core.devices {
            evaluate(&*dev.0, t, x, EvalMode::SAMPLE, local, stamp);
            for (&row, &value) in dev.0.nodes().iter().zip(&stamp.dq_dt) {
                inject(&mut dq_dt, self.core.representative(row), value);
            }
            // The differentiated algebraic constraint is J_f x' = b' - ∂f/∂t.
            // DeviceEval supplies J_f but behavioral laws can also depend on
            // time explicitly. Take a second-order right derivative at fixed x
            // so a breakpoint never samples the preceding segment.
            if !dev.0.is_time_invariant() {
                let h = (t + t.abs().max(1e-12) * f64::EPSILON.cbrt()) - t;
                evaluate(&*dev.0, t + h, x, EvalMode::SAMPLE, local, &mut near);
                evaluate(&*dev.0, t + 2. * h, x, EvalMode::SAMPLE, local, &mut far);
                for (i, &row) in dev.0.nodes().iter().enumerate() {
                    let slope =
                        (4. * (near.f[i] - stamp.f[i]) - (far.f[i] - stamp.f[i])) / (2. * h);
                    tails.add(&mut db, row, -slope);
                }
            }
        }
        let mut cx = q.product(x);
        // The Meyer partition affects the flow, but each private rate
        // row stores exactly -C*(Vg - Vpin). Its linearization has zero
        // offset. Subtracting separately rounded products here can move
        // a clamped voltage by an ulp on every Newton iteration, enough
        // to upset KCL through a low resistance at a source corner.
        for (_, device) in self.core.sens_devices.ordinary() {
            if let sens::Device::Mos1(_, Some(gate), ..) = device {
                for row in &gate.nodes[4..] {
                    cx[row.0] = qx[row.0];
                }
            }
        }
        let mut dg = Matrix::new(n);
        for (p, n, s) in &self.core.sources {
            tails.add(&mut db, *p, s.slope(t));
            tails.add(&mut db, *n, -s.slope(t))
        }
        for tr in self.transitions.iter() {
            tails.add(&mut db, tr.branch, tr.slope(t));
        }
        for current @ SmoothCurrent(p, n, _) in &self.core.smooth {
            let slope = current.sample_with_slope(t, self.source_limit).1;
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
        let mut kcl_rows = Vec::new();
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
        let winding = |i| self.source_branch(i) && self.differential(i);
        // Linearize the conserved quantity itself: sum both the charge
        // Jacobian and the nonlinear offset in stable node order.
        let charge_equation = |rows: &[usize]| {
            let mut r = BTreeMap::new();
            let mut atol = floor;
            for &i in rows {
                for &(j, v) in q.row(i) {
                    *r.entry(j).or_insert(0.) += v;
                }
                // Allow charge roundoff when KVL clamps a voltage near zero.
                atol = atol
                    .max(self.thermal_charge_atol(i))
                    .max(8. * f64::EPSILON * q.row(i).iter().map(|(_, c)| c.abs()).sum::<f64>());
            }
            let mut rhs = summed_kcl(rows, target.charge, &[]);
            if self.traits().nl_charge {
                rhs += summed_kcl(rows, &cx, &[]) - summed_kcl(rows, qx, &[]);
            }
            (r, rhs, atol)
        };
        if let Some(sources) = target.sources {
            for rows in &sources.supernodes {
                equations.push(charge_equation(rows));
            }
            // Until the event supplies its coefficient a charge can have
            // zero slope. Hold the declared branch difference and its rate.
            for &(p, neg) in &sources.holds.branches {
                let row = |offset| {
                    [(p, 1.), (neg, -1.)]
                        .into_iter()
                        .filter(|&(pin, _)| pin != GROUND)
                        .map(|(pin, sign)| (offset + pin.0, sign))
                        .collect()
                };
                let value = voltage(&self.core.init, p) - voltage(&self.core.init, neg);
                equations.push((row(0), value, 0.));
                equations.push((row(n), 0., 0.));
            }
            // A trial hold exchanges current only between its plates. Sum
            // their KCL so the external circuit still sets the common mode.
            for rows in &sources.holds.floating {
                let mut row = BTreeMap::new();
                for &i in rows {
                    for &(j, v) in g.row(i) {
                        *row.entry(j).or_default() += v;
                    }
                    for &(j, v) in q.row(i) {
                        *row.entry(n + j).or_default() += v;
                    }
                }
                let rhs = summed_kcl(rows, b, &[]) - summed_kcl(rows, &dq_dt, &[]);
                equations.push((row, rhs, floor));
            }
        }
        for i in 0..n {
            if target.sources.is_some_and(|s| s.holds.nodes.contains(&i)) {
                // Recovery is indexed by the original rows. Released plates
                // never participate in a recovered charge component.
                if let Some((_, positions)) = &mut recovery {
                    positions.push(equations.len());
                }
                continue;
            }
            // Use the same independent set of KCL rows as the ordinary
            // jump. Eliminating the terminal currents numerically would
            // round away the low parts of the external injections.
            let stored = self.differential(i);
            // With self-heating disabled, a patterned thermal row may
            // store no heat. Use the algebraic law for its post-event
            // rate while retaining the charge consistency check below.
            if t > 0. && stored && self.core.thermal[i] && q.row(i).iter().all(|&(_, v)| v == 0.) {
                equations.push(derivative(&[i]));
            }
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
                if !target.released(i) {
                    let mut charge = charge_equation(&[i]);
                    if winding(i) && self.core.passive_rlc && self.core.shorts.is_empty() {
                        // At a node incident only on windings and current
                        // sources the voltage rate is free. Use its column
                        // for the voltage impulse in integrated KVL,
                        // -L i+ + (impulse_p - impulse_n) = -L i-. The
                        // differentiated KCL still sets the finite voltage.
                        for &(j, sign) in g.row(i) {
                            if !self.source_branch(j)
                                && !self.differential(j)
                                && g.row(j).iter().all(|&(k, _)| winding(k))
                            {
                                charge.0.insert(n + j, sign);
                            }
                        }
                    }
                    if native.is_some() && target.mode == JumpSolve::Refined && !self.core.thermal[i] {
                        charge.2 = charge.2.max(self.jump_charge_floor(&q, i));
                    }
                    equations.push(charge);
                }
                if !summed {
                    for &(j, v) in q.row(i) {
                        r.insert(n + j, v);
                    }
                }
            }
            let rhs = if summed { b[i] } else { b[i] - dq_dt[i] };
            // Leakage on a built-in charge-storage node also needs the
            // voltage-bounded current tolerance after strict verification.
            // Only the KCL row is in amperes, never charge, KVL or rates.
            if verify
                && (native.is_some() || self.device_storage(i))
                && !self.core.thermal[i]
                && !self.source_branch(i)
            {
                kcl_rows.push(equations.len());
            }
            if let Some((_, positions)) = &mut recovery {
                positions.push(equations.len());
            }
            equations.push((r, rhs, floor));
        }
        for group in &self.core.groups {
            let mut law = derivative(group);
            if workspace.projection.clamped_winding || !workspace.projection.terminals.is_empty() {
                // Use the same summed G as the static KCL. The added
                // private RS nodes have no explicit time dependence.
                law.0.retain(|&j, _| j < n);
                for &(j, v) in workspace.projection.matrix.row(group[0]) {
                    law.0.insert(n + j, v);
                }
            }
            equations.push(law)
        }
        if target.mode == JumpSolve::Refined
            && self.has_inductors()
            && self.core.passive_rlc
            && self.is_purely_linear_for_lu_reuse()
        {
            // A winding's KVL contains the terminal voltages, never their
            // rates. A common shift of all voltage rates on the other side
            // of an inductive cutset is therefore free. Choose one rate
            // reference before pivoting, leaving all state equations intact.
            let mut edges = self.core.caps.clone();
            for &(p, _, a, b, _) in &self.core.linear_branches {
                if p == GROUND || !self.source_branch(p.0) || !self.differential(p.0) {
                    edges.push((a, b));
                }
            }
            for group in floating_caps(n, &edges) {
                if let Some(i) = group.into_iter().find(|&i| self.differential(i)) {
                    equations.push((BTreeMap::from([(n + i, 1.)]), 0., 0.));
                }
            }
        }
        for &(primary, secondary, turns) in &workspace.projection.perfect_couplings {
            if primary >= n || secondary >= n || !turns.is_finite() || turns == 0. {
                return Err(error("invalid perfectly coupled windings"));
            }
            // The two flux rows are proportional, so subtracting their
            // KVL equations gives vs = turns * vp. Its derivative fixes
            // the capacitor currents even when both voltages are stored.
            let (mut row, rhs, _) = derivative(&[secondary]);
            let (primary_row, primary_rhs, _) = derivative(&[primary]);
            for (j, value) in primary_row {
                *row.entry(j).or_default() -= turns * value;
            }
            equations.push((row, rhs - turns * primary_rhs, floor));
        }
        let mut recovered_rows = Vec::new();
        if let Some((groups, positions)) = recovery {
            for ChargeComponent { rows, column_sums } in groups {
                let kcl = positions[rows[0]];
                // Internal displacement currents cancel identically. Summing
                // their rounded products would perturb the common-mode voltage.
                let mut row = BTreeMap::new();
                for &i in &rows {
                    for &(j, v) in g.row(i) {
                        *row.entry(j).or_default() += v;
                    }
                }
                for (&j, &v) in &column_sums {
                    row.insert(n + j, v);
                }
                let rhs = summed_kcl(&rows, b, &[]) - summed_kcl(&rows, &dq_dt, &[]);
                equations[kcl] = (row, rhs, floor);
                if column_sums.is_empty() {
                    // Leave an empty slot to preserve stable verification IDs.
                    equations[kcl - 1] = (BTreeMap::new(), 0., 0.);
                    let (row, rhs, _) = derivative(&rows);
                    // The differentiated common-mode constraint is in A/s.
                    equations.push((row, rhs, self.current_tolerance() * (1_u64 << 40) as f64));
                } else {
                    let (_, rhs, atol) = charge_equation(&rows);
                    equations[kcl - 1] = (column_sums, rhs, atol);
                }
                recovered_rows.push(rows);
            }
        }
        let [_, abstol, vntol] = self.core.tolerances;
        let trial = crate::linear::jump_state_and_rates(
            equations,
            n,
            verify,
            &kcl_rows,
            abstol,
            vntol,
            target.mode,
        )?;
        if !recovered_rows.is_empty() {
            workspace.floating_groups = recovered_rows;
        }
        Ok(trial)
    }
    pub(crate) fn record_floating_jump(&mut self, time: f64) {
        self.floating_jump = Some(self.floating_jump.map_or(time, |last| last.max(time)));
    }

    pub(crate) fn settled_jump(
        &mut self,
        t: f64,
        seed: &JumpSeed,
        current: &[f64],
        knees: &[ChargeKnee],
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        for _ in 0..32 {
            let JumpSolution { x, floating_group } =
                self.jump_with_current(t, &seed.x_minus, &seed.q_minus, current, knees, backend)
                    .inspect_err(|_| self.capture_event_failure(t, &seed.x_minus))?;
            if floating_group {
                self.record_floating_jump(t);
            }
            if !self.update_switches(&x) {
                return Ok(x);
            }
        }
        self.capture_event_failure(t, &seed.x_minus);
        Err(error("switch iteration limit"))
    }
    pub fn has_discrete_switches(&self) -> bool {
        self.switches.iter().any(|s| s.discrete_control().is_some())
    }

    pub(crate) fn update_switches(&mut self, x: &[f64]) -> bool {
        let mut changed = false;
        self.finish_input_edit();
        for s in Arc::make_mut(&mut self.switches) {
            if s.needs_change(x) {
                s.on = !s.on;
                changed = true;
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
fn finite_sample<T: AsRef<[f64]>>(values: T) -> Result<T> {
    // Reduce the magnitude bits without a branch per sampled row.
    if crate::sparse_lu::max_abs(0., values.as_ref().iter().copied()).is_finite() {
        Ok(values)
    } else {
        Err(error("non-finite DAE residual or charge"))
    }
}

// Local to one bias point. Simultaneous updates can make a latch alternate
// between all open and all closed. On a repeated pattern change just one
// inconsistent switch, then solve again before judging any other control.
pub(crate) struct SwitchSettlement {
    seen: std::collections::BTreeSet<Vec<bool>>,
    cold: bool,
}

impl SwitchSettlement {
    pub(crate) fn new(cold: bool) -> Self {
        Self {
            seen: Default::default(),
            cold,
        }
    }

    pub(crate) fn update(&mut self, c: &mut Circuit, x: &[f64]) -> bool {
        let Some(first) = c.switches.iter().position(|s| s.needs_change(x)) else {
            return false;
        };
        if c.switches.len() == 1 || self.seen.insert(c.switch_state_snapshot()) {
            return c.update_switches(x);
        }
        // A nodeset only breaks ties on cold startup. It cannot force a
        // switch against its solved control or override a warm sweep.
        let mut index = first;
        if self.cold && !c.core.nodeset.is_empty() {
            let mut hinted = x.to_vec();
            for &(node, value) in &c.core.nodeset {
                hinted[node.0] = value;
            }
            index = c
                .switches
                .iter()
                .position(|s| s.needs_change(x) && s.needs_change(&hinted))
                .unwrap_or(first);
        }
        let s = c.runtime_switch_mut(index);
        s.on = !s.on;
        true
    }
}

#[derive(Clone, Copy)]
enum DcPass {
    Standard,
    Endpoint,
    Sweep,
}

#[derive(Clone, Copy)]
struct DcTerms {
    swept: Option<(usize, f64)>,
    swept2: Option<(usize, f64)>,
    cold_init: bool,
    clamp_ic: bool,
    clamp_nodeset: bool,
    waveform_bias: bool,
    watchdog: dc::Watchdog,
    pass: DcPass,
    can_cutback: bool,
    series_gmin: bool,
    g: f64,
    alpha: f64,
}
impl DcTerms {
    const FROZEN: Self = Self {
        waveform_bias: true,
        ..Self::CLEAN
    };
    const CLEAN: Self = Self {
        swept: None,
        swept2: None,
        cold_init: false,
        clamp_ic: false,
        clamp_nodeset: false,
        waveform_bias: false,
        watchdog: dc::Watchdog::Standard,
        pass: DcPass::Standard,
        can_cutback: false,
        series_gmin: false,
        g: 0.,
        alpha: 1.,
    };
    fn clamps(self, circuit: &Circuit) -> impl Iterator<Item = (Node, f64)> + '_ {
        let hints = if self.clamp_nodeset {
            circuit.nodeset_clamps()
        } else {
            &[]
        };
        let initial = if self.clamp_ic {
            circuit.dc_clamps()
        } else {
            &[]
        };
        hints
            .iter()
            .copied()
            .chain(initial.iter().map(|&i| (i, circuit.core.init[i.0])))
    }

    fn shunts(self, core: &Core) -> &[Node] {
        if self.series_gmin {
            if let Some(Some(nodes)) = core.plans.series_gmin.get() {
                return nodes;
            }
        }
        &core.gmin_nodes
    }

    fn sweep_probe(self) -> Self {
        // Native limiters remain active. Without the watchdog Newton takes
        // no per-iteration arena snapshots for speculative merit samples.
        Self {
            watchdog: dc::Watchdog::Disabled,
            pass: DcPass::Sweep,
            ..self
        }
    }

    fn source_value(self, index: usize, core: &Core, t: f64, tran: bool) -> f64 {
        // Both operating point and transient initialization precede a
        // vertical PWL edge at zero. Transient stages use the outgoing level.
        let waveform = || match &core.sources[index].2 {
            Source::Pwl(points) | Source::RepeatingPwl(RepeatingPwl { points, .. })
                if !tran && t == 0. => points[0].1,
            source => source.value(t),
        };
        let bias = match (self.swept, self.swept2) {
            (Some((i, v)), _) if i == index => v,
            (_, Some((i, v))) if i == index => v,
            _ if !tran && !self.waveform_bias => core.explicit_bias(index).unwrap_or_else(|| {
                // A nonzero phase can move the actual bias away from the
                // offset. Keep the declared sign when the contribution is zero.
                let value = waveform();
                if value == 0. && t == 0. {
                    core.dc_bias(index).filter(|v| *v == 0.).unwrap_or(value)
                } else {
                    value
                }
            }),
            _ => waveform(),
        };
        bias * self.alpha
    }

    fn clean(self) -> bool {
        !self.clamp_ic && !self.clamp_nodeset && self.g == 0. && self.alpha == 1.
    }
}
impl<'a> Equation<'a> {
    fn positive_transient(self) -> bool {
        matches!(self, Self::Transient(k, _) if k > 0.)
    }

    // Only nonlinear DC and transient Newton have an independent KCL
    // test. Fast transient chords also require an unlimited endpoint check.
    fn rank_policy(self, nonlinear: bool, fast: bool, iteration: Option<usize>) -> RankPolicy {
        match self {
            Self::Transient(k, _)
                if nonlinear
                    && fast
                    && k > 0.
                    && k.is_finite()
                    && matches!(iteration, Some(0..3)) =>
            {
                RankPolicy::InteriorNewton
            }
            Self::Dc(_) | Self::Transient(..) if nonlinear => RankPolicy::NonlinearNewton,
            _ => RankPolicy::Strict,
        }
    }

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
// Temporary voltage constraints for time-zero charge handlers only.
#[derive(Default)]
struct UicHolds {
    branches: Vec<(Node, Node)>,
    nodes: std::collections::BTreeSet<usize>,
    floating: Vec<Vec<usize>>,
}

#[derive(Default)]
pub(crate) struct UicSources {
    holds: UicHolds,
    // Differential rows whose individual charge may change by an impulse.
    released: Vec<bool>,
    // Ungrounded components still conserve the sum of their nodal charges.
    supernodes: Vec<Vec<usize>>,
}

struct ChargeComponent {
    rows: Vec<usize>,
    // Empty for a floating component. Otherwise only the small shunt survives.
    column_sums: BTreeMap<usize, f64>,
}

#[derive(Clone, Copy)]
struct JumpCharge<'a> {
    mode: JumpSolve,
    knees: &'a [ChargeKnee],
    charge: &'a [f64],
    sources: Option<&'a UicSources>,
}

impl<'a> JumpCharge<'a> {
    fn fixed(charge: &'a [f64]) -> Self {
        Self {
            charge,
            mode: JumpSolve::Strict,
            sources: None,
            knees: &[],
        }
    }

    fn released(self, row: usize) -> bool {
        self.sources.is_some_and(|s| s.released[row])
    }
}

#[derive(Clone, Copy)]
enum Equation<'a> {
    Dc(DcTerms),
    Transient(f64, &'a [f64]),
    Jump(JumpCharge<'a>, &'a [f64]),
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
        h: f64,
        trtol: f64,
        jump_mid: Option<&'a [f64]>,
    ) -> impl Iterator<Item = (usize, f64)> + Clone + 'a {
        self.core.diodes.iter().map(move |d| {
            let (v0, i0, g0) = d.operating_point(first);
            let (v1, i1, g1) = d.operating_point(last);
            let tol = self.current_tolerance() + rtol * i0.abs().max(i1.abs());
            let row = if d.p == GROUND { d.n } else { d.p };
            // Across an isolated comparator edge, a memoryless diode can
            // jump between two plateaus. The smooth ramp estimate then
            // never shrinks. Require a solved plateau on this junction.
            if let Some(mid) = jump_mid.filter(|_| d.charge_device.is_none()) {
                let vm = voltage(mid, d.p) - voltage(mid, d.n);
                let vtol = self.core.tolerances[2] + rtol * v0.abs().max(v1.abs());
                if (vm - v0).abs().min((vm - v1).abs()) <= vtol {
                    return (row.0, 0.);
                }
            }
            // An error in mean junction current transfers h times that
            // error in charge, including during reverse recovery.
            let tol = if d.diffusion_only && row != GROUND {
                tol.max(self.core.q.atol[row.0] / h)
            } else if d.charge_device.is_none()
                && [d.p, d.n]
                    .iter()
                    .any(|pin| self.diode_windings().contains_key(pin))
            {
                // A static diode can commutate in less than a time ulp.
                // Bound the transferred charge just as for reverse recovery.
                tol.max(DEVICE_CHARGE_FLOOR / h)
            } else {
                tol
            };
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
        cap.unwrap_or(&self.transient_charge().lin)
            .row(i)
            .iter()
            .map(|&(j, c)| {
                c.abs() * (self.storage_state_atol(j, a) + r * x[j].abs().max(y[j].abs()))
            })
            .sum()
    }
}

#[cfg(test)]
#[path = "chord_depth.rs"]
mod chord_depth;

#[cfg(test)]
mod switched_diffusion_tests {
    use super::*;
    use crate::{Config, Method, Simulator};

    #[test]
    fn resistor_biased_diode_recovers_on_switch_close() -> Result<()> {
        // V(a) 20 ps after closure, from integrating dt/dVj with
        // Q = TT * I(Vj) and the two rails reduced to a Thevenin source.
        for (rs, recovering) in [(0., -0.540213), (0.1, -0.526043)] {
            let c = crate::parse_netlist(&format!(
                ".temp 27
V1 in 0 1
V2 load 0 -1
Vc c 0 PULSE(0 1 10n 1n 1n 10n 40n)
.model sm SW(VT=0.5 VH=0.1 RON=10 ROFF=1meg)
S1 in a c 0 sm
R1 a load 100
D1 0 a dm
.model dm D(IS=1e-12 RS={rs} TT=1n CJO=0)"
            ))?;
            let a = c.node("a").unwrap();
            let bias = c.branch("v2").unwrap();
            for method in [
                Method::SpiceTrap,
                Method::Gear2,
                Method::BackwardEuler,
                Method::TrBdf2,
            ] {
                let run = |osdi_workers| -> Result<_> {
                    let config = Config {
                        method,
                        osdi_workers,
                        initial_step: 1e-13,
                        max_step: 10e-12,
                        atol: c.newton_tolerances()[2],
                        ..Default::default()
                    };
                    let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
                    let initial = sim.voltage(a);
                    let mut trace: Vec<_> = sim.x.iter().map(|v| v.to_bits()).collect();
                    let mut sample = |end, node| -> Result<f64> {
                        while sim.time < end {
                            let (step, _) = sim.step(end)?;
                            sim.recycle_step(step);
                            trace.push(sim.time.to_bits());
                            trace.extend(sim.x.iter().map(|v| v.to_bits()));
                        }
                        Ok(sim.voltage(node))
                    };
                    let v = sample(10.62e-9, a)?;
                    assert!((v - recovering).abs() < 3e-4, "{method:?} RS={rs} V(a)={v}");
                    // Once the stored charge clears, the rails drive 110 ohms.
                    assert!((sample(11e-9, bias)? - 2. / 110.).abs() < 1e-10);
                    assert!((sample(32e-9, a)? - initial).abs() < 1e-6);
                    Ok(trace)
                };
                let reference = run(1)?;
                for workers in [4, 8] {
                    assert!(run(workers)? == reference, "{method:?} RS={rs} {workers}T");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bias_charge_floor_stays_local_to_switched_diffusion() -> Result<()> {
        for (tt, cjo, vh, expected) in [
            ("1n", "0", 0.1, DEVICE_CHARGE_FLOOR),
            ("0", "0", 0.1, 0.),
            ("1n", "1p", 0.1, 0.),
            ("1n", "0", -0.1, 0.),
        ] {
            // Reverse the bias feed and put RS on the switched pin. D3
            // shares ground with R4, and D2 has its own unswitched bias.
            let c = crate::parse_netlist(&format!(
                "V1 in 0 1
V2 0 load 1
Vc c 0 0
S1 in a c 0 sm
.model sm SW(VT=0.5 VH={vh} RON=10 ROFF=1meg)
D1 a in dm
D3 a 0 dm
.model dm D(RS=0.1 TT={tt} CJO={cjo})
R1 load a 100
V3 other 0 2
R2 load other 100
R3 other in 100
R4 other 0 100
D2 x 0 dm
R5 x bias 100
V4 bias 0 1"
            ))?;
            let floor = |name| c.absolute_charge_tolerance(c.branch(name).unwrap().0);
            assert_eq!(floor("v1"), expected);
            assert_eq!(floor("v2"), expected);
            assert_eq!(floor("v3"), 0.);
            assert_eq!(floor("v4"), 0.);
            assert_eq!(floor("vc"), 0.);
        }
        Ok(())
    }

    #[test]
    fn stacked_ammeter_clamps_only_the_rail_pin() -> Result<()> {
        // Declare the ammeter first. Only the cathode touches the switch,
        // but the anode still feeds a recovery pulse through R1.
        let c = crate::parse_netlist(
            "Vs raw in 0
V1 raw 0 1
V2 0 load 1
V3 other 0 2
Vc c 0 0
S1 in 0 c 0 sm
.model sm SW(VT=0.5 VH=0.1 RON=10 ROFF=1meg)
D1 a in dm
.model dm D(TT=1n CJO=0)
R1 a load 100
R3 other in 100",
        )?;
        let floor = |name| c.absolute_charge_tolerance(c.branch(name).unwrap().0);
        assert_eq!(floor("vs"), DEVICE_CHARGE_FLOOR);
        assert_eq!(floor("v2"), DEVICE_CHARGE_FLOOR);
        assert_eq!(floor("v3"), 0.);
        Ok(())
    }
}

#[cfg(test)]
mod limited_nr_tests {
    use super::*;
    use crate::{Config, Method, MosType, Simulator};

    // The built-in diode limits the Newton step via damping. Stamp a
    // grounded Shockley junction with the same pnjlim at evaluation time
    // so the device reports the limiter explicitly, as an OSDI model does.
    struct Junction([Node; 1], std::sync::Mutex<f64>);

    impl DeviceEval for Junction {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let (isat, vt) = (1e-14, 0.026);
            let raw = p.x[0];
            let v = if p.enable_lim {
                let mut old = self.1.lock().unwrap();
                *old = pnjlim(raw, *old, vt, crate::device::junction_critical(isat, vt));
                *old
            } else {
                raw
            };
            let (_, i, g) = crate::device::diode_tangent(v, isat, vt);
            s.f[0] = i + g * (raw - v);
            s.jf[0] = g;
            crate::EvalFlags {
                limited: v != raw,
                ..Default::default()
            }
        }
    }

    #[test]
    fn dc_series_links_preserve_nonlinear_terminal_currents() -> Result<()> {
        for r in [1e-3, 0.1] {
            let run = |threads, probe: bool| -> Result<_> {
                let mut b = CircuitBuilder {
                    series_branch_mode: SeriesBranchMode::Dc,
                    ..Default::default()
                };
                if probe {
                    b.probe_stiff_links();
                }
                let [src, p, n, load] = ["src", "p", "n", "load"].map(|s| b.node(s));
                b.voltage(src, GROUND, Source::Dc(1.));
                b.spice_resistor(p, src, r);
                b.spice_resistor(src, n, r);
                b.spice_resistor(src, load, r);
                b.resistor(load, GROUND, 1e3);
                b.device(Box::new(Junction([p], Default::default())));
                b.diode(GROUND, n, 1e-14, 0.026);
                let c = b.build()?;
                let forward = c.spice_resistor_probe(p, src, r).1.unwrap();
                let reverse = c.spice_resistor_probe(src, n, r).1.unwrap();
                assert_eq!(c.spice_resistor_probe(src, load, r).1, None);
                c.set_osdi_workers(threads);
                let x = c.dc(0., &Backend::Auto)?;
                assert!((x[p.0] - 1. - r * x[forward.0]).abs() < 1e-14);
                assert!((x[reverse.0] - 1e-14).abs() < 1e-20);
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            let expected = run(1, false)?;
            assert_eq!(expected, run(4, false)?);
            assert_eq!(expected, run(1, true)?);
            assert_eq!(expected, run(4, true)?);
        }
        Ok(())
    }

    #[test]
    fn limited_nr_refactors_count_actual_updates_once() {
        let mut t = LimitedNrTelemetry::default();
        for (updates, limited, correction, expected) in [
            (0, true, true, 0),
            (2, false, false, 0),
            (1, true, false, 1),
            (1, false, true, 2),
            (2, true, true, 4),
        ] {
            t.record_stamp_refactors(updates, limited, correction);
            assert_eq!(t.limited_stamp_refactors, expected);
        }
    }

    #[test]
    fn limited_nr_switching_diode_mos_is_bit_exact() -> Result<()> {
        let h = 1e-9;
        let ax = Some(ReducedPreset::Ax);
        let mx = Some(ReducedPreset::Mx {
            reference_max_step: h,
        });
        // Accepted trajectory digests measured before adding telemetry.
        for (name, preset, method, depth, baseline) in [
            ("cx", None, Method::TrBdf2, 1, 0x896a_7a9c_340c_48ac_u64),
            ("ax", ax, Method::TrBdf2, 3, 0x3a53_4e23_e99a_52e3),
            ("mx", mx, Method::SpiceTrap, 1, 0x5ca6_4449_2fec_7dfa),
        ] {
            let mut reference = None;
            for workers in [1, 4, 8] {
                let mut b = CircuitBuilder::new();
                let input = b.node("in");
                let drive = vec![(0., 0.), (h, 0.), (2. * h, 2.), (4. * h, 2.), (5. * h, 0.)];
                b.voltage(input, GROUND, Source::Pwl(drive));
                let tap = b.node("tap");
                let out = b.node("out");
                b.resistor(input, tap, 500.);
                b.resistor(tap, out, 500.);
                b.capacitor(out, GROUND, 1e-14);
                // Eight grains of independently limited device evaluations.
                for _ in 0..1024 {
                    b.device(Box::new(Junction([out], Default::default())));
                }
                b.mos1(Mos1::new(MosType::Nmos, out, input, GROUND, GROUND));
                let mut circuit = b.build()?;
                circuit.set_reduced_preset(preset);
                let config = Config {
                    backend: Backend::Sparse,
                    method,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    reduced_newton: preset.is_some(),
                    chord_depth: depth,
                    osdi_workers: workers,
                    observe_trajectory_hash: true,
                    ..Default::default()
                };
                let mut sim = Simulator::new(circuit, config, vec![], true)?;
                assert_eq!(sim.stats.limited_nr, LimitedNrTelemetry::default());
                let mut dc = LimitedNrTelemetry::default();
                sim.circuit.collect_limited_nr(&mut dc);
                assert_eq!(dc, LimitedNrTelemetry::default());
                let before = sim.circuit.sparse_calls().1;
                sim.advance(7. * h)?;
                let t = sim.stats.limited_nr;
                let hash = sim.trajectory_digest().unwrap();
                eprintln!(
                    "{name} {workers}T limited_nr_iterations/total_nr_iterations={}/{} \
                     limited_stamp_refactors/total_refactors={}/{} limit_correction_iterations={} \
                     symbolic_r_hat={:?} waveform_hash={hash:016x}",
                    t.limited_nr_iterations,
                    t.total_nr_iterations,
                    t.limited_stamp_refactors,
                    t.total_refactors,
                    t.limit_correction_iterations,
                    t.symbolic_r_hat,
                );
                assert!((1..=t.total_nr_iterations).contains(&t.limited_nr_iterations));
                assert!(t.limit_correction_iterations <= t.total_nr_iterations);
                assert_eq!(t.total_refactors, sim.circuit.sparse_calls().1 - before);
                assert!(t.total_refactors > 0 && t.limited_stamp_refactors <= t.total_refactors);
                let ratio = t.symbolic_r_hat.unwrap();
                assert!(ratio.is_finite() && ratio > 0.);
                if cfg!(all(
                    target_os = "linux",
                    target_env = "gnu",
                    target_arch = "x86_64"
                )) {
                    assert_eq!(hash, baseline);
                }
                let observed = (t, ratio.to_bits(), hash);
                assert_eq!(observed, *reference.get_or_insert(observed));
            }
        }
        Ok(())
    }

    #[test]
    fn limited_nr_limiter_veto_across_sparse_paths() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("limiter")?;
        let out = b.node("out");
        b.add_osdi_instance("limiter", &[], &[], &[], &[out, GROUND], 27.)?;
        // Give condensation enough rows without loading the limiter.
        for _ in 0..512 {
            let p = b.private_node();
            b.resistor(p, GROUND, 1.);
            b.capacitor(p, GROUND, 1.);
        }
        let bank = b.build()?;
        let h = 2_f64.powi(-18);
        let mut guess = bank.initial();
        guess[out.0] = -0.;
        let mut history = bank.initial();
        history[out.0] = -1024. * h;
        for path in ["full", "condense1", "reduced"] {
            let mut c = bank.worker_clone()?;
            c.condense = path == "condense1";
            c.reduced_newton = path == "reduced";
            let (x, _) = c.stage(1., &guess, 1., &history, &Backend::Sparse)?;
            assert_eq!(x[out.0], -1023.5 * h);
            let mut t = LimitedNrTelemetry::default();
            c.collect_limited_nr(&mut t);
            assert_eq!(c.workspace.lock().unwrap().active_lu_shape().source, path);
            assert_eq!(t.limited_nr_iterations, 1, "{path}");
            assert_eq!(t.limited_stamp_refactors, 1, "{path}");
            assert_eq!(t.total_refactors, c.sparse_calls().1);
        }
        Ok(())
    }

    #[test]
    fn limited_nr_native_probe_veto_counts_one_refactor() -> Result<()> {
        // The native limiter declines the negative kink at -1024 * 2^-18.
        // Its full restamp has a new slope and must replace the old LU once.
        let h = 2_f64.powi(-18);
        let circuit = Circuit::test_probe_bank(None)?;
        let history = [-(circuit.core.layouts.len() as f64) * 1024. * h];
        let (x, _) = circuit.stage(1., &[-0.], 1., &history, &Backend::Sparse)?;
        assert_eq!(x[0].to_bits(), (-1023.5 * h).to_bits());
        let mut t = LimitedNrTelemetry::default();
        circuit.collect_limited_nr(&mut t);
        assert_eq!(t.limited_nr_iterations, 1);
        assert_eq!(t.limited_stamp_refactors, 1);
        assert_eq!(t.total_refactors, circuit.sparse_calls().1);
        Ok(())
    }

    #[test]
    fn limited_nr_chord_rollback_counts_all_updates() -> Result<()> {
        let mut c = Circuit::test_probe_bank(None)?;
        c.chord_depth = 3;
        let h = 2_f64.powi(-18);
        // The positive kink accepts one chord, then rejects the follow-up.
        // The cold rollback searches for pivots. Repeating the stage first
        // updates the retained slope-eight tangent back to slope one.
        let history = [c.core.layouts.len() as f64 * 1024. * h];
        let mut t = LimitedNrTelemetry::default();
        for stage in 1..=2 {
            let (x, _) = c.stage(stage as f64, &[-0.], 1., &history, &Backend::Sparse)?;
            assert_eq!(x[0], 1023.5 * h);
            let work = c.workspace.lock().unwrap().chords;
            assert_eq!((work.solves, work.rollbacks), (stage, stage));
            c.collect_limited_nr(&mut t);
            assert_eq!(t.total_refactors, c.sparse_calls().1);
        }
        assert!(t.total_refactors > 0);
        Ok(())
    }
}

#[cfg(test)]
#[path = "tral_certification_tests.rs"]
mod tral_certification_tests;

#[cfg(test)]
#[path = "decomposition_tests.rs"]
mod decomposition_tests;

#[cfg(test)]
mod reduced_stage_tests {
    use super::*;

    #[test]
    fn packed_linear_subtractions_preserve_interleaved_rows_and_zero_signs() {
        let terms = [
            (0, 0, 0),
            (1, 1, 1),
            (0, 2, 2),
            (0, 3, 3),
            (2, 1, 4),
            (0, 4, 5),
        ];
        let entries = [(0, 1e16), (1, -0.), (2, -1e16), (3, 0.3), (1, 0.), (4, 0.7)];
        let x = [1., -1., 1., 0.7, -0.3];
        let packed = LinearRows::from_terms(&terms).unwrap();
        assert_eq!(packed.rows.len(), 5);
        let mut expected = [1_f64, -0., -0., -0.];
        let mut actual = expected;
        for &(i, j, s) in &terms {
            expected[i] -= entries[s].1 * x[j];
        }
        packed.subtract(&entries, &x, &mut actual);
        assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
        #[cfg(target_pointer_width = "64")]
        assert!(LinearRows::from_terms(&[(0, 1, 1usize << 32)]).is_none());
    }

    #[test]
    fn row_flags_follow_build_and_restamp() -> Result<()> {
        let build = |r| {
            let mut b = CircuitBuilder::new();
            let pin = b.node("pin");
            b.resistor(pin, GROUND, r);
            b.inductor(pin, GROUND, 1e-6);
            b.aux_unknown();
            b
        };
        let mut circuit = build(100.).build()?;
        for r in [200., 300.] {
            let core = &circuit.core;
            for i in 0..=core.g.dim() {
                assert_eq!(
                    core.is_inductor_row(i),
                    core.inductors.iter().any(|t| t.2 .0 == i)
                );
                assert_eq!(
                    core.is_auxiliary_row(i),
                    core.auxiliary_rows.contains(&Node(i))
                );
                assert_eq!(core.is_dc_voltage_row(i), core.dc_voltage_rows.contains(&i));
            }
            Arc::make_mut(&mut circuit.core).row_flags.clear();
            circuit = build(r).restamp(circuit)?;
        }
        Ok(())
    }

    #[test]
    fn osdi_charge_residual_keeps_the_individual_plate_equations() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("time_charge")?;
        let [p, n] = ["p", "n"].map(|name| b.node(name));
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        b.capacitor(p, n, 1.);
        b.resistor(n, GROUND, 1e9);
        let c = b.build()?;
        assert!(c.traits().osdi && c.traits().nl_charge);
        assert!(!c.projects_floating_kcl());
        Ok(())
    }

    #[test]
    fn charge_free_osdi_plates_follow_the_return_screen_after_tightening() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("time_resistor")?;
        let [p, n, spare] = ["p", "n", "spare"].map(|name| b.node(name));
        b.add_osdi_instance("resistor", &[], &[], &[], &[spare, GROUND], 27.)?;
        b.set_newton_tolerances(1e-4, 1e-12, 2e-6)?;
        b.capacitor(p, n, 1.);
        for pin in [p, n] {
            b.resistor(pin, GROUND, 1e6);
            b.current(GROUND, pin, Source::Dc(1e-6));
        }
        let c = b.build()?;
        assert!(c.traits().osdi && !c.traits().nl_charge);
        assert!(!c.projects_floating_kcl());
        let run = |threads| -> Result<_> {
            let mut trial = c.worker_clone()?;
            trial.set_osdi_workers(threads);
            trial.tighten_shooting_stages();
            assert_eq!(trial.workspace.lock().unwrap().workers, threads);
            assert!(trial.projects_floating_kcl());
            // C/h is large enough to round away both 1 µS returns.
            let (x, _) = trial.stage(1e-12, &trial.initial(), 1e12, &[], &Backend::Sparse)?;
            for pin in [p, n] {
                assert!((x[pin.0] - 1.).abs() < 1e-12);
            }
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
        assert!(!c.projects_floating_kcl());
        Ok(())
    }

    #[test]
    fn closed_contact_keeps_the_tied_diode_current_in_source_kcl() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [g, s, a, o] = ["g", "s", "a", "o"].map(|name| b.node(name));
        let vs = b.voltage(s, g, Source::Pwl(vec![(0., 0.), (1e-6, 0.6)]));
        b.resistor(g, GROUND, 1e6);
        b.resistor(o, g, 100.);
        b.capacitor(o, g, 1e-9);
        let cap = DiodeCapacitance::new(1e-10, 1., 0.5, 0.5, 5e-9)?;
        b.diode_with_capacitance(a, o, 1e-12, 0.026, cap);
        let mut c = b.build()?;
        let initial = c.close_contact_at_jump(0., s, a, &c.initial(), &Backend::Auto)?;
        assert!(c.projects_floating_kcl());
        // A single backward Euler step from zero junction charge.
        let (x, _) = c.stage(1e-6, &initial, 1e6, &[], &Backend::Auto)?;
        let diode = c.diode_bias(0, &x).unwrap().0 + 1e6 * c.charges(&x)?[s.0];
        assert!(diode > 1e-4);
        assert!((x[vs.0] + diode).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn floating_load_keeps_both_switched_diffusion_rows() -> Result<()> {
        let c = crate::parse_netlist(
            "Vin in 0 5
S1 in sw in 0 sm
.model sm SW(VT=0.5 VH=0.1 RON=0.1 ROFF=1meg)
D1 0 sw dm
.model dm D(IS=1e-12 RS=20m TT=5n)
L1 sw out 10u
C1 out e 10u
Resr e 0 10m
RL out 0 5",
        )?;
        let d = &c.core.diodes[0];
        let (p, n) = (d.p.0, d.n.0);
        let mut x = c.initial();
        x[n] = -0.55;
        let mut w = c.workspace.lock().unwrap();
        w.stamp(&c, 0., &x, Equation::Transient(0., &[]));
        let g = -w.matrix.get(p, n);
        assert!(g > 1e-3);
        // Q = TT * I, so a backward Euler step of length TT doubles
        // both off-diagonal conductances. Only the load KCL is summed.
        w.stamp(&c, 0., &x, Equation::Transient(1. / 5e-9, &[]));
        let a = &w.floating.as_ref().unwrap().matrix;
        for (i, j) in [(p, n), (n, p)] {
            assert!((a.get(i, j) + 2. * g).abs() < 1e-12 * g);
        }
        Ok(())
    }

    #[test]
    fn differentiated_cut_refreshes_the_external_diode_conductance() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, g] = ["p", "g"].map(|name| b.node(name));
        b.capacitor(p, g, 1e-12);
        b.inductor(g, GROUND, 3e-9);
        b.diode_model(
            g,
            p,
            DiodeModel {
                rs: 1.,
                ..Default::default()
            },
        )?;
        b.diode(p, GROUND, 1e-12, 0.026);
        let c = b.build()?;
        let mut x = c.initial();
        let mut w = c.workspace.lock().unwrap();
        assert!(w.projection.clamped_winding);
        // Only the second diode crosses the cut. Its changing tangent
        // must survive the cancellation of the internal clamp.
        for bias in [0.4, 0.55] {
            x[p.0] = bias;
            w.stamp(&c, 0., &x, Equation::Differentiated(&[]));
            let expected = c.diode_bias(1, &x).unwrap().1;
            let actual = w.projection.matrix.get(p.0, p.0);
            assert!((actual - expected).abs() < 1e-12 * expected);
        }
        Ok(())
    }

    #[test]
    fn floating_plates_with_zero_history_preserve_strong_and_weak_returns() -> Result<()> {
        for (r, projected) in [(1., false), (1e9, true)] {
            let mut b = CircuitBuilder::new();
            let [p, n, d] = ["p", "n", "d"].map(|name| b.node(name));
            b.diode(d, GROUND, 1e-14, 0.026);
            b.capacitor(p, n, 1.);
            for pin in [p, n] {
                b.resistor(pin, GROUND, r);
                b.current(GROUND, pin, Source::Dc(1. / r));
            }
            let c = b.build()?;
            assert_eq!(c.projects_floating_kcl(), projected);
            let run = |threads| -> Result<_> {
                let c = c.worker_clone()?;
                c.set_osdi_workers(threads);
                let (x, _) = c.stage(1., &c.initial(), 1., &[], &Backend::Sparse)?;
                for pin in [p, n] {
                    assert!((x[pin.0] - 1.).abs() < 1e-12);
                }
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(4)?);
        }
        Ok(())
    }

    #[test]
    fn packed_boundary_uses_separate_delta_including_partial_tiles() {
        let x = [1., -1., 0., -0., 2., 3., 9.];
        let delta = [1e-20, -1e-20, 0., -0., -0.5, 0.1, 0.2];
        let floors = [1e-6; 7];
        for nonlinear in [false, true] {
            let mut in_place = delta;
            let expected = private_correction(&x, &mut in_place, &floors, nonlinear, 1e-4);
            let mut boundary = [f64::NAN; 7];
            let actual =
                packed_correction(&x, &mut boundary, Some(&delta), &floors, nonlinear, 1e-4);
            assert_eq!(expected, actual);
            assert_eq!(in_place.map(f64::to_bits), boundary.map(f64::to_bits));
        }
    }

    #[test]
    fn only_smooth_line_arrivals_share_an_adaptive_source_stop() -> Result<()> {
        let arrival = 1.25_f64;
        for edge in [arrival.next_down().next_down(), arrival.next_up().next_up()] {
            let mut c = crate::parse_netlist(&format!(
                "V1 a 0 PWL(0 0 {edge} 1)\nT1 a 0 b 0 z0=50 td=1\nR1 b 0 50"
            ))?;
            let a = c.node("a").unwrap().0;
            let mut x = c.initial();
            c.initialize_lines(true, &x);
            x[a] = 1.;
            c.accept_lines(0.25, &x, None, true);
            let near = |c: &Circuit| {
                if edge < arrival {
                    assert_eq!(c.next_transient_break(edge, 2., 0.), Some(arrival));
                    c.next_transient_break(edge, 2., 1e-14).is_none()
                } else {
                    c.coincident_line_end(arrival, 2., edge) == Some(edge)
                }
            };
            assert!(near(&c));
            // A second value at the launch time introduces a real jump.
            x[a] = 2.;
            c.accept_lines(0.25, &x, None, false);
            assert!(!near(&c));
        }
        Ok(())
    }

    #[test]
    fn linear_charge_lte_distinguishes_a_floating_meter_from_a_series_drive() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let supply = b.node("supply");
        let plate = b.node("plate");
        let sense = b.node("sense");
        let load = b.node("load");
        let source = b.voltage(supply, GROUND, Source::Pwl(vec![(0., 0.), (1e-6, 1.)]));
        let series = b.voltage(supply, plate, Source::Dc(0.));
        b.capacitor(plate, GROUND, 1e-9);
        b.resistor(plate, sense, 10.);
        let floating = b.voltage(sense, load, Source::Dc(0.));
        b.capacitor(load, GROUND, 1e-10);
        let circuit = b.build()?;
        assert!(circuit.drives_differentiated_charge(source.0));
        assert!(circuit.drives_differentiated_charge(series.0));
        assert!(!circuit.drives_differentiated_charge(floating.0));
        Ok(())
    }

    #[test]
    fn schur_margin_bounds_source_currents_and_live_perturbations() -> Result<()> {
        let mut h = Matrix::new(4);
        // The voltage constraint fixes x0. The remaining two equations
        // are dominant only after removing their coupling to that rail.
        for (i, j, v) in [
            (0, 1, 1.),
            (1, 0, 1.),
            (0, 2, 1.),
            (2, 0, -4.),
            (2, 2, 2.),
            (2, 3, -1.),
            (3, 2, -1.),
            (3, 3, 2.),
        ] {
            h.add(i, j, v);
        }
        h.freeze();
        let plan = crate::linear::ReducedPlan::analyze(&h)?;
        let mut margin = SchurMargin::bind(&h, &plan).unwrap();
        let map = plan.slots().1;
        let mut a = vec![0.; h.nnz()];
        for (v, &slot) in h.value_bits().zip(map) {
            a[slot] = f64::from_bits(v);
        }
        let limit = crate::linear::schur_warning_threshold(4);
        let mut scales = [2., 1., 7., 3.];
        margin.norms.copy_from_slice(&scales);
        assert!(margin.resolved(&a, &scales, limit));
        scales[2] += 1. / limit;
        assert!(!margin.resolved(&a, &scales, limit));
        scales[2] = 7.;
        a[map[h.slot(0, 1)]] = 1e-10;
        margin.norms[0] = 1. + 1e-10;
        assert!(!margin.resolved(&a, &scales, limit));
        a[map[h.slot(0, 1)]] = 1.;
        margin.norms[0] = 2.;
        a[map[h.slot(3, 3)]] = 1.;
        margin.norms[3] = 2.;
        assert!(!margin.resolved(&a, &scales, limit));
        Ok(())
    }

    // Re-evaluate the unlimited full equations independently of the reduced
    // stamp, including the actual history subtraction at the returned bias.
    fn check_kcl(c: &Circuit, t: f64, x: &[f64], k: f64, history: &[f64]) -> Result<()> {
        let [reltol, abstol, _] = c.core.tolerances;
        let mut flow = FlowScratch::default();
        c.terminal_balance_into(t, x, DcTerms::CLEAN, true, &mut flow)?;
        for (i, q) in c.charges_at(t, x)?.into_iter().enumerate() {
            let dynamic = k * q - history[i];
            let residual = flow.r[i] + dynamic;
            let tol = abstol + reltol * (flow.scale[i] + dynamic.abs());
            assert!(
                residual.abs() <= tol,
                "row {i} at {t}: {residual:e} > {tol:e}"
            );
        }
        Ok(())
    }

    #[test]
    fn current_chords_save_refactors_on_mos_and_diode_ramps() -> Result<()> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-8, 1e-12, 5e-6)?;
        let [d, m, load] = ["d", "m", "load"].map(|name| b.node(name));
        b.diode(d, GROUND, 1e-14, 0.026);
        b.mos1(Mos1::new(crate::MosType::Nmos, m, m, GROUND, GROUND));
        b.resistor(m, load, 1000.);
        b.capacitor(load, GROUND, 1e-12);
        let h = 1e-7;
        for pin in [d, m] {
            b.resistor(pin, GROUND, 1000.);
            b.current(
                GROUND,
                pin,
                Source::Pwl(vec![(0., 525e-6), (24. * h, 525e-6 + 48e-9)]),
            );
        }
        let circuit = b.build()?;
        let run = |workers, depth| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.set_reduced_preset(Some(ReducedPreset::Ax));
            c.reduced_newton = true;
            c.chord_depth = depth;
            let mut x = c.dc_op(0., &[0.52; 3], &Backend::Sparse)?;
            let before = c.sparse_calls();
            let mut wave = Vec::new();
            let mut gained = [false; 2];
            for step in 1..=24 {
                let t = f64::from(step) * h;
                let mut history = c.charges_at(t - h, &x)?;
                for q in &mut history {
                    *q *= h.recip();
                }
                let (y, report) = c.reduced_stage(t, &x, h.recip(), &history)?.unwrap();
                assert!(report.balance.is_some());
                check_kcl(&c, t, &y, h.recip(), &history)?;
                if report.metrics.reused_factor {
                    let w = c.workspace.lock().unwrap();
                    let plan = w.reduced.as_ref().unwrap();
                    // Witness a successful chord on each device that the
                    // previous per-entry voltage cutoff would have declined.
                    for (i, slot) in plan.device_slots.iter().enumerate() {
                        let a = plan.values[slot.csc];
                        let defect = (a - plan.factored[slot.csc]) * plan.delta[i];
                        gained[i] |= defect.abs() > 1e-12 * a.abs();
                    }
                }
                wave.extend_from_slice(&y);
                x = y;
            }
            let timing = c.newton_timing();
            let calls = c.sparse_calls();
            assert_eq!(timing.condense_fallbacks, 0);
            assert_eq!(gained, [depth != 0; 2]);
            Ok((wave, timing.chord_solves, calls.1 - before.1))
        };
        let (fresh, no_chords, refactors) = run(1, 0)?;
        let mut reference = None;
        for workers in [1, 4, 8, 20] {
            let (wave, chords, updates) = run(workers, 3)?;
            assert!(chords > no_chords && updates < refactors);
            let error = wave
                .iter()
                .zip(&fresh)
                .map(|(a, b)| (a - b).abs())
                .fold(0., f64::max);
            assert!(error < 1e-5);
            eprintln!(
                "{workers}T {chords} chords, {updates} vs {refactors} refactors, max error {error:e} V"
            );
            let result = (
                wave.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                chords,
                updates,
            );
            assert_eq!(&result, reference.get_or_insert_with(|| result.clone()));
        }
        Ok(())
    }

    #[test]
    fn current_chord_budget_is_shared_across_columns() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, n, mid] = ["p", "n", "mid"].map(|name| b.node(name));
        b.diode(p, n, 1e-14, 0.026);
        b.resistor(n, GROUND, 1000.);
        b.resistor(mid, GROUND, 1.);
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let mut plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
        let tol = [1e-4, 1e-12, 1e-6];
        let slot = |j| plan.device_slots[plan.devices.slot(0, j)].csc;
        // Opposite signs could cancel. Neither entry alone uses up the
        // absolute budget. Include a derivative that dropped to zero.
        plan.factored[slot(0)] = 6e-8;
        plan.values[slot(1)] = 6e-8;
        plan.delta[0] = 1e-6;
        assert!(plan.chord_accurate(1., tol));
        plan.delta[1] = 1e-6;
        assert!(!plan.chord_accurate(1., tol));
        plan.rhs[0] = 5e-9;
        assert!(plan.chord_accurate(1., tol));
        plan.rhs[0] = 1e6;
        plan.delta[0] = 3e-6;
        assert!(!plan.chord_accurate(1., tol));
        plan.delta[0] = f64::NAN;
        assert!(!plan.chord_accurate(1., tol));
        Ok(())
    }

    #[test]
    fn builtin_balance_catches_each_bad_row_and_the_tail() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let atol = 1e-12;
        b.set_newton_tolerances(1e-6, atol, 1e-6)?;
        for i in 0..11 {
            let p = b.node(&format!("p{i}"));
            b.resistor(p, GROUND, 1000.);
            if i == 0 {
                b.diode(p, GROUND, 1e-14, 0.026);
            }
        }
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        let plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
        let y = c.initial();
        let mut history = vec![0.; y.len()];
        for i in 0..y.len() {
            for h in [atol, 2. * atol, f64::NAN, f64::INFINITY] {
                history[i] = h;
                let (balance, _) = c.reduced_balance(
                    &mut w,
                    0.,
                    ReducedEndpoint::Sample(&y),
                    &history,
                    &plan,
                    1.,
                )?;
                assert_eq!(balance.is_some(), h == atol, "row {i}, history {h}");
            }
            history[i] = 0.;
        }
        Ok(())
    }

    #[test]
    fn issue_1354_resistive_rail_cancellation() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let dd = b.node("dd");
        for _ in 0..100 {
            let pad = b.private_node();
            b.resistor(dd, pad, 0.1);
            b.resistor(pad, GROUND, 1.8e12);
        }
        let supply = b.voltage(dd, GROUND, Source::Dc(1.8));
        let c = b.build()?;
        assert!(!c.differential(dd.0));
        let (y, _) = c.stage(1e-13, &c.initial(), 1e13, &[], &Backend::Sparse)?;
        assert!((y[dd.0] - 1.8).abs() < 1e-12);

        // The rounded pad voltages and their branch currents balance, but
        // the assembled row subtracts 100 nearly equal terms from 1800 A.
        let pad_voltage = 1.8 - 1e-13;
        let mut x = vec![pad_voltage; y.len()];
        x[dd.0] = 1.8;
        x[supply.0] = -1000. * (1.8 - pad_voltage);
        let residual = c
            .core
            .g
            .row(dd.0)
            .iter()
            .map(|&(j, g)| g * x[j])
            .sum::<f64>();
        let [rtol, atol, _] = c.newton_tolerances();
        let tolerance = atol + rtol * 2. * x[supply.0].abs();
        assert!(residual.abs() > tolerance);
        assert!(c.dc_residual(0., &x)?[dd.0].abs() < atol);
        let w = c.workspace.lock().unwrap();
        let floor = c.balance_roundoff(&w, dd.0, &x, None).unwrap();
        assert_eq!(
            c.voltage_source_roundoff(&w, supply.0, &x, false),
            Some(floor)
        );
        assert!(residual.abs() <= tolerance + floor);
        assert!(floor <= 8. * f64::EPSILON * 1800.);
        Ok(())
    }

    #[test]
    fn shooting_allows_explicit_wire_roundoff_only_in_the_kvl_row() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let [rail, pad] = ["rail", "pad"].map(|s| b.node(s));
        b.voltage(rail, GROUND, Source::Dc(1.8));
        b.spice_resistor(rail, pad, 1e-6);
        b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 25.)?;
        let mut c = b.build()?;
        let branch = c.spice_resistor_probe(rail, pad, 1e-6).1.unwrap();
        let mut y = c.initial();
        y[rail.0] = 1.8;
        y[pad.0] = 1.8;
        assert_eq!(c.rail_roundoff(branch.0, &y), None);
        c.tighten_shooting_stages();
        assert_eq!(c.rail_roundoff(rail.0, &y), None);
        assert_eq!(c.rail_roundoff(pad.0, &y), None);
        assert_eq!(c.rail_roundoff(branch.0, &y), Some(8. * f64::EPSILON * 1.8));
        Ok(())
    }

    #[test]
    fn issue_1354_metered_supply_with_osdi_leakage() -> Result<()> {
        // A 1 nV drop across each 1 kOhm mock draws about 1 pA per tap.
        // A zero-volt ammeter in the return preserves the ideal 1.8 V rail.
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let [dd, meter, bias] = ["dd", "meter", "bias"].map(|s| b.node(s));
        b.voltage(meter, GROUND, Source::Dc(0.));
        let supply = b.voltage(dd, meter, Source::Dc(1.8));
        b.voltage(bias, GROUND, Source::Dc(1.8 - 1e-9));
        for _ in 0..100 {
            let pad = b.private_node();
            b.resistor(dd, pad, 0.1);
            b.add_osdi_instance("resistor", &[], &[], &[], &[pad, bias], 25.)?;
        }
        let c = b.build()?;
        let mut reference = None;
        for osdi_workers in [1, 4, 8] {
            let config = crate::Config {
                osdi_workers,
                initial_step: 1e-13,
                max_step: 1e-11,
                ..Default::default()
            };
            let mut sim = crate::Simulator::new(c.worker_clone()?, config, vec![], true)?;
            sim.step(3e-10)?;
            assert!((sim.x[supply.0] + 1e-10).abs() < 1e-12);
            let bits = sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    #[test]
    fn issue_1354_rail_retry_preserves_shunt_charge() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let [dd, pad] = ["dd", "pad"].map(|s| b.node(s));
        let supply = b.voltage(dd, GROUND, Source::Dc(1.8));
        b.resistor(dd, pad, 1e-3);
        b.capacitor(dd, GROUND, 1e-15);
        b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 25.)?;
        let mut c = b.build()?;
        let x = c.dc(0., &Backend::Auto)?;
        assert!(c.retry_rail_rows(Some(&x)));

        // A 0.1 V change in 1 ps draws 100 uA in addition to the DC load.
        let mut history = vec![0.; x.len()];
        history[dd.0] = 1e12 * 1e-15 * 1.7;
        let (y, _) = c.stage(1e-12, &x, 1e12, &history, &Backend::Sparse)?;
        let change = y[supply.0] - x[supply.0];
        assert!((change + 100e-6).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn issue_1354_uncancelled_rail_rejects_bad_kcl() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        // Resolve a few pA even with a 1.8 kA load.
        b.set_newton_tolerances(1e-16, 1e-12, 1e-6)?;
        let [dd, pad, sense] = ["dd", "pad", "sense"].map(|s| b.node(s));
        let supply = b.voltage(dd, GROUND, Source::Dc(1.8));
        let sink = b.voltage(pad, GROUND, Source::Dc(0.));
        b.resistor(dd, pad, 1e-3);
        b.add_osdi_instance("resistor", &[], &[], &[], &[sense, GROUND], 25.)?;
        let c = b.build()?;
        let mut y = c.initial();
        y[dd.0] = 1.8;
        y[supply.0] = -1800.;
        y[sink.0] = 1800.;
        let mut w = c.workspace.lock().unwrap();
        w.native
            .as_mut()
            .unwrap()
            .eval(0., &y, EvalMode::SAMPLE, c.core.gmin, false)?;
        assert!(c.voltage_source_roundoff(&w, supply.0, &y, false).is_none());
        for error in [0., 3e-12] {
            y[supply.0] = -1800. + error;
            let balanced = c.native_balanced(
                0.,
                &y,
                Equation::Transient(1., &[]),
                &mut w,
                &mut None,
                JumpSolve::Strict,
            )?;
            assert_eq!(balanced, error == 0.);
        }
        Ok(())
    }

    #[test]
    fn issue_1354_builtin_inverters_with_resistive_feeds() -> Result<()> {
        use crate::{parse_netlist, Config, Method, Simulator};
        use std::fmt::Write;

        for (nmos, pmos, tf) in [
            ("level=1 vto=.5 kp=120u", "level=1 vto=-.5 kp=60u", 85e-12),
            (
                "level=54 vth0=.5 k1=.53 k2=-.0186",
                "level=54 vth0=-.5 k1=.53 k2=-.0186",
                96e-12,
            ),
        ] {
            let mut deck = format!(
                ".model mn nmos {nmos}\n.model mp pmos {pmos}\n\
                 Vdd dd 0 1.8\nVin in 0 PWL(0 0 50p 0 90p 1.8)\n"
            );
            for k in 1..=100 {
                writeln!(
                    deck,
                    "R{k} dd d{k} 0.1\n\
                    Mp{k} o{k} in d{k} d{k} mp l=160n w=1.1u\n\
                    Mn{k} o{k} in 0 0 mn l=160n w=1.1u\nC{k} o{k} 0 4f"
                )
                .unwrap();
            }
            let c = parse_netlist(&deck)?;
            assert!(!c.traits().osdi && !c.differential(c.node("dd").unwrap().0));
            let out = c.node("o1").unwrap();
            for method in [Method::SpiceTrap, Method::BackwardEuler] {
                let config = Config {
                    method,
                    initial_step: 1e-13,
                    max_step: 1e-11,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                let mut falling = None;
                while sim.time < 3e-10 {
                    let (step, _) = sim.step(3e-10)?;
                    let (a, b) = (step.first[out.0], step.last[out.0]);
                    if a > 0.9 && b <= 0.9 {
                        falling = Some(step.start + (step.end - step.start) * (a - 0.9) / (a - b));
                    }
                }
                assert!((falling.unwrap() - tf).abs() < 1e-12, "{nmos} {method:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn rail_retry_includes_quiet_supplies_and_rejects_nan() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-6, 1e-12, 1e-6)?;
        let [on, late, cap, pad, load] = ["on", "late", "cap", "pad", "load"].map(|s| b.node(s));
        b.voltage(on, GROUND, Source::Dc(1.));
        b.voltage(late, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
        b.voltage(cap, GROUND, Source::Dc(0.));
        b.capacitor(cap, GROUND, 1e-9);
        b.resistor(on, pad, 1e-3);
        b.resistor(late, load, 1e-3);
        b.resistor(cap, load, 1e-3);
        b.add_osdi_instance("quadratic", &[], &[], &[], &[load, GROUND], 27.)?;
        let mut c = b.build()?;
        let mut y = c.initial();
        assert!(!c.retry_rail_rows(Some(&y)));
        y[on.0] = 1.;
        y[pad.0] = 1.;
        assert!(c.retry_rail_rows(Some(&y)));
        assert_eq!(c.rail_rows.as_deref().unwrap(), [on.0, late.0]);

        // ABSTOL plus the 1 V, 1 kS feed's rounding floor is 2.78 pA.
        for workers in [1, 4] {
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let plan = ReducedNewton::build(&c, workers, &w.matrix).unwrap();
            w.native
                .as_mut()
                .unwrap()
                .eval(0., &y, EvalMode::SAMPLE, c.core.gmin, false)?;
            let mut history = vec![0.; y.len()];
            for h in [2e-12, 4e-12, f64::NAN] {
                history[on.0] = h;
                let point = ReducedEndpoint::Sample(&y);
                let (balance, _) = c.reduced_balance(&mut w, 0., point, &history, &plan, 1.)?;
                assert_eq!(balance.is_some(), h == 2e-12, "rail history {h}");
            }
        }
        Ok(())
    }

    #[test]
    fn dense_boundary_charge_skips_empty_private_rows_bit_exactly() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let pins: Vec<_> = (0..9).map(|i| b.node(&format!("p{i}"))).collect();
        for (i, &pin) in pins.iter().enumerate() {
            for &other in &pins[..i] {
                b.capacitor(pin, other, 0.125);
            }
            for _ in 0..5 {
                b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
            }
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
        let n = plan.index.len();
        assert!(c.core.q.lin.nnz() > n / 2);
        assert_eq!(plan.sparse_charge_rows.as_ref().unwrap().len(), pins.len());
        let x: Vec<_> = (0..n).map(|i| i as f64 / 11.).collect();
        let mut q = vec![f64::NAN; n];
        let mut expected = vec![0.; n];
        c.core.q.fill_linear(&x, 1, &mut expected)?;
        plan.linear_charge_into(&c.core.q, &x, &mut q, 1)?;
        assert!(crate::sparse_lu::same_stamp(&expected, &q));
        Ok(())
    }

    #[test]
    fn packed_private_stages_match_full_scatter_at_every_worker_count() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let [p, mid, n] = ["p", "mid", "n"].map(|name| b.node(name));
        b.resistor(p, mid, 100.);
        b.resistor(mid, n, 100.);
        // The uneven partition exercises parallel back substitution, and
        // the passive node separates the two full-coordinate boundary rows.
        for i in 0..513 {
            let pin = if i % 2 == 0 { p } else { n };
            b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let circuit = b.build()?;
        let run = |workers, packed| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.set_reduced_preset(Some(ReducedPreset::Ax));
            c.reduced_newton = true;
            c.chord_depth = 3;
            {
                let mut w = c.workspace.lock().unwrap();
                assert!(w.prepare_reduced(&c));
                let plan = w.reduced.as_mut().unwrap();
                assert!(plan.packed_only && plan.boundary_span.is_none());
                assert!(plan.x.is_empty());
                assert_eq!(!plan.expansion.is_empty(), workers > 1);
                plan.packed_only = packed;
                if !packed {
                    plan.x.resize(plan.index.len(), 0.);
                }
            }
            let mut bits = Vec::new();
            let mut x = c.initial();
            let mut history = vec![0.; x.len()];
            for step in 0..4 {
                history[p.0] = 1e-3 + f64::from(step) * 1e-8;
                let (y, report) = c.reduced_stage(f64::from(step), &x, 1., &history)?.unwrap();
                let balance = report.balance.unwrap();
                bits.extend(y.iter().chain(&balance.flow).map(|v| v.to_bits()));
                x = y;
            }
            let timing = c.newton_timing();
            assert!(timing.chord_solves > 0);
            assert_eq!(timing.condense_fallbacks, 0);
            Ok((bits, timing.chord_solves, c.sparse_calls()))
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 8, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn stiff_diode_chord_must_pass_unlimited_kcl() -> Result<()> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-10, 1e-12, 1e-4)?;
        let [d, mid] = ["d", "mid"].map(|name| b.node(name));
        b.diode(d, GROUND, 1e-12, 0.026);
        b.resistor(d, mid, 100.);
        b.resistor(mid, GROUND, 100.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        let x = [0.65, 0.325];
        let (.., current, g) = c.core.diodes[0].operating_point(&x);
        let mut rhs = [current + x[0] / 200., 0.];
        c.reduced_stage(0., &x, 1., &rhs)?.unwrap();
        // A 50 uV step on the unchanged tangent passes the voltage test
        // but the diode curvature leaves a residual far above tolerance.
        rhs[0] += (g + 0.005) * 50e-6;
        let (y, report) = c.reduced_stage(1., &x, 1., &rhs)?.unwrap();
        assert!(c.newton_timing().chord_solves > 0);
        assert!(report.iterations > 1 && report.balance.is_some());
        check_kcl(&c, 1., &y, 1., &rhs)
    }

    #[test]
    fn weak_comparator_and_singular_latch_recheck_the_live_tangent() -> Result<()> {
        // Cross-coupled saturated gates. At 0.5 V their transconductance
        // exactly cancels the differential load, leaving a singular fold.
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-10, 1e-14, 1e-4)?;
        let [p, n, mid] = ["p", "n", "mid"].map(|name| b.node(name));
        b.resistor(mid, GROUND, 1.);
        for (drain, gate) in [(p, n), (n, p)] {
            let mut mos = Mos1::level1(crate::MosType::Nmos, [drain, gate, GROUND, GROUND]);
            mos.vth = 0.25;
            mos.kp = 1. / 256.;
            mos.isat = 0.;
            mos.gmin = 0.;
            b.mos1(mos);
            b.resistor(drain, GROUND, 1024.);
        }
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        let guess = [0.4999, 0.4999, 0.];
        let mut drive = c.flow(0., &guess)?;
        c.reduced_stage(0., &guess, 1., &drive)?.unwrap();
        drive[0] += 1e-11;
        drive[1] -= 1e-11;
        let (x, report) = c.reduced_stage(1., &guess, 1., &drive)?.unwrap();
        assert!(x[0] > x[1] && report.balance.is_some());
        check_kcl(&c, 1., &x, 1., &drive)?;
        // Re-establish carry after the weak differential transition.
        let drive = c.flow(1.5, &guess)?;
        c.reduced_stage(1.5, &guess, 1., &drive)?.unwrap();
        let chords = c.newton_timing().chord_solves;
        // A zero delta passes every current screen. The old, nonsingular
        // factor must still fail to certify the changed live Jacobian.
        let fold = [0.5, 0.5, 0.];
        let drive = c.flow(2., &fold)?;
        assert!(c.reduced_stage(2., &fold, 1., &drive)?.is_none());
        assert!(c.newton_timing().chord_solves > chords);
        Ok(())
    }

    #[test]
    fn ax_extra_chord_needs_strong_contraction_and_stops_at_four() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-9, 1e-12, 1e-12)?;
        let [pin, passive] = ["pin", "passive"].map(|name| b.node(name));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
        b.resistor(passive, GROUND, 1.);
        let circuit = b.build()?;
        // k Q = 64 v². At the smaller drive the residual ratios stay
        // below 0.063. Doubling it pushes the second ratio above 0.10.
        let run = |preset, depth, drive| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_reduced_preset(preset);
            c.reduced_newton = true;
            c.chord_depth = depth;
            let (x, report) = c
                .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[drive, 0.])?
                .unwrap();
            assert!(report.balance.is_some());
            assert!(((1. + 2f64.powi(-26) + 64. * x[0]) * x[0] - drive).abs() < 1e-12);
            assert_eq!(c.newton_timing().condense_fallbacks, 0);
            let deepest = c.workspace.lock().unwrap().chords.deepest;
            Ok((deepest, c.newton_timing().osdi_newton_evals))
        };
        let ax = Some(ReducedPreset::Ax);
        for depth in 1..=4 {
            let expected = match depth {
                2 | 3 => depth + 1,
                _ => depth,
            };
            assert_eq!(run(ax, depth, 1. / 2048.)?.0, expected);
        }
        assert_eq!(run(None, 3, 1. / 2048.)?.0, 3);
        assert_eq!(run(ax, 3, 1. / 1024.)?.0, 3);
        // A terminal fourth probe can avoid the second live Jacobian.
        let drive = 1. / 16384.;
        assert!(run(ax, 3, drive)?.1 < run(None, 3, drive)?.1);
        Ok(())
    }

    #[test]
    fn short_flow_rows_keep_card_order_at_tile_boundaries() {
        let n = 4 * crate::linear::CHUNK_ROWS + 3;
        let x: Vec<_> = (0..n).map(|i| [-0., 1., -1., 0.125][i % 4]).collect();
        let mut branches = Vec::new();
        for i in 0..n {
            for &g in &[1e25, -1e25, 1., 0.25][..i % 5] {
                branches.push((Node(i), GROUND, Node(1), Node(2), g));
            }
        }
        branches.push((Node(511), Node(512), Node(0), GROUND, -1.));
        branches.push((Node(514), Node(514), Node(1), GROUND, 0.25));
        let mut flow = vec![0.; n];
        let mut scale = vec![0.; n];
        for &(p, neg, a, b, g) in &branches {
            let v = g * (voltage(&x, a) - voltage(&x, b));
            inject(&mut flow, p, v);
            inject(&mut flow, neg, -v);
            inject(&mut scale, p, v.abs());
            inject(&mut scale, neg, v.abs());
        }
        let rows = FlowRows::bind(n, &branches);
        for workers in [1, 4, 8, 20] {
            let mut r = vec![f64::NAN; n];
            let mut s = r.clone();
            flow_chunks(
                &mut r,
                &mut s,
                &mut InjectionTails::default(),
                workers,
                crate::linear::CHUNK_ROWS / 4,
                (&mut [], &mut []),
                |start, r, s, _, _, _| rows.initialize(start, &x, r, s),
            );
            assert!(crate::sparse_lu::same_stamp(&flow, &r));
            assert!(crate::sparse_lu::same_stamp(&scale, &s));
        }
    }

    #[test]
    fn parallel_boundary_rhs_preserves_csr_order_and_signed_zeros() -> Result<()> {
        let n = 2 * crate::linear::CHUNK_ROWS + 3;
        let mut h = Matrix::new(n);
        let mut xb = vec![1.; n];
        xb[0] = -0.;
        for i in 0..n {
            let values = [1., 1e25, -1e25, 1., 2.];
            if i % 7 == 6 {
                h.replace_row(i, vec![(0, 0.)]);
            } else {
                h.replace_row(i, (0..i % 7).map(|j| (j, values[j])).collect());
            }
        }
        h.freeze();
        let mut seed = StageSeed {
            k_bits: None,
            values: vec![0.; h.nnz()],
            rank_prefix: Vec::new(),
            zero_rows: (0..n).map(|i| h.row(i).iter().all(|p| p.1 == 0.)).collect(),
            h,
            diag: Vec::new(),
            pairs: Vec::new(),
        };
        let base: Vec<_> = (0..n).map(|i| [-0., 0., 0.125][i % 3]).collect();
        let mut rhs = vec![0.; n];
        for lump in [false, true] {
            if lump {
                seed.diag.resize(n, 0.25);
            }
            let mut reference: Vec<_> = seed
                .h
                .product_rows(&xb)
                .zip(&base)
                .map(|(p, b)| b - p)
                .collect();
            for ((b, c), x) in reference.iter_mut().zip(&seed.diag).zip(&xb) {
                *b += c * x;
            }
            for workers in [1, 4, 8, 20] {
                rhs.fill(f64::NAN);
                seed.boundary_rhs(&base, &xb, &mut rhs, workers)?;
                assert!(crate::sparse_lu::same_stamp(&rhs, &reference));
            }
        }
        Ok(())
    }

    #[test]
    fn empty_charge_suffix_preserves_both_zero_identities() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let pins: Vec<_> = (0..8).map(|i| b.node(&format!("p{i}"))).collect();
        for &p in &pins {
            b.resistor(p, GROUND, 7.);
        }
        b.capacitor(pins[1], GROUND, 0.125);
        let mut charge = b.build()?.core.q.clone();
        charge.floating_plate[3] = true;
        let prefix = charge.linear_prefix();
        assert_eq!(prefix, 4);
        let x = [0.25; 8];
        for start in 0..=x.len() {
            let mut out = vec![f64::NAN; x.len() - start];
            charge.linear_chunk(start, prefix, &x, &mut out);
            for (j, v) in out.iter().enumerate() {
                assert_eq!(v.to_bits(), charge.linear_row(start + j, &x).to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn parallel_balance_preserves_cross_chunk_currents_and_charge() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let n = 8 * crate::linear::CHUNK_ROWS + 3;
        let pins: Vec<_> = (0..n).map(|i| b.node(&format!("p{i}"))).collect();
        for &p in &pins {
            b.resistor(p, GROUND, 7.);
        }
        for pair in pins.windows(2) {
            b.resistor(pair[0], pair[1], 3.);
            b.capacitor(pair[0], pair[1], 0.125);
        }
        for value in [1e20, 1., -1e20, 0.25] {
            b.current(pins[n - 1], pins[0], Source::Dc(value));
        }
        b.current(GROUND, pins[0], Source::Dc(0.5));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pins[0], GROUND], 27.)?;
        let c = b.build()?;
        let x: Vec<_> = (0..n).map(|i| (i % 13) as f64 / 17.).collect();
        let mut w = c.workspace.lock().unwrap();
        let native = w.native.as_mut().unwrap();
        native.eval(0., &x, EvalMode::SAMPLE, c.core.gmin, false)?;
        let check = |workers| -> Result<_> {
            let mut flow = FlowScratch::default();
            let mut q = vec![f64::NAN; n];
            if workers == 1 {
                c.core.q.fill_linear(&x, workers, &mut q)?;
            }
            let mut total = vec![f64::NAN; n];
            let mask: Vec<_> = (0..n.div_ceil(64)).map(|_| Default::default()).collect();
            let screen = BalanceScreen {
                reltol: 1e-4,
                history: &x,
                linear_prefix: (workers != 1).then(|| c.core.q.linear_prefix()),
                k: 3.,
                atol: 1e-12,
                inconclusive: &mask,
                injections: &mut Vec::new(),
            };
            c.physical_flow_into(
                0.,
                &x,
                DcTerms::CLEAN,
                true,
                Some(native),
                Some(FlowRequest::Charge(
                    &mut q,
                    Some((screen, &mut total)),
                    workers,
                )),
                &mut flow,
            );
            let failed: Vec<_> = BalanceScreen::rows(&mask).collect();
            Ok(([flow.r, flow.scale, q, total], failed))
        };
        let (reference, failed) = check(1)?;
        for workers in [4, 8, 20] {
            let (rows, mask) = check(workers)?;
            assert_eq!(mask, failed);
            for (actual, expected) in rows.iter().zip(&reference) {
                assert!(crate::sparse_lu::same_stamp(actual, expected));
            }
        }
        Ok(())
    }

    #[test]
    fn ax_endpoint_reuses_the_charge_and_truncation_allocations() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let pin = b.node("pin");
        let mid = b.node("mid");
        b.resistor(pin, GROUND, 1.);
        b.resistor(mid, GROUND, 1.);
        b.capacitor(mid, GROUND, 0.25);
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        let mut c = b.build()?;
        c.set_reduced_preset(Some(ReducedPreset::Ax));
        c.reduced_newton = true;
        let mut sample = EndpointSample::default();
        let mut pinned = None;
        let mut pinned_charge = None;
        let mut ring = crate::integrate::HistoryRing::default();
        for i in 0..8 {
            let t = f64::from(i);
            let v = t / 8.;
            let device = 2f64.powi(-20);
            let history = [1. + 2f64.powi(-26) + device, 1.25 * v];
            let (x, report) = c.reduced_stage(t, &[1., v], 1., &history)?.unwrap();
            let merged = report
                .balance
                .as_ref()
                .unwrap()
                .total_charge
                .as_ref()
                .unwrap();
            let rows = merged.as_ptr();
            let storage = merged.storage.as_ptr();
            c.sample_endpoint_into(t, &x, report, true, &mut sample)?;
            let local = sample.native_truncation.as_ref().unwrap();
            assert_eq!(sample.charge.as_ptr(), rows);
            let accepted = sample.charge.accepted(&mut ring);
            assert_eq!(accepted.as_ptr(), rows);
            assert_eq!(pinned_charge.get_or_insert(accepted)[mid.0].to_bits(), 0);
            assert_eq!(local.as_ptr(), storage);
            assert!(crate::sparse_lu::same_stamp(
                &sample.charge,
                &[device, 0.25 * v]
            ));
            assert_eq!(local[mid.0].to_bits(), (0.25 * v).to_bits());
            assert_eq!(local[x.len()].to_bits(), device.to_bits());
            assert_eq!(
                pinned.get_or_insert_with(|| local.clone())[mid.0].to_bits(),
                0
            );
            c.recycle_solution(x);
        }
        Ok(())
    }

    #[test]
    fn wide_private_entry_restamps_before_reusing_the_boundary_lu() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        b.set_newton_tolerances(1e-6, 1e-12, 1e-4)?;
        let pin = b.node("pin");
        for _ in 0..29 {
            let mid = b.private_node();
            b.resistor(mid, GROUND, 1.);
        }
        b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
        let mut circuit = b.build()?;
        circuit.reduced_newton = true;
        circuit.chord_depth = 3;
        let mx = ReducedPreset::Mx {
            reference_max_step: 1.,
        };
        let zero = [0.; 32];
        for preset in [ReducedPreset::Ax, mx] {
            for peak in [5e-3, 5e-3_f64.next_up()] {
                let mut c = circuit.worker_clone()?;
                c.set_reduced_preset(Some(preset));
                c.reduced_stage(0., &zero, 1., &zero)?.unwrap();
                let before = c.newton_timing();
                // The boundary stays at the same bits while a passive row,
                // the private predictor and the private history all move.
                let mut guess = zero;
                guess[1] = peak;
                guess[30] = 5e-5;
                let mut history = zero;
                history[31] = 1e-10;
                let (x, report) = c.reduced_stage(1., &guess, 1., &history)?.unwrap();
                assert_eq!(report.iterations, 1);
                assert_eq!(report.metrics.reused_factor, peak == 5e-3);
                assert!((x[31] - 2048e-10).abs() < 1e-18);
                let after = c.newton_timing();
                assert_eq!(after.osdi_newton_evals - before.osdi_newton_evals, 1);
                assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 1);
            }
        }
        Ok(())
    }

    #[test]
    fn zero_newton_correction_cannot_certify_a_floating_boundary() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        b.current(GROUND, hub, Source::Dc(0.));
        // Eliminating the leaves can leave a nonzero pivot from roundoff.
        // The independent diode puts the zero RHS through nonlinear Newton.
        for r in [5., 57., 5., 57.] {
            let leaf = b.private_node();
            b.resistor(hub, leaf, r);
        }
        let d = b.node("d");
        b.diode(d, GROUND, 1e-14, 0.026);
        let mut c = b.build()?;
        c.set_reduced_preset(Some(ReducedPreset::Ax));
        c.reduced_newton = true;
        let zero = c.initial();
        assert!(c.reduced_stage(0., &zero, 1., &zero)?.is_none());
        assert_eq!(c.newton_timing().condense_fallbacks, 1);
        let err = c.stage(0., &zero, 1., &zero, &Backend::Sparse).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");
        Ok(())
    }
}

#[cfg(test)]
#[path = "workspace_tests.rs"]
pub(crate) mod workspace_tests;

#[cfg(test)]
#[path = "norton_conservation_tests.rs"]
mod norton_conservation_tests;
