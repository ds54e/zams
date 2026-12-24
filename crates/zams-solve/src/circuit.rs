use std::io::Write as _;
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
    qp_zero_drive_iip3, AutoHb, AutoHbDiagnostic, CertifiedQp, EnvelopeOptions, EnvelopeTrace,
    EnvelopeWork, HarmonicBalance, HbAdjoint, HbCrossNoisePoint, HbFrequencyNoise,
    HbInputDiagnostic, HbMismatch, HbMismatchParameter, HbMismatchPoint, HbNewtonDiagnostic,
    HbNewtonFailure, HbNoisePart, HbNoisePoint, HbPacPlan, HbPacStats, HbPhaseNoisePoint,
    HbSpBand, HbSpFullPoint, HbSpPlan, HbSpPoint, HotPortPoint, LoadPullPoint, QpHarmonicBalance,
    QpLattice, QpOptions, ResonatorPoint, ResonatorReport,
};
#[path = "lti.rs"]
mod lti;
pub use lti::{FeedbackBias, NoisePoint, PoleZero, PortPoint, StabilityPoint, XfPoint, XfSource, XfTable};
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

#[path = "circuit/capacitance.rs"]
mod capacitance;
#[path = "circuit/terminal.rs"]
mod terminal;
pub use terminal::{CapLaw, DevicePoint, Reduction, TerminalCaps};
#[path = "circuit_components.rs"]
mod circuit_components;
pub use circuit_components::{
    BoundaryVeto, BoundaryVetoReason, CircuitComponents, DcBoundary, IslandReport,
};
#[path = "circuit/factors.rs"]
mod factors;
use factors::{CachedLinearLu, CachedNewtonLu, CachedSchur, FactorCaches};
#[path = "circuit_fork.rs"]
mod circuit_fork;
#[path = "circuit_probe.rs"]
mod circuit_probe;
pub use circuit_probe::probe_overrides;
pub(crate) use circuit_probe::ProbeBiases;
#[path = "condense.rs"]
mod condense;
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
use derivative::RateGuard;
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
const JUNCTION_STEP: f64 = 0.2; // V

// Bound every layout's voltage range by the range of all actual updates,
// including ground. Extra current and thermal rows can only widen it.
#[derive(Default)]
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

#[derive(Clone, Copy, Debug)]
enum SourceLimit {
    Dc,
    Normal,
    IncomingOnset(f64),
    OutgoingPwl(f64),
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
        ([a, b], cycle > 0. && i == 1 && t == a.0)
    }

    fn value(&self, t: f64) -> f64 {
        let (segment, seam) = self.segment(t);
        // The last specified level owns the exact endpoint. The outgoing
        // segment starts at the repeat level even if the two levels differ.
        if seam {
            return self.points.last().unwrap().1;
        }
        pwl_value(&segment, t)
    }

    fn reset_level(&self, t: f64) -> Option<f64> {
        let level = self.points[self.repeat].1;
        (level != self.points.last().unwrap().1 && t >= self.end() && self.segment(t).1)
            .then_some(level)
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

    fn active_duration(&self) -> f64 {
        (self.rise + self.width + self.fall).min(self.period)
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
        let start = cycle_start(k);
        let next = cycle_start(k + 1.);
        let high = self.rise + self.width;
        // Preserve the slope if the period cuts through either ramp.
        let peak = if self.rise > self.period {
            self.lo + (self.hi - self.lo) * (self.period / self.rise)
        } else {
            self.hi
        };
        let end = self.active_duration();
        let last = if high < self.period && high + self.fall > self.period {
            self.hi + (self.lo - self.hi) * ((self.period - high) / self.fall)
        } else {
            self.lo
        };
        let edge = |offset: f64| {
            if offset == self.period {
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
        has_flicker: bool,
        junctions: std::ops::Range<usize>,
        resistors: std::ops::Range<usize>,
    },
}

#[derive(Clone, Debug)]
struct Diode {
    charge_device: Option<usize>,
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

#[derive(Clone, Debug)]
struct ChargeModel {
    kind: Vec<StorageKind>,
    // Rows whose entire storage consists of multiple linear capacitors.
    shared_caps: Vec<bool>,
    // Only allocated when some branch history stencils are redundant.
    history_caps: Option<Vec<(Node, Node, f64)>>,
    has_diffusion: bool,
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
    let kind = if CHARGE { "capacitance" } else { "conductance" };
    // CSC of the transpose gives Matrix its sorted rows. Only capacitance
    // uses compensation. Conductance must match successive Matrix::add.
    let triplets = entries
        .into_iter()
        .filter_map(|(i, j, v)| {
            if (i != GROUND && i.0 >= dim) || (j != GROUND && j.0 >= dim) || !v.is_finite() {
                return Some(Err(error(invalid_matrix_entry(kind, i, j, v, dim))));
            }
            (i != GROUND && j != GROUND && v != 0.).then_some(Ok((j.0, i.0, v)))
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
        if !self.sum_plate(i) {
            return self.lin.boundary_product(i, x);
        }
        let row = self.lin.row(i);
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
#[derive(Debug)]
struct RcStamp {
    base: Vec<f64>,
    slots: Vec<usize>,
    gc: Vec<(f64, f64)>,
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
        Self { base, slots, gc }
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
    conductance_index: usize,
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
    /// Keep the original microohm threshold for transient and harmonic balance.
    #[default]
    Standard,
    /// Protect reverse junction currents at the operating point.
    Dc,
    /// Also preserve weak returns in AC, transfer and noise Jacobians.
    SmallSignal,
}

#[derive(Default)]
pub struct CircuitBuilder {
    probe_stiff_links: bool,
    die: thermal::Die,
    tlines: Vec<Line>,
    delay_taps: Vec<DelayTap>,
    channels: Vec<crate::passive::Channel>,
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
    pub(crate) defw: Option<f64>,
    pub(crate) itl1: Option<usize>,
    libraries: Libraries,
    arenas: Vec<zams_osdi::OsdiArena>,
    pub(crate) tnom: Option<f64>,
    pub(crate) temp_c: Option<f64>,
    // Device registration returns an index. Report the first error at build.
    invalid_device: Option<crate::api::AmsError>,
    // Retain the original resistance until build knows the final matrix dimension.
    invalid_resistor: Option<(usize, Option<SourceLine>)>,
    invalid_ic: Option<crate::api::AmsError>,
    pub(crate) branches: BTreeMap<String, Node>,
    kvl: Vec<Kvl>,
    origins: diagnosis::Origins,
    ic_nodes: Vec<Node>,
    osdi_ic_nodes: BTreeMap<String, Node>,
    private_nodes: Vec<Node>,
    auxiliary_rows: Vec<Node>,
    pub(crate) nodeset: BTreeMap<String, f64>,
    pub(crate) initial_conditions: Vec<(String, f64, Option<SourceLine>)>,
    capacitor_ic: Vec<CapacitorIc>,
    names: crate::names::Nodes,
    init: Vec<f64>,
    g: Vec<(Node, Node, f64)>,
    sens_devices: sens::Devices,
    resistors: Vec<(Node, Node, f64)>,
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
    mutual_count: usize,
    windings: Vec<(Node, Node, f64)>,
    nport_origin: Option<(String, SourceLine)>,
    diodes: Vec<Diode>,
    diode_instances: Vec<DiodeInstance>,
    bjts: Vec<Arc<Bjt>>,
    devices: Vec<Device>,
    mos1_group: Vec<(usize, Arc<Mos1>)>,
    damping_devices: Vec<usize>,
    smooth: Vec<SmoothCurrent>,
    current_jumps: Vec<f64>,
    periodic_current_jumps: std::collections::BTreeSet<usize>,
    rate_guards: Vec<RateGuard>,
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
    const DEFAULT_SIM_LIMITS: [f64; 2] = [1e-28, 0.];
    pub(crate) const DEFAULT_NEWTON_TOLERANCES: [f64; 3] = [1e-4, 1e-12, 1e-6];

    pub fn set_osdi_limits(&mut self, epsmin: f64, ini_lim: f64) -> Result<()> {
        if !epsmin.is_finite() || epsmin <= 0. || !ini_lim.is_finite() {
            return Err(error("invalid epsmin or iniLim"));
        }
        self.sim_limits = Some([epsmin, ini_lim]);
        Ok(())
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

    /// Look up an existing voltage terminal without allocating an unknown.
    pub fn probe_node(&self, name: &str) -> Option<Node> {
        resolve_probe(&self.names, name)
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
            SeriesBranchMode::Standard | SeriesBranchMode::Dc => 1e-6,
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

    fn weak_return_links(&self) -> Vec<bool> {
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
            if g(term) >= 1e9 * other {
                promote[term] = true;
                let (p, n, ..) = self.linear_branches[term];
                pending.extend([p.0, n.0]);
            } else {
                terms.push(term);
            }
        }
        promote
    }

    fn stamp_stiff_links(&mut self) {
        if self.stiff_links.is_empty() {
            return;
        }
        let weak = (self.series_branch_mode == SeriesBranchMode::SmallSignal)
            .then(|| self.weak_return_links());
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
        }
        for (index, term, start) in std::mem::take(&mut self.stiff_links) {
            let (p, n, r) = self.resistors[index];
            let promote = self.probe_stiff_links
                || match &weak {
                    Some(links) => links[term],
                    None => terminals.contains(&p) || terminals.contains(&n),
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
    fn allocated_terminals(&self, p: Node, n: Node) -> bool {
        [p, n].iter().all(|&v| v == GROUND || v.0 < self.init.len())
    }
    pub(crate) fn valid_port_pair(&self, p: Node, n: Node) -> bool {
        p != n && self.allocated_terminals(p, n)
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
    ) {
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
        self.register_device(None, device, false);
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

    /// Bind a K card to two inductor branches. Keep the existing flux
    /// callback and charge summation order for bit-exact transient replay.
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
            process.stamp(self, [p, n], model, kelvin)?;
            self.diode_instances.push(DiodeInstance::Foundry {
                has_flicker: model.kf != 0.,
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
        if kelvin != self.temp_c.unwrap_or(27.) + 273.15 {
            self.resistor_temperatures
                .insert(self.resistors.len(), kelvin);
        }
    }

    /// SPICE R cards also represent jumpers and active negative conductances.
    /// Keep the passive builder API (and its thermal noise law) positive.
    pub fn spice_resistor(&mut self, p: Node, n: Node, r: f64) {
        self.resistor_at(p, n, r, self.temp_c.unwrap_or(27.) + 273.15);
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
            SeriesBranchMode::Standard => 1e-6,
            SeriesBranchMode::Dc | SeriesBranchMode::SmallSignal => 0.1,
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
    pub(crate) fn diode_gmin(&mut self, p: Node, n: Node, tt: f64) {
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
        let area = crate::device::diode_area(unit_area, copies, false)?;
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
        let (p, series_resistor) = if model.rs > 0. {
            let junction = self.branch(); // Private voltage unknown, outside the netlist namespace.
            let index = self.resistors.len();
            self.series_resistor(p, junction, model.rs / area, kelvin);
            (junction, Some(index))
        } else {
            (p, None)
        };
        self.diode_gmin(p, n, cap.tt);
        let charge_device = cap.enabled().then_some(self.devices.len());
        if cap.enabled() {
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
            kf,
            af: model.af,
            p,
            n,
            isat,
            unit_isat,
            copies,
            vt,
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
                "vds" | "vgs" if nodes[2] == crate::GROUND => {
                    self.spice_ic(nodes[usize::from(*key == "vgs")], v)
                }
                "vds" | "vgs" => {
                    return Err(error(
                        "JFET ic requires a grounded source, use .ic for floating terminals",
                    ))
                }
                _ => return Err(error("invalid JFET parameter")),
            }
        }
        let gmin = self.gmin.unwrap_or(Self::DEFAULT_GMIN);
        let jf = crate::device::jfet::Jfet::new(
            nodes,
            card,
            (area, m),
            (local.unwrap_or(temp + dt) + 273.15, tnom),
            gmin,
            || self.private_node(),
        )?;
        self.register_device(None, Arc::new(jf), true);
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
    /// and refinement on finite, rank-screened sparse corrections in iterations
    /// 0–2 of nonlinear transient Newton. The physical convergence test still
    /// applies. This can change rounding and the accepted trajectory. Leave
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

    // Subtract the oriented tree KVL from each parallel chord. The result
    // is d(phi_chord - sign*phi_tree)/dt = 0. Integrate once, preserving the
    // initial flux difference under UIC and using zero otherwise. For every
    // nonzero harmonic this is the same row divided by jω.
    // At DC (including HB bin zero) it selects the otherwise undetermined
    // current split. Shooting has no neutral mode.
    fn constrain_parallel_flux(&mut self) -> Result<BTreeMap<Node, FluxLoop>> {
        let mut first = BTreeMap::new();
        let mut loops = BTreeMap::new();
        for &(p, n, row, l) in &self.inductors {
            let (pin, tree, other) = *first.entry((p.min(n), p.max(n))).or_insert((p, row, l));
            if tree != row {
                let sign = if pin == p { 1. } else { -1. };
                loops.insert(
                    row,
                    FluxLoop {
                        tree,
                        sign,
                        scale: l.max(other).recip(),
                    },
                );
            }
        }
        let mut flux = BTreeMap::<Node, Vec<(Node, f64)>>::new();
        for (a, b, m) in std::mem::take(&mut self.windings) {
            if loops.is_empty() {
                self.device(Box::new(crate::device::Mutual([a, b], m)));
                self.mutual_count += 1;
            } else {
                self.q.extend([(a, b, -m), (b, a, -m)]);
            }
        }
        if loops.is_empty() {
            return Ok(loops);
        }
        for &(row, col, q) in &self.q {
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
        for (&row, gauge) in &loops {
            for (branch, weight) in [(row, gauge.scale), (gauge.tree, -gauge.sign * gauge.scale)] {
                for &(col, l) in &flux[&branch] {
                    self.stamp_vccs(row, GROUND, col, GROUND, weight * l);
                }
            }
        }
        Ok(loops)
    }

    fn assemble(mut self, live: Option<Circuit>) -> Result<Circuit> {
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
                self.register_device(None, Arc::new(law), false);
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
        if self.rshunt.is_some() || self.cshunt.is_some() {
            // Stamp after all devices, including CLI-controlled sources, have
            // registered their terminals. Branch currents are not voltage nodes.
            let mut nodes: Vec<_> = self.names.values().copied().collect();
            nodes.sort_unstable();
            nodes.dedup();
            for node in nodes {
                if self.die.nodes.contains(&node) {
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
        self.stamp_stiff_links();
        self.constrain_jumper_loops();
        let flux_loops = self.constrain_parallel_flux()?;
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
            || self
                .diodes
                .iter()
                .any(|d| !valid(d.p) || !valid(d.n) || !(d.isat > 0. && d.vt > 0.))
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
        let mut breaks = Vec::new();
        let mut source_jumps = self.current_jumps;
        let mut pulse_resets = Vec::new();
        breaks.extend_from_slice(&source_jumps);
        let mut exp_edges = Vec::new();
        for (index, (_, _, src)) in self.sources.iter().enumerate() {
            match src {
                Source::Pwl(p) | Source::RepeatingPwl(RepeatingPwl { points: p, .. }) => {
                    if matches!(src, Source::Pwl(_)) {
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
                Source::Pulse(p) if p.lo != p.hi && p.period < p.rise + p.width + p.fall => {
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
        let q = assemble_linear::<true>(dim, self.q)?;
        let mut pat = Matrix::frozen_pattern(dim, |i| q.row(i));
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
        // Ideal voltage constraints supply an algebraic reference. Their
        // undetermined branch currents are recovered by differentiated KCL.
        self.caps
            .extend(self.voltage_terminals.iter().map(|&n| (n, GROUND)));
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
            diffusion_rows,
            corners,
        };
        let g = assemble_linear::<false>(dim, self.g)?;
        let stateful = self.arenas.iter().any(osdi::needs_snapshot);
        // The LTE history starts with assembled rows, followed by each device's
        // compact local storage rows in scatter order.
        let mut thermal = vec![false; dim];
        // Allocate energy scales only for circuits with a thermal row.
        for n in &self.die.nodes {
            thermal[n.0] = true;
        }
        let heat_capacity = osdi::heat_capacities(&mut self.arenas, &self.init, &self.die)?;
        let mut native_storage = vec![false; dim];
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
            for arena in &self.arenas {
                let start = storage_rows.len();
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
                    }
                }
            }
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
            passive_rlc: self.tlines.is_empty()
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
            mutual_count: self.mutual_count,
            only_diode_charges: self.devices.len() == self.diode_charge_count,
            pure_osdi_transient: osdi::pure_osdi_transient(&self.arenas, stateful),
            replayable_limiters: circuit_probe::replayable_limiters(&self.arenas),
            recipes: self.libraries.recipes.into(),
            nodeset,
            capacitor_ic: self.capacitor_ic,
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
            breaks,
            source_jumps,
            pulse_resets,
            periodic_current_jumps: self.periodic_current_jumps,
            rate_guards: self.rate_guards,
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
            core.laws = laws;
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
        let norton_drives = vec![NortonRamp::default(); self.norton_ports.len()].into();
        let line_history =
            vec![LineHistory::default(); self.tlines.len() + self.delay_taps.len()].into();
        let mut core = Core {
            laws,
            native_stamps: Default::default(),
            plans: Default::default(),
            env,
            affine_probe_limits: circuit_probe::affine_probe_limits(inputs),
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
            layouts: layouts.into(),
            ic_nodes: self.ic_nodes,
            thermal,
            storage_rows,
            native_storage,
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
            kvl: self.kvl,
            branches: self.branches,
            traits,
            smooth: self.smooth,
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
        core.prepare_history_caps(&counts);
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
            line_history,
            active_clamps: None,
            tight_initial_dc: false,
            adapter_mode: zams_api::AdapterMode::Off,
            reduced_preset: None,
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
                validate_initial_stamp(dev, bias).map_err(|e| match e {
                    crate::api::AmsError::ProtocolViolation(msg) => {
                        error(format!("{}: {msg}", dev.behavioral_source().unwrap()))
                    }
                    _ => e,
                })?;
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

// A plan is valid for exactly one assembled parameter set. Read-only
// workers share the cells through Arc<Core>. A parameter edit retires
// the entire group before Workspace::new binds numeric storage to it.
#[derive(Clone, Debug, Default)]
struct NumericalPlans {
    spd: std::sync::OnceLock<Result<Option<Arc<crate::sparse_lu::ldl::Plan>>>>,
    prescribed_plates: std::sync::OnceLock<Vec<PrescribedPlate>>,
    feedthrough: std::sync::OnceLock<Vec<Feedthrough>>,
    capacitive_drives: std::sync::OnceLock<Vec<usize>>,
    charge_branches: std::sync::OnceLock<Vec<bool>>,
    history_lte: std::sync::OnceLock<HistoryLte>,
    series_gmin: std::sync::OnceLock<Option<Arc<[Node]>>>,
    dc_blocks: std::sync::OnceLock<Result<Arc<dc::Blocks>>>,
    newton_plan: std::sync::OnceLock<Result<crate::linear::NewtonPlan>>,
    condense_plan: std::sync::OnceLock<Option<Arc<condense::Plan>>>,
    tral_condense_plan: std::sync::OnceLock<Option<Arc<condense::Plan>>>,
    tral_chord_columns: std::sync::OnceLock<bool>,
    checkpoint_key: std::sync::OnceLock<Result<(u64, u64)>>,
    flow_branches: std::sync::OnceLock<Vec<Vec<usize>>>,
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
    line_bound: f64,
    wave_rows: Vec<Arc<[Node]>>,
    lumped_channels: Vec<crate::passive::Channel>,
    controlled_sources: usize,
    norton_ports: Vec<NortonPort>,
    layouts: Arc<[osdi::BoundLayout]>,
    branches: BTreeMap<String, Node>,
    current_rows: Vec<bool>,
    switch_initial_on: Vec<bool>,
    switch_branches: BTreeMap<usize, Node>,
    kvl: Vec<Kvl>,
    // Same ordering as truncation_charges (assembled rows, then compact device slots).
    thermal: Vec<bool>,
    storage_rows: Vec<bool>,
    native_storage: Vec<bool>,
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
    groups: Vec<Vec<usize>>,
    ports: Vec<crate::lumped::PartitionPort>,
    port_backend: Option<Backend>,
    report_rail: Option<Node>,
}
// Everything rebound from device cards at a fixed layout. Build and restamp
// share this initializer so native policy and temperature scaling cannot drift.
#[derive(Clone, Debug)]
struct FluxLoop {
    tree: Node,
    sign: f64,
    scale: f64,
}

#[derive(Clone, Debug)]
struct DeviceLaws {
    nport_origin: Option<(String, SourceLine)>,
    flux_loops: BTreeMap<Node, FluxLoop>,
    die: thermal::Die,
    has_behavioral_sources: bool,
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
    stateful: bool,
    disk_limiters: bool,
    osdi05: bool,
    osdi_accept: bool,
    osdi_events: bool,
    osdi_absdelay: bool,
    osdi_final_step: bool,
    diode_charge_count: usize,
    mutual_count: usize,
    only_diode_charges: bool,
    pure_osdi_transient: bool,
    replayable_limiters: bool,
    recipes: Arc<[(osdi::ArenaRecipe, zams_osdi::PurityReport)]>,
    init: Vec<f64>,
    sens_devices: sens::Devices,
    dc_chords: Vec<Node>,
    resistors: Vec<(Node, Node, f64)>,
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
    devices: Vec<Device>,
    mos1_group: Vec<(usize, Arc<Mos1>)>,
    damping_devices: Vec<usize>,
    breaks: Vec<f64>,
    source_jumps: Vec<f64>,
    pulse_resets: Vec<usize>,
    periodic_current_jumps: std::collections::BTreeSet<usize>,
    rate_guards: Vec<RateGuard>,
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
fn validate_initial_stamp(dev: &dyn DeviceEval, bias: &[f64]) -> Result<()> {
    let mut sample = LocalStamp::default();
    evaluate(
        dev,
        0.,
        bias,
        EvalMode::SAMPLE,
        &mut Vec::new(),
        &mut sample,
    );
    sample.validate(
        dev.nodes().len(),
        dev.has_nonlinear_charge() && dev.charge_conserving_terminals(),
    )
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
    adapter_mode: zams_api::AdapterMode,
    pub(crate) reduced_preset: Option<ReducedPreset>,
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
    native.wake_latent_on_rows(Some(rows))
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
    Fatal(crate::api::AmsError),
}

impl ReducedFailure {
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

#[derive(Debug, Default, PartialEq)]
struct FallbackCounts {
    rank: u64,
    nonconverged: u64,
    balance: u64,
    private_expand: u64,
}

#[derive(Debug, Default)]
struct ReducedProfile {
    fallbacks: FallbackCounts,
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
        self.timings.reduce_gather_s = p.gather_b_ns as f64 * 1e-9;
        self.timings.reduce_rhs_s = p.rhs_solve_ns as f64 * 1e-9;
        self.timings.reduce_schur_s = p.schur_solve_ns as f64 * 1e-9;
        self.timings.reduce_assemble_s = p.assemble_red_ns as f64 * 1e-9;
        self.timings.reduce_expand_s = p.expand_ns as f64 * 1e-9;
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
        let _ = writeln!(std::io::stderr(),
            "profile frozen_endpoint_attempts={} frozen_endpoint_failed={}",
            self.frozen_endpoint_attempts, self.frozen_endpoint_failed,
        );
        let counts = &self.fallbacks;
        if *counts != FallbackCounts::default() {
            let _ = writeln!(std::io::stderr(),
                "profile condense_fallbacks rank={} nonconverged={} balance={} private_expand={}",
                counts.rank, counts.nonconverged, counts.balance, counts.private_expand,
            );
        }
        for p in [Some(self.phases), full_phases].into_iter().flatten() {
            if p == Default::default() {
                continue;
            }
            let _ = writeln!(std::io::stderr(),
                "profile ReducePhaseStats cache_hits={} cache_misses={} fallbacks={} rhs_reductions={} endpoint_expansions={} gather_b_ns={} rhs_solve_ns={} schur_solve_ns={} assemble_red_ns={} expand_ns={}",
                p.cache_hits, p.cache_misses, p.fallbacks, p.rhs_reductions, p.endpoint_expansions,
                p.gather_b_ns, p.rhs_solve_ns, p.schur_solve_ns, p.assemble_red_ns, p.expand_ns,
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
    g: Vec<f64>,
    c: Vec<f64>,
}

impl PrivateBlock {
    fn input<'a>(&'a self, x: &'a [f64], sources: &'a [f64]) -> osdi::PrivateStep<'a> {
        osdi::PrivateStep {
            x,
            g_ii: &self.g,
            c_ii: &self.c,
            sources,
        }
    }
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
        usize::from(core.dc_voltage_rows.binary_search(&col).is_ok())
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
    // A residual probe retains the screened factor's physical slopes.
    Frozen(&'a [f64]),
    // Expansion has already populated NewtonScratch::charge with C_lin * y.
    LinearChargeReady(&'a [f64]),
}

#[derive(Clone, Copy)]
struct ReducedHistory<'a> {
    rhs: &'a [f64],
    iteration: &'a [(usize, zams_osdi::OsdiStateSnapshot)],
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
    const WIDTH: usize = 4;
    let (xs, xt) = x.as_chunks::<WIDTH>();
    let (steps, dt) = dx.as_chunks_mut::<WIDTH>();
    let (floors, at) = atol.as_chunks::<WIDTH>();
    let mut peaks = [0_f64; WIDTH];
    let mut passed = [true; WIDTH];
    let mut invalid = [false; WIDTH];
    for ((x, step), floor) in xs.iter().zip(steps).zip(floors) {
        for i in 0..WIDTH {
            let y = if nonlinear { x[i] + step[i] } else { step[i] };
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
    for ((&x, step), &floor) in xt.iter().zip(dt).zip(at) {
        let y = if nonlinear { x + *step } else { *step };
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

    fn scatter(&self, native: &Native, k: f64, devices: &mut Matrix, rhs: &mut [f64]) {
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

struct ReducedNewton {
    boundary: Vec<usize>,
    interior: Vec<usize>,
    index: Vec<usize>,
    assembler: Option<condense::reduced::ReducedDomainAssembler<true>>,
    fuse_charge: bool,
    sparse_charge_rows: Option<Vec<usize>>,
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
    chord: bool,
    // Consecutive uses of the frozen factor at a smooth endpoint.
    carry: Option<u8>,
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
    base: Vec<f64>,
    // Empty between passes. The borrowed slices only live through evaluation.
    inputs: Vec<Option<osdi::PrivateStep<'static>>>,
    row_norms: Vec<[f64; 2]>,
    class_b_rows: BTreeMap<usize, PhysicalRow>,
    builtin_slopes: Vec<f64>,
    private: Vec<Option<Box<PrivateBlock>>>,
    scratch: osdi::ReducedScratch,
    // A second set of private factors lets stationary TRAL anchors
    // survive a step cutback. The live scratch always belongs to the live rung.
    alternate_private: Option<Box<osdi::ReducedScratch>>,
    active_g: Vec<(usize, usize, f64)>,
    active_c: Vec<(usize, usize, f64)>,
    capacitance: Vec<f64>,
    native: osdi::ReducedDevicePlan,
    private_count: usize,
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

    fn build(
        circuit: &Circuit,
        workers: usize,
        pattern: &Matrix,
    ) -> std::result::Result<Self, &'static str> {
        Self::build_tangent(circuit, workers, pattern, circuit.reduced_newton)
    }

    fn build_tangent(
        circuit: &Circuit,
        workers: usize,
        pattern: &Matrix,
        lump: bool,
    ) -> std::result::Result<Self, &'static str> {
        let core = &circuit.core;
        // Only known terminal laws may be moved to the boundary. In
        // particular a behavioral R can have a constant tangent at startup.
        if core.devices.len() != core.diode_charge_count + circuit.mos1_devices().count()
            || core.diodes.iter().any(|d| d.series_resistor.is_some())
            || !core.shorts.is_empty()
            || !circuit.switches.is_empty()
            || !circuit.drivers.is_empty()
            || !core.norton_ports.is_empty()
            || circuit.has_delay_history()
            || circuit.projects_floating_kcl()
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
            let dense = |a: &Matrix| {
                rows.iter()
                    .flat_map(|&i| rows.iter().map(move |&j| a.get(i, j)))
                    .collect()
            };
            private.push(Some(Box::new(PrivateBlock {
                g: dense(&core.g),
                c: dense(&core.q.lin),
                rows,
                boundary,
            })));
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
        let mut cliques = Self::passive_cliques(&split, &index, &mut interior, &mut kept)?;
        let boundary: Vec<_> = (0..n).filter(|&i| kept[i]).collect();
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
        // Native private nodes usually have no explicit linear charge.
        // Skip the CSR lookup for empty rows, retaining sum's -0 identity.
        let sparse_charge_rows = (n > 64 && core.q.lin.nnz() < n / 2).then(|| {
            (0..n)
                .filter(|&i| !core.q.lin.row_is_empty(i) || core.q.floating_plate[i])
                .collect()
        });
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
            let passive = condense::reduced::PassiveSchur::new_timed(g, c, m, workers)
                .map_err(|_| "invalid_passive_partition")?;
            Some(
                condense::reduced::ReducedDomainAssembler::new(passive, &symbolic)
                    .map_err(|_| "invalid_reduced_pattern")?,
            )
        };
        let triplets = |a: &Matrix| {
            (0..m)
                .flat_map(|i| a.row(i).iter().map(move |&(j, v)| (i, j, v)))
                .collect::<Vec<_>>()
        };
        let active_c = triplets(&active_c);
        let private_count = private.iter().flatten().count();
        drop(blocks);
        if private_count == 0 {
            private.clear();
        }
        let mut correction_rows = boundary.clone();
        let mut private_offsets = Vec::with_capacity(private.len() + 1);
        private_offsets.push(0);
        for block in &private {
            if let Some(block) = block {
                correction_rows.extend_from_slice(&block.rows);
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
                circuit.residual_atol(i, abstol)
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
            class_b_rows,
            builtin_slopes,
            row_norms,
            assembler,
            fuse_charge,
            sparse_charge_rows,
            values: vec![0.; h.nnz()],
            factored: vec![0.; h.nnz()],
            healthy_rank: Vec::with_capacity(4 + 2 * m),
            rank_scratch: vec![0.; m],
            older: Vec::with_capacity(StageSeed::CAPACITY - 1),
            chord: false,
            carry: None,
            x: vec![0.; n],
            y: vec![0.; n],
            xb: vec![0.; m],
            next_xb: vec![0.; m],
            probe_rhs: Vec::with_capacity(m),
            rhs: vec![0.; m],
            delta: vec![0.; m],
            bi: vec![0.; interior.len()],
            interior_span: span(&interior),
            base: vec![0.; m],
            inputs: Vec::with_capacity(private.len()),
            builtin_slots,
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
            private_offsets,
            expansion,
            private,
            scratch,
            alternate_private,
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
    ) -> std::result::Result<Vec<Vec<usize>>, &'static str> {
        const CAP: usize = 256;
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
        let mut pairs = 0u128;
        for (block, n) in terminals.iter_mut().zip(sizes) {
            block.sort_unstable();
            block.dedup();
            // Check before pattern() materializes the dense clique. The
            // existing width cap below keeps oversized nets as sparse rows.
            if block.len() <= CAP && !condense::reduced::border_fits(n, block.len(), block.len()) {
                return Err("passive_border_budget");
            }
            pairs += (block.len() as u128).pow(2);
        }
        // The total bounds every individual clique. Never apply the cap to
        // the sum: many small components can safely stay condensed.
        if pairs > (CAP as u128).pow(2) {
            interior.retain(|&i| {
                kept[i] = terminals[sets.root(index[i])].len() > CAP;
                !kept[i]
            });
        }
        terminals.retain(|block| !block.is_empty() && block.len() <= CAP);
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

    fn assemble(&mut self, k: f64, history: &[f64]) -> Result<()> {
        self.probe_rhs.clear();
        let interior = if let Some(span) = &self.interior_span {
            &history[span.clone()]
        } else {
            for (&i, b) in self.interior.iter().zip(&mut self.bi) {
                *b = history[i];
            }
            &self.bi
        };
        for (&i, b) in self.boundary.iter().zip(&mut self.base) {
            *b = history[i];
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
        self.lu
            .record_update(before, &mut w.lu_calls, self.stage.h.dim());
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
        reltol: f64,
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
            sparse
                .solve_csc_trial(a, &self.factored, &self.rhs, workers, &mut self.delta)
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
        if self.private_dx.len() != offsets[self.private.len()] {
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
            return expand(0..self.private.len(), &mut self.private_dx).map_err(|_| PrivateExpand);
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

    // Ordinary entry chords also need a bound on each changed device slot.
    fn chord_accurate(&mut self, k: f64, tolerances: [f64; 3]) -> bool {
        if !self.coupling_accurate(k, tolerances) {
            return false;
        }
        self.exact_native_stamp
            || self.device_slots.iter().enumerate().all(|(csr, slot)| {
                let a = self.values[slot.csc];
                let frozen = self.factored[slot.csc];
                a == frozen
                    || ((a - frozen) * self.delta[self.devices.column_at(csr)]).abs()
                        <= 1e-12 * a.abs()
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
            for &slot in &map[start..self.stage.h.row_slots(i).end] {
                let a = self.factored[slot];
                norm += if live_chord {
                    self.values[slot].abs() + (self.values[slot] - a).abs() / threshold
                } else {
                    a.abs()
                };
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
        let warning = {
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
        q: &mut Vec<f64>,
    ) -> Result<()> {
        let Some(assembler) = &mut self.assembler else {
            return Ok(());
        };
        let interior = self
            .interior_span
            .as_ref()
            .map_or(self.bi.as_slice(), |span| &history[span.clone()]);
        let y = &mut self.y;
        if self.fuse_charge && self.sparse_charge_rows.is_none() {
            q.resize(y.len(), 0.);
            assembler.expand_interior(k, &self.xb, interior, |row, value| {
                let i = self.interior[row];
                y[i] = value;
                q[i] = charge.linear_row(i, y);
            })?;
            // These rows may depend on the last interior to be scattered.
            for &i in &self.correction_rows {
                q[i] = charge.linear_row(i, y);
            }
        } else {
            assembler.expand_interior(k, &self.xb, interior, |row, value| {
                y[self.interior[row]] = value;
            })?;
            if self.fuse_charge {
                self.linear_charge_into(charge, &self.y, q, 1)?;
            }
        }
        Ok(())
    }

    fn linear_charge_into(
        &self,
        charge: &ChargeModel,
        y: &[f64],
        q: &mut Vec<f64>,
        workers: usize,
    ) -> Result<()> {
        let Some(rows) = &self.sparse_charge_rows else {
            return charge.linear_into(y, workers, q);
        };
        q.resize(y.len(), 0.);
        q.fill(-0.);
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
        } else if core.traits.nonlinear() || !self.dropped_caps.is_empty() {
            let seed = &self.stage;
            for (i, (b, &base)) in self.rhs.iter_mut().zip(&self.base).enumerate() {
                // For a -0 base the signs of zero products still matter.
                *b = if seed.zero_rows[i] && base.to_bits() != (-0_f64).to_bits() {
                    base
                } else {
                    base - seed.h.boundary_product(i, &self.xb)
                };
            }
            // Undo the lumped diagonal before injecting the original
            // two-terminal currents. With no lumping, skip even +0.
            for ((b, &c), &x) in self.rhs.iter_mut().zip(&seed.diag).zip(&self.xb) {
                *b += c * x;
            }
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
            w.evaluate_devices(core, t, &self.x, w.workers)
                .map_err(|e| Nonconverged.or_fatal(e))?;
        }
        self.dirty_ready = false;
        if jacobian {
            self.dirty_cols.clear();
        }
        w.limited = self.stamp_builtin(core, w, k, jacobian);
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
                for (block, pair) in self.private.iter().zip(self.private_offsets.windows(2)) {
                    inputs.push(block.as_ref().map(|b| {
                        b.input(
                            &self.private_x[pair[0]..pair[1]],
                            &sources[pair[0]..pair[1]],
                        )
                    }));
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
            let mut exact = true;
            for ((col, v), slot) in self
                .devices
                .entries_mut()
                .iter_mut()
                .zip(&self.device_slots)
            {
                let bits = v.to_bits();
                if bits != self.factored[slot.csc].to_bits() {
                    self.dirty_cols.mark(*col);
                    exact = false;
                }
                let dst = &mut self.values[slot.csc];
                if dst.to_bits() != bits {
                    *dst = *v;
                }
                if bits != slot.seed.to_bits() {
                    *v = slot.seed;
                }
            }
            self.exact_native_stamp = exact;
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
        // Keep delta intact for strict refinement and chord checks. Write
        // the rounded boundary candidate to both destinations in one pass.
        let (mut small, mut largest) = private;
        for (j, (&i, y)) in self.boundary.iter().zip(&mut self.next_xb).enumerate() {
            let x = self.xb[j];
            *y = if nonlinear {
                x + self.delta[j]
            } else {
                self.delta[j]
            };
            self.y[i] = *y;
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
        if alpha == 1. {
            std::mem::swap(&mut self.xb, &mut self.next_xb);
        } else {
            for (&i, v) in self.boundary.iter().zip(&mut self.xb) {
                self.y[i] = self.x[i] + alpha * (self.y[i] - self.x[i]);
                *v = self.y[i];
            }
        }
        if alpha == 1. {
            // Keep the pre-probe bias packed for a possible rollback.
            std::mem::swap(&mut self.private_x, &mut self.private_dx);
        } else {
            for (x, &y) in self.private_x.iter_mut().zip(&self.private_dx) {
                *x += alpha * (y - *x);
            }
        }
        if !endpoint {
            std::mem::swap(&mut self.x, &mut self.y);
        } else if let Some(span) = &self.private_span {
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
            || native.tral_stats.wake_events != wakes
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
                circuit.core.tolerances[0],
            )
            .ok()?;
        let limit = if previous_norm.is_some() {
            0.6 * previous_step
        } else {
            1e-4
        };
        if step > limit || circuit.newton_damping(&self.x, &self.y, w, false) != 1. || w.limited {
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
        let skipped = (self.scratch.probe_anchor_hits != 0 || native.has_latent())
            .then(|| native.pool.lock().unwrap().native_snapshot());
        self.advance(1., true);
        let (balance, _) = self.sample_endpoint(circuit, w, t, k, stage, true)?;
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
        self.expand_endpoint(k, history.rhs, &core.q, &mut w.newton_scratch.charge)
            .map_err(|_| Rank)?;
        let mut refreshed_generation = None;
        if let Some(native) = &mut w.native {
            let pool = native.pool.clone();
            let mut arenas = pool.lock().unwrap();
            // Only the immediately preceding full stamp owns F,Q, local
            // charges and scales. The native witness checks every bias bit,
            // including passive expansion and signed zero, under the lock.
            let reuse = std::mem::take(&mut self.fresh_full)
                && !frozen
                && !self.chord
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
        let endpoint = if frozen {
            ReducedEndpoint::Frozen(&self.y)
        } else if self.fuse_charge {
            ReducedEndpoint::LinearChargeReady(&self.y)
        } else {
            ReducedEndpoint::Sample(&self.y)
        };
        drop(sample);
        let (balance, woke) = circuit
            .reduced_balance(w, t, endpoint, history.rhs, self, k)
            .map_err(|e| Balance.or_fatal(e))?;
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
        w: &mut Workspace,
        iterations: usize,
        metrics: Metrics,
        balance: VerifiedBalance,
        carry: Option<u8>,
    ) -> (Vec<f64>, StageReport) {
        use crate::profiling::NewtonMisc;
        let _copy = NewtonMisc::SampleCopy.enter();
        self.carry = carry;
        w.timing.condensed_rows = self.x.len() - self.boundary.len();
        if w.native.is_some() {
            w.timing.stage(iterations);
        }
        let mut endpoint = w.newton_scratch.take_iterate();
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
        let linear_lumped = !core.traits.nonlinear() && !self.dropped_caps.is_empty();
        let corrections = core.traits.nonlinear() || linear_lumped;
        let chords = core.traits.nonlinear() && circuit.chord_depth >= 1;
        // Compare the packed certified endpoint before overwriting history.
        // A changed coefficient or distant predictor requires a fresh LU.
        // Private elimination needs live pivots and a fresh reduced RHS.
        // Only a boundary-only bank can benefit from a wider entry chord.
        let wide_entry = circuit.reduced_newton && self.private_count == 0;
        let mut entry = self.carry.take().filter(|&used| {
            chords
                && used < circuit.chord_depth
                && self.stage.k_bits == Some(k.to_bits())
                && !self.healthy_rank.is_empty()
                && self.nearby_predictor(guess, if wide_entry { 5e-3 } else { 1e-5 })
        });
        // After a fresh solve x still holds the factorization bias. A
        // memoryless bank at those exact bits has an unchanged live J,
        // even if the passive predictor or history moved.
        let unchanged = entry.is_some()
            && !self.chord
            && wide_entry
            && circuit.tral.is_none()
            && circuit.pure_osdi_transient()
            && self
                .boundary
                .iter()
                .all(|&i| guess[i].to_bits() == self.x[i].to_bits());
        self.assemble(k, history).map_err(|_| Rank)?;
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
        for (&i, v) in self.boundary.iter().zip(&mut self.xb) {
            self.x[i] = if linear_lumped { 0. } else { guess[i] };
            *v = self.x[i];
        }
        let reltol = core.tolerances[0];
        let probing = chords
            && circuit.reduced_newton
            && iteration_history.is_empty()
            && circuit.osdi_bypass_config().is_none();
        let mut frozen_norm = None;
        // Local to this stage and discarded before any live restamp.
        let mut certificate = FactorCertificate::Unavailable;
        let mut adaptive = probing
            && circuit.chord_depth == 2
            && matches!(circuit.reduced_preset, Some(ReducedPreset::Mx { .. }));
        let mut strong = 0;
        let mut frozen_failed = false;
        let mut previous_small = false;
        let mut previous_norm = 0.;
        let mut previous_step = 0.;
        let mut depth = entry.unwrap_or(0);
        let mut smooth = chords;
        let mut progress = PivotProgress::default();
        let mut stalled = 0;
        let mut wakes = w.native.as_ref().map_or(0, |n| n.tral_stats.wake_events);
        for iter in 0..100 {
            let start = Instant::now();
            if iter != 0 && !iteration_history.is_empty() {
                w.native
                    .as_ref()
                    .unwrap()
                    .pool
                    .lock()
                    .unwrap()
                    .restore(iteration_history)
                    .map_err(|e| Nonconverged.or_fatal(e))?;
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
            if entry_probe || frozen_norm.is_some() {
                if entry_probe {
                    self.scratch.probe_tolerances = None;
                }
                self.stamp_iteration(core, w, t, k, history, false)?;
                let norm = self.scaled_residual(circuit);
                let before = frozen_norm.take();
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
                            return Ok(self.finish_stage(w, iter + 1, metrics, balance, carry));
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
                        let extra = depth == 2
                            && strong == 2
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
            // Count a selective balance wake or a trust-region exit once
            // on the first stamp that incorporates the new native laws.
            let current = w.native.as_ref().map_or(0, |n| n.tral_stats.wake_events);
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
            self.chord = terminal.is_some()
                || (!refreshing
                    && eligible
                    && if iter == 0 {
                        entry.is_some()
                    } else {
                        !residual_chords
                            && depth < circuit.chord_depth
                            && norm < 0.01 * previous_norm
                    });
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
                    reltol,
                );
                if self.chord && (result.is_err() || !self.chord_accurate(k, core.tolerances)) {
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
            let alpha = if done {
                1.
            } else {
                circuit.newton_damping(&self.x, &self.y, w, false)
            };
            let clean = eligible && !w.limited && alpha == 1. && step <= 0.01;
            // A terminal or damped correction cannot seed a residual
            // probe. Avoid scanning all private blocks in those cases.
            let norm = if residual_chords
                && eligible
                && !done
                && !w.limited
                && alpha == 1.
                && (!self.chord || clean)
            {
                let scaled = self.scaled_residual(circuit);
                if !self.chord && scaled.is_finite() && scaled > 0. {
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
                    && !self.chord
                    && w.native.as_ref().is_some_and(|n| n.can_check_chord())
                {
                    certificate = FactorCertificate::Pending(self.factor_generation(k, core.gmin));
                }
                continue;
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
                std::mem::swap(&mut self.x, &mut self.y);
                continue;
            };
            self.linear_key = linear_key;
            if reuse_linear {
                metrics.reused_factor = true;
                w.sparse.linear_hits += 1;
            }
            return Ok(self.finish_stage(w, iter + 1, metrics, balance, smooth.then_some(depth)));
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
        let stamp = if reduced.chord && !matches!(endpoint, ReducedEndpoint::Frozen(_)) {
            &reduced.values
        } else {
            &reduced.factored
        };
        let y = match endpoint {
            ReducedEndpoint::Frozen(y) if reduced.fuse_charge => y,
            ReducedEndpoint::Sample(y) | ReducedEndpoint::Frozen(y) => {
                reduced.linear_charge_into(&self.core.q, y, &mut scratch.charge, w.workers)?;
                y
            }
            ReducedEndpoint::LinearChargeReady(y) => y,
        };
        // The unlimited transient flow sample also supplies the terminal
        // charges, accumulated after C_lin * y in device registration order.
        // Screen KCL while merging the unlimited native sample. With no
        // projections these are the final rows. Only inconclusive samples
        // need a second pass with row-specific floors and tangent roundoff.
        let can_screen =
            native.is_some() && self.core.groups.is_empty() && self.core.shorts.is_empty();
        if can_screen {
            scratch
                .inconclusive
                .resize_with(y.len().div_ceil(64), Default::default);
            for word in &mut scratch.inconclusive {
                *word.get_mut() = 0;
            }
        }
        let merge = can_screen
            && matches!(self.reduced_preset, Some(ReducedPreset::Mx { .. }))
            && native.is_some_and(|n| self.can_check_stage(n) && n.generation.is_some());
        let total = if merge {
            scratch.total_charge.resize(y.len(), 0.);
            scratch.total_charge.as_mut_slice()
        } else {
            &mut []
        };
        let screen = can_screen.then(|| BalanceScreen {
            history,
            k,
            atol: abstol.min(THERMAL_F_ATOL),
            reltol,
            inconclusive: &scratch.inconclusive,
        });
        let bound = self.physical_flow_into(
            t,
            y,
            DcTerms::CLEAN,
            true,
            native,
            Some(FlowRequest::Charge(
                &mut scratch.charge,
                screen.as_ref().map(|check| (check, total)),
            )),
            &mut scratch.flow,
        );
        let scratch = &w.newton_scratch;
        let native = w.native.as_deref();
        let failed = |i: usize| {
            let f = scratch.flow.r[i];
            let stored = k * (scratch.charge[i] + native.map_or(0., |n| n.q[i]));
            // A large common DC charge must not mask a current imbalance.
            // Only allow the rounding error of the history subtraction.
            let dynamic = stored - history[i];
            let residual = f + dynamic;
            let scale = scratch.flow.scale[i] + dynamic.abs();
            let roundoff = 8. * f64::EPSILON * stored.abs().max(history[i].abs());
            let tolerance = self.residual_atol(i, abstol) + reltol * scale + roundoff;
            if !scale.is_finite() || !residual.is_finite() {
                return true;
            }
            if residual.abs() <= tolerance {
                return false;
            }
            !self.differential(i)
                || w.transient_roundoff(i, y, &self.core, Some((reduced, k, stamp)))
                    .is_none_or(|floor| residual.abs() > tolerance + floor)
        };
        let balanced = if can_screen {
            !BalanceScreen::rows(&scratch.inconclusive).any(failed)
        } else {
            all_rows(y.len(), w.workers, |i| !failed(i))?
        };
        if !balanced {
            let woke = if native.is_some_and(|n| n.has_latent()) {
                let rows = if can_screen {
                    let mut rows = vec![false; y.len()];
                    for i in BalanceScreen::rows(&scratch.inconclusive) {
                        rows[i] = failed(i);
                    }
                    rows
                } else {
                    (0..y.len()).map(failed).collect()
                };
                wake_failed_rows(w.native.as_mut().unwrap(), &rows)
            } else {
                false
            };
            return Ok((None, woke));
        }
        let generation = native
            .filter(|n| self.can_check_stage(n) && !w.limited && !n.limited)
            .and_then(|n| n.generation);
        let mut balance = w.newton_scratch.take_balance(t, bound, generation);
        if merge && generation.is_some() {
            balance.total_charge = Some(std::mem::take(&mut w.newton_scratch.total_charge));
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
        let mut exact_retry = false;
        loop {
            let before = crate::profiling::Stage::Assembly
                .enter()
                .map(|_| reduced.phases());
            if before.is_some() {
                let profile = w.reduced_profile.get_or_insert_with(Default::default);
                if !exact_retry {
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
            if let Some(before) = before {
                let p = w.reduced_profile.as_mut().unwrap();
                p.record_phases(before, reduced.phases());
                p.pending = true;
                p.active |= result.is_ok();
            }
            match result {
                Ok(stage) => {
                    // Checkpoints omit the fallback decision. A successful
                    // exact retry must leave the next stage cold on both paths.
                    if !exact_retry {
                        w.reduced = Some(reduced);
                        if sparse_history {
                            w.reduced_entry_image = rollback;
                        }
                    }
                    return Ok(Some(stage));
                }
                Err(cause) => {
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
                            ReducedFailure::Fatal(_) => unreachable!(),
                        }
                    }
                    w.timing.condense_fallbacks += 1;
                    // Retry the original stage once with all boundary stamps.
                    // Discard every symbolic slot, chord and rank memo together.
                    if !reduced.dropped_caps.is_empty() {
                        if let Ok(exact) =
                            ReducedNewton::build_tangent(self, w.workers, &w.matrix, false)
                        {
                            reduced = Box::new(exact);
                            exact_retry = true;
                            continue;
                        }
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
struct BalanceScreen<'a> {
    reltol: f64,
    history: &'a [f64],
    k: f64,
    atol: f64,
    inconclusive: &'a [std::sync::atomic::AtomicU64],
}

impl BalanceScreen<'_> {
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
    Charge(
        &'a mut [f64],
        Option<(&'a BalanceScreen<'a>, &'a mut [f64])>,
    ),
    Defect(&'a [bool], &'a mut [f64]),
    Prepared(&'a [PreparedDevice], &'a mut [f64], usize),
    QpAc(&'a [f64], &'a mut [f64]),
    Jump(&'a [f64]),
}

// Lazily sized, private to a Newton workspace. The accepted continuation
// seed stays live until its replacement has passed all convergence checks.
#[derive(Default, Debug)]
struct NewtonScratch {
    dc_dense: DenseScratch,
    inconclusive: Vec<std::sync::atomic::AtomicU64>,
    total_charge: Vec<f64>,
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
    // Native DC line search retains F(x), jump checks retain row tolerances.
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
            flow: FlowScratch {
                local: Vec::with_capacity(m),
                out: LocalStamp::with_capacity(m),
                ..Default::default()
            },
            ..Default::default()
        }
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
            self.total_charge = total;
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
    total: &mut [f64],
    visit: impl Fn(usize, &mut [f64], &mut [f64], &mut [f64], &mut [f64]) + Sync,
) {
    use crate::linear::{parallel_jobs, workers_for, CHUNK_ROWS};
    let lanes = workers_for(workers, r.len(), CHUNK_ROWS);
    if lanes == 1 {
        visit(0, r, scale, &mut tails.0, total);
        return;
    }
    let mut low = tails.0.chunks_mut(CHUNK_ROWS);
    let mut totals = total.chunks_mut(CHUNK_ROWS);
    let jobs = r
        .chunks_mut(CHUNK_ROWS)
        .zip(scale.chunks_mut(CHUNK_ROWS))
        .enumerate()
        .map(|(chunk, (r, scale))| {
            (
                chunk * CHUNK_ROWS,
                r,
                scale,
                low.next().unwrap_or_default(),
                totals.next().unwrap_or_default(),
            )
        });
    parallel_jobs(jobs, lanes, |(start, r, scale, low, total)| {
        visit(start, r, scale, low, total);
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
            }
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
            pattern.freeze();
            pattern
        };
        let mut base = vec![0.; pattern.nnz()];
        for &i in &differential {
            for &(j, q) in core.q.lin.row(i) {
                base[pattern.slot(i, j)] = q;
            }
        }
        let mut moves = Vec::with_capacity(rows.iter().map(|&(i, _)| g.row(i).len()).sum());
        for (i, d) in rows {
            for src in g.row_slots(i) {
                moves.push((pattern.slot(d, g.column_at(src)), src));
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
            differential,
            summed,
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
    }
    fn stamp(&mut self, g: &[(usize, f64)], rhs: &mut [f64], q: &[f64]) {
        self.stamp_matrix(g, 1.);
        for &i in &self.differential {
            rhs[i] = q[i];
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
            flags: Default::default(),
            local: Vec::with_capacity(nodes.len()),
            out: LocalStamp::with_capacity(nodes.len()),
            jf: slots(nodes, a),
            jq: slots(&rows, a),
            jump_jq,
            rows,
            jump_rows,
        }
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

// Owned by the Newton solution. A retry, midpoint solve or shared workspace
// cannot accidentally associate these values with a different state vector.
struct VerifiedBalance {
    time: f64,
    builtin_charge: Vec<f64>,
    total_charge: Option<Vec<f64>>,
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

#[derive(Debug, Default)]
pub(crate) struct EndpointSample {
    storage: crate::integrate::HistoryRing<4>,
    pub(crate) native: Option<crate::integrate::NativeImage>,
    pub(crate) charge: Vec<f64>,
    pub(crate) flow: Vec<f64>,
    pub(crate) bound_step: f64,
    // Only native models have a separate device-local LTE stencil.
    pub(crate) native_truncation: Option<Arc<[f64]>>,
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
    compare_entry_columns: bool,
    condense: Option<Box<condense::State>>,
    reduced: Option<Box<ReducedNewton>>,
    reduced_ineligible: Option<&'static str>,
    reduced_profile: Option<Box<ReducedProfile>>,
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
    #[cfg(test)]
    full_newton: bool,
    #[cfg(test)]
    chords: chord_depth::Counts,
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
        let pn: Vec<_> = core.diodes.iter().map(|d| stencil(d.p, d.n, d.n)).collect();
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
                    if dev.0.resist_entry(r, c) {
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
}

impl Workspace {
    fn prepare_reduced(&mut self, circuit: &Circuit) -> bool {
        if self.reduced.is_none() && self.reduced_ineligible.is_none() {
            match ReducedNewton::build(circuit, self.workers, &self.matrix) {
                Ok(plan) => self.reduced = Some(Box::new(plan)),
                Err(reason) => self.reduced_ineligible = Some(reason),
            }
        }
        self.reduced.is_some()
    }

    fn reset_reduced(&mut self) {
        self.reduced = None;
        self.reduced_ineligible = None;
        self.reduced_entry_image = None;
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
        let rc = RcStamp::bind(&pattern, g, q);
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
            compare_entry_columns: false,
            stage_tangent: None,
            tral_active: false,
            chord_anchors: None,
            condense: None,
            reduced: None,
            reduced_ineligible: None,
            reduced_profile: None,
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
            dc_scratch: None,
            newton_scratch: NewtonScratch::new(core),
            floating_groups: Vec::new(),
            sparse: FactorCaches::default(),
            lu_calls: (0, 0),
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
    fn prepare_fused(&mut self, core: &Core) {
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
            ));
        }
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
    fn evaluate_devices(&mut self, core: &Core, t: f64, x: &[f64], workers: usize) -> Result<()> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _phase = crate::profiling::Phase::Eval.enter();
        let mode = self.mode;
        let group = &core.mos1_group;
        if group.len() < 4 {
            crate::linear::parallel(&mut self.prepared, workers, 128, |i, d| {
                d.flags = evaluate(&*core.devices[i].0, t, x, mode, &mut d.local, &mut d.out);
                Ok(())
            })?;
            return Ok(());
        }
        // Keep even large mixed netlists in the pool's inline job array.
        // Round up to whole quads so contiguous MOS runs stay packed.
        let chunk = self
            .prepared
            .len()
            .div_ceil(crate::linear::INLINE_JOBS)
            .next_multiple_of(4)
            .max(128);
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
                        d.flags = evaluate(
                            &*core.devices[start + cursor + j].0,
                            t,
                            x,
                            mode,
                            &mut d.local,
                            &mut d.out,
                        );
                    }
                    cursor = i + 1;
                }
                let mut lane = 0;
                let mut stamps = part.get_disjoint_mut(indices).unwrap().map(|d| {
                    let m = batch[lane].1.as_ref();
                    lane += 1;
                    let bias = m.terminals.map(|node| voltage(x, node));
                    d.local.clear();
                    d.local.extend(bias);
                    d.flags = Default::default();
                    (m, bias, &mut d.out)
                });
                Mos1::evaluate_batch(&mut stamps, mode.analysis == Analysis::Tran);
            }
            for (j, d) in part[cursor..].iter_mut().enumerate() {
                d.flags = evaluate(
                    &*core.devices[start + cursor + j].0,
                    t,
                    x,
                    mode,
                    &mut d.local,
                    &mut d.out,
                );
            }
        })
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
        let delta = form == StampForm::Delta;
        let _assembly = crate::profiling::Stage::Assembly.enter();
        let perturb = eq.perturb();
        self.limited = false;
        let projected = self.stamp_sources(circuit, t, eq);
        // With fixed linear devices only the Q slots change between stages.
        // Weak identities survive address reuse and distinguish rollback states.
        // The same drive identity can be queried at earlier times during replay.
        let fixed_norton_g = circuit
            .norton_drives
            .iter()
            .all(|r| r.from.0 == r.target.0 || t >= r.end);
        // The extra DC current constraints must never enter a cached G
        // image or a direct CSC stamp shared with dynamic analyses.
        let constrain_currents = matches!(eq, Equation::Dc(_))
            && form != StampForm::Raw
            && !circuit.core.dc_chords.is_empty();
        let cacheable = fixed_norton_g && !constrain_currents;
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
            for (v, &base) in entries.iter_mut().zip(&self.rc.base) {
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
                // Static RC networks already have G bound. Only mutable
                // conductances can change the base for a later stage.
                if self.frozen_linear.is_empty()
                    && (!self.switches.is_empty()
                        || !self.drivers.is_empty()
                        || !self.norton_stamps.is_empty())
                {
                    for (&slot, (g, _)) in self.rc.slots.iter().zip(&mut self.rc.gc) {
                        *g = entries[slot].1;
                    }
                }
            }
        }
        let devices = &circuit.core.devices;
        if !devices.is_empty() {
            let workers = if matches!(eq, Equation::Transient(..)) {
                self.workers
            } else {
                1
            };
            if let Err(e) = self.evaluate_devices(&circuit.core, t, x, workers) {
                self.native_error = Some(e);
                return;
            }
        }
        if self.direct_csc && self.constant_devices.is_some() {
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
        if delta {
            for &(i, j, slot) in &self.linear_terms {
                self.rhs[i] -= entries[slot].1 * x[j];
            }
        }
        for (d, slots) in circuit.core.diodes.iter().zip(&self.diodes) {
            let v = voltage(x, d.p) - voltage(x, d.n);
            let (_, i, g) = d.tangent(v);
            let offset = if delta { -i } else { g * v - i };
            slots.add(entries, g);
            inject(&mut self.rhs, d.p, offset);
            inject(&mut self.rhs, d.n, -offset);
        }
        #[cfg(any(test, feature = "profiling-counters"))]
        let scatter = (!devices.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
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
        #[cfg(any(test, feature = "profiling-counters"))]
        drop(scatter);
        if let Some(native) = &mut self.native {
            let gmin = circuit.core.gmin;
            let form = match (delta, eq) {
                (true, Equation::Transient(k, _)) if self.shorts.is_empty() => {
                    osdi::StampForm::TransientDelta(k)
                }
                (true, _) => osdi::StampForm::Delta,
                (false, Equation::Differentiated(_)) => osdi::StampForm::Split,
                _ => osdi::StampForm::Absolute,
            };
            let result = match arenas {
                Some(pool) => native.eval_stamp(
                    t,
                    x,
                    self.mode.with_sources(perturb),
                    gmin,
                    true,
                    pool,
                    form,
                ),
                None => native.eval(t, x, self.mode.with_sources(perturb), gmin, true),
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
                self.projection.stamp(entries, &mut self.rhs, q.charge);
                if delta {
                    for &i in &self.projection.differential {
                        circuit.core.q.subtract_linear(i, x, 1., &mut self.rhs[i]);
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
                // Both TR-BDF2 stages use the same coefficient. For a new
                // coefficient always start from G, never a rounded G + kC.
                let fixed = linear_stage && self.constant_devices.is_some();
                let stamp = if fixed && previous == Some(c.to_bits()) {
                    Ok(())
                } else if fixed {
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
                if c != 0. {
                    #[cfg(any(test, feature = "profiling-counters"))]
                    let _scatter =
                        (!devices.is_empty()).then(|| crate::profiling::Phase::Scatter.enter());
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
    fn transient_roundoff(
        &self,
        row: usize,
        bias: &[f64],
        core: &Core,
        reduced: Option<(&ReducedNewton, f64, &[f64])>,
    ) -> Option<f64> {
        let mut magnitude = [0.0_f64; 3];
        let mut slope = [0.; 3];
        let pattern = self.matrix.row(row);
        if let Some(entries) = reduced.and_then(|(plan, k, _)| plan.physical_row(core, k, row)) {
            for (&(col, _), (group, value)) in pattern.iter().zip(entries) {
                if value != 0. {
                    magnitude[group] = magnitude[group].max(bias[col].abs());
                    slope[group] += value.abs();
                }
            }
        } else {
            let slots = self.matrix.row_slots(row);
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
            native.eval_stamp(
                t,
                x,
                self.mode,
                core.gmin,
                JACOBIAN,
                arenas,
                osdi::StampForm::TransientDelta(k),
            )?;
        }
        let plan = self.delta_plan.get_or_insert_with(|| {
            osdi::LinearDeltaPlan::new(native, &self.linear_terms, &self.rc)
        });
        native.delta_system::<JACOBIAN>(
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
            self.evaluate_devices(&circuit.core, t, x, self.workers)?;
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
        let policy = if self.fast_solve {
            RankPolicy::InteriorNewton
        } else {
            RankPolicy::Strict
        };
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

    // Estimate the charge defect with the last direct tangent, even for a
    // partially latent circuit. Never apply this correction to the candidate.
    // None means there was no matching tangent and no solve to count.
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
        let native = self.native.as_ref().unwrap();
        for (i, rhs) in self.rhs.iter_mut().enumerate() {
            let stored = k * (sample.builtin_charge[i] + native.q[i]);
            *rhs = history.get(i).copied().unwrap_or(0.) - stored - sample.flow[i];
        }
        let mut delta = self.newton_scratch.take_iterate();
        // Only fast solves may reuse the interior policy for this estimate.
        let policy = if self.fast_solve {
            RankPolicy::InteriorNewton
        } else {
            RankPolicy::Strict
        };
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
                let failed: Vec<_> = (0..y.len()).map(|i| !passes(i)).collect();
                wake_failed_rows(native, &failed);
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
        let mut policy = eq.rank_policy(nonlinear, self.fast_solve && self.direct_csc, iteration);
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
            self.condense = None;
        }
        // Positive transient coefficients always use the same frozen
        // pattern (including the floating-row projection). Keep linear
        // numeric matching separate from nonlinear symbolic matching.
        let linear_sparse = !nonlinear
            && matches!(eq, Equation::Transient(k, _) if k > 0.)
            && lu_mode == crate::SparseLuMode::CrossStageRefactor
            && (a.dim() > DENSE_MAX || matches!(plan, Backend::Sparse))
            && !requires_numeric_dispatch(plan, a);
        let sparse = self.use_cached_sparse(a, plan, nonlinear, jump);
        let refresh_linear = linear_sparse && self.sparse.take_linear_refresh();
        let cache = &mut self.sparse.sparse[usize::from(jump)];
        // On the first iteration re-run dispatch for patterns where the star
        // or Schur decision depends on numerical values. A speculative solve
        // may previously have selected a sparse fallback for the same pattern.
        let dispatch_again = sparse && iter == 0 && requires_numeric_dispatch(plan, a);
        // A dense retry can promote the normal pattern mid-stage. Like a
        // new jump pattern, it needs symbolic analysis and fresh pivots.
        let new_pattern = cache.is_none();
        if sparse && (jump || new_pattern) && !requires_numeric_dispatch(plan, a) {
            CachedNewtonLu::prepare(cache, a, plan, self.workers, &Default::default())?;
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
                        .solve_csc(a, values, &self.rhs, self.workers, &mut y, policy)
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
                self.sparse.full_direct_solved = csc.is_some() && result.is_ok();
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
        if let Some(mut previous) = self.sparse.linear_lu.take() {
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
                    self.sparse.linear_lu = Some(previous);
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
            }));
        } else if cache_linear && !solution.1.sparse_fallback {
            self.sparse.linear_lu = Some(Box::new(CachedLinearLu {
                values: fact
                    .sparse_numeric()
                    .is_none()
                    .then(|| a.value_bits().collect()),
                workers: self.workers,
                lu: CachedNewtonLu {
                    factorization: factors.take().unwrap(),
                    backend: plan.clone(),
                    frozen_pattern: false,
                },
            }));
        } else if nonlinear && dense_retry && !driven && !requires_numeric_dispatch(plan, a) {
            // The retry scales by this stamp's values. Prepare the same
            // unit-scaled symbolic plan as a restart on the next iteration.
            *factors = None;
            *cache = None;
        } else if linear_sparse || sparse || (nonlinear && dense_retry) {
            let mut fact = factors.take().unwrap();
            // The fallback belongs to this solve, not to future refactors.
            if dense_retry && !driven {
                fact.metrics.sparse_fallback = false;
            }
            *cache = if fact.sparse_numeric().is_some() {
                Some(CachedNewtonLu {
                    factorization: fact,
                    backend: plan.clone(),
                    frozen_pattern: linear_sparse,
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
    pub(crate) fn extrapolation_ratio(
        &self,
        mut ratio: f64,
        change: impl Fn(usize) -> f64 + Copy,
    ) -> f64 {
        for layout in self.core.layouts.iter() {
            let dv = layout.voltage_excursion(change, &self.core.thermal);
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
            for (y, &x) in guess.iter_mut().zip(base) {
                *y = x + ratio * (*y - x);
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
        guess.clear();
        guess.extend(base.iter().zip(prior).map(|(a, b)| a + ratio * (a - b)));
    }

    #[inline]
    pub(crate) fn state_atol(&self, row: usize, electrical: f64) -> f64 {
        if self.core.thermal[row] {
            THERMAL_X_ATOL
        } else {
            electrical
        }
    }
    // Storage Jacobian columns may differentiate flux with respect to a
    // branch current (including mutual inductance), not a node voltage.
    #[inline]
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
        // Inductor branches are allocated in row order. Their flux rate
        // is a voltage, even though the state used in dQ/dx is a current.
        if self
            .core
            .inductors
            .binary_search_by_key(&row, |&(_, _, b, _)| b.0)
            .is_ok()
        {
            self.core.flux_rate_atol
        } else {
            self.residual_atol(row, self.current_tolerance())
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
            let tol = &mut Arc::make_mut(&mut self.core).tolerances;
            for (v, limit) in tol.iter_mut().zip([1e-8, 1e-16, 1e-12]) {
                *v = v.min(limit);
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
        let row = if r.abs() <= 1e-6 {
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
    /// solver workspace. Only the builder's scalar R/C records prove a constant
    /// law. A controlled source can look exactly like a resistor in G, and a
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
        &self.core.caps
    }

    fn bias_jacobians(
        &self,
        t: f64,
        x: &[f64],
        analysis: Analysis,
        private_scale: Option<&mut [Option<f64>]>,
        ac_delays: Option<&mut Vec<(usize, usize, f64)>>,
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
        Ok((
            w.matrix.clone(),
            dynamic_charge.unwrap_or_else(|| {
                self.total_capacitance(
                    t,
                    x,
                    w.native.as_ref(),
                    prepared,
                    &[],
                    &mut w.newton_scratch.flow,
                )
            }),
        ))
    }
    pub fn newton_timing(&self) -> NewtonTiming {
        let mut w = self.workspace.lock().unwrap();
        // The CLI samples cumulative Newton counts twice after the timed
        // transient. Publish the measured interval only on the first read.
        #[cfg(any(test, feature = "profiling-counters"))]
        let full_phases = w.condense.as_ref().map(|state| state.phase_stats);
        #[cfg(not(any(test, feature = "profiling-counters")))]
        let full_phases = None;
        if let Some(profile) = &mut w.reduced_profile {
            profile.report(full_phases);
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
        self.stateful().then(|| {
            let w = self.workspace.lock().unwrap();
            let mut pool = w.native.as_ref().unwrap().pool.lock().unwrap();
            pool.workers = w.workers;
            pool.native_snapshot()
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
            return Err(error(format!(
                "transient initialization: {} has no capacitance or algebraic equation",
                self.diagnostic_row_name(i)
            )));
        }
        Ok(())
    }
    /// Select the reduced transient policy before initialization or restart.
    pub fn set_reduced_preset(&mut self, preset: Option<ReducedPreset>) {
        self.reduced_preset = preset;
    }

    /// Keep operating-point continuation at the default accuracy when the
    /// transient preset relaxes Newton and LTE tolerances.
    pub fn tighten_initial_dc(&mut self) {
        self.tight_initial_dc = true;
    }

    pub(crate) fn initial_dc(
        &mut self,
        guess: &[f64],
        cold_init: bool,
        backend: &Backend,
    ) -> Result<Vec<f64>> {
        self.active_clamps = self.initial_dc_clamps()?;
        let transient = self.core.tolerances[0];
        let tighten = self.tight_initial_dc && transient > 1e-4;
        if tighten {
            Arc::make_mut(&mut self.core).tolerances[0] = 1e-4;
        }
        let result = self.dc_op_with_terms(
            0.,
            guess,
            backend,
            DcTerms {
                cold_init,
                clamp_ic: !self.dc_clamps().is_empty(),
                waveform_bias: true,
                ..DcTerms::CLEAN
            },
        );
        if tighten {
            Arc::make_mut(&mut self.core).tolerances[0] = transient;
        }
        result
    }
    /// Resolved overrides in the same order used to initialize stored charge.
    pub fn capacitor_ics(&self) -> &[CapacitorIc] {
        &self.core.capacitor_ic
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

    /// Seed private OSDI rows from their held terminal voltages. Keep the
    /// changed instance indices for diagnostics if the global jump fails.
    pub(crate) fn uic_state(
        &self,
        warnings: &mut Vec<(usize, &'static str)>,
    ) -> Result<(Vec<f64>, Vec<usize>)> {
        let mut x = self.initial();
        let core = &self.core;
        if core.layouts.is_empty() || x.iter().all(|&v| v == 0.) {
            return Ok((x, Vec::new()));
        }
        let mut fixed = core.thermal[..x.len()].to_vec();
        for n in &core.ic_nodes {
            fixed[n.0] = true;
        }
        self.seed_uic_supplies(&mut x, &mut fixed)?;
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

    pub(crate) fn has_meyer_gates(&self) -> bool {
        self.core
            .sens_devices
            .ordinary()
            .iter()
            .any(|(_, d)| matches!(d, sens::Device::Mos1(_, Some(_), ..)))
    }

    pub(crate) fn meyer_start(&self, x: &[f64]) -> Result<(Self, Vec<f64>)> {
        // The first Newton tangent needs the driven gate bias, especially
        // for a common source node with no independent storage. Only the
        // guess sees these voltages. History still uses the declared IC.
        let mut guess = x.to_vec();
        self.seed_uic_supplies(&mut guess, &mut vec![false; x.len()])?;
        let mut start = self.clone();
        let core = &mut Arc::make_mut(&mut start.core).laws;
        for (_, d) in core.sens_devices.ordinary() {
            if let sens::Device::Mos1(_, Some(gate), ..) = d {
                core.devices[gate.index] = Device(Arc::new(gate.at_start(x)));
                core.damping_devices.push(gate.index);
            }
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
        Ok(q)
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
    /// (including PWL) change only the RHS. R/L/C and linear controlled
    /// sources are already bound into G and C. Only the built-in K law
    /// can contribute a device callback with a known fixed Jacobian.
    pub fn is_purely_linear_for_lu_reuse(&self) -> bool {
        let c = &self.core;
        // Never infer constancy from a DeviceEval's nonlinear flags. Even
        // a memoryless model can change its derivatives with time or bias.
        !c.traits.nl_static
            && !c.traits.osdi
            && !c.has_behavioral_sources
            && !c.stateful
            && c.devices.len() == c.mutual_count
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
            self.core.q.map_linear(x, w.workers, out, |i, q| {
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
                        finite_sample(&dst.r)?;
                    }
                }
                // A verified MX balance has already rounded and checked
                // each total. The requested flow was transferred above.
                if let Some(total) = b.total_charge.as_ref().filter(|_| verified) {
                    debug_assert!(flow.is_none());
                    for (i, (dst, &value)) in out.iter_mut().zip(total).enumerate() {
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
        let charge = &mut sample.charge;
        if let Some(mut b) = balance {
            // Return the preceding trial's allocations to Newton for the next
            // balance check, even if this candidate later fails the LTE test.
            std::mem::swap(&mut sample.flow, &mut b.flow);
            sample.bound_step = b.bound_step;
            if let Some(total) = &mut b.total_charge {
                // A current native generation and successful physical screen
                // certify finite total charge and flow. Preserve the separate
                // built-in and device-local LTE samples in registration order.
                std::mem::swap(charge, total);
                sample.native_truncation = storage.then(|| {
                    let local = &w.native.as_ref().unwrap().local_charge;
                    sample.storage.write(charge.len() + local.len(), |out| {
                        let (builtin, rest) = out.split_at_mut(charge.len());
                        builtin.copy_from_slice(&b.builtin_charge);
                        rest.copy_from_slice(local);
                    })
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
            std::mem::swap(charge, &mut b.builtin_charge);
            w.newton_scratch.recycle_balance(b);
        } else {
            self.core.q.linear_into(x, w.workers, charge)?;
            if w.native.is_none() && self.core.devices.is_empty() {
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
                    Some(FlowRequest::Charge(charge, None)),
                    flow,
                );
                std::mem::swap(&mut sample.flow, &mut flow.r);
            }
        }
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
        self.core.q.linear_into(x, workers, q)?;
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
                    (law.row, p, n)
                });
            for (row, p, n) in sources.chain(self.ideal_jumpers()) {
                let [p, n] = [p, n].map(|pin| self.residual_row(pin));
                if p != GROUND && n != GROUND {
                    sets.join(p.0, n.0);
                }
                branches.push((row, p.min(n)));
            }
            for j in 0..dim {
                if self.device_storage(j) {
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
            for (row, pin) in branches {
                driven[row.0] = pin != GROUND && sets.root(pin.0) == dim;
            }
            driven
        })[i]
    }
    fn voltage_source_roundoff(&self, w: &Workspace, i: usize, y: &[f64]) -> Option<f64> {
        self.voltage_source_pins(i)?
            .into_iter()
            .filter(|&row| row != GROUND && self.differential(row.0))
            .filter_map(|row| w.transient_roundoff(row.0, y, &self.core, None))
            .reduce(f64::max)
    }
    #[inline]
    pub(crate) fn differential(&self, i: usize) -> bool {
        !self.core.q.pat.row_is_empty(i)
    }
    // A capacitor returned through a grounded ammeter still has only one
    // moving plate. Only a changing second voltage can feed through into Q.
    #[inline]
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
        self.core.plans.history_lte.get_or_init(|| HistoryLte {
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
    // A local RC estimate is meaningful for a grounded linear storage row.
    // Coupled plates and device charge need the full trial solution.
    pub(crate) fn startup_rc(&self, i: usize) -> Option<(f64, f64)> {
        if self.core.q.kind[i] != StorageKind::Linear || self.core.q.pat.row(i).len() != 1 {
            return None;
        }
        let cap = self.linear_capacitance(i)?;
        let g = self.core.g.get(i, i);
        (cap > 0. && g > 0.).then(|| (cap, cap / g))
    }
    pub(crate) fn history_capacitors(&self) -> &[(Node, Node, f64)] {
        self.core
            .q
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
    pub(crate) fn has_storage(&self) -> bool {
        self.core.storage_rows.contains(&true)
    }

    pub(crate) fn has_charge_storage(&self, i: usize) -> bool {
        self.core.storage_rows[i]
    }
    pub(crate) fn trap_storage(&self, i: usize) -> bool {
        self.has_charge_storage(i) || self.core.native_storage[i]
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
            w.native.as_ref(),
            None,
            &[],
            &mut w.newton_scratch.flow,
        ))
    }
    fn total_capacitance(
        &self,
        t: f64,
        x: &[f64],
        native: Option<&WorkspaceNative>,
        prepared: Option<&[PreparedDevice]>,
        knees: &[ChargeKnee],
        scratch: &mut FlowScratch,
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
        self.core
            .sources
            .iter()
            .filter_map(|(_, _, source)| match source {
                Source::Analytic(wave) => Some(wave),
                _ => None,
            })
    }
    // A forcing-only continuation keeps the accepted charge and native
    // history. Its matrix pattern is unchanged, but cached source metadata
    // and the checkpoint fingerprint belong to the previous forcing.
    fn edit_sources(&mut self) -> &mut [(Node, Node, Source)] {
        let core = Arc::make_mut(&mut self.core);
        core.plans.checkpoint_key.take();
        core.plans.prescribed_plates.take();
        core.plans.capacitive_drives.take();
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

    fn forcing_repeats(&self, start: f64, period: f64) -> bool {
        let independent = self.core.sources.iter().all(|(_, _, s)| s.repeats(start, period));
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
    // Mutual flux is a device charge on branch currents. It does not
    // make the nodal capacitance nonlinear at a voltage source corner.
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
        for i in 0..dim {
            if self.differential(i) {
                pending.push(i);
                while let Some(node) = pending.pop() {
                    let root = sets.root(node);
                    if let Some(inputs) = controls.remove(&root) {
                        pending.extend(inputs);
                    }
                    sets.join(dim, root);
                }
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
        self.core
            .sources
            .iter()
            .map(|(_, _, source)| match source {
                Source::Pwl(points) | Source::RepeatingPwl(RepeatingPwl { points, .. }) => points
                    .windows(2)
                    .map(|w| w[1].0 - w[0].0)
                    .filter(|width| *width > 0.)
                    .fold(f64::INFINITY, f64::min),
                Source::Pulse(p) => [p.rise, p.width, p.fall, p.period - p.active_duration()]
                    .into_iter()
                    .filter(|width| *width > 0.)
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
                    Source::Pulse(p) if p.lo != p.hi => {
                        // Even a triangular pulse has a third harmonic. Keep it
                        // inside the verified band of the segmented line so it
                        // cannot coincide with the first Bragg reflection.
                        pulse_band = pulse_band.max(3. / p.period);
                        p.period.recip()
                    }
                    Source::Analytic(w) => w.transient_bandwidth(),
                    _ => 0.,
                };
                hz = hz.max(rate).max(0.35 / source.min_edge_time_before(f64::INFINITY));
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
        // The channel substeps resolve all incoming boundaries. Also
        // resolve the shortest driven pulse at the external ports, on
        // every subsequent reflection and on fixed as well as adaptive grids.
        let delay_limit = if self.channels.iter().any(|c| c.needs_delay_resolution()) {
            self.min_source_interval() / 16.
        } else {
            f64::INFINITY
        };
        self.analytic_sources()
            .map(crate::AnalyticWaveform::max_step)
            .chain([delay_limit])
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
            source_limit: SourceLimit::IncomingOnset(td),
            ..self.clone()
        })
    }

    // The exact PWL endpoint belongs to the incoming interval. Only the
    // projection launching the next interval needs the repeat level.
    pub(crate) fn after_pwl_jump(&self, t: f64) -> Option<Self> {
        (self.core.has_periodic_source && self.core.sources.iter().any(|(_, _, source)| {
            matches!(source, Source::RepeatingPwl(p) if p.reset_level(t).is_some())
        })).then(|| Self {
            source_limit: SourceLimit::OutgoingPwl(t),
            ..self.clone()
        })
    }

    fn source_value(&self, terms: DcTerms, index: usize, t: f64, tran: bool) -> f64 {
        match self.source_limit {
            SourceLimit::IncomingOnset(td) if t >= td => {
                // Interpolate up to the first knot at the edge. Normal
                // evaluation selects the last knot for the outgoing state.
                match &self.core.sources[index].2 {
                    Source::Analytic(w) if w.onset_jump() == Some(td) => return 0.,
                    Source::Pulse(p) => {
                        // The first coincident knot retains the incoming level
                        // even if the period truncates the rise or fall.
                        let points = p.points(td.next_down());
                        if points[4].0 == td {
                            let i = points.partition_point(|&(time, _)| time < td);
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
            SourceLimit::OutgoingPwl(start) if t == start => {
                if let Source::RepeatingPwl(p) = &self.core.sources[index].2 {
                    if let Some(level) = p.reset_level(t) {
                        return level * terms.alpha;
                    }
                }
            }
            _ => (),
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
        if latest <= corner
            || !self.core.has_periodic_source
            || self.next_source_break(corner).is_none_or(|t| t > latest)
        {
            return corner;
        }
        let start = corner.next_down();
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
        let (r, bound) = if self.traits().osdi || !self.core.devices.is_empty() {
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
    pub(crate) fn flow_into(&self, t: f64, x: &[f64], flow: &mut FlowScratch) -> Result<f64> {
        let bound = if self.traits().osdi || !self.core.devices.is_empty() {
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
            terms.cold_init = false;
            for _ in 0..32 {
                if !c.update_switches(&x) {
                    return Ok(x);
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
            *qi = self.core.q.linear_row(i, x);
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
            tails,
            local,
            out,
        } = scratch;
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
        let (mask, mut charge, jump, linear) = match request {
            Some(FlowRequest::Charge(q, check)) => {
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
            Some(FlowRequest::Jump(current)) => (None, None, Some(current), x),
            None => (None, None, None, x),
        };
        let selected = |row: Node| mask.is_none_or(|m| m.get(row.0) == Some(&true));
        let workers =
            crate::linear::linear_workers(workers, n.max(self.core.linear_branches.len()));
        let parallel = workers_for(workers, n, CHUNK_ROWS) > 1 && self.core.shorts.is_empty();
        if parallel {
            // A branch crossing chunks appears once on each side. Visit
            // both pins in card order, even when they share the same row.
            let branches = &self.core.linear_branches;
            let chunks = self.core.plans.flow_branches.get_or_init(|| {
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
            });
            flow_chunks(
                r,
                scale,
                tails,
                workers,
                &mut [],
                |start, r, scale, low, _| {
                    r.fill(0.);
                    scale.fill(0.);
                    low.fill(0.);
                    for &index in &chunks[start / CHUNK_ROWS] {
                        let (p, neg, c, d, g) = branches[index];
                        let current = g * (voltage(linear, c) - voltage(linear, d));
                        for (pin, value) in [(p, current), (neg, -current)] {
                            let i = pin.0.wrapping_sub(start);
                            if i < r.len() && selected(pin) {
                                InjectionTails::add_row(r, low, i, value);
                                scale[i] += value.abs();
                            }
                        }
                    }
                },
            );
        } else {
            r.fill(0.);
            scale.fill(0.);
            tails.0.fill(0.);
        }
        let mut add = |row: Node, v: f64| {
            let i = self.core.representative(row);
            if !selected(i) {
                return;
            }
            tails.add(r, i, v);
            inject(scale, i, v.abs());
        };
        if !parallel {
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
            let (_, current, _) = d.tangent(v);
            add(d.p, current);
            add(d.n, -current);
        }
        for (index, dev) in self.core.devices.iter().enumerate() {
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
            let (screen, total) =
                screen.map_or((None, &mut [][..]), |(check, total)| (Some(check), total));
            flow_chunks(
                r,
                scale,
                tails,
                workers,
                total,
                |start, r, scale, low, total| {
                    if let (Some(native), Some(check)) = (native, screen) {
                        debug_assert!(low.is_empty());
                        // Bind the contiguous portions once per chunk. Keep
                        // per-row addition and KCL subtraction in card order.
                        let end = start + r.len();
                        let q = &charge.as_deref().unwrap()[start..end];
                        let extra = &native.q[start..end];
                        let current = &native.f[start..end];
                        let magnitude = &native.current_scale[start..end];
                        let history = &check.history[start..end];
                        for (i, (f, s)) in r.iter_mut().zip(scale).enumerate() {
                            *f += current[i];
                            *s += magnitude[i];
                            let charge = q[i] + extra[i];
                            if !total.is_empty() {
                                total[i] = charge;
                            }
                            let stored = check.k * charge;
                            let dynamic = stored - history[i];
                            let scale = *s + dynamic.abs();
                            let residual = *f + dynamic;
                            let roundoff = 8. * f64::EPSILON * stored.abs().max(history[i].abs());
                            if !(scale.is_finite()
                                & residual.is_finite()
                                & (residual.abs() <= check.atol + check.reltol * scale + roundoff))
                            {
                                let j = start + i;
                                check.inconclusive[j / 64]
                                    .fetch_or(1 << (j % 64), std::sync::atomic::Ordering::Relaxed);
                            }
                        }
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
                    } else {
                        for (sum, tail) in r.iter_mut().zip(low) {
                            *sum += *tail;
                        }
                    }
                },
            );
        }
        if jump.is_some() {
            tails.project(r, &self.core.groups);
            for group in &self.core.groups {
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
            let stamp = |w: &mut Workspace, bias: &[f64], delta: bool| {
                let _assembly = crate::profiling::Stage::Assembly.enter();
                w.rhs.copy_from_slice(&source[..n]);
                let entries = w.matrix.entries_mut();
                entries.copy_from_slice(&w.frozen_linear);
                if delta {
                    for &(i, j, slot) in &w.linear_terms {
                        w.rhs[i] -= entries[slot].1 * bias[j];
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
        if self.reduced_newton && !matches!(backend, Backend::Schur { .. }) {
            if let Some(stage) = self.reduced_stage(t, guess, c, history)? {
                *factors = None;
                return Ok(stage);
            }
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
            profile.fallbacks.rank += linear_fallbacks;
            profile.pending = true;
            profile.reason = Some(reason);
            profile.record_activity(&before, &after, false);
        }
        result
    }
    pub(crate) fn arm_stage_tangent(&self) {
        if self.chord_depth > 1 {
            if let Some(c) = &mut self.workspace.lock().unwrap().stage_tangent {
                c.armed = true;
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

    pub(crate) fn reset_entry_gate(&self) {
        if self.chord_depth > 1 {
            if let Some(tangent) = &mut self.workspace.lock().unwrap().stage_tangent {
                tangent.gate = EntryGate::default();
            }
        } else if self.reduced_newton {
            // At depth one the integrator does not clear tangents on
            // snapshot capture. Keep reduced reuse within a single step.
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
        w.floating_groups.clear();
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
        let carried = w.stage_tangent.take().filter(|c| c.armed);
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
        let linear_key = w.prepare_linear_stage(self, eq, plan);
        let mutual_key = w.sparse.mutual_key.take();
        // UIC source impulses replace nodal charge constraints with KVL
        // and any floating supernode totals. Recover finite branch currents
        // from differentiated KCL in the same solve.
        let (stamp, source_jump) = match eq {
            Equation::Jump(q, current) if q.sources.is_some() => {
                (Equation::Differentiated(current), Some((q, current)))
            }
            _ => (eq, None),
        };
        let fixed_sparse = w.use_cached_sparse(&w.matrix, plan, nonlinear, false)
            && !requires_numeric_dispatch(plan, &w.matrix);
        if fixed_sparse && !matches!(eq, Equation::Jump(..)) {
            let Workspace {
                matrix,
                sparse: FactorCaches { sparse, .. },
                workers,
                ..
            } = &mut *w;
            CachedNewtonLu::prepare(
                &mut sparse[0],
                matrix,
                plan,
                *workers,
                &self.core.plans.newton_plan,
            )?;
        }
        let direct = fixed_sparse && matches!(eq, Equation::Transient(..)) && w.shorts.is_empty();
        w.prepare_condense(self, direct);
        // Rapid motion can skip a configured TRAL trial. In that case
        // the native evaluator uses the ordinary inline bypass policy.
        let bypass = matches!(eq, Equation::Transient(..))
            && !w.tral_active
            && self.osdi_bypass_config().is_some();
        let accelerated = self.condense || self.chord_depth > 1 || w.fast_solve || bypass;
        w.compare_entry_columns = accelerated;
        if direct && w.use_fused() {
            w.prepare_fused(&self.core);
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
                if w.sparse.has_linear_stamp() {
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
                let delta = nonlinear && source_jump.is_none();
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
                let mut reused_flux = false;
                let inline_bypass = if !modified {
                    let before = bypass.then(|| w.native.as_ref().unwrap().tral_stats.latent_hits);
                    w.direct_csc = direct;
                    // K cards use Newton corrections even though their flux
                    // derivative is fixed. Preserve the delta arithmetic and
                    // convergence checks, skipping just the CSC writes.
                    let fixed_flux = iter == 0
                        && direct
                        && !self.condense
                        && w.sparse.full_direct_solved
                        && mutual_key
                            .as_ref()
                            .zip(linear_key.as_ref())
                            .is_some_and(|(old, key)| old.matches(key))
                        && w.same_constant_devices(self);
                    if fixed_flux {
                        w.stamp_sources(self, t, stamp);
                        w.evaluate_devices(&self.core, t, x, w.workers)?;
                        w.limited = w.stamp_direct::<false>(&self.core, t, x, stamp, None)?;
                        reused_flux = !w.limited;
                    }
                    if !reused_flux {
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
                        let (y, mut metrics) =
                            solved.map_err(|e| w.failed_solve(e, eq, delta, x))?;
                        metrics.assembly = assembly;
                        metrics.reused_factor = reused;
                        return Ok(Break((y, metrics)));
                    }
                }
                let was_limited = w.limited;
                let reused = !nonlinear && factors.is_some();
                let solve = match (source_jump, chord) {
                    (Some((q, _)), _) => Ok((
                        self.differentiated_jump(t, x, q, w, !nonlinear, mode)?,
                        Metrics::default(),
                    )),
                    (_, Some(solution)) => Ok(solution),
                    (_, None) if reused_flux => {
                        let Equation::Transient(k, _) = eq else { unreachable!() };
                        let policy = eq.rank_policy(true, w.fast_solve, Some(iter));
                        let mut y = w.newton_scratch.take_iterate();
                        if let Some(result) = w.direct_solve(k, &mut y, policy) {
                            result.map(|mut metrics| {
                                metrics.reused_factor = true;
                                (y, metrics)
                            })
                        } else {
                            w.newton_scratch.recycle(y);
                            w.solve_iteration(eq, plan, iter, true, self.sparse_lu_mode, factors)
                        }
                    }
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
                let solve = solve.or_else(|err| {
                    if self.traits().osdi && matches!(eq, Equation::Dc(_)) {
                        *factors = None;
                        dc::retry_access_kcl(&w.matrix, &w.rhs, &self.core, plan).ok_or(err)
                    } else {
                        Err(err)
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
                if reused_flux && metrics.reused_factor {
                    w.sparse.linear_hits += 1;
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
                        // Only relax the update screen. Chord defects and
                        // unlimited balance still use their original checks.
                        // After repeated full TRAL iterations a voltage
                        // source can alternate by a few ulps of k*Q on its
                        // incident plate. Apply the same local bound as in
                        // reduced Newton before testing unlimited KCL.
                        if transient
                            && (self.reduced_newton || (self.tral.is_some() && iter >= 8))
                            && self.source_branch(i)
                        {
                            return self.voltage_source_roundoff(w, i, &y).is_some_and(|floor| {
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
                                        mode == JumpSolve::Refined,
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
                let small = builtin && self.small_update(x, &y);
                // Compare consecutive corrections only within an unlimited
                // stage. Iteration 11 seeds the norm for the first probe.
                let plateau = if iter >= 11
                    && builtin
                    && !w.limited
                    && (transient || (!small && matches!(eq, Equation::Dc(_))))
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
                        _ => true,
                    };
                    iter >= 12
                        && norm.is_finite()
                        && trust_radius.is_none_or(|r| self.excursion_by(|i| y[i] - x[i]) <= r)
                        && self.deck_update(x, &y, w)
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
                        _ if !plateau && self.core.devices.is_empty() && source_jump.is_none() => {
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
                            if self.small_update(&y, &verified) {
                                return Ok(Break((verified, metrics)));
                            }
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
                w.direct_csc = w.same_constant_devices(self);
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
            } else if matches!(eq, Equation::Jump(..))
                && (self.traits().osdi || self.traits().nl_charge)
            {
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
        if let (Some(key), Ok((_, metrics))) = (linear_key, &result) {
            if nonlinear && direct && !self.condense && w.sparse.full_direct_solved {
                w.sparse.mutual_key = Some(key);
            } else if !nonlinear && !w.sparse.has_linear_stamp() && !metrics.sparse_fallback {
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
            && self.core.dc_voltage_rows.binary_search(&row).is_ok()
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
        let native = workspace.native.as_ref().unwrap();
        let differential = &workspace.projection.differential;
        let _balance = crate::profiling::NewtonMisc::Balance.enter();
        let [reltol, abstol, _] = self.core.tolerances;
        let scratch = &mut workspace.newton_scratch;
        let recovery_capacitance = match eq {
            Equation::Jump(target, _) if mode == JumpSolve::Refined => Some(
                self.total_capacitance(t, y, Some(native), None, target.knees, &mut scratch.flow),
            ),
            _ => None,
        };
        // At the unlimited candidate a single device SAMPLE supplies F
        // and Q. Add Q in registration order after the linear plate law.
        let request = match eq {
            Equation::Transient(..) => {
                self.core
                    .q
                    .linear_into(y, workspace.workers, &mut scratch.charge)?;
                Some(FlowRequest::Charge(&mut scratch.charge, None))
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
            let q = &workspace.newton_scratch.charge;
            let residual = &workspace.newton_scratch.flow.r;
            let scale = &workspace.newton_scratch.flow.scale;
            let row_balanced = |i: usize| {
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
                        .transient_roundoff(i, y, &self.core, None)
                        .is_some_and(|floor| r.abs() <= tolerance + floor)
            };
            let balanced = all_rows(y.len(), workspace.workers, row_balanced)?;
            if !balanced
                && self.reduced_newton
                && self.tral.is_some_and(|t| t.certify)
                && native.has_latent()
            {
                let failed: Vec<_> = (0..y.len()).map(|i| !row_balanced(i)).collect();
                wake_failed_rows(workspace.native.as_mut().unwrap(), &failed);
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
                    *a = self.residual_atol(start + i, abstol);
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
        }
        all_rows(y.len(), workspace.workers, |i| {
            let (r, s) = (residual[i], scale[i]);
            r.is_finite() && s.is_finite() && r.abs() <= floor[i] + reltol * s
        })
    }
    fn small_update(&self, x: &[f64], y: &[f64]) -> bool {
        x.iter()
            .zip(y)
            .enumerate()
            .all(|(i, (a, b))| (a - b).abs() < self.state_atol(i, 1e-12) + 1e-10 * b.abs())
    }

    fn deck_update(&self, x: &[f64], y: &[f64], w: &mut Workspace) -> bool {
        let [reltol, abstol, vntol] = self.core.tolerances;
        let matrix = &w.matrix;
        let direct = w.direct_csc.then(|| {
            let slots = Workspace::direct_csc_slots(&mut w.sparse, w.condense.as_deref());
            (slots, &w.fused.as_ref().unwrap().values)
        });
        x.iter().zip(y).enumerate().all(|(i, (&a, &b))| {
            let change = (a - b).abs();
            let relative = reltol * a.abs().max(b.abs());
            if !self.source_branch(i) {
                return change <= self.state_atol(i, vntol) + relative;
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
                        .map(|(&(j, g), slot)| {
                            let g = direct.map_or(g, |(map, values)| values[map[slot]]);
                            (g * x[j]).abs()
                        })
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
        for &index in devices {
            let dev = &self.core.devices[index];
            let prepared = &mut w.prepared[index];
            prepared.local.clear();
            prepared
                .local
                .extend(dev.0.nodes().iter().map(|&i| voltage(x, i)));
            proposed.clear();
            proposed.extend(dev.0.nodes().iter().map(|&i| voltage(y, i)));
            let damping = dev.0.damping(&prepared.local, proposed);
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
            let limit = match d.breakdown {
                Some(b) if new < -b.bv - 2. * d.vt && new < old => {
                    -b.bv - pnjlim(-b.bv - new, -b.bv - old, d.vt, 0.)
                }
                _ => pnjlim(
                    new,
                    old,
                    d.vt,
                    crate::device::junction_critical(d.unit_isat, d.vt),
                ),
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
            let mut trial = match first {
                // A verified row can miss solely through elimination noise.
                Err(e) if verify && mode == JumpSolve::Strict && workspace.native.is_some() => {
                    let refined = JumpCharge {
                        mode: JumpSolve::Refined,
                        ..trial_target
                    };
                    self.differentiated_trial(t, x, refined, workspace, true)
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

    // Structural zeros can join unrelated gate nets to a supply. Use the
    // evaluated Jacobian only after a failed jump, leaving core.groups alone.
    fn floating_charge_components(
        &self,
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
                if c != 0. && j != i {
                    edges.push((Node(i), Node(j)));
                }
            }
        }
        for &i in self.core.groups.iter().flatten() {
            edges.push((Node(i), GROUND));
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
        let native = workspace.native.as_ref();
        let n = x.len();
        let scratch = &mut workspace.newton_scratch;
        let q = self.total_capacitance(t, x, native, None, target.knees, &mut scratch.flow);
        let mut recovery = if let Some(e) = failure {
            let groups = self.floating_charge_components(&q, g, target);
            if groups.is_empty() {
                return Err(e);
            }
            Some((groups, Vec::with_capacity(n)))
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
        let cx = q.product(x);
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
        }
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
                if !target.released(i) {
                    let mut charge = charge_equation(&[i]);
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
            if verify && native.is_some() && !self.core.thermal[i] && !self.source_branch(i) {
                kcl_rows.push(equations.len());
            }
            if let Some((_, positions)) = &mut recovery {
                positions.push(equations.len());
            }
            equations.push((r, rhs, floor));
        }
        for group in &self.core.groups {
            equations.push(derivative(group))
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
            if let Some((p, n)) = s.discrete_control() {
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
fn finite_sample<T: AsRef<[f64]>>(values: T) -> Result<T> {
    // Reduce the magnitude bits without a branch per sampled row.
    if crate::sparse_lu::max_abs(0., values.as_ref().iter().copied()).is_finite() {
        Ok(values)
    } else {
        Err(error("non-finite DAE residual or charge"))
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
            &circuit.core.nodeset[..]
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
#[derive(Default)]
pub(crate) struct UicSources {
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
#[path = "chord_depth.rs"]
mod chord_depth;

#[cfg(test)]
#[path = "tral_certification_tests.rs"]
mod tral_certification_tests;

#[cfg(test)]
mod decomposition_tests {
    use super::*;

    #[test]
    fn lumped_boundary_strict_threshold_budget_and_interior() {
        let mut c = Matrix::new(11);
        for i in 0..11 {
            c.add(i, i, 1000.);
        }
        for i in 1..11 {
            let value = match i {
                7 => 1.,
                8 => 2.,
                _ => 1.5,
            };
            c.add(0, i, -value);
            c.add(i, 0, -value);
        }
        c.add(1, 8, -2.);
        c.add(8, 1, -2.);
        c.add(1, 10, -1.);
        c.add(10, 1, -1.);
        c.freeze();
        let (pairs, sums) = ReducedNewton::lump_boundary(&mut c, 10);
        assert_eq!(pairs.len(), 6);
        assert_eq!(sums[0], 9.);
        assert_eq!(c.get(0, 7), -1.); // exactly 1% cumulative
        assert_eq!(c.get(8, 1), -2.); // exactly 0.2% per pair
        assert_eq!(c.get(10, 1), -1.);
        assert_eq!(c.get(1, 10), -1.);
        assert_eq!(c.get(0, 0), 1000.);
        for (i, j, _) in pairs {
            assert_eq!(c.get(i as usize, j as usize), 0.);
            assert_eq!(c.get(j as usize, i as usize), 0.);
        }
    }

    #[test]
    fn lumped_boundary_only_linear_stage_refines_from_zero() -> Result<()> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-11, 1e-14, 1e-13)?;
        let [p, q] = ["p", "q"].map(|name| b.node(name));
        for n in [p, q] {
            b.current(GROUND, n, Source::Dc(0.));
            b.resistor(n, GROUND, 1.);
            b.capacitor(n, GROUND, 1.);
        }
        let dust = 1. / 1024.;
        b.capacitor(p, q, dust);
        let mut c = b.build()?;
        c.reduced_newton = true;
        let (x, _) = c.reduced_stage(0., &[1e30; 2], 1., &[1., -1.])?.unwrap();
        let expected = 1. / (2. + 2. * dust);
        assert!((x[0] - expected).abs() < 1e-13);
        assert!((x[1] + expected).abs() < 1e-13);
        let w = c.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().unwrap();
        assert!(plan.interior.is_empty());
        assert_eq!(plan.dropped_caps, [(0, 1, dust)]);
        assert_eq!(plan.stage.h.nnz(), 2);
        Ok(())
    }

    #[test]
    fn lumped_boundary_exact_rhs_charge_chord_and_rank_retry() -> Result<()> {
        let mut trace = None;
        for workers in [1, 12, 20] {
            let mut b = CircuitBuilder::new();
            let [a, m, z] = ["a", "m", "z"].map(|n| b.node(n));
            b.set_newton_tolerances(1e-10, 1e-14, 1e-12)?;
            b.resistor(a, m, 2.);
            b.resistor(m, GROUND, 2.);
            b.resistor(z, GROUND, 4.);
            for n in [a, z] {
                b.current(GROUND, n, Source::Dc(0.));
                b.capacitor(n, GROUND, 1.);
            }
            let dust = 1. / 1024.;
            b.capacitor(a, z, dust);
            b.capacitor(a, m, dust);
            b.capacitor(m, GROUND, 1.);
            b.diode(z, GROUND, 1e-10, 0.026);
            let mut c = b.build()?;
            c.set_osdi_workers(workers);
            let zero = [0.; 3];
            let hist = [0.125, 0., -0.25];
            let (exact, _) = c.reduced_stage(0., &zero, 2., &hist)?.unwrap();
            {
                let mut w = c.workspace.lock().unwrap();
                let plan = w.reduced.take().unwrap();
                assert!(plan.dropped_caps.is_empty());
                assert_eq!(plan.stage.h.get(0, 1), -2. * dust);
            }
            c.reduced_newton = true;
            let (x, report) = c.reduced_stage(0., &zero, 2., &hist)?.unwrap();
            assert!(x.iter().zip(exact).all(|(a, b)| (a - b).abs() < 1e-12));
            let bits = x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(&bits, trace.get_or_insert_with(|| bits.clone()));
            {
                let mut w = c.workspace.lock().unwrap();
                assert_eq!(
                    report.balance.unwrap().builtin_charge,
                    c.builtin_charge(0., &x, &mut w)?
                );
                let plan = w.reduced.as_mut().unwrap();
                assert_eq!(plan.dropped_caps, [(0, 1, dust)]);
                assert_eq!(plan.stage.h.nnz(), 2);
                assert_eq!(plan.values.len(), 2);
                assert_eq!(plan.factored.len(), 2);
                assert_eq!(plan.stage.h.get(1, 1), 0.25 + 2. * (1. + dust));
                assert_eq!(plan.boundary_couplings, 1);
                plan.values.copy_from_slice(&plan.factored);
                plan.delta.fill(0.);
                assert!(plan.chord_accurate(2., c.core.tolerances));
                assert_eq!(plan.chord_defect, [0., 0.]);
                plan.delta.fill(1e-4);
                assert!(!plan.chord_accurate(2., c.core.tolerances));
                assert_eq!(plan.chord_defect, [2. * dust * 1e-4; 2]);
                plan.delta[0] = 0.;
                assert!(!plan.chord_accurate(2., c.core.tolerances));
                assert_eq!(plan.chord_defect, [2. * dust * 1e-4, 0.]);
                // Make the perturbation screen inconclusive on this plan.
                plan.row_norms[0][0] = f64::INFINITY;
            }
            let (retried, _) = c.reduced_stage(0., &zero, 2., &hist)?.unwrap();
            assert_eq!(c.newton_timing().condense_fallbacks, 1);
            assert!(retried.iter().zip(x).all(|(a, b)| (a - b).abs() < 1e-12));
            assert!(c.workspace.lock().unwrap().reduced.is_none());
        }
        Ok(())
    }

    #[test]
    fn lumped_boundary_checkpoint_after_exact_retry_matches_live_bits() -> Result<()> {
        use crate::{Config, Method, Simulator};
        let mut b = CircuitBuilder::new();
        let [a, z] = ["a", "z"].map(|n| b.node(n));
        let h = 2_f64.powi(-30);
        b.current(GROUND, a, Source::Pwl(vec![(0., 0.), (4. * h, 1.)]));
        b.current(GROUND, z, Source::Dc(0.));
        for n in [a, z] {
            b.resistor(n, GROUND, 1.);
            b.capacitor(n, GROUND, h);
        }
        let dust = h / 1024.;
        b.capacitor(a, z, dust);
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            max_step: h,
            initial_step: h,
            reduced_newton: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        // The first transient step latches reduced_newton and builds the plan.
        sim.step(3. * h)?;
        {
            let mut w = sim.circuit.workspace.lock().unwrap();
            w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
        }
        sim.step(3. * h)?;
        assert_eq!(sim.circuit.newton_timing().condense_fallbacks, 1);
        let checkpoint = sim.checkpoint(b"")?;
        let advance = |sim: &mut Simulator| -> Result<_> {
            sim.step(3. * h)?;
            let w = sim.circuit.workspace.lock().unwrap();
            assert_eq!(w.reduced.as_ref().unwrap().dropped_caps, [(0, 1, dust)]);
            Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
        };
        let live = advance(&mut sim)?;
        sim.resume(&checkpoint)?;
        assert_eq!(advance(&mut sim)?, live);
        Ok(())
    }

    #[test]
    fn reduced_stage_one_restores_accepted_image_on_rank_failure() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let [p, mid] = ["p", "mid"].map(|n| b.node(n));
        b.resistor(p, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut c = b.build()?;
        c.reduced_newton = true;
        let image = c.native_snapshot();
        c.native_restore(&image)?;
        {
            let mut w = c.workspace.lock().unwrap();
            assert!(w.reduced_entry_image.is_some());
            assert!(w.prepare_reduced(&c));
            w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
        }
        assert!(c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.is_none());
        assert!(c.workspace.lock().unwrap().reduced_entry_image.is_none());
        assert_eq!(
            c.native_snapshot().unwrap()[0].1.epoch(),
            image.unwrap()[0].1.epoch()
        );
        Ok(())
    }

    #[test]
    fn reduced_entry_rejects_intervening_limiter_writes_and_unpins_retry() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let [p, mid] = ["p", "mid"].map(|name| b.node(name));
        b.resistor(p, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut c = b.build()?;
        c.reduced_newton = true;
        let image = c.native_snapshot();
        c.native_restore(&image)?;
        assert_eq!(Arc::strong_count(image.as_ref().unwrap()), 3);
        c.restore_rejected_trial(&image)?;
        assert_eq!(Arc::strong_count(image.as_ref().unwrap()), 2);
        c.native_restore(&image)?;
        let epoch = {
            let mut w = c.workspace.lock().unwrap();
            assert!(w.prepare_reduced(&c));
            w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
            let native = w.native.as_mut().unwrap();
            native.eval(1., &[0.125, 0.], EvalMode::SAMPLE, c.core.gmin, false)?;
            native.snapshots()[0].1.epoch()
        };
        assert_ne!(epoch, image.unwrap()[0].1.epoch());
        assert!(c.reduced_stage(1., &[0.; 2], 1., &[0.; 2])?.is_none());
        assert_eq!(c.native_snapshot().unwrap()[0].1.epoch(), epoch);
        Ok(())
    }

    #[test]
    fn reduced_newton_damping_skips_passive_stamps_but_keeps_external_limiters() -> Result<()> {
        struct Limiter([Node; 1], f64);
        impl DeviceEval for Limiter {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                false
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, _: &EvalPoint<'_>, _: &mut LocalStamp) -> crate::EvalFlags {
                Default::default()
            }
            fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
                assert_eq!((old, new), (&[0.][..], &[0.01][..]));
                self.1
            }
        }
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 1e-12, 1.));
        let first = b.device(Box::new(Limiter([p], 0.25)));
        b.diode_with_capacitance(
            p,
            GROUND,
            1e-14,
            0.026,
            DiodeCapacitance::new(1e-12, 1., 0.5, 0.5, 0.)?,
        );
        b.tabulated_passive(
            crate::TabulatedPassive::resistor([p, GROUND], 300., &[-1., 1.], &[300.], &[1., 2.])?,
            None,
        );
        let last = b.device(Box::new(Limiter([p], f64::NAN)));
        let c = b.build()?;
        assert_eq!(c.core.damping_devices, [first, last]);
        let mut w = c.workspace.lock().unwrap();
        w.limited = false;
        assert_eq!(c.newton_damping(&[0.], &[0.01], &mut w, false), 0.25);
        assert!(w.limited);
        Ok(())
    }

    #[test]
    fn reduced_newton_expansion_charge_and_rank_match_full_row_bits() -> Result<()> {
        for coupled in [false, true] {
            let mut b = CircuitBuilder::new();
            let [p, a, q, z] = ["p", "a", "q", "z"].map(|s| b.node(s));
            b.current(GROUND, a, Source::Dc(1e-4));
            b.resistor(a, p, 100.);
            b.resistor(p, z, 300.);
            b.resistor(q, GROUND, 200.);
            b.capacitor(p, a, 1e-12);
            b.capacitor(q, GROUND, 2e-12);
            if coupled {
                b.capacitor(p, q, 3e-12);
            }
            b.diode_with_capacitance(
                z,
                GROUND,
                1e-8,
                0.026,
                DiodeCapacitance::new(1e-12, 1., 0.5, 0.5, 0.)?,
            );
            b.resistor(z, GROUND, 50.);
            let c = b.build()?;
            let mut guess = c.initial();
            for k in [1e9, 1e9, 2e9, 1e9] {
                let history = [1e-6, 0., -2e-6, 0.];
                let (y, report) = c.reduced_stage(0., &guess, k, &history)?.unwrap();
                let mut w = c.workspace.lock().unwrap();
                let expected = c.builtin_charge(0., &y, &mut w)?;
                let actual = report.balance.unwrap().builtin_charge;
                assert!(actual
                    .iter()
                    .map(|v| v.to_bits())
                    .eq(expected.into_iter().map(f64::to_bits)));
                let plan = w.reduced.as_mut().unwrap();
                assert_eq!(plan.fuse_charge, !coupled);
                assert_eq!(plan.interior, [p.0, q.0]);
                let map = plan.lu.factorization.sparse_numeric().unwrap().csr_to_csc();
                let threshold = crate::linear::schur_warning_threshold(y.len());
                for (i, &[g, c]) in plan.row_norms.iter().enumerate() {
                    let norm = plan
                        .stage
                        .h
                        .row_slots(i)
                        .map(|s| {
                            let j = map[s];
                            let a = plan.factored[j];
                            if plan.chord {
                                plan.values[j].abs() + (plan.values[j] - a).abs() / threshold
                            } else {
                                a.abs()
                            }
                        })
                        .sum::<f64>();
                    assert_eq!(plan.rank_scratch[i].to_bits(), (g + k * c + norm).to_bits());
                }
                guess = y;
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_reuses_sparse_factor_after_balance_miss() -> Result<()> {
        // The first correction is 100 uV, within vntol, but leaves about
        // 1.93 nA of nonlinear diode current in the unlimited equation.
        for (reltol, abstol, expected) in [(1e-6, 3e-9, 1), (1e-2, 1e-12, 1), (1e-6, 1e-12, 2)] {
            let mut b = CircuitBuilder::new();
            b.set_newton_tolerances(reltol, abstol, 2e-4)?;
            let [a, mid] = ["a", "mid"].map(|name| b.node(name));
            b.current(GROUND, a, Source::Dc(1.5e-6));
            b.resistor(a, mid, 100.);
            b.resistor(mid, GROUND, 100.);
            b.diode(a, GROUND, 2.6e-4, 0.026);
            let c = b.build()?;
            let solve = || c.reduced_stage(0., &[0.; 2], 1., &[0.; 2]);
            for stage in 1..=2 {
                let (x, report) = solve()?.expect("reduced stage");
                assert_eq!(report.iterations, expected);
                assert!((x[a.0] - 1e-4).abs() < 2e-7);
                let mut w = c.workspace.lock().unwrap();
                let plan = w.reduced.as_mut().unwrap();
                assert!(plan.assembler.is_some());
                let phases = plan.phases();
                assert_eq!(phases.rhs_reductions, stage as u64);
                assert_eq!(phases.endpoint_expansions, (stage * expected) as u64);
                let lu = plan.lu.factorization.sparse_numeric().unwrap();
                let stats = lu.stats();
                assert_eq!(stats.factor_calls, 1);
                assert_eq!(stats.refactor_calls, (stage * expected - 1) as u64);
            }
            assert_eq!(c.newton_timing().condense_fallbacks, 0);
            c.set_osdi_workers(2);
            assert!(c.workspace.lock().unwrap().reduced.is_none());
            assert!(solve()?.is_some());
            c.reset_replay_caches();
            assert!(c.workspace.lock().unwrap().reduced.is_none());
            assert!(solve()?.is_some());
            c.prepare_branch(1);
            assert!(c.workspace.lock().unwrap().reduced.is_none());
        }
        Ok(())
    }

    fn reduced_diode_mesh() -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-10, 1e-16, 1e-12)?;
        let [a, mid] = ["a", "mid"].map(|name| b.node(name));
        b.current(GROUND, a, Source::Dc(1e-5));
        b.resistor(a, mid, 100.);
        b.resistor(mid, GROUND, 100.);
        b.capacitor(mid, GROUND, 1e-12);
        b.diode(a, GROUND, 1e-6, 0.026);
        b.build()
    }

    #[test]
    fn borrowed_passive_history_matches_gathered_bits_without_allocation() -> Result<()> {
        use super::workspace_tests::ALLOCATIONS;
        let c = reduced_diode_mesh()?;
        let w = c.workspace.lock().unwrap();
        for workers in [1, 6, 12, 20] {
            let mut plan = ReducedNewton::build(&c, workers, &w.matrix).unwrap();
            let span = plan.interior_span.take().unwrap();
            assert_eq!(span, 1..2);
            let mut q = vec![0.; 2];
            plan.xb[0] = 0.17;
            for (k, source) in [(1e9, -0.), (2e9, 1e-5), (1e9, -3e-5)] {
                let history = [-0., source];
                plan.assemble(k, &history)?;
                plan.expand_endpoint(k, &history, &c.core.q, &mut q)?;
                let reference = (plan.base.clone(), plan.y.clone(), q.clone());
                plan.interior_span = Some(span.clone());
                plan.bi.fill(f64::NAN);
                q.fill(f64::NAN);
                ALLOCATIONS.set(Some(0));
                let result = plan
                    .assemble(k, &history)
                    .and_then(|()| plan.expand_endpoint(k, &history, &c.core.q, &mut q));
                assert_eq!(ALLOCATIONS.take(), Some(0));
                result?;
                assert!(plan.bi[0].is_nan());
                assert!(crate::sparse_lu::same_stamp(&plan.base, &reference.0));
                assert!(crate::sparse_lu::same_stamp(&plan.y, &reference.1));
                assert!(crate::sparse_lu::same_stamp(&q, &reference.2));
                plan.interior_span = None;
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_private_history_and_sparse_charge_match_gathered_bits() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let node = b.node("pin");
        b.resistor(node, GROUND, 40.);
        for i in 0..65 {
            let mid = b.node(&format!("mid{i}"));
            b.resistor(node, mid, 100.);
            if i == 1 {
                b.capacitor(mid, GROUND, 1e-12);
            }
        }
        b.add_osdi_instance("series", &[], &[], &[], &[node, GROUND], 25.)?;
        let c = b.build()?;
        let x = c.initial();
        let mut history = vec![-0.; x.len()];
        *history.last_mut().unwrap() = 1e-5;
        let mut reference = None;
        for workers in [1, 6, 12, 20] {
            for borrowed in [false, true] {
                let c = c.worker_clone()?;
                c.set_osdi_workers(workers);
                {
                    let mut w = c.workspace.lock().unwrap();
                    assert!(w.prepare_reduced(&c));
                    let plan = w.reduced.as_mut().unwrap();
                    assert_eq!(plan.private_x.len(), 2);
                    assert!(plan.private_span.is_some() && plan.sparse_charge_rows.is_some());
                    if !borrowed {
                        plan.private_span = None;
                        plan.private_history.resize(2, 0.);
                        plan.sparse_charge_rows = None;
                    }
                }
                let (y, report) = c.reduced_stage(0., &x, 1e9, &history)?.unwrap();
                let balance = report.balance.unwrap();
                let bits = y
                    .iter()
                    .chain(&balance.flow)
                    .chain(&balance.builtin_charge)
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>();
                assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_stage_seed_lru_replays_eight_exact_rungs() -> Result<()> {
        let c = reduced_diode_mesh()?;
        let w = c.workspace.lock().unwrap();
        let mut plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
        let keys = [1e9, 1e9_f64.next_up(), 2e9, 3e9, 4e9, 5e9, 6e9, 7e9, 8e9];
        let bits = |s: &StageSeed| {
            s.values
                .iter()
                .map(|v| v.to_bits())
                .chain(s.h.value_bits())
                .chain(s.rank_prefix.iter().map(|p| p.1.to_bits()))
                .collect::<Vec<_>>()
        };
        let mut cold = Vec::new();
        for &k in &keys[..8] {
            plan.assemble(k, &[0.; 2])?;
            cold.push((bits(&plan.stage), plan.stage.values.as_ptr()));
            plan.values.fill(99.);
            plan.factored.fill(-99.);
        }
        assert_eq!(plan.older.len(), 7);
        let before = plan.phases().cache_hits;
        plan.assemble(keys[0], &[0., 1e-6])?;
        assert_eq!(plan.phases().cache_hits, before + 1);
        assert_ne!(plan.base[0], 0.);
        assert_eq!(bits(&plan.stage), cold[0].0);
        assert_eq!(plan.stage.values.as_ptr(), cold[0].1);
        assert!(crate::sparse_lu::same_stamp(
            &plan.values,
            &plan.stage.values
        ));
        assert!(crate::sparse_lu::same_stamp(
            &plan.factored,
            &plan.stage.values
        ));
        plan.assemble(keys[8], &[0.; 2])?;
        assert_eq!(plan.older.len(), 7);
        assert_eq!(plan.stage.values.as_ptr(), cold[1].1);
        assert!(plan
            .older
            .iter()
            .all(|s| s.k_bits != Some(keys[1].to_bits())));
        assert_eq!(plan.older.last().unwrap().k_bits, Some(keys[0].to_bits()));
        plan.assemble(keys[1], &[0.; 2])?;
        assert_eq!(bits(&plan.stage), cold[1].0);
        Ok(())
    }

    #[test]
    fn reduced_short_boundary_products_keep_csr_rounding_and_zero_signs() {
        let x = [-0., 1., 1., 1., -1., 1.];
        let mut a = Matrix::new(x.len());
        for len in 0..=5 {
            let v = [1., 1e25, -1e25, 1., 2.];
            a.replace_row(len, (0..len).map(|i| (i, v[i])).collect());
        }
        a.freeze();
        for (i, reference) in a.product_rows(&x).enumerate() {
            assert_eq!(a.boundary_product(i, &x).to_bits(), reference.to_bits());
        }
    }

    #[test]
    fn reduced_sample_endpoint_reuses_only_exact_full_newton_bias() -> Result<()> {
        let run = |workers, retain: bool, passive: f64| -> Result<_> {
            let mut b = CircuitBuilder::with_mock_model("quadratic")?;
            b.set_osdi_bypass(false);
            let [p, mid] = ["p", "mid"].map(|s| b.node(s));
            b.resistor(mid, GROUND, 1.);
            b.resistor(p, GROUND, 1.);
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            let mut c = b.build()?;
            c.set_osdi_workers(workers);
            c.chord_depth = 0;
            {
                let mut w = c.workspace.lock().unwrap();
                assert!(w.prepare_reduced(&c));
                let plan = w.reduced.as_mut().unwrap();
                assert!(plan.full_newton.is_some());
                if !retain {
                    plan.full_newton = None;
                }
            }
            let before = c.newton_timing().osdi_residual_evals;
            // Exactly representable leakage and quadratic charge at one volt.
            let history = [1. + 2f64.powi(-26) + 2f64.powi(-20), 0.];
            let (x, report) = c.reduced_stage(1., &[1., passive], 1., &history)?.unwrap();
            assert_eq!(report.iterations, 1);
            let end = c.sample_endpoint(1., &x, report, true)?;
            assert_eq!(end.charge[p.0], 2f64.powi(-20));
            let bits = x
                .iter()
                .chain(&end.flow)
                .chain(&end.charge)
                .chain(end.native_truncation.as_deref().unwrap())
                .chain([&end.bound_step])
                .map(|v| v.to_bits())
                .collect::<Vec<_>>();
            Ok((bits, c.newton_timing().osdi_residual_evals - before))
        };
        let (reference, calls) = run(1, false, 0.)?;
        assert_eq!(calls, 1);
        for workers in [1, 6, 12, 20] {
            let (sample, calls) = run(workers, true, 0.)?;
            assert_eq!(calls, 0);
            assert_eq!(sample, reference);
            // A signed-zero mismatch on an expanded row still vetoes reuse.
            let (sample, calls) = run(workers, true, -0.)?;
            assert_eq!(calls, 1);
            assert_eq!(sample, reference);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_warm_iterations_reuse_storage() -> Result<()> {
        use super::workspace_tests::ALLOCATIONS;
        let c = reduced_diode_mesh()?;
        let solve = || c.reduced_stage(0., &[0.; 2], 1e9, &[0.; 2]);
        for _ in 0..2 {
            let (x, report) = solve()?.unwrap();
            let mut w = c.workspace.lock().unwrap();
            w.newton_scratch.recycle(x);
            w.newton_scratch.recycle_balance(report.balance.unwrap());
        }
        let before = c.newton_timing().chord_solves;
        ALLOCATIONS.set(Some(0));
        let stage = solve();
        let count = ALLOCATIONS.take().unwrap();
        let (_, report) = stage?.unwrap();
        assert!(report.iterations > 1);
        assert!(report.balance.is_some());
        assert_eq!(count, 0);
        let timing = c.newton_timing();
        assert!(timing.chord_solves > before);
        assert_eq!(timing.condense_fallbacks, 0);
        Ok(())
    }

    #[test]
    fn shamanskii_rejected_probe_stays_off_for_the_stage() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let [pin, passive] = ["pin", "passive"].map(|name| b.node(name));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
        b.resistor(passive, GROUND, 1.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        // The initial correction is below 10 mV, but k Q = 64 v^2
        // leaves half the initial residual and fails the contraction test.
        let (_, report) = c
            .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[1. / 128., 0.])?
            .unwrap();
        assert!(report.iterations >= 4 && report.balance.is_some());
        let timing = c.newton_timing();
        // Discard the bad factor, then start a new chain from the
        // refreshed stamp in this same stage.
        assert!(timing.osdi_residual_evals >= timing.chord_solves + 2);
        assert!(timing.osdi_newton_evals < report.iterations as u64);
        assert_eq!(c.workspace.lock().unwrap().chords.deepest, 3);
        assert_eq!(timing.condense_fallbacks, 0);
        Ok(())
    }

    #[test]
    fn mx_third_chord_needs_two_strong_contractions() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-9, 1e-12, 1e-12)?;
        let pin = b.node("pin");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
        let passive = b.node("passive");
        b.resistor(passive, GROUND, 1.);
        let c = b.build()?;
        for mx in [false, true] {
            let mut c = c.worker_clone()?;
            if mx {
                c.set_reduced_preset(Some(ReducedPreset::Mx {
                    reference_max_step: 1.,
                }));
            }
            c.reduced_newton = true;
            c.chord_depth = 2;
            // First two residual ratios are about 0.031 and 0.062.
            let drive = 1. / 2048.;
            let (x, report) = c
                .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[drive, 0.])?
                .unwrap();
            assert!(report.balance.is_some());
            assert!(((1. + 2f64.powi(-26) + 64. * x[0]) * x[0] - drive).abs() < 1e-12);
            let depth = c.workspace.lock().unwrap().chords.deepest;
            assert_eq!(depth, if mx { 3 } else { 2 });
        }
        Ok(())
    }

    #[test]
    fn shamanskii_terminal_probe_after_refactor() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-6, 4e-5, 2e-4)?;
        let [pin, passive] = ["pin", "passive"].map(|name| b.node(name));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
        b.resistor(passive, GROUND, 1.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        // The first residual contracts by only 1/2. The second LU yields
        // a contracting chord that passes both the step and KCL checks.
        let drive = 1. / 128.;
        let (x, report) = c
            .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[drive, 0.])?
            .unwrap();
        assert_eq!(report.iterations, 3);
        assert!(report.metrics.reused_factor && report.balance.is_some());
        assert_eq!(c.newton_timing().osdi_newton_evals, 2);
        let v = x[pin.0];
        assert!(((1. + 2f64.powi(-26) + 64. * v) * v - drive).abs() < 4e-5);
        Ok(())
    }

    #[test]
    fn reduced_private_entry_uses_live_stamp_at_carry_boundary() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        b.set_newton_tolerances(1e-6, 1e-12, 1e-4)?;
        let pin = b.node("pin");
        b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        for change in [1e-5, 1e-5_f64.next_up()] {
            let c = c.worker_clone()?;
            let zero = [0.; 3];
            c.reduced_stage(0., &zero, 1., &zero)?.unwrap();
            let before = c.newton_timing();
            let (_, report) = c.reduced_stage(1., &[0., change, 0.], 1., &zero)?.unwrap();
            assert_eq!(report.iterations, 1);
            assert_eq!(report.metrics.reused_factor, change == 1e-5);
            let after = c.newton_timing();
            assert_eq!(after.osdi_newton_evals - before.osdi_newton_evals, 1);
            // Only the unlimited SAMPLE, no speculative residual pass.
            assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 1);
        }
        Ok(())
    }

    #[test]
    fn shamanskii_terminal_private_refresh_checks_interior_kcl() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let pin = b.node("pin");
        b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        let mut history = [1e-6, 1e-10, 0.];
        let (x, report) = c.reduced_stage(1., &[0.; 3], 1., &history)?.unwrap();
        assert!(report.metrics.reused_factor && report.balance.is_some());
        assert_eq!(c.newton_timing().osdi_newton_evals, 1);
        let mut w = c.workspace.lock().unwrap();
        let plan = w.reduced.take().unwrap();
        history[2] = 1e-6;
        let (balance, _) =
            c.reduced_balance(&mut w, 1., ReducedEndpoint::Sample(&x), &history, &plan, 1.)?;
        assert!(balance.is_none());
        Ok(())
    }

    #[test]
    fn mx_private_probe_requires_contraction_even_with_loose_updates() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        b.set_newton_tolerances(2.5e-4, 5e-12, 1e-4)?;
        let pin = b.node("pin");
        b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.diode(pin, GROUND, 2.6e-5, 0.026);
        let mut c = b.build()?;
        c.tighten_initial_dc();
        c.initial_dc(&[0.; 3], true, &Backend::Auto)?;
        assert_eq!(c.core.tolerances[0], 2.5e-4);
        c.reduced_newton = true;
        c.chord_depth = 2;
        let mut timings = crate::profiling::StageTimings::default();
        let (_, report) = timings
            .measure(|| c.reduced_stage(1., &[0.; 3], 1., &[1.6e-6, 0., 0.]))?
            .unwrap();
        assert!(report.balance.is_some());
        let w = c.workspace.lock().unwrap();
        let profile = w.reduced_profile.as_ref().unwrap();
        assert_eq!(profile.frozen_endpoint_attempts, 0);
        Ok(())
    }

    #[test]
    fn frozen_private_endpoint_skips_large_steps_and_refactors_after_failure() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        b.set_newton_tolerances(1e-6, 5e-12, 1e-4)?;
        let pin = b.node("pin");
        b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.diode(pin, GROUND, 2.6e-5, 0.026);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        let mut timings = crate::profiling::StageTimings::default();
        // The larger drive leaves a ~32 uV chord with poor predicted KCL.
        // The smaller drive leaves ~8 uV, but the frozen diode slope still
        // misses KCL. A fresh correction at the probe bias passes directly.
        for (drive, attempts) in [(1.6e-6, 0), (8e-7, 1), (8e-7, 2)] {
            let (_, report) = timings
                .measure(|| c.reduced_stage(1., &[0.; 3], 1., &[drive, 0., 0.]))?
                .unwrap();
            assert!(report.balance.is_some());
            let w = c.workspace.lock().unwrap();
            let profile = w.reduced_profile.as_ref().unwrap();
            assert_eq!(profile.frozen_endpoint_attempts, attempts);
            assert_eq!(profile.frozen_endpoint_failed, attempts);
            if drive == 8e-7 {
                assert_eq!(report.iterations, 2);
                assert!(!report.metrics.reused_factor);
                assert!(w.reduced.as_ref().unwrap().carry.is_none());
            }
        }
        Ok(())
    }

    #[test]
    fn shamanskii_terminal_probe_certifies_without_another_jacobian() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let [pin, passive] = ["pin", "passive"].map(|name| b.node(name));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
        b.resistor(passive, GROUND, 1.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        let mut reference = None;
        for workers in [1, 12, 20] {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let current = 1e-4;
            let (y, report) = c.reduced_stage(1., &[0.; 2], 1., &[current, 0.])?.unwrap();
            let timing = c.newton_timing();
            assert_eq!(report.iterations, 2);
            assert!(report.metrics.reused_factor && report.balance.is_some());
            // One initial tangent, followed by the probe and unlimited SAMPLE.
            assert_eq!(timing.osdi_newton_evals, 1);
            let w = c.workspace.lock().unwrap();
            let plan = w.reduced.as_ref().unwrap();
            assert!(plan.chord);
            assert!(!plan.healthy_rank.is_empty());
            drop(w);
            assert_eq!(timing.osdi_residual_evals, 2); // chord and unlimited SAMPLE
            assert_eq!(timing.chord_solves, 1);
            assert_eq!(timing.condense_fallbacks, 0);
            let v = y[pin.0];
            assert!(((1. + 2f64.powi(-26)) * v + 2f64.powi(-20) * v * v - current).abs() < 1e-18);
            assert_eq!(*reference.get_or_insert(v.to_bits()), v.to_bits());
        }
        Ok(())
    }

    #[test]
    fn mos1_junction_charges_use_local_dc_and_reduced_newton() -> Result<()> {
        use crate::{parse_netlist, Config, Method, Simulator};

        for caps in ["cj=1m", "cjsw=1e-10", "cbd=1f", "cbs=1f", "cj=1m cjsw=1e-10"] {
            let deck = format!(
                "* Junctions on both polarities with a passive output ladder
.model mn nmos level=1 vto=0.45 kp=300u lambda=0.1 {caps}
.model mp pmos level=1 vto=-0.45 kp=100u lambda=0.1 {caps}
Vdd vdd 0 1.8
Vin in 0 PWL(0 0 10p 0 60p 1.8)
Mn d in 0 0 mn w=1u l=0.15u ad=0.29p as=0.29p pd=2.58u ps=2.58u
Mp d in vdd vdd mp w=2u l=0.15u ad=0.58p as=0.58p pd=4.58u ps=4.58u
R1 d x 60
C1 x 0 2f
R2 x y 60
C2 y 0 2f
R3 y out 60
C3 out 0 2f"
            );
            let run = |reduced_newton, osdi_workers| -> Result<_> {
                let mut c = parse_netlist(&deck)?;
                let [d, x, y, out] = ["d", "x", "y", "out"].map(|name| c.node(name).unwrap().0);
                c.set_dc_block_local(reduced_newton);
                let config = Config {
                    reduced_newton,
                    osdi_workers,
                    backend: Backend::Sparse,
                    method: Method::TrBdf2,
                    adaptive: false,
                    initial_step: 2e-12,
                    max_step: 2e-12,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c, config, vec![], true)?;
                assert_eq!(sim.circuit.dc_stats().scc_local_blocks > 0, reduced_newton, "{caps}");
                assert!(sim.x[out] > 1.7);
                let mut trace = Vec::new();
                let mut timings = crate::profiling::StageTimings::default();
                while sim.time < 100e-12 {
                    timings.measure(|| sim.step(100e-12))?;
                    trace.push((sim.time.to_bits(), [d, x, y, out].map(|i| sim.x[i].to_bits())));
                }
                assert!(sim.x[out] < 0.1);
                let w = sim.circuit.workspace.lock().unwrap();
                assert_eq!(w.reduced_profile.as_ref().unwrap().active, reduced_newton, "{caps}");
                Ok(trace)
            };
            let full = run(false, 1)?;
            let reduced = run(true, 1)?;
            assert_eq!(full.len(), reduced.len());
            for ((t, a), (u, b)) in full.iter().zip(&reduced) {
                assert_eq!(t, u);
                for (&v, &w) in a.iter().zip(b) {
                    let delta = (f64::from_bits(v) - f64::from_bits(w)).abs();
                    assert!(delta <= 1e-6, "{caps} at {} s: {delta} V", f64::from_bits(*t));
                }
            }
            for workers in [4, 8] {
                assert_eq!(run(true, workers)?, reduced, "{caps}, {workers} workers");
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_chords_match_full_and_replay_across_workers() -> Result<()> {
        let mut reference = None;
        for workers in [1, 4] {
            let mut reduced = reduced_diode_mesh()?;
            let mut disabled = reduced.worker_clone()?;
            let full = reduced.worker_clone()?;
            reduced.reduced_newton = true;
            disabled.reduced_newton = false;
            for c in [&reduced, &disabled, &full] {
                c.set_osdi_workers(workers);
            }
            let mut trace = Vec::new();
            let mut guess = vec![0.; 2];
            for (step, k) in [1e9, 1e9, 1e9, 2e9, 2e9].into_iter().enumerate() {
                let t = step as f64 * 1e-9;
                let history = [0., step as f64 * 1e-15];
                let (expected, _) = full
                    .newton(
                        t,
                        &guess,
                        Equation::Transient(k, &history),
                        &Backend::Sparse,
                        &mut None,
                        &AtomicBool::new(false),
                    )
                    .map_err(|e| e.cause)?;
                let (off, _) = disabled.stage(t, &guess, k, &history, &Backend::Sparse)?;
                assert!(off
                    .iter()
                    .zip(&expected)
                    .all(|(a, b)| a.to_bits() == b.to_bits()));
                let (x, report) = reduced
                    .factored_stage(t, &guess, k, &history, &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert!(report.balance.is_some());
                assert!(x.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-9));
                trace.extend(x.iter().map(|v| v.to_bits()));
                guess = x;
            }
            let timing = reduced.newton_timing();
            assert!(timing.chord_solves > 0);
            assert_eq!(timing.condense_fallbacks, 0);
            assert!(disabled.workspace.lock().unwrap().reduced.is_none());
            if let Some(previous) = &reference {
                assert_eq!(previous, &trace);
            }
            reference = Some(trace);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_mixed_stamps_reuse_private_inputs_across_workers() -> Result<()> {
        let mut reference = None;
        for workers in [1, 4] {
            let mut b = CircuitBuilder::with_mock_model("series2")?;
            let a = b.node("a");
            b.current(GROUND, a, Source::Dc(1e-5));
            b.diode(a, GROUND, 1e-8, 0.026);
            for _ in 0..8 {
                b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
            }
            let mut c = b.build()?;
            let full = c.worker_clone()?;
            c.reduced_newton = true;
            c.set_osdi_workers(workers);
            let mut guess = vec![0.; c.core.init.len()];
            let mut history = guess.clone();
            let mut trace = Vec::new();
            let mut input_storage = None;
            for step in 0..4 {
                history[1] = step as f64 * 1e-10;
                let stage =
                    |c: &Circuit| c.stage(step as f64, &guess, 1., &history, &Backend::Sparse);
                let (expected, _) = stage(&full)?;
                let (x, _) = stage(&c)?;
                assert!(x.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-9));
                trace.extend(x.iter().map(|v| v.to_bits()));
                guess = x;
                let w = c.workspace.lock().unwrap();
                let inputs = &w.reduced.as_ref().unwrap().inputs;
                assert!(inputs.is_empty() && inputs.capacity() >= 8);
                assert_eq!(
                    *input_storage.get_or_insert(inputs.as_ptr()),
                    inputs.as_ptr()
                );
            }
            let timing = c.newton_timing();
            assert!(timing.chord_solves > 0);
            assert_eq!(timing.condense_fallbacks, 0);
            if let Some(previous) = reference.replace(trace.clone()) {
                assert_eq!(previous, trace);
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_private_expansion_is_serial_through_2048_blocks() -> Result<()> {
        // Keep the one-worker baseline through the former serial cutoff.
        check_private_expansion_bits(511, 0)?;
        check_private_expansion_bits(512, 2)?;
        check_private_expansion_bits(2048, 4)
    }

    #[test]
    fn reduced_parallel_private_expansion_matches_serial_bits() -> Result<()> {
        check_private_expansion_bits(2049, 4)
    }

    fn check_private_expansion_bits(blocks: usize, parallel_views: usize) -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let pins = ["p", "q", "r"].map(|name| b.node(name));
        for (i, &pin) in pins.iter().enumerate() {
            b.current(GROUND, pin, Source::Dc((i + 1) as f64 * 1e-5));
        }
        // Uneven job tails with different terminal bindings and private RHSs.
        for i in 0..blocks {
            b.add_osdi_instance("series", &[], &[], &[], &[pins[i % 3], GROUND], 25.)?;
        }
        let c = b.build()?;
        let guess = c.initial();
        let history: Vec<_> = (0..guess.len()).map(|i| i as f64 * 1e-13).collect();
        let mut reference = None;
        for workers in [1, 4, 6, 12, 20] {
            c.set_osdi_workers(workers);
            let (x, _) = c.reduced_stage(0., &guess, 1., &history)?.unwrap();
            let w = c.workspace.lock().unwrap();
            let plan = w.reduced.as_ref().unwrap();
            assert_eq!(plan.private_count, blocks);
            assert_eq!(
                plan.expansion.len(),
                if workers == 1 { 0 } else { parallel_views }
            );
            let bits: Vec<_> = x
                .iter()
                .chain(&plan.private_dx)
                .map(|v| v.to_bits())
                .collect();
            if let Some(expected) = reference.replace(bits.clone()) {
                assert_eq!(bits, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn scaled_norm_matches_row_division_and_rejects_nonfinite_rows() {
        let scales = [(1, 1e-6), (6, 1e-12), (7, 1e-6)];
        let mut rhs = [0.5, -0., 1e-12, -5e-7, 5e-7_f64.next_up(), 0., -0.125];
        for seed in [0_f64, 1e6] {
            let mut expected = seed;
            for (i, r) in rhs.iter().enumerate() {
                let scale = if i == 0 || i == 6 { 1e-6 } else { 1e-12 };
                expected = expected.max(r.abs() / scale);
            }
            assert_eq!(
                scaled_boundary_norm(seed, &rhs, &scales).to_bits(),
                expected.to_bits()
            );
        }
        for r in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
            rhs[2] = r;
            assert_eq!(scaled_boundary_norm(0., &rhs, &scales), f64::INFINITY);
        }
    }

    #[test]
    fn private_correction_matches_rounded_scalar_changes() {
        let x = [1., -0., -2., 0.5, 1e30, 1., 0., -2., f64::MAX];
        let dx = [1e-18, 0., -0., 1e-7, -1., 0.125, -0.25, 0.5, f64::MAX];
        let atol = [0., 0., 0., 1e-8, 0., 0.125, 0.25, 1e-8, 1.];
        for nonlinear in [true, false] {
            for n in 0..=x.len() {
                let mut candidate = dx;
                let (small, largest) =
                    private_correction(&x[..n], &mut candidate[..n], &atol[..n], nonlinear, 1e-4);
                let mut expected = (true, 0_f64);
                for i in 0..n {
                    let y = if nonlinear { x[i] + dx[i] } else { dx[i] };
                    assert_eq!(candidate[i].to_bits(), y.to_bits());
                    let change = (x[i] - y).abs();
                    expected.0 &= y.is_finite() && change <= atol[i] + 1e-4 * y.abs();
                    expected.1 = expected.1.max(change);
                }
                assert_eq!(
                    (small, largest.to_bits()),
                    (expected.0, expected.1.to_bits())
                );
            }
        }
        for i in 0..4 {
            let mut step = [0.; 4];
            step[i] = f64::MAX;
            assert_eq!(
                private_correction(&[f64::MAX; 4], &mut step, &[0.; 4], true, 1e-4),
                (false, f64::INFINITY)
            );
        }
    }

    #[test]
    fn rollback_borrow_expires_even_when_the_replay_pool_is_dropped() -> Result<()> {
        let mut c = Circuit::test_probe_bank(None)?;
        c.reduced_newton = true;
        let image = c.native_snapshot();
        c.native_restore(&image)?;
        let can_borrow = || {
            let w = c.workspace.lock().unwrap();
            w.native
                .as_ref()
                .unwrap()
                .restored
                .load(std::sync::atomic::Ordering::Relaxed)
        };
        assert!(can_borrow());
        // A replay can change a limiter without advancing the original
        // workspace's SAMPLE generation. Dropping it restores exclusivity.
        let replay = c.replay_circuit()?;
        {
            let w = replay.workspace.lock().unwrap();
            let mut arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
            arenas.devices[0]
                .eval(&[-0.], 0., zams_osdi::abi::ANALYSIS_TRAN)
                .map_err(native_error)?;
        }
        drop(replay);
        assert!(!can_borrow());
        c.native_restore(&image)?;
        assert!(can_borrow());
        c.native_snapshot();
        assert!(!can_borrow());
        Ok(())
    }

    #[test]
    fn mx_verified_charge_survives_history_rotation_and_midpoint_reuse() -> Result<()> {
        for workers in [1, 6, 12, 20] {
            let mut b = CircuitBuilder::with_mock_model("quadratic")?;
            b.set_osdi_bypass(false);
            let [p, mid] = ["p", "mid"].map(|s| b.node(s));
            b.resistor(mid, GROUND, 1.);
            b.resistor(p, GROUND, 1.);
            b.capacitor(mid, GROUND, 0.25);
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            let mut c = b.build()?;
            c.set_reduced_preset(Some(ReducedPreset::Mx {
                reference_max_step: 1.,
            }));
            c.reduced_newton = true;
            c.set_osdi_workers(workers);
            let mut sample = EndpointSample::default();

            let mut pinned = Vec::new();
            for step in 0..10 {
                let t = f64::from(step);
                let v = t / 8.;
                let history = [1. + 2f64.powi(-26) + 2f64.powi(-20), 1.25 * v];
                let (x, report) = c.reduced_stage(t, &[1., v], 1., &history)?.unwrap();
                let total = report
                    .balance
                    .as_ref()
                    .unwrap()
                    .total_charge
                    .as_ref()
                    .unwrap()
                    .as_ptr();
                let flow = report.balance.as_ref().unwrap().flow.as_ptr();
                let expected = [2f64.powi(-20), 0.25 * v];
                if step % 3 == 2 {
                    let mut out = [f64::NAN; 2];
                    let combine = |i: usize, q: f64| 1.3 * q + history[i];
                    c.stage_history(t, &x, report, &mut out, None, combine)?;
                    for i in 0..2 {
                        assert_eq!(out[i].to_bits(), combine(i, expected[i]).to_bits());
                    }
                } else {
                    c.sample_endpoint_into(t, &x, report, true, &mut sample)?;
                    assert_eq!(sample.charge.as_ptr(), total);
                    assert_eq!(sample.flow.as_ptr(), flow);
                    assert!(crate::sparse_lu::same_stamp(&sample.charge, &expected));
                    pinned.push((sample.native_truncation.clone().unwrap(), expected));
                }
                for (q, expected) in &pinned {
                    assert_eq!(q[mid.0].to_bits(), expected[mid.0].to_bits());
                    assert_eq!(q[x.len()].to_bits(), expected[p.0].to_bits());
                }
                c.recycle_solution(x);
            }
        }
        Ok(())
    }

    #[test]
    fn mx_resident_endpoint_requires_exclusive_uninterrupted_arena() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("pin");
        let mid = b.node("mid");
        b.resistor(pin, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        let mut c = b.build()?;
        c.set_reduced_preset(Some(ReducedPreset::Mx {
            reference_max_step: 1.,
        }));
        c.reduced_newton = true;
        let sample = || -> Result<_> {
            let (x, report) = c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.unwrap();
            assert!(report.balance.as_ref().unwrap().total_charge.is_some());
            c.sample_endpoint(0., &x, report, true)
        };
        let image = sample()?.native.unwrap();
        {
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            assert!(n.take_residency(&image));
            assert!(!n.take_residency(&image));
        }
        let current = sample()?.native.unwrap();
        assert!(!c
            .workspace
            .lock()
            .unwrap()
            .native
            .as_mut()
            .unwrap()
            .take_residency(&image));
        let next = sample()?.native.unwrap();
        drop(c.replay_circuit()?);
        assert!(!c
            .workspace
            .lock()
            .unwrap()
            .native
            .as_mut()
            .unwrap()
            .take_residency(&next));
        c.restore_rejected_trial(&Some(current))?;
        assert!(c.workspace.lock().unwrap().reduced_entry_image.is_none());
        let last = sample()?.native;
        c.restore_accepted_trial(&last)?;
        let w = c.workspace.lock().unwrap();
        assert!(Arc::ptr_eq(
            &w.reduced_entry_image.as_ref().unwrap().image,
            last.as_ref().unwrap()
        ));
        Ok(())
    }

    #[test]
    fn limiter_delta_keeps_signed_zero_and_clears_old_dirty_words() -> Result<()> {
        let c = Circuit::test_probe_bank(None)?;
        let image = c.native_snapshot().unwrap();
        let w = c.workspace.lock().unwrap();
        let mut arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
        let mut delta = LimiterRollback::default();
        arenas.workers = 12;
        delta.capture(&image, &mut arenas)?;
        assert_eq!(delta.dirty.indices(0, image.len()).count(), 0);
        assert!(delta.saved.is_empty());
        for (i, v) in [
            (0, -0.),
            (63, 0.125),
            (64, -0.125),
            (255, 1.),
            (256, -1.),
            (511, 0.25),
        ] {
            arenas.devices[i]
                .eval(&[v], 0., zams_osdi::abi::ANALYSIS_TRAN)
                .map_err(native_error)?;
        }
        delta.capture(&image, &mut arenas)?;
        assert_eq!(
            delta.dirty.indices(0, image.len()).collect::<Vec<_>>(),
            [0, 63, 64, 255, 256, 511]
        );
        // A second capture refreshes existing slots and adds a new one
        // without retaining dirty bits from the previous capture.
        arenas.devices[64]
            .restore(&image[64].1)
            .map_err(native_error)?;
        for (i, v) in [(255, -0.), (257, 0.75)] {
            arenas.devices[i]
                .eval(&[v], 0., zams_osdi::abi::ANALYSIS_TRAN)
                .map_err(native_error)?;
        }
        delta.capture(&image, &mut arenas)?;
        assert_eq!(
            delta.dirty.indices(0, image.len()).collect::<Vec<_>>(),
            [0, 63, 255, 256, 257, 511]
        );
        let before = arenas.snapshots();
        arenas.devices[65]
            .eval(&[0.5], 0., zams_osdi::abi::ANALYSIS_TRAN)
            .map_err(native_error)?;
        delta.restore(&image, &mut arenas)?;
        for (i, state) in before {
            assert!(crate::sparse_lu::same_stamp(
                arenas.devices[i].state_slice(),
                state.state_values()
            ));
        }
        arenas.restore(&image)?;
        delta.capture(&image, &mut arenas)?;
        assert_eq!(delta.dirty.indices(0, image.len()).count(), 0);
        delta.restore(&image, &mut arenas)?;
        for (i, state) in image.iter() {
            assert!(crate::sparse_lu::same_stamp(
                arenas.devices[*i].state_slice(),
                state.state_values()
            ));
        }
        Ok(())
    }

    #[test]
    fn reduced_history_reuses_limiter_images_and_rolls_back_exactly() -> Result<()> {
        use super::workspace_tests::ALLOCATIONS;
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let [pin, mid] = ["p", "mid"].map(|name| b.node(name));
        b.resistor(pin, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        for _ in 0..513 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let c = b.build()?;
        c.set_osdi_workers(4);
        let solve = || c.reduced_stage(0., &[0.; 2], 1., &[0.; 2]);
        for _ in 0..2 {
            let (x, report) = solve()?.unwrap();
            let mut w = c.workspace.lock().unwrap();
            w.newton_scratch.recycle(x);
            w.newton_scratch.recycle_balance(report.balance.unwrap());
        }
        ALLOCATIONS.set(Some(0));
        let result = solve();
        let allocations = ALLOCATIONS.take();
        assert!(result?.is_some());
        assert_eq!(allocations, Some(0));

        let bits = |n: &Native| {
            n.snapshots()
                .into_iter()
                .map(|(i, s)| (i, s.epoch(), s.state_values()[0].to_bits()))
                .collect::<Vec<_>>()
        };
        let before = {
            let mut w = c.workspace.lock().unwrap();
            // Fail the rank screen after the limited stamp writes its state.
            w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
            let n = w.native.as_ref().unwrap();
            for (i, arena) in n.pool.lock().unwrap().devices.iter_mut().enumerate() {
                let v = if i % 2 == 0 { -0. } else { 1. / 1024. };
                arena
                    .eval(&[v], 0., zams_osdi::abi::ANALYSIS_TRAN)
                    .map_err(native_error)?;
            }
            bits(n)
        };
        assert!(before.iter().any(|s| s.2 == (-0_f64).to_bits()));
        assert!(solve()?.is_none());
        let w = c.workspace.lock().unwrap();
        assert_eq!(bits(w.native.as_ref().unwrap()), before);
        Ok(())
    }

    #[test]
    fn reduced_newton_entry_probe_checks_peak_rms_and_live_defect() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-6, 1e-12, 1e-6)?;
        let pin = b.node("pin");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
        for i in 1..32 {
            let passive = b.node(&format!("passive{i}"));
            b.resistor(passive, GROUND, 1.);
        }
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        let mut reference = None;
        let k = 2f64.powi(26);
        for workers in [1, 12, 20] {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let zero = [0.; 32];
            c.reduced_stage(0., &zero, k, &zero)?.unwrap();
            let mut guess = zero;
            guess[31] = 5e-3;
            {
                let w = c.workspace.lock().unwrap();
                let plan = w.reduced.as_ref().unwrap();
                assert!(plan.nearby_predictor(&guess, 5e-3));
                guess[31] = guess[31].next_up();
                assert!(!plan.nearby_predictor(&guess, 5e-3));
                assert!(!plan.nearby_predictor(&[1.1e-3; 32], 5e-3));
                assert!(!plan.nearby_predictor(&[f64::NAN; 32], 5e-3));
            }
            guess[31] = 5e-3;
            let mut history = zero;
            history[0] = 1e-9;
            let before = c.newton_timing();
            let (x, report) = c.reduced_stage(1., &guess, k, &history)?.unwrap();
            assert!(report.metrics.reused_factor && report.balance.is_some());
            let after = c.newton_timing();
            assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 2);
            assert_eq!(after.osdi_newton_evals, before.osdi_newton_evals);

            // At 1 mV the predicted update is tiny. The changed slope
            // still violates the live defect bound, forcing a cold solve.
            guess = zero;
            guess[0] = 1e-3;
            let current = |v: f64| (1. + 2f64.powi(-26) + 64. * v) * v;
            history[0] = current(guess[0]) + 1e-8;
            let (y, report) = c.reduced_stage(2., &guess, k, &history)?.unwrap();
            assert_eq!(report.iterations, 1);
            assert!(!report.metrics.reused_factor && report.balance.is_some());
            assert!((current(y[0]) - history[0]).abs() < 1e-12);
            let timing = c.newton_timing();
            // The changed bias goes straight to the live stamp and SAMPLE.
            assert_eq!(timing.osdi_residual_evals - after.osdi_residual_evals, 1);
            assert_eq!(timing.osdi_newton_evals - after.osdi_newton_evals, 1);
            assert_eq!(timing.condense_fallbacks, 0);
            let bits = x.iter().chain(&y).map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    #[test]
    fn shamanskii_terminal_balance_miss_refreshes_at_probe_bias() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-6, 1e-12, 2e-5)?;
        let [pin, passive] = ["pin", "passive"].map(|n| b.node(n));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, GROUND, 1.);
        b.resistor(passive, GROUND, 1.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        // The 15 uV chord contracts and meets vntol but fails unlimited KCL.
        let drive = 1. / 2048.;
        let (x, report) = c
            .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[drive, 0.])?
            .unwrap();
        assert!(report.iterations > 2 && report.balance.is_some());
        let timing = c.newton_timing();
        assert!(timing.osdi_newton_evals >= 2);
        assert!(timing.osdi_residual_evals >= 4);
        assert_eq!(timing.condense_fallbacks, 0);
        let v = x[pin.0];
        assert!(((1. + 2f64.powi(-26) + 64. * v) * v - drive).abs() < 1e-8);
        Ok(())
    }

    #[test]
    fn reduced_newton_entry_chord_requires_matching_coefficient() -> Result<()> {
        let mut c = reduced_diode_mesh()?;
        c.chord_depth = 2;
        let (x, _) = c.reduced_stage(0., &[0.; 2], 1e9 + 1., &[0.; 2])?.unwrap();
        // Prime the carry with a single smooth correction.
        let (x, _) = c.reduced_stage(1e-9, &x, 1e9, &[0.; 2])?.unwrap();
        let before = c.workspace.lock().unwrap().lu_calls;
        let (x, report) = c.reduced_stage(2e-9, &x, 1e9, &[0., 1e-15])?.unwrap();
        assert_eq!(report.iterations, 1);
        assert!(report.metrics.reused_factor && report.balance.is_some());
        assert_eq!(c.workspace.lock().unwrap().lu_calls, before);
        let (_, report) = c.reduced_stage(3e-9, &x, 1e9 + 1., &[0., 1e-15])?.unwrap();
        assert!(!report.metrics.reused_factor);
        assert_eq!(c.newton_timing().condense_fallbacks, 0);
        Ok(())
    }

    #[test]
    fn reduced_newton_snapshot_and_checkpoint_restart_with_fresh_chords() -> Result<()> {
        use crate::{Config, Method, Simulator};
        let h = 2_f64.powi(-30);
        for chord_depth in [1, 2] {
            let config = Config {
                method: Method::Gear2,
                adaptive: false,
                initial_step: h,
                max_step: h,
                reduced_newton: true,
                chord_depth,
                ..Default::default()
            };
            let mut sim = Simulator::new(reduced_diode_mesh()?, config, vec![], true)?;
            // The second and third Gear steps have bit-identical k.
            sim.step(3. * h)?;
            sim.step(3. * h)?;
            let carry = |sim: &Simulator| {
                let w = sim.circuit.workspace.lock().unwrap();
                w.reduced.as_ref().unwrap().carry
            };
            assert_eq!(carry(&sim), Some(0));
            let mark = sim.snapshot()?;
            if chord_depth > 1 {
                assert_eq!(carry(&sim), None);
            }
            let checkpoint = sim.checkpoint(b"")?;
            let advance = |sim: &mut Simulator| -> Result<_> {
                let before = sim.circuit.newton_timing().chord_solves;
                sim.step(3. * h)?;
                let timing = sim.circuit.newton_timing();
                assert_eq!(timing.chord_solves, before);
                assert_eq!(timing.condense_fallbacks, 0);
                Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
            };
            let live = advance(&mut sim)?;
            sim.restore(&mark)?;
            assert_eq!(live, advance(&mut sim)?);
            sim.resume(&checkpoint)?;
            assert_eq!(live, advance(&mut sim)?);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_repivots_only_after_ordinary_iterations() {
        let mut progress = PivotProgress::default();
        let iterations = [
            false, false, true, true, false, false, true, false, true, false,
        ];
        let pivots: Vec<_> = iterations
            .into_iter()
            .enumerate()
            .filter_map(|(i, woke)| {
                let k = progress.iteration(i, woke);
                assert_eq!(k == 0, i == 0);
                (k == crate::sparse_lu::REPIVOT_ITER).then_some(i)
            })
            .collect();
        assert_eq!(pivots, [7]);
    }

    #[test]
    fn reduced_newton_dirty_columns_follow_the_factored_stamp() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, z, mid] = ["a", "z", "mid"].map(|name| b.node(name));
        b.resistor(a, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        b.resistor(z, GROUND, 1.);
        b.diode(a, z, 1e-6, 0.026);
        let c = b.build()?;
        c.reduced_stage(0., &[0.; 3], 1., &[0.; 3])?.unwrap();
        let mut w = c.workspace.lock().unwrap();
        let mut plan = w.reduced.take().unwrap();
        let j = plan.index[a.0];
        let slots: Vec<_> = plan
            .device_slots
            .iter()
            .enumerate()
            .filter_map(|(csr, slot)| (plan.devices.column_at(csr) == j).then_some(slot.csc))
            .collect();
        assert_eq!(slots.len(), 2);
        for off_diagonal in [0., -0.] {
            plan.values.copy_from_slice(&plan.factored);
            plan.values[slots[0]] = 2.;
            plan.values[slots[1]] = off_diagonal;
            assert!(plan.update_factor(&mut w, 1., 1).is_ok());
            // After the swap, values holds the previous factor's stamp.
            let mut changed = plan
                .device_slots
                .iter()
                .enumerate()
                .filter(|(_, slot)| {
                    plan.values[slot.csc].to_bits() != plan.factored[slot.csc].to_bits()
                })
                .map(|(csr, _)| plan.devices.column_at(csr));
            assert_eq!(changed.next(), Some(j));
            assert!(changed.all(|col| col == j));
            assert_eq!(plan.factored[slots[1]].to_bits(), off_diagonal.to_bits());
        }
        plan.values.copy_from_slice(&plan.factored);
        assert!(plan.update_factor(&mut w, 1., 2).is_ok());
        assert!(crate::sparse_lu::same_stamp(&plan.values, &plan.factored));
        plan.rhs.copy_from_slice(&[2., 0.]);
        assert!(plan.solve_correction(1, RankPolicy::Strict, None).is_ok());
        assert_eq!(plan.delta, [1., 0.]);
        Ok(())
    }

    #[test]
    fn reduced_jacobian_matches_full_stage_through_repivot_and_gp() -> Result<()> {
        use crate::{linear::ReducedPlan, profiling::StageTimings, sparse_lu::REPIVOT_ITER};

        // Independent two-row blocks leave room for a single dirty column.
        let mut b = CircuitBuilder::new();
        for i in 0..8 {
            let a = b.node(&format!("a{i}"));
            let z = b.node(&format!("z{i}"));
            let mid = b.node(&format!("mid{i}"));
            b.resistor(a, mid, 1.);
            b.resistor(mid, GROUND, 1.);
            b.resistor(z, GROUND, 1.);
            b.diode(a, z, 1e-6, 0.026);
        }
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        assert!(w.prepare_reduced(&c));
        let mut plan = w.reduced.take().unwrap();
        let n = plan.stage.h.dim();
        assert_eq!(n, 16);
        let symbolic = ReducedPlan::analyze(&plan.stage.h)?;
        let mut reference = symbolic.factorization(&plan.stage.h, 1)?;
        let full = reference.sparse_numeric().unwrap();
        let rhs: Vec<_> = (1..=n).map(|i| i as f64 / 7.).collect();
        let mut timings = StageTimings::default();
        // Swapping the first block consumes the reduced LU's weighted
        // rematch. Restoring a diagonal block then forces GP fallback.
        for (k, iter, block) in [
            (1., 0, [4., 1., 1., 4.]),
            (1., 1, [3., 1., 1., 4.]),
            (2., 0, [3., 1., 1., 5.]),
            (2., REPIVOT_ITER, [3., 1., 1., 5.]),
            (2., 1, [0., 2., 3., 0.]),
            (2., 2, [4., 0., 0., 5.]),
            (2., 3, [6., 0., 0., 5.]),
            (3., 0, [4., 1., 1., 4.]),
        ] {
            plan.values.as_chunks_mut::<4>().0.fill([4., 1., 1., 4.]);
            plan.values[..4].copy_from_slice(&block);
            full.update_stage(&plan.stage.h, Some(&plan.values), iter, None)?;
            assert!(timings
                .measure(|| plan.update_factor(&mut w, k, iter))
                .is_ok());
            let lu = plan.lu.factorization.sparse_numeric().unwrap();
            assert!(lu.matches_chord(k, &plan.factored));
            assert!(!lu.matches_chord(k + 1., &plan.factored));
            let mut expected = rhs.clone();
            let mut actual = rhs.clone();
            let mut work = vec![0.; n];
            full.solve(&mut expected, &mut work);
            lu.solve(&mut actual, &mut work);
            assert!(crate::sparse_lu::same_stamp(&actual, &expected));
            assert_eq!(lu.stats().factor_calls, full.stats().factor_calls);
        }
        assert!(timings.counters.helix_gp_fallbacks > 0);
        Ok(())
    }

    #[test]
    fn reduced_newton_candidate_solves_once() -> Result<()> {
        let mut c = reduced_diode_mesh()?;
        c.chord_depth = 0;
        let mut times = crate::profiling::StageTimings::default();
        let (_, report) = times
            .measure(|| c.reduced_stage(0., &[0.; 2], 1e9, &[0.; 2]))?
            .unwrap();
        assert!(report.balance.is_some());
        assert_eq!(times.counters.reduced_solves, report.iterations as u64);
        assert!(times.counters.residual_check_ns > 0);
        Ok(())
    }

    #[test]
    fn reduced_rank_rechecks_perturbed_chords_before_reusing_the_factor() -> Result<()> {
        use crate::profiling::{Other, StageTimings};
        let c = reduced_diode_mesh()?;
        let k = 1e9;
        c.reduced_stage(0., &[0.; 2], k, &[0.; 2])?.unwrap();
        let mut w = c.workspace.lock().unwrap();
        let plan = w.reduced.as_mut().unwrap();
        plan.chord = true;
        plan.values.copy_from_slice(&plan.factored);
        let slot = plan.device_slots[0].csc;
        let exact = plan.factored[slot];
        // A passing perturbation cannot certify another chord or the
        // unperturbed LU. Only the second exact stamp can skip the screen.
        for (value, hit) in [
            (exact.next_up(), false),
            (exact.next_up(), false),
            (exact, false),
            (exact, true),
        ] {
            plan.values[slot] = value;
            let mut timings = StageTimings::default();
            assert!(!timings.measure(|| plan.unresolved_rank(k, c.core.gmin)));
            assert_eq!(timings.other_entries(Other::InverseNorm1) == 0, hit);
        }
        Ok(())
    }

    #[test]
    fn deferred_rank_certifies_only_the_original_lu_and_preserves_delta() -> Result<()> {
        let c = reduced_diode_mesh()?;
        let k = 1e9;
        let gmin = c.core.gmin;
        c.reduced_stage(0., &[0.; 2], k, &[0.; 2])?.unwrap();
        let mut w = c.workspace.lock().unwrap();
        let mut plan = w.reduced.take().unwrap();
        plan.healthy_rank.clear();
        let generation = plan.factor_generation(k, gmin);
        let mut cert = FactorCertificate::Pending(generation);
        plan.chord = true;
        plan.values.fill(0.);
        plan.delta.fill(-0.);
        assert!(plan.certified_factor(&mut cert, k, gmin));
        assert!(matches!(cert, FactorCertificate::Healthy(g) if g == generation));
        assert!(plan.delta.iter().all(|v| v.to_bits() == (-0_f64).to_bits()));
        assert!(plan.unresolved_rank(k, gmin));
        assert!(!plan.certified_factor(&mut cert, k.next_up(), gmin));
        assert!(matches!(cert, FactorCertificate::Unavailable));
        plan.values.copy_from_slice(&plan.factored);
        assert!(plan.update_factor(&mut w, k, 1).is_ok());
        let mut stale = FactorCertificate::Pending(generation);
        assert!(!plan.certified_factor(&mut stale, k, gmin));
        assert!(plan.healthy_rank.is_empty());
        plan.row_norms[0][0] = f64::INFINITY;
        let mut failed = FactorCertificate::Pending(plan.factor_generation(k, gmin));
        assert!(!plan.certified_factor(&mut failed, k, gmin));
        assert!(matches!(failed, FactorCertificate::Failed(_)));
        Ok(())
    }

    #[test]
    fn reduced_newton_rank_memo_tracks_the_numeric_factor() -> Result<()> {
        use crate::profiling::{Other, StageTimings};
        let c = reduced_diode_mesh()?;
        let k = 1e9;
        let gmin = c.core.gmin;
        c.reduced_stage(0., &[0.; 2], k, &[0.; 2])?.unwrap();
        let mut w = c.workspace.lock().unwrap();
        let mut plan = w.reduced.take().unwrap();
        plan.values.copy_from_slice(&plan.factored);
        for iter in [1, crate::sparse_lu::REPIVOT_ITER] {
            // Even an identical restamp must revoke the prior check.
            assert!(plan.update_factor(&mut w, k, iter).is_ok());
            assert!(plan.healthy_rank.is_empty());
            let mut timings = StageTimings::default();
            assert!(!timings.measure(|| plan.unresolved_rank(k, gmin)));
            assert_eq!(timings.other_entries(Other::InverseNorm1), 1);
            plan.chord = true;
            let mut hit = StageTimings::default();
            assert!(!hit.measure(|| plan.unresolved_rank(k, gmin)));
            assert_eq!(hit.other_entries(Other::InverseNorm1), 0);
        }
        let first = plan.healthy_rank.clone();
        assert!(!plan.unresolved_rank(k, gmin.next_up()));
        assert_ne!(plan.healthy_rank, first);
        plan.row_norms[0][0] *= 2.;
        assert!(!plan.unresolved_rank(k, gmin));
        assert_ne!(plan.healthy_rank, first);
        // A changed chord can destroy rank even with the original LU.
        plan.values.fill(0.);
        assert!(plan.unresolved_rank(k, gmin));
        assert!(plan.healthy_rank.is_empty());
        Ok(())
    }

    #[test]
    fn reduced_newton_parallel_balance_checks_and_retains_every_row() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let n = 2 * crate::linear::CHUNK_ROWS + 1;
        for i in 0..n {
            let node = b.node(&format!("r{i}"));
            b.resistor(node, GROUND, 1.);
            b.capacitor(node, GROUND, 1.);
            if i == 0 {
                b.current(GROUND, node, Source::Dc(0.5));
            }
        }
        let c = b.build()?;
        let y = vec![1.; n];
        let mut history = vec![2.; n];
        history[0] = 1.5;
        for workers in [1, 4] {
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let plan = ReducedNewton::build(&c, workers, &w.matrix).unwrap();
            let (balance, woke) =
                c.reduced_balance(&mut w, 0., ReducedEndpoint::Sample(&y), &history, &plan, 1.)?;
            assert!(!woke);
            let balance = balance.unwrap();
            assert_eq!(balance.builtin_charge, y);
            assert_eq!(balance.flow[0], 0.5);
            assert_eq!(balance.flow[1..], y[1..]);
            history[n - 1] = 0.;
            let (balance, woke) =
                c.reduced_balance(&mut w, 0., ReducedEndpoint::Sample(&y), &history, &plan, 1.)?;
            assert!(balance.is_none() && !woke);
            history[n - 1] = 2.;
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_linear_stage_ignores_large_predictor() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, mid] = ["a", "mid"].map(|name| b.node(name));
        b.current(GROUND, a, Source::Dc(0.25));
        b.resistor(a, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        let c = b.build()?;
        let (x, report) = c.reduced_stage(0., &[1e30; 2], 1., &[0.; 2])?.unwrap();
        assert_eq!(x, [0.5, 0.25]);
        assert_eq!(report.iterations, 1);
        assert_eq!(c.newton_timing().condense_fallbacks, 0);
        Ok(())
    }

    #[test]
    fn reduced_newton_fallback_revokes_trial_candidates() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let a = b.node("a");
        b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.configure_tral(Some(Default::default()));
        let zero = c.initial();
        c.begin_tral(None, 1., false);
        assert!(c.reduced_stage(1., &zero, 1., &zero)?.is_some());
        // A second solve at the same trial endpoint fails after stamping.
        // The previous unlimited candidate can no longer be published.
        c.workspace
            .lock()
            .unwrap()
            .reduced
            .as_mut()
            .unwrap()
            .private_dx
            .clear();
        assert!(c.reduced_stage(1., &zero, 1., &zero)?.is_none());
        let image = c.finish_tral().unwrap();
        assert_eq!(image.step, 1);
        assert!(image.anchors[0].is_none());
        c.begin_tral(Some(&image), 2., false);
        assert!(c.reduced_stage(2., &zero, 1., &zero)?.is_some());
        let next = c.finish_tral().unwrap();
        assert_eq!(next.step, 2);
        assert!(next.anchors[0].is_some());
        assert_eq!(c.newton_timing().condense_fallbacks, 1);
        Ok(())
    }

    #[test]
    fn reduced_newton_wakes_bank_when_failed_row_has_no_device() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let [a, mid] = ["a", "mid"].map(|name| b.node(name));
        b.resistor(a, mid, 1.);
        for _ in 0..2 {
            b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
        }
        let mut c = b.build()?;
        c.configure_tral(Some(Default::default()));
        let zero = c.initial();
        c.begin_tral(None, 0., false);
        c.charges_at(0., &zero)?;
        let image = c.finish_tral().unwrap();
        c.begin_tral(Some(&image), 1., false);
        let mut failed = vec![false; zero.len()];
        failed[mid.0] = true;
        let mut w = c.workspace.lock().unwrap();
        let native = w.native.as_mut().unwrap();
        assert!(native.has_latent());
        assert!(!wake_failed_rows(native, &failed));
        assert!(native.has_latent());
        assert_eq!(native.tral_stats.defect_wakes, 0);
        failed[a.0] = true;
        assert!(wake_failed_rows(native, &failed));
        assert!(!native.has_latent());
        assert_eq!(native.tral_stats.defect_wakes, 1);
        Ok(())
    }

    #[test]
    fn reduced_newton_restarts_small_steps_after_tral_wake() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_newton_tolerances(1e-6, 1e-12, 2e-4)?;
        let [p, q, mid] = ["p", "q", "mid"].map(|name| b.node(name));
        for pin in [p, q] {
            b.resistor(pin, GROUND, 1000.);
            b.resistor(pin, mid, 500.);
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let circuit = b.build()?;
        let k = 2_f64.powi(20);
        // The zero-bias affine stamps miss kQ = v². Equal drives wake
        // both devices together, then the next small step still misses KCL.
        // Opposing drives keep q near zero until the correction at p wakes it.
        for (history, wakes) in [([1e-7, 1e-7, 0.], 1), ([2e-7, -1e-7, 0.], 2)] {
            let mut c = circuit.worker_clone()?;
            c.reduced_newton = true;
            c.configure_tral(Some(TralConfig::default()));
            c.begin_tral(None, 0., false);
            c.charges_at(0., &[0.; 3])?;
            let anchor = c.finish_tral().unwrap();
            c.begin_tral(Some(&anchor), 1. / k, false);
            let (x, report) = c.reduced_stage(1. / k, &[0.; 3], k, &history)?.unwrap();
            let stats = c.tral_stats();
            assert_eq!((stats.defect_wakes, stats.wake_events), (wakes, 2));
            assert_eq!(report.iterations, 3);
            assert!(report.balance.is_some());
            for i in [p.0, q.0] {
                let residual =
                    (1e-3 + 2_f64.powi(-26) + x[i]) * x[i] + (x[i] - x[mid.0]) / 500. - history[i];
                assert!(residual.abs() <= 1e-12);
            }
            assert_eq!(c.newton_timing().condense_fallbacks, 0);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_screens_cancelled_pivot_even_at_zero_residual() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, stub] = ["a", "stub"].map(|name| b.node(name));
        b.current(GROUND, a, Source::Dc(0.));
        b.resistor(a, stub, 1.);
        b.resistor(a, GROUND, 1e12);
        let c = b.build()?;
        assert!(c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.is_none());
        assert_eq!(c.newton_timing().condense_fallbacks, 1);
        Ok(())
    }

    #[test]
    fn reduced_newton_only_attaches_replayable_native_samples() -> Result<()> {
        for (model, reusable) in [("tnom", true), ("time_charge", false)] {
            let mut b = CircuitBuilder::with_mock_model(model)?;
            b.set_osdi_bypass(false);
            let [a, mid] = ["a", "mid"].map(|name| b.node(name));
            b.resistor(a, mid, 100.);
            b.resistor(mid, GROUND, 100.);
            b.add_osdi_instance("resistor", &[], &[], &[], &[a, GROUND], 25.)?;
            let mut c = b.build()?;
            let (_, report) = c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.unwrap();
            assert_eq!(report.balance.unwrap().generation.is_some(), reusable);
            assert!(c.tral_arena_stats()[0].active_evals > 0);
            c.configure_tral(Some(Default::default()));
            assert!(c.workspace.lock().unwrap().reduced.is_none());
            assert_eq!(c.tral_arena_stats()[0].active_evals, 0);
        }
        Ok(())
    }

    #[test]
    fn reduced_tral_mixed_mos1_keeps_refreshed_charge_and_replays_stale_midpoint() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let [p, d, mid] = ["p", "d", "mid"].map(|name| b.node(name));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        b.mos1(Mos1::new(crate::MosType::Nmos, d, d, GROUND, GROUND));
        b.resistor(d, mid, 1024.);
        b.resistor(mid, GROUND, 1024.);
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.configure_tral(Some(TralConfig::default()));
        let zero = c.initial();
        c.begin_tral(None, 0., false);
        c.charges_at(0., &zero)?;
        let image = c.finish_tral().unwrap();
        c.begin_tral(Some(&image), 1., false);
        // The zero-bias affine law gives Q = 0 even at the displaced solution.
        let history = [2f64.powi(-56), 0., 0.];
        let solve = || c.reduced_stage(1., &zero, 2f64.powi(20), &history);
        let (x, report) = solve()?.unwrap();
        assert!(report.balance.as_ref().unwrap().generation.is_none());
        let q = 2f64.powi(-20) * x[p.0] * x[p.0];
        assert_ne!(q, 0.);
        let before = c.tral_stats();
        let end = c.sample_endpoint(1., &x, report, true)?;
        assert_eq!(c.tral_stats(), before);
        assert_eq!(end.charge[p.0].to_bits(), q.to_bits());
        assert_eq!(
            end.native_truncation.unwrap()[x.len()].to_bits(),
            q.to_bits()
        );

        let (midpoint, report) = solve()?.unwrap();
        c.charges_at(1., &zero)?;
        let mut stored = [0.; 3];
        c.stage_history(1., &midpoint, report, &mut stored, None, |_, q| q)?;
        assert_eq!(stored[p.0].to_bits(), q.to_bits());
        assert_eq!(c.tral_stats().wake_events, 0);
        Ok(())
    }

    #[test]
    fn reduced_tral_shared_row_retains_charge_below_affine_roundoff() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let [p, n, mid] = ["p", "n", "mid"].map(|name| b.node(name));
        let bias = 2f64.powi(-45);
        for pin in [p, n] {
            b.voltage(pin, GROUND, Source::Dc(bias));
        }
        b.resistor(mid, GROUND, 1024.);
        for pin in [n, GROUND] {
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, pin], 27.)?;
        }
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.configure_tral(Some(TralConfig::default()));
        let mut x = c.initial();
        x[p.0] = bias;
        x[n.0] = bias - 2f64.powi(-12);
        c.begin_tral(None, 0., false);
        c.charges_at(0., &x)?;
        let image = c.finish_tral().unwrap();
        c.begin_tral(Some(&image), 1., false);
        // The first device's tangent gives -2^-44 at zero branch voltage.
        // Its native charge vanishes, exposing the second device's 2^-110.
        x[n.0] = bias;
        let (x, report) = c.reduced_stage(1., &x, 1., &[0.; 5])?.unwrap();
        let end = c.sample_endpoint(1., &x, report, true)?;
        let local = end.native_truncation.unwrap();
        assert_eq!(local[x.len()], 0.);
        assert_eq!(local[x.len() + 2], 2f64.powi(-110));
        assert_eq!(end.charge[p.0], local[x.len() + 2]);
        assert_eq!(c.tral_stats().wake_events, 0);
        Ok(())
    }

    fn anchored_endpoint_bank(
        mut b: CircuitBuilder,
        count: usize,
        workers: usize,
    ) -> Result<(Circuit, TralImage, Vec<f64>)> {
        let [still, moving, rail, mid] = ["still", "moving", "rail", "mid"].map(|s| b.node(s));
        let bias = 2f64.powi(-12);
        b.voltage(still, GROUND, Source::Dc(bias));
        b.voltage(moving, GROUND, Source::Dc(bias + 2f64.powi(-22)));
        b.voltage(rail, GROUND, Source::Dc(bias));
        b.resistor(mid, GROUND, 1024.);
        for i in 0..count {
            let pin = if i % 8 == 3 { moving } else { still };
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, rail], 27.)?;
        }
        let mut c = b.build()?;
        c.reduced_newton = true;
        c.set_osdi_workers(workers);
        c.configure_tral(Some(Default::default()));
        let mut x = c.initial();
        for pin in [still, moving, rail] {
            x[pin.0] = bias;
        }
        c.begin_tral(None, 0., false);
        c.charges_at(0., &x)?;
        let image = c.finish_tral().unwrap();
        Ok((c, image, x))
    }

    #[test]
    fn reduced_tral_indexed_endpoint_skips_stationary_rail_writers_zero_ulp() -> Result<()> {
        // Twenty full batches of displaced survivors, then a partial batch.
        let count = 20 * 16 * 8 + 5;
        let run = |workers| -> Result<_> {
            let b = CircuitBuilder::with_mock_model("quadratic")?;
            let (c, image, guess) = anchored_endpoint_bank(b, count, workers)?;
            c.begin_tral(Some(&image), 1., false);
            let before = c.tral_arena_stats();
            let (x, report) = c
                .reduced_stage(1., &guess, 1., &vec![0.; guess.len()])?
                .unwrap();
            assert!(report
                .balance
                .as_ref()
                .unwrap()
                .refreshed_generation
                .is_some());
            let stats = c.tral_stats();
            assert_eq!((stats.wake_events, stats.certify_evals), (0, 0));
            let end = c.sample_endpoint(1., &x, report, true)?;
            assert_eq!(stats, c.tral_stats());
            let local = end.native_truncation.unwrap();
            let next = c.finish_tral().unwrap();
            for (i, (a, b)) in before.iter().zip(c.tral_arena_stats()).enumerate() {
                let moving = i % 8 == 3;
                assert_eq!(b.active_evals - a.active_evals, u64::from(moving));
                let q = if moving { 2f64.powi(-64) } else { 0. };
                assert_eq!(local[x.len() + 2 * i], q);
                assert_eq!(local[x.len() + 2 * i + 1], -q);
                assert!(Arc::ptr_eq(
                    image.anchors[i].as_ref().unwrap(),
                    next.anchors[i].as_ref().unwrap()
                ));
            }
            let bits: Vec<_> = x
                .iter()
                .chain(&end.flow)
                .chain(&end.charge)
                .chain(local.iter())
                .map(|v| v.to_bits())
                .collect();
            Ok((bits, stats))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn reduced_tral_indexed_endpoint_propagates_compacted_batch_failure() -> Result<()> {
        // The V1 fixture stops at t=42 only on a four-lane call. Each
        // original tile has two moving devices, separated by latent hits.
        const CHILD: &str = "ZAMS_TEST_REDUCED_ENDPOINT_BATCH";
        if crate::solve_env::test_input(CHILD).is_none() {
            let status = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--exact", std::thread::current().name().unwrap()])
                .env(CHILD, "1")
                .env("ZAMS_OSDI_BATCH", "1")
                .status()
                .unwrap();
            assert!(status.success());
            return Ok(());
        }
        let library = crate::native::build_dir().join("endpoint_probe.osdi");
        crate::native::compile(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/support/mock_quadratic.c"),
            &library,
            &["-DMOCK_BATCH", "-DBATCH_PROBE"],
        );
        for workers in [1, 20] {
            let mut b = CircuitBuilder::new();
            // SAFETY: the in-tree fixture implements the V1 lane contract.
            unsafe { b.load_osdi_library(&library)? };
            let (c, image, guess) = anchored_endpoint_bank(b, 32, workers)?;
            c.begin_tral(Some(&image), 42., false);
            let result = c.reduced_stage(42., &guess, 1., &vec![0.; guess.len()]);
            assert!(result.is_err_and(|err| is_fatal_osdi_error(&err)));
            assert_eq!(c.newton_timing().condense_fallbacks, 0);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_reuses_schur_and_refreshes_interior_history() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, mid, z] = ["in", "mid", "out"].map(|name| b.node(name));
        b.current(GROUND, a, Source::Dc(1e-4));
        b.resistor(a, mid, 100.);
        b.resistor(mid, z, 100.);
        b.capacitor(mid, GROUND, 1e-12);
        b.resistor(z, GROUND, 100.);
        b.diode(z, GROUND, 1e-12, 0.026);
        let mut c = b.build()?;
        let full = c.worker_clone()?;
        c.reduced_newton = true;
        c.condense = true;
        let matrix = || {
            c.workspace
                .lock()
                .unwrap()
                .matrix
                .value_bits()
                .collect::<Vec<_>>()
        };
        let before = matrix();
        for (k, current) in [(1e10, 0.), (1e10, 1e-5), (2e10, 1e-5), (1e10, 0.)] {
            let history = [0., current, 0.];
            let (expected, _) = full.stage(0., &[0.; 3], k, &history, &Backend::Sparse)?;
            // Bypass the dispatch entirely to check the unmodified Newton
            // equations against the default path on an eligible topology.
            let (baseline, _) = full
                .newton(
                    0.,
                    &[0.; 3],
                    Equation::Transient(k, &history),
                    &Backend::Sparse,
                    &mut None,
                    &AtomicBool::new(false),
                )
                .map_err(|failure| failure.cause)?;
            assert!(expected
                .iter()
                .zip(baseline)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            let (actual, _) = c.stage(0., &[0.; 3], k, &history, &Backend::Sparse)?;
            assert!(expected
                .iter()
                .zip(actual)
                .all(|(a, b)| (a - b).abs() < 1e-12));
            assert_eq!(matrix(), before);
        }
        let w = c.workspace.lock().unwrap();
        assert!(w.condense.is_none() && w.sparse.sparse[0].is_none());
        let plan = w.reduced.as_ref().unwrap();
        assert_eq!(plan.interior, [mid.0]);
        let stats = plan.phases();
        assert_eq!(stats.cache_misses, 2);
        assert_eq!(stats.rhs_reductions, 4);
        assert_eq!(stats.endpoint_expansions, 4);
        Ok(())
    }

    #[test]
    fn reduced_newton_private_pair_history_bypasses_full_matrix() -> Result<()> {
        for mesh in [false, true] {
            let mut b = CircuitBuilder::with_mock_model("series2")?;
            let input = b.node("in");
            let out = b.node("out");
            b.current(GROUND, input, Source::Dc(1e-4));
            if mesh {
                let mid = b.node("mid");
                b.resistor(input, mid, 30.);
                b.capacitor(mid, GROUND, 1e-12);
                b.resistor(mid, out, 40.);
            } else {
                b.resistor(input, out, 70.);
            }
            b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
            let tap = Node(b.init.len() - 1);
            b.capacitor(tap, GROUND, 2e-12);
            let mut c = b.build()?;
            let full = c.worker_clone()?;
            c.condense = true;
            c.reduced_newton = true;
            let matrix = || {
                c.workspace
                    .lock()
                    .unwrap()
                    .matrix
                    .value_bits()
                    .collect::<Vec<_>>()
            };
            let before = matrix();
            let guess = vec![0.; c.core.init.len()];
            let mut history = guess.clone();
            let mut timings = crate::profiling::StageTimings::default();
            for source in [1e-5, 2e-5] {
                history[tap.0] = source;
                let stage = |c: &Circuit| c.stage(0., &guess, 1e9, &history, &Backend::Sparse);
                let (expected, _) = stage(&full)?;
                let (actual, _) = timings.measure(|| stage(&c))?;
                assert!(actual
                    .iter()
                    .zip(expected)
                    .all(|(a, b)| (a - b).abs() < 1e-12));
                assert_eq!(matrix(), before);
            }
            let w = c.workspace.lock().unwrap();
            assert_eq!(w.timing.condensed_rows, 2 + usize::from(mesh));
            assert_eq!(w.timing.condense_fallbacks, 0);
            assert!(w.condense.is_none() && w.sparse.sparse[0].is_none());
            let plan = w.reduced.as_ref().unwrap();
            assert_eq!(plan.private_count, 1);
            assert_eq!(plan.phases().endpoint_expansions, if mesh { 2 } else { 0 });
            let profile = w.reduced_profile.as_ref().unwrap();
            assert!(profile.active && profile.active_osdi > 0);
            assert_eq!(profile.timings.tral_active_blocks, profile.active_osdi);
        }
        Ok(())
    }

    fn biased_series(capacitive: bool) -> Result<(Circuit, Node, Vec<f64>)> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let [out, reference] = ["out", "ref"].map(|s| b.node(s));
        let branch = b.voltage(reference, GROUND, Source::Dc(1.));
        b.add_osdi_instance("series", &[], &[], &[], &[out, reference], 25.)?;
        if capacitive {
            // At k = 2^40, k*C = 2^20. The current moves out by only
            // 2^-54 V at a 1 V common bias, with zero charge history.
            b.capacitor(out, reference, 2_f64.powi(-20));
            b.current(reference, out, Source::Dc(2_f64.powi(-34)));
        } else {
            b.set_newton_tolerances(1e-6, 1e-24, 1e-6)?;
            b.current(reference, out, Source::Dc(1e-20));
        }
        let c = b.build()?;
        let mut bias = vec![1.; c.core.init.len()];
        bias[branch.0] = 0.;
        Ok((c, out, bias))
    }

    #[test]
    fn transient_source_update_uses_incident_charge_roundoff_only_in_reduced_mode() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let [pin, load] = ["pin", "load"].map(|name| b.node(name));
        let branch = b.voltage(pin, GROUND, Source::Dc(1.));
        b.capacitor(pin, GROUND, 2_f64.powi(-20));
        b.add_osdi_instance("resistor", &[], &[], &[], &[load, GROUND], 25.)?;
        let mut c = b.build()?;
        let k = 2_f64.powi(40);
        let stored = 2_f64.powi(20);
        let history = [stored, 0., 0.];
        // One ulp of k*Q exceeds abstol. A larger branch error must still
        // take a second Newton iteration even on the reduced fallback.
        for (reduced, ulps, iterations) in [(false, 1., 2), (true, 1., 1), (true, 32., 2)] {
            c.reduced_newton = reduced;
            let mut guess = [1., 0., 0.];
            guess[branch.0] = ulps * f64::EPSILON * stored;
            // The dense solve isolates the update test from the direct
            // sparse solver's independent near-endpoint chord check.
            let (y, report) = c
                .newton(
                    0.,
                    &guess,
                    Equation::Transient(k, &history),
                    &Backend::Auto,
                    &mut None,
                    &AtomicBool::new(false),
                )
                .map_err(|e| e.cause)?;
            assert_eq!(report.iterations, iterations, "{reduced} {ulps}");
            assert!(report.balance.is_some());
            assert_eq!(y[branch.0], 0.);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_class_b_physical_roundoff() -> Result<()> {
        let (mut c, out, bias) = biased_series(true)?;
        let k = 2_f64.powi(40);
        let history = vec![0.; bias.len()];
        let full = c.worker_clone()?;
        c.reduced_newton = true;
        let stage = |c: &Circuit| c.stage(0., &bias, k, &history, &Backend::Sparse);
        let (expected, _) = stage(&full)?;
        let (actual, _) = stage(&c)?;
        assert!(actual
            .iter()
            .zip(&expected)
            .all(|(a, b)| (a - b).abs() <= f64::EPSILON));
        let timing = c.newton_timing();
        assert_eq!(timing.condense_fallbacks, 0);
        assert_eq!(timing.condensed_rows, 2);
        assert_eq!(timing.osdi_newton_evals, 1);
        let w = c.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().unwrap();
        // The physical contact is 1/1024 S. A Schur tangent would instead
        // see the conductance through all three series resistors.
        let floor = w.transient_roundoff(out.0, &actual, &c.core, Some((plan, k, &plan.factored)));
        assert_eq!(
            floor,
            Some(8. * f64::EPSILON * (2. * (2_f64.powi(20) + 1. / 1024.)))
        );
        assert_eq!(
            floor,
            full.workspace
                .lock()
                .unwrap()
                .transient_roundoff(out.0, &expected, &full.core, None)
        );
        Ok(())
    }

    #[test]
    fn frozen_class_b_endpoint_uses_physical_roundoff() -> Result<()> {
        let (mut c, out, mut guess) = biased_series(true)?;
        c.reduced_newton = true;
        c.chord_depth = 3;
        // Force a nonterminal first correction. At the final 1 V common
        // bias the remaining current would move the node by only 2^-54 V.
        guess[out.0] += 0.005;
        let history = vec![0.; guess.len()];
        let (x, report) = c
            .reduced_stage(0., &guess, 2_f64.powi(40), &history)?
            .unwrap();
        assert_eq!(x[out.0], 1.);
        assert!(report.metrics.reused_factor);
        assert!(report.balance.unwrap().flow[out.0].abs() > c.current_tolerance());
        assert_eq!(c.newton_timing().osdi_newton_evals, 1);
        Ok(())
    }

    #[test]
    fn late_newton_tolerances_reach_native_setup_and_worker_replays() -> Result<()> {
        let mut builder = CircuitBuilder::with_mock_model("simparam")?;
        let out = builder.node("out");
        builder.current(GROUND, out, Source::Dc(2.));
        for key in ["abstol", "vntol"] {
            builder.add_osdi_instance(
                "simparam",
                &[],
                &[("key".into(), key.into())],
                &[],
                &[out, GROUND],
                27.,
            )?;
        }
        let (abstol, vntol) = (2.5e-14, 3.75e-8);
        builder.set_newton_tolerances(1e-4, abstol, vntol)?;
        let circuit = builder.build()?;
        for c in [circuit.worker_clone()?, circuit] {
            let bias = c.dc(0., &Backend::Sparse)?;
            for (i, expected) in [abstol, vntol].into_iter().enumerate() {
                let [value] = c.dc_opvars(i, &bias, ["value"])?;
                assert_eq!(value.map(f64::to_bits), Some(expected.to_bits()));
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_class_b_refreshes_shared_builtin_and_native_slopes() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        // SAFETY: the repository's resistor fixture implements the OSDI ABI.
        unsafe { b.load_osdi_library(crate::mock_fixture::compile_mock("tnom"))? };
        let out = b.node("out");
        b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
        b.add_osdi_instance("resistor", &[], &[], &[], &[out, GROUND], 25.)?;
        b.capacitor(out, GROUND, 1e-12);
        b.diode(out, GROUND, 1e-16, 0.026);
        b.mos1(Mos1::new(crate::MosType::Nmos, out, out, GROUND, GROUND));
        let c = b.build()?;
        let k = 1e9;
        let mut guess = c.initial();
        for current in [2e-4, 1.3e-3, 2e-4] {
            let mut history = vec![0.; guess.len()];
            history[out.0] = current;
            (guess, _) = c.reduced_stage(0., &guess, k, &history)?.unwrap();
            let w = c.workspace.lock().unwrap();
            let plan = w.reduced.as_ref().unwrap();
            let mut diag = k * 1e-12 + c.core.diodes[0].operating_point(&plan.x).2;
            // The drain and gate share the same row and column.
            let mos = &w.prepared[0].out;
            for pin in [0, 1, 4, 5] {
                diag += mos.jf[pin] + k * mos.jq[pin];
            }
            diag += 1. / 1024.;
            diag += 1. / 1000.;
            let mut physical = plan.physical_row(&c.core, k, out.0).unwrap();
            assert_eq!(physical.next().unwrap().1.to_bits(), diag.to_bits());
            assert_eq!(physical.next().unwrap().1, -1. / 1024.);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_class_b_rejects_corrupted_history() -> Result<()> {
        let (c, out, bias) = biased_series(true)?;
        let k = 2_f64.powi(40);
        let mut history = vec![0.; bias.len()];
        let (x, report) = c.reduced_stage(0., &bias, k, &history)?.unwrap();
        let balance = report.balance.unwrap();
        assert_eq!(balance.builtin_charge[out.0], 0.);
        assert!(balance.flow[out.0].abs() > c.current_tolerance());
        let mut w = c.workspace.lock().unwrap();
        let plan = w.reduced.take().unwrap();
        history[out.0] = 1e-7;
        let (balance, woke) =
            c.reduced_balance(&mut w, 0., ReducedEndpoint::Sample(&x), &history, &plan, k)?;
        assert!(balance.is_none() && !woke);
        Ok(())
    }

    #[test]
    fn reduced_newton_fails_balance_after_two_small_steps() -> Result<()> {
        // Without storage the same sub-ulp voltage motion cannot excuse
        // a persistent DC imbalance.
        let (c, _, bias) = biased_series(false)?;
        let mut w = c.workspace.lock().unwrap();
        let mut plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
        let history = vec![0.; bias.len()];
        assert!(matches!(
            plan.solve(
                &c,
                &mut w,
                0.,
                &bias,
                1.,
                ReducedHistory {
                    rhs: &history,
                    iteration: &[]
                }
            ),
            Err(ReducedFailure::Balance)
        ));
        assert_eq!(w.reduced_native_passes, 2);
        Ok(())
    }

    #[test]
    fn reduced_newton_preserves_strict_dc_corrections_at_zero_ulp() -> Result<()> {
        // Unrefined sparse substitution loses the tiny first voltage.
        // Nonlinear storage engages Newton without changing the DC tangent.
        let mut b = CircuitBuilder::new();
        let [a, d] = ["a", "d"].map(|name| b.node(name));
        let tiny = 2_f64.powi(-60);
        b.resistor(a, GROUND, 1.);
        b.vccs(a, GROUND, d, GROUND, 1.);
        b.vccs(d, GROUND, a, GROUND, 1.);
        b.vccs(d, GROUND, d, GROUND, tiny);
        b.current(GROUND, a, Source::Dc(1.));
        b.nonlinear_capacitor(NonlinearCapacitor::new(a, GROUND, 0.2, 0.05));
        let circuit = b.build()?;
        let mut reference = None;
        for enabled in [false, true] {
            let mut c = circuit.worker_clone()?;
            c.reduced_newton = enabled;
            c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
            let root = c.dc_newton(
                0.,
                &[0.; 2],
                &Backend::Sparse,
                DcTerms::CLEAN,
                &AtomicBool::new(false),
            )?;
            let mut w = c.workspace.lock().unwrap();
            if enabled {
                assert_eq!(w.newton_scratch.dc_csc, [1., 1., 1., tiny]);
            }
            let mut trace = w.newton_scratch.dc_trace.take().unwrap();
            assert_eq!(trace[1], [(-tiny).to_bits(), 1_f64.to_bits()]);
            trace.push(root.iter().map(|v| v.to_bits()).collect());
            assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_disabled_matches_full_newton_bits() -> Result<()> {
        let (mut c, out, bias) = biased_series(true)?;
        c.reduced_newton = false;
        let full = c.worker_clone()?;
        let mut history = vec![0.; bias.len()];
        for k in [2_f64.powi(40), 1e9] {
            let (actual, _) = c.stage(0., &bias, k, &history, &Backend::Sparse)?;
            let (expected, _) = full
                .newton(
                    0.,
                    &bias,
                    Equation::Transient(k, &history),
                    &Backend::Sparse,
                    &mut None,
                    &AtomicBool::new(false),
                )
                .unwrap();
            assert!(actual
                .iter()
                .zip(expected)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            history[out.0] = 0.125;
        }
        assert_eq!(c.workspace.lock().unwrap().reduced_native_passes, 0);
        Ok(())
    }

    #[test]
    fn reduced_newton_profiles_private_expansion_retry() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let out = b.node("out");
        b.current(GROUND, out, Source::Dc(1e-5));
        b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
        let mut c = b.build()?;
        c.reduced_newton = true;
        let mut timings = crate::profiling::StageTimings::default();
        let stage = || c.stage(0., &[0.; 3], 1e9, &[0.; 3], &Backend::Sparse);
        let (expected, _) = timings.measure(stage)?;
        // Simulate a missing output block after a successful reduced stage.
        // The full retry must restore the device and report exactly one miss.
        {
            let mut w = c.workspace.lock().unwrap();
            w.reduced.as_mut().unwrap().private_dx.clear();
        }
        let (actual, _) = timings.measure(stage)?;
        assert!(actual
            .iter()
            .zip(expected)
            .all(|(a, b)| (a - b).abs() < 1e-12));
        assert_eq!(c.newton_timing().condense_fallbacks, 1);
        let w = c.workspace.lock().unwrap();
        let profile = w.reduced_profile.as_ref().unwrap();
        assert!(profile.active && !profile.pending);
        assert_eq!(
            profile.fallbacks,
            FallbackCounts {
                private_expand: 1,
                ..Default::default()
            }
        );
        Ok(())
    }

    #[test]
    fn reduced_newton_private_osdi_rows_use_full_newton() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let [a, mid, z] = ["in", "mid", "out"].map(|name| b.node(name));
        b.voltage(a, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.1)]));
        b.resistor(a, mid, 100.);
        b.resistor(mid, z, 100.);
        b.capacitor(mid, GROUND, 1e-12);
        b.add_osdi_instance("series", &[], &[], &[], &[z, GROUND], 25.)?;
        // A second device consumes the first device's private tap.
        // Neither device can eliminate that shared row independently.
        let tap = Node(b.init.len() - 1);
        b.add_osdi_instance("series", &[], &[], &[], &[tap, GROUND], 25.)?;
        let c = b.build()?;
        assert_eq!(
            ReducedNewton::build(&c, 1, &c.workspace.lock().unwrap().matrix).unwrap_err(),
            "ClassC_osdi_ownership"
        );
        let run = |reduced_newton| -> Result<_> {
            let config = crate::Config {
                reduced_newton,
                ..Default::default()
            };
            let mut sim = crate::Simulator::new(c.worker_clone()?, config, vec![], true)?;
            sim.advance(1e-10)?;
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(false)?, run(true)?);
        Ok(())
    }

    fn mixed_circuit(passives: bool) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let [input, out, sense] = ["in", "out", "sense"].map(|s| b.node(s));
        b.voltage(input, GROUND, Source::Dc(0.5));
        b.current(GROUND, out, Source::Pwl(vec![(0., 0.), (1., 1e-5)]));
        b.vcvs(sense, GROUND, out, GROUND, 2.);
        // Exactly the same stencil as the grounded 2 kOhm resistor below.
        b.vccs(out, GROUND, out, GROUND, 0.0005);
        b.diode(out, GROUND, 1e-12, 0.026);
        b.nonlinear_capacitor(NonlinearCapacitor::new(out, input, 2e-9, 3e-9));
        if passives {
            b.resistor(input, out, 1000.);
            b.resistor(out, GROUND, 2000.);
            b.capacitor(out, GROUND, 1e-9);
            b.capacitor(input, out, 4e-9);
            b.capacitor(out, input, 5e-9);
        }
        b.build()
    }

    #[test]
    fn passive_rc_plus_independent_active_stamps_reconstruct_jacobians() -> Result<()> {
        let full = mixed_circuit(true)?;
        let active = mixed_circuit(false)?;
        let split = full.passive_linear_decomposition();
        assert_eq!(
            split.active,
            ActiveStampSummary {
                diodes: 1,
                devices: 1,
                voltage_sources: 1,
                current_sources: 1,
                controlled_sources: 2,
                ..Default::default()
            }
        );
        for bias in [-0.2, 0., 0.45] {
            let x = [0.5, bias, 2. * bias, 0., 0.];
            let (g, c) = full.transient_jacobians(0.25, &x)?;
            let (ga, ca) = active.transient_jacobians(0.25, &x)?;
            for (expected, mut sum, linear) in [(g, ga, &split.g_lin), (c, ca, &split.c_lin)] {
                for &(i, j, value) in linear {
                    sum.add(i, j, value);
                }
                for i in 0..x.len() {
                    for j in 0..x.len() {
                        let diff = (sum.get(i, j) - expected.get(i, j)).abs();
                        assert!(diff < 1e-13, "bias={bias}, ({i},{j}) diff={diff}");
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn passive_stiff_resistor_keeps_branch_current_equation() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.resistor(p, n, 1e-7);
        b.nonlinear_capacitor(NonlinearCapacitor::new(n, GROUND, 1e-9, 1e-9));
        let c = b.build()?;
        let split = c.passive_linear_decomposition();
        assert_eq!(
            split.g_lin,
            [
                (0, 2, 1.),
                (1, 2, -1.),
                (2, 0, 1.),
                (2, 1, -1.),
                (2, 2, -1e-7)
            ]
        );
        assert!(split.c_lin.is_empty());
        assert_eq!(split.active.devices, 1);
        Ok(())
    }

    #[test]
    fn behavioral_rc_stays_active_even_at_a_linear_bias() -> Result<()> {
        struct TimedRc([Node; 2]);
        impl DeviceEval for TimedRc {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                false // Linear in voltage, but time dependent.
            }
            fn has_nonlinear_charge(&self) -> bool {
                true
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                let v = p.x[0] - p.x[1];
                let g = 1. + p.time;
                let c = 2. + p.time;
                s.f.copy_from_slice(&[g * v, -g * v]);
                s.q.copy_from_slice(&[c * v, -c * v]);
                s.jf.copy_from_slice(&[g, -g, -g, g]);
                s.jq.copy_from_slice(&[c, -c, -c, c]);
                Default::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let pins = [p, GROUND];
        b.device(Box::new(TimedRc(pins)));
        let voltages = [-1., 0., 1.];
        b.tabulated_passive(
            crate::TabulatedPassive::resistor(pins, 300., &voltages, &[300.], &[1., 2., 4.])?,
            None,
        );
        b.tabulated_passive(
            crate::TabulatedPassive::capacitor(pins, 300., &voltages, &[300.], &[-1., 0., 3.])?,
            None,
        );
        let c = b.build()?;
        let split = c.passive_linear_decomposition();
        assert!(split.g_lin.is_empty() && split.c_lin.is_empty());
        assert_eq!(split.active.devices, 3);
        let (g, q) = c.transient_jacobians(0., &[0.])?;
        let (gt, qt) = c.transient_jacobians(1., &[0.])?;
        assert_eq!((g.get(0, 0), q.get(0, 0)), (1.5, 5.));
        assert_eq!((gt.get(0, 0), qt.get(0, 0)), (2.5, 6.));
        assert_eq!(split, c.passive_linear_decomposition());
        Ok(())
    }

    #[test]
    fn passive_queries_preserve_circuit_results_zero_ulp() -> Result<()> {
        let run = |inspect| -> Result<Vec<u64>> {
            let c = mixed_circuit(true)?;
            if inspect {
                let _ = c.passive_linear_decomposition();
            }
            let x = c.dc(0., &Backend::Sparse)?;
            let mut bits: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
            for t in [0., 0.25, 1.] {
                if inspect {
                    let _ = c.passive_linear_decomposition();
                    assert!(c.tral_block_activity_stats(&[], None)?.is_empty());
                }
                let (g, cap) = c.jacobians(t, &x)?;
                for matrix in [g, cap] {
                    for i in 0..x.len() {
                        bits.extend((0..x.len()).map(|j| matrix.get(i, j).to_bits()));
                    }
                }
                bits.extend(c.flow(t, &x)?.into_iter().map(f64::to_bits));
                let q = c.charges_at(t, &x)?;
                bits.extend(q.iter().map(|v| v.to_bits()));
                let history: Vec<_> = q.iter().map(|v| 1e6 * v).collect();
                let (y, _) = c.stage(t, &x, 1e6, &history, &Backend::Sparse)?;
                bits.extend(y.into_iter().map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(run(false)?, run(true)?);
        Ok(())
    }

    #[test]
    fn tral_activity_counts_each_instance_once_per_iteration() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("time_charge")?;
        let fixed = b.node("fixed");
        let moving = b.node("moving");
        for i in 0..65 {
            let pin = if i == 1 || i == 64 { moving } else { fixed };
            b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let mut c = b.build()?;
        c.configure_tral(Some(Default::default()));
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[0., 0.])?;
        let anchor = c.finish_tral().unwrap();
        c.begin_tral(Some(&anchor), 0.5, false);
        let before = c.tral_arena_stats();
        let x = [1e-4, 0.1];
        let q = c.charges_at(0.5, &x)?;
        let totals = c.tral_stats();
        let after = c.tral_arena_stats();
        // The first instance ran a time probe and still used its anchor.
        assert!(after[0].active_evals > before[0].active_evals);
        assert!(after[0].latent_hits > before[0].latent_hits);
        let block = |block, active, latent, idle| TralBlockActivityStats {
            block,
            active,
            latent,
            idle,
        };
        assert_eq!(
            c.tral_block_activity_stats(&before, None)?,
            [block(0, 1, 63, 0), block(1, 1, 0, 0)]
        );
        let ids: Vec<_> = (0..65)
            .map(|i| if i == 1 || i == 64 { 3 } else { 7 })
            .collect();
        assert_eq!(
            c.tral_block_activity_stats(&before, Some(&ids))?,
            [block(3, 2, 0, 0), block(7, 0, 63, 0)]
        );
        assert!(c
            .tral_block_activity_stats(&before, Some(&ids[1..]))
            .is_err());
        assert!(c.tral_block_activity_stats(&before[1..], None).is_err());
        let split = c.passive_linear_decomposition();
        assert!(split.g_lin.is_empty() && split.c_lin.is_empty());
        assert_eq!(split.active.osdi_instances, 65);
        assert_eq!(c.tral_stats(), totals);
        assert_eq!(c.tral_arena_stats(), after);
        let cached = c.charges_at(0.5, &x)?;
        assert!(cached
            .iter()
            .zip(q)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        assert_eq!(
            c.tral_block_activity_stats(&after, None)?,
            [block(0, 0, 0, 64), block(1, 0, 0, 1)]
        );
        c.finish_tral();
        c.configure_tral(None);
        assert!(c.tral_block_activity_stats(&after, None).is_err());
        Ok(())
    }
}

#[cfg(test)]
pub(crate) mod workspace_tests {
    use super::*;
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::cell::Cell;

    fn dynamic_floating_circuit(c: f64) -> Result<Circuit> {
        let mut builder = CircuitBuilder::with_mock_resistor()?;
        let [a, b, spare] = ["a", "b", "spare"].map(|name| builder.node(name));
        builder.capacitor(a, b, c);
        builder.capacitor(a, GROUND, c * 2_f64.powi(-60));
        for node in [a, b] {
            builder.resistor(node, GROUND, 2_f64.powi(30));
        }
        builder.add_osdi_instance("resistor", &[], &[], &[], &[spare, GROUND], 27.)?;
        builder.build()
    }

    #[test]
    fn dynamic_floating_jump_rejects_incompatible_net_charge() -> Result<()> {
        let c = 2_f64.powi(-20);
        let circuit = dynamic_floating_circuit(c)?;
        let x = circuit.initial();
        let target = [c * (1. + 2_f64.powi(-18)), -c, 0.];
        let err = circuit
            .jump_with_charge(0., &x, &target, &Backend::Auto)
            .unwrap_err();
        assert!(
            err.to_string()
                .contains("inconsistent floating capacitor terminal charges"),
            "{err}"
        );
        circuit.jump_with_charge(0., &x, &[c, -c, 0.], &Backend::Auto)?;
        Ok(())
    }

    #[test]
    fn floating_jump_follows_snapshots_and_checkpoints() -> Result<()> {
        use crate::{adjoint::AdjointTape, api::AmsError, Config, Simulator};

        // Scale the counterexample down so the rank-deficient projection
        // still needs recovery, but the net defect (2^-70 C) is below 1e-21 C.
        let c = 2_f64.powi(-52);
        let mut sim = Simulator::new(dynamic_floating_circuit(c)?, Config::default(), vec![], true)?;
        let before = sim.snapshot()?;
        let mut untagged = Vec::new();
        sim.save_analog(&mut untagged)?;
        sim.advance(1e-12)?;
        let mut seed = sim.jump_seed()?;
        seed.q_minus = [c * (1. + 2_f64.powi(-18)), -c, 0.].into();
        sim.jump_from(&seed)?;
        let time = sim.time;
        assert_eq!(sim.circuit.floating_jump, Some(time));
        // A start projection is published after the endpoint event.
        sim.circuit.record_floating_jump(0.);
        assert_eq!(sim.circuit.floating_jump, Some(time));
        let after = sim.snapshot()?;
        let portable = sim.checkpoint(&[])?;
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;

        sim.restore(&before)?;
        assert_eq!(sim.circuit.floating_jump, None);
        let mut worker = sim.worker_clone(&portable)?;
        let (mut restarted, _) = Simulator::from_analog_checkpoint(
            dynamic_floating_circuit(c)?,
            Config::default(),
            true,
            disk.as_slice(),
        )?;
        sim.restore(&after)?;
        for restored in [&mut sim, &mut worker, &mut restarted] {
            assert_eq!(restored.circuit.floating_jump, Some(time));
            assert_eq!(
                AdjointTape::record(restored, 2. * time).err(),
                Some(AmsError::FloatingChargeGroupAdjoint)
            );
        }
        restarted.restart_analog(untagged.as_slice())?;
        assert_eq!(restarted.circuit.floating_jump, None);
        Ok(())
    }

    #[test]
    fn floating_charge_components() -> Result<()> {
        let c = crate::parse_netlist(
            "Ca a 0 1p\nCb b 0 1p\nCw wl 0 1p\nVwl wl 0 1\nCz z 0 1p\nRx x 0 1k",
        )?;
        let n = c.initial().len();
        let [a, b, wl, z] = ["a", "b", "wl", "z"].map(|name| c.node(name).unwrap().0);
        let mut g = Matrix::new(n);
        g.add(wl, c.branch("vwl").unwrap().0, 1.);
        g.freeze();
        for shunt in [1., 1e-4, 1e-9, 0.] {
            let mut q = Matrix::new(n);
            q.add(a, a, 1. + shunt);
            q.add(a, b, -1.);
            q.add(b, a, -1.);
            q.add(b, b, 1.);
            q.freeze();
            let groups = c.floating_charge_components(&q, &g, JumpCharge::fixed(&vec![0.; n]));
            // wl is driven, x has no pattern, z is a patterned zero row.
            assert_eq!(groups.last().unwrap().rows, [z]);
            assert_eq!(groups.len(), if shunt == 1. { 1 } else { 2 });
            if shunt < 1. {
                assert_eq!(groups[0].rows, [a, b]);
                if shunt == 1e-4 {
                    assert!((groups[0].column_sums[&a] - shunt).abs() < 1e-15);
                } else {
                    assert!(groups[0].column_sums.is_empty());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn prediction_range_bounds_ground_and_rejects_nonfinite_updates() {
        for delta in [
            0.2_f64.next_up(),
            -0.21,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ] {
            let mut range = PredictionRange::default();
            range.include(delta);
            range.include(0.);
            assert!(!range.within_limit());
        }
        let mut range = PredictionRange::default();
        range.include(0.125);
        range.include(-0.075);
        assert!(range.within_limit());
        range.include(-0.076);
        assert!(!range.within_limit());
    }

    #[test]
    fn sparse_linear_charge_preserves_empty_rows_and_signed_zero() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rows: Vec<_> = (0..64).map(|_| b.private_node()).collect();
        b.capacitor(rows[63], GROUND, 1e-12);
        b.capacitor(rows[2], rows[3], 2e-12);
        for &pin in &rows {
            b.resistor(pin, GROUND, 1e3);
        }
        let c = b.build()?;
        let model = &c.core.q;
        assert_eq!(model.sparse_linear_rows, Some((1 << 63) | 12));
        let mut x = [-0.; 64];
        x[2] = 1.;
        for workers in [1, 20] {
            let mut charge = vec![1.; x.len()];
            c.builtin_charge_into(0., &x, workers, &mut charge, &mut FlowScratch::default())?;
            let mut rhs = [-0.; 64];
            model.subtract_rows(&x, 2., &mut rhs, workers)?;
            for i in 0..64 {
                assert_eq!(charge[i].to_bits(), model.linear_row(i, &x).to_bits());
                let mut expected = -0.;
                model.subtract_linear(i, &x, 2., &mut expected);
                assert_eq!(rhs[i].to_bits(), expected.to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn nine_bias_rank_checks_reuse_storage_and_reject_singular_pivots() -> Result<()> {
        use crate::linear::Reference;
        let verify = |a: &Matrix| {
            crate::sparse_lu::verify_blocks(
                a,
                &[0.; 3],
                &[-0.; 3],
                &[0.; 3],
                &[Reference::Ordinary; 3],
                true,
                RankPolicy::NonlinearNewton,
            )
        };
        let matrix = |i, j, g| {
            let mut a = Matrix::new(3);
            for k in 0..3 {
                a.add(k, k, 1.);
            }
            a.add(i, j, g);
            a.add(j, i, 1.);
            a
        };
        // Move the live block without changing dimension or nonzero count.
        for (i, j) in [(0, 1), (1, 2), (0, 2)] {
            let mut a = matrix(i, j, -1.);
            verify(&a)?;
            verify(&a)?;
            ALLOCATIONS.set(Some(0));
            let result = (0..9).try_for_each(|_| {
                a.add(i, j, -0.25);
                verify(&a)
            });
            let count = ALLOCATIONS.take();
            result?;
            assert_eq!(count, Some(0));
            assert!(verify(&matrix(i, j, 1.)).is_err());
            verify(&a)?;
        }
        Ok(())
    }

    #[test]
    fn flat_euler_ramp_preserves_negative_zero_history() -> Result<()> {
        let c = crate::parse_netlist("I1 0 out PWL(0 1 1 1 2 3)\nC1 out 0 1")?;
        let mut history = [-0.];
        assert!(!c.euler_ramp_history(0., 1., &mut history));
        assert_eq!(history[0].to_bits(), (-0_f64).to_bits());
        assert!(c.euler_ramp_history(1., 2., &mut history));
        assert_eq!(history[0], -1.);
        Ok(())
    }

    #[test]
    fn sine_offset_mismatch_uses_declared_bias_and_injection_sign() -> Result<()> {
        let run = |workers, offset: f64| -> Result<_> {
            let c = crate::parse_netlist(&format!(
                "V1 in 0 SIN({offset} 0.1 1G) AC 1
                 R1 in out 1k
                 R2 out 0 1k
                 I1 out 0 SIN(-0 1u 1G)"
            ))?;
            c.set_osdi_workers(workers);
            let output = (c.node("out").unwrap(), GROUND);
            let dc = c.dc_mismatch(
                output,
                &[DcMismatchAxis {
                    parameter: DcMismatchParameter::Primitive("V1.dc".into()),
                    sigma: 0.01,
                }],
                None,
                &Backend::Auto,
            )?;
            assert_eq!(dc.axes[0].nominal.to_bits(), offset.to_bits());
            assert_eq!(dc.output, 0.5 * offset);
            assert_eq!(dc.variance.sqrt(), 0.005);
            let current = c.dc_mismatch_projected(
                output,
                &[DcMismatchParameter::Primitive("i1.dc".into())],
                &[[(0, 1e-6)]],
                None,
                &Backend::Auto,
            )?;
            assert_eq!(
                current.parameters[0].nominal.to_bits(),
                (-0.0_f64).to_bits()
            );
            assert_eq!(current.parameters[0].derivative, -500.);
            let ac = c.ac_mismatch(
                &[1e6],
                output,
                &[AcMismatchParameter::Primitive("v1.dc".into())],
                &[[(0, 0.01)]],
                None,
                &Backend::Auto,
            )?;
            assert_eq!(ac.parameters[0].1.to_bits(), offset.to_bits());
            assert_eq!(ac.points[0].rms, 0.);
            Ok([dc.output, dc.variance, current.variance, ac.points[0].rms].map(f64::to_bits))
        };
        for offset in [-0.0, 1.] {
            assert_eq!(run(1, offset)?, run(20, offset)?);
        }
        Ok(())
    }

    #[test]
    fn sine_mismatch_preserves_phase_and_explicit_operating_bias() -> Result<()> {
        for (prefix, nominal, expected) in [("", 1., 1.5), ("DC 2 ", 2., 2.)] {
            let c = crate::parse_netlist(&format!("V1 a 0 {prefix}SIN(1 0.5 1meg 0 0 90)"))?;
            let point = c.dc_mismatch_projected(
                (c.node("a").unwrap(), GROUND),
                &[DcMismatchParameter::Primitive("v1.dc".into())],
                &[[(0, 0.01)]],
                None,
                &Backend::Auto,
            )?;
            assert_eq!(point.parameters[0].nominal, nominal);
            assert_eq!(point.output, expected);
        }
        Ok(())
    }

    #[test]
    fn dc_control_roundoff_is_limited_to_the_high_gain_law() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("input");
        let out = b.node("out");
        let other = b.node("other");
        b.voltage(input, GROUND, Source::Dc(1.));
        let gain = 1e8;
        let follower = b.vcvs(out, GROUND, input, out, gain);
        b.vcvs(other, GROUND, input, GROUND, 1.);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let mut x = c.dc(0., &Backend::Auto)?;
            assert!((x[out.0] - gain / (1. + gain)).abs() < 1e-15);
            assert!(c.dc_residual(0., &x)?[follower.0].abs() > 1e-9);
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            let bits = x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            x[other.0] += 1e-9;
            assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            x[other.0] = 1.;
            x[out.0] += 1e-12;
            assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn branch_update_roundoff_is_local_to_incident_kcl_rows() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        let drain = b.node("drain");
        let gate = b.node("gate");
        let supply = b.voltage(rail, GROUND, Source::Dc(48.));
        let control = b.voltage(gate, GROUND, Source::Dc(1.));
        b.resistor(rail, drain, 1e-3);
        let c = b.build()?;
        let mut x = c.initial();
        x[rail.0] = 48.;
        x[drain.0] = 48.;
        x[gate.0] = 1.;
        let mut w = c.workspace.lock().unwrap();
        w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
        let mut y = x.clone();
        // 8 eps * (48 kA + 48 kA) is about 1.7e-10 A.
        y[supply.0] = 1e-10;
        assert!(!c.small_update(&x, &y));
        assert!(c.deck_update(&x, &y, &mut w));
        y[supply.0] = 2e-10;
        assert!(!c.deck_update(&x, &y, &mut w));
        y[supply.0] = 0.;
        y[control.0] = 1e-10;
        assert!(!c.deck_update(&x, &y, &mut w));
        Ok(())
    }

    #[test]
    fn feedforward_transconductor_preserves_linear_rc_noise_stability() -> Result<()> {
        struct Tanh([Node; 2]);
        impl DeviceEval for Tanh {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn is_time_invariant(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn resist_entry(&self, row: usize, col: usize) -> bool {
                // Only dI(out)/dV(in) varies along the orbit.
                (row, col) == (1, 0)
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                let t = p.x[0].tanh();
                s.f[1] = 1e-3 * t;
                s.jf[2] = 1e-3 * (1. - t * t);
                Default::default()
            }
            fn noise_capability(&self) -> crate::NoiseCapability {
                crate::NoiseCapability::WhiteOnly
            }
            fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
                Ok(vec![(self.0[1], GROUND, 1e-22)])
            }
        }
        let run = |workers| -> Result<f64> {
            let mut b = CircuitBuilder::new();
            let [src, input, out] = ["s", "in", "out"].map(|name| b.node(name));
            let tone = crate::AnalyticWaveform::parse("sin", &[0., 0.2, 1e6], 1e-8, 1e-6)?;
            b.voltage(src, GROUND, Source::Analytic(tone));
            b.resistor(src, input, 1e3);
            b.resistor(out, GROUND, 1e3);
            for node in [input, out] {
                b.capacitor(node, GROUND, 1e-11);
            }
            b.device(Box::new(Tanh([input, out])));
            let c = b.build()?;
            c.set_osdi_workers(workers);
            let orbit = c.harmonic_balance(1e6, 5)?;
            let noise = c.hb_pnoise_devices(&orbit, 1e5, [(out, GROUND); 2])?;
            Ok(noise.output_psd[0][0].re)
        };
        let psd = run(1)?;
        assert!((psd / 1.325086355926544e-16 - 1.).abs() < 1e-3, "{psd}");
        assert_eq!(psd.to_bits(), run(20)?.to_bits());
        Ok(())
    }

    #[test]
    fn plateau_requires_bounded_voltage_updates_near_a_flat_cubic_root() -> Result<()> {
        struct Cubic([Node; 1]);
        impl DeviceEval for Cubic {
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
                let d = p.x[0] - 1.;
                s.f[0] = 1e-6 * d * d * d + 1e-12 * d;
                s.jf[0] = 3e-6 * d * d + 1e-12;
                Default::default()
            }
        }
        let run = |workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let v = b.node("v");
            b.device(Box::new(Cubic([v])));
            let c = b.build()?;
            c.set_osdi_workers(workers);
            let zero = c.initial();
            let dc = c.dc_newton(
                0.,
                &zero,
                &Backend::Auto,
                DcTerms::CLEAN,
                &AtomicBool::new(false),
            )?;
            let (tran, _) = c.stage(1., &zero, 1., &zero, &Backend::Auto)?;
            // The residual already fits the current tolerance 5 mV from the root.
            let roots = [dc[v.0], tran[v.0]];
            assert!(roots.iter().all(|v| (v - 1.).abs() < 1e-6), "{roots:?}");
            Ok(roots.map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn mos_48v_milliohm_supply_dc_and_transient() -> Result<()> {
        let run = |workers, intrinsic: bool| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let v = b.node("v");
            // Stamp the branch between the two voltages. Its milliamp
            // current is summed between two terms of about 48 kA.
            let branch = b.voltage(v, GROUND, Source::Dc(48.));
            let d = b.node("d");
            let g = b.node("g");
            b.resistor(v, d, 1e-3);
            b.voltage(g, GROUND, Source::Dc(1.91));
            let mut m = Mos1::new(crate::MosType::Nmos, d, g, GROUND, GROUND);
            if !intrinsic {
                m.cox = 0.;
            }
            let oxide = m.cox * m.w * m.l;
            b.mos1(m);
            let c = b.build()?;
            c.set_osdi_workers(workers);
            let dc = c.dc_newton(
                0.,
                &c.initial(),
                &Backend::Auto,
                DcTerms::CLEAN,
                &AtomicBool::new(false),
            )?;
            let (tran, report) = c
                .factored_stage(
                    1e-6,
                    &c.initial(),
                    1e6,
                    &c.initial(),
                    &Backend::Auto,
                    &mut None,
                )
                .map_err(|e| e.cause)?;
            assert!(c.dc_residual(0., &dc)?.iter().all(|r| r.abs() < 1e-12));
            assert!((dc[branch.0] + 2.088968e-3).abs() < 1e-11);
            // Without intrinsic charge the original 13-iteration roundoff
            // plateau remains. Ward–Dutton changes the drain current enough
            // to converge before reaching that plateau.
            assert_eq!(report.iterations, if intrinsic { 4 } else { 13 });
            // This stage starts with zero charge history. The saturated
            // drain holds -4/15 of Cox*W*L*Vov plus overlap and junction.
            let qd = -4. / 15. * oxide * (1.91 - 0.45)
                + 1e-15 * (48. - 1.91)
                + 1.6e-15 * (61_f64.sqrt() - 1.);
            assert!((tran[branch.0] - dc[branch.0] + 1e6 * qd).abs() < 2e-11);
            Ok(dc
                .iter()
                .chain(&tran)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        for intrinsic in [false, true] {
            assert_eq!(run(1, intrinsic)?, run(20, intrinsic)?);
        }
        Ok(())
    }

    #[test]
    fn capacitor_noops_leave_initial_state_and_storage_unchanged() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let n = b.node("n");
        b.ic(a, 0.75);
        b.capacitor(a, n, -0.);
        b.capacitor(a, a, 10e-15);
        b.capacitor_ic(a, n, 0., None)?;
        b.capacitor_ic(a, GROUND, 0., 0.)?;
        assert!(b.capacitor_ic(a, n, 0., 1.).is_err());
        assert!(b.capacitor_ic(a, a, 1e-12, 1.).is_err());
        assert!(b.caps.is_empty());
        let c = b.build()?;
        assert_eq!(c.initial(), [0.75, 0.]);
        assert!(c.core.capacitors.is_empty());
        assert_eq!(c.core.q.lin.nnz(), 0);
        Ok(())
    }

    #[test]
    fn capacitor_ic_seeds_only_active_capacitors() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.capacitor_ic(GROUND, n, 1e-12, -0.25)?;
        b.capacitor_ic(p, n, 1e-12, 0.5)?;
        assert!(b.capacitor_ic(p, n, 0., f64::NAN).is_err());
        assert!(b.capacitor_ic(p, p, -1e-15, None).is_err());
        assert_eq!(b.build()?.initial(), [0.75, 0.25]);
        Ok(())
    }

    #[test]
    fn capacitor_noops_still_validate_values_and_nodes() {
        for value in [-1e-15, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.capacitor(a, a, value);
            assert!(b.build().is_err(), "accepted {value}");
        }
        for (p, n, c) in [(GROUND, Node(1), 0.), (Node(1), Node(1), 1.)] {
            let mut b = CircuitBuilder::new();
            b.capacitor(p, n, c);
            assert!(b.build().is_err());
        }
    }

    #[test]
    fn linear_matrix_entry_reports_out_of_range_coordinates() {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, Node(3), 4.);
        assert_eq!(
            b.build().err(),
            Some(error(
                "invalid device parameter or node: conductance entry (0, 3) value=-0.25 dim=1"
            ))
        );

        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.capacitor(p, Node(1), 4.);
        assert_eq!(
            b.build().err(),
            Some(error(
                "invalid device parameter or node: capacitance entry (0, 1) value=-4 dim=1"
            ))
        );
    }

    #[test]
    fn linear_matrix_entry_reports_nonfinite_stamps() {
        for value in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            let control = b.node("control");
            b.vccs(p, GROUND, control, GROUND, value);
            assert_eq!(
                b.build().err(),
                Some(error(format!(
                    "invalid device parameter or node: conductance entry (0, 1) value={value} dim=2"
                )))
            );

            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.capacitor(p, GROUND, value);
            assert_eq!(
                b.build().err(),
                Some(error(format!(
                    "invalid device parameter or node: capacitance entry (0, 0) value={value} dim=1"
                )))
            );
        }
    }

    #[test]
    fn linear_matrix_entry_reports_invalid_resistance_and_reciprocal() {
        for r in [
            0.,
            -0.,
            -1.,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            f64::from_bits(1),
        ] {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.resistor(GROUND, p, r);
            b.node("later");
            let expected = format!(
                "invalid device parameter or node: conductance entry (0, 0) value={} dim=2 \
                 (resistance={r:?}, expected finite positive resistance and finite conductance)",
                1. / r
            );
            assert_eq!(b.build().err(), Some(error(expected)));
        }
    }

    #[test]
    fn stiff_diode_series_kvl_preserves_current_and_thermal_noise() -> Result<()> {
        let r = 2e-9;
        let voltage_psd = 4. * crate::device::BOLTZMANN * 300.15 * r;
        for level in [1, 3] {
            let c = crate::parse_netlist(&format!(
                "V1 a 0 0.6 AC 1\nD1 a 0 dm area=2\n.model dm D(level={level} rs=4n is=1e-14 cjo=1p)"
            ))?;
            let supply = c.branch("v1").unwrap();
            let j = c.diode_anode(0);
            let run = |workers| -> Result<_> {
                c.set_osdi_workers(workers);
                let x = c.dc(0., &Backend::Auto)?;
                let sources = c.diode_white_noise(0, &x).collect::<Vec<_>>();
                assert_eq!(sources.len(), 2);
                let (row, reference, psd) = sources[0];
                assert_eq!((reference, psd), (GROUND, voltage_psd));
                assert_eq!((sources[1].0, sources[1].1), (j, GROUND));
                let current = x[row.0];
                assert!(current > 1e-4 && current < 1e-3);
                assert!((current + x[supply.0]).abs() < 1e-15);
                assert!((0.6 - x[j.0] - r * current).abs() < 2e-16);
                if level == 1 {
                    // d(-I)/dRS = I * (dI/dV) / AREA.
                    let sens = c.dc_sensitivity((supply, GROUND), &Backend::Auto)?;
                    let i = sens
                        .parameters
                        .iter()
                        .position(|(k, _)| k == "d1.rs")
                        .unwrap();
                    let g = c.map_ac_frequencies(&[0.], None, workers, &Backend::Auto, |p| {
                        -p.x[supply.0].re
                    })?[0];
                    let expected = current * g / 2.;
                    assert!((sens.points[0].derivatives[i].re / expected - 1.).abs() < 1e-10);
                }
                let hz = [1e8];
                let y =
                    c.map_ac_frequencies(&hz, None, workers, &Backend::Auto, |p| p.x[supply.0])?[0];
                let noise =
                    c.ranked_noise_sweep(&hz, (supply, GROUND), "v1", 4, workers, &Backend::Auto)?;
                let series = noise[0]
                    .contributors
                    .iter()
                    .find(|(name, _)| matches!(name.as_ref(), "d1.rs" | "resistor[0]"))
                    .unwrap()
                    .1;
                assert!((series / (voltage_psd * y.abs().powi(2)) - 1.).abs() < 1e-10);
                Ok(x.into_iter()
                    .chain([y.re, y.im, series])
                    .map(f64::to_bits)
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn stiff_sidewall_and_bottom_resistors_drive_independent_noise_rows() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 a 0 0.4\nD1 a 0 dm area=2 pj=3\n.model dm D(rs=4n rsw=12n jsw=1e-15)",
        )?;
        let x = c.dc(0., &Backend::Auto)?;
        let sources = c.diode_white_noise(0, &x).collect::<Vec<_>>();
        assert_eq!(sources.len(), 4);
        assert_ne!(sources[0].0, sources[1].0);
        let mut history = vec![0.; x.len()];
        c.scatter_white_noise(0., &x, &[], None, &mut history, |_, density| density)?;
        for ((row, reference, psd), r) in sources[..2].iter().copied().zip([2e-9, 4e-9]) {
            assert_eq!(reference, GROUND);
            assert_eq!(psd, 4. * crate::device::BOLTZMANN * 300.15 * r);
            assert_eq!(history[row.0], psd);
        }
        Ok(())
    }

    #[test]
    fn foundry_gmin_tracks_each_active_intrinsic_path_once() -> Result<()> {
        // The private nodes follow the external anode in allocation order.
        for (area, rs, rsw, active) in [
            (1., 2., Some(4.), &[1, 2][..]),
            (1., 2., None, &[1]),
            (1., 0., Some(0.), &[0]),
            (0., 2., Some(4.), &[1]),
            (0., 2., Some(0.), &[0]),
            (0., 2., None, &[]),
        ] {
            for gmin in [0., 1e-6] {
                let mut b = CircuitBuilder::new();
                b.set_netlist_gmin(gmin)?;
                let p = b.node("p");
                let tt = 1e-9;
                b.diode_model(
                    p,
                    GROUND,
                    DiodeModel {
                        isat: 1e-30,
                        rs,
                        capacitance: DiodeCapacitance::new(0., 1., 0., 0.5, tt)?,
                        foundry: Some(crate::FoundryDiodeModel {
                            level: 3,
                            area,
                            pj: 1.,
                            jsw: 1e-30,
                            rsw,
                            ..Default::default()
                        }),
                        ..Default::default()
                    },
                )?;
                let c = b.build()?;
                let bias = vec![-0.5; c.initial().len()];
                let current = c.dc_residual(0., &bias)?;
                let charge = c.charges(&bias)?;
                for i in 0..bias.len() {
                    let on = active.contains(&i);
                    let expected = if on { -0.5 * gmin } else { 0. };
                    assert_eq!(c.diffusion_row(i), on);
                    assert!((current[i] - expected).abs() < 1e-16);
                    assert!((charge[i] - tt * expected).abs() < 1e-28);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bjt_diffusion_rows_use_only_active_prime_terminals() -> Result<()> {
        for tf in [0., 1e-9] {
            for tr in [0., 2e-9] {
                let mut b = CircuitBuilder::new();
                let pins = ["c", "b", "e", "s"].map(|name| b.node(name));
                let mut model = crate::BjtModel::default();
                for (name, value) in [
                    ("tf", tf),
                    ("tr", tr),
                    ("cje", 1e-12),
                    ("rc", 1.),
                    ("rb", 2.),
                    ("re", 3.),
                ] {
                    model.set(name, value)?;
                }
                let bjt =
                    Bjt::with_prime_nodes(crate::BjtType::Npn, pins, model, 300.15, 1., || {
                        b.private_node()
                    })?;
                let intrinsic = bjt.nodes()[..3].to_vec();
                b.bjt(bjt);
                let c = b.build()?;
                assert!(pins.iter().all(|n| !c.diffusion_row(n.0)));
                for (pin, on) in intrinsic
                    .iter()
                    .zip([tr != 0., tf != 0. || tr != 0., tf != 0.])
                {
                    assert_eq!(c.diffusion_row(pin.0), on);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn level_three_sidewall_only_diode_requires_perimeter_and_sidewall_terms() -> Result<()> {
        use crate::FoundryDiodeModel;
        let sidewall = FoundryDiodeModel {
            level: 3,
            area: 0.,
            pj: 2e-6,
            multiplier: 3.,
            jsw: 1e-9,
            cjp: 2e-9,
            mjsw: 0.,
            ..Default::default()
        };
        let build = |process| {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.diode_model(
                p,
                GROUND,
                DiodeModel {
                    foundry: Some(process),
                    ..Default::default()
                },
            )?;
            b.build()
        };
        let perimeter = sidewall.pj * sidewall.multiplier;
        let v = 0.2;
        for (jsw, cjp) in [
            (sidewall.jsw, 0.),
            (0., sidewall.cjp),
            (sidewall.jsw, sidewall.cjp),
        ] {
            let c = build(FoundryDiodeModel {
                jsw,
                cjp,
                ..sidewall
            })?;
            let expected = jsw * perimeter * (v / DiodeModel::default().vt).exp_m1();
            let i = c.dc_residual(0., &[v])?[0];
            assert!((i - expected).abs() <= 1e-12 * expected);
            assert_eq!(c.charges(&[v])?[0], cjp * perimeter * v);
        }
        for value in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(build(FoundryDiodeModel {
                pj: value,
                ..sidewall
            })
            .is_err());
            if value != 0. {
                assert!(build(FoundryDiodeModel {
                    area: value,
                    ..sidewall
                })
                .is_err());
            }
            let err = build(FoundryDiodeModel {
                multiplier: value,
                ..sidewall
            })
            .err()
            .unwrap();
            assert!(err.to_string().contains("m="), "{err}");
        }
        assert!(build(FoundryDiodeModel {
            jsw: 0.,
            cjp: 0.,
            ..sidewall
        })
        .is_err());
        Ok(())
    }

    #[test]
    fn invalid_diode_area_and_multiplier_fail_before_stamping() {
        let check = |area, multiplier, key| {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            let model = DiodeModel {
                rs: 1.,
                foundry: Some(crate::FoundryDiodeModel {
                    area,
                    multiplier,
                    ..Default::default()
                }),
                ..Default::default()
            };
            let err = b.diode_model(p, GROUND, model).unwrap_err();
            assert!(err.to_string().contains(key), "{err}");
            assert!(b.devices.is_empty() && b.resistors.is_empty());
        };
        for v in [0., -1., f64::NAN, f64::INFINITY] {
            check(v, 1., "area=");
            check(1., v, "m=");
        }
        check(f64::MAX, 2., "area*m=");
        check(f64::MIN_POSITIVE, f64::MIN_POSITIVE, "area*m=");
    }

    #[test]
    fn invalid_mos1_dimensions_fail_before_evaluation() {
        for v in [0., -1., f64::NAN, f64::INFINITY] {
            for key in ["w", "l"] {
                for boxed in [false, true] {
                    let mut b = CircuitBuilder::new();
                    let d = b.node("d");
                    let mut m = Mos1::new(crate::MosType::Nmos, d, GROUND, GROUND, GROUND);
                    if key == "w" {
                        m.w = v;
                    } else {
                        m.l = v;
                    }
                    if boxed {
                        b.device(Box::new(m));
                    } else {
                        b.named_mos1("m_bad", m);
                    }
                    let err = b.build().unwrap_err().to_string();
                    assert!(err.contains(&format!("MOS1 {key}")), "{err}");
                    assert!(boxed || err.contains("m_bad"), "{err}");
                }
            }
        }
    }

    #[test]
    fn shooting_limits_foundry_and_mos1_junctions() -> Result<()> {
        use crate::MosType::{Nmos, Pmos};

        // Isolate each junction so another device cannot supply the limit.
        let check = |c: Circuit, forward: f64| {
            assert!(c.has_pn_junctions());
            let x = c.initial();
            let mut y = x.clone();
            let v = c.node("v").unwrap();
            y[v.0] = forward;
            let alpha = c.junction_damping(&x, &y);
            assert!(alpha > 0. && alpha < 1., "{alpha}");
            y[v.0] = -forward;
            assert_eq!(c.junction_damping(&x, &y), 1.);
        };
        for deck in [
            "D1 v 0 dm\n.model dm D(level=3 is=1e-14)",
            "D1 v 0 dm pj=1\n.model dm D(is=0 jsw=1e-14 rs=10 rsw=0)",
        ] {
            check(crate::parse_netlist(deck)?, 2.);
        }
        for (kind, forward) in [(Nmos, -2.), (Pmos, 2.)] {
            let mut b = CircuitBuilder::new();
            let v = b.node("v");
            let (d, s) = if kind == Nmos {
                (v, GROUND)
            } else {
                (GROUND, v)
            };
            b.mos1(Mos1::new(kind, d, GROUND, s, GROUND));
            check(b.build()?, forward);
        }
        Ok(())
    }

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
    fn modified_newton_rolls_back_a_divergent_chord_on_a_flat_segment() -> Result<()> {
        // In units of H, fresh Newton takes 0 -> 1024 -> 1023.5. The
        // residual drops from 1024 to 4, qualifying for reuse, but the
        // old unit slope sends the chord to 1020, where the slope is zero.
        const H: f64 = 1. / 262144.;
        struct Pwl {
            node: [Node; 1],
            plateau: f64,
        }
        impl DeviceEval for Pwl {
            fn nodes(&self) -> &[Node] {
                &self.node
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                let v = p.x[0];
                (s.f[0], s.jf[0]) = if v < 1012. * H {
                    (v, 1.)
                } else if v < 1017. * H {
                    let slope = (self.plateau - 1012. * H) / (5. * H);
                    (1012. * H + slope * (v - 1012. * H), slope)
                } else if v < 1024. * H - (1028. * H - self.plateau) / 8. {
                    (self.plateau, 0.)
                } else {
                    (1028. * H + 8. * (v - 1024. * H), 8.)
                };
                Default::default()
            }
        }
        // At 1020 the residual either grows to 12 or shrinks to 2.
        // The latter needs rollback on the singular factorization itself.
        for plateau in [1012. * H, 1022. * H] {
            let mut builder = CircuitBuilder::new();
            let out = builder.node("out");
            builder.device(Box::new(Pwl {
                node: [out],
                plateau,
            }));
            let circuit = builder.build()?;
            let run = |workers, full_newton| -> Result<_> {
                let c = circuit.worker_clone()?;
                c.set_osdi_workers(workers);
                c.workspace.lock().unwrap().full_newton = full_newton;
                let (x, _) = c.stage(1., &[0.], 1., &[1024. * H], &Backend::Sparse)?;
                Ok(x[0].to_bits())
            };
            let expected = run(1, true)?;
            assert_eq!(expected, (1023.5 * H).to_bits());
            for workers in [1, 20] {
                assert_eq!(run(workers, false)?, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn modified_newton_refreshes_on_slow_contraction_limiting_and_nonfinite_stamps() -> Result<()> {
        // The first step crosses a kink at 2 mV. With the new slope, one
        // correction and one verification solve suffice to finish the stage.
        struct Kink {
            node: [Node; 1],
            gain: f64,
            limit: bool,
        }
        impl DeviceEval for Kink {
            fn nodes(&self) -> &[Node] {
                &self.node
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                let v = p.x[0];
                s.f[0] = v;
                s.jf[0] = 1.;
                if v > 0.002 {
                    // Keep the residual finite for the invalid derivative
                    // case so a residual-only check cannot hide a bad stamp.
                    if self.gain.is_finite() {
                        s.f[0] += self.gain * (v - 0.002);
                    }
                    s.jf[0] += self.gain;
                }
                crate::EvalFlags {
                    limited: self.limit && p.enable_lim && v >= 0.004,
                    ..Default::default()
                }
            }
        }

        for (gain, limit) in [(0.25, false), (0.001, true), (f64::NAN, false)] {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.device(Box::new(Kink {
                node: [out],
                gain,
                limit,
            }));
            let c = b.build()?;
            for backend in [Backend::Auto, Backend::Sparse] {
                let result = c.factored_stage(1., &[0.], 1., &[0.004], &backend, &mut None);
                if gain.is_nan() {
                    assert!(result.is_err());
                    continue;
                }
                let (x, report) = result.map_err(|e| e.cause)?;
                assert_eq!(report.iterations, 3);
                assert!((x[0] - (0.004 + gain * 0.002) / (1. + gain)).abs() < 1e-15);
                if backend == Backend::Sparse {
                    assert!(c.sparse_calls().1 >= 1);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn sparse_newton_ladder_preserves_dc_and_transient_bits() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let nodes: [Node; 4] = std::array::from_fn(|_| b.private_node());
        b.current(
            GROUND,
            nodes[0],
            Source::Pwl(vec![(0., 0.8), (1., 0.1), (2., 0.9)]),
        );
        for (i, &node) in nodes.iter().enumerate() {
            if i > 0 {
                b.resistor(nodes[i - 1], node, 0.7);
            }
            b.resistor(node, GROUND, 3.);
            b.diode(node, GROUND, 1e-7, 0.04);
            b.nonlinear_capacitor(NonlinearCapacitor::new(node, GROUND, 0.2, 0.05));
        }
        let circuit = b.build()?;
        // All four nodes, captured before workspace reuse. The last step
        // changes both the source direction and the integration coefficient.
        let expected = [
            [
                0x3fe31b988a5e8e4b,
                0x3fd8eb7ed38701c9,
                0x3fd183b709b123ce,
                0x3fcc666a033124b1,
            ],
            [
                0x3fe0fa3a5fe900d6,
                0x3fd6d1e0f14757f6,
                0x3fd064af5d87d102,
                0x3fcaed9e8e53702b,
            ],
            [
                0x3fd3a62837fa7c38,
                0x3fce6fd972b6a0ea,
                0x3fc8237bb4ed3b0d,
                0x3fc4f6325f354741,
            ],
            [
                0x3fe32113ea022ef3,
                0x3fd7bddaa14cd1ce,
                0x3fd016f97bcbb862,
                0x3fc98e52c186b31e,
            ],
        ];
        let bits = |x: &[f64]| nodes.map(|node| x[node.0].to_bits());
        let mut first_worker_trace: Option<Vec<[u64; 4]>> = None;
        for workers in [1, 20] {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.dc(0., &Backend::Sparse)?;
            let mut trace = vec![bits(&x)];
            #[cfg(all(target_os = "linux", target_env = "gnu"))]
            assert_eq!(bits(&x), expected[0]);
            #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
            for (g, w) in bits(&x).into_iter().zip(expected[0]) {
                assert!(g.abs_diff(w) <= 8, "dc drift > 8 ULP: {g} vs {w}");
            }
            let mut t = 0.;
            for (step, k) in [2., 2., 1.].into_iter().enumerate() {
                let mut history = c.charges_at(t, &x)?;
                for q in &mut history {
                    *q *= k;
                }
                t += 1. / k;
                ALLOCATIONS.set(Some(0));
                let stage = c.factored_stage(t, &x, k, &history, &Backend::Sparse, &mut None);
                let count = ALLOCATIONS.take().unwrap();
                let (next, report) = stage.map_err(|e| e.cause)?;
                assert!(report.iterations > 3);
                trace.push(bits(&next));
                #[cfg(all(target_os = "linux", target_env = "gnu"))]
                assert_eq!(bits(&next), expected[step + 1]);
                #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
                for (g, w) in bits(&next).into_iter().zip(expected[step + 1]) {
                    assert!(g.abs_diff(w) <= 8, "step {step} drift > 8 ULP: {g} vs {w}");
                }
                if step > 0 {
                    // Only the owned solution, charge and flow leave the workspace.
                    assert!(
                        count <= 3,
                        "{count} allocations at t={t}, {workers} workers"
                    );
                }
                x = next;
            }
            if let Some(prev) = &first_worker_trace {
                assert_eq!(prev, &trace, "1T vs 20T bit-exact mismatch");
            } else {
                first_worker_trace = Some(trace);
            }
        }
        Ok(())
    }

    #[test]
    fn only_early_transient_newton_can_skip_the_linear_residual() {
        use RankPolicy::{InteriorNewton, NonlinearNewton, Strict};
        let tran = Equation::Transient(1., &[]);
        for iter in 0..=4 {
            let step = Some(iter);
            assert_eq!(
                tran.rank_policy(true, true, step),
                if iter < 3 {
                    InteriorNewton
                } else {
                    NonlinearNewton
                }
            );
            assert_eq!(tran.rank_policy(true, false, step), NonlinearNewton);
            assert_eq!(tran.rank_policy(false, true, step), Strict);
            assert_eq!(
                Equation::Dc(DcTerms::CLEAN).rank_policy(true, true, step),
                NonlinearNewton
            );
            assert_eq!(
                Equation::Differentiated(&[]).rank_policy(true, true, step),
                Strict
            );
        }
        assert_eq!(tran.rank_policy(true, true, None), NonlinearNewton);
    }

    #[test]
    fn sparse_activity_first_correction_preserves_zero_signs_without_allocation() -> Result<()> {
        const N: usize = 512;
        let mut a = Matrix::new(N);
        let mut values = [2.; N];
        values[1] = -2.;
        for (i, &d) in values.iter().enumerate() {
            a.add(i, i, d);
        }
        a.freeze();
        let mut rhs = [-0.; N];
        rhs[0] = 4.;
        for workers in [1, 20] {
            let mut f = Factorization::symbolic_sparse(&a, workers, &Default::default())?;
            let lu = f.sparse_numeric().unwrap();
            lu.factor_csc(&values)?;
            let mut x = Vec::with_capacity(N);
            ALLOCATIONS.set(Some(0));
            let result = lu.solve_csc_into(
                &a,
                &values,
                &rhs,
                workers,
                &mut x,
                RankPolicy::InteriorNewton,
            );
            let count = ALLOCATIONS.take();
            result?;
            assert_eq!(count, Some(0));
            for ((&v, &b), &d) in x.iter().zip(&rhs).zip(&values) {
                assert_eq!(v.to_bits(), (b / d).to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn sparse_newton_reuses_compensated_residual_and_correction() -> Result<()> {
        // The first substitution rounds away the small voltage in row 0.
        // The homogeneous second equation then needs a compensated correction.
        let tiny = 2_f64.powi(-60);
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(0, 1, 1.);
        a.add(1, 0, 1.);
        a.add(1, 1, tiny);
        a.freeze();
        for workers in [1, 20] {
            let mut factors = Factorization::symbolic_sparse(&a, workers, &Default::default())?;
            let csc = [1., 1., 1., tiny];
            let mut x = Vec::new();
            for direct in [false, true] {
                for (step, drive) in [1., -2., 0.5].into_iter().enumerate() {
                    let rhs = [drive, 0.];
                    let lu = factors.sparse_numeric().unwrap();
                    lu.update_stage(&a, direct.then_some(&csc), step, None)?;
                    let mut raw = rhs;
                    lu.solve(&mut raw, &mut [0.; 2]);
                    assert_eq!(raw[0], 0.);
                    if direct {
                        // On the same stamp only the interior solve can skip
                        // refinement. A strict RHS must still get it below.
                        lu.solve_csc_into(
                            &a,
                            &csc,
                            &rhs,
                            workers,
                            &mut x,
                            RankPolicy::InteriorNewton,
                        )?;
                        assert_eq!(x, raw);
                    }
                    ALLOCATIONS.set(Some(0));
                    if direct {
                        lu.solve_csc_into(&a, &csc, &rhs, workers, &mut x, RankPolicy::Strict)?;
                    } else {
                        x = factors.solve_checked_into(&a, &rhs, x)?.0;
                    }
                    let count = ALLOCATIONS.take();
                    if step > 0 {
                        assert_eq!(count, Some(0));
                    }
                    assert_eq!(x[0].to_bits(), (-tiny * drive).to_bits());
                    assert_eq!(x[1].to_bits(), drive.to_bits());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn sparse_newton_parallel_reductions_reuse_workspace() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.private_node();
        b.resistor(rail, GROUND, 1.);
        b.diode(rail, GROUND, 1e-8, 0.03);
        // One-way coupling splits both substitution and residual assembly
        // into fixed 256-term segments on the same row.
        for i in 0..2560 {
            let p = b.private_node();
            b.resistor(p, GROUND, 1.);
            b.capacitor(p, GROUND, 0.25);
            b.current(GROUND, p, Source::Dc(0.5 + 0.01 * (i % 7) as f64));
            b.vccs(GROUND, rail, p, GROUND, 0.001);
        }
        let circuit = b.build()?;
        let mut reference = Vec::new();
        for workers in [1, 20] {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            let dc = c.dc(0., &Backend::Sparse)?;
            trace.extend(dc.iter().map(|v| v.to_bits()));
            let zero = c.initial();
            for (step, k) in [1., 2., 1.].into_iter().enumerate() {
                ALLOCATIONS.set(Some(0));
                let stage = c.factored_stage(1., &zero, k, &zero, &Backend::Sparse, &mut None);
                let count = ALLOCATIONS.take();
                let (x, report) = stage.map_err(|e| e.cause)?;
                assert!(report.iterations > 3);
                if step > 0 {
                    // No prepared devices here, only the solution escapes.
                    assert_eq!(count, Some(1), "{workers} workers, k={k}");
                }
                trace.extend(x.iter().map(|v| v.to_bits()));
            }
            if workers == 1 {
                reference = trace;
            } else {
                assert_eq!(trace, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn modified_newton_preserves_driven_replay() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        let out = b.node("out");
        b.resistor(rail, GROUND, 1.);
        b.l2e(SsL2e::new(rail, out, GROUND, 50., Coupling::Lumped));
        b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 1., 0.1));
        let c = b.build()?;
        for backend in [Backend::Auto, Backend::Sparse] {
            let run = |full_newton| -> Result<_> {
                let c = c.worker_clone()?;
                c.workspace.lock().unwrap().full_newton = full_newton;
                let mut history = vec![0.; c.initial().len()];
                history[out.0] = 1e-4;
                let (x, _) = c.stage(1., &c.initial(), 1., &history, &backend)?;
                assert!(x[out.0] > 0.);
                Ok((
                    x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                    c.sparse_calls(),
                ))
            };
            assert_eq!(run(true)?, run(false)?);
        }
        Ok(())
    }

    #[test]
    fn modified_newton_keeps_parallel_charge_order_across_step_changes() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        // Fill all twenty evaluation partitions on the same physical row.
        for _ in 0..20 * 128 {
            b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 1e-4, 1e-6));
        }
        let c = b.build()?;
        let run = |workers, backend| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            for k in [1., 2., 0.5, 1.] {
                let (x, metrics) = c.stage(1., &[0.], k, &[1e-4], &backend)?;
                assert_eq!(metrics.reused_factor, backend == Backend::Sparse);
                let q = 2560. * x[0] * (1e-4 + 1e-6 * x[0] * x[0]);
                assert!((x[0] + k * q - 1e-4).abs() < 1e-16);
                trace.push(x[0].to_bits());
            }
            Ok(trace)
        };
        for backend in [Backend::Sparse, Backend::Auto] {
            assert_eq!(run(1, backend.clone())?, run(20, backend)?);
        }
        Ok(())
    }

    fn compare_modified_newton(circuit: Circuit, out: Node, end: f64) -> Result<(f64, f64)> {
        use crate::{Config, Method, Simulator};
        let run = |backend, osdi_workers, full_newton| -> Result<_> {
            let config = Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 0.01,
                max_step: 0.01,
                backend,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
            sim.circuit.workspace.lock().unwrap().full_newton = full_newton;
            let before = sim.circuit.sparse_calls();
            let mut trace = vec![];
            let mut range = (f64::INFINITY, f64::NEG_INFINITY);
            while sim.time < end {
                let step = sim.step(end)?.0;
                range.0 = range.0.min(step.last[out.0]);
                range.1 = range.1.max(step.last[out.0]);
                trace.push(step.end.to_bits());
                for values in [
                    &step.stage[..],
                    &step.last,
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                ] {
                    trace.extend(values.iter().map(|v| v.to_bits()));
                }
            }
            let calls = sim.circuit.sparse_calls();
            Ok((trace, (calls.0 - before.0, calls.1 - before.1), range))
        };
        // Small automatic solves feed bit-exact trajectory and periodic
        // output contracts. Check every stage and accepted history value.
        let dense = run(Backend::Auto, 1, true)?;
        assert!(dense == run(Backend::Auto, 20, false)?);
        let (baseline, full, _) = run(Backend::Sparse, 1, true)?;
        let (trace, calls, range) = run(Backend::Sparse, 1, false)?;
        let (parallel, parallel_calls, _) = run(Backend::Sparse, 20, false)?;
        assert!(trace == parallel);
        assert_eq!(calls, parallel_calls);
        assert_eq!(trace.len(), baseline.len());
        let mut peak = 0_f64;
        for (&a, &b) in trace.iter().zip(&baseline) {
            let (a, b) = (f64::from_bits(a), f64::from_bits(b));
            assert!(a.is_finite() && b.is_finite());
            peak = peak.max((a - b).abs());
        }
        eprintln!("full {full:?} modified {calls:?} peak={peak:e} range={range:?}");
        assert!(peak < 1e-11, "peak error {peak:e}");
        assert!(
            calls.1 * 5 < full.1 * 4 && calls.0 + calls.1 < full.0 + full.1,
            "{calls:?} vs {full:?}"
        );
        Ok(range)
    }

    fn switching_gate(b: &mut CircuitBuilder) -> Node {
        let gate = b.node("gate");
        b.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 0.), (1e-9, 1.2), (2e-9, 1.2), (3e-9, 0.)]),
        );
        gate
    }

    fn check_switching_trace(circuit: Circuit, out: Node, expected: u64) -> Result<()> {
        use crate::{Config, Method, Simulator};
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 2.5e-10,
                max_step: 2.5e-10,
                backend: Backend::Sparse,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            let mut bits = Vec::new();
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            while sim.time < 4e-9 {
                let step = sim.step(4e-9)?.0;
                assert!(step.end - step.start <= sim.config.max_step);
                low = low.min(step.last[out.0]);
                high = high.max(step.last[out.0]);
                bits.push(step.end.to_bits());
                for values in [
                    &step.stage[..],
                    &step.last,
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                ] {
                    bits.extend(values.iter().map(|v| v.to_bits()));
                }
            }
            assert!(low < 0.1 && high > 0.6);
            Ok(bits)
        };
        let serial = run(1)?;
        assert_eq!(serial, run(20)?);
        // Pin the complete trajectory with the realized step cap.
        let mut digest = crate::fingerprint::Digest::new();
        digest.words(&serial);
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        assert_eq!(digest.0, expected);
        #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
        let _ = (digest.0, expected);
        Ok(())
    }

    #[test]
    fn switching_diode_transient_bits() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let gate = switching_gate(&mut b);
        let out = b.node("out");
        b.current(GROUND, out, Source::Dc(5e-4));
        b.diode_with_capacitance(
            out,
            GROUND,
            1e-14,
            0.026,
            DiodeCapacitance::new(2e-13, 0.8, 0.5, 0.5, 1e-10)?,
        );
        b.switch(Switch {
            p: out,
            n: GROUND,
            control: Some((gate, GROUND)),
            ron: 100.,
            roff: 1e9,
            threshold: 0.6,
            hysteresis: 0.05,
            on: false,
        });
        check_switching_trace(b.build()?, out, 0x5137_883c_2b52_3970)
    }

    #[test]
    fn small_mos_stage_matches_full_newton_and_rejects_device_charge() -> Result<()> {
        for cap in [0., 1e-15] {
            let mut builder = CircuitBuilder::new();
            let gate = builder.node("gate");
            let out = builder.node("out");
            builder.voltage(gate, GROUND, Source::Dc(1.));
            builder.capacitor(out, GROUND, 1e-12);
            let mut mos = Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND);
            mos.cox = 0.;
            mos.cj = cap;
            mos.cgdo = 0.;
            mos.cgso = 0.;
            mos.cgbo = 0.;
            mos.multiplier = 3.;
            builder.mos1(mos);
            let c = builder.build()?;
            let t = 1e-12;
            let k = 1. / t;
            for v in [0.4, -0.02] {
                let x = [1., v, 0.];
                let history = [0., v, 0.];
                let (expected, full) = c.newton(
                    t,
                    &x,
                    Equation::Transient(k, &history),
                    &Backend::Auto,
                    &mut None,
                    &AtomicBool::new(false),
                ).map_err(|e| e.cause)?;
                let stage = c.mos_stage(t, &x, k, &history);
                if cap != 0. {
                    assert!(stage.is_none());
                    continue;
                }
                let (actual, report) = stage.unwrap();
                assert_eq!(report.iterations, full.iterations);
                let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
                assert_eq!(bits(actual), bits(expected));
                let a = report.balance.unwrap();
                let b = full.balance.unwrap();
                assert_eq!(bits(a.flow), bits(b.flow));
                assert_eq!(bits(a.builtin_charge), bits(b.builtin_charge));
            }
        }
        Ok(())
    }

    #[test]
    fn switching_mos1_transient_bits() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let gate = switching_gate(&mut b);
        let out = b.node("out");
        let dd = b.node("dd");
        b.voltage(dd, GROUND, Source::Dc(1.2));
        // Fill all 20 evaluation partitions, sharing the same output row.
        for _ in 0..10 * 128 {
            b.mos1(Mos1::new(crate::MosType::Pmos, out, gate, dd, dd));
            b.mos1(Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND));
        }
        b.capacitor(out, GROUND, 1e-10);
        check_switching_trace(b.build()?, out, 0x828b_c077_a83f_155d)
    }

    #[test]
    fn modified_newton_switching_diode() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let gate = b.node("gate");
        b.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 0.), (1., 0.), (1.2, 1.), (3., 1.), (3.2, 0.)]),
        );
        b.current(GROUND, out, Source::Dc(0.5));
        b.diode(out, GROUND, 1e-10, 0.026);
        b.capacitor(out, GROUND, 1.);
        b.switch(Switch {
            p: out,
            n: GROUND,
            control: Some((gate, GROUND)),
            ron: 0.25,
            roff: 1e6,
            threshold: 0.5,
            hysteresis: 0.01,
            on: false,
        });
        b.ic(out, 0.5);
        let (low, high) = compare_modified_newton(b.build()?, out, 5.)?;
        assert!(low < 0.13 && high > 0.56);
        Ok(())
    }

    #[test]
    fn modified_newton_nonlinear_lc_oscillator() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.inductor(out, GROUND, 1.);
        b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 1., 0.1));
        b.ic(out, 0.8);
        let (low, high) = compare_modified_newton(b.build()?, out, 14.)?;
        assert!(low < -0.79 && high > 0.79);
        Ok(())
    }

    #[test]
    fn dense_ladder_reuses_only_identical_tran_stamps() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let mut prev = GROUND;
        for i in 0..12 {
            let node = b.private_node();
            b.resistor(prev, node, 100.);
            if i % 2 == 0 {
                b.capacitor(node, GROUND, 1e-12);
            } else {
                b.capacitor(GROUND, node, 1e-12);
            }
            prev = node;
        }
        let c = b.build()?;
        assert!(c.history_capacitors().is_empty());
        let run = |workers, policy| -> Result<_> {
            let mut circuit = c.worker_clone()?;
            circuit.set_osdi_workers(workers);
            circuit.sparse_lu_mode = policy;
            let mut state = vec![0.; 12];
            let mut trace = Vec::new();
            for (i, k) in [1e10, 1e10, 2e10, 2e10, 1e10].into_iter().enumerate() {
                let mut history: Vec<_> = state.iter().map(|v| v * (k * 1e-12)).collect();
                history[prev.0] += (i + 1) as f64 * 1e-4;
                let (x, m) = circuit.stage(0., &state, k, &history, &Backend::Auto)?;
                assert_eq!(
                    m.reused_factor,
                    policy == crate::SparseLuMode::CrossStageRefactor && matches!(i, 1 | 3)
                );
                assert!(x[prev.0] > 0.);
                trace.extend(x.iter().map(|v| v.to_bits()));
                state = x;
            }
            Ok(trace)
        };
        let full = run(1, crate::SparseLuMode::FullFactorPerStage)?;
        for workers in [1, 20] {
            assert_eq!(full, run(workers, crate::SparseLuMode::CrossStageRefactor)?);
        }
        Ok(())
    }

    #[test]
    fn charge_history_keeps_shared_and_floating_branches() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, bias, other] = ["a", "bias", "other"].map(|name| b.node(name));
        b.capacitor(a, GROUND, 1e-12);
        b.capacitor(bias, GROUND, 2e-12);
        b.capacitor(bias, other, 3e-12);
        let c = b.build()?;
        assert_eq!(
            c.history_capacitors(),
            &[(bias, GROUND, 2e-12), (bias, other, 3e-12)]
        );
        assert!(c.history_storage_row(a.0));
        assert!(!c.history_storage_row(bias.0));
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
    fn compact_gear_retry_and_replay_keep_one_symbolic_plan() -> Result<()> {
        use crate::{Config, Method, Simulator, SparseLuMode};
        let mut b = CircuitBuilder::new();
        // At h = previous_h = 1, Gear's k = 1.5 cancels the conductance.
        // The initial Euler step and the shorter retry are nonsingular.
        let x = b.node("x");
        b.vccs(x, GROUND, x, GROUND, -1.5);
        b.capacitor(x, GROUND, 1.);
        let mut last = GROUND;
        for _ in 0..12 {
            let node = b.private_node();
            b.resistor(last, node, 1.);
            last = node;
        }
        b.capacitor(last, GROUND, 1.);
        b.current(
            GROUND,
            last,
            Source::Pwl(vec![(0., 0.), (2., 0.), (2.5, 1.)]),
        );
        let circuit = b.build()?;
        let run = |osdi_workers, sparse_lu_mode| -> Result<_> {
            let config = Config {
                method: Method::Gear2,
                backend: Backend::Sparse,
                initial_step: 1.,
                max_step: 1.,
                osdi_workers,
                sparse_lu_mode,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            assert_eq!(sim.step(1.)?.0.method, Method::BackwardEuler);
            assert_eq!(sim.time, 1.);
            let mark = sim.snapshot()?;
            let replay = |sim: &mut Simulator| -> Result<_> {
                let mut trace = Vec::new();
                let mut restarted = false;
                while sim.time < 2.1 {
                    let step = sim.step(2.1)?.0;
                    if step.start == 1. {
                        assert_eq!(sim.stats.rejection_reasons.newton, 1);
                        assert_eq!(step.end, 1.25);
                    }
                    if step.start == 2. {
                        assert_eq!(step.method, Method::BackwardEuler);
                        restarted = true;
                    } else {
                        assert_eq!(step.method, Method::Gear2);
                    }
                    trace.extend([step.end.to_bits(), sim.stats.rejected]);
                    for field in [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()] {
                        trace.extend(field.iter().map(|x| x.to_bits()));
                    }
                }
                assert!(restarted && sim.voltage(last) > 0.);
                trace.push(sim.trajectory_hash);
                Ok(trace)
            };
            let first = replay(&mut sim)?;
            sim.restore(&mark)?;
            assert_eq!(first, replay(&mut sim)?);
            if sparse_lu_mode == SparseLuMode::CrossStageRefactor {
                let mut workspace = sim.circuit.workspace.lock().unwrap();
                let factor = workspace.sparse.sparse[0]
                    .as_mut()
                    .unwrap()
                    .factorization
                    .sparse_numeric()
                    .unwrap();
                assert!(factor.is_compact());
                // Per-plan counters span the initial Euler step, both failed
                // trials and the restore. Only successful loads are counted.
                assert_eq!(factor.stats().factor_calls, 3);
                assert!(factor.stats().refactor_calls > 0);
            }
            Ok(first)
        };
        let fresh = run(1, SparseLuMode::FullFactorPerStage)?;
        for workers in [1, 20] {
            assert_eq!(fresh, run(workers, SparseLuMode::CrossStageRefactor)?);
        }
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
            assert_eq!(w.sparse.sparse[0].is_none(), call == 0);
        }
        assert_eq!(w.timing.dense_fallbacks, 1);
        assert_eq!(w.lu_calls, (2, 2));
        Ok(())
    }

    #[test]
    fn midpoint_reuses_verified_charge_and_flow_only_for_current_sample() -> Result<()> {
        use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

        let calls = Arc::new(AtomicUsize::new(0));
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let p = b.node("p");
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 25.)?;
        b.capacitor(p, GROUND, 2.);
        let counter = calls.clone();
        b.smooth_current(p, GROUND, move |_| {
            counter.fetch_add(1, Relaxed);
            (0., 0.)
        });
        let c = b.build()?;
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            for (t, v, intervene, hit) in [
                (0., 0., false, true),
                (-0., 0., false, false),
                (0., -0., false, false),
                (0., 0.25, false, false),
                (0., 0., true, false),
            ] {
                let (_, report) = c
                    .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert!(report.balance.as_ref().unwrap().generation.is_some());
                if intervene {
                    c.flow(1., &[0.5])?;
                    // Returning to the original point cannot restore the old generation.
                    c.flow(0., &[0.])?;
                }
                let before = calls.load(Relaxed);
                let mut flow = FlowScratch::default();
                let mut q = [f64::NAN];
                c.stage_history(t, &[v], report, &mut q, Some(&mut flow), |_, q| q)?;
                assert_eq!(calls.load(Relaxed) - before, usize::from(!hit));
                assert_eq!(q[0].to_bits(), c.charges_at(t, &[v])?[0].to_bits());
                assert_eq!(flow.r[0].to_bits(), c.flow(t, &[v])?[0].to_bits());
            }
        }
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
            floating_groups: Vec::new(),
            iterations: 1,
            metrics: Metrics::default(),
            balance: Some(VerifiedBalance {
                time,
                total_charge: None,
                builtin_charge: c.charges_at(time, &x)?,
                flow: vec![0.],
                bound_step: f64::INFINITY,
                generation: None,
                refreshed_generation: None,
                probe: None,
            }),
        };
        let end = time.next_up();
        let sample = c.sample_endpoint(end, &x, report, true)?;
        assert_eq!(sample.charge, [end]);
        assert!(sample.native_truncation.is_none());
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
    thread_local! {pub(crate) static ALLOCATIONS: Cell<Option<usize>> = const {Cell::new(None)};}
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
    fn source_edge_time_counts_starts_before_stop_without_clipping() -> Result<()> {
        for wave in [
            "PULSE(0 1 3 4 1 2 10)",
            "PWL(0 0 3 0 7 1 9 1 10 0)",
            "PWL(0 0 4 1 6 1 7 0) r=0 td=3",
        ] {
            let c = crate::parse_netlist(&format!("V1 p 0 {wave}"))?;
            assert_eq!(c.min_source_edge_time_before(3.), f64::INFINITY);
            assert_eq!(c.min_source_edge_time_before(4.), 4.);
            assert_eq!(c.min_source_edge_time_before(9.), 4.);
            assert_eq!(c.min_source_edge_time_before(9.5), 1.);
            assert_eq!(c.min_source_edge_time(), 1.);
        }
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
        let clipped = crate::parse_netlist(&line.replace("8n", "8.000001n"))?;
        let source = &clipped.core.sources[0].2;
        assert!(source.value(10e-9_f64.next_down()) > 0.);
        assert_eq!(source.value(10e-9), 0.);
        Ok(())
    }

    #[test]
    fn adjacent_pulse_and_continuous_fixed_corner_merge_in_either_order() -> Result<()> {
        let early = 1_f64;
        let late = early.next_up();
        for (pulse, fixed) in [(early, late), (late, early)] {
            let merged = |wave: &str| -> Result<_> {
                let c = crate::parse_netlist(&format!(
                    "I1 0 p PULSE(0 1 {pulse} 1 1 1 8)\nI2 0 p {wave}\nR1 p 0 1"
                ))?;
                assert_eq!(c.next_break(0.), Some(early));
                let run = |adaptive, osdi_workers| -> Result<_> {
                    let cfg = crate::Config {
                        method: crate::Method::SpiceTrap,
                        initial_step: 2.,
                        max_step: 2.,
                        adaptive,
                        osdi_workers,
                        ..Default::default()
                    };
                    let mut sim = crate::Simulator::new(c.clone(), cfg, vec![], true)?;
                    let end = sim.step(2.)?.0.end;
                    Ok((end, sim.trajectory_hash))
                };
                assert_eq!(run(false, 1)?.0, early);
                let result = run(true, 1)?;
                assert_eq!(result, run(true, 20)?);
                Ok(result.0)
            };
            assert_eq!(merged(&format!("PWL(0 0 {fixed} 1)"))?, late);
            assert_eq!(merged(&format!("SIN(0 1 0.01 {fixed})"))?, late);
            assert_eq!(merged(&format!("AM(1 1 1 0.01 0.01 {fixed} 0 90)"))?, early);
            assert_eq!(
                merged(&format!("PWL(0 0 {fixed} 1 {} 0)", late.next_up()))?,
                early
            );
        }
        Ok(())
    }

    #[test]
    fn coincident_pulse_end_merges_three_source_rc_corner() -> Result<()> {
        let early = 3e-9_f64;
        let late = early.next_up();
        // SPICE suffix scaling places the PWL knot and computed falling
        // edge on the later value. Give the first pulse its exact delay.
        let c = crate::parse_netlist(
            "V1 a 0 PULSE(0 1 3e-9 100p 100p 1n 8n)
             V2 b 0 PULSE(0 1 1n 100p 100p 1.9n 8n)
             V3 c 0 PWL(0 0 3n 1 4n 0)
             R1 a out 1k
             R2 b out 1k
             R3 c out 1k
             C1 out 0 1p",
        )?;
        assert_eq!(c.next_break(early.next_down()), Some(early));
        assert_eq!(c.next_break(early), Some(late));
        assert!(c.core.breaks.contains(&late));
        assert_eq!(c.coincident_pulse_end(early, late, false), early);
        assert_eq!(c.coincident_pulse_end(early, late, true), late);
        let mut sim = crate::Simulator::new(
            c,
            crate::Config {
                method: crate::Method::SpiceTrap,
                max_step: 50e-12,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut landed = false;
        while sim.time < 4e-9 {
            let end = sim.step(4e-9)?.0.end;
            assert_ne!(end, early);
            landed |= end == late;
        }
        assert!(landed);
        assert_eq!(sim.stats.rejection_reasons.newton, 0);
        assert!(sim.stats.min_accepted >= 1e-15);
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
            Ok(b.build()?.coincident_break_end(first, last))
        };
        assert_eq!(merged(None)?, last);
        assert_eq!(merged(Some(pulse(first, last - first)))?, first);
        let knot = Source::Pwl(vec![(0., 0.), (first.next_up(), 1.)]);
        assert_eq!(merged(Some(knot))?, first);
        Ok(())
    }

    #[test]
    fn repeating_pwl_keeps_the_original_period_after_delay() -> Result<()> {
        let card = "V1 p 0 PWL(0 -1 0.04 1 0.1 -1) r=0 td=3";
        let deck = crate::parse_spice_str(&format!("clock\n{card}"), None)?;
        for circuit in [crate::parse_netlist(card)?, unsafe {
            deck.build_circuit()?
        }] {
            let source = &circuit.core.sources[0].2;
            assert!(circuit.forcing_repeats(3., 0.1));
            assert!(!circuit.forcing_repeats(3., 0.05));
            assert!(circuit.core.breaks.is_empty());
            for k in [0_f64, 1., 2., 100_000_000.] {
                let peak = k.mul_add(0.1, 3.04);
                let end = k.mul_add(0.1, 3.1);
                assert_eq!(circuit.next_break(peak.next_down()), Some(peak));
                assert_eq!(circuit.next_break(peak), Some(end));
                assert_eq!(source.value(peak), 1.);
                assert_eq!(source.value(end), -1.);
                assert_eq!(source.slope(peak), -2. / (end - peak));
                assert_eq!(source.slope(end), 2. / ((k + 1.).mul_add(0.1, 3.04) - end));
            }
        }
        Ok(())
    }

    #[test]
    fn pulse_restart_preserves_both_limits_on_rise_hold_and_fall() -> Result<()> {
        for (rise, width, fall, left) in [(4., 1., 1., 0.5), (1., 4., 1., 1.), (1., 0., 4., 0.75)] {
            let pulse = PulseWaveform::from_spice(&[0., 1., 0., rise, fall, width, 2.], 0.5, 5.)?;
            let mut builder = CircuitBuilder::new();
            let x = builder.node("x");
            builder.voltage(x, GROUND, Source::Pulse(pulse));
            let c = builder.build()?;
            for t in [2., 4.] {
                assert!(c.before_source_jump(t - 1., t - 0.1).is_none());
                let incoming = c.before_source_jump(t - 0.1, t).unwrap();
                assert_eq!(incoming.dc(t, &Backend::Auto)?[x.0], left);
                assert_eq!(c.dc(t, &Backend::Auto)?[x.0], 0.);
            }
        }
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
        for (count, primitives, rows) in [
            (0, true, 65),
            (7, true, 65),
            (385, true, 65),
            (385, false, 8193),
            // Cross both the parallel CSC stamp and CSR residual boundaries.
            (0, true, 8195),
            // More than 128 chunks even with grouped MOS1 dispatch.
            (0, false, 8195),
        ] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("rail");
            b.resistor(rail, GROUND, 1.7);
            b.norton_port(rail, None, 0.1, 0.)?;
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
                } else if count == 0 {
                    for _ in 0..2 {
                        b.mos1(Mos1::new(crate::MosType::Nmos, n, rail, GROUND, GROUND));
                    }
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
            let Workspace {
                sparse: FactorCaches { sparse, .. },
                matrix,
                ..
            } = &mut *w;
            CachedNewtonLu::prepare(
                &mut sparse[0],
                matrix,
                &Backend::Sparse,
                1,
                &c.core.plans.newton_plan,
            )?;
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

    // Fully coupled ladder, larger than one parallel charge block. Build a
    // scalar reference directly from the cards, independent of CSR binding.
    fn check_dense_rc_ladder(gaps: bool) -> Result<()> {
        const N: usize = 131;
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..N).map(|_| b.private_node()).collect();
        for (i, &p) in nodes.iter().enumerate().rev() {
            b.resistor(GROUND, p, 137. + i as f64);
            b.capacitor(p, GROUND, 1.7e-12);
            for (j, &n) in nodes[..i].iter().enumerate().rev() {
                let distance = (i - j) as f64;
                b.resistor(p, n, 91. * distance);
                if !gaps || (i + j) % 7 != 0 {
                    b.capacitor(n, p, 3.1e-14 / distance);
                    // Parallel sub-ulp contributions distinguish compensated C
                    // from a naive sum and from scaling before accumulation.
                    b.capacitor(p, n, 1.3e-30 / distance);
                    b.capacitor(n, p, 1.3e-30 / distance);
                }
                b.resistor(n, p, 3.7e17 * distance);
            }
        }
        b.current(GROUND, nodes[0], Source::Dc(0.0123));
        let circuit = b.build()?;
        let quad = |p, n, v: f64| [(p, p, v), (p, n, -v), (n, p, -v), (n, n, v)];
        let mut g = Matrix::new(N);
        for &(p, n, r) in &circuit.core.resistors {
            for (i, j, v) in quad(p, n, r.recip()) {
                stamp(&mut g, i, j, v);
            }
        }
        let mut caps = vec![vec![(0., 0.); N]; N];
        for &(p, n, c) in &circuit.core.capacitors {
            for (i, j, v) in quad(p, n, c) {
                if i != GROUND && j != GROUND {
                    let (sum, tail) = &mut caps[i.0][j.0];
                    let (next, low) = crate::linear::two_sum(*sum, v);
                    *sum = next;
                    *tail += low;
                }
            }
        }
        g.freeze();
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        let workers = [1, 20];
        let circuits = [circuit.worker_clone()?, circuit];
        for (c, count) in circuits.iter().zip(workers) {
            c.set_osdi_workers(count);
        }
        // Include a history-only update, a new coefficient, then restore G
        // twice before reusing the original coefficient.
        let k = 1.37e10;
        let mut x = vec![0.; N];
        for (step, scale) in [None, Some(k), Some(k), Some(2.3 * k), None, None, Some(k)]
            .into_iter()
            .enumerate()
        {
            let mut a = g.clone();
            let mut rhs = vec![0.; N];
            rhs[0] = 0.0123;
            let history: Vec<_> = (0..N).map(|i| (i + step) as f64 * 1.1e-7).collect();
            if let Some(scale) = scale {
                for (i, row) in caps.iter().enumerate() {
                    rhs[i] += history[i];
                    for (j, &(sum, tail)) in row.iter().enumerate() {
                        a.add(i, j, scale * (sum + tail));
                    }
                }
            }
            let expected = crate::linear::solve(&a, &rhs, &Backend::Sparse)?.0;
            for (c, count) in circuits.iter().zip(workers) {
                let got = match scale {
                    None => c.dc(0., &Backend::Sparse)?,
                    Some(k) => c.stage(0., &x, k, &history, &Backend::Sparse)?.0,
                };
                let w = c.workspace.lock().unwrap();
                assert!(
                    w.matrix.value_bits().eq(a.value_bits()),
                    "{count}T step {step}"
                );
                assert_eq!(bits(&w.rhs), bits(&rhs), "{count}T step {step}");
                assert_eq!(bits(&got), bits(&expected), "{count}T step {step}");
            }
            x = expected;
        }
        Ok(())
    }

    #[test]
    fn dense_rc_ladder_dc_and_transient_bits() -> Result<()> {
        check_dense_rc_ladder(false)
    }

    #[test]
    fn dense_rc_ladder_with_resistive_gaps_dc_and_transient_bits() -> Result<()> {
        check_dense_rc_ladder(true)
    }

    #[test]
    fn large_rc_charge_and_stage_stamps_match_ordered_rows() -> Result<()> {
        const N: usize = 100_003;
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..N).map(|_| b.private_node()).collect();
        // A shared plate in reverse extraction order, parallel capacitances,
        // and a mix of G-only, C-only and overlapping Jacobian coordinates.
        for (i, &p) in nodes.iter().enumerate().rev() {
            b.resistor(p, GROUND, 1300.);
            b.capacitor(p, GROUND, 1.3e-15);
            if i > 0 {
                b.resistor(nodes[i - 1], p, 17.);
                b.capacitor(nodes[0], p, 2.1e-16);
                if i % 3 == 0 {
                    b.capacitor(p, nodes[0], 3.7e-17);
                    b.capacitor(p, nodes[i - 1], 5.3e-16);
                }
            }
        }
        b.current(GROUND, nodes[0], Source::Pwl(vec![(0., 0.), (1., 0.25)]));
        let c = b.build()?;
        let x: Vec<_> = (0..N).map(|i| (i % 97) as f64 / 53. - 0.9).collect();
        let (g, cap) = c.transient_jacobians(0., &x)?;
        assert_eq!(cap.row(0).len(), N);
        assert_eq!(cap.get(1, 0), -2.1e-16);
        assert_eq!(cap.get(3, 0), -(2.1e-16 + 3.7e-17));
        let expected = cap.product(&x);
        let k = 1.7e10;
        for workers in [1, 20] {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let q = c.charges(&x)?;
            assert!(q
                .iter()
                .zip(&expected)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            let mut history = vec![f64::NAN; N];
            let report = StageReport {
                floating_groups: Vec::new(),
                iterations: 1,
                metrics: Metrics::default(),
                balance: None,
            };
            ALLOCATIONS.set(Some(0));
            let result = c.stage_history(0., &x, report, &mut history, None, |i, v| k * (v - q[i]));
            assert_eq!(ALLOCATIONS.replace(None), Some(0));
            result?;
            assert!(history.iter().all(|&value| value == 0.));
            let mut w = c.workspace.lock().unwrap();
            for (step, scale) in [k, k, 2. * k, 0., k, k].into_iter().enumerate() {
                if step == 5 {
                    w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
                    assert!(w.matrix.value_bits().eq(g.value_bits()));
                }
                let t = step as f64 / 8.;
                let history = if step % 2 == 0 { &q } else { &x };
                w.stamp(&c, t, &x, Equation::Transient(scale, history));
                assert!(w.native_error.is_none());
                assert_eq!(w.rhs[0].to_bits(), (0.25 * t + history[0]).to_bits());
                assert_eq!(&w.rhs[1..], &history[1..]);
                for i in 0..N {
                    for &(j, value) in w.matrix.row(i) {
                        let target = g.get(i, j) + scale * cap.get(i, j);
                        assert_eq!(value.to_bits(), target.to_bits(), "{workers}T ({i},{j})");
                    }
                }
            }
            // Report timings for local comparisons without wall-clock assertions.
            let start = Instant::now();
            for _ in 0..12 {
                for scale in [k, k, 2. * k, 2. * k] {
                    w.stamp(&c, 0., &x, Equation::Transient(scale, &q));
                    std::hint::black_box(&*w);
                }
            }
            let stamps = start.elapsed();
            drop(w);
            let start = Instant::now();
            for _ in 0..24 {
                std::hint::black_box(c.charges(&x)?);
            }
            let charges = start.elapsed();
            let start = Instant::now();
            for _ in 0..8 {
                std::hint::black_box(c.transient_jacobians(0., &x)?);
            }
            eprintln!(
                "{workers}T stamps={stamps:?} charges={charges:?} jacobians={:?}",
                start.elapsed()
            );
        }
        Ok(())
    }

    #[test]
    fn sparse_rc_scatter_and_rhs_allocation_budget() -> Result<()> {
        use crate::sparse_lu::{scatter_csr_values, CscPattern};
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..4097).map(|_| b.private_node()).collect();
        for (i, &p) in nodes.iter().enumerate() {
            b.resistor(p, GROUND, 1.);
            if i > 0 {
                b.resistor(p, nodes[i - 1], 2.);
                b.capacitor(p, GROUND, 0.25);
            }
            if i > 2 && i % 3 == 0 {
                b.capacitor(p, nodes[i - 2], 0.125);
            }
        }
        b.current(GROUND, nodes[0], Source::Dc(0.5));
        let c = b.build()?;
        let mut w = c.workspace.lock().unwrap();
        assert!(w.linear_terms.is_empty());
        let x = c.initial();
        let history = vec![1.; nodes.len()];

        ALLOCATIONS.set(Some(0));
        let projection = Projection::new(&w.matrix, &c.core, false);
        let count = ALLOCATIONS.replace(None).unwrap();
        assert!(count < 32, "{count} allocations building jump rows");
        assert_eq!(projection.matrix.row(0), &[(0, 1.), (1, 1.)]);
        assert_eq!(projection.matrix.row(3), &[(1, 1.), (3, 1.)]);

        ALLOCATIONS.set(Some(0));
        let map = CscPattern::from_matrix(&w.matrix);
        // Three output arrays and one column cursor.
        assert_eq!(ALLOCATIONS.replace(None), Some(4));
        let map = map?;
        let mut values = vec![0.; w.matrix.nnz()];
        for k in [0., 2., 4., 2.] {
            ALLOCATIONS.set(Some(0));
            w.stamp(&c, 0., &x, Equation::Transient(k, &history));
            let a = &w.matrix;
            assert_eq!(ALLOCATIONS.replace(None), Some(0));
            assert_eq!(w.rhs[0], 1.5);
            assert_eq!(w.rhs[1..], history[1..]);
            let csr: Vec<_> = a.value_bits().map(f64::from_bits).collect();
            scatter_csr_values(&csr, &map.csr_to_csc, &mut values);
            let expected = crate::linear::Csc::from(a);
            assert_eq!(map.pattern.col_ptr, expected.offsets);
            assert_eq!(map.pattern.row_idx, expected.row_indices);
            assert!(values
                .iter()
                .zip(expected.values)
                .all(|(v, e)| v.to_bits() == e.to_bits()));
        }

        let mut factors = Factorization::new(&w.matrix, &Backend::Sparse)?;
        assert!(factors.sparse_numeric().is_some());
        for _ in 0..2 {
            ALLOCATIONS.set(Some(0));
            let solved = factors.solve_checked(&w.matrix, &w.rhs);
            // The owned solution is the only allocation, even on the first RHS.
            assert_eq!(ALLOCATIONS.replace(None), Some(1));
            assert!(w.matrix.backward_error(&solved?.0, &w.rhs) < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn builtin_stamps_reuse_terminal_buffers_from_first_iteration() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let gate = b.node("gate");
        let out = b.node("out");
        b.resistor(gate, GROUND, 1e3);
        b.diode_with_capacitance(
            out,
            GROUND,
            1e-14,
            0.026,
            DiodeCapacitance::new(2e-13, 0.8, 0.5, 0.5, 1e-10)?,
        );
        b.bjt(Bjt::new(
            crate::BjtType::Npn,
            [out, gate, GROUND, GROUND],
            crate::BjtModel::default(),
            300.15,
        )?);
        b.mos1(Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND));
        b.switch(Switch {
            p: out,
            n: GROUND,
            control: Some((gate, GROUND)),
            on: false,
            ron: 10.,
            roff: 1e9,
            threshold: 0.5,
            hysteresis: 0.01,
        });
        let mut c = b.build()?;
        let x = c.initial();
        let mut y = x.clone();
        for (iteration, v) in [1.2, 0., 0.9, 0.1].into_iter().enumerate() {
            y[gate.0] = v;
            y[out.0] = v;
            assert!(c.update_switches(&y));
            let mut w = c.workspace.lock().unwrap();
            ALLOCATIONS.set(Some(0));
            w.mode.limit = true;
            w.stamp_newton(&c, 0., &x, Equation::Transient(1e9, &x), None, true);
            let alpha = c.newton_damping(&x, &y, &mut w, false);
            w.mode.limit = false;
            w.stamp(&c, 0., &y, Equation::Transient(1e9, &x));
            assert_eq!(ALLOCATIONS.take(), Some(0));
            assert_eq!(alpha.to_bits(), c.junction_damping(&x, &y).to_bits());
            assert_eq!(alpha < 1., v > 0.5);
            drop(w);

            ALLOCATIONS.set(Some(0));
            let charge = c.charges_at(0., &y)?;
            let flow = c.flow(0., &y)?;
            // The first physical sample also sizes the row scale vector.
            assert_eq!(ALLOCATIONS.take(), Some(2 + usize::from(iteration == 0)));
            assert_eq!(charge.len(), flow.len());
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
            workspace.stamp(&c, k as f64, &x, Equation::Jump(JumpCharge::fixed(&x), &[]));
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
