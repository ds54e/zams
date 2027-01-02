mod charge_ledger;
pub(crate) use charge_ledger::SourceChargeWindow;
pub use charge_ledger::{SourceCharge, SourceChargeLedger};
#[path = "checkpoint.rs"]
mod checkpoint;
mod terminal;
use crate::circuit::{
    EventProjection, JumpConstraints, PredictionRange, ReducedFallbacks, JUNCTION_STEP,
    SOURCE_SNAP_REL,
};
use crate::detmath;
use crate::noise::NoiseCell;
use crate::postmortem::{Failure, LteKind, NewtonEvidence, StageFailure, TopFive};
use crate::profiling::{Integrate, Other};
use crate::tral::{DefectGovernor, MX_RADIUS};
use crate::{
    error, fnv1a,
    linear::{all_rows, parallel, Backend, Metrics, CHUNK_ROWS},
    voltage, Circuit, Crossing, Node, PortReports, Quadratic, Result, SsE2l, FNV_OFFSET,
};
pub use checkpoint::PortableCheckpoint;
use std::ops::ControlFlow::{self, Break, Continue};
use std::{ops::Range, sync::Arc};
pub(crate) use terminal::TerminalHistory;

/// Scales the normalized LTE budget at transient step acceptance.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ErrPreset {
    Liberal,
    #[default]
    Moderate,
    Conservative,
}

impl ErrPreset {
    // CKTterr applies its trapezoidal factor to DD3. The conservative
    // estimate uses the exact cubic current defect Q''' / 12 = DD3 / 2.
    fn trap_dd3_factor(self) -> f64 {
        match self {
            Self::Conservative => 0.5,
            Self::Moderate | Self::Liberal => 1. / 12.,
        }
    }

    fn budget(self) -> f64 {
        match self {
            Self::Liberal => 4.,
            Self::Moderate => 1.,
            Self::Conservative => 0.25,
        }
    }
}

impl std::str::FromStr for ErrPreset {
    type Err = crate::api::AmsError;
    fn from_str(s: &str) -> Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "liberal" => Ok(Self::Liberal),
            "moderate" => Ok(Self::Moderate),
            "conservative" => Ok(Self::Conservative),
            _ => Err(error(format!(
                "invalid errpreset {s:?}, expected liberal, moderate or conservative"
            ))),
        }
    }
}

pub const GAMMA: f64 = 2. - std::f64::consts::SQRT_2;

// Correctly rounded 2^(i/8) in the binade [1, 2).
const STEP_RUNGS: [f64; 8] = [
    f64::from_bits(0x3ff0000000000000),
    f64::from_bits(0x3ff172b83c7d517b),
    f64::from_bits(0x3ff306fe0a31b715),
    f64::from_bits(0x3ff4bfdad5362a27),
    f64::from_bits(0x3ff6a09e667f3bcd),
    f64::from_bits(0x3ff8ace5422aa0db),
    f64::from_bits(0x3ffae89f995ad3ad),
    f64::from_bits(0x3ffd5818dcfba487),
];

fn ladder_floor(raw: f64, slack: f64) -> f64 {
    ladder_floor_at(0., raw, slack)
}

fn ladder_floor_at(time: f64, raw: f64, slack: f64) -> f64 {
    ladder_floor_stride(time, raw, slack, 1)
}

fn ladder_floor_stride(time: f64, raw: f64, slack: f64, stride: usize) -> f64 {
    if !raw.is_finite() || raw < f64::MIN_POSITIVE {
        return raw;
    }
    const FRACTION: u64 = (1 << 52) - 1;
    let e = raw.to_bits() >> 52;
    let m = f64::from_bits(1_f64.to_bits() | (raw.to_bits() & FRACTION));
    let i = STEP_RUNGS.partition_point(|&r| r <= m) - 1;
    let i = i - i % stride;
    let rung = |r: f64| f64::from_bits((e << 52) | (r.to_bits() & FRACTION));
    let below = rung(STEP_RUNGS[i]);
    if !slack.is_finite() || slack <= 0. {
        return below;
    }
    let above = if let Some(&next) = STEP_RUNGS.get(i + stride) {
        rung(next)
    } else if e < 2046 {
        f64::from_bits((e + 1) << 52)
    } else {
        return below;
    };
    let gap = above - raw;
    if gap <= slack.min(raw * (1. / 4096.)) {
        above
    } else if gap <= slack && time + raw == time + above {
        // A coarse clock can round a rung down by more than the slack
        // cap. Keep its realized duration at unit growth without rounding
        // the proposal up or changing the endpoint.
        raw
    } else {
        below
    }
}

/// Spacing and growth control when the adaptive step ladder is enabled.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StepLadder {
    #[default]
    EighthOctave,
    Sqrt2,
}

/// How to choose [`Config::reduced_newton`] for a circuit.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ReducedMode {
    #[default]
    Off,
    On,
    /// Enable reduction if at least 2048 passive rows can be eliminated, at
    /// most a quarter of all rows remain, and no passive block exceeds the
    /// border budget.
    Auto,
}

impl ReducedMode {
    /// Resolve the choice once, before building a simulator. The result depends
    /// only on the circuit, so a restarted run makes the same choice.
    pub fn resolve(self, circuit: &Circuit) -> bool {
        match self {
            Self::Off => false,
            Self::On => true,
            Self::Auto => circuit.favors_reduced_newton(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Method {
    #[default]
    TrBdf2,
    BackwardEuler,
    Trapezoidal,
    /// Single-stage trapezoidal integration with SPICE charge truncation control.
    SpiceTrap,
    /// One-stage variable-step BDF2. Reduced adaptive control can seed
    /// the outgoing segment with TR-BDF2 after a source corner.
    Gear2,
}
/// q'(end) = k (q_end - q_start) - back (q_start - q_previous).
pub(crate) fn gear_coefficients(h: f64, previous_h: f64) -> (f64, f64) {
    let fraction = h / (h + previous_h);
    ((1. + fraction) / h, fraction / previous_h)
}

// The retry consumes the first of two Gear intervals.
const MX_DAMP_STEPS: usize = 2;
// One Gear step still uses the pre-damping history. Keep two more
// accepted intervals before letting Trap take over again.
const CX_DAMP_STEPS: usize = 3;
const MX_CHARGE_TRTOL_MULT: f64 = 1.;

// Match Gear's DD3 defect to the Trap estimate. SPICE damping uses
// h'(h'+h1)/9 against h²/12 with the same trtol. Strict Gear defaults
// to trtol=1 and uses the full cubic derivative remainder.
fn gear_ratio(err: f64, r: f64, trtol: Option<f64>, spice: bool) -> f64 {
    let err = err.max(1e-12);
    let target = if spice {
        0.85 * 3. / (4. * err)
    } else {
        let trtol_ratio = if trtol.is_some() { 1. } else { 7. };
        0.85 / (12. * trtol_ratio * err)
    };
    // Rationalize the positive root to avoid cancellation.
    (2. * target / (r + detmath::sqrt(r * r + 4. * target))).min(1.)
}

fn mx_gear_ratio(err: f64, r: f64, trtol: Option<f64>, spice: bool) -> f64 {
    gear_ratio(err, r, trtol, spice).max(0.25)
}

#[derive(Clone, Debug)]
pub struct Config {
    /// Effective deck settings that are no longer recoverable after elaboration.
    pub policy_inputs: PolicyInputs,
    pub method: Method,
    /// Skip the transient operating point and project the initial charge (SPICE UIC).
    pub uic: bool,
    /// Relative LTE budget for transient acceptance and adaptive step sizing.
    pub errpreset: ErrPreset,
    pub backend: Backend,
    /// Try certified LDLᵀ for passive transient RC stages.
    pub spd_ldlt: bool,
    /// Pivot selection and numeric column reuse in sparse transient Newton solves.
    pub sparse_lu_mode: crate::SparseLuMode,
    /// Symbolic ordering for sparse transient Newton factors, including GMRES seeds.
    pub ordering_policy: crate::OrderingPolicy,
    /// Maximum chord updates per tangent (1–4). Above one, TR-BDF2 may
    /// reuse its first stage's tangent. SpiceTrap, Gear2 and ladder TR-BDF2
    /// may probe the preceding step's tangent at a matching coefficient.
    pub chord_depth: u8,
    /// Eliminate short passive RC chains and private OSDI rows in direct sparse
    /// transient Newton solves. Large complements also eliminate sparse
    /// voltage blocks before the final LU. TRAL keeps all OSDI rows.
    pub condense: bool,
    /// Eliminate passive RC meshes and device-private OSDI rows in transient Newton.
    /// Unsupported device ownership or a failed reduction uses ordinary Newton.
    pub reduced_newton: bool,
    /// Enable the ax/mx history cutback and growth policy with reduced Newton.
    /// Selecting a different Newton solver alone leaves step control unchanged.
    pub reduced_step_control: bool,
    /// Select the reduced step and latency policy independently of the
    /// Newton algorithm. Unspecified retains the legacy solver API default.
    pub mx_step_policy: Option<bool>,
    /// Maximum workers for transient device evaluation, native scatter and sparse LU.
    pub osdi_workers: usize,
    /// Extend the trajectory hash on accepted steps and jumps (default true).
    /// Skipping any state invalidates the digest through subsequent restarts.
    pub observe_trajectory_hash: bool,
    /// Seed transient current noise. Equal seeds replay the same source draws.
    pub white_noise_seed: Option<u64>,
    /// With a noise seed, hold one current sample for 1/(2*fmax) seconds.
    /// The clock supports white noise and power laws with 0 <= exponent < 2.
    /// None selects the white-only SpiceTrap Wiener increments.
    pub noise_fmax: Option<f64>,
    /// Optional lowest flicker corner in Hz. Requires a seeded flicker clock
    /// with 0 < noise_fmin < noise_fmax and a span of at most 18 decades.
    /// Does not limit white sources.
    pub noise_fmin: Option<f64>,
    /// Include power-law sources on the noise clock. Direct solver calls
    /// retain the full spectrum by default. The CLI opts in explicitly.
    pub noise_flicker: bool,
    /// Stop time for the lower edge of fitted OSDI noise spectra.
    pub noise_stop: Option<f64>,
    /// Flattened native instance names for noise diagnostics.
    pub noise_names: Arc<[String]>,
    /// Nonnegative amplitude multiplier. Zero disables noise sampling.
    pub noise_scale: f64,
    /// Retain seeded band-limited cell boundaries even at zero amplitude.
    /// The cosimulation bridge enables this for paired jitter floor runs.
    pub keep_noise_clock: bool,
    /// Enable trust-region affine latency for eligible native devices.
    pub tral: Option<crate::TralConfig>,
    /// Round adaptive proposals and cutbacks, preserving reachable stops and breakpoints.
    pub step_ladder: bool,
    /// Defaults to eight logarithmic steps per octave.
    pub step_ladder_policy: StepLadder,
    /// Hard upper bound on the difference between accepted transient times.
    pub max_step: f64,
    pub min_step: f64,
    pub initial_step: f64,
    pub adaptive: bool,
    pub atol: f64,
    pub rtol: f64,
    pub trtol: Option<f64>,
    /// Optional SPICE reference charge (C) for electrical history LTE.
    pub chgtol: Option<f64>,
    /// Write a binary record of every accepted step to this file. The
    /// simulator built from this configuration takes the path, so copies of
    /// its `config` never reopen the file.
    pub flight_record_path: Option<std::path::PathBuf>,
}
#[derive(Clone, Copy, Debug, Default)]
pub struct PolicyInputs {
    pub preset: zams_api::solvpol2::Preset,
    pub cmin: f64,
    pub v_bypass: f64,
    pub tighten_initial_dc: bool,
    pub mx_lumping: bool,
    pub fold: bool,
    pub prune_stubs: bool,
    pub rc_fmax: Option<f64>,
    pub ngspice_compat: bool,
    pub strict_dc_float: bool,
    pub shunt_policy: zams_api::solvpol2::ShuntPolicy,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            policy_inputs: PolicyInputs::default(),
            method: Method::TrBdf2,
            uic: false,
            errpreset: ErrPreset::default(),
            backend: Backend::Auto,
            spd_ldlt: false,
            sparse_lu_mode: Default::default(),
            ordering_policy: crate::OrderingPolicy::AmdDefault,
            chord_depth: 1,
            condense: false,
            reduced_newton: false,
            reduced_step_control: false,
            mx_step_policy: None,
            osdi_workers: 1,
            observe_trajectory_hash: true,
            white_noise_seed: None,
            noise_fmax: None,
            noise_fmin: None,
            noise_flicker: true,
            noise_stop: None,
            noise_names: Arc::default(),
            noise_scale: 1.,
            keep_noise_clock: false,
            tral: None,
            step_ladder: false,
            step_ladder_policy: StepLadder::default(),
            max_step: 1e-9,
            min_step: 1e-21,
            initial_step: 1e-12,
            adaptive: true,
            atol: 1e-8,
            rtol: 1e-4,
            trtol: None,
            chgtol: None,
            flight_record_path: None,
        }
    }
}
impl Config {
    /// At most one decade per interval between adjacent flicker poles.
    pub const MAX_NOISE_BAND_RATIO: f64 = 1e18;

    pub(crate) fn sqrt2_ladder(&self) -> bool {
        self.step_ladder && self.step_ladder_policy == StepLadder::Sqrt2
    }

    fn retry_step(&self, reduced: f64) -> f64 {
        if self.sqrt2_ladder() && self.adaptive {
            ladder_floor_stride(0., reduced, 0., 4)
        } else if self.step_ladder && self.adaptive {
            ladder_floor(reduced, 0.)
        } else {
            reduced
        }
    }

    /// Select a reproducible transient noise stream by absolute Monte Carlo
    /// trial index. Trial zero replays the base simulation. The translated
    /// SplitMix64 permutation matches cosimulation and keeps distinct indices
    /// independent of worker assignment, scheduling and failed trials.
    pub fn for_noise_trial(mut self, trial: u64) -> Self {
        use crate::noise::mix;
        self.white_noise_seed = self
            .white_noise_seed
            .map(|base| base ^ mix(base) ^ mix(base ^ trial));
        self
    }

    /// Align print times equivalent to a noise edge to the exact endpoint
    /// used by the held current. Do not round solver steps or event times.
    pub fn noise_sample_time(&self, time: f64) -> f64 {
        if let Some((_, fmax)) = self.noise_seed().zip(self.noise_fmax) {
            let Ok(width) = NoiseCell::width(fmax) else {
                return time;
            };
            let edge = (time / width).round() * width;
            if (time - edge).abs() <= 8. * f64::EPSILON * time {
                return edge;
            }
        }
        time
    }

    pub(crate) fn noise_seed(&self) -> Option<u64> {
        self.white_noise_seed.filter(|_| {
            self.noise_scale != 0. || (self.keep_noise_clock && self.noise_fmax.is_some())
        })
    }

    pub(crate) fn noise_clock_enabled(&self) -> bool {
        self.noise_fmax.is_some() && self.noise_seed().is_some()
    }

    pub(crate) fn check_norton_slope(&self, c: &Circuit) -> Result<()> {
        if self.noise_scale != 0.
            && self.noise_fmax.is_some()
            && c.norton_ports().iter().any(|p| p.slope.is_some())
        {
            return Err(error(
                "Norton slope observation is incompatible with noise_fmax",
            ));
        }
        Ok(())
    }

    fn check_noise_sources(&self, c: &Circuit) -> Result<()> {
        if self.noise_scale != 0. && self.white_noise_seed.is_some() {
            // A caller can enable noise after deterministic initialization.
            c.reject_bjt_ptf("transient noise")?;
            c.check_channels("trannoise")?;
            if self.noise_fmax.is_none() && c.has_diode_flicker() {
                return Err(error(
                    "transient noise does not support diode flicker noise (nonzero KF)",
                ));
            }
        }
        Ok(())
    }

    fn check_noise_declarations(&self, c: &Circuit) -> Result<()> {
        if self.noise_scale != 0. && self.white_noise_seed.is_some() {
            // Bjt::noise_bias samples the instantaneous collector current.
            c.reject_bjt_ptf("transient noise")?;
            if self.noise_fmax.is_some() {
                return c.require_clocked_declarations(self.min_step);
            }
            c.require_white_declarations("transient white noise", false)?;
        }
        Ok(())
    }

    fn check_noise_horizon(&self, stop: f64) -> Result<()> {
        if !self.noise_scale.is_finite() || self.noise_scale < 0. {
            return Err(error("noise_scale must be finite and nonnegative"));
        }
        if let Some(low) = self.noise_fmin {
            let Some(high) = self
                .noise_fmax
                .filter(|_| self.noise_flicker && self.white_noise_seed.is_some())
            else {
                return Err(error(
                    "noise_fmin requires a seeded flicker clock with noise_fmax",
                ));
            };
            if !low.is_finite() || low <= 0. || low >= high {
                return Err(error(
                    "noise_fmin must be finite, positive and below noise_fmax",
                ));
            }
            if high / low > Self::MAX_NOISE_BAND_RATIO {
                return Err(error("noise_fmax/noise_fmin must not exceed 1e18"));
            }
        }
        if let Some(fmax) = self.noise_fmax {
            NoiseCell::width(fmax)?;
            if self.noise_clock_enabled() && fmax * stop > 5_000_000. {
                return Err(error(
                    "transient noise exceeds the limit of 1e7 cells (2*fmax*tstop)",
                ));
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct DenseStep {
    pub start: f64,
    pub end: f64,
    pub middle: f64,
    pub first: Arc<[f64]>,
    pub stage: Vec<f64>,
    pub last: Arc<[f64]>,
    pub method: Method,
}
impl DenseStep {
    pub fn node_at(&self, n: Node, u: f64) -> f64 {
        if n == crate::GROUND {
            return 0.;
        }
        self.sample_at(u)
            .map_or_else(|| self.polynomial(n).at(u), |x| x[n.0])
    }
    /// Dense output for an algebraic terminal that may jump. A history-based
    /// midpoint can extrapolate past a new plateau. Only a solved internal
    /// stage supplies an additional physical bound on the interval.
    pub fn bounded_node_at(&self, n: Node, u: f64) -> f64 {
        let (a, b) = (voltage(&self.first, n), voltage(&self.last, n));
        let (mut lo, mut hi) = (a.min(b), a.max(b));
        if !matches!(self.method, Method::SpiceTrap | Method::Gear2) {
            let stage = voltage(&self.stage, n);
            lo = lo.min(stage);
            hi = hi.max(stage);
        }
        self.node_at(n, u).clamp(lo, hi)
    }
    pub(crate) fn sample_at(&self, u: f64) -> Option<&[f64]> {
        if u == 0. {
            Some(&self.first)
        } else if u == 1. {
            Some(&self.last)
        } else if u == self.middle {
            Some(&self.stage)
        } else {
            None
        }
    }
    pub(crate) fn polynomial(&self, n: Node) -> Quadratic {
        self.sample_polynomial(|x| voltage(x, n))
    }
    pub(crate) fn sample_polynomial(&self, sample: impl Fn(&[f64]) -> f64) -> Quadratic {
        Quadratic::through(
            sample(&self.first),
            sample(&self.stage),
            sample(&self.last),
            self.middle,
        )
    }
    pub fn time_at(&self, u: f64) -> f64 {
        if u == 1. {
            self.end
        } else {
            self.start + (self.end - self.start) * u
        }
    }
    /// Half the magnitude of the dense second derivative, in physical time.
    pub(crate) fn curvature(&self, n: Node) -> f64 {
        let h = self.end - self.start;
        self.polynomial(n).a.abs() / h / h
    }
    pub(crate) const TR_WEIGHT: f64 = 1. / (2. * (2. - GAMMA));
    pub(crate) fn weights(&self) -> &'static [(f64, f64)] {
        const W: f64 = DenseStep::TR_WEIGHT;
        match self.method {
            Method::BackwardEuler => &[(1., 1.)],
            Method::Trapezoidal | Method::SpiceTrap | Method::Gear2 => &[(0., 0.5), (1., 0.5)],
            Method::TrBdf2 => &[(0., W), (GAMMA, W), (1., 1. - 2. * W)],
        }
    }
}
/// Counts of discarded steps that triggered a solver retry.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RejectionReasons {
    pub newton: u64,
    pub lte: u64,
    pub bound_step: u64,
    pub ringing: u64,
    /// Non-Newton trial failures, or unclassified retries from older checkpoints.
    pub other: u64,
}

impl std::fmt::Display for RejectionReasons {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "newton={} lte={} bound_step={} ringing={} other={}",
            self.newton, self.lte, self.bound_step, self.ringing, self.other
        )
    }
}

#[derive(Clone, Debug, Default)]
pub struct Stats {
    /// Transient limiter and sparse update counts. Like last_linear, this
    /// diagnostic is omitted from disk checkpoints.
    pub limited_nr: crate::LimitedNrTelemetry,
    pub failures: crate::FailureHistory,
    pub accepted: u64,
    /// Accepted steps ending at a noise cell boundary since initialization
    /// or disk restart. This diagnostic is not persisted to disk.
    pub cell_limited_steps: u64,
    pub rejected: u64,
    pub lte_rejected: u64,
    pub rejection_reasons: RejectionReasons,
    /// Largest projected PSP103 correlated channel-power fraction at accepted left endpoints.
    pub max_c_igid_squared: f64,
    pub damping_steps: u64,
    pub min_accepted: f64,
    /// Budget-normalized LTE of the last accepted step, zero before stepping.
    /// Like last_linear this diagnostic is not persisted to disk.
    pub last_lte: f64,
    pub last_linear: Metrics,
}

/// Incoming differential dv/dt and the delivered step's restart allowance (V/s).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ReplayedSlope {
    pub rate: f64,
    /// Absent only for a pending crossing restored from a tag 3 checkpoint.
    pub tolerance: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct NortonObservation {
    pub band: usize,
    pub slope_above: Option<bool>,
    pub replayed_slope: Option<ReplayedSlope>,
    pub v_pub: f64,
    pub i_pub: f64,
    pub charge: f64,
    pub rounds: Option<(crate::api::PhysTime, u8)>,
}

/// A simulator collection shared with immutable marks until the next write.
#[derive(Clone, Debug, Default)]
pub struct SnapshotData<T>(Arc<T>);

impl<T> From<T> for SnapshotData<T> {
    fn from(data: T) -> Self {
        Self(Arc::new(data))
    }
}
impl<T> std::ops::Deref for SnapshotData<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.0
    }
}
impl<T: Clone> std::ops::DerefMut for SnapshotData<T> {
    fn deref_mut(&mut self) -> &mut T {
        Arc::make_mut(&mut self.0)
    }
}
impl<'a, T> IntoIterator for &'a SnapshotData<T>
where
    &'a T: IntoIterator,
{
    type Item = <&'a T as IntoIterator>::Item;
    type IntoIter = <&'a T as IntoIterator>::IntoIter;
    fn into_iter(self) -> Self::IntoIter {
        self.0.as_ref().into_iter()
    }
}
impl<'a, T: Clone> IntoIterator for &'a mut SnapshotData<T>
where
    &'a mut T: IntoIterator,
{
    type Item = <&'a mut T as IntoIterator>::Item;
    type IntoIter = <&'a mut T as IntoIterator>::IntoIter;
    fn into_iter(self) -> Self::IntoIter {
        Arc::make_mut(&mut self.0).into_iter()
    }
}
// Only the structural partition is cached. Motion always comes from
// the two accepted biases, including after a retry or checkpoint restore.
#[derive(Debug)]
struct TralComponents {
    topology: Arc<()>,
    rows: Vec<Vec<Node>>,
}

impl TralComponents {
    fn new(c: &Circuit, dim: usize) -> Result<Self> {
        // Cut ideal DC supplies so a shared rail cannot couple idle loads.
        let split = c.connected_components(&[])?;
        let mut rows = split.components;
        if !split.dc_boundaries.is_empty() {
            // A standalone DC-biased load may disappear entirely in the
            // cut. Retain such islands as quiet components.
            let mut boundary = vec![false; dim];
            let mut rails = Vec::new();
            for supply in split.dc_boundaries {
                boundary[supply.rail.0] = true;
                boundary[supply.branch.0] = true;
                rails.push(supply.rail);
            }
            for group in c.connected_components(&rails)?.components {
                if group.iter().all(|n| boundary[n.0]) {
                    rows.push(group);
                }
            }
        }
        // Only islands with device charge can veto exact stamps. A passive
        // island or an unloaded supply has no dormant device to preserve.
        rows.retain_mut(|group| {
            group.retain(|&Node(i)| c.device_storage(i) && !c.source_branch(i));
            !group.is_empty()
        });
        Ok(Self {
            topology: c.topology.clone(),
            rows,
        })
    }
}

/// Trial work during profiled transients. These counters stay local to the
/// simulator and are never saved in a snapshot or checkpoint.
#[derive(Clone, Copy, Debug, Default)]
pub struct RingingProfile {
    pub suspects: u64,
    pub probe_pairs: u64,
    pub direct_retries: u64,
    pub damps: u64,
    pub gear_lte_rejects: u64,
    pub trap_lte_rejects: u64,
    pub ring_high_lte_only: u64,
    pub ring_significant_crossing: u64,
    /// Significant MX rows before the verdict, by arrival in state
    /// tolerances. Inclusive upper bounds are 1, 4, 16, 64 and infinity.
    pub ring_arrivals: [u64; 5],
    pub ring_soft_damps: u64,
    pub ring_charge_defect: u64,
    pub ring_crossing_and_defect: u64,
    pub ring_diffusion: u64,
    pub ring_first_after_gear: u64,
    pub ring_repeat_same_row: u64,
    pub ring_retry_h_ratio_sum: f64,
    pub ring_gear_retries: u64,
    pub ring_retry_newton_iters: u64,
    pub ring_retry_refactors: u64,
    pub predicted_gear: u64,
    pub ring_seeded: u64,
}

/// Signed charge drift on one assembled storage equation, in coulombs
/// (or the declared storage units for a scalar integrator).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChargeError {
    pub node: Node,
    pub sum: f64,
    /// Kahan rounding error subtracted from the next increment.
    pub comp: f64,
    /// Change on the last accepted interval, including Gear history.
    pub increment: f64,
}

/// Signed defects of the accepted equations F + k Q - history. These
/// measure solve residuals, not the integration method's truncation error.
/// Neither Newton nor the step controller reads these sums.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ChargeLedger {
    pub steps: u64,
    pub rows: Vec<ChargeError>,
}

impl ChargeLedger {
    pub fn get(&self, node: Node) -> Option<&ChargeError> {
        self.rows
            .binary_search_by_key(&node, |r| r.node)
            .ok()
            .map(|i| &self.rows[i])
    }

    fn new(c: &Circuit) -> Self {
        let mut meyer = vec![false; c.physical_unknowns()];
        if c.has_meyer_gates() {
            // stamp_meyer allocates three consecutive private rate rows.
            // Each declares two nonconserving entries (gate and pin) and
            // the same roundoff allowance. A charge tolerance alone can
            // also belong to a real storage node.
            for entries in c.charge_connections().windows(6) {
                let Node(i) = entries[0].0;
                if i.saturating_add(3) <= meyer.len()
                    && c.absolute_charge_tolerance(i) > 0.
                    && entries.iter().enumerate().all(|(j, &pair)| {
                        pair == (Node(i + j / 2), crate::GROUND)
                            && c.absolute_charge_tolerance(i + j / 2)
                                == c.absolute_charge_tolerance(i)
                    })
                {
                    meyer[i..i + 3].fill(true);
                }
            }
            // A private rate has no external voltage name.
            for (_, Node(i)) in c.named_nodes() {
                if let Some(rate) = meyer.get_mut(i) {
                    *rate = false;
                }
            }
        }
        let rows = (0..c.physical_unknowns())
            .filter(|&i| {
                c.has_charge_storage(i)
                    && HistoryTolerance::electrical(c, i)
                    && !c.is_osdi_flow_unknown(i)
                    && !c.bjt_phase_row(i)
                    && !(meyer[i] && c.device_storage(i))
            })
            .map(|i| ChargeError {
                node: Node(i),
                sum: 0.,
                comp: 0.,
                increment: 0.,
            })
            .collect();
        Self { steps: 0, rows }
    }

    fn commit(&mut self, method: Method, h: f64, previous_h: f64, residuals: &[[f64; 2]]) {
        debug_assert_eq!(self.rows.len(), residuals.len());
        for (row, &[mid, end]) in self.rows.iter_mut().zip(residuals) {
            row.increment = match method {
                Method::BackwardEuler => h * end,
                Method::SpiceTrap | Method::Trapezoidal => (h / 2.) * end,
                Method::TrBdf2 => {
                    let k = 2. / (GAMMA * h);
                    let w = 1. / (GAMMA * (2. - GAMMA));
                    (w * mid + end) / k
                }
                Method::Gear2 => {
                    // k d_n - back d_{n-1} = r_n. Summing r_n/k alone
                    // misses propagation of the preceding increment.
                    let (k, back) = gear_coefficients(h, previous_h);
                    (end + back * row.increment) / k
                }
            };
            let y = row.increment - row.comp;
            let next = row.sum + y;
            row.comp = (next - row.sum) - y;
            row.sum = next;
        }
        self.steps += 1;
    }
}

// Preserve the first tie, including the first NaN, which outranks any number.
fn worst_defect(worst: (usize, f64), next: (usize, f64)) -> (usize, f64) {
    if next.1 > worst.1 || (next.1.is_nan() && !worst.1.is_nan()) {
        next
    } else {
        worst
    }
}

// No snapshot or replay inherits work in progress. Trial buffers are
// overwritten before use, including after a failed trial.
#[derive(Debug, Default)]
struct TrialScratch {
    // Only the committed ledger is shared with in-memory snapshots.
    ledger: Option<SnapshotData<ChargeLedger>>,
    // Physical RHS, then signed residual, for the TR stage and endpoint.
    charge_defects: Vec<[f64; 2]>,
    source: charge_ledger::SourceScratch,
    mid_charge: Vec<f64>,
    hash_worker: Option<std::sync::mpsc::SyncSender<HashJob>>,
    tral_components: Option<TralComponents>,
    repair_origin: bool,
    history_tolerances: Option<HistoryTolerances>,
    // Derived exclusively from accepted samples. Never serialized.
    accepted_dd3: Vec<Differences>,
    ringing_rows: Option<RingingRows>,
    ringing_profile: RingingProfile,
    stage_iterations: usize,
    // Keep a rejected law's diagnostic only through retries of this step.
    storage_failure: Option<crate::api::AmsError>,
    // Measure the final-stage defect for the flight record and to check
    // that a storage cutback still advances the physical state.
    stage_defect: (usize, f64),
    defect_history: Vec<f64>,
    last_ring_row: Option<usize>,
    last_gear: bool,
    linear_charge: Option<(Arc<()>, Option<SparseLinearCharge>)>,
    algebraic: Option<(Arc<()>, Vec<bool>)>,
    history: Vec<f64>,
    // Floating KCL projects the injected noise separately from kQ.
    noise: Vec<f64>,
    // Newton seeds and interior LTE samples never overlap.
    bias: Vec<f64>,
    prediction_ranges: Vec<Option<PredictionRange>>,
    residual: crate::circuit::FlowScratch,
    endpoint: crate::circuit::EndpointSample,
    // Voltage plateau to confirm on the very next, shorter trial only.
    rejected_edge: Option<Vec<f64>>,
    current_probe: Option<Box<NativeCurrentProbe>>,
    supplies: Option<SupplyCurrents>,
    // The embedded quadrature still needs the solved stage in residual.
    supply_flow: crate::circuit::FlowScratch,
    // Current, two DD3 lags, and the candidate. Only the current rate survives.
    solution: HistoryRing<4>,
    charge: HistoryRing<4>,
    rate: HistoryRing<2>,
    chord: Vec<f64>,
    lte: LteScratch,
    #[cfg(test)]
    accepted_lte: f64,
    #[cfg(test)]
    replay_rejections: Option<Vec<crate::circuit::f0_replay::State>>,
}

// Unlimited Jacobian samples can still write limiter state and destroy
// a saved Newton tangent. Keep both arenas and stamps private to LTE.
#[derive(Debug)]
struct NativeCurrentProbe {
    worker: Circuit,
    load: Vec<(usize, usize, f64)>,
    private_scale: Vec<Option<f64>>,
}

// Keep the KCL row and its corresponding current unknown together. Both
// fixed rails and time-dependent voltage clamps can supply a nonlinear load.
#[derive(Debug)]
struct SupplyCurrents {
    topology: Arc<()>,
    rows: Vec<(usize, usize)>,
}

// On a linear circuit capacitance() returns the assembled C_lin, including
// branch flux. Keep the exact coefficient order and the full vector length.
// This plan says nothing about native Q, KCL or the LTE stencil.
#[derive(Debug)]
struct SparseLinearCharge {
    matrix: crate::linear::Matrix,
    rows: Vec<usize>,
}

impl SparseLinearCharge {
    fn new(c: &Circuit, t: f64, x: &[f64]) -> Result<Option<Self>> {
        // Small systems already have a bit mask in ChargeModel. Leave
        // verified Newton balances and compensated floating plates to it too.
        let n = x.len();
        if n <= u64::BITS as usize
            || c.traits().nonlinear()
            || c.reduced_newton
            || !c.floating_charge_groups().is_empty()
            || (0..n).filter(|&i| c.differential(i)).nth(n / 2).is_some()
            || (0..n).any(|i| c.residual_row(Node(i)) != Node(i))
        {
            return Ok(None);
        }
        let matrix = c.capacitance(t, x)?;
        let rows = (0..n).filter(|&i| !matrix.row(i).is_empty()).collect();
        Ok(Some(Self { matrix, rows }))
    }

    fn map_into(
        &self,
        x: &[f64],
        out: &mut [f64],
        empty: f64,
        map: impl Fn(usize, f64) -> f64,
    ) -> Result<()> {
        out.fill(empty);
        for &i in &self.rows {
            let q: f64 = self.matrix.row(i).iter().map(|&(j, a)| a * x[j]).sum();
            if !q.is_finite() {
                return Err(error("non-finite DAE residual or charge"));
            }
            out[i] = map(i, q);
        }
        Ok(())
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Ringing {
    Quiet,
    Damp,
    // Reject and subdivide without switching the whole circuit to Gear.
    Refine,
    Retry,
}

// For a stiff real pole, Trap's amplification (2 - h/tau)/(2 + h/tau)
// tends to -1. One full step flips the rate once, two equal half steps
// flip it twice. A resolved extremum retains its direction on refinement.
// Require the even samples to retain at least half the initial amplitude
// and the two odd samples to agree more closely than the two phases.
fn trap_sawtooth(start: f64, full: f64, mid: f64, refined: f64, floor: f64) -> bool {
    opposed(start, mid)
        && opposed(mid, refined)
        && opposed(full, refined)
        && start.abs().min(refined.abs()) > floor
        && mid.abs().min(full.abs()) > floor
        && (0.5 * start.abs()..=start.abs() + floor).contains(&refined.abs())
        && (full - mid).abs() < 0.5 * (full - refined).abs()
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Prediction {
    Off,
    History,
    LteRetry,
}

// Keep the separate predictor and the fused history pass on exactly the
// same stencil, including division order on nonuniform steps.
fn quadratic_terms(dt: f64, h: f64, k: f64) -> Option<impl Fn(f64, f64, f64) -> (f64, f64)> {
    if !(dt > 0. && dt <= 2. * h && h <= 2. * k && h >= 0.5 * k) {
        return None;
    }
    let curve = dt * (dt + h) / (h + k);
    Some(move |x, y, z| ((dt / h) * (x - y), curve * ((x - y) / h - (y - z) / k)))
}

// Treatment of a secant that exceeds the junction step on a single row.
#[derive(Clone, Copy, PartialEq, Eq)]
enum FastRow {
    Veto,
    ClampedLinear,
    ClampedQuadratic,
}

impl FastRow {
    #[inline]
    fn guess(self, x: f64, (linear, correction): (f64, f64)) -> Option<f64> {
        if !linear.is_finite() || !correction.is_finite() {
            return None;
        }
        if linear.abs() > JUNCTION_STEP {
            match self {
                Self::Veto => return None,
                Self::ClampedLinear => {
                    return Some(x + linear.clamp(-JUNCTION_STEP, JUNCTION_STEP))
                }
                Self::ClampedQuadratic => {}
            }
        }
        // Limit curvature to half the secant so it cannot reverse the slope.
        let bound = 0.5 * linear.abs();
        let change = linear + correction.clamp(-bound, bound);
        Some(x + change.clamp(-JUNCTION_STEP, JUNCTION_STEP))
    }
}

#[derive(Clone, Copy, Debug)]
enum MidpointRow {
    Differential,
    Branch,
    Algebraic,
}

#[derive(Debug)]
struct RingingRows {
    topology: Arc<()>,
    atol: f64,
    rows: Vec<usize>,
    floors: Vec<f64>,
    plate: Vec<usize>,
    candidates: Vec<u8>,
    kinds: Vec<MidpointRow>,
    #[cfg(test)]
    decay: Vec<usize>,
    prepared: bool,
}

impl RingingRows {
    fn new(c: &Circuit, atol: f64, dim: usize) -> Self {
        let mut rows = Vec::new();
        let floors = (0..c.physical_unknowns())
            .map(|i| {
                if c.modal_slot(i) {
                    f64::INFINITY
                } else if c.differential(i) {
                    rows.push(i);
                    c.storage_state_atol(i, atol)
                } else {
                    // Diffusion can also reverse an incident constraint current.
                    if c.has_diffusion() && (c.diffusion_row(i) || c.diffusion_branch(i)) {
                        rows.push(i);
                    }
                    f64::INFINITY
                }
            })
            .collect();
        // The turn screen must cover every undriven scalar storage row.
        debug_assert!(c
            .decay_rows()
            .iter()
            .all(|row| rows.binary_search(row).is_ok()));
        // One moving off-diagonal column suffices to prove coupling.
        // Verify each proposed plate against the assembled charge pattern:
        // shorts and device stamps need not be symmetric. A missing or
        // stationary plate leaves the original full-row check in place.
        let mut plate: Vec<_> = (0..c.physical_unknowns()).collect();
        let zero = vec![0.; dim];
        let mut probe = vec![0.; dim];
        for &(a, b) in c.charge_connections() {
            for (Node(i), Node(j)) in [(a, b), (b, a)] {
                if i < plate.len() && j < dim && i != j && plate[i] == i {
                    probe[j] = 1.;
                    if c.coupled_charge(i, &zero, &probe) {
                        plate[i] = j;
                    }
                    probe[j] = 0.;
                }
            }
        }
        Self {
            topology: c.topology.clone(),
            atol,
            rows,
            floors,
            plate,
            candidates: vec![0; c.physical_unknowns()],
            #[cfg(test)]
            decay: c.decay_rows(),
            kinds: (0..dim)
                .map(|i| {
                    if c.differential(i) {
                        MidpointRow::Differential
                    } else if c.source_branch(i) {
                        MidpointRow::Branch
                    } else {
                        MidpointRow::Algebraic
                    }
                })
                .collect(),
            prepared: false,
        }
    }

    fn get<'a>(cache: &'a mut Option<Self>, sim: &Simulator) -> &'a mut Self {
        let c = &sim.circuit;
        let atol = sim.config.atol;
        if cache
            .as_ref()
            .is_none_or(|plan| !Arc::ptr_eq(&plan.topology, &c.topology) || plan.atol != atol)
        {
            *cache = Some(Self::new(c, atol, sim.x.len()));
        }
        cache.as_mut().unwrap()
    }

    fn active_turn(&self, c: &Circuit, mut suspect: impl FnMut(usize) -> bool) -> bool {
        // Only spans visited by screened_midpoint can have turn flags.
        if let Some(spans) = c.active_spans() {
            crate::circuit::active_ranges(spans, 0, self.candidates.len()).any(|r| {
                let start = r.start;
                Self::scan_turns(&self.candidates[r], |i| suspect(start + i))
            })
        } else {
            self.any_turn(suspect)
        }
    }

    fn any_turn(&self, suspect: impl FnMut(usize) -> bool) -> bool {
        Self::scan_turns(&self.candidates, suspect)
    }

    fn scan_turns(candidates: &[u8], mut suspect: impl FnMut(usize) -> bool) -> bool {
        // One bit per byte. Skip eight quiet rows at once, in mesh order.
        let (blocks, tail) = candidates.as_chunks::<8>();
        for (j, block) in blocks.iter().enumerate() {
            let mut mask = u64::from_le_bytes(*block);
            while mask != 0 {
                if suspect(j * 8 + mask.trailing_zeros() as usize / 8) {
                    return true;
                }
                mask &= mask - 1;
            }
        }
        tail.iter()
            .enumerate()
            .any(|(i, &flag)| flag != 0 && suspect(blocks.len() * 8 + i))
    }
}

// Keep the backing arrays private to a simulator. A rejected candidate can
// be overwritten immediately. An accepted array becomes writable only after
// it leaves the stencil and all snapshots have released it.
#[derive(Debug)]
pub(crate) struct HistoryRing<const N: usize>([Option<Arc<[f64]>>; N]);

impl<const N: usize> Default for HistoryRing<N> {
    fn default() -> Self {
        Self([const { None }; N])
    }
}

impl<const N: usize> HistoryRing<N> {
    pub(crate) fn write(&mut self, len: usize, fill: impl FnOnce(&mut [f64])) -> Arc<[f64]> {
        let mut buffer = self.take(len);
        fill(Arc::get_mut(&mut buffer).unwrap());
        self.recycle(buffer.clone());
        buffer
    }

    // These rings belong to a single coordinate layout. Initialize
    // padding only when allocating a slot (including a pinned snapshot).
    // The accepted rate is -F, so its padding is negative zero.
    fn sample<const RATE: bool>(&mut self, circuit: &Circuit, src: &[f64]) -> Arc<[f64]> {
        let mut buffer = self.take_filled(src.len(), if RATE { -0. } else { 0. });
        let dst = Arc::get_mut(&mut buffer).unwrap();
        let copy = |dst: &mut [f64], src: &[f64]| {
            if RATE {
                for (d, &v) in dst.iter_mut().zip(src) {
                    *d = -v;
                }
            } else {
                dst.copy_from_slice(src);
            }
        };
        if let Some(spans) = circuit.active_spans() {
            for span in spans {
                copy(&mut dst[span.clone()], &src[span.clone()]);
            }
        } else {
            copy(dst, src);
        }
        self.recycle(buffer.clone());
        buffer
    }

    // Newton may need the prefix for charge assembly long before the
    // local truncation slots can be filled from a verified native sample.
    pub(crate) fn take(&mut self, len: usize) -> Arc<[f64]> {
        self.take_filled(len, 0.)
    }

    pub(crate) fn take_filled(&mut self, len: usize, initial: f64) -> Arc<[f64]> {
        // Most recent first. Size slots lazily so BE needs just two arrays.
        let slot = self
            .0
            .iter()
            .position(|s| s.as_ref().is_none_or(|a| Arc::strong_count(a) == 1))
            .unwrap_or(N - 1);
        self.0[..=slot].rotate_right(1);
        // A snapshot may pin even the oldest slot. Never copy its contents
        // on write since fill replaces the entire sample.
        if let Some(mut buffer) = self.0[0].take() {
            if buffer.len() == len && Arc::get_mut(&mut buffer).is_some() {
                return buffer;
            }
        }
        Arc::from_iter(std::iter::repeat_n(initial, len))
    }

    pub(crate) fn recycle(&mut self, buffer: Arc<[f64]>) {
        self.0[0] = Some(buffer);
    }
}

// One entry per history stencil, in history_lte order. Parallel branches
// sharing an assembled row still have distinct voltage resolutions.
#[derive(Debug)]
struct HistoryTolerances {
    topology: Arc<()>,
    atol: f64,
    // The row capacitance is consumed at bind time. Stream the row
    // index with its tolerance instead of rereading the optional value.
    rows: Vec<(usize, HistoryTolerance)>,
    caps: Vec<HistoryTolerance>,
    depletion: std::collections::BTreeMap<usize, [Node; 2]>,
    line_rc: std::collections::BTreeSet<usize>,
    electrical: Option<ElectricalStencil>,
}

// In a purely electrical stencil the current floor is shared by all
// slots. Store only the per-slot charge scales and addresses in the hot
// stream. Keep the general tolerances for cold and repaired histories.
#[derive(Debug)]
struct ElectricalStencil {
    flow: f64,
    rows: Vec<(usize, f64, Option<f64>)>,
    caps: Vec<(Node, Node, f64, f64)>,
}

impl ElectricalStencil {
    fn bind(
        c: &Circuit,
        plan: &crate::circuit::HistoryLte,
        rows: &[(usize, HistoryTolerance)],
        caps: &[HistoryTolerance],
    ) -> Option<Self> {
        if rows.len() + caps.len() < 4 * CHUNK_ROWS {
            return None;
        }
        let flow = c.current_tolerance();
        let common = |tol: &HistoryTolerance| match *tol {
            HistoryTolerance::Storage {
                absolute: 0.,
                flow: f,
                reference,
                electrical: true,
            } if f == flow => Some((reference, None)),
            HistoryTolerance::Capacitor {
                absolute: 0.,
                flow: f,
                reference,
                electrical: true,
                resolution,
            } if f == flow => Some((reference, Some(resolution))),
            _ => None,
        };
        let rows = rows
            .iter()
            .map(|(i, tol)| {
                let (reference, resolution) = common(tol)?;
                Some((*i, reference, resolution))
            })
            .collect::<Option<_>>()?;
        let caps = plan
            .caps
            .iter()
            .zip(caps)
            .map(|(&(p, n, cap, _), tol)| {
                let (reference, resolution) = common(tol)?;
                resolution?;
                Some((p, n, cap, reference))
            })
            .collect::<Option<_>>()?;
        Some(Self { flow, rows, caps })
    }

    #[inline]
    fn tolerance(&self, reference: f64, resolution: Option<f64>) -> HistoryTolerance {
        let flow = self.flow;
        match resolution {
            Some(resolution) => HistoryTolerance::Capacitor {
                absolute: 0.,
                flow,
                reference,
                electrical: true,
                resolution,
            },
            None => HistoryTolerance::Storage {
                absolute: 0.,
                flow,
                reference,
                electrical: true,
            },
        }
    }
}

#[derive(Debug)]
enum HistoryTolerance {
    Integrator(f64),
    Derivative {
        absolute: f64,
        flow: f64,
        gain: f64,
        flux: bool,
    },
    Storage {
        absolute: f64,
        flow: f64,
        reference: f64,
        electrical: bool,
    },
    Capacitor {
        absolute: f64,
        flow: f64,
        reference: f64,
        electrical: bool,
        resolution: f64,
    },
}

// CHGTOL is a single per-step rate floor for electrical slots. Keep its
// multiply and divide in that order, including for nonuniform steps.
#[derive(Clone, Copy)]
struct HistoryRates {
    h: f64,
    rtol: f64,
    switching: bool,
    limit_bias: bool,
    floor: Option<f64>,
}

impl HistoryTolerance {
    // Native local charge slots follow the physical rows. Only physical
    // rows can be flux equations, but either kind can store thermal energy.
    fn electrical(c: &Circuit, row: usize) -> bool {
        (row >= c.physical_unknowns() || !c.source_branch(row)) && c.thermal_charge_atol(row) == 0.
    }

    fn derivative(c: &Circuit, row: usize) -> Option<Self> {
        let d = c.derivative(row)?;
        Some(Self::Derivative {
            absolute: c.absolute_charge_tolerance(row),
            flow: c.flow_atol(row),
            gain: d.gain,
            flux: d.flux,
        })
    }

    fn new(c: &Circuit, row: usize, cap: Option<f64>, config: &Config) -> Self {
        if let Some(tol) = Self::derivative(c, row) {
            return tol;
        }
        if let Some(absolute) = c.integrator_atol(row, config.atol) {
            return Self::Integrator(absolute);
        }
        let absolute = c.absolute_charge_tolerance(row);
        let flow = c.flow_atol(row);
        let electrical = Self::electrical(c, row);
        // At unit relative tolerance this returns the native/flux
        // reference itself, or zero for an unfloored storage law.
        let reference = c.relative_storage_tolerance(row, 0., 1.);
        if let Some(cap) = cap {
            Self::Capacitor {
                absolute,
                flow,
                reference,
                electrical,
                resolution: cap.abs() * config.atol,
            }
        } else {
            Self::Storage {
                absolute,
                flow,
                reference,
                electrical,
            }
        }
    }

    #[inline]
    fn rate(&self, rates: HistoryRates, charge: f64, rate: f64) -> f64 {
        let HistoryRates {
            h,
            rtol,
            switching,
            limit_bias,
            floor,
        } = rates;
        let stored = |absolute: f64, reference: f64, q: f64| {
            absolute + rtol * if reference > 0. { q.max(reference) } else { q }
        };
        let (tol, electrical) = match *self {
            Self::Integrator(absolute) => return absolute / h + rtol * (charge / h).max(rate),
            Self::Derivative {
                absolute,
                flow,
                gain,
                flux,
            } => {
                let tol = (flow + rtol * rate).max((absolute + rtol * charge) / h);
                return if flux || gain == 0. {
                    tol
                } else {
                    tol.max(floor.unwrap_or(0.) / gain)
                };
            }
            Self::Storage {
                absolute,
                flow,
                reference,
                electrical,
            } => (
                (flow + rtol * rate).max(stored(absolute, reference, charge) / h),
                electrical,
            ),
            Self::Capacitor {
                absolute,
                flow,
                reference,
                electrical,
                resolution,
            } => {
                // Limit current to C * VNTOL per step. Switching circuits
                // also retain that absolute floor on a discharged branch.
                let storage = if switching {
                    stored(absolute, reference, charge).max(absolute + resolution)
                } else {
                    stored(
                        absolute,
                        reference,
                        charge.max(resolution.min(crate::circuit::SPICE_STORAGE_REFERENCE)),
                    )
                };
                let current = flow.min(resolution / h) + rtol * rate;
                let tol = current.max(storage / h);
                let tol = if limit_bias {
                    // DD3 differences the full charge, even when the linear
                    // diagonal is only TT * GMIN. Keep the bias limit above
                    // the same charge roundoff used by the ringing screen.
                    let limit = current + (resolution + absolute) / h;
                    tol.min(limit.max(64. * f64::EPSILON * charge / h))
                } else {
                    tol
                };
                (tol, electrical)
            }
        };
        match floor {
            Some(q) if electrical => tol.max(q),
            _ => tol,
        }
    }
}

#[derive(Debug, Default)]
struct LteScratch {
    maxima: Vec<ControlFlow<(usize, f64), f64>>,
    trial_dd3: Vec<Differences>,
    peak_rows: Vec<usize>,
    history_peak: Option<(usize, f64)>,
    rankings: Vec<LteRanking>,
    track_tral: bool,
    // One-shot scaling for the next filled charge stencil only.
    history_mult: Option<f64>,
    // Original LTE on a passing trial, for the independent ringing check.
    unscaled_peak: f64,
}

#[derive(Debug, Default)]
struct LteRanking {
    top: [TopFive; 3],
    failed_charge: Vec<usize>,
}

impl TrialScratch {
    // Damping and Euler restarts keep the configured method's source
    // of midpoint storage. Only fixed-step BE forms a chord of its own.
    fn recycle_stage(&mut self, c: &Circuit, config: &Config, stage: Vec<f64>) {
        if matches!(config.method, Method::Gear2 | Method::SpiceTrap)
            || (config.method == Method::BackwardEuler && !config.adaptive)
        {
            self.chord = stage;
        } else {
            c.recycle_solution(stage);
        }
    }

    fn recycle_trial(&mut self, c: &Circuit, config: &Config, stage: Vec<f64>, last: Vec<f64>) {
        c.recycle_endpoint(last);
        self.recycle_stage(c, config, stage);
    }
}

fn refill(buffer: &mut Vec<f64>, values: impl ExactSizeIterator<Item = f64>) -> &mut [f64] {
    if buffer.len() == values.len() {
        for (dst, value) in buffer.iter_mut().zip(values) {
            *dst = value;
        }
    } else {
        buffer.clear();
        buffer.extend(values);
    }
    buffer
}

// The adapter carries its accepted Taylor reference across steps. Numerical
// LU factors and reduced entry chords belong to the local workspace and
// cannot be reconstructed from that reference. Give live and restored
// steps the same entry state while retaining all within-step chords.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TangentScope {
    Step,
    Trajectory,
}

impl TangentScope {
    fn for_circuit(circuit: &Circuit) -> Self {
        if circuit.has_adapter_bypass() {
            Self::Step
        } else {
            Self::Trajectory
        }
    }
}

#[derive(Debug)]
pub struct Simulator {
    pub(crate) event_shooting: bool,
    // Forced shooting recovers algebraic clock resets after orbit closure.
    pub(crate) defer_clock_projection: bool,
    pub(crate) sampled_clock: bool,
    // Only clocked replays may refine a fixed step for switch charge.
    // Ordinary fixed meshes also drive bit-exact replay and adjoints.
    switch_plates: Vec<usize>,
    /// Fresh-start diagnostics in OSDI instance order, indexed like osdi_node.
    pub uic_warnings: Vec<(usize, &'static str)>,
    tangent_scope: TangentScope,
    lineage: Arc<()>,
    scratch: TrialScratch,
    source_charge: SourceChargeLedger,
    pub(crate) norton: SnapshotData<Vec<NortonObservation>>,
    pub conservation_stats: crate::Conservation,
    accepted: Accepted,
    pub circuit: Circuit,
    pub config: Config,
    pub guards: SnapshotData<Vec<SsE2l>>,
    pub time: f64,
    pub x: Arc<[f64]>,
    pub reports: SnapshotData<PortReports>,
    pub current_probes: SnapshotData<Vec<CurrentProbe>>,
    pub stats: Stats,
    controller: Controller,
    /// Running digest, or zero for an incomplete trajectory. Prefer
    /// [Simulator::trajectory_digest] when observation may have been disabled.
    pub trajectory_hash: u64,
    pub(crate) flight_record: crate::flight::FlightRecord,
}

// Snapshots, portable checkpoints and disk images all carry the same u64.
// Reserve zero for an unavailable digest, distinct from the valid empty
// trajectory (FNV_OFFSET), including when the only skipped event was a jump.
const INCOMPLETE_TRAJECTORY: u64 = 0;

impl PortableCheckpoint {
    /// Digest of the complete trajectory up to this checkpoint, if available.
    pub fn trajectory_digest(&self) -> Option<u64> {
        let hash = self.trajectory_hash();
        (hash != INCOMPLETE_TRAJECTORY).then_some(hash)
    }
}

#[derive(Clone, Debug, Default)]
struct StorageHistory {
    samples: SnapshotData<ChargeHistory>,
    dd3_valid: bool,
}

impl StorageHistory {
    fn clear(&mut self) {
        self.dd3_valid = false;
        if !self.samples.is_empty() {
            self.samples.clear();
        }
    }
}

impl std::ops::Deref for StorageHistory {
    type Target = SnapshotData<ChargeHistory>;
    fn deref(&self) -> &Self::Target {
        &self.samples
    }
}

impl std::ops::DerefMut for StorageHistory {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.dd3_valid = false;
        &mut self.samples
    }
}

#[cfg(test)]
#[derive(Default)]
struct MxLadder {
    dominant: Option<(usize, f64)>,
}

#[cfg(test)]
impl MxLadder {
    const HOLD_FROM: f64 = 0.55;

    // Hold the accepted retry itself. The next smooth interval can grow.
    fn hold(&mut self, err: f64, rejected: bool, peak: Option<(usize, f64)>) -> bool {
        // Ignore roundoff peaks. With cubic error, doubling h at 1/32
        // of budget can already consume a quarter of the budget.
        let accelerating = self
            .dominant
            .zip(peak)
            .is_some_and(|((old_row, old), (row, now))| {
                row == old_row && now >= 1. / 32. && now > 2. * old
            });
        self.dominant = peak;
        rejected || (Self::HOLD_FROM..=1.).contains(&err) || (err < Self::HOLD_FROM && accelerating)
    }
}

#[derive(Clone, Debug)]
struct Controller {
    noise_cell: Option<NoiseCell>,
    // At an ordinary boundary, host events still settle against the outgoing cell.
    freeze_next_cell: bool,
    next_h: f64,
    previous_error: f64,
    ladder_dwell: u8,
    // Trapezoidal tracks state increments, SpiceTrap tracks diffusion
    // rate increments. Both survive rollback and disk continuation.
    delta: Arc<[f64]>,
    alternating: Arc<[usize]>,
    // Shared checkpoint word. Damping always occupies the low two bits
    // (0..=3). Upper bits are zero in legacy images and outside mx.
    damp: usize,
    charge_history: StorageHistory,
    // Previous accepted MNA charge/flux, distinct from device-local LTE samples.
    previous: Option<ChargeSample>,
}
// LTE can drive a UIC start into the access-resistance boundary layer.
// Only a Newton failure there can trigger a one-shot retry of a previously
// converged step without LTE. An LTE rejection alone must keep cutting h.
struct UicStart {
    h_first: f64,
    largest: f64,
    escaped: bool,
}

impl UicStart {
    fn escape(&mut self, retry_h: f64) -> Option<f64> {
        if !self.escaped && self.largest > 0. && retry_h < self.h_first / 4096. {
            self.escaped = true;
            Some(self.largest)
        } else {
            None
        }
    }
}

impl Controller {
    fn damping(&self) -> usize {
        self.damp & 3
    }

    fn set_damping(&mut self, steps: usize) {
        debug_assert!(steps <= 3);
        self.damp = (self.damp & !3) | steps;
    }

    fn governor(&self) -> DefectGovernor {
        DefectGovernor(self.damp >> 2)
    }

    fn set_governor(&mut self, governor: DefectGovernor) {
        self.damp = (governor.0 << 2) | self.damping();
    }

    fn cut_history(&mut self, reset_alternating: bool) {
        self.previous_error = 1.;
        self.ladder_dwell = 0;
        self.set_damping(0);
        self.charge_history.clear();
        self.previous = None;
        if reset_alternating {
            // A saved controller may pin both arrays. Copying its old
            // increments just to overwrite them would waste a full pass.
            fn reset<T: Copy + Default>(array: &mut Arc<[T]>) {
                if let Some(values) = Arc::get_mut(array) {
                    values.fill(T::default());
                } else {
                    *array = Arc::from_iter(std::iter::repeat_n(T::default(), array.len()));
                }
            }
            reset(&mut self.delta);
            reset(&mut self.alternating);
        }
    }

    fn finish_uic_escape(&mut self, h: f64) {
        // Discard the layer's slope but keep the held noise draw and any
        // pending cell boundary for the next step.
        self.cut_history(true);
        self.next_h = h;
    }

    fn reset(&mut self, config: &Config) {
        self.noise_cell = None;
        self.freeze_next_cell = false;
        self.next_h = config.initial_step.min(config.max_step);
        self.cut_history(true);
    }
}
#[derive(Clone, Debug)]
pub(crate) struct ChargeSample {
    pub(crate) time: f64,
    pub(crate) x: Arc<[f64]>,
    pub(crate) q: Arc<[f64]>,
}
// The LTE stencil is always in chronological order, including on disk.
#[derive(Clone, Debug, Default)]
pub(crate) enum ChargeHistory {
    #[default]
    Empty,
    One(ChargeSample),
    Two([ChargeSample; 2]),
}

impl ChargeHistory {
    fn clear(&mut self) {
        *self = Self::Empty;
    }

    fn push(&mut self, sample: ChargeSample) {
        *self = match std::mem::take(self) {
            Self::Empty => Self::One(sample),
            Self::One(old) | Self::Two([_, old]) => Self::Two([old, sample]),
        };
    }
}

impl std::ops::Deref for ChargeHistory {
    type Target = [ChargeSample];
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Empty => &[],
            Self::One(sample) => std::slice::from_ref(sample),
            Self::Two(pair) => pair,
        }
    }
}

impl std::ops::DerefMut for ChargeHistory {
    fn deref_mut(&mut self) -> &mut Self::Target {
        match self {
            Self::Empty => &mut [],
            Self::One(sample) => std::slice::from_mut(sample),
            Self::Two(pair) => pair,
        }
    }
}

// Replay uses descriptor states when sufficient, plus private instance
// history for models that require it. The Newton workspace stays live.
pub(crate) type NativeImage = Arc<[(usize, zams_osdi::OsdiStateSnapshot)]>;
pub(crate) fn limiter_values(image: &NativeImage) -> impl Iterator<Item = f64> + '_ {
    image
        .iter()
        .flat_map(|(_, state)| state.state_values().iter().copied())
}

pub(crate) struct BypassSnapshot {
    pub(crate) devices: Vec<(usize, zams_osdi::OsdiBypassSnapshot)>,
    pub(crate) endpoint: Option<NativeImage>,
}

/// Accepted numerical state and pending events for replay on the originating simulator.
pub struct SimSnapshot {
    source_charge: SourceChargeLedger,
    evolution: Option<Arc<crate::circuit::ModalLayout>>,
    ledger: Option<SnapshotData<ChargeLedger>>,
    run_inputs: Option<Arc<crate::circuit::RunInputs>>,
    floating_jump: Option<f64>,
    pub(crate) terminal_history: Option<Arc<TerminalHistory>>,
    bypass_bank: Option<Arc<BypassSnapshot>>,
    dense_promoted: [bool; 2],
    reduced_fallbacks: ReducedFallbacks,
    newton: Option<Arc<[u8]>>,
    probe_biases: crate::circuit::ProbeBiases,
    line_history: Arc<[crate::LineHistory]>,
    channels: Arc<[crate::passive::Channel]>,
    topology: Arc<()>,
    lineage: Arc<()>,
    pub(crate) noise_right_limit: std::sync::OnceLock<Arc<[f64]>>,
    initial_dc: bool,
    startup_dc: Option<Arc<[f64]>>,
    pub(crate) norton: SnapshotData<Vec<NortonObservation>>,
    pub(crate) norton_drives: Arc<[crate::NortonRamp]>,
    bound_step: f64,
    native: Option<NativeImage>,
    tral: Option<crate::TralImage>,
    truncation: Option<Arc<[f64]>>,
    pub(crate) time: f64,
    pub(crate) x: Arc<[f64]>,
    pub(crate) trajectory_hash: u64,
    transitions: Arc<[crate::vams::Transition]>,
    drivers: crate::driver_breaks::Drivers,
    switches: Arc<[crate::Switch]>,
    guards: SnapshotData<Vec<SsE2l>>,
    q: Arc<[f64]>,
    qdot: Arc<[f64]>,
    controller: Controller,
    reports: SnapshotData<PortReports>,
    pub(crate) probes: SnapshotData<Vec<CurrentProbe>>,
    pub(crate) stats: Stats,
    conservation: crate::Conservation,
}
#[derive(Clone, Debug)]
struct Accepted {
    initial_dc: bool,
    startup_dc: Option<Arc<[f64]>>,
    bound_step: f64,
    native: Option<NativeImage>,
    tral: Option<crate::TralImage>,
    truncation: Option<Arc<[f64]>>,
    time: f64,
    x: Arc<[f64]>,
    circuit: Circuit,
    q: Arc<[f64]>,
    qdot: Arc<[f64]>,
}
impl SimSnapshot {
    pub(crate) fn ends_noise_cell(&self) -> bool {
        self.controller.freeze_next_cell
    }

    fn restore_devices(
        &self,
        circuit: &mut Circuit,
        native: Option<NativeImage>,
    ) -> Result<Accepted> {
        circuit.check_modal_layout(self.evolution.as_deref(), &self.guards, &self.probes)?;
        circuit.native_restore(&native)?;
        circuit.evolution.clone_from(&self.evolution);
        circuit.floating_jump = self.floating_jump;
        circuit.terminal_history.clone_from(&self.terminal_history);
        circuit.set_dense_promoted(self.dense_promoted);
        circuit.line_history = self.line_history.clone();
        circuit.channels = self.channels.clone();
        circuit.norton_drives = self.norton_drives.clone();
        circuit.transitions = self.transitions.clone();
        circuit.run_inputs.clone_from(&self.run_inputs);
        circuit.drivers = self.drivers.clone();
        circuit.switches = self.switches.clone();
        Ok(Accepted {
            initial_dc: self.initial_dc,
            startup_dc: self.startup_dc.clone(),
            bound_step: self.bound_step,
            native,
            tral: self.tral.clone(),
            truncation: self.truncation.clone(),
            time: self.time,
            x: self.x.clone(),
            q: self.q.clone(),
            qdot: self.qdot.clone(),
            circuit: circuit.clone(),
        })
    }
}
impl Accepted {
    fn sample(c: &Circuit, t: f64, x: Arc<[f64]>) -> Result<Self> {
        let _timer = Other::EndpointSample.enter();
        let q = c.charges_at(t, &x)?.into();
        let (flow, bound_step) = c.flow_with_bound(t, &x)?;
        let qdot = negative(flow);
        Ok(Self {
            initial_dc: false,
            startup_dc: None,
            bound_step,
            native: c.native_snapshot(),
            tral: None,
            truncation: None,
            time: t,
            x,
            circuit: c.clone(),
            q,
            qdot,
        })
    }
}
// Both comparisons are strict. Multiplying to compare signs would lose
// reversals of tiny increments to underflow.
fn opposite_signs(a: f64, b: f64) -> bool {
    ((a < 0.) & (b > 0.)) | ((a > 0.) & (b < 0.))
}

// Use distinct single bits so the sparse mask iterator visits either
// kind of candidate exactly once.
const COUPLED_TURN: u8 = 2;

fn turn_candidate(delta: f64, floor: f64, turned: bool, rate: f64, flow: f64) -> u8 {
    ((delta.abs() > floor) & (turned | opposite_signs(rate, -flow))) as u8
}

fn opposed(a: f64, b: f64) -> bool {
    (a < 0. && b > 0.) || (a > 0. && b < 0.)
}
fn negative(flow: Vec<f64>) -> Arc<[f64]> {
    Arc::from_iter(flow.into_iter().map(|f| -f))
}
// First and second divided differences in history_lte stencil order.
type Differences = [f64; 2];
type LteScore = (LteKind, usize, f64);
type LteMeasurement = (f64, Option<[TopFive; 3]>);

// Independent Euler solves from the same Q(0-) give x(s) = jump + a*s +
// b*s² + O(s³). This difference cancels the plateau and linear motion.
// The quadratic contributes 3*b*h²/8, so scale to the BE error b*h²/2.
fn meyer_defect(quarter: f64, half: f64, full: f64) -> f64 {
    (4. / 3.) * ((full - half) - 2. * (half - quarter)).abs()
}

// Multiplying by a rounded reciprocal can change a step decision. Only
// binary powers have an exact reciprocal (when representable). Keep the
// original single division for every other interval, including sums.
fn interval_inverse(dt: f64) -> impl Fn(f64) -> f64 {
    let inv = dt.recip();
    let exact = dt.to_bits() & ((1_u64 << 52) - 1) == 0 && inv.is_normal();
    move |value| if exact { value * inv } else { value / dt }
}

// Only a cold stencil needs the two older samples. The accepted cache
// already holds these differences in row order, including capacitor slots.
fn dd3_lag(restart: bool, h1: f64, h2: f64) -> impl Fn(f64, f64, f64) -> Differences {
    let inv_h1 = interval_inverse(h1);
    let inv_h2 = interval_inverse(h2);
    let inv_h12 = interval_inverse(h1 + h2);
    move |start, prev, old| {
        let d1 = inv_h1(start - prev);
        let dd1 = if restart {
            0.
        } else {
            inv_h12(d1 - inv_h2(prev - old))
        };
        [d1, dd1]
    }
}

// Follow an imposed step through ideal branches and across moving plates.
fn voltage_impulse_rows(
    c: &Circuit,
    first: &[f64],
    last: &[f64],
    cap: &crate::linear::Matrix,
    mut pending: Vec<Node>,
) -> Vec<bool> {
    if pending.is_empty() {
        return Vec::new();
    }
    let mut edges = vec![Vec::new(); first.len()];
    for (branch, pins) in c.impulse_branches() {
        for pin in pins.into_iter().filter(|&p| p != crate::GROUND) {
            edges[branch.0].push(pin);
            edges[pin.0].push(branch);
        }
    }
    // A launch segment straddling a comparator edge cannot match the
    // preceding slope. Keep the error check on unrelated delay taps.
    for (input, launch) in c.delay_launch_inputs() {
        if first[input.0] != last[input.0] && first[launch.0] != last[launch.0] {
            edges[input.0].push(launch);
        }
    }
    // dQ_i/dV_j also reaches private rate rows, e.g. a Meyer gate.
    for i in 0..cap.dim() {
        for &(j, value) in cap.row(i) {
            if i != j && value != 0. && first[j] != last[j] {
                edges[j].push(Node(i));
            }
        }
    }
    let supplies = c.pinned_supply_branches();
    let mut affected = vec![false; first.len()];
    while let Some(Node(i)) = pending.pop() {
        if !affected[i] {
            affected[i] = true;
            // A prescribed rail can ramp, but the step only sends current
            // back through its supply. Its other loads see no voltage jump.
            if let Some(&(branch, _)) = supplies.get(&i) {
                pending.push(Node(branch));
            } else {
                pending.append(&mut edges[i]);
            }
        }
    }
    affected
}

fn max_lte(scores: impl Iterator<Item = LteScore>) -> f64 {
    scores
        .map(|(_, _, score)| if score.is_nan() { f64::INFINITY } else { score })
        .fold(0., f64::max)
}

// Passing steps visit each row once. Ordinary rejections need the per-kind
// rankings, including contenders from chunks that passed individually.
fn measure_lte<I: Iterator<Item = LteScore>>(
    scratch: &mut LteScratch,
    rows: usize,
    workers: usize,
    stencil: impl Fn(Range<usize>) -> I + Sync,
    extra: impl Iterator<Item = LteScore> + Clone,
    boundary: f64,
    abort_history: bool,
) -> Result<LteMeasurement> {
    measure_stencil::<false, _>(
        scratch,
        rows,
        workers,
        |range| stencil(range).map(|score| (score, [0.; 2])),
        extra,
        boundary,
        abort_history,
    )
}

fn measure_stencil<const DD3: bool, I: Iterator<Item = (LteScore, Differences)>>(
    scratch: &mut LteScratch,
    rows: usize,
    workers: usize,
    stencil: impl Fn(Range<usize>) -> I + Sync,
    extra: impl Iterator<Item = LteScore> + Clone,
    boundary: f64,
    abort_history: bool,
) -> Result<LteMeasurement> {
    // Capacitor slots gather both voltages and have more divisions than
    // local charge rows. Use smaller jobs on wide DD3 stencils so the last
    // worker does not own an entire coarse block of expensive slots.
    let grain = if DD3 && rows >= 4 * CHUNK_ROWS {
        CHUNK_ROWS / 2
    } else {
        CHUNK_ROWS
    };
    let range = |chunk| chunk * grain..rows.min((chunk + 1) * grain);
    // Gear with live TRAL must enumerate *all* failed storage slots to
    // repair their histories. Other reduced charge stencils can retry on
    // the first decisive row, without running the ranking pass.
    // Only the filled history stencil consists entirely of charge scores.
    // Apply its multiplier after reduction, leaving all extra checks and
    // the ringing detector's original headroom intact.
    let mult = scratch.history_mult.take().unwrap_or(1.);
    let cutoff = 4. * boundary * mult;
    let early = abort_history && !scratch.track_tral;
    let scan = |range, out: &mut [Differences], row: &mut usize| {
        let mut winner = 0;
        let peak =
            stencil(range)
                .enumerate()
                .try_fold(0_f64, |peak, (slot, ((kind, i, score), diff))| {
                    let score = if score.is_nan() { f64::INFINITY } else { score };
                    if early && score > cutoff && matches!(kind, LteKind::Charge) {
                        return Break((i, score));
                    }
                    if DD3 {
                        out[slot] = diff;
                        if score > peak {
                            winner = i;
                            return Continue(score);
                        }
                        return Continue(peak);
                    }
                    Continue(peak.max(score))
                });
        *row = winner;
        peak
    };
    let other = max_lte(extra.clone());
    let mut dominant = 0;
    if DD3 {
        scratch.trial_dd3.resize(rows, [0.; 2]);
    }
    let peak = if workers <= 1 || rows <= CHUNK_ROWS {
        scan(0..rows, &mut scratch.trial_dd3, &mut dominant)
    } else {
        let maxima = &mut scratch.maxima;
        maxima.resize(rows.div_ceil(grain), Continue(0.));
        if DD3 {
            scratch.peak_rows.resize(maxima.len(), 0);
            let jobs = maxima
                .iter_mut()
                .zip(&mut scratch.peak_rows)
                .zip(scratch.trial_dd3.chunks_mut(grain));
            crate::linear::parallel_indexed_jobs(jobs, workers, |chunk, ((m, row), out)| {
                *m = scan(range(chunk), out, row);
                Ok(())
            })?;
        } else {
            parallel(maxima, workers, 1, |chunk, m| {
                *m = scan(range(chunk), &mut [], &mut 0);
                Ok(())
            })?;
        }
        // First crossing and first maximum in stencil order, regardless
        // of the order in which workers complete.
        maxima
            .iter()
            .enumerate()
            .try_fold(0_f64, |acc, (chunk, &m)| {
                let score = m?;
                if DD3 && score > acc {
                    dominant = scratch.peak_rows[chunk];
                }
                Continue(acc.max(score))
            })
    };
    let mut groups = [TopFive::default(); 3];
    let error = match peak {
        Continue(score) => {
            if DD3 {
                scratch.history_peak = Some((dominant, score / mult));
            }
            scratch.unscaled_peak = other.max(score);
            other.max(score / mult)
        }
        Break((i, score)) => {
            let score = score / mult;
            groups[LteKind::Charge as usize].insert(i, score);
            for (kind, i, score) in extra {
                groups[kind as usize].insert(i, score);
            }
            return Ok((other.max(score), Some(groups)));
        }
    };
    if error <= boundary {
        return Ok((error, None));
    }
    let track_tral = scratch.track_tral;
    let rank = |chunk, local: &mut LteRanking| {
        local.top = [TopFive::default(); 3];
        local.failed_charge.clear();
        for ((kind, i, score), _) in stencil(range(chunk)) {
            let score = score / mult;
            // Ties can still displace a larger index. NaNs outrank
            // everything and TRAL must see failures outside the top five.
            let top = &mut local.top[kind as usize];
            if score.abs() >= top.entries[4].1 || score.is_nan() {
                top.insert(i, score);
            }
            // The diagnostic top five may omit other failed storage rows.
            if track_tral && matches!(kind, LteKind::Charge) && (score > boundary || score.is_nan())
            {
                local.failed_charge.push(i);
            }
        }
        Ok(())
    };
    let chunks = &mut scratch.rankings;
    chunks.resize_with(rows.div_ceil(grain), LteRanking::default);
    if chunks.len() == 1 {
        rank(0, &mut chunks[0])?;
        groups = chunks[0].top;
    } else if !chunks.is_empty() {
        parallel(chunks, workers, 1, rank)?;
        for chunk in chunks.iter() {
            for (group, local) in groups.iter_mut().zip(chunk.top) {
                group.merge(local);
            }
        }
    }
    for (kind, i, score) in extra {
        groups[kind as usize].insert(i, score);
    }
    Ok((error, Some(groups)))
}

// FNV is a serial byte stream. Overlap one candidate with its independent
// midpoint and LTE work, reserving one lane from their worker budget. No
// simulator state crosses the channel except the immutable endpoint.
struct HashJob {
    layout: Option<Arc<crate::circuit::ModalLayout>>,
    prefix: u64,
    time: f64,
    state: Arc<[f64]>,
    reply: std::sync::mpsc::SyncSender<u64>,
}

impl HashJob {
    fn worker() -> Option<std::sync::mpsc::SyncSender<Self>> {
        let (send, receive) = std::sync::mpsc::sync_channel::<Self>(1);
        std::thread::Builder::new()
            .spawn(move || {
                for job in receive {
                    let digest =
                        hash_endpoint(job.prefix, job.time, &job.state, job.layout.as_deref());
                    let _ = job.reply.send(digest);
                }
            })
            .ok()?;
        Some(send)
    }
}

// Only accepted stages may change the reduced Newton fallback streak.
// Roll it back on every retry, including event cuts, and on terminal errors.
struct TrialFallbacks<'a> {
    circuit: &'a Circuit,
    saved: u8,
    accepted: bool,
}

impl TrialFallbacks<'_> {
    fn accept(mut self) {
        self.accepted = true;
    }
}

impl Drop for TrialFallbacks<'_> {
    fn drop(&mut self) {
        if !self.accepted {
            self.circuit.set_reduced_failures(self.saved);
        }
    }
}

struct Trial {
    probe_rates: Option<Box<[f64]>>,
    hashed: Option<(Arc<[f64]>, std::sync::mpsc::Receiver<u64>)>,
    floating_group: bool,
    smooth_mx: bool,
    source_jump: bool,
    voltage_jump: bool,
    restart_after_decay: bool,
    max_c_igid_squared: f64,
    // The solver vectors return to Newton on either rejection or commit.
    first: Arc<[f64]>,
    stage: Vec<f64>,
    middle: f64,
    last: Vec<f64>,
    method: Method,
    error: f64,
    lte_failure: Option<[TopFive; 3]>,
    algebraic_only: bool,
    metrics: Metrics,
    tral: Option<crate::TralImage>,
    start_storage: Option<Arc<[f64]>>,
    repaired_history: Option<ChargeHistory>,
}
// Carry the exact failed Newton substage through adaptive retries. Analyze
// only the error that actually escapes the step.
struct TrialFailure {
    predicted: bool,
    newton_time: Option<f64>,
    evidence: Option<Box<NewtonEvidence>>,
    cause: crate::api::AmsError,
}

impl From<crate::api::AmsError> for TrialFailure {
    fn from(cause: crate::api::AmsError) -> Self {
        Self {
            predicted: false,
            newton_time: None,
            evidence: None,
            cause,
        }
    }
}

impl TrialFailure {
    fn newton(time: f64, predicted: bool, StageFailure { cause, evidence }: StageFailure) -> Self {
        Self {
            predicted,
            newton_time: Some(time),
            evidence,
            cause,
        }
    }

    // factored_stage also reports assembly, structural and device errors.
    // A shorter interval can change convergence and the numerical pivots
    // of G + kC, or bring a storage trial back into its domain.
    fn retryable_probe(&self) -> bool {
        let (Some(_), crate::api::AmsError::ProtocolViolation(msg)) =
            (self.newton_time, &self.cause)
        else {
            return false;
        };
        if self
            .evidence
            .as_ref()
            .is_some_and(|e| !e.residual.peak().is_finite() || !e.oscillation.peak().is_finite())
        {
            return false;
        }
        matches!(
            msg.as_str(),
            "Newton iteration limit"
                | "ill-conditioned dense matrix"
                | "singular dense matrix pivot"
                | "singular numeric block"
        ) || msg.starts_with("singular sparse pivot")
            || msg.starts_with("singular matrix block")
            || msg.starts_with("singular or inaccurate linear solve")
            || crate::circuit::is_storage_error(&self.cause)
    }

    #[cold]
    fn record(
        &self,
        history: &mut crate::FailureHistory,
        h: f64,
        storage: &mut Option<crate::api::AmsError>,
    ) {
        if crate::circuit::is_storage_error(&self.cause) {
            *storage = Some(self.cause.clone());
        }
        if let Some(t) = self.newton_time {
            let evidence = self.evidence.as_deref().copied().unwrap_or_default();
            history.record(t, h, Failure::Newton(evidence));
        }
    }

    // Keep an alternating law as Newton evidence through predictor,
    // cutback and ringing retries. Only classify a terminal failure.
    fn terminal(self, sim: &Simulator) -> crate::api::AmsError {
        let circuit = &sim.circuit;
        let comparator = sim.stats.failures.comparator();
        let cause = match (self.newton_time, comparator) {
            (Some(t), Some(index)) if sim.config.adaptive && self.retryable_probe() => {
                crate::api::AmsError::ComparatorChatter {
                    time_bits: t.to_bits(),
                    source: circuit.comparator_name(index).to_owned(),
                    details: String::new(),
                }
            }
            _ => self.diagnose(circuit),
        };
        sim.stats.failures.attach(circuit, cause)
    }

    fn diagnose(self, circuit: &Circuit) -> crate::api::AmsError {
        match self.newton_time {
            Some(t) => circuit.diagnose_transient_failure(t, self.cause),
            None => self.cause,
        }
    }
}

use crate::vams::Assignment;

pub(crate) fn apply_assignments(
    circuit: &mut Circuit,
    assignments: &[Assignment],
    x: &[f64],
    time: f64,
    min_step: f64,
    initial: bool,
) -> Result<bool> {
    let mut changed = initial && circuit.restore_initial_slots(assignments, min_step)?;
    for action in assignments {
        changed |= match action {
            Assignment::Event { model, event } => {
                circuit.fire_event(*model, *event, time, x, min_step, initial)?
            }
            Assignment::Drive { id, target, source } => Arc::make_mut(&mut circuit.transitions)
                .get_mut(id.0)
                .ok_or_else(|| error("unknown transition contribution"))?
                .drive(time, target.sample(x)?, min_step, initial, source.as_ref())?,
        };
    }
    Ok(changed)
}

// Ordered so simultaneous edits use one projection with the strongest change.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum DriveChange {
    None,
    Slope,
    Jump,
}

enum JumpKind<'a> {
    HoldCurrent(Option<&'a NoiseCell>),
    CellStart(Option<&'a NoiseCell>),
    Event(Option<&'a NoiseCell>),
}

// A VAMS guard may use the same (part, slot, driver) as an SV receiver.
// Select crossings while the emitting guard is known, after running its actions.
#[derive(Clone, Copy)]
pub(crate) enum CrossingReport {
    All,
    Boundary,
}

impl CrossingReport {
    fn includes(self, guard: &SsE2l) -> bool {
        matches!(self, Self::All) || guard.is_boundary_guard()
    }

    fn batch(self) -> CrossingBatch {
        CrossingBatch {
            report: self,
            crossings: Vec::new(),
        }
    }
}

struct CrossingBatch {
    report: CrossingReport,
    crossings: Vec<Crossing>,
}

impl CrossingBatch {
    fn extend(&mut self, guard: &SsE2l, crossings: impl IntoIterator<Item = Crossing>) {
        if self.report.includes(guard) {
            self.crossings.extend(crossings);
        }
    }
}

// Restore the accepted native image even if rebuilding the charge fails.
fn retry_exact_charge(
    circuit: &Circuit,
    image: &Option<NativeImage>,
    t: f64,
    x: &[f64],
    q: &[f64],
) -> Result<Option<Vec<f64>>> {
    circuit.native_restore(image)?;
    let charge = circuit.exact_tral_charge(t, x, q);
    circuit.native_restore(image)?;
    charge
}

// Resolve changes at one physical time against the original conserved charge.
#[allow(clippy::too_many_arguments)]
fn settle_events(
    circuit: &mut Circuit,
    guards: &mut SnapshotData<Vec<SsE2l>>,
    t: f64,
    seed: &crate::JumpSeed,
    event: &mut EventProjection<'_>,
    config: &Config,
    kind: JumpKind<'_>,
    events: &mut CrossingBatch,
) -> Result<(Accepted, Option<NoiseCell>)> {
    let clock = config.noise_seed().zip(config.noise_fmax);
    if clock.is_some() {
        config.check_noise_horizon(t)?;
        config.check_noise_sources(circuit)?;
    }
    if matches!(kind, JumpKind::Event(..)) {
        config.check_noise_declarations(circuit)?;
    }
    let mut exact_seed = None;
    let mut previous = seed.x_minus.clone();
    let mut project = !matches!(kind, JumpKind::CellStart(_));
    let mut hold_noise = matches!(kind, JumpKind::HoldCurrent(..));
    let mut cell = match kind {
        JumpKind::Event(held) | JumpKind::HoldCurrent(held) => {
            held.filter(|_| clock.is_some()).cloned()
        }
        JumpKind::CellStart(held) => held.cloned(),
    };
    for _ in 0..32 {
        // A zero-time event changes the circuit under the previously held
        // current. Sample the new PSD at that post-event bias.
        let mut x = if project {
            let current = cell.as_ref().map_or(&[][..], |cell| &cell.current);
            // Only our own accepted Q may be an affine approximation.
            // A caller can deliberately supply a different conserved charge.
            let can_retry = event.own_seed && exact_seed.is_none() && circuit.tral.is_some();
            let retry = can_retry.then(|| {
                (
                    circuit.native_snapshot(),
                    circuit.switches.clone(),
                    circuit.floating_jump,
                    event.sources.is_some(),
                )
            });
            let target = exact_seed.as_ref().unwrap_or(seed);
            let result = circuit.settled_jump(t, target, current, event, &config.backend);
            match (result, retry) {
                (Err(e), Some((image, switches, floating_jump, projected)))
                    if !crate::circuit::is_fatal_osdi_error(&e) =>
                {
                    circuit.switches = switches;
                    circuit.floating_jump = floating_jump;
                    if !projected {
                        event.sources = None;
                    }
                    let charge =
                        retry_exact_charge(circuit, &image, t, &seed.x_minus, &seed.q_minus);
                    let Some(q) = charge? else { return Err(e) };
                    let target = exact_seed.insert(crate::JumpSeed {
                        x_minus: seed.x_minus.clone(),
                        q_minus: q.into(),
                    });
                    circuit
                        .settled_jump(t, target, current, event, &config.backend)?
                        .into()
                }
                (result, _) => result?.into(),
            }
        } else {
            seed.x_minus.clone()
        };
        if let Some((rng, fmax)) = clock.filter(|_| !hold_noise) {
            let frozen = NoiseCell::freeze_band(circuit, rng, fmax, config, t, &x, cell.as_ref())?;
            if circuit.has_algebraic_constraints() {
                let jump = circuit.jump_with_current(
                    t,
                    &x,
                    &exact_seed.as_ref().unwrap_or(seed).q_minus,
                    &frozen.current,
                    event.constraints(),
                    &config.backend,
                )?;
                if jump.floating_group {
                    circuit.record_floating_jump(t);
                }
                circuit.project_terminal_history(t, &jump.x, jump.rates.as_deref())?;
                x = jump.x.into();
            }
            cell = Some(frozen);
        }
        let mut assignments = vec![];
        guards.try_update_memory(|g| {
            // The outgoing dense interval can establish a crossing whose
            // root rounds to the left endpoint. Its voltage may still be on
            // the old side. Only a change to the guard input during settling
            // can reverse that decision at the same instant.
            if !g.actions().is_empty() && g.same_sample(&previous, &x) {
                return Ok(());
            }
            if let Some(edge) = g.jump(t, &x) {
                assignments.extend_from_slice(g.actions());
                events.extend(g, [edge]);
            }
            Ok(())
        })?;
        let changed = apply_assignments(circuit, &assignments, &x, t, config.min_step, false)?;
        let switched = cell.is_some() && circuit.update_switches(&x);
        if switched {
            event.after_switch(circuit)?;
        } else if !changed {
            circuit.accept_lines(t, &x, None, false);
            for channel in Arc::make_mut(&mut circuit.channels) {
                channel.accept_jump(&x);
            }
            return Ok((Accepted::sample(circuit, t, x)?, cell));
        }
        previous = x;
        project = true;
        hold_noise = false;
    }
    Err(error("switch or VAMS events did not settle at jump"))
}

impl Simulator {
    pub(crate) fn previous_charge_sample(&self) -> Option<&ChargeSample> {
        self.controller.previous.as_ref()
    }
    pub(crate) fn at_initial_dc(&self) -> bool {
        self.accepted.initial_dc && self.matches_accepted()
    }

    pub(crate) fn adjoint_dc_bias(&self) -> Option<&Arc<[f64]>> {
        if !self.matches_accepted() {
            return None;
        }
        if self.accepted.initial_dc {
            Some(&self.x)
        } else {
            self.accepted.startup_dc.as_ref()
        }
    }

    fn matches_accepted(&self) -> bool {
        self.accepted.time == self.time
            && Arc::ptr_eq(&self.x, &self.accepted.x)
            && self.circuit.same_devices(&self.accepted.circuit)
    }
    fn current_sample(&self) -> Result<std::borrow::Cow<'_, Accepted>> {
        if self.matches_accepted() {
            Ok(std::borrow::Cow::Borrowed(&self.accepted))
        } else {
            Ok(std::borrow::Cow::Owned(Accepted::sample(
                &self.circuit,
                self.time,
                self.x.clone(),
            )?))
        }
    }
    /// Save the accepted trajectory. Large numerical arrays share immutable storage.
    pub fn snapshot(&self) -> Result<Arc<SimSnapshot>> {
        self.circuit
            .check_modal_monitors(&self.guards, &self.current_probes)?;
        let sample = self.current_sample()?;
        Ok(self.snapshot_from(&sample, self.saved_controller()))
    }

    fn snapshot_from(&self, sample: &Accepted, controller: Controller) -> Arc<SimSnapshot> {
        Arc::new(SimSnapshot {
            evolution: self.circuit.evolution.clone(),
            ledger: self.scratch.ledger.clone(),
            source_charge: self.source_charge.clone(),
            run_inputs: self.circuit.run_inputs.clone(),
            floating_jump: self.circuit.floating_jump,
            terminal_history: self.circuit.terminal_history.clone(),
            bypass_bank: self.circuit.snapshot_bypass(),
            dense_promoted: self.circuit.dense_promoted(),
            reduced_fallbacks: self.circuit.reduced_fallbacks(),
            newton: self.newton_history(),
            probe_biases: self.circuit.probe_biases(),
            line_history: self.circuit.line_history.clone(),
            channels: self.circuit.channels.clone(),
            topology: self.circuit.topology.clone(),
            lineage: self.lineage.clone(),
            noise_right_limit: Default::default(),
            initial_dc: sample.initial_dc,
            startup_dc: sample.startup_dc.clone(),
            norton: self.norton.clone(),
            norton_drives: self.circuit.norton_drives.clone(),
            bound_step: sample.bound_step,
            time: self.time,
            x: self.x.clone(),
            trajectory_hash: self.trajectory_hash,
            transitions: self.circuit.transitions.clone(),
            drivers: self.circuit.drivers.clone(),
            switches: self.circuit.switches.clone(),
            native: sample.native.clone(),
            tral: sample.tral.clone(),
            truncation: sample.truncation.clone(),
            guards: self.guards.clone(),
            q: sample.q.clone(),
            qdot: sample.qdot.clone(),
            controller,
            reports: self.reports.clone(),
            probes: self.current_probes.clone(),
            stats: self.stats.clone(),
            conservation: self.conservation_stats,
        })
    }
    /// Resume this simulator at a saved mark with its current integrator configuration.
    pub fn restore(&mut self, s: &SimSnapshot) -> Result<()> {
        if !Arc::ptr_eq(&self.lineage, &s.lineage)
            || !Arc::ptr_eq(&self.circuit.topology, &s.topology)
        {
            return Err(error(
                "snapshot belongs to a different simulator or topology",
            ));
        }
        let newton = self.circuit.prepare_newton_replay(
            s.newton.as_deref(),
            &self.config,
            &s.x,
            s.reduced_fallbacks,
            &s.evolution,
        )?;
        let probes =
            self.circuit
                .replay_probe_biases(s.time, self.config.condense, &s.probe_biases)?;
        let transaction = self.circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.config.check_noise_declarations(&self.circuit)?;
        // A time-zero snapshot can precede the choice of observed rows.
        // Never reuse live-row plans or padded buffers across that choice.
        let changed = match (&self.circuit.evolution, &s.evolution) {
            (Some(a), Some(b)) => !Arc::ptr_eq(a, b),
            (None, None) => false,
            _ => true,
        };
        self.accepted = s.restore_devices(&mut self.circuit, s.native.clone())?;
        if changed {
            self.scratch = TrialScratch {
                ringing_profile: self.scratch.ringing_profile,
                ..Default::default()
            };
        }
        self.circuit.reset_replay_caches();
        self.circuit.set_reduced_fallbacks(s.reduced_fallbacks);
        self.circuit.install_newton_replay(newton);
        if s.bypass_bank.is_some() {
            self.circuit.restore_bypass(s.bypass_bank.as_deref());
        }
        self.circuit
            .install_probe_replay(self.config.condense, probes);
        self.guards = s.guards.clone();
        self.norton.clone_from(&s.norton);
        self.time = s.time;
        self.x = s.x.clone();
        self.reports.clone_from(&s.reports);
        self.current_probes.clone_from(&s.probes);
        self.stats.clone_from(&s.stats);
        self.scratch.ledger.clone_from(&s.ledger);
        self.source_charge.clone_from(&s.source_charge);
        self.controller.clone_from(&s.controller);
        self.scratch.accepted_dd3.clear();
        self.trajectory_hash = s.trajectory_hash;
        self.conservation_stats = s.conservation;
        Ok(())
    }

    pub(crate) fn replay(&self, s: &SimSnapshot) -> Result<Self> {
        self.replay_on(
            s,
            self.circuit.snapshot_replay(
                s.dense_promoted,
                s.reduced_fallbacks,
                // The circuit's own flag is only current during a step.
                self.config.reduced_newton,
                self.config.condense,
            ),
            s.native.clone(),
        )
    }

    /// Serialize an accepted mark on private storage, even if a later
    /// failed attempt changed the live controller, counters or native state.
    pub fn save_analog_snapshot(
        &self,
        mark: &SimSnapshot,
        out: impl std::io::Write,
        context: &[u8],
    ) -> Result<()> {
        if !Arc::ptr_eq(&self.lineage, &mark.lineage) {
            return Err(error("checkpoint belongs to another simulator"));
        }
        self.disk_replay(mark)?
            .save_analog_with_context(out, context)
    }

    /// Independent numerical storage for disk capture and transactional restore.
    pub(crate) fn disk_replay(&self, s: &SimSnapshot) -> Result<Self> {
        self.circuit.check_disk_native()?;
        let circuit = self.circuit.worker_without_probes(&[])?;
        let native = s
            .native
            .as_ref()
            .map(|image| {
                circuit.replay_limiters(s.time, &s.x, s.tral.as_ref(), limiter_values(image), None)
            })
            .transpose()?;
        self.replay_on(s, circuit, native)
    }

    /// Run a speculative path with private Newton scratch. Reuse its storage
    /// across paths, but start every path with the supplied accepted state.
    pub(crate) fn with_isolated_replay<T>(
        &self,
        s: &SimSnapshot,
        scratch: &mut Option<Circuit>,
        run: impl FnOnce(&mut Self) -> Result<T>,
    ) -> Result<T> {
        let circuit = match scratch {
            Some(circuit) => {
                circuit.reset_replay_caches();
                circuit
            }
            None => {
                let circuit = self.circuit.replay_circuit()?;
                circuit.set_osdi_workers(self.config.osdi_workers);
                scratch.insert(circuit)
            }
        };
        let native = if self.matches_accepted() {
            self.accepted.native.clone()
        } else {
            self.circuit.native_snapshot()
        };
        let result = self
            .replay_on(s, circuit.clone(), s.native.clone())
            .and_then(|mut sim| run(&mut sim));
        if native.is_some() {
            let transaction = self.circuit.native_transaction();
            let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
            self.circuit.native_restore(&native)?;
        }
        result
    }

    fn replay_on(
        &self,
        s: &SimSnapshot,
        mut circuit: Circuit,
        native: Option<NativeImage>,
    ) -> Result<Self> {
        let newton = circuit.prepare_newton_replay(
            s.newton.as_deref(),
            &self.config,
            &s.x,
            s.reduced_fallbacks,
            &s.evolution,
        )?;
        let probes = circuit.replay_probe_biases(s.time, self.config.condense, &s.probe_biases)?;
        let transaction = circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.config.check_noise_declarations(&circuit)?;
        let accepted = s.restore_devices(&mut circuit, native)?;
        circuit.set_reduced_fallbacks(s.reduced_fallbacks);
        circuit.restore_bypass(s.bypass_bank.as_deref());
        circuit.install_probe_replay(self.config.condense, probes);
        circuit.install_newton_replay(newton);
        Ok(Self {
            tangent_scope: TangentScope::for_circuit(&circuit),
            source_charge: s.source_charge.clone(),
            scratch: TrialScratch {
                ledger: s.ledger.clone(),
                ..Default::default()
            },
            lineage: self.lineage.clone(),
            uic_warnings: Vec::new(),
            norton: s.norton.clone(),
            accepted,
            circuit,
            config: self.config.clone(),
            event_shooting: self.event_shooting,
            defer_clock_projection: self.defer_clock_projection,
            sampled_clock: self.sampled_clock,
            switch_plates: self.switch_plates.clone(),
            guards: s.guards.clone(),
            time: s.time,
            x: s.x.clone(),
            reports: s.reports.clone(),
            current_probes: s.probes.clone(),
            stats: s.stats.clone(),
            controller: s.controller.clone(),
            trajectory_hash: s.trajectory_hash,
            conservation_stats: s.conservation,
            flight_record: crate::flight::FlightRecord::disabled(),
        })
    }

    /// Use the clamped initial DC solution when `dc` is true and UIC is off.
    /// Otherwise start from the seeded charge and solve the algebraic constraints.
    pub fn new(circuit: Circuit, config: Config, guards: Vec<SsE2l>, dc: bool) -> Result<Self> {
        Self::initialize(circuit, config, guards, dc, true)
    }

    fn initialize(
        mut circuit: Circuit,
        mut config: Config,
        mut guards: Vec<SsE2l>,
        dc: bool,
        prepare_band: bool,
    ) -> Result<Self> {
        crate::determinism_cert::fp_control_word_ok();
        // A fresh run may consume a live simulator's circuit. Share the
        // immutable assembly and plans only. Replaying a checkpoint uses
        // separate entry points that explicitly restore its accepted state.
        circuit.clear_evolution();
        circuit = circuit.start_transient(config.uic)?;
        let typed_start = guards.len();
        guards.extend(circuit.typed_guards().cloned());
        config.check_noise_horizon(0.)?;
        config.check_norton_slope(&circuit)?;
        if config.noise_seed().is_some() && config.noise_fmax.is_none() {
            circuit.reject_bjt_ptf("transient noise")?;
            // Qualify native models before their initial operating point. The
            // legacy Wiener API initializes Rust devices deterministically and
            // reports their noise errors on the first stochastic operation.
            circuit.require_native_white_declarations(false)?;
        } else {
            config.check_noise_declarations(&circuit)?;
        }
        if !(config.min_step > 0.
            && config.max_step >= config.min_step
            && config.initial_step > 0.
            && config.atol > 0.
            && config.chgtol.is_none_or(|v| v.is_finite() && v > 0.)
            && config.trtol.is_none_or(|v| v.is_finite() && v > 0.)
            && config.rtol > 0.)
        {
            return Err(error("invalid step control"));
        }
        if guards.iter().any(|g| {
            [g.min_span, g.tx_x]
                .into_iter()
                .any(|v| !v.is_finite() || v < 0.)
        }) {
            return Err(error("invalid receiver minimum span or X dwell"));
        }
        let dc = dc && !config.uic;
        if !dc {
            circuit.plan_floats(crate::FloatPolicy::StrictConductive, &[])?;
        }
        circuit.check_startup_rows()?;
        circuit.reset_channels(dc, prepare_band)?;
        config.max_step = config.max_step.min(circuit.max_source_step());
        if config.adaptive && config.method == Method::TrBdf2 {
            // The BDF endpoint approximates L di/dt with O((ωh)²) error.
            // TR carries that voltage into the next midpoint. Near a zero,
            // cutting only the new step cannot reduce the inherited error.
            // Bound the incoming phase step as well, retaining all LTE tests.
            let hz = circuit.forced_winding_frequency();
            if hz > 0. {
                let bound = detmath::sqrt(config.rtol) / (std::f64::consts::TAU * hz);
                config.max_step = config.max_step.min(bound.max(config.min_step));
            }
        }
        if config.min_step > config.max_step {
            if let Some(capture) = &circuit.forensics {
                capture.trial(0., 0., config.method, None);
            }
            return Err(error(
                "periodic source requires a step below the configured minimum",
            ));
        }
        circuit.hb_transient_control = config.hb_unsupported_control();
        if circuit.has_delay_history() {
            config.tral = None;
        }
        if config
            .tral
            .is_some_and(|cfg| !cfg.rho_v.is_finite() || cfg.rho_v < 0.)
        {
            return Err(error("invalid TRAL trust radius"));
        }
        if !(1..=4).contains(&config.chord_depth) {
            return Err(error("invalid chord depth"));
        }
        // Latch the transient policy before a checkpoint or even a rejected
        // first trial can observe a different TRAL configuration.
        circuit.configure_tral(config.tral.or_else(|| circuit.osdi_bypass_config()));
        circuit.set_osdi_workers(config.osdi_workers);
        if !circuit.line_history.is_empty() {
            Arc::make_mut(&mut circuit.line_history).fill_with(Default::default);
        }
        circuit.floating_jump = None;
        let mut uic_warnings = Vec::new();
        let (mut x, followed) = if config.uic {
            circuit.uic_state(&mut uic_warnings)?
        } else {
            (circuit.initial(), Vec::new())
        };
        let at_zero = |e: &crate::vams::Trigger| {
            matches!(
                e,
                crate::vams::Trigger::Initial | crate::vams::Trigger::Timer { start: 0., .. }
            )
        };
        if config.uic {
            // Run a charge model's time-zero handlers once, in source order,
            // before sampling Q. Other models still see the projected state.
            let mut initializers = Vec::new();
            circuit.schedule_events(&mut initializers, |charge, e| charge && at_zero(e));
            let mut above = guards[typed_start..]
                .iter_mut()
                .filter(|g| g.is_above() && circuit.charge_guard(g))
                .peekable();
            if !initializers.is_empty() || above.peek().is_some() {
                let bias = circuit.uic_event_bias(&x, !followed.is_empty(), &config.backend);
                // Keep the guard level so the first projection only delivers
                // newly asserted edges, even when it changes the control.
                for g in above {
                    g.initialize(&bias);
                    if g.initial_event().is_some() {
                        initializers.extend_from_slice(g.actions());
                    }
                }
                Circuit::order_events(&mut initializers);
                apply_assignments(
                    &mut circuit,
                    &initializers,
                    &bias,
                    0.,
                    config.min_step,
                    true,
                )?;
            }
            circuit.seed_uic_devices(&mut x);
        }
        let mut initial_charge = Vec::new();
        let sources = if dc {
            Default::default()
        } else {
            let mut sources = circuit.uic_sources()?;
            sources.implicit_start = !config.uic;
            sources
        };
        // The seed can contain unsolved branch currents. Keep the declared
        // hysteresis state until the first DC or charge-constrained solution.
        let mut switches = crate::circuit::SwitchSettlement::new(true);
        let pass_limit = circuit.switch_pass_limit();
        for iter in 0..pass_limit {
            if dc {
                x = circuit.initial_dc(&x, iter == 0, &config.backend)?;
            } else {
                // Keep the first successful charge fixed across switch events.
                let jump = if iter == 0 {
                    let (jump, charge, retried) = circuit.initial_uic_jump(
                        &mut x,
                        !followed.is_empty(),
                        &sources,
                        &config.backend,
                    )?;
                    if retried {
                        uic_warnings.extend(followed.iter().map(|&i| (i, "uic jump failed with terminal bias, retrying from the declared initial state")));
                    }
                    // Keep the exact seed that supplied Q, including device
                    // initialization and any retry from the declared state.
                    if config.uic && circuit.has_meyer_gates() {
                        circuit.meyer_seed = Some(std::mem::take(&mut x).into());
                    }
                    initial_charge = charge;
                    jump
                } else {
                    circuit.uic_jump(&x, &initial_charge, &sources, &config.backend)?
                };
                if jump.floating_group {
                    circuit.record_floating_jump(0.);
                }
                x = jump.x;
            }
            let switched = if dc {
                switches.update(&mut circuit, &x)
            } else {
                circuit.update_switches(&x)
            };
            let mut assignments = vec![];
            for (i, g) in guards.iter_mut().enumerate() {
                let asserted = (iter > 0 || i >= typed_start) && g.initial_event().is_some();
                g.initialize(&x);
                if !asserted && g.initial_event().is_some() {
                    assignments.extend_from_slice(g.actions());
                }
            }
            if iter == 0 {
                circuit.schedule_events(&mut assignments, |charge, e| {
                    at_zero(e) && !(config.uic && charge)
                });
            }
            if !apply_assignments(&mut circuit, &assignments, &x, 0., config.min_step, true)?
                && !switched
            {
                break;
            }
            if iter + 1 == pass_limit {
                return Err(error("switch or VAMS initialization did not settle"));
            }
        }
        if dc {
            circuit.check_initial_voltages(&x)?;
        }
        let next_h = config.initial_step.min(config.max_step);
        // Certify against the converged physical DC solution, before
        // sampling Q or creating the first accepted controller history.
        if dc
            && config.reduced_newton
            && config.noise_seed().is_none()
            && matches!(
                circuit.reduced_preset,
                Some(crate::ReducedPreset::Mx { .. })
            )
            && !matches!(config.backend, Backend::Schur { .. })
        {
            circuit.reduced_newton = true;
            circuit.chord_depth = config.chord_depth;
            circuit.condense = config.condense;
            circuit.prepare_evolution(&x)?;
        }
        let x: Arc<[f64]> = x.into();
        if dc && config.noise_seed().is_none() {
            circuit.remember_diode_dc(&x);
        }
        if !circuit.channels.is_empty() {
            let tolerances = circuit.newton_tolerances();
            for channel in Arc::make_mut(&mut circuit.channels) {
                channel.set_echo_tolerance(tolerances, &config, !circuit.line_history.is_empty());
                channel.initialize(dc, &x);
            }
        }
        if !circuit.line_history.is_empty() {
            circuit.initialize_lines(dc, &x);
        }
        circuit.native_boundary(&x, None)?;
        // The DC history charge and the first step use the same exact law.
        circuit.native_exact_step(dc);
        let accepted = Accepted::sample(&circuit, 0., x.clone());
        circuit.native_exact_step(false);
        let mut accepted = accepted?;
        accepted.initial_dc = dc;
        // Publish the solved bias, but integrate the initial gate impulse
        // from the declared voltage differences on the first Euler step.
        if !dc && circuit.meyer_seed.is_some() {
            circuit.restore_meyer_history(Arc::make_mut(&mut accepted.q), &initial_charge);
        }
        let norton: Vec<_> = circuit
            .norton_ports()
            .iter()
            .map(|p| NortonObservation {
                band: p.levels.partition_point(|&level| level < p.sense(&x)),
                v_pub: crate::api::AmsValue::canonical_f64(p.sense(&x)),
                ..Default::default()
            })
            .collect();
        let flight_record = crate::flight::FlightRecord::new(config.flight_record_path.take())?;
        // An opened card can leave every accepted voltage unchanged. Seed
        // once at launch so continuation extends the saved digest verbatim.
        let trajectory_hash = circuit
            .negative_cap_clamp()
            .map_or(FNV_OFFSET, |clamp| crate::fnv1a(FNV_OFFSET, &clamp.digest));
        Ok(Self {
            tangent_scope: TangentScope::for_circuit(&circuit),
            scratch: TrialScratch::default(),
            source_charge: SourceChargeLedger::new(&circuit, &accepted.q),
            lineage: Arc::new(()),
            uic_warnings,
            controller: Controller {
                noise_cell: None,
                freeze_next_cell: false,
                delta: Arc::from_iter(std::iter::repeat_n(0., x.len())),
                alternating: Arc::from_iter(std::iter::repeat_n(0, x.len())),
                next_h,
                previous_error: 1.,
                ladder_dwell: 0,
                damp: 0,
                charge_history: Default::default(),
                previous: None,
            },
            norton: SnapshotData::from(norton),
            time: 0.,
            x,
            circuit,
            config,
            event_shooting: false,
            defer_clock_projection: false,
            sampled_clock: false,
            switch_plates: Vec::new(),
            guards: guards.into(),
            reports: Default::default(),
            current_probes: Default::default(),
            stats: Stats {
                min_accepted: f64::INFINITY,
                ..Default::default()
            },
            accepted,
            conservation_stats: Default::default(),
            trajectory_hash,
            flight_record,
        })
    }
    /// Accepted scattering energy in joules, using wave deviations from the
    /// initial DC prehistory (zero prehistory for a cold start).
    pub fn passive_channel_energy(&self, id: crate::passive::ChannelId) -> f64 {
        self.circuit.channels[id.0].supplied_energy()
    }
    pub(crate) fn has_latent_tral_anchor(&self) -> bool {
        self.accepted
            .tral
            .as_ref()
            .is_some_and(|image| image.anchors.iter().flatten().any(|a| a.step < image.step))
    }

    pub(crate) fn active_tral_rows(&self) -> Vec<Node> {
        self.accepted
            .tral
            .as_ref()
            .map_or_else(Vec::new, |image| self.circuit.active_tral_rows(image))
    }

    /// Drain reduced phase times and block counts collected during StageTimings measurements.
    pub fn take_reduced_timings(&self) -> crate::profiling::StageTimings {
        self.circuit.take_reduced_timings()
    }

    pub fn ringing_profile(&self) -> RingingProfile {
        self.scratch.ringing_profile
    }

    /// Start a fresh charge diagnostic at the current accepted state.
    /// Disabled by default and on portable or disk restart.
    pub fn enable_charge_ledger(&mut self) {
        self.scratch.ledger = Some(ChargeLedger::new(&self.circuit).into());
    }

    /// Accepted steps since the diagnostic was enabled, in MNA row order.
    pub fn charge_ledger(&self) -> Option<&ChargeLedger> {
        self.scratch.ledger.as_deref()
    }

    pub fn tral_stats(&self) -> crate::TralStats {
        self.circuit.tral_stats()
    }
    /// Per-instance work since initialization or disk restart, in the order
    /// returned by [`Circuit::tral_arena_stats`].
    pub fn tral_arena_stats(&self) -> Vec<crate::TralArenaStats> {
        self.circuit.tral_arena_stats()
    }
    pub fn norton_port_charge(&self, id: crate::NortonPortId) -> f64 {
        self.norton[id.0].charge
    }
    /// Change an external Norton equivalent at the accepted time, conserving stored charge.
    pub fn set_norton_drive(
        &mut self,
        id: crate::NortonPortId,
        g: f64,
        j: f64,
    ) -> Result<Vec<Crossing>> {
        let (g, j) = crate::circuit::canonical_norton_drive(g, j)?;
        let previous = self
            .circuit
            .norton_drives
            .get(id.0)
            .ok_or_else(|| error("unknown Norton port"))?;
        if previous.target == (g, j) {
            return Ok(vec![]);
        }
        let seed = self.jump_seed()?;
        let saved = self.circuit.norton_drives.clone();
        let change = self.apply_norton_target(id, (g, j))?;
        let result = self.settle_drive_change(&seed, change, CrossingReport::All);
        if result.is_err() {
            self.circuit.norton_drives = saved;
        }
        result
    }
    // Report the right-limit projection required by the new stamp.
    // The bridge batches all discontinuities at this time into one projection.
    pub(crate) fn apply_norton_target(
        &mut self,
        id: crate::NortonPortId,
        target: (f64, f64),
    ) -> Result<DriveChange> {
        let old = self.circuit.norton_drives[id.0];
        if old.target == target {
            return Ok(DriveChange::None);
        }
        let duration = self.circuit.norton_ports()[id.0].transition;
        let drive = crate::NortonRamp::new(self.time, duration, old.at(self.time), target)?;
        let accepted_drives = Arc::ptr_eq(
            &self.circuit.norton_drives,
            &self.accepted.circuit.norton_drives,
        );
        Arc::make_mut(&mut self.circuit.norton_drives)[id.0] = drive;
        if duration == 0. {
            return Ok(DriveChange::Jump);
        }
        if self.circuit.needs_slope_projection() {
            return Ok(DriveChange::Slope);
        }

        // With no derivative-dependent unknowns the accepted sample is still valid.
        if accepted_drives {
            self.accepted.circuit.norton_drives = self.circuit.norton_drives.clone();
        }
        self.controller.cut_history(true);
        Ok(DriveChange::None)
    }

    /// Guards whose crossings can drive an SV boundary slot, in registration order.
    pub fn boundary_guards(&self) -> impl Iterator<Item = &SsE2l> {
        self.guards.iter().filter(|g| g.is_boundary_guard())
    }

    /// Initial above publications at the epoch. Subsequent events are returned by step/advance.
    pub fn initial_events(&self) -> impl Iterator<Item = Crossing> + '_ {
        self.guards
            .iter()
            .filter(|_| self.time == 0.)
            .filter_map(SsE2l::initial_event)
    }
    /// An interior handle obtained from another circuit after reduction
    /// has no physical voltage in this simulator. Report it as unavailable.
    pub fn voltage(&self, n: Node) -> f64 {
        if n != crate::GROUND && self.circuit.modal_slot(n.0) {
            return f64::NAN;
        }
        voltage(&self.x, n)
    }
    pub fn jump_seed(&self) -> Result<crate::JumpSeed> {
        let q = if self.accepted.time == self.time && Arc::ptr_eq(&self.x, &self.accepted.x) {
            self.accepted.q.clone()
        } else {
            self.circuit.charges_at(self.time, &self.x)?.into()
        };
        Ok(crate::JumpSeed {
            x_minus: self.x.clone(),
            q_minus: q,
        })
    }
    /// Registered OSDI states at the accepted endpoint, in descriptor order.
    pub fn accepted_osdi_states(&self, instance: usize) -> Option<&[f64]> {
        self.accepted
            .native
            .as_ref()?
            .iter()
            .find(|(i, _)| *i == instance)
            .map(|(_, s)| s.state_values())
    }
    pub fn accepted_charge(&self) -> &[f64] {
        &self.accepted.q
    }
    /// Project a pulse reset rounded just beyond the print stop. PWL
    /// sources still own their incoming levels at the accepted endpoint.
    pub fn project_pulse_reset(&self, step: &DenseStep, reset: f64) -> Result<Vec<f64>> {
        self.circuit
            .before_pwl_jump(step.start..step.end, reset)
            .as_ref()
            .unwrap_or(&self.circuit)
            .jump_with_charge(reset, &self.x, self.accepted_charge(), &self.config.backend)
    }
    pub fn accepted_qdot(&self) -> &[f64] {
        &self.accepted.qdot
    }

    /// Private derivative rows and the scale of the argument being
    /// differenced. Check the accepted stamp y = dz/dt as well as its
    /// sparsity so ordinary storage coordinates keep their own units.
    pub fn accepted_rate_scales(&self) -> impl Iterator<Item = (Node, f64)> + '_ {
        let c = &self.circuit;
        let a = &self.accepted;
        let rows = if c.has_behavioral_sources() {
            a.x.len()
        } else {
            0
        };
        (0..rows).filter_map(move |i| {
            let j = c.auxiliary_rate_input(i)?;
            (a.q[i] == -a.x[j] && a.qdot[i] == -a.x[i])
                .then(|| (Node(i), c.rate_input_scale(j, &a.x)))
        })
    }

    pub fn jump(&mut self) -> Result<Vec<Crossing>> {
        self.jump_from(&self.jump_seed()?)
    }
    pub fn jump_from(&mut self, seed: &crate::JumpSeed) -> Result<Vec<Crossing>> {
        self.settle_drive_change(seed, DriveChange::Jump, CrossingReport::All)
    }

    pub(crate) fn settle_drive_change(
        &mut self,
        seed: &crate::JumpSeed,
        change: DriveChange,
        report: CrossingReport,
    ) -> Result<Vec<Crossing>> {
        let held = self.controller.noise_cell.as_ref();
        let own_seed =
            Arc::ptr_eq(&seed.q_minus, &self.accepted.q) && Arc::ptr_eq(&seed.x_minus, &self.x);
        // A reassembled parameter point can change a source voltage or a
        // charge law on a fixed rail. Conserve free plates and floating
        // totals as for a voltage step. Explicit charge targets stay strict.
        let sources = (change == DriveChange::Jump
            && own_seed
            && !Arc::ptr_eq(&self.circuit.topology, &self.accepted.circuit.topology))
        .then(|| self.circuit.voltage_jump_sources())
        .transpose()?;
        let mut event = EventProjection {
            own_seed,
            sources,
            knees: &[],
        };
        // A contact edit keeps the topology identity but precedes the
        // first solve, so switch settlement cannot observe that edge.
        let accepted_switches = &self.accepted.circuit.switches;
        if change == DriveChange::Jump
            && !Arc::ptr_eq(&self.circuit.switches, accepted_switches)
            && self
                .circuit
                .switches
                .iter()
                .zip(accepted_switches.iter())
                .any(|(a, b)| a.on != b.on)
        {
            event.after_switch(&self.circuit)?;
        }
        let kind = match change {
            DriveChange::None => return Ok(vec![]),
            DriveChange::Slope => JumpKind::HoldCurrent(held),
            DriveChange::Jump => JumpKind::Event(held),
        };
        let transaction = self.circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.circuit.native_restore(&self.accepted.native)?;
        let mut circuit = self.circuit.clone();
        let mut events = report.batch();
        let mut guards = self.guards.clone();
        let candidate = settle_events(
            &mut circuit,
            &mut guards,
            self.time,
            seed,
            &mut event,
            &self.config,
            kind,
            &mut events,
        );
        let (mut accepted, cell) = match candidate {
            Ok(v) => v,
            Err(e) => {
                self.circuit.native_restore(&self.accepted.native)?;
                return Err(e);
            }
        };
        // Projecting a forced inductor current at t=0+ changes algebraic
        // voltages but preserves the DC origin of the stored state. Only
        // carry that origin across a projection of our own accepted seed.
        if change == DriveChange::Jump
            && self.at_initial_dc()
            && self.circuit.has_inductors()
            && own_seed
            && self.config.noise_seed().is_none()
            && self.guards.iter().all(|g| g.actions().is_empty())
            && self
                .circuit
                .switches
                .iter()
                .zip(circuit.switches.iter())
                .all(|(a, b)| a.on == b.on)
        {
            // Keep the exact 0- solution. Re-solving DC from a cold start
            // can select a different operating point in a multistable circuit.
            accepted.startup_dc = Some(self.x.clone());
        }
        if change == DriveChange::Jump && event.sources.is_some() {
            self.source_charge.commit_impulse(
                &circuit,
                &mut self.scratch.source,
                &seed.q_minus,
                &accepted.q,
            );
        }
        self.guards = guards;
        self.circuit = circuit;
        self.x = accepted.x.clone();
        self.accepted = accepted;
        if change == DriveChange::Slope {
            self.controller.cut_history(true);
        } else {
            self.controller.reset(&self.config);
        }
        self.controller.noise_cell = cell;
        self.observe_trajectory();
        Ok(events.crossings)
    }

    /// Digest of all accepted steps and jumps, including the checkpoint prefix.
    pub fn trajectory_digest(&self) -> Option<u64> {
        (self.trajectory_hash != INCOMPLETE_TRAJECTORY).then_some(self.trajectory_hash)
    }

    fn observe_trajectory(&mut self) {
        if !self.config.observe_trajectory_hash {
            self.trajectory_hash = INCOMPLETE_TRAJECTORY;
        } else if let Some(hash) = self.trajectory_digest() {
            let _timer = Other::TrajectoryHash.enter();
            self.trajectory_hash =
                hash_endpoint(hash, self.time, &self.x, self.circuit.evolution.as_deref());
        }
    }

    fn releasing_ic(&self) -> bool {
        self.at_initial_dc()
            && self
                .circuit
                .dc_clamps()
                .iter()
                .any(|n| !self.circuit.source_branch(n.0))
            && self.circuit.has_algebraic_constraints()
    }

    /// Release the initial DC clamps after publishing the time-zero bias.
    /// Meyer rows store voltage differences. Their first finite Euler
    /// interval releases the clamps without imposing those differences
    /// as conserved charges in a zero-time projection.
    pub fn release_initial_clamps(&mut self) -> Result<()> {
        if self.meyer_start_seed().is_none() {
            self.jump()?;
        }
        Ok(())
    }

    // UIC uses the declared seed. A DC hold uses the solved clamped bias.
    fn meyer_start_seed(&self) -> Option<&[f64]> {
        if self.time != 0. {
            return None;
        }
        self.circuit
            .meyer_seed
            .as_deref()
            .or_else(|| (self.releasing_ic() && self.circuit.has_meyer_gates()).then_some(&self.x))
    }

    // A dense crossing can round to either endpoint. During the charge
    // projection the control may also move by a few ulps, particularly
    // when subtracting two biased rails. Hold only the landed contacts
    // against this roundoff. Feedback beyond it still changes the word.
    fn land_switches(circuit: &mut Circuit, switches: &[usize], x: &[f64], snapped: bool) {
        for &i in switches {
            let sw = circuit.runtime_switch_mut(i);
            sw.on = !sw.on;
            let (p, n) = sw.discrete_control().unwrap();
            let (a, b) = (voltage(x, p), voltage(x, n));
            // A zero threshold can compare the residual of two volt-scale rails.
            let roundoff = 8. * f64::EPSILON * a.abs().max(b.abs()).max(sw.threshold.abs()).max(1.);
            let gap = if snapped {
                (a - b - sw.threshold).abs()
            } else {
                0.
            };
            sw.hysteresis = sw.hysteresis.max(gap + roundoff);
        }
    }

    fn restore_hysteresis(&self, accepted: &mut Accepted, switches: &[usize]) {
        for &i in switches {
            accepted.circuit.runtime_switch_mut(i).hysteresis = self.circuit.switches[i].hysteresis;
        }
    }

    // Called with the native transaction lock held.
    fn commit_left(
        &mut self,
        dense: Option<&DenseStep>,
        switches: &[usize],
        events: &mut CrossingBatch,
        source: &mut charge_ledger::SourceScratch,
    ) -> Result<()> {
        let mut guards = self.guards.clone();
        let mut assignments = vec![];
        if let Some(dense) = dense {
            guards.try_update_memory(|g| {
                let e = g.observe_range(dense, dense.start, dense.start, false)?;
                if !e.is_empty() {
                    assignments.extend_from_slice(g.actions());
                }
                events.extend(g, e);
                Ok(())
            })?;
        }
        if !assignments.is_empty() || !switches.is_empty() || self.releasing_ic() {
            self.circuit.native_restore(&self.accepted.native)?;
            let seed = self.jump_seed()?;
            let mut circuit = self.circuit.clone();
            Self::land_switches(&mut circuit, switches, &self.x, true);
            apply_assignments(
                &mut circuit,
                &assignments,
                &self.x,
                self.time,
                self.config.min_step,
                false,
            )?;
            let mut event = EventProjection::internal();
            if !switches.is_empty() {
                event.after_switch(&circuit)?;
            }
            let (mut accepted, cell) = settle_events(
                &mut circuit,
                &mut guards,
                self.time,
                &seed,
                &mut event,
                &self.config,
                JumpKind::Event(self.controller.noise_cell.as_ref()),
                events,
            )?;
            self.restore_hysteresis(&mut accepted, switches);
            if event.sources.is_some() {
                self.source_charge.commit_impulse(
                    &self.circuit,
                    source,
                    &seed.q_minus,
                    &accepted.q,
                );
            }
            self.circuit = accepted.circuit.clone();
            self.x = accepted.x.clone();
            self.accepted = accepted;
            self.controller.reset(&self.config);
            self.controller.noise_cell = cell;
        }
        self.guards = guards;
        Ok(())
    }
    // Only a conditional continuation inherits the held draw and OU history.
    // Ordinary changes to Config still invalidate the controller.
    pub(crate) fn set_continuation_seed(&mut self, seed: Option<u64>) {
        if let (Some(cell), Some(next)) = (&mut self.controller.noise_cell, seed) {
            if Some(cell.seed) == self.config.noise_seed() {
                cell.seed = next;
            }
        }
        self.config.white_noise_seed = seed;
    }
    fn ladder_tr_bdf2(&self) -> bool {
        self.config.step_ladder && self.config.method == Method::TrBdf2
    }
    fn cross_step_chords(&self, method: Method) -> bool {
        self.config.chord_depth > 1
            && self.tangent_scope == TangentScope::Trajectory
            && (matches!(method, Method::SpiceTrap | Method::Gear2) || self.ladder_tr_bdf2())
    }
    fn newton_history(&self) -> Option<Arc<[u8]>> {
        let depth = if self.cross_step_chords(self.config.method) {
            self.config.chord_depth
        } else {
            1
        };
        self.circuit
            .newton_history(self.config.reduced_newton, depth)
    }

    fn saved_controller(&self) -> Controller {
        let mut controller = self.controller.clone();
        if self.stale_multistep_history() {
            controller.reset(&self.config);
        }
        controller
    }
    fn stale_multistep_history(&self) -> bool {
        let clock_active = self.config.noise_clock_enabled();
        self.controller.noise_cell.as_ref().is_some_and(|cell| {
            Some(cell.seed) != self.config.noise_seed()
                || Some(cell.fmax) != self.config.noise_fmax
                || cell.fmin() != self.config.noise_fmin
                || cell.scale != self.config.noise_scale
        }) || ((matches!(self.config.method, Method::SpiceTrap | Method::Gear2)
            || self.bdf_predictor()
            || clock_active)
            && !self.matches_accepted())
    }
    fn storage_tolerance(&self, row: usize, magnitude: f64) -> f64 {
        let c = &self.circuit;
        c.absolute_charge_tolerance(row)
            + c.relative_storage_tolerance(row, magnitude, self.config.rtol)
    }
    // The absolute allowance is in the units of the stored quantity,
    // tau*x for a Laplace companion or x for an OpenVAF integrator.
    // It already accounts for output gain. Convert it to a rate just once.
    fn state_rate_tolerance(&self, absolute: f64, h: f64, charge: f64, rate: f64) -> f64 {
        absolute / h + self.config.rtol * (charge / h).max(rate)
    }
    fn control_feedback(&self, method: Method) -> bool {
        self.config.method == method
            // Gear's extra analog curvature check must not change the
            // replay mesh of a digitally driven bridge.
            && (method == Method::SpiceTrap || (method == Method::Gear2 && self.adaptive_analog()))
            && self.config.noise_seed().is_none()
            && self.circuit.needs_feedback_control()
    }

    // Nonlinear and switching controls can make the mesh asymmetric even
    // on a separate linear island integrating a zero-mean ripple current.
    fn current_driven_bias(&self) -> bool {
        self.adaptive_analog()
            && (self.circuit.traits().nonlinear() || !self.circuit.switches.is_empty())
            && self.circuit.has_current_tone()
    }

    fn limit_dc_bias(&self) -> bool {
        let linear_trap = self.config.method == Method::SpiceTrap
            && self.adaptive_analog()
            && self.circuit.switches.is_empty();
        ((self.config.method == Method::Gear2 || linear_trap) && !self.circuit.traits().nonlinear())
            || self.control_feedback(Method::SpiceTrap)
            || (matches!(self.config.method, Method::Gear2 | Method::SpiceTrap)
                && self.current_driven_bias())
    }

    // In a linear network the AC response is independent of the DC bias.
    // Scaling local error by that bias can accumulate an asymmetric
    // integration error over many cycles on a variable mesh.
    // The same issue arises during regeneration around a biased equilibrium.
    // Bound the allowance by the rate tolerance plus one resolvable voltage
    // increment, retaining any explicit charge allowance on the row.
    fn limit_bias_tolerance(
        &self,
        i: usize,
        h: f64,
        cap: Option<f64>,
        current_tol: f64,
        tol: f64,
    ) -> f64 {
        if let Some(cap) = cap {
            let resolution =
                cap.abs() * self.config.atol + self.circuit.absolute_charge_tolerance(i);
            return tol.min(current_tol + resolution / h);
        }
        tol
    }
    // Estimate the first Euler charge defect from the initial KCL current.
    // With the other voltages held fixed, |Q''| = |Q'| / RC. Compare
    // h² |Q''| / 2 with the larger of the charge and h * current budgets.
    // This only shortens the proposal. The trial still checks the full DAE.
    fn initial_euler_step(&self, proposal: f64) -> f64 {
        let mut h = proposal;
        let c = &self.circuit;
        let cfg = &self.config;
        let budget = cfg.errpreset.budget() * cfg.trtol.unwrap_or(1.);
        let limit_bias = self.limit_dc_bias();
        for i in 0..c.physical_unknowns() {
            let rate = self.accepted.qdot[i].abs();
            let flow_atol = c.flow_atol(i);
            if rate <= flow_atol {
                continue;
            }
            let Some((cap, tau)) = c.startup_rc(i) else {
                continue;
            };
            let mut charge_tol = c.absolute_charge_tolerance(i) + cap * c.state_atol(i, cfg.atol);
            if !limit_bias {
                charge_tol += cfg.rtol * self.accepted.q[i].abs();
            }
            let factor = 2. * budget * tau;
            let by_charge = detmath::sqrt(factor * (charge_tol / rate));
            let by_current = factor * (cfg.rtol + flow_atol / rate);
            h = h.min(0.9 * by_charge.max(by_current));
        }
        if cfg.uic && h < proposal {
            h = h.max(self.charge_rounding_step()).min(proposal);
        }
        h.max(cfg.min_step)
    }

    // The current into a coupled plate sums terms C v / h that can cancel.
    // Newton allows for the roundoff of the net charge in each row, but not
    // for the terms lost in it. Below 64 eps |C v| / ABSTOL that noise alone
    // can exceed the flow tolerance, whatever the iterate. An Euler step
    // far beyond a fast RC leaves a history rate of dQ / h. The relative LTE
    // test then cuts the next step to about RELTOL * h, which must still be
    // above the same limit.
    fn charge_rounding_step(&self) -> f64 {
        let c = &self.circuit;
        let voltage = |n: Node| self.x.get(n.0).map_or(0., |v| v.abs());
        let mut terms = vec![0.; c.physical_unknowns()];
        for &(p, n, cap) in c.history_capacitors() {
            let magnitude = cap.abs() * (voltage(p) + voltage(n));
            for pin in [p, n] {
                if let Some(sum) = terms.get_mut(pin.0) {
                    *sum += magnitude;
                }
            }
        }
        let resolvable = terms
            .iter()
            .zip(self.accepted.q.iter())
            .enumerate()
            .map(|(i, (terms, q))| {
                let cancelled = (terms - q.abs()).max(0.);
                64. * f64::EPSILON * cancelled / c.flow_atol(i)
            })
            .fold(0., f64::max);
        resolvable / self.config.rtol
    }

    #[cfg(test)]
    fn history_scorer(
        &self,
        method: Method,
        restart: bool,
        intervals: [f64; 3],
    ) -> impl Fn(usize, [f64; 4], &HistoryTolerance) -> LteScore {
        let score = self.dd3_scorer(method, restart, intervals);
        let lag = dd3_lag(restart, intervals[1], intervals[2]);
        move |i, [last, start, prev, old], tol| {
            score(i, [last, start], tol, lag(start, prev, old), 0.).0
        }
    }

    fn history_rates(&self, h: f64) -> HistoryRates {
        let rtol = self.config.rtol;
        HistoryRates {
            h,
            rtol,
            switching: self.adaptive_switching(),
            limit_bias: self.limit_dc_bias(),
            floor: self.config.chgtol.map(|q| rtol * q / h),
        }
    }

    fn dd3_scorer(
        &self,
        method: Method,
        restart: bool,
        [h, h1, h2]: [f64; 3],
    ) -> impl Fn(usize, [f64; 2], &HistoryTolerance, Differences, f64) -> (LteScore, Differences)
    {
        let rates = self.history_rates(h);
        let inv_h = interval_inverse(h);
        let inv_h01 = interval_inverse(h + h1);
        let inv_h012 = interval_inverse(h + h1 + h2);
        let spice = method == Method::SpiceTrap;
        let clocked = spice && self.config.noise_scale != 0. && self.config.noise_clock_enabled();
        let spice_gear = !restart && method == Method::Gear2 && self.mx_spice_gear();
        let trtol = self
            .config
            .trtol
            .unwrap_or(if spice || spice_gear { 7. } else { 1. });
        let scale = if restart {
            0.5 * h
        } else if spice_gear {
            h * (h + h1) / 9.
        } else if method == Method::Gear2 {
            // Endpoint derivative of the cubic interpolation remainder.
            h * (h + h1)
        } else {
            let factor = if spice {
                self.config.errpreset.trap_dd3_factor()
            } else {
                0.5
            };
            factor * h * h
        };
        // DD3 already divides Q''' by six. Keep the full trapezoidal
        // defect h² Q'''/12 for ddt, whose private argument can be the
        // only storage stencil for the entire circuit. Current-driven
        // capacitors need it to balance charge across both half-cycles.
        let full_trap = spice && !restart;
        let driven = full_trap && self.current_driven_bias();
        #[inline(always)]
        move |i, [last, start], tolerance: &HistoryTolerance, [d1, dd1], roundoff| {
            let d0 = inv_h(last - start);
            let dd0 = inv_h01(d0 - d1);
            let scale = match tolerance {
                HistoryTolerance::Derivative { .. } if full_trap => 0.5 * h * h,
                HistoryTolerance::Capacitor { .. } if driven => 0.5 * h * h,
                _ => scale,
            };
            let defect = if restart {
                scale * dd0.abs()
            } else {
                scale * inv_h012(dd0 - dd1).abs()
            };
            // Inside a held noise cell the DC charge is not a measure of
            // the signal. Retain its roundoff floor when differencing Q.
            let charge = last.abs().max(start.abs());
            let rate = d0.abs().max(d1.abs());
            let tol = if clocked {
                tolerance
                    .rate(rates, 0., rate)
                    .max(64. * f64::EPSILON * charge / h)
            } else {
                tolerance.rate(rates, charge, rate)
            };
            let tol = if roundoff > 0. {
                tol.max(roundoff / h)
            } else {
                tol
            };
            ((LteKind::Charge, i, defect / (trtol * tol)), [d0, dd0])
        }
    }

    // Uncached reference for bitwise tests of the history stencil.
    #[cfg(test)]
    fn history_rate_tolerance(
        &self,
        row: usize,
        cap: Option<f64>,
        h: f64,
        charge: f64,
        rate: f64,
    ) -> f64 {
        let c = &self.circuit;
        let rtol = self.config.rtol;
        if let Some(absolute) = c.integrator_atol(row, self.config.atol) {
            return self.state_rate_tolerance(absolute, h, charge, rate);
        }
        let (stored_tol, flow_atol) = if let Some(cap) = cap {
            let resolution = cap.abs() * self.config.atol;
            let stored = if self.adaptive_switching() {
                // Use C * VNTOL as an absolute floor so a discharged
                // branch cannot dominate an edge on another node.
                // Preserve larger native and explicit charge allowances.
                self.storage_tolerance(row, charge)
                    .max(c.absolute_charge_tolerance(row) + resolution)
            } else {
                let reference = resolution.min(crate::circuit::SPICE_STORAGE_REFERENCE);
                self.storage_tolerance(row, charge.max(reference))
            };
            (stored, c.flow_atol(row).min(resolution / h))
        } else {
            (self.storage_tolerance(row, charge), c.flow_atol(row))
        };
        let current_tol = flow_atol + rtol * rate;
        let tol = current_tol.max(stored_tol / h);
        let reference = if self.limit_dc_bias() && cap.is_some() {
            self.limit_bias_tolerance(row, h, cap, current_tol, tol)
                .max(64. * f64::EPSILON * charge / h)
                .min(tol)
        } else {
            tol
        };
        let reference = match self.config.chgtol {
            Some(q) if HistoryTolerance::electrical(c, row) => reference.max(rtol * q / h),
            _ => reference,
        };
        let cached = HistoryTolerance::new(c, row, cap, &self.config).rate(
            self.history_rates(h),
            charge,
            rate,
        );
        assert_eq!(cached.to_bits(), reference.to_bits());
        reference
    }

    // A dissipative BDF2 step need not preserve positivity. In an
    // unforced discharge its history RHS can already point past zero.
    // In that case a resolved reversal of the decaying mode calls for
    // an Euler restart, without any trapezoidal refinement solves.
    fn gear_decay_overshoot(
        &self,
        h: f64,
        x: &[f64],
        endpoint: &crate::circuit::EndpointSample,
    ) -> bool {
        let c = &self.circuit;
        if !self.adaptive_analog()
            || self.config.min_step == self.config.max_step
            || !c.autonomous_after(self.time)
        {
            return false;
        }
        let Some(old) = &self.controller.previous else {
            return false;
        };
        let (k, back) = gear_coefficients(h, self.time - old.time);
        (0..c.physical_unknowns()).any(|i| {
            let q = self.accepted.q[i];
            !c.modal_slot(i)
                && opposed(self.x[i], x[i])
                && c.differential(i)
                && opposed(q, k * q + back * (q - old.q[i]))
                && opposed(q, endpoint.charge[i])
                && opposed(q, self.accepted.qdot[i])
                && opposed(self.accepted.qdot[i], -endpoint.flow[i])
                && (!c.device_storage(i) || self.accepted.qdot[i].abs() > c.flow_atol(i))
        })
    }

    // When diffusion charge flattens in reverse bias, a multistep
    // history can drive the voltage past equilibrium without crossing
    // ground. The new current then opposes the voltage displacement.
    fn diffusion_overshoot(&self, i: usize, x: &[f64], rate: f64) -> bool {
        let c = &self.circuit;
        let start = self.accepted.qdot[i];
        c.diffusion_row(i)
            && opposed(start, rate)
            && start.abs().min(rate.abs()) > c.flow_atol(i)
            && c.diffusion_plates(i).iter().any(|&other| {
                // Both the displacement and its relative tolerance belong
                // to the intrinsic junction, even on a floating supply.
                let v = x[i] - voltage(x, other);
                let delta = v - (self.x[i] - voltage(&self.x, other));
                opposed(delta, rate)
                    && delta.abs()
                        > 16.
                            * (c.storage_state_atol(i, self.config.atol)
                                + self.config.rtol * v.abs())
            })
    }

    fn ringing(
        &self,
        end: f64,
        method: Method,
        x: &[f64],
        err: f64,
        direct: bool,
        scratch: &mut TrialScratch,
    ) -> std::result::Result<Ringing, TrialFailure> {
        let Some(old) = &self.controller.previous else {
            return Ok(Ringing::Quiet);
        };
        let ringing_scope = Integrate::Ringing.enter();
        let c = &self.circuit;
        let mx = self.reduced_step_control() && self.config.errpreset == ErrPreset::Liberal;
        // Inspect the trial buffers directly. A ringing retry needs none
        // of the immutable endpoint arrays. Negate flow just as on commit.
        let h = end - self.time;
        let q = &scratch.endpoint.charge;
        let rate = |i: usize| -scratch.endpoint.flow[i];
        // A structurally reactive OSDI row can have constant charge at the
        // current model parameters. Rates inferred from KCL then fluctuate
        // around zero within the residual tolerance.
        let charge_roundoff = |i: usize| {
            let net = 64. * f64::EPSILON * q[i].abs().max(self.accepted.q[i].abs());
            net.max(c.linear_charge_roundoff(i, &self.x, x))
        };
        let rate_reverses = |i: usize, a: f64, b: f64| {
            opposed(a, b)
                && ((q[i] - self.accepted.q[i]).abs() > charge_roundoff(i)
                    || a.abs().min(b.abs()) > c.flow_atol(i))
        };
        // A coarse Trap chord can miss a tank extremum even when both
        // endpoints conserve energy. Integrate the linear rate to its zero:
        // the smaller triangular area is the peak missed by both endpoints.
        let refine_winding = mx && method == Method::SpiceTrap && h >= 2. * self.step_floor();
        if refine_winding
            && c.any_lc_row(|i| {
                let (a, b) = (self.accepted.qdot[i], rate(i));
                if !opposed(a, b) {
                    return false;
                }
                let small = a.abs().min(b.abs());
                let missed = 0.5 * h * small * (small / (a - b).abs());
                let magnitude = self.accepted.q[i].abs().max(q[i].abs());
                missed
                    > charge_roundoff(i)
                        + self.config.trtol.unwrap_or(7.) * self.storage_tolerance(i, magnitude)
            })
        {
            return Ok(Ringing::Refine);
        }
        // A continuous knee in z can excite Trap's undamped mode in
        // y = ddt(z). Both z and y may stay positive. Require successive
        // turns of the private rate, with adjacent secants much steadier
        // than the rates, before retrying on the Gear stencil.
        if self.adaptive_analog() && method == Method::SpiceTrap {
            if let [older, _] = &self.controller.charge_history[..] {
                let prev_h = self.time - old.time;
                for (i, j) in c.derivative_rows() {
                    let prior = self.x[i] - old.x[i];
                    let delta = x[i] - self.x[i];
                    if !opposed(prior, delta) || !opposed(prior, old.x[i] - older.x[i]) {
                        continue;
                    }
                    let scale = c
                        .rate_input_scale(j, x)
                        .max(c.rate_input_scale(j, &self.x))
                        .max(c.rate_input_scale(j, &old.x));
                    let tol = c.flow_atol(i)
                        + self.config.rtol * x[i].abs().max(self.x[i].abs())
                        + 64. * f64::EPSILON * scale / h.min(prev_h);
                    let slope = (x[j] - self.x[j]) / h;
                    let previous = (self.x[j] - old.x[j]) / prev_h;
                    if prior.abs().min(delta.abs()) > tol + 2. * (slope - previous).abs() {
                        return Ok(Ringing::Retry);
                    }
                }
            }
        }
        // A clamp can have stationary charge but a nonzero alternating
        // trapezoidal rate. The voltage reversal screen cannot see it.
        // Device charge may still move slightly as the other plates settle.
        // Require two quiet secants to avoid damping a physical turning point.
        let device_charge = c.traits().nl_charge && self.control_device_current();
        if self.adaptive_analog()
            && method == Method::SpiceTrap
            && (c.has_behavioral_sources() || device_charge || c.has_controlled_sources())
            && (0..c.physical_unknowns()).any(|i| {
                let (a, b) = (self.accepted.qdot[i], rate(i));
                if x[i] != self.x[i] || !opposed(a, b) || !c.differential(i) {
                    return false;
                }
                let floor = charge_roundoff(i);
                let amplitude = a.abs().min(b.abs());
                if amplitude <= c.flow_atol(i).max(floor / h) {
                    return false;
                }
                let change = (q[i] - self.accepted.q[i]).abs();
                if c.has_behavioral_sources() && change <= floor {
                    return true;
                }
                // An ideal E source can stop at an unscheduled clamp.
                // Require both secants to be flat to roundoff before
                // discarding the alternating current on a linear plate.
                if change <= floor
                    && (self.accepted.q[i] - old.q[i]).abs() <= floor
                    && c.controlled_charge_clamp(i)
                {
                    return true;
                }
                let tol = c.flow_atol(i) + self.config.rtol * amplitude;
                device_charge
                    && change <= floor + h * tol
                    && (self.accepted.q[i] - old.q[i]).abs() <= floor + (self.time - old.time) * tol
                    && c.is_builtin_charge_clamp(i)
            })
        {
            return Ok(Ringing::Retry);
        }
        // A stiff diffusion pole can add a sawtooth to an otherwise
        // monotone ramp. Both rates may have the same sign. Test their
        // increments, and the measured currents of incident constraints.
        let check_diffusion =
            self.config.adaptive && method == Method::SpiceTrap && c.has_diffusion();
        let diffusion_turn = |i: usize| {
            if !check_diffusion {
                return None;
            }
            let (prior, start, last) = if c.diffusion_row(i) {
                (self.controller.delta[i], self.accepted.qdot[i], rate(i))
            } else if c.diffusion_branch(i) {
                (self.x[i] - old.x[i], self.x[i], x[i])
            } else {
                return None;
            };
            let delta = last - start;
            let tol = c.current_tolerance() + self.config.rtol * start.abs().max(last.abs());
            (opposed(prior, delta) && prior.abs().min(delta.abs()) > tol).then_some(tol)
        };
        let check_coupling =
            self.config.adaptive && self.config.errpreset != ErrPreset::Conservative;
        let history = &self.controller.charge_history[..];
        // For adaptive RC steps a sub-budget voltage ripple alone does
        // not justify two more Newton solves. Keep the magnetic energy,
        // switch and diode-clamp checks independent of this voltage screen.
        let rc = self.adaptive_analog()
            && self.config.errpreset != ErrPreset::Liberal
            && !matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }))
            && !c.has_diodes()
            && !c.has_inductors()
            && c.switches.is_empty();
        let rc_budget = (method == Method::SpiceTrap && rc)
            .then(|| self.config.trtol.unwrap_or(7.) * self.config.errpreset.budget());
        // A grounded linear capacitor has a single voltage scale for
        // both Q and current. This conversion is invalid for a moving
        // second plate, a nonlinear charge law or a truncated stencil.
        let cx = self.adaptive_analog()
            && !self.config.reduced_step_control
            && c.reduced_preset.is_none()
            && self.config.errpreset == ErrPreset::Moderate
            && self.config.min_step < self.config.max_step;
        // An OSDI winding stores flux on a current row without an L card.
        // Keep the strict refinement check even on its grounded capacitors.
        let cx_rc = cx && rc && !c.has_native_flow_storage();
        let full_rc = cx_rc && history.len() == 2 && !c.is_corner(end);
        let scalar_cap = |i| {
            if full_rc && !c.diffusion_row(i) && HistoryTolerance::electrical(c, i) {
                c.startup_rc(i).map(|(cap, _)| cap)
            } else {
                None
            }
        };
        // Match the explicit history floor on passive electrical rows.
        // On a device or a moving second plate, a small net charge can
        // hide opposing branch currents, so retain the voltage check.
        let charge_budget = self.config.chgtol.map(|q| self.config.rtol * q);
        // A winding's voltage can alternate while the much larger common
        // flux stays monotone. Keep the scalar rate-reversal probe for K
        // cards. Only capacitive feedthrough needs the extra plate test.
        let moving_plate =
            |i| c.coupled_charge(i, &self.x, x) && !(c.source_branch(i) && c.has_mutual_flux(i));
        let suspect = |i: usize| {
            // Modal amplitudes are signed deviations from DC, so their
            // zero crossings are not physical voltage overshoots. DD3
            // monitors modal charge and both plates of each port pair.
            if c.modal_slot(i) {
                return false;
            }
            let delta = x[i] - self.x[i];
            if mx {
                // Check recovery before the ground-referenced motion screen.
                if self.diffusion_overshoot(i, x, rate(i)) {
                    return true;
                }
                let vntol = c.storage_state_atol(i, self.config.atol);
                if delta.abs() <= 16. * (vntol + self.config.rtol * x[i].abs()) {
                    return false;
                }
            }
            // A driven crossing with same-direction charge rates can
            // reverse the previous voltage increment without overshoot.
            // Screen per row so a simultaneous discharge still wins.
            if direct
                && opposed(self.x[i], x[i])
                && !c.source_branch(i)
                && !opposed(self.accepted.qdot[i], rate(i))
            {
                return false;
            }
            if diffusion_turn(i).is_some() {
                return true;
            }
            if delta == 0. {
                return false;
            }
            let floor = c.storage_state_atol(i, self.config.atol)
                + 64. * f64::EPSILON * self.x[i].abs().max(x[i].abs());
            let state_tol = floor + self.config.rtol * x[i].abs().max(self.x[i].abs());
            if delta.abs() <= floor {
                return false;
            }
            // On a private ddt row Q = -z and the unknown is dz/dt.
            // Differencing a stationary argument amplifies its roundoff by
            // 1/h. Cutting h again only makes that apparent reversal larger.
            if c.has_behavioral_sources()
                && c.auxiliary_rate_input(i).is_some_and(|j| {
                    let scale = c.rate_input_scale(j, x).max(c.rate_input_scale(j, &self.x));
                    q[i] == -x[j]
                        && rate(i) == -x[i]
                        && delta.abs() <= 64. * f64::EPSILON * scale / h
                })
            {
                return false;
            }
            if let Some(budget) = rc_budget.filter(|_| !c.diffusion_row(i)) {
                if delta.abs() <= budget * state_tol {
                    return false;
                }
                if charge_budget.is_some_and(|floor| {
                    (q[i] - self.accepted.q[i]).abs() <= budget * floor
                        && !c.device_storage(i)
                        && !c.integrator_storage(i)
                        && HistoryTolerance::electrical(c, i)
                        && !moving_plate(i)
                }) {
                    return false;
                }
            }
            let prior = self.x[i] - old.x[i];
            let state_reversal = opposed(delta, prior);
            let (d0, d1) = (self.accepted.qdot[i], rate(i));
            let rate_reversal = rate_reverses(i, d0, d1);
            if (!state_reversal && !rate_reversal) || !c.differential(i) {
                return false;
            }
            if !opposed(self.x[i], x[i]) {
                if let Some(cap) = scalar_cap(i) {
                    // The damping stencil already passed Gear's own DD3
                    // check. A sub-tolerance voltage turn alone is quiet.
                    if method == Method::Gear2 && delta.abs() <= state_tol {
                        return false;
                    }
                    // At a smooth extremum the two secants interpolate
                    // the start rate exactly for quadratic V, even on an
                    // uneven grid. Bound the discrepancy over h in coulombs.
                    // Keep probing repeated turns and stiff rate flips.
                    if let Some(budget) = rc_budget {
                        let prev_h = self.time - old.time;
                        let slope = (h * prior / prev_h + prev_h * delta / h) / (h + prev_h);
                        let allowance = cap * budget * state_tol;
                        if !opposed(prior, old.x[i] - history[0].x[i])
                            && h * (d0 - cap * slope).abs() <= allowance
                            && (2. * (q[i] - self.accepted.q[i]) - h * (d0 + d1)).abs() <= allowance
                        {
                            return false;
                        }
                    }
                }
            }
            // Opposing endpoint rates can anticipate the first sawtooth
            // after a restart, before two alternating increments exist.
            let chi = (delta - prior).abs() / (delta.abs() + prior.abs() + floor);
            let scalar = chi > 0.85
                || (rate_reversal && {
                    let rate_floor = charge_roundoff(i) / h;
                    (d0 - d1).abs() / (d0.abs() + d1.abs() + rate_floor) > 0.85
                });
            if !check_coupling {
                return scalar;
            }

            // On an adaptive mesh, capacitive feedthrough at a physical
            // turning point can reverse the voltage and the KCL current for
            // one step. Look for a sustained voltage oscillation accompanied
            // by alternating stored charge above the controller's resolution.
            let coupled_suspect = || {
                let charge_tol = || {
                    self.config.trtol.unwrap_or(7.)
                        * self.storage_tolerance(i, q[i].abs().max(self.accepted.q[i].abs()))
                };
                // Diffusion charge can collapse to the reverse leakage floor.
                // A stiff junction can then alternate large endpoint currents
                // with negligible net charge. Confirm by refinement below.
                if c.diffusion_row(i)
                    && delta.abs() > state_tol
                    && rate_reversal
                    && d0.abs().min(d1.abs()) > c.flow_atol(i)
                {
                    return true;
                }
                let [older, _] = history else {
                    // The first Trap step after BE can overshoot before successive
                    // increments alternate. Require both opposing rates to move a
                    // resolvable amount of charge over this step before probing.
                    return history.len() == 1
                        && delta.abs() > state_tol
                        && rate_reversal
                        && h * d0.abs().min(d1.abs()) > charge_tol();
                };
                if !scalar
                    || !state_reversal
                    || delta.abs().min(prior.abs()) <= state_tol
                    || !opposed(prior, old.x[i] - older.x[i])
                {
                    return false;
                }
                let charge = q[i] - self.accepted.q[i];
                let prior_charge = self.accepted.q[i] - old.q[i];
                !(!opposed(charge, prior_charge)
                    || charge.abs().min(prior_charge.abs()) <= charge_tol())
            };
            // Only walk the other plates when their motion can change the verdict.
            let coupled = coupled_suspect();
            if scalar != coupled && moving_plate(i) {
                coupled
            } else {
                scalar
            }
        };
        let plan = RingingRows::get(&mut scratch.ringing_rows, self);
        // A coupled row needs both sustained motion and alternating
        // charge. A stationary cached plate says nothing about the other
        // plates, so check the assembled row before excluding a candidate.
        let screen = |i: usize| {
            let prior = self.x[i] - old.x[i];
            let charge = self.accepted.q[i];
            let sustained = opposite_signs(x[i] - self.x[i], prior)
                & opposite_signs(prior, old.x[i] - history[0].x[i])
                & opposite_signs(q[i] - charge, charge - old.q[i]);
            if !sustained && (plan.candidates[i] == COUPLED_TURN || moving_plate(i)) {
                return false;
            }
            suspect(i)
        };
        let found = if plan.prepared {
            plan.active_turn(c, screen)
        } else {
            !all_rows(plan.rows.len(), self.config.osdi_workers, |j| {
                !suspect(plan.rows[j])
            })?
        };
        #[cfg(test)]
        {
            // Check every row, including additional suspects that could be
            // decisive only after half-step refinement.
            if plan.prepared {
                for (i, &flag) in plan.candidates.iter().enumerate() {
                    assert_eq!(flag != 0 && screen(i), suspect(i), "ringing row {i}");
                }
            }
            assert_eq!(found, (0..c.physical_unknowns()).any(suspect));
        }
        if !found {
            if method == Method::SpiceTrap
                && self.config.adaptive
                && c.modal_ringing(h, &self.x, x, self.config.atol, self.config.rtol)
            {
                return Ok(Ringing::Damp);
            }
            return Ok(Ringing::Quiet);
        }
        if ringing_scope.is_some() {
            scratch.ringing_profile.suspects += 1;
        }
        if method == Method::SpiceTrap && !c.needs_ringing_probe(&self.x, x, h, suspect) {
            return Ok(Ringing::Quiet);
        }
        // A general DAE cannot be cleared by the passive energy test.
        // On a winding or its terminals, a physical LC turn looks like a
        // Trap reversal. Confirm it on two half steps before either MX
        // shortcut can inject dissipation. Unrelated RC rows keep the fast path.
        let magnetic_turn = mx && c.any_lc_row(suspect);
        let direct = direct && !magnetic_turn;
        let significant_crossing = |i, a: f64, b: f64| {
            opposed(a, b)
                && a.abs().max(b.abs())
                    > 16. * (c.storage_state_atol(i, self.config.atol) + self.config.rtol * b.abs())
        };
        // On a prescribed mesh Gear cannot shorten its first interval.
        let headroom = if self.mx_adaptive_trap() {
            err <= 0.90
        } else {
            err < 0.5
        };
        if mx && !magnetic_turn && (headroom || (direct && ringing_scope.is_some())) {
            // For profiling visit *all* suspects so a crossing and a defect
            // on different rows are both visible. The verdict is unchanged.
            let diagnose = direct && ringing_scope.is_some();
            let direct_mx = direct
                && method == Method::SpiceTrap
                && self.mx_adaptive_trap()
                && matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }));
            let mut crossing = false;
            let mut coupled_crossing = false;
            let mut recovery = false;
            let mut defect = false;
            let mut diffusion = false;
            let mut first = None;
            let mut inspect = |i: usize| {
                first.get_or_insert(i);
                let (d0, d1) = (self.accepted.qdot[i], rate(i));
                let error = 2. * (q[i] - self.accepted.q[i]) / h - (d0 + d1);
                let tolerance = c.flow_atol(i)
                    + self.config.rtol * d0.abs().max(d1.abs())
                    + 2. * charge_roundoff(i) / h;
                let (a, b) = (self.x[i], x[i]);
                if significant_crossing(i, a, b) {
                    // A moving plate can carry a node through ground
                    // without discharging it. On these rows require the
                    // initial current to drive the stored charge through
                    // zero too. The turn screen still arms Gear damping,
                    // and a defect on any suspect still forces a retry.
                    let charge = self.accepted.q[i];
                    if direct_mx
                        && HistoryTolerance::electrical(c, i)
                        && !c.integrator_storage(i)
                        && !c.diffusion_row(i)
                        && c.coupled_charge(i, &self.x, x)
                        && !(opposed(charge, q[i]) && opposed(charge, d0))
                    {
                        coupled_crossing = true;
                    } else {
                        crossing = true;
                    }
                    if direct_mx && diagnose {
                        let scale = c.storage_state_atol(i, self.config.atol)
                            + self.config.rtol * a.abs().max(b.abs());
                        let bucket = [1., 4., 16., 64.].partition_point(|m| b.abs() > m * scale);
                        scratch.ringing_profile.ring_arrivals[bucket] += 1;
                    }
                }
                // Trap can balance both currents even on an overshoot.
                recovery |= self.diffusion_overshoot(i, x, d1);
                defect |= !error.is_finite() || error.abs() > tolerance;
                diffusion |= diagnose && diffusion_turn(i).is_some();
                // An unresolved arrival cannot excuse a later overshoot or
                // charge defect. Stop only once a retry is unavoidable.
                !diagnose && (crossing || defect)
            };
            if plan.prepared {
                plan.active_turn(c, |i| screen(i) && inspect(i));
            } else {
                plan.rows.iter().copied().any(|i| suspect(i) && inspect(i));
            }
            if headroom && !defect && !crossing {
                if recovery {
                    return Ok(Ringing::Refine);
                }
                if diagnose && coupled_crossing {
                    scratch.ringing_profile.ring_soft_damps += 1;
                }
                return Ok(Ringing::Damp);
            }
            if diagnose {
                let r = &mut scratch.ringing_profile;
                r.ring_high_lte_only += u64::from(!headroom && !crossing && !defect);
                r.ring_significant_crossing += u64::from(crossing);
                r.ring_charge_defect += u64::from(defect);
                r.ring_crossing_and_defect += u64::from(crossing && defect);
                r.ring_diffusion += u64::from(diffusion);
                r.ring_first_after_gear += u64::from(scratch.last_gear);
                r.ring_repeat_same_row +=
                    u64::from(first.is_some() && first == scratch.last_ring_row);
                scratch.last_ring_row = first;
            }
        }
        // Keep the balanced, low-error Damp shortcut above. For every
        // remaining MX suspect, the retry restores the accepted native
        // image before the Gear solve, just like a confirmed rejection.
        if direct {
            if ringing_scope.is_some() {
                scratch.ringing_profile.direct_retries += 1;
            }
            return Ok(Ringing::Retry);
        }
        // Confirm a suspected reversal against two half Trap steps. A physical
        // turning point persists under refinement. Probes publish no events,
        // charge history or observations.
        let tm = self.time + 0.5 * h;
        if tm <= self.time || tm >= end {
            return Ok(Ringing::Quiet);
        }
        let cx = cx && method == Method::SpiceTrap;
        // The passive energy screen cannot account for the active
        // devices sustaining an LC oscillator. Only RC may arm Damp.
        let active_lc = cx
            && c.has_inductors()
            && c.has_nonlinear_devices_and_caps()
            && !c.has_diode_junctions()
            && c.switches.is_empty()
            && tm - self.time >= self.config.min_step;
        let prev_h = self.time - old.time;
        let cx_rc = cx_rc && rc_budget.is_some()
            && err <= 1.
            && (0.8 * prev_h..=1.25 * prev_h).contains(&h)
            // At a coarse absolute clock the rounded split can be uneven.
            && (0.4 * h..=0.6 * h).contains(&(tm - self.time))
            && !c.is_corner(end);
        c.native_restore(&self.accepted.native)?;
        if ringing_scope.is_some() {
            scratch.ringing_profile.probe_pairs += 1;
        }
        let mut refine = || -> std::result::Result<_, TrialFailure> {
            // The full step used 2/h. Only the half steps can share
            // an exact LU, and even they can round to different k.
            let k_mid = 2. / (tm - self.time);
            let mut factors = None;
            let mut trap = |time, k, x: &[f64], history: &mut [f64]| {
                if factors.is_some()
                    && (k != k_mid || c.traits().nonlinear() || !c.factor_reusable(tm, end))
                {
                    factors = None;
                }
                c.project_floating_history(history, &[]);
                c.factored_stage(time, x, k, history, &self.config.backend, &mut factors)
                    .map_err(|failure| TrialFailure::newton(time, false, failure))
            };
            let k = k_mid;
            let history = refill(
                &mut scratch.history,
                self.accepted
                    .q
                    .iter()
                    .zip(self.accepted.qdot.iter())
                    .map(|(v, d)| k * v + d),
            );
            // The midpoint wave bias enters both Trap equations with
            // the same sign, first in F(mid) and then in the history
            // k*Q(mid) - F(mid). Leave the accepted delay cells intact.
            let correct_midpoint = |rhs: &mut [f64]| {
                for channel in c.channels.iter() {
                    channel.correct_ringing_rhs(tm, end, rhs);
                }
            };
            correct_midpoint(history);
            let (mid, report) = trap(tm, k, &self.x, history)?;
            // Reuse the first half's RHS for the second. Sample charge
            // before flow, retaining the original k*Q + (-F) rounding.
            let k = 2. / (end - tm);
            c.stage_history(
                tm,
                &mid,
                report,
                history,
                Some(&mut scratch.residual),
                |_, q| k * q,
            )?;
            for (b, &f) in history.iter_mut().zip(&scratch.residual.r) {
                *b += -f;
            }
            correct_midpoint(history);
            let half = trap(end, k, &mid, history);
            c.recycle_solution(mid);
            if cx_rc {
                // Save the midpoint flow in the spent RHS buffer.
                std::mem::swap(&mut scratch.history, &mut scratch.residual.r);
            }
            let last = c.refined_flow(end, half?, &mut scratch.residual)?;
            let flow = &scratch.residual.r;
            let voltage_tol = |i: usize| {
                c.storage_state_atol(i, self.config.atol)
                    + self.config.rtol * self.x[i].abs().max(x[i].abs())
            };
            // A resolved oscillator extremum gives a single smooth rate
            // crossing on both grids. On a grounded, linear capacitor
            // the current swing is the relevant scale near zero. Keep
            // the stricter endpoint scale for clamps and moving plates.
            let smooth_turn = |i: usize, start: f64, full: f64| {
                let mid = -scratch.history[i];
                let refined = -flow[i];
                headroom
                    && opposed(start, refined)
                    && !opposed(self.x[i], x[i])
                    && !opposed(x[i], last[i])
                    && (mid - start.midpoint(refined)).abs() <= 0.05 * (start - refined).abs()
                    && (x[i] - last[i]).abs() <= 2. * voltage_tol(i)
                    && (full - refined).abs()
                        <= self.config.trtol.unwrap_or(7.)
                            * (c.flow_atol(i) + self.config.rtol * (full - start).abs())
                    && HistoryTolerance::electrical(c, i)
                    && !c.device_storage(i)
                    && !c.integrator_storage(i)
                    && !c.coupled_charge(i, &self.x, x)
                    // A startup pulse can excite a stiff mode that persists
                    // after the last breakpoint. Only relax the current
                    // check with constant excitation throughout the run.
                    && c.autonomous_after(0.)
            };
            let confirmed = |i: usize| {
                if let Some(tol) = diffusion_turn(i) {
                    let error = if c.diffusion_row(i) {
                        rate(i) + flow[i]
                    } else {
                        x[i] - last[i]
                    };
                    if error.abs() > tol {
                        return true;
                    }
                }
                // Both meshes can overshoot a steep clamp. A shared sign
                // alone does not confirm the turning point if the two
                // endpoint currents still disagree beyond tolerance.
                let (d0, d1) = (self.accepted.qdot[i], rate(i));
                let unresolved = self.config.adaptive
                    && c.traits().nl_static
                    && method == Method::SpiceTrap
                    && rate_reverses(i, d0, d1)
                    && (d1 + flow[i]).abs()
                        > self.config.trtol.unwrap_or(7.)
                            * (c.flow_atol(i) + self.config.rtol * d0.abs().max(d1.abs()));
                // Near zero current a relative current comparison alone
                // can reject a resolved turn. Require agreement in voltage
                // AND in the charge moved by the current error over h.
                // A sign disagreement on refinement still wins below.
                let resolved = || {
                    scalar_cap(i).is_some_and(|cap| {
                        let budget = self.config.trtol.unwrap_or(7.) * voltage_tol(i);
                        !opposed(self.x[i], x[i])
                            && !opposed(x[i], last[i])
                            && (x[i] - last[i]).abs() <= budget
                            && h * (d1 + flow[i]).abs() <= cap * budget
                    })
                };
                (unresolved && !resolved() && !(cx_rc && smooth_turn(i, d0, d1)))
                    || rate_reverses(i, d1, -flow[i])
                    || opposed(x[i] - self.x[i], last[i] - self.x[i])
            };
            // Accept only a rate ripple. Check the actual voltage against
            // refinement and the full-step charge balance independently.
            let resolved_ripple = |i: usize| {
                let (d0, d1) = (self.accepted.qdot[i], rate(i));
                let floor = c.flow_atol(i) + 2. * charge_roundoff(i) / h;
                let defect = 2. * (q[i] - self.accepted.q[i]) / h - (d0 + d1);
                HistoryTolerance::electrical(c, i)
                    && !c.integrator_storage(i)
                    && (x[i] - last[i]).abs() <= voltage_tol(i)
                    && defect.abs() <= floor + self.config.rtol * d0.abs().max(d1.abs())
                    && trap_sawtooth(d0, d1, -scratch.history[i], -flow[i], floor)
            };
            // A crossing, reversed displacement or unresolved second
            // row must win over every eligible ripple.
            let mut verdict = Ringing::Quiet;
            let mut retry = |i: usize| {
                if !confirmed(i) {
                    return false;
                }
                // A rate disagreement near a magnetic turn can come from
                // phase error or a nonlinear current check. Resolve it by
                // subdivision on Trap, preserving the stored energy.
                if (magnetic_turn && refine_winding && c.any_lc_row(|j| i == j))
                    || (active_lc && c.diffusion_row(i) && (x[i] - last[i]).abs() <= voltage_tol(i))
                {
                    verdict = Ringing::Refine;
                    return false;
                }
                if !(mx || (cx_rc && resolved_ripple(i)))
                    || significant_crossing(i, self.x[i], x[i])
                    || significant_crossing(i, x[i], last[i])
                    || significant_crossing(i, x[i] - self.x[i], last[i] - self.x[i])
                {
                    return true;
                }
                verdict = Ringing::Damp;
                false
            };
            let reject = if plan.prepared {
                plan.active_turn(c, |i| screen(i) && retry(i))
            } else {
                plan.rows.iter().copied().any(|i| suspect(i) && retry(i))
            };
            c.recycle_solution(last);
            Ok(if reject { Ringing::Retry } else { verdict })
        };
        // Only a surviving full step needs its endpoint image. Both a
        // failed probe and a confirmed rejection roll back to the accepted
        // image in the retry loop or on exit from step_with_break.
        let verdict = refine()?;
        if matches!(verdict, Ringing::Quiet | Ringing::Damp) {
            c.native_restore(&scratch.endpoint.native)?;
        }
        Ok(verdict)
    }
    // On the second trap step the endpoint flows already satisfy the trap
    // equation, and one history item is too few for the charge history stencil.
    // Sample Q(t, V(t)) along the quadratic dense output to retain mixed derivatives.
    fn second_trap_charge_lte(
        &self,
        end: f64,
        [mid, last_bias]: [&[f64]; 2],
        image: &Option<NativeImage>,
        bias: &mut Vec<f64>,
    ) -> Result<Option<impl Fn(usize) -> LteScore + Sync + '_>> {
        let t = self.time;
        let h = end - t;
        let (t1, t2) = (t + h / 3., end - h / 3.);
        if !(t < t1 && t1 < t2 && t2 < end) {
            return Ok(None);
        }
        let c = &self.circuit;
        c.native_restore(image)?;
        // TRAL may have used an affine endpoint charge. Evaluate the entire
        // stencil on the same native image and charge law after finishing the trial.
        let sample = |time, bias: &[f64]| {
            let charge = c.truncation_charges(time, bias);
            c.native_restore(image)?;
            charge
        };
        let mut interior = |time| {
            let u = (time - t) / h;
            let values = (0..self.x.len())
                .map(|i| Quadratic::through(self.x[i], mid[i], last_bias[i], 0.5).at(u));
            sample(time, refill(bias, values))
        };
        let [start, first, second, last] = [
            sample(t, &self.x)?,
            interior(t1)?,
            interior(t2)?,
            sample(end, last_bias)?,
        ];
        Ok(Some(move |i: usize| {
            let d0 = (first[i] - start[i]) / (t1 - t);
            let d1 = (second[i] - first[i]) / (t2 - t1);
            let d2 = (last[i] - second[i]) / (end - t2);
            // The endpoint span of the third divided difference is h.
            let factor = self.config.errpreset.trap_dd3_factor();
            let defect = factor * h * ((d2 - d1) / (end - t1) - (d1 - d0) / (t2 - t)).abs();
            let rate = d0.abs().max(d1.abs()).max(d2.abs());
            let charge = start[i].abs().max(last[i].abs());
            let tol = if let Some(absolute) = c.integrator_atol(i, self.config.atol) {
                self.state_rate_tolerance(absolute, h, charge, rate)
            } else if let Some(tol) = HistoryTolerance::derivative(c, i) {
                tol.rate(self.history_rates(h), charge, rate)
            } else {
                (c.flow_atol(i) + self.config.rtol * rate)
                    .max(self.storage_tolerance(i, charge) / h)
                    .max(c.diode_charge_roundoff(i, &self.x) / h)
            };
            (
                LteKind::Charge,
                i,
                defect / (self.config.trtol.unwrap_or(7.) * tol),
            )
        }))
    }
    // Include temporary Gear damping on a Trap trajectory. Even without
    // storage, dense source currents and power integrals need this bound.
    fn control_diode_current(&self) -> bool {
        self.config.adaptive
            && self.config.method == Method::SpiceTrap
            && self.config.noise_seed().is_none()
            && self.circuit.has_diodes()
    }

    // Reduced solves have their own defect controls and replay mesh. A
    // full-space current probe can also invalidate a projected RC stage.
    fn control_device_current(&self) -> bool {
        self.config.method != Method::Trapezoidal
            && self.adaptive_analog()
            && self.config.min_step < self.config.max_step
            && self.reference_step_control()
    }

    fn supply_rows<'a>(&self, cache: &'a mut Option<SupplyCurrents>) -> &'a [(usize, usize)] {
        let c = &self.circuit;
        if !self.control_device_current() || !c.traits().nl_static {
            return &[];
        }
        if cache
            .as_ref()
            .is_some_and(|plan| !Arc::ptr_eq(&plan.topology, &c.topology))
        {
            *cache = None;
        }
        let plan = cache.get_or_insert_with(|| {
            let mut rows = c.prescribed_current_rows();
            // The embedded stage normally checks the branch current directly.
            // Where that would differentiate charge roundoff, check the
            // nonlinear part of KCL on the voltage chord instead. This also
            // covers TR-BDF2 steps using native charge history.
            if matches!(self.config.method, Method::BackwardEuler | Method::TrBdf2)
                && !c.traits().osdi
            {
                rows.retain(|&(_, j)| c.drives_differentiated_charge(j));
            }
            SupplyCurrents {
                topology: c.topology.clone(),
                rows,
            }
        });
        &plan.rows
    }

    // On an ideal ramp Q can be linear while the supply current is
    // sharply curved. Evaluate F on the chord so linear stamps (including
    // the unknown branch current) cancel. The midpoint bend bounds the
    // leading error in mean current, which is 2/3 of the bend. This also
    // works on a restart, when no previous current slope is available.
    fn supply_current_error(
        &self,
        end: f64,
        [first, last]: [&[f64]; 2],
        [qdot, fe]: [&[f64]; 2],
        cache: &mut Option<SupplyCurrents>,
        (bias, residual): (&mut Vec<f64>, &mut crate::circuit::FlowScratch),
    ) -> Result<Option<LteScore>> {
        let c = &self.circuit;
        let rows = self.supply_rows(cache);
        let t = self.time;
        // Stop refining the current chord at the minimum step or within
        // four ulps of the endpoint. Other LTE checks still apply.
        if rows.is_empty() || end <= t + self.step_floor().max(4. * (end - end.next_down())) {
            return Ok(None);
        }
        let tm = t.midpoint(end);
        let chord = refill(bias, first.iter().zip(last).map(|(a, b)| a.midpoint(*b)));
        // A switched conductance or a high-gain algebraic stage can cross
        // two different operating regions however short the chord. Once
        // the edge is isolated, bound its contribution to the integrated
        // supply current over a max step. Keep the pointwise test on the
        // rest of the trajectory and the independent storage LTE throughout.
        let h = end - t;
        let weight = if h <= self.behavioral_step_resolution() {
            h / self.reference_max_step()
        } else {
            1.
        };
        if c.traits().osdi {
            // The endpoint residuals include native currents. Sample the
            // same built-in laws at all three points, even on a shared rail.
            // Native devices have their own current probe and charge history.
            c.builtin_flow_into(tm, chord, residual)?;
            refill(bias, rows.iter().map(|&(i, _)| residual.r[i]));
            for (time, state) in [(t, first), (end, last)] {
                c.builtin_flow_into(time, state, residual)?;
                for (bend, &(i, _)) in bias.iter_mut().zip(rows) {
                    *bend -= 0.5 * residual.r[i];
                }
            }
        } else {
            c.flow_into(tm, chord, residual)?;
            refill(
                bias,
                rows.iter()
                    .map(|&(i, _)| residual.r[i] - 0.5 * (fe[i] - qdot[i])),
            );
        }
        Ok(rows
            .iter()
            .zip(bias)
            .map(|(&(_, j), bend)| {
                let bend = bend.abs();
                let scale = first[j].abs().max(last[j].abs());
                let tol = c.current_tolerance() + self.config.rtol * scale;
                (LteKind::Algebraic, j, weight * bend / tol)
            })
            .max_by(|a, b| a.2.total_cmp(&b.2)))
    }

    // A short conduction pulse can hide between samples on either side
    // of a sine extremum. Use one policy for peak landings and quadrature.
    fn prepare_native_current(&self, scratch: &mut TrialScratch) -> Result<()> {
        let c = &self.circuit;
        // A requested chord depth can still mean full Newton for a device
        // with private limiter state. Only probe such a device if its
        // unlimited law is memoryless and there are no other callbacks.
        let entry_chords = self.cross_step_chords(self.config.method)
            && (!c.stateful() || c.pure_osdi_transient());
        if !c.traits().osdi
            || self.config.method != Method::SpiceTrap
            || !self.adaptive_analog()
            || self.config.min_step >= self.config.max_step
            || !self.reference_step_control()
            || entry_chords
            || c.osdi_bypass_radius().is_some()
            || c.interior_probe_radius(self.config.condense).is_some()
        {
            scratch.current_probe = None;
            return Ok(());
        }
        if scratch
            .current_probe
            .as_ref()
            .is_some_and(|p| p.worker.same_devices(c))
        {
            return Ok(());
        }
        scratch.current_probe = None;
        let hz = c.max_source_frequency();
        if hz == 0.
            || c.source_extrema(self.time, self.time + hz.recip())
                .next()
                .is_none()
        {
            return Ok(());
        }

        // Subtracting fixed loads and ideal voltage branches isolates native
        // KCL only when there are no other current laws on those rows.
        let parts = c.passive_linear_decomposition();
        let a = parts.active;
        if a.devices != 0
            || a.diodes != 0
            || (a.current_sources != 0 && c.has_current_drive())
            || a.controlled_sources != 0
            || a.switches != 0
            || a.norton_ports != 0
            || c.traits().smooth_src
            || !c.periodic_memoryless()
        {
            return Ok(());
        }
        // Keep the open PDK compact models on their charge controller,
        // including reference runs with neither bypass nor reduced Newton.
        for i in 0..a.osdi_instances {
            let Some(model) = c.osdi_model_info(i) else {
                return Ok(());
            };
            if crate::circuit::Bsim::from_card(&model.name.to_ascii_lowercase(), &[]).is_some()
                || zams_osdi::mos::is_psp103(model.name)
            {
                return Ok(());
            }
        }
        scratch.current_probe = Some(Box::new(NativeCurrentProbe {
            worker: c.worker_without_probes(&[])?,
            load: parts.g_lin,
            private_scale: vec![None; self.x.len()],
        }));
        Ok(())
    }

    // Along a voltage chord the leading Trap error in mean terminal
    // current is (J_R(end) - J_R(start)) dx / 12. Constant stamps cancel.
    fn native_current_error(
        &self,
        probe: &mut NativeCurrentProbe,
        end: f64,
        [first, last]: [&[f64]; 2],
        qdot: &[f64],
        endpoint: &crate::circuit::EndpointSample,
    ) -> Result<Option<LteScore>> {
        let c = &mut probe.worker;
        c.native_step_origin(Some(self.time))?;
        probe.private_scale.fill(None);
        let (start, q0) =
            c.transient_probe_jacobians(self.time, first, &mut probe.private_scale)?;
        // The artificial bias may be outside the model's domain. In that
        // case keep the full error check. Sample the endpoint last so the
        // probe's limiter history reflects the solved bias.
        let midpoint = if end - self.time <= self.behavioral_step_resolution()
            && c.algebraic_osdi_pins().iter().any(|&pin| pin)
        {
            let chord: Vec<_> = first
                .iter()
                .zip(last)
                .map(|(a, b)| a.midpoint(*b))
                .collect();
            c.transient_jacobians(self.time.midpoint(end), &chord)
                .ok()
                .map(|(mid, _)| mid)
        } else {
            None
        };
        let (mut change, q1) = c.transient_probe_jacobians(end, last, &mut probe.private_scale)?;
        // A switched conductance and its load voltage can jump together.
        // At resolution width, matching either endpoint tangent checks
        // that at least half the chord is flat on a non-storage row.
        let plateau = if let Some(mid) = midpoint {
            (0..last.len())
                .map(|i| {
                    !c.trap_storage(i)
                        && (mid.row(i) == start.row(i) || mid.row(i) == change.row(i))
                })
                .collect::<Vec<_>>()
        } else {
            Vec::new()
        };
        change.add_scaled(&start, -1.);

        // Remove passive load and ideal branch currents from the KCL scale.
        // A large bias current can hide a brief conduction interval.
        let mut i0: Vec<_> = qdot.iter().map(|v| -v).collect();
        let mut i1 = endpoint.flow.clone();
        for &(row, col, g) in &probe.load {
            if !c.source_branch(col) {
                i0[row] -= g * first[col];
                i1[row] -= g * last[col];
            }
        }
        let mut worst = None;
        for i in 0..last.len() {
            if c.source_branch(i) {
                continue;
            }
            let defect: f64 = change
                .row(i)
                .iter()
                .map(|&(j, g)| g * (last[j] - first[j]))
                .sum();
            if defect == 0. || c.osdi_node_name(i).is_none() {
                continue;
            }
            if defect.is_finite()
                && plateau.get(i) == Some(&true)
                && change.row(i).iter().any(|&(j, g)| {
                    g != 0.
                        && first[j] != last[j]
                        && c.algebraic_osdi_pins()[j]
                        && !c.trap_storage(j)
                })
            {
                continue;
            }
            // On a private algebraic row the sum of branch currents is
            // just Newton's KCL residual. It cannot scale a current error,
            // so use the largest terminal current of the same device.
            // Check actual storage stamps at both ends: an optional state
            // (e.g. VBIC excess phase with td=0) can be structurally reactive.
            let local = probe.private_scale[i]
                .filter(|_| q0.row(i).iter().chain(q1.row(i)).all(|&(_, v)| v == 0.));
            let scale = local.unwrap_or_else(|| {
                for &(j, g) in start.row(i) {
                    if c.source_branch(j) {
                        i0[i] -= g * first[j];
                        i1[i] -= g * last[j];
                    }
                }
                i0[i].abs().max(i1[i].abs())
            });
            let tol = c.flow_atol(i) + self.config.rtol * scale;
            let score = defect.abs() / (12. * self.config.trtol.unwrap_or(7.) * tol);
            if score.is_nan() || score > worst.map_or(0., |(_, _, value)| value) {
                worst = Some((LteKind::Algebraic, i, score));
            }
        }
        Ok(worst)
    }

    fn charge_truncation(&self, method: Method) -> bool {
        matches!(method, Method::SpiceTrap | Method::Gear2)
            || (method == Method::TrBdf2
                && (self.circuit.traits().osdi || self.config.method == Method::Gear2))
    }

    // Digital bridges replay a bit-exact trajectory. Preserve their mesh
    // and Newton seeds, as well as the seeded noise schedule.
    fn adaptive_analog(&self) -> bool {
        self.config.adaptive
            && self.config.noise_seed().is_none()
            && !self.circuit.needs_bridge_replay()
    }

    fn latency_step_policy(&self, circuit: &Circuit) -> bool {
        self.config.mx_step_policy.unwrap_or(circuit.reduced_newton)
    }

    fn mx_step_policy(&self) -> bool {
        self.config
            .mx_step_policy
            .unwrap_or(self.config.reduced_newton)
    }

    // Older callers may set a circuit preset without selecting reduced Newton.
    fn reference_step_control(&self) -> bool {
        !self
            .config
            .mx_step_policy
            .unwrap_or(self.config.reduced_newton || self.circuit.reduced_preset.is_some())
    }

    fn reduced_step_control(&self) -> bool {
        self.mx_step_policy() && self.config.reduced_step_control && self.adaptive_analog()
    }

    #[cfg(test)]
    // Compare consecutive three-point voltage curvatures on the same
    // terminal. Account for unequal intervals, and ignore bends below
    // voltage resolution. All four samples are committed at this point.
    fn boundary_curvature_spike(&self, step: &DenseStep) -> bool {
        let [old, prev] = &self.controller.charge_history[..] else {
            return false;
        };
        let h = step.end - step.start;
        let h1 = step.start - prev.time;
        let h2 = prev.time - old.time;
        let spike = |[a, b, c, d]: [f64; 4]| {
            let slope = (c - b) / h1;
            let bend = ((d - c) - h * slope).abs();
            bend > self.config.atol
                && bend / (h * (h + h1)) > 4. * (slope - (b - a) / h2).abs() / (h1 + h2)
        };
        let samples = [&old.x, &prev.x, &step.first, &step.last];
        self.boundary_guards()
            .any(|g| spike(samples.map(|x| voltage(x, g.pad))))
            || self
                .circuit
                .norton_ports()
                .iter()
                .any(|port| spike(samples.map(|x| port.terminal_voltage(x))))
    }

    fn mx_adaptive_trap(&self) -> bool {
        self.reduced_step_control()
            && self.config.method == Method::SpiceTrap
            && self.config.errpreset == ErrPreset::Liberal
            && self.config.rtol >= 2.5e-4
            && self.config.min_step < self.config.max_step
    }

    // Include coincident source breaks merged into a slightly later endpoint.
    fn mx_smooth_drive(&self, end: f64) -> bool {
        let c = &self.circuit;
        !c.is_corner(self.time)
            && !c.is_corner(end)
            && c.next_break(self.time).is_none_or(|t| t > end)
    }

    // On a scalar storage row, dx/dq converts the restoring endpoint
    // current to a slope. A Trap rate opposing dq implies a rate reversal,
    // so reuse the midpoint turn screen before walking the charge graph.
    #[cfg(test)]
    fn trap_crossing_h(&self, last: &Accepted, plan: &RingingRows) -> Option<f64> {
        let c = &self.circuit;
        let mut earliest = f64::INFINITY;
        let mut inspect = |i: usize| {
            let dq = last.q[i] - self.accepted.q[i];
            let rate = last.qdot[i];
            let x = last.x[i];
            let dx = x - self.x[i];
            if opposed(rate, dq)
                && opposed(rate, x)
                && dx.abs() > plan.floors[i]
                && opposed(dx, -dq)
                && x.abs() > 16. * (plan.floors[i] + self.config.rtol * x.abs())
                && rate.abs() > c.flow_atol(i)
                && dq.abs()
                    > c.absolute_charge_tolerance(i)
                        + 64. * f64::EPSILON * last.q[i].abs().max(self.accepted.q[i].abs())
                && plan.decay.binary_search(&i).is_ok()
                && !c.coupled_charge(i, &self.x, &last.x)
            {
                let crossing = -(x / dx) * (dq / rate);
                earliest = earliest.min(crossing);
            }
            false
        };
        if plan.prepared {
            plan.active_turn(c, inspect);
        } else {
            plan.decay.iter().copied().any(&mut inspect);
        }
        earliest.is_finite().then_some(earliest)
    }

    // The checkpoint holds the previous total MNA charge, accepted rate
    // and both biases. Never use device-local LTE charge or trial counters.
    #[cfg(test)]
    fn predict_gear(&self, end: f64, cache: &mut Option<RingingRows>, threshold: f64) -> bool {
        let c = &self.circuit;
        if threshold == 0.
            || !self.mx_adaptive_trap()
            || !matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }))
            || self.controller.charge_history.len() != 2
            || c.has_diffusion()
            || c.is_corner(self.time)
            || c.is_corner(end)
        {
            return false;
        }
        let Some(old) = &self.controller.previous else {
            return false;
        };
        let prev_h = self.time - old.time;
        let h = end - self.time;
        if !(prev_h > 0. && h > 0.) || c.is_corner(old.time) {
            return false;
        }
        let rows = RingingRows::get(cache, self);
        rows.decay.iter().any(|&i| {
            let q = self.accepted.q[i];
            let dq = q - old.q[i];
            let rate = self.accepted.qdot[i];
            let dx = self.x[i] - old.x[i];
            // Require a resolved decreasing envelope and a restoring rate.
            // A changing second plate makes this scalar estimate ambiguous.
            if !(q.abs() < old.q[i].abs()
                && self.x[i].abs() < old.x[i].abs()
                && opposed(q, rate)
                && opposed(dx, -dq)
                && rate.abs() > c.flow_atol(i)
                && dx.abs() > rows.floors[i] + self.config.rtol * self.x[i].abs()
                && dq.abs() > c.absolute_charge_tolerance(i) + 64. * f64::EPSILON * old.q[i].abs())
            {
                return false;
            }
            let a_next = (h / prev_h) * (1. - prev_h * rate / dq);
            a_next.is_finite() && a_next > threshold && !c.coupled_charge(i, &old.x, &self.x)
        })
    }

    fn mx_spice_gear(&self) -> bool {
        self.mx_adaptive_trap()
            && !matches!(self.circuit.reduced_preset, Some(crate::ReducedPreset::Ax))
            && zams_api::ZamsEnv::from_env()
                .expect("validated circuit")
                .gear_lte
                == zams_api::GearLte::Spice
    }

    // Only the proposal ceiling stretches on quiet intervals. Sampling
    // and corner recovery retain the original limit, including any tighter
    // measurement or source bound applied after preset configuration.
    fn reference_max_step(&self) -> f64 {
        match self.circuit.reduced_preset {
            Some(crate::ReducedPreset::Mx { reference_max_step }) => {
                self.config.max_step.min(reference_max_step)
            }
            _ => self.config.max_step,
        }
    }

    fn step_floor(&self) -> f64 {
        self.config.min_step.max(self.time.next_up() - self.time)
    }

    // Both impulse isolation and algebraic LTE need room for two legal steps.
    fn behavioral_step_resolution(&self) -> f64 {
        (1e-6 * self.reference_max_step()).max(2. * self.step_floor())
    }

    // DD3 predicts cubic growth. Avoid compounding the step ladder's
    // downward rounding with a second safety margin at unit growth.
    fn charge_pi_growth(&self, err: f64) -> f64 {
        self.charge_pi_growth_with_exponent(err, -0.25)
    }

    fn charge_pi_growth_with_exponent(&self, err: f64, exponent: f64) -> f64 {
        let previous = self.controller.previous_error.clamp(0.01, 1.);
        let growth = (0.96 * detmath::pow(err.max(1e-12), exponent) * detmath::pow(previous, 0.06))
            .clamp(0.5, 2.);
        if self.config.step_ladder && err <= 1. {
            // Keep a usable coefficient while the error is in budget.
            // Limit sudden jumps after an isolated low estimate.
            if previous > 0.25 {
                growth.clamp(1., STEP_RUNGS[3])
            } else {
                growth.max(1.)
            }
        } else {
            growth
        }
    }

    // Reduced Newton compares every predicted value with the saved TR
    // endpoint. Hold only the rows outside its entry radius, and only
    // if the entire move fits its first correction bound. The solver
    // still checks k, the changed stamp, rank and endpoint balance.
    fn stage_two_seed(&self, base: &[f64], guess: &mut [f64]) {
        const ENTRY_RADIUS: f64 = 1e-5;
        const MAX_CORRECTION: f64 = 1e-4;
        if self.reduced_step_control()
            && self.circuit.traits().osdi
            && guess
                .iter()
                .zip(base)
                .all(|(a, b)| (a - b).abs() <= MAX_CORRECTION)
        {
            for (a, &b) in guess.iter_mut().zip(base) {
                if (*a - b).abs() > ENTRY_RADIUS {
                    *a = b;
                }
            }
        }
    }

    // Leave headroom for abrupt curvature changes in native models and
    // switches. The general nonlinear flags also cover device stamps of
    // linear RC laws, which must track the built-in RC on source ramps.
    fn adaptive_switching(&self) -> bool {
        self.adaptive_analog() && (self.circuit.traits().osdi || !self.circuit.switches.is_empty())
    }

    fn adaptive_bdf(&self) -> bool {
        matches!(self.config.method, Method::Gear2 | Method::TrBdf2) && self.adaptive_analog()
    }

    fn bdf_predictor(&self) -> bool {
        self.adaptive_bdf()
            && self.circuit.traits().nonlinear()
            && (!self.circuit.traits().osdi || self.circuit.pure_osdi_transient())
    }

    // Ax keeps curvature on calm rows even when one clock edge is fast.
    // Preserve the existing policy for every other reduced configuration.
    fn fast_row(&self) -> FastRow {
        if matches!(self.circuit.reduced_preset, Some(crate::ReducedPreset::Ax)) {
            FastRow::ClampedLinear
        } else if self.mx_adaptive_trap() {
            FastRow::ClampedQuadratic
        } else {
            FastRow::Veto
        }
    }

    // Extrapolate the Newton seed only. The samples are newest first, with
    // spacings h and k. An invalid stencil still discards the entire seed.
    fn quadratic_predictor(
        &self,
        [base, recent, old]: [&[f64]; 3],
        dt: f64,
        h: f64,
        k: f64,
        pred: &mut Vec<f64>,
    ) -> bool {
        let Some(terms) = quadratic_terms(dt, h, k) else {
            return false;
        };
        let spice = self.config.method == Method::SpiceTrap;
        let reduced = self.reduced_step_control() && self.circuit.pure_osdi_transient();
        let fast = if reduced {
            self.fast_row()
        } else {
            FastRow::Veto
        };
        // Reuse the seed allocation without initializing the tail. Both
        // callers discard the partial prediction on the first veto.
        pred.clear();
        pred.reserve(base.len());
        let mut range = PredictionRange::default();
        for ((&x, &y), &z) in base.iter().zip(recent).zip(old) {
            let (linear, correction) = terms(x, y, z);
            if reduced {
                let Some(y) = fast.guess(x, (linear, correction)) else {
                    return false;
                };
                if fast != FastRow::Veto {
                    range.include(y - x);
                }
                pred.push(y);
                continue;
            }
            let change = linear + correction;
            // Keep ordered comparisons to veto NaNs as well as large steps.
            // Outside SpiceTrap a stale slope can also predict a reversal.
            if !(change.abs() <= 0.05
                && (spice || correction.abs() <= linear.abs().max(self.config.atol)))
            {
                return false;
            }
            pred.push(x + change);
        }
        if fast != FastRow::Veto {
            // Opposing row updates can still move a junction by 0.4 V.
            self.circuit.limit_prediction(base, pred, range);
        }
        true
    }

    fn predict<'a>(&self, previous: &ChargeSample, dt: f64, guess: &'a mut Vec<f64>) -> &'a [f64] {
        let h = self.time - previous.time;
        if let [old, recent] = &self.controller.charge_history[..] {
            let spice =
                self.config.method == Method::SpiceTrap && self.circuit.pure_osdi_transient();
            if (spice || self.bdf_predictor())
                && self.quadratic_predictor(
                    [&self.x, &recent.x, &old.x],
                    dt,
                    h,
                    recent.time - old.time,
                    guess,
                )
            {
                return guess;
            }
        }
        self.circuit
            .extrapolate_into(&self.x, &previous.x, dt / h, guess);
        guess
    }
    // A retry owns its own one-shot bias. Ordinary reduced stages can form both
    // history and the predictor while the accepted samples are in cache.
    fn prepare_mx_trap(
        &self,
        previous: &ChargeSample,
        dt: f64,
        q: &[f64],
        rate: &[f64],
        algebraic: &[bool],
        buffers: (&mut Vec<f64>, &mut Vec<f64>),
    ) -> f64 {
        let k = 2. / dt;
        self.prepare_reduced(previous, dt, buffers, |i| {
            if algebraic[i] & (q[i] == 0.) & (rate[i] != 0.) {
                0.
            } else {
                k * q[i] + rate[i]
            }
        });
        k
    }

    fn prepare_mx_gear(
        &self,
        previous: &ChargeSample,
        dt: f64,
        q: &[f64],
        buffers: (&mut Vec<f64>, &mut Vec<f64>),
    ) -> f64 {
        let (k, back) = gear_coefficients(dt, self.time - previous.time);
        self.prepare_reduced(previous, dt, buffers, |i| {
            k * q[i] + back * (q[i] - previous.q[i])
        });
        k
    }

    fn reduced_predictor(&self, dt: f64, h: f64) -> Option<impl Fn(usize) -> Option<f64> + '_> {
        let [old, recent] = &self.controller.charge_history[..] else {
            return None;
        };
        let terms = quadratic_terms(dt, h, recent.time - old.time)?;
        let fast = self.fast_row();
        Some(move |i| {
            let x = self.x[i];
            fast.guess(x, terms(x, recent.x[i], old.x[i]))
        })
    }

    // Serial and parallel predictors visit the same live rows in order.
    // A worker chunk may start or end inside an eliminated component.
    #[inline]
    fn prediction_blocks(
        &self,
        start: usize,
        history: &mut [f64],
        guess: &mut [f64],
        mut fill: impl FnMut(usize, &mut [f64], &mut [f64]) -> bool,
    ) -> bool {
        if let Some(spans) = self.circuit.active_spans() {
            crate::circuit::active_ranges(spans, start, history.len())
                .all(|r| fill(start + r.start, &mut history[r.clone()], &mut guess[r]))
        } else {
            fill(start, history, guess)
        }
    }

    fn linear_prediction(
        &self,
        start: usize,
        buffers: (&mut [f64], &mut [f64]),
        rhs: &impl Fn(usize) -> f64,
        previous: &ChargeSample,
        ratio: f64,
    ) {
        self.prediction_blocks(start, buffers.0, buffers.1, |base, history, guess| {
            for (j, (r, g)) in history.iter_mut().zip(guess).enumerate() {
                let i = base + j;
                *r = rhs(i);
                *g = self.x[i] + ratio * (self.x[i] - previous.x[i]);
            }
            true
        });
    }

    fn predict_rows(
        &self,
        start: usize,
        history: &mut [f64],
        guess: &mut [f64],
        rhs: &impl Fn(usize) -> f64,
        predict: &impl Fn(usize) -> Option<f64>,
    ) -> Option<PredictionRange> {
        let mut range = PredictionRange::default();
        self.prediction_blocks(start, history, guess, |base, rows, bias| {
            for (j, (r, g)) in rows.iter_mut().zip(bias).enumerate() {
                let i = base + j;
                *r = rhs(i);
                let Some(v) = predict(i) else {
                    return false;
                };
                *g = v;
                range.include(v - self.x[i]);
            }
            true
        })
        .then_some(range)
    }

    fn prepare_reduced(
        &self,
        previous: &ChargeSample,
        dt: f64,
        (history, guess): (&mut Vec<f64>, &mut Vec<f64>),
        rhs: impl Fn(usize) -> f64,
    ) {
        let h = self.time - previous.time;
        history.resize(self.x.len(), 0.);
        guess.resize(self.x.len(), 0.);
        if let Some(predict) = self.reduced_predictor(dt, h) {
            if let Some(range) = self.predict_rows(0, history, guess, &rhs, &predict) {
                self.circuit.limit_prediction(&self.x, guess, range);
                return;
            }
        }
        let ratio = self
            .circuit
            .extrapolation_ratio(dt / h, |i| self.x[i] - previous.x[i]);
        self.linear_prediction(0, (history, guess), &rhs, previous, ratio);
    }

    // Each lane owns both outputs. A veto discards the entire partial
    // prediction, just as in the serial pass, including the unfinished RHS.
    fn prepare_parallel_history(
        &self,
        previous: &ChargeSample,
        dt: f64,
        quadratic: bool,
        (history, guess): (&mut Vec<f64>, &mut Vec<f64>),
        ranges: &mut Vec<Option<PredictionRange>>,
        rhs: impl Fn(usize) -> f64 + Sync,
    ) -> Result<()> {
        use crate::linear::parallel_indexed_jobs;
        let h = self.time - previous.time;
        let workers = self.config.osdi_workers;
        history.resize(self.x.len(), 0.);
        guess.resize(self.x.len(), 0.);
        // Long gaps in the modal layout can leave only a handful of full
        // chunks with live equations. Subdivide those jobs across the pool.
        let grain = if self.circuit.active_spans().is_some() && workers > 1 {
            CHUNK_ROWS / 2
        } else {
            CHUNK_ROWS
        };
        let predict = quadratic.then(|| self.reduced_predictor(dt, h)).flatten();
        if let Some(predict) = predict {
            ranges.resize_with(history.len().div_ceil(grain), || None);
            let jobs = history
                .chunks_mut(grain)
                .zip(guess.chunks_mut(grain))
                .zip(ranges.iter_mut());
            parallel_indexed_jobs(jobs, workers, |chunk, ((r, g), range)| {
                *range = self.predict_rows(chunk * grain, r, g, &rhs, &predict);
                Ok(())
            })?;
            let range = ranges
                .iter()
                .try_fold(PredictionRange::default(), |mut acc, part| {
                    acc.merge(part.as_ref()?);
                    Some(acc)
                });
            if let Some(range) = range {
                self.circuit.limit_prediction(&self.x, guess, range);
                return Ok(());
            }
        }
        let ratio = self
            .circuit
            .extrapolation_ratio(dt / h, |i| self.x[i] - previous.x[i]);
        let jobs = history
            .chunks_mut(2 * grain)
            .zip(guess.chunks_mut(2 * grain));
        parallel_indexed_jobs(jobs, workers, |chunk, (r, g)| {
            self.linear_prediction(chunk * 2 * grain, (r, g), &rhs, previous, ratio);
            Ok(())
        })
    }

    // Screened history has no restart currents or diffusion. Keep the
    // independent arithmetic in fixed lanes and visit the charge graph
    // only for exceptional curvature. The short final group uses one lane.
    fn screened_midpoint<const N: usize>(
        &self,
        method: Method,
        old: &ChargeSample,
        h: f64,
        [last, qdot, fe]: [&[f64]; 3],
        (floors, plate, kinds): (&[f64], &[usize], &[MidpointRow]),
        (start, mid, candidates): (usize, &mut [f64], &mut [u8]),
    ) {
        let prev_h = self.time - old.time;
        let first = &self.x;
        let factor = 0.25 * h * (h / (h + prev_h));
        let stop = start + mid.len();
        let left = first[start..stop].as_chunks::<N>().0;
        let right = last[start..stop].as_chunks::<N>().0;
        let prior_x = old.x[start..stop].as_chunks::<N>().0;
        let steady = std::cell::OnceCell::new();
        for (block, out) in mid.as_chunks_mut::<N>().0.iter_mut().enumerate() {
            let base = start + block * N;
            let (a, b, prev) = (&left[block], &right[block], &prior_x[block]);
            let mut delta = [0.; N];
            let mut prior = [0.; N];
            let mut correction = [0.; N];
            let mut turned = [false; N];
            for lane in 0..N {
                out[lane] = 0.5 * (a[lane] + b[lane]);
                delta[lane] = b[lane] - a[lane];
                prior[lane] = a[lane] - prev[lane];
                turned[lane] = opposite_signs(delta[lane], prior[lane]);
                let change = delta[lane] / h - prior[lane] / prev_h;
                correction[lane] = factor * change;
            }
            for lane in 0..N {
                let i = base + lane;
                let (d, prev, turn, corr) =
                    (delta[lane], prior[lane], turned[lane], correction[lane]);
                let limit = 0.25 * d.abs();
                let mut coupled = false;
                if i < floors.len() {
                    // Neither kind of turn can pass below the absolute
                    // floor. In-range curvature needs no plate lookup.
                    if (d.abs() <= floors[i]) & (corr.abs() <= limit) {
                        candidates[i - start] = 0;
                        out[lane] -= corr;
                        continue;
                    }
                    let j = plate[i];
                    coupled = j != i && last[j] != first[j];
                    let tol = floors[i] + self.config.rtol * first[i].abs();
                    candidates[i - start] = if coupled {
                        (turn & (d.abs() > tol) & (prev.abs() > tol)) as u8 * COUPLED_TURN
                    } else {
                        turn_candidate(d, floors[i], turn, self.accepted.qdot[i], fe[i])
                    };
                }
                let settling = || match kinds[i] {
                    MidpointRow::Differential => {
                        !self.circuit.coupled_charge(i, first, last)
                            && (!opposed(qdot[i], -fe[i])
                                || d.abs() <= self.circuit.storage_state_atol(i, self.config.atol))
                    }
                    MidpointRow::Branch => {
                        *steady.get_or_init(|| self.circuit.autonomous_after(self.time))
                    }
                    MidpointRow::Algebraic => false,
                };
                out[lane] -= if corr.abs() > limit
                    && (method == Method::Gear2 || (!turn && !coupled && settling()))
                {
                    corr.clamp(-limit, limit)
                } else {
                    corr
                };
            }
        }
    }

    fn correct_midpoint(
        &self,
        method: Method,
        old: &ChargeSample,
        h: f64,
        [first, last]: [&[f64]; 2],
        [qdot, fe]: [&[f64]; 2],
        (mid, mut screen, workers): (&mut [f64], Option<&mut RingingRows>, usize),
    ) -> Result<()> {
        let c = &self.circuit;
        let grain = if workers > 1 && mid.len() >= 4 * CHUNK_ROWS && c.active_spans().is_none() {
            CHUNK_ROWS / 2
        } else {
            CHUNK_ROWS
        };
        let prev_h = self.time - old.time;
        // Reduced Gear skips the ringing check. With a full stencil there
        // are no restart currents and damping always limits curvature.
        if screen.is_none()
            && method == Method::Gear2
            && self.config.method == Method::SpiceTrap
            && self.reduced_step_control()
            && self.controller.charge_history.len() == 2
        {
            return crate::linear::parallel_chunks(mid, grain, workers, |base, rows| {
                let fill = |base: usize, rows: &mut [f64]| {
                    for (offset, out) in rows.iter_mut().enumerate() {
                        let i = base + offset;
                        let delta = last[i] - self.x[i];
                        let prior = self.x[i] - old.x[i];
                        let change = delta / h - prior / prev_h;
                        let corr = 0.25 * h * (h / (h + prev_h)) * change;
                        let limit = 0.25 * delta.abs();
                        *out = 0.5 * (first[i] + last[i]) - corr.clamp(-limit, limit);
                    }
                };
                if let Some(spans) = c.active_spans() {
                    // The public recycled midpoint may hold arbitrary rows.
                    let mut end = 0;
                    for r in crate::circuit::active_ranges(spans, base, rows.len()) {
                        rows[end..r.start].fill(0.);
                        end = r.end;
                        fill(base + r.start, &mut rows[r]);
                    }
                    rows[end..].fill(0.);
                } else {
                    fill(base, rows);
                }
            });
        }
        if let Some(plan) = screen.as_deref_mut().filter(|_| {
            (self.mx_adaptive_trap()
                && matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. })))
                || (self.config.reduced_newton && mid.len() >= 2 * CHUNK_ROWS)
        }) {
            // Only physical rows have turn candidates. Give each chunk
            // exactly its own portion, including a possible empty tail.
            let mut candidates = plan.candidates.as_mut_slice();
            let jobs = mid.chunks_mut(grain).map(|rows| {
                let n = rows.len().min(candidates.len());
                let (flags, rest) = std::mem::take(&mut candidates).split_at_mut(n);
                candidates = rest;
                (rows, flags)
            });
            let meta = (&plan.floors[..], &plan.plate[..], &plan.kinds[..]);
            return crate::linear::parallel_indexed_jobs(jobs, workers, |chunk, (rows, flags)| {
                let start = chunk * grain;
                let fill = |start, rows: &mut [f64], flags: &mut [u8]| {
                    let n = rows.len() / 4 * 4;
                    let (head, tail) = flags.split_at_mut(n.min(flags.len()));
                    self.screened_midpoint::<4>(
                        method,
                        old,
                        h,
                        [last, qdot, fe],
                        meta,
                        (start, &mut rows[..n], head),
                    );
                    self.screened_midpoint::<1>(
                        method,
                        old,
                        h,
                        [last, qdot, fe],
                        meta,
                        (start + n, &mut rows[n..], tail),
                    );
                };
                if let Some(spans) = c.active_spans() {
                    let mut end = 0;
                    for r in crate::circuit::active_ranges(spans, start, rows.len()) {
                        rows[end..r.start].fill(0.);
                        end = r.end;
                        let physical = r.start.min(flags.len())..r.end.min(flags.len());
                        fill(start + r.start, &mut rows[r], &mut flags[physical]);
                    }
                    rows[end..].fill(0.);
                } else {
                    fill(start, rows, flags);
                }
                Ok(())
            });
        }
        let damping = self.config.method == Method::SpiceTrap && method == Method::Gear2;
        let steady = std::cell::OnceCell::new();
        let resistive = std::cell::OnceCell::new();
        for (i, v) in mid.iter_mut().enumerate() {
            *v = 0.5 * (first[i] + last[i]);
            // An algebraic branch current can jump across the
            // corner that caused an Euler restart. Its incoming
            // sample is not a slope for the outgoing segment. A resistive
            // load, however, must track the interpolated voltage by KCL.
            let restart_current = self.config.adaptive
                && self.controller.charge_history.len() == 1
                && c.source_branch(i)
                && !c.differential(i);
            if restart_current && !resistive.get_or_init(|| c.resistively_loaded_branches())[i] {
                continue;
            }
            let delta = last[i] - self.x[i];
            let prior = self.x[i] - old.x[i];
            // Midpoint limiting and Trap ringing share the same two
            // increments. Record a necessary condition while they are hot.
            let turned = opposite_signs(delta, prior);
            let mut coupled = false;
            if let Some(plan) = &mut screen {
                if i < plan.floors.len() {
                    let j = plan.plate[i];
                    coupled = j != i && last[j] != first[j];
                    plan.candidates[i] = if coupled {
                        // Both increments must exceed the full state tolerance,
                        // which includes at least these two positive terms.
                        let tol = plan.floors[i] + self.config.rtol * self.x[i].abs();
                        (turned & (delta.abs() > tol) & (prior.abs() > tol)) as u8 * COUPLED_TURN
                    } else {
                        turn_candidate(delta, plan.floors[i], turned, self.accepted.qdot[i], fe[i])
                    };
                }
            }
            let change = delta / h - prior / prev_h;
            let correction = 0.25 * h * (h / (h + prev_h)) * change;
            if restart_current && correction == 0. {
                // Keep the chord's original signed zero.
                continue;
            }
            // A quadratic with a midpoint correction larger than |Δx|/4
            // invents a turning point. Preserve real extrema when the
            // endpoint rates reverse or another plate drives the row.
            let limit = 0.25 * delta.abs();
            let settling = || {
                if self.config.method == Method::SpiceTrap
                    && (c.diffusion_row(i) || (self.config.adaptive && c.diffusion_branch(i)))
                {
                    return true;
                }
                if !self.config.adaptive {
                    return false;
                }
                if c.differential(i) {
                    // A rate reversal below the ringing detector's
                    // state resolution cannot justify a large dense peak.
                    return !c.coupled_charge(i, first, last)
                        && (!opposed(qdot[i], -fe[i])
                            || delta.abs() <= c.storage_state_atol(i, self.config.atol));
                }
                // An ammeter can see the same collapse of slope as
                // the capacitor when the forcing is steady.
                c.source_branch(i) && *steady.get_or_init(|| c.autonomous_after(self.time))
            };
            *v -= if correction.abs() > limit && (damping || (!turned && !coupled && settling())) {
                correction.clamp(-limit, limit)
            } else {
                correction
            };
        }
        Ok(())
    }
    pub(crate) fn prepare_adjoint_replay(&mut self) -> Result<()> {
        let matched = self.matches_accepted();
        self.circuit.disable_adjoint_bypass()?;
        self.circuit.clear_stage_tangent();
        self.config.chord_depth = 1;
        self.circuit.chord_depth = 1;
        if matched && !self.matches_accepted() {
            // Private native arenas have new ownership, but the same DAE.
            let initial_dc = self.accepted.initial_dc;
            self.accepted = Accepted::sample(&self.circuit, self.time, self.x.clone())?;
            self.accepted.initial_dc = initial_dc;
        }
        Ok(())
    }

    // Evaluate exactly one accepted stencil for frozen-grid verification.
    // The usual trial builds both TR-BDF2 stages and the endpoint F/Q.
    // Gear/SpiceTrap restarts are Euler without BE's ramp correction.
    pub(crate) fn frozen_adjoint_step(&mut self, end: f64, method: Method) -> Result<DenseStep> {
        if self.config.white_noise_seed.is_some() || self.config.tral.is_some() {
            return Err(error("frozen grid requires deterministic exact stages"));
        }
        let restart = method == Method::BackwardEuler
            && matches!(self.config.method, Method::Gear2 | Method::SpiceTrap);
        let kind = if restart { self.config.method } else { method };
        let trial = self
            .trial(end, kind, restart, false, &[])
            .map_err(|e| e.cause)?;
        if trial.method != method || trial.source_jump {
            return Err(error(
                "incompatible frozen integration stencil or source jump",
            ));
        }
        let step = DenseStep {
            start: self.time,
            end,
            method,
            first: trial.first,
            stage: trial.stage,
            middle: trial.middle,
            last: trial.last.into(),
        };
        self.controller.previous = Some(ChargeSample {
            time: self.time,
            x: step.first.clone(),
            q: self.accepted.q.clone(),
        });
        self.time = end;
        self.x = step.last.clone();
        let endpoint = &mut self.scratch.endpoint;
        self.accepted = Accepted {
            initial_dc: false,
            startup_dc: None,
            bound_step: endpoint.bound_step,
            native: endpoint.native.take(),
            tral: None,
            truncation: None,
            time: end,
            x: self.x.clone(),
            circuit: self.circuit.clone(),
            q: endpoint.charge.accepted(&mut self.scratch.charge),
            qdot: endpoint.flow.iter().map(|f| -f).collect(),
        };
        Ok(step)
    }

    fn trial(
        &mut self,
        end: f64,
        method: Method,
        force_restart: bool,
        predict: bool,
        device_noise: &[(Node, Node, f64)],
    ) -> std::result::Result<Trial, TrialFailure> {
        let mut scratch = std::mem::take(&mut self.scratch);
        let result = self.trial_with_scratch(
            end,
            method,
            force_restart,
            if predict {
                Prediction::History
            } else {
                Prediction::Off
            },
            device_noise,
            &mut scratch,
        );
        self.scratch = scratch;
        result
    }

    // At a loaded winding, back substitution can recover a zero terminal
    // voltage by cancelling two nonzero flux rates. Retry the same linear
    // projection in translated voltage coordinates y = x + d. With Qd = 0,
    // only the static RHS changes (by Gd), including in differentiated KVL.
    fn project_flux_corner(&self, c: &Circuit, q: &[f64]) -> Result<crate::circuit::JumpSolution> {
        let t = self.time;
        let backend = &self.config.backend;
        let failure = match c.jump_with_current(t, &self.x, q, &[], Default::default(), backend) {
            Ok(right) => return Ok(right),
            Err(e) => e,
        };
        let traits = c.traits();
        if !traits.nl_charge
            || traits.nl_static
            || traits.smooth_src
            || c.nonlinear_nodal_charge()
            || !c.has_inductors()
            || !c.drivers.is_empty()
            || !c.norton_drives.is_empty()
        {
            return Err(failure);
        }
        let (g, storage) = c.transient_jacobians(t, &self.x)?;
        // A unit offset is exactly representable at zero. Only move
        // algebraic winding potentials, never the winding currents.
        let mut shift = vec![0.; q.len()];
        for winding in c.inductor_branches() {
            for &(j, gain) in g.row(winding.0) {
                if gain != 0. && !c.source_branch(j) && !c.differential(j) {
                    shift[j] = 1.;
                }
            }
        }
        if storage.product(&shift).iter().any(|&v| v != 0.) {
            return Err(failure);
        }
        let mut jump = c.jump_with_current(
            t,
            &self.x,
            q,
            &g.product(&shift),
            Default::default(),
            backend,
        )?;
        let right = &mut jump.x;
        for (x, d) in right.iter_mut().zip(shift) {
            *x -= d;
        }
        let flow = c.flow(t, right)?;
        if flow
            .iter()
            .enumerate()
            .any(|(i, f)| !c.differential(i) && f.abs() > c.flow_atol(i))
            || c.charges_at(t, right)? != q
        {
            return Err(failure);
        }
        Ok(jump)
    }

    fn trial_with_scratch(
        &self,
        end: f64,
        method: Method,
        force_restart: bool,
        prediction: Prediction,
        device_noise: &[(Node, Node, f64)],
        scratch: &mut TrialScratch,
    ) -> std::result::Result<Trial, TrialFailure> {
        // A rejected trial can leave raw currents from a different method or end time.
        scratch.source.currents.clear();
        let predict = prediction != Prediction::Off;
        let rejected_edge = scratch.rejected_edge.take();
        let _history = Integrate::StageHistory.enter();
        // Release a rejected trial before reduced Newton chooses an LTE
        // buffer. Accepted history and snapshots keep their own references.
        scratch.endpoint.native_truncation = None;
        if matches!(
            scratch.endpoint.charge,
            crate::circuit::EndpointCharge::Merged(_)
        ) {
            scratch.endpoint.charge = Default::default();
        }
        let t = self.time;
        let h = end - t;
        let incoming = self.circuit.before_source_jump(t, end);
        let source_jump = incoming.is_some();
        // Both views hold each PWL at its own incoming limit. A PWL
        // wrap alone does not force an event projection at the stop.
        let incoming = incoming.or_else(|| self.circuit.before_pwl_jump(t..end, end));
        let c = incoming
            .as_ref()
            .filter(|left| {
                !self.adaptive_analog() || !self.circuit.derivative_drive_step(left, end, &self.x)
            })
            .unwrap_or(&self.circuit);
        // Average the two endpoint partitions only in the startup solve.
        // The accepted endpoint and all later steps use the ordinary law.
        let startup = self.meyer_start_seed().map(|seed| c.meyer_start(seed));
        let cell = self.controller.noise_cell.as_ref();
        let mut max_c_igid_squared = cell.map_or(0., |c| c.max_c2);
        // An auxiliary solve can end at the same time as the adopted step
        // (Euler refinement), or round to it even for a midpoint. An
        // intermediate stage enters the accepted endpoint, unlike an
        // auxiliary one that only serves LTE control and dense output.
        enum StageRole {
            Auxiliary,
            Intermediate,
            Endpoint,
        }
        use StageRole::{Auxiliary, Endpoint, Intermediate};
        let recording = self.flight_record.enabled() || scratch.storage_failure.is_some();
        let ledger = scratch.ledger.as_deref();
        let defects = &mut scratch.charge_defects;
        if let Some(book) = ledger {
            defects.resize(book.rows.len(), [0.; 2]);
        }
        let mut final_k = None;
        let final_history = &mut scratch.defect_history;
        let sample = self.current_sample()?;
        let mut recovered_rows = std::collections::BTreeSet::new();
        let mut stage = |role,
                         time,
                         base: &[f64],
                         prediction: Option<&[f64]>,
                         k,
                         history: &mut [f64],
                         weight: f64,
                         factors: &mut Option<_>| {
            c.feedthrough_history(time, k, history);
            let mut project = |rhs: &mut [f64], current: &[f64]| {
                // A floating group's summed KCL replaces one physical RHS.
                // Save the individual plate equation before that projection.
                if let Some(book) = ledger.filter(|_| !matches!(role, Auxiliary)) {
                    let slot = usize::from(matches!(role, Endpoint));
                    for (row, r) in book.rows.iter().zip(defects.iter_mut()) {
                        r[slot] = rhs[row.node.0];
                    }
                }
                c.project_floating_history(rhs, current);
            };
            if let Some(cell) = cell {
                for (row, (rhs, &i)) in history.iter_mut().zip(cell.current.iter()).enumerate() {
                    // Trap integrates both endpoint currents on storage rows.
                    // Algebraic rows need only the held current. Carrying the
                    // old residual can put roundoff on a zero-voltage clamp
                    // and create incompatible charge at the next cell.
                    if c.has_charge_storage(row) {
                        *rhs += weight * i;
                    } else {
                        *rhs = i;
                    }
                }
                project(history, &cell.current);
            } else if matches!(method, Method::SpiceTrap | Method::Gear2)
                && self.config.noise_seed().is_some()
            {
                // F_end + k Q_end = history + k ΔQ_noise. Keep the injected
                // currents separate from kQ until the summed KCL is known.
                let mut noise = c.projects_floating_kcl().then(|| {
                    scratch.noise.clear();
                    scratch.noise.resize(history.len(), 0.);
                    scratch.noise.as_mut_slice()
                });
                max_c_igid_squared = c.add_white_noise(
                    &self.config,
                    t..end,
                    &self.x,
                    device_noise,
                    k,
                    noise.as_deref_mut().unwrap_or(history),
                )?;
                if let Some(noise) = noise {
                    for (b, i) in history.iter_mut().zip(noise.iter()) {
                        *b += i;
                    }
                    project(history, noise);
                } else {
                    project(history, &[]);
                }
            } else {
                project(history, &[]);
            }
            // A noise cell replaces the RHS of algebraic rows, so add this last.
            if self.config.adaptive && matches!(role, Auxiliary) {
                for channel in c.channels.iter() {
                    channel.correct_midpoint_rhs(time, end, history);
                }
            }
            let phase =
                startup
                    .as_ref()
                    .unwrap_or(c)
                    .phase_stage(time - t, k, &self.accepted.q, history);
            if (recording || ledger.is_some()) && matches!(role, Endpoint) {
                final_k = Some(k);
                if recording {
                    refill(final_history, history.iter().copied());
                }
            }
            let (circuit, guess) = match &startup {
                Some(circuit) => (circuit, self.x.as_ref()),
                None => (c, prediction.unwrap_or(base)),
            };
            let _newton = Integrate::Newton.enter();
            let circuit = phase.as_ref().unwrap_or(circuit);
            let shifted = method == Method::SpiceTrap
                && matches!(role, Endpoint)
                && self.config.noise_seed().is_none()
                && circuit.shift_rc_history(
                    &self.x,
                    (weight == 2.).then_some(&sample.qdot),
                    history,
                );
            let (mut state, mut report) = circuit
                .factored_stage(time, guess, k, history, &self.config.backend, factors)
                .or_else(|failure| {
                    // Once the edge is isolated, a memoryless MOS branch can
                    // end at a fold. A shorter step cannot extend that branch.
                    // Freeze the drives at this stage for a new Newton seed.
                    // Re-solve with the original history, including any load
                    // charge, before exposing a candidate to the LTE tests.
                    // A predictor failure first goes back to the ordinary
                    // accepted-bias retry of this same interval.
                    if prediction.is_some()
                        || !self.adaptive_analog()
                        || h > self.behavioral_step_resolution()
                        || !matches!(&failure.cause, crate::api::AmsError::ProtocolViolation(msg) if msg == "Newton iteration limit")
                    {
                        return Err(failure);
                    }
                    let Some(rows) = circuit.fold_rows(&failure) else {
                        return Err(failure);
                    };
                    let Ok((_, Some(equilibrium))) = circuit.frozen_dc_recapture(time, base, &self.config.backend) else {
                        return Err(failure);
                    };
                    let mut seed = base.to_vec();
                    for &i in &rows {
                        seed[i] = equilibrium[i];
                    }
                    *factors = None;
                    let solution = circuit.factored_stage(time, &seed, k, history, &self.config.backend, factors)?;
                    recovered_rows.extend(rows);
                    Ok(solution)
                })
                .map_err(|failure| TrialFailure::newton(time, prediction.is_some(), failure))?;
            if shifted {
                for (value, old) in state.iter_mut().zip(self.x.iter()) {
                    *value += old;
                }
            }
            if phase.is_some() {
                // Endpoint rates and diagnostics use the unscaled DAE.
                report.discard_balance();
            }
            Ok::<_, TrialFailure>((state, report))
        };
        // A synchronized retry can switch from an affine accepted endpoint
        // to the native charge law. The resulting fixed charge offset cannot
        // shrink with h. Re-evaluate the origin for this trial only, including
        // the embedded Euler half step, without changing accepted history.
        let repaired = if std::mem::take(&mut scratch.repair_origin) {
            retry_exact_charge(c, &sample.native, t, &self.x, &sample.q)?
        } else {
            None
        };
        let q = repaired.as_deref().unwrap_or(&sample.q);
        let linear_charge = match &mut scratch.linear_charge {
            Some((topology, plan)) if Arc::ptr_eq(topology, &c.topology) => plan.as_ref(),
            cache => cache
                .insert((c.topology.clone(), SparseLinearCharge::new(c, t, &self.x)?))
                .1
                .as_ref(),
        };
        // Project the incoming DC or left-limit state at fixed charge. The
        // outgoing current or voltage belongs in TR history and dense output,
        // including the chord used for a Trap/Gear Euler restart. A noise
        // cell already projects with its held current when it freezes.
        // A structural charge row in an OSDI model need not be invertible
        // at the accepted bias. Trap/Gear restart with Euler and do not need
        // a nonlinear charge projection to construct their history.
        // A PWL reset can supply an impulse of charge to a MOS gate.
        // In that case let the first finite step resolve the jump, without
        // imposing the incoming charge at the new source voltage.
        let outgoing = c.after_pwl_jump(t).filter(|_| {
            !(self.defer_clock_projection
                || c.nonlinear_nodal_charge() && c.pwl_reset_drives_charge(t))
        });
        let trap_currents = self.config.method == Method::SpiceTrap && self.adaptive_analog();
        let (exp_corner, project_exp) = if trap_currents {
            c.exp_projection(t)
        } else {
            (false, false)
        };
        let corner = outgoing.is_some()
            || exp_corner
            || (self.at_initial_dc() && c.initial_source_jump())
            // Like an independent PWL, a continuous behavioral source can
            // change a capacitor current or winding voltage on the outgoing
            // segment without a switch event at the incoming endpoint.
            || c.prescribed_slope_corner(t) && c.needs_slope_projection()
            // A fixed TR stage also needs the outgoing L di/dt after a
            // current corner, both in its history and in the dense step.
            || (self.config.adaptive || (method == Method::TrBdf2 && c.has_inductors()))
                && c.active_spans().is_none()
                && c.storage_source_corner(t, self.config.adaptive)
                && (matches!(method, Method::BackwardEuler | Method::TrBdf2)
                    || !c.nonlinear_nodal_charge()
                    // A current ramp fixes the outgoing winding voltage
                    // even if another node stores nonlinear charge.
                    || (self.at_initial_dc() && c.initial_winding_corner()));
        // A SPICE voltage clamp replaces KCL only during DC. Keep the
        // published DC point, but start the outgoing polynomial and history
        // on the unconstrained manifold, even on a fixed mesh.
        let release_ic = self.releasing_ic();
        let mut floating_group = false;
        let mut probe_rates = None;
        let (mut first, qdot) = if startup.is_none() && cell.is_none() && (release_ic || corner) {
            // The projected right limit seeds both this dense step and the
            // previous sample used by the next Trap/Gear midpoint.
            let c = outgoing.as_ref().unwrap_or(c);
            let jump = if corner
                && !release_ic
                && t > 0.
                && method == Method::SpiceTrap
                && !self.mx_step_policy()
            {
                self.project_flux_corner(c, q)?
            } else {
                let project = |target: &[f64]| {
                    c.jump_with_current(
                        t,
                        &self.x,
                        target,
                        &[],
                        JumpConstraints {
                            // Further cutbacks cannot correct a common-mode
                            // error in the algebraic limit at fixed charge.
                            refine_return: rejected_edge.is_some() && corner,
                            ..Default::default()
                        },
                        &self.config.backend,
                    )
                };
                match project(q) {
                    Err(e)
                        if !release_ic
                            && c.tral.is_some()
                            && !crate::circuit::is_fatal_osdi_error(&e) =>
                    {
                        let charge = retry_exact_charge(c, &sample.native, t, &self.x, q);
                        let Some(exact) = charge? else {
                            return Err(e.into());
                        };
                        project(&exact)?
                    }
                    result => result?,
                }
            };
            floating_group = jump.floating_group;
            self.circuit.check_terminal_rates(jump.rates.as_deref())?;
            probe_rates = jump.rates;
            let right = jump.x;
            let rate = negative(c.flow(t, &right)?);
            c.native_restore(&sample.native)?;
            // The cell tape tracks projections by pointer identity. Preserve
            // the original point for a clamp that already satisfies KCL.
            let first = if !corner && right == *self.x {
                self.x.clone()
            } else {
                right.into()
            };
            (first, rate)
        } else {
            (self.x.clone(), sample.qdot.clone())
        };
        let spice = method == Method::SpiceTrap;
        // White-noise increments prescribe the mean of both endpoint
        // currents, so even a clamp needs the previous injected current.
        let wiener = cell.is_none() && self.config.noise_seed().is_some();
        // Driven bridges replay the accepted waveform bit for bit. Preserve
        // their in-tolerance roundoff, including on the digital supply.
        let replay = c.needs_bridge_replay() && !c.traits().osdi;
        // Fill the whole flat RHS in one pass. Only non-storage rows can
        // need the KCL correction, even when a storage charge is exactly zero.
        // A floating KCL sum can include an algebraic source terminal.
        // Its roundoff residual is not an injection into the weak return.
        let projected_tr = method == Method::TrBdf2 && c.projects_floating_kcl();
        let algebraic = if (spice || projected_tr) && !wiener {
            let cache = &mut scratch.algebraic;
            let (_, rows) = match cache {
                Some(entry) if Arc::ptr_eq(&entry.0, &c.topology) => entry,
                _ => cache.insert((
                    c.topology.clone(),
                    (0..q.len()).map(|i| !c.trap_storage(i)).collect(),
                )),
            };
            rows.as_slice()
        } else {
            &[]
        };
        // Preserve signed zeros and the driven bridge replay correction.
        let trap_row = |i: usize, k: f64| {
            let (v, d) = (q[i], qdot[i]);
            if (algebraic[i] & (v == 0.) & (d != 0.))
                && !(replay
                    && !c.independent_storage_row(i)
                    && d.abs() <= c.flow_atol(i).min(1e-12))
            {
                0.
            } else {
                k * v + d
            }
        };
        let trap_history = |buffer: &mut Vec<f64>, k: f64| {
            buffer.resize(q.len(), 0.);
            if let Some(spans) = c.active_spans() {
                for span in spans {
                    for i in span.clone() {
                        buffer[i] = if algebraic.is_empty() {
                            k * q[i] + qdot[i]
                        } else {
                            trap_row(i, k)
                        };
                    }
                }
                return Ok(());
            }
            // Two full chunks (4096 rows) start the second lane. Each row
            // retains its scalar multiply and add, including signed zeros.
            crate::linear::parallel_chunks(
                buffer,
                CHUNK_ROWS,
                self.config.osdi_workers,
                |base, rows| {
                    if algebraic.is_empty() {
                        let end = base + rows.len();
                        for ((dst, &v), &d) in
                            rows.iter_mut().zip(&q[base..end]).zip(&qdot[base..end])
                        {
                            *dst = k * v + d;
                        }
                    } else {
                        for (offset, dst) in rows.iter_mut().enumerate() {
                            *dst = trap_row(base + offset, k);
                        }
                    }
                },
            )
        };
        let mut tr = |role, frac: f64| {
            let k = 2. / (h * frac);
            trap_history(&mut scratch.history, k)?;
            let hist = &mut scratch.history;
            stage(role, t + h * frac, &first, None, k, hist, 2., &mut None)
        };
        let history = self.controller.previous.as_ref();
        // A corner invalidates the preceding launch slope. A forced Euler
        // retry only discards it from the integration stencil.
        let segment_history = history.filter(|_| !c.is_corner(t));
        let previous = segment_history.filter(|_| !force_restart);
        // A ringing retry can restart the integration stencil without
        // clearing the controller. Discard that slope for BDF prediction,
        // but preserve the original seed on replay and other methods.
        let predictor_history = if self.bdf_predictor() {
            previous
        } else {
            history
        };
        let mut restart = matches!(method, Method::SpiceTrap | Method::Gear2) && previous.is_none();
        let adaptive_trap_start = restart
            && spice
            && self.config.adaptive
            && self.config.min_step < self.config.max_step
            && self.config.noise_seed().is_none();
        let switched = adaptive_trap_start && !c.switches.is_empty();
        let at_floor = end <= t + self.step_floor();
        let charge_control = self.charge_truncation(method) && self.config.adaptive;
        let midpoint_history = previous
            .filter(|_| method == Method::Gear2 || (method == Method::SpiceTrap && charge_control));
        let mut start_storage = if charge_control {
            Some(match &sample.truncation {
                Some(q) => q.clone(),
                // With linear built-in storage at the accepted bias the
                // MNA charge is already the complete truncation sample.
                None if !c.traits().osdi
                    && !c.traits().nl_charge
                    && Arc::ptr_eq(&first, &sample.x) =>
                {
                    sample.q.clone()
                }
                None => {
                    let q = c.truncation_charges(t, &first)?;
                    c.native_restore(&sample.native)?;
                    q
                }
            })
        } else {
            None
        };
        let with_history = charge_control
            && self.controller.charge_history.len() == 2
            && sample.truncation.is_some();
        // A linear conductance ramp into a resistive load produces a curved
        // pad voltage even with no stored charge. Trap/Gear use a chord on
        // restart, so probe its midpoint before solving the full step.
        let logic_pads = c.drivers.iter().filter_map(|d| {
            let [up, down] = d.slopes(t);
            (up + down != 0.).then_some(d.pad)
        });
        // A Norton stamp can bend the voltage at either terminal as G
        // changes, even when J falls in exact proportion to G.
        let norton_pads = c
            .norton_ports()
            .iter()
            .zip(c.norton_drives.iter())
            .filter(|(_, drive)| drive.slopes(t).0 != 0.)
            .flat_map(|(port, _)| [port.node, port.return_node]);
        let ramp_pads = logic_pads
            .chain(norton_pads)
            .filter(|&pad| pad != crate::GROUND && !c.differential(pad.0))
            .map(|pad| pad.0);
        let isolated = self.adaptive_analog() && h <= self.behavioral_step_resolution();
        let isolated_stage = isolated && matches!(method, Method::BackwardEuler | Method::TrBdf2);
        let probe_diode = isolated && self.control_diode_current() && c.has_behavioral_sources();
        let mut probe_mid = None;
        let mut refined_charge = None;
        let mut startup_samples = None;
        let mut sampled_midpoint = false;
        let mut dense_rate = None;
        let mut observed_stage = None;
        let mut corrected_ramp = false;
        let (m, mut mid, mut last, report) = match method {
            Method::TrBdf2 => {
                let k = 2. / (GAMMA * h);
                let tm = t + h * GAMMA;
                trap_history(&mut scratch.history, k)?;
                let history = scratch.history.as_mut_slice();
                let mut factors = None;
                let guess = predictor_history
                    .filter(|_| predict && charge_control)
                    .map(|old| self.predict(old, GAMMA * h, &mut scratch.bias));
                // Across steps, bound the predictor excursion. Newton checks
                // the exact k bits and saved CSC even on a clipped ladder step.
                if c.chord_depth > 1
                    && self.ladder_tr_bdf2()
                    && predict
                    && !release_ic
                    && !corner
                    && c.factor_reusable(t, tm)
                {
                    c.arm_stage_tangent_if(|| {
                        guess.is_none_or(|x| {
                            x.iter()
                                .zip(first.iter())
                                .all(|(a, b)| (a - b).abs() <= 0.01)
                        })
                    });
                }
                let (mid, report) = stage(
                    Intermediate,
                    tm,
                    &first,
                    guess,
                    k,
                    history,
                    2.,
                    &mut factors,
                )?;
                if self.config.adaptive && c.channels.iter().any(|p| p.needs_delay_resolution()) {
                    // The stage has added its noise and feedthrough terms.
                    let mut rhs = history.to_vec();
                    let mut corrected = false;
                    for channel in c.channels.iter() {
                        corrected |= channel.correct_midpoint_rhs(tm, end, &mut rhs);
                    }
                    observed_stage = corrected.then_some((tm, k, rhs));
                }
                if factors.is_some() && (c.traits().nonlinear() || !c.factor_reusable(tm, end)) {
                    factors = None;
                }
                let weight = 1. / (GAMMA * (2. - GAMMA));
                sampled_midpoint = c.traits().osdi && self.config.adaptive && !with_history;
                let combine = |i: usize, m| k * (q[i] + weight * (m - q[i]));
                if ledger.is_some() {
                    // Retain the actual TR sample before the BDF fold.
                    // Inverting the rounded history loses the defect itself.
                    let qm = &mut scratch.mid_charge;
                    qm.resize(history.len(), 0.);
                    if let Some(plan) = linear_charge {
                        plan.map_into(&mid, qm, -0., |_, m| m)?;
                        c.flow_into(tm, &mid, &mut scratch.residual)?;
                    } else {
                        c.stage_history(
                            tm,
                            &mid,
                            report,
                            qm,
                            Some(&mut scratch.residual),
                            |_, m| m,
                        )?;
                    }
                    for (i, dst) in history.iter_mut().enumerate() {
                        *dst = combine(i, qm[i]);
                    }
                } else if let Some(plan) = linear_charge {
                    // Both samples are -0 on an empty row. Their difference
                    // is +0, as is the sum before multiplication by k.
                    plan.map_into(&mid, history, k * 0., combine)?;
                } else {
                    c.stage_history(
                        tm,
                        &mid,
                        report,
                        history,
                        sampled_midpoint.then_some(&mut scratch.residual),
                        combine,
                    )?;
                }
                // Use the converged TR stage as the newest sample. The
                // outgoing segment needs just one prior accepted interval.
                let quadratic = previous
                    .filter(|_| predict && self.bdf_predictor())
                    .is_some_and(|old| {
                        self.quadratic_predictor(
                            [&mid, &first, &old.x],
                            end - tm,
                            tm - t,
                            t - old.time,
                            &mut scratch.bias,
                        )
                    });
                if !quadratic && predict && charge_control {
                    c.extrapolate_into(&mid, &first, (1. - GAMMA) / GAMMA, &mut scratch.bias);
                }
                let reuse = c.chord_depth > 1 && predict && c.factor_reusable(tm, end);
                if reuse && charge_control {
                    self.stage_two_seed(&mid, &mut scratch.bias);
                }
                let guess =
                    (quadratic || (predict && charge_control)).then_some(scratch.bias.as_slice());
                // Both stages use exactly the same k. On the native path
                // let Newton check the saved stamp and actual correction:
                // a large drive excursion alone need not change the tangent.
                // Keep the conservative radius for arbitrary device laws
                // that may change slope with time, and retry failures cold.
                if reuse
                    && (c.pure_osdi_transient()
                        || guess
                            .is_none_or(|x| x.iter().zip(&mid).all(|(a, b)| (a - b).abs() <= 0.01)))
                {
                    c.arm_stage_tangent();
                }
                let (last, report) =
                    stage(Endpoint, end, &mid, guess, k, history, 1., &mut factors)?;
                (GAMMA, mid, last, report)
            }
            Method::SpiceTrap | Method::Gear2 => {
                // A chord cannot distinguish a diode voltage jump from a
                // smooth ramp. Sample the circuit at the edge resolution.
                if probe_diode
                    || (restart
                        && self.config.adaptive
                        && self.config.noise_seed().is_none()
                        && ramp_pads.clone().next().is_some())
                {
                    probe_mid = Some(c.midpoint_state(tr(Auxiliary, 0.5)?));
                    c.native_restore(&sample.native)?;
                }
                // At the mesh floor, Trap integrates the dense current chord
                // exactly. Use it for a linear discharge only if it does not
                // overshoot. For h > 2*tau retain the damped Euler restart.
                let mut trap = None;
                if switched && at_floor && !force_restart && !c.traits().nonlinear() {
                    let (candidate, report) = tr(Endpoint, 1.)?;
                    c.flow_into(end, &candidate, &mut scratch.residual)?;
                    let flow = &scratch.residual.r;
                    let mut decaying = false;
                    let monotone = (0..c.physical_unknowns())
                        .filter(|&i| c.has_charge_storage(i))
                        .all(|i| {
                            let tol = c.flow_atol(i);
                            decaying |= qdot[i].abs() > flow[i].abs() + tol;
                            flow[i].abs() <= tol
                                || (!opposed(qdot[i], -flow[i]) && flow[i].abs() <= qdot[i].abs())
                        });
                    if decaying && monotone {
                        restart = false;
                        trap = Some((candidate, report));
                    } else {
                        c.recycle_solution(candidate);
                    }
                }
                let (last, report) = match trap {
                    Some(step) => step,
                    None => {
                        let predicted = predictor_history.filter(|_| {
                            !release_ic && predict && (charge_control || method == Method::Gear2)
                        });
                        let fused = predicted.filter(|_| {
                            prediction == Prediction::History
                                && !restart
                                && cell.is_none()
                                && c.pure_osdi_transient()
                                && match c.reduced_preset {
                                    Some(crate::ReducedPreset::Ax) => {
                                        self.config.method == Method::SpiceTrap
                                            && self.reduced_step_control()
                                    }
                                    Some(crate::ReducedPreset::Mx { .. }) => {
                                        self.mx_adaptive_trap()
                                    }
                                    None => false,
                                }
                        });
                        let parallel = predicted.filter(|_| {
                            !restart
                                && prediction == Prediction::History
                                && self.config.osdi_workers > 1
                                && if fused.is_some() {
                                    (!spice || !algebraic.is_empty()) && q.len() >= 2 * CHUNK_ROWS
                                } else {
                                    spice
                                        && !algebraic.is_empty()
                                        && !c.traits().osdi
                                        && !self.bdf_predictor()
                                        && self.config.reduced_newton
                                        && q.len() >= 8 * CHUNK_ROWS
                                }
                        });
                        let (k, history) = if let Some(old) = parallel.filter(|_| !spice) {
                            let (k, back) = gear_coefficients(h, t - old.time);
                            self.prepare_parallel_history(
                                old,
                                h,
                                true,
                                (&mut scratch.history, &mut scratch.bias),
                                &mut scratch.prediction_ranges,
                                |i| k * q[i] + back * (q[i] - old.q[i]),
                            )?;
                            (k, scratch.history.as_mut_slice())
                        } else if let Some(old) = parallel {
                            let k = 2. / h;
                            self.prepare_parallel_history(
                                old,
                                h,
                                fused.is_some(),
                                (&mut scratch.history, &mut scratch.bias),
                                &mut scratch.prediction_ranges,
                                |i| trap_row(i, k),
                            )?;
                            (k, scratch.history.as_mut_slice())
                        } else if let Some(old) = fused {
                            let buffers = (&mut scratch.history, &mut scratch.bias);
                            let k = if spice {
                                self.prepare_mx_trap(old, h, q, &qdot, algebraic, buffers)
                            } else {
                                self.prepare_mx_gear(old, h, q, buffers)
                            };
                            (k, scratch.history.as_mut_slice())
                        } else if let Some(old) = previous.filter(|_| method == Method::Gear2) {
                            let (k, back) = gear_coefficients(h, t - old.time);
                            (
                                k,
                                c.fill_active(&mut scratch.history, |i| {
                                    k * q[i] + back * (q[i] - old.q[i])
                                }),
                            )
                        } else if restart {
                            (1. / h, c.fill_active(&mut scratch.history, |i| q[i] / h))
                        } else {
                            let k = 2. / h;
                            trap_history(&mut scratch.history, k)?;
                            (k, scratch.history.as_mut_slice())
                        };
                        let guess = if prediction == Prediction::LteRetry
                            || fused.is_some()
                            || parallel.is_some()
                        {
                            Some(scratch.bias.as_slice())
                        } else {
                            predicted.map(|old| self.predict(old, h, &mut scratch.bias))
                        };
                        // With no extrapolation the accepted bias is the seed.
                        // Newton still checks k and the complete saved CSC stamp.
                        if c.chord_depth > 1
                            && predict
                            && !restart
                            && !release_ic
                            && c.factor_reusable(t, end)
                        {
                            c.arm_stage_tangent_if(|| {
                                guess.is_none_or(|x| {
                                    x.iter()
                                        .zip(self.x.iter())
                                        .all(|(a, b)| (a - b).abs() <= 0.01)
                                })
                            });
                        }
                        if restart {
                            if let Some(capture) = &c.forensics {
                                capture.method(Method::BackwardEuler);
                            }
                        }
                        stage(
                            Endpoint,
                            end,
                            if release_ic { &first } else { &self.x },
                            guess,
                            k,
                            history,
                            if spice && !restart { 2. } else { 1. },
                            &mut None,
                        )?
                    }
                };
                // The resistance pivot of an ideal branch switch can give
                // an impulse at the jump. On an unresolved Euler step the
                // branch unknown is the average current transferring that
                // charge. Hold it across the chord, leaving the jump state
                // and all capacitor voltages intact. Recheck the resulting
                // terminal flows, including all other paths, below.
                if switched && at_floor && restart && !c.traits().nonlinear() {
                    let mut held = false;
                    for row in c.clamped_switch_currents() {
                        if first[row.0].abs() > 2. * last[row.0].abs() {
                            Arc::make_mut(&mut first)[row.0] = last[row.0];
                            held = true;
                        }
                    }
                    if held {
                        dense_rate = Some(negative(c.flow(t, &first)?));
                    }
                }
                let mut mid = std::mem::take(&mut scratch.chord);
                if midpoint_history.is_some() {
                    // Form the chord together with its curvature correction,
                    // after recovering any prescribed plate currents.
                    mid.resize(last.len(), 0.);
                } else {
                    refill(
                        &mut mid,
                        first.iter().zip(&last).map(|(a, b)| 0.5 * (a + b)),
                    );
                }
                (0.5, mid, last, report)
            }
            Method::Trapezoidal => {
                let mid = c.midpoint_state(tr(Auxiliary, 0.5)?);
                if c.stateful() || c.tral.is_some() {
                    if self.config.adaptive {
                        c.flow_into(t + 0.5 * h, &mid, &mut scratch.residual)?;
                        sampled_midpoint = true;
                    }
                    c.native_restore(&sample.native)?;
                }
                let (last, report) = tr(Endpoint, 1.)?;
                (0.5, mid, last, report)
            }
            Method::BackwardEuler => {
                let tm = t + 0.5 * h;
                let half = if self.config.adaptive && startup.is_some() {
                    // Sample the same averaged Meyer law at three step sizes.
                    // Keep the accepted endpoint on the original full step.
                    let mut probe = |n: f64| -> std::result::Result<_, TrialFailure> {
                        let time = t + h / n;
                        let history = c.fill_active(&mut scratch.history, |i| n * q[i] / h);
                        let solved =
                            stage(Auxiliary, time, &first, None, n / h, history, 1., &mut None)?;
                        let x = c.midpoint_state(solved);
                        let charge = c.charges_at(time, &x)?;
                        c.native_restore(&sample.native)?;
                        Ok((x, charge))
                    };
                    let (quarter, quarter_charge) = probe(4.)?;
                    let (mid, half_charge) = probe(2.)?;
                    startup_samples = Some((quarter, quarter_charge, half_charge));
                    Some(mid)
                } else if self.config.adaptive && (c.stateful() || c.tral.is_some()) {
                    let history = c.fill_active(&mut scratch.history, |i| 2. * q[i] / h);
                    let half = stage(Auxiliary, tm, &first, None, 2. / h, history, 1., &mut None)?;
                    let mid = c.midpoint_state(half);
                    c.flow_into(tm, &mid, &mut scratch.residual)?;
                    sampled_midpoint = true;
                    c.native_restore(&sample.native)?;
                    Some(mid)
                } else {
                    None
                };
                let hist = c.fill_active(&mut scratch.history, |i| q[i] / h);
                // Eligibility is local to both current-source terminals. A
                // pad loading another capacitor still owns the replay mesh.
                let corrected = self.config.adaptive
                    && self.config.noise_seed().is_none()
                    && c.euler_ramp_history(t, end, hist);
                corrected_ramp = corrected;
                let (last, report) =
                    stage(Endpoint, end, &first, None, 1. / h, hist, 1., &mut None)?;
                let mid = if let Some(mid) = half {
                    mid
                } else if self.config.adaptive {
                    let history = c.fill_active(&mut scratch.history, |i| 2. * q[i] / h);
                    if corrected {
                        c.euler_ramp_history(t, tm, history);
                    }
                    let mut factors = None;
                    let half = stage(
                        Auxiliary,
                        tm,
                        &first,
                        None,
                        2. / h,
                        history,
                        1.,
                        &mut factors,
                    )?;
                    if corrected {
                        // Only passive RLC steps get a ramp correction. Both halves
                        // share a matrix, but the second starts with Q(mid) and
                        // integrates only the remaining segment of the ramp.
                        let (mid, mid_report) = half;
                        c.stage_history(tm, &mid, mid_report, history, None, |_, q| 2. * q / h)?;
                        c.euler_ramp_history(tm, end, history);
                        let (fine, fine_report) = stage(
                            Auxiliary,
                            end,
                            &mid,
                            None,
                            2. / h,
                            history,
                            1.,
                            &mut factors,
                        )?;
                        c.stage_history(end, &fine, fine_report, history, None, |_, q| q)?;
                        c.recycle_solution(fine);
                        refined_charge = Some(&*history);
                        mid
                    } else {
                        c.midpoint_state(half)
                    }
                } else {
                    let mut mid = std::mem::take(&mut scratch.chord);
                    refill(
                        &mut mid,
                        first.iter().zip(&last).map(|(a, b)| (a + b) * 0.5),
                    );
                    mid
                };
                (0.5, mid, last, report)
            }
        };
        scratch.stage_iterations = report.iterations;
        let metrics = report.metrics;
        let sampling = Other::EndpointSample.enter();
        let endpoint = &mut scratch.endpoint;
        if let Some(plan) = linear_charge {
            let _copy = Other::EndpointCopy.enter();
            let empty = std::iter::empty::<f64>().sum();
            let charge = endpoint.charge.buffer();
            charge.resize(last.len(), empty);
            plan.map_into(&last, charge, empty, |_, q| q)?;
            // Preserve a sampled midpoint and evaluate every flow row.
            std::mem::swap(&mut endpoint.flow, &mut scratch.residual.r);
            let bound = c.flow_into(end, &last, &mut scratch.residual);
            std::mem::swap(&mut endpoint.flow, &mut scratch.residual.r);
            endpoint.bound_step = bound?;
            endpoint.native = None;
        } else {
            // The UIC solve averaged the initial and final Meyer partitions.
            // Its cached flow is not the outgoing flow of the ordinary law
            // used for the next step's chord and history.
            let mut report = report;
            if startup.is_some() {
                report.discard_balance();
            }
            c.sample_endpoint_into(end, &last, report, charge_control, endpoint)?;
        }
        if let (Some(book), Some(k)) = (ledger, final_k) {
            // Same signed equation as the flight record, before recovery of
            // prescribed currents or replacement by a post-event right limit.
            for (row, [rm, re]) in book.rows.iter().zip(defects) {
                let i = row.node.0;
                if method == Method::TrBdf2 {
                    *rm = scratch.residual.r[i] + (k * scratch.mid_charge[i] - *rm);
                }
                *re = endpoint.flow[i] + (k * endpoint.charge[i] - *re);
            }
        }
        scratch.stage_defect = (0, 0.);
        if let Some(k) = final_k.filter(|_| recording) {
            for (i, ((&flow, &charge), &history)) in endpoint
                .flow
                .iter()
                .zip(&endpoint.charge)
                .zip(&scratch.defect_history)
                .enumerate()
            {
                let flow = if c.bjt_phase_row(i) {
                    (k * h) * flow
                } else {
                    flow
                };
                let scaled_charge = k * charge;
                let rate = scaled_charge - history;
                let defect = (flow + rate).abs();
                scratch.stage_defect = worst_defect(scratch.stage_defect, (i, defect));
                // Coupling can change the row charge even at a stalled pole.
                // Check the balance, allowing for roundoff in kQ - history.
                let Some(reason) = &scratch.storage_failure else {
                    continue;
                };
                if !c.device_storage(i) {
                    continue;
                }
                let tolerance = c.flow_atol(i)
                    + self.config.rtol * flow.abs().max(rate.abs())
                    + f64::EPSILON * scaled_charge.abs();
                if defect > tolerance {
                    return Err(TrialFailure::newton(end, false, reason.clone().into()));
                }
            }
        }
        // Normally the accepted DenseStep has all samples. Preserve the
        // actual one-sided forcing and raw branch currents only when dense
        // output or the ordinary waveform would no longer reproduce them.
        if trap_currents || corrected_ramp || incoming.is_some() || outgoing.is_some() {
            let views = [outgoing.as_ref().unwrap_or(c), c];
            for src in self.source_charge.sources.iter() {
                let mut currents = src.currents(views, t..end, method, [&first, &mid, &last]);
                if corrected_ramp {
                    currents[2] += src.ramp_correction(c, t, end);
                }
                scratch.source.currents.push(currents);
            }
        }
        if trap_currents {
            c.recover_plate_currents(t..end, &first, &mut mid, &mut last, &mut endpoint.flow);
            // An Euler restart gives the average voltage across a nonlinear
            // winding. Seeding Trap with that average makes the error alternate
            // on every following step. Recover the instantaneous voltage at
            // fixed flux, just as for plate currents at fixed charge.
            let project_flux =
                spice && restart && corner && c.winding_voltage_jump(&sample.qdot, &qdot);
            // A corner's incoming endpoint still belongs to the preceding segment.
            if (project_exp || project_flux) && !c.is_corner(end) && incoming.is_none() {
                let right = c.jump_with_current(
                    end,
                    &last,
                    &endpoint.charge,
                    &[],
                    Default::default(),
                    &self.config.backend,
                )?;
                for (i, (&x, y)) in right.x.iter().zip(&mut last).enumerate() {
                    if x != *y {
                        *y = x;
                        mid[i] = 0.5 * (first[i] + x);
                    }
                }
                endpoint.flow.copy_from_slice(&c.flow(end, &last)?);
                endpoint
                    .charge
                    .buffer()
                    .copy_from_slice(&c.charges_at(end, &last)?);
            }
        }
        let mut workers = self.config.osdi_workers;
        let pending = if workers >= 4
            && self.config.reduced_newton
            && self.config.observe_trajectory_hash
            && last.len() >= 2 * CHUNK_ROWS
            && self.controller.charge_history.len() == 2
            && matches!(method, Method::SpiceTrap | Method::Gear2)
        {
            self.trajectory_digest().and_then(|prefix| {
                let _timer = Other::TrajectoryHash.enter();
                if scratch.hash_worker.is_none() {
                    scratch.hash_worker = HashJob::worker();
                }
                let sender = scratch.hash_worker.as_ref()?;
                let state = scratch.solution.sample::<false>(c, &last);
                let (reply, result) = std::sync::mpsc::sync_channel(1);
                sender
                    .send(HashJob {
                        layout: c.evolution.clone(),
                        prefix,
                        time: end,
                        state: state.clone(),
                        reply,
                    })
                    .ok()?;
                workers -= 1;
                Some((state, result))
            })
        } else {
            None
        };
        let qe = &endpoint.charge;
        let fe = &endpoint.flow;
        let truncation =
            charge_control.then(|| endpoint.native_truncation.as_deref().unwrap_or(qe));
        if let Some(plan) = &mut scratch.ringing_rows {
            plan.prepared = false;
        }
        if let Some(old) = midpoint_history {
            // Diffusion can turn with same-sign rates. Use the complete
            // predicate there and on starts without full charge history.
            let screen = (self.config.method == Method::SpiceTrap
                && (method != Method::Gear2 || !self.reduced_step_control())
                && self.config.adaptive
                && self.config.errpreset != ErrPreset::Conservative
                && self.config.noise_seed().is_none()
                && self.controller.charge_history.len() == 2
                && Arc::ptr_eq(&first, &self.x)
                && !self.circuit.has_diffusion())
            .then(|| {
                let plan = RingingRows::get(&mut scratch.ringing_rows, self);
                plan.prepared = true;
                plan
            });
            self.correct_midpoint(
                method,
                old,
                h,
                [&first, &last],
                [&qdot, fe],
                (&mut mid, screen, workers),
            )?;
        }
        // Keep the accepted DAE charge untouched. Only the LTE stencil needs
        // its old affine samples re-evaluated when switching back to true q.
        let repaired_history = if let Some(q0) = &mut start_storage {
            c.repair_tral_history(&self.controller.charge_history, t, &first, q0)?
        } else {
            None
        };
        let tral = c.finish_tral();
        drop(sampling);
        let lte = crate::profiling::Stage::Lte.enter();
        // Estimate the error from a separate solution with the delayed jumps
        // on their chord. The accepted endpoint and dense output keep the
        // physical TR stage.
        let observed = if let Some((time, k, mut rhs)) = observed_stage {
            c.native_restore(&sample.native)?;
            let circuit = startup.as_ref().unwrap_or(c);
            let backend = &self.config.backend;
            let phase = circuit.phase_stage(time - t, k, &self.accepted.q, &mut rhs);
            let solved = phase
                .as_ref()
                .unwrap_or(circuit)
                .factored_stage(time, &mid, k, &rhs, backend, &mut None)
                .map_err(|failure| TrialFailure::newton(time, false, failure))?;
            let x = c.midpoint_state(solved);
            c.flow_into(time, &x, &mut scratch.residual)?;
            c.native_restore(&endpoint.native)?;
            sampled_midpoint = true;
            Some(x)
        } else {
            None
        };
        // BE and native TR-BDF2 use embedded quadrature outside the multistep
        // charge controller. Apply trtol once to acceptance and step growth.
        let budget = self.config.errpreset.budget()
            * if !charge_control && matches!(method, Method::BackwardEuler | Method::TrBdf2) {
                self.config.trtol.unwrap_or(1.)
            } else {
                1.
            };
        let boundary = budget
            * if charge_control {
                1. / detmath::powi(0.9_f64, 2)
            } else {
                1.
            };
        scratch.lte.history_peak = None;
        // A fixed clock bounds source edges but not the settling of a
        // charged switch terminal. Use embedded TR-BDF2 quadrature on
        // those rows alone. Keep the clock step elsewhere.
        let plates: &[usize] = if method == Method::TrBdf2 {
            &self.switch_plates
        } else {
            &[]
        };
        // Native local storage follows the full nodal prefix. Iterate a
        // compact nodal range while retaining the original local indices.
        let active = if plates.is_empty() {
            c.active_rows()
        } else {
            Some(plates)
        };
        let physical = active.map_or(c.physical_unknowns(), <[usize]>::len);
        let row = |i: usize| {
            active.map_or(i, |rows| {
                if i < physical {
                    rows[i]
                } else {
                    i - physical + c.physical_unknowns()
                }
            })
        };
        let mut restart_after_decay = false;
        let mut smooth_mx = false;
        scratch.lte.track_tral =
            method == Method::Gear2 && self.latency_step_policy(c) && tral.is_some();
        let (raw_error, lte_failure) = if !self.config.adaptive && plates.is_empty() {
            (0., None)
        } else {
            let mid = observed.as_ref().unwrap_or(&mid);
            let wm = 1. / (6. * m * (1. - m));
            let we = (2. - 3. * m) / (6. * (1. - m));
            let w0 = 1. - wm - we;
            // Check the integrated Norton charge with the same embedded
            // quadrature as differential rows. The stage current itself
            // is an algebraic output and has no voltage LTE.
            let (first_weight, last_weight) = match method {
                Method::TrBdf2 => {
                    let w = 1. / (2. * (2. - m));
                    (w, 1. - 2. * w)
                }
                Method::BackwardEuler => (0., 1.),
                Method::SpiceTrap | Method::Gear2 if restart => (0., 1.),
                _ => (0.5, 0.5),
            };
            let ports = c
                .port_quadrature_errors(
                    end,
                    [&first, mid, &last],
                    [w0 - first_weight, we - last_weight],
                    self.config.atol,
                    self.config.rtol,
                )
                .map(|(i, score)| (LteKind::Port, i, score));

            // A large accumulated flux can hide a small induced voltage.
            // For an exponential mode the midpoint chord error is at most
            // (h/tau)^2 / 8 of its initial amplitude. On coarser meshes
            // measure the actual bend, including the tail after a ramp.
            let windings = c.loaded_winding_pair().filter(|&(_, tau)| {
                spice
                    && self.adaptive_analog()
                    && tau > 0.
                    && self.config.max_step > tau * detmath::sqrt(8. * self.config.rtol)
            });
            let winding_voltages = windings
                .filter(|_| !restart)
                .into_iter()
                .flat_map(|(pins, _)| pins)
                .map(|Node(i)| {
                    let bend = (mid[i] - 0.5 * (first[i] + last[i])).abs();
                    let tol =
                        self.config.atol + self.config.rtol * first[i].abs().max(last[i].abs());
                    (LteKind::Algebraic, i, bend / tol)
                });
            // The delay history uses linear launch segments. Check their
            // slope by predicting the new endpoint from the preceding
            // segment, even when this algebraic row stores no charge.
            let launches = c.tap_histories().filter_map(|(tap, _)| {
                let prev = segment_history?;
                let i = tap.a.0;
                let predicted = first[i] + (first[i] - prev.x[i]) * (h / (t - prev.time));
                let tol = c.state_atol(i, self.config.atol)
                    + self.config.rtol * first[i].abs().max(last[i].abs());
                Some((LteKind::Algebraic, i, (last[i] - predicted).abs() / tol))
            });
            let native = if let Some(probe) = &mut scratch.current_probe {
                self.native_current_error(probe, end, [&first, &last], &qdot, endpoint)?
            } else {
                None
            };
            // A switch landing is only known to within the time rounding
            // interval. Bound the corresponding charge by |I| * delta_t.
            let pulse_charge = |i, rate: f64| {
                let floor = c.absolute_charge_tolerance(i);
                if floor > 0.
                    && c.has_diffusion()
                    && !c.switches.is_empty()
                    && (c.diffusion_row(i) || (c.source_branch(i) && !c.has_charge_storage(i)))
                {
                    floor.max(8. * f64::EPSILON * t * rate)
                } else {
                    0.
                }
            };
            let stage = probe_mid.as_ref().unwrap_or(mid);
            let jump = (isolated_stage || probe_diode)
                && c.has_behavioral_sources()
                && c.behavioral_jump([(t, &first), (t + m * h, stage), (end, &last)]);
            let junctions = self
                .control_diode_current()
                .then(|| {
                    c.diode_quadrature_errors(
                        &first,
                        &last,
                        self.config.rtol,
                        h,
                        self.config.trtol.unwrap_or(7.),
                        jump.then_some(stage),
                    )
                })
                .into_iter()
                .flatten()
                .map(|(i, score)| (LteKind::Algebraic, i, score));
            // The pre-jump supply chord can cross a different operating
            // region even at vanishing h. Check solved currents instead.
            let supplies = if startup_samples.is_some() {
                None
            } else {
                self.supply_current_error(
                    end,
                    [&first, &last],
                    [&qdot, fe],
                    &mut scratch.supplies,
                    (&mut scratch.bias, &mut scratch.supply_flow),
                )?
            };
            // A memoryless limiter or comparator can have a fast edge even
            // when the driving state is a linear phase ramp. Monitor the
            // area between its dense quadratic and chord over a max step.
            let outputs = (previous.is_some() && self.control_feedback(method))
                .then(|| c.feedback_rows().iter().copied())
                .into_iter()
                .flatten()
                .map(|i| {
                    let bend = (mid[i] - 0.5 * (first[i] + last[i])).abs();
                    let tol = c.interpolation_atol(i, self.config.atol)
                        + self.config.rtol * first[i].abs().max(last[i].abs());
                    (
                        LteKind::Algebraic,
                        i,
                        (2. / 3.) * (h / self.reference_max_step()) * bend / tol,
                    )
                });
            // Bound interpolation error directly: a guard can cross inside
            // one step, irrespective of the integrated charge error.
            let pads = ramp_pads.map(|i| {
                let sample = stage[i];
                let chord = first[i] + m * (last[i] - first[i]);
                let tol = c.state_atol(i, self.config.atol)
                    + self.config.rtol * first[i].abs().max(last[i].abs());
                (LteKind::Algebraic, i, (sample - chord).abs() / tol)
            });
            // Trap and Gear have no independently solved interior stage.
            // Their charge stencil cannot see curvature arriving by delay.
            let arrival =
                if c.has_delay_history() && matches!(method, Method::SpiceTrap | Method::Gear2) {
                    // At equal spacing the BDF2 derivative error is h² y'''/3
                    // versus h² y'''/12 for Trap. Resolve the forcing accordingly.
                    let weight = if method == Method::Gear2 { 4. } else { 1. };
                    c.arrival_error(t, end, self.config.atol, self.config.rtol)
                        .map(|(i, score)| (LteKind::Algebraic, i, weight * score))
                } else {
                    None
                };
            let ports = ports
                .chain(winding_voltages)
                .chain(launches)
                .chain(arrival)
                .chain(junctions)
                .chain(supplies)
                .chain(native)
                .chain(outputs)
                .chain(pads);

            if matches!(method, Method::SpiceTrap | Method::Gear2) || with_history {
                // DD3 estimates Q'''/6 on this nonuniform charge history.
                if let (Some(q), Some(qe), [older, previous]) = (
                    &start_storage,
                    truncation,
                    repaired_history
                        .as_deref()
                        .unwrap_or(&self.controller.charge_history),
                ) {
                    // Both controllers require a complete DD3 stencil. Only
                    // ordinary Trap can relax the charge score below.
                    let smooth_interval = || {
                        !restart
                            && incoming.is_none()
                            && !c.has_diffusion()
                            && c.switches.is_empty()
                            && !self.guards.iter().any(|g| g.invasive)
                            && self.mx_smooth_drive(end)
                            && c.charge_crossings(&first, &last).next().is_none()
                    };
                    smooth_mx = spice
                        && self.mx_adaptive_trap()
                        && matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }))
                        && smooth_interval();
                    let h1 = t - previous.time;
                    let h2 = previous.time - older.time;
                    let (q1, q2) = (&previous.q, &older.q);
                    let score = self.dd3_scorer(method, restart, [h, h1, h2]);
                    // KCL needs the sum of incident charges, but a large DC
                    // charge on one branch must not set the LTE tolerance of
                    // another. Reconstruct each capacitor's own stencil from
                    // the same accepted biases, without extra replay state.
                    let plan = c.history_lte();
                    let split = plan.rows.len();
                    let atol = self.config.atol;
                    let cache = &mut scratch.history_tolerances;
                    if cache
                        .as_ref()
                        .is_some_and(|t| !Arc::ptr_eq(&t.topology, &c.topology))
                    {
                        scratch.accepted_dd3.clear();
                    }
                    let tolerances = match cache {
                        Some(t) if Arc::ptr_eq(&t.topology, &c.topology) && t.atol == atol => t,
                        _ => {
                            let rows: Vec<_> = plan
                                .rows
                                .iter()
                                .map(|&(i, cap)| {
                                    (i, HistoryTolerance::new(c, i, cap, &self.config))
                                })
                                .collect();
                            let caps: Vec<_> = plan
                                .caps
                                .iter()
                                .map(|&(_, _, cap, i)| {
                                    HistoryTolerance::new(c, i, Some(cap), &self.config)
                                })
                                .collect();
                            let electrical = ElectricalStencil::bind(c, plan, &rows, &caps);
                            cache.insert(HistoryTolerances {
                                topology: c.topology.clone(),
                                atol,
                                rows,
                                caps,
                                depletion: c.depletion_rows(),
                                line_rc: c.line_rc_rows(),
                                electrical,
                            })
                        }
                    };
                    let check_depletion =
                        !tolerances.depletion.is_empty() && !restart && self.limit_dc_bias();
                    let check_line = !tolerances.line_rc.is_empty()
                        && !restart
                        && self.limit_dc_bias()
                        && !self.current_driven_bias();
                    let score_row = |i: usize, tol: &HistoryTolerance, d| {
                        let roundoff = c
                            .diode_charge_floor(i, &first, Some((h, q, qe)))
                            .max(c.linear_charge_roundoff(i, &first, &last));
                        // Keep the tight current check through recovery.
                        let reverse = check_depletion
                            && tolerances.depletion.get(&i).is_some_and(|&[p, n]| {
                                [&older.x[..], &previous.x, &first, &last]
                                    .into_iter()
                                    .all(|x| voltage(x, p) < voltage(x, n))
                            });
                        // Once all four port voltages agree within RELTOL,
                        // use the ordinary stored charge budget. The delayed
                        // forcing still has its own midpoint check above.
                        let settled = check_line
                            && tolerances.line_rc.contains(&i)
                            && [qe[i], q1[i], q2[i]]
                                .into_iter()
                                .all(|v| (v - q[i]).abs() <= self.config.rtol * q[i].abs());
                        let storage;
                        let tol = if reverse || settled {
                            storage = HistoryTolerance::new(c, i, None, &self.config);
                            &storage
                        } else {
                            tol
                        };
                        score(i, [qe[i], q[i]], tol, d, roundoff)
                    };
                    // TRAL can repair the start charge alone, without
                    // returning a replacement for the two older samples.
                    let entries = split + plan.caps.len();
                    let cached = self.controller.charge_history.dd3_valid
                        && !restart
                        && repaired_history.is_none()
                        && sample
                            .truncation
                            .as_ref()
                            .is_some_and(|start| Arc::ptr_eq(start, q))
                        && Arc::ptr_eq(&first, &sample.x)
                        && scratch.accepted_dd3.len() == entries;
                    let slots = |range: Range<usize>| {
                        let rows = &tolerances.rows[range.start.min(split)..range.end.min(split)];
                        let caps =
                            range.start.saturating_sub(split)..range.end.saturating_sub(split);
                        let branches = plan.caps[caps.clone()].iter().zip(&tolerances.caps[caps]);
                        (rows.iter(), branches)
                    };
                    let charge = |x: &[f64], p, n, cap: f64| cap * (voltage(x, p) - voltage(x, n));
                    // Use each branch's own plates, including when both
                    // voltages round together and their difference is zero.
                    let plate_roundoff = |p, n, cap: f64| {
                        let peak = |pin| voltage(&first, pin).abs().max(voltage(&last, pin).abs());
                        64. * f64::EPSILON * cap.abs() * (peak(p) + peak(n))
                    };
                    scratch.lte.history_mult = smooth_mx.then_some(MX_CHARGE_TRTOL_MULT);
                    // Select once per trial. Even a chunk straddling the split
                    // can stream both lag slices without per-slot indexing.
                    if let Some(packed) = tolerances.electrical.as_ref().filter(|_| cached) {
                        let storage = |range: Range<usize>| {
                            let lag = &scratch.accepted_dd3[range.clone()];
                            let rows = &packed.rows[range.start.min(split)..range.end.min(split)];
                            let caps = &packed.caps[range.start.saturating_sub(split)
                                ..range.end.saturating_sub(split)];
                            let (row_lag, cap_lag) = lag.split_at(rows.len());
                            rows.iter()
                                .zip(row_lag)
                                .map(|(&(i, reference, resolution), &d)| {
                                    score_row(i, &packed.tolerance(reference, resolution), d)
                                })
                                .chain(caps.iter().zip(cap_lag).map(
                                    |(&(p, n, cap, reference), &d)| {
                                        let row = if p == crate::GROUND { n.0 } else { p.0 };
                                        let pair =
                                            [charge(&last, p, n, cap), charge(&first, p, n, cap)];
                                        score(
                                            row,
                                            pair,
                                            &packed.tolerance(reference, Some(cap.abs() * atol)),
                                            d,
                                            plate_roundoff(p, n, cap),
                                        )
                                    },
                                ))
                        };
                        measure_stencil::<true, _>(
                            &mut scratch.lte,
                            entries,
                            workers,
                            storage,
                            ports,
                            boundary,
                            self.reduced_step_control(),
                        )?
                    } else if cached {
                        let storage = |range: Range<usize>| {
                            let lag = &scratch.accepted_dd3[range.clone()];
                            let (rows, caps) = slots(range);
                            let (row_lag, cap_lag) = lag.split_at(rows.len());
                            rows.zip(row_lag)
                                .map(|(&(i, ref tol), &d)| score_row(i, tol, d))
                                .chain(caps.zip(cap_lag).map(|((&(p, n, cap, row), tol), &d)| {
                                    let pair =
                                        [charge(&last, p, n, cap), charge(&first, p, n, cap)];
                                    score(row, pair, tol, d, plate_roundoff(p, n, cap))
                                }))
                        };
                        measure_stencil::<true, _>(
                            &mut scratch.lte,
                            entries,
                            workers,
                            storage,
                            ports,
                            boundary,
                            self.reduced_step_control(),
                        )?
                    } else {
                        let lag = dd3_lag(restart, h1, h2);
                        let storage = |range| {
                            let (rows, caps) = slots(range);
                            rows.map(|&(i, ref tol)| score_row(i, tol, lag(q[i], q1[i], q2[i])))
                                .chain(caps.map(|(&(p, n, cap, row), tol)| {
                                    let at = |x: &[f64]| charge(x, p, n, cap);
                                    let start = at(&first);
                                    let d = lag(start, at(&previous.x), at(&older.x));
                                    score(
                                        row,
                                        [at(&last), start],
                                        tol,
                                        d,
                                        plate_roundoff(p, n, cap),
                                    )
                                }))
                        };
                        measure_stencil::<true, _>(
                            &mut scratch.lte,
                            entries,
                            workers,
                            storage,
                            ports,
                            boundary,
                            self.reduced_step_control(),
                        )?
                    }
                } else {
                    // Until three old truncation samples exist, compare the DAE charge
                    // increment to the integrated endpoint flows (also bounds BE startup).
                    // Clocked noise clears history every cell. Without a startup
                    // check on differential rows, one unchecked Euler step can
                    // consume the whole cell before trap ever runs.
                    let check_differential = method == Method::Gear2
                        || (restart && cell.is_some())
                        || dense_rate.is_some();
                    // After a history cut even a decaying rate needs resolution.
                    // The dense chord integrates both endpoints whereas the
                    // Euler rectangle uses only the right rate.
                    // At the floor an overshooting Trap candidate leaves
                    // Euler subject to the same charge check as any retry.
                    // A prescribed mesh (min == max) has no startup step
                    // to select. Keep its ordinary history LTE diagnostics.
                    // A delayed current edge can jump a winding's voltage
                    // at fixed mutual flux. Even with continuous voltage,
                    // a coupled winding can have a fast leakage transient
                    // after a ramp. Check its assembled flux like self flux.
                    let startup_trap = adaptive_trap_start
                        && (t == 0.
                            || !c.traits().nl_charge
                            || (corner
                                && c.inductor_branches().any(|Node(i)| {
                                    (qdot[i] - sample.qdot[i]).abs() > c.flow_atol(i)
                                })));
                    // An unrelated device's nonlinear charge cannot bound
                    // the response of a free linear storage row. Keep the
                    // existing checks on prescribed and device terminals.
                    // Reduced trajectories have their own defect governor
                    // and must keep the same replay mesh across restarts.
                    let free =
                        (adaptive_trap_start && !startup_trap && self.reference_step_control())
                            .then(|| c.free_linear_storage());
                    // On a ramp from rest the step selector already bounds
                    // the Euler area error by (h/ramp)^2. This only suffices
                    // for winding flux when the ramp is faster than both
                    // leakage modes. Keep the flux check on jumps and tails.
                    let resolved_ramp = startup_trap
                        && t > 0.
                        && !corner
                        && c.fast_winding_ramp(t, &first)
                            .is_some_and(|ramp| h <= ramp * detmath::sqrt(self.config.rtol));
                    let check_trap_row = |i: usize| {
                        (startup_trap && !(resolved_ramp && c.has_mutual_flux(i)))
                            || free.as_ref().is_some_and(|rows| rows[i])
                    };
                    // Near Q=0 a nonlinear capacitor still has a voltage
                    // tolerance. Use dQ/dV to express it in charge units.
                    let capacitance = ((check_differential || switched || startup_trap)
                        && c.traits().nl_charge)
                        .then(|| c.capacitance(end, &last))
                        .transpose()?;
                    if capacitance.is_some() {
                        c.native_restore(&endpoint.native)?;
                    }
                    // A stiff slope at the floor would pollute the next
                    // multistep stencil even if Trap reached equilibrium.
                    // Start fresh while the rate drops by at least half.
                    if switched && at_floor {
                        restart_after_decay = (0..physical).map(row).any(|i| {
                            c.has_charge_storage(i)
                                && qdot[i].abs() >= 2. * fe[i].abs()
                                && qdot[i].abs() > c.flow_atol(i)
                        });
                    }
                    let qdot = dense_rate.as_deref().unwrap_or(&qdot);
                    let limit_bias = self.limit_dc_bias();
                    let startup = |rows: Range<usize>| {
                        rows.map(row)
                            .filter(|&i| {
                                c.has_charge_storage(i)
                                    && (check_differential
                                        || (adaptive_trap_start && c.derivative(i).is_some())
                                        || !c.differential(i)
                                        || check_trap_row(i)
                                        || (switched && qdot[i].abs() > fe[i].abs()))
                            })
                            .map(|i| {
                                let defect = (qe[i] - q[i]) / h - 0.5 * (qdot[i] - fe[i]);
                                let defect = cell.map_or(defect, |cell| defect - cell.current[i]);
                                let rate = qdot[i].abs().max(fe[i].abs());
                                let charge = q[i].abs().max(qe[i].abs());
                                let tol = if let Some(absolute) =
                                    c.integrator_atol(i, self.config.atol)
                                {
                                    self.state_rate_tolerance(absolute, h, charge, rate)
                                } else if let Some(tol) = HistoryTolerance::derivative(c, i) {
                                    // The private storage column is already charge or flux.
                                    // Use the same budget on Euler restarts as on a full stencil.
                                    tol.rate(self.history_rates(h), charge, rate)
                                } else {
                                    let current_tol = c.flow_atol(i) + self.config.rtol * rate;
                                    let stored_tol = self.storage_tolerance(i, charge);
                                    let state_tol = c.charge_scale(
                                        capacitance.as_ref(),
                                        i,
                                        &first,
                                        &last,
                                        self.config.atol,
                                        self.config.rtol,
                                    );
                                    let tol = current_tol.max(
                                        stored_tol.max(c.absolute_charge_tolerance(i) + state_tol)
                                            / h,
                                    );
                                    // A tiny shunt (including TT * GMIN) must not
                                    // set the voltage resolution for device charge.
                                    let mut bias_cap = c.linear_capacitance(i);
                                    if let Some(cap) =
                                        capacitance.as_ref().filter(|_| c.device_storage(i))
                                    {
                                        bias_cap =
                                            bias_cap.map(|linear| linear + cap.get(i, i).abs());
                                    }
                                    // A falling rate on a linear capacitor after a
                                    // history cut is not regenerative. Keep its
                                    // ordinary charge scale even when a device
                                    // stamps the resistive part of the RC network.
                                    let tol = if !limit_bias
                                        || (check_trap_row(i)
                                            && t > 0.
                                            && !switched
                                            && qdot[i].abs() > fe[i].abs()
                                            && !opposed(qdot[i], -fe[i]))
                                    {
                                        tol
                                    } else {
                                        self.limit_bias_tolerance(i, h, bias_cap, current_tol, tol)
                                    };
                                    // The Euler restart has no midpoint estimate.
                                    // Limit the flux defect in volts even when
                                    // the winding carries a large bias current.
                                    let tol = if windings.is_some()
                                        && check_trap_row(i)
                                        && c.has_mutual_flux(i)
                                    {
                                        tol.min(current_tol.max(64. * f64::EPSILON * charge / h))
                                    } else {
                                        tol
                                    };
                                    // Euler's damping repeats at every noise edge. Bound
                                    // its charge defect relative to the charge moved
                                    // over one cell, even below VNTOL or on a DC rail.
                                    // Both endpoint rates include the same held draw.
                                    let tol = if let Some(cell) =
                                        cell.filter(|cell| spice && restart && cell.scale != 0.)
                                    {
                                        let current = cell.current[i];
                                        let rate =
                                            (qdot[i] + current).abs().max((current - fe[i]).abs());
                                        let span = 0.5 / cell.fmax;
                                        let budget =
                                            self.config.rtol * rate.max(c.flow_atol(i)) * span;
                                        tol.min(budget / h).max(64. * f64::EPSILON * charge / h)
                                    } else {
                                        tol
                                    };
                                    let tol = tol.max(pulse_charge(i, rate) / h);
                                    // The ramp area measures incremental drive charge
                                    // independent of the capacitor's starting bias.
                                    if startup_trap && t == 0. && qdot[i] == 0. {
                                        c.initial_rc_ramp_charge(i).map_or(tol, |area| {
                                            tol.max(self.storage_tolerance(i, area) / h)
                                        })
                                    } else {
                                        tol
                                    }
                                };
                                (
                                    LteKind::Charge,
                                    i,
                                    defect.abs() / (self.config.trtol.unwrap_or(1.) * tol),
                                )
                            })
                    };
                    let second_step = if spice
                        && !restart
                        && self.controller.charge_history.len() == 1
                        && c.traits().nl_charge
                    {
                        self.second_trap_charge_lte(
                            end,
                            [mid, &last],
                            &endpoint.native,
                            &mut scratch.bias,
                        )?
                    } else {
                        None
                    };
                    // The second-step stencil also visits device-local storage.
                    let rows = if second_step.is_some() {
                        start_storage.as_ref().unwrap().len() - c.physical_unknowns() + physical
                    } else {
                        physical
                    };
                    measure_lte(
                        &mut scratch.lte,
                        rows,
                        workers,
                        |range| {
                            let startup = startup(range.start..range.end.min(physical));
                            startup.chain(second_step.iter().flat_map(move |score| {
                                range
                                    .clone()
                                    .map(row)
                                    .filter(|&i| c.has_charge_storage(i))
                                    .map(score)
                            }))
                        },
                        ports,
                        boundary,
                        false,
                    )?
                }
            } else {
                // Embed a third-order quadrature of F through the three stage samples.
                // Normalize the charge defect in units of the row's charge tolerance.
                if !sampled_midpoint && startup_samples.is_none() {
                    c.flow_into(t + h * m, mid, &mut scratch.residual)?;
                    c.native_restore(&endpoint.native)?;
                }
                let fm = &scratch.residual.r;
                let steps = if isolated && method == Method::BackwardEuler {
                    c.voltage_steps(&first, &last).collect::<Vec<_>>()
                } else {
                    Vec::new()
                };
                let capacitance = (c.traits().nl_charge || !steps.is_empty())
                    .then(|| c.capacitance(end, &last))
                    .transpose()?;
                let charge_defect = |i: usize| {
                    if let Some((_, quarter, half)) = &startup_samples {
                        return meyer_defect(quarter[i], half[i], qe[i]);
                    }
                    let flow = w0 * -qdot[i] + wm * fm[i] + we * fe[i];
                    let flow = cell.map_or(flow, |c| flow - c.current[i]);
                    let defect = (qe[i] - q[i] + h * flow).abs();
                    // The ramp correction can cancel the embedded defect.
                    // Two half steps halve BE's leading local error, so double
                    // their discrepancy to estimate the full step's error.
                    if let Some(fine) =
                        refined_charge.filter(|_| !replay || c.independent_storage_row(i))
                    {
                        let doubled = 2. * (qe[i] - fine[i]).abs();
                        if doubled > defect {
                            return doubled;
                        }
                    }
                    defect
                };
                // Once a behavioral step is isolated to the same resolution
                // as a voltage impulse, the stage can be on either plateau.
                // Keep charge and port quadrature under their usual budgets.
                let native_pins = if isolated_stage {
                    c.algebraic_osdi_pins()
                } else {
                    &[]
                };
                let mut flat_plates = Vec::new();
                if isolated && method == Method::BackwardEuler && c.has_isolated_charge_knees() {
                    flat_plates.extend(
                        c.charge_crossings(&first, &last)
                            .filter(|(_, k)| k.isolate)
                            .flat_map(|(_, k)| k.terminals)
                            .map(|p| c.residual_row(p))
                            .filter(|&p| p != crate::GROUND),
                    );
                }
                // Exclude the impulse before ranking so even a smaller
                // independent defect still forces an Euler cutback.
                let impulse_rows = capacitance.as_ref().map_or_else(Vec::new, |cap| {
                    voltage_impulse_rows(c, &first, &last, cap, steps)
                });
                let keep = |&(kind, i, _): &LteScore| {
                    matches!(kind, LteKind::Port) || impulse_rows.get(i) != Some(&true)
                };
                let embedded = |rows: Range<usize>| {
                    rows.map(row).filter_map(|i| {
                        // A device on another row must not introduce a charge
                        // floor or change the linear row's voltage stencil.
                        let scale = if c.integrator_storage(i) {
                            self.storage_tolerance(i, q[i].abs().max(qe[i].abs()))
                        } else if let Some(tol) = HistoryTolerance::derivative(c, i) {
                            let charge = q[i].abs().max(qe[i].abs());
                            let rate = qdot[i].abs().max(fe[i].abs());
                            h * tol.rate(self.history_rates(h), charge, rate)
                        } else if let Some(cap) =
                            capacitance.as_ref().filter(|_| c.device_storage(i))
                        {
                            if c.differential(i) {
                                let weighted = cap
                                    .row(i)
                                    .iter()
                                    .map(|&(j, v)| {
                                        v.abs()
                                            * (c.storage_state_atol(j, self.config.atol)
                                                + self.config.rtol
                                                    * first[j]
                                                        .abs()
                                                        .max(mid[j].abs())
                                                        .max(last[j].abs()))
                                    })
                                    .sum::<f64>();
                                (c.absolute_charge_tolerance(i) + weighted)
                                    .max(crate::circuit::DEVICE_CHARGE_FLOOR)
                                    .max(pulse_charge(i, qdot[i].abs().max(fe[i].abs())))
                            } else {
                                0.
                            }
                        } else {
                            c.charge_scale(
                                None,
                                i,
                                &first,
                                &last,
                                self.config.atol,
                                self.config.rtol,
                            )
                        };
                        if scale > 0. {
                            Some((LteKind::Charge, i, charge_defect(i) / scale))
                        } else if let Some((quarter, _, _)) = &startup_samples {
                            // An ammeter may carry a 1/h impulse. Also check
                            // its delivered charge, normalized by h.
                            let mut defect = meyer_defect(quarter[i], mid[i], last[i]);
                            let atol = if c.source_branch(i) {
                                defect = defect.min(meyer_defect(
                                    0.25 * quarter[i],
                                    0.5 * mid[i],
                                    last[i],
                                ));
                                c.current_tolerance()
                                    .max(crate::circuit::DEVICE_CHARGE_FLOOR / h)
                            } else {
                                c.interpolation_atol(i, self.config.atol)
                            };
                            let scale = atol + self.config.rtol * first[i].abs().max(last[i].abs());
                            Some((LteKind::Algebraic, i, defect / scale))
                        } else if isolated
                            && ((c.traits().osdi && c.drives_differentiated_charge(i))
                                || (self.sampled_clock && !c.trap_storage(i)))
                        {
                            // At an isolated edge a capacitor supply current can
                            // jump at fixed charge, and a storage-free switch node
                            // can jump between stages. Clock extrema use solved
                            // samples. Keep the plate charge check above.
                            None
                        } else if !c.source_branch(i)
                            || !(c.traits().osdi || c.drives_differentiated_charge(i))
                        {
                            // For differentiated charge, control the
                            // terminal charge above. Interpolating the discretized
                            // source current can amplify roundoff as h falls.
                            let interpolated = first[i] + m * (last[i] - first[i]);
                            let atol = if c.source_branch(i) && !c.storage_controlled_current(i) {
                                c.current_tolerance()
                            } else {
                                c.interpolation_atol(i, self.config.atol)
                            };
                            let scale = atol + self.config.rtol * first[i].abs().max(last[i].abs());
                            let scale = if c.source_branch(i) {
                                scale.max(pulse_charge(i, first[i].abs().max(last[i].abs())) / h)
                            } else {
                                scale.max(c.winding_voltage_atol(i, h.recip()))
                            };
                            let mut defect = (mid[i] - interpolated).abs();
                            if method == Method::BackwardEuler && !c.trap_storage(i) {
                                // Keep the chord error that a changing interval
                                // average cannot explain, including independent
                                // edges on this terminal.
                                let relief = c.derivative_voltage_change(i, &first, mid);
                                let interval = (mid[i] - last[i]).abs();
                                defect = defect.min(interval.max(defect - relief));
                            }
                            // A current jump has no convergent pointwise
                            // chord. Bound its area as in supply_current_error,
                            // only on the supply of a crossing flat plate.
                            // Storage and port quadrature retain their budgets.
                            if !flat_plates.is_empty()
                                && c.source_branch(i)
                                && c.supplies_knee(i, &flat_plates)
                            {
                                defect *= h / self.reference_max_step();
                            }
                            if jump
                                || recovered_rows.contains(&i)
                                || native_pins.get(i) == Some(&true)
                            {
                                let plateau =
                                    (mid[i] - first[i]).abs().min((mid[i] - last[i]).abs());
                                if !c.trap_storage(i) {
                                    defect = defect.min(plateau);
                                } else if c.has_charge_storage(i) && !c.differential(i) {
                                    // Q(t) alone leaves the voltage algebraic. Require
                                    // a cutback to reproduce the endpoint as well as
                                    // a flat stage. Check charge independently below.
                                    if let Some(x) = &rejected_edge {
                                        defect = defect.min(plateau.max((last[i] - x[i]).abs()));
                                    }
                                }
                            }
                            Some((LteKind::Algebraic, i, defect / scale))
                        } else {
                            None
                        }
                    })
                };
                // A voltage-independent charge still has a quadrature defect.
                // Its state is algebraic, so keep the interpolation check too.
                let explicit = |rows: Range<usize>| {
                    rows.map(row)
                        .filter(|&i| c.has_charge_storage(i) && !c.differential(i))
                        .map(|i| {
                            let scale = self.storage_tolerance(i, q[i].abs().max(qe[i].abs()));
                            (
                                LteKind::Charge,
                                i,
                                charge_defect(i)
                                    / scale
                                        .max(h * c.flow_atol(i))
                                        .max(crate::circuit::DEVICE_CHARGE_FLOOR),
                            )
                        })
                };
                measure_lte(
                    &mut scratch.lte,
                    physical,
                    workers,
                    |rows| embedded(rows.clone()).chain(explicit(rows)).filter(keep),
                    self.config
                        .adaptive
                        .then_some(ports.filter(keep))
                        .into_iter()
                        .flatten(),
                    boundary,
                    false,
                )?
            }
        };
        drop(lte);
        if let Some(x) = rejected_edge {
            self.circuit.recycle_endpoint(x);
        }
        Ok(Trial {
            probe_rates,
            hashed: pending,
            floating_group,
            smooth_mx,
            source_jump,
            voltage_jump: source_jump && self.circuit.voltage_source_jump(c, end),
            restart_after_decay,
            max_c_igid_squared,
            first,
            stage: mid,
            middle: m,
            last,
            method: if restart {
                Method::BackwardEuler
            } else {
                method
            },
            error: raw_error / budget,
            lte_failure,
            algebraic_only: lte_failure.as_ref().is_some_and(|top| {
                top[LteKind::Algebraic as usize].peak() > boundary
                    && top[LteKind::Charge as usize].peak() <= boundary
                    && top[LteKind::Port as usize].peak() <= boundary
            }),
            metrics,
            tral,
            start_storage,
            repaired_history,
        })
    }
    // Restart steps from either multistep method are tagged BackwardEuler.
    // The other chord midpoints come from the fixed-step BE and SpiceTrap paths.
    pub(crate) fn linear_midpoint(&self, step: &DenseStep) -> bool {
        match step.method {
            Method::BackwardEuler => {
                self.config.method != Method::BackwardEuler || !self.config.adaptive
            }
            Method::SpiceTrap => !self.config.adaptive,
            _ => false,
        }
    }

    pub(crate) fn set_replay_step(&mut self, h: f64) {
        self.config.max_step = h;
        self.set_replay_proposal(h);
    }

    // Change the fixed step without tightening the hard cap. This leaves
    // room for a uniform period step to round up at an endpoint.
    pub(crate) fn set_replay_proposal(&mut self, h: f64) {
        self.config.initial_step = h;
        // A replay inherits the snapshot's proposal, even on a fixed mesh.
        self.controller.next_h = h;
    }

    pub(crate) fn prepare_sampled_clock(&mut self) {
        self.sampled_clock = true;
        self.switch_plates.clear();
    }

    pub(crate) fn prepare_clock_charge(&mut self) {
        self.switch_plates.clear();
        let method = self.config.method;
        if !self.config.adaptive && method == Method::TrBdf2 && !self.charge_truncation(method) {
            self.switch_plates.extend(self.circuit.switched_storage());
        }
    }

    pub(crate) fn prepare_event_shooting(&mut self, factor: f64, snap_endpoints: bool) {
        self.config.adaptive = false;
        self.event_shooting = snap_endpoints;
        // A hybrid strobe follows a moving section. Its event tape and the
        // perturbed trajectories must use the same unsnapped mesh.
        if snap_endpoints {
            self.prepare_clock_charge();
        } else {
            self.switch_plates.clear();
        }
        self.set_replay_step(self.config.max_step * factor);
    }

    pub(crate) fn align_forced_period(&mut self, end: f64, uniform: bool) {
        // A fixed replay can inherit a proposal smaller than max_step.
        let h = self.controller.next_h.min(self.config.max_step);
        let span = end - self.time;
        let intervals = (span / h).round();
        let tail = span - intervals * h;
        let step = span / (intervals + 1.);
        // A tiny final interval amplifies charge and flux roundoff by 1/dt
        // in every tangent product. Spread the extra step over the period
        // on both smooth and event grids, keeping ordinary clipped tails.
        if intervals >= 1. && tail > 0. && tail < 1e-4 * h && step >= self.config.min_step {
            self.set_replay_proposal(step);
        } else if uniform && tail == 0. && h == self.config.max_step && end - (end - h) != h {
            // Even an exact divisor needs an extra step if h cannot be
            // represented near the end. Keep smooth source quadrature uniform.
            self.controller.next_h = step;
        }
    }

    pub(crate) fn prepare_forced_shooting(&mut self, end: f64) {
        self.config.adaptive = false;
        self.align_forced_period(end, true);
    }

    pub(crate) fn fixed_mesh_step(&mut self, end: f64) -> Result<DenseStep> {
        self.controller.next_h = end - self.time;
        // Autonomous shooting has verified all prescribed sources stay constant.
        // Flat PWL/PULSE knots are sample requests for an ordinary transient.
        let (step, _) = self.step_with_break(end, None, CrossingReport::All, None)?;
        if step.end != end || step.method != Method::TrBdf2 {
            return Err(error("could not take the prescribed TR-BDF2 shooting step"));
        }
        Ok(step)
    }

    /// Resume with the startup proposal after a forced short interval.
    /// Keep the accepted history, step bounds and adaptive error checks.
    pub fn restart_step_proposal(&mut self) {
        self.controller.next_h = self.config.initial_step.min(self.config.max_step);
    }

    /// Advance one accepted DAE step. Only explicitly invasive guards or a
    /// switch topology change can shorten a step after root isolation.
    pub fn step(&mut self, limit: f64) -> Result<(DenseStep, Vec<Crossing>)> {
        self.step_reporting(limit, CrossingReport::All)
    }

    #[cfg(test)]
    pub(crate) fn replay_rejections(&mut self) -> &mut Vec<crate::circuit::f0_replay::State> {
        self.scratch.replay_rejections.get_or_insert_default()
    }

    pub(crate) fn step_reporting(
        &mut self,
        limit: f64,
        report: CrossingReport,
    ) -> Result<(DenseStep, Vec<Crossing>)> {
        let next_break = self.next_step_break(limit);
        self.step_with_break(limit, next_break, report, None)
    }

    // A switch can land at the current time during root isolation. Keep
    // the mode that actually integrated the step for the saltation tape,
    // even if the right endpoint also projects onto another mode.
    pub(crate) fn step_recording_left(
        &mut self,
        limit: f64,
        resets: &mut Vec<Circuit>,
    ) -> Result<DenseStep> {
        let next_break = self.next_step_break(limit);
        self.step_with_break(limit, next_break, CrossingReport::All, Some(resets))
            .map(|(step, _)| step)
    }

    fn next_step_break(&self, limit: f64) -> Option<f64> {
        let slack = if self.config.adaptive {
            self.endpoint_roundoff(self.time, self.config.max_step)
        } else {
            0.
        };
        self.circuit.next_transient_break(self.time, limit, slack)
    }

    fn step_with_break(
        &mut self,
        limit: f64,
        next_break: Option<f64>,
        report: CrossingReport,
        left_resets: Option<&mut Vec<Circuit>>,
    ) -> Result<(DenseStep, Vec<Crossing>)> {
        for channel in self.circuit.channels.iter() {
            channel.require_transient()?;
        }
        let transaction = self.circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.circuit.spd_ldlt = self.config.spd_ldlt;
        self.circuit.sparse_lu_mode = self.config.sparse_lu_mode;
        self.circuit.ordering_policy = self.config.ordering_policy;
        self.circuit.linear_capacity = if self.config.sqrt2_ladder() && self.config.adaptive {
            4
        } else if self.config.method == Method::Trapezoidal
            || (self.config.adaptive && self.config.method == Method::BackwardEuler)
        {
            // Keep the existing full and half step pair.
            2
        } else {
            1
        };
        self.circuit.chord_depth = self.config.chord_depth;
        self.circuit.condense = self.config.condense;
        self.circuit.reduced_newton = self.config.reduced_newton;
        self.circuit
            .check_modal_monitors(&self.guards, &self.current_probes)?;
        self.circuit.native_step_origin(Some(self.time))?;
        self.circuit.native_exact_step(self.at_initial_dc());
        if self.time == 0.
            && self.at_initial_dc()
            && self.circuit.active_spans().is_none()
            && self
                .circuit
                .activate_evolution(&mut self.x, &self.guards, &self.current_probes)?
        {
            self.scratch = TrialScratch {
                source: std::mem::take(&mut self.scratch.source),
                ..TrialScratch::default()
            };
            self.accepted = Accepted::sample(&self.circuit, 0., self.x.clone())?;
            self.accepted.initial_dc = true;
            // Both sides of the balance must use the same DC coordinates.
            let dc = self.circuit.net_electrical_charge(&self.accepted.q);
            self.source_charge.initial_charge = dc;
            self.source_charge.stored_charge = dc;
        }
        let prior_rejected = self.stats.rejected;
        let mut scratch = std::mem::take(&mut self.scratch);
        let had_rail_rows = self.circuit.rail_rows.is_some();
        if self.time == 0. && self.at_initial_dc() && !self.config.uic {
            self.circuit.retry_rail_rows(Some(&self.x));
        }
        let mut result = self.step_locked(limit, next_break, report, left_resets, &mut scratch);
        if result.is_err() {
            if let Some(capture) = &self.circuit.forensics {
                capture.label(&self.circuit);
            }
        }
        let storage_failure = scratch.storage_failure.take();
        self.scratch = scratch;
        self.circuit.collect_limited_nr(&mut self.stats.limited_nr);
        self.circuit.native_exact_step(false);
        self.circuit.native_step_origin(None)?;
        if let Err(cause) = &mut result {
            use crate::api::AmsError::{
                ComparatorChatter, ProtocolViolation, TransientLandingLimit,
            };
            if !crate::circuit::is_fatal_osdi_error(cause)
                && !crate::circuit::is_storage_error(cause)
            {
                if let (
                    Some(failure),
                    ProtocolViolation(message) | TransientLandingLimit(message),
                ) = (storage_failure, &mut *cause)
                {
                    message.push_str(&format!("\n{failure}"));
                }
            }
            if !had_rail_rows {
                self.circuit.rail_rows = None;
            }
            self.circuit.clear_stage_tangent();
            self.circuit.restore_rejected_trial(&self.accepted.native)?;
            if self.stats.rejected > prior_rejected || matches!(cause, ComparatorChatter { .. }) {
                if let ProtocolViolation(message)
                | TransientLandingLimit(message)
                | ComparatorChatter {
                    details: message, ..
                } = cause
                {
                    use std::fmt::Write;
                    write!(
                        message,
                        "\nstep rejection histogram: {}",
                        self.stats.rejection_reasons
                    )
                    .unwrap();
                }
            }
        }
        if self.flight_record.enabled() {
            if let Ok((step, _)) = &result {
                let rejected = self.stats.rejected.saturating_sub(prior_rejected);
                let (row, defect) = self.scratch.stage_defect;
                let written = self.flight_record.record_step(&crate::flight::StepEntry {
                    t_bits: step.end.to_bits(),
                    dt_bits: (step.end - step.start).to_bits(),
                    method: step.method as u8,
                    rejected: rejected.min(u8::MAX.into()) as u8,
                    newton_iters: self.scratch.stage_iterations.min(u16::MAX as usize) as u16,
                    max_res_row: row.min(u32::MAX as usize) as u32,
                    max_res_bits: defect.to_bits(),
                    lte_bits: self.stats.last_lte.to_bits(),
                    // A missing checkpoint prefix invalidates the full digest.
                    // Still observe each accepted state without inventing a prefix.
                    state_hash: self
                        .trajectory_digest()
                        .unwrap_or_else(|| hash_state(FNV_OFFSET, self.time, &self.x)),
                });
                self.check_flight_record(written);
            }
        }
        result
    }

    // The step is already accepted. Losing its trace must not fail the run
    // or leave the caller without a step the simulator has committed.
    fn check_flight_record(&mut self, written: Result<()>) {
        if let Err(e) = written {
            let warning = format!("{e}; the trace is incomplete and recording has stopped");
            eprintln!("warning: {warning}");
            self.flight_record.abandon();
            self.flight_record.warning = Some(warning);
        }
    }

    /// A failed step write remains visible after the abandoned recorder is flushed.
    pub fn flight_record_warning(&self) -> Option<&str> {
        self.flight_record.warning.as_deref()
    }

    /// Flush the flight record at the end of a run. A write error is reported
    /// on stderr and never affects the accepted trajectory.
    pub fn finish_flight_record(&mut self) {
        let written = self.flight_record.finish();
        self.check_flight_record(written);
    }
    fn freeze_noise(&mut self, seed: u64, fmax: f64, events: &mut CrossingBatch) -> Result<()> {
        self.circuit.native_restore(&self.accepted.native)?;
        if self.circuit.has_algebraic_constraints() {
            let mut circuit = self.circuit.clone();
            let mut guards = self.guards.clone();
            let (accepted, cell) = settle_events(
                &mut circuit,
                &mut guards,
                self.time,
                &self.jump_seed()?,
                &mut EventProjection::internal(),
                &self.config,
                JumpKind::CellStart(self.controller.noise_cell.as_ref()),
                events,
            )?;
            self.x = accepted.x.clone();
            self.circuit = circuit;
            self.guards = guards;
            self.accepted = accepted;
            self.controller.noise_cell = cell;
        } else {
            self.controller.noise_cell = Some(NoiseCell::freeze_band(
                &self.circuit,
                seed,
                fmax,
                &self.config,
                self.time,
                &self.x,
                self.controller.noise_cell.as_ref(),
            )?);
        }
        self.controller.freeze_next_cell = false;
        self.controller
            .cut_history(self.config.method == Method::Trapezoidal);
        Ok(())
    }

    pub(crate) fn will_freeze_noise(&self) -> bool {
        self.config.noise_clock_enabled()
            && (self.controller.noise_cell.is_none() || self.controller.freeze_next_cell)
    }

    fn prepare_noise(&mut self, events: &mut CrossingBatch) -> Result<Vec<(Node, Node, f64)>> {
        let Some(seed) = self.config.noise_seed() else {
            self.controller.noise_cell = None;
            return Ok(Vec::new());
        };
        if self.config.noise_fmax.is_none() || self.controller.noise_cell.is_none() {
            self.config.check_noise_declarations(&self.circuit)?;
        }
        if let Some(fmax) = self.config.noise_fmax {
            if self.will_freeze_noise() {
                self.freeze_noise(seed, fmax, events)?;
            }
            Ok(Vec::new())
        } else {
            self.controller.noise_cell = None;
            self.circuit
                .transient_device_noise(&self.x, crate::noise::Flicker::RequireWhite)
        }
    }

    // Each fixed-grid addition can round by up to one ulp of the
    // endpoint. Use the same budget before and after the hard step cap.
    fn endpoint_roundoff(&self, time: f64, span: f64) -> f64 {
        let additions = if self.config.adaptive {
            1024.
        } else {
            (self.stats.accepted as f64 + 1.).max(1024.)
        };
        (additions * f64::EPSILON * time.abs()).min(0.25 * span)
    }

    fn trial_target(&self, target: f64, mut next_break: Option<f64>) -> f64 {
        // Apply the hard limit after proposal rounding and endpoint snapping.
        // Leave room to reach a nearby corner without a one-ulp tail.
        let td = if self.config.adaptive {
            self.circuit
                .line_step_limit()
                .min(self.circuit.interpolation_step_limit(self.time))
        } else {
            f64::INFINITY
        };
        let bound = self.config.max_step.min(td);
        let mut end = target.min(self.time + bound);
        if end - self.time > bound {
            // Even a breakpoint exactly at the rounded horizon is unreachable
            // in one step. A corner can also launch an arrival here before
            // the first outgoing secant has been accepted.
            if bound == td
                && next_break.is_none_or(|nb| nb >= end)
                && self.circuit.is_corner(self.time)
            {
                next_break = Some(end);
            }
            end = end.next_down();
        }
        // A snapped caller stop can be closer than any scheduled corner.
        // A proposal rounded above max_step alone is not a required stop.
        if bound == td && target > end && next_break.is_none_or(|nb| nb > target) {
            next_break = Some(target);
        }
        let span = end - self.time;
        if span > 0.
            && next_break.is_some_and(|nb| nb > end && nb - end <= self.endpoint_roundoff(nb, span))
        {
            let split = self.time + 0.5 * span;
            if split > self.time && split - self.time >= self.config.min_step {
                return split;
            }
        }
        end
    }

    // Exact Newton can check a chord even with active device columns.
    // Use that path only when every component with device charge is switching.
    fn tral_components_moving(&self, scratch: &mut TrialScratch, motion: f64) -> Result<bool> {
        let Some(prev) = &self.controller.previous else {
            return Ok(false);
        };
        let c = &self.circuit;
        if !c.tral_motion_eligible() {
            return Ok(false);
        }
        let cache = &mut scratch.tral_components;
        let groups = match cache {
            Some(groups) if Arc::ptr_eq(&groups.topology, &c.topology) => groups,
            _ => cache.insert(TralComponents::new(c, self.x.len())?),
        };
        Ok(!groups.rows.is_empty()
            && groups.rows.iter().all(|rows| {
                rows.iter()
                    .any(|&Node(i)| (self.x[i] - prev.x[i]).abs() > motion)
            }))
    }

    fn restore_retry(&mut self, rejected_image: bool) -> Result<()> {
        self.circuit.restore_rejected_trial(&self.accepted.native)?;
        // The arena alternates two flat images. After rejection its
        // next write would hit the still-pinned accepted slot and
        // allocate a new snapshot for every device. For state-only
        // limiters, refresh that slot from the just-restored arena
        // under the step transaction. The retry can then overwrite
        // the rejected slot. Leave externally pinned images alone.
        if rejected_image
            && self.circuit.pure_osdi_transient()
            && self
                .accepted
                .native
                .as_ref()
                .is_some_and(|image| Arc::strong_count(image) == 2)
        {
            self.accepted.native = None;
            self.accepted.native = self.circuit.capture_native(true);
        }
        Ok(())
    }

    fn step_locked(
        &mut self,
        limit: f64,
        next_break: Option<f64>,
        report: CrossingReport,
        mut left_resets: Option<&mut Vec<Circuit>>,
        scratch: &mut TrialScratch,
    ) -> Result<(DenseStep, Vec<Crossing>)> {
        let setup = Integrate::TrialSetup.enter();
        if !limit.is_finite() || limit <= self.time {
            return Err(error("invalid transient endpoint"));
        }
        self.config.check_noise_horizon(limit)?;
        self.config.check_norton_slope(&self.circuit)?;
        self.config.check_noise_sources(&self.circuit)?;
        if self.stale_multistep_history() {
            self.accepted = Accepted::sample(&self.circuit, self.time, self.x.clone())?;
            self.controller.reset(&self.config);
        }
        if self.config.noise_seed().is_some()
            && self.config.noise_fmax.is_none()
            && self.config.method != Method::SpiceTrap
        {
            return Err(error("transient white noise requires SpiceTrap"));
        }
        let mut initial_events = report.batch();
        let freezing = self.will_freeze_noise();
        // A released control can jump across a threshold without a root
        // inside the outgoing polynomial. Settle at fixed DC charge before
        // constructing any stages. A clocked noise cell does this on freeze.
        if !freezing
            && self.releasing_ic()
            && self.meyer_start_seed().is_none()
            && self.circuit.switches.iter().any(|s| s.control.is_some())
        {
            self.commit_left(None, &[], &mut initial_events, &mut scratch.source)?;
        }
        let mut device_noise = self.prepare_noise(&mut initial_events)?;
        // Use the simulator's accepted image. A shared arena pool can
        // still contain a speculative branch or a different simulator.
        let native_break = if self.circuit.native_events() {
            self.accepted
                .native
                .iter()
                .flat_map(|s| s.iter())
                .filter_map(|(_, image)| image.next_step())
                .filter(|&t| t > self.time)
                .min_by(f64::total_cmp)
        } else {
            None
        };
        let next_break = next_break
            .into_iter()
            .chain(native_break)
            .min_by(f64::total_cmp);
        let mut cap = next_break.unwrap_or(limit).min(limit);
        if freezing {
            cap = cap.min(self.next_step_break(limit).unwrap_or(limit));
        }
        let cell_end = self
            .controller
            .noise_cell
            .as_ref()
            .map_or(f64::INFINITY, |cell| {
                // A tap schedules launch + delay, which can round a tick
                // before (index + 1) * width. Land on both limits without
                // advancing the input noise clock at the delayed output.
                if self.circuit.tap_corner(cap) {
                    cell.clock_end()
                } else {
                    cell.end_at(cap)
                }
            });
        cap = cap.min(cell_end);
        // EXP delays are already breakpoints. Apply only the outgoing
        // edge limits, without changing the global or replay step policy.
        let exp_limit = self.circuit.exp_step_limit(self.time);
        let floor = self.step_floor();
        let reduced = self.reduced_step_control();
        // Allow for roundoff in (time + h) - time at unit growth. Keep the
        // controller's proposal intact when it can already land on a stop,
        // breakpoint or noise boundary. Flooring could leave a tiny tail.
        let proposal = self.controller.next_h;
        let proposal = if self.config.step_ladder
            && self.config.adaptive
            && proposal < self.config.max_step
            && self.time + proposal < cap
        {
            let slack = 2. * (self.time.next_up() - self.time);
            let stride = if self.config.sqrt2_ladder() { 4 } else { 1 };
            ladder_floor_stride(self.time, proposal, slack, stride)
                .max(self.config.min_step)
                .min(self.config.max_step)
        } else {
            proposal
        };
        let mut next_h = proposal
            .min(self.accepted.bound_step)
            .min(exp_limit.max(floor));
        if self.config.adaptive
            && (matches!(self.config.method, Method::SpiceTrap | Method::Gear2)
                || (reduced
                    && self.config.method == Method::TrBdf2
                    && (self.time == 0. || self.circuit.is_corner(self.time))))
            && self.controller.previous.is_none()
        {
            if self.time == 0.
                && self.adaptive_analog()
                && next_h > floor
                && self.config.method != Method::TrBdf2
            {
                next_h = self.initial_euler_step(next_h);
            }
            if let Some(ramp) = self.circuit.source_ramp_duration(self.time) {
                // The BE right rectangle on a linear ramp contributes a
                // fraction (h/ramp)^2 of the ramp area in excess charge.
                // Both methods need interior samples even when both endpoints
                // of a nonlinear transition have zero current.
                let bound = ramp * detmath::sqrt(self.config.rtol).min(0.01);
                next_h = next_h.min(bound.min(self.config.initial_step).max(floor));
            }
        }
        // Preserve the requested stop exactly and cut history here when
        // the next adaptive step will start on the outgoing PWL segment.
        let adjacent_stop = self.config.adaptive
            && cap == limit
            && next_break.is_some_and(|t| self.circuit.adjacent_pwl_corner(limit, t));
        let breakpoint_cap = next_break == Some(cap) || adjacent_stop;
        let breakpoint = next_break;
        let original_cap = cap;
        if cap < limit && cap < cell_end {
            let span = next_h.min(cap - self.time);
            let slack = (SOURCE_SNAP_REL * cap).min(0.25 * span);
            let latest = (cap + slack).min(limit).min(cell_end);
            cap = if self.config.adaptive {
                let horizon = (cap + self.endpoint_roundoff(cap, span)).min(cell_end);
                self.circuit
                    .coincident_line_end(cap, limit, horizon)
                    .unwrap_or_else(|| self.circuit.coincident_break_end(cap, latest))
            } else {
                self.circuit.coincident_pulse_end(cap, latest, false)
            };
        }
        // Decimal endpoints and computed source edges can differ by a few
        // ulps. A separate tail step loses (Q_new - Q_old) / dt to cancellation.
        // Keep the requested time and retain the corner for history restart.
        if cap < limit
            && limit <= cell_end
            && limit - cap <= (SOURCE_SNAP_REL * limit).min(0.25 * next_h.min(cap - self.time))
            && self.circuit.isolated_source_break(cap, limit)
        {
            cap = limit;
        }
        // Source coalescing must never move a native event by even one ULP.
        cap = cap.min(native_break.unwrap_or(limit));
        let meyer_start = self.meyer_start_seed().is_some();
        if meyer_start {
            next_h = next_h.min((0.01 * self.config.max_step).max(floor));
        }
        let mut end = (self.time + next_h).min(cap);
        let mut damping = self.controller.damping();
        // Settlement at a coincident jump or a failed step can already
        // have frozen the incoming cell. Its index survives both retries
        // and checkpoints, independently of the pending freeze flag.
        let noise_restart = freezing
            || self.controller.noise_cell.as_ref().is_some_and(|cell| {
                NoiseCell::edge_index(self.time, 0.5 / cell.fmax) == Some(cell.index)
            });
        let mut method = match self.config.method {
            _ if meyer_start => Method::BackwardEuler,
            Method::Trapezoidal if damping > 0 => Method::TrBdf2,
            Method::SpiceTrap if damping > 0 && self.config.noise_seed().is_none() => Method::Gear2,
            // Form one self-starting second-order interval entirely on
            // the outgoing side. Its left charge and endpoint then supply
            // both samples of the next one-stage Gear stencil. At a noise
            // boundary both stages use the new held draw. Repeating an
            // Euler restart every cell would dissipate tank energy.
            Method::Gear2
                if self.controller.previous.is_none()
                    && self.time > 0.
                    && (noise_restart || (reduced && self.circuit.is_corner(self.time))) =>
            {
                Method::TrBdf2
            }
            configured => configured,
        };
        let charge_control = self.charge_truncation(method) && self.config.adaptive;
        let switching_control = charge_control && self.adaptive_switching();
        if reduced && end < cap && next_break == Some(original_cap) {
            // Look ahead one interval before a ramp. Split a short tail
            // evenly, including when the proposal is already at max_step.
            // Keep reachable knots exact and never enlarge a bounded step.
            let half = 0.5 * (cap - self.time);
            if half >= floor && half < next_h {
                end = self.time + half;
            }
        } else if charge_control && end < cap && self.time + 1.9 * next_h > cap {
            end = self.time + 0.5 * (cap - self.time);
        }
        if self.config.adaptive {
            // Up to 16 subintervals per maximum step. Even a split just
            // above the resolution must leave room for a minimum step.
            end = self.circuit.behavioral_step_end(
                self.time,
                end,
                &self.x,
                (self.reference_max_step() / 16.).max(2. * floor),
            );
        }
        // Both endpoint currents can be negligible on opposite sides
        // of a narrow peak. Sample the drive extremum without restarting
        // history (the forcing is smooth here). For feedback-controlled
        // Trap, sample both polarities of an injected tone so that Gear
        // damping does not repeatedly favour just one half-cycle.
        self.prepare_native_current(scratch)?;
        if self.control_diode_current()
            || !self.supply_rows(&mut scratch.supplies).is_empty()
            || scratch.current_probe.is_some()
            || (self.control_feedback(Method::SpiceTrap) && self.current_driven_bias())
        {
            end = self
                .circuit
                .source_extrema(self.time, end)
                .filter(|&peak| peak - self.time >= floor && cap - peak >= floor)
                .fold(end, f64::min);
        }
        // Repeated additions of a fixed step can leave a tiny tail at a sample
        // or breakpoint, where (Q_new - Q_old) / dt loses current precision.
        let snap_tol = self.endpoint_roundoff(cap, next_h);
        if cap - end <= snap_tol {
            end = cap;
        }
        // A breakpoint beyond the caller's stop cannot be reached by
        // shortening this step. Use the merged edge for coincident clocks.
        let next_break =
            (end == cap || next_break.is_some_and(|t| t <= original_cap)).then_some(cap);
        end = self.trial_target(end, next_break);
        // Work counters include retries and speculative branches, and may
        // restart at zero on another worker. Only their change within this
        // step enters the accepted controller, once all cuts have settled.
        let governed = self.latency_step_policy(&self.circuit)
            && self.circuit.tral.is_some_and(|cfg| cfg.rho_v == MX_RADIUS);
        let governor = self.controller.governor();
        let wake_start = (governed && !governor.paused()).then(|| self.tral_stats().defect_wakes);
        // Retry policy is local to this accepted origin. Never publish it
        // in a controller, checkpoint, or shared circuit workspace.
        let mut sync_tral = false;
        let mut numerical_rejects = 0;
        let mut failed_storage = Vec::new();
        let mut lte_rejected = false;
        let mut junction_start = false;
        let mut force_restart = false;
        let mut prev_alg_err = None;
        let mx = self.mx_adaptive_trap();
        let mut prediction = Prediction::History;
        let mut bracket = None::<(f64, f64)>;
        let mut knee_bracket = None::<(f64, f64, f64)>;
        let landing_tol = (8. * f64::EPSILON * end.abs()).max((end - self.time) * 1e-13);
        let fixed_charge = !self.switch_plates.is_empty();
        let snap_switch = self.event_shooting || fixed_charge;
        let mut ring_refactors = None;
        // Trap and Gear use backward Euler for their first interval.
        let mut uic = (self.time == 0.
            && self.config.uic
            && !meyer_start
            && self.config.adaptive
            && self.circuit.traits().osdi
            && matches!(
                method,
                Method::BackwardEuler | Method::SpiceTrap | Method::Gear2
            ))
        .then_some(UicStart {
            h_first: end - self.time,
            largest: 0.,
            escaped: false,
        });
        let first_end = end;
        'retry: for attempt in 0..128 {
            // Release any rejected device image before the next arena write.
            let rejected_image = scratch.endpoint.native.take().is_some();
            let last_alg_err = prev_alg_err.take();
            // Other retry causes invalidate the time bracket.
            let knee = knee_bracket.take();
            if method == Method::Gear2 {
                if let Some(old) = &self.controller.previous {
                    // Keep the parasitic BDF2 root below unity (r < 1 + sqrt(2)).
                    end = end.min(self.time + 2. * (self.time - old.time));
                }
            }
            end = self.circuit.limit_rate_crossings(self.time, end);
            end = self.circuit.limit_line_excursions(self.time, end);
            let h = end - self.time;
            if let Some(capture) = &self.circuit.forensics {
                capture.trial(end, h, method, breakpoint);
            }
            let escaping = uic.take_if(|start| start.escaped).is_some();
            if h <= 0. {
                return Err(error("time step below floating point resolution"));
            }
            // Only the first attempt may probe the preceding step's factor.
            if attempt == 0 {
                self.circuit
                    .begin_newton_step(self.cross_step_chords(method));
                self.circuit.restore_accepted_trial(&self.accepted.native)?;
            } else {
                self.circuit.clear_stage_tangent();
                self.restore_retry(rejected_image)?;
            }
            self.circuit
                .begin_linear_trial(self.config.sqrt2_ladder() && end == cap);
            scratch.repair_origin = false;
            if let Some(config) = self.circuit.tral {
                let c = &self.circuit;
                let image = self
                    .accepted
                    .tral
                    .as_ref()
                    .filter(|_| c.same_devices(&self.accepted.circuit));
                let motion = if c.stateful() {
                    config.rho_v
                } else {
                    0.5 * config.rho_v
                };
                let needs_repair = || {
                    image.is_some_and(|im| im.anchors.iter().flatten().any(|a| a.step != im.step))
                };
                // Land on the native charge law before the corner clears
                // previous and the LTE stencil. A later wake cannot remove
                // a fixed Q_exact - Q_affine from the accepted DAE by
                // cutting h. Recompute landing on every retry.
                let landing = knee.is_some()
                    || (end == cap && (breakpoint_cap || cap != original_cap || c.is_corner(end)));
                // Preserve individual limiter wakes and fixed-step defect
                // certification on intrinsic-only networks at the reference
                // tolerance. Explicit storage (including floating plates)
                // or tighter tolerances always require the exact landing.
                // Trap and Gear drop their history at a corner. Keep the
                // outgoing Euler sample native too. The next step uses it
                // with either native dense-output charges or the BDF2 stencil.
                let multistep_start =
                    matches!(self.config.method, Method::Gear2 | Method::SpiceTrap)
                        && self.config.adaptive
                        && self.controller.previous.is_none()
                        && self.time > 0.
                        && c.is_corner(self.time);
                let exact_corner = (landing || multistep_start)
                    && (self.config.rtol.min(c.newton_tolerances()[0]) < 1e-4
                        || !c.history_capacitors().is_empty()
                        || (self.config.adaptive && !c.stateful()));
                let sync = sync_tral || end == limit || exact_corner;
                scratch.repair_origin = sync_tral
                    && lte_rejected
                    && !config.certify
                    && self.adaptive_analog()
                    && method == Method::BackwardEuler
                    && needs_repair();
                if !self.latency_step_policy(c) {
                    // Reference stepping uses motion on any unknown, even at a stop.
                    // Wake pure devices together for one repair step, but
                    // let private limiters wake individually.
                    let moving = c.tral_motion_eligible()
                        && self.controller.previous.as_ref().is_some_and(|prev| {
                            prev.x
                                .iter()
                                .zip(self.x.iter())
                                .any(|(a, b)| (a - b).abs() > motion)
                        });
                    // A synchronized TRAL trial still owns the endpoint and
                    // disables ordinary native Newton probes. With a native
                    // landing and no stale anchors to repair, use the same
                    // unlimited balance checks as a non-TRAL restart.
                    let native_restart = multistep_start && exact_corner;
                    if (!moving && !native_restart) || needs_repair() {
                        c.begin_full_tral(
                            image,
                            end,
                            sync || (moving && !c.stateful()),
                            self.config.rtol,
                        );
                    }
                } else if governed && governor.paused() {
                    // Wake dormant charge once before dropping the image.
                    // Otherwise skip even motion analysis and anchor capture
                    // until the exact step just before the next latent probe.
                    if governor.seed_probe() || needs_repair() {
                        c.begin_tral(image, end, true);
                    }
                } else if sync
                    || !failed_storage.is_empty()
                    || needs_repair()
                    || !self.tral_components_moving(scratch, motion)?
                {
                    c.begin_tral(image, end, sync);
                    if !sync && !failed_storage.is_empty() {
                        c.wake_tral_storage(&mut failed_storage);
                    }
                }
            }
            // The interpolated bias is valid for just this retry. An event,
            // ringing cut or Newton failure must never reuse it.
            let seed = prediction;
            if seed == Prediction::LteRetry {
                prediction = Prediction::History;
            }
            scratch.stage_iterations = 0;
            let fallbacks = TrialFallbacks {
                circuit: &self.circuit,
                saved: self.circuit.reduced_failures(),
                accepted: false,
            };
            let trial =
                self.trial_with_scratch(end, method, force_restart, seed, &device_noise, scratch);
            if let Some(before) = ring_refactors.take() {
                // Gear retries have one stage. Its report includes non-native
                // Newton solves, which the OSDI histogram omits.
                scratch.ringing_profile.ring_retry_newton_iters += scratch.stage_iterations as u64;
                scratch.ringing_profile.ring_retry_refactors +=
                    self.circuit.sparse_calls().1.saturating_sub(before);
            }
            if trial.is_err() {
                self.circuit.finish_tral();
            }
            // A failed ringing probe rejects the whole interval, just like
            // a failed stage. Only retry at a strictly earlier endpoint.
            let cutback = || {
                let shorter =
                    self.time + self.config.retry_step(h * 0.25).max(self.config.min_step);
                (h > self.config.min_step && shorter > self.time && shorter < end)
                    .then_some(shorter)
            };
            let can_retry = |e: &TrialFailure| {
                self.config.adaptive
                    && attempt < 127
                    && !crate::circuit::is_fatal_osdi_error(&e.cause)
            };
            let mut reject_newton = |stats: &mut Stats| {
                stats.rejection_reasons.newton += 1;
                numerical_rejects += 1;
                sync_tral |= numerical_rejects >= 2;
            };
            let Trial {
                probe_rates,
                hashed,
                floating_group,
                smooth_mx,
                source_jump,
                mut voltage_jump,
                restart_after_decay,
                max_c_igid_squared,
                first,
                stage,
                middle,
                last,
                method: step_method,
                error: err,
                lte_failure,
                algebraic_only,
                metrics,
                tral,
                start_storage,
                repaired_history,
            } = match trial {
                Ok(r) => r,
                Err(e) => {
                    // Discard failed pivots and native stamp deltas before retry.
                    self.circuit.reset_trial_caches(true);
                    // Neither its fallbacks nor its successes were accepted.
                    drop(fallbacks);
                    e.record(&mut self.stats.failures, h, &mut scratch.storage_failure);
                    // A predictor can cross a cutoff even at the minimum step.
                    // Retry once from the accepted bias (or the TR stage), keeping
                    // the integration stencil, noise interval and LTE test intact.
                    let retry_bias = e.predicted && self.circuit.traits().nonlinear();
                    // A nonlinear charge projection at the corner can be
                    // singular independently of h. Euler needs no outgoing
                    // slope, so try it once before cutting the interval.
                    let retry_euler = method == Method::TrBdf2
                        && !noise_restart
                        && (self.config.method == Method::Gear2
                            || (self.adaptive_analog()
                                && self.circuit.has_isolated_charge_knees()))
                        && !retry_bias;
                    let retry_end = cutback();
                    // Retry the original interval only after the normal
                    // Newton path would have returned a terminal error.
                    let exhausted = !retry_bias && !retry_euler && retry_end.is_none();
                    let retry_rails = (exhausted || !self.config.adaptive)
                        && attempt < 127
                        // A few minimum steps can pass before the same
                        // cancellation stalls the initial interval.
                        && !self.config.uic
                        && self.time < self.config.initial_step
                        && !lte_rejected
                        && matches!(&e.cause, crate::api::AmsError::ProtocolViolation(msg) if msg == "Newton iteration limit")
                        && e.newton_time.is_some()
                        && self.circuit.retry_rail_rows(None);
                    if retry_rails {
                        end = first_end;
                        bracket = None;
                        prediction = Prediction::Off;
                    } else if exhausted || !can_retry(&e) {
                        return Err(e.terminal(self));
                    } else if retry_bias {
                        prediction = Prediction::Off;
                    } else if retry_euler {
                        method = if self.config.method == Method::Gear2 {
                            Method::Gear2
                        } else {
                            Method::BackwardEuler
                        };
                        bracket = None;
                    } else {
                        let retry_end = retry_end.unwrap();
                        end = uic
                            .as_mut()
                            .filter(|_| e.newton_time.is_some())
                            .and_then(|start| start.escape(retry_end - self.time))
                            .unwrap_or(retry_end);
                        bracket = None;
                    }
                    if e.newton_time.is_some() {
                        reject_newton(&mut self.stats);
                    } else {
                        self.stats.rejection_reasons.other += 1;
                    }
                    self.stats.rejected += 1;
                    continue;
                }
            };
            let endpoint = &mut scratch.endpoint;
            if h > endpoint.bound_step || h > self.accepted.bound_step {
                let bound = endpoint.bound_step.min(self.accepted.bound_step);
                let target = self.time + bound;
                end = if target - self.time > bound {
                    target.next_down()
                } else {
                    target
                };
                self.stats.rejection_reasons.bound_step += 1;
                self.stats.rejected += 1;
                bracket = None;
                scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                continue;
            }
            // A discontinuity in dQ/dV is a current corner, even for a
            // smooth drive. Land on it before publishing a multistep current
            // and restart on the outgoing segment as at a source corner.
            let mut knees = Vec::new();
            let mut project_knee = false;
            let track_knees = charge_control
                && matches!(
                    method,
                    Method::SpiceTrap | Method::Gear2 | Method::BackwardEuler
                );
            let charge_corner = if track_knees
                || (self.adaptive_analog() && self.circuit.has_isolated_charge_knees())
            {
                let _crossings = Integrate::ChargeCrossings.enter();
                self.circuit
                    .charge_crossings(&first, &last)
                    .filter(|(_, k)| track_knees || k.isolate)
                    .inspect(|&(excess, knee)| {
                        // A free plate can jump at constant charge. Across an
                        // independent voltage source, one-step methods only
                        // need isolation, not a second current sample. Keep
                        // projection if any coincident knee needs a restart.
                        let [p, n] = knee.terminals;
                        project_knee |= track_knees || !self.circuit.is_prescribed_voltage(p, n);
                        // Only an endpoint at the knot needs an explicit side.
                        // Past it (e.g. at the step floor), use the actual slope.
                        if excess == 0. {
                            knees.push(knee);
                        }
                    })
                    .max_by(|a, b| a.0.total_cmp(&b.0).then(a.1.isolate.cmp(&b.1.isolate)))
            } else {
                None
            };
            // On a flat segment the voltage can jump at constant charge.
            // Isolate the crossing in time and transfer the remaining charge
            // with a one-step formula, without the incoming current history.
            let isolate = charge_corner.is_some_and(|(_, k)| k.isolate) && self.adaptive_analog();
            if let Some((excess, corner)) = charge_corner.filter(|_| !isolate) {
                // Just short of a knot, another chord can make h so small
                // that rounding Q alone spoils (Q_new - Q_old) / h. Only
                // the two plates of the selected knee constrain this retry.
                let resolution = corner
                    .terminals
                    .map(|n| self.circuit.residual_row(n))
                    .into_iter()
                    .filter(|&n| n != crate::GROUND)
                    .fold(floor, |dt, Node(i)| {
                        dt.max(
                            2048. * f64::EPSILON * self.accepted.q[i].abs()
                                / self.circuit.flow_atol(i),
                        )
                    });
                let knee_floor = resolution.max(64. * f64::EPSILON * end.abs());
                let low = knee.map_or(self.time, |(low, _, _)| low);
                if excess > 0. && end - low > landing_tol && h > knee_floor {
                    // Try the voltage chord once. A large increase in dQ/dV
                    // flattens V(t) beyond the knee, so repeated chords from
                    // the start can make arbitrarily little progress. Use
                    // the two crossed endpoints for a safeguarded secant.
                    let target = if let Some((_, high, previous)) = knee {
                        let root = end - (high - end) * excess / (previous - excess);
                        let width = end - low;
                        if root > low + 0.25 * width && root < end - 0.25 * width {
                            root
                        } else {
                            low + 0.5 * width
                        }
                    } else {
                        self.time + h / (1. + excess)
                    };
                    let target = target.max(self.time + knee_floor);
                    if target < end {
                        knee_bracket = Some((low, end, excess));
                        end = target;
                        bracket = None;
                        scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                        continue;
                    }
                }
            } else if let Some((_, high, excess)) = knee.filter(|_| !isolate) {
                // The reintegrated endpoint is still before the first knee.
                knee_bracket = Some((end, high, excess));
                end = if high - end <= landing_tol {
                    high
                } else {
                    end + 0.5 * (high - end)
                };
                scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                continue;
            }
            let euler = step_method == Method::BackwardEuler;
            if let Some(start) = &mut uic {
                if euler {
                    start.largest = start.largest.max(h);
                }
            }
            // Bracket a discrete voltage or ddt argument transition before
            // transferring charge in one implicit Euler interval. A smooth
            // LTE estimate across an impulse is independent of its width.
            // Delay taps store launch segments even in a circuit with
            // no charge storage. Bracket discrete levels there too: no
            // extrapolation of the previous slope can predict a jump.
            let check_steps = self.adaptive_analog()
                && (self.circuit.has_storage() || self.circuit.tap_histories().next().is_some());
            let native_steps = if check_steps && self.circuit.traits().osdi {
                self.circuit.native_voltage_steps(end, &first, &last)?
            } else {
                Vec::new()
            };
            let behavioral_step =
                check_steps && self.circuit.voltage_steps(&first, &last).next().is_some();
            let voltage_step = behavioral_step || !native_steps.is_empty();
            // Both asserting and releasing an idt reset change the equation.
            // A clamped endpoint has zero rate. Confirm the change with the
            // model tangents so a smooth zero crossing keeps its LTE test.
            let c = &self.circuit;
            let integral_reset = self.adaptive_analog()
                && c.implicit_rows().iter().any(|&i| {
                    let (a, b) = (self.accepted.qdot[i], -endpoint.flow[i]);
                    let tol = c.flow_atol(i);
                    (a.abs() <= tol || b.abs() <= tol)
                        && (a != b || self.accepted.q[i] != endpoint.charge[i])
                })
                && {
                    c.native_restore(&self.accepted.native)?;
                    let before = c.clamped_integrals(self.time, &first)?;
                    c.native_restore(&self.accepted.native)?;
                    let after = c.clamped_integrals(end, &last)?;
                    c.native_restore(&endpoint.native)?;
                    before != after
                };
            let impulse = voltage_step
                || integral_reset
                || (self.adaptive_analog()
                    && c.derivative_steps(self.time, &first, end, &last)
                        .next()
                        .is_some());
            // Resolve smooth switch transitions on the configured method.
            let refine_switch = check_steps
                && !self.sampled_clock
                && h > self.behavioral_step_resolution()
                && c.unresolved_switch_band(&first, &last);
            if impulse || isolate || refine_switch {
                let resolution = self.behavioral_step_resolution();
                // A multistep restart is tagged Euler but uses startup LTE.
                // Behavioral steps need the row-specific embedded check too.
                if h > resolution
                    || !euler
                    || (isolate && method == Method::SpiceTrap)
                    || (behavioral_step && method != Method::BackwardEuler)
                {
                    if h > resolution {
                        end = self.time.midpoint(end);
                    }
                    if isolate || h <= resolution {
                        method = Method::BackwardEuler;
                    }
                    bracket = None;
                    self.stats.rejected += 1;
                    self.stats.rejection_reasons.other += 1;
                    scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                    continue;
                }
            }
            let waive_lte = (escaping || impulse || junction_start) && euler && !behavioral_step;
            let err = if waive_lte { err.min(1.) } else { err };
            if let Some(top) = lte_failure.filter(|_| !waive_lte) {
                // Save the converged candidate before the retry changes end,
                // recycles last and rolls the device arenas back.
                #[cfg(test)]
                if let Some(trace) = &mut scratch.replay_rejections {
                    trace.push(crate::circuit::f0_replay::State::rejected(
                        c,
                        end,
                        &last,
                        &endpoint.native,
                    ));
                }
                self.stats.failures.record(end, h, Failure::Lte(top));
                // A forward-biased junction can discharge its initial
                // overdrive inside the smallest interval. Only after LTE
                // exhausts the mesh, transfer that charge in one converged
                // Euler step and restart without the singular left slope.
                // Bound the step by the first target (including events).
                if self.time == 0.
                    && h <= floor
                    && floor <= 1e-18
                    && lte_rejected
                    && (!algebraic_only || c.has_inductors())
                    && self.adaptive_analog()
                    && (self.config.uic || !c.dc_clamps().is_empty())
                    && !c.traits().osdi
                    && c.has_pn_junctions()
                {
                    junction_start = true;
                    method = Method::BackwardEuler;
                    // Leave room for the following embedded midpoint to
                    // resolve the decaying current above the step floor.
                    end = first_end.min(floor / self.config.rtol).min(1e-17);
                    self.stats.rejected += 1;
                    self.stats.lte_rejected += 1;
                    scratch.recycle_trial(c, &self.config, stage, last);
                    continue;
                }
                // DD3 straddles two different charge slopes. Once the
                // crossing is time-resolved, retry the same interval with
                // Euler's embedded storage and port quadrature.
                let retry_knee = charge_corner.is_some()
                    && matches!(step_method, Method::SpiceTrap | Method::Gear2)
                    && h <= self.behavioral_step_resolution()
                    && self.adaptive_analog();
                // A persistent algebraic error can be independent of h.
                // Retry this same interval with Euler and recheck all LTEs.
                let algebraic_trap = step_method == Method::SpiceTrap && algebraic_only;
                let restart = algebraic_trap
                    && attempt >= 1
                    && last_alg_err.is_some_and(|prev| err >= 0.9 * prev);
                if (!restart && !retry_knee && h <= self.config.min_step) || attempt == 127 {
                    let reason = if h <= self.config.min_step {
                        "LTE tolerance at minimum step"
                    } else {
                        "LTE retry limit"
                    };
                    return Err(self.stats.failures.attach(&self.circuit, error(reason)));
                }
                if retry_knee {
                    method = Method::BackwardEuler;
                } else if restart {
                    force_restart = true;
                } else {
                    prev_alg_err = algebraic_trap.then_some(err);
                    let reduction = if !self.config.adaptive {
                        // Use reproducible dyadic substeps on the clock mesh.
                        0.5
                    } else if reduced
                        && step_method == Method::SpiceTrap
                        && self.controller.charge_history.len() == 2
                    {
                        // Use the order of the filled DD3 stencil. A
                        // square-root cut can cost multiple recovery steps.
                        (0.85 / detmath::cbrt(err)).clamp(0.1, 0.8)
                    } else if switching_control {
                        // A restart or a rate-limited row can scale only
                        // quadratically. Leave margin on the retry as the
                        // endpoint and its tolerance both move with h.
                        (0.8 / detmath::sqrt(err)).clamp(0.05, 0.8)
                    } else if charge_control {
                        detmath::sqrt(err).recip().clamp(0.1, 0.9)
                    } else {
                        (0.85 * detmath::pow(err, -1. / 3.)).clamp(0.1, 0.8)
                    };
                    let retry_h = self.config.retry_step(h * reduction);
                    // A fractional cut can round back to the same endpoint
                    // even when a shorter representable step is available.
                    let retry_end = (self.time + retry_h)
                        .min(end.next_down())
                        .max(self.time + floor);
                    if retry_end <= self.time || retry_end >= end {
                        return Err(self.stats.failures.attach(
                            &self.circuit,
                            error("LTE tolerance at minimum representable step"),
                        ));
                    }
                    if mx
                        && prediction != Prediction::Off
                        && self.circuit.traits().nonlinear()
                        && matches!(step_method, Method::SpiceTrap | Method::Gear2)
                        && bracket.is_none()
                        && charge_corner.is_none()
                        && !source_jump
                        && !self.circuit.is_corner(end)
                        && Arc::ptr_eq(&first, &self.x)
                    {
                        // Interpolate voltages only. The retry rebuilds the
                        // complete history and restores the accepted native image.
                        let ratio = (retry_end - self.time) / h;
                        let mut range = PredictionRange::default();
                        self.circuit.fill_active(&mut scratch.bias, |i| {
                            let value = first[i] + ratio * (last[i] - first[i]);
                            range.include(value - first[i]);
                            value
                        });
                        self.circuit
                            .limit_prediction(&first, &mut scratch.bias, range);
                        prediction = Prediction::LteRetry;
                    }
                    end = retry_end;
                }
                self.stats.rejected += 1;
                // Shrinking the step cannot resolve a change from affine
                // to exact charge. Wake dormant models and repair their
                // history on the retry before testing the Gear stencil.
                numerical_rejects += 1;
                sync_tral |= numerical_rejects >= 2;
                if scratch.lte.track_tral {
                    // Keep the union across retries, never across accepted
                    // steps. A device woken earlier still needs its repair.
                    failed_storage.resize(self.circuit.truncation_size(), false);
                    for chunk in &scratch.lte.rankings {
                        for &i in &chunk.failed_charge {
                            failed_storage[i] = true;
                        }
                    }
                } else {
                    sync_tral |=
                        method == Method::Gear2 && !self.latency_step_policy(&self.circuit);
                }
                lte_rejected = true;
                self.stats.lte_rejected += 1;
                if setup.is_some() {
                    match step_method {
                        Method::Gear2 => scratch.ringing_profile.gear_lte_rejects += 1,
                        Method::SpiceTrap => scratch.ringing_profile.trap_lte_rejects += 1,
                        _ => {}
                    }
                }
                self.stats.rejection_reasons.lte += 1;
                bracket = None;
                if algebraic_only
                    && matches!(method, Method::BackwardEuler | Method::TrBdf2)
                    && end - self.time <= self.behavioral_step_resolution()
                    && self.circuit.has_storage()
                {
                    scratch.rejected_edge = Some(last);
                    scratch.recycle_stage(&self.circuit, &self.config, stage);
                } else {
                    scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                }
                continue;
            }
            // A reduced Gear stencil (including temporary damping) can
            // also overshoot at recovery. Drop its old slope on retry.
            let decay = step_method == Method::Gear2
                && if reduced {
                    self.config.errpreset == ErrPreset::Liberal
                        && self.circuit.has_diffusion()
                        && (0..self.circuit.physical_unknowns())
                            .any(|i| self.diffusion_overshoot(i, &last, -endpoint.flow[i]))
                } else {
                    self.config.method == Method::Gear2
                        && self.gear_decay_overshoot(h, &last, endpoint)
                };
            let ring_err = if smooth_mx {
                scratch.lte.unscaled_peak / self.config.errpreset.budget()
            } else {
                err
            };
            let trap_ringing = if self.config.method == Method::SpiceTrap
                && self.config.noise_seed().is_none()
                && (step_method == Method::SpiceTrap || (!reduced && step_method == Method::Gear2))
            {
                let direct =
                    mx && !matches!(self.circuit.reduced_preset, Some(crate::ReducedPreset::Ax));
                match self.ringing(end, step_method, &last, ring_err, direct, scratch) {
                    Ok(verdict) => verdict,
                    Err(e) => {
                        // Discard the probe's factors and limiter deltas even
                        // when the caller resumes after a terminal failure.
                        self.circuit.reset_trial_caches(true);
                        drop(fallbacks);
                        scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                        e.record(&mut self.stats.failures, h, &mut scratch.storage_failure);
                        let Some(shorter) =
                            cutback().filter(|_| can_retry(&e) && e.retryable_probe())
                        else {
                            return Err(e.terminal(self));
                        };
                        reject_newton(&mut self.stats);
                        self.stats.rejected += 1;
                        end = shorter;
                        bracket = None;
                        continue;
                    }
                }
            } else {
                Ringing::Quiet
            };
            if decay || matches!(trap_ringing, Ringing::Retry | Ringing::Refine) {
                if decay {
                    force_restart = true;
                } else if method == Method::SpiceTrap && trap_ringing == Ringing::Retry {
                    method = Method::Gear2;
                    if mx {
                        damping = MX_DAMP_STEPS;
                        let previous = self.controller.previous.as_ref().unwrap();
                        let r = (self.time - previous.time) / h;
                        let ratio =
                            mx_gear_ratio(ring_err, r, self.config.trtol, self.mx_spice_gear());
                        end = end.min(self.time + (ratio * h).max(floor));
                        let retry_end = end.min(self.time + 2. * (self.time - previous.time));
                        let ratio = (retry_end - self.time) / h;
                        if setup.is_some() {
                            scratch.ringing_profile.ring_gear_retries += 1;
                            scratch.ringing_profile.ring_retry_h_ratio_sum += ratio;
                            ring_refactors = Some(self.circuit.sparse_calls().1);
                        }
                        if matches!(
                            self.circuit.reduced_preset,
                            Some(crate::ReducedPreset::Mx { .. })
                        ) && prediction != Prediction::Off
                            && self.circuit.traits().nonlinear()
                            && bracket.is_none()
                            && !source_jump
                            && !self.circuit.is_corner(self.time + h)
                            && Arc::ptr_eq(&first, &self.x)
                        {
                            // Reuse voltage only. Leave overshooting rows at
                            // accepted bias. Rollback and Gear history are
                            // rebuilt by the ordinary one-shot retry path.
                            let mut range = PredictionRange::default();
                            self.circuit.fill_active(&mut scratch.bias, |i| {
                                let (x, y) = (first[i], last[i]);
                                if self.circuit.source_branch(i)
                                    || opposed(x, y)
                                    || (self.circuit.differential(i)
                                        && (opposed(x - previous.x[i], y - x)
                                            || opposed(
                                                self.accepted.q[i],
                                                scratch.endpoint.charge[i],
                                            )
                                            || opposed(
                                                self.accepted.qdot[i],
                                                -scratch.endpoint.flow[i],
                                            )))
                                {
                                    x
                                } else {
                                    let value = x + ratio * (y - x);
                                    range.include(value - x);
                                    value
                                }
                            });
                            self.circuit
                                .limit_prediction(&first, &mut scratch.bias, range);
                            prediction = Prediction::LteRetry;
                            if setup.is_some() {
                                scratch.ringing_profile.ring_seeded += 1;
                            }
                        }
                    } else {
                        damping = if reduced && self.config.errpreset != ErrPreset::Liberal {
                            1
                        } else {
                            3
                        };
                        // Preserve the strict reduced mesh's retry policy.
                        if reduced && err > 0.2 {
                            end = end.min(self.time + (0.25 * h).max(floor));
                        }
                    }
                } else {
                    // Subdivide a magnetic transient on Trap, or a BDF2
                    // overshoot that survived the initial switch to Gear.
                    let shorter = self.time + (0.5 * h).max(self.config.min_step);
                    if shorter >= end || shorter <= self.time {
                        // At the smallest representable/allowed step, discard
                        // the parasitic multistep component with a BE restart.
                        force_restart = true;
                    } else {
                        end = shorter;
                    }
                }
                self.stats.rejection_reasons.ringing += 1;
                self.stats.rejected += 1;
                bracket = None;
                scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                continue;
            }
            let sampling = Other::EndpointSample.enter();
            let mut s = DenseStep {
                start: self.time,
                end,
                middle,
                first,
                stage,
                last: hashed.as_ref().map_or_else(
                    || scratch.solution.sample::<false>(&self.circuit, &last),
                    |(state, _)| state.clone(),
                ),
                method: step_method,
            };
            self.circuit.recycle_endpoint(last);
            // Trap and Gear history can ring even on the first flat step
            // after a jump. Replace only curves that escape the solved
            // levels, before guards, replay and measurements share them.
            // Only grounded discrete laws and their resistive taps qualify.
            // A gated sine or a floating source can have a smooth peak.
            for &pin in self.circuit.stepped_voltage_pins() {
                let q = s.polynomial(pin);
                let u = -0.5 * q.b / q.a;
                if (0. ..1.).contains(&u) && s.node_at(pin, u) != s.bounded_node_at(pin, u) {
                    let i = pin.0;
                    s.stage[i] = s.first[i] + middle * (s.last[i] - s.first[i]);
                }
            }
            if impulse && self.circuit.has_storage() {
                // Euler's branch current is the average that transfers the
                // charge. Hold it over this interval, then recover the finite
                // outgoing current by projecting the new charge below.
                let mut switched = self
                    .circuit
                    .derivative_steps(self.time, &self.x, end, &s.last)
                    .filter_map(|law| match law {
                        crate::DerivativeLaw::SwitchedVoltage(row) => Some(row),
                        _ => None,
                    })
                    .peekable();
                let meters = (voltage_step || switched.peek().is_some()).then(|| {
                    self.circuit
                        .stepped_charge_meters(&self.accepted.q, &scratch.endpoint.charge)
                });
                for row in self
                    .circuit
                    .voltage_steps(&self.x, &s.last)
                    .chain(native_steps)
                    .chain(switched)
                    .chain(meters.into_iter().flatten())
                {
                    Arc::make_mut(&mut s.first)[row.0] = s.last[row.0];
                    s.stage[row.0] = s.last[row.0];
                }
            }
            drop(sampling);
            let events_timer = Integrate::Events.enter();
            let mut guards = self.guards.clone();
            let mut events = report.batch();
            let mut cut = f64::INFINITY;
            let merged_corner = (cap != original_cap || adjacent_stop) && end == cap;
            let smooth_end = !merged_corner
                && end != cell_end
                && self.next_step_break(limit) != Some(end)
                && !self.circuit.arrival_near(end);
            let mut assignments = vec![];
            let mut at_start = false;
            // Reintegrating can move the dense root behind the last
            // uncrossed endpoint by more than the time tolerance. The
            // crossed end of a converged bracket is then the landing.
            bracket = bracket.filter(|p| p.0 < end);
            let low = bracket.map_or(self.time, |p| p.0);
            let landed = |t: f64| end - t.max(low) <= landing_tol;
            guards.try_update_memory(|g| {
                let mut e = g.observe_interval(&s, smooth_end)?;
                if g.invasive {
                    if let Some(e) = e.first() {
                        if e.time > self.time {
                            cut = cut.min(e.time)
                        }
                    }
                }
                if !g.actions().is_empty() {
                    at_start |= e.iter().any(|event| event.time == self.time);
                    if !e.is_empty() {
                        assignments.extend_from_slice(g.actions());
                        // Stateful publications and their physical assignments
                        // have the same accepted mesh timestamp.
                        for edge in &mut e {
                            if edge.time > self.time && landed(edge.time) {
                                edge.time = end;
                            }
                        }
                    }
                }
                events.extend(g, e);
                Ok(())
            })?;
            if at_start {
                cut = self.time;
            }
            let mut switch_landing = vec![];
            // A rounded endpoint can fall a few ulps before a threshold.
            // Leave room to isolate the crossing on the next step instead
            // of forming a charge difference across that tiny interval.
            let slack = if snap_switch {
                self.endpoint_roundoff(end, h).min(0.01 * h)
            } else {
                (64. * f64::EPSILON * end).min(0.01 * h)
            };
            let left_slack = (8. * f64::EPSILON * self.time).min(0.01 * h);
            let mut near_switch = false;
            for (i, sw) in self.circuit.switches.iter().enumerate() {
                if let Some((p, n)) = sw.discrete_control() {
                    let level = sw.threshold + if sw.on { -sw.hysteresis } else { sw.hysteresis };
                    let g = |u| s.node_at(p, u) - s.node_at(n, u) - level;
                    // A comparator already has a bracketed Euler landing. Its
                    // two levels do not define a continuous threshold crossing.
                    if voltage_step && self.circuit.stepped_control(p, n) {
                        continue;
                    }
                    let poly = Quadratic::through(g(0.), g(s.middle), g(1.), s.middle);
                    if charge_control && end < cap && bracket.is_none() && h >= 2. * floor {
                        let slope = 2. * poly.a + poly.b;
                        near_switch |= (slope > 0.) != sw.on
                            && opposed(g(1.), slope)
                            && g(1.).abs() * h <= slope.abs() * slack;
                    }
                    // A fixed event mesh may end just short of an exact
                    // crossing. Use one canonical time for complementary contacts.
                    let slope = 2. * poly.a + poly.b;
                    let snap = snap_switch
                        && slope != 0.
                        && (slope > 0.) != sw.on
                        && g(1.).abs() * h <= slope.abs() * slack
                        && (smooth_end
                            || (self.event_shooting
                                && end != cell_end
                                && self.circuit.prescribed_ramp(p, n, end)));
                    for u in poly.roots().into_iter().chain(snap.then_some(1.)) {
                        let slope = 2. * poly.a * u + poly.b;
                        if slope != 0. && (slope > 0.) != sw.on {
                            // Unless a prescribed ramp continues through the
                            // corner, only the outgoing segment distinguishes
                            // a crossing from a touch at threshold.
                            if !smooth_end
                                && !snap
                                && g(1.) == 0.
                                && (2. * poly.a + poly.b) * slope > 0.
                            {
                                continue;
                            }
                            let mut t = s.time_at(u);
                            // At a corner only the outgoing segment can
                            // confirm a crossing. Avoid a one-ulp tail.
                            if t - self.time <= left_slack {
                                t = self.time;
                            } else if snap && end - t <= slack {
                                t = end;
                            }
                            if t <= cut {
                                if t < cut {
                                    switch_landing.clear()
                                }
                                cut = t;
                                switch_landing.push(i)
                            }
                            break;
                        }
                    }
                }
            }
            if near_switch && !cut.is_finite() {
                end = self.time + 0.5 * h;
                scratch.recycle_stage(&self.circuit, &self.config, s.stage);
                continue;
            }
            if cut == self.time && (at_start || !switch_landing.is_empty()) {
                drop(fallbacks);
                self.commit_left(
                    at_start.then_some(&s),
                    &switch_landing,
                    &mut initial_events,
                    &mut scratch.source,
                )?;
                if let Some(resets) = &mut left_resets {
                    resets.push(self.circuit.clone());
                }
                // A zero-time switch or guard assignment can change the accepted bias.
                if self.config.noise_seed().is_some() {
                    device_noise = self.prepare_noise(&mut initial_events)?;
                }
                if self.controller.previous.is_none() && self.config.method == Method::SpiceTrap {
                    damping = 0;
                    method = Method::SpiceTrap;
                    force_restart = false;
                }
                bracket = None;
                end = end.min(self.next_step_break(limit).unwrap_or(end));
                scratch.recycle_stage(&self.circuit, &self.config, s.stage);
                continue 'retry;
            }
            if cut.is_finite() && !landed(cut) {
                bracket = Some((low, end));
                end = if cut > low {
                    (cut + landing_tol * 0.25).min(end)
                } else {
                    low + 0.5 * (end - low)
                };
                scratch.recycle_stage(&self.circuit, &self.config, s.stage);
                continue;
            }
            if !cut.is_finite() {
                if let Some((_, high)) = bracket {
                    // Reintegrating to a dense root may land on its near side.
                    // Keep the original crossed endpoint as the upper bracket.
                    if end < high {
                        bracket = Some((end, high));
                        end = if high - end <= landing_tol {
                            high
                        } else {
                            end + 0.5 * (high - end)
                        };
                        scratch.recycle_stage(&self.circuit, &self.config, s.stage);
                        continue;
                    }
                }
            }
            // The guards and switches need dense output, but only the
            // final landing needs immutable charge and rate histories.
            let sampling = Other::EndpointSample.enter();
            let endpoint = &mut scratch.endpoint;
            let q = endpoint.charge.accepted(&mut scratch.charge);
            let qdot = scratch.rate.sample::<true>(&self.circuit, &endpoint.flow);
            let mut sample = Accepted {
                initial_dc: false,
                startup_dc: None,
                bound_step: endpoint.bound_step,
                native: endpoint.native.take(),
                tral,
                // An impulse retry can switch to Euler after charge_control
                // was chosen. Only a trial that took a truncation sample
                // has the device-local charges needed by the next stencil.
                truncation: start_storage.is_some().then(|| {
                    endpoint
                        .native_truncation
                        .take()
                        .unwrap_or_else(|| q.clone())
                }),
                time: end,
                x: s.last.clone(),
                circuit: self.circuit.clone(),
                q,
                qdot,
            };
            drop(sampling);
            sample.circuit.accept_wave_step(&s, merged_corner)?;
            if !self.circuit.event_bindings.is_empty() {
                self.circuit
                    .schedule_timers(&mut assignments, self.time, end);
            }
            let mut post = None;
            let line_jump = self.circuit.line_jump_arrives(end);
            let ramp_end = self
                .circuit
                .norton_drives
                .iter()
                .any(|r| r.end == end && r.start < end);
            let slope_change =
                impulse || (ramp_end || project_knee) && self.circuit.needs_slope_projection();
            let mut slope_only = false;
            if source_jump
                || slope_change
                || line_jump
                || !self.circuit.switches.is_empty()
                || !assignments.is_empty()
            {
                let seed = crate::JumpSeed {
                    x_minus: s.last.clone(),
                    q_minus: sample.q.clone(),
                };
                // Project the pulse and other events onto their right limits,
                // but publish the incoming PWL levels until the next step.
                let mut circuit = sample
                    .circuit
                    .before_pwl_jump(self.time..end, end)
                    .unwrap_or_else(|| sample.circuit.clone());
                Self::land_switches(&mut circuit, &switch_landing, &s.last, snap_switch);
                let changed = apply_assignments(
                    &mut circuit,
                    &assignments,
                    &s.last,
                    end,
                    self.config.min_step,
                    false,
                )?;
                let switch_event = circuit.update_switches(&s.last) || !switch_landing.is_empty();
                let event = switch_event || changed || source_jump || line_jump;
                if event || slope_change {
                    slope_only = !event;
                    let held = self.controller.noise_cell.as_ref();
                    let early_tap = end < cell_end
                        && held.is_some_and(|cell| cell.end_at(end) == end)
                        && self.circuit.tap_corner(end);
                    // A switch or delayed arrival can move a dependent voltage
                    // law even with constant supplies. Project its output path
                    // while conserving free plates and floating supernode sums.
                    let mut projection = EventProjection {
                        knees: &knees,
                        sources: voltage_jump
                            .then(|| circuit.voltage_jump_sources())
                            .transpose()?,
                        ..EventProjection::internal()
                    };
                    if switch_event || line_jump {
                        projection.after_switch(&circuit)?;
                    }
                    let kind = if slope_only || early_tap {
                        JumpKind::HoldCurrent(held)
                    } else {
                        JumpKind::Event(held)
                    };
                    let (mut accepted, cell) = settle_events(
                        &mut circuit,
                        &mut guards,
                        end,
                        &seed,
                        &mut projection,
                        &self.config,
                        kind,
                        &mut events,
                    )?;
                    voltage_jump = projection.sources.is_some();
                    accepted.circuit.clear_source_limit();
                    self.restore_hysteresis(&mut accepted, &switch_landing);
                    // Euler already recorded a fixed-time voltage step. When
                    // settling preserves the electrical state, retain the
                    // empty device lists shared with the adjoint recording.
                    if slope_only
                        && voltage_step
                        && self.circuit.switches.is_empty()
                        && self.circuit.channels.is_empty()
                        && self
                            .circuit
                            .prescribed_voltage_step(&self.x, &s.last, &accepted.x)
                    {
                        accepted.circuit.switches.clone_from(&self.circuit.switches);
                        accepted.circuit.channels.clone_from(&self.circuit.channels);
                    }
                    post = Some((accepted, cell));
                }
            }
            drop(events_timer);
            let _commit = Integrate::Commit.enter();
            // Every retry, cut and event projection is now resolved. Use the
            // right limit for a jump and publish the post-accept snapshot.
            let terminal_history = self
                .circuit
                .terminal_history
                .as_ref()
                .map(|history| {
                    history.advance(
                        self,
                        &s,
                        probe_rates.as_deref(),
                        post.as_ref().map(|(p, _)| p),
                    )
                })
                .transpose()?;
            let endpoint = post.as_mut().map_or(&mut sample, |(accepted, _)| accepted);
            endpoint
                .circuit
                .check_island_charge(&endpoint.x, &endpoint.q)?;
            endpoint.circuit.native_accept(end, &mut endpoint.native)?;
            endpoint.circuit.accept_dormancy(
                &self.x,
                &endpoint.x,
                endpoint.truncation.as_deref(),
            )?;
            fallbacks.accept();
            let native_corner = endpoint.circuit.native_events()
                && endpoint
                    .native
                    .iter()
                    .flat_map(|s| s.iter())
                    .any(|(_, image)| image.discontinuity());
            self.guards = guards;
            self.stats.max_c_igid_squared = self.stats.max_c_igid_squared.max(max_c_igid_squared);
            self.stats.failures = Default::default();
            #[cfg(test)]
            {
                scratch.accepted_lte = err;
            }
            if governed {
                let wakes = wake_start.map_or(0, |start| self.tral_stats().defect_wakes - start);
                self.controller.set_governor(governor.accepted(wakes));
                // The governor replaces the transient per-instance cooldown
                // for mx. Only anchors and their ages survive a portable or
                // disk round trip, so use those same inputs on a warm step.
                if let Some(image) = &mut sample.tral {
                    image.cooldown_until = None;
                }
            }
            if setup.is_some() {
                scratch.last_gear = step_method == Method::Gear2;
            }
            self.stats.accepted += 1;
            let previous_h = self
                .controller
                .previous
                .as_ref()
                .map_or(0., |prev| s.start - prev.time);
            let stored = self
                .circuit
                .net_electrical_charge(post.as_ref().map_or(&sample.q, |(a, _)| &a.q));
            let jump = post
                .as_ref()
                .filter(|_| voltage_jump)
                .map(|(a, _)| (sample.q.as_ref(), a.q.as_ref()));
            self.source_charge.commit(
                &s,
                previous_h,
                &self.circuit,
                &mut scratch.source,
                stored,
                jump,
            );
            if let Some(ledger) = &mut scratch.ledger {
                ledger.commit(s.method, h, previous_h, &scratch.charge_defects);
            }
            self.stats.min_accepted = self.stats.min_accepted.min(h);
            self.stats.last_lte = err;
            self.stats.last_linear = metrics;
            if damping > 0 {
                damping -= 1;
                self.stats.damping_steps += 1
            }
            // Arm only on commit, after event cuts. This accepted Trap
            // interval does not count toward the Gear damping budget.
            if trap_ringing == Ringing::Damp {
                if setup.is_some() {
                    scratch.ringing_profile.damps += 1;
                }
                damping = if mx { 1 } else { CX_DAMP_STEPS };
            }
            // The two Trap controllers share checkpointed increment storage.
            // Only publish the new rate difference after all retries and cuts.
            if self.config.method == Method::SpiceTrap
                && self.config.adaptive
                && self.circuit.has_diffusion()
                && self.config.noise_seed().is_none()
            {
                let delta = Arc::make_mut(&mut self.controller.delta);
                for (i, change) in delta.iter_mut().enumerate() {
                    if self.circuit.diffusion_row(i) {
                        *change = sample.qdot[i] - self.accepted.qdot[i];
                    }
                }
            }
            if method == Method::Trapezoidal {
                let alternating = Arc::make_mut(&mut self.controller.alternating);
                let delta = Arc::make_mut(&mut self.controller.delta);
                for (i, &v) in s.last.iter().enumerate() {
                    let d = v - self.x[i];
                    alternating[i] = if d.abs() > self.circuit.state_atol(i, self.config.atol)
                        && d * delta[i] < 0.
                    {
                        alternating[i] + 1
                    } else {
                        0
                    };
                    if alternating[i] >= 2 {
                        damping = 3;
                        alternating[i] = 0
                    }
                    delta[i] = d;
                }
                if damping > 0 {
                    alternating.fill(0);
                    delta.fill(0.);
                }
            }
            self.controller.set_damping(damping);
            // Avoid detaching empty collections shared with a snapshot.
            if !self.reports.is_empty() || !self.circuit.drivers.is_empty() {
                for r in self.reports.values_mut() {
                    r.begin(s.start, s.end, s.middle)
                }
                self.circuit.account(&s, &mut self.reports);
            }
            self.circuit
                .observe_conservation(&s, &mut self.conservation_stats);
            if !self.norton.is_empty() {
                for ((port, drive), state) in self
                    .circuit
                    .norton_ports()
                    .iter()
                    .zip(self.circuit.norton_drives.iter())
                    .zip(&mut self.norton)
                {
                    for &(u, w) in s.weights() {
                        state.charge += h * w * drive.current(&s, port, u);
                    }
                }
            }
            if !self.current_probes.is_empty() {
                for probe in &mut self.current_probes {
                    probe.observe(&s);
                }
            }
            let jumped = post.is_some();
            let keep_previous = matches!(method, Method::SpiceTrap | Method::Gear2)
                || (method == Method::TrBdf2 && self.config.method == Method::Gear2)
                || charge_control
                || self.bdf_predictor()
                || (self.config.adaptive && self.circuit.tap_histories().next().is_some());
            let corner = keep_previous
                && (integral_reset
                    || native_corner
                    || charge_corner.is_some()
                    || merged_corner
                    || self.circuit.is_corner(end));
            self.x = Arc::clone(&s.last);
            self.time = end;
            let mut post_cell = None;
            self.controller.previous = keep_previous.then(|| ChargeSample {
                time: s.start,
                x: Arc::clone(&s.first),
                q: Arc::clone(&self.accepted.q),
            });
            if let Some(storage) = start_storage {
                let history = &mut self.controller.charge_history;
                if let Some(repaired) = repaired_history {
                    *history.samples = repaired;
                }
                history.push(ChargeSample {
                    time: s.start,
                    x: Arc::clone(&s.first),
                    q: storage,
                });
            } else {
                self.controller.charge_history.clear();
            }
            if corner {
                self.controller.charge_history.clear();
                self.controller.previous = None;
                self.controller.set_damping(0);
            }
            if scratch.lte.history_peak.is_some()
                && !corner
                && !jumped
                && step_method != Method::BackwardEuler
                && smooth_end
            {
                std::mem::swap(&mut scratch.accepted_dd3, &mut scratch.lte.trial_dd3);
                self.controller.charge_history.dd3_valid = true;
            }
            self.circuit.line_history = sample.circuit.line_history.clone();
            self.circuit.channels = sample.circuit.channels.clone();
            self.accepted = sample;
            if let Some((accepted, cell)) = post {
                post_cell = cell;
                self.circuit = accepted.circuit.clone();
                self.x = accepted.x.clone();
                self.accepted = accepted;
            }
            if let Some(history) = terminal_history {
                self.circuit.terminal_history = Some(Arc::new(history));
                self.accepted
                    .circuit
                    .terminal_history
                    .clone_from(&self.circuit.terminal_history);
            }
            // Publish only the accepted trial's projection. A rejected
            // attempt must not invalidate an independent tape or replay.
            if floating_group {
                // An endpoint event may already have recovered at s.end.
                self.circuit.record_floating_jump(s.start);
                self.accepted.circuit.floating_jump = self.circuit.floating_jump;
            }
            // Leave the worker running through ringing, event checks and
            // commit. Rejected trials and replaced endpoints discard their
            // own reply without waiting or advancing the hash prefix.
            let digest = hashed
                .filter(|(state, _)| Arc::ptr_eq(state, &self.x))
                .and_then(|(_, result)| {
                    let _timer = Other::TrajectoryHash.enter();
                    result.recv().ok()
                });
            if let Some(hash) = digest {
                self.trajectory_hash = hash;
            } else {
                self.observe_trajectory();
            }
            if charge_control {
                // Purely algebraic circuits have no Euler charge defect.
                // Keep their sampling mesh even when the LTE score is zero.
                let growth = if s.method == Method::BackwardEuler
                    && self.adaptive_analog()
                    && self.controller.charge_history.len() == 1
                    && !jumped
                    && self.circuit.has_storage()
                {
                    // Size the first second-order step from the accepted
                    // Euler defect (quadratic in h), before DD3 is available.
                    // Keep the same twofold ratio limit as variable-step Gear.
                    (0.9 / detmath::sqrt(err.max(1e-12))).min(2.)
                } else if self.stats.accepted == 1 {
                    1.
                } else if reduced && self.circuit.traits().nonlinear() {
                    self.charge_pi_growth(err)
                } else if switching_control || (reduced && s.method != Method::BackwardEuler) {
                    // DD3 produces an O(h²) rate defect. With a stored
                    // charge tolerance divided by h, the normalized error
                    // grows cubically. Use the same 10% step margin as
                    // the embedded controller for rising edge curvature.
                    (0.9 / detmath::cbrt(err.max(1e-12))).min(2.)
                } else {
                    detmath::sqrt(err.max(1e-12)).recip().min(2.)
                };
                let growth = if !mx
                    && self.circuit.reduced_preset.is_none()
                    && s.method == Method::SpiceTrap
                    && trap_ringing == Ringing::Damp
                    && !corner
                    && !jumped
                {
                    // Match the strict Gear DD3 budget without mx's 4:1
                    // cutback limit. Otherwise the first damped step can
                    // immediately reject for LTE instead of ringing.
                    growth.min(gear_ratio(ring_err, 1., self.config.trtol, false))
                } else if mx && s.method == Method::SpiceTrap {
                    let cap = if trap_ringing == Ringing::Damp && !corner && !jumped {
                        // This accepted h is the next Gear stencil's previous h.
                        mx_gear_ratio(ring_err, 1., self.config.trtol, self.mx_spice_gear())
                    } else {
                        detmath::cbrt(0.8 / err.max(1e-12))
                    };
                    growth.min(cap)
                } else {
                    growth
                };
                self.controller.next_h =
                    (h * growth).clamp(self.config.min_step, self.config.max_step);
                if reduced {
                    self.controller.previous_error = if corner { 1. } else { err.max(1e-12) };
                }
            } else if self.config.adaptive {
                let e = err.max(1e-12);
                let growth = (0.9
                    * detmath::pow(e, -0.23)
                    * detmath::pow(self.controller.previous_error, 0.08))
                .clamp(0.25, 4.);
                self.controller.next_h =
                    (h * growth).clamp(self.config.min_step, self.config.max_step);
                self.controller.previous_error = e
            }
            if self.config.adaptive && self.config.sqrt2_ladder() {
                // Three consecutive low estimates buy one rung. At cubic
                // growth 0.28 * sqrt(2)^3 still leaves about 20% headroom.
                if attempt != 0 || !smooth_end || corner || jumped || err > 0.28 {
                    self.controller.ladder_dwell = 0;
                } else {
                    self.controller.ladder_dwell += 1;
                }
                let proposal = if self.controller.ladder_dwell == 3 {
                    self.controller.ladder_dwell = 0;
                    h * std::f64::consts::SQRT_2
                } else if self.config.max_step - h <= 2. * (end.next_up() - end) {
                    // The realized duration can round just below a non-rung
                    // maximum. Keep the proposal at that ceiling.
                    self.config.max_step
                } else {
                    h
                };
                self.controller.next_h = proposal.clamp(self.config.min_step, self.config.max_step);
            }
            if charge_control && corner {
                self.controller.next_h =
                    self.controller.next_h.min(0.1 * self.reference_max_step());
            }
            // A short landing can leave substantial LTE headroom. After the
            // history cut the BDF2 ratio limit no longer applies. Use cubic
            // error scaling for a bounded restart proposal, then test the
            // outgoing step with its own LTE and fresh PI history.
            if !smooth_end && !jumped && self.adaptive_bdf() {
                let ceiling = self.config.initial_step.min(0.1 * self.config.max_step);
                if self.controller.next_h < ceiling && err < 0.01 {
                    let recovery = h * (0.9 * detmath::pow(err.max(1e-12), -1. / 3.)).min(16.);
                    self.controller.next_h = self.controller.next_h.max(recovery.min(ceiling));
                }
                self.controller.next_h = self.controller.next_h.max(self.config.min_step);
                self.controller.previous_error = 1.;
            }
            if restart_after_decay {
                self.controller.cut_history(false);
                self.controller.next_h = floor;
            }
            if end == cell_end {
                self.stats.cell_limited_steps += 1;
                self.controller.freeze_next_cell = true;
                self.controller
                    .cut_history(self.config.method == Method::Trapezoidal);
            }
            if jumped {
                if slope_only {
                    self.controller.cut_history(true);
                } else {
                    self.controller.reset(&self.config);
                }
                self.controller.noise_cell = post_cell;
            }
            // Avoid immediately regrowing toward the rejected step, even if
            // a corner or event reset the controller during the retry.
            if reduced && attempt != 0 && self.controller.charge_history.len() < 2 {
                // Hold a rejected startup step until DD3 has a full stencil.
                self.controller.next_h = self.controller.next_h.min(h.max(floor));
            } else if fixed_charge
                && !jumped
                && (lte_rejected || self.controller.next_h < self.config.max_step)
            {
                let growth = if err > 0.125 { 1. } else { 2. };
                self.controller.next_h =
                    (growth * h).clamp(self.config.min_step, self.config.max_step);
            } else if lte_rejected && self.adaptive_analog() {
                let recovery = 1.25;
                self.controller.next_h = self.controller.next_h.min((recovery * h).max(floor));
            }
            if waive_lte || impulse || meyer_start {
                self.controller.finish_uic_escape(h);
            }
            self.controller.next_h = self.controller.next_h.min(self.accepted.bound_step);
            events.crossings.append(&mut initial_events.crossings);
            events.crossings.sort_by(|a, b| {
                a.time
                    .total_cmp(&b.time)
                    .then((a.part, a.slot).cmp(&(b.part, b.slot)))
            });
            return Ok((s, events.crossings));
        }
        Err(crate::api::AmsError::TransientLandingLimit(String::new()))
    }
    /// Deliver FINAL_STEP at the accepted end of an analysis. Calls to
    /// step and advance may stop at intermediate communication points.
    pub fn finish_transient(&mut self) -> Result<()> {
        let mut actions = vec![];
        self.circuit.schedule_events(&mut actions, |_, e| {
            matches!(e, crate::vams::Trigger::Final)
        });
        if !actions.is_empty() {
            let mut circuit = self.circuit.clone();
            apply_assignments(
                &mut circuit,
                &actions,
                &self.x,
                self.time,
                self.config.min_step,
                false,
            )?;
            let previous = std::mem::replace(&mut self.circuit, circuit);
            if let Err(e) = self.jump() {
                self.circuit = previous;
                return Err(e);
            }
        }
        if !self.circuit.native_final_step() {
            return Ok(());
        }
        let transaction = self.circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.circuit.native_restore(&self.accepted.native)?;
        if let Err(e) = self.circuit.native_boundary(&self.x, Some(self.time)) {
            self.circuit.native_restore(&self.accepted.native)?;
            return Err(e);
        }
        self.accepted.native = self.circuit.native_snapshot();
        Ok(())
    }

    /// Return the owned midpoint after all dense-output observers finish.
    /// Endpoints can still be shared with snapshots or other step handles.
    pub fn recycle_step(&mut self, step: DenseStep) {
        if step.stage.len() == self.x.len() {
            self.scratch
                .recycle_stage(&self.circuit, &self.config, step.stage);
        }
    }

    pub fn advance(&mut self, end: f64) -> Result<Vec<Crossing>> {
        if !end.is_finite() || end < self.time {
            return Err(error("invalid transient horizon"));
        }
        let mut out = vec![];
        while self.time < end {
            let (step, events) = self.step(end)?;
            self.recycle_step(step);
            out.extend(events);
        }
        Ok(out)
    }
}

/// Charge measured through a linear conductance using the accepted DAE stages.
#[derive(Debug, Clone)]
pub struct CurrentProbe {
    pub p: Node,
    pub n: Node,
    pub conductance: f64,
    pub charge: f64,
    pub min_n: f64,
}
impl CurrentProbe {
    pub fn new(p: Node, n: Node, conductance: f64) -> Self {
        Self {
            p,
            n,
            conductance,
            charge: 0.,
            min_n: f64::INFINITY,
        }
    }
    fn observe(&mut self, s: &DenseStep) {
        for &(u, w) in s.weights() {
            let v = s.node_at(self.n, u);
            self.min_n = self.min_n.min(v);
            self.charge += (s.end - s.start) * w * self.conductance * (s.node_at(self.p, u) - v);
        }
    }
}

fn hash_endpoint(
    hash: u64,
    time: f64,
    x: &[f64],
    layout: Option<&crate::circuit::ModalLayout>,
) -> u64 {
    match layout {
        Some(layout) => layout.hash_rows(fnv1a(hash, &time.to_bits().to_le_bytes()), x),
        None => hash_state(hash, time, x),
    }
}

/// Extend a trajectory digest with an accepted time and its ordered MNA state.
pub fn hash_state(hash: u64, time: f64, x: &[f64]) -> u64 {
    x.iter()
        .fold(fnv1a(hash, &time.to_bits().to_le_bytes()), |h, v| {
            fnv1a(h, &v.to_bits().to_le_bytes())
        })
}

#[cfg(test)]
#[path = "step_ladder.rs"]
mod step_ladder;

#[cfg(test)]
#[path = "integrate_tests.rs"]
mod tests;

#[cfg(test)]
mod ringing_retry_tests;

#[cfg(test)]
mod transient_matrix;

#[cfg(test)]
mod ringing_tests {
    use super::*;

    #[test]
    fn grounded_rc_distinguishes_smooth_turns_from_alternating_rates() -> Result<()> {
        let c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1")?;
        let config = Config {
            method: Method::SpiceTrap,
            max_step: 2.,
            rtol: 1e-4,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], false)?;
        // V = 1 - 0.02 (t - 2.5)^2 on a nonuniform mesh. At t = 2,
        // both endpoint rates and the voltage secants will change sign.
        let sample = |time, v| ChargeSample {
            time,
            x: Arc::from([v]),
            q: Arc::from([v]),
        };
        let previous = sample(1., 0.955);
        sim.controller.charge_history.push(sample(0., 0.875));
        sim.controller.charge_history.push(previous.clone());
        sim.controller.previous = Some(previous);
        sim.time = 2.;
        sim.x = Arc::from([0.995]);
        sim.accepted.q = sim.x.clone();
        let mut probes = |method, last, start, end: f64| -> Result<bool> {
            sim.accepted.qdot = Arc::from([start]);
            let mut scratch = TrialScratch::default();
            *scratch.endpoint.charge.buffer() = vec![last];
            scratch.endpoint.flow = vec![-end];
            let verdict = sim
                .ringing(4., method, &[last], 0.3, false, &mut scratch)
                .map_err(|e| e.cause)?;
            // Half steps alone refill the history buffer.
            if scratch.history.is_empty() {
                assert_eq!(verdict, Ringing::Quiet);
            }
            Ok(!scratch.history.is_empty())
        };
        assert!(!probes(Method::SpiceTrap, 0.955, 0.02, -0.06)?);
        // The same net charge can conceal an alternating current. An
        // unbalanced full step must also retain the refinement check.
        assert!(probes(Method::SpiceTrap, 0.955, 1., -1.04)?);
        assert!(probes(Method::SpiceTrap, 0.955, 0.02, -1.04)?);
        // Gear uses one voltage tolerance, independent of Trap's TRTOL.
        assert!(!probes(Method::Gear2, 0.99495, 0.02, -0.01)?);
        assert!(probes(Method::Gear2, 0.9948, 0.02, -0.01)?);
        Ok(())
    }

    #[test]
    fn cx_requires_two_resolved_rate_flips_under_refinement() {
        for sign in [-1., 1.] {
            let detect = |full, mid, refined| {
                trap_sawtooth(sign, sign * full, sign * mid, sign * refined, 1e-6)
            };
            assert!(detect(-0.95, -0.9, 0.81));
            // Physical extrema before and after the midpoint.
            assert!(!detect(-0.9, -0.1, -0.9));
            assert!(!detect(-0.9, 0.1, -0.9));
            assert!(!detect(-0.9, -1e-8, 0.81));
            assert!(!detect(-0.9, -0.1, 0.01));
        }
    }

    #[test]
    fn cx_holds_gear_across_checkpoint_and_returns_to_trap() -> Result<()> {
        // A ramp plus a unit RC pole. A prescribed Euler interval leaves
        // x = 1, x' = 100 uV/s. At h/tau = 1000 the voltage tracks the
        // ramp to within 1 mV but the Trap current alternates.
        let c = crate::parse_netlist(
            "I1 0 x PWL(0 0.9801 10000 1.1801)\nC1 x 0 1\nR1 x 0 1\n.ic v(x)=0.9",
        )?;
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 1000.,
            max_step: 1000.,
            min_step: 1000.,
            atol: 1e-3,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        assert_eq!(sim.step(1000.)?.0.method, Method::BackwardEuler);
        sim.config.min_step = 1e-12;
        let before = sim.snapshot()?;
        // An abrupt change of mesh must retain the original retry.
        assert_eq!(sim.step(1600.)?.0.method, Method::Gear2);
        sim.restore(&before)?;
        assert_eq!(sim.step(2000.)?.0.method, Method::SpiceTrap);
        assert_eq!(sim.stats.rejection_reasons.ringing, 0);
        let mut replay = sim.worker_clone(&sim.checkpoint(&[])?)?;
        for run in [&mut sim, &mut replay] {
            for remaining in (1..=3).rev() {
                assert_eq!(run.controller.damping(), remaining);
                assert_eq!(run.step(9000.)?.0.method, Method::Gear2);
            }
            assert_eq!(run.controller.damping(), 0);
            assert_eq!(run.step(9000.)?.0.method, Method::SpiceTrap);
        }
        assert_eq!(sim.trajectory_digest(), replay.trajectory_digest());
        Ok(())
    }

    #[test]
    fn settled_clamp_checks_charge_storage_per_rail() -> Result<()> {
        use crate::{CircuitBuilder, NonlinearCapacitor, Source, GROUND};

        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let [builtin, native, shared] = ["builtin", "native", "shared"].map(|name| b.node(name));
        for rail in [builtin, native, shared] {
            b.voltage(rail, GROUND, Source::Dc(1.));
        }
        for rail in [builtin, shared] {
            b.nonlinear_capacitor(NonlinearCapacitor::new(rail, GROUND, 1e-12, 1.));
        }
        for rail in [native, shared] {
            b.add_osdi_instance("quadratic", &[], &[], &[], &[rail, GROUND], 27.)?;
        }
        let c = b.build()?;
        assert!(c.is_builtin_charge_clamp(builtin.0));
        assert!(!c.is_builtin_charge_clamp(native.0));
        assert!(!c.is_builtin_charge_clamp(shared.0));
        Ok(())
    }

    #[test]
    fn mx_coupled_crossing_checks_plate_charge_and_trap_balance() -> Result<()> {
        let mut c = crate::parse_netlist("R1 p 0 1\nR2 q 0 1\nC1 p q 1\nC2 q 0 1")?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 1.,
        }));
        let config = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            max_step: 1.,
            min_step: 1e-12,
            rtol: 2.5e-4,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], false)?;
        let previous = ChargeSample {
            time: 0.,
            x: Arc::from([2., 0.]),
            q: Arc::from([2., -2.]),
        };
        sim.time = 1.;
        sim.controller.previous = Some(previous.clone());
        sim.controller.charge_history.push(previous);
        sim.x = Arc::from([1., 0.]);
        sim.accepted.q = Arc::from([1., -1.]);
        let mut scratch = TrialScratch::default();
        let mut check = |plate: f64, start_rate: f64, end_rate: f64, err: f64| {
            sim.accepted.qdot = Arc::from([start_rate, 0.]);
            let last = [-0.25, plate];
            let q = last[0] - plate;
            *scratch.endpoint.charge.buffer() = vec![q, plate - q];
            scratch.endpoint.flow = vec![-end_rate, 0.];
            sim.ringing(2., Method::SpiceTrap, &last, err, true, &mut scratch)
                .map_err(|e| e.cause)
        };
        // The voltage falls through zero while the capacitor charge
        // increases from 1 to 2.75. Its opposing rates balance exactly.
        assert_eq!(check(-3., 4., -0.5, 0.2)?, Ringing::Damp);
        assert_eq!(check(-3., 4., -0.6, 0.2)?, Ringing::Retry);
        assert_eq!(check(-3., 4., -0.5, 0.95)?, Ringing::Retry);
        // A restoring current across an actual charge reversal still
        // demands a retry, even though its Trap equation also balances.
        assert_eq!(check(0.75, -5., 1., 0.2)?, Ringing::Retry);
        Ok(())
    }
}

#[cfg(test)]
mod charge_ledger_tests {
    use super::*;
    use crate::{CircuitBuilder, Source, GROUND};

    #[test]
    fn signed_stage_weights_gear_memory_and_kahan_carry() -> Result<()> {
        let c = crate::parse_netlist("C1 n 0 1")?;
        let mut book = ChargeLedger::new(&c);
        let mut add = |method, h, prev, mid, end| {
            book.commit(method, h, prev, &[[mid, end]]);
            book.rows[0]
        };
        let large = (1_u64 << 53) as f64;
        add(Method::BackwardEuler, 1., 0., f64::NAN, large);
        assert_eq!(add(Method::SpiceTrap, 0.5, 0., f64::NAN, 4.).comp, -1.);
        add(Method::Trapezoidal, 1., 0., f64::NAN, 2.);
        assert_eq!(add(Method::BackwardEuler, 1., 0., 0., -large).sum, 2.);
        add(Method::BackwardEuler, 1., 0., 0., 1.);
        // h/h_prev = 2 gives k = 5/6 and back = 2/3.
        assert_eq!(add(Method::Gear2, 2., 1., 0., 1.).increment, 2.);
        // The prior defect propagates even with zero new residual.
        assert_eq!(add(Method::Gear2, 1., 2., 0., 0.).increment, 0.25);
        let tr = add(Method::TrBdf2, 2., 0., 1., -1.);
        assert!((tr.increment - (1. / (2. - GAMMA) - GAMMA)).abs() < f64::EPSILON);
        Ok(())
    }

    #[test]
    fn monitors_shared_plates_and_integrators_but_skips_flux_and_meyer_rates() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, b_pin, gate] = ["a", "b", "gate"].map(|name| b.node(name));
        b.capacitor(a, b_pin, 1e-12);
        b.capacitor(a, GROUND, 2e-12);
        b.nonlinear_capacitor(crate::NonlinearCapacitor::new(a, GROUND, 1e-12, 1e-12));
        b.charge_atol(a, 1e-24);
        b.voltage(gate, GROUND, Source::Dc(1.));
        b.inductor(a, GROUND, 1e-6);
        let state = b.aux_unknown();
        b.capacitor(state, GROUND, 1.);
        b.charge_atol(state, 1e-12);
        let mut mos = crate::Mos1::level1(crate::MosType::Nmos, [a, gate, GROUND, GROUND]);
        mos.cox = 1e-3;
        let rates = mos.stamp_meyer(&mut b, 27., Default::default())?;
        b.named_mos1_at("m1", mos, 27., Some(rates), 0, [0; 2]);
        let c = b.build()?;
        assert!(c.has_meyer_gates() && c.integrator_storage(state.0));
        let book = ChargeLedger::new(&c);
        assert_eq!(
            book.rows.iter().map(|r| r.node).collect::<Vec<_>>(),
            [a, b_pin, state]
        );
        Ok(())
    }

    fn same_step(a: &mut Simulator, b: &mut Simulator, end: f64) -> Result<DenseStep> {
        let left = a.step(end)?.0;
        let right = b.step(end)?.0;
        assert_eq!(left.method, right.method);
        let bits = |s: &DenseStep, sim: &Simulator| {
            [
                s.start,
                s.middle,
                s.end,
                sim.stats.last_lte,
                sim.controller.next_h,
            ]
            .iter()
            .chain(s.first.iter())
            .chain(&s.stage)
            .chain(s.last.iter())
            .chain(sim.accepted_charge())
            .chain(sim.accepted_qdot())
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
        };
        assert_eq!(bits(&left, a), bits(&right, b));
        assert_eq!(a.stats.rejected, b.stats.rejected);
        assert_eq!(a.trajectory_hash, b.trajectory_hash);
        assert_eq!(b.charge_ledger().unwrap().steps, a.stats.accepted);
        Ok(left)
    }

    #[test]
    fn all_methods_measure_real_residuals_at_zero_ulp_on_a_variable_mesh() -> Result<()> {
        // Q = V, F = V - t. Reconstruct the two stage equations independently
        // from the uninstrumented trajectory, including the BE startup.
        let c = crate::parse_netlist("I1 0 a PWL(0 0 2 2)\nC1 a 0 1\nR1 a 0 1")?;
        let node = c.node("a").unwrap();
        for method in [
            Method::BackwardEuler,
            Method::Trapezoidal,
            Method::SpiceTrap,
            Method::TrBdf2,
            Method::Gear2,
        ] {
            let config = Config {
                method,
                adaptive: false,
                initial_step: 0.25,
                max_step: 0.25,
                ..Default::default()
            };
            let mut plain = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
            let mut measured = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            assert!(plain.charge_ledger().is_none());
            measured.enable_charge_ledger();
            let (mut prev_h, mut prev_q, mut change) = (0., 0., 0.);
            let mut nonzero = false;
            for end in [0.125, 0.375, 0.5, 0.6875, 0.9375, 1., 1.125] {
                let s = same_step(&mut plain, &mut measured, end)?;
                let h = s.end - s.start;
                let q = s.first[node.0];
                let f = q - s.start;
                let x = s.last[node.0];
                let r = |k: f64, rhs: f64| (x - s.end) + (k * x - rhs);
                change = match s.method {
                    Method::BackwardEuler => h * r(1. / h, q / h),
                    Method::Trapezoidal | Method::SpiceTrap => h / 2. * r(2. / h, 2. / h * q - f),
                    Method::Gear2 => {
                        let (k, back) = gear_coefficients(h, prev_h);
                        (r(k, k * q + back * (q - prev_q)) + back * change) / k
                    }
                    Method::TrBdf2 => {
                        let k = 2. / (h * GAMMA);
                        let w = 1. / (GAMMA * (2. - GAMMA));
                        let m = s.stage[node.0];
                        let rm = (m - (s.start + h * GAMMA)) + (k * m - (k * q - f));
                        (w * rm + r(k, k * (q + w * (m - q)))) / k
                    }
                };
                let row = measured.charge_ledger().unwrap().get(node).unwrap();
                assert_eq!(
                    row.increment.to_bits(),
                    change.to_bits(),
                    "{method:?} at {end}"
                );
                nonzero |= change != 0.;
                (prev_h, prev_q) = (h, q);
            }
            assert!(nonzero, "{method:?}");
        }
        Ok(())
    }

    #[test]
    fn sub_ulp_current_accumulates_without_feeding_back() -> Result<()> {
        // A 1 F integrator charged to 1 V. The incoming charge is only
        // 1/4 ulp per step, but amounts to four ulps over the full run.
        let current = 4. * f64::EPSILON;
        let mut b = CircuitBuilder::new();
        let node = b.node("held");
        b.capacitor(node, GROUND, 1.);
        b.ic(node, 1.);
        b.current(GROUND, node, Source::Dc(current));
        let c = b.build()?;
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            uic: true,
            initial_step: 0.0625,
            max_step: 0.0625,
            ..Default::default()
        };
        let mut plain = Simulator::new(c.worker_clone()?, config.clone(), vec![], false)?;
        let mut measured = Simulator::new(c, config, vec![], false)?;
        measured.enable_charge_ledger();
        for i in 1..=16 {
            same_step(&mut plain, &mut measured, 1.)?;
            let row = measured.charge_ledger().unwrap().get(node).unwrap();
            assert_eq!(measured.voltage(node), 1.);
            assert_eq!(row.sum, -f64::from(i) * current / 16.);
        }
        Ok(())
    }

    #[test]
    fn floating_plates_keep_their_own_rhs_after_projection() -> Result<()> {
        let c = crate::parse_netlist("I1 0 a PWL(0 0 1 1)\nC1 a b 1\nR1 a 0 1\nR2 b 0 1")?;
        assert!(c.projects_floating_kcl());
        let config = Config {
            method: Method::SpiceTrap,
            adaptive: false,
            initial_step: 0.125,
            max_step: 0.125,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        sim.enable_charge_ledger();
        sim.advance(1.)?;
        let ledger = sim.charge_ledger().unwrap();
        assert_eq!(ledger.rows.len(), 2);
        assert!(sim.accepted_charge()[0].abs() > 0.1);
        assert!(ledger.rows.iter().all(|row| row.sum.abs() < 1e-14));
        Ok(())
    }

    #[test]
    fn native_charge_and_mx_trajectories_remain_bit_identical() -> Result<()> {
        let mut c = CircuitBuilder::mock_rc_ramp(8, true)?;
        for method in [Method::TrBdf2, Method::SpiceTrap] {
            let mx = method == Method::SpiceTrap;
            c.set_reduced_preset(mx.then_some(crate::ReducedPreset::Mx {
                reference_max_step: 1e-11,
            }));
            let config = Config {
                method,
                backend: Backend::Sparse,
                reduced_newton: mx,
                reduced_step_control: mx,
                initial_step: 5e-12,
                max_step: 1e-11,
                ..Default::default()
            };
            let mut plain = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
            let mut measured = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            measured.enable_charge_ledger();
            while plain.time < 1e-10 {
                same_step(&mut plain, &mut measured, 1e-10)?;
            }
            assert_eq!(measured.charge_ledger().unwrap().rows.len(), 8);
        }
        Ok(())
    }

    #[test]
    fn rejected_trials_do_not_commit_and_snapshot_restores_compensation() -> Result<()> {
        let c = crate::parse_netlist("I1 0 n PWL(0 0 1 1)\nC1 n 0 1\nR1 n 0 1")?;
        let config = Config {
            initial_step: 1.,
            max_step: 1.,
            rtol: 1e-6,
            ..Default::default()
        };
        let mut plain = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
        let mut measured = Simulator::new(c, config, vec![], true)?;
        measured.enable_charge_ledger();
        same_step(&mut plain, &mut measured, 1.)?;
        assert!(measured.stats.lte_rejected > 0);
        let saved = measured.charge_ledger().unwrap().clone();
        let mark = measured.snapshot()?;
        measured
            .trial(1., Method::TrBdf2, false, false, &[])
            .map_err(|e| e.cause)?;
        assert_eq!(measured.charge_ledger(), Some(&saved));
        while plain.time < 1. {
            same_step(&mut plain, &mut measured, 1.)?;
        }
        let expected = measured.charge_ledger().unwrap().clone();
        measured.restore(&mark)?;
        assert_eq!(measured.charge_ledger(), Some(&saved));
        measured.advance(1.)?;
        assert_eq!(measured.charge_ledger(), Some(&expected));
        assert_eq!(plain.trajectory_hash, measured.trajectory_hash);
        Ok(())
    }
}

#[cfg(test)]
mod ax_tests {
    use super::*;
    use crate::{CircuitBuilder, ReducedPreset, Source, GROUND};

    #[test]
    fn electrical_stencil_keeps_individual_capacitor_floors() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        b.capacitor(p, GROUND, 1e-14);
        let c = b.build()?;
        let config = Config::default();
        let plan = crate::circuit::HistoryLte {
            rows: Box::default(),
            caps: vec![(GROUND, p, 1e-14, p.0), (p, GROUND, 3e-15, p.0)].into(),
        };
        let mut rows: Vec<_> = (0..4 * CHUNK_ROWS)
            .map(|j| {
                (
                    p.0,
                    HistoryTolerance::new(&c, p.0, (j % 2 == 0).then_some(1e-14), &config),
                )
            })
            .collect();
        let caps: Vec<_> = plan
            .caps
            .iter()
            .map(|&(_, _, cap, i)| HistoryTolerance::new(&c, i, Some(cap), &config))
            .collect();
        let packed = ElectricalStencil::bind(&c, &plan, &rows, &caps).unwrap();
        for switching in [true, false] {
            let rates = HistoryRates {
                h: 3.125e-12,
                rtol: 1e-4,
                switching,
                limit_bias: switching,
                floor: Some(1e-20),
            };
            let check = |a: &HistoryTolerance, b: HistoryTolerance| {
                for q in [0., 1e-19, 1e-14] {
                    assert_eq!(
                        a.rate(rates, q, 1e-13).to_bits(),
                        b.rate(rates, q, 1e-13).to_bits()
                    );
                }
            };
            for ((_, tol), &(_, reference, resolution)) in rows.iter().zip(&packed.rows) {
                check(tol, packed.tolerance(reference, resolution));
            }
            for (tol, &(_, _, cap, reference)) in caps.iter().zip(&packed.caps) {
                check(
                    tol,
                    packed.tolerance(reference, Some(cap.abs() * config.atol)),
                );
            }
        }
        rows[0].1 = HistoryTolerance::Integrator(1e-18);
        assert!(ElectricalStencil::bind(&c, &plan, &rows, &caps).is_none());
        Ok(())
    }

    #[test]
    fn wide_dd3_keeps_peak_ties_and_all_tral_failures_in_stencil_order() -> Result<()> {
        let rows = 24_324;
        // Different capacitors can name the same storage row. The first
        // maximum controls the step, while diagnostics sort ties by row.
        let stencil = |range: Range<usize>| {
            range.map(|slot| {
                let i = (rows - slot) % 521;
                let score = match slot {
                    1023 | 1024 | 24_323 => f64::NAN,
                    _ if slot % 79 == 0 => 2.,
                    _ => 0.125,
                };
                ((LteKind::Charge, i, score), [slot as f64, -0.])
            })
        };
        let mut top = TopFive::default();
        let mut failed = Vec::new();
        for ((_, i, score), _) in stencil(0..rows) {
            top.insert(i, score);
            if score.is_nan() || score > 1. {
                failed.push(i);
            }
        }
        for workers in [1, 4, 8, 20] {
            let mut scratch = LteScratch {
                track_tral: true,
                ..Default::default()
            };
            let (_, failure) = measure_stencil::<true, _>(
                &mut scratch,
                rows,
                workers,
                stencil,
                std::iter::empty(),
                1.,
                true,
            )?;
            assert_eq!(
                scratch.history_peak,
                Some(((rows - 1023) % 521, f64::INFINITY))
            );
            assert_eq!(
                failure.unwrap()[LteKind::Charge as usize].entries,
                top.entries
            );
            assert!(scratch
                .rankings
                .iter()
                .flat_map(|r| &r.failed_charge)
                .eq(&failed));
        }
        Ok(())
    }

    #[test]
    fn ax_clamps_only_the_fast_secant_then_limits_across_chunks() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let p = b.node("clock");
        for _ in 1..2 * CHUNK_ROWS {
            let pad = b.private_node();
            b.resistor(pad, GROUND, 1.);
        }
        let n = b.node("quiet");
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, n], 27.)?;
        b.resistor(n, GROUND, 1.);
        let config = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            osdi_workers: 4,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.time = 2.;
        let mut pred = Vec::new();
        let mut history = Vec::new();
        let mut guess = Vec::new();
        let mut ranges = Vec::new();
        for sign in [1., -1.] {
            let sample = |time, clock, quiet| {
                let mut x = vec![0.; sim.x.len()];
                x[p.0] = clock;
                x[n.0] = quiet;
                ChargeSample {
                    time,
                    x: x.into(),
                    q: sim.accepted.q.clone(),
                }
            };
            // Curvature alone would pull the clock from 0.25 to 0.125 V.
            // The quiet row should retain its 0.015625 V correction.
            let old = sample(0., -0.625, -sign * 0.046875);
            let recent = sample(1., -0.25, -sign * 0.03125);
            let stencil = [&sim.x[..], &recent.x, &old.x];
            sim.circuit.set_reduced_preset(None);
            assert!(!sim.quadratic_predictor(stencil, 1., 1., 1., &mut pred));
            sim.circuit.set_reduced_preset(Some(ReducedPreset::Ax));
            assert!(sim.quadratic_predictor(stencil, 1., 1., 1., &mut pred));
            if sign > 0. {
                assert_eq!([pred[p.0], pred[n.0]], [0.2, 0.046875]);
            } else {
                assert!(pred[p.0] < 0.2 && pred[n.0] < 0.);
                assert!(pred[p.0] - pred[n.0] <= 0.2 + f64::EPSILON);
            }
            sim.controller.charge_history.push(old);
            sim.controller.charge_history.push(recent.clone());
            sim.prepare_parallel_history(
                &recent,
                1.,
                true,
                (&mut history, &mut guess),
                &mut ranges,
                |i| -(i as f64),
            )?;
            assert_eq!(ranges.len(), 3);
            assert!(crate::sparse_lu::same_stamp(&pred, &guess));
            assert!(history
                .iter()
                .enumerate()
                .all(|(i, r)| r.to_bits() == (-(i as f64)).to_bits()));
        }
        Ok(())
    }

    #[test]
    fn fused_trap_replays_all_rows_and_hash_across_workers_and_disk() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let drive = b.node("drive");
        b.voltage(drive, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
        b.add_osdi_instance("resistor", &[], &[], &[], &[drive, GROUND], 27.)?;
        // Cross the async hash threshold and the row/capacitor split,
        // with a short tail on the last prediction job.
        for i in 0..2 * CHUNK_ROWS + 3 {
            let p = b.private_node();
            b.resistor(drive, p, 1000. + (i % 7) as f64);
            b.capacitor(p, GROUND, 1e-12);
            if i % 3 == 0 {
                b.capacitor(p, drive, 2e-13);
            }
        }
        let mut circuit = b.build()?;
        circuit.set_reduced_preset(Some(ReducedPreset::Ax));
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            let mut hash = sim.trajectory_digest().unwrap();
            for _ in 0..5 {
                let (step, _) = sim.step(1e-9)?;
                hash = hash_state(hash, step.end, &step.last);
                assert_eq!(sim.trajectory_digest(), Some(hash));
                bits.extend([step.end.to_bits(), sim.stats.last_lte.to_bits(), hash]);
                for rows in [
                    &step.stage[..],
                    &step.last,
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                ] {
                    bits.extend(rows.iter().map(|x| x.to_bits()));
                }
                sim.recycle_step(step);
            }
            Ok(bits)
        };
        let mut reference = None;
        for osdi_workers in [1, 4, 8, 20] {
            let config = Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                chord_depth: 3,
                step_ladder: true,
                max_step: 1e-11,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            let mut bits = trace(&mut sim)?;
            assert_eq!(sim.scratch.hash_worker.is_some(), osdi_workers > 1);
            assert_eq!(!sim.scratch.prediction_ranges.is_empty(), osdi_workers > 1);
            let mut disk = Vec::new();
            sim.save_analog(&mut disk)?;
            let suffix = trace(&mut sim)?;
            sim.restart_analog(&disk[..])?;
            assert!(suffix == trace(&mut sim)?);
            bits.extend(suffix);
            assert!(*reference.get_or_insert_with(|| bits.clone()) == bits);
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "port_lte_tests.rs"]
mod port_lte_tests;

#[cfg(test)]
#[path = "startup_tests.rs"]
mod startup_tests;

#[cfg(test)]
#[path = "history_tests.rs"]
mod history_tests;
