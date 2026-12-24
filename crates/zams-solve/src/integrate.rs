#[path = "checkpoint.rs"]
mod checkpoint;
use crate::circuit::{ChargeKnee, PredictionRange};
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
const MX_CHARGE_TRTOL_MULT: f64 = 1.;

// Match Gear's DD3 defect to the Trap estimate. SPICE damping uses
// h'(h'+h1)/9 against h²/12 with the same trtol. Strict Gear defaults
// to trtol=1 and uses the full cubic derivative remainder.
fn mx_gear_ratio(err: f64, r: f64, trtol: Option<f64>, spice: bool) -> f64 {
    let err = err.max(1e-12);
    let target = if spice {
        0.85 * 3. / (4. * err)
    } else {
        let trtol_ratio = if trtol.is_some() { 1. } else { 7. };
        0.85 / (12. * trtol_ratio * err)
    };
    // Rationalize the positive root to avoid cancellation.
    (2. * target / (r + (r * r + 4. * target).sqrt())).clamp(0.25, 1.)
}

#[derive(Clone, Debug)]
pub struct Config {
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
}
impl Default for Config {
    fn default() -> Self {
        Self {
            method: Method::TrBdf2,
            uic: false,
            errpreset: ErrPreset::default(),
            backend: Backend::Auto,
            spd_ldlt: false,
            sparse_lu_mode: Default::default(),
            chord_depth: 1,
            condense: false,
            reduced_newton: false,
            reduced_step_control: false,
            osdi_workers: 1,
            observe_trajectory_hash: true,
            white_noise_seed: None,
            noise_fmax: None,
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
        }
    }
}
impl Config {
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
            if self.noise_fmax.is_some() {
                return c.require_clocked_declarations();
            }
            c.require_white_declarations("transient white noise", false)?;
        }
        Ok(())
    }

    fn check_noise_horizon(&self, stop: f64) -> Result<()> {
        if !self.noise_scale.is_finite() || self.noise_scale < 0. {
            return Err(error("noise_scale must be finite and nonnegative"));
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
    pub failures: crate::FailureHistory,
    pub accepted: u64,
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
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct NortonObservation {
    pub band: usize,
    pub slope_above: Option<bool>,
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

// Private to this simulator. No snapshot or replay inherits work in progress.
// Every buffer is overwritten before use, including after a failed trial.
#[derive(Debug, Default)]
struct TrialScratch {
    tral_components: Option<TralComponents>,
    history_tolerances: Option<HistoryTolerances>,
    // Derived exclusively from accepted samples. Never serialized.
    accepted_dd3: Vec<Differences>,
    ringing_rows: Option<RingingRows>,
    ringing_profile: RingingProfile,
    stage_iterations: usize,
    last_ring_row: Option<usize>,
    last_gear: bool,
    linear_charge: Option<(Arc<()>, Option<SparseLinearCharge>)>,
    algebraic: Option<(Arc<()>, Vec<bool>)>,
    history: Vec<f64>,
    // Floating KCL projects the injected noise separately from kQ.
    noise: Vec<f64>,
    // Newton seeds and interior LTE samples never overlap.
    bias: Vec<f64>,
    residual: crate::circuit::FlowScratch,
    endpoint: crate::circuit::EndpointSample,
    current_probe: Option<Box<NativeCurrentProbe>>,
    // Current, two DD3 lags, and the candidate. Only the current rate survives.
    solution: HistoryRing<4>,
    charge: HistoryRing<4>,
    rate: HistoryRing<2>,
    chord: Vec<f64>,
    lte: LteScratch,
    #[cfg(test)]
    accepted_lte: f64,
}

// Unlimited Jacobian samples can still write limiter state and destroy
// a saved Newton tangent. Keep both arenas and stamps private to LTE.
#[derive(Debug)]
struct NativeCurrentProbe {
    worker: Circuit,
    load: Vec<(usize, usize, f64)>,
    private_scale: Vec<Option<f64>>,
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
    Retry,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Prediction {
    Off,
    History,
    LteRetry,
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
                if c.differential(i) {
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

    fn any_turn(&self, mut suspect: impl FnMut(usize) -> bool) -> bool {
        let candidates = &self.candidates;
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
        // Most recent first. Size slots lazily so BE needs just two arrays.
        let slot = self
            .0
            .iter()
            .position(|s| s.as_ref().is_none_or(|a| Arc::strong_count(a) == 1))
            .unwrap_or(N - 1);
        self.0[..=slot].rotate_right(1);
        let head = &mut self.0[0];
        // A snapshot may pin even the oldest slot. Never copy its contents
        // on write since fill replaces the entire sample.
        if let Some(buffer) = head {
            if let Some(values) = Arc::get_mut(buffer).filter(|a| a.len() == len) {
                fill(values);
                return Arc::clone(buffer);
            }
        }
        let mut buffer = Arc::from_iter(std::iter::repeat_n(0., len));
        fill(Arc::get_mut(&mut buffer).unwrap());
        *head = Some(Arc::clone(&buffer));
        buffer
    }
}

// One entry per history stencil, in history_lte order. Parallel branches
// sharing an assembled row still have distinct voltage resolutions.
#[derive(Debug)]
struct HistoryTolerances {
    topology: Arc<()>,
    atol: f64,
    chgtol: Option<f64>,
    entries: Vec<HistoryTolerance>,
}

#[derive(Debug)]
enum HistoryTolerance {
    Integrator(f64),
    Storage {
        absolute: f64,
        flow: f64,
        reference: f64,
        chgtol: Option<f64>,
        resolution: Option<f64>,
    },
}

impl HistoryTolerance {
    // Native local charge slots follow the physical rows. Only physical
    // rows can be flux equations, but either kind can store thermal energy.
    fn electrical(c: &Circuit, row: usize) -> bool {
        (row >= c.physical_unknowns() || !c.source_branch(row)) && c.thermal_charge_atol(row) == 0.
    }

    fn new(c: &Circuit, row: usize, cap: Option<f64>, config: &Config) -> Self {
        let absolute = c.absolute_charge_tolerance(row);
        if c.integrator_storage(row) {
            return Self::Integrator(absolute);
        }
        Self::Storage {
            absolute,
            flow: c.flow_atol(row),
            chgtol: config.chgtol.filter(|_| Self::electrical(c, row)),
            // At unit relative tolerance this returns the native/flux
            // reference itself, or zero for an unfloored storage law.
            reference: c.relative_storage_tolerance(row, 0., 1.),
            resolution: cap.map(|cap| cap.abs() * config.atol),
        }
    }

    fn rate(
        &self,
        h: f64,
        charge: f64,
        rate: f64,
        rtol: f64,
        switching: bool,
        limit_bias: bool,
    ) -> f64 {
        match *self {
            Self::Integrator(absolute) => absolute / h + rtol * (charge / h).max(rate),
            Self::Storage {
                absolute,
                flow,
                reference,
                chgtol,
                resolution,
            } => {
                // CHGTOL is the minimum charge scale in SPICE's relative
                // truncation test. Apply it after the DC bias limiter.
                let floor = |tol: f64| chgtol.map_or(tol, |q| tol.max(rtol * q / h));
                let stored =
                    |q: f64| absolute + rtol * if reference > 0. { q.max(reference) } else { q };
                let Some(resolution) = resolution else {
                    return floor((flow + rtol * rate).max(stored(charge) / h));
                };
                // Limit current to C * VNTOL per step. Switching circuits
                // also retain that absolute floor on a discharged branch.
                let storage = if switching {
                    stored(charge).max(absolute + resolution)
                } else {
                    stored(charge.max(resolution.min(crate::circuit::SPICE_STORAGE_REFERENCE)))
                };
                let current = flow.min(resolution / h) + rtol * rate;
                let tol = current.max(storage / h);
                floor(if limit_bias {
                    tol.min(current + (resolution + absolute) / h)
                } else {
                    tol
                })
            }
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
        c.recycle_solution(last);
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
    /// Fresh-start diagnostics in OSDI instance order, indexed like osdi_node.
    pub uic_warnings: Vec<(usize, &'static str)>,
    tangent_scope: TangentScope,
    lineage: Arc<()>,
    scratch: TrialScratch,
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
    run_inputs: Option<Arc<crate::circuit::RunInputs>>,
    floating_jump: Option<f64>,
    bypass_bank: Option<Arc<BypassSnapshot>>,
    dense_promoted: [bool; 2],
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
        circuit.native_restore(&native)?;
        circuit.floating_jump = self.floating_jump;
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
enum HistoryLag {
    Samples(f64, f64),
    Cached(Differences),
}
type LteScore = (LteKind, usize, f64);
type LteMeasurement = (f64, Option<[TopFive; 3]>);

// Multiplying by a rounded reciprocal can change a step decision. Only
// binary powers have an exact reciprocal (when representable). Keep the
// original single division for every other interval, including sums.
fn interval_inverse(dt: f64) -> impl Fn(f64) -> f64 {
    let inv = dt.recip();
    let exact = dt.to_bits() & ((1_u64 << 52) - 1) == 0 && inv.is_normal();
    move |value| if exact { value * inv } else { value / dt }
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
    let range = |chunk| chunk * CHUNK_ROWS..rows.min((chunk + 1) * CHUNK_ROWS);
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
        *row = 0;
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
                        *row = i;
                    }
                }
                Continue(peak.max(score))
            })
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
        maxima.resize(rows.div_ceil(CHUNK_ROWS), Continue(0.));
        if DD3 {
            scratch.peak_rows.resize(maxima.len(), 0);
            let jobs = maxima
                .iter_mut()
                .zip(&mut scratch.peak_rows)
                .zip(scratch.trial_dd3.chunks_mut(CHUNK_ROWS));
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
            local.top[kind as usize].insert(i, score);
            // The diagnostic top five may omit other failed storage rows.
            if track_tral && matches!(kind, LteKind::Charge) && (score > boundary || score.is_nan())
            {
                local.failed_charge.push(i);
            }
        }
        Ok(())
    };
    let chunks = &mut scratch.rankings;
    chunks.resize_with(rows.div_ceil(CHUNK_ROWS), LteRanking::default);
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

struct Trial {
    floating_group: bool,
    smooth_mx: bool,
    source_jump: bool,
    restart_after_decay: bool,
    max_c_igid_squared: f64,
    // Keep the solver's vectors until the bound, charge corner and LTE
    // checks pass. These retries need no immutable checkpoint arrays.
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

    #[cold]
    fn record(&self, history: &mut crate::FailureHistory, h: f64) {
        if let Some(t) = self.newton_time {
            let evidence = self.evidence.as_deref().copied().unwrap_or_default();
            history.record(t, h, Failure::Newton(evidence));
        }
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
    let mut changed = false;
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
    HoldCurrent(Option<&'a NoiseCell>, &'a [ChargeKnee]),
    CellStart(Option<&'a NoiseCell>),
    Event(Option<&'a NoiseCell>, &'a [ChargeKnee]),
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
fn retry_jump_charge(
    circuit: &Circuit,
    image: &Option<NativeImage>,
    t: f64,
    x: &[f64],
    q: &[f64],
) -> Result<Option<Vec<f64>>> {
    circuit.native_restore(image)?;
    let charge = circuit.exact_jump_charge(t, x, q);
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
    own_seed: bool,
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
    let mut project = !matches!(kind, JumpKind::CellStart(_));
    let mut hold_noise = matches!(kind, JumpKind::HoldCurrent(..));
    let (mut cell, knees) = match kind {
        JumpKind::Event(held, knees) | JumpKind::HoldCurrent(held, knees) => {
            (held.filter(|_| clock.is_some()).cloned(), knees)
        }
        JumpKind::CellStart(held) => (held.cloned(), &[][..]),
    };
    for _ in 0..32 {
        // A zero-time event changes the circuit under the previously held
        // current. Sample the new PSD at that post-event bias.
        let mut x = if project {
            let current = cell.as_ref().map_or(&[][..], |cell| &cell.current);
            // Only our own accepted Q may be an affine approximation.
            // A caller can deliberately supply a different conserved charge.
            let can_retry = own_seed && exact_seed.is_none() && circuit.tral.is_some();
            let retry = can_retry.then(|| {
                (
                    circuit.native_snapshot(),
                    circuit.switches.clone(),
                    circuit.floating_jump,
                )
            });
            let target = exact_seed.as_ref().unwrap_or(seed);
            let result = circuit.settled_jump(t, target, current, knees, &config.backend);
            match (result, retry) {
                (Err(e), Some((image, switches, floating_jump)))
                    if !crate::circuit::is_fatal_osdi_error(&e) =>
                {
                    circuit.switches = switches;
                    circuit.floating_jump = floating_jump;
                    let charge =
                        retry_jump_charge(circuit, &image, t, &seed.x_minus, &seed.q_minus);
                    let Some(q) = charge? else { return Err(e) };
                    let target = exact_seed.insert(crate::JumpSeed {
                        x_minus: seed.x_minus.clone(),
                        q_minus: q.into(),
                    });
                    circuit
                        .settled_jump(t, target, current, knees, &config.backend)?
                        .into()
                }
                (result, _) => result?.into(),
            }
        } else {
            seed.x_minus.clone()
        };
        if let Some((rng, fmax)) = clock.filter(|_| !hold_noise) {
            let frozen = NoiseCell::freeze_band(
                circuit,
                rng,
                (fmax, config.noise_stop, &config.noise_names),
                config.noise_scale,
                t,
                &x,
                cell.as_ref(),
            )?;
            if circuit.has_algebraic_constraints() {
                let jump = circuit.jump_with_current(
                    t,
                    &x,
                    &exact_seed.as_ref().unwrap_or(seed).q_minus,
                    &frozen.current,
                    knees,
                    &config.backend,
                )?;
                if jump.floating_group {
                    circuit.record_floating_jump(t);
                }
                x = jump.x.into();
            }
            cell = Some(frozen);
        }
        let mut assignments = vec![];
        guards.try_update_memory(|g| {
            if let Some(edge) = g.jump(t, &x) {
                assignments.extend_from_slice(g.actions());
                events.extend(g, [edge]);
            }
            Ok(())
        })?;
        let changed = apply_assignments(circuit, &assignments, &x, t, config.min_step, false)?;
        let switched = cell.is_some() && circuit.update_switches(&x);
        if !switched && !changed {
            circuit.accept_lines(t, &x, None, false);
            for channel in Arc::make_mut(&mut circuit.channels) {
                channel.accept_jump(&x);
            }
            return Ok((Accepted::sample(circuit, t, x)?, cell));
        }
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
        let sample = self.current_sample()?;
        Ok(Arc::new(SimSnapshot {
            run_inputs: self.circuit.run_inputs.clone(),
            floating_jump: self.circuit.floating_jump,
            bypass_bank: self.circuit.snapshot_bypass(),
            dense_promoted: self.circuit.dense_promoted(),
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
            controller: self.saved_controller(),
            reports: self.reports.clone(),
            probes: self.current_probes.clone(),
            stats: self.stats.clone(),
            conservation: self.conservation_stats,
        }))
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
        let probes =
            self.circuit
                .replay_probe_biases(s.time, self.config.condense, &s.probe_biases)?;
        let transaction = self.circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.config.check_noise_declarations(&self.circuit)?;
        self.accepted = s.restore_devices(&mut self.circuit, s.native.clone())?;
        self.circuit.reset_replay_caches();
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
        self.controller.clone_from(&s.controller);
        self.scratch.accepted_dd3.clear();
        self.trajectory_hash = s.trajectory_hash;
        self.conservation_stats = s.conservation;
        Ok(())
    }

    pub(crate) fn replay(&self, s: &SimSnapshot) -> Result<Self> {
        self.replay_on(
            s,
            self.circuit
                .snapshot_replay(s.dense_promoted, self.config.condense),
            s.native.clone(),
        )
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
        let probes = circuit.replay_probe_biases(s.time, self.config.condense, &s.probe_biases)?;
        let transaction = circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.config.check_noise_declarations(&circuit)?;
        let accepted = s.restore_devices(&mut circuit, native)?;
        circuit.restore_bypass(s.bypass_bank.as_deref());
        circuit.install_probe_replay(self.config.condense, probes);
        if self.cross_step_chords() {
            circuit.clear_stage_tangent();
        }
        Ok(Self {
            tangent_scope: TangentScope::for_circuit(&circuit),
            scratch: TrialScratch::default(),
            lineage: self.lineage.clone(),
            uic_warnings: Vec::new(),
            norton: s.norton.clone(),
            accepted,
            circuit,
            config: self.config.clone(),
            event_shooting: self.event_shooting,
            guards: s.guards.clone(),
            time: s.time,
            x: s.x.clone(),
            reports: s.reports.clone(),
            current_probes: s.probes.clone(),
            stats: s.stats.clone(),
            controller: s.controller.clone(),
            trajectory_hash: s.trajectory_hash,
            conservation_stats: s.conservation,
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
        if matches!(
            circuit.reduced_preset,
            Some(crate::ReducedPreset::Mx { .. })
        ) {
            config.chgtol = None;
        }
        // A fresh run may consume a live simulator's circuit. Share the
        // immutable assembly and plans only. Replaying a checkpoint uses
        // separate entry points that explicitly restore its accepted state.
        circuit.reject_bjt_delay()?;
        circuit = circuit.start_transient(config.uic)?;
        guards.extend(circuit.typed_guards().cloned());
        config.check_noise_horizon(0.)?;
        config.check_norton_slope(&circuit)?;
        if config.noise_seed().is_some() && config.noise_fmax.is_none() {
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
        circuit.check_startup_rows()?;
        circuit.reset_channels(dc, prepare_band)?;
        config.max_step = config.max_step.min(circuit.max_source_step());
        if config.min_step > config.max_step {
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
        let original = if followed.is_empty() {
            None
        } else {
            circuit.native_snapshot()
        };
        let mut initial_charge = Vec::new();
        // The three Meyer rate histories are voltage differences, not
        // independent conserved charges. Projecting each at t=0 would
        // clamp even an ideal gate source to its pre-step voltage. Keep
        // the declared state for the first implicit UIC interval instead.
        let meyer_start = config.uic && circuit.has_meyer_gates();
        let sources = if dc || meyer_start {
            Default::default()
        } else {
            circuit.uic_sources()?
        };
        // The seed can contain unsolved branch currents. Keep the declared
        // hysteresis state until the first DC or charge-constrained solution.
        for iter in 0..32 {
            if dc {
                x = circuit.initial_dc(&x, iter == 0, &config.backend)?;
            } else if !meyer_start {
                // Sampling charge can itself reject the speculative bias.
                // Keep the first successful charge fixed across switch events.
                let mut project = |x: &[f64]| {
                    if iter == 0 {
                        initial_charge = circuit.initial_charge(x)?;
                    }
                    circuit.uic_jump(x, &initial_charge, &sources, &config.backend)
                };
                let jump = match project(&x) {
                    Err(_) if iter == 0 && !followed.is_empty() => {
                        // A consistent local bias can still leave the global
                        // charge projection underdetermined (four-pin VBIC).
                        circuit.native_restore(&original)?;
                        x = circuit.initial();
                        uic_warnings.extend(followed.iter().map(|&i| (i, "uic jump failed with terminal bias, retrying from the declared initial state")));
                        project(&x)?
                    }
                    result => result?,
                };
                if jump.floating_group {
                    circuit.record_floating_jump(0.);
                }
                x = jump.x;
            }
            let switched = circuit.update_switches(&x);
            let mut assignments = vec![];
            for g in &mut guards {
                let asserted = iter > 0 && g.initial_event().is_some();
                g.initialize(&x);
                if !asserted && g.initial_event().is_some() {
                    assignments.extend_from_slice(g.actions());
                }
            }
            if iter == 0 {
                circuit.schedule_events(&mut assignments, |e| {
                    matches!(
                        e,
                        crate::vams::Trigger::Initial
                            | crate::vams::Trigger::Timer { start: 0., .. }
                    )
                });
            }
            if !apply_assignments(&mut circuit, &assignments, &x, 0., config.min_step, true)?
                && !switched
            {
                break;
            }
            if iter == 31 {
                return Err(error("switch or VAMS initialization did not settle"));
            }
        }
        let next_h = config.initial_step.min(config.max_step);
        let x: Arc<[f64]> = x.into();
        if !circuit.channels.is_empty() {
            for channel in Arc::make_mut(&mut circuit.channels) {
                channel.initialize(dc, &x);
            }
        }
        if !circuit.line_history.is_empty() {
            circuit.initialize_lines(dc, &x);
        }
        circuit.native_boundary(&x, None)?;
        let mut accepted = Accepted::sample(&circuit, 0., x.clone())?;
        accepted.initial_dc = dc;
        let norton: Vec<_> = circuit
            .norton_ports()
            .iter()
            .map(|p| NortonObservation {
                band: p.levels.partition_point(|&level| level < p.sense(&x)),
                v_pub: crate::api::AmsValue::canonical_f64(p.sense(&x)),
                ..Default::default()
            })
            .collect();
        Ok(Self {
            tangent_scope: TangentScope::for_circuit(&circuit),
            scratch: TrialScratch::default(),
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
            guards: guards.into(),
            reports: Default::default(),
            current_probes: Default::default(),
            stats: Stats {
                min_accepted: f64::INFINITY,
                ..Default::default()
            },
            accepted,
            conservation_stats: Default::default(),
            trajectory_hash: FNV_OFFSET,
        })
    }
    /// Accepted scattering energy in joules, using wave deviations from the
    /// initial DC prehistory (zero prehistory for a cold start).
    pub fn passive_channel_energy(&self, id: crate::passive::ChannelId) -> f64 {
        self.circuit.channels[id.0].supplied_energy()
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
    pub fn voltage(&self, n: Node) -> f64 {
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
    pub fn accepted_qdot(&self) -> &[f64] {
        &self.accepted.qdot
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
        let kind = match change {
            DriveChange::None => return Ok(vec![]),
            DriveChange::Slope => JumpKind::HoldCurrent(held, &[]),
            DriveChange::Jump => JumpKind::Event(held, &[]),
        };
        let transaction = self.circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.circuit.native_restore(&self.accepted.native)?;
        let mut circuit = self.circuit.clone();
        let mut events = report.batch();
        let mut guards = self.guards.clone();
        let own_seed =
            Arc::ptr_eq(&seed.q_minus, &self.accepted.q) && Arc::ptr_eq(&seed.x_minus, &self.x);
        let candidate = settle_events(
            &mut circuit,
            &mut guards,
            self.time,
            seed,
            own_seed,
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
            self.trajectory_hash = hash_state(hash, self.time, &self.x);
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

    // Called with the native transaction lock held.
    fn commit_left(
        &mut self,
        dense: Option<&DenseStep>,
        switches: &[usize],
        events: &mut CrossingBatch,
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
            for &i in switches {
                circuit.runtime_switch_mut(i).on = !circuit.switches[i].on;
            }
            apply_assignments(
                &mut circuit,
                &assignments,
                &self.x,
                self.time,
                self.config.min_step,
                false,
            )?;
            let (accepted, cell) = settle_events(
                &mut circuit,
                &mut guards,
                self.time,
                &seed,
                true,
                &self.config,
                JumpKind::Event(self.controller.noise_cell.as_ref(), &[]),
                events,
            )?;
            self.circuit = circuit;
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
    fn cross_step_chords(&self) -> bool {
        self.config.chord_depth > 1
            && (matches!(self.config.method, Method::SpiceTrap | Method::Gear2)
                || self.ladder_tr_bdf2())
    }
    fn saved_controller(&self) -> Controller {
        // Snapshots and portable/disk checkpoints omit the numerical tangent.
        // Start the live continuation with the same cold entry as a replay.
        if self.cross_step_chords() {
            self.circuit.clear_stage_tangent();
        }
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
    // For a Laplace companion Q = tau*x, moving gain to the numerator
    // divides Q, its rate and its declared charge tolerance by that gain.
    // Electrical current and voltage floors would break this scaling.
    fn state_rate_tolerance(&self, row: usize, h: f64, charge: f64, rate: f64) -> f64 {
        self.circuit.absolute_charge_tolerance(row) / h + self.config.rtol * (charge / h).max(rate)
    }
    fn control_feedback(&self) -> bool {
        self.config.method == Method::SpiceTrap
            && self.config.noise_seed().is_none()
            && self.circuit.has_nonlinear_devices_and_caps()
    }

    fn limit_dc_bias(&self) -> bool {
        let linear_trap = self.config.method == Method::SpiceTrap
            && self.adaptive_analog()
            && self.circuit.switches.is_empty();
        ((self.config.method == Method::Gear2 || linear_trap) && !self.circuit.traits().nonlinear())
            || self.control_feedback()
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
    fn initial_euler_step(&self, mut h: f64) -> f64 {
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
            let by_charge = (factor * (charge_tol / rate)).sqrt();
            let by_current = factor * (cfg.rtol + flow_atol / rate);
            h = h.min(0.9 * by_charge.max(by_current));
        }
        h.max(cfg.min_step)
    }

    #[cfg(test)]
    fn history_scorer(
        &self,
        method: Method,
        restart: bool,
        intervals: [f64; 3],
    ) -> impl Fn(usize, [f64; 4], &HistoryTolerance) -> LteScore {
        let score = self.dd3_scorer(method, restart, intervals);
        move |i, [last, start, prev, old], tol| {
            score(i, [last, start], tol, HistoryLag::Samples(prev, old)).0
        }
    }

    fn dd3_scorer(
        &self,
        method: Method,
        restart: bool,
        [h, h1, h2]: [f64; 3],
    ) -> impl Fn(usize, [f64; 2], &HistoryTolerance, HistoryLag) -> (LteScore, Differences) {
        let limit_bias = self.limit_dc_bias();
        let switching = self.adaptive_switching();
        let rtol = self.config.rtol;
        let inv_h = interval_inverse(h);
        let inv_h1 = interval_inverse(h1);
        let inv_h2 = interval_inverse(h2);
        let inv_h01 = interval_inverse(h + h1);
        let inv_h12 = interval_inverse(h1 + h2);
        let inv_h012 = interval_inverse(h + h1 + h2);
        let spice = method == Method::SpiceTrap;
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
        move |i, [last, start], tolerance, lag| {
            let d0 = inv_h(last - start);
            let [d1, dd1] = match lag {
                HistoryLag::Cached(pair) => pair,
                HistoryLag::Samples(prev, old) => {
                    let d1 = inv_h1(start - prev);
                    let dd1 = if restart {
                        0.
                    } else {
                        inv_h12(d1 - inv_h2(prev - old))
                    };
                    [d1, dd1]
                }
            };
            let dd0 = inv_h01(d0 - d1);
            let defect = if restart {
                scale * dd0.abs()
            } else {
                scale * inv_h012(dd0 - dd1).abs()
            };
            let tol = tolerance.rate(
                h,
                last.abs().max(start.abs()),
                d0.abs().max(d1.abs()),
                rtol,
                switching,
                limit_bias,
            );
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
        if c.integrator_storage(row) {
            return self.state_rate_tolerance(row, h, charge, rate);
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
        let reference = if self.limit_dc_bias() {
            self.limit_bias_tolerance(row, h, cap, current_tol, tol)
        } else {
            tol
        };
        let reference = match self.config.chgtol {
            Some(q) if HistoryTolerance::electrical(c, row) => reference.max(rtol * q / h),
            _ => reference,
        };
        let cached = HistoryTolerance::new(c, row, cap, &self.config).rate(
            h,
            charge,
            rate,
            rtol,
            self.adaptive_switching(),
            self.limit_dc_bias(),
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
            opposed(self.x[i], x[i])
                && c.differential(i)
                && opposed(q, k * q + back * (q - old.q[i]))
                && opposed(q, endpoint.charge[i])
                && opposed(q, self.accepted.qdot[i])
                && opposed(self.accepted.qdot[i], -endpoint.flow[i])
                && (!c.device_storage(i) || self.accepted.qdot[i].abs() > c.flow_atol(i))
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
        let charge_roundoff =
            |i: usize| 64. * f64::EPSILON * q[i].abs().max(self.accepted.q[i].abs());
        let rate_reverses = |i: usize, a: f64, b: f64| {
            opposed(a, b)
                && ((q[i] - self.accepted.q[i]).abs() > charge_roundoff(i)
                    || a.abs().min(b.abs()) > c.flow_atol(i))
        };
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
        let rc_budget = (method == Method::SpiceTrap
            && self.adaptive_analog()
            && self.config.errpreset != ErrPreset::Liberal
            && !matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }))
            && !c.has_diodes()
            && !c.has_inductors()
            && c.switches.is_empty())
        .then(|| self.config.trtol.unwrap_or(7.) * self.config.errpreset.budget());
        // Match the explicit history floor on passive electrical rows.
        // On a device or a moving second plate, a small net charge can
        // hide opposing branch currents, so retain the voltage check.
        let charge_budget = self.config.chgtol.map(|q| self.config.rtol * q);
        let suspect = |i: usize| {
            let delta = x[i] - self.x[i];
            if mx {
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
            if let Some(budget) = rc_budget.filter(|_| !c.diffusion_row(i)) {
                if delta.abs() <= budget * state_tol {
                    return false;
                }
                if charge_budget.is_some_and(|floor| {
                    (q[i] - self.accepted.q[i]).abs() <= budget * floor
                        && !c.device_storage(i)
                        && !c.integrator_storage(i)
                        && HistoryTolerance::electrical(c, i)
                        && !c.coupled_charge(i, &self.x, x)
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
            if scalar != coupled && c.coupled_charge(i, &self.x, x) {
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
            if !sustained && (plan.candidates[i] == COUPLED_TURN || c.coupled_charge(i, &self.x, x))
            {
                return false;
            }
            suspect(i)
        };
        let found = if plan.prepared {
            plan.any_turn(screen)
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
            return Ok(Ringing::Quiet);
        }
        if ringing_scope.is_some() {
            scratch.ringing_profile.suspects += 1;
        }
        if method == Method::SpiceTrap && !c.needs_ringing_probe(&self.x, x, h, suspect) {
            return Ok(Ringing::Quiet);
        }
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
        if mx && (headroom || (direct && ringing_scope.is_some())) {
            // For profiling visit *all* suspects so a crossing and a defect
            // on different rows are both visible. The verdict is unchanged.
            let diagnose = direct && ringing_scope.is_some();
            let direct_mx = direct
                && method == Method::SpiceTrap
                && self.mx_adaptive_trap()
                && matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }));
            let mut crossing = false;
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
                    crossing = true;
                    if direct_mx && diagnose {
                        let scale = c.storage_state_atol(i, self.config.atol)
                            + self.config.rtol * a.abs().max(b.abs());
                        let bucket = [1., 4., 16., 64.].partition_point(|m| b.abs() > m * scale);
                        scratch.ringing_profile.ring_arrivals[bucket] += 1;
                    }
                }
                defect |= !error.is_finite() || error.abs() > tolerance;
                diffusion |= diagnose && diffusion_turn(i).is_some();
                // An unresolved arrival cannot excuse a later overshoot or
                // charge defect. Stop only once a retry is unavoidable.
                !diagnose && (crossing || defect)
            };
            if plan.prepared {
                plan.any_turn(|i| screen(i) && inspect(i));
            } else {
                plan.rows.iter().copied().any(|i| suspect(i) && inspect(i));
            }
            if headroom && !defect && !crossing {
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
            let last = c.midpoint_state(trap(end, k, &mid, history)?);
            c.recycle_solution(mid);
            c.flow_into(end, &last, &mut scratch.residual)?;
            let flow = &scratch.residual.r;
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
                unresolved
                    || rate_reverses(i, d1, -flow[i])
                    || opposed(x[i] - self.x[i], last[i] - self.x[i])
            };
            // On mx a rate ripple can be damped on subsequent intervals.
            // Keep looking after the first such row: a zero crossing or a
            // reversal of the refined displacement still requires a retry.
            let mut verdict = Ringing::Quiet;
            let mut retry = |i: usize| {
                if !confirmed(i) {
                    return false;
                }
                if !mx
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
                plan.any_turn(|i| screen(i) && retry(i))
            } else {
                plan.rows.iter().copied().any(|i| suspect(i) && retry(i))
            };
            c.recycle_solution(last);
            Ok(if reject { Ringing::Retry } else { verdict })
        };
        let verdict = refine();
        // A confirmed rejection goes straight to restore_rejected_trial,
        // which restores the accepted image before the next evaluation.
        if !matches!(verdict, Ok(Ringing::Retry)) {
            c.native_restore(&scratch.endpoint.native)?;
        }
        verdict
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
            let defect = self.config.errpreset.trap_dd3_factor()
                * h
                * ((d2 - d1) / (end - t1) - (d1 - d0) / (t2 - t)).abs();
            let rate = d0.abs().max(d1.abs()).max(d2.abs());
            let charge = start[i].abs().max(last[i].abs());
            let tol = if c.integrator_storage(i) {
                self.state_rate_tolerance(i, h, charge, rate)
            } else {
                (c.flow_atol(i) + self.config.rtol * rate)
                    .max(self.storage_tolerance(i, charge) / h)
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

    // A short conduction pulse can hide between samples on either side
    // of a sine extremum. Use one policy for peak landings and quadrature.
    fn prepare_native_current(&self, scratch: &mut TrialScratch) -> Result<()> {
        let c = &self.circuit;
        // A requested chord depth can still mean full Newton for a device
        // with private limiter state. Only probe such a device if its
        // unlimited law is memoryless and there are no other callbacks.
        let entry_chords = self.cross_step_chords() && (!c.stateful() || c.pure_osdi_transient());
        if !c.traits().osdi
            || self.config.method != Method::SpiceTrap
            || !self.adaptive_analog()
            || self.config.min_step >= self.config.max_step
            || self.config.reduced_newton
            || c.reduced_preset.is_some()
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
            || a.current_sources != 0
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
                || model.name.eq_ignore_ascii_case("psp103va")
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
        let (mut change, q1) = c.transient_probe_jacobians(end, last, &mut probe.private_scale)?;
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
            && self.circuit.drivers.is_empty()
    }

    fn reduced_step_control(&self) -> bool {
        self.config.reduced_newton && self.config.reduced_step_control && self.adaptive_analog()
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
            plan.any_turn(inspect);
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

    // DD3 predicts cubic growth. Avoid compounding the step ladder's
    // downward rounding with a second safety margin at unit growth.
    fn charge_pi_growth(&self, err: f64) -> f64 {
        self.charge_pi_growth_with_exponent(err, -0.25)
    }

    fn charge_pi_growth_with_exponent(&self, err: f64, exponent: f64) -> f64 {
        let previous = self.controller.previous_error.clamp(0.01, 1.);
        let growth = (0.96 * err.max(1e-12).powf(exponent) * previous.powf(0.06)).clamp(0.5, 2.);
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

    // Extrapolate the Newton seed only. The samples are newest first, with
    // spacings h and k. Reject ill-conditioned stencils and large excursions
    // as a unit so that the fallback preserves the coupled node increments.
    fn quadratic_predictor(
        &self,
        [base, recent, old]: [&[f64]; 3],
        dt: f64,
        h: f64,
        k: f64,
        pred: &mut Vec<f64>,
    ) -> bool {
        if !(dt > 0. && dt <= 2. * h && h <= 2. * k && h >= 0.5 * k) {
            return false;
        }
        let curve = dt * (dt + h) / (h + k);
        let spice = self.config.method == Method::SpiceTrap;
        let reduced = self.reduced_step_control() && self.circuit.pure_osdi_transient();
        let mx = reduced && self.mx_adaptive_trap();
        // Reuse the seed allocation without initializing the tail. Both
        // callers discard the partial prediction on the first veto.
        pred.clear();
        pred.reserve(base.len());
        let mut range = PredictionRange::default();
        for ((&x, &y), &z) in base.iter().zip(recent).zip(old) {
            let linear = (dt / h) * (x - y);
            let correction = curve * ((x - y) / h - (y - z) / k);
            // On a pure native bank a single switching node can veto
            // curvature for the entire circuit. Limit each correction
            // to half its secant so it cannot reverse the new slope.
            if reduced {
                if !linear.is_finite() || !correction.is_finite() || (!mx && linear.abs() > 0.2) {
                    return false;
                }
                let bound = 0.5 * linear.abs();
                let y = x + (linear + correction.clamp(-bound, bound)).clamp(-0.2, 0.2);
                if mx {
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
        if mx {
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
    // A retry owns its own one-shot bias. Ordinary MX stages can form both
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
        self.prepare_mx(previous, dt, buffers, |i| {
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
        self.prepare_mx(previous, dt, buffers, |i| {
            k * q[i] + back * (q[i] - previous.q[i])
        });
        k
    }

    fn prepare_mx(
        &self,
        previous: &ChargeSample,
        dt: f64,
        (history, guess): (&mut Vec<f64>, &mut Vec<f64>),
        rhs: impl Fn(usize) -> f64,
    ) {
        let h = self.time - previous.time;
        history.resize(self.x.len(), 0.);
        guess.resize(self.x.len(), 0.);
        if let [old, recent] = &self.controller.charge_history[..] {
            let k = recent.time - old.time;
            if dt > 0. && dt <= 2. * h && h <= 2. * k && h >= 0.5 * k {
                let curve = dt * (dt + h) / (h + k);
                let mut valid = true;
                let mut range = PredictionRange::default();
                for (i, (r, g)) in history.iter_mut().zip(guess.iter_mut()).enumerate() {
                    *r = rhs(i);
                    let (x, y, z) = (self.x[i], recent.x[i], old.x[i]);
                    let linear = (dt / h) * (x - y);
                    let correction = curve * ((x - y) / h - (y - z) / k);
                    if !linear.is_finite() || !correction.is_finite() {
                        valid = false;
                        break;
                    }
                    let bound = 0.5 * linear.abs();
                    *g = x + (linear + correction.clamp(-bound, bound)).clamp(-0.2, 0.2);
                    range.include(*g - x);
                }
                if valid {
                    self.circuit.limit_prediction(&self.x, guess, range);
                    return;
                }
            }
        }
        let ratio = self
            .circuit
            .extrapolation_ratio(dt / h, |i| self.x[i] - previous.x[i]);
        for (i, (r, g)) in history.iter_mut().zip(guess).enumerate() {
            *r = rhs(i);
            *g = self.x[i] + ratio * (self.x[i] - previous.x[i]);
        }
    }

    // Steady MX history has no restart currents or diffusion. Keep the
    // independent arithmetic in fixed lanes and visit the charge graph
    // only for exceptional curvature. The short final group uses one lane.
    fn mx_midpoint<const N: usize>(
        &self,
        method: Method,
        old: &ChargeSample,
        h: f64,
        [last, qdot, fe]: [&[f64]; 3],
        plan: &mut RingingRows,
        (start, mid): (usize, &mut [f64]),
    ) {
        let prev_h = self.time - old.time;
        let first = &self.x;
        let steady = std::cell::OnceCell::new();
        for (block, out) in mid.as_chunks_mut::<N>().0.iter_mut().enumerate() {
            let base = start + block * N;
            let mut delta = [0.; N];
            let mut prior = [0.; N];
            let mut correction = [0.; N];
            let mut turned = [false; N];
            for lane in 0..N {
                let i = base + lane;
                out[lane] = 0.5 * (first[i] + last[i]);
                delta[lane] = last[i] - first[i];
                prior[lane] = first[i] - old.x[i];
                turned[lane] = opposite_signs(delta[lane], prior[lane]);
                let change = delta[lane] / h - prior[lane] / prev_h;
                correction[lane] = 0.25 * h * (h / (h + prev_h)) * change;
            }
            for lane in 0..N {
                let i = base + lane;
                let (d, prev, turn, corr) =
                    (delta[lane], prior[lane], turned[lane], correction[lane]);
                let mut coupled = false;
                if i < plan.floors.len() {
                    let j = plan.plate[i];
                    coupled = j != i && last[j] != first[j];
                    let tol = plan.floors[i] + self.config.rtol * first[i].abs();
                    plan.candidates[i] = if coupled {
                        (turn & (d.abs() > tol) & (prev.abs() > tol)) as u8 * COUPLED_TURN
                    } else {
                        turn_candidate(d, plan.floors[i], turn, self.accepted.qdot[i], fe[i])
                    };
                }
                let limit = 0.25 * d.abs();
                let settling = || match plan.kinds[i] {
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
        (mid, mut screen): (&mut [f64], Option<&mut RingingRows>),
    ) {
        let c = &self.circuit;
        let prev_h = self.time - old.time;
        // Reduced Gear skips the ringing check. With a full stencil there
        // are no restart currents and damping always limits curvature.
        if screen.is_none()
            && method == Method::Gear2
            && self.config.method == Method::SpiceTrap
            && self.reduced_step_control()
            && self.controller.charge_history.len() == 2
        {
            for (i, out) in mid.iter_mut().enumerate() {
                let delta = last[i] - self.x[i];
                let prior = self.x[i] - old.x[i];
                let change = delta / h - prior / prev_h;
                let corr = 0.25 * h * (h / (h + prev_h)) * change;
                let limit = 0.25 * delta.abs();
                *out = 0.5 * (first[i] + last[i]) - corr.clamp(-limit, limit);
            }
            return;
        }
        if let Some(plan) = screen.as_deref_mut().filter(|_| {
            self.mx_adaptive_trap()
                && matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }))
        }) {
            let n = mid.len() / 4 * 4;
            self.mx_midpoint::<4>(method, old, h, [last, qdot, fe], plan, (0, &mut mid[..n]));
            self.mx_midpoint::<1>(method, old, h, [last, qdot, fe], plan, (n, &mut mid[n..]));
            return;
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
            q: endpoint.charge.clone().into(),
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
        let failure = match c.jump_with_current(t, &self.x, q, &[], &[], backend) {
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
        let mut jump = c.jump_with_current(t, &self.x, q, &g.product(&shift), &[], backend)?;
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
        let predict = prediction != Prediction::Off;
        let _history = Integrate::StageHistory.enter();
        let t = self.time;
        let h = end - t;
        let incoming = self.circuit.before_source_jump(t, end);
        let c = incoming.as_ref().unwrap_or(&self.circuit);
        // Average the two endpoint partitions only in the startup solve.
        // The accepted endpoint and all later steps use the ordinary law.
        let startup = (t == 0. && self.config.uic && c.has_meyer_gates())
            .then(|| c.meyer_start(&self.x))
            .transpose()?;
        let cell = self.controller.noise_cell.as_ref();
        let mut max_c_igid_squared = cell.map_or(0., |c| c.max_c2);
        let mut stage = |time,
                         base: &[f64],
                         prediction: Option<&[f64]>,
                         k,
                         history: &mut [f64],
                         weight: f64,
                         factors: &mut Option<_>| {
            c.feedthrough_history(time, k, history);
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
                c.project_floating_history(history, &cell.current);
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
                    c.project_floating_history(history, noise);
                }
            } else {
                c.project_floating_history(history, &[]);
            }
            let (circuit, guess) = match &startup {
                Some((circuit, guess)) => (circuit, guess.as_slice()),
                None => (c, prediction.unwrap_or(base)),
            };
            let _newton = Integrate::Newton.enter();
            circuit
                .factored_stage(time, guess, k, history, &self.config.backend, factors)
                .map_err(|failure| TrialFailure::newton(time, prediction.is_some(), failure))
        };
        let sample = self.current_sample()?;
        let initial = startup
            .as_ref()
            .map(|_| c.initial_charge(&self.x))
            .transpose()?;
        let q = initial.as_deref().unwrap_or(&sample.q);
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
        let outgoing = c
            .after_pwl_jump(t)
            .filter(|_| self.config.adaptive && !c.nonlinear_nodal_charge());
        let corner = outgoing.is_some()
            || (self.at_initial_dc() && c.initial_source_jump())
            || self.config.adaptive
                && c.capacitive_source_corner(t)
                && (matches!(method, Method::BackwardEuler | Method::TrBdf2)
                    || !c.nonlinear_nodal_charge());
        // A SPICE voltage clamp replaces KCL only during DC. Keep the
        // published DC point, but start the outgoing polynomial and history
        // on the unconstrained manifold, even on a fixed mesh.
        let release_ic = self.releasing_ic();
        let mut floating_group = false;
        let (mut first, qdot) = if startup.is_none() && cell.is_none() && (release_ic || corner) {
            // The projected right limit seeds both this dense step and the
            // previous sample used by the next Trap/Gear midpoint.
            let c = outgoing.as_ref().unwrap_or(c);
            let jump = if corner
                && !release_ic
                && t > 0.
                && method == Method::SpiceTrap
                && !self.config.reduced_newton
            {
                self.project_flux_corner(c, q)?
            } else {
                let project = |target: &[f64]| {
                    c.jump_with_current(t, &self.x, target, &[], &[], &self.config.backend)
                };
                match project(q) {
                    Err(e)
                        if !release_ic
                            && c.tral.is_some()
                            && !crate::circuit::is_fatal_osdi_error(&e) =>
                    {
                        let charge = retry_jump_charge(c, &sample.native, t, &self.x, q);
                        let Some(exact) = charge? else {
                            return Err(e.into());
                        };
                        project(&exact)?
                    }
                    result => result?,
                }
            };
            floating_group = jump.floating_group;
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
        let replay = !c.drivers.is_empty() && !c.traits().osdi;
        // Fill the whole flat RHS in one pass. Only non-storage rows can
        // need the KCL correction, even when a storage charge is exactly zero.
        let algebraic = if spice && !wiener {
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
        let trap_history = |buffer: &mut Vec<f64>, k: f64| {
            let rows = q.iter().zip(qdot.iter());
            if algebraic.is_empty() {
                refill(buffer, rows.map(|(v, d)| k * v + d));
            } else {
                // Apply the algebraic correction as each row is formed.
                // Preserve k * (-0.0) + (-0.0) and driven bridge replay.
                refill(
                    buffer,
                    rows.zip(algebraic)
                        .enumerate()
                        .map(|(i, ((&v, &d), &algebraic))| {
                            if (algebraic & (v == 0.) & (d != 0.))
                                && !(replay && d.abs() <= c.flow_atol(i).min(1e-12))
                            {
                                0.
                            } else {
                                k * v + d
                            }
                        }),
                );
            }
        };
        let mut tr = |frac: f64| {
            let k = 2. / (h * frac);
            trap_history(&mut scratch.history, k);
            let hist = &mut scratch.history;
            stage(t + h * frac, &first, None, k, hist, 2., &mut None)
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
        let at_floor = end <= t + self.config.min_step.max(t.next_up() - t);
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
        let ramp_pads = c.drivers.iter().filter_map(|d| {
            let i = d.pad.0;
            if d.pad == crate::GROUND || c.differential(i) {
                return None;
            }
            let [up, down] = d.slopes(t);
            (up + down != 0.).then_some(i)
        });
        let mut ramp_mid = None;
        let mut refined_charge = None;
        let mut sampled_midpoint = false;
        let mut dense_rate = None;
        let (m, mut mid, mut last, report) = match method {
            Method::TrBdf2 => {
                let k = 2. / (GAMMA * h);
                let tm = t + h * GAMMA;
                let history = refill(
                    &mut scratch.history,
                    q.iter().zip(qdot.iter()).map(|(q, d)| k * q + d),
                );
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
                    && guess.is_none_or(|x| {
                        x.iter()
                            .zip(first.iter())
                            .all(|(a, b)| (a - b).abs() <= 0.01)
                    })
                {
                    c.arm_stage_tangent();
                }
                let (mid, report) = stage(tm, &first, guess, k, history, 2., &mut factors)?;
                if factors.is_some() && (c.traits().nonlinear() || !c.factor_reusable(tm, end)) {
                    factors = None;
                }
                let weight = 1. / (GAMMA * (2. - GAMMA));
                sampled_midpoint = c.traits().osdi && self.config.adaptive && !with_history;
                let combine = |i: usize, m| k * (q[i] + weight * (m - q[i]));
                if let Some(plan) = linear_charge {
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
                let (last, report) = stage(end, &mid, guess, k, history, 1., &mut factors)?;
                (GAMMA, mid, last, report)
            }
            Method::SpiceTrap | Method::Gear2 => {
                if restart
                    && self.config.adaptive
                    && self.config.noise_seed().is_none()
                    && ramp_pads.clone().next().is_some()
                {
                    ramp_mid = Some(c.midpoint_state(tr(0.5)?));
                    c.native_restore(&sample.native)?;
                }
                // At the mesh floor, Trap integrates the dense current chord
                // exactly. Use it for a linear discharge only if it does not
                // overshoot. For h > 2*tau retain the damped Euler restart.
                let mut trap = None;
                if switched && at_floor && !force_restart && !c.traits().nonlinear() {
                    let (candidate, report) = tr(1.)?;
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
                                && self.mx_adaptive_trap()
                                && matches!(c.reduced_preset, Some(crate::ReducedPreset::Mx { .. }))
                                && c.pure_osdi_transient()
                                && cell.is_none()
                        });
                        let (k, history) = if let Some(old) = fused {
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
                                refill(
                                    &mut scratch.history,
                                    q.iter()
                                        .zip(old.q.iter())
                                        .map(|(v, u)| k * v + back * (v - u)),
                                ),
                            )
                        } else if restart {
                            (
                                1. / h,
                                refill(&mut scratch.history, q.iter().map(|v| v / h)),
                            )
                        } else {
                            let k = 2. / h;
                            trap_history(&mut scratch.history, k);
                            (k, scratch.history.as_mut_slice())
                        };
                        let guess = if prediction == Prediction::LteRetry || fused.is_some() {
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
                            && guess.is_none_or(|x| {
                                x.iter()
                                    .zip(self.x.iter())
                                    .all(|(a, b)| (a - b).abs() <= 0.01)
                            })
                        {
                            c.arm_stage_tangent();
                        }
                        stage(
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
                let mid = c.midpoint_state(tr(0.5)?);
                if c.stateful() || c.tral.is_some() {
                    if self.config.adaptive {
                        c.flow_into(t + 0.5 * h, &mid, &mut scratch.residual)?;
                        sampled_midpoint = true;
                    }
                    c.native_restore(&sample.native)?;
                }
                let (last, report) = tr(1.)?;
                (0.5, mid, last, report)
            }
            Method::BackwardEuler => {
                let tm = t + 0.5 * h;
                let half = if self.config.adaptive && (c.stateful() || c.tral.is_some()) {
                    let history = refill(&mut scratch.history, q.iter().map(|q| 2. * q / h));
                    let half = stage(tm, &first, None, 2. / h, history, 1., &mut None)?;
                    let mid = c.midpoint_state(half);
                    c.flow_into(tm, &mid, &mut scratch.residual)?;
                    sampled_midpoint = true;
                    c.native_restore(&sample.native)?;
                    Some(mid)
                } else {
                    None
                };
                let hist = refill(&mut scratch.history, q.iter().map(|v| v / h));
                let corrected = self.adaptive_analog() && c.euler_ramp_history(t, end, hist);
                let (last, report) = stage(end, &first, None, 1. / h, hist, 1., &mut None)?;
                let mid = if let Some(mid) = half {
                    mid
                } else if self.config.adaptive {
                    let history = refill(&mut scratch.history, q.iter().map(|q| 2. * q / h));
                    if corrected {
                        c.euler_ramp_history(t, tm, history);
                    }
                    let mut factors = None;
                    let half = stage(tm, &first, None, 2. / h, history, 1., &mut factors)?;
                    if corrected {
                        // Only passive RLC steps get a ramp correction. Both halves
                        // share a matrix, but the second starts with Q(mid) and
                        // integrates only the remaining segment of the ramp.
                        let (mid, mid_report) = half;
                        c.stage_history(tm, &mid, mid_report, history, None, |_, q| 2. * q / h)?;
                        c.euler_ramp_history(tm, end, history);
                        let (fine, fine_report) =
                            stage(end, &mid, None, 2. / h, history, 1., &mut factors)?;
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
            endpoint.charge.resize(last.len(), empty);
            plan.map_into(&last, &mut endpoint.charge, empty, |_, q| q)?;
            // Preserve a sampled midpoint and evaluate every flow row.
            std::mem::swap(&mut endpoint.flow, &mut scratch.residual.r);
            let bound = c.flow_into(end, &last, &mut scratch.residual);
            std::mem::swap(&mut endpoint.flow, &mut scratch.residual.r);
            endpoint.bound_step = bound?;
            endpoint.native = None;
            endpoint.native_truncation = None;
        } else {
            c.sample_endpoint_into(end, &last, report, charge_control, endpoint)?;
        }
        if self.config.method == Method::SpiceTrap && self.adaptive_analog() {
            c.recover_plate_currents(t..end, &first, &mut mid, &mut last, &mut endpoint.flow);
        }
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
                (&mut mid, screen),
            );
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
                1. / 0.9_f64.powi(2)
            } else {
                1.
            };
        scratch.lte.history_peak = None;
        let mut restart_after_decay = false;
        let mut smooth_mx = false;
        scratch.lte.track_tral = method == Method::Gear2 && c.reduced_newton && tral.is_some();
        let (raw_error, lte_failure) = if !self.config.adaptive {
            (0., None)
        } else {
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
                    [&first, &mid, &last],
                    [w0 - first_weight, we - last_weight],
                    self.config.atol,
                    self.config.rtol,
                )
                .map(|(i, score)| (LteKind::Port, i, score));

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
            let junctions = self
                .control_diode_current()
                .then(|| {
                    c.diode_quadrature_errors(
                        &first,
                        &last,
                        self.config.rtol,
                        self.config.trtol.unwrap_or(7.),
                    )
                })
                .into_iter()
                .flatten()
                .map(|(i, score)| (LteKind::Algebraic, i, score));
            // A memoryless limiter or comparator can have a fast edge even
            // when the driving state is a linear phase ramp. Monitor the
            // area between its dense quadratic and chord over a max step.
            let outputs = (spice && previous.is_some() && self.control_feedback())
                .then_some(0..c.physical_unknowns())
                .into_iter()
                .flatten()
                .filter(|&i| !c.differential(i) && !c.source_branch(i))
                .map(|i| {
                    let bend = (mid[i] - 0.5 * (first[i] + last[i])).abs();
                    let tol = c.state_atol(i, self.config.atol)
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
                let sample = ramp_mid.as_ref().unwrap_or(&mid)[i];
                let chord = first[i] + m * (last[i] - first[i]);
                let tol = c.state_atol(i, self.config.atol)
                    + self.config.rtol * first[i].abs().max(last[i].abs());
                (LteKind::Algebraic, i, (sample - chord).abs() / tol)
            });
            let ports = ports
                .chain(launches)
                .chain(junctions)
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
                    let chgtol = self.config.chgtol;
                    let cache = &mut scratch.history_tolerances;
                    if cache
                        .as_ref()
                        .is_some_and(|t| !Arc::ptr_eq(&t.topology, &c.topology))
                    {
                        scratch.accepted_dd3.clear();
                    }
                    let tolerances = match cache {
                        Some(t)
                            if Arc::ptr_eq(&t.topology, &c.topology)
                                && t.atol == atol
                                && t.chgtol == chgtol =>
                        {
                            t
                        }
                        _ => cache.insert(HistoryTolerances {
                            topology: c.topology.clone(),
                            atol,
                            chgtol,
                            entries: plan
                                .rows
                                .iter()
                                .copied()
                                .chain(plan.caps.iter().map(|&(_, _, cap, row)| (row, Some(cap))))
                                .map(|(i, cap)| HistoryTolerance::new(c, i, cap, &self.config))
                                .collect(),
                        }),
                    };
                    // TRAL can repair the start charge alone, without
                    // returning a replacement for the two older samples.
                    let cached = (self.controller.charge_history.dd3_valid
                        && !restart
                        && repaired_history.is_none()
                        && sample
                            .truncation
                            .as_ref()
                            .is_some_and(|start| Arc::ptr_eq(start, q))
                        && Arc::ptr_eq(&first, &sample.x)
                        && scratch.accepted_dd3.len() == tolerances.entries.len())
                    .then_some(&scratch.accepted_dd3);
                    let score = &score;
                    let last = &last;
                    let first = &first;
                    let storage = |range: Range<usize>| {
                        let rows = &plan.rows[range.start.min(split)..range.end.min(split)];
                        let caps = &plan.caps
                            [range.start.saturating_sub(split)..range.end.saturating_sub(split)];
                        let start = range.start;
                        let (row_tol, cap_tol) = tolerances.entries[range].split_at(rows.len());
                        rows.iter()
                            .zip(row_tol)
                            .enumerate()
                            .map(move |(j, (&(i, _), tol))| {
                                let lag = cached.map_or_else(
                                    || HistoryLag::Samples(q1[i], q2[i]),
                                    |d| HistoryLag::Cached(d[start + j]),
                                );
                                score(i, [qe[i], q[i]], tol, lag)
                            })
                            .chain(caps.iter().zip(cap_tol).enumerate().map(
                                move |(j, (&(p, n, cap, row), tol))| {
                                    let charge = |x: &[f64]| cap * (voltage(x, p) - voltage(x, n));
                                    let lag = cached.map_or_else(
                                        || {
                                            HistoryLag::Samples(
                                                charge(&previous.x),
                                                charge(&older.x),
                                            )
                                        },
                                        |d| HistoryLag::Cached(d[start + rows.len() + j]),
                                    );
                                    score(row, [charge(last), charge(first)], tol, lag)
                                },
                            ))
                    };
                    scratch.lte.history_mult = smooth_mx.then_some(MX_CHARGE_TRTOL_MULT);
                    measure_stencil::<true, _>(
                        &mut scratch.lte,
                        split + plan.caps.len(),
                        self.config.osdi_workers,
                        storage,
                        ports,
                        boundary,
                        self.reduced_step_control(),
                    )?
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
                    // at fixed mutual flux. A resistively driven voltage
                    // ramp also resets history, but leaves that rate continuous.
                    let startup_trap = adaptive_trap_start
                        && (t == 0.
                            || !c.traits().nl_charge
                            || (corner
                                && c.inductor_branches().any(|Node(i)| {
                                    (qdot[i] - sample.qdot[i]).abs() > c.flow_atol(i)
                                })));
                    // A ramp step bound only resolves the driving edge.
                    // Check assembled charge on every storage row, including
                    // grounded and floating terminals in the same network.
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
                        restart_after_decay = (0..c.physical_unknowns()).any(|i| {
                            c.has_charge_storage(i)
                                && qdot[i].abs() >= 2. * fe[i].abs()
                                && qdot[i].abs() > c.flow_atol(i)
                        });
                    }
                    let qdot = dense_rate.as_deref().unwrap_or(&qdot);
                    let limit_bias = self.limit_dc_bias();
                    let startup = |rows: Range<usize>| {
                        rows.filter(|&i| {
                            c.has_charge_storage(i)
                                && (check_differential
                                    || !c.differential(i)
                                    || startup_trap
                                    || (switched && qdot[i].abs() > fe[i].abs()))
                        })
                        .map(|i| {
                            let defect = (qe[i] - q[i]) / h - 0.5 * (qdot[i] - fe[i]);
                            let defect = cell.map_or(defect, |cell| defect - cell.current[i]);
                            let rate = qdot[i].abs().max(fe[i].abs());
                            let charge = q[i].abs().max(qe[i].abs());
                            let tol = if c.integrator_storage(i) {
                                self.state_rate_tolerance(i, h, charge, rate)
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
                                    stored_tol.max(c.absolute_charge_tolerance(i) + state_tol) / h,
                                );
                                // A tiny shunt (including TT * GMIN) must not
                                // set the voltage resolution for device charge.
                                let mut bias_cap = c.linear_capacitance(i);
                                if let Some(cap) =
                                    capacitance.as_ref().filter(|_| c.device_storage(i))
                                {
                                    bias_cap = bias_cap.map(|linear| linear + cap.get(i, i).abs());
                                }
                                // A falling rate on a linear capacitor after a
                                // history cut is not regenerative. Keep its
                                // ordinary charge scale even when a device
                                // stamps the resistive part of the RC network.
                                let tol = if !limit_bias
                                    || (startup_trap
                                        && t > 0.
                                        && !switched
                                        && qdot[i].abs() > fe[i].abs()
                                        && !opposed(qdot[i], -fe[i]))
                                {
                                    tol
                                } else {
                                    self.limit_bias_tolerance(i, h, bias_cap, current_tol, tol)
                                };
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
                            [&mid, &last],
                            &endpoint.native,
                            &mut scratch.bias,
                        )?
                    } else {
                        None
                    };
                    let physical = c.physical_unknowns();
                    // The second-step stencil also visits device-local storage.
                    let rows = if second_step.is_some() {
                        start_storage.as_ref().unwrap().len()
                    } else {
                        physical
                    };
                    measure_lte(
                        &mut scratch.lte,
                        rows,
                        self.config.osdi_workers,
                        |range| {
                            let startup = startup(range.start..range.end.min(physical));
                            startup.chain(second_step.iter().flat_map(move |score| {
                                range
                                    .clone()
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
                if !sampled_midpoint {
                    c.flow_into(t + h * m, &mid, &mut scratch.residual)?;
                    c.native_restore(&endpoint.native)?;
                }
                let fm = &scratch.residual.r;
                let capacitance = c
                    .traits()
                    .nl_charge
                    .then(|| c.capacitance(end, &last))
                    .transpose()?;
                let charge_defect = |i: usize| {
                    let flow = w0 * -qdot[i] + wm * fm[i] + we * fe[i];
                    let flow = cell.map_or(flow, |c| flow - c.current[i]);
                    let defect = (qe[i] - q[i] + h * flow).abs();
                    // The ramp correction can cancel the embedded defect.
                    // Two half steps halve BE's leading local error, so double
                    // their discrepancy to estimate the full step's error.
                    if let Some(fine) = refined_charge {
                        let doubled = 2. * (qe[i] - fine[i]).abs();
                        if doubled > defect {
                            return doubled;
                        }
                    }
                    defect
                };
                let embedded = |rows: Range<usize>| {
                    rows.filter_map(|i| {
                        // A device on another row must not introduce a charge
                        // floor or change the linear row's voltage stencil.
                        let scale = if c.integrator_storage(i) {
                            self.storage_tolerance(i, q[i].abs().max(qe[i].abs()))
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
                                (c.absolute_charge_tolerance(i) + weighted).max(1e-18)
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
                        } else if !c.source_branch(i)
                            || !(c.traits().osdi || c.drives_differentiated_charge(i))
                        {
                            // For device and feedthrough charge, control the
                            // terminal charge above. Interpolating the discretized
                            // source current can amplify roundoff as h falls.
                            let interpolated = first[i] + m * (last[i] - first[i]);
                            let scale = c.state_atol(i, self.config.atol)
                                + self.config.rtol * first[i].abs().max(last[i].abs());
                            Some((LteKind::Algebraic, i, (mid[i] - interpolated).abs() / scale))
                        } else {
                            None
                        }
                    })
                };
                // A voltage-independent charge still has a quadrature defect.
                // Its state is algebraic, so keep the interpolation check too.
                let explicit = |rows: Range<usize>| {
                    rows.filter(|&i| c.has_charge_storage(i) && !c.differential(i))
                        .map(|i| {
                            let scale = self.storage_tolerance(i, q[i].abs().max(qe[i].abs()));
                            (
                                LteKind::Charge,
                                i,
                                charge_defect(i) / scale.max(h * c.flow_atol(i)).max(1e-18),
                            )
                        })
                };
                measure_lte(
                    &mut scratch.lte,
                    c.physical_unknowns(),
                    self.config.osdi_workers,
                    |rows| embedded(rows.clone()).chain(explicit(rows)),
                    ports,
                    boundary,
                    false,
                )?
            }
        };
        drop(lte);
        Ok(Trial {
            floating_group,
            smooth_mx,
            source_jump: incoming.is_some(),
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
        self.config.initial_step = h;
        // A replay inherits the snapshot's proposal, even on a fixed mesh.
        self.controller.next_h = h;
    }

    pub(crate) fn prepare_event_shooting(&mut self, factor: f64, snap_endpoints: bool) {
        self.config.adaptive = false;
        self.event_shooting = snap_endpoints;
        self.set_replay_step(self.config.max_step * factor);
    }

    pub(crate) fn prepare_forced_shooting(&mut self, end: f64) {
        self.config.adaptive = false;
        let h = self.controller.next_h;
        let span = end - self.time;
        let intervals = (span / h).round();
        // If a whole number of steps nominally spans the period but h is
        // unrepresentable near its end, rounding down needs one more step.
        // Spread it over the period to preserve uniform source quadrature.
        if h == self.config.max_step && intervals * h == span && end - (end - h) != h {
            self.controller.next_h = span / (intervals + 1.);
        }
    }

    pub(crate) fn fixed_mesh_step(&mut self, end: f64) -> Result<DenseStep> {
        self.controller.next_h = end - self.time;
        // Autonomous shooting has verified all prescribed sources stay constant.
        // Flat PWL/PULSE knots are sample requests for an ordinary transient.
        let (step, _) = self.step_with_break(end, None, CrossingReport::All)?;
        if step.end != end || step.method != Method::TrBdf2 {
            return Err(error("could not take the prescribed TR-BDF2 shooting step"));
        }
        Ok(step)
    }

    /// Advance one accepted DAE step. Only explicitly invasive guards or a
    /// switch topology change can shorten a step after root isolation.
    pub fn step(&mut self, limit: f64) -> Result<(DenseStep, Vec<Crossing>)> {
        self.step_reporting(limit, CrossingReport::All)
    }

    pub(crate) fn step_reporting(
        &mut self,
        limit: f64,
        report: CrossingReport,
    ) -> Result<(DenseStep, Vec<Crossing>)> {
        self.step_with_break(limit, self.circuit.next_break(self.time), report)
    }
    fn step_with_break(
        &mut self,
        limit: f64,
        next_break: Option<f64>,
        report: CrossingReport,
    ) -> Result<(DenseStep, Vec<Crossing>)> {
        for channel in self.circuit.channels.iter() {
            channel.require_transient()?;
        }
        let transaction = self.circuit.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        self.circuit.spd_ldlt = self.config.spd_ldlt;
        self.circuit.sparse_lu_mode = self.config.sparse_lu_mode;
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
        self.circuit.native_step_origin(Some(self.time))?;
        let prior_rejected = self.stats.rejected;
        let mut scratch = std::mem::take(&mut self.scratch);
        let mut result = self.step_locked(limit, next_break, report, &mut scratch);
        self.scratch = scratch;
        self.circuit.native_step_origin(None)?;
        if let Err(cause) = &mut result {
            self.circuit.clear_stage_tangent();
            self.circuit.restore_rejected_trial(&self.accepted.native)?;
            if self.stats.rejected > prior_rejected {
                if let crate::api::AmsError::ProtocolViolation(message) = cause {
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
        result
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
                true,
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
                (fmax, self.config.noise_stop, &self.config.noise_names),
                self.config.noise_scale,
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
            self.circuit.transient_device_noise(&self.x, None)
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
            self.circuit.line_step_limit()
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
            self.accepted.native = self.circuit.native_snapshot();
        }
        Ok(())
    }

    fn step_locked(
        &mut self,
        limit: f64,
        next_break: Option<f64>,
        report: CrossingReport,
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
            && self.circuit.switches.iter().any(|s| s.control.is_some())
        {
            self.commit_left(None, &[], &mut initial_events)?;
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
            cap = cap.min(self.circuit.next_break(self.time).unwrap_or(limit));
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
        let floor = self.config.min_step.max(self.time.next_up() - self.time);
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
                let bound = ramp * self.config.rtol.sqrt().min(0.01);
                next_h = next_h.min(bound.min(self.config.initial_step).max(floor));
            }
        }
        let breakpoint_cap = next_break == Some(cap);
        let original_cap = cap;
        if cap < limit && cap < cell_end {
            let slack = (8. * f64::EPSILON * cap).min(0.25 * next_h.min(cap - self.time));
            let latest = (cap + slack).min(limit).min(cell_end);
            cap = if self.config.adaptive {
                self.circuit.coincident_break_end(cap, latest)
            } else {
                self.circuit.coincident_pulse_end(cap, latest, false)
            };
        }
        // Decimal endpoints and computed source edges can differ by a few
        // ulps. A separate tail step loses (Q_new - Q_old) / dt to cancellation.
        // Keep the requested time and retain the corner for history restart.
        if cap < limit
            && limit <= cell_end
            && limit - cap <= (8. * f64::EPSILON * limit).min(0.25 * next_h.min(cap - self.time))
            && self.circuit.isolated_source_break(cap, limit)
        {
            cap = limit;
        }
        // Source coalescing must never move a native event by even one ULP.
        cap = cap.min(native_break.unwrap_or(limit));
        let meyer_start = self.time == 0. && self.config.uic && self.circuit.has_meyer_gates();
        if meyer_start {
            next_h = next_h.min((0.01 * self.config.max_step).max(floor));
        }
        let mut end = (self.time + next_h).min(cap);
        let mut damping = self.controller.damping();
        let mut method = match self.config.method {
            _ if meyer_start => Method::BackwardEuler,
            Method::Trapezoidal if damping > 0 => Method::TrBdf2,
            Method::SpiceTrap if damping > 0 && self.config.noise_seed().is_none() => Method::Gear2,
            // Form one self-starting second-order interval entirely on
            // the outgoing side. Its left charge and endpoint then supply
            // both samples of the next one-stage Gear stencil.
            Method::Gear2
                if reduced
                    && self.controller.previous.is_none()
                    && self.time > 0.
                    && self.circuit.is_corner(self.time) =>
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
        // history (the forcing is smooth here).
        self.prepare_native_current(scratch)?;
        if self.control_diode_current() || scratch.current_probe.is_some() {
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
        let governed = self.circuit.reduced_newton
            && self.circuit.tral.is_some_and(|cfg| cfg.rho_v == MX_RADIUS);
        let governor = self.controller.governor();
        let wake_start = (governed && !governor.paused()).then(|| self.tral_stats().defect_wakes);
        // Retry policy is local to this accepted origin. Never publish it
        // in a controller, checkpoint, or shared circuit workspace.
        let mut sync_tral = false;
        let mut numerical_rejects = 0;
        let mut failed_storage = Vec::new();
        let mut lte_rejected = false;
        let mut force_restart = false;
        let mut prev_alg_err = None;
        let mx = self.mx_adaptive_trap();
        let mut prediction = Prediction::History;
        let mut bracket = None::<(f64, f64)>;
        let mut knee_bracket = None::<(f64, f64, f64)>;
        let landing_tol = (8. * f64::EPSILON * end.abs()).max((end - self.time) * 1e-13);
        let mut ring_refactors = None;
        // Trap and Gear use backward Euler for their first interval.
        let mut uic = (self.time == 0.
            && self.config.uic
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
            let h = end - self.time;
            let escaping = uic.take_if(|start| start.escaped).is_some();
            if h <= 0. {
                return Err(error("time step below floating point resolution"));
            }
            // Only the first attempt may probe the preceding step's factor.
            if self.tangent_scope == TangentScope::Trajectory
                && attempt == 0
                && (matches!(method, Method::SpiceTrap | Method::Gear2) || self.ladder_tr_bdf2())
            {
                self.circuit.reset_entry_gate();
            } else {
                self.circuit.clear_stage_tangent();
            }
            if attempt == 0 {
                self.circuit.restore_accepted_trial(&self.accepted.native)?;
            } else {
                self.restore_retry(rejected_image)?;
            }
            self.circuit
                .begin_linear_trial(self.config.sqrt2_ladder() && end == cap);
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
                // Gear drops its incoming history at a corner. Keep the
                // outgoing Euler sample native too: it and the landing
                // supply both charges for the first BDF2 step. Recompute
                // from the accepted origin so every retry uses the same law.
                let gear_start = self.config.method == Method::Gear2
                    && self.config.adaptive
                    && self.controller.previous.is_none()
                    && self.time > 0.
                    && c.is_corner(self.time);
                let exact_corner = (landing || gear_start)
                    && (self.config.rtol.min(c.newton_tolerances()[0]) < 1e-4
                        || !c.history_capacitors().is_empty()
                        || (self.config.adaptive && !c.stateful()));
                let sync = sync_tral || end == limit || exact_corner;
                if !c.reduced_newton {
                    // Full Newton uses motion on any unknown, even at a stop.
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
                    let native_restart = gear_start && exact_corner;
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
            let Trial {
                floating_group,
                smooth_mx,
                source_jump,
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
                    e.record(&mut self.stats.failures, h);
                    // A predictor can cross a cutoff even at the minimum step.
                    // Retry once from the accepted bias (or the TR stage), keeping
                    // the integration stencil, noise interval and LTE test intact.
                    let retry_bias = e.predicted && self.circuit.traits().nonlinear();
                    // A nonlinear charge projection at the corner can be
                    // singular independently of h. Euler needs no outgoing
                    // slope, so try it once before cutting the interval.
                    let retry_euler = method == Method::TrBdf2
                        && self.config.method == Method::Gear2
                        && !retry_bias;
                    let retry_end =
                        self.time + self.config.retry_step(h * 0.25).max(self.config.min_step);
                    if crate::circuit::is_fatal_osdi_error(&e.cause)
                        || !self.config.adaptive
                        || (!retry_bias
                            && !retry_euler
                            && (h <= self.config.min_step
                                || retry_end <= self.time
                                || retry_end >= end))
                        || attempt == 127
                    {
                        return Err(self
                            .stats
                            .failures
                            .attach(&self.circuit, e.diagnose(&self.circuit)));
                    }
                    if retry_bias {
                        prediction = Prediction::Off;
                    } else if retry_euler {
                        method = Method::Gear2;
                        bracket = None;
                    } else {
                        end = uic
                            .as_mut()
                            .filter(|_| e.newton_time.is_some())
                            .and_then(|start| start.escape(retry_end - self.time))
                            .unwrap_or(retry_end);
                        bracket = None;
                    }
                    if e.newton_time.is_some() {
                        self.stats.rejection_reasons.newton += 1;
                        numerical_rejects += 1;
                        sync_tral |= numerical_rejects >= 2;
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
            let charge_corner =
                if charge_control && matches!(method, Method::SpiceTrap | Method::Gear2) {
                    let _crossings = Integrate::ChargeCrossings.enter();
                    self.circuit
                        .charge_crossings(&first, &last)
                        .inspect(|&(excess, knee)| {
                            // Only an endpoint at the knot needs an explicit side.
                            // Past it (e.g. at the step floor), use the actual slope.
                            if excess == 0. {
                                knees.push(knee);
                            }
                        })
                        .max_by(|a, b| a.0.total_cmp(&b.0))
                } else {
                    None
                };
            if let Some((excess, corner)) = charge_corner {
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
            } else if let Some((_, high, excess)) = knee {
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
            // The initial impulse has no smooth left rate for the LTE
            // estimate. Require Newton convergence on the short BE step.
            let waive_lte = (meyer_start || escaping) && euler;
            let err = if waive_lte { err.min(1.) } else { err };
            if let Some(top) = lte_failure.filter(|_| !waive_lte) {
                self.stats.failures.record(end, h, Failure::Lte(top));
                // A persistent algebraic error can be independent of h.
                // Retry this same interval with Euler and recheck all LTEs.
                let algebraic_trap = step_method == Method::SpiceTrap && algebraic_only;
                let restart = algebraic_trap
                    && attempt >= 1
                    && last_alg_err.is_some_and(|prev| err >= 0.9 * prev);
                if (!restart && h <= self.config.min_step) || attempt == 127 {
                    let reason = if h <= self.config.min_step {
                        "LTE tolerance at minimum step"
                    } else {
                        "LTE retry limit"
                    };
                    return Err(self.stats.failures.attach(&self.circuit, error(reason)));
                }
                if restart {
                    force_restart = true;
                } else {
                    prev_alg_err = algebraic_trap.then_some(err);
                    let reduction = if reduced
                        && step_method == Method::SpiceTrap
                        && self.controller.charge_history.len() == 2
                    {
                        // Use the order of the filled DD3 stencil. A
                        // square-root cut can cost multiple recovery steps.
                        (0.85 / err.cbrt()).clamp(0.1, 0.8)
                    } else if switching_control {
                        // A restart or a rate-limited row can scale only
                        // quadratically. Leave margin on the retry as the
                        // endpoint and its tolerance both move with h.
                        (0.8 / err.sqrt()).clamp(0.05, 0.8)
                    } else if charge_control {
                        err.sqrt().recip().clamp(0.1, 0.9)
                    } else {
                        (0.85 * err.powf(-1. / 3.)).clamp(0.1, 0.8)
                    };
                    let retry_h = self.config.retry_step(h * reduction);
                    let retry_end = self.time + retry_h.max(floor);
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
                        refill(
                            &mut scratch.bias,
                            first.iter().zip(&last).map(|(x, y)| {
                                let value = x + ratio * (y - x);
                                range.include(value - x);
                                value
                            }),
                        );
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
                    sync_tral |= method == Method::Gear2 && !self.circuit.reduced_newton;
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
                scratch.recycle_trial(&self.circuit, &self.config, stage, last);
                continue;
            }
            // Keep the reference mesh's free-discharge safeguard separate
            // from Trap. Reduced Gear uses charge LTE alone.
            let decay = !reduced
                && self.config.method == Method::Gear2
                && step_method == Method::Gear2
                && self.gear_decay_overshoot(h, &last, endpoint);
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
                self.ringing(end, step_method, &last, ring_err, direct, scratch)
                    .map_err(|failure| {
                        failure.record(&mut self.stats.failures, h);
                        self.stats
                            .failures
                            .attach(&self.circuit, failure.diagnose(&self.circuit))
                    })?
            } else {
                Ringing::Quiet
            };
            if decay || trap_ringing == Ringing::Retry {
                if decay {
                    force_restart = true;
                } else if method == Method::SpiceTrap {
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
                            refill(
                                &mut scratch.bias,
                                first.iter().zip(&last).enumerate().map(|(i, (&x, &y))| {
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
                                }),
                            );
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
                    // BDF2 itself can overshoot a fast pole on a coarse mesh.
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
            let s = DenseStep {
                start: self.time,
                end,
                middle,
                first,
                stage,
                last: scratch
                    .solution
                    .write(last.len(), |x| x.copy_from_slice(&last)),
                method: step_method,
            };
            self.circuit.recycle_solution(last);
            drop(sampling);
            let events_timer = Integrate::Events.enter();
            let mut guards = self.guards.clone();
            let mut events = report.batch();
            let mut cut = f64::INFINITY;
            let merged_corner = cap != original_cap && end == cap;
            let smooth_end = !merged_corner
                && end != cell_end
                && self.circuit.next_break(self.time) != Some(end);
            let mut assignments = vec![];
            let mut at_start = false;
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
                            if edge.time > self.time && end - edge.time <= landing_tol {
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
            let slack = if self.event_shooting {
                self.endpoint_roundoff(end, h).min(0.01 * h)
            } else {
                (64. * f64::EPSILON * end).min(0.01 * h)
            };
            let mut near_switch = false;
            for (i, sw) in self.circuit.switches.iter().enumerate() {
                if let Some((p, n)) = sw.discrete_control() {
                    let level = sw.threshold + if sw.on { -sw.hysteresis } else { sw.hysteresis };
                    let g = |u| s.node_at(p, u) - s.node_at(n, u) - level;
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
                    let snap = self.event_shooting
                        && smooth_end
                        && slope != 0.
                        && (slope > 0.) != sw.on
                        && g(1.).abs() * h <= slope.abs() * slack;
                    for u in poly.roots().into_iter().chain(snap.then_some(1.)) {
                        let slope = 2. * poly.a * u + poly.b;
                        if slope != 0. && (slope > 0.) != sw.on {
                            // At a corner the incoming slope cannot distinguish
                            // a crossing from a touch. Let the outgoing segment
                            // decide at u=0, just as for an initial threshold.
                            if !smooth_end && g(1.) == 0. && (2. * poly.a + poly.b) * slope > 0. {
                                continue;
                            }
                            let mut t = s.time_at(u);
                            if snap && end - t <= slack {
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
                self.commit_left(at_start.then_some(&s), &switch_landing, &mut initial_events)?;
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
                end = end.min(self.circuit.next_break(self.time).unwrap_or(end));
                scratch.recycle_stage(&self.circuit, &self.config, s.stage);
                continue 'retry;
            }
            if cut.is_finite() && end - cut > landing_tol {
                let low = bracket.map_or(self.time, |p| p.0);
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
            let q = scratch.charge.write(endpoint.charge.len(), |q| {
                q.copy_from_slice(&endpoint.charge);
            });
            let qdot = scratch.rate.write(endpoint.flow.len(), |rate| {
                for (d, f) in rate.iter_mut().zip(&endpoint.flow) {
                    *d = -*f;
                }
            });
            let mut sample = Accepted {
                initial_dc: false,
                startup_dc: None,
                bound_step: endpoint.bound_step,
                native: endpoint.native.take(),
                tral,
                truncation: charge_control.then(|| {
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
                    .schedule_events(&mut assignments, |e| e.next_tick(self.time) == Some(end));
            }
            let mut post = None;
            let line_jump = self.circuit.line_jump_arrives(end);
            let ramp_end = self
                .circuit
                .norton_drives
                .iter()
                .any(|r| r.end == end && r.start < end);
            // A TABLE corner changes the current of an ideal voltage
            // constraint at fixed charge. Retain all coincident knees.
            let slope_change =
                (ramp_end || charge_corner.is_some()) && self.circuit.needs_slope_projection();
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
                let mut circuit = sample.circuit.clone();
                for &i in &switch_landing {
                    let sw = circuit.runtime_switch_mut(i);
                    sw.on = !sw.on;
                    if self.event_shooting {
                        // Hold the new word through jump projection if the
                        // rounded control lies just behind the surface.
                        let (p, n) = sw.discrete_control().unwrap();
                        let v = s.node_at(p, 1.) - s.node_at(n, 1.);
                        sw.hysteresis = sw.hysteresis.max((v - sw.threshold).abs().next_up());
                    }
                }
                let changed = apply_assignments(
                    &mut circuit,
                    &assignments,
                    &s.last,
                    end,
                    self.config.min_step,
                    false,
                )?;
                let event = circuit.update_switches(&s.last)
                    || !switch_landing.is_empty()
                    || changed
                    || source_jump
                    || line_jump;
                if event || slope_change {
                    slope_only = !event;
                    let held = self.controller.noise_cell.as_ref();
                    let early_tap = end < cell_end
                        && held.is_some_and(|cell| cell.end_at(end) == end)
                        && self.circuit.tap_corner(end);
                    let kind = if slope_only || early_tap {
                        JumpKind::HoldCurrent(held, &knees)
                    } else {
                        JumpKind::Event(held, &knees)
                    };
                    post = Some(settle_events(
                        &mut circuit,
                        &mut guards,
                        end,
                        &seed,
                        true,
                        &self.config,
                        kind,
                        &mut events,
                    )?);
                    if self.event_shooting && !switch_landing.is_empty() {
                        let accepted = &mut post.as_mut().unwrap().0;
                        for &i in &switch_landing {
                            accepted.circuit.runtime_switch_mut(i).hysteresis =
                                self.circuit.switches[i].hysteresis;
                        }
                    }
                }
            }
            drop(events_timer);
            let _commit = Integrate::Commit.enter();
            // Every retry, cut and event projection is now resolved. Use the
            // right limit for a jump and publish the post-accept snapshot.
            let endpoint = post.as_mut().map_or(&mut sample, |(accepted, _)| accepted);
            endpoint.circuit.native_accept(end, &mut endpoint.native)?;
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
                damping = if mx { 1 } else { 3 };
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
                || charge_control
                || self.bdf_predictor()
                || (self.config.adaptive && self.circuit.tap_histories().next().is_some());
            let corner = keep_previous
                && (native_corner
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
            // Publish only the accepted trial's projection. A rejected
            // attempt must not invalidate an independent tape or replay.
            if floating_group {
                // An endpoint event may already have recovered at s.end.
                self.circuit.record_floating_jump(s.start);
                self.accepted.circuit.floating_jump = self.circuit.floating_jump;
            }
            self.observe_trajectory();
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
                    (0.9 / err.max(1e-12).sqrt()).min(2.)
                } else if self.stats.accepted == 1 {
                    1.
                } else if reduced && self.circuit.traits().nonlinear() {
                    self.charge_pi_growth(err)
                } else if switching_control || (reduced && s.method != Method::BackwardEuler) {
                    // DD3 produces an O(h²) rate defect. With a stored
                    // charge tolerance divided by h, the normalized error
                    // grows cubically. Use the same 10% step margin as
                    // the embedded controller for rising edge curvature.
                    (0.9 / err.max(1e-12).cbrt()).min(2.)
                } else {
                    err.max(1e-12).sqrt().recip().min(2.)
                };
                let growth = if mx && s.method == Method::SpiceTrap {
                    let cap = if trap_ringing == Ringing::Damp && !corner && !jumped {
                        // This accepted h is the next Gear stencil's previous h.
                        mx_gear_ratio(ring_err, 1., self.config.trtol, self.mx_spice_gear())
                    } else {
                        (0.8 / err.max(1e-12)).cbrt()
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
                let growth = (0.9 * e.powf(-0.23) * self.controller.previous_error.powf(0.08))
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
                    let recovery = h * (0.9 * err.max(1e-12).powf(-1. / 3.)).min(16.);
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
            } else if lte_rejected && self.adaptive_analog() {
                let recovery = 1.25;
                self.controller.next_h = self.controller.next_h.min((recovery * h).max(floor));
            }
            if waive_lte {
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
        Err(error("transient landing iteration limit"))
    }
    /// Deliver FINAL_STEP at the accepted end of an analysis. Calls to
    /// step and advance may stop at intermediate communication points.
    pub fn finish_transient(&mut self) -> Result<()> {
        let mut actions = vec![];
        self.circuit
            .schedule_events(&mut actions, |e| matches!(e, crate::vams::Trigger::Final));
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
mod tests {
    use super::*;

    #[test]
    fn uic_escape_requires_convergence_and_a_strict_4096_fold_cut() {
        let mut start = UicStart {
            h_first: 4096.,
            largest: 0.,
            escaped: false,
        };
        assert_eq!(start.escape(0.5), None);
        start.largest = 2048.;
        assert_eq!(start.escape(1.), None);
        assert_eq!(start.escape(1_f64.next_down()), Some(2048.));
        assert_eq!(start.escape(0.5), None);
    }

    #[test]
    fn uic_escape_preserves_held_noise_and_cell_boundary() -> Result<()> {
        let h = 2_f64.powi(-30);
        let config = Config {
            white_noise_seed: Some(173),
            noise_fmax: Some(0.25 / h),
            initial_step: h,
            max_step: h,
            adaptive: false,
            uic: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(
            crate::parse_netlist("R1 a 0 1k\nC1 a 0 1p")?,
            config,
            vec![],
            false,
        )?;
        sim.step(h)?;
        let draw = sim.controller.noise_cell.as_ref().unwrap().current.clone();
        for boundary in [false, true] {
            if boundary {
                sim.step(2. * h)?;
            }
            sim.controller.finish_uic_escape(h);
            assert!(Arc::ptr_eq(
                &sim.controller.noise_cell.as_ref().unwrap().current,
                &draw
            ));
            assert_eq!(sim.controller.freeze_next_cell, boundary);
        }
        Ok(())
    }

    #[test]
    fn mx_deadband_recovery_and_accelerating_storage() {
        let mut ladder = MxLadder::default();
        for err in [0.55, 0.75, 1.] {
            assert!(ladder.hold(err, false, None));
        }
        for err in [0.18, 0.35, 0.55_f64.next_down()] {
            assert!(!ladder.hold(err, false, None));
        }
        assert!(!ladder.hold(1_f64.next_up(), false, None));
        assert!(ladder.hold(0.01, true, None));
        assert!(!ladder.hold(0.01, false, None));
        assert!(!ladder.hold(0.01, false, Some((1, 0.01))));
        assert!(!ladder.hold(0.04, false, Some((2, 0.04))));
        assert!(ladder.hold(0.12, false, Some((2, 0.12))));
    }

    #[test]
    fn mx_boundary_curvature_uses_nonuniform_accepted_samples() -> Result<()> {
        use crate::api::{AmsDriverHandle, AmsSignalId};
        let c = crate::parse_netlist("R1 a 0 1\nC1 a 0 1")?;
        let guard = SsE2l::new(
            c.node("a").unwrap(),
            crate::Threshold::Absolute { low: 1., high: 1. },
            0,
            0,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
        );
        let mut sim = Simulator::new(c, Config::default(), vec![guard], true)?;
        for (time, v) in [(0., 0.), (1., 1.)] {
            sim.controller.charge_history.push(ChargeSample {
                time,
                x: Arc::from([v]),
                q: Arc::from([v]),
            });
        }
        // For t² the second divided difference is one on either grid.
        let mut s = DenseStep {
            start: 3.,
            end: 4.,
            middle: 0.5,
            first: Arc::from([9.]),
            last: Arc::from([16.]),
            stage: vec![12.25],
            method: Method::SpiceTrap,
        };
        assert!(!sim.boundary_curvature_spike(&s));
        s.last = Arc::from([25.]); // exactly four times
        assert!(!sim.boundary_curvature_spike(&s));
        s.last = Arc::from([26.]);
        assert!(sim.boundary_curvature_spike(&s));
        sim.controller.cut_history(false);
        assert!(!sim.boundary_curvature_spike(&s));
        Ok(())
    }

    #[test]
    fn cached_dd3_preserves_first_peak_and_rejection_order_across_chunks() -> Result<()> {
        let n = 2 * CHUNK_ROWS + 7;
        for workers in [1, 6, 12, 20] {
            let mut scratch = LteScratch::default();
            for rejected in [true, false] {
                let scores = |range: Range<usize>| {
                    range.map(move |i| {
                        let score = if i % CHUNK_ROWS == 3 {
                            if rejected {
                                5. + (i / CHUNK_ROWS) as f64
                            } else {
                                0.875
                            }
                        } else {
                            0.125
                        };
                        ((LteKind::Charge, n - i, score), [i as f64, -(i as f64)])
                    })
                };
                let (peak, failure) = measure_stencil::<true, _>(
                    &mut scratch,
                    n,
                    workers,
                    scores,
                    std::iter::empty(),
                    1.,
                    true,
                )?;
                assert_eq!(failure.is_some(), rejected);
                if rejected {
                    assert_eq!(peak, 5.);
                } else {
                    assert_eq!(scratch.history_peak, Some((n - 3, 0.875)));
                    for (i, diff) in scratch.trial_dd3.iter().enumerate() {
                        assert_eq!(
                            diff.map(f64::to_bits),
                            [i as f64, -(i as f64)].map(f64::to_bits)
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn accepted_dd3_matches_cold_rows_caps_and_retries() -> Result<()> {
        let circuit = crate::parse_netlist(
            "V1 in 0 SIN(0 1 1meg)\nR1 in p 1k\nC1 p 0 10p\nC2 p q 1p\nR2 q 0 1k\nC3 q 0 10p\nR3 q r 1k\nC4 r 0 5p",
        )?;
        let plan = circuit.history_lte();
        assert!(!plan.rows.is_empty() && !plan.caps.is_empty());
        let count = plan.rows.len() + plan.caps.len();
        for method in [Method::SpiceTrap, Method::Gear2] {
            let config = Config {
                method,
                rtol: 1e-5,
                initial_step: 1e-9,
                max_step: 2.5e-7,
                ..Default::default()
            };
            let mut warm = Simulator::new(circuit.worker_clone()?, config.clone(), vec![], true)?;
            let mut cold = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            let mut hits = 0;
            for _ in 0..80 {
                if warm.controller.charge_history.dd3_valid {
                    assert_eq!(warm.scratch.accepted_dd3.len(), count);
                    hits += 1;
                }
                cold.scratch.accepted_dd3.clear();
                for sim in [&mut warm, &mut cold] {
                    sim.step(5e-6)?;
                }
                assert_eq!(warm.stats.last_lte.to_bits(), cold.stats.last_lte.to_bits());
                assert_eq!(warm.trajectory_hash, cold.trajectory_hash);
                assert_eq!(warm.stats.rejected, cold.stats.rejected);
                for (a, b) in warm
                    .scratch
                    .accepted_dd3
                    .iter()
                    .zip(&cold.scratch.accepted_dd3)
                {
                    assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
                }
            }
            assert!(hits > 60 && warm.stats.rejected > 0);
            let mark = warm.snapshot()?;
            warm.step(5e-6)?;
            warm.restore(&mark)?;
            assert!(warm.scratch.accepted_dd3.is_empty());
            warm.step(5e-6)?;
            assert!(warm.controller.charge_history.dd3_valid);
            warm.controller.charge_history[0].q = cold.controller.charge_history[0].q.clone();
            assert!(!warm.controller.charge_history.dd3_valid);
        }
        Ok(())
    }

    #[test]
    fn mx_proactive_damping_is_opt_in() {
        for v in ["0", "1"] {
            assert!(zams_api::ZamsEnv::parse([("ZAMS_MX_PROACTIVE_DAMP", v)]).is_err());
        }
    }

    fn ladder_ramp(preset: Option<crate::ReducedPreset>, osdi_workers: usize) -> Result<Simulator> {
        let mut c = crate::parse_netlist(
            "I1 0 p PWL(0 0 1u 1m 2u -1m 3u 1m 4u -1m 5u 0)\nR1 p 0 1k\nC1 p 0 10p",
        )?;
        c.set_reduced_preset(preset);
        Simulator::new(
            c,
            Config {
                method: Method::SpiceTrap,
                reduced_newton: preset.is_some(),
                reduced_step_control: preset.is_some(),
                step_ladder: true,
                errpreset: ErrPreset::Liberal,
                rtol: 1e-5,
                initial_step: 1e-9,
                max_step: 2.5e-7,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )
    }

    #[test]
    fn mx_ramp_rejects_less_and_preserves_legacy_trajectories() -> Result<()> {
        let mx = Some(crate::ReducedPreset::Mx {
            reference_max_step: 2.5e-7,
        });
        // Accepted time and state hashes before hysteresis.
        for (preset, baseline) in [
            (mx, 0xb37f4ee42e9e21fb),
            (Some(crate::ReducedPreset::Ax), 0xb37f4ee42e9e21fb),
            (None, 0xf5fdf3f7466e014c),
        ] {
            let mut sim = ladder_ramp(preset, 1)?;
            let mut repeats = 0;
            let mut prev_k = 0;
            let mut corners = 0;
            while sim.time < 5e-6 {
                let s = sim.step(5e-6)?.0;
                let h = s.end - s.start;
                let k = (2. / h).to_bits();
                repeats += u64::from(k == prev_k);
                prev_k = k;
                if sim.circuit.is_corner(s.end) {
                    corners += 1;
                }
            }
            assert!(corners >= 4);
            assert_eq!(sim.trajectory_hash, baseline);
            if matches!(preset, Some(crate::ReducedPreset::Mx { .. })) {
                assert_eq!((sim.stats.rejected, repeats), (12, 24));
            }
        }
        Ok(())
    }

    #[test]
    fn mx_ringing_retry_holds_the_gear_interval() -> Result<()> {
        let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 3.,
        }));
        let config = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            errpreset: ErrPreset::Liberal,
            rtol: 2.5e-4,
            initial_step: 1.5,
            min_step: 1.5,
            max_step: 1.5,
            trtol: Some(1e6),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], false)?;
        sim.advance(3.)?;
        // The Trap interval now crosses zero. Permit a longer next step
        // to distinguish the post-rejection hold from max_step clipping.
        sim.config.min_step = 1e-12;
        sim.config.max_step = 6.;
        sim.controller.next_h = 3.;
        let retry = sim.step(6.)?.0;
        assert_eq!(retry.method, Method::Gear2);
        assert_eq!(sim.stats.rejection_reasons.ringing, 1);
        assert_eq!(sim.controller.damping(), 1);
        Ok(())
    }

    #[test]
    fn mx_retry_snapshot_and_workers_replay_each_accepted_bit() -> Result<()> {
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            while sim.time < 5e-6 {
                let step = sim.step(5e-6)?.0;
                bits.extend([
                    step.end.to_bits(),
                    sim.stats.last_lte.to_bits(),
                    sim.controller.next_h.to_bits(),
                    sim.trajectory_hash,
                    sim.stats.rejected,
                ]);
                bits.extend(
                    step.stage
                        .iter()
                        .chain(step.last.iter())
                        .map(|v| v.to_bits()),
                );
            }
            Ok(bits)
        };
        let mut reference = None;
        for workers in [1, 6, 12, 20] {
            let mut sim = ladder_ramp(
                Some(crate::ReducedPreset::Mx {
                    reference_max_step: 2.5e-7,
                }),
                workers,
            )?;
            while sim.stats.rejected == 0 || !sim.controller.charge_history.dd3_valid {
                sim.step(5e-6)?;
            }
            let mark = sim.snapshot()?;
            let mut bytes = Vec::new();
            sim.save_analog(&mut bytes)?;
            let expected = trace(&mut sim)?;
            sim.restore(&mark)?;
            assert_eq!(trace(&mut sim)?, expected);
            sim.restore(&mark)?;
            sim.restart_analog(&bytes[..])?;
            assert!(sim.scratch.accepted_dd3.is_empty());
            assert_eq!(trace(&mut sim)?, expected);
            assert_eq!(reference.get_or_insert_with(|| expected.clone()), &expected);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_preserves_full_newton_at_zero_ulp() -> Result<()> {
        assert!(!Config::default().reduced_newton);
        let circuit = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
        // Accepted (time, voltage) bits from full Newton before adding the switch.
        let expected = [
            (0x3d719799812dea11, 0x3ea0c5305e17afb0),
            (0x3d9279761efa803f, 0x3ee279360c67ecbb),
            (0x3d9fb4e0e937823e, 0x3efb2e51af5f1eed),
            (0x3da8acf8aad74dee, 0x3f1070eaea65bc00),
        ];
        for reduced_newton in [false, true] {
            let config = Config {
                reduced_newton,
                ..Config::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            for sample in expected {
                sim.step(1e-9)?;
                assert_eq!((sim.time.to_bits(), sim.x[0].to_bits()), sample);
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_quadratic_predictor_limits_rows_independently() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        let moving = b.node("moving");
        b.resistor(rail, moving, 100.);
        let branch = b.voltage(rail, GROUND, Source::Dc(1.));
        let mut sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        let mut pred = Vec::new();
        let mut base = vec![0.; sim.x.len()];
        base[rail.0] = 1.;
        base[branch.0] = -0.;
        let mut recent = base.clone();
        recent[moving.0] = -0.03125;
        recent[branch.0] = 0.001;
        let mut old = recent.clone();
        old[moving.0] = -0.046875;
        old[branch.0] = 0.002;

        // Each row can veto the entire seed in either Newton mode.
        for reduced_newton in [false, true] {
            sim.config.reduced_newton = reduced_newton;
            let mut predict = |recent: &[f64], old: &[f64]| {
                sim.quadratic_predictor([&base, recent, old], 1., 1., 1., &mut pred)
            };
            let mut stale = old.clone();
            stale[rail.0] = 0.96875;
            assert!(!predict(&recent, &stale));
            stale[rail.0] = old[rail.0];
            stale[branch.0] = 0.01;
            assert!(!predict(&recent, &stale));

            for sign in [-1., 1.] {
                let mut recent = recent.clone();
                let mut old = old.clone();
                recent[rail.0] = 1. - sign * 0.125;
                old[rail.0] = 1. - sign * 0.25;
                assert!(!predict(&recent, &old));
            }
            assert!(predict(&recent, &old));
            assert_eq!(pred[rail.0], 1.);
            assert_eq!(pred[moving.0], 0.046875);
            assert_eq!(pred[branch.0], -0.001);
        }
        Ok(())
    }

    fn reduced_chain(mos: bool) -> Result<Circuit> {
        use crate::{CircuitBuilder, DiodeCapacitance, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let input = b.node("input");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
        let mut last = input;
        for i in 0..9 {
            let node = b.node(&format!("rc{i}"));
            b.resistor(last, node, 120.);
            b.capacitor(node, GROUND, 20e-15);
            last = node;
        }
        if mos {
            b.mos1(Mos1::new(MosType::Nmos, last, last, GROUND, GROUND));
        } else {
            b.diode_with_capacitance(
                last,
                GROUND,
                1e-14,
                0.026,
                DiodeCapacitance::new(1e-14, 1., 0.3, 0.5, 2e-12)?,
            );
        }
        b.build()
    }

    fn reduced_trace(
        c: &Circuit,
        enabled: bool,
        workers: usize,
    ) -> Result<(Vec<f64>, u64, crate::NewtonTiming)> {
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::TrBdf2,
                initial_step: 1e-12,
                max_step: 1e-11,
                // Keep adaptive LTE and retries enabled while comparing the
                // same mesh across the two different factorization orders.
                step_ladder: true,
                osdi_workers: workers,
                reduced_newton: enabled,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut samples = Vec::new();
        for i in 1..=12 {
            sim.advance(i as f64 * 1e-10)?;
            samples.extend_from_slice(&sim.x);
        }
        Ok((samples, sim.trajectory_hash, sim.circuit.newton_timing()))
    }

    #[test]
    fn reduced_newton_nonlinear_rc_endpoints_and_worker_bits() -> Result<()> {
        for mos in [false, true] {
            let c = reduced_chain(mos)?;
            let (full, _, timing) =
                reduced_trace(&c, false, 1).unwrap_or_else(|e| panic!("full mos={mos}: {e}"));
            assert_eq!(timing.condensed_rows, 0);
            let (one, hash, timing) =
                reduced_trace(&c, true, 1).unwrap_or_else(|e| panic!("reduced mos={mos}: {e}"));
            assert_eq!(timing.condensed_rows, 8);
            assert_eq!(timing.condense_fallbacks, 0);
            assert!(*one.last().unwrap() > 0.3);
            for (i, (a, b)) in full.iter().zip(&one).enumerate() {
                assert!((a - b).abs() < 1e-9, "mos={mos} sample {i}: {a} vs {b}");
            }
            for workers in [4, 20] {
                let (other, digest, _) = reduced_trace(&c, true, workers)?;
                assert_eq!(hash, digest);
                assert!(one
                    .iter()
                    .zip(other)
                    .all(|(a, b)| a.to_bits() == b.to_bits()));
            }
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_parallel_rc_columns_and_mos_stamps() -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let gate = b.node("gate");
        b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.), (1e-10, 1.)]));
        // Cross the parallel device and passive column dispatch thresholds.
        for i in 0..385 {
            let mid = b.node(&format!("mid{i}"));
            let drain = b.node(&format!("d{i}"));
            b.resistor(gate, mid, 100. + i as f64);
            b.resistor(mid, drain, 500.);
            b.capacitor(mid, GROUND, 1e-13);
            b.mos1(Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND));
        }
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    reduced_newton: true,
                    osdi_workers: workers,
                    adaptive: false,
                    initial_step: 5e-11,
                    max_step: 5e-11,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            sim.advance(1e-10)?;
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.condensed_rows, 385);
            assert_eq!(timing.condense_fallbacks, 0);
            Ok((sim.trajectory_hash, sim.x))
        };
        let (hash, one) = run(1)?;
        let (other, four) = run(4)?;
        assert_eq!(hash, other);
        assert!(one
            .iter()
            .zip(four.iter())
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        Ok(())
    }

    #[test]
    fn reduced_newton_driven_mos_midpoints_and_endpoints() -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let [input, mid, out] = ["input", "mid", "out"].map(|name| b.node(name));
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
        b.resistor(input, mid, 500.);
        b.resistor(mid, out, 500.);
        b.capacitor(mid, GROUND, 1e-13);
        b.mos1(Mos1::new(MosType::Nmos, out, input, GROUND, GROUND));
        let c = b.build()?;
        let make = |reduced_newton| {
            Simulator::new(
                c.worker_clone()?,
                Config {
                    reduced_newton,
                    adaptive: false,
                    method: Method::TrBdf2,
                    initial_step: 1e-11,
                    max_step: 1e-11,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let mut full = make(false)?;
        let mut reduced = make(true)?;
        while full.time < 1e-9 {
            let a = full.step(1e-9)?.0;
            let b = reduced.step(1e-9)?.0;
            assert_eq!(a.end, b.end);
            assert_eq!(a.middle, b.middle);
            for (u, v) in a
                .stage
                .iter()
                .chain(a.last.iter())
                .zip(b.stage.iter().chain(b.last.iter()))
            {
                assert!((u - v).abs() < 1e-9, "t={} {u} vs {v}", a.end);
            }
        }
        let timing = reduced.circuit.newton_timing();
        assert_eq!(timing.condensed_rows, 1);
        assert_eq!(timing.condense_fallbacks, 0);
        Ok(())
    }

    #[test]
    fn reduced_newton_rejects_behavioral_resistor_and_nonlinear_storage() -> Result<()> {
        use crate::{
            CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, NonlinearCapacitor,
            Source, GROUND,
        };
        struct BehavioralR([Node; 2]);
        impl DeviceEval for BehavioralR {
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
                let v = p.x[0] - p.x[1];
                let i = v * (1. + v * v) * 1e-3;
                let g = (1. + 3. * v * v) * 1e-3;
                s.f.copy_from_slice(&[i, -i]);
                s.jf.copy_from_slice(&[g, -g, -g, g]);
                EvalFlags::default()
            }
        }
        for storage in [false, true] {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let mid = b.node("mid");
            let z = b.node("z");
            b.current(GROUND, a, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
            b.resistor(a, mid, 100.);
            b.resistor(mid, z, 100.);
            b.resistor(z, GROUND, 100.);
            b.capacitor(z, GROUND, 1e-12);
            if storage {
                b.nonlinear_capacitor(NonlinearCapacitor::new(mid, GROUND, 1e-13, 1e-13));
            } else {
                b.device(Box::new(BehavioralR([mid, GROUND])));
            }
            let c = b.build()?;
            let (full, hash, _) = reduced_trace(&c, false, 1)?;
            let (fallback, other, timing) = reduced_trace(&c, true, 1)?;
            assert_eq!(timing.condensed_rows, 0);
            assert_eq!(hash, other);
            assert!(full
                .iter()
                .zip(fallback)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_mixed_osdi_mesh_transient_and_worker_bits() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        // The test fixture collapses the internal drain when rd is zero.
        unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
        b.set_osdi_bypass(false);
        let [gate, supply, drain] = ["gate", "supply", "drain"].map(|name| b.node(name));
        b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.5), (1., 0.95)]));
        b.voltage(supply, GROUND, Source::Dc(1.));
        for i in 0..3 {
            let u = b.node(&format!("u{i}"));
            let v = b.node(&format!("v{i}"));
            b.resistor(supply, u, 15.);
            b.resistor(u, v, 25.);
            b.resistor(v, drain, 35.);
            b.capacitor(u, v, 0.001);
            b.capacitor(v, GROUND, 0.002);
        }
        for rd in [0., 12., 0., 20., 0., 8., 0., 24.] {
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[("rd".into(), rd)],
                &[drain, gate, GROUND, GROUND],
                27.,
            )?;
        }
        check_private_mesh(&b.build()?, 10)
    }

    #[test]
    fn reduced_newton_class_b_latent_iterations_zero_ulp_workers() -> Result<()> {
        use crate::{CircuitBuilder, Source, TralConfig, GROUND};
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        b.set_osdi_bypass(false);
        let [a, mid] = ["a", "mid"].map(|name| b.node(name));
        b.current(GROUND, a, Source::Dc(1e-7));
        b.resistor(a, mid, 1024.);
        b.capacitor(mid, GROUND, 1e-9);
        for _ in 0..4 {
            b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
        }
        let circuit = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.reduced_newton = true;
            c.set_osdi_workers(workers);
            c.configure_tral(Some(TralConfig {
                certify: true,
                ..Default::default()
            }));
            let zero = c.initial();
            c.begin_tral(None, 0., false);
            c.charges_at(0., &zero)?;
            let image = c.finish_tral().unwrap();
            c.begin_tral(Some(&image), 1., false);
            let mut trace = Vec::new();
            for _ in 0..2 {
                let before = c.tral_stats();
                let calls = c.newton_timing().osdi_newton_evals;
                let (x, _) = c.stage(1., &zero, 1e6, &zero, &Backend::Sparse)?;
                let iterations = c.newton_timing().osdi_newton_evals - calls;
                assert!(iterations > 1);
                let stats = c.tral_stats();
                // Only the unlimited endpoint is native. Each limited
                // iteration must account for four private affine stamps.
                assert_eq!(stats.latent_hits - before.latent_hits, 4 * iterations);
                assert_eq!(stats.certify_evals - before.certify_evals, 4);
                trace.extend(x.iter().map(|v| v.to_bits()));
            }
            let timing = c.newton_timing();
            assert_eq!(timing.condensed_rows, 9);
            assert_eq!(timing.condense_fallbacks, 0);
            let calls = c.tral_arena_stats();
            c.reset_replay_caches();
            assert_eq!(calls, c.tral_arena_stats());
            assert_eq!(
                timing.osdi_newton_evals,
                c.newton_timing().osdi_newton_evals
            );
            Ok((trace, calls))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn reduced_newton_class_b_private_pair_rc_mesh_transient() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        b.set_osdi_bypass(false);
        let [input, a, b_mid, out] = ["in", "a", "b", "out"].map(|name| b.node(name));
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 0.), (0.5, 1.), (1., 0.2)]),
        );
        for (p, q, r) in [
            (input, a, 20.),
            (input, b_mid, 30.),
            (a, b_mid, 50.),
            (a, out, 25.),
            (b_mid, out, 40.),
        ] {
            b.resistor(p, q, r);
        }
        b.capacitor(a, GROUND, 0.002);
        b.capacitor(b_mid, GROUND, 0.001);
        // Each contact pair adds two private voltages to every stage.
        for _ in 0..4 {
            b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
        }
        check_private_mesh(&b.build()?, 2 + 4 * 2)
    }

    fn check_private_mesh(c: &Circuit, condensed: usize) -> Result<()> {
        let run = |enabled: Option<bool>, osdi_workers| -> Result<_> {
            let mut config = Config {
                initial_step: 1. / 64.,
                max_step: 1. / 64.,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            };
            if let Some(enabled) = enabled {
                config.reduced_newton = enabled;
                config.tral = None;
            }
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < 1. {
                let (step, _) = sim.step(1.)?;
                trace.extend_from_slice(&step.stage);
                trace.extend_from_slice(&step.last);
            }
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.condense_fallbacks, 0);
            assert_eq!(
                timing.condensed_rows,
                if enabled == Some(true) { condensed } else { 0 }
            );
            assert_eq!(timing.condense_reduce_time, std::time::Duration::ZERO);
            // With TRAL off, Class B must make just the same callbacks
            // as Class A. Private recovery must not replay a device.
            let work = sim.tral_arena_stats();
            assert!(work.iter().all(|arena| arena.latent_hits == 0));
            if enabled == Some(true) {
                assert!(work.iter().all(|arena| arena.active_evals
                    == timing.osdi_newton_evals + timing.osdi_residual_evals));
            }
            Ok((trace, sim.trajectory_hash))
        };
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let (baseline, digest) = run(None, 1)?;
        let (full, full_digest) = run(Some(false), 1)?;
        assert_eq!(digest, full_digest);
        assert_eq!(bits(&baseline), bits(&full));
        let (full_four, full_four_digest) = run(Some(false), 4)?;
        assert_eq!(full_digest, full_four_digest);
        assert_eq!(bits(&full), bits(&full_four));
        let (one, one_digest) = run(Some(true), 1)?;
        let (four, four_digest) = run(Some(true), 4)?;
        assert_eq!(one_digest, four_digest);
        assert_eq!(bits(&one), bits(&four));
        assert_eq!(full.len(), one.len());
        for (i, (&a, &b)) in full.iter().zip(&one).enumerate() {
            assert!((a - b).abs() < 1e-9, "sample {i}: {a} vs {b}");
        }
        Ok(())
    }

    fn tral_clock_and_quiet_load(clock_drive: crate::Source, stop: f64) -> Result<Circuit> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let clock = b.node("clock");
        let quiet = b.node("quiet");
        b.voltage(clock, GROUND, clock_drive);
        b.voltage(quiet, GROUND, Source::Pwl(vec![(0., 0.), (stop, 0.0001)]));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[quiet, GROUND], 27.)?;
        b.build()
    }

    fn fixed_tral_config(h: f64) -> Config {
        Config {
            method: Method::Gear2,
            adaptive: false,
            initial_step: h,
            max_step: h,
            tral: Some(crate::TralConfig::default()),
            ..Default::default()
        }
    }

    #[test]
    fn tral_default_global_motion_matches_exact_stamps_through_stop() -> Result<()> {
        let h = 2_f64.powi(-30);
        let stop = 4. * h;
        let clock = crate::Source::Pwl(vec![(0., 0.), (stop, 1.)]);
        let c = tral_clock_and_quiet_load(clock, stop)?;
        let mut config = fixed_tral_config(h);
        let mut sim = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
        config.tral = None;
        let mut exact = Simulator::new(c, config, vec![], true)?;
        for step in 1..=4 {
            exact.step(stop)?;
            sim.step(stop)?;
            assert_eq!(sim.trajectory_hash, exact.trajectory_hash);
            assert_eq!(sim.accepted.tral.is_some(), step == 1);
            assert!(sim.scratch.tral_components.is_none());
        }
        Ok(())
    }

    #[test]
    fn tral_default_repairs_dormant_charge_once_before_exact_stamps() -> Result<()> {
        let h = 2_f64.powi(-30);
        let stop = 8. * h;
        let clock = crate::Source::Pwl(vec![(0., 0.), (h, 0.), (stop, 1.)]);
        let c = tral_clock_and_quiet_load(clock, stop)?;
        let quiet = c.node("quiet").unwrap();
        let mut sim = Simulator::new(c, fixed_tral_config(h), vec![], true)?;
        sim.step(stop)?;
        sim.step(stop)?;
        assert!(sim.accepted.tral.is_some() && sim.active_tral_rows().is_empty());
        sim.step(stop)?;
        assert_eq!(sim.active_tral_rows(), [quiet]);
        sim.step(stop)?;
        assert!(sim.accepted.tral.is_none());
        Ok(())
    }

    #[test]
    fn reduced_newton_tral_ignores_passive_islands_during_fast_motion() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let h = 2_f64.powi(-30);
        let stop = 8. * h;
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let clock = b.node("clock");
        b.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (stop, 1.)]));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[clock, GROUND], 27.)?;
        let passive = b.node("passive");
        b.resistor(passive, GROUND, 1e3);
        b.capacitor(passive, GROUND, 1e-12);
        let config = Config {
            reduced_newton: true,
            ..fixed_tral_config(h)
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.step(stop)?;
        assert!(sim.accepted.tral.is_some());
        let before = sim.tral_stats();
        for _ in 0..3 {
            sim.step(stop)?;
            assert!(sim.accepted.tral.is_none());
        }
        assert_eq!(sim.tral_stats().wake_events, before.wake_events);
        Ok(())
    }

    #[test]
    fn tral_keeps_quiet_charge_latent_across_a_shared_dc_supply() -> Result<()> {
        use crate::{CircuitBuilder, Source, TralConfig, GROUND};
        let h = 2_f64.powi(-30);
        let stop = 8. * h;
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let rail = b.node("rail");
        b.voltage(rail, GROUND, Source::Dc(0.25));
        let clock = b.node("clock");
        let quiet = b.node("quiet");
        for (pin, dv) in [(clock, 2_f64.powi(-9)), (quiet, 2_f64.powi(-15))] {
            b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.), (stop, 8. * dv)]));
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, rail], 27.)?;
        }
        let config = Config {
            method: Method::Gear2,
            adaptive: false,
            initial_step: h,
            max_step: h,
            reduced_newton: true,
            tral: Some(TralConfig::default()),
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        assert!(sim.circuit.tral_motion_eligible());
        sim.step(stop)?;
        assert!(sim.voltage(clock) > 1e-3);
        let before = sim.tral_arena_stats();
        for _ in 0..2 {
            sim.step(stop)?;
            let active = sim.active_tral_rows();
            assert!(active.contains(&clock) && !active.contains(&quiet));
        }
        let after = sim.tral_arena_stats();
        assert!(after[0].active_evals > before[0].active_evals);
        assert_eq!(after[1].active_evals, before[1].active_evals);
        assert!(after[1].latent_hits > before[1].latent_hits);
        Ok(())
    }

    #[test]
    fn tral_keeps_a_dc_clamped_load_latent_during_clock_edges() -> Result<()> {
        use crate::{CircuitBuilder, Source, TralConfig, GROUND};
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let h = 2_f64.powi(-30);
        let clock = b.node("clock");
        let idle = b.node("idle");
        b.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (8. * h, 1.)]));
        b.voltage(idle, GROUND, Source::Dc(0.25));
        for pin in [clock, idle] {
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let config = Config {
            method: Method::Gear2,
            adaptive: false,
            initial_step: h,
            max_step: h,
            reduced_newton: true,
            tral: Some(TralConfig::default()),
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        for _ in 0..3 {
            sim.step(8. * h)?;
        }
        assert_eq!(sim.active_tral_rows(), [clock]);
        assert!(sim.tral_arena_stats()[1].latent_hits > 0);
        Ok(())
    }

    #[test]
    fn tral_clock_preserves_limiter_wake_and_failed_step_replay() -> Result<()> {
        use crate::{CircuitBuilder, Source, TralConfig, GROUND};
        let h = 2_f64.powi(-30);
        let unit = 2_f64.powi(-18);
        let stop = 8. * h;
        let mut b = CircuitBuilder::with_mock_model("limiter")?;
        b.set_osdi_bypass(false);
        let clock = b.node("clock");
        let pin = b.node("pin");
        b.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (stop, 1.)]));
        b.voltage(
            pin,
            GROUND,
            Source::Pwl(vec![(0., 1008. * unit), (stop, 1040. * unit)]),
        );
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        let config = Config {
            method: Method::Gear2,
            adaptive: false,
            initial_step: h,
            max_step: h,
            reduced_newton: true,
            tral: Some(TralConfig {
                rho_v: 10. * unit,
                ..Default::default()
            }),
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        for _ in 0..3 {
            sim.step(stop)?;
        }
        let mark = sim.snapshot()?;
        let state = |s: &Simulator| s.accepted_osdi_states(0).unwrap()[0].to_bits();
        assert_eq!(state(&sim), (1012. * unit).to_bits());
        let wakes = sim.tral_stats().wake_events;
        // The limiter wakes outside the anchor radius and rejects 1024 units.
        let err = sim.step(stop).unwrap_err();
        assert!(err.to_string().contains("OSDI fatal"), "{err}");
        assert!(sim.tral_stats().wake_events > wakes);
        assert_eq!(sim.time, 3. * h);
        assert_eq!(state(&sim), (1012. * unit).to_bits());
        assert!(Arc::ptr_eq(
            &sim.accepted.tral.as_ref().unwrap().anchors,
            &mark.tral.as_ref().unwrap().anchors,
        ));
        sim.step(3.5 * h)?;
        let hash = sim.trajectory_hash;
        assert_eq!(state(&sim), (1022. * unit).to_bits());
        sim.restore(&mark)?;
        sim.step(3.5 * h)?;
        assert_eq!(sim.trajectory_hash, hash);
        assert_eq!(state(&sim), (1022. * unit).to_bits());
        Ok(())
    }

    #[test]
    fn reduced_tral_off_preserves_native_endpoint_and_local_lte_charge() -> Result<()> {
        use crate::{CircuitBuilder, TralConfig, GROUND};
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let [p, idle, mid] = ["p", "idle", "mid"].map(|name| b.node(name));
        for pin in [p, idle] {
            b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.resistor(mid, GROUND, 1024.);
        let circuit = b.build()?;
        let run = |certify| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.reduced_newton = true;
            c.configure_tral(Some(TralConfig {
                certify,
                ..Default::default()
            }));
            let zero = c.initial();
            c.begin_tral(None, 0., false);
            c.charges_at(0., &zero)?;
            let old = c.finish_tral().unwrap();
            c.begin_tral(Some(&old), 1., false);
            // Small enough to pass KCL, but the native Q at p is nonzero.
            let history = [2f64.powi(-56), 0., 0.];
            let before = c.tral_stats();
            let (x, report) = c
                .factored_stage(
                    1.,
                    &zero,
                    2f64.powi(20),
                    &history,
                    &Backend::Sparse,
                    &mut None,
                )
                .map_err(|e| e.cause)?;
            let endpoint = c.sample_endpoint(1., &x, report, true)?;
            let next = c.finish_tral().unwrap();
            let stats = c.tral_stats();
            assert_eq!(stats.certify_evals, if certify { 2 } else { 0 });
            assert_eq!(
                stats.active_evals,
                c.tral_arena_stats()
                    .iter()
                    .map(|a| a.active_evals)
                    .sum::<u64>()
            );
            assert_eq!(
                stats.active_evals - before.active_evals,
                if certify { 2 } else { 1 }
            );
            assert_eq!(stats.wake_events, 0);
            assert!(Arc::ptr_eq(&old.anchors, &next.anchors));
            assert_eq!(c.newton_timing().condense_fallbacks, 0);
            let local = endpoint.native_truncation.unwrap();
            assert_ne!(local[x.len()], 0.);
            assert_eq!(endpoint.charge[p.0].to_bits(), local[x.len()].to_bits());
            Ok(x.iter()
                .chain(&endpoint.flow)
                .chain(&endpoint.charge)
                .chain(local.iter())
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        assert_eq!(run(false)?, run(true)?);
        Ok(())
    }

    #[test]
    fn tral_wakes_only_rows_outside_stage_tolerances() -> Result<()> {
        use crate::{CircuitBuilder, TralConfig, GROUND};
        // The small drive fails only the voltage correction. The large
        // drive fails KCL, including on an affine reduced endpoint sample.
        for (reduced, drive, backend) in [
            (false, 5e-7, Backend::Sparse),
            (false, 5e-7, Backend::Auto),
            (false, 1e-3, Backend::Sparse),
            (true, 1e-3, Backend::Sparse),
        ] {
            let mut b = CircuitBuilder::with_mock_model("quadratic")?;
            b.set_osdi_bypass(false);
            for name in ["first", "quiet", "last"] {
                let p = b.node(name);
                b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
            }
            // Without the passive row the partition is ineligible, so the
            // full Newton checks run under the same reduced-Newton policy.
            if reduced {
                let mid = b.node("mid");
                b.resistor(mid, GROUND, 1024.);
                b.capacitor(mid, GROUND, 1e-9);
            }
            let circuit = b.build()?;
            let run = |workers| -> Result<_> {
                let mut c = circuit.worker_clone()?;
                c.configure_tral(Some(TralConfig {
                    certify: !reduced,
                    rho_v: 0.1,
                    ..Default::default()
                }));
                c.set_osdi_workers(workers);
                c.reduced_newton = true;
                let zero = c.initial();
                c.begin_tral(None, 0., false);
                c.charges_at(0., &zero)?;
                let old = c.finish_tral().unwrap();
                c.begin_tral(Some(&old), 1., false);
                // Even the quiet device has a nonzero affine error.
                let history = [drive, 1e-9, drive, 0.].map(|x| x * 2f64.powi(-26));
                let (x, _) = c.stage(1., &zero, 2f64.powi(20), &history[..zero.len()], &backend)?;
                let next = c.finish_tral().unwrap();
                let stats = c.tral_stats();
                assert_eq!((stats.defect_wakes, stats.wake_events), (1, 2));
                for i in 0..3 {
                    assert_eq!(
                        Arc::ptr_eq(
                            old.anchors[i].as_ref().unwrap(),
                            next.anchors[i].as_ref().unwrap()
                        ),
                        i == 1
                    );
                }
                assert_eq!(c.newton_timing().condense_fallbacks, 0);
                Ok((x.into_iter().map(f64::to_bits).collect::<Vec<_>>(), stats))
            };
            assert_eq!(run(1)?, run(4)?);
        }
        Ok(())
    }

    #[test]
    fn reduced_newton_gear_retry_wakes_all_failed_local_slots_only() -> Result<()> {
        use crate::{CircuitBuilder, TralConfig, GROUND};
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let mut nodes = Vec::new();
        for i in 0..7 {
            let p = b.node(&format!("p{i}"));
            nodes.push(p);
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        let mid = b.node("mid");
        b.resistor(mid, nodes[0], 1024.);
        b.capacitor(mid, GROUND, 1e-9);
        let c = b.build()?;
        let h = 2f64.powi(-20);
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    method: Method::Gear2,
                    reduced_newton: true,
                    initial_step: h,
                    max_step: h,
                    osdi_workers,
                    tral: Some(TralConfig {
                        certify: true,
                        ..Default::default()
                    }),
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            for _ in 0..3 {
                sim.step(16. * h)?;
            }
            assert_eq!(sim.circuit.newton_timing().condensed_rows, 1);
            assert!(sim.active_tral_rows().is_empty());
            // Inject curvature in six local charge slots, beyond the five
            // reported in diagnostics. Leave the assembled charges untouched.
            let start = sim.x.len();
            Arc::make_mut(&mut sim.controller.charge_history[0].q)[start..start + 6].fill(1e-15);
            sim.step(16. * h)?;
            assert!(sim.stats.lte_rejected > 0);
            assert_eq!(sim.active_tral_rows(), nodes[..6]);
            Ok((sim.trajectory_hash, sim.tral_stats()))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn reduced_newton_class_a_osdi_and_profile() -> Result<()> {
        use crate::{CircuitBuilder, Source, TralConfig, GROUND};
        let mut b = CircuitBuilder::with_mock_resistor()?;
        b.set_osdi_bypass(false);
        let a = b.node("a");
        let mid = b.node("mid");
        let z = b.node("z");
        b.voltage(a, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
        b.resistor(a, mid, 100.);
        b.resistor(mid, z, 100.);
        b.capacitor(mid, GROUND, 1e-12);
        b.add_osdi_instance("resistor", &[], &[], &[], &[z, GROUND], 25.)?;
        let c = b.build()?;
        let (full, _, _) = reduced_trace(&c, false, 1)?;
        let (reduced, _, timing) = reduced_trace(&c, true, 4)?;
        assert_eq!(timing.condensed_rows, 1);
        assert_eq!(timing.condense_fallbacks, 0);
        assert!(full.iter().zip(reduced).all(|(a, b)| (a - b).abs() < 1e-9));
        let mut sim = Simulator::new(
            c,
            Config {
                reduced_newton: true,
                tral: Some(TralConfig::default()),
                initial_step: 1e-12,
                max_step: 1e-11,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.step(1e-9)?;
        assert_eq!(sim.take_reduced_timings().tral_active_blocks, 0);
        let mut timings = crate::profiling::StageTimings::default();
        timings.measure(|| sim.advance(3e-10))?;
        let profile = sim.take_reduced_timings();
        assert!(profile.tral_active_blocks > 0);
        assert!(profile.tral_latent_blocks > 0);
        assert!(profile.reduce_schur_s > 0. && profile.reduce_expand_s > 0.);
        assert_eq!(sim.take_reduced_timings().reduce_expand_s, 0.);
        Ok(())
    }

    #[test]
    fn tr_bdf2_ladder_reuses_stage_one_entry_until_checkpoint() -> Result<()> {
        let c = crate::CircuitBuilder::mock_rc_ramp(129, false)?;
        let h = 2_f64.powi(-38);
        let make = |osdi_workers| {
            Simulator::new(
                c.worker_clone()?,
                Config {
                    method: Method::TrBdf2,
                    step_ladder: true,
                    chord_depth: 3,
                    osdi_workers,
                    backend: Backend::Sparse,
                    initial_step: h,
                    max_step: h,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let step = |sim: &mut Simulator, entries| -> Result<_> {
            let before = sim.circuit.entry_chords();
            let s = sim.step(10. * h)?.0;
            assert_eq!(s.end - s.start, h);
            assert_eq!(sim.stats.rejected, 0);
            // At most one entry per stage. Two proves Stage 1 also used a chord.
            assert_eq!(
                sim.circuit.entry_chords() - before,
                entries,
                "step {}",
                sim.stats.accepted
            );
            Ok(s.stage
                .iter()
                .chain(s.last.iter())
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        let mut live = make(1)?;
        // Startup capacitance samples overwrite the saved CSC until the
        // charge history fills. Establish cross-step reuse before saving.
        for entries in [1, 1, 1, 2, 2] {
            step(&mut live, entries)?;
        }
        let checkpoint = live.checkpoint(&[])?;
        let mut cold = make(20)?;
        cold.resume(&checkpoint)?;
        for entries in [1, 2, 2] {
            assert_eq!(step(&mut live, entries)?, step(&mut cold, entries)?);
        }
        let snapshot = live.snapshot()?;
        let expected = step(&mut live, 1)?;
        live.restore(&snapshot)?;
        assert_eq!(step(&mut live, 1)?, expected);
        Ok(())
    }

    #[test]
    fn charge_samples_share_the_dense_step_bias_across_ring_wraps() -> Result<()> {
        let config = Config {
            method: Method::Gear2,
            ..Default::default()
        };
        let c = crate::parse_netlist("R1 a 0 1k\nC1 a 0 1p")?;
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let mut pointers = Vec::new();
        for _ in 0..12 {
            let (step, _) = sim.step(1.)?;
            let previous = sim.controller.previous.as_ref().unwrap();
            let history = sim.controller.charge_history.last().unwrap();
            assert!(Arc::ptr_eq(&step.first, &previous.x));
            assert!(Arc::ptr_eq(&step.first, &history.x));
            assert!(Arc::ptr_eq(&previous.q, &history.q));
            assert!(Arc::ptr_eq(&step.last, &sim.x));
            pointers.push(step.last.as_ptr());
        }
        assert_eq!(pointers[..8], pointers[4..]);
        Ok(())
    }

    #[test]
    fn advance_reuses_chords_without_detaching_empty_observations() -> Result<()> {
        let h = 2_f64.powi(-34);
        let c = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
        for method in [Method::Gear2, Method::SpiceTrap, Method::BackwardEuler] {
            let run = |osdi_workers| -> Result<_> {
                let config = Config {
                    method,
                    osdi_workers,
                    adaptive: false,
                    initial_step: h,
                    max_step: h,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                let mark = sim.snapshot()?;
                sim.scratch.chord = vec![f64::NAN; 37];
                let ptr = sim.scratch.chord.as_ptr();
                sim.advance(8. * h)?;
                assert_eq!(sim.scratch.chord.as_ptr(), ptr);
                assert!(sim.scratch.chord.capacity() >= 37);
                assert!(Arc::ptr_eq(&sim.reports.0, &mark.reports.0));
                assert!(Arc::ptr_eq(&sim.norton.0, &mark.norton.0));
                assert!(Arc::ptr_eq(&sim.current_probes.0, &mark.probes.0));
                let bits = |xs: &[f64]| xs.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                let stage = bits(&sim.scratch.chord);
                let hash = sim.trajectory_hash;
                sim.restore(&mark)?;
                sim.scratch.chord.fill(f64::NAN);
                let mut replay = Vec::new();
                while sim.time < 8. * h {
                    replay = sim.step(8. * h)?.0.stage;
                }
                assert_eq!(bits(&replay), stage);
                assert_eq!(sim.trajectory_hash, hash);
                Ok((stage, hash))
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn controller_reset_keeps_signed_zero_in_saved_increments() -> Result<()> {
        let c = crate::parse_netlist("R1 a 0 1k")?;
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        Arc::make_mut(&mut sim.controller.delta)[0] = -0.;
        Arc::make_mut(&mut sim.controller.alternating)[0] = 1;
        let mark = sim.snapshot()?;
        sim.controller.cut_history(true);
        assert_eq!(sim.controller.delta[0].to_bits(), 0.0f64.to_bits());
        assert_eq!(sim.controller.alternating[0], 0);
        sim.restore(&mark)?;
        assert_eq!(sim.controller.delta[0].to_bits(), (-0.0f64).to_bits());
        assert_eq!(sim.controller.alternating[0], 1);
        Ok(())
    }

    #[test]
    fn trajectory_observer_preserves_jump_and_step_bits() -> Result<()> {
        use crate::profiling::StageTimings;

        let c = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
        let run = |observe_trajectory_hash, osdi_workers| -> Result<_> {
            let config = Config {
                observe_trajectory_hash,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut timings = StageTimings::default();
            let mut trace = Vec::new();
            let mut expected = FNV_OFFSET;
            timings.measure(|| -> Result<()> {
                for i in 0..8 {
                    if i == 0 {
                        sim.jump()?;
                    } else {
                        sim.step(1e-9)?;
                    }
                    trace.push(sim.time.to_bits());
                    trace.extend(sim.x.iter().map(|v| v.to_bits()));
                    expected = hash_state(expected, sim.time, &sim.x);
                    assert_eq!(
                        sim.trajectory_digest(),
                        observe_trajectory_hash.then_some(expected)
                    );
                }
                Ok(())
            })?;
            assert!(!timings.other_elapsed(Other::EndpointSample).is_zero());
            assert_eq!(
                timings.other_elapsed(Other::TrajectoryHash).is_zero(),
                !observe_trajectory_hash
            );
            Ok(trace)
        };
        let reference = run(true, 1)?;
        assert_eq!(reference, run(true, 20)?);
        assert_eq!(reference, run(false, 1)?);
        assert_eq!(reference, run(false, 20)?);
        assert_ne!(
            hash_state(FNV_OFFSET, 0., &[-0.]),
            hash_state(FNV_OFFSET, 0., &[0.])
        );
        Ok(())
    }

    #[test]
    fn trajectory_digest_validity_survives_checkpoint_restart() -> Result<()> {
        let circuit = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
        for osdi_workers in [1, 20] {
            let start = || {
                let config = Config {
                    osdi_workers,
                    ..Default::default()
                };
                Simulator::new(circuit.worker_clone()?, config, vec![], true)
            };
            let mut sim = start()?;
            assert_eq!(sim.trajectory_digest(), Some(FNV_OFFSET));
            sim.step(1e-9)?;
            let prefix = sim.snapshot()?;
            let first = hash_state(FNV_OFFSET, sim.time, &sim.x);
            for observe in [false, true] {
                sim.restore(&prefix)?;
                assert_eq!(sim.trajectory_digest(), Some(first));
                sim.config.observe_trajectory_hash = observe;
                sim.jump()?;
                let expected = observe.then(|| hash_state(first, sim.time, &sim.x));
                let checkpoint = sim.checkpoint(&[])?;
                let mut bytes = Vec::new();
                sim.save_analog(&mut bytes)?;
                assert_eq!(checkpoint.trajectory_digest(), expected);

                let mut portable = start()?;
                portable.resume(&checkpoint)?;
                let mut disk = start()?;
                disk.restart_analog(&bytes[..])?;
                sim.config.observe_trajectory_hash = true;
                for resumed in [&mut sim, &mut portable, &mut disk] {
                    assert_eq!(resumed.trajectory_digest(), expected);
                    resumed.step(1e-9)?;
                    assert_eq!(
                        resumed.trajectory_digest(),
                        expected.map(|hash| hash_state(hash, resumed.time, &resumed.x))
                    );
                }
                assert_eq!(disk.trajectory_hash, sim.trajectory_hash);
                assert_eq!(portable.trajectory_hash, sim.trajectory_hash);
            }
        }
        Ok(())
    }

    #[test]
    fn voltage_history_only_skips_strictly_smaller_charge_scores() -> Result<()> {
        let c = crate::parse_netlist("R1 a 0 1k\nC1 a 0 1p\nC2 a 0 2p")?;
        let row = c.node("a").unwrap().0;
        let sim = Simulator::new(c, Config::default(), vec![], true)?;
        // Include a nearly common-mode pair and a linear ramp across chunks.
        let samples = [3., 2., 1., -0.].map(|v| {
            let mut x = vec![v; 2 * CHUNK_ROWS + 1];
            x[0] = 1e6 + v * 1e-7;
            x[1] = 1e6 + v * 1e-7 + v * v * 1e-10;
            x
        });
        let biases = samples.each_ref().map(Vec::as_slice);
        let mut scratch = LteScratch::default();
        for restart in [false, true] {
            for intervals in [[1.; 3], [1.1e-11, 3.7e-12, 2.2e-11]] {
                let score = sim.history_scorer(Method::Gear2, restart, intervals);
                let branches = [(0, 1), (1, 0), (0, 2), (2, 1)];
                let stencil = |range: Range<usize>| {
                    range.map(|i| {
                        let (p, n) = branches[i % branches.len()];
                        let cap = [1e-12, 3.7e-15, 1e-100][i % 3];
                        let q = biases.map(|x| cap * (x[p] - x[n]));
                        score(
                            row,
                            q,
                            &HistoryTolerance::new(&sim.circuit, row, Some(cap), &sim.config),
                        )
                    })
                };
                let len = biases[0].len();
                let expected = max_lte(stencil(0..len));
                for workers in [1, 20] {
                    let (peak, failure) = measure_lte(
                        &mut scratch,
                        len,
                        workers,
                        stencil,
                        std::iter::empty(),
                        expected,
                        false,
                    )?;
                    assert_eq!(peak.to_bits(), expected.to_bits());
                    assert!(failure.is_none());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn simultaneous_crossings_use_part_slot_then_registration_order() -> Result<()> {
        use crate::api::{AmsDriverHandle, AmsSignalId};
        use crate::{CircuitBuilder, Logic, Source, Threshold, GROUND};

        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        b.voltage(pad, GROUND, Source::Pwl(vec![(0., 0.), (2., 2.)]));
        let circuit = b.build()?;
        let guard = |high, part, slot, ordinal| {
            SsE2l::new(
                pad,
                Threshold::Absolute { low: high, high },
                part,
                slot,
                AmsDriverHandle {
                    net: AmsSignalId(0),
                    ordinal,
                },
            )
        };
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                osdi_workers,
                ..Default::default()
            };
            let guards = vec![
                guard(0.5, 2, 0, 0),
                guard(0.5, 1, 3, 4),
                guard(0.25, 3, 0, 2),
                guard(0.5, 1, 3, 1),
                guard(0.5, 1, 2, 3),
            ];
            let mut sim = Simulator::new(circuit.clone(), config, guards, true)?;
            let (step, events) = sim.step(1.)?;
            assert_eq!(step.end.to_bits(), 1_f64.to_bits());
            let trace = events
                .iter()
                .map(|e| {
                    assert_eq!(e.value, Logic::High);
                    (e.time.to_bits(), e.part, e.slot, e.driver.ordinal)
                })
                .collect::<Vec<_>>();
            Ok((trace, sim.trajectory_hash))
        };
        let serial = run(1)?;
        let half = 0.5_f64.to_bits();
        assert_eq!(
            serial.0,
            [
                (0.25_f64.to_bits(), 3, 0, 2),
                (half, 1, 2, 3),
                (half, 1, 3, 4),
                (half, 1, 3, 1),
                (half, 2, 0, 0),
            ]
        );
        assert_eq!(serial, run(20)?);
        Ok(())
    }

    #[test]
    fn step_lands_on_adjacent_binary64_stops_without_a_tail() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};

        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        b.voltage(pad, GROUND, Source::Dc(1.));
        let circuit = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 1.,
                max_step: 2.,
                osdi_workers,
                ..Default::default()
            };
            let mut trace = vec![];
            for stop in [1_f64.next_down(), 1., 1_f64.next_up()] {
                let mut sim = Simulator::new(circuit.clone(), config.clone(), vec![], true)?;
                for limit in [stop, stop.next_up()] {
                    let start = sim.time;
                    let (step, _) = sim.step(limit)?;
                    assert_eq!(step.start.to_bits(), start.to_bits());
                    assert_eq!(step.end.to_bits(), limit.to_bits());
                    assert_eq!(sim.time.to_bits(), limit.to_bits());
                    trace.push((
                        step.end.to_bits(),
                        sim.voltage(pad).to_bits(),
                        sim.trajectory_hash,
                    ));
                }
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn small_pivot_recovery_replays_from_snapshot_and_checkpoint() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let nodes = [b.node("x"), b.node("y"), b.node("z")];
        // At h=1 the first two rows have the same leading entries,
        // so the second static pivot vanishes. At h=3/4 it recovers.
        let g = [[1., 1., 0.25], [1., 0., 0.75], [0.25, 0.75, 1.]];
        for (&p, row) in nodes.iter().zip(g) {
            for (&q, v) in nodes.iter().zip(row) {
                b.vccs(p, GROUND, q, GROUND, v);
            }
        }
        b.capacitor(nodes[1], GROUND, 1.);
        b.current(GROUND, nodes[0], Source::Pwl(vec![(0., 0.), (2., 0.7)]));
        let circuit = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                backend: Backend::Sparse,
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            sim.step(1.)?;
            assert_eq!(sim.time, 1.);
            let mark = sim.snapshot()?;
            let cp = sim.checkpoint(&[])?;
            let advance = |sim: &mut Simulator| -> Result<_> {
                sim.step(1.75)?;
                assert_eq!(sim.time, 1.75);
                Ok((
                    sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                    sim.trajectory_hash,
                ))
            };
            let uninterrupted = advance(&mut sim)?;
            sim.restore(&mark)?;
            assert_eq!(advance(&mut sim)?, uninterrupted);
            let mut worker =
                Simulator::new(circuit.worker_clone()?, sim.config.clone(), vec![], true)?;
            worker.resume(&cp)?;
            assert_eq!(advance(&mut worker)?, uninterrupted);
            Ok(uninterrupted)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn simultaneous_transition_retargets_keep_the_full_swing() -> Result<()> {
        use crate::{vams::Target, CircuitBuilder, GROUND};
        for delay in [0., 3.] {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            let id = b.transition_voltage(out, GROUND, -0., delay, 8., 4.)?;
            let action = |value| Assignment::Drive {
                id,
                target: Target::Constant(value),
                source: None,
            };
            let mut circuit = b.build()?;
            apply_assignments(&mut circuit, &[action(4.)], &[], 0., 0.01, false)?;
            apply_assignments(
                &mut circuit,
                &[action(8.), action(16.)],
                &[],
                2.,
                0.01,
                false,
            )?;
            let ramp = &circuit.transitions[id.0];
            let start = 2. + delay;
            assert_eq!(ramp.value(start), 1.);
            assert_eq!(ramp.slope(start).to_bits(), 2_f64.to_bits());
            assert_eq!(ramp.next_break(start), Some(start + 7.5));
            assert_eq!(ramp.value(start + 7.5), 16.);
        }
        Ok(())
    }

    #[test]
    fn simultaneous_transition_reversal_uses_the_incoming_ramp() -> Result<()> {
        use crate::{vams::Target, CircuitBuilder, GROUND};
        for delay in [0., 3.] {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            let id = b.transition_voltage(out, GROUND, -0., delay, 8., 4.)?;
            let action = |value| Assignment::Drive {
                id,
                target: Target::Constant(value),
                source: None,
            };
            let mut circuit = b.build()?;
            apply_assignments(&mut circuit, &[action(4.)], &[], 0., 0.01, false)?;
            let mut direct = circuit.clone();
            apply_assignments(&mut direct, &[action(-0.)], &[], 2., 0.01, false)?;
            // Separate event rounds can also write the same contribution.
            apply_assignments(&mut circuit, &[action(8.)], &[], 2., 0.01, false)?;
            apply_assignments(&mut circuit, &[action(-0.)], &[], 2., 0.01, false)?;
            let ramp = &circuit.transitions[id.0];
            let start = 2. + delay;
            assert_eq!(ramp.value(start), 1.);
            assert_eq!(ramp.slope(start), -1.);
            assert_eq!(ramp.next_break(start), Some(start + 1.));
            assert_eq!(ramp.value(start + 1.).to_bits(), (-0.0_f64).to_bits());
            assert_eq!(ramp, &direct.transitions[id.0]);
        }
        Ok(())
    }

    #[test]
    fn uic_bypasses_missing_dc_path_and_integrates_from_declared_charge() -> Result<()> {
        let c = crate::parse_netlist(
            ".nodeset V(free)=3 V(held)=4 V(zero)=5
I1 0 free 1m
C1 free 0 2p
I2 held 0 1m
C2 held 0 1p
R1 zero 0 1k
.ic V(held)=0.25 V(zero)=-0.0",
        )?;
        let [free, held, zero] = ["free", "held", "zero"].map(|name| c.node(name).unwrap());
        assert_eq!(c.initial()[zero.0].to_bits(), (-0.0_f64).to_bits());

        let start = |osdi_workers, uic, dc| {
            let config = Config {
                uic,
                osdi_workers,
                backend: Backend::Sparse,
                adaptive: false,
                initial_step: 1e-10,
                max_step: 1e-10,
                ..Default::default()
            };
            Simulator::new(c.clone(), config, vec![], dc)
        };
        let mut reference = None;
        for workers in [1, 20] {
            // Only .ic supplies a DC clamp. The hint on free cannot balance I1.
            let msg = start(workers, false, true).unwrap_err().to_string();
            assert!(msg.contains("no DC path to ground at free"), "{msg}");

            // UIC must override a requested DC solve just like skipping it explicitly.
            for (uic, dc) in [(true, true), (false, false)] {
                let mut sim = start(workers, uic, dc)?;
                assert!(!sim.at_initial_dc());
                let mut trace = Vec::new();
                loop {
                    let t = sim.time;
                    // Each capacitor follows V(t) = V(0) + I*t/C, even across zero.
                    for (node, cap, initial, current) in
                        [(free, 2e-12, 0., 1e-3), (held, 1e-12, 0.25, -1e-3)]
                    {
                        let expected = initial + current * t / cap;
                        assert!((sim.voltage(node) - expected).abs() < 1e-10);
                        assert!((sim.accepted_charge()[node.0] / cap - expected).abs() < 1e-10);
                        assert!((sim.accepted_qdot()[node.0] - current).abs() < 1e-14);
                    }
                    assert_eq!(sim.voltage(zero), 0.);
                    trace.push(t.to_bits());
                    trace.extend(
                        sim.x
                            .iter()
                            .chain(sim.accepted_charge())
                            .chain(sim.accepted_qdot())
                            .map(|v| v.to_bits()),
                    );
                    if t >= 5e-10 {
                        break;
                    }
                    sim.step(5e-10)?;
                }
                assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);
            }
        }
        Ok(())
    }

    #[test]
    fn initial_euler_step_resolves_the_fast_active_rc_without_retries() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let mut b = CircuitBuilder::new();
        let [slow, fast, idle] = ["slow", "fast", "idle"].map(|name| b.node(name));
        for (node, r) in [(slow, 1e6), (fast, 1e3), (idle, 1.)] {
            b.resistor(node, GROUND, r);
            b.capacitor(node, GROUND, 1e-12);
        }
        b.ic(slow, 1.);
        b.ic(fast, 1.);
        let c = b.build()?;
        let tau = 1e-9;
        for method in [Method::Gear2, Method::SpiceTrap] {
            let run = |osdi_workers, trtol| -> Result<_> {
                let config = Config {
                    method,
                    osdi_workers,
                    trtol,
                    initial_step: 1e-6,
                    max_step: 1e-6,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
                let first = sim.step(tau)?.0;
                assert_eq!(first.method, Method::BackwardEuler);
                assert!((1e-5..0.02).contains(&(first.end / tau)));
                let second = sim.step(tau)?.0;
                assert_eq!(second.method, method);
                // The active pole uses much of the Euler error budget.
                // Avoid the full doubling used on a constant current.
                assert!((0.9..1.5).contains(&((second.end - second.start) / first.end)));
                assert_eq!(sim.stats.rejected, 0);
                let exact = (-second.end / tau).exp();
                assert!((sim.voltage(fast) - exact).abs() < 1e-4);
                Ok((
                    first.end.to_bits(),
                    second.end.to_bits(),
                    sim.trajectory_hash,
                ))
            };
            let default = run(1, None)?;
            let tight = run(1, Some(0.25))?;
            assert!(f64::from_bits(tight.0) < f64::from_bits(default.0));
            assert_eq!(default, run(20, None)?);
            assert_eq!(tight, run(20, Some(0.25))?);
        }
        Ok(())
    }

    #[test]
    fn spice_trap_restarts_on_stalled_algebraic_lte() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let mut b = CircuitBuilder::new();
        let tap = b.delay_tap(10.)?;
        // The launch rises in 0.01 s. Both the original 1 s trial and
        // the 0.1 s retry see the same defect against the old slope.
        b.smooth_current(GROUND, tap.a, |t| {
            let u = (t - 1.).max(0.) * 100.;
            (1. - (-u * u).exp(), 200. * u * (-u * u).exp())
        });
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                osdi_workers,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            assert_eq!(sim.step(4.)?.0.end, 1.);
            // Euler changes the integration stencil, but the accepted launch
            // segment still predicts zero at the endpoint of the failed retry.
            let euler = sim
                .trial(1.1, Method::SpiceTrap, true, true, &[])
                .map_err(|e| e.diagnose(&c))?;
            assert_eq!(euler.method, Method::BackwardEuler);
            assert!(euler.algebraic_only);
            let retry = sim.step(4.)?.0;
            assert!(sim.stats.lte_rejected > 2);
            assert_eq!(retry.method, Method::BackwardEuler);
            assert!(retry.end > 1. && retry.end < 1.1);
            let launch = retry.last[tap.a.0];
            let tol = sim.config.atol + sim.config.rtol * launch.abs();
            assert!(launch > 0. && launch <= tol / 0.9_f64.powi(2), "{launch}");
            Ok((retry.end.to_bits(), launch.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn spice_trap_diode_startup_resolves_device_charge_with_tiny_shunts() -> Result<()> {
        for (tt, shunt) in [("1n", ""), ("0", "C1 a 0 1e-21")] {
            let c = crate::parse_netlist(&format!(
                "V1 a 0 PWL(0 0 1n 0.1)
                 D1 a 0 dm
                 .model dm D(RS=0 CJO=1p TT={tt})
                 {shunt}
                 .options gmin=1e-12"
            ))?;
            let a = c.node("a").unwrap();
            let run = |osdi_workers| -> Result<_> {
                let config = Config {
                    method: Method::SpiceTrap,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
                let first = sim.step(1e-9)?.0;
                assert!(first.end > 1e-19 && first.end < 1e-12, "{}", first.end);
                sim.advance(1e-9)?;
                assert!((sim.voltage(a) - 0.1).abs() < 1e-12);
                Ok((first.end.to_bits(), sim.trajectory_hash))
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn spice_trap_series_diode_turnoff_drops_algebraic_residual() -> Result<()> {
        let run = |osdi_workers, defect| -> Result<_> {
            let c = crate::parse_netlist(
                "V1 in 0 PWL(0 1 1u 1 2u -1 3u -1)
                D1 in 0 dm
                .model dm D(IS=1e-14 RS=1)
                C1 in 0 1n",
            )?;
            let source = c.branch("v1").unwrap().0;
            let config = Config {
                method: Method::SpiceTrap,
                initial_step: 3e-9,
                max_step: 3e-8,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            assert!(sim.x[source] < -0.1);
            sim.advance(2.5e-6)?;
            assert!(sim.x[source].abs() < 2e-12);
            // The intrinsic anode behind RS has no charge. A sub-pA KCL
            // defect there must have no effect on the next solution.
            let junction = sim.circuit.diode_anode(0).0;
            assert!(!sim.circuit.trap_storage(junction));
            Arc::make_mut(&mut sim.accepted.qdot)[junction] += defect;
            assert_eq!(sim.step(3e-6)?.0.method, Method::SpiceTrap);
            sim.advance(3e-6)?;
            Ok(sim.trajectory_hash)
        };
        let clean = run(1, 0.)?;
        for workers in [1, 20] {
            assert_eq!(clean, run(workers, 5e-13)?);
        }
        Ok(())
    }

    #[test]
    fn spice_trap_floating_full_wave_diode_bridge() -> Result<()> {
        let run = |osdi_workers| -> Result<_> {
            let c = crate::parse_netlist(
                ".options gmin=0
                V1 a b SIN(0 10 1k)
                D1 a out dm
                D2 b out dm
                D3 0 a dm
                D4 0 b dm
                .model dm D(IS=1e-14)
                R1 out 0 1k
                C1 out 0 1u",
            )?;
            let out = c.node("out").unwrap();
            let config = Config {
                method: Method::SpiceTrap,
                initial_step: 1e-6,
                max_step: 1e-5,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            for end in [0.5e-3, 1e-3] {
                let mut peak = 0_f64;
                while sim.time < end {
                    sim.step(end)?;
                    peak = peak.max(sim.voltage(out));
                }
                assert!((8. ..9.).contains(&peak), "{peak}");
                assert!((6. ..7.).contains(&sim.voltage(out)));
            }
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn algebraic_startup_keeps_two_equal_samples_before_growth() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        b.smooth_current(GROUND, p, |t| (t, 1.));
        let c = b.build()?;
        for method in [Method::Gear2, Method::SpiceTrap] {
            let config = Config {
                method,
                initial_step: 1.,
                max_step: 4.,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            for (expected, end) in [(Method::BackwardEuler, 1.), (method, 2.), (method, 4.)] {
                let step = sim.step(20.)?.0;
                assert_eq!((step.method, step.end), (expected, end));
                assert_eq!(sim.voltage(p), end);
            }
        }
        Ok(())
    }

    #[test]
    fn euler_handoff_grows_on_constant_current_and_replays_across_a_jump() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.capacitor(p, GROUND, 1.);
        b.current(GROUND, p, Source::Dc(1.));
        let c = b.build()?;
        for method in [Method::Gear2, Method::SpiceTrap] {
            let config = Config {
                method,
                initial_step: 1.,
                max_step: 3.,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
            let first = sim.step(20.)?.0;
            assert_eq!((first.method, first.end), (Method::BackwardEuler, 1.));
            let mark = sim.snapshot()?;
            let run = |sim: &mut Simulator| -> Result<_> {
                for (expected, h) in [
                    (method, 2.),
                    (method, 3.),
                    (Method::BackwardEuler, 1.),
                    (method, 2.),
                ] {
                    if expected == Method::BackwardEuler {
                        sim.jump()?;
                    }
                    let step = sim.step(20.)?.0;
                    assert_eq!((step.method, step.end - step.start), (expected, h));
                    assert!((sim.voltage(p) - sim.time).abs() < 1e-13);
                }
                Ok(sim.trajectory_hash)
            };
            let hash = run(&mut sim)?;
            sim.restore(&mark)?;
            assert_eq!(hash, run(&mut sim)?);
        }
        Ok(())
    }

    #[test]
    fn lte_retry_caps_only_the_next_step_proposal() -> Result<()> {
        use crate::{api::Coupling, CircuitBuilder, SsL2e, GROUND};
        let lib = crate::mock_fixture::compile_mock("time_charge");
        for (method, bridge) in [
            (Method::Gear2, false),
            (Method::SpiceTrap, false),
            (Method::TrBdf2, false),
            (Method::Gear2, true),
        ] {
            let mut b = CircuitBuilder::new();
            unsafe { b.load_osdi_library(&lib)? };
            let pad = b.node("pad");
            b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 27.)?;
            if bridge {
                b.l2e(SsL2e::new(GROUND, pad, GROUND, 1e3, Coupling::Pin4));
            }
            let c = b.build()?;
            assert!(!c.pure_osdi_transient());
            let config = Config {
                method,
                initial_step: 1.5,
                max_step: 1.5,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            // The charge starts at t=2. A trial to t=3 fails LTE, then a
            // shorter retry lands on the plateau with zero error.
            sim.advance(1.5)?;
            assert_eq!(sim.stats.lte_rejected, 0);
            let (retry, _) = sim.step(3.)?;
            let rejected = sim.stats.lte_rejected;
            assert!(rejected > 0 && retry.end < 2., "{method:?}");
            let growth = if bridge { 2. } else { 1.25 };
            assert_eq!(sim.controller.next_h, growth * (retry.end - retry.start));
            let (clean, _) = sim.step(3.)?;
            assert_eq!(sim.stats.lte_rejected, rejected);
            assert!(sim.controller.next_h > 1.25 * (clean.end - clean.start));
        }
        Ok(())
    }

    impl crate::CircuitBuilder {
        pub(crate) fn with_mock_resistor() -> Result<Self> {
            Self::with_mock_resistor_model(false)
        }

        pub(crate) fn with_mock_resistor_model(limiter: bool) -> Result<Self> {
            Self::with_mock_model(if limiter { "limiter" } else { "tnom" })
        }

        pub(crate) fn with_mock_model(name: &str) -> Result<Self> {
            use std::{path::PathBuf, sync::OnceLock};
            static RESISTOR: OnceLock<PathBuf> = OnceLock::new();
            static LIMITER: OnceLock<PathBuf> = OnceLock::new();
            static QUADRATIC: OnceLock<PathBuf> = OnceLock::new();
            static TIME_CHARGE: OnceLock<PathBuf> = OnceLock::new();
            static ET: OnceLock<PathBuf> = OnceLock::new();
            static DOMAINS: OnceLock<PathBuf> = OnceLock::new();
            static SIMPARAM: OnceLock<PathBuf> = OnceLock::new();
            static SERIES2: OnceLock<PathBuf> = OnceLock::new();
            let path = match name {
                "tnom" => &RESISTOR,
                "limiter" => &LIMITER,
                "quadratic" => &QUADRATIC,
                "time_charge" => &TIME_CHARGE,
                "series2" => &SERIES2,
                "simparam" => &SIMPARAM,
                "et" => &ET,
                "domains" => &DOMAINS,
                _ => panic!("unknown mock model {name}"),
            };
            let lib = path
                .get_or_init(|| crate::mock_fixture::compile_mock(name))
                .clone();
            let mut b = crate::CircuitBuilder::new();
            unsafe { b.load_osdi_library(&lib)? };
            Ok(b)
        }

        pub(crate) fn mock_rc_ramp(count: usize, esd: bool) -> Result<Circuit> {
            use crate::{DiodeCapacitance, Source, GROUND};
            let mut b = Self::with_mock_resistor()?;
            let input = b.node("in");
            b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.01)]));
            for i in 0..count {
                let pad = b.node(&format!("p{i}"));
                b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 25.)?;
                b.resistor(input, pad, 1e3);
                if esd {
                    b.diode_with_capacitance(
                        GROUND,
                        pad,
                        1e-14,
                        0.026,
                        DiodeCapacitance::new(2e-12, 1., 0., 0.5, 0.)?,
                    );
                } else {
                    b.capacitor(pad, GROUND, 2e-12);
                }
            }
            b.build()
        }
    }

    #[test]
    fn sine_current_probe_respects_entry_chords_and_reduced_presets() -> Result<()> {
        use crate::{AnalyticWaveform, CircuitBuilder, ReducedPreset, Source, GROUND};
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let pin = b.node("pin");
        let sine = AnalyticWaveform::parse("sin", &[0., 0.1, 1e6], 1e-9, 1e-6)?;
        b.voltage(pin, GROUND, Source::Analytic(sine));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        let config = Config {
            method: Method::SpiceTrap,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.step(1e-6)?;
        assert!(sim.scratch.current_probe.is_some());
        sim.config.chord_depth = 3;
        sim.step(1e-6)?;
        assert!(sim.scratch.current_probe.is_none());
        sim.config.chord_depth = 1;
        for preset in [
            ReducedPreset::Ax,
            ReducedPreset::Mx {
                reference_max_step: 1e-9,
            },
        ] {
            sim.circuit.set_reduced_preset(Some(preset));
            sim.step(1e-6)?;
            assert!(sim.scratch.current_probe.is_none());
        }
        Ok(())
    }

    #[test]
    fn inline_bypass_checks_weak_nodes_between_tral_trials() -> Result<()> {
        use crate::{CircuitBuilder, TralConfig, GROUND};
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(true);
        b.set_newton_tolerances(1e-4, 1e-12, 1e-6)?;
        let weak = b.node("weak");
        let clock = b.node("clock");
        b.add_osdi_instance("quadratic", &[], &[], &[], &[weak, GROUND], 27.)?;
        b.resistor(clock, GROUND, 1.);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.configure_tral(Some(TralConfig::default()));
            c.set_osdi_workers(workers);
            // Outside a TRAL trial the clock forces a second stamp at
            // the affine root, whose current error is below abstol.
            let bias = 2_f64.powi(-24);
            let g = 2_f64.powi(-26);
            let rhs = g * bias + bias * bias / 32. + (g + bias / 16.) * 2_f64.powi(-18);
            let (x, _) = c.stage(1., &[bias, 0.], 32768., &[rhs, 1.], &Backend::Sparse)?;
            let root = ((16. * g).powi(2) + 32. * rhs).sqrt() - 16. * g;
            assert!((x[weak.0] - root).abs() <= 1e-6);
            let stats = c.tral_stats();
            assert!(stats.latent_hits > 0 && stats.defect_wakes > 0);
            Ok((x[weak.0].to_bits(), stats))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn osdi_predictor_and_chord_follow_rc_ramp_with_diodes_and_large_batches() -> Result<()> {
        // Exercise each TRAL exclusion alone, then both with two full scatter
        // batches and a partial tail. Each pad has an independent 1 ns pole.
        for (count, esd) in [(8, true), (129, false), (129, true)] {
            let c = crate::CircuitBuilder::mock_rc_ramp(count, esd)?;
            assert!(c.pure_osdi_transient());
            assert!(!c.tral_motion_eligible());
            let pad = c.node("p0").unwrap();
            for method in [Method::Gear2, Method::TrBdf2, Method::SpiceTrap] {
                let run = |osdi_workers| -> Result<_> {
                    let cfg = Config {
                        method,
                        osdi_workers,
                        backend: Backend::Sparse,
                        initial_step: 5e-12,
                        max_step: 10e-12,
                        ..Default::default()
                    };
                    let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
                    assert_eq!(sim.bdf_predictor(), method != Method::SpiceTrap);
                    let mut trace = Vec::new();
                    let mut curved = false;
                    while sim.time < 0.5e-9 {
                        let (s, _) = sim.step(0.5e-9)?;
                        let u = s.end / 1e-9;
                        // Two 1 kOhm arms halve the ramp. The reverse diode
                        // leakage shifts the answer by at most 500 Ohm * Is.
                        let exact = 0.005 * (u + (-u).exp_m1());
                        let error = (sim.voltage(pad) - exact).abs();
                        assert!(error < 2e-7, "{method:?} t={} error={error:e}", s.end);
                        if let [old, recent] = &sim.controller.charge_history[..] {
                            let h = sim.time - recent.time;
                            let k = recent.time - old.time;
                            let mut pred = Vec::new();
                            if sim.quadratic_predictor(
                                [&sim.x, &recent.x, &old.x],
                                h,
                                h,
                                k,
                                &mut pred,
                            ) {
                                assert_eq!(sim.predict(recent, h, &mut Vec::new()), pred);
                                curved |= pred[pad.0] != 2. * sim.x[pad.0] - recent.x[pad.0];
                            }
                        }
                        trace.extend([s.end.to_bits(), sim.stats.rejected]);
                        for values in [
                            &s.stage[..],
                            &s.last,
                            sim.accepted_charge(),
                            sim.accepted_qdot(),
                        ] {
                            trace.extend(values.iter().map(|v| v.to_bits()));
                        }
                    }
                    assert!(curved);
                    assert!(sim.circuit.newton_timing().chord_solves > 0, "{method:?}");
                    Ok(trace)
                };
                assert!(run(1)? == run(20)?, "{method:?} count={count} esd={esd}");
            }
        }
        Ok(())
    }

    #[test]
    fn sparse_rc_history_reuses_storage_and_replays_bit_exactly() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        // Cross the parallel charge and flow chunk boundary with a partial row block.
        let nodes: Vec<_> = (0..4 * CHUNK_ROWS + 3).map(|_| b.private_node()).collect();
        for (i, &p) in nodes.iter().enumerate() {
            b.capacitor(p, GROUND, 1e-12);
            b.resistor(p, GROUND, 1000.);
            if i > 0 {
                b.resistor(p, nodes[i - 1], 10.);
                b.capacitor(p, nodes[i - 1], 0.25e-12);
            }
            if i % 64 == 0 {
                b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
            }
        }
        let circuit = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let h = 2_f64.powi(-34);
            let config = Config {
                method: Method::TrBdf2,
                backend: Backend::Sparse,
                osdi_workers,
                adaptive: false,
                initial_step: h,
                max_step: h,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            sim.advance(h)?;
            let mark = sim.snapshot()?;
            let buffer = sim.scratch.history.as_ptr();
            let advance = |sim: &mut Simulator| -> Result<_> {
                let mut trace = Vec::new();
                for end in [2. * h, 2.5 * h, 3. * h] {
                    sim.scratch.history.fill(f64::NAN);
                    let (step, _) = sim.step(end)?;
                    assert_eq!(step.end, end);
                    assert_eq!(sim.scratch.history.len(), nodes.len());
                    assert_eq!(sim.scratch.history.as_ptr(), buffer);
                    for field in [
                        &step.stage[..],
                        &sim.x,
                        sim.accepted_charge(),
                        sim.accepted_qdot(),
                    ] {
                        assert!(field.iter().all(|v| v.is_finite()));
                        trace.extend(field.iter().map(|v| v.to_bits()));
                    }
                }
                assert!(sim.voltage(nodes[0]) > 0.);
                trace.push(sim.trajectory_hash);
                Ok(trace)
            };
            let first = advance(&mut sim)?;
            sim.restore(&mark)?;
            assert!(first == advance(&mut sim)?);
            Ok(first)
        };
        assert!(run(1)? == run(20)?);
        Ok(())
    }

    #[test]
    fn adaptive_euler_rejects_cancelling_ramp_defect() -> Result<()> {
        let c = crate::parse_netlist(
            "I1 0 out PWL(0 11 1 -3)
             R1 out 0 1
             C1 out 0 1
             .ic v(out)=0",
        )?;
        let out = c.node("out").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::BackwardEuler,
                initial_step: 1.,
                max_step: 1.,
                rtol: 1e-7,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            assert_eq!(sim.voltage(out), 0.);
            // The corrected midpoint and endpoint are 2.5 and 2 V. Simpson's
            // rule gives (11 + 4 * 1.5 - 5) / 6 = 2, hiding the entire error.
            let trial = sim
                .trial(1., Method::BackwardEuler, false, false, &[])
                .map_err(|e| e.diagnose(&sim.circuit))?;
            assert_eq!(trial.stage[out.0], 2.5);
            assert_eq!(trial.last[out.0], 2.);
            // The second half uses mean drive 0.5 A, reaching 11/6 V.
            let tol = sim.config.atol + 2. * sim.config.rtol;
            assert!((trial.error * tol - 2. * (2. - 11. / 6.)).abs() < 1e-14);
            let first = sim.step(1.)?.0;
            assert!(sim.stats.lte_rejected > 0 && first.end < 1., "{first:?}");
            sim.advance(1.)?;
            // V(t) = 25 (1 - exp(-t)) - 14 t, so V(1) = 1.803014 V.
            let exact = 11. - 25. * (-1_f64).exp();
            let v = sim.voltage(out);
            assert!((v - exact).abs() < 1e-3, "{v}");
            Ok((first.end.to_bits(), v.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn adaptive_euler_preserves_charge_on_asymmetric_current_ramps() -> Result<()> {
        let c = crate::parse_netlist(
            "I1 0 o PULSE(-999.7u 1000.3u 0 10n 890n 50n 1u)
             R1 o 0 1meg
             C1 o 0 5n
             .ic v(o)=0",
        )?;
        let p = c.node("o").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::BackwardEuler,
                osdi_workers,
                max_step: 500e-12,
                rtol: 1e-8,
                atol: 1e-7,
                trtol: Some(1.),
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            sim.advance(10e-6)?;
            let v = sim.x[p.0];
            // Exact piecewise RC response after ten cycles.
            assert!((v - 527.8719e-6).abs() < 0.1e-6, "{v:e}");
            Ok((v.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn euler_ramp_preserves_fixed_steps_and_clamp_currents() -> Result<()> {
        let c = crate::parse_netlist(
            "I1 0 a PWL(0 0 1 1)
             C1 a 0 1
             I2 0 b PWL(0 0 1 1)
             C2 b 0 1
             V2 b 0 0",
        )?;
        let a = c.node("a").unwrap();
        let clamp = c.branch("v2").unwrap();
        for adaptive in [false, true] {
            let cfg = Config {
                method: Method::BackwardEuler,
                initial_step: 0.5,
                max_step: 0.5,
                adaptive,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], false)?;
            let step = sim.step(0.5)?.0;
            assert_eq!(step.end, 0.5);
            assert_eq!(step.last[a.0], if adaptive { 0.125 } else { 0.25 });
            assert_eq!(step.last[clamp.0], 0.5);
        }
        Ok(())
    }

    #[test]
    fn resting_storage_checks_local_ramp_defect() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        for method in [Method::SpiceTrap, Method::Gear2] {
            // The voltage ramp has a small total area, but lasts 300 RC
            // time constants. Its BE current must include the load response.
            for (cap, duration, voltage_drive) in [(1e-12, 1e-9, false), (1e-17, 3e-12, true)] {
                let run = |osdi_workers| -> Result<_> {
                    let mut b = CircuitBuilder::new();
                    let p = b.node("p");
                    b.capacitor(p, GROUND, cap);
                    if voltage_drive {
                        let input = b.node("in");
                        b.voltage(input, GROUND, Source::Pwl(vec![(0., -0.), (duration, 1.)]));
                        b.resistor(input, p, 1000.);
                    } else {
                        b.current(GROUND, p, Source::Pwl(vec![(0., -0.), (duration, 1e-3)]));
                    }
                    let cfg = Config {
                        method,
                        osdi_workers,
                        initial_step: duration,
                        max_step: duration,
                        ..Default::default()
                    };
                    let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
                    let step = sim.step(duration)?.0;
                    let h = step.end;
                    let current = sim.accepted_qdot()[p.0];
                    let q = sim.accepted_charge()[p.0];
                    let error = (q - 0.5 * h * current).abs();
                    let tol = (cap * sim.config.atol + sim.config.rtol * q.abs())
                        .max(h * (sim.circuit.flow_atol(p.0) + sim.config.rtol * current));
                    assert!(
                        error <= tol / 0.9_f64.powi(2),
                        "{method:?} h={h:e} error={error:e} tol={tol:e}"
                    );
                    assert!(sim.stats.lte_rejected > 0);
                    Ok((h.to_bits(), q.to_bits(), sim.trajectory_hash))
                };
                assert_eq!(run(1)?, run(20)?);
            }
        }
        Ok(())
    }

    #[test]
    fn unrelated_ramp_preserves_grounded_and_mixed_startup_decay() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        for (mixed, device) in [(false, false), (true, false), (false, true)] {
            let run = |osdi_workers, ramp| -> Result<_> {
                let mut b = CircuitBuilder::new();
                let a = b.node("a");
                let spare = b.node("spare");
                b.voltage(spare, GROUND, Source::Pwl(vec![(0., 0.), (1., ramp)]));
                b.resistor(a, GROUND, 1e3);
                b.ic(a, 1.);
                let stop = if mixed {
                    // In antisymmetric mode the bridge contributes twice its
                    // capacitance to each terminal, giving the same 1 us RC.
                    let n = b.node("n");
                    b.ic(n, -1.);
                    b.resistor(n, GROUND, 1e3);
                    b.capacitor(a, GROUND, 0.5e-9);
                    b.capacitor(n, GROUND, 0.5e-9);
                    b.capacitor(a, n, 0.25e-9);
                    5e-6
                } else if device {
                    b.nonlinear_capacitor(crate::NonlinearCapacitor::new(a, GROUND, 1e-9, 1e-10));
                    5e-6
                } else {
                    b.capacitor(a, GROUND, 1e-9);
                    20e-6
                };
                let config = Config {
                    method: Method::SpiceTrap,
                    initial_step: stop,
                    max_step: stop,
                    rtol: 1e-8,
                    atol: 1e-12,
                    adaptive: true,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
                // The initial RC estimate can now avoid a rejected step.
                // Probe the coarse proposal directly to exercise the LTE
                // check even when the controller never attempts it.
                let coarse = sim
                    .trial(stop, Method::SpiceTrap, false, true, &[])
                    .map_err(|e| e.diagnose(&sim.circuit))?;
                assert!(coarse.lte_failure.is_some());
                sim.advance(stop)?;
                if mixed || device {
                    assert!(sim.stats.lte_rejected > 0);
                }
                let v = sim.voltage(a);
                // Integrating (1 + 0.3 V²) dV/V for the nonlinear device
                // adds 0.15 (V² - 1) to the linear log-voltage decay.
                let correction = if device { 0.15 * (v * v - 1.) } else { 0. };
                let expected = (-stop / 1e-6 - correction).exp();
                assert!((v - expected).abs() < 1e-10 + expected * 2e-4, "{v:e}");
                Ok((sim.trajectory_hash, v.to_bits()))
            };
            let ramp = run(1, 1.)?;
            assert_eq!(ramp, run(20, 1.)?);
            assert_eq!(ramp.1, run(1, 0.)?.1);
        }
        Ok(())
    }

    #[test]
    fn floating_capacitor_startup_resolves_decay_during_unrelated_ramp() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let [a, n, spare] = ["a", "b", "spare"].map(|name| b.node(name));
        b.voltage(spare, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
        b.capacitor(a, n, 1e-9);
        for (node, v) in [(a, 0.5), (n, -0.5)] {
            b.resistor(node, GROUND, 1e3);
            b.ic(node, v);
        }
        let c = b.build()?;
        let stop = 20e-6;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                initial_step: stop,
                max_step: stop,
                rtol: 1e-8,
                atol: 1e-12,
                adaptive: true,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
            sim.advance(stop)?;
            assert!(sim.stats.lte_rejected > 0);
            let v = sim.voltage(a) - sim.voltage(n);
            // The two 1 kOhm resistors discharge 1 nF in ten time constants.
            assert!((v - (-10_f64).exp()).abs() < 2e-8, "{v:e}");
            Ok((sim.trajectory_hash, v.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn floating_kcl_retains_small_external_injection() -> Result<()> {
        check_floating_injections([0, 1, 2], false)
    }

    #[test]
    fn floating_kcl_retains_sub_ulp_injection_on_same_node() -> Result<()> {
        check_floating_injections([0, 0, 1], false)
    }

    #[test]
    fn differentiated_jump_retains_sub_ulp_floating_injection() -> Result<()> {
        check_floating_injections([0, 0, 1], true)
    }

    fn check_floating_injections(destinations: [usize; 3], differentiated: bool) -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let nodes = ["a", "b", "c"].map(|name| b.node(name));
        let r = 2_f64.powi(55);
        let h = 2_f64.powi(-30);
        let injections = [1., 1. / r, -1.];
        for node in nodes {
            b.resistor(node, GROUND, r);
        }
        for (index, i) in destinations.into_iter().zip(injections) {
            b.current(GROUND, nodes[index], Source::Dc(i));
        }
        if differentiated {
            // The forced current leaves the feed voltage free until KCL
            // is differentiated. This must not affect the capacitor island.
            let feed = b.node("feed");
            b.current(feed, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
            b.inductor(feed, GROUND, 1.);
        }
        for pair in nodes.windows(2) {
            b.capacitor(pair[0], pair[1], h);
        }
        let c = b.build()?;
        let mut history = [0.; 3];
        c.project_floating_history(&mut history, &injections);
        assert_eq!(history[0], 1. / r);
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
    fn charge_knee_avoids_sub_resolution_steps_from_a_pre_knot_bias() -> Result<()> {
        use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.current(GROUND, a, Source::Dc(1e-3));
        b.device(Box::new(TabulatedPassive::capacitor(
            [a, GROUND],
            300.,
            &[0., 0.5, 1.],
            &[300.],
            &[0., 0.5e-9, 1.5e-9],
        )?));
        // The exact crossing is only 1e-19 s away.
        b.ic(a, 0.5 - 1e-13);
        let c = b.build()?;
        for method in [Method::SpiceTrap, Method::Gear2] {
            let run = |osdi_workers| -> Result<_> {
                let config = Config {
                    method,
                    osdi_workers,
                    initial_step: 1e-8,
                    max_step: 1e-8,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
                let q = sim.accepted.q[a.0];
                let minimum = 2048. * f64::EPSILON * q.abs() / c.flow_atol(a.0);
                let knee = sim.step(1e-8)?.0;
                assert!(knee.end >= minimum, "{}", knee.end);
                assert!(knee.last[a.0] > 0.5);
                assert_eq!(sim.step(1e-8)?.0.method, Method::BackwardEuler);
                sim.advance(1e-8)?;
                assert!((sim.voltage(a) - 0.505).abs() < 1e-12);
                Ok((knee.end.to_bits(), sim.trajectory_hash))
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn table_knee_projects_outgoing_current_in_both_directions() -> Result<()> {
        check_table_knee(vec![(0., 0.), (1e-6, 1.)], -1e-3, -3e-3)?;
        check_table_knee(vec![(0., 1.), (1e-6, 0.)], 3e-3, 1e-3)
    }

    #[test]
    fn table_knee_projects_outgoing_current_at_a_reversal() -> Result<()> {
        // Both ramps stay on the same side of the knot.
        check_table_knee(vec![(0., 0.), (0.5e-6, 0.5), (1e-6, 0.)], -1e-3, 1e-3)?;
        check_table_knee(vec![(0., 1.), (0.5e-6, 0.5), (1e-6, 1.)], 3e-3, -3e-3)
    }

    fn check_table_knee(pwl: Vec<(f64, f64)>, incoming: f64, outgoing: f64) -> Result<()> {
        use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
        for method in [Method::SpiceTrap, Method::Gear2] {
            let run = |osdi_workers| -> Result<_> {
                let mut b = CircuitBuilder::new();
                let a = b.node("a");
                let branch = b.voltage(a, GROUND, Source::Pwl(pwl.clone()));
                b.device(Box::new(TabulatedPassive::capacitor(
                    [a, GROUND],
                    300.,
                    &[0., 0.5, 1.],
                    &[300.],
                    &[0., 0.5e-9, 2e-9],
                )?));
                let mut sim = Simulator::new(
                    b.build()?,
                    Config {
                        method,
                        osdi_workers,
                        initial_step: 1e-7,
                        max_step: 1e-7,
                        ..Default::default()
                    },
                    vec![],
                    true,
                )?;
                let mut step = sim.step(1e-6)?.0;
                while step.end < 0.5e-6 - 1e-19 {
                    step = sim.step(1e-6)?.0;
                }
                assert!((step.end - 0.5e-6).abs() < 1e-19, "{method:?} {}", step.end);
                assert!((step.last[branch.0] - incoming).abs() < 1e-14);
                assert!((sim.accepted_charge()[a.0] - 0.5e-9).abs() < 1e-21);
                let current = sim.x[branch.0];
                assert!(
                    (current - outgoing).abs() < 1e-14,
                    "{method:?} {pwl:?} {current}"
                );
                assert!((sim.accepted_qdot()[a.0] + outgoing).abs() < 1e-14);
                let next = sim.step(1e-6)?.0;
                assert_eq!(next.method, Method::BackwardEuler);
                assert_eq!(next.first[branch.0].to_bits(), current.to_bits());
                Ok((current.to_bits(), step.end.to_bits(), sim.trajectory_hash))
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn spice_trap_lands_on_current_driven_charge_knee() -> Result<()> {
        check_charge_knee(Method::SpiceTrap, false)
    }

    #[test]
    fn coupled_charge_skips_linear_plates_but_tracks_device_motion() -> Result<()> {
        use crate::{CircuitBuilder, NonlinearCapacitor};
        let mut b = CircuitBuilder::new();
        let [p, n, a, z] = ["p", "n", "a", "z"].map(|name| b.node(name));
        b.capacitor(p, n, 1e-9);
        b.nonlinear_capacitor(NonlinearCapacitor::new(a, z, 1e-9, 1e-10));
        let c = b.build()?;
        let first = c.initial();
        let mut last = first.clone();
        last[n.0] = 1.;
        last[z.0] = 1.;
        assert!(c.differential(p.0));
        // Both storage laws feed through only from the moving opposite plate.
        assert!(!c.device_storage(p.0));
        assert!(c.coupled_charge(p.0, &first, &last));
        assert!(!c.coupled_charge(n.0, &first, &last));
        assert!(c.coupled_charge(a.0, &first, &last));
        assert!(!c.coupled_charge(z.0, &first, &last));
        Ok(())
    }

    #[test]
    fn unrelated_storage_does_not_mask_charge_knee() -> Result<()> {
        for method in [Method::SpiceTrap, Method::Gear2] {
            check_charge_knee(method, true)?;
        }
        Ok(())
    }

    fn check_charge_knee(method: Method, extra_cap: bool) -> Result<()> {
        use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.current(GROUND, a, Source::Dc(1e-3));
        b.device(Box::new(TabulatedPassive::capacitor(
            [a, GROUND],
            300.,
            &[0., 0.5, 1.],
            &[300.],
            &[0., 0.5e-9, 50.5e-9],
        )?));
        if extra_cap {
            let rail = b.node("rail");
            b.voltage(rail, GROUND, Source::Dc(1.));
            b.capacitor(rail, GROUND, 10e-6);
            b.ic(rail, 1.);
        }
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                initial_step: 1e-6,
                max_step: 1e-6,
                adaptive: true,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
            let knee = sim.step(1e-6)?.0;
            assert!((knee.end - 0.5e-6).abs() < 1e-18, "{}", knee.end);
            assert!((knee.last[a.0] - 0.5).abs() < 1e-12);
            assert_eq!(sim.step(1e-6)?.0.method, Method::BackwardEuler);
            sim.advance(1e-6)?;
            assert!((sim.voltage(a) - 0.505).abs() < 1e-12);
            Ok((knee.end.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn floating_capacitor_history_preserves_dc_common_mode() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let nodes = ["a", "b", "c"].map(|name| b.node(name));
        let dc = [1., 0., 0.1];
        let r = 2_f64.powi(30);
        for (node, v) in nodes.into_iter().zip(dc) {
            b.resistor(node, GROUND, r);
            b.current(GROUND, node, Source::Dc(v / r));
        }
        for pair in nodes.windows(2) {
            b.capacitor(pair[0], pair[1], 2_f64.powi(-20));
        }
        let c = b.build()?;
        let h = 2_f64.powi(-40);
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                osdi_workers,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            assert_eq!(nodes.map(|n| sim.voltage(n)), dc);
            sim.advance(h)?;
            assert_eq!(sim.stats.accepted, 1);
            let x = nodes.map(|n| sim.voltage(n));
            for (v, expected) in x.into_iter().zip(dc) {
                assert!((v - expected).abs() < 1e-12, "{x:?}");
            }
            Ok(x.map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn floating_kcl_keeps_external_noise_current_once() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let h = 2_f64.powi(-30);
        // Both circuits draw the same noise samples. The capacitor can
        // change differential voltage but cannot change the sum.
        let run = |method, noise_fmax, cap, osdi_workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let z = b.node("z");
            b.resistor(a, GROUND, 1024.);
            b.resistor(z, GROUND, 1024.);
            if cap {
                b.capacitor(a, z, 1e-9);
            }
            let config = Config {
                method,
                noise_fmax,
                white_noise_seed: Some(173),
                osdi_workers,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
            sim.advance(h)?;
            Ok(sim.voltage(a) + sim.voltage(z))
        };
        for (method, clock) in [
            (Method::SpiceTrap, None),
            (Method::Trapezoidal, Some(0.25 / h)),
        ] {
            let expected = run(method, clock, false, 1)?;
            assert_ne!(expected, 0.);
            let actual = run(method, clock, true, 1)?;
            assert!(
                (actual - expected).abs() < 1e-12 * expected.abs(),
                "{actual} vs {expected}"
            );
            assert_eq!(actual.to_bits(), run(method, clock, true, 20)?.to_bits());
        }
        Ok(())
    }

    #[test]
    fn ic_release_settles_controlled_switch_before_dense_step() -> Result<()> {
        let deck = crate::parse_spice_str(
            "clamp release
Vin in 0 1
Rg g 0 1k
S1 in out g 0 sw
.model sw SW(Ron=1 Roff=1meg Vt=0.5 Vh=0)
Rload out 0 1k
.ic v(g)=1
.tran 1n 1n",
            None,
        )?;
        let c = unsafe { deck.build_circuit()? };
        let gate = c.node("g").unwrap();
        let out = c.node("out").unwrap();
        for adaptive in [false, true] {
            let run = |osdi_workers| -> Result<_> {
                let config = Config {
                    method: Method::SpiceTrap,
                    adaptive,
                    osdi_workers,
                    initial_step: 1e-9,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
                assert_eq!(sim.voltage(gate), 1.);
                assert!((sim.voltage(out) - 1000. / 1001.).abs() < 1e-12);
                let step = sim.step(1e-9)?.0;
                for x in [&step.first[..], &step.stage, &step.last] {
                    assert!(x[gate.0].abs() < 1e-12);
                    assert!((x[out.0] - 1. / 1001.).abs() < 1e-12, "{x:?}");
                }
                assert!(!sim.circuit.switches[0].on);
                Ok((sim.trajectory_hash, step.first[out.0].to_bits()))
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    fn switched_discharge(min_step: f64, osdi_workers: usize) -> Result<(Simulator, Node)> {
        use crate::{CircuitBuilder, Switch, GROUND};
        let mut b = CircuitBuilder::new();
        let node = b.node("cap");
        b.ic(node, 1.);
        b.capacitor(node, GROUND, 1e-12);
        let sw = b.switch(Switch {
            p: node,
            n: GROUND,
            control: None,
            ron: 1.,
            roff: 1e12,
            threshold: 0.,
            hysteresis: 0.,
            on: false,
        });
        let config = Config {
            method: Method::SpiceTrap,
            min_step,
            initial_step: 1e-9,
            max_step: 1e-9,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
        sim.advance(1e-9)?;
        sim.circuit.switch_mut(sw).on = true;
        sim.jump()?;
        Ok((sim, node))
    }

    #[test]
    fn ideal_branch_switch_transfers_only_the_released_charge_at_floor() -> Result<()> {
        let run = |osdi_workers| -> Result<_> {
            let c = crate::parse_netlist(
                "Vctl ctl 0 PWL(0 0 1n 1)
R1 ctl cap 1k
C1 cap 0 1p
S1 cap 0 ctl 0 0 1meg 0.5 0
.options switch=branch, klu",
            )?;
            let cap = c.node("cap").unwrap();
            let ctl = c.node("ctl").unwrap();
            let branch = c.branch("s1").unwrap();
            let config = Config {
                method: Method::SpiceTrap,
                max_step: 1e-11,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            while !sim.circuit.switches[0].on {
                sim.step(2e-9)?;
            }
            let jump = sim.voltage(branch);
            let step = sim.step(2e-9)?.0;
            assert!(jump > 1e10);
            assert_eq!(step.method, Method::BackwardEuler);
            let out =
                |u| step.node_at(branch, u) + (step.node_at(cap, u) - step.node_at(ctl, u)) / 1e3;
            let integrated = (step.end - step.start) * (out(0.) + 4. * out(0.5) + out(1.)) / 6.;
            let released = 1e-12 * (step.first[cap.0] - step.last[cap.0]);
            assert!(released > 1e-13);
            assert!((integrated - released).abs() < 1e-10 * released);
            sim.advance(2e-9)?;
            assert!((sim.voltage(branch) - 1e-3).abs() < 1e-8);
            Ok((sim.trajectory_hash, jump.to_bits(), integrated.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn switched_discharge_rejects_unresolved_euler_chord_at_floor() -> Result<()> {
        let run = |workers| -> Result<_> {
            let (mut sim, node) = switched_discharge(4e-12, workers)?;
            let state = |s: &Simulator| {
                (
                    s.time.to_bits(),
                    s.voltage(node).to_bits(),
                    s.stats.accepted,
                    s.trajectory_hash,
                )
            };
            let before = state(&sim);
            // Trap would reverse the current. Euler ends at 0.2 V, but its
            // chord carries 2.4 pC while the capacitor releases only 0.8 pC.
            let err = sim.step(2e-9).unwrap_err().to_string();
            assert!(err.contains("LTE tolerance at minimum"), "{err}");
            assert_eq!(state(&sim), before);
            Ok((err, before))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn rejected_stages_reuse_solution_and_residual_buffers() -> Result<()> {
        for backend in [Backend::Auto, Backend::Sparse] {
            let (mut sim, _) = switched_discharge(1e-21, 1)?;
            sim.config.backend = backend;
            sim.config.method = Method::TrBdf2;
            // Oversized, poisoned buffers distinguish reuse from a fresh
            // allocation and catch reads of the previous attempt's values.
            let stage = vec![f64::NAN; 37];
            let last = vec![f64::NAN; 41];
            sim.scratch.residual.r = vec![f64::NAN; 43];
            let buffers = [
                stage.as_ptr(),
                last.as_ptr(),
                sim.scratch.residual.r.as_ptr(),
            ];
            sim.scratch
                .recycle_trial(&sim.circuit, &sim.config, stage, last);
            for h in [1e-9, 1e-10, 1e-11] {
                let trial = sim
                    .trial(sim.time + h, Method::TrBdf2, false, true, &[])
                    .map_err(|e| e.cause)?;
                assert!(trial.lte_failure.is_some());
                let residual = &sim.scratch.residual.r;
                assert_eq!(
                    [trial.stage.as_ptr(), trial.last.as_ptr(), residual.as_ptr()],
                    buffers
                );
                assert!(trial.stage.capacity() >= 37 && trial.last.capacity() >= 41);
                assert!(residual.capacity() >= 43);
                for values in [&trial.stage, &trial.last, residual] {
                    assert_eq!(values.len(), sim.x.len());
                    assert!(values.iter().all(|v| v.is_finite()));
                }
                sim.scratch
                    .recycle_trial(&sim.circuit, &sim.config, trial.stage, trial.last);
            }
            let (accepted, _) = sim.step(2e-9)?;
            assert!(sim.stats.lte_rejected >= 2);
            assert_eq!(accepted.stage.as_ptr(), buffers[0]);
            assert!(accepted.stage.capacity() >= 37);
            assert_eq!(sim.scratch.residual.r.as_ptr(), buffers[2]);
        }
        Ok(())
    }

    #[test]
    fn stiff_switch_parallel_retries_replay_bit_exactly() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let mut b = CircuitBuilder::new();
        // Put the fast pole in the partial LTE chunk.
        let slow: Vec<_> = (0..CHUNK_ROWS).map(|_| b.private_node()).collect();
        let cap = b.node("cap");
        for p in slow {
            b.resistor(p, cap, 1e6);
            b.capacitor(p, GROUND, 1e-3);
            b.ic(p, 1.);
        }
        check_switch_retries(b, cap, Method::TrBdf2, 0xb77f_09a2_dcb2_acb6)
    }

    #[test]
    fn rejected_limiter_image_reuses_both_slots_and_preserves_pinned_state() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::with_mock_model("limiter")?;
        let pin = b.node("pin");
        b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.), (8., 0.001)]));
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        let config = Config {
            method: Method::SpiceTrap,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        assert!(sim.circuit.pure_osdi_transient());
        sim.step(8.)?;
        let mark = sim.snapshot()?;
        let state = |s: &Simulator| s.accepted_osdi_states(0).unwrap()[0].to_bits();
        let pinned = state(&sim);
        sim.step(8.)?;
        let accepted = state(&sim);
        assert_ne!(pinned, accepted);
        let slots = |image: &NativeImage| (image.as_ptr(), image[0].1.state_values().as_ptr());
        let original = slots(sim.accepted.native.as_ref().unwrap());
        {
            let transaction = sim.circuit.native_transaction().unwrap();
            let _guard = transaction.lock().unwrap();
            let mut rejected = None;
            for end in [3., 2.5, 2.25] {
                sim.trial(end, Method::SpiceTrap, false, false, &[])
                    .map_err(|e| e.diagnose(&sim.circuit))?;
                let trial = slots(sim.scratch.endpoint.native.as_ref().unwrap());
                assert_eq!(*rejected.get_or_insert(trial), trial);
                let discarded = sim.scratch.endpoint.native.take().is_some();
                sim.restore_retry(discarded)?;
                assert_eq!(slots(sim.accepted.native.as_ref().unwrap()), original);
                assert_eq!(state(&sim), accepted);
            }
        }
        sim.restore(&mark)?;
        assert_eq!(state(&sim), pinned);
        sim.step(8.)?;
        assert_eq!(state(&sim), accepted);
        Ok(())
    }

    #[test]
    fn stiff_switch_stateful_retries_replay_bit_exactly() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
        let gate = b.node("gate");
        let drain = b.node("drain");
        b.ic(drain, 0.1);
        b.resistor(drain, GROUND, 10.);
        b.add_osdi_instance(
            "mos4",
            &[],
            &[],
            &[("rd".into(), 0.), ("stateful_mode".into(), 1.)],
            &[drain, gate, GROUND, GROUND],
            27.,
        )?;
        check_switch_retries(b, gate, Method::BackwardEuler, 0xa147_3cd8_8f2a_390f)
    }

    fn check_switch_retries(
        mut b: crate::CircuitBuilder,
        cap: Node,
        method: Method,
        expected_hash: u64,
    ) -> Result<()> {
        use crate::{Switch, GROUND};
        b.ic(cap, 1.);
        b.capacitor(cap, GROUND, 1e-3);
        let sw = b.switch(Switch {
            p: cap,
            n: GROUND,
            control: None,
            ron: 1.,
            roff: 1e12,
            threshold: 0.,
            hysteresis: 0.,
            on: false,
        });
        let circuit = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
            sim.circuit.switch_mut(sw).on = true;
            sim.jump()?;
            let mark = sim.snapshot()?;
            let trace = |sim: &mut Simulator| -> Result<_> {
                let mut bits = Vec::new();
                for i in 0..6 {
                    let (step, _) = sim.step(1.)?;
                    if i == 0 {
                        assert!(sim.stats.lte_rejected >= 2);
                    }
                    bits.extend([
                        step.end.to_bits(),
                        sim.stats.rejected,
                        sim.scratch.accepted_lte.to_bits(),
                        sim.controller.next_h.to_bits(),
                    ]);
                    for field in [
                        &step.stage[..],
                        &step.last,
                        sim.accepted_charge(),
                        sim.accepted_qdot(),
                        sim.accepted_osdi_states(0).unwrap_or_default(),
                    ] {
                        bits.extend(field.iter().map(|x| x.to_bits()));
                    }
                }
                // Digest of accepted times and MNA states before buffer reuse.
                assert_eq!(sim.trajectory_hash, expected_hash);
                Ok(bits)
            };
            let original = trace(&mut sim)?;
            sim.restore(&mark)?;
            assert!(original == trace(&mut sim)?);
            Ok(original)
        };
        assert!(run(1)? == run(20)?);
        Ok(())
    }

    #[test]
    fn rejected_chord_reuses_storage_and_replays_from_immutable_marks() -> Result<()> {
        let run = |workers| -> Result<_> {
            let (mut sim, _) = switched_discharge(2e-12, workers)?;
            let before = sim.snapshot()?;
            let trace = |sim: &mut Simulator| -> Result<_> {
                // Excess capacity distinguishes actual reuse from a fresh
                // vector that happened to receive the same allocator address.
                sim.scratch.chord = vec![f64::NAN; 37];
                let ptr = sim.scratch.chord.as_ptr();
                let (step, _) = sim.step(2e-9)?;
                assert!(sim.stats.lte_rejected > before.stats.lte_rejected);
                assert_eq!(step.stage.as_ptr(), ptr);
                assert!(step.stage.capacity() >= 37);
                assert_eq!(step.stage.len(), step.last.len());
                assert!(step.stage.iter().all(|x| x.is_finite()));
                assert_eq!(sim.scratch.chord.capacity(), 0);

                let mark = sim.snapshot()?;
                assert!(Arc::ptr_eq(&mark.q, mark.truncation.as_ref().unwrap()));
                let mut bits = vec![
                    step.end.to_bits(),
                    sim.controller.next_h.to_bits(),
                    sim.stats.rejected,
                    sim.trajectory_hash,
                ];
                for field in [&step.stage[..], &mark.x, &mark.q, &mark.qdot] {
                    bits.extend(field.iter().map(|v| v.to_bits()));
                }
                let cp = sim.checkpoint(&[])?;
                sim.advance(2e-9)?;
                let hash = sim.trajectory_hash;
                sim.resume(&cp)?;
                assert!(Arc::ptr_eq(&sim.accepted.q, &mark.q));
                sim.advance(2e-9)?;
                assert_eq!(sim.trajectory_hash, hash);
                bits.push(hash);
                Ok(bits)
            };
            let original = trace(&mut sim)?;
            sim.restore(&before)?;
            assert_eq!(trace(&mut sim)?, original);
            Ok(original)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn switched_discharge_faster_than_min_step_rejects_coarse_chord() -> Result<()> {
        let run = |osdi_workers| -> Result<_> {
            let (mut sim, node) = switched_discharge(2e-12, osdi_workers)?;
            let step = sim.step(2e-9)?.0;
            let (left, right) = (step.first[node.0], step.last[node.0]);
            let stored = 1e-12 * (left - right);
            let integrated = 0.5 * (left + right) * (step.end - step.start);
            assert!(
                (integrated - stored).abs() < 1e-12 * stored,
                "{integrated:e} vs {stored:e}"
            );
            assert_eq!(step.end, step.start + 2e-12);
            assert!(sim.stats.lte_rejected > 0);
            sim.advance(2e-9)?;
            assert!(sim.voltage(node).abs() < 1e-8);
            Ok((sim.trajectory_hash, integrated.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn initial_switch_uses_solved_control_current() -> Result<()> {
        use crate::{CircuitBuilder, Source, Switch, GROUND};
        for dc in [false, true] {
            for on in [false, true] {
                let mut b = CircuitBuilder::new();
                let sense = b.node("sense");
                let out = b.node("out");
                let control = b.voltage(sense, GROUND, Source::Dc(0.));
                // Zero lies beyond the opposite threshold in either case.
                let threshold = if on { 1e-3 } else { -1e-3 };
                b.current(GROUND, sense, Source::Dc(threshold));
                b.current(GROUND, out, Source::Dc(1e-6));
                b.switch(Switch {
                    p: out,
                    n: GROUND,
                    control: Some((control, GROUND)),
                    ron: 10.,
                    roff: 1e6,
                    threshold,
                    hysteresis: 1e-4,
                    on,
                });
                let sim = Simulator::new(b.build()?, Config::default(), vec![], dc)?;
                assert!((sim.voltage(control) - threshold).abs() < 1e-15);
                assert!((sim.voltage(out) - if on { 1e-5 } else { 1. }).abs() < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn coarse_print_grid_samples_short_exp_pulse() -> Result<()> {
        let c = crate::parse_netlist("V1 a 0 EXP(0 1 980n 1n 1020n 1n)\nR1 a 0 1k")?;
        let a = c.node("a").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                initial_step: 2.5e-9,
                max_step: 250e-9,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            // Evaluate the dense output without forcing a step at the print time.
            loop {
                let step = sim.step(2e-6)?.0;
                if step.end >= 1e-6 {
                    let u = (1e-6 - step.start) / (step.end - step.start);
                    let sample = step.node_at(a, u);
                    assert!((sample - (1. - (-20_f64).exp())).abs() < 1e-6, "{sample}");
                    return Ok((sample.to_bits(), sim.trajectory_hash));
                }
            }
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn exp_limits_follow_active_edges_across_quiet_intervals() -> Result<()> {
        let deck = crate::parse_spice_str(
            "edges\nV1 a 0 EXP(0 1 1 1m 5 10u)\nI2 0 b EXP(0 1 1 100u 9 1m)\nR2 b 0 1\nV3 c 0 EXP(0 1 1 1p 1 1p)\n.tran 1 10", None)?;
        let circuit = unsafe { deck.build_circuit()? };
        assert_eq!(circuit.max_source_frequency(), 0.);
        let mut sim = Simulator::new(
            circuit,
            Config {
                initial_step: 1.,
                max_step: 1.,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        for (delay, tau) in [(1., 100e-6), (5., 10e-6), (9., 1e-3)] {
            sim.advance(delay)?;
            assert_eq!(sim.time, delay);
            let step = sim.step(10.)?.0;
            assert_eq!(step.end, delay + tau / 20.);
        }
        sim.advance(10.)?;
        assert!(sim.stats.accepted < 600, "{}", sim.stats.accepted);
        Ok(())
    }

    #[test]
    fn separate_sidewall_diffusion_marks_the_intrinsic_storage_row() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 a 0 0.6\nD1 a 0 dm area=0 pj=1\n.model dm D(level=3 rs=1 rsw=4 is=0 jsw=1e-14 tt=10n)",
        )?;
        let a = c.node("a").unwrap();
        assert!(!c.diffusion_row(a.0));
        // The open bottom junction still has a structural charge entry.
        // Only the conducting sidewall stores charge at this bias.
        let x = c.dc(0., &Backend::Sparse)?;
        let q = c.charges(&x)?;
        let storage: Vec<_> = (0..c.physical_unknowns()).filter(|&i| q[i] != 0.).collect();
        assert_eq!(storage.len(), 1);
        assert!(c.diffusion_row(storage[0]));
        Ok(())
    }

    #[test]
    fn mx_trap_caps_growth_and_interpolates_only_the_retry_bias() -> Result<()> {
        let mut b = crate::CircuitBuilder::with_mock_model("time_charge")?;
        let p = b.node("p");
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, crate::GROUND], 27.)?;
        let circuit = b.build()?;
        let run = |osdi_workers, target| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                step_ladder: true,
                osdi_workers,
                errpreset: ErrPreset::Liberal,
                rtol: 2.5e-4,
                trtol: Some(1.),
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
            sim.advance(2.)?;
            // Cubic charge starts at t=2. Tune the first nonzero DD3 score
            // to exercise either side of acceptance with the same history.
            let trial = sim
                .trial(3., Method::SpiceTrap, false, true, &[])
                .map_err(|e| e.cause)?;
            sim.config.trtol = Some(trial.error / target);
            let step = sim.step(3.)?.0;
            assert_eq!(sim.stats.rejection_reasons.newton, 0);
            if target > 1. / 0.9_f64.powi(2) {
                assert_eq!(sim.stats.lte_rejected, 1);
                let bias = (step.end - step.start) * trial.last[p.0];
                assert_ne!(bias, 0.);
                assert_eq!(sim.scratch.bias[p.0], bias);
                assert_ne!(sim.voltage(p), bias);
            } else {
                assert_eq!(sim.stats.rejected, 0);
                assert!(sim.controller.next_h < 1.);
                assert_eq!(sim.controller.next_h, (0.8 / sim.stats.last_lte).cbrt());
            }
            Ok(sim.trajectory_hash)
        };
        for target in [0.95, 1.3] {
            let reference = run(1, target)?;
            for workers in [12, 20] {
                assert_eq!(run(workers, target)?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn mx_predictor_clips_switching_rows_and_limits_junctions() -> Result<()> {
        let mut b = crate::CircuitBuilder::with_mock_resistor()?;
        let [p, n] = ["p", "n"].map(|name| b.node(name));
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, n], 27.)?;
        b.resistor(n, crate::GROUND, 1.);
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            rtol: 2.5e-4,
            ..Default::default()
        };
        let sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mut pred = Vec::new();
        for sign in [-1., 1.] {
            let recent = [-0.5, -sign * 0.03125];
            assert!(sim.quadratic_predictor([&[0.; 2], &recent, &recent], 1., 1., 1., &mut pred));
            assert!((pred[0] - pred[1]).abs() <= 0.2 + f64::EPSILON);
            if sign > 0. {
                assert_eq!(pred, [0.2, 0.046875]);
            }
        }
        Ok(())
    }

    #[test]
    fn mx_fused_history_and_midpoint_match_scalar_bits() -> Result<()> {
        let mut b = crate::CircuitBuilder::with_mock_resistor()?;
        let pins = ["a", "b", "c", "d", "e"].map(|name| b.node(name));
        b.add_osdi_instance("resistor", &[], &[], &[], &pins[..2], 27.)?;
        for p in pins {
            b.resistor(p, crate::GROUND, 1.);
            b.capacitor(p, crate::GROUND, 1.);
            b.ic(p, 1.);
        }
        b.capacitor(pins[0], pins[1], 0.1);
        let mut c = b.build()?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 1.,
        }));
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 0.3,
            min_step: 0.3,
            max_step: 0.3,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        sim.step(0.3)?;
        sim.step(0.6)?;
        sim.config.min_step = 1e-12;
        sim.config.max_step = 1.;
        let old = &sim.controller.previous.clone().unwrap();
        let last = [0.75, 0.15, 0.5, -0., 0.6];
        let q = [1., -0., 0., 0.2, -0.3];
        let rate = [-0.1, -0., 2., 0.9, -0.1];
        let algebraic = [false, true, true, false, false];
        let mut history = Vec::new();
        let mut guess = Vec::new();
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for dt in [0.37, 0.71] {
            let mut reference = Vec::new();
            sim.predict(old, dt, &mut reference);
            let k = sim.prepare_mx_trap(old, dt, &q, &rate, &algebraic, (&mut history, &mut guess));
            assert_eq!(bits(&guess), bits(&reference));
            for i in 0..q.len() {
                let expected = if i == 2 { 0. } else { k * q[i] + rate[i] };
                assert_eq!(history[i].to_bits(), expected.to_bits());
            }
            sim.prepare_mx_gear(old, dt, &q, (&mut history, &mut guess));
            assert_eq!(bits(&guess), bits(&reference));
            let (k, back) = gear_coefficients(dt, sim.time - old.time);
            for i in 0..q.len() {
                assert_eq!(
                    history[i].to_bits(),
                    (k * q[i] + back * (q[i] - old.q[i])).to_bits()
                );
            }
            for method in [Method::SpiceTrap, Method::Gear2] {
                let mx = sim.circuit.reduced_preset;
                let mut run = |preset| {
                    sim.circuit.set_reduced_preset(preset);
                    let other = &sim;
                    let mut plan = RingingRows::new(&other.circuit, other.config.atol, 5);
                    let mut mid = [0.; 5];
                    other.correct_midpoint(
                        method,
                        old,
                        dt,
                        [&sim.x, &last],
                        [&rate, &q],
                        (&mut mid, Some(&mut plan)),
                    );
                    (bits(&mid), plan.candidates)
                };
                assert_eq!(run(None), run(mx));
            }
        }
        Ok(())
    }

    #[test]
    fn mx_predicted_gear_replays_checkpointed_decay() -> Result<()> {
        let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 3.,
        }));
        let mut reference = None;
        for osdi_workers in [1, 12, 20] {
            let cfg = Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                errpreset: ErrPreset::Liberal,
                initial_step: 1.5,
                min_step: 1.5,
                max_step: 1.5,
                rtol: 2.5e-4,
                trtol: Some(1e6),
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], false)?;
            sim.step(1.5)?;
            assert_eq!(sim.step(3.)?.0.method, Method::SpiceTrap);
            sim.config.min_step = 1e-12;
            sim.config.max_step = 3.;
            sim.controller.next_h = 3.;
            // h_next / (2 tau) = 1.5, with fresh total charge and rate.
            assert!(sim.predict_gear(6., &mut None, 1.3));
            assert!(!sim.predict_gear(6., &mut None, 1.6));
            assert!(!sim.predict_gear(6., &mut None, 0.));
            let mark = sim.snapshot()?;
            let cp = sim.checkpoint(&[])?;
            let mut disk = Vec::new();
            sim.save_analog(&mut disk)?;
            for pass in 0..4 {
                match pass {
                    1 => sim.restore(&mark)?,
                    2 => sim.resume(&cp)?,
                    3 => sim.restart_analog(&disk[..])?,
                    _ => {}
                }
                let mut timings = crate::profiling::StageTimings::default();
                let predicted = sim.ringing_profile().predicted_gear;
                let step = timings.measure(|| sim.step(6.))?.0;
                assert_eq!(step.method, Method::Gear2);
                assert_eq!(sim.ringing_profile().predicted_gear - predicted, 0);
                let bits = (sim.time.to_bits(), sim.x[0].to_bits(), sim.trajectory_hash);
                assert_eq!(*reference.get_or_insert(bits), bits);
            }
        }
        Ok(())
    }

    #[test]
    fn mx_smooth_charge_and_pi_replay_with_full_history() -> Result<()> {
        let c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
        let mut reference = None;
        for osdi_workers in [1, 12, 20] {
            let cfg = Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                errpreset: ErrPreset::Liberal,
                initial_step: 0.125,
                min_step: 0.125,
                max_step: 0.125,
                rtol: 2.5e-4,
                trtol: Some(1e6),
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], false)?;
            sim.advance(0.25)?;
            sim.config.min_step = 1e-12;
            sim.config.max_step = 0.5;
            sim.controller.previous_error = 0.1;
            sim.circuit
                .set_reduced_preset(Some(crate::ReducedPreset::Ax));
            let baseline = sim
                .trial(0.375, Method::SpiceTrap, false, true, &[])
                .map_err(|e| e.cause)?;
            assert!(!baseline.smooth_mx && baseline.error > 0.);
            sim.config.trtol = Some(1e6 * baseline.error / 0.25);
            sim.circuit
                .set_reduced_preset(Some(crate::ReducedPreset::Mx {
                    reference_max_step: 0.5,
                }));
            let mut disk = Vec::new();
            sim.save_analog(&mut disk)?;
            for replay in [false, true] {
                if replay {
                    sim.restart_analog(&disk[..])?;
                }
                let step = sim.step(0.375)?.0;
                assert_eq!(step.method, Method::SpiceTrap);
                let err = sim.stats.last_lte;
                assert!((err - 0.25).abs() < 1e-12);
                let growth = 0.9 / err.cbrt();
                assert_eq!(
                    sim.controller.next_h,
                    0.125 * growth.min(2.).min((0.8 / err).cbrt())
                );
                let bits = (
                    sim.controller.next_h.to_bits(),
                    sim.x[0].to_bits(),
                    sim.trajectory_hash,
                );
                assert_eq!(*reference.get_or_insert(bits), bits);
            }
        }
        Ok(())
    }

    #[test]
    fn mx_gear_matches_dd3_at_variable_spacing() {
        for (trtol, ratio) in [(None, 7.), (Some(2.), 1.)] {
            for r in [0.5, 1., 2.] {
                let strict_err = 0.85 / (12. * ratio * 0.6 * (0.6 + r));
                let spice_err = 0.85 * 3. / (4. * 0.6 * (0.6 + r));
                assert!((mx_gear_ratio(strict_err, r, trtol, false) - 0.6).abs() < 1e-15);
                assert!((mx_gear_ratio(spice_err, r, trtol, true) - 0.6).abs() < 1e-15);
            }
            for spice in [false, true] {
                assert_eq!(mx_gear_ratio(0., 1., trtol, spice), 1.);
                assert_eq!(mx_gear_ratio(3., 1., trtol, spice), 0.25);
            }
            assert_eq!(mx_gear_ratio(1., 1., trtol, false), 0.25);
        }
    }

    #[test]
    fn mx_configured_gear_policy() -> Result<()> {
        for key in [
            "ZAMS_MX_CAL_GEAR",
            "ZAMS_MX_GEAR_FAST_PI",
            "ZAMS_MX_GEAR_FUSED",
        ] {
            assert!(zams_api::ZamsEnv::parse([(key, "1")]).is_err());
        }
        let mx = Some(crate::ReducedPreset::Mx {
            reference_max_step: 0.25,
        });
        let cfg = Config {
            method: Method::Gear2,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            rtol: 2.5e-4,
            initial_step: 0.001,
            max_step: 0.25,
            ..Default::default()
        };
        // Pre-experiment hashes cover every accepted time and state bit
        // through eight steps, including the first nonuniform DD3 stencils.
        use Method::{Gear2, SpiceTrap};
        let ax = Some(crate::ReducedPreset::Ax);
        for (method, preset, trajectory, params) in [
            (Gear2, None, 0x3a0ded0a093de90c, 0x4522044ee7ca06cd),
            (Gear2, ax, 0x4da6aa7f5eee3526, 0xd524ae956c8252c6),
            (Gear2, mx, 0x4da6aa7f5eee3526, 0xd524ae956c8252c6),
            (SpiceTrap, None, 0xd8c3f707a20183ff, 0xf3117930bfc6a97e),
            (SpiceTrap, ax, 0xd8c3f707a20183ff, 0xa2b3700d607c1da5),
            (SpiceTrap, mx, 0xd8c3f707a20183ff, 0xa2b3700d607c1da5),
        ] {
            let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
            c.set_reduced_preset(preset);
            let config = Config {
                method,
                reduced_newton: preset.is_some(),
                reduced_step_control: preset.is_some(),
                ..cfg.clone()
            };
            let mut sim = Simulator::new(c, config, vec![], false)?;
            for _ in 0..8 {
                sim.step(1.)?;
            }
            assert_eq!(sim.trajectory_hash, trajectory, "{method:?} {preset:?}");
            if sim.circuit.solver_policy()? == zams_api::SolverPolicy::default() {
                assert_eq!(sim.checkpoint(&[])?.static_params_hash(), params);
            }
        }

        let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
        c.set_reduced_preset(mx);
        let mut sim = Simulator::new(c, cfg.clone(), vec![], false)?;
        sim.step(1.)?;
        sim.step(1.)?;
        let end = sim.time + sim.controller.next_h;
        let trial = sim
            .trial(end, Method::Gear2, false, true, &[])
            .map_err(|e| e.cause)?;
        let mark = sim.snapshot()?;
        for target in [0.25, 0.75] {
            sim.restore(&mark)?;
            sim.config.trtol = Some(trial.error / target);
            sim.controller.previous_error = 0.1;
            let step = sim.step(1.)?.0;
            let err = sim.stats.last_lte;
            assert!((err - target).abs() < 1e-12);
            let growth = 0.9 / err.cbrt();
            assert_eq!(sim.controller.next_h, (step.end - step.start) * growth);
        }
        check_gear_retry(cfg)
    }

    fn check_gear_retry(mut cfg: Config) -> Result<()> {
        // Cubic charge starts at t=2. Reject the first full DD3 step and
        // check the one-shot Newton seed against the rejected voltage.
        let mut b = crate::CircuitBuilder::with_mock_model("time_charge")?;
        let p = b.node("p");
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, crate::GROUND], 27.)?;
        let mut c = b.build()?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 1.,
        }));
        cfg.initial_step = 1.;
        cfg.max_step = 1.;
        cfg.trtol = Some(1.);
        cfg.step_ladder = true;
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        sim.advance(2.)?;
        let trial = sim
            .trial(3., Method::Gear2, false, true, &[])
            .map_err(|e| e.cause)?;
        sim.config.trtol = Some(trial.error / 1.3);
        let step = sim.step(3.)?.0;
        assert_eq!(sim.stats.lte_rejected, 1);
        let h = step.end - step.start;
        let seed = h * trial.last[p.0];
        assert_ne!(seed, 0.);
        assert_eq!(sim.scratch.bias[p.0], 0.);
        assert!(sim.controller.next_h <= 1.25 * h);
        Ok(())
    }

    #[test]
    fn mx_spice_dd3_applies_only_to_temporary_gear() -> Result<()> {
        let c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1")?;
        let mut sim = Simulator::new(
            c,
            Config {
                reduced_newton: true,
                reduced_step_control: true,
                method: Method::SpiceTrap,
                errpreset: ErrPreset::Liberal,
                rtol: 2.5e-4,
                ..Default::default()
            },
            vec![],
            false,
        )?;
        let tol = HistoryTolerance::new(&sim.circuit, 0, Some(1.), &sim.config);
        let score = |sim: &Simulator| {
            sim.history_scorer(Method::Gear2, false, [1., 2., 1.])(0, [1., 0., 0., 0.], &tol).2
        };
        for trtol in [None, Some(2.)] {
            sim.config.trtol = trtol;
            sim.circuit
                .set_reduced_preset(Some(crate::ReducedPreset::Ax));
            let strict = score(&sim);
            assert!(strict > 0.);
            sim.circuit
                .set_reduced_preset(Some(crate::ReducedPreset::Mx {
                    reference_max_step: 4.,
                }));
            let penalty =
                if zams_api::ZamsEnv::from_env().unwrap().gear_lte == zams_api::GearLte::Spice {
                    9. * trtol.unwrap_or(7.) / trtol.unwrap_or(1.)
                } else {
                    1.
                };
            let temporary = score(&sim);
            assert!((temporary * penalty / strict - 1.).abs() < 1e-15);
            sim.config.method = Method::Gear2;
            assert_eq!(score(&sim).to_bits(), strict.to_bits());
            sim.config.method = Method::SpiceTrap;
        }
        Ok(())
    }

    #[test]
    fn mx_soft_arrival_requires_every_crossing_and_balanced_charge() -> Result<()> {
        // At h just above 2 RC, p crosses by less than a microvolt.
        // A faster second discharge must veto that exemption on either path.
        for overshoot in [false, true] {
            let r = if overshoot { 0.5 } else { 1. };
            let mut c = crate::parse_netlist(&format!(
                "R1 p 0 1\nC1 p 0 1\nR2 q 0 {r}\nC2 q 0 1\n.ic V(p)=300u V(q)=300u"
            ))?;
            c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
                reference_max_step: 3.,
            }));
            let cfg = Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                errpreset: ErrPreset::Liberal,
                initial_step: 2.02,
                min_step: 2.02,
                max_step: 2.02,
                atol: 1e-6,
                rtol: 2.5e-4,
                trtol: Some(1e6),
                ..Default::default()
            };
            let mut sim = Simulator::new(c, cfg, vec![], false)?;
            sim.step(2.02)?;
            sim.config.min_step = 1e-12;
            let trial = sim
                .trial(4.04, Method::SpiceTrap, false, true, &[])
                .map_err(|e| e.cause)?;
            let mut scratch = std::mem::take(&mut sim.scratch);
            let verdict = |s: &Simulator, scratch: &mut TrialScratch, err| {
                s.ringing(4.04, trial.method, &trial.last, err, true, scratch)
                    .map_err(|e| e.cause)
            };
            assert_eq!(verdict(&sim, &mut scratch, 0.75)?, Ringing::Retry);
            let mut timings = crate::profiling::StageTimings::default();
            let profiled = timings.measure(|| verdict(&sim, &mut scratch, 0.75))?;
            assert_eq!(profiled, Ringing::Retry);
            assert_eq!(
                scratch.ringing_profile.ring_arrivals,
                if overshoot {
                    [1, 0, 0, 1, 0]
                } else {
                    [2, 0, 0, 0, 0]
                }
            );
            assert_eq!(scratch.ringing_profile.ring_soft_damps, 0);
            assert!(verdict(&sim, &mut scratch, 0.75_f64.next_up())? == Ringing::Retry);
            sim.circuit.set_reduced_preset(None);
            assert!(verdict(&sim, &mut scratch, 0.)? == Ringing::Retry);
            sim.circuit
                .set_reduced_preset(Some(crate::ReducedPreset::Mx {
                    reference_max_step: 3.,
                }));
            scratch.endpoint.charge[1] += 1.;
            assert!(verdict(&sim, &mut scratch, 0.)? == Ringing::Retry);
        }
        Ok(())
    }

    #[test]
    fn mx_charge_multiplier_preserves_unscaled_ringing_and_extra_checks() -> Result<()> {
        let mut scratch = LteScratch::default();
        for (mult, extra, expected) in [(2., 0.25, 0.75), (2.5, 1.1, 1.1), (1., 0., 1.5)] {
            scratch.history_mult = Some(mult);
            let (peak, failure) = measure_lte(
                &mut scratch,
                1,
                1,
                |rows| rows.map(|i| (LteKind::Charge, i, 1.5)),
                std::iter::once((LteKind::Algebraic, 0, extra)),
                1.,
                true,
            )?;
            assert_eq!(peak, expected);
            assert_eq!(scratch.unscaled_peak, 1.5);
            assert_eq!(failure.is_some(), expected > 1.);
            assert!(scratch.history_mult.is_none());
        }
        Ok(())
    }

    #[test]
    fn mx_adaptive_trap_distinguishes_microvolt_ripple_and_discharge() -> Result<()> {
        for (initial, overshoot) in [("36u", false), ("1", true)] {
            let c = crate::parse_netlist(&format!("R1 p 0 1\nC1 p 0 1\n.ic V(p)={initial}"))?;
            let cfg = Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                errpreset: ErrPreset::Liberal,
                initial_step: 3.,
                min_step: 3.,
                max_step: 3.,
                atol: 6e-7,
                rtol: 2.5e-4,
                trtol: Some(1e6),
                ..Default::default()
            };
            let mut sim = Simulator::new(c, cfg, vec![], false)?;
            sim.step(3.)?;
            // Release the startup step constraint. Trap now crosses zero,
            // from +9 to -1.8 uV on the small signal.
            sim.config.min_step = 1e-12;
            if !overshoot {
                let trial = sim
                    .trial(6., Method::SpiceTrap, false, true, &[])
                    .map_err(|e| e.cause)?;
                let mut scratch = std::mem::take(&mut sim.scratch);
                for err in [0.9, 0.9_f64.next_up()] {
                    scratch.history.clear();
                    let verdict = sim
                        .ringing(6., trial.method, &trial.last, err, false, &mut scratch)
                        .map_err(|e| e.cause)?;
                    assert!(verdict == Ringing::Damp);
                    assert_eq!(scratch.history.is_empty(), err <= 0.9);
                    scratch.history.clear();
                    let direct = sim
                        .ringing(6., trial.method, &trial.last, err, true, &mut scratch)
                        .map_err(|e| e.cause)?;
                    assert!(
                        direct
                            == if err <= 0.9 {
                                Ringing::Damp
                            } else {
                                Ringing::Retry
                            }
                    );
                    assert!(scratch.history.is_empty());
                }
                sim.scratch = scratch;
            }
            let mut timings = crate::profiling::StageTimings::default();
            let step = timings.measure(|| sim.step(6.))?.0;
            let profile = sim.ringing_profile();
            assert_eq!(profile.suspects, 1);
            assert_eq!(profile.probe_pairs, 0);
            assert_eq!(profile.direct_retries, u64::from(overshoot));
            if overshoot {
                assert_eq!(profile.ring_significant_crossing, 1);
                assert!(profile.ring_retry_newton_iters > 0);
            }
            assert_eq!(profile.damps, u64::from(!overshoot));
            assert_eq!(step.method == Method::Gear2, overshoot);
            assert_eq!(sim.stats.rejection_reasons.ringing, u64::from(overshoot));
            assert_eq!(sim.controller.damping(), 1);
            assert_eq!(sim.step(9.)?.0.method, Method::Gear2);
            assert_eq!(sim.controller.damping(), 0);
            assert_eq!(sim.stats.damping_steps, 1 + u64::from(overshoot));
            assert_eq!(sim.stats.rejection_reasons.newton, 0);
        }
        Ok(())
    }

    #[test]
    fn mx_direct_crossing_requires_opposing_rates_and_counts_the_retry() -> Result<()> {
        let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 3.,
        }));
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 3.,
            min_step: 3.,
            max_step: 3.,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        sim.step(3.)?;
        sim.config.min_step = 1e-12;
        let trial = sim
            .trial(6., Method::SpiceTrap, false, true, &[])
            .map_err(|e| e.cause)?;
        let mut scratch = std::mem::take(&mut sim.scratch);
        // Make the preceding voltage increment positive, then cross zero
        // with two negative rates. Only a rate reversal warrants retry.
        let previous = sim.controller.previous.clone();
        sim.controller.previous.as_mut().unwrap().x = Arc::from([0.]);
        for (flow, expected) in [(0.1, Ringing::Quiet), (-0.1, Ringing::Retry)] {
            scratch.endpoint.flow[0] = flow;
            let verdict = sim
                .ringing(6., trial.method, &trial.last, 0.95, true, &mut scratch)
                .map_err(|e| e.cause)?;
            assert!(verdict == expected);
        }
        sim.controller.previous = previous;
        sim.scratch = scratch;
        assert_eq!(sim.step(6.)?.0.method, Method::Gear2);
        assert_eq!(sim.controller.damping(), 1);
        assert_eq!(sim.stats.damping_steps, 1);
        Ok(())
    }

    #[test]
    fn mx_trap_skips_refinement_only_with_lte_headroom_and_balanced_current() -> Result<()> {
        let c = crate::parse_netlist("I1 0 p 1\nR1 p 0 1\nC1 p 0 1\n.ic V(p)=1.1")?;
        let pin = c.node("p").unwrap();
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 3.,
            min_step: 3.,
            max_step: 3.,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        sim.step(3.)?;
        let trial = sim
            .trial(6., Method::SpiceTrap, false, true, &[])
            .map_err(|e| e.cause)?;
        let mut scratch = std::mem::take(&mut sim.scratch);
        let charge = scratch.endpoint.charge[pin.0];
        for (err, defect, refine) in [
            (0.5_f64.next_down(), 0., false),
            (0.5, 0., true),
            (0.1, 1., true),
        ] {
            // Only the half-step solves refill the history buffer.
            scratch.history.clear();
            scratch.endpoint.charge[pin.0] = charge + defect;
            let verdict = sim
                .ringing(6., trial.method, &trial.last, err, false, &mut scratch)
                .map_err(|e| e.cause)?;
            assert!(verdict == Ringing::Damp);
            assert_eq!(!scratch.history.is_empty(), refine);
        }
        Ok(())
    }

    #[test]
    fn mx_trap_damps_resolved_ripple_after_commit_and_retries_overshoot() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};

        let run = |osdi_workers, excursion: f64, overshoot| -> Result<_> {
            // A unit RC biased at 1 V. With h = 3, Euler leaves 1/4 of
            // the initial offset. Trap then multiplies it by -1/5 while
            // two half steps retain its sign. Isolate ringing from LTE.
            let mut b = CircuitBuilder::new();
            let pin = b.node("pin");
            b.current(GROUND, pin, Source::Dc(1.));
            b.resistor(pin, GROUND, 1.);
            b.capacitor(pin, GROUND, 1.);
            b.ic(pin, 1. + excursion);
            if overshoot {
                // A second row crosses zero and must override damping.
                let discharge = b.node("discharge");
                b.resistor(discharge, GROUND, 1.);
                b.capacitor(discharge, GROUND, 1.);
                b.ic(discharge, 1.);
            }
            let cfg = Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                errpreset: ErrPreset::Liberal,
                initial_step: 3.,
                min_step: 3.,
                max_step: 3.,
                rtol: 2.5e-4,
                trtol: Some(1e6),
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
            assert_eq!(sim.step(3.)?.0.method, Method::BackwardEuler);
            let step = sim.step(6.)?.0;
            if overshoot {
                assert_eq!(sim.stats.rejection_reasons.ringing, 1);
                assert_eq!(step.method, Method::Gear2);
                assert_eq!(sim.controller.damping(), 2);
                for remaining in (0..2).rev() {
                    assert_eq!(sim.step(12.)?.0.method, Method::Gear2);
                    assert_eq!(sim.controller.damping(), remaining);
                }
                assert_eq!(sim.stats.damping_steps, 3);
                assert_eq!(sim.stats.rejection_reasons.ringing, 1);
            } else {
                assert_eq!(sim.stats.rejected, 0);
                assert_eq!(step.method, Method::SpiceTrap);
                assert!((sim.voltage(pin) - (1. - excursion / 20.)).abs() < 1e-10);
                assert_eq!(sim.stats.damping_steps, 0);
                if excursion > 0.01 {
                    for remaining in (0..3).rev() {
                        assert_eq!(sim.step(15.)?.0.method, Method::Gear2);
                        assert_eq!(sim.controller.damping(), remaining);
                    }
                    assert_eq!(sim.stats.damping_steps, 3);
                } else {
                    assert_eq!(sim.controller.damping(), 0);
                }
            }
            Ok(sim.trajectory_hash)
        };
        for (excursion, overshoot) in [(0.001, false), (0.1, false), (0.1, true)] {
            let reference = run(1, excursion, overshoot)?;
            assert_eq!(run(12, excursion, overshoot)?, reference);
            assert_eq!(run(20, excursion, overshoot)?, reference);
        }
        Ok(())
    }

    #[test]
    fn trap_detects_diffusion_ripple_with_monotone_voltage() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 a 0 PWL(0 0.6 1u 0.6 2u 0.3)\nD1 a 0 dm\n.model dm D(IS=1e-14 TT=2u)",
        )?;
        let a = c.node("a").unwrap();
        let branch = c.branch("v1").unwrap();
        assert!(c.diffusion_row(a.0) && c.diffusion_branch(branch.0));
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 10e-9,
                max_step: 20e-9,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            sim.advance(1e-6)?;
            while sim.time < 2e-6 {
                let s = sim.step(2e-6)?.0;
                assert!(sim.accepted.qdot[a.0] < 0.);
                if s.method == Method::SpiceTrap {
                    let current = s.last[branch.0];
                    let tol = sim.circuit.current_tolerance() + sim.config.rtol * current.abs();
                    assert!(current <= s.first[branch.0] + tol, "{s:?}");
                }
                assert!(s.last[a.0] <= s.first[a.0]);
            }
            assert!(sim.stats.rejection_reasons.ringing > 0);
            let rows = &sim.scratch.ringing_rows.as_ref().unwrap().rows;
            assert!(rows.contains(&branch.0));
            Ok((sim.trajectory_hash, sim.stats.rejection_reasons.ringing))
        };
        let reference = run(1)?;
        assert_eq!(run(12)?, reference);
        assert_eq!(run(20)?, reference);
        Ok(())
    }

    #[test]
    fn trap_resolves_decay_after_an_unrelated_history_cut() -> Result<()> {
        // A corner on a disconnected source cuts the stencil in mid-decay.
        let c = crate::parse_netlist(
            "V1 spare 0 PWL(0 0 1u 0 2u 1)\nR1 p 0 1k\nC1 p 0 1n\n.ic V(p)=1",
        )?;
        let p = c.node("p").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 1e-6,
                max_step: 1e-6,
                osdi_workers,
                rtol: 1e-6,
                trtol: Some(1.),
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], false)?;
            sim.advance(1e-6)?;
            let coarse = sim
                .trial(1.5e-6, Method::SpiceTrap, false, true, &[])
                .map_err(|e| e.diagnose(&c))?;
            assert!(coarse.lte_failure.is_some());
            let step = sim.step(2e-6)?.0;
            assert_eq!(step.method, Method::BackwardEuler);
            assert!(step.end - step.start < 2e-9);
            sim.advance(2e-6)?;
            assert!(
                (sim.voltage(p) - (-2_f64).exp()).abs() < 1e-4,
                "v={}",
                sim.voltage(p)
            );
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn trap_rc_restart_uses_same_charge_scale_for_device_resistors() -> Result<()> {
        use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};

        // A resistive device can implement the same linear law as a
        // built-in resistor. The capacitor sees a slowing positive rate
        // as the input begins to fall, before the rate reverses.
        let run = |device: bool| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let vin = b.node("vin");
            let out = b.node("out");
            b.voltage(
                vin,
                GROUND,
                Source::Pwl(vec![(0., 0.), (10e-9, 1.), (100e-9, 1.), (110e-9, 0.)]),
            );
            for (pins, r) in [([vin, out], 1e3), ([out, GROUND], 2e3)] {
                if device {
                    b.device(Box::new(TabulatedPassive::resistor(
                        pins,
                        300.,
                        &[-1., 1.],
                        &[300.],
                        &[r, r],
                    )?));
                } else {
                    b.resistor(pins[0], pins[1], r);
                }
            }
            b.capacitor(out, GROUND, 50e-12);
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 2e-11,
                max_step: 1e-9,
                atol: 1e-6,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
            sim.advance(100e-9)?;
            let step = sim.step(110e-9)?.0;
            assert_eq!(step.method, Method::BackwardEuler);
            Ok(sim.controller.next_h)
        };
        let h = run(false)?;
        assert!((run(true)? - h).abs() < 1e-10 * h);
        Ok(())
    }

    #[test]
    fn voltage_corner_projects_through_series_dc_constraints() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 in 0 PWL(0 0 1u 1 2u 1)\nV2 mid in 0.25\nV3 mid plate 0\nC1 plate 0 1n",
        )?;
        let branch = c.branch("v1").unwrap();
        let plate = c.node("plate").unwrap();
        for method in [Method::TrBdf2, Method::SpiceTrap] {
            let run = |osdi_workers| -> Result<_> {
                let cfg = Config {
                    method,
                    osdi_workers,
                    initial_step: 1e-7,
                    max_step: 1e-7,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
                for (stop, current) in [(1e-6, -1e-3), (2e-6, 0.)] {
                    let v = sim.voltage(plate);
                    let step = sim.step(stop)?.0;
                    assert!((step.first[plate.0] - v).abs() < 1e-14);
                    assert!((step.first[branch.0] - current).abs() < 1e-14);
                    sim.advance(stop)?;
                }
                Ok(sim.trajectory_hash)
            };
            assert_eq!(run(1)?, run(20)?);
        }
        for link in ["V2 plate 0 0", "E2 plate in in 0 1", "L2 plate in 1m"] {
            let c = crate::parse_netlist(&format!("V1 in 0 PWL(0 0 1u 1)\n{link}\nC1 plate 0 1n"))?;
            assert!(!c.capacitive_source_corner(0.), "{link}");
        }
        Ok(())
    }

    #[test]
    fn smooth_inductor_drive_does_not_jump_at_an_unrelated_corner() -> Result<()> {
        let c =
            crate::parse_netlist("I1 p 0 SIN(0 1m 1meg)\nL1 p 0 1m\nV1 spare 0 PWL(0 0 0.25u 1)")?;
        assert!(c.capacitive_source_corner(0.));
        assert!(c.is_corner(0.25e-6));
        assert!(!c.capacitive_source_corner(0.25e-6));
        Ok(())
    }

    #[test]
    fn inductive_startup_keeps_exact_pre_jump_dc_bias() -> Result<()> {
        let c = crate::parse_netlist("I1 0 p PWL(0 1m 1u 2m)\nL1 p out 1m\nR1 out 0 1k")?;
        let p = c.node("p").unwrap();
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        let dc = sim.x.clone();
        assert!((dc[p.0] - 1.).abs() < 1e-12);

        sim.jump()?;
        // L di/dt adds 1 V at 0+ without changing the DC solution at 0-.
        assert!((sim.voltage(p) - 2.).abs() < 1e-12);
        assert!(Arc::ptr_eq(sim.adjoint_dc_bias().unwrap(), &dc));

        let snapshot = sim.snapshot()?;
        sim.advance(1e-7)?;
        sim.restore(&snapshot)?;
        assert!(Arc::ptr_eq(sim.adjoint_dc_bias().unwrap(), &dc));
        Ok(())
    }

    #[test]
    fn current_ramp_projects_outgoing_winding_voltage_at_constant_flux() -> Result<()> {
        let c = crate::parse_netlist("I1 0 p PWL(0 0 1u 1m 2u 1m 3u 0)\nL1 p 0 1m")?;
        let p = c.node("p").unwrap();
        let winding = c.branch("l1").unwrap();
        for method in [
            Method::BackwardEuler,
            Method::TrBdf2,
            Method::SpiceTrap,
            Method::Gear2,
        ] {
            let run = |osdi_workers| -> Result<_> {
                let cfg = Config {
                    method,
                    initial_step: 0.25e-6,
                    max_step: 0.25e-6,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
                for (stop, outgoing) in [(1e-6, 1.), (2e-6, 0.), (3e-6, -1.)] {
                    let flux = sim.accepted_charge()[winding.0];
                    let step = sim.step(stop)?.0;
                    assert!((-1e-3 * step.first[winding.0] - flux).abs() < 1e-18);
                    for u in [0., 0.5, 1.] {
                        let v = step.node_at(p, u);
                        assert!((v - outgoing).abs() < 1e-10, "{method:?} {stop} {u} {v}");
                    }
                    sim.advance(stop)?;
                    assert!((sim.voltage(p) - outgoing).abs() < 1e-10);
                }
                assert_eq!(sim.stats.lte_rejected, 0);
                Ok(sim.trajectory_hash)
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn trap_capacitive_corner_preserves_charge_and_resolves_outgoing_decay() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 in 0 PWL(0 0 1u 1 2u 1)\nC1 in out 1n\nC2 out 0 1n\nR1 out 0 1k",
        )?;
        let out = c.node("out").unwrap();
        let branch = c.branch("v1").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 1e-6,
                max_step: 1e-6,
                osdi_workers,
                rtol: 1e-6,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            sim.advance(1e-6)?;
            let v = sim.voltage(out);
            let incoming = sim.x[branch.0];
            let step = sim.step(2e-6)?.0;
            // The two equal plates share the current from the 1 V/us
            // ramp. At the hold only the 2 us natural response remains.
            assert!((step.first[out.0] - v).abs() < 1e-14);
            assert!((step.first[branch.0] + v * 0.5e-3).abs() < 1e-14);
            assert!((step.first[branch.0] - incoming - 0.5e-3).abs() < 1e-13);
            let expected = v * (-(step.end - step.start) / 2e-6).exp();
            assert!((step.last[out.0] - expected).abs() < 1e-6);
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn source_current_long_trap_sine() -> Result<()> {
        let mut c = crate::parse_netlist("V1 p 0 SIN(0 1 1meg)\nC1 p 0 10f\nR1 spare 0 1k")?;
        let branch = c.branch("v1").unwrap();
        let run = |c: &Circuit, osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 1e-9,
                max_step: 48e-9,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            let omega = 1e6 * std::f64::consts::TAU;
            let mut peak = 0_f64;
            while sim.time < 200e-6 {
                let step = sim.step(200e-6)?.0;
                let current = step.last[branch.0];
                peak = peak.max(current.abs());
                assert!((current + 10e-15 * omega * (omega * step.end).cos()).abs() < 1e-15);
            }
            assert!((peak - 10e-15 * omega).abs() < 1e-10);
            assert_eq!(sim.stats.rejection_reasons.ringing, 0);
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(&c, 1)?, run(&c, 20)?);
        // Closing an unrelated contact must not disable plate recovery.
        let x = c.dc(0., &Backend::Sparse)?;
        c.close_contact_at_jump(
            0.,
            c.node("spare").unwrap(),
            crate::GROUND,
            &x,
            &Backend::Sparse,
        )?;
        assert_eq!(run(&c, 1)?, run(&c, 20)?);
        Ok(())
    }

    #[test]
    fn source_current_restart_requires_a_resistive_kcl_row() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 p 0 1\nR1 p q 1k\nVsense 0 q 0\nV2 a 0 1\nC1 a 0 1p\nV3 b 0 0\nI1 b 0 PWL(0 0 1u 1)",
        )?;
        let mask = c.resistively_loaded_branches();
        for (name, expected) in [("v1", true), ("vsense", true), ("v2", false), ("v3", false)] {
            assert_eq!(mask[c.branch(name).unwrap().0], expected, "{name}");
        }
        Ok(())
    }

    #[test]
    fn source_current_quadratic_after_corner() -> Result<()> {
        use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Source, GROUND};
        struct Square([Node; 2]);
        impl DeviceEval for Square {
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
                s.f[0] = -p.x[1] * p.x[1];
                s.jf[1] = -2. * p.x[1];
                EvalFlags::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let out = b.node("out");
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., -0.), (91e-9, 0.), (391e-9, 1.)]),
        );
        let branch = b.dependent_voltage("B1", out, GROUND)?;
        b.device(Box::new(Square([branch, input])));
        b.resistor(out, GROUND, 1e3);
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 5e-9,
                max_step: 50e-9,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            sim.advance(91e-9)?;
            sim.controller.next_h = 5e-9;
            sim.step(96e-9)?;
            assert_eq!(sim.controller.charge_history.len(), 1);
            let step = sim.step(106e-9)?.0;
            let u = (100e-9 - step.start) / (step.end - step.start);
            assert!(u > 0. && u < 1., "{step:?}");
            let v = step.node_at(out, u);
            let i = step.node_at(branch, u);
            assert!((v - 0.0009).abs() < 1e-14, "{step:?}");
            assert!((i + v / 1e3).abs() < 1e-16, "{step:?}");
            Ok((sim.trajectory_hash, i.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn trap_prescribed_voltage_uses_endpoint_displacement_current() -> Result<()> {
        for (n, bias) in [("0", ""), ("n", "R2 n 0 2k")] {
            let c = crate::parse_netlist(&format!(
                "V1 p {n} SIN(0 1 1meg)\nC1 p {n} 1n\nR1 p {n} 1k\n{bias}"
            ))?;
            let branch = c.branch("v1").unwrap();
            let run = |osdi_workers| -> Result<_> {
                let cfg = Config {
                    method: Method::SpiceTrap,
                    initial_step: 10e-9,
                    max_step: 10e-9,
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
                let omega = 1e6 * std::f64::consts::TAU;
                while sim.time < 0.5e-6 {
                    let s = sim.step(0.5e-6)?.0;
                    for u in [0., 1.] {
                        let phase = omega * s.time_at(u);
                        let current = -1e-3 * phase.sin() - 1e-9 * omega * phase.cos();
                        assert!((s.node_at(branch, u) - current).abs() < 1e-14);
                    }
                }
                Ok(sim.trajectory_hash)
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn adaptive_capacitor_ramp_uses_the_outgoing_source_current() -> Result<()> {
        let c = crate::parse_netlist("V1 p 0 PWL(0 0 1u 1 2u 1 3u 0)\nC1 p 0 1n")?;
        let branch = c.branch("v1").unwrap();
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            let run = |osdi_workers| -> Result<_> {
                let mut sim = Simulator::new(
                    c.clone(),
                    Config {
                        method,
                        osdi_workers,
                        initial_step: 0.25e-6,
                        max_step: 0.25e-6,
                        ..Default::default()
                    },
                    vec![],
                    true,
                )?;
                assert_eq!(sim.x[branch.0], 0.);
                for (time, current) in [(0.5e-6, -1e-3), (1.5e-6, 0.), (2.5e-6, 1e-3)] {
                    sim.advance(time)?;
                    assert!(
                        (sim.x[branch.0] - current).abs() < 1e-14,
                        "{method:?} at {time}"
                    );
                }
                assert_eq!(sim.stats.lte_rejected, 0);
                Ok(sim.trajectory_hash)
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn source_corner_next_to_stop_preserves_capacitor_current() -> Result<()> {
        let stop = 1e-5_f64;
        let edge = stop.next_down();
        let c = crate::parse_netlist(&format!("V1 p 0 PWL(0 0 {edge:e} 1)\nC1 p 0 1n"))?;
        let branch = c.branch("v1").unwrap();
        for method in [
            Method::BackwardEuler,
            Method::SpiceTrap,
            Method::Gear2,
            Method::TrBdf2,
        ] {
            let config = Config {
                method,
                initial_step: 1e-6,
                max_step: 1e-6,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            sim.advance(stop)?;
            assert_eq!(sim.time, stop);
            let current = sim.x[branch.0];
            assert!((current + 1e-4).abs() < 1e-15, "{method:?}: {current}");
            // Ten binary64 steps capped at 1e-6 fall short of this stop.
            // Split the last interval to avoid a cancellation-prone tail.
            assert_eq!(sim.stats.accepted, 11);
        }
        Ok(())
    }

    #[test]
    fn adaptive_line_splits_snapped_stops_and_rounded_horizons() -> Result<()> {
        let run = |osdi_workers| -> Result<_> {
            let c = crate::parse_netlist(
                "V1 src 0 PULSE(0 1 1n 2n 2n 5n 20n)\nRs src a 50\nT1 a 0 b 0 Z0=50 TD=2n\nRl b 0 50",
            )?;
            let td = c.line_step_limit();
            let mut sim = Simulator::new(
                c,
                Config {
                    initial_step: td,
                    max_step: td,
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let stop = td.next_up();
            assert_eq!(sim.trial_target(stop, None), 0.5 * td);
            assert_eq!(sim.trial_target(stop, Some(4e-9)), 0.5 * td);
            assert_eq!(sim.trial_target(4e-9, None), td);
            assert_eq!(sim.trial_target(td, Some(td)), td);
            let corner = 1e-9 + td;
            assert_eq!(sim.step(corner)?.0.end, 1e-9);
            assert_eq!(sim.circuit.next_break(sim.time), Some(corner));
            assert!(corner - sim.time > td);
            for _ in 0..2 {
                let (step, _) = sim.step(corner)?;
                assert!((sim.config.min_step..=td).contains(&(step.end - step.start)));
            }
            assert_eq!(sim.time, corner);
            assert_eq!(sim.stats.rejection_reasons.bound_step, 0);
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn realized_endpoint_respects_max_step_after_rounding_and_snapping() -> Result<()> {
        let start = (1_u64 << 38) as f64;
        let raw = 0.9998779296875;
        let max_step = 0.9999847412109375;
        let rounded = start + 1.;
        assert_eq!(start + max_step, rounded);
        for (step_ladder, adaptive, limit) in [
            (true, true, start + 4.),
            (false, true, rounded),
            (false, false, rounded),
        ] {
            let mut sim = Simulator::new(
                crate::parse_netlist("V1 in 0 1")?,
                Config {
                    step_ladder,
                    adaptive,
                    initial_step: raw,
                    max_step,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            sim.time = start;
            sim.accepted.time = start;
            let step = sim.step(limit)?.0;
            assert!(step.end - step.start <= max_step);
            if step_ladder {
                assert_eq!(step.end, rounded.next_down());
            } else {
                assert_eq!(step.end, start + 0.5);
            }
        }
        Ok(())
    }

    #[test]
    fn endpoint_snap_is_bounded_by_the_current_step() -> Result<()> {
        let c = crate::parse_netlist("V1 in 0 1")?;
        let mut sim = Simulator::new(
            c,
            Config {
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.time = 1.;
        let h = 32. * f64::EPSILON;
        sim.controller.next_h = h;
        sim.step(1. + 3. * h)?;
        assert_eq!(sim.time, 1. + h);
        let near = sim.time + 1.125 * h;
        sim.step(near)?;
        assert_eq!(sim.time, near);
        Ok(())
    }

    #[test]
    fn fixed_mesh_crosses_redundant_post_startup_source_knots() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 p 0 PWL(0 0 1 1 1.4 1 2.5 1)\nV2 q 0 PULSE(2 2 0.1 0.1 0.1 0.2 0.5)",
        )?;
        assert_eq!(c.next_break(0.), Some(0.1));
        let mut sim = Simulator::new(
            c,
            Config {
                initial_step: 0.1,
                max_step: 1.,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(1.)?;
        assert!(sim.circuit.autonomous_after(sim.time));
        assert!(sim.circuit.next_break(1.).is_some_and(|t| t < 2.));
        assert_eq!(sim.fixed_mesh_step(2.)?.end, 2.);
        Ok(())
    }

    #[test]
    fn time_only_charge_controls_embedded_startup_and_history_lte() -> Result<()> {
        use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};

        struct TimeCharge([Node; 1], f64);
        impl DeviceEval for TimeCharge {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                false
            }
            fn has_nonlinear_charge(&self) -> bool {
                true
            }
            fn charge_conserving_terminals(&self) -> bool {
                false
            }
            fn charge_entry(&self, _: usize, _: usize) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
                let t = (p.time - self.1).max(0.);
                stamp.q[0] = 1e-6 * t.powi(3);
                stamp.dq_dt.push(3e-6 * t.powi(2));
                EvalFlags::default()
            }
        }

        for (method, history) in [
            (Method::TrBdf2, 0),
            (Method::Gear2, 0),
            (Method::Gear2, 2),
            (Method::SpiceTrap, 2),
            (Method::SpiceTrap, 1),
            (Method::SpiceTrap, 0),
        ] {
            let onset = f64::from(history.max(1));
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.resistor(p, crate::GROUND, 1.);
            b.device(Box::new(TimeCharge([p], onset)));
            let c = b.build()?;
            assert!(!c.differential(p.0));
            let mut sim = Simulator::new(
                c.clone(),
                Config {
                    method,
                    initial_step: 1.,
                    max_step: 1.,
                    // Voltage interpolation alone easily passes on this 1-ohm load.
                    atol: 1.,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            sim.advance(f64::from(history))?;
            assert_eq!(sim.controller.charge_history.len(), history as usize);
            let trial = sim
                .trial(onset + 1., method, false, true, &[])
                .map_err(|e| e.diagnose(&c))?;
            assert!(
                trial.error > 1.,
                "{method:?}, history={history}: {}",
                trial.error
            );
            if history == 1 {
                sim.step(onset + 1.)?;
                assert!(sim.stats.lte_rejected > 0 && sim.time < onset + 1.);
            }
        }
        Ok(())
    }

    #[test]
    fn mixed_charge_trap_defect_matches_cubic_before_and_after_history_fills() -> Result<()> {
        use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Source};

        // Along the imposed ramp V=t, Q=t*V² is cubic. At any fixed V
        // its third time derivative vanishes.
        struct MixedCharge([Node; 1]);
        impl DeviceEval for MixedCharge {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                false
            }
            fn has_nonlinear_charge(&self) -> bool {
                true
            }
            fn charge_conserving_terminals(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
                let v = p.x[0];
                stamp.q[0] = 1e-6 * p.time * v * v;
                stamp.jq[0] = 2e-6 * p.time * v;
                stamp.dq_dt.push(1e-6 * v * v);
                EvalFlags::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let p = b.node("ramp");
        b.voltage(p, crate::GROUND, Source::Pwl(vec![(0., 0.), (5., 5.)]));
        b.device(Box::new(MixedCharge([p])));
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::SpiceTrap,
                // Seed exactly one history sample before probing the cubic.
                min_step: 1.,
                initial_step: 1.,
                max_step: 2.,
                trtol: Some(1e9),
                rtol: 1e-15,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(1.)?;
        for (history, end) in [(1, 1.75), (2, 3.)] {
            assert_eq!(sim.controller.charge_history.len(), history);
            sim.config.trtol = Some(1.);
            for (preset, factor) in [
                (ErrPreset::Liberal, 1. / 12.),
                (ErrPreset::Moderate, 1. / 12.),
                (ErrPreset::Conservative, 0.5),
            ] {
                sim.config.errpreset = preset;
                let trial = sim
                    .trial(end, Method::SpiceTrap, false, true, &[])
                    .map_err(|e| e.diagnose(&sim.circuit))?;
                let h = end - sim.time;
                let expected =
                    factor * 1e-6 * h * h / (sim.circuit.flow_atol(p.0) * preset.budget());
                assert!(
                    (trial.error / expected - 1.).abs() < 1e-6,
                    "{preset:?} history={history}: {} vs {expected}",
                    trial.error
                );
            }
            if history == 1 {
                sim.config.trtol = Some(1e9);
                sim.advance(end)?;
            }
        }
        Ok(())
    }

    #[test]
    fn linear_trap_bounds_biased_startup_and_history_charge() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};

        let mut b = CircuitBuilder::new();
        let input = b.node("input");
        let out = b.node("out");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 10.), (1., 10.01)]));
        b.resistor(input, out, 1.);
        b.capacitor(out, GROUND, 1.);
        b.charge_atol(out, 2e-8);
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                osdi_workers,
                initial_step: 0.01,
                max_step: 0.1,
                errpreset: ErrPreset::Conservative,
                trtol: Some(1.),
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            let tol = sim.history_rate_tolerance(out.0, Some(1.), 0.01, 10., 0.01);
            assert!((tol - (4e-6 + c.flow_atol(out.0))).abs() < 1e-18);
            let step = sim.step(1.)?.0;
            assert!(step.end < 0.01);
            sim.advance(1.)?;
            let expected = 10. + 0.01 * (-1_f64).exp();
            assert!(
                (sim.voltage(out) - expected).abs() < 2e-6,
                "{}",
                sim.voltage(out)
            );
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn capacitor_history_uses_branch_voltage_resolution_near_zero() -> Result<()> {
        let build = |load: &str| {
            let c = crate::parse_netlist(&format!("C1 a 0 1f\nC2 a 0 1p\n{load}"))?;
            let config = Config {
                method: Method::SpiceTrap,
                atol: 1e-6,
                ..Default::default()
            };
            Simulator::new(c, config, vec![], true)
        };
        let sim = build("S1 a 0 ctl 0 1k 1meg 0.5 0\nV1 ctl 0 0")?;
        let row = sim.circuit.node("a").unwrap().0;
        for cap in [1e-15, 1e-12] {
            for h in [1e-13, 1e-8] {
                // At rest the allowed charge is C * VNTOL, even when
                // ABSTOL * h is much smaller or larger. At 1 V the
                // branch's own relative charge scale takes over.
                let tol = |q| sim.history_rate_tolerance(row, Some(cap), h, q, 0.);
                assert_eq!(tol(0.), cap * sim.config.atol / h);
                assert_eq!(tol(cap), sim.config.rtol * cap / h);
            }
        }

        // A linear RC retains its relative reference on the first
        // history stencil of a source ramp, even at very small charge.
        let linear = build("R1 in a 1k\nV1 in 0 0")?;
        let row = linear.circuit.node("a").unwrap().0;
        let (cap, h) = (1e-12, 1e-13);
        assert_eq!(
            linear.history_rate_tolerance(row, Some(cap), h, 0., 0.),
            linear.config.rtol * (cap * linear.config.atol) / h
        );
        Ok(())
    }

    #[test]
    fn compact_history_matches_unfiltered_dd3_bits() -> Result<()> {
        let c = crate::parse_netlist(
            "V1 in 0 1
             R1 in a 1k
             R2 a b 2k
             R3 b c 500
             C1 a 0 1p
             C2 0 b 2p
             C3 b c 0.3p
             C4 c 0 0.5p",
        )?;
        let plan = c.history_lte();
        let rows: Vec<_> = (0..c.truncation_size())
            .filter(|&i| c.history_storage_row(i))
            .map(|i| (i, c.linear_capacitance(i)))
            .collect();
        assert!(!rows.is_empty() && rows.len() < c.truncation_size());
        assert_eq!(&*plan.rows, rows);
        let b = c.node("b").unwrap();
        let other = c.node("c").unwrap();
        assert_eq!(
            &*plan.caps,
            &[
                (crate::GROUND, b, 2e-12, b.0),
                (b, other, 0.3e-12, b.0),
                (other, crate::GROUND, 0.5e-12, other.0),
            ]
        );
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        for method in [Method::SpiceTrap, Method::Gear2, Method::TrBdf2] {
            sim.config.method = method;
            for (restart, trtol) in [(false, None), (true, None), (false, Some(2.7))] {
                sim.config.trtol = trtol;
                for [h, h1, h2] in [[0.125, 0.125, 0.25], [1.1e-11, 3.7e-12, 2.2e-11]] {
                    let score = sim.history_scorer(method, restart, [h, h1, h2]);
                    for (i, cap) in rows
                        .iter()
                        .copied()
                        .chain([(b.0, Some(2e-12)), (other.0, None)])
                    {
                        for q in [[-0., 0., -0., 0.], [2.3e-12, -1.7e-12, 5.6e-13, 0.]] {
                            let [last, start, prev, old]: [f64; 4] = q;
                            let d0 = (last - start) / h;
                            let d1 = (start - prev) / h1;
                            let d2 = (prev - old) / h2;
                            let dd0 = (d0 - d1) / (h + h1);
                            let dd1 = (d1 - d2) / (h1 + h2);
                            let dd3 = ((dd0 - dd1) / (h + h1 + h2)).abs();
                            let spice = method == Method::SpiceTrap;
                            let defect = if restart {
                                0.5 * h * dd0.abs()
                            } else if method == Method::Gear2 {
                                h * (h + h1) * dd3
                            } else {
                                (if spice { 1. / 12. } else { 0.5 }) * h * h * dd3
                            };
                            let tol = sim.history_rate_tolerance(
                                i,
                                cap,
                                h,
                                last.abs().max(start.abs()),
                                d0.abs().max(d1.abs()),
                            );
                            let expected =
                                defect / (trtol.unwrap_or(if spice { 7. } else { 1. }) * tol);
                            assert_eq!(
                                score(
                                    i,
                                    q,
                                    &HistoryTolerance::new(&sim.circuit, i, cap, &sim.config)
                                )
                                .2
                                .to_bits(),
                                expected.to_bits()
                            );
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn compact_history_scores_cancelling_native_charge_slots_at_zero_ulp() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};

        let mut b = CircuitBuilder::with_mock_model("time_charge")?;
        let pad = b.node("pad");
        let idle = b.node("idle");
        b.resistor(idle, GROUND, 1.);
        // Opposite cubic charges cancel in KCL. Only the local slots can
        // detect their onset after the two flat history intervals.
        for pins in [[pad, GROUND], [GROUND, pad]] {
            b.add_osdi_instance("resistor", &[], &[], &[], &pins, 27.)?;
        }
        let c = b.build()?;
        let first = c.initial().len();
        let rows: Vec<_> = (0..c.truncation_size())
            .filter(|&i| c.history_storage_row(i))
            .map(|i| (i, c.linear_capacitance(i)))
            .collect();
        assert_eq!(&*c.history_lte().rows, rows);
        assert_eq!(
            &rows[..],
            &[(pad.0, None), (first, None), (first + 1, None)]
        );
        let run = |osdi_workers| -> Result<_> {
            let method = Method::SpiceTrap;
            let config = Config {
                method,
                osdi_workers,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            sim.advance(2.)?;
            assert_eq!(sim.controller.charge_history.len(), 2);
            let trial = sim
                .trial(3., method, false, true, &[])
                .map_err(|e| e.diagnose(&c))?;
            let q = sim.scratch.endpoint.native_truncation.as_deref().unwrap();
            assert_eq!(&q[first..], &[1e-6, -1e-6]);
            assert_eq!(sim.scratch.endpoint.charge[pad.0], 0.);
            let score = sim.history_scorer(method, false, [1.; 3]);
            let expected = max_lte(rows.iter().map(|&(i, cap)| {
                score(
                    i,
                    [q[i], 0., 0., 0.],
                    &HistoryTolerance::new(&sim.circuit, i, cap, &sim.config),
                )
            }));
            assert!(expected > 1.);
            assert_eq!(trial.error.to_bits(), expected.to_bits());
            Ok(trial.error.to_bits())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn compact_history_adaptive_steps_match_at_zero_ulp() -> Result<()> {
        let c = crate::parse_netlist(
            "I1 0 a PWL(0 0 1n 1m)
             R1 a 0 1k
             R2 a b 2k
             R3 b c 500
             C1 a 0 1p
             C2 0 b 2p
             C3 b c 0.3p
             C4 c 0 0.5p",
        )?;
        for method in [Method::SpiceTrap, Method::Gear2] {
            let run = |osdi_workers| -> Result<_> {
                let config = Config {
                    method,
                    osdi_workers,
                    initial_step: 2e-12,
                    max_step: 1e-10,
                    ..Config::default()
                };
                let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
                let mut steps = Vec::new();
                while sim.time < 1e-9 {
                    let (step, _) = sim.step(1e-9)?;
                    steps.push((step.end.to_bits(), sim.stats.rejected, sim.trajectory_hash));
                }
                Ok(steps)
            };
            let reference = run(1)?;
            // Recorded with the original unfiltered DD3 loop. The digest
            // includes the time and all state bits at every accepted step.
            #[cfg(all(target_os = "linux", target_env = "gnu"))]
            {
                let expected = if method == Method::SpiceTrap {
                    (39, 4, 0x98d6_1c2b_d531_30cc)
                } else {
                    (211, 5, 0x0351_7f40_3fd6_18c3)
                };
                let &(_, rejected, hash) = reference.last().unwrap();
                assert_eq!((reference.len(), rejected, hash), expected);
            }
            assert_eq!(run(12)?, reference);
            assert_eq!(run(20)?, reference);
        }
        Ok(())
    }

    #[test]
    fn ringing_screen_preserves_strict_signs_and_partial_blocks() {
        let tiny = f64::from_bits(1);
        let mut plan = RingingRows {
            topology: Arc::new(()),
            atol: 0.,
            rows: (0..19).collect(),
            floors: vec![0.; 19],
            plate: (0..19).collect(),
            candidates: vec![u8::MAX; 19],
            kinds: vec![MidpointRow::Differential; 19],
            decay: Vec::new(),
            prepared: true,
        };
        let start = [0.; 19];
        let mut old = [0.; 19];
        let end = [tiny; 19];
        let mut rate = [-0.; 19];
        let mut flow = [0.; 19];
        for i in [0, 7, 8, 15, 18] {
            old[i] = tiny;
        }
        plan.floors[7] = tiny;
        plan.floors[8] = f64::INFINITY;
        rate[2] = tiny;
        flow[2] = tiny;
        flow[4] = -tiny;
        rate[17] = -tiny;
        flow[17] = -tiny;
        let buffer = plan.candidates.as_ptr();
        let mut visited = Vec::new();
        let fill = |plan: &mut RingingRows, x: &[f64]| {
            for i in 0..19 {
                let delta = x[i] - start[i];
                plan.candidates[i] = turn_candidate(
                    delta,
                    plan.floors[i],
                    opposite_signs(delta, start[i] - old[i]),
                    rate[i],
                    flow[i],
                );
            }
        };
        fill(&mut plan, &end);
        plan.candidates[15] = COUPLED_TURN;
        assert!(!plan.any_turn(|i| {
            visited.push(i);
            false
        }));
        assert_eq!(visited, [0, 2, 15, 17, 18]);
        fill(&mut plan, &start);
        assert!(!plan.any_turn(|_| panic!("stale turn")));
        assert_eq!(buffer, plan.candidates.as_ptr());
    }

    #[test]
    fn charge_history_only_measures_storage_rows() -> Result<()> {
        let c = crate::parse_netlist("V1 in 0 0\nR1 in out 1\nC1 out 0 1")?;
        let algebraic = c.node("in").unwrap().0;
        let storage = c.node("out").unwrap().0;
        let mut sim = Simulator::new(
            c,
            Config {
                method: Method::SpiceTrap,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(2.)?;
        assert_eq!(sim.scratch.ringing_rows.as_ref().unwrap().rows, [storage]);
        // Give either row the same curvature in the oldest sample.
        let trial_error = |sim: &mut Simulator| {
            sim.trial(3., Method::SpiceTrap, false, true, &[])
                .map(|trial| trial.error)
                .map_err(|e| e.diagnose(&sim.circuit))
        };
        Arc::make_mut(&mut sim.controller.charge_history[0].q)[algebraic] = 1.;
        assert_eq!(trial_error(&mut sim)?, 0.);
        Arc::make_mut(&mut sim.controller.charge_history[0].q)[storage] = 1.;
        assert!(trial_error(&mut sim)? > 1.);
        Ok(())
    }

    #[test]
    fn rejected_lte_rankings_reuse_buffers_without_stale_rows() -> Result<()> {
        let circuit = crate::parse_netlist("V1 in 0 1")?;
        let measure = |scratch: &mut LteScratch, rows, workers, peak| -> Result<_> {
            let (error, failure) = measure_lte(
                scratch,
                rows,
                workers,
                |range| range.map(|i| (LteKind::Charge, i, if i == peak { 9. } else { 2. })),
                std::iter::empty(),
                1.,
                false,
            )?;
            assert_eq!(error, 9.);
            let mut history = crate::FailureHistory::default();
            history.record(1., 1., Failure::Lte(failure.unwrap()));
            Ok(history.postmortem(&circuit).unwrap())
        };
        let mut scratch = LteScratch::default();
        let n = 20 * CHUNK_ROWS + 3;
        let first = measure(&mut scratch, n, 20, n - 1)?;
        let maxima = scratch.maxima.as_ptr();
        let rankings = scratch.rankings.as_ptr();
        for rows in [CHUNK_ROWS + 1, n] {
            scratch.maxima.fill(Continue(f64::INFINITY));
            let retry = measure(&mut scratch, rows, 20, 0)?;
            assert_ne!(first, retry);
            assert_eq!(retry, measure(&mut LteScratch::default(), rows, 1, 0)?);
            assert_eq!(scratch.maxima.as_ptr(), maxima);
            assert_eq!(scratch.rankings.as_ptr(), rankings);
        }
        Ok(())
    }

    #[test]
    fn passing_lte_stencil_runs_once_even_at_the_boundary() {
        use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
        let visits = AtomicUsize::new(0);
        let n = 2 * CHUNK_ROWS + 3;
        let scores = |rows: Range<usize>| {
            rows.map(|i| {
                visits.fetch_add(1, Relaxed);
                (LteKind::Algebraic, i, [0.25, 1., 0.5][i % 3])
            })
        };
        let mut scratch = LteScratch::default();
        let (error, failure) =
            measure_lte(&mut scratch, n, 3, scores, std::iter::empty(), 1., false).unwrap();
        assert_eq!(error, 1.);
        assert!(failure.is_none());
        assert_eq!(visits.swap(0, Relaxed), n);
        assert!(
            measure_lte(&mut scratch, n, 3, scores, std::iter::empty(), 0.5, false)
                .unwrap()
                .1
                .is_some()
        );
        assert_eq!(visits.load(Relaxed), 2 * n);
        let (error, rejected) = measure_lte(
            &mut scratch,
            0,
            3,
            scores,
            std::iter::once((LteKind::Charge, 0, f64::NAN)),
            1.,
            false,
        )
        .unwrap();
        assert_eq!(error, f64::INFINITY);
        assert!(rejected.is_some());
    }

    #[test]
    fn marks_share_observations_until_write_and_reject_foreign_restore() -> Result<()> {
        let c = crate::parse_netlist("V1 in 0 1")?;
        let mut sim = Simulator::new(c.clone(), Config::default(), vec![], true)?;
        sim.current_probes
            .push(CurrentProbe::new(Node(0), crate::GROUND, 1.));
        let mark = sim.snapshot()?;
        assert!(Arc::ptr_eq(&sim.guards.0, &mark.guards.0));
        assert!(Arc::ptr_eq(&sim.reports.0, &mark.reports.0));
        assert!(Arc::ptr_eq(&sim.current_probes.0, &mark.probes.0));
        assert!(Arc::ptr_eq(
            &sim.controller.charge_history.0,
            &mark.controller.charge_history.0
        ));
        assert!(Arc::ptr_eq(&sim.accepted.q, &mark.q));
        sim.advance(1e-12)?;
        assert_eq!(mark.probes[0].charge, 0.);
        sim.restore(&mark)?;
        assert!(Arc::ptr_eq(&sim.current_probes.0, &mark.probes.0));
        let mut other = Simulator::new(c, Config::default(), vec![], true)?;
        assert!(other.restore(&mark).is_err());
        Ok(())
    }

    #[test]
    fn both_implicit_stages_have_the_same_charge_coefficient() {
        let h = 0.37;
        let tr = 2. / (GAMMA * h);
        let bdf = (2. - GAMMA) / ((1. - GAMMA) * h);
        assert!((tr - bdf).abs() < 4. * f64::EPSILON * tr);
        let c = crate::parse_netlist("C1 out 0 1\nI1 0 out PWL(0 0 1 1)").unwrap();
        let config = Config {
            initial_step: h,
            max_step: h,
            adaptive: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], false).unwrap();
        let (step, _) = sim.step(h).unwrap();
        for u in [0., 0.3, GAMMA, 0.8, 1.] {
            assert!((step.node_at(Node(0), u) - 0.5 * (u * h).powi(2)).abs() < 1e-15)
        }
        assert_eq!(sim.stats.rejected, 0);
    }
}

#[cfg(test)]
mod port_lte_tests {
    use super::*;
    use crate::{api::Coupling, Logic, Source, SsL2e, GROUND};
    #[test]
    #[ignore = "requires third_party/osdi toolchain"]
    fn native_charge_history_keeps_lumped_port_error() -> Result<()> {
        let path = crate::osdi_dir::osdi_dir().join("oracle/decks/diode_lim_dc.sp");
        let deck = crate::parse_spice_str(&crate::archived_deck::read_deck(&path), path.parent())?;
        let mut b = unsafe { deck.circuit_builder() }?;
        let dd = b.node("dd");
        let p = b.node("pad");
        b.voltage(dd, GROUND, Source::Dc(1.));
        b.smooth_current(p, GROUND, |t| (t * t, 2. * t));
        let mut driver = SsL2e::new(dd, p, GROUND, 1., Coupling::Lumped);
        driver.drive(0., Logic::High, 6, 6);
        b.l2e(driver);
        let mut s = Simulator::new(
            b.build()?,
            Config {
                initial_step: 0.1,
                max_step: 0.1,
                adaptive: true,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        while s.controller.charge_history.len() < 2 {
            s.step(1.)?;
        }
        let trial = s
            .trial(s.time + 0.1, Method::TrBdf2, false, true, &[])
            .map_err(|e| e.diagnose(&s.circuit))?;
        let d = &trial;
        let w = 1. / (2. * (2. - GAMMA));
        let wm = 1. / (6. * GAMMA * (1. - GAMMA));
        let we = (2. - 3. * GAMMA) / (6. * (1. - GAMMA));
        let expected = s.circuit.port_quadrature_errors(
            s.time + 0.1,
            [&d.first, &d.stage, &d.last],
            [1. - wm - we - w, we - (1. - 2. * w)],
            s.config.atol,
            s.config.rtol,
        );
        let expected = expected.map(|(_, e)| e).fold(0., f64::max);
        assert!(expected > 1.);
        assert_eq!(trial.error, expected);
        println!("mixed OSDI + Lumped charge-history LTE {expected:.12e}");
        Ok(())
    }
}

#[cfg(test)]
#[path = "startup_tests.rs"]
mod startup_tests;

#[cfg(test)]
#[path = "history_tests.rs"]
mod history_tests;
