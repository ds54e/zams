//! Reference-grid Monte Carlo for fixed-topology RC/MOS1 circuits and
//! independent fixed-bias FinFET drive margins via [BatchedFinfetMc].
//!
//! Record both implicit stages of an ordinary TR-BDF2 run once. Each draw
//! starts at its own operating point. Only the time mesh, predictor increments
//! and chord factors come from the nominal corner. The scalar simulator stays
//! at time zero until needed, so a failed lane never inherits approximate history.
//! The packed model supports linear G/C stamps, MOS1 terminal currents and
//! charges, and continuous DC, PWL and pulse sources with fixed knot times.

use super::{Circuit, Core, Source};
use crate::detmath;
use crate::device::finfet_rf_simd::{eval_finfet_lane8, eval_finfet_scalar, FinFetCmgParams};
use crate::high_sigma::EvalOutcome;
use crate::high_sigma::{
    estimate_multi_spec_union_failure, MixtureIsConfig, MixtureIsReport, Proposal, Reason,
};
use crate::{
    adjoint::StageCsc, error, linear::Matrix, sparse_lu::HelixLu, BranchPool, Config, LocalStamp,
    Method, Mos1, Node, Result, Simulator, GAMMA, GROUND,
};
use std::array::from_fn;
use std::sync::Arc;

pub const LANE: usize = 8;
type Row = [f64; LANE];
type Mask = [bool; LANE];

/// Philox-4x32-10. The low counter half selects the block within a sample.
/// Neither the sample nor the block index is truncated to a machine word.
pub fn philox(seed: u64, sample_id: u64, block: u64) -> [u32; 4] {
    let mut key = [seed as u32, (seed >> 32) as u32];
    let mut c = [
        block as u32,
        (block >> 32) as u32,
        sample_id as u32,
        (sample_id >> 32) as u32,
    ];
    for _ in 0..10 {
        let a = 0xd251_1f53 * u64::from(c[0]);
        let b = 0xcd9e_8d57 * u64::from(c[2]);
        c = [
            (b >> 32) as u32 ^ c[1] ^ key[0],
            b as u32,
            (a >> 32) as u32 ^ c[3] ^ key[1],
            a as u32,
        ];
        key[0] = key[0].wrapping_add(0x9e37_79b9);
        key[1] = key[1].wrapping_add(0xbb67_ae85);
    }
    c
}

/// Independent zero-mean Gaussian perturbations in parameter order.
/// Open-interval uniforms keep the Box-Muller radius finite.
pub fn perturbations(seed: u64, sample_id: u64, sigma: &[f64]) -> Result<Vec<f64>> {
    let mut theta = sigma.to_vec();
    draw(seed, sample_id, &mut theta)?;
    Ok(theta)
}

fn draw(seed: u64, sample_id: u64, theta: &mut [f64]) -> Result<()> {
    for (block, chunk) in theta.chunks_mut(4).enumerate() {
        let u = philox(seed, sample_id, block as u64).map(|v| (f64::from(v) + 0.5) / 4294967296.);
        for (pair, p) in chunk.chunks_mut(2).zip(u.as_chunks::<2>().0) {
            let r = detmath::sqrt(-2. * detmath::log(p[0]));
            let (s, c) = detmath::sin_cos(std::f64::consts::TAU * p[1]);
            for (v, z) in pair.iter_mut().zip([c, s]) {
                let draw = *v * (r * z);
                if *v < 0. || !draw.is_finite() {
                    return Err(error("invalid Monte Carlo perturbation"));
                }
                *v = draw;
            }
        }
    }
    Ok(())
}

/// Fixed-bias cell drive test. The signed failure margin in amperes is
/// `min_drive - |Id|`. Invalid draws are censored without clipping or resampling.
#[derive(Clone, Copy, Debug)]
pub struct BatchedFinfetMc {
    model: FinFetCmgParams,
    bias: [f64; 4],
    sigma: [f64; 2],
    min_drive: f64,
}

impl BatchedFinfetMc {
    /// Bias order is D, G, S, B. Independent additive Pelgrom coefficients
    /// for `[vth0, u0]` are in the model's SI parameter units times metres.
    pub fn new(
        model: FinFetCmgParams,
        bias: [f64; 4],
        pelgrom: [f64; 2],
        min_drive: f64,
    ) -> Result<Self> {
        eval_finfet_scalar(&model, bias)?;
        let width = model.nfin * (2. * model.hfin + model.tfin);
        let area = width * model.l_eff;
        let sigma = pelgrom.map(|a| a / detmath::sqrt(area));
        if !area.is_finite()
            || [min_drive, sigma[0], sigma[1]]
                .iter()
                .any(|&v| v < 0. || !v.is_finite())
        {
            return Err(error("invalid FinFET drive limit or Pelgrom variation"));
        }
        Ok(Self {
            model,
            bias,
            sigma,
            min_drive,
        })
    }

    fn varied(&self, [v, u]: [f64; 2]) -> [f64; 2] {
        [
            self.model.vth0 + self.sigma[0] * v,
            self.model.u0 + self.sigma[1] * u,
        ]
    }

    fn scalar(&self, [vth0, u0]: [f64; 2]) -> EvalOutcome {
        let p = FinFetCmgParams {
            vth0,
            u0,
            ..self.model
        };
        eval_finfet_scalar(&p, self.bias).map_or(EvalOutcome::NonConvergent, |y| {
            EvalOutcome::Margin(self.min_drive - y.current[0].abs())
        })
    }

    /// One independent `[threshold, mobility]` standard normal pair per lane.
    pub fn margins(&self, z: [[f64; 2]; LANE]) -> [EvalOutcome; LANE] {
        let cards = z.map(|x| self.varied(x));
        // A single out-of-range bias rejects the whole device pack.
        self.packed(cards)
            .unwrap_or_else(|_| cards.map(|card| self.scalar(card)))
    }

    fn packed(&self, cards: [[f64; 2]; LANE]) -> Result<[EvalOutcome; LANE]> {
        let p = self.model;
        let sign = if p.polarity == crate::MosType::Nmos {
            1.
        } else {
            -1.
        };
        let [d, g, s, _] = self.bias.map(|v| (v - self.bias[3]) * sign);
        const K_OVER_Q: f64 = crate::device::BOLTZMANN / 1.602_176_634e-19;
        let t = K_OVER_Q * p.temp_k;
        let n = p.nfactor;
        let nt = n * t;
        let span = detmath::sqrt((d - s) * (d - s) + t * t) - t;
        let gate = g + span * p.eta0;

        // The SIMD core shares a card. In units n = Vt = 1, gate = Vth = 0,
        // its endpoint psi is exactly -w, where w + ln(w) = -Vch. Supply
        // each lane's own dimensionless overdrive to the native surface solve.
        let unit = FinFetCmgParams {
            temp_k: 1. / K_OVER_Q,
            nfactor: 1.,
            vth0: 0.,
            eta0: 0.,
            ..Default::default()
        };
        let channel = |ch: f64| cards.map(|[vth, _]| -((gate - vth - ch * n) * nt.recip()));
        let zero = [0.; LANE];
        let y = eval_finfet_lane8(&unit, [channel(d), zero, channel(s), zero])?;

        // Preserve the compact core's operation order. Mobility enters both
        // velocity saturation and series loss as well as the current scale.
        let w = p.nfin * (2. * p.hfin + p.tfin);
        let cox = 3.9 * 8.854_187_812_8e-12 / p.eot;
        Ok(from_fn(|i| {
            let u = cards[i][1];
            let beta = u * cox * w / p.l_eff;
            let inv_sat = u / (p.vsat * p.l_eff);
            let [md, ms] = y.psi.map(|psi| -psi[i] * nt);
            let sum = ms + md;
            let diff = ms - md;
            let drive = diff * (sum * (0.5 / n) + t);
            let square = diff * diff;
            let injection = (sum + square * detmath::sqrt(square + nt * nt).recip()) * 0.5 + nt;
            let field = drive * (injection.recip() * inv_sat);
            let loss = detmath::sqrt(field * field + 1.) + sum * (0.5 * (p.rdsw / w) * beta);
            let id = drive * (span * p.clm + 1.) * loss.recip() * beta;
            if beta > 0. && inv_sat > 0. && loss.is_finite() && id.is_finite() {
                EvalOutcome::Margin(self.min_drive - id.abs())
            } else {
                EvalOutcome::NonConvergent
            }
        }))
    }

    /// Philox draws in caller order, including repeated IDs and partial packs.
    pub fn run(&self, ids: &[u64], seed: u64, workers: usize) -> Result<Vec<EvalOutcome>> {
        let packs = BranchPool::map_sweep(
            ids.len().div_ceil(LANE),
            workers,
            || Ok(()),
            |_, b| {
                let mut z = [[1.; 2]; LANE];
                for (pair, &id) in z.iter_mut().zip(&ids[b * LANE..]) {
                    draw(seed, id, pair)?;
                }
                Ok(self.margins(z))
            },
        )?;
        Ok(packs.into_iter().flatten().take(ids.len()).collect())
    }

    /// Exact oracle for [crate::high_sigma::Proposal::audited_estimate].
    /// Supply two coordinates per cell (one to eight cells). Positive if
    /// any cell fails. Both engines own their draws and likelihoods.
    pub fn worst_margin(&self, z: &[f64]) -> EvalOutcome {
        let (pairs, tail) = z.as_chunks::<2>();
        if !tail.is_empty() || pairs.is_empty() || pairs.len() > LANE {
            return EvalOutcome::NonConvergent;
        }
        if let [point] = pairs {
            return self.scalar(self.varied(*point));
        }
        let mut pack = [[0.; 2]; LANE];
        pack[..pairs.len()].copy_from_slice(pairs);
        let mut worst = f64::NEG_INFINITY;
        for &outcome in &self.margins(pack)[..pairs.len()] {
            let EvalOutcome::Margin(m) = outcome else {
                return EvalOutcome::NonConvergent;
            };
            worst = worst.max(m);
        }
        EvalOutcome::Margin(worst)
    }
}

/// Limits on one device. Biases are [D, G, S, B] in volts, currents are
/// absolute drain currents in amperes. Equality passes every limit.
#[derive(Clone, Copy, Debug)]
pub enum FinfetYieldSpec {
    MinIon {
        bias: [f64; 4],
        limit: f64,
    },
    MaxIoff {
        bias: [f64; 4],
        limit: f64,
    },
    /// Maximum absolute change in vth0, in volts.
    MaxVthShift(f64),
}

fn finfet_limits(
    model: FinFetCmgParams,
    pelgrom: [f64; 2],
    specs: &[FinfetYieldSpec],
) -> Result<Vec<(FinfetYieldSpec, BatchedFinfetMc)>> {
    use FinfetYieldSpec::*;
    specs
        .iter()
        .map(|&spec| {
            let (bias, limit) = match spec {
                MinIon { bias, limit } | MaxIoff { bias, limit } => (bias, limit),
                MaxVthShift(limit) => ([0.; 4], limit),
            };
            Ok((spec, BatchedFinfetMc::new(model, bias, pelgrom, limit)?))
        })
        .collect()
}

// Each lane uses the same physical card at every bias. Keep the margins
// sample-major so no spec, including an invalid one, is short-circuited.
fn finfet_union_pack(
    limits: &[(FinfetYieldSpec, BatchedFinfetMc)],
    z: [[f64; 2]; LANE],
) -> Result<Vec<f64>> {
    use FinfetYieldSpec::*;
    let (_, device) = limits
        .first()
        .ok_or_else(|| error("missing FinFET limits"))?;
    let cards = z.map(|x| device.varied(x));
    if cards
        .iter()
        .any(|&[v, u]| !v.is_finite() || !u.is_finite() || u <= 0.)
    {
        return Err(error("invalid FinFET variation"));
    }
    let mut rows = vec![0.; LANE * limits.len()];
    for (j, (spec, mc)) in limits.iter().enumerate() {
        let values = match spec {
            MaxVthShift(limit) => {
                cards.map(|[v, _]| EvalOutcome::Margin(limit - (v - mc.model.vth0).abs()))
            }
            _ => mc.packed(cards)?,
        };
        for (row, value) in rows.chunks_exact_mut(limits.len()).zip(values) {
            let EvalOutcome::Margin(m) = value else {
                return Err(error("unresolved FinFET yield margin"));
            };
            // Mixture failures have negative margins. Preserve +0 on ties.
            row[j] = if matches!(spec, MinIon { .. }) {
                0. - m
            } else {
                m
            };
        }
    }
    Ok(rows)
}

/// Estimate the probability of violating any limit on a single FinFET.
/// Use two standard normal coordinates and Pelgrom coefficients in
/// [BatchedFinfetMc::new] order. The caller must justify any half-space cover.
/// The worker budget applies to packs of eight independent mixture draws.
pub fn estimate_finfet_union_yield_batched(
    model: FinFetCmgParams,
    pelgrom: [f64; 2],
    specs: &[FinfetYieldSpec],
    proposal: &Proposal,
    config: MixtureIsConfig<'_>,
) -> std::result::Result<MixtureIsReport, Reason> {
    use std::sync::Mutex;
    use Reason::{LowEss, SolverFailures, UnsupportedDistribution};
    if specs.is_empty() || config.workers == 0 || proposal.centers.iter().any(|c| c.len() != 2) {
        return Err(UnsupportedDistribution);
    }
    let limits = finfet_limits(model, pelgrom, specs).map_err(|_| UnsupportedDistribution)?;

    // The mixture oracle is synchronous and owns the counter and weights.
    // Collect in order with an all-passing oracle (necessarily LowEss), then
    // replay the identical stream. Only the replay can yield a report.
    let serial = MixtureIsConfig {
        workers: 1,
        ..config
    };
    let draws = Mutex::new(Vec::new());
    let capture = estimate_multi_spec_union_failure(proposal, serial, |z| {
        let ([v, u], Ok(mut out)) = (z, draws.lock()) else {
            return [f64::NAN];
        };
        out.push([*v, *u]);
        [0.]
    });
    let draws = draws.into_inner().map_err(|_| SolverFailures)?;
    match capture {
        Err(LowEss) if draws.len() == config.samples => (),
        Err(reason) => return Err(reason),
        Ok(_) => return Err(SolverFailures),
    }
    let packs = BranchPool::map_sweep(
        draws.len().div_ceil(LANE),
        config.workers,
        || Ok(()),
        |_, i| {
            let mut z = [[0.; 2]; LANE];
            for (dst, src) in z.iter_mut().zip(&draws[i * LANE..]) {
                *dst = *src;
            }
            finfet_union_pack(&limits, z)
        },
    )
    .map_err(|_| SolverFailures)?;
    let rows = packs.iter().flat_map(|p| p.chunks_exact(specs.len()));
    let replay = Mutex::new(draws.iter().zip(rows));
    estimate_multi_spec_union_failure(proposal, serial, |z| {
        match replay.lock().ok().and_then(|mut it| it.next()) {
            Some((point, row)) if point == z => row,
            _ => &[],
        }
    })
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub seed: u64,
    pub workers: usize,
    /// Maximum number of chord solves per implicit stage.
    pub max_chord_iters: usize,
    /// Absolute correction threshold in volts (branch currents in amperes).
    pub chord_tol: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            seed: 0,
            workers: 1,
            max_chord_iters: 8,
            chord_tol: 1e-8,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bailout {
    IterationLimit,
    NonFinite,
    LocalError,
    Projection,
}

#[derive(Debug)]
pub struct Sample {
    pub sample_id: u64,
    /// All MNA rows at each reference time, including the initial point.
    pub waveform: Vec<Vec<f64>>,
    pub bailout: Option<Bailout>,
    pub chord_solves: usize,
}

/// One independent Philox draw per distinct ID. Zero is reserved for an
/// unspecified seed here. At least one sigma must be positive. Limits
/// are inclusive, in seconds and volts.
#[derive(Clone, Copy, Debug)]
pub struct RefGridBatchMcConfig<'a> {
    pub ids: &'a [u64],
    pub seed: u64,
    pub sigma: &'a [f64],
    pub workers: usize,
    pub max_delay: f64,
    pub min_snm: f64,
}

/// Population moments and linearly interpolated empirical percentiles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct McStats {
    pub mean: f64,
    pub std_dev: f64,
    pub p1: f64,
    pub p50: f64,
    pub p99: f64,
}

#[derive(Debug, PartialEq)]
pub struct RefGridBatchMcReport {
    /// (sample ID, [delay in seconds, SNM in volts]), sorted by ID.
    pub samples: Vec<(u64, [f64; 2])>,
    pub delay: McStats,
    pub snm: McStats,
    pub passed: usize,
    pub yield_fraction: f64,
    /// Two-sided Wilson score interval for joint yield.
    pub wilson95: [f64; 2],
}

fn mc_stats(mut x: Vec<f64>) -> Result<McStats> {
    x.sort_unstable_by(f64::total_cmp);
    let n = x.len() as f64;
    let center = *x.get(x.len() / 2).ok_or_else(|| error("no MC samples"))?;
    let mean = center + x.iter().map(|v| v - center).sum::<f64>() / n;
    let std_dev = detmath::sqrt(x.iter().map(|v| detmath::powi(v - mean, 2)).sum::<f64>() / n);
    if !std_dev.is_finite() {
        return Err(error("non-finite MC moments"));
    }
    let quantile = |p: f64| {
        let rank = p * (n - 1.);
        let low = x[rank as usize];
        low + rank.fract() * (x[rank.ceil() as usize] - low)
    };
    Ok(McStats {
        mean,
        std_dev,
        p1: quantile(0.01),
        p50: quantile(0.5),
        p99: quantile(0.99),
    })
}

struct Stage {
    time: f64,
    k: f64,
    ratio: f64,
    increment: Vec<f64>,
    lu: HelixLu,
}

/// Immutable, reusable across seeds, permutations and thread counts.
pub struct ReferenceGrid {
    nominal: Arc<Core>,
    config: Config,
    times: Vec<f64>,
    stages: Vec<[Stage; 2]>,
}

// The packed residual contains exactly Gx, Cx, independent sources and MOS1
// terminal flows and charges. Reject any other stamp or state transition.
fn initialize(c: Circuit, config: &Config) -> Result<Simulator> {
    let a = &c.core;
    if a.g.dim() == 0
        || a.traits.osdi
        || a.traits.smooth_src
        || a.devices.len() != a.mos1_group.len()
        || !a.diodes.is_empty()
        || !a.norton_ports.is_empty()
        || !c.drivers.is_empty()
        || !c.switches.is_empty()
        || !a.shorts.is_empty()
        || !a.inductors.is_empty()
        || !a.ports.is_empty()
        || !c.event_bindings.is_empty()
        || !c.transitions.is_empty()
        || c.projects_floating_kcl()
        || a.has_negative_capacitance
        || !a.source_jumps.is_empty()
        || !a.pulse_resets.is_empty()
        || a.sources
            .iter()
            .any(|(_, _, v)| !matches!(v, Source::Dc(_) | Source::Pwl(_) | Source::Pulse(_)))
    {
        return Err(error(
            "batched MC requires continuous RC/MOS1 circuits with DC, PWL or pulse sources",
        ));
    }
    let sim = Simulator::new(c, config.clone(), vec![], true)?;
    if sim.circuit.evolution.is_some() {
        return Err(error("batched MC requires unreduced circuit rows"));
    }
    Ok(sim)
}

fn same_grid(a: &Core, b: &Core) -> bool {
    a.names == b.names
        && a.branches == b.branches
        && a.current_rows == b.current_rows
        && a.ic_nodes == b.ic_nodes
        && a.g.same_pattern(&b.g)
        && a.q.lin.same_pattern(&b.q.lin)
        && a.mos1_group
            .iter()
            .map(|(_, m)| (m.terminals, m.kind))
            .eq(b.mos1_group.iter().map(|(_, m)| (m.terminals, m.kind)))
        && a.sources.len() == b.sources.len()
        && a.sources
            .iter()
            .zip(&b.sources)
            .all(|((p, n, x), (q, m, y))| {
                p == q
                    && n == m
                    && match (x, y) {
                        (Source::Dc(_), Source::Dc(_)) => true,
                        (Source::Pwl(x), Source::Pwl(y)) => {
                            x.iter().map(|p| p.0).eq(y.iter().map(|p| p.0))
                        }
                        (Source::Pulse(x), Source::Pulse(y)) => {
                            (x.delay, x.rise, x.width, x.fall, x.period)
                                == (y.delay, y.rise, y.width, y.fall, y.period)
                        }
                        _ => false,
                    }
            })
}

impl ReferenceGrid {
    /// Capture the median corner using the scalar solver's accepted steps.
    /// The scalar and packed paths share the transient configuration. The
    /// packed path always checks embedded LTE, even on a prescribed mesh.
    pub fn capture(nominal: Circuit, config: Config, stop: f64) -> Result<Self> {
        if config.method != Method::TrBdf2
            || config.uic
            || config.white_noise_seed.is_some()
            || config.tral.is_some()
            || config.flight_record_path.is_some()
            || [
                stop,
                config.initial_step,
                config.min_step,
                config.max_step,
                config.atol,
                config.rtol,
            ]
            .iter()
            .any(|&v| !v.is_finite() || v <= 0.)
        {
            return Err(error("invalid deterministic TR-BDF2 reference settings"));
        }
        let mut sim = initialize(nominal, &config)?;
        let mut times = vec![0.];
        let mut stages = Vec::new();
        let mut matrix = StageCsc::new();
        let mut symbolic = None;
        let mut previous_dt = f64::INFINITY;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            if step.method != Method::TrBdf2 || step.end <= step.start {
                return Err(error("incompatible reference step"));
            }
            let h = step.end - step.start;
            let k = 2. / (GAMMA * h);
            let mut factor = |time, dt: f64, x: &[f64], base: &[f64]| -> Result<Stage> {
                let (g, c) = sim.circuit.transient_jacobians(time, x)?;
                let (pattern, values) = matrix.pencil(&g, &c, k)?;
                let mut lu = HelixLu::analyze_with(pattern, Some(values), 1, Some(&mut symbolic))?;
                lu.factor(values)?;
                let increment = x.iter().zip(base).map(|(a, b)| a - b).collect();
                // Bound extrapolation after a short step at a breakpoint.
                let ratio = (dt / previous_dt).min(2.);
                previous_dt = dt;
                Ok(Stage {
                    time,
                    k,
                    ratio,
                    increment,
                    lu,
                })
            };
            stages.push([
                factor(step.time_at(GAMMA), GAMMA * h, &step.stage, &step.first)?,
                factor(step.end, (1. - GAMMA) * h, &step.last, &step.stage)?,
            ]);
            times.push(step.end);
            sim.recycle_step(step);
        }
        sim.finish_transient()?;
        Ok(Self {
            nominal: sim.circuit.core,
            config,
            times,
            stages,
        })
    }

    pub fn times(&self) -> &[f64] {
        &self.times
    }

    /// Build a fresh circuit as a pure function of each perturbation vector.
    /// Keep terminal order and source knot times fixed. Results follow `ids`,
    /// including repeated IDs. A scalar failure fails the entire call.
    pub fn run(
        &self,
        ids: &[u64],
        sigma: &[f64],
        options: Options,
        build: impl Fn(&[f64]) -> Result<Circuit> + Sync,
    ) -> Result<Vec<Sample>> {
        self.map_samples(ids, sigma, options, build, false, Ok)
    }

    /// Measure [delay, SNM] on the common mesh. Both callbacks must be pure.
    /// Retire each modified Newton lane independently and fail the study on
    /// any bailout. Only one pack of waveforms per worker is retained.
    pub fn run_mc(
        &self,
        c: RefGridBatchMcConfig<'_>,
        build: impl Fn(&[f64]) -> Result<Circuit> + Sync,
        measure: impl Fn(&[f64], &[Vec<f64>]) -> Result<[f64; 2]> + Sync,
    ) -> Result<RefGridBatchMcReport> {
        let invalid = |v: f64| !v.is_finite() || v < 0.;
        let mut seen = std::collections::BTreeSet::new();
        if c.ids.is_empty()
            || c.seed == 0
            || !c.sigma.iter().any(|&v| v > 0.)
            || c.ids.iter().any(|id| !seen.insert(id))
            || [c.max_delay, c.min_snm].into_iter().any(invalid)
        {
            return Err(error("invalid MC sample IDs, seed, deviations or limits"));
        }
        let options = Options {
            seed: c.seed,
            workers: c.workers,
            max_chord_iters: 64,
            chord_tol: 2e-15,
        };
        let mut samples = self.map_samples(c.ids, c.sigma, options, build, true, |s| {
            let pair = measure(&self.times, &s.waveform)?;
            if pair.into_iter().any(invalid) {
                return Err(error("invalid delay or SNM"));
            }
            Ok((s.sample_id, pair))
        })?;
        samples.sort_unstable_by_key(|s| s.0);
        let passed = samples
            .iter()
            .filter(|(_, [d, m])| *d <= c.max_delay && *m >= c.min_snm)
            .count();
        let n = samples.len() as f64;
        let p = passed as f64 / n;
        let z = 1.959_963_984_540_054;
        let a = z * z / n;
        let h = z * detmath::sqrt((p * (1. - p) + a / 4.) / n);
        let limit = |d| (p + a / 2. + d) / (1. + a);
        let lo = if passed == 0 { 0. } else { limit(-h) };
        let hi = if p == 1. { 1. } else { limit(h) };
        Ok(RefGridBatchMcReport {
            delay: mc_stats(samples.iter().map(|s| s.1[0]).collect())?,
            snm: mc_stats(samples.iter().map(|s| s.1[1]).collect())?,
            samples,
            passed,
            yield_fraction: p,
            wilson95: [lo, hi],
        })
    }

    fn map_samples<T: Send>(
        &self,
        ids: &[u64],
        sigma: &[f64],
        options: Options,
        build: impl Fn(&[f64]) -> Result<Circuit> + Sync,
        strict: bool,
        finish: impl Fn(Sample) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        if options.max_chord_iters == 0
            || !options.chord_tol.is_finite()
            || options.chord_tol <= 0.
            || sigma.iter().any(|&v| !v.is_finite() || v < 0.)
        {
            return Err(error("invalid batched MC controls or deviations"));
        }
        let batches = BranchPool::map_sweep(
            ids.len().div_ceil(LANE),
            options.workers,
            || Ok(()),
            |_, b| {
                let ids = &ids[b * LANE..ids.len().min((b + 1) * LANE)];
                let mut sims = Vec::with_capacity(ids.len());
                for &id in ids {
                    let c = build(&perturbations(options.seed, id, sigma)?)?;
                    if !same_grid(&self.nominal, &c.core) {
                        return Err(error("sample does not match the nominal circuit layout"));
                    }
                    sims.push(initialize(c, &self.config)?);
                }
                let pack = self.batch(ids, options, &mut sims, strict)?;
                pack.into_iter().map(&finish).collect::<Result<Vec<_>>>()
            },
        )?;
        Ok(batches.into_iter().flatten().collect())
    }

    fn batch(
        &self,
        ids: &[u64],
        options: Options,
        sims: &mut [Simulator],
        strict: bool,
    ) -> Result<Vec<Sample>> {
        let n = self.nominal.g.dim();
        let mut state = State::new(n);
        let mut mid = State::new(n);
        let mut end = State::new(n);
        let mut samples = Vec::with_capacity(ids.len());
        for (l, (&id, sim)) in ids.iter().zip(sims.iter()).enumerate() {
            for i in 0..n {
                state.x[i][l] = sim.x[i];
                state.q[i][l] = sim.accepted_charge()[i];
                state.f[i][l] = -sim.accepted_qdot()[i];
            }
            let mut waveform = Vec::with_capacity(self.times.len());
            waveform.push(sim.x.to_vec());
            samples.push(Sample {
                sample_id: id,
                waveform,
                bailout: None,
                chord_solves: 0,
            });
        }
        let mut batch = Batch::new(&self.nominal, sims, options);
        batch.newton = strict.then_some(sims);
        for (step, [tr, bdf]) in self.stages.iter().enumerate() {
            batch.project(self.times[step], sims, &mut state);
            batch.stage(tr, &state, None, &mut mid)?;
            batch.stage(bdf, &state, Some(&mid), &mut end)?;
            let h = bdf.time - self.times[step];
            batch.check_lte(bdf, h, [&state, &mid, &end], &self.config);
            for (l, sample) in samples.iter_mut().enumerate() {
                if batch.live[l] {
                    sample
                        .waveform
                        .push(end.x.iter().map(|row| row[l]).collect());
                }
            }
            if !batch.live.contains(&true) {
                break;
            }
            std::mem::swap(&mut state, &mut end);
        }
        // Finish the survivors before doing any scalar work. Replace the
        // entire tentative prefix, not just the suffix after the failed step.
        for (l, sample) in samples.iter_mut().enumerate() {
            sample.bailout = batch.reason[l];
            sample.chord_solves = batch.solves[l];
        }
        for (sample, sim) in samples.iter_mut().zip(sims) {
            if let Some(reason) = sample.bailout {
                if strict {
                    let id = sample.sample_id;
                    return Err(error(format!("sample {id} left grid: {reason:?}")));
                }
                sample.waveform.truncate(1);
                scalar(sim, &self.times, &mut sample.waveform)?;
            }
        }
        Ok(samples)
    }
}

fn scalar(sim: &mut Simulator, times: &[f64], out: &mut Vec<Vec<f64>>) -> Result<()> {
    let stop = times[times.len() - 1];
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        if step.end <= step.start {
            return Err(error("scalar MC step did not advance"));
        }
        while let Some(&time) = times.get(out.len()).filter(|&&t| t <= step.end) {
            let u = (time - step.start) / (step.end - step.start);
            let x: Vec<_> = (0..sim.x.len()).map(|i| step.node_at(Node(i), u)).collect();
            if !x.iter().all(|v| v.is_finite()) {
                return Err(error("non-finite scalar MC waveform"));
            }
            out.push(x);
        }
        sim.recycle_step(step);
    }
    sim.finish_transient()
}

struct State {
    x: Vec<Row>,
    f: Vec<Row>,
    q: Vec<Row>,
}

impl State {
    fn new(n: usize) -> Self {
        Self {
            x: vec![[0.; LANE]; n],
            f: vec![[0.; LANE]; n],
            q: vec![[0.; LANE]; n],
        }
    }
}

type Stamp = (usize, usize, Row);

// Keep the full-width arithmetic separate from active-column compaction.
// Inlining it into the chord loop inhibits LLVM's vectorization of the rows.
#[inline(never)]
fn product(entries: &[Stamp], x: &[Row], y: &mut [Row]) {
    y.fill([0.; LANE]);
    for (i, j, values) in entries {
        let (src, dst) = (&x[*j], &mut y[*i]);
        for l in 0..LANE {
            dst[l] += values[l] * src[l];
        }
    }
}

#[inline(never)]
fn residual(history: &[Row], f: &[Row], q: &[Row], k: f64, out: &mut [Row]) {
    for (i, row) in out.iter_mut().enumerate() {
        for (l, r) in row.iter_mut().enumerate() {
            *r = history[i][l] - (f[i][l] + k * q[i][l]);
        }
    }
}

struct Batch<'a> {
    options: Options,
    newton: Option<&'a [Simulator]>,
    models: Vec<&'a Core>,
    mos: Vec<[&'a Mos1; LANE]>,
    g: Vec<Stamp>,
    c: Vec<Stamp>,
    stamps: [LocalStamp; LANE],
    drift: Vec<Row>,
    history: Vec<Row>,
    f: Vec<Row>,
    q: Vec<Row>,
    rhs: [Vec<f64>; LANE],
    work: Vec<Row>,
    live: Mask,
    reason: [Option<Bailout>; LANE],
    solves: [usize; LANE],
}

impl<'a> Batch<'a> {
    fn new(nominal: &'a Core, sims: &'a [Simulator], options: Options) -> Self {
        let models: Vec<_> = sims.iter().map(|s| s.circuit.core.as_ref()).collect();
        let n = nominal.g.dim();
        let pack = |matrix: fn(&Core) -> &Matrix| {
            let first = matrix(nominal);
            let mut entries = Vec::with_capacity(first.nnz());
            for i in 0..n {
                for (idx, &(j, _)) in first.row(i).iter().enumerate() {
                    let mut values = [0.; LANE];
                    for (dst, m) in values.iter_mut().zip(&models) {
                        *dst = matrix(m).row(i)[idx].1;
                    }
                    entries.push((i, j, values));
                }
            }
            entries
        };
        let mos = nominal
            .mos1_group
            .iter()
            .enumerate()
            .map(|(i, (_, m))| {
                let mut lanes = [m.as_ref(); LANE];
                for (dst, model) in lanes.iter_mut().zip(&models) {
                    *dst = &model.mos1_group[i].1;
                }
                lanes
            })
            .collect();
        Self {
            options,
            newton: None,
            g: pack(|a| &a.g),
            c: pack(|a| &a.q.lin),
            models,
            mos,
            stamps: from_fn(|_| LocalStamp::with_capacity(4)),
            drift: vec![[0.; LANE]; n],
            history: vec![[0.; LANE]; n],
            f: vec![[0.; LANE]; n],
            q: vec![[0.; LANE]; n],
            rhs: from_fn(|_| vec![0.; n]),
            work: vec![[0.; LANE]; n],
            live: from_fn(|l| l < sims.len()),
            reason: [None; LANE],
            solves: [0; LANE],
        }
    }

    fn fail(&mut self, l: usize, reason: Bailout) {
        self.live[l] = false;
        self.reason[l] = Some(reason);
    }

    // At a slope change an ideal drive can instantaneously change a branch
    // current. As in the scalar integrator, conserve the left-limit charge and
    // seed TR with the right-limit flow. Keep the replay workspace pristine.
    fn project(&mut self, time: f64, sims: &[Simulator], state: &mut State) {
        for (l, sim) in sims.iter().enumerate() {
            if !self.live[l] {
                continue;
            }
            let c = &sim.circuit;
            let release = time == 0.
                && c.dc_clamps().iter().any(|n| !c.source_branch(n.0))
                && c.has_algebraic_constraints();
            if release || (sim.config.adaptive && c.capacitive_source_corner(time)) {
                let gather = |v: &[Row]| v.iter().map(|r| r[l]).collect::<Vec<_>>();
                let project = || -> Result<_> {
                    let worker = c.worker_clone()?;
                    let x = worker.jump_with_charge(
                        time,
                        &gather(&state.x),
                        &gather(&state.q),
                        &sim.config.backend,
                    )?;
                    let f = worker.flow(time, &x)?;
                    Ok((x, f))
                };
                let Ok((x, f)) = project() else {
                    self.fail(l, Bailout::Projection);
                    continue;
                };
                for i in 0..x.len() {
                    state.x[i][l] = x[i];
                    state.f[i][l] = f[i];
                    self.drift[i][l] = 0.;
                }
            }
        }
    }

    fn evaluate(&mut self, time: f64, x: &[Row], active: Mask, predictor: bool) {
        product(&self.g, x, &mut self.f);
        product(&self.c, x, &mut self.q);
        let mut lanes = [0; LANE];
        let mut count = 0;
        for (l, model) in self.models.iter().enumerate() {
            if active[l] {
                lanes[count] = l;
                count += 1;
                for (p, n, source) in &model.sources {
                    let v = source.value(time);
                    if *p != GROUND {
                        self.f[p.0][l] -= v;
                    }
                    if *n != GROUND {
                        self.f[n.0][l] += v;
                    }
                }
            }
        }
        // Evaluate the packed predictor with the solver's vectorized MOS1
        // polynomial. Corrections need only F and Q for the surviving lanes.
        for devices in &self.mos {
            let pins = |l: usize| {
                devices[l]
                    .terminals
                    .map(|p| if p == GROUND { 0. } else { x[p.0][l] })
            };
            if predictor {
                let mut out = self.stamps.iter_mut();
                let mut group: [_; LANE] = from_fn(|j| {
                    let l = lanes[j];
                    (devices[l], pins(l), out.next().unwrap())
                });
                Mos1::evaluate_batch(&mut group[..count], true);
            }
            for (&l, stamp) in lanes[..count].iter().zip(&mut self.stamps) {
                let m = devices[l];
                if !predictor {
                    m.flow(&pins(l), stamp);
                }
                for (pin, node) in m.terminals.iter().enumerate() {
                    if *node != GROUND {
                        self.f[node.0][l] += stamp.f[pin];
                        self.q[node.0][l] += stamp.q[pin];
                    }
                }
            }
        }
    }

    // Repack references, never the states. HELIX gathers into one [f64; N]
    // per pivot and performs both substitutions across the active columns.
    fn solve(&mut self, lu: &HelixLu, active: &mut Mask) {
        let mut columns = self.rhs.each_mut().map(Vec::as_mut_slice);
        let mut count = 0;
        for (l, run) in active.iter_mut().enumerate() {
            if *run && !columns[l].iter().all(|v| v.is_finite()) {
                self.live[l] = false;
                self.reason[l] = Some(Bailout::NonFinite);
                *run = false;
            }
            if *run {
                columns.swap(l, count);
                count += 1;
            }
        }
        let n = self.work.len();
        let work = self.work.as_flattened_mut();
        macro_rules! apply {
            ($width:literal) => {
                lu.solve_many::<$width>(
                    (&mut columns[..$width]).try_into().unwrap(),
                    &mut work.as_chunks_mut::<$width>().0[..n],
                )
            };
        }
        match count {
            0 => (),
            // Keep the multi-RHS arithmetic order even for singleton calls.
            1 => {
                columns[1].fill(0.);
                apply!(2)
            }
            2 => apply!(2),
            3 => apply!(3),
            4 => apply!(4),
            5 => apply!(5),
            6 => apply!(6),
            7 => apply!(7),
            _ => apply!(8),
        }
    }

    fn stage(
        &mut self,
        s: &Stage,
        old: &State,
        mid: Option<&State>,
        next: &mut State,
    ) -> Result<()> {
        const W: f64 = 1. / (GAMMA * (2. - GAMMA));
        let base = mid.unwrap_or(old);
        // Extrapolate only this lane's deviation from nominal.
        for (i, history) in self.history.iter_mut().enumerate() {
            for (l, v) in history.iter_mut().enumerate() {
                next.x[i][l] = base.x[i][l] + s.increment[i] + s.ratio * self.drift[i][l];
                let q = old.q[i][l];
                *v = match mid {
                    None => s.k * q - old.f[i][l],
                    Some(m) => s.k * (q + W * (m.q[i][l] - q)),
                };
            }
        }
        let mut active = self.live;
        for iter in 0..self.options.max_chord_iters {
            if !active.contains(&true) {
                return Ok(());
            }
            self.evaluate(s.time, &next.x, active, iter == 0);
            residual(&self.history, &self.f, &self.q, s.k, &mut self.work);
            for (l, rhs) in self.rhs.iter_mut().enumerate() {
                if active[l] {
                    for (r, row) in rhs.iter_mut().zip(&self.work) {
                        *r = row[l];
                    }
                }
            }
            // Near a switching point the nominal chord may cease to contract.
            // Refresh only the remaining lanes' tangents on this same stage.
            if let Some(sims) = self.newton.filter(|_| iter >= 8) {
                for (l, sim) in sims.iter().enumerate().filter(|(l, _)| active[*l]) {
                    let x: Vec<_> = next.x.iter().map(|r| r[l]).collect();
                    let (mut g, c) = sim.circuit.transient_jacobians(s.time, &x)?;
                    g.add_scaled(&c, s.k);
                    self.rhs[l] = crate::linear::solve(&g, &self.rhs[l], &sim.config.backend)?.0;
                }
            } else {
                self.solve(&s.lu, &mut active);
            }
            for (l, run) in active.iter_mut().enumerate() {
                if !*run {
                    continue;
                }
                self.solves[l] += 1;
                let dx = &self.rhs[l];
                if !dx.iter().all(|v| v.is_finite()) || !next.x.iter().all(|r| r[l].is_finite()) {
                    self.fail(l, Bailout::NonFinite);
                    *run = false;
                } else if dx.iter().all(|v| v.abs() <= self.options.chord_tol) {
                    // Accept the evaluated state, preserving consistent F,Q.
                    for i in 0..dx.len() {
                        self.drift[i][l] = (next.x[i][l] - base.x[i][l]) - s.increment[i];
                        next.f[i][l] = self.f[i][l];
                        next.q[i][l] = self.q[i][l];
                    }
                    *run = false;
                } else {
                    for (row, delta) in next.x.iter_mut().zip(dx) {
                        row[l] += delta;
                    }
                }
            }
        }
        for (l, run) in active.into_iter().enumerate() {
            if run {
                self.fail(l, Bailout::IterationLimit);
            }
        }
        Ok(())
    }

    fn check_lte(&mut self, s: &Stage, h: f64, [a, m, b]: [&State; 3], config: &Config) {
        // Integrate F with the quadratic through all three samples. Map the
        // embedded charge defect back to state units with the endpoint LU.
        const WM: f64 = 1. / (6. * GAMMA * (1. - GAMMA));
        const WE: f64 = (2. - 3. * GAMMA) / (6. * (1. - GAMMA));
        const W0: f64 = 1. - WM - WE;
        let mut active = self.live;
        for (l, rhs) in self.rhs.iter_mut().enumerate() {
            if active[l] {
                for (i, v) in rhs.iter_mut().enumerate() {
                    let flow = W0 * a.f[i][l] + WM * m.f[i][l] + WE * b.f[i][l];
                    *v = s.k * (b.q[i][l] - a.q[i][l] + h * flow);
                }
            }
        }
        self.solve(&s.lu, &mut active);
        for (l, run) in active.into_iter().enumerate() {
            if run {
                for (i, &v) in self.rhs[l].iter().enumerate() {
                    let scale = a.x[i][l].abs().max(m.x[i][l].abs()).max(b.x[i][l].abs());
                    if !v.is_finite() {
                        self.fail(l, Bailout::NonFinite);
                        break;
                    }
                    if !self.models[l].current_rows[i]
                        && v.abs() > config.atol + config.rtol * scale
                    {
                        self.fail(l, Bailout::LocalError);
                        break;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod finfet_union_tests {
    use super::*;
    use crate::high_sigma::{AuditConfig, AuditStatus};
    use FinfetYieldSpec::*;

    fn config() -> MixtureIsConfig<'static> {
        MixtureIsConfig {
            samples: 65_539, // three active lanes in the final pack
            workers: 1,
            min_ess: 5_000.,
            weights: &[1., 4., 5.],
            scales: &[1., 1.05],
            half_space_cover: true,
        }
    }

    fn bits(r: MixtureIsReport) -> ([u64; 6], usize) {
        let fields = [
            r.p_union,
            r.beta_union,
            r.ess,
            r.failure_ess,
            r.ci_low,
            r.ci_high,
        ];
        (fields.map(f64::to_bits), r.failures)
    }

    #[test]
    fn scalar_lanes_reports_and_verified_tails() -> Result<()> {
        let p = FinFetCmgParams::default();
        let root_area = (p.nfin * (2. * p.hfin + p.tfin) * p.l_eff).sqrt();
        let a = [0.015 * root_area, 0.];
        let sigma = a[0] / root_area;
        let on = [0.7, 0.7, 0., 0.];
        let off = [0.7, 0., 0., 0.];
        let current = |vth0, u0, bias| {
            eval_finfet_scalar(&FinFetCmgParams { vth0, u0, ..p }, bias)
                .map_or(f64::NAN, |y| y.current[0].abs())
        };
        let ion = current(p.vth0 + 5. * sigma, p.u0, on);
        let ioff = current(p.vth0 - 5. * sigma, p.u0, off);
        let shift = 4.5 * sigma;
        let specs = [
            MinIon {
                bias: on,
                limit: ion,
            },
            MaxIoff {
                bias: off,
                limit: ioff,
            },
            MaxVthShift(shift),
        ];
        let scalar = |z: &[f64], mobility: f64| {
            let v = p.vth0 + sigma * z[0];
            let u = p.u0 + mobility * z[1];
            [
                current(v, u, on) - ion,
                ioff - current(v, u, off),
                shift - (v - p.vth0).abs(),
            ]
        };
        // Vary both parameters, including exact current ties at +/-5.
        let z = [-6., -5., -4.5, -1., 0., 4.5, 5., 6.].map(|v: f64| [v, v.abs() - 5.]);
        let mobility = 0.001 * root_area;
        let limits = finfet_limits(p, [a[0], mobility], &specs)?;
        let packed = finfet_union_pack(&limits, z)?;
        for (row, point) in packed.as_chunks::<3>().0.iter().zip(z) {
            assert_eq!(
                row.map(f64::to_bits),
                scalar(&point, mobility / root_area).map(f64::to_bits)
            );
        }

        // Isolate threshold variation. The two monotone currents select
        // opposite tails. The shift limit overlaps both, so count them once.
        for (k, h, tail) in [
            (2, 5., 2.866515718791939e-7),
            (3, 4.5, 3.3976731247300604e-6),
        ] {
            let exact = 2. * tail;
            let mut proposal = Proposal::new(430, 2);
            proposal.centers = vec![vec![h, 0.], vec![-h, 0.]];
            let mut c = config();
            let reference =
                estimate_multi_spec_union_failure(&proposal, c, |z| scalar(z, 0.)[..k].to_vec())
                    .map_err(|e| error(e.label()))?;
            eprintln!("{k} specs, exact={exact:e}, {reference:?}");
            // Rank both tails by distance to their boundary in sigma units.
            let oracle = |z: &[f64]| {
                let score = z[0].abs() - h;
                let g = scalar(z, 0.);
                assert!(g[..k].iter().all(|x| x.is_finite()));
                assert_eq!(g[..k].iter().any(|&x| x < 0.), score > 0.);
                EvalOutcome::Margin(score)
            };
            let audit = proposal.audited_estimate(AuditConfig::new(60_000, 4), oracle, None)?;
            assert_eq!(audit.status, AuditStatus::Verified, "{audit:?}");
            for workers in [1, 4, 8] {
                c.workers = workers;
                let r = estimate_finfet_union_yield_batched(p, a, &specs[..k], &proposal, c)
                    .map_err(|e| error(e.label()))?;
                assert_eq!(bits(r), bits(reference));
                assert!(r.ess > c.min_ess && r.failure_ess > c.min_ess);
                assert!(r.ci_low > 0. && (r.ci_low..=r.ci_high).contains(&exact));
                assert!(r.ci_high - r.ci_low < 0.1 * exact);
                assert!((r.p_union / exact - 1.).abs() < 0.03, "{r:?}");
                assert!(audit
                    .verified_probability()
                    .is_some_and(|p| (r.ci_low..=r.ci_high).contains(&p)));
            }
        }
        Ok(())
    }

    #[test]
    fn rejects_invalid_specs_draws_and_mixtures() {
        use Reason::*;
        let mut p = Proposal::new(430, 2);
        p.centers = vec![vec![5., 0.], vec![-5., 0.]];
        let mut c = config();
        c.samples = 33;
        c.min_ess = 1.;
        let model = FinFetCmgParams::default();
        let run = |specs: &[FinfetYieldSpec], proposal: &Proposal, config| {
            estimate_finfet_union_yield_batched(model, [1e-9, 0.], specs, proposal, config)
        };
        let good = [MaxVthShift(0.1)];
        let bad = Err(UnsupportedDistribution);
        let bias = [0.7, 0.7, 0., 0.];
        assert_eq!(run(&[], &p, c), bad);
        let invalid_bias = MinIon {
            bias: [f64::NAN; 4],
            limit: 0.,
        };
        assert_eq!(run(&[invalid_bias], &p, c), bad);
        for limit in [-1., f64::NAN, f64::INFINITY] {
            for spec in [
                MinIon { bias, limit },
                MaxIoff { bias, limit },
                MaxVthShift(limit),
            ] {
                assert_eq!(run(&[good[0], spec], &p, c), bad);
            }
        }
        for invalid in [
            MixtureIsConfig { workers: 0, ..c },
            MixtureIsConfig { samples: 1, ..c },
            MixtureIsConfig {
                min_ess: f64::NAN,
                ..c
            },
            MixtureIsConfig { weights: &[], ..c },
            MixtureIsConfig {
                scales: &[0., 1.],
                ..c
            },
        ] {
            assert_eq!(run(&good, &p, invalid), bad);
        }
        let mut wrong = Proposal::new(430, 1);
        wrong.centers = p.centers.clone();
        assert_eq!(run(&good, &wrong, c), bad);
        wrong.centers = vec![vec![5.], vec![-5.]];
        assert_eq!(run(&good, &wrong, c), bad);
        assert_eq!(run(&[MaxVthShift(0.)], &p, c), Err(UnmodeledRegion));
        assert_eq!(run(&[MaxVthShift(1.)], &p, c), Err(LowEss));
        assert_eq!(
            estimate_finfet_union_yield_batched(model, [1e-9, 1e-8], &good, &p, c),
            Err(SolverFailures)
        );
        p.veto = Some(NoGradient);
        assert_eq!(run(&good, &p, c), Err(NoGradient));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::high_sigma::{beta, AuditConfig, AuditStatus, EvalOutcome::*, Proposal};

    const DT: f64 = 1. / (1u64 << 41) as f64;
    const STOP: f64 = 48. * DT;
    const MC: RefGridBatchMcConfig<'static> = RefGridBatchMcConfig {
        ids: &[0],
        seed: 0x4406_0000_0002,
        workers: 1,
        sigma: &[0.002; 2],
        max_delay: 4.975e-12,
        min_snm: 0.3455,
    };

    fn inverter(d: &[f64]) -> Result<Circuit> {
        use crate::{CircuitBuilder, MosType::*};
        let mut b = CircuitBuilder::new();
        let [gate, load, dc, rail] = ["in", "out", "dc", "vdd"].map(|s| b.node(s));
        b.voltage(rail, GROUND, Source::Dc(1.));
        b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.), (STOP, 1.)]));
        b.capacitor(load, GROUND, 1e-15);
        for out in [load, dc] {
            for (kind, src, dv) in [(Nmos, GROUND, d[0]), (Pmos, rail, d[1])] {
                b.mos1(Mos1 {
                    kp: 1e-3,
                    vth: 0.25 + dv,
                    lambda: 0.6,
                    isat: 0.,
                    ..Mos1::level1(kind, [out, gate, src, src])
                });
            }
        }
        b.set_newton_tolerances(1e-13, 1e-18, 1e-14)?;
        b.build()
    }

    fn grid() -> Result<ReferenceGrid> {
        let config = Config {
            initial_step: DT,
            max_step: DT,
            adaptive: false,
            atol: 1e-3,
            ..Config::default()
        };
        ReferenceGrid::capture(inverter(&[0.; 2])?, config, STOP)
    }

    fn metrics(t: &[f64], wave: &[Vec<f64>]) -> Result<[f64; 2]> {
        let i = wave
            .windows(2)
            .position(|w| w[0][1] > 0.5 && w[1][1] <= 0.5)
            .ok_or_else(|| error("missing falling edge"))?;
        let u = (wave[i][1] - 0.5) / (wave[i][1] - wave[i + 1][1]);
        let delay = t[i] + u * (t[i + 1] - t[i]) - STOP / 2.;
        // The unloaded copy sweeps the static transfer f. Swapping the two
        // thresholds in the opposite SRAM half gives 1-f(1-x). In rotated
        // butterfly coordinates the signed square side is x+f(x)-1.
        let (mut high, mut snm) = (0_f64, 0_f64);
        for x in wave {
            let side = x[0] + x[2] - 1.;
            high = high.max(side);
            snm = snm.max(high.min(-side));
        }
        Ok([delay, snm])
    }

    #[test]
    fn refgrid_10k_scalar_and_permutations() -> Result<()> {
        let g = grid()?;
        let mut ids: Vec<_> = (0..10_000).collect();
        let run = |ids: &[u64], workers| {
            let c = RefGridBatchMcConfig { ids, workers, ..MC };
            g.run_mc(c, inverter, metrics)
        };
        let r = run(&ids, 1)?;
        assert_eq!(r.samples.len(), ids.len());
        let mut hits = 0;
        let mut exact = Vec::new();
        for (&id, &(i, pair)) in ids.iter().zip(&r.samples) {
            assert_eq!(i, id);
            let d = perturbations(MC.seed, id, MC.sigma)?;
            let mut sim = initialize(inverter(&d)?, &g.config)?;
            let mut w = vec![sim.x.to_vec()];
            scalar(&mut sim, g.times(), &mut w)?;
            let want = metrics(g.times(), &w)?;
            assert!((pair[0] - want[0]).abs() < 1e-25, "delay {id}");
            assert!((pair[1] - want[1]).abs() < 1e-13, "SNM {id}");
            hits += usize::from(want[0] <= MC.max_delay && want[1] >= MC.min_snm);
            exact.push(want);
        }
        let values = |s: McStats| [s.mean, s.std_dev, s.p1, s.p50, s.p99];
        for (k, s) in [r.delay, r.snm].into_iter().enumerate() {
            let mut x: Vec<_> = exact.iter().map(|v| v[k]).collect();
            x.sort_by(f64::total_cmp);
            let mean = x.iter().sum::<f64>() / 1e4;
            let std = (x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / 1e4).sqrt();
            let q = |i: usize, u: f64| (1. - u) * x[i] + u * x[i + 1];
            let want = [mean, std, q(99, 0.99), q(4999, 0.5), q(9899, 0.01)];
            for (a, b) in values(s).into_iter().zip(want) {
                assert!((a - b).abs() < if k == 0 { 1e-25 } else { 1e-13 });
            }
        }
        assert_eq!(r.passed, hits);
        assert_eq!(r.yield_fraction, hits as f64 / 1e4);
        let z95 = 1.959_963_984_540_054;
        for (q, z) in r.wilson95.into_iter().zip([-z95, z95]) {
            assert!(((q - r.yield_fraction) / (q * (1. - q) / 1e4).sqrt() - z).abs() < 1e-13);
        }
        let bits = |a: &RefGridBatchMcReport| {
            let stats = [a.delay, a.snm].map(|s| values(s).map(f64::to_bits));
            let ci = a.wilson95.map(f64::to_bits);
            (stats, a.yield_fraction.to_bits(), ci)
        };
        let reversed: Vec<_> = ids.iter().rev().copied().collect();
        ids.sort_by_cached_key(|&id| philox(40, id, 0));
        for (order, workers) in [(&reversed, 1), (&reversed, 4), (&reversed, 8), (&ids, 8)] {
            let replay = run(order, workers)?;
            assert_eq!(bits(&r), bits(&replay));
            assert_eq!(r, replay);
        }
        for chunk in ids.chunks(127).rev() {
            for (id, x) in run(chunk, 1)?.samples {
                let expected = r.samples[id as usize].1;
                assert_eq!(x.map(f64::to_bits), expected.map(f64::to_bits));
            }
        }
        Ok(())
    }

    #[test]
    fn refgrid_invalid_campaigns_fail_closed() -> Result<()> {
        let g = grid()?;
        let reject = |c: RefGridBatchMcConfig<'_>| assert!(g.run_mc(c, inverter, metrics).is_err());
        reject(RefGridBatchMcConfig { ids: &[], ..MC });
        reject(RefGridBatchMcConfig { ids: &[7, 7], ..MC });
        reject(RefGridBatchMcConfig { workers: 0, ..MC });
        reject(RefGridBatchMcConfig { seed: 0, ..MC });
        reject(RefGridBatchMcConfig { sigma: &[], ..MC });
        for v in [f64::NAN, f64::INFINITY, -1.] {
            let sigma = &[v, 1.];
            reject(RefGridBatchMcConfig { sigma, ..MC });
            reject(RefGridBatchMcConfig { max_delay: v, ..MC });
            reject(RefGridBatchMcConfig { min_snm: v, ..MC });
            assert!(g.run_mc(MC, inverter, |_, _| Ok([v, 0.])).is_err());
        }
        Ok(())
    }

    fn margin_bits(y: EvalOutcome) -> u64 {
        let Margin(m) = y else {
            panic!("unexpected censored cell")
        };
        assert!(m.is_finite());
        m.to_bits()
    }

    #[test]
    fn finfet_scalar_cards_and_thread_replays_match_bitwise() -> Result<()> {
        use crate::MosType::{Nmos, Pmos};
        let seed = 0x4306_0000_0007;
        let mut ids: Vec<_> = (0..111).map(|i| (1 << 35) + i * 19).collect();
        ids.extend([u64::MAX, ids[3]]);
        let a = [1e-9, 7e-11];
        for (polarity, bias, limit) in [
            (Nmos, [0.72, 0.53, 0.05, -0.02], 0.),
            (Pmos, [0.62, 0.29, 0.7, 0.73], 4e-5),
        ] {
            let p = FinFetCmgParams {
                polarity,
                temp_k: 337.,
                nfin: 4.,
                ..Default::default()
            };
            let mc = BatchedFinfetMc::new(p, bias, a, limit)?;
            let area = p.nfin * (2. * p.hfin + p.tfin) * p.l_eff;
            let mut reference = Vec::new();
            let mut cards = Vec::new();
            for &id in &ids {
                let delta = perturbations(seed, id, &a.map(|c| c / area.sqrt()))?;
                let mut card = p;
                card.vth0 += delta[0];
                card.u0 += delta[1];
                cards.push([card.vth0, card.u0]);
                let idrain = eval_finfet_scalar(&card, bias)?.current[0];
                reference.push((limit - idrain.abs()).to_bits());
            }
            assert_ne!(reference[0], reference[1]);
            // Exercise the packed path without allowing scalar recovery.
            let (packs, _) = cards.as_chunks::<LANE>();
            for (&pack, bits) in packs.iter().zip(reference.chunks(LANE)) {
                assert_eq!(mc.packed(pack)?.map(margin_bits), bits);
            }
            let replay = |ids: &[u64], workers| -> Result<Vec<_>> {
                let run = mc.run(ids, seed, workers)?;
                Ok(run.into_iter().map(margin_bits).collect())
            };
            for workers in [1, 4, 8] {
                assert_eq!(replay(&ids, workers)?, reference);
            }
            ids.reverse();
            reference.reverse();
            assert_eq!(replay(&ids, 4)?, reference);
        }
        Ok(())
    }

    #[test]
    fn finfet_censors_only_invalid_lanes() -> Result<()> {
        let p = FinFetCmgParams::default();
        let bias = [0.4, 0.5, 0., 0.];
        for bad in [-1., f64::INFINITY, f64::NAN] {
            assert!(BatchedFinfetMc::new(p, bias, [0., bad], 0.).is_err());
            assert!(BatchedFinfetMc::new(p, bias, [0.; 2], bad).is_err());
        }
        let mc = BatchedFinfetMc::new(p, bias, [1e-9, 7e-11], 1e-5)?;
        assert!(mc.run(&[1], 0, 0).is_err());
        for bad in [&[][..], &[1.], &[0.; 18], &[0., f64::NAN]] {
            assert_eq!(mc.worst_margin(bad), NonConvergent);
        }
        let mut z = [[1., -1.]; LANE];
        let nominal = mc.worst_margin(&z[0]);
        for invalid in [[0., -100.], [0., 1e200], [1e8, 0.]] {
            z[3] = invalid;
            let mut expected = [nominal; LANE];
            expected[3] = NonConvergent;
            assert_eq!(mc.margins(z), expected);
            assert_eq!(mc.worst_margin(z.as_flattened()), NonConvergent);
            assert_eq!(mc.worst_margin(&z.as_flattened()[..6]), nominal);
        }
        Ok(())
    }

    #[test]
    fn finfet_audited_four_and_five_sigma_array_tails() -> Result<()> {
        let p = FinFetCmgParams::default();
        let bias = [0.08, 0.48, 0., 0.];
        // Isolate each monotone axis. Set the current limit on a scalar
        // card so 1 - (1 - P(cell))^8 equals the target Gaussian tail.
        for (axis, exact) in [(0, 3.167124183311992e-5_f64), (1, 2.866515718791939e-7)] {
            let b = beta(-((-exact).ln_1p() / LANE as f64).exp_m1());
            let mut card = p;
            let (a, shift) = if axis == 0 {
                card.vth0 += b * 0.015;
                ([0.015, 0.], b)
            } else {
                card.u0 -= b * 0.001;
                ([0., 0.001], -b)
            };
            let limit = eval_finfet_scalar(&card, bias)?.current[0];
            let area = p.nfin * (2. * p.hfin + p.tfin) * p.l_eff;
            let mc = BatchedFinfetMc::new(p, bias, a.map(|v| v * area.sqrt()), limit)?;
            let mut proposal = Proposal::new(430, 2 * LANE);
            for i in 0..LANE {
                let mut center = vec![0.; 2 * LANE];
                center[2 * i + axis] = shift;
                proposal.centers.push(center);
            }
            let audit = |workers| {
                let cfg = AuditConfig::new(20_000, workers);
                proposal.audited_estimate(cfg, |z| mc.worst_margin(z), None)
            };
            let r = audit(1)?;
            eprintln!(
                "target {exact:e}, IS {:e}, subset {:e}",
                r.importance.estimate.p, r.subset.estimate.p
            );
            assert_eq!(r.status, AuditStatus::Verified, "{r:?}");
            assert_eq!(r.verified_probability(), Some(r.importance.estimate.p));
            for (e, tol) in [(r.importance.estimate, 0.08), (r.subset.estimate, 0.35)] {
                assert_eq!(e.censored, 0);
                assert!((e.p / exact - 1.).abs() < tol, "{e:?}");
            }
            for workers in [4, 8] {
                assert_eq!(r, audit(workers)?);
            }
        }
        Ok(())
    }

    #[test]
    fn philox_known_answers_and_draw_prefix() -> Result<()> {
        assert_eq!(
            philox(0, 0, 0),
            [0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8]
        );
        assert_eq!(
            philox(u64::MAX, u64::MAX, u64::MAX),
            [0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd]
        );
        let x = perturbations(5, 7, &[1.; 9])?;
        assert_eq!(x[..5], perturbations(5, 7, &[1.; 5])?);
        assert_ne!(x, perturbations(5, 7 + (1 << 32), &[1.; 9])?);
        assert_ne!(x, perturbations(5 + (1 << 32), 7, &[1.; 9])?);
        Ok(())
    }

    #[test]
    fn nonfinite_residual_retires_only_its_column() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        let node = b.node("out");
        b.resistor(node, GROUND, 1000.);
        b.capacitor(node, GROUND, 1e-12);
        let c = b.build()?;
        let config = Config::default();
        let grid = ReferenceGrid::capture(c.clone(), config.clone(), config.initial_step)?;
        let sims = (0..LANE)
            .map(|_| initialize(c.clone(), &config))
            .collect::<Result<Vec<_>>>()?;
        let mut batch = Batch::new(&grid.nominal, &sims, Options::default());
        let mut old = State::new(1);
        old.f[0][3] = f64::NAN;
        old.f[0][6] = 1e-6;
        let mut mid = State::new(1);
        let stage = &grid.stages[0][0];
        batch.stage(stage, &old, None, &mut mid)?;
        for l in 0..LANE {
            assert_eq!(batch.live[l], l != 3);
            assert_eq!(batch.reason[l], (l == 3).then_some(Bailout::NonFinite));
        }
        assert_eq!(batch.solves, [1, 1, 1, 0, 1, 1, 2, 1]);
        let expected = -1e-6 / (1e-3 + stage.k * 1e-12);
        assert!((mid.x[0][6] - expected).abs() <= expected.abs() * 1e-14);
        Ok(())
    }
}
