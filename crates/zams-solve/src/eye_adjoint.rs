//! Fixed-clock NRZ eye sensitivities on an accepted TR-BDF2 trajectory.
//!
//! The bit labels, clock, threshold and mesh are held fixed. Strobes use
//! the endpoint interpolant of [crate::adjoint::TransientObjective::Sample].
//! Crossings use the quadratic through both endpoints and the implicit stage.
//! For a smooth eye there are three scalar reverse objectives, independent of
//! parameter and edge counts. Width is the negative of the jitter pullback.
//! A tie needs one gradient per active observation, shared across its pairs.

use crate::adjoint::{
    checked_slew, step_roots, AdjointSteps, AdjointTape, CrossingDirection, CrossingSpec,
    LuTemplatePool, TransientParameter,
};
use crate::checkpoint_sens::MosPartial;
use crate::{
    error, Circuit, DcMismatchDerivative, LocalStamp, Method, Node, Quadratic, Result, Simulator,
    GAMMA, GROUND,
};

/// One labeled symbol per UI, starting at the simulator's entry time.
/// Fold crossings into one UI starting at the sampling strobe. The earliest
/// and latest phases bound a single transition band, including any ringing.
/// A crossing within `tie_tol_s` of either end closes the eye at the strobe.
/// The two absolute tie tolerances have different physical units.
#[derive(Clone, Copy, Debug)]
pub struct EyeSpec<'a> {
    pub node: Node,
    /// Expected received bits, including repeated bits.
    pub bits: &'a [bool],
    pub ui_s: f64,
    /// Seconds from the start of each UI, in [0, ui_s).
    pub t_sample_offset: f64,
    pub v_th: f64,
    pub tie_tol_v: f64,
    pub tie_tol_s: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct EyeCrossing {
    pub time_s: f64,
    /// Seconds since the preceding sampling strobe, modulo one UI.
    pub phase_s: f64,
    /// Zero-based UI containing the crossing, measured from the tape start.
    pub ui: usize,
    pub direction: CrossingDirection,
}

/// All indices are zero-based. Crossing indices refer to [EyeReport::crossings]
/// so that ringing can produce several distinct events in the same UI.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Active {
    Height { one_ui: usize, zero_ui: usize },
    Timing { latest: usize, earliest: usize },
    AllCrossings,
}

#[derive(Clone, Debug)]
pub struct ActiveGradient {
    pub active: Active,
    /// Signed physical derivatives in request order.
    pub parameters: Vec<DcMismatchDerivative>,
}

#[derive(Clone, Debug)]
pub enum EyeGradient {
    Smooth(ActiveGradient),
    /// Every active pair, in chronological order within each extremum.
    /// Their convex hull is the Clarke set at an exact tie. A positive
    /// tolerance also includes competing branches near the extremum.
    TieBundle(Vec<ActiveGradient>),
}

impl EyeGradient {
    pub fn branches(&self) -> &[ActiveGradient] {
        match self {
            Self::Smooth(branch) => std::slice::from_ref(branch),
            Self::TieBundle(branches) => branches,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Culprit {
    pub parameter_index: usize,
    /// Maximum absolute nominal times derivative over all active pairs.
    pub score: f64,
}

#[derive(Clone, Debug)]
pub struct EyeMetric {
    pub value: f64,
    pub gradient: EyeGradient,
    /// Descending fractional-perturbation impact, then ascending parameter index.
    pub culprits: Vec<Culprit>,
}

impl EyeMetric {
    fn new(value: f64, mut branches: Vec<ActiveGradient>) -> Result<Self> {
        let mut culprits: Vec<_> = (0..branches[0].parameters.len())
            .map(|parameter_index| Culprit {
                parameter_index,
                score: 0.,
            })
            .collect();
        for branch in &branches {
            for (p, rank) in branch.parameters.iter().zip(&mut culprits) {
                let score = (p.nominal * p.derivative).abs();
                if !score.is_finite() {
                    return Err(error("non-finite eye sensitivity or ranking"));
                }
                rank.score = rank.score.max(score);
            }
        }
        culprits.sort_by(|a, b| b.score.total_cmp(&a.score));
        let gradient = if branches.len() == 1 {
            EyeGradient::Smooth(branches.remove(0))
        } else {
            EyeGradient::TieBundle(branches)
        };
        Ok(Self {
            value,
            gradient,
            culprits,
        })
    }

    fn width(&self, width_s: f64) -> Self {
        let mut width = self.clone();
        width.value = width_s;
        let branches = match &mut width.gradient {
            EyeGradient::Smooth(branch) => std::slice::from_mut(branch),
            EyeGradient::TieBundle(branches) => branches.as_mut_slice(),
        };
        for branch in branches {
            for p in &mut branch.parameters {
                p.derivative = -p.derivative;
            }
        }
        width
    }
}

#[derive(Debug)]
pub struct EyeReport {
    /// Volts.
    pub eye_height: EyeMetric,
    /// Crossing-free interval containing the strobe, in seconds. Its width
    /// is one UI minus the span of the single band of strobe-relative phases.
    pub eye_width: EyeMetric,
    /// Peak-to-peak deterministic jitter in seconds.
    pub peak_to_peak_jitter: EyeMetric,
    /// Mean rising phase minus mean falling phase in seconds.
    pub dcd: EyeMetric,
    pub crossings: Vec<EyeCrossing>,
}

// A local linear functional of one node at [left, TR stage, right].
#[derive(Clone, Copy)]
struct Seed {
    left: usize,
    weights: [f64; 3],
}

impl Seed {
    fn scaled(self, scale: f64) -> Self {
        Self {
            weights: self.weights.map(|w| scale * w),
            ..self
        }
    }
}

#[derive(Clone, Copy)]
struct Site {
    index: usize,
    value: f64,
    seed: Seed,
}

struct Extremes {
    value: f64,
    positive: Vec<Site>,
    negative: Vec<Site>,
}

impl Extremes {
    fn select(mut positive: Vec<Site>, mut negative: Vec<Site>, tol: f64, height: bool) -> Self {
        let min = |sites: &[Site]| sites.iter().map(|s| s.value).fold(f64::INFINITY, f64::min);
        let max = |sites: &[Site]| {
            sites
                .iter()
                .map(|s| s.value)
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let (p, n) = if height {
            (min(&positive), max(&negative))
        } else {
            (max(&positive), min(&negative))
        };
        positive.retain(|s| (s.value - p).abs() <= tol);
        negative.retain(|s| (s.value - n).abs() <= tol);
        Self {
            value: p - n,
            positive,
            negative,
        }
    }

    fn objectives(&self, goals: &mut Vec<Vec<Seed>>) {
        if let ([p], [n]) = (&self.positive[..], &self.negative[..]) {
            goals.push(vec![p.seed, n.seed.scaled(-1.)]);
        } else {
            goals.extend(
                self.positive
                    .iter()
                    .chain(&self.negative)
                    .map(|s| vec![s.seed]),
            );
        }
    }

    fn metric(
        &self,
        gradients: &mut impl Iterator<Item = Vec<DcMismatchDerivative>>,
        active: impl Fn(usize, usize) -> Active,
    ) -> Result<EyeMetric> {
        if let ([p], [n]) = (&self.positive[..], &self.negative[..]) {
            return EyeMetric::new(
                self.value,
                vec![ActiveGradient {
                    active: active(p.index, n.index),
                    parameters: gradients.next().unwrap(),
                }],
            );
        }
        let plus: Vec<_> = gradients.take(self.positive.len()).collect();
        let minus: Vec<_> = gradients.take(self.negative.len()).collect();
        let mut branches = Vec::new();
        for (p, gp) in self.positive.iter().zip(plus) {
            for (n, gn) in self.negative.iter().zip(&minus) {
                let parameters = gp
                    .iter()
                    .zip(gn)
                    .map(|(a, b)| DcMismatchDerivative {
                        nominal: a.nominal,
                        derivative: a.derivative - b.derivative,
                    })
                    .collect();
                branches.push(ActiveGradient {
                    active: active(p.index, n.index),
                    parameters,
                });
            }
        }
        EyeMetric::new(self.value, branches)
    }
}

type Sample<'a> = (f64, &'a [f64]);

// A value-only run can recycle each step immediately. The tape uses the
// same scan, with the sample indices and weights retained for its pullback.
struct EyeScan<'a> {
    spec: &'a EyeSpec<'a>,
    start: f64,
    atol: f64,
    previous: Option<f64>,
    incoming: Option<f64>,
    ones: Vec<Site>,
    zeros: Vec<Site>,
    crossings: Vec<EyeCrossing>,
    phases: Vec<Site>,
}

struct Measurements {
    height: Extremes,
    jitter: Extremes,
    width_s: f64,
    distortion: f64,
    crossings: Vec<EyeCrossing>,
    dcd: Vec<Seed>,
}

impl<'a> EyeScan<'a> {
    fn new(spec: &'a EyeSpec<'a>, start: f64, atol: f64) -> Self {
        Self {
            spec,
            start,
            atol,
            previous: None,
            incoming: None,
            ones: Vec::new(),
            zeros: Vec::new(),
            crossings: Vec::new(),
            phases: Vec::new(),
        }
    }

    fn observe(&mut self, left: usize, t: f64, end: f64, volts: [f64; 3]) -> Result<()> {
        let spec = self.spec;
        let h = end - t;
        // A step can span several strobes. A shared endpoint belongs to
        // the incoming step, including for the adjoint's interpolation seed.
        let mut index = self.ones.len() + self.zeros.len();
        while let Some(&bit) = spec.bits.get(index) {
            let time = self.start + index as f64 * spec.ui_s + spec.t_sample_offset;
            if time > end {
                break;
            }
            if self.previous.is_some_and(|prev| time <= prev) {
                return Err(error("unresolved eye sample time"));
            }
            self.previous = Some(time);
            let wa = (end - time) / h;
            let wb = (time - t) / h;
            let value = wa * volts[0] + wb * volts[2];
            if !value.is_finite() {
                return Err(error("non-finite eye sample"));
            }
            let rail = if bit { &mut self.ones } else { &mut self.zeros };
            rail.push(Site {
                index,
                value,
                seed: Seed {
                    left,
                    weights: [wa, 0., wb],
                },
            });
            index += 1;
        }
        let [a, m, b] = volts.map(|v| v - spec.v_th);
        let p = Quadratic::through(a, m, b, GAMMA);
        if ![p.a, p.b, p.c].iter().all(|v| v.is_finite()) || p.grazing(16. * self.atol) {
            return Err(error("grazing or non-finite eye crossing"));
        }
        if let Some(slope) = self.incoming.take() {
            if (p.b / h - slope).abs() > 1e-10 * slope.abs() {
                return Err(error("grazing or corner crossing at an eye step boundary"));
            }
        } else if a == 0. {
            return Err(error("eye starts on the threshold"));
        }
        for u in step_roots(p, m, b, GAMMA)? {
            if u == 0. && a == 0. {
                continue;
            }
            let slope = 2. * p.a * u + p.b;
            if slope.abs() <= 16. * self.atol {
                return Err(error("grazing eye crossing"));
            }
            let slew = checked_slew(slope, h)?;
            if u == 1. && b == 0. {
                self.incoming = Some(slew);
            }
            let time_s = if u == 1. { end } else { t + u * h };
            let delta = time_s - self.start;
            let ui = (delta / spec.ui_s).floor();
            let from_strobe = delta - spec.t_sample_offset;
            let phase_s = from_strobe.rem_euclid(spec.ui_s);
            // A rounded strobe time can have a nonzero remainder even
            // when it coincides exactly with the sampled instant.
            let nearest = (from_strobe / spec.ui_s).round();
            if phase_s <= spec.tie_tol_s
                || phase_s >= spec.ui_s - spec.tie_tol_s
                || time_s == self.start + nearest * spec.ui_s + spec.t_sample_offset
            {
                return Err(error(
                    "closed eye: invalid width (crossing within strobe tolerance)",
                ));
            }
            let direction = if slope > 0. {
                CrossingDirection::Rising
            } else {
                CrossingDirection::Falling
            };
            // Implicit root shift dt = -h * sum_j L_j(u) dV_j / dg/du.
            let weights = [
                (u - GAMMA) * (u - 1.) / GAMMA,
                u * (u - 1.) / (GAMMA * (GAMMA - 1.)),
                u * (u - GAMMA) / (1. - GAMMA),
            ]
            .map(|w| (-h / slope) * w);
            self.phases.push(Site {
                index: self.crossings.len(),
                value: phase_s,
                seed: Seed { left, weights },
            });
            self.crossings.push(EyeCrossing {
                ui: ui as usize,
                time_s,
                phase_s,
                direction,
            });
        }
        Ok(())
    }

    fn finish(self) -> Result<Measurements> {
        let spec = self.spec;
        if self.ones.len() + self.zeros.len() != spec.bits.len() {
            return Err(error("unresolved eye sample time"));
        }
        let height = Extremes::select(self.ones, self.zeros, spec.tie_tol_v, true);
        if !height.value.is_finite() || height.value <= 0. {
            return Err(error("closed eye: non-positive or non-finite eye height"));
        }
        if self.incoming.is_some() {
            return Err(error("eye ends on the threshold"));
        }
        let crossings = self.crossings;
        let phases = self.phases;
        let rising = crossings
            .iter()
            .filter(|e| e.direction == CrossingDirection::Rising)
            .count();
        let falling = crossings.len() - rising;
        if rising == 0 || falling == 0 {
            return Err(error(
                "closed eye: missing rising or falling threshold crossings",
            ));
        }
        let mut sums = [0.; 2];
        let mut dcd = Vec::with_capacity(phases.len());
        for (phase, edge) in phases.iter().zip(&crossings) {
            let scale = if edge.direction == CrossingDirection::Rising {
                sums[0] += phase.value;
                1. / rising as f64
            } else {
                sums[1] += phase.value;
                -1. / falling as f64
            };
            dcd.push(phase.seed.scaled(scale));
        }
        let distortion = sums[0] / rising as f64 - sums[1] / falling as f64;
        let jitter = Extremes::select(phases.clone(), phases, spec.tie_tol_s, false);
        let width_s = spec.ui_s - jitter.value;
        if !width_s.is_finite() || width_s <= 0. || !distortion.is_finite() {
            return Err(error("closed eye: invalid width or duty-cycle distortion"));
        }
        Ok(Measurements {
            height,
            jitter,
            width_s,
            distortion,
            crossings,
            dcd,
        })
    }
}

impl EyeSpec<'_> {
    /// Advance one word without storing an adjoint tape. Return height (V),
    /// width, peak-to-peak jitter and duty-cycle distortion (all times in s).
    /// The work limit counts accepted steps, independent of circuit size.
    pub fn values(&self, sim: &mut Simulator, max_steps: usize) -> Result<[f64; 4]> {
        let stop = self.stop(sim.time, sim.x.len())?;
        if sim.config.method != Method::TrBdf2 {
            return Err(error("eye requires TR-BDF2"));
        }
        let mut steps = AdjointSteps::new(sim, stop)?;
        let mut scan = EyeScan::new(self, sim.time, sim.config.atol);
        let circuit = sim.circuit.clone();
        for count in 0..max_steps {
            if sim.time >= stop {
                break;
            }
            let (step, _) = steps.advance(sim, &circuit)?;
            if step.method != Method::TrBdf2 {
                return Err(error("eye requires TR-BDF2 on every step"));
            }
            let i = self.node.0;
            let volts = [step.first[i], step.stage[i], step.last[i]];
            scan.observe(2 * count, step.start, step.end, volts)?;
            sim.recycle_step(step);
        }
        if sim.time < stop {
            return Err(error("eye transient step budget exceeded"));
        }
        let m = scan.finish()?;
        Ok([m.height.value, m.width_s, m.jitter.value, m.distortion])
    }

    fn stop(&self, start: f64, n: usize) -> Result<f64> {
        let stop = start + self.bits.len() as f64 * self.ui_s;
        if self.node.0 >= n
            || ![self.ui_s, self.v_th, self.tie_tol_v, self.tie_tol_s, stop]
                .iter()
                .all(|v| v.is_finite())
            || !(0. ..self.ui_s).contains(&self.t_sample_offset)
            || self.tie_tol_v < 0.
            || self.tie_tol_s < 0.
        {
            return Err(error("invalid eye node, clock, threshold or tie tolerance"));
        }
        if !self.bits.contains(&true) || !self.bits.contains(&false) {
            return Err(error("closed eye: both bit labels are required"));
        }
        Ok(stop)
    }
}

/// Record one labeled word and return its eye metrics and sensitivities.
/// Use [EyeTape] directly to reuse the trajectory at several sample phases.
pub fn eye_adjoint(
    sim: &mut Simulator,
    spec: &EyeSpec<'_>,
    params: &[TransientParameter],
    workers: usize,
) -> Result<EyeReport> {
    let stop = spec.stop(sim.time, sim.x.len())?;
    if workers == 0 {
        return Err(error("eye adjoint needs at least one worker"));
    }
    EyeTape::record(sim, stop)?.gradient(spec, params, workers)
}

/// A reusable [AdjointTape] with the entry circuit and initialization mode
/// needed to differentiate MOS1 thresholds at its recorded stage biases.
pub struct EyeTape {
    tape: AdjointTape,
    circuit: Circuit,
    dc: bool,
    projected: bool,
    atol: f64,
}

impl EyeTape {
    /// Advance to an absolute stop time without adding sampling breakpoints.
    /// Use TR-BDF2 throughout. [AdjointTape::record] startup restrictions apply.
    pub fn record(sim: &mut Simulator, stop: f64) -> Result<Self> {
        if sim.config.method != Method::TrBdf2 {
            return Err(error("eye sensitivity requires TR-BDF2"));
        }
        let first = sim.stats.accepted;
        let circuit = sim.circuit.clone();
        let dc = sim.at_initial_dc();
        let projected = !dc && sim.adjoint_dc_bias().is_some();
        let atol = sim.config.atol;
        let tape = AdjointTape::record(sim, stop)?;
        if tape.samples().len() != 1 + 2 * (sim.stats.accepted - first) as usize {
            return Err(error("eye sensitivity requires TR-BDF2 on every step"));
        }
        Ok(Self {
            tape,
            circuit,
            dc,
            projected,
            atol,
        })
    }

    /// The original forward record, for companion measurements on the same grid.
    pub fn tape(&self) -> &AdjointTape {
        &self.tape
    }

    /// The labels must span the recording. The clock epoch is its start.
    /// Parameters follow [AdjointTape::stage_gradient]. Signed MOS1 .vto
    /// and .vth0 additionally support intrinsic charge and DC or fixed entry.
    /// Projected startup and separate Meyer rate rows are rejected for VTO.
    pub fn gradient(
        &self,
        spec: &EyeSpec<'_>,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<EyeReport> {
        let samples: Vec<_> = self.tape.samples().collect();
        let stop = spec.stop(samples[0].0, samples[0].1.len())?;
        if workers == 0 || (stop - samples.last().unwrap().0).abs() > 4. * f64::EPSILON * stop.abs()
        {
            return Err(error(
                "eye requires a full labeled interval and at least one worker",
            ));
        }
        let mut scan = EyeScan::new(spec, samples[0].0, self.atol);
        for left in (0..samples.len() - 1).step_by(2) {
            let volts = [left, left + 1, left + 2].map(|i| samples[i].1[spec.node.0]);
            scan.observe(left, samples[left].0, samples[left + 2].0, volts)?;
        }
        let Measurements {
            height,
            jitter,
            width_s,
            distortion,
            crossings,
            dcd,
        } = scan.finish()?;
        // One value-only CrossingSpec scan checks ownership and the tape's
        // recorded slope tolerance through the last edge. No solve per edge.
        let mut last = CrossingSpec::new(spec.node, spec.v_th, CrossingDirection::Either);
        last.occurrence = crossings.len();
        if self.tape.crossing_gradient(&last, &[], workers)?.time
            != crossings.last().unwrap().time_s
        {
            return Err(error("inconsistent eye crossing sequence"));
        }
        let mut goals = vec![dcd];
        height.objectives(&mut goals);
        jitter.objectives(&mut goals);
        let mut gradients = self
            .gradients(&samples, &goals, spec.node, params, workers)?
            .into_iter();
        let dcd = EyeMetric::new(
            distortion,
            vec![ActiveGradient {
                active: Active::AllCrossings,
                parameters: gradients.next().unwrap(),
            }],
        )?;
        let eye_height = height.metric(&mut gradients, |one_ui, zero_ui| Active::Height {
            one_ui,
            zero_ui,
        })?;
        let peak_to_peak_jitter = jitter.metric(&mut gradients, |latest, earliest| {
            Active::Timing { latest, earliest }
        })?;
        Ok(EyeReport {
            eye_height,
            eye_width: peak_to_peak_jitter.width(width_s),
            peak_to_peak_jitter,
            dcd,
            crossings,
        })
    }

    fn threshold_axis(
        &self,
        index: usize,
        param: &TransientParameter,
    ) -> Result<Option<ThresholdAxis>> {
        let TransientParameter::Primitive(name) = param else {
            return Ok(None);
        };
        let Some((device, axis)) = name.rsplit_once('.') else {
            return Ok(None);
        };
        if !axis.eq_ignore_ascii_case("vto") && !axis.eq_ignore_ascii_case("vth0") {
            return Ok(None);
        }
        let Some(mos) = self.circuit.mos1_instance(device) else {
            return Ok(None);
        };
        if mos.meyer_cox != 0. || self.projected {
            return Err(error(
                "eye VTO requires intrinsic MOS1 charge and DC or fixed entry",
            ));
        }
        Ok(Some(ThresholdAxis {
            index,
            partial: MosPartial::new(mos, None, "vto", 1.)
                .ok_or_else(|| error(format!("unsupported MOS1 threshold {name}")))?,
            rows: mos.terminals.map(|node| self.circuit.residual_row(node)),
        }))
    }

    fn gradients(
        &self,
        samples: &[Sample<'_>],
        goals: &[Vec<Seed>],
        node: Node,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<Vec<Vec<DcMismatchDerivative>>> {
        let mut standard = Vec::new();
        let mut indices = Vec::new();
        let mut thresholds = Vec::new();
        for (index, param) in params.iter().enumerate() {
            if let Some(axis) = self.threshold_axis(index, param)? {
                thresholds.push(axis);
            } else {
                standard.push(param.clone());
                indices.push(index);
            }
        }
        let mut gradients = vec![vec![DcMismatchDerivative::default(); params.len()]; goals.len()];
        if !standard.is_empty() {
            let mut rhs = vec![vec![0.; samples[0].1.len()]; samples.len()];
            for (goal, row) in goals.iter().zip(&mut gradients) {
                for seed in goal {
                    for (j, w) in seed.weights.iter().enumerate() {
                        rhs[seed.left + j][node.0] += w;
                    }
                }
                let partials = self.tape.stage_gradient(&rhs, &standard, workers)?;
                for (&index, p) in indices.iter().zip(partials) {
                    row[index] = p;
                }
                for seed in goal {
                    for j in 0..3 {
                        rhs[seed.left + j][node.0] = 0.;
                    }
                }
            }
        }
        if !thresholds.is_empty() {
            for axis in &thresholds {
                for row in &mut gradients {
                    row[axis.index].nominal = axis.partial.nominal;
                }
            }
            self.threshold_gradients(samples, goals, node, &thresholds, &mut gradients)?;
        }
        Ok(gradients)
    }

    // stage_gradient exposes W and L but does not expose VTO or its residual
    // multipliers. Reuse the checkpointed device partial and linearize each
    // recorded bias once for the whole block of VTO objectives. No perturbed
    // simulation, parameter-dependent solve or trajectory replay.
    fn threshold_gradients(
        &self,
        samples: &[Sample<'_>],
        goals: &[Vec<Seed>],
        node: Node,
        thresholds: &[ThresholdAxis],
        gradients: &mut [Vec<DcMismatchDerivative>],
    ) -> Result<()> {
        use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};
        let n = samples[0].1.len();
        let mut states: Vec<_> = goals.iter().map(|g| Pullback::new(n, g)).collect();
        let mut pool = LuTemplatePool::new();
        let mut work = vec![0.; n];
        let mut stamp = LocalStamp::default();
        for (i, &(time, x)) in samples.iter().enumerate().rev() {
            let (f, q) = self.circuit.transient_jacobians(time, x)?;
            let end = i + i % 2;
            let alpha = if i == 0 {
                0.
            } else {
                2. / (GAMMA * (samples[end].0 - samples[end - 2].0))
            };
            let lu = if i != 0 {
                Some(pool.linearize(&f, &q, alpha, &[])?)
            } else if self.dc {
                let (df, dq) = self.circuit.jacobians(time, x)?;
                Some(pool.linearize(&df, &dq, 0., self.circuit.dc_clamps())?)
            } else {
                None
            };
            for state in &mut states {
                state.seed(i, node, &f, &q);
                if let Some(lu) = &lu {
                    lu.solve_transpose(&mut state.lambda, &mut work);
                    if !crate::linear::all_finite(&state.lambda) {
                        return Err(error("non-finite MOS1 threshold adjoint"));
                    }
                    if i == 0 {
                        for row in self.circuit.dc_clamps() {
                            state.lambda[row.0] = 0.;
                        }
                    }
                }
            }
            for axis in thresholds {
                axis.partial.evaluate(time, x, ANALYSIS_TRAN, &mut stamp);
                for (state, row) in states.iter().zip(gradients.iter_mut()) {
                    for (j, &r) in axis.rows.iter().enumerate().filter(|(_, r)| **r != GROUND) {
                        let k = r.0;
                        let l = if i == 0 { 0. } else { state.lambda[k] };
                        row[axis.index].derivative += (state.flow[k] - l) * stamp.f[j]
                            + (state.charge[k] - alpha * l) * stamp.q[j];
                    }
                }
                if i == 0 && self.dc {
                    axis.partial
                        .evaluate(time, x, ANALYSIS_DC | ANALYSIS_STATIC, &mut stamp);
                    for (state, row) in states.iter().zip(gradients.iter_mut()) {
                        for (j, &r) in axis.rows.iter().enumerate().filter(|(_, r)| **r != GROUND) {
                            row[axis.index].derivative -= state.lambda[r.0] * stamp.f[j];
                        }
                    }
                }
            }
            for state in &mut states {
                state.history(i, alpha);
            }
        }
        Ok(())
    }
}

struct ThresholdAxis {
    index: usize,
    partial: MosPartial,
    rows: [Node; 4],
}

// Pending multipliers of the previous flow and charge samples. The endpoint
// has two charge parents, so keep its left contribution past the TR stage.
struct Pullback {
    seeds: Vec<(usize, f64)>,
    lambda: Vec<f64>,
    flow: Vec<f64>,
    charge: Vec<f64>,
    left: Vec<f64>,
}

impl Pullback {
    fn new(n: usize, goal: &[Seed]) -> Self {
        let mut seeds: Vec<_> = goal
            .iter()
            .flat_map(|s| {
                s.weights
                    .into_iter()
                    .enumerate()
                    .map(|(i, w)| (s.left + i, w))
            })
            .collect();
        seeds.sort_by_key(|s| s.0);
        Self {
            seeds,
            lambda: vec![0.; n],
            flow: vec![0.; n],
            charge: vec![0.; n],
            left: vec![0.; n],
        }
    }

    fn seed(&mut self, i: usize, node: Node, f: &crate::linear::Matrix, q: &crate::linear::Matrix) {
        self.lambda.fill(0.);
        while self.seeds.last().is_some_and(|s| s.0 == i) {
            self.lambda[node.0] += self.seeds.pop().unwrap().1;
        }
        for k in 0..self.lambda.len() {
            for &(j, v) in q.row(k) {
                self.lambda[j] += self.charge[k] * v;
            }
            for &(j, v) in f.row(k) {
                self.lambda[j] += self.flow[k] * v;
            }
        }
    }

    fn history(&mut self, i: usize, alpha: f64) {
        let w = 1. / (GAMMA * (2. - GAMMA));
        for (k, &l) in self.lambda.iter().enumerate() {
            if i.is_multiple_of(2) {
                self.flow[k] = 0.;
                self.charge[k] = alpha * w * l;
                self.left[k] = alpha * (1. - w) * l;
            } else {
                self.flow[k] = -l;
                self.charge[k] = self.left[k] + alpha * l;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, Config};
    use std::fmt::Write;

    // Binary time grid keeps all PWL corners and the final strobe exact.
    const STEP: f64 = 1. / (1_u64 << 39) as f64;
    const UI: f64 = 64. * STEP;
    const BITS: [bool; 12] = [
        false, true, true, false, true, false, false, false, true, true, true, false,
    ];
    const STOP: f64 = UI * BITS.len() as f64;
    const N: usize = 21;
    const NAMES: [&str; N] = [
        "mn.w", "mn.l", "mn.vto", "mp.w", "mp.l", "mp.vto", "rterm", "cload", "r1", "l1", "c1",
        "r2", "l2", "c2", "r3", "l3", "c3", "r4", "l4", "c4", "d1.cjo",
    ];
    const NOMINAL: [f64; N] = [
        32e-6, 180e-9, 0.32, 71e-6, 190e-9, -0.34, 125., 260e-15, 3.8, 320e-12, 135e-15, 5.2,
        410e-12, 150e-15, 4.5, 360e-12, 120e-15, 6.1, 380e-12, 155e-15, 42e-15,
    ];

    fn simulator(c: Circuit, h: f64, osdi_workers: usize) -> Result<Simulator> {
        Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                initial_step: h,
                max_step: h,
                adaptive: false,
                osdi_workers,
                atol: 1e-14,
                rtol: 1e-11,
                ..Default::default()
            },
            vec![],
            true,
        )
    }

    fn channel(p: [f64; N], workers: usize) -> Result<(Simulator, EyeSpec<'static>)> {
        let mut deck = String::from("* CMOS link\nVdd vdd 0 1.1\nVin g 0 PWL(0 1.1");
        for i in 1..BITS.len() {
            if BITS[i] != BITS[i - 1] {
                let t = i as f64 * UI + 2. * STEP;
                let (a, b) = if BITS[i] { (1.1, 0.) } else { (0., 1.1) };
                write!(deck, " {t:e} {a} {:e} {b}", t + 10. * STEP).unwrap();
            }
        }
        writeln!(
            deck,
            ")
Mn n0 g 0 0 nmod w={:e} l={:e}
.model nmod NMOS(level=1 vto={} kp=200u lambda=0.035 cox=0.0013 cgdo=0.1n)
Mp n0 g vdd vdd pmod w={:e} l={:e}
.model pmod PMOS(level=1 vto={} kp=105u lambda=0.03 cox=0.0015 cgdo=0.1n)
Rterm n4 0 {}
Cload n4 0 {:e}
D1 n4 0 dm
.model dm D(is=2e-15 n=1.1 cjo={:e} vj=0.92 m=0.4)",
            p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[20]
        )
        .unwrap();
        for j in 1..=4 {
            let k = 8 + 3 * (j - 1);
            writeln!(
                deck,
                "R{j} n{} s{j} {}\nL{j} s{j} n{j} {:e}\nC{j} n{j} 0 {:e}",
                j - 1,
                p[k],
                p[k + 1],
                p[k + 2]
            )
            .unwrap();
        }
        let c = parse_netlist(&deck)?;
        let spec = EyeSpec {
            node: c.node("n4").unwrap(),
            bits: &BITS,
            ui_s: UI,
            t_sample_offset: 0.83 * UI,
            v_th: 0.39,
            tie_tol_v: 1e-12,
            tie_tol_s: 1e-19,
        };
        Ok((simulator(c, STEP, workers)?, spec))
    }

    // Independent forward-only readout. Bisect each bracket on DenseStep,
    // rescan all UIs and reselect both extrema after every perturbation.
    fn forward(p: [f64; N], grid: &mut Vec<u64>) -> Result<([f64; 4], Simulator)> {
        let (mut sim, spec) = channel(p, 1)?;
        let mut highs = Vec::new();
        let mut lows = Vec::new();
        let mut rises = Vec::new();
        let mut falls = Vec::new();
        let mut times = Vec::new();
        while sim.time < STOP {
            let (s, _) = sim.step(STOP)?;
            assert_eq!(s.method, Method::TrBdf2);
            times.push(s.end.to_bits());
            let i = highs.len() + lows.len();
            let t = i as f64 * UI + spec.t_sample_offset;
            let v0 = s.first[spec.node.0];
            let v1 = s.last[spec.node.0];
            if t <= s.end {
                let v = v0 + (v1 - v0) * ((t - s.start) / (s.end - s.start));
                if BITS[i] {
                    highs.push(v)
                } else {
                    lows.push(v)
                }
            }
            for (mut a, mut b) in [(0., s.middle), (s.middle, 1.)] {
                let above = |u| s.node_at(spec.node, u) >= spec.v_th;
                let rising = above(b);
                if above(a) == rising {
                    continue;
                }
                for _ in 0..55 {
                    let mid = a.midpoint(b);
                    if above(mid) == rising {
                        b = mid
                    } else {
                        a = mid
                    }
                }
                // Unwrap into the UI ending at the strobe.
                let mut phase = s.time_at(a.midpoint(b)) % UI;
                if phase >= spec.t_sample_offset {
                    phase -= UI;
                }
                if rising {
                    rises.push(phase)
                } else {
                    falls.push(phase)
                }
            }
        }
        if grid.is_empty() {
            *grid = times
        } else {
            assert_eq!(grid, &times)
        }
        assert_eq!(highs.len() + lows.len(), BITS.len());
        assert_eq!((rises.len(), falls.len()), (3, 3));
        let min = |v: &[f64]| v.iter().copied().reduce(f64::min).unwrap();
        let max = |v: &[f64]| v.iter().copied().reduce(f64::max).unwrap();
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        let dj = max(&rises).max(max(&falls)) - min(&rises).min(min(&falls));
        Ok((
            [
                min(&highs) - max(&lows),
                UI - dj,
                dj,
                mean(&rises) - mean(&falls),
            ],
            sim,
        ))
    }

    fn metrics(report: &EyeReport) -> [&EyeMetric; 4] {
        [
            &report.eye_height,
            &report.eye_width,
            &report.peak_to_peak_jitter,
            &report.dcd,
        ]
    }

    fn run_channel(workers: usize) -> Result<(EyeReport, Simulator, EyeTape)> {
        let (mut sim, spec) = channel(NOMINAL, workers)?;
        let params = NAMES.map(|s| TransientParameter::Primitive(s.into()));
        let eye = EyeTape::record(&mut sim, STOP)?;
        let report = eye.gradient(&spec, &params, workers)?;
        Ok((report, sim, eye))
    }

    #[test]
    fn nonlinear_channel_two_step_central_differences() -> Result<()> {
        let (report, _, _) = run_channel(1)?;
        let mut grid = Vec::new();
        let (values, _) = forward(NOMINAL, &mut grid)?;
        let metrics = metrics(&report);
        let labels = ["eye_height", "eye_width", "peak_to_peak_jitter", "dcd"];
        for ((m, value), name) in metrics.iter().zip(values).zip(labels) {
            assert!(matches!(m.gradient, EyeGradient::Smooth(_)));
            assert!(
                (m.value / value - 1.).abs() < 1e-12,
                "{name} {} vs {value}",
                m.value
            );
            let order: Vec<_> = m
                .culprits
                .iter()
                .map(|c| NAMES[c.parameter_index])
                .collect();
            eprintln!(
                "{name} {:.12e} {:?} {order:?}",
                m.value,
                m.gradient.branches()[0].active
            );
        }
        // Both raw central differences must pass independently, including
        // small derivatives. No extrapolation or absolute error floor.
        for step in [4e-5, 2e-5] {
            let mut worst = [0_f64; 4];
            let mut impact = [[0.; N]; 4];
            for i in 0..N {
                let mut plus = NOMINAL;
                let mut minus = NOMINAL;
                plus[i] += step * NOMINAL[i].abs();
                minus[i] -= step * NOMINAL[i].abs();
                let (a, _) = forward(plus, &mut grid)?;
                let (b, _) = forward(minus, &mut grid)?;
                for j in 0..4 {
                    let fd = (a[j] - b[j]) / (plus[i] - minus[i]);
                    let p = metrics[j].gradient.branches()[0].parameters[i];
                    assert!((p.nominal / NOMINAL[i] - 1.).abs() < 1e-13);
                    let err = ((p.derivative - fd) / fd).abs();
                    assert!(
                        err <= 1e-6,
                        "{} {} at {step:e} adj {:e} fd {fd:e} relative {err:e}",
                        NAMES[i],
                        labels[j],
                        p.derivative
                    );
                    worst[j] = worst[j].max(err);
                    impact[j][i] = (NOMINAL[i] * fd).abs();
                }
            }
            eprintln!("relative step {step:e}, maximum relative errors {worst:?}");
            for (m, score) in metrics.iter().zip(impact) {
                let mut order: Vec<_> = (0..N).collect();
                order.sort_by(|&a, &b| score[b].total_cmp(&score[a]));
                assert_eq!(m.culprits.len(), N);
                for (rank, i) in m.culprits.iter().zip(order) {
                    assert_eq!(rank.parameter_index, i);
                    assert!((rank.score / score[i] - 1.).abs() <= 1e-6);
                }
            }
        }
        Ok(())
    }

    fn assert_identical(a: &EyeReport, b: &EyeReport) {
        assert_eq!(a.crossings.len(), b.crossings.len());
        for (x, y) in a.crossings.iter().zip(&b.crossings) {
            assert_eq!(x.ui, y.ui);
            assert_eq!(x.direction, y.direction);
            assert_eq!(x.time_s.to_bits(), y.time_s.to_bits());
            assert_eq!(x.phase_s.to_bits(), y.phase_s.to_bits());
        }
        for (x, y) in metrics(a).into_iter().zip(metrics(b)) {
            assert_eq!(x.value.to_bits(), y.value.to_bits());
            assert_eq!(x.culprits.len(), y.culprits.len());
            for (p, q) in x.culprits.iter().zip(&y.culprits) {
                assert_eq!(p.parameter_index, q.parameter_index);
                assert_eq!(p.score.to_bits(), q.score.to_bits());
            }
            let gx = x.gradient.branches();
            let gy = y.gradient.branches();
            assert_eq!(gx.len(), gy.len());
            for (u, v) in gx.iter().zip(gy) {
                assert_eq!(u.active, v.active);
                assert_eq!(u.parameters.len(), v.parameters.len());
                for (p, q) in u.parameters.iter().zip(&v.parameters) {
                    assert_eq!(p.nominal.to_bits(), q.nominal.to_bits());
                    assert_eq!(p.derivative.to_bits(), q.derivative.to_bits());
                }
            }
        }
    }

    #[test]
    fn one_and_four_workers_leave_forward_trajectory_unchanged() -> Result<()> {
        let (serial, a, tape_a) = run_channel(1)?;
        let (parallel, b, tape_b) = run_channel(4)?;
        assert_identical(&serial, &parallel);
        let (mut baseline, _) = channel(NOMINAL, 1)?;
        let mut one = tape_a.tape().samples();
        let mut four = tape_b.tape().samples();
        let mut check = |time: f64, state: &[f64]| {
            for (t, x) in [one.next().unwrap(), four.next().unwrap()] {
                assert_eq!(time.to_bits(), t.to_bits());
                assert!(x
                    .iter()
                    .map(|v| v.to_bits())
                    .eq(state.iter().map(|v| v.to_bits())));
            }
        };
        check(baseline.time, &baseline.x);
        while baseline.time < STOP {
            let (s, _) = baseline.step(STOP)?;
            check(s.time_at(s.middle), &s.stage);
            check(s.end, &s.last);
        }
        assert_eq!((one.len(), four.len()), (0, 0));
        assert!(baseline.trajectory_digest().is_some());
        for sim in [a, b] {
            assert_eq!(sim.trajectory_digest(), baseline.trajectory_digest());
        }
        Ok(())
    }

    const ALTERNATING: [bool; 4] = [true, false, true, false];
    const SYMMETRIC: &str = "0 0 .125 0 .375 1 1.125 1 1.375 0 2.125 0 2.375 1 3.125 1 3.375 0";

    // Opposed transconductors cancel exactly. Varying either one separates
    // the nominally identical UIs with analytically known signed slopes.
    fn pattern(wave: &str, bias: f64, workers: usize) -> Result<(Simulator, EyeSpec<'static>)> {
        let c = parse_netlist(&format!(
            "* alternating symbols
Vdata data 0 PWL({wave})
Vaux aux 0 PWL(0 0 1.75 0 2 1 2.75 1 3 -2)
G1 0 out aux 0 1
G2 out 0 aux 0 1
Itrim.vto 0 out {bias}
Rcopy data out 1"
        ))?;
        let spec = EyeSpec {
            node: c.node("out").unwrap(),
            bits: &ALTERNATING,
            ui_s: 1.,
            t_sample_offset: 0.625,
            v_th: 0.375,
            tie_tol_v: 0.,
            tie_tol_s: 0.,
        };
        Ok((simulator(c, 0.0625, workers)?, spec))
    }

    #[test]
    fn crossings_straddling_ui_boundary_use_strobe_phase() -> Result<()> {
        let run = |bias| {
            let (mut sim, mut spec) = pattern(
                "0 0 .875 0 1.125 1 1.875 1 2.125 0 2.875 0 3.125 1 3.875 1 4.125 0",
                bias,
                1,
            )?;
            spec.bits = &[false, true, false, true];
            // A dotted current source name must use the ordinary stage gradient.
            let params = [TransientParameter::Primitive("itrim.vto".into())];
            eye_adjoint(&mut sim, &spec, &params, 1)
        };
        let report = run(0.)?;
        let times = [0.96875, 2.03125, 2.96875];
        let phases = [0.34375, 0.40625, 0.34375];
        assert_eq!(report.crossings.len(), times.len());
        for (i, edge) in report.crossings.iter().enumerate() {
            assert_eq!(edge.time_s, times[i]);
            assert_eq!(edge.phase_s, phases[i]);
        }
        assert_eq!(report.peak_to_peak_jitter.value, 0.0625);
        assert_eq!(report.eye_width.value, 0.9375);
        assert_eq!(report.dcd.value, -0.0625);

        // A uniform voltage shift advances both tied rises and delays the
        // fall by 1/4 s per amp through the one-ohm resistor.
        let h = 1. / 1024.;
        let plus = run(h)?;
        let minus = run(-h)?;
        for (i, expected) in [(1, -0.5), (2, 0.5)] {
            let metric = metrics(&report)[i];
            let fd = (metrics(&plus)[i].value - metrics(&minus)[i].value) / (2. * h);
            assert!((fd - expected).abs() < 1e-12);
            assert_eq!(metric.gradient.branches().len(), 2);
            for branch in metric.gradient.branches() {
                assert!((branch.parameters[0].derivative - fd).abs() < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn crossing_at_or_within_strobe_tolerance_closes_width() -> Result<()> {
        // The fall at 0.625 leaves positive sampled height on both sides.
        let (mut sim, mut spec) = pattern(
            "0 0 .125 0 .375 1 .5 1 .75 0 2.125 0 2.375 1 3.125 1 3.375 0",
            0.,
            1,
        )?;
        spec.v_th = 0.5;
        let tape = EyeTape::record(&mut sim, 4.)?;
        for offset in [0.625, 0.59375, 0.65625] {
            spec.t_sample_offset = offset;
            spec.tie_tol_s = (offset - 0.625).abs();
            let err = tape.gradient(&spec, &[], 1).unwrap_err();
            assert!(
                err.to_string().contains("closed eye: invalid width"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn height_needs_a_complete_step() -> Result<()> {
        let (sim, mut spec) = pattern(SYMMETRIC, 0., 1)?;
        spec.t_sample_offset = 0.;
        assert!(EyeScan::new(&spec, sim.time, sim.config.atol)
            .finish()
            .is_err());
        Ok(())
    }

    #[test]
    fn clarke_bundle_contains_every_active_pair() -> Result<()> {
        let run = |workers| {
            let (mut sim, spec) = pattern(SYMMETRIC, 0., workers)?;
            let params = ["g1", "g2"].map(|s| TransientParameter::Primitive(s.into()));
            eye_adjoint(&mut sim, &spec, &params, workers)
        };
        let report = run(1)?;
        assert_identical(&report, &run(4)?);
        let aux = [0., 0., 1., -2.];
        assert_eq!(report.crossings.len(), 4);
        for (k, m) in metrics(&report).iter().enumerate() {
            let expected = [1., 0.9375, 0.0625, -0.0625][k];
            assert!((m.value - expected).abs() < 1e-13);
            assert_eq!(m.culprits[0].parameter_index, 0);
            let mut active = Vec::new();
            for branch in m.gradient.branches() {
                let slope = match branch.active {
                    Active::Height { one_ui, zero_ui } => {
                        active.push((one_ui, zero_ui));
                        aux[one_ui] - aux[zero_ui]
                    }
                    Active::Timing { latest, earliest } => {
                        active.push((earliest, latest));
                        let dj = (aux[earliest] + aux[latest]) / 4.;
                        if k == 1 {
                            -dj
                        } else {
                            dj
                        }
                    }
                    Active::AllCrossings => 0.125,
                };
                assert!((branch.parameters[0].derivative - slope).abs() < 1e-13);
                assert!((branch.parameters[1].derivative + slope).abs() < 1e-13);
            }
            if k == 3 {
                assert!(matches!(m.gradient, EyeGradient::Smooth(_)));
            } else {
                assert!(matches!(m.gradient, EyeGradient::TieBundle(_)));
                active.sort_unstable();
                assert_eq!(active, [(0, 1), (0, 3), (2, 1), (2, 3)]);
            }
        }
        Ok(())
    }

    #[test]
    fn ringing_and_near_ties_on_one_tape() -> Result<()> {
        use crate::adjoint::TransientObjective;
        // Four rises and three falls. The latest and earliest edges are
        // both falling, and two of the UIs have more than one crossing.
        let (mut sim, mut spec) = pattern(
            "0 0 .125 0 .375 1 .75 1 .875 0 1.0625 0 1.3125 1 1.5 0 2.125 0 2.375 .985 3.125 .985 3.375 .005 3.75 .005 4 1", 0., 1)?;
        let eye = EyeTape::record(&mut sim, 4.)?;
        let params = ["g1", "itrim.vto"].map(|s| TransientParameter::Primitive(s.into()));
        let r = eye.gradient(&spec, &params, 1)?;
        assert_eq!(r.crossings.len(), 7);
        let slope = |m: &EyeMetric, i: usize| {
            let EyeGradient::Smooth(g) = &m.gradient else {
                panic!("unexpected tie")
            };
            g.parameters[i].derivative
        };
        let sample = |ui: f64| -> Result<_> {
            let s = TransientObjective::Sample {
                node: spec.node,
                time: ui + spec.t_sample_offset,
            };
            Ok(eye.tape().objective_gradient(s, &params, 1)?.1[0].derivative)
        };
        assert_eq!(slope(&r.eye_height, 0), sample(2.)? - sample(3.)?);
        let edge = |occurrence| CrossingSpec {
            occurrence,
            ..CrossingSpec::new(spec.node, spec.v_th, CrossingDirection::Either)
        };
        let delay = eye.tape().delay_gradient(&edge(2), &edge(4), &params, 1)?;
        assert_eq!(
            slope(&r.peak_to_peak_jitter, 1),
            delay.parameters[1].derivative
        );
        let mut dcd = 0.;
        for (i, event) in r.crossings.iter().enumerate() {
            let g = eye.tape().crossing_gradient(&edge(i + 1), &params, 1)?;
            assert_eq!(event.time_s.to_bits(), g.time.to_bits());
            dcd += g.parameters[0].derivative / if i % 2 == 0 { 4. } else { -3. };
        }
        assert!((slope(&r.dcd, 0) - dcd).abs() < 1e-14);

        spec.tie_tol_v = 0.02;
        spec.tie_tol_s = 0.02;
        let tied = eye.gradient(&spec, &params, 4)?;
        assert_eq!(tied.eye_height.gradient.branches().len(), 4);
        assert_eq!(tied.peak_to_peak_jitter.gradient.branches().len(), 2);
        for (a, b) in metrics(&r).iter().zip(metrics(&tied)) {
            assert_eq!(a.value.to_bits(), b.value.to_bits());
        }
        Ok(())
    }

    #[test]
    fn closed_missing_grazing_and_phase_wrap_fail_closed() -> Result<()> {
        let rejected = |wave, threshold, offset, reason: &str| -> Result<()> {
            let (mut sim, mut spec) = pattern(wave, 0., 1)?;
            spec.v_th = threshold;
            spec.t_sample_offset = offset;
            let err = eye_adjoint(&mut sim, &spec, &[], 1).unwrap_err();
            assert!(err.to_string().contains(reason), "{err}");
            Ok(())
        };
        rejected(SYMMETRIC, 0.375, 0.125, "height")?;
        rejected(SYMMETRIC, 0.375, 0.25, "height")?;
        rejected(SYMMETRIC, 1.5, 0.625, "missing")?;
        rejected("0 0 .125 0 .375 1 .75 1 .875 .375 1 .375 1.125 1 1.375 0 2.125 0 2.375 1 3.125 1 3.375 0", 0.375, 0.625, "grazing")?;
        // An edge exactly on a UI boundary is safe away from the strobe.
        let (mut sim, mut spec) = pattern(
            "0 0 .125 0 .375 1 .875 1 1.125 0 2.125 0 2.375 1 3.125 1 3.375 0",
            0.,
            1,
        )?;
        spec.v_th = 0.5;
        let report = eye_adjoint(&mut sim, &spec, &[], 1)?;
        assert_eq!(report.crossings[1].time_s, 1.);
        assert_eq!(report.crossings[1].phase_s, 0.375);
        Ok(())
    }
}
