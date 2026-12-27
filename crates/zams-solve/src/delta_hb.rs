//! Incremental single-tone, driven harmonic balance.
//!
//! [HbDeltaCache] is immutable. Every edit starts at the same certified orbit.
//! The real coordinates are DC, Re X1, Im X1, ... in MNA order. A chord step
//! solves with the coupled periodic Jacobian at that orbit, optionally updated
//! for the changed linear stamps. Only the edited circuit supplies residuals.
//! The absolute certificate covers every retained complex equation, including
//! branch currents. It does not establish uniqueness of a nonlinear orbit.
//!
//! Use [HbDeltaCache::new] with a circuit whose device laws have checkpoint
//! fingerprints. Pass each edited circuit and its requested frequency and
//! order to [HbDeltaCache::solve]. The worker budget comes from the circuit.
//! Updates touching over 32 real equation rows use the unmodified chord.
//! A change exceeding half an existing nonzero drive coefficient, including
//! DC bias, starts a cold solve to avoid continuing across large excursions.

use super::{hb::fft, is_fatal_osdi_error, Circuit, DcTerms, HarmonicBalance, LineHistory, Source};
use crate::{
    complex::ComplexSum,
    disk_io::Encoder,
    error,
    linear::{parallel_jobs, Matrix, SparseFactor},
    sparse_lu::woodbury::{Woodbury, WoodburyConfig, MAX_RANK},
    Complex64 as Z, Node, Result, GROUND,
};
use std::{collections::BTreeSet, f64::consts::TAU, sync::Arc};

// Share the portable implementation used by the power certificates.
mod portable_sha {
    include!("../../zams-cli/src/portable_sha.rs");
}
use portable_sha::{hex, sha256_bytes};

type Hash = [u8; 32];
type Spectrum = Vec<Vec<Z>>;
type Wave = (usize, usize, Z);
type Triplet = (usize, usize, f64);

/// Absolute tolerance in the native MNA equation units (A or V).
#[derive(Clone, Copy, Debug)]
pub struct HbDeltaOptions {
    pub tolerance: f64,
    /// Maximum number of chord corrections. Zero permits only a certified hit.
    pub max_iterations: usize,
}

impl Default for HbDeltaOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-12,
            max_iterations: 24,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HbDeltaMode {
    WarmChordReuse,
    ColdFallback { reason: HbDeltaFallback },
}

/// Stable codes in the solution receipt.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
pub enum HbDeltaFallback {
    FrequencyChanged = 1,
    HarmonicsChanged = 2,
    TopologyChanged = 3,
    LargeDriveShift = 4,
    IterationLimit = 5,
    LinearSolve = 6,
    Verification = 7,
    Evaluation = 8,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HbDeltaWork {
    pub chord_iterations: usize,
    /// Includes the columns of the Woodbury update and the final step check.
    pub baseline_solves: usize,
    /// Linear corrections reported by Circuit::harmonic_balance_counted.
    /// The cold solver uses Newton-GMRES with per-band preconditioners.
    pub cold_corrections: usize,
    /// Numeric LU calls on the full real HB matrix during this edit.
    pub full_jacobian_factorizations: u64,
    /// Number of distinct real equation rows in the Woodbury system.
    pub woodbury_rank: usize,
}

#[derive(Clone, Debug)]
pub struct HbDeltaResult {
    pub orbit: HarmonicBalance,
    pub mode: HbDeltaMode,
    pub work: HbDeltaWork,
    /// Maximum complex magnitude over all retained MNA equations.
    pub residual_inf: f64,
    pub circuit_sha256: String,
    /// Binds both circuit identities, solver options, work, mode, residual
    /// and every binary64 coefficient. Worker counts are deliberately absent.
    pub certificate_sha256: String,
}

/// A converged driven HB orbit and its once-factored, fully coupled Jacobian.
pub struct HbDeltaCache {
    orbit: HarmonicBalance,
    stamps: Stamps,
    linear: [Matrix; 2],
    drive: Spectrum,
    jacobian: Matrix,
    lu: SparseFactor,
    baseline_residual: f64,
}

impl HbDeltaCache {
    /// Solve the baseline with the standard driven HB grid and cold checks.
    pub fn new(circuit: &Circuit, frequency_hz: f64, harmonics: usize) -> Result<Self> {
        let orbit = circuit.harmonic_balance(frequency_hz, harmonics)?;
        let system = Driven::new(circuit, frequency_hz, harmonics)?;
        let stamps = Stamps::new(circuit, frequency_hz, harmonics)?;
        let baseline_residual = norm(&system.residual(&orbit)?)?;
        let mut jacobian = system.jacobian(&orbit)?;
        jacobian.freeze();
        let mut lu = SparseFactor::analyze(&jacobian)?;
        lu.factor(&jacobian)?;
        Ok(Self {
            orbit,
            stamps,
            linear: [circuit.core.g.clone(), circuit.core.q.lin.clone()],
            drive: system.drive,
            jacobian,
            lu,
            baseline_residual,
        })
    }

    pub fn baseline(&self) -> &HarmonicBalance {
        &self.orbit
    }

    pub fn baseline_residual_inf(&self) -> f64 {
        self.baseline_residual
    }

    pub fn baseline_factorizations(&self) -> u64 {
        self.lu.stats().factor_calls
    }

    pub fn circuit_sha256(&self) -> String {
        hex(&self.stamps.root)
    }

    /// Ordered stamp digests, including individual parallel elements.
    pub fn element_fingerprints(&self) -> &[[u8; 32]] {
        &self.stamps.elements
    }

    /// Use up to 24 chord corrections and an absolute residual limit of 1e-12.
    pub fn solve(
        &self,
        edited: &Circuit,
        frequency_hz: f64,
        harmonics: usize,
    ) -> Result<HbDeltaResult> {
        self.solve_with_options(edited, frequency_hz, harmonics, HbDeltaOptions::default())
    }

    /// Discard any failed iterate before starting the independent cold solve.
    /// An invalid input, cold failure or uncertified cold result is an error.
    pub fn solve_with_options(
        &self,
        edited: &Circuit,
        frequency_hz: f64,
        harmonics: usize,
        options: HbDeltaOptions,
    ) -> Result<HbDeltaResult> {
        if !options.tolerance.is_finite() || options.tolerance <= 0. {
            return Err(error(
                "HB delta requires a finite positive residual tolerance",
            ));
        }
        let system = Driven::new(edited, frequency_hz, harmonics)?;
        let stamps = Stamps::new(edited, frequency_hz, harmonics)?;
        let mut work = HbDeltaWork::default();
        let before = self.baseline_factorizations();
        let attempt = if frequency_hz != self.orbit.frequency_hz {
            Err(HbDeltaFallback::FrequencyChanged)
        } else if harmonics != self.orbit.harmonics.len() - 1 {
            Err(HbDeltaFallback::HarmonicsChanged)
        } else if self.stamps.layout != stamps.layout {
            Err(HbDeltaFallback::TopologyChanged)
        } else if self
            .drive
            .iter()
            .flatten()
            .zip(system.drive.iter().flatten())
            .any(|(&a, &b)| a != Z::default() && (b - a).abs() > 0.5 * a.abs())
        {
            // Do not continue across a large displacement of a bias or pump.
            Err(HbDeltaFallback::LargeDriveShift)
        } else {
            match self.chord(&system, &stamps, options, &mut work) {
                Ok(result) => result,
                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                Err(_) => Err(HbDeltaFallback::Evaluation),
            }
        };
        let (orbit, mode, residual_inf) = match attempt {
            Ok((orbit, residual)) => (orbit, HbDeltaMode::WarmChordReuse, residual),
            Err(reason) => {
                let (orbit, steps) = edited.harmonic_balance_counted(frequency_hz, harmonics)?;
                work.cold_corrections = steps;
                let residual = norm(&system.residual(&orbit)?)?;
                if residual > options.tolerance {
                    return Err(error(format!(
                        "cold HB residual {residual:e} exceeds delta tolerance {:e}",
                        options.tolerance
                    )));
                }
                (orbit, HbDeltaMode::ColdFallback { reason }, residual)
            }
        };
        work.full_jacobian_factorizations = self.baseline_factorizations() - before;
        let mut result = HbDeltaResult {
            orbit,
            mode,
            work,
            residual_inf,
            circuit_sha256: hex(&stamps.root),
            certificate_sha256: String::new(),
        };
        result.certificate_sha256 = result.receipt(&self.stamps.root, options);
        Ok(result)
    }

    fn chord(
        &self,
        system: &Driven<'_>,
        stamps: &Stamps,
        options: HbDeltaOptions,
        work: &mut HbDeltaWork,
    ) -> Result<std::result::Result<(HarmonicBalance, f64), HbDeltaFallback>> {
        let delta = self.linear_update(system, stamps, work);
        let mut scratch = vec![0.; self.jacobian.dim()];
        let solve = |b: &[f64], x: &mut [f64]| {
            x.copy_from_slice(b);
            self.lu.solve(x, &mut scratch);
            work.baseline_solves += 1;
            Ok(())
        };
        let Ok(mut inverse) =
            Woodbury::factor(&self.jacobian, &delta, WoodburyConfig::default(), solve)
        else {
            return Ok(Err(HbDeltaFallback::LinearSolve));
        };
        let mut orbit = self.orbit.clone();
        loop {
            let residual = system.residual(&orbit)?;
            let peak = norm(&residual)?;
            let rhs = pack(&residual);
            let Ok(step) = inverse.solve(&rhs) else {
                return Ok(Err(HbDeltaFallback::LinearSolve));
            };
            // A small current residual can still move a high-impedance node.
            // Test the size of the pending correction as well as the exact
            // residual, even after the last permitted iteration.
            let roundoff = f64::EPSILON * norm(&orbit.harmonics)?.max(1.);
            if peak <= options.tolerance && step.iter().all(|v| v.abs() <= roundoff) {
                match system.verify(&orbit) {
                    Ok(()) => return Ok(Ok((orbit, peak))),
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    Err(_) => return Ok(Err(HbDeltaFallback::Verification)),
                }
            }
            if work.chord_iterations >= options.max_iterations {
                return Ok(Err(HbDeltaFallback::IterationLimit));
            }
            subtract(&mut orbit.harmonics, step);
            work.chord_iterations += 1;
        }
    }

    // Only the instantaneous linear pencil changes here. Nonlinear device
    // edits are handled by the chord iteration with freshly sampled F and Q.
    fn linear_update(
        &self,
        system: &Driven<'_>,
        stamps: &Stamps,
        work: &mut HbDeltaWork,
    ) -> Vec<Triplet> {
        let core = &system.circuit.core;
        let n = core.init.len();
        let mut delta = Vec::new();
        let mut rows = BTreeSet::new();
        for (i, (old, new)) in self.stamps.rows.iter().zip(&stamps.rows).enumerate() {
            if old == new {
                continue;
            }
            for (p, live) in [&core.g, &core.q.lin].into_iter().enumerate() {
                let base = &self.linear[p];
                // Layout identity includes both ordered sparsity patterns.
                for &(j, value) in live.row(i) {
                    let change = value - base.get(i, j);
                    if change == 0. {
                        continue;
                    }
                    for h in p..system.drive.len() {
                        let gain = if p == 0 {
                            Z::new(change, 0.)
                        } else {
                            Z::new(0., system.omega * h as f64 * change)
                        };
                        stamp(n, (h, i), (h, j), gain, Z::default(), |r, c, v| {
                            rows.insert(r);
                            delta.push((r, c, v));
                        });
                    }
                    // Beyond the small Schur budget retain the original chord.
                    if rows.len() > MAX_RANK || rows.len() == self.jacobian.dim() {
                        return Vec::new();
                    }
                }
            }
        }
        work.woodbury_rank = rows.len();
        delta
    }
}

impl HbDeltaResult {
    fn receipt(&self, baseline: &Hash, options: HbDeltaOptions) -> String {
        let mut w = Encoder(b"zams/hb-delta/solution/v1".to_vec());
        w.blob(baseline);
        w.blob(self.circuit_sha256.as_bytes());
        w.float(options.tolerance);
        w.word(options.max_iterations as u64);
        w.word(match self.mode {
            HbDeltaMode::WarmChordReuse => 0,
            HbDeltaMode::ColdFallback { reason } => reason as u64,
        });
        w.word(self.work.chord_iterations as u64);
        w.word(self.work.baseline_solves as u64);
        w.word(self.work.cold_corrections as u64);
        w.word(self.work.full_jacobian_factorizations);
        w.word(self.work.woodbury_rank as u64);
        w.float(self.residual_inf);
        w.float(self.orbit.frequency_hz);
        w.word(self.orbit.fft_size as u64);
        w.word(self.orbit.harmonics.len() as u64);
        for band in &self.orbit.harmonics {
            w.word(band.len() as u64);
            for z in band {
                w.float(z.re);
                w.float(z.im);
            }
        }
        hex(&sha256_bytes(&w.0))
    }
}

// An ordered Merkle tree over physical elements and assembled linear rows.
// Preserve parallel elements even when their sum rounds to the same entry.
// The checkpoint key also binds private device laws, source waveforms, name
// maps, native model receipts and the rest of the circuit configuration.
struct Stamps {
    root: Hash,
    layout: Hash,
    elements: Vec<Hash>,
    rows: Vec<Hash>,
}

impl Stamps {
    fn new(circuit: &Circuit, frequency_hz: f64, harmonics: usize) -> Result<Self> {
        let (structure, parameters) = circuit.checkpoint_key(true)?;
        let core = &circuit.core;
        let mut topology = Encoder(b"zams/hb-delta/layout/v1".to_vec());
        topology.word(structure.0);
        let mut elements = Vec::new();
        let mut leaf = |kind: u8, pins: &[Node], data: &[u64]| {
            let mut w = Encoder(vec![kind]);
            w.word(pins.len() as u64);
            for &pin in pins {
                w.word(if pin == GROUND {
                    u64::MAX
                } else {
                    pin.0 as u64
                });
            }
            topology.blob(&w.0);
            for &value in data {
                w.word(value);
            }
            elements.push(sha256_bytes(&w.0));
        };
        for &(a, b, r) in &core.resistors {
            leaf(b'R', &[a, b], &[r.to_bits()]);
        }
        for &(a, b, c) in &core.capacitors {
            leaf(b'C', &[a, b], &[c.to_bits()]);
        }
        for &(a, b, i, l) in &core.inductors {
            leaf(b'L', &[a, b, i], &[l.to_bits()]);
        }
        for &(a, b, p, n, gain) in &core.linear_branches {
            leaf(b'G', &[a, b, p, n], &[gain.to_bits()]);
        }
        for d in &core.diodes {
            leaf(
                b'D',
                &[d.p, d.n],
                &[d.isat, d.vt, d.copies, d.gmin_cap].map(f64::to_bits),
            );
        }
        for d in &core.devices {
            let id =
                d.0.checkpoint_fingerprint()
                    .ok_or_else(|| error("HB device has no fingerprint"))?;
            leaf(b'X', d.0.nodes(), &[id]);
        }
        for (p, n, source) in &core.sources {
            let mut id = crate::fingerprint::Digest::new();
            match source {
                Source::Dc(v) => id.word(v.to_bits()),
                Source::Analytic(w) => w.fingerprint(&mut id),
                Source::Pulse(p) => {
                    id.numbers(&[p.lo, p.hi, p.rise, p.fall, p.width, p.delay, p.period])
                }
                Source::RepeatingPwl(w) => {
                    id.words(&[w.repeat as u64, w.period.to_bits()]);
                    for &(t, v) in &w.points {
                        id.numbers(&[t, v]);
                    }
                }
                Source::Pwl(_) => return Err(error("HB needs a periodic source")),
            }
            leaf(b'S', &[*p, *n], &[id.0]);
        }
        let mut rows = Vec::with_capacity(core.init.len());
        for i in 0..core.init.len() {
            let mut w = Encoder(vec![b'M']);
            w.word(i as u64);
            for matrix in [&core.g, &core.q.lin] {
                w.word(matrix.row(i).len() as u64);
                for &(j, value) in matrix.row(i) {
                    w.word(j as u64);
                    w.float(value);
                }
            }
            rows.push(sha256_bytes(&w.0));
        }
        let layout = sha256_bytes(&topology.0);
        let mut root = Encoder(b"zams/hb-delta/circuit/v1".to_vec());
        root.float(frequency_hz);
        root.word(harmonics as u64);
        root.blob(&layout);
        root.word(parameters.0);
        root.blob(elements.as_flattened());
        root.blob(rows.as_flattened());
        Ok(Self {
            root: sha256_bytes(&root.0),
            layout,
            elements,
            rows,
        })
    }
}

fn norm(residual: &[Vec<Z>]) -> Result<f64> {
    residual.iter().flatten().try_fold(0_f64, |peak, z| {
        let value = z.abs();
        if !value.is_finite() {
            return Err(error("non-finite HB delta residual"));
        }
        Ok(peak.max(value))
    })
}

fn pack(bands: &[Vec<Z>]) -> Vec<f64> {
    let mut packed = Vec::with_capacity(bands[0].len() * (2 * bands.len() - 1));
    for (h, band) in bands.iter().enumerate() {
        packed.extend(band.iter().map(|z| z.re));
        if h != 0 {
            packed.extend(band.iter().map(|z| z.im));
        }
    }
    packed
}

fn subtract(bands: &mut [Vec<Z>], step: &[f64]) {
    let mut values = step.iter();
    for (h, band) in bands.iter_mut().enumerate() {
        for z in band.iter_mut() {
            z.re -= values.next().unwrap();
        }
        if h != 0 {
            for z in band {
                z.im -= values.next().unwrap();
            }
        }
    }
}

// y_h += a x_m + b conj(x_m). For m=0 only a contributes. DC has no
// imaginary coordinate. This same map lifts both the Jacobian and its edits.
fn stamp(
    dim: usize,
    (h, i): (usize, usize),
    (m, j): (usize, usize),
    a: Z,
    b: Z,
    mut add: impl FnMut(usize, usize, f64),
) {
    let row = (2 * h).saturating_sub(1) * dim + i;
    let col = (2 * m).saturating_sub(1) * dim + j;
    let mut emit = |r, c, v| {
        if v != 0. {
            add(r, c, v);
        }
    };
    emit(row, col, a.re + b.re);
    if h != 0 {
        emit(row + dim, col, a.im + b.im);
    }
    if m != 0 {
        emit(row, col + dim, b.im - a.im);
        if h != 0 {
            emit(row + dim, col + dim, a.re - b.re);
        }
    }
}

fn phasor(angle: f64) -> Z {
    let (sin, cos) = angle.sin_cos();
    Z::new(cos, sin)
}

// Independent sources must be projected before sampling. In particular,
// sampling a discontinuous drive at the Newton phases aliases its tail.
fn excitation(c: &Circuit, f0: f64, k: usize) -> Result<Spectrum> {
    let n = c.core.init.len();
    let mut dc = vec![Z::default(); n];
    let mut ac = vec![vec![ComplexSum::default(); n]; k];
    for (p, q, source) in &c.core.sources {
        let mut tone = vec![Z::default(); k + 1];
        match source {
            Source::Dc(v) => tone[0].re = *v,
            Source::Analytic(w) => {
                let (_, bias, z) = w.hb_tone(&[f0])?;
                tone[0].re = bias;
                tone[1] = z;
                // KVL owns the source coefficient. KCL sums exact quadrants
                // so that opposing current sources can cancel coherently.
                if !(*q == GROUND && *p != GROUND && c.source_branch(p.0)) {
                    if let Some(sin) = w.hb_sin_parameters(f0) {
                        match sin.phase_degrees.abs() {
                            90. | 270. => tone[1].im = 0.,
                            180. => tone[1].re = 0.,
                            _ => {}
                        }
                    }
                }
            }
            Source::Pulse(w) => {
                // Integrate the two edges of the shorter of the high and
                // low pulses, preserving the small complement of a wide pulse.
                let mut pulse = *w;
                let duty =
                    |p: &crate::PulseWaveform| (p.width + 0.5 * (p.rise + p.fall)) / p.period;
                if duty(w) > 0.5 {
                    let end = w.period - w.width - w.rise;
                    pulse.lo = w.hi;
                    pulse.hi = w.lo;
                    pulse.delay = w.delay % w.period - end;
                    pulse.width = (end - w.fall).max(0.);
                    pulse.rise = w.fall;
                    pulse.fall = w.rise;
                }
                let span = duty(&pulse);
                let swing = pulse.hi - pulse.lo;
                tone[0].re = pulse.lo + swing * span;
                let center = pulse.delay % pulse.period / pulse.period
                    + 0.5 * (pulse.rise / pulse.period + span);
                for (h, z) in tone.iter_mut().enumerate().skip(1) {
                    let h = h as f64;
                    let edge = |duration| {
                        let x: f64 = h * (duration / pulse.period);
                        if x == 0. {
                            1.
                        } else if x == x.round() {
                            0.
                        } else {
                            let a = std::f64::consts::PI * x;
                            a.sin() / a
                        }
                    };
                    let (a, b) = (edge(pulse.rise), edge(pulse.fall));
                    let x = h * span;
                    let (s, cos) = (std::f64::consts::PI * x).sin_cos();
                    let sin = if x == x.round() { 0. } else { s };
                    *z = phasor(-TAU * h * center)
                        * Z::new((a + b) * sin, (b - a) * cos)
                        * (swing / (TAU * h));
                }
            }
            Source::RepeatingPwl(w) => {
                let cycles = source
                    .pwl_cycles(f0)
                    .ok_or_else(|| error("nonperiodic HB drive"))?;
                for (h, z) in tone.iter_mut().step_by(cycles).enumerate() {
                    let mut sum = ComplexSum::default();
                    for segment in w.points[w.repeat..].windows(2) {
                        let (t, a) = segment[0];
                        let (u, b) = segment[1];
                        let width = (u - t) / w.period;
                        if width == 0. {
                            continue;
                        }
                        let x = std::f64::consts::PI * h as f64 * width;
                        let (sinc, slope) = if x.abs() < 1e-4 {
                            (1. - x * x / 6., x * (x * x / 30. - 1. / 3.))
                        } else {
                            let sinc = x.sin() / x;
                            (sinc, (x.cos() - sinc) / x)
                        };
                        let rot = phasor(-TAU * h as f64 * (t / w.period + 0.5 * width));
                        sum.add(rot * Z::new((a + b) * sinc, (b - a) * slope) * (0.5 * width));
                    }
                    *z = sum.value();
                }
            }
            Source::Pwl(_) => return Err(error("HB needs a periodic source")),
        }
        for (row, sign) in [(c.residual_row(*p), 1.), (c.residual_row(*q), -1.)] {
            if row != GROUND {
                dc[row.0].re += sign * tone[0].re;
                for (sums, &z) in ac.iter_mut().zip(&tone[1..]) {
                    sums[row.0].add(z * sign);
                }
            }
        }
    }
    let mut drive = vec![dc];
    drive.extend(
        ac.into_iter()
            .map(|band| band.into_iter().map(ComplexSum::value).collect()),
    );
    Ok(drive)
}

fn waves(circuit: &Circuit, hz: f64) -> Result<Vec<Wave>> {
    let mut terms = Vec::new();
    circuit.core.for_each_delay_stamp(|delay, stamp| {
        let gain = phasor(-TAU * (hz * delay));
        for &(row, col, v) in stamp {
            if col != GROUND {
                terms.push((row.0, col.0, gain * v));
            }
        }
        Ok(())
    })?;
    for channel in circuit.channels.iter() {
        let s = channel.scattering(hz)?;
        for (&row, gains) in channel
            .waves
            .iter()
            .zip(s.chunks_exact(channel.waves.len()))
        {
            for (&col, &gain) in channel.waves.iter().zip(gains) {
                terms.push((row.0, col.0, gain));
            }
        }
    }
    Ok(terms)
}

struct Driven<'a> {
    circuit: &'a Circuit,
    workers: Vec<Circuit>,
    omega: f64,
    drive: Spectrum,
    waves: Vec<Vec<Wave>>,
    linear_rows: Vec<bool>,
    inputs: BTreeSet<usize>,
}

impl<'a> Driven<'a> {
    fn new(circuit: &'a Circuit, f0: f64, k: usize) -> Result<Self> {
        circuit.check_hb_drive(f0, k)?;
        let drive = excitation(circuit, f0, k)?;
        let waves = (0..=k)
            .map(|h| waves(circuit, h as f64 * f0))
            .collect::<Result<_>>()?;
        let mut local = circuit.worker_clone()?;
        for (_, _, source) in local.edit_sources() {
            *source = Source::Dc(0.);
        }
        local.line_history = vec![LineHistory::default(); local.line_history.len()].into();
        local.channels = Arc::default();
        local.reset_replay_caches();
        let mut linear_rows = vec![true; circuit.core.init.len()];
        let mut inputs = BTreeSet::new();
        let mut mark = |node: Node| {
            if node != GROUND {
                inputs.insert(node.0);
                if let Some(linear) = linear_rows.get_mut(circuit.residual_row(node).0) {
                    *linear = false;
                }
            }
        };
        for d in &circuit.core.diodes {
            mark(d.p);
            mark(d.n);
        }
        for d in &circuit.core.devices {
            if d.0.has_nonlinear_resist() || d.0.has_nonlinear_charge() {
                for &node in d.0.nodes() {
                    mark(node);
                }
            }
        }
        if let Some(native) = &local.workspace.lock().unwrap().native {
            for arena in &native.pool.lock().unwrap().devices {
                for &row in &arena.scatter().local_to_external {
                    if row != zams_osdi::abi::GROUND {
                        mark(Node(row as usize));
                    }
                }
            }
        }
        let count = circuit
            .workspace
            .lock()
            .unwrap()
            .workers
            .min((4 * k).next_power_of_two().max(16));
        local.set_osdi_workers(1);
        let mut workers = vec![local];
        for _ in 1..count {
            workers.push(workers[0].worker_clone()?);
        }
        if workers.iter().any(|w| !w.osdi_periodic_memoryless()) {
            return Err(error("HB delta requires memoryless phase workers"));
        }
        Ok(Self {
            circuit,
            workers,
            omega: TAU * f0,
            drive,
            waves,
            linear_rows,
            inputs,
        })
    }

    // Disjoint contiguous phase ranges. The subsequent FFT and sparse
    // assembly always see the same phase order, regardless of worker count.
    fn sample<T: Send>(
        &self,
        states: &[Vec<f64>],
        eval: impl Fn(&Circuit, &[f64]) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        let mut batches: Vec<Vec<T>> = self.workers.iter().map(|_| Vec::new()).collect();
        let count = batches.len();
        let jobs = self.workers.iter().zip(&mut batches).enumerate();
        parallel_jobs(jobs, count, |(i, (worker, batch))| {
            for state in &states[i * states.len() / count..(i + 1) * states.len() / count] {
                if state.iter().any(|x| !x.is_finite()) {
                    return Err(error("non-finite HB delta phase state"));
                }
                batch.push(eval(worker, state)?);
            }
            Ok(())
        })?;
        Ok(batches.into_iter().flatten().collect())
    }

    // Differentiate the collocated F + dQ/dt equations analytically.
    // For a perturbation in band m the mixing kernels are G[h-m] and
    // G[h+m], with j*h*omega multiplying the corresponding charge kernels.
    fn jacobian(&self, orbit: &HarmonicBalance) -> Result<Matrix> {
        let samples = self.sample(&orbit.phase_states(), |c, x| c.transient_jacobians(0., x))?;
        let n = orbit.fft_size;
        let bands = self.drive.len();
        let dim = self.linear_rows.len();
        let size = dim
            .checked_mul(2 * bands - 1)
            .ok_or_else(|| error("HB matrix size overflow"))?;
        let mut jac = Matrix::new(size);
        let mut add = |i, j, v| jac.add(i, j, v);
        let mut g = vec![Z::default(); n];
        let mut q = g.clone();
        for i in 0..dim {
            // Derivatives may cross zero and disappear at individual phases.
            let columns: BTreeSet<_> = samples
                .iter()
                .flat_map(|(a, b)| a.row(i).iter().chain(b.row(i)).map(|&(j, _)| j))
                .collect();
            for j in columns {
                for (t, (a, b)) in samples.iter().enumerate() {
                    g[t] = Z::new(a.get(i, j), 0.);
                    q[t] = Z::new(b.get(i, j), 0.);
                }
                // A constant slot is diagonal in frequency. Do not expand
                // a large passive matching network into all pairs of bands.
                if g.iter().all(|&v| v == g[0]) && q.iter().all(|&v| v == q[0]) {
                    for h in 0..bands {
                        let gain = Z::new(g[0].re, self.omega * h as f64 * q[0].re);
                        stamp(dim, (h, i), (h, j), gain, Z::default(), &mut add);
                    }
                    continue;
                }
                fft(&mut g, false);
                fft(&mut q, false);
                for h in 0..bands {
                    let kernel = |s: usize| g[s] + Z::new(0., self.omega * h as f64) * q[s];
                    for m in 0..bands {
                        let a = kernel((n + h - m) % n);
                        let b = if m == 0 { Z::default() } else { kernel(h + m) };
                        stamp(dim, (h, i), (m, j), a, b, &mut add);
                    }
                }
            }
        }
        for (h, terms) in self.waves.iter().enumerate() {
            for &(i, j, gain) in terms {
                stamp(dim, (h, i), (h, j), gain, Z::default(), &mut add);
            }
        }
        Ok(jac)
    }

    fn residual(&self, orbit: &HarmonicBalance) -> Result<Spectrum> {
        self.balance(orbit, false)
    }

    fn balance(&self, orbit: &HarmonicBalance, verify: bool) -> Result<Spectrum> {
        let states = orbit.phase_states();
        let x = &orbit.harmonics;
        let n = states.len();
        let dim = x[0].len();
        let bands = if verify { n / 2 + 1 } else { x.len() };
        let samples = self.sample(&states, |c, s| {
            let (f, scale, _) = c.terminal_balance(0., s, DcTerms::CLEAN, true)?;
            let q = c.charges(s)?;
            let scales = if verify {
                let (g, cap) = c.transient_jacobians(0., s)?;
                (0..dim)
                    .map(|i| {
                        let flow = g.row(i);
                        let charge = cap.row(i);
                        let magnitude = |row: &[(usize, f64)]| {
                            row.iter().map(|&(j, a)| (a * s[j]).abs()).sum::<f64>()
                        };
                        let mut ac = 0_f64;
                        for (h, band) in x.iter().enumerate().skip(1) {
                            let gain = |row: &[(usize, f64)]| {
                                row.iter()
                                    .map(|&(j, a)| a.abs() * band[j].abs())
                                    .sum::<f64>()
                            };
                            ac = ac.max(gain(flow) + self.omega * h as f64 * gain(charge));
                        }
                        [scale[i], ac, magnitude(flow), magnitude(charge)]
                    })
                    .collect()
            } else {
                Vec::new()
            };
            Ok((f, q, scales))
        })?;
        let (g, c) = self.workers[0].transient_jacobians(0., &states[0])?;
        let mut r = vec![vec![Z::default(); dim]; x.len()];
        let mut f = vec![Z::default(); n];
        let mut q = f.clone();
        for i in 0..dim {
            let mut peaks = [0_f64; 4];
            for (t, (flow, charge, scales)) in samples.iter().enumerate() {
                f[t] = Z::new(flow[i], 0.);
                // Remove the charge offset before transforming small signals.
                q[t] = Z::new(charge[i] - samples[0].1[i], 0.);
                if verify {
                    for (peak, v) in peaks.iter_mut().zip(scales[i]) {
                        if !v.is_finite() {
                            return Err(error("non-finite HB verification scale"));
                        }
                        *peak = peak.max(v);
                    }
                }
            }
            fft(&mut f, false);
            fft(&mut q, false);
            for h in 0..bands {
                let omega = self.omega * h as f64;
                let mut value = f[h] + Z::new(0., omega) * q[h];
                if h < x.len() {
                    let drive = self.drive[h][i];
                    if h > 0 && self.linear_rows[i] {
                        // Evaluate linear AC equations directly, so a large
                        // bias cannot erase the weak tone on a KVL row.
                        value = Z::default() - drive;
                        for &(j, a) in g.row(i) {
                            value += x[h][j] * a;
                        }
                        for &(j, a) in c.row(i) {
                            value += x[h][j] * Z::new(0., omega * a);
                        }
                    } else {
                        value -= drive;
                    }
                    for &(row, col, gain) in &self.waves[h] {
                        if row == i {
                            value += gain * x[h][col];
                        }
                    }
                    // A tiny forced AC equation must also balance on its own
                    // scale, independently of any large DC roundoff floor.
                    if verify
                        && h > 0
                        && drive != Z::default()
                        && value.abs() > 1e-6 * (drive.abs() + (value + drive).abs())
                    {
                        return Err(error("unresolved HB drive"));
                    }
                    r[h][i] = value;
                }
                if verify {
                    let scale = peaks[usize::from(h > 0)];
                    let floor = 16. * f64::EPSILON * (peaks[2] + omega * peaks[3]);
                    let limit = 1e-6 * scale + floor;
                    if !value.is_finite() || !limit.is_finite() || value.abs() > limit {
                        return Err(error(format!("unresolved HB harmonic {h} at row {i}")));
                    }
                }
            }
        }
        if verify
            && self
                .inputs
                .iter()
                .any(|&i| x[1][i] != Z::default() && states.iter().all(|s| s[i] == states[0][i]))
        {
            return Err(error("unresolved nonlinear HB input"));
        }
        Ok(r)
    }

    fn verify(&self, orbit: &HarmonicBalance) -> Result<()> {
        // Retained-bin convergence alone would allow an under-resolved ECO.
        // Inspect through Nyquist on both the fine and coprime HB grids.
        let min = if self.circuit.core.has_behavioral_sources {
            8192
        } else {
            1024
        };
        let mut fine = orbit.clone();
        fine.fft_size = (16 * orbit.fft_size).max(min);
        self.balance(&fine, true)?;
        if self.circuit.traits().nonlinear() {
            fine.fft_size = 2 * orbit.fft_size + 1;
            self.balance(&fine, true)?;
        }
        // Preparing a PAC plan runs HB's driven Floquet stability gate on a
        // caller-supplied orbit. No sideband linear solve is requested.
        self.circuit.hb_pac_plan(orbit)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AnalyticWaveform, CircuitBuilder, DiodeCapacitance};

    const F0: f64 = 1e9;
    const K: usize = 13;

    #[derive(Clone, Copy, Debug)]
    struct Amplifier {
        bias: f64,
        peak: f64,
        matching: f64,
        load: f64,
        isat: f64,
        extra_load: bool,
    }

    const BASE: Amplifier = Amplifier {
        bias: 0.225,
        peak: 0.02,
        matching: 0.6e-12,
        load: 50.,
        isat: 1e-12,
        extra_load: false,
    };

    impl Amplifier {
        // A biased transconductance amplifier with an RC input match,
        // nonlinear junction current and depletion/diffusion output charge.
        fn build(self, workers: usize) -> Result<Circuit> {
            let mut b = CircuitBuilder::new();
            let [rf, gate, out] = ["rf", "gate", "out"].map(|name| b.node(name));
            let sin = AnalyticWaveform::parse(
                "sin",
                &[self.bias, self.peak, F0, 0., 0., 37.],
                1e-12,
                1.,
            )?;
            b.voltage(rf, GROUND, Source::Analytic(sin));
            b.resistor(rf, gate, 50.);
            b.capacitor(gate, GROUND, self.matching);
            b.vccs(GROUND, out, gate, GROUND, 0.04);
            b.resistor(out, GROUND, self.load);
            b.diode_with_capacitance(
                out,
                GROUND,
                self.isat,
                0.025,
                DiodeCapacitance::new(0.15e-12, 0.9, 0.4, 0.6, 3e-12)?,
            );
            if self.extra_load {
                b.resistor(out, GROUND, 2000.);
            }
            let c = b.build()?;
            c.set_osdi_workers(workers);
            Ok(c)
        }
    }

    fn distance(a: &HarmonicBalance, b: &HarmonicBalance) -> f64 {
        assert_eq!(a.frequency_hz, b.frequency_hz);
        assert_eq!(a.fft_size, b.fft_size);
        assert_eq!(a.harmonics.len(), b.harmonics.len());
        let mut peak = 0_f64;
        for (x, y) in a.harmonics.iter().zip(&b.harmonics) {
            assert_eq!(x.len(), y.len());
            for (&u, &v) in x.iter().zip(y) {
                assert!(u.is_finite() && v.is_finite());
                peak = peak.max((u - v).abs());
            }
        }
        peak
    }

    fn metrics(orbit: &HarmonicBalance, out: Node, ohms: f64) -> (f64, f64) {
        let v = |h: usize| orbit.harmonics[h][out.0].abs();
        assert!(v(1) > BASE.peak / 2. && v(2) > 1e-7 && v(3) > 1e-9);
        // Same HD3 amplitude ratio as HbPowerPoint, not a power ratio.
        (v(3) / v(1), 2. * v(1).powi(2) / ohms)
    }

    // Independent time-domain oracle for the lumped SIN amplifier. Keep
    // the sources connected, then sum the Fourier integrals directly.
    // With a direction, evaluate the tangent on the same phase mesh.
    fn direct(
        c: &Circuit,
        orbit: &HarmonicBalance,
        direction: Option<&HarmonicBalance>,
    ) -> Result<Spectrum> {
        let n = orbit.fft_size as f64;
        let dim = orbit.harmonics[0].len();
        let mut r = vec![vec![Z::default(); dim]; orbit.harmonics.len()];
        for j in 0..orbit.fft_size {
            let cycles = j as f64 / n;
            let t = cycles / orbit.frequency_hz;
            let phase = |h: usize| phasor(TAU * cycles * h as f64);
            let state = |o: &HarmonicBalance| {
                let mut x: Vec<_> = o.harmonics[0].iter().map(|z| z.re).collect();
                for (h, band) in o.harmonics.iter().enumerate().skip(1) {
                    for (dst, &z) in x.iter_mut().zip(band) {
                        *dst += 2. * (z * phase(h)).re;
                    }
                }
                x
            };
            let x = state(orbit);
            let (f, q) = if let Some(dx) = direction {
                let (g, cap) = c.transient_jacobians(t, &x)?;
                let v = state(dx);
                (g.product(&v), cap.product(&v))
            } else {
                (c.flow(t, &x)?, c.charges_at(t, &x)?)
            };
            for (h, band) in r.iter_mut().enumerate() {
                for (i, dst) in band.iter_mut().enumerate() {
                    *dst += Z::new(f[i], TAU * orbit.frequency_hz * h as f64 * q[i])
                        * phase(h).conj()
                        * n.recip();
                }
            }
        }
        Ok(r)
    }

    #[test]
    fn coupled_tangent_matches_phase_products() -> Result<()> {
        let c = BASE.build(1)?;
        let cache = HbDeltaCache::new(&c, F0, K)?;
        let mut direction = cache.baseline().clone();
        for (h, band) in direction.harmonics.iter_mut().enumerate() {
            for (i, z) in band.iter_mut().enumerate() {
                *z = phasor((i + 1) as f64 * h as f64);
            }
        }
        let expected = pack(&direct(&c, cache.baseline(), Some(&direction))?);
        let actual = cache.jacobian.product(&pack(&direction.harmonics));
        for (a, b) in actual.iter().zip(expected) {
            assert!((a - b).abs() <= 1e-13, "{a} vs {b}");
        }
        Ok(())
    }

    #[test]
    fn biased_rf_amplifier_reuses_one_coupled_lu() -> Result<()> {
        let cache = HbDeltaCache::new(&BASE.build(1)?, F0, K)?;
        assert_eq!(cache.baseline_factorizations(), 1);
        assert!(cache.baseline_residual_inf() <= 1e-12);
        for (edit, rank) in [
            (
                Amplifier {
                    matching: 0.72e-12,
                    ..BASE
                },
                2 * K,
            ),
            (Amplifier { load: 51., ..BASE }, 2 * K + 1),
            (
                Amplifier {
                    bias: 0.227,
                    ..BASE
                },
                0,
            ),
            (
                Amplifier {
                    isat: 1.1e-12,
                    ..BASE
                },
                0,
            ),
        ] {
            let c = edit.build(1)?;
            let result = cache.solve(&c, F0, K)?;
            let (cold, steps) = edit.build(1)?.harmonic_balance_counted(F0, K)?;
            let gap = distance(&cold, &result.orbit);
            let out = c.node("out").unwrap();
            let (hd3, power) = metrics(&result.orbit, out, edit.load);
            let (ref_hd3, ref_power) = metrics(&cold, out, edit.load);
            eprintln!("{edit:?} {:?} {:?} cold steps={steps} residual={:e} gap={gap:e} HD3={hd3:e} diff={:e} power={power:e} W diff={:e}",
                result.mode, result.work, result.residual_inf, hd3 - ref_hd3, power - ref_power);
            assert_eq!(result.mode, HbDeltaMode::WarmChordReuse);
            assert_eq!(result.work.full_jacobian_factorizations, 0);
            assert_eq!(result.work.cold_corrections, 0);
            assert_eq!(result.work.woodbury_rank, rank);
            assert!(result.work.chord_iterations > 0 && steps > 0);
            assert!(result.work.baseline_solves >= rank + result.work.chord_iterations);
            assert_ne!(result.circuit_sha256, cache.circuit_sha256());
            assert!(result.residual_inf <= 1e-12 && gap <= 1e-11);
            assert!(norm(&direct(&c, &result.orbit, None)?)? <= 1e-12);
            assert!(norm(&direct(&c, cache.baseline(), None)?)? > 1e-9);
            assert!((hd3 - ref_hd3).abs() <= 1e-11 * ref_hd3);
            assert!((20. * (hd3.log10() - ref_hd3.log10())).abs() <= 1e-11);
            assert!((power - ref_power).abs() <= 1e-11 * ref_power);
        }
        assert_eq!(cache.baseline_factorizations(), 1);
        Ok(())
    }

    fn bits(orbit: &HarmonicBalance) -> Vec<u64> {
        orbit
            .harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
            .collect()
    }

    #[test]
    fn cold_fallback_and_four_worker_certificates() -> Result<()> {
        let run = |workers| -> Result<_> {
            let cache = HbDeltaCache::new(&BASE.build(workers)?, F0, K)?;
            let small = Amplifier { load: 51., ..BASE };
            let mut records = Vec::new();
            for (edit, k, cap, reason) in [
                (small, K, 24, None),
                (BASE, K + 2, 24, Some(HbDeltaFallback::HarmonicsChanged)),
                (
                    Amplifier {
                        peak: 0.008,
                        ..BASE
                    },
                    K,
                    24,
                    Some(HbDeltaFallback::LargeDriveShift),
                ),
                (
                    Amplifier { bias: 0.1, ..BASE },
                    K,
                    24,
                    Some(HbDeltaFallback::LargeDriveShift),
                ),
                (
                    Amplifier {
                        extra_load: true,
                        ..BASE
                    },
                    K,
                    24,
                    Some(HbDeltaFallback::TopologyChanged),
                ),
                (small, K, 1, Some(HbDeltaFallback::IterationLimit)),
            ] {
                let opts = HbDeltaOptions {
                    max_iterations: cap,
                    ..Default::default()
                };
                let result = cache.solve_with_options(&edit.build(workers)?, F0, k, opts)?;
                if let Some(reason) = reason {
                    assert_eq!(result.mode, HbDeltaMode::ColdFallback { reason });
                    let (cold, steps) = edit.build(workers)?.harmonic_balance_counted(F0, k)?;
                    assert_eq!(result.work.cold_corrections, steps);
                    assert!(distance(&cold, &result.orbit) <= 1e-12);
                    assert_eq!(bits(&cold), bits(&result.orbit));
                    if reason == HbDeltaFallback::IterationLimit {
                        assert_eq!(result.work.chord_iterations, cap);
                    }
                } else {
                    assert_eq!(result.mode, HbDeltaMode::WarmChordReuse);
                }
                assert!(result.residual_inf <= opts.tolerance);
                assert_eq!(result.certificate_sha256.len(), 64);
                records.push((
                    bits(&result.orbit),
                    result.mode,
                    result.work,
                    result.residual_inf.to_bits(),
                    result.circuit_sha256,
                    result.certificate_sha256,
                ));
            }
            Ok((bits(cache.baseline()), cache.circuit_sha256(), records))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn common_source_mos_with_inductive_match() -> Result<()> {
        let amplifier = |l, width| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [vdd, rf, tap, gate, drain] =
                ["vdd", "rf", "tap", "gate", "drain"].map(|s| b.node(s));
            b.voltage(vdd, GROUND, Source::Dc(1.8));
            let sin = AnalyticWaveform::parse("sin", &[0.8, 0.025, F0], 1e-12, 1.)?;
            b.voltage(rf, GROUND, Source::Analytic(sin));
            b.resistor(rf, tap, 50.);
            b.inductor(tap, gate, l);
            b.capacitor(gate, GROUND, 0.8e-12);
            b.resistor(vdd, drain, 100.);
            b.capacitor(drain, GROUND, 0.25e-12);
            let mut m = crate::Mos1::new(crate::MosType::Nmos, drain, gate, GROUND, GROUND);
            m.w = width;
            m.kp = 0.005;
            b.mos1(m);
            b.build()
        };
        let cache = HbDeltaCache::new(&amplifier(1e-9, 10e-6)?, F0, 7)?;
        let edit = amplifier(1.2e-9, 10.1e-6)?;
        let result = cache.solve(&edit, F0, 7)?;
        assert_eq!(result.mode, HbDeltaMode::WarmChordReuse);
        assert_eq!(result.work.woodbury_rank, 14);
        assert_eq!(result.work.full_jacobian_factorizations, 0);
        let cold = amplifier(1.2e-9, 10.1e-6)?.harmonic_balance(F0, 7)?;
        assert!(distance(&cold, &result.orbit) <= 1e-11);
        assert!(norm(&direct(&edit, &result.orbit, None)?)? <= 1e-12);
        Ok(())
    }

    #[test]
    fn projected_sources_and_delayed_matching() -> Result<()> {
        let period = F0.recip();
        let drives = [
            Source::Pulse(crate::PulseWaveform {
                lo: 0.,
                hi: 0.1,
                delay: 0.1 * period,
                rise: 0.03 * period,
                fall: 0.04 * period,
                width: 0.61 * period,
                period,
            }),
            Source::RepeatingPwl(crate::RepeatingPwl {
                points: vec![(0., 0.), (0.25 * period, 0.1), (period, 0.)],
                repeat: 0,
                period,
            }),
        ];
        for drive in drives {
            let line = |load| -> Result<_> {
                let mut b = CircuitBuilder::new();
                let [rf, p1, p2] = ["rf", "a", "b"].map(|s| b.node(s));
                b.voltage(rf, GROUND, drive.clone());
                b.resistor(rf, p1, 50.);
                b.tline(crate::Tline {
                    p1,
                    n1: GROUND,
                    p2,
                    n2: GROUND,
                    z0: 50.,
                    td: 0.17 * period,
                })?;
                b.resistor(p2, GROUND, load);
                b.build()
            };
            let cache = HbDeltaCache::new(&line(50.)?, F0, 5)?;
            let result = cache.solve(&line(55.)?, F0, 5)?;
            assert_eq!(result.mode, HbDeltaMode::WarmChordReuse);
            assert_eq!(result.work.chord_iterations, 1);
            assert!(distance(&line(55.)?.harmonic_balance(F0, 5)?, &result.orbit) <= 1e-12);
        }
        Ok(())
    }

    #[test]
    fn parallel_elements_remain_distinct_and_cold_must_certify() -> Result<()> {
        let pair = |loads: [f64; 2]| -> Result<Circuit> {
            let mut b = CircuitBuilder::new();
            let node = b.node("rf");
            let sin = AnalyticWaveform::parse("sin", &[0., 0.001, F0], 1e-12, 1.)?;
            b.current(GROUND, node, Source::Analytic(sin));
            for r in loads {
                b.resistor(node, GROUND, r);
            }
            b.build()
        };
        let cache = HbDeltaCache::new(&pair([2., 2.])?, F0, 3)?;
        let edited = pair([4., 4. / 3.])?;
        let result = cache.solve(&edited, F0, 3)?;
        assert_eq!(result.mode, HbDeltaMode::WarmChordReuse);
        assert_eq!(result.work.woodbury_rank, 0);
        assert_eq!(result.work.chord_iterations, 0);
        assert_ne!(cache.circuit_sha256(), result.circuit_sha256);
        assert_eq!(bits(cache.baseline()), bits(&result.orbit));
        let opts = HbDeltaOptions {
            tolerance: 1e-30,
            max_iterations: 0,
        };
        let err = cache
            .solve_with_options(&BASE.build(1)?, F0, K, opts)
            .unwrap_err();
        assert!(err.to_string().contains("cold HB residual"));
        assert!(cache.solve(&edited, F0, 0).is_err());
        Ok(())
    }
}
