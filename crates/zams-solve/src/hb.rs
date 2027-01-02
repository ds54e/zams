//! Alternating frequency/time harmonic balance for F + dQ/dt = 0.
use super::{is_fatal_osdi_error, Circuit, DcTerms, LineHistory, Source, GROUND};
use crate::floquet::{gmres, GmresWorkspace};
use crate::linear::{parallel, Backend, Matrix};
use crate::sparse_lu::{ComplexGpLu, CscPattern, PatternMap, SparseLuBackend};
use crate::{error, Complex64 as Z, Config, Result, Simulator};
use std::io::Write as _;
use std::{f64::consts::TAU, sync::Arc};

#[path = "hb/coupled_gcrodr.rs"]
mod coupled_gcrodr;
pub use coupled_gcrodr::{HbPowerPoint, HbPowerSweepConfig, HbPowerSweepReport};
#[path = "hb/coupled_precond.rs"]
mod coupled_precond;
#[path = "hb/drive.rs"]
mod drive;
pub use coupled_precond::HbKrylov;
pub(super) use drive::pwl_term;
#[path = "hb/gcro_dr.rs"]
mod gcro_dr;
pub use gcro_dr::{GcroDr, GcroError, KrylovWork};
pub use policy::HB_MAX_TRUNCATION_RTOL;
use policy::{AcPeaks, VERIFY_RTOL};
#[path = "hb/preconditioner.rs"]
mod preconditioner;
use preconditioner::{BandSolves, MeanRows, Operator};
#[path = "hb/scratch.rs"]
mod scratch;
use scratch::{resize_rows, HbGmresScratch, PhaseGrid, TransformBuffers};

#[path = "hb/fft.rs"]
mod fft;
#[path = "hb/newton.rs"]
mod newton;
use newton::NewtonGuard;
pub use newton::{HbNewtonDiagnostic, HbNewtonFailure};
#[path = "hb/envelope.rs"]
mod envelope;
pub use envelope::{EnvelopeOptions, EnvelopeTrace, EnvelopeWork};
#[path = "hb/load_pull.rs"]
mod load_pull;
pub use load_pull::LoadPullPoint;
#[path = "hb/hot_port.rs"]
mod hot_port;
pub use hot_port::{HbSpBand, HbSpFullPoint, HbSpPlan, HbSpPoint, HotPortPoint};
#[path = "hb/auto.rs"]
mod auto;
pub use auto::{AutoHb, AutoHbDiagnostic};
#[path = "hb/resonator.rs"]
mod resonator;
pub use resonator::{ResonatorPoint, ResonatorReport};
#[path = "hb/ppv.rs"]
mod ppv;
pub use ppv::HbAdjoint;
#[path = "hb/pac.rs"]
mod pac;
pub use pac::{HbPacPlan, HbPacStats};
#[path = "hb/pnoise.rs"]
mod pnoise;
#[path = "hb/pnoise_adjoint.rs"]
mod pnoise_adjoint;
pub use pnoise_adjoint::{HbPnoiseAdjoint, HbPnoiseGradient, HbRfAdjoint, HbRfGradient};
#[path = "hb/qp.rs"]
mod qp;
#[path = "hb/sensitivity.rs"]
mod sensitivity;
pub use sensitivity::{HbMismatch, HbMismatchParameter, HbMismatchPoint};
#[path = "hb/stability.rs"]
mod stability;
#[path = "hb/tangent.rs"]
mod tangent;
pub use pnoise::{
    HbCrossNoisePoint, HbFrequencyNoise, HbNoisePart, HbNoisePoint, HbPhaseNoisePoint,
};
pub(super) use ppv::AdjointCache;
pub use qp::{qp_zero_drive_iip3, CertifiedQp, QpHarmonicBalance, QpLattice, QpOptions};
pub(super) use stability::Certificate;
pub use tangent::hb_tangent_unresolved;

// Only a failed numerical correction can leave a verified coarse
// orbit usable. A failed physical or stability check is conclusive.
fn refinement_stalled(e: &crate::api::AmsError) -> bool {
    use HbNewtonFailure::*;
    !is_fatal_osdi_error(e)
        && HbNewtonDiagnostic::from_error(e).is_some_and(|d| {
            matches!(
                d.reason,
                LinearSolve | LineSearch | Stagnation | IterationLimit
            )
        })
}

const MAX_HARMONICS: usize = 31;
// Maximum private order for autonomous orbit refinement.
const REFINED_HARMONICS: usize = 255;
// Even with extra sampling, stay within the largest default K=31 grid.
const MAX_COLLOCATION: usize = (4 * MAX_HARMONICS).next_power_of_two();
// A sharply varying junction conductance couples the whole harmonic
// ladder. After a restart, allow space for all 2K+1 real harmonics of
// one such node plus the drive direction, including on the mixing grid.
const NEWTON_RESTART: usize = 2 * MAX_HARMONICS + 2;
// Inexact Newton directions must still reduce the fresh linear defect
// by four decades. Backtracking and nonlinear convergence remain mandatory.
const NEWTON_STALL_RTOL: f64 = 1e-4;

type WaveTerm = (usize, usize, Z);
type Spectrum = Vec<Vec<Z>>;
type Jacobian = (Matrix, Matrix);

// Retry exhausted iterations only. Singular and non-finite systems keep
// their original diagnostics.
fn gmres_exhausted(err: &crate::api::AmsError) -> bool {
    matches!(err, crate::api::AmsError::ProtocolViolation(s) if s == "periodic GMRES failed to converge")
}

/// Input failures detected before a harmonic balance solve starts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HbInputDiagnostic {
    InvalidFrequency,
    InvalidHarmonics,
    InvalidOversampling,
    SampleLimit,
    EmptyExcitation,
    UnsupportedAdjointSource,
    NoiseSingularity,
    NoiseTruncation,
    ToneCount,
    OutsideFitBand,
    StabilityUndecidable,
    InvalidCertificate,
    Im3Drift,
    UnresolvedIm3,
}

impl HbInputDiagnostic {
    fn error(self, message: impl std::fmt::Display) -> crate::api::AmsError {
        error(format!("{message} [hb_input reason={self:?}]"))
    }

    /// Recover the input failure from a solver error, including wrapped messages.
    pub fn from_error(err: &crate::api::AmsError) -> Option<Self> {
        let crate::api::AmsError::ProtocolViolation(message) = err else {
            return None;
        };
        let (_, fields) = message.split_once("[hb_input reason=")?;
        match fields.split_once(']')?.0 {
            "InvalidFrequency" => Some(Self::InvalidFrequency),
            "InvalidHarmonics" => Some(Self::InvalidHarmonics),
            "InvalidOversampling" => Some(Self::InvalidOversampling),
            "SampleLimit" => Some(Self::SampleLimit),
            "UnresolvedIm3" => Some(Self::UnresolvedIm3),
            "Im3Drift" => Some(Self::Im3Drift),
            "InvalidCertificate" => Some(Self::InvalidCertificate),
            "StabilityUndecidable" => Some(Self::StabilityUndecidable),
            "OutsideFitBand" => Some(Self::OutsideFitBand),
            "ToneCount" => Some(Self::ToneCount),
            "NoiseTruncation" => Some(Self::NoiseTruncation),
            "NoiseSingularity" => Some(Self::NoiseSingularity),
            "EmptyExcitation" => Some(Self::EmptyExcitation),
            "UnsupportedAdjointSource" => Some(Self::UnsupportedAdjointSource),
            _ => None,
        }
    }
}

/// Normalized Fourier series. The time origin follows the independent sources
/// for driven HB and the probe phase for autonomous HB.
/// For each MNA unknown the real waveform is `X[0] + 2 Re Σ X[h] exp(j h 2π f0 t)`.
#[derive(Clone, Debug)]
pub struct HarmonicBalance {
    pub frequency_hz: f64,
    /// Indexed by harmonic (DC through K), then by MNA unknown.
    pub harmonics: Vec<Vec<Z>>,
    /// Base collocation grid size for this harmonic order.
    pub fft_size: usize,
}

fn base_root(j: usize) -> Z {
    // The first five radix-two stages are shared by all larger HB grids.
    // A one-ulp libm difference here can shift a high-Q Newton correction.
    // Round cos and sin at the *binary64* angles TAU*j/32 (evaluated at
    // 90 decimal digits), including their argument rounding near pi/2.
    // Use the same values for cached butterflies and direct phase calls.
    use std::f64::consts::FRAC_1_SQRT_2;
    const ROOTS: [Z; 16] = [
        Z::new(1., 0.),
        Z::new(0.9807852804032304, 0.19509032201612825),
        Z::new(0.9238795325112867, 0.3826834323650898),
        Z::new(0.8314696123025452, 0.5555702330196022),
        Z::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2.next_down()),
        Z::new(0.5555702330196023, 0.8314696123025452),
        Z::new(0.38268343236508984, 0.9238795325112867),
        Z::new(0.19509032201612833, 0.9807852804032304),
        Z::new(6.123233995736766e-17, 1.),
        Z::new(-0.1950903220161282, 0.9807852804032304),
        Z::new(-0.3826834323650897, 0.9238795325112867),
        Z::new(-0.555570233019602, 0.8314696123025455),
        Z::new(-FRAC_1_SQRT_2.next_down(), FRAC_1_SQRT_2),
        Z::new(-0.8314696123025453, 0.5555702330196022),
        Z::new(-0.9238795325112867, 0.3826834323650899),
        Z::new(-0.9807852804032304, 0.1950903220161286),
    ];
    ROOTS[j]
}

fn phase(angle: f64) -> Z {
    let j = (angle.abs() * (32. / TAU)).round() as usize;
    if j < 16 && angle.abs() == TAU * j as f64 / 32. {
        let w = base_root(j);
        return Z::new(w.re, w.im.copysign(angle));
    }
    let (s, c) = angle.sin_cos();
    Z::new(c, s)
}

// Short transforms dominate the contiguous axis of a mixing grid.
// Specialize the radix-two order, retaining the signed zero of each root.
fn short_fft<const N: usize, const SYNTHESIS: bool>(bins: &mut [Z; N]) {
    let (swaps, count) = const {
        let mut pairs = [(0, 0); N];
        let (mut i, mut count) = (1usize, 0);
        while i < N {
            let j = i.reverse_bits() >> (usize::BITS - N.trailing_zeros());
            if i < j {
                pairs[count] = (i, j);
                count += 1;
            }
            i += 1;
        }
        (pairs, count)
    };
    for &(i, j) in &swaps[..count] {
        bins.swap(i, j);
    }
    #[inline]
    fn stage<const W: usize>(bins: &mut [Z], synthesis: bool) {
        for block in bins.as_chunks_mut::<W>().0 {
            for j in 0..W / 2 {
                let w = base_root(j * (32 / W));
                let b = if synthesis { w } else { w.conj() } * block[j + W / 2];
                (block[j], block[j + W / 2]) = (block[j] + b, block[j] - b);
            }
        }
    }
    stage::<2>(bins, SYNTHESIS);
    stage::<4>(bins, SYNTHESIS);
    stage::<8>(bins, SYNTHESIS);
    if N >= 16 {
        stage::<16>(bins, SYNTHESIS);
    }
    if N >= 32 {
        stage::<32>(bins, SYNTHESIS);
    }
    if !SYNTHESIS {
        for v in bins {
            *v = *v * (1. / N as f64);
        }
    }
}

pub(crate) fn fft(bins: &mut [Z], synthesis: bool) {
    // All-positive zeros stay positive in every sum and difference.
    // Preserve the full transform for any negative zero.
    if bins.iter().all(|z| z.re.to_bits() | z.im.to_bits() == 0) {
        return;
    }
    fn run<const S: bool>(bins: &mut [Z]) {
        match bins.len() {
            8 => short_fft::<8, S>(bins.try_into().unwrap()),
            16 => short_fft::<16, S>(bins.try_into().unwrap()),
            32 => short_fft::<32, S>(bins.try_into().unwrap()),
            _ => fft::fft(bins, S),
        }
    }
    if synthesis {
        run::<true>(bins)
    } else {
        run::<false>(bins)
    }
}

fn shifted_harmonics(x: &[Vec<Z>], offset: f64) -> Spectrum {
    let mut shifted = x.to_vec();
    for (h, column) in shifted.iter_mut().enumerate().skip(1) {
        let rotation = phase(h as f64 * offset);
        for v in column {
            *v = *v * rotation;
        }
    }
    shifted
}

fn time_derivative(x: &[Vec<Z>], omega: f64) -> Spectrum {
    let mut rate = vec![vec![Z::default(); x[0].len()]; x.len()];
    time_derivative_into(x, omega, &mut rate);
    rate
}

fn time_derivative_into(x: &[Vec<Z>], omega: f64, rate: &mut [Vec<Z>]) {
    for (h, (block, band)) in rate.iter_mut().zip(x).enumerate() {
        for (dst, &z) in block.iter_mut().zip(band) {
            *dst = Z::new(0., h as f64 * omega) * z;
        }
    }
}

impl HarmonicBalance {
    pub(crate) fn phase_states(&self) -> Vec<Vec<f64>> {
        synthesize(&self.harmonics, self.fft_size)
    }
}

fn synthesize(x: &[Vec<Z>], n: usize) -> Vec<Vec<f64>> {
    let mut samples = vec![vec![0.; x[0].len()]; n];
    synthesize_into(x, &mut samples, &mut vec![Z::default(); n]);
    samples
}

// Conjugation and the butterflies can change the sign of zero even when
// all coefficients compare equal to zero.
fn synthesize_row(x: &[Vec<Z>], row: usize, bins: &mut [Z]) {
    // The retained prefix and its conjugate suffix overwrite the old bins.
    let end = bins.len() - (x.len() - 1);
    if end > x.len() {
        bins[x.len()..end].fill(Z::default());
    }
    bins[0] = x[0][row];
    for (h, column) in x.iter().enumerate().skip(1) {
        bins[h] = column[row];
        bins[bins.len() - h] = column[row].conj();
    }
    fft(bins, true);
}

fn synthesize_into(x: &[Vec<Z>], samples: &mut [Vec<f64>], bins: &mut [Z]) {
    for row in 0..samples[0].len() {
        synthesize_row(x, row, bins);
        for (s, bin) in samples.iter_mut().zip(bins.iter()) {
            s[row] = bin.re;
        }
    }
}

// Transform flow and charge separately so small charges retain their precision.
fn balance(flow: &[Vec<f64>], charge: &[Vec<f64>], highest: usize, omega: f64) -> Spectrum {
    balance_with_frequency_column(flow, charge, highest, omega, None)
}

// At fixed Fourier coefficients the log-frequency column is exactly j h ω Q_h.
fn balance_with_frequency_column(
    flow: &[Vec<f64>],
    charge: &[Vec<f64>],
    highest: usize,
    omega: f64,
    column: Option<&mut Spectrum>,
) -> Spectrum {
    let mut residual = Spectrum::new();
    TransformBuffers::default().balance_into(flow, charge, highest, omega, column, &mut residual);
    residual
}

impl TransformBuffers {
    fn balance_into(
        &mut self,
        flow: &[Vec<f64>],
        charge: &[Vec<f64>],
        highest: usize,
        omega: f64,
        mut column: Option<&mut Spectrum>,
        residual: &mut Spectrum,
    ) {
        resize_rows(residual, highest + 1, flow[0].len());
        let (f, q) = (&mut self.f, &mut self.q);
        f.resize(flow.len(), Z::default());
        q.resize(charge.len(), Z::default());
        for row in 0..flow[0].len() {
            for (bin, s) in f.iter_mut().zip(flow) {
                *bin = Z::new(s[row], 0.);
            }
            // A constant charge has exactly zero time derivative.
            let q0 = charge[0][row];
            for (bin, s) in q.iter_mut().zip(charge) {
                *bin = Z::new(s[row] - q0, 0.);
            }
            fft(f, false);
            fft(q, false);
            for (h, r) in residual.iter_mut().enumerate() {
                let displacement = Z::new(0., omega * h as f64) * q[h];
                r[row] = f[h] + displacement;
                if let Some(column) = column.as_mut() {
                    column[h][row] = displacement;
                }
            }
        }
    }
}

// Real GMRES coordinates: no redundant imaginary DC or negative-frequency bins.
fn pack(x: &[Vec<Z>]) -> Vec<f64> {
    let mut v = vec![0.; (2 * x.len() - 1) * x[0].len()];
    pack_into(x, &mut v);
    v
}

fn pack_into(x: &[Vec<Z>], v: &mut [f64]) {
    let mut rows = v.chunks_exact_mut(x[0].len());
    for (h, block) in x.iter().enumerate() {
        for (dst, z) in rows.next().unwrap().iter_mut().zip(block) {
            *dst = z.re;
        }
        if h > 0 {
            for (dst, z) in rows.next().unwrap().iter_mut().zip(block) {
                *dst = z.im;
            }
        }
    }
    debug_assert!(rows.next().is_none());
}

fn unpack(v: &[f64], dim: usize) -> Spectrum {
    let mut spectrum = Spectrum::new();
    unpack_into(v, dim, &mut spectrum);
    spectrum
}

fn unpack_into(v: &[f64], dim: usize, spectrum: &mut Spectrum) {
    resize_rows(spectrum, (v.len() / dim).div_ceil(2), dim);
    let mut rows = v.chunks_exact(dim);
    for (dst, &a) in spectrum[0].iter_mut().zip(rows.next().unwrap()) {
        *dst = Z::new(a, 0.);
    }
    for block in &mut spectrum[1..] {
        let re = rows.next().unwrap();
        let im = rows.next().unwrap();
        for ((dst, &a), &b) in block.iter_mut().zip(re).zip(im) {
            *dst = Z::new(a, b);
        }
    }
}

fn add_waves(waves: &[Vec<WaveTerm>], r: &mut [Vec<Z>], x: &[Vec<Z>]) {
    for ((block, state), terms) in r.iter_mut().zip(x).zip(waves) {
        for &(i, j, gain) in terms {
            block[i] += gain * state[j];
        }
    }
}

struct System {
    drive_bin: usize,
    load: Option<load_pull::Boundary>,
    workers: Vec<Circuit>,
    n: usize,
    omega: f64,
    dc_drive: Vec<f64>,
    drive: Spectrum,
    // Wave equations and DC winding constraints beyond instantaneous MNA.
    waves: Vec<Vec<WaveTerm>>,
}

// Only rows untouched by nonlinear device stamps can use a constant
// Jacobian to evaluate their full AC balance.
struct HbDevices {
    linear_rows: Vec<bool>,
    nonlinear_inputs: Vec<usize>,
}

// A behavioral output may inject a constant current even when no
// voltage derivative is present. Its other terminals are controls.
fn stamps_terminal(d: &dyn crate::DeviceEval, i: usize) -> bool {
    i < 2 && d.behavioral_source().is_some()
        || (0..d.nodes().len()).any(|j| {
            d.has_nonlinear_resist() && d.resist_entry(i, j)
                || d.has_nonlinear_charge() && d.charge_entry(i, j)
        })
}

impl HbDevices {
    fn new(circuit: &Circuit) -> Self {
        let mut linear_rows = vec![true; circuit.core.init.len()];
        let mut nonlinear_inputs = Vec::new();
        let mut mark_terminal = |node: crate::Node, stamps: bool| {
            if let Some(linear) = linear_rows.get_mut(circuit.residual_row(node).0) {
                *linear &= !stamps;
            }
            if node != GROUND {
                nonlinear_inputs.push(node.0);
            }
        };
        for diode in &circuit.core.diodes {
            mark_terminal(diode.p, true);
            mark_terminal(diode.n, true);
        }
        for (index, device) in circuit.core.devices.iter().enumerate() {
            let d = &*device.0;
            if d.has_nonlinear_resist() || d.has_nonlinear_charge() {
                // An insulated gate can control the channel without stamping
                // its own KCL. Keep it as an input even when its row is linear.
                // External models can inject current independent of all
                // voltages, even on a structurally empty Jacobian row.
                let external = circuit.core.external_devices.binary_search(&index).is_ok();
                for (i, &node) in d.nodes().iter().enumerate() {
                    mark_terminal(
                        node,
                        external && !d.read_only_terminal(i) || stamps_terminal(d, i),
                    );
                }
            }
        }
        if let Some(native) = &circuit.workspace.lock().unwrap().native {
            for arena in &native.pool.lock().unwrap().devices {
                for &row in &arena.scatter().local_to_external {
                    mark_terminal(crate::Node(row as usize), true);
                }
            }
        }
        nonlinear_inputs.sort_unstable();
        nonlinear_inputs.dedup();
        Self {
            linear_rows,
            nonlinear_inputs,
        }
    }

    // Propagate exact zero AC through homogeneous algebraic equations,
    // including an undriven divider and its voltage buffer. Such rows have
    // no local carrier against which to measure a relative error.
    fn fixed_ac_zeros(
        &self,
        circuit: &Circuit,
        (g, c): &Jacobian,
        drive: &[Vec<Z>],
        waves: &[Vec<WaveTerm>],
        loaded: impl Fn(usize) -> bool,
    ) -> Vec<usize> {
        implied_zeros(
            g,
            0..g.dim(),
            dc_rails(circuit, drive),
            |_, _| true,
            |row| {
                !self.linear_rows[row]
                    || loaded(row)
                    || drive.iter().any(|b| b[row] != Z::default())
                    || c.row(row).iter().any(|&(_, v)| v != 0.)
                    || waves.iter().flatten().any(|&(i, ..)| i == row)
            },
        )
    }

    // A homogeneous one-term KCL row requires exact zero. A relative
    // test on its lone current cannot accept even a roundoff-sized error.
    fn open_currents(
        &self,
        circuit: &Circuit,
        (g, c): &Jacobian,
        waves: &[Vec<WaveTerm>],
        driven: impl Fn(usize) -> bool,
    ) -> Vec<usize> {
        self.single_currents(circuit, g, |row| {
            driven(row)
                || c.row(row).iter().any(|&(_, v)| v != 0.)
                || waves.iter().flatten().any(|&(i, ..)| i == row)
        })
    }

    fn single_currents(
        &self,
        circuit: &Circuit,
        g: &Matrix,
        excluded: impl Fn(usize) -> bool,
    ) -> Vec<usize> {
        let kcl = (0..g.dim()).filter(|&row| self.linear_rows[row] && !circuit.source_branch(row));
        implied_zeros(
            g,
            kcl,
            Vec::new(),
            |col, gain| gain.abs() == 1. && circuit.source_branch(col),
            excluded,
        )
    }
}

// Propagate homogeneous constraints through series branches and
// cascaded voltage sources. Ignore stored zeros in frozen sparsity.
fn implied_zeros(
    g: &Matrix,
    rows: impl Iterator<Item = usize> + Clone,
    mut zeros: Vec<usize>,
    eligible: impl Fn(usize, f64) -> bool,
    excluded: impl Fn(usize) -> bool,
) -> Vec<usize> {
    let mut fixed = vec![false; g.dim()];
    for &i in &zeros {
        fixed[i] = true;
    }
    loop {
        let before = zeros.len();
        for row in rows.clone() {
            let mut terms = g.row(row).iter().filter(|&&(i, v)| !fixed[i] && v != 0.);
            if let Some(&(i, gain)) = terms.next() {
                if eligible(i, gain) && terms.next().is_none() && !excluded(row) {
                    zeros.push(i);
                    fixed[i] = true;
                }
            }
        }
        if zeros.len() == before {
            return zeros;
        }
    }
}

#[derive(Default)]
struct Forcing {
    rhs: Vec<(Z, f64)>,
    scales: Vec<f64>,
}

// RHS of the instantaneous row after moving its exact wave terms to the right.
fn harmonic_rhs(drive: &[Z], waves: &[WaveTerm], x: &[Z], gain: f64, rhs: &mut Vec<(Z, f64)>) {
    rhs.clear();
    rhs.extend(drive.iter().map(|&z| (z * gain, z.abs() * gain)));
    for &(row, col, z) in waves {
        let term = z * x[col];
        rhs[row].0 -= term;
        rhs[row].1 += term.abs();
    }
}

// Krylov products and unforced rows only use the residual, so allow
// the compiler to discard their scale reductions.
#[inline]
fn linear_harmonic_balance(
    (g, c): &Jacobian,
    row: usize,
    omega: f64,
    x: &[Z],
    (rhs, mut scale): (Z, f64),
) -> (Z, f64) {
    let mut residual = Z::default() - rhs;
    let mut add = |term: Z| {
        residual += term;
        scale += term.abs();
    };
    for &(j, gain) in g.row(row) {
        add(x[j] * gain);
    }
    for &(j, cap) in c.row(row) {
        add(x[j] * Z::new(0., omega * cap));
    }
    (residual, scale)
}

struct DrivenSystem {
    system: System,
    jacobian: Jacobian,
    devices: HbDevices,
}

// Use the final sampling mesh throughout. Only the number of retained
// Fourier unknowns changes, so prolongation preserves phase and amplitude.
fn orders(k: usize) -> impl Iterator<Item = usize> {
    [1, 3, 7].into_iter().filter(move |&h| h < k).chain([k])
}

fn collocation_size(k: usize) -> Result<usize> {
    if !(1..=MAX_HARMONICS).contains(&k) {
        return Err(HbInputDiagnostic::InvalidHarmonics.error(format!(
            "harmonic balance requires 1 <= K <= {MAX_HARMONICS}, got K={k}"
        )));
    }
    Ok((4 * k).next_power_of_two().max(16))
}

fn driven_grid(behavioral: bool, f0: f64, k: usize, oversampling: usize) -> Result<usize> {
    if !f0.is_finite() || f0 <= 0. {
        return Err(HbInputDiagnostic::InvalidFrequency.error(format!(
            "harmonic balance requires finite f0 > 0, got {f0} Hz"
        )));
    }
    let base = collocation_size(k)?;
    let limit = MAX_COLLOCATION / base;
    if !(1..=limit).contains(&oversampling) {
        return Err(HbInputDiagnostic::InvalidOversampling.error(format!(
            "harmonic balance oversampling factor must be in 1..={limit} for K={k}, got {oversampling}"
        )));
    }
    let n = (base * oversampling).next_power_of_two();
    if !(TAU * f0 * (verification_size(n, behavioral) / 2) as f64).is_finite() {
        return Err(HbInputDiagnostic::InvalidFrequency.error(format!(
            "harmonic balance frequency grid overflow at f0={f0:e} Hz"
        )));
    }
    Ok(n)
}

fn verification_size(n: usize, behavioral: bool) -> usize {
    // Behavioral laws can switch inside a narrow voltage interval
    // without any tangent on the Newton grid. Resolve at least 1/8192
    // of a cycle before accepting their out-of-band residual.
    (16 * n).max(if behavioral { 8192 } else { 1024 })
}

// Accuracy limits shared by driven, two-tone, envelope, load-pull and
// autonomous HB. Newton tolerances, the omitted spectrum and arithmetic
// roundoff are separate budgets: loosening one never loosens another.
mod policy {
    use super::*;

    /// Strict spectral limit. It also bounds the tightest user request.
    pub(super) const VERIFY_RTOL: f64 = 1e-6;
    /// Loosest spectral limit, whatever RELTOL requests.
    pub const HB_MAX_TRUNCATION_RTOL: f64 = 1e-4;
    // Depletion and channel charges are functions of a voltage shifted by a
    // built-in or flatband potential of about one volt. This shift does not
    // appear in any MNA unknown, e.g. on a body tied to a grounded source.
    const INTERNAL_POTENTIAL: f64 = 1.;

    impl Circuit {
        /// Set the relative limit on the omitted harmonic spectrum independently
        /// of RELTOL, e.g. for power readouts of a deck with tight Newton
        /// tolerances. The accepted range is 1e-6 through 1e-4.
        pub fn set_hb_truncation_rtol(&mut self, rtol: f64) -> Result<()> {
            if !(VERIFY_RTOL..=HB_MAX_TRUNCATION_RTOL).contains(&rtol) {
                return Err(error(format!(
                    "HB truncation tolerance must be in {VERIFY_RTOL:e}..={HB_MAX_TRUNCATION_RTOL:e}, got {rtol:e}"
                )));
            }
            self.hb_truncation = Some(rtol);
            Ok(())
        }

        // Keep spectral truncation one decade below RELTOL. Tight decks retain
        // the original verification threshold, and loose decks still have a cap.
        pub(super) fn hb_truncation_rtol(&self) -> f64 {
            self.hb_truncation.unwrap_or_else(|| {
                (self.newton_tolerances()[0] / 10.).clamp(VERIFY_RTOL, HB_MAX_TRUNCATION_RTOL)
            })
        }

        // Name the setting behind a refusal, but never suggest loosening a limit
        // that is already at its ceiling.
        pub(super) fn hb_truncation_hint(&self) -> String {
            if self.hb_truncation.is_some() || self.hb_truncation_rtol() >= HB_MAX_TRUNCATION_RTOL {
                return "increase the harmonic order".into();
            }
            format!(
                "increase the harmonic order or RELTOL, which is {:e}. The limit is RELTOL/10 within {VERIFY_RTOL:e}..{HB_MAX_TRUNCATION_RTOL:e}",
                self.newton_tolerances()[0]
            )
        }

        // Express the absolute part of the AC budget in the same units as the
        // retained row scale. Reserve one tenth of the KCL or KVL tolerance,
        // capped at the deck defaults so loose DC settings cannot hide a tail.
        pub(super) fn hb_ac_truncation_scale(&self, row: usize, scale: f64) -> f64 {
            // A load-pull equation lives entirely in Fourier space.
            if row >= self.core.init.len() {
                return scale;
            }
            let [rel, amp, volt] = self.newton_tolerances();
            let [_, default_amp, default_volt] = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES;
            let atol = if self.source_branch(row) {
                volt.min(default_volt)
            } else {
                self.residual_atol(row, amp.min(default_amp))
            };
            // Even a sub-ABSTOL signal must resolve its own spectrum. Bound
            // the combined budget by RELTOL and the existing spectral ceiling.
            let rtol = self.hb_truncation_rtol();
            let cap = self
                .hb_truncation
                .unwrap_or_else(|| rel.clamp(VERIFY_RTOL, HB_MAX_TRUNCATION_RTOL));
            (scale + atol / (10. * rtol)).min(scale * (cap / rtol))
        }

        // Largest defect of an independent physical residual, in units of the
        // deck's truncation limit. Only the AC check includes the absolute
        // allowance. Leave DC and each retained harmonic's local scale untouched.
        pub(super) fn hb_truncation_defect(
            &self,
            check: &mut Verification,
            e: &mut Evaluation,
            omega: f64,
        ) -> f64 {
            for (row, scale) in e.scale.last_mut().unwrap().iter_mut().enumerate() {
                *scale = self.hb_ac_truncation_scale(row, *scale);
            }
            check.measure(e, omega, self.hb_truncation_rtol())
        }

        // Matched port and load conductances can cancel in the assembled matrix.
        // Their individual currents still set the roundoff scale for a harmonic.
        pub(super) fn add_linear_branch_magnitudes(&self, block: &[Z], scale: &mut [f64]) {
            let voltage = |node: crate::Node| block.get(node.0).copied().unwrap_or_default();
            for &(p, n, c, d, g) in &self.core.linear_branches {
                let magnitude = ((voltage(c) - voltage(d)) * g).abs();
                for row in [p, n].map(|n| self.residual_row(n)) {
                    if row != GROUND {
                        scale[row.0] += magnitude;
                    }
                }
            }
        }

        // Only reactive OSDI stamps incur rounding against a built-in
        // potential. Map tied pins to their assembled charge rows.
        pub(super) fn hb_charge_references(&self) -> Vec<f64> {
            if self.core.layouts.is_empty() {
                return Vec::new();
            }
            let mut reference = vec![0.; self.core.init.len()];
            for layout in self.core.layouts.iter() {
                for (row, col, reactive) in layout.entries() {
                    if reactive && col != GROUND && self.residual_row(row) != GROUND {
                        reference[self.residual_row(row).0] = INTERNAL_POTENTIAL;
                    }
                }
            }
            reference
        }

        // Ideal voltage laws pass a source on without attenuation. An input on
        // such a path carries the user's own stimulus, however small it is. The
        // same holds for a controlled source that injects a sensed current.
        fn hb_ideally_driven(&self, input: usize, driven: impl Fn(usize) -> bool) -> bool {
            let mut seen = vec![false; self.core.init.len()];
            let mut pending = vec![input];
            seen[input] = true;
            while let Some(pin) = pending.pop() {
                // Norton drives stamp KCL directly, without a KVL branch.
                let row = self.residual_row(crate::Node(pin));
                if row != GROUND && driven(row.0) {
                    return true;
                }
                for law in &self.core.kvl {
                    let row = self.core.g.row(law.row.0);
                    if !row.iter().any(|&(j, v)| j == pin && v != 0.) {
                        if pin != law.row.0 && self.core.g.get(pin, law.row.0) != 0. {
                            return true;
                        }
                        continue;
                    }
                    if driven(law.row.0) {
                        return true;
                    }
                    for &(j, v) in row {
                        if v != 0. && !seen[j] {
                            seen[j] = true;
                            pending.push(j);
                        }
                    }
                }
            }
            false
        }

        // An input whose AC disappears below its DC voltage cannot drive the
        // sampled device laws. A filtered bias does this when its ripple falls
        // below the last digit while earlier filter sections still resolve it.
        // Bound the current that the laws miss by the largest tangent on the
        // orbit, also at both neighbouring voltages because the sampled one can
        // be a stationary point. Accept the input only if every affected row
        // carries an AC current that is larger by the strict spectral limit, and
        // never if a source prescribes it.
        pub(super) fn hb_input_negligible<'a>(
            &self,
            input: usize,
            states: &[Vec<f64>],
            bands: impl Iterator<Item = (f64, &'a [Z])>,
            driven: impl Fn(usize) -> bool,
        ) -> Result<bool> {
            // A filtered MOS gate or a cut-off BJT collector can see
            // sub-ulp ripple from an active device. Restrict the estimate
            // to continuous laws: a comparator can have zero derivatives
            // on both sides of a jump.
            let pin = crate::Node(input);
            if self.hb_ideally_driven(input, driven)
                || self.core.layouts.iter().any(|l| l.rows().contains(&input))
                || self.core.devices.iter().enumerate().any(|(i, d)| {
                    d.0.nodes().contains(&pin)
                        && self
                            .core
                            .mos1_group
                            .binary_search_by_key(&i, |&(id, _)| id)
                            .is_err()
                        && !(d.0.nodes()[0] == pin
                            && self
                                .core
                                .bjts
                                .iter()
                                .any(|bjt| std::ptr::addr_eq(d.0.as_ref(), bjt.as_ref())))
                })
            {
                return Ok(false);
            }
            let dim = self.core.init.len();
            let mut ac = vec![(0., 0.); dim];
            for (omega, band) in bands {
                for ((v, rate), z) in ac.iter_mut().zip(band) {
                    *v += z.abs();
                    *rate += omega.abs() * z.abs();
                }
            }
            let mut peaks = vec![(0_f64, 0_f64); dim];
            let neighbours = [f64::next_down, |v| v, f64::next_up];
            for (state, shift) in states
                .iter()
                .flat_map(|state| neighbours.map(|shift: fn(f64) -> f64| (state, shift)))
            {
                let mut state = state.clone();
                state[input] = shift(state[input]);
                let (g, c) = self.transient_jacobians(0., &state)?;
                for (row, (unseen, retained)) in peaks.iter_mut().enumerate() {
                    let nonlinear = |m: &Matrix, linear: &Matrix| {
                        (m.get(row, input) - linear.get(row, input)).abs()
                    };
                    let missed = nonlinear(&g, &self.core.g) * ac[input].0
                        + nonlinear(&c, &self.core.q.lin) * ac[input].1;
                    let flow: f64 = g.row(row).iter().map(|&(j, v)| v.abs() * ac[j].0).sum();
                    let charge: f64 = c.row(row).iter().map(|&(j, v)| v.abs() * ac[j].1).sum();
                    if !(missed + flow + charge).is_finite() {
                        return Err(error("non-finite HB input sensitivity"));
                    }
                    *unseen = unseen.max(missed);
                    *retained = retained.max(flow + charge);
                }
            }
            Ok(peaks
                .iter()
                .all(|&(unseen, retained)| unseen <= VERIFY_RTOL * retained))
        }
    }

    // Bound each Jacobian product using only the signal on its own
    // column. Even another voltage in the same circuit can be unrelated.
    pub(super) struct AcPeaks(Vec<f64>);

    impl AcPeaks {
        pub(super) fn new(bands: &[Vec<Z>]) -> Self {
            let mut peaks = vec![0_f64; bands[0].len()];
            for band in bands {
                for (peak, z) in peaks.iter_mut().zip(band) {
                    *peak = peak.max(z.abs());
                }
            }
            Self(peaks)
        }

        pub(super) fn row_norm(&self, row: &[(usize, f64)]) -> f64 {
            row.iter().map(|&(j, v)| v.abs() * self.0[j]).sum()
        }
    }
}

impl Circuit {
    // Even a time-invariant OSDI or typed analog law can have a narrow
    // voltage window with no tangent on the Newton grid.
    // Use the same grid for frequency bounds and the independent residual.
    fn needs_fine_hb_grid(&self) -> bool {
        self.traits().osdi || self.core.has_behavioral_sources || self.has_opaque_time_law()
    }

    /// White sources of named SPICE resistors in their assembled residual
    /// coordinates. The density is in A²/Hz for KCL and V²/Hz for KVL.
    pub fn named_resistor_noise(
        &self,
    ) -> impl Iterator<Item = (&str, (crate::Node, crate::Node, f64))> {
        self.core.sens_devices.iter().filter_map(|(name, d)| {
            if let super::sens::Device::Resistor(i, ..) = d {
                Some((name.as_str(), self.resistor_noise(*i)))
            } else {
                None
            }
        })
    }

    /// Indices for [Self::device_white_noise] in SPICE Q/J assembly order.
    /// These are the multi-terminal junction devices. Diode charges and
    /// other noiseless stamps can leave gaps between their indices.
    pub fn junction_transistor_indices(&self) -> impl Iterator<Item = usize> + '_ {
        self.core.devices.iter().enumerate().filter_map(|(i, d)| {
            if d.0.nodes().len() < 3
                || self
                    .core
                    .mos1_group
                    .binary_search_by_key(&i, |&(id, _)| id)
                    .is_ok()
            {
                return None;
            }
            let mut junction = false;
            d.0.dc_junctions(&mut |_, _, _, _| junction = true);
            junction.then_some(i)
        })
    }

    // Keep the local wave equations in the sampled Jacobian. The remote
    // waves are linear and enter only through their exact frequency response.
    fn hb_instantaneous(&mut self) {
        self.line_history = vec![LineHistory::default(); self.line_history.len()].into();
        self.channels = Arc::default();
        self.reset_replay_caches();
    }

    // Replace the two sampled Bessel equations by y+z=If/qb and
    // z+(D-1)*(y+z)=0. Thus y=D*If/qb for every signed harmonic, even
    // under large-signal drive. Wave terms enter both residual and tangent.
    pub(super) fn bjt_waves(&self, hz: f64, terms: &mut Vec<WaveTerm>) {
        if hz == 0. || self.core.bjt_phase.is_empty() {
            return;
        }
        for bjt in &self.core.bjts {
            let Some([y, z]) = bjt.phase_rows() else {
                continue;
            };
            let angle = TAU * (hz * bjt.excess_delay());
            let m = bjt.copies();
            let correction = (phase(-angle) - Z::new(1., 0.)) * m;
            terms.push((y.0, z.0, Z::new(0., -m * angle / 3.)));
            terms.push((z.0, y.0, correction + Z::new(0., m * angle)));
            terms.push((z.0, z.0, correction));
        }
    }

    fn hb_wave_terms(&self, hz: f64) -> Result<Vec<WaveTerm>> {
        let mut terms = Vec::new();
        // The tree already enforces each chord voltage at DC. Match DC
        // Newton's -I_chord stamp in both the residual and its Jacobian.
        // Every nonzero frequency retains the full winding flux law.
        if hz == 0. {
            for &crate::Node(i) in &self.core.dc_chords {
                terms.push((i, i, Z::new(-1., 0.)));
            }
        }
        self.bjt_waves(hz, &mut terms);
        self.core.for_each_delay_stamp(|td, stamp| {
            let delay = phase(-TAU * (hz * td));
            for &(row, col, g) in stamp {
                if col != GROUND {
                    terms.push((row.0, col.0, delay * g));
                }
            }
            Ok(())
        })?;
        for channel in self.channels.iter() {
            let s = channel.scattering(hz.abs())?;
            for (&row, gains) in channel
                .waves
                .iter()
                .zip(s.chunks_exact(channel.waves.len()))
            {
                for (&col, &gain) in channel.waves.iter().zip(gains) {
                    terms.push((row.0, col.0, if hz < 0. { gain.conj() } else { gain }));
                }
            }
        }
        if terms.iter().any(|(_, _, gain)| !gain.is_finite()) {
            return Err(error(format!("non-finite wave stamp at {hz} Hz")));
        }
        Ok(terms)
    }

    /// Validate a driven single-tone deck without computing the bias or orbit.
    pub fn check_hb_drive(&self, f0: f64, k: usize) -> Result<()> {
        if let Some(control) = self.hb_transient_control {
            return Err(error(format!(
                "harmonic balance does not support {control}"
            )));
        }
        self.hb_forcing(f0, k)
    }

    fn hb_forcing(&self, f0: f64, k: usize) -> Result<()> {
        driven_grid(self.needs_fine_hb_grid(), f0, k, 1)?;
        self.hb_drives([f0], [k])?;
        Ok(())
    }

    fn hb_validate_devices(&self) -> Result<()> {
        if self.core.osdi_absdelay {
            return Err(error("OSDI absdelay is unsupported in harmonic balance"));
        }
        if self.tral.is_some() {
            return Err(error("harmonic balance does not support TRAL"));
        }
        for (present, feature) in [
            (!self.switches.is_empty(), "switches"),
            (!self.transitions.is_empty(), "transitions"),
            (!self.drivers.is_empty(), "drivers"),
            (!self.norton_drives.is_empty(), "Norton drives"),
        ] {
            if present {
                return Err(error(format!(
                    "harmonic balance does not support {feature}"
                )));
            }
        }
        if !self.osdi_periodic_memoryless() {
            return Err(error("harmonic balance requires memoryless OSDI instances"));
        }
        if !self.core.smooth.is_empty()
            || self.core.devices.iter().any(|d| !d.0.is_time_invariant())
        {
            return Err(error("harmonic balance requires explicit single-tone sources and time-invariant device laws"));
        }
        Ok(())
    }

    // The setup probes use nanosecond offsets, independent of the drive.
    // On an isolated HB worker, hold each instance at the same bias across
    // the verification mesh. Compare before scatter so opposite time-varying
    // devices cannot cancel. Include a second cycle with a coprime grid.
    fn hb_check_osdi_time(&self, hz: f64, bias: impl Fn(usize) -> f64) -> Result<()> {
        use super::osdi::native_error;
        use zams_osdi::abi::ANALYSIS_TRAN;

        let w = self.workspace.lock().unwrap();
        let Some(native) = &w.native else {
            return Ok(());
        };
        let n = verification_size(MAX_COLLOCATION, false);
        for arena in &mut native.pool.lock().unwrap().devices {
            if !arena.stamp_may_depend_on_time() {
                continue;
            }
            let local: Vec<_> = arena
                .scatter()
                .local_to_external
                .iter()
                .map(|&row| bias(row as usize))
                .collect();
            // Also exercise a nonzero terminal bias, as in the purity
            // probes. Both I and dI/dV may vanish at the DC operating point.
            let mut excited = vec![0.; local.len()];
            for (i, &class) in arena.scatter().slot_class.iter().enumerate() {
                if class == zams_osdi::SlotClass::Terminal {
                    excited[i] = 0.05 / (1 + i) as f64;
                }
            }
            let start = arena.snapshot();
            let mut reference = Vec::new();
            let mut sample = |local: &[f64], t: f64| -> Result<()> {
                let stamp = arena
                    .eval_with_gmin(local, t, ANALYSIS_TRAN, self.core.gmin)
                    .map_err(native_error)?;
                let words = [stamp.f, stamp.q, stamp.jr, stamp.jq]
                    .into_iter()
                    .flatten()
                    .map(|v| v.to_bits())
                    .chain([stamp.bound_step.map_or(u64::MAX, f64::to_bits)]);
                if t == 0. {
                    reference.clear();
                    reference.extend(words);
                } else if !words.eq(reference.iter().copied()) {
                    return Err(error(format!("harmonic balance requires memoryless OSDI instances (time-dependent stamp at {t:e} s, use pss)")));
                }
                Ok(())
            };
            let result = [&local, &excited].into_iter().try_for_each(|at| {
                sample(at, 0.)?;
                for i in 1..=n {
                    sample(at, (i as f64 / n as f64) / hz)?;
                }
                for i in 1..=n {
                    sample(at, (1. + i as f64 / (n + 1) as f64) / hz)?;
                }
                Ok(())
            });
            arena.restore(&start).map_err(native_error)?;
            result?;
        }
        Ok(())
    }

    fn hb_biased_worker(&self, bias: Vec<f64>) -> Result<Circuit> {
        let mut circuit = self.worker_clone()?;
        if !circuit.osdi_periodic_memoryless() {
            return Err(error("harmonic balance requires memoryless OSDI instances"));
        }
        for ((_, _, s), dc) in circuit.edit_sources().iter_mut().zip(bias) {
            *s = Source::Dc(dc);
        }
        Ok(circuit)
    }

    fn hb_bias(&self, bias: Vec<f64>) -> Result<(Circuit, Vec<f64>, Vec<f64>)> {
        let mut circuit = self.hb_biased_worker(bias)?;
        let dc = circuit.dc(0., &Backend::Sparse)?;
        let dc_drive = circuit.take_hb_dc_drive();
        circuit.hb_instantaneous();
        Ok((circuit, dc, dc_drive))
    }

    fn take_hb_dc_drive(&mut self) -> Vec<f64> {
        // Apply independent DC currents directly to bin zero. Adding opposite
        // large sources to every time sample would round away small AC flows.
        let mut dc_drive = vec![0.; self.core.init.len()];
        for (p, n, source) in &self.core.sources {
            let value = source.value(0.);
            for (node, sign) in [(*p, 1.), (*n, -1.)] {
                let row = self.residual_row(node);
                if row != GROUND {
                    dc_drive[row.0] += sign * value;
                }
            }
        }
        for (_, _, source) in self.edit_sources() {
            *source = Source::Dc(0.);
        }
        dc_drive
    }

    // Each phase batch needs its own Newton workspace and memoryless native
    // arenas. Use the worker budget across phases, including on the caller.
    fn into_phase_workers(self, samples: usize) -> Result<Vec<Circuit>> {
        let count = self.workspace.lock().unwrap().workers.min(samples);
        self.set_osdi_workers(1);
        let mut workers = Vec::with_capacity(count);
        for _ in 1..count {
            let worker = self.worker_clone()?;
            if !worker.osdi_periodic_memoryless() {
                return Err(error("harmonic balance requires memoryless OSDI instances"));
            }
            workers.push(worker);
        }
        workers.push(self);
        Ok(workers)
    }

    /// Solve a periodic circuit with DC, SIN and PULSE sources at f0 (Hz).
    /// K is the highest positive harmonic, in 1..=31. PULSE uses its steady
    /// periodic extension, with delay as phase and the source projected
    /// through K before solving and checking the circuit residual.
    /// Direct nonlinear inputs also check the unprojected AC power of
    /// PULSE and repeating PWL voltage drives for missing harmonics.
    /// Newton uses each harmonic's own equation scale. Verify through Nyquist
    /// on a denser grid using the DC scale for DC and each row's largest
    /// retained AC scale for AC. The truncation tolerance is RELTOL / 10,
    /// clamped to 1e-6 through 1e-4 (default 1e-5). AC also allows a bounded
    /// tenth of ABSTOL for current or VNTOL for voltage. Warn if a retained
    /// harmonic exceeds the relative tolerance on its own scale.
    /// Reject demonstrated Floquet growth. An inconclusive stability check
    /// blocks publication with a StabilityUndecidable diagnostic.
    pub fn harmonic_balance(&self, f0: f64, k: usize) -> Result<HarmonicBalance> {
        self.harmonic_balance_counted(f0, k).map(|v| v.0)
    }

    /// Multiply the default collocation size by a positive factor and round
    /// up to a power of two, at most 128 points. A factor of 1 is the default.
    pub fn harmonic_balance_with_oversampling(
        &self,
        f0: f64,
        k: usize,
        factor: usize,
    ) -> Result<HarmonicBalance> {
        self.solve_hb(f0, k, factor, self.hb_transient_control)
            .map(|v| v.0)
    }

    /// Also report the number of linear corrections, including rejected attempts.
    pub fn harmonic_balance_counted(&self, f0: f64, k: usize) -> Result<(HarmonicBalance, usize)> {
        self.solve_hb(f0, k, 1, self.hb_transient_control)
    }

    fn solve_hb(
        &self,
        f0: f64,
        k: usize,
        oversampling: usize,
        unsupported: Option<&str>,
    ) -> Result<(HarmonicBalance, usize)> {
        let (orbit, steps, _) = self.solve_driven_hb(f0, k, oversampling, unsupported, None)?;
        Ok((orbit, steps))
    }

    fn solve_driven_hb(
        &self,
        f0: f64,
        k: usize,
        oversampling: usize,
        unsupported: Option<&str>,
        method: Option<HbKrylov>,
    ) -> Result<(HarmonicBalance, usize, Vec<KrylovWork>)> {
        let mut local = self.clone();
        let open = local.separate_open_resistors()?;
        let (driven, seed) = local.driven_hb_with_oversampling(f0, k, oversampling, unsupported)?;
        let (harmonics, steps, history) = driven.stationary(seed, method)?;
        let mut orbit = driven.checked_orbit(&local, f0, harmonics)?;
        for band in &mut orbit.harmonics {
            open.restore(band);
        }
        Ok((orbit, steps, history))
    }

    /// Injection-locked divider with a SIN pump at division * f0. Supply
    /// the normalized positive-frequency MNA coefficient at f0 to select
    /// the phase branch. Returns the orbit and linear correction count.
    pub fn harmonic_balance_divider(
        &self,
        f0: f64,
        k: usize,
        division: usize,
        fundamental: &[Z],
    ) -> Result<(HarmonicBalance, usize)> {
        driven_grid(self.needs_fine_hb_grid(), f0, k, 1)?;
        if !(2..=k).contains(&division)
            || fundamental.len() != self.core.init.len()
            || fundamental.iter().any(|z| !z.is_finite())
        {
            return Err(error("invalid divider order or seed"));
        }
        let (probe, peak) = fundamental
            .iter()
            .enumerate()
            .filter(|(i, _)| !self.core.current_rows[*i])
            .map(|(i, z)| (i, z.abs()))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .filter(|(_, a)| *a > 0. && a.is_finite())
            .ok_or_else(|| error("missing divider voltage seed"))?;
        let (mut driven, mut seed) =
            self.driven_hb(f0 * division as f64, k, self.hb_transient_control)?;
        driven.system.omega = TAU * f0;
        driven.system.drive_bin = division;
        driven.system.waves = (0..=k)
            .map(|h| self.hb_wave_terms(h as f64 * f0))
            .collect::<Result<_>>()?;
        seed[1].copy_from_slice(fundamental);
        let (harmonics, count) = driven.stationary_counted(seed)?;
        let swing = harmonics[1][probe].abs();
        if swing <= VERIFY_RTOL * peak.max(harmonics[division][probe].abs()) {
            return Err(error("divider collapsed to the pump period"));
        }
        let orbit = driven.checked_orbit(self, f0, harmonics)?;
        Ok((orbit, count))
    }

    fn driven_hb(
        &self,
        f0: f64,
        k: usize,
        unsupported: Option<&str>,
    ) -> Result<(DrivenSystem, Spectrum)> {
        // Envelope, load pull and divider use a single carrier bin.
        if self
            .core
            .sources
            .iter()
            .any(|(_, _, s)| matches!(s, Source::Pulse(_)))
        {
            return Err(error(
                "this harmonic balance analysis requires a single-tone SIN drive",
            ));
        }
        self.driven_hb_with_oversampling(f0, k, 1, unsupported)
    }

    fn driven_hb_with_oversampling(
        &self,
        f0: f64,
        k: usize,
        oversampling: usize,
        unsupported: Option<&str>,
    ) -> Result<(DrivenSystem, Spectrum)> {
        if let Some(control) = unsupported {
            return Err(error(format!(
                "harmonic balance does not support {control}"
            )));
        }
        let n = driven_grid(self.needs_fine_hb_grid(), f0, k, oversampling)?;
        let (bias, [drive]) = self.hb_drives([f0], [k])?;
        let (circuit, dc, dc_drive) = self.hb_bias(bias)?;
        circuit.hb_check_osdi_time(f0, |i| dc[i])?;
        let waves = (0..=k)
            .map(|h| self.hb_wave_terms(h as f64 * f0))
            .collect::<Result<_>>()?;
        let jacobian = circuit.transient_jacobians(0., &dc)?;
        let devices = HbDevices::new(&circuit);
        self.check_nonlinear_drive(&devices.nonlinear_inputs, f0, k)?;
        let system = System {
            drive_bin: 1,
            load: None,
            workers: circuit.into_phase_workers(n)?,
            n,
            omega: TAU * f0,
            dc_drive,
            drive,
            waves,
        };
        let mut x = vec![vec![Z::default(); dc.len()]; k + 1];
        for (v, dc) in x[0].iter_mut().zip(dc) {
            v.re = dc;
        }
        Ok((
            DrivenSystem {
                system,
                jacobian,
                devices,
            },
            x,
        ))
    }
}

impl DrivenSystem {
    fn checked_orbit(
        &self,
        c: &Circuit,
        frequency_hz: f64,
        harmonics: Spectrum,
    ) -> Result<HarmonicBalance> {
        let orbit = HarmonicBalance {
            frequency_hz,
            harmonics,
            fft_size: self.system.n,
        };
        stability::driven(c, &orbit, &self.system.workers[0])?;
        Ok(orbit)
    }

    fn stationary_counted(&self, x: Spectrum) -> Result<(Spectrum, usize)> {
        self.stationary(x, None).map(|(x, n, _)| (x, n))
    }

    fn stationary(
        &self,
        mut x: Spectrum,
        method: Option<HbKrylov>,
    ) -> Result<(Spectrum, usize, Vec<KrylovWork>)> {
        let nonlinear = self.system.workers[0].traits().nonlinear();
        let mut blocks = Blocks::new(&self.jacobian.0, 2)?;
        blocks.krylov = method.map(|m| (m, self.system.omega));
        let bin = self.system.drive_bin;
        if nonlinear || bin > 1 {
            let k = x.len() - 1;
            let staged = (|| {
                // Below the pump bin the phase is undetermined. Carry the
                // supplied fundamental to the first forced projection.
                let mut stages = orders(k).filter(|&h| h >= bin);
                let first = stages.next().unwrap();
                blocks.extend(first)?;
                let mut scratch = HbGmresScratch::default();
                let mut y = continue_from(x[..=first].to_vec(), "source amplitude", |seed, a| {
                    self.newton_into(seed, a, &mut blocks, &mut scratch)
                })?;
                for h in stages {
                    blocks.extend(h)?;
                    y.resize(h + 1, vec![Z::default(); x[0].len()]);
                    y = self.newton_into(y, 1., &mut blocks, &mut scratch)?;
                }
                drop(scratch);
                self.verify(&y)?;
                Ok(y)
            })();
            match staged {
                Ok(y) => return Ok((y, blocks.linear_solves, blocks.history)),
                Err(e) if k == 1 || is_fatal_osdi_error(&e) => return Err(e),
                // A low-order projection can miss a branch. Restart full-order
                // drive stepping from DC, never from a rejected iterate.
                Err(_) => {
                    blocks.extend(k)?;
                    x = match self.continue_drive(x.clone(), &mut blocks, |a| a) {
                        Err(e)
                            if bin == 1
                                && self.system.workers[0].has_inductors()
                                && !is_fatal_osdi_error(&e) =>
                        {
                            self.restart_locked(x, &mut blocks, e)?
                        }
                        result => result?,
                    };
                }
            }
        } else {
            // In a linear circuit each harmonic is independent. Solve the
            // forced block directly, even when the AC swing is below a DC ulp.
            self.linear_drives(&mut blocks, &mut x)?;
        }
        let solves = blocks.linear_solves;
        let history = std::mem::take(&mut blocks.history);
        drop(blocks);
        self.verify(&x)?;
        Ok((x, solves, history))
    }

    // The small-signal branch of an injection-locked tank can end at a
    // fold. Across saturation the effective conductance changes sign.
    // Try the opposite phase of the DC-linearized response at full drive,
    // then twice that amplitude. Keep the DC bias and the original diagnostic
    // if neither seed converges. Normal orbit and stability checks still run.
    fn restart_locked(
        &self,
        mut seed: Spectrum,
        blocks: &mut Blocks,
        failure: crate::api::AmsError,
    ) -> Result<Spectrum> {
        if self.linear_response(blocks, &mut seed).is_err() {
            return Err(failure);
        }
        for factor in [-1., -2.] {
            let mut trial = seed.clone();
            for z in trial[1..].iter_mut().flatten() {
                *z = *z * factor;
            }
            match self.newton(trial, 1., blocks) {
                Err(e) if !is_fatal_osdi_error(&e) => continue,
                result => return result,
            }
        }
        Err(failure)
    }

    fn linear_response(&self, blocks: &mut Blocks, x: &mut [Vec<Z>]) -> Result<()> {
        // An unforced block can still have a nullspace (e.g. an ideal
        // LC tank at a higher harmonic). Check uniqueness through K.
        let constant = self.jacobian.1.nnz() == 0 && self.system.waves.iter().all(Vec::is_empty);
        blocks.extend(if constant {
            self.system.drive.len()
        } else {
            x.len() - 1
        })?;
        self.factor(blocks, std::slice::from_ref(&self.jacobian))?;
        let mut work = vec![Z::default(); x[0].len()];
        for (bin, drive) in self.system.drives(x.len()) {
            x[bin].copy_from_slice(drive);
            blocks.linear_solves += 1;
            blocks.factors[bin].lu.solve(&mut x[bin], &mut work);
        }
        Ok(())
    }

    fn linear_drives(&self, blocks: &mut Blocks, x: &mut [Vec<Z>]) -> Result<()> {
        self.linear_response(blocks, x)?;
        let mut work = vec![Z::default(); x[0].len()];
        let mut forcing = Forcing::default();
        for (bin, _) in self.system.drives(x.len()) {
            if !self.balance_bin(bin, &x[bin], 1., &mut work, 1e-11, &mut forcing)? {
                return Err(error(format!(
                    "linear HB harmonic {bin} exceeds residual tolerance"
                )));
            }
        }
        Ok(())
    }

    // A second motional arm can have nearly equal, large plate voltages.
    // Rounding their conductance products separately injects a fictitious
    // current that the high-Q block amplifies in the line search.
    fn linear_balance(&self, row: usize, omega: f64, x: &[Z], rhs: (Z, f64)) -> (Z, f64) {
        if !self.system.load.is_some_and(|load| load.clamp)
            || !self.system.workers[0].has_inductors()
        {
            return linear_harmonic_balance(&self.jacobian, row, omega, x, rhs);
        }
        let mut sum = crate::complex::ComplexSum::from(Z::default() - rhs.0);
        let mut scale = rhs.1;
        for &(j, gain) in self.jacobian.0.row(row) {
            sum.add_product(x[j], Z::new(gain, 0.));
            scale += (x[j] * gain).abs();
        }
        for &(j, cap) in self.jacobian.1.row(row) {
            let gain = Z::new(0., omega * cap);
            sum.add_product(x[j], gain);
            scale += (x[j] * gain).abs();
        }
        (sum.value(), scale)
    }

    fn forced_balance(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        residual: &mut [Vec<Z>],
        rtol: f64,
        forcing: &mut Forcing,
    ) -> Result<bool> {
        let mut balanced = true;
        let mut drives = self.system.drives(x.len()).peekable();
        for (bin, tone) in x.iter().enumerate().skip(1) {
            if drives.next_if(|&(h, _)| h == bin).is_some() {
                balanced &=
                    self.balance_bin(bin, tone, amplitude, &mut residual[bin], rtol, forcing)?;
                continue;
            }
            // Transforming a large bias plus a tiny tone can leave spurious
            // voltage residuals in unforced bins. They dominate the line
            // search after preconditioning, masking real KCL corrections.
            // Evaluate linear rows directly here too, retaining the usual
            // sampling floor for the unforced convergence test.
            let block = &mut residual[bin];
            for (row, &linear) in self.devices.linear_rows.iter().enumerate() {
                if linear {
                    block[row] = self
                        .linear_balance(
                            row,
                            self.system.omega * bin as f64,
                            tone,
                            (Z::default(), 0.),
                        )
                        .0;
                }
            }
            for &(row, col, gain) in &self.system.waves[bin] {
                if self.devices.linear_rows.get(row) == Some(&true) {
                    block[row] += gain * tone[col];
                }
            }
        }
        Ok(balanced)
    }

    // Replace sampled linear equations at each driven harmonic with
    // (G+jhωC)X plus wave stamps, independent of the DC bias.
    fn balance_bin(
        &self,
        bin: usize,
        tone: &[Z],
        amplitude: f64,
        residual: &mut [Z],
        rtol: f64,
        forcing: &mut Forcing,
    ) -> Result<bool> {
        let system = &self.system;
        let drive = &system.drive[bin - system.drive_bin];
        harmonic_rhs(drive, &system.waves[bin], tone, amplitude, &mut forcing.rhs);
        forcing.scales.clear();
        forcing.scales.resize(tone.len(), 0.);
        system.add_branch_magnitudes(bin, tone, &mut forcing.scales);
        let mut balanced = true;
        for (row, ((r, &rhs), &extra)) in residual
            .iter_mut()
            .zip(&forcing.rhs)
            .zip(&forcing.scales)
            .enumerate()
        {
            let (scale, tolerance) = match self.devices.linear_rows.get(row) {
                Some(true) => {
                    let (value, scale) =
                        self.linear_balance(row, system.omega * bin as f64, tone, rhs);
                    *r = value;
                    // A DC voltage clamp can only lose a rounding step of
                    // its own bias. Never apply this to a prescribed AC bin.
                    let floor = if rhs.1 == 0. && system.workers[0].source_branch(row) {
                        f64::EPSILON * system.dc_drive[row].abs()
                    } else {
                        0.
                    };
                    (scale + extra + floor / rtol, rtol)
                }
                None => {
                    // The load branch has only wave terms.
                    *r = Z::default() - rhs.0;
                    (rhs.1 + extra, rtol)
                }
                Some(false) if drive[row] != Z::default() => {
                    // scaled_peak checks Newton's tighter tolerance plus sampling
                    // roundoff. Cap that allowance at the verified harmonic defect.
                    (rhs.1 + (*r + rhs.0).abs(), VERIFY_RTOL)
                }
                Some(false) => continue,
            };
            if !r.is_finite() || !scale.is_finite() {
                return Err(error("non-finite HB forced harmonic"));
            }
            balanced &= r.abs() <= tolerance * scale;
        }
        Ok(balanced)
    }
}

impl Config {
    pub(crate) fn hb_unsupported_control(&self) -> Option<&'static str> {
        if self.white_noise_seed.is_some() {
            Some("transient noise")
        } else {
            self.tral.map(|_| "TRAL")
        }
    }
}

impl Simulator {
    /// Apply HB to the simulator's circuit with its current analysis controls.
    pub fn harmonic_balance(&self, f0: f64, k: usize) -> Result<HarmonicBalance> {
        self.harmonic_balance_counted(f0, k).map(|v| v.0)
    }

    /// Apply [`Circuit::harmonic_balance_with_oversampling`] with the current controls.
    pub fn harmonic_balance_with_oversampling(
        &self,
        f0: f64,
        k: usize,
        factor: usize,
    ) -> Result<HarmonicBalance> {
        self.solve_hb(f0, k, factor).map(|v| v.0)
    }

    pub(crate) fn harmonic_balance_counted(
        &self,
        f0: f64,
        k: usize,
    ) -> Result<(HarmonicBalance, usize)> {
        self.solve_hb(f0, k, 1)
    }

    fn solve_hb(&self, f0: f64, k: usize, factor: usize) -> Result<(HarmonicBalance, usize)> {
        if !self.guards.is_empty() {
            return Err(error("harmonic balance does not support guards"));
        }
        self.circuit
            .solve_hb(f0, k, factor, self.config.hb_unsupported_control())
    }
}

#[derive(Clone, Copy, PartialEq)]
enum SampleMode {
    Newton,
    LineSearch,
    Verify,
}

// Contiguous phase ranges let the caller concatenate results in grid order.
// Consequently FFTs and Jacobian averages keep the serial summation order.
fn sample_grid<B: Clone + Send>(
    workers: &[Circuit],
    states: &[Vec<f64>],
    empty_batch: B,
    visit: impl Fn(&Circuit, &[f64], &mut B) -> Result<()> + Sync,
) -> Result<Vec<B>> {
    let mut batches = vec![empty_batch; workers.len()];
    parallel(&mut batches, workers.len(), 1, |i, batch| {
        let first = i * states.len() / workers.len();
        let end = (i + 1) * states.len() / workers.len();
        for state in &states[first..end] {
            if state.iter().any(|x| !x.is_finite()) {
                return Err(error("non-finite HB phase state"));
            }
            visit(&workers[i], state, batch)?;
        }
        Ok(())
    })?;
    Ok(batches)
}

#[derive(Default)]
struct PhaseSamples {
    jacobians: Vec<Jacobian>,
    scale: Vec<Vec<f64>>,
    roundoff: Vec<(f64, f64)>,
    // Smallest voltage behind a nonlinear charge, see hb_charge_references.
    reference: Vec<f64>,
}

impl PhaseSamples {
    // At a grounded MOS body, both |Gij Vj| and the local AC scale can
    // vanish while the private contact still has a finite conductance.
    // Bound the resulting backward error by roundoff at VNTOL, capped
    // at its default. Only voltage columns contribute to this KCL bound.
    fn private_voltage_roundoff(
        &mut self,
        rows: impl Iterator<Item = usize>,
        voltage: impl Fn(usize) -> bool,
        vntol: f64,
        g: &Matrix,
        c: &Matrix,
    ) {
        let dv =
            16. * f64::EPSILON * vntol.min(crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES[2]);
        for i in rows.filter(|&i| voltage(i)) {
            let bound = |m: &Matrix| {
                m.row(i)
                    .iter()
                    .filter(|&&(j, _)| voltage(j))
                    .map(|&(_, x)| dv * x.abs())
                    .sum::<f64>()
            };
            let (f, q) = &mut self.roundoff[i];
            *f = f.max(bound(g));
            *q = q.max(bound(c));
        }
    }

    fn push(
        &mut self,
        circuit: &Circuit,
        s: &[f64],
        mode: SampleMode,
        omega: f64,
        ac_magnitudes: &[f64],
        outputs: (&mut Vec<f64>, &mut Vec<f64>, &mut Jacobian),
    ) -> Result<()> {
        if s.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite harmonic balance phase state"));
        }
        let (flow, charge, slot) = outputs;
        if mode == SampleMode::LineSearch
            || circuit.core.traits.osdi
            || !circuit.core.mos1_group.is_empty()
            || circuit.evolution.is_some()
        {
            circuit.hb_sample_phase(s, flow, charge, &mut self.scale[0])?;
            if mode != SampleMode::LineSearch {
                let (g, c) = circuit.transient_jacobians(0., s)?;
                self.update_scales(s, omega, ac_magnitudes, &circuit.core.q.lin, &g, &c)?;
                for layout in circuit.core.layouts.iter() {
                    self.private_voltage_roundoff(
                        layout.internal_rows(),
                        |i| {
                            !circuit.core.thermal[i]
                                && !circuit.source_branch(i)
                                && !layout.has_flow_row(i)
                        },
                        circuit.newton_tolerances()[2],
                        &g,
                        &c,
                    );
                }
                if mode == SampleMode::Newton {
                    *slot = (g, c);
                }
            }
            return Ok(());
        }

        // Raw transient stamps already include the unlimited terminal F and Q.
        // Consume them under the same lock, preserving the physical scatter order.
        // Native and MOS flow-only kernels keep their own evaluation paths.
        let mut workspace = circuit.workspace.lock().unwrap();
        let w = &mut *workspace;
        w.mode = super::EvalMode::SAMPLE;
        w.stamp(circuit, 0., s, super::Equation::Dc(DcTerms::CLEAN));
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        let scratch = &mut w.newton_scratch.flow;
        circuit.core.q.linear_into(s, w.workers, charge)?;
        std::mem::swap(flow, &mut scratch.r);
        circuit.physical_flow_into(
            0.,
            s,
            DcTerms::CLEAN,
            true,
            None,
            Some(super::FlowRequest::Prepared(&w.prepared, charge, 1)),
            scratch,
        );
        std::mem::swap(flow, &mut scratch.r);
        super::finite_sample(charge)?;
        for (peak, &value) in self.scale[0].iter_mut().zip(&scratch.scale) {
            *peak = peak.max(value);
        }

        // Only Newton retains the matrices. Verification borrows G and can
        // use the linear charge matrix directly for an affine storage law.
        let cap = &mut slot.1;
        if circuit.core.traits.nl_charge || mode == SampleMode::Newton {
            // Each stamp starts from the actual linear rows. Preserve stored zeros
            // and let zero derivatives disappear, exactly as in total_capacitance.
            cap.reset_rows(s.len());
            for i in 0..s.len() {
                let row = circuit.core.q.lin.row(i);
                for &(j, v) in row {
                    if v == 0. {
                        cap.replace_row(i, row.to_vec());
                        break;
                    }
                    cap.add(i, j, v);
                }
            }
            for (dev, d) in circuit.core.devices.iter().zip(&w.prepared) {
                if dev.0.has_nonlinear_charge() {
                    let nodes = dev.0.nodes();
                    for (&p, row) in nodes.iter().zip(d.out.jq.chunks_exact(nodes.len())) {
                        let p = circuit.residual_row(p);
                        for (&q, &v) in nodes.iter().zip(row) {
                            super::stamp(cap, p, q, v);
                        }
                    }
                }
            }
            self.update_scales(s, omega, ac_magnitudes, &circuit.core.q.lin, &w.matrix, cap)?;
        } else {
            self.update_scales(
                s,
                omega,
                ac_magnitudes,
                &circuit.core.q.lin,
                &w.matrix,
                &circuit.core.q.lin,
            )?;
        }
        if mode == SampleMode::Newton {
            slot.0.refresh_stamp(&w.matrix);
        }
        Ok(())
    }

    fn update_scales(
        &mut self,
        s: &[f64],
        omega: f64,
        ac_magnitudes: &[f64],
        linear: &Matrix,
        g: &Matrix,
        c: &Matrix,
    ) -> Result<()> {
        let k = self.scale.len() - 2;
        let mut flow_ac = [0.; REFINED_HARMONICS];
        let mut charge_ac = [0.; REFINED_HARMONICS];
        let (flow_ac, charge_ac) = (&mut flow_ac[..k], &mut charge_ac[..k]);
        // The tail scale is unused until balance_samples. Accumulate contiguous
        // AC peaks there and transpose just once after the phase reduction.
        let peaks = &mut self.scale[k + 1];
        for (i, ((f_floor, q_floor), row)) in self.roundoff[..g.dim()]
            .iter_mut()
            .zip(peaks.chunks_exact_mut(k))
            .enumerate()
        {
            let magnitude =
                |row: &[(usize, f64)]| row.iter().map(|&(j, v)| (v * s[j]).abs()).sum::<f64>();
            let (g, c) = (g.row(i), c.row(i));
            let (f, q) = (magnitude(g), magnitude(c));
            // max ignores NaN, which could otherwise hide an invalid tangent
            // on a converged iterate that never needs a linear correction.
            if !f.is_finite() || !q.is_finite() {
                return Err(error("non-finite harmonic balance Jacobian scale"));
            }
            *f_floor = f_floor.max(16. * f64::EPSILON * f);
            *q_floor = q_floor.max(16. * f64::EPSILON * q);
            // Near cutoff a terminal charge can be the difference of much
            // larger channel charges. When the strongly coupled pins are at
            // zero, sum |Cij Vj| misses the rounding in that subtraction.
            // Allow one epsilon of the nonlinear row norm times the largest
            // voltage on that row. Exclude all linear loads and DC currents.
            // A compact model also rounds against its internal potential,
            // even if every pin on the row is grounded.
            let reference = self.reference.get(i).copied().unwrap_or_default();
            if (c.len() > 1 || reference > 0.) && c != linear.row(i) {
                let mut norm = 0.;
                let mut voltage = reference;
                for &(j, cap) in c {
                    let nonlinear = cap - linear.get(i, j);
                    if nonlinear != 0. {
                        norm += nonlinear.abs();
                        voltage = voltage.max(s[j].abs());
                    }
                }
                *q_floor = q_floor.max(f64::EPSILON * norm * voltage);
            }
            scratch::row_ac(g, ac_magnitudes, flow_ac);
            scratch::row_ac(c, ac_magnitudes, charge_ac);
            for (index, ((peak, &f), &q)) in
                row.iter_mut().zip(&*flow_ac).zip(&*charge_ac).enumerate()
            {
                *peak = peak.max(f + omega * (index + 1) as f64 * q);
            }
        }
        Ok(())
    }

    fn finish_scales(&mut self) {
        let (peaks, retained) = self.scale.split_last_mut().unwrap();
        let k = retained.len() - 1;
        for (i, row) in peaks.chunks_exact(k).enumerate() {
            for (scale, &peak) in retained[1..].iter_mut().zip(row) {
                scale[i] = scale[i].max(peak);
            }
        }
        peaks.truncate(retained[0].len());
        peaks.fill(0.);
    }

    fn append(&mut self, batch: &Self) {
        for h in [0, self.scale.len() - 1] {
            for (peak, &value) in self.scale[h].iter_mut().zip(&batch.scale[h]) {
                *peak = peak.max(value);
            }
        }
        for ((f, q), &(f_peak, q_peak)) in self.roundoff.iter_mut().zip(&batch.roundoff) {
            *f = f.max(f_peak);
            *q = q.max(q_peak);
        }
    }
}

struct Evaluation {
    residual: Spectrum,
    // Equation scales indexed by harmonic, with one extra block for the tail.
    scale: Vec<Vec<f64>>,
    jacobians: Vec<Jacobian>,
    roundoff: Vec<(f64, f64)>,
}

impl System {
    // The mean of dQ/dt is zero. A branch ending at a capacitor
    // can therefore have exactly zero DC current and still carry AC.
    fn dc_open_currents(&self, devices: &HbDevices) -> Vec<usize> {
        let circuit = &self.workers[0];
        devices.single_currents(circuit, &circuit.core.g, |row| {
            self.dc_drive[row] != 0.
                || self.waves[0].iter().any(|&(i, ..)| i == row)
                || self
                    .load
                    .is_some_and(|load| load.kcl.contains(&super::Node(row)))
        })
    }

    // Staged Newton projections include only the currently retained bins.
    fn drives(&self, len: usize) -> impl Iterator<Item = (usize, &[Z])> {
        (self.drive_bin..len)
            .zip(self.drive.iter().map(Vec::as_slice))
            .filter(|&(h, block)| h == self.drive_bin || block.iter().any(|&z| z != Z::default()))
    }

    fn add_spectral_terms(&self, residual: &mut [Vec<Z>], x: &[Vec<Z>]) {
        if self.load.is_some() {
            // The load equation lives entirely in Fourier space.
            for block in residual.iter_mut() {
                block.push(Z::default());
            }
        }
        add_waves(&self.waves, residual, x);
    }

    fn add_branch_magnitudes(&self, h: usize, block: &[Z], scale: &mut [f64]) {
        if let Some(load) = self.load {
            load.add_scale(h, block, scale);
        }
        self.workers[0].add_linear_branch_magnitudes(block, scale);
    }

    fn evaluate(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        mode: SampleMode,
        column: Option<&mut Spectrum>,
        grid: &mut PhaseGrid,
    ) -> Result<Evaluation> {
        let samples = self.phase_samples(x, amplitude, mode, self.n, grid)?;
        self.balance_samples(x, amplitude, x.len() - 1, column, samples, grid)
    }

    fn evaluate_grid(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        mode: SampleMode,
        n: usize,
        highest: usize,
        eta_column: Option<&mut Spectrum>,
    ) -> Result<Evaluation> {
        let mut grid = PhaseGrid::default();
        let samples = self.phase_samples(x, amplitude, mode, n, &mut grid)?;
        self.balance_samples(x, amplitude, highest, eta_column, samples, &mut grid)
    }

    fn phase_samples(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        mode: SampleMode,
        n: usize,
        grid: &mut PhaseGrid,
    ) -> Result<PhaseSamples> {
        if !(2..=REFINED_HARMONICS + 1).contains(&x.len()) {
            return Err(HbInputDiagnostic::InvalidHarmonics.error("invalid HB sample order"));
        }
        grid.synthesize(x, n, self.workers[0].core.init.len());
        let dim = self.dc_drive.len();
        let mut samples = std::mem::take(&mut grid.spare);
        let scale = &mut samples.scale;
        resize_rows(scale, x.len() + 1, dim);
        for row in &mut *scale {
            row.fill(0.);
        }
        for (s, &dc) in scale[0].iter_mut().zip(&self.dc_drive) {
            *s = dc.abs();
        }
        for (h, drive) in self.drives(x.len()) {
            for (s, &tone) in scale[h].iter_mut().zip(drive) {
                *s = (tone * amplitude).abs();
            }
        }
        let roundoff = &mut samples.roundoff;
        roundoff.clear();
        roundoff.resize(dim, (0., 0.));
        if mode != SampleMode::LineSearch {
            for (i, (block, harmonic_scale)) in x[1..].iter().zip(&mut scale[1..]).enumerate() {
                self.add_branch_magnitudes(i + 1, block, harmonic_scale);
                for (floor, &s) in roundoff.iter_mut().zip(harmonic_scale.iter()) {
                    floor.0 += 16. * f64::EPSILON * s;
                }
            }
        }
        let mut ac_magnitudes = std::mem::take(&mut grid.ac_magnitudes);
        ac_magnitudes.clear();
        if mode != SampleMode::LineSearch {
            scale[x.len()].resize(dim * (x.len() - 1), 0.);
            ac_magnitudes.reserve(dim * (x.len() - 1));
            ac_magnitudes
                .extend((0..dim).flat_map(|i| x[1..].iter().map(move |block| block[i].abs())));
        }
        let count = self.workers.len();
        // Worker zero accumulates directly into the returned sample. Retain
        // the other workers' storage, resetting it even after a failed visit.
        grid.batches.resize_with(count - 1, PhaseSamples::default);
        for batch in &mut grid.batches {
            // Only the DC and packed AC peaks change inside a worker.
            batch.scale.resize_with(x.len() + 1, Vec::new);
            batch.scale[0].clone_from(&samples.scale[0]);
            let peaks = &mut batch.scale[x.len()];
            peaks.clear();
            batch.roundoff.clear();
            if mode != SampleMode::LineSearch {
                peaks.resize(ac_magnitudes.len(), 0.);
                batch.roundoff.resize(dim, (0., 0.));
            }
        }
        // Keep the stamped matrices in phase order in the solve-local vector.
        // Each worker writes its disjoint range, even for an uneven partition.
        let mut jacobians = std::mem::take(&mut samples.jacobians);
        let empty = || (Matrix::new(0), Matrix::new(0));
        jacobians.resize_with(if mode == SampleMode::Newton { n } else { 0 }, empty);
        let mut slots = jacobians.as_mut_slice();
        grid.flow.resize_with(n, Vec::new);
        grid.charge.resize_with(n, Vec::new);
        let (mut f, mut q) = (grid.flow.as_mut_slice(), grid.charge.as_mut_slice());
        let reference = self.workers[0].hb_charge_references();
        let batches = std::iter::once(&mut samples).chain(&mut grid.batches);
        let jobs = batches.enumerate().map(|(i, batch)| {
            batch.reference.clone_from(&reference);
            let first = i * n / count;
            let end = (i + 1) * n / count;
            let len = end - first;
            let keep = if mode == SampleMode::Newton { len } else { 0 };
            let stamps = slots.split_off_mut(..keep).unwrap();
            let flow = f.split_off_mut(..len).unwrap();
            let charge = q.split_off_mut(..len).unwrap();
            (
                &self.workers[i],
                batch,
                &grid.states[first..end],
                stamps,
                flow,
                charge,
            )
        });
        let result = crate::linear::parallel_jobs(
            jobs,
            count,
            |(worker, batch, states, stamps, flow, charge)| {
                let mut scratch = empty();
                for (i, ((s, f), q)) in states.iter().zip(flow).zip(charge).enumerate() {
                    let slot = if mode == SampleMode::Newton {
                        &mut stamps[i]
                    } else {
                        &mut scratch
                    };
                    batch.push(worker, s, mode, self.omega, &ac_magnitudes, (f, q, slot))?;
                }
                Ok(())
            },
        );
        samples.jacobians = jacobians;
        grid.ac_magnitudes = ac_magnitudes;
        result?;
        for batch in &grid.batches {
            samples.append(batch);
        }
        if mode != SampleMode::LineSearch {
            samples.finish_scales();
        }
        Ok(samples)
    }

    fn balance_samples(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        highest: usize,
        eta_column: Option<&mut Spectrum>,
        samples: PhaseSamples,
        grid: &mut PhaseGrid,
    ) -> Result<Evaluation> {
        let PhaseSamples {
            jacobians,
            mut scale,
            roundoff,
            ..
        } = samples;
        for (h, (terms, state)) in self.waves.iter().zip(x).enumerate() {
            for &(i, j, gain) in terms {
                scale[h][i] = scale[h][i].max((gain * state[j]).abs());
            }
        }
        let (tail, retained) = scale.split_last_mut().unwrap();
        for harmonic in &retained[1..] {
            for (peak, &value) in tail.iter_mut().zip(harmonic) {
                *peak = peak.max(value);
            }
        }
        let mut residual = std::mem::take(&mut grid.residual);
        grid.bins.balance_into(
            &grid.flow,
            &grid.charge,
            highest,
            self.omega,
            eta_column,
            &mut residual,
        );
        self.add_spectral_terms(&mut residual, x);
        for (r, &dc) in residual[0].iter_mut().zip(&self.dc_drive) {
            r.re -= dc;
        }
        for (h, drive) in self.drives(x.len()) {
            for (r, &tone) in residual[h].iter_mut().zip(drive) {
                *r -= tone * amplitude;
            }
        }
        if residual.iter().flatten().any(|z| !z.is_finite())
            || scale.iter().flatten().any(|v| !v.is_finite())
            || roundoff
                .iter()
                .any(|(f, q)| !(f + self.omega * highest as f64 * q).is_finite())
        {
            return Err(error("non-finite harmonic balance residual"));
        }
        Ok(Evaluation {
            residual,
            scale,
            jacobians,
            roundoff,
        })
    }
}

impl DrivenSystem {
    // Reconstruct the retained series on a finer grid, including the points
    // between the original mesh and its half-step shift. Inspect all bins so
    // short conduction pulses cannot fold solely into the retained band.
    fn verify(&self, x: &[Vec<Z>]) -> Result<()> {
        let n = verification_size(self.system.n, self.system.workers[0].needs_fine_hb_grid());
        let mut check = Verification::default();
        self.verify_grid(x, n, &mut check)?;
        // Both radix-two grids fold multiples of n into DC, where even
        // a large charge harmonic has zero sampled derivative. An odd
        // coprime grid moves those aliases to independent frequencies.
        if self.system.workers[0].traits().nonlinear() {
            self.verify_grid(x, 2 * self.system.n + 1, &mut check)?;
        }
        check.warn("HB");
        Ok(())
    }

    // A cut-off device can leave roundoff throughout its passive load.
    // Follow KCL and KVL dependencies up to ideal DC rails, whose other
    // loads can draw AC current without changing the rail voltage.
    fn quiet_terminal(&self, x: &[Vec<Z>], j: usize) -> bool {
        let system = &self.system;
        let c = &system.workers[0];
        if c.source_branch(j) {
            return false;
        }
        let limit = f64::EPSILON * x[0][j].re.abs();
        let rails = self.dc_rails();
        // A time-invariant mixer can transfer AC even with zero gain at
        // the bias point. Follow structural flow and charge dependencies
        // from each stamped row back to its controls.
        let mut flow = super::ContactStencils::new(&c.core, &c.switches, &c.drivers)
            .flow_pattern(&c.core, None);
        c.core.stamp_device_flow_pattern(&mut flow);
        let mut seen = vec![false; c.core.g.dim()];
        let mut pending = vec![j];
        seen[j] = true;
        while let Some(i) = pending.pop() {
            let node = super::Node(i);
            if c.residual_row(node) != node
                || system.drive.iter().any(|b| b[i] != Z::default())
                || system.load.is_some_and(|load| load.kcl.contains(&node))
                || system
                    .waves
                    .iter()
                    .flatten()
                    .any(|&(row, col, _)| row == i || col == i)
            {
                return false;
            }
            // Compare voltages against the original terminal's resolution,
            // including at intermediate nodes with little or no DC bias.
            if !c.source_branch(i) && 2. * x[1..].iter().map(|b| b[i].abs()).sum::<f64>() >= limit {
                return false;
            }
            if rails.contains(&i) {
                continue;
            }
            for &(col, _) in flow.row(i).iter().chain(c.core.q.pat.row(i)) {
                if !seen[col] {
                    seen[col] = true;
                    pending.push(col);
                }
            }
        }
        // A fixed rail voltage says nothing about the AC current that
        // another element can sense in its supply branch.
        if c.core
            .kvl
            .iter()
            .any(|law| seen[law.row.0] && c.branch_used_by_other_element(law))
        {
            return false;
        }
        !c.core.devices.iter().any(|d| {
            !d.0.is_time_invariant()
                && d.0
                    .nodes()
                    .iter()
                    .any(|&node| node != GROUND && seen[node.0])
        })
    }

    fn negligible_input(&self, x: &[Vec<Z>], j: usize) -> bool {
        let system = &self.system;
        let circuit = &system.workers[0];
        let states = synthesize(
            &x.iter()
                .map(|band| band[..circuit.core.init.len()].to_vec())
                .collect::<Vec<_>>(),
            system.n,
        );
        let bands = x[1..]
            .iter()
            .enumerate()
            .map(|(h, band)| (system.omega * (h + 1) as f64, band.as_slice()));
        circuit
            .hb_input_negligible(j, &states, bands, |row| {
                system.drive.iter().any(|band| band[row] != Z::default())
            })
            .unwrap_or(false)
    }

    fn verify_grid(&self, x: &[Vec<Z>], n: usize, check: &mut Verification) -> Result<()> {
        let mut grid = PhaseGrid::default();
        let samples = self
            .system
            .phase_samples(x, 1., SampleMode::Verify, n, &mut grid)?;
        let mut e = self
            .system
            .balance_samples(x, 1., n / 2, None, samples, &mut grid)?;
        if !self.forced_balance(x, 1., &mut e.residual, VERIFY_RTOL, &mut grid.forcing)? {
            return Err(error("HB forced harmonic exceeds residual tolerance"));
        }
        let circuit = &self.system.workers[0];
        let defect = circuit.hb_truncation_defect(check, &mut e, self.system.omega);
        if defect > 1. {
            return Err(error(format!(
                "harmonic truncation at K={} exceeds tolerance {:e} (scaled defect {defect:e}), {}",
                x.len() - 1,
                circuit.hb_truncation_rtol(),
                circuit.hb_truncation_hint()
            )));
        }
        self.check_nonlinear_inputs(x, &grid.states)
    }

    // Retained AC must survive reconstruction on both the Newton mesh and
    // the independent verification mesh at the current operating point.
    fn check_nonlinear_inputs(&self, x: &[Vec<Z>], states: &[Vec<f64>]) -> Result<()> {
        let quiet = |j| self.quiet_terminal(x, j) || self.negligible_input(x, j);
        let mut inputs = self
            .devices
            .nonlinear_inputs
            .iter()
            .copied()
            .filter(|&j| x[1..].iter().any(|band| band[j] != Z::default()));
        let fine_constant = inputs
            .clone()
            .find(|&j| states.iter().all(|s| s[j] == states[0][j]) && !quiet(j));
        let mut bins = Vec::new();
        let coarse_constant = inputs.find(|&j| {
            bins.resize(self.system.n, Z::default());
            synthesize_row(x, j, &mut bins);
            bins.iter().all(|s| s.re == bins[0].re) && !quiet(j)
        });
        if let Some(j) = coarse_constant.or(fine_constant) {
            return Err(error(format!(
                "HB retained AC rounds to a constant at nonlinear device input {j}"
            )));
        }
        Ok(())
    }
}

struct NewtonSample<J = Vec<Jacobian>> {
    residual: Spectrum,
    jacobians: J,
    converged: bool,
}

// Retry from the last accepted spectrum, reducing only the parameter step.
pub(crate) fn continue_from<T: Clone>(
    mut x: T,
    parameter: &str,
    mut solve: impl FnMut(T, f64) -> Result<T>,
) -> Result<T> {
    let mut fraction = 0.;
    let mut step: f64 = 0.25;
    while fraction < 1. {
        let target = (fraction + step).min(1.);
        match solve(x.clone(), target) {
            Ok(solution) => {
                x = solution;
                fraction = target;
                step *= 2.;
            }
            Err(e) if is_fatal_osdi_error(&e) => return Err(e),
            // The last step may be clipped to full drive. Bisect the
            // interval that actually failed, avoiding identical retries.
            Err(_) if target - fraction > 1. / 1024. => step = (target - fraction) * 0.5,
            Err(e) => {
                return Err(error(format!(
                    "continuation failed at {parameter} {target}: {e}"
                )))
            }
        }
    }
    Ok(x)
}

// A DC voltage law equates its terminals' AC coefficients. Only the
// component containing ground must have zero AC, even through a meter.
// Sampling sources are zeroed, so test the actual drive in every band.
fn dc_rails(circuit: &Circuit, drive: &[Vec<Z>]) -> Vec<usize> {
    circuit
        .fixed_voltages(|row| drive.iter().all(|band| band[row.0] == Z::default()))
        .collect()
}

fn project_zeros(x: &mut [Vec<Z>], columns: &[usize]) -> bool {
    let mut changed = false;
    for &i in columns {
        for band in &mut *x {
            if band[i].is_finite() && band[i] != Z::default() {
                band[i] = Z::default();
                changed = true;
            }
        }
    }
    changed
}

// Both collocation geometries solve in the same independent real Fourier coordinates.
trait HbNewton {
    type Gain: Copy;

    fn ac_zeros(&self, _gain: Self::Gain) -> Vec<usize> {
        Vec::new()
    }

    fn open_currents(&self) -> Vec<usize> {
        Vec::new()
    }

    fn dc_open_currents(&self) -> Vec<usize> {
        Vec::new()
    }

    fn newton_sample(
        &self,
        x: &[Vec<Z>],
        amplitude: Self::Gain,
        mode: SampleMode,
        grid: &mut PhaseGrid,
    ) -> Result<NewtonSample>;
    fn product_into(
        &self,
        x: &[Vec<Z>],
        jacobians: &[Jacobian],
        grid: &mut PhaseGrid,
        result: &mut Spectrum,
    );
    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()>;

    fn continue_drive(
        &self,
        x: Spectrum,
        blocks: &mut Blocks,
        gain: impl Fn(f64) -> Self::Gain,
    ) -> Result<Spectrum> {
        let mut scratch = HbGmresScratch::default();
        continue_from(x, "source amplitude", |seed, target| {
            self.newton_into(seed, gain(target), blocks, &mut scratch)
        })
    }

    fn newton(&self, x: Spectrum, amplitude: Self::Gain, blocks: &mut Blocks) -> Result<Spectrum> {
        self.newton_into(x, amplitude, blocks, &mut HbGmresScratch::default())
    }

    fn newton_into(
        &self,
        x: Spectrum,
        amplitude: Self::Gain,
        blocks: &mut Blocks,
        scratch: &mut HbGmresScratch,
    ) -> Result<Spectrum> {
        let mut solver = match blocks.krylov {
            Some((
                HbKrylov::GcroDr {
                    restart, recycle, ..
                },
                _,
            )) => Some(GcroDr::new(restart, recycle)),
            _ => None,
        };
        self.newton_with(
            x,
            blocks,
            scratch,
            (solver.as_mut(), None),
            self.ac_zeros(amplitude),
            |x, mode, grid| self.newton_sample(x, amplitude, mode, grid),
        )
    }

    fn newton_with(
        &self,
        mut x: Spectrum,
        blocks: &mut Blocks,
        scratch: &mut HbGmresScratch,
        recycling: (
            Option<&mut GcroDr>,
            Option<&mut coupled_gcrodr::SweepCorrections>,
        ),
        rails: Vec<usize>,
        sample: impl Fn(&[Vec<Z>], SampleMode, &mut PhaseGrid) -> Result<NewtonSample>,
    ) -> Result<Spectrum> {
        // A one-term KCL requires zero current at every harmonic. An
        // ideal DC supply requires zero voltage only outside the DC bin.
        // Keep both the seed and damped corrections in the constraint space.
        let open = self.open_currents();
        let dc_open = self.dc_open_currents();
        let (mut solver, mut sweep) = recycling;
        let project = |x: &mut [Vec<Z>]| {
            let changed = project_zeros(x, &open);
            let changed = project_zeros(&mut x[..1], &dc_open) || changed;
            project_zeros(&mut x[1..], &rails) || changed
        };
        project(&mut x);
        let mut guard = NewtonGuard::default();
        loop {
            let mut e = sample(&x, SampleMode::Newton, &mut scratch.matvec.grid)?;
            let mut local = None;
            if let Some(history) = sweep.as_deref().filter(|_| !blocks.history.is_empty()) {
                history.refine(&mut x, &mut e, blocks, &mut scratch.matvec.grid, &sample)?;
                if project(&mut x) {
                    e = sample(&x, SampleMode::Newton, &mut scratch.matvec.grid)?;
                }
                // Keep the Ritz vector for the first correction at the next drive.
                // Later corrections here already used the recent Krylov products.
                local = Some(GcroDr::new(coupled_gcrodr::RESTART, 0));
            }
            if e.converged {
                scratch.matvec.grid.residual = e.residual;
                scratch.matvec.grid.spare.jacobians = e.jacobians;
                return Ok(x);
            }
            let fresh = solver.is_some();
            let mut step = |guard: &mut NewtonGuard, residual: &Spectrum, reuse: bool| {
                if !reuse {
                    self.factor(blocks, &e.jacobians)?;
                }
                scratch.precondition_newton(blocks, residual);
                guard.begin(&scratch.rhs)?;
                blocks.linear_solves += 1;
                scratch
                    .solve_newton(
                        blocks,
                        local.as_mut().or(solver.as_deref_mut()),
                        residual,
                        &e.jacobians,
                        |direction, grid, result| {
                            self.product_into(direction, &e.jacobians, grid, result);
                            if let Some(history) = &mut sweep {
                                history.remember(direction, result);
                            }
                        },
                    )
                    .map_err(|e| guard.linear_failure(e))?;
                project(&mut scratch.matvec.input);
                scratch.backtrack(guard, blocks, &x, |trial, grid| {
                    Ok(sample(trial, SampleMode::LineSearch, grid)?.residual)
                })
            };
            // All bands of the Schur system must come from the same sample.
            let next = if fresh {
                step(&mut guard, &e.residual, false)?
            } else {
                guard.fixed_frequency_step(&e.residual, step)?
            };
            scratch.matvec.grid.residual = e.residual;
            scratch.matvec.grid.spare.jacobians = e.jacobians;
            scratch.trial = std::mem::replace(&mut x, next);
        }
    }
}

impl DrivenSystem {
    fn driven_sample(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        mode: SampleMode,
        grid: &mut PhaseGrid,
        rtol: f64,
    ) -> Result<NewtonSample> {
        let mut e = self.system.evaluate(x, amplitude, mode, None, grid)?;
        let forced = self.forced_balance(x, amplitude, &mut e.residual, rtol, &mut grid.forcing)?;
        let converged = mode == SampleMode::Newton
            && forced
            && scaled_peak(&e.residual, &e.scale, &e.roundoff, self.system.omega, rtol) <= 1.;
        grid.spare.scale = e.scale;
        grid.spare.roundoff = e.roundoff;
        Ok(NewtonSample {
            residual: e.residual,
            jacobians: e.jacobians,
            converged,
        })
    }

    fn dc_rails(&self) -> Vec<usize> {
        self.ac_zeros(1.)
    }
}

impl HbNewton for DrivenSystem {
    type Gain = f64;

    fn ac_zeros(&self, gain: f64) -> Vec<usize> {
        let system = &self.system;
        self.devices.fixed_ac_zeros(
            &system.workers[0],
            &self.jacobian,
            if gain == 0. { &[] } else { &system.drive },
            &system.waves,
            |row| {
                system
                    .load
                    .is_some_and(|load| load.kcl.contains(&crate::Node(row)))
            },
        )
    }

    fn dc_open_currents(&self) -> Vec<usize> {
        self.system.dc_open_currents(&self.devices)
    }

    fn open_currents(&self) -> Vec<usize> {
        let system = &self.system;
        self.devices
            .open_currents(&system.workers[0], &self.jacobian, &system.waves, |row| {
                // Load currents are outside the circuit Jacobian.
                let loaded = system
                    .load
                    .is_some_and(|load| load.kcl.contains(&super::Node(row)));
                loaded
                    || system.dc_drive[row] != 0.
                    || system.drive.iter().any(|b| b[row] != Z::default())
            })
    }

    fn newton_sample(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        mode: SampleMode,
        grid: &mut PhaseGrid,
    ) -> Result<NewtonSample> {
        self.driven_sample(x, amplitude, mode, grid, 1e-11)
    }

    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()> {
        self.system.factor(blocks, jacobians)
    }

    fn product_into(
        &self,
        x: &[Vec<Z>],
        jacobians: &[Jacobian],
        grid: &mut PhaseGrid,
        result: &mut Spectrum,
    ) {
        self.system.product_into(x, jacobians, grid, result)
    }
}

impl System {
    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()> {
        blocks.factor(self.workers.len(), jacobians, &self.waves, |h| {
            self.omega * h as f64
        })
    }
    #[cfg(test)]
    fn product(&self, x: &[Vec<Z>], jacobians: &[Jacobian]) -> Spectrum {
        let mut result = Spectrum::new();
        self.product_into(x, jacobians, &mut PhaseGrid::default(), &mut result);
        result
    }

    fn product_into(
        &self,
        x: &[Vec<Z>],
        jacobians: &[Jacobian],
        grid: &mut PhaseGrid,
        result: &mut Spectrum,
    ) {
        grid.synthesize(x, self.n, self.workers[0].core.init.len());
        grid.multiply(jacobians);
        grid.bins.balance_into(
            &grid.flow,
            &grid.charge,
            x.len() - 1,
            self.omega,
            None,
            result,
        );
        self.add_spectral_terms(result, x);
    }
}

#[cfg(test)]
fn tangent_product(
    states: &[Vec<f64>],
    jacobians: &[Jacobian],
    highest: usize,
    omega: f64,
) -> Spectrum {
    let (f, q): (Vec<_>, Vec<_>) = states
        .iter()
        .zip(jacobians)
        .map(|(v, (g, c))| (g.product(v), c.product(v)))
        .unzip();
    balance(&f, &q, highest, omega)
}

fn scaled_block_peak(
    block: &[Z],
    scale: &[f64],
    roundoff: &[(f64, f64)],
    frequency: f64,
    rtol: f64,
) -> f64 {
    let mut peak = 0_f64;
    for ((z, s), (f, q)) in block.iter().zip(scale).zip(roundoff) {
        let tolerance = rtol * s + f + frequency * q;
        // f64::max otherwise discards NaN and could report convergence.
        if !z.is_finite() || !tolerance.is_finite() {
            return f64::INFINITY;
        }
        peak = peak.max(z.abs() / tolerance.max(f64::MIN_POSITIVE));
    }
    peak
}

fn scaled_peak(
    r: &[Vec<Z>],
    scales: &[Vec<f64>],
    roundoff: &[(f64, f64)],
    omega: f64,
    rtol: f64,
) -> f64 {
    let mut peak = 0_f64;
    for (h, block) in r.iter().enumerate() {
        let scale = &scales[h.min(scales.len() - 1)];
        peak = peak.max(scaled_block_peak(
            block,
            scale,
            roundoff,
            h as f64 * omega,
            rtol,
        ));
    }
    peak
}

#[derive(Default)]
struct Verification {
    // Report each retained bin once, taking the worst across verification grids.
    local: [f64; MAX_HARMONICS + 1],
}

impl Verification {
    fn measure(&mut self, e: &Evaluation, omega: f64, rtol: f64) -> f64 {
        // Fine sampling folds a small part of the omitted spectrum into
        // retained bins. Measure that error against the same row's AC peak
        // even when it lands in a very weak harmonic. Keep DC independent.
        let (tail, retained) = e.scale.split_last().unwrap();
        // Check the full private MOS refinement, but don't report its
        // internal harmonics as if they were part of the requested spectrum.
        let report_local = retained.len() <= self.local.len();
        let mut peak = 0_f64;
        for (h, block) in e.residual.iter().enumerate() {
            let defect = |scale: &[f64]| {
                scaled_block_peak(block, scale, &e.roundoff, h as f64 * omega, rtol)
            };
            peak = peak.max(defect(if h == 0 { &retained[0] } else { tail }));
            if report_local && h > 0 && h < retained.len() {
                self.local[h] = self.local[h].max(defect(&retained[h]));
            }
        }
        peak
    }

    fn warn(&self, context: impl std::fmt::Display) {
        for (h, &defect) in self.local.iter().enumerate() {
            if defect > 1. {
                let _ = writeln!(std::io::stderr(), "warning: {context} harmonic {h} exceeds local tolerance (scaled defect {defect:e})");
            }
        }
    }
}

struct HarmonicBlock {
    lu: ComplexGpLu,
    values: Vec<Z>,
    minor: Vec<Z>,
}

fn wave_slot(pattern: &CscPattern, row: usize, col: usize) -> Result<usize> {
    if col < pattern.n {
        let start = pattern.col_ptr[col];
        if let Ok(offset) = pattern.row_idx[start..pattern.col_ptr[col + 1]].binary_search(&row) {
            return Ok(start + offset);
        }
    }
    Err(error("missing harmonic wave stamp slot"))
}

struct Blocks {
    krylov: Option<(HbKrylov, f64)>,
    history: Vec<KrylovWork>,
    linear_solves: usize,
    rows: MeanRows,
    pattern: CscPattern,
    factors: Vec<HarmonicBlock>,
    mean: Vec<(f64, f64)>,
    clamp: Option<auto::ProbeClamp>,
    solves: BandSolves,
}

impl Blocks {
    fn new(g: &Matrix, count: usize) -> Result<Self> {
        Self::with_probe(g, count, None)
    }
    fn with_probe(g: &Matrix, count: usize, probe: Option<auto::Probe>) -> Result<Self> {
        let PatternMap {
            pattern,
            csr_to_csc,
        } = match probe {
            Some(probe) => probe.pattern(g)?,
            None => CscPattern::from_matrix(g)?,
        };
        let mut blocks = Self {
            clamp: probe.map(|p| p.prepare_clamp(&pattern)),
            solves: BandSolves::new(1, &pattern, count),
            rows: MeanRows::new(&pattern, csr_to_csc),
            pattern,
            factors: Vec::with_capacity(count),
            mean: Vec::new(),
            linear_solves: 0,
            krylov: None,
            history: Vec::new(),
        };
        if count > 0 {
            blocks.extend(count - 1)?;
        }
        Ok(blocks)
    }

    fn extend(&mut self, k: usize) -> Result<()> {
        while self.factors.len() <= k {
            // new_workspace shares the Arc<GpSymbolic> only. Each harmonic
            // still performs its own numeric pivot search and factorization.
            let lu = match self.factors.first() {
                Some(first) => first.lu.new_workspace()?,
                None => ComplexGpLu::analyze(&self.pattern)?,
            };
            self.factors.push(HarmonicBlock {
                lu,
                values: Vec::new(),
                minor: Vec::new(),
            });
        }
        Ok(())
    }

    fn factor(
        &mut self,
        workers: usize,
        jacobians: &[Jacobian],
        waves: &[Vec<WaveTerm>],
        omega: impl Fn(usize) -> f64 + Sync,
    ) -> Result<()> {
        if self.factors.len() > waves.len() {
            return Err(error("HB factor count exceeds wave grid"));
        }
        self.factor_with(workers, jacobians, omega, |pattern, h, values| {
            for &(row, col, gain) in &waves[h] {
                values[wave_slot(pattern, row, col)?] += gain;
            }
            Ok(())
        })
    }

    // Diagonal blocks of the exact Jacobian: the zeroth Fourier coefficients
    // of dF/dx and dQ/dx, plus the exact linear wave terms at each frequency.
    fn factor_with(
        &mut self,
        workers: usize,
        jacobians: &[Jacobian],
        omega: impl Fn(usize) -> f64 + Sync,
        stamp: impl Fn(&CscPattern, usize, &mut [Z]) -> Result<()> + Sync,
    ) -> Result<()> {
        let pattern = &self.pattern;
        // A singular mean need not imply singular coupled equations. Do
        // not regularize direct linear orbits or the default solver.
        let regularize =
            jacobians.len() > 1 && matches!(self.krylov, Some((HbKrylov::GcroDr { .. }, _)));
        self.rows
            .compute(workers, pattern, jacobians, &mut self.mean)?;
        parallel(&mut self.factors, workers, 1, |h, block| {
            let w = omega(h);
            let a = &mut block.values;
            a.clear();
            a.extend(self.mean.iter().map(|&(g, c)| Z::new(g, w * c)));
            stamp(pattern, h, a)?;
            let values = if let (1, Some(clamp)) = (h, &self.clamp) {
                clamp.apply(a.iter().copied(), &mut block.minor);
                &block.minor
            } else {
                &block.values
            };
            let mut result = block.lu.factor_if_changed(values);
            if regularize
                && (result.is_err() || block.lu.stats().min_pivot_ratio < f64::EPSILON.sqrt())
            {
                let mut shifted = values.clone();
                let scale = values.iter().map(|z| z.abs()).fold(0., f64::max);
                let shift = (f64::EPSILON.sqrt() * scale).max(f64::MIN_POSITIVE);
                for j in 0..pattern.n {
                    if let Ok(slot) = wave_slot(pattern, j, j) {
                        shifted[slot].re += shift;
                    }
                }
                result = block.lu.factor_if_changed(&shifted);
            }
            result.map_err(|e| error(format!("harmonic {h} preconditioner: {e}")))
        })?;
        self.solves = BandSolves::new(workers, pattern, self.factors.len());
        Ok(())
    }

    #[cfg(test)]
    fn solve(&self, mut rhs: Spectrum) -> Vec<f64> {
        self.solve_into(&mut rhs, &mut Vec::new());
        pack(&rhs)
    }

    fn solve_into(&self, rhs: &mut [Vec<Z>], work: &mut Vec<Z>) {
        // The small-block plan is serial even with a larger phase budget.
        // Walk LU and RHS slices directly on each Krylov application.
        if self.solves.workers == 1 {
            work.resize(self.pattern.n, Z::default());
            for (factor, band) in self.factors[..rhs.len()].iter().zip(rhs) {
                factor.lu.solve(band, work);
            }
        } else {
            self.solve_bands(0, rhs, work, Operator::Forward);
        }
    }

    fn solve_bands(&self, first: usize, rhs: &mut [Vec<Z>], work: &mut Vec<Z>, op: Operator) {
        self.solves.apply(rhs, 1, work, |i, column, scratch| {
            op.solve(&self.factors[first + i].lu, &mut column[0], scratch);
        });
    }
}

#[cfg(test)]
#[path = "hb/core_tests.rs"]
mod core_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, NonlinearCapacitor};

    const F0: f64 = 1e6;
    const F2: f64 = F0 * std::f64::consts::SQRT_2;
    const LATTICE: QpLattice = QpLattice::Diamond { order: 1 };

    #[test]
    fn short_and_zero_ffts_match_general_kernel_bits() {
        for n in [8, 16, 32, 64, 129, 257] {
            for synthesis in [false, true] {
                for input in [
                    vec![Z::default(); n],
                    vec![Z::new(-0., 0.); n],
                    (0..n)
                        .map(|i| Z::new((i as f64).sin(), -(i as f64)))
                        .collect(),
                ] {
                    let mut expected = input.clone();
                    let mut actual = input;
                    fft::fft(&mut expected, synthesis);
                    fft(&mut actual, synthesis);
                    for (a, b) in actual.iter().zip(expected) {
                        assert_eq!(
                            [a.re.to_bits(), a.im.to_bits()],
                            [b.re.to_bits(), b.im.to_bits()]
                        );
                    }
                }
            }
        }
    }

    fn sine(peak: f64) -> Result<Source> {
        Ok(Source::Analytic(crate::AnalyticWaveform::parse(
            "sin",
            &[0., peak, F0],
            1e-9,
            1.,
        )?))
    }

    fn driven_resistor() -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        b.current(GROUND, p, sine(1.)?);
        b.build()
    }

    fn rejected<T: std::fmt::Debug>(result: Result<T>, reason: HbInputDiagnostic, hint: &str) {
        let err = result.unwrap_err();
        assert_eq!(HbInputDiagnostic::from_error(&err), Some(reason), "{err}");
        assert!(err.to_string().contains(hint), "{err}");
    }

    #[test]
    fn invalid_fundamentals_are_rejected_on_each_axis() -> Result<()> {
        let c = driven_resistor()?;
        let reason = HbInputDiagnostic::InvalidFrequency;
        for hz in [0., -0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            rejected(c.harmonic_balance(hz, 1), reason, "finite f0 > 0");
            rejected(c.harmonic_balance_qp(hz, F2, LATTICE), reason, "f1=");
            rejected(c.harmonic_balance_qp(F0, hz, LATTICE), reason, "f2=");
        }
        // The fundamental itself fits, but the verification frequencies do not.
        let hz = f64::MAX / 32.;
        rejected(c.harmonic_balance_counted(hz, 1), reason, "grid overflow");
        rejected(
            c.harmonic_balance_qp(F0, hz, LATTICE),
            reason,
            "grid overflow",
        );
        Ok(())
    }

    #[test]
    fn harmonic_bounds_precede_grid_arithmetic_and_seed_checks() -> Result<()> {
        let c = driven_resistor()?;
        let reason = HbInputDiagnostic::InvalidHarmonics;
        for k in [0, MAX_HARMONICS + 1, usize::MAX] {
            rejected(c.harmonic_balance(F0, k), reason, "1 <= K <= 31");
            rejected(c.harmonic_balance_divider(F0, k, 2, &[]), reason, "K=");
            rejected(
                c.harmonic_balance_auto(AutoHb {
                    probe: (crate::Node(0), GROUND),
                    frequency_band_hz: (F0, F2),
                    harmonics: k,
                    initial_amplitude: 0.1,
                }),
                reason,
                "K=",
            );
        }
        for lattice in [
            QpLattice::Diamond { order: 0 },
            QpLattice::Box {
                k1_max: 0,
                k2_max: 1,
            },
            QpLattice::Box {
                k1_max: 1,
                k2_max: 0,
            },
            QpLattice::Diamond { order: usize::MAX },
        ] {
            rejected(
                c.harmonic_balance_qp(F0, F2, lattice),
                reason,
                "lattice orders",
            );
        }
        Ok(())
    }

    #[test]
    fn oversampling_is_bounded_before_multiplication() -> Result<()> {
        let sim = Simulator::new(driven_resistor()?, Config::default(), vec![], true)?;
        for (k, factor) in [(1, 0), (1, 9), (31, 2), (1, usize::MAX)] {
            rejected(
                sim.harmonic_balance_with_oversampling(F0, k, factor),
                HbInputDiagnostic::InvalidOversampling,
                "oversampling factor",
            );
        }
        let c = &sim.circuit;
        for (factor, size) in [(1, 16), (3, 64), (8, 128)] {
            let hb = c.harmonic_balance_with_oversampling(F0, 1, factor)?;
            assert_eq!(hb.fft_size, size);
            assert_eq!(hb.harmonics[1][0], Z::new(0., -0.5));
        }
        rejected(
            sim.harmonic_balance_qp_with_options(
                F0,
                F2,
                LATTICE,
                QpOptions {
                    max_samples: usize::MAX,
                    ..Default::default()
                },
            ),
            HbInputDiagnostic::SampleLimit,
            "max_samples",
        );
        Ok(())
    }

    #[test]
    fn empty_dc_zero_and_cancelled_drives_have_no_excitation() -> Result<()> {
        let check = |c: Circuit| {
            let reason = HbInputDiagnostic::EmptyExcitation;
            rejected(c.harmonic_balance(F0, 1), reason, "SIN");
            rejected(c.harmonic_balance_qp(F0, F2, LATTICE), reason, "SIN");
        };
        check(CircuitBuilder::new().build()?);
        for sources in [
            vec![],
            vec![Source::Dc(1.)],
            vec![sine(0.)?],
            vec![sine(1.)?, sine(-1.)?],
        ] {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.resistor(p, GROUND, 1.);
            for source in sources {
                b.current(GROUND, p, source);
            }
            check(b.build()?);
        }
        Ok(())
    }

    #[test]
    fn decreasing_residual_reuses_harmonic_factors_bit_exactly() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let out = b.node("out");
        let f = 1048576.;
        let drive = crate::AnalyticWaveform::parse("sin", &[0.35, 0.06, f], 1e-9, 1.)?;
        b.voltage(input, GROUND, Source::Analytic(drive));
        b.resistor(input, out, 1000.);
        b.diode(out, GROUND, 1e-9, 0.035);
        b.capacitor(out, GROUND, 1e-12);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let (driven, seed) = c.driven_hb(f, 15, None)?;
            let mut blocks = Blocks::new(&driven.jacobian.0, seed.len())?;
            let x = driven.newton(seed, 1., &mut blocks)?;
            driven.verify(&x)?;
            let factorizations = blocks.factors[0].lu.stats().factor_calls;
            assert!(factorizations > 0 && factorizations < blocks.linear_solves as u64);
            for block in &blocks.factors {
                assert_eq!(block.lu.stats().factor_calls, factorizations);
            }
            let bits = x
                .iter()
                .flatten()
                .map(|v| [v.re.to_bits(), v.im.to_bits()])
                .collect::<Vec<_>>();
            Ok((bits, factorizations, blocks.linear_solves))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn stiff_junction_hb_matches_dc_and_is_bit_exact_across_workers() -> Result<()> {
        use crate::{AnalyticWaveform, Bjt, BjtModel, BjtType};
        let f = 1048576.;
        for bipolar in [false, true] {
            let mut b = CircuitBuilder::new();
            let input = b.node("in");
            let out = b.node("out");
            let (dc, swing) = if bipolar { (0.81, 0.13) } else { (1.15, 0.31) };
            let drive = AnalyticWaveform::parse("sin", &[dc, swing, f], 1e-9, 1.)?;
            b.voltage(input, GROUND, Source::Analytic(drive));
            if bipolar {
                // Both junctions conduct throughout the cycle. Their slopes
                // span four decades, coupling distant harmonic blocks.
                let rail = b.node("rail");
                b.voltage(rail, GROUND, Source::Dc(2.));
                b.resistor(rail, out, 1e6);
                b.bjt(Bjt::new(
                    BjtType::Npn,
                    [out, input, GROUND, GROUND],
                    BjtModel::default(),
                    300.15,
                )?);
            } else {
                b.diode(input, out, 1e-15, 0.025);
                b.diode(out, GROUND, 2e-15, 0.025);
            }
            let c = b.build()?;
            c.set_osdi_workers(1);
            let (hb, count) = c.harmonic_balance_counted(f, 31)?;
            // With no storage the independent DC solution at each source
            // extremum also solves the instantaneous nonlinear equations.
            let states = hb.phase_states();
            for quarter in [1, 3] {
                let reference = c.dc(quarter as f64 / (4. * f), &Backend::Sparse)?;
                let actual = states[quarter * hb.fft_size / 4][out.0];
                assert!(
                    (actual - reference[out.0]).abs() < 1e-8,
                    "{actual} vs {}",
                    reference[out.0]
                );
            }
            c.set_osdi_workers(20);
            let (parallel, parallel_count) = c.harmonic_balance_counted(f, 31)?;
            assert_eq!(count, parallel_count);
            let bits = |h: &HarmonicBalance| {
                h.harmonics
                    .iter()
                    .flatten()
                    .map(|v| [v.re.to_bits(), v.im.to_bits()])
                    .collect::<Vec<_>>()
            };
            assert_eq!(bits(&hb), bits(&parallel));
        }
        Ok(())
    }

    #[test]
    fn drive_backtracks_from_the_clipped_endpoint() -> Result<()> {
        let mut attempts = Vec::new();
        let result = continue_from(0., "gain", |seed, target| {
            attempts.push((seed, target));
            if seed == 0.75 && target == 1. {
                return Err(error("step too large"));
            }
            Ok(target)
        })?;
        assert_eq!(result, 1.);
        assert_eq!(
            attempts,
            [
                (0., 0.25),
                (0.25, 0.75),
                (0.75, 1.),
                (0.75, 0.875),
                (0.875, 1.)
            ]
        );
        Ok(())
    }

    #[test]
    fn batched_harmonic_scales_match_scalar_row_sums() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let a = builder.node("a");
        let b = builder.node("b");
        builder.resistor(a, GROUND, 3.);
        builder.resistor(a, b, 7.);
        builder.nonlinear_capacitor(NonlinearCapacitor::new(a, b, 0.2, 0.9));
        let circuit = builder.build()?;
        let state = [0.31, -0.17];
        let (g, c) = circuit.transient_jacobians(0., &state)?;
        let omega = 1.7;
        for k in [1, 7, MAX_HARMONICS] {
            let amplitudes: Vec<_> = (0..state.len() * k)
                .map(|i| 1. / (i as f64 + 1.3))
                .collect();
            let mut batch = PhaseSamples {
                jacobians: Vec::new(),
                scale: vec![vec![0.; state.len()]; k + 2],
                roundoff: vec![(0., 0.); state.len()],
                ..Default::default()
            };
            batch.scale[k + 1].resize(state.len() * k, 0.);
            batch.push(
                &circuit,
                &state,
                SampleMode::Verify,
                omega,
                &amplitudes,
                (
                    &mut Vec::new(),
                    &mut Vec::new(),
                    &mut (Matrix::new(0), Matrix::new(0)),
                ),
            )?;
            batch.finish_scales();
            for (h, scale) in batch.scale.iter().enumerate().take(k + 1).skip(1) {
                for (i, actual) in scale.iter().enumerate() {
                    let magnitude = |row: &[(usize, f64)]| {
                        row.iter()
                            .map(|&(j, v)| (v * amplitudes[j * k + h - 1]).abs())
                            .sum::<f64>()
                    };
                    let expected = magnitude(g.row(i)) + omega * h as f64 * magnitude(c.row(i));
                    assert_eq!(actual.to_bits(), expected.to_bits());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn spectral_tangent_matches_directional_derivative_of_charge_and_flow() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let p = builder.node("p");
        builder.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 0.5, 1.5));
        builder.diode(p, GROUND, 0.1, 0.3);
        let system = System {
            drive_bin: 1,
            load: None,
            workers: vec![builder.build()?],
            n: 16,
            omega: 3.,
            dc_drive: vec![0.],
            drive: vec![vec![Z::new(0.1, -0.05)]],
            waves: vec![Vec::new(); 4],
        };
        let x = [
            Z::new(0.3, 0.),
            Z::new(0.04, -0.1),
            Z::new(-0.03, 0.02),
            Z::new(0.01, 0.04),
        ]
        .map(|z| vec![z]);
        let v = [
            Z::new(0.5, 0.),
            Z::new(0.2, 0.4),
            Z::new(-0.6, 0.3),
            Z::new(0.2, -0.5),
        ]
        .map(|z| vec![z]);
        let analytic = system.product(
            &v,
            &system
                .evaluate(&x, 1., SampleMode::Newton, None, &mut PhaseGrid::default())?
                .jacobians,
        );
        let displaced = |eps| -> Result<_> {
            let trial: Spectrum = x
                .iter()
                .zip(&v)
                .map(|(x, v)| vec![x[0] + v[0] * eps])
                .collect();
            Ok(system
                .evaluate(
                    &trial,
                    1.,
                    SampleMode::LineSearch,
                    None,
                    &mut PhaseGrid::default(),
                )?
                .residual)
        };
        let eps = 1e-6;
        let (plus, minus) = (displaced(eps)?, displaced(-eps)?);
        for ((a, p), m) in analytic.iter().zip(plus).zip(minus) {
            let difference = (p[0] - m[0]) * (0.5 / eps);
            assert!((a[0] - difference).abs() < 5e-9);
        }
        Ok(())
    }
}
