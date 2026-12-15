//! Alternating frequency/time harmonic balance for F + dQ/dt = 0.
use super::{is_fatal_osdi_error, Circuit, DcTerms, LineHistory, Source, GROUND};
use crate::floquet::{gmres, gmres_restarted};
use crate::linear::{parallel, Backend, Matrix};
use crate::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
use crate::{error, Complex64 as Z, Config, Result, Simulator};
use std::{f64::consts::TAU, sync::Arc};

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
pub use auto::AutoHb;
#[path = "hb/ppv.rs"]
mod ppv;
pub use ppv::HbAdjoint;
#[path = "hb/pac.rs"]
mod pac;
#[path = "hb/pnoise.rs"]
mod pnoise;
#[path = "hb/qp.rs"]
mod qp;
#[path = "hb/sensitivity.rs"]
mod sensitivity;
pub use sensitivity::{HbMismatch, HbMismatchParameter, HbMismatchPoint};
#[path = "hb/stability.rs"]
mod stability;
#[path = "hb/tangent.rs"]
mod tangent;
pub use pnoise::{HbCrossNoisePoint, HbNoisePoint, HbPhaseNoisePoint};
pub use qp::{QpHarmonicBalance, QpLattice, QpOptions};
pub(super) use stability::Certificate;

const MAX_HARMONICS: usize = 31;
// Even with extra sampling, stay within the largest default K=31 grid.
const MAX_COLLOCATION: usize = (4 * MAX_HARMONICS).next_power_of_two();
// A sharply varying junction conductance couples the whole harmonic
// ladder. After a restart, allow space for all 2K+1 real harmonics of
// one such node plus the drive direction, including on the mixing grid.
const NEWTON_RESTART: usize = 2 * MAX_HARMONICS + 2;
const VERIFY_RTOL: f64 = 1e-6;

type WaveTerm = (usize, usize, Z);
type Spectrum = Vec<Vec<Z>>;
type Jacobian = (Matrix, Matrix);

/// Input failures detected before a harmonic balance solve starts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HbInputDiagnostic {
    InvalidFrequency,
    InvalidHarmonics,
    InvalidOversampling,
    SampleLimit,
    EmptyExcitation,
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
            "EmptyExcitation" => Some(Self::EmptyExcitation),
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

fn phase(angle: f64) -> Z {
    let (s, c) = angle.sin_cos();
    Z::new(c, s)
}

// Fixed butterfly and reduction order. Forward coefficients include 1/N, so
// synthesis is the unscaled positive-exponent transform.
pub(crate) fn fft(x: &mut [Z], synthesis: bool) {
    let n = x.len();
    if !n.is_power_of_two() {
        // The independent convergence grid is odd. Use the periodic roots
        // directly, so the radix-two grid keeps its original butterflies.
        let sign = if synthesis { 1. } else { -1. };
        let roots: Vec<_> = (0..n)
            .map(|i| phase(sign * TAU * i as f64 / n as f64))
            .collect();
        let input = x.to_vec();
        for (k, output) in x.iter_mut().enumerate() {
            let mut sum = Z::default();
            // Remove the constant before extracting non-DC coefficients.
            let dc = if !synthesis && k != 0 {
                input[0]
            } else {
                Z::default()
            };
            for (j, &v) in input.iter().enumerate() {
                sum += (v - dc) * roots[k * j % n];
            }
            *output = if synthesis {
                sum
            } else {
                sum * (1. / n as f64)
            };
        }
        return;
    }
    for i in 1..n {
        let j = i.reverse_bits() >> (usize::BITS - n.trailing_zeros());
        if i < j {
            x.swap(i, j);
        }
    }
    let mut width = 2;
    while width <= n {
        let half = width / 2;
        for j in 0..half {
            let angle = TAU * j as f64 / width as f64;
            let w = phase(if synthesis { angle } else { -angle });
            for block in x.chunks_exact_mut(width) {
                let (a, b) = (block[j], w * block[j + half]);
                block[j] = a + b;
                block[j + half] = a - b;
            }
        }
        width *= 2;
    }
    if !synthesis {
        for v in x {
            *v = *v * (1. / n as f64);
        }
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
    x.iter()
        .enumerate()
        .map(|(h, band)| {
            band.iter()
                .map(|&z| Z::new(0., h as f64 * omega) * z)
                .collect()
        })
        .collect()
}

impl HarmonicBalance {
    pub(crate) fn phase_states(&self) -> Vec<Vec<f64>> {
        synthesize(&self.harmonics, self.fft_size)
    }
}

fn synthesize(x: &[Vec<Z>], n: usize) -> Vec<Vec<f64>> {
    synthesize_prefix(x, n, x[0].len())
}

fn synthesize_prefix(x: &[Vec<Z>], n: usize, dim: usize) -> Vec<Vec<f64>> {
    let mut samples = vec![vec![0.; dim]; n];
    let mut bins = vec![Z::default(); n];
    for row in 0..dim {
        bins.fill(Z::default());
        bins[0] = x[0][row];
        for (h, column) in x.iter().enumerate().skip(1) {
            bins[h] = column[row];
            bins[n - h] = column[row].conj();
        }
        fft(&mut bins, true);
        for (s, bin) in samples.iter_mut().zip(&bins) {
            s[row] = bin.re;
        }
    }
    samples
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
    mut column: Option<&mut Spectrum>,
) -> Spectrum {
    let mut residual = vec![vec![Z::default(); flow[0].len()]; highest + 1];
    for row in 0..flow[0].len() {
        let mut f: Vec<_> = flow.iter().map(|s| Z::new(s[row], 0.)).collect();
        // A constant charge has exactly zero time derivative.
        let q0 = charge[0][row];
        let mut q: Vec<_> = charge.iter().map(|s| Z::new(s[row] - q0, 0.)).collect();
        fft(&mut f, false);
        fft(&mut q, false);
        for (h, r) in residual.iter_mut().enumerate() {
            let displacement = Z::new(0., omega * h as f64) * q[h];
            r[row] = f[h] + displacement;
            if let Some(column) = column.as_mut() {
                column[h][row] = displacement;
            }
        }
    }
    residual
}

// Real GMRES coordinates: no redundant imaginary DC or negative-frequency bins.
fn pack(x: &[Vec<Z>]) -> Vec<f64> {
    let mut v = Vec::with_capacity((2 * x.len() - 1) * x[0].len());
    for (h, block) in x.iter().enumerate() {
        v.extend(block.iter().map(|z| z.re));
        if h > 0 {
            v.extend(block.iter().map(|z| z.im));
        }
    }
    v
}

fn unpack(v: &[f64], dim: usize) -> Spectrum {
    let mut rows = v.chunks_exact(dim);
    let dc = rows
        .next()
        .unwrap()
        .iter()
        .map(|&a| Z::new(a, 0.))
        .collect();
    let mut spectrum = vec![dc];
    while let Some(re) = rows.next() {
        spectrum.push(
            re.iter()
                .zip(rows.next().unwrap())
                .map(|(&a, &b)| Z::new(a, b))
                .collect(),
        );
    }
    spectrum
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
    drive: Vec<Z>,
    // Additional wave-equation terms beyond the instantaneous MNA stamps.
    waves: Vec<Vec<WaveTerm>>,
}

// Only rows untouched by nonlinear device stamps can use a constant
// Jacobian to evaluate their full AC balance.
struct HbDevices {
    linear_rows: Vec<bool>,
    nonlinear_inputs: Vec<usize>,
}

impl HbDevices {
    fn new(circuit: &Circuit) -> Self {
        let mut linear_rows = vec![true; circuit.core.init.len()];
        let mut nonlinear_inputs = Vec::new();
        let mut mark_terminal = |node: crate::Node| {
            if let Some(linear) = linear_rows.get_mut(circuit.residual_row(node).0) {
                *linear = false;
            }
            if node != GROUND {
                nonlinear_inputs.push(node.0);
            }
        };
        for diode in &circuit.core.diodes {
            mark_terminal(diode.p);
            mark_terminal(diode.n);
        }
        for device in &circuit.core.devices {
            if device.0.has_nonlinear_resist() || device.0.has_nonlinear_charge() {
                for &node in device.0.nodes() {
                    mark_terminal(node);
                }
            }
        }
        if let Some(native) = &circuit.workspace.lock().unwrap().native {
            for arena in &native.pool.lock().unwrap().devices {
                for &row in &arena.scatter().local_to_external {
                    mark_terminal(crate::Node(row as usize));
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
}

// RHS of the instantaneous row after moving its exact wave terms to the right.
fn harmonic_rhs(drive: &[Z], waves: &[WaveTerm], x: &[Z], gain: f64) -> Vec<(Z, f64)> {
    let mut rhs: Vec<_> = drive.iter().map(|&z| (z * gain, z.abs() * gain)).collect();
    for &(row, col, z) in waves {
        let term = z * x[col];
        rhs[row].0 -= term;
        rhs[row].1 += term.abs();
    }
    rhs
}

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

fn driven_grid(f0: f64, k: usize, oversampling: usize) -> Result<usize> {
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
    if !(TAU * f0 * (verification_size(n) / 2) as f64).is_finite() {
        return Err(HbInputDiagnostic::InvalidFrequency.error(format!(
            "harmonic balance frequency grid overflow at f0={f0:e} Hz"
        )));
    }
    Ok(n)
}

fn verification_size(n: usize) -> usize {
    (16 * n).max(1024)
}

impl Circuit {
    // Keep the local wave equations in the sampled Jacobian. The remote
    // waves are linear and enter only through their exact frequency response.
    fn hb_instantaneous(&mut self) {
        self.line_history = vec![LineHistory::default(); self.line_history.len()].into();
        self.channels = Arc::default();
        self.reset_replay_caches();
    }

    fn hb_wave_terms(&self, hz: f64) -> Result<Vec<WaveTerm>> {
        let mut terms = Vec::new();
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

    fn hb_forcing(&self, f0: f64, k: usize) -> Result<()> {
        driven_grid(f0, k, 1)?;
        self.hb_drives([f0])?;
        Ok(())
    }

    fn hb_drives<const N: usize>(&self, frequencies: [f64; N]) -> Result<(Vec<f64>, [Vec<Z>; N])> {
        self.hb_validate_devices()?;
        if self.core.sources.is_empty() {
            return Err(HbInputDiagnostic::EmptyExcitation.error(
                "driven harmonic balance requires a SIN excitation, but the circuit has no sources",
            ));
        }
        let mut bias = Vec::with_capacity(self.core.sources.len());
        let mut drives = std::array::from_fn(|_| vec![Z::default(); self.core.init.len()]);
        let mut assigned = [None; N];
        for (p, n, source) in &self.core.sources {
            let (index, dc, tone) = match source {
                Source::Dc(v) => (0, *v, Z::default()),
                Source::Analytic(w) => {
                    let (i, dc, tone) = w.hb_tone(&frequencies)?;
                    if N > 1 && tone != Z::default() {
                        let hz = w.max_frequency();
                        if assigned[i].replace(hz).is_some_and(|old| old != hz) {
                            return Err(error(format!("distinct SIN frequencies assigned to QP axis {} (SIN frequency {hz} Hz)", frequencies[i])));
                        }
                    }
                    (i, dc, tone)
                }
                _ => {
                    return Err(error(
                        "harmonic balance requires DC or single-tone SIN sources",
                    ))
                }
            };
            bias.push(dc);
            for (row, sign) in [(*p, 1.), (*n, -1.)] {
                let row = self.residual_row(row);
                if row != GROUND {
                    drives[index][row.0] += tone * sign;
                }
            }
        }
        if drives.iter().flatten().any(|z| !z.is_finite()) {
            return Err(error("non-finite harmonic drive"));
        }
        if drives.iter().flatten().all(|z| *z == Z::default()) {
            return Err(HbInputDiagnostic::EmptyExcitation.error(
                "driven harmonic balance requires nonzero forcing from a SIN source (use autonomous HB for unforced circuits)",
            ));
        }
        Ok((bias, drives))
    }

    fn hb_validate_devices(&self) -> Result<()> {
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

    fn hb_bias(&self, bias: Vec<f64>) -> Result<(Circuit, Vec<f64>, Vec<f64>)> {
        let mut circuit = self.worker_clone()?;
        if !circuit.osdi_periodic_memoryless() {
            return Err(error("harmonic balance requires memoryless OSDI instances"));
        }
        for ((_, _, s), dc) in Arc::make_mut(&mut circuit.core)
            .sources
            .iter_mut()
            .zip(bias)
        {
            *s = Source::Dc(dc);
        }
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
        for (_, _, source) in &mut Arc::make_mut(&mut self.core).sources {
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

    /// Solve a deterministic periodic circuit driven by DC and one sinusoidal
    /// frequency (Hz). K is the highest positive harmonic, in 1..=31.
    /// Verify through Nyquist on a denser time grid. Each retained harmonic
    /// uses its own equation scale. Omitted harmonics are measured relative
    /// to the row's largest retained AC scale, with relative tolerance 1e-6.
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
        let (driven, seed) = self.driven_hb_with_oversampling(f0, k, oversampling, unsupported)?;
        let (harmonics, steps) = driven.stationary_counted(seed)?;
        Ok((
            HarmonicBalance {
                frequency_hz: f0,
                harmonics,
                fft_size: driven.system.n,
            },
            steps,
        ))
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
        driven_grid(f0, k, 1)?;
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
        Ok((
            HarmonicBalance {
                frequency_hz: f0,
                harmonics,
                fft_size: driven.system.n,
            },
            count,
        ))
    }

    fn driven_hb(
        &self,
        f0: f64,
        k: usize,
        unsupported: Option<&str>,
    ) -> Result<(DrivenSystem, Spectrum)> {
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
        let n = driven_grid(f0, k, oversampling)?;
        let (bias, [drive]) = self.hb_drives([f0])?;
        let (circuit, dc, dc_drive) = self.hb_bias(bias)?;
        let waves = (0..=k)
            .map(|h| self.hb_wave_terms(h as f64 * f0))
            .collect::<Result<_>>()?;
        let jacobian = circuit.transient_jacobians(0., &dc)?;
        let devices = HbDevices::new(&circuit);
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
    fn stationary_counted(&self, mut x: Spectrum) -> Result<(Spectrum, usize)> {
        let nonlinear = self.system.workers[0].traits().nonlinear();
        let mut blocks = Blocks::new(&self.jacobian.0, 2)?;
        let bin = self.system.drive_bin;
        if nonlinear || bin > 1 {
            let k = x.len() - 1;
            let staged = (|| {
                // Below the pump bin the phase is undetermined. Carry the
                // supplied fundamental to the first forced projection.
                let mut stages = orders(k).filter(|&h| h >= bin);
                let first = stages.next().unwrap();
                blocks.extend(first)?;
                let mut y = self.continue_drive(x[..=first].to_vec(), &mut blocks, |a| a)?;
                for h in stages {
                    blocks.extend(h)?;
                    y.resize(h + 1, vec![Z::default(); x[0].len()]);
                    y = self.newton(y, 1., &mut blocks)?;
                }
                self.verify(&y)?;
                Ok(y)
            })();
            match staged {
                Ok(y) => return Ok((y, blocks.linear_solves)),
                Err(e) if k == 1 || is_fatal_osdi_error(&e) => return Err(e),
                // A low-order projection can miss a branch. Restart full-order
                // drive stepping from DC, never from a rejected iterate.
                Err(_) => {
                    blocks.extend(k)?;
                    x = self.continue_drive(x, &mut blocks, |a| a)?;
                }
            }
        } else {
            // In a linear circuit each harmonic is independent. Solve the
            // forced block directly, even when the AC swing is below a DC ulp.
            x[1] = self.linear_fundamental(&mut blocks)?;
        }
        let solves = blocks.linear_solves;
        drop(blocks);
        self.verify(&x)?;
        Ok((x, solves))
    }

    fn linear_fundamental(&self, blocks: &mut Blocks) -> Result<Vec<Z>> {
        self.factor(blocks, std::slice::from_ref(&self.jacobian))?;
        let mut tone = self.system.drive.clone();
        let mut work = vec![Z::default(); tone.len()];
        blocks.linear_solves += 1;
        blocks.factors[1].solve(&mut tone, &mut work);
        self.forced_balance(&tone, 1., &mut work, 1e-11)?
            .then_some(tone)
            .ok_or_else(|| error("linear HB fundamental exceeds residual tolerance"))
    }

    // Replace the sampled fundamental of linear equations with (G+jωC)X
    // plus the wave stamps. Neither the RHS nor its tolerance involves DC.
    fn forced_balance(
        &self,
        tone: &[Z],
        amplitude: f64,
        residual: &mut [Z],
        rtol: f64,
    ) -> Result<bool> {
        let system = &self.system;
        let forcing = harmonic_rhs(
            &system.drive,
            &system.waves[system.drive_bin],
            tone,
            amplitude,
        );
        let mut scales = vec![0.; tone.len()];
        system.add_branch_magnitudes(tone, &mut scales);
        let mut balanced = true;
        for (row, ((r, rhs), extra)) in residual.iter_mut().zip(forcing).zip(scales).enumerate() {
            let (scale, tolerance) = match self.devices.linear_rows.get(row) {
                Some(true) => {
                    let (value, scale) = linear_harmonic_balance(
                        &self.jacobian,
                        row,
                        system.omega * system.drive_bin as f64,
                        tone,
                        rhs,
                    );
                    *r = value;
                    (scale + extra, rtol)
                }
                None => {
                    // The load branch has only wave terms.
                    *r = Z::default() - rhs.0;
                    (rhs.1 + extra, rtol)
                }
                Some(false) if system.drive[row] != Z::default() => {
                    // scaled_peak checks Newton's tighter tolerance plus sampling
                    // roundoff. Cap that allowance at the verified harmonic defect.
                    (rhs.1 + (*r + rhs.0).abs(), VERIFY_RTOL)
                }
                Some(false) => continue,
            };
            if !r.is_finite() || !scale.is_finite() {
                return Err(error("non-finite HB fundamental"));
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
            visit(&workers[i], state, batch)?;
        }
        Ok(())
    })?;
    Ok(batches)
}

#[derive(Clone)]
struct PhaseSamples {
    flow: Vec<Vec<f64>>,
    charge: Vec<Vec<f64>>,
    jacobians: Vec<Jacobian>,
    scale: Vec<Vec<f64>>,
    roundoff: Vec<(f64, f64)>,
}

impl PhaseSamples {
    fn push(
        &mut self,
        circuit: &Circuit,
        s: &[f64],
        mode: SampleMode,
        omega: f64,
        ac_magnitudes: &[f64],
    ) -> Result<()> {
        let (f, magnitudes, _) = circuit.terminal_balance(0., s, DcTerms::CLEAN, true)?;
        for (peak, value) in self.scale[0].iter_mut().zip(magnitudes) {
            *peak = peak.max(value);
        }
        self.flow.push(f);
        self.charge.push(circuit.charges(s)?);
        if mode != SampleMode::LineSearch {
            let (g, c) = circuit.transient_jacobians(0., s)?;
            let k = self.scale.len() - 2; // DC and the omitted-harmonic scale
            let mut flow_ac = [0.; MAX_HARMONICS];
            let mut charge_ac = [0.; MAX_HARMONICS];
            // Accumulate a row in entry order, with independent harmonics
            // contiguous so each sparse coefficient and column is read once.
            let row_ac = |row: &[(usize, f64)], sums: &mut [f64]| {
                // Preserve the signed identity of f64::sum for empty rows.
                sums.fill(std::iter::empty::<f64>().sum());
                for &(j, gain) in row {
                    let inputs = &ac_magnitudes[j * k..][..k];
                    for (sum, &v) in sums.iter_mut().zip(inputs) {
                        *sum += (gain * v).abs();
                    }
                }
            };
            for (i, (f_floor, q_floor)) in self.roundoff[..g.dim()].iter_mut().enumerate() {
                let magnitude =
                    |row: &[(usize, f64)]| row.iter().map(|&(j, v)| (v * s[j]).abs()).sum::<f64>();
                let (g, c) = (g.row(i), c.row(i));
                *f_floor = f_floor.max(16. * f64::EPSILON * magnitude(g));
                *q_floor = q_floor.max(16. * f64::EPSILON * magnitude(c));
                row_ac(g, &mut flow_ac[..k]);
                row_ac(c, &mut charge_ac[..k]);
                for (index, scale) in self.scale[1..=k].iter_mut().enumerate() {
                    let current = flow_ac[index] + omega * (index + 1) as f64 * charge_ac[index];
                    scale[i] = scale[i].max(current);
                }
            }
            if mode == SampleMode::Newton {
                self.jacobians.push((g, c));
            }
        }
        Ok(())
    }

    fn append(&mut self, mut batch: Self) {
        self.flow.append(&mut batch.flow);
        self.charge.append(&mut batch.charge);
        self.jacobians.append(&mut batch.jacobians);
        for (peak, value) in self
            .scale
            .iter_mut()
            .flatten()
            .zip(batch.scale.into_iter().flatten())
        {
            *peak = peak.max(value);
        }
        for ((f, q), (f_peak, q_peak)) in self.roundoff.iter_mut().zip(batch.roundoff) {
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
    fn add_spectral_terms(&self, residual: &mut [Vec<Z>], x: &[Vec<Z>]) {
        if self.load.is_some() {
            // The load equation lives entirely in Fourier space.
            for block in residual.iter_mut() {
                block.push(Z::default());
            }
        }
        add_waves(&self.waves, residual, x);
    }

    // Matched port and load conductances can cancel in the assembled matrix.
    // Their individual currents still set the roundoff scale for this harmonic.
    fn add_branch_magnitudes(&self, block: &[Z], scale: &mut [f64]) {
        let voltage = |node: super::Node| block.get(node.0).copied().unwrap_or_default();
        if let Some(load) = self.load {
            load.add_scale(block, scale);
        }
        let circuit = &self.workers[0];
        for &(p, n, c, d, g) in &circuit.core.linear_branches {
            let magnitude = ((voltage(c) - voltage(d)) * g).abs();
            for row in [p, n].map(|n| circuit.residual_row(n)) {
                if row != GROUND {
                    scale[row.0] += magnitude;
                }
            }
        }
    }

    fn evaluate(&self, x: &[Vec<Z>], amplitude: f64, mode: SampleMode) -> Result<Evaluation> {
        let (n, highest) = if mode == SampleMode::Verify {
            let n = verification_size(self.n);
            (n, n / 2)
        } else {
            (self.n, x.len() - 1)
        };
        self.evaluate_grid(x, amplitude, mode, n, highest, None)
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
        let samples = self.phase_samples(x, amplitude, mode, n)?;
        Ok(self
            .balance_samples(x, amplitude, highest, eta_column, samples)?
            .0)
    }

    fn phase_samples(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        mode: SampleMode,
        n: usize,
    ) -> Result<PhaseSamples> {
        let dim = self.drive.len();
        let mut scale = vec![vec![0_f64; dim]; x.len() + 1];
        scale[0] = self.dc_drive.iter().map(|v| v.abs()).collect();
        for (s, &tone) in scale[self.drive_bin].iter_mut().zip(&self.drive) {
            *s = (tone * amplitude).abs();
        }
        let mut roundoff = vec![(0_f64, 0_f64); dim];
        if mode != SampleMode::LineSearch {
            for (block, harmonic_scale) in x[1..].iter().zip(&mut scale[1..]) {
                self.add_branch_magnitudes(block, harmonic_scale);
                for (floor, &s) in roundoff.iter_mut().zip(harmonic_scale.iter()) {
                    floor.0 += 16. * f64::EPSILON * s;
                }
            }
        }
        let ac_magnitudes: Vec<_> = (0..dim)
            .flat_map(|i| x[1..].iter().map(move |block| block[i].abs()))
            .collect();
        let mut batches = sample_grid(
            &self.workers,
            &synthesize_prefix(x, n, self.workers[0].core.init.len()),
            PhaseSamples {
                flow: Vec::with_capacity(n / self.workers.len()),
                charge: Vec::with_capacity(n / self.workers.len()),
                jacobians: Vec::new(),
                scale,
                roundoff,
            },
            |circuit, s, batch| batch.push(circuit, s, mode, self.omega, &ac_magnitudes),
        )?
        .into_iter();
        let mut samples = batches.next().unwrap();
        for batch in batches {
            samples.append(batch);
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
    ) -> Result<(Evaluation, Vec<Vec<f64>>)> {
        let PhaseSamples {
            flow,
            charge,
            jacobians,
            mut scale,
            roundoff,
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
        let mut residual =
            balance_with_frequency_column(&flow, &charge, highest, self.omega, eta_column);
        self.add_spectral_terms(&mut residual, x);
        for (r, &dc) in residual[0].iter_mut().zip(&self.dc_drive) {
            r.re -= dc;
        }
        for (r, &tone) in residual[self.drive_bin].iter_mut().zip(&self.drive) {
            *r -= tone * amplitude;
        }
        if residual.iter().flatten().any(|z| !z.is_finite())
            || scale.iter().flatten().any(|v| !v.is_finite())
            || roundoff
                .iter()
                .any(|(f, q)| !(f + self.omega * highest as f64 * q).is_finite())
        {
            return Err(error("non-finite harmonic balance residual"));
        }
        Ok((
            Evaluation {
                residual,
                scale,
                jacobians,
                roundoff,
            },
            charge,
        ))
    }
}

impl DrivenSystem {
    // Reconstruct the retained series on a finer grid, including the points
    // between the original mesh and its half-step shift. Inspect all bins so
    // short conduction pulses cannot fold solely into the retained band.
    fn verify(&self, x: &[Vec<Z>]) -> Result<()> {
        let mut e = self.system.evaluate(x, 1., SampleMode::Verify)?;
        let bin = self.system.drive_bin;
        if !self.forced_balance(&x[bin], 1., &mut e.residual[bin], VERIFY_RTOL)? {
            return Err(error("HB forced fundamental exceeds residual tolerance"));
        }
        let defect = scaled_peak(
            &e.residual,
            &e.scale,
            &e.roundoff,
            self.system.omega,
            VERIFY_RTOL,
        );
        if defect > 1. {
            return Err(error(format!(
                "harmonic truncation at K={} exceeds tolerance (scaled defect {defect:e})",
                x.len() - 1
            )));
        }
        if !self.devices.nonlinear_inputs.is_empty() {
            for n in [self.system.n, verification_size(self.system.n)] {
                let states = synthesize_prefix(x, n, self.system.workers[0].core.init.len());
                for &j in &self.devices.nonlinear_inputs {
                    if x[1][j] != Z::default() && states.iter().all(|s| s[j] == states[0][j]) {
                        return Err(error(format!(
                            "HB retained AC rounds to a constant at nonlinear device input {j}"
                        )));
                    }
                }
            }
        }
        Ok(())
    }
}

struct NewtonSample {
    residual: Spectrum,
    jacobians: Vec<Jacobian>,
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

// Both collocation geometries solve in the same independent real Fourier coordinates.
trait HbNewton {
    type Gain: Copy;

    fn newton_sample(
        &self,
        x: &[Vec<Z>],
        amplitude: Self::Gain,
        mode: SampleMode,
    ) -> Result<NewtonSample>;
    fn product(&self, x: &[Vec<Z>], jacobians: &[Jacobian]) -> Spectrum;
    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()>;

    fn continue_drive(
        &self,
        x: Spectrum,
        blocks: &mut Blocks,
        gain: impl Fn(f64) -> Self::Gain,
    ) -> Result<Spectrum> {
        continue_from(x, "source amplitude", |seed, target| {
            self.newton(seed, gain(target), blocks)
        })
    }

    fn newton(
        &self,
        mut x: Spectrum,
        amplitude: Self::Gain,
        blocks: &mut Blocks,
    ) -> Result<Spectrum> {
        let mut guard = NewtonGuard::default();
        loop {
            let e = self.newton_sample(&x, amplitude, SampleMode::Newton)?;
            if e.converged {
                return Ok(x);
            }
            x = guard.fixed_frequency_step(e.residual, |guard, residual, reuse| {
                if !reuse {
                    self.factor(blocks, &e.jacobians)?;
                }
                let rhs = blocks.solve(residual);
                guard.begin(&rhs)?;
                blocks.linear_solves += 1;
                let dx = gmres_restarted(&rhs, 1e-14, 1e-10, NEWTON_RESTART, |v| {
                    blocks.solve(self.product(&unpack(v, x[0].len()), &e.jacobians))
                })
                .map_err(|e| guard.linear_failure(e))?;
                let dx = unpack(&dx, x[0].len());
                guard.backtrack(&x, &dx, |trial| {
                    let next = self.newton_sample(trial, amplitude, SampleMode::LineSearch)?;
                    Ok(blocks.solve(next.residual))
                })
            })?;
        }
    }
}

impl HbNewton for DrivenSystem {
    type Gain = f64;

    fn newton_sample(
        &self,
        x: &[Vec<Z>],
        amplitude: f64,
        mode: SampleMode,
    ) -> Result<NewtonSample> {
        let mut e = self.system.evaluate(x, amplitude, mode)?;
        let bin = self.system.drive_bin;
        let forced = self.forced_balance(&x[bin], amplitude, &mut e.residual[bin], 1e-11)?;
        let converged = mode == SampleMode::Newton
            && forced
            && scaled_peak(&e.residual, &e.scale, &e.roundoff, self.system.omega, 1e-11) <= 1.;
        Ok(NewtonSample {
            residual: e.residual,
            jacobians: e.jacobians,
            converged,
        })
    }

    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()> {
        self.system.factor(blocks, jacobians)
    }

    fn product(&self, x: &[Vec<Z>], jacobians: &[Jacobian]) -> Spectrum {
        self.system.product(x, jacobians)
    }
}

impl System {
    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()> {
        blocks.factor(self.workers.len(), jacobians, &self.waves, |h| {
            self.omega * h as f64
        })
    }
    fn product(&self, x: &[Vec<Z>], jacobians: &[Jacobian]) -> Spectrum {
        let states = synthesize_prefix(x, self.n, self.workers[0].core.init.len());
        let mut r = tangent_product(&states, jacobians, x.len() - 1, self.omega);
        self.add_spectral_terms(&mut r, x);
        r
    }
}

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
        for ((z, s), (f, q)) in block.iter().zip(scale).zip(roundoff) {
            let tolerance = rtol * s + f + h as f64 * omega * q;
            // f64::max otherwise discards NaN and could report convergence.
            if !z.is_finite() || !tolerance.is_finite() {
                return f64::INFINITY;
            }
            peak = peak.max(z.abs() / tolerance.max(f64::MIN_POSITIVE));
        }
    }
    peak
}

struct Blocks {
    linear_solves: usize,
    pattern: CscPattern,
    factors: Vec<ComplexGpLu>,
    probe: Option<auto::Probe>,
}

impl Blocks {
    fn new(g: &Matrix, count: usize) -> Result<Self> {
        Self::with_probe(g, count, None)
    }
    fn with_probe(g: &Matrix, count: usize, probe: Option<auto::Probe>) -> Result<Self> {
        let pattern = match probe {
            Some(probe) => probe.pattern(g)?,
            None => CscPattern::from_matrix(g)?.pattern,
        };
        let factors = (0..count)
            .map(|_| ComplexGpLu::analyze(&pattern))
            .collect::<Result<_>>()?;
        Ok(Self {
            pattern,
            factors,
            probe,
            linear_solves: 0,
        })
    }
    fn extend(&mut self, k: usize) -> Result<()> {
        while self.factors.len() <= k {
            self.factors.push(ComplexGpLu::analyze(&self.pattern)?);
        }
        Ok(())
    }

    // Diagonal blocks of the exact Jacobian: the zeroth Fourier coefficients
    // of dF/dx and dQ/dx, plus the exact linear wave terms at each frequency.
    fn factor(
        &mut self,
        workers: usize,
        jacobians: &[Jacobian],
        waves: &[Vec<WaveTerm>],
        omega: impl Fn(usize) -> f64 + Sync,
    ) -> Result<()> {
        let pattern = &self.pattern;
        let mut mean = Vec::with_capacity(pattern.row_idx.len());
        let circuit_dim = jacobians[0].0.dim();
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                if i >= circuit_dim || j >= circuit_dim {
                    mean.push((0., 0.));
                    continue;
                }
                let (mut g, mut c) = (0., 0.);
                for (jf, jq) in jacobians {
                    g += jf.get(i, j);
                    c += jq.get(i, j);
                }
                mean.push((g / jacobians.len() as f64, c / jacobians.len() as f64));
            }
        }
        parallel(&mut self.factors, workers, 1, |h, lu| {
            let mut a: Vec<_> = mean.iter().map(|&(g, c)| Z::new(g, omega(h) * c)).collect();
            for &(i, j, gain) in &waves[h] {
                let start = pattern.col_ptr[j];
                let slot = pattern.row_idx[start..pattern.col_ptr[j + 1]]
                    .binary_search(&i)
                    .map_err(|_| error("missing harmonic wave stamp slot"))?;
                a[start + slot] += gain;
            }
            if let (1, Some(probe)) = (h, self.probe) {
                a = probe.clamp(pattern, &a);
            }
            lu.factor(&a)
                .map_err(|e| error(format!("harmonic {h} preconditioner: {e}")))
        })?;
        Ok(())
    }

    fn solve(&self, mut rhs: Spectrum) -> Vec<f64> {
        let mut work = vec![Z::default(); self.pattern.n];
        for (lu, column) in self.factors.iter().zip(&mut rhs) {
            lu.solve(column, &mut work);
        }
        pack(&rhs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, NonlinearCapacitor};

    const F0: f64 = 1e6;
    const F2: f64 = F0 * std::f64::consts::SQRT_2;
    const LATTICE: QpLattice = QpLattice::Diamond { order: 1 };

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
            let factorizations = blocks.factors[0].stats().factor_calls;
            assert!(factorizations > 0 && factorizations < blocks.linear_solves as u64);
            for lu in &blocks.factors {
                assert_eq!(lu.stats().factor_calls, factorizations);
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
                flow: Vec::new(),
                charge: Vec::new(),
                jacobians: Vec::new(),
                scale: vec![vec![0.; state.len()]; k + 2],
                roundoff: vec![(0., 0.); state.len()],
            };
            batch.push(&circuit, &state, SampleMode::Verify, omega, &amplitudes)?;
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
            drive: vec![Z::new(0.1, -0.05)],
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
        let analytic = system.product(&v, &system.evaluate(&x, 1., SampleMode::Newton)?.jacobians);
        let displaced = |eps| -> Result<_> {
            let trial: Spectrum = x
                .iter()
                .zip(&v)
                .map(|(x, v)| vec![x[0] + v[0] * eps])
                .collect();
            Ok(system
                .evaluate(&trial, 1., SampleMode::LineSearch)?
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
