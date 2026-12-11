//! Forced single-tone alternating frequency/time harmonic balance for F + dQ/dt = 0.
use super::{is_fatal_osdi_error, Circuit, DcTerms, LineHistory, Source, GROUND};
use crate::floquet::gmres;
use crate::linear::{parallel, Backend, Matrix};
use crate::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
use crate::{error, Complex64 as Z, Config, Result, Simulator};
use std::{f64::consts::TAU, sync::Arc};

#[path = "hb/pac.rs"]
mod pac;
#[path = "hb/pnoise.rs"]
mod pnoise;
#[path = "hb/stability.rs"]
mod stability;
pub use pnoise::HbNoisePoint;

type WaveTerm = (usize, usize, Z);
type Spectrum = Vec<Vec<Z>>;
type Jacobian = (Matrix, Matrix);

/// Normalized Fourier series, referred to the independent sources' time origin.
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
fn fft(x: &mut [Z], synthesis: bool) {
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

fn synthesize(x: &[Vec<Z>], n: usize) -> Vec<Vec<f64>> {
    let mut samples = vec![vec![0.; x[0].len()]; n];
    let mut bins = vec![Z::default(); n];
    for row in 0..x[0].len() {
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
    let mut residual = vec![vec![Z::default(); flow[0].len()]; highest + 1];
    for row in 0..flow[0].len() {
        let mut f: Vec<_> = flow.iter().map(|s| Z::new(s[row], 0.)).collect();
        // A constant charge has exactly zero time derivative.
        let q0 = charge[0][row];
        let mut q: Vec<_> = charge.iter().map(|s| Z::new(s[row] - q0, 0.)).collect();
        fft(&mut f, false);
        fft(&mut q, false);
        for (h, r) in residual.iter_mut().enumerate() {
            r[row] = f[h] + Z::new(0., omega * h as f64) * q[h];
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

struct System {
    circuit: Circuit,
    n: usize,
    omega: f64,
    dc_drive: Vec<f64>,
    drive: Vec<Z>,
    // Additional wave-equation terms beyond the instantaneous MNA stamps.
    waves: Vec<Vec<WaveTerm>>,
}

fn collocation_size(k: usize) -> usize {
    (4 * k).next_power_of_two().max(16)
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

    fn hb_forcing(&self, f0: f64, k: usize) -> Result<(Vec<f64>, Vec<Z>)> {
        if !(f0.is_finite() && f0 > 0. && (1..=31).contains(&k)) {
            return Err(error(
                "harmonic balance requires finite f0 > 0 and 1 <= K <= 31",
            ));
        }
        if !(TAU * f0 * (verification_size(collocation_size(k)) / 2) as f64).is_finite() {
            return Err(error("harmonic balance frequency grid overflow"));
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
        let mut bias = Vec::new();
        let mut drive = vec![Z::default(); self.core.init.len()];
        for (p, n, source) in &self.core.sources {
            let (dc, tone) = match source {
                Source::Dc(v) => (*v, Z::default()),
                Source::Analytic(w) => w.hb_tone(f0)?,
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
                    drive[row.0] += tone * sign;
                }
            }
        }
        if drive.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite harmonic drive"));
        }
        if drive.iter().all(|z| *z == Z::default()) {
            return Err(error(
                "harmonic balance requires nonzero forcing; autonomous circuits are unsupported",
            ));
        }
        Ok((bias, drive))
    }

    /// Solve a deterministic periodic circuit driven by DC and one sinusoidal
    /// frequency (Hz). K is the highest positive harmonic, in 1..=31.
    /// Verify through Nyquist on a denser time grid. Each retained harmonic
    /// uses its own equation scale. Omitted harmonics are measured relative
    /// to the row's largest retained AC scale, with relative tolerance 1e-6.
    pub fn harmonic_balance(&self, f0: f64, k: usize) -> Result<HarmonicBalance> {
        self.solve_hb(f0, k, self.hb_transient_control)
    }

    fn solve_hb(&self, f0: f64, k: usize, unsupported: Option<&str>) -> Result<HarmonicBalance> {
        if let Some(control) = unsupported {
            return Err(error(format!(
                "harmonic balance does not support {control}"
            )));
        }
        let (bias, drive) = self.hb_forcing(f0, k)?;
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
        // Apply independent DC currents directly to bin zero. Adding opposite
        // large sources to every time sample would round away small AC flows.
        let mut dc_drive = vec![0.; dc.len()];
        for (p, n, source) in &mut Arc::make_mut(&mut circuit.core).sources {
            let value = source.value(0.);
            *source = Source::Dc(0.);
            for (node, sign) in [(*p, 1.), (*n, -1.)] {
                let row = self.residual_row(node);
                if row != GROUND {
                    dc_drive[row.0] += sign * value;
                }
            }
        }
        let waves = (0..=k)
            .map(|h| self.hb_wave_terms(h as f64 * f0))
            .collect::<Result<_>>()?;
        circuit.hb_instantaneous();
        let n = collocation_size(k);
        let system = System {
            circuit,
            n,
            omega: TAU * f0,
            dc_drive,
            drive,
            waves,
        };
        let jacobian = system.circuit.transient_jacobians(0., &dc)?;
        let mut x = vec![vec![Z::default(); dc.len()]; k + 1];
        for (v, dc) in x[0].iter_mut().zip(dc) {
            v.re = dc;
        }
        if system.circuit.traits().nonlinear() {
            let mut blocks = Blocks::new(&jacobian.0, k)?;
            x = system.continue_drive(x, &mut blocks)?;
        } else {
            // In a linear circuit each harmonic is independent. Solve the
            // forced block directly, even when the AC swing is below a DC ulp.
            x[1] = system.linear_fundamental(&jacobian)?;
        }
        system.verify(&x)?;
        Ok(HarmonicBalance {
            frequency_hz: f0,
            harmonics: x,
            fft_size: n,
        })
    }
}

impl System {
    fn linear_fundamental(&self, jacobian: &Jacobian) -> Result<Vec<Z>> {
        let (g, c) = jacobian;
        let mut blocks = Blocks::new(g, 1)?;
        blocks.factor(self, std::slice::from_ref(jacobian))?;
        let mut tone = self.drive.clone();
        let mut work = vec![Z::default(); tone.len()];
        blocks.factors[1].solve(&mut tone, &mut work);

        // Check (G + jwC + waves) X1 = drive using the fundamental alone.
        // The sampled waveform's DC roundoff floor can exceed the entire RHS.
        let mut residual = self.drive.clone();
        let mut scale: Vec<_> = self.drive.iter().map(|v| v.abs()).collect();
        let mut stamp = |i: usize, j: usize, gain: Z| {
            let term = gain * tone[j];
            residual[i] -= term;
            scale[i] += term.abs();
        };
        for i in 0..tone.len() {
            for &(j, gain) in g.row(i) {
                stamp(i, j, Z::new(gain, 0.));
            }
            for &(j, cap) in c.row(i) {
                stamp(i, j, Z::new(0., self.omega * cap));
            }
        }
        for &(i, j, gain) in &self.waves[1] {
            stamp(i, j, gain);
        }
        self.add_branch_magnitudes(&tone, &mut scale);
        if residual
            .iter()
            .zip(scale)
            .any(|(r, s)| !r.is_finite() || !s.is_finite() || r.abs() > 1e-11 * s)
        {
            return Err(error("linear HB fundamental exceeds residual tolerance"));
        }
        Ok(tone)
    }

    fn continue_drive(&self, mut x: Spectrum, blocks: &mut Blocks) -> Result<Spectrum> {
        let mut amplitude = 0.;
        let mut step: f64 = 0.25;
        while amplitude < 1. {
            let target = (amplitude + step).min(1.);
            match self.newton(x.clone(), target, blocks) {
                Ok(solution) => {
                    x = solution;
                    amplitude = target;
                    step *= 2.;
                }
                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                Err(_) if step > 1. / 1024. => step *= 0.5,
                Err(e) => {
                    return Err(error(format!(
                        "harmonic balance failed at source amplitude {target}: {e}"
                    )))
                }
            }
        }
        Ok(x)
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
        if !self.guards.is_empty() {
            return Err(error("harmonic balance does not support guards"));
        }
        self.circuit
            .solve_hb(f0, k, self.config.hb_unsupported_control())
    }
}

#[derive(Clone, Copy, PartialEq)]
enum SampleMode {
    Newton,
    LineSearch,
    Verify,
}

struct Evaluation {
    residual: Spectrum,
    // Equation scales indexed by harmonic, with one extra block for the tail.
    scale: Vec<Vec<f64>>,
    jacobians: Vec<Jacobian>,
    roundoff: Vec<(f64, f64)>,
}

impl System {
    // Matched port and load conductances can cancel in the assembled matrix.
    // Their individual currents still set the roundoff scale for this harmonic.
    fn add_branch_magnitudes(&self, block: &[Z], scale: &mut [f64]) {
        let voltage = |node: super::Node| block.get(node.0).copied().unwrap_or_default();
        for &(p, n, c, d, g) in &self.circuit.core.linear_branches {
            let magnitude = ((voltage(c) - voltage(d)) * g).abs();
            for row in [p, n].map(|n| self.circuit.residual_row(n)) {
                if row != GROUND {
                    scale[row.0] += magnitude;
                }
            }
        }
    }

    fn add_waves(&self, r: &mut [Vec<Z>], x: &[Vec<Z>]) {
        for ((block, state), terms) in r.iter_mut().zip(x).zip(&self.waves) {
            for &(i, j, gain) in terms {
                block[i] += gain * state[j];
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
        let mut flow = Vec::with_capacity(n);
        let mut charge = Vec::with_capacity(n);
        let dim = self.drive.len();
        let mut scale = vec![vec![0_f64; dim]; x.len() + 1];
        scale[0] = self.dc_drive.iter().map(|v| v.abs()).collect();
        for (s, &tone) in scale[1].iter_mut().zip(&self.drive) {
            *s = (tone * amplitude).abs();
        }
        let mut jacobians = Vec::new();
        let mut roundoff = vec![(0_f64, 0_f64); dim];
        if mode != SampleMode::LineSearch {
            for (block, harmonic_scale) in x[1..].iter().zip(&mut scale[1..]) {
                self.add_branch_magnitudes(block, harmonic_scale);
                for (floor, &s) in roundoff.iter_mut().zip(harmonic_scale.iter()) {
                    floor.0 += 16. * f64::EPSILON * s;
                }
            }
        }
        let ac_magnitudes: Vec<Vec<f64>> = x[1..]
            .iter()
            .map(|block| block.iter().map(|z| z.abs()).collect())
            .collect();
        for s in synthesize(x, n) {
            let (f, magnitudes, _) = self
                .circuit
                .terminal_balance(0., &s, DcTerms::CLEAN, true)?;
            for (peak, value) in scale[0].iter_mut().zip(magnitudes) {
                *peak = peak.max(value);
            }
            flow.push(f);
            charge.push(self.circuit.charges(&s)?);
            if mode != SampleMode::LineSearch {
                let (g, c) = self.circuit.transient_jacobians(0., &s)?;
                for (i, (f_floor, q_floor)) in roundoff.iter_mut().enumerate() {
                    let magnitude = |row: &[(usize, f64)], state: &[f64]| {
                        row.iter().map(|&(j, v)| (v * state[j]).abs()).sum::<f64>()
                    };
                    *f_floor = f_floor.max(16. * f64::EPSILON * magnitude(g.row(i), &s));
                    *q_floor = q_floor.max(16. * f64::EPSILON * magnitude(c.row(i), &s));
                    // Estimate the terminal currents due to this Fourier
                    // coefficient alone, before cancellation in the KCL row.
                    for (index, block) in ac_magnitudes.iter().enumerate() {
                        let h = index + 1;
                        let current = magnitude(g.row(i), block)
                            + self.omega * h as f64 * magnitude(c.row(i), block);
                        scale[h][i] = scale[h][i].max(current);
                    }
                }
                if mode == SampleMode::Newton {
                    jacobians.push((g, c));
                }
            }
        }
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
        let mut residual = balance(&flow, &charge, highest, self.omega);
        self.add_waves(&mut residual, x);
        for (r, &dc) in residual[0].iter_mut().zip(&self.dc_drive) {
            r.re -= dc;
        }
        for (r, &tone) in residual[1].iter_mut().zip(&self.drive) {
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
        Ok(Evaluation {
            residual,
            scale,
            jacobians,
            roundoff,
        })
    }

    fn product(&self, x: &[Vec<Z>], jacobians: &[Jacobian]) -> Spectrum {
        let (f, q): (Vec<_>, Vec<_>) = synthesize(x, self.n)
            .iter()
            .zip(jacobians)
            .map(|(v, (g, c))| (g.product(v), c.product(v)))
            .unzip();
        let mut r = balance(&f, &q, x.len() - 1, self.omega);
        self.add_waves(&mut r, x);
        r
    }

    fn newton(&self, mut x: Spectrum, amplitude: f64, blocks: &mut Blocks) -> Result<Spectrum> {
        for _ in 0..32 {
            let e = self.evaluate(&x, amplitude, SampleMode::Newton)?;
            if scaled_peak(&e.residual, &e.scale, &e.roundoff, self.omega, 1e-11) <= 1. {
                return Ok(x);
            }
            blocks.factor(self, &e.jacobians)?;
            let rhs = blocks.solve(e.residual);
            // A step can excite a previously zero row or harmonic. Measure
            // progress in the same preconditioned coordinates as GMRES,
            // keeping its factors fixed across trials of this Newton step.
            let norm = |v: &[f64]| v.iter().fold(0_f64, |r, &a| r.hypot(a));
            let before = norm(&rhs);
            let dx = gmres(&rhs, 1e-14, |v| {
                blocks.solve(self.product(&unpack(v, self.drive.len()), &e.jacobians))
            })?;
            let dx = unpack(&dx, self.drive.len());
            let mut damping = 1.;
            x = loop {
                let trial: Spectrum = x
                    .iter()
                    .zip(&dx)
                    .map(|(a, d)| a.iter().zip(d).map(|(&a, &d)| a - d * damping).collect())
                    .collect();
                match self.evaluate(&trial, amplitude, SampleMode::LineSearch) {
                    Ok(next) => {
                        if norm(&blocks.solve(next.residual)) < before {
                            break trial;
                        }
                    }
                    Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                    _ => (),
                }
                damping *= 0.5;
                if damping < 1. / 1024. {
                    return Err(error("harmonic Newton line search failed"));
                }
            };
        }
        Err(error("harmonic Newton iteration limit"))
    }

    // Reconstruct the retained series on a finer grid, including the points
    // between the original mesh and its half-step shift. Inspect all bins so
    // short conduction pulses cannot fold solely into the retained band.
    fn verify(&self, x: &[Vec<Z>]) -> Result<()> {
        let e = self.evaluate(x, 1., SampleMode::Verify)?;
        let defect = scaled_peak(&e.residual, &e.scale, &e.roundoff, self.omega, 1e-6);
        if defect > 1. {
            return Err(error(format!(
                "harmonic truncation at K={} exceeds tolerance (scaled defect {defect:e})",
                x.len() - 1
            )));
        }
        Ok(())
    }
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
            peak = peak.max(z.abs() / tolerance.max(f64::MIN_POSITIVE));
        }
    }
    peak
}

struct Blocks {
    pattern: CscPattern,
    factors: Vec<ComplexGpLu>,
}

impl Blocks {
    fn new(g: &Matrix, k: usize) -> Result<Self> {
        let pattern = CscPattern::from_matrix(g)?.pattern;
        let factors = (0..=k)
            .map(|_| ComplexGpLu::analyze(&pattern))
            .collect::<Result<_>>()?;
        Ok(Self { pattern, factors })
    }
    // Diagonal blocks of the exact Jacobian: the zeroth Fourier coefficients
    // of dF/dx and dQ/dx, plus the exact linear wave terms at each frequency.
    fn factor(&mut self, system: &System, jacobians: &[Jacobian]) -> Result<()> {
        let pattern = &self.pattern;
        let mut mean = Vec::with_capacity(pattern.row_idx.len());
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                let (mut g, mut c) = (0., 0.);
                for (jf, jq) in jacobians {
                    g += jf.get(i, j);
                    c += jq.get(i, j);
                }
                mean.push((g / jacobians.len() as f64, c / jacobians.len() as f64));
            }
        }
        let workers = system.circuit.workspace.lock().unwrap().workers;
        parallel(&mut self.factors, workers, 1, |h, lu| {
            let mut a: Vec<_> = mean
                .iter()
                .map(|&(g, c)| Z::new(g, (system.omega * h as f64) * c))
                .collect();
            for &(i, j, gain) in &system.waves[h] {
                let start = pattern.col_ptr[j];
                let slot = pattern.row_idx[start..pattern.col_ptr[j + 1]]
                    .binary_search(&i)
                    .map_err(|_| error("missing harmonic wave stamp slot"))?;
                a[start + slot] += gain;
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

    #[test]
    fn spectral_tangent_matches_directional_derivative_of_charge_and_flow() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let p = builder.node("p");
        builder.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 0.5, 1.5));
        builder.diode(p, GROUND, 0.1, 0.3);
        let system = System {
            circuit: builder.build()?,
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
