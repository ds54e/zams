//! Fourier projections of the accepted trajectory over its last complete period.
use crate::{measure::Signal, Result};
use std::f64::consts::TAU;
use zams_solve::{
    Circuit, Complex64 as Z, Config, DenseStep, Node, Quadratic, SimSnapshot, Simulator,
};

pub(super) const HELP: &str = "Analyze the final fundamental period of a .tran deck.
  .four FREQ V(node[,ref]) [I(branch) ...] selects frequencies and probes.
  --fundamental HZ --probe EXPR   Supply a frequency and probe in place of deck cards.
  --harmonics N                   Highest harmonic, 1 through 1024 (default 9).
  --noise-fmax, --noise-seed, --noise-flicker and --noise-scale configure transient noise as in sim.
four integrates each dense step with Hermite quadrature. fft samples dense output on a
uniform grid and applies a radix-2 FFT. Magnitudes are peak amplitudes, DC is signed,
and phases use a cosine reference at the beginning of the window. THD is a percentage.";
pub(super) const DEFAULT_HARMONICS: usize = 9;

pub(crate) fn covers_period(start: f64, stop: f64, period: f64) -> bool {
    // Each timestamp can round by half an ULP before subtraction. At a
    // large offset their combined error can dwarf the period's own ULP.
    let scale = start.abs().max(stop.abs());
    let tolerance = (8. * f64::EPSILON * period).max(scale - scale.next_down());
    period.is_finite() && stop > start && period - (stop - start) <= tolerance
}

pub(super) struct Request {
    hz: f64,
    signal: Signal,
}
impl Request {
    pub fn new(
        hz: f64,
        probe: &str,
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
    ) -> Result<Self> {
        if !hz.is_finite() || hz <= 0. {
            return Err(".four fundamental must be positive and finite".into());
        }
        Ok(Self {
            hz,
            signal: Signal::parse(&probe.to_ascii_lowercase(), "tran", &node, &branch)?,
        })
    }
}

enum Projection {
    Hermite(Vec<Z>),
    Fft { samples: Vec<Z>, length: usize },
}

pub(super) struct Reading {
    label: String,
    hz: f64,
    start: f64,
    period: f64,
    harmonics: usize,
    nodes: (Node, Node),
    offset: Option<f64>,
    excursion: f64,
    projection: Projection,
}
impl Reading {
    pub fn start(
        request: &Request,
        harmonics: usize,
        fft: bool,
        deck: &crate::deck::LoadedDeck,
        stop: f64,
        circuit: &Circuit,
        config: &mut Config,
    ) -> Result<Self> {
        if !(1..=1024).contains(&harmonics) {
            return Err("--harmonics requires an integer from 1 through 1024".into());
        }
        let available = deck.tran_start;
        let period = request.hz.recip();
        if !covers_period(available, stop, period) {
            return Err(
                ".four requires a complete fundamental period in the transient window".into(),
            );
        }
        let start = (stop - period).max(available);
        // Some integration methods supply linear dense interpolation. At 256
        // intervals per cycle even its sinc-squared amplitude droop is < 0.01%.
        let source_hz = circuit.max_source_frequency();
        let max_step = (period / harmonics as f64).min(source_hz.recip()) / 256.;
        if max_step < config.min_step || stop - max_step == stop {
            return Err("unrepresentable .four time resolution".into());
        }
        config.max_step = config.max_step.min(max_step);
        // Exclude the duplicate right endpoint. Oversampling resolves waveform
        // shape between solver endpoints and keeps reported bins below Nyquist.
        let projection = if fft {
            let count = grid_length(
                circuit,
                harmonics,
                request.hz,
                period,
                stop,
                config.noise_fmax,
            )?;
            let mut samples = Vec::new();
            samples
                .try_reserve_exact(count)
                .map_err(|_| "FFT grid is too large")?;
            Projection::Fft {
                samples,
                length: count,
            }
        } else {
            Projection::Hermite(vec![Z::default(); harmonics + 1])
        };
        let mut signal = request.signal.clone();
        signal.bind_names(deck)?;
        Ok(Self {
            label: signal.display_label(deck),
            hz: request.hz,
            start,
            period: stop - start,
            harmonics,
            nodes: signal.nodes(circuit)?,
            offset: None,
            excursion: 0.,
            projection,
        })
    }

    pub fn check_restart(&self, time: f64) -> Result<()> {
        if time > self.start {
            return Err("checkpoint starts inside the requested Fourier window".into());
        }
        Ok(())
    }

    pub fn observe(&mut self, step: &DenseStep) {
        let left = step.start.max(self.start);
        if left >= step.end {
            return;
        }
        let h = step.end - step.start;
        let u = (left - step.start) / h;
        let (p, n) = self.nodes;
        let signal = |x| step.node_at(p, x) - step.node_at(n, x);
        // A constant has zero projection at every nonzero integral harmonic.
        // Center first so a large DC bias cannot leak through the quadrature.
        let offset = *self.offset.get_or_insert_with(|| signal(u));
        for u in [u, step.middle.max(u), 1.] {
            self.excursion = self.excursion.max((signal(u) - offset).abs());
        }
        match &mut self.projection {
            Projection::Hermite(bins) => {
                let poly = Quadratic::through(
                    signal(0.) - offset,
                    signal(step.middle) - offset,
                    signal(1.) - offset,
                    step.middle,
                );
                let (y0, y1) = (signal(u) - offset, signal(1.) - offset);
                let width = (step.end - left) / self.period;
                let phase = (left - self.start) / self.period;
                // Slopes of the dense polynomial times the clipped interval length.
                let dy0 = (1. - u) * (2. * poly.a * u + poly.b);
                let dy1 = (1. - u) * (2. * poly.a + poly.b);
                let left_root = unit(-TAU * phase);
                let right_root = unit(-TAU * ((step.end - self.start) / self.period));
                let mut l = Z::new(1., 0.);
                let mut r = l;
                for (k, bin) in bins.iter_mut().enumerate() {
                    // Integral of the cubic Hermite interpolant of y exp(-i wt).
                    // The product rule includes the phase derivative at both ends.
                    let angle = TAU * k as f64 * width;
                    let a = Z::new(0.5 * y0 + dy0 / 12., -angle * y0 / 12.);
                    let b = Z::new(0.5 * y1 - dy1 / 12., angle * y1 / 12.);
                    *bin += (l * a + r * b) * width;
                    l = l * left_root;
                    r = r * right_root;
                }
            }
            Projection::Fft { samples, length } => {
                while samples.len() < *length {
                    let fraction = samples.len() as f64 / *length as f64;
                    let t = self.period.mul_add(fraction, self.start);
                    // The next interval owns its left endpoint. At a jump
                    // this selects the right limit for a coincident FFT bin.
                    if t >= step.end {
                        break;
                    }
                    samples.push(Z::new(signal((t - step.start) / h) - offset, 0.));
                }
            }
        }
    }

    pub fn finish(self, sim: &mut Simulator, initial: &SimSnapshot) -> Result<Spectrum> {
        let mut bins = match self.projection {
            Projection::Hermite(bins) => bins,
            Projection::Fft {
                mut samples,
                length,
            } => {
                if length != samples.len() {
                    return Err("incomplete FFT window".into());
                }
                fft(&mut samples);
                samples.truncate(self.harmonics + 1);
                for z in &mut samples {
                    *z = *z * (1. / length as f64);
                }
                samples
            }
        };
        bins[0].re += self.offset.ok_or("empty Fourier window")?;
        for z in &mut bins[1..] {
            *z = *z * 2.;
        }
        // At high dynamic range, interpolation error from even one restart step
        // can exceed the fundamental. Confirm it with a projection at solved,
        // uniformly spaced phases on an independent replay of this run.
        // A new sampling mesh can change the bias at which stochastic
        // sources were frozen. Use the observed trajectory for noisy runs.
        if sim.config.noise_fmax.is_none()
            && self.excursion > 0.
            && bins[1].abs() <= 1e-6 * self.excursion
        {
            let count = grid_length(
                &sim.circuit,
                self.harmonics,
                self.hz,
                self.period,
                sim.time,
                None,
            )?;
            let end = sim.snapshot()?;
            sim.restore(initial)?;
            let result = sampled_fundamental(sim, self.start, self.period, self.nodes, count);
            sim.restore(&end)?;
            bins[1] = result?;
        }
        Spectrum::from_bins(self.label, self.hz, bins, self.excursion)
    }
}

fn grid_length(
    circuit: &Circuit,
    harmonics: usize,
    hz: f64,
    period: f64,
    stop: f64,
    noise_fmax: Option<f64>,
) -> Result<usize> {
    // A 2^24-point complex buffer occupies 256 MiB. Check the size before
    // allocation even on systems that overcommit virtual memory.
    const MAX_SAMPLES: usize = 1 << 24;
    let source_hz = circuit.max_source_frequency();
    // Keep known source tones below Nyquist, including tones outside
    // the reported band that would otherwise fold into a requested bin.
    let count_for = |n: f64| -> Result<usize> {
        if !n.is_finite() || n >= usize::MAX as f64 {
            return Err("FFT grid is too large".into());
        }
        Ok(n.ceil() as usize)
    };
    let nyquist = count_for(2. * (source_hz / hz))?;
    // Resolve narrow PWL segments and pulse edges even when both
    // adjacent points on the original sampling grid would miss them.
    let mut interval = circuit.min_source_interval();
    if let Some(fmax) = noise_fmax {
        interval = interval.min(0.5 / fmax);
    }
    let edges = count_for(8. * (period / interval))?;
    let count = (256 * harmonics)
        .max(edges)
        .max(nyquist.checked_add(1).ok_or("FFT grid is too large")?)
        .checked_next_power_of_two()
        .ok_or("FFT grid is too large")?;
    if count > MAX_SAMPLES {
        return Err(format!("FFT grid is too large: {count} points (limit {MAX_SAMPLES})").into());
    }
    if stop - period / count as f64 == stop {
        return Err("unrepresentable FFT sample interval".into());
    }
    Ok(count)
}

fn sampled_fundamental(
    sim: &mut Simulator,
    start: f64,
    period: f64,
    (p, n): (Node, Node),
    count: usize,
) -> Result<Z> {
    sim.advance(start)?;
    let offset = sim.voltage(p) - sim.voltage(n);
    let mut bin = Z::default();
    let mut compensation = Z::default();
    for i in 1..count {
        let phase = i as f64 / count as f64;
        sim.advance(period.mul_add(phase, start))?;
        let term = unit(-TAU * phase) * (sim.voltage(p) - sim.voltage(n) - offset);
        let corrected = term - compensation;
        let next = bin + corrected;
        compensation = (next - bin) - corrected;
        bin = next;
    }
    Ok(bin * (2. / count as f64))
}

pub(super) struct Spectrum {
    pub label: String,
    pub hz: f64,
    pub thd: f64,
    bins: Vec<Z>,
}
impl Spectrum {
    pub(crate) fn from_bins(label: String, hz: f64, bins: Vec<Z>, excursion: f64) -> Result<Self> {
        let fundamental = bins[1].abs();
        let distortion = bins[2..].iter().fold(0_f64, |norm, z| norm.hypot(z.abs()));
        // Roundoff in the centered projection scales with AC excursion, not DC.
        // Finite fundamentals above that floor can legitimately give very large THD.
        if fundamental <= 64. * f64::EPSILON * excursion {
            return Err(format!(
                "undefined THD for {} at {} Hz: zero fundamental or below numerical resolution",
                label, hz
            )
            .into());
        }
        let thd = (distortion / fundamental) * 100.;
        if !thd.is_finite() || bins.iter().any(|z| !z.abs().is_finite()) {
            return Err("non-finite Fourier result".into());
        }
        Ok(Spectrum {
            label,
            hz,
            thd,
            bins,
        })
    }
    pub fn harmonics(&self) -> impl Iterator<Item = (usize, f64, f64, f64)> + '_ {
        self.bins.iter().enumerate().map(|(k, z)| {
            let (amplitude, phase) = if k == 0 {
                (z.re, 0.)
            } else {
                (z.abs(), z.im.atan2(z.re).to_degrees())
            };
            (k, k as f64 * self.hz, amplitude, phase)
        })
    }
}

fn unit(angle: f64) -> Z {
    let (s, c) = angle.sin_cos();
    Z::new(c, s)
}

// In-place decimation in time. The input contains one uniformly sampled period.
pub(crate) fn fft(x: &mut [Z]) {
    let n = x.len();
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - n.ilog2());
        if i < j {
            x.swap(i, j);
        }
    }
    let mut width = 2;
    while width <= n {
        let angle = -TAU / width as f64;
        for block in x.chunks_exact_mut(width) {
            let (left, right) = block.split_at_mut(width / 2);
            for (k, (a, b)) in left.iter_mut().zip(right).enumerate() {
                // Reduce around the nearest quarter turn before converting
                // to radians. Axis twiddles are exact even at the largest N.
                let quadrant = (k + width / 8) / (width / 4).max(1);
                let w = unit(angle * (k as f64 - (quadrant * (width / 4)) as f64));
                let w = match quadrant {
                    0 => w,
                    1 => Z::new(w.im, -w.re),
                    _ => Z::new(-w.re, -w.im),
                };
                let t = w * *b;
                *b = *a - t;
                *a += t;
            }
        }
        width *= 2;
    }
}

#[test]
fn thd_resolution_tracks_centered_excursion() {
    let floor = 64. * f64::EPSILON * 2.;
    for dc in [0., 1e6] {
        let spectrum = |fundamental, harmonics| {
            let mut bins = vec![Z::new(dc, 0.), Z::new(fundamental, 0.)];
            if harmonics == 2 {
                bins.push(Z::new(0., 1.));
            }
            Spectrum::from_bins("v(out)".into(), 1., bins, 2.)
        };
        for n in [1, 2] {
            let err = spectrum(floor, n).err().unwrap();
            assert!(err.to_string().contains("undefined THD"));
            let above = f64::from_bits(floor.to_bits() + 1);
            let expected = if n == 1 { 0. } else { (1. / above) * 100. };
            assert_eq!(spectrum(above, n).unwrap().thd, expected);
        }
    }
}
