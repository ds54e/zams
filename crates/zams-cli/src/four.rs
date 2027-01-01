//! Fourier projections of the accepted trajectory over its last complete period.
use crate::probe_core::{dense_difference, voltage_difference, Signal};
use crate::Result;
use std::{f64::consts::TAU, io::Write};
use zams_solve::{
    detmath, Circuit, Complex64 as Z, Config, DenseStep, Node, Quadratic, SimSnapshot, Simulator,
};

pub(super) const HELP: &str = "Analyze the final fundamental period of a .tran deck.
  .four FREQ V(node[,ref]) [I(branch) ...] selects frequencies and probes.
  FREQ must be positive and finite. One full period must fit between tstart and tstop.
  --fundamental HZ --probe EXPR   Supply a frequency and probe in place of deck cards.
  --harmonics N                   Highest harmonic, 1 through 1024 (default 9).
  --strict-dc-float               Require a conductive DC reference at netlist startup.
  --noise-fmax, --noise-fmin, --noise-seed, --noise-flicker and --noise-scale configure transient noise as in sim.
four integrates each dense step with Hermite quadrature. fft samples dense output on a
uniform grid and applies a radix-2 FFT. Magnitudes are peak amplitudes, DC is signed,
and phases use a cosine reference at the beginning of the window. THD is a percentage.";
pub(super) const DEFAULT_HARMONICS: usize = 9;
const MAX_HARMONICS: usize = 1024;

/// ngspice counts DC as one frequency. The projection takes the highest index.
pub(crate) fn control_harmonics(value: &str) -> Result<usize> {
    value
        .trim_matches(['\'', '"'])
        .parse::<usize>()
        .ok()
        .filter(|&n| (2..=MAX_HARMONICS + 1).contains(&n))
        .map(|n| n - 1)
        .ok_or_else(|| {
            format!(
                "nfreqs requires an integer from 2 through {}",
                MAX_HARMONICS + 1
            )
            .into()
        })
}

// A 2^24-point complex buffer occupies 256 MiB. Check the size before
// allocation even on systems that overcommit virtual memory.
pub(crate) const MAX_FFT_SAMPLES: usize = 1 << 24;

pub(crate) fn fundamental_period(hz: f64, name: &str) -> Result<f64> {
    if !hz.is_finite() || hz <= 0. {
        return Err(format!("{name} must be positive and finite (got {hz} Hz)").into());
    }
    let period = hz.recip();
    if !period.is_finite() {
        return Err(format!("{name} of {hz:e} Hz has an unrepresentable period").into());
    }
    Ok(period)
}

pub(crate) fn covers_period(start: f64, stop: f64, period: f64) -> bool {
    let span = stop - start;
    if !span.is_finite() || span <= 0. || !period.is_finite() || period <= 0. {
        return false;
    }
    // Each timestamp can round by half an ULP before subtraction. At a
    // large offset their combined error can dwarf the period's own ULP.
    // Require at least half the significand bits of relative precision
    // so a coarse timestamp cannot hide a significant part of a cycle.
    let scale = start.abs().max(stop.abs());
    let tolerance = (8. * f64::EPSILON * period)
        .max(scale - scale.next_down())
        .min(f64::EPSILON.sqrt() * period);
    period - span <= tolerance
}

#[derive(PartialEq)]
pub(super) struct Request {
    hz: f64,
    period: f64,
    signal: Signal,
    pub origin: Option<zams_solve::SourceLine>,
}
impl Request {
    pub fn new(
        hz: f64,
        probe: &str,
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
    ) -> Result<Self> {
        Ok(Self {
            hz,
            period: fundamental_period(hz, ".four fundamental")?,
            origin: None,
            signal: Signal::parse(&probe.to_ascii_lowercase(), "tran", &node, &branch)?,
        })
    }

    pub fn resolve(
        &self,
        deck: &crate::deck::LoadedDeck,
        circuit: &Circuit,
    ) -> Result<(Signal, (Node, Node))> {
        let mut signal = self.signal.clone();
        signal.bind_names(deck)?;
        let nodes = signal.nodes(circuit)?;
        Ok((signal, nodes))
    }

    fn check_harmonics(&self, harmonics: usize) -> Result<()> {
        if !(1..=MAX_HARMONICS).contains(&harmonics) {
            return Err("--harmonics requires an integer from 1 through 1024".into());
        }
        if !(self.hz * harmonics as f64).is_finite() {
            return Err(crate::front::located_at(
                self.origin.as_ref(),
                "non-finite harmonic frequency",
            )
            .into());
        }
        Ok(())
    }

    fn resolution(
        &self,
        harmonics: usize,
        source_hz: f64,
        stop: f64,
        min_step: f64,
    ) -> Result<f64> {
        // At 256 intervals per cycle even linear interpolation has
        // less than 0.01% sinc-squared amplitude droop.
        let step = (self.period / harmonics as f64).min(source_hz.recip()) / 256.;
        if step < min_step || stop - step == stop {
            return Err(crate::front::located_at(
                self.origin.as_ref(),
                "unrepresentable .four time resolution",
            )
            .into());
        }
        Ok(step)
    }

    fn window_start(&self, available: f64, stop: f64) -> Result<f64> {
        if !covers_period(available, stop, self.period) {
            return Err(format!(
                ".four requires a complete fundamental period ({:e} s at {} Hz), \
                 but the transient span is {:e} s (tstart {available:e} s, tstop {stop:e} s)",
                self.period,
                self.hz,
                stop - available
            )
            .into());
        }
        Ok((stop - self.period).max(available))
    }

    pub(super) fn bind(
        &self,
        deck: &crate::deck::LoadedDeck,
        circuit: &Circuit,
        stop: f64,
    ) -> Result<(f64, String, (Node, Node))> {
        let at_card = |e| crate::front::located_at(self.origin.as_ref(), e);
        let start = self.window_start(deck.tran_start, stop).map_err(at_card)?;
        let (signal, nodes) = self.resolve(deck, circuit).map_err(at_card)?;
        Ok((start, signal.display_label(deck), nodes))
    }
}

#[derive(Default)]
struct Compensated {
    sum: Z,
    correction: Z,
}

impl Compensated {
    fn add(&mut self, term: Z) {
        let corrected = term - self.correction;
        let next = self.sum + corrected;
        self.correction = (next - self.sum) - corrected;
        self.sum = next;
    }
}

enum Projection {
    Hermite(Vec<Z>),
    Fft { samples: Vec<Z>, length: usize },
}

// A frequency computed after the solve can select any final period. Keep
// just the requested signal's dense polynomial on each committed interval.
pub(super) struct Trace {
    label: String,
    nodes: (Node, Node),
    segments: Vec<([f64; 3], [f64; 3])>,
}

impl Trace {
    pub const SAMPLES_PER_STEP: usize = 6;

    pub fn bind(probe: &str, deck: &crate::deck::LoadedDeck, circuit: &Circuit) -> Result<Self> {
        let mut signal = Signal::parse(
            probe,
            "tran",
            &str::to_ascii_lowercase,
            &str::to_ascii_lowercase,
        )?;
        signal.bind_names(deck)?;
        Ok(Self {
            label: signal.display_label(deck),
            nodes: signal.nodes(circuit)?,
            segments: Vec::new(),
        })
    }

    pub fn observe(&mut self, step: &DenseStep) {
        self.segments.push((
            [step.start, step.middle, step.end],
            [0., step.middle, 1.].map(|u| dense_difference(step, self.nodes, u)),
        ));
    }

    pub fn reading(
        &self,
        request: &Request,
        harmonics: usize,
        start: f64,
        stop: f64,
        min_step: f64,
    ) -> Result<Reading> {
        request.check_harmonics(harmonics)?;
        let start = request.window_start(start, stop)?;
        let dt = request.resolution(harmonics, 0., stop, min_step)?;
        let mut reading = Reading::new(
            request,
            harmonics,
            (start, self.label.clone(), self.nodes),
            stop,
            Projection::Hermite(vec![Z::default(); harmonics + 1]),
        );
        let first = self
            .segments
            .partition_point(|(times, _)| times[2] <= start);
        for &(times, [a, b, c]) in &self.segments[first..] {
            let [t0, middle, t1] = times;
            let signal = |u| {
                if u == 0. {
                    a
                } else if u == middle {
                    b
                } else if u == 1. {
                    c
                } else {
                    Quadratic::through(a, b, c, middle).at(u)
                }
            };
            // The solver could not anticipate this frequency. Subdivide
            // only the quadrature over the clipped period, never the solve.
            let begin = t0.max(start);
            let count = ((t1 - begin) / dt).ceil() as usize;
            let mut left = begin;
            let mut lo = (begin - t0) / (t1 - t0);
            for i in 1..=count {
                let right = if i == count {
                    t1
                } else {
                    (t1 - begin).mul_add(i as f64 / count as f64, begin)
                };
                let hi = (right - t0) / (t1 - t0);
                reading.integrate(times, [left, right], [lo, hi], signal);
                left = right;
                lo = hi;
            }
        }
        Ok(reading)
    }
}

pub(super) struct Reading {
    label: String,
    hz: f64,
    start: f64,
    // Keep the requested period for reporting and grid sizing. At large
    // offsets the representable endpoints can span a slightly different time.
    period: f64,
    span: f64,
    harmonics: usize,
    nodes: (Node, Node),
    offset: Option<f64>,
    minimum: f64,
    maximum: f64,
    dense: Compensated,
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
        request.check_harmonics(harmonics)?;
        let binding = request.bind(deck, circuit, stop)?;
        let max_step = request.resolution(
            harmonics,
            circuit.max_source_frequency(),
            stop,
            config.min_step,
        )?;
        config.max_step = config.max_step.min(max_step);
        // Exclude the duplicate right endpoint. Oversampling resolves waveform
        // shape between solver endpoints and keeps reported bins below Nyquist.
        let projection = if fft {
            let count = grid_length(
                circuit,
                harmonics,
                request.hz,
                request.period,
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
        Ok(Self::new(request, harmonics, binding, stop, projection))
    }

    fn new(
        request: &Request,
        harmonics: usize,
        (start, label, nodes): (f64, String, (Node, Node)),
        stop: f64,
        projection: Projection,
    ) -> Self {
        Self {
            label,
            hz: request.hz,
            start,
            period: request.period,
            span: stop - start,
            harmonics,
            nodes,
            offset: None,
            minimum: 0.,
            maximum: 0.,
            dense: Compensated::default(),
            projection,
        }
    }

    pub fn probe_pair(&self) -> [Node; 2] {
        [self.nodes.0, self.nodes.1]
    }

    pub fn check_restart(&self, time: f64) -> Result<()> {
        if time > self.start {
            return Err(format!(
                "checkpoint starts inside the requested Fourier window (start {:e} s, \
                 nominal period {:e} s, span {:e} s)",
                self.start, self.period, self.span
            )
            .into());
        }
        Ok(())
    }

    pub fn observe(&mut self, step: &DenseStep) {
        self.observe_interval(step, [step.start, step.end], [0., 1.]);
    }

    // A coupled solver can commit only part of a speculative step. Integrate
    // exactly that interval, keeping the original dense polynomial's coordinates.
    pub fn observe_interval(&mut self, step: &DenseStep, interval: [f64; 2], bounds: [f64; 2]) {
        let nodes = self.nodes;
        self.integrate([step.start, step.middle, step.end], interval, bounds, |u| {
            dense_difference(step, nodes, u)
        });
    }

    fn integrate(
        &mut self,
        [origin, middle, stop]: [f64; 3],
        [start, end]: [f64; 2],
        [lo, hi]: [f64; 2],
        signal: impl Fn(f64) -> f64,
    ) {
        let left = start.max(self.start);
        if left >= end {
            return;
        }
        let h = stop - origin;
        let u = if left == start {
            lo
        } else {
            ((left - origin) / h).clamp(lo, hi)
        };
        // A constant has zero projection at every nonzero integral harmonic.
        // Center first so a large DC bias cannot leak through the quadrature.
        let offset = *self.offset.get_or_insert_with(|| signal(u));
        for u in [u, middle.clamp(u, hi), hi] {
            let centered = signal(u) - offset;
            self.minimum = self.minimum.min(centered);
            self.maximum = self.maximum.max(centered);
        }
        // Keep an independent, centered H1 integral even when the FFT
        // grid aliases out-of-band energy into the fundamental.
        let poly = Quadratic::through(
            signal(0.) - offset,
            signal(middle) - offset,
            signal(1.) - offset,
            middle,
        );
        let (y0, y1) = (signal(u) - offset, signal(hi) - offset);
        let width = (end - left) / self.span;
        let phase = (left - self.start) / self.span;
        // Slopes of the dense polynomial times the clipped interval length.
        let dy0 = (hi - u) * (2. * poly.a * u + poly.b);
        let dy1 = (hi - u) * (2. * poly.a * hi + poly.b);
        let left_root = unit(-TAU * phase);
        let right_root = unit(-TAU * ((end - self.start) / self.span));
        let integral = |k: usize, l: Z, r: Z| {
            // Hermite quadrature of y exp(-i wt), including the phase
            // derivative at both ends.
            let angle = TAU * k as f64 * width;
            let a = Z::new(0.5 * y0 + dy0 / 12., -angle * y0 / 12.);
            let b = Z::new(0.5 * y1 - dy1 / 12., angle * y1 / 12.);
            (l * a + r * b) * width
        };
        let fundamental = integral(1, left_root, right_root);
        self.dense.add(fundamental);
        match &mut self.projection {
            Projection::Hermite(bins) => {
                let one = Z::new(1., 0.);
                bins[0] += integral(0, one, one);
                // Preserve the original summation order for the reported
                // bins unless the weak-tone check selects a replacement.
                bins[1] += fundamental;
                let (mut l, mut r) = (left_root, right_root);
                for (k, bin) in bins.iter_mut().enumerate().skip(2) {
                    l = l * left_root;
                    r = r * right_root;
                    *bin += integral(k, l, r);
                }
            }
            Projection::Fft { samples, length } => {
                while samples.len() < *length {
                    let fraction = samples.len() as f64 / *length as f64;
                    let t = self.span.mul_add(fraction, self.start);
                    // The next interval owns its left endpoint. At a jump
                    // this selects the right limit for a coincident FFT bin.
                    if t >= end {
                        break;
                    }
                    samples.push(Z::new(signal((t - origin) / h) - offset, 0.));
                }
            }
        }
    }

    pub fn finish(self, sim: &mut Simulator, initial: &SimSnapshot) -> Result<Spectrum> {
        self.project(Some((sim, initial)))
    }

    pub fn finish_committed(self) -> Result<Spectrum> {
        // An independent analog replay would omit the digital feedback.
        self.project(None)
    }

    fn project(self, replay: Option<(&mut Simulator, &SimSnapshot)>) -> Result<Spectrum> {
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
        let dense = self.dense.sum * 2.;
        let mut excursion = self.maximum.max(-self.minimum);
        if let Some((sim, initial)) = replay.filter(|(sim, _)| {
            sim.config.noise_fmax.is_none()
                && excursion > 0.
                && magnitude(dense) <= 1e-6 * excursion
        }) {
            let count = grid_length(
                &sim.circuit,
                self.harmonics,
                self.hz,
                self.period,
                sim.time,
                None,
            )?;
            let stop = sim.time;
            let end = sim.snapshot()?;
            let result = (|| -> Result<Option<Z>> {
                let mut previous = None;
                for n in [count, count * 2, count * 4] {
                    if n > MAX_FFT_SAMPLES || stop - self.span / n as f64 == stop {
                        break;
                    }
                    sim.restore(initial)?;
                    let estimate = sampled_fundamental(sim, self.start, self.span, self.nodes, n)?;
                    if previous
                        .is_some_and(|coarse| reliable_replay(coarse, estimate, dense, excursion))
                    {
                        return Ok(Some(estimate));
                    }
                    previous = Some(estimate);
                }
                Ok(None)
            })();
            sim.restore(&end)?;
            if let Some(confirmed) = result? {
                bins[1] = confirmed;
            } else {
                // The sampled grids disagree. Use the compensated integral
                // and its AC half-range, independent of the starting phase.
                bins[1] = dense;
                excursion = self.maximum * 0.5 - self.minimum * 0.5;
            }
        }
        let spectrum = Spectrum::projected(self.label, self.hz, bins, excursion)?;
        // A flat trace cannot satisfy a transient Fourier measurement.
        if excursion == 0. {
            spectrum.require_thd()?;
        }
        Ok(spectrum)
    }
}

fn reliable_replay(coarse: Z, fine: Z, dense: Z, excursion: f64) -> bool {
    // Compare phasors: identical magnitudes can hide a rotating alias.
    let floor = 64. * f64::EPSILON * excursion;
    let drift = magnitude(fine - coarse);
    let error = magnitude(fine - dense);
    let fine = magnitude(fine);
    let dense = magnitude(dense);
    // A uniform solve can remove interpolation leakage completely, even
    // for a missing tone. Require agreement to roundoff in that case.
    (drift <= floor && error <= dense + floor && fine <= dense)
        || (drift <= floor + 1e-4 * fine && error <= floor + 0.125 * dense)
}

fn grid_length(
    circuit: &Circuit,
    harmonics: usize,
    hz: f64,
    period: f64,
    stop: f64,
    noise_fmax: Option<f64>,
) -> Result<usize> {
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
    if count > MAX_FFT_SAMPLES {
        return Err(
            format!("FFT grid is too large: {count} points (limit {MAX_FFT_SAMPLES})").into(),
        );
    }
    if stop - period / count as f64 == stop {
        return Err("unrepresentable FFT sample interval".into());
    }
    Ok(count)
}

fn sampled_fundamental(
    sim: &mut Simulator,
    start: f64,
    span: f64,
    (p, n): (Node, Node),
    count: usize,
) -> Result<Z> {
    sim.advance(start)?;
    let offset = voltage_difference(&sim.x, (p, n));
    let mut bin = Compensated::default();
    for i in 1..count {
        let phase = i as f64 / count as f64;
        sim.advance(span.mul_add(phase, start))?;
        let term = unit(-TAU * phase) * (voltage_difference(&sim.x, (p, n)) - offset);
        bin.add(term);
    }
    Ok(bin.sum * (2. / count as f64))
}

#[derive(Debug, PartialEq)]
pub(super) struct Spectrum {
    pub label: String,
    pub hz: f64,
    pub thd: f64,
    bins: Vec<Z>,
}
impl Spectrum {
    // Roundoff in the centered projection scales with AC excursion, not DC.
    // Finite fundamentals above that floor can legitimately give very large THD.
    pub(crate) fn resolved_carrier(fundamental: f64, excursion: f64) -> bool {
        fundamental > 64. * f64::EPSILON * excursion
    }

    pub(crate) fn from_bins(label: String, hz: f64, bins: Vec<Z>, excursion: f64) -> Result<Self> {
        let spectrum = Self::projected(label, hz, bins, excursion)?;
        spectrum.require_thd()?;
        Ok(spectrum)
    }
    pub fn require_thd(&self) -> Result<()> {
        self.require_carrier_above(0.)
    }
    pub(crate) fn require_carrier_above(&self, floor: f64) -> Result<()> {
        if self.thd.is_nan() || magnitude(self.bins[1]) <= floor {
            let reason = if floor > 0. {
                "zero fundamental or excessive interpolation error. Try a finer or uniform grid"
            } else {
                "zero fundamental or below numerical resolution"
            };
            return Err(format!(
                "undefined THD for {} at {} Hz: {reason}",
                self.label, self.hz
            )
            .into());
        }
        Ok(())
    }
    pub(crate) fn projected(label: String, hz: f64, bins: Vec<Z>, excursion: f64) -> Result<Self> {
        if bins.len() < 2 {
            return Err("Fourier projection requires DC and a fundamental bin".into());
        }
        if hz <= 0. || !(hz * (bins.len() - 1) as f64).is_finite() {
            return Err("invalid Fourier frequency range".into());
        }
        if !excursion.is_finite()
            || excursion < 0.
            || bins.iter().any(|&z| !magnitude(z).is_finite())
        {
            return Err("non-finite Fourier result".into());
        }
        let fundamental = magnitude(bins[1]);
        let distortion = bins[2..]
            .iter()
            .fold(0_f64, |norm, &z| detmath::hypot(norm, magnitude(z)));
        // A missing carrier leaves THD undefined. Full HB/PSS spectra still
        // have valid bins, including the DC bin of a constant supply.
        let undefined = !Self::resolved_carrier(fundamental, excursion);
        let thd = if undefined {
            f64::NAN
        } else {
            (distortion / fundamental) * 100.
        };
        if !undefined && !thd.is_finite() {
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
                (magnitude(*z), detmath::atan2(z.im, z.re).to_degrees())
            };
            (k, k as f64 * self.hz, amplitude, phase)
        })
    }

    pub fn report(&self, json: bool) -> Result<Option<String>> {
        let mut out = std::io::stderr().lock();
        writeln!(
            out,
            ".four {} at {} Hz, THD = {:.10}%",
            self.label, self.hz, self.thd
        )?;
        let mut harmonics = Vec::new();
        for (k, hz, amplitude, phase) in self.harmonics() {
            writeln!(out, "  {k} {hz:e} Hz  {amplitude:e}  {phase:e} deg")?;
            if json {
                harmonics.push(format!(r#"{{"harmonic":{k},"frequency_hz":{hz},"amplitude":{amplitude},"phase_deg":{phase}}}"#));
            }
        }
        Ok(json.then(|| {
            format!(
                r#"{{"probe":{},"fundamental_hz":{},"thd_percent":{},"harmonics":[{}]}}"#,
                crate::quoted(&self.label),
                self.hz,
                crate::json_number(Some(self.thd)),
                harmonics.join(",")
            )
        }))
    }
}

// Complex64::abs uses the host hypot. Use the same binary64 norm for
// replay decisions, reported harmonics and the THD reduction.
fn magnitude(z: Z) -> f64 {
    detmath::hypot(z.re, z.im)
}

fn unit(angle: f64) -> Z {
    let (s, c) = detmath::sin_cos(angle);
    Z::new(c, s)
}

// In-place decimation in time. The input contains one uniformly sampled period.
pub(crate) fn fft(x: &mut [Z]) {
    let n = x.len();
    if n < 2 {
        return;
    }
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
fn malformed_projections_cannot_masquerade_as_unresolved_thd() {
    let project = |hz, count, excursion| {
        Spectrum::projected("x".into(), hz, vec![Z::default(); count], excursion)
    };
    for count in [0, 1] {
        assert!(project(1., count, 1.).is_err());
    }
    for hz in [0., -1., f64::NAN, f64::INFINITY, f64::MAX] {
        assert!(project(hz, 3, 1.).is_err());
    }
    for excursion in [-1., f64::NAN, f64::INFINITY] {
        assert!(project(1., 3, excursion).is_err());
    }
    let mut dc = [Z::new(1., 0.)];
    fft(&mut dc);
    assert_eq!(dc, [Z::new(1., 0.)]);
}

#[test]
fn invalid_fundamentals_fail_before_probe_binding() {
    let request = |hz| Request::new(hz, "v(out)", str::to_owned, str::to_owned);
    for hz in [0., -0., -1000., f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        let err = request(hz).err().unwrap().to_string();
        assert!(
            err.contains(".four fundamental must be positive and finite"),
            "{err}"
        );
        assert!(err.contains(&format!("{hz} Hz")), "{err}");
    }
    let err = request(f64::from_bits(1)).err().unwrap().to_string();
    assert!(err.contains("unrepresentable period"), "{err}");
}

#[test]
fn transient_must_fit_one_period_after_tstart() {
    let request = Request::new(1000., "v(out)", str::to_owned, str::to_owned).unwrap();
    for (start, stop) in [(0., 0.0005), (0.0015, 0.002)] {
        let err = request.window_start(start, stop).unwrap_err().to_string();
        assert!(
            err.contains("complete fundamental period (1e-3 s at 1000 Hz)"),
            "{err}"
        );
        assert!(err.contains("span is 5e-4 s"), "{err}");
        assert!(err.contains(&format!("tstop {stop:e} s")), "{err}");
    }
    assert_eq!(request.window_start(0., 0.001).unwrap(), 0.);
    assert_eq!(request.window_start(0., 0.002).unwrap(), 0.001);
    assert_eq!(request.window_start(1000., 1000.001).unwrap(), 1000.);
}

#[test]
fn shifted_readings_keep_the_nominal_period_and_measured_span() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("shifted.sp");
    std::fs::write(
        &path,
        "shifted\nV1 out 0 1\n.tran 1u 1000.001 1000\n.four 1k v(out)\n.end",
    )?;
    let deck = crate::deck::load_deck(&path, &Default::default())?;
    let circuit = deck.circuit()?;
    let (_, stop) = deck.tran.unwrap();
    let span = stop - deck.tran_start;
    assert_ne!(span, 0.001);
    for fft in [false, true] {
        let reading = Reading::start(
            &deck.four[0],
            1,
            fft,
            &deck,
            stop,
            &circuit,
            &mut Config::default(),
        )?;
        assert_eq!(reading.start, deck.tran_start);
        assert_eq!(reading.period, 0.001);
        assert_eq!(reading.span, span);
        let err = reading.check_restart(reading.start.next_up()).unwrap_err();
        assert!(err
            .to_string()
            .contains(&format!("nominal period 1e-3 s, span {span:e} s")));
    }
    Ok(())
}

#[test]
fn waveform_coverage_rejects_short_and_degenerate_spans() {
    assert!(!covers_period(1., 1., 1.));
    assert!(!covers_period(1., 0., 1.));
    assert!(!covers_period(0., f64::INFINITY, 1.));
    assert!(!covers_period(0., 0.5e-15, 1e-15));
    assert!(covers_period(0., 1e-15, 1e-15));

    // At this offset one timestamp ULP is a whole second.
    let start = 2_f64.powi(52);
    assert!(!covers_period(start, start + 7., 8.));
    assert!(covers_period(start, start + 8., 8.));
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
