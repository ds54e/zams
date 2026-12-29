use super::{Input, Recording, Segments};
use crate::{
    four::{covers_period, fundamental_period, Spectrum},
    quoted, Result,
};
use std::{
    f64::consts::PI,
    io::{self, Write},
    ops::Range,
};
use zams_solve::Complex64 as Z;

pub(super) fn fft_report(
    r: &mut Recording,
    rows: Range<u64>,
    signal: Input,
    label: &str,
    rate: f64,
) -> Result<()> {
    let period = fundamental_period(rate, "--sample-rate")?;
    let n = rows.end - rows.start;
    if n > crate::four::MAX_FFT_SAMPLES as u64 {
        return Err("FFT grid is too large".into());
    }
    // Check only the selected run/window, including intervals across storage blocks.
    let time = r.time_column()?;
    let mut previous: Option<f64> = None;
    let mut previous_dt: Option<f64> = None;
    let mut start = rows.start;
    while start < rows.end {
        let end = r.block_end(start).min(rows.end);
        for t in r.samples(time, start..end)? {
            if let Some(last) = previous {
                let dt = t - last;
                // Subtracting late timestamps can lose precision relative to the step.
                let t_max = t.abs().max(last.abs());
                // At extreme epochs the timestamp ULP can approach the
                // interval itself. Fail closed instead of accepting arbitrary
                // rates inside an unbounded absolute rounding allowance.
                let tolerance = (1e-8 * period)
                    .max(64. * f64::EPSILON * t_max)
                    .min(1e-4 * period);
                // Adjacent steps share a timestamp. Check their difference
                // separately so the rate tolerance cannot mask a short tail.
                let jitter = (2e-8 * period).max(8. * f64::EPSILON * t_max);
                if !dt.is_finite()
                    || dt <= 0.
                    || (dt - period).abs() > tolerance
                    || previous_dt.is_some_and(|prev| (dt - prev).abs() > jitter)
                {
                    return Err(format!("FFT requires uniform intervals matching --sample-rate: expected {period:e} s, got {dt:e} s at {t:e} s").into());
                }
                previous_dt = Some(dt);
            }
            previous = Some(t);
        }
        start = end;
    }
    // Report a bad timebase first, even when the inclusive stop adds a
    // sample to an otherwise power-of-two recording.
    if n < 2 || !n.is_power_of_two() {
        return Err("FFT requires a power-of-two sample count of at least two".into());
    }
    let bins =
        fft_bins(r, rows, signal, false)?.ok_or("non-finite FFT sample, excursion or result")?;
    let scale = 1. / n as f64;
    let mut out = io::BufWriter::new(crate::outcome::stdout());
    write!(
        out,
        "{{{}\"probe\":{},\"sample_rate_hz\":{rate},\"bins\":[",
        crate::JSON_V1_PREFIX,
        quoted(label)
    )?;
    for (k, z) in bins.iter().enumerate() {
        let frequency = k as f64 * (rate * scale);
        let (amplitude, phase) = if k == 0 {
            (z.re, 0.)
        } else {
            write!(out, ",")?;
            (z.abs(), z.im.atan2(z.re).to_degrees())
        };
        write!(
            out,
            "{{\"frequency_hz\":{frequency},\"amplitude\":{amplitude},\"phase_deg\":{phase}}}"
        )?;
    }
    writeln!(out, "]}}")?;
    out.flush()?;
    Ok(())
}

// Share centering, normalization and the exact butterfly order with wave fft.
// Non-finite spectra are unavailable for diff, but I/O errors must propagate.
fn fft_bins(
    r: &mut Recording,
    mut rows: Range<u64>,
    signal: Input,
    allow_flat: bool,
) -> Result<Option<Vec<Z>>> {
    let n = rows.end - rows.start;
    let mut bins = Vec::new();
    bins.try_reserve_exact(n as usize)
        .map_err(|_| "FFT grid is too large")?;
    // Center before transforming, as in the transient FFT. Keep DC signed.
    let mut offset = None;
    while !rows.is_empty() {
        let end = r.block_end(rows.start).min(rows.end);
        for value in signal.samples(r, rows.start..end)? {
            let ac = value - *offset.get_or_insert(value);
            if !ac.is_finite() {
                return Ok(None);
            }
            bins.push(Z::new(ac, 0.));
        }
        rows.start = end;
    }
    if !allow_flat && bins.iter().all(|z| z.re == 0.) {
        return Err("flat trace has no AC spectrum".into());
    }
    crate::four::fft(&mut bins);
    let nyquist = bins.len() / 2;
    bins.truncate(nyquist + 1);
    let scale = 1. / n as f64;
    for (k, z) in bins.iter_mut().enumerate() {
        *z = *z * scale;
        if k == 0 {
            z.re += offset.ok_or("empty FFT window")?;
        } else if k != nyquist {
            *z = *z * 2.;
        }
        if !z.abs().is_finite() {
            return Ok(None);
        }
    }
    Ok(Some(bins))
}

pub(in crate::wave::query) fn spectral_delta(
    left: &mut Recording,
    a: Range<u64>,
    c: usize,
    right: &mut Recording,
    b: Range<u64>,
    d: usize,
) -> Result<Option<f64>> {
    let n = a.end - a.start;
    if n < 2 || !n.is_power_of_two() || n > crate::four::MAX_FFT_SAMPLES as u64 {
        return Ok(None);
    }
    let Some(x) = fft_bins(left, a, Input(Some(c), None), true)? else {
        return Ok(None);
    };
    let Some(y) = fft_bins(right, b, Input(Some(d), None), true)? else {
        return Ok(None);
    };
    let mut peak = (x[0].re - y[0].re).abs();
    for (u, v) in x.iter().zip(&y).skip(1) {
        peak = peak.max((u.abs() - v.abs()).abs());
    }
    Ok(Some(peak))
}

// Estimate the fundamental introduced by linear interpolation of a curved
// signal. For local quadratic coefficient q the chord error at distance u
// from its right end is q*u*(h-u). Integrate over the part inside the window,
// using the midpoint phase and the factor of two for a one-sided amplitude.
#[derive(Clone, Copy)]
struct Chord {
    h: f64,
    delta: f64,
    weight: Z,
    start: f64,
}

impl Chord {
    fn new(h: f64, width: f64, delta: f64, phase: Z, start: f64) -> Self {
        Self {
            h,
            delta,
            weight: phase * (width * width * (h - 2. * width / 3.)),
            start,
        }
    }

    fn fit(self, next: Self, gap: f64) -> Option<f64> {
        // For a quadratic each secant gives the derivative at its midpoint.
        // The wraparound gap is negative when the first chord overlaps the last.
        let q = (next.delta / next.h - self.delta / self.h) / (self.h + next.h + 2. * gap);
        // For adjacent equal steps the bow is at most 25% of the larger change.
        // Allow some jitter, but reject fast edges next to long plateaus.
        let h = self.h.max(next.h);
        let bow = 0.25 * q.abs() * h * h;
        if !q.is_finite() || bow > 0.3 * self.delta.abs().max(next.delta.abs()) {
            return None;
        }
        Some(q)
    }

    fn leakage(self, left: Option<f64>, right: Option<f64>) -> Z {
        // At a jump or a rejected fit the other end carries the full weight.
        let q = match (left, right) {
            (Some(a), Some(b)) => 0.5 * a + 0.5 * b,
            (Some(q), None) | (None, Some(q)) => q,
            (None, None) => return Z::default(),
        };
        self.weight * q
    }
}

#[derive(Default)]
struct Leakage {
    sum: Z,
    first: Option<(Chord, Option<f64>)>,
    previous: Option<Chord>,
    left: Option<f64>,
}

impl Leakage {
    fn push(&mut self, next: Option<Chord>) {
        let fit = self.previous.zip(next).and_then(|(a, b)| a.fit(b, 0.));
        if let Some(prev) = self.previous {
            // Defer the first chord whose midpoint lies in the window so a
            // slightly clipped chord still gets curvature from both ends.
            if self.first.is_none() && prev.start >= -0.5 * prev.h {
                self.first = Some((prev, fit));
            } else {
                self.sum += prev.leakage(self.left, fit);
            }
        }
        self.previous = next;
        self.left = fit;
    }

    fn finish(mut self) -> Z {
        let closing = match (self.previous, self.first) {
            (Some(last), Some((first, _))) => last.fit(first, first.start),
            _ => None,
        };
        if let Some((first, right)) = self.first {
            self.sum += first.leakage(closing, right);
        }
        if let Some(last) = self.previous {
            self.sum += last.leakage(self.left, closing);
        }
        self.sum
    }
}

pub(super) fn report(
    r: &mut Recording,
    rows: Range<u64>,
    inputs: [Input; 3],
    label: &str,
    hz: f64,
    harmonics: usize,
    prune: bool,
) -> Result<()> {
    let period = fundamental_period(hz, "--fundamental")?;
    if !(1..=1024).contains(&harmonics) {
        return Err("--harmonics requires an integer from 1 through 1024".into());
    }
    if !(hz * harmonics as f64).is_finite() {
        return Err("non-finite harmonic frequency".into());
    }
    let time = r.time_column()?;
    let available = r.samples(time, rows.start..rows.start + 1)?[0];
    let stop = r.samples(time, rows.end - 1..rows.end)?[0];
    if !covers_period(available, stop, period) {
        return Err(format!(
            "wave four requires a complete fundamental period ({period:e} s at {hz} Hz), \
             but the selected waveform span is {:e} s ({available:e} s to {stop:e} s)",
            stop - available
        )
        .into());
    }
    // Keep the low part of the window boundary. Rounding either the
    // absolute start or t - stop can hide an overlapping sparse interval.
    // Pruning and integration must use the same overlap predicate.
    let (start, low) = crate::probe_core::difference(stop, period);
    let overlap = |t: f64| (t - start) - low;
    let mut bins = vec![Z::default(); harmonics + 1];
    let mut offset = None;
    let (mut minimum, mut maximum) = (0_f64, 0_f64);
    let mut compensation = Z::default();
    let mut leakage = Leakage::default();
    let mut segments = Segments::new(rows, inputs);
    while let Some(block) = segments.next_block(r, |r, span| {
        if !prune {
            return Ok(true);
        }
        Ok(r.span_bounds(time, span, true)?
            .is_some_and(|(_, hi)| overlap(hi) > 0.))
    })? {
        for ((t0, x), (t, y)) in block {
            let inside = overlap(t);
            if inside <= 0. {
                continue;
            }
            if t == t0 {
                // A recorded jump has no smooth curvature across it.
                leakage.push(None);
                continue;
            }
            // Interpolating the window boundary does not add a recorded sample.
            // Check the full interval before clipping it for integration.
            let interval = t - t0;
            if interval >= period / (2. * harmonics as f64) {
                return Err(
                    format!("insufficient samples per period for {harmonics} harmonics").into(),
                );
            }
            let left = overlap(t0);
            let width = interval.min(inside) / period;
            let a = if left < 0. {
                crate::probe_core::interpolate(y[0], x[0], inside / interval)
            } else {
                x[0]
            };
            let bias = *offset.get_or_insert(a);
            let (a, b) = (a - bias, y[0] - bias);
            let mid = left.max(0.) / period + 0.5 * width;
            minimum = minimum.min(a).min(b);
            maximum = maximum.max(a).max(b);
            for (k, bin) in bins.iter_mut().enumerate() {
                // Exact integral of a line times exp(-i*w*t), centered at its
                // midpoint. Use the series near zero to avoid cancellation.
                let z = PI * k as f64 * width;
                let (sinc, deriv) = if z.abs() < 0.01 {
                    let z2 = z * z;
                    (
                        1. + z2 * (-1. / 6. + z2 * (1. / 120. - z2 / 5040.)),
                        z * (-1. / 3. + z2 * (1. / 30. - z2 / 840.)),
                    )
                } else {
                    let (s, c) = z.sin_cos();
                    let sinc = s / z;
                    (sinc, (c - sinc) / z)
                };
                let (s, c) = (-2. * PI * k as f64 * mid).sin_cos();
                let integral = Z::new((0.5 * a + 0.5 * b) * sinc, (0.5 * b - 0.5 * a) * deriv);
                let term = Z::new(c, s) * integral * width;
                if k == 1 {
                    leakage.push(Some(Chord::new(
                        interval / period,
                        width,
                        y[0] - x[0],
                        Z::new(c, s),
                        left / period,
                    )));
                    // THD divides by this bin. Preserve cancellation over long windows.
                    let corrected = term - compensation;
                    let next = *bin + corrected;
                    compensation = (next - *bin) - corrected;
                    *bin = next;
                } else {
                    *bin += term;
                }
            }
        }
    }
    bins[0].re += offset.ok_or("empty Fourier window")?;
    for bin in &mut bins[1..] {
        *bin = *bin * 2.;
    }
    // Use the full AC swing for the resolution floor, independent of
    // the phase at which the recorded window happens to start.
    let spectrum = Spectrum::from_bins(
        label.to_owned(),
        hz,
        bins,
        (maximum - minimum).min(f64::MAX),
    )?;
    // A carrier within a factor of two of the estimated interpolation
    // error is not resolved well enough to divide by it.
    spectrum.require_carrier_above(2. * leakage.finish().abs())?;
    let mut out = io::BufWriter::new(crate::outcome::stdout());
    write!(
        out,
        "{{{}\"probe\":{},\"fundamental_hz\":{hz},\"thd_percent\":{},\"harmonics\":[",
        crate::JSON_V1_PREFIX,
        quoted(label),
        spectrum.thd
    )?;
    for (k, f, amplitude, phase) in spectrum.harmonics() {
        if k != 0 {
            write!(out, ",")?;
        }
        write!(out,"{{\"harmonic\":{k},\"frequency_hz\":{f},\"amplitude\":{amplitude},\"phase_deg\":{phase}}}")?;
    }
    writeln!(out, "]}}")?;
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{f64::consts::TAU, fs::File};

    #[test]
    fn a_jump_or_rejected_fit_leaves_the_other_fit_at_full_weight() {
        let phase = Z::new(1., 0.);
        let flat = Chord::new(0.25, 0.25, 0., phase, 0.);
        let rise = Chord::new(0.25, 0.25, 1., phase, 0.25);
        let fast = Chord::new(1e-8, 1e-8, 1., phase, 0.5);
        for edge in [None, Some(fast)] {
            let mut leakage = Leakage::default();
            for chord in [Some(flat), Some(rise), edge, None] {
                leakage.push(chord);
            }
            // Both intervals use the sole valid divided difference, 4 / 0.5.
            assert_eq!(leakage.finish(), (flat.weight + rise.weight) * 8.);
        }
    }

    #[test]
    fn sky130_sar_fft_256_wave_bins_match_direct_dft() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("sar.xwf2");
        let mut writer =
            zams_cli::xwf2::Writer::new(File::create(&path)?, &["time_s".into(), "d".into()])?;
        // B01 stimulus with a quarter-sample phase offset. Add a one-LSB
        // alternating error so a doubled Nyquist bin cannot pass unnoticed.
        let mut codes = [0.; 256];
        for (i, code) in codes.iter_mut().enumerate() {
            let phase = TAU * (((31 * i) % 256) as f64 + 0.25) / 256.;
            *code = f64::from(crate::ideal_sar_code(0.9 + 0.81 * phase.sin(), 1.8, 11))
                + if i % 2 == 0 { 1. } else { -1. };
            writer.row(&[i as f64, *code])?;
        }
        writer.finish()?;
        let mut recording = Recording::open(File::open(path)?)?;
        let bins = fft_bins(&mut recording, 0..256, Input(Some(1), None), false)?.unwrap();
        assert_eq!(bins.len(), 129);
        for (k, bin) in bins.iter().enumerate() {
            let mut projection = Z::default();
            for (i, &code) in codes.iter().enumerate() {
                let (sin, cos) = (TAU * ((k * i) % 256) as f64 / 256.).sin_cos();
                projection.re += code * cos;
                projection.im -= code * sin;
            }
            let expected = projection
                * if k == 0 || k == 128 {
                    1. / 256.
                } else {
                    1. / 128.
                };
            assert!(
                (*bin - expected).abs() < 1e-9,
                "bin {k}: {bin:?} vs {expected:?}"
            );
        }
        Ok(())
    }
}
