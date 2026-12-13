use super::{Input, Recording, Segments};
use crate::{
    four::{covers_period, Spectrum},
    quoted, Result,
};
use std::{
    f64::consts::PI,
    io::{self, Write},
    ops::Range,
};
use zams_solve::Complex64 as Z;

pub(super) fn report(
    r: &mut Recording,
    rows: Range<u64>,
    inputs: [Input; 3],
    label: &str,
    hz: f64,
    harmonics: usize,
    prune: bool,
) -> Result<()> {
    if hz <= 0. || !(1..=1024).contains(&harmonics) {
        return Err("expected a positive fundamental and 1 through 1024 harmonics".into());
    }
    if !(hz * harmonics as f64).is_finite() {
        return Err("non-finite harmonic frequency".into());
    }
    let time = r.time_column()?;
    let available = r.samples(time, rows.start..rows.start + 1)?[0];
    let stop = r.samples(time, rows.end - 1..rows.end)?[0];
    let period = hz.recip();
    if !covers_period(available, stop, period) {
        return Err("recording requires a complete fundamental period".into());
    }
    // Clip relative to the final sample: stop - period can round to a different
    // absolute timestamp even when all recorded sample intervals are exact.
    let mut bins = vec![Z::default(); harmonics + 1];
    let mut offset = None;
    let mut excursion = 0_f64;
    let mut segments = Segments::new(rows, inputs);
    while let Some(block) = segments.next_block(r, |r, span| {
        if !prune {
            return Ok(true);
        }
        Ok(r.span_bounds(time, span, true)?
            .is_some_and(|(_, hi)| hi - stop > -period))
    })? {
        for ((t0, x), (t, y)) in block {
            let right = t - stop;
            if right <= -period || t == t0 {
                continue;
            }
            let left = (t0 - stop).max(-period);
            let width = (right - left) / period;
            // Require sampling above Nyquist for the highest reported harmonic.
            if width >= 0.5 / harmonics as f64 {
                return Err(
                    format!("insufficient samples per period for {harmonics} harmonics").into(),
                );
            }
            let a = if t0 - stop < -period {
                crate::measure::interpolate(y[0], x[0], (right - left) / (t - t0))
            } else {
                x[0]
            };
            let bias = *offset.get_or_insert(a);
            let (a, b) = (a - bias, y[0] - bias);
            let mid = (left / period + 1.) + 0.5 * width;
            excursion = excursion.max(a.abs()).max(b.abs());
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
                *bin += Z::new(c, s) * integral * width;
            }
        }
    }
    bins[0].re += offset.ok_or("empty Fourier window")?;
    for bin in &mut bins[1..] {
        *bin = *bin * 2.;
    }
    let spectrum = Spectrum::from_bins(label.to_owned(), hz, bins, excursion)?;
    let mut out = io::BufWriter::new(io::stdout().lock());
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
