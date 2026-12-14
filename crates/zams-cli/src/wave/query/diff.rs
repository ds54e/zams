use super::{column, columns, csv_field, Flags, Recording, Window};
use crate::{number, Result};
use std::{io::Write, ops::Range};

#[derive(Default)]
struct Errors {
    outside: u64,
    peak: f64,
    at: Option<f64>,
    // Sum of squared errors normalized to the largest error seen so far.
    squares: f64,
    // Once a finite difference overflows, store the peak in half units.
    half: bool,
}
impl Errors {
    fn observe(&mut self, a: f64, b: f64, time: f64, atol: f64, rtol: f64) {
        if a == b || a.to_bits() == b.to_bits() {
            return;
        }
        let finite = a.is_finite() && b.is_finite();
        let error = if finite { (a - b).abs() } else { f64::INFINITY };
        let scale = a.abs().max(b.abs());
        let allowed = atol + rtol * scale;
        let within = finite
            && if error.is_finite() {
                error <= allowed
            } else {
                (a / scale - b / scale).abs() <= atol / scale + rtol
            };
        self.outside += u64::from(!within);
        if finite && error.is_infinite() && !self.half {
            self.peak *= 0.5;
            self.half = true;
        }
        let error = if finite && self.half {
            if error.is_finite() {
                error * 0.5
            } else {
                (0.5 * a - 0.5 * b).abs()
            }
        } else {
            error
        };
        if error > self.peak {
            self.squares *= (self.peak / error).powi(2);
            self.peak = error;
            self.at = Some(time);
        }
        if self.peak.is_finite() {
            self.squares += (error / self.peak).powi(2);
        }
    }
}

pub(super) fn compare(
    out: &mut dyn Write,
    left: &mut Recording,
    right: &mut Recording,
    runs: Range<u64>,
    window: &Window,
    flags: &Flags,
) -> Result<()> {
    let tolerance = |flag| -> Result<f64> {
        let v = flags
            .get(flag)
            .map(|s| number(flag, s))
            .transpose()?
            .unwrap_or(0.);
        if v < 0. {
            return Err(format!("{flag} must be nonnegative").into());
        }
        Ok(v)
    };
    let (atol, rtol) = (tolerance("--atol")?, tolerance("--rtol")?);
    let times = [left.time_column()?, right.time_column()?];
    let probes = flags.get("--probe");
    let mut cols = columns(left, probes)?;
    if probes.is_none() {
        if left.labels().len() != right.labels().len()
            || left.labels().iter().zip(right.labels()).any(|(a, b)| {
                a != b
                    && super::post::canonical_label(a.clone())
                        != super::post::canonical_label(b.clone())
            })
        {
            return Err("waveform schemas differ (select a common --probe)".into());
        }
        cols.retain(|&c| c != times[0]);
    }
    let mut pairs = Vec::new();
    for c in cols {
        let d = if probes.is_none() {
            c
        } else {
            column(right, &left.labels()[c])?
        };
        pairs.push((c, d, Errors::default()));
    }
    let mut samples = 0;
    for run in runs {
        let a = window.rows(left, run)?;
        let b = window.rows(right, run)?;
        let count = a.end - a.start;
        if count != b.end - b.start {
            return Err(format!("time grids differ in sample count in run {run}").into());
        }
        samples += count;
        let mut offset = 0;
        while offset < count {
            let (i, j) = (a.start + offset, b.start + offset);
            let n = (left.block_end(i).min(a.end) - i).min(right.block_end(j) - j);
            let mut time = None;
            if !left.matching_blocks(times[0], i, right, times[1], j)? {
                let t = left.samples(times[0], i..i + n)?;
                let u = right.samples(times[1], j..j + n)?;
                if let Some(k) = t.iter().zip(&u).position(|(x, y)| x != y) {
                    return Err(format!(
                        "time grids differ at sample {} ({} vs {})",
                        offset + k as u64,
                        t[k],
                        u[k]
                    )
                    .into());
                }
                time = Some(t);
            }
            for (c, d, errors) in &mut pairs {
                if left.matching_blocks(*c, i, right, *d, j)? {
                    continue;
                }
                if time.is_none() {
                    time = Some(left.samples(times[0], i..i + n)?);
                }
                let x = left.samples(*c, i..i + n)?;
                let y = right.samples(*d, j..j + n)?;
                for ((x, y), &t) in x.into_iter().zip(y).zip(time.as_ref().unwrap()) {
                    errors.observe(x, y, t, atol, rtol);
                }
            }
            offset += n;
        }
    }
    if samples == 0 {
        return Err("empty waveform diff window".into());
    }
    writeln!(out, "probe,samples,mismatches,max_abs,rms,time_s")?;
    let mut mismatch = false;
    for (c, _, errors) in pairs {
        mismatch |= errors.outside > 0;
        let rms = if errors.peak == 0. || errors.peak.is_infinite() {
            errors.peak
        } else {
            errors.peak * (errors.squares / samples as f64).sqrt()
        };
        let units = if errors.half { 2. } else { 1. };
        let rms = rms * units;
        csv_field(out, &left.labels()[c])?;
        writeln!(
            out,
            ",{samples},{},{},{rms},{}",
            errors.outside,
            errors.peak * units,
            errors.at.map(|v| v.to_string()).unwrap_or_default()
        )?;
    }
    out.flush()?;
    if mismatch {
        return Err("waveform difference exceeds tolerance".into());
    }
    Ok(())
}
