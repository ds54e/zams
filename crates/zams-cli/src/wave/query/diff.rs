use super::{column, columns, csv_field, post, Flags, JsonNumber, Recording, Window};
use crate::{expr, number, quoted, Result, JSON_V1_PREFIX};
use std::{io::Write, ops::Range};
use zams_cli::numeric::{parse_scale, ParsedScale};

mod aligned;

#[derive(Clone, Copy, PartialEq)]
enum Format {
    Compact,
    Csv,
    Json,
}

pub(super) struct Options<'a> {
    probes: Option<&'a String>,
    format: Format,
    atol: f64,
    rtol: f64,
    level: Option<f64>,
    align: bool,
    ttol: Option<f64>,
}

pub(super) fn tolerance(flags: &Flags, flag: &str) -> Result<f64> {
    let Some(raw) = flags.get(flag) else {
        return Ok(0.);
    };
    // The measurement parser checks the entire unit, but permits bare A.
    // Require the same explicit disambiguation as other SPICE scalars first.
    let (literal, ..) = parse_scale(raw)
        .and_then(ParsedScale::unambiguous)
        .map_err(|reason| format!("{flag} requires a finite number, got {raw:?}: {reason}"))?;
    let value = expr::measurement_scalar(raw)
        .map_err(|_| format!("{flag} requires a finite number with a valid suffix, got {raw:?}"))?;
    // Also reject negative nonzero literals that round to -0 on input.
    let mantissa = literal.split(['e', 'E']).next().unwrap_or_default();
    if value < 0.
        || (mantissa.starts_with('-') && mantissa.bytes().any(|b| matches!(b, b'1'..=b'9')))
    {
        return Err(format!("{flag} must be nonnegative, got {raw:?}").into());
    }
    Ok(value)
}

impl<'a> Options<'a> {
    pub(super) fn parse(flags: &'a Flags) -> Result<Self> {
        let format = match flags.get("--format").map(String::as_str) {
            Some("json") => Format::Json,
            Some("csv") => Format::Csv,
            _ if flags.contains_key("--cross") => Format::Csv,
            _ => Format::Compact,
        };
        Ok(Self {
            probes: flags.get("--probe"),
            format,
            atol: tolerance(flags, "--atol")?,
            rtol: tolerance(flags, "--rtol")?,
            level: flags
                .get("--cross")
                .map(|v| number("--cross", v))
                .transpose()?,
            align: flags.contains_key("--align") || flags.contains_key("--ttol"),
            ttol: flags
                .contains_key("--ttol")
                .then(|| tolerance(flags, "--ttol").map(f64::abs))
                .transpose()?,
        })
    }
}

#[derive(Default)]
struct Crossings {
    left: u64,
    right: u64,
    peak: Option<f64>,
    unmatched: bool,
}

impl Crossings {
    fn pair(&mut self, left: Option<(f64, bool)>, time: f64, rising: bool) {
        self.right += 1;
        match left {
            Some((t, up)) if up == rising => {
                self.peak = Some(self.peak.unwrap_or(0.).max((time - t).abs()));
            }
            _ => self.unmatched = true,
        }
    }

    fn observe_run(
        &mut self,
        left: &mut Recording,
        right: &mut Recording,
        columns: (usize, usize),
        rows: (Range<u64>, Range<u64>),
        level: f64,
    ) -> Result<()> {
        // Pair only within a run. An insertion or reversed edge makes a
        // time shift ambiguous, even when the aggregate counts agree.
        let mut edges = Vec::new();
        left.crossings(columns.0, rows.0, level, |_, time, rising| {
            edges.push((time, rising));
            Ok(())
        })?;
        self.left += edges.len() as u64;
        let mut edges = edges.into_iter();
        right.crossings(columns.1, rows.1, level, |_, time, rising| {
            self.pair(edges.next(), time, rising);
            Ok(())
        })?;
        self.unmatched |= edges.len() != 0;
        Ok(())
    }
}

#[derive(Default)]
struct Errors {
    outside: u64,
    peak: f64,
    relative: f64,
    at: Option<f64>,
    // Sum of squared errors normalized to the largest error seen so far.
    squares: f64,
    // Once a finite difference overflows, store the peak in half units.
    half: bool,
    crossings: Crossings,
    spectral: Option<f64>,
}
impl Errors {
    // Alignment can have two directional residuals per grid point. Count
    // the point once and accumulate the worse absolute error for RMS.
    fn observe<const N: usize>(
        &mut self,
        comparisons: [(f64, f64); N],
        time: f64,
        atol: f64,
        rtol: f64,
    ) {
        let mut error = 0_f64;
        let mut outside = false;
        for (a, b) in comparisons {
            if a == b || a.to_bits() == b.to_bits() {
                continue;
            }
            if !a.is_finite() || !b.is_finite() {
                error = f64::INFINITY;
                outside = true;
                continue;
            }
            let scale = a.abs().max(b.abs());
            let delta = (a - b).abs();
            if delta.is_finite() {
                self.relative = self.relative.max(delta / scale);
                outside |= delta > atol + rtol * scale;
                error = error.max(if self.half { 0.5 * delta } else { delta });
            } else {
                let relative = (a / scale - b / scale).abs();
                self.relative = self.relative.max(relative);
                outside |= relative > atol / scale + rtol;
                if !self.half {
                    self.peak *= 0.5;
                    error *= 0.5;
                    self.half = true;
                }
                error = error.max((0.5 * a - 0.5 * b).abs());
            }
        }
        self.outside += u64::from(outside);
        if error == 0. {
            return;
        }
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
    options: Options<'_>,
) -> Result<()> {
    let Options {
        probes,
        format,
        atol,
        rtol,
        level,
        ..
    } = options;
    let times = [left.time_column()?, right.time_column()?];
    let mut cols = columns(left, probes)?;
    if probes.is_none() {
        if left.labels().len() != right.labels().len()
            || left.labels().iter().zip(right.labels()).any(|(a, b)| {
                a != b && post::canonical_label(a.clone()) != post::canonical_label(b.clone())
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
        pairs.push((
            c,
            d,
            Errors {
                spectral: Some(0.),
                ..Errors::default()
            },
        ));
    }
    if options.align {
        let samples = aligned::compare(left, right, runs, window, &mut pairs, &options)?;
        return write_report(out, left.labels(), pairs, samples, options);
    }
    let mut samples = 0;
    for run in runs {
        let a = window.sampled_rows(left, run)?;
        let b = window.sampled_rows(right, run)?;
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
                    errors.observe([(x, y)], t, atol, rtol);
                }
            }
            offset += n;
        }
        if format != Format::Compact && count > 0 {
            for (c, d, errors) in &mut pairs {
                errors.crossings.observe_run(
                    left,
                    right,
                    (*c, *d),
                    (a.clone(), b.clone()),
                    level.unwrap_or(0.),
                )?;
                if let Some(peak) = errors.spectral {
                    errors.spectral =
                        post::spectral_delta(left, a.clone(), *c, right, b.clone(), *d)?
                            .map(|delta| peak.max(delta));
                }
            }
        }
    }
    if samples == 0 {
        return Err("empty waveform diff window".into());
    }
    write_report(out, left.labels(), pairs, samples, options)
}

fn write_report(
    out: &mut dyn Write,
    labels: &[String],
    pairs: Vec<(usize, usize, Errors)>,
    samples: u64,
    options: Options<'_>,
) -> Result<()> {
    let Options {
        format,
        atol,
        rtol,
        level,
        align,
        ttol,
        ..
    } = options;
    let json = format == Format::Json;
    let ttol_s = ttol.unwrap_or(0.);
    if json {
        write!(
            out,
            "{{{JSON_V1_PREFIX}\"atol\":{},\"rtol\":{},",
            JsonNumber(atol),
            JsonNumber(rtol),
        )?;
        if align {
            write!(
                out,
                "\"aligned_points\":{samples},\"ttol_s\":{},\"cross\":{},",
                JsonNumber(ttol_s),
                JsonNumber::optional(level),
            )?;
        } else {
            write!(out, "\"cross\":{},", JsonNumber(level.unwrap_or(0.)))?;
        }
        write!(out, "\"probes\":[")?;
    } else if align {
        writeln!(
            out,
            "probe,aligned_points,mismatches,max_abs_err,max_rel_err,rms_err,worst_time,ttol_s,\
             crossings_left,crossings_right,crossing_delta_s,timing_mismatch"
        )?;
    } else {
        write!(out, "probe,samples,mismatches,max_abs,rms,time_s")?;
        if format == Format::Csv {
            write!(
                out,
                ",crossings_left,crossings_right,crossing_delta_s,spectral_delta"
            )?;
        }
        writeln!(out)?;
    }
    let mut mismatch = false;
    for (i, (c, _, errors)) in pairs.into_iter().enumerate() {
        let label = &labels[c];
        let outside = errors.outside;
        mismatch |= outside > 0;
        let rms = if errors.peak == 0. || errors.peak.is_infinite() {
            errors.peak
        } else {
            errors.peak * (errors.squares / samples as f64).sqrt()
        };
        let units = if errors.half { 2. } else { 1. };
        let (peak, rms) = (errors.peak * units, rms * units);
        let crossings = errors.crossings;
        let shift = crossings.peak.filter(|_| !crossings.unmatched);
        let timing_mismatch =
            ttol.is_some_and(|tol| crossings.unmatched || shift.is_some_and(|delta| delta > tol));
        mismatch |= timing_mismatch;
        if json && i != 0 {
            write!(out, ",")?;
        }
        if align && json {
            write!(
                out,
                "{{\"probe\":{},\"aligned_points\":{samples},\"mismatches\":{outside},\
                 \"max_abs_err\":{},\"max_rel_err\":{},\"rms_err\":{},\"worst_time\":{},\
                 \"crossings_left\":{},\"crossings_right\":{},\"crossing_delta_s\":{},\
                 \"timing_mismatch\":{timing_mismatch}}}",
                quoted(label),
                JsonNumber(peak),
                JsonNumber(errors.relative),
                JsonNumber(rms),
                JsonNumber::optional(errors.at),
                crossings.left,
                crossings.right,
                JsonNumber::optional(shift),
            )?;
        } else if json {
            write!(
                out,
                "{{\"probe\":{},\"samples\":{samples},\"mismatches\":{outside},\
                 \"max_abs\":{},\"rms\":{},\"time_s\":{},\
                 \"crossings_left\":{},\"crossings_right\":{},\
                 \"crossing_delta_s\":{},\"spectral_delta\":{}}}",
                quoted(label),
                JsonNumber(peak),
                JsonNumber(rms),
                JsonNumber::optional(errors.at),
                crossings.left,
                crossings.right,
                JsonNumber::optional(shift),
                JsonNumber::optional(errors.spectral),
            )?;
        } else {
            csv_field(out, label)?;
            write!(out, ",{samples},{outside},{peak},")?;
            if align {
                write!(out, "{},", errors.relative)?;
            }
            write!(out, "{rms},")?;
            if let Some(at) = errors.at {
                write!(out, "{at}")?;
            }
            if align {
                write!(out, ",{ttol_s}")?;
            }
            if align || format == Format::Csv {
                write!(out, ",{},{},", crossings.left, crossings.right)?;
                if let Some(delta) = shift {
                    write!(out, "{delta}")?;
                }
                write!(out, ",")?;
                if align {
                    write!(out, "{timing_mismatch}")?;
                } else if let Some(delta) = errors.spectral {
                    write!(out, "{delta}")?;
                }
            }
            writeln!(out)?;
        }
    }
    if json {
        writeln!(out, "]}}")?;
    }
    out.flush()?;
    if mismatch {
        return Err(crate::Exit::Fail.error("waveform difference exceeds tolerance"));
    }
    Ok(())
}
