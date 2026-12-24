//! `zams check si`: grade a file of measured intervals with the [`si`] core.
use super::si::{Finding, Interval, Mask, SiBatch, SiError, Verdict};
use crate::{
    outcome::{self, Check, Exit, Located},
    Result,
};
use std::{
    collections::BTreeSet,
    io::{Read, Write},
    path::Path,
};
use zams_cli::cosim_config::reader::Json;

/// Supported metrics and the unit in which each is declared and reported.
const METRICS: [(&str, &str); 5] = [
    ("passivity", "1"),
    ("tdr", "ohm"),
    ("eye_height", "V"),
    ("eye_width", "s"),
    ("zmask", "ohm"),
];

struct Measurement {
    name: String,
    unit: &'static str,
    interval: Interval,
    mask: Mask,
}

fn invalid(e: SiError) -> Box<dyn std::error::Error> {
    Exit::from_code(Some(e.exit_code())).error(e)
}

fn mask(j: &mut Json<'_>) -> Result<Mask> {
    let (mut lower, mut upper) = (None, None);
    j.object(|key, j| {
        match key {
            "lower" => lower = Some(j.finite()?),
            "upper" => upper = Some(j.finite()?),
            _ => return Err(format!("unknown mask field {key:?}").into()),
        }
        Ok(())
    })?;
    match (lower, upper) {
        (Some(lo), Some(hi)) => Mask::two_sided(lo, hi),
        (Some(lo), None) => Mask::at_least(lo),
        (None, Some(hi)) => Mask::at_most(hi),
        // An unbounded mask would pass every measurement.
        (None, None) => return Err("mask requires lower and/or upper".into()),
    }
    .map_err(invalid)
}

fn measurement(j: &mut Json<'_>) -> Result<Measurement> {
    let (mut name, mut metric, mut interval, mut limits) = (None, None, None, None);
    j.object(|key, j| {
        match key {
            "name" => name = Some(j.string()?),
            "metric" => {
                let value = j.string()?;
                metric = Some(
                    *METRICS
                        .iter()
                        .find(|(known, _)| *known == value)
                        .ok_or_else(|| format!("unknown SI metric {value:?}"))?,
                );
            }
            "interval" => {
                let bounds = j.array(|j| j.finite())?;
                let [lo, hi] = bounds[..] else {
                    return Err("interval requires [lo, hi]".into());
                };
                interval = Some(Interval::new(lo, hi).map_err(invalid)?);
            }
            "mask" => limits = Some(mask(j)?),
            _ => return Err(format!("unknown measurement field {key:?}").into()),
        }
        Ok(())
    })?;
    let (metric, unit) = metric.ok_or("missing metric")?;
    let name = name.unwrap_or_else(|| metric.to_owned());
    if name.trim().is_empty() || name.contains(char::is_control) {
        return Err("expected a nonempty measurement name without control characters".into());
    }
    Ok(Measurement {
        name,
        unit,
        interval: interval.ok_or("missing interval")?,
        mask: limits.ok_or("missing mask")?,
    })
}

fn document(j: &mut Json<'_>) -> Result<SiBatch> {
    let mut version = None;
    let mut measurements = Vec::new();
    j.object(|key, j| {
        match key {
            "schema_version" => version = Some(j.schema_version(&[1])?),
            "measurements" => measurements = j.array(measurement)?,
            _ => return Err(format!("unknown SI field {key:?}").into()),
        }
        Ok(())
    })?;
    if version.is_none() {
        return Err("missing schema_version (expected 1)".into());
    }
    if !j.rest().is_empty() || measurements.is_empty() {
        return Err("expected one document with a nonempty measurements array".into());
    }
    let mut names = BTreeSet::new();
    let mut batch = SiBatch::new();
    for m in measurements {
        if !names.insert(m.name.clone()) {
            return Err(format!("duplicate measurement name {:?}", m.name).into());
        }
        batch.grade(m.name, m.interval, m.mask, m.unit);
    }
    Ok(batch)
}

/// Report the interval end closest to, or furthest beyond, a mask edge.
fn check(f: &Finding) -> Check {
    let mut c = Check::new(&f.name, "si", Exit::from_code(Some(f.verdict.exit_code())));
    let below = f.mask.lower.map(|lo| (f.interval.lo - lo, f.interval.lo));
    let above = f.mask.upper.map(|hi| (hi - f.interval.hi, f.interval.hi));
    if let Some((margin, value)) = below
        .into_iter()
        .chain(above)
        .min_by(|a, b| a.0.total_cmp(&b.0))
    {
        c.value = Some(value);
        c.margin = Some(margin);
    }
    (c.min, c.max, c.unit) = (f.mask.lower, f.mask.upper, Some(f.unit));
    let relation = match f.verdict {
        Verdict::Pass => return c,
        Verdict::Fail => "is outside",
        Verdict::Inconclusive => "straddles",
    };
    let edge = |v: Option<f64>, open: &str| v.map_or(open.to_owned(), |v| format!("{v:e}"));
    c.reason = Some(format!(
        "[{:e}, {:e}] {unit} {relation} mask [{}, {}] {unit}",
        f.interval.lo,
        f.interval.hi,
        edge(f.mask.lower, "-inf"),
        edge(f.mask.upper, "inf"),
        unit = f.unit,
    ));
    c
}

/// Largest SI measurement file accepted; real batches are a few kilobytes.
const MAX_SI_BYTES: u64 = 64 * 1024 * 1024;

/// Read a regular file of at most [`MAX_SI_BYTES`] into one string.
fn read(path: &Path) -> Result<String> {
    let cannot =
        |e: &dyn std::fmt::Display| outcome::input(format!("cannot read {}: {e}", path.display()));
    let file = super::input(path).map_err(|e| outcome::input(e.to_string()))?;
    let len = file.metadata().map_err(|e| cannot(&e))?.len();
    if len > MAX_SI_BYTES {
        return Err(cannot(&format!("file exceeds {MAX_SI_BYTES} bytes")));
    }
    let mut text = String::new();
    file.take(MAX_SI_BYTES + 1)
        .read_to_string(&mut text)
        .map_err(|e| cannot(&e))?;
    if text.len() as u64 > MAX_SI_BYTES {
        return Err(cannot(&format!("file exceeds {MAX_SI_BYTES} bytes")));
    }
    Ok(text)
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) =
        crate::parse_flags_with_inputs(args, &["--json"], |_, _| false, |_| Ok("FILE.json"))?
    else {
        writeln!(outcome::stdout(), "{}", super::HELP)?;
        return Ok(());
    };
    let path = Path::new(
        flags
            .get("FILE.json")
            .ok_or("check si requires FILE.json (see --help)")?,
    );
    outcome::phase(Exit::Input);
    let text = read(path)?;
    let mut json = Json::new(&text, "SI measurements");
    let batch = document(&mut json)
        .map_err(|e| outcome::input(format!("{}: {}: {e}", path.display(), json.pointer())))?;

    let count = |v| batch.findings.iter().filter(|f| f.verdict == v).count();
    let (total, passed) = (batch.findings.len(), count(Verdict::Pass));
    let findings: Vec<_> = batch.findings.iter().map(Finding::to_json).collect();
    outcome::field("findings", format!("[{}]", findings.join(",")));
    outcome::field("total", total.to_string());
    outcome::field("passed", passed.to_string());
    outcome::field("failed", count(Verdict::Fail).to_string());
    outcome::field("inconclusive", count(Verdict::Inconclusive).to_string());
    for f in &batch.findings {
        let c = check(f);
        if !outcome::json() {
            write!(outcome::stdout(), "{} {}", c.exit.status(true), c.name)?;
            if let Some(reason) = &c.reason {
                write!(outcome::stdout(), " {reason}")?;
            }
            writeln!(outcome::stdout())?;
        }
        if let Some(reason) = &c.reason {
            let (code, severity) = match f.verdict {
                Verdict::Fail => ("SI_MASK_VIOLATION", "error"),
                _ => ("SI_MASK_STRADDLED", "warning"),
            };
            let loc = Located {
                file: Some(path),
                object: Some(&c.name),
                ..Default::default()
            };
            outcome::report().diagnostic_at(code, severity, loc, &format!("{} {reason}", c.name));
        }
        outcome::check(c);
    }
    if !outcome::json() {
        let overall = Exit::from_code(Some(batch.exit())).status(true);
        writeln!(outcome::stdout(), "{overall}: {passed} of {total} passed")?;
    }
    Ok(())
}
