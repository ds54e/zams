//! `zams check si`: grade measured intervals, or intervals computed from a
//! fitted Touchstone channel, with the [`si`] core.
use super::si::{Finding, Interval, Mask, SiBatch, SiError, Verdict};
use super::si_channel::{self, ChannelSpec};
use crate::{
    outcome::{self, Check, Exit, Located},
    Result,
};
use std::{collections::BTreeSet, io::Write, path::Path};
use zams_cli::cosim_config::reader::Json;

/// Supported metrics and the unit in which each is declared and reported.
const METRICS: [(&str, &str); 5] = [
    ("passivity", "1"),
    ("tdr", "ohm"),
    ("eye_height", "V"),
    ("eye_width", "s"),
    ("zmask", "ohm"),
];

pub(super) struct Measurement {
    pub name: String,
    pub unit: &'static str,
    pub interval: Interval,
    pub mask: Mask,
}

pub(super) fn invalid(e: SiError) -> Box<dyn std::error::Error> {
    Exit::from_code(Some(e.exit_code())).error(e)
}

pub(super) fn mask(j: &mut Json<'_>) -> Result<Mask> {
    mask_with(
        j,
        |key, _| Err(format!("unknown mask field {key:?}").into()),
    )
}

/// Read mask edges, passing any other field to `other`.
pub(super) fn mask_with(
    j: &mut Json<'_>,
    mut other: impl FnMut(&str, &mut Json<'_>) -> Result<()>,
) -> Result<Mask> {
    let (mut lower, mut upper) = (None, None);
    j.object(|key, j| {
        match key {
            "lower" => lower = Some(j.finite()?),
            "upper" => upper = Some(j.finite()?),
            _ => other(key, j)?,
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

fn document(j: &mut Json<'_>) -> Result<(Vec<Measurement>, ChannelSpec)> {
    let mut version = None;
    let mut measurements = Vec::new();
    let mut channel = ChannelSpec::default();
    j.object(|key, j| {
        match key {
            "schema_version" => version = Some(j.schema_version(&[1])?),
            "measurements" => measurements = j.array(measurement)?,
            _ if channel.field(key, j)? => {}
            _ => return Err(format!("unknown SI field {key:?}").into()),
        }
        Ok(())
    })?;
    if version.is_none() {
        return Err("missing schema_version (expected 1)".into());
    }
    if !j.rest().is_empty() || (measurements.is_empty() && !channel.requested()) {
        return Err("expected one document with a nonempty measurements array".into());
    }
    Ok((measurements, channel))
}

fn grade(measurements: Vec<Measurement>) -> Result<SiBatch> {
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

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = crate::parse_flags_with_inputs(
        args,
        &["--json", "--channel"],
        |_, _| false,
        |_| Ok("FILE.json"),
    )?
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
    let text = super::input_text(path).map_err(|e| outcome::input(e.to_string()))?;
    let mut json = Json::new(&text, "SI measurements");
    let parsed = document(&mut json).and_then(|(mut measurements, mut channel)| {
        if let Some(file) = flags.get("--channel") {
            channel.select(file.into());
        } else {
            channel.resolve(path.parent().unwrap_or(Path::new("")));
        }
        if channel.requested() {
            measurements.extend(si_channel::measure(&channel)?);
        }
        grade(measurements)
    });
    let batch = parsed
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
