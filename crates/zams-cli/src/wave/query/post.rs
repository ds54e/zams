//! Post-processing uses only the selected run's recorded binary64 samples.
//! Even accepted-grid power replay has linear terminals, since the recording
//! omits the internal stages used for online quadratic interpolation.
use super::{column, Flags, Recording, Window};
use crate::{
    measure::{Measure, Sample},
    number, quoted, Result,
};
use std::{fs::File, io, ops::Range, path::Path};
use zams_cli::xwf2::TreeSpan;

mod eye;
mod four;

// Prefer an explicitly recorded differential column. Otherwise subtract its
// two terminals at each endpoint, as the online measurement reader does.
struct Probe {
    label: String,
    terminals: Option<[String; 2]>,
}
// A cosim island is a case-sensitive map key. Only the local SPICE
// name after the first dot is case-insensitive.
fn terminal_name(name: &str) -> String {
    match name.split_once('.') {
        Some((island, local)) => format!("{island}.{}", local.to_ascii_lowercase()),
        None => name.to_ascii_lowercase(),
    }
}

// Keep arbitrary XWF2 column names such as sweep axes in their original case.
pub(super) fn canonical_label(label: String) -> String {
    if let Ok(signal) =
        crate::measure::Signal::parse(&label, "tran", &terminal_name, &terminal_name)
    {
        return signal.label();
    }
    label
}
impl Probe {
    fn new(label: String) -> Self {
        let terminals = label
            .strip_prefix("v(")
            .and_then(|s| s.strip_suffix(')'))
            .and_then(|s| s.split_once(','))
            .map(|(a, b)| [format!("v({})", a.trim()), format!("v({})", b.trim())]);
        Self { label, terminals }
    }
    fn resolve(&self, r: &Recording) -> Result<Input> {
        if let Some([a, b]) = &self.terminals {
            if let Ok(index) = column(r, &self.label) {
                return Ok(Input(Some(index), None));
            }
            return Ok(Input(terminal(r, a)?, terminal(r, b)?));
        }
        Ok(Input(terminal(r, &self.label)?, None))
    }
}

fn is_ground(name: &str) -> bool {
    matches!(name, "0" | "v(0)" | "v(gnd)") || name.eq_ignore_ascii_case("gnd")
}

fn terminal(r: &Recording, name: &str) -> Result<Option<usize>> {
    match column(r, name) {
        Ok(index) => Ok(Some(index)),
        Err(_) if is_ground(name) => Ok(None),
        Err(e) => Err(e),
    }
}

#[derive(Clone, Copy, Default)]
struct Input(Option<usize>, Option<usize>);
impl Input {
    fn samples(self, r: &mut Recording, rows: Range<u64>) -> io::Result<Vec<f64>> {
        let mut values = if let Some(c) = self.0 {
            r.samples(c, rows.clone())?
        } else {
            vec![0.; (rows.end - rows.start) as usize]
        };
        if let Some(c) = self.1 {
            for (v, n) in values.iter_mut().zip(r.samples(c, rows)?) {
                let difference = *v - n;
                if difference.is_infinite() && v.is_finite() && n.is_finite() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "differential probe subtraction overflow",
                    ));
                }
                *v = difference;
            }
        }
        Ok(values)
    }

    fn bounds(
        self,
        r: &mut Recording,
        span: TreeSpan,
        incoming: bool,
    ) -> io::Result<Option<(f64, f64)>> {
        let mut bounds = |c| match c {
            Some(c) => r.span_bounds(c, span, incoming),
            None => Ok(Some((0., 0.))),
        };
        Ok(bounds(self.0)?
            .zip(bounds(self.1)?)
            .map(|((lo, hi), (nlo, nhi))| {
                let (a, b) = (lo - nhi, hi - nlo);
                if a.is_nan() || b.is_nan() {
                    (f64::NEG_INFINITY, f64::INFINITY)
                } else {
                    (a, b)
                }
            }))
    }
}

fn selected_run(count: u64, run: Option<u64>) -> Result<u64> {
    match run {
        None if count > 1 => Err("multi-run waveform requires an explicit --run".into()),
        _ => Ok(run.unwrap_or(0)),
    }
}

// Measurement operands must be bound before we know the probe projection.
// Only a temp coordinate preceding time_s supplies an operating temperature.
fn run_temperature(file: &mut File, run: Option<u64>) -> Result<Option<f64>> {
    let mut axes = zams_cli::xwf2::Reader::open_projected(file, &["temp".into(), "time_s".into()])?;
    let run = selected_run(axes.run_count(), run)?;
    let Some(col) = axes.labels()[..axes.time_column()?]
        .iter()
        .position(|l| l == "temp")
    else {
        return Ok(None);
    };
    let rows = axes.run_rows(run)?;
    if rows.is_empty() {
        return Ok(None);
    }
    let temp = axes.samples(col, rows.start..rows.start + 1)?[0];
    Ok(temp.is_finite().then_some(temp))
}

pub(super) fn run(
    command: &str,
    flags: &Flags,
    path: &Path,
    window: &Window,
    run: Option<u64>,
) -> Result<()> {
    if command == "eye" {
        return eye::run(flags, path, window, run);
    }
    let get = |key| {
        flags
            .get(key)
            .map(String::as_str)
            .ok_or_else(|| format!("missing {key}"))
    };
    let mut file = File::open(path)?;
    let measure = if command == "meas" {
        let card = get("--meas")?.trim();
        let body = card
            .split_once(char::is_whitespace)
            .filter(|(op, _)| {
                op.eq_ignore_ascii_case(".meas") || op.eq_ignore_ascii_case(".measure")
            })
            .map_or(card, |(_, s)| s);
        let mut env = std::collections::BTreeMap::new();
        if body.to_ascii_lowercase().contains("temp") {
            if let Some(temp) = run_temperature(&mut file, run)? {
                env.insert("temp".into(), temp);
                env.insert("temper".into(), temp);
            }
        }
        let spec = Measure::parse(body, terminal_name, terminal_name, |s| {
            crate::front::measurement_value(s, &env, None, crate::expr::measurement_scalar)
        })?;
        if spec.analysis != "tran" {
            return Err("wave meas requires a transient measurement".into());
        }
        Some(spec)
    } else {
        None
    };
    let probes = if let Some(m) = &measure {
        m.signals().map(|s| s.map(|s| Probe::new(s.label())))
    } else {
        let label = canonical_label(get("--probe")?.trim().to_owned());
        [Some(Probe::new(label)), None]
    };
    let mut wanted = vec!["time_s".to_owned()];
    for p in probes.iter().flatten() {
        wanted.push(p.label.clone());
        if let Some(pair) = &p.terminals {
            wanted.extend_from_slice(pair);
        }
    }
    let mut r = Recording::open_projected_by(file, &wanted, canonical_label)?;
    let run = selected_run(r.run_count(), run)?;
    let rows = window.rows(&mut r, run)?;
    if rows.is_empty() {
        return Err("empty waveform window".into());
    }
    let mut inputs = [Input::default(); 3];
    inputs[0] = Input(Some(r.time_column()?), None);
    for (slot, probe) in inputs[1..].iter_mut().zip(&probes) {
        if let Some(p) = probe {
            *slot = p.resolve(&r)?;
        }
    }
    let prune = !flags.contains_key("--no-prune");
    if let Some(m) = measure {
        let mut reading = m.accumulator();
        let mut segments = Segments::new(rows, inputs);
        while let Some(block) = segments.next_block(&mut r, |r, span| {
            if !prune {
                return Ok(true);
            }
            reading.may_contribute(|index| inputs[index].bounds(r, span, true))
        })? {
            for (left, right) in block {
                reading.record_segment(left, right);
            }
        }
        let (name, value) = reading.finish()?;
        println!(
            "{{{}\"measurements\":{{{}:{value:.17e}}}}}",
            crate::JSON_V1_PREFIX,
            quoted(name)
        );
    } else if command == "four" {
        let hz = number("--fundamental", get("--fundamental")?)?;
        let harmonics = flags
            .get("--harmonics")
            .map(|s| crate::integer(s))
            .transpose()?
            .unwrap_or(crate::four::DEFAULT_HARMONICS);
        four::report(
            &mut r,
            rows,
            inputs,
            &probes[0].as_ref().unwrap().label,
            hz,
            harmonics,
            prune,
        )?;
    } else {
        let limit = number("--limit", get("--limit")?)?;
        if limit < 0. {
            return Err("SOA limit must be nonnegative".into());
        }
        let (t, value) = peak(&mut r, rows, inputs[1], prune)?;
        println!("{{{}\"sampled_grid\": true,\"probe\":{},\"time_s\":{t},\"value\":{value},\"peak_abs\":{},\"limit\":{limit},\"violated\":{}}}",
            crate::JSON_V1_PREFIX, quoted(&probes[0].as_ref().unwrap().label), value.abs(), value.abs() > limit);
    }
    Ok(())
}

// Each right endpoint owns exactly one segment. On a gap restore its actual
// predecessor without feeding the skipped interval into the accumulator.
struct Segments {
    rows: Range<u64>,
    inputs: [Input; 3],
    previous: Option<Sample>,
    next: u64,
}
impl Segments {
    fn new(rows: Range<u64>, inputs: [Input; 3]) -> Self {
        Self {
            next: rows.start,
            rows,
            inputs,
            previous: None,
        }
    }
    fn next_block(
        &mut self,
        r: &mut Recording,
        possible: impl FnMut(&mut Recording, TreeSpan) -> io::Result<bool>,
    ) -> io::Result<Option<impl Iterator<Item = (Sample, Sample)> + '_>> {
        let Some(block) = r.next_matching_block(&mut self.rows, possible)? else {
            return Ok(None);
        };
        let gap = block.start != self.next;
        self.next = block.end;
        let rows = block.start - u64::from(gap)..block.end;
        let [time, a, b] = self.inputs.map(|p| p.samples(r, rows.clone()));
        let mut samples = time?
            .into_iter()
            .zip(a?)
            .zip(b?)
            .map(|((t, a), b)| (t, [a, b]));
        if gap {
            self.previous = samples.next();
        }
        Ok(Some(samples.map(|right| {
            (self.previous.replace(right).unwrap_or(right), right)
        })))
    }
}

fn peak(r: &mut Recording, mut rows: Range<u64>, signal: Input, prune: bool) -> Result<(f64, f64)> {
    // Legacy extrema omit NaNs. Only skip payloads if each source column
    // certifies finiteness. Differential bounds also cover subtraction overflow.
    let mut prune = prune;
    for col in [signal.0, signal.1].into_iter().flatten() {
        prune = prune && r.certifies_finite_samples(col)?;
    }
    let mut peak = None::<(u64, f64)>;
    while let Some(block) = r.next_matching_block(&mut rows, |r, span| {
        if !prune {
            return Ok(true);
        }
        Ok(signal
            .bounds(r, span, false)?
            .is_some_and(|(lo, hi)| peak.is_none_or(|(_, v)| lo.abs().max(hi.abs()) > v.abs())))
    })? {
        for (i, v) in signal.samples(r, block.clone())?.into_iter().enumerate() {
            if !v.is_finite() {
                return Err(format!(
                    "non-finite SOA sample {v} at row {}",
                    block.start + i as u64
                )
                .into());
            }
            if peak.is_none_or(|(_, old)| v.abs() > old.abs()) {
                peak = Some((block.start + i as u64, v));
            }
        }
    }
    let (row, v) = peak.ok_or("no sampled SOA peak")?;
    Ok((r.samples(r.time_column()?, row..row + 1)?[0], v))
}
