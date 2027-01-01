//! Post-processing uses only the selected run's recorded binary64 samples.
//! Even accepted-grid power replay has linear terminals, since the recording
//! omits the internal stages used for online quadratic interpolation.
use super::{column, find_column, Flags, Recording, Window};
use crate::{
    measure::{Measure, Operand, Sample},
    number, quoted, Result,
};
use std::io::Write as _;
use std::{fs::File, io, ops::Range, path::Path};
use zams_cli::crossing_contract::ArcKind;
use zams_cli::zwf::TreeSpan;

mod adc;
mod eye;
mod four;
pub(super) use four::spectral_delta;

// Prefer an explicitly recorded differential column. Otherwise subtract its
// two terminals at each endpoint, as the online measurement reader does.
struct Probe {
    label: String,
    terminals: Option<[String; 2]>,
    typed_device: Option<String>,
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
    probe_label(&label).unwrap_or(label)
}

pub(super) fn probe_label(label: &str) -> Option<String> {
    crate::probe_core::Signal::parse(label, "tran", &terminal_name, &terminal_name)
        .ok()
        .map(|signal| signal.label())
}

// A recorded SV pin is a literal, case-sensitive column, including any
// hierarchy and bit select. It has no corresponding analog circuit unknown.
fn measurement_probe(text: &str, analysis: &str) -> Result<crate::probe_core::Signal> {
    if let Some(pin) = text
        .strip_prefix("d(")
        .or_else(|| text.strip_prefix("D("))
        .and_then(|pin| pin.strip_suffix(')'))
    {
        let pin = pin.trim();
        crate::deck::probe::validate_name(pin, "digital pin")?;
        return Ok(crate::probe_core::Signal {
            probe: crate::deck::Probe::Device(format!("d({pin})")),
            negative: None,
            component: crate::probe_core::Component::Real,
        });
    }
    Measure::probe(text, analysis, &terminal_name, &terminal_name)
}

fn open_probes(file: File, wanted: &[String]) -> io::Result<Recording> {
    Recording::open_filtered_by(
        file,
        |label| {
            wanted
                .iter()
                .any(|p| p == label || super::hierarchy_match(p, label))
        },
        canonical_label,
    )
}

impl Probe {
    fn new(label: String) -> Self {
        let terminals = label
            .strip_prefix("v(")
            .and_then(|s| s.strip_suffix(')'))
            .and_then(|s| s.split_once(','))
            .map(|(a, b)| [format!("v({})", a.trim()), format!("v({})", b.trim())]);
        // Measurements bind device operands as @device[param]. RAW names
        // include the electrical type, while native recordings can be bare.
        let typed_device = if label.starts_with('@') {
            crate::wave::raw::Observable::parse(&label)
                .ok()
                .map(|obs| obs.canonical_name())
                .filter(|name| name != &label)
        } else {
            None
        };
        Self {
            label,
            terminals,
            typed_device,
        }
    }
    fn resolve(&mut self, r: &Recording) -> Result<Input> {
        let index = if let Some([a, b]) = &self.terminals {
            let Some(i) = find_column(r, &self.label)? else {
                return Ok(Input(terminal(r, a)?, terminal(r, b)?));
            };
            Some(i)
        } else if let Some(typed) = &self.typed_device {
            match find_column(r, &self.label)? {
                Some(i) => Some(i),
                None => terminal(r, typed)?,
            }
        } else {
            terminal(r, &self.label)?
        };
        if let Some(i) = index {
            self.label.clone_from(&r.labels()[i]);
        }
        Ok(Input(index, None))
    }
}

fn is_ground(name: &str) -> bool {
    matches!(name, "0" | "v(0)" | "v(gnd)") || name.eq_ignore_ascii_case("gnd")
}

fn bare_voltage(name: &str) -> Option<String> {
    if is_ground(name) || name.contains(['(', ')']) {
        return None;
    }
    probe_label(&format!("v({name})"))
}

fn terminal(r: &Recording, name: &str) -> Result<Option<usize>> {
    match column(r, name) {
        Ok(index) => Ok(Some(index)),
        Err(_) if is_ground(name) => Ok(None),
        Err(e) => Err(e),
    }
}

#[derive(Clone, Copy, Default, PartialEq)]
struct Input(Option<usize>, Option<usize>);
impl Input {
    fn samples(self, r: &mut Recording, rows: Range<u64>) -> io::Result<Vec<f64>> {
        let mut values = if let Some(c) = self.0 {
            r.samples(c, rows.clone())?
        } else {
            vec![0.; (rows.end - rows.start) as usize]
        };
        if let Some(c) = self.1 {
            Self::subtract(&mut values, &r.samples(c, rows)?)?;
        }
        Ok(values)
    }

    fn subtract(values: &mut [f64], negative: &[f64]) -> io::Result<()> {
        for (v, &n) in values.iter_mut().zip(negative) {
            let difference = *v - n;
            if difference.is_infinite() && v.is_finite() && n.is_finite() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "differential probe subtraction overflow",
                ));
            }
            *v = difference;
        }
        Ok(())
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
                } else if incoming && self.1.is_some() {
                    // A differential trigger can arrive within the roundoff
                    // of either terminal. Keep those blocks for measurement.
                    let scale = lo.abs().max(hi.abs()).max(nlo.abs()).max(nhi.abs());
                    let band = ArcKind::Tran.roundoff(scale);
                    (a - band, b + band)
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

enum RunTemperature {
    Unspecified,
    Fixed(f64),
    Mixed,
}

// Measurement operands must be bound before we know the probe projection.
// Only a temp coordinate preceding time_s supplies an operating temperature.
fn run_temperature(file: &mut File, run: Option<u64>) -> Result<RunTemperature> {
    let mut axes = zams_cli::zwf::Reader::open_filtered_by(
        file,
        |label| matches!(label, "time_s" | "temp") || label.starts_with("temp("),
        std::convert::identity,
    )?;
    let run = selected_run(axes.run_count(), run)?;
    let coordinates = &axes.labels()[..axes.time_column()?];
    let Some(col) = coordinates.iter().position(|l| l == "temp") else {
        return Ok(if coordinates.is_empty() {
            RunTemperature::Unspecified
        } else {
            RunTemperature::Mixed
        });
    };
    let rows = axes.run_rows(run)?;
    if rows.is_empty() {
        return Ok(RunTemperature::Unspecified);
    }
    let temp = axes.samples(col, rows.start..rows.start + 1)?[0];
    Ok(if temp.is_finite() {
        RunTemperature::Fixed(temp)
    } else {
        RunTemperature::Unspecified
    })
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
    let mut file = crate::source_text::open_input_file(path)?;
    let measure = if command == "meas" {
        let card = get("--meas")?.trim();
        let body = card
            .split_once(char::is_whitespace)
            .filter(|(op, _)| {
                op.eq_ignore_ascii_case(".meas") || op.eq_ignore_ascii_case(".measure")
            })
            .map_or(card, |(_, s)| s);
        let mut env = std::collections::BTreeMap::new();
        let references_temperature = |s: &str| {
            ["temp", "temper"]
                .iter()
                .any(|name| crate::expr::references_name(s, name))
        };
        let temperature = if references_temperature(body) {
            run_temperature(&mut file, run)?
        } else {
            RunTemperature::Unspecified
        };
        if let RunTemperature::Fixed(temp) = temperature {
            env.insert("temp".into(), temp);
            env.insert("temper".into(), temp);
        }
        let spec = Measure::parse_operands(
            body,
            |_, _| {
                |_, _, s| {
                    if matches!(temperature, RunTemperature::Mixed) && references_temperature(s) {
                        return Err(
                            "temper requires a common operating temperature across cosim islands"
                                .into(),
                        );
                    }
                    crate::front::measurement_value(s, &env, None, crate::expr::measurement_scalar)
                }
            },
            measurement_probe,
        )?;
        if spec.analysis != "tran" {
            return Err("wave meas requires a transient measurement".into());
        }
        Some(spec)
    } else {
        None
    };
    let mut probes = if let Some(m) = &measure {
        m.signals().map(|s| s.map(|s| Probe::new(s.label())))
    } else {
        let label = canonical_label(get("--probe")?.trim().to_owned());
        [
            Some(Probe::new(label)),
            flags
                .get("--strobe")
                .or_else(|| flags.get("--input"))
                .map(|s| Probe::new(canonical_label(s.clone()))),
            None,
        ]
    };
    let mut wanted = vec!["time_s".to_owned()];
    for p in probes.iter().flatten() {
        wanted.push(p.label.clone());
        wanted.extend(p.typed_device.iter().cloned());
        if let Some(pair) = &p.terminals {
            wanted.extend_from_slice(pair);
        }
    }
    let mut r = open_probes(file, &wanted)?;
    let run = selected_run(r.run_count(), run)?;
    let rows = window.sampled_rows(&mut r, run)?;
    if rows.is_empty() {
        return Err("empty waveform window".into());
    }
    let mut inputs = [Input::default(); 3];
    inputs[0] = Input(Some(r.time_column()?), None);
    for (slot, probe) in inputs[1..].iter_mut().zip(&mut probes) {
        if let Some(p) = probe {
            *slot = p.resolve(&r)?;
        }
    }
    let prune = !flags.contains_key("--no-prune");
    if let Some(m) = measure {
        let mut reading = m.accumulator();
        let mut segments = Segments::new(rows, inputs);
        segments.measure = Some((
            &m,
            match &mut probes[2] {
                Some(p) => p.resolve(&r)?,
                None => Input::default(),
            },
        ));
        segments.keep_incoming_slope = m.is_derivative();
        // Keep one incoming chord until we have seen the other side of a
        // possible jump. The two limits can straddle a recording block.
        let mut pending: Option<(Sample, Sample)> = None;
        while let Some(block) = segments.next_block(&mut r, |r, span| {
            if !prune {
                return Ok(true);
            }
            if let Some((_, (time, _))) = pending {
                if inputs[0]
                    .bounds(r, span, false)?
                    .is_some_and(|(lo, hi)| lo <= time && time <= hi)
                {
                    return Ok(true);
                }
            }
            reading.may_contribute(|index| inputs[index].bounds(r, span, true))
        })? {
            for (mut left, right) in block {
                if !m.is_derivative() {
                    reading.record_segment(left, right);
                    continue;
                }
                if let Some((start, mut end)) = pending {
                    if end == left && left.0 == right.0 {
                        crate::measure::snap_derivative_limit(start, &mut left.1, right);
                        end = left;
                    }
                    reading.record_segment(start, end);
                }
                pending = Some((left, right));
            }
        }
        if let Some((left, right)) = pending {
            reading.record_segment(left, right);
        }
        let result = reading.finish();
        let value = result
            .as_ref()
            .map_or_else(|_| "null".into(), |(_, v)| format!("{v:.17e}"));
        writeln!(
            crate::outcome::stdout(),
            "{{{}\"measurements\":{{{}:{value}}}}}",
            crate::JSON_V1_PREFIX,
            quoted(&m.name)
        )?;
        result.map_err(|e| crate::Exit::Inconclusive.error(e))?;
    } else if command == "linearity" || command == "fft" && flags.contains_key("--bin") {
        adc::run(command, flags, &mut r, rows, inputs)?;
    } else if command == "fft" {
        if flags.keys().any(|k| {
            !matches!(
                k.as_str(),
                "--wave-in"
                    | "--probe"
                    | "--run"
                    | "--start"
                    | "--end"
                    | "--sample-rate"
                    | "--threads"
            )
        }) {
            return Err("ADC spectrum options require --bin".into());
        }
        let rate = number("--sample-rate", get("--sample-rate")?)?;
        four::fft_report(&mut r, rows, inputs[1], get("--probe")?, rate)?;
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
        crate::outcome::check(crate::outcome::Check::new(
            &probes[0].as_ref().unwrap().label,
            "soa",
            if value.abs() > limit {
                crate::Exit::Fail
            } else {
                crate::Exit::Ok
            },
        ));
        writeln!(crate::outcome::stdout(), "{{{}\"sampled_grid\": true,\"probe\":{},\"time_s\":{t},\"value\":{value},\"peak_abs\":{},\"limit\":{limit},\"violated\":{}}}",
            crate::JSON_V1_PREFIX, quoted(&probes[0].as_ref().unwrap().label), value.abs(), value.abs() > limit)?;
    }
    Ok(())
}

// Each right endpoint owns exactly one segment. On a gap restore its actual
// predecessor without feeding the skipped interval into the accumulator.
struct Segments<'a> {
    rows: Range<u64>,
    inputs: [Input; 3],
    measure: Option<(&'a Measure, Input)>,
    block: Vec<(Input, Vec<f64>, Vec<f64>)>,
    previous: Option<Sample>,
    next: u64,
    keep_incoming_slope: bool,
}
impl Segments<'_> {
    fn new(rows: Range<u64>, inputs: [Input; 3]) -> Self {
        Self {
            next: rows.start,
            keep_incoming_slope: false,
            rows,
            inputs,
            measure: None,
            block: Vec::with_capacity(3),
            previous: None,
        }
    }

    // Keep one copy of each requested signal for this block. A differential
    // can overwrite its positive terminal unless another input needs it raw.
    fn load(&mut self, r: &mut Recording, rows: &Range<u64>, input: Input) -> io::Result<usize> {
        if let Some(i) = self.block.iter().position(|(key, ..)| *key == input) {
            return Ok(i);
        }
        let mut scales = Vec::new();
        let values = match input {
            Input(None, None) => Vec::new(),
            Input(Some(c), None) => r.samples(c, rows.clone())?,
            Input(positive, Some(n)) => {
                let mut values = match positive {
                    None => vec![0.; (rows.end - rows.start) as usize],
                    Some(p)
                        if self.inputs.iter().any(|&other| {
                            other.1 == Some(p) || (other != input && other.0 == Some(p))
                        }) =>
                    {
                        let i = self.load(r, rows, Input(Some(p), None))?;
                        self.block[i].1.clone()
                    }
                    Some(p) => r.samples(p, rows.clone())?,
                };
                let i = self.load(r, rows, Input(Some(n), None))?;
                if self.measure.is_some() {
                    scales = values
                        .iter()
                        .zip(&self.block[i].1)
                        .map(|(p, n)| p.abs().max(n.abs()))
                        .collect();
                }
                Input::subtract(&mut values, &self.block[i].1)?;
                values
            }
        };
        let i = self.block.len();
        self.block.push((input, values, scales));
        Ok(i)
    }

    fn next_block(
        &mut self,
        r: &mut Recording,
        possible: impl FnMut(&mut Recording, TreeSpan) -> io::Result<bool>,
    ) -> io::Result<Option<impl Iterator<Item = (Sample, Sample)> + '_>> {
        self.block.clear();
        let Some(mut block) = r.next_matching_block(&mut self.rows, possible)? else {
            return Ok(None);
        };
        // A settled sample can open this block while its incoming limit fell
        // just short of the trigger in a skipped block. Recover its slope.
        if self.keep_incoming_slope && block.start > self.next {
            block.start -= 1;
        }
        let gap = block.start != self.next;
        self.next = block.end;
        let rows = block.start - u64::from(gap)..block.end;
        let [time, a, b] = self.inputs.map(|input| self.load(r, &rows, input));
        let measure = self.measure;
        let rhs = self.load(r, &rows, measure.map(|(_, rhs)| rhs).unwrap_or_default())?;
        let time = self.block[time?].1.iter().copied();
        let [mut a, mut b, mut rhs] = [a?, b?, rhs].map(|i| {
            let (_, values, scales) = &self.block[i];
            let mut scales = scales.iter().copied();
            values.iter().map(move |&value| Operand {
                value,
                scale: scales.next().unwrap_or(0.),
            })
        });
        // The clock is always recorded. Empty probe slices supply ground
        // without allocating or streaming a block of zeros.
        let mut samples = time.map(move |t| {
            let (a, b) = (a.next().unwrap_or_default(), b.next().unwrap_or_default());
            let values = measure.map_or([a.value, b.value], |(m, _)| {
                m.project_operands(t, [a, b, rhs.next().unwrap_or_default()])
            });
            (t, values)
        });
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

#[cfg(test)]
mod tests {
    use super::*;
    use zams_cli::zwf::Writer;

    // Each scan is serial. Run the same independent cases on real workers
    // and compare by case number, regardless of completion order.
    pub(super) fn four_way<T: Send + PartialEq + std::fmt::Debug>(
        job: impl Fn(usize, bool) -> T + Sync,
    ) {
        let run = |baseline, threads| {
            let barrier = std::sync::Barrier::new(threads);
            std::thread::scope(|scope| {
                let workers: Vec<_> = (0..threads)
                    .map(|id| {
                        let (barrier, job) = (&barrier, &job);
                        scope.spawn(move || {
                            barrier.wait();
                            (id..20)
                                .step_by(threads)
                                .map(|i| (i, job(i, baseline)))
                                .collect::<Vec<_>>()
                        })
                    })
                    .collect();
                workers
                    .into_iter()
                    .flat_map(|w| w.join().unwrap())
                    .collect::<std::collections::BTreeMap<_, _>>()
            })
        };
        let reference = run(true, 1);
        for (baseline, threads) in [(true, 20), (false, 1), (false, 20)] {
            let actual = run(baseline, threads);
            for i in 0..20 {
                assert_eq!(
                    actual[&i], reference[&i],
                    "case {i}, baseline={baseline}, {threads}T"
                );
            }
        }
    }

    #[test]
    fn issue_2138_differential_replay_preserves_infinite_block_bounds() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("bounds.zwf");
        let mut writer = Writer::new(
            File::create(&path)?,
            &["time_s".into(), "v(p)".into(), "v(n)".into()],
        )?;
        writer.row(&[0., 2., 1.])?;
        writer.row(&[1., f64::INFINITY, 1.])?;
        writer.finish()?;
        let mut r = Recording::open(File::open(path)?)?;
        let block = r.next_matching_block(&mut (0..2), |r, span| {
            let diff = |p, n| Input(Some(p), Some(n));
            assert_eq!(diff(1, 2).bounds(r, span, true)?, Some((1., f64::INFINITY)));
            assert_eq!(
                diff(2, 1).bounds(r, span, true)?,
                Some((f64::NEG_INFINITY, -1.))
            );
            Ok(true)
        })?;
        assert_eq!(block, Some(0..2));
        Ok(())
    }

    #[test]
    fn four_way_segment_endpoint_bits() -> Result<()> {
        const N: u64 = 8192;
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("segments.zwf");
        let row = |i: u64| {
            let p = [-0., 0., 1.25, -2., f64::from_bits(0x7ff8_0000_0000_0023)][i as usize % 5];
            [i as f64, p, (i % 7) as f64 - 3.]
        };
        let mut writer = Writer::new(
            File::create(&path)?,
            &["time_s".into(), "P".into(), "N".into()],
        )?;
        for i in 0..2 * N + 64 {
            writer.row(&row(i))?;
        }
        writer.finish()?;

        let t = Input(Some(0), None);
        let p = Input(Some(1), None);
        let n = Input(Some(2), None);
        let d = Input(p.0, n.0);
        let g = Input::default();
        let probes = [
            [p, g],
            [g, g],
            [p, p],
            [d, d],
            [d, p],
            [n, d],
            [d, Input(n.0, p.0)],
            [Input(None, n.0), n],
            [Input(p.0, p.0), t],
            [Input(t.0, p.0), Input(n.0, p.0)],
        ];
        four_way(|case, baseline| {
            let [a, b] = probes[case % probes.len()];
            let skip = case >= probes.len();
            let start = N - 31 + case as u64;
            let end = if skip { 2 * N } else { N } + 33;
            let bits = |(t, [a, b]): Sample| [t, a, b].map(f64::to_bits);
            let mut result = Vec::new();
            if baseline {
                let sample = |i| {
                    let row = row(i);
                    let value = |Input(pos, neg): Input| {
                        let x = pos.map_or(0., |c| row[c]);
                        neg.map_or(x, |c| x - row[c])
                    };
                    bits((row[0], [value(a), value(b)]))
                };
                for i in start..end {
                    if !skip || !(N..2 * N).contains(&i) {
                        result.push((sample(start.max(i - 1)), sample(i)));
                    }
                }
            } else {
                let mut r = Recording::open(File::open(&path).unwrap()).unwrap();
                let mut segments = Segments::new(start..end, [t, a, b]);
                while let Some(block) = segments
                    .next_block(&mut r, |r, span| {
                        Ok(!skip
                            || r.span_bounds(0, span, false)?
                                != Some((N as f64, (2 * N - 1) as f64)))
                    })
                    .unwrap()
                {
                    result.extend(block.map(|(left, right)| (bits(left), bits(right))));
                }
            }
            result
        });
        Ok(())
    }
}
