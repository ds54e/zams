//! Compact statistics for a single recording run. Decode one block at a time.
use super::{find_column, number, File, Recording, Result, Window};
use crate::{integer, parse_flags_with_inputs, quoted};
use std::ops::Range;
use zams_cli::json_envelope::{v1_header, Status};

const SCHEMA: &str = "zams.wave_summary/1";

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let json = args.iter().any(|a| a == "--json");
    match summarize(args) {
        Ok(Some(report)) => println!("{report}"),
        Ok(None) => println!("{}", super::HELP),
        Err(e) => {
            if json {
                let header = v1_header(Some(SCHEMA), Status::Error.label());
                println!(r#"{{{header},"error":{}}}"#, quoted(&e.to_string()));
            }
            return Err(e);
        }
    }
    Ok(())
}

fn summarize(args: Vec<String>) -> Result<Option<String>> {
    let Some(flags) = parse_flags_with_inputs(
        args,
        &[
            "--wave-in",
            "--signals",
            "--max-signals",
            "--from",
            "--to",
            "--run",
            "--json",
        ],
        |_, _| false,
        |_| Ok("--wave-in"),
    )?
    else {
        return Ok(None);
    };
    let path = flags.get("--wave-in").ok_or("missing waveform file")?;
    let limit: Option<usize> = flags.get("--max-signals").map(|v| integer(v)).transpose()?;
    if limit == Some(0) {
        return Err("--max-signals must be positive".into());
    }
    let run = flags
        .get("--run")
        .map(|v| integer(v))
        .transpose()?
        .unwrap_or(0);
    let bound = |key| flags.get(key).map(|v| number(key, v)).transpose();
    let window = Window {
        start: bound("--from")?,
        end: bound("--to")?,
    };
    let mut r = Recording::open(File::open(path)?)?;
    // XWF2 has column names, not analysis metadata. Like wave query, ignore
    // sweep coordinates preceding the independent variable.
    let (axis, analysis) = if let Ok(i) = r.time_column() {
        (i, "tran")
    } else if let Some(i) = r.labels().iter().rposition(|s| {
        matches!(
            s.as_str(),
            "frequency_hz" | "freq_hz" | "frequency" | "freq"
        )
    }) {
        (i, "ac")
    } else {
        (0, "dc")
    };
    let rows = if analysis == "tran" {
        window.sampled_rows(&mut r, run)?
    } else {
        sweep_window(&mut r, run, axis, window)?
    };
    if rows.is_empty() {
        return Err("no samples in waveform window".into());
    }
    let start = r.samples(axis, rows.start..rows.start + 1)?[0];
    let end = r.samples(axis, rows.end - 1..rows.end)?[0];
    if !start.is_finite() || !end.is_finite() {
        return Err("nonfinite waveform axis".into());
    }
    let selected = flags.get("--signals");
    let indices = if let Some(names) = selected {
        if let Some(index) = find_column(&r, names)? {
            vec![index]
        } else {
            crate::deck::probe::list(names)
                .map(|name| {
                    if let Some(index) = find_column(&r, name)? {
                        return Ok(index);
                    }
                    // Allow bare node names while preferring exact recorded labels.
                    find_column(&r, &format!("v({name})"))?
                        .ok_or_else(|| format!("unknown waveform column {name:?}").into())
                })
                .collect::<Result<Vec<_>>>()?
        }
    } else {
        (axis + 1..r.labels().len()).collect()
    };
    let mut signals = Vec::new();
    for col in indices {
        if col <= axis {
            return Err("select signals after the independent variable".into());
        }
        let mut stats = Stats::default();
        let mut at = rows.start;
        while at < rows.end {
            let next = r.block_end(at).min(rows.end);
            for v in r.samples(col, at..next)? {
                stats.add(v);
            }
            at = next;
        }
        signals.push((col, stats));
    }
    if selected.is_none() {
        signals.sort_by_key(|(col, s)| {
            (
                s.min == s.max && !s.bad,
                !r.labels()[*col].starts_with(['v', 'V']),
            )
        });
    }
    let total = signals.len();
    let mut items = Vec::new();
    for (col, stats) in signals.into_iter().take(limit.unwrap_or(8)) {
        let changes = stats.transitions(&mut r, col, rows.clone())?;
        items.push(stats.json(&r.labels()[col], changes));
    }
    let header = v1_header(Some(SCHEMA), Status::Pass.label());
    loop {
        let omitted = total - items.len();
        let report = format!(
            r#"{{{header},"analysis":"{analysis}","omitted_signals":{omitted},"points":{},"signals":[{}],"t_end":{end:?},"t_start":{start:?},"truncated":{}}}"#,
            rows.end - rows.start,
            items.join(","),
            omitted != 0
        );
        // Include the line terminator. An explicit limit opts out of the byte cap.
        if limit.is_some() || report.len() + 1 < 1200 || items.is_empty() {
            return Ok(Some(report));
        }
        items.pop();
    }
}

fn sweep_window(r: &mut Recording, run: u64, axis: usize, window: Window) -> Result<Range<u64>> {
    let rows = r.run_rows(run)?;
    let lo = window.start.unwrap_or(f64::MIN);
    let hi = window.end.unwrap_or(f64::MAX);
    let mut selected = 0..0;
    let mut at = rows.start;
    while at < rows.end {
        let next = r.block_end(at).min(rows.end);
        for x in r.samples(axis, at..next)? {
            if !x.is_finite() {
                return Err("nonfinite waveform axis".into());
            }
            if (lo..=hi).contains(&x) {
                if selected.is_empty() {
                    selected.start = at;
                } else if selected.end != at {
                    return Err("window spans disjoint sweep segments".into());
                }
                selected.end = at + 1;
            }
            at += 1;
        }
    }
    Ok(selected)
}

#[derive(Default)]
struct Stats {
    min: f64,
    max: f64,
    last: f64,
    bad: bool,
    count: u64,
    scale: f64,
    squares: f64,
}

impl Stats {
    fn add(&mut self, v: f64) {
        self.last = v;
        if !v.is_finite() {
            self.bad = true;
            return;
        }
        if self.count == 0 {
            self.min = v;
            self.max = v;
        } else {
            self.min = self.min.min(v);
            self.max = self.max.max(v);
        }
        self.count += 1;
        // Keep squares relative to the largest magnitude seen so far.
        if v.abs() > self.scale {
            self.squares *= (self.scale / v).powi(2);
            self.scale = v.abs();
        }
        if self.scale > 0. {
            self.squares += (v / self.scale).powi(2);
        }
    }

    // The threshold depends on the entire window. Revisit only the selected
    // columns, retaining one previous sample across block boundaries.
    fn transitions(&self, r: &mut Recording, col: usize, rows: Range<u64>) -> Result<u64> {
        const FLOOR: f64 = 1e-9;
        if self.max - self.min <= FLOOR {
            return Ok(0);
        }
        let threshold = (0.05 * self.max - 0.05 * self.min).max(FLOOR);
        let mut previous = f64::NAN;
        let mut changes = 0;
        let mut at = rows.start;
        while at < rows.end {
            let next = r.block_end(at).min(rows.end);
            for v in r.samples(col, at..next)? {
                if previous.is_finite() && v.is_finite() && (v - previous).abs() >= threshold {
                    changes += 1;
                }
                previous = v;
            }
            at = next;
        }
        Ok(changes)
    }

    fn json(&self, name: &str, changes: u64) -> String {
        let rms = self.scale * (self.squares / self.count as f64).sqrt();
        let swing = self.max - self.min;
        let stat = |x| {
            if self.count == 0 {
                "null".into()
            } else {
                compact(x)
            }
        };
        format!(
            r#"{{"clipped_or_nan":{},"final":{},"max":{},"min":{},"name":{},"rms":{},"swing":{},"transitions":{}}}"#,
            self.bad || !swing.is_finite(),
            compact(self.last),
            stat(self.max),
            stat(self.min),
            quoted(name),
            stat(rms),
            stat(swing),
            changes
        )
    }
}

fn compact(value: f64) -> String {
    if !value.is_finite() {
        return "null".into();
    }
    let rounded = format!("{value:.5e}").parse::<f64>().unwrap();
    // Decimal rounding of a value near f64::MAX can overflow.
    let n = if rounded.is_finite() { rounded } else { value };
    if n == 0. || (1e-4..1e6).contains(&n.abs()) {
        n.to_string()
    } else {
        format!("{n:e}")
    }
}
