//! Merge two time-ordered streams without accumulating the matching history.
use super::{number, vcd, Result};
use crate::{outcome, quoted, wave::raw::Destination, Exit};
use std::{
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet},
    io::{BufRead, BufReader, Write},
    path::Path,
};

struct Row {
    time: f64,
    order: (u128, u64),
    source: &'static str,
    name: String,
    value: String,
}

fn observation(
    input: &mut impl BufRead,
    previous: &mut Option<(u64, String)>,
) -> Result<Option<Row>> {
    let mut line = String::new();
    if input.read_line(&mut line)? == 0 {
        return Ok(None);
    }
    let mut parts = line
        .strip_suffix('\n')
        .ok_or("short observation")?
        .split('\t');
    let fs: u64 = parts.next().ok_or("missing time")?.parse()?;
    let name = parts.next().ok_or("missing signal")?;
    let value = parts.next().ok_or("missing value")?;
    zams_cli::cosim_config::reader::identifier(name)?;
    if parts.next().is_some()
        || value.is_empty()
        || previous
            .as_ref()
            .is_some_and(|(t, n)| fs < *t || fs == *t && n == name)
    {
        return Err("invalid or unordered observation".into());
    }
    if let Some(real) = value.strip_prefix('r') {
        if !f64::from_bits(crate::cosim::rnm::hex64(real)?).is_finite() {
            return Err("nonfinite observation".into());
        }
    } else if !value.bytes().all(|b| b"01xz".contains(&b)) {
        return Err("invalid observation bits".into());
    }
    *previous = Some((fs, name.to_owned()));
    Ok(Some(Row {
        time: fs as f64 / 1e15,
        order: (fs.into(), 0),
        source: "observe",
        name: name.into(),
        value: value.into(),
    }))
}

fn matches(pattern: &str, name: &str) -> bool {
    let (mut p, mut n, mut star, mut retry) = (0, 0, None, 0);
    let (pattern, name) = (pattern.as_bytes(), name.as_bytes());
    while n < name.len() {
        if pattern.get(p) == Some(&b'*') {
            p += 1;
            star = Some(p);
            retry = n;
        } else if pattern.get(p).is_some_and(|&c| c == b'?' || c == name[n]) {
            p += 1;
            n += 1;
        } else if let Some(i) = star {
            retry += 1;
            n = retry;
            p = i;
        } else {
            return false;
        }
    }
    pattern[p..].iter().all(|&b| b == b'*')
}

pub(super) fn query(mut args: impl Iterator<Item = String>) -> Result<()> {
    let mut flags = BTreeMap::new();
    let mut patterns = Vec::new();
    while let Some(k) = args.next() {
        if !matches!(
            k.as_str(),
            "--events"
                | "--observe"
                | "--signal"
                | "--start"
                | "--end"
                | "--edge"
                | "--dir"
                | "--out"
                | "--format"
        ) {
            return Err(format!("invalid event query option {k}").into());
        }
        let v = args
            .next()
            .filter(|s| !s.starts_with("--") && !s.is_empty())
            .ok_or_else(|| format!("missing value for {k}"))?;
        if k == "--signal" {
            patterns.push(v);
        } else if flags.insert(k.clone(), v).is_some() {
            return Err(format!("duplicate {k}").into());
        }
    }
    let get = |k: &str| flags.get(k).map(String::as_str);
    let time = |k: &str| get(k).map(|s| number(k, s)).transpose();
    let (start, end) = (
        time("--start")?.unwrap_or(0.),
        time("--end")?.unwrap_or(f64::INFINITY),
    );
    let dir = get("--dir");
    let edge = get("--edge").unwrap_or("any");
    let json = match get("--format") {
        None | Some("csv") => outcome::json(),
        Some("json") => true,
        _ => return Err("invalid query format".into()),
    };
    if start < 0.
        || start > end
        || !matches!(edge, "rising" | "falling" | "any")
        || !matches!(
            dir,
            None | Some("host" | "a2d" | "d2a" | "a2d_real" | "d2a_real" | "observe")
        )
    {
        return Err("invalid event query direction, edge or window".into());
    }
    let path = Path::new(get("--events").ok_or("missing --events")?);
    outcome::phase(Exit::Input);
    let (mut events, quantum) = vcd::Events::open(path, true)?;
    let mut obs = get("--observe")
        .map(|path| crate::source_text::open_input_file(Path::new(path)))
        .transpose()?
        .map(BufReader::new);
    if let Some(input) = &mut obs {
        let mut header = String::new();
        input.read_line(&mut header)?;
        if header != "#zams.observe/1\n" {
            return Err("invalid observation header".into());
        }
    }
    let mut output = if let Some(file) = get("--out") {
        let path =
            zams_cli::publish::regular_output_path(Path::new(file)).map_err(outcome::output)?;
        for k in ["--events", "--observe"] {
            if get(k).is_some_and(|p| Path::new(p).canonicalize().is_ok_and(|src| src == path)) {
                return Err(outcome::output("output would overwrite event input"));
            }
        }
        Some(Destination::new(path).map_err(outcome::output)?)
    } else {
        None
    };
    let mut stdout = std::io::stdout().lock();
    let mut sink = std::io::sink();
    let csv: &mut dyn Write = if let Some(o) = &mut output {
        &mut o.file
    } else if json {
        &mut sink
    } else {
        &mut stdout
    };
    writeln!(csv, "time_s,source,signal,old,new").map_err(outcome::output)?;
    let mut next = || -> Result<Option<Row>> {
        Ok(events.record()?.map(|(at, source, name, value)| Row {
            time: quantum.measure_seconds(at),
            // Preserve event ordering even when distinct Q64 values round
            // to the same binary64 number of seconds.
            order: {
                let unit = u128::from(quantum.fs());
                let sub = u128::from(at.0 as u64) * unit;
                ((at.0 >> 64) * unit + (sub >> 64), sub as u64)
            },
            source,
            name: name.into(),
            value,
        }))
    };
    let mut previous = None;
    let mut side = || {
        obs.as_mut()
            .map(|r| observation(r, &mut previous))
            .transpose()
            .map(Option::flatten)
    };
    let (mut a, mut b) = (next()?, side()?);
    let mut history = BTreeMap::new();
    let mut missing: BTreeSet<_> = patterns
        .iter()
        .filter(|s| !s.contains(['*', '?']))
        .cloned()
        .collect();
    let mut rows = Vec::new();
    let mut count = 0usize;
    while a.is_some() || b.is_some() {
        let Row {
            time,
            source,
            name,
            value,
            ..
        } = if a
            .as_ref()
            .is_some_and(|x| b.as_ref().is_none_or(|y| x.order <= y.order))
        {
            std::mem::replace(&mut a, next()?).unwrap()
        } else {
            std::mem::replace(&mut b, side()?).unwrap()
        };
        missing.remove(&name);
        let entry = history
            .entry((source, name.clone()))
            .or_insert_with(String::new);
        if source == "observe"
            && !entry.is_empty()
            && (entry.len() != value.len() || entry.starts_with('r') != value.starts_with('r'))
        {
            return Err("observation type or width changed".into());
        }
        let old = std::mem::replace(entry, value.clone());
        if time < start
            || time > end
            || dir.is_some_and(|d| d != source)
            || !patterns.is_empty() && !patterns.iter().any(|p| matches(p, &name))
        {
            continue;
        }
        if edge != "any" {
            let order = if source.ends_with("_real") || value.starts_with('r') {
                let real = |s: &str| {
                    u64::from_str_radix(s.trim_start_matches('r'), 16)
                        .ok()
                        .map(f64::from_bits)
                };
                real(&old)
                    .zip(real(&value))
                    .and_then(|(a, b)| a.partial_cmp(&b))
            } else if !old.is_empty()
                && old
                    .bytes()
                    .chain(value.bytes())
                    .all(|b| matches!(b, b'0' | b'1'))
            {
                // Both vectors have the same width, including leading zeroes.
                Some(old.cmp(&value))
            } else {
                // Scalar four-state edges include departure from a known
                // level and arrival at a known level. X to Z is neither.
                match (old.as_str(), value.as_str()) {
                    ("0", "x" | "z") | ("x" | "z", "1") => Some(Ordering::Less),
                    ("1", "x" | "z") | ("x" | "z", "0") => Some(Ordering::Greater),
                    _ => None,
                }
            };
            let wanted = if edge == "rising" {
                Ordering::Less
            } else {
                Ordering::Greater
            };
            if order != Some(wanted) {
                continue;
            }
        }
        // Keep typed binary64 words for validation and comparison. Render
        // observed reals as round-trippable decimals in both query formats.
        let display = |word: String| -> Result<String> {
            if let Some(hex) = word.strip_prefix('r').filter(|_| source == "observe") {
                Ok(f64::from_bits(crate::cosim::rnm::hex64(hex)?).to_string())
            } else {
                Ok(word)
            }
        };
        let (old, value) = (display(old)?, display(value)?);
        let field = if name.contains([',', '"']) {
            format!("\"{}\"", name.replace('"', "\"\""))
        } else {
            name.clone()
        };
        writeln!(csv, "{time:.17e},{source},{field},{old},{value}").map_err(outcome::output)?;
        if json && count < crate::machine::PREVIEW_ROWS {
            let old = if old.is_empty() {
                "null".into()
            } else {
                quoted(&old)
            };
            rows.push(format!(
                "[{time:.17e},{},{},{old},{}]",
                quoted(source),
                quoted(&name),
                quoted(&value)
            ));
        }
        count += 1;
    }
    if let Some(name) = missing.first() {
        return Err(format!("unknown literal signal {name:?}").into());
    }
    csv.flush().map_err(outcome::output)?;
    drop(stdout);
    if let Some(o) = output {
        Destination::publish_prefix(vec![o], true).map_err(outcome::output)?;
    }
    if json {
        writeln!(
            outcome::stdout(),
            r#"{{"analysis":"events","columns":["time_s","source","signal","old","new"],"rows":[{}],"stream_count":{count}}}"#,
            rows.join(",")
        )?;
    }
    Ok(())
}
