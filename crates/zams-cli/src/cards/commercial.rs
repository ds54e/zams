//! Normalize commercial cards while the physical source site is available.
use super::{split, take_scalar_option, Cards};
use crate::{front::located, Result};

// Read only after conditional includes and alter overlays have been selected.
pub(crate) fn hierarchy_option(cmd: &str, args: &str) -> bool {
    (cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options"))
        && args
            .split(|c: char| c.is_whitespace() || c == ',' || c == '=')
            .any(|field| field.eq_ignore_ascii_case("parhier"))
}

pub(crate) fn global_precedence(args: &str) -> Result<bool> {
    let (_, mode) = take_scalar_option(args, "parhier")?;
    match mode.map(str::to_ascii_lowercase).as_deref() {
        Some("local") => Ok(false),
        Some("global") => Ok(true),
        _ => Err("expected parhier=local or global".into()),
    }
}

pub(super) fn lower(cards: &mut Cards) -> Result<()> {
    let ac = cards.lines.iter().find_map(|line| {
        let (cmd, args) = split(&line.text);
        cmd.eq_ignore_ascii_case(".ac").then(|| args.to_string())
    });
    let mut vectors = vec![];
    for (i, line) in cards.lines.iter_mut().enumerate() {
        if let Some(sources) = lower_card(line, ac.as_deref(), &mut cards.inputs)? {
            vectors.push((i, sources));
        }
    }
    for (i, sources) in vectors.into_iter().rev() {
        cards.lines.splice(i..=i, sources);
    }
    Ok(())
}

pub(crate) fn lower_card(
    line: &mut zams_solve::SpiceLine,
    ac: Option<&str>,
    inputs: &mut std::collections::BTreeSet<std::path::PathBuf>,
) -> Result<Option<Vec<zams_solve::SpiceLine>>> {
    let (cmd, args) = split(&line.text);
    match cmd.to_ascii_lowercase().as_str() {
        ".model" if args.is_empty() => return Err(located(line, "missing model name").into()),
        ".vec" => {
            let (name, rest) = super::file_arg(args)?;
            if !rest.is_empty() {
                return Err(located(line, "unsupported .vec arguments").into());
            }
            let origin = line.source.as_ref().ok_or("missing .vec input site")?;
            let path = origin
                .file
                .parent()
                .unwrap_or(std::path::Path::new("."))
                .join(name);
            let path =
                crate::source_text::canonicalize_input(&path).map_err(|e| located(line, e))?;
            let mut sources = vector(&path).map_err(|e| located(line, e))?;
            for card in &mut sources {
                card.source.clone_from(&line.source);
            }
            inputs.insert(path);
            return Ok(Some(sources));
        }
        name if name.starts_with(['v', 'i']) && args.to_ascii_lowercase().contains("pat") => {
            if let Some(text) = pat(&line.text).map_err(|e| located(line, e))? {
                line.text = text;
            }
        }
        ".biaschk" => line.text = format!(".assert {args}"),
        ".lstb" => {
            let (args, mode) = take_scalar_option(args, "mode")?;
            let (args, source) = take_scalar_option(&args, "vsource")?;
            let mut words = source.into_iter().chain(args.split_whitespace());
            let probe = words
                .next()
                .ok_or_else(|| located(line, "missing .lstb probe"))?;
            let mut rest = words.collect::<Vec<_>>();
            let pair = if rest.first().is_some_and(|s| s.starts_with(['v', 'V'])) {
                format!("{probe} {}", rest.remove(0))
            } else {
                probe.into()
            };
            if let Some(mode) = mode {
                let mode = mode.to_ascii_lowercase();
                if !(mode.starts_with("sin") && !pair.contains(' ')
                    || mode.starts_with("dif") && pair.contains(' '))
                {
                    return Err(located(
                        line,
                        ".lstb requires mode=single or differential with matching voltage sources",
                    )
                    .into());
                }
            }
            let grid = if rest.is_empty() {
                ac.map(str::to_owned)
                    .ok_or_else(|| located(line, ".lstb requires an AC grid"))?
            } else {
                rest.join(" ")
            };
            line.text = format!(".stb {pair} {grid}");
        }
        _ => {}
    }
    Ok(None)
}

pub(super) fn mos_signal(label: &str) -> Result<Option<String>> {
    let Some((index, name)) = label.strip_suffix(')').and_then(|s| s.split_once('(')) else {
        return Ok(None);
    };
    let key = match index.to_ascii_lowercase().as_str() {
        "lx1" => "vbs",
        "lx2" => "vgs",
        "lx3" => "vds",
        "lx4" => "id",
        "lx7" => "gm",
        "lx8" => "gds",
        "lv9" => "vth",
        "lv10" => "vdsat",
        s if s.starts_with("lx") || s.starts_with("lv") => {
            return Err(format!("unsupported MOS output {label}").into())
        }
        _ => return Ok(None),
    };
    Ok(Some(format!("@{name}[{key}]")))
}

// Hold each bit until its boundary and interpolate only across the edge.
pub(crate) fn pattern(
    bits: &[u8],
    levels: [f64; 2],
    delay: f64,
    period: f64,
    rise: f64,
    fall: f64,
    repeat: bool,
) -> Result<String> {
    use std::fmt::Write;
    crate::limits::points("pattern PWL", bits.len().saturating_mul(2))?;
    if bits.is_empty()
        || !bits.iter().all(|b| matches!(b, b'0' | b'1'))
        || ![delay, period, rise, fall, levels[0], levels[1]]
            .iter()
            .all(|x| x.is_finite())
        || delay < 0.
        || period <= 0.
        || rise < 0.
        || fall < 0.
        || rise.max(fall) > period
    {
        return Err("invalid binary pattern or timing".into());
    }
    let first = levels[(bits[0] - b'0') as usize];
    let mut value = first;
    let mut wave = format!("PWL(0 {value}");
    // With a finite wrap edge, start the repeating suffix just after
    // that edge. The first cycle starts directly at the initial level.
    let wrap = if repeat && bits.first() != bits.last() {
        if bits[0] == b'1' {
            rise
        } else {
            fall
        }
    } else {
        0.
    };
    if wrap > 0. {
        write!(wave, " {wrap} {first}")?;
    }
    let offset = if repeat { 0. } else { delay };
    for (i, &bit) in bits.iter().enumerate().skip(1) {
        let next = levels[(bit - b'0') as usize];
        if value != next {
            let t = offset + i as f64 * period;
            let end = t + if bit == b'1' { rise } else { fall };
            write!(wave, " {t} {value} {end} {next}")?;
            value = next;
        }
    }
    let stop = offset + bits.len() as f64 * period;
    write!(wave, " {stop} {value}")?;
    if wrap > 0. {
        write!(wave, " {} {first}", stop + wrap)?;
    }
    wave.push(')');
    if repeat {
        write!(wave, " r={wrap} td={delay}")?;
    }
    Ok(wave)
}

fn pat(text: &str) -> Result<Option<String>> {
    use crate::expr::scalar;
    let mut words = text.splitn(2, |c: char| c.is_whitespace());
    let name = words.next().unwrap();
    let (a, tail) = split(words.next().unwrap_or("").trim());
    let (b, args) = split(tail);
    if !args.get(..3).is_some_and(|s| s.eq_ignore_ascii_case("pat")) {
        return Ok(None);
    }
    let fields = args[3..]
        .trim()
        .trim_matches(['(', ')'])
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|s| !s.is_empty())
        .collect::<Vec<_>>();
    let [high, low, delay, rise, fall, period, pattern_bits] = fields[..] else {
        return Err("expected PAT high low delay rise fall period bBITS".into());
    };
    let bits = pattern_bits.trim_start_matches(['b', 'B']);
    let wave = pattern(
        bits.as_bytes(),
        [scalar(low)?, scalar(high)?],
        scalar(delay)?,
        scalar(period)?,
        scalar(rise)?,
        scalar(fall)?,
        false,
    )?;
    Ok(Some(format!("{name} {a} {b} {wave}")))
}

fn vector(path: &std::path::Path) -> Result<Vec<zams_solve::SpiceLine>> {
    use crate::expr::scalar;
    use std::fmt::Write;
    let text = crate::source_text::read_input_text(path, crate::source_text::MAX_DATA_BYTES)?;
    let mut names = vec![];
    let mut io = vec![];
    let mut radix = vec![];
    let mut times = vec![];
    let mut units = 1e-9;
    let mut levels = [0., 1.];
    let mut edges = [0., 0.];
    let mut period = None;
    for (i, raw) in text.lines().enumerate() {
        let line = raw.split(';').next().unwrap().trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        let (cmd, args) = split(line);
        let at = format!("{}:{}", path.display(), i + 1);
        let args = args.trim();
        match cmd.to_ascii_lowercase().as_str() {
            "vname" => names = args.split_whitespace().collect(),
            "io" => {
                io = args.split_whitespace().collect();
                if io.iter().any(|d| !d.eq_ignore_ascii_case("i")) {
                    return Err(format!("{at}: unsupported .vec compare column").into());
                }
            }
            "radix" => radix = args.split_whitespace().collect(),
            "tunit" => {
                units = match args.to_ascii_lowercase().as_str() {
                    "fs" => 1e-15,
                    "ps" => 1e-12,
                    "ns" => 1e-9,
                    "us" => 1e-6,
                    "ms" => 1e-3,
                    "s" => 1.,
                    _ => return Err(format!("{at}: unsupported tunit").into()),
                }
            }
            "vih" => levels[1] = scalar(args)?,
            "vil" => levels[0] = scalar(args)?,
            "trise" => edges[1] = scalar(args)?,
            "tfall" => edges[0] = scalar(args)?,
            "period" => period = Some(scalar(args)?),
            _ => {
                let (time, bits) = match period {
                    Some(dt) => (dt * times.len() as f64, line),
                    None => (scalar(cmd)?, args),
                };
                let bits = bits.split_whitespace().collect::<String>();
                if names.is_empty()
                    || bits.len() != names.len()
                    || !bits.bytes().all(|b| matches!(b, b'0' | b'1'))
                    || time < 0.
                    || times.last().is_some_and(|(t, _)| time <= *t)
                {
                    return Err(format!("{at}: invalid binary .vec row").into());
                }
                crate::limits::points(
                    ".vec PWL",
                    (times.len() + 1)
                        .saturating_mul(names.len())
                        .saturating_mul(2),
                )?;
                times.push((time, bits));
            }
        }
    }
    if times.is_empty()
        || io.len() != names.len()
        || radix.len() != names.len()
        || radix.iter().any(|&r| r != "1")
        || edges.iter().any(|x| *x < 0.)
    {
        return Err("expected binary .vec input columns with radix, io, vname and samples".into());
    }
    names
        .into_iter()
        .enumerate()
        .map(|(i, name)| {
            let mut wave = format!("Vvec_{name} {name} 0 PWL(");
            let mut last = None;
            let mut end = 0.;
            for (t, row) in &times {
                let bit = (row.as_bytes()[i] - b'0') as usize;
                let v = levels[bit];
                if let Some(old) = last {
                    if old == v {
                        continue;
                    }
                    if *t < end {
                        return Err("overlapping vector edges".into());
                    }
                    write!(wave, " {} {old}", t * units)?;
                    end = t + edges[bit];
                }
                write!(wave, " {} {v}", end * units)?;
                last = Some(v);
            }
            write!(
                wave,
                " {} {})",
                (end.max(times.last().unwrap().0) + 1.) * units,
                last.unwrap()
            )?;
            Ok(zams_solve::SpiceLine {
                text: wave,
                source: Some(zams_solve::SourceLine {
                    file: path.into(),
                    line: 1,
                }),
            })
        })
        .collect()
}
