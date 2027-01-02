//! Strict SPICE3 all-double RAW and swept PSF-ASCII. Only publish after
//! validating the whole stream, including plots after the selected one.
use super::*;
use crate::wave::raw::{check_metadata, header_field, metadata, trim_line};
use std::borrow::Cow;
use std::io::Read;
use zams_cli::zwf::{NoiseUnits, Writer as Wave};

const CAP: usize = 256 << 20;
const MAX_FIELDS: usize = 65535;

pub(super) fn import(mut args: impl Iterator<Item = String>) -> Result<()> {
    let path = args.next().ok_or("missing input waveform")?;
    if crate::help::is_help(&path) {
        writeln!(io::stdout(), "{HELP}")?;
        return Ok(());
    }
    let Some(flags) = parse_flags(args, &["--plot", "--out"])? else {
        return Err("expected wave import FILE --out FILE.zwf".into());
    };
    let plot = flags.get("--plot").map_or(Ok(0), |s| crate::integer(s))?;
    let dest = zams_cli::publish::regular_output_path(Path::new(
        flags.get("--out").ok_or("missing --out")?,
    ))
    .map_err(crate::outcome::output)?;
    if dest == zams_api::clean_canonicalize(Path::new(&path))? {
        return Err("output would overwrite input waveform".into());
    }
    let stage =
        Scratch::in_dir(dest.parent().ok_or("missing parent")?).map_err(crate::outcome::output)?;
    let tmp = stage.0.join("import");
    let file = crate::source_text::open_input_file(Path::new(&path))?;
    if file.metadata()?.len() > CAP as u64 {
        return Err("waveform exceeds 256 MiB".into());
    }
    let mut data = Vec::new();
    data.try_reserve_exact(file.metadata()?.len().min(CAP as u64) as usize)?;
    file.take(CAP as u64 + 1).read_to_end(&mut data)?;
    if data.len() > CAP {
        return Err("waveform exceeds 256 MiB".into());
    }
    // Only the leading header is text. Keep binary samples byte-for-byte.
    let mut bytes = data.strip_prefix(b"\xef\xbb\xbf").unwrap_or(&data);
    let mut index = 0;
    while !bytes.is_empty() {
        let target = (index == plot).then_some(tmp.as_path());
        if bytes.starts_with(b"Title:") {
            raw(&mut bytes, target)?;
        } else if bytes.starts_with(b"HEADER") {
            psf(&mut bytes, target)?;
        } else if bytes.starts_with(b"PSF-XL") || bytes.starts_with(b"PSFXL") {
            return Err("unsupported PSF-XL".into());
        } else {
            return Err("invalid RAW or unsupported binary PSF / PSF-XL".into());
        }
        bytes = bytes.trim_ascii_start();
        index += 1;
    }
    if index > 1 && !flags.contains_key("--plot") {
        return Err(format!(
            "waveform contains {index} plots; select one with --plot N (zero-based)"
        )
        .into());
    }
    if index <= plot {
        return Err(format!("missing plot {plot}").into());
    }
    fs::rename(tmp, &dest).map_err(crate::outcome::output)?;
    crate::outcome::artifact(&dest, &dest, true).map_err(crate::outcome::output)?;
    Ok(())
}

fn line_bytes<'a>(input: &mut &'a [u8]) -> Result<&'a [u8]> {
    let n = input
        .iter()
        .position(|&b| b == b'\n')
        .ok_or("truncated waveform line")?;
    if n > 1 << 20 {
        return Err("oversized waveform line".into());
    }
    let (a, b) = input.split_at(n + 1);
    *input = b;
    trim_line(a)
}

fn line<'a>(input: &mut &'a [u8]) -> Result<&'a str> {
    Ok(std::str::from_utf8(line_bytes(input)?)?.trim())
}
fn writer(path: Option<&Path>, labels: &[String], units: NoiseUnits) -> Result<Option<Wave<File>>> {
    if labels.is_empty() || labels.iter().collect::<BTreeSet<_>>().len() != labels.len() {
        return Err("empty or duplicate waveform columns".into());
    }
    path.map(|p| {
        Ok(Wave::with_noise_units(
            File::create(p).map_err(crate::outcome::output)?,
            labels,
            units,
        )?)
    })
    .transpose()
}
fn label(labels: &mut Vec<String>, name: &str, complex: bool) {
    if complex {
        labels.push(format!("real({name})"));
        labels.push(format!("imag({name})"));
    } else if name.eq_ignore_ascii_case("time") {
        labels.push("time_s".into())
    } else {
        labels.push(name.into())
    }
}
// A projected plot can contain just the input or just the output.
// Infer the units from whichever noise variables actually survived.
fn noise_column(name: &str, kind: &str, units: &mut Option<NoiseUnits>) -> Result<()> {
    let input = bare_noise_source(name, "inoise_");
    if !input && !name.starts_with("onoise_") {
        return Ok(());
    }
    let (base, integrated) = match kind.strip_suffix("-density") {
        Some(base) => (base, false),
        None if input || bare_noise_source(name, "onoise_") => (kind, true),
        None => return Ok(()),
    };
    let current = match base {
        "voltage" | "voltage^2" => false,
        "current" | "current^2" if input => true,
        "current" | "current^2" => return Err("expected voltage output noise".into()),
        _ => return Ok(()),
    };
    let squared = base.ends_with("^2");
    let stored = units.get_or_insert(NoiseUnits {
        current_input: current,
        squared,
        integrated,
    });
    if stored.squared != squared || stored.integrated != integrated {
        return Err("inconsistent RAW noise units".into());
    }
    stored.current_input |= current;
    Ok(())
}

#[test]
fn raw_input_noise_contributors_round_trip_units() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("noise.zwf");
    for name in ["inoise_r1", "inoise_x1.r2_thermal"] {
        let data = format!(
            "Title: noise\nFlags: real\nNo. Variables: 2\nNo. Points: 1\nVariables:\n\
             0 frequency frequency\n1 {name} current^2-density\nValues:\n0 1 2\n"
        );
        raw(&mut data.as_bytes(), Some(&path))?;
        let mut reader = Reader::open(File::open(&path)?)?;
        let units = reader.noise_units();
        assert!(units.current_input && units.squared, "{name}");
        let (_, plot) = raw_projection(&mut reader, None, 0)?;
        assert_eq!(plot.variables[1].unit, "current^2-density", "{name}");
    }
    for expr in ["inoise_spectrum/2", "inoise_spectrum+vm()"] {
        let mut units = None;
        noise_column(expr, "current-density", &mut units)?;
        assert!(units.is_none(), "{expr}");
    }
    Ok(())
}

#[test]
fn raw_integrated_noise_contributors_round_trip_units() -> Result<()> {
    let dir = Scratch::new()?;
    let path = dir.0.join("noise.zwf");
    let flags = Flags::from([("--format".into(), "raw".into())]);
    let window = Window {
        start: None,
        end: None,
    };
    for (name, unit) in [("inoise_r1", "current^2"), ("onoise_r1", "voltage^2")] {
        let mut data = format!(
            "Title: XWF2 run 0\nPlotname: Integrated Noise - V^2 or A^2\nFlags: real\n\
             No. Variables: 1\nNo. Points: 1\nVariables:\n\t0\t{name}\t{unit}\nBinary:\n"
        )
        .into_bytes();
        data.extend(2_f64.to_le_bytes());
        raw(&mut data.as_slice(), Some(&path))?;
        let mut reader = Reader::open(File::open(&path)?)?;
        let mut out = Vec::new();
        super::export(&mut out, &mut reader, &flags, &window, 0, "export", &path)?;
        assert_eq!(out, data, "{name}");
        let mut units = None;
        noise_column(&format!("{name}/2"), unit, &mut units)?;
        assert!(units.is_none(), "{name}/2");
    }
    Ok(())
}

fn raw(b: &mut &[u8], path: Option<&Path>) -> Result<()> {
    let mut headers = BTreeMap::new();
    loop {
        let s = line_bytes(b)?;
        if s == b"Variables:" {
            break;
        }
        let (key, v) = header_field(s)?;
        if headers.len() > 256 {
            return Err("too many RAW header fields".into());
        }
        if headers.insert(key, v).is_some() && key != "Command" && key != "Option" {
            return Err("duplicate RAW header".into());
        }
    }
    let get = |key| {
        headers
            .get(key)
            .map(|v| v.trim())
            .ok_or_else(|| format!("missing RAW {key}"))
    };
    let complex = match get("Flags")? {
        "real" => false,
        "complex" => true,
        flags => return Err(format!("unsupported RAW flags: {flags}").into()),
    };
    let n: usize = get("No. Points")?.parse()?;
    let width: usize = get("No. Variables")?.parse()?;
    let stride = if complex { 2 } else { 1 };
    let count = n
        .checked_mul(width)
        .and_then(|v| v.checked_mul(stride))
        .filter(|&v| v > 0 && v <= CAP / 8 && width <= MAX_FIELDS)
        .ok_or("invalid RAW size or exceeds 256 MiB")?;
    let mut labels = Vec::new();
    let mut noise = headers
        .get("Plotname")
        .is_some_and(|title| title.trim_start().starts_with("Integrated Noise"));
    let mut units = None;
    for i in 0..width {
        let mut fields = line(b)?.split_whitespace();
        if fields.next().ok_or("missing variable")?.parse::<usize>()? != i {
            return Err("bad RAW variable index".into());
        }
        let name = fields.next().ok_or("missing RAW variable name")?;
        let kind = fields.next().ok_or("missing RAW variable type")?;
        noise |= i == 0 && frequency_axis(name);
        if !complex && noise {
            noise_column(name, kind, &mut units)?;
        }
        if i == 0 && complex {
            let axis = name.to_ascii_lowercase();
            if axis == "time" || frequency_axis(&axis) {
                label(&mut labels, &axis, false);
                labels.push(format!("imag({axis})"));
                continue;
            }
        }
        label(&mut labels, name, complex)
    }
    let mut row = vec![0.; width * stride];
    let mut wave = writer(path, &labels, units.unwrap_or_default())?;
    match line(b)? {
        "Binary:" => {
            let (block, tail) = b
                .split_at_checked(count * 8)
                .ok_or("truncated RAW binary payload")?;
            *b = tail;
            if let Some(w) = &mut wave {
                for src in block.chunks_exact(row.len() * 8) {
                    for (dst, word) in row.iter_mut().zip(src.as_chunks::<8>().0) {
                        *dst = f64::from_le_bytes(*word)
                    }
                    w.row(&row)?;
                }
            }
        }
        "Values:" => {
            for i in 0..n {
                let mut filled = 0;
                while filled < row.len() {
                    let s = line(b)?;
                    if s.is_empty() {
                        continue;
                    }
                    let mut fields = s.split([',', ' ', '\t']).filter(|s| !s.is_empty());
                    if filled == 0
                        && fields.next().ok_or("missing RAW index")?.parse::<usize>()? != i
                    {
                        return Err("bad RAW point index".into());
                    }
                    for v in fields {
                        *row.get_mut(filled).ok_or("extra RAW value")? = v.parse()?;
                        filled += 1;
                    }
                    if filled == 0 {
                        return Err("missing RAW value".into());
                    }
                }
                if let Some(w) = &mut wave {
                    w.row(&row)?
                }
            }
        }
        _ => return Err("expected RAW Binary: or Values:".into()),
    }
    if let Some(w) = wave {
        w.finish()?
    }
    Ok(())
}

fn field(text: &mut &str) -> Result<String> {
    let mut j = zams_cli::cosim_config::reader::Json::new(text, "PSF");
    let name = j.string()?;
    *text = j.rest();
    Ok(name)
}

fn psf_property(mut text: &str) -> Result<()> {
    if matches!(text, "PSF-XL" | "PSFXL") {
        return Err("unsupported PSF-XL".into());
    }
    let key = field(&mut text)?;
    check_metadata(&key)?;
    if matches!(key.as_str(), "PSF-XL" | "PSFXL") {
        return Err("unsupported PSF-XL".into());
    }
    if text.starts_with('"') {
        let value = field(&mut text)?;
        check_metadata(&value)?;
        if key == "PSFversion" && matches!(value.as_str(), "PSF-XL" | "PSFXL") {
            return Err("unsupported PSF-XL".into());
        }
        if !text.is_empty() {
            return Err("extra PSF property fields".into());
        }
    } else if !text.parse::<f64>().is_ok_and(f64::is_finite) {
        return Err("invalid PSF property value".into());
    }
    Ok(())
}

fn psf_properties(text: &str, b: &mut &[u8]) -> Result<()> {
    let first = text
        .trim_start()
        .strip_prefix('(')
        .ok_or("invalid PSF PROP")?;
    let mut line = Cow::Borrowed(first);
    loop {
        let closing = line.strip_suffix(')');
        let pair = closing.unwrap_or(&line).trim();
        if !pair.is_empty() {
            psf_property(pair)?;
        }
        if closing.is_some() {
            return Ok(());
        }
        line = metadata(line_bytes(b)?)?;
    }
}

fn psf(b: &mut &[u8], path: Option<&Path>) -> Result<()> {
    let mut types = BTreeMap::new();
    let mut labels = Vec::new();
    let mut names = Vec::new();
    let mut groups = BTreeMap::new();
    let mut section = 0;
    let mut remaining = 0;
    for header in ["HEADER", "TYPE", "SWEEP", "TRACE", "VALUE"] {
        loop {
            let bytes = line_bytes(b)?;
            if bytes == header.as_bytes() {
                section += 1;
                break;
            }
            if bytes.is_empty() {
                continue;
            }
            if section == 1 {
                psf_property(&metadata(bytes)?)?;
                continue;
            }
            // Only a PROP suffix can contain legacy bytes. Parse the name
            // and declaration from the strictly UTF-8 prefix.
            let prefix = bytes.utf8_chunks().next().unwrap().valid();
            check_metadata(prefix)?;
            let mut s = prefix;
            let name = field(&mut s)?;
            if let Some((decl, props)) = s.split_once("PROP") {
                let start = prefix.len() - props.len();
                psf_properties(&metadata(&bytes[start..])?, b)?;
                s = decl.trim_end();
            } else if prefix.len() != bytes.len() {
                return Err("invalid UTF-8 in PSF declaration".into());
            }
            if names.len() > MAX_FIELDS || types.len() > MAX_FIELDS {
                return Err("too many PSF fields".into());
            }
            match section {
                2 => {
                    let complex = match s {
                        "FLOAT DOUBLE" => false,
                        "COMPLEX DOUBLE" => true,
                        _ => return Err(format!("unsupported PSF type {s}").into()),
                    };
                    if types.insert(name, complex).is_some() {
                        return Err("duplicate PSF type".into());
                    }
                }
                4 if s.starts_with("GROUP ") => {
                    if remaining != 0 {
                        return Err("short PSF GROUP".into());
                    }
                    remaining = s[6..].trim().parse::<usize>()?;
                    if remaining == 0 || groups.insert(names.len(), (name, remaining)).is_some() {
                        return Err("invalid PSF GROUP".into());
                    }
                }
                3 | 4 => {
                    if section == 3 && !names.is_empty() {
                        return Err("multiple PSF sweeps".into());
                    }
                    let ty = field(&mut s)?;
                    if !s.is_empty() {
                        return Err("unsupported PSF declaration".into());
                    }
                    let complex = *types.get(&ty).ok_or("unknown PSF type")?;
                    if section == 3 && complex {
                        return Err("complex PSF sweep".into());
                    }
                    label(&mut labels, &name, complex);
                    names.push((name, complex));
                    remaining = remaining.saturating_sub(1);
                }
                _ => return Err("invalid PSF section order".into()),
            }
        }
        if header == "TRACE" && names.len() != 1 {
            return Err("missing PSF sweep".into());
        }
    }
    if remaining != 0 {
        return Err("short PSF GROUP".into());
    }
    let mut wave = writer(path, &labels, NoiseUnits::default())?;
    let mut row = Vec::new();
    let mut points = 0;
    let mut i = 0;
    let mut group_left = 0;
    loop {
        let mut s = line(b)?;
        if s == "END" {
            if i != 0 || points == 0 {
                return Err("incomplete PSF plot".into());
            }
            break;
        }
        if s.is_empty() {
            continue;
        }
        if s.starts_with('"') {
            let name = field(&mut s)?;
            if let Some((_, count)) = groups
                .get(&i)
                .filter(|(group, _)| group == &name && group_left == 0)
            {
                group_left = *count;
                if s.is_empty() {
                    continue;
                }
            } else if name != names[i].0 {
                return Err(format!("unexpected PSF value {name}").into());
            }
        } else if group_left == 0 {
            return Err("missing PSF value name".into());
        }
        group_left = group_left.saturating_sub(1);
        let mut values = s
            .split([' ', '\t', ',', '(', ')'])
            .filter(|x| !x.is_empty());
        row.push(values.next().ok_or("missing PSF value")?.parse::<f64>()?);
        if names[i].1 {
            row.push(
                values
                    .next()
                    .ok_or("missing PSF imaginary value")?
                    .parse()?,
            )
        }
        if values.next().is_some() {
            return Err("extra PSF value".into());
        }
        i += 1;
        if i == names.len() {
            points += 1;
            if points > CAP / 8 / labels.len() {
                return Err("PSF exceeds 256 MiB".into());
            }
            if let Some(w) = &mut wave {
                w.row(&row)?
            }
            i = 0;
            row.clear();
        }
    }
    if let Some(w) = wave {
        w.finish()?
    }
    Ok(())
}

pub(super) fn export(
    out: &mut dyn Write,
    r: &mut Recording,
    cols: &[usize],
    rows: Range<u64>,
) -> Result<()> {
    if rows.is_empty() {
        return Err("empty PSF sweep".into());
    }
    writeln!(out,"HEADER\n\"PSFversion\" \"1.00\"\nTYPE\n\"real\" FLOAT DOUBLE\n\"complex\" COMPLEX DOUBLE\nSWEEP")?;
    let mut traces = Vec::new();
    let mut i = 0;
    while i < cols.len() {
        let name = &r.labels()[cols[i]];
        let pair = name
            .strip_prefix("real(")
            .and_then(|s| s.strip_suffix(')'))
            .filter(|n| {
                i > 0
                    && cols
                        .get(i + 1)
                        .is_some_and(|&j| r.labels()[j] == format!("imag({n})"))
            });
        let key = crate::quoted(pair.unwrap_or(name));
        let ty = if pair.is_some() { "complex" } else { "real" };
        writeln!(out, "{key} \"{ty}\"")?;
        if i == 0 {
            writeln!(out, "TRACE")?
        }
        traces.push((key, i, pair.is_some()));
        i += 1 + usize::from(pair.is_some());
    }
    writeln!(out, "VALUE")?;
    let mut start = rows.start;
    while start < rows.end {
        let end = rows
            .end
            .min(start + (1_048_576 / cols.len()).clamp(1, 8192) as u64);
        let batch = cols
            .iter()
            .map(|&c| r.samples(c, start..end))
            .collect::<io::Result<Vec<_>>>()?;
        for j in 0..(end - start) as usize {
            for (key, k, complex) in &traces {
                let v = batch[*k][j];
                if *complex {
                    writeln!(out, "{key} ({v:e} {:e})", batch[k + 1][j])?
                } else {
                    writeln!(out, "{key} {v:e}")?
                }
            }
        }
        start = end;
    }
    writeln!(out, "END")?;
    Ok(())
}
