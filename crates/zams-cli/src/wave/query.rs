use super::{vcd, WRITE_BUFFER_BYTES};
use crate::{cosim::Tick, number, output_path, parse_flags, Result, Scratch};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::ops::Range;
use std::path::Path;
use zams_cli::xwf2::Reader;

mod diff;
mod post;
type Recording = Reader<File>;
type Flags = BTreeMap<String, String>;
const HELP: &str = "Usage: zams wave COMMAND FILE.xwf2 [OPTIONS]
  slice  FILE [--probe A,B] [--out FILE]           Write the selected rows as CSV
  query  FILE --probe A,B [--out FILE]             Read named signals as CSV, requiring samples
  diff   FILE OTHER [--probe A,B] [--atol N] [--rtol N]
                                                   Compare corresponding samples
  find   FILE --probe LABEL --cross LEVEL          List interpolated threshold crossings
  eye    FILE --probe P[,N] --ui SEC [--phase SEC] [--threshold V] [--no-prune]
         [--cdr pll [--cdr-bw HZ] [--cdr-damping ZETA] [--cdr-lock-ui N]] [--target-ber BER]
                                                   Report NRZ eye width, height and TIE as JSON
  meas   FILE --meas '.meas tran NAME OP ...'      Evaluate a transient measurement
  four   FILE --probe LABEL --fundamental HZ [--harmonics N]
                                                   Project the last complete period
  fft    FILE --probe LABEL --sample-rate HZ       Transform a power-of-two block of uniform samples
  soa    FILE --probe LABEL --limit X               Report the sampled absolute peak as JSON
  export FILE --format csv|raw [--probe A,B] [--out FILE]
                                                   Stream CSV or ngspice binary RAW
  export FILE --format fst --out FILE.fst [--run N]
                                                   Export one time_s run at 1 fs
  export FILE --format vcd|fst --events FILE.events [--min-pulse-ps WIDTH] [--out FILE]
                                                   Merge cosim voltages and four-state transitions at 1 fs

--start SEC and --end SEC are inclusive. --run N selects a zero-based sweep run.
Slice, query and find default to run 0. Diff and CSV/RAW export default to all runs (one RAW plot per run).
FST requires --run for multi-run recordings and a file destination.
Meas, four, fft and soa require --run for multi-run recordings. Use --no-prune for a sequential reference scan.
Eye defaults to a fixed clock (ideal edge at --phase, default 0). Each run starts a fresh clock.
PLL defaults: bandwidth 0.01/UI Hz, damping 1/sqrt(2), acquisition 128 UIs.
Recovery and target-BER analysis require at least 64 qualifying transitions.
Height is measured half a UI after the edge. Width and jitter are in seconds, height in volts.
The default threshold is mid-swing for one probe and zero for a differential pair.
Use --wave-in FILE and --other FILE in place of positional input files.
Output defaults to stdout. Diff requires equal time grids and defaults to zero tolerance.";

pub(super) fn column(r: &Recording, name: &str) -> Result<usize> {
    if name == "time_s" {
        return Ok(r.time_column()?);
    }
    // Preserve exact names for arbitrary recording columns and sweep axes.
    let labels = r.labels();
    if let Some(index) = labels.iter().position(|s| s == name) {
        return Ok(index);
    }
    let probe = post::canonical_label(name.trim().to_owned());
    if probe.starts_with("v(") || probe.starts_with("i(") {
        if let Some(index) = labels
            .iter()
            .position(|s| post::canonical_label(s.clone()) == probe)
        {
            return Ok(index);
        }
    }
    Err(format!("unknown waveform column {name:?}").into())
}

fn columns(r: &Recording, probes: Option<&String>) -> Result<Vec<usize>> {
    let Some(probes) = probes else {
        return Ok((0..r.labels().len()).collect());
    };
    if let Ok(index) = column(r, probes) {
        return Ok(vec![index]);
    }
    // A recorded differential voltage is a single column, even in a list.
    let mut depth = 0usize;
    probes
        .split(|c| match c {
            '(' => {
                depth += 1;
                false
            }
            ')' => {
                depth = depth.saturating_sub(1);
                false
            }
            _ => c == ',' && depth == 0,
        })
        .map(|p| column(r, p.trim()))
        .collect()
}

struct Window {
    start: Option<f64>,
    end: Option<f64>,
}
impl Window {
    // Without an event log XWF2 has no tick metadata. Accept the recorder's
    // product for a decimal endpoint only when both identify the same fs.
    // Never round arbitrary cuts or the emitted CSV samples to a grid.
    fn sampled_rows(&self, r: &mut Recording, run: u64) -> Result<Range<u64>> {
        let mut bound = |s: f64, include: fn(f64, f64) -> f64| -> io::Result<f64> {
            let Some(fs) = Tick::Fs1.decimal_tick(s) else {
                return Ok(s);
            };
            let mut result = s;
            for q in [Tick::Ps, Tick::Fs100, Tick::Fs10, Tick::Fs1] {
                if fs.is_multiple_of(q.fs()) {
                    let recorded = (fs / q.fs()) as f64 * q.seconds();
                    if Tick::Fs1.nearest_tick(recorded) == Some(fs) {
                        result = include(result, recorded);
                    }
                }
            }
            // A run can contain both representations as distinct samples.
            // An exact endpoint takes precedence in that run.
            if result != s && !r.time_window(run, s, s)?.is_empty() {
                return Ok(s);
            }
            Ok(result)
        };
        Self {
            start: self.start.map(|s| bound(s, f64::min)).transpose()?,
            end: self.end.map(|s| bound(s, f64::max)).transpose()?,
        }
        .rows(r, run)
    }

    fn rows(&self, r: &mut Recording, run: u64) -> Result<Range<u64>> {
        Ok(if self.start.is_none() && self.end.is_none() {
            r.run_rows(run)?
        } else {
            r.time_window(
                run,
                self.start.unwrap_or(f64::MIN),
                self.end.unwrap_or(f64::MAX),
            )?
        })
    }
}

pub(crate) fn run(args: Vec<String>) -> Result<()> {
    let mut args = args.into_iter();
    let command = args
        .next()
        .ok_or("missing wave command (see wave --help)")?;
    run_command(&command, args).map_err(|err| {
        if !matches!(command.as_str(), "eye" | "fft" | "query") {
            return err;
        }
        if err
            .downcast_ref::<io::Error>()
            .is_some_and(|e| e.kind() == io::ErrorKind::UnexpectedEof)
        {
            return format!("[wave {command}] empty or truncated XWF2 recording").into();
        }
        format!("[wave {command}] {err}").into()
    })
}

fn run_command(command: &str, args: impl Iterator<Item = String>) -> Result<()> {
    let mut allowed = vec!["--wave-in", "--start", "--end", "--run"];
    if command != "meas" {
        allowed.push("--probe");
    }
    match command {
        "meas" => allowed.extend(["--meas", "--no-prune"]),
        "eye" => allowed.extend([
            "--ui",
            "--phase",
            "--threshold",
            "--no-prune",
            "--cdr",
            "--cdr-bw",
            "--cdr-damping",
            "--cdr-lock-ui",
            "--target-ber",
        ]),
        "four" => allowed.extend(["--fundamental", "--harmonics", "--no-prune"]),
        "fft" => allowed.push("--sample-rate"),
        "soa" => allowed.extend(["--limit", "--no-prune"]),
        "diff" => allowed.extend(["--other", "--atol", "--rtol"]),
        "slice" | "query" => allowed.push("--out"),
        "export" => allowed.extend(["--format", "--out", "--events", "--min-pulse-ps"]),
        "find" => allowed.push("--cross"),
        "-h" | "--help" => {
            println!("{HELP}");
            return Ok(());
        }
        _ => return Err(format!("unknown wave command {command:?}").into()),
    }
    let mut args = args.peekable();
    let mut named = Vec::new();
    for flag in ["--wave-in"]
        .into_iter()
        .chain((command == "diff").then_some("--other"))
    {
        if let Some(file) = args.next_if(|arg| !arg.starts_with('-')) {
            named.extend([flag.into(), file]);
        }
    }
    let Some(flags) = parse_flags(named.into_iter().chain(args), &allowed)? else {
        println!("{HELP}");
        return Ok(());
    };
    let get = |flag| flags.get(flag).ok_or_else(|| format!("missing {flag}"));
    let path = Path::new(get("--wave-in")?);
    let window = Window {
        start: flags
            .get("--start")
            .map(|v| number("--start", v))
            .transpose()?,
        end: flags.get("--end").map(|v| number("--end", v)).transpose()?,
    };
    let run = flags.get("--run").map(|s| crate::integer(s)).transpose()?;
    if matches!(command, "eye" | "fft" | "query") && get("--probe")?.trim().is_empty() {
        return Err("missing signal name for --probe".into());
    }
    if matches!(command, "meas" | "four" | "fft" | "soa" | "eye") {
        return post::run(command, &flags, path, &window, run);
    }
    let run = run.unwrap_or(0);
    let mut r = Reader::open(File::open(path)?)?;
    if run >= r.run_count() {
        return Err(format!("unknown waveform run {run}").into());
    }
    let mut stdout = io::stdout().lock();
    if matches!(command, "slice" | "query" | "export") {
        return export(&mut stdout, &mut r, &flags, &window, run, command, path);
    }
    let mut out = BufWriter::new(stdout);
    if command == "find" {
        let col = column(&r, get("--probe")?)?;
        let level = number("--cross", get("--cross")?)?;
        let rows = window.rows(&mut r, run)?;
        writeln!(out, "row,time_s,direction")?;
        r.crossings(col, rows, level, |row, time, rising| {
            writeln!(out, "{row},{time},{}", if rising { "rise" } else { "fall" })
        })?;
    } else {
        let mut other = Reader::open(File::open(get("--other")?)?)?;
        if r.run_count() != other.run_count() {
            return Err("waveform run counts differ".into());
        }
        let runs = if flags.contains_key("--run") {
            run..run + 1
        } else {
            0..r.run_count()
        };
        diff::compare(&mut out, &mut r, &mut other, runs, &window, &flags)?;
    }
    out.flush()?;
    Ok(())
}

fn export(
    out: &mut dyn Write,
    r: &mut Recording,
    flags: &Flags,
    window: &Window,
    run: u64,
    command: &str,
    path: &Path,
) -> Result<()> {
    let events = flags.get("--events").map(Path::new);
    let is_vcd = flags.get("--format").is_some_and(|f| f == "vcd");
    let is_fst = flags.get("--format").is_some_and(|f| f == "fst");
    let limit = flags.get("--min-pulse-ps").map(String::as_str);
    if events.is_some() && !is_vcd && !is_fst {
        return Err("--events requires --format vcd or fst".into());
    }
    if events.is_none() && (is_vcd || limit.is_some()) {
        return Err("VCD export and --min-pulse-ps require --events".into());
    }
    let raw = command == "export"
        && match flags.get("--format").ok_or("missing --format")?.as_str() {
            "csv" | "vcd" | "fst" => false,
            "raw" => true,
            _ => return Err("--format requires csv, raw, fst or vcd".into()),
        };
    let mut cols = columns(r, flags.get("--probe"))?;
    // RAW and FST consume time as the first column.
    if raw || is_fst || flags.contains_key("--probe") {
        let time = r.time_column()?;
        cols.retain(|&c| c != time);
        cols.insert(0, time);
    }
    // Deduplicate aliases by resolved column, in request order. Distinct
    // sweep axes can share a label. RAW diagnoses duplicate names itself.
    if !raw && flags.contains_key("--probe") {
        let mut seen = BTreeSet::new();
        cols.retain(|&col| seen.insert(col));
    }
    let variables = raw.then(|| raw_variables(r, &cols)).transpose()?;
    let runs = if command == "export" && !flags.contains_key("--run") {
        0..r.run_count()
    } else {
        run..run + 1
    };
    let dest = flags.get("--out").filter(|s| s.as_str() != "-");
    if is_fst && dest.is_none() {
        return Err("FST requires --out FILE.fst (stdout is unsupported)".into());
    }
    if is_fst && runs.end - runs.start != 1 {
        return Err("FST requires --run N for multi-run recordings".into());
    }
    if matches!((window.start, window.end), (Some(a), Some(b)) if a > b) {
        return Err("waveform start exceeds end".into());
    }
    let mut write = |dest: &mut dyn Write| -> Result<()> {
        // Coalesce headers and short runs. Full chunks can pass straight
        // through the writer to either stdout or the staged file.
        let w = &mut BufWriter::with_capacity(WRITE_BUFFER_BYTES, dest);
        if let Some(events) = events {
            return vcd::export(
                vcd::Outputs {
                    vcd: Some(w),
                    fst: None,
                },
                r,
                &cols,
                events,
                limit,
                (window.start, window.end),
            );
        }
        let mut buffer = RowBuffer::default();
        for run in runs.clone() {
            let (rows, raw_bytes) = if let Some(variables) = &variables {
                let (rows, bytes) = raw_header(w, variables, r, window, run)?;
                (rows, Some(bytes))
            } else {
                let rows = window.sampled_rows(r, run)?;
                if command == "query" && rows.is_empty() {
                    return Err("empty waveform window".into());
                }
                if run == runs.start {
                    for (i, &col) in cols.iter().enumerate() {
                        if i > 0 {
                            w.write_all(b",")?;
                        }
                        csv_field(w, &r.labels()[col])?;
                    }
                    writeln!(w)?;
                }
                (rows, None)
            };
            write_rows(w, r, &cols, rows, raw_bytes, &mut buffer)?;
        }
        w.flush()?;
        Ok(())
    };
    if let Some(dest) = dest {
        let dest = output_path(Path::new(dest))?;
        if dest == path.canonicalize()? {
            return Err("output would overwrite input waveform".into());
        }
        if events.map(Path::canonicalize).transpose()?.as_ref() == Some(&dest) {
            return Err("output would overwrite input event log".into());
        }
        let stage = Scratch::in_dir(dest.parent().ok_or("missing output directory")?)?;
        let temp = stage.0.join("export");
        let mut file = File::create(&temp)?;
        if is_fst {
            let file = BufWriter::new(file);
            if let Some(events) = events {
                vcd::export(
                    vcd::Outputs {
                        vcd: None,
                        fst: Some(file),
                    },
                    r,
                    &cols,
                    events,
                    limit,
                    (window.start, window.end),
                )?;
            } else {
                let rows = window.sampled_rows(r, run)?;
                write_fst(file, r, &cols, rows)?;
            }
        } else {
            write(&mut file)?;
        }
        fs::rename(temp, dest)?;
    } else {
        write(out)?;
    }
    Ok(())
}

fn write_fst(
    out: BufWriter<File>,
    r: &mut Recording,
    cols: &[usize],
    rows: Range<u64>,
) -> Result<()> {
    use zams_cli::fst::Kind;
    let vars = cols[1..]
        .iter()
        .map(|&c| {
            let label = r.labels()[c].as_str();
            let kind = if label.starts_with("d(") && label.ends_with(')') {
                Kind::Wire
            } else {
                Kind::Real
            };
            (super::trace_name(label), kind)
        })
        .collect::<Vec<_>>();
    let mut writer = super::fst_writer(out, &vars)?;
    let mut values = Vec::with_capacity(vars.len());
    let mut row = rows.start;
    let batch = ((1 << 20) / cols.len()).max(1) as u64;
    while row < rows.end {
        let end = r
            .block_end(row)
            .min(rows.end)
            .min(row.saturating_add(batch));
        let samples = cols
            .iter()
            .map(|&c| r.samples(c, row..end))
            .collect::<io::Result<Vec<_>>>()?;
        for (i, &seconds) in samples[0].iter().enumerate() {
            let fs = Tick::Fs1
                .nearest_tick(seconds)
                .ok_or("time_s outside FST femtosecond range")?;
            values.clear();
            values.extend(samples[1..].iter().map(|s| s[i]));
            writer.row(fs, &values)?;
        }
        row = end;
    }
    Ok(writer.finish()?)
}

fn csv_field(w: &mut dyn Write, label: &str) -> io::Result<()> {
    if !label.contains([',', '"', '\r', '\n']) {
        return w.write_all(label.as_bytes());
    }
    w.write_all(b"\"")?;
    for (i, part) in label.split('"').enumerate() {
        if i != 0 {
            w.write_all(b"\"\"")?;
        }
        w.write_all(part.as_bytes())?;
    }
    w.write_all(b"\"")
}

struct RawVariable {
    name: String,
    unit: &'static str,
}

fn validate_raw_name(name: &str) -> io::Result<()> {
    if name.is_empty() || name.chars().any(|c| c.is_control() || c.is_whitespace()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid RAW variable name {name:?}"),
        ));
    }
    Ok(())
}

fn raw_probe_unit(label: &str) -> Result<&'static str> {
    // Keep the original case-sensitive RAW mapping for arbitrary XWF2 labels.
    let unit = if label.starts_with("v(") {
        "voltage"
    } else if label.starts_with("i(") {
        "current"
    } else {
        return Ok("notype");
    };
    crate::measure::Signal::parse(label, "tran", &str::to_owned, &str::to_owned)
        .map_err(|_| format!("invalid RAW {unit} probe {label:?}"))?;
    Ok(unit)
}

fn raw_variables(r: &Recording, cols: &[usize]) -> Result<Vec<RawVariable>> {
    let time = r.time_column()?;
    if cols.first() != Some(&time) || cols[1..].contains(&time) {
        return Err("RAW requires a single leading time variable".into());
    }
    let mut reserved = BTreeSet::from(["time".to_owned()]);
    // ngspice also exposes v(node) as node. Reserve all selected probes
    // before assigning any coordinate names, regardless of export order.
    for &col in cols {
        let label = &r.labels()[col];
        validate_raw_name(label)?;
        if col > time {
            let name = label.to_ascii_lowercase();
            let alias = name.strip_prefix("v(").and_then(|s| s.strip_suffix(')'));
            if !reserved.insert(name.clone())
                || alias.is_some_and(|a| !reserved.insert(a.to_owned()))
            {
                return Err(format!("ambiguous RAW variable name {label:?}").into());
            }
        }
    }
    cols.iter()
        .map(|&col| {
            let label = &r.labels()[col];
            let (name, unit) = if col == time {
                ("time".to_owned(), "time")
            } else if col < time {
                let base = format!("sweep_{label}");
                let mut name = base.clone();
                let mut suffix = 2;
                while !reserved.insert(name.to_ascii_lowercase()) {
                    name = format!("{base}_{suffix}");
                    suffix += 1;
                }
                (name, "notype")
            } else {
                (label.clone(), raw_probe_unit(label)?)
            };
            Ok(RawVariable { name, unit })
        })
        .collect()
}

fn raw_counts(rows: &Range<u64>, width: usize) -> Result<(u64, u64)> {
    let points = rows
        .end
        .checked_sub(rows.start)
        .ok_or("invalid RAW point range")?;
    let bytes = points
        .checked_mul(width as u64)
        .and_then(|n| n.checked_mul(8))
        .ok_or("RAW point count overflows binary payload size")?;
    Ok((points, bytes))
}

fn raw_header(
    w: &mut dyn Write,
    variables: &[RawVariable],
    r: &mut Recording,
    window: &Window,
    run: u64,
) -> Result<(Range<u64>, u64)> {
    // Check every final token, including generated sweep names, before
    // emitting any part of the header to a potentially non-seekable stream.
    for variable in variables {
        validate_raw_name(&variable.name)?;
    }
    // Only the run index validated by the reader contributes to the title.
    // Use the same selection for the header and the streamed binary rows.
    let rows = window.rows(r, run)?;
    let (count, bytes) = raw_counts(&rows, variables.len())?;
    writeln!(
        w,
        "Title: XWF2 run {run}\nPlotname: Transient Analysis\nFlags: real"
    )?;
    writeln!(
        w,
        "No. Variables: {}\nNo. Points: {count}\nVariables:",
        variables.len()
    )?;
    for (i, RawVariable { name, unit }) in variables.iter().enumerate() {
        writeln!(w, "\t{i}\t{name}\t{unit}")?;
    }
    writeln!(w, "Binary:")?;
    Ok((rows, bytes))
}

#[derive(Default)]
struct RowBuffer {
    bytes: Vec<u8>,
    batch: Vec<Vec<f64>>,
    previous: Vec<Range<usize>>,
}

fn write_rows(
    w: &mut dyn Write,
    r: &mut Recording,
    cols: &[usize],
    range: Range<u64>,
    mut raw_bytes: Option<u64>,
    scratch: &mut RowBuffer,
) -> Result<()> {
    // Bound the row-major working set even when reading a legacy recording
    // whose group size was chosen independently of its column count.
    let rows_per_batch = ((1 << 20) / cols.len()).max(1) as u64;
    let mut row = range.start;
    while row < range.end {
        let end = r
            .block_end(row)
            .min(range.end)
            .min(row.saturating_add(rows_per_batch));
        if let Some(remaining) = &mut raw_bytes {
            let buffer = &mut scratch.bytes;
            let batch = &mut scratch.batch;
            // Transpose a cache line of adjacent probes at a time. A separate
            // pass per probe would revisit every wide row for each value.
            const TILE: usize = 8;
            buffer.resize(8 * cols.len() * (end - row) as usize, 0);
            let (samples, _) = buffer.as_chunks_mut::<8>();
            for (tile, group) in cols.chunks(TILE).enumerate() {
                batch.clear();
                for &col in group {
                    batch.push(r.samples(col, row..end)?);
                }
                let offset = tile * TILE;
                for (i, record) in samples.chunks_exact_mut(cols.len()).enumerate() {
                    for (dst, values) in record[offset..].iter_mut().zip(batch.iter()) {
                        *dst = values[i].to_le_bytes();
                    }
                }
            }
            *remaining = remaining
                .checked_sub(buffer.len() as u64)
                .ok_or("RAW data exceeds declared point count")?;
            w.write_all(buffer)?;
        } else {
            scratch.batch.clear();
            for &col in cols {
                scratch.batch.push(r.samples(col, row..end)?);
            }
            write_csv_batch(w, scratch)?;
        }
        row = end;
    }
    if raw_bytes.is_some_and(|remaining| remaining != 0) {
        return Err("RAW data shorter than declared point count".into());
    }
    Ok(())
}

fn write_csv_batch(w: &mut dyn Write, scratch: &mut RowBuffer) -> io::Result<()> {
    let RowBuffer {
        bytes: buffer,
        batch,
        previous,
    } = scratch;
    // Leave room for one final field, even a subnormal in decimal notation.
    buffer.reserve(WRITE_BUFFER_BYTES + 512);
    previous.resize(batch.len(), 0..0);
    let mut buffered = 0;
    for i in 0..batch[0].len() {
        for (j, values) in batch.iter().enumerate() {
            let start = buffer.len();
            // After a full row's worth of fields the previous value for
            // this probe is still in the buffer, even after a mid-row drain.
            let value = values[i];
            if buffered >= batch.len() && value.to_bits() == values[i - 1].to_bits() {
                buffer.extend_from_within(previous[j].clone());
            } else {
                write!(buffer, "{value}")?;
            }
            previous[j] = start..buffer.len();
            buffer.push(if j + 1 == batch.len() { b'\n' } else { b',' });
            buffered += 1;
            if buffer.len() >= WRITE_BUFFER_BYTES {
                w.write_all(buffer)?;
                buffer.clear();
                buffered = 0;
            }
        }
    }
    w.write_all(buffer)?;
    buffer.clear();
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn recording(values: &[f64]) -> Result<Scratch> {
        let dir = Scratch::new()?;
        let labels = ["time_s", "v(out)"].map(String::from);
        let mut w = zams_cli::xwf2::Writer::new(File::create(dir.0.join("wave"))?, &labels)?;
        for (i, value) in values.iter().enumerate() {
            w.row(&[i as f64, *value])?;
        }
        w.finish()?;
        Ok(dir)
    }

    fn rejects(dir: &Scratch, command: &str, flags: &[&str], reason: &str) {
        let mut args = vec![command.to_owned(), dir.0.join("wave").display().to_string()];
        args.extend(flags.iter().map(|s| s.to_string()));
        let error = run(args).unwrap_err().to_string();
        assert!(error.starts_with(&format!("[wave {command}] ")), "{error}");
        assert!(error.contains(reason), "{flags:?}: {error}");
    }

    const COMMANDS: [(&str, &[&str]); 3] = [
        ("eye", &["--ui", "1"]),
        ("fft", &["--sample-rate", "1"]),
        ("query", &[]),
    ];

    #[test]
    fn empty_recording_and_empty_window_are_diagnosed_before_output() -> Result<()> {
        let empty = recording(&[])?;
        let short = recording(&[1., -1.])?;
        for (command, options) in COMMANDS {
            let args = [options, &["--probe", "v(out)"]].concat();
            rejects(&empty, command, &args, "empty waveform window");
            let window = [&args[..], &["--start", "2"]].concat();
            rejects(&short, command, &window, "empty waveform window");
        }
        Ok(())
    }

    #[test]
    fn flat_traces_do_not_produce_eye_or_fft_metrics() -> Result<()> {
        let dir = recording(&[2.; 8])?;
        for options in [&[][..], &["--no-prune"], &["--threshold", "0"]] {
            let args = [&["--probe", "v(out)", "--ui", "1"][..], options].concat();
            rejects(&dir, "eye", &args, "no finite threshold crossings");
        }
        rejects(
            &dir,
            "fft",
            &["--probe", "v(out)", "--sample-rate", "1"],
            "flat trace",
        );
        Ok(())
    }

    #[test]
    fn clocks_and_sample_rates_must_be_positive_and_finite() -> Result<()> {
        let dir = recording(&[1., -1.])?;
        for (cmd, flag) in [("eye", "--ui"), ("fft", "--sample-rate")] {
            for value in ["0", "-0", "-1", "NaN", "inf"] {
                let args = ["--probe", "v(out)", flag, value];
                rejects(&dir, cmd, &args, flag);
            }
        }
        Ok(())
    }

    #[test]
    fn missing_blank_and_unknown_probes_are_diagnosed() -> Result<()> {
        let dir = recording(&[1., -1.])?;
        for (command, options) in COMMANDS {
            rejects(&dir, command, options, "missing --probe");
            for name in ["", "  "] {
                let args = [options, &["--probe", name]].concat();
                rejects(&dir, command, &args, "--probe");
            }
            let args = [options, &["--probe", "missing"]].concat();
            rejects(&dir, command, &args, "unknown waveform column \"missing\"");
        }
        Ok(())
    }

    #[test]
    fn fft_rejects_singletons_incomplete_blocks_and_nonfinite_samples() -> Result<()> {
        let args = ["--probe", "v(out)", "--sample-rate", "1"];
        for samples in [&[1.][..], &[0., 1., 2.]] {
            rejects(&recording(samples)?, "fft", &args, "power-of-two");
        }
        rejects(
            &recording(&[0., f64::NAN])?,
            "fft",
            &args,
            "non-finite FFT sample",
        );
        Ok(())
    }

    #[derive(Default)]
    struct Output {
        bytes: Vec<u8>,
        writes: usize,
    }

    impl Write for Output {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.writes += 1;
            self.bytes.write(bytes)
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn export_channels(format: &str) -> Result<Output> {
        let dir = Scratch::new()?;
        let path = dir.0.join("channels.xwf2");
        let labels = ["time_s", "v(a,b)", "i(src)", "v(z)"].map(String::from);
        let mut writer = zams_cli::xwf2::Writer::new(File::create(&path)?, &labels)?;
        // Short runs share the output buffer, and the last crosses a storage block.
        for run in 0..5 {
            writer.start_run();
            for i in 0..1640 {
                writer.row(&[i as f64, (run * 10000 + i) as f64 + 0.25, -0., -1.5])?;
            }
        }
        writer.finish()?;
        let mut reader = Reader::open(File::open(&path)?)?;
        let flags = Flags::from([
            ("--format".into(), format.into()),
            ("--probe".into(), "i(src),v(z),time_s,v(a,b)".into()),
        ]);
        let window = Window {
            start: None,
            end: None,
        };
        let mut out = Output::default();
        export(&mut out, &mut reader, &flags, &window, 0, "export", &path)?;
        Ok(out)
    }

    #[test]
    fn csv_recording_bytes() -> Result<()> {
        fn check<const N: usize>(
            labels: [&str; N],
            runs: &[&[[f64; N]]],
            expected: &[u8],
        ) -> Result<()> {
            let dir = Scratch::new()?;
            let path = dir.0.join("wave");
            let mut writer =
                zams_cli::xwf2::Writer::new(File::create(&path)?, &labels.map(String::from))?;
            for run in runs {
                writer.start_run();
                for row in *run {
                    writer.row(row)?;
                }
            }
            writer.finish()?;
            let mut reader = Reader::open(File::open(&path)?)?;
            let flags = Flags::from([("--format".into(), "csv".into())]);
            let window = Window {
                start: None,
                end: None,
            };
            let mut out = Vec::new();
            export(&mut out, &mut reader, &flags, &window, 0, "export", &path)?;
            assert_eq!(out, expected);
            Ok(())
        }

        check(
            ["time_s", "v(out)"],
            &[&[[0., -0.]]],
            b"time_s,v(out)\n0,-0\n",
        )?;
        check(
            ["time_s", "v(a,b)", "i(\"src\")"],
            &[&[[0., -0., 1.], [0.25, 0., 1.], [0.5, -0., -2.5]]],
            b"time_s,\"v(a,b)\",\"i(\"\"src\"\")\"\n0,-0,1\n0.25,0,1\n0.5,-0,-2.5\n",
        )?;
        check(
            ["step", "time_s", "v(out)"],
            &[&[[-0., 0., 0.], [-0., 1., 2.]], &[[0., 0., -0.]]],
            b"step,time_s,v(out)\n-0,0,0\n-0,1,2\n0,0,-0\n",
        )
    }

    #[test]
    fn buffered_csv_preserves_probe_order_and_quoted_header() -> Result<()> {
        let out = export_channels("csv")?;
        let mut expected = b"time_s,i(src),v(z),\"v(a,b)\"\n".to_vec();
        for run in 0..5 {
            for i in 0..1640 {
                writeln!(expected, "{i},-0,-1.5,{}.25", run * 10000 + i)?;
            }
        }
        assert_eq!(out.bytes, expected);
        assert!((2..4).contains(&out.writes));
        Ok(())
    }

    #[test]
    fn buffered_raw_preserves_probe_order_and_plot_boundaries() -> Result<()> {
        let out = export_channels("raw")?;
        let mut expected = Vec::new();
        for run in 0..5 {
            write!(
                expected,
                "Title: XWF2 run {run}\nPlotname: Transient Analysis\nFlags: real\n\
                 No. Variables: 4\nNo. Points: 1640\nVariables:\n\
                 \t0\ttime\ttime\n\t1\ti(src)\tcurrent\n\t2\tv(z)\tvoltage\n\
                 \t3\tv(a,b)\tvoltage\nBinary:\n"
            )?;
            for i in 0..1640 {
                for value in [i as f64, -0., -1.5, (run * 10000 + i) as f64 + 0.25] {
                    expected.extend(value.to_le_bytes());
                }
            }
        }
        assert_eq!(out.bytes, expected);
        assert!((2..4).contains(&out.writes));
        Ok(())
    }

    #[test]
    fn csv_chunks_match_display_across_repeated_fields_and_signed_zero() -> Result<()> {
        let mut batch = vec![Vec::new(); 6];
        let mut expected = Vec::new();
        for i in 0..501 {
            let time = i as f64 * 1e-12;
            let zero = if i % 4 < 2 { 0. } else { -0. };
            let tiny = f64::from_bits(1);
            let value = (i / 7) as f64 / 3.;
            let row = [time, zero, tiny, value, f64::NAN, f64::NEG_INFINITY];
            for (col, sample) in batch.iter_mut().zip(row) {
                col.push(sample);
            }
            writeln!(expected, "{time},{zero},{tiny},{value},NaN,-inf")?;
        }
        let mut out = Output::default();
        let mut buffer = RowBuffer {
            batch,
            ..RowBuffer::default()
        };
        write_csv_batch(&mut out, &mut buffer)?;
        assert_eq!(out.bytes, expected);
        assert!((2..10).contains(&out.writes));
        assert!(buffer.bytes.is_empty());
        let mut short = [0u8; 10];
        let err = write_csv_batch(&mut &mut short[..], &mut buffer).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::WriteZero);
        assert_eq!(short, expected[..10]);
        Ok(())
    }

    #[test]
    fn raw_window_preserves_run_title_units_and_binary_layout() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("input.xwf2");
        let labels = ["step", "time_s", "v(a,b)", "i(src)", "d(bit)"].map(String::from);
        let mut writer = zams_cli::xwf2::Writer::new(File::create(&path)?, &labels)?;
        writer.row(&[1., 0., 0., 0., 0.])?;
        writer.start_run();
        writer.row(&[2., 0., 0., 0., 0.])?;
        writer.row(&[2., 1., 3., -4., 0.])?;
        writer.row(&[2., 1., 5., -6., 1.])?;
        writer.row(&[2., 2., 0., 0., 0.])?;
        writer.finish()?;

        let mut reader = Reader::open(File::open(&path)?)?;
        let flags = Flags::from([("--format".into(), "raw".into())]);
        let window = Window {
            start: Some(1.),
            end: Some(1.),
        };
        let mut out = Vec::new();
        export(&mut out, &mut reader, &flags, &window, 0, "export", &path)?;
        let mut expected = Vec::new();
        for (run, points) in [(0, 0), (1, 2)] {
            write!(
                expected,
                "Title: XWF2 run {run}\nPlotname: Transient Analysis\nFlags: real\n\
                 No. Variables: 5\nNo. Points: {points}\nVariables:\n\
                 \t0\ttime\ttime\n\t1\tsweep_step\tnotype\n\t2\tv(a,b)\tvoltage\n\
                 \t3\ti(src)\tcurrent\n\t4\td(bit)\tnotype\nBinary:\n"
            )?;
        }
        for value in [1_f64, 2., 3., -4., 0., 1., 2., 5., -6., 1.] {
            expected.extend(value.to_le_bytes());
        }
        assert_eq!(out, expected);
        Ok(())
    }

    #[test]
    fn raw_rejects_invalid_time_and_probe_metadata() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("input.xwf2");
        let labels =
            ["time_s", "v()", "v(a,)", "i(a,b)", "i(src", "v(a)\nBinary:"].map(String::from);
        zams_cli::xwf2::Writer::new(File::create(&path)?, &labels)?.finish()?;
        let mut reader = Reader::open(File::open(path)?)?;
        for cols in [&[][..], &[1, 0], &[0, 0]] {
            assert!(raw_variables(&reader, cols).is_err());
        }
        for (col, label) in labels.iter().enumerate().skip(1) {
            assert!(raw_variables(&reader, &[0, col]).is_err(), "{label}");
        }
        let vars = raw_variables(&reader, &[0])?;
        let mut out = Vec::new();
        let window = Window {
            start: None,
            end: None,
        };
        assert!(raw_header(&mut out, &vars, &mut reader, &window, 1).is_err());
        assert!(out.is_empty());
        Ok(())
    }

    #[test]
    fn raw_rejects_control_and_whitespace_in_sweep_and_signal_labels() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("input.xwf2");
        let labels = [
            "step\nBinary:",
            "bias\taxis",
            "time_s",
            "d(bit)\rValues:",
            "state\0flag",
            "v(a\x1b)",
            "i(a b)",
            "a\u{2003}b",
        ]
        .map(String::from);
        zams_cli::xwf2::Writer::new(File::create(&path)?, &labels)?.finish()?;
        let reader = Reader::open(File::open(path)?)?;
        let time = reader.time_column()?;
        for (col, label) in labels.iter().enumerate() {
            if col != time {
                let err = raw_variables(&reader, &[time, col]).err().unwrap();
                assert_eq!(
                    err.downcast_ref::<io::Error>().unwrap().kind(),
                    io::ErrorKind::InvalidData
                );
                assert_eq!(
                    err.to_string(),
                    format!("invalid RAW variable name {label:?}")
                );
            }
        }
        Ok(())
    }

    #[test]
    fn raw_header_rejects_malformed_final_names_before_writing() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("input.xwf2");
        let labels = ["time_s", "state"].map(String::from);
        zams_cli::xwf2::Writer::new(File::create(&path)?, &labels)?.finish()?;
        let mut reader = Reader::open(File::open(path)?)?;
        let mut vars = raw_variables(&reader, &[0, 1])?;
        let window = Window {
            start: None,
            end: None,
        };
        let mut out = Output::default();
        for c in ('\0'..='\x1f').chain(['\x7f', ' ', '\u{a0}']) {
            vars[1].name = format!("sweep_step{c}Binary:");
            let err = raw_header(&mut out, &vars, &mut reader, &window, 0).unwrap_err();
            assert_eq!(
                err.downcast_ref::<io::Error>().unwrap().kind(),
                io::ErrorKind::InvalidData
            );
            assert_eq!(out.writes, 0);
        }
        Ok(())
    }

    #[test]
    fn raw_point_counts_check_ranges_overflow_and_payload_length() -> Result<()> {
        assert_eq!(raw_counts(&(7..7), 3)?, (0, 0));
        assert_eq!(raw_counts(&(7..10), 2)?, (3, 48));
        assert!(raw_counts(&Range { start: 7, end: 6 }, 2).is_err());
        assert!(raw_counts(&(0..u64::MAX), 2).is_err());
        assert!(raw_counts(&(0..u64::MAX / 8 + 1), 1).is_err());

        let dir = Scratch::new()?;
        let path = dir.0.join("input.xwf2");
        let mut writer = zams_cli::xwf2::Writer::new(File::create(&path)?, &["time_s".into()])?;
        writer.row(&[0.])?;
        writer.finish()?;
        let mut reader = Reader::open(File::open(path)?)?;
        for bytes in [0, 16] {
            let err = write_rows(
                &mut io::sink(),
                &mut reader,
                &[0],
                0..1,
                Some(bytes),
                &mut RowBuffer::default(),
            )
            .unwrap_err();
            assert!(err.to_string().contains("declared point count"));
        }
        Ok(())
    }

    #[test]
    fn raw_reordered_probes_match_little_endian_rows_across_blocks() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("input.xwf2");
        let mut labels = vec!["time_s".into()];
        labels.extend((1..12).map(|i| format!("v({i})")));
        let mut writer = zams_cli::xwf2::Writer::new(File::create(&path)?, &labels)?;
        let cols = [0, 11, 1, 7, 4, 5, 9, 8, 3, 2];
        let mut expected = Vec::new();
        for i in 0..8195 {
            let mut row: [f64; 12] = std::array::from_fn(|j| (i * 12 + j) as f64);
            row[11] = -0.;
            row[3] = f64::from_bits(0x7ff8_0000_0000_0123);
            writer.row(&row)?;
            if i >= 1 {
                for col in cols {
                    expected.extend(row[col].to_le_bytes());
                }
            }
        }
        writer.finish()?;
        let mut reader = Reader::open(File::open(path)?)?;
        let mut out = Output::default();
        write_rows(
            &mut out,
            &mut reader,
            &cols,
            1..8195,
            Some(expected.len() as u64),
            &mut RowBuffer::default(),
        )?;
        assert_eq!(out.bytes, expected);
        assert_eq!(out.writes, 2);
        Ok(())
    }
}
