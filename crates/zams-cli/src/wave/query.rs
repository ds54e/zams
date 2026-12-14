use super::vcd;
use crate::{number, output_path, parse_flags, Result, Scratch};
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
  diff   FILE OTHER [--probe A,B] [--atol N] [--rtol N]
                                                   Compare corresponding samples
  find   FILE --probe LABEL --cross LEVEL          List interpolated threshold crossings
  eye    FILE --probe P[,N] --ui SEC [--phase SEC] [--threshold V] [--no-prune]
         [--cdr pll [--cdr-bw HZ] [--cdr-damping ZETA] [--cdr-lock-ui N]] [--target-ber BER]
                                                   Report NRZ eye width, height and TIE as JSON
  meas   FILE --meas '.meas tran NAME OP ...'      Evaluate a transient measurement
  four   FILE --probe LABEL --fundamental HZ [--harmonics N]
                                                   Project the last complete period
  soa    FILE --probe LABEL --limit X               Report the sampled absolute peak as JSON
  export FILE --format csv|raw [--probe A,B] [--out FILE]
                                                   Stream CSV or ngspice binary RAW
  export FILE --format fst --out FILE.fst [--run N]
                                                   Export one time_s run at 1 fs
  export FILE --format vcd|fst --events FILE.events [--min-pulse-ps WIDTH] [--out FILE]
                                                   Merge cosim voltages and four-state transitions at 1 fs

--start SEC and --end SEC are inclusive. --run N selects a zero-based sweep run.
Slice and find default to run 0. Diff and CSV/RAW export default to all runs (one RAW plot per run).
FST requires --run for multi-run recordings and a file destination.
Meas, four and soa require --run for multi-run recordings. Use --no-prune for a sequential reference scan.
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
    let mut allowed = vec!["--wave-in", "--start", "--end", "--run"];
    if command != "meas" {
        allowed.push("--probe");
    }
    match command.as_str() {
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
        "soa" => allowed.extend(["--limit", "--no-prune"]),
        "diff" => allowed.extend(["--other", "--atol", "--rtol"]),
        "slice" => allowed.push("--out"),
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
    if matches!(command.as_str(), "meas" | "four" | "soa" | "eye") {
        return post::run(&command, &flags, path, &window, run);
    }
    let run = run.unwrap_or(0);
    let mut r = Reader::open(File::open(path)?)?;
    if run >= r.run_count() {
        return Err(format!("unknown waveform run {run}").into());
    }
    let mut out = BufWriter::new(io::stdout().lock());
    if command == "find" {
        let col = column(&r, get("--probe")?)?;
        let level = number("--cross", get("--cross")?)?;
        let rows = window.rows(&mut r, run)?;
        writeln!(out, "row,time_s,direction")?;
        r.crossings(col, rows, level, |row, time, rising| {
            writeln!(out, "{row},{time},{}", if rising { "rise" } else { "fall" })
        })?;
    } else if command == "diff" {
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
    } else {
        export(&mut out, &mut r, &flags, &window, run, &command, path)?;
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
    let mut write = |w: &mut dyn Write| -> Result<()> {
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
        if !raw {
            for (i, &col) in cols.iter().enumerate() {
                if i > 0 {
                    write!(w, ",")?;
                }
                csv_field(w, &r.labels()[col])?;
            }
            writeln!(w)?;
        }
        for run in runs.clone() {
            let rows = window.rows(r, run)?;
            if let Some(variables) = &variables {
                raw_header(w, variables, rows.end - rows.start, run)?;
            }
            write_rows(w, r, &cols, rows, raw)?;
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
        let mut file = BufWriter::new(File::create(&temp)?);
        if is_fst {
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
                let rows = window.rows(r, run)?;
                write_fst(file, r, &cols, rows)?;
            }
        } else {
            write(&mut file)?;
        }
        if is_fst && events.is_some() {
            fs::hard_link(temp, dest)?;
        } else {
            fs::rename(temp, dest)?;
        }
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
    use zams_cli::fst::{Kind, Writer};
    let vars = cols[1..]
        .iter()
        .map(|&c| {
            let label = r.labels()[c].as_str();
            let kind = if label.starts_with("d(") && label.ends_with(')') {
                Kind::Wire
            } else {
                Kind::Real
            };
            (label, kind)
        })
        .collect::<Vec<_>>();
    let mut writer = Writer::new(out, &vars)?;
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
            let fs = crate::cosim::Tick::Fs1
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
    if label.contains([',', '"', '\r', '\n']) {
        write!(w, "\"{}\"", label.replace('"', "\"\""))
    } else {
        write!(w, "{label}")
    }
}

struct RawVariable {
    name: String,
    kind: &'static str,
}

fn raw_variables(r: &Recording, cols: &[usize]) -> Result<Vec<RawVariable>> {
    let time = r.time_column()?;
    let mut reserved = BTreeSet::from(["time".to_owned()]);
    // ngspice also exposes v(node) as node. Reserve all selected probes
    // before assigning any coordinate names, regardless of export order.
    for &col in cols {
        let label = &r.labels()[col];
        if label.is_empty() || label.chars().any(|c| c.is_control() || c.is_whitespace()) {
            return Err(format!("invalid RAW variable name {label:?}").into());
        }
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
    Ok(cols
        .iter()
        .map(|&col| {
            let label = &r.labels()[col];
            let (name, kind) = if col == time {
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
            } else if label.starts_with("v(") {
                (label.clone(), "voltage")
            } else if label.starts_with("i(") {
                (label.clone(), "current")
            } else {
                (label.clone(), "notype")
            };
            RawVariable { name, kind }
        })
        .collect())
}

fn raw_header(w: &mut dyn Write, variables: &[RawVariable], count: u64, run: u64) -> Result<()> {
    writeln!(
        w,
        "Title: XWF2 run {run}\nPlotname: Transient Analysis\nFlags: real"
    )?;
    writeln!(
        w,
        "No. Variables: {}\nNo. Points: {count}\nVariables:",
        variables.len()
    )?;
    for (i, RawVariable { name, kind }) in variables.iter().enumerate() {
        writeln!(w, "\t{i}\t{name}\t{kind}")?;
    }
    writeln!(w, "Binary:")?;
    Ok(())
}

fn write_rows(
    w: &mut dyn Write,
    r: &mut Recording,
    cols: &[usize],
    range: Range<u64>,
    raw: bool,
) -> Result<()> {
    // Bound the row-major working set even when reading a legacy recording
    // whose group size was chosen independently of its column count.
    let rows_per_batch = ((1 << 20) / cols.len()).max(1) as u64;
    let mut row = range.start;
    let mut binary = Vec::new();
    while row < range.end {
        let end = r
            .block_end(row)
            .min(range.end)
            .min(row.saturating_add(rows_per_batch));
        let rows = (end - row) as usize;
        if raw {
            let width = 8 * cols.len();
            binary.resize(width * rows, 0);
            for (j, &col) in cols.iter().enumerate() {
                let values = r.samples(col, row..end)?;
                for (record, value) in binary.chunks_exact_mut(width).zip(values) {
                    record[j * 8..j * 8 + 8].copy_from_slice(&value.to_le_bytes());
                }
            }
            w.write_all(&binary)?;
        } else {
            let batch = cols
                .iter()
                .map(|&c| r.samples(c, row..end))
                .collect::<io::Result<Vec<_>>>()?;
            for i in 0..rows {
                write!(w, "{}", batch[0][i])?;
                for values in &batch[1..] {
                    write!(w, ",{}", values[i])?;
                }
                writeln!(w)?;
            }
        }
        row = end;
    }
    Ok(())
}
