use crate::{number, output_path, parse_flags, Result, Scratch};
use std::collections::BTreeMap;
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

--start SEC and --end SEC are inclusive. --run N selects a zero-based sweep run.
Slice and find default to run 0. Diff and export default to all runs (one RAW plot per run).
Meas, four and soa require --run for multi-run recordings. Use --no-prune for a sequential reference scan.
Eye defaults to a fixed clock (ideal edge at --phase, default 0). Each run starts a fresh clock.
PLL defaults: bandwidth 0.01/UI Hz, damping 1/sqrt(2), acquisition 128 UIs.
Recovery and target-BER analysis require at least 64 qualifying transitions.
Height is measured half a UI after the edge. Width and jitter are in seconds, height in volts.
The default threshold is mid-swing for one probe and zero for a differential pair.
Use --wave-in FILE and --other FILE in place of positional input files.
Output defaults to stdout. Diff requires equal time grids and defaults to zero tolerance.";

fn column(r: &Recording, name: &str) -> Result<usize> {
    if name == "time_s" {
        return Ok(r.time_column()?);
    }
    r.labels()
        .iter()
        .position(|s| s == name)
        .ok_or_else(|| format!("unknown waveform column {name:?}").into())
}

fn columns(r: &Recording, probes: Option<&String>) -> Result<Vec<usize>> {
    let Some(probes) = probes else {
        return Ok((0..r.labels().len()).collect());
    };
    if let Ok(index) = column(r, probes) {
        return Ok(vec![index]);
    }
    probes.split(',').map(|p| column(r, p.trim())).collect()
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
        "export" => allowed.extend(["--format", "--out"]),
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
    let run = flags.get("--run").map(|s| s.parse()).transpose()?;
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
    let raw = command == "export"
        && match flags.get("--format").ok_or("missing --format")?.as_str() {
            "csv" => false,
            "raw" => true,
            _ => return Err("--format requires csv or raw".into()),
        };
    let mut cols = columns(r, flags.get("--probe"))?;
    // RAW uses its first variable as the independent axis.
    if raw || flags.contains_key("--probe") {
        let time = r.time_column()?;
        cols.retain(|&c| c != time);
        cols.insert(0, time);
    }
    let runs = if command == "export" && !flags.contains_key("--run") {
        0..r.run_count()
    } else {
        run..run + 1
    };
    let mut write = |w: &mut dyn Write| -> Result<()> {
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
            if raw {
                raw_header(w, r, &cols, rows.end - rows.start, run)?;
            }
            write_rows(w, r, &cols, rows, raw)?;
        }
        w.flush()?;
        Ok(())
    };
    if let Some(dest) = flags.get("--out").filter(|s| s.as_str() != "-") {
        let dest = output_path(Path::new(dest))?;
        if dest == path.canonicalize()? {
            return Err("output would overwrite input waveform".into());
        }
        let stage = Scratch::in_dir(dest.parent().ok_or("missing output directory")?)?;
        let temp = stage.0.join("export");
        write(&mut BufWriter::new(File::create(&temp)?))?;
        fs::rename(temp, dest)?;
    } else {
        write(out)?;
    }
    Ok(())
}

fn csv_field(w: &mut dyn Write, label: &str) -> io::Result<()> {
    if label.contains([',', '"', '\r', '\n']) {
        write!(w, "\"{}\"", label.replace('"', "\"\""))
    } else {
        write!(w, "{label}")
    }
}

fn raw_header(
    w: &mut dyn Write,
    r: &Recording,
    cols: &[usize],
    count: u64,
    run: u64,
) -> Result<()> {
    writeln!(
        w,
        "Title: XWF2 run {run}\nPlotname: Transient Analysis\nFlags: real"
    )?;
    writeln!(
        w,
        "No. Variables: {}\nNo. Points: {count}\nVariables:",
        cols.len()
    )?;
    for (i, &c) in cols.iter().enumerate() {
        let label = &r.labels()[c];
        if label.is_empty() || label.chars().any(|c| c.is_control() || c.is_whitespace()) {
            return Err(format!("invalid RAW variable name {label:?}").into());
        }
        let (name, kind) = if i == 0 {
            ("time", "time")
        } else if label.starts_with("v(") {
            (label.as_str(), "voltage")
        } else if label.starts_with("i(") {
            (label.as_str(), "current")
        } else {
            (label.as_str(), "notype")
        };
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
