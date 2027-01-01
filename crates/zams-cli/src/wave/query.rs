use super::layout::{Layout, TraceLayout};
use super::raw::{validate_raw_name, RawAnalysis, Sweep};
use super::{vcd, WRITE_BUFFER_BYTES};
use crate::{cosim::Tick, number, parse_flags, Result, Scratch};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::ops::Range;
use std::path::Path;
use zams_cli::fst::{Kind, Writer};
use zams_cli::zwf::Reader;

mod diff;
mod events;
mod exchange;
mod post;
mod summary;
type Recording = Reader<File>;
type Flags = BTreeMap<String, String>;

fn frequency_axis(name: &str) -> bool {
    matches!(name, "frequency_hz" | "freq_hz" | "frequency" | "freq")
}

// Complex RAW stores two words even for a real sweep. Keep the second
// word available to explicit queries and lossless exports.
fn complex_frequency_scale(labels: &[String]) -> bool {
    matches!(labels, [axis, imag, ..] if frequency_axis(axis) && *imag == format!("imag({axis})"))
}

const HELP: &str = "Usage: zams wave COMMAND FILE.zwf [OPTIONS]
Use .zwf for indexed recordings.
  summary FILE [--signals A,B] [--max-signals N] [--from X] [--to Y] [--run N] [--json]
                                                   Compact JSON statistics for one run (default 8 signals)
  zoom   --wave-in FILE --probe LABEL --start SEC --end SEC [--run N]
                                                   Inspect a time interval
  query  --events FILE.events [--observe FILE.observe] [--signal GLOB]...
         [--dir a2d|d2a|a2d_real|d2a_real|observe] [--edge rising|falling|any]
         [--start SEC] [--end SEC] [--json] [-o OUT.csv]
                                                   Preview 20 rows in JSON or stream all as CSV
  query  FILE --probe A,B [--format csv | --json] [--out FILE]
                                                   Read named signals, requiring samples
  diff   FILE OTHER [--probe A,B] [--atol N] [--rtol N] [--format csv | --json] [--cross LEVEL]
         [--align] [--ttol SEC]                    Compare samples or align adaptive time grids
  zoom   FILE --probe LABEL --start SEC --end SEC  Summarize sample count, minimum and maximum
  find   FILE --probe LABEL --cross LEVEL          List interpolated threshold crossings
  eye    FILE --probe P[,N] --ui SEC [--phase SEC] [--threshold V] [--no-prune]
         [--cdr pll [--cdr-bw HZ] [--cdr-damping ZETA] [--cdr-lock-ui N]] [--target-ber BER]
                                                   Report NRZ eye width, height and TIE as JSON
         [--mode statistical [--modulation nrz|pam4] [--rj SEC] [--dj SEC]]
                                                   Conditional ISI and jitter PDFs, default BER 1e-3
  meas   FILE --meas '.meas tran NAME OP ...'      Evaluate a transient measurement
  four   FILE --probe LABEL --fundamental HZ [--harmonics N]
                                                   Project the last complete period
  fft    FILE --probe LABEL --sample-rate HZ       Transform a power-of-two block of uniform samples
         [--bin K [--samples N] [--harmonics H] [--window rectangular|hann] [--osr M]
          [--strobe L --threshold V --edge rising|falling] [--bins]
          [--min-enob B] [--min-sndr DB] [--min-sfdr DB] [--max-thd DB]]
  linearity FILE --probe LABEL --bits N [--method levels|transition|histogram]
         [--input RAMP] [--fit endpoint|best] [--samples N] [--strobe L --threshold V --edge rising|falling]
  soa    FILE --probe LABEL --limit X               Report the sampled absolute peak as JSON
  import FILE --out FILE.zwf [--plot N]           Read RAW or PSF-ASCII (zero-based plot)
  export FILE --format csv|npy|raw|psfascii [--probe A,B] [--out FILE]
                                                   Stream CSV, ngspice binary RAW or PSF-ASCII
  export FILE --format fst --out FILE.fst [--run N]
                                                   Export one time_s run at 1 fs
  export FILE --format vcd|fst --events FILE.events [--min-pulse-ps WIDTH] [--out FILE]
                                                   Merge cosim voltages and four-state transitions at 1 fs

Summary accepts inclusive --from and --to bounds. Use --json to include JSON errors.
Export with --json requires --out FILE for the converted data.
For scalar events, --edge counts both transitions in 0 to X/Z to 1 as rising
and both transitions in 1 to X/Z to 0 as falling.
--start SEC and --end SEC are inclusive. --run N selects a zero-based sweep run.
Query and find default to run 0. Diff and CSV/RAW export default to all runs (one RAW plot per run).
Multi-run CSV includes the zero-based run and sweep coordinates, even with --probe.
FST requires --run for multi-run recordings and a file destination.
VCD/FST --trace-layout scoped|flat defaults to scoped (cosim.analog and cosim.digital,
with contiguous digital bits packed MSB first). Flat keeps the original scalar labels.
Meas, four, fft and soa require --run for multi-run recordings. Use --no-prune for a sequential reference scan.
Eye defaults to a fixed clock centered on the circular mean of threshold crossings.
--phase sets the time reference (default 0). JSON phase echoes this reference except
in statistical mode, where it gives the measured edge phase in [0, UI).
PLL defaults: bandwidth 0.01/UI Hz, damping 1/sqrt(2), acquisition 128 UIs.
Recovery and target-BER analysis require at least 64 qualifying transitions.
Height is measured half a UI after the edge. Width and jitter are in seconds, height in volts.
The default threshold is mid-swing for one probe and zero for a differential pair.
Use --wave-in FILE and --other FILE in place of positional input files.
Output defaults to stdout. By default diff requires equal grids and uses zero tolerance.
With --align, diff linearly interpolates the union of knots and both ends of each run's
overlap. Times must be nondecreasing. All times and samples must be finite.
Equal times record both sides of a jump in order. No extrapolation.
--ttol SEC (e.g. 10p) implies --align. At each point compare both ways against the closest
amplitude within +/- SEC, clipped to the overlap. The larger error contributes to RMS.
Both directions must meet --atol + --rtol times the larger absolute amplitude.
--ttol also fails unmatched crossings or shifts over SEC, even with loose amplitude limits.
Aligned diff reports the largest matched shift on the original grids. --cross defaults
to the midpoint of the combined swing per run and probe. No arrivals give no shift.
Without alignment, diff defaults to compact CSV. Select --format for crossing counts, maximum absolute
crossing time shift (--cross defaults to 0) and maximum one-sided FFT amplitude change.
Crossings must match in order and direction within each run. FFT uses sample order and
requires a power of two samples (2 to 2^24) per nonempty run. Unavailable metrics are
blank in CSV and null in JSON. Query JSON contains columns and rows, with null for
nonfinite samples.";

pub(super) fn open_recording(path: impl AsRef<Path>) -> io::Result<Recording> {
    let file = crate::source_text::open_input_file(path.as_ref())?;
    Reader::open(file)
}

// XWF2 does not distinguish a SPICE subcircuit prefix from a cosim island.
// Keep all possible spellings through projection so an exact island wins
// and an ambiguous case-insensitive lookup never selects the first column.
fn hierarchy_match(probe: &str, label: &str) -> bool {
    (probe.starts_with("v(") || probe.starts_with("i("))
        && probe.contains('.')
        && probe.eq_ignore_ascii_case(label)
}

pub(super) fn column(r: &Recording, name: &str) -> Result<usize> {
    find_column(r, name)?.ok_or_else(|| format!("unknown waveform column {name:?}").into())
}

fn find_column(r: &Recording, name: &str) -> Result<Option<usize>> {
    // An empty entry in a probe list must never bind to an unnamed column.
    if name.trim().is_empty() {
        return Err("missing signal name".into());
    }
    if name == "time_s" {
        return Ok(Some(r.time_column()?));
    }
    // Preserve exact names for arbitrary recording columns and sweep axes.
    let labels = r.labels();
    if let Some(index) = labels.iter().position(|s| s == name) {
        return Ok(Some(index));
    }
    let Some(probe) = post::probe_label(name.trim()) else {
        return Ok(None);
    };
    let mut fallback = None;
    let mut ambiguous = false;
    for (index, label) in labels.iter().enumerate() {
        let Some(label) = post::probe_label(label) else {
            continue;
        };
        if label == probe {
            return Ok(Some(index));
        }
        if hierarchy_match(&probe, &label) {
            ambiguous |= fallback.is_some();
            fallback = Some((index, label));
        }
    }
    if ambiguous {
        return Err(format!("ambiguous waveform column {name:?}").into());
    }
    // Single-deck SPICE writes lowercase paths. Preserve mixed-case islands.
    Ok(fallback
        .filter(|(_, label)| !label.bytes().any(|b| b.is_ascii_uppercase()))
        .map(|(index, _)| index))
}

fn columns(r: &Recording, probes: Option<&String>) -> Result<Vec<usize>> {
    let Some(probes) = probes else {
        return Ok((0..r.labels().len()).collect());
    };
    if let Ok(index) = column(r, probes) {
        return Ok(vec![index]);
    }
    crate::deck::probe::list(probes)
        .map(|p| column(r, p))
        .collect()
}

pub(super) struct Window {
    pub(super) start: Option<f64>,
    pub(super) end: Option<f64>,
}
impl Window {
    // Rounding the print step before multiplying by the sample index can
    // put the product one ULP either side of the decimal endpoint. Only
    // widen whole-fs cuts, and never reach into another femtosecond.
    fn sampled_window(&self, r: &mut Recording, run: u64) -> Result<Self> {
        if matches!((self.start, self.end), (Some(a), Some(b)) if a > b) {
            return Err("waveform start exceeds end".into());
        }
        let mut bound = |s: f64, adjacent: fn(f64) -> f64| -> io::Result<f64> {
            let Some(fs) = Tick::Fs1.decimal_tick(s) else {
                return Ok(s);
            };
            let result = adjacent(s);
            // A run can contain both representations as distinct samples.
            // An exact endpoint takes precedence in that run.
            if fs == 0
                || Tick::Fs1.nearest_tick(result) != Some(fs)
                || !r.time_window(run, s, s)?.is_empty()
            {
                return Ok(s);
            }
            Ok(result)
        };
        Ok(Self {
            start: self.start.map(|s| bound(s, f64::next_down)).transpose()?,
            end: self.end.map(|s| bound(s, f64::next_up)).transpose()?,
        })
    }

    pub(super) fn sampled_rows(&self, r: &mut Recording, run: u64) -> Result<Range<u64>> {
        self.sampled_window(r, run)?.rows(r, run)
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
    if command == "query" && args.as_slice().iter().any(|a| a == "--events") {
        return events::query(args);
    }
    if command == "import" {
        let Some((path, options)) = args.as_slice().split_first() else {
            return Err("missing input waveform".into());
        };
        if crate::help::is_help(path) {
            return exchange::import(args);
        }
        let flags = parse_flags(options.iter().cloned(), &["--plot", "--out"])?
            .ok_or("expected wave import FILE --out FILE.zwf")?;
        let plot = flags.get("--plot").map_or(Ok(0), |s| crate::integer(s))?;
        flags.get("--out").ok_or("missing --out")?;
        crate::outcome::phase(crate::Exit::Input);
        super::raw::check_import(Path::new(path), plot)?;
        return exchange::import(args);
    }
    if command == "summary" {
        return summary::run(args.collect());
    }
    run_command(&command, args).map_err(|err| {
        if !matches!(command.as_str(), "eye" | "fft" | "query" | "diff") {
            return err;
        }
        if err
            .downcast_ref::<io::Error>()
            .is_some_and(|e| e.kind() == io::ErrorKind::UnexpectedEof)
        {
            return format!("[wave {command}] empty or truncated XWF2 recording").into();
        }
        crate::outcome::classify(err.as_ref()).error(format!("[wave {command}] {err}"))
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
            "--mode",
            "--modulation",
            "--rj",
            "--dj",
            "--cdr-bw",
            "--cdr-damping",
            "--cdr-lock-ui",
            "--target-ber",
        ]),
        "four" => allowed.extend(["--fundamental", "--harmonics", "--no-prune"]),
        "fft" => allowed.extend([
            "--sample-rate",
            "--bin",
            "--samples",
            "--harmonics",
            "--window",
            "--osr",
            "--strobe",
            "--threshold",
            "--edge",
            "--min-enob",
            "--min-sndr",
            "--min-sfdr",
            "--max-thd",
            "--bins",
            "--threads",
        ]),
        "linearity" => allowed.extend([
            "--bits",
            "--method",
            "--fit",
            "--input",
            "--samples",
            "--threads",
            "--strobe",
            "--threshold",
            "--edge",
        ]),
        "soa" => allowed.extend(["--limit", "--no-prune"]),
        "diff" => allowed.extend([
            "--other", "--atol", "--rtol", "--format", "--cross", "--align", "--ttol",
        ]),
        "query" => allowed.extend(["--out", "--format"]),
        "export" => allowed.extend([
            "--format",
            "--out",
            "--events",
            "--min-pulse-ps",
            "--trace-layout",
        ]),
        "find" => allowed.push("--cross"),
        "-h" | "--help" => {
            writeln!(crate::outcome::stdout(), "{HELP}")?;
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
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        return Ok(());
    };
    let get = |flag| flags.get(flag).ok_or_else(|| format!("missing {flag}"));
    if matches!(command, "diff" | "query") {
        if let Some(format) = flags.get("--format") {
            if !matches!(format.as_str(), "csv" | "json") {
                return Err(format!("--format requires csv or json, got {format:?}").into());
            }
        }
    }
    let comparison = (command == "diff")
        .then(|| diff::Options::parse(&flags))
        .transpose()?;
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
    crate::outcome::phase(crate::Exit::Input);
    if matches!(
        command,
        "meas" | "four" | "fft" | "linearity" | "soa" | "eye"
    ) {
        return post::run(command, &flags, path, &window, run);
    }
    let run = run.unwrap_or(0);
    let mut r = open_recording(path)?;
    if run >= r.run_count() {
        return Err(format!("unknown waveform run {run}").into());
    }
    let mut stdout = crate::outcome::stdout();
    if matches!(command, "query" | "export") {
        return export(&mut stdout, &mut r, &flags, &window, run, command, path);
    }
    let mut out = BufWriter::new(stdout);
    if command == "find" {
        let col = column(&r, get("--probe")?)?;
        let level = number("--cross", get("--cross")?)?;
        let window = window.sampled_window(&mut r, run)?;
        let rows = window.rows(&mut r, run)?;
        // A window wholly between samples can still contain a crossing.
        // Include one neighbor on each side, without crossing run boundaries.
        let bounds = r.run_rows(run)?;
        let brackets = rows.start.saturating_sub(1).max(bounds.start)
            ..rows.end.saturating_add(1).min(bounds.end);
        let json = crate::outcome::json();
        let full = json && !crate::outcome::report().json_files.is_empty();
        let mut crossings = Vec::new();
        let mut count = 0;
        if !json {
            writeln!(out, "row,time_s,direction")?;
        }
        r.crossings(col, brackets, level, |row, time, rising| {
            if window.start.is_some_and(|s| time < s) || window.end.is_some_and(|e| time > e) {
                return Ok(());
            }
            let direction = if rising { "rise" } else { "fall" };
            if !json {
                return writeln!(out, "{row},{time},{direction}");
            }
            if full || count < crate::machine::PREVIEW_ROWS {
                crossings.push(format!(r#"[{row},{},"{direction}"]"#, JsonNumber(time)));
            }
            count += 1;
            Ok(())
        })?;
        if json {
            writeln!(
                out,
                r#"{{"analysis":"find","columns":["row","time_s","direction"],"rows":[{}],"stream_count":{count}}}"#,
                crossings.join(",")
            )?;
        }
    } else if let Some(options) = comparison {
        let mut other = open_recording(get("--other")?)?;
        if r.run_count() != other.run_count() {
            return Err("waveform run counts differ".into());
        }
        let runs = if flags.contains_key("--run") {
            run..run + 1
        } else {
            0..r.run_count()
        };
        diff::compare(&mut out, &mut r, &mut other, runs, &window, options)?;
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
    let json = flags.get("--format").is_some_and(|f| f == "json");
    let events = flags.get("--events").map(Path::new);
    let is_vcd = flags.get("--format").is_some_and(|f| f == "vcd");
    let is_fst = flags.get("--format").is_some_and(|f| f == "fst");
    let layout = match flags.get("--trace-layout").map(String::as_str) {
        None => TraceLayout::default(),
        Some(_) if !is_vcd && !is_fst => {
            return Err("--trace-layout requires --format vcd or fst".into())
        }
        Some("scoped") => TraceLayout::Scoped,
        Some("flat") => TraceLayout::Flat,
        Some(_) => return Err("--trace-layout requires scoped or flat".into()),
    };
    let limit = flags.get("--min-pulse-ps").map(String::as_str);
    if events.is_some() && !is_vcd && !is_fst {
        return Err("--events requires --format vcd or fst".into());
    }
    if events.is_none() && (is_vcd || limit.is_some()) {
        return Err("VCD export and --min-pulse-ps require --events".into());
    }
    let npy = flags.get("--format").is_some_and(|f| f == "npy");
    let psf = flags.get("--format").is_some_and(|f| f == "psfascii");
    let raw = command == "export"
        && match flags.get("--format").ok_or("missing --format")?.as_str() {
            "csv" | "npy" | "vcd" | "fst" | "psfascii" => false,
            "raw" => true,
            _ => return Err("--format requires csv, npy, raw, psfascii, fst or vcd".into()),
        };
    let runs = if command == "export" && !flags.contains_key("--run") {
        0..r.run_count()
    } else {
        run..run + 1
    };
    let csv = flags.get("--format").is_some_and(|f| f == "csv");
    let multi_csv = runs.end - runs.start > 1 && csv;
    let probes = flags.get("--probe");
    let (mut cols, plot) = if raw {
        let (cols, plot) = raw_projection(r, probes, run)?;
        if plot.analysis == RawAnalysis::Op || r.noise_units().integrated {
            for run in runs.clone() {
                let rows = r.run_rows(run)?;
                if rows.end - rows.start != 1 {
                    return Err("unrecognized RAW sweep axis".into());
                }
            }
        }
        (cols, Some(plot))
    } else {
        (columns(r, probes)?, None)
    };
    if command == "export"
        && csv
        && !flags.contains_key("--probe")
        && complex_frequency_scale(r.labels())
    {
        cols.remove(1);
    }
    // Keep every coordinate needed to identify a projected sample. Imported
    // nested DC plots have two leading scales and no time column.
    if !raw && (is_fst || psf || probes.is_some()) {
        let prefix = match r.time_column() {
            Ok(time) if multi_csv || npy => 0..=time,
            Ok(time) => time..=time,
            Err(e) if is_fst => return Err(e.into()),
            Err(_) if matches!(dc_axes(r, run)?, Some((_, Some(_)))) => 0..=1,
            Err(_) => 0..=0,
        };
        cols.retain(|c| !prefix.contains(c));
        cols.splice(..0, prefix);
    }
    // Deduplicate aliases by resolved column, in request order. Distinct
    // sweep axes can share a label. RAW diagnoses duplicate names itself.
    if !raw && flags.contains_key("--probe") {
        let mut seen = BTreeSet::new();
        cols.retain(|&col| seen.insert(col));
    }
    let dest = flags.get("--out").filter(|s| s.as_str() != "-");
    if is_fst && dest.is_none() {
        return Err("FST requires --out FILE.fst (stdout is unsupported)".into());
    }
    if command == "export" && crate::outcome::json() {
        if dest.is_none() {
            return Err(crate::Exit::Usage
                .error("wave export --json requires --out FILE for the converted data"));
        }
        crate::outcome::field("format", crate::quoted(&flags["--format"]));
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
            return vcd::export_with_layout(
                vcd::Outputs {
                    complete: true,
                    vcd: Some(w),
                    fst: None,
                },
                r,
                &cols,
                events,
                limit,
                (window.start, window.end),
                layout,
            );
        }
        let mut buffer = RowBuffer {
            json,
            ..RowBuffer::default()
        };
        if npy {
            let multi = runs.end - runs.start > 1;
            let axes = if multi { csv_coordinates(r)? } else { vec![] };
            let mut names = if multi {
                vec!["run".to_string()]
            } else {
                vec![]
            };
            names.extend(
                cols.iter()
                    .map(|&c| axes.get(c).unwrap_or(&r.labels()[c]).clone()),
            );
            let mut ranges = vec![];
            let mut count = 0u64;
            for run in runs.clone() {
                let range = window.sampled_rows(r, run)?;
                count = count
                    .checked_add(range.end - range.start)
                    .ok_or("too many rows")?;
                ranges.push((run, range));
            }
            super::npy::header(w, &names, names.len(), count)?;
            for (run, range) in ranges {
                let mut start = range.start;
                while start < range.end {
                    let end = range
                        .end
                        .min(r.block_end(start))
                        .min(start.saturating_add(((1 << 20) / cols.len()).max(1) as u64));
                    let data = cols
                        .iter()
                        .map(|&c| r.samples(c, start..end))
                        .collect::<std::result::Result<Vec<_>, _>>()?;
                    for i in 0..(end - start) as usize {
                        super::npy::row(
                            w,
                            multi
                                .then_some(run as f64)
                                .into_iter()
                                .chain(data.iter().map(|v| v[i])),
                        )?;
                    }
                    start = end;
                }
            }
            w.flush()?;
            return Ok(());
        }
        for run in runs.clone() {
            if psf {
                let rows = window.sampled_rows(r, run)?;
                exchange::export(w, r, &cols, rows)?;
                continue;
            }
            if multi_csv {
                buffer.run_prefix = format!("{run},");
            }
            let (rows, raw_bytes) = if let Some(plot) = &plot {
                let (rows, bytes) = raw_header(w, plot, r, window, run)?;
                (rows, Some(bytes))
            } else {
                let rows = window.sampled_rows(r, run)?;
                if command == "query" && rows.is_empty() {
                    return Err("empty waveform window".into());
                }
                if run == runs.start {
                    if multi_csv {
                        w.write_all(b"run,")?;
                    }
                    if json {
                        write!(w, "{{{}\"columns\":[", crate::JSON_V1_PREFIX)?;
                    }
                    let coordinates = if multi_csv {
                        csv_coordinates(r)?
                    } else {
                        Vec::new()
                    };
                    for (i, &col) in cols.iter().enumerate() {
                        if i > 0 {
                            w.write_all(b",")?;
                        }
                        if json {
                            w.write_all(crate::quoted(&r.labels()[col]).as_bytes())?;
                        } else {
                            csv_field(w, coordinates.get(col).unwrap_or(&r.labels()[col]))?;
                        }
                    }
                    if json {
                        w.write_all(b"],\"rows\":[")?;
                    } else {
                        writeln!(w)?;
                    }
                }
                (rows, None)
            };
            write_rows(w, r, &cols, rows, raw_bytes, &mut buffer)?;
        }
        if json {
            writeln!(w, "]}}")?;
        }
        w.flush()?;
        Ok(())
    };
    if let Some(dest) = dest {
        let dest = zams_cli::publish::regular_output_path(Path::new(dest))
            .map_err(crate::outcome::output)?;
        if dest == zams_api::clean_canonicalize(path)? {
            return Err("output would overwrite input waveform".into());
        }
        if events
            .map(zams_api::clean_canonicalize)
            .transpose()?
            .as_ref()
            == Some(&dest)
        {
            return Err("output would overwrite input event log".into());
        }
        let stage = Scratch::in_dir(dest.parent().ok_or("missing output directory")?)
            .map_err(crate::outcome::output)?;
        let temp = stage.0.join("export");
        let mut file = File::create(&temp).map_err(crate::outcome::output)?;
        if is_fst {
            let file = BufWriter::new(file);
            if let Some(events) = events {
                vcd::export_with_layout(
                    vcd::Outputs {
                        complete: true,
                        vcd: None,
                        fst: Some(file),
                    },
                    r,
                    &cols,
                    events,
                    limit,
                    (window.start, window.end),
                    layout,
                )?;
            } else {
                let rows = window.sampled_rows(r, run)?;
                write_fst(file, r, &cols, rows, layout)?;
            }
        } else {
            write(&mut file)?;
            drop(file);
        }
        fs::rename(temp, &dest).map_err(crate::outcome::output)?;
        crate::outcome::artifact(&dest, &dest, true).map_err(crate::outcome::output)?;
    } else {
        // A bad late block or event must not leave a plausible partial trace
        // on stdout. Spool to disk to bound memory for large recordings.
        let stage = Scratch::new()?;
        let path = stage.0.join("rows");
        write(&mut File::create(&path)?)?;
        let mut stdout = BufWriter::with_capacity(WRITE_BUFFER_BYTES, out);
        io::copy(&mut File::open(path)?, &mut stdout)?;
        stdout.flush()?;
    }
    Ok(())
}

fn write_fst(
    out: BufWriter<File>,
    r: &mut Recording,
    cols: &[usize],
    rows: Range<u64>,
    mode: TraceLayout,
) -> Result<()> {
    let layout = mode.build(r.labels(), cols[1..].iter().copied())?;
    let mut writer = Writer::new_scoped(out, layout.declarations("zams"))?;
    let mut packed = layout
        .vars
        .iter()
        .any(|var| matches!(var.kind, Kind::Vector(_)))
        .then(PackedRows::default);
    let cols = std::iter::once(cols[0])
        .chain(layout.vars.iter().flat_map(|var| var.cols.iter().copied()))
        .collect::<Vec<_>>();
    let mut values = Vec::with_capacity(cols.len() - 1);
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
            if let Some(packed) = &mut packed {
                packed.write(&mut writer, &layout, fs, &values)?;
            } else {
                writer.row(fs, &values)?;
            }
        }
        row = end;
    }
    Ok(writer.finish()?)
}

// A sampled bus changes atomically once per row. The sparse FST API also
// needs the last point on a plateau before a real signal starts to slope.
#[derive(Default)]
struct PackedRows {
    previous: Vec<f64>,
    previous_fs: u64,
    plateau: Vec<bool>,
    bits: Vec<u8>,
}

impl PackedRows {
    fn write(
        &mut self,
        writer: &mut Writer<BufWriter<File>>,
        layout: &Layout,
        fs: u64,
        row: &[f64],
    ) -> Result<()> {
        let initial = self.previous.is_empty();
        if initial {
            self.plateau.resize(layout.vars.len(), false);
        } else {
            // Scoped declarations put all reals first, one column per handle.
            for (handle, var) in layout.vars.iter().enumerate() {
                if var.kind != Kind::Real {
                    break;
                }
                let old = self.previous[handle];
                let same = old.to_bits() == row[handle].to_bits();
                if self.plateau[handle] && !same {
                    writer.change_at(self.previous_fs, handle, old)?;
                }
                self.plateau[handle] = same;
            }
        }
        writer.time(fs)?;
        let mut start = 0;
        for (handle, var) in layout.vars.iter().enumerate() {
            let end = start + var.cols.len();
            let samples = &row[start..end];
            if initial
                || samples
                    .iter()
                    .zip(&self.previous[start..end])
                    .any(|(a, b)| a.to_bits() != b.to_bits())
            {
                if matches!(var.kind, Kind::Vector(_)) {
                    self.bits.clear();
                    for &value in samples {
                        if !matches!(value, 0. | 1. | 2. | 3.) {
                            return Err("invalid FST wire value".into());
                        }
                        self.bits.push(b"01xz"[value as usize]);
                    }
                    writer.change_vector_at(fs, handle, &self.bits)?;
                } else {
                    writer.change_at(fs, handle, samples[0])?;
                }
            }
            start = end;
        }
        self.previous.clear();
        self.previous.extend_from_slice(row);
        self.previous_fs = fs;
        Ok(())
    }
}

// Keep the run index, time axis and probe names stable. A generated
// coordinate must not shadow another parameter (e.g. run and sweep_run).
fn csv_coordinates(r: &Recording) -> Result<Vec<String>> {
    let time = r.time_column()?;
    let mut used = BTreeSet::from(["run".to_owned()]);
    used.extend(r.labels()[time..].iter().map(|s| s.to_ascii_lowercase()));
    let mut axes = r.labels()[..time].to_vec();
    let mut collisions = Vec::new();
    for label in &mut axes {
        if !used.insert(label.to_ascii_lowercase()) {
            collisions.push(label);
        }
    }
    for label in collisions {
        let base = format!("sweep_{label}");
        *label = base.clone();
        let mut suffix = 2;
        while !used.insert(label.to_ascii_lowercase()) {
            *label = format!("{base}_{suffix}");
            suffix += 1;
        }
    }
    Ok(axes)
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

struct RawPlot {
    analysis: RawAnalysis,
    variables: Vec<RawVariable>,
}

// RAW projections select whole complex variables. Requesting either recorded
// component or the original probe keeps both words, in real/imaginary order.
fn raw_ac_columns(r: &Recording, probes: Option<&String>) -> Result<Vec<usize>> {
    let Some(probes) = probes else {
        return Ok((0..r.labels().len()).collect());
    };
    let mut cols = vec![0, 1];
    let mut seen = BTreeSet::from([0]);
    for probe in crate::deck::probe::list(probes) {
        let index = match find_column(r, probe)? {
            Some(index) => index,
            None => column(r, &format!("real({probe})"))?,
        };
        let real = index - index % 2;
        if seen.insert(real) {
            if real + 1 >= r.labels().len() {
                return Err("incomplete complex RAW variable".into());
            }
            cols.extend([real, real + 1]);
        }
    }
    Ok(cols)
}

fn dc_sweep(label: &str, outer: bool) -> Option<Sweep> {
    [
        Sweep::Voltage,
        Sweep::Current,
        Sweep::Resistance,
        Sweep::Temperature,
        Sweep::Parameter,
    ]
    .into_iter()
    .find(|axis| label.eq_ignore_ascii_case(axis.axis(outer).0))
}

fn dc_axes(r: &mut Recording, run: u64) -> Result<Option<(Sweep, Option<Sweep>)>> {
    let Some(inner) = r.labels().first().and_then(|name| dc_sweep(name, false)) else {
        return Ok(None);
    };
    if let Some(outer) = r.labels().get(1).and_then(|name| dc_sweep(name, true)) {
        // A probe can also be named v(v-outer). At the first change of a
        // true outer coordinate the inner sweep restarts at its first value.
        let rows = r.run_rows(run)?;
        let mut start = rows.start;
        let mut first = None;
        while start < rows.end {
            let end = r.block_end(start).min(rows.end);
            let x = r.samples(0, start..end)?;
            let y = r.samples(1, start..end)?;
            let (x0, y0) = *first.get_or_insert((x[0], y[0]));
            if let Some(i) = y.iter().position(|&v| v != y0) {
                return Ok(Some((inner, (x[i] == x0).then_some(outer))));
            }
            start = end;
        }
    }
    Ok(Some((inner, None)))
}

// XWF2 keeps column labels, not the original RAW header. Invert the
// importer's layout and project the physical sample columns together with
// their logical RAW variables, so the existing binary writer can stream them.
fn raw_projection(
    r: &mut Recording,
    probes: Option<&String>,
    run: u64,
) -> Result<(Vec<usize>, RawPlot)> {
    if let Ok(time) = r.time_column() {
        let mut cols = columns(r, probes)?;
        cols.retain(|&col| col != time);
        cols.insert(0, time);
        let plot = raw_variables(r, &cols)?;
        return Ok((cols, plot));
    }

    let labels = r.labels();
    let mut reserved = BTreeSet::new();
    let mut variables = Vec::new();
    let mut add = |name: &str, unit| -> Result<()> {
        validate_raw_name(name)?;
        super::raw::reserve_name(&mut reserved, name)?;
        variables.push(RawVariable {
            name: name.into(),
            unit,
        });
        Ok(())
    };
    let (cols, analysis) = if complex_frequency_scale(labels) {
        let cols = raw_ac_columns(r, probes)?;
        add(&labels[0], "frequency")?;
        let (pairs, tail) = cols[2..].as_chunks::<2>();
        if !tail.is_empty() {
            return Err("incomplete complex RAW variable".into());
        }
        for &[re, im] in pairs {
            let name = labels[re]
                .strip_prefix("real(")
                .and_then(|s| s.strip_suffix(')'))
                .filter(|s| labels[im] == format!("imag({s})"))
                .ok_or("expected paired real and imaginary RAW variables")?;
            add(name, raw_probe_unit(name)?)?;
        }
        (cols, RawAnalysis::Ac)
    } else {
        let units = r.noise_units();
        let (analysis, axes) = if units.integrated || frequency_axis(&labels[0]) {
            if !units.integrated {
                add(&labels[0], "frequency")?;
            }
            (
                RawAnalysis::Noise {
                    current_input: units.current_input,
                    squared: units.squared,
                },
                usize::from(!units.integrated),
            )
        } else if let Some((inner, outer)) = dc_axes(r, run)? {
            let labels = r.labels();
            add(&labels[0], inner.axis(false).1.as_str())?;
            if let Some(axis) = outer {
                add(&labels[1], axis.axis(true).1.as_str())?;
            }
            (
                RawAnalysis::Dc(inner, outer),
                1 + usize::from(outer.is_some()),
            )
        } else {
            (RawAnalysis::Op, 0)
        };
        let labels = r.labels();
        let mut cols = columns(r, probes)?;
        cols.retain(|&col| col >= axes);
        for &col in &cols {
            let label = &labels[col];
            let unit = match (analysis.noise_types(units.integrated), label.as_str()) {
                (Some((output, _)), name) if bare_noise_source(name, "onoise_") => output.as_str(),
                (Some((_, input)), name) if bare_noise_source(name, "inoise_") => input.as_str(),
                _ => raw_probe_unit(label)?,
            };
            add(label, unit)?;
        }
        cols.splice(..0, 0..axes);
        (cols, analysis)
    };
    Ok((
        cols,
        RawPlot {
            analysis,
            variables,
        },
    ))
}

fn bare_noise_source(label: &str, prefix: &str) -> bool {
    label.strip_prefix(prefix).is_some_and(|source| {
        !source.contains(['+', '-', '/'])
            && crate::deck::probe::validate_name(source, "noise contributor").is_ok()
    })
}

fn raw_probe_unit(label: &str) -> Result<&'static str> {
    use super::raw::Observable;
    let unit = if label.starts_with("v(") {
        "voltage"
    } else if label.starts_with("i(") {
        "current"
    } else {
        "notype"
    };
    if unit != "notype" && Observable::parse(label).is_ok() {
        return Ok(unit);
    }
    // Leave arbitrary labels alone. In expressions, inspect every probe
    // before the VM can reinterpret a failed differential lookup as a-b.
    let lower = label.to_ascii_lowercase();
    let has_probe = lower.match_indices('(').any(|(i, _)| {
        let func = lower[..i]
            .rsplit(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .next()
            .unwrap();
        matches!(
            func,
            "v" | "i" | "vm" | "im" | "vr" | "ir" | "vi" | "ii" | "vp" | "ip" | "vdb" | "idb"
        )
    });
    if has_probe {
        let invalid = std::cell::Cell::new(false);
        let syntax = crate::batch_plan::check_expression(label, |key| {
            if let Some((head, _)) = key.split_once('(') {
                let probe = head.rsplit('.').next().unwrap();
                if matches!(probe, "v" | "i") && Observable::parse(&key[head.len() - 1..]).is_err()
                {
                    invalid.set(true);
                }
            }
            Ok(())
        });
        if syntax.is_err() || invalid.get() {
            return Err(format!("invalid RAW {unit} probe {label:?}").into());
        }
    }
    Ok("notype")
}

fn raw_variables(r: &Recording, cols: &[usize]) -> Result<RawPlot> {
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
            super::raw::reserve_name(&mut reserved, label)?;
        }
    }
    let variables = cols
        .iter()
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
        .collect::<Result<_>>()?;
    Ok(RawPlot {
        analysis: RawAnalysis::Tran,
        variables,
    })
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
    plot: &RawPlot,
    r: &mut Recording,
    window: &Window,
    run: u64,
) -> Result<(Range<u64>, u64)> {
    // Check every final token, including generated sweep names, before
    // emitting any part of the header to a potentially non-seekable stream.
    let variables = &plot.variables;
    for variable in variables {
        validate_raw_name(&variable.name)?;
    }
    // Only the run index validated by the reader contributes to the title.
    // Use the same selection for the header and the streamed binary rows.
    let rows = if plot.analysis == RawAnalysis::Tran {
        window.sampled_rows(r, run)?
    } else if window.start.is_none() && window.end.is_none() {
        r.run_rows(run)?
    } else {
        if plot.analysis == RawAnalysis::Op || r.noise_units().integrated {
            return Err("operating point has no sweep axis".into());
        }
        summary::sweep_window(r, run, 0, window)?
    };
    let (flags, stride) = if plot.analysis == RawAnalysis::Ac {
        ("complex", 2)
    } else {
        ("real", 1)
    };
    let (count, bytes) = raw_counts(&rows, variables.len() * stride)?;
    writeln!(
        w,
        "Title: XWF2 run {run}\nPlotname: {}\nFlags: {flags}",
        match plot.analysis {
            RawAnalysis::Noise { squared, .. } if r.noise_units().integrated =>
                RawAnalysis::integrated_noise_name(squared),
            _ => plot.analysis.names().0,
        }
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
    run_prefix: String,
    json: bool,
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
            if scratch.json {
                for i in 0..(end - row) as usize {
                    if row != range.start || i != 0 {
                        w.write_all(b",")?;
                    }
                    w.write_all(b"[")?;
                    for (j, values) in scratch.batch.iter().enumerate() {
                        if j > 0 {
                            w.write_all(b",")?;
                        }
                        write!(w, "{}", JsonNumber(values[i]))?;
                    }
                    w.write_all(b"]")?;
                }
            } else {
                write_csv_batch(w, scratch)?;
            }
        }
        row = end;
    }
    if raw_bytes.is_some_and(|remaining| remaining != 0) {
        return Err("RAW data shorter than declared point count".into());
    }
    Ok(())
}

struct JsonNumber(f64);

impl JsonNumber {
    fn optional(value: Option<f64>) -> Self {
        Self(value.unwrap_or(f64::NAN))
    }
}

impl std::fmt::Display for JsonNumber {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if !self.0.is_finite() {
            f.write_str("null")
        } else if self.0.to_bits() == (-0.0_f64).to_bits() {
            // JSON consumers commonly parse -0 as an integer and lose its sign.
            f.write_str("-0.0")
        } else {
            self.0.fmt(f)
        }
    }
}

fn write_csv_batch(w: &mut dyn Write, scratch: &mut RowBuffer) -> io::Result<()> {
    let RowBuffer {
        bytes: buffer,
        batch,
        previous,
        ..
    } = scratch;
    // Leave room for one final field, even a subnormal in decimal notation.
    buffer.reserve(WRITE_BUFFER_BYTES + 512);
    previous.resize(batch.len(), 0..0);
    let mut buffered = 0;
    for i in 0..batch[0].len() {
        buffer.extend_from_slice(scratch.run_prefix.as_bytes());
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
        let mut w = zams_cli::zwf::Writer::new(File::create(dir.0.join("wave"))?, &labels)?;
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

    #[test]
    fn inclusive_print_window_keeps_the_soa_peak_in_all_five_commands() -> Result<()> {
        crate::command_tests::isolated(&[], || {
            use crate::outcome::report;
            let labels = ["time_s", "v(a)"].map(String::from);
            let mut writer = zams_cli::zwf::Writer::new(File::create("win.zwf")?, &labels)?;
            for k in 0..=40 {
                writer.row(&[k as f64 * 1e-6, f64::from(k == 15)])?;
            }
            writer.finish()?;
            let args = [
                "win.zwf", "--probe", "v(a)", "--start", "15u", "--end", "17u",
            ];
            let body = || String::from_utf8(std::mem::take(&mut report().body));
            let invoke = |command: &str, extra: &[&str]| {
                run(std::iter::once(command)
                    .chain(args)
                    .chain(extra.iter().copied())
                    .map(str::to_owned)
                    .collect())
            };
            invoke("soa", &["--limit", "0.5"])?;
            assert_eq!(report().exit, crate::Exit::Fail);
            assert!(body()?.contains(r#""violated":true"#));
            crate::wave::zoom(args.map(String::from).to_vec())?;
            assert!(body()?.contains("[[3,0,1]]"));
            run(["summary", "win.zwf", "--from", "15u", "--to", "17u"]
                .map(String::from)
                .to_vec())?;
            let summary = body()?;
            assert!(summary.contains(r#""points":3"#) && summary.contains(r#""max":1"#));
            for command in ["query", "export"] {
                invoke(command, &["--format", "csv", "--out", command])?;
                assert_eq!(
                    fs::read_to_string(command)?,
                    format!(
                        "time_s,v(a)\n{},1\n{},0\n{},0\n",
                        15. * 1e-6,
                        16. * 1e-6,
                        17. * 1e-6
                    )
                );
            }
            Ok(())
        })
    }

    #[test]
    fn point_windows_match_print_products_but_preserve_exact_cuts() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("grid");
        let labels = ["time_s", "v(a)"].map(String::from);
        let point = |reader: &mut Recording, t| {
            Window {
                start: Some(t),
                end: Some(t),
            }
            .sampled_rows(reader, 0)
        };
        for fs in [
            1_000,
            1_000_000,
            7_000_000,
            100_000_000,
            300_000_000,
            1_000_000_000,
            10_000_000_000,
            1_000_000_000_000_u64,
        ] {
            let step = fs as f64 / 1e15;
            let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?;
            for k in 0..=40 {
                writer.row(&[k as f64 * step, k as f64])?;
            }
            writer.finish()?;
            let mut reader = open_recording(&path)?;
            for k in 0..=40 {
                let t = (k * fs) as f64 / 1e15;
                assert_eq!(point(&mut reader, t)?, k..k + 1, "{fs} fs, point {k}");
            }
        }
        let t = 15e-6_f64;
        let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?;
        for time in [
            t.next_down(),
            t,
            t,
            t.next_up(),
            1_f64.next_down().next_down(),
        ] {
            writer.row(&[time, 0.])?;
        }
        writer.finish()?;
        let mut reader = open_recording(path)?;
        assert_eq!(point(&mut reader, t)?, 1..3);
        assert!(point(&mut reader, t.next_up().next_up())?.is_empty());
        assert!(point(&mut reader, 1.)?.is_empty());
        Ok(())
    }

    #[test]
    fn diff_tolerances_are_strict_and_located_before_file_access() -> Result<()> {
        for flag in ["--atol", "--rtol"] {
            let reject = |args: &[&str]| {
                let error = run(["diff", "missing-left", "missing-right"]
                    .into_iter()
                    .chain(args.iter().copied())
                    .map(str::to_owned)
                    .collect())
                .unwrap_err()
                .to_string();
                assert!(
                    error.starts_with("[wave diff] ") && error.contains(flag),
                    "{error}"
                );
                assert_eq!(error.lines().count(), 1);
                error
            };
            for bad in [
                "-1n", "-1e-999", "NaN", "inf", "1e308k", "1e+", "1.2.3", "1Megjunk", "1mAv",
                "1milV", "1kHz2", "1\n2", "  ", ".5A", "1e-3a",
            ] {
                let error = reject(&[flag, bad]);
                assert!(error.contains(&format!("{bad:?}")), "{error}");
                if bad.starts_with('-') {
                    assert!(error.contains("nonnegative"), "{error}");
                }
                if matches!(bad, ".5A" | "1e-3a") {
                    for hint in ["ambiguous", "1e-18", "1amp"] {
                        assert!(error.contains(hint), "{error}");
                    }
                }
            }
            for args in [
                &[flag][..],
                &[flag, ""],
                &[flag, "--probe", "a"],
                &[flag, "1", flag, "2"],
            ] {
                reject(args);
            }
            for (literal, expected) in [
                ("-0.0", -0.0_f64),
                ("1e-18", 1e-18),
                ("1mA", 0.001),
                ("1amp", 1.),
                ("+1e310m", 1e307),
            ] {
                let flags = Flags::from([(flag.to_owned(), literal.to_owned())]);
                assert_eq!(diff::tolerance(&flags, flag)?.to_bits(), expected.to_bits());
            }
        }
        Ok(())
    }

    fn diff_output(left: &Path, right: &Path, flags: &Flags) -> Result<(String, bool)> {
        let mut a = Reader::open(File::open(left)?)?;
        let mut b = Reader::open(File::open(right)?)?;
        let mut out = Vec::new();
        let runs = 0..a.run_count();
        let result = diff::compare(
            &mut out,
            &mut a,
            &mut b,
            runs,
            &Window {
                start: None,
                end: None,
            },
            diff::Options::parse(flags)?,
        );
        if let Err(e) = &result {
            assert_eq!(e.to_string(), "waveform difference exceeds tolerance");
        }
        Ok((String::from_utf8(out)?, result.is_ok()))
    }

    #[test]
    fn diff_json_and_csv_metrics_are_exact_across_worker_counts() -> Result<()> {
        let dir = Scratch::new()?;
        let a = dir.0.join("left");
        let b = dir.0.join("right");
        let labels = ["time_s", "v(a,b)", "flat\"line"].map(String::from);
        for (path, gain) in [(&a, 1.), (&b, 2.)] {
            let mut writer = zams_cli::zwf::Writer::new(File::create(path)?, &labels)?;
            for (i, value) in [-0., 1., 0., -1.].into_iter().enumerate() {
                writer.row(&[i as f64, gain * value, -0.])?;
            }
            writer.finish()?;
        }
        let check = || {
            let mut flags = Flags::from([
                ("--format".into(), "json".into()),
                ("--cross".into(), "500m".into()),
            ]);
            let (json, ok) = diff_output(&a, &b, &flags).unwrap();
            assert!(!ok);
            assert_eq!(json, concat!(
                "{\"schema_version\":1,\"atol\":0,\"rtol\":0,\"cross\":0.5,\"probes\":[",
                "{\"probe\":\"v(a,b)\",\"samples\":4,\"mismatches\":2,\"max_abs\":1,",
                "\"rms\":0.7071067811865476,\"time_s\":1,\"crossings_left\":2,\"crossings_right\":2,",
                "\"crossing_delta_s\":0.25,\"spectral_delta\":1},",
                "{\"probe\":\"flat\\\"line\",\"samples\":4,\"mismatches\":0,\"max_abs\":0,\"rms\":0,",
                "\"time_s\":null,\"crossings_left\":0,\"crossings_right\":0,",
                "\"crossing_delta_s\":null,\"spectral_delta\":0}]}\n"));
            flags.insert("--format".into(), "csv".into());
            flags.insert("--rtol".into(), "0.5".into());
            let (csv, ok) = diff_output(&a, &b, &flags).unwrap();
            assert!(ok);
            assert_eq!(csv, concat!(
                "probe,samples,mismatches,max_abs,rms,time_s,crossings_left,crossings_right,crossing_delta_s,spectral_delta\n",
                "\"v(a,b)\",4,0,1,0.7071067811865476,1,2,2,0.25,1\n",
                "\"flat\"\"line\",4,0,0,0,,0,0,,0\n"));
        };
        for workers in [1, 20] {
            std::thread::scope(|scope| {
                for _ in 0..workers {
                    scope.spawn(check);
                }
            });
        }
        Ok(())
    }

    #[test]
    fn diff_keeps_crossings_and_spectra_within_runs_and_preserves_peak_time_sign() -> Result<()> {
        let dir = Scratch::new()?;
        let a = dir.0.join("left");
        let b = dir.0.join("right");
        let labels = ["time_s", "x"].map(String::from);
        for (path, value) in [(&a, 1.), (&b, 1_f64.next_up())] {
            let mut writer = zams_cli::zwf::Writer::new(File::create(path)?, &labels)?;
            for v in [-1., value] {
                writer.start_run();
                writer.row(&[-0., v])?;
                writer.row(&[1., v])?;
            }
            writer.finish()?;
        }
        let flags = Flags::from([("--format".into(), "json".into())]);
        let (json, ok) = diff_output(&a, &b, &flags)?;
        assert!(!ok);
        let ulp = f64::EPSILON;
        let rms = ulp * 0.5_f64.sqrt();
        assert!(json.ends_with(&format!(
            "\"samples\":4,\"mismatches\":2,\"max_abs\":{ulp},\"rms\":{rms},\"time_s\":-0.0,\
             \"crossings_left\":0,\"crossings_right\":0,\"crossing_delta_s\":null,\"spectral_delta\":{ulp}}}]}}\n"
        )), "{json}");
        Ok(())
    }

    #[test]
    fn diff_unmatched_edges_and_nonfinite_samples_keep_reports_parseable() -> Result<()> {
        let left = recording(&[-1., 1., 1., -1.])?;
        let right = recording(&[1., -1., -1., f64::INFINITY])?;
        let a = left.0.join("wave");
        let b = right.0.join("wave");
        let mut flags = Flags::from([("--format".into(), "json".into())]);
        let (json, ok) = diff_output(&a, &b, &flags)?;
        assert!(!ok);
        assert!(json.ends_with(concat!(
            "\"max_abs\":null,\"rms\":null,\"time_s\":3,\"crossings_left\":2,\"crossings_right\":1,",
            "\"crossing_delta_s\":null,\"spectral_delta\":null}]}\n")), "{json}");
        flags.insert("--format".into(), "csv".into());
        assert!(diff_output(&a, &b, &flags)?
            .0
            .ends_with("v(out),4,4,inf,inf,3,2,1,,\n"));
        Ok(())
    }

    #[test]
    fn headerless_events_accept_only_an_initial_bom_and_keep_failed_exports_intact() -> Result<()> {
        let dir = Scratch::new()?;
        let input = dir.0.join("input wave.zwf");
        let log = dir.0.join("pin events");
        let dest = dir.0.join("output wave.vcd");
        let mut w =
            zams_cli::zwf::Writer::new(File::create(&input)?, &["time_s".into(), "d(q)".into()])?;
        w.row(&[0., 0.])?;
        w.row(&[1e-12, 1.])?;
        w.finish()?;
        let export = || {
            run(vec![
                "export".into(),
                input.display().to_string(),
                "--events".into(),
                log.display().to_string(),
                "--format".into(),
                "vcd".into(),
                "--out".into(),
                dest.display().to_string(),
            ])
        };
        let first = "0.0000000000000000\ta2d\tq\t0\r\n";
        let last = "1.0000000000000000\ta2d\tq\t1\r\n";
        fs::write(&log, format!("\u{feff}{first}{last}"))?;
        export()?;
        let expected = fs::read_to_string(&dest)?;
        assert!(expected.contains("#1000\n1s1\n"));
        fs::write(&log, format!("{first}\u{feff}{last}"))?;
        assert!(export().unwrap_err().to_string().contains("line 2"));
        assert_eq!(fs::read_to_string(dest)?, expected);
        assert_eq!(fs::read_dir(&dir.0)?.count(), 3);
        Ok(())
    }

    #[test]
    fn query_json_and_csv_preserve_signed_zero_and_one_ulp() -> Result<()> {
        let dir = recording(&[-0., 0., 1_f64.next_up(), f64::NAN])?;
        let path = dir.0.join("wave");
        for (format, expected) in [
            ("csv", "time_s,v(out)\n0,-0\n1,0\n2,1.0000000000000002\n3,NaN\n"),
            ("json", "{\"schema_version\":1,\"columns\":[\"time_s\",\"v(out)\"],\"rows\":[[0,-0.0],[1,0],[2,1.0000000000000002],[3,null]]}\n"),
        ] {
            let dest = dir.0.join(format);
            run(vec!["query".into(), path.display().to_string(), "--probe".into(), "V(OUT),v(out)".into(),
                "--format".into(), format.into(), "--out".into(), dest.display().to_string()])?;
            assert_eq!(fs::read_to_string(dest)?, expected);
        }
        rejects(
            &dir,
            "query",
            &["--probe", "v(out)", "--format", "raw"],
            "--format",
        );
        Ok(())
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
        let path = dir.0.join("channels.zwf");
        let labels = ["time_s", "v(a,b)", "i(src)", "v(z)"].map(String::from);
        let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?;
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
                zams_cli::zwf::Writer::new(File::create(&path)?, &labels.map(String::from))?;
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
            b"run,step,time_s,v(out)\n0,-0,0,0\n0,-0,1,2\n1,0,0,-0\n",
        )
    }

    #[test]
    fn buffered_csv_preserves_probe_order_and_quoted_header() -> Result<()> {
        let out = export_channels("csv")?;
        let mut expected = b"run,time_s,i(src),v(z),\"v(a,b)\"\n".to_vec();
        for run in 0..5 {
            for i in 0..1640 {
                writeln!(expected, "{run},{i},-0,-1.5,{}.25", run * 10000 + i)?;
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
        let path = dir.0.join("input.zwf");
        let labels = ["step", "time_s", "v(a,b)", "i(src)", "d(bit)"].map(String::from);
        let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?;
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
    fn raw_operating_points_validate_only_selected_runs() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("points.zwf");
        let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &["v(out)".into()])?;
        for value in [1., 2.] {
            writer.start_run();
            writer.row(&[value])?;
        }
        writer.finish()?;
        let mut reader = Reader::open(File::open(&path)?)?;
        let mut flags = Flags::from([("--format".into(), "raw".into())]);
        let window = Window {
            start: None,
            end: None,
        };
        let mut all = Vec::new();
        export(&mut all, &mut reader, &flags, &window, 0, "export", &path)?;
        let mut selected = Vec::new();
        for run in 0..2 {
            flags.insert("--run".into(), run.to_string());
            export(
                &mut selected,
                &mut reader,
                &flags,
                &window,
                run,
                "export",
                &path,
            )?;
            assert!(selected.ends_with(&(run as f64 + 1.).to_le_bytes()));
        }
        assert_eq!(all, selected);

        let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &["v(out)".into()])?;
        writer.row(&[1.])?;
        writer.row(&[2.])?;
        writer.start_run();
        writer.row(&[3.])?;
        writer.finish()?;
        let mut reader = Reader::open(File::open(&path)?)?;
        let mut out = Vec::new();
        export(&mut out, &mut reader, &flags, &window, 1, "export", &path)?;
        assert!(out.ends_with(&3_f64.to_le_bytes()));
        flags.remove("--run");
        assert!(export(&mut out, &mut reader, &flags, &window, 0, "export", &path).is_err());
        Ok(())
    }

    #[test]
    fn raw_noise_units_apply_only_to_bare_variables() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("noise.zwf");
        let labels = [
            "frequency",
            "onoise_spectrum",
            "onoise_spectrum*2",
            "inoise_spectrum/2",
            "onoise_r1",
            "onoise_x1.r2_thermal",
            "onoise_spectrum/2",
            "onoise_spectrum+v()",
            "inoise_spectrum+vm()",
        ]
        .map(String::from);
        zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?.finish()?;
        let mut reader = Reader::open(File::open(path)?)?;
        let (_, plot) = raw_projection(&mut reader, Some(&labels[1..7].join(",")), 0)?;
        assert_eq!(plot.variables[1].unit, "voltage-density");
        assert_eq!(plot.variables[2].unit, "notype");
        assert_eq!(plot.variables[3].unit, "notype");
        assert_eq!(plot.variables[4].unit, "voltage-density");
        assert_eq!(plot.variables[5].unit, "voltage-density");
        assert_eq!(plot.variables[6].unit, "notype");
        for label in &labels[7..] {
            assert!(
                raw_projection(&mut reader, Some(label), 0).is_err(),
                "{label}"
            );
        }
        Ok(())
    }

    #[test]
    fn raw_rejects_invalid_time_and_probe_metadata() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("input.zwf");
        let labels = [
            "time_s",
            "v()",
            "v(a,)",
            "i(a,b)",
            "i(src",
            "v(a)\nBinary:",
            "v()*2",
            "i(src)+",
            "v(a)+v()",
            "v(a)+i(x,y)",
            "2*v(a)+i()",
            "abs(v(a)+v(,b))",
            "vm(a)+idb(x,y)",
            "vr()",
            "vi(a,)",
            "vp(,b)",
            "vdb()",
            "im(x,y)",
            "ir(a,b)",
            "ii()",
            "ip(x,y)",
            "ac1.IDB(x,y)",
        ]
        .map(String::from);
        zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?.finish()?;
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
        let path = dir.0.join("input.zwf");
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
        zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?.finish()?;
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
        let path = dir.0.join("input.zwf");
        let labels = ["time_s", "state"].map(String::from);
        zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?.finish()?;
        let mut reader = Reader::open(File::open(path)?)?;
        let mut vars = raw_variables(&reader, &[0, 1])?;
        let window = Window {
            start: None,
            end: None,
        };
        let mut out = Output::default();
        for c in ('\0'..='\x1f').chain(['\x7f', ' ', '\u{a0}']) {
            vars.variables[1].name = format!("sweep_step{c}Binary:");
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
        let path = dir.0.join("input.zwf");
        let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &["time_s".into()])?;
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
        let path = dir.0.join("input.zwf");
        let mut labels = vec!["time_s".into()];
        labels.extend((1..12).map(|i| format!("v({i})")));
        let mut writer = zams_cli::zwf::Writer::new(File::create(&path)?, &labels)?;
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
