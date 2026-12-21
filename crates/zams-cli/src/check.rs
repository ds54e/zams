//! Ordered qualification using the same CSV bytes as the simulation commands.
use crate::{
    compile,
    deck::{self, LoadedDeck},
    measure, parse_flags, quoted, sample_number, sim, Result, Scratch, JSON_V1_PREFIX,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;
use zams_cli::cosim_config::reader::Json;
use zams_solve::{
    incremental_cache::{PrefixCacheKey, PrefixCacheStore, PrefixInputs},
    Node, Simulator,
};

const HELP: &str = r#"Usage: zams check --manifest FILE [--threads N] [--determinism-threads 1,4] [--json] [--osdi PATH]
       zams check --netlist FILE [--probe EXPR] [--golden-csv FILE] [--max-abs-v VOLTS]
                  [--determinism-threads 1,4] [--preset cx|ax|mx] [--json] [--osdi PATH]

Both modes accept --incremental --cache-dir DIR [--prefix-time SEC] [--verify-cold].

Qualify SPICE or Spectre decks in manifest order. Example JSON manifest
  {"schema_version":1,"cases":[
    {"name":"tt","netlist":"tt.sp","probe":"v(out)","preset":"cx",
     "golden_csv":"tt.csv","max_abs_v":0.001}
  ]}
Each case needs a unique name and a netlist. Paths are relative to the manifest.
Use --osdi for trusted model libraries shared by all cases (repeatable).

Version 2 requires a golden_csv or at least one meas bound per case.
  {"schema_version":2,"cases":[
    {"name":"step","netlist":"step.sp","analysis":"tran","grid_mode":"pwl",
     "golden_csv":"ref.csv","meas":[{"name":"delay","min":0,"max":1e-9},
       {"name":"level","target":1,"abs_tol":0.001,"rel_tol":0.01}]}
  ]}
  analysis       tran (default), dc, ac or noise. Use the corresponding command's
                 CSV columns. For AC, supply a probe and magnitude or magnitude_db
                 and/or phase_deg, or the full ac CSV. Noise uses PSD columns.
  grid_mode      strict (default) or interpolate (alias pwl). The reference must
                 cover every candidate sample. Both grids contribute breakpoints.
  meas           Check each matching .meas result (tran, dc, ac) at every point.
                 Target error limit is abs_tol + rel_tol * abs(target).
  Tolerances     max_abs_v defaults to 0.002 V (maximum). Current error uses
                 max(1 nA, 1% of reference). AC defaults to max_abs_db 0.1 and
                 max_abs_deg 1. Noise defaults to max_noise_pct 1 (percent).
                 Mixed units are reported separately in max_error_by_unit.

  --probe EXPR             Comma-separated sim probes, e.g. v(in),v(out).
                           Defaults to golden probes or all named sim signals.
  --golden-csv FILE        Match sim CSV by probe name on the same time_s grid.
                           Allow timestamp roundoff only, with no interpolation.
  --max-abs-v VOLTS        Maximum absolute error (default 1e-3 V, zero allowed).
  --threads N              Solver workers per run (1..20, default 1).
  --determinism-threads    Run at 1 and each distinct additional worker count,
                           including --threads if supplied.
                           Require identical waveform CSV SHA-256 (0 ULP).
  --incremental            Save or resume a checkpoint for each sweep point.
                           cache_hit is true when every point and worker count
                           resumed. Hits include speedup_vs_cold in the report.
  --cache-dir DIR          Required with --incremental. Holds up to 128 checkpoints.
  --prefix-time SEC        Stop strictly inside the transient (e.g. 5e-9).
                           Overrides prefix_time in seconds set per case or
                           for the whole manifest. Defaults to tstop/2.
  --verify-cold            Also simulate from zero with the same prefix stop.
                           Require identical full CSV SHA-256 (0 ULP).
                           Speedup uses measured times with this flag. Otherwise
                           it uses the saved prefix solve time to estimate cold time.
  --json                   Print a schema v1 summary. Unmeasured gates are null.
Exit 0 for all PASS, 1 on FAIL, INCONCLUSIVE or invalid input."#;

#[derive(Default)]
struct Case {
    name: String,
    netlist: PathBuf,
    probe: Option<String>,
    golden_csv: Option<PathBuf>,
    max_abs_v: Option<f64>,
    preset: Option<String>,
    prefix_time: Option<f64>,
    checks: Option<Checks>,
}

#[derive(Default, Clone, Copy, PartialEq)]
enum Analysis {
    #[default]
    Tran,
    Dc,
    Ac,
    Noise,
}

impl Analysis {
    fn command(self) -> &'static str {
        match self {
            Self::Tran => "sim",
            Self::Dc => "dc",
            Self::Ac => "ac",
            Self::Noise => "noise",
        }
    }
}

#[derive(Default)]
struct Checks {
    analysis: Analysis,
    interpolate: Option<bool>,
    meas: Vec<Bound>,
    max_abs_db: Option<f64>,
    max_abs_deg: Option<f64>,
    max_noise_pct: Option<f64>,
}

fn grid_mode(json: &mut Json<'_>) -> Result<bool> {
    match json.string()?.as_str() {
        "strict" | "exact" => Ok(false),
        "interpolate" | "pwl" => Ok(true),
        _ => Err("grid_mode requires strict, interpolate or pwl".into()),
    }
}

struct Bound {
    name: String,
    min: f64,
    max: f64,
}

impl Bound {
    fn parse(json: &mut Json<'_>) -> Result<Self> {
        let mut name = String::new();
        let (mut min, mut max, mut target, mut abs, mut rel) = (None, None, None, None, None);
        json.object(|key, j| {
            match key {
                "name" => name = j.string()?.to_ascii_lowercase(),
                "min" => min = Some(j.finite()?),
                "max" => max = Some(j.finite()?),
                "target" => target = Some(j.finite()?),
                "abs_tol" => abs = Some(j.nonnegative()?),
                "rel_tol" => rel = Some(j.nonnegative()?),
                _ => return Err(format!("unknown meas field {key:?}").into()),
            }
            Ok(())
        })?;
        if name.is_empty() || name.contains(char::is_whitespace) {
            return Err("expected a .meas name".into());
        }
        let range = min.is_some() || max.is_some();
        let tolerance = abs.is_some() || rel.is_some();
        let (min, max) = match target {
            None if range && !tolerance => (min.unwrap_or(f64::MIN), max.unwrap_or(f64::MAX)),
            Some(t) if !range && tolerance => {
                let limit = abs.unwrap_or(0.) + rel.unwrap_or(0.) * t.abs();
                (t - limit, t + limit)
            }
            _ => return Err("meas requires min/max or target with abs_tol and/or rel_tol".into()),
        };
        if !min.is_finite() || !max.is_finite() || min > max {
            return Err(format!("invalid .meas bounds for {name}").into());
        }
        Ok(Self { name, min, max })
    }
}

fn input(path: &Path) -> Result<File> {
    if !path.is_file() {
        return Err(format!(
            "missing input file or not a regular file: {}",
            path.display()
        )
        .into());
    }
    File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()).into())
}

fn prefix_seconds(time: f64) -> Result<f64> {
    if !time.is_finite() || time <= 0. {
        return Err("prefix_time must be finite and positive".into());
    }
    Ok(time)
}

fn manifest_case(json: &mut Json<'_>, base: &Path) -> Result<Case> {
    let mut case = Case::default();
    json.object(|key, j| {
        match key {
            "name" => case.name = j.string()?,
            "netlist" => case.netlist = base.join(j.string()?),
            "probe" => case.probe = Some(j.string()?),
            "golden_csv" => case.golden_csv = Some(base.join(j.string()?)),
            "max_abs_v" => case.max_abs_v = Some(sample_number("max_abs_v", j.number()?)?),
            "prefix_time" => {
                case.prefix_time = Some(prefix_seconds(sample_number("prefix_time", j.number()?)?)?)
            }
            "preset" => case.preset = Some(j.string()?),
            _ => {
                let checks = case.checks.get_or_insert_default();
                match key {
                    "analysis" => {
                        checks.analysis = match j.string()?.to_ascii_lowercase().as_str() {
                            "tran" | ".tran" => Analysis::Tran,
                            "dc" | ".dc" => Analysis::Dc,
                            "ac" | ".ac" => Analysis::Ac,
                            "noise" | ".noise" => Analysis::Noise,
                            _ => return Err("analysis requires tran, dc, ac or noise".into()),
                        }
                    }
                    "grid_mode" => checks.interpolate = Some(grid_mode(j)?),
                    "meas" | "meas_checks" | "meas_bounds" => {
                        checks.meas.extend(j.array(Bound::parse)?)
                    }
                    "max_abs_db" => checks.max_abs_db = Some(j.nonnegative()?),
                    "max_abs_deg" => checks.max_abs_deg = Some(j.nonnegative()?),
                    "max_noise_pct" => checks.max_noise_pct = Some(j.nonnegative()?),
                    _ => return Err(format!("unknown manifest case key {key:?}").into()),
                }
            }
        }
        Ok(())
    })?;
    Ok(case)
}

fn manifest(path: &Path) -> Result<Vec<Case>> {
    let base = path.parent().unwrap_or(Path::new("."));
    let text = std::io::read_to_string(input(path)?)?;
    let mut json = Json::new(&text, "check manifest");
    let mut cases = Vec::new();
    let mut prefix_time = None;
    let mut v2 = false;
    let mut interpolate = None;
    json.object(|key, j| {
        match key {
            "schema_version" => match j.number()? {
                "1" => (),
                "2" => v2 = true,
                _ => return Err("unsupported manifest schema_version (expected 1 or 2)".into()),
            },
            "grid_mode" => interpolate = Some(grid_mode(j)?),
            "prefix_time" => {
                prefix_time = Some(prefix_seconds(sample_number("prefix_time", j.number()?)?)?)
            }
            "cases" => cases = j.array(|j| manifest_case(j, base))?,
            _ => return Err(format!("unknown manifest key {key:?}").into()),
        }
        Ok(())
    })?;
    if !json.rest().is_empty() || cases.is_empty() {
        return Err("expected one manifest with a nonempty cases array".into());
    }
    for case in &mut cases {
        case.prefix_time = case.prefix_time.or(prefix_time);
        // JSON keys are unordered, so resolve the version after reading cases.
        if v2 {
            let checks = case.checks.get_or_insert_default();
            checks.interpolate = checks.interpolate.or(interpolate);
        } else if case.checks.is_some() || interpolate.is_some() {
            return Err("extended check fields require manifest schema_version 2".into());
        }
    }
    Ok(cases)
}

fn validate(cases: &mut [Case]) -> Result<()> {
    let mut names = BTreeSet::new();
    for case in cases {
        if case.name.trim().is_empty() || case.name.contains(char::is_control) {
            return Err("missing or invalid case name".into());
        }
        if !names.insert(&case.name) {
            return Err(format!("duplicate case name {:?}", case.name).into());
        }
        if case.netlist.as_os_str().is_empty() {
            return Err(format!("missing netlist for {:?}", case.name).into());
        }
        if case.checks.is_none() {
            input(&case.netlist)?;
        }
        if !matches!(case.preset.as_deref(), None | Some("cx" | "ax" | "mx")) {
            return Err("preset requires cx, ax or mx".into());
        }
        if let Some(checks) = &case.checks {
            if case.max_abs_v.is_some_and(|v| !(0.0..=0.002).contains(&v)) {
                return Err("v2 max_abs_v must be between 0 and 0.002 V".into());
            }
            if (checks.analysis != Analysis::Ac
                && (checks.max_abs_db.is_some() || checks.max_abs_deg.is_some()))
                || (checks.analysis != Analysis::Noise && checks.max_noise_pct.is_some())
                || (matches!(checks.analysis, Analysis::Ac | Analysis::Noise)
                    && case.max_abs_v.is_some())
                || (checks.analysis != Analysis::Tran && case.preset.is_some())
            {
                return Err(format!("incompatible tolerance or preset for {:?}", case.name).into());
            }
            if checks.analysis == Analysis::Noise {
                // The noise command accepts differential voltage probes.
                if let Some(selection) = &case.probe {
                    crate::rf::voltage_nodes(selection)?;
                }
                continue;
            }
        } else {
            // Only v1 preflights references. In v2 a missing file gets its own report.
            if let Some(limit) = case.max_abs_v {
                if limit < 0. || !limit.is_finite() || case.golden_csv.is_none() {
                    return Err(
                        "max_abs_v requires a golden CSV and a finite nonnegative tolerance".into(),
                    );
                }
            }
            if let Some(path) = &case.golden_csv {
                let mut header = String::new();
                BufReader::new(input(path)?).read_line(&mut header)?;
                let (_, probes) = columns(&header)?;
                if case.probe.is_none() {
                    case.probe = Some(probes.join(","));
                }
            }
        }
        if let Some(selection) = &case.probe {
            let mut unique = BTreeSet::new();
            for label in deck::probe::list(selection) {
                if !unique.insert(deck::Probe::parse(label)?.to_string()) {
                    return Err(format!("duplicate probe {label:?}").into());
                }
            }
        }
    }
    Ok(())
}

fn thread_counts(flags: &BTreeMap<String, String>) -> Result<Vec<usize>> {
    let mut counts = Vec::new();
    if let Some(list) = flags.get("--determinism-threads") {
        for token in list.split(',') {
            let n = token
                .trim()
                .parse::<usize>()
                .map_err(|_| "expected --determinism-threads 1,N")?;
            if !(1..=20).contains(&n) || counts.contains(&n) {
                return Err("--determinism-threads requires distinct counts in 1..20".into());
            }
            counts.push(n);
        }
        if counts.len() < 2 || counts[0] != 1 {
            return Err("expected --determinism-threads 1,N with N > 1".into());
        }
    }
    if flags.contains_key("--threads") {
        let workers = crate::analysis::threads(flags)?;
        if !counts.contains(&workers) {
            counts.push(workers);
        }
    } else if counts.is_empty() {
        counts.push(1);
    }
    Ok(counts)
}

// Sweep coordinates precede time_s. Only columns after it are probe values.
fn columns(header: &str) -> Result<(Vec<String>, Vec<String>)> {
    let mut fields: Vec<_> = header
        .trim()
        .split(',')
        .map(|s| s.trim().to_ascii_lowercase())
        .collect();
    let time = fields
        .iter()
        .position(|s| s == "time_s")
        .ok_or("CSV requires time_s")?;
    if time + 1 == fields.len()
        || fields.iter().any(String::is_empty)
        || fields.iter().collect::<BTreeSet<_>>().len() != fields.len()
    {
        return Err("CSV requires distinct, nonempty columns and at least one probe".into());
    }
    let probes = fields.split_off(time + 1);
    Ok((fields, probes))
}

fn compare(mut actual: impl BufRead, path: &Path) -> Result<f64> {
    let mut sample = String::new();
    actual.read_line(&mut sample)?;
    let mut golden = BufReader::new(input(path)?);
    let mut line = String::new();
    golden.read_line(&mut line)?;
    let (axes, probes) = columns(&sample)?;
    let (reference_axes, reference_probes) = columns(&line)?;
    if axes != reference_axes || probes.len() != reference_probes.len() {
        return Err("golden CSV columns do not match the waveform".into());
    }
    let positions: BTreeMap<_, _> = reference_probes.iter().zip(axes.len()..).collect();
    let indices = probes
        .iter()
        .map(|probe| {
            positions
                .get(probe)
                .copied()
                .ok_or_else(|| format!("missing golden CSV probe {probe}"))
        })
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let width = axes.len() + probes.len();
    let mut reference = Vec::with_capacity(width);
    let mut peak = 0_f64;
    let mut row = 1;
    loop {
        sample.clear();
        if actual.read_line(&mut sample)? == 0 {
            break;
        }
        row += 1;
        line.clear();
        if golden.read_line(&mut line)? == 0 {
            return Err("golden CSV has fewer rows than the waveform".into());
        }
        reference.clear();
        for field in line.trim_end().split(',') {
            reference.push(sample_number("golden CSV", field.trim())?);
        }
        let mut values = sample.trim_end().split(',');
        if reference.len() != width || values.clone().count() != width {
            return Err(format!("wrong CSV field count on line {row}").into());
        }
        for (i, field) in values.by_ref().take(axes.len()).enumerate() {
            let value = sample_number(&axes[i], field)?;
            let tolerance = if i + 1 == axes.len() {
                // Match sim's reference grid allowance for decimal step products.
                32. * f64::EPSILON * value.abs()
            } else {
                0. // Sweep coordinates must match exactly.
            };
            if (value - reference[i]).abs() > tolerance {
                return Err(format!(
                    "golden CSV {} mismatch on line {row}: expected {:e}, got {value:e}",
                    axes[i], reference[i]
                )
                .into());
            }
        }
        for (field, &i) in values.zip(&indices) {
            let error = (sample_number("waveform", field)? - reference[i]).abs();
            if !error.is_finite() {
                return Err("absolute error overflow".into());
            }
            peak = peak.max(error);
        }
    }
    line.clear();
    if golden.read_line(&mut line)? != 0 {
        return Err("golden CSV has more rows than the waveform".into());
    }
    Ok(peak)
}

// A sweep prefix (if present) identifies independent curves. Never form
// a segment between points from different parameter values or outer biases.
struct Header {
    axes: Vec<String>,
    signals: Vec<String>,
}

impl Header {
    fn read(csv: &mut impl BufRead, analysis: Analysis) -> Result<Self> {
        let mut line = String::new();
        csv.read_line(&mut line)?;
        let mut axes: Vec<_> = line
            .trim()
            .split(',')
            .map(|s| s.trim().to_ascii_lowercase())
            .collect();
        let axis = axes
            .iter()
            .rposition(|s| match analysis {
                Analysis::Tran => matches!(s.as_str(), "time_s" | "time"),
                Analysis::Dc => matches!(
                    s.as_str(),
                    "source_value" | "inner_value" | "sweep" | "sweep_v"
                ),
                Analysis::Ac | Analysis::Noise => {
                    matches!(s.as_str(), "frequency_hz" | "freq_hz" | "frequency")
                }
            })
            .ok_or("missing analysis axis in CSV")?;
        axes[axis] = match analysis {
            Analysis::Tran => "time_s",
            Analysis::Dc if axes[axis] == "inner_value" => "inner_value",
            Analysis::Dc => "source_value",
            _ => "frequency_hz",
        }
        .into();
        if axis + 1 == axes.len()
            || axes.iter().any(String::is_empty)
            || axes.iter().collect::<BTreeSet<_>>().len() != axes.len()
        {
            return Err("expected distinct CSV columns and at least one signal".into());
        }
        let signals = axes.split_off(axis + 1);
        Ok(Self { axes, signals })
    }

    fn selection(&self, analysis: Analysis) -> Result<Option<String>> {
        match analysis {
            Analysis::Tran | Analysis::Dc => Ok(Some(self.signals.join(","))),
            Analysis::Ac => self
                .signals
                .iter()
                .find_map(|s| s.strip_prefix("real(")?.strip_suffix(')'))
                .map(|p| Some(p.to_owned()))
                .ok_or_else(|| "specify probe for an AC magnitude/phase reference".into()),
            Analysis::Noise => Ok(None), // Use the .noise card's output.
        }
    }
}

#[derive(Clone, Copy)]
enum Metric {
    Voltage,
    Current,
    Magnitude,
    Db,
    Phase,
    Noise,
}

fn angle(delta: f64) -> f64 {
    let d = delta % 360.;
    if d > 180. {
        d - 360.
    } else if d < -180. {
        d + 360.
    } else {
        d
    }
}

impl Metric {
    fn error(self, actual: f64, reference: f64) -> Result<f64> {
        let error = match self {
            Self::Magnitude if actual == reference => 0.,
            Self::Magnitude => 20. * (actual.log10() - reference.log10()),
            Self::Phase => angle(actual - reference),
            Self::Noise if actual == reference => 0.,
            Self::Noise => 100. * ((actual - reference) / reference),
            _ => actual - reference,
        };
        if error.is_nan() {
            return Err("undefined waveform error".into());
        }
        Ok(error.abs())
    }

    fn limit(self, reference: f64, checks: &Checks, volts: Option<f64>) -> (f64, &'static str) {
        match self {
            Self::Voltage => (volts.unwrap_or(0.002), "V"),
            Self::Current => ((0.01 * reference.abs()).max(1e-9), "A"),
            Self::Magnitude | Self::Db => (checks.max_abs_db.unwrap_or(0.1), "dB"),
            Self::Phase => (checks.max_abs_deg.unwrap_or(1.), "deg"),
            Self::Noise => (checks.max_noise_pct.unwrap_or(1.), "%"),
        }
    }
}

struct Channel {
    actual: usize,
    metric: Metric,
}

// Align by signal name. A native AC table includes both the complex and
// polar representation. Check both pairs in dB and degrees.
fn channels(actual: &Header, reference: &Header, analysis: Analysis) -> Result<Vec<Channel>> {
    if actual.axes != reference.axes
        || (matches!(analysis, Analysis::Tran | Analysis::Dc)
            && actual.signals.len() != reference.signals.len())
    {
        return Err("golden CSV columns do not match the waveform".into());
    }
    reference
        .signals
        .iter()
        .map(|name| {
            let (label, metric) = match analysis {
                Analysis::Tran | Analysis::Dc => (
                    name.as_str(),
                    match deck::Probe::parse(name)? {
                        deck::Probe::Voltage(_) => Metric::Voltage,
                        deck::Probe::Current(_) => Metric::Current,
                    },
                ),
                Analysis::Noise if matches!(name.as_str(), "output_psd" | "input_psd") => {
                    (name.as_str(), Metric::Noise)
                }
                Analysis::Ac => match name.as_str() {
                    "magnitude" => ("magnitude", Metric::Magnitude),
                    "magnitude_db" | "gain_db" | "db" => ("magnitude", Metric::Db),
                    "phase_deg" => ("phase_deg", Metric::Phase),
                    s if s.starts_with("real(") => (s, Metric::Magnitude),
                    s if s.starts_with("imag(") => (s, Metric::Phase),
                    _ => return Err(format!("unsupported AC column {name}").into()),
                },
                _ => return Err(format!("unsupported noise column {name}").into()),
            };
            let actual = actual
                .signals
                .iter()
                .position(|s| s == label)
                .ok_or_else(|| format!("missing waveform column {label}"))?;
            Ok(Channel { actual, metric })
        })
        .collect()
}

struct CurveReader<R> {
    csv: R,
    line: String,
    header: Header,
    pending: Option<Vec<f64>>,
    complex: Option<(usize, usize)>,
    analysis: Analysis,
}

impl<R: BufRead> CurveReader<R> {
    fn new(mut csv: R, analysis: Analysis) -> Result<Self> {
        let header = Header::read(&mut csv, analysis)?;
        let complex = if analysis == Analysis::Ac {
            let find = |prefix: &str| header.signals.iter().position(|s| s.starts_with(prefix));
            match (find("real("), find("imag(")) {
                (Some(re), Some(im)) => Some((re + header.axes.len(), im + header.axes.len())),
                (None, None) => None,
                _ => return Err("AC reference requires both real and imaginary components".into()),
            }
        } else {
            None
        };
        Ok(Self {
            csv,
            line: String::new(),
            header,
            pending: None,
            complex,
            analysis,
        })
    }

    fn read(&mut self) -> Result<Option<Vec<f64>>> {
        self.line.clear();
        if self.csv.read_line(&mut self.line)? == 0 {
            return Ok(None);
        }
        let mut row = self
            .line
            .trim_end()
            .split(',')
            .map(|s| sample_number("CSV", s.trim()))
            .collect::<Result<Vec<_>>>()?;
        let n = self.header.axes.len();
        if row.len() != n + self.header.signals.len() {
            return Err("wrong CSV field count".into());
        }
        if let Some((re, im)) = self.complex {
            let (x, y) = (row[re], row[im]);
            row[re] = x.hypot(y);
            row[im] = y.atan2(x).to_degrees();
            if !row[re].is_finite() {
                return Err("AC magnitude overflow".into());
            }
        }
        if matches!(self.analysis, Analysis::Ac | Analysis::Noise) {
            for (label, value) in self.header.signals.iter().zip(&row[n..]) {
                if (self.analysis == Analysis::Noise || label == "magnitude") && *value < 0. {
                    return Err(format!("negative {label}").into());
                }
            }
        }
        Ok(Some(row))
    }

    fn curve(&mut self) -> Result<Vec<Vec<f64>>> {
        let axis = self.header.axes.len() - 1;
        let mut rows = Vec::new();
        if let Some(first) = self.pending.take() {
            rows.push(first);
        }
        while let Some(row) = self.read()? {
            if rows.last().is_some_and(|prev| prev[..axis] != row[..axis]) {
                self.pending = Some(row);
                break;
            }
            rows.push(row);
        }
        if self.analysis == Analysis::Dc && rows.len() > 1 && rows[0][axis] > rows[1][axis] {
            rows.reverse();
        }
        if rows.windows(2).any(|pair| pair[0][axis] >= pair[1][axis]) {
            return Err("CSV grid must be strictly monotonic".into());
        }
        Ok(rows)
    }
}

fn same_coordinate(a: f64, b: f64) -> bool {
    (a - b).abs() <= 32. * f64::EPSILON * a.abs().max(b.abs())
}

struct Segment<'a> {
    left: &'a [f64],
    right: &'a [f64],
    fraction: f64,
}

impl<'a> Segment<'a> {
    fn point(row: &'a [f64], axis: usize) -> Self {
        let values = &row[axis + 1..];
        Self {
            left: values,
            right: values,
            fraction: 0.,
        }
    }

    fn at(rows: &mut &'a [Vec<f64>], axis: usize, x: f64) -> Result<Self> {
        while rows.len() > 1 && rows[1][axis] <= x {
            *rows = &rows[1..];
        }
        let left = &rows[0];
        let right = rows.get(1).unwrap_or(left);
        let a = left[axis];
        let b = right[axis];
        let fraction = if same_coordinate(x, a) {
            0.
        } else if same_coordinate(x, b) {
            1.
        } else if x > a && x < b && (b - a).is_finite() {
            (x - a) / (b - a)
        } else {
            return Err(format!("grid has no overlap or requires extrapolation at {x:e}").into());
        };
        Ok(Self {
            left: &left[axis + 1..],
            right: &right[axis + 1..],
            fraction,
        })
    }

    fn value(&self, i: usize, metric: Metric, actual: bool) -> Result<f64> {
        let convert = |v: f64| {
            if actual && matches!(metric, Metric::Db) {
                20. * v.log10()
            } else {
                v
            }
        };
        let a = convert(self.left[i]);
        let b = convert(self.right[i]);
        let f = self.fraction;
        let value = if f == 0. || a == b {
            a
        } else if f == 1. {
            b
        } else if matches!(metric, Metric::Phase) {
            a + f * angle(b - a)
        } else {
            (1. - f) * a + f * b
        };
        if !value.is_finite() {
            return Err("non-finite interpolated value".into());
        }
        Ok(value)
    }
}

#[derive(Default)]
struct Comparison {
    peaks: BTreeMap<&'static str, f64>,
    failure: Option<String>,
}

fn compare_v2(
    csv: impl BufRead,
    path: &Path,
    checks: &Checks,
    volts: Option<f64>,
) -> Result<Comparison> {
    let mut actual = CurveReader::new(csv, checks.analysis)?;
    let mut golden = CurveReader::new(BufReader::new(input(path)?), checks.analysis)?;
    let channels = channels(&actual.header, &golden.header, checks.analysis)?;
    let axis = actual.header.axes.len() - 1;
    let mut result = Comparison::default();
    loop {
        let a = actual.curve()?;
        let g = golden.curve()?;
        if a.is_empty() && g.is_empty() && !result.peaks.is_empty() {
            return Ok(result);
        }
        if a.is_empty() || g.is_empty() || a[0][..axis] != g[0][..axis] {
            return Err("missing samples or mismatched sweep coordinates".into());
        }
        let mut compare_sample = |x: f64, sample: Segment, reference: Segment| -> Result<()> {
            for (i, channel) in channels.iter().enumerate() {
                let metric = channel.metric;
                let value = sample.value(channel.actual, metric, true)?;
                let expected = reference.value(i, metric, false)?;
                let error = metric.error(value, expected)?;
                let (limit, unit) = metric.limit(expected, checks, volts);
                let peak = result.peaks.entry(unit).or_default();
                *peak = peak.max(error);
                if error > limit && result.failure.is_none() {
                    let label = &golden.header.signals[i];
                    result.failure = Some(format!(
                        "{label} at {x:e}: error {error:e} {unit} exceeds {limit:e} {unit}"
                    ));
                }
            }
            Ok(())
        };
        if !checks.interpolate.unwrap_or(false) {
            if a.len() != g.len()
                || a.iter()
                    .zip(&g)
                    .any(|(a, g)| !same_coordinate(a[axis], g[axis]))
            {
                return Err("golden CSV grid mismatch".into());
            }
            // Adjacent knots can both be within the coordinate tolerance.
            // Strict mode must consume each corresponding row exactly once.
            for (row, reference) in a.iter().zip(&g) {
                compare_sample(
                    row[axis],
                    Segment::point(row, axis),
                    Segment::point(reference, axis),
                )?;
            }
            continue;
        }
        // Merge the knots in linear time. A reference-only extremum between
        // candidate samples must be checked too. Extra reference coverage
        // outside the candidate span is validated but never extrapolated.
        let start = a[0][axis];
        let end = a.last().unwrap()[axis];
        let mut knots = g
            .iter()
            .map(|row| row[axis])
            .filter(|&x| x > start && x < end)
            .peekable();
        let (mut actual_rows, mut golden_rows) = (&a[..], &g[..]);
        for row in &a {
            loop {
                let x = match knots.next_if(|&x| x <= row[axis]) {
                    Some(x) => x,
                    None => row[axis],
                };
                let sample = Segment::at(&mut actual_rows, axis, x)?;
                let reference = Segment::at(&mut golden_rows, axis, x)?;
                compare_sample(x, sample, reference)?;
                if x == row[axis] {
                    break;
                }
            }
        }
    }
}

// An explicit selection makes sim emit CSV and suppresses .control file writes.
// For a bare deck, use the same named signals as the simulator's RAW output.
fn default_probes(path: &Path, osdi: Option<&str>, analysis: Analysis) -> Result<String> {
    let mut flags = BTreeMap::new();
    if let Some(paths) = osdi {
        flags.insert("--osdi".into(), paths.into());
    }
    let mode = if analysis == Analysis::Tran {
        "tran"
    } else {
        analysis.command()
    };
    let (cards, parasitics) = deck::load_inputs(path, &flags, false, Some(mode))?;
    let plan = deck::DeckPlan::new(&cards, &flags, parasitics)?;
    let deck = plan.point(0, &plan.models)?;
    let probes = crate::wave::raw::defaults(&deck, &deck.circuit()?);
    if probes.is_empty() {
        return Err("no named signals to check".into());
    }
    if analysis != Analysis::Tran {
        return Ok(probes[0].to_string());
    }
    Ok(probes
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(","))
}

impl Case {
    fn selection(&self, analysis: Analysis, osdi: Option<&str>) -> Result<Option<String>> {
        if let Some(checks) = &self.checks {
            if let Some(path) = &self.golden_csv {
                let header = Header::read(&mut BufReader::new(input(path)?), analysis)?;
                if self.probe.is_none() {
                    return header.selection(analysis);
                }
            } else if checks.meas.is_empty() {
                return Err("v2 case requires golden_csv or .meas bounds".into());
            }
        }
        match &self.probe {
            Some(probe) => Ok(Some(probe.clone())),
            None if analysis == Analysis::Noise => Ok(None),
            None => Ok(Some(default_probes(&self.netlist, osdi, analysis)?)),
        }
    }
}

#[derive(Default)]
struct Measurements {
    points: usize,
    values: BTreeMap<String, Vec<f64>>,
}

impl Measurements {
    fn record(&mut self, name: &str, value: f64) {
        self.values.entry(name.to_owned()).or_default().push(value);
    }

    // Read sim --json-out so scalar results are independent of the selected
    // waveform probes, print grid and diagnostic text.
    fn transient(&mut self, json: &mut Json<'_>) -> Result<()> {
        fn metadata(j: &mut Json<'_>) -> Result<()> {
            match j.rest().as_bytes().first() {
                Some(b'{') => j.object(|_, j| metadata(j)),
                Some(b'[') => j.array(metadata).map(drop),
                Some(b'"') => j.string().map(drop),
                Some(b't' | b'f') => j.boolean().map(drop),
                _ => j.number().map(drop),
            }
        }
        let mut sweep = false;
        json.object(|key, j| match key {
            "runs" => {
                sweep = true;
                j.array(|j| self.transient(j)).map(drop)
            }
            "measurements" => j.object(|name, j| {
                self.record(name, j.finite()?);
                Ok(())
            }),
            _ => metadata(j),
        })?;
        self.points += usize::from(!sweep);
        Ok(())
    }

    // DC and AC publish measurements only via measure::report. Accept its
    // complete round-trip decimal records, never a substring of a warning.
    fn sweep(&mut self, diagnostics: &[u8], analysis: Analysis) -> Result<()> {
        let mut outer = 0;
        for line in std::str::from_utf8(diagnostics)?.lines() {
            if line.starts_with("sweep ") {
                self.points += 1;
            } else if let Some((name, text)) = line.split_once(" = ") {
                if !name.contains(char::is_whitespace) {
                    let value = sample_number(".meas", text)?;
                    if text == format!("{value:.17e}") {
                        self.record(name, value);
                    }
                }
            } else if analysis == Analysis::Dc
                && !line.contains(char::is_whitespace)
                && line
                    .split_once('=')
                    .is_some_and(|(_, value)| value.parse::<f64>().is_ok())
            {
                // Nested DC prints one outer bias before each set of readings.
                outer += 1;
            }
        }
        self.points = self.points.max(outer).max(1);
        Ok(())
    }

    fn check(&self, bounds: &[Bound]) -> Result<Option<String>> {
        let mut failure = None;
        for bound in bounds {
            let Bound { name, min, max } = bound;
            let values = self
                .values
                .get(name)
                .ok_or_else(|| format!("missing .meas result {name}"))?;
            if values.len() != self.points {
                return Err(format!("expected one .meas {name} result per sweep point").into());
            }
            for &value in values {
                if !value.is_finite() {
                    return Err(format!("non-finite .meas {name}").into());
                }
                if (value < *min || value > *max) && failure.is_none() {
                    failure = Some(format!(
                        ".meas {name} = {value:e} outside [{min:e}, {max:e}]"
                    ));
                }
            }
        }
        Ok(failure)
    }
}

// The solver store owns the analog state. Bind the corresponding print rows,
// next grid index and .meas accumulators to both the key and the accepted
// trajectory. Either half missing or damaged is a miss.
struct PrefixOutput {
    rows: Vec<u8>,
    measurements: Vec<u8>,
    next: u64,
    seconds: f64,
    trajectory: u64,
}

const MAX_OUTPUT: u64 = 256 * 1024 * 1024;

impl PrefixOutput {
    fn load(path: &Path, key: &PrefixCacheKey) -> Option<Self> {
        let meta = path.symlink_metadata().ok()?;
        if !meta.is_file() || meta.len() > MAX_OUTPUT {
            return None;
        }
        let mut bytes = Vec::new();
        File::open(path)
            .ok()?
            .take(MAX_OUTPUT + 1)
            .read_to_end(&mut bytes)
            .ok()?;
        let (body, sha) = bytes.split_last_chunk::<64>()?;
        if bytes.len() as u64 != meta.len() || compile::digest(body).ok()?.as_bytes() != sha {
            return None;
        }
        let (data, trailer) = body
            .strip_suffix(key.as_hex().as_bytes())?
            .split_last_chunk::<32>()?;
        let len = usize::try_from(u64::from_le_bytes(trailer[..8].try_into().ok()?)).ok()?;
        let next = u64::from_le_bytes(trailer[8..16].try_into().ok()?);
        let seconds = f64::from_le_bytes(trailer[16..24].try_into().ok()?);
        let trajectory = u64::from_le_bytes(trailer[24..].try_into().ok()?);
        if len > data.len() || !seconds.is_finite() || seconds < 0. {
            return None;
        }
        bytes.truncate(data.len());
        let measurements = bytes.split_off(len);
        Some(Self {
            rows: bytes,
            measurements,
            next,
            seconds,
            trajectory,
        })
    }

    // CSV | .meas | CSV length | next index | seconds | trajectory | key | SHA-256
    fn save(self, path: &Path, key: &PrefixCacheKey) -> Result<()> {
        let mut bytes = self.rows;
        let len = bytes.len() as u64;
        bytes.extend(self.measurements);
        bytes.extend(len.to_le_bytes());
        bytes.extend(self.next.to_le_bytes());
        bytes.extend(self.seconds.to_le_bytes());
        bytes.extend(self.trajectory.to_le_bytes());
        bytes.extend(key.as_hex().as_bytes());
        if bytes.len() as u64 + 64 > MAX_OUTPUT {
            return Err("prefix output exceeds 256 MiB".into());
        }
        bytes.extend(compile::digest(bytes.as_slice())?.as_bytes());
        let root = path.parent().ok_or("missing cache directory")?;
        let stage = Scratch::in_dir(root)?;
        let tmp = stage.0.join("output");
        let mut file = File::create(&tmp)?;
        file.write_all(&bytes)?;
        file.sync_all()?;
        drop(file);
        fs::rename(tmp, path)?;
        // Follow PrefixCacheStore's LRU evictions in our own namespace.
        for item in fs::read_dir(root)? {
            let item = item?;
            let name = item.file_name();
            if let Some(hex) = name.to_str().and_then(|n| n.strip_suffix(".zcheck")) {
                if hex.len() == 64
                    && hex
                        .bytes()
                        .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
                    && item.file_type()?.is_file()
                    && !item.path().with_extension("zprefix").try_exists()?
                {
                    let _ = fs::remove_file(item.path());
                }
            }
        }
        Ok(())
    }
}

struct Run<'a> {
    store: Option<&'a PrefixCacheStore>, // None for independent cold verification.
    time: Option<f64>,
    hit: bool,
    saved_s: f64,
    results: Measurements,
}

impl<'a> Run<'a> {
    fn new(store: Option<&'a PrefixCacheStore>, time: Option<f64>) -> Self {
        Self {
            store,
            time,
            hit: true,
            saved_s: 0.,
            results: Measurements::default(),
        }
    }

    fn simulate(&mut self, flags: &BTreeMap<String, String>, path: &Path) -> Result<()> {
        let workers = crate::analysis::threads(flags)?;
        let preset = flags.get("--preset").map_or("cx", String::as_str);
        let mx = preset == "mx";
        let probes = deck::probe::list(&flags["--probe"])
            .map(deck::Probe::parse)
            .collect::<Result<Vec<_>>>()?;
        let (cards, parasitics) =
            deck::load_inputs(Path::new(&flags["--netlist"]), flags, false, Some("tran"))?;
        sim::control::requests(&cards, flags)?;
        let mut plan = deck::DeckPlan::new(&cards, flags, parasitics.clone())?;
        if preset != "cx" {
            let mut options =
                crate::front::TransientOptions::new(true, mx.then_some(1e10), workers, parasitics);
            if mx {
                options.enable_mx_lumping(true, false);
            }
            options.protect_outputs(&probes, false);
            plan.template.enable_optimizations(options)?;
        }
        let axes = plan.template.axes();
        let mut labels = waveform_labels(&axes);
        labels.extend(probes.iter().map(ToString::to_string));
        let mut csv =
            BufWriter::with_capacity(crate::wave::WRITE_BUFFER_BYTES, File::create(path)?);
        writeln!(csv, "{}", labels.join(","))?;
        for point in 0..plan.template.point_count() {
            let mut deck = plan.point(point, &plan.models)?;
            if preset != "cx" {
                let stats = plan.template.take_optimizations(point)?;
                deck.options
                    .insert("v_bypass".into(), if mx { "1e-4" } else { "1e-6" }.into());
                if mx {
                    deck.options.insert("method".into(), "trap".into());
                    deck.options.insert("errpreset".into(), "liberal".into());
                    let rtol = deck.base.transient_config()?.rtol;
                    if !rtol.is_finite() || rtol <= 0. {
                        return Err("invalid Newton tolerance".into());
                    }
                    deck.options
                        .insert("reltol".into(), format!("{:e}", rtol.max(2.5e-4)));
                    if let Some(network) = stats.network {
                        deck.parasitics = Some(network.into());
                    }
                }
            }
            for warning in deck.osdi_warnings(true) {
                eprintln!("{warning}");
            }
            let coords: Vec<_> = axes
                .iter()
                .map(|k| deck.coordinates.get(k).copied().unwrap_or(f64::NAN))
                .collect();
            self.point(&deck, flags, &probes, &coords, &mut csv)?;
        }
        csv.flush()?;
        Ok(())
    }

    fn point(
        &mut self,
        deck: &deck::LoadedDeck,
        flags: &BTreeMap<String, String>,
        probes: &[deck::Probe],
        coords: &[f64],
        csv: &mut dyn Write,
    ) -> Result<()> {
        let (dt, stop) = deck.tran.ok_or("missing .tran")?;
        let time = self.time.unwrap_or(stop * 0.5);
        if !stop.is_finite() || !dt.is_finite() || !(time > 0. && time < stop) {
            return Err(
                format!("prefix time must be strictly between 0 and tstop ({stop:e} s)").into(),
            );
        }
        let mut drives = BTreeMap::new();
        let mut circuit = deck.finish_circuit(deck.builder_with_drives(&mut drives)?)?;
        let nodes = probes
            .iter()
            .map(|p| deck.resolve(p, &circuit))
            .collect::<Result<Vec<_>>>()?;
        let (config, mut four) = transient_config(deck, &mut circuit, flags, stop)?;
        let resistances = deck.resistances(&circuit)?;
        let mut sim = sim::start_transient(deck, circuit, config, &resistances)?;
        let mut measurements = measure::start(&deck.measures, "tran", &sim.circuit)?;
        for reading in &four {
            reading.check_restart(time)?;
        }
        let grid = PrintGrid {
            start: deck.tran_start,
            dt,
            stop,
        };
        let resample = can_resample_tone(deck, &sim);
        let mut next = grid.first_index();
        let mut capture = None;
        let extra;
        if let Some(store) = self.store {
            let start = Instant::now();
            extra = identity(deck, probes, coords, &nodes, resample)?;
            let inputs = inputs(deck, &extra)?;
            let key = PrefixCacheKey::compute(&sim, time, &inputs)?;
            let path = store.entry_path(&key).with_extension("zcheck");
            let output = PrefixOutput::load(&path, &key);
            let resumed = output.is_some() && store.resume(&mut sim, time, &inputs)?;
            if let Some(output) = output.filter(|_| resumed) {
                if Some(output.trajectory) != sim.trajectory_digest() {
                    return Err("prefix output and checkpoint trajectories disagree".into());
                }
                resistances.check(sim.time, &sim.x)?;
                measure::checkpoint::restore(&mut measurements, &output.measurements)?;
                csv.write_all(&output.rows)?;
                next = output.next;
                self.saved_s += output.seconds - start.elapsed().as_secs_f64();
            } else {
                self.hit = false;
                capture = Some((store, inputs, key, path));
            }
        }
        if sim.time == 0. {
            for m in &mut measurements {
                m.sample(0., |n| sim.voltage(n));
            }
        }
        let jumps = sim::prepare_transient(&mut sim, deck, &resistances)?;
        let initial = (!four.is_empty()).then(|| sim.snapshot()).transpose()?;
        let mut line = String::new();
        append_csv_fields(&mut line, coords);
        let mut sampler = Sampler {
            resistances: &resistances,
            probes: nodes
                .iter()
                .map(|&node| (node, drives.get(&node)))
                .collect(),
            resample,
            drive_inputs: Vec::new(),
            prefix_len: line.len(),
            line,
        };
        let mut solve = |sim: &mut Simulator,
                         end,
                         next: &mut u64,
                         readings: &mut [measure::Reading],
                         mut capture: Option<&mut Vec<u8>>| {
            sim::advance(
                sim,
                end,
                &jumps,
                &resistances,
                readings,
                |sim, step, _, landing| {
                    for reading in &mut four {
                        reading.observe(step);
                    }
                    while *next != u64::MAX {
                        let (at, label) = grid.sample(*next, &sim.config, &jumps);
                        if at > step.end {
                            break;
                        }
                        let row = sampler.row(
                            sim,
                            step,
                            landing == sim::Landing::ModulationJump,
                            at,
                            label,
                        )?;
                        if let Some(rows) = &mut capture {
                            if (rows.len() + row.len()) as u64 > MAX_OUTPUT {
                                return Err("prefix output exceeds 256 MiB".into());
                            }
                            rows.extend_from_slice(row);
                        }
                        csv.write_all(row)?;
                        *next = if label == stop { u64::MAX } else { *next + 1 };
                    }
                    Ok(())
                },
            )
        };
        // An explicit stop affects the adaptive mesh. Both cold and cached
        // runs must use that same stop, including for off-grid cuts.
        sim.with_mx_defect_governor(|sim| -> Result<()> {
            if let Some((store, inputs, key, path)) = capture {
                let start = Instant::now();
                let mut rows = Vec::new();
                solve(sim, time, &mut next, &mut measurements, Some(&mut rows))?;
                let output = PrefixOutput {
                    seconds: start.elapsed().as_secs_f64(),
                    rows,
                    measurements: measure::checkpoint::encode(&measurements)?,
                    next,
                    trajectory: sim.trajectory_digest().ok_or("missing trajectory digest")?,
                };
                if store.save(sim, &inputs)? != key {
                    return Err("prefix identity changed during simulation".into());
                }
                output.save(&path, &key)?;
            } else if sim.time < time {
                solve(sim, time, &mut next, &mut measurements, None)?;
            }
            solve(sim, stop, &mut next, &mut measurements, None)
        })?;
        if next != u64::MAX {
            return Err("waveform did not reach tstop".into());
        }
        self.results.points += 1;
        for reading in measurements {
            let (name, value) = reading.finish()?;
            self.results.record(name, value);
        }
        if let Some(initial) = initial {
            for reading in four {
                sim.with_mx_defect_governor(|sim| reading.finish(sim, &initial))?;
            }
        }
        Ok(())
    }
}

fn transient_config(
    deck: &LoadedDeck,
    circuit: &mut zams_solve::Circuit,
    flags: &BTreeMap<String, String>,
    stop: f64,
) -> Result<(zams_solve::Config, Vec<crate::four::Reading>)> {
    let mut config = deck.noise_config(circuit, flags, stop)?;
    let preset = flags.get("--preset").map_or("cx", String::as_str);
    if preset != "cx" {
        configure_reduced(preset, &mut config, circuit);
    } else {
        config.tral = Some(zams_solve::TralConfig::default());
    }
    if deck.measures.iter().any(|m| m.analysis == "tran") {
        sim::limit_measurement_step(&mut config, circuit);
    }
    let four = deck
        .four
        .iter()
        .map(|r| {
            crate::four::Reading::start(
                r,
                crate::four::DEFAULT_HARMONICS,
                false,
                deck,
                stop,
                circuit,
                &mut config,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    config.osdi_workers = crate::analysis::threads(flags)?;
    config.observe_trajectory_hash = true;
    Ok((config, four))
}

// Match sim's AX/MX defaults before applying measurement and Fourier limits.
fn configure_reduced(
    preset: &str,
    config: &mut zams_solve::Config,
    circuit: &mut zams_solve::Circuit,
) {
    use zams_solve::ReducedPreset;
    config.step_ladder = true;
    config.reduced_step_control = true;
    config.reduced_newton = true;
    config.tral = None;
    if preset == "ax" {
        config.chord_depth = 3;
        circuit.set_reduced_preset(Some(ReducedPreset::Ax));
    } else {
        config.chord_depth = 2;
        circuit.tighten_initial_dc();
        if config.adaptive && config.noise_fmax.is_none() && config.white_noise_seed.is_none() {
            let reference_max_step = 4. * config.max_step;
            config.max_step *= std::env::var("ZAMS_MX_MAX_STEP")
                .ok()
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|v| v.is_finite() && *v > 0.)
                .unwrap_or(6.);
            circuit.set_reduced_preset(Some(ReducedPreset::Mx { reference_max_step }));
        }
    }
}

// Bind everything needed to interpret the saved output in addition to the
// solver's canonical circuit, source prefix, native receipts and configuration.
fn identity(
    deck: &LoadedDeck,
    labels: &[deck::Probe],
    coords: &[f64],
    nodes: &[Node],
    resample: bool,
) -> Result<Vec<u8>> {
    let mut extra = format!(
        "zams/check/csv/v1 {:?} {:?} {labels:?} {coords:?} {nodes:?} {resample} {:?}",
        deck.tran, deck.tran_start, deck.measures
    )
    .into_bytes();
    for library in &deck.osdi_libraries {
        extra.extend(library.sha256().ok_or("missing OSDI SHA-256")?.as_bytes());
    }
    Ok(extra)
}

fn inputs<'a>(deck: &LoadedDeck, extra: &'a [u8]) -> Result<PrefixInputs<'a>> {
    let temperature = |key: &str| {
        deck.options
            .get(key)
            .map_or(Ok(27.), |s| crate::expr::scalar(s))
    };
    Ok(PrefixInputs {
        dc: !deck.uic,
        temperature: temperature("temp")?,
        tnom: temperature("tnom")?,
        extra,
        ..Default::default()
    })
}

// Match the private print-grid and CSV conventions in sim.rs.
fn waveform_labels(axes: &[String]) -> Vec<String> {
    let mut labels = axes.to_vec();
    if axes.iter().any(|axis| axis.eq_ignore_ascii_case("time_s")) {
        let mut reserved: std::collections::BTreeSet<_> =
            axes.iter().map(|axis| axis.to_ascii_lowercase()).collect();
        for label in &mut labels {
            if label.eq_ignore_ascii_case("time_s") {
                *label = "sweep_time_s".into();
                let mut suffix = 2;
                while !reserved.insert(label.clone()) {
                    *label = format!("sweep_time_s_{suffix}");
                    suffix += 1;
                }
            }
        }
    }
    labels.push("time_s".into());
    labels
}

fn append_csv_fields(line: &mut String, values: &[f64]) {
    for value in values {
        // The first field is always printed, even for a missing coordinate.
        if !line.is_empty() {
            line.push(',');
            if value.is_nan() {
                continue;
            }
        }
        write!(line, "{value:.17e}").unwrap();
    }
}

struct Sampler<'a> {
    resistances: &'a crate::devices::resistance::Resistances,
    probes: Vec<(Node, Option<&'a crate::devices::VoltageDrive>)>,
    resample: bool,
    drive_inputs: Vec<f64>,
    prefix_len: usize,
    line: String,
}

impl Sampler<'_> {
    fn row(
        &mut self,
        sim: &Simulator,
        step: &zams_solve::DenseStep,
        jump: bool,
        at: f64,
        label: f64,
    ) -> Result<&[u8]> {
        if at <= step.start {
            return Err("unrepresentable sample interval".into());
        }
        // At a jump the printed sample is the settled right limit. Static
        // tone circuits need a projection between accepted steps, as in sim.
        let projected;
        let state = if at == step.end && (self.resample || jump) {
            Some(&sim.x[..])
        } else if self.resample {
            projected = sim.circuit.jump_with_charge(
                at,
                &step.first,
                sim.accepted_charge(),
                &sim.config.backend,
            )?;
            self.resistances.check(at, &projected)?;
            Some(&projected[..])
        } else {
            None
        };
        self.line.truncate(self.prefix_len);
        append_csv_fields(&mut self.line, &[label]);
        let u = (at - step.start) / (step.end - step.start);
        for &(node, drive) in &self.probes {
            let value = if let Some(x) = state {
                zams_solve::voltage(x, node)
            } else if let Some(drive) = drive {
                drive.sample(step, u, at, &mut self.drive_inputs)
            } else {
                step.node_at(node, u)
            };
            if !value.is_finite() {
                return Err(format!("non-finite waveform at {label:e} s").into());
            }
            write!(self.line, ",{value:.17e}")?;
        }
        self.line.push('\n');
        Ok(self.line.as_bytes())
    }
}

struct PrintGrid {
    start: f64,
    dt: f64,
    stop: f64,
}

impl PrintGrid {
    fn first_index(&self) -> u64 {
        u64::from(self.start == 0.)
    }

    fn end(&self, config: &zams_solve::Config) -> f64 {
        config.noise_sample_time(self.stop).min(self.stop)
    }

    fn time(&self, index: u64, config: &zams_solve::Config, jumps: &[f64]) -> f64 {
        let time = config.noise_sample_time(self.start + self.dt * index as f64);
        // A decimal TD and index * dt can round to adjacent floats.
        let i = jumps.partition_point(|&td| td < time);
        if let Some(&td) = jumps.get(i).filter(|&&td| td <= time.next_up()) {
            td
        } else if i > 0 && jumps[i - 1] == time.next_down() {
            jumps[i - 1]
        } else {
            time
        }
    }

    fn sample(&self, index: u64, config: &zams_solve::Config, jumps: &[f64]) -> (f64, f64) {
        let time = self.time(index, config, jumps);
        if self.stop - time <= 8. * f64::EPSILON * self.stop {
            (self.end(config), self.stop)
        } else {
            (time, time)
        }
    }
}

// Only resample networks known to have no charge, flux, delay or switch
// history. Zero charge at one endpoint alone does not establish this.
fn can_resample_tone(deck: &LoadedDeck, sim: &Simulator) -> bool {
    use crate::devices::{Control, Extra};
    sim.config.white_noise_seed.is_none()
        && sim.circuit.max_source_frequency() > 0.
        && deck.parasitics.is_none()
        && deck.typed.is_empty()
        && deck.rf.lines.is_empty()
        && deck.nports.is_empty()
        && deck
            .elements()
            .iter()
            .all(|e| matches!(e.kind, 'r' | 'v' | 'i'))
        && deck.extra.iter().all(|(device, _)| {
            matches!(
                device,
                Extra::Behavior { td: None, .. }
                    | Extra::Linear {
                        control: Control::Current(_) | Control::Voltage { td: None, .. },
                        ..
                    }
                    | Extra::Resistor(..)
                    | Extra::Nodeset(..)
                    | Extra::FileSource { .. }
            )
        })
}

fn simulate(
    analysis: Analysis,
    flags: &BTreeMap<String, String>,
    path: &Path,
    measure: bool,
) -> Result<Measurements> {
    let command = analysis.command();
    let mut sim = Command::new(std::env::current_exe()?);
    sim.arg(command);
    for (key, value) in flags {
        sim.args([key, value]);
    }
    if analysis == Analysis::Dc && deck::probe::list(&flags["--probe"]).count() > 1 {
        // DC enables probe lists when recording a RAW file. Keep it private
        // alongside the CSV, which remains the sole input to the digest.
        sim.arg("--raw-out").arg(path.with_extension("raw"));
    }
    sim.stdout(File::create(path)?);
    let mut results = Measurements::default();
    let summary = path.with_extension("json");
    let status = if !measure {
        sim.status()?
    } else if analysis == Analysis::Tran {
        let status = sim.arg("--json-out").arg(&summary).status()?;
        if status.success() {
            let text = fs::read_to_string(summary)?;
            results.transient(&mut Json::new(&text, "sim summary"))?;
        }
        status
    } else {
        let output = sim.output()?;
        std::io::stderr().write_all(&output.stderr)?;
        if output.status.success() {
            results.sweep(&output.stderr, analysis)?;
        }
        output.status
    };
    if !status.success() {
        let workers = &flags["--threads"];
        return Err(format!("{command} with {workers} thread(s) failed ({status})").into());
    }
    Ok(results)
}

#[derive(Default)]
struct Report {
    csv_sha256: Option<String>,
    determinism_0_ulp: Option<bool>,
    max_abs_error: Option<f64>,
    max_error_by_unit: BTreeMap<&'static str, f64>,
    cache_hit: Option<bool>,
    speedup_vs_cold: Option<f64>,
    verify_cold_0_ulp: Option<bool>,
    failure: Option<String>,
}

impl Report {
    fn evaluate(
        &mut self,
        case: &Case,
        threads: &[usize],
        osdi: Option<&str>,
        store: Option<&PrefixCacheStore>,
        verify_cold: bool,
    ) -> Result<()> {
        let analysis = case.checks.as_ref().map_or(Analysis::Tran, |c| c.analysis);
        let bounds = case.checks.as_ref().map_or(&[][..], |c| c.meas.as_slice());
        if case.checks.is_some() {
            input(&case.netlist)?;
        }
        let probe = case.selection(analysis, osdi)?;
        if analysis != Analysis::Tran && store.is_some() {
            return Err("--incremental requires a transient analysis".into());
        }
        let scratch = Scratch::new()?;
        let path = scratch.0.join("wave.csv");
        let mut identical = true;
        let mut comparison = Ok(None);
        let mut run = Run::new(store, case.prefix_time);
        let mut incremental_s = 0.;
        let mut cold_s = 0.;
        let mut cold_identical = true;
        for &workers in threads {
            let mut flags = BTreeMap::from([
                (
                    "--netlist".into(),
                    case.netlist
                        .to_str()
                        .ok_or("invalid netlist path")?
                        .to_owned(),
                ),
                ("--threads".into(), workers.to_string()),
            ]);
            if let Some(probe) = &probe {
                flags.insert("--probe".into(), probe.clone());
            }
            if let Some(preset) = &case.preset {
                flags.insert("--preset".into(), preset.clone());
            }
            if let Some(paths) = osdi {
                flags.insert("--osdi".into(), paths.to_owned());
            }
            if store.is_some() {
                run.results = Measurements::default();
                let start = Instant::now();
                run.simulate(&flags, &path)?;
                incremental_s += start.elapsed().as_secs_f64();
                self.cache_hit = Some(run.hit);
            } else {
                run.results = simulate(analysis, &flags, &path, !bounds.is_empty())?;
            }
            self.failure = self.failure.take().or(run.results.check(bounds)?);
            let mut csv = BufReader::new(File::open(&path)?);
            csv.skip_until(b'\n')?;
            if csv.fill_buf()?.is_empty() {
                return Err("simulation produced no waveform samples".into());
            }
            csv.rewind()?;
            let hash = compile::digest(&mut csv)?;
            if verify_cold {
                let mut cold = Run::new(None, case.prefix_time);
                let cold_path = scratch.0.join("cold.csv");
                let start = Instant::now();
                cold.simulate(&flags, &cold_path)?;
                self.failure = self.failure.take().or(cold.results.check(bounds)?);
                cold_s += start.elapsed().as_secs_f64();
                cold_identical &= compile::digest(BufReader::new(File::open(cold_path)?))? == hash;
            }
            if let Some(first) = &self.csv_sha256 {
                identical &= *first == hash;
            } else {
                self.csv_sha256 = Some(hash);
                // A malformed reference must not suppress the independent
                // determinism result for an otherwise valid simulation.
                if let Some(golden) = &case.golden_csv {
                    csv.rewind()?;
                    comparison = if let Some(checks) = &case.checks {
                        compare_v2(csv, golden, checks, case.max_abs_v).map(|result| {
                            self.failure = self.failure.take().or(result.failure);
                            self.max_error_by_unit = result.peaks;
                            // A single maximum across volts and amps (or dB
                            // and degrees) has no physical meaning.
                            self.max_error_by_unit
                                .values()
                                .next()
                                .copied()
                                .filter(|v| self.max_error_by_unit.len() == 1 && v.is_finite())
                        })
                    } else {
                        compare(csv, golden).map(Some)
                    };
                }
            }
        }
        if verify_cold {
            self.verify_cold_0_ulp = Some(cold_identical);
        }
        if self.cache_hit == Some(true) && incremental_s > 0. {
            let baseline = if verify_cold {
                cold_s
            } else {
                incremental_s + run.saved_s
            };
            let speedup = baseline / incremental_s;
            if speedup.is_finite() && speedup > 0. {
                self.speedup_vs_cold = Some(speedup);
            }
        }
        if threads.len() > 1 {
            self.determinism_0_ulp = Some(identical);
        }
        self.max_abs_error = comparison?;
        Ok(())
    }

    fn json(&self, name: &str, status: &str, wall_s: f64) -> String {
        let mut units = String::new();
        if !self.max_error_by_unit.is_empty() {
            let fields = self
                .max_error_by_unit
                .iter()
                .map(|(unit, v)| {
                    let value = if v.is_finite() {
                        format!("{v:e}")
                    } else {
                        "null".into()
                    };
                    format!(r#""{unit}":{value}"#)
                })
                .collect::<Vec<_>>()
                .join(",");
            units = format!(r#","max_error_by_unit":{{{fields}}}"#);
        }
        let incremental = self.cache_hit.map_or_else(String::new, |hit| {
            format!(
                r#","cache_hit":{hit},"speedup_vs_cold":{},"verify_cold_0_ulp":{}"#,
                self.speedup_vs_cold
                    .map_or("null".into(), |v| v.to_string()),
                self.verify_cold_0_ulp
                    .map_or("null".into(), |v| v.to_string()),
            )
        });
        format!(
            r#"{{"name":{},"status":"{status}","max_abs_error":{},"determinism_0_ulp":{},"csv_sha256":{},"wall_s":{wall_s}{units}{incremental}}}"#,
            quoted(name),
            self.max_abs_error
                .map_or("null".into(), |v| format!("{v:e}")),
            self.determinism_0_ulp
                .map_or("null".into(), |v| v.to_string()),
            self.csv_sha256.as_deref().map_or("null".into(), quoted),
        )
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    // Supply implicit values for check-local switches to the common parser.
    let args = args.into_iter().flat_map(|arg| {
        let switch = matches!(arg.as_str(), "--incremental" | "--verify-cold");
        std::iter::once(arg).chain(switch.then(|| "on".to_owned()))
    });
    let Some(flags) = parse_flags(
        args,
        &[
            "--manifest",
            "--netlist",
            "--probe",
            "--golden-csv",
            "--max-abs-v",
            "--preset",
            "--threads",
            "--determinism-threads",
            "--osdi",
            "--json",
            "--incremental",
            "--cache-dir",
            "--prefix-time",
            "--verify-cold",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let incremental = flags.contains_key("--incremental");
    let verify_cold = flags.contains_key("--verify-cold");
    if !incremental
        && (verify_cold || flags.contains_key("--prefix-time") || flags.contains_key("--cache-dir"))
    {
        return Err("--cache-dir, --prefix-time and --verify-cold require --incremental".into());
    }
    let prefix_time = flags
        .get("--prefix-time")
        .map(|s| prefix_seconds(crate::number("--prefix-time", s)?))
        .transpose()?;
    let mut cases = match (flags.get("--manifest"), flags.get("--netlist")) {
        (Some(path), None) => {
            for key in ["--probe", "--golden-csv", "--max-abs-v", "--preset"] {
                if flags.contains_key(key) {
                    return Err(format!("{key} must be set per case with --manifest").into());
                }
            }
            manifest(Path::new(path))?
        }
        (None, Some(path)) => vec![Case {
            name: Path::new(path)
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or(path)
                .into(),
            netlist: path.into(),
            probe: flags.get("--probe").cloned(),
            golden_csv: flags.get("--golden-csv").map(PathBuf::from),
            max_abs_v: flags
                .get("--max-abs-v")
                .map(|s| sample_number("--max-abs-v", s))
                .transpose()?,
            preset: flags.get("--preset").cloned(),
            prefix_time: None,
            checks: None,
        }],
        _ => return Err("specify exactly one of --manifest and --netlist".into()),
    };
    let threads = thread_counts(&flags)?;
    let osdi = flags.get("--osdi").map(String::as_str);
    if let Some(paths) = osdi {
        for path in paths.split(',') {
            input(Path::new(path))?;
        }
    }
    for case in &mut cases {
        case.prefix_time = prefix_time.or(case.prefix_time);
    }
    validate(&mut cases)?;
    let store = if incremental {
        let dir = flags
            .get("--cache-dir")
            .ok_or("--incremental requires --cache-dir DIR")?;
        Some(PrefixCacheStore::new(dir, 128)?)
    } else {
        None
    };

    let mut out = crate::result_output()?;
    let json = flags.contains_key("--json");
    let mut reports = Vec::new();
    let mut failed = 0;
    let total = cases.len();
    for case in cases {
        let start = Instant::now();
        let mut report = Report::default();
        let result = report.evaluate(&case, &threads, osdi, store.as_ref(), verify_cold);
        let wall_s = start.elapsed().as_secs_f64();
        let name = &case.name;
        let limit = case.max_abs_v.unwrap_or(1e-3);
        let status = if let Err(e) = result {
            eprintln!("{name}: {e}");
            "INCONCLUSIVE"
        } else if report.verify_cold_0_ulp == Some(false) {
            eprintln!("{name}: 0 ULP check failed against cold CSV SHA-256");
            "FAIL"
        } else if report.determinism_0_ulp == Some(false) {
            eprintln!("{name}: 0 ULP check failed across threads {threads:?}");
            "FAIL"
        } else if let Some(failure) = &report.failure {
            eprintln!("{name}: {failure}");
            "FAIL"
        } else if let Some(error) = report
            .max_abs_error
            .filter(|&v| case.checks.is_none() && v > limit)
        {
            eprintln!("{name}: max_abs_error {error:e} exceeds max_abs_v {limit:e}");
            "FAIL"
        } else {
            "PASS"
        };
        failed += usize::from(status != "PASS");
        if json {
            reports.push(report.json(name, status, wall_s));
        } else {
            write!(out, "{status} {name}")?;
            if !report.max_error_by_unit.is_empty() {
                for (unit, error) in &report.max_error_by_unit {
                    write!(out, " max_abs_error={error:e}{unit}")?;
                }
            } else if let Some(error) = report.max_abs_error {
                write!(out, " max_abs_error={error:e}")?;
            }
            if let Some(same) = report.determinism_0_ulp {
                write!(out, " 0 ULP={same}")?;
            }
            if let Some(hit) = report.cache_hit {
                write!(out, " cache_hit={hit}")?;
            }
            if let Some(speedup) = report.speedup_vs_cold {
                write!(out, " speedup_vs_cold={speedup:.3}")?;
            }
            if let Some(same) = report.verify_cold_0_ulp {
                write!(out, " cold 0 ULP={same}")?;
            }
            if let Some(hash) = report.csv_sha256 {
                write!(out, " csv_sha256={hash}")?;
            }
            writeln!(out, " wall_s={wall_s:.6}")?;
        }
    }
    let passed = failed == 0;
    if json {
        writeln!(
            out,
            r#"{{{JSON_V1_PREFIX}"passed":{passed},"total":{total},"failed":{failed},"cases":[{}]}}"#,
            reports.join(",")
        )?;
    } else {
        writeln!(out, "{} of {total} passed", total - failed)?;
    }
    if !passed {
        return Err(format!("{failed} of {total} qualification cases did not pass").into());
    }
    Ok(())
}
