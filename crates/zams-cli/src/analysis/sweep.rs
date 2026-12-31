use super::{run_point, DeckPlan, Flags, PhaseCounters, Result, Table};
use crate::deck::ModelCache;
use crate::wave::raw;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    io::{self, Write as _},
    sync::atomic::{AtomicUsize, Ordering},
};

struct Point {
    table: Table,
    error: Option<PointError>,
}

struct PointError {
    code: crate::Exit,
    diagnostic: PointDiagnostic,
    keep_previous: bool,
}

// Keep the device, source location and hint when a worker returns a
// structured error. Arbitrary deck errors need not implement Send.
enum PointDiagnostic {
    Coded(Box<crate::outcome::CodedError>),
    Message(String),
}

impl PointError {
    fn into_error(self) -> Box<dyn std::error::Error> {
        match self.diagnostic {
            PointDiagnostic::Coded(error) => error,
            PointDiagnostic::Message(message) => self.code.error(message),
        }
    }
}

// Each rebuilt bias has a fresh circuit and bindings. Keep the actual samples
// in sweep order until the curve can be written with one scale and header.
pub(super) struct DcRaw {
    title: String,
    axis: raw::Sweep,
    encoding: raw::Encoding,
    signals: Vec<String>,
    samples: Vec<raw::Sample>,
    last: bool,
}

impl DcRaw {
    fn sample(
        mut deck: super::LoadedDeck,
        flags: &Flags,
        table: &mut Table,
        workers: usize,
        axis: &str,
        run: usize,
        last: bool,
    ) -> Result<()> {
        super::check_control_destinations(&deck, flags)?;
        let mut c = table.dc_circuit(&deck, workers)?;
        let analysis = raw::Analysis::Dc(axis, None);
        let (mut probes, requests) = table.waveform_requests(&deck, &c, flags, analysis)?;
        // Device saves project the solved state into RAW. The stdout table
        // continues to expose the named pins and branches feeding that plot.
        let projection = if probes.is_empty() {
            probes = raw::defaults(&deck, &c);
            let request = requests.first().ok_or("missing DC RAW request")?;
            let defaults = if request.all() { &probes[..] } else { &[] };
            let labels = request
                .vectors
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>();
            Some(super::op::Signals::bind(&deck, &c, defaults, &labels)?)
        } else {
            None
        };
        let (probes, nodes) = Table::bind_probes(&deck, &c, analysis, probes)?;
        table.columns(probes.iter().map(ToString::to_string))?;
        let x = super::table_dc_bias(&deck, &mut c, table)?;
        super::measure_dc_bias(&deck, &deck.measures, &c, &x, table)?;
        let row = nodes.iter().map(|n| n.voltage(&x)).collect::<Vec<_>>();
        if row.iter().any(|v| !v.is_finite()) {
            return Err("non-finite analysis result".into());
        }
        // CSV already has the sweep coordinate in its prefix. In RAW it
        // belongs in variable zero, leaving only outer axes in the title.
        let at = deck
            .coordinates
            .remove(axis)
            .ok_or("missing DC coordinate")?;
        let sweep = raw::dc_axis(&deck, axis)?;
        let (signals, values) = if let Some(signals) = projection {
            let mut values = vec![0.; signals.names.len()];
            signals.sample(&c, &x, &mut values)?;
            table.numeric_row(row.into_iter().map(Some));
            (signals.names, values)
        } else {
            table.numeric_row(row.iter().copied().map(Some));
            (table.columns.clone(), row)
        };
        table.dc_raw = Some(Box::new(Self {
            title: raw::plot_title(run, &deck),
            axis: sweep,
            encoding: if flags.contains_key("--raw-ascii") {
                raw::Encoding::Ascii
            } else {
                raw::Encoding::Binary
            },
            signals,
            samples: std::iter::once(at)
                .chain(values)
                .map(raw::Sample::Real)
                .collect(),
            last,
        }));
        Ok(())
    }

    fn write(self, outputs: &mut [raw::Destination]) -> Result<()> {
        // An explicit --raw-out supersedes all deck destinations.
        let [dest] = outputs else {
            return Err("expected one DC RAW destination".into());
        };
        let signals = self.signals.iter().map(String::as_str).collect::<Vec<_>>();
        let rows = self
            .samples
            .chunks_exact(1 + signals.len())
            .collect::<Vec<_>>();
        raw::RawPlot {
            title: &self.title,
            analysis: raw::RawAnalysis::Dc(self.axis, None),
            encoding: self.encoding,
            signals: &signals,
            rows: &rows,
        }
        .write(&mut dest.file, None)
        .map_err(crate::outcome::output)
    }
}

// RAW headers are local to a plot. For stdout retain the numeric fields
// until we know the union of the default signals across the whole sweep.
struct WaveformRows {
    prefix: String,
    positions: Vec<usize>,
    values: Vec<Option<f64>>,
}

// AC abbreviates these labels for a single signal. When layouts differ,
// use the same probe suffix as the multi-signal table in lti::run.
fn qualify_ac(columns: &mut [String]) {
    if let [frequency, real, _, magnitude, phase] = columns {
        if frequency == "frequency_hz" && magnitude == "magnitude" {
            if let Some(suffix) = real.strip_prefix("real") {
                magnitude.push_str(suffix);
                phase.push_str(suffix);
            }
        }
    }
}

pub(crate) fn qualify_axes(columns: &[String], axes: &mut [String]) {
    if axes.is_empty() {
        return;
    }
    // Prefixes already use the original coordinate keys. Reserve every
    // unchanged header before allocating display names for conflicts.
    let mut used: BTreeSet<_> = columns.iter().map(|s| s.to_ascii_lowercase()).collect();
    let mut conflicts = Vec::new();
    for axis in axes {
        if !used.insert(axis.to_ascii_lowercase()) {
            conflicts.push(axis);
        }
    }
    for axis in conflicts {
        let base = format!("step_{axis}");
        let mut label = base.clone();
        let mut suffix = 2;
        while !used.insert(label.to_ascii_lowercase()) {
            label = format!("{base}_{suffix}");
            suffix += 1;
        }
        *axis = label;
    }
}

// Commit in sweep order. A DC curve can stop mid-point, whereas a stepped
// analysis commits only whole points preceding a failed analysis.
#[derive(Default)]
struct Output {
    frequency_output: bool,
    stable_orbit: bool,
    incomplete: bool,
    layout: crate::outcome::TableLayout,
    groups: Vec<String>,
    summaries: BTreeMap<&'static str, Vec<String>>,
    info: Option<super::info::Report>,
    dc_samples: Vec<(f64, Vec<[f64; 2]>)>,
    dc_raw: Option<Box<DcRaw>>,
    measurements: Vec<crate::measure::Measurements>,
    counters: Option<PhaseCounters>,
    osdi_warnings: BTreeSet<String>,
    nport_warnings: BTreeSet<String>,
    columns: Vec<String>,
    rows: Vec<String>,
    waveform_rows: Vec<WaveformRows>,
    waveform_columns: BTreeMap<String, usize>,
    raw: Vec<raw::Destination>,
    mc_files: Vec<std::path::PathBuf>,
}

impl Table {
    pub(super) fn coordinate_prefix(
        &self,
        axes: &[String],
        coordinates: &BTreeMap<String, f64>,
    ) -> String {
        let mut prefix = String::new();
        for axis in axes {
            if let Some(value) = coordinates.get(axis) {
                write!(prefix, "{value}").unwrap();
            } else if self.json {
                prefix.push_str("null");
            }
            prefix.push(',');
        }
        prefix
    }

    pub(crate) fn write(self, writer: impl io::Write) -> Result<()> {
        let json = self.json;
        let mut output = Output::default();
        output.commit(Point {
            table: self,
            error: None,
        })?;
        output.finish(vec![], json, std::iter::empty(), writer)
    }
}

impl Output {
    fn waveform_positions(&mut self, mut columns: Vec<String>) -> Vec<usize> {
        if self.columns.is_empty() {
            self.columns = columns;
            return (0..self.columns.len()).collect();
        }
        if self.columns == columns {
            return (0..columns.len()).collect();
        }
        if self.waveform_columns.is_empty() {
            qualify_ac(&mut self.columns);
            self.waveform_columns.extend(
                self.columns
                    .iter()
                    .cloned()
                    .enumerate()
                    .map(|(i, name)| (name, i)),
            );
        }
        qualify_ac(&mut columns);
        columns
            .into_iter()
            .map(|column| {
                *self
                    .waveform_columns
                    .entry(column)
                    .or_insert_with_key(|name| {
                        self.columns.push(name.clone());
                        self.columns.len() - 1
                    })
            })
            .collect()
    }

    fn commit(&mut self, mut point: Point) -> Result<()> {
        let mut table = point.table;
        table.emit_phase_warning()?;
        // A DC source sweep can retain its prefix. Independent PXF offsets
        // can also succeed on either side of a failed solve.
        let partial = table.keep_partial_rows
            || (point
                .error
                .as_ref()
                .is_some_and(|e| !e.keep_previous && e.code == crate::Exit::Exec)
                && (!table.rows.is_empty()
                    || table.waveform_rows.as_ref().is_some_and(|v| !v.is_empty())));
        if let Some(sample) = table.dc_sample.take().filter(|_| point.error.is_none()) {
            if self.dc_samples.len() != sample.offset {
                return Err("DC measurement set changed during sweep".into());
            }
            self.dc_samples.push((sample.at, sample.values));
            if sample.last {
                table.measure(&crate::measure::replay_dc(&sample.specs, &self.dc_samples)?)?;
                self.dc_samples.clear();
            }
        } else if point.error.is_none() && !self.dc_samples.is_empty() {
            return Err("DC measurement set changed during sweep".into());
        }
        let (before, after) = table.diagnostics.split_at(table.columns_at);
        let mut err = io::stderr().lock();
        if let Some(warning) = table.stb_warning {
            writeln!(err, "{warning}")?;
        }
        // Commit once per descriptor and extension, in the first point's order.
        for warning in table.osdi_warnings {
            if self.osdi_warnings.insert(warning.clone()) {
                writeln!(err, "{warning}")?;
            }
        }
        for warning in table.nport_warnings {
            if self.nport_warnings.insert(warning.clone()) {
                if crate::outcome::json() {
                    crate::outcome::report().diagnostic("NPORT_OUT_OF_BAND", "warning", &warning);
                } else {
                    writeln!(err, "warning: {warning}")?;
                }
            }
        }
        err.write_all(before)?;
        // Only the first failing point in deck order owns the report. Keep
        // the solved prefix even if publication changes the exit to Output.
        let fail = |out: &mut Self, error: PointError| {
            out.incomplete = error.keep_previous || table.keep_partial_rows;
            let code = error.code;
            let cause = error.into_error();
            if let Some(output) = &table.forensics {
                if code == crate::Exit::Exec {
                    out.incomplete = true;
                    return Err(output.failure(cause, None, None));
                }
            }
            Err(cause)
        };
        if let Some(error) = point.error.take_if(|_| !partial) {
            err.write_all(after)?;
            return fail(self, error);
        }
        self.stable_orbit |= table.stable_orbit;
        for (key, value) in table.summaries {
            self.summaries.entry(key).or_default().push(value);
        }
        if let Some(report) = table.info {
            if let Some(out) = &mut self.info {
                out.merge(report)?;
            } else if self.columns.is_empty() {
                self.info = Some(report);
            } else {
                return Err("inconsistent sweep info".into());
            }
        } else if self.info.is_some() {
            return Err("inconsistent sweep info".into());
        }
        self.groups.extend(table.groups);
        self.measurements.extend(table.measurements);
        // Keep equal-frequency checks and warnings in serial deck order.
        for check in table.fra_checks {
            crate::outcome::check(check);
        }
        // A device table with text fields cannot join a numeric probe table.
        if (table.waveform_rows.is_some() && !self.rows.is_empty())
            || (!table.rows.is_empty() && !self.waveform_rows.is_empty())
        {
            return Err("inconsistent sweep output columns".into());
        }
        if let Some(values) = table.waveform_rows {
            // A ground-only OP case still contributes one coordinate row.
            let empty_op =
                table.requests.is_empty() && table.columns.is_empty() && values.is_empty();
            if !empty_op
                && (table.columns.is_empty()
                    || values.is_empty()
                    || !values.len().is_multiple_of(table.columns.len()))
            {
                return Err("empty or incomplete waveform rows".into());
            }
            let positions = self.waveform_positions(table.columns);
            self.waveform_rows.push(WaveformRows {
                prefix: table.prefix,
                positions,
                values,
            });
        } else if self.columns.is_empty() {
            self.columns = table.columns;
        } else if !table.columns.is_empty() && self.columns != table.columns {
            return Err("inconsistent sweep output columns".into());
        }
        err.write_all(after)?;
        if let Some(mut sample) = table.dc_raw {
            let last = sample.last;
            let curve = if let Some(mut curve) = self.dc_raw.take() {
                if curve.signals != sample.signals || curve.axis != sample.axis {
                    return Err("inconsistent DC plot columns".into());
                }
                curve.samples.append(&mut sample.samples);
                curve
            } else {
                sample
            };
            if last {
                curve.write(&mut self.raw)?;
            } else {
                self.dc_raw = Some(curve);
            }
        } else if !self.raw.is_empty() {
            let mut plots = if self.frequency_output {
                table.frequency_files
            } else {
                table.raw.ok_or("missing RAW plot")?.finish()?
            };
            if plots.len() != table.requests.len() {
                return Err("missing RAW plot".into());
            }
            if let Some(op) = table.op_raw {
                plots.extend(op.finish()?);
            }
            if plots.len() != self.raw.len() {
                return Err("missing RAW plot".into());
            }
            for (dest, plot) in self.raw.iter_mut().zip(plots) {
                dest.file
                    .write_all(&plot.into_inner())
                    .map_err(crate::outcome::output)?;
            }
        }
        for path in &table.mc_files {
            io::copy(
                &mut std::fs::File::open(path.with_extension("err"))?,
                &mut err,
            )?;
        }
        if let Some(counts) = table.counters {
            self.counters.get_or_insert_default().merge(counts);
        }
        if table.json && (!table.rows.is_empty() || !self.waveform_rows.is_empty()) {
            let start = self.layout.point_ends.last().copied().unwrap_or(0);
            self.layout.point_ends.push(start + table.row_count);
            self.layout.nonfinite.extend(
                table
                    .nonfinite
                    .into_iter()
                    .map(|(row, col, v)| (start + row, col, v)),
            );
        }
        if table.rows.is_empty() {
            self.mc_files.extend(table.mc_files);
        } else {
            // Summary rows live in the table. Its worker files supply only
            // the ordered diagnostics copied above.
            self.rows.push(table.rows);
        }
        if let Some(error) = point.error {
            return fail(self, error);
        }
        Ok(())
    }

    fn spool_scalar(&mut self, mut table: Table, spool: &mut impl io::Write) -> Result<()> {
        let comma = table.json && !self.columns.is_empty();
        let rows = std::mem::take(&mut table.rows);
        self.commit(Point { table, error: None })?;
        if comma {
            spool.write_all(b",")?;
        }
        Ok(spool.write_all(rows.as_bytes())?)
    }

    fn finish(
        mut self,
        mut axes: Vec<String>,
        json: bool,
        envelope_files: impl Iterator<Item = std::path::PathBuf>,
        writer: impl io::Write,
    ) -> Result<()> {
        if let Some(report) = self.info {
            return report.write(writer);
        }
        // Point buffers are committed in sweep order, independent of worker completion.
        match self.groups.as_slice() {
            [] => (),
            [single] => crate::outcome::field("groups", single.clone()),
            runs => {
                let summaries = runs
                    .iter()
                    .enumerate()
                    .map(|(index, groups)| format!(r#"{{"index":{index},"groups":{groups}}}"#))
                    .collect::<Vec<_>>()
                    .join(",");
                crate::outcome::field("groups", format!("[{summaries}]"));
            }
        }
        // Standalone --format json writes the complete table directly,
        // bypassing the result/2 envelope that normally carries summaries.
        let mut standalone = Vec::new();
        for (key, values) in self.summaries {
            let rows = format!("[{}]", values.join(","));
            if matches!(key, "ac_recycling" | "noise_reference") && !crate::outcome::json() {
                standalone.push(format!(r#""{key}":{rows}"#));
            } else {
                crate::outcome::field(key, rows);
            }
        }
        for (_, col, _) in &mut self.layout.nonfinite {
            *col += axes.len();
        }
        qualify_axes(&self.columns, &mut axes);
        let mut out = io::BufWriter::new(writer);
        if json {
            let schema = crate::JSON_V1_PREFIX;
            write!(out, "{{{schema}\"columns\":[")?;
        }
        let mut quoted = String::new();
        let width = self.columns.len();
        for (i, column) in axes.into_iter().chain(self.columns).enumerate() {
            if i != 0 {
                out.write_all(b",")?;
            }
            if json {
                quoted.clear();
                zams_cli::append_json_string(&mut quoted, &column);
                out.write_all(quoted.as_bytes())?;
            } else {
                out.write_all(column.as_bytes())?;
            }
        }
        if json {
            out.write_all(b"],\"rows\":[")?;
        } else {
            out.write_all(b"\n")?;
        }
        for (i, rows) in self.rows.into_iter().enumerate() {
            if json && i != 0 {
                out.write_all(b",")?;
            }
            out.write_all(rows.as_bytes())?;
        }
        for (i, plot) in self.waveform_rows.into_iter().enumerate() {
            let mut table = Table {
                json,
                prefix: plot.prefix,
                ..Default::default()
            };
            let mut row = vec![None; width];
            if plot.positions.is_empty() {
                if width == 0 {
                    table.prefix.pop();
                }
                table.numeric_row(row);
            } else {
                for fields in plot.values.chunks_exact(plot.positions.len()) {
                    for (&index, &value) in plot.positions.iter().zip(fields) {
                        row[index] = value;
                    }
                    table.numeric_row(row.iter().copied());
                }
            }
            if json && i != 0 {
                out.write_all(b",")?;
            }
            out.write_all(table.rows.as_bytes())?;
        }
        for (i, path) in self.mc_files.into_iter().chain(envelope_files).enumerate() {
            if json && i != 0 {
                out.write_all(b",")?;
            }
            io::copy(&mut std::fs::File::open(path)?, &mut out)?;
        }
        if json {
            out.write_all(b"]")?;
            if !standalone.is_empty() {
                write!(out, r#","summary":{{{}}}"#, standalone.join(","))?;
            }
            if self.stable_orbit {
                out.write_all(br#","stability":"STABLE","reason_code":null"#)?;
            }
            match self.measurements.as_slice() {
                [] => (),
                [one] if self.layout.axes.is_empty() => write!(out, "{}", one.fields())?,
                runs => {
                    write!(out, ",\"measurement_runs\":[")?;
                    for (index, run) in runs.iter().enumerate() {
                        if index > 0 {
                            write!(out, ",")?;
                        }
                        write!(out, "{{\"index\":{index}{}}}", run.fields())?;
                    }
                    write!(out, "]")?;
                }
            }
            if let Some(counts) = self.counters {
                write!(out, r#","phase_counters":{}"#, counts.json())?;
            }
            writeln!(out, "}}")?;
        } else if let Some(counts) = self.counters {
            writeln!(io::stderr(), "phase_counters={}", counts.stderr_json())?;
        }
        out.flush()?;
        if json && crate::outcome::json() {
            crate::outcome::report().table = Some(self.layout);
        }
        // A later failed solve can leave a valid prefix of a DC curve.
        if let Some(curve) = self.dc_raw {
            curve.write(&mut self.raw)?;
        }
        raw::Destination::publish_prefix(self.raw, !self.incomplete)
            .map_err(crate::outcome::output)?;
        crate::measure::status(
            !self.incomplete
                && self
                    .measurements
                    .iter()
                    .any(|m| m.diagnostics().next().is_some()),
        )
    }
}

/// Stage scalar tables until every point has validated its schema. Reserve
/// stdout before the callback loads any native models.
pub(super) fn write_mc_tables(
    json: bool,
    scalar_sweep: bool,
    build: impl FnOnce(&mut dyn FnMut(Table) -> Result<()>) -> Result<Vec<String>>,
) -> Result<()> {
    let writer = crate::result_output()?;
    let mut output = Output::default();
    // All scalar corners share one spool, so neither rows nor one path per
    // corner accumulate while we wait for the final schema check.
    let dir = scalar_sweep.then(crate::Scratch::new).transpose()?;
    let path = dir.as_ref().map(|dir| dir.0.join("rows"));
    let mut spool = path
        .as_ref()
        .map(std::fs::File::create)
        .transpose()?
        .map(io::BufWriter::new);
    let axes = build(&mut |table| match &mut spool {
        Some(rows) => output.spool_scalar(table, rows),
        None => output.commit(Point { table, error: None }),
    })?;
    if let Some(mut rows) = spool {
        rows.flush()?;
    }
    output.finish(axes, json, path.into_iter(), writer)
}

pub(super) fn worker_counts(points: usize, budget: usize) -> (usize, usize) {
    let outer = points.min(budget);
    (outer, if outer > 1 { 1 } else { budget })
}

pub(super) fn run(
    plan: &DeckPlan,
    command: &str,
    flags: &Flags,
    json: bool,
    budget: usize,
    requests: Vec<raw::Request>,
) -> Result<()> {
    let mismatch = super::mismatch(command);
    let screening = mismatch || command == "sens";
    let rf_sens = matches!(command, "sp" | "noise") && flags.contains_key("--sens");
    let screening_limit = if (screening || rf_sens) && flags.contains_key("--top-k") {
        Some(usize::try_from(super::count(flags, "--top-k")?)?)
    } else if rf_sens {
        // RF derivative tables are always ranked, even without a row limit.
        Some(usize::MAX)
    } else {
        None
    };
    let writer = crate::result_output()?;
    let deck_dc = !super::dc_override(flags);
    let points = match command {
        "mc" => Some(plan.template.scalar_points()?),
        "dc" | "gm-id" | "dcmatch" if deck_dc => plan.template.parameter_starts()?,
        _ => None,
    };
    let count = points
        .as_ref()
        .map_or_else(|| plan.template.point_count(), Vec::len);
    if count == 0 {
        return Err(format!("empty {command} sweep").into());
    }
    if command == "mc" {
        super::mc::check_budget(flags, count)?;
    }
    // A rebuilt DC curve has one table per bias, but only independent
    // curves can run in parallel. Keep the original table/run indices.
    let rebuilt_dc =
        matches!(command, "dc" | "gm-id" | "dcmatch") && deck_dc && plan.template.has_dc_curves();
    let dc_curves = rebuilt_dc
        .then(|| plan.template.scalar_points())
        .transpose()?;
    let serial = matches!(command, "dc" | "gm-id" | "op") && plan.template.serial_sweep();
    let (outer, inner) = if serial {
        (1, budget)
    } else {
        worker_counts(dc_curves.as_ref().map_or(count, Vec::len), budget)
    };
    if flags.contains_key("--parallel-dc") {
        writeln!(
            io::stderr(),
            "dc deck_workers={outer} solver_workers={inner} source_biases=ordered"
        )?;
    }
    let spool = (command == "mc")
        .then(|| super::mc::Spool::new(inner, flags))
        .transpose()?;
    // Stage one envelope table per deck point until the whole sweep succeeds.
    let envelope_dir = (command == "envlp").then(crate::Scratch::new).transpose()?;
    // Keep one group per solve, with destinations in the same order as
    // the buffers committed above. An OP alone is the primary analysis.
    let (mut op_requests, mut requests): (Vec<_>, Vec<_>) = requests
        .into_iter()
        .partition(|r| r.target == raw::Target::Op);
    if requests.is_empty() {
        requests = std::mem::take(&mut op_requests);
    }
    let requests: std::sync::Arc<[_]> = requests.into();
    let op_requests: std::sync::Arc<[_]> = op_requests.into();
    let mut paths = BTreeSet::new();
    let mut output = Output {
        frequency_output: matches!(command, "noise" | "sp"),
        ..Default::default()
    };
    for request in requests.iter().chain(op_requests.iter()) {
        let path = crate::output_path(request.file.as_ref()).map_err(crate::outcome::output)?;
        if !paths.insert(path.clone()) {
            return Err(format!("duplicate output {}", path.display()).into());
        }
        output.raw.push(
            raw::Destination::with_append(path, request.append).map_err(crate::outcome::output)?,
        );
    }
    let axes = if command == "mc" || (command == "dcmatch" && deck_dc) {
        plan.template.scalar_axes()
    } else {
        plan.template.axes()
    };
    let whole_points =
        !axes.is_empty() && matches!(command, "ac" | "xf" | "op" | "noise" | "sens" | "sp");
    let default_waveform = count > 1
        && matches!(command, "ac" | "dc" | "op")
        && points.is_none()
        && !flags.contains_key("--probe")
        && requests.iter().any(raw::Request::all);
    let forensics = flags
        .get("--forensics-out")
        .map(|s| crate::sim::forensics::destination(s))
        .transpose()?;
    let check_paths = |deck: &super::LoadedDeck| -> Result<()> {
        if let Some(path) = &forensics {
            let reserved = deck
                .inputs
                .iter()
                .map(|p| crate::sim::output_collision_key(p))
                .collect();
            crate::sim::check_destination(path, &reserved)?;
        }
        for path in &paths {
            if deck.inputs.contains(path) {
                return Err(format!("output would overwrite input {}", path.display()).into());
            }
        }
        Ok(())
    };
    let point = |i, cache: &ModelCache, history: &mut Option<Box<super::DcContinuation>>| {
        let mut table = Table {
            run: i,
            forensics: crate::sim::forensics::Outputs::new(forensics.clone(), None, inner),
            requests: requests.clone(),
            op_requests: op_requests.clone(),
            waveform_rows: default_waveform.then(Vec::new),
            json,
            screening_limit,
            counters: flags
                .contains_key("--phase-counters")
                .then(PhaseCounters::default),
            ..Default::default()
        };
        let i = points.as_ref().map_or(i, |points| points[i]);
        let ledger = crate::front::DrawLedger::default();
        let deck = if mismatch {
            plan.frozen_point(i, &ledger, cache)
        } else if command == "mc" && flags.contains_key("--analysis") && plan.resample_params {
            super::mc::schema_deck(plan, i, flags, cache)
        } else {
            plan.point(i, cache)
        };
        let mut location = None;
        let result = deck.and_then(|mut deck| {
            check_paths(&deck)?;
            // Device tables report the selected instances in binding order.
            // Other analyses report the loaded descriptors in library order.
            if !matches!(command, "op" | "gm-id")
                && (command != "dc" || flags.contains_key("--probe") || !paths.is_empty())
            {
                let transient =
                    command == "mc" && flags.get("--analysis").is_some_and(|a| a == "tran");
                table.osdi_warnings.extend(deck.osdi_warnings(transient));
            }
            if screening && !axes.is_empty() {
                table.prefix =
                    table.screening_fields(axes.iter().map(|k| deck.coordinates.get(k).copied()));
                table.prefix.push(',');
            } else {
                table.prefix = table.coordinate_prefix(&axes, &deck.coordinates);
            }
            if !axes.is_empty() {
                // check counts one "sweep" per independent measurement.
                // Keep the coordinates of intermediate rebuilt DC biases
                // without counting them as additional curves.
                let label = if dc_curves
                    .as_ref()
                    .is_some_and(|starts| starts.binary_search(&i).is_err())
                {
                    "bias"
                } else {
                    "sweep"
                };
                writeln!(table.diagnostics, "{label} {i} {:?}", deck.coordinates)?;
            }
            // A standalone transient cannot see the modulated carrier or
            // swept drive used by the HB solve. Never grade the original SIN.
            if command == "envlp" || flags.contains_key("--drive-amplitudes") {
                if let Some(monitor) = deck.soa.iter().find(|m| m.assertion) {
                    return Err(crate::Exit::Input.error(crate::front::located_at(
                        monitor.origin.as_ref(),
                        ".assert or .biaschk is unsupported with envelope or swept HB drive",
                    )));
                }
            }
            // MC must check the actual sampled circuit, not its schema deck.
            if command != "mc" {
                crate::soa::check_assertions(&deck, crate::soa::Scope::Point(i))?;
            }
            let curve = if dc_curves.is_some() {
                plan.template.dc_curve(i)?
            } else {
                None
            };
            let mut carry = false;
            if let Some((_, range)) = &curve {
                carry = i + 1 < range.end;
                if range.len() > 1 {
                    table.dc_continuation = Some(history.take().unwrap_or_default());
                }
            }
            if mismatch {
                let probe = if command == "stbmatch" {
                    super::lti::stb_probe(&deck, flags)?
                } else {
                    plan.mismatch_probe(i)?
                }
                .to_owned();
                let readout = super::dcmatch::Readout {
                    probe: &probe,
                    flags,
                    command,
                };
                if command == "dcmatch" && deck_dc {
                    if let Some(curve) = plan.template.parameter_curve(i, false)? {
                        table.dc_continuation = Some(Box::default());
                        let mut sample = |j, mut deck: super::LoadedDeck, ledger| {
                            table.run = j;
                            let at = *deck
                                .coordinates
                                .get(curve.axis)
                                .ok_or("missing DC coordinate")?;
                            table.rebuilt_dc = [None, Some(at)];
                            super::dcmatch::run(
                                &mut deck,
                                ledger,
                                readout,
                                &mut table,
                                inner,
                                |side| plan.frozen_point(j, side, cache),
                            )
                        };
                        sample(i, deck, ledger)?;
                        for j in curve.points.skip(1) {
                            let ledger = crate::front::DrawLedger::default();
                            let point = plan.frozen_point(j, &ledger, cache)?;
                            crate::soa::check_assertions(&point, crate::soa::Scope::Point(j))?;
                            sample(j, point, ledger)?;
                        }
                        return Ok(());
                    }
                    if super::temperature_axis(&deck)
                        || deck
                            .dc2
                            .as_ref()
                            .is_some_and(|axis| axis.source.eq_ignore_ascii_case("temp"))
                    {
                        return super::dcmatch::conditional_temperature(
                            &deck, readout, &mut table, inner,
                        );
                    }
                    table.rebuilt_dc = plan.template.rebuilt_dc_point(i, &deck.coordinates)?;
                }
                super::dcmatch::run(&mut deck, ledger, readout, &mut table, inner, |side| {
                    plan.frozen_point(i, side, cache)
                })?;
                *history = table.dc_continuation.take().filter(|_| carry);
                Ok(())
            } else if let Some(spool) = &spool {
                table.mc_files = super::mc::run(plan, i, deck, flags, &mut table, spool)?;
                Ok(())
            } else if let Some(dir) = &envelope_dir {
                let file = std::fs::File::create(dir.0.join(i.to_string()))?;
                let mut rows = io::BufWriter::new(file);
                super::envelope::run(&mut deck, flags, &mut table, inner, &mut rows)?;
                Ok(rows.flush()?)
            } else {
                if matches!(command, "dc" | "gm-id") && points.is_some() {
                    if let Some(curve) = plan.template.parameter_curve(i, false)? {
                        return curve.table(
                            deck,
                            (command, flags),
                            &mut table,
                            inner,
                            &axes,
                            |j| {
                                let point = plan.point(j, cache)?;
                                check_paths(&point)?;
                                super::check_control_destinations(&point, flags)?;
                                crate::soa::check_assertions(&point, crate::soa::Scope::Point(j))?;
                                Ok(point)
                            },
                        );
                    }
                }
                let mut raw_curve = None;
                if let Some(curves) = &dc_curves {
                    if let Some((axis, range)) = curve {
                        table.rebuilt_dc[1] = Some(deck.coordinates[axis]);
                        if command == "dc" && deck.measures.iter().any(|m| m.analysis == "dc") {
                            table.dc_sample = Some(Box::new(super::DcSample {
                                specs: std::mem::take(&mut deck.measures),
                                at: deck.coordinates[axis],
                                values: Vec::new(),
                                offset: i - range.start,
                                last: !carry,
                            }));
                        }
                        if flags.contains_key("--raw-out") {
                            let run = curves.partition_point(|&start| start < range.start);
                            raw_curve = Some((axis, run));
                        }
                    }
                }
                if serial && dc_curves.is_none() {
                    carry = plan.template.continue_sweep(i)?;
                    if carry || history.is_some() {
                        table.dc_continuation = Some(history.take().unwrap_or_default());
                    }
                }
                if let Some((axis, run)) = raw_curve {
                    DcRaw::sample(deck, flags, &mut table, inner, axis, run, !carry)?;
                } else {
                    super::check_control_destinations(&deck, flags)?;
                    // Only failures in the analysis can publish earlier points.
                    // Deck and destination validation must remain atomic.
                    if whole_points {
                        location = Some(sweep_location(i, &deck.coordinates));
                    }
                    run_point(command, deck, flags, &mut table, inner)?;
                }
                *history = table.dc_continuation.take().filter(|_| carry);
                Ok(())
            }
        });
        Point {
            table,
            error: result.err().map(|e| {
                let code = crate::outcome::classify(e.as_ref());
                let keep_previous =
                    location.is_some() && matches!(code, crate::Exit::Input | crate::Exit::Exec);
                let error = if whole_points {
                    let at = location.unwrap_or_else(|| {
                        plan.template.point_parameters(i).map_or_else(
                            |_| format!("sweep {i}"),
                            |coords| sweep_location(i, &coords),
                        )
                    });
                    crate::outcome::context(at, e)
                } else {
                    e
                };
                PointError {
                    code,
                    diagnostic: match error.downcast::<crate::outcome::CodedError>() {
                        Ok(coded) => PointDiagnostic::Coded(coded),
                        Err(other) => PointDiagnostic::Message(other.to_string()),
                    },
                    keep_previous,
                }
            }),
        }
    };

    let result = if outer <= 1 {
        let mut history = None;
        (0..count).try_for_each(|i| output.commit(point(i, &plan.models, &mut history)))
    } else {
        run_parallel(count, outer, dc_curves.as_deref(), point, &mut output)
    };
    // Keep signal names unescaped until the sweep has merged its columns.
    // In AC the entire component label, e.g. real(v(a,b)), is one field.
    if !json && matches!(command, "op" | "dc" | "ac") {
        for label in &mut output.columns {
            if label.contains([',', '"', '\r', '\n']) {
                *label = super::hb::quoted(label, false);
            }
        }
    }
    if let Err(error) = result {
        let bias = matches!(command, "op" | "dc")
            && crate::outcome::classify(error.as_ref()) == crate::Exit::Exec;
        if (output.incomplete || bias)
            && (!output.rows.is_empty() || !output.waveform_rows.is_empty())
        {
            if whole_points && crate::outcome::json() {
                output.layout.axes.clone_from(&axes);
            }
            output.incomplete = true;
            output.finish(axes, json, std::iter::empty(), writer)?;
        }
        return Err(error);
    }
    let envelope_files = envelope_dir
        .iter()
        .flat_map(|dir| (0..count).map(|i| dir.0.join(i.to_string())));
    output.finish(axes, json, envelope_files, writer)?;
    spool.as_ref().map_or(Ok(()), super::mc::Spool::status)
}

fn sweep_location(index: usize, coordinates: &BTreeMap<String, f64>) -> String {
    let fields = coordinates
        .iter()
        .map(|(key, value)| format!("{}:{value:e}", crate::quoted(key)))
        .collect::<Vec<_>>()
        .join(",");
    format!("sweep {index} {{{fields}}}")
}

fn run_parallel(
    count: usize,
    workers: usize,
    curves: Option<&[usize]>,
    point: impl Fn(usize, &ModelCache, &mut Option<Box<super::DcContinuation>>) -> Point + Sync,
    output: &mut Output,
) -> Result<()> {
    // Each worker owns a contiguous deck range and its cache. Only the
    // caller commits diagnostics, counters and rows, in deck order. A
    // failure can suppress later work, never an earlier diagnostic.
    let stop = AtomicUsize::new(count);
    let tasks = curves.map_or(count, <[usize]>::len);
    let boundary =
        |i: u64| curves.map_or(i as usize, |v| v.get(i as usize).copied().unwrap_or(count));
    let batches = super::mc::trial_batches(tasks as u64, workers, |range| {
        let cache = ModelCache::default();
        let mut points = Vec::new();
        let mut history = None;
        for index in boundary(range.start)..boundary(range.end) {
            if index >= stop.load(Ordering::Relaxed) {
                break;
            }
            let result = point(index, &cache, &mut history);
            if result.error.is_some() {
                stop.fetch_min(index, Ordering::Relaxed);
            }
            points.push(result);
        }
        Ok(points)
    })?;
    for result in batches.into_iter().flatten() {
        output.commit(result)?;
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn forensics_write_error_keeps_solver_diagnostic_and_partial_rows() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("report");
    let mut table = Table {
        forensics: crate::sim::forensics::Outputs::new(Some(path.clone()), None, 1),
        ..Default::default()
    };
    table.numeric(["v(out)".into()], &[[1.]])?;
    // The destination became a directory after preflight.
    std::fs::create_dir(path)?;
    let error = PointError {
        code: crate::Exit::Exec,
        diagnostic: PointDiagnostic::Message("singular matrix".into()),
        keep_previous: false,
    };
    let mut output = Output::default();
    let err = output
        .commit(Point {
            table,
            error: Some(error),
        })
        .unwrap_err();
    assert_eq!(crate::outcome::classify(err.as_ref()), crate::Exit::Output);
    assert!(err
        .to_string()
        .contains("singular matrix\nfailure output: expected a regular file"));
    assert!(output.incomplete && output.rows.len() == 1);
    Ok(())
}

#[cfg(test)]
#[test]
fn op_cannot_use_frequency_files_and_noise_requires_one_file_per_request() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let file = dir.0.join("plot.raw");
    for (frequency_output, requests) in [(false, 1), (true, 2)] {
        // One buffer matches the destination count in both cases.
        let mut output = Output {
            frequency_output,
            raw: vec![raw::Destination::with_append(file.clone(), false)?],
            ..Default::default()
        };
        let request = raw::Request {
            file: file.clone(),
            append: false,
            format: raw::Format::Raw(false),
            vectors: Vec::new(),
            target: raw::Target::Analysis,
        };
        let table = Table {
            requests: vec![request; requests].into(),
            frequency_files: vec![io::Cursor::default()],
            ..Default::default()
        };
        let error = output.commit(Point { table, error: None }).unwrap_err();
        assert_eq!(error.to_string(), "missing RAW plot");
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn single_point_table_bytes() -> Result<()> {
    let mut table = Table::default();
    table.numeric(["v(out)".into()], &[[-0.]])?;
    let mut bytes = Vec::new();
    table.write(&mut bytes)?;
    assert_eq!(bytes, b"v(out)\n-0\n");
    Ok(())
}

#[cfg(test)]
#[test]
fn extended_waveform_rows_distinguish_nonfinite_and_missing_cells() {
    let mut table = Table {
        json: true,
        waveform_rows: Some(Vec::new()),
        ..Default::default()
    };
    table.numeric_row([Some(1e6), None]);
    table.extended_row(&[2e6, f64::NEG_INFINITY]);
    assert!(table.rows.is_empty());
    assert_eq!(table.row_count, 2);
    assert_eq!(
        table.waveform_rows.unwrap(),
        [Some(1e6), None, Some(2e6), None]
    );
    assert_eq!(table.nonfinite, [(1, 1, f64::NEG_INFINITY)]);
}

#[cfg(test)]
#[test]
fn swept_table_bytes() -> Result<()> {
    for json in [false, true] {
        let axes = ["temp", "step"].map(String::from);
        let mut output = Output::default();
        for temp in [-0., 25.] {
            let mut table = Table {
                json,
                ..Default::default()
            };
            table.prefix = table.coordinate_prefix(&axes, &BTreeMap::from([("temp".into(), temp)]));
            table.numeric(
                ["time_s", "v(\"a\")"].map(String::from),
                &[[0., -0.], [0.125, 0.]],
            )?;
            output.commit(Point { table, error: None })?;
        }
        let mut bytes = Vec::new();
        output.finish(axes.into(), json, std::iter::empty(), &mut bytes)?;
        let expected: &[u8] = if json {
            b"{\"schema_version\":1,\"columns\":[\"temp\",\"step\",\"time_s\",\"v(\\\"a\\\")\"],\"rows\":[\
              [-0,null,0,-0]\n,[-0,null,0.125,0]\n,[25,null,0,-0]\n,[25,null,0.125,0]\n]}\n"
        } else {
            b"temp,step,time_s,v(\"a\")\n-0,,0,-0\n-0,,0.125,0\n25,,0,-0\n25,,0.125,0\n"
        };
        assert_eq!(bytes, expected);
    }
    Ok(())
}

#[test]
fn ac_sweep_reserves_result_and_coordinate_names_before_qualification() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("ac.sp");
    std::fs::write(
        &path,
        "AC sweep
.param frequency_hz=1 magnitude=1 step_magnitude=1
.step param frequency_hz list -0
.step param magnitude list 3
.step param step_magnitude list 4
V1 out 0 AC {magnitude}
R1 out 0 1k
.ac lin 1 10 10
.end",
    )?;
    let flags = Flags::from([("--probe".into(), "v(out)".into())]);
    let (cards, rc) = crate::deck::load_inputs(&path, &flags, false, Some("ac"))?;
    let plan = DeckPlan::new(&cards, &flags, rc)?;
    let deck = plan.point(0, &plan.models)?;
    for json in [false, true] {
        let axes = plan.template.axes();
        let mut table = Table {
            json,
            ..Default::default()
        };
        table.prefix = table.coordinate_prefix(&axes, &deck.coordinates);
        super::lti::run("ac", &deck, &flags, &mut table, 1)?;
        let mut output = Output::default();
        output.commit(Point { table, error: None })?;
        let mut bytes = Vec::new();
        output.finish(axes, json, std::iter::empty(), &mut bytes)?;
        let text = String::from_utf8(bytes)?;
        if json {
            assert!(text.contains(r#""columns":["step_frequency_hz","step_magnitude_2","step_magnitude","frequency_hz","real(v(out))","imag(v(out))","magnitude","phase_deg"],"rows":[[-0,3,4,10,3,"#), "{text}");
        } else {
            assert!(text.starts_with("step_frequency_hz,step_magnitude_2,step_magnitude,frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg\n-0,3,4,10,3,"), "{text}");
        }
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn scalar_sweep_spools_every_completed_row() -> Result<()> {
    let mut output = Output::default();
    let mut spool = Vec::new();
    for point in 0..256 {
        let mut table = Table {
            json: true,
            ..Default::default()
        };
        table.columns(["point".into()])?;
        table.row(&point.to_string());
        spool.clear();
        output.spool_scalar(table, &mut spool)?;
        let separator = if point == 0 { "" } else { "," };
        assert_eq!(spool, format!("{separator}[{point}]\n").as_bytes());
        assert!(output.rows.is_empty() && output.mc_files.is_empty());
    }
    Ok(())
}
