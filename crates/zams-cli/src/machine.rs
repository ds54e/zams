//! Translate presentation options before command parsing, then assemble one
//! validated document. Keep numeric tokens verbatim (in particular u64 hashes).
use crate::wave::raw::Destination;
use crate::{
    cli_support::regular_output_path,
    outcome::{self, Outcome},
    quoted, Exit, Result,
};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use zams_cli::cosim_config::reader::Json;

pub(crate) const PREVIEW_ROWS: usize = 20;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum FileKind {
    Raw,
    Data,
    Csv,
    Npy,
    Zwf,
    Fst,
    Vcd,
    Json,
}

impl FileKind {
    pub(crate) fn parse(file: &Path) -> Result<Self> {
        let ext = file.extension().and_then(|e| e.to_str()).unwrap_or("");
        Ok(match ext.to_ascii_lowercase().as_str() {
            "raw" => Self::Raw,
            "csv" => Self::Csv,
            "npy" => Self::Npy,
            "zwf" => Self::Zwf,
            "fst" => Self::Fst,
            "vcd" => Self::Vcd,
            "json" => Self::Json,
            _ => return Err("expected -o FILE.raw|.csv|.npy|.zwf|.fst|.vcd|.json".into()),
        })
    }
}

fn presentation(command: &str, flag: &str) -> bool {
    flag == "-o" || flag == "--out" && !matches!(command, "study" | "wave" | "char" | "pdk")
}

// Capture can run before startup succeeds. Keep original indices for operands
// while looking past the same leading options that dispatch consumes.
fn command_words(args: &[String]) -> impl Iterator<Item = (usize, &String)> {
    let mut words = args.iter().enumerate();
    let first = loop {
        match words.next() {
            Some((_, s)) if s == "--spiceinit" => {
                // Even a rejected operand such as --json occupies this slot.
                words.next();
            }
            Some((_, s)) if matches!(s.as_str(), "--ngspice-compat" | "--json") => continue,
            word => break word,
        }
    };
    first
        .into_iter()
        .chain(words.filter(|(_, s)| *s != "--json"))
}

pub(crate) fn command_name(args: &[String]) -> &str {
    let (index, name) = command_words(args)
        .next()
        .map_or((0, "zams"), |(i, s)| (i, s.as_str()));
    if crate::batch_plan::handles(&args[index..]) {
        "batch"
    } else {
        name
    }
}

// Keep presentation flags in the power-fsm input slot for the study parser.
// In particular, a leading -o must never claim the next path as a report.
fn power_fsm_input(args: &[String]) -> Option<usize> {
    let mut words = command_words(args);
    let (_, command) = words.next()?;
    let (i, sub) = words.next()?;
    (command == "study" && sub == "power-fsm").then_some(i + 1)
}

// Early error reports and the normal parser must protect the same operands.
// Canonicalize existing inputs (including links), and reserve missing file
// operands by their resolved parent without treating every flag value as a path.
fn conflicts(args: &[String], skip: Option<usize>, reserved: impl Fn(&Path) -> bool) -> bool {
    let matches_path = |path: &Path, file: bool| match zams_api::clean_canonicalize(path) {
        Ok(key) => reserved(&key),
        Err(e) if file && e.kind() == std::io::ErrorKind::NotFound => {
            regular_output_path(path).is_ok_and(|key| reserved(&key))
        }
        Err(_) => false,
    };
    let matches = |name: &str, file| matches_path(Path::new(name), file);
    let mut words = command_words(args);
    let command = words.next().map_or("", |(_, s)| s.as_str());
    let first = words.next();
    let subcommand = first.map_or("", |(_, s)| s.as_str());
    let wave_file = words
        .next()
        .filter(|_| command == "wave" && subcommand == "query")
        .map(|(i, _)| i);
    args.iter().enumerate().any(|(i, arg)| {
        if Some(i) == skip {
            return false;
        }
        // Protect campaign files during both early capture and normal parsing.
        if command == "study" && matches!(arg.as_str(), "--campaign" | "--merge-shards") {
            // Startup and presentation options can also occur between parts.
            let mut tail = args[i + 1..].iter();
            let mut dirs = std::iter::from_fn(|| loop {
                match tail.next()?.as_str() {
                    "--json" => continue,
                    "--spiceinit" | "-o" => {
                        tail.next()?;
                    }
                    value => return Some(value),
                }
            });
            let owns_report = |dir: &Path| {
                [
                    "campaign.json",
                    "trials.zlg",
                    "report.json",
                    "report.csv",
                    "shard.json",
                ]
                .iter()
                .any(|name| matches_path(&dir.join(name), true))
            };
            if arg == "--campaign" {
                return dirs.next().is_some_and(|s| owns_report(Path::new(s)));
            }
            let paths: Vec<_> = dirs
                .take_while(|s| !s.starts_with('-'))
                .map(PathBuf::from)
                .collect();
            return crate::analysis::campaign::shard_conflicts(paths, owns_report);
        }
        let flag = i.checked_sub(1).map_or("", |j| args[j].as_str());
        if flag == "--osdi" {
            return crate::osdi_paths(arg).any(|p| matches(p, true));
        }
        let deck = |name: &str| matches(&crate::cards::deck_name(Path::new("."), name), true);
        if flag == "--corner" && command == "study" && matches!(subcommand, "sim" | "pss") {
            if let Ok((_, path)) = crate::pvt::parse_corner(arg, &mut BTreeSet::new()) {
                return deck(&path);
            }
        }
        if matches!(flag, "--netlist" | "--parasitics" | "--dspf")
            || first.is_some_and(|(index, _)| index == i)
                && crate::DECK_GRAMMAR.positional(command, arg).is_some()
        {
            return deck(arg);
        }
        matches(
            arg,
            wave_file == Some(i)
                || flag.ends_with("-out")
                || matches!(
                    flag,
                    "-o" | "--out"
                        | "-r"
                        | "--save-state"
                        | "--checkpoint-on-failure"
                        | "--touchstone"
                        | "--lyrdb"
                        | "--wave-in"
                        | "--restart"
                        | "--config"
                        | "--manifest"
                        | "--typed-vams"
                        | "--vams"
                        | "--events"
                        | "--observe"
                ),
        )
    })
}

// Discover destinations before parsing so even early usage errors replace
// stale reports. Never publish over another argument naming the same input.
pub fn capture_files(args: &[String]) -> (bool, Vec<std::path::PathBuf>) {
    let command = command_name(args);
    let mut capture = false;
    let mut reports = Vec::new();
    let batch = command == "batch";
    let input = power_fsm_input(args);
    for (i, arg) in args.iter().enumerate() {
        if input.is_some_and(|n| i == n || (i == n + 1 && args[n] == "--")) {
            continue;
        }
        let (value, position) = if presentation(command, arg) {
            let Some(file) = args.get(i + 1) else {
                continue;
            };
            (file.as_str(), i + 1)
        } else if batch {
            let Some(file) = arg
                .strip_prefix("--out=")
                .or_else(|| arg.strip_prefix("-o"))
            else {
                continue;
            };
            (file, i)
        } else {
            continue;
        };
        let path = Path::new(value);
        let Ok(kind) = FileKind::parse(path) else {
            continue;
        };
        capture |= matches!(kind, FileKind::Csv | FileKind::Json);
        if kind != FileKind::Json || value.starts_with('-') || value.trim().is_empty() {
            continue;
        }
        // main inspects lossy argv before the real parser rejects non-UTF-8.
        // Never write to a different file containing a replacement character.
        if value.contains(char::REPLACEMENT_CHARACTER)
            && std::env::args_os()
                .nth(position + 1)
                .is_some_and(|s| s.to_str().is_none())
        {
            continue;
        }
        if let Ok(key) = regular_output_path(path) {
            if !conflicts(args, Some(position), |p| p == key) {
                reports.push(key);
            }
        }
    }
    (capture, reports)
}

// Report files are removed from argv before the deck is loaded. Check
// their canonical destinations again as the reader discovers dependencies.
pub(crate) fn protect_reports(is_input: impl Fn(&Path) -> bool) -> Result<()> {
    if !outcome::json() {
        return Ok(());
    }
    check_report_inputs(&mut outcome::report(), is_input)
}

fn check_report_inputs(report: &mut Outcome, is_input: impl Fn(&Path) -> bool) -> Result<()> {
    if let Some(message) = &report.report_conflict {
        return Err(outcome::output(message));
    }
    if let Some(path) = report
        .csv_files
        .iter()
        .chain(&report.json_files)
        .find(|p| is_input(p))
    {
        let message = format!("output would overwrite input {}", path.display());
        // JSON can also be published on failure, including a failed trial.
        report.json_files.clear();
        report.csv_files.clear();
        report.report_conflict = Some(message.clone());
        return Err(outcome::output(message));
    }
    Ok(())
}

pub fn prepare(args: &mut Vec<String>) -> Result<()> {
    if let Some(i) = power_fsm_input(args) {
        match args.get(i).map(String::as_str) {
            Some("--") => {
                if let Some(path) = args.get_mut(i + 1).filter(|p| p.starts_with('-')) {
                    path.insert_str(0, "./");
                }
            }
            Some("-o" | "--json") => return Err("expected power FSM input before flags".into()),
            _ => (),
        }
    }
    if args.iter().filter(|a| *a == "--json").count() > 1 {
        return Err("duplicate --json".into());
    }
    if crate::batch_plan::handles(args) {
        return Ok(());
    }
    let Some(command) = args.iter().find(|a| *a != "--json").cloned() else {
        return Ok(());
    };
    let sub = args
        .iter()
        .filter(|a| *a != "--json")
        .nth(1)
        .cloned()
        .unwrap_or_default();
    let has = |key: &str| args.iter().any(|a| a == key);
    let event_query = command == "wave" && sub == "query" && has("--events");
    if matches!(command.as_str(), "op" | "dc") && has("--cmin") {
        return Err(
            "--cmin requires a transient solve because capacitors carry no DC current".into(),
        );
    }
    let lut = command == "dc" && has("--gm-id");
    let sweep = has("--sweep");
    let ie_report = has("--ie-report");
    let help = has("--help") || has("-h");
    let native = matches!(command.as_str(), "demo" | "check" | "compat")
        || command == "why"
            && (matches!(sub.as_str(), "pex" | "convergence") || has("--live") || has("--spec"))
        || command == "wave" && sub == "summary"
        || command == "sens" && (has("--design") || has("--spef"));
    let mut result = Vec::new();
    let mut paths = BTreeSet::new();
    let mut files = BTreeSet::new();
    let mut iter = std::mem::take(args).into_iter();
    while let Some(arg) = iter.next() {
        if arg == "--json" {
            continue;
        }
        if presentation(&command, &arg) {
            let file = iter
                .next()
                .filter(|s| !s.starts_with('-'))
                .ok_or("missing output file")?;
            if file == "-" {
                continue;
            }
            let path = Path::new(&file);
            let key = regular_output_path(path).map_err(outcome::output)?;
            if !paths.insert(key.clone()) {
                return Err("duplicate output path".into());
            }
            if command == "cosim" && path.extension().is_some_and(|s| s == "events") {
                result.extend(["--event-log".into(), file]);
                continue;
            }
            if lut && path.extension().is_some_and(|s| s == "mat" || s == "npy") {
                result.extend(["-o".into(), file]);
                continue;
            }
            let flag = match (command.as_str(), FileKind::parse(path)?) {
                (_, FileKind::Json) => {
                    files.insert(key);
                    continue;
                }
                ("cosim", FileKind::Vcd) => "--vcd-out",
                ("cosim", FileKind::Fst) => "--fst-out",
                ("cosim" | "sim", FileKind::Zwf) => "--wave-out",
                ("wave", FileKind::Csv) if event_query => "--out",
                ("wave", _) if sub != "query" => "--out",
                (_, FileKind::Raw) => "--raw-out",
                (
                    "sim" | "op" | "dc" | "ac" | "noise" | "stb" | "eye" | "sens" | "rf" | "pss"
                    | "hb" | "sp" | "mc" | "mismatch" | "wave" | "cosim",
                    FileKind::Csv,
                ) if command != "cosim" || sweep => {
                    files.insert(key.clone());
                    outcome::report().csv_files.push(key);
                    continue;
                }
                _ => {
                    return Err(
                        format!("unsupported output extension for {command}: {file}").into(),
                    )
                }
            };
            result.extend([flag.into(), file]);
        } else {
            result.push(arg)
        }
    }
    if !files.is_empty() && outcome::report().no_clobber {
        for path in &files {
            match path.symlink_metadata() {
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
                Err(e) => return Err(outcome::output(e)),
                Ok(_) => {
                    return Err(outcome::output(format!(
                        "--no-clobber: existing or conflicting -o path {}",
                        path.display()
                    )));
                }
            }
        }
    }
    if !files.is_empty() && conflicts(&result, None, |p| files.contains(p)) {
        outcome::report().json_files.clear();
        return Err("output would overwrite input".into());
    }
    *args = result;
    if !outcome::json() || help {
        return Ok(());
    }
    let has = |key: &str| args.iter().any(|a| a == key);
    if native && !has("--format") {
        args.push("--json".into())
    } else if command == "sim" && !has("--soa") {
        args.push("--json".into());
    } else if !has("--format")
        && (matches!(
            command.as_str(),
            "op" | "dc"
                | "ac"
                | "noise"
                | "stb"
                | "eye"
                | "sens"
                | "rf"
                | "osc"
                | "pss"
                | "hb"
                | "sp"
                | "mc"
                | "mismatch"
                | "char"
        ) || command == "pdk" && matches!(sub.as_str(), "inspect" | "doctor")
            || command == "wave" && matches!(sub.as_str(), "query" | "diff")
            || command == "cosim" && ie_report)
    {
        args.extend(["--format".into(), "json".into()]);
    }
    Ok(())
}

type Fields<'a> = BTreeMap<String, &'a str>;
fn token<'a>(j: &mut Json<'a>) -> Result<&'a str> {
    let s = j.rest();
    j.skip_value(80)?;
    Ok(s[..s.len() - j.rest().len()].trim_end())
}
pub(crate) fn object(text: &str) -> Result<Fields<'_>> {
    let mut fields = Fields::new();
    let mut j = Json::new(text, "command report");
    j.object(|key, j| {
        fields.insert(key.into(), token(j)?);
        Ok(())
    })?;
    if !j.rest().is_empty() {
        return Err("trailing command output".into());
    }
    Ok(fields)
}
pub(crate) fn array(text: &str) -> Result<Vec<&str>> {
    let mut j = Json::new(text, "result array");
    let items = j.array(token)?;
    if !j.rest().is_empty() {
        return Err("trailing array data".into());
    }
    Ok(items)
}
fn entries<'a>(fields: impl IntoIterator<Item = (&'a String, &'a str)>) -> String {
    fields
        .into_iter()
        .map(|(k, v)| format!("{}:{v}", quoted(k)))
        .collect::<Vec<_>>()
        .join(",")
}

// Supplemental fields bypass the command body reader. Admit exactly one
// embedded value, preserving valid bytes (including large integers). A BOM
// accepted at the start of a standalone document is invalid after a colon.
fn report_value(value: &str) -> &str {
    let mut j = Json::new(value, "report field");
    if !value.starts_with('\u{feff}') && j.skip_value(80).is_ok() && j.rest().is_empty() {
        value
    } else {
        "null"
    }
}
fn unit(label: &str) -> String {
    let name = label.to_ascii_lowercase();
    let unit = match name.as_str() {
        "temp" | "temper" | "temperature" | "temperature_c" | "temp_c" => "degC",
        "time"
        | "time_s"
        | "tstop"
        | "t_last"
        | "period"
        | "period_s"
        | "integrated_rms_jitter_s"
        | "diffusion_s" => "s",
        "frequency" | "freq" | "frequency_hz" | "unity_gain_hz" | "phase_crossing_hz"
        | "carrier_hz" | "f0_hz" | "f1_hz" | "f2_hz" | "fundamental_hz" | "input_hz"
        | "output_hz" | "input_signed_hz" | "output_signed_hz" | "jitter_hi_hz"
        | "jitter_lo_hz" | "offset_hz" | "pump_hz" => "Hz",
        "gm_s" | "gds_s" if label.ends_with("_S") => "S",
        "gm_over_id_per_v" => "1/V",
        "vth_v" | "vdsat_v" => "V",
        "cgg_f" => "F",
        "rn_ohm" => "ohm",
        "id_a" => "A",
        "thd_percent" => "%",
        "real_rad_s" | "imag_rad_s" => "rad/s",
        "l_dbc_per_hz" => "dBc/Hz",
        "phase_deg" | "phase_margin_deg" | "sigma_phase_deg" | "iq_phase_error_deg" => "deg",
        "gain_db"
        | "gain_margin_db"
        | "nf_db"
        | "nfmin_db"
        | "sigma_db"
        | "iq_gain_db"
        | "blocker_gain_db"
        | "blocker_compression_db" => "dB",
        "input_dbm" | "pin_dbm" | "iip3_dbm" | "oip3_dbm" => "dBm",
        "p_avail_w" | "p_dc_w" | "p_in_w" | "p_out_hb_w" | "p_out_pred_w" | "p_out_w" | "avg_w" => {
            "W"
        }
        "flow_j" | "charge_j" | "total_j" => "J",
        "run" | "point" | "index" | "step" | "harmonic" | "alter" | "count" | "trial" | "yield"
        | "passed" => "1",
        s if s.starts_with("v(") && s.ends_with(')') => "V",
        s if s.starts_with("i(") && s.ends_with(')') => "A",
        _ => return "null".into(),
    };
    quoted(unit)
}

fn imd3_unit(label: &str) -> String {
    quoted(match label {
        "im3_hz" => "Hz",
        "fund_v" | "im3_v" => "V",
        "fund_dbm" | "im3_dbm" => "dBm",
        "im3_dbc" | "worst_im3_dbc" | "im2_diff_dbc" => "dBc",
        "im3_drift_db" => "dB",
        _ => return unit(label),
    })
}

fn table(
    columns: &str,
    rows: &str,
    run_index: usize,
    bounded: bool,
    report: &Outcome,
    stream_count: Option<usize>,
) -> Result<String> {
    use crate::analysis::hb::IMD3_COLUMNS;
    let names = Json::new(columns, "columns").array(|j| j.string())?;
    // Sweep coordinates precede the readout. Keep their units and those of
    // other tables (including rf --ip3's im3_hz) independent of hb --imd3.
    let start = names.len().saturating_sub(IMD3_COLUMNS.len());
    let imd3 = names[start..] == IMD3_COLUMNS;
    let cols = names
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let u = if imd3 && i >= start {
                imd3_unit(s)
            } else {
                unit(s)
            };
            format!(r#"{{"name":{},"unit":{u}}}"#, quoted(s))
        })
        .collect::<Vec<_>>()
        .join(",");
    let rows = array(rows)?;
    let total = stream_count.unwrap_or(rows.len());
    let truncated = total > rows.len() || bounded && total > PREVIEW_ROWS;
    let data = if truncated {
        let failed: BTreeSet<_> = report
            .checks
            .iter()
            .filter(|c| c.exit == Exit::Fail)
            .filter(|c| c.run_index.is_none_or(|run| run == run_index))
            .filter_map(|c| c.point)
            .collect();
        let priority = |i: usize| {
            if names.last().is_some_and(|s| s == "verdict") && names.iter().any(|s| s == "spec") {
                return rows[i].ends_with(r#""FAIL"]"#);
            }
            failed.contains(&i)
                || ["\"FAIL\"", "\"failed\"", "\"OPTIMISTIC\""]
                    .iter()
                    .any(|s| rows[i].contains(s))
        };
        (0..rows.len())
            .filter(|&i| priority(i))
            .chain((0..rows.len()).filter(|&i| !priority(i)))
            .take(PREVIEW_ROWS)
            .map(|i| rows[i])
            .collect::<Vec<_>>()
            .join(",")
    } else {
        rows.join(",")
    };
    Ok(format!(
        r#"{{"columns":[{cols}],"rows":[{data}],"total_rows":{total},"truncated":{truncated}}}"#
    ))
}
fn run(
    command: &str,
    index: usize,
    fields: Fields<'_>,
    bounded: bool,
    report: &Outcome,
    unresolved: &mut BTreeSet<usize>,
) -> Result<String> {
    let lookup;
    let mut fields = fields;
    fields.remove("schema_version");
    let analysis = quoted(if command == "sim" { "tran" } else { command });
    let analysis = fields.remove("analysis").unwrap_or(&analysis);
    let coords = fields
        .remove("coordinates")
        .or_else(|| fields.remove("parameters"))
        .unwrap_or("{}");
    let mut metrics = Vec::new();
    if let Some(&data) = fields.get("measurements") {
        let readings = if data.starts_with('[') {
            // Deck reports carry ordered pairs. Keep every reading in metrics,
            // and expose the last assignment through the legacy name lookup.
            let readings = Json::new(data, "measurements").array(|pair| {
                let [name, value] = pair.array(token)?[..] else {
                    return Err("expected measurement name and value".into());
                };
                let name = Json::new(name, "measurement name").string()?;
                Ok((name, value))
            })?;
            let latest: BTreeMap<_, _> = readings.iter().map(|(k, v)| (k, *v)).collect();
            lookup = format!("{{{}}}", entries(latest));
            fields.insert("measurements".into(), &lookup);
            readings
        } else {
            object(data)?.into_iter().collect()
        };
        for (name, value) in readings {
            if bounded && value == "null" {
                unresolved.insert(index);
            }
            metrics.push(format!(
                r#"{{"name":{},"value":{value},"unit":null}}"#,
                quoted(&name)
            ));
        }
    }
    if let Some(data) = fields.get("results") {
        for (name, value) in object(data)? {
            metrics.push(format!(
                r#"{{"name":{},"value":{value},"unit":{}}}"#,
                quoted(&name),
                unit(&name)
            ));
        }
    }
    let table = match (fields.remove("columns"), fields.remove("rows")) {
        (Some(cols), Some(rows)) => table(
            cols,
            rows,
            index,
            bounded,
            report,
            fields.remove("stream_count").map(str::parse).transpose()?,
        )?,
        _ => "null".into(),
    };
    fields.remove("index");
    fields.remove("metrics");
    fields.remove("table");
    let other = entries(fields.iter().map(|(k, v)| (k, *v)));
    let sep = if other.is_empty() { "" } else { "," };
    Ok(format!(
        r#"{{"analysis":{analysis},"index":{index},"coordinates":{coords},"metrics":[{}],"table":{table}{sep}{other}}}"#,
        metrics.join(",")
    ))
}
pub(crate) fn corner_items(name: &str, items: &str) -> Result<Vec<String>> {
    let name = quoted(name);
    array(items)?
        .into_iter()
        .map(|item| {
            let mut fields = object(item)?;
            fields.insert("corner".into(), &name);
            Ok(format!(
                "{{{}}}",
                entries(fields.iter().map(|(k, v)| (k, *v)))
            ))
        })
        .collect()
}

#[derive(Default)]
struct StudyChecks {
    items: Vec<String>,
    binding: bool,
}

impl StudyChecks {
    // Corner point numbers are local to the child sweep. A branch owns
    // just one run, so even a check with no child point belongs to it.
    fn append(
        &mut self,
        checks: &str,
        offset: usize,
        branch: Option<&str>,
        failed: &mut BTreeSet<usize>,
    ) -> Result<()> {
        for item in array(checks)? {
            let mut check = object(item)?;
            let binding = check.get("binding") == Some(&"true");
            self.binding |= binding;
            let point = if let Some(name) = branch {
                check.insert("branch".into(), name);
                Some(offset)
            } else if let Some(local) = check.get("point").filter(|p| **p != "null") {
                Some(
                    offset
                        .checked_add(local.parse::<usize>()?)
                        .ok_or("corner point index overflow")?,
                )
            } else {
                None
            };
            let index;
            if let Some(point) = point {
                if binding && check.get("status") == Some(&r#""FAIL""#) {
                    failed.insert(point);
                }
                index = point.to_string();
                check.insert("point".into(), &index);
            }
            self.items.push(format!(
                "{{{}}}",
                entries(check.iter().map(|(k, v)| (k, *v)))
            ));
        }
        Ok(())
    }
}

pub(crate) fn manifest(r: &Outcome, checked: bool) -> Result<zams_api::result_v3::ResultV3> {
    use zams_api::result_v3::{Determinism, ResultV3, VerificationVerdict};
    let fp_control_word_ok = zams_solve::determinism_cert::fp_control_word_ok();
    let mut determinism = r.determinism.clone().unwrap_or(Determinism {
        thread_count: r.threads,
        trajectory_hash: None,
        fp_control_word_ok,
    });
    determinism.fp_control_word_ok &= fp_control_word_ok;
    let git_sha = option_env!("BUILD_GIT_SHA").filter(|sha| !sha.bytes().all(|b| b == b'0'));
    // A passing command check (e.g. static inspection) need not have run
    // a transient. Only award verification credit for complete evidence.
    let missing = r
        .policy
        .as_ref()
        .and_then(|p| p.solvpol2_sha256.as_ref())
        .is_none()
        || determinism.thread_count.is_none()
        || determinism.trajectory_hash.is_none();
    let mut result = ResultV3::from_v2(
        r.result_v2(checked && !missing),
        git_sha,
        r.policy.clone(),
        determinism,
        None,
    )?;
    if checked && r.exit == Exit::Ok {
        if git_sha.is_none() {
            return Err("missing build Git identity for PASS".into());
        }
        if missing {
            result.verdict = VerificationVerdict::Incomplete;
        }
    }
    Ok(result)
}

pub fn render(command: &str, body: &str, r: &Outcome, bounded: bool) -> Result<String> {
    let text = body.trim();
    let mut runs = Vec::new();
    let mut study_checks = StudyChecks::default();
    let mut artifacts: Vec<_> = r.artifacts.iter().map(String::as_str).collect();
    let mut failed = BTreeSet::new();
    let mut unresolved = BTreeSet::new();
    let mut summary: Fields<'_> = r
        .fields
        .iter()
        .map(|(k, v)| (k.clone(), report_value(v)))
        .collect();
    let plain;
    if text.starts_with('{') {
        let mut fields = object(text)?;
        if let Some(payload) = fields.get("payload").filter(|p| p.starts_with('{')) {
            fields = object(payload)?;
        }
        fields.remove("schema_version");
        fields.remove("schema");
        fields.remove("command");
        fields.remove("provenance");
        fields.remove("zams_version");
        if command == "study" && fields.contains_key("corners") {
            for corner in array(fields.remove("corners").unwrap())? {
                let corner = object(corner)?;
                if let (Some(name), Some(items)) = (corner.get("name"), corner.get("runs")) {
                    if let Some(checks) = corner.get("checks") {
                        study_checks.append(checks, runs.len(), None, &mut failed)?;
                    }
                    for item in array(items)? {
                        let mut data = object(item)?;
                        data.insert("corner".into(), name);
                        runs.push(run("sim", runs.len(), data, bounded, r, &mut unresolved)?);
                    }
                }
            }
        }
        if let Some(data) = fields.get("runs").filter(|d| d.starts_with('[')).copied() {
            fields.remove("runs");
            for item in array(data)? {
                let data = object(item)?;
                if command == "study" && data.get("analysis") == Some(&r#""cosim""#) {
                    if let (Some(name), Some(checks)) = (data.get("name"), data.get("checks")) {
                        study_checks.append(checks, runs.len(), Some(name), &mut failed)?;
                    }
                    if let Some(files) = data.get("artifacts") {
                        artifacts.extend(array(files)?);
                    }
                    if data.get("status") == Some(&r#""INCONCLUSIVE""#) {
                        unresolved.insert(runs.len());
                    }
                }
                runs.push(run(command, runs.len(), data, bounded, r, &mut unresolved)?)
            }
        } else if let Some(layout) = r.table.as_ref().filter(|t| !t.axes.is_empty()) {
            // The native table and CSV share a header. An interrupted sweep
            // reports each completed point as a run, including multi-row points.
            let columns = fields.remove("columns").ok_or("missing sweep columns")?;
            let rows = array(fields.remove("rows").ok_or("missing sweep rows")?)?;
            let measurements = fields
                .get("measurement_runs")
                .map(|s| array(s))
                .transpose()?
                .filter(|items| items.len() == layout.point_ends.len());
            if measurements.is_some() {
                fields.remove("measurement_runs");
            }
            let mut start = 0;
            for (index, &end) in layout.point_ends.iter().enumerate() {
                let point = rows
                    .get(start..end)
                    .filter(|p| !p.is_empty())
                    .ok_or("invalid sweep point bounds")?;
                let coordinates = entries(
                    layout
                        .axes
                        .iter()
                        .zip(array(point[0])?)
                        .filter(|(_, value)| *value != "null"),
                );
                let coordinates = format!("{{{coordinates}}}");
                let data = format!("[{}]", point.join(","));
                let mut point = Fields::from([
                    ("columns".into(), columns),
                    ("coordinates".into(), coordinates.as_str()),
                    ("rows".into(), data.as_str()),
                ]);
                if let Some(items) = &measurements {
                    point.extend(object(items[index])?);
                }
                runs.push(run(command, index, point, bounded, r, &mut unresolved)?);
                start = end;
            }
            if start != rows.len() {
                return Err("unassigned sweep rows".into());
            }
        } else if fields.contains_key("columns") && fields.contains_key("rows")
            || fields.contains_key("tstop")
        {
            runs.push(run(
                command,
                0,
                std::mem::take(&mut fields),
                bounded,
                r,
                &mut unresolved,
            )?)
        }
        summary.extend(fields);
    } else if text.starts_with('[') && array(text).is_ok() {
        summary.insert("items".into(), text);
    } else if !text.is_empty() {
        plain = quoted(text);
        summary.insert("text".into(), &plain);
    }
    let total_rows = runs.len();
    let truncated = bounded && total_rows > PREVIEW_ROWS;
    if truncated {
        failed.extend(
            r.checks
                .iter()
                .filter(|c| c.exit == Exit::Fail)
                .filter_map(|c| c.run_index.or(c.point)),
        );
        let mut indexed: Vec<_> = runs.into_iter().enumerate().collect();
        indexed.sort_by_key(|(i, _)| {
            if failed.contains(i) {
                0
            } else if unresolved.contains(i) {
                1
            } else {
                2
            }
        });
        runs = indexed
            .into_iter()
            .take(PREVIEW_ROWS)
            .map(|(_, run)| run)
            .collect();
    }
    let mut checks: Vec<_> = r.checks.iter().collect();
    checks.sort_by_key(|c| (c.run_index.or(c.point), &c.name, c.kind));
    let checked = study_checks.binding || r.checks.iter().any(|c| c.binding);
    let checks = checks
        .into_iter()
        .map(|c| c.json())
        .chain(study_checks.items)
        .collect::<Vec<_>>()
        .join(",");
    let extra = entries(r.provenance.iter().map(|(k, v)| (k, report_value(v))));
    let sep = if extra.is_empty() { "" } else { "," };
    let summary = entries(summary.iter().map(|(k, v)| (k, *v)));
    let manifest = manifest(r, checked)?.to_json()?;
    let fields = manifest
        .strip_suffix('}')
        .ok_or("invalid result manifest")?;
    Ok(format!(
        r#"{fields},"command":{},"status":"{}","exit_code":{},"provenance":{{"zams_version":"{}","threads":{},"git_dirty":{}{sep}{extra}}},"summary":{{{summary}}},"runs":[{}],"total_rows":{total_rows},"truncated":{truncated},"checks":[{checks}],"diagnostics":[{}],"artifacts":[{}]}}"#,
        quoted(command),
        r.exit.status(checked),
        r.exit as u8,
        zams_cli::json_envelope::PACKAGE_VERSION,
        r.threads.map_or_else(|| "null".into(), |n| n.to_string()),
        env!("BUILD_GIT_DIRTY_JSON"),
        runs.join(","),
        r.diagnostics.join(","),
        artifacts.join(",")
    ))
}
// Use the original number tokens and CSV quoting rules, including in
// column labels such as v(out,ref). Never derive a file from the preview.
fn csv(text: &str, report: &Outcome) -> Result<Option<String>> {
    if report.exit != Exit::Ok && text.trim().is_empty() {
        return Ok(None);
    }
    let fields = object(text)?;
    // A verdict can have only diagnostics (e.g. unknown orbit stability).
    // A half-formed table is still a publication error.
    if report.exit != Exit::Ok && !fields.contains_key("columns") && !fields.contains_key("rows") {
        return Ok(None);
    }
    let columns = fields.get("columns").ok_or("missing CSV columns")?;
    let rows = array(fields.get("rows").ok_or("missing CSV rows")?)?;
    let mut special = report.table.iter().flat_map(|t| &t.nonfinite).peekable();
    let mut out = String::new();
    for (line, row) in std::iter::once(*columns).chain(rows).enumerate() {
        for (i, token) in array(row)?.into_iter().enumerate() {
            if i != 0 {
                out.push(',');
            }
            if token.starts_with('"') {
                let s = Json::new(token, "CSV string").string()?;
                if s.contains([',', '"', '\r', '\n']) {
                    out.push('"');
                    out.push_str(&s.replace('"', "\"\""));
                    out.push('"');
                } else {
                    out.push_str(&s);
                }
            } else if token.starts_with('[') {
                // Vector cells (e.g. SORM shifts) occupy one CSV column.
                out.push('"');
                out.push_str(&token.replace('"', "\"\""));
                out.push('"');
            } else if token != "null" {
                out.push_str(token);
            } else if let Some((_, _, value)) =
                special.next_if(|&&(r, c, _)| r + 1 == line && c == i)
            {
                out.push_str(&value.to_string());
            }
        }
        out.push('\n');
    }
    if special.next().is_some() {
        return Err("unmatched non-finite CSV cell".into());
    }
    Ok(Some(out))
}

fn publish(command: &str, text: &str) -> Result<()> {
    fn recheck(path: &Path) -> Result<()> {
        if regular_output_path(path)? != path {
            return Err("output path changed".into());
        }
        Ok(())
    }
    let (csv_files, json_files, no_clobber, complete, data) = {
        let mut report = outcome::report();
        // A best-effort dependency scan may have discarded the load error.
        if report.exit == Exit::Ok {
            if let Some(message) = &report.report_conflict {
                return Err(outcome::output(message));
            }
        }
        let csv_files = std::mem::take(&mut report.csv_files);
        let json_files = std::mem::take(&mut report.json_files);
        let complete = !matches!(report.exit, Exit::Input | Exit::Exec);
        // A flushed table is publishable even if a trial or later point failed.
        let data = if !csv_files.is_empty()
            && (report.table.is_some()
                || matches!(report.exit, Exit::Ok | Exit::Fail | Exit::Inconclusive))
        {
            csv(text, &report)?
        } else {
            None
        };
        (csv_files, json_files, report.no_clobber, complete, data)
    };
    let stage = |path: &Path| -> Result<Destination> {
        recheck(path)?;
        let mut dest = Destination::new(path.to_owned())?;
        dest.no_clobber = no_clobber;
        Ok(dest)
    };
    let mut staged = vec![];
    if let Some(data) = data {
        for path in csv_files {
            let mut dest = stage(&path)?;
            dest.file.write_all(data.as_bytes())?;
            dest.file.flush()?;
            outcome::artifact(&path, &dest.stage.0.join("plots.raw"), complete)?;
            staged.push((path, dest));
        }
    }
    if !json_files.is_empty() {
        let doc = render(command, text, &outcome::report(), false)?;
        // A saved OP inspection is also a requested output. Render it before
        // adding its digest so only the stdout report lists the file.
        let op_info = command == "op"
            && object(text).is_ok_and(|fields| fields.get("schema") == Some(&r#""zams.info/1""#));
        for path in json_files {
            let mut dest = stage(&path)?;
            writeln!(dest.file, "{doc}")?;
            if op_info {
                dest.file.flush()?;
                outcome::artifact(&path, &dest.stage.0.join("plots.raw"), complete)?;
            }
            staged.push((path, dest));
        }
    }
    crate::batch_plan::publish_staged(staged, recheck)
}

pub fn finish(command: &str, args: &[String]) -> String {
    let (bytes, exit, artifacts) = {
        let mut r = outcome::report();
        (std::mem::take(&mut r.body), r.exit, r.artifacts.len())
    };
    // An invalid flag can precede the positional deck. Check every possible
    // deck operand, skipping the output paths themselves. With no operands
    // a usage diagnostic can still replace a stale report.
    if exit == Exit::Usage && outcome::report().json_files.iter().any(|p| p.exists()) {
        let mut words = command_words(args).skip(1).map(|(_, arg)| arg);
        while let Some(arg) = words.next() {
            if presentation(command, arg) {
                words.next();
                continue;
            }
            let name = if arg == "--netlist" {
                let Some(name) = words.next() else { break };
                name
            } else if crate::DECK_GRAMMAR.positional(command, arg).is_some() {
                arg
            } else {
                continue;
            };
            let path = crate::cards::deck_path(Path::new("."), name);
            if path.is_file() {
                crate::batch_plan::protect_existing_reports(&path);
            }
        }
    }
    let text = String::from_utf8_lossy(&bytes);
    if exit != Exit::Output {
        if let Err(e) = publish(command, &text) {
            let mut r = outcome::report();
            r.artifacts.truncate(artifacts);
            r.record(Exit::Output, &e.to_string());
            let _ = writeln!(std::io::stderr(), "zams: {e}");
        }
    }
    let mut r = outcome::report();
    render(command, &text, &r, true).unwrap_or_else(|e| {
        r.record(Exit::Exec, &e.to_string());
        // Malformed evidence must not prevent the error envelope itself.
        r.determinism = None;
        r.policy = None;
        render(command, "", &r, true).expect("empty report")
    })
}

#[test]
fn issue_1559_swallowed_load_error_still_blocks_later_reports() {
    let mut report = Outcome {
        json_files: vec!["models.inc".into()],
        csv_files: vec!["results.csv".into()],
        ..Default::default()
    };
    let first =
        check_report_inputs(&mut report, |path| path == Path::new("models.inc")).unwrap_err();
    assert!(report.json_files.is_empty() && report.csv_files.is_empty());
    let later = check_report_inputs(&mut report, |_| false).unwrap_err();
    assert_eq!(later.to_string(), first.to_string());
}

#[test]
fn supplemental_values_and_check_uncertainty_are_safe_to_embed() {
    let mut r = Outcome::default();
    for (i, value) in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY]
        .into_iter()
        .enumerate()
    {
        let mut check = outcome::Check::new(i.to_string(), "timing", Exit::Inconclusive);
        check.uncertainty = Some(value);
        r.checks.push(check);
        r.fields.insert(i.to_string(), value.to_string());
    }
    r.fields.insert("nested".into(), "[1,NaN]".into());
    r.fields.insert("bom".into(), "\u{feff}2".into());
    r.provenance
        .insert("bad".into(), r#"1,"injected":2"#.into());
    let valid = r#"["NaN",18446744073709551615,-0.00e+2]"#;
    r.fields.insert("valid".into(), valid.into());
    let text = render("sim", "", &r, false).unwrap();
    let result = object(&text).unwrap();
    let summary = object(result["summary"]).unwrap();
    assert_eq!(summary["valid"], valid);
    for key in ["0", "1", "2", "nested", "bom"] {
        assert_eq!(summary[key], "null");
    }
    let provenance = object(result["provenance"]).unwrap();
    assert_eq!(provenance["bad"], "null");
    assert!(!provenance.contains_key("injected"));
    for check in array(result["checks"]).unwrap() {
        assert_eq!(object(check).unwrap()["uncertainty_s"], "null");
    }
}

#[test]
fn panic_discards_unfinished_output() {
    let mut r = Outcome::default();
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        r.body.extend_from_slice(b"{");
        panic!("test command panic")
    }));
    if result.is_err() {
        r.internal_failure();
    }
    let doc = render("sim", std::str::from_utf8(&r.body).unwrap(), &r, true).unwrap();
    let fields = object(&doc).unwrap();
    assert_eq!(fields["exit_code"], "4");
    assert!(fields["diagnostics"].contains("INTERNAL"));
}

#[test]
fn truncation_never_hides_a_failure() {
    let mut r = Outcome::default();
    let mut check = outcome::Check::new("last", "assert", Exit::Fail);
    check.point = Some(9999);
    r.exit = r.exit.merge(check.exit);
    r.checks.push(check);
    let rows = (0..10000)
        .map(|i| format!("[{i}]"))
        .collect::<Vec<_>>()
        .join(",");
    let doc = render(
        "dc",
        &format!(r#"{{"columns":["temperature"],"rows":[{rows}]}}"#),
        &r,
        true,
    )
    .unwrap();
    assert!(doc.contains(r#""unit":"degC""#));
    assert!(doc.contains(r#""exit_code":1"#));
    assert!(doc.contains(r#""rows":[[9999],[0]"#));
    assert!(doc.contains(r#"[18]],"total_rows":10000,"truncated":true"#));
}

#[test]
fn failed_table_point_promotes_only_its_own_run_and_row() {
    let mut r = Outcome::default();
    let mut check = outcome::Check::new("last", "rfic", Exit::Fail);
    check.run_index = Some(21);
    check.point = Some(20);
    r.exit = check.exit;
    r.checks.push(check);
    let rows = (0..21)
        .map(|i| format!("[{i}]"))
        .collect::<Vec<_>>()
        .join(",");
    let run = format!(r#"{{"columns":["frequency_hz"],"rows":[{rows}]}}"#);
    let runs = vec![run; 22].join(",");
    let doc = render("study", &format!(r#"{{"runs":[{runs}]}}"#), &r, true).unwrap();
    let runs = array(object(&doc).unwrap()["runs"]).unwrap();
    assert_eq!(runs.len(), 20);
    assert_eq!(object(runs[0]).unwrap()["index"], "21");
    assert!(runs[0].contains(r#""rows":[[20],[0]"#));
    assert!(runs[1..]
        .iter()
        .all(|run| run.contains(r#""rows":[[0],[1]"#)));
}

#[test]
fn explicit_units_do_not_guess_parameter_suffixes() {
    for (name, expected) in [
        ("l_dbc_per_hz", Some("dBc/Hz")),
        ("real_rad_s", Some("rad/s")),
        ("v(out)_count", None),
        ("gain_s", None),
        ("im3_hz", None),
        ("fund_v", None),
        ("im3_v", None),
        ("fund_dbm", None),
        ("im3_dbm", None),
        ("im3_dbc", None),
        ("worst_im3_dbc", None),
        ("im2_diff_dbc", None),
        ("im3_drift_db", None),
        ("v(x.out)", Some("V")),
        ("temp", Some("degC")),
        ("f0_hz", Some("Hz")),
        ("rn_ohm", Some("ohm")),
    ] {
        assert_eq!(unit(name), expected.map_or("null".into(), quoted));
    }
}
