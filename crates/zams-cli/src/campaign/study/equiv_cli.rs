//! File and command-line boundary for the single-probe kernel.
use super::equiv::{compare, Limits, Mode, Report, Trace};
use crate::{
    number,
    wave::raw::{Observable, RawType},
    Result,
};
use std::{
    collections::BTreeSet,
    fs::File,
    io::{Read, Write},
    path::Path,
    process::ExitCode,
};
use zams_cli::xwf2::Reader;
use zams_cli::{cosim_config::reader::Json, quote_json};

const HELP: &str = "Usage: zams study equiv (--a FILE.zwf --b FILE.zwf | --pvt MANIFEST.json)
       --epsilon-v V --delta-t T
       --glitch-min-width T --glitch-min-amp V [--rnm-side a|b | --autonomous metrics-only]
PVT JSON (16 MiB max) contains a corners array of 1..4096 objects with unique name,
a and b waveform paths relative to the manifest or absolute, and optional process,
voltage_v and temp_c. Name and process are nonempty strings of at most 256 bytes.
Exit 0 if all pass, 1 for mismatch, 3 for invalid input. The first corner with the
highest nonzero exit is worst_corner (null on success).
Each file must contain one time_s run and one voltage signal.
Tube mode requires equal spans. --delta-t bounds the shift of the whole recording
given by the difference in start times. With a common start, compare at zero shift.
On identical time axes each sample pair must agree within --epsilon-v.
Both directions can be covered even when alignment fails. Reason codes are PASS,
TUBE_EXCEEDED (sample, coverage or metric limit), ORDER_VIOLATED (covered but
misaligned on different axes), UNMATCHED_GLITCH, EVENT_COUNT_MISMATCH and
TUBE_USAGE_INVALID.
RNM uses zero-order hold. Matching steps share the edge, resolved analog ramps stay linear.
Metrics-only compares period and RMS timing jitter within delta-t and the first three
harmonic RMS voltages within epsilon-v. Supply at least three rising mid-swing crossings.";

const CLAIM: &str = "correlation within declared stimulus only";

fn open_regular(path: &Path) -> Result<File> {
    if !path.is_file() {
        return Err(HELP.into());
    }
    let mut options = File::options();
    options.read(true);
    // A FIFO can replace the checked path before open. Use O_NONBLOCK
    // on Unix and check the opened handle before reading any bytes.
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        let nonblock = if cfg!(any(target_os = "linux", target_os = "android")) {
            if cfg!(any(target_arch = "mips", target_arch = "mips64")) {
                0x80
            } else if cfg!(any(target_arch = "sparc", target_arch = "sparc64")) {
                0x4000
            } else {
                0x800
            }
        } else if cfg!(any(target_os = "solaris", target_os = "illumos")) {
            0x80
        } else {
            0x4 // Darwin and BSD
        };
        options.custom_flags(nonblock);
    }
    let file = options.open(path)?;
    if !file.metadata()?.is_file() {
        return Err(HELP.into());
    }
    Ok(file)
}

fn read(path: &Path) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut reader = Reader::open(open_regular(path)?)?;
    let time = reader.time_column()?;
    if reader.run_count() != 1 || reader.labels().len() != 2 {
        return Err(HELP.into());
    }
    if Observable::parse(&reader.labels()[1 - time])?.kind() != RawType::Voltage {
        return Err(HELP.into());
    }
    let rows = reader.run_rows(0)?;
    Ok((
        reader.samples(time, rows.clone())?,
        reader.samples(1 - time, rows)?,
    ))
}

fn evaluate(args: &[String]) -> Result<(String, u8)> {
    // The global parser treats --autonomous as a bare switch. Every
    // option here, including --autonomous, takes exactly one operand.
    let mut flags = std::collections::BTreeMap::new();
    for pair in args.chunks(2) {
        let [key, value] = pair else {
            return Err(HELP.into());
        };
        if !matches!(
            key.as_str(),
            "--a"
                | "--b"
                | "--pvt"
                | "--epsilon-v"
                | "--delta-t"
                | "--glitch-min-width"
                | "--glitch-min-amp"
                | "--rnm-side"
                | "--autonomous"
        ) || value.starts_with("--")
            || flags.insert(key.as_str(), value.as_str()).is_some()
        {
            return Err(HELP.into());
        }
    }
    let get = |key: &str| flags.get(key).copied().ok_or(HELP);
    let limit = |key: &str| -> Result<f64> { number(key, get(key)?) };
    let limits = Limits {
        epsilon: limit("--epsilon-v")?,
        delta: limit("--delta-t")?,
        width: limit("--glitch-min-width")?,
        amplitude: limit("--glitch-min-amp")?,
    };
    let mode = match (get("--rnm-side").ok(), get("--autonomous").ok()) {
        (None, None) => Mode::Linear,
        (Some("a"), None) => Mode::RnmA,
        (Some("b"), None) => Mode::RnmB,
        (None, Some("metrics-only")) => Mode::MetricsOnly,
        _ => return Err(HELP.into()),
    };
    if let Ok(path) = get("--pvt") {
        if flags.contains_key("--a") || flags.contains_key("--b") {
            return Err(HELP.into());
        }
        return sweep(Path::new(path), limits, mode);
    }
    let r = pair(Path::new(get("--a")?), Path::new(get("--b")?), limits, mode)?;
    Ok((
        format!(r#"{},"claim":"{CLAIM}""#, fields(&r, mode)),
        r.exit(),
    ))
}

fn pair(a: &Path, b: &Path, limits: Limits, mode: Mode) -> Result<Report> {
    let (ta, va) = read(a)?;
    let (tb, vb) = read(b)?;
    Ok(compare(
        Trace { t: &ta, v: &va },
        Trace { t: &tb, v: &vb },
        limits,
        mode,
        true,
    ))
}

fn mode_name(mode: Mode) -> &'static str {
    if mode == Mode::MetricsOnly {
        "metrics-only"
    } else {
        "tube"
    }
}

fn fields(r: &Report, mode: Mode) -> String {
    let mut fields = format!(
        r#""reason_code":"{}","time_axes_identical":{},"mode":"{}""#,
        r.reason,
        r.time_axes_identical,
        mode_name(mode)
    );
    if mode != Mode::MetricsOnly {
        fields.push_str(&format!(
            r#","n_a":{},"n_b":{},"a_to_b":{},"b_to_a":{}"#,
            r.events[0], r.events[1], r.covered[0], r.covered[1]
        ));
    }
    fields
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    let mut out = crate::outcome::stdout();
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(out, "{HELP}")?;
        return Ok(ExitCode::SUCCESS);
    }
    let Ok((fields, exit)) = evaluate(args) else {
        writeln!(
            out,
            r#"{{"study_equiv":{{"reason_code":"TUBE_USAGE_INVALID"}}}}"#
        )?;
        return Ok(ExitCode::from(3));
    };
    writeln!(out, r#"{{"study_equiv":{{{fields}}}}}"#)?;
    Ok(ExitCode::from(exit))
}

#[derive(Default)]
struct Corner {
    name: String,
    process: Option<String>,
    voltage_v: Option<f64>,
    temp_c: Option<f64>,
    a: String,
    b: String,
}

fn identifier(j: &mut Json<'_>) -> Result<String> {
    let s = j.string()?;
    if s.trim().is_empty() || s.len() > 256 {
        return Err(HELP.into());
    }
    Ok(s)
}

fn manifest(path: &Path) -> Result<Vec<Corner>> {
    const MAX_BYTES: u64 = 16 * 1024 * 1024;
    let file = open_regular(path)?;
    if file.metadata()?.len() > MAX_BYTES {
        return Err(HELP.into());
    }
    let mut input = String::new();
    if file.take(MAX_BYTES + 1).read_to_string(&mut input)? as u64 > MAX_BYTES {
        return Err(HELP.into());
    }
    let mut j = Json::new(&input, "PVT manifest");
    let mut corners = Vec::new();
    let mut names = BTreeSet::new();
    j.object(|key, j| {
        if key != "corners" {
            return Err(HELP.into());
        }
        corners = j.array(|j| {
            if names.len() >= 4096 {
                return Err(HELP.into());
            }
            let mut c = Corner::default();
            j.object(|key, j| {
                match key {
                    "name" => c.name = identifier(j)?,
                    "process" => c.process = Some(identifier(j)?),
                    "voltage_v" => c.voltage_v = Some(j.finite()?),
                    "temp_c" => c.temp_c = Some(j.finite()?),
                    "a" => c.a = j.string()?,
                    "b" => c.b = j.string()?,
                    _ => return Err(HELP.into()),
                }
                Ok(())
            })?;
            if c.name.is_empty()
                || c.a.is_empty()
                || c.b.is_empty()
                || !names.insert(c.name.clone())
            {
                return Err(HELP.into());
            }
            Ok(c)
        })?;
        Ok(())
    })?;
    if corners.is_empty() || !j.rest().is_empty() {
        return Err(HELP.into());
    }
    Ok(corners)
}

fn sweep(path: &Path, limits: Limits, mode: Mode) -> Result<(String, u8)> {
    let corners = manifest(path)?;
    let base = path.parent().ok_or(HELP)?;
    let total = corners.len();
    let (mut passed, mut failed, mut inconclusive) = (0usize, 0usize, 0usize);
    let (mut exit, mut reason, mut worst) = (0, "PASS", String::from("null"));
    let mut rows = Vec::with_capacity(total);
    for c in corners {
        // Keep evaluating subsequent corners even if one waveform is unreadable.
        let r = pair(&base.join(c.a), &base.join(c.b), limits, mode)
            .unwrap_or_else(|_| Report::invalid());
        match r.exit() {
            0 => passed += 1,
            1 => failed += 1,
            _ => inconclusive += 1,
        }
        let name = quote_json(&c.name);
        if r.exit() > exit {
            (exit, reason, worst) = (r.exit(), r.reason, name.clone());
        }
        let mut row = format!(r#"{{"name":{name}"#);
        if let Some(process) = c.process {
            row.push_str(&format!(r#","process":{}"#, quote_json(&process)));
        }
        if let Some(v) = c.voltage_v {
            row.push_str(&format!(r#","voltage_v":{v}"#));
        }
        if let Some(t) = c.temp_c {
            row.push_str(&format!(r#","temp_c":{t}"#));
        }
        row.push_str(&format!(",{}}}", fields(&r, mode)));
        rows.push(row);
    }
    let summary = format!(
        r#"{{"total":{total},"passed":{passed},"failed":{failed},"inconclusive":{inconclusive},"worst_corner":{worst}}}"#
    );
    Ok((
        format!(
            r#""mode":"{}","claim":"{CLAIM}","pvt_summary":{summary},"reason_code":"{reason}","corners":[{}]"#,
            mode_name(mode),
            rows.join(",")
        ),
        exit,
    ))
}
