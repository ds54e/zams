//! File and command-line boundary for the single-probe kernel.
use super::equiv::{compare, Limits, Mode, Report, Trace};
use crate::{number, Result};
use std::{fs::File, io::Write, process::ExitCode};
use zams_cli::xwf2::Reader;

const HELP: &str = "Usage: zams study equiv --a FILE.zwf --b FILE.zwf --epsilon-v V --delta-t T
       --glitch-min-width T --glitch-min-amp V [--rnm-side a|b] [--autonomous metrics-only]
Each file must contain one time_s run and one corresponding signal.
RNM uses zero-order hold. Matching steps share the edge, resolved analog ramps stay linear.
Metrics-only compares period and RMS timing jitter within delta-t and the first three
harmonic RMS voltages within epsilon-v. Supply at least three rising mid-swing crossings.";

fn read(path: &str) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut reader = Reader::open(File::open(path)?)?;
    let time = reader.time_column()?;
    if reader.run_count() != 1 || reader.labels().len() != 2 {
        return Err(HELP.into());
    }
    let rows = reader.run_rows(0)?;
    Ok((
        reader.samples(time, rows.clone())?,
        reader.samples(1 - time, rows)?,
    ))
}

fn evaluate(args: &[String]) -> Result<(Report, Mode)> {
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
    let (ta, va) = read(get("--a")?)?;
    let (tb, vb) = read(get("--b")?)?;
    Ok((
        compare(
            Trace { t: &ta, v: &va },
            Trace { t: &tb, v: &vb },
            limits,
            mode,
            true,
        ),
        mode,
    ))
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    let mut out = crate::outcome::stdout();
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(out, "{HELP}")?;
        return Ok(ExitCode::SUCCESS);
    }
    let Ok((r, mode)) = evaluate(args) else {
        writeln!(
            out,
            r#"{{"study_equiv":{{"reason_code":"TUBE_USAGE_INVALID"}}}}"#
        )?;
        return Ok(ExitCode::from(3));
    };
    let detail = if mode == Mode::MetricsOnly {
        r#""mode":"metrics-only""#.to_string()
    } else {
        format!(
            r#""mode":"tube","n_a":{},"n_b":{},"a_to_b":{},"b_to_a":{}"#,
            r.events[0], r.events[1], r.covered[0], r.covered[1]
        )
    };
    writeln!(
        out,
        r#"{{"study_equiv":{{"reason_code":"{}","time_axes_identical":{},{},"claim":"correlation within declared stimulus only"}}}}"#,
        r.reason, r.time_axes_identical, detail
    )?;
    Ok(ExitCode::from(r.exit()))
}
