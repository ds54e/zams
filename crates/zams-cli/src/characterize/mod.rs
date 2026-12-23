use std::io::Write as _;
mod cells;
mod engine;
mod external;
mod ibis;
mod liberty;
mod oracle;
mod sequential;
mod spec;

use crate::Result;
pub(super) use spec::Spec;
use std::{fs, path::Path};
use zams_cli::{
    json_envelope::Status,
    publish::{regular_output_path, write_atomic_synced},
};

const HELP: &str = "Usage: zams char --liberty SPEC.toml --out CELL.lib [OPTIONS]
       zams char --ibis SPEC.toml --out PAD.ibs [OPTIONS]
Characterize flat transistor cells. See docs/analyses.md for the TOML fields.
  --threads N              Independent point workers (default 1)
  --format text|json       Report status or a zams.char/1 envelope
  --audit                  Include raw measurements in the JSON report
  --cold                   Build every point from scratch
  --strict-external-check  Require a clean OpenSTA or ibischk5 validation";

#[derive(Default)]
struct Report {
    text: String,
    fallbacks: usize,
    audit: Vec<String>,
    warnings: Vec<String>,
    pin_charges: Vec<String>,
}

pub fn run(args: &[String]) -> Result<()> {
    if args == ["--help"] {
        writeln!(std::io::stdout(), "{HELP}")?;
        return Ok(());
    }
    let mut args = args.iter().map(String::as_str);
    let (mut input, mut out, mut threads, mut format) = (None, None, 1, "text");
    let (mut cold, mut audit, mut strict) = (false, false, false);
    let mut seen = std::collections::BTreeSet::new();
    while let Some(flag) = args.next() {
        if !seen.insert(flag) {
            return Err(format!("duplicate flag {flag}").into());
        }
        let mut value = || {
            args.next()
                .filter(|v| !v.starts_with("--"))
                .ok_or_else(|| format!("missing value for {flag}"))
        };
        match flag {
            "--liberty" | "--ibis" if input.is_none() => input = Some((flag == "--ibis", value()?)),
            "--out" => out = Some(value()?),
            "--threads" => threads = value()?.parse::<usize>()?,
            "--format" => format = value()?,
            "--cold" => cold = true,
            "--audit" => audit = true,
            "--strict-external-check" => strict = true,
            _ => return Err(format!("unexpected char option {flag}").into()),
        }
    }
    let (ibis, path) = input.ok_or("choose --liberty or --ibis")?;
    if !(1..=256).contains(&threads)
        || !matches!(format, "json" | "text")
        || audit && format != "json"
    {
        return Err(HELP.into());
    }
    let dest = regular_output_path(Path::new(out.ok_or("missing --out")?))?;
    let filename = dest
        .file_name()
        .and_then(|s| s.to_str())
        .ok_or("invalid output name")?;
    let source = fs::read_to_string(path)?;
    let result = (|| -> Result<_> {
        let mut spec = Spec::parse(&source, Path::new(path), ibis)?;
        spec.threads = threads;
        spec.cold = cold;
        spec.audit = audit;
        if dest == fs::canonicalize(path)?
            || spec
                .deck
                .as_ref()
                .is_some_and(|p| p.canonicalize().ok().as_ref() == Some(&dest))
        {
            return Err("output overwrites input".into());
        }
        let report = if ibis {
            ibis::generate(&spec, filename)?
        } else {
            liberty::generate(&spec)?
        };
        for warning in &report.warnings {
            let _ = writeln!(std::io::stderr(), "char: warning: {warning}");
        }
        let check = external::validate(&report.text, ibis, filename, strict)?;
        let payload = format!(
            r#"{{"energy_unit":"J","fallback_builds":{},"cold":{cold},"external_check":"{check}","warnings":[{}],"pin_charges":[{}],"measurements":[{}]}}"#,
            report.fallbacks,
            crate::quoted_list(&report.warnings),
            report.pin_charges.join(","),
            report.audit.join(",")
        );
        Ok((payload, report))
    })();
    let json = if format == "json" {
        let error;
        let (status, payload) = match &result {
            Ok((payload, _)) => (Status::Pass, payload),
            Err(e) => {
                error = format!(r#"{{"error":{}}}"#, crate::quoted(&e.to_string()));
                (Status::Error, &error)
            }
        };
        Some(crate::deterministic_report(
            "zams.char/1",
            "char",
            Some((path, source.as_bytes())),
            threads,
            status,
            payload,
        )?)
    } else {
        None
    };
    if let Ok((_, report)) = &result {
        write_atomic_synced(&dest, report.text.as_bytes())?;
    }
    if let Some(json) = json {
        writeln!(std::io::stdout(), "{json}")?;
    } else if let Ok((_, report)) = &result {
        writeln!(
            std::io::stdout(),
            "Wrote {} ({} fallback builds)",
            dest.display(),
            report.fallbacks
        )?;
    }
    result.map(|_| ())
}
