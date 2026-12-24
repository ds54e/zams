use std::io::Write as _;
mod cells;
mod engine;
mod external;
mod ibis;
mod liberty;
mod oracle;
mod sequential;
mod spec;
mod spice;
mod sv;
mod verify;

use crate::Result;
pub(super) use oracle::segment_crossing;
pub(super) use spec::Spec;
use std::{fs, path::Path};
use zams_cli::{
    json_envelope::Status,
    publish::{regular_output_path, write_atomic_synced},
};

const HELP: &str = "Usage: zams char --liberty SPEC.toml --out CELL.lib [OPTIONS]
       zams char --ibis SPEC.toml --out PAD.ibs [OPTIONS]
       zams char --verify-views SPEC.toml --out REPORT.json [OPTIONS]
Characterize flat transistor cells. See docs/analyses.md for the TOML fields.
  --tick 10fs              SV crossing resolution for --verify-views (fixed at 10 fs)
  --views DIR              Save verified views in a new directory or check an existing set
  --threads N              Independent point workers (default 1)
  --format text|json       Report status or a zams.char/1 envelope
  --audit                  Include raw measurements in the JSON report
  --cold                   Build every point from scratch
  --strict-external-check  Require a clean OpenSTA or ibischk5 validation";

#[derive(Default)]
struct Report {
    text: String,
    grid: Vec<verify::Timing>,
    ccs: Option<&'static str>,
    fallbacks: usize,
    audit: Vec<String>,
    warnings: Vec<String>,
    pin_charges: Vec<String>,
}

pub fn run(args: &[String]) -> Result<()> {
    if args == ["--help"] {
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        return Ok(());
    }
    let mut args = args.iter().map(String::as_str);
    let (mut input, mut out, mut threads, mut format) = (None, None, 1, "text");
    let (mut cold, mut audit, mut strict) = (false, false, false);
    let mut views = None;
    let mut tick = None;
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
            "--liberty" | "--ibis" | "--verify-views" if input.is_none() => {
                input = Some((flag, value()?))
            }
            "--tick" => tick = Some(value()?),
            "--views" => views = Some(Path::new(value()?)),
            "--out" => out = Some(value()?),
            "--threads" => threads = value()?.parse::<usize>()?,
            "--format" => format = value()?,
            "--cold" => cold = true,
            "--audit" => audit = true,
            "--strict-external-check" => strict = true,
            _ => return Err(format!("unexpected char option {flag}").into()),
        }
    }
    let (mode, path) = input.ok_or("choose --liberty, --ibis or --verify-views")?;
    let ibis = mode == "--ibis";
    let verify = mode == "--verify-views";
    if !(1..=256).contains(&threads)
        || !matches!(format, "json" | "text")
        || audit && (format != "json" || verify)
        || views.is_some() && !verify
        || tick.is_some_and(|t| !verify || t != "10fs")
    {
        return Err(HELP.into());
    }
    let dest = regular_output_path(Path::new(out.ok_or("missing --out")?))
        .map_err(crate::outcome::output)?;
    let filename = dest
        .file_name()
        .and_then(|s| s.to_str())
        .ok_or("invalid output name")?;
    crate::outcome::phase(crate::Exit::Input);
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
        if verify {
            let (text, ccs) = verify::check(&spec, views, &dest)?;
            return Ok((
                text.clone(),
                Report {
                    text,
                    ccs: Some(ccs),
                    ..Default::default()
                },
            ));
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
                let field = if verify {
                    r#""ccs":"ERROR","timing_met":null,"#
                } else {
                    ""
                };
                error = format!(r#"{{{field}"error":{}}}"#, crate::quoted(&e.to_string()));
                let status = if !verify {
                    Status::Error
                } else if e.is::<std::io::Error>() {
                    Status::Inconclusive
                } else {
                    Status::Fail
                };
                (status, &error)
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
        write_atomic_synced(&dest, report.text.as_bytes()).map_err(crate::outcome::output)?;
        crate::outcome::artifact(&dest, &dest, true).map_err(crate::outcome::output)?;
    }
    if let Some(json) = json {
        writeln!(crate::outcome::stdout(), "{json}")?;
    } else if let Ok((_, report)) = &result {
        if let Some(ccs) = report.ccs {
            writeln!(
                crate::outcome::stdout(),
                "PASS ccs: {ccs} (nominal rail)\nWrote {}",
                dest.display()
            )?;
        } else {
            writeln!(
                crate::outcome::stdout(),
                "Wrote {} ({} fallback builds)",
                dest.display(),
                report.fallbacks
            )?;
        }
    } else if verify {
        let _ = writeln!(std::io::stderr(), "ccs: ERROR");
    }
    result.map(|_| ())
}
