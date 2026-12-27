use std::io::Write as _;
mod cells;
mod engine;
mod external;
mod ibis;
mod liberty;
mod macro_cell;
mod oracle;
mod power;
mod sequential;
mod spec;
mod spice;
mod sv;
mod verify;

use crate::{Exit, Result};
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
  --power                  Use VDD-only leakage and full-swing internal energy for --liberty
                           Set vdd in the cell spec. Subtract C*VDD^2 on output rise only
  --power-unit 1nW|1uW     Leakage unit with --power (default 1nW, internal energy in pJ)
  --cold                   Build every point from scratch
  --sta-context FILE       Check macro slew, load and arrival from OpenSTA JSON
  --strict-external-check  Require a clean OpenSTA or ibischk5 validation";

#[derive(Default)]
struct Checks {
    exit: Exit,
    messages: Vec<String>,
}
impl Checks {
    fn check(&mut self, code: Exit, message: String) {
        self.exit = self.exit.merge(code);
        self.messages.push(message)
    }
    fn limit(&mut self, max: Option<f64>, value: f64, radius: f64, label: &str) {
        if let Some(limit) = max {
            if value + radius > limit {
                self.check(
                    if value - radius > limit {
                        Exit::Fail
                    } else {
                        Exit::Inconclusive
                    },
                    format!("{label} {value:e} +/- {radius:e} exceeds {limit:e}"),
                );
            }
        }
    }
}
#[derive(Default)]
struct Report {
    checks: Checks,
    balance: power::Balance,
    models: Vec<macro_cell::Model>,
    leakage: Vec<f64>,
    sta: Vec<String>,
    text: String,
    grid: Vec<verify::Timing>,
    ccs: Option<&'static str>,
    fallbacks: usize,
    audit: Vec<String>,
    hidden: Vec<String>,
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
    let (mut power, mut power_unit) = (false, None);
    let mut context = None;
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
            "--sta-context" => context = Some(Path::new(value()?)),
            "--views" => views = Some(Path::new(value()?)),
            "--out" => out = Some(value()?),
            "--threads" => threads = value()?.parse::<usize>()?,
            "--format" => format = value()?,
            "--cold" => cold = true,
            "--audit" => audit = true,
            "--power" => power = true,
            "--power-unit" => power_unit = Some(value()?),
            "--strict-external-check" => strict = true,
            _ => return Err(format!("unexpected char option {flag}").into()),
        }
    }
    let (mode, path) = input.ok_or("choose --liberty, --ibis or --verify-views")?;
    let ibis = mode == "--ibis";
    let verify = mode == "--verify-views";
    if power && mode != "--liberty" {
        return Err("--power requires --liberty".into());
    }
    if power_unit.is_some() && !power {
        return Err("--power-unit requires --power".into());
    }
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
    let source =
        crate::source_text::read_input_text(Path::new(path), crate::source_text::MAX_CONFIG_BYTES)?;
    let mut diagnostic = String::new();
    let result = (|| -> Result<_> {
        let mut spec = Spec::parse(&source, Path::new(path), ibis)?;
        let power_mode = if power {
            power::PowerMode::rail(&spec, &source, power_unit)?
        } else {
            power::PowerMode::Legacy
        };
        if (spec.mac.is_some() && verify) || context.is_some() && spec.mac.is_none() {
            return Err("macro and STA context require --liberty [macro]".into());
        }
        let point = context
            .map(|p| -> Result<_> {
                if p.canonicalize()? == dest {
                    return Err("output overwrites context".into());
                }
                external::Context::parse(
                    &crate::source_text::read_input_text(p, crate::source_text::MAX_CONFIG_BYTES)?,
                    &spec,
                )
            })
            .transpose()?;
        if spec.min_slack.is_some() && point.as_ref().and_then(|p| p.required).is_none() {
            return Err("min_slack_ps requires STA required_ps".into());
        }
        if spec.mac.is_some() {
            spec.slews.sort_by(f64::total_cmp);
            spec.loads.sort_by(f64::total_cmp);
        }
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
        let mut report = if ibis {
            ibis::generate(&spec, filename)?
        } else {
            crate::outcome::phase(crate::Exit::Exec);
            liberty::generate_with_power(&spec, power_mode)?
        };
        for warning in &report.warnings {
            let _ = writeln!(std::io::stderr(), "char: warning: {warning}");
        }
        let check =
            match external::validate(&report.text, ibis, filename, strict || point.is_some()) {
                Ok(tool) => tool,
                Err(e) if crate::outcome::classify(e.as_ref()) == Exit::Inconclusive => {
                    report.checks.check(Exit::Inconclusive, e.to_string());
                    "NOT_CHECKED"
                }
                Err(e) => return Err(e),
            };
        if let Some(m) = &spec.mac {
            if check != "NOT_CHECKED" {
                external::recompute(&spec, m, &mut report, check, point)?;
            }
        }
        if report.checks.exit != Exit::Ok {
            diagnostic = format!(
                r#""measurements":[{}],"sta":[{}],"hidden":[{}],"external_check":"{check}","#,
                report.audit.join(","),
                report.sta.join(","),
                report.hidden.join(",")
            );
            return Err(report.checks.exit.error(report.checks.messages.join(", ")));
        }

        let power_fields = if power && format == "json" {
            report.balance.fields(&report.text)
        } else {
            String::new()
        };
        let payload = format!(
            r#"{{"energy_unit":"J",{power_fields}"fallback_builds":{},"cold":{cold},"external_check":"{check}","warnings":[{}],"sta":[{}],"hidden":[{}],"pin_charges":[{}],"measurements":[{}]}}"#,
            report.fallbacks,
            crate::quoted_list(&report.warnings),
            report.sta.join(","),
            report.hidden.join(","),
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
                error = format!(
                    r#"{{{field}{diagnostic}"error":{}}}"#,
                    crate::quoted(&e.to_string())
                );
                let status = if !verify {
                    match crate::outcome::classify(e.as_ref()) {
                        Exit::Inconclusive => Status::Inconclusive,
                        Exit::Fail => Status::Fail,
                        _ => Status::Error,
                    }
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
