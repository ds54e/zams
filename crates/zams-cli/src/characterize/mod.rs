//! For a bare SPICE library, select a single `subckt` or list `subckts`.
//! Each optional corner writes `<stem>.<name>.lib` beside the --out path.
//! Paths are relative to the spec. Omit section to include a whole model
//! file, or omit both model and section for a self-contained netlist.
//!
//! ```toml
//! netlist = "cells.sp"
//! subckts = ["INVX4", "NAND4"]
//! [[corners]]
//! name = "SS"
//! vdd = 0.9
//! temp_c = 125
//! model = "models.sp"
//! section = "ss"
//! ```
use std::io::Write as _;
mod cells;
mod engine;
mod external;
mod extract;
mod ibis;
mod liberty;
mod lvf;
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
use std::path::{Path, PathBuf};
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
  --format text | --json   Report status as text or a zams.result/3 envelope
  --audit                  Include raw measurements in the JSON report
  --lvf                    Add MOS1 early/late delay and transition sigma tables
  --lvf-mc N               Also audit each LVF point with N SPICE draws (N >= 1000)
  --lvf-seed N             Seed for --lvf-mc (default 1)
  --lvf-avt A              Threshold Pelgrom coefficient in V um (default 0.003)
  --lvf-abeta A            Fractional beta coefficient in um (default 0.01)
  --lvf-rho R              Within-device Vth/beta correlation (default 0)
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
    inputs: std::collections::BTreeSet<PathBuf>,
    extracted: Vec<String>,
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

fn pin_charge(cell: &str, pin: &str, charge: f64) -> String {
    format!(r#"{{"cell":"{cell}","pin":"{pin}","charge":{charge:?}}}"#)
}

pub fn run(args: &[String]) -> Result<()> {
    if args == ["--help"] {
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        return Ok(());
    }
    let mut args = args.iter().map(String::as_str);
    let (mut input, mut out, mut threads, mut format) = (None, None, 1, "text");
    let (mut cold, mut audit, mut strict) = (false, false, false);
    let mut lvf = lvf::Run::default();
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
            "--lvf" => lvf.enabled = true,
            "--lvf-mc" => lvf.samples = Some(value()?.parse()?),
            "--lvf-seed" => lvf.seed = Some(value()?.parse()?),
            "--lvf-avt" => lvf.avt = Some(value()?.parse()?),
            "--lvf-abeta" => lvf.abeta = Some(value()?.parse()?),
            "--lvf-rho" => lvf.rho = Some(value()?.parse()?),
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
        if verify && (!spec.corners.is_empty() || !spec.subckts.is_empty()) {
            return Err("subckt extraction and [[corners]] require --liberty".into());
        }
        lvf.validate(mode, &spec)?;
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
                if zams_api::clean_canonicalize(p)? == dest {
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
        if dest == zams_api::clean_canonicalize(Path::new(path))?
            || spec
                .deck
                .as_ref()
                .is_some_and(|p| zams_api::clean_canonicalize(p).ok().as_ref() == Some(&dest))
        {
            return Err("output overwrites input".into());
        }
        if verify {
            let (text, ccs) = verify::check(&spec, views, &dest)?;
            return Ok((
                text.clone(),
                vec![(
                    dest.clone(),
                    Report {
                        text,
                        ccs: Some(ccs),
                        ..Default::default()
                    },
                )],
            ));
        }
        let options = Generation {
            ibis,
            strict,
            power: power_mode,
            json: format == "json",
        };
        let mut inputs =
            std::collections::BTreeSet::from([zams_api::clean_canonicalize(Path::new(path))?]);
        let mut files = vec![];
        let mut summaries = vec![];
        let corners = std::mem::take(&mut spec.corners);
        if corners.is_empty() {
            let (payload, report) =
                generate(&spec, &options, filename, point, &mut diagnostic, &mut lvf)?;
            if report.inputs.contains(&dest) {
                return Err(Exit::Input.error("output overwrites netlist input"));
            }
            return Ok((payload, vec![(dest.clone(), report)]));
        }
        let stem = filename.strip_suffix(".lib").unwrap_or(filename);
        for corner in corners {
            let file = format!("{stem}.{}.lib", corner.name);
            let output =
                regular_output_path(&dest.with_file_name(&file)).map_err(crate::outcome::output)?;
            spec.rails = [corner.vdd; 3];
            diagnostic = format!(r#""corner":"{}","#, corner.name);
            spec.corner = Some(corner);
            lvf.reset_audit();
            let (summary, mut report) =
                generate(&spec, &options, &file, None, &mut diagnostic, &mut lvf)?;
            inputs.append(&mut report.inputs);
            summaries.push(summary);
            files.push((output, report));
        }
        if files.iter().any(|(path, _)| inputs.contains(path)) {
            return Err(Exit::Input.error("corner output overwrites input"));
        }
        Ok((format!(r#"{{"corners":[{}]}}"#, summaries.join(",")), files))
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
                if let Some(detail) = e.downcast_ref::<crate::outcome::CodedError>() {
                    diagnostic.push_str(&format!(
                        r#""code":{},"object":{},"#,
                        crate::quoted(detail.code),
                        crate::quoted(&detail.object)
                    ));
                }
                error = format!(
                    r#"{{{field}{diagnostic}{}"error":{}}}"#,
                    lvf.json_field(),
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
    if let Ok((_, files)) = &result {
        publish(files).map_err(crate::outcome::output)?;
    }
    if let Some(json) = json {
        writeln!(crate::outcome::stdout(), "{json}")?;
    } else if let Ok((_, files)) = &result {
        for (file, report) in files {
            if let Some(ccs) = report.ccs {
                writeln!(
                    crate::outcome::stdout(),
                    "PASS ccs: {ccs} (nominal rail)\nWrote {}",
                    file.display()
                )?;
            } else {
                writeln!(
                    crate::outcome::stdout(),
                    "Wrote {} ({} fallback builds)",
                    file.display(),
                    report.fallbacks
                )?;
            }
        }
    } else if verify {
        let _ = writeln!(std::io::stderr(), "ccs: ERROR");
    }
    result.map(|_| ())
}

struct Generation {
    ibis: bool,
    strict: bool,
    power: power::PowerMode,
    json: bool,
}

fn generate(
    spec: &Spec,
    options: &Generation,
    filename: &str,
    point: Option<external::Context>,
    diagnostic: &mut String,
    lvf: &mut lvf::Run,
) -> Result<(String, Report)> {
    let Generation {
        ibis,
        strict,
        power,
        json,
    } = *options;
    let mut report = if ibis {
        ibis::generate(spec, filename)?
    } else {
        crate::outcome::phase(crate::Exit::Exec);
        liberty::generate_with_options(spec, power, lvf)?
    };
    for warning in &report.warnings {
        let _ = writeln!(std::io::stderr(), "char: warning: {warning}");
    }
    let check = match external::validate(&report.text, ibis, filename, strict || point.is_some()) {
        Ok(tool) => tool,
        Err(e) if crate::outcome::classify(e.as_ref()) == Exit::Inconclusive => {
            report.checks.check(Exit::Inconclusive, e.to_string());
            "NOT_CHECKED"
        }
        Err(e) => return Err(e),
    };
    if let Some(m) = &spec.mac {
        if check != "NOT_CHECKED" {
            external::recompute(spec, m, &mut report, check, point)?;
        }
    }
    if report.checks.exit != Exit::Ok {
        diagnostic.push_str(&format!(
            r#""measurements":[{}],"sta":[{}],"hidden":[{}],"external_check":"{check}","#,
            report.audit.join(","),
            report.sta.join(","),
            report.hidden.join(",")
        ));
        return Err(report.checks.exit.error(report.checks.messages.join(", ")));
    }

    let cold = spec.cold;
    let mut extra = String::new();
    if let Some(c) = &spec.corner {
        let model = c
            .model
            .as_ref()
            .map_or_else(|| "null".into(), |p| crate::quoted(&p.to_string_lossy()));
        let section = c
            .section
            .as_deref()
            .map_or_else(|| "null".into(), crate::quoted);
        extra = format!(
            r#""name":"{}","vdd":{},"temp_c":{},"model":{model},"section":{section},"artifact":{},"timing_points":{},"max_delay_ps":{},"#,
            c.name,
            c.vdd,
            c.temp_c,
            crate::quoted(filename),
            report.grid.len(),
            crate::json_number(report.grid.iter().map(|t| t.delay).reduce(f64::max))
        );
    }
    if !report.extracted.is_empty() {
        extra.push_str(&format!(r#""extracted":[{}],"#, report.extracted.join(",")));
    }
    extra.push_str(&lvf.json_field());
    if power != power::PowerMode::Legacy && json {
        extra.push_str(&report.balance.fields(&report.text));
    }
    let payload = format!(
        r#"{{{extra}"energy_unit":"J","fallback_builds":{},"cold":{cold},"external_check":"{check}","warnings":[{}],"sta":[{}],"hidden":[{}],"pin_charges":[{}],"measurements":[{}]}}"#,
        report.fallbacks,
        crate::quoted_list(&report.warnings),
        report.sta.join(","),
        report.hidden.join(","),
        report.pin_charges.join(","),
        report.audit.join(",")
    );
    Ok((payload, report))
}

// Verify every corner before publishing the first. The shared batch writer
// rolls back earlier renames if a later destination cannot be committed.
fn publish(files: &[(PathBuf, Report)]) -> Result<()> {
    if let [(path, report)] = files {
        write_atomic_synced(path, report.text.as_bytes())?;
    } else {
        let mut staged = Vec::new();
        for (path, report) in files {
            let mut out = crate::wave::raw::Destination::new(path.clone())?;
            out.file.write_all(report.text.as_bytes())?;
            staged.push((path.clone(), out));
        }
        crate::batch_plan::publish_staged(staged, |path| {
            if regular_output_path(path)? != path {
                return Err("corner output path changed".into());
            }
            Ok(())
        })?;
    }
    for (path, _) in files {
        crate::outcome::artifact(path, path, true)?;
    }
    Ok(())
}
