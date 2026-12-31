use super::{report::Report, scan, LoadedDeck, Result};
use crate::{
    inventory::{self, Law, Part},
    json_number as n,
    outcome::{self, Located},
    quoted as q,
};
use std::{io::Write, path::Path};
use zams_solve::{Circuit, Residual, RowId};

// The loader opens each image to hash it. Reject non-regular inputs before
// that open can wait for a FIFO writer, and keep the path on read errors.
// The normal loader still verifies receipts and probes each descriptor.
fn check_libraries(args: &[String]) -> Result<()> {
    for pair in args.windows(2).filter(|pair| pair[0] == "--osdi") {
        let value = &pair[1];
        if value.starts_with("--") || crate::osdi_paths(value).any(str::is_empty) {
            // Leave malformed operands to the option parser.
            return Ok(());
        }
        for file in crate::osdi_paths(value) {
            crate::source_text::open_input_file(Path::new(file))
                .map_err(|e| outcome::input(format!("OSDI library {e}")))?;
        }
    }
    Ok(())
}

pub(super) fn run(mut args: Vec<String>) -> Result<()> {
    args.push("--live".into());
    let mut report = Report::default();
    report.enabled = true;
    report.doctor = true;
    let result = check_libraries(&args).and_then(|()| super::execute(args, &mut report));
    outcome::field("converged", result.is_ok().to_string());
    if !outcome::json() && result.is_ok() {
        writeln!(outcome::stdout(), "Solve converged.")?;
    }
    result.map_err(|e| {
        if outcome::classify(e.as_ref()) != crate::Exit::Exec {
            return e;
        }
        // Live replay enters the execution phase before model binding.
        // Preserve loader diagnostics even for paths containing "osdi[".
        let message = e.to_string();
        let cause = message
            .strip_prefix("DC solve at ")
            .and_then(|s| s.split_once(": "))
            .map_or(message.as_str(), |(_, cause)| cause);
        if e.is::<crate::native::LoadError>()
            || e.is::<std::io::Error>() && cause.contains(".osdi: ")
            || cause.starts_with("osdi_probe_failed ")
            || cause.starts_with("OSDI library ")
            || cause.starts_with("cannot verify OSDI ")
            || cause.starts_with("cannot verify SHA-256 for ")
            || cause.starts_with("OSDI SHA-256 mismatch for ")
            || cause.starts_with("PDK SHA-256 mismatch for ")
            || cause.starts_with("MODEL_UNAVAILABLE: ")
            || cause.contains(": duplicate .model ")
        {
            return outcome::input(e);
        }
        if message.split("osdi[").skip(1).any(|s| {
            s.split_once("].")
                .is_some_and(|(index, _)| index.parse::<usize>().is_ok())
        }) {
            return outcome::execution("Native device solve failed. See the located diagnostics.");
        }
        e
    })
}
fn location(p: &Part) -> String {
    let file = p
        .loc
        .map_or("null".into(), |s| q(&s.file.to_string_lossy()));
    let line = p.loc.map_or("null".into(), |s| s.line.to_string());
    format!(r#""name":{},"file":{file},"line":{line}"#, q(p.name))
}
fn array(items: Vec<String>) -> String {
    format!("[{}]", items.join(","))
}

fn row_name(r: &Residual, parts: &[Part]) -> (String, &'static str) {
    match &r.row {
        RowId::Node(name) => (name.clone(), "kcl"),
        RowId::Branch(name) => (name.clone(), "kvl"),
        RowId::OsdiInternal { instance, local } => {
            let name = parts
                .iter()
                .find(|p| p.osdi() == Some(*instance))
                .map_or("native", |p| p.name);
            (format!("{name}.{local}"), "internal")
        }
        RowId::Storage(i) => (format!("storage[{i}]"), "storage"),
    }
}

pub(super) fn publish(deck: &LoadedDeck, c: Option<&Circuit>, err: Option<String>) -> Result<()> {
    let mut trace = c.map(Circuit::convergence_trace).unwrap_or_default();
    let parts = inventory::parts(deck, c, std::iter::empty());
    let describe = |r: &Residual| {
        let (name, kind) = row_name(r, &parts);
        format!(
            r#""kind":"{kind}","node":{},"residual":{},"unit":"{}","ratio":{}"#,
            q(&name),
            n(Some(r.residual)),
            if r.voltage { "V" } else { "A" },
            n(Some(r.ratio))
        )
    };
    let mut attempts = vec![];
    for a in &trace.attempts {
        let worst = a
            .worst
            .as_ref()
            .map_or("null".into(), |r| format!("{{{}}}", describe(r)));
        let status = if a.success { "converged" } else { "failed" };
        let lane = a.lane.map_or("null".into(), |v| v.to_string());
        attempts.push(format!(r#"{{"stage":"{}","lane":{lane},"seed_variant":{},"reached":{},"iterations":{},"outcome":"{status}","worst":{worst}}}"#,a.stage,a.seed_variant,n(a.reached),a.iterations));
        if !outcome::json() {
            writeln!(
                outcome::stdout(),
                "{} lane {lane} {status} in {} iterations",
                a.stage,
                a.iterations
            )?;
        }
    }
    outcome::field("recovery", array(attempts));
    let mut rows = vec![];
    let mut breaks = vec![];
    let mut causes = vec![];
    if err.is_none() {
        trace.residuals.clear();
    }
    let message = err.as_deref().unwrap_or("").to_ascii_lowercase();
    let t = trace.time;
    let tran = deck.tran.is_some();
    let samples = c
        .filter(|_| !trace.residuals.is_empty())
        .map(|c| inventory::sample(&parts, c, &trace.x, t, tran))
        .unwrap_or_default();
    let mut suspects = vec![];
    for (rank, r) in trace.residuals.iter().enumerate() {
        let mut devices = vec![];
        for (i, (p, sample)) in parts.iter().zip(&samples).enumerate() {
            let current = match &r.row {
                RowId::Node(node) => {
                    let Some(pin) = p.pins.iter().position(|v| v == node) else {
                        continue;
                    };
                    sample.node_current(p, pin)
                }
                RowId::Branch(name) if name == p.name => sample.currents.first().copied(),
                RowId::OsdiInternal { instance, .. } if p.osdi() == Some(*instance) => {
                    sample.currents.first().copied()
                }
                _ => continue,
            };
            devices.push((i, current.filter(|v| v.is_finite())));
        }
        // Stable ties retain elaboration order, including unknown currents.
        devices.sort_by(|a, b| b.1.unwrap_or(0.).abs().total_cmp(&a.1.unwrap_or(0.).abs()));
        let devices = devices
            .into_iter()
            .enumerate()
            .map(|(order, (i, current))| {
                let p = &parts[i];
                suspects.push((rank * 10 + order, i));
                // Trace a failed ammeter law to the active load it senses.
                if p.kind == 'v'
                    && p.value == Some(0.)
                    && p.pins.len() == 2
                    && !p.pins.contains(&"0")
                {
                    for (j, load) in parts.iter().enumerate() {
                        if matches!(load.kind, 'm' | 'q' | 'd')
                            && load.pins.iter().any(|pin| p.pins.contains(pin))
                        {
                            suspects.push((rank * 10 + 1, j));
                        }
                    }
                }
                format!(r#"{{{},"current":{}}}"#, location(p), n(current))
            })
            .collect();
        rows.push(format!(
            r#"{{"rank":{},{}, "devices":{}}}"#,
            rank + 1,
            describe(r),
            array(devices)
        ));
    }
    if err.is_some() {
        let floating = [
            "no dc path to ground at ",
            "floating or weakly grounded at ",
        ]
        .iter()
        .filter_map(|s| message.split_once(s))
        .flat_map(|(_, tail)| {
            tail.split_once(';')
                .map_or(tail, |(nodes, _)| nodes)
                .split(", ")
        })
        .collect::<Vec<_>>();
        for (i, p) in parts.iter().enumerate() {
            if message.contains(&format!(": {}:", p.name))
                || message.contains(&format!("* {} [row", p.name))
                || message.contains(&format!("i({}) at", p.name))
                || p.kind == 's' && message.contains("switch iteration")
            {
                suspects.push((0, i));
            }
            if p.pins.iter().any(|pin| floating.contains(pin)) {
                suspects.push((if matches!(p.kind, 'c' | 'r') { 4 } else { 1 }, i));
            }
            let Some(law) = p.law.and_then(|law| Law::bind(law, c, &trace.x)) else {
                continue;
            };
            if !law.expr.value(&law.bias, t).is_finite() {
                suspects.push((0, i));
            }
            for b in scan::scan(&law, t, deck.tran.map_or(0., |(_, stop)| stop)) {
                breaks.push(format!(r#"{{{},"kind":"{}","control":{},"threshold":{},"left":{},"right":{},"jump":{}}}"#,location(p),b.kind,q(&b.control),n(Some(b.threshold)),n(Some(b.left)),n(Some(b.right)),n(Some((b.right-b.left).abs()))));
                if !outcome::json() {
                    writeln!(
                        outcome::stdout(),
                        "{} {} at {} = {} (left {}, right {})",
                        p.name,
                        b.kind,
                        b.control,
                        b.threshold,
                        b.left,
                        b.right
                    )?;
                }
                // A source can drive a law out of its domain even when its
                // own KVL row is within tolerance. Trace that control directly.
                if b.at_bias && b.kind == "domain_error" {
                    suspects.push((0, i));
                    for (j, driver) in parts.iter().enumerate() {
                        if let ('v', [p, n]) = (driver.kind, driver.pins.as_slice()) {
                            if Law::voltage_control(p, n) == b.control {
                                suspects.push((1, j));
                            }
                        }
                    }
                }
                if b.kind != "slope_break" {
                    suspects.push((8, i));
                }
            }
        }
        suspects.sort_by_key(|s| s.0);
        let mut seen = std::collections::BTreeSet::new();
        for (_, i) in suspects {
            let p = &parts[i];
            if !seen.insert(p.name) {
                continue;
            }
            let rank = causes.len() + 1;
            causes.push(format!(r#"{{"rank":{rank},{}}}"#, location(p)));
            let msg = format!("Rank {rank} — check {} at t={t:e} s", p.name);
            outcome::report().diagnostic_at(
                "CONVERGENCE",
                "error",
                Located::new(p.loc, p.name, Some(t)),
                &msg,
            );
            if !outcome::json() {
                writeln!(
                    outcome::stdout(),
                    "{msg} {}",
                    crate::front::located_at(p.loc, "")
                )?;
            }
            if rank == 5 {
                break;
            }
        }
        if !outcome::json() {
            for (i, r) in trace.residuals.iter().enumerate() {
                writeln!(
                    outcome::stdout(),
                    "Residual {}  {}  {:.6e} {}  |r|/tol = {:.6e}",
                    i + 1,
                    row_name(r, &parts).0,
                    r.residual,
                    if r.voltage { "V" } else { "A" },
                    r.ratio
                )?;
            }
        }
    }
    outcome::field("causes", array(causes));
    outcome::field("residuals", array(rows));
    outcome::field("discontinuities", array(breaks));
    Ok(())
}
