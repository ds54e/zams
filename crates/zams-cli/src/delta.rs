#[path = "delta_sens.rs"]
mod delta_sens;

use crate::{
    analysis::Table,
    cards::{self, Cards, SaveSet},
    deck::Probe,
    json_number, outcome, quoted, quoted_list, Exit, Result,
};
use std::{collections::BTreeMap, io::Write, path::Path};
use zams_solve::delta_netlist::{
    run_netlist_delta, DeltaConfig, DeltaFallbackReason, NetlistDeltaRun, NetlistTrajectory,
};

const HELP: &str = "Usage: zams delta <base_deck> <edited_deck> [--threads auto|N] [--json]
       zams delta <base_deck> <edited_deck> --sens --probe EXPR [--freq HZ] [--threads auto|N] [--json]
       zams delta <deck> --pex-sens --probe EXPR --freq HZ [--pex-tag SPEC]... [--threads auto|N] [--json]
Re-simulate a SPICE transient after an ECO. Verify reused partitions on
the edited deck or run a full solve and report the fallback reason.
  --sens            Rank scalar R, C, L, E and G sensitivities in the edited
                    deck by absolute impact. Keep topology and V/I drives fixed.
                    Report Woodbury rank, fallback reason and derivatives of
                    real and imaginary voltage, gain in dB and phase in radians.
  --pex-sens        Rank extracted RC on a V/I, MOS1 or diode driver. Report
                    net and directed coupling-pair budgets for AC magnitude.
  --pex-tag SPEC    ELEMENT,NET,LAYER[,AGGRESSOR] for one R or C. Repeat to
                    select the mesh. Unlisted RC stays in the driver. Without
                    tags, use all RC and the first non-ground node before ':'
                    as net. The second node of a floating C is the aggressor.
  --probe EXPR      Sensitivity output v(node) or v(node,ref).
  --freq HZ         Positive frequency using deck AC phasors (AC 1 for unit
                    drive). Omit for signed DC voltage with --sens.
                    Impact is nominal times d(voltage or AC magnitude)/dp.
  --threads auto|N  Residual or adjoint workers (1 through 256, default 1).
  --json            Emit waveform preview, endpoints and digest for transient
                    or the full sensitivity ranking and solve details.";

pub fn run(args: &[String], mut out: impl Write) -> Result<()> {
    if matches!(args, [flag] if crate::help::is_help(flag)) {
        writeln!(out, "{HELP}")?;
        return Ok(());
    }
    // Keep single-run provenance independent of the worker budget. The
    // shared argument parser already handles --json.
    if outcome::json() {
        outcome::report().threads = Some(1);
    }
    if args
        .iter()
        .any(|arg| matches!(arg.as_str(), "--sens" | "--pex-sens"))
    {
        return delta_sens::run(args, &mut out);
    }
    let (base, edited, cfg) = parse(args)?;
    outcome::phase(Exit::Input);
    let (base, _) = load(base)?;
    let (edited, saves) = load(edited)?;
    let run = run_netlist_delta(&base, &edited, None, cfg).map_err(outcome::transient_error)?;
    let waves = probes(&edited, saves, &run.trajectory)?;
    outcome::phase(Exit::Output);
    report(&mut out, &run, &waves)
}

fn parse(args: &[String]) -> Result<(&Path, &Path, DeltaConfig)> {
    let mut args = args.iter().map(String::as_str);
    let mut paths = Vec::new();
    let mut workers = None;
    while let Some(arg) = args.next() {
        match arg {
            "--threads" if workers.is_some() => return Err(Exit::Usage.error("repeated --threads")),
            "--threads" => {
                let value = args
                    .next()
                    .ok_or_else(|| Exit::Usage.error("missing --threads value"))?;
                workers = Some(crate::analysis::worker_count(arg, value)?);
            }
            flag if flag.starts_with('-') => {
                return Err(Exit::Usage.error(format!("unknown option {flag}")));
            }
            path => paths.push(Path::new(path)),
        }
    }
    let [base, edited] = paths.as_slice() else {
        return Err(Exit::Usage.error("zams delta requires a base deck and an edited deck"));
    };
    for path in &paths {
        if !path.is_file() {
            return Err(Exit::Input.error(format!("expected a SPICE file at {}", path.display())));
        }
    }
    let mut cfg = DeltaConfig::default();
    if let Some(workers) = workers {
        cfg.workers = workers;
    }
    Ok((base, edited, cfg))
}

// The CLI reader resolves includes and separates output requests from circuit
// cards. The netlist solver expects a title followed by the folded SPICE cards.
fn load(path: &Path) -> Result<(String, SaveSet)> {
    let mut cards = Cards::load_for_analysis(path, false, Some("tran"), false, None)?;
    if cards.rows.is_some() {
        return Err(outcome::input(
            "delta requires a single SPICE analysis point",
        ));
    }
    cards.prepare_spice_study("delta")?;
    let lines = &cards.lines;
    // The CLI has already lowered control options and analyses into cards.
    // Select the same transient as sim before discarding its ordering markers.
    let runs = cards::take_control_runs(lines.iter().enumerate().filter_map(|(i, line)| {
        let command = if line.text.eq_ignore_ascii_case(cards::RUN) {
            cards::RUN
        } else if cards::split(&line.text).0.eq_ignore_ascii_case(".tran") {
            ".tran"
        } else {
            return None;
        };
        let site = line.source.as_ref()?;
        cards
            .control_sites
            .contains(&(site.file.clone(), site.line))
            .then_some((i, command))
    }));
    if runs.len() > 1 || cards.control.present && cards.defer_controls {
        return Err(outcome::input(
            "delta requires a single unconditional .control transient",
        ));
    }
    let keep = (!runs.is_empty())
        .then(|| cards::control_mask(lines.iter().map(|line| line.text.as_str()), &runs, 0));
    let mut text = cards.title.clone();
    for (i, line) in lines.iter().enumerate() {
        // A .control marker would switch the netlist reader into command
        // mode and swallow the following .temp, .option and .tran cards.
        let (cmd, _) = cards::split(&line.text);
        if cmd.eq_ignore_ascii_case(".control")
            || keep.as_ref().is_some_and(|mask| !mask[i])
            || cmd.eq_ignore_ascii_case(".meas")
            || cmd.eq_ignore_ascii_case(".measure")
        {
            continue;
        }
        text.push('\n');
        text.push_str(&line.text);
    }
    Ok((text, cards.saves_for("tran")))
}

struct Wave<'a> {
    label: String,
    positive: Option<&'a [f64]>,
    negative: Option<&'a [f64]>,
}

impl Wave<'_> {
    fn sample(&self, i: usize) -> f64 {
        self.positive.map_or(0., |p| p[i]) - self.negative.map_or(0., |n| n[i])
    }
}

fn probes<'a>(edited: &str, saves: SaveSet, trace: &'a NetlistTrajectory) -> Result<Vec<Wave<'a>>> {
    let all = saves.labels.is_empty() || saves.has_wildcards();
    let mut waves = Vec::new();
    let voltage = |name: &str| match name {
        "0" | "gnd" => Ok(None),
        _ => trace
            .voltage(name)
            .map(Some)
            .ok_or_else(|| outcome::input(format!("unknown node {name}"))),
    };
    for label in saves.labels {
        let (probe, reference) = Probe::parse_pair(&label)?;
        let positive = match probe {
            Probe::Voltage(name) => voltage(&name)?,
            Probe::Current(name) => Some(
                trace
                    .branch_current(&name)
                    .ok_or_else(|| outcome::input(format!("unknown branch {name}")))?,
            ),
            Probe::Device(_) => {
                return Err(outcome::input(format!("unsupported delta probe {label}")))
            }
        };
        let negative = reference.as_deref().map_or(Ok(None), voltage)?;
        waves.push(Wave {
            label,
            positive,
            negative,
        });
    }
    if all {
        // The trajectory supports lookup by name. Enumerate the elaborated
        // terminals only when all signals are needed, keeping canonical names.
        let deck = zams_solve::SpiceTemplate::from_nominal_stream(
            edited.lines().skip(1).map(|line| (line, None)),
        )?
        .point(0)?;
        let mut defaults = BTreeMap::new();
        for element in deck.elements() {
            for node in &element.nodes {
                if let Some(v) = trace.voltage(node) {
                    defaults.insert(format!("v({node})"), v);
                }
            }
            if let Some(i) = trace.branch_current(&element.name) {
                defaults.insert(format!("i({})", element.name), i);
            }
        }
        for (label, values) in defaults {
            if !saves.origins.contains_key(&label) {
                waves.push(Wave {
                    label,
                    positive: Some(values),
                    negative: None,
                });
            }
        }
    }
    Ok(waves)
}

fn report(out: &mut impl Write, run: &NetlistDeltaRun, waves: &[Wave<'_>]) -> Result<()> {
    let times = run.trajectory.times();
    let last = times.len() - 1;
    let cold_steps = run.trajectory.cold_block_steps();
    let reused = run.reused_blocks.len();
    // A cold fallback recomputes every edited partition, even for an IC-only change.
    let dirty = cold_steps / last - reused;
    let mode = if run.fallback_reason.is_some() {
        "cold_fallback"
    } else {
        "incremental"
    };
    let digest = run.trajectory.trajectory_sha256();
    let cert = run.certificate;
    let reason = run.fallback_reason.map(|reason| match reason {
        DeltaFallbackReason::AnalysisChanged => "analysis_changed",
        DeltaFallbackReason::TopologyIncompatible => "topology_incompatible",
        DeltaFallbackReason::CacheMismatch => "cache_mismatch",
        DeltaFallbackReason::GlobalDriveChanged => "global_drive_changed",
        DeltaFallbackReason::Feedback => "feedback",
        DeltaFallbackReason::BlockSolve => "block_solve",
        DeltaFallbackReason::Verification => "verification",
    });
    if !outcome::json() {
        writeln!(
            out,
            "mode={mode} dirty_partitions={dirty} reused_partitions={reused} certified={}",
            cert.is_some()
        )?;
        if let Some(c) = cert {
            writeln!(
                out,
                "max_diff={:e} V (cut) max_kcl_a={:e} max_kvl_v={:e}",
                c.max_port_error_v, c.max_kcl_a, c.max_kvl_v
            )?;
        } else if let Some(reason) = reason {
            writeln!(
                out,
                "fallback_reason={reason} {}",
                run.fallback_detail.as_deref().unwrap_or_default()
            )?;
        }
        writeln!(out, "samples={} tstop_s={:e}", times.len(), times[last])?;
        for wave in waves {
            writeln!(out, "{}={:e}", wave.label, wave.sample(last))?;
        }
        writeln!(out, "trajectory_sha256={digest}")?;
        return Ok(());
    }
    outcome::field("mode", quoted(mode));
    outcome::field("dirty_partitions", dirty.to_string());
    outcome::field("reused_partitions", reused.to_string());
    outcome::field("block_steps", run.block_steps.to_string());
    outcome::field("cold_block_steps", cold_steps.to_string());
    outcome::field("topology_changed", run.diff.topology_changed.to_string());
    outcome::field("analysis_changed", run.diff.analysis_changed.to_string());
    for (name, blocks) in [
        ("changed_blocks", &run.diff.changed_blocks),
        ("added_or_removed_blocks", &run.diff.added_or_removed_blocks),
        ("affected_cone", &run.diff.affected_cone),
        ("reused_blocks", &run.reused_blocks),
    ] {
        outcome::field(name, format!("[{}]", quoted_list(blocks)));
    }
    outcome::field("fallback_reason", reason.map_or("null".into(), quoted));
    outcome::field(
        "fallback_detail",
        run.fallback_detail.as_deref().map_or("null".into(), quoted),
    );
    outcome::field("certified", cert.is_some().to_string());
    outcome::field("max_diff_kind", quoted("cut_voltage_v"));
    outcome::field("max_diff", json_number(cert.map(|c| c.max_port_error_v)));
    outcome::field("max_kcl_a", json_number(cert.map(|c| c.max_kcl_a)));
    outcome::field("max_kvl_v", json_number(cert.map(|c| c.max_kvl_v)));
    outcome::field("trajectory_sha256", quoted(&digest));
    outcome::field("samples", times.len().to_string());
    outcome::field("tstop_s", json_number(Some(times[last])));
    waveform(out, times, waves)
}

fn waveform(out: &mut impl Write, times: &[f64], waves: &[Wave<'_>]) -> Result<()> {
    let last = times.len() - 1;
    let endpoints = waves
        .iter()
        .map(|w| format!("{}:{}", quoted(&w.label), json_number(Some(w.sample(last)))))
        .collect::<Vec<_>>()
        .join(",");
    outcome::field("endpoints", format!("{{{endpoints}}}"));

    // Keep the endpoint above even when result/2 bounds the table preview.
    let limit = if outcome::report().json_files.is_empty() {
        20
    } else {
        times.len()
    };
    let mut table = Table::batch(true);
    table.columns(std::iter::once("time_s".into()).chain(waves.iter().map(|w| w.label.clone())))?;
    for (i, &t) in times.iter().take(limit).enumerate() {
        table.sample(std::iter::once(t).chain(waves.iter().map(|w| w.sample(i))));
    }
    let (columns, rows) = table.result();
    writeln!(
        out,
        r#"{{"analysis":"tran","columns":[{}],"rows":[{rows}],"stream_count":{}}}"#,
        quoted_list(columns),
        times.len()
    )?;
    Ok(())
}

#[test]
fn help_lists_both_decks_and_worker_options() {
    let mut out = Vec::new();
    run(&["--help".into()], &mut out).unwrap();
    let help = String::from_utf8(out).unwrap();
    assert!(
        help.starts_with("Usage: zams delta <base_deck> <edited_deck> [--threads auto|N] [--json]")
    );
}

#[test]
fn unavailable_engine_fails_closed() {
    let dir = crate::Scratch::new().unwrap();
    let missing = dir.0.join("base.sp");
    let operands = [missing.to_str().unwrap(), "edited.sp", "--threads", "2"].map(String::from);
    for (args, expected, exit) in [
        (&[][..], "deck", Exit::Usage),
        (&operands[..1], "deck", Exit::Usage),
        (&operands[..3], "--threads", Exit::Usage),
        (&operands[..], "expected a SPICE file at", Exit::Input),
    ] {
        let mut out = Vec::new();
        let error = run(args, &mut out).unwrap_err();
        assert!(out.is_empty());
        assert_eq!(crate::outcome::classify(error.as_ref()), exit);
        assert!(error.to_string().contains(expected));
    }
}
