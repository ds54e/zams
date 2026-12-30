//! Measure the signed effect of applying each SPEF edit. The order fixes
//! ownership of nonlinear interactions, and successive differences telescope.
mod diff;
mod metric;
mod report;

use super::{Flags, LoadedDeck, Result};
use crate::{
    analysis::pex::{metric_table, plan, select_metric_table, MetricValue},
    deck::load_mixed_inputs,
    outcome, parse_flags_with_inputs,
    rc::Network,
    Exit,
};
use diff::Layout;
use metric::Metric;
use std::path::Path;

pub(super) fn run(args: Vec<String>) -> Result<()> {
    if let Some(flag) = args
        .iter()
        .find(|a| matches!(a.as_str(), "--parasitics" | "--spef" | "--dspf"))
    {
        return Err(format!("cannot combine {flag} with --old-spef and --new-spef").into());
    }
    let Some(mut flags) = parse_flags_with_inputs(
        args.into_iter().skip(1),
        &[
            "--netlist",
            "--old-spef",
            "--new-spef",
            "--spec",
            "--threads",
            "--json",
            "--osdi",
            "--param-seed",
            "--temp",
            "--set",
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        return Ok(());
    };
    let (Some(old_path), Some(new_path)) = (flags.remove("--old-spef"), flags.remove("--new-spef"))
    else {
        return Err("--old-spef and --new-spef must be supplied together".into());
    };
    let workers = crate::analysis::threads(&flags)?;
    // Parallelism is across independent circuits. As in MC, provenance
    // records the number of solver workers for each individual circuit.
    flags.insert("--threads".into(), "1".into());
    if outcome::json() {
        outcome::report().threads = Some(1);
    }
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    outcome::phase(Exit::Input);
    let load = |flag: &str, file: String| -> Result<_> {
        let mut options = flags.clone();
        options.insert("--spef".into(), String::new());
        options.insert("--parasitics".into(), file);
        let (cards, network) =
            load_mixed_inputs(path, &options).map_err(|e| outcome::context(flag.into(), e))?;
        Ok((cards, network.ok_or("missing SPEF extraction")?))
    };
    let (mut old_cards, old_rc) = load("--old-spef", old_path)?;
    let (mut new_cards, new_rc) = load("--new-spef", new_path)?;
    let old = Layout::new(&old_rc)?;
    let new = Layout::new(&new_rc)?;
    select_metric_table(&mut old_cards, &flags, |cards| {
        let before = plan(cards, &flags, Some(old_rc.clone()))?;
        let host = before.point(0, &before.models)?;
        Ok(Metric::select(&host, &flags)?.analysis)
    })?;
    let (metric, edits) = {
        let before = plan(&old_cards, &flags, Some(old_rc.clone()))?;
        let host = before.point(0, &before.models)?;
        (
            Metric::select(&host, &flags)?,
            diff::changes(&old, &new, &host)?,
        )
    };
    // Use the old host's measurement for both endpoints and every edit.
    new_cards.select_table(metric_table(&metric.analysis))?;
    for cards in [&mut old_cards, &mut new_cards] {
        cards.source_override = None;
        cards.analysis = Some(metric.analysis.clone());
    }
    let before = plan(&old_cards, &flags, Some(old_rc.clone()))?;
    let after = plan(&new_cards, &flags, Some(new_rc.clone()))?;
    outcome::phase(Exit::Exec);
    // Steps 0..=edits.len() share the old pin bindings. Keep the actual new
    // import separate so a binding change cannot be charged to the last edit.
    let after_step = edits.len() + 1;
    let solve = |step: usize| -> Result<MetricValue> {
        let plan = if step == after_step { &after } else { &before };
        let mut deck = plan.point(0, &plan.models)?;
        let circuit = if step == 0 || step == after_step {
            deck.circuit()?
        } else {
            diff::replay(&mut deck, &old, &new, &edits[..step])?
        };
        let reading = metric.solve(&deck, circuit, &flags)?;
        reading
            .value
            .is_finite()
            .then_some(reading)
            .ok_or_else(|| Exit::Inconclusive.error("non-finite ECO metric"))
    };
    let values = evaluate(after_step + 1, workers, solve)?;
    let replay = &values[..after_step];
    let after_metric = values[after_step];
    metric.check(after_metric.value);
    report::publish(&metric.name, &old, &new, &edits, replay, after_metric)
}

// Commit results (and the first diagnostic) in replay order at every budget.
fn evaluate(
    count: usize,
    workers: usize,
    solve: impl Fn(usize) -> Result<MetricValue> + Sync,
) -> Result<Vec<MetricValue>> {
    let mut values = vec![MetricValue::default(); count];
    std::thread::scope(|scope| -> Result<()> {
        let size = count.div_ceil(workers);
        let mut jobs = Vec::new();
        for (i, chunk) in values.chunks_mut(size).enumerate() {
            let solve = &solve;
            jobs.push(scope.spawn(move || {
                for (j, value) in chunk.iter_mut().enumerate() {
                    let step = i * size + j;
                    *value = solve(step).map_err(|e| {
                        (
                            outcome::classify(e.as_ref()),
                            format!("ECO solve {step}: {e}"),
                        )
                    })?;
                }
                Ok::<_, (Exit, String)>(())
            }));
        }
        for job in jobs {
            job.join()
                .map_err(|_| "ECO solver worker failed")?
                .map_err(|(exit, message)| exit.error(message))?;
        }
        Ok(())
    })?;
    Ok(values)
}
