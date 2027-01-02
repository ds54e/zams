//! Run each active analysis with its own source bindings and fresh solver state.
use super::{inspect, lower_dc, remove_dc, report::Report, Flags, Parasitics, Solve};
use crate::{
    cards::Cards,
    deck::{DeckPlan, LoadedDeck, ModelCache},
    front::located_at,
    wave::raw,
    Result,
};
use std::io::Write as _;
use zams_solve::{linear::Backend, Circuit, ConstraintAnalysis};

pub(super) fn plan<'a>(cards: &'a Cards, flags: &'a Flags, rc: Parasitics) -> Result<DeckPlan<'a>> {
    let mut plan = DeckPlan::new(cards, flags, rc)?;
    if flags.contains_key("--live") {
        // Check explicit references even on analysis-qualified output cards
        // without a corresponding sweep. Preserve the declaring file and line.
        for (mode, saves) in &cards.saves {
            for label in &saves.labels {
                // Device observables have analysis-specific sampling rules.
                // Voltage and branch names share the same circuit namespace.
                if label.contains('@') && !(mode == "op" && cards.analysis.as_deref() == Some("dc"))
                {
                    continue;
                }
                plan.saves
                    .insert(label.clone(), saves.origins[label].clone());
            }
        }
    }
    Ok(plan)
}

pub(super) fn single_point_error(cards: &Cards) -> Box<dyn std::error::Error> {
    let message = "this command requires a single deck point";
    // Attribute the refusal only when there is a single sweep declaration.
    let sweeps = cards.lines.iter().filter_map(|line| {
        let (head, args) = crate::cards::split(&line.text);
        if head.eq_ignore_ascii_case(".step")
            || (head.eq_ignore_ascii_case(".temp") && args.split_whitespace().count() > 1)
        {
            Some((head, line.source.as_ref()?))
        } else {
            None
        }
    });
    let data = cards
        .rows
        .as_ref()
        .filter(|axis| axis.rows.len() > 1 && !axis.swept_analyses.is_empty());
    let mut sweeps = sweeps.chain(data.map(|axis| (".data", &axis.origin)));
    if let (Some((head, at)), None) = (sweeps.next(), sweeps.next()) {
        return Box::new(crate::outcome::CodedError {
            exit: crate::Exit::Input,
            code: "INPUT",
            file: at.file.display().to_string(),
            line: Some(at.line),
            object: head.to_ascii_lowercase(),
            message: message.into(),
            hint: "Select one parameter and temperature point for the live check.",
        });
    }
    crate::outcome::input(message)
}

pub(super) fn run(
    flags: &Flags,
    cards: &mut Cards,
    rc: Parasitics,
    report: &mut Report,
) -> Result<()> {
    let cache = ModelCache::default();
    let dc = Solve::Selected(ConstraintAnalysis::Dc);
    let all = !flags.contains_key("--analysis");
    let seed = flags
        .get("--param-seed")
        .map(|s| crate::integer(s))
        .transpose()?
        .unwrap_or(0);
    let sweeps = crate::front::selected_dc(cards, seed)?;
    let mut completed = Vec::new();
    if !sweeps.is_empty() {
        remove_dc(cards);
        let base = cards.lines.len();
        for line in sweeps {
            let axis = lower_dc(cards, line)?;
            let grid = plan(cards, flags, rc.clone())?;
            if let Some(axis) = axis {
                if grid.template.axes() != [axis.as_str()] {
                    return Err(single_point_error(cards));
                }
                for i in 0..grid.template.point_count() {
                    let value = grid.template.point_parameters(i)?[&axis];
                    grid.point(i, &cache)
                        .and_then(|mut deck| inspect(&mut deck, flags, dc, None, report))
                        .map_err(|e| {
                            crate::outcome::classify(e.as_ref())
                                .error(format!("DC solve at {axis}={value}: {e}"))
                        })?;
                }
            } else {
                if grid.template.point_count() != 1 {
                    return Err(single_point_error(cards));
                }
                inspect(&mut grid.point(0, &cache)?, flags, dc, None, report)?;
            }
            completed.push("Dc");
            cards.lines.truncate(base);
            cards.dc_resistor = None;
        }
    }
    if all || completed.is_empty() {
        let single = |cards: &Cards| -> Result<LoadedDeck> {
            let mut plan = plan(cards, flags, rc.clone())?;
            // The first pass inventories all active analyses, including UIC.
            if all && cards.analysis.as_deref() == Some("dc") {
                plan.transient = true;
            }
            if matches!(cards.analysis.as_deref(), Some("ac" | "noise")) {
                plan.line_domain = crate::mtline::Domain::Frequency;
            }
            if plan.template.point_count() != 1 {
                return Err(single_point_error(cards));
            }
            plan.point(0, &cache)
        };
        let mut deck = single(cards)?;
        let tran = all && deck.tran.is_some();
        let ac = all && deck.ac.is_some();
        let noise = all && deck.noise.is_some();
        let sweep = deck.dc.is_some() || deck.dc_list.is_some();
        if all && deck.op {
            // A sweep changes the source bias. Verify the nominal OP first.
            inspect(&mut deck, flags, dc, Some(0.), report)?;
            completed.push("Op");
        }
        if sweep || (completed.is_empty() && !tran && !ac && !noise) {
            inspect(&mut deck, flags, dc, None, report)?;
            completed.push("Dc");
        }
        drop(deck);
        for (active, mode, solve, label) in [
            (
                tran,
                "tran",
                Solve::Selected(ConstraintAnalysis::Transient),
                "Transient",
            ),
            (ac, "ac", Solve::Ac, "Ac"),
            (noise, "noise", Solve::Noise, "Noise"),
        ] {
            if !active {
                continue;
            }
            if cards.spectre.is_empty() {
                cards.analysis = Some(mode.into());
            } else {
                *cards = Cards::load_with_line_meters(&report.netlist, false, Some(mode), false)?;
            }
            inspect(&mut single(cards)?, flags, solve, None, report)?;
            completed.push(label);
        }
    }
    if !report.enabled {
        for name in completed {
            writeln!(crate::outcome::stdout(), "Live {name} solve completed.")?;
        }
    }
    Ok(())
}

pub(super) fn validate_outputs(deck: &LoadedDeck, c: &Circuit, solve: Solve) -> Result<()> {
    for label in &deck.saves.labels {
        if label.contains('@') && matches!(solve, Solve::Selected(ConstraintAnalysis::Dc)) {
            crate::analysis::op::Signals::bind(deck, c, &[], &[label])?;
        } else {
            let bind = if matches!(solve, Solve::Ac) {
                raw::bind_ac
            } else {
                raw::bind_signal
            };
            bind(deck, c, label).map_err(|e| deck.saves.error(label, e))?;
        }
    }
    if let Some(card) = deck
        .noise
        .as_ref()
        .filter(|_| !matches!(solve, Solve::Noise))
    {
        crate::analysis::noise_nodes(c, &card.output, deck.rf.noise_origin.as_ref())?;
    }
    for m in &deck.measures {
        m.start(c).map_err(|e| {
            located_at(
                m.origin.as_ref(),
                format!(".meas {} {}: {e}", m.analysis, m.name),
            )
        })?;
    }
    Ok(())
}

pub(super) fn frequency(deck: &LoadedDeck, c: &Circuit, solve: Solve, flags: &Flags) -> Result<()> {
    match solve {
        Solve::Ac => {
            let grid = crate::analysis::prepare_sweep(deck, "ac", flags)?;
            c.map_ac_frequencies_ref(&grid, None, 1, &Backend::Auto, |_| ())?;
        }
        Solve::Noise => {
            let grid = crate::analysis::prepare_sweep(deck, "noise", flags)?;
            let card = deck.noise.as_ref().ok_or("missing .noise card")?;
            let output =
                crate::analysis::noise_nodes(c, &card.output, deck.rf.noise_origin.as_ref())?;
            c.noise_sweep_with_workers(&grid, output, &card.input, 1, &Backend::Auto)?;
        }
        Solve::Selected(_) => unreachable!(),
    }
    Ok(())
}
