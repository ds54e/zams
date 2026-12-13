use crate::{
    deck::{load_inputs, DeckPlan, ModelCache},
    number, parse_flags, Result,
};
use std::path::Path;
use zams_solve::{linear::Backend, Config, ConstraintAnalysis};

const HELP: &str = "Usage: zams why --netlist FILE [--analysis dc|initial-dc|tran|jump] [--time SEC] [--live]
Inspect the circuit's structural pattern and ideal voltage laws at the observation time.
  --analysis  Defaults to DC, or initial DC for a .tran deck (tran with --live or positive --time).
  --time      Observation time in seconds (default 0). Initial DC runs at time 0.
  --live      Run the selected solve and report the original driver lines on failure.
              Transient runs from initialization to --time (default .tran stop).
              DC runs a deck's .dc sweep when --time is omitted.
              Jump projects the deck's initial state at the observation time.
  --driver-vams FILE --module NAME   Bind an event-driven Verilog-AMS module by port name.
                                     Static inspection uses its initial targets. Live tran executes its events.
  --typed-vams FILE [--top MODULE]   Bind a typed VAMS current law.
  --param-seed N       Seed for Gaussian deck parameters (default 0)
  --parasitics FILE    Include DSPF/SPEF parasitics
  --osdi FILE          Load a trusted native model library
Static inspection exits successfully after reporting its findings. A failed live solve exits nonzero.";

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = parse_flags(
        args,
        &[
            "--netlist",
            "--analysis",
            "--time",
            "--live",
            "--param-seed",
            "--parasitics",
            "--typed-vams",
            "--top",
            "--osdi",
            "--driver-vams",
            "--module",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let requested = flags.get("--analysis").map(String::as_str);
    let mode = requested.filter(|&s| s == "dc");
    let (mut cards, parasitics) = load_inputs(path, &flags, false, mode)?;
    let cache = ModelCache::default();
    let elaborate = |cards: &crate::cards::Cards| {
        let plan = DeckPlan::new(cards, &flags, parasitics.clone())?;
        if plan.template.point_count() != 1 {
            return Err("this command requires a single deck point".into());
        }
        plan.point(0, &cache)
    };
    // Spectre templates and deferred SPICE cards need elaboration to
    // determine whether a transient analysis is active.
    let auto = requested.is_none();
    if auto
        && cards.spectre.is_empty()
        && !cards.lines.iter().any(|line| {
            let cmd = crate::cards::split(&line.text).0;
            cmd.eq_ignore_ascii_case(".tran") || crate::cards::is_include(cmd)
        })
    {
        cards.analysis = Some("dc".into());
    }
    let mut deck = elaborate(&cards)?;
    if auto && cards.analysis.is_none() && deck.tran.is_none() {
        if cards.spectre.is_empty() {
            cards.analysis = Some("dc".into());
        } else {
            // Embedded SPICE sources were lowered when the templates were read.
            cards = crate::cards::Cards::load_with_line_meters(path, false, Some("dc"))?;
        }
        deck = elaborate(&cards)?;
    }
    crate::sim::noise::reject_unsupported(&deck, "why")?;
    let live = flags.contains_key("--live");
    let time = flags
        .get("--time")
        .map(|s| number("--time", s))
        .transpose()?;
    let analysis = match requested {
        None if deck.tran.is_some() && (live || time.is_some_and(|t| t > 0.)) => {
            ConstraintAnalysis::Transient
        }
        None if deck.tran.is_some() => ConstraintAnalysis::InitialDc,
        None | Some("dc") => ConstraintAnalysis::Dc,
        Some("initial-dc") => ConstraintAnalysis::InitialDc,
        Some("tran" | "transient") => ConstraintAnalysis::Transient,
        Some("jump") => ConstraintAnalysis::Jump,
        _ => return Err("--analysis requires dc, initial-dc, tran or jump".into()),
    };
    let t = time.unwrap_or_else(|| {
        if live && analysis == ConstraintAnalysis::Transient {
            deck.tran.map_or(0., |(_, stop)| stop)
        } else {
            0.
        }
    });
    if t < 0. || (analysis == ConstraintAnalysis::InitialDc && t != 0.) {
        return Err("time must be nonnegative and initial DC requires time zero".into());
    }
    let sweep = deck
        .dc
        .clone()
        .filter(|_| live && analysis == ConstraintAnalysis::Dc && time.is_none());
    if let Some(s) = &sweep {
        deck.set_dc_source(&s.source, s.start)?;
        if let Some(outer) = deck.dc2.clone() {
            deck.set_dc_source(&outer.source, outer.start)?;
        }
    }
    let builder = deck.base_builder(&deck.base, None)?;
    let (mut builder, guards) = match (flags.get("--driver-vams"), flags.get("--module")) {
        (None, None) => (builder, vec![]),
        (Some(file), Some(module)) => {
            let path = Path::new(file);
            zams_cli::vams::bind_module_at(
                builder,
                &std::fs::read_to_string(path)?,
                path,
                module,
                0,
            )?
        }
        _ => return Err("--driver-vams and --module must be supplied together".into()),
    };
    deck.stamp_typed(&mut builder, false, false)?;
    let mut c = if live && analysis == ConstraintAnalysis::Dc {
        deck.finish_circuit_at(builder, t)?
    } else {
        deck.finish_circuit(builder)?
    };
    if live {
        let resistances = deck.resistances(&c)?;
        match analysis {
            ConstraintAnalysis::Dc => {
                if let Some(sweep) = &sweep {
                    if let Some(outer) = &deck.dc2 {
                        let result = c.dc_sweep_nested(sweep, outer, &Backend::Auto);
                        for point in resistances.sweep_result(result, &c)? {
                            resistances.check(0., &point.x)?;
                            deck.check_swept_bias(&c, &point.x)?;
                        }
                    } else {
                        let result = c.dc_sweep(sweep, &Backend::Auto);
                        for point in resistances.sweep_result(result, &c)? {
                            resistances.check(0., &point.x)?;
                            deck.check_swept_bias(&c, &point.x)?;
                        }
                    }
                } else {
                    resistances.operating_point(&mut c, t, None, None)?;
                }
            }
            ConstraintAnalysis::InitialDc => {
                resistances.start(c, Config::default(), guards)?;
            }
            ConstraintAnalysis::Transient => {
                let mut sim = resistances.start(c, deck.transient_config()?, guards)?;
                resistances.advance(&mut sim, t)?;
            }
            ConstraintAnalysis::Jump => {
                let x = c.solve_consistent_ic_at_jump(t, &c.initial(), &Backend::Auto)?;
                resistances.check(t, &x)?;
            }
        }
        println!("Live {analysis:?} solve completed.");
        return Ok(());
    }

    let structural = c.structural_singularity(analysis);
    let conflict = c.ideal_constraint_conflict(t, analysis);
    println!("{analysis:?} at t={t} s");
    if let Some(detail) = &structural {
        println!("{detail}\n{}", c.structural_origins(detail, analysis, t));
    }
    if let Some(detail) = &conflict {
        println!("{detail}");
    }
    if structural.is_none() && conflict.is_none() {
        println!("No structural or ideal-conflict witness found.");
    }
    Ok(())
}
