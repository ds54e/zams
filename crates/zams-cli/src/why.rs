use crate::{
    deck::{load_inputs, DeckPlan, LoadedDeck, ModelCache},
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
    let live = flags.contains_key("--live");
    let time = flags
        .get("--time")
        .map(|s| number("--time", s))
        .transpose()?;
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
    let deck = loop {
        let sweep_temp = live
            && time.is_none()
            && cards.analysis.as_deref() == Some("dc")
            && lower_temperature_sweep(
                &mut cards,
                flags
                    .get("--param-seed")
                    .map(|s| crate::integer(s))
                    .transpose()?
                    .unwrap_or(0),
            )?;
        let plan = DeckPlan::new(&cards, &flags, parasitics.clone())?;
        if sweep_temp {
            if plan.template.axes() != ["temp"] {
                return Err("this command requires a single deck point".into());
            }
            for i in 0..plan.template.point_count() {
                let temp = plan.template.point_parameters(i)?["temp"];
                plan.point(i, &cache)
                    .and_then(|deck| inspect(deck, &flags, ConstraintAnalysis::Dc, None))
                    .map_err(|e| format!("DC solve at temp={temp}: {e}"))?;
            }
            println!("Live Dc solve completed.");
            return Ok(());
        }
        if plan.template.point_count() != 1 {
            return Err("this command requires a single deck point".into());
        }
        let deck = plan.point(0, &cache)?;
        if !auto || cards.analysis.is_some() || deck.tran.is_some() {
            break deck;
        }
        if cards.spectre.is_empty() {
            cards.analysis = Some("dc".into());
        } else {
            // Embedded SPICE sources were lowered when the templates were read.
            cards = crate::cards::Cards::load_with_line_meters(path, false, Some("dc"), false)?;
        }
    };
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
    inspect(deck, &flags, analysis, time)?;
    if live {
        println!("Live {analysis:?} solve completed.");
    }
    Ok(())
}

#[test]
fn live_dc_runs_temperature_sweeps_from_active_includes() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("test.sp");
    std::fs::write(
        &path,
        "guarded sweep
V1 in 0 1
R1 in 0 1k
.if 1
.include sweep.inc
.else
.include missing.inc
.endif
.if temper > 80
Vhot in 0 2
.endif
.end",
    )?;
    for sweep in ["temp 25 85 30", "temp list 25 85", "V1 0 1 1 temp 25 85 30"] {
        std::fs::write(dir.0.join("sweep.inc"), format!(".dc {sweep}"))?;
        for explicit in [false, true] {
            let mut args = vec![
                "--netlist".into(),
                path.display().to_string(),
                "--live".into(),
            ];
            if explicit {
                args.extend(["--analysis".into(), "dc".into()]);
            }
            let error = run(args).unwrap_err().to_string();
            assert!(
                error.contains("temp=85") && error.contains("ideal constraint conflict"),
                "{sweep}, explicit={explicit}: {error}"
            );
        }
    }
    Ok(())
}

#[test]
fn live_dc_settles_included_temperature_before_selecting_sweep() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("test.sp");
    std::fs::write(
        &path,
        "initial temperature
V1 in 0 1
R1 in 0 1k
.if temper > 40
.dc temp list 25 85
.endif
.if 1
.include hot.inc
.endif
.if temper > 80
Vhot in 0 2
.endif
.end",
    )?;
    std::fs::write(dir.0.join("hot.inc"), ".temp 50")?;
    let error = run(vec![
        "--netlist".into(),
        path.display().to_string(),
        "--live".into(),
        "--analysis".into(),
        "dc".into(),
    ])
    .unwrap_err()
    .to_string();
    assert!(
        error.contains("temp=85") && error.contains("ideal constraint conflict"),
        "{error}"
    );
    Ok(())
}

// Temperature changes device stamps and parameter bindings. Schedule a fresh
// deck point for each temperature, leaving any source axis for the DC solver.
fn lower_temperature_sweep(cards: &mut crate::cards::Cards, seed: u64) -> Result<bool> {
    use crate::cards::split;
    let Some(mut line) = crate::front::selected_dc_for_temperature(cards, seed)? else {
        return Ok(false);
    };
    // Replace only top-level analyses, including those inside guards. Keep
    // the original guards and declarations in place for point elaboration.
    let mut depth = 0usize;
    cards.dc_replaced = true;
    cards.lines.retain(|card| {
        let cmd = split(&card.text).0;
        if cmd.eq_ignore_ascii_case(".subckt") {
            depth += 1;
        } else if cmd.eq_ignore_ascii_case(".ends") {
            depth = depth.saturating_sub(1);
        }
        depth != 0 || !cmd.eq_ignore_ascii_case(".dc")
    });
    let args = split(&line.text).1;
    let (source, rest) = split(args);
    let list = split(rest).0.eq_ignore_ascii_case("list");
    let fields = crate::front::tokens(args)?;
    let (temp, other) = if source.eq_ignore_ascii_case("temp") {
        if list || fields.len() != 8 {
            line.text = format!(".step {args}");
            cards.lines.push(line);
            return Ok(true);
        }
        if fields[4].eq_ignore_ascii_case("temp") {
            return Err(crate::front::located(&line, "duplicate .dc temperature axis").into());
        }
        fields.split_at(4)
    } else if !list && fields.len() == 8 && fields[4].eq_ignore_ascii_case("temp") {
        (&fields[4..], &fields[..4])
    } else {
        cards.lines.push(line);
        return Ok(false);
    };
    cards.lines.push(zams_solve::SpiceLine {
        text: format!(".step {}", temp.join(" ")),
        source: line.source.clone(),
    });
    line.text = format!(".dc {}", other.join(" "));
    cards.lines.push(line);
    Ok(true)
}

fn inspect(
    mut deck: LoadedDeck,
    flags: &std::collections::BTreeMap<String, String>,
    analysis: ConstraintAnalysis,
    time: Option<f64>,
) -> Result<()> {
    crate::sim::noise::reject_unsupported(&deck, "why")?;
    let live = flags.contains_key("--live");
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
    let sweep_dc = live && analysis == ConstraintAnalysis::Dc && time.is_none();
    if sweep_dc {
        if let Some(sweep) = &deck.dc {
            crate::limits::dc(sweep, deck.dc2.as_ref())?;
        }
        deck.set_dc_start()?;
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
    let mut c = if analysis == ConstraintAnalysis::Dc {
        deck.finish_circuit_at(builder, t)?
    } else {
        deck.finish_circuit(builder)?
    };
    if live {
        let resistances = deck.resistances(&c)?;
        match analysis {
            ConstraintAnalysis::Dc => {
                if let Some(list) = deck.dc_list.as_ref().filter(|_| sweep_dc) {
                    crate::analysis::single_dc(
                        &deck,
                        &mut c,
                        &resistances,
                        &list.source,
                        &list.values,
                        &mut None,
                        |_, _, _| Ok(()),
                    )?;
                } else if let Some(sweep) = deck.dc.as_ref().filter(|_| sweep_dc) {
                    if let Some(outer) = &deck.dc2 {
                        let result = c.dc_sweep_nested(
                            &deck.solver_axis(sweep),
                            &deck.solver_axis(outer),
                            &Backend::Auto,
                        );
                        for point in resistances.sweep_result(result, &c)? {
                            resistances.check(0., &point.x)?;
                            deck.check_swept_bias(&c, &point.x)?;
                        }
                    } else {
                        let result = c.dc_sweep(&deck.solver_axis(sweep), &Backend::Auto);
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
