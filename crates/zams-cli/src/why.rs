use crate::{deck::load_deck, number, parse_flags, Result};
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
    let mut deck = load_deck(path, &flags)?;
    crate::sim::noise::reject_unsupported(&deck, "why")?;
    let live = flags.contains_key("--live");
    let time = flags
        .get("--time")
        .map(|s| number("--time", s))
        .transpose()?;
    let analysis = match flags.get("--analysis").map(String::as_str) {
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
    let builder = deck.builder()?;
    let (builder, guards) = match (flags.get("--driver-vams"), flags.get("--module")) {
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
