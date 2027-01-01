use crate::{
    deck::{load_inputs, LoadedDeck, ModelCache},
    number, parse_flags_with_inputs,
    source_text::{read_input_text, SourceText, MAX_CONFIG_BYTES},
    Result,
};
use std::io::Write as _;
use std::path::Path;
use zams_solve::{linear::Backend, Config, ConstraintAnalysis};

mod doctor;
mod eco;
mod layout;
mod live;
mod report;
mod scan;
pub(crate) use layout::pex_layout;

type Flags = std::collections::BTreeMap<String, String>;
type Parasitics = Option<std::sync::Arc<crate::rc::Network>>;

const HELP: &str = "Usage: zams why --netlist FILE [--analysis dc|initial-dc|tran|jump] [--time SEC] [--preset cx|ax|mx|vx] [--live [--json]]
       zams why pex DECK --parasitics FILE --spec EXPR [--top-nets K] [--pair A,B]... [--json]
  pex         Diagnose a .meas, settling, UGBW, PM, GM or f_0 limit with paired extractions.
              Settling uses --probe EXPR, --initial V, --target V, --bits N and --start SEC.
              For f_0, select --engine hb or shooting.
       zams why pex DECK --old-spef OLD --new-spef NEW [--spec EXPR] [--threads N] [--json]
  ECO         Supply both SPEFs together without --parasitics. Select a DC, AC or transient
              measurement or a DC voltage with --spec 'td < 50p', --spec td or --spec 'v(out)'.
              A sole .meas is implicit. Each signed step includes interactions with earlier
              edits. Rank changed nets and segments by absolute metric change.
              Report delta_r in ohms and delta_c (ground) and delta_cc (coupling) in farads.
              --threads sets the number of concurrent single-worker solves.
       zams why convergence DECK [--analysis dc|tran] [--threads N] [--cmin F] [--json]
  convergence  Rank failed residuals and source discontinuities and trace recovery.
               --cmin explicitly adds shunt capacitance in transient only.
       zams why DECK --spec SPEC [--parasitics FILE] [--top N] [--json]
  --spec      Rank extracted wires for a probe or AC FIND measurement, optionally with
              a limit such as 'vm(out) >= 0.9'. Use --start HZ for a single AC frequency.
              Uses the same wire options as sens --spef.
Inspect the circuit's structural pattern and ideal voltage laws at the observation time.
  --analysis  Select a single analysis. Static inspection defaults to DC or initial DC for .tran.
              With --live and no selection or time, run all active .op, .dc, .tran, .ac and .noise
              analyses, defaulting to DC if none are present.
  --strict-dc-float  Require a conductive DC reference for transient and AC solves.
  --time      Observation time in seconds (default 0). Initial DC runs at time 0.
  --live      Run the selected solve and report the original driver lines on failure.
              Select one deck point. Multiple .step or .temp points are refused.
              Transient runs from initialization to --time (default .tran stop).
              DC runs a deck's .dc sweep when --time is omitted.
              Jump advances to --time and projects the state across the jump.
  --json      Emit zams.why/1 for a live solve.
  --preset    Show zero-current capacitor stubs removed at the first transient point.
  --driver-vams FILE --module NAME   Bind an event-driven Verilog-AMS module by port name.
                                     Static inspection uses its initial targets. Live tran executes its events.
  --typed-vams FILE [--top MODULE]   Bind a typed VAMS current law.
  --param-seed N       Seed for Gaussian deck parameters (default 0)
  --parasitics FILE    Include DSPF/SPEF parasitics
  --osdi FILE          Load a trusted native model library
Static inspection exits successfully after reporting its findings. A failed live solve exits nonzero.";

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let pex = args.first().is_some_and(|s| s == "pex");
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        if pex {
            writeln!(
                crate::outcome::stdout(),
                "{}",
                crate::analysis::pex::budget::HELP
            )?;
        }
        return Ok(());
    }
    if pex {
        if args
            .iter()
            .any(|a| matches!(a.as_str(), "--budget" | "--lyrdb"))
        {
            return crate::analysis::pex::budget::run(args);
        }
        if args
            .iter()
            .any(|a| matches!(a.as_str(), "--old-spef" | "--new-spef"))
        {
            return eco::run(args);
        }
        return layout::run(args.into_iter().skip(1));
    }
    if args.first().is_some_and(|s| s == "convergence") {
        return doctor::run(args.into_iter().skip(1).collect());
    }
    if args.iter().any(|a| a == "--spec") {
        return crate::analysis::wire::run(args);
    }
    if args.iter().any(|a| a == "--json") {
        return report::run(args);
    }
    execute(args, &mut report::Report::default())
}

fn execute(args: Vec<String>, report: &mut report::Report) -> Result<()> {
    let Some(flags) = parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--analysis",
            "--strict-dc-float",
            "--time",
            "--live",
            "--threads",
            "--cmin",
            "--json",
            "--preset",
            "--param-seed",
            "--parasitics",
            "--typed-vams",
            "--top",
            "--osdi",
            "--driver-vams",
            "--module",
        ],
        |_, _| false,
        |arg| {
            crate::DECK_GRAMMAR
                .positional(
                    if report.doctor {
                        "why convergence"
                    } else {
                        "why"
                    },
                    arg,
                )
                .ok_or_else(|| "missing deck".into())
        },
    )?
    else {
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        return Ok(());
    };
    if !report.doctor && (flags.contains_key("--threads") || flags.contains_key("--cmin")) {
        return Err("--threads and --cmin require why convergence".into());
    }
    if flags.contains_key("--threads") {
        crate::analysis::threads(&flags)?;
    }
    let solver = crate::solver_options::Surface::Sim.resolve(&flags)?;
    if report.enabled && !flags.contains_key("--live") {
        return Err("JSON diagnostics require --live".into());
    }
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    report.netlist = path.to_owned();
    let live = flags.contains_key("--live");
    let requested = flags.get("--analysis").map(String::as_str);
    let schedule = live
        && !flags.contains_key("--cmin")
        && matches!(requested, None | Some("dc"))
        && !flags.contains_key("--time");
    let mode = if schedule || requested == Some("dc") {
        Some("dc")
    } else {
        live.then_some("tran")
    };
    crate::outcome::phase(crate::Exit::Input);
    let (mut cards, parasitics) = load_inputs(path, &flags, false, mode)?;
    if live {
        crate::outcome::phase(crate::Exit::Exec);
    }
    // Inspect the same optimized point as sim, but keep the original circuit
    // for diagnostics so a removed leaf can still be located in the source.
    if solver.prune_stubs && !flags.contains_key("--strict-dc-float") && cards.statistics.is_none()
    {
        let saves = cards.saves_for("tran");
        let probes = saves
            .labels
            .iter()
            .map(|s| crate::deck::Probe::waveform(s))
            .collect::<Result<Vec<_>>>()?;
        let mut options =
            crate::front::TransientOptions::new(solver.fold, solver.rc_fmax, 1, parasitics.clone());
        options.has_cmin = flags.contains_key("--cmin");
        options.protect_outputs(&probes, saves.has_wildcards());
        let mut plan = crate::deck::DeckPlan::new(&cards, &flags, parasitics.clone())?;
        // Match the live inventory pass before selecting individual solves.
        plan.transient |= schedule && requested.is_none();
        if plan.typed_ir().is_none() {
            plan.template.enable_optimizations(options)?;
            plan.point(0, &ModelCache::default())?;
            report.stubs = plan.template.take_optimizations(0)?.stub_map;
            if !report.enabled {
                for stub in &report.stubs {
                    eprintln!(
                        "pruned floating stub {} via {} to {}",
                        stub.leaf, stub.capacitor, stub.neighbor
                    );
                }
            }
        }
    }
    // Diagnostic replay rewrites the analysis cards and may report any site.
    cards.materialize_runs();
    let result = if schedule {
        live::run(&flags, &mut cards, parasitics, report)
    } else {
        evaluate(&flags, &mut cards, parasitics, report)
    };
    if report.enabled && result.is_err() {
        report.lines = cards.lines;
    }
    result
}

fn evaluate(
    flags: &Flags,
    cards: &mut crate::cards::Cards,
    parasitics: Parasitics,
    report: &mut report::Report,
) -> Result<()> {
    let requested = flags.get("--analysis").map(String::as_str);
    let cache = ModelCache::default();
    let live = flags.contains_key("--live");
    let time = flags
        .get("--time")
        .map(|s| number("--time", s))
        .transpose()
        .map_err(crate::usage_error)?;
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
    let mut deck = loop {
        let mut plan = live::plan(cards, flags, parasitics.clone())?;
        // Preserve UIC until the active analysis is known.
        plan.transient = cards.analysis.as_deref() != Some("dc");
        if plan.template.point_count() != 1 {
            return Err(live::single_point_error(cards));
        }
        let deck = plan.point(0, &cache)?;
        if !auto || cards.analysis.as_deref() == Some("dc") || deck.tran.is_some() {
            break deck;
        }
        if cards.spectre.is_empty() {
            cards.analysis = Some("dc".into());
        } else {
            // Embedded SPICE sources were lowered when the templates were read.
            *cards = crate::cards::Cards::load_with_line_meters(
                &report.netlist,
                false,
                Some("dc"),
                false,
            )?;
        }
    };
    let analysis = match requested {
        None if deck.tran.is_some() && (live || time.is_some_and(|t| t > 0.)) => {
            ConstraintAnalysis::Transient
        }
        None if deck.uic => ConstraintAnalysis::Jump,
        None if deck.tran.is_some() => ConstraintAnalysis::InitialDc,
        None | Some("dc") => ConstraintAnalysis::Dc,
        Some("initial-dc") => ConstraintAnalysis::InitialDc,
        Some("tran" | "transient") => ConstraintAnalysis::Transient,
        Some("jump") => ConstraintAnalysis::Jump,
        _ => {
            return Err(crate::Exit::Usage.error("--analysis requires dc, initial-dc, tran or jump"))
        }
    };
    inspect(&mut deck, flags, Solve::Selected(analysis), time, report)?;
    if live && !report.enabled {
        writeln!(
            crate::outcome::stdout(),
            "Live {analysis:?} solve completed."
        )?;
    }
    Ok(())
}

#[test]
fn live_uic_inventory_and_rebuilt_sweeps_preserve_startup() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("test.sp");
    for sweep in ["", ".dc R1 1k 3k 1k", ".dc temp 0 50 25"] {
        std::fs::write(
            &path,
            format!("UIC\nI1 0 out 1m\nR1 out 0 1k\n{sweep}\n.tran 1n 10n UIC\n.end\n"),
        )?;
        let mut args = vec![
            "--netlist".into(),
            path.display().to_string(),
            "--live".into(),
            "--preset".into(),
            "ax".into(),
        ];
        run(args.clone())?;
        args.extend(["--analysis".into(), "dc".into()]);
        if sweep.is_empty() {
            let error = run(args).unwrap_err().to_string();
            assert!(error.contains("implicit DC initialization"), "{error}");
        } else {
            run(args)?;
        }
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

// Re-attach each selected sweep separately so a later card cannot mask
// an earlier failure. Deferred includes still supply their device cards.
fn remove_dc(cards: &mut crate::cards::Cards) {
    use crate::cards::split;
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
}

// Temperature and resistance change device stamps. Rebuild each point,
// keeping any independent source axis on the solver.
fn lower_dc(
    cards: &mut crate::cards::Cards,
    mut line: zams_solve::SpiceLine,
) -> Result<Option<String>> {
    use crate::cards::split;
    let args = split(&line.text).1;
    let (source, rest) = split(args);
    let list = split(rest).0.eq_ignore_ascii_case("list");
    let fields = crate::front::tokens(args)?;
    if source.starts_with(['r', 'R']) && (list || fields.len() == 4) {
        let name = source.to_ascii_lowercase();
        cards.dc_resistor = Some(name.clone());
        line.text = format!(".step {args}");
        cards.lines.push(line);
        return Ok(Some(name));
    }
    let (temp, other) = if source.eq_ignore_ascii_case("temp") {
        if list || fields.len() != 8 {
            line.text = format!(".step {args}");
            cards.lines.push(line);
            return Ok(Some("temp".into()));
        }
        if fields[4].eq_ignore_ascii_case("temp") {
            return Err(crate::front::located(&line, "duplicate .dc temperature axis").into());
        }
        fields.split_at(4)
    } else if !list && fields.len() == 8 && fields[4].eq_ignore_ascii_case("temp") {
        (&fields[4..], &fields[..4])
    } else {
        cards.lines.push(line);
        return Ok(None);
    };
    cards.lines.push(zams_solve::SpiceLine {
        text: format!(".step {}", temp.join(" ")),
        source: line.source.clone(),
    });
    line.text = format!(".dc {}", other.join(" "));
    cards.lines.push(line);
    Ok(Some("temp".into()))
}

#[derive(Clone, Copy)]
enum Solve {
    Selected(ConstraintAnalysis),
    Ac,
    Noise,
}

fn inspect(
    deck: &mut LoadedDeck,
    flags: &Flags,
    solve: Solve,
    time: Option<f64>,
    report: &mut report::Report,
) -> Result<()> {
    report.behaviors.clear();
    // The convergence inventory indexes primitive families by ASCII kind,
    // even when building the circuit failed. Names and nodes can be Unicode.
    if let Some(e) = deck.elements().iter().find(|e| !e.kind.is_ascii()) {
        return Err(crate::outcome::input(crate::front::located_at(
            e.location.as_ref(),
            format!("unsupported element {}", e.name),
        )));
    }
    let result = inspect_deck(deck, flags, solve, time, report);
    if report.doctor {
        let c = report.circuit.take();
        doctor::publish(
            deck,
            c.as_ref(),
            result.as_ref().err().map(|e| e.to_string()),
        )?;
        return result;
    }
    result.inspect_err(|err| {
        if report.enabled {
            report.locate(deck, &err.to_string());
        }
    })
}

fn inspect_deck(
    deck: &mut LoadedDeck,
    flags: &Flags,
    solve: Solve,
    time: Option<f64>,
    report: &mut report::Report,
) -> Result<()> {
    crate::sim::noise::reject_unsupported(deck, "why")?;
    let live = flags.contains_key("--live");
    let analysis = match solve {
        Solve::Selected(analysis) => analysis,
        Solve::Ac | Solve::Noise => ConstraintAnalysis::Dc,
    };
    let t = time.unwrap_or_else(|| {
        if live && analysis == ConstraintAnalysis::Transient {
            deck.tran.map_or(0., |(_, stop)| stop)
        } else {
            0.
        }
    });
    if t < 0. || (analysis == ConstraintAnalysis::InitialDc && t != 0.) {
        return Err(
            crate::Exit::Usage.error("time must be nonnegative and initial DC requires time zero")
        );
    }
    let sweep_dc =
        live && matches!(solve, Solve::Selected(ConstraintAnalysis::Dc)) && time.is_none();
    if sweep_dc {
        if let Some(sweep) = &deck.dc {
            crate::limits::dc(sweep, deck.dc2.as_ref())?;
        }
        deck.set_dc_start()?;
    }
    if flags.contains_key("--cmin")
        && (analysis != ConstraintAnalysis::Transient || deck.tran.is_none())
    {
        return Err(crate::Exit::Usage
            .error("--cmin requires .tran because capacitors carry no DC current"));
    }
    let observer = report
        .enabled
        .then_some(crate::devices::Observer::Nonfinite(&mut report.behaviors));
    let builder = deck.base_builder_with_observer(&deck.base, None, observer, false)?;
    let (mut builder, guards) = match (flags.get("--driver-vams"), flags.get("--module")) {
        (None, None) => (builder, vec![]),
        (Some(file), Some(module)) => {
            let path = Path::new(file);
            let text = read_input_text(path, MAX_CONFIG_BYTES).map_err(|e| {
                let site = zams_solve::SourceLine {
                    file: path.into(),
                    line: 0,
                };
                report.add(Some(&site), "--driver-vams", 100);
                crate::outcome::input(format!("--driver-vams {e}"))
            })?;
            zams_cli::vams::bind_module_at(
                builder,
                &SourceText::decode(text.into_bytes()),
                path,
                module,
                0,
            )?
        }
        _ => {
            return Err(
                crate::Exit::Usage.error("--driver-vams and --module must be supplied together")
            )
        }
    };
    deck.stamp_typed(&mut builder, false, false)?;
    crate::sim::stamp_cmin(&mut builder, flags.get("--cmin"))?;
    let mut c = if analysis == ConstraintAnalysis::Dc {
        deck.finish_circuit_at(builder, t)?
    } else {
        deck.finish_circuit(builder)?
    };
    if deck.elements().is_empty() && c.initial().is_empty() {
        return Err(crate::outcome::input("deck contains no circuit elements"));
    }
    // The automatic diagnostic run audits the conductive startup, including
    // unsaved open outputs. Explicit transient runs can exercise the closure.
    let tran = matches!(
        analysis,
        ConstraintAnalysis::Transient | ConstraintAnalysis::InitialDc
    );
    if live
        && (matches!(solve, Solve::Ac)
            || analysis == ConstraintAnalysis::Transient && flags.contains_key("--analysis"))
    {
        let kind = if tran {
            crate::cards::Analysis::Tran
        } else {
            crate::cards::Analysis::Ac
        };
        deck.bind_float_policy(&mut c, kind, flags, std::iter::empty())?;
        if let Some(note) = c.charge_closure_note() {
            eprintln!("{note}");
        }
    }
    if live {
        if report.doctor {
            if flags.contains_key("--threads") {
                c.set_osdi_workers(crate::analysis::threads(flags)?);
            }
            c.enable_convergence_trace();
            report.circuit = Some(c.clone());
        }
        live::validate_outputs(deck, &c, solve)?;
        // A UIC transient projects the initial state without the DC voltage
        // laws (in particular, an inductor can start with nonzero voltage).
        let check_initial_dc = analysis != ConstraintAnalysis::Jump
            && !(analysis == ConstraintAnalysis::Transient && deck.uic);
        if check_initial_dc && !deck.ic.is_empty() {
            if let Some(conflict) = c.ideal_constraint_conflict(0., ConstraintAnalysis::InitialDc) {
                for term in &conflict.terms {
                    if term.origin.starts_with("initial condition ") {
                        report.add(term.location.as_ref(), ".ic", 100);
                    } else {
                        report.add(term.location.as_ref(), &term.origin, 99);
                    }
                }
                return Err(conflict.to_string().into());
            }
        }
        let resistances = deck.resistances(&c)?;
        if matches!(solve, Solve::Ac | Solve::Noise) {
            resistances.check_implicit_dc(&c)?;
            return live::frequency(deck, &c, solve, flags);
        }
        match analysis {
            ConstraintAnalysis::Dc => {
                if let Some(list) = deck.dc_list.as_ref().filter(|_| sweep_dc) {
                    crate::analysis::single_dc(
                        deck,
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
                let mut config = deck.transient_config()?;
                config.uic = deck.uic;
                if flags.contains_key("--threads") {
                    config.osdi_workers = crate::analysis::threads(flags)?;
                }
                let mut sim = if deck.uic {
                    zams_solve::Simulator::new(c, config, guards, false)?
                } else {
                    resistances.start(c, config, guards)?
                };
                let advanced = resistances.advance(&mut sim, t);
                if report.doctor && advanced.is_err() {
                    report.circuit = Some(sim.circuit.clone());
                }
                advanced?;
            }
            ConstraintAnalysis::Jump => {
                // Start from clamped DC or the strict UIC projection. Later
                // jumps must include the state accumulated before the event.
                let mut config = if deck.tran.is_some() {
                    deck.transient_config()?
                } else {
                    Config::default()
                };
                config.uic = deck.uic;
                let mut sim = resistances.start(c, config, guards)?;
                if deck.uic && t == 0. {
                    return Ok(());
                }
                if t > 0. {
                    resistances.advance(&mut sim, t)?;
                }
                let x = sim
                    .circuit
                    .solve_consistent_ic_at_jump(t, &sim.x, &Backend::Auto)?;
                resistances.check(t, &x)?;
            }
        }
        return Ok(());
    }

    // The charge-only projection omits currents recovered by differentiated
    // KCL. Use the full flow and charge support for a static jump witness.
    let pattern = if analysis == ConstraintAnalysis::Jump {
        ConstraintAnalysis::Transient
    } else {
        analysis
    };
    let structural = c.structural_singularity(pattern);
    let floating = match analysis {
        ConstraintAnalysis::Dc => c.dc_path_witness(false),
        ConstraintAnalysis::InitialDc => c.dc_path_witness(true),
        ConstraintAnalysis::Jump if deck.tran.is_some() && !deck.uic => c.dc_path_witness(true),
        ConstraintAnalysis::Jump | ConstraintAnalysis::Transient => c.transient_path_witness(),
    };
    let conflict = c.ideal_constraint_conflict(t, analysis);
    writeln!(crate::outcome::stdout(), "{analysis:?} at t={t} s")?;
    let startup = if tran && !deck.uic {
        Some((crate::cards::Analysis::Tran, "sim"))
    } else if !flags.contains_key("--analysis") && deck.tran.is_none() && deck.ac.is_some() {
        Some((crate::cards::Analysis::Ac, "ac"))
    } else {
        None
    };
    if let Some((kind, command)) = startup {
        let mut probe = c.clone();
        match deck.bind_float_policy(&mut probe, kind, flags, std::iter::empty()) {
            Ok(()) => {
                if let Some(note) = probe.charge_closure_note() {
                    writeln!(crate::outcome::stdout(), "{command} startup uses {note}")?;
                }
            }
            Err(reason) => writeln!(crate::outcome::stdout(), "{command} startup: {reason}")?,
        }
    }
    if let Some(names) = &floating {
        writeln!(
            crate::outcome::stdout(),
            "singular matrix: no DC path to ground at {names}"
        )?;
    }
    if let Some(detail) = &structural {
        writeln!(
            crate::outcome::stdout(),
            "{detail}\n{}",
            c.structural_origins(detail, pattern, t)
        )?;
    }
    if let Some(detail) = &conflict {
        writeln!(crate::outcome::stdout(), "{detail}")?;
    }
    if floating.is_none() && structural.is_none() && conflict.is_none() {
        writeln!(
            crate::outcome::stdout(),
            "No structural or ideal-conflict witness found."
        )?;
    }
    Ok(())
}
