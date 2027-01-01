//! Bind the front end's ordered .control requests to waveform destinations.
use crate::cards::{self, Cards, ControlBlock, ControlOutput, ControlState, WritePlot};
use crate::wave::raw::{Format, Request, Target, Wrdata};
use crate::Result;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use zams_solve::SourceLine;

pub(crate) const HELP: &str =
    "With no explicit probe or waveform destination, .control write FILE.raw uses
binary SPICE3 by default (set filetype=ascii for ASCII). wrdata FILE VECTORS
writes a whitespace-separated table. Deck commands write only within the working
directory and cannot replace input files.";

pub(crate) fn check_bindings(
    cards: &Cards,
    deck: &crate::deck::LoadedDeck,
    circuit: &zams_solve::Circuit,
) -> Result<()> {
    for (origin, name, args) in &cards.control.bindings {
        if deck.parameters.contains_key(name)
            || deck
                .resolve(&crate::deck::Probe::Voltage(name.clone()), circuit)
                .is_ok()
            || deck
                .measures
                .iter()
                .any(|m| m.name.eq_ignore_ascii_case(name))
        {
            return Err(format!("{origin}: unsupported .control command: let {args} ({name} shadows a simulation vector or parameter, choose a new name)").into());
        }
    }
    Ok(())
}

// Recover the active analysis and revalidate output sites on cache hits.
// Use the card reader's command folding for quotes, comments and continuations.
struct Command {
    text: String,
    analysis: Option<(String, cards::IncludeSite)>,
}

fn commands(cards: &Cards) -> Result<BTreeMap<cards::IncludeSite, Command>> {
    let mut sites = BTreeMap::new();
    for (_, origin, _) in &cards.control.outputs {
        sites
            .entry(&origin.file)
            .or_insert_with(BTreeSet::new)
            .insert(origin.line);
    }
    let mut commands = BTreeMap::new();
    for (file, wanted) in sites {
        let source = source_text(file)?;
        let lines: Vec<_> = source.lines().collect();
        for &line in &wanted {
            if commands.contains_key(&(file.clone(), line)) {
                continue;
            }
            let start = lines
                .get(..line - 1)
                .and_then(|prefix| {
                    prefix
                        .iter()
                        .rposition(|raw| cards::split(raw).0.eq_ignore_ascii_case(".control"))
                })
                .ok_or_else(|| format!("{}:{line}: missing .control", file.display()))?;
            let opening = SourceLine {
                file: file.clone(),
                line: start + 1,
            };
            let (_, args) = cards::split(lines[start]);
            let mut input = lines.iter().copied().enumerate().skip(start + 1);
            let mut analysis = None;
            ControlBlock::commands(
                cards.invocation,
                &mut input,
                opening,
                args,
                |origin, text| {
                    let site = (origin.file, origin.line);
                    if wanted.contains(&site.1) {
                        commands.insert(
                            site,
                            Command {
                                text,
                                analysis: analysis.clone(),
                            },
                        );
                    } else {
                        let cmd = cards::lowercase(cards::split(&text).0);
                        match cmd.as_ref() {
                            "run" | "op" | "dc" | "tran" | "ac" | "tf" | "xf" | "pz" | "sens"
                            | "noise" | "stb" | "sp" | "hb" => {
                                analysis = Some((cmd.into_owned(), site))
                            }
                            _ => {}
                        }
                    }
                    Ok(())
                },
            )?;
        }
    }
    Ok(commands)
}

fn source_text(path: &Path) -> Result<String> {
    Ok(String::from_utf8(fs::read(path)?)
        .unwrap_or_else(|e| e.into_bytes().into_iter().map(char::from).collect()))
}

// Resolve the parent even when the leaf does not exist. Keep the resolved
// path for staging and for the input checks at every sweep point.
pub(crate) fn destination(
    root: &Path,
    file: &str,
    inputs: &BTreeSet<PathBuf>,
    suppressed: bool,
) -> Result<PathBuf> {
    let path = root.join(file);
    path.file_name().ok_or("missing output filename")?;
    let mut dir = path.parent().ok_or("missing output directory")?;
    // An overridden command need not have an output directory. Check the
    // nearest existing ancestor, including any symlink before the missing tail.
    if suppressed {
        while let Err(e) = dir.symlink_metadata() {
            if dir == root || e.kind() != std::io::ErrorKind::NotFound {
                return Err(e.into());
            }
            dir = dir.parent().ok_or(e)?;
        }
    }
    let parent = zams_api::clean_canonicalize(dir)?;
    if crate::canonical_relative(&parent, root).is_none() {
        return Err("output outside the allowed directory".into());
    }
    let dest = parent.join(path.strip_prefix(dir)?);
    match dest.symlink_metadata() {
        Ok(meta) => {
            let target = match zams_api::clean_canonicalize(&dest) {
                Err(e) if e.kind() == std::io::ErrorKind::NotFound && meta.is_symlink() => {
                    return Err("output must be a regular file".into());
                }
                result => result?,
            };
            if crate::canonical_relative(&target, root).is_none() {
                return Err("output outside the allowed directory".into());
            }
            if inputs.contains(&target) {
                return Err("output would overwrite input".into());
            }
            // Never follow a final link, including a dangling one. A second
            // hard link could name an input selected by a later .step.
            if !meta.is_file() {
                return Err("output must be a regular file".into());
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if meta.nlink() > 1 {
                    return Err("hard-linked output could overwrite input".into());
                }
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(e.into()),
    }
    Ok(dest)
}

#[derive(Default)]
pub(crate) struct Outputs {
    pub requests: Vec<Request>,
    // Declarations suppressed by CLI selection are checked against the
    // top-level deck directory, but never staged or published.
    pub declared: Vec<PathBuf>,
}

// Mixed readers without retained output sites still validate declared paths.
fn mixed_destinations(cards: &Cards, root: &Path, paths: &mut Vec<PathBuf>) -> Result<()> {
    for path in &cards.inputs {
        let source = source_text(path)?;
        let mut lines = source.lines().enumerate();
        while let Some((i, line)) = lines.next() {
            let (cmd, args) = cards::split(line);
            if cmd.eq_ignore_ascii_case(".end") {
                break;
            }
            if cmd.eq_ignore_ascii_case(".control") {
                let opening = SourceLine {
                    file: path.as_path().into(),
                    line: i + 1,
                };
                ControlBlock::commands(
                    cards.invocation,
                    &mut lines,
                    opening,
                    args,
                    |origin, text| {
                        let (cmd, args) = cards::split(&text);
                        // A bare write is a batch-mode no-op in the front end.
                        if (cmd.eq_ignore_ascii_case("write") && !args.is_empty())
                            || cmd.eq_ignore_ascii_case("wrdata")
                        {
                            let (file, _) = cards::file_arg(args)?;
                            paths
                                .push(destination(root, file, &cards.inputs, true).map_err(
                                    |e| format!("{origin}: .control {cmd} {file}: {e}"),
                                )?);
                        }
                        Ok(())
                    },
                )?;
            }
        }
    }
    Ok(())
}

pub(crate) struct BatchWrite {
    pub analysis: Option<cards::IncludeSite>,
    pub request: Request,
}

pub(crate) fn batch_writes(cards: &Cards, redirect: bool) -> Result<Vec<BatchWrite>> {
    let mut writes = Vec::new();
    collect(cards, &BTreeMap::new(), Some(&mut writes), redirect, true)?;
    Ok(writes)
}

pub(crate) fn requests(cards: &Cards, flags: &BTreeMap<String, String>) -> Result<Outputs> {
    collect(cards, flags, None, false, true)
}

pub(super) fn transient_requests(
    cards: &Cards,
    flags: &BTreeMap<String, String>,
    template: &crate::front::Template<'_>,
) -> Result<Outputs> {
    collect(cards, flags, None, false, template.has_deck_transient())
}

fn collect(
    cards: &Cards,
    flags: &BTreeMap<String, String>,
    mut batch: Option<&mut Vec<BatchWrite>>,
    redirect: bool,
    deck_tran: bool,
) -> Result<Outputs> {
    let mut outputs = Outputs::default();
    if let Some(path) = flags.get("--raw-out") {
        outputs.requests.push(Request {
            file: path.into(),
            append: false,
            format: Format::Raw(flags.contains_key("--raw-ascii")),
            vectors: Vec::new(),
            target: Target::Analysis,
        });
    }
    if !cards.control.present {
        return Ok(outputs);
    }
    let overridden = !outputs.requests.is_empty()
        || ["--probe", "--wave-out", "--instance", "--op-info"]
            .iter()
            .any(|k| flags.contains_key(*k));
    if batch.is_some() && !cards.spectre.is_empty() {
        return Ok(outputs);
    }
    let validate_only = !cards.spectre.is_empty() && cards.control.outputs.is_empty();
    let root = if overridden || validate_only {
        let netlist = zams_api::clean_canonicalize(Path::new(
            flags.get("--netlist").ok_or("missing --netlist")?,
        ))?;
        netlist.parent().ok_or("missing deck directory")?.to_owned()
    } else {
        zams_api::clean_canonicalize(&std::env::current_dir()?)?
    };
    if validate_only {
        mixed_destinations(cards, &root, &mut outputs.declared)?;
        return Ok(outputs);
    }
    let commands = commands(cards)?;
    let mut plots = cards.control.write_plots();
    let mut ascii = false;
    let mut append = false;
    let mut data = Wrdata::default();
    let runs: Vec<_> = cards.control.transient_sites(deck_tran).collect();
    let multiple_runs = cards.analysis.as_deref() == Some("tran") && runs.len() > 1;
    // The front end exposes the transient run ordinal as "alter" only
    // when no section epoch replaces it.
    let ambiguous_runs = multiple_runs
        && cards
            .lines
            .iter()
            .any(|line| cards::split(&line.text).0.eq_ignore_ascii_case(".alter"));
    let mut active = None;
    for (_, origin, output) in &cards.control.outputs {
        let Command { text, analysis } = commands
            .get(&(origin.file.clone(), origin.line))
            .ok_or_else(|| format!("{origin}: missing .control output"))?;
        if analysis.is_some() {
            active = analysis.as_ref();
        }
        // Reject any stale or changed command before it can select a file.
        let mut replay = ControlState::default();
        let mut input = [(origin.line - 1, text.as_str()), (origin.line, ".endc")].into_iter();
        replay.accept(&ControlBlock::read_with_invocation(
            cards.invocation,
            &mut input,
            origin.clone(),
            "",
            origin.file.parent().ok_or("missing deck directory")?,
        )?)?;
        if !matches!(replay.outputs.as_slice(), [(_, _, parsed)] if parsed == output) {
            return Err(format!("{origin}: .control output changed after parsing").into());
        }
        match output {
            ControlOutput::Quit => break,
            ControlOutput::Set(settings) if !overridden => {
                for (key, value) in settings {
                    match key.as_str() {
                        "filetype" => ascii = value.as_deref() == Some("ascii"),
                        "appendwrite" => append = true,
                        "wr_vecnames" => data.names = true,
                        "units" => {
                            data.radians = value.as_ref().map(|v| v.eq_ignore_ascii_case("radians"))
                        }
                        "wr_singlescale" => data.single = true,
                        "numdgt" => {
                            data.precision = value
                                .as_deref()
                                .ok_or("missing numdgt")?
                                .parse::<usize>()?
                                .min(32)
                        }
                        _ => {}
                    }
                }
            }
            ControlOutput::Unset(keys) if !overridden => {
                for key in keys {
                    match key.as_str() {
                        "filetype" => ascii = false,
                        "appendwrite" => append = false,
                        "wr_vecnames" => data.names = false,
                        "wr_singlescale" => data.single = false,
                        "numdgt" => data.precision = Wrdata::default().precision,
                        _ => {}
                    }
                }
            }
            ControlOutput::Write { file, vectors } | ControlOutput::Wrdata { file, vectors } => {
                // Consume one plot per write, including redirected outputs.
                // Sequential batch commands use their own analysis sites.
                let plot = plots.next();
                let cmd = cards::split(text).0;
                if overridden {
                    outputs.declared.push(
                        destination(&root, file, &cards.inputs, true)
                            .map_err(|e| format!("{origin}: .control {cmd} {file}: {e}"))?,
                    );
                    continue;
                }
                let format = if matches!(output, ControlOutput::Write { .. }) {
                    Format::Raw(ascii)
                } else {
                    Format::Data(data)
                };
                if let Some(writes) = &mut batch {
                    let suppressed = redirect && matches!(format, Format::Raw(_));
                    let file = destination(&root, file, &cards.inputs, suppressed)
                        .map_err(|e| format!("{origin}: .control {cmd} {file}: {e}"))?;
                    writes.push(BatchWrite {
                        analysis: active.map(|(_, site)| site.clone()),
                        request: Request {
                            file,
                            append,
                            format,
                            vectors: vectors.clone(),
                            target: Target::Analysis,
                        },
                    });
                    continue;
                }
                let mut target = Target::Analysis;
                match plot.ok_or("missing .control write site")? {
                    WritePlot::Default => {}
                    WritePlot::Noise(name) => {
                        if cards.analysis.as_deref() != Some("noise") {
                            continue;
                        }
                        target = Target::Noise(name);
                    }
                    WritePlot::Analysis(kind, site) => {
                        let analysis = cards.analysis.as_deref();
                        if kind == "op" && analysis == Some("dc") {
                            target = Target::Op;
                        } else if (kind == "run" && !deck_tran)
                            || (kind != "run" && analysis != Some(kind))
                        {
                            continue;
                        }
                        if ambiguous_runs {
                            return Err(format!(
                                "{origin}: cannot route multiple .control transient runs with .alter"
                            )
                            .into());
                        }
                        if multiple_runs {
                            let &(plot, _) = runs
                                .iter()
                                .find(|(_, run)| run.file == site.file && run.line == site.line)
                                .ok_or_else(|| {
                                    format!("{origin}: missing .control transient run")
                                })?;
                            target = Target::Transient(plot);
                        }
                    }
                }
                outputs.requests.push(Request {
                    file: destination(&root, file, &cards.inputs, false)
                        .map_err(|e| format!("{origin}: .control {cmd} {file}: {e}"))?,
                    append,
                    format,
                    vectors: vectors.clone(),
                    target,
                });
            }
            _ => {}
        }
    }
    Ok(outputs)
}

pub(crate) fn transient_config(
    deck: &crate::deck::LoadedDeck,
    circuit: &mut zams_solve::Circuit,
    trial: u64,
    solver: &crate::solver_options::SolverOptions,
) -> Result<zams_solve::Config> {
    let (dt, stop) = deck.tran.ok_or("missing .tran")?;
    if !dt.is_finite() || dt <= 0. || !stop.is_finite() || stop <= 0. {
        return Err("expected a positive finite .tran interval and stop time".into());
    }
    let mut config = deck.noise_config(circuit, &Default::default(), stop)?;
    circuit.set_adapter_mode(solver.preset.adapter_mode())?;
    config.policy_inputs = super::deck_policy_inputs(deck)?;
    solver.configure_analysis(&mut config);
    circuit.set_reduced_preset(solver.preset.configure_steps(
        &mut config,
        deck.tran_max_step(),
        &Default::default(),
    ));
    super::configure_measurements(deck, circuit, stop, &mut config)?;
    config.observe_trajectory_hash = crate::outcome::json();
    super::noise::seed_trial(&mut config, trial);
    Ok(config)
}

pub(crate) enum Observation<'a> {
    Step(&'a zams_solve::DenseStep),
    Sample(f64, &'a dyn Fn(zams_solve::Node) -> f64),
}

// Use the same print grid and dense interpolation as sim. A summary-only
// batch needs the point count and measurements, but no stored waveform.
pub(crate) fn transient(
    deck: &crate::deck::LoadedDeck,
    circuit: zams_solve::Circuit,
    config: zams_solve::Config,
    readings: &mut [crate::measure::Reading],
    mut terminals: Vec<zams_solve::Terminal>,
    mut observe: impl FnMut(Observation<'_>) -> Result<()>,
    mut emit: impl FnMut(f64, &zams_solve::Circuit, &dyn Fn(zams_solve::Node) -> f64) -> Result<()>,
) -> Result<()> {
    let (dt, stop) = deck.tran.ok_or("missing .tran")?;
    let resistances = deck.resistances(&circuit)?;
    let mut sim = super::start_transient(deck, circuit, config, &resistances)?;
    terminals.extend(crate::measure::terminal_probes(readings));
    sim.track_terminal_currents(&terminals)?;
    crate::measure::sample_at(readings, &sim.circuit, 0., &sim.x)?;
    // Capture the initial bias before releasing any startup clamps.
    if deck.tran_start == 0. {
        observe(Observation::Sample(0., &|n| sim.voltage(n)))?;
        emit(0., &sim.circuit, &|n| sim.voltage(n))?;
    }
    let jumps = super::prepare_transient(&mut sim, deck, &resistances)?;
    let grid = super::PrintGrid::new(deck.tran_start, dt, stop);
    let project = super::project_algebraic(deck, &sim);
    let mut index = grid.first_index();
    let mut finished = false;
    super::advance(
        &mut sim,
        deck,
        stop,
        &jumps,
        &resistances,
        readings,
        |sim, step, _, landing| {
            observe(Observation::Step(step))?;
            // TSTART can fall between solver endpoints. Include the boundary
            // so a late integral covers the entire requested window.
            if step.start < deck.tran_start && deck.tran_start < step.end {
                let u = (deck.tran_start - step.start) / (step.end - step.start);
                observe(Observation::Sample(deck.tran_start, &|n| {
                    step.node_at(n, u)
                }))?;
            }
            for (time, state) in crate::measure::accepted_samples(step, sim) {
                if time >= deck.tran_start {
                    observe(Observation::Sample(time, &|n| {
                        zams_solve::voltage(state, n)
                    }))?;
                }
            }
            while !finished {
                let (time, label) = grid.sample(index, &sim.config, &jumps);
                if time > step.end {
                    break;
                }
                let sample = super::PrintSample::at(
                    sim,
                    step,
                    time,
                    landing == super::Landing::ModulationJump,
                    project.then_some(&resistances),
                )?;
                emit(label, &sim.circuit, &|n| sample.node(n, None))?;
                finished = label == stop;
                index += 1;
            }
            Ok(())
        },
    )?;
    if !finished {
        return Err("missing transient endpoint".into());
    }
    super::observe_run(&sim, 0)
}

// A bare run expands only dot analyses, never the explicit commands from
// another control block. L3's control_sites only tracks tran and meas.
pub(crate) fn command_sites(cards: &Cards) -> Result<BTreeSet<cards::IncludeSite>> {
    let mut sites = BTreeSet::new();
    let mut sources = BTreeMap::new();
    for (_, opening) in &cards.control_blocks {
        let source = match sources.entry(&opening.file) {
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::btree_map::Entry::Vacant(e) => e.insert(source_text(&opening.file)?),
        };
        let mut lines = source.lines().enumerate().skip(opening.line);
        ControlBlock::commands(
            cards.invocation,
            &mut lines,
            opening.clone(),
            "",
            |origin, _| {
                sites.insert((origin.file, origin.line));
                Ok(())
            },
        )?;
    }
    Ok(sites)
}
