//! Deck analyses, sequential control execution and staged publication.
//! Only finished plots and committed samples are eligible for publication.
use crate::{
    cards::{self, Analysis, Cards, Directive, IncludeSite},
    deck::{DeckPlan, LoadedDeck},
    measure, outcome, output_path,
    result_envelope::{Report, Run},
    sim::control,
    solver_options::{self, SolverOptions, Surface},
    wave::raw::{self, Encoding, Format, RawAnalysis, RawPlot, Request, Sample, Target},
    Exit, Result, Scratch,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    io::{BufWriter, Cursor, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};
use zams_solve::{linear::Backend, Circuit, Complex64, DcopCache, SpiceLine};

mod bisection;
#[path = "control_vm/mod.rs"]
mod control_vm;
#[cfg(test)]
pub(crate) mod snapshot;
#[cfg(test)]
mod snapshot_tests;
pub(crate) use control_vm::{
    alter_args, alter_path, check_expression, check_vector_list, saved_vector, select_control,
    DeviceEdits, ExpressionTable, FrequencyData,
};

pub(crate) use crate::cli_support::deck_name;

pub fn handles(args: &[String]) -> bool {
    let Some(first) = args
        .iter()
        .find(|a| !crate::help::is_help(a) && *a != "--json")
    else {
        return args.iter().any(|a| a == "--json");
    };
    !matches!(first.as_str(), "--version" | "-V")
        && (deck_name(first)
            || matches!(
                first.as_str(),
                "--strict-dc-float" | "-b" | "--batch" | "-r" | "-o" | "--out" | "--json"
            )
            || first.starts_with("--out=")
            || first.starts_with("-o"))
}

use crate::machine::FileKind;

#[derive(Default, Clone)]
struct Options {
    workers: Option<usize>,
    validate: bool,
    json: bool,

    batch: bool,
    file: PathBuf,
    output: Vec<(FileKind, PathBuf)>,
    ascii: bool,
    overrides: BTreeMap<String, String>,
    transient: BTreeMap<String, String>,
}

impl Options {
    fn json_report(&self) -> bool {
        self.json || self.output.iter().any(|(kind, _)| *kind == FileKind::Json)
    }

    fn parse(&mut self, args: &[String]) -> Result<()> {
        let mut args = args.iter().map(String::as_str).peekable();
        // Older Xschem launchers translate -b FILE to sim --netlist FILE.
        if self.batch && args.peek() == Some(&"sim") {
            args.next();
        }
        while let Some(arg) = args.next() {
            match arg {
                "-b" | "--batch" => self.batch = true,
                "--ngspice-compat" | "--strict-dc-float" => {
                    if self.overrides.insert(arg.into(), "on".into()).is_some() {
                        return Err(format!("duplicate {arg}").into());
                    }
                }
                "--json" => self.json = true,
                "--threads" => {
                    let n = crate::analysis::worker_count(
                        "--threads",
                        args.next().ok_or("missing --threads")?,
                    )?;
                    if self.workers.replace(n).is_some() {
                        return Err("expected --threads 1..=256 or auto once".into());
                    }
                }
                "--raw-ascii" => self.ascii = true,
                flag if solver_options::positional_sim_option(solver_options::MODE, flag) => {
                    let value = args
                        .next()
                        .filter(|v| !v.starts_with("--"))
                        .ok_or_else(|| format!("missing value for {flag}"))?;
                    if self.transient.insert(flag.into(), value.into()).is_some() {
                        return Err(format!("duplicate {flag}").into());
                    }
                }
                "--temp" | "--set" | "--osdi" => {
                    let value = args
                        .next()
                        .filter(|v| !v.is_empty() && !v.starts_with("--"))
                        .ok_or_else(|| format!("missing value for {arg}"))?;
                    crate::collect_override(&mut self.overrides, arg.into(), value)?;
                }
                s if s == "-r"
                    || s == "--out"
                    || s.starts_with("--out=")
                    || s.starts_with("-o") =>
                {
                    let value = match s {
                        "-o" | "--out" | "-r" => args
                            .next()
                            .filter(|v| !v.starts_with('-'))
                            .ok_or_else(|| format!("missing file for {s}"))?,
                        _ => s.strip_prefix("--out=").unwrap_or(&s[2..]),
                    };
                    let file = PathBuf::from(value);
                    let kind = if s == "-r" {
                        FileKind::Raw
                    } else {
                        FileKind::parse(&file)?
                    };
                    if file == Path::new("-") || self.output.iter().any(|(_, other)| *other == file)
                    {
                        return Err("duplicate or invalid output path".into());
                    }
                    self.output.push((kind, file));
                }
                _ if arg.starts_with('-') => {
                    return Err(format!("unknown batch option {arg}").into())
                }
                _ if self.file.as_os_str().is_empty() => self.file = arg.into(),
                _ => return Err("expected one input deck".into()),
            }
        }
        if self.file.as_os_str().is_empty() {
            return Err("missing input deck (see --help)".into());
        }
        let mut paths = BTreeSet::new();
        for (_, file) in &self.output {
            if let Ok(path) = output_path(file) {
                if !paths.insert(path) {
                    return Err("duplicate output path".into());
                }
            }
        }
        Ok(())
    }
}

fn deck_inputs(path: &Path) -> BTreeSet<PathBuf> {
    let mut cards = Cards::default();
    let _ = Cards::load_root(&mut cards, path, Some("tran"), None);
    // A usage error can precede nport binding. Reserve file operands
    // from the available SPICE cards without fitting any networks.
    for line in &cards.lines {
        let (name, args) = cards::split(&line.text);
        if name.starts_with(['y', 'Y']) {
            if let (Some(origin), Ok(port)) = (&line.source, crate::touchstone::spice_args(args)) {
                if let Some(path) = cards::nport_path(port.file, origin)
                    .ok()
                    .and_then(|p| crate::source_text::canonicalize_input(&p).ok())
                {
                    cards.inputs.insert(path);
                }
            }
        }
    }
    // Guarded SPICE includes are opened only during point selection.
    if cards
        .lines
        .iter()
        .any(|l| cards::is_include(cards::split(&l.text).0))
    {
        let mut inputs = BTreeSet::new();
        let _ = crate::front::batch_analyses(&cards, &mut inputs, |_| {});
        cards.inputs.append(&mut inputs);
    }
    cards.inputs
}

fn protect_reports(inputs: &BTreeSet<PathBuf>) {
    outcome::report()
        .json_files
        .retain(|path| !inputs.contains(path));
}

// Argument errors can publish JSON before the normal deck load records inputs.
pub(super) fn protect_existing_reports(path: &Path) {
    if path.as_os_str().is_empty() {
        outcome::report().json_files.retain(|file| !file.exists());
    } else if outcome::report().json_files.iter().any(|f| f.exists()) {
        protect_reports(&deck_inputs(path));
    }
}

#[cfg(test)]
fn batch_cards(path: &Path) -> Result<Cards> {
    batch_cards_with_overrides(path, &BTreeMap::new())
}

fn batch_cards_with_overrides(path: &Path, flags: &BTreeMap<String, String>) -> Result<Cards> {
    if flags.contains_key("--set") || flags.contains_key("--temp") {
        protect_existing_reports(path);
    }
    let mut cards = Cards {
        pending_overrides: crate::deck::Overrides::parse(flags)?,
        invocation: cards::Invocation {
            sequential: true,
            command: None,
        },
        stream_rc: true,
        analysis: Some("tran".into()),
        ..Default::default()
    };
    let loaded = Cards::load_root(&mut cards, path, Some("tran"), None)
        .and_then(|_| crate::rc::stitch::substitute(&mut cards, &Default::default()));
    // Protect includes from the early error reporter, even when a later
    // card failed to parse before the batch plan was built.
    protect_reports(&cards.inputs);
    loaded?;
    Ok(cards)
}
pub(crate) fn validate(
    mut cards: Cards,
    path: &Path,
    checks: Option<crate::compat::ControlChecks>,
) -> Result<()> {
    cards.invocation.command = None;
    let opts = Options {
        file: path.into(),
        validate: true,
        ..Default::default()
    };
    let mut plan = BatchPlan::build(cards, &opts)?;
    plan.control_checks = checks;
    plan.execute(&mut Report::new("batch"), &mut Vec::new())
}
pub fn run(args: &[String]) -> Result<ExitCode> {
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(std::io::stdout(), "{}", crate::help::usage())?;
        return Ok(ExitCode::SUCCESS);
    }
    // Keep native model messages off the result channel, as sim does.
    let mut out = crate::result_output()?;
    let mut report = Report::new("batch");
    let mut opts = Options::default();
    if let Err(e) = opts.parse(args) {
        protect_existing_reports(&opts.file);
        return Err(e);
    }
    outcome::phase(Exit::Input);
    report.input = Some(opts.file.display().to_string());
    report.batch = opts.batch;
    let mut cards = batch_cards_with_overrides(&opts.file, &opts.overrides)?;
    cards.finish_overrides()?;
    let mut plan = BatchPlan::build(cards, &opts)?;
    // Before the plan exists, the common failure reporter owns -o JSON.
    // Once built, stage reports with all the other deck artifacts.
    outcome::report().json_files.clear();
    let mut plots = vec![];
    let result = plan.execute(&mut report, &mut plots);
    let complete = result.is_ok();
    if let Err(e) = result {
        // Preserve completed plots and classify the failed solve before
        // publishing either the full JSON file or the stdout preview.
        let mut outcome = outcome::report();
        if plan.failure != Exit::Exec || !outcome.record_orbit_error(e.as_ref()) {
            let exit = e
                .downcast_ref::<outcome::CliError>()
                .map_or(plan.failure, |e| e.0);
            outcome.record(exit, &e.to_string());
        }
        let _ = writeln!(std::io::stderr(), "zams: {e}");
        plots.retain(|p| {
            !p.samples.is_empty()
                || p.data.is_some() && (p.kind == FileKind::Data || !p.values.is_empty())
        });
    }
    for message in &report.diagnostics {
        outcome::report().record(Exit::Inconclusive, message);
        writeln!(std::io::stderr(), "zams: {message}")?;
    }
    for message in &report.warnings {
        outcome::report().diagnostic("WARNING", "warning", message);
    }
    outcome::phase(Exit::Output);
    if opts.json_report() && !plan.console.is_empty() {
        outcome::field(
            "console",
            crate::quoted(std::str::from_utf8(&plan.console)?),
        );
    }
    if let Err(e) = publish(
        &mut plots,
        &opts,
        &report,
        &plan.inputs,
        &plan.text,
        complete,
    ) {
        outcome::report().artifacts.clear();
        outcome::report().record(Exit::Output, &e.to_string());
        let _ = writeln!(std::io::stderr(), "zams: {e}");
    }
    if opts.json {
        writeln!(out, "{}", report.json())?;
    } else if outcome::json() {
        // CSV reserves stdout but carries neither control text nor measurements.
        if !opts.json_report() || outcome::report().exit == Exit::Output {
            let mut err = std::io::stderr().lock();
            err.write_all(&plan.console)?;
            if report
                .runs
                .iter()
                .any(|run| run.measurements.resolved().next().is_some())
            {
                write!(err, "{}", report.summary())?;
            }
        }
    } else {
        out.write_all(&plan.console)?;
        write!(out, "{}", report.summary())?;
    }
    Ok(ExitCode::SUCCESS)
}

pub fn demo(cards: Cards) -> Result<Report> {
    let mut report = Report::new("demo");
    BatchPlan::build(cards, &Options::default())?.execute(&mut report, &mut Vec::new())?;
    Ok(report)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum AxisKind {
    Scalar,
    Bias,
    Frequency,
    Time,
}

#[derive(Clone, Copy)]
enum SinkCapability {
    Table,
    TimeSeries,
    SingleTrace,
    ControlData,
}

impl FileKind {
    fn capability(self) -> SinkCapability {
        match self {
            Self::Raw | Self::Csv | Self::Npy | Self::Json => SinkCapability::Table,
            Self::Data => SinkCapability::ControlData,
            Self::Zwf => SinkCapability::TimeSeries,
            Self::Fst | Self::Vcd => SinkCapability::SingleTrace,
        }
    }
}

impl Analysis {
    // A cell's test bench cannot replace a grid supplied by the caller.
    // Otherwise an unscheduled analysis would silently disappear in batch
    // mode (or trigger the implicit operating point).
    pub(crate) fn check_cell_scope(
        self,
        at: Option<&zams_solve::SourceLine>,
        mut scheduled: impl Iterator<Item = Self>,
    ) -> Result<()> {
        if matches!(self, Self::Ac | Self::Dc | Self::Tran) && scheduled.any(|kind| kind == self) {
            return Ok(());
        }
        Err(crate::front::located_at(
            at,
            format!(
                "move the {} analysis from the subcircuit to the top level",
                self.name()
            ),
        )
        .into())
    }

    pub(crate) fn measurement_analysis(self) -> &'static str {
        measure::plot_analysis(self.name())
    }

    // These analyses populate the report table without a waveform grid.
    fn table_only(self) -> bool {
        matches!(
            self,
            Self::Stb | Self::Xf | Self::Hb | Self::Pss | Self::Pnoise | Self::Hbxf
        )
    }

    fn axis(self) -> AxisKind {
        match self {
            Self::Op | Self::Tf | Self::Sens => AxisKind::Scalar,
            Self::Dc => AxisKind::Bias,
            Self::Stb
            | Self::Xf
            | Self::Hb
            | Self::Pss
            | Self::Pnoise
            | Self::Hbxf
            | Self::Ac
            | Self::Sp
            | Self::Noise
            | Self::Four => AxisKind::Frequency,
            Self::Tran => AxisKind::Time,
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Stb => "stb",
            Self::Xf => "xf",
            Self::Hb => "hb",
            Self::Pss => "pss",
            Self::Pnoise => "pnoise",
            Self::Hbxf => "hbxf",
            Self::Tf => "tf",
            Self::Sens => "sens",
            Self::Four => "four",
            Self::Op => "op",
            Self::Dc => "dc",
            Self::Ac => "ac",
            Self::Noise => "noise",
            Self::Sp => "sp",
            Self::Tran => "tran",
        }
    }
}

struct Destination {
    kind: FileKind,
    request: Request,
}

struct AnalysisPlan {
    analysis: Analysis,
    dc_fallback: bool,
    index: usize,
    window: Option<usize>,
    measurements: Vec<usize>,
    writes: Vec<Destination>,
    spectre: Option<usize>,
    selection: Option<crate::spectre::BatchSelection>,
}

// A direct deck can project every .four card for a transient window in
// one pass. Keep the original runs and plots in card order, even for
// sweeps, by retaining only the later cards' spectra at each point.
#[derive(Default)]
struct FourierBatch {
    groups: BTreeMap<usize, BTreeMap<usize, usize>>,
    pending: BTreeMap<(usize, usize), Vec<crate::four::Spectrum>>,
    #[cfg(test)]
    solves: usize,
}

impl FourierBatch {
    fn prepare(&mut self, steps: &[AnalysisPlan], lines: &[SpiceLine]) -> Result<()> {
        let mut first = BTreeMap::new();
        for step in steps.iter().filter(|s| s.analysis == Analysis::Four) {
            let Some(window) = step.window else { continue };
            let text = &lines[step.index].text;
            // A Monte Carlo trial has its own circuit, even at the same point.
            if cards::scalar_option(text, "monte")?.is_some()
                || cards::scalar_option(&lines[window].text, "monte")?.is_some()
            {
                continue;
            }
            let leader = *first.entry(window).or_insert(step.index);
            // Use the same tokenizer as the .four reader, including V(p, n).
            let fields = crate::front::tokens(cards::split(text).1)
                .map_err(|e| crate::front::located(&lines[step.index], e))?;
            self.groups
                .entry(leader)
                .or_default()
                .insert(step.index, fields.len().saturating_sub(1));
        }
        self.groups.retain(|_, group| group.len() > 1);
        Ok(())
    }

    fn spectra(
        &mut self,
        index: usize,
        point: usize,
        solve: impl FnOnce() -> Result<Vec<crate::four::Spectrum>>,
    ) -> Result<Vec<crate::four::Spectrum>> {
        if let Some(spectra) = self.pending.remove(&(index, point)) {
            return Ok(spectra);
        }
        let mut spectra = solve()?;
        #[cfg(test)]
        {
            self.solves += 1;
        }
        if let Some(group) = self.groups.get(&index) {
            if spectra.len() != group.values().sum::<usize>() {
                return Err("inconsistent .four probe count".into());
            }
            for (&card, &width) in group.iter().skip(1).rev() {
                let later = spectra.split_off(spectra.len() - width);
                self.pending.insert((card, point), later);
            }
        }
        Ok(spectra)
    }
}

#[derive(Default)]
struct ControlCase {
    program: std::ops::Range<usize>,
    implicit: std::ops::Range<usize>,
    lines: std::ops::Range<usize>,
    dispatch: BTreeMap<IncludeSite, std::ops::Range<usize>>,
}

struct BatchPlan {
    solver: SolverOptions,
    search: Option<bisection::Search>,
    control_checks: Option<crate::compat::ControlChecks>,
    // Elaboration is deferred until each analysis and sweep point executes.
    failure: Exit,
    options: Options,
    text: BTreeMap<PathBuf, control_vm::Text>,
    console: Vec<u8>,
    cases: Vec<ControlCase>,
    cards: Cards,
    steps: Vec<AnalysisPlan>,
    templates: Vec<Cards>,
    directives: Vec<Directive>,
    schedule: Schedule,
    alter_start: usize,
    dcop: DcopCache,
    four: FourierBatch,
    orbits: zams_solve::OrbitCache,
    flags: BTreeMap<String, String>,
    inputs: BTreeSet<PathBuf>,
}

fn site(line: &SpiceLine) -> Option<IncludeSite> {
    line.source.as_ref().map(|s| (s.file.clone(), s.line))
}

impl AnalysisPlan {
    fn new(analysis: Analysis, index: usize) -> Self {
        Self {
            analysis,
            dc_fallback: analysis == Analysis::Op,
            index,
            window: None,
            measurements: vec![],
            writes: vec![],
            spectre: None,
            selection: None,
        }
    }

    fn measurement_analysis(&self) -> &'static str {
        if self.dc_fallback {
            "dc"
        } else {
            self.analysis.name()
        }
    }

    fn includes(&self, i: usize, directive: Directive) -> bool {
        match directive {
            Directive::Marker | Directive::Run | Directive::Reject => false,
            Directive::Measure => self.measurements.contains(&i),
            Directive::Execute(_) => i == self.index || Some(i) == self.window,
            Directive::Configure => true,
        }
    }
}

// Prefer the most recent exact match in a single run. An operating
// point can supply a DC measurement only when no DC sweep was run.
fn measurement_plot<T>(
    target: &str,
    plots: impl Iterator<Item = (usize, &'static str, T)>,
) -> Option<T> {
    plots
        .filter_map(|(index, kind, plot)| {
            let exact = target.eq_ignore_ascii_case(kind);
            (exact || (target.eq_ignore_ascii_case("dc") && kind == "op"))
                .then_some(((exact, index), plot))
        })
        .max_by_key(|(key, _)| *key)
        .map(|(_, plot)| plot)
}

// Group points with the same ordered set of analyses. This keeps repeated
// cards distinct and shares the normal analysis plan across sweep points.
#[derive(Default)]
pub(crate) struct Schedule {
    pub(crate) mixed: bool,
    pub(crate) ends: Vec<usize>,
    pub(crate) points: Vec<usize>,
    pub(crate) programs: Vec<Vec<(zams_solve::SourceLine, String)>>,
}

// Borrow the current span only for this execution. Neither a completed
// program nor an early error can leave a selection on the shared schedule.
struct StepRun<'a> {
    index: usize,
    active: Option<&'a std::ops::Range<usize>>,
}

impl StepRun<'_> {
    fn full(index: usize) -> Self {
        Self {
            index,
            active: None,
        }
    }
}

impl Schedule {
    pub(crate) fn record(&mut self, program: &[(zams_solve::SourceLine, String)]) {
        let index = self
            .programs
            .iter()
            .position(|p| p == program)
            .unwrap_or_else(|| {
                self.programs.push(program.to_vec());
                self.programs.len() - 1
            });
        self.points.push(index);
    }

    fn group(&self, index: usize) -> usize {
        self.ends.partition_point(|&end| end <= index)
    }

    fn select_span(&self, next: &mut usize) -> (usize, std::ops::Range<usize>) {
        let start = *next;
        let group = self.points[start];
        while self.points.get(*next) == Some(&group) {
            *next += 1;
        }
        (group, start..*next)
    }
}

// A guarded include can introduce any number of analyses. Keep the original
// circuit and its guards for per-point binding, and schedule only the selected
// directives, including repeated occurrences of the same physical card.
fn select_analyses(cards: &mut Cards) -> Result<Schedule> {
    let mut depth = cards::SpiceDepth::default();
    let mut guards = 0usize;
    let mut replacements = None;
    let deferred = cards.lines.iter().any(|line| {
        let cmd = cards::split(&line.text).0;
        if !depth.at_root(cmd) {
            return false;
        }
        // A single replacement can share a base plot. Repeated sweeps
        // need the complete, ordered analysis list of each selected case.
        if cmd.eq_ignore_ascii_case(".alter") && cards.control.alter_starts.is_empty() {
            replacements = Some(BTreeSet::new());
        } else if cmd.eq_ignore_ascii_case(".if") {
            guards += 1;
        } else if cmd.eq_ignore_ascii_case(".endif") {
            guards = guards.saturating_sub(1);
        }
        if let Some(seen) = &mut replacements {
            if let Directive::Execute(kind @ (Analysis::Dc | Analysis::Ac | Analysis::Tran)) =
                Directive::line(&line.text)
            {
                if !seen.insert(kind.name()) {
                    return true;
                }
            }
        }
        guards != 0 && (cards::is_include(cmd) || Directive::line(&line.text).scheduled())
    });
    let controls = std::mem::take(&mut cards.batch_schedule);
    if !controls.ends.is_empty() {
        return Ok(controls);
    }
    if (!deferred && controls.programs.is_empty())
        || !cards.spectre.is_empty()
        || !cards.spectre_batch.is_empty()
    {
        return Ok(Schedule::default());
    }
    // This pass precedes analysis-specific control plot selection.
    let analysis = cards.analysis.take();
    let mut inputs = BTreeSet::new();
    let mut groups: Vec<Vec<SpiceLine>> = Vec::new();
    let mut schedule = Schedule::default();
    let selection = crate::front::batch_analyses(cards, &mut inputs, |lines| {
        let program = controls
            .points
            .get(schedule.points.len())
            .map(|&i| &controls.programs[i]);
        let group = groups.iter().enumerate().position(|(i, g)| {
            program.is_none_or(|p| p == &schedule.programs[i])
                && g.iter()
                    .map(|l| (&l.source, &l.text))
                    .eq(lines.iter().map(|l| (&l.source, &l.text)))
        });
        schedule.points.push(group.unwrap_or_else(|| {
            if let Some(program) = program {
                schedule.programs.push(program.clone());
            }
            groups.push(lines);
            groups.len() - 1
        }));
    });
    cards.analysis = analysis;
    cards.inputs.append(&mut inputs);
    if outcome::active() {
        protect_reports(&cards.inputs);
    }
    selection?;
    if !controls.points.is_empty() && controls.points.len() != schedule.points.len() {
        return Err("conditional control grid mismatch".into());
    }
    cards.preloaded.batch_scheduled = true;
    cards.full_lines.take();
    let mut depth = cards::SpiceDepth::default();
    cards.lines.retain(|line| {
        !depth.at_root(cards::split(&line.text).0) || !Directive::line(&line.text).scheduled()
    });
    // The selected directives already include the applicable .alter edits.
    let start = cards
        .lines
        .iter()
        .position(|l| cards::split(&l.text).0.eq_ignore_ascii_case(".alter"))
        .unwrap_or(cards.lines.len());
    let mut end = start;
    for group in &groups {
        end += group.len();
        schedule.ends.push(end);
    }
    cards
        .lines
        .splice(start..start, groups.into_iter().flatten());
    Ok(schedule)
}

impl BatchPlan {
    // Mixed analyses are already lowered and have placeholder card indices.
    // Their group boundaries refer to step positions instead of SPICE lines.
    fn step_group(&self, i: usize) -> usize {
        self.schedule.group(if self.schedule.mixed {
            i
        } else {
            self.steps[i].index
        })
    }

    fn build(mut cards: Cards, opts: &Options) -> Result<Self> {
        // Resolve once for all points, even if this deck has no transient.
        let solver = Surface::BatchPlan.resolve(&opts.transient)?;
        let mut schedule = select_analyses(&mut cards)?;
        let search = bisection::Search::take(&mut cards)?;
        let mut steps: Vec<AnalysisPlan> = vec![];
        let mut sites = BTreeMap::new();
        let mut depth = cards::SpiceDepth::default();
        let mut cases = vec![ControlCase::default()];
        let grouped = !schedule.programs.is_empty();
        if grouped {
            // Each distinct selection owns its program and dispatch table.
            // An empty selection runs only this group's deck declarations.
            cases.clear();
            cards.control.program.clear();
            for mut program in schedule.programs.drain(..) {
                let start = cards.control.program.len();
                cards.control.program.append(&mut program);
                cases.push(ControlCase {
                    program: start..cards.control.program.len(),
                    ..Default::default()
                });
            }
        }
        let scoped = !cards.control.alter_starts.is_empty() && !cards.control.program.is_empty();
        let mut cell_analyses = Vec::new();
        let directives: Vec<_> = cards
            .lines
            .iter()
            .map(|line| {
                let directive = Directive::line(&line.text);
                if depth.at_root(cards::split(&line.text).0) {
                    return directive;
                }
                if let Directive::Execute(kind) = directive {
                    cell_analyses.push((kind, line.source.as_ref()));
                }
                Directive::Configure
            })
            .collect();
        // A shared program dispatches one command across all analysis groups.
        let control_group = |i| if grouped { schedule.group(i) } else { 0 };
        let run_groups: BTreeSet<_> = directives
            .iter()
            .enumerate()
            .filter(|(_, d)| matches!(d, Directive::Run))
            .map(|(i, _)| control_group(i))
            .collect();
        let commands = if !cards.control.program.is_empty() {
            cards
                .control
                .program
                .iter()
                .map(|(origin, _)| (origin.file.clone(), origin.line))
                .collect()
        } else if !cards.control_blocks.is_empty() {
            control::command_sites(&cards)?
        } else {
            BTreeSet::new()
        };
        // Keep every base sweep, then schedule one step for each additional
        // kind introduced by .alter. The overlay selects the card per case.
        let alter_start = cards
            .lines
            .iter()
            .position(|l| cards::split(&l.text).0.eq_ignore_ascii_case(".alter"))
            .unwrap_or(cards.lines.len());
        let mut declared = Vec::new();
        let shared = !grouped && !scoped && schedule.ends.len() > 1;
        let mut explicit = BTreeMap::<IncludeSite, Vec<usize>>::new();
        for (i, line) in cards.lines.iter().enumerate() {
            if let Directive::Execute(kind) = directives[i] {
                if let Some(site) = site(line).filter(|s| commands.contains(s)) {
                    if shared {
                        explicit.entry(site).or_default().push(i);
                    }
                } else if i < alter_start || !declared.iter().any(|&(k, _)| k == kind) {
                    declared.push((kind, i));
                }
            }
        }
        for (kind, at) in cell_analyses {
            kind.check_cell_scope(at, declared.iter().map(|&(kind, _)| kind))?;
        }
        // An explicit command in one section must not suppress the deck
        // schedule in another. Keep the implicit analyses in a common prefix.
        if scoped {
            steps.extend(declared.iter().map(|&(kind, i)| AnalysisPlan::new(kind, i)));
        }
        let mut global = Vec::new();
        let mut active = 0..0;
        for (index, line) in cards.lines.iter().enumerate() {
            let (cmd, args) = cards::split(&line.text);
            if scoped && cmd.eq_ignore_ascii_case(".alter") {
                let previous = cases.last_mut().unwrap();
                previous.lines.end = index;
                cases.push(ControlCase {
                    lines: index..cards.lines.len(),
                    ..Default::default()
                });
            }
            let command = site(line).filter(|s| commands.contains(s));
            let in_control = command.is_some();
            // The first occurrence owns the entire range for this site.
            if shared
                && command
                    .as_ref()
                    .is_some_and(|s| cases[0].dispatch.contains_key(s))
            {
                continue;
            }
            let group = control_group(index);
            let start = steps.len();
            match directives[index] {
                Directive::Run => {
                    steps.extend(
                        declared
                            .iter()
                            .filter(|&&(_, i)| control_group(i) == group)
                            .map(|&(kind, i)| AnalysisPlan::new(kind, i)),
                    );
                    if start == steps.len() {
                        return Err(crate::front::located(
                            line,
                            ".control run requires a deck analysis",
                        )
                        .into());
                    }
                }
                Directive::Execute(kind) => {
                    if !in_control
                        && (scoped
                            || run_groups.contains(&group)
                            || (index >= alter_start && !declared.contains(&(kind, index))))
                    {
                        continue;
                    }
                    if let Some(indices) = command.as_ref().and_then(|s| explicit.remove(s)) {
                        steps.extend(indices.into_iter().map(|i| AnalysisPlan::new(kind, i)));
                    } else {
                        steps.push(AnalysisPlan::new(kind, index));
                    }
                }
                Directive::Measure => {
                    let target = cards::lowercase(cards::split(args).0);
                    if in_control {
                        let group = &mut steps[active.clone()];
                        let Some(last) = group.last() else {
                            let reason = ".control meas must follow run or a matching analysis";
                            return Err(crate::front::located(line, reason).into());
                        };
                        let name = last.analysis.name();
                        let selected = measurement_plot(
                            &target,
                            group
                                .iter()
                                .enumerate()
                                .map(|(i, step)| (i, step.analysis.name(), i)),
                        );
                        let Some(i) = selected else {
                            let reason = format!(".control meas {target} must follow a matching analysis, active plot is {name}");
                            return Err(crate::front::located(line, reason).into());
                        };
                        group[i].measurements.push(index);
                    } else {
                        global.push((index, target));
                    }
                    continue;
                }
                Directive::Reject => {
                    let reason = format!(
                        "unsupported batch analysis {cmd}, run separately or remove the card"
                    );
                    return Err(crate::front::located(line, reason).into());
                }
                Directive::Marker | Directive::Configure => continue,
            }
            if let Some(site) = command {
                active = start..steps.len();
                let case = if grouped {
                    &mut cases[group]
                } else {
                    cases.last_mut().unwrap()
                };
                case.dispatch.insert(site, start..steps.len());
            }
            if let Some(s) = site(line) {
                sites.insert(s, steps.len() - 1);
            }
        }
        // Only a base sweep suppresses the OP fallback for a whole group.
        // An overlay sweep takes precedence just in its own case.
        let dc_groups: BTreeSet<_> = steps
            .iter()
            .filter(|s| s.analysis == Analysis::Dc && s.index < alter_start)
            .map(|s| schedule.group(s.index))
            .collect();
        for (index, analysis) in global {
            let group = schedule.group(index);
            let has_dc = dc_groups.contains(&group);
            let mut found = false;
            for step in &mut steps {
                if schedule.group(step.index) != group {
                    continue;
                }
                let matches = analysis == step.analysis.name()
                    || (analysis == "dc" && step.analysis == Analysis::Op && !has_dc);
                found |= matches;
                // Keep other deck measurement declarations through guard and
                // .alter selection. PARAM needs their names, but only the
                // matching plot will bind their operands.
                if matches || measure::declaration_only(&analysis, step.analysis.name()) {
                    step.measurements.push(index);
                }
            }
            if !found {
                return Err(crate::front::located(
                    &cards.lines[index],
                    format!(".meas {analysis} requires a matching analysis"),
                )
                .into());
            }
        }
        let mut start = 0;
        for (i, case) in cases.iter_mut().enumerate() {
            if grouped {
                let end = steps.partition_point(|s| schedule.group(s.index) <= i);
                case.implicit = start..end;
                start = end;
                continue;
            }
            let end = cards
                .control
                .alter_starts
                .get(i)
                .copied()
                .unwrap_or(cards.control.program.len());
            case.program = start..end;
            start = end;
        }
        // A mixed deck has already selected and lowered its analyses. Bind
        // their original sites to the VM just like ordinary SPICE directives.
        if !cards.spectre_batch.is_empty() || !cards.spectre.is_empty() {
            for point in &mut cards.spectre_templates {
                point
                    .mixed_option_origins
                    .clone_from(&cards.mixed_option_origins);
            }
            // Spectre templates already carry their .meas cards. Decide the
            // OP fallback per program and alter epoch after lowering sweeps.
            let epoch = |a: &crate::spectre::BatchAnalysis| {
                cards
                    .spectre_templates
                    .get(a.point?)?
                    .spectre
                    .first()?
                    .epoch
            };
            let total = cards.spectre_batch.len();
            let mut analyses = cards.spectre_batch.drain(..);
            let mut first = 0;
            for (group, case) in cases.iter_mut().enumerate() {
                let start = steps.len();
                let mut explicit = BTreeMap::<IncludeSite, Vec<AnalysisPlan>>::new();
                let end = if grouped { schedule.ends[group] } else { total };
                let dc_epochs: BTreeSet<_> = analyses.as_slice()[..end - first]
                    .iter()
                    .filter(|a| a.kind == Analysis::Dc)
                    .map(epoch)
                    .collect();
                for analysis in analyses.by_ref().take(end - first) {
                    let mut step = AnalysisPlan::new(analysis.kind, 0);
                    step.dc_fallback &= !dc_epochs.contains(&epoch(&analysis));
                    step.selection = analysis.selection;
                    step.spectre = analysis.point;
                    let site = (analysis.origin.file, analysis.origin.line);
                    if commands.contains(&site) {
                        explicit.entry(site).or_default().push(step);
                    } else {
                        steps.push(step);
                    }
                }
                first = end;
                let declared = start..steps.len();
                case.implicit = declared.clone();
                let dispatch = &mut case.dispatch;
                for (origin, text) in &cards.control.program[case.program.clone()] {
                    let site = (origin.file.clone(), origin.line);
                    if let Some(group) = explicit.remove(&site) {
                        let start = steps.len();
                        steps.extend(group);
                        dispatch.insert(site, start..steps.len());
                    } else if cards::split(text).0.eq_ignore_ascii_case("run")
                        && !dispatch.contains_key(&site)
                    {
                        if declared.is_empty() {
                            return Err(
                                format!("{origin}: .control run requires a deck analysis").into()
                            );
                        }
                        dispatch.insert(site, declared.clone());
                    }
                }
            }
        }
        if steps.is_empty() && cards.control.program.is_empty() {
            crate::front::warn_option_once(
                &cards,
                "no analysis declared, computing the operating point".into(),
            );
            steps.push(AnalysisPlan::new(Analysis::Op, 0));
        }
        let windows: Vec<_> = steps
            .iter()
            .filter(|s| s.analysis == Analysis::Tran)
            .map(|s| s.index)
            .collect();
        let mut window = None;
        for step in &mut steps {
            match step.analysis {
                Analysis::Tran => window = Some(step.index),
                Analysis::Four => {
                    let same_group = |&i: &usize| schedule.group(i) == schedule.group(step.index);
                    step.window = Some(
                        window
                            .filter(same_group)
                            .or_else(|| windows.iter().copied().find(same_group))
                            .ok_or_else(|| {
                                let reason = ".four requires a .tran analysis";
                                cards.lines.get(step.index).map_or_else(
                                    || reason.to_owned(),
                                    |line| crate::front::located(line, reason),
                                )
                            })?,
                    );
                }
                _ => {
                    // All bias solves need the same waveform defaults at t=0
                    // as the standalone readers, even for small-signal analyses.
                    step.window = declared.iter().rev().find_map(|&(kind, index)| {
                        (kind == Analysis::Tran
                            && schedule.group(index) == schedule.group(step.index))
                        .then_some(index)
                    });
                }
            }
        }
        Self::bind_outputs(&cards, opts, &mut steps, &sites)?;
        let times = windows.len();
        for step in &mut steps {
            // Bias and Fourier results accompany the trace in the report.
            step.writes.retain(|dest| {
                !(times > 0
                    && matches!(step.analysis, Analysis::Op | Analysis::Four)
                    && matches!(
                        dest.kind.capability(),
                        SinkCapability::SingleTrace | SinkCapability::TimeSeries
                    ))
            });
            for dest in &step.writes {
                let axis = step.analysis.axis();
                let valid = match dest.kind.capability() {
                    SinkCapability::Table => true,
                    SinkCapability::TimeSeries => axis == AxisKind::Time,
                    SinkCapability::SingleTrace => axis == AxisKind::Time && times == 1,
                    SinkCapability::ControlData => matches!(
                        step.analysis,
                        Analysis::Op | Analysis::Ac | Analysis::Dc | Analysis::Tran
                    ),
                };
                if !valid {
                    return Err(format!("cannot write .{} to {} (trace formats require .tran time_s, VCD and FST require one trace). Use RAW or CSV",step.analysis.name(),dest.request.file.display()).into());
                }
            }
        }
        let implicit = if scoped { declared.len() } else { steps.len() };
        if !grouped {
            for case in &mut cases {
                case.implicit = 0..implicit;
            }
        }
        Ok(Self {
            solver,
            failure: Exit::Input,
            options: opts.clone(),
            text: Default::default(),
            console: vec![],
            cases,
            inputs: cards.inputs.clone(),
            templates: std::mem::take(&mut cards.spectre_templates),
            cards,
            steps,
            directives,
            schedule,
            alter_start,
            search,
            control_checks: None,
            dcop: DcopCache::new(),
            four: FourierBatch::default(),
            orbits: Default::default(),
            flags: opts.overrides.clone(),
        })
    }

    fn bind_outputs(
        cards: &Cards,
        opts: &Options,
        steps: &mut [AnalysisPlan],
        sites: &BTreeMap<IncludeSite, usize>,
    ) -> Result<()> {
        let scripted = !cards.control.program.is_empty();
        let writes = if scripted {
            vec![]
        } else {
            control::batch_writes(cards, !opts.output.is_empty())?
        };
        let mut output = opts.output.clone();
        if opts.batch
            && output.is_empty()
            && !cards.control.program.iter().any(|(_, text)| {
                let (cmd, args) = cards::split(text);
                cmd.eq_ignore_ascii_case("write") && !args.is_empty()
            })
            && !writes
                .iter()
                .any(|w| matches!(w.request.format, Format::Raw(_)))
        {
            let name = opts.file.file_name().ok_or("missing deck filename")?;
            output.push((FileKind::Raw, Path::new(name).with_extension("raw")));
        }
        for mut write in writes {
            let index = write
                .analysis
                .as_ref()
                .and_then(|s| sites.get(s))
                .copied()
                .unwrap_or(steps.len() - 1);
            let kind = match &mut write.request.format {
                Format::Data(_) => FileKind::Data,
                Format::Raw(ascii) => {
                    *ascii |= opts.ascii;
                    if let Some((kind, file)) = output
                        .iter()
                        .find(|(k, _)| *k == FileKind::Raw)
                        .or(output.first())
                    {
                        if *kind != FileKind::Raw {
                            continue;
                        }
                        // A redirect changes the filename, retaining deck vector
                        // selection and encoding for each requested plot.
                        write.request.file = file.clone();
                        write.request.append = index != 0
                            || steps[index].writes.iter().any(|d| d.kind == FileKind::Raw);
                    }
                    FileKind::Raw
                }
            };
            steps[index].writes.push(Destination {
                kind,
                request: write.request,
            });
        }
        for (kind, file) in output
            .into_iter()
            .filter(|(kind, _)| *kind != FileKind::Json)
        {
            for (i, step) in steps.iter_mut().enumerate() {
                if step
                    .writes
                    .iter()
                    .any(|d| d.kind == kind && d.request.file == file)
                {
                    continue;
                }
                step.writes.push(Destination {
                    kind,
                    request: Request {
                        file: file.clone(),
                        append: i != 0,
                        vectors: vec![],
                        format: Format::Raw(opts.ascii),
                        target: Target::Analysis,
                    },
                });
            }
        }
        Ok(())
    }

    fn execute(&mut self, report: &mut Report, plots: &mut Vec<Plot>) -> Result<()> {
        let lines = std::mem::take(&mut self.cards.lines);
        if self.search.is_some()
            && (self.steps.len() != 1 || !self.cards.control.program.is_empty())
        {
            return Err("bisection requires one analysis".into());
        }
        if !self.cards.control.program.is_empty() {
            return control_vm::execute(self, &lines, report, plots);
        }
        // Control commands can change the circuit between runs. An .alter
        // replacement can change the window or probe list per case.
        // Lowered Spectre sweep points own their cards and use a placeholder
        // index even when the shared deck has no Spectre cards left.
        if !self.cards.control.present
            && self.cards.spectre.is_empty()
            && self.steps.iter().all(|step| step.spectre.is_none())
            && !self.directives[self.alter_start..]
                .iter()
                .any(|d| matches!(d, Directive::Execute(Analysis::Four | Analysis::Tran)))
        {
            self.four.prepare(&self.steps, &lines)?;
        }
        for i in 0..self.steps.len() {
            self.execute_step(StepRun::full(i), &lines, report, plots, None)?;
        }
        Ok(())
    }

    fn execute_step(
        &mut self,
        run: StepRun<'_>,
        lines: &[SpiceLine],
        report: &mut Report,
        plots: &mut Vec<Plot>,
        mut vm: Option<&mut control_vm::State>,
    ) -> Result<()> {
        let i = run.index;
        self.failure = Exit::Input;
        if let Some(state) = &mut vm {
            state.begin_step(self.steps[i].analysis);
        }
        let scoped = self.steps[i].spectre;
        let spice = scoped.is_none() && self.cards.spectre.is_empty();
        let step = &self.steps[i];
        let kind = step.analysis;
        let analysis = step.measurement_analysis();
        // Isolate repeated sweeps and transient windows. The front end
        // still binds parameters, sources and .meas expressions per point.
        // A prior analysis may have requested an expanded reference.
        self.cards.full_lines.take();
        self.cards.analysis = Some(analysis.into());
        self.cards.alter_analysis = None;
        self.cards.op_sweep_cases.clear();
        self.cards.invocation.command = None;
        let mut restore = None;
        if let Some(index) = scoped {
            // A fast-axis guard or a control loop can revisit this template.
            // Keep the unedited lines for the next run of the same arm.
            let root = &mut self.templates[index];
            std::mem::swap(&mut self.cards, root);
            if vm.is_some() {
                std::mem::swap(&mut root.control, &mut self.cards.control);
            }
            restore = Some((index, self.cards.lines.clone(), vm.is_some()));
            self.cards.lines.splice(..0, lines.iter().cloned());
        } else {
            let carrier = if matches!(kind, Analysis::Pnoise | Analysis::Hbxf) {
                self.directives[..step.index]
                    .iter()
                    .enumerate()
                    .rfind(|(i, d)| {
                        matches!(d, Directive::Execute(Analysis::Hb | Analysis::Pss))
                            && self.schedule.group(*i) == self.schedule.group(step.index)
                    })
                    .map(|(i, _)| i)
            } else {
                None
            };
            // A local script only needs the base and its own overlay. The
            // original ordinal travels separately so we can skip unrelated
            // declarations before lowering rows, DC grids and Monte Carlo.
            let overlay = match self.cards.alter_case {
                None => self.alter_start..lines.len(),
                Some(0) => 0..0,
                Some(case) => self.cases[case].lines.clone(),
            };
            if kind == Analysis::Op && !step.measurements.is_empty() {
                // A single step represents all DC sweeps added by .alter.
                // Keep the original ordinals even with a case-local script.
                let mut ordinal = 0;
                for i in overlay.clone() {
                    if cards::split(&lines[i].text)
                        .0
                        .eq_ignore_ascii_case(".alter")
                    {
                        ordinal += 1;
                    } else if matches!(self.directives[i], Directive::Execute(Analysis::Dc)) {
                        self.cards
                            .op_sweep_cases
                            .insert(self.cards.alter_case.unwrap_or(ordinal));
                    }
                }
            }
            let four = self.four.groups.get(&step.index);
            self.cards.lines = (0..self.alter_start)
                .chain(overlay)
                .filter(|&i| match self.directives[i] {
                    Directive::Execute(replacement) if i >= self.alter_start => {
                        // Explicit commands are individual invocations, even
                        // if two in the same section use the same analysis.
                        if let Some(case) = self.cards.alter_case {
                            if site(&lines[i])
                                .is_some_and(|s| self.cases[case].dispatch.contains_key(&s))
                            {
                                return step.includes(i, self.directives[i]);
                            }
                        }
                        replacement == kind
                            || (replacement == Analysis::Tran && step.window.is_some())
                    }
                    directive => {
                        carrier == Some(i)
                            || step.includes(i, directive)
                            || four.is_some_and(|group| group.contains_key(&i))
                    }
                })
                .map(|i| lines[i].clone())
                .collect();
        }
        let mut monte = None;
        if spice {
            let mut declarations = 0;
            for line in &mut self.cards.lines {
                let Directive::Execute(declared) = Directive::line(&line.text) else {
                    continue;
                };
                declarations += usize::from(declared == kind);
                if cards::split(&line.text).0.eq_ignore_ascii_case(".pss") {
                    let (args, harms) =
                        cards::take_scalar_option(cards::split(&line.text).1, "harms")?;
                    let k = harms
                        .ok_or_else(|| crate::front::located(line, ".pss requires harms=1..31"))?;
                    line.text = format!(".hb {args} harmonics={k}");
                }
                let (before, count) = cards::take_scalar_option(&line.text, "monte")
                    .map_err(|e| crate::front::located(line, e))?;
                let bias_window =
                    declared == Analysis::Tran && !matches!(kind, Analysis::Tran | Analysis::Four);
                if let Some(count) = count {
                    let n = count
                        .parse::<u64>()
                        .ok()
                        .filter(|n| *n > 0)
                        .ok_or_else(|| {
                            crate::front::located(line, "expected monte=N, N positive")
                        })?;
                    if !bias_window && monte.replace(n).is_some() {
                        return Err(crate::front::located(line, "duplicate monte").into());
                    }
                    let body = before.trim();
                    let body = body
                        .rsplit_once(char::is_whitespace)
                        .filter(|(_, last)| last.eq_ignore_ascii_case("sweep"))
                        .map_or(body, |(args, _)| args.trim_end());
                    line.text = if body.eq_ignore_ascii_case(".dc") {
                        ".op".into()
                    } else {
                        body.into()
                    };
                }
                if bias_window {
                    // Borrow timing only. UIC belongs to transient startup.
                    let args = crate::front::Startup::default()
                        .spice(cards::split(&line.text).1, line.source.as_ref())
                        .map_err(|e| crate::front::located(line, e))?;
                    line.text = format!(".tran {args}");
                }
            }
            if monte.is_some() && declarations > 1 {
                return Err("cannot replace a Monte Carlo analysis in an .alter case".into());
            }
            self.cards.rows =
                crate::rows::hspice(&mut self.cards.lines, Some(analysis), Default::default())?;
            self.cards.override_data_columns();
        }
        // Like the input lines, the index of deferred .model bodies must
        // start fresh each time the control program replays its edits.
        let original_bins = self.cards.preloaded.bins.clone();
        let original = if let Some(state) = &vm {
            state
                .configure(&mut self.cards)?
                .map(|templates| std::mem::replace(&mut self.cards.spectre, templates))
        } else {
            None
        };
        let result = self.execute_analysis(run, lines, report, plots, vm, monte);
        self.cards.preloaded.bins = original_bins;
        if let Some(original) = original {
            self.cards.spectre = original;
        }
        if let Some((index, lines, control)) = restore {
            self.cards.lines = lines;
            let root = &mut self.templates[index];
            if control {
                std::mem::swap(&mut root.control, &mut self.cards.control);
            }
            std::mem::swap(&mut self.cards, root);
        }
        result
    }

    fn execute_analysis(
        &mut self,
        run: StepRun<'_>,
        lines: &[SpiceLine],
        report: &mut Report,
        plots: &mut Vec<Plot>,
        mut vm: Option<&mut control_vm::State>,
        monte: Option<u64>,
    ) -> Result<()> {
        let step = &self.steps[run.index];
        let group = self.step_group(run.index);
        let kind = step.analysis;
        let analysis = step.measurement_analysis();
        self.cards.dc_resistor = None;
        let shared_axis = if kind == Analysis::Dc {
            batch_dc_grid(&mut self.cards, vm.is_some())?
        } else {
            None
        };
        let kind = if kind == Analysis::Dc
            && (monte.is_some() && self.cards.lines.iter().any(|l| l.text == ".op")
                || self
                    .cards
                    .rows
                    .as_ref()
                    .is_some_and(|rows| rows.standalone_dc_table))
        {
            Analysis::Op
        } else {
            kind
        };
        // A synthesized OP can share index zero with a leading .alter.
        // Select cases only for declarations strictly after the marker,
        // matching the lowered .op or .hb for .dc sweep monte or .pss.
        if step.index > self.alter_start {
            let lowered = if self.cards.spectre.is_empty() && kind == Analysis::Pss {
                Analysis::Hb
            } else {
                kind
            };
            let mut cases = self
                .cards
                .lines
                .iter()
                .skip_while(|line| !cards::split(&line.text).0.eq_ignore_ascii_case(".alter"));
            if !cases.any(
                |line| matches!(Directive::line(&line.text), Directive::Execute(k) if k == lowered),
            ) {
                if self.cards.alter_case.is_some() {
                    // This deck analysis was introduced in a different case.
                    return Ok(());
                }
                return Err(format!("no matching .alter case for .{}", kind.name()).into());
            }
            self.cards.alter_analysis = Some(lowered);
        }
        let mut plan = DeckPlan::new(&self.cards, &self.flags, None)?;
        plan.batch_has_tran = self.steps.iter().any(|s| s.analysis == Analysis::Tran);
        plan.saves = self.cards.saves_for(kind.name());
        if let Some(state) = &vm {
            plan.saves.extend_control(&state.saves);
        }
        if kind == Analysis::Op
            && !plan.saves.requested()
            && !self
                .steps
                .iter()
                .enumerate()
                .any(|(i, s)| s.analysis == Analysis::Dc && self.step_group(i) == group)
        {
            plan.saves = self.cards.saves_for("dc");
        }
        if !matches!(kind, Analysis::Tran | Analysis::Four) {
            plan.line_domain = crate::mtline::Domain::Frequency;
        }
        let trials = monte.unwrap_or(1);
        let points = plan.template.point_count();
        crate::limits::trials(points, trials)?;
        if monte.is_some() && plan.template.axes().iter().any(|axis| axis == "monte") {
            return Err("duplicate sweep axis monte".into());
        }
        if (points > 1 || trials > 1)
            && step
                .writes
                .iter()
                .any(|d| matches!(d.kind.capability(), SinkCapability::SingleTrace))
        {
            return Err("VCD and FST require one transient trace, use ZWF for a sweep".into());
        }
        let mut next_curve = 0;
        // A rebuilt outer DC axis still belongs to one plot per trial.
        // Stage each partial run until its last inner curve has been solved.
        let mut nested = BTreeMap::<u64, (Run, Vec<Plot>)>::new();
        // Key each settled state by its exact successor. If a guard
        // excludes that point the state is dropped, even across a gap.
        let mut histories = BTreeMap::new();
        // Jump directly to this program's points unless DC lowering
        // expanded a single choice into multiple inner samples.
        let span = run
            .active
            .filter(|_| step.selection.is_none() && points == self.schedule.points.len());
        let mut choices = self
            .schedule
            .points
            .iter()
            .enumerate()
            .skip(span.map_or(0, |r| r.start));
        let range = step
            .selection
            .as_ref()
            .and_then(|s| plan.template.batch_range(s))
            .or_else(|| span.cloned())
            .unwrap_or(0..points);
        let mut next = range.start;
        while next < range.end {
            let point = next;
            let mut history = histories.remove(&point);
            let parameter = if kind == Analysis::Dc {
                plan.template.parameter_curve(point, false)?
            } else {
                None
            };
            let rebuild = if let Some(axis) = shared_axis.as_deref() {
                let len = plan.template.inner_axis_len(point, axis)?;
                Some((axis, point..point + len))
            } else {
                plan.template.dc_curve(point)?
            };
            // A rebuilt DC curve still belongs to one outer sweep point.
            if self.schedule.ends.len() > 1 && point >= next_curve {
                next_curve = rebuild.as_ref().map_or(point + 1, |(_, range)| range.end);
                let (index, &choice) =
                    choices.next().ok_or("conditional analysis grid mismatch")?;
                if choice != group || run.active.is_some_and(|r| !r.contains(&index)) {
                    next = next_curve;
                    continue;
                }
            }
            let outer = if kind == Analysis::Dc && vm.is_some() {
                plan.template.dc_outer(point)?
            } else {
                None
            };
            // Validation must visit every sample, even for one measured curve.
            next = if self.options.validate {
                point + 1
            } else if let Some(curve) = &parameter {
                curve.next
            } else {
                rebuild.as_ref().map_or(point + 1, |(_, range)| range.end)
            };
            if let Some(selection) = &step.selection {
                if !plan.template.batch_selected(point, selection)? {
                    continue;
                }
            }
            let successor = if kind == Analysis::Op && monte.is_none() {
                plan.template.sweep_successor(point)?
            } else {
                None
            };
            if successor.is_some() {
                history.get_or_insert_default();
            }
            let mut run_point = |trial: u64,
                                 mut deck: LoadedDeck,
                                 run_index: usize,
                                 plots: &mut Vec<Plot>,
                                 failure: &mut Exit|
             -> Result<Option<(Run, LoadedDeck)>> {
                if let Some(curve) = &parameter {
                    curve.bind(&mut deck)?;
                } else if let Some((axis, _)) = rebuild {
                    let at = deck
                        .coordinates
                        .remove(axis)
                        .ok_or("missing DC coordinate")?;
                    // The per-case grid consumes the .dc card. Preserve the
                    // physical scale for plot and control-vector binding.
                    if shared_axis.is_none() {
                        deck.dc_list = Some(crate::deck::DcList {
                            source: axis.into(),
                            label: "source_value".into(),
                            values: vec![at],
                            parameter: false,
                        });
                    }
                }
                if matches!(kind, Analysis::Tran | Analysis::Four) {
                    if self.solver.preset == solver_options::Preset::Vx {
                        crate::sim::noise::reject_unsupported(&deck, "--preset vx")?;
                    }
                    self.solver
                        .configure_deck(&mut deck, &self.options.transient)?;
                }
                deck.retain_zero_capacitance =
                    kind == Analysis::Sens && deck.sens.as_ref().and_then(|s| s.sweep).is_some();
                // Batch reads the solver directly, without a scalar stream adapter.
                deck.transient_probes =
                    (kind == Analysis::Tran).then_some(crate::deck::TransientProbes::Batch);
                self.inputs.extend(deck.inputs.iter().cloned());
                if kind == Analysis::Dc {
                    if let Some(axis) = &deck.dc {
                        crate::limits::dc(axis, deck.dc2.as_ref())?;
                    }
                    if rebuild.is_none() && parameter.is_none() {
                        deck.set_dc_start().map_err(|e| {
                            lines.get(step.index).map_or_else(
                                || e.to_string(),
                                |line| crate::front::located(line, format!("{}: {e}", line.text)),
                            )
                        })?;
                    }
                }
                if self.options.validate {
                    plan.validate_models(point, &deck)?;
                } else if kind == Analysis::Tran && deck.options.contains_key("trannoise_fmax") {
                    crate::periodic::noise::validate_models(&deck)?;
                }
                if kind == Analysis::Pnoise && deck.rf.hb_readouts.contains_key("pnoise") {
                    crate::analysis::promote_pnoise_card(&mut deck);
                }
                let mut circuit = if kind == Analysis::Sens {
                    deck.sensitivity_circuit()?
                } else {
                    deck.circuit()?
                };
                if matches!(kind, Analysis::Tran | Analysis::Four) {
                    self.dcop.clear();
                } else if self.steps.len() > 1
                    && !matches!(
                        kind,
                        Analysis::Hb | Analysis::Pss | Analysis::Pnoise | Analysis::Hbxf
                    )
                {
                    attach_dcop(&mut self.dcop, &deck, &mut circuit);
                }
                if kind == Analysis::Ac
                    && vm
                        .as_ref()
                        .map_or(self.options.batch, |v| v.phase_radians())
                {
                    for m in &mut deck.measures {
                        m.phase_radians();
                    }
                }
                if vm.is_some() {
                    prune_stale_saves(&mut deck, &circuit);
                }
                control::check_bindings(&self.cards, &deck, &circuit)?;
                check_analysis_bindings(kind, &deck, &circuit).map_err(|e| {
                    if kind == Analysis::Tf {
                        let origin = self
                            .cards
                            .lines
                            .iter()
                            .find(|line| {
                                crate::cards::split(&line.text)
                                    .0
                                    .eq_ignore_ascii_case(".tf")
                            })
                            .and_then(|line| line.source.as_ref());
                        return crate::front::located_at(origin, format!(".tf: {e}")).into();
                    }
                    e
                })?;
                if !deck.soa.is_empty() {
                    crate::soa::validate_assertions(&deck, &circuit, plan.batch_has_tran)?;
                    let transient = matches!(kind, Analysis::Tran | Analysis::Four);
                    if let Some(state) = &mut vm {
                        state.observe_assertions(&deck, transient);
                    }
                }
                let pending = match (&mut vm, kind) {
                    (Some(state), Analysis::Tran) => state.prepare_tran(&mut deck, &circuit)?,
                    _ => Vec::new(),
                };
                let json_file = self
                    .options
                    .output
                    .iter()
                    .any(|(k, _)| *k == FileKind::Json);
                let outer_value = if let Some((axis, _)) = outer {
                    Some(
                        deck.coordinates
                            .remove(axis)
                            .ok_or("missing outer DC coordinate")?,
                    )
                } else {
                    None
                };
                let readings = measure::start_deck(&deck, analysis, &circuit)?;
                let (mut run, prior) = nested.remove(&trial).unwrap_or_else(|| {
                    (
                        Run {
                            analysis: kind.name(),
                            table: crate::analysis::Table::batch(self.options.json || json_file),
                            coordinates: deck.coordinates.clone(),
                            ..Run::default()
                        },
                        Vec::new(),
                    )
                });
                // AC output binding can solve and cache the bias, including
                // for implicit device reads in the control plot.
                let writes = || step.writes.iter().map(|w| &w.request);
                if kind == Analysis::Ac {
                    if self.options.validate {
                        deck.bind_float_policy(&mut circuit, kind, &self.flags, writes())?;
                    } else {
                        deck.plan_floats(&mut circuit, kind, &self.flags, writes())?;
                    }
                }
                if step.writes.is_empty()
                    && deck.saves.requested()
                    && matches!(
                        kind,
                        Analysis::Op | Analysis::Dc | Analysis::Ac | Analysis::Tran
                    )
                {
                    let labels = deck.saves.selected(&deck, &circuit);
                    if kind != Analysis::Ac {
                        crate::analysis::op::Signals::bind(
                            &deck,
                            &circuit,
                            &[],
                            &labels.iter().map(String::as_str).collect::<Vec<_>>(),
                        )?;
                    } else {
                        for label in labels {
                            crate::analysis::op::AcOutput::bind(&deck, &circuit, &label, None)
                                .map_err(|e| deck.saves.error(&label, e))?;
                        }
                    }
                }
                if self.options.validate {
                    if let Some(checks) = &self.control_checks {
                        checks.check(&deck, &circuit)?;
                    }
                    return Ok(None);
                }
                let workers = self
                    .options
                    .workers
                    .unwrap_or_else(|| vm.as_ref().map_or(1, |s| s.workers));
                if crate::outcome::json() {
                    crate::outcome::report().threads = Some(workers);
                }
                // Keep script settings and validation above, but only account
                // for and store a live plot when this solve produces one.
                let mut vm = vm.as_deref_mut().filter(|_| !kind.table_only());
                let start = plots.len();
                for dest in &step.writes {
                    let mut plot = Plot::new(dest, kind, &deck, &circuit, run_index, point)?;
                    // Only the first trial at the first corner may replace a file.
                    plot.append |= trial > 0;
                    if let Some(state) = &vm {
                        // Capture filetype at run time, including for implicit -r plots.
                        if state.ascii && dest.kind == FileKind::Raw {
                            plot.encoding = Encoding::Ascii;
                        }
                        plot.start_control_raw(&dest.request, run_index, &deck, &circuit)?;
                        plot.append |= start > 0;
                    }
                    plots.push(plot);
                }
                let mut selected = vec![];
                let mut solve_end = plots.len();
                if let Some(state) = &mut vm {
                    selected = deck.saves.selected(&deck, &circuit);
                    plots.push(state.capture(&deck, &circuit, kind, run_index, &selected)?);
                    // A native tran reading is accumulated on accepted steps.
                    // Keep the plot metadata for meas and destroy, but omit
                    // its grid from the solver if no command can read it.
                    let capture =
                        kind != Analysis::Tran || state.needs_tran_vectors(&deck, pending.len());
                    if capture {
                        solve_end += 1;
                    }
                    if prior.is_empty() {
                        let json_columns = if json_file { selected.len() + 1 } else { 0 };
                        state.reserve_plots(&plots[start..], &deck, capture, json_columns)?;
                    }
                }
                if let Some((axis, _)) = outer {
                    let sweep = raw::dc_axis(&deck, axis)?;
                    for plot in &mut plots[start..] {
                        let RawAnalysis::Dc(_, ref mut second) = plot.analysis else {
                            return Err("expected DC plot".into());
                        };
                        *second = Some(sweep);
                    }
                }
                *failure = Exit::Exec;
                if kind != Analysis::Ac {
                    deck.plan_floats(&mut circuit, kind, &self.flags, writes())?;
                }
                let readings = solve(
                    &deck,
                    circuit,
                    kind,
                    readings,
                    &mut plots[start..solve_end],
                    &mut run,
                    SolveContext {
                        plan: &plan,
                        solver: &self.solver,
                        four: (&mut self.four, step.index, point),
                        json_file,
                        orbits: &mut self.orbits,
                        inputs: &mut self.inputs,
                        trial: monte.map(|_| trial),
                        history: history.as_mut(),
                        rebuild: rebuild.clone(),
                        parameter: parameter.as_ref(),
                        outer_value,
                        workers,
                        vm: vm.as_deref_mut(),
                    },
                )?;

                // Deck cards are unconditional. Control commands only publish
                // a value if execution actually reaches them on this plot.
                let (cards, control) = readings.split_at(readings.len() - pending.len());
                if let Some(state) = &mut vm {
                    state.account_samples(&plots[start..])?;
                }
                if let (Some((axis, end)), Some(value)) = (outer, outer_value) {
                    run.measurements
                        .record_slice(cards, &format!("{axis}={value}"));
                    for (mut previous, plot) in prior.into_iter().zip(&mut plots[start..]) {
                        if previous.labels != plot.labels || previous.analysis != plot.analysis {
                            return Err("inconsistent nested DC plot columns".into());
                        }
                        // The first curve determines whether to append. Only
                        // the final curve knows the run number across trials.
                        previous.samples.append(&mut plot.samples);
                        plot.samples = previous.samples;
                        plot.append = previous.append;
                    }
                    if next < end {
                        nested.insert(trial, (run, plots.split_off(start)));
                        return Ok(None);
                    }
                } else {
                    run.measurements.record(cards);
                }
                if let Some(state) = &mut vm {
                    let (case, step) =
                        plan.template.control_point(point, shared_axis.as_deref())?;
                    state.store(
                        plots.pop().unwrap(),
                        &deck,
                        &run,
                        (
                            run_index,
                            start,
                            control_vm::SweepPoint { case, step, trial },
                        ),
                        selected,
                        pending.into_iter().zip(control),
                    );
                }
                report.orbit_solves = self.orbits.solves();
                Ok(Some((run, deck)))
            };
            for trial in 0..trials {
                self.failure = Exit::Input;
                let deck = if monte.is_some() {
                    let mut die = plan.point_for_run(point, trial, &plan.models)?;
                    die.coordinates.insert("monte".into(), trial as f64);
                    die
                } else {
                    plan.point(point, &plan.models)?
                };
                let run_index = report.runs.len();
                let mut evaluate = |deck, waves: &mut Vec<Plot>| {
                    // The VM appends a private capture after the named plots.
                    // An early return can bypass state.store(), leaving that
                    // capture with samples but no publication destination.
                    let outputs = waves.len() + step.writes.len();
                    let result = run_point(trial, deck, run_index, waves, &mut self.failure);
                    if result.is_err() {
                        waves.truncate(outputs);
                    }
                    result
                };
                let run = if let Some(search) = &self.search {
                    let bracket = search.bind(&deck)?;
                    if self.options.validate {
                        evaluate(deck, plots)?
                    } else {
                        drop(deck);
                        let (run, waves) =
                            search.solve(bracket, &plan, point, monte.map(|_| trial), evaluate)?;
                        plots.extend(waves);
                        Some(run)
                    }
                } else {
                    evaluate(deck, plots)?
                };
                let Some((mut run, deck)) = run else { continue };
                // Publishing checks also sets the process verdict. Only the
                // selected trial owns a run, even for an exact endpoint hit.
                if !deck.soa.is_empty() && matches!(kind, Analysis::Tran | Analysis::Four) {
                    run.soa = crate::soa::batch(&deck, Some(run_index))?;
                }
                for reason in run.measurements.diagnostics() {
                    report
                        .diagnostics
                        .push(crate::result_envelope::measurement_diagnostic(
                            report.runs.len(),
                            &run.coordinates,
                            reason,
                        ));
                }
                for warning in self.cards.option_warnings.lock().unwrap().iter() {
                    if !report.warnings.contains(warning) {
                        report.warnings.push(warning.clone())
                    }
                }
                report.runs.push(run);
            }
            if let (Some(next), Some(history)) = (successor, history) {
                histories.insert(next, history);
            }
        }
        Ok(())
    }
}

fn batch_dc_grid(cards: &mut Cards, control: bool) -> Result<Option<String>> {
    // The usual batch path keeps .dc metadata and appends one shared
    // innermost .step. A replacement .dc can have a different source,
    // range or LIST in each case. Let the DC front end lower it after
    // overlay selection, as it does for standalone DC sweeps.
    let mut dc = cards.lines.iter().filter_map(|line| {
        let (cmd, args) = cards::split(&line.text);
        cmd.eq_ignore_ascii_case(".dc").then_some(args)
    });
    if let Some(args) = dc.next() {
        let fields = crate::front::comma_fields(args)?;
        let outer_temp = fields.len() == 8
            && !fields[1].eq_ignore_ascii_case("list")
            && fields[4].eq_ignore_ascii_case("temp");
        if outer_temp
            || crate::front::dc_resistor_pair(&fields)
            // Keep a hierarchical outer source on the DC path. A separate
            // batch .step would look for the unexpanded name at top level.
            || (crate::front::mixed_dc_axes(&fields) && (control || fields[4].contains('.')))
            || dc.clone().next().is_some()
        {
            // As for a shared .dc temp, the explicit temperature sweep
            // supersedes any .temp list when every case uses it.
            if std::iter::once(args)
                .chain(dc)
                .all(|args| cards::positional(args).0.eq_ignore_ascii_case("temp"))
            {
                cards
                    .lines
                    .retain(|line| !cards::split(&line.text).0.eq_ignore_ascii_case(".temp"));
            }
            cards.invocation.command = Some("dc");
            return Ok(None);
        }
    }
    crate::analysis::rebuild_grid(cards)
}

// These analyses have their own probes even when no waveform was requested.
// Resolve them for each elaborated point while failures still identify the deck.
fn check_analysis_bindings(kind: Analysis, deck: &LoadedDeck, circuit: &Circuit) -> Result<()> {
    match kind {
        Analysis::Hb | Analysis::Pss | Analysis::Pnoise | Analysis::Hbxf => {
            let (fund, k) = deck
                .rf
                .hb
                .ok_or("driven periodic analysis requires a preceding HB or PSS carrier")?;
            if deck.rf.hb_autonomous || deck.rf.fund2.is_some() {
                return Err("embedded HB and PSS require a driven single-tone carrier".into());
            }
            circuit.check_hb_drive(fund, k)?;
            let readout = match kind {
                Analysis::Pnoise => Some("hbnoise"),
                Analysis::Hbxf => Some("hbxf"),
                _ => None,
            };
            if let Some(key) = readout {
                let probe = deck
                    .rf
                    .hb_readouts
                    .get(key)
                    .and_then(|c| c.probe.as_ref())
                    .ok_or("missing periodic output")?;
                deck.resolve_pair(probe, circuit)?;
                crate::analysis::prepare_sweep(deck, key, &BTreeMap::new())?;
            } else {
                for signal in deck.saves.hb_probes(deck, circuit) {
                    deck.resolve_pair(&signal, circuit)
                        .map_err(|e| deck.saves.error(&signal, e))?;
                }
            }
        }
        Analysis::Stb => {
            let stb = deck.stb.as_ref().ok_or("missing .stb sweep")?;
            for name in stb.probe.split(',') {
                circuit.xf_source(name)?;
            }
        }
        Analysis::Xf => {
            let ([p, n], _) = deck.rf.xf.as_ref().ok_or("missing .xf sweep")?;
            zams_solve::SensOutput::Voltage(p.clone(), n.clone()).resolve(circuit)?;
        }
        Analysis::Four => {
            let (_, stop) = deck.tran.ok_or(".four requires .tran")?;
            for request in &deck.four {
                request.bind(deck, circuit, stop)?;
            }
        }
        Analysis::Tf => {
            deck.check_tf(circuit)?;
        }
        Analysis::Noise => {
            deck.noise
                .as_ref()
                .ok_or("missing .noise sweep")?
                .resolve_output(circuit)?;
        }
        Analysis::Sens => {
            crate::analysis::sens::resolve_output(deck, circuit)?;
        }
        Analysis::Sp if deck.rf.mixed_mode || deck.rf.noise == Some(true) => {
            return Err(crate::front::located_at(
                deck.rf.sweep_origin.as_ref(),
                "unsupported batch analysis sp, use zams sp for mixed-mode and noise parameters",
            )
            .into());
        }
        _ => {}
    }
    Ok(())
}

fn attach_dcop(dcop: &mut DcopCache, deck: &LoadedDeck, circuit: &mut Circuit) {
    dcop.set_context(&context(deck));
    dcop.attach(circuit);
}
fn context(deck: &LoadedDeck) -> Vec<u8> {
    // Coordinates include the .alter ordinal. Keep unused
    // parameters distinct even when the stamps are identical.
    let mut context = Vec::new();
    for map in [&deck.coordinates, &deck.parameters] {
        context.extend(map.len().to_le_bytes());
        for (name, value) in map {
            context.extend(name.len().to_le_bytes());
            context.extend(name.as_bytes());
            context.extend(value.to_le_bytes());
        }
    }
    context
}

fn prune_stale_saves(deck: &mut LoadedDeck, circuit: &Circuit) {
    // A control "save all" list can include stale hierarchical
    // probes from an alternate PDK layout. Warn on absent instances.
    // Explicit dot saves and invalid parameters remain strict.
    if deck.saves.has_wildcards() && !deck.saves.control_labels.is_empty() {
        let mut saves = std::mem::take(&mut deck.saves);
        saves.labels.retain(|label| {
            if !saves.control_labels.contains(label) {
                return true;
            }
            let site = &saves.origins[label];
            let Ok(raw::Observable::Device { device, .. }) = raw::Observable::parse(label) else {
                return true;
            };
            let Ok(key) = deck.element_name(&device) else {
                return true;
            };
            if device.contains('.')
                && crate::analysis::op::DeviceIndex::get(deck, circuit, key).is_none()
            {
                let _ = writeln!(
                    std::io::stderr(),
                    "warning: {site} {label}: no such device, omitting from save all"
                );
                return false;
            }
            true
        });
        deck.saves = saves;
    }
}

struct SolveContext<'a> {
    solver: &'a SolverOptions,
    json_file: bool,
    four: (&'a mut FourierBatch, usize, usize),
    orbits: &'a mut zams_solve::OrbitCache,
    inputs: &'a mut BTreeSet<PathBuf>,
    trial: Option<u64>,
    history: Option<&'a mut crate::analysis::RebuiltDc>,
    rebuild: Option<(&'a str, std::ops::Range<usize>)>,
    parameter: Option<&'a crate::front::ParameterCurve<'a>>,
    outer_value: Option<f64>,
    plan: &'a DeckPlan<'a>,
    workers: usize,
    vm: Option<&'a mut control_vm::State>,
}

fn record_spectra(
    spectra: &[crate::four::Spectrum],
    run: &mut Run,
    plots: &mut [Plot],
) -> Result<()> {
    let labels = ["amplitude", "phase_deg", "thd_percent"];
    run.table.columns(
        std::iter::once("frequency_hz")
            .chain(labels)
            .map(String::from),
    )?;
    for plot in &mut *plots {
        plot.labels = labels.map(String::from).into();
    }
    for spectrum in spectra {
        run.results
            .push((format!("thd_percent({})", spectrum.label), spectrum.thd));
        for (k, hz, amp, phase) in spectrum.harmonics() {
            run.points += 1;
            run.results.push((format!("h{k}({})", spectrum.label), amp));
            let row = [hz, amp, phase, spectrum.thd];
            run.table.sample(row);
            for plot in &mut *plots {
                plot.samples.extend(row.map(Sample::Real));
            }
        }
    }
    Ok(())
}

fn solve<'a>(
    deck: &'a LoadedDeck,
    mut circuit: Circuit,
    kind: Analysis,
    mut readings: Vec<measure::Reading<'a>>,
    plots: &mut [Plot],
    run: &mut Run,
    SolveContext {
        plan,
        solver,
        four: (four, index, point),
        json_file,
        workers,
        orbits,
        inputs,
        trial,
        history,
        rebuild,
        parameter,
        outer_value,
        mut vm,
    }: SolveContext,
) -> Result<Vec<measure::Reading<'a>>> {
    circuit.set_osdi_workers(workers);
    match kind {
        Analysis::Stb
        | Analysis::Xf
        | Analysis::Hb
        | Analysis::Pss
        | Analysis::Pnoise
        | Analysis::Hbxf => {
            orbits.set_context(&context(deck));
            run.points =
                crate::analysis::embedded(deck, &circuit, kind, workers, orbits, &mut run.table)?;
        }
        Analysis::Tf => {
            let tf = crate::analysis::transfer(deck, &circuit)?;
            run.points = 1;
            run.results.extend([
                ("gain".into(), tf.gain),
                ("rin".into(), tf.r_in),
                ("rout".into(), tf.r_out),
            ]);
            for plot in plots {
                plot.labels = run.results.iter().map(|(key, _)| key.clone()).collect();
                plot.samples
                    .extend(run.results.iter().map(|(_, v)| Sample::Real(*v)));
            }
        }
        Analysis::Sens => {
            let ac = deck.sens.as_ref().and_then(|s| s.sweep).is_some();
            let result = crate::analysis::sens::solve(deck, &circuit, &BTreeMap::new(), 1, ac)?;
            let labels: Vec<_> = result
                .parameters
                .iter()
                .map(|(name, _)| crate::analysis::sens::parameter_label(deck, name))
                .collect();
            run.points = result.points.len();
            for p in result.points {
                for (name, d) in labels.iter().zip(&p.derivatives) {
                    if let Some(hz) = p.frequency_hz {
                        run.results.extend([
                            (format!("real({name})@{hz}"), d.re),
                            (format!("imag({name})@{hz}"), d.im),
                        ]);
                    } else {
                        run.results.push((name.clone(), d.re));
                    }
                }
                for plot in &mut *plots {
                    if plot.labels.is_empty() {
                        plot.labels = labels.clone();
                    }
                    if let Some(hz) = p.frequency_hz {
                        plot.samples.push(Sample::Real(hz));
                    }
                    plot.samples.extend(p.derivatives.iter().map(|d| {
                        if ac {
                            Sample::Complex(d.re, d.im)
                        } else {
                            Sample::Real(d.re)
                        }
                    }));
                }
            }
        }
        Analysis::Four => {
            let (_, stop) = deck.tran.ok_or(".four requires .tran")?;
            let spectra = four.spectra(index, point, || {
                crate::analysis::four_spectra(deck, circuit, &BTreeMap::new(), false, stop)
            })?;
            record_spectra(&spectra, run, plots)?;
        }
        Analysis::Tran => {
            // JSON uses the deck selection even when no waveform file is requested.
            let mut table = if run.table.json {
                let labels = deck.saves.selected(deck, &circuit);
                let selected = labels.iter().map(String::as_str).collect::<Vec<_>>();
                let signals = crate::analysis::op::Signals::bind(deck, &circuit, &[], &selected)?;
                run.table.columns(
                    std::iter::once("time_s".into()).chain(signals.names.iter().cloned()),
                )?;
                let values = vec![0.; signals.names.len()];
                Some((signals, values))
            } else {
                None
            };
            let mut state = (table.is_some() || plots.iter().any(|p| p.bias.is_some()))
                .then(|| circuit.initial());
            let mut config =
                control::transient_config(deck, &mut circuit, trial.unwrap_or(0), solver)?;
            config.osdi_workers = workers;
            let mut projections = vm
                .as_mut()
                .map(|vm| vm.projections(deck, &circuit, &mut config))
                .transpose()?
                .unwrap_or_default();
            let terminals = table
                .iter()
                .map(|(signals, _)| signals)
                .chain(plots.iter().filter_map(|p| p.bias.as_ref()))
                .flat_map(|signals| signals.terminals())
                .collect();
            control::transient(
                deck,
                circuit,
                config,
                &mut readings,
                terminals,
                |observation| {
                    if let Some(state) = &mut vm {
                        state.observe(observation, &mut projections)?;
                    }
                    Ok(())
                },
                |time, c, read| {
                    run.points += 1;
                    if json_file || run.points <= crate::machine::PREVIEW_ROWS {
                        if let (Some((signals, values)), Some(x)) = (&mut table, &mut state) {
                            signals.sample_from(c, x, time, read, values)?;
                            run.table
                                .sample(std::iter::once(time).chain(values.iter().copied()));
                        }
                    }
                    for plot in &mut *plots {
                        let nodes = plot
                            .nodes
                            .iter()
                            .map(|&raw::BoundSignal(p, n, law)| law.value(read(p) - read(n)));
                        if let Some(data) =
                            plot.data.as_mut().filter(|_| plot.kind == FileKind::Raw)
                        {
                            plot.values.clear();
                            plot.values.push(time);
                            plot.values.extend(nodes);
                            data.row(&plot.values)?;
                            continue;
                        }
                        plot.samples.push(Sample::Real(time));
                        if let (Some(signals), Some(x)) = (&plot.bias, &mut state) {
                            signals.sample_from(c, x, time, read, &mut plot.values)?;
                            plot.samples
                                .extend(plot.values.iter().copied().map(Sample::Real));
                        } else {
                            plot.samples.extend(nodes.map(Sample::Real));
                        }
                    }
                    Ok(())
                },
            )?;
            if let Some(state) = vm {
                state.finish_projections(projections);
            }
        }
        Analysis::Op | Analysis::Dc => {
            let resistances = deck.resistances(&circuit)?;
            let labels = if run.table.json {
                deck.saves.selected(deck, &circuit)
            } else {
                Vec::new()
            };
            let selected = labels.iter().map(String::as_str).collect::<Vec<_>>();
            let mut signals = if selected.is_empty() {
                crate::analysis::op::Signals::default()
            } else {
                crate::analysis::op::Signals::bind(deck, &circuit, &[], &selected)?
            };
            let mut values = vec![0.; signals.names.len()];
            let axes: &[&str] = if kind == Analysis::Op {
                &[]
            } else if deck.dc2.is_some() || outer_value.is_some() {
                &crate::analysis::NESTED_COLUMNS
            } else {
                &[deck
                    .dc_list
                    .as_ref()
                    .map_or("source_value", |list| list.label.as_str())]
            };
            run.table.columns(
                axes.iter()
                    .map(|&name| name.to_owned())
                    .chain(signals.names.iter().cloned()),
            )?;
            let mut sample = |readings: &mut [measure::Reading],
                              axes: &[f64],
                              x: &[f64],
                              c: &Circuit,
                              point: Option<&LoadedDeck>|
             -> Result<()> {
                let at = axes.first().copied().unwrap_or(0.);
                let pair;
                let axes = if let Some(value) = outer_value {
                    pair = [at, value];
                    &pair[..]
                } else {
                    axes
                };
                if let Some(point) = point {
                    // A temperature guard can remove a device, changing both
                    // node indices and the set of input files along the curve.
                    inputs.extend(point.inputs.iter().cloned());
                    for m in readings {
                        m.sample_rebuilt(point, c, at, x)
                            .map_err(outcome::input_source)?;
                    }
                } else {
                    crate::measure::sample_at(readings, c, at, x)?;
                }
                run.points += 1;

                if run.table.json && !values.is_empty() {
                    if let Some(point) = point {
                        signals = crate::analysis::op::Signals::bind(point, c, &[], &selected)?;
                    }
                    signals.sample_dc(c, x, axes, &mut values)?;
                    // Measurements and RAW use the fast axis first. Tables
                    // list coordinates from the outer to the inner sweep.
                    run.table.sample(axes.iter().rev().chain(&values).copied());
                }
                for plot in &mut *plots {
                    let signals = plot.bias.as_mut().ok_or("missing bias signals")?;
                    if let Some(point) = point {
                        // MOS thresholds and resistor laws belong to this temperature.
                        signals.rebind(point, c)?;
                    }
                    signals.sample_dc(c, x, axes, &mut plot.values)?;
                    plot.samples
                        .extend(axes.iter().chain(&plot.values).copied().map(Sample::Real));
                }
                Ok(())
            };
            if kind == Analysis::Op {
                let x = match history {
                    Some(history) => history.solve(deck, &mut circuit, None, &mut None)?,
                    None => resistances.operating_point(&mut circuit, 0., None, None)?,
                };
                sample(&mut readings, &[], &x, &circuit, None)?;
            } else if let Some(curve) = parameter {
                curve.run(
                    (deck, circuit),
                    workers,
                    &mut None,
                    |i| {
                        if let Some(trial) = trial {
                            plan.point_for_run(i, trial, &plan.models)
                        } else {
                            plan.point(i, &plan.models)
                        }
                        .map_err(outcome::input_source)
                    },
                    |t, x, c, point| sample(&mut readings, &[t], x, &c, Some(point)),
                )?;
            } else if let Some((axis, points)) = rebuild {
                crate::analysis::rebuild_dc(
                    plan,
                    axis,
                    points,
                    trial,
                    workers,
                    |t, x, c, point| sample(&mut readings, &[t], x, c, Some(point)),
                )?;
            } else if let (Some(inner), Some(outer)) = (&deck.dc, &deck.dc2) {
                let result = circuit.dc_sweep_nested(
                    &deck.solver_axis(inner),
                    &deck.solver_axis(outer),
                    &Backend::Auto,
                );
                let points = resistances.sweep_result(result, &circuit)?;
                // Preserve the deck coordinates even for multiplied current sources.
                let columns = inner.values()?;
                let rows = outer.values()?;
                if columns.len().checked_mul(rows.len()) != Some(points.len()) {
                    return Err("current multiplier changed the nested DC grid size".into());
                }
                for (index, (row, bias)) in points.chunks(columns.len()).zip(rows).enumerate() {
                    if index > 0 {
                        readings = measure::start_deck(deck, "dc", &circuit)?;
                    }
                    for (point, &value) in row.iter().zip(&columns) {
                        resistances.check(0., &point.x)?;
                        deck.check_swept_bias(&circuit, &point.x)?;
                        sample(&mut readings, &[value, bias], &point.x, &circuit, None)?;
                    }
                    run.measurements
                        .record_slice(&readings, &format!("{}={bias}", outer.source));
                }
                readings.clear();
            } else {
                let values;
                let (source, grid) = if let Some(list) = &deck.dc_list {
                    (&list.source, &list.values)
                } else {
                    let dc = deck.dc.as_ref().ok_or("missing .dc sweep")?;
                    values = dc.values()?;
                    (&dc.source, &values)
                };
                crate::analysis::single_dc(
                    deck,
                    &mut circuit,
                    &resistances,
                    source,
                    grid,
                    &mut None,
                    |bias, x, c| sample(&mut readings, &[bias], x, c, None),
                )?;
            }
        }
        Analysis::Sp => {
            let freqs = crate::analysis::prepare_sweep(deck, "sp", &BTreeMap::new())?;
            deck.resistances(&circuit)?.check_implicit_dc(&circuit)?;
            let points = circuit.port_sweep_scattering(&freqs, workers, &Backend::Auto)?;
            run.points = points.len();
            // An open circuit may have no Z matrix. Publish a representation
            // only when the conversion exists across the entire grid.
            let y = points.iter().all(|p| p.y.is_some());
            let z = points.iter().all(|p| p.z.is_some());
            let n = deck.rf.analyzed_ports().len();
            let mut labels = Vec::new();
            for (prefix, available) in [("s", true), ("y", y), ("z", z)] {
                if available {
                    for i in 1..=n {
                        for j in 1..=n {
                            labels.push(format!("{prefix}_{i}_{j}"));
                        }
                    }
                }
            }
            if run.table.json {
                run.table.columns(
                    std::iter::once("frequency_hz".into()).chain(
                        labels
                            .iter()
                            .flat_map(|label| [format!("real({label})"), format!("imag({label})")]),
                    ),
                )?;
            }
            for plot in &mut *plots {
                plot.labels.clone_from(&labels);
                plot.custom = Some(control_vm::RawSchema::ports(&labels));
            }
            for point in &points {
                let values = std::iter::once(&point.s)
                    .chain(point.y.as_ref().filter(|_| y))
                    .chain(point.z.as_ref().filter(|_| z))
                    .flatten()
                    .flatten();
                run.table.sample(
                    std::iter::once(point.frequency_hz)
                        .chain(values.clone().flat_map(|v| [v.re, v.im])),
                );
                for plot in &mut *plots {
                    plot.samples.push(Sample::Real(point.frequency_hz));
                    plot.samples
                        .extend(values.clone().map(|v| Sample::Complex(v.re, v.im)));
                }
            }
        }
        Analysis::Noise => {
            let freqs = crate::analysis::prepare_sweep(deck, "noise", &BTreeMap::new())?;
            let card = deck.noise.as_ref().ok_or("missing .noise sweep")?;
            let output = card.resolve_output(&circuit)?;
            deck.resistances(&circuit)?.check_implicit_dc(&circuit)?;
            let points = circuit.noise_sweep_with_workers(
                &freqs,
                output,
                &card.input,
                workers,
                &Backend::Auto,
            )?;
            run.points = points.len();
            run.table
                .columns(["frequency_hz", "output_psd", "input_psd"].map(String::from))?;
            for point in points {
                run.table
                    .sample([point.frequency_hz, point.output_psd, point.input_psd]);
                for plot in &mut *plots {
                    // SPICE RAW uses amplitude densities. Tabular outputs
                    // follow the standalone noise command's power spectra.
                    let mut spectra = [point.output_psd, point.input_psd];
                    if plot.kind == FileKind::Raw {
                        spectra = spectra.map(f64::sqrt);
                    }
                    plot.samples.push(Sample::Real(point.frequency_hz));
                    plot.samples.extend(spectra.map(Sample::Real));
                }
            }
        }
        Analysis::Ac => {
            let freqs = crate::analysis::prepare_sweep(deck, "ac", &BTreeMap::new())?;
            deck.resistances(&circuit)?.check_implicit_dc(&circuit)?;
            let points =
                circuit.map_ac_frequencies(&freqs, None, workers, &Backend::Auto, |p| p)?;
            run.points = points.len();
            let mut labels = if run.table.json {
                deck.saves.selected(deck, &circuit)
            } else {
                Vec::new()
            };
            let mut nodes = Vec::with_capacity(labels.len());
            for label in &mut labels {
                nodes.push(crate::analysis::op::AcOutput::bind(
                    deck, &circuit, label, None,
                )?);
                *label = raw::Observable::parse(label)?.canonical_name();
            }
            run.table.columns(crate::analysis::ac_columns(&labels))?;
            for point in points {
                run.table.sample(
                    std::iter::once(point.frequency_hz).chain(nodes.iter().flat_map(|n| {
                        crate::analysis::phasor_row(point.frequency_hz, n.sample(&point))
                            .into_iter()
                            .skip(1)
                    })),
                );
                for m in &mut *readings {
                    m.record_ac(point.frequency_hz, m.at_ac(&point));
                }
                for plot in &mut *plots {
                    plot.samples.push(Sample::Real(point.frequency_hz));
                    plot.samples.extend(plot.ac.iter().map(|signal| {
                        let z = signal.sample(&point);
                        Sample::Complex(z.re, z.im)
                    }));
                }
            }
        }
    }
    Ok(readings)
}

struct Plot {
    file: PathBuf,
    kind: FileKind,
    append: bool,
    control_case: Option<usize>,
    title: String,
    analysis: RawAnalysis,
    dc_label: Option<String>,
    encoding: Encoding,
    labels: Vec<String>,
    nodes: Vec<raw::BoundSignal>,
    ac: Vec<crate::analysis::op::AcOutput>,
    bias: Option<crate::analysis::op::Signals>,
    values: Vec<f64>,
    coordinates: BTreeMap<String, f64>,
    samples: Vec<Sample>,
    data: Option<raw::Plots<Cursor<Vec<u8>>>>,
    custom: Option<control_vm::RawSchema>,
}

impl Plot {
    fn empty_raw(analysis: RawAnalysis, title: String, coordinates: BTreeMap<String, f64>) -> Self {
        Self {
            file: PathBuf::new(),
            kind: FileKind::Raw,
            append: false,
            control_case: None,
            title,
            analysis,
            dc_label: None,
            encoding: Encoding::Binary,
            labels: vec![],
            nodes: vec![],
            ac: vec![],
            bias: None,
            values: vec![],
            coordinates,
            samples: vec![],
            data: None,
            custom: None,
        }
    }

    fn store_ports(&mut self, points: &[zams_solve::PortPoint]) {
        // A representation must exist across the whole grid. An open
        // circuit, for example, may have no Z matrix.
        let y = points.iter().all(|p| p.y.is_some());
        let z = points.iter().all(|p| p.z.is_some());
        let n = points.first().map_or(0, |p| p.s.len());
        for (prefix, available) in [("s", true), ("y", y), ("z", z)] {
            if available {
                for i in 1..=n {
                    for j in 1..=n {
                        self.labels.push(format!("{prefix}_{i}_{j}"));
                    }
                }
            }
        }
        self.custom = Some(control_vm::RawSchema::ports(&self.labels));
        for point in points {
            self.samples.push(Sample::Real(point.frequency_hz));
            let matrices = std::iter::once(&point.s)
                .chain(point.y.as_ref().filter(|_| y))
                .chain(point.z.as_ref().filter(|_| z));
            self.samples.extend(
                matrices
                    .flatten()
                    .flatten()
                    .map(|v| Sample::Complex(v.re, v.im)),
            );
        }
    }

    // Encode implicit binary RAW in solver order, avoiding a second grid
    // of tagged samples. Device queries still need the full bias sampler.
    fn start_control_raw(
        &mut self,
        request: &Request,
        run: usize,
        deck: &LoadedDeck,
        circuit: &Circuit,
    ) -> Result<()> {
        if self.analysis == RawAnalysis::Tran
            && self.kind == FileKind::Raw
            && self.encoding == Encoding::Binary
            && self.bias.is_none()
        {
            let probes = self
                .labels
                .iter()
                .map(|name| crate::deck::Probe::waveform(name))
                .collect::<Result<_>>()?;
            let (data, _) = raw::Plots::start(
                std::slice::from_ref(request),
                std::iter::once(Cursor::default()),
                run,
                deck,
                circuit,
                raw::Analysis::Tran(None),
                probes,
            )?;
            self.data = Some(data);
        }
        Ok(())
    }

    fn new(
        dest: &Destination,
        kind: Analysis,
        deck: &LoadedDeck,
        circuit: &Circuit,
        run: usize,
        point: usize,
    ) -> Result<Self> {
        let (analysis, layout) = match kind {
            Analysis::Stb
            | Analysis::Xf
            | Analysis::Hb
            | Analysis::Pss
            | Analysis::Pnoise
            | Analysis::Hbxf => {
                return Err(format!(
                    "embedded {} has no waveform output, use --json for the result table",
                    kind.name()
                )
                .into())
            }
            Analysis::Tf => (RawAnalysis::Tf, None),
            Analysis::Four => (RawAnalysis::Four, None),
            Analysis::Sens => (
                RawAnalysis::Sens(deck.sens.as_ref().and_then(|s| s.sweep).is_some()),
                None,
            ),
            Analysis::Noise => {
                let card = deck.noise.as_ref().ok_or("missing .noise sweep")?;
                (RawAnalysis::noise(deck, &card.input), None)
            }
            Analysis::Sp => (RawAnalysis::Sp(deck.rf.analyzed_ports().len()), None),
            Analysis::Tran => (RawAnalysis::Tran, Some(raw::Analysis::Tran(None))),
            Analysis::Op => (RawAnalysis::Op, Some(raw::Analysis::Op)),
            Analysis::Ac => (RawAnalysis::Ac, Some(raw::Analysis::Ac)),
            Analysis::Dc => {
                let source = deck
                    .dc_list
                    .as_ref()
                    .map(|dc| &dc.source)
                    .or_else(|| deck.dc.as_ref().map(|dc| &dc.source))
                    .ok_or("missing .dc source")?;
                let outer = deck.dc2.as_ref().map(|dc| dc.source.as_str());
                (
                    RawAnalysis::Dc(
                        raw::dc_axis(deck, source)?,
                        outer.map(|s| raw::dc_axis(deck, s)).transpose()?,
                    ),
                    Some(raw::Analysis::Dc(source, outer)),
                )
            }
        };
        let req = &dest.request;
        let mut labels = vec![];
        let mut data = None;
        let computed = matches!(
            kind,
            Analysis::Sp | Analysis::Tf | Analysis::Sens | Analysis::Four
        );
        if computed {
            if !req.all() {
                return Err(format!("{} requires the complete result", kind.name()).into());
            }
        } else if kind == Analysis::Noise {
            if !req.all() || dest.kind == FileKind::Data {
                return Err(
                    "batch noise requires the complete spectrum and does not support wrdata".into(),
                );
            }
            labels.extend(["output_psd".into(), "input_psd".into()]);
        } else if dest.kind == FileKind::Data {
            let (streams, probes) = raw::Plots::start(
                std::slice::from_ref(req),
                std::iter::once(Cursor::default()),
                run,
                deck,
                circuit,
                layout.unwrap(),
                vec![],
            )?;
            data = Some(streams);
            labels.extend(probes.iter().map(ToString::to_string));
        } else {
            if req.all() {
                labels = deck.saves.selected(deck, circuit);
            }
            for name in &req.vectors {
                if !name.eq_ignore_ascii_case("all")
                    && !matches!(
                        cards::lowercase(name).as_ref(),
                        "time" | "frequency" | "v-sweep" | "i-sweep" | "temp-sweep"
                    )
                {
                    labels.push(raw::Observable::parse(name)?.canonical_name());
                }
            }
        }
        if labels.is_empty() && !computed {
            return Err("no signals selected for waveform output".into());
        }
        let mut nodes = Vec::new();
        let mut ac = Vec::new();
        let mut bias = None;
        let mut values = Vec::new();
        if matches!(kind, Analysis::Op | Analysis::Dc)
            || (kind == Analysis::Tran
                && labels
                    .iter()
                    .any(|s| s.contains('@') || deck.saves.first_terminal(s).is_some()))
        {
            let signals = crate::analysis::op::Signals::bind(
                deck,
                circuit,
                &[],
                &labels.iter().map(String::as_str).collect::<Vec<_>>(),
            )?;
            labels = signals.names.clone();
            values.resize(labels.len(), 0.);
            bias = Some(signals);
        } else if matches!(kind, Analysis::Tran | Analysis::Ac) {
            for label in &mut labels {
                if kind == Analysis::Ac {
                    ac.push(
                        crate::analysis::op::AcOutput::bind(deck, circuit, label, None)
                            .map_err(|e| deck.saves.error(label, e))?,
                    );
                } else {
                    nodes.push(
                        raw::bind_signal(deck, circuit, label)
                            .map_err(|e| deck.saves.error(label, e))?,
                    );
                }
                *label = raw::Observable::parse(label)?.canonical_name();
            }
        }
        let mut coordinates = deck.coordinates.clone();
        if dest.kind == FileKind::Zwf && kind == Analysis::Tran {
            if let Some(temp) = deck.wave_temperature()? {
                coordinates.entry("temp".into()).or_insert(temp);
            }
        }
        Ok(Self {
            file: req.file.clone(),
            kind: dest.kind,
            append: req.append || point > 0,
            control_case: None,
            title: raw::plot_title(run, deck),
            analysis,
            dc_label: match analysis {
                RawAnalysis::Dc(_, None) => deck.dc_list.as_ref().map(|list| list.label.clone()),
                _ => None,
            },
            encoding: if matches!(req.format, Format::Raw(true)) {
                Encoding::Ascii
            } else {
                Encoding::Binary
            },
            labels,
            nodes,
            ac,
            bias,
            values,
            coordinates,
            samples: vec![],
            custom: None,
            data,
        })
    }

    fn axes(&self) -> impl ExactSizeIterator<Item = &str> {
        let names: &[&str] = match self.analysis {
            RawAnalysis::Op | RawAnalysis::Tf | RawAnalysis::Sens(false) => &[],
            RawAnalysis::Dc(_, Some(_)) => &crate::analysis::NESTED_COLUMNS,
            RawAnalysis::Dc(_, None) => &["source_value"],
            RawAnalysis::Ac
            | RawAnalysis::Sp(_)
            | RawAnalysis::Four
            | RawAnalysis::Sens(true)
            | RawAnalysis::Noise { .. } => &["frequency_hz"],
            _ => &["time_s"],
        };
        names
            .iter()
            .map(|&name| self.dc_label.as_deref().unwrap_or(name))
    }

    fn rows(&self) -> impl ExactSizeIterator<Item = &[Sample]> {
        self.samples
            .chunks_exact(self.labels.len() + self.axes().len())
    }

    fn columns(&self) -> Vec<String> {
        let mut names: Vec<_> = self.axes().map(str::to_owned).collect();
        for label in &self.labels {
            if matches!(
                self.analysis,
                RawAnalysis::Ac | RawAnalysis::Sp(_) | RawAnalysis::Sens(true)
            ) {
                names.extend([format!("real({label})"), format!("imag({label})")]);
            } else {
                names.push(label.clone());
            }
        }
        names
    }

    fn numeric_rows(&self, mut emit: impl FnMut(&[f64]) -> Result<()>) -> Result<()> {
        let mut values = vec![];
        for row in self.rows() {
            values.clear();
            for &sample in row {
                match sample {
                    Sample::Real(v) => values.push(v),
                    Sample::Complex(re, im) => values.extend([re, im]),
                }
            }
            // RAW and control vectors keep the fast axis as their scale.
            if matches!(self.analysis, RawAnalysis::Dc(_, Some(_))) && self.kind != FileKind::Data {
                values.swap(0, 1);
            }
            emit(&values)?;
        }
        Ok(())
    }

    fn wrdata(&mut self) -> Result<Vec<u8>> {
        let mut data = self.data.take().ok_or("missing wrdata request")?;
        self.numeric_rows(|row| {
            if self.analysis == RawAnalysis::Ac {
                let mut pairs = vec![row[0], 0.];
                pairs.extend_from_slice(&row[1..]);
                data.row(&pairs)
            } else {
                data.row(row)
            }
        })?;
        Ok(data.finish()?.remove(0).into_inner())
    }
}

fn publish(
    plots: &mut [Plot],
    opts: &Options,
    report: &Report,
    inputs: &BTreeSet<PathBuf>,
    text: &BTreeMap<PathBuf, control_vm::Text>,
    complete: bool,
) -> Result<()> {
    let root = zams_api::clean_canonicalize(&env::current_dir()?)?;
    let cli = opts
        .output
        .iter()
        .map(|(_, f)| {
            output_path(f)
                .map_err(|e| Exit::Output.error(format!("failed to write '{}': {e}", f.display())))
        })
        .collect::<Result<BTreeSet<_>>>()?;
    if cli.len() != opts.output.len() {
        return Err("duplicate output path".into());
    }
    let checked = |file: &Path| -> Result<PathBuf> {
        let path = output_path(file)?;
        if inputs.contains(&path) {
            return Err(format!("output would overwrite input {}", file.display()).into());
        }
        if file.symlink_metadata().is_ok_and(|m| !m.is_file()) {
            return Err("expected a regular output file".into());
        }
        Ok(path)
    };
    let recheck = |path: &Path| -> Result<()> {
        if !cli.contains(path) {
            let resolved = control::destination(
                &root,
                path.to_str().ok_or("invalid output path")?,
                inputs,
                false,
            )?;
            if resolved != path {
                return Err("output directory changed during execution".into());
            }
        } else if checked(path)? != path {
            return Err("CLI output directory changed during execution".into());
        }
        Ok(())
    };
    let mut files: BTreeMap<PathBuf, Vec<&mut Plot>> = BTreeMap::new();
    for plot in plots {
        let group = files.entry(checked(&plot.file)?).or_default();
        if group.first().is_some_and(|p| p.kind != plot.kind) {
            return Err("conflicting formats for one output file".into());
        }
        if !plot.append {
            // A repeated write replaces earlier plots from the same script
            // invocation, leaving completed .alter cases in run order.
            while group
                .last()
                .is_some_and(|p| p.control_case == plot.control_case)
            {
                group.pop();
            }
        }
        group.push(plot);
    }
    let mut staged = vec![];
    for (file, data) in text {
        let path = checked(file)?;
        if files.contains_key(&path) || cli.contains(&path) {
            return Err("conflicting text and waveform destinations".into());
        }
        recheck(&path)?;
        let mut dest = raw::Destination::with_append(path.clone(), data.append)?;
        dest.file.write_all(&data.bytes)?;
        staged.push((path, dest));
    }
    for (path, mut group) in files {
        let kind = group[0].kind;
        recheck(&path)?;
        let append = group[0].append && matches!(kind, FileKind::Raw | FileKind::Data);
        let mut dest = raw::Destination::with_append(path.clone(), append)?;
        let out = &mut dest.file;
        match kind {
            FileKind::Raw => stage_raw(&mut group, &mut dest)?,
            FileKind::Data => {
                for plot in group {
                    out.write_all(&plot.wrdata()?)?;
                }
            }
            FileKind::Npy => {
                let schema = |plot: &Plot| {
                    let mut axes: Vec<_> = plot.coordinates.keys().cloned().collect();
                    let mut names: Vec<_> = plot.axes().map(str::to_owned).collect();
                    names.extend(plot.labels.iter().cloned());
                    crate::analysis::qualify_axes(&names, &mut axes);
                    let complex = matches!(
                        plot.analysis,
                        RawAnalysis::Ac | RawAnalysis::Sp(_) | RawAnalysis::Sens(true)
                    );
                    axes.extend(names);
                    let prefix = axes.len() - if complex { plot.labels.len() } else { 0 };
                    (axes, prefix)
                };
                let layout = schema(group[0]);
                let mut count = 0u64;
                for plot in &group {
                    if schema(plot) != layout || plot.analysis != group[0].analysis {
                        return Err("mixed schemas require separate NPY files".into());
                    }
                    count = count
                        .checked_add(plot.rows().len() as u64)
                        .ok_or("too many rows")?;
                }
                let mut w = BufWriter::new(out);
                crate::wave::npy::header(&mut w, &layout.0, layout.1, count)?;
                for plot in group {
                    plot.numeric_rows(|row| {
                        crate::wave::npy::row(&mut w, plot.coordinates.values().chain(row).copied())
                    })?;
                }
                w.flush()?;
            }
            FileKind::Csv => {
                // A standalone transient with solver flags has the sim CSV
                // contract (print grid after t=0, full scientific precision).
                // Preserve it without changing which analyses execute.
                let sim_grid = group.len() == 1
                    && group[0].analysis == RawAnalysis::Tran
                    && report.runs.len() == 1
                    && !opts.transient.is_empty();
                // Form the union once. A mixed deck may change both axes and
                // signal names between analyses and .alter cases.
                let coordinates = group
                    .iter()
                    .flat_map(|plot| plot.coordinates.keys().cloned())
                    .collect::<BTreeSet<_>>();
                let mut columns = coordinates.iter().cloned().collect::<Vec<_>>();
                let mut indices = BTreeMap::new();
                for plot in &group {
                    for name in plot.columns() {
                        if let std::collections::btree_map::Entry::Vacant(entry) =
                            indices.entry(name.clone())
                        {
                            entry.insert(columns.len());
                            columns.push(name);
                        }
                    }
                }
                let (axes, signals) = columns.split_at_mut(coordinates.len());
                crate::analysis::qualify_axes(signals, axes);
                let header = columns
                    .iter()
                    .map(|s| {
                        if s.contains([',', '"']) {
                            format!("\"{}\"", s.replace('"', "\"\""))
                        } else {
                            s.clone()
                        }
                    })
                    .collect::<Vec<_>>();
                writeln!(out, "{}", header.join(","))?;
                for plot in group {
                    let positions = plot
                        .columns()
                        .iter()
                        .map(|s| indices[s])
                        .collect::<Vec<_>>();
                    let mut fields = vec![None; columns.len()];
                    for (field, k) in fields.iter_mut().zip(&coordinates) {
                        *field = plot.coordinates.get(k).copied();
                    }
                    plot.numeric_rows(|row| {
                        if sim_grid && row.first() == Some(&0.) {
                            return Ok(());
                        }
                        for (&i, &v) in positions.iter().zip(row) {
                            fields[i] = Some(v);
                        }
                        for (i, value) in fields.iter().enumerate() {
                            if i > 0 {
                                write!(out, ",")?;
                            }
                            if let Some(x) = value {
                                if sim_grid {
                                    write!(out, "{x:.17e}")?;
                                } else {
                                    write!(out, "{x}")?;
                                }
                            }
                        }
                        writeln!(out)?;
                        Ok(())
                    })?;
                }
            }
            FileKind::Zwf | FileKind::Fst | FileKind::Vcd => {
                if kind == FileKind::Zwf {
                    let schema = group[0].columns();
                    let axes = group
                        .iter()
                        .flat_map(|p| p.coordinates.keys().cloned())
                        .collect::<BTreeSet<_>>();
                    let mut columns = crate::probe_core::waveform_labels(
                        &axes.iter().cloned().collect::<Vec<_>>(),
                    );
                    columns.extend_from_slice(&schema[1..]);
                    let mut writer = zams_cli::zwf::Writer::new(out, &columns)?;
                    for plot in group {
                        if plot.columns() != schema {
                            return Err("ZWF requires a common waveform schema".into());
                        }
                        writer.start_run();
                        let mut fields = axes
                            .iter()
                            .map(|k| plot.coordinates.get(k).copied().unwrap_or(f64::NAN))
                            .collect::<Vec<_>>();
                        plot.numeric_rows(|row| {
                            fields.truncate(axes.len());
                            fields.extend_from_slice(row);
                            Ok(writer.row(&fields)?)
                        })?;
                    }
                    writer.finish()?;
                } else {
                    let [plot] = group.as_slice() else {
                        return Err("FST and VCD require one trace".into());
                    };
                    trace(plot, out)?;
                }
            }
            _ => unreachable!(),
        }
        staged.push((path, dest));
    }
    for (path, dest) in &mut staged {
        dest.file.flush()?;
        outcome::artifact(path, &dest.stage.0.join("plots.raw"), complete)?;
    }
    for (_, file) in opts.output.iter().filter(|(k, _)| *k == FileKind::Json) {
        let path = checked(file)?;
        if staged.iter().any(|(f, _)| f == &path) {
            return Err("conflicting JSON and waveform destinations".into());
        }
        let mut dest = raw::Destination::new(path.clone())?;
        writeln!(
            dest.file,
            "{}",
            crate::machine::render("batch", &report.json(), &outcome::report(), false)?
        )?;
        staged.push((path, dest));
    }
    publish_staged(staged, recheck)
}

// Flush the entire batch before the first rename. Keep the old inode of
// each replaced file until even the last rename has succeeded.
pub(crate) fn publish_staged(
    mut outputs: Vec<(PathBuf, raw::Destination)>,
    recheck: impl Fn(&Path) -> Result<()>,
) -> Result<()> {
    for (path, dest) in &mut outputs {
        dest.file.flush()?;
        if dest.file.get_ref().metadata()?.len() == 0 {
            return Err(format!("no plot for output {}", path.display()).into());
        }
        recheck(path)?;
    }
    let mut published: Vec<(PathBuf, Option<Scratch>)> = Vec::new();
    let result = (|| -> Result<()> {
        let mut remaining = outputs.into_iter();
        while let Some((path, dest)) = remaining.next() {
            recheck(&path)?;
            let backup = if remaining.len() > 0 && path.try_exists()? {
                let old = Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
                fs::hard_link(&path, old.0.join("original"))?;
                Some(old)
            } else {
                None
            };
            dest.commit()?;
            published.push((path, backup));
        }
        Ok(())
    })();
    if result.is_err() {
        for (path, backup) in published.into_iter().rev() {
            recheck(&path)?;
            if let Some(old) = backup {
                fs::rename(old.0.join("original"), path)?;
            } else {
                fs::remove_file(path)?;
            }
        }
    }
    result
}

fn stage_raw(group: &mut [&mut Plot], dest: &mut raw::Destination) -> Result<()> {
    // The shared RAW encoder publishes to a path. Keep that path private
    // until the whole batch (including text and JSON) has been staged.
    let tail = dest.stage.0.join("tail.raw");
    for chunk in group.chunk_by_mut(|a, b| {
        a.custom.is_some() == b.custom.is_some() && a.data.is_some() == b.data.is_some()
    }) {
        if chunk[0].data.is_some() {
            for plot in chunk {
                let buffers = plot.data.take().unwrap().finish()?;
                dest.file.write_all(buffers[0].get_ref())?;
            }
        } else if chunk[0].custom.is_some() {
            for plot in chunk {
                plot.custom.as_ref().unwrap().write(plot, &mut dest.file)?;
            }
        } else {
            write_raw(&tail, chunk)?;
            std::io::copy(&mut fs::File::open(&tail)?, &mut dest.file)?;
        }
    }
    Ok(())
}

fn write_raw(path: &Path, group: &[&mut Plot]) -> Result<()> {
    let labels: Vec<Vec<_>> = group
        .iter()
        .map(|p| p.labels.iter().map(String::as_str).collect())
        .collect();
    let rows: Vec<Vec<_>> = group.iter().map(|p| p.rows().collect()).collect();
    let plots: Vec<_> = group
        .iter()
        .enumerate()
        .map(|(i, p)| RawPlot {
            title: &p.title,
            analysis: p.analysis,
            encoding: p.encoding,
            // RAW supplies both standard noise vectors itself.
            signals: if matches!(p.analysis, RawAnalysis::Noise { .. }) {
                &[]
            } else {
                &labels[i]
            },
            rows: &rows[i],
        })
        .collect();
    raw::write_raw_plots_atomic(path, &plots)?;
    Ok(())
}

fn trace(plot: &Plot, out: &mut BufWriter<fs::File>) -> Result<()> {
    use zams_cli::fst::{Kind, Writer};
    let offset = 1;
    let columns = plot.columns();
    let labels = &columns[offset..];
    let mut fst = if plot.kind == FileKind::Fst {
        let vars: Vec<_> = labels.iter().map(|s| (s.as_str(), Kind::Real)).collect();
        Some(Writer::new(out.get_ref().try_clone()?, &vars)?)
    } else {
        writeln!(out, "$timescale 1fs $end\n$scope module zams $end")?;
        for (i, name) in labels.iter().enumerate() {
            writeln!(out, "$var real 64 s{i} {name} $end")?;
        }
        writeln!(out, "$upscope $end\n$enddefinitions $end")?;
        None
    };
    plot.numeric_rows(|row| {
        let fs = (row[0] * 1e15).round();
        if !(0.0..u64::MAX as f64).contains(&fs) {
            return Err("trace timestamp out of range".into());
        }
        let tick = fs as u64;
        if let Some(writer) = &mut fst {
            writer.row(tick, &row[offset..])?;
        } else {
            writeln!(out, "#{tick}")?;
            for (i, x) in row[offset..].iter().enumerate() {
                writeln!(out, "r{x} s{i}")?;
            }
        }
        Ok(())
    })?;
    if let Some(writer) = fst {
        writer.finish()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run_cards(text: &str) -> Result<Report> {
        demo(Cards {
            lines: text
                .lines()
                .map(|line| SpiceLine {
                    text: line.into(),
                    source: None,
                })
                .collect(),
            ..Default::default()
        })
    }

    #[test]
    fn issue_1398_empty_conditional_schedule_is_an_error() -> Result<()> {
        crate::command_tests::isolated(&[], || {
            let path = Path::new("conditional.sp");
            fs::write(
                path,
                "conditional
.param debug=0
V1 a 0 1
R1 a 0 1k
.step param debug list 1 0
.if debug
.control
op
print v(a)
.endc
.endif
.op
.end",
            )?;
            let mut plan = BatchPlan::build(batch_cards(path)?, &Options::default())?;
            assert_eq!(plan.cases.len(), 2);
            plan.schedule.points.clear();
            let err = plan
                .execute(&mut Report::new("batch"), &mut vec![])
                .unwrap_err();
            assert!(
                err.to_string()
                    .contains("empty conditional control schedule"),
                "{err}"
            );
            Ok(())
        })
    }

    #[test]
    fn issue_1399_mixed_groups_use_lowered_step_positions() -> Result<()> {
        crate::command_tests::isolated(&[], || {
            let path = Path::new("conditional.scs");
            fs::write(
                path,
                "simulator lang=spectre
parameters k=1
V1 (a 0) vsource dc=1
simulator lang=spice
R1 a b 1k
R2 b 0 {3k/k}
.step param k list 1 3 1
.if (k>2)
.tran 1n 3n
.control
run
print v(b)
.endc
.else
.tran 1n 2n
.control
run
print v(b)
.endc
.endif
.end",
            )?;
            for shared in [false, true] {
                let mut plan = BatchPlan::build(batch_cards(path)?, &Options::default())?;
                assert!(plan.schedule.mixed);
                assert_eq!(plan.schedule.ends, [1, 2]);
                assert_eq!(plan.cases.len(), 2);
                assert_eq!([plan.steps[0].index, plan.steps[1].index], [0, 0]);
                if shared {
                    // The mixed reader currently creates one program per path.
                    // Route both lowered cards through the first identical run
                    // command to also exercise shared dispatch with these indices.
                    plan.cases.truncate(1);
                    *plan.cases[0].dispatch.values_mut().next().unwrap() = 0..2;
                }
                let mut report = Report::new("batch");
                plan.execute(&mut report, &mut vec![])?;
                let runs: Vec<_> = report
                    .runs
                    .iter()
                    .map(|r| (r.coordinates["k"], r.points))
                    .collect();
                assert_eq!(runs, [(1., 3), (3., 4), (1., 3)], "shared={shared}");
            }
            Ok(())
        })
    }

    #[test]
    fn issue_1397_alter_runs_each_replacement_sweep() -> Result<()> {
        let report = run_cards(
            "V1 a 0 1
I1 b 0 0
R1 a b 100
.dc V1 0 1 1
.meas dc vmin min v(b)
.alter load
.dc I1 0 5m 5m
.dc V1 0.75 1 0.25",
        )?;
        let minima: Vec<_> = report
            .runs
            .iter()
            .map(|r| (r.coordinates["alter"], r.measurements.resolved().next()))
            .collect();
        assert_eq!(
            minima,
            [
                (0., Some(("vmin", 0.))),
                (1., Some(("vmin", 0.5))),
                (1., Some(("vmin", 0.75))),
            ]
        );
        for (base, first, second) in [
            (".tran 1u 4u", ".tran 1u 2u", ".tran 1u 1u"),
            (".ac lin 5 1 5", ".ac lin 3 1 3", ".ac lin 2 1 2"),
        ] {
            let report = run_cards(&format!(
                "V1 a 0 1 ac 1\nR1 a 0 1k\n{base}\n.alter pair\n{first}\n{second}\n.alter single\n{first}"
            ))?;
            let points: Vec<_> = report
                .runs
                .iter()
                .map(|r| (r.coordinates["alter"], r.points))
                .collect();
            assert_eq!(points, [(0., 5), (1., 3), (1., 2), (2., 3)], "{base}");
        }
        Ok(())
    }

    #[test]
    fn bisection_binds_expressions_at_each_point() -> Result<()> {
        let deck = ".param x=opt1('vmax/2',min(0,vt),{vmax})
.param vt=0.8 vmax='2*vt'
.model search opt method=bisection
V1 x 0 {x}
R1 x 0 1k
.tran 1n 3n sweep optimize=opt1 results=y model=search
.meas tran y find v(x) at=2n goal='vt * 1'
.step param vt list 0.8 1.2";
        let report = run_cards(deck)?;
        assert_eq!(report.runs.len(), 2);
        for (run, target) in report.runs.iter().zip([0.8, 1.2]) {
            assert_eq!(run.coordinates, BTreeMap::from([("vt".to_owned(), target)]));
            assert_eq!(run.results, [("x".into(), target)]);
            assert_eq!(run.measurements.resolved().next(), Some(("y", target)));
        }
        for (expr, message) in [
            ("vt/4", "invalid bisection bounds"),
            ("absent", "undefined parameter"),
        ] {
            let bad = deck.replace("{vmax}", expr);
            assert!(run_cards(&bad).err().unwrap().to_string().contains(message));
        }
        Ok(())
    }

    #[test]
    fn bisection_keeps_only_the_converged_measurements_per_case() -> Result<()> {
        let deck = ".param rb=1k
.param x=opt1(1,0,2)
.model search opt method=bisection relin=1e-4 relout=1e-4 itropt=30
V1 a 0 pwl(0 0 1n {x})
R1 a b 1k
R2 b 0 {rb} tc1=0.01
.tran 0.1n 3n sweep optimize=opt1 results=y model=search
.meas tran y find v(b) at=2n goal=0.4
.meas tran t when v(b)=0.2 rise=1";
        for (cases, second) in [
            (".alter\n.param rb=3k", 0.4 * 4. / 3.),
            (".step param rb list 1k 3k", 0.4 * 4. / 3.),
            (".temp 27 127", 0.6),
        ] {
            let report = run_cards(&format!("{deck}\n{cases}"))?;
            assert_eq!(report.runs.len(), 2);
            assert!(report.diagnostics.is_empty(), "{:?}", report.diagnostics);
            for (run, expected) in report.runs.iter().zip([0.8, second]) {
                assert_eq!(run.results[0].0, "x");
                assert!((run.results[0].1 - expected).abs() < 1e-4);
                let values: BTreeMap<_, _> = run.measurements.resolved().collect();
                assert!((values["y"] - 0.4).abs() < 4e-5);
                assert!((values["t"] - 0.5e-9).abs() < 1e-13);
            }
        }
        let report = run_cards(&deck.replace("v(b)=0.2", "v(b)=3"))?;
        assert_eq!(report.diagnostics.len(), 1);
        assert!(report.diagnostics[0].contains("measurement t did not resolve"));
        Ok(())
    }

    #[test]
    fn inclusive_crossings_on_offset_sweeps_and_late_triangle_edges() -> Result<()> {
        let report = run_cards(
            "V1 a 0 PWL(0 0 1u 1 2u 0 3u 1 4u 0 5u 1 6u 0 7u 1 8u 0 9u 1 10u 0 11u 1 12u 0 13u 1 14u 0 15u 1)
R1 a 0 1k
.tran 0.1u 15u
.meas tran first WHEN v(a)=0.5 FROM=12.5u CROSS=1
.meas tran gated WHEN v(a)=0.5 TD=12.5u CROSS=1
.meas tran last WHEN v(a)=0.5 TO=6.5u CROSS=LAST
.meas tran delay TRIG AT=12.5u TARG v(a) VAL=0.5 TD=12.5u RISE=1
.meas tran later WHEN v(a)=0.5 FROM=12.500001u CROSS=1",
        )?;
        let values: BTreeMap<_, _> = report.runs[0].measurements.resolved().collect();
        assert_eq!(values["first"], 12.5e-6);
        assert_eq!(values["gated"], 12.5e-6);
        assert_eq!(values["last"], 6.5e-6);
        assert_eq!(values["delay"], 0.);
        assert_eq!(values["later"], 13.5e-6);

        let report = run_cards(
            "V1 x 0 0
Voff x a 10
R1 a 0 1k
.dc V1 10 11 1
.meas dc gated WHEN v(a)=0.3 RISE=1 TD=10.3",
        )?;
        assert_eq!(
            report.runs[0].measurements.resolved().next(),
            Some(("gated", 10.3))
        );
        Ok(())
    }

    fn run_four_batch(deck: &str) -> Result<(FourierBatch, Report)> {
        let cards = Cards {
            lines: deck
                .lines()
                .map(|line| SpiceLine {
                    text: line.into(),
                    source: None,
                })
                .collect(),
            ..Default::default()
        };
        let mut plan = BatchPlan::build(cards, &Options::default())?;
        let mut report = Report::new("batch");
        plan.execute(&mut report, &mut vec![])?;
        Ok((plan.four, report))
    }

    #[test]
    fn four_cards_share_one_projection_per_window_and_sweep_point() -> Result<()> {
        let (four, report) = run_four_batch(
            ".step param amp list 1 2
V1 in 0 sin(0 {amp} 1k)
R1 in out 1k
R2 out 0 1k
.tran 10u 1m
.four 1k v(in)
.four 1k v(in, out) i(v1)
.tran 10u 2m
.four 1k v(out)",
        )?;
        assert_eq!(four.solves, 4);
        assert!(four.pending.is_empty());
        let runs: Vec<_> = report
            .runs
            .iter()
            .filter(|r| r.analysis == "four")
            .collect();
        assert_eq!(runs.len(), 6);
        for (i, run) in runs.iter().enumerate() {
            let amp = (1 + i % 2) as f64;
            let (label, gain) = match i / 2 {
                0 => ("h1(v(in))", 1.),
                1 => ("h1(v(in,out))", 0.5),
                _ => ("h1(v(out))", 0.5),
            };
            assert_eq!(run.points, if i / 2 == 1 { 20 } else { 10 });
            let measured = run.results.iter().find(|(k, _)| k == label).unwrap().1;
            assert!((measured - amp * gain).abs() < 1e-5);
        }
        Ok(())
    }

    #[test]
    fn four_cards_keep_monte_carlo_transient_trials_separate() -> Result<()> {
        let (four, report) = run_four_batch(
            "V1 in 0 sin(0 1 1k)
R1 in out 1k
R2 out 0 1k
.tran 10u 2m sweep monte=2
.four 1k v(in)
.four 1k v(out)",
        )?;
        assert_eq!(
            report.runs.iter().filter(|r| r.analysis == "four").count(),
            4
        );
        assert_eq!(four.solves, 4);
        Ok(())
    }

    #[test]
    fn batch_single_monte_trial_starts_cold_while_dc_continues() -> Result<()> {
        let circuit = "Vgate ctrl 0 {level}
Vrail rail 0 1
Sload rail out ctrl 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
Rload out 0 1k
.meas dc read find v(out) at=0";
        let states = |report: Report| {
            report
                .runs
                .iter()
                .map(|run| {
                    let (name, value) = run.measurements.resolved().next().unwrap();
                    assert_eq!(name, "read");
                    value > 0.5
                })
                .collect::<Vec<_>>()
        };
        crate::command_tests::isolated(&[], || {
            let path = Path::new("switch.scs");
            let deck = format!(
                "simulator lang=spectre
parameters level=0
simulator lang=spice
{circuit}
simulator lang=spectre
tc sweep param=temp values=[27 85] {{
  sw sweep param=level values=[0.5 1 0.5] restart=no {{
    operating dc
  }}
}}"
            );
            fs::write(path, &deck)?;
            let dc = demo(batch_cards(path)?)?;
            assert_eq!(states(dc), [false, true, true, false, true, true]);

            // Only the SPICE reader accepts sweep monte=N. Supply its
            // single-trial schedule to the same lowered Spectre analysis.
            let mut plan = BatchPlan::build(batch_cards(path)?, &Options::default())?;
            plan.cards = plan
                .templates
                .swap_remove(plan.steps[0].spectre.take().unwrap());
            let mut mc = Report::new("mc");
            plan.execute_analysis(StepRun::full(0), &[], &mut mc, &mut vec![], None, Some(1))?;
            assert!(mc.runs.iter().all(|run| run.coordinates["monte"] == 0.));
            let cold = [false, true, false, false, true, false];
            assert_eq!(states(mc), cold);

            fs::write(path, deck.replace(" restart=no", ""))?;
            assert_eq!(states(demo(batch_cards(path)?)?), cold);
            Ok(())
        })
    }

    #[test]
    fn batch_spectre_reuses_each_fast_axis_template() -> Result<()> {
        crate::command_tests::isolated(&[], || {
            let path = Path::new("fast.scs");
            let deck = "simulator lang=spectre
parameters x=1 mode=0 y=0
V1 (out 0) vsource dc=x
simulator lang=spice
.step param x 1 32 1
.step param mode list 0 1
.if mode
.op
.else
.op
.endif";
            for extra in ["", ".step param y list 0 1"] {
                fs::write(
                    path,
                    deck.replace(".if mode", &format!(".if mode\n{extra}")),
                )?;
                let cards = batch_cards(path)?;
                assert_eq!(cards.spectre_templates.len(), 2);
                assert_eq!(cards.spectre_batch.len(), 64);
                for (i, run) in cards.spectre_batch.iter().enumerate() {
                    assert_eq!(run.point, Some(i % 2));
                    let points = &*run.selection.as_ref().unwrap().points;
                    if i % 2 == 1 && !extra.is_empty() {
                        assert_eq!(points, &[2 * i, 2 * i + 1]);
                    } else {
                        assert_eq!(points, &[i]);
                    }
                }
            }
            Ok(())
        })
    }

    #[test]
    fn batch_restart_no_starts_cold_after_a_skipped_point() -> Result<()> {
        crate::command_tests::isolated(&[], || {
            let path = Path::new("switch.scs");
            fs::write(
                path,
                "simulator lang=spectre
parameters level=0
simulator lang=spice
Vgate ctrl 0 {level}
Vrail rail 0 1
Sload rail out ctrl 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
Rload out 0 1k
.meas dc read find v(out) at=0
simulator lang=spectre
sw sweep param=level values=[1 0 0.5] restart=no {
  operating dc
}",
            )?;
            // Exercise both skip paths. The switch is in its dead band on
            // the final row and must start open after the gap.
            for spectre in [false, true] {
                let mut plan = BatchPlan::build(batch_cards(path)?, &Options::default())?;
                if spectre {
                    plan.steps[0].selection = Some(crate::spectre::BatchSelection {
                        axes: [(
                            "level".into(),
                            3,
                            zams_solve::SourceLine {
                                file: path.into(),
                                line: 11,
                            },
                        )]
                        .into(),
                        points: [0, 2].into(),
                    });
                } else {
                    plan.schedule = Schedule {
                        ends: vec![1, 2],
                        points: vec![0, 1, 0],
                        ..Default::default()
                    };
                }
                let mut report = Report::new("batch");
                plan.execute(&mut report, &mut vec![])?;
                let states: Vec<_> = report
                    .runs
                    .iter()
                    .map(|r| r.measurements.resolved().next().unwrap().1 > 0.5)
                    .collect();
                assert_eq!(states, [true, false]);
            }
            Ok(())
        })
    }

    #[test]
    fn nested_spectre_batch_selects_only_enclosing_sweeps() -> Result<()> {
        crate::command_tests::isolated(&[], || {
            let path = Path::new("sibling.scs");
            fs::write(
                path,
                "simulator lang=spectre
parameters gain=2 vdd=3
drive (out 0) vsource dc=gain*vdd
tc sweep param=temp values=[27 85] {
  rail sweep param=vdd values=[3 1] {
    bias dc
  }
  trim sweep param=gain values=[4 5 6] {
    other dc
  }
}",
            )?;
            let report = demo(batch_cards(path)?)?;
            let mut runs = report.runs.iter();
            for (axis, values) in [("vdd", &[3., 1.][..]), ("gain", &[4., 5., 6.])] {
                for temp in [27., 85.] {
                    for &value in values {
                        let run = runs.next().unwrap();
                        assert_eq!(
                            run.coordinates,
                            BTreeMap::from([("temp".into(), temp), (axis.into(), value)])
                        );
                    }
                }
            }
            assert!(runs.next().is_none());
            Ok(())
        })
    }

    #[test]
    fn batch_reuses_only_matching_cold_bias() -> Result<()> {
        let cards = Cards {
            lines: "V1 in 0 1 AC 1
R1 in out 1k
D1 out 0 dm
.model dm d(is=1e-14)
.op
.ac lin 2 10 20
.noise v(out) V1 lin 2 10 20
.dc V1 1 2 0.5
.dc V1 0 1 0.5
.op"
            .lines()
            .map(|line| SpiceLine {
                text: line.into(),
                source: None,
            })
            .collect(),
            ..Default::default()
        };
        let mut plan = BatchPlan::build(cards, &Options::default())?;
        let mut report = Report::new("batch");
        plan.execute(&mut report, &mut vec![])?;
        assert_eq!(report.runs.len(), 6);
        // AC, noise and the first sweep start at the original OP. The
        // changed sweep start and return to nominal each require a solve.
        assert_eq!((plan.dcop.hits(), plan.dcop.misses()), (3, 3));
        Ok(())
    }

    #[test]
    fn v017_control_rolls_back_raw_and_text_after_late_publish_failure() -> Result<()> {
        let dir = Scratch::new()?;
        let mut outputs = vec![];
        fs::write(dir.0.join("a.raw"), "original")?;
        for name in ["a.raw", "text", "z.raw"] {
            let path = dir.0.join(name);
            let mut dest = raw::Destination::new(path.clone())?;
            dest.file.write_all(b"new")?;
            outputs.push((path, dest));
        }
        let last = dir.0.join("z.raw");
        let result = publish_staged(outputs, |path| {
            if path == last && dir.0.join("text").exists() {
                return Err("late publish failure".into());
            }
            Ok(())
        });
        assert_eq!(result.unwrap_err().to_string(), "late publish failure");
        assert_eq!(fs::read(dir.0.join("a.raw"))?, b"original");
        assert!(!dir.0.join("text").exists() && !last.exists());
        Ok(())
    }
}
