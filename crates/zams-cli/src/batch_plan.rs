//! Static, declaration-ordered execution of deck analyses and control writes.
//! All solves and measurements complete before any destination is published.
use crate::{
    cards::{self, Analysis, Cards, Directive, IncludeSite},
    deck::{DeckPlan, LoadedDeck},
    measure, output_path,
    result_envelope::{Failure, Report, Run},
    sim::control,
    wave::raw::{self, Encoding, Format, RawAnalysis, RawPlot, Request, Sample, Target},
    Result, Scratch,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    io::{BufWriter, Cursor, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};
use zams_solve::{
    linear::Backend, voltage, Circuit, Complex64, DcopCache, Node, SpiceLine, GROUND,
};

pub(crate) use crate::cli_support::deck_name;
fn compat() -> bool {
    env::var_os("ZAMS_NGSPICE_COMPAT").is_some_and(|v| v == "1")
}

pub fn handles(args: &[String]) -> bool {
    let Some(first) = args.iter().find(|a| !crate::help::is_help(a)) else {
        return false;
    };
    !matches!(first.as_str(), "--version" | "-V")
        && (compat()
            || deck_name(first)
            || matches!(
                first.as_str(),
                "--accuracy" | "-b" | "--batch" | "-r" | "-o" | "--out" | "--json"
            )
            || first.starts_with("--out=")
            || first.starts_with("-o"))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FileKind {
    Raw,
    Data,
    Csv,
    Zwf,
    Fst,
    Vcd,
    Json,
}

impl FileKind {
    fn parse(file: &Path) -> Result<Self> {
        let ext = file.extension().and_then(|e| e.to_str()).unwrap_or("");
        Ok(match ext.to_ascii_lowercase().as_str() {
            "raw" => Self::Raw,
            "csv" => Self::Csv,
            "zwf" => Self::Zwf,
            "fst" => Self::Fst,
            "vcd" => Self::Vcd,
            "json" => Self::Json,
            _ => return Err("expected -o FILE.raw|.csv|.zwf|.fst|.vcd|.json".into()),
        })
    }
}

#[derive(Default)]
struct Options {
    fast: bool,
    batch: bool,
    file: PathBuf,
    output: Option<(FileKind, PathBuf)>,
    ascii: bool,
    overrides: BTreeMap<String, String>,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self> {
        let mut opts = Self {
            batch: compat(),
            ..Default::default()
        };
        let mut args = args.iter().map(String::as_str).peekable();
        // Older Xschem launchers translate -b FILE to sim --netlist FILE.
        if opts.batch && args.peek() == Some(&"sim") {
            args.next();
        }
        while let Some(arg) = args.next() {
            match arg {
                "-b" | "--batch" => opts.batch = true,
                "--json" => {}
                "--accuracy" => {
                    if args.next() != Some("fast") {
                        return Err("--accuracy requires fast".into());
                    }
                    opts.fast = true;
                }
                "--raw-ascii" => opts.ascii = true,
                "--temp" | "--set" | "--osdi" => {
                    let value = args
                        .next()
                        .filter(|v| !v.is_empty() && !v.starts_with("--"))
                        .ok_or_else(|| format!("missing value for {arg}"))?;
                    crate::collect_override(&mut opts.overrides, arg.into(), value)?;
                }
                "--netlist" if compat() => {}
                s if s == "-r"
                    || s == "--out"
                    || s.starts_with("--out=")
                    || s.starts_with("-o") =>
                {
                    if compat() && s != "-r" {
                        return Err("-o/--out is ambiguous in ngspice mode (log or waveform). Use -r FILE.raw and redirect logs.".into());
                    }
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
                    if opts.output.replace((kind, file)).is_some() {
                        return Err("specify only one of -r and -o/--out".into());
                    }
                }
                _ if arg.starts_with('-') => {
                    return Err(format!("unknown batch option {arg}").into())
                }
                _ if opts.file.as_os_str().is_empty() => opts.file = arg.into(),
                _ => return Err("expected one input deck".into()),
            }
        }
        if opts.file.as_os_str().is_empty() {
            return Err("missing input deck (see --help)".into());
        }
        Ok(opts)
    }
}

pub fn run(args: &[String]) -> Result<ExitCode> {
    if args.iter().any(|a| crate::help::is_help(a)) {
        println!("{}", crate::help::usage());
        return Ok(ExitCode::SUCCESS);
    }
    // Keep native model messages off the result channel, as sim does.
    let mut out = crate::result_output()?;
    let json = args.iter().any(|a| a == "--json");
    let mut report = Report::new("batch");
    let opts = match Options::parse(args) {
        Ok(opts) => opts,
        Err(e) => return report.failure(Failure::Usage, &e, json, &mut out),
    };
    report.input = Some(opts.file.display().to_string());
    report.batch = opts.batch;
    let plan = Cards::load_with_line_meters(&opts.file, false, Some("tran"), false).and_then(
        |mut cards| {
            crate::deck::apply_overrides(&mut cards, &opts.overrides)?;
            BatchPlan::build(cards, &opts)
        },
    );
    let mut plan = match plan {
        Ok(plan) => plan,
        Err(e) => return report.failure(Failure::Deck, &e, json, &mut out),
    };
    let mut plots = vec![];
    if let Err(e) = plan.execute(&mut report, &mut plots) {
        return report.failure(Failure::Solve, &e, json, &mut out);
    }
    if let Err(e) = publish(&mut plots, &opts, &report, &plan.inputs) {
        return report.failure(Failure::Output, &e, json, &mut out);
    }
    if json {
        writeln!(out, "{}", report.json())?;
    } else {
        write!(out, "{}", report.summary())?;
    }
    for reason in &report.diagnostics {
        eprintln!("zams: {reason}");
    }
    Ok(if report.diagnostics.is_empty() {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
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
            Self::Raw | Self::Csv | Self::Json => SinkCapability::Table,
            Self::Data => SinkCapability::ControlData,
            Self::Zwf => SinkCapability::TimeSeries,
            Self::Fst | Self::Vcd => SinkCapability::SingleTrace,
        }
    }
}

impl Analysis {
    fn axis(self) -> AxisKind {
        match self {
            Self::Op | Self::Tf | Self::Sens => AxisKind::Scalar,
            Self::Dc => AxisKind::Bias,
            Self::Ac | Self::Noise | Self::Four => AxisKind::Frequency,
            Self::Tran => AxisKind::Time,
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Tf => "tf",
            Self::Sens => "sens",
            Self::Four => "four",
            Self::Op => "op",
            Self::Dc => "dc",
            Self::Ac => "ac",
            Self::Noise => "noise",
            Self::Tran => "tran",
        }
    }
}

struct Destination {
    kind: FileKind,
    request: Request,
    append: bool,
}

struct AnalysisPlan {
    analysis: Analysis,
    index: usize,
    window: Option<usize>,
    measurements: Vec<usize>,
    writes: Vec<Destination>,
}

struct BatchPlan {
    fast: bool,
    cards: Cards,
    steps: Vec<AnalysisPlan>,
    directives: Vec<Directive>,
    dcop: DcopCache,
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
            index,
            window: None,
            measurements: vec![],
            writes: vec![],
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

impl BatchPlan {
    fn build(cards: Cards, opts: &Options) -> Result<Self> {
        let mut steps: Vec<AnalysisPlan> = vec![];
        let mut sites = BTreeMap::new();
        let directives: Vec<_> = cards
            .lines
            .iter()
            .map(|line| Directive::line(&line.text))
            .collect();
        let has_run = directives.iter().any(|d| matches!(d, Directive::Run));
        let commands = if !cards.control_blocks.is_empty() {
            control::command_sites(&cards)?
        } else {
            BTreeSet::new()
        };
        let mut declared = Vec::new();
        for (i, line) in cards.lines.iter().enumerate() {
            if let Directive::Execute(kind) = directives[i] {
                if !site(line).is_some_and(|s| commands.contains(&s)) {
                    declared.push((kind, i));
                }
            }
        }
        let mut global = Vec::new();
        let mut active: Option<usize> = None;
        for (index, line) in cards.lines.iter().enumerate() {
            let (cmd, args) = cards::split(&line.text);
            let in_control = site(line).is_some_and(|s| commands.contains(&s));
            match directives[index] {
                Directive::Run => {
                    if declared.is_empty() {
                        return Err(crate::front::located(
                            line,
                            ".control run requires a deck analysis",
                        )
                        .into());
                    }
                    steps.extend(declared.iter().map(|&(kind, i)| AnalysisPlan::new(kind, i)));
                }
                Directive::Execute(kind) => {
                    if has_run && !in_control {
                        continue;
                    }
                    steps.push(AnalysisPlan::new(kind, index));
                }
                Directive::Measure => {
                    let target = cards::lowercase(cards::split(args).0);
                    if in_control {
                        let Some(step) = active.map(|i| &mut steps[i]) else {
                            let reason = ".control meas must follow run or a matching analysis";
                            return Err(crate::front::located(line, reason).into());
                        };
                        let name = step.analysis.name();
                        if target != name && !(target == "dc" && step.analysis == Analysis::Op) {
                            let reason = format!(".control meas {target} must follow a matching analysis, active plot is {name}");
                            return Err(crate::front::located(line, reason).into());
                        }
                        step.measurements.push(index);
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
            if in_control {
                active = Some(steps.len() - 1);
            }
            if let Some(s) = site(line) {
                sites.insert(s, steps.len() - 1);
            }
        }
        let has_dc = steps.iter().any(|s| s.analysis == Analysis::Dc);
        for (index, analysis) in global {
            let mut found = false;
            for step in &mut steps {
                if analysis == step.analysis.name()
                    || (analysis == "dc" && step.analysis == Analysis::Op && !has_dc)
                {
                    step.measurements.push(index);
                    found = true;
                }
            }
            if !found {
                return Err(format!(".meas {analysis} requires a matching analysis").into());
            }
        }
        // Native Spectre cards are lowered directly into a template.
        if !cards.spectre.is_empty() {
            let source = crate::source_text::SourceText::load(&opts.file)?.text()?;
            for line in source.lines() {
                let (head, tail) = cards::split(cards::physical_card(line, None));
                if head.starts_with('*') {
                    continue;
                }
                let name = if head.starts_with('.') {
                    head.to_string()
                } else {
                    format!(".{}", cards::split(tail).0)
                };
                let directive = Directive::parse(&name);
                if matches!(directive, Directive::Reject) {
                    return Err(format!("unsupported batch analysis {name}, run separately").into());
                }
                if let Directive::Execute(analysis) = directive {
                    let kind = if analysis == Analysis::Dc && tail.eq_ignore_ascii_case("dc") {
                        Analysis::Op
                    } else {
                        analysis
                    };
                    steps.push(AnalysisPlan::new(kind, 0));
                }
            }
        }
        if steps.is_empty() {
            return Err(
                "no analysis declared (expected .op, .dc, .ac, .noise, .tran, .tf, .sens or .four)"
                    .into(),
            );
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
                    step.window = Some(
                        window
                            .or_else(|| windows.first().copied())
                            .ok_or(".four requires a .tran analysis")?,
                    );
                }
                Analysis::Op
                | Analysis::Ac
                | Analysis::Dc
                | Analysis::Tf
                | Analysis::Noise
                | Analysis::Sens => (),
            }
        }
        Self::bind_outputs(&cards, opts, &mut steps, &sites)?;
        let times = windows.len();
        for step in &mut steps {
            // An initial operating point can accompany a transient trace.
            step.writes.retain(|dest| {
                !(times > 0
                    && step.analysis == Analysis::Op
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
        Ok(Self {
            inputs: cards.inputs.clone(),
            cards,
            steps,
            directives,
            dcop: DcopCache::new(),
            flags: opts.overrides.clone(),
            fast: opts.fast,
        })
    }

    fn bind_outputs(
        cards: &Cards,
        opts: &Options,
        steps: &mut [AnalysisPlan],
        sites: &BTreeMap<IncludeSite, usize>,
    ) -> Result<()> {
        let writes = control::batch_writes(cards, opts.output.is_some())?;
        let mut output = opts.output.clone();
        if opts.batch
            && output.is_none()
            && !writes
                .iter()
                .any(|w| matches!(w.request.format, Format::Raw(_)))
        {
            let name = opts.file.file_name().ok_or("missing deck filename")?;
            output = Some((FileKind::Raw, Path::new(name).with_extension("raw")));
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
                    if let Some((kind, file)) = &output {
                        if *kind != FileKind::Raw {
                            continue;
                        }
                        // A redirect changes the filename, retaining deck vector
                        // selection and encoding for each requested plot.
                        write.request.file = file.clone();
                        write.append = index != 0
                            || steps[index].writes.iter().any(|d| d.kind == FileKind::Raw);
                    }
                    FileKind::Raw
                }
            };
            steps[index].writes.push(Destination {
                kind,
                request: write.request,
                append: write.append,
            });
        }
        if let Some((kind, file)) = output.filter(|(kind, _)| *kind != FileKind::Json) {
            for (i, step) in steps.iter_mut().enumerate() {
                if step.writes.iter().any(|d| d.kind == kind) {
                    continue;
                }
                step.writes.push(Destination {
                    kind,
                    request: Request {
                        file: file.clone(),
                        vectors: vec![],
                        format: Format::Raw(opts.ascii),
                        target: Target::Analysis,
                    },
                    append: i != 0,
                });
            }
        }
        Ok(())
    }

    fn execute(&mut self, report: &mut Report, plots: &mut Vec<Plot>) -> Result<()> {
        let lines = std::mem::take(&mut self.cards.lines);
        for step in &self.steps {
            let kind = step.analysis;
            let analysis = if kind == Analysis::Op {
                "dc"
            } else {
                kind.name()
            };
            // Isolate repeated sweeps and transient windows. The front end
            // still binds parameters, sources and .meas expressions per point.
            self.cards.analysis = Some(analysis.into());
            self.cards.lines = lines
                .iter()
                .enumerate()
                .filter(|(i, _)| step.includes(*i, self.directives[*i]))
                .map(|(_, l)| l.clone())
                .collect();
            let mut plan = DeckPlan::new(&self.cards, &self.flags, None)?;
            if !matches!(kind, Analysis::Tran | Analysis::Four) {
                plan.line_domain = crate::mtline::Domain::Frequency;
            }
            if plan.template.point_count() > 1
                && step
                    .writes
                    .iter()
                    .any(|d| matches!(d.kind.capability(), SinkCapability::SingleTrace))
            {
                return Err("VCD and FST require one transient trace, use ZWF for a sweep".into());
            }
            for point in 0..plan.template.point_count() {
                let mut deck = plan.point(point, &plan.models)?;
                if matches!(kind, Analysis::Tran | Analysis::Four) {
                    crate::sim::configure_accuracy(&mut deck, self.fast, false)?;
                }
                deck.saves = self.cards.saves_for(kind.name());
                self.inputs.extend(deck.inputs.iter().cloned());
                if kind == Analysis::Dc {
                    if let Some(axis) = &deck.dc {
                        crate::limits::dc(axis, deck.dc2.as_ref())?;
                    }
                    deck.set_dc_start()?;
                }
                let mut circuit = deck.circuit()?;
                if matches!(kind, Analysis::Tran | Analysis::Four) {
                    self.dcop.clear();
                } else if self.steps.len() > 1 {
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
                    self.dcop.set_context(&context);
                    self.dcop.attach(&mut circuit);
                }
                control::check_bindings(&self.cards, &deck, &circuit)?;
                let mut readings = measure::start(&deck.measures, analysis, &circuit)?;
                let mut run = Run {
                    analysis: kind.name(),
                    coordinates: deck.coordinates.clone(),
                    ..Run::default()
                };
                if step.writes.is_empty()
                    && deck.saves.requested()
                    && matches!(
                        kind,
                        Analysis::Op | Analysis::Dc | Analysis::Ac | Analysis::Tran
                    )
                {
                    let labels = deck.saves.selected(&deck, &circuit);
                    if matches!(kind, Analysis::Op | Analysis::Dc) {
                        crate::analysis::op::Signals::bind(
                            &deck,
                            &circuit,
                            &[],
                            &labels.iter().map(String::as_str).collect::<Vec<_>>(),
                        )?;
                    } else {
                        let bind = if kind == Analysis::Ac {
                            raw::bind_ac
                        } else {
                            raw::bind_signal
                        };
                        for label in labels {
                            bind(&deck, &circuit, &label)
                                .map_err(|e| deck.saves.error(&label, e))?;
                        }
                    }
                }
                let start = plots.len();
                for dest in &step.writes {
                    plots.push(Plot::new(
                        dest,
                        kind,
                        &deck,
                        &circuit,
                        report.runs.len(),
                        point,
                    )?);
                }
                solve(
                    &deck,
                    circuit,
                    kind,
                    &mut readings,
                    &mut plots[start..],
                    &mut run,
                )?;
                run.measurements.record(&readings);
                report
                    .diagnostics
                    .extend(run.measurements.diagnostics().map(str::to_owned));
                report.runs.push(run);
            }
        }
        Ok(())
    }
}

fn solve(
    deck: &LoadedDeck,
    mut circuit: Circuit,
    kind: Analysis,
    readings: &mut [measure::Reading],
    plots: &mut [Plot],
    run: &mut Run,
) -> Result<()> {
    let mut real = |axes: &[f64], read: &dyn Fn(Node) -> f64| {
        run.points += 1;
        for plot in &mut *plots {
            plot.samples.extend(axes.iter().copied().map(Sample::Real));
            plot.samples.extend(
                plot.nodes
                    .iter()
                    .map(|&raw::BoundSignal(p, n, law)| Sample::Real(law.value(read(p) - read(n)))),
            );
        }
    };
    match kind {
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
            let spectra =
                crate::analysis::four_spectra(deck, circuit, &BTreeMap::new(), false, stop)?;
            for spectrum in spectra {
                run.results
                    .push((format!("thd_percent({})", spectrum.label), spectrum.thd));
                for (k, hz, amp, phase) in spectrum.harmonics() {
                    run.points += 1;
                    run.results.push((format!("h{k}({})", spectrum.label), amp));
                    for plot in &mut *plots {
                        plot.labels =
                            vec!["amplitude".into(), "phase_deg".into(), "thd_percent".into()];
                        plot.samples
                            .extend([hz, amp, phase, spectrum.thd].map(Sample::Real));
                    }
                }
            }
        }
        Analysis::Tran => {
            control::transient(deck, circuit, readings, |time, read| real(&[time], read))?
        }
        Analysis::Op | Analysis::Dc => {
            let resistances = deck.resistances(&circuit)?;
            let mut sample = |axes: &[f64], x: &[f64], c: &Circuit| -> Result<()> {
                for m in &mut *readings {
                    m.sample(axes.first().copied().unwrap_or(0.), |n| voltage(x, n));
                }
                run.points += 1;
                for plot in &mut *plots {
                    let signals = plot.bias.as_ref().ok_or("missing bias signals")?;
                    signals.sample(c, x, &mut plot.values)?;
                    plot.samples
                        .extend(axes.iter().chain(&plot.values).copied().map(Sample::Real));
                }
                Ok(())
            };
            if kind == Analysis::Op {
                let x = resistances.operating_point(&mut circuit, 0., None, None)?;
                sample(&[], &x, &circuit)?;
            } else if let (Some(inner), Some(outer)) = (&deck.dc, &deck.dc2) {
                let result = circuit.dc_sweep_nested(
                    &deck.solver_axis(inner),
                    &deck.solver_axis(outer),
                    &Backend::Auto,
                );
                for point in resistances.sweep_result(result, &circuit)? {
                    resistances.check(0., &point.x)?;
                    deck.check_swept_bias(&circuit, &point.x)?;
                    sample(&[point.inner, point.outer], &point.x, &circuit)?;
                }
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
                    |bias, x, c| sample(&[bias], x, c),
                )?;
            }
        }
        Analysis::Noise => {
            let freqs = crate::analysis::prepare_sweep(deck, "noise", &BTreeMap::new())?;
            let card = deck.noise.as_ref().ok_or("missing .noise sweep")?;
            let output = card.resolve_output(&circuit)?;
            deck.resistances(&circuit)?.check_implicit_dc(&circuit)?;
            let points =
                circuit.noise_sweep_with_workers(&freqs, output, &card.input, 1, &Backend::Auto)?;
            run.points = points.len();
            for point in points {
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
            let points = circuit.map_ac_frequencies(&freqs, None, 1, &Backend::Auto, |p| p)?;
            run.points = points.len();
            for point in points {
                let read = |n: Node| {
                    if n == GROUND {
                        Complex64::default()
                    } else {
                        point.x[n.0]
                    }
                };
                for m in &mut *readings {
                    let y = m.ac_values(|n| {
                        let z = read(n);
                        (z.re, z.im)
                    });
                    m.record_ac(point.frequency_hz, y);
                }
                for plot in &mut *plots {
                    plot.samples.push(Sample::Real(point.frequency_hz));
                    plot.samples.extend(plot.nodes.iter().map(|signal| {
                        let z = signal.phasor(read);
                        Sample::Complex(z.re, z.im)
                    }));
                }
            }
        }
    }
    Ok(())
}

struct Plot {
    file: PathBuf,
    kind: FileKind,
    append: bool,
    title: String,
    analysis: RawAnalysis,
    encoding: Encoding,
    labels: Vec<String>,
    nodes: Vec<raw::BoundSignal>,
    bias: Option<crate::analysis::op::Signals>,
    values: Vec<f64>,
    coordinates: BTreeMap<String, f64>,
    samples: Vec<Sample>,
    data: Option<raw::Plots<Cursor<Vec<u8>>>>,
}

impl Plot {
    fn new(
        dest: &Destination,
        kind: Analysis,
        deck: &LoadedDeck,
        circuit: &Circuit,
        run: usize,
        point: usize,
    ) -> Result<Self> {
        let (analysis, layout) = match kind {
            Analysis::Tf => (RawAnalysis::Tf, None),
            Analysis::Four => (RawAnalysis::Four, None),
            Analysis::Sens => (
                RawAnalysis::Sens(deck.sens.as_ref().and_then(|s| s.sweep).is_some()),
                None,
            ),
            Analysis::Noise => (RawAnalysis::Noise, None),
            Analysis::Tran => (RawAnalysis::Tran, Some(raw::Analysis::Tran)),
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
        let computed = matches!(kind, Analysis::Tf | Analysis::Sens | Analysis::Four);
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
                        "time" | "frequency" | "v-sweep" | "i-sweep"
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
        let mut bias = None;
        let mut values = Vec::new();
        if matches!(kind, Analysis::Op | Analysis::Dc) {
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
                let bind = if kind == Analysis::Ac {
                    raw::bind_ac
                } else {
                    raw::bind_signal
                };
                let binding = bind(deck, circuit, label).map_err(|e| deck.saves.error(label, e))?;
                nodes.push(binding);
                *label = raw::Observable::parse(label)?.canonical_name();
            }
        }
        Ok(Self {
            file: req.file.clone(),
            kind: dest.kind,
            append: dest.append || point > 0,
            title: raw::plot_title(run, deck),
            analysis,
            encoding: if matches!(req.format, Format::Raw(true)) {
                Encoding::Ascii
            } else {
                Encoding::Binary
            },
            labels,
            nodes,
            bias,
            values,
            coordinates: deck.coordinates.clone(),
            samples: vec![],
            data,
        })
    }

    fn axes(&self) -> &'static [&'static str] {
        match self.analysis {
            RawAnalysis::Op | RawAnalysis::Tf | RawAnalysis::Sens(false) => &[],
            RawAnalysis::Dc(_, Some(_)) => &["source_value", "outer_value"],
            RawAnalysis::Dc(_, None) => &["source_value"],
            RawAnalysis::Ac | RawAnalysis::Four | RawAnalysis::Sens(true) | RawAnalysis::Noise => {
                &["frequency_hz"]
            }
            _ => &["time_s"],
        }
    }

    fn rows(&self) -> impl Iterator<Item = &[Sample]> {
        self.samples
            .chunks_exact(self.labels.len() + self.axes().len())
    }

    fn columns(&self) -> Vec<String> {
        let mut names: Vec<_> = self.axes().iter().map(|s| s.to_string()).collect();
        for label in &self.labels {
            if matches!(self.analysis, RawAnalysis::Ac | RawAnalysis::Sens(true)) {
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
) -> Result<()> {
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
    let mut files: BTreeMap<PathBuf, Vec<&mut Plot>> = BTreeMap::new();
    for plot in plots {
        let group = files.entry(checked(&plot.file)?).or_default();
        if group.first().is_some_and(|p| p.kind != plot.kind) {
            return Err("conflicting formats for one output file".into());
        }
        if !plot.append {
            group.clear();
        }
        group.push(plot);
    }
    let mut staged = vec![];
    if let Some((FileKind::Json, file)) = &opts.output {
        let path = checked(file)?;
        if files.contains_key(&path) {
            return Err("conflicting JSON and waveform destinations".into());
        }
        let mut dest = raw::Destination::new(path)?;
        writeln!(dest.file, "{}", report.json())?;
        staged.push(dest);
    }
    for (path, group) in files {
        let kind = group[0].kind;
        if kind == FileKind::Raw {
            write_raw(&path, &group)?;
            continue;
        }
        let mut dest = raw::Destination::new(path.clone())?;
        let out = &mut dest.file;
        match kind {
            FileKind::Data => {
                if group[0].append && path.exists() {
                    std::io::copy(&mut fs::File::open(&path)?, out)?;
                }
                for plot in group {
                    out.write_all(&plot.wrdata()?)?;
                }
            }
            FileKind::Csv => {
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
                        for (&i, &v) in positions.iter().zip(row) {
                            fields[i] = Some(v);
                        }
                        for (i, value) in fields.iter().enumerate() {
                            if i > 0 {
                                write!(out, ",")?;
                            }
                            if let Some(x) = value {
                                write!(out, "{x}")?;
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
                    let mut columns =
                        crate::sim::waveform_labels(&axes.iter().cloned().collect::<Vec<_>>());
                    columns.extend_from_slice(&schema[1..]);
                    let mut writer = zams_cli::xwf2::Writer::new(out, &columns)?;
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
        staged.push(dest);
    }
    raw::Destination::publish_all(staged)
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
            signals: if p.analysis == RawAnalysis::Noise {
                &[]
            } else {
                &labels[i]
            },
            rows: &rows[i],
        })
        .collect();
    if !group[0].append || !path.exists() {
        raw::write_raw_plots_atomic(path, &plots)?;
    } else if let [plot] = plots.as_slice() {
        raw::append_raw_plot_atomic(path, plot)?;
    } else {
        // Keep a multi-append atomic even if a later plot cannot be encoded.
        let stage = Scratch::in_dir(path.parent().ok_or("missing directory")?)?;
        let tail = stage.0.join("tail.raw");
        raw::write_raw_plots_atomic(&tail, &plots)?;
        let mut dest = raw::Destination::new(path.to_owned())?;
        for source in [path, &tail] {
            std::io::copy(&mut fs::File::open(source)?, &mut dest.file)?;
        }
        raw::Destination::publish_all(vec![dest])?;
    }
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
}
