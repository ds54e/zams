//! Static, declaration-ordered execution of deck analyses and control writes.
//! All solves and measurements complete before any destination is published.
use crate::{
    cards::{self, Cards, IncludeSite},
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

pub fn deck_name(name: &str) -> bool {
    Path::new(name)
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| {
            matches!(
                e.to_ascii_lowercase().as_str(),
                "sp" | "spice" | "cir" | "scs" | "net"
            )
        })
}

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
                "-b" | "--batch" | "-r" | "-o" | "--out" | "--json"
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
                "--raw-ascii" => opts.ascii = true,
                "--temp" | "--set" => {
                    let value = args
                        .next()
                        .filter(|v| !v.is_empty() && !v.starts_with("--"))
                        .ok_or_else(|| format!("missing value for {arg}"))?;
                    crate::collect_override(&mut opts.overrides, arg.into(), value);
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
    Ok(ExitCode::SUCCESS)
}

pub fn demo(cards: Cards) -> Result<Report> {
    let mut report = Report::new("demo");
    BatchPlan::build(cards, &Options::default())?.execute(&mut report, &mut Vec::new())?;
    Ok(report)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Analysis {
    Op,
    Dc,
    Ac,
    Noise,
    Tran,
}

impl Analysis {
    fn parse(card: &str) -> Option<Self> {
        match cards::lowercase(card).as_ref() {
            ".op" => Some(Self::Op),
            ".dc" => Some(Self::Dc),
            ".ac" => Some(Self::Ac),
            ".noise" => Some(Self::Noise),
            ".tran" => Some(Self::Tran),
            _ => None,
        }
    }

    fn name(self) -> &'static str {
        match self {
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

struct Step {
    analysis: Analysis,
    index: usize,
    measurements: Vec<usize>,
    writes: Vec<Destination>,
}

struct BatchPlan {
    cards: Cards,
    steps: Vec<Step>,
    dcop: DcopCache,
    inputs: BTreeSet<PathBuf>,
}

fn site(line: &SpiceLine) -> Option<IncludeSite> {
    line.source.as_ref().map(|s| (s.file.clone(), s.line))
}

impl Step {
    fn new(analysis: Analysis, index: usize) -> Self {
        Self {
            analysis,
            index,
            measurements: vec![],
            writes: vec![],
        }
    }

    fn includes(&self, i: usize, line: &SpiceLine) -> bool {
        let cmd = cards::lowercase(cards::split(&line.text).0);
        match cmd.as_ref() {
            ".control" => false,
            ".meas" | ".measure" => self.measurements.contains(&i),
            _ => i == self.index || Analysis::parse(&cmd).is_none(),
        }
    }
}

impl BatchPlan {
    fn build(cards: Cards, opts: &Options) -> Result<Self> {
        let mut steps: Vec<Step> = vec![];
        let mut sites = BTreeMap::new();
        let has_run = cards.lines.iter().any(|line| line.text == cards::RUN);
        let commands = if has_run {
            control::command_sites(&cards)?
        } else {
            BTreeSet::new()
        };
        let mut declared = Vec::new();
        for (i, line) in cards.lines.iter().enumerate() {
            if let Some(kind) = Analysis::parse(cards::split(&line.text).0) {
                if !site(line).is_some_and(|s| commands.contains(&s)) {
                    declared.push((kind, i));
                }
            }
        }
        let mut global = Vec::new();
        let mut active: Option<usize> = None;
        for (index, line) in cards.lines.iter().enumerate() {
            let (cmd, args) = cards::split(&line.text);
            if line.text == cards::RUN {
                if declared.is_empty() {
                    return Err(".control run requires a deck analysis".into());
                }
                steps.extend(declared.iter().map(|&(kind, i)| Step::new(kind, i)));
            } else if let Some(kind) = Analysis::parse(cmd) {
                if has_run && !site(line).is_some_and(|s| commands.contains(&s)) {
                    continue;
                }
                steps.push(Step::new(kind, index));
            } else {
                if matches!(cards::lowercase(cmd).as_ref(), ".meas" | ".measure") {
                    if let Some(i) = active
                        .filter(|_| site(line).is_some_and(|s| cards.control_sites.contains(&s)))
                    {
                        steps[i].measurements.push(index);
                    } else {
                        global.push((index, cards::lowercase(cards::split(args).0)));
                    }
                }
                continue;
            }
            active = Some(steps.len() - 1);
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
            let source = fs::read_to_string(&opts.file)?;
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
                if let Some(analysis) = Analysis::parse(&name) {
                    let kind = if analysis == Analysis::Dc && tail.eq_ignore_ascii_case("dc") {
                        Analysis::Op
                    } else {
                        analysis
                    };
                    steps.push(Step::new(kind, 0));
                }
            }
        }
        if steps.is_empty() {
            return Err("no analysis declared (expected .op, .dc, .ac, .noise or .tran)".into());
        }
        Self::bind_outputs(&cards, opts, &mut steps, &sites)?;
        Ok(Self {
            inputs: cards.inputs.clone(),
            cards,
            steps,
            dcop: DcopCache::new(),
        })
    }

    fn bind_outputs(
        cards: &Cards,
        opts: &Options,
        steps: &mut [Step],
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
        let flags = BTreeMap::new();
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
                .filter(|(i, line)| step.includes(*i, line))
                .map(|(_, l)| l.clone())
                .collect();
            let mut plan = DeckPlan::new(&self.cards, &flags, None)?;
            if kind != Analysis::Tran {
                plan.line_domain = crate::mtline::Domain::Frequency;
            }
            for point in 0..plan.template.point_count() {
                let mut deck = plan.point(point, &plan.models)?;
                self.inputs.extend(deck.inputs.iter().cloned());
                if kind == Analysis::Dc {
                    if let Some(axis) = &deck.dc {
                        crate::limits::dc(axis, deck.dc2.as_ref())?;
                    }
                    deck.set_dc_start()?;
                }
                let mut circuit = deck.circuit()?;
                if kind == Analysis::Tran {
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
                    ..Run::default()
                };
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
                for reading in readings {
                    let (name, value) = reading.finish()?;
                    if !value.is_finite() {
                        return Err(format!("non-finite measurement {name}").into());
                    }
                    run.measurements.push((name.into(), value));
                }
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
                    .map(|&(p, n)| Sample::Real(read(p) - read(n))),
            );
        }
    };
    match kind {
        Analysis::Tran => {
            control::transient(deck, circuit, readings, |time, read| real(&[time], read))?
        }
        Analysis::Op | Analysis::Dc => {
            let resistances = deck.resistances(&circuit)?;
            let mut sample = |axes: &[f64], x: &[f64]| {
                for m in &mut *readings {
                    m.sample(axes.first().copied().unwrap_or(0.), |n| voltage(x, n));
                }
                real(axes, &|n| voltage(x, n));
            };
            if kind == Analysis::Op {
                let x = resistances.operating_point(&mut circuit, 0., None, None)?;
                sample(&[], &x);
            } else if let (Some(inner), Some(outer)) = (&deck.dc, &deck.dc2) {
                let result = circuit.dc_sweep_nested(
                    &deck.solver_axis(inner),
                    &deck.solver_axis(outer),
                    &Backend::Auto,
                );
                for point in resistances.sweep_result(result, &circuit)? {
                    resistances.check(0., &point.x)?;
                    deck.check_swept_bias(&circuit, &point.x)?;
                    sample(&[point.inner, point.outer], &point.x);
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
                    |bias, x| sample(&[bias], x),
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
                    plot.samples.extend(plot.nodes.iter().map(|&(p, n)| {
                        let mut z = read(p);
                        z -= read(n);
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
    nodes: Vec<(Node, Node)>,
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
        if kind == Analysis::Noise {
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
                labels.extend(raw::defaults(deck, circuit).iter().map(ToString::to_string));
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
        if labels.is_empty() {
            return Err("no signals selected for waveform output".into());
        }
        let nodes = labels
            .iter()
            .filter(|_| kind != Analysis::Noise)
            .map(|label| deck.resolve_pair(label, circuit))
            .collect::<Result<_>>()?;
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
            samples: vec![],
            data,
        })
    }

    fn axes(&self) -> &'static [&'static str] {
        match self.analysis {
            RawAnalysis::Op => &[],
            RawAnalysis::Dc(_, Some(_)) => &["source_value", "outer_value"],
            RawAnalysis::Dc(_, None) => &["source_value"],
            RawAnalysis::Ac | RawAnalysis::Noise => &["frequency_hz"],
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
            if self.analysis == RawAnalysis::Ac {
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
    for (path, mut group) in files {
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
                for plot in group {
                    writeln!(out, "{}", plot.columns().join(","))?;
                    plot.numeric_rows(|row| {
                        for (i, x) in row.iter().enumerate() {
                            if i > 0 {
                                write!(out, ",")?;
                            }
                            write!(out, "{x}")?;
                        }
                        writeln!(out)?;
                        Ok(())
                    })?;
                }
            }
            FileKind::Zwf | FileKind::Fst | FileKind::Vcd => {
                // With an initial .op, export the time series to trace formats.
                if group.iter().any(|p| p.analysis == RawAnalysis::Tran) {
                    group.retain(|p| p.analysis == RawAnalysis::Tran);
                }
                if kind == FileKind::Zwf {
                    let columns = group[0].columns();
                    let mut writer = zams_cli::xwf2::Writer::new(out, &columns)?;
                    for plot in group {
                        if plot.columns() != columns {
                            return Err("ZWF requires a common waveform schema".into());
                        }
                        writer.start_run();
                        plot.numeric_rows(|row| Ok(writer.row(row)?))?;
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
    let timed = plot.analysis == RawAnalysis::Tran;
    let offset = usize::from(timed);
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
    let mut index = 0;
    plot.numeric_rows(|row| {
        let tick = if timed {
            let fs = (row[0] * 1e15).round();
            if !(0.0..u64::MAX as f64).contains(&fs) {
                return Err("trace timestamp out of range".into());
            }
            fs as u64
        } else {
            index
        };
        index += 1;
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
